"""Golden data for folded detector error models (step 7, loop folding).

Run from the repo root:  .venv/bin/python -I rusq_stab/tests/data/gen_fold_fixtures.py

Writes folds.json: a list of {name, text, options, folded, flattened, dem, error}:
- folded: circuit.detector_error_model(**options) with Stim's default
  flatten_loops=False, as nested [type, args, targets, tag] lists (exact doubles); a
  repeat block is ["repeat", [count], [body...], tag].
- flattened: the same model's DetectorErrorModel.flattened(), as flat lists (only
  for models with repeat blocks that flatten to at most 5000 instructions).
- dem: str() of the folded model (probabilities printed with 16 digits).
- error: first line of Stim's message when it raises.
- stim_loses_symptoms: Stim's decomposition dropped symptoms (a Stim bug with errors of
  dozens of detectors); Rusq is then checked for keeping them instead.

Cases:
- Every circuit of dems.json (step 4) with its options: few of them fold.
- Generated QEC circuits with 2 to 1000 rounds, with and without decompose_errors.
- Hand-written loops: qubit permutations of cycle 1, 2, 3, 6 (the last two never fold),
  nested loops,
  SHIFT_COORDS and coordinates, tags on REPEAT, empty and single-iteration loops,
  gauge detectors inside loops, loops that fail (non-deterministic detectors).
- Random repeated syndrome-extraction circuits: random parity checks, noise, qubit
  permutations, nested REPEATs, coordinate shifts, random options.
"""

import json
import os
import random

import stim

OUT = os.path.dirname(os.path.abspath(__file__))
RNG = random.Random(17)


def encode_target(t):
    if isinstance(t, int):
        return t
    if t.is_separator():
        return 2**64 - 1
    if t.is_logical_observable_id():
        return (1 << 63) | t.val
    return t.val


def encode(dem):
    out = []
    for inst in dem:
        if isinstance(inst, stim.DemRepeatBlock):
            out.append(["repeat", [inst.repeat_count], encode(inst.body_copy()), None])  # no .tag in Python: checked in the text
        else:
            out.append([inst.type, inst.args_copy(), [encode_target(t) for t in inst.targets_copy()], inst.tag])
    return out


def run(name, text, options=None):
    options = dict(options or {})
    c = stim.Circuit(text)
    case = {"name": name, "text": text, "options": options, "folded": None, "flattened": None,
            "dem": None, "error": None, "stim_loses_symptoms": False}
    try:
        dem = c.detector_error_model(**options)
        if options.get("decompose_errors"):
            case["stim_loses_symptoms"] = loses_symptoms(c, options, dem)
        case["folded"] = encode(dem)
        case["dem"] = str(dem)
        flat = dem.flattened()
        if any(isinstance(i, stim.DemRepeatBlock) for i in dem) and len(flat) <= 5000:
            case["flattened"] = encode(flat)  # 1000-round models flatten to megabytes
    except ValueError as e:
        case["error"] = str(e).strip().splitlines()[0]
    return case


def symptoms(inst):
    out = set()
    for t in inst.targets_copy():
        if not t.is_separator():
            out ^= {(t.is_logical_observable_id(), t.val)}
    return frozenset(out)


def loses_symptoms(c, options, decomposed):
    """Stim 1.16 bug: decomposing errors with dozens of symptoms can drop symptoms, so a
    decomposed error matches no error of the undecomposed model."""
    raw_options = {k: v for k, v in options.items() if k not in ("decompose_errors", "ignore_decomposition_failures",
                                                                  "block_decomposition_from_introducing_remnant_edges")}
    raw = {symptoms(i) for i in c.detector_error_model(**raw_options, flatten_loops=True) if i.type == "error"}
    flat = decomposed.flattened()
    return any(i.type == "error" and symptoms(i) not in raw for i in flat)


def step4_cases():
    with open(os.path.join(OUT, "dems.json")) as f:
        return [run("step4 " + c["name"], c["text"], c["options"]) for c in json.load(f)]


def qec_cases():
    cases = []
    tasks = ["repetition_code:memory", "surface_code:rotated_memory_x", "surface_code:unrotated_memory_z",
             "color_code:memory_xyz"]
    for task in tasks:
        for d in [3, 5]:
            for rounds in [2, 3, 4, 5, 10, 25, 1000]:
                c = stim.Circuit.generated(task, distance=d, rounds=rounds, after_clifford_depolarization=0.001,
                                           after_reset_flip_probability=0.002, before_measure_flip_probability=0.003,
                                           before_round_data_depolarization=0.004)
                for opts in [{}, {"decompose_errors": True}]:
                    if rounds == 1000 and d == 5 and opts:
                        continue
                    cases.append(run(f"{task} d={d} r={rounds} {opts}", str(c), opts))
    return cases


def permutation_loop(n, cycle, reps):
    """Data qubits 0..n-1 in |0>, X noise, a SWAP cycle of length `cycle` each round,
    then ancilla n measures Z0 Z1, compared with the previous round: the period is
    `cycle`."""
    swaps = " ".join(f"{i} {i + 1}" for i in range(cycle - 1))
    swap_line = f"    SWAP {swaps}\n" if swaps else ""
    return f"""R 0 1 2 3 4 5 {n}
CX 0 {n} 1 {n}
MR {n}
DETECTOR rec[-1]
REPEAT {reps} {{
    X_ERROR(0.01) 0 1 2 3 4 5
{swap_line}    CX 0 {n} 1 {n}
    MR(0.02) {n}
    DETECTOR({cycle}, 0) rec[-1] rec[-2]
    SHIFT_COORDS(0, 1)
}}
M 0 1 2 3 4 5
DETECTOR rec[-6] rec[-5] rec[-7]
OBSERVABLE_INCLUDE(0) rec[-1]"""


def hand_cases():
    rep_body = """    X_ERROR(0.1) 0 1 2
    CX 0 3 1 3 1 4 2 4
    MR(0.05) 3 4
    DETECTOR(1, 0) rec[-2] rec[-4]
    DETECTOR(3, 0) rec[-1] rec[-3]"""
    head = "R 0 1 2 3 4\nCX 0 3 1 3 1 4 2 4\nMR 3 4\nDETECTOR rec[-2]\nDETECTOR rec[-1]"
    tail = "M 0 1 2\nDETECTOR rec[-3] rec[-2] rec[-5]\nOBSERVABLE_INCLUDE(0) rec[-1]"
    cases = []
    for reps in [1, 2, 3, 4, 5, 6, 7, 10, 100, 12345]:
        text = f"{head}\nREPEAT {reps} {{\n{rep_body}\n    SHIFT_COORDS(0, 1)\n}}\n{tail}"
        cases.append(run(f"rep loop x{reps}", text))
        cases.append(run(f"rep loop x{reps} decomposed", text, {"decompose_errors": True}))
    for cycle in [1, 2, 3, 6]:
        # Cycles 3 and 6 never fold: an X error keeps moving in and out of Z0 Z1, so the
        # sensitivities grow with every round (Stim unrolls them too).
        for reps in [1, 2, 5, 13, 60] + ([1001] if cycle <= 2 else []):
            cases.append(run(f"permutation cycle {cycle} x{reps}", permutation_loop(6, cycle, reps)))
    nested = f"""{head}
REPEAT 7 {{
    REPEAT 3 {{
        X_ERROR(0.01) 0 1 2
        TICK
    }}
{rep_body}
    SHIFT_COORDS(0, 1, 2)
    REPEAT 4 {{
        Z_ERROR(0.2) 0
        SHIFT_COORDS(0.5)
    }}
}}
{tail}"""
    cases.append(run("nested loops", nested))
    cases.append(run("nested loops decomposed", nested, {"decompose_errors": True}))
    tagged = f"{head}\nREPEAT[outer tag] 9 {{\n{rep_body}\n}}\n{tail}"
    cases.append(run("tagged repeat", tagged))
    nocoord = f"{head}\nREPEAT 9 {{\n{rep_body.replace('DETECTOR(1, 0)', 'DETECTOR').replace('DETECTOR(3, 0)', 'DETECTOR')}\n}}\n{tail}"
    cases.append(run("detectors without coordinates", nocoord))
    shiftonly = f"{head}\nREPEAT 9 {{\n{rep_body}\n    SHIFT_COORDS(1)\n    SHIFT_COORDS(0, 2)\n}}\n{tail}"
    cases.append(run("two coordinate shifts", shiftonly))
    gauge = """R 0 1
REPEAT 20 {
    H 0
    X_ERROR(0.1) 1
    M 0 1
    DETECTOR rec[-2]
    DETECTOR rec[-1]
}"""
    cases.append(run("gauge in loop", gauge, {"allow_gauge_detectors": True}))
    cases.append(run("gauge in loop, not allowed", gauge))
    late_fail = """R 0
REPEAT 30 {
    X_ERROR(0.1) 0
    M 0
    DETECTOR rec[-1]
}
H 0
M 0
DETECTOR rec[-1]"""
    cases.append(run("failure after loop", late_fail))
    disjoint = """R 0 1 2
REPEAT 15 {
    PAULI_CHANNEL_2(0.01, 0, 0, 0, 0, 0.02, 0, 0, 0, 0, 0, 0, 0, 0, 0.03) 0 1
    CX 0 2 1 2
    MR 2
    DETECTOR rec[-1]
}"""
    cases.append(run("disjoint channel in loop", disjoint, {"approximate_disjoint_errors": True}))
    cases.append(run("disjoint channel in loop, not allowed", disjoint))
    return cases


def random_loop_case(k):
    n = RNG.randint(2, 6)  # data qubits
    m = RNG.randint(1, 4)  # checks
    checks = [sorted(RNG.sample(range(n), RNG.randint(1, n))) for _ in range(m)]
    anc = list(range(n, n + m))

    def round_ops(indent):
        ops = []
        if RNG.random() < 0.8:
            ops.append(f"X_ERROR({RNG.choice([0.01, 0.02, 0.1])}) " + " ".join(map(str, range(n))))
        if RNG.random() < 0.4:
            ops.append(f"DEPOLARIZE1({RNG.choice([0.005, 0.03])}) " + " ".join(map(str, range(n))))
        if RNG.random() < 0.5:
            perm = list(range(n))
            RNG.shuffle(perm)
            # A permutation of data qubits as SWAPs (period = its order).
            seen = set()
            swaps = []
            for s in range(n):
                cyc, j = [], s
                while j not in seen:
                    seen.add(j)
                    cyc.append(j)
                    j = perm[j]
                for a, b in zip(cyc, cyc[1:]):
                    swaps.append(f"{a} {b}")
            if swaps:
                ops.append("SWAP " + " ".join(swaps))
        for i, ch in enumerate(checks):
            ops.append("CX " + " ".join(f"{q} {anc[i]}" for q in ch))
        p = f"({RNG.choice([0.01, 0.05])})" if RNG.random() < 0.5 else ""
        ops.append(f"MR{p} " + " ".join(map(str, anc)))
        return [indent + o for o in ops]

    lines = ["R " + " ".join(map(str, range(n + m)))]
    lines += round_ops("")
    for i in range(m):
        lines.append(f"DETECTOR({i}, 0) rec[-{m - i}]")
    reps = RNG.choice([2, 3, 4, 5, 8, 11, 30, 64, 99])
    lines.append(f"REPEAT {reps} {{")
    if RNG.random() < 0.3:
        lines.append(f"    REPEAT {RNG.randint(1, 4)} {{")
        lines.append(f"        X_ERROR(0.01) {RNG.randrange(n)}")
        lines.append("    }")
    lines += round_ops("    ")
    for i in range(m):
        coords = f"({i}, 1)" if RNG.random() < 0.7 else ""
        lines.append(f"    DETECTOR{coords} rec[-{m - i}] rec[-{2 * m - i}]")
    if RNG.random() < 0.7:
        lines.append("    SHIFT_COORDS(0, 1)")
    lines.append("}")
    lines.append("M " + " ".join(map(str, range(n))))
    obs = RNG.sample(range(n), RNG.randint(1, n))
    lines.append(f"OBSERVABLE_INCLUDE(0) " + " ".join(f"rec[-{n - q}]" for q in obs))
    opts = {}
    if RNG.random() < 0.3:
        opts["decompose_errors"] = True
        if RNG.random() < 0.5:
            opts["ignore_decomposition_failures"] = True
    return run(f"random loop {k}", "\n".join(lines), opts)


def main():
    cases = step4_cases() + qec_cases() + hand_cases() + [random_loop_case(k) for k in range(300)]
    with open(os.path.join(OUT, "folds.json"), "w") as f:
        json.dump(cases, f, separators=(",", ":"))
    repeats = sum(c["folded"] is not None and "repeat" in json.dumps(c["folded"])[:10**9] and
                  any(i[0] == "repeat" for i in c["folded"]) for c in cases)
    print(f"{len(cases)} cases, {sum(c['error'] is not None for c in cases)} Stim errors, "
          f"{repeats} with repeat blocks, {os.path.getsize(os.path.join(OUT, 'folds.json')) // 1024} KiB")


if __name__ == "__main__":
    main()

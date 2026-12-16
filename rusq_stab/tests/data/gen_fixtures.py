"""Generates golden test data for rusq_stab from Stim itself.

Run from the repo root (needs the benchmark venv with stim installed):

    .venv/bin/python rusq_stab/tests/data/gen_fixtures.py

Output (committed, so `cargo test` needs no Python):
- gates.json:   every gate of stim.gate_data(): name, aliases, arg range, properties.
- corpus.json:  circuits as text plus Stim's parse of them (exact structure and stats).
- fuzz.json:    mutated texts with Stim's verdict: accepted (with structure) or rejected.

Structure is exported from Stim's objects, not from str(circuit): Stim prints
arguments with 6 significant digits, so its text is lossy. Floats in JSON are
written with Python repr, which round-trips exactly.
"""

import json
import os
import random

import stim

OUT = os.path.dirname(os.path.abspath(__file__))
RNG = random.Random(20261216)

PAULI_X_BIT = 1 << 30
PAULI_Z_BIT = 1 << 29
RECORD_BIT = 1 << 28
COMBINER = 1 << 27
SWEEP_BIT = 1 << 26
INVERTED_BIT = 1 << 31


def raw_target(t: stim.GateTarget) -> int:
    """Rebuilds Stim's u32 target encoding from the Python object."""
    if t.is_combiner:
        return COMBINER
    if t.is_measurement_record_target:
        return RECORD_BIT | (-t.value)
    if t.is_sweep_bit_target:
        return SWEEP_BIT | t.value
    r = t.value
    if t.is_x_target:
        r |= PAULI_X_BIT
    if t.is_z_target:
        r |= PAULI_Z_BIT
    if t.is_y_target:
        r |= PAULI_X_BIT | PAULI_Z_BIT
    if t.is_inverted_result_target:
        r |= INVERTED_BIT
    return r


def structure(c: stim.Circuit) -> list:
    items = []
    for op in c:
        if isinstance(op, stim.CircuitRepeatBlock):
            items.append({"repeat": op.repeat_count, "tag": op.tag, "body": structure(op.body_copy())})
        else:
            items.append(
                {
                    "gate": op.name,
                    "tag": op.tag,
                    "args": op.gate_args_copy(),
                    "targets": [raw_target(t) for t in op.targets_copy()],
                }
            )
    return items


def stats(c: stim.Circuit) -> dict:
    return {
        "num_qubits": c.num_qubits,
        "num_measurements": c.num_measurements,
        "num_detectors": c.num_detectors,
        "num_observables": c.num_observables,
        "num_ticks": c.num_ticks,
        "num_sweep_bits": c.num_sweep_bits,
    }


def record(name: str, text: str) -> dict:
    c = stim.Circuit(text)
    return {"name": name, "text": text, "stim_str": str(c), "items": structure(c), "stats": stats(c)}


# ------------------------------------------------------------------ gates


def gen_gates():
    gates = []
    for name, g in sorted(stim.gate_data().items()):
        r = g.num_parens_arguments_range
        gates.append(
            {
                "name": name,
                "aliases": sorted(g.aliases),
                "args_min": r.start,
                "args_max": r.stop - 1,
                "is_noisy_gate": g.is_noisy_gate,
                "is_reset": g.is_reset,
                "is_single_qubit_gate": g.is_single_qubit_gate,
                "is_two_qubit_gate": g.is_two_qubit_gate,
                "is_unitary": g.is_unitary,
                "produces_measurements": g.produces_measurements,
                "takes_measurement_record_targets": g.takes_measurement_record_targets,
                "takes_pauli_targets": g.takes_pauli_targets,
            }
        )
    return gates


# ------------------------------------------------------------------ corpus

# Probabilities with many significant digits: Stim's own str() loses them.
UGLY_P = [0.001, 0.0012345678901234, 1e-5, 0.0333333333333333]


def gen_qec_corpus():
    out = []
    tasks = {
        "repetition_code:memory": [3, 5, 9],
        "surface_code:rotated_memory_x": [3, 5, 7],
        "surface_code:rotated_memory_z": [3, 5],
        "surface_code:unrotated_memory_x": [3, 5],
        "surface_code:unrotated_memory_z": [3],
        "color_code:memory_xyz": [3, 5, 7],
    }
    for task, distances in tasks.items():
        for d in distances:
            for rounds in [2, d, 3 * d]:
                p = RNG.choice(UGLY_P)
                c = stim.Circuit.generated(
                    task,
                    distance=d,
                    rounds=rounds,
                    after_clifford_depolarization=p,
                    after_reset_flip_probability=p / 2,
                    before_measure_flip_probability=p * 1.5,
                    before_round_data_depolarization=p / 3,
                )
                out.append(record(f"{task} d={d} r={rounds} p={p!r}", repr_text(c)))
    return out


def repr_text(c: stim.Circuit) -> str:
    """Stim text with lossless arguments, so the fixture input is exact."""
    lines = []

    def emit(circuit, indent):
        for op in circuit:
            pad = " " * indent
            if isinstance(op, stim.CircuitRepeatBlock):
                lines.append(f"{pad}REPEAT {op.repeat_count} {{")
                emit(op.body_copy(), indent + 4)
                lines.append(f"{pad}}}")
            else:
                s = str(op)  # Gate name, tag and targets; args are re-written below.
                args = op.gate_args_copy()
                if args:
                    head, _, tail = s.partition(")")
                    name = head.split("(")[0]
                    s = name + "(" + ", ".join(repr(a) for a in args) + ")" + tail
                lines.append(pad + s)

    emit(c, 0)
    return "\n".join(lines)


# Hand-written cases, one per feature of the format.
HAND = [
    ("empty", ""),
    ("only comments and space", "# a\n\n   \t# b\n"),
    ("all target kinds", "MPP X0*!Y1 Z2\nCX rec[-1] 3 sweep[2] 4\nM !5 6\nDETECTOR rec[-1] rec[-2]\nOBSERVABLE_INCLUDE(0) rec[-3] Z7"),
    ("aliases and case", "cnot 0 1\nzcx 1 2\nh_xz 0\nmz 0\nmrz 1\nrz 2\nsqrt_z 0\nsqrt_z_dag 1\nswapcz 0 1\ncorrelated_error(0.1) X0\nZcY 0 1\nzCz 0 1"),
    ("fusion", "H 0\nH 1\nH[t] 2\nH[t] 3\nH 4\nX_ERROR(0.1) 0\nX_ERROR(0.1) 1\nX_ERROR(0.2) 1\nTICK\nTICK\nDETECTOR\nDETECTOR"),
    ("no fusion across repeat", "H 0\nREPEAT 2 {\n H 0\n}\nH 0"),
    ("nested repeat", "REPEAT 3 {\nREPEAT 4 {\nM 0 1\nDETECTOR rec[-1]\n}\nTICK\n}\nOBSERVABLE_INCLUDE(4) rec[-1]"),
    ("repeat tag and parens", "REPEAT[loop] 2 {\nH 0\n}\nREPEAT(5) 3 {\nM 0\n}"),
    ("repeat brace on same line", "REPEAT 2 {H 0\nM 0\n} H 1"),
    ("tags with escapes", "H[a\\nb\\rc\\Bd\\Ce] 0\nM[ ] 0\nTICK[x]"),
    ("coords", "QUBIT_COORDS(1, 2.5, -3) 0\nQUBIT_COORDS 1\nSHIFT_COORDS(0, 0, 1)\nSHIFT_COORDS\nDETECTOR(1e-3, +2, -0.5) rec[-1]"),
    ("number formats", "X_ERROR(.5) 0\nX_ERROR(5e-1) 1\nX_ERROR(0.50) 2\nX_ERROR(1e-400) 3\nX_ERROR(  0.1  ) 4\nY_ERROR(1) 5\nZ_ERROR(0) 6"),
    ("empty parens", "X_ERROR() 0\nM() 0"),
    ("max values", "H 16777215\nDETECTOR rec[-16777215]\nCX sweep[16777215] 0\nREPEAT 9223372036854775807 {\nH 0\n}"),
    ("rec zero", "DETECTOR rec[-0]"),
    ("spacing", "H\t0  1\t\t2 \r\nM 0#c\nM 1 # c\n  \n\tH 0"),
    ("mpp combiner spacing", "MPP X0 * Y1\nMPP X0* Y1\nMPP X0 *Y1 Z2\nSPP !X0*Z1\nSPP_DAG Y3"),
    ("mpad", "MPAD 0 1 0 1\nMPAD(0.25) 1"),
    ("pair measurements", "MXX 0 1 !2 3\nMYY(0.01) 4 5\nMZZ !0 !1"),
    ("heralded", "HERALDED_ERASE(0.1) 0 1\nHERALDED_PAULI_CHANNEL_1(0.1, 0.2, 0.05, 0.15) 2"),
    ("pauli channels", "PAULI_CHANNEL_1(0.1, 0.2, 0.3) 0\nPAULI_CHANNEL_2(0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01, 0.01) 0 1"),
    ("i errors", "I_ERROR 0\nI_ERROR(0.1, 0.2) 1\nII_ERROR 0 1\nII_ERROR(0.3) 2 3"),
    ("correlated errors", "E(0.1) X0 Y1 Z2\nELSE_CORRELATED_ERROR(0.2) X0*Z1\nE(0.1) !X0"),
    ("bits on controls", "CX rec[-1] 0\nCY sweep[0] 1\nCZ 0 rec[-1]\nCZ rec[-1] sweep[0]\nXCZ 0 rec[-1]\nYCZ 1 sweep[3]"),
    ("same targets allowed", "H 0 0\nM 0 0\nMPP X0*X0\nCX 0 1 1 0\nDEPOLARIZE2(0.1) 0 1 1 2"),
    ("observable pauli", "OBSERVABLE_INCLUDE(2) X0 Y1 Z2 !X3\nOBSERVABLE_INCLUDE(0)"),
    ("all single qubit unitaries", "\n".join(
        f"{g} 0 1" for g in ["I", "X", "Y", "Z", "H", "H_XY", "H_YZ", "H_NXY", "H_NXZ", "H_NYZ", "C_XYZ", "C_NXYZ",
                              "C_XNYZ", "C_XYNZ", "C_ZYX", "C_ZYNX", "C_ZNYX", "C_NZYX", "SQRT_X", "SQRT_X_DAG",
                              "SQRT_Y", "SQRT_Y_DAG", "S", "S_DAG"])),
    ("all two qubit unitaries", "\n".join(
        f"{g} 0 1 2 3" for g in ["CX", "CY", "CZ", "XCX", "XCY", "XCZ", "YCX", "YCY", "YCZ", "II", "SQRT_XX",
                                  "SQRT_XX_DAG", "SQRT_YY", "SQRT_YY_DAG", "SQRT_ZZ", "SQRT_ZZ_DAG", "SWAP", "ISWAP",
                                  "ISWAP_DAG", "CXSWAP", "SWAPCX", "CZSWAP"])),
    ("all collapsing", "M 0\nMX 1\nMY 2\nMR 3\nMRX 4\nMRY 5\nR 6\nRX 7\nRY 8\nM(0.1) !0\nMRX(0.2) 1"),
]


def gen_random_circuit(rng: random.Random, depth: int = 0) -> str:
    """A random valid circuit using every target kind, with sloppy formatting."""
    n = rng.randint(1, 12)
    lines = []
    measured = 0
    for _ in range(rng.randint(1, 25)):
        kind = rng.random()
        q = lambda: rng.randint(0, n - 1)  # noqa: E731
        tag = rng.choice(["", "", "", "[t]", "[x y]"])
        if kind < 0.2:
            g = rng.choice(["H", "S", "X", "SQRT_X_DAG", "C_XYZ", "h", "sqrt_z"])
            lines.append(f"{g}{tag} " + " ".join(str(q()) for _ in range(rng.randint(1, 4))))
        elif kind < 0.35 and n >= 2:
            g = rng.choice(["CX", "CZ", "SWAP", "ISWAP", "cnot", "XCY"])
            pairs = []
            for _ in range(rng.randint(1, 3)):
                a, b = rng.sample(range(n), 2)
                pairs += [str(a), str(b)]
            if measured and g in ("CX", "CZ", "cnot") and rng.random() < 0.3:
                pairs[0] = f"rec[-{rng.randint(1, measured)}]"
            lines.append(f"{g}{tag} " + " ".join(pairs))
        elif kind < 0.5:
            g = rng.choice(["M", "MX", "MR", "MRY"])
            p = f"({rng.random() * 0.1!r})" if rng.random() < 0.3 else ""
            ts = [("!" if rng.random() < 0.2 else "") + str(q()) for _ in range(rng.randint(1, 4))]
            measured += len(ts)
            lines.append(f"{g}{tag}{p} " + " ".join(ts))
        elif kind < 0.6:
            g = rng.choice(["X_ERROR", "Z_ERROR", "DEPOLARIZE1"])
            lines.append(f"{g}({rng.random() * 0.2!r}) " + " ".join(str(q()) for _ in range(rng.randint(1, 3))))
        elif kind < 0.67 and n >= 2:
            a, b = rng.sample(range(n), 2)
            lines.append(f"DEPOLARIZE2({rng.random() * 0.3!r}) {a} {b}")
        elif kind < 0.75:
            terms = []
            for _ in range(rng.randint(1, 3)):
                qs = rng.sample(range(n), rng.randint(1, min(3, n)))
                terms.append("*".join(("!" if rng.random() < 0.1 else "") + rng.choice("XYZ") + str(x) for x in qs))
            measured += len(terms)
            lines.append(f"MPP{tag} " + " ".join(terms))
        elif kind < 0.85 and measured:
            recs = " ".join(f"rec[-{rng.randint(1, measured)}]" for _ in range(rng.randint(1, 3)))
            coords = f"({rng.randint(0, 9)}, {rng.random()!r})" if rng.random() < 0.5 else ""
            lines.append(f"DETECTOR{coords} {recs}")
        elif kind < 0.9 and measured:
            lines.append(f"OBSERVABLE_INCLUDE({rng.randint(0, 3)}) rec[-{rng.randint(1, measured)}]")
        elif kind < 0.95:
            lines.append(rng.choice(["TICK", "SHIFT_COORDS(0, 1)", f"QUBIT_COORDS({rng.random()!r}, 2) {q()}"]))
        elif depth < 2:
            body = gen_random_circuit(rng, depth + 1)
            lines.append(f"REPEAT {rng.randint(1, 50)} {{\n{body}\n}}")
    sep = rng.choice(["\n", "\n", "\n\n", "\n# comment\n", " \n\t"])
    return sep.join(lines)


# ------------------------------------------------------------------ invalid / fuzz

# Each of these must be rejected (Stim message in the fixture for reference).
INVALID = [
    "CX 0 0", "CX 0", "H !0", "H X0", "H(0.1) 0", "DETECTOR 0", "DETECTOR X0", "MPP 0", "MPP X0**Y1", "MPP *X0",
    "MPP X0*", "DEPOLARIZE1 0", "DEPOLARIZE1(0.1, 0.2) 0", "M(0.1,0.2) 0", "X_ERROR(1.5) 0", "X_ERROR(-0.1) 0",
    "X_ERROR(5.) 0", "PAULI_CHANNEL_1(0.5,0.4,0.2) 0", "OBSERVABLE_INCLUDE(1.5) rec[-1]",
    "OBSERVABLE_INCLUDE(-1) rec[-1]", "OBSERVABLE_INCLUDE rec[-1]", "SHIFT_COORDS(1) 0", "TICK 0", "REPEAT 0 {\n}",
    "REPEAT 2\n{\nH 0\n}", "REPEAT {\nH 0\n}", "REPEAT 2 3 {\nH 0\n}", "REPEAT 2 {\nH 0\n", "H 0\n}",
    "REPEAT 18446744073709551615 {\n}", "REPEAT 9223372036854775808 {\n}", "H 16777216", "DETECTOR rec[-16777216]",
    "rec[-1]", "NOT_A_GATE 0", "H 0 {", "X_ERROR(0.1)0", "H[a]b] 0", "H[x\\q] 0", "H[abc 0", "H[abc\n] 0",
    "CX !0 1", "M !rec[-1]", "MPAD 2", "MPAD !0", "YCX rec[-1] 0", "XCX sweep[0] 1", "SWAP rec[-1] 0",
    "MXX 0 0", "MXX 0", "X_ERROR(0.1 0", "X_ERROR(0.1,) 0", "X_ERROR(abc) 0", "X_ERROR(1e400) 0", "H x", "H X 0",
    "M rec[-1]", "M sweep[0]", "DETECTOR rec[-a]", "DETECTOR rec[1]", "DETECTOR rec[-1", "CX swp[0] 1", "H 0,1",
    "H -1", "H 1.5", "E(0.1) 0", "E X0", "SPP 0", "H_XZ(1) 0", "H " + "9" * 30,
    "AVERYVERYVERYLONGGATENAMETHATISOVER32CHARS 0", "QUBIT_COORDS(1) rec[-1]", "DETECTOR rec[-1] !rec[-2]",
    "M 0 *", "MPP X0 *", "CZ !rec[-1] 0", "HERALDED_ERASE 0", "PAULI_CHANNEL_2(0.1) 0 1", "DEPOLARIZE2(0.1) 0 1 2",
    "II_ERROR 0", "I_ERROR(2) 0", "TICK(1)", "MPP(0.1, 0.2) X0", "X_ERROR(.) 0", "X_ERROR(1e) 0", "X_ERROR(--1) 0",
    "X_ERROR(0x1) 0", "X_ERROR(nan) 0", "X_ERROR(inf) 0",
    # stim 1.16.0 hangs on these (unclosed tag at end of input); Rusq must reject them.
    "H[abc 0", "H[abc", "H[", "TICK[x", "REPEAT[t 2 {\n}",
]

MUTATION_CHARS = " \t\n#*!()[]{}-+.,0123456789XYZxyzrecsweepMHCTDE_\\"


def mutate(text: str, rng: random.Random) -> str:
    chars = list(text)
    for _ in range(rng.randint(1, 3)):
        op = rng.random()
        pos = rng.randint(0, len(chars))
        if op < 0.35 and chars:
            del chars[min(pos, len(chars) - 1)]
        elif op < 0.7:
            chars.insert(pos, rng.choice(MUTATION_CHARS))
        elif chars:
            chars[min(pos, len(chars) - 1)] = rng.choice(MUTATION_CHARS)
    return "".join(chars)


def stim_would_hang(text: str) -> bool:
    """stim 1.16.0 loops forever (eating memory) when a '[' is still open at
    the end of the input, e.g. `H[abc`. With a newline first it errors."""
    last = text.replace("\r", "\n").rsplit("\n", 1)[-1]
    return last.rfind("[") > last.rfind("]")


def verdict(text: str) -> dict:
    if stim_would_hang(text):
        return {"text": text, "ok": False, "error": "stim 1.16.0 hangs on this input", "stim_hangs": True}
    try:
        c = stim.Circuit(text)
    except ValueError as e:
        return {"text": text, "ok": False, "error": str(e).split("\n")[0]}
    return {"text": text, "ok": True, "items": structure(c), "stats": stats(c)}


def main():
    with open(os.path.join(OUT, "gates.json"), "w") as f:
        json.dump(gen_gates(), f, separators=(",", ":"))

    corpus = [record(f"hand: {name}", text) for name, text in HAND]
    corpus += gen_qec_corpus()
    corpus += [record(f"random {k}", gen_random_circuit(RNG)) for k in range(300)]
    with open(os.path.join(OUT, "corpus.json"), "w") as f:
        json.dump(corpus, f, separators=(",", ":"))

    fuzz = [verdict(t) for t in INVALID]
    bad = [v["text"] for v in fuzz if v["ok"]]
    assert not bad, f"Stim accepts these 'invalid' cases: {bad}"
    seeds = [text for _, text in HAND if text] + [gen_random_circuit(RNG) for _ in range(40)]
    for _ in range(4000):
        fuzz.append(verdict(mutate(RNG.choice(seeds), RNG)))
    with open(os.path.join(OUT, "fuzz.json"), "w") as f:
        json.dump(fuzz, f, separators=(",", ":"))

    accepted = sum(v["ok"] for v in fuzz)
    print(f"gates={len(gen_gates())} corpus={len(corpus)} fuzz={len(fuzz)} (accepted {accepted})")


if __name__ == "__main__":
    main()

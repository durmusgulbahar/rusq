"""Golden data for the searches for logical errors and the explained errors.

Run from the repo root:  .venv/bin/python -I rusq_stab/tests/data/gen_search_fixtures.py

Writes search.json: {"circuits": [...], "models": [...]}. Every text is what Stim prints;
null stands for "Stim found nothing". Circuits have the limits of the search as
`limits`, models are searched for the shortest graphlike error only.

Null too, as Stim 1.16 writes invalid files for them: SAT problems with an observable that
no error flips (variable 2^64 - 1), and weighted ones with an error of probability 0.5 (its
clause is counted, but not written).
"""

import json
import os
import random

import stim

OUT = os.path.dirname(os.path.abspath(__file__))
RNG = random.Random(25)
NOISE = dict(after_clifford_depolarization=0.01, before_measure_flip_probability=0.02,
             after_reset_flip_probability=0.03, before_round_data_depolarization=0.04)
PROBABILITIES = ["0.1", "0.05", "0", "0.2"]

# (circuit, limits of the search)
HAND_CIRCUITS = [
    # The first error already fires more detectors than the limit allows.
    ("HERALDED_ERASE(0.05) 1 3\nDETECTOR rec[-2] rec[-1]\nOBSERVABLE_INCLUDE(0) rec[-1]\n"
     "DETECTOR rec[-2] rec[-1]", [1, 2, False]),
    # Two faults that differ in the place and the tag only.
    ("R 0\nX_ERROR[a](0.1) 0\nX_ERROR[b](0.1) 0\nM 0\nDETECTOR rec[-1]", [4, 4, False]),
    ("R 0\nX_ERROR[a](0.1) 0\nX_ERROR[a](0.1) 0\nM 0\nDETECTOR rec[-1]", [4, 4, False]),
    # A detector without a fixed value.
    ("R 0\nZ_ERROR(0.1) 0\nMX(0.2) 0\nDETECTOR rec[-1]", [4, 4, False]),
]
HAND_MODELS = [
    "error(0.1) D0 L0 L0\nerror(0.1) D0",
    "error(0.1) D0 L0 L1 L0\nerror(0.1) D0",
    "error(0.1) L0\nerror(0.1) L1",
    "error(0.1) D0 ^ D0 L0\nerror(0.1) D0 L1\nerror(0.2) D0",
]


def noise(q, n):
    """One noise instruction on some of n qubits; q(k) picks k of them."""
    p = lambda: RNG.choice(PROBABILITIES)
    join = lambda qubits: " ".join(map(str, qubits))
    paulis = lambda: " ".join(RNG.choice("XYZ") + str(x) for x in q(RNG.randint(1, n)))
    tag = f"[t{RNG.randint(0, 2)}]" if RNG.random() < 0.15 else ""
    some, pairs = join(q(RNG.randint(1, n))), join(q(n // 2 * 2))
    kind = RNG.randrange(9)
    if kind == 0:
        return f"{RNG.choice('XYZ')}_ERROR{tag}({p()}) {some}"
    if kind == 1:
        return f"DEPOLARIZE1{tag}({p()}) {some}"
    if kind == 2:
        return f"DEPOLARIZE2{tag}({p()}) {pairs}"
    if kind == 3:
        return f"PAULI_CHANNEL_1{tag}({RNG.choice(['0.1,0,0.2', '0.1,0.1,0.1', '0,0,0.1'])}) {some}"
    if kind == 4:
        args = ",".join(RNG.choice(["0", "0.01", "0.02"]) for _ in range(15))
        return f"PAULI_CHANNEL_2{tag}({args}) {pairs}"
    if kind == 5:
        chain = [f"E{tag}(0.1) {paulis()}"]
        chain += [f"ELSE_CORRELATED_ERROR(0.2) {paulis()}" for _ in range(RNG.randint(0, 2))]
        return "\n".join(chain)
    if kind == 6:
        return f"HERALDED_ERASE({p()}) {join(q(2))}"
    if kind == 7:
        args = RNG.choice(["0.1,0,0.2,0", "0,0.1,0.1,0.1", "0.02,0,0,0.1"])
        return f"HERALDED_PAULI_CHANNEL_1({args}) {join(q(1))}"
    return "TICK"


def measurement(q, n):
    arg = f"({RNG.choice(PROBABILITIES)})" if RNG.random() < 0.7 else ""
    some = lambda k: " ".join(("!" if RNG.random() < 0.1 else "") + str(x) for x in q(k))
    kind = RNG.randrange(10)
    if kind < 6:
        return f"{['M', 'MR', 'MX', 'MY', 'MRX', 'MRY'][kind]}{arg} {some(RNG.randint(1, n))}"
    if kind < 8:
        return f"{['MXX', 'MZZ'][kind - 6]}{arg} {some(n // 2 * 2)}"
    product = lambda: "*".join(RNG.choice("XYZ") + str(x) for x in q(RNG.randint(1, n)))
    return f"MPP{arg} " + " ".join(product() for _ in range(RNG.randint(1, 2)))


def body(n, depth=0):
    q = lambda k: RNG.sample(range(n), k)
    join = lambda k: " ".join(map(str, q(k)))
    lines = []
    for _ in range(RNG.randint(3, 14) if depth == 0 else RNG.randint(1, 6)):
        k = RNG.random()
        if k < 0.3:
            lines.append(noise(q, n))
        elif k < 0.5:
            lines.append(f"{RNG.choice(['H', 'S', 'SQRT_X'])} {join(RNG.randint(1, n))}")
        elif k < 0.65:
            lines.append(f"{RNG.choice(['CX', 'CZ', 'CY', 'ISWAP'])} {join(n // 2 * 2)}")
        elif k < 0.72:
            lines.append(f"{RNG.choice(['R', 'RX'])} {join(RNG.randint(1, n))}")
        elif k < 0.9:
            lines.append(measurement(q, n))
        elif depth < 2 and k < 0.96:
            lines += [f"REPEAT {RNG.randint(1, 3)} {{", body(n, depth + 1), "}"]
        else:
            lines.append("SHIFT_COORDS(0,0,1)")
    return "\n".join(lines)


def constant_parities(c):
    """A basis of the sets of measurements (bit masks) whose parity never changes."""
    m = c.num_measurements
    shots = c.without_noise().compile_sampler(seed=1).sample(m + 40)
    rows = {}  # reduced row echelon form of the differences between shots: pivot -> row
    for shot in shots ^ shots[0]:
        x = sum(1 << k for k in range(m) if shot[k])
        for pivot, row in rows.items():
            x ^= row * (x >> pivot & 1)
        if x:
            top = x.bit_length() - 1
            rows = {p: row ^ x * (row >> top & 1) for p, row in rows.items()} | {top: x}
    free = [k for k in range(m) if k not in rows]
    return [1 << k | sum(1 << p for p, row in rows.items() if row >> k & 1) for k in free]


def random_circuit():
    n = RNG.choice([2, 3, 5])
    coords = [f"QUBIT_COORDS({i}, {RNG.choice([0, 1.5])}) {i}" for i in range(n) if RNG.random() < 0.4]
    text = "\n".join(coords + [body(n)])
    c = stim.Circuit(text)
    m = c.num_measurements
    basis = constant_parities(c) if m else []
    if not basis:
        return None
    for _ in range(RNG.randint(1, 7)):
        parity = 0
        for x in RNG.sample(basis, RNG.randint(1, min(3, len(basis)))):
            parity ^= x
        records = " ".join(f"rec[{k - m}]" for k in range(m) if parity >> k & 1)
        kind = RNG.choice(["DETECTOR", "DETECTOR(1, 2, 3)", "DETECTOR", f"OBSERVABLE_INCLUDE({RNG.randint(0, 2)})"])
        text += f"\n{kind} {records}"
    return text


def random_model():
    detectors, observables = RNG.choice([1, 3, 6, 12, 40]), RNG.choice([1, 1, 2, 5])
    lines = []
    for _ in range(RNG.choice([2, 6, 15, 60])):
        degree = RNG.choices(range(5), [0.02, 0.25, 0.6, 0.09, 0.04])[0]
        targets = [f"D{d}" for d in RNG.sample(range(detectors), min(degree, detectors))]
        if RNG.random() < 0.35 or not targets:
            targets.append(f"L{RNG.randrange(observables)}")
        RNG.shuffle(targets)
        if len(targets) > 1 and RNG.random() < 0.12:
            targets.insert(RNG.randint(1, len(targets) - 1), "^")
        lines.append(f"error({RNG.choice(['0.1', '0.2', '0.3', '0'])}) {' '.join(targets)}")
        if RNG.random() < 0.03:
            lines.append(f"shift_detectors {RNG.randint(0, 3)}")
    if RNG.random() < 0.2:
        lines = [f"repeat {RNG.randint(1, 4)} {{", *lines, "shift_detectors 1", "}", *lines[:3]]
    return "\n".join(lines)


def found(search):
    """The text of what Stim finds, or null."""
    try:
        result = search()
    except ValueError:
        return None
    return "\n".join(map(str, result)) if isinstance(result, list) else str(result)


def circuit_case(text, limits):
    c = stim.Circuit(text)
    explain = c.explain_detector_error_model_errors
    events, degree, only_shrinking = limits
    case = {
        "text": text,
        "limits": limits,
        "all": found(lambda: explain()),
        "one": found(lambda: explain(reduce_to_one_representative_error=True)),
        "graphlike": found(lambda: c.shortest_graphlike_error()),
        "graphlike_decomposed": found(lambda: c.shortest_graphlike_error(
            ignore_ungraphlike_errors=False, canonicalize_circuit_errors=True)),
        "undetectable": found(lambda: c.search_for_undetectable_logical_errors(
            dont_explore_detection_event_sets_with_size_above=events,
            dont_explore_edges_with_degree_above=degree,
            dont_explore_edges_increasing_symptom_degree=only_shrinking)),
        "shortest_sat": found(lambda: c.shortest_error_sat_problem()),
        "likeliest_sat": found(lambda: c.likeliest_error_sat_problem(quantization=100)),
    }
    for key in ("shortest_sat", "likeliest_sat"):
        if case[key] is None:
            continue
        header, *clauses = case[key].splitlines()
        if str(2**64 - 1) in case[key] or int(header.split()[3]) != len(clauses):
            case[key] = None
    return case


def main():
    circuits = [circuit_case(text, limits) for text, limits in HAND_CIRCUITS]
    for task in ["surface_code:rotated_memory_x", "surface_code:unrotated_memory_z",
                 "color_code:memory_xyz", "repetition_code:memory"]:
        c = stim.Circuit.generated(task, distance=3, rounds=3, **NOISE)
        circuits.append(circuit_case(str(c), [4, 4, True]))
    while len(circuits) < 300:
        text = random_circuit()
        try:
            stim.Circuit(text or "").detector_error_model(approximate_disjoint_errors=1)
        except ValueError:
            continue  # noise of 0 around an anticommuting pair, and the like
        if text:
            limits = [RNG.randint(1, 6), RNG.randint(1, 6), RNG.random() < 0.5]
            circuits.append(circuit_case(text, limits))
    models = []
    for text in HAND_MODELS + [random_model() for _ in range(400)]:
        dem = stim.DetectorErrorModel(text)
        models.append({
            "text": str(dem),
            "graphlike": found(lambda: dem.shortest_graphlike_error()),
            "graphlike_decomposed": found(lambda: dem.shortest_graphlike_error(False)),
        })
    with open(os.path.join(OUT, "search.json"), "w") as f:
        json.dump({"circuits": circuits, "models": models}, f, indent=0)
    for name, cases in [("circuits", circuits), ("models", models)]:
        print(name, len(cases), {k: sum(c[k] is not None for c in cases) for k in cases[0]})


main()

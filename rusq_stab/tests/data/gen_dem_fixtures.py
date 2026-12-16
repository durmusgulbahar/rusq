"""Golden data for rusq_stab's detector error models (step 4).

Run from the repo root:  .venv/bin/python -I rusq_stab/tests/data/gen_dem_fixtures.py

Writes dems.json: a list of {name, text, options, dem, instructions, error}. `dem` is
str(circuit.detector_error_model(**options, flatten_loops=True)) from Stim, or null
when Stim raises (`error` is then the first line of Stim's message). Stim prints DEM
probabilities with 16 significant digits, which is lossy, so `instructions` also
holds every instruction as [type, args, targets, tag] with exact doubles.

Cases:
- QEC circuits from stim.Circuit.generated (every task, several noise kinds), with and
  without decompose_errors.
- The 12 circuits of the step-2 detector tests.
- Hand-written cases for every instruction kind and option (gauges, disjoint
  channels, ELSE chains, heralds, MPP/SPP/pair measurements, feedback, tags, coords).
- Random circuits whose detectors are chosen to be deterministic, plus random
  circuits with gauge detectors, each with random options.
"""

import json
import os
import random

import stim

OUT = os.path.dirname(os.path.abspath(__file__))
RNG = random.Random(4)

UNITARY_1Q = [n for n, g in stim.gate_data().items() if g.is_unitary and g.is_single_qubit_gate]
UNITARY_2Q = [n for n, g in stim.gate_data().items() if g.is_unitary and g.is_two_qubit_gate]

OPTION_NAMES = ["decompose_errors", "allow_gauge_detectors", "approximate_disjoint_errors",
                "ignore_decomposition_failures", "block_decomposition_from_introducing_remnant_edges"]


def encode_target(t):
    if isinstance(t, int):
        return t  # shift_detectors amount
    if t.is_separator():
        return 2**64 - 1
    if t.is_logical_observable_id():
        return (1 << 63) | t.val
    return t.val


def encode(inst):
    """[type, args, targets, tag] with exact doubles and Stim's target encoding."""
    return [inst.type, inst.args_copy(), [encode_target(t) for t in inst.targets_copy()], inst.tag]


def run(name, text, options=None):
    options = dict(options or {})
    c = stim.Circuit(text)
    case = {"name": name, "text": text, "options": options, "dem": None, "instructions": None, "error": None}
    try:
        dem = c.detector_error_model(flatten_loops=True, **options)
        case["dem"] = str(dem)
        case["instructions"] = [encode(inst) for inst in dem]
    except ValueError as e:
        case["error"] = str(e).strip().splitlines()[0]
    return case


def qec_cases():
    cases = []
    tasks = ["repetition_code:memory", "surface_code:rotated_memory_x", "surface_code:rotated_memory_z",
             "surface_code:unrotated_memory_x", "surface_code:unrotated_memory_z", "color_code:memory_xyz"]
    noise_kinds = {
        "all": dict(after_clifford_depolarization=0.001, after_reset_flip_probability=0.002,
                    before_measure_flip_probability=0.003, before_round_data_depolarization=0.004),
        "clifford only": dict(after_clifford_depolarization=0.01),
        "measure only": dict(before_measure_flip_probability=0.01),
    }
    for task in tasks:
        for d in [3, 5]:
            for kind, noise in noise_kinds.items():
                if d == 5 and kind != "all":
                    continue
                c = stim.Circuit.generated(task, distance=d, rounds=3, **noise)
                text = str(c)  # Generated probabilities have few digits, so the text is exact.
                for opts in [{}, {"decompose_errors": True}]:
                    cases.append(run(f"{task} d={d} {kind} {opts}", text, opts))
    return cases


def step2_cases():
    with open(os.path.join(OUT, "detectors.json")) as f:
        circuits = json.load(f)
    cases = []
    for c in circuits:
        cases.append(run("step2: " + c["name"], c["text"], {"approximate_disjoint_errors": True}))
    return cases


HAND = [
    ("x error", "R 0\nX_ERROR(0.125) 0\nM 0\nDETECTOR rec[-1]", {}),
    ("y and z errors", "RX 0 1\nY_ERROR(0.1) 0\nZ_ERROR(0.2) 0 1\nMX 0 1\nDETECTOR rec[-1]\nDETECTOR rec[-2]", {}),
    ("merge same symptoms", "R 0\nX_ERROR(0.1) 0\nX_ERROR(0.2) 0\nM(0.05) 0\nDETECTOR rec[-1]", {}),
    ("depolarize1", "R 0 1\nH 1\nDEPOLARIZE1(0.03) 0 1\nH 1\nM 0 1\nDETECTOR rec[-1]\nDETECTOR rec[-2]", {}),
    ("depolarize1 over-mixing", "R 0\nDEPOLARIZE1(0.8) 0\nM 0\nDETECTOR rec[-1]", {}),
    ("depolarize2", "R 0 1\nDEPOLARIZE2(0.02) 0 1\nM 0 1\nDETECTOR rec[-1]\nDETECTOR rec[-2]\nOBSERVABLE_INCLUDE(0) rec[-1] rec[-2]", {}),
    ("depolarize2 decomposed", "R 0 1 2\nCX 0 1\nDEPOLARIZE2(0.02) 0 1\nCX 1 2\nM 0 1 2\nDETECTOR rec[-1] rec[-2]\nDETECTOR rec[-2] rec[-3]\nDETECTOR rec[-1]\nDETECTOR rec[-3]", {"decompose_errors": True}),
    ("pauli channel 1 independent", "R 0\nH 0\nPAULI_CHANNEL_1(0.01, 0.02, 0.03) 0\nH 0\nM 0\nDETECTOR rec[-1]", {}),
    ("pauli channel 1 one component", "R 0\nPAULI_CHANNEL_1(0.2, 0, 0) 0\nM 0\nDETECTOR rec[-1]", {}),
    ("pauli channel 1 needs approx", "R 0 1\nH 1\nPAULI_CHANNEL_1(0.3, 0.3, 0.3) 0 1\nH 1\nM 0 1\nDETECTOR rec[-1]\nDETECTOR rec[-2]", {}),
    ("pauli channel 1 approx", "R 0 1\nH 1\nPAULI_CHANNEL_1(0.3, 0.3, 0.3) 0 1\nH 1\nM 0 1\nDETECTOR rec[-1]\nDETECTOR rec[-2]", {"approximate_disjoint_errors": 0.5}),
    ("pauli channel 1 identity unlikely", "R 0\nH 0\nPAULI_CHANNEL_1(0.6, 0.1, 0.2) 0\nH 0\nM 0\nDETECTOR rec[-1]", {"approximate_disjoint_errors": 1}),
    ("pauli channel 2 needs approx", "R 0 1\nPAULI_CHANNEL_2(0.01, 0, 0, 0.02, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0) 0 1\nM 0 1\nDETECTOR rec[-1]\nDETECTOR rec[-2]", {}),
    ("pauli channel 2 single", "R 0 1\nPAULI_CHANNEL_2(0, 0, 0, 0.02, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0) 0 1\nM 0 1\nDETECTOR rec[-1]\nDETECTOR rec[-2]", {}),
    ("pauli channel 2 all", "R 0 1\nH 0\nPAULI_CHANNEL_2(0.001, 0.002, 0.003, 0.004, 0.005, 0.006, 0.007, 0.008, 0.009, 0.01, 0.011, 0.012, 0.013, 0.014, 0.015) 0 1 1 0\nH 0\nM 0 1\nDETECTOR rec[-1]\nDETECTOR rec[-2]\nOBSERVABLE_INCLUDE(3) rec[-1]", {"approximate_disjoint_errors": 0.1}),
    ("pauli channel 2 over threshold", "R 0 1\nPAULI_CHANNEL_2(0.1, 0, 0, 0.2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0) 0 1\nM 0 1\nDETECTOR rec[-1]\nDETECTOR rec[-2]", {"approximate_disjoint_errors": 0.15}),
    ("correlated error", "R 0 1 2\nE(0.1) X0 X1\nE(0.2) Y2 Z1\nM 0 1 2\nDETECTOR rec[-1]\nDETECTOR rec[-2]\nDETECTOR rec[-3]", {}),
    ("else chain needs approx", "R 0 1\nE(0.1) X0\nELSE_CORRELATED_ERROR(0.2) X1\nM 0 1\nDETECTOR rec[-1]\nDETECTOR rec[-2]", {}),
    ("else chain", "R 0 1 2\nE(0.1) X0\nELSE_CORRELATED_ERROR(0.2) X1\nELSE_CORRELATED_ERROR(0.3) X0 X1 X2\nM 0 1 2\nDETECTOR rec[-1]\nDETECTOR rec[-2]\nDETECTOR rec[-3]", {"approximate_disjoint_errors": 0.3}),
    ("else chain over threshold", "R 0 1\nE(0.1) X0\nELSE_CORRELATED_ERROR(0.5) X1\nM 0 1\nDETECTOR rec[-1]\nDETECTOR rec[-2]", {"approximate_disjoint_errors": 0.3}),
    ("heralded erase", "R 0\nHERALDED_ERASE(0.1) 0\nM 0\nDETECTOR rec[-1]\nDETECTOR rec[-2]", {"approximate_disjoint_errors": 1}),
    ("heralded erase needs approx", "R 0\nHERALDED_ERASE(0.1) 0\nM 0\nDETECTOR rec[-1]\nDETECTOR rec[-2]", {}),
    ("heralded pauli channel", "R 0 1\nH 1\nHERALDED_PAULI_CHANNEL_1(0.01, 0.02, 0.03, 0.04) 0 1\nH 1\nM 0 1\nDETECTOR rec[-1]\nDETECTOR rec[-2]\nDETECTOR rec[-3]\nDETECTOR rec[-4]", {"approximate_disjoint_errors": 1}),
    ("heralded pauli channel single", "R 0\nHERALDED_PAULI_CHANNEL_1(0, 0.02, 0, 0) 0\nM 0\nDETECTOR rec[-1]\nDETECTOR rec[-2]", {}),
    ("measurement noise kinds", "R 0 1 2\nRX 3\nRY 4\nM(0.01) 0\nMX(0.02) 3\nMY(0.03) 4\nMR(0.04) 1\nMRX(0.05) 3\nMRY(0.06) 4\nMPAD(0.07) 0\nDETECTOR rec[-1]\nDETECTOR rec[-2]\nDETECTOR rec[-3]\nDETECTOR rec[-4]\nDETECTOR rec[-5]\nDETECTOR rec[-6]\nDETECTOR rec[-7]", {}),
    ("mpp", "R 0 1 2\nH 0\nCX 0 1 0 2\nX_ERROR(0.1) 1\nZ_ERROR(0.2) 0\nMPP(0.01) X0*X1*X2 Z0*Z1 Z1*Z2 !Y0*Y1*X2\nDETECTOR rec[-4]\nDETECTOR rec[-3]\nDETECTOR rec[-2]\nDETECTOR rec[-1]", {}),
    ("mpp identity products", "R 0\nX_ERROR(0.1) 0\nMPP(0.02) X0*X0 Z0 !Z0*Z0\nDETECTOR rec[-1]\nDETECTOR rec[-2]\nDETECTOR rec[-3]", {}),
    ("pair measurements", "R 0 1 2 3\nH 0 2\nCX 0 1 2 3\nDEPOLARIZE1(0.01) 0 1 2 3\nMXX(0.01) 0 1 2 3\nMZZ(0.02) 0 1 1 2\nMYY(0.03) 0 1\nMXX 0 1 1 2 2 3\nDETECTOR rec[-1]\nDETECTOR rec[-2] rec[-3]\nDETECTOR rec[-4]\nDETECTOR rec[-5]\nDETECTOR rec[-6] rec[-7]\nDETECTOR rec[-8]", {"allow_gauge_detectors": True}),
    ("spp", "R 0 1\nH 0\nM 0\nSPP X1\nSPP_DAG Z0*X1\nX_ERROR(0.1) 0 1\nSPP_DAG Z0*X1\nM 0 1\nDETECTOR rec[-1]\nDETECTOR rec[-2] rec[-3]", {"allow_gauge_detectors": True}),
    ("feedback", "R 0 1\nX_ERROR(0.1) 0\nM 0\nCX rec[-1] 1\nZ_ERROR(0.2) 1\nCZ 1 rec[-1]\nY_ERROR(0.05) 1\nM 1\nDETECTOR rec[-1] rec[-2]", {}),
    ("feedback ycz xcz", "R 0 1\nX_ERROR(0.1) 0\nM 0\nRX 2\nXCZ 1 rec[-1]\nYCZ 2 rec[-1]\nCY rec[-1] 1\nM 1\nMX 2\nDETECTOR rec[-1]\nDETECTOR rec[-2] rec[-3]", {"allow_gauge_detectors": True}),
    ("sweep bits", "R 0\nX_ERROR(0.1) 0\nCX sweep[0] 0\nM 0\nDETECTOR rec[-1]", {}),
    ("gauge detector fails", "RX 0\nM 0\nDETECTOR rec[-1]", {}),
    ("gauge detector allowed", "R 1\nRX 0\nX_ERROR(0.1) 1\nM 0 1\nDETECTOR rec[-2]\nDETECTOR rec[-1]\nDETECTOR rec[-1] rec[-2]", {"allow_gauge_detectors": True}),
    ("gauge observable always fails", "RX 0\nM 0\nOBSERVABLE_INCLUDE(0) rec[-1]", {"allow_gauge_detectors": True}),
    ("gauge y", "RX 0\nMY 0\nDETECTOR rec[-1]\nRY 1\nMX 1\nDETECTOR rec[-1]", {"allow_gauge_detectors": True}),
    ("gauge at circuit start", "H 0\nX_ERROR(0.1) 0\nMX 0\nM 1\nDETECTOR rec[-1]\nDETECTOR rec[-2]", {"allow_gauge_detectors": True}),
    ("observable pauli targets", "R 0 1\nH 0\nCX 0 1\nOBSERVABLE_INCLUDE(1) X0 X1\nZ_ERROR(0.1) 0\nX_ERROR(0.2) 1\nOBSERVABLE_INCLUDE(1) X0 X1\nOBSERVABLE_INCLUDE(2) Z0 Z1\nY_ERROR(0.3) 0\nOBSERVABLE_INCLUDE(2) Z0 Z1", {}),
    ("unused observables and detectors", "R 0\nM 0\nDETECTOR rec[-1]\nOBSERVABLE_INCLUDE(4) rec[-1]\nOBSERVABLE_INCLUDE(4) rec[-1]\nDETECTOR(1, 2) rec[-1]\nDETECTOR[mytag] rec[-1]", {}),
    ("coords and shifts", "R 0 1\nX_ERROR(0.1) 0 1\nM 0 1\nDETECTOR(1, 2) rec[-1]\nSHIFT_COORDS(0.5, 1e-07)\nDETECTOR(3.25) rec[-2]\nSHIFT_COORDS\nDETECTOR rec[-2]\nREPEAT 2 {\n    SHIFT_COORDS(0, 1)\n    DETECTOR(0, 0) rec[-1]\n}", {}),
    ("tags", "R[a] 0 1\nX_ERROR[noise](0.1) 0\nX_ERROR(0.1) 0\nDEPOLARIZE1[d](0.02) 1\nM[m](0.01) 0 1\nDETECTOR[det] rec[-1]\nDETECTOR rec[-2]\nOBSERVABLE_INCLUDE[obs](0) rec[-1]", {}),
    ("repeat flattened", "R 0 1\nREPEAT 3 {\n    X_ERROR(0.01) 0\n    CX 0 1\n    DEPOLARIZE1(0.001) 1\n    MR 1\n    DETECTOR rec[-1]\n}\nM 0\nDETECTOR rec[-1] rec[-2]\nOBSERVABLE_INCLUDE(0) rec[-1]", {}),
    ("nested repeat", "R 0\nREPEAT 2 {\n    REPEAT 3 {\n        X_ERROR(0.01) 0\n        MR 0\n        DETECTOR rec[-1]\n    }\n    X_ERROR(0.02) 0\n}\nM 0\nDETECTOR rec[-1]", {}),
    ("decompose with remnant", "R 0 1 2 3\nE(0.1) X0 X1 X2 X3\nE(0.01) X0\nE(0.01) X1 X2\nM 0 1 2 3\nDETECTOR rec[-4]\nDETECTOR rec[-3]\nDETECTOR rec[-2]\nDETECTOR rec[-1]", {"decompose_errors": True}),
    ("decompose fails", "R 0 1 2\nE(0.1) X0 X1 X2\nM 0 1 2\nDETECTOR rec[-3]\nDETECTOR rec[-2]\nDETECTOR rec[-1]", {"decompose_errors": True}),
    ("decompose fails ignored", "R 0 1 2\nE(0.1) X0 X1 X2\nM 0 1 2\nDETECTOR rec[-3]\nDETECTOR rec[-2]\nDETECTOR rec[-1]", {"decompose_errors": True, "ignore_decomposition_failures": True}),
    ("decompose blocked remnant", "R 0 1 2 3\nE(0.1) X0 X1 X2 X3\nE(0.01) X0 X1\nM 0 1 2 3\nDETECTOR rec[-4]\nDETECTOR rec[-3]\nDETECTOR rec[-2]\nDETECTOR rec[-1]", {"decompose_errors": True, "block_decomposition_from_introducing_remnant_edges": True}),
    ("decompose with observables", "R 0 1 2 3\nE(0.1) X0 X1 X2 X3\nE(0.02) X0 X1\nE(0.03) X2 X3\nM 0 1 2 3\nDETECTOR rec[-4]\nDETECTOR rec[-3]\nDETECTOR rec[-2]\nDETECTOR rec[-1]\nOBSERVABLE_INCLUDE(0) rec[-1] rec[-3]", {"decompose_errors": True}),
    ("every unitary gate", None, {}),
]


def every_unitary_gate_circuit():
    lines = ["R 0 1 2 3"]
    for g in UNITARY_1Q:
        lines.append(f"{g} 0 1 2 3")
        lines.append("DEPOLARIZE1(0.001) 0 1 2 3")
    for g in UNITARY_2Q:
        lines.append(f"{g} 0 1 2 3 1 2")
        lines.append("DEPOLARIZE2(0.001) 0 1 2 3")
    # Undo everything so measuring Z gives deterministic results: use MPP of the
    # current stabilizers, computed by Stim.
    c = stim.Circuit("\n".join(lines))
    sim = stim.TableauSimulator()
    sim.do(c.without_noise())
    stabs = sim.canonical_stabilizers()
    prods = []
    for s in stabs:
        terms = [f"{'_XYZ'[s[q]]}{q}" for q in range(4) if s[q]]
        sign = "!" if s.sign == -1 else ""
        prods.append(sign + "*".join(terms))
    lines.append("MPP " + " ".join(prods))
    for k in range(len(prods)):
        lines.append(f"DETECTOR rec[-{k + 1}]")
    return "\n".join(lines)


def hand_cases():
    cases = []
    for name, text, opts in HAND:
        if text is None:
            text = every_unitary_gate_circuit()
        cases.append(run("hand: " + name, text, opts))
    return cases


# ------------------------------------------------------------------ random

NOISE = [
    lambda n: f"X_ERROR(0.0{RNG.randint(1, 9)}) {RNG.randrange(n)}",
    lambda n: f"Y_ERROR(0.0{RNG.randint(1, 9)}) {RNG.randrange(n)}",
    lambda n: f"Z_ERROR(0.0{RNG.randint(1, 9)}) {RNG.randrange(n)}",
    lambda n: f"DEPOLARIZE1(0.0{RNG.randint(1, 9)}) {RNG.randrange(n)}",
    lambda n: "DEPOLARIZE2(0.0{}) {} {}".format(RNG.randint(1, 9), *RNG.sample(range(n), 2)) if n > 1 else "TICK",
    lambda n: f"PAULI_CHANNEL_1(0.01, 0.02, 0.0{RNG.randint(1, 9)}) {RNG.randrange(n)}",
    lambda n: "E(0.0{}) {}".format(RNG.randint(1, 9), " ".join(f"{RNG.choice('XYZ')}{q}" for q in RNG.sample(range(n), RNG.randint(1, n)))),
]


def random_body(n):
    lines = [f"R {' '.join(map(str, range(n)))}"]
    for _ in range(RNG.randint(5, 30)):
        r = RNG.random()
        if r < 0.3:
            lines.append(f"{RNG.choice(UNITARY_1Q)} {RNG.randrange(n)}")
        elif r < 0.5 and n > 1:
            lines.append(f"{RNG.choice(UNITARY_2Q)} " + " ".join(map(str, RNG.sample(range(n), 2))))
        elif r < 0.7:
            lines.append(RNG.choice(NOISE)(n))
        elif r < 0.85:
            g = RNG.choice(["M", "MX", "MY", "MR", "MRX", "MRY"])
            p = f"(0.0{RNG.randint(1, 9)})" if RNG.random() < 0.3 else ""
            lines.append(f"{g}{p} {RNG.randrange(n)}")
        elif r < 0.92:
            qs = RNG.sample(range(n), RNG.randint(1, n))
            lines.append("MPP " + "*".join(f"{RNG.choice('XYZ')}{q}" for q in qs))
        elif n > 1:
            lines.append(f"{RNG.choice(['MXX', 'MYY', 'MZZ'])} " + " ".join(map(str, RNG.sample(range(n), 2))))
    lines.append(f"M {' '.join(map(str, range(n)))}")
    return "\n".join(lines)


def deterministic_parities(body, count, allow_random):
    """Random parities of measurements, kept if deterministic (unless allow_random)."""
    c = stim.Circuit(body)
    m = c.num_measurements
    sampler = c.without_noise().compile_sampler(seed=1)
    samples = sampler.sample(256).astype(int)
    chosen = []
    for _ in range(count * 8):
        if len(chosen) == count:
            break
        ks = RNG.sample(range(m), RNG.randint(1, min(3, m)))
        values = samples[:, ks].sum(axis=1) % 2
        deterministic = values.min() == values.max()
        if deterministic or (allow_random and RNG.random() < 0.3):
            chosen.append(sorted(ks))
    return chosen, m


def random_case(k):
    n = RNG.randint(1, 5)
    body = random_body(n)
    gauge = k % 4 == 3
    parities, m = deterministic_parities(body, RNG.randint(1, 8), gauge)
    lines = [body]
    for i, ks in enumerate(parities):
        recs = " ".join(f"rec[-{m - j}]" for j in ks)
        if i == 0 and RNG.random() < 0.5:
            lines.append(f"OBSERVABLE_INCLUDE({RNG.randint(0, 2)}) {recs}")
        else:
            coords = f"({i}, {RNG.randint(0, 3)})" if RNG.random() < 0.3 else ""
            lines.append(f"DETECTOR{coords} {recs}")
    text = "\n".join(lines)
    opts = {}
    if RNG.random() < 0.5:
        opts["approximate_disjoint_errors"] = 0.5
    if RNG.random() < 0.3:
        opts["decompose_errors"] = True
        if RNG.random() < 0.5:
            opts["ignore_decomposition_failures"] = True
    if gauge or RNG.random() < 0.2:
        opts["allow_gauge_detectors"] = True
    return run(f"random {k}", text, opts)


def main():
    cases = qec_cases() + step2_cases() + hand_cases() + [random_case(k) for k in range(500)]
    with open(os.path.join(OUT, "dems.json"), "w") as f:
        json.dump(cases, f, separators=(",", ":"))
    ok = sum(c["dem"] is not None for c in cases)
    errors = {}
    for c in cases:
        if c["error"]:
            key = c["error"][:60]
            errors[key] = errors.get(key, 0) + 1
    print(f"{len(cases)} cases: {ok} DEMs, {len(cases) - ok} Stim errors")
    for k, v in sorted(errors.items(), key=lambda kv: -kv[1]):
        print(f"  {v:4d}  {k}")


if __name__ == "__main__":
    main()

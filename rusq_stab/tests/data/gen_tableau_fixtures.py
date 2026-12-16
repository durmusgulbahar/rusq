"""Golden data for rusq_stab's tableau simulator (step 3).

Run from the repo root:  .venv/bin/python -I rusq_stab/tests/data/gen_tableau_fixtures.py

Outputs:
- references.json: Stim's `Circuit.reference_sample()` (noiseless, random results
  forced to 0) for QEC circuits, hand-written ordering cases and random circuits using
  every collapse/measurement kind. Exact, deterministic.
- expectations.json: random unitary Clifford circuits and Pauli expectation values
  (+1, -1, 0) after them, computed by Stim's TableauSimulator and by Qiskit's
  StabilizerState. The script asserts the two agree before writing.
- distributions.json: random Clifford circuits ending in measurements of every qubit,
  with the exact outcome distribution from Qiskit (StabilizerState.probabilities_dict);
  circuits with mid-circuit measurements, resets and feedback with a Stim sample; and
  noisy QEC circuits with Stim's per-measurement rates.
"""

import json
import os
import random
from collections import Counter

import numpy as np
import stim
from qiskit.quantum_info import Clifford, Operator, Pauli, StabilizerState

OUT = os.path.dirname(os.path.abspath(__file__))
RNG = random.Random(3)

UNITARY_1Q = [n for n, g in stim.gate_data().items() if g.is_unitary and g.is_single_qubit_gate]
UNITARY_2Q = [n for n, g in stim.gate_data().items() if g.is_unitary and g.is_two_qubit_gate]


def gen(task, d, r, p=0.001):
    return stim.Circuit.generated(task, distance=d, rounds=r, after_clifford_depolarization=p,
                                  after_reset_flip_probability=p, before_measure_flip_probability=p,
                                  before_round_data_depolarization=p)


# ------------------------------------------------------------------ references

ORDERING = {
    # Collapse order decides correlated random results: these pin Stim's order.
    "MX reversed targets on anticorrelated pair": "R 0 1\nH 0\nCX 0 1\nZ 1\nMX 1 0",
    "MY reversed targets": "R 0 1\nH 0\nCX 0 1\nS 0\nMY 1 0",
    "M reversed targets": "R 0 1\nH 0\nCX 0 1\nX 1\nM 1 0",
    "MRX duplicate": "RX 0\nH 0\nMRX 0 0\nMX 0",
    "MRY then MY": "H 0\nMRY 0\nMY 0 !0",
    "RY then MY": "H 0\nRY 0\nMY 0",
    "MXX segment order": "R 0 1 2 3\nH 0 2\nCX 0 1 2 3\nCZ 1 2\nMXX 2 3 0 1",
    "MYY overlapping pairs": "R 0 1 2\nH 0\nCX 0 1 1 2\nMYY 1 2 0 1",
    "MZZ pair order": "RX 0 1 2 3\nCZ 1 2\nMZZ 2 3 0 1",
    "MPP order": "R 0 1 2\nH 0 1 2\nMPP Z0*Z1 Z1*Z2 X0*X1*X2",
    "MPP identity products": "MPP X0*X0 !Y1*Y1 X0*Z0*X0*Z0",
    "MPP same qubit repeated": "RX 0\nMPP Y0*Y0*Z0 X0*Z0*Z0*X0 Z0",
    "SPP then measure": "R 0 1\nSPP X0*Y1\nMPP Z0*Z1 Y0\nSPP_DAG !Z0*X1\nM 0 1",
    "random then deterministic": "RX 0\nM 0\nM 0\nMX 0",
    "feedback": "RX 0\nM 0\nCX rec[-1] 1\nM 1\nX 0\nM 0\nCZ rec[-1] 2\nH 2\nM 2",
    "mpad and heralds": "MPAD 1 0 1\nHERALDED_ERASE(0.5) 0\nM !0",
    "noise ignored": "X_ERROR(1) 0\nM(1) 0\nDEPOLARIZE2(1) 0 1\nMPP(1) Z0*Z1",
}


def random_collapse_circuit(n: int, depth: int = 0) -> str:
    lines = []
    measured = 0
    for _ in range(RNG.randint(5, 40)):
        r = RNG.random()
        if r < 0.25:
            lines.append(f"{RNG.choice(UNITARY_1Q)} " + " ".join(str(RNG.randrange(n)) for _ in range(RNG.randint(1, 3))))
        elif r < 0.45 and n >= 2:
            pairs = []
            for _ in range(RNG.randint(1, 2)):
                pairs += [str(q) for q in RNG.sample(range(n), 2)]
            lines.append(f"{RNG.choice(UNITARY_2Q)} " + " ".join(pairs))
        elif r < 0.62:
            g = RNG.choice(["M", "MX", "MY", "MR", "MRX", "MRY", "R", "RX", "RY"])
            ts = [("!" if g.startswith("M") and RNG.random() < 0.2 else "") + str(RNG.randrange(n))
                  for _ in range(RNG.randint(1, 4))]
            lines.append(f"{g} " + " ".join(ts))
            if g.startswith("M"):
                measured += len(ts)
        elif r < 0.72:
            prods = []
            for _ in range(RNG.randint(1, 3)):
                qs = RNG.sample(range(n), RNG.randint(1, n))
                prods.append("*".join(("!" if RNG.random() < 0.15 else "") + RNG.choice("XYZ") + str(q) for q in qs))
            g = "MPP" if RNG.random() < 0.7 else RNG.choice(["SPP", "SPP_DAG"])
            lines.append(f"{g} " + " ".join(prods))
            if g == "MPP":
                measured += len(prods)
        elif r < 0.8 and n >= 2:
            pairs = []
            for _ in range(RNG.randint(1, 3)):
                a, b = RNG.sample(range(n), 2)
                pairs += [("!" if RNG.random() < 0.2 else "") + str(a), str(b)]
            lines.append(f"{RNG.choice(['MXX', 'MYY', 'MZZ'])} " + " ".join(pairs))
            measured += len(pairs) // 2
        elif r < 0.87 and measured:
            g = RNG.choice(["CX", "CY", "CZ"])
            lines.append(f"{g} rec[-{RNG.randint(1, measured)}] {RNG.randrange(n)}")
        elif r < 0.92:
            lines.append(RNG.choice(["X_ERROR(0.3) 0", "DEPOLARIZE1(0.1) 0", "MPAD 1 0", "TICK"]))
            measured += lines[-1].startswith("MPAD") * 2
        elif depth == 0:
            body = random_collapse_circuit(n, 1)
            lines.append(f"REPEAT {RNG.randint(1, 4)} {{\n{body}\n}}")
            measured += stim.Circuit(body).num_measurements
    return "\n".join(lines)


def gen_references():
    cases = []

    def add(name, text):
        ref = stim.Circuit(text).reference_sample()
        cases.append({"name": name, "text": text, "reference": "".join("1" if b else "0" for b in ref)})

    for name, text in ORDERING.items():
        add("ordering: " + name, text)
    for task, ds in [("repetition_code:memory", [3, 7]), ("surface_code:rotated_memory_x", [3, 5]),
                     ("surface_code:rotated_memory_z", [3, 5]), ("surface_code:unrotated_memory_x", [3]),
                     ("color_code:memory_xyz", [3, 5])]:
        for d in ds:
            add(f"{task} d={d}", str(gen(task, d, d)))
    for k in range(400):
        add(f"random {k}", random_collapse_circuit(RNG.randint(1, 7)))
    return cases


# ------------------------------------------------------------------ expectations (Stim + Qiskit)


def random_unitary_circuit(n: int) -> str:
    lines = []
    for _ in range(RNG.randint(3, 60)):
        if n >= 2 and RNG.random() < 0.5:
            a, b = RNG.sample(range(n), 2)
            lines.append(f"{RNG.choice(UNITARY_2Q)} {a} {b}")
        else:
            lines.append(f"{RNG.choice(UNITARY_1Q)} {RNG.randrange(n)}")
    if RNG.random() < 0.3:
        qs = RNG.sample(range(n), RNG.randint(1, n))
        lines.append(RNG.choice(["SPP ", "SPP_DAG "]) + "*".join(RNG.choice("XYZ") + str(q) for q in qs))
    return "\n".join(lines)


def qiskit_state(c: stim.Circuit, n: int) -> StabilizerState:
    cliff = Clifford(np.eye(2 * n, dtype=bool))
    for inst in c.flattened():
        g = stim.gate_data(inst.name)
        ts = [t.value for t in inst.targets_copy()]
        if inst.name in ("SPP", "SPP_DAG"):
            # Use Stim's tableau of the whole instruction (a Clifford on n qubits), via its unitary.
            sub = stim.Circuit(str(inst)).to_tableau()
            u = sub.to_unitary_matrix(endian="little")
            k = len(sub)
            cliff = cliff.compose(Clifford.from_operator(Operator(u)), qargs=list(range(k)))
            continue
        step = 2 if g.is_two_qubit_gate else 1
        op = Clifford.from_operator(Operator(np.array(g.unitary_matrix)))
        for i in range(0, len(ts), step):
            cliff = cliff.compose(op, qargs=ts[i:i + step])
    return StabilizerState(cliff)


def pauli_label(p: str) -> str:
    return p[::-1].replace("_", "I")  # Qiskit puts qubit 0 last


def gen_expectations():
    cases = []
    for k in range(150):
        n = RNG.randint(1, 8)
        text = random_unitary_circuit(n)
        c = stim.Circuit(text)
        sim = stim.TableauSimulator()
        sim.set_num_qubits(n)
        sim.do(c)
        state = qiskit_state(c, n)
        paulis = set()
        for q in range(n):
            for p in "XYZ":
                paulis.add("_" * q + p + "_" * (n - q - 1))
        for s in sim.canonical_stabilizers():
            paulis.add(str(s)[1:].ljust(n, "_")[:n])
        paulis.add("_" * n)  # Placeholder so the loop below never adds identity; removed after.
        while len(paulis) < min(4 ** n, 4 * n + 31):
            paulis.add("".join(RNG.choice("_XYZ") for _ in range(n)))
        paulis.discard("_" * n)
        values = []
        for p in sorted(paulis):
            v_stim = round(sim.peek_observable_expectation(stim.PauliString(p)))
            v_qiskit = round(float(np.real(state.expectation_value(Pauli(pauli_label(p))))))
            assert v_stim == v_qiskit, f"{text}: <{p}> Stim {v_stim} vs Qiskit {v_qiskit}"
            values.append([p, v_stim])
        cases.append({"name": f"random unitary {k}", "text": text, "num_qubits": n, "values": values})
    return cases


# ------------------------------------------------------------------ distributions


def gen_distributions():
    exact_cases = []
    for k in range(40):
        n = RNG.randint(1, 6)
        text = random_unitary_circuit(n)
        c = stim.Circuit(text)
        probs = qiskit_state(c, n).probabilities_dict()
        # Qiskit keys put qubit 0 last; our measurement order is qubit 0 first.
        exact = {key[::-1]: float(v) for key, v in probs.items() if v > 1e-12}
        exact_cases.append({"name": f"final measurement {k}", "text": text + "\nM " + " ".join(map(str, range(n))),
                            "exact": exact})
    sampled_cases = []
    k = 0
    while len(sampled_cases) < 30:
        k += 1
        n = RNG.randint(2, 4)
        c = stim.Circuit(random_collapse_circuit(n))
        # Keep the outcome space small so every bin is well populated.
        if not 2 <= c.num_measurements <= 10 or len(set(map(tuple, c.compile_sampler().sample(64)))) < 2:
            continue
        shots = 100_000
        samples = c.without_noise().compile_sampler(seed=k).sample(shots)
        hist = Counter("".join("1" if b else "0" for b in row) for row in samples)
        sampled_cases.append({"name": f"mid-circuit {k}", "text": str(c.without_noise()), "shots": shots,
                              "counts": dict(hist)})
    # Noisy QEC circuits: per-measurement rates of 1 from Stim's compiled sampler.
    noisy_cases = []
    for task, d in [("repetition_code:memory", 3), ("surface_code:rotated_memory_x", 3),
                    ("color_code:memory_xyz", 3)]:
        c = gen(task, d, d, p=0.02)
        shots = 200_000
        ones = c.compile_sampler(seed=7).sample(shots).sum(axis=0)
        noisy_cases.append({"name": f"noisy {task} d={d}", "text": str(c), "shots": shots,
                            "ones": [int(x) for x in ones]})
    return {"exact": exact_cases, "stim_sampled": sampled_cases, "stim_noisy": noisy_cases}


def main():
    refs = gen_references()
    with open(os.path.join(OUT, "references.json"), "w") as f:
        json.dump(refs, f, separators=(",", ":"))
    exps = gen_expectations()
    with open(os.path.join(OUT, "expectations.json"), "w") as f:
        json.dump(exps, f, separators=(",", ":"))
    dists = gen_distributions()
    with open(os.path.join(OUT, "distributions.json"), "w") as f:
        json.dump(dists, f, separators=(",", ":"))
    nv = sum(len(c["values"]) for c in exps)
    print(f"references: {len(refs)} circuits, {sum(len(c['reference']) for c in refs)} results")
    print(f"expectations: {len(exps)} circuits, {nv} values (Stim == Qiskit on all)")
    print(f"distributions: {len(dists['exact'])} exact (Qiskit), {len(dists['stim_sampled'])} sampled (Stim)")


if __name__ == "__main__":
    main()

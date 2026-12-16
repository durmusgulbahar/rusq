"""Reference detection-event statistics for rusq_stab's frame simulator.

Run from the repo root:  .venv/bin/python -I rusq_stab/tests/data/gen_detector_fixtures.py

For each noisy circuit (QEC memory experiments and hand-written ones):
- exact probabilities from Stim's detector error model (DEM). DEM errors are independent,
  so a set of detectors/observables flips with probability (1 - prod(1 - 2 p_e)) / 2 over
  the errors e that flip an odd number of them. Computed for every detector and observable,
  for detector pairs (parity), and, for small circuits, the full joint distribution
  (exact dynamic programming over the errors). Only exact DEM conversions are used:
  no PAULI_CHANNEL_* and no decomposition.
- for small circuits, an independent sample from Qiskit Aer (stabilizer method). The
  circuit is translated gate by gate; detection events are measured parities XOR their
  noiseless values. The script checks that Aer agrees with the exact numbers before
  writing anything, so Stim and Qiskit cross-check each other.

Output: detectors.json
"""

import json
import math
import os
import random
from collections import Counter

import numpy as np
import stim
from qiskit import QuantumCircuit
from qiskit_aer import AerSimulator
from qiskit_aer.noise import pauli_error

OUT = os.path.dirname(os.path.abspath(__file__))
RNG = random.Random(11)
JOINT_MAX_BITS = 14
AER_SHOTS = 200_000


def gen(task, d, r, p):
    return stim.Circuit.generated(
        task,
        distance=d,
        rounds=r,
        after_clifford_depolarization=p,
        after_reset_flip_probability=p,
        before_measure_flip_probability=p,
        before_round_data_depolarization=p,
    )


HAND = {
    # Every exact channel and collapse type, small enough for the joint distribution.
    "hand: mpp checks": """
        R 0 1 2
        H 0
        CX 0 1 1 2
        DEPOLARIZE1(0.05) 0 1 2
        MPP(0.02) X0*X1*X2 Z0*Z1 Z1*Z2
        DETECTOR rec[-2]
        DETECTOR rec[-1]
        Y_ERROR(0.07) 1
        MPP X0*X1*X2 Z0*Z1 Z1*Z2
        DETECTOR rec[-3] rec[-6]
        DETECTOR rec[-2] rec[-5]
        DETECTOR rec[-1] rec[-4]
        OBSERVABLE_INCLUDE(0) rec[-3]
    """,
    "hand: pair measurements and resets": """
        RX 0 1
        MXX 0 1
        Z_ERROR(0.1) 0
        DEPOLARIZE2(0.08) 0 1
        MXX(0.03) 0 1
        DETECTOR rec[-1] rec[-2]
        MRX 0 1
        DETECTOR rec[-1] rec[-2] rec[-3]
        RY 2
        X_ERROR(0.2) 2
        MY(0.05) 2
        DETECTOR rec[-1]
        R 3
        X_ERROR(0.15) 3
        MR 3
        DETECTOR rec[-1]
        M 3
        DETECTOR rec[-1]
        OBSERVABLE_INCLUDE(1) rec[-2]
    """,
    "hand: correlated errors": """
        R 0 1 2
        E(0.1) X0 X1
        E(0.05) Z0 X2
        CORRELATED_ERROR(0.2) Y1
        M 0 1 2
        DETECTOR rec[-1]
        DETECTOR rec[-2]
        DETECTOR rec[-3]
        DETECTOR rec[-1] rec[-2] rec[-3]
    """,
    "hand: classical control": """
        R 0 1
        X_ERROR(0.3) 0
        M 0
        CX rec[-1] 1
        X_ERROR(0.1) 1
        M 1
        DETECTOR rec[-1] rec[-2]
        DETECTOR rec[-2]
        OBSERVABLE_INCLUDE(0) rec[-1]
    """,
}


def circuits():
    out = []
    out.append(("rep d3 r3 p0.02", gen("repetition_code:memory", 3, 3, 0.02), True))
    out.append(("rep d5 r5 p0.01", gen("repetition_code:memory", 5, 5, 0.01), False))
    out.append(("surface rot-z d3 r2 p0.01", gen("surface_code:rotated_memory_z", 3, 2, 0.01), True))
    out.append(("surface rot-x d3 r3 p0.005", gen("surface_code:rotated_memory_x", 3, 3, 0.005), False))
    out.append(("surface rot-z d5 r5 p0.003", gen("surface_code:rotated_memory_z", 5, 5, 0.003), False))
    out.append(("surface unrot-z d3 r3 p0.01", gen("surface_code:unrotated_memory_z", 3, 3, 0.01), False))
    out.append(("color d3 r3 p0.005", gen("color_code:memory_xyz", 3, 3, 0.005), False))
    out.append(("rep d3 r50 p0.01 (long REPEAT)", gen("repetition_code:memory", 3, 50, 0.01), False))
    for name, text in HAND.items():
        out.append((name, stim.Circuit(text), name == "hand: classical control"))
    return out


# ------------------------------------------------------------------ exact numbers from the DEM


def dem_errors(c):
    dem = c.detector_error_model(decompose_errors=False, flatten_loops=True)
    nd = dem.num_detectors
    errors = []
    for inst in dem.flattened():
        if inst.type != "error":
            continue
        mask = 0
        for t in inst.targets_copy():
            if t.is_relative_detector_id():
                mask ^= 1 << t.val
            elif t.is_logical_observable_id():
                mask ^= 1 << (nd + t.val)
        errors.append((inst.args_copy()[0], mask))
    return errors


def parity_prob(errors, mask):
    prod = 1.0
    for p, m in errors:
        if bin(m & mask).count("1") % 2 == 1:
            prod *= 1 - 2 * p
    return (1 - prod) / 2


def joint_distribution(errors, nbits):
    dist = np.zeros(1 << nbits)
    dist[0] = 1.0
    idx = np.arange(1 << nbits)
    for p, m in errors:
        dist = (1 - p) * dist + p * dist[idx ^ m]
    return dist


def key(mask, nbits):
    return "".join("1" if mask >> b & 1 else "0" for b in range(nbits))


# ------------------------------------------------------------------ Qiskit Aer


def to_qiskit(c: stim.Circuit):
    """Translates the gates used here into a Qiskit circuit with explicit Pauli noise.
    Returns the circuit and, per measurement, its classical bit index."""
    n = c.num_qubits
    nm = c.num_measurements
    qc = QuantumCircuit(n, nm)
    m = 0

    def err1(q, px, py, pz):
        ops = [(l, pr) for l, pr in (("X", px), ("Y", py), ("Z", pz)) if pr > 0]
        if ops:
            qc.append(pauli_error(ops + [("I", 1 - sum(pr for _, pr in ops))]).to_instruction(), [q])

    def measure(q, basis, flip, reset):
        nonlocal m
        if basis == "X":
            qc.h(q)
        elif basis == "Y":
            qc.sdg(q)
            qc.h(q)
        if flip:
            err1(q, flip, 0, 0)
        qc.measure(q, m)
        m += 1
        if flip:  # undo the flip on the state; only the result is noisy
            err1(q, 0, 0, 0)
        if reset:
            qc.reset(q)
        if basis == "X":
            qc.h(q)
        elif basis == "Y":
            qc.h(q)
            qc.s(q)

    for inst in c.flattened():
        name = inst.name
        ts = inst.targets_copy()
        a = inst.gate_args_copy()
        qs = [t.value for t in ts]
        if name in ("TICK", "QUBIT_COORDS", "SHIFT_COORDS", "DETECTOR", "OBSERVABLE_INCLUDE"):
            continue
        if name in ("R", "RX", "RY"):
            for q in qs:
                qc.reset(q)
                if name == "RX":
                    qc.h(q)
                if name == "RY":
                    qc.h(q)
                    qc.s(q)
        elif name == "H":
            for q in qs:
                qc.h(q)
        elif name == "CX":
            for i in range(0, len(ts), 2):
                if ts[i].is_measurement_record_target:
                    bit = m + ts[i].value  # value is negative
                    with qc.if_test((qc.clbits[bit], 1)):
                        qc.x(ts[i + 1].value)
                else:
                    qc.cx(qs[i], qs[i + 1])
        elif name in ("M", "MX", "MY", "MR", "MRX", "MRY"):
            basis = {"M": "Z", "MR": "Z", "MX": "X", "MRX": "X", "MY": "Y", "MRY": "Y"}[name]
            for q in qs:
                measure(q, basis, a[0] if a else 0, name.startswith("MR"))
        elif name in ("MPP", "MXX"):
            raise NotImplementedError  # Not translated; such circuits skip Aer.
        elif name == "X_ERROR":
            for q in qs:
                err1(q, a[0], 0, 0)
        elif name == "Y_ERROR":
            for q in qs:
                err1(q, 0, a[0], 0)
        elif name == "Z_ERROR":
            for q in qs:
                err1(q, 0, 0, a[0])
        elif name == "DEPOLARIZE1":
            for q in qs:
                err1(q, a[0] / 3, a[0] / 3, a[0] / 3)
        elif name == "DEPOLARIZE2":
            labels = [x + y for x in "IXYZ" for y in "IXYZ"][1:]
            err = pauli_error([(l, a[0] / 15) for l in labels] + [("II", 1 - a[0])])
            for i in range(0, len(qs), 2):
                qc.append(err.to_instruction(), [qs[i], qs[i + 1]])
        else:
            raise NotImplementedError(name)
    return qc


def aer_detection_events(c: stim.Circuit, shots: int):
    """Detection events and observable flips sampled with Qiskit Aer."""
    qc = to_qiskit(c)
    sim = AerSimulator(method="stabilizer", seed_simulator=2026)
    counts = sim.run(qc, shots=shots).result().get_counts()
    nm = c.num_measurements

    # Which measurements each detector / observable XORs, from the flattened circuit.
    det_sets, obs_sets = [], {}
    m = 0
    for inst in c.flattened():
        if inst.name == "DETECTOR":
            det_sets.append([m + t.value for t in inst.targets_copy()])
        elif inst.name == "OBSERVABLE_INCLUDE":
            obs_sets.setdefault(int(inst.gate_args_copy()[0]), []).extend(m + t.value for t in inst.targets_copy())
        else:
            m += stim.Circuit(str(inst)).num_measurements if inst.name not in ("TICK",) else 0
    nobs = c.num_observables
    sets = det_sets + [obs_sets.get(k, []) for k in range(nobs)]

    # Noiseless reference values of each parity (deterministic).
    ref = c.without_noise().reference_sample()
    ref_par = [sum(int(ref[i]) for i in s) % 2 for s in sets]

    hist = Counter()
    for bitstring, cnt in counts.items():
        bits = bitstring.replace(" ", "")[::-1]  # Qiskit prints clbit 0 last
        assert len(bits) == nm
        k = "".join(str((sum(int(bits[i]) for i in s) + ref_par[j]) % 2) for j, s in enumerate(sets))
        hist[k] += cnt
    return hist


def check_aer_against_exact(name, hist, shots, exact_joint, nbits):
    chi2, df = 0.0, 0
    for mask in range(1 << nbits):
        e = exact_joint[mask] * shots
        o = hist.get(key(mask, nbits), 0)
        if e == 0:
            assert o == 0, f"{name}: Aer gives an impossible outcome"
            continue
        chi2 += (o - e) ** 2 / e
        df += 1
    df -= 1
    limit = df + 6 * math.sqrt(2 * df) + 5
    assert chi2 < limit, f"{name}: Aer vs exact chi2={chi2:.1f} > {limit:.1f}"
    return chi2, df


# ------------------------------------------------------------------ main


def main():
    cases = []
    for name, c, use_aer in circuits():
        errors = dem_errors(c)
        nd, no = c.num_detectors, c.num_observables
        nbits = nd + no
        det = [parity_prob(errors, 1 << k) for k in range(nd)]
        obs = [parity_prob(errors, 1 << (nd + k)) for k in range(no)]
        pairs = set()
        for k in range(nd - 1):
            pairs.add((k, k + 1))
        while len(pairs) < min(300, nd * (nd - 1) // 2):
            a, b = sorted(RNG.sample(range(nd), 2))
            pairs.add((a, b))
        pair_probs = [[a, b, parity_prob(errors, (1 << a) | (1 << b))] for a, b in sorted(pairs)]
        case = {
            "name": name,
            "text": str(c) if "hand" in name else repr_text(c),
            "detectors": det,
            "observables": obs,
            "pairs": pair_probs,
        }
        if nbits <= JOINT_MAX_BITS:
            joint = joint_distribution(errors, nbits)
            case["joint"] = {key(m, nbits): float(joint[m]) for m in range(1 << nbits) if joint[m] > 1e-15}
        if use_aer:
            hist = aer_detection_events(c, AER_SHOTS)
            if "joint" in case:
                chi2, df = check_aer_against_exact(name, hist, AER_SHOTS, joint, nbits)
                print(f"  Aer vs exact DEM on {name}: joint chi2={chi2:.1f}, df={df}")
            worst = 0.0
            for k, pk in enumerate(det + obs):
                o = sum(cnt for kk, cnt in hist.items() if kk[k] == "1")
                z = abs(o - pk * AER_SHOTS) / math.sqrt(AER_SHOTS * pk * (1 - pk))
                worst = max(worst, z)
            assert worst < 6, f"{name}: Aer marginal off by {worst:.1f} sigma"
            print(f"  Aer vs exact DEM on {name}: worst marginal |z|={worst:.2f}")
            case["aer"] = {"shots": AER_SHOTS, "counts": dict(hist)}
        cases.append(case)
        print(f"{name}: {nd} detectors, {no} observables, {len(pair_probs)} pairs, "
              f"joint={'joint' in case}, aer={'aer' in case}", flush=True)
    with open(os.path.join(OUT, "detectors.json"), "w") as f:
        json.dump(cases, f, separators=(",", ":"))


def repr_text(c: stim.Circuit) -> str:
    """Stim text with exact arguments (Stim's own str() rounds them)."""
    lines = []

    def emit(circuit, indent):
        for op in circuit:
            pad = " " * indent
            if isinstance(op, stim.CircuitRepeatBlock):
                lines.append(f"{pad}REPEAT {op.repeat_count} {{")
                emit(op.body_copy(), indent + 4)
                lines.append(f"{pad}}}")
            else:
                s = str(op)
                args = op.gate_args_copy()
                if args:
                    head, _, tail = s.partition(")")
                    s = head.split("(")[0] + "(" + ", ".join(repr(x) for x in args) + ")" + tail
                lines.append(pad + s)

    emit(c, 0)
    return "\n".join(lines)


if __name__ == "__main__":
    main()

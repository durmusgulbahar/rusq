"""Rotated surface code under Z-biased data noise: Stim vs Rusq vs Qiskit Aer.

Noise: every round, each data qubit gets PAULI_CHANNEL_1(px, py, pz) with total
q = px + py + pz = Q and Z weight w = pz / q (px = py); gates, resets and measurements
get p = P (Stim's after_clifford_depolarization, after_reset_flip_probability,
before_measure_flip_probability). w = 1/3 is depolarizing, w = 1 is pure dephasing.
Both memory bases: Z errors flip the X-basis logical, X/Y errors the Z-basis one.

For each (basis, d, w):
- the detector error models of Stim and Rusq must be equal (up to Stim's rounding);
- detection events per shot of Stim, Rusq (and Aer) vs the exact value from the model;
- Rusq Matching on Stim's samples must predict exactly what PyMatching predicts;
- logical error rates: Stim + PyMatching vs Rusq's own sampling + decoding (two
  independent samples, z of the difference), and Aer + PyMatching at d = 3, 5;
- times of sampling, model, decoding (Rusq on 1 thread and all cores).

Every configuration gets its own seeds, far apart: Aer seeds shot i with seed + i, so
seed k + 1 repeats the shots of seed k shifted by one, and equal seeds across circuits
would correlate the results of all configurations.

Needs the Python bindings:  (cd rusq_py && VIRTUAL_ENV=../.venv ../.venv/bin/maturin develop --release)
Run from the repo root:     .venv/bin/python -I benchmarks/surface_bias/compare.py
"""

import json
import os
import sys
import time

import numpy as np
import pymatching
import stim
from qiskit import QuantumCircuit
from qiskit_aer import AerSimulator
from qiskit_aer.noise import depolarizing_error, pauli_error

import rusq

P, Q = 0.001, 0.01
MARK = 0.0123456  # placeholder data-noise probability, replaced by the biased channel
DISTANCES = [3, 5, 7, 9]
WEIGHTS = [1 / 3, 0.5, 0.9, 1.0]
SHOTS = 200_000
AER = {3: 20_000, 5: 4_000}  # distance -> shots (Aer samples one shot at a time)


def circuit_text(basis: str, d: int, w: float) -> str:
    c = stim.Circuit.generated(f"surface_code:rotated_memory_{basis}", distance=d, rounds=d,
                               after_clifford_depolarization=P, after_reset_flip_probability=P,
                               before_measure_flip_probability=P,
                               before_round_data_depolarization=MARK)
    pz, pxy = w * Q, (1 - w) * Q / 2
    text = str(c)
    assert f"DEPOLARIZE1({MARK})" in text
    return text.replace(f"DEPOLARIZE1({MARK})", f"PAULI_CHANNEL_1({pxy!r}, {pxy!r}, {pz!r})")


def exact_events_per_shot(dem: stim.DetectorErrorModel) -> float:
    """Sum over detectors of P(fires): each detector is the XOR of independent errors."""
    keep = np.ones(dem.num_detectors)
    for inst in dem.flattened():
        if inst.type == "error":
            for t in inst.targets_copy():
                if t.is_relative_detector_id():
                    keep[t.val] *= 1 - 2 * inst.args_copy()[0]
    return float(((1 - keep) / 2).sum())


def z_mean(per_shot: np.ndarray, exact: float) -> float:
    return float((per_shot.mean() - exact) / (per_shot.std(ddof=1) / np.sqrt(len(per_shot))))


def z_two(k1: int, n1: int, k2: int, n2: int) -> float:
    p = (k1 + k2) / (n1 + n2)
    se = np.sqrt(max(p * (1 - p), 1e-300) * (1 / n1 + 1 / n2))
    return float((k1 / n1 - k2 / n2) / se) if k1 + k2 else 0.0


def to_qiskit(c: stim.Circuit) -> QuantumCircuit:
    """Gate by gate, every noise channel as a Pauli QuantumError in place."""
    qc = QuantumCircuit(c.num_qubits, c.num_measurements)
    m = 0
    for inst in c.flattened():
        name, qs, args = inst.name, [t.value for t in inst.targets_copy()], inst.gate_args_copy()
        if name in ("DETECTOR", "OBSERVABLE_INCLUDE", "QUBIT_COORDS", "SHIFT_COORDS", "TICK"):
            continue
        for q in qs if name not in ("CX", "DEPOLARIZE2") else []:
            if name == "R":
                qc.reset(q)
            elif name == "RX":
                qc.reset(q)
                qc.h(q)
            elif name == "H":
                qc.h(q)
            elif name in ("M", "MR"):
                qc.measure(q, m)
                m += 1
                if name == "MR":
                    qc.reset(q)
            elif name == "MX":
                qc.h(q)
                qc.measure(q, m)
                qc.h(q)
                m += 1
            elif name == "X_ERROR":
                qc.append(pauli_error([("X", args[0]), ("I", 1 - args[0])]), [q])
            elif name == "Z_ERROR":
                qc.append(pauli_error([("Z", args[0]), ("I", 1 - args[0])]), [q])
            elif name == "DEPOLARIZE1":
                qc.append(depolarizing_error(4 / 3 * args[0], 1), [q])  # Stim: p = P(X or Y or Z)
            elif name == "PAULI_CHANNEL_1":
                px, py, pz = args
                qc.append(pauli_error([("X", px), ("Y", py), ("Z", pz), ("I", 1 - px - py - pz)]), [q])
            else:
                raise ValueError(f"no translation for {name}")
        if name == "CX":
            for a, b in zip(qs[::2], qs[1::2]):
                qc.cx(a, b)
        elif name == "DEPOLARIZE2":
            for a, b in zip(qs[::2], qs[1::2]):
                qc.append(depolarizing_error(16 / 15 * args[0], 2), [a, b])
    assert m == c.num_measurements
    return qc


def timed(f):
    t = time.perf_counter()
    r = f()
    return time.perf_counter() - t, r


def main():
    rows = []
    config = 0
    for basis in ["z", "x"]:
        for d in DISTANCES:
            for w in WEIGHTS:
                config += 1
                seed = 1_000_003 * config
                text = circuit_text(basis, d, w)
                sc, rc = stim.Circuit(text), rusq.Circuit(text)
                r = {"basis": basis, "d": d, "w": round(w, 3)}

                # Detector error models: equal, and how long each takes.
                r["stim_dem_s"], sdem = timed(lambda: sc.detector_error_model(decompose_errors=True))
                r["rusq_dem_s"], rdem = timed(lambda: rc.detector_error_model(decompose_errors=True))
                r["dem_equal"] = stim.DetectorErrorModel(str(rdem)).approx_equals(sdem, atol=1e-12)
                exact = exact_events_per_shot(sdem)
                r["exact_events"] = exact

                # Sampling: detection events per shot vs the exact value.
                r["stim_sample_s"], (sd, so) = timed(
                    lambda: sc.compile_detector_sampler(seed=seed).sample(SHOTS, separate_observables=True))
                r["rusq_sample_s"], (rd, ro) = timed(
                    lambda: rc.compile_detector_sampler(seed=seed + 1).sample(SHOTS, separate_observables=True))
                r["stim_events_z"] = z_mean(sd.sum(axis=1), exact)
                r["rusq_events_z"] = z_mean(rd.sum(axis=1), exact)

                # Decoding Stim's samples: identical predictions, and the times.
                pm = pymatching.Matching.from_detector_error_model(sdem)
                m = rusq.Matching(rdem)
                r["pymatching_s"], pp = timed(lambda: pm.decode_batch(sd))
                r["rusq_decode_1t_s"], p1 = timed(lambda: m.decode_batch(sd, threads=1))
                r["rusq_decode_s"], pa = timed(lambda: m.decode_batch(sd))
                r["same_predictions"] = bool(np.array_equal(pp, p1) and np.array_equal(pp, pa))

                # Logical errors: Stim + PyMatching vs Rusq sampling + Rusq decoding.
                r["stim_errors"] = int(np.any(pp != so, axis=1).sum())
                r["rusq_errors"] = int(np.any(m.decode_batch(rd) != ro, axis=1).sum())
                r["errors_z"] = z_two(r["rusq_errors"], SHOTS, r["stim_errors"], SHOTS)
                r["rusq_estimate_s"], est = timed(lambda: rusq.estimate(rc, SHOTS, seed=seed + 2))
                r["rusq_estimate_errors"] = est["errors"]

                # Qiskit Aer (stabilizer): independent simulator, small distances only.
                if d in AER:
                    n = AER[d]
                    qc = to_qiskit(sc)
                    sim = AerSimulator(method="stabilizer", seed_simulator=seed + 500_000)
                    r["aer_s"], mem = timed(lambda: sim.run(qc, shots=n, memory=True).result().get_memory())
                    meas = np.array([[ch == "1" for ch in reversed(s)] for s in mem], dtype=np.bool_)
                    ad, ao = sc.compile_m2d_converter().convert(measurements=meas, separate_observables=True)
                    r["aer_shots"] = n
                    r["aer_events_z"] = z_mean(ad.sum(axis=1), exact)
                    r["aer_errors"] = int(np.any(pm.decode_batch(ad) != ao, axis=1).sum())
                    r["aer_vs_stim_errors_z"] = z_two(r["aer_errors"], n, r["stim_errors"], SHOTS)
                    r["stim_shots_aer_n_s"] = r["stim_sample_s"] * n / SHOTS
                rows.append(r)
                print(json.dumps(r), flush=True)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "results.json"), "w") as f:
        json.dump({"P": P, "Q": Q, "shots": SHOTS, "rows": rows}, f, indent=1)


if __name__ == "__main__":
    sys.exit(main())

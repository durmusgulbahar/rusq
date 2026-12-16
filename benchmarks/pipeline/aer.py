"""Noisy surface-code sampling: Qiskit Aer (stabilizer method) vs Stim vs Rusq (step 6).

Each circuit is translated gate by gate from Stim to Qiskit, with every noise channel as
a Pauli `QuantumError` instruction in place. Aer samples measurements one shot at a time;
Stim's m2d converter turns them into detection events. The mean number of detection
events per shot must agree between all three tools, so this is also a correctness check
of Rusq against an independent simulator: each mean is compared with the exact expected
value from the detector error model (z = (mean - exact) / standard error).

Run from the repo root:  .venv/bin/python -I benchmarks/pipeline/aer.py
"""

import json
import os
import subprocess
import sys
import tempfile
import time

import numpy as np
import stim
from qiskit import QuantumCircuit
from qiskit_aer import AerSimulator
from qiskit_aer.noise import depolarizing_error, pauli_error

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RUSQ = os.path.join(ROOT, "target", "release", "examples", "pipeline")
CONFIGS = [(3, 0.01, 20_000), (5, 0.01, 5_000), (7, 0.01, 2_000)]  # (distance, p, shots)


def to_qiskit(c: stim.Circuit) -> QuantumCircuit:
    qc = QuantumCircuit(c.num_qubits, c.num_measurements)
    m = 0
    for inst in c.flattened():
        name, qs = inst.name, [t.value for t in inst.targets_copy()]
        args = inst.gate_args_copy()
        if name in ("DETECTOR", "OBSERVABLE_INCLUDE", "QUBIT_COORDS", "SHIFT_COORDS", "TICK"):
            continue
        if name == "R":
            for q in qs:
                qc.reset(q)
        elif name == "H":
            for q in qs:
                qc.h(q)
        elif name == "CX":
            for a, b in zip(qs[::2], qs[1::2]):
                qc.cx(a, b)
        elif name in ("M", "MR"):
            for q in qs:
                qc.measure(q, m)
                m += 1
                if name == "MR":
                    qc.reset(q)
        elif name == "X_ERROR":
            err = pauli_error([("X", args[0]), ("I", 1 - args[0])])
            for q in qs:
                qc.append(err, [q])
        elif name == "DEPOLARIZE1":
            err = depolarizing_error(4 / 3 * args[0], 1)  # Stim's p is the chance of X, Y or Z
            for q in qs:
                qc.append(err, [q])
        elif name == "DEPOLARIZE2":
            err = depolarizing_error(16 / 15 * args[0], 2)
            for a, b in zip(qs[::2], qs[1::2]):
                qc.append(err, [a, b])
        else:
            raise ValueError(f"no translation for {name}")
    assert m == c.num_measurements
    return qc


def exact_events_per_shot(c: stim.Circuit) -> float:
    """Sum over detectors of P(detector fires): the XOR of independent errors."""
    keep = np.ones(c.num_detectors)  # prod(1 - 2p) over the errors touching each detector
    for inst in c.detector_error_model().flattened():
        if inst.type == "error":
            for t in inst.targets_copy():
                if t.is_relative_detector_id():
                    keep[t.val] *= 1 - 2 * inst.args_copy()[0]
    return float(((1 - keep) / 2).sum())


def main():
    subprocess.run(["cargo", "build", "--release", "-q", "-p", "rusq_decode", "--example", "pipeline"],
                   cwd=ROOT, check=True)
    print("| circuit | shots | tool | seconds | µs/shot | detection events/shot | z vs exact |")
    print("|---|---|---|---|---|---|---|")
    for d, p, shots in CONFIGS:
        c = stim.Circuit.generated("surface_code:rotated_memory_z", distance=d, rounds=d,
                                   after_clifford_depolarization=p, after_reset_flip_probability=p,
                                   before_measure_flip_probability=p, before_round_data_depolarization=p)
        name = f"d={d} r={d} p={p}"
        exact = exact_events_per_shot(c)
        print(f"| {name} | | exact (from the DEM) | | | {exact:.3f} | |")

        def row(tool, secs, per_shot):
            """per_shot: detection events of each shot."""
            mean = per_shot.mean()
            z = (mean - exact) / (per_shot.std(ddof=1) / np.sqrt(len(per_shot)))
            print(f"| {name} | {len(per_shot)} | {tool} | {secs:.3f} | {secs / len(per_shot) * 1e6:.1f} | "
                  f"{mean:.3f} | {z:+.2f} |", flush=True)

        qc = to_qiskit(c)
        conv = c.compile_m2d_converter()
        for threads in [1, 0]:
            sim = AerSimulator(method="stabilizer", max_parallel_threads=threads, seed_simulator=1)
            t = time.perf_counter()
            memory = sim.run(qc, shots=shots, memory=True).result().get_memory()
            secs = time.perf_counter() - t
            meas = np.array([[ch == "1" for ch in reversed(s)] for s in memory], dtype=np.bool_)
            dets = conv.convert(measurements=meas, separate_observables=False)
            row(f"Aer stabilizer {'1t' if threads == 1 else 'all cores'}", secs, dets.sum(axis=1))

        sampler = c.compile_detector_sampler(seed=1)
        t = time.perf_counter()
        dets = sampler.sample(shots)
        row("Stim", time.perf_counter() - t, dets.sum(axis=1))

        # Rusq writes the shots as b8; read them back for the per-shot counts.
        with tempfile.TemporaryDirectory() as tmp:
            path, b8 = os.path.join(tmp, "c.stim"), os.path.join(tmp, "d.b8")
            with open(path, "w") as f:
                f.write(str(c))
            for n in [shots, 1_000_000]:
                out = json.loads(subprocess.run([RUSQ, "detect", path, str(n), "1", b8],
                                                capture_output=True, text=True, check=True).stdout)
                dets = stim.read_shot_data_file(path=b8, format="b8", num_detectors=c.num_detectors)
                row("Rusq 1t (time incl. writing b8)", out["seconds"], dets.sum(axis=1))


if __name__ == "__main__":
    sys.exit(main())

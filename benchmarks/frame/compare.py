"""Baseline timing of detection-event sampling: Stim vs Rusq (single thread each).

Run from the repo root: .venv/bin/python benchmarks/frame/compare.py
"""
import json
import os
import subprocess
import tempfile
import time

import stim

CASES = [  # (distance, rounds, p, shots)
    (3, 3, 0.001, 1_000_000),
    (5, 5, 0.001, 1_000_000),
    (11, 11, 0.001, 100_000),
    (21, 21, 0.001, 20_000),
]

subprocess.run(["cargo", "build", "--release", "-q", "-p", "rusq_stab", "--example", "sample_detectors"], check=True)
print("| circuit | detectors | shots | Stim s | Rusq s | Rusq/Stim | mean events/shot Stim | Rusq |")
print("|---|---|---|---|---|---|---|---|")
for d, r, p, shots in CASES:
    c = stim.Circuit.generated("surface_code:rotated_memory_z", distance=d, rounds=r,
                               after_clifford_depolarization=p, after_reset_flip_probability=p,
                               before_measure_flip_probability=p, before_round_data_depolarization=p)
    sampler = c.compile_detector_sampler(seed=1)
    sampler.sample(100)
    t0 = time.perf_counter()
    dets = sampler.sample(shots, bit_packed=True)
    stim_s = time.perf_counter() - t0
    stim_events = sum(bin(b).count("1") for b in dets.tobytes()) / shots
    with tempfile.NamedTemporaryFile("w", suffix=".stim", delete=False) as f:
        f.write(str(c))
    out = subprocess.run(["target/release/examples/sample_detectors", f.name, str(shots)],
                         capture_output=True, text=True, check=True).stdout
    os.unlink(f.name)
    res = json.loads(out)
    print(f"| surface d={d} r={r} p={p} | {c.num_detectors} | {shots} | {stim_s:.3f} | {res['seconds']:.3f} | "
          f"{res['seconds'] / stim_s:.1f}x | {stim_events:.2f} | {res['detection_events'] / shots:.2f} |", flush=True)

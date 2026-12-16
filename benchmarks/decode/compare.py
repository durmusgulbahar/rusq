"""Decoding speed and agreement: Rusq's matching decoder vs PyMatching 2.

Stim samples rotated surface code memory experiments; both decoders decode the same
shots. Rusq builds its own detector error model from the circuit; PyMatching gets
Stim's. Times are decoding only, single thread.

Run from the repo root:  .venv/bin/python -I benchmarks/decode/compare.py
"""

import os
import subprocess
import sys
import tempfile
import time

import numpy as np
import pymatching
import stim

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
EXAMPLE = os.path.join(ROOT, "target", "release", "examples", "decode_b8")
CONFIGS = [  # (distance, p, shots)
    (5, 0.001, 200_000), (5, 0.005, 100_000), (5, 0.01, 100_000),
    (9, 0.001, 100_000), (9, 0.005, 50_000), (9, 0.01, 20_000),
    (13, 0.001, 50_000), (13, 0.005, 20_000),
    (17, 0.001, 20_000), (17, 0.005, 5_000),
    (21, 0.001, 10_000), (21, 0.005, 2_000),
]


def main():
    subprocess.run(["cargo", "build", "--release", "-q", "-p", "rusq_decode", "--example", "decode_b8"],
                   cwd=ROOT, check=True)
    print("| d | p | shots | PyMatching us/shot | Rusq us/shot | Rusq / PyMatching | same prediction | "
          "errors PM | errors Rusq |")
    print("|---|---|---|---|---|---|---|---|---|")
    with tempfile.TemporaryDirectory() as tmp:
        for d, p, shots in CONFIGS:
            c = stim.Circuit.generated("surface_code:rotated_memory_z", distance=d, rounds=d,
                                       after_clifford_depolarization=p, after_reset_flip_probability=p,
                                       before_measure_flip_probability=p, before_round_data_depolarization=p)
            dets, obs = c.compile_detector_sampler(seed=d * 1000 + int(p * 1e4)).sample(
                shots, separate_observables=True)
            paths = [os.path.join(tmp, n) for n in ("c.stim", "dets.b8", "obs.b8")]
            with open(paths[0], "w") as f:
                f.write(str(c))
            stim.write_shot_data_file(data=dets, path=paths[1], format="b8", num_detectors=c.num_detectors)
            stim.write_shot_data_file(data=obs, path=paths[2], format="b8", num_observables=c.num_observables)

            m = pymatching.Matching.from_detector_error_model(c.detector_error_model(decompose_errors=True))
            m.decode_batch(dets[:10])
            t = time.perf_counter()
            pred = m.decode_batch(dets)
            pm = time.perf_counter() - t
            pm_errors = int(np.any(pred != obs, axis=1).sum())

            out = subprocess.run([EXAMPLE, *paths, str(shots)], capture_output=True, text=True, check=True)
            lines = out.stdout.split("\n")
            rusq = float(lines[0].split()[1])
            rusq_errors = int(lines[1].split()[1])
            ours = np.array([int(x, 16) for x in lines[2:2 + shots]])
            theirs = pred[:, 0].astype(int)
            same = float(np.mean(ours == theirs))
            print(f"| {d} | {p} | {shots} | {pm / shots * 1e6:.2f} | {rusq / shots * 1e6:.2f} | "
                  f"{rusq / pm:.2f} | {same:.6f} | {pm_errors} | {rusq_errors} |", flush=True)


if __name__ == "__main__":
    sys.exit(main())

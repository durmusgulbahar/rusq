"""Correlated matching: PyMatching 2.4 vs Rusq on circuit-level noise (step 7).

Both decode the same Stim samples of rotated surface code memory experiments
(SI1000-like uniform depolarizing noise, d rounds), plain and with two-pass correlated
matching. PyMatching: `decode_batch` (C++, one thread), from Stim's decomposed DEM.
Rusq: `decode_b8` on 1 and 8 threads, from its own decomposed DEM. Times are decoding
only. Also prints the logical error counts: correlations should lower them.

Run from the repo root:  .venv/bin/python -I benchmarks/correlated/compare.py
"""
import json
import os
import subprocess
import tempfile
import time

import numpy as np
import pymatching
import stim

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
EX = os.path.join(ROOT, "target", "release", "examples")

CASES = [(5, 0.005, 100_000), (7, 0.005, 50_000), (9, 0.005, 20_000), (11, 0.003, 20_000)]


def rusq(path, dets_path, obs_path, shots, threads, decoder, out):
    r = subprocess.run([os.path.join(EX, "decode_b8"), path, dets_path, obs_path, str(shots),
                        str(threads), decoder, out], capture_output=True, text=True, check=True)
    return json.loads(r.stdout)


def main():
    subprocess.run(["cargo", "build", "--release", "--examples", "-p", "rusq_decode"],
                   cwd=ROOT, check=True, capture_output=True)
    print("| case | decoder | PyMatching s | Rusq 1 thr s | Rusq 8 thr s | PyMatching errors | Rusq errors | same predictions |")
    print("|---|---|---|---|---|---|---|---|")
    for d, p, shots in CASES:
        c = stim.Circuit.generated("surface_code:rotated_memory_x", distance=d, rounds=d,
                                   after_clifford_depolarization=p, after_reset_flip_probability=p,
                                   before_measure_flip_probability=p, before_round_data_depolarization=p)
        dem = c.detector_error_model(decompose_errors=True)
        dets, obs = c.compile_detector_sampler(seed=11).sample(shots, separate_observables=True,
                                                               bit_packed=True)
        actual = np.unpackbits(obs, axis=1, bitorder="little")[:, :1]
        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "c.stim")
            c.to_file(path)
            dets.tofile(os.path.join(tmp, "d.b8"))
            obs.tofile(os.path.join(tmp, "o.b8"))
            for corr in [False, True]:
                m = pymatching.Matching.from_detector_error_model(dem, enable_correlations=corr)
                t = time.perf_counter()
                pred = m.decode_batch(dets, bit_packed_shots=True, enable_correlations=corr)
                pm_s = time.perf_counter() - t
                pm_err = int(np.sum(np.any(pred != actual, axis=1)))
                name = "matching_corr" if corr else "matching"
                out = os.path.join(tmp, "p.bin")
                r1 = rusq(path, os.path.join(tmp, "d.b8"), os.path.join(tmp, "o.b8"), shots, 1, name, out)
                r8 = rusq(path, os.path.join(tmp, "d.b8"), os.path.join(tmp, "o.b8"), shots, 8, name, out)
                mine = np.fromfile(out, dtype=np.uint8)[:, None] & 1
                same = float(np.mean(mine == pred))
                print(f"| d={d} p={p} {shots} shots | {'correlated' if corr else 'plain'} | {pm_s:.2f} | "
                      f"{r1['seconds']:.2f} | {r8['seconds']:.2f} | {pm_err} | {r1['errors']} | {same:.4%} |",
                      flush=True)


main()

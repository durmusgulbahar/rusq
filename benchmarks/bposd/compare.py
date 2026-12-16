"""BP+OSD: ldpc 2.4 vs Rusq on circuit-level noise (step 7).

The same Stim samples go to both. ldpc: `detector_error_model_to_check_matrices` and
`BpOsdDecoder.decode` per shot (as its sinter decoder does), decoding time only.
Rusq: `rusq_decode/examples/decode_bposd.rs` on 1 and 8 threads. Both: min-sum,
scaling 0.625, parallel schedule, max_iter 30, OSD-CS order 4.

Run from the repo root:  .venv/bin/python -I benchmarks/bposd/compare.py
"""
import json
import os
import subprocess
import sys
import tempfile
import time

import numpy as np
import stim
from ldpc import BpOsdDecoder
from ldpc.ckt_noise.dem_matrices import detector_error_model_to_check_matrices

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
EX = os.path.join(ROOT, "target", "release", "examples")
MAX_ITER, OSD, ORDER = 30, "osd_cs", 4


def color(d, r, p):
    return stim.Circuit.generated("color_code:memory_xyz", distance=d, rounds=r, after_clifford_depolarization=p,
                                  before_measure_flip_probability=p, after_reset_flip_probability=p,
                                  before_round_data_depolarization=p)


def bb(code, rounds, p):
    text = subprocess.run([os.path.join(EX, "gen_circuit"), f"css:{code}", "Z", str(rounds), str(p)],
                          capture_output=True, text=True, check=True).stdout
    return stim.Circuit(text)


def main():
    subprocess.run(["cargo", "build", "--release", "-q", "-p", "rusq_stab", "--example", "gen_circuit",
                    "-p", "rusq_decode", "--example", "decode_bposd"], cwd=ROOT, check=True)
    cases = [
        ("color d=3 r=3 p=0.004", color(3, 3, 0.004), 100_000),
        ("color d=5 r=5 p=0.003", color(5, 5, 0.003), 10_000),
        ("BB [[72,12,6]] r=6 p=0.001", bb("bb72", 6, 0.001), 2_000),
    ]
    print("| circuit | shots | columns | ldpc s | ldpc errors | Rusq 1t s | Rusq 8t s | Rusq errors | same prediction |")
    print("|---|---|---|---|---|---|---|---|---|")
    with tempfile.TemporaryDirectory() as tmp:
        for name, c, shots in cases:
            paths = {k: os.path.join(tmp, k) for k in ["c.stim", "d.b8", "o.b8", "p.b8"]}
            with open(paths["c.stim"], "w") as f:
                f.write(str(c))
            dets, obs = c.compile_detector_sampler(seed=3).sample(shots, separate_observables=True)
            stim.write_shot_data_file(data=dets, path=paths["d.b8"], format="b8", num_detectors=c.num_detectors)
            stim.write_shot_data_file(data=obs, path=paths["o.b8"], format="b8", num_observables=c.num_observables)

            mats = detector_error_model_to_check_matrices(c.detector_error_model(), allow_undecomposed_hyperedges=True)
            dec = BpOsdDecoder(mats.check_matrix, error_channel=list(mats.priors), max_iter=MAX_ITER,
                               bp_method="minimum_sum", ms_scaling_factor=0.625, schedule="parallel",
                               osd_method=OSD, osd_order=ORDER)
            om = mats.observables_matrix
            d8 = dets.astype(np.uint8)
            t = time.perf_counter()
            pred = np.array([om @ dec.decode(d8[i]) % 2 for i in range(shots)], dtype=bool)
            ldpc_s = time.perf_counter() - t
            ldpc_errors = int(np.any(pred != obs, axis=1).sum())

            times = {}
            for threads in [1, 8]:
                out = json.loads(subprocess.run(
                    [os.path.join(EX, "decode_bposd"), paths["c.stim"], paths["d.b8"], paths["o.b8"], str(shots),
                     str(threads), str(MAX_ITER), OSD, str(ORDER), paths["p.b8"]],
                    capture_output=True, text=True, check=True).stdout)
                times[threads] = out["seconds"]
            ours = stim.read_shot_data_file(path=paths["p.b8"], format="b8", num_observables=c.num_observables)
            same = float(np.all(ours == pred, axis=1).mean())
            print(f"| {name} | {shots} | {mats.check_matrix.shape[1]} / {out['columns']} | {ldpc_s:.2f} | "
                  f"{ldpc_errors} | {times[1]:.2f} | {times[8]:.2f} | {out['errors']} | {same:.5f} |", flush=True)


if __name__ == "__main__":
    sys.exit(main())

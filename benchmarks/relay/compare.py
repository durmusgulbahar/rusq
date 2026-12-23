"""Relay-BP: IBM's relay-bp 0.3.0 vs Rusq on circuit-level noise (step 7).

Both get the same Stim samples and the same check matrix, built from Rusq's error model
(Stim's differs in the last bits, which Relay-BP can turn into another answer), and the
same settings: gamma0 0.1, memory strengths from
[-0.24, 0.66), pre_iter 80, 100 sets of 60 iterations, stop after 5 converged runs.
relay-bp: `ObservableDecoderRunner.decode_observables_batch` (its Rust core), serial and
with `parallel=True` (rayon, all cores). Rusq: `decode_b8` on 1 and 8 threads.
Times are decoding only.

Run from the repo root:  .venv/bin/python -I benchmarks/relay/compare.py
"""
import json
import os
import subprocess
import sys
import tempfile
import time

import numpy as np
import relay_bp
import stim
from scipy.sparse import csr_matrix

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
EX = os.path.join(ROOT, "target", "release", "examples")
PRE, SETS, SET_ITER, NCONV = 80, 100, 60, 5


def dem_matrices(dem):
    ids, cols, obs, priors = {}, [], [], []
    for inst in dem.flattened():
        if inst.type != "error":
            continue
        p = inst.args_copy()[0]
        dets, o = set(), 0
        for t in inst.targets_copy():
            if t.is_relative_detector_id():
                dets ^= {t.val}
            elif t.is_logical_observable_id():
                o ^= 1 << t.val
        key = (tuple(sorted(dets)), o)
        if key not in ids:
            ids[key] = len(cols)
            cols.append(list(key[0]))
            obs.append(o)
            priors.append(0.0)
        q = priors[ids[key]]
        priors[ids[key]] = q * (1 - p) + p * (1 - q)
    return cols, obs, priors


def bb(code, rounds, p):
    text = subprocess.run([os.path.join(EX, "gen_circuit"), f"css:{code}", "Z", str(rounds), str(p)],
                          capture_output=True, text=True, check=True).stdout
    return stim.Circuit(text)


def rusq_dem(path):
    text = subprocess.run([os.path.join(EX, "dem"), path], capture_output=True, text=True, check=True).stdout
    return stim.DetectorErrorModel(text)


def surface(d, p):
    return stim.Circuit.generated("surface_code:rotated_memory_z", distance=d, rounds=d,
                                  after_clifford_depolarization=p, before_measure_flip_probability=p,
                                  after_reset_flip_probability=p, before_round_data_depolarization=p)


def main():
    subprocess.run(["cargo", "build", "--release", "-q", "-p", "rusq_stab", "--example", "gen_circuit",
                    "--example", "dem", "-p", "rusq_decode", "--example", "decode_b8"], cwd=ROOT, check=True)
    cases = [
        ("surface d=7 r=7 p=0.004", surface(7, 0.004), 3_000),
        ("BB [[72,12,6]] r=6 p=0.003", bb("bb72", 6, 0.003), 2_000),
        ("gross [[144,12,12]] r=12 p=0.003", bb("gross", 12, 0.003), 300),
    ]
    print("| circuit | shots | columns | relay-bp 1t s | relay-bp all-core s | Rusq 1t s | Rusq 8t s | logical errors | same prediction |")
    print("|---|---|---|---|---|---|---|---|---|")
    with tempfile.TemporaryDirectory() as tmp:
        for name, c, shots in cases:
            paths = {k: os.path.join(tmp, k) for k in ["c.stim", "d.b8", "o.b8", "p.b8"]}
            with open(paths["c.stim"], "w") as f:
                f.write(str(c))
            dets, obs = c.compile_detector_sampler(seed=4).sample(shots, separate_observables=True)
            stim.write_shot_data_file(data=dets, path=paths["d.b8"], format="b8", num_detectors=c.num_detectors)
            stim.write_shot_data_file(data=obs, path=paths["o.b8"], format="b8", num_observables=c.num_observables)

            cols, col_obs, priors = dem_matrices(rusq_dem(paths["c.stim"]))
            h = np.zeros((c.num_detectors, len(cols)), dtype=np.uint8)
            a = np.zeros((c.num_observables, len(cols)), dtype=np.uint8)
            for j, rows in enumerate(cols):
                h[rows, j] = 1
                for k in range(c.num_observables):
                    a[k, j] = col_obs[j] >> k & 1
            dec = relay_bp.RelayDecoderF64(csr_matrix(h), error_priors=np.array(priors), gamma0=0.1,
                                           pre_iter=PRE, num_sets=SETS, set_max_iter=SET_ITER, stop_nconv=NCONV)
            runner = relay_bp.ObservableDecoderRunner(dec, csr_matrix(a))
            d8 = dets.astype(np.uint8)
            times = {}
            for label, parallel in [("1", False), ("all", True)]:
                t = time.perf_counter()
                pred = runner.decode_observables_batch(d8, parallel=parallel).astype(bool)
                times[label] = time.perf_counter() - t

            ours = {}
            for threads in [1, 8]:
                out = json.loads(subprocess.run(
                    [os.path.join(EX, "decode_b8"), paths["c.stim"], paths["d.b8"], paths["o.b8"], str(shots),
                     str(threads), f"relay:{PRE}:{SETS}:{SET_ITER}:{NCONV}", paths["p.b8"]],
                    capture_output=True, text=True, check=True).stdout)
                ours[threads] = out["seconds"]
            mine = stim.read_shot_data_file(path=paths["p.b8"], format="b8", num_observables=c.num_observables)
            same = float(np.all(mine == pred, axis=1).mean())
            errors = int(np.any(pred != obs, axis=1).sum())
            print(f"| {name} | {shots} | {len(cols)} / {out['columns']} | {times['1']:.2f} | {times['all']:.2f} | "
                  f"{ours[1]:.2f} | {ours[8]:.2f} | {errors} / {out['errors']} | {same:.5f} |", flush=True)


if __name__ == "__main__":
    sys.exit(main())

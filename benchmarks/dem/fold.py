"""Detector error models with and without loop folding: Rusq vs Stim (step 7).

Rusq: `rusq_stab/examples/dem.rs` (process time and peak RSS from /usr/bin/time -l).
Stim: `Circuit.detector_error_model` in-process (flatten_loops False / True), time only.
Rotated surface code memory, uniform p = 0.001.

Run from the repo root:  .venv/bin/python -I benchmarks/dem/fold.py
"""
import os
import re
import subprocess
import tempfile
import time

import stim

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
EX = os.path.join(ROOT, "target", "release", "examples", "dem")


def rusq(path, fold):
    r = subprocess.run(["/usr/bin/time", "-l", EX, path] + (["fold"] if fold else []), capture_output=True, text=True,
                       check=True)
    real = float(re.search(r"([\d.]+) real", r.stderr).group(1))
    rss = int(re.search(r"(\d+)\s+maximum resident set size", r.stderr).group(1)) / 1e6
    return real, rss, r.stdout.count("\n")


def stim_time(c, flatten):
    t = time.perf_counter()
    d = c.detector_error_model(flatten_loops=flatten)
    return time.perf_counter() - t, len(str(d).splitlines())


def main():
    subprocess.run(["cargo", "build", "--release", "-q", "-p", "rusq_stab", "--example", "dem"], cwd=ROOT, check=True)
    print("| d | rounds | Rusq folded | Rusq flat | Stim folded | Stim flat | lines folded / flat |")
    print("|---|---|---|---|---|---|---|")
    with tempfile.TemporaryDirectory() as tmp:
        for d, r in [(5, 10), (11, 100), (21, 21), (21, 1000), (11, 100000)]:
            c = stim.Circuit.generated("surface_code:rotated_memory_z", distance=d, rounds=r,
                                       after_clifford_depolarization=0.001, before_measure_flip_probability=0.001,
                                       after_reset_flip_probability=0.001, before_round_data_depolarization=0.001)
            path = os.path.join(tmp, "c.stim")
            with open(path, "w") as f:
                f.write(str(c))
            ft, fm, fl = rusq(path, True)
            sf, sfl = stim_time(c, False)
            if r <= 1000:
                nt, nm, nl = rusq(path, False)
                sn, _ = stim_time(c, True)
                flat = f"{nt:.2f} s, {nm:.0f} MB"
                stim_flat = f"{sn:.2f} s"
            else:
                flat, stim_flat, nl = "—", "—", "—"
            print(f"| {d} | {r} | {ft:.2f} s, {fm:.0f} MB | {flat} | {sf:.2f} s | {stim_flat} | {fl} / {nl} |",
                  flush=True)


if __name__ == "__main__":
    main()

"""Time and peak memory of each QEC pipeline stage: Stim + PyMatching vs Rusq (step 6).

Stages, on rotated surface code memory circuits (r = d, the same p for every noise kind):
- dem:    `stim analyze_errors --decompose_errors` (with and without --fold_loops) vs Rusq.
- detect: `stim detect --out_format b8` to a file vs Rusq writing the same b8 bytes
          (1 and 8 threads), plus Rusq sampling in memory without writing.
- decode: PyMatching `decode_batch` on the b8 file (bit-packed) vs Rusq (1 and 8 threads).
          Decoding time only; memory includes holding the shots.
- full:   sample + decode in one process. Python: Stim sampler + PyMatching on the whole
          bit-packed array (the usual way). Rusq: batch by batch (streaming).

Peak memory is the maximum resident set size from /usr/bin/time -l (whole process,
so Python's runs include the interpreter with stim, pymatching and numpy loaded; that
baseline is printed first). Every process runs alone, one after the other.

Run from the repo root:  .venv/bin/python -I benchmarks/pipeline/compare.py
"""

import json
import os
import re
import subprocess
import sys
import tempfile

import stim

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
PY = sys.executable
STIM = os.path.join(os.path.dirname(PY), "stim")
RUSQ = os.path.join(ROOT, "target", "release", "examples", "pipeline")
CONFIGS = [  # (distance, p, shots)
    (5, 0.001, 1_000_000),
    (11, 0.001, 200_000),
    (11, 0.005, 50_000),
    (21, 0.001, 50_000),
]

DECODE_PY = """
import json, sys, time, pymatching, stim
c = stim.Circuit(open(sys.argv[1]).read())
m = pymatching.Matching.from_detector_error_model(c.detector_error_model(decompose_errors=True))
dets = stim.read_shot_data_file(path=sys.argv[2], format="b8", num_detectors=c.num_detectors, bit_packed=True)
t = time.perf_counter()
pred = m.decode_batch(dets, bit_packed_shots=True)
print(json.dumps({"seconds": time.perf_counter() - t, "predicted_flips": int(pred.any(axis=1).sum())}))
"""

FULL_PY = """
import json, sys, time, numpy as np, pymatching, stim
c = stim.Circuit(open(sys.argv[1]).read())
t = time.perf_counter()
m = pymatching.Matching.from_detector_error_model(c.detector_error_model(decompose_errors=True))
dets, obs = c.compile_detector_sampler(seed=1).sample(int(sys.argv[2]), separate_observables=True, bit_packed=True)
pred = m.decode_batch(dets, bit_packed_shots=True, bit_packed_predictions=True)
errors = int(np.any(pred != obs, axis=1).sum())
print(json.dumps({"seconds": time.perf_counter() - t, "errors": errors}))
"""

BASELINE_PY = "import numpy, pymatching, stim"


def run(cmd):
    """Runs cmd under /usr/bin/time -l; returns (stdout, peak RSS in MB)."""
    r = subprocess.run(["/usr/bin/time", "-l", *cmd], capture_output=True, text=True, check=True)
    rss = int(re.search(r"(\d+)\s+maximum resident set size", r.stderr).group(1))
    return r.stdout, rss / 2**20


def seconds(out):
    return json.loads(out.strip().splitlines()[-1])["seconds"]


def timed(cmd):
    """Wall time measured around the command (for the Stim CLI, which prints no timing)."""
    import time
    t = time.perf_counter()
    out, rss = run(cmd)
    return time.perf_counter() - t, rss, out


def main():
    subprocess.run(["cargo", "build", "--release", "-q", "-p", "rusq_decode", "--example", "pipeline"],
                   cwd=ROOT, check=True)
    _, base = run([PY, "-I", "-c", BASELINE_PY])
    _, stim_base = run([STIM, "help"])
    print(f"Baselines: python + stim + pymatching + numpy imported = {base:.0f} MB; "
          f"`stim help` = {stim_base:.0f} MB\n")
    print("| circuit | shots | stage | tool | seconds | peak MB |")
    print("|---|---|---|---|---|---|")
    with tempfile.TemporaryDirectory() as tmp:
        for d, p, shots in CONFIGS:
            c = stim.Circuit.generated("surface_code:rotated_memory_z", distance=d, rounds=d,
                                       after_clifford_depolarization=p, after_reset_flip_probability=p,
                                       before_measure_flip_probability=p, before_round_data_depolarization=p)
            path = os.path.join(tmp, "c.stim")
            b8 = os.path.join(tmp, "d.b8")
            with open(path, "w") as f:
                f.write(str(c))
            name = f"d={d} p={p}"
            rows = []

            def row(stage, tool, secs, rss):
                rows.append((stage, tool, secs, rss))
                print(f"| {name} | {shots} | {stage} | {tool} | {secs:.3f} | {rss:.0f} |", flush=True)

            # dem
            s, rss, _ = timed([STIM, "analyze_errors", "--decompose_errors", "--in", path, "--out", os.devnull])
            row("dem", "stim CLI", s, rss)
            s, rss, _ = timed([STIM, "analyze_errors", "--decompose_errors", "--fold_loops", "--in", path,
                               "--out", os.devnull])
            row("dem", "stim CLI --fold_loops", s, rss)
            out, rss = run([RUSQ, "dem", path])
            row("dem", "Rusq", seconds(out), rss)

            # detect
            s, rss, _ = timed([STIM, "detect", "--shots", str(shots), "--seed", "1", "--in", path,
                               "--out", b8, "--out_format", "b8"])
            row("detect -> b8", "stim CLI", s, rss)
            stim_bytes = open(b8, "rb").read()
            for threads in [1, 8]:
                out, rss = run([RUSQ, "detect", path, str(shots), str(threads), b8])
                row("detect -> b8", f"Rusq {threads}t", seconds(out), rss)
            assert os.path.getsize(b8) == len(stim_bytes)
            for threads in [1, 8]:
                out, rss = run([RUSQ, "detect", path, str(shots), str(threads), "-"])
                row("detect (in memory)", f"Rusq {threads}t", seconds(out), rss)

            # decode the same file (Stim's samples)
            with open(b8, "wb") as f:
                f.write(stim_bytes)
            out, rss = run([PY, "-I", "-c", DECODE_PY, path, b8])
            row("decode b8", "PyMatching", seconds(out), rss)
            pm_flips = json.loads(out)["predicted_flips"]
            for threads in [1, 8]:
                out, rss = run([RUSQ, "decode", path, b8, str(shots), str(threads)])
                row("decode b8", f"Rusq {threads}t", seconds(out), rss)
                assert json.loads(out)["predicted_flips"] == pm_flips, "predictions differ"

            # full pipeline
            out, rss = run([PY, "-I", "-c", FULL_PY, path, str(shots)])
            row("full", "Stim + PyMatching", seconds(out), rss)
            for threads in [1, 8]:
                out, rss = run([RUSQ, "stream", path, str(shots), str(threads)])
                row("full (streaming)", f"Rusq {threads}t", seconds(out), rss)


if __name__ == "__main__":
    sys.exit(main())

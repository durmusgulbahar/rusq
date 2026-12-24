"""Alternating runs of three builds of decode_shots on the rows the main runs left unclear."""
import json, os, subprocess, sys, tempfile, statistics as st, numpy as np, stim
bins = dict(zip(("5b115c2", "71d1953", "22d1699"), sys.argv[1:4])); ROUNDS = 12
ROWS = [("repetition_code:memory", 25, .001, "plain", 100000), ("repetition_code:memory", 101, .001, "plain", 100000), ("repetition_code:memory", 101, .01, "plain", 20000),
        ("surface_code:rotated_memory_x", 13, .005, "plain", 3000), ("surface_code:rotated_memory_x", 25, .001, "plain", 4000), ("surface_code:rotated_memory_x", 25, .001, "correlated", 1500),
        ("surface_code:rotated_memory_x", 25, .005, "plain", 400), ("surface_code:rotated_memory_x", 25, .005, "correlated", 200)]
print("median us per shot; change = median over rounds of (build / 5b115c2), [middle half]; three repeats per process, median taken")
for kind, d, p, mode, shots in ROWS:
    c = stim.Circuit.generated(kind, distance=d, rounds=d, after_clifford_depolarization=p, before_measure_flip_probability=p, after_reset_flip_probability=p, before_round_data_depolarization=p)
    with tempfile.TemporaryDirectory() as t:
        dem = c.detector_error_model(decompose_errors=True); open(t + "/m.dem", "w").write(str(dem))
        c.compile_detector_sampler(seed=2026).sample(shots, bit_packed=True).tofile(t + "/s.b8")
        T = {k: [] for k in bins}; preds = set()
        for i in range(ROUNDS):
            ks = list(bins); ks = ks[i % 3:] + ks[:i % 3]
            for k in ks:
                r = json.loads(subprocess.run([bins[k], t + "/m.dem", t + "/s.b8", str(dem.num_detectors), t + "/o", mode, "--repeats", "3"], capture_output=True, text=True, check=True).stdout)
                T[k].append(st.median(r["decode_s"]) / shots * 1e6); preds.add(open(t + "/o").read())
    line = f"{kind.split(':')[0]} d={d} p={p} {mode}: " + ", ".join(f"{k} {st.median(v):.3f}" for k, v in T.items())
    for k in ("71d1953", "22d1699"):
        q = sorted(a / b for a, b in zip(T[k], T["5b115c2"])); line += f" | {k} change {st.median(q):.3f} [{q[3]:.3f}-{q[8]:.3f}]"
    print(line + f" | same predictions {len(preds) == 1}", flush=True)

"""Mean detection events per shot: exact value from Stim's error model, Stim, Rusq."""
import json, subprocess, sys, numpy as np, stim
for d, shots in ((3, 1_000_000), (5, 1_000_000), (11, 100_000), (21, 20_000)):
    p = .001
    c = stim.Circuit.generated("surface_code:rotated_memory_z", distance=d, rounds=d, after_clifford_depolarization=p, after_reset_flip_probability=p, before_measure_flip_probability=p, before_round_data_depolarization=p)
    q = np.ones(c.num_detectors)
    for i in c.detector_error_model().flattened():
        if i.type == "error":
            for t in i.targets_copy():
                if t.is_relative_detector_id(): q[t.val] *= 1 - 2 * i.args_copy()[0]
    exact = ((1 - q) / 2).sum()
    n = c.compile_detector_sampler(seed=1).sample(shots).sum(axis=1)
    c.to_file(sys.argv[2]); r = json.loads(subprocess.run([sys.argv[1], sys.argv[2], str(shots)], capture_output=True, text=True, check=True).stdout)["detection_events"] / shots
    se = n.std() / shots ** .5
    print(f"d={d} exact {exact:.4f} | Stim {n.mean():.4f} ({(n.mean()-exact)/se:+.1f} standard errors) | Rusq {r:.4f} ({(r-exact)/se:+.1f}) | standard error {se:.4f}")

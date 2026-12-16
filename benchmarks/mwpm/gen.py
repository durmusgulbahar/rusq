"""Builds MWPM benchmark problems with Stim and decodes them with PyMatching.

For each config: a rotated surface code memory circuit (Stim's standard circuit
noise), its matching graph (via PyMatching, so both decoders see the same graph),
sampled detection events, and PyMatching's predictions and timing.

Edge weights are discretized exactly like PyMatching does internally
(2^24 levels, see user_graph.cc), so fusion-blossom solves the same integer problem.

Run: ../../.venv/bin/python gen.py   (writes data/*.json)
"""

import json
import os
import sys
import time

import numpy as np
import pymatching
import stim

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT, exist_ok=True)
NUM_DISTINCT_WEIGHTS = 1 << 24

CONFIGS = [  # (distance, p, shots)
    (5, 0.001, 200_000),
    (5, 0.005, 100_000),
    (9, 0.001, 100_000),
    (9, 0.005, 50_000),
    (13, 0.001, 50_000),
    (13, 0.005, 20_000),
    (17, 0.001, 20_000),
    (17, 0.005, 10_000),
]


def main():
    for d, p, shots in CONFIGS:
        c = stim.Circuit.generated(
            "surface_code:rotated_memory_z",
            distance=d,
            rounds=d,
            after_clifford_depolarization=p,
            after_reset_flip_probability=p,
            before_measure_flip_probability=p,
            before_round_data_depolarization=p,
        )
        dem = c.detector_error_model(decompose_errors=True)
        m = pymatching.Matching.from_detector_error_model(dem)

        raw = m.edges()
        max_w = max(abs(e[2]["weight"]) for e in raw)
        scale = (NUM_DISTINCT_WEIGHTS - 1) / max_w
        edges = []
        for u, v, data in raw:
            w_int = 2 * round(data["weight"] * scale)  # PyMatching stores half-edge weights; doubled = even
            obs = sum(1 << f for f in data["fault_ids"])
            edges.append([u, -1 if v is None else v, w_int, obs])

        sampler = c.compile_detector_sampler(seed=12345)
        dets, actual = sampler.sample(shots, separate_observables=True)

        m.decode_batch(dets[:100])  # warm up
        t0 = time.perf_counter()
        pred = m.decode_batch(dets)
        pm_seconds = time.perf_counter() - t0

        defects = [np.flatnonzero(row).tolist() for row in dets]
        name = f"d{d}_p{p}"
        with open(os.path.join(OUT, name + ".json"), "w") as f:
            json.dump(
                {
                    "name": name,
                    "num_detectors": dem.num_detectors,
                    "edges": edges,
                    "defects": defects,
                    "actual": actual[:, 0].astype(int).tolist(),
                    "pymatching_pred": pred[:, 0].astype(int).tolist(),
                    "pymatching_seconds": pm_seconds,
                },
                f,
                separators=(",", ":"),
            )
        mean_defects = float(np.mean([len(x) for x in defects]))
        ler = float(np.mean(pred[:, 0] != actual[:, 0]))
        print(f"{name}: dets={dem.num_detectors} edges={len(edges)} shots={shots} "
              f"defects/shot={mean_defects:.1f} pymatching LER={ler:.5f} "
              f"time={pm_seconds:.3f}s ({pm_seconds / shots * 1e6:.2f} us/shot)", flush=True)


if __name__ == "__main__":
    sys.exit(main())

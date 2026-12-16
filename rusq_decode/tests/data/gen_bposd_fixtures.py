"""Writes bposd.json: ldpc 2.4 (BpDecoder, BpOsdDecoder) results for the BP+OSD tests.

Run from the repo root:  .venv/bin/python -I rusq_decode/tests/data/gen_bposd_fixtures.py

Sections:
- bp: BP alone on parity-check matrices (BB [[72,12,6]], surface code, random sparse),
  every method/schedule/scaling; decoding, convergence, iterations and all LLRs.
- osd: BP+OSD with OSD-0, combination sweep and exhaustive, few BP iterations so OSD runs
  often; the decoding, whether OSD ran, and whether BP's LLRs had ties (ldpc sorts them
  with the unstable qsort, so tied columns may come in any order).
- dems: Stim circuits (color, surface, repetition codes; no decomposition), ldpc's
  check matrices from `detector_error_model_to_check_matrices`, and predictions.
"""
import json
import os
import random

import numpy as np
import scipy.sparse
import stim
from ldpc import BpDecoder, BpOsdDecoder
from ldpc.ckt_noise.dem_matrices import detector_error_model_to_check_matrices

rng = random.Random(11)
np_rng = np.random.default_rng(11)


def bb72_hx():
    l, m = 6, 6
    def term(var, p, r):
        i, j = divmod(r, m)
        return ((i + p) % l) * m + j if var == "x" else i * m + (j + p) % m
    a = [("x", 3), ("y", 1), ("y", 2)]
    b = [("y", 3), ("x", 1), ("x", 2)]
    h = np.zeros((l * m, 2 * l * m), dtype=np.uint8)
    for r in range(l * m):
        for t in a:
            h[r, term(*t, r)] = 1
        for t in b:
            h[r, l * m + term(*t, r)] = 1
    return h


def surface_hz(d):
    # Z checks of the unrotated surface code: hypergraph product of repetition codes.
    h = np.zeros((d - 1, d), dtype=np.uint8)
    for i in range(d - 1):
        h[i, i] = h[i, i + 1] = 1
    hz = np.hstack([np.kron(np.eye(d, dtype=np.uint8), h), np.kron(h.T, np.eye(d - 1, dtype=np.uint8))])
    return hz % 2


def random_matrix():
    m, n = rng.randint(4, 24), rng.randint(6, 40)
    h = np.zeros((m, n), dtype=np.uint8)
    for j in range(n):
        for r in rng.sample(range(m), rng.randint(0, min(4, m))):
            h[r, j] = 1
    return h


def finite_or_text(x):
    """JSON has no infinities or NaN: write those as text ("inf", "-inf", "nan")."""
    x = float(x)
    return x if np.isfinite(x) else str(x)


def columns(h):
    return [[int(r) for r in np.nonzero(h[:, j])[0]] for j in range(h.shape[1])]


def priors_for(n, kind):
    if kind == "uniform":
        return [0.05] * n
    return [float(x) for x in np_rng.uniform(0.005, 0.3, n)]


def syndromes(h, priors, count):
    out = []
    for _ in range(count):
        e = (np_rng.random(h.shape[1]) < np.array(priors)).astype(np.uint8)
        if rng.random() < 0.3:  # heavier errors, so BP fails more often
            e |= (np_rng.random(h.shape[1]) < 0.15).astype(np.uint8)
        out.append((h @ e % 2).astype(np.uint8))
    return out


matrices = [("bb72", bb72_hx()), ("surface5", surface_hz(5))] + [(f"random{i}", random_matrix()) for i in range(6)]
bp_cases, osd_cases = [], []
for name, h in matrices:
    n = h.shape[1]
    for prior_kind in ["uniform", "random"]:
        priors = priors_for(n, prior_kind)
        synds = syndromes(h, priors, 12)
        for method in ["product_sum", "minimum_sum"]:
            for schedule in ["parallel", "serial"]:
                for ms in ([1.0, 0.625, 0.0] if method == "minimum_sum" else [1.0]):
                    for max_iter in [1, 4, 0]:
                        d = BpDecoder(scipy.sparse.csr_matrix(h), error_channel=priors, max_iter=max_iter,
                                      bp_method=method, ms_scaling_factor=ms, schedule=schedule,
                                      input_vector_type="syndrome")
                        shots = []
                        for s in synds:
                            dec = d.decode(s)
                            shots.append({"syndrome": [int(i) for i in np.nonzero(s)[0]],
                                          "decoding": [int(i) for i in np.nonzero(dec)[0]],
                                          "converged": bool(d.converge), "iterations": int(d.iter),
                                          "llr": [finite_or_text(x) for x in d.log_prob_ratios]})
                        bp_cases.append({"name": f"{name}/{prior_kind}", "m": int(h.shape[0]), "columns": columns(h),
                                         "priors": priors, "bp_method": method, "schedule": schedule,
                                         "ms_scaling_factor": ms, "max_iter": max_iter, "shots": shots})
        for osd_method, order in [("osd0", 0), ("osd_cs", 0), ("osd_cs", 3), ("osd_cs", 8), ("osd_e", 2), ("osd_e", 5)]:
            for method, schedule, max_iter in [("minimum_sum", "parallel", 2), ("product_sum", "serial", 1),
                                               ("minimum_sum", "serial", 0)]:
                d = BpOsdDecoder(scipy.sparse.csr_matrix(h), error_channel=priors, max_iter=max_iter,
                                 bp_method=method, ms_scaling_factor=0.625, schedule=schedule,
                                 osd_method=osd_method, osd_order=order)
                shots = []
                for s in synds + syndromes(h, priors, 20):
                    dec = d.decode(s)
                    llr = list(d.log_prob_ratios)
                    shots.append({"syndrome": [int(i) for i in np.nonzero(s)[0]],
                                  "decoding": [int(i) for i in np.nonzero(dec)[0]],
                                  "osd_ran": bool(s.any()) and not d.converge,
                                  "llr_ties": len(set(llr)) < len(llr)})
                osd_cases.append({"name": f"{name}/{prior_kind}", "m": int(h.shape[0]), "columns": columns(h),
                                  "priors": priors, "bp_method": method, "schedule": schedule,
                                  "ms_scaling_factor": 0.625, "max_iter": max_iter, "osd_method": osd_method,
                                  "osd_order": order, "shots": shots})

dem_cases = []
circuits = []
for d, r in [(3, 3), (5, 3)]:
    circuits.append((f"color d={d}", stim.Circuit.generated("color_code:memory_xyz", distance=d, rounds=r,
                                                           after_clifford_depolarization=0.004,
                                                           before_measure_flip_probability=0.004,
                                                           after_reset_flip_probability=0.004,
                                                           before_round_data_depolarization=0.004)))
circuits.append(("surface d=3", stim.Circuit.generated("surface_code:rotated_memory_x", distance=3, rounds=3,
                                                       after_clifford_depolarization=0.01,
                                                       before_measure_flip_probability=0.01)))
circuits.append(("repetition d=5", stim.Circuit.generated("repetition_code:memory", distance=5, rounds=4,
                                                          before_round_data_depolarization=0.05,
                                                          before_measure_flip_probability=0.02)))
for name, c in circuits:
    dem = c.detector_error_model()
    mats = detector_error_model_to_check_matrices(dem, allow_undecomposed_hyperedges=True)
    hm = mats.check_matrix.tocsc()
    om = mats.observables_matrix.tocsc()
    dets, obs = c.compile_detector_sampler(seed=5).sample(150, separate_observables=True)
    for osd_method, order in [("osd0", 0), ("osd_cs", 4)]:
        dec = BpOsdDecoder(hm, error_channel=list(mats.priors), max_iter=6, bp_method="minimum_sum",
                           ms_scaling_factor=0.625, schedule="parallel", osd_method=osd_method, osd_order=order)
        shots = []
        for i in range(len(dets)):
            corr = dec.decode(dets[i].astype(np.uint8))
            llr = list(dec.log_prob_ratios)
            shots.append({"events": [int(j) for j in np.nonzero(dets[i])[0]],
                          "prediction": int(sum(1 << k for k in np.nonzero(om @ corr % 2)[0])),
                          "actual": int(sum(1 << k for k in np.nonzero(obs[i])[0])),
                          "osd_ran": bool(dets[i].any()) and not dec.converge,
                          "llr_ties": len(set(llr)) < len(llr)})
        dem_cases.append({"name": name, "circuit": str(c), "osd_method": osd_method, "osd_order": order,
                          "columns": [[int(r) for r in hm[:, j].nonzero()[0]] for j in range(hm.shape[1])],
                          "column_observables": [int(sum(1 << int(k) for k in om[:, j].nonzero()[0]))
                                                 for j in range(om.shape[1])],
                          "priors": [float(p) for p in mats.priors], "shots": shots})

path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "bposd.json")
with open(path, "w") as f:
    json.dump({"bp": bp_cases, "osd": osd_cases, "dems": dem_cases}, f)
print(f"bp {len(bp_cases)} cases, osd {len(osd_cases)}, dems {len(dem_cases)} -> {path}, "
      f"{os.path.getsize(path) / 1e6:.1f} MB")

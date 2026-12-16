"""Writes relay.json: relay-bp 0.3.0 (`RelayDecoderF64`) results for the Relay-BP tests.

Run from the repo root (after `cargo build --release -p rusq_stab --example gen_circuit`):
    .venv/bin/python -I rusq_decode/tests/data/gen_relay_fixtures.py

Sections:
- matrices: parity-check matrices (BB [[72,12,6]] Hx, surface code, random sparse) with
  uniform, random and edge priors (0, 1/2, 1), every option of the decoder (scaling,
  memory, sets, stopping criteria, explicit memory strengths, seeds); for each syndrome
  the decoding, convergence, total iterations and the posteriors of the answer.
- dems: Stim circuits (BB [[72,12,6]] memory, color and surface codes). The check matrix
  is built here independently of Rusq: one column per distinct (detectors, observables)
  pair in first-appearance order, priors combined as p(1-q) + q(1-p). Predictions are
  the XOR of the observables of the decoded columns.
"""
import json
import os
import random
import subprocess

import numpy as np
import relay_bp
import stim
from scipy.sparse import csr_matrix

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
rng = random.Random(5)
np_rng = np.random.default_rng(5)


def bb72_hx():
    l, m = 6, 6
    def term(var, p, r):
        i, j = divmod(r, m)
        return ((i + p) % l) * m + j if var == "x" else i * m + (j + p) % m
    h = np.zeros((l * m, 2 * l * m), dtype=np.uint8)
    for r in range(l * m):
        for t in [("x", 3), ("y", 1), ("y", 2)]:
            h[r, term(*t, r)] = 1
        for t in [("y", 3), ("x", 1), ("x", 2)]:
            h[r, l * m + term(*t, r)] = 1
    return h


def surface_hz(d):
    h = np.zeros((d - 1, d), dtype=np.uint8)
    for i in range(d - 1):
        h[i, i] = h[i, i + 1] = 1
    return np.hstack([np.kron(np.eye(d, dtype=np.uint8), h), np.kron(h.T, np.eye(d - 1, dtype=np.uint8))]) % 2


def random_matrix():
    m, n = rng.randint(3, 20), rng.randint(5, 36)
    h = np.zeros((m, n), dtype=np.uint8)
    for j in range(n):
        for r in rng.sample(range(m), rng.randint(0, min(4, m))):
            h[r, j] = 1
    return h


def finite_or_text(x):
    x = float(x)
    return x if np.isfinite(x) else str(x)


def columns(h):
    return [[int(r) for r in np.nonzero(h[:, j])[0]] for j in range(h.shape[1])]


def priors_for(n, kind):
    if kind == "uniform":
        return [0.03] * n
    p = [float(x) for x in np_rng.uniform(0.002, 0.25, n)]
    if kind == "edge":  # zero, one-half and one priors on a few bits
        for j in rng.sample(range(n), min(n, 4)):
            p[j] = rng.choice([0.0, 0.5, 1.0, 0.4999999])
    return p


def syndromes(h, priors, count):
    out = []
    for _ in range(count):
        e = np.array([1 if rng.random() < min(max(p, 0.02), 0.5) * 1.5 else 0 for p in priors], dtype=np.uint8)
        out.append((h.astype(np.int64) @ e % 2).astype(np.uint8))
    out.append(np.zeros(h.shape[0], dtype=np.uint8))
    return out


def option_sets():
    yield {}
    yield {"alpha": 0.0}
    yield {"alpha": 0.0, "alpha_iteration_scaling_factor": 2.5}
    yield {"alpha": 0.7}
    yield {"alpha": -1.0}
    yield {"gamma0": None, "num_sets": 0}
    yield {"gamma0": None, "num_sets": 4, "pre_iter": 3, "set_max_iter": 5}
    yield {"gamma0": 0.35, "pre_iter": 2, "num_sets": 6, "set_max_iter": 3}
    yield {"pre_iter": 1, "num_sets": 20, "set_max_iter": 4, "stopping_criterion": "all"}
    yield {"pre_iter": 2, "num_sets": 20, "set_max_iter": 6, "stop_nconv": 3}
    yield {"pre_iter": 2, "num_sets": 12, "set_max_iter": 6, "stopping_criterion": "pre_iter"}
    yield {"pre_iter": 3, "num_sets": 10, "set_max_iter": 8, "seed": 12345, "gamma_dist_interval": (-0.5, 0.9)}
    yield {"pre_iter": 2, "num_sets": 7, "set_max_iter": 5, "explicit": 3}


def matrix_cases():
    mats = [("bb72_hx", bb72_hx()), ("surface5_hz", surface_hz(5))] + [(f"random{i}", random_matrix()) for i in range(5)]
    cases = []
    for name, h in mats:
        for prior_kind in ["uniform", "random", "edge"]:
            priors = priors_for(h.shape[1], prior_kind)
            synd = syndromes(h, priors, 10)
            for opts in option_sets():
                kw = {k: v for k, v in opts.items() if k != "explicit"}
                gammas = None
                if "explicit" in opts:
                    gammas = np_rng.uniform(-0.3, 0.7, (opts["explicit"], h.shape[1]))
                    kw["explicit_gammas"] = gammas
                dec = relay_bp.RelayDecoderF64(csr_matrix(h), error_priors=np.array(priors, dtype=np.float64), **kw)
                shots = []
                for s in synd:
                    r = dec.decode_detailed(s)
                    shots.append({
                        "syndrome": [int(i) for i in np.nonzero(s)[0]],
                        "decoding": [int(i) for i in np.nonzero(r.decoding)[0]],
                        "converged": bool(r.success),
                        "iterations": int(r.iterations),
                        "posteriors": [finite_or_text(x) for x in r.posterior_ratios],
                    })
                opts_json = {k: (list(v) if isinstance(v, tuple) else v) for k, v in opts.items() if k != "explicit"}
                if gammas is not None:
                    opts_json["explicit_gammas"] = gammas.tolist()
                cases.append({"name": name, "prior_kind": prior_kind, "num_checks": h.shape[0],
                              "columns": columns(h), "priors": priors, "options": opts_json, "shots": shots})
    return cases


def dem_matrices(dem):
    """Rusq's conversion, written independently: distinct (detectors, observables) columns."""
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


def bb72_circuit(rounds, p):
    text = subprocess.run([os.path.join(ROOT, "target", "release", "examples", "gen_circuit"), "css:bb72", "Z",
                           str(rounds), str(p)], capture_output=True, text=True, check=True).stdout
    return stim.Circuit(text)


def noisy(task, d, r, p):
    return stim.Circuit.generated(task, distance=d, rounds=r, after_clifford_depolarization=p,
                                  before_measure_flip_probability=p, after_reset_flip_probability=p,
                                  before_round_data_depolarization=p)


def dem_cases():
    circuits = [
        ("bb72 r=3 p=0.003", bb72_circuit(3, 0.003), 60),
        ("color d=5 r=5 p=0.004", noisy("color_code:memory_xyz", 5, 5, 0.004), 150),
        ("surface d=5 r=5 p=0.005", noisy("surface_code:rotated_memory_z", 5, 5, 0.005), 150),
    ]
    out = []
    for name, c, shots in circuits:
        dem = c.detector_error_model(flatten_loops=True)  # Rusq's column order
        cols, obs, priors = dem_matrices(dem)
        h = np.zeros((dem.num_detectors, len(cols)), dtype=np.uint8)
        for j, rows in enumerate(cols):
            h[rows, j] = 1
        opts = {"pre_iter": 40, "num_sets": 40, "set_max_iter": 40, "stop_nconv": 3}
        dec = relay_bp.RelayDecoderF64(csr_matrix(h), error_priors=np.array(priors), **opts)
        dets, actual = c.compile_detector_sampler(seed=9).sample(shots, separate_observables=True)
        rows = []
        for i in range(shots):
            r = dec.decode_detailed(dets[i].astype(np.uint8))
            pred = 0
            for j in np.nonzero(r.decoding)[0]:
                pred ^= obs[j]
            rows.append({"events": [int(k) for k in np.nonzero(dets[i])[0]], "prediction": pred,
                         "actual": sum(int(b) << k for k, b in enumerate(actual[i])),
                         "converged": bool(r.success), "iterations": int(r.iterations)})
        out.append({"name": name, "circuit": str(c), "options": opts, "columns": cols,
                    "column_observables": obs, "priors": priors, "shots": rows})
    return out


def main():
    data = {"relay_bp_version": "0.3.0", "matrices": matrix_cases(), "dems": dem_cases()}
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "relay.json")
    with open(path, "w") as f:
        json.dump(data, f, separators=(",", ":"))
    print(path, os.path.getsize(path) // 1024, "KiB", len(data["matrices"]), "matrix cases")


if __name__ == "__main__":
    main()

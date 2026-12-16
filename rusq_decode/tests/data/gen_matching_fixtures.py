"""Golden data for rusq_decode's matching decoder (step 5).

Run from the repo root:  .venv/bin/python -I rusq_decode/tests/data/gen_matching_fixtures.py

Writes matching.json with three lists. Every case records what PyMatching 2 returns
for every shot: the predicted observables (a bit mask) and the solution weight
(exact double), or the first line of PyMatching's error.

- "qec": circuits from stim.Circuit.generated. Stim builds the detector error model
  (decompose_errors=True, flatten_loops=True, as Rusq does) and samples the shots.
- "dems": hand-written and random detector error models: probabilities above 0.5
  (negative weights), exactly 0.5, hyperedges (ignored by PyMatching), separators,
  observable-only errors, parallel errors, shifts and repeat blocks. Shots are random
  syndromes.
- "graphs": random graphs built edge by edge with Matching.add_edge /
  add_boundary_edge / set_boundary_nodes: integer, float and negative weights, every
  merge strategy, boundary nodes, weights above the 2**24 - 1 limit. Shots are random
  syndromes over all nodes (boundary nodes included).

Half of the random syndromes are uniform (many have no perfect matching, which must
fail the same way); the other half flip random edges, so they always have one.

- "curves": logical error counts of Stim sampling + PyMatching decoding over many
  shots, for the end-to-end Rusq pipeline (its own DEM, sampler and decoder) to match.

Every probability and weight is stored as an exact double.

PyMatching reads a detector error model through its text (`str(dem)`), where Stim
prints probabilities with 16 significant digits, so it decodes with rounded
probabilities. "qec" cases keep Stim's exact DEM (`instructions`, which Rusq must
reproduce) and the rounded error probabilities PyMatching used
(`pymatching_probabilities`); "dems" cases store the rounded DEM.
"""

import json
import math
import os
import random

import numpy as np
import pymatching
import stim

OUT = os.path.dirname(os.path.abspath(__file__))
RNG = random.Random(5)
STRATEGIES = ["disallow", "independent", "smallest-weight", "keep-original", "replace"]


def encode_target(t):
    if isinstance(t, int):
        return t  # shift_detectors amount
    if t.is_separator():
        return 2**64 - 1
    if t.is_logical_observable_id():
        return (1 << 63) | t.val
    return t.val


def encode_dem(dem):
    """[type, args, targets, tag] with exact doubles and Stim's target encoding."""
    out = []
    for inst in dem:
        targets = [encode_target(t) for t in inst.targets_copy()]
        out.append([inst.type, inst.args_copy(), targets, inst.tag])
    return out


def mask(bits):
    return sum(1 << i for i, b in enumerate(bits) if b)


def decode_all(matching, syndromes):
    """[events, predicted mask, weight] per shot, or [events, None, error] when PyMatching raises."""
    shots = []
    for s in syndromes:
        events = [int(i) for i in np.flatnonzero(s)]
        try:
            pred, w = matching.decode_batch(np.array([s], dtype=np.uint8), return_weights=True)
            shots.append([events, mask(pred[0]), float(w[0])])
        except ValueError as e:
            shots.append([events, None, str(e).strip().splitlines()[0]])
    return shots


def qec_cases():
    cases = []
    configs = []
    for d in [3, 5, 9]:
        for p in [0.01, 0.05, 0.1]:
            configs.append(("repetition_code:memory", d, p))
    for d in [3, 5, 7]:
        for p in [0.001, 0.005, 0.01, 0.02]:
            configs.append(("surface_code:rotated_memory_x", d, p))
    for task in ["surface_code:rotated_memory_z", "surface_code:unrotated_memory_x",
                 "surface_code:unrotated_memory_z"]:
        for d in [3, 5]:
            configs.append((task, d, 0.01))
    for i, (task, d, p) in enumerate(configs):
        c = stim.Circuit.generated(task, distance=d, rounds=d, after_clifford_depolarization=p,
                                   after_reset_flip_probability=p, before_measure_flip_probability=p,
                                   before_round_data_depolarization=p)
        dem = c.detector_error_model(decompose_errors=True, flatten_loops=True)
        shots = 300
        dets, obs = c.compile_detector_sampler(seed=100 + i).sample(shots, separate_observables=True)
        m = pymatching.Matching.from_detector_error_model(dem)
        decoded = decode_all(m, dets)
        for row, o in zip(decoded, obs):
            row.insert(1, mask(o))  # [events, actual observables, predicted, weight]
        seen = stim.DetectorErrorModel(str(dem))  # what PyMatching parses
        probabilities = [inst.args_copy()[0] for inst in seen if inst.type == "error"]
        cases.append({"name": f"{task} d={d} p={p}", "circuit": str(c),
                      "num_detectors": dem.num_detectors, "num_observables": dem.num_observables,
                      "instructions": encode_dem(dem), "pymatching_probabilities": probabilities,
                      "shots": decoded})
    return cases


HAND_DEMS = {
    "negative weight": "error(0.7) D0 D1\nerror(0.1) D0\nerror(0.2) D1 D2\nerror(0.05) D2",
    "negative boundary": "error(0.9) D0 L0\nerror(0.1) D0 D1\nerror(0.1) D1",
    "negative with observables": "error(0.6) D0 D1 L1\nerror(0.3) D1 D2 L0\nerror(0.8) D2\nerror(0.1) D0",
    "half": "error(0.5) D0 D1\nerror(0.1) D1 D2\nerror(0.1) D0\nerror(0.1) D2",
    "hyperedge ignored": "error(0.1) D0 D1 D2\nerror(0.1) D0 D1\nerror(0.1) D1 D2\nerror(0.1) D0\nerror(0.1) D2",
    "separator": "error(0.1) D0 D1 ^ D2 L0\nerror(0.2) D0\nerror(0.1) D1 D2",
    "observable only": "error(0.1) L0\nerror(0.1) D0 D1\nerror(0.1) D1\nerror(0.1) D0 ^ L1",
    "parallel": "error(0.1) D0 D1 L0\nerror(0.2) D0 D1 L1\nerror(0.3) D0 D1\nerror(0.1) D0\nerror(0.4) D1",
    "parallel boundary": "error(0.1) D0 L0\nerror(0.2) D0\nerror(0.1) D0 D1\nerror(0.1) D1",
    "no boundary odd": "error(0.1) D0 D1\nerror(0.1) D1 D2",
    "isolated detector": "error(0.1) D0 D1\nerror(0.1) D1\ndetector D5",
    "shifted": "error(0.1) D0 D1\nshift_detectors 2\nerror(0.1) D0 D1\nerror(0.1) D0\nerror(0.1) D1",
    "repeat": "error(0.1) D0\nrepeat 3 {\n error(0.1) D0 D1\n error(0.05) D1 L0\n shift_detectors 1\n}\nerror(0.1) D0",
    "integral weights": "error(0.2689414213699951) D0 D1\nerror(0.11920292202211755) D1 D2\nerror(0.2689414213699951) D0\nerror(0.2689414213699951) D2",
    "tiny": "error(1e-12) D0 D1\nerror(0.4) D0\nerror(0.4) D1",
    "high bit observable": "error(0.1) D0 D1 L63\nerror(0.1) D0 L5\nerror(0.1) D1",
}


def random_dem(n):
    lines = []
    for _ in range(RNG.randint(n, 4 * n)):
        p = RNG.choice([RNG.uniform(0.001, 0.2), RNG.uniform(0.001, 0.49), RNG.uniform(0.5, 0.75)])
        parts = []
        for _ in range(RNG.choice([1, 1, 1, 2])):
            k = RNG.choice([1, 1, 2, 2, 2, 3])
            dets = sorted(RNG.sample(range(n), min(k, n)))
            obs = sorted(RNG.sample(range(4), RNG.choice([0, 0, 1, 2])))
            parts.append(" ".join([f"D{d}" for d in dets] + [f"L{o}" for o in obs]))
        lines.append(f"error({p!r}) " + " ^ ".join(parts))
    return "\n".join(lines)


def random_syndromes(matching, n, count):
    """Half uniformly random syndromes, half made by flipping random edges (always matchable)."""
    edges = [(u, v) for u, v, _ in matching.edges()]
    out = []
    for k in range(count):
        q = RNG.choice([0.05, 0.15, 0.3, 0.5])
        if k % 2 == 0 or not edges:
            out.append([1 if RNG.random() < q else 0 for _ in range(n)])
            continue
        s = [0] * n
        for u, v in edges:
            if RNG.random() < q:
                for x in (u, v):
                    if x is not None and x < n:
                        s[x] ^= 1
        out.append(s)
    return out


def dem_cases():
    cases = []
    items = list(HAND_DEMS.items()) + [(f"random {i}", random_dem(RNG.randint(2, 14))) for i in range(60)]
    for name, text in items:
        dem = stim.DetectorErrorModel(text)
        seen = stim.DetectorErrorModel(str(dem)).flattened()  # what PyMatching parses
        case = {"name": name, "text": text, "num_detectors": dem.num_detectors,
                "num_observables": dem.num_observables, "instructions": encode_dem(seen),
                "build_error": None, "shots": []}
        try:
            m = pymatching.Matching.from_detector_error_model(dem)
        except ValueError as e:
            case["build_error"] = str(e).strip().splitlines()[0]
            cases.append(case)
            continue
        width = m.num_detectors
        case["shots"] = decode_all(m, random_syndromes(m, width, 40))
        cases.append(case)
    return cases


def random_weight(mode):
    if mode == "integral":
        return float(RNG.choice([RNG.randint(1, 12), RNG.randint(1, 12), RNG.randint(-4, 12), 0]))
    if mode == "float":
        return RNG.choice([RNG.uniform(0.05, 10), RNG.uniform(0.05, 10), RNG.uniform(-5, 10)])
    p = RNG.uniform(0.001, 0.6)
    return math.log((1 - p) / p)


def graph_cases():
    cases = []
    for i in range(250):
        n = RNG.randint(2, 30)
        mode = RNG.choice(["integral", "float", "probability"])
        m = pymatching.Matching()
        ops = []
        num_edges = RNG.randint(1, 3 * n)
        for _ in range(num_edges):
            weight = random_weight(mode)
            if RNG.random() < 0.01:
                weight = RNG.choice([2.0**24, -3e7])  # above the limit: warned and skipped
            p = -1.0
            if mode == "probability" and RNG.random() < 0.8:
                p = RNG.uniform(0.001, 0.6)
            obs = sorted(RNG.sample(range(8), RNG.choice([0, 0, 1, 1, 2])))
            if RNG.random() < 0.05:
                obs = [RNG.randint(8, 63)]
            strategy = RNG.choice(STRATEGIES)
            boundary = RNG.random() < 0.25
            u = RNG.randrange(n)
            v = RNG.randrange(n)
            if not boundary and u == v:
                v = (u + 1) % n
            op = {"kind": "boundary" if boundary else "edge", "u": u, "v": v, "weight": weight,
                  "observables": obs, "probability": p, "strategy": strategy, "error": None}
            try:
                if boundary:
                    m.add_boundary_edge(u, fault_ids=set(obs), weight=weight, error_probability=p,
                                        merge_strategy=strategy)
                else:
                    m.add_edge(u, v, fault_ids=set(obs), weight=weight, error_probability=p,
                               merge_strategy=strategy)
            except ValueError as e:
                op["error"] = str(e).strip().splitlines()[0]
            ops.append(op)
        boundary_nodes = []
        if RNG.random() < 0.3 and m.num_nodes > 1:
            boundary_nodes = sorted(RNG.sample(range(m.num_nodes), RNG.randint(1, max(1, m.num_nodes // 4))))
            m.set_boundary_nodes(set(boundary_nodes))
        case = {"name": f"graph {i} ({mode})", "ops": ops, "boundary_nodes": boundary_nodes,
                "num_nodes": m.num_nodes, "num_observables": m.num_fault_ids, "shots": []}
        case["shots"] = decode_all(m, random_syndromes(m, m.num_nodes, 30))
        cases.append(case)
    return cases


def curve_cases():
    cases = []
    configs = [("repetition_code:memory", 5, 0.03), ("repetition_code:memory", 9, 0.08),
               ("surface_code:rotated_memory_x", 3, 0.005), ("surface_code:rotated_memory_x", 3, 0.01),
               ("surface_code:rotated_memory_z", 5, 0.005), ("surface_code:rotated_memory_x", 5, 0.01),
               ("surface_code:unrotated_memory_z", 3, 0.01)]
    shots = 200_000
    for i, (task, d, p) in enumerate(configs):
        c = stim.Circuit.generated(task, distance=d, rounds=d, after_clifford_depolarization=p,
                                   after_reset_flip_probability=p, before_measure_flip_probability=p,
                                   before_round_data_depolarization=p)
        dem = c.detector_error_model(decompose_errors=True, flatten_loops=True)
        dets, obs = c.compile_detector_sampler(seed=900 + i).sample(shots, separate_observables=True)
        pred = pymatching.Matching.from_detector_error_model(dem).decode_batch(dets)
        errors = int(np.any(pred != obs, axis=1).sum())
        cases.append({"name": f"{task} d={d} p={p}", "circuit": str(c), "shots": shots, "errors": errors})
    return cases


def main():
    data = {"qec": qec_cases(), "dems": dem_cases(), "graphs": graph_cases(), "curves": curve_cases()}
    path = os.path.join(OUT, "matching.json")
    with open(path, "w") as f:
        json.dump(data, f, separators=(",", ":"))
    for c in data["curves"]:
        print(f"curve {c['name']}: {c['errors']}/{c['shots']}")
    for key, cases in data.items():
        if key == "curves":
            continue
        shots = sum(len(c["shots"]) for c in cases)
        errors = sum(1 for c in cases for s in c["shots"] if s[-2] is None)
        print(f"{key}: {len(cases)} cases, {shots} shots, {errors} decode errors")
    print(f"wrote {path} ({os.path.getsize(path)} bytes)")


if __name__ == "__main__":
    main()

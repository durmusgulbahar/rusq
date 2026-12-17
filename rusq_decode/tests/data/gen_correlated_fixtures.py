"""Golden data for rusq_decode's correlated matching and decoding to edges (step 7).

Run from the repo root:  .venv/bin/python -I rusq_decode/tests/data/gen_correlated_fixtures.py

Writes correlated.json: a list of cases, each a detector error model (encoded as in
gen_matching_fixtures.py, already rounded the way PyMatching reads it) and, for every
shot, what PyMatching 2.4 returns for

- decode(enable_correlations=True): predicted observables (bit mask) and weight;
- decode_to_edges_array(enable_correlations=False) and (enable_correlations=True),
  edges in PyMatching's order, -1 for the boundary;
- decode(): the plain prediction, to count shots where correlations change it.

A case loaded with correlations that PyMatching refuses stores the first line of the
error instead of shots. Cases with "correlations": false are loaded without them and
only decoded to edges (negative weights, boundary nodes...).

Sources: Stim's QEC circuits (decompose_errors=True, sampled shots), hand-written DEMs
(errors above 0.5, exactly 0.5, hyperedges, undetectable parts, repeated parts,
shifts, repeat blocks) and random decomposed DEMs with syndromes made by flipping
random errors.
"""

import json
import os
import random

import numpy as np
import pymatching
import stim

OUT = os.path.dirname(os.path.abspath(__file__))
RNG = random.Random(7)


def encode_target(t):
    if isinstance(t, int):
        return t
    if t.is_separator():
        return 2**64 - 1
    if t.is_logical_observable_id():
        return (1 << 63) | t.val
    return t.val


def encode_dem(dem):
    return [[inst.type, inst.args_copy(), [encode_target(t) for t in inst.targets_copy()], inst.tag]
            for inst in dem]


def mask(bits):
    return sum(1 << i for i, b in enumerate(bits) if b)


def edges(arr):
    return [[int(a), int(b)] for a, b in arr]


def first_line(e):
    return str(e).strip().splitlines()[0]


def decode_shots(m, n, syndromes, correlations):
    shots = []
    for s in syndromes:
        s = np.array(s, dtype=np.uint8)
        if len(s) < n:
            s = np.concatenate([s, np.zeros(n - len(s), dtype=np.uint8)])
        events = [int(i) for i in np.flatnonzero(s)]
        row = {"events": events}
        try:
            row["edges"] = edges(m.decode_to_edges_array(s))
        except ValueError as e:
            row["error"] = first_line(e)
            shots.append(row)
            continue
        if correlations:
            pred, w = m.decode(s, return_weight=True, enable_correlations=True)
            row["correlated"] = [mask(pred), float(w)]
            row["correlated_edges"] = edges(m.decode_to_edges_array(s, enable_correlations=True))
            row["plain"] = mask(m.decode(s))
        shots.append(row)
    return shots


def case(name, dem, syndromes, correlations=True):
    dem = stim.DetectorErrorModel(str(dem))  # the probabilities PyMatching reads
    out = {"name": name, "correlations": correlations, "instructions": encode_dem(dem.flattened())}
    try:
        m = pymatching.Matching.from_detector_error_model(dem, enable_correlations=correlations)
    except ValueError as e:
        out["build_error"] = first_line(e)
        return out
    n = max(m.num_detectors, dem.num_detectors)
    out["shots"] = decode_shots(m, n, syndromes, correlations)
    return out


def qec_cases():
    cases = []
    configs = []
    for task in ["surface_code:rotated_memory_x", "surface_code:rotated_memory_z"]:
        for d in [3, 5, 7]:
            for p in [0.002, 0.005, 0.01, 0.02]:
                configs.append((task, d, p))
    for task in ["surface_code:unrotated_memory_x", "surface_code:unrotated_memory_z"]:
        for d in [3, 5]:
            configs.append((task, d, 0.01))
    for d in [3, 7]:
        configs.append(("repetition_code:memory", d, 0.05))
    for i, (task, d, p) in enumerate(configs):
        c = stim.Circuit.generated(task, distance=d, rounds=d, after_clifford_depolarization=p,
                                   after_reset_flip_probability=p, before_measure_flip_probability=p,
                                   before_round_data_depolarization=p)
        dem = c.detector_error_model(decompose_errors=True, flatten_loops=True)
        dets = c.compile_detector_sampler(seed=300 + i).sample(200)
        cases.append(case(f"{task} d={d} p={p}", dem, dets))
    # Undecomposed hyperedges are refused.
    c = stim.Circuit.generated("color_code:memory_xyz", distance=3, rounds=2,
                               after_clifford_depolarization=0.01)
    cases.append(case("color code undecomposed", c.detector_error_model(), []))
    return cases


HAND = {
    "two parts": "error(0.1) D0 D1 ^ D2 D3\nerror(0.05) D0 D1\nerror(0.05) D2 D3\nerror(0.1) D0\nerror(0.1) D3\nerror(0.1) D1 D2",
    "boundary parts": "error(0.2) D0 ^ D1 L0\nerror(0.1) D0 D1\nerror(0.05) D0\nerror(0.05) D1",
    "three parts": "error(0.1) D0 D1 ^ D2 ^ D3 D4 L1\nerror(0.01) D0\nerror(0.01) D1 D2\nerror(0.01) D3\nerror(0.02) D4\nerror(0.01) D2 D3",
    "half": "error(0.5) D0 D1 ^ D2\nerror(0.1) D1\nerror(0.1) D2 D3\nerror(0.1) D3",
    "implied above half": "error(0.3) D0 ^ D1\nerror(0.01) D0\nerror(0.01) D1\nerror(0.2) D0 D1",
    "repeated part": "error(0.1) D0 D1 ^ D0 D1\nerror(0.1) D0\nerror(0.1) D1",
    "parallel parts": "error(0.1) D0 D1 ^ D1 D2\nerror(0.2) D1 D2 ^ D0 D1\nerror(0.05) D0\nerror(0.05) D2",
    "observables on parts": "error(0.1) D0 L0 ^ D1 L1\nerror(0.1) D0 D1 L0 L1\nerror(0.01) D0\nerror(0.01) D1",
    "zero probability": "error(0) D0 ^ D1\nerror(0.1) D0 D1\nerror(0.1) D0\nerror(0.1) D1",
    "observable only": "error(0.1) L0\nerror(0.1) D0 D1\nerror(0.1) D0\nerror(0.1) D1",
    "shifted": "error(0.1) D0 ^ D1\nshift_detectors 2\nerror(0.1) D0 D1 ^ D1\nerror(0.1) D0\nerror(0.1) D1\nerror(0.1) D1 D2",
    "repeat": "error(0.1) D0\nrepeat 3 {\n error(0.1) D0 D1 ^ D1\n error(0.05) D1 L0\n shift_detectors 1\n}\nerror(0.1) D0",
    "isolated detector": "error(0.1) D0 D1 ^ D1\nerror(0.1) D0\ndetector D5",
    "above half": "error(0.6) D0 D1\nerror(0.1) D0\nerror(0.1) D1",
    "hyperedge": "error(0.1) D0 D1 D2\nerror(0.1) D0",
    "undetectable middle part": "error(0.1) D0 ^ L0 ^ D1\nerror(0.1) D0\nerror(0.1) D1",
    "undetectable last part": "error(0.1) D0 ^ L0\nerror(0.1) D0",
    "no boundary odd": "error(0.1) D0 D1 ^ D1 D2\nerror(0.1) D0 D1",
}

# Loaded without correlations: decoding to edges only.
PLAIN = {
    "negative weight": "error(0.7) D0 D1\nerror(0.1) D0\nerror(0.2) D1 D2\nerror(0.05) D2",
    "negative boundary": "error(0.9) D0 L0\nerror(0.1) D0 D1\nerror(0.1) D1",
    "negative self loops": "error(0.8) D0 D1 L1\nerror(0.3) D1 D2 L0\nerror(0.8) D2\nerror(0.1) D0",
    "chain": "error(0.1) D0\n" + "\n".join(f"error(0.1) D{i} D{i+1}" for i in range(9)) + "\nerror(0.1) D9",
}


def all_syndromes(n):
    return [[(k >> i) & 1 for i in range(n)] for k in range(1 << n)]


def random_dem(n):
    """Decomposed DEM over n detectors: one- and two-detector parts, 1 to 3 parts."""
    lines = [f"error({RNG.uniform(0.01, 0.1)}) D{i}" for i in range(n) if RNG.random() < 0.4]
    for i in range(n - 1):
        lines.append(f"error({RNG.uniform(0.01, 0.2)}) D{i} D{i + 1}")
    for _ in range(RNG.randint(n, 3 * n)):
        parts = []
        for _ in range(RNG.randint(1, 3)):
            k = RNG.choice([1, 2, 2])
            dets = RNG.sample(range(n), k)
            obs = [f"L{o}" for o in range(2) if RNG.random() < 0.2]
            parts.append(" ".join([f"D{d}" for d in dets] + obs))
        lines.append(f"error({RNG.choice([RNG.uniform(0.001, 0.3), 0.5, 0.25])}) " + " ^ ".join(parts))
    lines.append(f"error(0.1) D0")
    RNG.shuffle(lines)
    return stim.DetectorErrorModel("\n".join(lines))


def random_syndromes(dem, n, shots):
    errors = [inst for inst in dem.flattened() if inst.type == "error"]
    out = []
    for _ in range(shots):
        s = [0] * n
        for _ in range(RNG.randint(0, 5)):
            for t in RNG.choice(errors).targets_copy():
                if t.is_relative_detector_id():
                    s[t.val] ^= 1
        out.append(s)
    return out


def main():
    cases = qec_cases()
    for name, text in HAND.items():
        dem = stim.DetectorErrorModel(text)
        cases.append(case(name, dem, all_syndromes(min(dem.num_detectors, 8))))
    for name, text in PLAIN.items():
        dem = stim.DetectorErrorModel(text)
        cases.append(case(name, dem, all_syndromes(min(dem.num_detectors, 10)), correlations=False))
    for i in range(150):
        n = RNG.randint(3, 14)
        dem = random_dem(n)
        cases.append(case(f"random {i}", dem, random_syndromes(dem, n, 40)))
    with open(os.path.join(OUT, "correlated.json"), "w") as f:
        json.dump({"pymatching": pymatching.__version__, "cases": cases}, f, separators=(",", ":"))
    shots = sum(len(c.get("shots", [])) for c in cases)
    changed = sum(1 for c in cases for s in c.get("shots", []) if "correlated" in s and s["correlated"][0] != s["plain"])
    print(len(cases), "cases,", shots, "shots,", changed, "changed by correlations,",
          sum("build_error" in c for c in cases), "refused")


main()

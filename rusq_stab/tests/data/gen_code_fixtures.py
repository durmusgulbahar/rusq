"""Writes codes.json: stim.Circuit.generated output for the generator tests (step 7).

Run from the repo root:  .venv/bin/python -I rusq_stab/tests/data/gen_code_fixtures.py
"""
import json
import os
import random

import stim

TASKS = [
    "repetition_code:memory",
    "surface_code:rotated_memory_x",
    "surface_code:rotated_memory_z",
    "surface_code:unrotated_memory_x",
    "surface_code:unrotated_memory_z",
    "color_code:memory_xyz",
]
KEYS = ["after_clifford_depolarization", "before_round_data_depolarization",
        "before_measure_flip_probability", "after_reset_flip_probability"]

rng = random.Random(7)
cases = []


def exact_args(c):
    """Every instruction's arguments in text order (REPEAT bodies once): str(circuit)
    rounds them to 6 significant digits, so they are stored separately."""
    out = []
    for inst in c:
        if isinstance(inst, stim.CircuitRepeatBlock):
            out.extend(exact_args(inst.body_copy()))
        else:
            out.extend(inst.gate_args_copy())
    return out


def add(task, distance, rounds, noise):
    if task.startswith("surface_code:unrotated") and distance == 0:
        # Stim hangs here: 2 * distance - 1 wraps around as an unsigned size_t. Rusq gives
        # the error Stim gives for distance 1 (rounds are checked first).
        error = "Need rounds >= 1." if rounds < 1 else "Need a distance >= 2."
        cases.append({"task": task, "distance": distance, "rounds": rounds, "noise": noise,
                      "error": error, "stim_hangs": True})
        return
    try:
        c = stim.Circuit.generated(task, distance=distance, rounds=rounds, **dict(zip(KEYS, noise)))
        cases.append({"task": task, "distance": distance, "rounds": rounds, "noise": noise, "text": str(c),
                      "args": exact_args(c)})
    except ValueError as e:
        cases.append({"task": task, "distance": distance, "rounds": rounds, "noise": noise, "error": str(e)})


noises = [[0.0] * 4, [0.001] * 4]
for i in range(4):  # each kind of noise alone, to pin which instruction it adds
    n = [0.0] * 4
    n[i] = 0.125
    noises.append(n)
for task in TASKS:
    for distance in range(0, 8):
        for rounds in [0, 1, 2, 3, 4, 5]:
            for noise in noises:
                add(task, distance, rounds, noise)
    for _ in range(25):  # random noise with long decimals, bigger sizes
        noise = [rng.choice([0.0, rng.random() * 0.1, 1e-7 * rng.random(), 1.0]) for _ in KEYS]
        add(task, rng.randint(2, 11), rng.randint(1, 12), noise)
# Bad parameters and names.
for noise in [[-0.1, 0, 0, 0], [0, 1.5, 0, 0], [0, 0, -1e-9, 0], [0, 0, 0, 2.0]]:
    add("surface_code:rotated_memory_z", 3, 3, noise)
for task in ["surface_code:nope", "repetition_code:memory_x", "color_code:memory", "toric_code:memory",
             "memory", "surface_code", ""]:
    add(task, 3, 3, [0.0] * 4)

path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "codes.json")
with open(path, "w") as f:
    json.dump({"stim_version": stim.__version__, "cases": cases}, f)
print(f"{len(cases)} cases, {sum('error' in c for c in cases)} errors -> {path}")

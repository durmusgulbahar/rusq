"""Golden data for the text diagrams.

Run from the repo root:  .venv/bin/python -I rusq_stab/tests/data/gen_diagram_fixtures.py

Writes diagrams.json, a list of {text, diagram}: str(circuit.diagram("timeline-text")) from
Stim for a circuit with every instruction, generated codes, and the random circuits of
search.json.
"""

import json
import os

import stim

OUT = os.path.dirname(os.path.abspath(__file__))

EVERYTHING = """
QUBIT_COORDS(1, 2) 0 1
SHIFT_COORDS(0, 0.5)
QUBIT_COORDS(3) 2
R 0 1 2
DEPOLARIZE1(0.001) 0
TICK
H 0 1
CX 0 2 1 2
PAULI_CHANNEL_2(0,0,0,0.1,0,0,0,0,0,0,0,0,0,0,0.05) 0 1
CXSWAP 0 1
SWAPCX 1 0
CZSWAP 0 1
E(0.1) X0 Z2
ELSE_CORRELATED_ERROR(0.2) Y1
TICK
TICK
MPP(0.1) X0*Y1*!Z2 Z0
SPP X0*X1
CX rec[-1] 0 sweep[3] 1
CZ 2 rec[-2]
MXX(0.1) 0 1 2 1
MPAD 0 1
REPEAT 3 {
    MR 0 1
    DETECTOR(1, 2, 3) rec[-1] rec[-2]
    SHIFT_COORDS(0, 0, 1)
    REPEAT 2 {
        M 2
        DETECTOR(9) rec[-1] rec[-3]
        DETECTOR rec[-1]
        TICK
    }
    REPEAT 4 {
        H 0
    }
    OBSERVABLE_INCLUDE(0) rec[-1]
}
HERALDED_ERASE(0.1) 1
DETECTOR rec[-9]
DETECTOR(3, 0) rec[-1]
DETECTOR
OBSERVABLE_INCLUDE(1) X0 Z1 rec[-1]
OBSERVABLE_INCLUDE(2) X0
OBSERVABLE_INCLUDE(3)
I_ERROR[LEAK](0.1) 0
"""


def main():
    texts = [EVERYTHING, "", "TICK", "H 3", "M 0", "MPAD 1", "REPEAT 2 {\n    MPAD 0 1 1\n}\nH 0"]
    for task in ["surface_code:rotated_memory_x", "color_code:memory_xyz", "repetition_code:memory"]:
        texts.append(str(stim.Circuit.generated(task, distance=3, rounds=100, after_clifford_depolarization=0.01)))
    with open(os.path.join(OUT, "search.json")) as f:
        texts += [case["text"] for case in json.load(f)["circuits"] if len(case["text"]) < 2000][:200]
    cases = [{"text": t, "diagram": str(stim.Circuit(t).diagram("timeline-text"))} for t in texts]
    with open(os.path.join(OUT, "diagrams.json"), "w") as f:
        json.dump(cases, f, indent=0)
    print(len(cases))


main()

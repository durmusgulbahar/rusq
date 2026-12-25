"""Matrices of all gates, from Qiskit.

Run from the repo root:  .venv/bin/python -I rusq_sim/tests/data/gen_gate_fixtures.py

Writes gates.json, a list of {name, angles, qubits, matrix}: the matrix column by column,
each entry as real and imaginary part, qubit 0 the lowest bit of the index.
"""

import json
import os

import qiskit.circuit.library as lib
from qiskit.quantum_info import Operator

OUT = os.path.dirname(os.path.abspath(__file__))

GATES = [
    lib.IGate(),
    lib.XGate(),
    lib.YGate(),
    lib.ZGate(),
    lib.HGate(),
    lib.SGate(),
    lib.SdgGate(),
    lib.TGate(),
    lib.TdgGate(),
    lib.SXGate(),
    lib.SXdgGate(),
    lib.PhaseGate(0.7),
    lib.RXGate(0.7),
    lib.RYGate(0.7),
    lib.RZGate(0.7),
    lib.UGate(0.7, 1.9, -2.6),
    lib.CXGate(),
    lib.CYGate(),
    lib.CZGate(),
    lib.CHGate(),
    lib.CSXGate(),
    lib.CPhaseGate(0.7),
    lib.CRXGate(0.7),
    lib.CRYGate(0.7),
    lib.CRZGate(0.7),
    lib.CUGate(0.7, 1.9, -2.6, 0),
    lib.SwapGate(),
    lib.RXXGate(0.7),
    lib.RYYGate(0.7),
    lib.RZZGate(0.7),
    lib.ECRGate(),
    lib.CCXGate(),
    lib.CCZGate(),
    lib.CSwapGate(),
    lib.C3XGate(),
]

rows = []
for gate in GATES:
    columns = Operator(gate).data.T
    rows.append(
        {
            "name": gate.name,
            "angles": [float(a) for a in gate.params],
            "qubits": gate.num_qubits,
            "matrix": [[[x.real, x.imag] for x in column] for column in columns.tolist()],
        }
    )
with open(os.path.join(OUT, "gates.json"), "w") as f:
    f.write("[\n" + ",\n".join(json.dumps(r) for r in rows) + "\n]\n")

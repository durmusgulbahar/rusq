"""Random circuits as Qiskit writes them in OpenQASM 2 and 3.

Run from the repo root:  .venv/bin/python -I rusq_qasm/tests/data/gen_qasm_fixtures.py

Writes qiskit.json, a list of {qasm2, qasm3, state}: the state as real and imaginary
parts, qubit 0 the lowest bit of the index. Each circuit begins with a U on each qubit, so
that no amplitude is 0. The gates include ones that Rusq does not have: Qiskit then writes
their definitions.
"""

import json
import os
import random

import qiskit.circuit.library as lib
from qiskit import QuantumCircuit, qasm2, qasm3
from qiskit.quantum_info import Statevector

OUT = os.path.dirname(os.path.abspath(__file__))

# class, number of angles, number of qubits
GATES = [
    *[(g, 0, 1) for g in (lib.IGate, lib.XGate, lib.YGate, lib.ZGate, lib.HGate, lib.SGate)],
    *[(g, 0, 1) for g in (lib.SdgGate, lib.TGate, lib.TdgGate, lib.SXGate, lib.SXdgGate)],
    *[(g, 1, 1) for g in (lib.PhaseGate, lib.RXGate, lib.RYGate, lib.RZGate, lib.U1Gate)],
    *[(g, 2, 1) for g in (lib.U2Gate, lib.RGate)],
    *[(g, 3, 1) for g in (lib.UGate, lib.U3Gate)],
    *[(g, 0, 2) for g in (lib.CXGate, lib.CYGate, lib.CZGate, lib.CHGate, lib.CSXGate)],
    *[(g, 0, 2) for g in (lib.SwapGate, lib.ECRGate, lib.iSwapGate, lib.DCXGate, lib.CSGate)],
    *[(g, 1, 2) for g in (lib.CPhaseGate, lib.CRXGate, lib.CRYGate, lib.CRZGate, lib.CU1Gate)],
    *[(g, 1, 2) for g in (lib.RXXGate, lib.RYYGate, lib.RZZGate, lib.RZXGate)],
    (lib.XXPlusYYGate, 2, 2),
    (lib.CU3Gate, 3, 2),
    (lib.CUGate, 4, 2),
    *[(g, 0, 3) for g in (lib.CCXGate, lib.CCZGate, lib.CSwapGate, lib.RCCXGate)],
    *[(g, 0, 4) for g in (lib.C3XGate, lib.C3SXGate, lib.RC3XGate)],
]

rng = random.Random(7)
angle = lambda: round(rng.uniform(-6, 6), 3)
rows = []
for k in range(30):
    n = 4
    circuit = QuantumCircuit(n)
    for q in range(n):
        circuit.u(angle(), angle(), angle(), q)
    # every gate occurs at least three times
    for j in range(5):
        gate, angles, qubits = GATES[(5 * k + j) % len(GATES)]
        circuit.append(gate(*[angle() for _ in range(angles)]), rng.sample(range(n), qubits))
    rows.append(
        {
            "qasm2": qasm2.dumps(circuit),
            "qasm3": qasm3.dumps(circuit),
            "state": [[x.real, x.imag] for x in Statevector(circuit).data.tolist()],
        }
    )
with open(os.path.join(OUT, "qiskit.json"), "w") as f:
    f.write("[\n" + ",\n".join(json.dumps(r) for r in rows) + "\n]\n")

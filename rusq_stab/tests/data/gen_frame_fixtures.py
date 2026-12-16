"""Golden data for rusq_stab's gate tableaus and frame simulator.

Run from the repo root:  .venv/bin/python rusq_stab/tests/data/gen_frame_fixtures.py

Outputs:
- tableaus.json: for every unitary gate, the images of X_k and Z_k (with signs) under
  conjugation by the gate, from three sources that must all agree:
    * Stim's gate tableau,
    * Qiskit's Clifford computed from the gate's unitary matrix (Qiskit's own algorithm),
    * Qiskit's Clifford of Qiskit's own gate, for gates Qiskit has natively.
  The script fails if any two disagree, so the fixture is cross-checked before Rust sees it.
- frames.json: deterministic frame-simulator cases. Stim's FlipSimulator with stabilizer
  randomization disabled is run on circuits starting from given Pauli frames; it
  records the final frames, measurement flips, detector flips and observable flips.
  Noise appears only with probabilities 0 or 1, so everything is deterministic.

Pauli strings are written qubit 0 first, with '_' for identity (Stim's style).
"""

import itertools
import json
import os
import random

import numpy as np
import stim
from qiskit import QuantumCircuit
from qiskit.quantum_info import Clifford, Operator

OUT = os.path.dirname(os.path.abspath(__file__))
RNG = random.Random(7)

# ------------------------------------------------------------------ tableaus

# Gates whose Qiskit gate is the same operation (up to global phase).
QISKIT_NATIVE = {
    "I": lambda qc: qc.id(0),
    "X": lambda qc: qc.x(0),
    "Y": lambda qc: qc.y(0),
    "Z": lambda qc: qc.z(0),
    "H": lambda qc: qc.h(0),
    "S": lambda qc: qc.s(0),
    "S_DAG": lambda qc: qc.sdg(0),
    "SQRT_X": lambda qc: qc.sx(0),
    "SQRT_X_DAG": lambda qc: qc.sxdg(0),
    "CX": lambda qc: qc.cx(0, 1),
    "CY": lambda qc: qc.cy(0, 1),
    "CZ": lambda qc: qc.cz(0, 1),
    "XCZ": lambda qc: qc.cx(1, 0),
    "SWAP": lambda qc: qc.swap(0, 1),
    "ISWAP": lambda qc: qc.iswap(0, 1),
    "II": lambda qc: (qc.id(0), qc.id(1)),
}


def stim_images(t: stim.Tableau) -> list:
    out = []
    for k in range(len(t)):
        out.append(str(t.x_output(k)))
        out.append(str(t.z_output(k)))
    return out


def qiskit_images(c: Clifford) -> list:
    labels = c.to_labels(mode="B")  # n destabilizers (images of X_k), then n stabilizers (Z_k)
    n = c.num_qubits

    def conv(label):
        sign, body = label[0], label[1:]
        return sign + body[::-1].replace("I", "_")  # Qiskit puts qubit 0 last

    out = []
    for k in range(n):
        out.append(conv(labels[k]))
        out.append(conv(labels[n + k]))
    return out


def gen_tableaus():
    result = {}
    for name, g in sorted(stim.gate_data().items()):
        if not g.is_unitary:
            continue
        if name in ("SPP", "SPP_DAG"):
            continue  # Targets Pauli strings; no fixed size. Covered by frames.json.
        n = 2 if g.is_two_qubit_gate else 1
        s = stim_images(g.tableau)
        from_matrix = qiskit_images(Clifford.from_operator(Operator(np.array(g.unitary_matrix))))
        native = None
        if name in QISKIT_NATIVE:
            qc = QuantumCircuit(n)
            QISKIT_NATIVE[name](qc)
            native = qiskit_images(Clifford(qc))
        assert s == from_matrix, f"{name}: Stim {s} vs Qiskit(from matrix) {from_matrix}"
        assert native is None or s == native, f"{name}: Stim {s} vs Qiskit native {native}"
        result[name] = {"num_qubits": n, "images": s, "qiskit_native": native is not None}
    return result


# ------------------------------------------------------------------ frames

PAULI_BITS = {"_": (0, 0), "X": (1, 0), "Y": (1, 1), "Z": (0, 1)}


def all_frames(n: int) -> list:
    return ["".join(p) for p in itertools.product("_XYZ", repeat=n)]


def random_frames(n: int, k: int) -> list:
    return ["".join(RNG.choice("_XYZ") for _ in range(n)) for _ in range(k)]


def run_case(name: str, text: str, n: int, frames: list) -> dict:
    circuit = stim.Circuit(text)
    shots = len(frames)
    sim = stim.FlipSimulator(batch_size=shots, num_qubits=n, disable_stabilizer_randomization=True, seed=1)
    for s, f in enumerate(frames):
        for q, p in enumerate(f):
            if p != "_":
                sim.set_pauli_flip(p, qubit_index=q, instance_index=s)
    sim.do(circuit)
    finals = [str(p)[1:] for p in sim.peek_pauli_flips()]  # drop the sign character
    m = sim.get_measurement_flips()  # (measurements, shots)
    d = sim.get_detector_flips()
    o = sim.get_observable_flips()
    bits = lambda arr, s: "".join("1" if arr[k][s] else "0" for k in range(arr.shape[0]))  # noqa: E731
    return {
        "name": name,
        "text": text,
        "num_qubits": n,
        "shots": [
            {"start": frames[s], "end": finals[s], "m": bits(m, s), "d": bits(d, s), "o": bits(o, s)}
            for s in range(shots)
        ],
    }


def gen_frames():
    cases = []

    def add(name, text, n, frames=None):
        cases.append(run_case(name, text, n, frames or all_frames(n)))

    # Every unitary gate on two qubits (and reversed targets for pair gates).
    for name, g in sorted(stim.gate_data().items()):
        if not g.is_unitary or name in ("SPP", "SPP_DAG"):
            continue
        if g.is_two_qubit_gate:
            add(f"unitary {name}", f"{name} 0 1", 2)
            add(f"unitary {name} reversed", f"{name} 1 0", 2)
            add(f"unitary {name} 3q", f"{name} 0 2 1 0", 3)
        else:
            add(f"unitary {name}", f"{name} 0 1", 2)

    # Collapsing gates.
    for g in ["M", "MX", "MY", "MR", "MRX", "MRY", "R", "RX", "RY"]:
        add(f"collapse {g}", f"{g} 0 1", 2)
        add(f"collapse {g} repeated target", f"{g} 0 0 1", 2)
    for g in ["M", "MX", "MY", "MR", "MRX", "MRY"]:
        add(f"collapse {g} inverted", f"{g} !0 1", 2)
        add(f"collapse {g} noisy p=1", f"{g}(1) 0 !1", 2)

    # Pauli product measurements and rotations.
    add("MPP", "MPP X0*Z1 Y2", 3)
    add("MPP inverted", "MPP !Y0*Y1*Z2 X1", 3)
    add("MPP same qubit twice", "MPP X0*X0 Z0*X1", 2)
    add("MPP noisy p=1", "MPP(1) Z0*Z1*Z2", 3)
    add("MXX", "MXX 0 1", 2)
    add("MXX shared qubit", "MXX 0 1 1 2", 3)
    add("MYY", "MYY 0 2 !1 0", 3)
    add("MZZ", "MZZ !1 2 0 1", 3)
    add("MXX noisy p=1", "MXX(1) 0 1", 2)
    add("SPP", "SPP X0*Y1*Z2", 3)
    add("SPP_DAG", "SPP_DAG Z0*X1 !Y2", 3)
    add("SPP single", "SPP Y1", 2)

    # MPAD.
    add("MPAD", "MPAD 0 1\nM 0", 1)
    add("MPAD noisy p=1", "MPAD(1) 0 1", 1)

    # Classical control (records and sweep bits).
    add("CX by record", "M 2\nCX rec[-1] 0\nCY rec[-1] 1", 3)
    add("CZ by record both sides", "M 0\nCZ rec[-1] 1 2 rec[-1]", 3)
    add("XCZ YCZ by record", "MX 2\nXCZ 0 rec[-1]\nYCZ 1 rec[-1]", 3)
    add("CZ two records", "M 0 1\nCZ rec[-1] rec[-2]", 2)
    add("sweep bits are zero", "CX sweep[0] 0\nCZ 1 sweep[3]", 2)
    add("older records", "M 0 1 2\nCX rec[-3] 1 rec[-2] 2\nM 1 2", 3)

    # Detectors and observables.
    add("detectors", "M 0 1\nDETECTOR rec[-1] rec[-2]\nDETECTOR(1, 2) rec[-1]\nDETECTOR", 2)
    add("observable with paulis", "M 0 1\nOBSERVABLE_INCLUDE(1) rec[-1] X2 Z0\nOBSERVABLE_INCLUDE(0) Y1", 3)
    add("mpad detector", "MPAD 1\nDETECTOR rec[-1]", 1)

    # Noise with probability 0 or 1.
    add("X_ERROR", "X_ERROR(1) 0\nX_ERROR(0) 1", 2)
    add("Y_ERROR", "Y_ERROR(1) 1", 2)
    add("Z_ERROR", "Z_ERROR(1) 0 1", 2)
    add("DEPOLARIZE1 p=0", "DEPOLARIZE1(0) 0 1", 2)
    add("DEPOLARIZE2 p=0", "DEPOLARIZE2(0) 0 1", 2)
    for k, p in enumerate(["X", "Y", "Z"]):
        args = ["0", "0", "0"]
        args[k] = "1"
        add(f"PAULI_CHANNEL_1 {p}", f"PAULI_CHANNEL_1({', '.join(args)}) 0 1", 2)
    for k in range(15):
        args = ["0"] * 15
        args[k] = "1"
        add(f"PAULI_CHANNEL_2 index {k}", f"PAULI_CHANNEL_2({', '.join(args)}) 0 1", 2)
    add("E", "E(1) X0 Z1", 2)
    add("ELSE blocked", "E(1) X0\nELSE_CORRELATED_ERROR(1) Y1", 2)
    add("ELSE runs", "E(0) X0\nELSE_CORRELATED_ERROR(1) Y1\nELSE_CORRELATED_ERROR(1) Z0", 2)
    add("E resets chain", "E(1) X0\nE(1) Z1\nELSE_CORRELATED_ERROR(1) Y0", 2)
    add("I_ERROR", "I_ERROR(0.5) 0\nII_ERROR(0.1, 0.2) 0 1", 2)
    add("HERALDED_PAULI_CHANNEL_1 X", "HERALDED_PAULI_CHANNEL_1(0, 1, 0, 0) 0", 1)
    add("HERALDED_PAULI_CHANNEL_1 Y", "HERALDED_PAULI_CHANNEL_1(0, 0, 1, 0) 0", 1)
    add("HERALDED_PAULI_CHANNEL_1 Z", "HERALDED_PAULI_CHANNEL_1(0, 0, 0, 1) 0", 1)
    add("HERALDED_PAULI_CHANNEL_1 I", "HERALDED_PAULI_CHANNEL_1(1, 0, 0, 0) 0", 1)
    add("HERALDED_ERASE p=0", "HERALDED_ERASE(0) 0 1", 2)

    # Annotations and blocks.
    add("annotations", "TICK\nQUBIT_COORDS(1, 2) 0\nSHIFT_COORDS(3)\nX 0\nY 1\nZ 0\nI 1", 2)
    add("repeat", "REPEAT 3 {\n  CX 0 1\n  M 1\n  DETECTOR rec[-1]\n}\nOBSERVABLE_INCLUDE(0) rec[-2]", 2)

    # Random noiseless circuits with every frame-level feature.
    for k in range(150):
        n = RNG.randint(2, 6)
        add(f"random {k}", random_circuit(n), n, random_frames(n, 64))
    return cases


ONE_Q = ["H", "S", "S_DAG", "SQRT_X", "SQRT_Y_DAG", "C_XYZ", "C_ZYX", "H_XY", "H_NYZ", "X", "Y", "Z"]
TWO_Q = ["CX", "CY", "CZ", "XCX", "XCY", "YCY", "SWAP", "ISWAP", "ISWAP_DAG", "SQRT_XX", "SQRT_YY_DAG",
         "SQRT_ZZ", "CXSWAP", "SWAPCX", "CZSWAP", "XCZ", "YCZ", "YCX"]


def random_circuit(n: int) -> str:
    lines = []
    measured = 0
    for _ in range(RNG.randint(5, 30)):
        r = RNG.random()
        if r < 0.3:
            lines.append(f"{RNG.choice(ONE_Q)} " + " ".join(str(RNG.randrange(n)) for _ in range(RNG.randint(1, 3))))
        elif r < 0.55:
            a, b = RNG.sample(range(n), 2)
            lines.append(f"{RNG.choice(TWO_Q)} {a} {b}")
        elif r < 0.7:
            g = RNG.choice(["M", "MX", "MY", "MR", "MRX", "MRY", "R", "RX", "RY"])
            lines.append(f"{g} {RNG.randrange(n)}")
            measured += g.startswith("M")
        elif r < 0.8:
            qs = RNG.sample(range(n), RNG.randint(1, n))
            lines.append(("MPP " if RNG.random() < 0.7 else "SPP ") + "*".join(RNG.choice("XYZ") + str(q) for q in qs))
            measured += lines[-1].startswith("MPP")
        elif r < 0.87 and n >= 2:
            a, b = RNG.sample(range(n), 2)
            lines.append(f"{RNG.choice(['MXX', 'MYY', 'MZZ'])} {a} {b}")
            measured += 1
        elif r < 0.94 and measured:
            g = RNG.choice(["CX", "CY", "CZ"])
            lines.append(f"{g} rec[-{RNG.randint(1, measured)}] {RNG.randrange(n)}")
        elif measured:
            recs = " ".join(f"rec[-{RNG.randint(1, measured)}]" for _ in range(RNG.randint(1, 3)))
            lines.append(RNG.choice([f"DETECTOR {recs}", f"OBSERVABLE_INCLUDE({RNG.randint(0, 2)}) {recs}"]))
    return "\n".join(lines)


def main():
    tab = gen_tableaus()
    with open(os.path.join(OUT, "tableaus.json"), "w") as f:
        json.dump(tab, f, indent=1)
    frames = gen_frames()
    with open(os.path.join(OUT, "frames.json"), "w") as f:
        json.dump(frames, f, separators=(",", ":"))
    native = sum(v["qiskit_native"] for v in tab.values())
    shots = sum(len(c["shots"]) for c in frames)
    print(f"tableaus: {len(tab)} unitary gates (all agree Stim == Qiskit; {native} also vs Qiskit's own gate)")
    print(f"frames: {len(frames)} cases, {shots} shots")


if __name__ == "__main__":
    main()

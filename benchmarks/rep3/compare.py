"""Same 3-qubit repetition code in Qiskit Aer, Stim and Rusq.

Circuit: depolarizing noise on 3 data qubits, two parity checks on ancillas,
correction from the syndrome, then read the data. Success = data reads 000.

Noise: Qiskit depolarizing(0.5) = Stim DEPOLARIZE1(0.375) = Rusq depolarizing(0.375)
(X, Y, Z with 0.125 each). Exact logical error: 0.15625.

Run from the repo root:
    python benchmarks/rep3/compare.py [shots ...]
"""

import itertools
import json
import subprocess
import sys
import time

import numpy as np
import stim
from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister, transpile
from qiskit_aer import AerSimulator
from qiskit_aer.noise import depolarizing_error

QISKIT_P = 0.5
STIM_P = 0.375  # Stim and Rusq: X, Y, Z with p/3 each

# (s0, s1) -> data qubit to flip
CORRECTION = {(1, 0): 0, (1, 1): 1, (0, 1): 2}


def key(s0, s1, r0, r1, r2):
    """Common count key: 's0s1 r0r1r2' (syndrome, corrected data)."""
    return f"{s0}{s1} {r0}{r1}{r2}"


def exact_distribution():
    """Each data qubit is bit-flipped (X or Y) with q = 2/3 * 0.375 = 0.25."""
    q = 2 / 3 * STIM_P
    dist = {}
    for e in itertools.product([0, 1], repeat=3):
        prob = np.prod([q if bit else 1 - q for bit in e])
        s0, s1 = e[0] ^ e[1], e[1] ^ e[2]
        data = list(e)
        if (s0, s1) in CORRECTION:
            data[CORRECTION[(s0, s1)]] ^= 1
        k = key(s0, s1, *data)
        dist[k] = dist.get(k, 0) + prob
    return dist


def run_qiskit(shots):
    d = QuantumRegister(3, "d")
    a = QuantumRegister(2, "a")
    syn = ClassicalRegister(2, "syn")
    res = ClassicalRegister(3, "res")
    qc = QuantumCircuit(d, a, syn, res)

    err = depolarizing_error(QISKIT_P, 1)
    for i in range(3):
        qc.append(err, [d[i]])

    qc.cx(d[0], a[0])
    qc.cx(d[1], a[0])
    qc.measure(a[0], syn[0])
    qc.cx(d[1], a[1])
    qc.cx(d[2], a[1])
    qc.measure(a[1], syn[1])
    qc.reset(a)

    # Register value = s0 + 2*s1
    for (s0, s1), target in CORRECTION.items():
        with qc.if_test((syn, s0 + 2 * s1)):
            qc.x(d[target])

    qc.measure(d, res)

    sim = AerSimulator(method="statevector")
    tqc = transpile(qc, sim)
    start = time.perf_counter()
    result = sim.run(tqc, shots=shots, seed_simulator=1).result()
    wall = time.perf_counter() - start

    counts = {}
    for bits, n in result.get_counts().items():
        r, s = bits.split()  # Qiskit: "res syn", each register little-endian
        k = key(int(s[1]), int(s[0]), int(r[2]), int(r[1]), int(r[0]))
        counts[k] = counts.get(k, 0) + n
    return {"seconds": result.time_taken, "wall": wall, "counts": counts}


def run_stim(shots):
    circuit = stim.Circuit(f"""
        DEPOLARIZE1({STIM_P}) 0 1 2
        CX 0 3 1 3
        M 3
        CX 1 4 2 4
        M 4
        R 3 4
        M 0 1 2
    """)
    start = time.perf_counter()
    m = circuit.compile_sampler(seed=1).sample(shots).astype(np.uint8)
    seconds = time.perf_counter() - start

    # Stim has no nested classical if, so the same correction is applied to
    # the samples (an X before a Z-basis measurement only flips the result).
    s0, s1, data = m[:, 0], m[:, 1], m[:, 2:].copy()
    for (c0, c1), target in CORRECTION.items():
        data[:, target] ^= (s0 == c0) & (s1 == c1)

    keys, n = np.unique(np.column_stack([s0, s1, data]), axis=0, return_counts=True)
    counts = {key(*row): int(c) for row, c in zip(keys, n)}
    return {"seconds": seconds, "wall": seconds, "counts": counts}


def run_rusq(shots):
    start = time.perf_counter()
    out = subprocess.run(
        ["cargo", "run", "-q", "--release", "--example", "rep3", "--", str(shots)],
        check=True, capture_output=True, text=True,
    ).stdout
    wall = time.perf_counter() - start
    data = json.loads(out)
    return {"seconds": data["seconds"], "wall": wall, "counts": data["counts"]}


def logical_error(counts, shots):
    return sum(n for k, n in counts.items() if not k.endswith("000")) / shots


def tvd(counts, shots, exact):
    """Total variation distance between measured and exact distributions."""
    keys = set(counts) | set(exact)
    return 0.5 * sum(abs(counts.get(k, 0) / shots - exact.get(k, 0)) for k in keys)


def main():
    shot_list = [int(s) for s in sys.argv[1:]] or [1_000, 100_000, 1_000_000]
    exact = exact_distribution()
    exact_pl = sum(p for k, p in exact.items() if not k.endswith("000"))

    subprocess.run(["cargo", "build", "-q", "--release", "--example", "rep3"], check=True)

    print(f"Exact logical error: {exact_pl:.5f}\n")
    print(f"{'shots':>9}  {'sdk':<7} {'P_L':>8} {'|P_L-exact|':>11} {'TVD':>7} {'sim s':>8} {'wall s':>8}")
    for shots in shot_list:
        for name, run in [("qiskit", run_qiskit), ("stim", run_stim), ("rusq", run_rusq)]:
            r = run(shots)
            pl = logical_error(r["counts"], shots)
            print(
                f"{shots:>9}  {name:<7} {pl:>8.5f} {abs(pl - exact_pl):>11.5f} "
                f"{tvd(r['counts'], shots, exact):>7.4f} {r['seconds']:>8.4f} {r['wall']:>8.4f}"
            )
        print()

    # Standard error of P_L for the largest run, to judge the differences above.
    n = shot_list[-1]
    print(f"1-sigma statistical error at {n} shots: {np.sqrt(exact_pl * (1 - exact_pl) / n):.5f}")


if __name__ == "__main__":
    main()

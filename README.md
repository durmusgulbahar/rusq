# Rusq

**A fast, type-safe quantum computing SDK written in pure Rust, built for quantum error correction research.**

[![CI](https://github.com/durmusgulbahar/rusq/actions/workflows/ci.yml/badge.svg)](https://github.com/durmusgulbahar/rusq/actions/workflows/ci.yml)
[![License: MIT OR Apache-2.0](https://img.shields.io/badge/license-MIT%20OR%20Apache--2.0-blue.svg)](#license)

> ⚠️ Rusq is **pre-1.0** and under active development. APIs will change.

Rusq lets you build quantum circuits, simulate them (with noise), read and
write OpenQASM, transpile them for real hardware, and run them on IBM Quantum.
It is designed around one goal: making large **QEC simulations** (repetition
codes, surface codes, threshold studies) fast and reproducible.

**New here? The [user guide](docs/guide.md) goes from a small circuit to a plot of logical error rates.**

## Quick start

```rust
use rusq_core::QuantumCircuit;
use rusq_qasm::{OpenQasm3Generator, QuantumBackend};
use rusq_sim::StatevectorSimulator;

let mut qc = QuantumCircuit::new();
let q = qc.add_register("q", 2);
let c = qc.add_classical_register("c", 2);
qc.h(q);
qc.cx(q, q + 1);
qc.measure(q, c);
qc.measure(q + 1, c + 1);

println!("{}", qc.draw());
let result = StatevectorSimulator.run(&qc, 1000).unwrap();   // ≈ {"00": 500, "11": 500}
let qasm = OpenQasm3Generator.generate(&qc).unwrap();
let same = rusq_qasm::parse(&qasm).unwrap();        // also reads OpenQASM 2
assert_eq!(same.instructions, qc.instructions);
```

```text
q[0]: ─H──●──M──
q[1]: ────⊕──M──
c[0]: ═══════╡══
c[1]: ═══════╡══
```

Run it yourself:

```sh
git clone https://github.com/durmusgulbahar/rusq
cd rusq
cargo run --example quickstart
```

### The `rusq` command line

Stim's and PyMatching's command names, flags and result formats; JSON reports for
scripts and agents (`rusq help` lists everything):

```sh
cargo install --path rusq_cli    # or: cargo build --release -p rusq_cli
rusq gen --code surface_code --task rotated_memory_z --distance 5 --rounds 5 \
    --after_clifford_depolarization 0.001 --out c.stim
rusq analyze_errors --in c.stim --decompose_errors --out c.dem
rusq detect --in c.stim --shots 100000 --seed 1 --out d.b8 --out_format b8 --obs_out o.b8 --obs_out_format b8
rusq count_mistakes --dem c.dem --in d.b8 --in_format b8 --obs_in o.b8 --obs_in_format b8
rusq estimate --in c.stim --shots 1000000 --seed 1     # sample + decode, prints JSON
rusq collect --code surface_code --task rotated_memory_z --distance 3,5,7 --p 0.002,0.005,0.008 \
    --max_shots 10000000 --max_errors 1000 --save results.csv    # a sweep; run again to resume
rusq distance --in c.stim            # the smallest unnoticed logical error, prints JSON
rusq explain_errors --in c.stim      # which faults in the circuit cause each error
rusq diagram --in c.stim             # the circuit as text, or as an SVG image
```

### Python

Stim's and PyMatching's names, NumPy arrays, all cores (see
[`rusq_py/tests/test_rusq.py`](rusq_py/tests/test_rusq.py)):

```sh
cd rusq_py && pip install maturin && maturin develop --release
```

```python
import rusq
c = rusq.Circuit.generated("surface_code:rotated_memory_z", distance=5, rounds=5,
                           after_clifford_depolarization=0.001)
dets, obs = c.compile_detector_sampler(seed=1).sample(100_000, separate_observables=True)
m = rusq.Matching(c.detector_error_model(decompose_errors=True))  # or a stim.DetectorErrorModel
errors = (m.decode_batch(dets) != obs).any(axis=1).sum()
rusq.estimate(c, 1_000_000, seed=1)   # sample + decode in Rust: {'errors': ..., ...}
```

## Features

| Area | What you get |
|---|---|
| **Circuits** | Qiskit's standard gates: H, X, Y, Z, S, T, √X, P, RX/RY/RZ, U, CX, CZ, CP, SWAP, RXX/RYY/RZZ, ECR, CCX, … and any of them with more controls · named quantum & classical registers · `compose`, `inverse`, `power`, `depth`, `count_ops` · symbolic `Parameter`s, their sums and multiples, with `bind` · mid-circuit measurement, reset, nested `if` (feed-forward) |
| **Simulation** | Statevector simulator (bitwise kernels, shots parallelised with Rayon) · density-matrix simulator (exact Kraus channels, purity, fidelity, ⟨Z⟩) |
| **Noise** | Depolarizing, bit flip, phase flip, amplitude damping (T1), phase damping (T2) |
| **Compilation** | Peephole optimizer · `PassManager` · coupling maps (linear, ring, grid, full) · layout & routing (SABRE) · translation into the gates of a device with few two-qubit gates, on its best qubits (`for_device`: RZ, SX, X, CZ or CX) · writes OpenQASM 3, reads OpenQASM 2 and 3 |
| **Algorithms** | QFT / inverse QFT · Grover (any number of qubits) · QAOA MaxCut (parameterised) |
| **Error correction** | Stim-compatible circuits, sampling and detector error models · code generators (repetition, surface, color, CSS, bivariate bicycle) · matching, correlated matching, BP+OSD and Relay-BP decoders · leakage · shortest logical errors, and where in the circuit errors come from · Pauli strings and Clifford tableaus · command line and Python |
| **Execution** | `QuantumProvider` trait · local simulator provider · IBM Quantum Platform (Sampler V2 REST API; translates circuits for the device; not yet verified live) |
| **Visualisation** | ASCII circuit drawer · timelines of `.stim` circuits as text (the same as Stim's) and SVG |

## Workspace layout

| Crate | Purpose |
|---|---|
| [`rusq_core`](rusq_core) | Intermediate representation: `Gate`, `QuantumCircuit`, parameters, optimizer, drawer |
| [`rusq_sim`](rusq_sim) | Statevector and density-matrix simulators |
| [`rusq_qasm`](rusq_qasm) | Writes OpenQASM 3; reads OpenQASM 2 and 3 (gate definitions, modifiers, `if` / `else`) |
| [`rusq_transpile`](rusq_transpile) | Layout, routing, optimisation, and translation into the gates of a device |
| [`rusq_algorithms`](rusq_algorithms) | Ready-made algorithm circuits |
| [`rusq_providers`](rusq_providers) | Local and cloud (IBM Quantum) execution backends |
| [`rusq_stab`](rusq_stab) | Stabilizer / QEC layer: Stim-compatible `.stim` circuits, frame and tableau simulators, detector error models |
| [`rusq_decode`](rusq_decode) | QEC decoders: minimum-weight perfect matching (a Rust port of PyMatching 2's sparse blossom, from its own crate [`rust_matching`](https://github.com/durmusgulbahar/rust_matching)) |
| [`rusq_cli`](rusq_cli) | The `rusq` command line (QEC sampling, error models, decoding) and demos |
| [`rusq_py`](rusq_py) | Python bindings of the QEC layer (`import rusq`; built with maturin, outside the workspace) |

The design follows a compiler "hourglass": a user-facing builder API on top,
a backend-agnostic IR in the middle, and pluggable backends (simulators,
QASM, hardware providers) at the bottom.

## Limits

Circuits and models from outside cannot exhaust the machine: a simulation, analysis or
decoder that would take more than 4 GiB is refused with an error (set
`RUSQ_MAX_MEMORY_GIB` to change this; 4 GiB are 27 qubits of a statevector with measurements
and 13 of a density matrix), as are `REPEAT` blocks nested more than 256 deep
and circuits of more than 2^32 steps. See `rusq_stab::limits`. An OpenQASM program may
stand for at most 10 million operations and 2^24 qubits; no files are read for `include`.

## Development

```sh
cargo test --workspace                          # run all tests
cargo clippy --workspace --all-targets -- -D warnings
cargo fmt --all
cargo run -p rusq_cli                           # run the demo binary
(cd rusq_py && maturin develop --release) && python -m pytest rusq_py/tests   # Python bindings
```

## Roadmap

What is done and what is planned: [ROADMAP.md](ROADMAP.md).

## Reference SDKs

Rusq is checked against [Qiskit](https://github.com/Qiskit/qiskit), [Riverlane Deltakit](https://riverlane.com/deltakit), [Google Stim](https://github.com/quantumlib/stim) and [Quantinuum PECOS](https://github.com/PECOS-packages/PECOS) — see [docs/references.md](docs/references.md).

## Contributing

Contributions are very welcome! Please read [CONTRIBUTING.md](CONTRIBUTING.md).

## License

Licensed under either of

- Apache License, Version 2.0 ([LICENSE-APACHE](LICENSE-APACHE))
- MIT license ([LICENSE-MIT](LICENSE-MIT))

at your option.

Unless you explicitly state otherwise, any contribution intentionally submitted
for inclusion in the work by you, as defined in the Apache-2.0 license, shall be
dual licensed as above, without any additional terms or conditions.

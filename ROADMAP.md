# Rusq Roadmap

Rusq aims to be a fast, type-safe, Rust-native quantum computing SDK with a
first-class focus on **quantum error correction (QEC)** research.

Status legend: `[x]` done · `[~]` in progress · `[ ]` todo. Checked against the code on 2026-12-25.

---

## Phase 0 — Open-source foundation (v0.1.0)

Goal: anyone can clone, build, test, and understand the project.

- [x] Dual license `MIT OR Apache-2.0` (Rust ecosystem convention)
- [x] Unified workspace metadata (`[workspace.package]`: edition, version, license, repository)
- [x] Shared dependency versions via `[workspace.dependencies]` (e.g. `thiserror` 1 vs 2 mismatch)
- [x] Rewrite `README.md` (what/why, quick start, crate map, feature matrix, status)
- [x] `CONTRIBUTING.md`
- [ ] `CODE_OF_CONDUCT.md`, issue/PR templates
- [x] GitHub Actions CI: `fmt --check`, `clippy -D warnings`, `test`, the oldest supported Rust (1.88), the Python package on Linux and macOS
- [ ] CI for the Rust crates on macOS and Windows
- [x] Zero clippy warnings across the workspace
- [x] `.gitignore`: `.DS_Store`; untrack committed `.DS_Store` files
- [~] Move personal notes / screenshots out of the repo root (notes now in `docs/reports/`; two screenshots still in root)
- [~] Turn demo code in `rusq_cli` into proper `examples/` (`quickstart`, `draw_demo` and `rep3` are; `main.rs`, `sim.rs`, `sim_test.rs` and `optimizer.rs` are not)
- [ ] `NOTICE` for the ported code (PyMatching, `ldpc`, `relay-bp`, Stim's formats)
- [x] `CHANGELOG.md` (Keep a Changelog format)

## Phase 1 — Correctness & robustness of the core

Goal: no silent wrong answers, no panics on user error.

Full findings with evidence: `docs/reports/2026-12-05.md` (audit section).

All audit items A1–A7, B1–B5, C1–C5 and D1–D8 were fixed on 2026-12-05
(see `docs/reports/2026-12-05.md`).

- [x] Simulator physics: reset, amplitude damping, DM measurement + feed-forward (exact branches)
- [x] Router: logical `SWAP`, `CP`, gates inside `if`, spare physical qubits
- [x] `qft` / `inverse_qft` use little-endian order; `optimal_iterations` exact formula
- [x] Circuit-level `validate()` (indices, repeated qubits, probabilities), used by simulators, QASM, router, IBM
- [x] Cross-check statevector vs density-matrix simulators (integration tests)
- [x] ASCII drawer: own column per measurement, full barrier, `if` after its measurement, spans block rows
- [x] Consistent `RZ` convention (standard `diag(e^{-iθ/2}, e^{iθ/2})` in both simulators)
- [x] Shot sampling fast path for terminal-measurement circuits (~500–1600× at 12–16 qubits)
- [x] IBM provider ported to quantum.cloud.ibm.com (IAM + Service-CRN), bit order fixed, registers merged
- [ ] **IBM provider: verify against a live account** (needs the author's account)
- [x] IBM provider translates circuits for the device (ISA circuits), checked with `qiskit-ibm-runtime`
- [x] Simulators, transpiler passes and the local provider return `Result` instead of panicking on invalid circuits, unbound parameters or too many qubits
- [x] QASM backend: `RusqError` instead of `Result<_, String>`
- [x] One definition of each gate (`Gate::unitary`) and one kernel for both simulators
- [ ] Document the depolarizing convention (Rusq: X/Y/Z each p/3; Qiskit: p/4 incl. identity) and offer both
- [x] Router refuses gates on three or more qubits; `for_device` decomposes them first

## Phase 2 — API completeness

- [x] More gates: `SX`, `U(θ,φ,λ)`, `P(θ)`, `CY`, `CH`, `CRX/CRY/CRZ`, `RXX/RYY/RZZ`, `ECR`, `CSWAP`, any gate with any number of controls
- [ ] `If` with `else` branch and register-valued conditions (`if (c == 5)`) in the builder (the OpenQASM reader turns them into `if`s on single bits)
- [x] Parameter expressions: sums and multiples (`2*theta + phi`)
- [x] `QuantumCircuit::measure_all()`
- [x] Grover for n > 3 qubits
- [x] `QuantumCircuit::inverse()`, `depth()`, `count_ops()`, `power()`
- [ ] Observables & expectation values (`PauliString`, `SparsePauliOp`, `⟨ψ|H|ψ⟩`)
- [x] OpenQASM **parser**: version 2, and the circuits of version 3 (not: loops, subroutines, classical arithmetic, timing)
- [ ] Python bindings of the circuit layer (`rusq_py` has the QEC layer only)
- [ ] `serde` support for circuits and results (JSON)

## Phase 3 — QEC toolkit (thesis core)

- [x] `rusq_stab`: `.stim` circuits, same behaviour as Stim
- [x] Circuit generators: repetition, rotated and unrotated surface, color codes (`rusq_stab::generate`, the same circuits as `stim.Circuit.generated`)
- [x] CSS codes from parity checks, bivariate bicycle and hypergraph-product codes, memory circuits for any CSS code (`rusq_stab::css`)
- [ ] Ready-made small codes: Shor 9-qubit, Steane 7-qubit (possible today through `css` with their parity checks)
- [x] Detector / observable annotations, detector error models bit-identical to Stim's, loop folding
- [x] Circuit-level noise: gate, measurement, idle and reset errors, leakage
- [x] Modular decoders: one `Decoder` trait
  - [x] Matching: Rust port of PyMatching 2's sparse blossom, plain and correlated ([`rust_matching`](https://github.com/durmusgulbahar/rust_matching))
  - [x] BP+OSD (port of `ldpc`) and Relay-BP (port of IBM's `relay-bp`)
  - [ ] Lookup table, Union-Find
- [x] Analysis: shortest graphlike error, search for undetectable logical errors, maxSAT export, explaining errors
- [x] Experiment runner: sweep `p` and `d`, stop after enough errors, write results to a file and resume
- [x] Diagrams of `.stim` circuits: text and SVG timelines
- [ ] Port the `mwpm.jsx` visualizer into `examples/` or a docs site

## Phase 4 — Performance

- [x] Stabilizer (tableau) simulator and Pauli frame simulator
- [x] SIMD in the frame simulator (NEON, SSE2; AVX2 when built for it)
- [x] Comparisons with Stim, PyMatching, `ldpc`, `relay-bp` and Qiskit Aer (`benchmarks/`, results in `docs/`)
- [ ] One reproducible benchmark suite: time and peak memory, one and many threads, Linux and macOS
- [ ] SIMD / chunked parallel gate kernels for large statevectors
- [ ] Gate fusion pass
- [ ] A smaller `Gate` (104 bytes): it decides the memory of large translated circuits
- [ ] Optional GPU backend (feature-gated)

## Phase 5 — Transpiler & hardware

- [x] Basis-gate decomposition: `{rz, sx, x}` with `cz` or `cx`, any gate, any number of controls, symbolic angles
- [x] 1-qubit gate resynthesis
- [x] SABRE layout & routing, two-qubit block resynthesis: fewer two-qubit gates than Qiskit's level 3 on average
- [ ] Commutation-aware cancellation, cheaper gates with many controls
- [x] The qubits and connections with the fewest errors, never broken ones
- [ ] Errors of idle qubits (T1, T2) and of connections while routing; IBM's fractional gates (`rx`, `rzz`)
- [ ] IBM provider: integration test behind a feature flag + env var token, async (`tokio`) variant
- [ ] Additional providers (IonQ, AWS Braket) behind cargo features

## Phase 6 — Ecosystem & release

- [x] Python bindings of the QEC layer (`rusq_py`, PyO3 + maturin; not on PyPI)
- [x] `PauliString` and `Tableau` in Rust and Python
- [ ] Python bindings of the circuit layer
- [ ] `rusq` facade crate re-exporting all sub-crates
- [x] Command line for the QEC layer: `rusq gen`, `sample`, `detect`, `analyze_errors`, `explain_errors`, `distance`, `diagram`, `convert`, `predict`, `count_mistakes`, `estimate`, `collect`, `stats`
- [x] User guide: from a circuit to a logical error rate ([docs/guide.md](docs/guide.md))
- [ ] Tutorials: a new code, a new decoder, a circuit from hardware
- [ ] A new name: `rusq` is taken on crates.io (the author picks it)
- [ ] Publish to crates.io and PyPI once mature: see the criteria in [docs/reports/cargo-crate-open-source-roadmap.md](docs/reports/cargo-crate-open-source-roadmap.md)

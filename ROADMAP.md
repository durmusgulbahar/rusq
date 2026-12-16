# Rusq Roadmap

Rusq aims to be a fast, type-safe, Rust-native quantum computing SDK with a
first-class focus on **quantum error correction (QEC)** research.

Status legend: `[x]` done · `[~]` in progress · `[ ]` todo

---

## Phase 0 — Open-source foundation (v0.1.0)

Goal: anyone can clone, build, test, and understand the project.

- [x] Dual license `MIT OR Apache-2.0` (Rust ecosystem convention)
- [x] Unified workspace metadata (`[workspace.package]`: edition, version, license, repository)
- [x] Shared dependency versions via `[workspace.dependencies]` (e.g. `thiserror` 1 vs 2 mismatch)
- [x] Rewrite `README.md` (what/why, quick start, crate map, feature matrix, status)
- [x] `CONTRIBUTING.md`
- [ ] `CODE_OF_CONDUCT.md`, issue/PR templates
- [x] GitHub Actions CI: `fmt --check`, `clippy -D warnings`, `test` (single job)
- [x] Zero clippy warnings across the workspace
- [x] `.gitignore`: `.DS_Store`; untrack committed `.DS_Store` files
- [~] Move personal notes / screenshots out of the repo root (notes now in `docs/reports/`; screenshots and `mwpm.jsx` still in root)
- [ ] Turn demo code in `rusq_cli` into proper `examples/` (one file per demo)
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
- [ ] **IBM provider: verify against a live account** (results format, `default_shots`)
- [ ] IBM hardware requires ISA circuits → basis-gate translation (see Phase 5)
- [ ] Simulators return `Result` instead of panicking on invalid circuits / unbound parameters
- [ ] QASM backend: use `RusqError` instead of `Result<_, String>`
- [ ] Unify gate-kernel definitions (statevector and DM each define their own matrices)
- [ ] Document the depolarizing convention (Rusq: X/Y/Z each p/3; Qiskit: p/4 incl. identity) and offer both
- [ ] Router: route `CCX` (or decompose it first)

## Phase 2 — API completeness

- [ ] More gates: `SX`, `U(θ,φ,λ)`, `P(θ)`, `CY`, `CH`, `CRX/CRY/CRZ`, `RXX/RZZ`, `CSWAP`, multi-controlled X/Z
- [ ] `If` with `else` branch and register-valued conditions (`if (c == 5)`)
- [ ] Parameter expressions (`2*theta + phi`), not just bare symbols
- [x] `QuantumCircuit::measure_all()`
- [ ] Grover for n > 3 qubits (needs multi-controlled Z with ancillas)
- [ ] `QuantumCircuit::inverse()`, `depth()`, `count_ops()`, `power()`
- [ ] Observables & expectation values (`PauliString`, `SparsePauliOp`, `⟨ψ|H|ψ⟩`)
- [ ] OpenQASM 3 **parser** (import circuits, round-trip tests)
- [ ] `serde` support for circuits and results (JSON)

## Phase 3 — QEC toolkit (thesis core)

- [ ] `rusq_qec` crate
- [ ] Code library: 3-qubit bit/phase flip, Shor 9-qubit, Steane 7-qubit
- [ ] `SurfaceCode::rotated(d)` / `SurfaceCode::unrotated(d)` circuit generators (memory experiments, `rounds` parameter)
- [ ] Detector / observable annotations (syndrome differences between rounds)
- [ ] Circuit-level noise models (gate, measurement, idle, reset errors)
- [ ] Modular decoders: one `Decoder` trait + one shared decoder test suite run against every implementation
  - [ ] **Rust-native port of PyMatching 2 (sparse blossom)** as the first decoder. No Python. Decided 2026-12-16 after fusion-blossom measured 12-46x slower than PyMatching; see `docs/benchmarks/2026-12-16-mwpm-fusion-vs-pymatching.md`
  - [ ] Later algorithms plug into the same trait (lookup table, Union-Find, BP+OSD, Relay-BP for qLDPC, …)
- [ ] Threshold experiment runner: sweep `p` and `d`, output CSV, plot logical vs physical error rate
- [ ] Port the `mwpm.jsx` visualizer into `examples/` or a docs site

## Phase 4 — Performance

- [ ] **Stabilizer (Clifford) simulator** (CHP / tableau) — mandatory for surface codes with d ≥ 5 (statevector cannot scale)
- [ ] Criterion benchmarks (`benches/`) + published comparison against the main sources (Qiskit Aer, Stim, PECOS, Deltakit) in `docs/benchmarks/`
- [ ] SIMD / chunked parallel gate kernels for large statevectors
- [ ] Gate fusion pass
- [ ] Optional GPU backend (feature-gated)

## Phase 5 — Transpiler & hardware

- [ ] Basis-gate decomposition (e.g. IBM `{rz, sx, x, cx/ecr}`)
- [ ] SABRE layout & routing (replacing `BasicSwapRouter`)
- [ ] 1-qubit gate resynthesis, commutation-aware cancellation
- [ ] IBM provider: integration test behind a feature flag + env var token, async (`tokio`) variant
- [ ] Additional providers (IonQ, AWS Braket) behind cargo features

## Phase 6 — Ecosystem & release

- [ ] Python bindings via PyO3 + maturin (`pip install rusq`) — biggest adoption lever
- [ ] `rusq` facade crate re-exporting all sub-crates
- [ ] Real CLI (`rusq run circuit.qasm --shots 1000 --noise depolarizing:0.01`) with `clap`
- [ ] Docs site (mdBook): tutorials (Bell, Grover, QAOA, repetition code, surface code)
- [ ] Publish to crates.io (v0.1.0), semantic versioning

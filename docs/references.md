# Reference SDKs

Rusq is compared against these projects for features, correctness and performance.
Every new feature should be checked against at least one main source:
same circuit → same result, plus a speed comparison where it makes sense.

Last surveyed: 2026-12-05.

## Main sources (decided 2026-12-05)

| SDK | By | Language | License | What it is | Why it matters for Rusq |
|---|---|---|---|---|---|
| [Qiskit](https://github.com/Qiskit/qiskit) + Qiskit Aer | IBM | Python / C++ / Rust | Apache-2.0 | General quantum SDK: circuits, transpiler, simulators, IBM hardware | Reference for circuit API, transpiler, statevector / density-matrix results, IBM execution |
| [Deltakit](https://riverlane.com/deltakit) | Riverlane | Python | open source (core) + proprietary cloud decoders | QEC experiment platform: generate QEC circuits, add noise, simulate (Stim), decode (PyMatching), analyse; launched Sept 2025 | Reference for the QEC workflow Rusq wants (Phase 3) |
| [Stim](https://github.com/quantumlib/stim) | Google (Craig Gidney) | C++ / Python | Apache-2.0 | Very fast stabilizer (Clifford) circuit simulator for QEC; detector error models; ships `sinter` (Monte Carlo sampling) and Crumble (editor) | The speed bar for QEC simulation; Rusq's stabilizer simulator (Phase 4) must be measured against it. Clifford gates only (no T / Toffoli) |
| [PECOS](https://github.com/PECOS-packages/PECOS) | Quantinuum | Python + Rust core | Apache-2.0 | Framework to build and evaluate QEC protocols and hybrid programs; standalone Rust crates (`pecos-simulators`, `pecos-qec`) | Closest to Rusq in design and language: the direct Rust comparison |

## Decoder

- **Decoder for now: [PyMatching](https://github.com/oscarhiggott/PyMatching)**
  (sparse-blossom MWPM, C++ core with Python bindings, Apache-2.0).
  Rusq calls it through Python via PyO3 (decided 2026-12-05).
- **Modular by design:** every decoder implements one shared trait, and one shared
  decoder test suite runs against every implementation, so algorithms can be swapped
  and compared on the same syndromes. PyMatching is the first implementation behind
  that trait; other algorithms (Rusq's own MWPM, Union-Find, BP+OSD, …) can be added later.
- A detailed decoder comparison (fusion-blossom, ldpc, Tesseract, …) will be discussed separately.

## Other candidates (not main sources for now)

### Full QEC frameworks
| SDK | By | Language | License | Notes |
|---|---|---|---|---|
| [QDK for error correction (qdk-ec)](https://github.com/microsoft/qdk-ec) | Microsoft | **Rust** + Python | MIT | High-performance QEC tooling (`binar`, `paulimer`, `pauliverse`; `deq` decoder) — the other Rust-based competitor |
| [CUDA-Q QEC](https://nvidia.github.io/cudaqx/components/qec/introduction.html) | NVIDIA | C++ / Python | Apache-2.0 | Codes + decoders as plugins, GPU decoders, real-time decoding, detector error models |
| [Qiskit QEC](https://github.com/qiskit-community/qiskit-qec) | IBM community | Python | Apache-2.0 | QEC on top of Qiskit; README says early stage, breaking changes |
| [Loom](https://loom-docs.pages.dev) | Entropica Labs | Python | Apache-2.0 | Surface codes and lattice surgery experiments; uses Stim + PyMatching |
| [tqec](https://github.com/tqec/tqec) | open community | Python | Apache-2.0 | Compiler from logical 3D block diagrams to surface-code / lattice-surgery circuits (Stim output) |
| [qecsim](https://qecsim.github.io) | academic | Python | BSD-3 | Classic code-capacity / phenomenological stabilizer-code simulator; good for textbook threshold checks |

### Decoders
| Decoder | By | Language | License | Notes |
|---|---|---|---|---|
| [PyMatching](https://github.com/oscarhiggott/PyMatching) | O. Higgott / Google | C++ / Python | Apache-2.0 | Sparse-blossom MWPM; de-facto standard; reads Stim detector error models. **Reference for Rusq's MWPM decoder** |
| [fusion-blossom](https://github.com/yuewuo/fusion-blossom) | Yue Wu | **Rust** / Python | MIT | Parallel MWPM in Rust — directly reusable or comparable |
| [ldpc / BP+OSD](https://github.com/quantumgizmos/ldpc) | J. Roffe | C++ / Python | MIT | BP+OSD, BP+LSD, union-find decoders for qLDPC codes |
| [Tesseract](https://pypi.org/project/tesseract-decoder/) | Google | C++ / Python | Apache-2.0 | Search-based most-likely-error decoder for LDPC / color codes (arXiv:2503.10988) |

## How comparisons are done
- **Correctness:** same circuit in both SDKs → distributions agree within statistical error
  (exact for density matrices), as in `rusq_sim/tests/physics.rs`.
- **Performance:** same circuit, same shots, release builds, wall-clock time.
  Results go into `docs/benchmarks/` with the versions used.
- **Features:** keep a feature matrix (Rusq vs. main sources) in the README once Phase 3 starts.

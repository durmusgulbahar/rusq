# Gap analysis: what Stim and Qiskit do not do (2026-12-16)

Source: shallow clones of `quantumlib/Stim`, `Qiskit/qiskit` and `Qiskit/qiskit-aer`
(main branches, 2026-12-16), read directly. Each point names where it was checked.

## Stim

| Gap | Evidence |
|---|---|
| **No ARM SIMD.** Only AVX2 (256-bit) and SSE2 (128-bit) words; everything else, including Apple Silicon and AWS Graviton, falls back to 64-bit words. | `src/stim/mem/simd_word.h`: `#if __AVX2__ … #elif __SSE2__ … #else 64`; no NEON code in `src/`. |
| **Single-threaded core.** Parallelism comes from `sinter` starting Python worker processes. | No `std::thread` in `src/stim`; `glue/sample/src/sinter/_collection/_collection_manager.py` uses `multiprocessing`. |
| **Pauli noise only.** No amplitude damping, T1/T2 or coherent errors. Leakage appears only as a placeholder tag "for an advanced simulator". | Gate list in `src/stim/gates/`; `doc/gates.md` (`I_ERROR[LEAKAGE_NOISE_FOR_AN_ADVANCED_SIMULATOR]`). |
| **Clifford only.** No T gate or other non-Clifford gates. | Gate list in `src/stim/gates/`. |
| **Feedback only as a Pauli controlled by one measurement** (`CX rec[-1] q`); no general classical logic (e.g. "if s0=1 and s1=0"). | `doc/file_format_stim_circuit.md`, lines 220-230. |
| **No decoders.** `sinter` wraps external ones: PyMatching, fusion-blossom, mwpf. No BP+OSD built in. | `glue/sample/src/sinter/_decoding/`. |
| **Code generators only for repetition, surface and color codes.** No qLDPC (bivariate bicycle, hypergraph product). | `src/stim/gen/`. |
| **The pipeline is spread over tools.** Circuit → DEM in Stim, decoding in another package, statistics in sinter (Python), joined across processes. | Repository layout. |

What Stim does very well, and what Rusq must match before claiming more:
frame simulator, tableau simulator, detector error model (`circuit_to_dem`,
`error_analyzer`), DEM sampler, `.stim`/`.dem` formats, bit-packed SIMD tables.

## Qiskit + Aer

| Gap | Evidence |
|---|---|
| **No QEC layer**: no detectors, no detector error model, no decoders, no code library. | `qiskit/qiskit/`: no such module; only Clifford/Pauli algebra in `quantum_info/operators/symplectic/`. |
| **Aer is in "Reduced Maintenance Mode"**: critical bug fixes only. | `qiskit-aer/README.md`. |
| Aer has realistic noise (Kraus, amplitude/phase damping, thermal relaxation) but simulates it with statevector or density matrix, which is far slower than frame simulation for QEC. | `qiskit_aer/noise/errors/standard_errors.py`. |

Note: **Qiskit itself is moving to Rust** (`qiskit/crates/`: circuit, transpiler,
qasm3, C API). "Written in Rust" is therefore not a differentiator against Qiskit.

## Where Rusq can be better (candidates)

1. **QEC with realistic noise at scale.** Stim is fast but Pauli-only. Aer is
   realistic but slow and barely maintained. Leakage and amplitude damping inside
   QEC circuits are active research topics with no fast, maintained tool.
2. **One native pipeline**: circuit → DEM → decode → statistics, in one process,
   multithreaded, without Python workers.
3. **First-class ARM performance** (NEON): Apple Silicon, Graviton, Grace.
4. **qLDPC built in**: code constructions plus BP+OSD-style decoders behind the
   same `Decoder` trait.
5. **Richer classical feed-forward** than Stim's single-measurement Pauli feedback.
6. Later, the agent layer: a compact, validated interface for AI agents.

Order of work is unchanged: match Stim's results first (correctness), then
memory, then speed.

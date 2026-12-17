# Stim, Qiskit and Rusq: a module-by-module study (v2, 2026-12-16)

Second, deeper version. v1 covered only module structure. This version is based on
reading the core source files in full: Stim's frame simulator, noise sampling, bit
tables, measurement record, error analyzer, tableau collapse, generators and the sinter
decoder/sampler classes; Qiskit's circuit data model, Target, MIR and bivariate-bicycle
targets, primitives and Aer's shot executor.

Sources (local clones in `/Users/dgulbahar/Desktop/SELF_PROJECTS/qiskit-stim-repo/`):

| Repo | Commit | Date |
|---|---|---|
| `quantumlib/Stim` | `ffe0d04` | 2026-10-28 |
| `Qiskit/qiskit` | `fe4afe3` | 2026-12-15 |
| `Qiskit/qiskit-aer` | `cb25c05` | 2026-11-23 |

File references are relative to each repo root. Points not taken from these repos are
marked *(not from the repo)*.

Contents:
1. Stim: how it works
2. Qiskit and Aer: how they work
3. What people in quantum computing need (independent of Rusq)
4. Service by service: Qiskit vs Stim vs Rusq, and how Rusq will build it
5. Correctness traps learned from the sources
6. Where Rusq can be faster or leaner (with evidence)
7. Order of work

---

## 1. Stim: how it works

Size: ≈53k lines C++ in `src/stim` (non-test), ≈32k lines Python bindings,
≈35k lines C++ tests, plus ≈41k lines in `glue/` (sinter, stimflow, crumble, …).

### 1.1 Circuit representation (`src/stim/circuit/`)

- **`Circuit`** = `std::vector<CircuitInstruction> operations` + `std::vector<Circuit> blocks`
  (REPEAT bodies) + three `MonotonicBuffer`s that hold all variable-size data
  (`target_buf`, `arg_buf`, `tag_buf`). Instructions only hold `SpanRef`s into
  these buffers, so a circuit is a few large allocations, not one per instruction.
- **`CircuitInstruction`** = `GateType` + `args` (span of `double`) + `targets` (span of
  `GateTarget`) + `tag` (free string, ignored by simulation).
- **`GateTarget`** is one `uint32_t`: 24-bit value + flag bits
  (`INVERTED` bit 31, `PAULI_X` 30, `PAULI_Z` 29, `RECORD` 28 for `rec[-k]`, `COMBINER` 27
  for `*` in `X1*Z2`, `SWEEP` 26). So the qubit limit is 2²⁴ ≈ 16.7M.
- **Automatic fusion**: `H 1` followed by `H 2` becomes `H 1 2` (`try_fuse_last_two_ops`).
  One instruction then covers many targets, which helps the simulator's inner loops.
- **`CircuitStats`** (`num_qubits`, `num_measurements`, `num_detectors`,
  `num_observables`, `max_lookback`, …) is computed once and used to size every
  buffer before simulation. REPEAT blocks are counted with saturating multiplication,
  not by unrolling.
- `for_each_operation` walks REPEAT blocks by recursion; `for_each_operation_reverse`
  does the same backwards (used by the error analyzer).
- Parser: hand-written, character by character, strict errors (e.g. tags must close on
  the same line; numbers must be finite).

### 1.2 Frame simulator (`src/stim/simulators/frame_simulator.{h,inl}`)

State per batch of shots:

```
x_table[q][k]   X flip on qubit q in shot k        (simd_bit_table: rows = qubits, bits = shots)
z_table[q][k]   Z flip on qubit q in shot k
m_record        measurement flips (rows = measurements, bits = shots), only max_lookback rows kept when streaming
det_record      detection events (rows = detectors)
obs_record      observable flips (rows = observables)
rng             one std::mt19937_64
```

- **Gates are row operations.** Every Clifford is a few XOR/swap operations on whole rows,
  applied word by word with `for_each_word`. Examples, verbatim from the code:
  `H`: swap(x, z) · `S`: z ^= x · `CX(c,t)`: z_c ^= z_t, x_t ^= x_c ·
  `CZ`: z_1 ^= x_2, z_2 ^= x_1 · `SQRT_XX`: d = z1^z2, x1 ^= d, x2 ^= d.
  Pauli gates `X`, `Y`, `Z` do nothing (they are absorbed into the reference sample).
- **Measurement** `M q`: record row ^= x_table[q] (a Z measurement flips if there is an X
  flip). `MX` uses z_table, `MY` uses x^z.
- **Frame randomization** (`guarantee_anticommutation_via_frame_randomization`, on by
  default): at start and after every Z-basis measurement/reset, `z_table[q]` is filled
  with random bits; after X-basis ones, `x_table[q]`. A Z flip on a Z eigenstate changes
  nothing, but if a later gate turns it into an X flip, it produces the 50/50 outcome a
  random measurement must have. **Without this step, non-deterministic measurements come
  out wrong.**
- **Resets** clear the relevant row (and randomize the other).
- **Classical feedback** (`CX rec[-1] 5`): XOR the stored measurement row into `x_table[5]`.
  Only Paulis controlled by single records or sweep bits are possible.
- **MPP / MXX / MYY / MZZ** are decomposed into basis changes + CX chains + single-qubit
  measurements, then undone.
- **Noise**:
  - `X_ERROR`, `Y_ERROR`, `Z_ERROR`, `DEPOLARIZE1/2`: `RareErrorIterator::for_samples(p, targets × shots)`
    draws the gap to the next hit from a geometric distribution and flips single bits at
    each hit. The cost is proportional to the number of errors, not the number of shots.
    For depolarizing noise it then picks the Pauli with `rng() % 3` (or `% 15` for two qubits).
  - `CORRELATED_ERROR`/`ELSE_CORRELATED_ERROR`: fills a whole shot mask with
    `biased_randomize_bits(p)` and applies it to the listed Paulis. "Else" chains block
    shots that already had an earlier error in the chain.
  - `PAULI_CHANNEL_1/2` are implemented as else-correlated chains.
  - Noisy measurements `M(p)`: the record row is pre-filled with `biased_randomize_bits(p)`.
  - `HERALDED_ERASE`, `HERALDED_PAULI_CHANNEL_1`: record a herald bit per hit.
- **`biased_randomize_bits(p)`** (`util_bot/probability_util.cc`): p=0.5 copies raw RNG
  words; p<0.02 uses geometric skipping; otherwise an 8-coin-flip trick selects a bit of
  p's binary expansion per position (8 RNG words per 64 bits), then fixes the truncation
  with a small geometric pass; p>0.5 inverts p.
- **Seeds**: `std::mt19937_64`; the seed is XORed with
  `INTENTIONAL_VERSION_SEED_INCOMPATIBILITY` "to ensure people don't rely on seeds across
  versions". The docs say results repeat only with the same machine and the same version.

### 1.3 Batching, memory and streaming (`frame_simulator_util.inl`)

- Batch size: grow by W (the SIMD width) up to 1024 shots, then shrink while
  `2·qubits + 2·max_lookback + observables + detectors` bits × batch would be too large. If
  even W shots do not fit, switch to **streaming** (write results to disk every 256 rows).
- **Detection events need no reference sample.** Detectors are parities that are
  deterministic without noise, so their value is just the XOR of frame flips. Only
  *measurement* sampling needs a reference sample.
- **Measurement record trimming** (`io/measure_record_batch.inl`): only the last
  `max_lookback` rows are kept. Older rows are shifted down with `memcpy`. Memory doesn't
  grow with circuit length.
- Output: tables are measurement/detector-major (one row per detector, shots in bits).
  Decoders want shot-major data, so results are **transposed** with a SIMD block transpose
  (`simd_bit_table::transpose_into`, square blocks via `bitword::inplace_transpose_square`).
- **Single thread, single RNG.** All parallelism is outside Stim (sinter processes).

### 1.4 Bit memory (`src/stim/mem/`)

- `bitword<W>` with W=64/128/256: SSE2 and AVX2 versions, plus a portable 64-bit
  version. W is fixed **at compile time** (`simd_word.h`):
  `#if __AVX2__ → 256 #elif __SSE2__ → 128 #else 64`. No NEON. ARM therefore uses 64.
- `simd_bits` and `simd_bit_table` are aligned, padded to W, and laid out so that whole
  rows can be processed with SIMD.

### 1.5 Tableau simulator and reference sample

- Stores the **inverse** state tableau (`inv_state`), so gates are prepended cheaply.
  Measurement uses a transposed view (`TableauTransposedRaii`).
- `collapse_qubit_z`: find a stabilizer generator that anticommutes with Z_q
  (pivot); eliminate the others with CX at "the beginning of time"; swap via H; pick a
  result (random, or forced by `sign_bias`).
- **Reference sample** = noiseless run with `sign_bias = +1` (every random measurement
  collapses to 0). Deterministic, so the reference is always the same.
- `ReferenceSampleTree` compresses the reference over REPEAT loops with tortoise-and-hare
  period finding.

### 1.6 Detector error model: `ErrorAnalyzer` (`simulators/error_analyzer.cc`, 1.8k lines)

- Walks the circuit **backwards**. For each qubit it keeps two sorted sparse sets
  (`SparseXorVec<DemTarget>`): which detectors/observables an X error or a Z error at
  this point would flip. Gates transform these sets the same way frames are transformed.
  A `DETECTOR` adds its id to the sets of the measurements it references. A measurement
  moves its set onto the qubit's sensitivity. A reset clears it.
- **Determinism check**: when a reset/initialization meets a non-empty anticommuting
  sensitivity, the detector or observable is non-deterministic. The error message is long
  and lists qubit coordinates, the backward sensitivity and a ready-to-run diagram
  command. (Optional: `allow_gauge_detectors` turns these into 50% errors.)
- **Noise → DEM errors**:
  - `X_ERROR(p)` on q → `error(p)` with the symptoms in `zs[q]`.
  - `DEPOLARIZE1(p)` → three independent components X, Z, Y with
    **q = ½ − ½·√(1 − 4p/3)** each (`util_bot/error_decomp.cc`). `DEPOLARIZE2` uses
    ½ − ½·(1 − 16p/15)^(1/8) for all 15 components. p > 3/4 (resp. 15/16) is rejected.
  - `PAULI_CHANNEL_1` is converted to independent X/Y/Z when exactly solvable
    (closed form, else Newton–Raphson). Otherwise the `approximate_disjoint_errors` option
    is required.
- **Merging**: errors with the identical symptom set are merged with
  **p ← p(1−q) + (1−p)q** (probability that an odd number of them fire). This is
  why a correct DEM must use exactly these formulas to match Stim.
- **Loop folding**: for REPEAT blocks, a "hare" analyzer runs ahead (errors off) with
  tortoise-and-hare until the tracker state is a shifted copy (`is_shifted_copy`). Then the
  periodic part is emitted once as a DEM `repeat` block with `shift_detectors`.
  A 10⁶-round circuit gets a DEM of constant size.
- **Decomposition** (`decompose_errors`): composite errors (e.g. Y = X·Z) are split into
  graphlike pieces with ≤2 detectors each, separated by `^`, so matching decoders can use
  them. It tries single detectors, then one or two irreducible pairs, then a global pass
  using known edges, then "remnant edges". The header calls this heuristic and one
  of the most complex parts of Stim. There is a hard limit of 15 symptoms per
  composite error.

### 1.7 Code generators (`src/stim/gen/`)

- Repetition, surface (rotated/unrotated, memory X/Z) and color codes.
- Noise knobs are placed at fixed points (`circuit_gen_params.cc`):
  `after_clifford_depolarization` → DEPOLARIZE1/2 after each 1q/2q Clifford;
  `before_round_data_depolarization` → DEPOLARIZE1 on data at round start;
  `before_measure_flip_probability` → anti-basis X/Z_ERROR before measurement;
  `after_reset_flip_probability` → anti-basis error after reset.
- Structure: `head + body * (rounds − 1) + tail`. Detectors are written with `rec[-k]`
  lookbacks, and the body is a REPEAT block.

### 1.8 sinter (`glue/sample/src/sinter/`)

- **Decoder contract** (`_decoding_decoder_class.py`):
  `Decoder.compile_decoder_for_dem(dem) → CompiledDecoder`, then
  `decode_shots_bit_packed(uint8[shots, ceil(dets/8)]) → uint8[shots, ceil(obs/8)]`
  (little-endian bit packing). A file-based fallback exists (`decode_via_files`).
  An extra output byte signals "discard this shot".
- **Sampler** (`_stim_then_decode_sampler.py`): Stim detector sampler → optional
  postselection mask → decoder → count errors/discards → `AnonTaskStats`.
- **collect()**: `num_workers` processes, `max_shots`, `max_errors`, batch ramp
  (`start_batch_size`, `max_batch_size`, `max_batch_seconds`), resume files, CSV,
  custom error keys, CPU affinity. Decoders must be picklable (they cross processes).
- Statistics: `fit_binomial`, `fit_line_slope`, `shot_error_rate_to_piece_error_rate`;
  plots: `plot_error_rate`, `plot_discard_rate`.

### 1.9 How Stim tests itself

- `TEST_EACH_WORD_SIZE_W`: **every simulator test runs at W = 64, 128 and 256.**
- The frame simulator is checked against the tableau simulator
  (`bulk_operations_consistent_with_tableau_data`, `consistency`).
- Gate tableaux are checked against unitaries from the small `VectorSimulator`
  (`gates.test.cc`, `stabilizers_vs_amplitudes.test.cc`).
- Statistical tests for each noise channel (`heralded_erase_statistics`, `noisy_measurement_*`).
- Perf files next to code (`*.perf.cc`).

### 1.10 Limits (verified)

Clifford gates only; Pauli noise only (no amplitude damping, T1/T2, coherent errors; leakage
only as a tag placeholder "for an advanced simulator" in `doc/gates.md`); feedback only as
single-record Pauli control; one thread; no NEON; no built-in decoder; generators only for
repetition, surface and color codes; no hardware compilation or execution.

---

## 2. Qiskit and Aer: how they work

Size: ≈165k lines Python, ≈200k lines Rust (`crates/`), ≈186k lines Python tests.

### 2.1 Circuit data model (`crates/circuit/src/`)

- **`CircuitData`**: `Vec<PackedInstruction>` + interners for qubit and clbit lists +
  registries of bits, registers, control-flow blocks, variables, a parameter table and
  global phase.
- **`PackedInstruction`**: `op: PackedOperation` (a **tagged pointer**: the low bits say
  whether it's a standard gate, standard instruction, Python object, unitary, Pauli-based
  op, control flow, custom op or store), `qubits`/`clbits` as **interned** indices (each
  distinct qubit list is stored once), `params: Option<Box<…>>`, `label: Option<Box<String>>`.
  Most standard gates need no heap allocation.
- `DAGCircuit` (9.5k lines Rust) for compiler passes.
- Control flow (`if_else`, `while`, `for`, `switch`, `box`) with classical expressions and
  typed variables, plus annotations, delays and stretches.

### 2.2 Compiler

- **`Target`** (`crates/transpiler/src/target/mod.rs`): per-gate, per-qubit-tuple
  properties (error, duration), qubit properties, timing constraints
  (`granularity`, `pulse_alignment`, …), angle bounds. Kept in insertion order for
  cache-friendly graph building.
- Passes in Rust: SABRE layout/routing, VF2 layout, basis translator, unitary synthesis,
  commutation analysis/cancellation, 1q/2q optimization, scheduling.
- **Fault-tolerance passes (new)**: `litinski_transformation.rs` (Clifford+T → Pauli
  product rotations and measurements, absorbing Clifford rotations),
  `convert_to_pauli_rotations.rs`, `optimize_clifford_t.rs`, `synthesize_rz_rotations.rs`,
  `substitute_pi4_rotations.rs`.

### 2.3 MIR: middle-end IR for fault-tolerant programs (`crates/mir*`, 2026)

- `Mir` = `LineGraph<MirInstruction>` + `ResourceTable` (qids in virtual or physical space)
  + `SymbolTable` (classical symbols), with a `verify()` step (e.g. rejects aliased qids).
- Operations for **Pauli-based computation** (`ops/pbc.rs`): `PauliRotation` with angles
  stored in units of rad/π so that Clifford and T angles stay exact.
- **`mir-targets/src/bb`**: targets for the bivariate-bicycle **gross** and **two-gross**
  codes. A `GrossModule` has 12 logical qubits (11 data + pivot; 2 directly measurable).
  Logical Pauli measurements are generated from code automorphisms (6×6 GF(2) matrices)
  and measurement tables.
- Passes: DAG → MIR lowering, modularize PBC into code modules, trivial layout.
- The code comments call parts "quick and dirty" (e.g. `PauliString(Vec<Pauli>)`, with
  an issue to optimize later). It's early.
- **It compiles logical programs. It doesn't simulate noise, build detectors or decode.**

### 2.4 quantum_info, primitives, C API

- Rust `Clifford` (tableau as `PauliList` of `FixedBitSet`), `SparsePauliOp`,
  `SparseObservable`, **`PauliLindbladMap`** (sparse Pauli–Lindblad noise generators: the
  noise model used for error mitigation and noise learning).
- **Primitives V2**: `Sampler.run(pubs, shots)` and `Estimator.run(pubs)`; a PUB is
  circuit + parameter sets (+ observables / shots). Sampler results come as **`BitArray`**:
  one contiguous packed array shaped `[pub shape…, shots, bytes]`.
- **C API** (`crates/cext`, ≈24k lines) with generated headers.

### 2.5 Aer execution (`qiskit-aer/src/simulators/circuit_executor.hpp`)

- If the circuit has quantum errors and the method is statevector/stabilizer/MPS, Aer goes
  to `run_circuit_shots(..., sample_noise=true)`: **each shot samples its own noise
  realization and runs the whole state simulation**, with shots split over OpenMP threads
  (and MPI ranks).
- Only noise-free circuits with terminal measurements use measure sampling
  (`run_circuit_with_sampling`). Gate fusion is applied to the noise-free path.
- Density matrix / superop use superoperator noise; Kraus noise is a separate path.
- Methods: statevector, density_matrix, stabilizer (one `Clifford` tableau per shot),
  extended_stabilizer, matrix_product_state, unitary, superop, tensor_network; AVX2
  kernels; GPU (Thrust/cuQuantum).
- **README: "Reduced Maintenance Mode"**, critical fixes only.

### 2.6 Limits for QEC (verified)

No detectors, no DEM, no decoders, no QEC code library in Qiskit. Aer simulates noisy
Clifford circuits shot by shot (no batched frame sampling). MIR is a compiler only.

---

## 3. What people in quantum computing need (independent of Rusq)

### 3.1 Users

| User | Typical question | What they run |
|---|---|---|
| QEC code designer | "What is the threshold / logical error rate of my code?" | Code construction, noisy circuits, DEM, decoder, Monte Carlo with error bars. |
| Decoder researcher | "Is my decoder more accurate or faster?" | Fixed DEMs and detection-event datasets, decoder plug-ins, timing. |
| Experimental / hardware team | "What does our device data say? What will a bigger device do?" | Calibration-based noise, native-gate circuits, measurements → detection events, leakage, drift. |
| FT architect / compiler engineer | "What does algorithm X cost fault-tolerantly?" | Logical circuits, PBC / lattice surgery compilation, resource estimates. |
| Algorithm / application developer | "Does my algorithm work, and where?" | General circuits, noisy simulation, transpiling, hardware runs. |
| Student / educator | "Show me how it works." | Small circuits, diagrams, examples. |

### 3.2 Services

| # | Service | Must-haves |
|---|---|---|
| S1 | Circuit IR and formats | Compact, stable text + binary; REPEAT; detectors/observables; classical control; QASM and `.stim` interop. |
| S2 | Code construction | Repetition, surface, color, **qLDPC** (bivariate bicycle, hypergraph product, lifted product); schedules; verification. |
| S3 | Noise models | Standard presets; per-gate/per-qubit rules; from calibration; non-Pauli (T1/T2, amplitude damping); **leakage**; correlated and measurement errors. |
| S4 | Simulation engines | Batched frame sampler; tableau; statevector/density matrix (small, exact); approximations in between. |
| S5 | Detector error model | Circuit → DEM with exact probability rules, loop folding, hyperedges, optional graphlike decomposition; DEM sampling. |
| S6 | Decoders | One interface; matching; Union-Find; BP+OSD/LSD/Relay-BP for qLDPC; batch + streaming; timing. |
| S7 | Monte Carlo at scale | Parallel tasks, stop at target errors, resume, results with provenance, binomial intervals, fits. |
| S8 | Analysis | Determinism check, explain error, code distance (graphlike, hypergraph, SAT). |
| S9 | Compilation to hardware | Target model, native gates, layout/routing, scheduling. |
| S10 | Hardware and data import | Providers; measurements → detection events; decode real data. |
| S11 | Visualization | Circuit/timeline/detector-slice diagrams, plots. |
| S12 | Interfaces | Library, CLI, Python, C; later a machine/agent interface. |
| S13 | Reproducibility | Seeds, versioned formats, provenance of every number. |

### 3.3 How to build these well (principles drawn from both codebases)

1. **Prove correctness against independent references** (exact math, a second engine,
   an established tool), and test every code path at every SIMD width (Stim's
   `TEST_EACH_WORD_SIZE_W`).
2. **Pre-size from stats, compile once, run many** (Stim `CircuitStats`,
   `compile_sampler`; sinter `compile_decoder_for_dem`).
3. **Few large allocations** (Stim monotonic buffers; Qiskit interned qargs and tagged
   pointers).
4. **Row-wise bit operations on packed data**; cost proportional to errors, not shots
   (geometric skipping).
5. **Memory bounded by structure**, not by length (lookback trimming, REPEAT folding,
   streaming).
6. **Strict input checks with diagnostic errors** (Stim's non-deterministic detector
   report is the gold standard).
7. **Stable, documented formats** for circuits, DEMs and results.
8. **Benchmarks next to code.**

---

## 4. Service by service: Qiskit vs Stim vs Rusq, and how Rusq will build it

Rusq today: ≈5.6k lines (core 1.6k, sim 1.4k, providers 0.8k, transpile 0.6k,
qasm 0.4k, algorithms 0.4k) + ≈0.6k lines of integration tests.
Legend: ✅ done · 🟡 partial · ❌ missing.

### S1 Circuit IR and formats

| | |
|---|---|
| Why | Everything reads and writes circuits; agents will generate them. |
| Qiskit | `CircuitData`: tagged-pointer ops, interned qargs, boxed params; full control flow; QASM 2/3, QPY. General and heavy. |
| Stim | Flat instructions + REPEAT blocks; `u32` targets with flag bits; monotonic buffers; auto-fusion; `.stim` text; detectors/observables/coords in the circuit. |
| Rusq today | 🟡 `Gate` enum with nested `If`, registers, parameters, `validate()`, QASM 3 export. No REPEAT, detectors, observables, coordinates, Pauli-product measurements, or parser. |
| Missing | REPEAT; detectors/observables; `rec[-k]`; MPP/MXX/MZZ; TICK; coordinates; text parser. |
| **Rusq plan** | `rusq_stab::Circuit`: `ops: Vec<Op>` where `Op { gate: u8, args: Range<u32>, targets: Range<u32> }` into shared `Vec<u32>` targets (same flag-bit encoding as Stim) and `Vec<f64>` args; REPEAT bodies in `blocks: Vec<Circuit>`; fusion on append; `Stats` computed once. **Parse and print `.stim` exactly**, round-trip tested against Stim on a corpus. Keep the current `QuantumCircuit` for general circuits. |

### S2 Code construction

| | |
|---|---|
| Why | The main input to QEC studies, and a one-line request for an agent. |
| Qiskit | None for circuits. MIR has gross/two-gross **targets** for compilation. |
| Stim | `gen`: repetition, surface, color, with fixed noise knobs; `head + body*(r−1) + tail`. stimflow: chunks + flow verification. |
| Rusq today | ❌ |
| Missing | Generators; **qLDPC families**; schedule choice; automatic verification. |
| **Rusq plan** | Codes defined by parity-check matrices (H_X, H_Z). One generic CSS memory-experiment generator (ancilla per check, CX schedule, detectors from consecutive rounds, observable from a logical operator) + code-specific schedules. First repetition and rotated surface (**DEM must equal `stim.Circuit.generated`'s DEM**), then color, bivariate bicycle (gross code [[144,12,12]]), hypergraph product. Every generated circuit passes the determinism check; small distances are verified by search. |

### S3 Noise models

| | |
|---|---|
| Why | Results are only as good as the noise model. |
| Qiskit/Aer | Kraus, T1/T2, amplitude/phase damping, readout, `from_backend`; `PauliLindbladMap` for mitigation. Simulated by slow per-shot engines. |
| Stim | Pauli channels, correlated/else chains, noisy measurements, heralded erasure. Fast, Pauli only. |
| Rusq today | 🟡 1q depolarizing, bit/phase flip, amplitude/phase damping (statevector trajectories + exact density matrix). No 2q channels, readout error or noise-model object. |
| Missing | DEPOLARIZE2, PAULI_CHANNEL_1/2, correlated errors, `M(p)`; a noise-model object; presets (Stim's four knobs, SI1000-style); **leakage**; calibration-based models. |
| **Rusq plan** | `NoiseModel` that rewrites a clean circuit into a noisy one (Stim's knob placement as the first preset, so outputs are comparable). Non-Pauli noise: (a) Pauli-twirled approximation for the frame engine; (b) exact trajectories on the statevector engine for small sizes, which also validates (a). **Leakage**: an extra per-qubit leak row next to x/z rows. Leaked qubits randomize their measurement and depolarize partners in 2q gates. Not in Stim or Aer. |

### S4 Simulation engines

| | |
|---|---|
| Why | The core of the product. |
| Qiskit/Aer | Many methods; noisy circuits run **shot by shot** with per-shot noise sampling (`run_circuit_shots`); OpenMP over shots; AVX2/GPU. Reduced maintenance. |
| Stim | Batched frame simulator (rows × shot bits, W = 64/128/256 by compile flags), frame randomization, geometric noise skipping, lookback trimming, streaming; tableau with inverse state; reference via `sign_bias`; one thread. |
| Rusq today | 🟡 Statevector (trajectories, Rayon, terminal-measurement fast path), exact density matrix with classical branching. No stabilizer engine. |
| Missing | Frame and tableau simulators; in-process threads; NEON/AVX2; streaming; leakage rows. |
| **Rusq plan** | `rusq_stab`: (1) **Frame simulator**: x/z rows of `u64` words (shots in bits), same gate rules as §1.2, frame randomization, geometric skipping, lookback trimming. Detection events first, since they need no reference. (2) **Tableau** with inverse state + `sign_bias` reference for measurement sampling. (3) **Threads**: split shots into batches across cores, one RNG per batch derived from (seed, batch index), so results don't depend on thread count. (4) **SIMD**: plain `u64` loops first, then runtime-detected NEON/AVX2 kernels for the hot row operations, chosen by profiling. Every test at every word width, like Stim. |

### S5 Detector error model

| | |
|---|---|
| Why | Decoders consume DEMs; analysis runs on them. |
| Qiskit | None. |
| Stim | Backward sensitivity sets; exact conversion formulas; symptom-set merging with odd-parity rule; determinism diagnostics; tortoise-hare loop folding; heuristic graphlike decomposition (≤15 symptoms). |
| Rusq today | ❌ |
| Missing | All of it. |
| **Rusq plan** | Same backward analysis, **same formulas** (§1.6), hyperedges kept by default; decomposition only on request. Order: unrolled analysis → `.dem` read/write → equality with Stim's DEM (sorted, probabilities within 1e-12) on the corpus → loop folding → decomposition. Determinism errors as structured data (qubit, coords, detectors), not only text. |

### S6 Decoders

| | |
|---|---|
| Why | No decoding, no logical error rate. |
| Qiskit | None. |
| Stim | None; sinter's contract: compile for a DEM once, then decode bit-packed shot-major batches; optional discard byte. |
| Rusq today | ✅ `rusq_decode`: `Decoder` trait; `Matching`, a Rust port of PyMatching 2 (sparse blossom), bit-identical to PyMatching 2.4, including correlated (two-pass) matching and decoding to edges; `BpOsd` (port of `ldpc`) and `RelayBp` (port of IBM `relay-bp`) for qLDPC; batch and threaded decoding of `DetectorSamples`. |
| Missing | More than 64 observables; decoding to matched pairs; Union-Find. |
| **Rusq plan** | Next decoders reuse the same test style (PyMatching or another reference shot for shot, plus an exact oracle on small graphs): correlated matching (PyMatching's implied weights) → BP+OSD and Relay-BP for qLDPC, checked against `ldpc` / `relay-bp` *(not from the repo)* → Union-Find. Plan changed on 2026-12-16: no PyO3 wrapper of PyMatching; the native port is the reference implementation. |

### S7 Monte Carlo at scale

| | |
|---|---|
| Why | Thresholds and logical-error curves are the main output of QEC research. |
| Qiskit | None. |
| Stim | sinter: processes, `max_shots`/`max_errors`, batch ramp, resume, CSV, fits, plots; data crosses process and numpy boundaries. |
| Rusq today | ❌ |
| Missing | All of it. |
| **Rusq plan** | `rusq_qec::collect`: tasks (circuit × noise × decoder) on a thread pool; each worker simulates a batch then decodes it in the same memory (no files, no pickling); stop rules and batch ramp like sinter; JSON-lines/CSV output with provenance (circuit hash, noise, decoder, version, seed); binomial intervals. Plotting stays external. |

### S8 Analysis

| | |
|---|---|
| Why | Find circuit bugs; know a code's distance. |
| Qiskit | General Clifford/Pauli algebra only. |
| Stim | Determinism diagnostics, `explain_errors`, shortest graphlike logical error, hypergraph search, SAT/WCNF export, missing detectors, flows. |
| Rusq today | 🟡 `validate()` only. |
| **Rusq plan** | Determinism check (comes free with S5) → explain error → graphlike distance → hypergraph distance (needed for qLDPC) → SAT export later. |

### S9 Compilation to hardware

| | |
|---|---|
| Why | Real devices have native gates and limited connectivity. |
| Qiskit | Best in class (Target, SABRE, synthesis, scheduling) and now FT passes (Litinski, PBC, MIR for gross code). |
| Stim | None. |
| Rusq today | 🟡 coupling map, trivial layout, basic SWAP routing, optimization pass. |
| **Rusq plan** | Freeze the general transpiler. Later, only QEC-specific mapping: express a code's syndrome circuit in a device's native 2q gate (CX/CZ/ISWAP-like) with noise attached per gate. Use Qiskit for general compilation. |

### S10 Hardware and data import

| | |
|---|---|
| Why | Decode and analyze real experiments. |
| Qiskit | Providers, primitives V2 with packed `BitArray` results. |
| Stim | `m2d`: measurements → detection events using the circuit and reference sample. |
| Rusq today | 🟡 IBM provider (unverified live), local provider. |
| **Rusq plan** | Keep providers frozen. Add `m2d` once the tableau/reference exists (same machinery). |

### S11 Visualization

| | |
|---|---|
| Qiskit | Text, matplotlib, LaTeX. |
| Stim | ASCII, SVG, 3D, timeline, detector slices, match graph, Crumble. |
| Rusq today | 🟡 ASCII drawer. |
| **Rusq plan** | Low priority. Export `.stim` (which is enough to use Stim/Crumble viewers). |

### S12 Interfaces

| | |
|---|---|
| Qiskit | Python, C API, Rust crates. |
| Stim | Python, CLI, C++, JS/WASM. |
| Rusq today | 🟡 Rust library; `rusq` CLI with Stim/PyMatching commands, formats and JSON reports (2026-12-17). |
| **Rusq plan** | CLI over `.stim`/`.dem` files with JSON output first (also the base for the later agent layer), then Python bindings via PyO3. |

### S13 Reproducibility

| | |
|---|---|
| Qiskit | Seeds in Aer, QPY versioning. |
| Stim | Seeds stable only on the same machine with the same version (deliberate seed XOR per version). |
| Rusq today | 🟡 no seed in the simulator API. |
| **Rusq plan** | Results identical for the same seed and version **on any machine and any thread count** (per-batch RNG streams, no dependence on SIMD width). Provenance in every result line. This is a stronger promise than Stim makes. |

### 4.1 Summary table

| Service | Qiskit | Stim | Rusq today | Rusq target |
|---|---|---|---|---|
| S1 IR / formats | ✅ general, heavy | ✅ QEC, compact | 🟡 | `.stim`-exact QEC IR |
| S2 Codes | ❌ (MIR targets only) | 🟡 rep/surface/color | ❌ | + qLDPC, verified |
| S3 Noise | ✅ rich, slow engines | 🟡 Pauli only | 🟡 | Pauli + twirled + **leakage** |
| S4 Engines | ✅ shot by shot, reduced maint. | ✅ batched frame, 1 thread, no NEON | 🟡 SV/DM | batched frame + tableau, threads, NEON/AVX2 |
| S5 DEM | ❌ | ✅ | ❌ | equal to Stim; hyperedges first-class |
| S6 Decoders | ❌ | ❌ (sinter contract) | ❌ | trait + PyMatching ref + native matching + BP+OSD |
| S7 Monte Carlo | ❌ | ✅ processes | ❌ | threads, sim+decode in memory, provenance |
| S8 Analysis | 🟡 general | ✅ | 🟡 | determinism → explain → distance |
| S9 Compilation | ✅ best + FT passes | ❌ | 🟡 | frozen; QEC mapping later |
| S10 Hardware / data | ✅ | 🟡 m2d | 🟡 | m2d after tableau |
| S11 Visualization | ✅ | ✅ | 🟡 | `.stim` export |
| S12 Interfaces | ✅ Py/C | ✅ Py/CLI/JS | 🟡 CLI+JSON, Python | agent layer |
| S13 Reproducibility | 🟡 | 🟡 machine/version bound | 🟡 | seed-stable across machines and threads |

---

## 5. Correctness traps learned from the sources

These must be in Rusq's tests from day one:

1. **Frame randomization.** Without random Z frames at init/after Z-measure (and X after
   X-measure), non-deterministic measurements sample wrong.
2. **Reference sample policy.** Random measurements collapse to 0 (`sign_bias = +1`);
   measurement results = reference XOR frame.
3. **Detection events need no reference**, but only if detectors are truly deterministic,
   so the determinism check must run first.
4. **DEM probabilities**: DEPOLARIZE1 → q = ½ − ½√(1−4p/3) per component; DEPOLARIZE2 →
   ½ − ½(1−16p/15)^(1/8); merge equal symptom sets with p(1−q)+(1−p)q; reject p > 3/4
   (resp. 15/16). Anything else gives a DEM that differs from Stim's.
5. **Same target twice in MR/MRX**: resets can't be grouped (comment in `do_MRX`).
6. **Classical feedback is linear only**: `CX rec[-k] q` XORs whole rows. Rusq's richer
   feed-forward (nested `if`) must fall back to a per-shot path or be rejected in the
   frame engine.
7. **Word-width independence**: results for a fixed seed must not depend on W, or on
   batch size if Rusq promises cross-machine reproducibility.
8. **Lookback**: `rec[-k]` beyond `max_lookback` or before the start is an error.

## 6. Where Rusq can be faster or leaner (with evidence)

| Opportunity | Evidence | Expected effect | Status |
|---|---|---|---|
| NEON kernels on ARM | `simd_word.h`: no NEON, falls back to 64-bit words | Wider row ops on Apple Silicon / Graviton | to be measured |
| In-process threads | Stim has no threads; sinter uses processes + pickling | Near-linear scaling without process overhead | to be measured |
| Simulate + decode in one memory pass | sinter moves numpy arrays across process boundaries and transposes to shot-major | Less copying, lower memory | to be measured |
| Faster RNG | Stim uses `std::mt19937_64` for every hit | A smaller/faster generator (e.g. xoshiro256++) *(not from the repo)* | to be measured |
| Exact cross-machine seeds | Stim's seeds are machine- and version-bound | Reproducibility, not speed | design choice |

None of these is proven until measured. The benchmark harness comes before any
optimization claims.

## 7. Order of work (correctness → resources → speed)

Updated 2026-12-16. Every step lists what Stim and Qiskit don't do and whether Rusq can,
and its tests are the main deliverable. Where possible each step uses **two independent
references**: Stim (closest competitor) and Qiskit (independent implementation). Matching
only Stim proves "same as Stim"; matching both is evidence of being right.

1. **Done.** `.stim` circuit structure (`rusq_stab`).
   - Stim: gate table, 371 circuits and 4094 fuzz inputs all agree.
   - Qiskit: none (no such format in Qiskit).
   - Beyond Stim: lossless numbers, no hang on an unclosed tag, line numbers, `check()`.
2. **Done.** Frame simulator (detection-event sampling). Equal to Stim bit for bit
   without randomization; statistics match the exact DEM and Qiskit Aer.
   - Stim: detection-event statistics agree on the corpus.
   - Qiskit: every gate's action is checked against `Operator`/`Clifford`. Small noisy
     circuits are compared statistically with Aer's stabilizer method.
3. **Done.** Tableau simulator + reference sample (`rusq_stab::tableau`).
   - Stim: reference samples equal bit for bit on 426 circuits; measurement sampling
     agrees with `compile_sampler` (noiseless and noisy).
   - Qiskit: 6253 Pauli expectations equal to `StabilizerState` (and Stim); final
     measurement distributions match Qiskit's exact `probabilities_dict`.
4. **Done (loop folding added in step 7).** Detector error model (`rusq_stab::dem`).
   - Stim: bit-identical to `detector_error_model(flatten_loops=True)` on 609 circuits
     and every option, including decomposition; fails for the same reasons.
   - Qiskit: none (no DEM in Qiskit). Independent check instead: the DEM's predicted
     flip rates match frame sampling.
5. **Done (correlated matching added in step 7; >64 observables pending).** Decoder: `Decoder` trait
   + **Rusq's own Rust port of PyMatching 2 (sparse blossom)** (`rusq_decode`).
   - No Python and no PyO3. fusion-blossom measured 12-46x slower and was rejected
     (`docs/benchmarks/2026-12-16-mwpm-fusion-vs-pymatching.md`).
   - PyMatching: the same prediction and the same weight (exact double) on every shot:
     18,640 fixture shots (QEC circuits, DEMs, random graphs) and ~700k surface code shots
     up to d = 21. Logical error rates of the full Rusq pipeline equal Stim + PyMatching.
   - Independent check: exact minimum weight by enumerating every edge subset on 300
     small graphs (negative weights included).
   - Speed: 0.76-1.03x PyMatching's time on one thread; threads over shot batches scale
     ~3.8x on 4 performance cores.
   - Qiskit: none (no decoders in Qiskit).
6. Measurement and speed: memory/time vs Stim and PyMatching (and Aer as in the rep3
   test), then threads, then NEON/AVX2. **Measurements and threads: done.**
   **NEON/AVX2: done (2026-12-17).** The gate loops are written so the compiler
   vectorizes them (NEON on aarch64; SSE2, or AVX2 with `target-cpu`, on x86_64), and
   per-measurement allocations are gone. Sampling is 1.5–1.6x faster on one thread and
   bit-identical to before on every platform.
   - **Sample + decode:** 1.2–1.9x faster than Stim + PyMatching and 8–55x less
     memory on one thread; 4.6–6.2x faster on 8 threads.
   - **Streaming:** threaded sample + decode streams batch by batch.
   - **Aer:** its stabilizer method is about 3,000x slower. Its detector-event means
     agree with the exact value from the DEM.
   - **Qiskit:** Aer is the second oracle for sampling (`benchmarks/pipeline/aer.py`).
7. Loop folding; code generators incl. qLDPC; qLDPC decoders (IBM `relay-bp`, BP+OSD);
   correlated/hypergraph matching; leakage.
   - **Code generators: done.**
     - Stim's generators are ported: the same circuits as `stim.Circuit.generated`.
     - CSS codes from parity checks: bivariate bicycle (gross) codes, hypergraph
       products, and memory circuits for any CSS code.
   - **BP+OSD: done.**
     - Ported from `ldpc` 2.4. BP is bit-identical, including the LLRs.
     - OSD equals `ldpc` wherever the LLRs have no ties.
     - On BB72 it is 40x faster than `ldpc` on one thread, by linear candidate updates.
     - It fixes `ldpc`'s loss of observables when DEM errors merge: 23% fewer logical
       errors on color d=3.
   - **Relay-BP: done.** Port of IBM `relay-bp` 0.3.0, bit-identical (posteriors
     included) on 3003 matrix shots and 360 circuit shots.
   - **Loop folding: done.** `DemOptions::fold_loops` is Stim's `flatten_loops=False`.
     It is identical to Stim on 982 DEMs. At d=21 with 1000 rounds it is 170x faster than
     the flat model and uses 130x less memory. It also found a Stim decomposition bug
     that loses symptoms.
   - **Correlated matching: done.** Port of PyMatching 2.4 `enable_correlations` and
     `decode_to_edges_array`, bit-identical on 13,260 shots. On surface codes it gives
     28–57% fewer logical errors at about 2.6x the time, and it runs on threads.
   - **Leakage: done.** `I_ERROR[LEAK](p)` and `I_ERROR[SEEP](p)` (Stim-readable
     tags), one leak row per qubit in the frame simulator. Leaked qubits read at random,
     depolarize their 2q-gate partners, and are cleared by resets. Checked against an
     exact branching oracle (60 random circuits), with 17/17 sabotages caught. It costs
     1.0–2.7x the sampling time. Leakage-aware decoding is open.
   - **Step 7 is complete.**
   - Qiskit: gross / bivariate-bicycle code targets (MIR, `Target`).
8. CLI + JSON; Python bindings; later the agent layer.
   - **CLI + JSON: done (2026-12-17).** `rusq` reads and writes what Stim and PyMatching
     do, byte for byte: `gen`, `sample`, `detect`, `analyze_errors`, `convert`,
     `predict` and `count_mistakes`. It adds `estimate` and `stats` (JSON) and `--json`
     reports. Sampling to b8 is 2.5x Stim on one thread (5.6x on 8); to `01` it is 20x.
   - **Python bindings: done (2026-12-17).** `import rusq` uses Stim's and PyMatching's
     names and NumPy arrays. It gives the same text, models and predictions as Stim,
     PyMatching, `ldpc` and `relay-bp` (41 tests). Sampling is 3.4x Stim, and matching
     4x PyMatching on 8 cores.
   - Qiskit: Sampler V2 / `BitArray` result conventions.

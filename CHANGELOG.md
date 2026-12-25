# Changelog

All notable changes to this project are documented here.
The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and the project aims to follow [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Added
- `rusq_stab`: Stim-compatible `.stim` circuits, Pauli frame simulator, tableau
  simulator and reference samples, detector error models (bit-identical to Stim).
- `rusq_decode`: `Decoder` trait and `Matching`, a Rust port of PyMatching 2's sparse
  blossom with the same predictions and weights as PyMatching 2.4; batch and threaded
  decoding of sampled detection events.
- Streaming sample + decode (`sample_and_count_logical_errors`), batch-aligned and
  threaded detector sampling (`sample_detectors_range`, `sample_detectors_parallel`),
  and pipeline time/memory benchmarks against Stim, PyMatching and Aer.
- `rusq_stab::generate`: Stim's example circuits (repetition, surface, color codes),
  the same as `stim.Circuit.generated`; `Circuit::extend` and `Circuit::repeated`.
- `rusq_stab::css`: CSS codes from parity checks, bivariate bicycle (gross) and
  hypergraph-product codes, logical operators, memory circuits for any CSS code.
- `rusq_decode::BpOsd`: BP+OSD decoder (port of `ldpc` 2.4; BP bit-identical), for qLDPC
  codes and hyperedge DEMs.
- `rusq_decode::RelayBp`: Relay-BP decoder (port of IBM `relay-bp` 0.3; bit-identical).
- `rusq_stab` loop folding: `DemOptions::fold_loops` (Stim's `flatten_loops=False`),
  `DemInstruction::Repeat`, `Dem::flattened`.
- `rusq_decode::Matching`: correlated two-pass matching
  (`from_dem_with_correlations`, `decode_correlated`) and decoding to edges
  (`decode_to_edges`), bit-identical to PyMatching 2.4.
- `rusq_stab` leakage: `I_ERROR[LEAK](p)` / `I_ERROR[SEEP](p)` in the frame simulator
  (leaked qubits read at random, depolarize 2q-gate partners, reset clears them);
  `FrameSim::leaked`, `leaked_count`; `examples/leakage_memory.rs`.
- `QuantumCircuit::validate()` and `Gate::qubits()`; `RusqError::DuplicateQubit`.
  Simulators, QASM export, the router and the IBM provider reject invalid circuits
  with a clear message.
- Statevector fast path: circuits with only terminal measurements (no noise, reset
  or `if`) are simulated once and sampled — ~500× faster at 12 qubits.
- Physics test suite cross-checking the statevector simulator against the exact
  density-matrix simulator; routing and algorithm test suites.
- `QuantumCircuit::measure_all()` — measures every qubit into a new `meas` register.
- OpenQASM backend test suite.
- `quickstart` example (`cargo run --example quickstart`).
- Dual MIT / Apache-2.0 license, README, CONTRIBUTING guide, roadmap, CI workflow.

- `rusq` command line (`rusq_cli`): `gen`, `sample`, `detect`, `analyze_errors`,
  `convert` (Stim's names and flags), `predict`, `count_mistakes` (PyMatching's), plus
  `estimate` and `stats` with JSON output and `--json` reports/errors; matching,
  correlated matching, BP+OSD and Relay-BP decoders; threaded, results independent of
  the thread count.
- `rusq_stab::formats`: Stim's result formats (01, b8, r8, hits, dets, ptb64), byte for
  byte; `Dem::from_dem_str` parses `.dem` text.

- `rusq_py`: Python bindings (`import rusq`): `Circuit` (`generated`,
  `detector_error_model`, `compile_detector_sampler`, `compile_sampler`),
  `DetectorErrorModel`, `Matching` (with correlations), `BpOsdDecoder`, `RelayBpDecoder`
  (`decode`, `decode_batch`), `estimate`; NumPy arrays, Stim's and PyMatching's names,
  work released from the GIL and spread over all cores.

- Analysis of circuits and models, with Stim's names and results:
  `shortest_graphlike_error`, `undetectable_logical_error` (Stim's
  `search_for_undetectable_logical_errors`), the distance as a maxSAT problem, and
  `explain_errors`: where in a circuit each error comes from. In Rust, Python and as
  `rusq explain_errors` and `rusq distance`.
- Experiment runner: `rusq collect`, `rusq.collect` in Python and
  `rusq_decode::collect`. Many circuits and decoders, stops at a number of shots or
  errors, saves to a CSV file in sinter's format and resumes from it. The counts do not
  depend on the number of threads or on interruptions.
- `rusq_decode::DecoderSpec`: any decoder by name with options
  (`"bposd max_iter=30 osd_method=osd_cs osd_order=5"`).
- `PauliString` and `Tableau` in Rust and Python, with Stim's names: products, moving a
  Pauli through a circuit (`after`, `before`), tableaus from circuits, gates, outputs or
  stabilizers, inverses, circuits from tableaus, uniformly random Clifford operations.
- Diagrams of `.stim` circuits: `Circuit.diagram()` in Python, `rusq_stab::diagram`,
  `rusq diagram`. The text is the same as Stim's `timeline-text`; also as an SVG image.
- [User guide](docs/guide.md): from a circuit to a logical error rate. The tests run its
  examples.
- Gates: `id`, `sx`, `sxdg`, `p`, `u`, `cy`, `ch`, `csx`, `crx`, `cry`, `crz`, `cu`, `rxx`,
  `ryy`, `rzz`, `ecr`, `ccz`, `cswap`, `mcx`, and any gate with any number of controls
  (`QuantumCircuit::controlled`). Both simulators, the drawer, the router and OpenQASM know
  all of them; the matrices are Qiskit's.
- `QuantumCircuit::inverse`, `power`, `depth`, `count_ops`; `Gate::inverse`, `unitary`,
  `name`, `angles`, `map`.
- Sums and multiples of parameters as angles: `theta * 2.0 + phi`.
- `rusq_qasm::parse` reads OpenQASM 2 and 3: gate definitions, `ctrl` / `negctrl` / `inv` /
  `pow`, inputs, `if` / `else`, the gates of `qelib1.inc` and `stdgates.inc`. Errors name
  the line. Programs from outside are safe to read: no files are opened, and small programs
  that would expand to huge circuits are refused.
- `rusq_transpile::for_device` and the pass `NativeGates`: any circuit in the gates of a
  device (RZ, SX, X and CZ or CX), on its connections. Angles can stay symbolic. The result
  is a `Routed`: the circuit, and where each qubit starts and ends.
- `Device` and `ErrorRates`: if the error rates are known, circuits go to the qubits where
  they most likely succeed, and never through broken connections or qubits.
  `ErrorRates::success` estimates how often a circuit runs without an error.
- `SabreRouter` chooses where the qubits start and inserts SWAPs (SABRE, with 20 trials). It
  prefers SWAPs right after a gate on the same two qubits, which cost one CX, not three.
- Gates that follow each other on two qubits become at most three CX.
- `IbmQuantumProvider` reads the configuration and the calibration of the device and
  translates circuits for it; `devices`, `device`, `with_layout`, `with_urls`; the example
  `ibm` runs three circuits. Errors contain what IBM says.
  Noise channels and free parameters are errors; instances in Frankfurt (`eu-de`) work.
- `rusq_qasm::DeviceQasm3Generator` writes qubits of a device (`$3`); `parse` reads them.

### Changed
- **Breaking:** what cannot be run is an error (`RusqError`) and no longer a panic:
  `StatevectorSimulator::run` and `run_statevector`, `DensityMatrixSimulator::simulate`,
  `DensityMatrix::zero_state`, `TranspilerPass::run` and `PassManager::run` return `Result`.
  `LocalSimulatorProvider` passes these errors on (`ProviderError::Circuit`, which replaces
  `Compilation`). `QuantumBackend::generate` returns `RusqError` instead of `String`.
- The simulators refuse circuits that need more than 4 GiB (`RUSQ_MAX_MEMORY_GIB`), as the
  QEC layer does. Before, 40 qubits ended the process.
- Grover's search works for any number of qubits (was 1 to 3).
- **Breaking:** `SabreRouter` replaces `BasicSwapRouter`. Qubit `i` no longer always starts
  on qubit `i` of the device, unless the circuit fits like that or `layout` says so. Gates on
  three or more qubits are errors; before, they were left on qubits that may not be
  connected. `for_device` splits them first.
- IBM jobs carry the number of shots in the PUB, as in IBM's Sampler guide.
- **Breaking:** `Gate` and `ParameterExpr` have new variants, and the simulators' gate
  kernels are one now: the density-matrix simulator is 2-5x faster on most single-qubit
  gates, the statevector simulator about as fast as before (Hadamard gates 2.6x faster,
  RX 16% slower at 20 qubits).
- `rust_matching` updated to `3c08040`: matching is 12-17% faster at high noise
  (p = 0.005), the predictions are the same; models with weights that round below zero
  load (PyMatching issue 196); `Matching::set_reweighting_strength`.
- Frame simulator: vectorizable gate loops (NEON / SSE2 / AVX2 via the compiler), no
  per-measurement allocations, circuit checked once per run; sampling 1.5–1.6x faster,
  bit-identical results.

### Fixed
- OpenQASM export wrote conditions as `c[0] == 1`, which Qiskit refuses; now `c[0] == true`.
- Routing gave another circuit in each run (it followed the order of a hash set).
- `qft` and `inverse_qft` overflowed from 65 qubits on, `optimal_iterations` from 64.
- OpenQASM export wrote angles with 10 decimals; they are now exact.
- OpenQASM export accepted registers and parameters with the name of a gate (`p`, `sx`,
  `cu`, …), which gives an invalid program. This is now an error.
- Samplers made without a seed took it from the clock: on macOS, two made in the same
  microsecond gave the same shots. The seed now comes from the operating system.
- BP+OSD ignored `osd_order` without a word when `osd_method` was `osd0` (the default);
  this is now an error.
- Statevector `reset` was a coherent (non-physical) operation; it is now measure-and-flip.
- Statevector amplitude-damping jump added to the |0⟩ amplitude instead of replacing it.
- Density-matrix `reset` added coherences (trace could become 2).
- Density-matrix measurement always chose the more likely outcome; measurements and
  `if` blocks are now exact (one branch per classical outcome).
- Statevector `RZ` now uses the standard definition (was `P(θ)`, a global-phase difference).
- Router applied user `SWAP`s twice, did not route `CP` or gates inside `if`, and
  panicked when the coupling map had more qubits than the circuit.
- `qft` / `inverse_qft` used big-endian order, unlike the rest of Rusq.
- `optimal_iterations` returned 2 for 2 qubits (success 25%); now uses the exact formula.
- `grover_oracle` accepted targets that do not fit in the register.
- Optimizer did not run `if` bodies to convergence.
- ASCII drawer: full barriers were invisible, measurements shared columns, `if` could be
  drawn before its measurement, gates were drawn across another gate's vertical line.
- IBM results had reversed bit order and kept only one (random) classical register.
- OpenQASM export now declares free parameters as `input float[64] name;`
  (previously produced undeclared identifiers, i.e. invalid OpenQASM 3).
- OpenQASM export returns an error for qubit/bit indices outside every register
  (previously emitted `unknown_q[i]`).
- Grover demo now measures its qubits (previously printed empty bit strings).

### Changed
- **Breaking:** `IbmQuantumProvider::new(api_key, instance_crn, backend)` now targets the
  IBM Quantum Platform on IBM Cloud (`quantum.cloud.ibm.com`, IAM token, `Service-CRN`);
  the Classic API it used was shut down by IBM on 2025-07-01. `with_instance` was removed.
- **Breaking:** `BasicSwapRouter` outputs a physical circuit: one register `q` sized to the coupling map.
- `hex_counts_to_result` uses Rusq bit order (`bit[0]` first); new helper `hex_to_bits`.
- All crates use edition 2024 and shared `[workspace.package]` metadata.
- Shared dependency versions via `[workspace.dependencies]`; `rusq_core` moved to `thiserror` 2.
- Codebase formatted with `rustfmt` and free of `clippy` warnings.

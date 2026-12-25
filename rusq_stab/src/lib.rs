//! Stabilizer and QEC layer of Rusq.
//!
//! - `circuit`, `text`: circuits in the Stim format (`.stim`), read and written
//!   exactly, so every circuit can be cross-checked against Stim.
//! - `frame`: Pauli frame simulator sampling detection events.
//! - `dem`: detector error models, equal to Stim's.
//! - `tableau`: stabilizer tableau simulator, reference samples, measurement sampling.
//! - `pauli`: Pauli strings, and Clifford operations as tableaus.
//! - `codes`: example QEC circuits, the same as `stim.Circuit.generated`.
//! - `diagram`: circuits as text and SVG images.
//! - `limits`: the largest circuits and models accepted.
//! - `search`: undetectable logical errors, the distance of a circuit.
//! - `css`: CSS codes from parity checks, qLDPC families (bivariate bicycle, hypergraph
//!   product) and memory-experiment circuits for any CSS code.
//!
//! See `docs/research/2026-12-16-stim-qiskit-rusq.md`.
//!
//! ```
//! use rusq_stab::Circuit;
//!
//! let c = Circuit::from_stim_str("H 0\nCNOT 0 1\nM 0 1\nDETECTOR rec[-1] rec[-2]").unwrap();
//! assert_eq!(c.stats().num_measurements, 2);
//! assert_eq!(c.to_stim_string(), "H 0\nCX 0 1\nM 0 1\nDETECTOR rec[-1] rec[-2]");
//! ```

pub mod circuit;
pub mod codes;
pub mod css;
pub mod dem;
pub mod diagram;
pub mod formats;
pub mod frame;
pub mod gates;
pub mod limits;
pub mod pauli;
pub mod rng;
pub mod search;
pub mod tableau;
pub mod text;

pub use circuit::{Circuit, Instruction, Issue, Item, Stats, Target};
pub use codes::{Noise, generate};
pub use css::CssCode;
pub use dem::explain::{
    ExplainedError, Fault, explain_errors, explain_shortest_graphlike_error,
    explain_undetectable_logical_error,
};
pub use dem::{Dem, DemCounts, DemInstruction, DemOptions, detector_error_model};
pub use frame::{
    BATCH_SHOTS, DetectorSamples, FrameSim, Leakage, leakage, sample_detectors,
    sample_detectors_parallel, sample_detectors_range,
};
pub use gates::Gate;
pub use pauli::{PauliString, Tableau};
pub use search::{SearchLimits, shortest_graphlike_error, undetectable_logical_error};
pub use tableau::{MeasurementSamples, TableauSim, reference_sample, sample_measurements};
pub use text::ParseError;

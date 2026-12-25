//! QEC decoders of Rusq.
//!
//! - [`Matching`]: minimum-weight perfect matching, a Rust port of PyMatching 2's
//!   sparse blossom. Same predictions and weights as PyMatching, bit for bit. It lives in
//!   its own crate, [`rust_matching`]; [`matching_from_dem`] builds it from a Rusq DEM.
//! - [`BpOsd`]: belief propagation + ordered-statistics decoding for qLDPC codes and
//!   hyperedge DEMs, a port of the `ldpc` package.
//! - [`RelayBp`]: Relay-BP (memory BP ensembles) for qLDPC codes, a port of IBM's
//!   `relay-bp`.
//! - [`DecoderSpec`]: any of them by name.
//! - [`collect`](collect::collect): logical error rates of many circuits and decoders,
//!   saved to a file and resumable.
//!
//! A decoder turns the detectors that fired in one shot into a prediction of which
//! logical observables flipped. See `docs/research/2026-12-16-stim-qiskit-rusq.md`, step 5.
//!
//! ```
//! use rusq_decode::{count_logical_errors, matching_from_dem};
//! use rusq_stab::{Circuit, DemOptions, detector_error_model, sample_detectors};
//!
//! let circuit = Circuit::from_stim_str(
//!     "R 0 1 2\nX_ERROR(0.1) 0 1 2\nM 0 1 2\nDETECTOR rec[-3] rec[-2]\nDETECTOR rec[-2] rec[-1]\n\
//!      OBSERVABLE_INCLUDE(0) rec[-1]",
//! )
//! .unwrap();
//! let dem = detector_error_model(&circuit, &DemOptions::default()).unwrap();
//! let mut matching = matching_from_dem(&dem).unwrap();
//! assert_eq!(matching.decode(&[1]).unwrap(), 1); // qubit 2 flipped
//! let samples = sample_detectors(&circuit, 10_000, 7).unwrap();
//! let errors = count_logical_errors(&mut matching, &samples).unwrap();
//! assert!(errors < 500); // about 2.8%: two or three of the bits flipped
//! ```

pub mod bposd;
pub mod collect;
pub mod relay;
pub mod spec;

pub use bposd::{BpMethod, BpOsd, BpOsdOptions, BpSchedule, DemMatrices, OsdMethod};
pub use relay::{RelayBp, RelayOptions, StoppingCriterion};
use rusq_stab::{BATCH_SHOTS, Circuit, DetectorSamples, sample_detectors_range};
pub use rust_matching as matching;
pub use rust_matching::{Matching, MergeStrategy};
pub use spec::{AnyDecoder, DecoderSpec};

/// A decoder: detection events of one shot in, predicted observable flips out.
pub trait Decoder {
    /// `detection_events` are the indices of the detectors that fired, distinct.
    /// Returns the predicted observable flips, bit `k` = observable `k`.
    fn decode(&mut self, detection_events: &[usize]) -> Result<u64, String>;
}

/// The same model as a [`rust_matching::Dem`]: the two types have the same
/// instructions, so nothing is lost (probabilities are copied, not printed).
pub fn to_matching_dem(dem: &rusq_stab::Dem) -> rust_matching::Dem {
    use rusq_stab::DemInstruction as S;
    use rust_matching::DemInstruction as M;
    let instructions = dem
        .instructions
        .iter()
        .map(|inst| match inst {
            S::Error {
                probability,
                targets,
                tag,
            } => M::Error {
                probability: *probability,
                targets: targets.clone(),
                tag: tag.clone(),
            },
            S::Detector {
                coords,
                target,
                tag,
            } => M::Detector {
                coords: coords.clone(),
                target: *target,
                tag: tag.clone(),
            },
            S::LogicalObservable { target, tag } => M::LogicalObservable {
                target: *target,
                tag: tag.clone(),
            },
            S::ShiftDetectors { coords, shift, tag } => M::ShiftDetectors {
                coords: coords.clone(),
                shift: *shift,
                tag: tag.clone(),
            },
            S::Repeat { count, body, tag } => M::Repeat {
                count: *count,
                body: to_matching_dem(body),
                tag: tag.clone(),
            },
        })
        .collect();
    rust_matching::Dem { instructions }
}

/// [`Matching::from_dem`] for a Rusq detector error model.
pub fn matching_from_dem(dem: &rusq_stab::Dem) -> Result<Matching, String> {
    Matching::from_dem(&to_matching_dem(dem)).map_err(|e| e.to_string())
}

/// [`Matching::from_dem_with_correlations`] for a Rusq detector error model.
pub fn matching_from_dem_with_correlations(dem: &rusq_stab::Dem) -> Result<Matching, String> {
    Matching::from_dem_with_correlations(&to_matching_dem(dem)).map_err(|e| e.to_string())
}

/// Graphs loaded with correlations decode with two-pass correlated matching.
impl Decoder for Matching {
    fn decode(&mut self, detection_events: &[usize]) -> Result<u64, String> {
        if self.has_correlations() {
            self.decode_correlated(detection_events)
        } else {
            Matching::decode(self, detection_events)
        }
        .map_err(|e| e.to_string())
    }
}

/// Predictions for every shot of `samples`.
pub fn decode_samples(
    decoder: &mut impl Decoder,
    samples: &DetectorSamples,
) -> Result<Vec<u64>, String> {
    decode_range(decoder, samples, 0..samples.shots)
}

fn decode_range(
    decoder: &mut impl Decoder,
    samples: &DetectorSamples,
    range: std::ops::Range<usize>,
) -> Result<Vec<u64>, String> {
    let mut out = Vec::with_capacity(range.len());
    let mut result = Ok(());
    samples.for_each_shot_in(range, |_, events, _| {
        if result.is_ok() {
            match decoder.decode(events) {
                Ok(p) => out.push(p),
                Err(e) => result = Err(e),
            }
        }
    });
    result.map(|_| out)
}

/// [`decode_samples`] on `threads` threads, each with its own clone of `decoder`.
/// The result does not depend on the number of threads.
pub fn decode_samples_parallel<D: Decoder + Clone + Send>(
    decoder: &D,
    samples: &DetectorSamples,
    threads: usize,
) -> Result<Vec<u64>, String> {
    let blocks = samples.shots.div_ceil(64);
    let per_thread = blocks.div_ceil(threads.max(1)).max(1) * 64;
    let ranges: Vec<_> = (0..samples.shots)
        .step_by(per_thread)
        .map(|s| s..(s + per_thread).min(samples.shots))
        .collect();
    let parts: Vec<Result<Vec<u64>, String>> = std::thread::scope(|scope| {
        let handles: Vec<_> = ranges
            .into_iter()
            .map(|r| {
                let mut d = decoder.clone();
                scope.spawn(move || decode_range(&mut d, samples, r))
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let mut out = Vec::with_capacity(samples.shots);
    for p in parts {
        out.extend(p?);
    }
    Ok(out)
}

/// Number of shots whose prediction differs from the actual observable flips.
pub fn count_logical_errors(
    decoder: &mut impl Decoder,
    samples: &DetectorSamples,
) -> Result<u64, String> {
    let predictions = decode_samples(decoder, samples)?;
    Ok(count_mismatches(&predictions, samples))
}

/// [`count_logical_errors`] on `threads` threads.
pub fn count_logical_errors_parallel<D: Decoder + Clone + Send>(
    decoder: &D,
    samples: &DetectorSamples,
    threads: usize,
) -> Result<u64, String> {
    let predictions = decode_samples_parallel(decoder, samples, threads)?;
    Ok(count_mismatches(&predictions, samples))
}

fn count_mismatches(predictions: &[u64], samples: &DetectorSamples) -> u64 {
    let mut errors = 0;
    samples.for_each_shot(|shot, _, actual| errors += (predictions[shot] != actual) as u64);
    errors
}

/// Samples `shots` shots of `circuit`, the same shots as
/// `rusq_stab::sample_detectors(circuit, shots, seed)`, and counts the logical errors of
/// `decoder` on them. Works batch by batch on `threads` threads, so memory stays at one
/// batch of [`BATCH_SHOTS`] shots per thread however many shots are asked for.
pub fn sample_and_count_logical_errors<D: Decoder + Clone + Send>(
    decoder: &D,
    circuit: &Circuit,
    shots: usize,
    seed: u64,
    threads: usize,
) -> Result<u64, String> {
    let batches = shots.div_ceil(BATCH_SHOTS);
    let threads = threads.clamp(1, batches.max(1));
    let counts: Vec<Result<u64, String>> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..threads)
            .map(|t| {
                let mut d = decoder.clone();
                scope.spawn(move || {
                    let mut errors = 0;
                    for b in (t..batches).step_by(threads) {
                        let start = b * BATCH_SHOTS;
                        let range = start..(start + BATCH_SHOTS).min(shots);
                        let samples = sample_detectors_range(circuit, range, seed)?;
                        errors += count_logical_errors(&mut d, &samples)?;
                    }
                    Ok(errors)
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    counts.into_iter().sum()
}

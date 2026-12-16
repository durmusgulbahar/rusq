//! Detector error model tests (step 4).
//!
//! - Against Stim, text for text: `tests/data/dems.json` from `gen_dem_fixtures.py`
//!   (QEC circuits, the step-2 circuits, hand-written cases for every instruction and
//!   option, random circuits). Every probability is compared exactly, as Stim prints
//!   DEM probabilities losslessly.
//! - Against sampling, with no Stim involved: the marginal and pair-parity flip rates
//!   that the DEM predicts must match the frame simulator.

use rusq_stab::dem::{OBSERVABLE_BIT, SEPARATOR};
use rusq_stab::{Circuit, DemInstruction, DemOptions, detector_error_model, sample_detectors};
use serde::Deserialize;
use serde_json::Value;
use std::collections::HashMap;

/// [type, args, targets, tag], as written by the generator.
type Encoded = (String, Vec<f64>, Vec<u64>, String);

#[derive(Deserialize)]
struct Case {
    name: String,
    text: String,
    options: HashMap<String, Value>,
    dem: Option<String>,
    instructions: Option<Vec<Encoded>>,
    error: Option<String>,
}

fn load() -> Vec<Case> {
    let path = format!("{}/tests/data/dems.json", env!("CARGO_MANIFEST_DIR"));
    serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
}

fn options(case: &Case) -> DemOptions {
    let flag = |name: &str| {
        case.options
            .get(name)
            .and_then(Value::as_bool)
            .unwrap_or(false)
    };
    let approx = match case.options.get("approximate_disjoint_errors") {
        Some(Value::Bool(b)) => *b as u8 as f64,
        Some(v) => v.as_f64().unwrap(),
        None => 0.0,
    };
    DemOptions {
        decompose_errors: flag("decompose_errors"),
        allow_gauge_detectors: flag("allow_gauge_detectors"),
        approximate_disjoint_errors: approx,
        ignore_decomposition_failures: flag("ignore_decomposition_failures"),
        block_decomposition_from_introducing_remnant_edges: flag(
            "block_decomposition_from_introducing_remnant_edges",
        ),
    }
}

/// The kind of failure, so that we fail for the same reason as Stim.
fn error_kind(message: &str) -> &'static str {
    let m = message.to_lowercase();
    for kind in [
        "non-deterministic observables",
        "non-deterministic detectors",
        "decompose",
        "over-mixing",
        "approximate_disjoint_errors",
    ] {
        if m.contains(kind) {
            return kind;
        }
    }
    "other"
}

/// Our instructions in the fixture's [type, args, targets, tag] form.
fn encode(inst: &DemInstruction) -> Encoded {
    match inst {
        DemInstruction::Error {
            probability,
            targets,
            tag,
        } => (
            "error".into(),
            vec![*probability],
            targets.clone(),
            tag.clone(),
        ),
        DemInstruction::Detector {
            coords,
            target,
            tag,
        } => (
            "detector".into(),
            coords.clone(),
            vec![*target],
            tag.clone(),
        ),
        DemInstruction::LogicalObservable { target, tag } => (
            "logical_observable".into(),
            vec![],
            vec![*target],
            tag.clone(),
        ),
        DemInstruction::ShiftDetectors { coords, shift, tag } => (
            "shift_detectors".into(),
            coords.clone(),
            vec![*shift],
            tag.clone(),
        ),
    }
}

/// Text with the probabilities of `error(...)` lines replaced, since Stim prints
/// them with only 16 significant digits.
fn mask_probabilities(text: &str) -> String {
    text.trim()
        .lines()
        .map(
            |line| match (line.starts_with("error"), line.find('('), line.find(')')) {
                (true, Some(a), Some(b)) => format!("{}(P){}", &line[..a], &line[b + 1..]),
                _ => line.to_string(),
            },
        )
        .collect::<Vec<_>>()
        .join("\n")
}

#[test]
fn dems_match_stim_exactly() {
    let cases = load();
    let mut failures = Vec::new();
    let (mut dems, mut errors, mut lines) = (0, 0, 0);
    for case in &cases {
        let c =
            Circuit::from_stim_str(&case.text).unwrap_or_else(|e| panic!("[{}] {e}", case.name));
        let ours = detector_error_model(&c, &options(case));
        match (&ours, &case.instructions, &case.error) {
            (Ok(dem), Some(expected), _) => {
                let got: Vec<_> = dem.instructions.iter().map(encode).collect();
                // Exact: every probability bit for bit.
                let first_bad = (0..got.len().max(expected.len())).find(|&i| {
                    match (got.get(i), expected.get(i)) {
                        (Some(a), Some(b)) => {
                            a.0 != b.0
                                || a.2 != b.2
                                || a.3 != b.3
                                || a.1
                                    .iter()
                                    .map(|x| x.to_bits())
                                    .ne(b.1.iter().map(|x| x.to_bits()))
                        }
                        _ => true,
                    }
                });
                if let Some(i) = first_bad {
                    failures.push(format!(
                        "[{}] instruction {i} of {}/{}: rusq {:?} vs stim {:?}",
                        case.name,
                        got.len(),
                        expected.len(),
                        got.get(i),
                        expected.get(i)
                    ));
                } else if mask_probabilities(&dem.to_string())
                    != mask_probabilities(case.dem.as_ref().unwrap())
                {
                    failures.push(format!(
                        "[{}] same model, different text:\n{dem}\n--- stim:\n{}",
                        case.name,
                        case.dem.as_ref().unwrap()
                    ));
                } else {
                    dems += 1;
                    lines += got.len();
                }
            }
            (Err(e), None, Some(stim)) => {
                if error_kind(e) != error_kind(stim) {
                    failures.push(format!(
                        "[{}] different failures:\n  rusq {e}\n  stim {stim}",
                        case.name
                    ));
                } else {
                    errors += 1;
                }
            }
            (Ok(_), None, Some(stim)) => failures.push(format!(
                "[{}] stim failed ({stim}) but rusq did not",
                case.name
            )),
            (Err(e), Some(_), _) => failures.push(format!("[{}] rusq failed: {e}", case.name)),
            _ => unreachable!(),
        }
    }
    if !failures.is_empty() {
        let shown: Vec<_> = failures.iter().take(20).cloned().collect();
        panic!(
            "{} of {} cases failed:\n{}",
            failures.len(),
            cases.len(),
            shown.join("\n")
        );
    }
    println!(
        "{dems} DEMs ({lines} instructions) bit-identical, {errors} failures of the same kind"
    );
    assert!(dems > 500 && errors > 40, "{dems} {errors}");
}

/// Disjoint channels (PAULI_CHANNEL_2, ELSE chains, heralds, PAULI_CHANNEL_1 without
/// an exact independent form) are approximated by independent errors, with an error of
/// order p^2. Circuits using them with total probability > 0.02 can't be compared to sampling exactly.
fn has_large_approximation(c: &Circuit) -> bool {
    use rusq_stab::Gate::*;
    let mut found = false;
    c.for_each_instruction(&mut |inst| {
        let disjoint = matches!(
            inst.gate,
            PauliChannel1
                | PauliChannel2
                | ElseCorrelatedError
                | HeraldedErase
                | HeraldedPauliChannel1
        );
        if disjoint && inst.args.iter().sum::<f64>() > 0.02 {
            found = true;
        }
    });
    found
}

/// Probability that an odd number of the given independent mechanisms happen.
fn odd_probability(ps: &[f64]) -> f64 {
    (1.0 - ps.iter().map(|p| 1.0 - 2.0 * p).product::<f64>()) / 2.0
}

#[test]
fn dem_predictions_match_frame_sampling() {
    // Independent of Stim: the DEM's predicted flip rates of single detectors,
    // observables and pairs must equal what the frame simulator samples.
    let cases = load();
    let shots = 200_000;
    let (mut tested, mut worst, mut sum_z2) = (0usize, 0.0f64, 0.0);
    let mut failures = Vec::new();
    for case in cases.iter().filter(|c| c.dem.is_some()) {
        let opts = DemOptions {
            decompose_errors: false,
            ..options(case)
        };
        if opts.allow_gauge_detectors || case.name.starts_with("random") && tested > 3000 {
            continue; // Gauges are 50% by construction; sampling covers them in step 2.
        }
        let c = Circuit::from_stim_str(&case.text).unwrap();
        let s = c.stats();
        if s.num_detectors + s.num_observables > 200 || has_large_approximation(&c) {
            continue;
        }
        let dem = detector_error_model(&c, &opts).unwrap();
        // Mechanisms as (probability, flipped detectors, flipped observables).
        let mechs: Vec<(f64, Vec<u64>)> = dem
            .instructions
            .iter()
            .filter_map(|i| match i {
                DemInstruction::Error {
                    probability,
                    targets,
                    ..
                } => Some((
                    *probability,
                    targets
                        .iter()
                        .copied()
                        .filter(|&t| t != SEPARATOR)
                        .collect(),
                )),
                _ => None,
            })
            .collect();
        let samples = sample_detectors(&c, shots, 9).unwrap();
        let nd = s.num_detectors as usize;
        let no = s.num_observables as usize;
        let symbol = |k: usize| {
            if k < nd {
                k as u64
            } else {
                OBSERVABLE_BIT | (k - nd) as u64
            }
        };
        let mut sets: Vec<Vec<usize>> = (0..nd + no).map(|k| vec![k]).collect();
        for k in 0..(nd + no).saturating_sub(1).min(40) {
            sets.push(vec![k, k + 1]);
        }
        for set in sets {
            let symbols: Vec<u64> = set.iter().map(|&k| symbol(k)).collect();
            let ps: Vec<f64> = mechs
                .iter()
                .filter(|(_, t)| t.iter().filter(|x| symbols.contains(x)).count() % 2 == 1)
                .map(|(p, _)| *p)
                .collect();
            let p = odd_probability(&ps);
            let dets: Vec<usize> = set.iter().copied().filter(|&k| k < nd).collect();
            let obs: Vec<usize> = set.iter().filter(|&&k| k >= nd).map(|&k| k - nd).collect();
            let count = samples.parity_count(&dets, &obs) as f64;
            let sd = (shots as f64 * p * (1.0 - p)).sqrt();
            let z = if sd > 0.0 {
                (count - shots as f64 * p) / sd
            } else if count == 0.0 {
                0.0
            } else {
                f64::INFINITY
            };
            tested += 1;
            sum_z2 += z * z;
            worst = worst.max(z.abs());
            if z.abs() > 6.0 {
                failures.push(format!(
                    "[{}] {set:?}: predicted {p:.5}, sampled {:.5}, z {z:.1}",
                    case.name,
                    count / shots as f64
                ));
            }
        }
    }
    let mean_z2 = sum_z2 / tested as f64;
    println!("{tested} rates, worst |z| {worst:.2}, mean z^2 {mean_z2:.3}");
    assert!(failures.is_empty(), "{}", failures.join("\n"));
    assert!(
        tested > 1000 && (0.8..1.25).contains(&mean_z2),
        "{tested} {mean_z2}"
    );
}

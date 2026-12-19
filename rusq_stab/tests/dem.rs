//! Detector error model tests (step 4).
//!
//! - Against Stim, text for text: `tests/data/dems.json` from `gen_dem_fixtures.py`
//!   (QEC circuits, the step-2 circuits, hand-written cases for every instruction and
//!   option, random circuits). Every probability is compared exactly, as Stim prints
//!   DEM probabilities losslessly.
//! - Folded loops against Stim's default `flatten_loops=False`: `tests/data/folds.json`
//!   from `gen_fold_fixtures.py` (every step-4 circuit, QEC circuits up to 1000 rounds,
//!   hand-written and random loops): the nested model exactly, its text, and
//!   `Dem::flattened` against Stim's `flattened()`.
//! - Against sampling, with no Stim involved: the marginal and pair-parity flip rates
//!   that the DEM predicts must match the frame simulator.

use rusq_stab::dem::{OBSERVABLE_BIT, SEPARATOR};
use rusq_stab::{Circuit, Dem, DemInstruction, DemOptions, detector_error_model, sample_detectors};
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
        fold_loops: false,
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
        DemInstruction::Repeat { .. } => panic!("no repeat blocks without fold_loops"),
    }
}

/// Text with the probabilities of `error(...)` lines replaced, since Stim prints
/// them with only 16 significant digits.
fn mask_probabilities(text: &str) -> String {
    text.trim()
        .lines()
        .map(|line| {
            match (
                line.trim_start().starts_with("error"),
                line.find('('),
                line.find(')'),
            ) {
                (true, Some(a), Some(b)) => format!("{}(P){}", &line[..a], &line[b + 1..]),
                _ => line.to_string(),
            }
        })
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

// ------------------------------------------------------------------ loop folding

#[derive(Deserialize)]
struct FoldCase {
    name: String,
    text: String,
    options: HashMap<String, Value>,
    folded: Option<Value>,
    flattened: Option<Value>,
    dem: Option<String>,
    error: Option<String>,
    stim_loses_symptoms: bool,
}

/// The XOR of an error's parts: what it flips.
fn symptoms(targets: &[u64]) -> Vec<u64> {
    let mut v: Vec<u64> = targets
        .iter()
        .copied()
        .filter(|&t| t != SEPARATOR)
        .collect();
    v.sort_unstable();
    let mut out: Vec<u64> = Vec::new();
    for t in v {
        if out.last() == Some(&t) {
            out.pop();
        } else {
            out.push(t);
        }
    }
    out
}

/// Every decomposed error of `dem` flips what some error of the undecomposed model flips.
fn keeps_symptoms(c: &Circuit, opts: &DemOptions, dem: &rusq_stab::Dem) -> bool {
    let raw_opts = DemOptions {
        decompose_errors: false,
        ignore_decomposition_failures: false,
        block_decomposition_from_introducing_remnant_edges: false,
        fold_loops: false,
        ..*opts
    };
    let raw: std::collections::HashSet<Vec<u64>> = detector_error_model(c, &raw_opts)
        .unwrap()
        .instructions
        .iter()
        .filter_map(|i| match i {
            DemInstruction::Error { targets, .. } => Some(symptoms(targets)),
            _ => None,
        })
        .collect();
    dem.flattened()
        .unwrap()
        .instructions
        .iter()
        .all(|i| match i {
            DemInstruction::Error { targets, .. } => raw.contains(&symptoms(targets)),
            _ => true,
        })
}

/// Our model in the fixture's nested form; a repeat block is
/// ["repeat", [count], [body...], null] (Stim's Python API has no repeat tag).
fn encode_nested(dem: &rusq_stab::Dem) -> Vec<Value> {
    dem.instructions
        .iter()
        .map(|inst| match inst {
            DemInstruction::Repeat { count, body, .. } => {
                serde_json::json!(["repeat", [count], encode_nested(body), null])
            }
            other => {
                let (kind, args, targets, tag) = encode(other);
                serde_json::json!([kind, args, targets, tag])
            }
        })
        .collect()
}

/// Equal JSON, floats compared bit for bit.
fn same(a: &Value, b: &Value) -> bool {
    match (a, b) {
        (Value::Array(x), Value::Array(y)) => {
            x.len() == y.len() && x.iter().zip(y).all(|(p, q)| same(p, q))
        }
        (Value::Number(x), Value::Number(y)) => match (x.as_u64(), y.as_u64()) {
            (Some(p), Some(q)) => p == q,
            _ => x.as_f64().map(f64::to_bits) == y.as_f64().map(f64::to_bits),
        },
        _ => a == b,
    }
}

/// Equal models, probabilities within 1e-12 relative (Stim prints them rounded).
fn same_up_to_rounding(a: &Dem, b: &Dem) -> bool {
    a.instructions.len() == b.instructions.len()
        && a.instructions
            .iter()
            .zip(&b.instructions)
            .all(|(x, y)| match (x, y) {
                (
                    DemInstruction::Error {
                        probability: p,
                        targets: t,
                        tag: g,
                    },
                    DemInstruction::Error {
                        probability: q,
                        targets: u,
                        tag: h,
                    },
                ) => (p - q).abs() <= 1e-12 * p.abs().max(q.abs()) && t == u && g == h,
                (
                    DemInstruction::Repeat {
                        count: c,
                        body: x,
                        tag: g,
                    },
                    DemInstruction::Repeat {
                        count: d,
                        body: y,
                        tag: h,
                    },
                ) => c == d && g == h && same_up_to_rounding(x, y),
                _ => x == y,
            })
}

#[test]
fn folded_dems_match_stim_exactly() {
    let path = format!("{}/tests/data/folds.json", env!("CARGO_MANIFEST_DIR"));
    let cases: Vec<FoldCase> =
        serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let (mut ok, mut folded, mut flattened, mut errors, mut stim_bugs, mut failures) =
        (0, 0, 0, 0, 0, Vec::new());
    let mut parsed_stim = 0;
    for case in &cases {
        let c = Circuit::from_stim_str(&case.text).unwrap();
        let fake = Case {
            name: case.name.clone(),
            text: String::new(),
            options: case.options.clone(),
            dem: None,
            instructions: None,
            error: None,
        };
        let opts = DemOptions {
            fold_loops: true,
            ..options(&fake)
        };
        match (detector_error_model(&c, &opts), &case.folded, &case.error) {
            (Ok(dem), Some(_), _) if case.stim_loses_symptoms => {
                // Stim's decomposition is wrong here; ours must keep every symptom.
                if keeps_symptoms(&c, &opts, &dem) {
                    stim_bugs += 1;
                } else {
                    failures.push(format!("[{}] decomposition loses symptoms", case.name));
                }
            }
            (Ok(dem), Some(expected), _) => {
                let got = Value::Array(encode_nested(&dem));
                if !same(&got, expected) {
                    let (g, e) = (got.as_array().unwrap(), expected.as_array().unwrap());
                    let i = (0..g.len().max(e.len())).find(|&i| match (g.get(i), e.get(i)) {
                        (Some(a), Some(b)) => !same(a, b),
                        _ => true,
                    });
                    let i = i.unwrap();
                    failures.push(format!(
                        "[{}] instruction {i} of {}/{} differs:\n  rusq {:?}\n  stim {:?}",
                        case.name,
                        g.len(),
                        e.len(),
                        g.get(i).map(|v| v.to_string()),
                        e.get(i).map(|v| v.to_string())
                    ));
                    continue;
                }
                if mask_probabilities(&dem.to_string())
                    != mask_probabilities(case.dem.as_ref().unwrap())
                {
                    failures.push(format!(
                        "[{}] text differs:\n{dem}\n--- stim:\n{}",
                        case.name,
                        case.dem.as_ref().unwrap()
                    ));
                    continue;
                }
                // The text parser: Rusq's lossless text gives the same model back, and
                // Stim's text (probabilities rounded) the same model up to rounding.
                if Dem::from_dem_str(&dem.to_string()).as_ref() != Ok(&dem) {
                    failures.push(format!("[{}] own text does not parse back", case.name));
                    continue;
                }
                match Dem::from_dem_str(case.dem.as_ref().unwrap()) {
                    Ok(parsed) if same_up_to_rounding(&parsed, &dem) => parsed_stim += 1,
                    other => {
                        failures.push(format!("[{}] stim text parses to {other:?}", case.name));
                        continue;
                    }
                }
                folded += dem.has_repeats() as usize;
                if let Some(flat) = &case.flattened {
                    let ours = Value::Array(
                        dem.flattened()
                            .unwrap()
                            .instructions
                            .iter()
                            .map(|i| {
                                let (kind, args, targets, tag) = encode(i);
                                serde_json::json!([kind, args, targets, tag])
                            })
                            .collect(),
                    );
                    if !same(&ours, flat) {
                        failures.push(format!("[{}] flattened differs", case.name));
                        continue;
                    }
                    flattened += 1;
                }
                ok += 1;
            }
            (Err(e), None, Some(stim)) => {
                if error_kind(&e) == error_kind(stim) {
                    errors += 1;
                } else {
                    failures.push(format!(
                        "[{}] different failures:\n  rusq {e}\n  stim {stim}",
                        case.name
                    ));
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
    let shown: Vec<_> = failures.iter().take(5).cloned().collect();
    assert!(
        failures.is_empty(),
        "{} of {} cases failed:\n{}",
        failures.len(),
        cases.len(),
        shown.join("\n")
    );
    println!(
        "{ok} folded DEMs identical ({folded} with repeat blocks, {flattened} flattened), {errors} same failures, {stim_bugs} where Stim loses symptoms"
    );
    assert_eq!(stim_bugs, 1);
    assert_eq!(parsed_stim, ok, "every Stim text parses");
    assert!(
        ok > 950 && folded > 200 && flattened > 100 && errors > 80,
        "{ok} {folded} {flattened} {errors}"
    );
}

#[test]
fn dem_text_parser_handles_syntax_and_rejects_bad_input() {
    let text = "# comment\nERROR[a\\Cb](0.125) D0 ^ D1 L2 # trailing\n\nrepeat[r] 2 {\n    detector(1.5, -2) D3\n    shift_detectors(0, 1) 4\n}\nlogical_observable L7\n";
    let dem = Dem::from_dem_str(text).unwrap();
    assert_eq!(
        dem.to_string(),
        "error[a\\Cb](0.125) D0 ^ D1 L2\nrepeat[r] 2 {\n    detector(1.5, -2) D3\n    shift_detectors(0, 1) 4\n}\nlogical_observable L7"
    );
    match &dem.instructions[0] {
        DemInstruction::Error { tag, .. } => assert_eq!(tag, "a]b"),
        other => panic!("{other:?}"),
    }
    for bad in [
        "error(1.5) D0",
        "error D0",
        "error(0.1) X0",
        "detector L0",
        "logical_observable D0",
        "repeat 2 {\nerror(0.1) D0",
        "}",
        "shift_detectors D1",
        "frobnicate D0",
        "error[unclosed(0.1) D0",
        "repeat 2\nerror(0.1) D0",
    ] {
        assert!(Dem::from_dem_str(bad).is_err(), "{bad:?} parsed");
    }
}

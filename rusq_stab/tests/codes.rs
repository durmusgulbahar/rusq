//! Generated QEC circuits (step 7).
//!
//! - Against Stim: `tests/data/codes.json` from `gen_code_fixtures.py` (every code and
//!   task, distances 0-7, rounds 0-5, each kind of noise alone, random noise, bad
//!   parameters and names). Stim's text rounds arguments to 6 significant digits, so
//!   instructions and REPEAT structure are compared with Stim's text and every argument
//!   exactly with the stored values. Where all arguments are short, the text is equal.
//! - Without Stim: noiseless circuits have no detection events, and the circuit-level
//!   distance (fewest errors that flip the observable and no detector) equals `distance`.

use rusq_stab::dem::{OBSERVABLE_BIT, SEPARATOR};
use rusq_stab::{
    Circuit, DemInstruction, DemOptions, Item, Noise, detector_error_model, generate,
    sample_detectors,
};
use serde::Deserialize;
use std::collections::{BTreeSet, VecDeque};

#[derive(Deserialize)]
struct Case {
    task: String,
    distance: u32,
    rounds: u64,
    noise: [f64; 4],
    text: Option<String>,
    args: Option<Vec<f64>>,
    error: Option<String>,
}

/// Instructions as (gate, targets, tag) lines with REPEAT markers, and all arguments in
/// text order (REPEAT bodies once).
fn shape(c: &Circuit, lines: &mut Vec<String>, args: &mut Vec<f64>) {
    for item in c.items() {
        match item {
            Item::Instruction(i) => {
                lines.push(format!(
                    "{} {:?} {:?} {}",
                    i.gate.name(),
                    i.targets,
                    i.tag,
                    i.args.len()
                ));
                args.extend_from_slice(i.args);
            }
            Item::Repeat {
                count, body, tag, ..
            } => {
                lines.push(format!("REPEAT {count} {tag:?} {{"));
                shape(body, lines, args);
                lines.push("}".to_string());
            }
        }
    }
}

#[derive(Deserialize)]
struct Fixture {
    cases: Vec<Case>,
}

fn noise(n: [f64; 4]) -> Noise {
    Noise {
        after_clifford_depolarization: n[0],
        before_round_data_depolarization: n[1],
        before_measure_flip_probability: n[2],
        after_reset_flip_probability: n[3],
    }
}

#[test]
fn generated_circuits_match_stim_exactly() {
    let path = format!("{}/tests/data/codes.json", env!("CARGO_MANIFEST_DIR"));
    let fixture: Fixture = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let mut failures = Vec::new();
    let (mut texts, mut errors, mut exact_texts) = (0, 0, 0);
    for c in &fixture.cases {
        let got = generate(&c.task, c.distance, c.rounds, noise(c.noise));
        let label = format!(
            "{} d={} r={} noise={:?}",
            c.task, c.distance, c.rounds, c.noise
        );
        match (&got, &c.text, &c.error) {
            (Ok(circuit), Some(text), _) => {
                texts += 1;
                let (mut ours, mut our_args) = (Vec::new(), Vec::new());
                shape(circuit, &mut ours, &mut our_args);
                let (mut theirs, mut rounded) = (Vec::new(), Vec::new());
                shape(
                    &Circuit::from_stim_str(text).unwrap(),
                    &mut theirs,
                    &mut rounded,
                );
                if ours != theirs {
                    failures.push(format!("{label}: instructions differ"));
                } else if our_args != *c.args.as_ref().unwrap() {
                    failures.push(format!("{label}: arguments differ"));
                } else if rounded == our_args && circuit.to_stim_string() != *text {
                    failures.push(format!("{label}: text differs"));
                } else if rounded == our_args {
                    exact_texts += 1;
                }
            }
            (Err(e), _, Some(error)) => {
                errors += 1;
                if e != error {
                    failures.push(format!("{label}: error {e:?}, Stim {error:?}"));
                }
            }
            (Ok(_), None, Some(error)) => {
                failures.push(format!("{label}: no error, Stim {error:?}"))
            }
            (Err(e), Some(_), _) => failures.push(format!("{label}: error {e:?}, Stim generates")),
            _ => unreachable!(),
        }
    }
    assert!(
        texts > 1000 && errors > 700 && exact_texts > 900,
        "{texts} texts ({exact_texts} equal as text), {errors} errors"
    );
    assert!(
        failures.is_empty(),
        "{} of {} differ:\n{}",
        failures.len(),
        fixture.cases.len(),
        failures[..failures.len().min(20)].join("\n")
    );
}

const TASKS: [&str; 6] = [
    "repetition_code:memory",
    "surface_code:rotated_memory_x",
    "surface_code:rotated_memory_z",
    "surface_code:unrotated_memory_x",
    "surface_code:unrotated_memory_z",
    "color_code:memory_xyz",
];

#[test]
fn noiseless_generated_circuits_have_no_detection_events() {
    for task in TASKS {
        for d in [3, 5] {
            let c = generate(task, d, 4, Noise::default()).unwrap();
            assert!(c.stats().num_detectors > 0);
            let s = sample_detectors(&c, 256, 1).unwrap();
            let fired: u64 = (0..s.num_detectors).map(|k| s.detector_count(k)).sum();
            assert_eq!(fired, 0, "{task} d={d}");
            let obs: u64 = (0..s.shots).map(|k| s.observable(k, 0) as u64).sum();
            assert_eq!(obs, 0, "{task} d={d}");
        }
    }
}

/// Fewest graphlike errors whose detectors cancel and whose observables flip observable 0:
/// a breadth-first search over (detector or boundary, observable parity).
fn graphlike_distance(task: &str, d: u32, rounds: u64) -> usize {
    let c = generate(task, d, rounds, Noise::uniform(0.001)).unwrap();
    let opts = DemOptions {
        decompose_errors: true,
        ..DemOptions::default()
    };
    let dem = detector_error_model(&c, &opts).unwrap();
    let n = c.stats().num_detectors as usize;
    let boundary = n;
    // Edges (a, b, flips observable 0); a part with one detector goes to the boundary.
    let mut edges = BTreeSet::new();
    for inst in &dem.instructions {
        let DemInstruction::Error { targets, .. } = inst else {
            continue;
        };
        for part in targets.split(|&t| t == SEPARATOR) {
            let dets: Vec<usize> = part
                .iter()
                .filter(|&&t| t & OBSERVABLE_BIT == 0)
                .map(|&t| t as usize)
                .collect();
            let flips = part.contains(&OBSERVABLE_BIT);
            match dets[..] {
                [a] => edges.insert((a, boundary, flips)),
                [a, b] => edges.insert((a, b, flips)),
                _ => panic!("{task}: part with {} detectors", dets.len()),
            };
        }
    }
    let mut adj = vec![Vec::new(); n + 1];
    for &(a, b, f) in &edges {
        adj[a].push((b, f));
        adj[b].push((a, f));
    }
    let mut dist = vec![[usize::MAX; 2]; n + 1];
    dist[boundary][0] = 0;
    let mut queue = VecDeque::from([(boundary, 0usize)]);
    while let Some((u, p)) = queue.pop_front() {
        for &(v, f) in &adj[u] {
            let q = p ^ f as usize;
            if dist[v][q] == usize::MAX {
                dist[v][q] = dist[u][p] + 1;
                queue.push_back((v, q));
            }
        }
    }
    dist[boundary][1]
}

#[test]
fn circuit_distance_equals_the_code_distance() {
    for task in &TASKS[..5] {
        for d in [2, 3, 4, 5, 7] {
            for rounds in [1, 2, d as u64] {
                assert_eq!(
                    graphlike_distance(task, d, rounds),
                    d as usize,
                    "{task} d={d} rounds={rounds}"
                );
            }
        }
    }
}

#[test]
fn circuit_combinators_follow_stim() {
    use rusq_stab::Circuit;
    let a = Circuit::from_stim_str("H 0\nTICK\nH 1").unwrap();
    let b = Circuit::from_stim_str("H 2\nX 0").unwrap();
    let mut ab = a.clone();
    ab.extend(&b);
    assert_eq!(ab.to_stim_string(), "H 0\nTICK\nH 1 2\nX 0"); // first instruction fuses
    assert_eq!(a.repeated(0).unwrap().to_stim_string(), "");
    assert_eq!(a.repeated(1).unwrap().to_stim_string(), a.to_stim_string());
    let r3 = a.repeated(3).unwrap();
    assert_eq!(
        r3.to_stim_string(),
        "REPEAT 3 {\n    H 0\n    TICK\n    H 1\n}"
    );
    // A lone REPEAT block multiplies its count instead of nesting.
    assert_eq!(
        r3.repeated(5).unwrap().to_stim_string(),
        "REPEAT 15 {\n    H 0\n    TICK\n    H 1\n}"
    );
    assert!(r3.repeated(u64::MAX).is_err());
    // A REPEAT block never fuses with what follows.
    let mut r = r3.clone();
    r.extend(&a);
    assert_eq!(r.len(), 4);
}

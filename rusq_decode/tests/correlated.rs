//! Correlated matching and decoding to edges (step 7).
//!
//! - Against PyMatching 2.4 (`tests/data/correlated.json` from
//!   `gen_correlated_fixtures.py`): two-pass correlated predictions and weights (exact
//!   doubles), solution edges with and without correlations in PyMatching's order, and
//!   the refusals of DEMs correlated matching cannot use. QEC circuits, hand-written
//!   and random decomposed DEMs.
//! - Independent checks: the edges of a solution explain the syndrome and add up to the
//!   solution's weight; correlations only ever lower weights, and a graph without
//!   correlated errors decodes the same with and without them.

use rusq_decode::{Decoder, Matching, matching_from_dem, matching_from_dem_with_correlations};
use rusq_stab::dem::OBSERVABLE_BIT;
use rusq_stab::{Dem, DemInstruction};
use serde::Deserialize;

type Encoded = (String, Vec<f64>, Vec<u64>, String);

#[derive(Deserialize)]
struct Shot {
    events: Vec<usize>,
    error: Option<String>,
    edges: Option<Vec<(i64, i64)>>,
    correlated: Option<(u64, f64)>,
    correlated_edges: Option<Vec<(i64, i64)>>,
    plain: Option<u64>,
}

#[derive(Deserialize)]
struct Case {
    name: String,
    correlations: bool,
    instructions: Vec<Encoded>,
    build_error: Option<String>,
    shots: Option<Vec<Shot>>,
}

#[derive(Deserialize)]
struct Fixture {
    cases: Vec<Case>,
}

fn load() -> Fixture {
    let path = format!("{}/tests/data/correlated.json", env!("CARGO_MANIFEST_DIR"));
    serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
}

fn to_dem(instructions: &[Encoded]) -> Dem {
    let instructions = instructions
        .iter()
        .map(|(kind, args, targets, tag)| match kind.as_str() {
            "error" => DemInstruction::Error {
                probability: args[0],
                targets: targets.clone(),
                tag: tag.clone(),
            },
            "detector" => DemInstruction::Detector {
                coords: args.clone(),
                target: targets[0],
                tag: tag.clone(),
            },
            "logical_observable" => DemInstruction::LogicalObservable {
                target: targets[0],
                tag: tag.clone(),
            },
            "shift_detectors" => DemInstruction::ShiftDetectors {
                coords: args.clone(),
                shift: targets[0],
                tag: tag.clone(),
            },
            other => panic!("unexpected DEM instruction {other}"),
        })
        .collect();
    Dem { instructions }
}

fn encode(edges: &[(usize, Option<usize>)]) -> Vec<(i64, i64)> {
    edges
        .iter()
        .map(|&(u, v)| (u as i64, v.map_or(-1, |v| v as i64)))
        .collect()
}

#[test]
fn correlated_decoding_matches_pymatching_exactly() {
    let fixture = load();
    let (mut shots, mut changed, mut refused, mut failed) = (0, 0, 0, 0);
    for case in &fixture.cases {
        let dem = to_dem(&case.instructions);
        let built = if case.correlations {
            matching_from_dem_with_correlations(&dem)
        } else {
            matching_from_dem(&dem)
        };
        let mut m = match (built, &case.build_error) {
            (Err(e), Some(expected)) => {
                assert_eq!(&e, expected, "{}", case.name);
                refused += 1;
                continue;
            }
            (Ok(m), None) => m,
            (Err(e), None) => panic!("{}: Rusq refused: {e}", case.name),
            (Ok(_), Some(e)) => panic!("{}: PyMatching refused, Rusq did not: {e}", case.name),
        };
        assert_eq!(m.has_correlations(), case.correlations);
        for shot in case.shots.as_ref().unwrap() {
            let ctx = format!("{} events {:?}", case.name, shot.events);
            shots += 1;
            if let Some(expected) = &shot.error {
                let e = m.decode_to_edges(&shot.events).unwrap_err();
                assert_eq!(&e.to_string(), expected, "{ctx}");
                if case.correlations {
                    assert_eq!(
                        &m.decode_correlated(&shot.events).unwrap_err().to_string(),
                        expected,
                        "{ctx}"
                    );
                }
                failed += 1;
                continue;
            }
            let edges = m.decode_to_edges(&shot.events).unwrap();
            assert_eq!(
                &encode(&edges),
                shot.edges.as_ref().unwrap(),
                "{ctx}: edges"
            );
            if !case.correlations {
                assert!(m.decode_correlated(&shot.events).is_err(), "{ctx}");
                continue;
            }
            let (obs, weight) = m.decode_correlated_with_weight(&shot.events).unwrap();
            let (pm_obs, pm_weight) = shot.correlated.unwrap();
            assert_eq!(obs, pm_obs, "{ctx}: correlated prediction");
            assert_eq!(
                weight.to_bits(),
                pm_weight.to_bits(),
                "{ctx}: correlated weight"
            );
            let edges = m.decode_to_edges_correlated(&shot.events).unwrap();
            assert_eq!(
                &encode(&edges),
                shot.correlated_edges.as_ref().unwrap(),
                "{ctx}: correlated edges"
            );
            let plain = m.decode(&shot.events).unwrap();
            assert_eq!(plain, shot.plain.unwrap(), "{ctx}: plain prediction");
            assert_eq!(Decoder::decode(&mut m, &shot.events).unwrap(), obs);
            changed += (plain != obs) as usize;
        }
    }
    println!(
        "{shots} shots, {changed} changed by correlations, {refused} refused, {failed} failed"
    );
    assert!(shots > 13_000 && changed > 1000 && refused == 5 && failed > 50);
}

/// Detectors flipped and observables crossed by a set of edges, and their total weight,
/// from the graph's own edge table.
fn explain(m: &Matching, edges: &[(usize, Option<usize>)]) -> (Vec<usize>, u64, f64) {
    let mut flips = std::collections::BTreeSet::new();
    let (mut obs, mut weight) = (0u64, 0.0);
    for &(u, v) in edges {
        let e = m.edge(u, v).expect("solution edge exists");
        weight += e.weight;
        obs ^= e.observables.iter().fold(0, |acc, &k| acc ^ (1u64 << k));
        for n in [Some(u), v].into_iter().flatten() {
            if !flips.remove(&n) {
                flips.insert(n);
            }
        }
    }
    (flips.into_iter().collect(), obs, weight)
}

#[test]
fn solution_edges_explain_the_syndrome_and_carry_the_weight() {
    let fixture = load();
    let mut checked = 0;
    for case in fixture.cases.iter().filter(|c| c.build_error.is_none()) {
        let dem = to_dem(&case.instructions);
        let mut m = matching_from_dem(&dem).unwrap();
        for shot in case
            .shots
            .as_ref()
            .unwrap()
            .iter()
            .filter(|s| s.error.is_none())
        {
            let edges = m.decode_to_edges(&shot.events).unwrap();
            let (flips, obs, weight) = explain(&m, &edges);
            let mut events = shot.events.clone();
            events.sort();
            assert_eq!(flips, events, "{}", case.name);
            // The search may take another path of the same weight than the flooder did,
            // crossing other observables (PyMatching does the same): only weights agree.
            let _ = obs;
            let (_, w) = m.decode_with_weight(&shot.events).unwrap();
            // Edge weights are discretized for matching: equal up to rounding.
            assert!(
                (weight - w).abs() <= 1e-4 * (1.0 + w.abs()),
                "{}: {weight} vs {w}",
                case.name
            );
            checked += 1;
        }
    }
    assert!(checked > 12_000);
}

fn err(p: f64, targets: &[u64]) -> DemInstruction {
    DemInstruction::Error {
        probability: p,
        targets: targets.to_vec(),
        tag: String::new(),
    }
}

#[test]
fn correlations_lower_weights_and_need_correlated_errors() {
    // No error has two parts: nothing is correlated, both passes are the same matching.
    let plain = Dem {
        instructions: vec![
            err(0.1, &[0]),
            err(0.1, &[0, 1]),
            err(0.2, &[1, 2 | OBSERVABLE_BIT]),
            err(0.05, &[2]),
            err(0.1, &[1, 2]),
        ],
    };
    let mut a = matching_from_dem_with_correlations(&plain).unwrap();
    let mut b = matching_from_dem(&plain).unwrap();
    for events in [vec![], vec![0], vec![1], vec![0, 2], vec![0, 1, 2]] {
        assert_eq!(
            a.decode_correlated_with_weight(&events).unwrap(),
            b.decode_with_weight(&events).unwrap()
        );
    }
    assert!(
        b.decode_correlated(&[0])
            .unwrap_err()
            .to_string()
            .contains("enable_correlations=True")
    );

    // Correlations only lower weights, and decoding puts them back.
    let fixture = load();
    let mut lower = 0;
    for case in fixture
        .cases
        .iter()
        .filter(|c| c.correlations && c.build_error.is_none())
    {
        let mut m = matching_from_dem_with_correlations(&to_dem(&case.instructions)).unwrap();
        for shot in case
            .shots
            .as_ref()
            .unwrap()
            .iter()
            .filter(|s| s.error.is_none())
        {
            let before = m.decode_with_weight(&shot.events).unwrap();
            let (_, w) = m.decode_correlated_with_weight(&shot.events).unwrap();
            assert!(w <= before.1, "{}", case.name);
            lower += (w < before.1) as usize;
            assert_eq!(m.decode_with_weight(&shot.events).unwrap(), before);
        }
    }
    println!("{lower} shots with a lower correlated weight");
    assert!(lower > 4000);
    // A graph built edge by edge has no correlations: both passes agree.
    let mut g = Matching::new();
    g.add_boundary_edge(0, &[0], 1.0, None, rusq_decode::MergeStrategy::Disallow)
        .unwrap();
    g.add_edge(0, 1, &[], 2.0, None, rusq_decode::MergeStrategy::Disallow)
        .unwrap();
    assert_eq!(g.decode_correlated_with_weight(&[1]).unwrap(), (1, 3.0));
    // PyMatching: decode_to_edges_array([0, 1]) == [[0, 1], [0, -1]]
    assert_eq!(
        g.decode_to_edges(&[1]).unwrap(),
        vec![(0, Some(1)), (0, None)]
    );
}

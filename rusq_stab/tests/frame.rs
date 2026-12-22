//! Deterministic frame-simulator tests against Stim and Qiskit.
//!
//! Fixtures come from `tests/data/gen_frame_fixtures.py`:
//! - `tableaus.json`: gate tableaus on which Stim and Qiskit already agree.
//! - `frames.json`: Stim FlipSimulator runs without frame randomization.

use rusq_stab::gates::{self, ALL_GATES, Gate, IS_UNITARY};
use rusq_stab::rng::Rng;
use rusq_stab::{Circuit, FrameSim};
use serde::Deserialize;
use std::collections::BTreeMap;

fn load<T: for<'de> Deserialize<'de>>(name: &str) -> T {
    let path = format!("{}/tests/data/{name}", env!("CARGO_MANIFEST_DIR"));
    serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap()
}

fn finish(failures: Vec<String>, total: usize) {
    if !failures.is_empty() {
        let shown: Vec<_> = failures.iter().take(15).cloned().collect();
        panic!(
            "{} of {total} cases failed:\n\n{}",
            failures.len(),
            shown.join("\n\n")
        );
    }
}

// ------------------------------------------------------------------ tableaus

#[derive(Deserialize)]
struct TableauCase {
    num_qubits: usize,
    images: Vec<String>,
    qiskit_native: bool,
}

#[test]
fn tableaus_match_stim_and_qiskit() {
    let cases: BTreeMap<String, TableauCase> = load("tableaus.json");
    let mut failures = Vec::new();
    for (name, case) in &cases {
        let g = Gate::from_name(name).unwrap();
        let ours: Vec<String> = gates::tableau(g)
            .unwrap_or(&[])
            .iter()
            .map(|s| s.to_string())
            .collect();
        if ours != case.images {
            failures.push(format!(
                "{name}: rusq {ours:?}, Stim/Qiskit {:?}",
                case.images
            ));
        }
        assert_eq!(case.images.len(), 2 * case.num_qubits);
    }
    // Every unitary gate except the Pauli-product ones has a tableau, and only those.
    for &g in ALL_GATES {
        let expected = g.has(IS_UNITARY) && !matches!(g, Gate::Spp | Gate::SppDag);
        if gates::tableau(g).is_some() != expected {
            failures.push(format!(
                "{}: tableau presence should be {expected}",
                g.name()
            ));
        }
        if expected && !cases.contains_key(g.name()) {
            failures.push(format!("{}: missing from the fixture", g.name()));
        }
    }
    let native = cases.values().filter(|c| c.qiskit_native).count();
    assert!(
        native >= 16,
        "fixture should check gates against Qiskit's own gates too"
    );
    finish(failures, cases.len());
}

/// Independent of any reference: a tableau must map the Pauli generators to
/// Hermitian Paulis with the same commutation relations (it is a Clifford).
#[test]
fn tableaus_preserve_commutation() {
    fn bits(p: &str) -> Vec<(bool, bool)> {
        p.bytes()
            .skip(1)
            .map(|c| (matches!(c, b'X' | b'Y'), matches!(c, b'Z' | b'Y')))
            .collect()
    }
    fn anticommute(a: &str, b: &str) -> bool {
        bits(a)
            .iter()
            .zip(bits(b))
            .fold(false, |acc, (&(ax, az), (bx, bz))| {
                acc ^ (ax & bz) ^ (az & bx)
            })
    }
    for &g in ALL_GATES {
        let Some(images) = gates::tableau(g) else {
            continue;
        };
        for (i, a) in images.iter().enumerate() {
            assert!(
                a.starts_with('+') || a.starts_with('-'),
                "{}: {a}",
                g.name()
            );
            assert!(
                bits(a).iter().any(|&(x, z)| x || z),
                "{}: image of a generator is identity",
                g.name()
            );
            for (j, b) in images.iter().enumerate() {
                // Generators X_k and Z_k (indices 2k and 2k+1) anticommute; all others commute.
                let expected = i / 2 == j / 2 && i != j;
                assert_eq!(
                    anticommute(a, b),
                    expected,
                    "{}: images {i} and {j}",
                    g.name()
                );
            }
        }
    }
}

#[test]
fn frame_matrix_is_the_unsigned_tableau() {
    // H swaps X and Z; CX: x1 ^= x0, z0 ^= z1.
    assert_eq!(gates::frame_matrix(Gate::H).unwrap()[..2], [0b10, 0b01]);
    let cx = gates::frame_matrix(Gate::Cx).unwrap();
    assert_eq!(cx, [0b0001, 0b1010, 0b0101, 0b1000]);
    assert!(gates::frame_matrix(Gate::M).is_none());
}

// ------------------------------------------------------------------ frames vs Stim

#[derive(Deserialize)]
struct FrameCase {
    name: String,
    text: String,
    num_qubits: usize,
    shots: Vec<FrameShot>,
}

#[derive(Deserialize)]
struct FrameShot {
    start: String,
    end: String,
    m: String,
    d: String,
    o: String,
}

fn pauli_char(x: bool, z: bool) -> char {
    match (x, z) {
        (false, false) => '_',
        (true, false) => 'X',
        (true, true) => 'Y',
        (false, true) => 'Z',
    }
}

/// Runs a fixture case without randomization and returns per shot (end frame, m, d, o).
fn run_case(case: &FrameCase) -> Result<Vec<[String; 4]>, String> {
    let c = Circuit::from_stim_str(&case.text).map_err(|e| e.to_string())?;
    let s = c.stats();
    let n = case.num_qubits.max(s.num_qubits as usize);
    let shots = case.shots.len();
    let mut sim = FrameSim::new(
        n,
        shots,
        s.num_measurements as usize,
        s.num_detectors as usize,
        s.num_observables as usize,
        Rng::new(0),
        false,
    );
    for (k, shot) in case.shots.iter().enumerate() {
        for (q, p) in shot.start.bytes().enumerate() {
            sim.set_frame(k, q, matches!(p, b'X' | b'Y'), matches!(p, b'Z' | b'Y'));
        }
    }
    sim.run(&c)?;
    let bit = |b: bool| if b { '1' } else { '0' };
    Ok((0..shots)
        .map(|k| {
            [
                (0..case.num_qubits)
                    .map(|q| {
                        let (x, z) = sim.frame(k, q);
                        pauli_char(x, z)
                    })
                    .collect(),
                (0..sim.num_measurements())
                    .map(|m| bit(sim.measurement(m, k)))
                    .collect(),
                (0..s.num_detectors as usize)
                    .map(|d| bit(sim.detector(d, k)))
                    .collect(),
                (0..s.num_observables as usize)
                    .map(|o| bit(sim.observable(o, k)))
                    .collect(),
            ]
        })
        .collect())
}

#[test]
fn frames_match_stim_bit_for_bit() {
    let cases: Vec<FrameCase> = load("frames.json");
    let mut failures = Vec::new();
    let mut shots = 0;
    for case in &cases {
        let got = match run_case(case) {
            Ok(g) => g,
            Err(e) => {
                failures.push(format!("[{}] failed to run: {e}", case.name));
                continue;
            }
        };
        for (shot, [end, m, d, o]) in case.shots.iter().zip(got) {
            shots += 1;
            if (&end, &m, &d, &o) != (&shot.end, &shot.m, &shot.d, &shot.o) {
                failures.push(format!(
                    "[{}] {:?}\n  start {}: rusq end={end} m={m} d={d} o={o}\n  {:>width$} stim end={} m={} d={} o={}",
                    case.name,
                    case.text,
                    shot.start,
                    "",
                    shot.end,
                    shot.m,
                    shot.d,
                    shot.o,
                    width = shot.start.len()
                ));
                break; // One shot per case is enough to diagnose.
            }
        }
    }
    assert!(shots > 10_000);
    finish(failures, cases.len());
}

#[test]
fn runs_reject_what_stim_rejects_at_sampling_time() {
    for text in [
        "M 0\nCX 0 rec[-1]",
        "M 0\nDETECTOR rec[-2]",
        "DETECTOR rec[-0]",
    ] {
        let c = Circuit::from_stim_str(text).unwrap();
        let mut sim = FrameSim::for_circuit(&c, 64, Rng::new(1)).unwrap();
        assert!(sim.run(&c).is_err(), "{text}");
    }
}

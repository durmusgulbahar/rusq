//! Tableau simulator tests against Stim and Qiskit (step 3).
//!
//! Fixtures come from `tests/data/gen_tableau_fixtures.py`:
//! - `references.json`: Stim's `reference_sample()` (exact, compared bit for bit).
//! - `expectations.json`: Pauli expectations after unitary circuits; Stim and Qiskit
//!   agree on every value before the file is written.
//! - `distributions.json`: exact outcome distributions from Qiskit, Stim samples of
//!   circuits with mid-circuit collapse, and Stim rates for noisy QEC circuits.

use rusq_stab::rng::Rng;
use rusq_stab::{Circuit, TableauSim, reference_sample, sample_measurements};
use serde::Deserialize;
use std::collections::HashMap;

fn load<T: for<'de> Deserialize<'de>>(name: &str) -> T {
    let path = format!("{}/tests/data/{name}", env!("CARGO_MANIFEST_DIR"));
    serde_json::from_str(&std::fs::read_to_string(&path).unwrap()).unwrap()
}

fn parse(name: &str, text: &str) -> Circuit {
    Circuit::from_stim_str(text).unwrap_or_else(|e| panic!("[{name}] {e}"))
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

fn bits(v: &[bool]) -> String {
    v.iter().map(|&b| if b { '1' } else { '0' }).collect()
}

/// (qubit, x, z) terms of a Pauli string like "X_Z", qubit 0 first.
fn terms(pauli: &str) -> Vec<(usize, bool, bool)> {
    pauli
        .bytes()
        .enumerate()
        .filter(|(_, c)| *c != b'_')
        .map(|(q, c)| (q, matches!(c, b'X' | b'Y'), matches!(c, b'Z' | b'Y')))
        .collect()
}

// ------------------------------------------------------------------ statistics

fn chi2_limit(df: usize) -> f64 {
    let df = df.max(1) as f64;
    df + 6.0 * (2.0 * df).sqrt() + 5.0
}

/// Goodness of fit against exact probabilities, pooling bins expected < 5 times.
fn chi2_exact(
    counts: &HashMap<String, u64>,
    exact: &HashMap<String, f64>,
    n: u64,
) -> Result<(f64, usize), String> {
    if let Some(k) = counts.keys().find(|k| !exact.contains_key(*k)) {
        return Err(format!("impossible outcome {k}"));
    }
    let (mut chi2, mut df, mut pe, mut po) = (0.0, 0usize, 0.0, 0.0);
    for (k, &p) in exact {
        let e = p * n as f64;
        let o = *counts.get(k).unwrap_or(&0) as f64;
        if e < 5.0 {
            pe += e;
            po += o;
        } else {
            chi2 += (o - e).powi(2) / e;
            df += 1;
        }
    }
    if pe > 0.0 {
        chi2 += (po - pe).powi(2) / pe;
        df += 1;
    }
    Ok((chi2, df.saturating_sub(1)))
}

/// Two-sample chi-square, pooling outcomes seen fewer than 10 times in total.
fn chi2_two_sample(
    a: &HashMap<String, u64>,
    na: u64,
    b: &HashMap<String, u64>,
    nb: u64,
) -> (f64, usize) {
    let (ka, kb) = (
        (nb as f64 / na as f64).sqrt(),
        (na as f64 / nb as f64).sqrt(),
    );
    let mut keys: Vec<&String> = a.keys().chain(b.keys()).collect();
    keys.sort();
    keys.dedup();
    let (mut chi2, mut df, mut pa, mut pb) = (0.0, 0usize, 0.0, 0.0);
    for k in keys {
        let (oa, ob) = (
            *a.get(k).unwrap_or(&0) as f64,
            *b.get(k).unwrap_or(&0) as f64,
        );
        if oa + ob < 10.0 {
            pa += oa;
            pb += ob;
        } else {
            chi2 += (oa * ka - ob * kb).powi(2) / (oa + ob);
            df += 1;
        }
    }
    if pa + pb > 0.0 {
        chi2 += (pa * ka - pb * kb).powi(2) / (pa + pb);
        df += 1;
    }
    (chi2, df.saturating_sub(1))
}

/// Outcome histogram of `sample_measurements` (reference sample XOR frame flips).
fn frame_histogram(c: &Circuit, shots: usize, seed: u64) -> HashMap<String, u64> {
    let s = sample_measurements(c, shots, seed).unwrap();
    assert!(s.num_measurements <= 64);
    let mut keys: HashMap<u64, u64> = HashMap::new();
    for shot in 0..shots {
        let key = (0..s.num_measurements).fold(0u64, |k, m| k | (s.get(shot, m) as u64) << m);
        *keys.entry(key).or_insert(0) += 1;
    }
    keys.into_iter()
        .map(|(k, n)| {
            (
                (0..s.num_measurements)
                    .map(|m| if k >> m & 1 == 1 { '1' } else { '0' })
                    .collect(),
                n,
            )
        })
        .collect()
}

/// Outcome histogram of independent tableau runs with random collapses.
fn tableau_histogram(c: &Circuit, shots: usize, seed: u64) -> HashMap<String, u64> {
    let n = c.stats().num_qubits as usize;
    let mut out = HashMap::new();
    for shot in 0..shots {
        let mut sim = TableauSim::new(n, Some(Rng::stream(seed, shot as u64)));
        sim.run(c).unwrap();
        *out.entry(bits(&sim.record)).or_insert(0) += 1;
    }
    out
}

// ------------------------------------------------------------------ reference samples

#[derive(Deserialize)]
struct RefCase {
    name: String,
    text: String,
    reference: String,
}

#[test]
fn reference_samples_match_stim_bit_for_bit() {
    let cases: Vec<RefCase> = load("references.json");
    let mut failures = Vec::new();
    for case in &cases {
        let c = parse(&case.name, &case.text);
        match reference_sample(&c) {
            Ok(r) if bits(&r) == case.reference => {}
            Ok(r) => failures.push(format!(
                "[{}]\n{}\n  rusq {}\n  stim {}",
                case.name,
                case.text.lines().take(12).collect::<Vec<_>>().join("\n"),
                bits(&r),
                case.reference
            )),
            Err(e) => failures.push(format!("[{}] error: {e}", case.name)),
        }
    }
    assert!(cases.len() > 400 && cases.iter().any(|c| c.name.starts_with("color_code")));
    finish(failures, cases.len());
}

#[test]
fn reference_samples_follow_the_zero_rule() {
    // Random results collapse to 0, and later measurements see the collapsed state.
    let cases = [
        ("H 0\nM 0 0\nMX 0", "000"),
        ("H 0\nM !0", "1"),
        ("RX 0\nMX 0\nMY 0\nMY 0\nMX 0", "0000"),
        // Bell pair: second result is correlated with the forced first one.
        ("H 0\nCX 0 1\nX 1\nM 0 1", "01"),
        ("H 0\nCX 0 1\nX 1\nM 1 0", "01"),
        // Resets give the +1 eigenstate whatever came before.
        ("X 0\nR 0\nM 0\nH 0\nRX 0\nMX 0\nRY 0\nMY 0", "000"),
        ("X 0\nMR 0\nM 0", "10"),
        ("MPAD 1 0 1", "101"),
        ("MPP X0*X1 Z0*Z1 Y0*Y1", "001"), // XX=+1 forced, ZZ deterministic +1, YY = -XX*ZZ.
    ];
    for (text, expected) in cases {
        let r = reference_sample(&parse(text, text)).unwrap();
        assert_eq!(bits(&r), expected, "{text}");
    }
}

#[test]
fn anti_hermitian_products_are_rejected_before_running() {
    for text in ["MPP X0*Z0", "MPP Z0 Y1*X1", "SPP X0*Y0", "MPP !Z0*X0*X1"] {
        let c = parse(text, text);
        let issues = c.check();
        assert_eq!(issues.len(), 1, "{text}: {issues:?}");
        assert!(
            issues[0].message.contains("anti-Hermitian"),
            "{text}: {}",
            issues[0].message
        );
        assert!(reference_sample(&c).is_err());
    }
    for text in ["MPP X0*X0", "MPP Y0*Y0*Z0", "MPP X0*Z0*Z0*X0", "SPP Z0*Z0"] {
        assert!(parse(text, text).check().is_empty(), "{text}");
    }
}

// ------------------------------------------------------------------ states (Stim + Qiskit)

#[derive(Deserialize)]
struct ExpCase {
    name: String,
    text: String,
    num_qubits: usize,
    values: Vec<(String, i8)>,
}

#[test]
fn states_match_stim_and_qiskit_expectations() {
    let cases: Vec<ExpCase> = load("expectations.json");
    let mut failures = Vec::new();
    let mut total = 0;
    for case in &cases {
        let c = parse(&case.name, &case.text);
        let mut sim = TableauSim::new(case.num_qubits, None);
        sim.run(&c).unwrap();
        for (pauli, expected) in &case.values {
            total += 1;
            let got = sim.expectation(&terms(pauli));
            if got != *expected {
                failures.push(format!(
                    "[{}] <{pauli}>: rusq {got}, Stim/Qiskit {expected}\n{}",
                    case.name, case.text
                ));
            }
        }
    }
    assert!(total > 6000);
    finish(failures, total);
}

#[test]
fn every_state_is_pure_and_its_tableau_stays_symplectic() {
    // For a pure n-qubit stabilizer state, exactly 2^n of the 4^n Pauli strings
    // have expectation +-1. Check on small states made with random collapses too.
    let cases: Vec<ExpCase> = load("expectations.json");
    let refs: Vec<RefCase> = load("references.json");
    let texts = cases
        .iter()
        .filter(|c| c.num_qubits <= 4)
        .map(|c| (c.name.as_str(), c.text.as_str()))
        .chain(
            refs.iter()
                .filter(|c| c.name.starts_with("random"))
                .map(|c| (c.name.as_str(), c.text.as_str())),
        );
    let mut checked = 0;
    for (name, text) in texts {
        let c = parse(name, text);
        let n = c.stats().num_qubits as usize;
        if n == 0 || n > 4 {
            continue;
        }
        for seed in [0, 1] {
            let rng = (seed == 1).then(|| Rng::new(99));
            let mut sim = TableauSim::new(n, rng);
            sim.run(&c).unwrap();
            let mut nonzero = 0;
            for code in 0..4usize.pow(n as u32) {
                let p: Vec<_> = (0..n)
                    .map(|q| {
                        let d = code / 4usize.pow(q as u32) % 4;
                        (q, d == 1 || d == 2, d == 2 || d == 3)
                    })
                    .filter(|t| t.1 || t.2)
                    .collect();
                nonzero += (sim.expectation(&p) != 0) as usize;
            }
            assert_eq!(
                nonzero,
                1 << n,
                "[{name}] seed {seed}: not a pure stabilizer state"
            );
            checked += 1;
        }
    }
    assert!(checked > 300, "{checked}");
}

// ------------------------------------------------------------------ distributions

#[derive(Deserialize)]
struct ExactCase {
    name: String,
    text: String,
    exact: HashMap<String, f64>,
}

#[derive(Deserialize)]
struct SampledCase {
    name: String,
    text: String,
    shots: u64,
    counts: HashMap<String, u64>,
}

#[derive(Deserialize)]
struct NoisyCase {
    name: String,
    text: String,
    shots: u64,
    ones: Vec<u64>,
}

#[derive(Deserialize)]
struct Distributions {
    exact: Vec<ExactCase>,
    stim_sampled: Vec<SampledCase>,
    stim_noisy: Vec<NoisyCase>,
}

#[test]
fn final_measurements_match_qiskit_exact_distributions() {
    let d: Distributions = load("distributions.json");
    let mut failures = Vec::new();
    for case in &d.exact {
        let c = parse(&case.name, &case.text);
        for (method, hist, shots) in [
            ("frames", frame_histogram(&c, 100_000, 1), 100_000u64),
            ("tableau", tableau_histogram(&c, 5_000, 2), 5_000u64),
        ] {
            match chi2_exact(&hist, &case.exact, shots) {
                Ok((chi2, df)) if chi2 <= chi2_limit(df) => {}
                Ok((chi2, df)) => failures.push(format!(
                    "[{}] {method}: chi2 {chi2:.1} > limit for df {df}",
                    case.name
                )),
                Err(e) => failures.push(format!("[{}] {method}: {e}", case.name)),
            }
        }
    }
    finish(failures, 2 * d.exact.len());
}

#[test]
fn mid_circuit_collapse_matches_stim_samples() {
    let d: Distributions = load("distributions.json");
    let mut failures = Vec::new();
    for case in &d.stim_sampled {
        let c = parse(&case.name, &case.text);
        for (method, hist, shots) in [
            ("frames", frame_histogram(&c, 100_000, 3), 100_000u64),
            ("tableau", tableau_histogram(&c, 5_000, 4), 5_000u64),
        ] {
            // Outcomes Stim never produced in 100k shots must be essentially impossible.
            let (chi2, df) = chi2_two_sample(&hist, shots, &case.counts, case.shots);
            if chi2 > chi2_limit(df) {
                failures.push(format!(
                    "[{}] {method}: chi2 {chi2:.1} > limit for df {df}\n{}",
                    case.name, case.text
                ));
            }
        }
    }
    finish(failures, 2 * d.stim_sampled.len());
}

#[test]
fn noisy_measurement_rates_match_stim() {
    let d: Distributions = load("distributions.json");
    let shots = 200_000;
    let mut worst = 0.0f64;
    let mut failures = Vec::new();
    for case in &d.stim_noisy {
        let c = parse(&case.name, &case.text);
        let s = sample_measurements(&c, shots, 5).unwrap();
        assert_eq!(s.num_measurements, case.ones.len());
        for (m, &stim_ones) in case.ones.iter().enumerate() {
            // Two-proportion z-test.
            let (a, b) = (
                s.count(m) as f64 / shots as f64,
                stim_ones as f64 / case.shots as f64,
            );
            let p = (a * shots as f64 + b * case.shots as f64) / (shots as u64 + case.shots) as f64;
            let se = (p * (1.0 - p) * (1.0 / shots as f64 + 1.0 / case.shots as f64)).sqrt();
            let z = if se > 0.0 {
                (a - b) / se
            } else if a == b {
                0.0
            } else {
                f64::INFINITY
            };
            worst = worst.max(z.abs());
            if z.abs() > 5.5 {
                failures.push(format!(
                    "[{}] measurement {m}: rusq {a:.4}, stim {b:.4}, z {z:.1}",
                    case.name
                ));
            }
        }
    }
    println!("worst |z| = {worst:.2}");
    finish(failures, d.stim_noisy.len());
}

#[test]
fn sampling_is_reproducible_and_noiseless_sampling_is_the_reference() {
    let text = "R 0 1 2\nH 0\nCX 0 1\nM 0 1\nX_ERROR(0.2) 2\nMR 2\nM 2";
    let c = parse(text, text);
    let a = sample_measurements(&c, 3000, 11).unwrap();
    let b = sample_measurements(&c, 3000, 11).unwrap();
    for m in 0..a.num_measurements {
        for shot in 0..3000 {
            assert_eq!(a.get(shot, m), b.get(shot, m));
        }
    }
    // The Bell pair results agree in every shot; the reset result is 0.
    for shot in 0..3000 {
        assert_eq!(a.get(shot, 0), a.get(shot, 1));
        assert!(!a.get(shot, 3));
    }
    // Deterministic noiseless circuits always give the reference sample.
    let text = "X 0\nCX 0 1\nM 0 1 2\nMPP X0*X0 Z1";
    let c = parse(text, text);
    let r = reference_sample(&c).unwrap();
    let s = sample_measurements(&c, 2000, 0).unwrap();
    for (m, &bit) in r.iter().enumerate() {
        assert_eq!(s.count(m), if bit { 2000 } else { 0 });
    }
}

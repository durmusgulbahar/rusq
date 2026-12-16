//! Detection-event statistics of QEC circuits against two independent references:
//! - exact probabilities from Stim's detector error model (no sampling noise), and
//! - samples from Qiskit Aer's stabilizer simulator.
//!
//! The generator (`tests/data/gen_detector_fixtures.py`) has already checked that
//! the two references agree with each other.

use rusq_stab::{Circuit, DetectorSamples, sample_detectors};
use serde::Deserialize;
use std::collections::HashMap;

#[derive(Deserialize)]
struct Case {
    name: String,
    text: String,
    detectors: Vec<f64>,
    observables: Vec<f64>,
    pairs: Vec<(usize, usize, f64)>,
    joint: Option<HashMap<String, f64>>,
    aer: Option<Aer>,
}

#[derive(Deserialize)]
struct Aer {
    shots: u64,
    counts: HashMap<String, u64>,
}

fn load() -> Vec<Case> {
    let path = format!("{}/tests/data/detectors.json", env!("CARGO_MANIFEST_DIR"));
    serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
}

const SHOTS: usize = 200_000;

/// z-score of `count` successes in `n` trials against probability `p`.
fn z(count: u64, n: u64, p: f64) -> f64 {
    let sd = (n as f64 * p * (1.0 - p)).sqrt();
    if sd == 0.0 {
        return if count as f64 == n as f64 * p {
            0.0
        } else {
            f64::INFINITY
        };
    }
    (count as f64 - n as f64 * p) / sd
}

/// Outcome of each shot as a string of bits: detectors, then observables.
fn joint_counts(s: &DetectorSamples) -> HashMap<String, u64> {
    let mut counts = HashMap::new();
    for shot in 0..s.shots {
        let key: String = (0..s.num_detectors)
            .map(|d| s.detector(shot, d))
            .chain((0..s.num_observables).map(|k| s.observable(shot, k)))
            .map(|b| if b { '1' } else { '0' })
            .collect();
        *counts.entry(key).or_insert(0) += 1;
    }
    counts
}

/// Chi-square bound: mean df, standard deviation sqrt(2 df); allow 6 standard deviations.
fn chi2_limit(df: usize) -> f64 {
    let df = df.max(1) as f64;
    df + 6.0 * (2.0 * df).sqrt() + 5.0
}

/// Goodness of fit against exact probabilities. Outcomes expected fewer than 5
/// times are pooled into one bin so the chi-square approximation holds.
fn chi2_exact(
    counts: &HashMap<String, u64>,
    exact: &HashMap<String, f64>,
    n: u64,
) -> Result<(f64, usize), String> {
    for k in counts.keys() {
        if !exact.contains_key(k) {
            return Err(format!("impossible outcome {k}"));
        }
    }
    let (mut chi2, mut df) = (0.0, 0usize);
    let (mut pooled_e, mut pooled_o) = (0.0, 0.0);
    for (k, &p) in exact {
        let e = p * n as f64;
        let o = *counts.get(k).unwrap_or(&0) as f64;
        if e < 5.0 {
            pooled_e += e;
            pooled_o += o;
        } else {
            chi2 += (o - e).powi(2) / e;
            df += 1;
        }
    }
    if pooled_e > 0.0 {
        chi2 += (pooled_o - pooled_e).powi(2) / pooled_e;
        df += 1;
    }
    Ok((chi2, df.saturating_sub(1)))
}

/// Two-sample chi-square (are both histograms from the same distribution?).
/// Outcomes seen fewer than 10 times in total are pooled.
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
    let (mut chi2, mut df) = (0.0, 0usize);
    let (mut pa, mut pb) = (0.0, 0.0);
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

fn sample(case: &Case, seed: u64) -> DetectorSamples {
    let c = Circuit::from_stim_str(&case.text).unwrap_or_else(|e| panic!("[{}] {e}", case.name));
    let s = sample_detectors(&c, SHOTS, seed).unwrap_or_else(|e| panic!("[{}] {e}", case.name));
    assert_eq!(s.num_detectors, case.detectors.len(), "[{}]", case.name);
    assert_eq!(s.num_observables, case.observables.len(), "[{}]", case.name);
    s
}

// ------------------------------------------------------------------ vs exact DEM

#[test]
fn marginals_and_pairs_match_exact_dem_probabilities() {
    let mut failures = Vec::new();
    let (mut sum_z2, mut tests) = (0.0, 0usize);
    for (i, case) in load().iter().enumerate() {
        let s = sample(case, 1000 + i as u64);
        let n = SHOTS as u64;
        let mut check = |what: String, count: u64, p: f64| {
            let zz = z(count, n, p);
            sum_z2 += zz * zz;
            tests += 1;
            if zz.abs() > 6.0 {
                failures.push(format!(
                    "[{}] {what}: {count}/{n}, exact p={p:.6}, z={zz:.1}",
                    case.name
                ));
            }
        };
        for (d, &p) in case.detectors.iter().enumerate() {
            check(format!("detector {d}"), s.detector_count(d), p);
        }
        for (k, &p) in case.observables.iter().enumerate() {
            check(format!("observable {k}"), s.observable_count(k), p);
        }
        for &(a, b, p) in &case.pairs {
            check(format!("D{a} xor D{b}"), s.parity_count(&[a, b], &[]), p);
        }
    }
    // Small systematic biases hide from single tests but not from the average z^2 (should be ~1).
    let mean = sum_z2 / tests as f64;
    let sd = (2.0 / tests as f64).sqrt();
    assert!(
        failures.is_empty(),
        "{} failures:\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert!(
        (mean - 1.0).abs() < 6.0 * sd,
        "mean z^2 = {mean:.3} over {tests} tests (sd {sd:.3})"
    );
    println!("{tests} probability tests, mean z^2 = {mean:.3}");
}

#[test]
fn joint_distributions_match_exact_dem() {
    let mut checked = 0;
    for (i, case) in load().iter().enumerate() {
        let Some(exact) = &case.joint else { continue };
        let s = sample(case, 2000 + i as u64);
        let counts = joint_counts(&s);
        let (chi2, df) = chi2_exact(&counts, exact, SHOTS as u64)
            .unwrap_or_else(|e| panic!("[{}] {e}", case.name));
        assert!(
            chi2 < chi2_limit(df),
            "[{}] chi2={chi2:.1}, df={df}",
            case.name
        );
        println!("[{}] joint chi2={chi2:.1}, df={df}", case.name);
        checked += 1;
    }
    assert!(checked >= 6);
}

// ------------------------------------------------------------------ vs Qiskit Aer

#[test]
fn distributions_match_qiskit_aer() {
    let mut checked = 0;
    for (i, case) in load().iter().enumerate() {
        let Some(aer) = &case.aer else { continue };
        let s = sample(case, 3000 + i as u64);
        let counts = joint_counts(&s);
        let (chi2, df) = chi2_two_sample(&counts, SHOTS as u64, &aer.counts, aer.shots);
        assert!(
            chi2 < chi2_limit(df),
            "[{}] two-sample chi2={chi2:.1}, df={df}",
            case.name
        );

        // Marginals: two-proportion z-test.
        let nbits = case.detectors.len() + case.observables.len();
        for bit in 0..nbits {
            let ours = counts
                .iter()
                .filter(|(k, _)| k.as_bytes()[bit] == b'1')
                .map(|(_, c)| c)
                .sum::<u64>();
            let theirs = aer
                .counts
                .iter()
                .filter(|(k, _)| k.as_bytes()[bit] == b'1')
                .map(|(_, c)| c)
                .sum::<u64>();
            let (p1, p2) = (ours as f64 / SHOTS as f64, theirs as f64 / aer.shots as f64);
            let p = (ours + theirs) as f64 / (SHOTS as u64 + aer.shots) as f64;
            let sd = (p * (1.0 - p) * (1.0 / SHOTS as f64 + 1.0 / aer.shots as f64)).sqrt();
            assert!(
                (p1 - p2).abs() <= 6.0 * sd + 1e-12,
                "[{}] bit {bit}: rusq {p1:.5} vs Aer {p2:.5}",
                case.name
            );
        }
        println!("[{}] vs Aer: two-sample chi2={chi2:.1}, df={df}", case.name);
        checked += 1;
    }
    assert!(checked >= 3);
}

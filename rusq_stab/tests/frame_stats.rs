//! Statistical tests of the frame simulator's randomness: noise channels,
//! measurement noise, frame randomization and the RNG. Expected distributions
//! are computed analytically here, not taken from another simulator.
//!
//! All seeds are fixed, so the tests are deterministic. The bounds are loose
//! enough for any correct implementation and tight enough to catch wrong
//! probabilities or orderings (see the chi-square helper).

use rusq_stab::rng::Rng;
use rusq_stab::{
    BATCH_SHOTS, Circuit, FrameSim, sample_detectors, sample_detectors_parallel,
    sample_detectors_range,
};
use std::collections::HashMap;

/// Pearson chi-square test of observed counts against exact probabilities.
/// Fails if an impossible outcome occurs or the statistic is far above its
/// degrees of freedom (mean df, standard deviation sqrt(2 df)).
fn assert_distribution(label: &str, counts: &HashMap<String, u64>, expected: &[(&str, f64)]) {
    let n: u64 = counts.values().sum();
    let total_p: f64 = expected.iter().map(|e| e.1).sum();
    assert!(
        (total_p - 1.0).abs() < 1e-9,
        "{label}: expected probabilities sum to {total_p}"
    );
    for key in counts.keys() {
        assert!(
            expected.iter().any(|(k, p)| k == key && *p > 0.0),
            "{label}: impossible outcome {key} seen {} times",
            counts[key]
        );
    }
    let mut chi2 = 0.0;
    let mut df = 0usize;
    for &(key, p) in expected.iter().filter(|e| e.1 > 0.0) {
        let e = p * n as f64;
        let o = *counts.get(key).unwrap_or(&0) as f64;
        chi2 += (o - e) * (o - e) / e;
        df += 1;
    }
    let df = (df - 1).max(1) as f64;
    let limit = df + 6.0 * (2.0 * df).sqrt() + 5.0;
    assert!(
        chi2 < limit,
        "{label}: chi2={chi2:.1} > {limit:.1} (df={df})\ncounts={counts:?}\nexpected={expected:?}"
    );
}

fn pauli_char(x: bool, z: bool) -> char {
    ['_', 'X', 'Z', 'Y'][x as usize + 2 * z as usize]
}

/// Runs `text` from an all-identity frame (no randomization) and counts the
/// outcomes: final frames of `qubits`, then the measurement flips.
fn outcomes(text: &str, qubits: usize, shots: usize, seed: u64) -> HashMap<String, u64> {
    let c = Circuit::from_stim_str(text).unwrap();
    let s = c.stats();
    let mut sim = FrameSim::new(
        qubits.max(s.num_qubits as usize),
        shots,
        s.num_measurements as usize,
        s.num_detectors as usize,
        s.num_observables as usize,
        Rng::new(seed),
        false,
    );
    sim.run(&c).unwrap();
    let mut counts = HashMap::new();
    for shot in 0..shots {
        let mut key: String = (0..qubits)
            .map(|q| {
                let (x, z) = sim.frame(shot, q);
                pauli_char(x, z)
            })
            .collect();
        for m in 0..sim.num_measurements() {
            key.push(if sim.measurement(m, shot) { '1' } else { '0' });
        }
        *counts.entry(key).or_insert(0) += 1;
    }
    counts
}

const N: usize = 400_000;

// ------------------------------------------------------------------ RNG

#[test]
fn rng_hits_have_the_right_rate_and_spread() {
    let mut rng = Rng::new(42);
    for &(p, n) in &[
        (0.5, 1_000_000),
        (0.01, 10_000_000),
        (1e-4, 50_000_000),
        (0.999, 100_000),
        (0.3, 1),
    ] {
        let mut hits = 0u64;
        let mut bins = [0u64; 50];
        let mut last = None;
        rng.for_each_hit(p, n, |k| {
            assert!(k < n, "hit {k} out of range");
            assert!(last.is_none_or(|l| k > l), "hits must be increasing");
            last = Some(k);
            hits += 1;
            bins[k * 50 / n] += 1;
        });
        let mean = p * n as f64;
        let sd = (n as f64 * p * (1.0 - p)).sqrt();
        assert!(
            (hits as f64 - mean).abs() <= 6.0 * sd + 1.0,
            "p={p} n={n}: {hits} hits, expected {mean}"
        );
        if n >= 1_000_000 {
            let counts: HashMap<String, u64> = bins
                .iter()
                .enumerate()
                .map(|(i, &c)| (i.to_string(), c))
                .collect();
            let names: Vec<String> = (0..50).map(|i| i.to_string()).collect();
            let expected: Vec<(&str, f64)> = names.iter().map(|s| (s.as_str(), 0.02)).collect();
            assert_distribution(&format!("hit positions p={p}"), &counts, &expected);
        }
    }
    let mut none = 0;
    rng.for_each_hit(0.0, 1000, |_| none += 1);
    rng.for_each_hit(-1.0, 1000, |_| none += 1);
    assert_eq!(none, 0);
    let mut all = 0;
    rng.for_each_hit(1.0, 1000, |_| all += 1);
    assert_eq!(all, 1000);
}

#[test]
fn rng_is_reproducible_and_streams_differ() {
    let a: Vec<u64> = (0..5)
        .map({
            let mut r = Rng::new(7);
            move |_| r.next_u64()
        })
        .collect();
    let mut r = Rng::new(7);
    assert_eq!(a, (0..5).map(|_| r.next_u64()).collect::<Vec<_>>());
    // Fixed values: the generator must never change silently (seeds must stay reproducible).
    let mut r = Rng::new(0);
    assert_eq!(r.next_u64(), 0x99EC_5F36_CB75_F2B4);
    let mut s0 = Rng::stream(1, 0);
    let mut s1 = Rng::stream(1, 1);
    assert_ne!(s0.next_u64(), s1.next_u64());
    let mut f = Rng::new(3);
    for _ in 0..100_000 {
        let u = f.next_f64();
        assert!((0.0..1.0).contains(&u));
    }
}

// ------------------------------------------------------------------ noise channels

#[test]
fn single_qubit_channels() {
    let p = 0.3;
    assert_distribution(
        "X_ERROR",
        &outcomes("X_ERROR(0.3) 0", 1, N, 1),
        &[("_", 1.0 - p), ("X", p)],
    );
    assert_distribution(
        "Y_ERROR",
        &outcomes("Y_ERROR(0.3) 0", 1, N, 2),
        &[("_", 1.0 - p), ("Y", p)],
    );
    assert_distribution(
        "Z_ERROR",
        &outcomes("Z_ERROR(0.3) 0", 1, N, 3),
        &[("_", 1.0 - p), ("Z", p)],
    );
    assert_distribution(
        "DEPOLARIZE1",
        &outcomes("DEPOLARIZE1(0.3) 0", 1, N, 4),
        &[("_", 0.7), ("X", 0.1), ("Y", 0.1), ("Z", 0.1)],
    );
    assert_distribution(
        "PAULI_CHANNEL_1",
        &outcomes("PAULI_CHANNEL_1(0.1, 0.2, 0.3) 0", 1, N, 5),
        &[("_", 0.4), ("X", 0.1), ("Y", 0.2), ("Z", 0.3)],
    );
    assert_distribution(
        "I_ERROR",
        &outcomes("I_ERROR(0.5) 0", 1, 1000, 6),
        &[("_", 1.0)],
    );
}

#[test]
fn channels_act_independently_on_each_target() {
    // Two targets of one instruction: the joint distribution is a product.
    let counts = outcomes("X_ERROR(0.25) 0 1", 2, N, 7);
    let expected = [
        ("__", 0.5625),
        ("X_", 0.1875),
        ("_X", 0.1875),
        ("XX", 0.0625),
    ];
    assert_distribution("X_ERROR on two targets", &counts, &expected);
}

#[test]
fn two_qubit_channels() {
    let paulis = ['_', 'X', 'Y', 'Z'];
    let key = |k: usize| format!("{}{}", paulis[k / 4], paulis[k % 4]);

    let mut expected: Vec<(String, f64)> = (1..16).map(|k| (key(k), 0.45 / 15.0)).collect();
    expected.push(("__".into(), 0.55));
    let e: Vec<(&str, f64)> = expected.iter().map(|(k, p)| (k.as_str(), *p)).collect();
    assert_distribution(
        "DEPOLARIZE2",
        &outcomes("DEPOLARIZE2(0.45) 0 1", 2, N, 8),
        &e,
    );

    // Distinct probabilities catch any mix-up of the 15 Paulis (order IX, IY, IZ, XI, ..., ZZ).
    let probs: Vec<f64> = (1..16).map(|k| 0.005 * k as f64).collect(); // sum 0.6
    let args: Vec<String> = probs.iter().map(|p| p.to_string()).collect();
    let text = format!("PAULI_CHANNEL_2({}) 0 1", args.join(", "));
    let mut expected: Vec<(String, f64)> = (1..16).map(|k| (key(k), probs[k - 1])).collect();
    expected.push(("__".into(), 0.4));
    let e: Vec<(&str, f64)> = expected.iter().map(|(k, p)| (k.as_str(), *p)).collect();
    assert_distribution("PAULI_CHANNEL_2", &outcomes(&text, 2, N, 9), &e);
}

#[test]
fn correlated_error_chains() {
    let text = "E(0.2) X0\nELSE_CORRELATED_ERROR(0.3) X1\nELSE_CORRELATED_ERROR(0.5) Z2 Y0";
    // At most one error of the chain happens: 0.2, 0.8*0.3, 0.8*0.7*0.5, rest none.
    let expected = [("X__", 0.2), ("_X_", 0.24), ("Y_Z", 0.28), ("___", 0.28)];
    assert_distribution("E/ELSE chain", &outcomes(text, 3, N, 10), &expected);

    // A new E starts a new chain.
    let text = "E(0.5) X0\nE(0.5) X1\nELSE_CORRELATED_ERROR(1) X2";
    let expected = [("X_X", 0.25), ("XX_", 0.25), ("_X_", 0.25), ("__X", 0.25)];
    assert_distribution("E restarts the chain", &outcomes(text, 3, N, 11), &expected);

    // PAULI_CHANNEL_1 between E and ELSE does not disturb the chain (as in Stim).
    let text = "E(1) X0\nPAULI_CHANNEL_1(0, 0, 0.5) 1\nELSE_CORRELATED_ERROR(1) X2";
    let expected = [("X__", 0.5), ("XZ_", 0.5)];
    assert_distribution(
        "chain survives PAULI_CHANNEL_1",
        &outcomes(text, 3, N, 12),
        &expected,
    );
}

#[test]
fn heralded_channels() {
    // HERALDED_ERASE(p): herald with probability p, then a uniformly random Pauli.
    let expected = [
        ("_1", 0.1),
        ("X1", 0.1),
        ("Y1", 0.1),
        ("Z1", 0.1),
        ("_0", 0.6),
    ];
    assert_distribution(
        "HERALDED_ERASE",
        &outcomes("HERALDED_ERASE(0.4) 0", 1, N, 13),
        &expected,
    );

    let text = "HERALDED_PAULI_CHANNEL_1(0.1, 0.15, 0.2, 0.25) 0";
    let expected = [
        ("_1", 0.1),
        ("X1", 0.15),
        ("Y1", 0.2),
        ("Z1", 0.25),
        ("_0", 0.3),
    ];
    assert_distribution(
        "HERALDED_PAULI_CHANNEL_1",
        &outcomes(text, 1, N, 14),
        &expected,
    );

    // Heralds of several targets are separate results, in target order.
    let counts = outcomes("HERALDED_PAULI_CHANNEL_1(0, 0.5, 0, 0) 0 1", 2, N, 15);
    let expected = [
        ("__00", 0.25),
        ("X_10", 0.25),
        ("_X01", 0.25),
        ("XX11", 0.25),
    ];
    assert_distribution("heralds per target", &counts, &expected);
}

#[test]
fn measurement_noise() {
    for (text, p) in [
        ("M(0.2) 0", 0.2),
        ("MX(0.05) 0", 0.05),
        ("MPP(0.3) X0*Z1", 0.3),
        ("MZZ(0.1) 0 1", 0.1),
    ] {
        let counts = outcomes(text, 0, N, 16);
        assert_distribution(text, &counts, &[("0", 1.0 - p), ("1", p)]);
    }
    let counts = outcomes("MPAD(0.25) 0 1", 0, N, 17);
    let e = [
        ("00", 0.5625),
        ("10", 0.1875),
        ("01", 0.1875),
        ("11", 0.0625),
    ];
    assert_distribution("MPAD noise", &counts, &e);
    // MR(p) flips the result, not the reset state.
    let counts = outcomes("MR(0.2) 0\nM 0", 0, N, 18);
    assert_distribution("MR noise", &counts, &[("00", 0.8), ("10", 0.2)]);
}

// ------------------------------------------------------------------ frame randomization

/// Measurement flip rates with randomization on, for deterministic and random measurements.
fn flip_rates(text: &str, shots: usize, seed: u64) -> Vec<f64> {
    let c = Circuit::from_stim_str(text).unwrap();
    let s = c.stats();
    let mut sim = FrameSim::new(
        s.num_qubits as usize,
        shots,
        s.num_measurements as usize,
        0,
        0,
        Rng::new(seed),
        true,
    );
    sim.run(&c).unwrap();
    (0..sim.num_measurements())
        .map(|m| (0..shots).filter(|&k| sim.measurement(m, k)).count() as f64 / shots as f64)
        .collect()
}

#[test]
fn randomization_makes_random_measurements_random_and_keeps_deterministic_ones() {
    let near = |a: f64, b: f64| (a - b).abs() < 0.01;
    // Deterministic measurements never flip without noise.
    for text in [
        "M 0",
        "R 0\nM 0",
        "RX 0\nMX 0",
        "RY 0\nMY 0",
        "H 0\nMX 0",
        "R 0 1\nH 0\nCX 0 1\nMPP X0*X1 Z0*Z1\nMXX 0 1\nMZZ 0 1\nMYY 0 1",
        "MR 0\nM 0",
        "RX 0\nMRX 0\nMX 0",
        "RY 0\nMRY 0\nMY 0",
        "RX 0\nSPP X0\nMX 0",
    ] {
        for (k, r) in flip_rates(text, 100_000, 19).iter().enumerate() {
            assert_eq!(*r, 0.0, "{text:?}: deterministic measurement {k} flipped");
        }
    }
    // Random measurements flip half the time.
    for text in [
        "RX 0\nM 0",
        "R 0\nMX 0",
        "R 0\nMY 0",
        "RY 0\nM 0",
        "M 0\nMX 0",
        "MPP X0*Z1",
        "MXX 0 1",
        "SPP Y0\nM 0",
    ] {
        let rates = flip_rates(text, 100_000, 20);
        assert!(
            near(*rates.last().unwrap(), 0.5),
            "{text:?}: rates {rates:?}"
        );
    }
}

#[test]
fn randomization_keeps_correlations() {
    // Bell pair: each half random, but the two results always agree.
    let c = Circuit::from_stim_str("R 0 1\nH 0\nCX 0 1\nM 0 1\nDETECTOR rec[-1] rec[-2]").unwrap();
    let mut sim = FrameSim::new(2, 50_000, 2, 1, 0, Rng::new(21), true);
    sim.run(&c).unwrap();
    let ones = (0..50_000).filter(|&k| sim.measurement(0, k)).count();
    assert!((ones as f64 / 50_000.0 - 0.5).abs() < 0.01);
    for k in 0..50_000 {
        assert_eq!(sim.measurement(0, k), sim.measurement(1, k));
        assert!(!sim.detector(0, k));
    }
}

// ------------------------------------------------------------------ sample_detectors

#[test]
fn sample_detectors_batches_and_seeds() {
    let c = Circuit::from_stim_str(
        "X_ERROR(0.1) 0\nM 0\nDETECTOR rec[-1]\nOBSERVABLE_INCLUDE(0) rec[-1]",
    )
    .unwrap();
    for shots in [1, 63, 64, 1000, 1024, 1025, 3000, 5000] {
        let a = sample_detectors(&c, shots, 5).unwrap();
        let b = sample_detectors(&c, shots, 5).unwrap();
        assert_eq!(a.shots, shots);
        for k in 0..shots {
            assert_eq!(
                a.detector(k, 0),
                b.detector(k, 0),
                "same seed, same samples"
            );
            assert_eq!(a.detector(k, 0), a.observable(k, 0));
        }
        assert!(
            a.detector_count(0) <= shots as u64,
            "bits past the last shot must be zero"
        );
    }
    // Prefix property: the first batches don't depend on the total number of shots.
    let small = sample_detectors(&c, 2048, 9).unwrap();
    let big = sample_detectors(&c, 10_000, 9).unwrap();
    assert!((0..2048).all(|k| small.detector(k, 0) == big.detector(k, 0)));
    // Different seeds give different samples; batches are not copies of each other.
    let other = sample_detectors(&c, 10_000, 10).unwrap();
    assert!((0..10_000).any(|k| big.detector(k, 0) != other.detector(k, 0)));
    assert!((0..1024).any(|k| big.detector(k, 0) != big.detector(k + 1024, 0)));
    let rate = big.detector_count(0) as f64 / 10_000.0;
    assert!((rate - 0.1).abs() < 0.02, "rate {rate}");
}

#[test]
fn range_and_parallel_sampling_match_the_full_run() {
    // Two detectors and two observables, so rows of different kinds can't be mixed up.
    let c = Circuit::from_stim_str(
        "X_ERROR(0.3) 0 1\nM 0 1\nDETECTOR rec[-2]\nDETECTOR rec[-1]\n\
         OBSERVABLE_INCLUDE(0) rec[-1]\nOBSERVABLE_INCLUDE(1) rec[-2] rec[-1]",
    )
    .unwrap();
    for shots in [
        0,
        1,
        64,
        1023,
        1024,
        1025,
        4 * BATCH_SHOTS + 100,
        9 * BATCH_SHOTS,
    ] {
        let full = sample_detectors(&c, shots, 3).unwrap();
        for threads in [1, 2, 3, 4, 5, 16] {
            assert!(sample_detectors_parallel(&c, shots, 3, threads).unwrap() == full);
        }
        for start in (0..shots).step_by(BATCH_SHOTS) {
            // A range may end at a batch boundary or at the end of the run.
            for end in [start + BATCH_SHOTS, start + 2 * BATCH_SHOTS, shots] {
                let end = end.min(shots);
                let part = sample_detectors_range(&c, start..end, 3).unwrap();
                assert_eq!(part.shots, end - start);
                for k in 0..end - start {
                    for d in 0..2 {
                        assert_eq!(part.detector(k, d), full.detector(start + k, d));
                        assert_eq!(part.observable(k, d), full.observable(start + k, d));
                    }
                }
                assert!(part.detector_count(0) <= (end - start) as u64);
            }
        }
    }
}

#[test]
#[should_panic(expected = "batch boundary")]
fn range_sampling_must_start_at_a_batch() {
    let c = Circuit::from_stim_str("M 0\nDETECTOR rec[-1]").unwrap();
    let _ = sample_detectors_range(&c, 1..10, 0);
}

#[test]
fn noiseless_circuits_have_no_detection_events() {
    // GHZ state; its stabilizers XXX and ZZI are measured repeatedly and compared round to round.
    let text = "R 0 1 2\nH 0\nCX 0 1 1 2\nMPP X0*X1*X2 Z0*Z1\n\
                REPEAT 50 {\n  MPP X0*X1*X2 Z0*Z1\n  DETECTOR rec[-2] rec[-4]\n  DETECTOR rec[-1] rec[-3]\n}";
    let c = Circuit::from_stim_str(text).unwrap();
    let s = sample_detectors(&c, 3000, 1).unwrap();
    assert_eq!(s.num_detectors, 100);
    for d in 0..s.num_detectors {
        assert_eq!(s.detector_count(d), 0, "detector {d}");
    }
}

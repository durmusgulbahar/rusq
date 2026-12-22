//! Leakage in the frame simulator (step 7): `I_ERROR[LEAK](p)` and `I_ERROR[SEEP](p)`.
//!
//! Neither Stim nor Aer simulates leakage, so there is no other simulator to compare
//! with. The oracle here is an exact computation, written independently of `FrameSim`:
//! it follows every branch of every random event of a small circuit (Pauli noise,
//! measurement flips, leaking, seeping, random results of leaked qubits, depolarized
//! partners) one shot at a time, merging equal states, and gives the exact probability
//! of every detector and observable pattern. Sampled patterns must follow it
//! (chi-square), and patterns of probability zero must never appear.
//!
//! Also: leakage populations against closed forms, circuits without leakage unchanged
//! bit for bit, leakage invisible to Stim's format and to the DEM, and bad arguments.

use rusq_stab::rng::Rng;
use rusq_stab::{
    Circuit, DemOptions, FrameSim, detector_error_model, sample_detectors,
    sample_detectors_parallel,
};
use std::collections::HashMap;

// ------------------------------------------------------------------ exact oracle

#[derive(Clone, PartialEq, Eq, Hash)]
struct State {
    x: Vec<bool>,
    z: Vec<bool>,
    leak: Vec<bool>,
    rec: Vec<bool>,
    dets: Vec<bool>,
    obs: Vec<bool>,
}

/// One operation of the small circuits the oracle understands.
#[derive(Clone, Debug)]
enum Op {
    R(usize),
    M(usize, f64),
    Mr(usize, f64),
    Cx(usize, usize),
    XError(usize, f64),
    Depolarize1(usize, f64),
    Leak(usize, f64),
    Seep(usize, f64),
    /// Record lookbacks (1 = last).
    Detector(Vec<usize>),
    Observable(Vec<usize>),
}

fn to_text(ops: &[Op]) -> String {
    let recs = |v: &[usize]| {
        v.iter()
            .map(|k| format!("rec[-{k}]"))
            .collect::<Vec<_>>()
            .join(" ")
    };
    ops.iter()
        .map(|op| match op {
            Op::R(q) => format!("R {q}"),
            Op::M(q, p) => format!("M({p}) {q}"),
            Op::Mr(q, p) => format!("MR({p}) {q}"),
            Op::Cx(a, b) => format!("CX {a} {b}"),
            Op::XError(q, p) => format!("X_ERROR({p}) {q}"),
            Op::Depolarize1(q, p) => format!("DEPOLARIZE1({p}) {q}"),
            Op::Leak(q, p) => format!("I_ERROR[LEAK]({p}) {q}"),
            Op::Seep(q, p) => format!("I_ERROR[SEEP]({p}) {q}"),
            Op::Detector(r) => format!("DETECTOR {}", recs(r)),
            Op::Observable(r) => format!("OBSERVABLE_INCLUDE(0) {}", recs(r)),
        })
        .collect::<Vec<_>>()
        .join("\n")
}

type Dist = HashMap<State, f64>;

fn branch(dist: Dist, f: impl Fn(&State) -> Vec<(f64, State)>) -> Dist {
    let mut out = Dist::new();
    for (s, p) in dist {
        for (q, t) in f(&s) {
            if q > 0.0 {
                *out.entry(t).or_insert(0.0) += p * q;
            }
        }
    }
    out
}

/// The four Pauli frames a uniformly random Pauli gives qubit `q`.
fn random_paulis(s: &State, q: usize, p: f64) -> Vec<(f64, State)> {
    (0..4)
        .map(|k| {
            let mut t = s.clone();
            t.x[q] = k & 1 == 1;
            t.z[q] = k & 2 == 2;
            (p / 4.0, t)
        })
        .collect()
}

/// Exact probability of each pattern: detectors in bits 0.., the observable last.
fn exact(ops: &[Op], n: usize) -> HashMap<u64, f64> {
    let start = State {
        x: vec![false; n],
        z: vec![false; n],
        leak: vec![false; n],
        rec: vec![],
        dets: vec![],
        obs: vec![false],
    };
    let mut dist: Dist = HashMap::from([(start, 1.0)]);
    let measure = |dist: Dist, q: usize, p: f64, reset: bool| {
        branch(dist, move |s| {
            let values = if s.leak[q] {
                vec![(0.5, false), (0.5, true)]
            } else {
                vec![(1.0, s.x[q])]
            };
            let mut out = Vec::new();
            for (pv, v) in values {
                for (flip, pf) in [(false, 1.0 - p), (true, p)] {
                    let mut t = s.clone();
                    t.rec.push(v ^ flip);
                    if reset {
                        t.x[q] = false;
                        t.z[q] = false;
                        t.leak[q] = false;
                    }
                    out.push((pv * pf, t));
                }
            }
            out
        })
    };
    for op in ops {
        dist = match op {
            Op::R(q) => branch(dist, |s| {
                let mut t = s.clone();
                t.x[*q] = false;
                t.z[*q] = false;
                t.leak[*q] = false;
                vec![(1.0, t)]
            }),
            Op::M(q, p) => measure(dist, *q, *p, false),
            Op::Mr(q, p) => measure(dist, *q, *p, true),
            Op::Cx(c, t) => branch(dist, |s| {
                let mut u = s.clone();
                u.x[*t] ^= u.x[*c];
                u.z[*c] ^= u.z[*t];
                match (s.leak[*c], s.leak[*t]) {
                    (true, false) => random_paulis(&u, *t, 1.0),
                    (false, true) => random_paulis(&u, *c, 1.0),
                    _ => vec![(1.0, u)],
                }
            }),
            Op::XError(q, p) => branch(dist, |s| {
                let mut t = s.clone();
                t.x[*q] ^= true;
                vec![(1.0 - p, s.clone()), (*p, t)]
            }),
            Op::Depolarize1(q, p) => branch(dist, |s| {
                let mut out = vec![(1.0 - p, s.clone())];
                for k in 1..4 {
                    let mut t = s.clone();
                    t.x[*q] ^= k & 1 == 1;
                    t.z[*q] ^= k & 2 == 2;
                    out.push((p / 3.0, t));
                }
                out
            }),
            Op::Leak(q, p) => branch(dist, |s| {
                if s.leak[*q] {
                    return vec![(1.0, s.clone())];
                }
                let mut t = s.clone();
                t.leak[*q] = true;
                vec![(1.0 - p, s.clone()), (*p, t)]
            }),
            Op::Seep(q, p) => branch(dist, |s| {
                if !s.leak[*q] {
                    return vec![(1.0, s.clone())];
                }
                let mut t = s.clone();
                t.leak[*q] = false;
                let mut out = random_paulis(&t, *q, *p);
                out.push((1.0 - p, s.clone()));
                out
            }),
            Op::Detector(r) => branch(dist, |s| {
                let mut t = s.clone();
                let v = r.iter().fold(false, |a, k| a ^ s.rec[s.rec.len() - k]);
                t.dets.push(v);
                vec![(1.0, t)]
            }),
            Op::Observable(r) => branch(dist, |s| {
                let mut t = s.clone();
                t.obs[0] ^= r.iter().fold(false, |a, k| a ^ s.rec[s.rec.len() - k]);
                vec![(1.0, t)]
            }),
        };
        // Keep the state small: the frame of a leaked qubit is never observed.
        dist = branch(dist, |s| {
            let mut t = s.clone();
            for q in 0..n {
                if t.leak[q] {
                    t.x[q] = false;
                    t.z[q] = false;
                }
            }
            vec![(1.0, t)]
        });
    }
    let mut out = HashMap::new();
    for (s, p) in dist {
        let key = s
            .dets
            .iter()
            .chain(&s.obs)
            .enumerate()
            .fold(0u64, |k, (i, &b)| k | (b as u64) << i);
        *out.entry(key).or_insert(0.0) += p;
    }
    out
}

/// Small LCG for building random circuits (independent of the simulator's RNG).
struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 33
    }
    fn below(&mut self, n: usize) -> usize {
        self.next() as usize % n
    }
    fn prob(&mut self) -> f64 {
        [0.05, 0.1, 0.2, 0.3, 0.5, 1.0][self.below(6)]
    }
}

/// A random 3-qubit circuit: Z-basis preparations, CX layers, noise, leaking and
/// seeping, measurements (every one deterministic without noise) and detectors.
fn random_ops(rng: &mut Lcg) -> Vec<Op> {
    let n = 3;
    let mut ops: Vec<Op> = (0..n).map(Op::R).collect();
    let mut measured = 0;
    for _ in 0..3 {
        for _ in 0..rng.below(3) + 1 {
            let q = rng.below(n);
            let p = rng.prob() * 0.5;
            ops.push(match rng.below(5) {
                0 => Op::XError(q, p),
                1 => Op::Depolarize1(q, p),
                2 | 3 => Op::Leak(q, p),
                _ => Op::Seep(q, rng.prob()),
            });
        }
        let (a, b) = (rng.below(n), rng.below(n));
        if a != b {
            ops.push(Op::Cx(a, b));
        }
        if rng.below(3) == 0 {
            ops.push(Op::R(rng.below(n)));
        }
        for _ in 0..rng.below(2) + 1 {
            let q = rng.below(n);
            let p = [0.0, 0.0, 0.1][rng.below(3)];
            ops.push(if rng.below(2) == 0 {
                Op::M(q, p)
            } else {
                Op::Mr(q, p)
            });
            measured += 1;
        }
        for _ in 0..rng.below(2) + 1 {
            let k = rng.below(measured.min(4)) + 1;
            let mut recs = vec![k];
            if measured > 1 && rng.below(2) == 0 {
                let j = rng.below(measured.min(4)) + 1;
                if j != k {
                    recs.push(j);
                }
            }
            ops.push(Op::Detector(recs));
        }
    }
    ops.push(Op::Observable(vec![1]));
    ops
}

fn sampled(text: &str, shots: usize, seed: u64) -> HashMap<u64, u64> {
    let c = Circuit::from_stim_str(text).unwrap();
    let samples = sample_detectors(&c, shots, seed).unwrap();
    let mut counts = HashMap::new();
    samples.for_each_shot(|_, events, obs| {
        let nd = samples.num_detectors;
        let key = events.iter().fold(0u64, |k, &d| k | 1 << d) | (obs & 1) << nd;
        *counts.entry(key).or_insert(0) += 1;
    });
    counts
}

/// Chi-square of sampled counts against exact probabilities; impossible patterns fail.
fn assert_follows(label: &str, counts: &HashMap<u64, u64>, exact: &HashMap<u64, f64>) {
    let n: u64 = counts.values().sum();
    let total: f64 = exact.values().sum();
    assert!((total - 1.0).abs() < 1e-9, "{label}: exact sums to {total}");
    for (k, &c) in counts {
        assert!(
            exact.get(k).is_some_and(|&p| p > 1e-15),
            "{label}: impossible pattern {k:b} seen {c} times"
        );
    }
    let (mut chi2, mut df) = (0.0, 0usize);
    for (k, &p) in exact.iter().filter(|e| *e.1 > 1e-15) {
        let e = p * n as f64;
        let o = *counts.get(k).unwrap_or(&0) as f64;
        chi2 += (o - e) * (o - e) / e;
        df += 1;
    }
    let df = (df.max(2) - 1) as f64;
    let limit = df + 6.0 * (2.0 * df).sqrt() + 5.0;
    assert!(
        chi2 < limit,
        "{label}: chi2 {chi2:.1} > {limit:.1} (df {df})"
    );
}

#[test]
fn random_circuits_follow_the_exact_distribution() {
    let mut rng = Lcg(2026);
    let (mut patterns, mut leaky) = (0, 0);
    for i in 0..60 {
        let ops = random_ops(&mut rng);
        let text = to_text(&ops);
        let ex = exact(&ops, 3);
        let counts = sampled(&text, 40_000, i);
        assert_follows(&format!("circuit {i}:\n{text}"), &counts, &ex);
        patterns += ex.len();
        leaky += ops.iter().any(|o| matches!(o, Op::Leak(..))) as usize;
    }
    assert!(
        patterns > 400 && leaky > 45,
        "{patterns} patterns, {leaky} leaky"
    );
}

#[test]
fn hand_written_cases_follow_the_exact_distribution() {
    use Op::*;
    let cases: Vec<(&str, Vec<Op>)> = vec![
        // A leaked qubit reads at random until it is reset.
        (
            "leaked reads random",
            vec![
                R(0),
                Leak(0, 1.0),
                M(0, 0.0),
                M(0, 0.0),
                Detector(vec![1]),
                Detector(vec![2]),
                R(0),
                M(0, 0.0),
                Detector(vec![1]),
            ],
        ),
        // CX with a leaked control depolarizes the target: its Z result is random.
        (
            "partner depolarized",
            vec![
                R(0),
                R(1),
                Leak(0, 0.3),
                Cx(0, 1),
                M(1, 0.0),
                Detector(vec![1]),
            ],
        ),
        // Both leaked: no partner to depolarize, both read at random.
        (
            "both leaked",
            vec![
                R(0),
                R(1),
                Leak(0, 1.0),
                Leak(1, 0.5),
                Cx(1, 0),
                M(0, 0.0),
                M(1, 0.0),
                Detector(vec![1]),
                Detector(vec![2]),
            ],
        ),
        // Seeping returns a random frame: half of the returned shots read 1.
        (
            "seep",
            vec![
                R(0),
                Leak(0, 0.4),
                Seep(0, 0.5),
                Cx(0, 1),
                M(0, 0.0),
                Detector(vec![1]),
                M(1, 0.0),
                Detector(vec![1]),
            ],
        ),
        // MR resets leakage; M does not.
        (
            "mr clears",
            vec![
                R(0),
                Leak(0, 0.5),
                Mr(0, 0.0),
                M(0, 0.0),
                Detector(vec![2]),
                Detector(vec![1]),
            ],
        ),
        // Leaking an already leaked qubit changes nothing; noise on it is invisible.
        (
            "noise while leaked",
            vec![
                R(0),
                Leak(0, 0.5),
                Leak(0, 0.5),
                XError(0, 0.3),
                M(0, 0.1),
                Detector(vec![1]),
                Observable(vec![1]),
            ],
        ),
    ];
    for (i, (name, ops)) in cases.into_iter().enumerate() {
        let n = 2;
        let text = to_text(&ops);
        let counts = sampled(&text, 100_000, 100 + i as u64);
        assert_follows(name, &counts, &exact(&ops, n));
    }
}

// ------------------------------------------------------------------ closed forms

fn leaked_fraction(text: &str, q: usize, shots: usize) -> f64 {
    let c = Circuit::from_stim_str(text).unwrap();
    let mut sim = FrameSim::for_circuit(&c, shots, Rng::new(9)).unwrap();
    sim.run(&c).unwrap();
    sim.leaked_count(q) as f64 / shots as f64
}

#[test]
fn leakage_populations_match_closed_forms() {
    let shots = 1024;
    let tol = |p: f64| 6.0 * (p * (1.0 - p) / shots as f64).sqrt() + 1e-9;
    // k leak events: 1 - (1-p)^k.
    for (p, k) in [(0.01f64, 1), (0.05, 10), (0.2, 3)] {
        let text = format!("R 0\nREPEAT {k} {{\n I_ERROR[LEAK]({p}) 0\n}}");
        let expected = 1.0 - (1.0 - p).powi(k);
        let f = leaked_fraction(&text, 0, shots);
        assert!(
            (f - expected).abs() < tol(expected),
            "p={p} k={k}: {f} vs {expected}"
        );
    }
    // Leak p then seep r each round: fixed point p / (p + r - p r) after many rounds.
    let (p, r) = (0.1, 0.3);
    let text = format!("R 0\nREPEAT 200 {{\n I_ERROR[LEAK]({p}) 0\n I_ERROR[SEEP]({r}) 0\n}}");
    // After seep: L' = (L + (1-L) p)(1 - r); fixed point L = p(1-r) / (1 - (1-p)(1-r)).
    let expected = p * (1.0 - r) / (1.0 - (1.0 - p) * (1.0 - r));
    let f = leaked_fraction(&text, 0, shots);
    assert!((f - expected).abs() < tol(expected), "{f} vs {expected}");
    // Resets clear leakage; measurements and gates do not; other qubits are untouched.
    assert_eq!(
        leaked_fraction("I_ERROR[LEAK](1) 0 1\nR 0\nMR 1", 0, shots),
        0.0
    );
    assert_eq!(
        leaked_fraction("I_ERROR[LEAK](1) 0 1\nR 0\nMR 1", 1, shots),
        0.0
    );
    assert_eq!(
        leaked_fraction("I_ERROR[LEAK](1) 0\nM 0\nH 0\nCX 0 1", 0, shots),
        1.0
    );
    assert_eq!(leaked_fraction("I_ERROR[LEAK](1) 0\nCX 0 1", 1, shots), 0.0);
    assert_eq!(
        leaked_fraction("I_ERROR[LEAK](1) 0\nI_ERROR[SEEP](1) 0", 0, shots),
        0.0
    );
}

#[test]
fn x_basis_partner_is_fully_depolarized() {
    // MX of a qubit in |+> next to a leaked partner: random, as its Z component is too.
    let text = "RX 0\nR 1\nI_ERROR[LEAK](1) 1\nCZ 0 1\nMX 0\nDETECTOR rec[-1]";
    let c = Circuit::from_stim_str(text).unwrap();
    let s = sample_detectors(&c, 100_000, 3).unwrap();
    let f = s.detector_count(0) as f64 / 1e5;
    assert!((f - 0.5).abs() < 0.01, "{f}");
    let clean = Circuit::from_stim_str(&text.replace("I_ERROR[LEAK](1) 1\n", "")).unwrap();
    assert_eq!(
        sample_detectors(&clean, 10_000, 3)
            .unwrap()
            .detector_count(0),
        0
    );
    // MPP products with a leaked qubit read at random too.
    let text = "R 0 1\nI_ERROR[LEAK](1) 1\nMPP Z0*Z1\nDETECTOR rec[-1]\nMPP Z0\nDETECTOR rec[-1]";
    let s = sample_detectors(&Circuit::from_stim_str(text).unwrap(), 100_000, 4).unwrap();
    assert!((s.detector_count(0) as f64 / 1e5 - 0.5).abs() < 0.01);
    assert_eq!(s.detector_count(1), 0);
    // ... whichever qubit of the product is leaked.
    let text = "R 0 1\nI_ERROR[LEAK](1) 0\nMPP Z0*Z1\nDETECTOR rec[-1]\nMPP Z1\nDETECTOR rec[-1]";
    let s = sample_detectors(&Circuit::from_stim_str(text).unwrap(), 100_000, 5).unwrap();
    assert!((s.detector_count(0) as f64 / 1e5 - 0.5).abs() < 0.01);
    assert_eq!(s.detector_count(1), 0);
    // A seeped qubit is fully mixed: random in the X basis too.
    let text = "RX 0\nI_ERROR[LEAK](1) 0\nI_ERROR[SEEP](1) 0\nMX 0\nDETECTOR rec[-1]";
    let s = sample_detectors(&Circuit::from_stim_str(text).unwrap(), 100_000, 6).unwrap();
    assert!((s.detector_count(0) as f64 / 1e5 - 0.5).abs() < 0.01);
}

// ------------------------------------------------------------------ compatibility

const SURFACE_LEAKY: &str = "surface_code:rotated_memory_z";

fn leaky_surface(leak: f64) -> (Circuit, Circuit) {
    let clean = rusq_stab::generate(SURFACE_LEAKY, 3, 3, rusq_stab::Noise::uniform(0.002)).unwrap();
    // Leak every qubit after each two-qubit layer (a TICK follows each CX layer).
    let text = clean.to_string();
    let n = clean.stats().num_qubits;
    let all: Vec<String> = (0..n).map(|q| q.to_string()).collect();
    let line = format!(
        "I_ERROR[LEAK]({leak}) {}\nI_ERROR[SEEP](0.1) {}",
        all.join(" "),
        all.join(" ")
    );
    let leaky = text
        .lines()
        .flat_map(|l| {
            let mut v = vec![l.to_string()];
            if l.trim_start().starts_with("CX") {
                v.push(line.clone());
            }
            v
        })
        .collect::<Vec<_>>()
        .join("\n");
    (clean, Circuit::from_stim_str(&leaky).unwrap())
}

#[test]
fn circuits_without_leakage_are_unchanged() {
    let (clean, zero) = leaky_surface(0.0);
    assert_ne!(clean.to_string(), zero.to_string());
    // LEAK(0) draws no random numbers; SEEP with nothing leaked changes nothing, but
    // draws its hits: compare with LEAK only.
    let only_leak = Circuit::from_stim_str(
        &zero
            .to_string()
            .lines()
            .filter(|l| !l.contains("SEEP"))
            .collect::<Vec<_>>()
            .join("\n"),
    )
    .unwrap();
    assert_eq!(
        sample_detectors(&clean, 5000, 1).unwrap(),
        sample_detectors(&only_leak, 5000, 1).unwrap()
    );
    // Other tags on I_ERROR are ignored, as Stim ignores them.
    let other = Circuit::from_stim_str(&only_leak.to_string().replace("[LEAK]", "[note]")).unwrap();
    assert_eq!(
        sample_detectors(&clean, 5000, 1).unwrap(),
        sample_detectors(&other, 5000, 1).unwrap()
    );
    // The DEM does not see leakage.
    let (_, leaky) = leaky_surface(0.01);
    let opts = DemOptions {
        decompose_errors: true,
        ..DemOptions::default()
    };
    assert_eq!(
        detector_error_model(&clean, &opts).unwrap(),
        detector_error_model(&leaky, &opts).unwrap()
    );
    // The text keeps the tags, so the circuit round-trips (and Stim parses it).
    assert!(leaky.to_string().contains("I_ERROR[LEAK](0.01)"));
    assert_eq!(
        Circuit::from_stim_str(&leaky.to_string())
            .unwrap()
            .to_string(),
        leaky.to_string()
    );
}

#[test]
fn leakage_raises_detection_rates_and_threads_agree() {
    let (clean, leaky) = leaky_surface(0.01);
    let a = sample_detectors(&clean, 20_000, 5).unwrap();
    let b = sample_detectors(&leaky, 20_000, 5).unwrap();
    let rate = |s: &rusq_stab::DetectorSamples| {
        (0..s.num_detectors)
            .map(|d| s.detector_count(d))
            .sum::<u64>() as f64
            / (s.num_detectors * s.shots) as f64
    };
    assert!(rate(&b) > 2.0 * rate(&a), "{} vs {}", rate(&b), rate(&a));
    assert_eq!(b, sample_detectors_parallel(&leaky, 20_000, 5, 4).unwrap());
}

#[test]
fn bad_leakage_arguments_are_rejected() {
    // Probabilities outside [0, 1] are already refused by the parser, as by Stim.
    assert!(Circuit::from_stim_str("I_ERROR[SEEP](1.5) 0").is_err());
    for text in [
        "I_ERROR[LEAK] 0",
        "I_ERROR[LEAK](0.1, 0.2) 0",
        "REPEAT 2 {\n I_ERROR[leak] 0\n}",
    ] {
        let c = Circuit::from_stim_str(text).unwrap();
        let e = sample_detectors(&c, 10, 0).unwrap_err();
        assert!(e.contains("takes one probability"), "{text}: {e}");
    }
}

//! CSS codes, qLDPC families and their memory circuits (step 7). No external oracle has
//! these codes, so the checks are independent facts:
//! - published [[n, k, d]] of the bivariate bicycle codes (Bravyi et al., Nature 2024,
//!   Table 3) and of hypergraph products of repetition codes;
//! - logical operators commute with the checks and pair up exactly;
//! - the distance by exhaustive search where it is affordable;
//! - memory circuits: deterministic detectors (the DEM builds), no detection events or
//!   observable flips without noise, one observable per logical qubit.

use rusq_stab::css::{BitRow, rank};
use rusq_stab::{CssCode, DemOptions, Noise, detector_error_model, sample_detectors};

type Term = (char, usize);
/// (l, m, A, B, n, k, d).
type BbCode = (usize, usize, [Term; 3], [Term; 3], usize, usize, usize);

/// (l, m, A, B, n, k, d) from Table 3 of Bravyi et al.
const BB_CODES: [BbCode; 5] = [
    (
        6,
        6,
        [('x', 3), ('y', 1), ('y', 2)],
        [('y', 3), ('x', 1), ('x', 2)],
        72,
        12,
        6,
    ),
    (
        15,
        3,
        [('x', 9), ('y', 1), ('y', 2)],
        [('x', 0), ('x', 2), ('x', 7)],
        90,
        8,
        10,
    ),
    (
        9,
        6,
        [('x', 3), ('y', 1), ('y', 2)],
        [('y', 3), ('x', 1), ('x', 2)],
        108,
        8,
        10,
    ),
    (
        12,
        6,
        [('x', 3), ('y', 1), ('y', 2)],
        [('y', 3), ('x', 1), ('x', 2)],
        144,
        12,
        12,
    ),
    (
        12,
        12,
        [('x', 3), ('y', 2), ('y', 7)],
        [('y', 3), ('x', 1), ('x', 2)],
        288,
        12,
        18,
    ),
];

fn repetition_checks(d: usize) -> Vec<Vec<usize>> {
    (0..d - 1).map(|i| vec![i, i + 1]).collect()
}

/// Checks the logicals of `code`: k of each kind, commuting with the other kind's
/// checks, paired as the identity, and not products of checks.
fn check_logicals(code: &CssCode) {
    let (xs, zs) = code.logicals();
    let k = code.k();
    assert_eq!((xs.len(), zs.len()), (k, k));
    for (i, x) in xs.iter().enumerate() {
        for (j, z) in zs.iter().enumerate() {
            assert_eq!(x.dot(z), i == j, "pairing ({i}, {j})");
        }
        assert!(
            code.hz().iter().all(|h| !h.dot(x)),
            "X logical {i} commutes with Z checks"
        );
    }
    for z in &zs {
        assert!(code.hx().iter().all(|h| !h.dot(z)));
    }
    // Pairing as the identity already forbids any logical from being a product of checks
    // (checks commute with every logical); check ranks too.
    let n = code.n;
    let mut with_z = code.hz();
    with_z.extend(zs.iter().cloned());
    assert_eq!(rank(&with_z, n), rank(&code.hz(), n) + k);
}

#[test]
fn bivariate_bicycle_codes_have_the_published_parameters() {
    for (l, m, a, b, n, k, _) in BB_CODES {
        let code = CssCode::bivariate_bicycle(l, m, a, b).unwrap();
        assert_eq!((code.n, code.k()), (n, k), "l={l} m={m}");
        assert_eq!((code.x_checks.len(), code.z_checks.len()), (n / 2, n / 2));
        // Weight-6 checks; every qubit in exactly 3 X checks and 3 Z checks.
        for checks in [&code.x_checks, &code.z_checks] {
            assert!(checks.iter().all(|c| c.len() == 6));
            let mut degree = vec![0; n];
            checks.iter().flatten().for_each(|&q| degree[q] += 1);
            assert!(degree.iter().all(|&d| d == 3));
        }
        check_logicals(&code);
    }
    assert_eq!(
        CssCode::gross(),
        CssCode::bivariate_bicycle(12, 6, BB_CODES[3].2, BB_CODES[3].3).unwrap()
    );
}

/// Is there a nontrivial logical of `kind` ('Z': in ker Hx, pairs with some X logical)
/// with at most `max_weight` qubits, one of them `first`, the rest above `first`?
fn has_logical_through(code: &CssCode, kind: char, first: usize, max_weight: usize) -> bool {
    let (xs, zs) = code.logicals();
    let (checks, partners) = if kind == 'Z' {
        (code.hx(), xs)
    } else {
        (code.hz(), zs)
    };
    let n = code.n;
    // Per qubit: which checks it flips, and which partner logicals it anticommutes with.
    let syndrome: Vec<BitRow> = (0..n)
        .map(|q| {
            BitRow::from_ones(
                checks.len(),
                &(0..checks.len())
                    .filter(|&c| checks[c].get(q))
                    .collect::<Vec<_>>(),
            )
        })
        .collect();
    let pairing: Vec<u64> = (0..n)
        .map(|q| {
            partners
                .iter()
                .enumerate()
                .fold(0, |m, (i, p)| m | (p.get(q) as u64) << i)
        })
        .collect();
    fn search(
        q0: usize,
        left: usize,
        s: &mut BitRow,
        p: u64,
        syn: &[BitRow],
        pair: &[u64],
    ) -> bool {
        if s.is_zero() && p != 0 {
            return true;
        }
        if left == 0 {
            return false;
        }
        for q in q0..syn.len() {
            s.xor(&syn[q]);
            let found = search(q + 1, left - 1, s, p ^ pair[q], syn, pair);
            s.xor(&syn[q]);
            if found {
                return true;
            }
        }
        false
    }
    let mut s = syndrome[first].clone();
    search(
        first + 1,
        max_weight - 1,
        &mut s,
        pairing[first],
        &syndrome,
        &pairing,
    )
}

#[test]
fn distance_of_the_72_qubit_bivariate_bicycle_code_is_6() {
    let (l, m, a, b, n, _, d) = BB_CODES[0];
    let code = CssCode::bivariate_bicycle(l, m, a, b).unwrap();
    // The shifts x and y act transitively on each block of n/2 qubits, so a minimum-weight
    // logical can be shifted to contain qubit 0 or, if it has no left-block qubit, n/2.
    for kind in ['X', 'Z'] {
        for first in [0, n / 2] {
            assert!(
                !has_logical_through(&code, kind, first, d - 1),
                "{kind} logical of weight < {d}"
            );
        }
        assert!(
            has_logical_through(&code, kind, 0, d) || has_logical_through(&code, kind, n / 2, d)
        );
    }
}

#[test]
fn hypergraph_products_of_repetition_codes_are_surface_codes() {
    for d in 2..=5 {
        let h = repetition_checks(d);
        let code = CssCode::hypergraph_product(&h, d, &h, d).unwrap();
        assert_eq!((code.n, code.k()), (d * d + (d - 1) * (d - 1), 1));
        check_logicals(&code);
        for kind in ['X', 'Z'] {
            let found = |w: usize| (0..code.n).any(|q| has_logical_through(&code, kind, q, w));
            assert!(!found(d - 1) && found(d), "d={d} {kind}");
        }
    }
}

#[test]
fn bad_codes_are_rejected() {
    assert!(
        CssCode::new(3, vec![vec![0, 1]], vec![vec![1, 2]])
            .unwrap_err()
            .contains("anticommute")
    );
    assert!(
        CssCode::new(3, vec![vec![0, 3]], vec![])
            .unwrap_err()
            .contains("qubit 3")
    );
    assert!(
        CssCode::new(3, vec![vec![1, 1]], vec![])
            .unwrap_err()
            .contains("twice")
    );
    assert!(
        CssCode::bivariate_bicycle(3, 3, [('x', 1), ('z', 1), ('y', 1)], [('x', 1); 3]).is_err()
    );
    let code = CssCode::new(2, vec![vec![0, 1]], vec![vec![0, 1]]).unwrap(); // k = 0
    assert!(code.memory_circuit('Z', 2, Noise::default()).is_err());
    let code = CssCode::gross();
    assert!(code.memory_circuit('Y', 2, Noise::default()).is_err());
    assert!(code.memory_circuit('Z', 0, Noise::default()).is_err());
}

#[test]
fn memory_circuits_have_deterministic_detectors_and_no_noiseless_events() {
    let mut codes = vec![CssCode::gross()];
    for (l, m, a, b, ..) in &BB_CODES[..3] {
        codes.push(CssCode::bivariate_bicycle(*l, *m, *a, *b).unwrap());
    }
    let h3 = repetition_checks(3);
    codes.push(CssCode::hypergraph_product(&h3, 3, &h3, 3).unwrap());
    for code in &codes {
        let (k, n) = (code.k(), code.n);
        for basis in ['X', 'Z'] {
            for rounds in [1, 2, 3] {
                let label = format!("n={n} basis={basis} rounds={rounds}");
                let quiet = code
                    .memory_circuit(basis, rounds, Noise::default())
                    .unwrap();
                let stats = quiet.stats();
                let m = (code.x_checks.len() + code.z_checks.len()) as u64;
                assert_eq!(stats.num_qubits, n as u64 + m, "{label}");
                assert_eq!(stats.num_measurements, rounds * m + n as u64, "{label}");
                // Checks of the basis in the first and last rounds, every check in between.
                let basis_checks = if basis == 'X' {
                    code.x_checks.len()
                } else {
                    code.z_checks.len()
                } as u64;
                assert_eq!(
                    stats.num_detectors,
                    (rounds - 1) * m + 2 * basis_checks,
                    "{label}"
                );
                assert_eq!(stats.num_observables, k as u64, "{label}");
                let s = sample_detectors(&quiet, 128, 3).unwrap();
                let fired: u64 = (0..s.num_detectors).map(|d| s.detector_count(d)).sum();
                let flips: usize = (0..s.shots)
                    .map(|i| (0..k).filter(|&o| s.observable(i, o)).count())
                    .sum();
                assert_eq!((fired, flips), (0, 0), "{label}");
                // With noise the DEM builds, which needs every detector and observable
                // to be deterministic, and every observable is flipped by some error.
                let noisy = code
                    .memory_circuit(basis, rounds, Noise::uniform(0.001))
                    .unwrap();
                let dem = detector_error_model(&noisy, &DemOptions::default()).unwrap();
                let mut flipped = vec![false; k];
                for inst in &dem.instructions {
                    if let rusq_stab::DemInstruction::Error { targets, .. } = inst {
                        for &t in targets {
                            if t & rusq_stab::dem::OBSERVABLE_BIT != 0 {
                                flipped[(t & !rusq_stab::dem::OBSERVABLE_BIT) as usize] = true;
                            }
                        }
                    }
                }
                assert!(flipped.iter().all(|&f| f), "{label}");
            }
        }
    }
}

#[test]
fn every_data_error_flips_exactly_the_checks_that_contain_it() {
    // Only data depolarization at the start of each round: an X (Z) error on qubit q
    // before round 1 must flip exactly the round-1 detectors of the Z (X) checks on q.
    let (l, m, a, b, ..) = BB_CODES[0];
    let h3 = repetition_checks(3);
    let codes = [
        CssCode::bivariate_bicycle(l, m, a, b).unwrap(),
        CssCode::hypergraph_product(&h3, 3, &h3, 3).unwrap(),
    ];
    let noise = Noise {
        before_round_data_depolarization: 0.01,
        ..Noise::default()
    };
    for code in &codes {
        let (mx, mz) = (code.x_checks.len(), code.z_checks.len());
        for basis in ['X', 'Z'] {
            let c = code.memory_circuit(basis, 3, noise).unwrap();
            let dem = detector_error_model(&c, &DemOptions::default()).unwrap();
            let symptoms: std::collections::HashSet<Vec<u64>> = dem
                .instructions
                .iter()
                .filter_map(|inst| match inst {
                    rusq_stab::DemInstruction::Error { targets, .. } => Some(
                        targets
                            .iter()
                            .copied()
                            .filter(|t| t & rusq_stab::dem::OBSERVABLE_BIT == 0)
                            .collect(),
                    ),
                    _ => None,
                })
                .collect();
            let round1 = if basis == 'X' { mx } else { mz } as u64; // detectors of round 0
            for q in 0..code.n {
                // X error: Z checks (indices mx..) ; Z error: X checks (indices 0..mx).
                let z_hits: Vec<u64> = (0..mz)
                    .filter(|&i| code.z_checks[i].contains(&q))
                    .map(|i| round1 + (mx + i) as u64)
                    .collect();
                let x_hits: Vec<u64> = (0..mx)
                    .filter(|&i| code.x_checks[i].contains(&q))
                    .map(|i| round1 + i as u64)
                    .collect();
                for hits in [z_hits, x_hits] {
                    assert!(!hits.is_empty());
                    assert!(
                        symptoms.contains(&hits),
                        "n={} basis={basis} qubit {q}: {hits:?}",
                        code.n
                    );
                }
            }
        }
    }
}

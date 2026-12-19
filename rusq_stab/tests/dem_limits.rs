//! Detector error models at the limits: counts without expanding `repeat` blocks, checked
//! against counting the expanded model; huge models refused quickly; overflowing shifts and
//! indices refused rather than wrapped or panicking.

use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rusq_stab::dem::{MAX_DETECTOR_ID, MAX_FLATTENED, OBSERVABLE_BIT, SEPARATOR};
use rusq_stab::{Dem, DemCounts, DemInstruction};
use std::time::Instant;

/// Counts of an expanded model, the slow way.
fn counted(flat: &Dem) -> DemCounts {
    let (mut d, mut o, mut e) = (0, 0, 0);
    for inst in &flat.instructions {
        let targets: &[u64] = match inst {
            DemInstruction::Error { targets, .. } => {
                e += 1;
                targets
            }
            DemInstruction::Detector { target, .. }
            | DemInstruction::LogicalObservable { target, .. } => std::slice::from_ref(target),
            DemInstruction::ShiftDetectors { .. } | DemInstruction::Repeat { .. } => {
                panic!("not flat")
            }
        };
        for &t in targets {
            if t == SEPARATOR {
            } else if t & OBSERVABLE_BIT != 0 {
                o = o.max((t & !OBSERVABLE_BIT) + 1);
            } else {
                d = d.max(t + 1);
            }
        }
    }
    DemCounts {
        num_detectors: d,
        num_observables: o,
        num_errors: e,
    }
}

fn random_dem(rng: &mut StdRng, depth: u32) -> Dem {
    let mut instructions = Vec::new();
    for _ in 0..rng.gen_range(0..6) {
        let inst = match rng.gen_range(0..10) {
            0..=3 => {
                let mut targets: Vec<u64> = (0..rng.gen_range(0..4))
                    .map(|_| rng.gen_range(0..20))
                    .collect();
                if rng.gen_bool(0.3) {
                    targets.push(SEPARATOR);
                    targets.push(rng.gen_range(0..20));
                }
                if rng.gen_bool(0.4) {
                    targets.push(rng.gen_range(0..5) | OBSERVABLE_BIT);
                }
                DemInstruction::Error {
                    probability: 0.01,
                    targets,
                    tag: String::new(),
                }
            }
            4 => DemInstruction::Detector {
                coords: vec![1.0],
                target: rng.gen_range(0..30),
                tag: String::new(),
            },
            5 => DemInstruction::LogicalObservable {
                target: rng.gen_range(0..8) | OBSERVABLE_BIT,
                tag: String::new(),
            },
            6 | 7 => DemInstruction::ShiftDetectors {
                coords: vec![],
                shift: rng.gen_range(0..5),
                tag: String::new(),
            },
            _ if depth < 3 => DemInstruction::Repeat {
                count: rng.gen_range(0..5),
                body: random_dem(rng, depth + 1),
                tag: String::new(),
            },
            _ => continue,
        };
        instructions.push(inst);
    }
    Dem { instructions }
}

#[test]
fn counts_without_expanding_equal_counts_of_the_expanded_model() {
    let mut rng = StdRng::seed_from_u64(17);
    let (mut repeats, mut empty_bodies) = (0, 0);
    for case in 0..3000 {
        let dem = random_dem(&mut rng, 0);
        let flat = dem.flattened().unwrap();
        assert_eq!(dem.counts().unwrap(), counted(&flat), "case {case}: {dem}");
        // The text round-trips, and so do the counts.
        let reparsed = Dem::from_dem_str(&dem.to_string()).unwrap();
        assert_eq!(reparsed.counts(), dem.counts(), "case {case}");
        repeats += dem.has_repeats() as usize;
        empty_bodies +=
            dem.instructions
                .iter()
                .any(|i| matches!(i, DemInstruction::Repeat { count: 0, .. })) as usize;
    }
    assert!(
        repeats > 1000 && empty_bodies > 100,
        "{repeats} {empty_bodies}"
    );
}

#[test]
fn huge_models_are_counted_at_once_and_refused_for_flattening() {
    // A distance-11 memory experiment of 10^12 rounds, as Stim folds it.
    let text = "error(0.01) D0 D1\nrepeat 1000000000000 {\n    error(0.01) D0 D2\n    \
                error(0.01) D1 L0\n    detector(1, 2) D3\n    shift_detectors 4\n}\n";
    let dem = Dem::from_dem_str(text).unwrap();
    let start = Instant::now();
    assert_eq!(
        dem.counts().unwrap(),
        DemCounts {
            num_detectors: 4 * (1_000_000_000_000 - 1) + 4,
            num_observables: 1,
            num_errors: 1 + 2 * 1_000_000_000_000,
        }
    );
    let e = dem.flattened().unwrap_err();
    assert!(e.contains("more than the"), "{e}");
    // Nested empty blocks are work too.
    let nested = Dem::from_dem_str("repeat 100000 {\n repeat 100000 {\n }\n}\n").unwrap();
    assert!(nested.flattened().is_err());
    assert_eq!(nested.counts().unwrap().num_errors, 0);
    assert!(start.elapsed().as_secs_f64() < 1.0);
    // Just under the limit is fine.
    let ok = format!("repeat {} {{\n error(0.1) D0\n}}\n", MAX_FLATTENED / 2 - 1);
    assert!(Dem::from_dem_str(&ok).unwrap().expanded_len() <= MAX_FLATTENED as u128);
}

#[test]
fn overflowing_shifts_and_indices_are_refused() {
    let half = MAX_DETECTOR_ID; // 2^63 - 1, the largest number the parser takes
    let cases = [
        // Shifts adding up past 2^63.
        format!("shift_detectors {half}\nshift_detectors 1\nerror(0.1) D0"),
        format!("shift_detectors {half}\nerror(0.1) D1"),
        // Past 2^64 inside a repeat block, without expanding it.
        format!("repeat {half} {{\n shift_detectors {half}\n}}\nerror(0.1) D0"),
        format!("repeat 3 {{\n error(0.1) D{half}\n shift_detectors 1\n}}"),
    ];
    for text in &cases {
        let dem = Dem::from_dem_str(text).unwrap();
        assert!(dem.counts().is_err(), "{text}");
        assert!(dem.flattened().is_err(), "{text}");
        let _ = dem.total_detector_shift(); // saturates, no panic in debug builds
    }
    // At the largest indices themselves, fine. An observable stops one short: L(2^63 - 1)
    // would be the separator.
    let dem = Dem::from_dem_str(&format!("error(0.1) D{half} L{}", half - 1)).unwrap();
    let c = dem.counts().unwrap();
    assert_eq!((c.num_detectors, c.num_observables), (half + 1, half));
    assert_eq!(dem.flattened().unwrap(), dem);
    // 2^63 and up collide with the observable bit and the separator: refused by the parser.
    for t in [
        "D9223372036854775808",
        "L9223372036854775808",
        "L9223372036854775807",
        "D18446744073709551615",
    ] {
        let e = Dem::from_dem_str(&format!("error(0.1) {t}")).unwrap_err();
        assert!(e.contains("bad number"), "{t}: {e}");
    }
    assert!(Dem::from_dem_str("shift_detectors 9223372036854775808").is_err());
    assert!(Dem::from_dem_str("repeat 9223372036854775808 {\n}").is_err());
}

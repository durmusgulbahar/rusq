//! Small inputs that ask for huge memory, time or stack get an error, quickly: the inputs
//! of the 2026-12-22 security review (P-01 to P-04, P-07, P-08, D-02) and their neighbors.
//! Before the limits most of these aborted the process or never ended.

use rusq_stab::formats::{Format, Layout, read_shots};
use rusq_stab::limits::MAX_BLOCK_DEPTH;
use rusq_stab::rng::Rng;
use rusq_stab::{
    Circuit, Dem, DemOptions, FrameSim, Noise, detector_error_model, generate, reference_sample,
    sample_detectors, sample_detectors_parallel, sample_measurements,
};
use std::time::Instant;

const FOLD: DemOptions = DemOptions {
    decompose_errors: false,
    allow_gauge_detectors: false,
    approximate_disjoint_errors: 0.0,
    ignore_decomposition_failures: false,
    block_decomposition_from_introducing_remnant_edges: false,
    fold_loops: true,
};

fn parse(text: &str) -> Circuit {
    Circuit::from_stim_str(text).unwrap_or_else(|e| panic!("{text:?}: {e}"))
}

/// Runs `f`, which must fail with an error mentioning `part`, within a few seconds.
fn refused<T>(what: &str, part: &str, f: impl FnOnce() -> Result<T, String>) {
    let start = Instant::now();
    match f() {
        Ok(_) => panic!("{what}: accepted"),
        Err(e) => assert!(e.contains(part), "{what}: {e}"),
    }
    let t = start.elapsed().as_secs_f64();
    assert!(t < 5.0, "{what}: took {t} s");
}

#[test]
fn large_indices_do_not_allocate() {
    let c = parse("H 16777215");
    refused("reference", "bytes of memory", || reference_sample(&c));
    refused("sample", "bytes of memory", || {
        sample_measurements(&c, 1, 0)
    });

    // One detector per iteration, in a loop short enough to run.
    let c = parse("M 0\nREPEAT 100000000 {\n DETECTOR rec[-1]\n}");
    refused("detect", "bytes of memory", || {
        sample_detectors(&c, 1024, 0)
    });
    refused("detect", "bytes of memory", || {
        sample_detectors_parallel(&c, 1024, 0, 8)
    });
    refused("frame", "bytes of memory", || {
        FrameSim::for_circuit(&c, 1024, Rng::new(0))
    });
    refused("analyze", "bytes of memory", || {
        detector_error_model(&c, &DemOptions::default())
    });

    let c = parse("M 0\nOBSERVABLE_INCLUDE(4000000000000) rec[-1]");
    refused("observable", "bytes of memory", || {
        sample_detectors(&c, 1, 0)
    });

    // Many shots of a small circuit.
    let c = parse("M 0\nDETECTOR rec[-1]");
    refused("shots", "bytes of memory", || {
        sample_detectors(&c, usize::MAX / 2, 0)
    });
    refused("shots", "bytes of memory", || {
        sample_measurements(&c, usize::MAX / 2, 0)
    });
    // The largest qubit is fine where memory is linear in the qubits.
    let c = parse("X_ERROR(1) 16777215\nM 16777215\nDETECTOR rec[-1]");
    assert_eq!(sample_detectors(&c, 1, 0).unwrap().detector_count(0), 1);
}

#[test]
fn repeat_counts_are_bounded_by_the_work_they_take() {
    for body in ["TICK", "M 0", "H 0", "REPEAT 1000 {\nTICK\n}"] {
        let c = parse(&format!("REPEAT 9000000000000000000 {{\n{body}\n}}"));
        refused("detect", "steps", || sample_detectors(&c, 1, 0));
        refused("sample", "steps", || reference_sample(&c));
        refused("analyze", "steps", || {
            detector_error_model(&c, &DemOptions::default())
        });
    }
    // Folding still handles any number of iterations of a periodic loop.
    let c = parse("R 0\nREPEAT 1000000000000 {\n X_ERROR(0.1) 0\n MR 0\n DETECTOR rec[-1]\n}\nM 0");
    let dem = detector_error_model(&c, &FOLD).unwrap();
    assert_eq!(dem.counts().unwrap().num_detectors, 1_000_000_000_000);
    // What `work` counts: instructions, targets and iterations.
    assert_eq!(parse("H 0 1\nTICK").work(), 3 + 1);
    assert_eq!(parse("REPEAT 5 {\n H 0 1\n}").work(), 1 + 5 * (1 + 3));
    assert_eq!(parse("").work(), 0);
    let n = 1u64 << 62;
    let c = parse(&format!(
        "REPEAT {n} {{\nREPEAT {n} {{\nREPEAT {n} {{\nTICK\n}}\n}}\n}}"
    ));
    assert_eq!(c.work(), u128::MAX);
}

#[test]
fn nesting_is_bounded() {
    let circuit = |n: usize| "REPEAT 1 {\n".repeat(n) + "M 0\n" + &"}\n".repeat(n);
    let dem = |n: usize| "repeat 1 {\n".repeat(n) + "error(0.1) D0\n" + &"}\n".repeat(n);

    // At the limit everything recursive works, also on a thread's 2 MiB stack.
    let c = parse(&circuit(MAX_BLOCK_DEPTH));
    assert_eq!(c.stats().num_measurements, 1);
    assert_eq!(parse(&c.to_stim_string()), c);
    assert_eq!(reference_sample(&c).unwrap(), [false]);
    sample_detectors(&c, 10, 0).unwrap();
    detector_error_model(&c, &DemOptions::default()).unwrap();
    detector_error_model(&c, &FOLD).unwrap();
    let d = Dem::from_dem_str(&dem(MAX_BLOCK_DEPTH)).unwrap();
    assert_eq!(d.flattened().unwrap().instructions.len(), 1);
    assert_eq!(Dem::from_dem_str(&d.to_string()).unwrap(), d);

    for n in [MAX_BLOCK_DEPTH + 1, 20_000, 200_000] {
        let e = Circuit::from_stim_str(&circuit(n)).unwrap_err();
        assert!(e.message.contains("nested"), "{e}");
        assert_eq!(e.line, MAX_BLOCK_DEPTH + 1);
        let e = Dem::from_dem_str(&dem(n)).unwrap_err();
        assert!(e.contains("nested"), "{e}");
    }
    // Built in code too: `(c * 2 + M) * 2 + M ...`.
    let mut c = parse("M 0");
    for _ in 0..MAX_BLOCK_DEPTH {
        let mut outer = Circuit::new();
        outer.append_repeat(2, c, "").unwrap();
        outer.extend(&parse("M 0"));
        c = outer;
    }
    assert!(c.repeated(2).unwrap_err().contains("nested"));
    assert!(Circuit::new().append_repeat(2, c, "").is_err());
}

/// One error on `n` detectors, and every pair of them as its own error.
fn all_pairs(n: usize) -> Circuit {
    let mut text = String::new();
    let all: Vec<String> = (0..n).map(|q| format!("X{q}")).collect();
    text += &format!("E(0.01) {}\n", all.join(" "));
    for a in 0..n {
        for b in a + 1..n {
            text += &format!("E(0.001) X{a} X{b}\n");
        }
    }
    let qubits: Vec<String> = (0..n).map(|q| q.to_string()).collect();
    text += &format!("M {}\n", qubits.join(" "));
    for k in 1..=n {
        text += &format!("DETECTOR rec[-{k}]\n");
    }
    parse(&text)
}

#[test]
fn decomposition_search_is_bounded() {
    let opts = DemOptions {
        decompose_errors: true,
        ..DemOptions::default()
    };
    // Odd sizes have no decomposition into the pairs: the search sees every state, or, for
    // the larger ones, runs out of lookups.
    for n in [5, 15, 19, 21, 61] {
        let start = Instant::now();
        let dem = detector_error_model(&all_pairs(n), &opts).unwrap();
        let t = start.elapsed().as_secs_f64();
        assert!(t < 30.0, "{n}: {t} s");
        // Still decomposed, through a remnant: every part has at most two detectors.
        for inst in &dem.instructions {
            if let rusq_stab::DemInstruction::Error { targets, .. } = inst {
                assert!(
                    targets
                        .split(|&t| t == rusq_stab::dem::SEPARATOR)
                        .all(|part| part.len() <= 2)
                );
            }
        }
    }
}

#[test]
fn numbers_past_their_range_are_refused() {
    for n in [
        "9223372036854775808",
        "18446744073709551615",
        "18446744073709551616",
        "18446744073709551617", // read as 1 before
        "184467440737095516170",
        "99999999999999999999999999",
    ] {
        let e = Circuit::from_stim_str(&format!("REPEAT {n} {{\nTICK\n}}")).unwrap_err();
        assert!(e.message.contains("too large"), "{n}: {e}");
    }
    assert!(Circuit::from_stim_str("REPEAT 9223372036854775807 {\nTICK\n}").is_ok());

    // Observable ids: 2^63 became L0 and 2^64 - 1 a separator.
    for n in ["9223372036854775808", "18446744073709551615", "1e30"] {
        let e = Circuit::from_stim_str(&format!("M 0\nOBSERVABLE_INCLUDE({n}) rec[-1]"));
        assert!(e.unwrap_err().message.contains("below 2^63"), "{n}");
    }
    let c = parse("X_ERROR(0.1) 0\nM 0\nOBSERVABLE_INCLUDE(9223372036854774784) rec[-1]");
    let dem = detector_error_model(&c, &DemOptions::default()).unwrap();
    assert_eq!(dem.to_string(), "error(0.1) L9223372036854774784");
}

#[test]
fn generated_codes_fit_in_the_target_encoding() {
    let make = |task: &str, d: u32| generate(task, d, 3, Noise::uniform(0.01));
    let tasks = [
        ("repetition_code:memory", 8_388_608),
        ("surface_code:rotated_memory_x", 2048),
        ("surface_code:unrotated_memory_z", 2048),
        ("color_code:memory_xyz", 1933),
    ];
    for (task, too_large) in tasks {
        for d in [too_large, 8_388_610, u32::MAX] {
            refused(task, "too large", || make(task, d));
        }
        assert!(make(task, 0).is_err() && make(task, 1).is_err());
        make(task, 21).unwrap();
    }
    // The largest repetition codes: the last lookback just fits.
    let c = make("repetition_code:memory", 1_000_000).unwrap();
    assert_eq!(c.stats().num_qubits, 1_999_999);
}

#[test]
fn shot_files_are_read_or_refused_never_panicking() {
    let l = Layout::detectors(3, 1);
    for bad in [
        "shot é0",
        "shot é",
        "shot D",
        "shot D9",
        "shot 0D",
        "shot 💥1",
    ] {
        assert!(
            read_shots(Format::Dets, bad.as_bytes(), &l).is_err(),
            "{bad}"
        );
    }
    let ok = read_shots(Format::Dets, b"shot D2 L0\n", &l).unwrap();
    assert_eq!(ok, [[false, false, true, true]]);

    let formats = [
        Format::Zero1,
        Format::B8,
        Format::R8,
        Format::Hits,
        Format::Dets,
        Format::Ptb64,
    ];
    for f in formats {
        for huge in [
            Layout::detectors(1 << 62, 1),
            Layout::detectors(usize::MAX, usize::MAX),
            Layout::detectors(usize::MAX, 4), // 3 if it wrapped
            Layout::detectors(1 << 40, 0),
        ] {
            refused("huge layout", "bytes of memory", || {
                read_shots(f, b"shot\n", &huge)
            });
        }
    }
    // A thousand empty lines of ten million bits each.
    let lines = "shot\n".repeat(1000);
    refused("short lines", "bytes of memory", || {
        read_shots(
            Format::Dets,
            lines.as_bytes(),
            &Layout::detectors(10_000_000, 0),
        )
    });
}

/// More than 2^32 / 1024 targets in one noise instruction (D-02): the hits of the later
/// targets landed on the first ones, and qubit 1 was never flipped.
#[test]
fn noise_on_very_many_targets_reaches_all_of_them() {
    let first = 1 << 22;
    let mut text = String::from("X_ERROR(0.00001) ");
    text += &"0 ".repeat(first);
    text += &"1 ".repeat(100_000);
    text += "\nM 1\nDETECTOR rec[-1]";
    let s = sample_detectors(&parse(&text), 1024, 5).unwrap();
    // An odd number of flips, one expected per shot: (1 - e^-2) / 2 = 0.43 of the shots.
    let ones = s.detector_count(0) as f64 / 1024.0;
    assert!((ones - 0.432).abs() < 0.08, "{ones}");
}

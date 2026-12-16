//! Unit tests for rusq_stab's circuit type: behaviour that the Stim fixtures
//! can't cover (lossless numbers, error lines, `check`, API, saturation).

use rand::{Rng, SeedableRng};
use rusq_stab::circuit::{Item, validate};
use rusq_stab::text::format_number;
use rusq_stab::{Circuit, Gate, Stats, Target};

fn parse(text: &str) -> Circuit {
    Circuit::from_stim_str(text).unwrap_or_else(|e| panic!("{text:?}: {e}"))
}

// ------------------------------------------------------------------ numbers

#[test]
fn numbers_print_like_stim_up_to_six_digits() {
    // Expected strings are what Stim 1.16.0 prints for these values.
    let cases = [
        (1.0, "1"),
        (0.0, "0"),
        (0.5, "0.5"),
        (1e-7, "1e-07"),
        (0.00012345, "0.00012345"),
        (2.5, "2.5"),
        (100.0, "100"),
        (1234567.0, "1234567"),
        (3.0, "3"),
        (-1.5, "-1.5"),
        (1e20, "1e+20"),
        (0.001, "0.001"),
        (0.0001, "0.0001"),
        (0.00001, "1e-05"),
        (123456.5, "123456.5"),
        (-0.25, "-0.25"),
        (1e300, "1e+300"),
    ];
    for (x, want) in cases {
        assert_eq!(format_number(x), want, "{x:?}");
    }
}

#[test]
fn numbers_keep_all_digits() {
    // Stim prints these as 0.3, 123457, 0.00123457 and 0.0333333.
    let cases = [
        (0.1 + 0.2, "0.30000000000000004"),
        (123456.7, "123456.7"),
        (0.0012345678901234, "0.0012345678901234"),
        (1.0 / 30.0, "0.03333333333333333"),
        (1234567.5, "1234567.5"),
        (1.5e-10, "1.5e-10"),
        (f64::MIN_POSITIVE, "2.2250738585072014e-308"),
        (5e-324, "5e-324"),
        (f64::MAX, "1.7976931348623157e+308"),
    ];
    for (x, want) in cases {
        assert_eq!(format_number(x), want, "{x:?}");
        assert_eq!(want.parse::<f64>().unwrap(), x);
    }
}

#[test]
fn every_finite_number_round_trips_exactly() {
    let mut rng = rand::rngs::StdRng::seed_from_u64(1);
    let mut checked = 0;
    while checked < 200_000 {
        // Random bit patterns cover every exponent; also try "nice" decimals.
        let x = if checked % 2 == 0 {
            f64::from_bits(rng.r#gen())
        } else {
            rng.gen_range(-1e6..1e6f64).round() / 10f64.powi(rng.gen_range(0..12))
        };
        if !x.is_finite() {
            continue;
        }
        let s = format_number(x);
        let back: f64 = s
            .parse()
            .unwrap_or_else(|_| panic!("{x:?} printed as unparsable {s}"));
        assert!(back == x, "{x:?} printed as {s}, parsed back as {back:?}");
        checked += 1;
    }
}

#[test]
fn lossless_through_the_circuit_text() {
    let mut rng = rand::rngs::StdRng::seed_from_u64(2);
    for _ in 0..2000 {
        let p: f64 = rng.r#gen::<f64>() * 0.3;
        let coords: Vec<f64> = (0..3).map(|_| rng.gen_range(-1e9..1e9)).collect();
        let mut c = Circuit::new();
        c.append(Gate::XError, &[Target::qubit(0)], &[p], "")
            .unwrap();
        c.append(Gate::QubitCoords, &[Target::qubit(1)], &coords, "")
            .unwrap();
        let back = parse(&c.to_stim_string());
        assert_eq!(back, c, "{}", c.to_stim_string());
    }
}

// ------------------------------------------------------------------ targets

#[test]
fn target_encoding_and_display() {
    let cases = [
        (Target::qubit(5), "5", 5),
        (Target::qubit(5).inverted(), "!5", 5 | 1 << 31),
        (Target::rec(3), "rec[-3]", 3 | 1 << 28),
        (Target::sweep(7), "sweep[7]", 7 | 1 << 26),
        (Target::pauli(2, true, false), "X2", 2 | 1 << 30),
        (Target::pauli(2, false, true), "Z2", 2 | 1 << 29),
        (Target::pauli(2, true, true), "Y2", 2 | 3 << 29),
        (
            Target::pauli(2, true, true).inverted(),
            "!Y2",
            2 | 3 << 29 | 1 << 31,
        ),
        (Target::combiner(), "*", 1 << 27),
    ];
    for (t, text, raw) in cases {
        assert_eq!(t.to_string(), text);
        assert_eq!(t.0, raw, "{text}");
    }
    assert!(Target::rec(1).is_bit() && Target::sweep(0).is_bit() && !Target::qubit(0).is_bit());
    assert!(Target::pauli(4, true, false).has_qubit());
    assert!(!Target::combiner().has_qubit());
    assert_eq!(Target::pauli(16777215, false, true).value(), 16777215);
}

#[test]
fn parsed_targets_have_the_right_kind() {
    let c = parse("MPP !X0*y1 z2\nCX rec[-4] 3 sweep[9] 4");
    let Item::Instruction(mpp) = c.item(0) else {
        panic!()
    };
    assert_eq!(
        mpp.targets,
        [
            Target::pauli(0, true, false).inverted(),
            Target::combiner(),
            Target::pauli(1, true, true),
            Target::pauli(2, false, true)
        ]
    );
    let Item::Instruction(cx) = c.item(1) else {
        panic!()
    };
    assert_eq!(
        cx.targets,
        [
            Target::rec(4),
            Target::qubit(3),
            Target::sweep(9),
            Target::qubit(4)
        ]
    );
}

// ------------------------------------------------------------------ parse errors

#[test]
fn parse_errors_report_the_line() {
    let cases = [
        ("H 0\nH 1\nCX 0 0", 3),
        ("H 0\n\n# comment\n  NOT_A_GATE 1", 4),
        ("REPEAT 2 {\n  H 0\n  M(2) 0\n}", 3),
        ("H 0\nREPEAT 0 {\n}", 2),
        ("M 0\n}", 2),
        ("X_ERROR(0.1)0", 1),
        ("H 0\r\nCX 1 1", 2),
    ];
    for (text, line) in cases {
        let e = Circuit::from_stim_str(text).expect_err(text);
        assert_eq!(e.line, line, "{text:?}: {e}");
    }
}

#[test]
fn parse_error_messages_name_the_problem() {
    let cases = [
        ("NOPE 0", "Gate not found: 'NOPE'"),
        ("CX 0", "even number of targets"),
        ("CX 0 0", "same target (0) twice"),
        ("H 16777216", "Number too large."),
        ("REPEAT 2 {\nH 0", "Unterminated block"),
        ("}", "Uninitiated block"),
        ("REPEAT 2\n{\n}", "Missing '{'"),
        ("H 0 {", "Unexpected '{'."),
        ("DETECTOR 0", "only takes measurement record targets"),
        ("MPP 0", "only takes Pauli targets"),
        ("MPP X0**X1", "combiners"),
        ("X_ERROR(2) 0", "probability"),
        ("PAULI_CHANNEL_1(0.5, 0.5, 0.5) 0", "sum to more than 1"),
        ("OBSERVABLE_INCLUDE(0.5) rec[-1]", "non-negative integer"),
        ("TICK 0", "takes no targets"),
        ("H !0", "invalid modifiers"),
        ("MPAD 2", "not valid for gate type 'MPAD'"),
        ("H[x\\q] 0", "escape sequence"),
        ("X_ERROR(abc) 0", "didn't end with a ')'"),
        ("X_ERROR(1e999) 0", "Not a real number"),
    ];
    for (text, needle) in cases {
        let e = Circuit::from_stim_str(text).expect_err(text);
        assert!(
            e.message.contains(needle),
            "{text:?}: got {:?}, want it to contain {needle:?}",
            e.message
        );
    }
}

/// Stim 1.16.0 loops forever on an unclosed tag at the end of the input.
#[test]
fn unclosed_tag_at_end_of_input_is_an_error() {
    for text in ["H[abc 0", "H[abc", "H[", "TICK[x", "M 0\nREPEAT[t 2 {\n}"] {
        let e = Circuit::from_stim_str(text).expect_err(text);
        assert!(e.message.contains("tag wasn't closed"), "{text:?}: {e}");
    }
}

#[test]
fn deep_nesting_and_long_input() {
    let depth = 50;
    let text = "REPEAT 2 {\n".repeat(depth) + "M 0\n" + &"}\n".repeat(depth);
    let c = parse(&text);
    assert_eq!(c.stats().num_measurements, 1 << depth);

    let text: String = (0..100_000).map(|k| format!("H {k}\n")).collect();
    let c = parse(&text);
    assert_eq!(c.len(), 1, "consecutive H instructions fuse into one");
    assert_eq!(c.stats().num_qubits, 100_000);
}

// ------------------------------------------------------------------ printing

#[test]
fn prints_canonical_stim_text() {
    let cases = [
        ("cnot 0 1", "CX 0 1"),
        ("H\t0   1 # x", "H 0 1"),
        ("QUBIT_COORDS(1,2) 7", "QUBIT_COORDS(1, 2) 7"),
        ("MPP X0 * Y1 Z2", "MPP X0*Y1 Z2"),
        (
            "REPEAT 3 {\nTICK\nREPEAT 2 {\nH 0\n}\n}",
            "REPEAT 3 {\n    TICK\n    REPEAT 2 {\n        H 0\n    }\n}",
        ),
        ("H[a\\nb\\Bc\\Cd] 0", "H[a\\nb\\Bc\\Cd] 0"),
        ("REPEAT[r] 2 {\nH 0\n}", "REPEAT[r] 2 {\n    H 0\n}"),
        ("REPEAT(9) 2 {\nH 0\n}", "REPEAT 2 {\n    H 0\n}"),
        ("X_ERROR(.5) 0", "X_ERROR(0.5) 0"),
        ("DETECTOR(1e-3, +2) rec[-1]", "DETECTOR(0.001, 2) rec[-1]"),
        ("", ""),
    ];
    for (input, want) in cases {
        assert_eq!(parse(input).to_stim_string(), want, "{input:?}");
    }
}

#[test]
fn tags_round_trip_including_unicode() {
    let c = parse("H[ğüşİ ✓ \\n\\C] 0");
    let Item::Instruction(h) = c.item(0) else {
        panic!()
    };
    assert_eq!(h.tag, "ğüşİ ✓ \n]");
    assert_eq!(parse(&c.to_stim_string()), c);
}

// ------------------------------------------------------------------ fusion & API

#[test]
fn fusion_rules() {
    let count = |text: &str| parse(text).len();
    assert_eq!(count("H 0\nH 1"), 1);
    assert_eq!(count("H 0\nS 1"), 2);
    assert_eq!(count("H[a] 0\nH[b] 1"), 2, "different tags");
    assert_eq!(count("X_ERROR(0.1) 0\nX_ERROR(0.2) 1"), 2, "different args");
    assert_eq!(
        count("DETECTOR rec[-1]\nDETECTOR rec[-1]"),
        2,
        "not fusable"
    );
    assert_eq!(count("TICK\nTICK"), 2);
    assert_eq!(count("E(0.1) X0\nE(0.1) X1"), 2);
    assert_eq!(
        count("H 0\nREPEAT 2 {\nH 0\n}\nH 0"),
        3,
        "no fusion across a block"
    );
    assert_eq!(count("M 0\nM(0.1) 0\nM(0.1) 1"), 2);
}

#[test]
fn append_validates_and_fuses() {
    let mut c = Circuit::new();
    c.append(Gate::H, &[Target::qubit(0)], &[], "").unwrap();
    c.append(Gate::H, &[Target::qubit(1)], &[], "").unwrap();
    assert_eq!(c.len(), 1);
    assert!(c.append(Gate::Cx, &[Target::qubit(0)], &[], "").is_err());
    assert!(
        c.append(Gate::XError, &[Target::qubit(0)], &[1.5], "")
            .is_err()
    );
    assert!(c.append(Gate::Repeat, &[], &[], "").is_err());
    assert_eq!(c.len(), 1, "failed appends leave the circuit unchanged");
    assert!(c.append_repeat(0, Circuit::new(), "").is_err());
    assert!(c.append_repeat(1 << 63, Circuit::new(), "").is_err());
    c.append_repeat(4, parse("M 0"), "").unwrap();
    c.append(Gate::H, &[Target::qubit(2)], &[], "").unwrap();
    assert_eq!(c.to_stim_string(), "H 0 1\nREPEAT 4 {\n    M 0\n}\nH 2");
}

#[test]
fn validate_matches_documented_rules() {
    let q = Target::qubit;
    assert!(validate(Gate::Cx, &[Target::rec(1), q(0)], &[]).is_ok());
    assert!(
        validate(Gate::Cx, &[q(0), Target::rec(1)], &[]).is_ok(),
        "parses in Stim; flagged by check()"
    );
    assert!(validate(Gate::Swap, &[Target::rec(1), q(0)], &[]).is_err());
    assert!(validate(Gate::M, &[q(0).inverted()], &[]).is_ok());
    assert!(validate(Gate::H, &[q(0), q(0)], &[]).is_ok());
    assert!(validate(Gate::PauliChannel1, &[q(0)], &[0.3, 0.3, 0.4]).is_ok());
    assert!(validate(Gate::PauliChannel1, &[q(0)], &[0.3, 0.3, 0.4000002]).is_err());
    assert!(
        validate(Gate::PauliChannel1, &[q(0)], &[0.3, 0.3, 0.40000005]).is_ok(),
        "Stim's 1e-7 slack"
    );
    assert!(
        validate(
            Gate::ObservableInclude,
            &[Target::pauli(0, true, false)],
            &[3.0]
        )
        .is_ok()
    );
    assert!(validate(Gate::Mpad, &[q(1), q(0)], &[]).is_ok());
}

#[test]
fn for_each_instruction_unrolls_in_order() {
    let c = parse("H 0\nREPEAT 2 {\nM 0\nREPEAT 3 {\nX 1\n}\n}\nZ 2");
    let mut seen = Vec::new();
    c.for_each_instruction(&mut |i| seen.push(i.gate.name()));
    assert_eq!(seen, ["H", "M", "X", "X", "X", "M", "X", "X", "X", "Z"]);
}

#[test]
fn instruction_lines_are_recorded() {
    let c = parse("# header\nH 0\n\nREPEAT 2 {\n  M 0\n}\nH 1");
    let lines: Vec<usize> = c
        .items()
        .map(|i| match i {
            Item::Instruction(x) => x.line,
            Item::Repeat { line, .. } => line,
        })
        .collect();
    assert_eq!(lines, [2, 4, 7]);
    let Item::Repeat { body, .. } = c.item(1) else {
        panic!()
    };
    let Item::Instruction(m) = body.item(0) else {
        panic!()
    };
    assert_eq!(m.line, 5);
}

// ------------------------------------------------------------------ stats

#[test]
fn stats_count_through_repeats() {
    let c = parse(
        "QUBIT_COORDS(0, 0) 9\nREPEAT 10 {\n  MPP X0*Z1 Y2\n  MXX 3 4\n  DETECTOR rec[-1]\n  TICK\n}\n\
         OBSERVABLE_INCLUDE(3) rec[-2]\nCX sweep[4] 0 rec[-7] 1\nMPAD 1 0",
    );
    assert_eq!(
        c.stats(),
        Stats {
            num_qubits: 10,
            num_measurements: 32,
            num_detectors: 10,
            num_observables: 4,
            num_ticks: 10,
            num_sweep_bits: 5,
            max_lookback: 7,
        }
    );
}

#[test]
fn mpad_targets_are_not_qubits() {
    // Stim reports num_qubits = 2 here; MPAD's targets are result values, not qubits.
    assert_eq!(parse("MPAD 1").stats().num_qubits, 0);
    assert_eq!(parse("MPAD 1\nH 0").stats().num_qubits, 1);
    assert_eq!(parse("MPAD 0 1 1").stats().num_measurements, 3);
}

#[test]
fn stats_saturate_instead_of_overflowing() {
    let c = parse("REPEAT 9223372036854775807 {\nREPEAT 9223372036854775807 {\nM 0\nTICK\n}\n}");
    let s = c.stats();
    assert_eq!(s.num_measurements, u64::MAX);
    assert_eq!(s.num_ticks, u64::MAX);
}

// ------------------------------------------------------------------ check

#[test]
fn check_accepts_well_formed_circuits() {
    let c = parse(
        "M 0 1\nDETECTOR rec[-1] rec[-2]\nREPEAT 5 {\nM 0\nDETECTOR rec[-1] rec[-2]\n}\nCX rec[-1] 2",
    );
    assert_eq!(c.check(), []);
}

#[test]
fn check_finds_what_stim_only_reports_at_simulation_time() {
    let cases = [
        ("M 0\nDETECTOR rec[-0]", 2, "rec[-0]"),
        ("M 0\nDETECTOR rec[-2]", 2, "only 1 measurements"),
        (
            "H 0\nREPEAT 3 {\n  M 0\n  DETECTOR rec[-1] rec[-2]\n}",
            4,
            "only 1 measurements",
        ),
        ("M 0\nCX 0 rec[-1]", 2, "can only be controls"),
        ("M 0\nCY 1 sweep[0]", 2, "can only be controls"),
        ("M 0\nXCZ rec[-1] 0", 2, "can only be controls"),
        (
            "M 0\nOBSERVABLE_INCLUDE(0) rec[-3]",
            2,
            "only 1 measurements",
        ),
    ];
    for (text, line, needle) in cases {
        let issues = parse(text).check();
        assert_eq!(issues.len(), 1, "{text:?}: {issues:?}");
        assert_eq!(issues[0].line, line, "{text:?}");
        assert!(
            issues[0].message.contains(needle),
            "{text:?}: {}",
            issues[0].message
        );
    }
    // CZ is symmetric: a bit on either side is fine.
    assert_eq!(parse("M 0\nCZ 0 rec[-1] rec[-1] 1").check(), []);
}

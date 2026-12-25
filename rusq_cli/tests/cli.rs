//! The `rusq` command line against Stim's and PyMatching's command lines (fixtures from
//! tests/data/gen_cli_fixtures.py) and against the library calls it wraps.

use rusq_decode::{matching_from_dem, sample_and_count_logical_errors};
use rusq_stab::{
    Circuit, Dem, DemInstruction, DemOptions, detector_error_model, sample_detectors,
    sample_measurements,
};
use serde_json::Value;
use std::io::Write;
use std::process::{Command, Stdio};

/// Runs `rusq args` with `stdin`; returns (exit ok, stdout, stderr).
fn rusq(args: &[&str], stdin: &[u8]) -> (bool, Vec<u8>, String) {
    let mut child = Command::new(env!("CARGO_BIN_EXE_rusq"))
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    let mut input = child.stdin.take().unwrap();
    let data = stdin.to_vec();
    let writer = std::thread::spawn(move || {
        let _ = input.write_all(&data);
    });
    let out = child.wait_with_output().unwrap();
    writer.join().unwrap();
    (
        out.status.success(),
        out.stdout,
        String::from_utf8(out.stderr).unwrap(),
    )
}

fn ok(args: &[&str], stdin: &[u8]) -> Vec<u8> {
    let (success, out, err) = rusq(args, stdin);
    assert!(success, "rusq {args:?} failed: {err}");
    out
}

fn fixtures() -> Value {
    let path = format!("{}/tests/data/cli.json", env!("CARGO_MANIFEST_DIR"));
    serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
}

fn base64(s: &str) -> Vec<u8> {
    let value = |c: u8| match c {
        b'A'..=b'Z' => c - b'A',
        b'a'..=b'z' => c - b'a' + 26,
        b'0'..=b'9' => c - b'0' + 52,
        b'+' => 62,
        b'/' => 63,
        _ => panic!("bad base64"),
    };
    let mut out = Vec::new();
    for chunk in s.trim_end_matches('=').as_bytes().chunks(4) {
        let v = chunk
            .iter()
            .enumerate()
            .fold(0u32, |v, (i, &c)| v | (value(c) as u32) << (18 - 6 * i));
        out.extend_from_slice(&v.to_be_bytes()[1..chunk.len()]);
    }
    out
}

fn tmp(name: &str) -> String {
    let dir = std::env::temp_dir().join(format!("rusq_cli_test_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir.join(name).to_str().unwrap().to_string()
}

fn write_tmp(name: &str, data: &[u8]) -> String {
    let p = tmp(name);
    std::fs::write(&p, data).unwrap();
    p
}

/// Same model, probabilities within 1e-12 relative (Stim prints them rounded).
fn same_dem(a: &Dem, b: &Dem) -> bool {
    a.instructions.len() == b.instructions.len()
        && a.instructions
            .iter()
            .zip(&b.instructions)
            .all(|(x, y)| match (x, y) {
                (
                    DemInstruction::Error {
                        probability: p,
                        targets: t,
                        ..
                    },
                    DemInstruction::Error {
                        probability: q,
                        targets: u,
                        ..
                    },
                ) => (p - q).abs() <= 1e-12 * p.abs().max(q.abs()) && t == u,
                (
                    DemInstruction::Repeat {
                        count: c, body: x, ..
                    },
                    DemInstruction::Repeat {
                        count: d, body: y, ..
                    },
                ) => c == d && same_dem(x, y),
                _ => x == y,
            })
}

fn strs(v: &Value) -> Vec<&str> {
    v.as_array()
        .unwrap()
        .iter()
        .map(|s| s.as_str().unwrap())
        .collect()
}

#[test]
fn gen_matches_stim() {
    let f = fixtures();
    for g in f["gen"].as_array().unwrap() {
        let args = strs(&g["args"]);
        let mut cmd = vec!["gen"];
        cmd.extend(&args);
        let out = String::from_utf8(ok(&cmd, b"")).unwrap();
        assert_eq!(out, g["circuit"].as_str().unwrap(), "{args:?}");
    }
}

#[test]
fn analyze_errors_matches_stim() {
    let f = fixtures();
    let cases = f["analyze"].as_array().unwrap();
    for case in cases {
        let flags = strs(&case["flags"]);
        let mut cmd = vec!["analyze_errors"];
        cmd.extend(&flags);
        let out = ok(&cmd, case["circuit"].as_str().unwrap().as_bytes());
        let ours = Dem::from_dem_str(std::str::from_utf8(&out).unwrap()).unwrap();
        let stim = Dem::from_dem_str(case["dem"].as_str().unwrap()).unwrap();
        assert!(same_dem(&ours, &stim), "{flags:?}");
    }
    assert_eq!(cases.len(), 25);
}

#[test]
fn noiseless_sampling_matches_stim_byte_for_byte() {
    let f = fixtures();
    for case in f["sample"].as_array().unwrap() {
        let format = case["format"].as_str().unwrap();
        let out = ok(
            &["sample", "--shots", "64", "--out_format", format],
            case["circuit"].as_str().unwrap().as_bytes(),
        );
        assert_eq!(out, base64(case["data"].as_str().unwrap()), "{format}");
    }
}

#[test]
fn predict_and_count_mistakes_match_pymatching() {
    let f = fixtures();
    for (i, case) in f["decode"].as_array().unwrap().iter().enumerate() {
        let dem = write_tmp(
            &format!("p{i}.dem"),
            case["dem"].as_str().unwrap().as_bytes(),
        );
        let dets = base64(case["dets_b8"].as_str().unwrap());
        let obs = write_tmp(
            &format!("p{i}.obs"),
            &base64(case["obs_b8"].as_str().unwrap()),
        );
        for threads in ["1", "3"] {
            let pred = ok(
                &[
                    "predict",
                    "--dem",
                    &dem,
                    "--in_format",
                    "b8",
                    "--threads",
                    threads,
                ],
                &dets,
            );
            assert_eq!(
                String::from_utf8(pred).unwrap(),
                case["predictions_01"].as_str().unwrap(),
                "case {i}"
            );
        }
        let count = ok(
            &[
                "count_mistakes",
                "--dem",
                &dem,
                "--in_format",
                "b8",
                "--obs_in",
                &obs,
                "--obs_in_format",
                "b8",
            ],
            &dets,
        );
        assert_eq!(
            String::from_utf8(count).unwrap(),
            case["count"].as_str().unwrap()
        );
        let count = ok(
            &[
                "count_mistakes",
                "--dem",
                &dem,
                "--in_format",
                "r8",
                "--in_includes_appended_observables",
            ],
            &base64(case["appended_r8"].as_str().unwrap()),
        );
        assert_eq!(
            String::from_utf8(count).unwrap(),
            case["count_appended"].as_str().unwrap()
        );
    }
}

#[test]
fn convert_matches_stim_for_every_pair_of_formats() {
    let f = fixtures();
    let cases = f["convert"].as_array().unwrap();
    let circuit = write_tmp("cc.stim", cases[0]["circuit"].as_str().unwrap().as_bytes());
    for case in cases {
        let (fin, fout) = (
            case["in_format"].as_str().unwrap(),
            case["out_format"].as_str().unwrap(),
        );
        let out = ok(
            &[
                "convert",
                "--in_format",
                fin,
                "--out_format",
                fout,
                "--circuit",
                &circuit,
                "--types",
                "DL",
            ],
            &base64(case["in"].as_str().unwrap()),
        );
        assert_eq!(
            out,
            base64(case["out"].as_str().unwrap()),
            "{fin} -> {fout}"
        );
    }
    assert_eq!(cases.len(), 30);
}

fn surface(d: u32, p: f64) -> String {
    let noise = rusq_stab::Noise::uniform(p);
    rusq_stab::generate("surface_code:rotated_memory_z", d, d as u64, noise)
        .unwrap()
        .to_string()
}

#[test]
fn detect_matches_the_library_and_does_not_depend_on_threads() {
    let text = surface(3, 0.01);
    let circuit = Circuit::from_stim_str(&text).unwrap();
    // Three batches, the last one partial.
    let shots = 2500;
    let samples = sample_detectors(&circuit, shots, 11).unwrap();
    let (nd, no) = (samples.num_detectors, samples.num_observables);
    let mut expected = String::new();
    for s in 0..shots {
        for d in 0..nd {
            expected.push(if samples.detector(s, d) { '1' } else { '0' });
        }
        for k in 0..no {
            expected.push(if samples.observable(s, k) { '1' } else { '0' });
        }
        expected.push('\n');
    }
    for threads in ["1", "2", "8"] {
        let out = ok(
            &[
                "detect",
                "--shots",
                "2500",
                "--seed",
                "11",
                "--append_observables",
                "--threads",
                threads,
            ],
            text.as_bytes(),
        );
        assert!(out == expected.as_bytes(), "threads {threads}");
    }
    // Observables in their own file: the same bits split in two.
    let obs = tmp("obs.01");
    let out = ok(
        &[
            "detect",
            "--shots",
            "2500",
            "--seed",
            "11",
            "--obs_out",
            &obs,
        ],
        text.as_bytes(),
    );
    let obs = std::fs::read_to_string(&obs).unwrap();
    let joined: String = String::from_utf8(out)
        .unwrap()
        .lines()
        .zip(obs.lines())
        .map(|(d, o)| format!("{d}{o}\n"))
        .collect();
    assert_eq!(joined, expected);
}

#[test]
fn sample_matches_the_library() {
    let text = surface(3, 0.02);
    let circuit = Circuit::from_stim_str(&text).unwrap();
    let samples = sample_measurements(&circuit, 1500, 4).unwrap();
    let out = String::from_utf8(ok(
        &["sample", "--shots", "1500", "--seed", "4"],
        text.as_bytes(),
    ))
    .unwrap();
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(lines.len(), 1500);
    for (s, line) in lines.iter().enumerate() {
        let expected: String = (0..samples.num_measurements)
            .map(|m| if samples.get(s, m) { '1' } else { '0' })
            .collect();
        assert_eq!(*line, expected, "shot {s}");
    }
}

#[test]
fn estimate_matches_the_library_and_reports_json() {
    let text = surface(3, 0.01);
    let circuit = Circuit::from_stim_str(&text).unwrap();
    let opts = DemOptions {
        decompose_errors: true,
        ..DemOptions::default()
    };
    let m = matching_from_dem(&detector_error_model(&circuit, &opts).unwrap()).unwrap();
    let expected = sample_and_count_logical_errors(&m, &circuit, 20_000, 9, 1).unwrap();
    for threads in ["1", "4"] {
        let out = ok(
            &[
                "estimate",
                "--shots",
                "20000",
                "--seed",
                "9",
                "--threads",
                threads,
            ],
            text.as_bytes(),
        );
        let report: Value = serde_json::from_slice(&out).unwrap();
        assert_eq!(report["errors"].as_u64().unwrap(), expected);
        assert_eq!(report["shots"], 20000);
        assert_eq!(report["seed"], 9);
        assert_eq!(report["decoder"], "matching");
        assert_eq!(report["circuit"]["num_detectors"], 24);
        let rate = report["logical_error_rate"].as_f64().unwrap();
        assert!((rate - expected as f64 / 20000.0).abs() < 1e-15);
        assert!(expected > 50, "{expected}");
    }
    // The other decoders run and land near matching's error count.
    for decoder in [
        vec!["--decoder", "matching_correlated"],
        vec![
            "--decoder",
            "bposd",
            "--osd_order",
            "4",
            "--osd_method",
            "osd_cs",
        ],
        vec!["--decoder", "relay", "--num_sets", "20"],
    ] {
        let mut args = vec!["estimate", "--shots", "20000", "--seed", "9"];
        args.extend(&decoder);
        let report: Value = serde_json::from_slice(&ok(&args, text.as_bytes())).unwrap();
        let e = report["errors"].as_u64().unwrap();
        assert!(
            e as f64 > expected as f64 * 0.5 && (e as f64) < expected as f64 * 2.0,
            "{decoder:?}: {e} vs matching {expected}"
        );
    }
}

#[test]
fn stats_and_json_reports() {
    let text = surface(5, 0.001);
    let s: Value = serde_json::from_slice(&ok(&["stats"], text.as_bytes())).unwrap();
    assert_eq!(s["num_detectors"], 120);
    assert_eq!(s["num_observables"], 1);
    let dem = ok(&["analyze_errors", "--decompose_errors"], text.as_bytes());
    let path = write_tmp("s.dem", &dem);
    let d: Value = serde_json::from_slice(&ok(&["stats", "--dem", &path], b"")).unwrap();
    assert_eq!(d["num_detectors"], 120);
    assert_eq!(d["num_observables"], 1);
    // --json: the report on stderr, the data untouched on stdout.
    let (success, out, err) = rusq(
        &["detect", "--shots", "100", "--seed", "1", "--json"],
        text.as_bytes(),
    );
    assert!(success);
    assert_eq!(out.iter().filter(|&&b| b == b'\n').count(), 100);
    let report: Value = serde_json::from_str(err.trim()).unwrap();
    assert_eq!(report["shots"], 100);
    assert_eq!(report["seed"], 1);
    // Without --seed a seed is chosen and reported; reusing it repeats the run.
    let (_, out1, err) = rusq(&["detect", "--shots", "50", "--json"], text.as_bytes());
    let seed = serde_json::from_str::<Value>(err.trim()).unwrap()["seed"]
        .as_u64()
        .unwrap()
        .to_string();
    let out2 = ok(
        &["detect", "--shots", "50", "--seed", &seed],
        text.as_bytes(),
    );
    assert_eq!(out1, out2);
}

#[test]
fn bad_input_fails_with_a_message() {
    let text = surface(3, 0.001);
    for (args, stdin, needle) in [
        (
            vec!["detect", "--shots", "5", "--shot", "3"],
            text.as_str(),
            "unknown flag --shot",
        ),
        (vec!["frobnicate"], "", "unknown command"),
        (vec!["predict"], "", "--dem is required"),
        (
            vec!["detect", "--out_format", "csv"],
            text.as_str(),
            "unknown format",
        ),
        (
            vec!["detect", "--shots", "many"],
            text.as_str(),
            "not a valid number",
        ),
        (vec!["detect"], "H 0\nFOO 1\n", "FOO"),
        (vec!["sample", "--shots"], "", "needs a value"),
        (
            vec![
                "gen",
                "--code",
                "surface_code",
                "--distance",
                "3",
                "--rounds",
                "1",
            ],
            "",
            "--task",
        ),
        (
            vec!["estimate", "--shots", "10", "--decoder", "magic"],
            text.as_str(),
            "unknown decoder",
        ),
        (
            vec!["estimate", "--shots", "10", "--osd_order", "2"],
            text.as_str(),
            "does not apply",
        ),
        (
            vec!["convert", "--in_format", "01", "--out_format", "b8"],
            "",
            "bit layout",
        ),
        (
            vec!["detect", "--shots", "1", "--shots", "2"],
            text.as_str(),
            "given twice",
        ),
        (
            vec!["detect", "--shots", "10", "--out_format", "ptb64"],
            text.as_str(),
            "multiple of 64",
        ),
    ] {
        let (success, _, err) = rusq(&args, stdin.as_bytes());
        assert!(!success, "{args:?} succeeded");
        assert!(err.contains(needle), "{args:?}: {err}");
        assert!(err.starts_with("rusq: "), "{err}");
        let mut json_args = args.clone();
        json_args.push("--json");
        let (_, _, err) = rusq(&json_args, stdin.as_bytes());
        let v: Value = serde_json::from_str(err.trim()).unwrap();
        assert!(v["error"].as_str().unwrap().contains(needle), "{err}");
    }
    let (success, out, _) = rusq(&["help"], b"");
    assert!(success && String::from_utf8(out).unwrap().contains("count_mistakes"));
}

#[test]
fn decoder_flags_reach_the_decoder() {
    use rusq_decode::{
        BpMethod, BpOsd, BpOsdOptions, Decoder, OsdMethod, RelayBp, RelayOptions, StoppingCriterion,
    };
    // Noisy enough that every flag changes some predictions.
    let text = surface(5, 0.01);
    let circuit = Circuit::from_stim_str(&text).unwrap();
    let dem = detector_error_model(&circuit, &DemOptions::default()).unwrap();
    let dem_path = write_tmp("flags.dem", dem.to_string().as_bytes());
    let samples = sample_detectors(&circuit, 600, 3).unwrap();
    let mut events = Vec::new();
    let mut dets = String::new();
    samples.for_each_shot(|_, fired, _| {
        events.push(fired.to_vec());
        let mut line = vec![b'0'; samples.num_detectors];
        fired.iter().for_each(|&d| line[d] = b'1');
        dets.push_str(std::str::from_utf8(&line).unwrap());
        dets.push('\n');
    });
    let dets = dets.into_bytes();
    let predictions = |d: &mut dyn FnMut(&[usize]) -> u64| -> String {
        events
            .iter()
            .map(|e| format!("{}\n", d(e)))
            .collect::<String>()
    };
    let bposd = BpOsdOptions {
        max_iter: 2,
        bp_method: BpMethod::MinimumSum,
        ms_scaling_factor: 0.625,
        osd_method: OsdMethod::CombinationSweep,
        osd_order: 3,
        ..BpOsdOptions::default()
    };
    let mut b = BpOsd::from_dem(&dem, bposd).unwrap();
    let relay = RelayOptions {
        pre_iter: 7,
        num_sets: 4,
        set_max_iter: 9,
        stopping: StoppingCriterion::NConv(2),
        gamma0: Some(0.35),
        ..RelayOptions::default()
    };
    let mut r = RelayBp::from_dem(&dem, relay).unwrap();
    for (flags, expected) in [
        (
            vec![
                "--decoder",
                "bposd",
                "--max_iter",
                "2",
                "--osd_method",
                "osd_cs",
                "--osd_order",
                "3",
                "--ms_scaling_factor",
                "0.625",
            ],
            predictions(&mut |e| b.decode(e).unwrap()),
        ),
        (
            vec![
                "--decoder",
                "relay",
                "--pre_iter",
                "7",
                "--num_sets",
                "4",
                "--set_max_iter",
                "9",
                "--stop_nconv",
                "2",
                "--gamma0",
                "0.35",
            ],
            predictions(&mut |e| r.decode(e).unwrap()),
        ),
    ] {
        let mut args = vec!["predict", "--dem", &dem_path];
        args.extend(&flags);
        let out = String::from_utf8(ok(&args, &dets)).unwrap();
        assert_eq!(out, expected, "{flags:?}");
    }
}

/// The commands of the 2026-12-22 security review: each aborted, panicked or never ended.
#[test]
fn hostile_inputs_end_with_an_error() {
    let start = std::time::Instant::now();
    let dem = write_tmp("small.dem", b"error(0.1) D0 L0\n");
    let huge = write_tmp("huge.dem", b"detector D9223372036854775807\n");
    let large = write_tmp("large.dem", b"error(0.1) D4000000000\n");
    let deep = "REPEAT 1 {\n".repeat(20_000) + "M 0\n" + &"}\n".repeat(20_000);
    let forever: &[u8] = b"REPEAT 9000000000000000000 {\nTICK\n}";
    let cases: Vec<(Vec<&str>, &[u8])> = vec![
        (vec!["sample"], b"H 16777215"),
        (
            vec!["detect"],
            b"M 0\nREPEAT 1000000000 {\nDETECTOR rec[-1]\n}",
        ),
        (
            vec!["detect"],
            b"M 0\nOBSERVABLE_INCLUDE(4000000000000) rec[-1]",
        ),
        (
            vec!["detect"],
            b"M 0\nOBSERVABLE_INCLUDE(18446744073709551615) rec[-1]",
        ),
        (vec!["detect"], b"REPEAT 18446744073709551617 {\nTICK\n}"),
        (vec!["detect"], forever),
        (vec!["sample"], forever),
        (vec!["analyze_errors"], forever),
        (vec!["sample"], deep.as_bytes()),
        (vec!["predict", "--dem", &large], b"0\n"),
        (
            vec!["predict", "--dem", &large, "--decoder", "bposd"],
            b"0\n",
        ),
        (
            vec!["predict", "--dem", &huge, "--in_format", "dets"],
            b"shot\n",
        ),
        (
            vec!["predict", "--dem", &dem, "--in_format", "dets"],
            "shot é0\n".as_bytes(),
        ),
        (
            vec![
                "convert",
                "--dem",
                &huge,
                "--in_format",
                "dets",
                "--out_format",
                "01",
            ],
            b"shot\n",
        ),
        (
            vec![
                "gen",
                "--code",
                "repetition_code",
                "--task",
                "memory",
                "--distance",
                "8388610",
                "--rounds",
                "1",
            ],
            b"",
        ),
        (
            vec!["detect", "--shots", "18446744073709551615"],
            b"REPEAT 5000000000 {\nTICK\n}",
        ),
    ];
    for (args, stdin) in cases {
        let (success, _, err) = rusq(&args, stdin);
        assert!(!success, "{args:?}: accepted");
        assert!(
            !err.is_empty() && !err.contains("panicked"),
            "{args:?}: {err}"
        );
        assert!(!err.contains("overflowed its stack"), "{args:?}: {err}");
        assert!(!err.contains("memory allocation of"), "{args:?}: {err}");
    }
    assert!(start.elapsed().as_secs_f64() < 60.0);
}

/// `RUSQ_MAX_MEMORY_GIB` moves the limit.
#[test]
fn the_memory_limit_is_configurable() {
    let run = |gib: &str| {
        let circuit = write_tmp("obs.stim", b"M 0\nOBSERVABLE_INCLUDE(200000000) rec[-1]");
        let out = Command::new(env!("CARGO_BIN_EXE_rusq"))
            .args(["detect", "--in", &circuit, "--out_format", "dets"])
            .env("RUSQ_MAX_MEMORY_GIB", gib)
            .output()
            .unwrap();
        (out.status.success(), String::from_utf8(out.stderr).unwrap())
    };
    // 200 million rows of 8 bytes, twice: 3.2 GB.
    let (success, err) = run("1");
    assert!(!success && err.contains("RUSQ_MAX_MEMORY_GIB"), "{err}");
}

#[test]
fn explain_errors_and_distance_match_the_library() {
    let circuit = ok(
        &[
            "gen",
            "--code",
            "surface_code",
            "--task",
            "rotated_memory_x",
            "--distance",
            "5",
            "--rounds",
            "3",
            "--after_clifford_depolarization",
            "0.01",
        ],
        b"",
    );
    let c = Circuit::from_stim_str(std::str::from_utf8(&circuit).unwrap()).unwrap();
    let text = |list: Vec<rusq_stab::ExplainedError>| -> String {
        list.iter().map(|e| format!("{e}\n")).collect()
    };
    let all = text(rusq_stab::explain_errors(&c, None, false).unwrap());
    let single = text(rusq_stab::explain_errors(&c, None, true).unwrap());
    assert!(all.len() > single.len());
    let run = |args: &[&str]| String::from_utf8(ok(args, &circuit)).unwrap();
    assert_eq!(run(&["explain_errors"]), all);
    assert_eq!(run(&["explain_errors", "--single"]), single);

    // The distance, from the circuit and from its model, and where its errors come from.
    let report: Value = serde_json::from_str(&run(&["distance"])).unwrap();
    assert_eq!(report["graphlike_distance"], 5);
    let errors: Vec<&str> = report["errors"]
        .as_array()
        .unwrap()
        .iter()
        .map(|e| e.as_str().unwrap())
        .collect();
    assert_eq!(errors.len(), 5);
    let split: Value = serde_json::from_str(&run(&["distance", "--decompose_errors"])).unwrap();
    assert_eq!(split["graphlike_distance"], 5);
    let dem = tmp("distance.dem");
    ok(&["analyze_errors", "--out", &dem], &circuit);
    assert_eq!(
        serde_json::from_str::<Value>(&run(&["distance", "--dem", &dem])).unwrap(),
        report
    );
    let filter = tmp("filter.dem");
    let lines: String = errors.iter().map(|e| format!("error(1) {e}\n")).collect();
    std::fs::write(&filter, lines).unwrap();
    let explained = run(&["explain_errors", "--dem_filter", &filter]);
    let expected = rusq_stab::explain_shortest_graphlike_error(&c, true, false).unwrap();
    assert_eq!(explained, text(expected));

    // No observable, no distance.
    let (success, _, err) = rusq(&["distance"], b"M(0.1) 0\nDETECTOR rec[-1]");
    assert!(!success && err.contains("no "), "{err}");
}

const SWEEP: &[&str] = &[
    "collect",
    "--code",
    "surface_code",
    "--task",
    "rotated_memory_x",
    "--distance",
    "3,5",
    "--rounds",
    "2d",
    "--p",
    "0.003,0.01",
    "--decoder",
    "matching,bposd max_iter=5",
    "--max_shots",
    "15000",
    "--max_errors",
    "200",
];

/// (metadata, decoder, shots, errors) of each line `rusq collect` prints.
fn collected(out: &[u8]) -> Vec<(String, String, u64, u64)> {
    let lines = std::str::from_utf8(out).unwrap().lines();
    lines
        .map(|l| {
            let v: Value = serde_json::from_str(l).unwrap();
            let decoder = v["decoder"].as_str().unwrap().to_string();
            let n = |k: &str| v[k].as_u64().unwrap();
            (v["metadata"].to_string(), decoder, n("shots"), n("errors"))
        })
        .collect()
}

#[test]
fn collect_sweeps_and_survives_being_killed() {
    let whole = collected(&ok(SWEEP, b""));
    assert_eq!(whole.len(), 8);
    assert_eq!(whole[1].1, "bposd max_iter=5");
    let first = r#"{"code":"surface_code:rotated_memory_x","d":3,"p":0.003,"r":6}"#;
    assert_eq!(whole[0].0, first);
    assert!(whole.iter().all(|w| w.3 >= 200 || w.2 == 15_360));

    let file = tmp("sweep.csv");
    let _ = std::fs::remove_file(&file);
    let args = [SWEEP, &["--save", &file, "--threads", "2"]].concat();
    let mut killed = 0;
    for ms in [30, 60, 90, 120] {
        let mut child = Command::new(env!("CARGO_BIN_EXE_rusq"))
            .args(&args)
            .stdout(Stdio::null())
            .stderr(Stdio::null())
            .spawn()
            .unwrap();
        std::thread::sleep(std::time::Duration::from_millis(ms));
        killed += child.try_wait().unwrap().is_none() as u32;
        let _ = child.kill();
        child.wait().unwrap();
    }
    assert!(killed > 0);
    assert_eq!(collected(&ok(&args, b"")), whole);
    let stats = rusq_decode::collect::read_stats(&std::fs::read_to_string(&file).unwrap()).unwrap();
    let mut saved: Vec<_> = stats.values().map(|s| (s.shots, s.errors)).collect();
    let mut expected: Vec<_> = whole.iter().map(|w| (w.2, w.3)).collect();
    saved.sort();
    expected.sort();
    assert_eq!(saved, expected);
}

#[test]
fn collect_reads_circuits_from_files() {
    let dir = tmp("circuits");
    std::fs::create_dir_all(&dir).unwrap();
    let circuit = "X_ERROR(0.1) 0\nM 0\nDETECTOR rec[-1]\nOBSERVABLE_INCLUDE(0) rec[-1]\n\
                   X_ERROR(0.25) 1\nM 1\nOBSERVABLE_INCLUDE(0) rec[-1]";
    for name in ["d=3,p=0.01,b=X.stim", "plain.stim", "notes.txt"] {
        std::fs::write(format!("{dir}/{name}"), circuit).unwrap();
    }
    let found = collected(&ok(
        &["collect", "--in", &dir, "--max_shots", "100000"],
        b"",
    ));
    let metadata: Vec<&str> = found.iter().map(|f| f.0.as_str()).collect();
    let plain = json_path(&format!("{dir}/plain.stim"));
    assert_eq!(metadata, [r#"{"b":"X","d":3,"p":0.01}"#, &plain]);
    // The detector gives the first error away, the second one is not seen: 25% errors.
    for (_, _, shots, errors) in &found {
        assert!((*errors as f64 / *shots as f64 - 0.25).abs() < 0.01);
    }
    let one = format!("{dir}/plain.stim");
    let one = collected(&ok(
        &["collect", "--in", &one, "--max_shots", "100000"],
        b"",
    ));
    assert_eq!(one[..], found[1..]);

    for (args, message) in [
        (vec!["--in", &dir], "--max_shots is required"),
        (
            vec!["--in", &dir, "--max_shots", "9", "--p", "0.1"],
            "--p is for generated",
        ),
        (
            vec!["--in", "/no/such.stim", "--max_shots", "9"],
            "/no/such.stim",
        ),
        (
            vec!["--in", &dir, "--max_shots", "9", "--decoder", "x"],
            "unknown decoder",
        ),
        (vec!["--max_shots", "9"], "--code is required"),
    ] {
        let (success, _, err) = rusq(&[&["collect"], &args[..]].concat(), b"");
        assert!(!success && err.contains(message), "{err}");
    }
    let bad = SWEEP.iter().map(|a| if *a == "2d" { "2x" } else { *a });
    let (success, _, err) = rusq(&bad.collect::<Vec<_>>(), b"");
    assert!(!success && err.contains("--rounds: '2x'"), "{err}");
}

fn json_path(path: &str) -> String {
    serde_json::json!({ "path": path }).to_string()
}

#[test]
fn diagram_draws_the_circuit() {
    let circuit = b"H 0\nCX 0 1\nM 0 1\n";
    let text = "q0: -H-@-M:rec[0]-\n       |\nq1: ---X-M:rec[1]-\n";
    assert_eq!(ok(&["diagram"], circuit), text.as_bytes());
    let file = tmp("diagram.svg");
    ok(
        &["diagram", "--type", "timeline-svg", "--out", &file],
        circuit,
    );
    let svg = std::fs::read_to_string(&file).unwrap();
    assert!(svg.starts_with("<svg ") && svg.contains(">M:rec[1]</text>"));
    for (args, input) in [
        (vec!["diagram", "--type", "match-graph"], &b"H 0"[..]),
        (vec!["diagram"], b"DETECTOR rec[-1]"),
        (vec!["diagram", "--shots", "3"], b"H 0"),
    ] {
        assert!(!rusq(&args, input).0, "{args:?}");
    }
}

/// The shell commands in `docs/guide.md` work, and print what the guide shows.
#[test]
fn the_commands_of_the_guide_work() {
    let guide = concat!(env!("CARGO_MANIFEST_DIR"), "/../docs/guide.md");
    let guide = std::fs::read_to_string(guide).unwrap();
    let dir = tmp("guide");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let bin = std::path::Path::new(env!("CARGO_BIN_EXE_rusq"));
    let path = format!("{}:/usr/bin:/bin", bin.parent().unwrap().display());
    let mut ran = 0;
    for block in guide.split("```sh\n").skip(1) {
        let (script, rest) = block.split_once("```\n").unwrap();
        if script.starts_with("cd ") {
            continue; // how to install
        }
        let mut sh = Command::new("sh");
        let sh = sh
            .args(["-ec", script])
            .current_dir(&dir)
            .env("PATH", &path);
        let out = sh.output().unwrap();
        let error = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success(), "{script}\n{error}");
        if let Some(expected) = rest.trim_start().strip_prefix("```text\n") {
            let expected = expected.split_once("```").unwrap().0;
            assert_eq!(String::from_utf8_lossy(&out.stdout), expected, "{script}");
        }
        ran += 1;
    }
    assert!(ran >= 4, "{ran}");
}

//! The experiment runner: counts against sampling and decoding by hand, the same with any
//! number of threads and any interruptions; the file it saves to, good and bad.

use rusq_decode::collect::{CollectOptions, Task, TaskStats, collect, read_stats};
use rusq_decode::{DecoderSpec, sample_and_count_logical_errors};
use rusq_stab::{BATCH_SHOTS, Noise, generate};
use std::path::PathBuf;
use std::time::Duration;

const BATCH: u64 = BATCH_SHOTS as u64;

fn task(d: u32, p: f64, decoder: &str) -> Task {
    let noise = Noise {
        after_clifford_depolarization: p,
        before_round_data_depolarization: p,
        before_measure_flip_probability: p,
        after_reset_flip_probability: p,
    };
    Task {
        circuit: generate("surface_code:rotated_memory_z", d, d as u64, noise).unwrap(),
        decoder: decoder.parse().unwrap(),
        metadata: format!("{{\"d\":{d},\"p\":{p},\"note\":\"a, \\\"b\\\"\"}}"),
    }
}

/// A file that does not exist yet, deleted at the end.
struct TempFile(PathBuf);

impl TempFile {
    fn new(name: &str) -> TempFile {
        let path = format!("rusq_collect_{}_{name}.csv", std::process::id());
        let path = std::env::temp_dir().join(path);
        let _ = std::fs::remove_file(&path);
        TempFile(path)
    }
    fn text(&self) -> String {
        std::fs::read_to_string(&self.0).unwrap()
    }
}

impl Drop for TempFile {
    fn drop(&mut self) {
        let _ = std::fs::remove_file(&self.0);
    }
}

fn options(max_shots: u64, max_errors: Option<u64>) -> CollectOptions {
    CollectOptions {
        max_shots,
        max_errors,
        seed: 5,
        ..CollectOptions::default()
    }
}

fn run(tasks: &[Task], o: &CollectOptions) -> Vec<TaskStats> {
    collect(tasks, o, |_, _| Ok(())).unwrap()
}

fn counts(stats: &[TaskStats]) -> Vec<(u64, u64)> {
    stats.iter().map(|s| (s.shots, s.errors)).collect()
}

/// Errors in the first `batches` batches of a task, without the runner.
fn by_hand(task: &Task, batches: u64) -> u64 {
    let decoder = task.decoder.for_circuit(&task.circuit).unwrap();
    let (shots, seed) = ((batches * BATCH) as usize, task.sampling_seed(5));
    sample_and_count_logical_errors(&decoder, &task.circuit, shots, seed, 2).unwrap()
}

#[test]
fn stops_at_the_first_batch_that_reaches_a_limit() {
    let tasks = [
        task(3, 0.01, "matching"),
        task(5, 0.004, "matching_correlated"),
        task(3, 0.002, "bposd max_iter=10"),
    ];
    let found = run(&tasks, &options(40_000, Some(300)));
    let mut by_errors = 0;
    for (t, s) in tasks.iter().zip(&found) {
        let batches = s.shots / BATCH;
        assert_eq!(s.shots % BATCH, 0);
        assert_eq!(s.errors, by_hand(t, batches));
        if s.errors >= 300 {
            assert!(by_hand(t, batches - 1) < 300);
            by_errors += 1;
        } else {
            assert_eq!(batches, 40_000_u64.div_ceil(BATCH));
        }
        assert!(s.seconds > 0.0);
        assert!((s.rate() - s.errors as f64 / s.shots as f64).abs() < 1e-15);
    }
    assert_eq!(by_errors, 1, "{found:?}");
    // Reaching the limit exactly is enough.
    let exactly = options(40_000, Some(found[0].errors));
    assert_eq!(counts(&run(&tasks[..1], &exactly)), counts(&found[..1]));
    // Nothing to do.
    assert_eq!(counts(&run(&tasks[..1], &options(0, None))), [(0, 0)]);
    assert_eq!(counts(&run(&tasks[..1], &options(9999, Some(0)))), [(0, 0)]);
    assert!(run(&[], &options(9999, None)).is_empty());
}

#[test]
fn threads_do_not_change_the_counts() {
    let tasks = [task(3, 0.01, "matching"), task(5, 0.008, "matching")];
    for limits in [(100_000, Some(777)), (30_000, None), (1, None)] {
        let expected = counts(&run(&tasks, &options(limits.0, limits.1)));
        for threads in [1, 2, 3, 13, 64] {
            for save_every in [0, 3, 10_000] {
                let o = CollectOptions {
                    threads,
                    save_every: Duration::from_millis(save_every),
                    ..options(limits.0, limits.1)
                };
                assert_eq!(counts(&run(&tasks, &o)), expected, "{threads} {save_every}");
            }
        }
    }
}

#[test]
fn an_interrupted_run_ends_with_the_same_counts() {
    let tasks = [
        task(3, 0.01, "matching"),
        task(3, 0.01, "matching_correlated"),
        task(5, 0.004, "matching"),
    ];
    let whole = run(&tasks, &options(60_000, Some(400)));
    let file = TempFile::new("interrupted");
    let o = CollectOptions {
        save: Some(file.0.clone()),
        save_every: Duration::ZERO,
        threads: 2,
        ..options(60_000, Some(400))
    };
    let mut stops = 0;
    let last = loop {
        // Stopped at the third report, again and again.
        let mut reports = 0;
        let result = collect(&tasks, &o, |_, _| {
            reports += 1;
            if reports == 5 {
                return Err("stop".into());
            }
            Ok(())
        });
        match result {
            Ok(found) => break found,
            Err(e) => assert_eq!(e, "stop"),
        }
        stops += 1;
        assert!(stops < 1000);
    };
    assert!(stops > 5, "{stops}");
    assert_eq!(counts(&last), counts(&whole));
    let saved = read_stats(&file.text()).unwrap();
    assert_eq!(saved.len(), 3);
    for (t, s) in tasks.iter().zip(&whole) {
        let row = saved[&t.id(5)];
        assert_eq!((row.shots, row.errors), (s.shots, s.errors));
    }

    // Everything is there: nothing runs, nothing is written, all is reported.
    let before = file.text();
    let mut reports = Vec::new();
    let again = collect(&tasks, &o, |i, s| {
        reports.push((i, s.shots));
        Ok(())
    });
    assert_eq!(counts(&again.unwrap()), counts(&whole));
    assert_eq!(reports.iter().map(|r| r.0).collect::<Vec<_>>(), [0, 1, 2]);
    assert_eq!(file.text(), before);

    // Higher limits continue; another seed starts from zero.
    let more = CollectOptions {
        max_shots: 90_000,
        max_errors: Some(900),
        ..o.clone()
    };
    let expected = counts(&run(&tasks, &options(90_000, Some(900))));
    assert_eq!(counts(&run(&tasks, &more)), expected);
    let other = CollectOptions { seed: 6, ..more };
    let other = counts(&run(&tasks, &other));
    assert_ne!(other, expected);
    assert_eq!(read_stats(&file.text()).unwrap().len(), 6);
}

#[test]
fn tasks_are_told_apart_and_compare_well() {
    let t = task(3, 0.01, "matching");
    let decoder = task(3, 0.01, "matching_correlated");
    let circuit = task(3, 0.02, "matching");
    let circuit = Task {
        metadata: t.metadata.clone(),
        ..circuit
    };
    let metadata = Task {
        metadata: "{}".into(),
        ..t.clone()
    };
    let ids = [
        t.id(0),
        t.id(1),
        decoder.id(0),
        circuit.id(0),
        metadata.id(0),
    ];
    let distinct: std::collections::HashSet<&String> = ids.iter().collect();
    assert_eq!(distinct.len(), ids.len());
    // The same shots for every decoder, others for every circuit and seed.
    assert_eq!(t.sampling_seed(0), decoder.sampling_seed(0));
    assert_ne!(t.sampling_seed(0), circuit.sampling_seed(0));
    assert_ne!(t.sampling_seed(0), t.sampling_seed(1));
    // A task given twice is counted once.
    let file = TempFile::new("twice");
    let o = CollectOptions {
        save: Some(file.0.clone()),
        ..options(5000, None)
    };
    let found = counts(&run(&[t.clone(), t], &o));
    assert_eq!(found[0], found[1]);
    assert_eq!(file.text().lines().count(), 2);
    let quoted = r#","{""d"":3,""p"":0.01,""note"":""a, \""b\""""}","#;
    assert!(file.text().contains(quoted), "{}", file.text());
}

/// Files written today must be found again by later versions.
#[test]
fn ids_do_not_change_between_versions() {
    let t = Task {
        circuit: rusq_stab::Circuit::from_stim_str("X_ERROR(0.1) 0\nM 0").unwrap(),
        decoder: "bposd osd_order=3 max_iter=7".parse().unwrap(),
        metadata: "{\"d\":3}".into(),
    };
    // From an FNV-1a 128 written in Python, over "circuit\0decoder\0metadata\0seed".
    assert_eq!(t.id(9), "d0f2ed97b04ff249acd7408bbb165519");
    assert_eq!(t.sampling_seed(9), 0xdac7c6b1c9aa3840);
}

#[test]
fn bad_files_are_refused_and_left_alone() {
    let t = [task(3, 0.01, "matching")];
    let id = t[0].id(5);
    let header = "shots,errors,discards,seconds,decoder,strong_id,json_metadata\n";
    for (name, text, message) in [
        (
            "cut",
            format!("{header}1024,3,0,0.1,matching,{id},{{}}"),
            "not complete",
        ),
        (
            "edited",
            format!("{header}1000,3,0,0.1,matching,{id},{{}}\n"),
            "multiple of 1024",
        ),
        ("columns", "shots,errors\n".into(), "no column 'seconds'"),
        (
            "number",
            format!("{header}1024,x,0,0.1,m,{id},\n"),
            "line 2: not a row",
        ),
        (
            "short",
            format!("{header}1024,3,0,0.1,m,a,\n\n1024\n"),
            "line 4: not a row",
        ),
        ("other", "hello\n".into(), "no column"),
        (
            "large",
            format!("{header}{0},3,0,0,m,a,\n{0},3,0,0,m,a,\n", u64::MAX),
            "line 3",
        ),
    ] {
        let file = TempFile::new(name);
        std::fs::write(&file.0, &text).unwrap();
        let o = CollectOptions {
            save: Some(file.0.clone()),
            ..options(5000, None)
        };
        let e = collect(&t, &o, |_, _| Ok(())).unwrap_err();
        assert!(e.contains(message), "{name}: {e}");
        assert_eq!(file.text(), text);
    }
    let o = CollectOptions {
        save: Some("/no/such/directory/x.csv".into()),
        ..options(5000, None)
    };
    assert!(collect(&t, &o, |_, _| Ok(())).is_err());
}

#[test]
fn rows_of_other_programs_are_kept() {
    // As sinter writes them, with a quoted header field and custom counts.
    let file = TempFile::new("sinter");
    let theirs = "     shots,    errors,  discards, seconds,decoder,strong_id,json_metadata,custom_counts\n\
                  \x20      100,         3,         0,    1.50,pymatching,ab,\"{\"\"d\"\":3,\"\"p\"\":0.1}\",\"{\"\"x\"\":1}\"\n\
                  \x20      200,         4,         0,    0.25,pymatching,ab,\"{\"\"d\"\":3,\"\"p\"\":0.1}\",\n";
    std::fs::write(&file.0, theirs).unwrap();
    let o = CollectOptions {
        save: Some(file.0.clone()),
        ..options(5000, None)
    };
    run(&[task(3, 0.01, "matching")], &o);
    assert!(file.text().starts_with(theirs));
    let stats = read_stats(&file.text()).unwrap();
    assert_eq!(stats.len(), 2);
    let ab = stats["ab"];
    assert_eq!((ab.shots, ab.errors, ab.seconds), (300, 7, 1.75));
}

#[test]
fn a_file_changed_by_someone_else_stops_the_run() {
    let file = TempFile::new("shared");
    let o = CollectOptions {
        save: Some(file.0.clone()),
        save_every: Duration::ZERO,
        ..options(200_000, None)
    };
    let mut first = true;
    let result = collect(&[task(3, 0.01, "matching")], &o, |_, _| {
        if std::mem::take(&mut first) {
            let text = file.text() + "1024,0,0,0.1,m,other,{}\n";
            std::fs::write(&file.0, text).unwrap();
        }
        Ok(())
    });
    assert!(result.unwrap_err().contains("another program"));
}

#[test]
fn unusable_tasks_are_refused() {
    let mut t = task(3, 0.01, "matching");
    t.metadata = "{\n}".into();
    let refused = |t: Task| collect(&[t], &options(5000, None), |_, _| Ok(())).unwrap_err();
    assert!(refused(t).contains("one line"));
    // No error model: the message names the task.
    let e = refused(Task {
        circuit: rusq_stab::Circuit::from_stim_str("H 0\nM 0\nDETECTOR rec[-1]").unwrap(),
        decoder: "matching".parse().unwrap(),
        metadata: "{\"code\":\"color\"}".into(),
    });
    assert!(e.contains("task 1 ({\"code\":\"color\"})"), "{e}");
}

#[test]
fn decoder_names() {
    let parse = |s: &str| s.parse::<DecoderSpec>();
    let spec = parse(" relay  num_sets=5 gamma0=0.2 ").unwrap();
    assert_eq!(spec.to_string(), "relay gamma0=0.2 num_sets=5");
    assert_eq!(parse(&spec.to_string()).unwrap(), spec);
    for (text, message) in [
        ("", "needs a name"),
        ("mwpm", "unknown decoder 'mwpm' (matching, "),
        (
            "matching max_iter=3",
            "max_iter does not apply to the decoder matching",
        ),
        ("bposd max_iter", "expected option=value"),
        ("bposd max_iter=1 max_iter=2", "given twice"),
    ] {
        let e = parse(text).unwrap_err();
        assert!(e.contains(message), "{e}");
    }
    let circuit = task(3, 0.01, "matching").circuit;
    for (text, message) in [
        ("bposd max_iter=x", "max_iter: 'x' is not a valid value"),
        ("bposd osd_method=osd9", "osd_method: unknown 'osd9'"),
        ("relay gamma0=x", "gamma0"),
    ] {
        let e = parse(text).unwrap().for_circuit(&circuit).err().unwrap();
        assert!(e.contains(message), "{e}");
    }
}

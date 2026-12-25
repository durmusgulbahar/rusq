//! The `rusq` command line: sampling, detector error models and decoding of `.stim`
//! circuits and `.dem` models, with Stim's and PyMatching's command names, flags and
//! result formats, plus JSON reports for scripts and agents. `rusq help` lists it all.

use rusq_decode::collect::{CollectOptions, Task, collect};
use rusq_decode::{AnyDecoder, Decoder, DecoderSpec};
use rusq_stab::dem::explain::{explain_errors, search_options};
use rusq_stab::dem::target_name;
use rusq_stab::diagram::{timeline_svg, timeline_text};
use rusq_stab::formats::{Format, Layout, ShotWriter, read_shots, rows_to_shots};
use rusq_stab::{
    BATCH_SHOTS, Circuit, Dem, DemInstruction, DemOptions, Noise, detector_error_model, generate,
    sample_detectors_range, sample_measurements, shortest_graphlike_error,
};
use serde_json::{Value, json};
use std::collections::HashMap;
use std::io::{BufWriter, Read, Write};
use std::time::Instant;

const HELP: &str = "\
rusq: QEC sampling, detector error models and decoding.
Commands, flags and result formats follow Stim's and PyMatching's command lines.

USAGE: rusq <command> [--flag value ...]     (--flag=value works too)

  gen             Generate a circuit (Stim's `gen`).
                  --code surface_code|repetition_code|color_code --task NAME
                  --distance D --rounds R [--after_clifford_depolarization p]
                  [--before_round_data_depolarization p] [--before_measure_flip_probability p]
                  [--after_reset_flip_probability p] [--out FILE]
  sample          Sample measurement results (Stim's `sample`).
                  [--in FILE] [--out FILE] [--out_format 01] [--shots 1] [--seed S]
  detect          Sample detection events and observable flips (Stim's `detect`).
                  [--in FILE] [--out FILE] [--out_format 01] [--shots 1] [--seed S]
                  [--append_observables] [--obs_out FILE] [--obs_out_format 01] [--threads T]
  analyze_errors  Detector error model of a circuit (Stim's `analyze_errors`).
                  [--in FILE] [--out FILE] [--decompose_errors] [--fold_loops]
                  [--allow_gauge_detectors] [--approximate_disjoint_errors [p]]
                  [--ignore_decomposition_failures]
                  [--block_decompose_from_introducing_remnant_edges]
  explain_errors  The faults in a circuit behind each error of its detector error model
                  (Stim's `explain_errors`). [--in FILE] [--out FILE] [--single]
                  [--dem_filter FILE]
  distance        The smallest set of errors, with at most two detectors each, that flips
                  an observable unnoticed: a bound on the distance. Prints JSON.
                  --in FILE | --dem FILE, [--decompose_errors] (also split larger errors)
  diagram         A picture of a circuit (Stim's `diagram`). [--in FILE] [--out FILE]
                  [--type timeline-text|timeline-svg]
  convert         Convert result data between formats (Stim's `convert`).
                  [--in FILE] [--out FILE] --in_format F --out_format F
                  and the bit layout: --num_measurements N --num_detectors N
                  --num_observables N | --bits_per_shot N | --dem FILE | --circuit FILE
                  [--types MDL]; [--obs_out FILE] [--obs_out_format 01]
  predict         Decode detection events into observable predictions (PyMatching's
                  `predict`). --dem FILE [--in FILE] [--in_format 01] [--out FILE]
                  [--out_format 01] [--in_includes_appended_observables] [--threads T]
                  [decoder flags]
  count_mistakes  Decode and count wrong predictions (PyMatching's `count_mistakes`).
                  The flags of `predict`, plus [--obs_in FILE] [--obs_in_format 01].
                  Prints 'MISTAKES / SHOTS'.
  estimate        Sample, decode and count logical errors of a circuit, batch by batch.
                  Prints JSON. [--in FILE] --shots N [--seed S] [--threads T]
                  [decoder flags]
  collect         Logical error rates of many circuits and decoders, saved as they come in
                  and resumed from the file. Prints a line of JSON for each. The file has
                  sinter's CSV format (`sinter plot --in FILE` draws it).
                  --max_shots N [--max_errors N] [--save FILE.csv] [--seed 0] [--threads T]
                  [--decoder LIST], as in
                  \"matching,bposd max_iter=30 osd_method=osd_cs osd_order=5\"
                  Circuits, from files: --in FILE_OR_DIRECTORY (names like d=5,p=0.01.stim
                  become the metadata); or generated: --code, --task as for `gen`,
                  --distance LIST --p LIST (every noise parameter of `gen`)
                  [--rounds R] (a number, d or 3d; default d)
  stats           Prints JSON counts of a circuit (--in FILE) or a model (--dem FILE).
  help            This text.

Decoder flags: --decoder matching|matching_correlated|bposd|relay (default matching).
  bposd: [--max_iter 0 (= number of columns)] [--osd_method osd0|osd_cs|osd_e]
         [--osd_order 0] [--ms_scaling_factor 1]
  relay: [--pre_iter 80] [--num_sets 300] [--set_max_iter 60] [--stop_nconv 1]
         [--gamma0 0.1]
Formats: 01, b8, r8, hits, dets, ptb64 (`stim help formats`).
Files default to stdin/stdout. A seed makes results reproducible; they do not
depend on --threads (default: all cores). Without --seed, the seed is taken from the
clock and reported by --json.
--json: a JSON report on stderr (data stays on stdout); errors as {\"error\": ...}.
";

/// Parsed `--flag value` pairs. Flags without a value hold "".
struct Args {
    command: String,
    flags: HashMap<String, String>,
}

/// Flags that take no value.
const SWITCHES: &[&str] = &[
    "append_observables",
    "decompose_errors",
    "fold_loops",
    "allow_gauge_detectors",
    "ignore_decomposition_failures",
    "block_decompose_from_introducing_remnant_edges",
    "in_includes_appended_observables",
    "single",
    "json",
];

fn parse_args(argv: &[String]) -> Result<Args, String> {
    let Some(command) = argv.first() else {
        return Ok(Args {
            command: "help".into(),
            flags: HashMap::new(),
        });
    };
    let mut flags = HashMap::new();
    let mut i = 1;
    while i < argv.len() {
        let Some(flag) = argv[i].strip_prefix("--") else {
            return Err(format!("expected a --flag, got '{}'", argv[i]));
        };
        let (name, value) = match flag.split_once('=') {
            Some((n, v)) => (n.to_string(), v.to_string()),
            None if SWITCHES.contains(&flag) => (flag.to_string(), String::new()),
            // Stim's optional value: the flag alone means 1.
            None if flag == "approximate_disjoint_errors" => {
                match argv.get(i + 1).filter(|v| v.parse::<f64>().is_ok()) {
                    Some(v) => {
                        i += 1;
                        (flag.to_string(), v.clone())
                    }
                    None => (flag.to_string(), "1".to_string()),
                }
            }
            None => {
                let v = argv
                    .get(i + 1)
                    .filter(|v| !v.starts_with("--"))
                    .ok_or_else(|| format!("--{flag} needs a value"))?;
                i += 1;
                (flag.to_string(), v.clone())
            }
        };
        if flags.insert(name.clone(), value).is_some() {
            return Err(format!("--{name} given twice"));
        }
        i += 1;
    }
    Ok(Args {
        command: command.clone(),
        flags,
    })
}

impl Args {
    /// Fails on flags the command does not know (typos would be silently ignored).
    fn allow(&self, known: &[&str]) -> Result<(), String> {
        for f in self.flags.keys() {
            if f != "json" && !known.contains(&f.as_str()) {
                return Err(format!(
                    "unknown flag --{f} for '{}' (see `rusq help`)",
                    self.command
                ));
            }
        }
        Ok(())
    }
    fn get(&self, name: &str) -> Option<&str> {
        self.flags.get(name).map(String::as_str)
    }
    fn has(&self, name: &str) -> bool {
        self.flags.contains_key(name)
    }
    fn num<T: std::str::FromStr>(&self, name: &str, default: Option<T>) -> Result<T, String> {
        match self.get(name) {
            Some(v) => v
                .parse()
                .map_err(|_| format!("--{name}: '{v}' is not a valid number")),
            None => default.ok_or_else(|| format!("--{name} is required")),
        }
    }
    fn format(&self, name: &str) -> Result<Format, String> {
        Format::from_name(self.get(name).unwrap_or("01"))
    }
    fn seed(&self) -> Result<u64, String> {
        match self.get("seed") {
            Some(_) => self.num("seed", None),
            None => Ok(rusq_stab::rng::random_seed()),
        }
    }
    fn threads(&self) -> Result<usize, String> {
        let all = std::thread::available_parallelism().map_or(1, |n| n.get());
        Ok(self.num("threads", Some(all))?.max(1))
    }
}

fn read_input(path: Option<&str>) -> Result<Vec<u8>, String> {
    let mut data = Vec::new();
    match path {
        None | Some("-") => std::io::stdin()
            .read_to_end(&mut data)
            .map(|_| ())
            .map_err(|e| format!("stdin: {e}"))?,
        Some(p) => data = std::fs::read(p).map_err(|e| format!("{p}: {e}"))?,
    }
    Ok(data)
}

fn read_text(path: Option<&str>) -> Result<String, String> {
    String::from_utf8(read_input(path)?).map_err(|_| "the input is not UTF-8 text".to_string())
}

fn output(path: Option<&str>) -> Result<Box<dyn Write>, String> {
    Ok(match path {
        None | Some("-") => Box::new(BufWriter::new(std::io::stdout().lock())),
        Some(p) => Box::new(BufWriter::new(
            std::fs::File::create(p).map_err(|e| format!("{p}: {e}"))?,
        )),
    })
}

fn io(e: std::io::Error) -> String {
    format!("write failed: {e}")
}

fn read_circuit(path: Option<&str>) -> Result<Circuit, String> {
    Circuit::from_stim_str(&read_text(path)?).map_err(|e| e.to_string())
}

fn read_dem(path: &str) -> Result<Dem, String> {
    Dem::from_dem_str(&read_text(Some(path))?)
}

/// Detector and observable counts of a model, as Stim counts them: one past the
/// largest index used anywhere. `repeat` blocks are not expanded.
fn dem_counts(dem: &Dem) -> Result<(usize, usize), String> {
    let c = dem.counts()?;
    Ok((c.num_detectors as usize, c.num_observables as usize))
}

// ------------------------------------------------------------------ decoders

/// Of the commands that decode with one decoder: --decoder and its options.
const DECODER_FLAGS: &[&str] = &[
    "decoder",
    "max_iter",
    "osd_method",
    "osd_order",
    "ms_scaling_factor",
    "pre_iter",
    "num_sets",
    "set_max_iter",
    "stop_nconv",
    "gamma0",
];

fn decoder_spec(a: &Args) -> Result<DecoderSpec, String> {
    let given = DecoderSpec::option_names().filter_map(|o| Some((o.into(), a.get(o)?.into())));
    DecoderSpec::new(a.get("decoder").unwrap_or("matching"), given.collect())
}

/// Decodes `events` (one list of fired detectors per shot) on `threads` threads, in order.
fn decode_all(
    decoder: &AnyDecoder,
    events: &[Vec<usize>],
    threads: usize,
) -> Result<Vec<u64>, String> {
    let chunk = events.len().div_ceil(threads).max(1);
    std::thread::scope(|scope| {
        let handles: Vec<_> = events
            .chunks(chunk)
            .map(|part| {
                let mut d = decoder.clone();
                scope.spawn(move || {
                    part.iter()
                        .map(|e| d.decode(e))
                        .collect::<Result<Vec<u64>, String>>()
                })
            })
            .collect();
        let mut out = Vec::with_capacity(events.len());
        for h in handles {
            out.extend(h.join().unwrap()?);
        }
        Ok(out)
    })
}

// ------------------------------------------------------------------ commands

/// Runs a command; returns the JSON report (printed with --json) or an error.
fn run(a: &Args) -> Result<Value, String> {
    match a.command.as_str() {
        "help" | "--help" | "-h" => {
            print!("{HELP}");
            Ok(Value::Null)
        }
        "gen" => cmd_gen(a),
        "sample" => cmd_sample(a),
        "detect" => cmd_detect(a),
        "analyze_errors" => cmd_analyze_errors(a),
        "explain_errors" => cmd_explain_errors(a),
        "distance" => cmd_distance(a),
        "diagram" => cmd_diagram(a),
        "convert" => cmd_convert(a),
        "predict" | "count_mistakes" => cmd_predict(a),
        "estimate" => cmd_estimate(a),
        "collect" => cmd_collect(a),
        "stats" => cmd_stats(a),
        other => Err(format!("unknown command '{other}' (see `rusq help`)")),
    }
}

fn cmd_gen(a: &Args) -> Result<Value, String> {
    let noise_flags = [
        "after_clifford_depolarization",
        "before_round_data_depolarization",
        "before_measure_flip_probability",
        "after_reset_flip_probability",
    ];
    let mut known = vec!["code", "task", "distance", "rounds", "out"];
    known.extend(noise_flags);
    a.allow(&known)?;
    let code = a.get("code").ok_or("--code is required")?;
    let task = a.get("task").ok_or("--task is required")?;
    let noise = Noise {
        after_clifford_depolarization: a.num(noise_flags[0], Some(0.0))?,
        before_round_data_depolarization: a.num(noise_flags[1], Some(0.0))?,
        before_measure_flip_probability: a.num(noise_flags[2], Some(0.0))?,
        after_reset_flip_probability: a.num(noise_flags[3], Some(0.0))?,
    };
    let circuit = generate(
        &format!("{code}:{task}"),
        a.num("distance", None)?,
        a.num("rounds", None)?,
        noise,
    )?;
    let mut out = output(a.get("out"))?;
    writeln!(out, "{circuit}").map_err(io)?;
    out.flush().map_err(io)?;
    Ok(stats_json(&circuit))
}

fn stats_json(c: &Circuit) -> Value {
    let s = c.stats();
    json!({
        "num_qubits": s.num_qubits,
        "num_measurements": s.num_measurements,
        "num_detectors": s.num_detectors,
        "num_observables": s.num_observables,
        "num_ticks": s.num_ticks,
    })
}

fn cmd_stats(a: &Args) -> Result<Value, String> {
    a.allow(&["in", "dem"])?;
    let report = if let Some(path) = a.get("dem") {
        let dem = read_dem(path)?;
        let c = dem.counts()?;
        json!({"num_detectors": c.num_detectors, "num_observables": c.num_observables,
               "num_errors": c.num_errors})
    } else {
        stats_json(&read_circuit(a.get("in"))?)
    };
    println!("{report}");
    Ok(Value::Null)
}

fn cmd_sample(a: &Args) -> Result<Value, String> {
    a.allow(&["in", "out", "out_format", "shots", "seed"])?;
    let circuit = read_circuit(a.get("in"))?;
    let (shots, seed, format) = (
        a.num::<usize>("shots", Some(1))?,
        a.seed()?,
        a.format("out_format")?,
    );
    let t = Instant::now();
    let samples = sample_measurements(&circuit, shots, seed)?;
    let n = samples.num_measurements;
    let mut w = ShotWriter::new(format, Layout::measurements(n), output(a.get("out"))?);
    let rows: Vec<&[u64]> = (0..n).map(|m| samples.row(m)).collect();
    let per = n.div_ceil(64);
    let packed = rows_to_shots(&rows, shots);
    for s in 0..shots {
        w.write_packed(&packed[s * per..(s + 1) * per])
            .map_err(io)?;
    }
    w.finish().map_err(io)?;
    Ok(json!({"shots": shots, "seed": seed, "num_measurements": n,
              "seconds": t.elapsed().as_secs_f64()}))
}

fn cmd_detect(a: &Args) -> Result<Value, String> {
    a.allow(&[
        "in",
        "out",
        "out_format",
        "shots",
        "seed",
        "append_observables",
        "obs_out",
        "obs_out_format",
        "threads",
    ])?;
    let circuit = read_circuit(a.get("in"))?;
    let (shots, seed, threads) = (a.num::<usize>("shots", Some(1))?, a.seed()?, a.threads()?);
    let s = circuit.stats();
    let (nd, no) = (s.num_detectors as usize, s.num_observables as usize);
    let append = a.has("append_observables");
    let layout = if append {
        Layout::detectors(nd, no)
    } else {
        Layout::detectors(nd, 0)
    };
    let mut w = ShotWriter::new(a.format("out_format")?, layout, output(a.get("out"))?);
    let mut obs_w = match a.get("obs_out") {
        Some(p) => Some(ShotWriter::new(
            a.format("obs_out_format")?,
            Layout(vec![('L', no)]),
            output(Some(p))?,
        )),
        None => None,
    };
    let t = Instant::now();
    let (mut events, mut flips) = (0u64, 0u64);
    let batches = shots.div_ceil(BATCH_SHOTS);
    let (per, obs_per) = (layout_bits(nd, no, append).div_ceil(64), no.div_ceil(64));
    // `threads` batches at a time, sampled in parallel and written in order.
    for first in (0..batches).step_by(threads.max(1)) {
        let group = first..first.saturating_add(threads.max(1)).min(batches);
        let samples: Vec<_> = std::thread::scope(|scope| {
            let handles: Vec<_> = group
                .map(|b| {
                    let range = b * BATCH_SHOTS..((b + 1) * BATCH_SHOTS).min(shots);
                    let c = &circuit;
                    scope.spawn(move || sample_detectors_range(c, range, seed))
                })
                .collect();
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        for batch in samples {
            let batch = batch?;
            let obs_rows: Vec<&[u64]> = (0..no).map(|k| batch.observable_row(k)).collect();
            let mut rows: Vec<&[u64]> = (0..nd).map(|d| batch.detector_row(d)).collect();
            if append {
                rows.extend(&obs_rows);
            }
            events += (0..nd).map(|d| batch.detector_count(d)).sum::<u64>();
            let mut any = vec![0u64; batch.shots.div_ceil(64)];
            for row in &obs_rows {
                any.iter_mut().zip(*row).for_each(|(a, r)| *a |= r);
            }
            flips += any.iter().map(|w| w.count_ones() as u64).sum::<u64>();
            let packed = rows_to_shots(&rows, batch.shots);
            let obs_packed = rows_to_shots(&obs_rows, batch.shots);
            for s in 0..batch.shots {
                w.write_packed(&packed[s * per..(s + 1) * per])
                    .map_err(io)?;
                if let Some(o) = obs_w.as_mut() {
                    o.write_packed(&obs_packed[s * obs_per..(s + 1) * obs_per])
                        .map_err(io)?;
                }
            }
        }
    }
    w.finish().map_err(io)?;
    if let Some(o) = obs_w {
        o.finish().map_err(io)?;
    }
    Ok(
        json!({"shots": shots, "seed": seed, "num_detectors": nd, "num_observables": no,
              "detection_events": events, "shots_with_observable_flips": flips,
              "seconds": t.elapsed().as_secs_f64()}),
    )
}

fn layout_bits(nd: usize, no: usize, append: bool) -> usize {
    nd + if append { no } else { 0 }
}

fn cmd_analyze_errors(a: &Args) -> Result<Value, String> {
    a.allow(&[
        "in",
        "out",
        "decompose_errors",
        "fold_loops",
        "allow_gauge_detectors",
        "approximate_disjoint_errors",
        "ignore_decomposition_failures",
        "block_decompose_from_introducing_remnant_edges",
    ])?;
    let circuit = read_circuit(a.get("in"))?;
    let opts = DemOptions {
        decompose_errors: a.has("decompose_errors"),
        fold_loops: a.has("fold_loops"),
        allow_gauge_detectors: a.has("allow_gauge_detectors"),
        approximate_disjoint_errors: a.num("approximate_disjoint_errors", Some(0.0))?,
        ignore_decomposition_failures: a.has("ignore_decomposition_failures"),
        block_decomposition_from_introducing_remnant_edges: a
            .has("block_decompose_from_introducing_remnant_edges"),
    };
    let t = Instant::now();
    let dem = detector_error_model(&circuit, &opts)?;
    let mut out = output(a.get("out"))?;
    writeln!(out, "{dem}").map_err(io)?;
    out.flush().map_err(io)?;
    let (nd, no) = dem_counts(&dem)?;
    Ok(json!({"num_detectors": nd, "num_observables": no,
              "instructions": dem.instructions.len(), "seconds": t.elapsed().as_secs_f64()}))
}

fn cmd_explain_errors(a: &Args) -> Result<Value, String> {
    a.allow(&["in", "out", "single", "dem_filter"])?;
    let circuit = read_circuit(a.get("in"))?;
    let filter = a.get("dem_filter").map(read_dem).transpose()?;
    let t = Instant::now();
    let found = explain_errors(&circuit, filter.as_ref(), a.has("single"))?;
    let mut out = output(a.get("out"))?;
    for e in &found {
        writeln!(out, "{e}").map_err(io)?;
    }
    out.flush().map_err(io)?;
    let unexplained = found.iter().filter(|e| e.faults.is_empty()).count();
    Ok(json!({"errors": found.len(), "unexplained": unexplained,
              "seconds": t.elapsed().as_secs_f64()}))
}

fn cmd_distance(a: &Args) -> Result<Value, String> {
    a.allow(&["in", "dem", "decompose_errors"])?;
    let split = a.has("decompose_errors");
    let dem = if let Some(path) = a.get("dem") {
        read_dem(path)?
    } else {
        let opts = DemOptions {
            decompose_errors: split,
            ..search_options()
        };
        detector_error_model(&read_circuit(a.get("in"))?, &opts)?
    };
    let found = shortest_graphlike_error(&dem, !split)?;
    let names = |i: &DemInstruction| match i {
        DemInstruction::Error { targets, .. } => {
            let names: Vec<String> = targets.iter().map(|&t| target_name(t)).collect();
            names.join(" ")
        }
        _ => String::new(),
    };
    let errors: Vec<String> = found.instructions.iter().map(names).collect();
    println!(
        "{}",
        json!({"graphlike_distance": errors.len(), "errors": errors})
    );
    Ok(Value::Null)
}

fn cmd_diagram(a: &Args) -> Result<Value, String> {
    a.allow(&["in", "out", "type"])?;
    let circuit = read_circuit(a.get("in"))?;
    let picture = match a.get("type").unwrap_or("timeline-text") {
        "timeline-text" => timeline_text(&circuit)? + "\n",
        "timeline-svg" => timeline_svg(&circuit)?,
        other => {
            return Err(format!(
                "unknown --type '{other}' (timeline-text, timeline-svg)"
            ));
        }
    };
    let mut out = output(a.get("out"))?;
    out.write_all(picture.as_bytes()).map_err(io)?;
    out.flush().map_err(io)?;
    Ok(json!({"num_qubits": circuit.stats().num_qubits}))
}

/// The bit layout of result data, from explicit counts, a model or a circuit.
fn layout_from_flags(a: &Args) -> Result<Layout, String> {
    let counted = ["num_measurements", "num_detectors", "num_observables"];
    if counted.iter().any(|f| a.has(f)) {
        let mut groups = Vec::new();
        for (c, f) in ['M', 'D', 'L'].into_iter().zip(counted) {
            let n = a.num(f, Some(0))?;
            if n > 0 {
                groups.push((c, n));
            }
        }
        return Ok(Layout(groups));
    }
    if a.has("bits_per_shot") {
        return Ok(Layout::measurements(a.num("bits_per_shot", None)?));
    }
    if let Some(p) = a.get("dem") {
        let (nd, no) = dem_counts(&read_dem(p)?)?;
        return Ok(Layout::detectors(nd, no));
    }
    if let Some(p) = a.get("circuit") {
        let s = read_circuit(Some(p))?.stats();
        let types = a
            .get("types")
            .ok_or("--circuit needs --types (e.g. M, D, DL)")?;
        let mut groups = Vec::new();
        for c in types.chars() {
            let n = match c {
                'M' => s.num_measurements,
                'D' => s.num_detectors,
                'L' => s.num_observables,
                _ => return Err(format!("--types: unknown type '{c}' (M, D, L)")),
            };
            groups.push((c, n as usize));
        }
        return Ok(Layout(groups));
    }
    Err(
        "give the bit layout: --num_measurements/--num_detectors/--num_observables, \
         --bits_per_shot, --dem or --circuit with --types"
            .to_string(),
    )
}

fn cmd_convert(a: &Args) -> Result<Value, String> {
    a.allow(&[
        "in",
        "out",
        "in_format",
        "out_format",
        "num_measurements",
        "num_detectors",
        "num_observables",
        "bits_per_shot",
        "dem",
        "circuit",
        "types",
        "obs_out",
        "obs_out_format",
    ])?;
    let layout = layout_from_flags(a)?;
    let in_format = Format::from_name(a.get("in_format").ok_or("--in_format is required")?)?;
    let out_format = Format::from_name(a.get("out_format").ok_or("--out_format is required")?)?;
    let shots = read_shots(in_format, &read_input(a.get("in"))?, &layout)?;
    // With --obs_out, the observable bits go to their own file.
    let obs: usize = layout.0.iter().filter(|g| g.0 == 'L').map(|g| g.1).sum();
    let split = a.has("obs_out") && obs > 0;
    let main_layout = if split {
        Layout(layout.0.iter().filter(|g| g.0 != 'L').copied().collect())
    } else {
        layout.clone()
    };
    let mut w = ShotWriter::new(out_format, main_layout, output(a.get("out"))?);
    let mut obs_w = if split {
        Some(ShotWriter::new(
            a.format("obs_out_format")?,
            Layout(vec![('L', obs)]),
            output(a.get("obs_out"))?,
        ))
    } else {
        None
    };
    for shot in &shots {
        if let Some(o) = obs_w.as_mut() {
            // Observables are the last group of a layout made from flags.
            let (main, l) = split_observables(&layout, shot);
            w.write_shot(&main).map_err(io)?;
            o.write_shot(&l).map_err(io)?;
        } else {
            w.write_shot(shot).map_err(io)?;
        }
    }
    w.finish().map_err(io)?;
    if let Some(o) = obs_w {
        o.finish().map_err(io)?;
    }
    Ok(json!({"shots": shots.len(), "bits_per_shot": layout.bits()}))
}

fn split_observables(layout: &Layout, shot: &[bool]) -> (Vec<bool>, Vec<bool>) {
    let (mut main, mut obs) = (Vec::new(), Vec::new());
    let mut i = 0;
    for &(c, n) in &layout.0 {
        let part = &shot[i..i + n];
        if c == 'L' {
            obs.extend_from_slice(part)
        } else {
            main.extend_from_slice(part)
        }
        i += n;
    }
    (main, obs)
}

fn cmd_predict(a: &Args) -> Result<Value, String> {
    let counting = a.command == "count_mistakes";
    let mut known = vec![
        "dem",
        "in",
        "in_format",
        "out",
        "out_format",
        "in_includes_appended_observables",
        "threads",
    ];
    if counting {
        known.extend(["obs_in", "obs_in_format"]);
    }
    known.extend(DECODER_FLAGS);
    a.allow(&known)?;
    let dem = read_dem(a.get("dem").ok_or("--dem is required")?)?;
    let (nd, no) = dem_counts(&dem)?;
    if no > 64 {
        return Err(format!("{no} observables; the decoders handle at most 64"));
    }
    let appended = a.has("in_includes_appended_observables");
    let in_layout = Layout::detectors(nd, if appended { no } else { 0 });
    let shots = read_shots(
        a.format("in_format")?,
        &read_input(a.get("in"))?,
        &in_layout,
    )?;
    let events: Vec<Vec<usize>> = shots
        .iter()
        .map(|s| (0..nd).filter(|&d| s[d]).collect())
        .collect();
    let spec = decoder_spec(a)?;
    let decoder = spec.for_dem(&dem)?;
    let t = Instant::now();
    let predictions = decode_all(&decoder, &events, a.threads()?)?;
    let seconds = t.elapsed().as_secs_f64();
    let mask = |s: &[bool]| (0..no).fold(0u64, |m, k| m | (s[k] as u64) << k);
    if !counting {
        let mut w = ShotWriter::new(
            a.format("out_format")?,
            Layout(vec![('L', no)]),
            output(a.get("out"))?,
        );
        for p in &predictions {
            let bits: Vec<bool> = (0..no).map(|k| p >> k & 1 == 1).collect();
            w.write_shot(&bits).map_err(io)?;
        }
        w.finish().map_err(io)?;
        return Ok(json!({"shots": shots.len(), "decoder": spec.name(), "seconds": seconds}));
    }
    let actual: Vec<u64> = if let Some(p) = a.get("obs_in") {
        let obs = read_shots(
            a.format("obs_in_format")?,
            &read_input(Some(p))?,
            &Layout(vec![('L', no)]),
        )?;
        obs.iter().map(|s| mask(s)).collect()
    } else if appended {
        shots.iter().map(|s| mask(&s[nd..])).collect()
    } else {
        return Err("count_mistakes needs --obs_in or --in_includes_appended_observables".into());
    };
    if actual.len() != predictions.len() {
        return Err(format!(
            "{} shots of detection events but {} of observables",
            predictions.len(),
            actual.len()
        ));
    }
    let mistakes = predictions
        .iter()
        .zip(&actual)
        .filter(|(p, a)| p != a)
        .count();
    let mut out = output(a.get("out"))?;
    writeln!(out, "{mistakes} / {}", predictions.len()).map_err(io)?;
    out.flush().map_err(io)?;
    Ok(
        json!({"shots": predictions.len(), "mistakes": mistakes, "decoder": spec.name(),
              "seconds": seconds}),
    )
}

fn cmd_estimate(a: &Args) -> Result<Value, String> {
    let mut known = vec!["in", "shots", "seed", "threads"];
    known.extend(DECODER_FLAGS);
    a.allow(&known)?;
    let circuit = read_circuit(a.get("in"))?;
    let (shots, seed, threads) = (a.num::<usize>("shots", None)?, a.seed()?, a.threads()?);
    let spec = decoder_spec(a)?;
    let t = Instant::now();
    let decoder = spec.for_circuit(&circuit)?;
    let setup = t.elapsed().as_secs_f64();
    let errors =
        rusq_decode::sample_and_count_logical_errors(&decoder, &circuit, shots, seed, threads)?;
    let rate = errors as f64 / shots.max(1) as f64;
    let report = json!({
        "shots": shots,
        "errors": errors,
        "logical_error_rate": rate,
        "standard_error": (rate * (1.0 - rate) / shots.max(1) as f64).sqrt(),
        "decoder": spec.name(),
        "seed": seed,
        "threads": threads,
        "setup_seconds": setup,
        "seconds": t.elapsed().as_secs_f64(),
        "circuit": stats_json(&circuit),
    });
    println!("{report}");
    Ok(Value::Null)
}

/// A comma-separated list.
fn list<T: std::str::FromStr>(name: &str, text: &str) -> Result<Vec<T>, String> {
    let item = |s: &str| {
        let bad = |_| format!("--{name}: '{s}' is not a valid value");
        s.trim().parse().map_err(bad)
    };
    text.split(',').map(item).collect()
}

/// `d=5,p=0.01.stim` -> {"d": 5, "p": 0.01}; other names -> {"path": name}. Like sinter.
fn metadata_from_name(path: &std::path::Path) -> Value {
    let name = path.file_stem().unwrap_or_default().to_string_lossy();
    let pair = |s: &str| {
        let (k, v) = s.split_once('=')?;
        let v = match (v.parse::<i64>(), v.parse::<f64>()) {
            (Ok(i), _) => json!(i),
            (_, Ok(x)) if x.is_finite() => json!(x),
            _ => json!(v),
        };
        Some((k.to_string(), v))
    };
    let pairs: Option<serde_json::Map<String, Value>> = name.split(',').map(pair).collect();
    pairs.map_or_else(|| json!({"path": path.to_string_lossy()}), Value::Object)
}

/// The circuits of `rusq collect`, each with its metadata.
fn circuits_to_collect(a: &Args) -> Result<Vec<(Circuit, Value)>, String> {
    let mut out = Vec::new();
    if let Some(path) = a.get("in") {
        for f in ["code", "task", "distance", "rounds", "p"] {
            if a.has(f) {
                return Err(format!("--{f} is for generated circuits, not for --in"));
            }
        }
        let mut paths = vec![std::path::PathBuf::from(path)];
        if paths[0].is_dir() {
            let io = |e: std::io::Error| format!("{path}: {e}");
            let entries = std::fs::read_dir(path).map_err(io)?;
            let entries: Result<Vec<_>, _> = entries.map(|e| e.map(|e| e.path())).collect();
            paths = entries.map_err(io)?;
            paths.retain(|p| p.extension().is_some_and(|e| e == "stim"));
            paths.sort();
            if paths.is_empty() {
                return Err(format!("{path}: no .stim files"));
            }
        }
        for p in paths {
            let circuit = read_circuit(Some(&p.to_string_lossy()))?;
            out.push((circuit, metadata_from_name(&p)));
        }
        return Ok(out);
    }
    let (code, task): (String, String) = (a.num("code", None)?, a.num("task", None)?);
    let name = format!("{code}:{task}");
    let rounds = a.get("rounds").unwrap_or("d");
    for d in list::<u32>("distance", &a.num::<String>("distance", None)?)? {
        let bad = |_| format!("--rounds: '{rounds}' is not a number, d or a multiple like 3d");
        let r = match rounds.strip_suffix('d') {
            Some("") => d as u64,
            Some(k) => k.parse::<u64>().map_err(bad)?.saturating_mul(d as u64),
            None => rounds.parse().map_err(bad)?,
        };
        for p in list::<f64>("p", &a.num::<String>("p", None)?)? {
            let noise = Noise {
                after_clifford_depolarization: p,
                before_round_data_depolarization: p,
                before_measure_flip_probability: p,
                after_reset_flip_probability: p,
            };
            let circuit = generate(&name, d, r, noise)?;
            let metadata = json!({"code": name, "d": d, "r": r, "p": p});
            out.push((circuit, metadata));
        }
    }
    Ok(out)
}

fn cmd_collect(a: &Args) -> Result<Value, String> {
    a.allow(&[
        "in",
        "code",
        "task",
        "distance",
        "rounds",
        "p",
        "decoder",
        "max_shots",
        "max_errors",
        "save",
        "seed",
        "threads",
    ])?;
    let mut tasks = Vec::new();
    let mut labels = Vec::new();
    let decoders: Vec<DecoderSpec> = a
        .get("decoder")
        .unwrap_or("matching")
        .split(',')
        .map(str::parse)
        .collect::<Result<_, _>>()?;
    for (circuit, metadata) in circuits_to_collect(a)? {
        for decoder in &decoders {
            tasks.push(Task {
                circuit: circuit.clone(),
                decoder: decoder.clone(),
                metadata: metadata.to_string(),
            });
            labels.push(metadata.clone());
        }
    }
    let options = CollectOptions {
        max_shots: a.num("max_shots", None)?,
        max_errors: a
            .get("max_errors")
            .map(|_| a.num("max_errors", None))
            .transpose()?,
        save: a.get("save").map(Into::into),
        seed: a.num("seed", Some(0))?,
        threads: a.threads()?,
        ..CollectOptions::default()
    };
    let t = Instant::now();
    let count = tasks.len();
    let found = collect(&tasks, &options, |i, s| {
        let (n, metadata, decoder) = (i + 1, &tasks[i].metadata, &tasks[i].decoder);
        let (shots, errors) = (s.shots, s.errors);
        eprintln!("[{n}/{count}] {metadata} {decoder}: {errors} errors in {shots} shots");
        Ok(())
    })?;
    let mut out = output(None)?;
    for ((task, metadata), s) in tasks.iter().zip(labels).zip(&found) {
        let line = json!({
            "metadata": metadata,
            "decoder": task.decoder.to_string(),
            "shots": s.shots,
            "errors": s.errors,
            "logical_error_rate": s.rate(),
            "standard_error": s.standard_error(),
            "seconds": s.seconds,
        });
        writeln!(out, "{line}").map_err(io)?;
    }
    out.flush().map_err(io)?;
    Ok(
        json!({"tasks": count, "seed": options.seed, "threads": options.threads,
              "seconds": t.elapsed().as_secs_f64()}),
    )
}

fn main() {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let json_mode = argv.iter().any(|a| a == "--json");
    let result = parse_args(&argv).and_then(|a| run(&a));
    match result {
        Ok(report) => {
            if json_mode && !report.is_null() {
                eprintln!("{report}");
            }
        }
        Err(e) => {
            if json_mode {
                eprintln!("{}", json!({ "error": e }));
            } else {
                eprintln!("rusq: {e}");
            }
            std::process::exit(1);
        }
    }
}

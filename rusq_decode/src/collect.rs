//! Experiments: logical error rates of many circuits and decoders, with a stopping rule,
//! saved while they run and resumed where they stopped.
//!
//! The results depend only on the tasks, the seed and the limits. Not on the number of
//! threads, and not on interruptions: a run that is stopped and resumed counts the same
//! errors as one that was not.
//!
//! The file is a CSV file in the format of Stim's `sinter`, so `sinter plot` and
//! `sinter.read_stats_from_csv_files` read it. Its rows add up: a task gets a new row
//! each time its progress is saved.
//!
//! ```
//! use rusq_decode::collect::{CollectOptions, Task, collect};
//! use rusq_stab::{Noise, generate};
//!
//! let noise = Noise { before_round_data_depolarization: 0.1, ..Noise::default() };
//! let task = |d: u32| Task {
//!     circuit: generate("repetition_code:memory", d, 3, noise).unwrap(),
//!     decoder: "matching".parse().unwrap(),
//!     metadata: format!("{{\"d\":{d}}}"),
//! };
//! let options = CollectOptions { max_shots: 100_000, max_errors: Some(500), ..Default::default() };
//! let found = collect(&[task(3), task(7)], &options, |_, _| Ok(())).unwrap();
//! assert!(found[0].errors >= 500 && found[1].rate() < found[0].rate());
//! ```

use crate::{AnyDecoder, Decoder, DecoderSpec, count_logical_errors};
use rusq_stab::{BATCH_SHOTS, Circuit, sample_detectors_range};
use std::collections::HashMap;
use std::fs::{File, OpenOptions};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::sync::Mutex;
use std::time::{Duration, Instant};

const HEADER: &str =
    "     shots,    errors,  discards, seconds,decoder,strong_id,json_metadata,custom_counts\n";

/// One circuit with one decoder.
#[derive(Clone, Debug)]
pub struct Task {
    pub circuit: Circuit,
    pub decoder: DecoderSpec,
    /// What the task is, as a JSON object on one line: `{"d":5,"p":0.001}`. Copied to the
    /// file; `sinter plot` takes the axes and the curves from it.
    pub metadata: String,
}

/// FNV-1a, 128 bits: short, and the same in every version of this program.
fn hash(text: &str) -> u128 {
    text.bytes()
        .fold(0x6c62272e07bb014262b821756295c58d, |h, b| {
            (h ^ b as u128).wrapping_mul(0x0000000001000000000000000000013b)
        })
}

impl Task {
    /// Identifies the task in a file: a hash of its circuit, decoder, metadata and seed.
    /// Changing any of them starts a new count.
    pub fn id(&self, seed: u64) -> String {
        let (circuit, decoder, metadata) = (&self.circuit, &self.decoder, &self.metadata);
        let hash = hash(&format!("{circuit}\0{decoder}\0{metadata}\0{seed}"));
        format!("{hash:032x}")
    }

    /// The seed its shots are sampled with. Different circuits get independent shots;
    /// different decoders get the same shots of a circuit, so that they compare well.
    pub fn sampling_seed(&self, seed: u64) -> u64 {
        hash(&format!("{}\0{seed}", self.circuit)) as u64
    }
}

#[derive(Clone, Debug)]
pub struct CollectOptions {
    /// Shots per task, rounded up to whole batches of [`BATCH_SHOTS`].
    pub max_shots: u64,
    /// Stop a task after the first batch in which its errors reach this number.
    pub max_errors: Option<u64>,
    /// File to continue from, if it exists, and to save to.
    pub save: Option<PathBuf>,
    /// How often to save and to report progress.
    pub save_every: Duration,
    pub seed: u64,
    pub threads: usize,
}

impl Default for CollectOptions {
    fn default() -> Self {
        CollectOptions {
            max_shots: 1_000_000,
            max_errors: None,
            save: None,
            save_every: Duration::from_secs(10),
            seed: 0,
            threads: std::thread::available_parallelism().map_or(1, |n| n.get()),
        }
    }
}

/// How far a task has come.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct TaskStats {
    pub shots: u64,
    pub errors: u64,
    /// Time spent sampling and decoding, added up over the threads.
    pub seconds: f64,
}

impl TaskStats {
    /// Logical errors per shot.
    pub fn rate(&self) -> f64 {
        self.errors as f64 / self.shots.max(1) as f64
    }
    pub fn standard_error(&self) -> f64 {
        let rate = self.rate();
        (rate * (1.0 - rate) / self.shots.max(1) as f64).sqrt()
    }
}

/// Runs the tasks one after the other, each on all threads, and returns the counts for
/// each. `progress` is called with the index and the counts of a task whenever they have
/// been saved, and once for a task that has nothing left to do; an error from it stops
/// the run (what is saved stays).
pub fn collect(
    tasks: &[Task],
    options: &CollectOptions,
    mut progress: impl FnMut(usize, &TaskStats) -> Result<(), String>,
) -> Result<Vec<TaskStats>, String> {
    let mut file = options.save.as_deref().map(SaveFile::open).transpose()?;
    let mut known = HashMap::new();
    if let Some(f) = &mut file {
        known = std::mem::take(&mut f.found);
    }
    if let Some(t) = tasks.iter().find(|t| t.metadata.contains(['\n', '\r'])) {
        return Err(format!("metadata must be on one line: {:?}", t.metadata));
    }
    let batch = BATCH_SHOTS as u64;
    let max_batches = options.max_shots.div_ceil(batch);
    let mut all = Vec::new();
    for (index, task) in tasks.iter().enumerate() {
        let id = task.id(options.seed);
        let mut stats: TaskStats = known.get(&id).copied().unwrap_or_default();
        if !stats.shots.is_multiple_of(batch) {
            let shots = stats.shots;
            return Err(format!(
                "task {id}: the file has {shots} shots, not a multiple of {batch}; it was not \
                 written by this program or was edited"
            ));
        }
        let errors_left = |s: &TaskStats| match options.max_errors {
            Some(max) => max.saturating_sub(s.errors),
            None => u64::MAX,
        };
        let mut decoder = None;
        while stats.shots / batch < max_batches && errors_left(&stats) > 0 {
            if decoder.is_none() {
                let context = |e| format!("task {} ({}): {e}", index + 1, task.metadata);
                decoder = Some(task.decoder.for_circuit(&task.circuit).map_err(context)?);
            }
            let new = run_batches(
                decoder.as_ref().expect("just made"),
                (&task.circuit, task.sampling_seed(options.seed)),
                stats.shots / batch..max_batches,
                errors_left(&stats),
                options,
            )?;
            stats.shots += new.shots;
            stats.errors += new.errors;
            stats.seconds += new.seconds;
            if let Some(f) = &mut file {
                f.append(&new, &task.decoder, &id, &task.metadata)?;
            }
            progress(index, &stats)?;
        }
        if decoder.is_none() {
            progress(index, &stats)?;
        }
        known.insert(id, stats);
        all.push(stats);
    }
    Ok(all)
}

/// What the threads of [`run_batches`] share.
#[derive(Default)]
struct Shared {
    /// Errors in each batch handed out so far; None while a thread works on it.
    batches: Vec<Option<u64>>,
    /// The batches before this one are done and counted in `errors`.
    counted: usize,
    errors: u64,
    seconds: f64,
    stop: bool,
}

/// Samples and decodes batches from `range` in order, until it is used up, `max_errors`
/// are found or it is time to save (at least one batch). Which batches count does not
/// depend on the threads: always the first ones, up to the one that reaches `max_errors`.
fn run_batches(
    decoder: &AnyDecoder,
    (circuit, seed): (&Circuit, u64),
    range: std::ops::Range<u64>,
    max_errors: u64,
    options: &CollectOptions,
) -> Result<TaskStats, String> {
    let start = Instant::now();
    let shared = Mutex::new(Shared::default());
    let left = range.end - range.start;
    let worker = |mut decoder: AnyDecoder| -> Result<(), String> {
        loop {
            let k = {
                let mut s = shared.lock().unwrap();
                let k = s.batches.len();
                let late = k > 0 && start.elapsed() >= options.save_every;
                if s.stop || late || k as u64 == left {
                    return Ok(());
                }
                s.batches.push(None);
                k
            };
            let begin = Instant::now();
            let errors = count_batch(&mut decoder, circuit, range.start + k as u64, seed);
            let mut s = shared.lock().unwrap();
            s.stop |= errors.is_err();
            s.batches[k] = Some(errors?);
            s.seconds += begin.elapsed().as_secs_f64();
            while !s.stop && s.counted < s.batches.len() {
                let Some(errors) = s.batches[s.counted] else {
                    break;
                };
                s.counted += 1;
                s.errors += errors;
                s.stop = s.errors >= max_errors;
            }
        }
    };
    std::thread::scope(|scope| {
        let threads = (options.threads.max(1) as u64).min(left);
        let handles: Vec<_> = (0..threads)
            .map(|_| scope.spawn(|| worker(decoder.clone())))
            .collect();
        let mut results = handles.into_iter().map(|h| h.join().unwrap());
        results.try_for_each(|r| r)
    })?;
    let s = shared.into_inner().unwrap();
    Ok(TaskStats {
        shots: (s.counted * BATCH_SHOTS) as u64,
        errors: s.errors,
        seconds: s.seconds,
    })
}

fn count_batch(
    decoder: &mut impl Decoder,
    circuit: &Circuit,
    batch: u64,
    seed: u64,
) -> Result<u64, String> {
    let start = usize::try_from(batch * BATCH_SHOTS as u64).map_err(|e| e.to_string())?;
    let samples = sample_detectors_range(circuit, start..start + BATCH_SHOTS, seed)?;
    count_logical_errors(decoder, &samples)
}

// ------------------------------------------------------------------ file

/// The CSV file, open for appending.
struct SaveFile {
    path: PathBuf,
    file: File,
    /// Its length after our last write.
    len: u64,
    /// The counts for each task it had when it was opened.
    found: HashMap<String, TaskStats>,
}

impl SaveFile {
    fn open(path: &Path) -> Result<SaveFile, String> {
        let name = path.display();
        let io = |e: std::io::Error| format!("{name}: {e}");
        let mut file = OpenOptions::new()
            .read(true)
            .append(true)
            .create(true)
            .open(path)
            .map_err(io)?;
        let mut text = String::new();
        file.read_to_string(&mut text).map_err(io)?;
        if text.is_empty() {
            file.write_all(HEADER.as_bytes()).map_err(io)?;
            text = HEADER.into();
        }
        Ok(SaveFile {
            path: path.into(),
            found: read_stats(&text).map_err(|e| format!("{name}: {e}"))?,
            file,
            len: text.len() as u64,
        })
    }

    fn append(
        &mut self,
        new: &TaskStats,
        decoder: &DecoderSpec,
        id: &str,
        metadata: &str,
    ) -> Result<(), String> {
        let name = self.path.display();
        let io = |e: std::io::Error| format!("{name}: {e}");
        // Two runs with the same tasks would count the same shots twice.
        if self.file.metadata().map_err(io)?.len() != self.len {
            return Err(format!(
                "{name}: another program has changed this file; use one file for each run"
            ));
        }
        let line = format!(
            "{:>10},{:>10},{:>10},{:>8.3},{decoder},{id},\"{}\",\n",
            new.shots,
            new.errors,
            0,
            new.seconds,
            metadata.replace('"', "\"\"")
        );
        self.file.write_all(line.as_bytes()).map_err(io)?;
        self.len += line.len() as u64;
        Ok(())
    }
}

/// Adds up the rows of each task (by `strong_id`) of a CSV file written by [`collect`] or
/// by sinter.
pub fn read_stats(text: &str) -> Result<HashMap<String, TaskStats>, String> {
    if !text.ends_with('\n') {
        return Err("the last line is not complete; delete it to continue".into());
    }
    let mut lines = text.lines();
    let header = fields(lines.next().unwrap_or_default());
    let column = |name: &str| {
        let at = header.iter().position(|h| h.trim() == name);
        at.ok_or_else(|| format!("no column '{name}' in the first line"))
    };
    let (shots, errors, seconds) = (column("shots")?, column("errors")?, column("seconds")?);
    let id = column("strong_id")?;
    let mut found: HashMap<String, TaskStats> = HashMap::new();
    for (i, line) in lines.enumerate().filter(|(_, l)| !l.trim().is_empty()) {
        let bad = || format!("line {}: not a row of results", i + 2);
        let row = fields(line);
        let field = |k: usize| row.get(k).map(|f| f.trim()).ok_or_else(bad);
        let s = found.entry(field(id)?.to_string()).or_default();
        let number = |k: usize| field(k)?.parse::<u64>().map_err(|_| bad());
        s.shots = s.shots.checked_add(number(shots)?).ok_or_else(bad)?;
        s.errors = s.errors.checked_add(number(errors)?).ok_or_else(bad)?;
        s.seconds += field(seconds)?.parse::<f64>().map_err(|_| bad())?;
    }
    Ok(found)
}

/// The fields of one CSV line. Quotes protect commas; a doubled quote is a quote.
fn fields(line: &str) -> Vec<String> {
    let mut out = vec![String::new()];
    let mut quoted = false;
    let mut chars = line.chars().peekable();
    while let Some(c) = chars.next() {
        let field = out.last_mut().expect("starts with one");
        match c {
            '"' if quoted && chars.peek() == Some(&'"') => {
                chars.next();
                field.push('"');
            }
            '"' => quoted = !quoted,
            ',' if !quoted => out.push(String::new()),
            _ => field.push(c),
        }
    }
    out
}

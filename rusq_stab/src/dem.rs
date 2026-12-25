//! Detector error models (DEM): which independent error mechanisms flip which
//! detectors and observables, and with what probability.
//!
//! [`detector_error_model`] follows Stim's `ErrorAnalyzer`: the circuit is run
//! backwards, tracking for every qubit which detectors/observables an X or a Z
//! error at that point would flip ("sensitivities"). Each noise channel then adds
//! its error mechanisms; mechanisms with the same symptoms (and tag) are merged
//! with `p = p1 (1 - p2) + p2 (1 - p1)`. The output equals Stim's
//! `Circuit.detector_error_model(..., flatten_loops=True)`: same mechanisms,
//! same probabilities, same order, same decomposition into graphlike parts.
//! With [`DemOptions::fold_loops`] REPEAT blocks become DEM `repeat` blocks, as Stim's
//! `flatten_loops=False` does: a "hare" analyzer runs ahead through the loop until the
//! sensitivities repeat up to a shift of detectors (tortoise-and-hare), and the periodic
//! part of the loop is analyzed once. Then the time and memory of a DEM grow with the
//! period of a loop, not its length. [`Dem::flattened`] expands the blocks again.
//!
//! Targets use Stim's encoding: detectors are their index, observables have the
//! top bit set, and the separator `^` between decomposed parts is `u64::MAX`.
//! Sorting targets as plain integers therefore gives Stim's order.

// Tables indexed by bitmasks of basis errors mirror Stim's code; index loops read clearer.
#![allow(clippy::needless_range_loop)]

pub mod explain;

use crate::circuit::{Circuit, Instruction, Item, TARGET_PAULI_X_BIT, TARGET_PAULI_Z_BIT, Target};
use crate::gates::{Gate, IS_UNITARY, frame_matrix};
use crate::limits::{MAX_ANALYSIS_WORK, MAX_BLOCK_DEPTH, check_memory, check_work, max_memory};
use crate::tableau::{combine_terms, disjoint_pair_segments, products};
use crate::text::format_number;
use std::cell::Cell;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::fmt;
use std::rc::Rc;

pub const OBSERVABLE_BIT: u64 = 1 << 63;
pub const SEPARATOR: u64 = u64::MAX;

pub fn is_detector(t: u64) -> bool {
    t & OBSERVABLE_BIT == 0
}
pub fn is_observable(t: u64) -> bool {
    t != SEPARATOR && t & OBSERVABLE_BIT != 0
}

/// One line of a detector error model.
#[derive(Clone, Debug, PartialEq)]
pub enum DemInstruction {
    /// An independent error mechanism. Targets are sorted inside each part;
    /// parts are separated by [`SEPARATOR`].
    Error {
        probability: f64,
        targets: Vec<u64>,
        tag: String,
    },
    Detector {
        coords: Vec<f64>,
        target: u64,
        tag: String,
    },
    LogicalObservable {
        target: u64,
        tag: String,
    },
    ShiftDetectors {
        coords: Vec<f64>,
        shift: u64,
        tag: String,
    },
    /// `count` repetitions of `body` (from [`DemOptions::fold_loops`]).
    Repeat {
        count: u64,
        body: Dem,
        tag: String,
    },
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Dem {
    pub instructions: Vec<DemInstruction>,
}

/// Options, with Stim's names and defaults (all off).
#[derive(Clone, Copy, Debug, Default)]
pub struct DemOptions {
    /// Split every error into graphlike parts (at most two detectors each).
    pub decompose_errors: bool,
    /// Turn non-deterministic detectors into 50% errors instead of failing.
    pub allow_gauge_detectors: bool,
    /// Largest probability of a disjoint channel (PAULI_CHANNEL_2, ELSE chains,
    /// heralded channels...) that may be approximated as independent errors. 0 = never.
    pub approximate_disjoint_errors: f64,
    /// Keep errors that fail to decompose instead of failing.
    pub ignore_decomposition_failures: bool,
    /// Only decompose `A B C D` into `A B ^ C D` if both parts exist elsewhere.
    pub block_decomposition_from_introducing_remnant_edges: bool,
    /// Fold REPEAT blocks into `repeat` blocks (Stim's `flatten_loops=False`).
    pub fold_loops: bool,
}

/// The largest detector index: 2^63 and up collide with the observable bit and the
/// separator. Observables stop one short: `L` 2^63 - 1 would be the separator.
pub const MAX_DETECTOR_ID: u64 = OBSERVABLE_BIT - 1;

/// The most instructions [`Dem::flattened`] expands a model into. A distance-25 memory
/// experiment of 1000 rounds has some 3 * 10^7.
pub const MAX_FLATTENED: u64 = 1 << 26;

/// Sizes of a detector error model, from [`Dem::counts`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DemCounts {
    /// One past the largest detector index, shifts applied.
    pub num_detectors: u64,
    /// One past the largest observable index.
    pub num_observables: u64,
    /// Error instructions, `repeat` blocks counted in full (saturating).
    pub num_errors: u64,
}

impl Dem {
    /// Whether the model has `repeat` blocks.
    pub fn has_repeats(&self) -> bool {
        self.instructions
            .iter()
            .any(|i| matches!(i, DemInstruction::Repeat { .. }))
    }

    /// The detector shift of the whole model, `repeat` blocks counted in full; saturates
    /// at `u64::MAX` rather than overflow.
    pub fn total_detector_shift(&self) -> u64 {
        self.instructions
            .iter()
            .map(|i| match i {
                DemInstruction::ShiftDetectors { shift, .. } => *shift,
                DemInstruction::Repeat { count, body, .. } => {
                    count.saturating_mul(body.total_detector_shift())
                }
                _ => 0,
            })
            .fold(0, u64::saturating_add)
    }

    /// Instructions of the model with `repeat` blocks expanded, plus one per iteration of
    /// each block (so that empty or nested blocks still count): the work of walking it.
    /// Saturates.
    pub fn expanded_len(&self) -> u128 {
        self.instructions
            .iter()
            .map(|i| match i {
                DemInstruction::Repeat { count, body, .. } => (*count as u128)
                    .saturating_mul(body.expanded_len().saturating_add(1))
                    .saturating_add(1),
                _ => 1,
            })
            .fold(0, u128::saturating_add)
    }

    /// Detectors, observables and error instructions, as Stim counts them (one past the
    /// largest index used anywhere, shifts applied), computed without expanding `repeat`
    /// blocks. Fails if a shifted detector index reaches 2^63.
    pub fn counts(&self) -> Result<DemCounts, String> {
        // (detector shift, one past the largest shifted detector, observables, errors),
        // relative to the start of `dem`; u128, so nothing overflows before the check.
        fn walk(dem: &Dem) -> (u128, u128, u128, u128) {
            let (mut shift, mut dets, mut obs, mut errors) = (0u128, 0u128, 0u128, 0u128);
            let target = |t: u64, shift: u128, dets: &mut u128, obs: &mut u128| {
                if is_detector(t) {
                    *dets = (*dets).max(shift + t as u128 + 1);
                } else if is_observable(t) {
                    *obs = (*obs).max((t & !OBSERVABLE_BIT) as u128 + 1);
                }
            };
            for inst in &dem.instructions {
                match inst {
                    DemInstruction::Error { targets, .. } => {
                        errors += 1;
                        targets
                            .iter()
                            .for_each(|&t| target(t, shift, &mut dets, &mut obs));
                    }
                    DemInstruction::Detector { target: t, .. }
                    | DemInstruction::LogicalObservable { target: t, .. } => {
                        target(*t, shift, &mut dets, &mut obs)
                    }
                    DemInstruction::ShiftDetectors { shift: k, .. } => shift += *k as u128,
                    DemInstruction::Repeat { count, body, .. } => {
                        let (s, d, o, e) = walk(body);
                        let count = *count as u128;
                        if count > 0 && d > 0 {
                            // The last iteration reaches furthest: shifts never go back.
                            dets =
                                dets.max(shift.saturating_add((count - 1).saturating_mul(s)) + d);
                        }
                        if count > 0 {
                            obs = obs.max(o);
                        }
                        shift = shift.saturating_add(count.saturating_mul(s));
                        errors = errors.saturating_add(count.saturating_mul(e));
                    }
                }
            }
            (shift, dets, obs, errors)
        }
        let (_, dets, obs, errors) = walk(self);
        if dets > MAX_DETECTOR_ID as u128 + 1 {
            return Err(format!(
                "a shifted detector index reaches {}, past the largest, 2^63 - 1",
                dets - 1
            ));
        }
        Ok(DemCounts {
            num_detectors: dets as u64,
            num_observables: obs as u64,
            num_errors: errors.min(u64::MAX as u128) as u64,
        })
    }

    /// The same model without `repeat` blocks or `shift_detectors`: detector ids and
    /// coordinates absolute (Stim's `DetectorErrorModel.flattened`). Refused, rather than
    /// filling memory, when it would hold more than [`MAX_FLATTENED`] instructions; and
    /// when a shifted detector index reaches 2^63.
    pub fn flattened(&self) -> Result<Dem, String> {
        let size = self.expanded_len();
        if size > MAX_FLATTENED as u128 {
            return Err(format!(
                "the flattened model would take {size} instructions, more than the \
                 {MAX_FLATTENED} supported"
            ));
        }
        check_memory(
            size * std::mem::size_of::<DemInstruction>() as u128,
            "the flattened model",
        )?;
        let shifted = |t: u64, shift: u64| {
            t.checked_add(shift)
                .filter(|&d| d <= MAX_DETECTOR_ID)
                .ok_or_else(|| {
                    format!("detector D{t} shifted by {shift} is past the largest index, 2^63 - 1")
                })
        };
        fn walk(
            dem: &Dem,
            coord_shift: &mut Vec<f64>,
            det_shift: &mut u64,
            out: &mut Vec<DemInstruction>,
            shifted: &dyn Fn(u64, u64) -> Result<u64, String>,
        ) -> Result<(), String> {
            for inst in &dem.instructions {
                match inst {
                    DemInstruction::ShiftDetectors { coords, shift, .. } => {
                        if coord_shift.len() < coords.len() {
                            coord_shift.resize(coords.len(), 0.0);
                        }
                        coord_shift
                            .iter_mut()
                            .zip(coords)
                            .for_each(|(a, b)| *a += b);
                        *det_shift = det_shift.checked_add(*shift).ok_or_else(|| {
                            "the detector shift overflows a 64-bit integer".to_string()
                        })?;
                    }
                    DemInstruction::Repeat { count, body, .. } => {
                        for _ in 0..*count {
                            walk(body, coord_shift, det_shift, out, shifted)?;
                        }
                    }
                    DemInstruction::Detector {
                        coords,
                        target,
                        tag,
                    } => {
                        if coord_shift.len() < coords.len() {
                            coord_shift.resize(coords.len(), 0.0);
                        }
                        out.push(DemInstruction::Detector {
                            coords: coords
                                .iter()
                                .zip(coord_shift.iter())
                                .map(|(a, b)| a + b)
                                .collect(),
                            target: shifted(*target, *det_shift)?,
                            tag: tag.clone(),
                        });
                    }
                    DemInstruction::Error {
                        probability,
                        targets,
                        tag,
                    } => out.push(DemInstruction::Error {
                        probability: *probability,
                        targets: targets
                            .iter()
                            .map(|&t| {
                                if is_detector(t) {
                                    shifted(t, *det_shift)
                                } else {
                                    Ok(t)
                                }
                            })
                            .collect::<Result<_, _>>()?,
                        tag: tag.clone(),
                    }),
                    DemInstruction::LogicalObservable { .. } => out.push(inst.clone()),
                }
            }
            Ok(())
        }
        let mut out = Vec::new();
        walk(self, &mut Vec::new(), &mut 0, &mut out, &shifted)?;
        Ok(Dem { instructions: out })
    }
}

// ------------------------------------------------------------------ text

/// `D5`, `L0` or `^`.
pub fn target_name(t: u64) -> String {
    if t == SEPARATOR {
        "^".into()
    } else if is_observable(t) {
        format!("L{}", t & !OBSERVABLE_BIT)
    } else {
        format!("D{t}")
    }
}

fn write_target(f: &mut fmt::Formatter<'_>, t: u64) -> fmt::Result {
    write!(f, " {}", target_name(t))
}

fn write_head(f: &mut fmt::Formatter<'_>, name: &str, tag: &str, args: &[f64]) -> fmt::Result {
    write!(f, "{name}")?;
    let mut escaped = String::new();
    crate::text::write_tag(&mut escaped, tag);
    write!(f, "{escaped}")?;
    if !args.is_empty() {
        let args: Vec<String> = args.iter().map(|&a| format_number(a)).collect();
        write!(f, "({})", args.join(", "))?;
    }
    Ok(())
}

impl Dem {
    /// Parses Stim's detector error model text (`.dem`): `error`, `detector`,
    /// `logical_observable`, `shift_detectors` and `repeat` blocks, with tags,
    /// arguments, `D`/`L` targets, `^` separators and `#` comments. Instruction names
    /// are case-insensitive, as in Stim.
    pub fn from_dem_str(text: &str) -> Result<Dem, String> {
        let mut stack: Vec<(Dem, u64, String)> = vec![(Dem::default(), 0, String::new())];
        for (n, raw) in text.lines().enumerate() {
            let line = n + 1;
            let err = |m: String| format!("line {line}: {m}");
            let rest = raw.trim_start();
            if rest.is_empty() || rest.starts_with('#') {
                continue;
            }
            if let Some(after) = rest.strip_prefix('}') {
                if !after.trim().is_empty() && !after.trim_start().starts_with('#') {
                    return Err(err("unexpected text after '}'".into()));
                }
                if stack.len() == 1 {
                    return Err(err("'}' without an open repeat block".into()));
                }
                let (body, count, tag) = stack.pop().unwrap();
                stack
                    .last_mut()
                    .unwrap()
                    .0
                    .instructions
                    .push(DemInstruction::Repeat { count, body, tag });
                continue;
            }
            let name_len = rest
                .find(|c: char| !(c.is_ascii_alphanumeric() || c == '_'))
                .unwrap_or(rest.len());
            let name = rest[..name_len].to_ascii_lowercase();
            let mut rest = &rest[name_len..];
            let mut tag = String::new();
            if let Some(t) = rest.strip_prefix('[') {
                let mut chars = t.char_indices();
                let mut end = None;
                while let Some((i, c)) = chars.next() {
                    match c {
                        ']' => {
                            end = Some(i);
                            break;
                        }
                        '\\' => match chars.next() {
                            Some((_, 'n')) => tag.push('\n'),
                            Some((_, 'r')) => tag.push('\r'),
                            Some((_, 'B')) => tag.push('\\'),
                            Some((_, 'C')) => tag.push(']'),
                            _ => return Err(err("bad escape sequence in a tag".into())),
                        },
                        c => tag.push(c),
                    }
                }
                let Some(end) = end else {
                    return Err(err("a tag wasn't closed with ']'".into()));
                };
                rest = &t[end + 1..];
            }
            let rest = rest.split('#').next().unwrap();
            let mut args = Vec::new();
            let rest = if let Some(r) = rest.strip_prefix('(') {
                let Some(close) = r.find(')') else {
                    return Err(err("missing ')'".into()));
                };
                for a in r[..close].split(',') {
                    let a = a.trim();
                    args.push(
                        a.parse::<f64>()
                            .map_err(|_| err(format!("bad argument '{a}'")))?,
                    );
                }
                &r[close + 1..]
            } else {
                rest
            };
            let tokens: Vec<&str> = rest.split_whitespace().collect();
            // Ids at or above 2^63 would collide with the observable bit and the separator.
            let number = |t: &str| {
                t.parse::<u64>()
                    .ok()
                    .filter(|&x| x <= MAX_DETECTOR_ID)
                    .ok_or_else(|| err(format!("bad number '{t}'")))
            };
            let target = |t: &str| -> Result<u64, String> {
                if t == "^" {
                    Ok(SEPARATOR)
                } else if let Some(d) = t.strip_prefix('D') {
                    number(d)
                } else if let Some(l) = t.strip_prefix('L') {
                    // L(2^63 - 1) would be the separator.
                    let k = number(l)?;
                    if k == MAX_DETECTOR_ID {
                        return Err(err(format!("bad number '{l}'")));
                    }
                    Ok(k | OBSERVABLE_BIT)
                } else {
                    Err(err(format!("bad target '{t}'")))
                }
            };
            let inst = match name.as_str() {
                "error" => {
                    if args.len() != 1 || !(0.0..=1.0).contains(&args[0]) {
                        return Err(err("error takes one probability".into()));
                    }
                    let targets = tokens
                        .iter()
                        .map(|t| target(t))
                        .collect::<Result<Vec<_>, _>>()?;
                    DemInstruction::Error {
                        probability: args[0],
                        targets,
                        tag,
                    }
                }
                "detector" => {
                    let [t] = tokens[..] else {
                        return Err(err("detector takes one target".into()));
                    };
                    let target = target(t)?;
                    if !is_detector(target) {
                        return Err(err("detector takes a D target".into()));
                    }
                    DemInstruction::Detector {
                        coords: args,
                        target,
                        tag,
                    }
                }
                "logical_observable" => {
                    let [t] = tokens[..] else {
                        return Err(err("logical_observable takes one target".into()));
                    };
                    let target = target(t)?;
                    if !is_observable(target) {
                        return Err(err("logical_observable takes an L target".into()));
                    }
                    DemInstruction::LogicalObservable { target, tag }
                }
                "shift_detectors" => {
                    let [t] = tokens[..] else {
                        return Err(err("shift_detectors takes one number".into()));
                    };
                    DemInstruction::ShiftDetectors {
                        coords: args,
                        shift: number(t)?,
                        tag,
                    }
                }
                "repeat" => {
                    let [count, "{"] = tokens[..] else {
                        return Err(err("expected 'repeat N {'".into()));
                    };
                    if stack.len() > MAX_BLOCK_DEPTH {
                        return Err(err(format!(
                            "repeat blocks are nested more than {MAX_BLOCK_DEPTH} deep"
                        )));
                    }
                    stack.push((Dem::default(), number(count)?, tag));
                    continue;
                }
                other => return Err(err(format!("unknown instruction '{other}'"))),
            };
            stack.last_mut().unwrap().0.instructions.push(inst);
        }
        if stack.len() != 1 {
            return Err("a repeat block was not closed".to_string());
        }
        Ok(stack.pop().unwrap().0)
    }
}

impl fmt::Display for Dem {
    /// Stim's text format, with every number printed losslessly.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write_dem(f, self, 0)
    }
}

fn write_dem(f: &mut fmt::Formatter<'_>, dem: &Dem, indent: usize) -> fmt::Result {
    for (i, inst) in dem.instructions.iter().enumerate() {
        if i > 0 {
            writeln!(f)?;
        }
        write!(f, "{:indent$}", "")?;
        match inst {
            DemInstruction::Error {
                probability,
                targets,
                tag,
            } => {
                write_head(f, "error", tag, &[*probability])?;
                for &t in targets {
                    write_target(f, t)?;
                }
            }
            DemInstruction::Detector {
                coords,
                target,
                tag,
            } => {
                write_head(f, "detector", tag, coords)?;
                write_target(f, *target)?;
            }
            DemInstruction::LogicalObservable { target, tag } => {
                write_head(f, "logical_observable", tag, &[])?;
                write_target(f, *target)?;
            }
            DemInstruction::ShiftDetectors { coords, shift, tag } => {
                write_head(f, "shift_detectors", tag, coords)?;
                write!(f, " {shift}")?;
            }
            DemInstruction::Repeat { count, body, tag } => {
                write_head(f, "repeat", tag, &[])?;
                writeln!(f, " {count} {{")?;
                write_dem(f, body, indent + 4)?;
                write!(f, "\n{:indent$}}}", "")?;
            }
        }
    }
    Ok(())
}

// ------------------------------------------------------------------ sorted sets

/// Symmetric difference of two sorted lists.
fn xor_sorted(a: &[u64], b: &[u64]) -> Vec<u64> {
    let mut out = Vec::with_capacity(a.len() + b.len());
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        match a[i].cmp(&b[j]) {
            std::cmp::Ordering::Less => {
                out.push(a[i]);
                i += 1;
            }
            std::cmp::Ordering::Greater => {
                out.push(b[j]);
                j += 1;
            }
            std::cmp::Ordering::Equal => {
                i += 1;
                j += 1;
            }
        }
    }
    out.extend_from_slice(&a[i..]);
    out.extend_from_slice(&b[j..]);
    out
}

fn xor_into(dst: &mut Vec<u64>, src: &[u64]) {
    if !src.is_empty() {
        *dst = xor_sorted(dst, src);
    }
}

fn xor_item(dst: &mut Vec<u64>, item: u64) {
    match dst.binary_search(&item) {
        Ok(i) => {
            dst.remove(i);
        }
        Err(i) => dst.insert(i, item),
    }
}

fn describe(targets: &[u64]) -> String {
    let names: Vec<String> = targets.iter().map(|&t| target_name(t)).collect();
    names.join(", ")
}

// ------------------------------------------------------------------ analyzer

type Key = (Vec<u64>, String);

/// Rough memory of one instruction, error or record of an [`Analyzer`].
const ITEM_BYTES: u64 = 128;
/// Items of a sensitivity list copied or merged in the time of one step.
const ITEMS_PER_STEP: u64 = 16;

struct Analyzer {
    opts: DemOptions,
    /// `xs[q]`: what a Z error on `q` flips; `zs[q]`: what an X error flips.
    xs: Vec<Vec<u64>>,
    zs: Vec<Vec<u64>>,
    /// Measurement index -> what flipping that result flips.
    rec: HashMap<u64, Vec<u64>>,
    measurements: u64,
    detectors: u64,
    errors: BTreeMap<Key, f64>,
    /// The model built so far, last instruction first (Stim's `flushed_reversed_model`):
    /// annotations as they are met, errors at each [`Analyzer::flush`].
    reversed: Vec<DemInstruction>,
    /// False in a hare: noise is skipped, only sensitivities are tracked.
    accumulate: bool,
    line: usize,
    /// Steps left of [`MAX_ANALYSIS_WORK`], shared with the hares.
    work_left: Rc<Cell<u64>>,
    /// What is left of [`EXTRA_LOOKUPS`].
    extra_lookups: u64,
}

impl Analyzer {
    /// At the end of `circuit`, which must pass [`Circuit::check`].
    fn new(circuit: &Circuit, opts: &DemOptions) -> Result<Analyzer, String> {
        let s = circuit.stats();
        let n = s.num_qubits as usize;
        // Two lists of sensitivities per qubit; without folding, a line per detector too.
        let mut bytes = 2 * n as u128 * std::mem::size_of::<Vec<u64>>() as u128;
        if !opts.fold_loops {
            check_work(circuit.work(), MAX_ANALYSIS_WORK)?;
            bytes += s.num_detectors as u128 * ITEM_BYTES as u128;
        }
        check_memory(bytes, "the error model")?;
        Ok(Analyzer {
            opts: *opts,
            xs: vec![Vec::new(); n],
            zs: vec![Vec::new(); n],
            rec: HashMap::new(),
            measurements: s.num_measurements,
            detectors: s.num_detectors,
            errors: BTreeMap::new(),
            reversed: Vec::new(),
            accumulate: true,
            line: 0,
            work_left: Rc::new(Cell::new(MAX_ANALYSIS_WORK)),
            extra_lookups: EXTRA_LOOKUPS,
        })
    }

    // ---------------------------------------------------- error bookkeeping

    fn add_error(&mut self, p: f64, targets: &[u64], tag: &str) -> Vec<u64> {
        if !self.accumulate {
            return targets.to_vec();
        }
        let old = self
            .errors
            .entry((targets.to_vec(), tag.to_string()))
            .or_insert(0.0);
        *old = combine(*old, p);
        targets.to_vec()
    }

    fn fail<T>(&self, message: String) -> Result<T, String> {
        Err(format!("line {}: {message}", self.line))
    }

    /// Stim's `check_for_gauge`: a collapse that anticommutes with detectors.
    fn check_gauge(
        &mut self,
        gauge: Vec<u64>,
        what: &str,
        q: usize,
        tag: &str,
    ) -> Result<(), String> {
        if gauge.is_empty() {
            return Ok(());
        }
        let has_observables = gauge.iter().any(|&t| is_observable(t));
        if self.opts.allow_gauge_detectors && !has_observables {
            let sorted = self.add_error(0.5, &gauge, tag);
            self.remove_gauge(&sorted);
            return Ok(());
        }
        let kind = if has_observables {
            "observables"
        } else {
            "detectors"
        };
        self.fail(format!(
            "the circuit contains non-deterministic {kind}: {what} on qubit {q} anticommutes with {}",
            describe(&gauge)
        ))
    }

    /// Stim's two-summand `check_for_gauge` (Y basis), including its in-place
    /// use of `xs[q]` as scratch space.
    fn check_gauge_y(&mut self, q: usize, what: &str, tag: &str) -> Result<(), String> {
        if self.xs[q] == self.zs[q] {
            return Ok(());
        }
        let z = self.zs[q].clone();
        xor_into(&mut self.xs[q], &z);
        let gauge = self.xs[q].clone();
        self.check_gauge(gauge, what, q, tag)?;
        let z = self.zs[q].clone();
        xor_into(&mut self.xs[q], &z);
        Ok(())
    }

    fn remove_gauge(&mut self, sorted: &[u64]) {
        let Some(&max) = sorted.last() else { return };
        for v in self.xs.iter_mut().chain(self.zs.iter_mut()) {
            if v.binary_search(&max).is_ok() {
                xor_into(v, sorted);
            }
        }
    }

    /// Adds every combination of up to 4 basis errors (Stim's `add_error_combinations`).
    fn add_combinations(
        &mut self,
        mut probs: Vec<f64>,
        basis: Vec<Vec<u64>>,
        disjoint: bool,
        tag: &str,
    ) -> Result<(), String> {
        let s = basis.len();
        let n = 1usize << s;
        let mut stored: Vec<Vec<u64>> = vec![Vec::new(); n];
        let mut masks = vec![0u64; n];
        let mut involved: Vec<u64> = Vec::new();
        for k in 0..s {
            stored[1 << k] = basis[k].clone();
            if self.opts.decompose_errors {
                for &id in &basis[k] {
                    if is_detector(id) {
                        let r = match involved.iter().position(|&d| d == id) {
                            Some(r) => r,
                            None => {
                                if involved.len() == 16 {
                                    return self.fail(
                                        "an error case in a composite error exceeded the max supported number of symptoms (<=15)"
                                            .to_string(),
                                    );
                                }
                                involved.push(id);
                                involved.len() - 1
                            }
                        };
                        masks[1 << k] ^= 1 << r;
                    }
                }
            }
        }
        for k in 3..n {
            let c1 = k & (k - 1);
            let c2 = k ^ c1;
            if c1 != 0 {
                stored[k] = xor_sorted(&stored[c1], &stored[c2]);
                masks[k] = masks[c1] ^ masks[c2];
            }
        }
        if self.opts.decompose_errors {
            decompose_locally(&masks, &mut stored);
        }
        if disjoint {
            // Merge cases that are indistinguishable.
            for k in 1..n {
                if stored[k].is_empty() {
                    for dst in 0..n {
                        let src = dst ^ k;
                        if src > dst {
                            probs[dst] += probs[src];
                            probs[src] = 0.0;
                        }
                    }
                }
            }
        }
        for k in 1..n {
            self.add_error(probs[k], &stored[k], tag);
        }
        Ok(())
    }

    fn check_disjoint(&self, name: &str, probs: &[f64], allow_single: bool) -> Result<(), String> {
        if allow_single && probs.iter().filter(|&&p| p > 0.0).count() <= 1 {
            return Ok(());
        }
        let threshold = self.opts.approximate_disjoint_errors;
        if threshold == 0.0 {
            return self.fail(format!(
                "{name} needs the `approximate_disjoint_errors` option to be converted into independent errors"
            ));
        }
        if let Some(p) = probs.iter().find(|&&p| p > threshold) {
            return self.fail(format!(
                "{name} has a probability ({}) larger than the `approximate_disjoint_errors` threshold ({})",
                format_number(*p),
                format_number(threshold)
            ));
        }
        Ok(())
    }

    // ---------------------------------------------------- circuit traversal

    /// Steps of undoing one instruction: its targets, and the sensitivities they carry.
    fn steps(&self, inst: &Instruction<'_>) -> u64 {
        let lists: usize = inst
            .targets
            .iter()
            .filter_map(|t| {
                let q = t.value() as usize;
                Some(self.xs.get(q)?.len() + self.zs.get(q)?.len())
            })
            .sum();
        1 + inst.targets.len() as u64 + lists as u64 / ITEMS_PER_STEP
    }

    /// Counts `steps` of work, and refuses to go past the limits on work and memory.
    fn spend(&self, steps: u64) -> Result<(), String> {
        let left = self.work_left.get();
        self.work_left.set(left.saturating_sub(steps));
        if left < steps {
            return Err(format!(
                "analyzing the circuit takes more than the {MAX_ANALYSIS_WORK} steps supported"
            ));
        }
        let items = self.reversed.len() + self.errors.len() + self.rec.len();
        if items as u64 > max_memory() / ITEM_BYTES {
            return Err(format!(
                "the error model takes more than {} bytes of memory (set RUSQ_MAX_MEMORY_GIB \
                 to raise the limit)",
                max_memory()
            ));
        }
        Ok(())
    }

    fn undo_circuit(&mut self, circuit: &Circuit) -> Result<(), String> {
        self.spend(1)?;
        let mut chain: Vec<Instruction<'_>> = Vec::new();
        for index in (0..circuit.len()).rev() {
            match circuit.item(index) {
                Item::Instruction(inst) => {
                    self.line = inst.line;
                    self.spend(self.steps(&inst))?;
                    match inst.gate {
                        Gate::ElseCorrelatedError => chain.push(inst),
                        Gate::CorrelatedError => {
                            chain.push(inst);
                            self.correlated_block(&chain)?;
                            chain.clear();
                        }
                        _ if !chain.is_empty() => {
                            return self.fail("ELSE_CORRELATED_ERROR wasn't preceded by E or ELSE_CORRELATED_ERROR".into());
                        }
                        _ => self.undo(&inst)?,
                    }
                }
                Item::Repeat {
                    count,
                    body,
                    line,
                    tag,
                } => {
                    if !chain.is_empty() {
                        self.line = line;
                        return self.fail(
                            "ELSE_CORRELATED_ERROR wasn't preceded by E or ELSE_CORRELATED_ERROR"
                                .into(),
                        );
                    }
                    self.run_loop(body, count, tag)?;
                }
            }
        }
        if !chain.is_empty() {
            return self.fail(
                "ELSE_CORRELATED_ERROR wasn't preceded by E or ELSE_CORRELATED_ERROR".into(),
            );
        }
        Ok(())
    }

    fn correlated_block(&mut self, chain: &[Instruction<'_>]) -> Result<(), String> {
        if chain.len() == 1 {
            return self.add_composite(chain[0].args[0], chain[0].targets, chain[0].tag);
        }
        self.check_disjoint("ELSE_CORRELATED_ERROR", &[], false)?;
        let mut remaining = 1.0;
        for inst in chain.iter().rev() {
            let actual = inst.args[0] * remaining;
            remaining *= 1.0 - inst.args[0];
            if actual > self.opts.approximate_disjoint_errors {
                return self.fail(format!(
                    "E/ELSE_CORRELATED_ERROR block has a component probability ({}) larger than the `approximate_disjoint_errors` threshold ({})",
                    format_number(actual),
                    format_number(self.opts.approximate_disjoint_errors)
                ));
            }
            self.add_composite(actual, inst.targets, inst.tag)?;
        }
        Ok(())
    }

    fn add_composite(&mut self, p: f64, targets: &[Target], tag: &str) -> Result<(), String> {
        let mut acc = Vec::new();
        for &t in targets {
            let q = t.value() as usize;
            if t.0 & TARGET_PAULI_Z_BIT != 0 {
                xor_into(&mut acc, &self.xs[q]);
            }
            if t.0 & TARGET_PAULI_X_BIT != 0 {
                xor_into(&mut acc, &self.zs[q]);
            }
        }
        self.add_error(p, &acc, tag);
        Ok(())
    }

    fn measurement_error(&mut self, inst: &Instruction<'_>, targets: &[u64]) {
        if let Some(&p) = inst.args.first()
            && p > 0.0
        {
            self.add_error(p, targets, inst.tag);
        }
    }

    fn pop_measurement(&mut self) -> Vec<u64> {
        self.measurements -= 1;
        self.rec.remove(&self.measurements).unwrap_or_default()
    }

    /// Z (`basis` b'Z'), X or Y measurement of qubit `q`.
    fn undo_measure(&mut self, inst: &Instruction<'_>, q: usize, basis: u8) -> Result<(), String> {
        let d = self.pop_measurement();
        self.measurement_error(inst, &d);
        let what = format!("{} measurement", basis as char);
        match basis {
            b'Z' => {
                xor_into(&mut self.zs[q], &d);
                self.check_gauge(self.xs[q].clone(), &what, q, inst.tag)
            }
            b'X' => {
                xor_into(&mut self.xs[q], &d);
                self.check_gauge(self.zs[q].clone(), &what, q, inst.tag)
            }
            _ => {
                xor_into(&mut self.xs[q], &d);
                xor_into(&mut self.zs[q], &d);
                self.check_gauge_y(q, &what, inst.tag)
            }
        }
    }

    fn undo_reset(&mut self, q: usize, basis: u8, tag: &str) -> Result<(), String> {
        let what = format!("{} reset", basis as char);
        match basis {
            b'Z' => self.check_gauge(self.xs[q].clone(), &what, q, tag)?,
            b'X' => self.check_gauge(self.zs[q].clone(), &what, q, tag)?,
            _ => self.check_gauge_y(q, &what, tag)?,
        }
        self.xs[q].clear();
        self.zs[q].clear();
        Ok(())
    }

    /// Undoes a unitary gate on qubits `a` (and `b`) through the transpose of its
    /// frame matrix. Sensitivities to frame bits `[x0, z0, x1, z1]` are
    /// `[zs[a], xs[a], zs[b], xs[b]]`.
    fn undo_unitary(&mut self, rows: [u8; 4], a: usize, b: Option<usize>) {
        let k = if b.is_some() { 4 } else { 2 };
        let qs = [a, a, b.unwrap_or(a), b.unwrap_or(a)];
        let get = |s: &Analyzer, i: usize| {
            if i.is_multiple_of(2) {
                s.zs[qs[i]].clone()
            } else {
                s.xs[qs[i]].clone()
            }
        };
        let old: Vec<Vec<u64>> = (0..k).map(|i| get(self, i)).collect();
        for i in 0..k {
            let mut new = Vec::new();
            for (j, o) in old.iter().enumerate() {
                if rows[j] >> i & 1 == 1 {
                    xor_into(&mut new, o);
                }
            }
            if i.is_multiple_of(2) {
                self.zs[qs[i]] = new;
            } else {
                self.xs[qs[i]] = new;
            }
        }
    }

    fn undo_gate_targets(&mut self, gate: Gate, targets: &[Target]) -> Result<(), String> {
        let Some(rows) = frame_matrix(gate) else {
            return Ok(());
        };
        if gate.has(crate::gates::TARGETS_PAIRS) {
            for pair in targets.chunks(2).rev() {
                if pair[0].is_bit() || pair[1].is_bit() {
                    self.undo_classical_pair(gate, pair[0], pair[1])?;
                } else {
                    self.undo_unitary(
                        rows,
                        pair[0].value() as usize,
                        Some(pair[1].value() as usize),
                    );
                }
            }
        } else {
            for t in targets.iter().rev() {
                self.undo_unitary(rows, t.value() as usize, None);
            }
        }
        Ok(())
    }

    /// A Pauli applied to `q` when a measurement result was 1.
    fn undo_classical_pauli(&mut self, control: Target, q: usize, x: bool, z: bool) {
        if control.is_sweep() {
            return;
        }
        let index = self.measurements - control.value() as u64;
        let mut dst = self.rec.remove(&index).unwrap_or_default();
        if x {
            xor_into(&mut dst, &self.zs[q]);
        }
        if z {
            xor_into(&mut dst, &self.xs[q]);
        }
        if !dst.is_empty() {
            self.rec.insert(index, dst);
        }
    }

    fn undo_classical_pair(&mut self, gate: Gate, a: Target, b: Target) -> Result<(), String> {
        // (control, target, pauli on target) as in Stim's undo_ZC*_single.
        let (c, t, x, z) = match gate {
            Gate::Cx => (a, b, true, false),
            Gate::Cy => (a, b, true, true),
            Gate::Xcz => (b, a, true, false),
            Gate::Ycz => (b, a, true, true),
            Gate::Cz if !b.is_bit() => (a, b, false, true),
            Gate::Cz if !a.is_bit() => (b, a, false, true),
            Gate::Cz => return Ok(()),
            _ => return self.fail(format!("{} can't be classically controlled", gate.name())),
        };
        if t.is_bit() {
            return self.fail(format!(
                "{} had a bit as its target, but its target must be a qubit",
                gate.name()
            ));
        }
        self.undo_classical_pauli(c, t.value() as usize, x, z);
        Ok(())
    }

    /// Basis change taking a Pauli product to Z on its first qubit (Stim's MPP/SPP
    /// decomposition): returns (H targets, H_YZ targets, CX targets).
    fn product_basis(support: &[(usize, bool, bool)]) -> (Vec<Target>, Vec<Target>, Vec<Target>) {
        let (mut h, mut hyz, mut cx) = (Vec::new(), Vec::new(), Vec::new());
        let focus = support[0].0 as u32;
        for (i, &(q, x, z)) in support.iter().enumerate() {
            if x {
                if z { &mut hyz } else { &mut h }.push(Target::qubit(q as u32));
            }
            if i > 0 {
                cx.push(Target::qubit(q as u32));
                cx.push(Target::qubit(focus));
            }
        }
        (h, hyz, cx)
    }

    fn undo_mpp(&mut self, inst: &Instruction<'_>) -> Result<(), String> {
        for product in products(inst.targets).iter().rev() {
            let terms: Vec<_> = product
                .iter()
                .map(|t| {
                    (
                        t.value() as usize,
                        t.0 & TARGET_PAULI_X_BIT != 0,
                        t.0 & TARGET_PAULI_Z_BIT != 0,
                    )
                })
                .collect();
            let (support, _) = combine_terms(&terms, false).expect("checked");
            if support.is_empty() {
                let d = self.pop_measurement();
                self.measurement_error(inst, &d);
                continue;
            }
            let (h, hyz, cx) = Self::product_basis(&support);
            self.undo_gate_targets(Gate::H, &h)?;
            self.undo_gate_targets(Gate::HYz, &hyz)?;
            self.undo_gate_targets(Gate::Cx, &cx)?;
            self.undo_measure(inst, support[0].0, b'Z')?;
            self.undo_gate_targets(Gate::Cx, &cx)?;
            self.undo_gate_targets(Gate::HYz, &hyz)?;
            self.undo_gate_targets(Gate::H, &h)?;
        }
        Ok(())
    }

    fn undo_spp(&mut self, inst: &Instruction<'_>) -> Result<(), String> {
        for product in products(inst.targets).iter().rev() {
            // Stim decomposes the reversed target list, so bits come in reverse order.
            let bits: Vec<Target> = product
                .iter()
                .rev()
                .filter(|t| t.is_bit())
                .copied()
                .collect();
            let terms: Vec<_> = product
                .iter()
                .filter(|t| !t.is_bit())
                .map(|t| {
                    (
                        t.value() as usize,
                        t.0 & TARGET_PAULI_X_BIT != 0,
                        t.0 & TARGET_PAULI_Z_BIT != 0,
                    )
                })
                .collect();
            let (support, _) = combine_terms(&terms, false).expect("checked");
            if support.is_empty() {
                continue;
            }
            let (h, hyz, mut cx) = Self::product_basis(&support);
            for b in bits {
                cx.push(b);
                cx.push(Target::qubit(support[0].0 as u32));
            }
            let focus = [Target::qubit(support[0].0 as u32)];
            self.undo_gate_targets(Gate::H, &h)?;
            self.undo_gate_targets(Gate::HYz, &hyz)?;
            self.undo_gate_targets(Gate::Cx, &cx)?;
            self.undo_gate_targets(Gate::S, &focus)?;
            self.undo_gate_targets(Gate::Cx, &cx)?;
            self.undo_gate_targets(Gate::HYz, &hyz)?;
            self.undo_gate_targets(Gate::H, &h)?;
        }
        Ok(())
    }

    fn undo_pair_measure(&mut self, inst: &Instruction<'_>) -> Result<(), String> {
        let (fold, basis) = match inst.gate {
            Gate::Mxx => (Gate::Cx, b'X'),
            Gate::Myy => (Gate::Cy, b'Y'),
            _ => (Gate::Xcz, b'Z'),
        };
        let reversed: Vec<Target> = inst
            .targets
            .iter()
            .rev()
            .map(|t| Target::qubit(t.value()))
            .collect();
        for segment in disjoint_pair_segments(&reversed) {
            self.undo_gate_targets(fold, segment)?;
            for pair in segment.chunks(2) {
                self.undo_measure(inst, pair[0].value() as usize, basis)?;
            }
            self.undo_gate_targets(fold, segment)?;
        }
        Ok(())
    }

    fn undo_herald(&mut self, inst: &Instruction<'_>) -> Result<(), String> {
        let probs: Vec<f64> = if inst.gate == Gate::HeraldedErase {
            self.check_disjoint("HERALDED_ERASE", inst.args, false)?;
            let p = inst.args[0] * 0.25;
            let i = (1.0 - 4.0 * p).max(0.0);
            vec![i, 0.0, 0.0, 0.0, p, p, p, p]
        } else {
            self.check_disjoint("HERALDED_PAULI_CHANNEL_1", inst.args, true)?;
            let a = inst.args;
            let i = (1.0 - a[0] - a[1] - a[2] - a[3]).max(0.0);
            vec![i, 0.0, 0.0, 0.0, a[0], a[3], a[1], a[2]]
        };
        for t in inst.targets.iter().rev() {
            let q = t.value() as usize;
            let herald = self.pop_measurement();
            let basis = vec![self.xs[q].clone(), self.zs[q].clone(), herald];
            self.add_combinations(probs.clone(), basis, true, inst.tag)?;
        }
        Ok(())
    }

    fn undo(&mut self, inst: &Instruction<'_>) -> Result<(), String> {
        use Gate::*;
        let t = inst.targets;
        match inst.gate {
            Detector => {
                self.detectors -= 1;
                let id = self.detectors;
                for target in t {
                    let index = self.measurements - target.value() as u64;
                    xor_item(self.rec.entry(index).or_default(), id);
                }
                self.reversed.push(DemInstruction::Detector {
                    coords: inst.args.to_vec(),
                    target: id,
                    tag: inst.tag.to_string(),
                });
            }
            ObservableInclude => {
                let id = OBSERVABLE_BIT | inst.args[0] as u64;
                for target in t {
                    if target.is_record() {
                        let index = self.measurements - target.value() as u64;
                        xor_item(self.rec.entry(index).or_default(), id);
                    } else {
                        let q = target.value() as usize;
                        if target.0 & TARGET_PAULI_X_BIT != 0 {
                            xor_item(&mut self.xs[q], id);
                        }
                        if target.0 & TARGET_PAULI_Z_BIT != 0 {
                            xor_item(&mut self.zs[q], id);
                        }
                    }
                }
                self.reversed.push(DemInstruction::LogicalObservable {
                    target: id,
                    tag: inst.tag.to_string(),
                });
            }
            ShiftCoords => self.reversed.push(DemInstruction::ShiftDetectors {
                coords: inst.args.to_vec(),
                shift: 0,
                tag: inst.tag.to_string(),
            }),
            Tick | QubitCoords => {}
            M | Mx | My => {
                let basis = match inst.gate {
                    M => b'Z',
                    Mx => b'X',
                    _ => b'Y',
                };
                for target in t.iter().rev() {
                    self.undo_measure(inst, target.value() as usize, basis)?;
                }
            }
            Mr | Mrx | Mry => {
                let basis = match inst.gate {
                    Mr => b'Z',
                    Mrx => b'X',
                    _ => b'Y',
                };
                for target in t.iter().rev() {
                    let q = target.value() as usize;
                    self.undo_reset(q, basis, inst.tag)?;
                    self.undo_measure(inst, q, basis)?;
                }
            }
            R | Rx | Ry => {
                let basis = match inst.gate {
                    R => b'Z',
                    Rx => b'X',
                    _ => b'Y',
                };
                for target in t.iter().rev() {
                    self.undo_reset(target.value() as usize, basis, inst.tag)?;
                }
            }
            Mpad => {
                for _ in t {
                    let d = self.pop_measurement();
                    self.measurement_error(inst, &d);
                }
            }
            Mpp => self.undo_mpp(inst)?,
            Spp | SppDag => self.undo_spp(inst)?,
            Mxx | Myy | Mzz => self.undo_pair_measure(inst)?,
            HeraldedErase | HeraldedPauliChannel1 => self.undo_herald(inst)?,
            XError | YError | ZError => {
                for target in t {
                    let q = target.value() as usize;
                    let flipped = match inst.gate {
                        XError => self.zs[q].clone(),
                        ZError => self.xs[q].clone(),
                        _ => xor_sorted(&self.xs[q], &self.zs[q]),
                    };
                    self.add_error(inst.args[0], &flipped, inst.tag);
                }
            }
            Depolarize1 => {
                if inst.args[0] > 0.75 {
                    return self.fail(
                        "can't analyze over-mixing DEPOLARIZE1 errors (probability > 3/4)".into(),
                    );
                }
                let p = 0.5 - 0.5 * (1.0 - (4.0 * inst.args[0]) / 3.0).sqrt();
                for target in t {
                    let q = target.value() as usize;
                    let basis = vec![self.xs[q].clone(), self.zs[q].clone()];
                    self.add_combinations(vec![0.0, p, p, p], basis, false, inst.tag)?;
                }
            }
            Depolarize2 => {
                if inst.args[0] > 15.0 / 16.0 {
                    return self.fail(
                        "can't analyze over-mixing DEPOLARIZE2 errors (probability > 15/16)".into(),
                    );
                }
                let p = 0.5 - 0.5 * (1.0 - (16.0 * inst.args[0]) / 15.0).powf(0.125);
                let mut probs = vec![p; 16];
                probs[0] = 0.0;
                for pair in t.chunks(2) {
                    let (a, b) = (pair[0].value() as usize, pair[1].value() as usize);
                    let basis = vec![
                        self.xs[a].clone(),
                        self.zs[a].clone(),
                        self.xs[b].clone(),
                        self.zs[b].clone(),
                    ];
                    self.add_combinations(probs.clone(), basis, false, inst.tag)?;
                }
            }
            PauliChannel1 => {
                let (dx, dy, dz) = (inst.args[0], inst.args[1], inst.args[2]);
                let (independent, (ix, iy, iz)) = match disjoint_to_independent_xyz(dx, dy, dz) {
                    Some(v) => (true, v),
                    None => {
                        self.check_disjoint("PAULI_CHANNEL_1", inst.args, true)?;
                        (false, (dx, dy, dz))
                    }
                };
                for target in t {
                    let q = target.value() as usize;
                    let basis = vec![self.zs[q].clone(), self.xs[q].clone()];
                    self.add_combinations(vec![0.0, ix, iz, iy], basis, !independent, inst.tag)?;
                }
            }
            PauliChannel2 => {
                self.check_disjoint("PAULI_CHANNEL_2", inst.args, true)?;
                let mut probs = vec![0.0; 16];
                for k in 0..15 {
                    let xz = |v: usize| v ^ (v >> 1);
                    let k2 = xz((k + 1) & 3) | (xz(((k + 1) >> 2) & 3) << 2);
                    probs[k2] = inst.args[k];
                }
                for pair in t.chunks(2) {
                    let (a, b) = (pair[0].value() as usize, pair[1].value() as usize);
                    let basis = vec![
                        self.zs[b].clone(),
                        self.xs[b].clone(),
                        self.zs[a].clone(),
                        self.xs[a].clone(),
                    ];
                    self.add_combinations(probs.clone(), basis, true, inst.tag)?;
                }
            }
            I | Ii | IError | IiError | X | Y | Z => {}
            g if g.has(IS_UNITARY) => self.undo_gate_targets(g, t)?,
            g => {
                return self.fail(format!(
                    "{} is not supported by the error analyzer",
                    g.name()
                ));
            }
        }
        Ok(())
    }

    // ---------------------------------------------------- loop folding

    /// Moves the merged errors into the model (Stim's `flush`): decomposed if asked,
    /// largest key first, since the model is built backwards.
    fn flush(&mut self) -> Result<(), String> {
        self.global_decomposition()?;
        for ((targets, tag), p) in std::mem::take(&mut self.errors).into_iter().rev() {
            if targets.is_empty() || p == 0.0 {
                continue;
            }
            self.reversed.push(DemInstruction::Error {
                probability: p,
                targets,
                tag,
            });
        }
        Ok(())
    }

    /// A REPEAT block, run backwards (Stim's `run_loop`).
    fn run_loop(&mut self, body: &Circuit, iterations: u64, tag: &str) -> Result<(), String> {
        // A single iteration is never folded. (Looking for a period doubles the work, and
        // does so again in every nested block.)
        if !self.opts.fold_loops || iterations == 1 {
            for _ in 0..iterations {
                self.undo_circuit(body)?;
            }
            return Ok(());
        }
        // The hare runs ahead without noise; the tortoise (self) follows at half speed.
        // Copying and comparing the sensitivities is work too.
        let items: usize = self.xs.iter().chain(&self.zs).map(|v| 1 + v.len()).sum();
        let compare = items as u64 / ITEMS_PER_STEP;
        self.spend(compare)?;
        let mut hare = Analyzer {
            opts: DemOptions {
                decompose_errors: false,
                ignore_decomposition_failures: false,
                block_decomposition_from_introducing_remnant_edges: false,
                ..self.opts
            },
            xs: self.xs.clone(),
            zs: self.zs.clone(),
            rec: self.rec.clone(),
            measurements: self.measurements,
            detectors: self.detectors,
            errors: BTreeMap::new(),
            reversed: Vec::new(),
            accumulate: false,
            line: self.line,
            work_left: self.work_left.clone(),
            extra_lookups: 0,
        };
        let (mut hare_iter, mut tortoise_iter) = (0u64, 0u64);
        while hare_iter < iterations {
            self.spend(compare)?;
            if hare.undo_circuit(body).is_err() {
                // Folding is abandoned; the tortoise will meet the error itself.
                hare_iter = iterations;
                break;
            }
            hare_iter += 1;
            if hare.is_shifted_copy(self) {
                break;
            }
            if hare_iter % 2 == 0 {
                self.undo_circuit(body)?;
                tortoise_iter += 1;
                if hare.is_shifted_copy(self) {
                    break;
                }
            }
        }
        if hare_iter < iterations {
            let period = hare_iter - tortoise_iter;
            let period_iterations = (iterations - tortoise_iter) / period;
            let detectors_per_period = self.detectors - hare.detectors;
            let measurements_per_period = self.measurements - hare.measurements;
            // Don't fold a single iteration into a block.
            if period_iterations > 1 {
                self.flush()?;
                let mut before = std::mem::take(&mut self.reversed);
                // Jump to where all but the last period remain.
                let skipped = period_iterations - 1;
                self.shift_back(
                    skipped * measurements_per_period,
                    skipped * detectors_per_period,
                );
                tortoise_iter += skipped * period;
                for _ in 0..period {
                    self.undo_circuit(body)?;
                    tortoise_iter += 1;
                }
                self.flush()?;
                let mut reversed_body = Dem {
                    instructions: std::mem::take(&mut self.reversed),
                };
                // The body ends (it is reversed: starts) by shifting the detectors.
                let remaining = detectors_per_period - reversed_body.total_detector_shift();
                if remaining > 0 {
                    match reversed_body.instructions.first_mut() {
                        Some(DemInstruction::ShiftDetectors { shift, .. }) => *shift += remaining,
                        _ => reversed_body.instructions.insert(
                            0,
                            DemInstruction::ShiftDetectors {
                                coords: Vec::new(),
                                shift: remaining,
                                tag: String::new(),
                            },
                        ),
                    }
                }
                before.push(DemInstruction::Repeat {
                    count: period_iterations,
                    body: reversed_body,
                    tag: tag.to_string(),
                });
                self.reversed = before;
            }
        }
        while tortoise_iter < iterations {
            self.undo_circuit(body)?;
            tortoise_iter += 1;
        }
        Ok(())
    }

    /// Moves the tracked state `measurements` measurements and `detectors` detectors
    /// back in time (Stim's `SparseUnsignedRevFrameTracker::shift` with negative offsets).
    fn shift_back(&mut self, measurements: u64, detectors: u64) {
        self.measurements -= measurements;
        self.detectors -= detectors;
        let shift = |v: &mut Vec<u64>| {
            v.iter_mut()
                .filter(|t| is_detector(**t))
                .for_each(|t| *t -= detectors);
        };
        let old = std::mem::take(&mut self.rec);
        for (k, mut v) in old {
            shift(&mut v);
            self.rec.insert(k - measurements, v);
        }
        self.xs.iter_mut().for_each(shift);
        self.zs.iter_mut().for_each(shift);
    }

    /// Whether `other`'s state equals this one moved forward in time (Stim's
    /// `is_shifted_copy`): same sensitivities, detector ids and measurement indices
    /// shifted by the difference in counts.
    fn is_shifted_copy(&self, other: &Analyzer) -> bool {
        let dm = other.measurements.wrapping_sub(self.measurements);
        let dd = other.detectors.wrapping_sub(self.detectors);
        let same = |a: &[u64], b: &[u64]| {
            a.len() == b.len()
                && a.iter().zip(b).all(|(&x, &y)| {
                    let x = if is_detector(x) {
                        x.wrapping_add(dd)
                    } else {
                        x
                    };
                    x == y
                })
        };
        self.rec.len() == other.rec.len()
            && self.rec.iter().all(|(k, v)| {
                other
                    .rec
                    .get(&k.wrapping_add(dm))
                    .is_some_and(|w| same(v, w))
            })
            && self.xs.iter().zip(&other.xs).all(|(a, b)| same(a, b))
            && self.zs.iter().zip(&other.zs).all(|(a, b)| same(a, b))
    }

    // ---------------------------------------------------- global decomposition

    fn global_decomposition(&mut self) -> Result<(), String> {
        let ungraphlike = |targets: &[u64]| !is_graphlike(targets);
        if !self.opts.decompose_errors
            || !self
                .errors
                .iter()
                .any(|(k, &p)| p != 0.0 && ungraphlike(&k.0))
        {
            return Ok(());
        }
        // Known single and pair symptoms -> the part that produces them (last wins).
        let mut known: BTreeMap<Vec<u64>, Vec<u64>> = BTreeMap::new();
        for ((targets, _), &p) in &self.errors {
            if p == 0.0 || targets.is_empty() {
                continue;
            }
            for part in targets.split(|&t| t == SEPARATOR) {
                let dets: Vec<u64> = part.iter().copied().filter(|&t| is_detector(t)).collect();
                if dets.len() == 1 || dets.len() == 2 {
                    known.insert(dets, part.to_vec());
                }
            }
        }
        let mut extra_lookups = self.extra_lookups;
        let mut rewrites: Vec<(Key, Key)> = Vec::new();
        for ((targets, tag), &p) in &self.errors {
            if p == 0.0 || targets.is_empty() || is_graphlike(targets) {
                continue;
            }
            let mut tail: Vec<u64> = Vec::new();
            for problem in targets.split(|&t| t == SEPARATOR) {
                if brute_force_decomposition(problem, &known, &mut tail, &mut extra_lookups)? {
                    continue;
                }
                if !self.opts.block_decomposition_from_introducing_remnant_edges
                    && decompose_with_remnant(problem, &known, &mut tail)
                {
                    continue;
                }
                if self.opts.ignore_decomposition_failures {
                    tail.extend_from_slice(problem);
                    tail.push(SEPARATOR);
                    continue;
                }
                return Err(format!(
                    "failed to decompose errors into graphlike components with at most two symptoms; the error component that failed to decompose is '{}'",
                    describe(problem)
                ));
            }
            if tail.last() == Some(&SEPARATOR) {
                tail.pop();
            }
            rewrites.push(((targets.clone(), tag.clone()), (tail, tag.clone())));
        }
        self.extra_lookups = extra_lookups;
        for (old, new) in rewrites {
            let p = self.errors.remove(&old).unwrap_or(0.0);
            self.add_error(p, &new.0, &new.1);
        }
        Ok(())
    }
}

/// Probability that exactly one of two independent events happens.
///
/// Written as one fused multiply-add, because that is what Stim's compiled code
/// computes (clang contracts `a * b + c * d` into `fma(a, b, c * d)`); this keeps
/// every probability bit-identical to Stim's.
fn combine(a: f64, b: f64) -> f64 {
    a.mul_add(1.0 - b, (1.0 - a) * b)
}

fn is_graphlike(targets: &[u64]) -> bool {
    targets
        .split(|&t| t == SEPARATOR)
        .all(|part| part.iter().filter(|&&t| is_detector(t)).count() <= 2)
}

/// Stim's `decompose_helper_add_error_combinations`: rewrites composite cases of
/// one channel in terms of its single- and double-detector cases.
fn decompose_locally(masks: &[u64], stored: &mut [Vec<u64>]) {
    let n = masks.len();
    let counts: Vec<u32> = (0..n)
        .map(|k| if k == 0 { 0 } else { masks[k].count_ones() })
        .collect();
    let mut solved = 0u64;
    let mut singles = 0u64;
    for k in 1..n {
        if counts[k] == 1 {
            singles |= masks[k];
            solved |= 1 << k;
        }
    }
    let mut pairs: Vec<usize> = Vec::new();
    for k in 1..n {
        if counts[k] == 2 && masks[k] & !singles != 0 {
            pairs.push(k);
            solved |= 1 << k;
        }
    }
    for k in 1..n {
        if counts[k] == 0 || (solved >> k) & 1 == 1 {
            continue;
        }
        let mut tail: Vec<u64> = Vec::new();
        let goal = masks[k];
        let mut remnants = 'search: {
            if goal & !singles == 0 {
                break 'search goal;
            }
            for &p in &pairs {
                let m = masks[p];
                if goal & m == m && goal & !(singles | m) == 0 {
                    tail.extend_from_slice(&stored[p]);
                    tail.push(SEPARATOR);
                    break 'search goal & !m;
                }
            }
            for i1 in 0..pairs.len() {
                for i2 in i1 + 1..pairs.len() {
                    let (mut k1, mut k2) = (pairs[i1], pairs[i2]);
                    let (m1, m2) = (masks[k1], masks[k2]);
                    if m1 & m2 == 0 && goal & !(singles | m1 | m2) == 0 {
                        if stored[k2] < stored[k1] {
                            std::mem::swap(&mut k1, &mut k2);
                        }
                        tail.extend_from_slice(&stored[k1]);
                        tail.push(SEPARATOR);
                        tail.extend_from_slice(&stored[k2]);
                        tail.push(SEPARATOR);
                        break 'search goal & !(m1 | m2);
                    }
                }
            }
            tail.extend_from_slice(&stored[k]);
            tail.push(SEPARATOR);
            0
        };
        for k2 in 0..n {
            if remnants == 0 {
                break;
            }
            if counts[k2] == 1 && masks[k2] & !remnants == 0 {
                remnants &= !masks[k2];
                tail.extend_from_slice(&stored[k2]);
                tail.push(SEPARATOR);
            }
        }
        if !tail.is_empty() {
            tail.pop();
        }
        stored[k] = tail;
    }
}

fn observable_masks(targets: &[u64]) -> Result<(u64, u64), String> {
    let (mut obs, mut used) = (0u64, 0u64);
    for (k, &t) in targets.iter().enumerate() {
        if is_observable(t) {
            let id = t & !OBSERVABLE_BIT;
            if id >= 64 {
                return Err(
                    "not implemented: decomposing errors with observable ids larger than 63".into(),
                );
            }
            obs |= 1 << id;
            used |= 1 << k;
        }
    }
    Ok((obs, used))
}

/// Known-part lookups each problem of [`brute_force_decomposition`] gets for free.
const FREE_LOOKUPS: u64 = 1 << 10;
/// Lookups all problems of an analysis may take beyond [`FREE_LOOKUPS`]: about a second.
const EXTRA_LOOKUPS: u64 = 1 << 22;

/// Exhaustive search for known parts that add up to a problem (Stim's
/// `brute_force_decomposition_into_known_graphlike_errors`), in Stim's order. The search
/// is exponential in Stim; states that failed are remembered here, which finds the same
/// answer, and the lookups are limited.
struct PartSearch<'a> {
    problem: &'a [u64],
    known: &'a BTreeMap<Vec<u64>, Vec<u64>>,
    out: Vec<Vec<u64>>,
    /// `(used, remaining_obs)` that cannot be completed.
    failed: HashSet<(u64, u64)>,
    lookups_left: u64,
}

impl PartSearch<'_> {
    fn run(&mut self, start: usize, mut used: u64, remaining_obs: u64) -> bool {
        let problem = self.problem;
        // Terms before `start` are used, so the state is `(used, remaining_obs)`.
        let Some(start) = (start..problem.len()).find(|&k| (used >> k) & 1 == 0) else {
            return remaining_obs == 0;
        };
        let state = (used, remaining_obs);
        if self.failed.contains(&state) {
            return false;
        }
        used |= 1 << start;
        let mut key = vec![problem[start]];
        for k in start + 1..=problem.len() {
            if k < problem.len() {
                if (used >> k) & 1 == 1 {
                    continue;
                }
                key.push(problem[k]);
                used ^= 1 << k;
            }
            if self.lookups_left == 0 {
                return false;
            }
            self.lookups_left -= 1;
            if let Some(found) = self.known.get(&key) {
                let change = observable_masks(found).map(|m| m.0).unwrap_or(0);
                if self.run(start + 1, used, remaining_obs ^ change) {
                    self.out.push(found.clone());
                    return true;
                }
            }
            if k < problem.len() {
                key.pop();
                used ^= 1 << k;
            }
        }
        self.failed.insert(state);
        false
    }
}

/// `extra_lookups` is what is left of [`EXTRA_LOOKUPS`]. A search that runs out counts as
/// one that found nothing.
fn brute_force_decomposition(
    problem: &[u64],
    known: &BTreeMap<Vec<u64>, Vec<u64>>,
    tail: &mut Vec<u64>,
    extra_lookups: &mut u64,
) -> Result<bool, String> {
    if problem.len() >= 64 {
        return Err("not implemented: decomposing errors with more than 64 terms".into());
    }
    let (obs, used) = observable_masks(problem)?;
    let mut search = PartSearch {
        problem,
        known,
        out: Vec::new(),
        failed: HashSet::new(),
        lookups_left: FREE_LOOKUPS + *extra_lookups,
    };
    let found = search.run(0, used, obs);
    *extra_lookups = (*extra_lookups).min(search.lookups_left);
    if found {
        for part in search.out.iter().rev() {
            tail.extend_from_slice(part);
            tail.push(SEPARATOR);
        }
    }
    Ok(found)
}

/// Stim's `decompose_and_append_component_to_tail`. Note: on failure Stim discards
/// the whole tail built so far for this error, and so does this.
fn decompose_with_remnant(
    component: &[u64],
    known: &BTreeMap<Vec<u64>, Vec<u64>>,
    tail: &mut Vec<u64>,
) -> bool {
    let mut done: Vec<bool> = component.iter().map(|&t| !is_detector(t)).collect();
    let num_detectors = done.iter().filter(|d| !**d).count();
    if num_detectors <= 2 {
        tail.extend_from_slice(component);
        tail.push(SEPARATOR);
        return true;
    }
    let mut sparse = component.to_vec();
    for k in 0..component.len() {
        if done[k] {
            continue;
        }
        for k2 in k + 1..component.len() {
            if done[k2] {
                continue;
            }
            if let Some(found) = known.get(&vec![component[k], component[k2]]) {
                done[k] = true;
                done[k2] = true;
                tail.extend_from_slice(found);
                tail.push(SEPARATOR);
                xor_into(&mut sparse, found);
                break;
            }
        }
    }
    let mut missed = 0;
    for k in 0..component.len() {
        if !done[k]
            && let Some(found) = known.get(&vec![component[k]])
        {
            done[k] = true;
            tail.extend_from_slice(found);
            tail.push(SEPARATOR);
            xor_into(&mut sparse, found);
        }
        missed += !done[k] as usize;
    }
    if missed <= 2 {
        if !sparse.is_empty() {
            tail.extend_from_slice(&sparse);
            tail.push(SEPARATOR);
        }
        return true;
    }
    tail.clear();
    false
}

/// Stim's `try_disjoint_to_independent_xyz_errors_approx`: independent X, Y, Z
/// probabilities with the same distribution as disjoint ones. None if only an
/// approximation exists.
fn disjoint_to_independent_xyz(x: f64, y: f64, z: f64) -> Option<(f64, f64, f64)> {
    let (ok, v) = disjoint_to_independent_xyz_steps(x, y, z, 50);
    ok.then_some(v)
}

fn disjoint_to_independent_xyz_steps(
    x: f64,
    y: f64,
    z: f64,
    max_steps: usize,
) -> (bool, (f64, f64, f64)) {
    let i = (1.0 - x - y - z).max(0.0);
    if i < x {
        let (ok, (a, b, c)) = disjoint_to_independent_xyz_steps(i, z, y, max_steps);
        return (ok, (1.0 - a, b, c));
    }
    if i < y {
        let (ok, (a, b, c)) = disjoint_to_independent_xyz_steps(z, i, x, max_steps);
        return (ok, (a, 1.0 - b, c));
    }
    if i < z {
        let (ok, (a, b, c)) = disjoint_to_independent_xyz_steps(y, x, i, max_steps);
        return (ok, (a, b, 1.0 - c));
    }
    if x + z < 0.5 && x + y < 0.5 && y + z < 0.5 {
        let s_xz = (1.0 - 2.0 * x - 2.0 * z).sqrt();
        let s_xy = (1.0 - 2.0 * x - 2.0 * y).sqrt();
        let s_yz = (1.0 - 2.0 * y - 2.0 * z).sqrt();
        let a = 0.5 - 0.5 * s_xz * s_xy / s_yz;
        let b = 0.5 - 0.5 * s_xy * s_yz / s_xz;
        let c = 0.5 - 0.5 * s_xz * s_yz / s_xy;
        if a >= 0.0 && b >= 0.0 && c >= 0.0 {
            return (true, (a, b, c));
        }
    }
    let (mut a, mut b, mut c) = (x, y, z);
    for _ in 0..max_steps {
        let (ab, ac, bc) = (a * b, a * c, b * c);
        let (a_i, b_i, c_i) = (1.0 - a, 1.0 - b, 1.0 - c);
        let (ab_i, ac_i, bc_i) = (a_i * b_i, a_i * c_i, b_i * c_i);
        let x2 = a * bc_i + a_i * bc;
        let y2 = b * ac_i + b_i * ac;
        let z2 = c * ab_i + c_i * ab;
        let (dx, dy, dz) = (x2 - x, y2 - y, z2 - z);
        if dx.abs() + dy.abs() + dz.abs() < 1e-14 {
            return (true, (a, b, c));
        }
        a -= dx / (bc_i - bc);
        b -= dy / (ac_i - ac);
        c -= dz / (ab_i - ab);
        a = a.max(0.0);
        b = b.max(0.0);
        c = c.max(0.0);
    }
    (false, (a, b, c))
}

/// The detector error model of a circuit, equal to Stim's
/// `circuit.detector_error_model(**options, flatten_loops=True)`.
pub fn detector_error_model(circuit: &Circuit, opts: &DemOptions) -> Result<Dem, String> {
    if let Some(issue) = circuit.check().into_iter().next() {
        return Err(format!("line {}: {}", issue.line, issue.message));
    }
    let mut a = Analyzer::new(circuit, opts)?;
    a.undo_circuit(circuit)?;
    // Implicit Z-basis initialization at the start.
    a.line = 0;
    for q in 0..a.xs.len() {
        a.check_gauge(
            a.xs[q].clone(),
            "initialization into |0> at the start of the circuit",
            q,
            "",
        )?;
    }
    a.flush()?;
    let mut seen: BTreeSet<u64> = BTreeSet::new();
    Ok(unreversed(&a.reversed, &mut 0, &mut seen))
}

/// The model in time order (Stim's `unreversed`): detector ids relative to the
/// enclosing shifts, and detector/observable lines dropped when an earlier error already
/// names them and they carry no coordinates or tag.
fn unreversed(rev: &[DemInstruction], base: &mut u64, seen: &mut BTreeSet<u64>) -> Dem {
    let mut out = Vec::new();
    let relative = |t: u64, base: u64| if is_detector(t) { t - base } else { t };
    for inst in rev.iter().rev() {
        match inst {
            DemInstruction::ShiftDetectors { shift, .. } => {
                *base += shift;
                out.push(inst.clone());
            }
            DemInstruction::Error {
                probability,
                targets,
                tag,
            } => {
                seen.extend(targets.iter().copied());
                out.push(DemInstruction::Error {
                    probability: *probability,
                    targets: targets.iter().map(|&t| relative(t, *base)).collect(),
                    tag: tag.clone(),
                });
            }
            DemInstruction::Detector {
                coords,
                target,
                tag,
            } => {
                if !coords.is_empty() || !tag.is_empty() || !seen.contains(target) {
                    out.push(DemInstruction::Detector {
                        coords: coords.clone(),
                        target: relative(*target, *base),
                        tag: tag.clone(),
                    });
                }
            }
            DemInstruction::LogicalObservable { target, tag } => {
                if !tag.is_empty() || !seen.contains(target) {
                    out.push(inst.clone());
                }
            }
            DemInstruction::Repeat { count, body, tag } => {
                if *count > 0 {
                    let old = *base;
                    let body = unreversed(&body.instructions, base, seen);
                    let loop_shift = *base - old;
                    *base += loop_shift * (count - 1);
                    out.push(DemInstruction::Repeat {
                        count: *count,
                        body,
                        tag: tag.clone(),
                    });
                }
            }
        }
    }
    Dem { instructions: out }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn analyzer(
        measurements: u64,
        detectors: u64,
        rec: &[(u64, Vec<u64>)],
        xs: Vec<Vec<u64>>,
    ) -> Analyzer {
        Analyzer {
            opts: DemOptions::default(),
            zs: vec![Vec::new(); xs.len()],
            xs,
            rec: rec.iter().cloned().collect(),
            measurements,
            detectors,
            errors: BTreeMap::new(),
            reversed: Vec::new(),
            accumulate: true,
            line: 0,
            work_left: Rc::new(Cell::new(MAX_ANALYSIS_WORK)),
            extra_lookups: EXTRA_LOOKUPS,
        }
    }

    /// Stim's search as it is: exponential, nothing remembered.
    fn plain_search(
        start: usize,
        mut used: u64,
        remaining_obs: u64,
        problem: &[u64],
        known: &BTreeMap<Vec<u64>, Vec<u64>>,
        out: &mut Vec<Vec<u64>>,
    ) -> bool {
        let Some(start) = (start..problem.len()).find(|&k| (used >> k) & 1 == 0) else {
            return remaining_obs == 0;
        };
        used |= 1 << start;
        for k in start + 1..=problem.len() {
            let (mut key, mut used) = (vec![problem[start]], used);
            if k < problem.len() {
                if (used >> k) & 1 == 1 {
                    continue;
                }
                key.push(problem[k]);
                used |= 1 << k;
            }
            if let Some(found) = known.get(&key) {
                let change = observable_masks(found).unwrap().0;
                if plain_search(start + 1, used, remaining_obs ^ change, problem, known, out) {
                    out.push(found.clone());
                    return true;
                }
            }
        }
        false
    }

    #[test]
    fn remembering_failed_states_keeps_the_answer_of_the_search() {
        let mut rng = crate::rng::Rng::new(3);
        let (mut solved, mut unsolved) = (0, 0);
        for case in 0..4000 {
            let n = 3 + rng.next_u64() % 9;
            let density = [0.15, 0.4, 0.9][case % 3];
            let mut known = BTreeMap::new();
            for a in 0..n {
                for b in a..n {
                    if rng.next_f64() < density * if a == b { 0.2 } else { 1.0 } {
                        let key = if a == b { vec![a] } else { vec![a, b] };
                        let mut part = key.clone();
                        part.extend(
                            (0..2)
                                .filter(|_| rng.next_f64() < 0.4)
                                .map(|k| k | OBSERVABLE_BIT),
                        );
                        known.insert(key, part);
                    }
                }
            }
            let mut problem: Vec<u64> = (0..n).collect();
            problem.extend(
                (0..2)
                    .filter(|_| rng.next_f64() < 0.5)
                    .map(|k| k | OBSERVABLE_BIT),
            );
            let (obs, used) = observable_masks(&problem).unwrap();
            let mut expected = Vec::new();
            let found = plain_search(0, used, obs, &problem, &known, &mut expected);
            let expected: Vec<u64> = expected
                .iter()
                .rev()
                .flat_map(|p| p.iter().copied().chain([SEPARATOR]))
                .collect();
            let (mut tail, mut extra) = (Vec::new(), EXTRA_LOOKUPS);
            let got = brute_force_decomposition(&problem, &known, &mut tail, &mut extra).unwrap();
            assert_eq!((got, &tail), (found, &expected), "case {case}");
            *if found { &mut solved } else { &mut unsolved } += 1;
        }
        assert!(solved > 500 && unsolved > 500, "{solved} {unsolved}");
    }

    #[test]
    fn loops_that_never_repeat_run_out_of_work() {
        // Qubit 0 is sensitive to every later detector, so no period is found, and each
        // iteration costs more than the one before.
        let text = "REPEAT 1000000000000000 {\nM 0\nDETECTOR rec[-1]\n}";
        let circuit = Circuit::from_stim_str(text).unwrap();
        for fold_loops in [false, true] {
            let mut a = analyzer(1 << 50, 1 << 50, &[], vec![Vec::new()]);
            a.opts.fold_loops = fold_loops;
            a.work_left = Rc::new(Cell::new(1 << 24));
            let e = a.undo_circuit(&circuit).unwrap_err();
            assert!(e.contains("steps"), "{e}");
            assert!(
                a.detectors > (1 << 50) - (1 << 20),
                "sensitivities are not free"
            );
        }
    }

    #[test]
    fn exhausted_searches_find_nothing_and_leave_easy_ones_alone() {
        // 41 detectors, all pairs known: no exact cover, far too many states.
        let known: BTreeMap<Vec<u64>, Vec<u64>> = (0..41u64)
            .flat_map(|a| (a + 1..41).map(move |b| (vec![a, b], vec![a, b])))
            .collect();
        let hard: Vec<u64> = (0..41).collect();
        let easy: Vec<u64> = (0..40).collect();
        let (mut tail, mut extra) = (Vec::new(), 5000);
        assert!(!brute_force_decomposition(&hard, &known, &mut tail, &mut extra).unwrap());
        assert!(tail.is_empty());
        assert_eq!(extra, 0);
        assert!(brute_force_decomposition(&easy, &known, &mut tail, &mut extra).unwrap());
        assert_eq!(tail.len(), 60); // 20 pairs and separators
        let (mut tail, mut extra) = (Vec::new(), 5000);
        brute_force_decomposition(&easy, &known, &mut tail, &mut extra).unwrap();
        assert_eq!(
            extra, 5000,
            "an easy search takes none of the shared lookups"
        );
    }

    #[test]
    fn shifted_copies_shift_detectors_and_records_but_not_observables() {
        let l0 = OBSERVABLE_BIT;
        // `later` is `earlier` one period (2 measurements, 1 detector) further on.
        let earlier = analyzer(4, 2, &[(3, vec![2, l0])], vec![vec![1, l0]]);
        let later = analyzer(6, 3, &[(5, vec![3, l0])], vec![vec![2, l0]]);
        assert!(earlier.is_shifted_copy(&later));
        // An extra pending record, a missing one, a moved observable, a different qubit.
        let extra = analyzer(6, 3, &[(5, vec![3, l0]), (4, vec![])], vec![vec![2, l0]]);
        assert!(!earlier.is_shifted_copy(&extra));
        assert!(!extra.is_shifted_copy(&later));
        let observable = analyzer(6, 3, &[(5, vec![3, l0 | 1])], vec![vec![2, l0]]);
        assert!(!earlier.is_shifted_copy(&observable));
        let qubit = analyzer(6, 3, &[(5, vec![3, l0])], vec![vec![1, l0]]);
        assert!(!earlier.is_shifted_copy(&qubit));
        // shift_back undoes the period.
        let mut back = later;
        back.shift_back(2, 1);
        assert!(back.is_shifted_copy(&earlier) && earlier.is_shifted_copy(&back));
        assert_eq!((back.measurements, back.detectors), (4, 2));
    }

    #[test]
    fn flattening_expands_blocks_and_applies_shifts() {
        let err = |targets: Vec<u64>| DemInstruction::Error {
            probability: 0.125,
            targets,
            tag: String::new(),
        };
        let det = |coords: Vec<f64>, target| DemInstruction::Detector {
            coords,
            target,
            tag: String::new(),
        };
        let dem = Dem {
            instructions: vec![
                err(vec![0, OBSERVABLE_BIT]),
                DemInstruction::Repeat {
                    count: 2,
                    body: Dem {
                        instructions: vec![
                            err(vec![0, SEPARATOR, 1]),
                            det(vec![1.0, 0.0], 1),
                            DemInstruction::ShiftDetectors {
                                coords: vec![0.0, 1.0],
                                shift: 2,
                                tag: String::new(),
                            },
                        ],
                    },
                    tag: "t".into(),
                },
                det(vec![5.0], 0),
            ],
        };
        assert_eq!(dem.total_detector_shift(), 4);
        assert!(dem.has_repeats());
        let flat = dem.flattened().unwrap();
        assert_eq!(
            flat.instructions,
            vec![
                err(vec![0, OBSERVABLE_BIT]),
                err(vec![0, SEPARATOR, 1]),
                det(vec![1.0, 0.0], 1),
                err(vec![2, SEPARATOR, 3]),
                det(vec![1.0, 1.0], 3),
                det(vec![5.0], 4),
            ]
        );
        assert_eq!(
            dem.to_string(),
            "error(0.125) D0 L0\nrepeat[t] 2 {\n    error(0.125) D0 ^ D1\n    detector(1, 0) D1\n    shift_detectors(0, 1) 2\n}\ndetector(5) D0"
        );
    }
}

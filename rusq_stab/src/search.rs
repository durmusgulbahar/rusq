//! Searches for undetectable logical errors in a detector error model: sets of errors
//! that flip an observable without firing a detector. Their size bounds the distance of
//! a circuit from above.
//!
//! - [`shortest_graphlike_error`]: the smallest set made of errors with at most two
//!   detectors each. Exact, by breadth-first search.
//! - [`undetectable_logical_error`]: also uses errors with more detectors. A heuristic.
//! - [`shortest_error_sat_problem`], [`likeliest_error_sat_problem`]: the exact question
//!   as a maxSAT problem, for solvers.
//!
//! Same results as Stim's functions of these names. [`crate::explain_errors`] finds where
//! in a circuit the errors come from.
//!
//! ```
//! use rusq_stab::{Dem, search::shortest_graphlike_error};
//!
//! let dem = Dem::from_dem_str("error(0.1) D0\nerror(0.1) D0 D1\nerror(0.1) D1 L5\nerror(0.1) D1");
//! let found = shortest_graphlike_error(&dem.unwrap(), true).unwrap();
//! assert_eq!(found.to_string().trim(), "error(1) D1\nerror(1) D1 L5");
//! ```

use crate::dem::{Dem, DemInstruction, SEPARATOR, is_detector};
use crate::limits::check_memory;
use std::collections::{BTreeSet, HashSet};
use std::fmt::Write;

/// "No detector": the boundary, or a symptom that is gone.
const NONE: u32 = u32::MAX;

/// Which detectors and observables one error flips.
struct Symptoms {
    probability: f64,
    /// Sorted, distinct.
    detectors: Vec<u32>,
    /// Bit `k`: the `k`-th observable of [`Errors::observables`].
    observables: u128,
}

/// What to do with errors written as parts, `D0 D1 ^ D2`.
#[derive(Clone, Copy, PartialEq)]
enum Parts {
    /// One error with all the symptoms.
    Join,
    /// One error for each part.
    Split,
    /// Leave the error out.
    Skip,
}

/// The errors of a model with nonzero probability, in order.
struct Errors {
    num_detectors: usize,
    /// The observables that occur, sorted.
    observables: Vec<u64>,
    errors: Vec<Symptoms>,
}

impl Errors {
    fn new(dem: &Dem, parts: Parts) -> Result<Errors, String> {
        let num_detectors = dem.counts()?.num_detectors;
        if num_detectors >= NONE as u64 {
            return Err(format!(
                "a search over {num_detectors} detectors is too large"
            ));
        }
        let flat = dem.flattened()?;
        let lists: Vec<(f64, &[u64])> = flat
            .instructions
            .iter()
            .filter_map(|i| match i {
                DemInstruction::Error {
                    probability,
                    targets,
                    ..
                } if *probability != 0.0
                    && !(parts == Parts::Skip && targets.contains(&SEPARATOR)) =>
                {
                    Some((*probability, targets.as_slice()))
                }
                _ => None,
            })
            .collect();
        let observables: BTreeSet<u64> = lists
            .iter()
            .flat_map(|(_, t)| t.iter().copied())
            .filter(|&t| t != SEPARATOR && !is_detector(t))
            .collect();
        let observables: Vec<u64> = observables.into_iter().collect();
        if observables.len() > 128 {
            return Err(format!(
                "a search over {} observables is not supported, only up to 128",
                observables.len()
            ));
        }
        let mut errors = Vec::with_capacity(lists.len());
        for (probability, targets) in lists {
            let mut add = |part: &[u64]| {
                let mut s = Symptoms {
                    probability,
                    detectors: Vec::new(),
                    observables: 0,
                };
                for &t in part.iter().filter(|&&t| t != SEPARATOR) {
                    if is_detector(t) {
                        toggle(&mut s.detectors, t as u32);
                    } else {
                        s.observables ^= 1 << observables.binary_search(&t).expect("collected");
                    }
                }
                errors.push(s);
            };
            if parts == Parts::Split {
                targets.split(|&t| t == SEPARATOR).for_each(&mut add);
            } else {
                add(targets);
            }
        }
        Ok(Errors {
            num_detectors: num_detectors as usize,
            observables,
            errors,
        })
    }

    /// For each detector, the errors that flip it, those with the same symptoms once.
    fn by_detector(&self) -> Vec<Vec<usize>> {
        let mut seen = HashSet::new();
        let mut at = vec![Vec::new(); self.num_detectors];
        for (i, e) in self.errors.iter().enumerate() {
            if seen.insert((&e.detectors, e.observables)) {
                e.detectors.iter().for_each(|&d| at[d as usize].push(i));
            }
        }
        at
    }

    /// `error(1)` with these symptoms.
    fn instruction(&self, detectors: &[u32], observables: u128) -> DemInstruction {
        let mut targets: Vec<u64> = detectors.iter().map(|&d| d as u64).collect();
        let bits = (0..self.observables.len()).filter(|k| observables >> k & 1 == 1);
        targets.extend(bits.map(|k| self.observables[k]));
        DemInstruction::Error {
            probability: 1.0,
            targets,
            tag: String::new(),
        }
    }
}

/// Adds `d` to a sorted list, or takes it out if it is there.
fn toggle(list: &mut Vec<u32>, d: u32) {
    match list.binary_search(&d) {
        Ok(i) => {
            list.remove(i);
        }
        Err(i) => list.insert(i, d),
    }
}

/// The states a breadth-first search has met, in order: each is what the errors chosen so
/// far flip, and which state it came from. Doubles as the queue.
struct Visited<S> {
    states: Vec<(S, usize)>,
    seen: HashSet<S>,
    bytes: u128,
}

impl<S: Clone + Eq + std::hash::Hash> Visited<S> {
    fn new() -> Self {
        Visited {
            states: Vec::new(),
            seen: HashSet::new(),
            bytes: 0,
        }
    }

    /// Adds `state` if it (`key`: up to equivalence) is new. `extra`: its heap memory.
    fn add(&mut self, state: S, key: S, from: usize, extra: usize) -> Result<bool, String> {
        if !self.seen.insert(key) {
            return Ok(false);
        }
        self.states.push((state, from));
        // A list entry and a hash table entry, both in tables up to twice their size.
        self.bytes += 4 * (std::mem::size_of::<(S, usize)>() + extra) as u128;
        check_memory(self.bytes, "the search for logical errors")?;
        Ok(true)
    }

    /// The states from the last one back to the start.
    fn path(&self) -> Vec<&S> {
        let mut path = Vec::new();
        let mut i = self.states.len() - 1;
        loop {
            path.push(&self.states[i].0);
            if i == self.states[i].1 {
                return path;
            }
            i = self.states[i].1;
        }
    }
}

/// Sorted, and without the errors that occur twice: they cancel. (A search that is cut
/// short can use the same error at two different states.)
fn sorted_model(mut instructions: Vec<DemInstruction>) -> Dem {
    let targets = |i: &DemInstruction| match i {
        DemInstruction::Error { targets, .. } => targets.clone(),
        _ => Vec::new(),
    };
    instructions.sort_by_key(targets);
    let mut kept: Vec<DemInstruction> = Vec::new();
    for i in instructions {
        if kept.last() == Some(&i) {
            kept.pop();
        } else {
            kept.push(i);
        }
    }
    Dem { instructions: kept }
}

/// The smallest set of graphlike errors (at most two detectors each) that flips an
/// observable and fires no detector, as a model of `error(1)` lines. Its length is the
/// graphlike distance; probabilities other than 0 do not matter.
///
/// If `ignore_ungraphlike_errors`, errors with more than two detectors and errors
/// decomposed into parts (`D0 D1 ^ D2`) are skipped. The errors found then exist one by
/// one, so the distance is at most their number. If not, the parts of a decomposed error
/// count as errors of their own, and a part with more than two detectors is refused.
///
/// The search moves one of the two remaining detection events at a time, so each state is
/// a pair of detectors and the observables flipped so far.
pub fn shortest_graphlike_error(dem: &Dem, ignore_ungraphlike_errors: bool) -> Result<Dem, String> {
    /// (the detection event being moved, the one that waits, observables flipped)
    type State = (u32, u32, u128);
    let parts = if ignore_ungraphlike_errors {
        Parts::Skip
    } else {
        Parts::Split
    };
    let mut model = Errors::new(dem, parts)?;
    if !ignore_ungraphlike_errors && model.errors.iter().any(|e| e.detectors.len() > 2) {
        return Err(
            "the model has errors with more than two detectors; ignore them, or decompose \
             the errors when making the model"
                .into(),
        );
    }
    model.errors.retain(|e| e.detectors.len() <= 2);
    if let Some(e) = alone(&model).next() {
        return Ok(sorted_model(vec![model.instruction(&[], e)]));
    }
    let edges = model.by_detector();
    let ends = |e: &Symptoms| (e.detectors[0], *e.detectors.get(1).unwrap_or(&NONE));
    let key = |(a, b, o): State| match a.cmp(&b) {
        std::cmp::Ordering::Less => (a, b, o),
        std::cmp::Ordering::Greater => (b, a, o),
        std::cmp::Ordering::Equal => (NONE, NONE, o),
    };
    let mut visited: Visited<State> = Visited::new();
    visited.add((NONE, NONE, 0), (NONE, NONE, 0), 0, 0)?;
    for (d, at) in edges.iter().enumerate() {
        for e in at.iter().map(|&i| &model.errors[i]) {
            let (a, b) = ends(e);
            if a == d as u32 && e.observables != 0 {
                visited.add((a, b, e.observables), (a, b, e.observables), 0, 0)?;
            }
        }
    }
    let mut i = 1;
    while i < visited.states.len() {
        let (active, held, flipped) = visited.states[i].0;
        for e in edges[active as usize].iter().map(|&i| &model.errors[i]) {
            let (a, b) = ends(e);
            let moved = if a == active { b } else { a };
            let mut next = (moved, held, flipped ^ e.observables);
            let k = key(next);
            if next.0 == NONE {
                next = (held, NONE, next.2);
            }
            if visited.add(next, k, i, 0)? && moved == held {
                let path = visited.path();
                let step = |w: &[&State]| {
                    let mut dets = Vec::new();
                    for d in [w[0].0, w[0].1, w[1].0, w[1].1] {
                        if d != NONE {
                            toggle(&mut dets, d);
                        }
                    }
                    model.instruction(&dets, w[0].2 ^ w[1].2)
                };
                return Ok(sorted_model(path.windows(2).map(step).collect()));
            }
        }
        i += 1;
    }
    Err("no undetectable logical error made of graphlike errors exists".into())
}

/// The observables flipped by each error that fires no detector: a logical error alone.
fn alone(model: &Errors) -> impl DoubleEndedIterator<Item = u128> + '_ {
    let one = |e: &&Symptoms| e.detectors.is_empty() && e.observables != 0;
    model.errors.iter().filter(one).map(|e| e.observables)
}

/// Where [`undetectable_logical_error`] stops looking.
#[derive(Clone, Copy, Debug)]
pub struct SearchLimits {
    /// Sets of errors that leave more detection events than this are given up.
    pub max_detection_events: usize,
    /// Errors that fire more detectors than this are not used.
    pub max_error_degree: usize,
    /// Never add an error that raises the number of detection events. Much faster.
    pub only_shrinking: bool,
}

/// A small set of errors that flips an observable and fires no detector, found by
/// repeatedly cancelling the lowest detection event, breadth first. Unlike
/// [`shortest_graphlike_error`] it uses errors with any number of detectors, but the
/// result is only an upper bound on the distance: cutting the search short can miss
/// smaller sets, and which are missed depends on the limits and the circuit.
///
/// Exponential without tight limits; stops with an error when the memory limit is reached.
pub fn undetectable_logical_error(dem: &Dem, limits: &SearchLimits) -> Result<Dem, String> {
    type State = (Vec<u32>, u128);
    if limits.max_detection_events == 2 && limits.max_error_degree == 2 {
        return shortest_graphlike_error(dem, true);
    }
    let mut model = Errors::new(dem, Parts::Join)?;
    model
        .errors
        .retain(|e| e.detectors.len() <= limits.max_error_degree);
    if let Some(e) = alone(&model).next_back() {
        return Ok(sorted_model(vec![model.instruction(&[], e)]));
    }
    let edges = model.by_detector();
    let mut visited: Visited<State> = Visited::new();
    visited.add((Vec::new(), 0), (Vec::new(), 0), 0, 0)?;
    for (d, at) in edges.iter().enumerate() {
        for e in at.iter().map(|&i| &model.errors[i]) {
            if e.detectors[0] == d as u32 && e.observables != 0 {
                let s = (e.detectors.clone(), e.observables);
                visited.add(s.clone(), s, 0, 4 * e.detectors.len())?;
            }
        }
    }
    let mut i = 0;
    while i + 1 < visited.states.len() {
        i += 1;
        let (events, flipped) = visited.states[i].0.clone();
        if events.len() > limits.max_detection_events {
            continue; // a first error that already is too large
        }
        for e in edges[events[0] as usize].iter().map(|&i| &model.errors[i]) {
            let mut next = events.clone();
            e.detectors.iter().for_each(|&d| toggle(&mut next, d));
            if next.len() > limits.max_detection_events
                || limits.only_shrinking && next.len() > events.len()
            {
                continue;
            }
            let done = next.is_empty();
            let s = (next, flipped ^ e.observables);
            let extra = 4 * s.0.len();
            if visited.add(s.clone(), s, i, extra)? && done {
                let path = visited.path();
                let step = |w: &[&State]| {
                    let mut dets = w[0].0.clone();
                    w[1].0.iter().for_each(|&d| toggle(&mut dets, d));
                    model.instruction(&dets, w[0].1 ^ w[1].1)
                };
                return Ok(sorted_model(path.windows(2).map(step).collect()));
            }
        }
    }
    Err("no undetectable logical error found within these limits".into())
}

// ------------------------------------------------------------------ maxSAT

/// The distance as a maxSAT problem in WDIMACS format: a solver's optimum is the smallest
/// number of errors that flips an observable and fires no detector.
pub fn shortest_error_sat_problem(dem: &Dem) -> Result<String, String> {
    sat_problem(dem, None)
}

/// Like [`shortest_error_sat_problem`], for the likeliest set instead of the smallest:
/// weights are log-odds, scaled so that the largest is `quantization`.
pub fn likeliest_error_sat_problem(dem: &Dem, quantization: u32) -> Result<String, String> {
    if quantization < 1 {
        return Err("the quantization must be at least 1".into());
    }
    sat_problem(dem, Some(quantization))
}

/// Variables 1, 2, ... say which errors happen. A running parity per detector and
/// observable gets a new variable `z = x xor y` for every error after the first; at the
/// end the detectors' must be false and one of the observables' true.
///
/// The same text as Stim's, but for observables no error flips, which Stim writes as the
/// variable 2^64 - 1 (seen in 1.16.0), and for errors with probability 1.
fn sat_problem(dem: &Dem, quantization: Option<u32>) -> Result<String, String> {
    let Errors {
        num_detectors,
        observables,
        errors,
    } = Errors::new(dem, Parts::Join)?;
    if observables.is_empty() {
        // Nothing flips an observable: a problem without a solution.
        return Ok("p wcnf 1 2 3\n3 -1 0\n3 1 0\n".into());
    }
    let log_odds = |p: f64| ((1.0 - p) / p).ln();
    let largest = errors
        .iter()
        .map(|e| log_odds(e.probability).abs())
        .filter(|w| w.is_finite())
        .fold(0.0, f64::max);
    /// The clause weight that stands for "must hold", known once all clauses are.
    const HARD: u64 = 0;
    let mut clauses: Vec<(u64, Vec<i64>)> = Vec::new();
    let mut variables = errors.len() as i64;
    let mut parities: Vec<Option<i64>> = vec![None; num_detectors + observables.len()];
    for (i, e) in errors.iter().enumerate() {
        let y = i as i64 + 1;
        let flipped = (0..observables.len()).filter(|k| e.observables >> k & 1 == 1);
        let rows = e.detectors.iter().map(|&d| d as usize);
        for row in rows.chain(flipped.map(|k| num_detectors + k)) {
            parities[row] = Some(match parities[row] {
                None => y,
                Some(x) => {
                    variables += 1;
                    let z = variables;
                    for c in [[x, y, -z], [x, -y, z], [-x, y, z], [-x, -y, -z]] {
                        clauses.push((HARD, c.to_vec()));
                    }
                    z
                }
            });
        }
        match quantization {
            None => clauses.push((1, vec![-y])),
            Some(_) if e.probability == 1.0 => clauses.push((HARD, vec![y])),
            Some(q) => {
                let w = log_odds(e.probability);
                let weight = (w.abs() / largest * q as f64).round() as u64;
                if weight > 0 {
                    clauses.push((weight, vec![if w > 0.0 { -y } else { y }]));
                }
            }
        }
        check_memory(clauses.len() as u128 * 80, "the maxSAT problem")?;
    }
    let (detectors, flips) = parities.split_at(num_detectors);
    clauses.extend(detectors.iter().flatten().map(|&x| (HARD, vec![-x])));
    clauses.push((HARD, flips.iter().flatten().copied().collect()));
    // More than all other clauses together.
    let hard = clauses.len() as u64 * quantization.unwrap_or(1) as u64 + 1;
    let mut out = format!("p wcnf {variables} {} {hard}\n", clauses.len());
    for (weight, literals) in &clauses {
        let weight = if *weight == HARD { hard } else { *weight };
        write!(out, "{weight}").unwrap();
        literals.iter().for_each(|l| write!(out, " {l}").unwrap());
        out.push_str(" 0\n");
    }
    Ok(out)
}

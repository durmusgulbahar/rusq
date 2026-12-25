//! Where in a circuit the errors of its detector error model come from.
//!
//! [`explain_errors`] walks the circuit backwards like the error analyzer. At every noise
//! instruction it looks up what each single fault there would flip, and lists the fault
//! under that set of detectors and observables. Same errors, faults and text as Stim's
//! `Circuit.explain_detector_error_model_errors`; also explains the noise of `MPAD`,
//! which Stim leaves out.

use super::*;
use crate::circuit::count_results;
use crate::search::{SearchLimits, shortest_graphlike_error, undetectable_logical_error};
use crate::text::{format_number, write_tag};
use std::cmp::Ordering;
use std::fmt::Write;
use std::ops::Range;

/// A detector or observable (Stim's encoding), or a target of an instruction, with the
/// coordinates the circuit gives it.
#[derive(Clone, Debug, PartialEq)]
pub struct WithCoords<T> {
    pub target: T,
    pub coords: Vec<f64>,
}

/// One error of a detector error model, and the faults that cause it on their own.
#[derive(Clone, Debug, PartialEq)]
pub struct ExplainedError {
    /// Detectors, then observables, sorted.
    pub symptoms: Vec<WithCoords<u64>>,
    /// Empty if no single fault has these symptoms.
    pub faults: Vec<Fault>,
}

/// One thing that can go wrong at one place in a circuit.
#[derive(Clone, Debug, PartialEq)]
pub struct Fault {
    /// Paulis applied by the noise.
    pub flipped_paulis: Vec<WithCoords<Target>>,
    pub flipped_measurement: Option<FlippedMeasurement>,
    /// `TICK`s before it.
    pub ticks_before: u64,
    /// The instruction: outermost block first.
    pub stack: Vec<StackFrame>,
    pub gate: Gate,
    pub args: Vec<f64>,
    pub tag: String,
    /// Which targets of the instruction are involved, and those targets.
    pub target_range: Range<usize>,
    pub targets: Vec<WithCoords<Target>>,
}

/// A measurement result that is recorded wrong.
#[derive(Clone, Debug, PartialEq)]
pub struct FlippedMeasurement {
    pub record_index: u64,
    /// What it measures; empty for heralds and padding.
    pub observable: Vec<WithCoords<Target>>,
}

/// An instruction in a circuit or in the body of a `REPEAT` block.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct StackFrame {
    pub instruction: usize,
    /// How often the block has run before (0 for the circuit itself).
    pub iteration: u64,
    /// The count if the instruction is a `REPEAT` block, else 0.
    pub repetitions: u64,
}

impl Fault {
    /// Whether to report this fault instead of `other`, as Stim decides it: with equally
    /// wide measurements, fewer Paulis, then earlier and lower targets. Otherwise the
    /// fault found first stays.
    fn is_simpler_than(&self, other: &Fault) -> bool {
        let frame = |s: &StackFrame| (s.instruction, s.iteration, s.repetitions);
        let place = |f: &Fault| f.stack.iter().map(frame).collect::<Vec<_>>();
        self.measured().len() == other.measured().len()
            && match self.order().partial_cmp(&other.order()) {
                Some(Ordering::Equal) => self.tag == other.tag && place(self) < place(other),
                order => order == Some(Ordering::Less),
            }
    }

    fn measured(&self) -> &[WithCoords<Target>] {
        let m = self.flipped_measurement.as_ref();
        m.map_or(&[], |m| &m.observable)
    }

    fn order(&self) -> impl PartialOrd + '_ {
        fn bits(targets: &[WithCoords<Target>]) -> Vec<u32> {
            targets.iter().map(|t| t.target.0).collect()
        }
        let record = self.flipped_measurement.as_ref().map(|m| m.record_index);
        (
            (self.flipped_paulis.len(), self.ticks_before),
            bits(&self.flipped_paulis),
            (record.unwrap_or(u64::MAX), bits(self.measured())),
            (self.target_range.start, self.target_range.end),
            bits(&self.targets),
            (&self.args, self.gate.name()),
        )
    }
}

/// The faults behind the errors of a circuit's detector error model, one entry per error,
/// sorted by symptoms.
///
/// - `filter`: only the errors of this model (probabilities do not matter, parts are
///   joined). Those that no single fault causes are returned without faults.
/// - `one_fault`: only the simplest fault for each error.
pub fn explain_errors(
    circuit: &Circuit,
    filter: Option<&Dem>,
    one_fault: bool,
) -> Result<Vec<ExplainedError>, String> {
    if let Some(issue) = circuit.check().into_iter().next() {
        return Err(format!("line {}: {}", issue.line, issue.message));
    }
    check_work(circuit.work(), MAX_ANALYSIS_WORK)?;
    let coords = Coordinates::of(circuit);
    let mut found = BTreeMap::new();
    if let Some(dem) = filter {
        for inst in dem.flattened()?.instructions {
            if let DemInstruction::Error { targets, .. } = inst {
                let mut symptoms = Vec::new();
                for t in targets.into_iter().filter(|&t| t != SEPARATOR) {
                    xor_item(&mut symptoms, t);
                }
                found.insert(symptoms, Vec::new());
            }
        }
    }
    let opts = DemOptions {
        allow_gauge_detectors: true,
        approximate_disjoint_errors: 1.0,
        ..DemOptions::default()
    };
    let mut analyzer = Analyzer::new(circuit, &opts)?;
    analyzer.accumulate = false; // only the sensitivities are needed
    let mut walk = Walk {
        analyzer,
        coords: &coords,
        only_listed: filter.is_some(),
        one_fault,
        found,
        bytes: 0,
        ticks: circuit.stats().num_ticks,
        stack: Vec::new(),
    };
    walk.block(circuit, 1)?;
    let detectors = &coords.detectors;
    Ok(walk
        .found
        .into_iter()
        .map(|(symptoms, faults)| ExplainedError {
            symptoms: symptoms
                .into_iter()
                .map(|target| WithCoords {
                    target,
                    coords: usize::try_from(target)
                        .ok()
                        .and_then(|d| detectors.get(d).cloned())
                        .unwrap_or_default(),
                })
                .collect(),
            faults,
        })
        .collect())
}

/// [`shortest_graphlike_error`] of a circuit's error model, explained. If
/// `ignore_ungraphlike_errors` is false, errors with more than two detectors are
/// decomposed first (and it is an error if that fails).
pub fn explain_shortest_graphlike_error(
    circuit: &Circuit,
    ignore_ungraphlike_errors: bool,
    one_fault: bool,
) -> Result<Vec<ExplainedError>, String> {
    let opts = DemOptions {
        decompose_errors: !ignore_ungraphlike_errors,
        ..search_options()
    };
    let dem = detector_error_model(circuit, &opts)?;
    let found = shortest_graphlike_error(&dem, ignore_ungraphlike_errors)?;
    explain_errors(circuit, Some(&found), one_fault)
}

/// [`undetectable_logical_error`] of a circuit's error model, explained.
pub fn explain_undetectable_logical_error(
    circuit: &Circuit,
    limits: &SearchLimits,
    one_fault: bool,
) -> Result<Vec<ExplainedError>, String> {
    let dem = detector_error_model(circuit, &search_options())?;
    let found = undetectable_logical_error(&dem, limits)?;
    explain_errors(circuit, Some(&found), one_fault)
}

/// The options to make a model for a search with: probabilities do not matter, so disjoint
/// errors may be approximated as independent ones.
pub fn search_options() -> DemOptions {
    DemOptions {
        fold_loops: true,
        approximate_disjoint_errors: 1.0,
        ..DemOptions::default()
    }
}

/// Coordinates given by `QUBIT_COORDS` and `DETECTOR`, `SHIFT_COORDS` applied.
struct Coordinates {
    qubits: HashMap<u32, Vec<f64>>,
    detectors: Vec<Vec<f64>>,
}

impl Coordinates {
    fn of(circuit: &Circuit) -> Coordinates {
        let mut shift: Vec<f64> = Vec::new();
        let mut c = Coordinates {
            qubits: HashMap::new(),
            detectors: Vec::new(),
        };
        circuit.for_each_instruction(&mut |inst| {
            let shifted = |shift: &[f64]| -> Vec<f64> {
                let at = |i: usize| shift.get(i).unwrap_or(&0.0);
                inst.args
                    .iter()
                    .enumerate()
                    .map(|(i, a)| a + at(i))
                    .collect()
            };
            match inst.gate {
                Gate::ShiftCoords => {
                    shift.resize(shift.len().max(inst.args.len()), 0.0);
                    shift.iter_mut().zip(inst.args).for_each(|(s, a)| *s += a);
                }
                Gate::Detector => c.detectors.push(shifted(&shift)),
                Gate::QubitCoords => inst.targets.iter().for_each(|t| {
                    c.qubits.insert(t.value(), shifted(&shift));
                }),
                _ => {}
            }
        });
        c
    }

    fn with(&self, targets: &[Target]) -> Vec<WithCoords<Target>> {
        let coords = |t: &Target| self.qubits.get(&t.value()).filter(|_| t.has_qubit());
        targets
            .iter()
            .map(|t| WithCoords {
                target: *t,
                coords: coords(t).cloned().unwrap_or_default(),
            })
            .collect()
    }
}

/// The walk back through the circuit.
struct Walk<'a> {
    analyzer: Analyzer,
    coords: &'a Coordinates,
    /// Whether to add no errors to `found`.
    only_listed: bool,
    one_fault: bool,
    found: BTreeMap<Vec<u64>, Vec<Fault>>,
    bytes: u128,
    ticks: u64,
    stack: Vec<StackFrame>,
}

impl Walk<'_> {
    fn block(&mut self, block: &Circuit, count: u64) -> Result<(), String> {
        self.stack.push(StackFrame::default());
        let top = self.stack.len() - 1;
        for iteration in (0..count).rev() {
            self.stack[top].iteration = iteration;
            self.analyzer.spend(1)?;
            for index in (0..block.len()).rev() {
                self.stack[top].instruction = index;
                match block.item(index) {
                    Item::Instruction(inst) => {
                        self.analyzer.line = inst.line;
                        self.analyzer.spend(self.analyzer.steps(&inst))?;
                        self.ticks -= (inst.gate == Gate::Tick) as u64;
                        if self.faults(&inst)? {
                            self.analyzer.undo(&inst)?;
                        }
                    }
                    Item::Repeat { count, body, .. } => {
                        self.stack[top].repetitions = count;
                        self.block(body, count)?;
                        self.stack[top].repetitions = 0;
                    }
                }
            }
        }
        self.stack.pop();
        Ok(())
    }

    /// Records every fault of one instruction. False if it only is noise, and there is
    /// nothing to undo.
    fn faults(&mut self, inst: &Instruction<'_>) -> Result<bool, String> {
        use Gate::*;
        const PAULIS: [(bool, bool); 4] = // I, X, Y, Z as (x, z)
            [(false, false), (true, false), (true, true), (false, true)];
        let (t, a) = (inst.targets, inst.args);
        let single = |k: usize, p: usize| {
            let (x, z) = PAULIS[p];
            let pauli = Target::pauli(t[k].value(), x, z);
            if p == 0 { vec![] } else { vec![pauli] }
        };
        let measured = self.analyzer.measurements - count_results(inst);
        match inst.gate {
            XError | YError | ZError | Depolarize1 | PauliChannel1 => {
                let p = match inst.gate {
                    XError => [a[0], 0.0, 0.0],
                    YError => [0.0, a[0], 0.0],
                    ZError => [0.0, 0.0, a[0]],
                    Depolarize1 => [a[0]; 3],
                    _ => [a[0], a[1], a[2]],
                };
                for pauli in (1..4).filter(|i| p[i - 1] > 0.0) {
                    for k in (0..t.len()).rev() {
                        self.fault(inst, k..k + 1, single(k, pauli), None)?;
                    }
                }
            }
            Depolarize2 | PauliChannel2 => {
                for k in (0..t.len()).step_by(2) {
                    for i in 1..16 {
                        if a[if a.len() == 1 { 0 } else { i - 1 }] > 0.0 {
                            let mut paulis = single(k, i / 4);
                            paulis.extend(single(k + 1, i % 4));
                            self.fault(inst, k..k + 2, paulis, None)?;
                        }
                    }
                }
            }
            CorrelatedError | ElseCorrelatedError => {
                if a[0] > 0.0 {
                    self.fault(inst, 0..t.len(), t.to_vec(), None)?;
                }
            }
            HeraldedErase | HeraldedPauliChannel1 => {
                for k in (0..t.len()).rev() {
                    for p in (0..4).filter(|&p| a[if a.len() == 1 { 0 } else { p }] > 0.0) {
                        let herald = Some((measured + k as u64, vec![]));
                        self.fault(inst, k..k + 1, single(k, p), herald)?;
                    }
                }
                return Ok(true);
            }
            g if g.has(crate::gates::PRODUCES_RESULTS) && a.first().is_some_and(|&p| p > 0.0) => {
                let (x, z) = match g {
                    Mx | Mrx | Mxx => PAULIS[1],
                    My | Mry | Myy => PAULIS[2],
                    _ => PAULIS[3],
                };
                let mut ranges: Vec<Range<usize>> = Vec::new();
                let step = 1 + g.has(crate::gates::TARGETS_PAIRS) as usize;
                for k in (0..t.len()).step_by(step) {
                    match ranges.last_mut() {
                        Some(r) if t[k].is_combiner() || t[k - 1].is_combiner() => r.end = k + 1,
                        _ => ranges.push(k..k + step),
                    }
                }
                for (i, range) in ranges.into_iter().enumerate().rev() {
                    let measures = |t: &Target| match g {
                        Mpad => None,
                        Mpp => Some(*t).filter(|t| !t.is_combiner()),
                        _ => Some(Target(t.0 | Target::pauli(0, x, z).0)),
                    };
                    let observable = t[range.clone()].iter().filter_map(measures).collect();
                    let result = Some((measured + i as u64, observable));
                    self.fault(inst, range, vec![], result)?;
                }
                return Ok(true);
            }
            _ => return Ok(true),
        }
        Ok(false)
    }

    /// Records one fault: these Paulis, and this measurement result, are flipped.
    fn fault(
        &mut self,
        inst: &Instruction<'_>,
        range: Range<usize>,
        paulis: Vec<Target>,
        measurement: Option<(u64, Vec<Target>)>,
    ) -> Result<(), String> {
        let a = &self.analyzer;
        let mut symptoms = Vec::new();
        if let Some((index, _)) = &measurement {
            symptoms = a.rec.get(index).cloned().unwrap_or_default();
        }
        for t in &paulis {
            let q = t.value() as usize;
            if t.0 & TARGET_PAULI_X_BIT != 0 {
                xor_into(&mut symptoms, &a.zs[q]);
            }
            if t.0 & TARGET_PAULI_Z_BIT != 0 {
                xor_into(&mut symptoms, &a.xs[q]);
            }
        }
        if symptoms.is_empty() || self.only_listed && !self.found.contains_key(&symptoms) {
            return Ok(());
        }
        let fault = Fault {
            flipped_paulis: self.coords.with(&paulis),
            flipped_measurement: measurement.map(|(record_index, observable)| FlippedMeasurement {
                record_index,
                observable: self.coords.with(&observable),
            }),
            ticks_before: self.ticks,
            stack: self.stack.clone(),
            gate: inst.gate,
            args: inst.args.to_vec(),
            tag: inst.tag.to_string(),
            targets: self.coords.with(&inst.targets[range.clone()]),
            target_range: range,
        };
        let faults = self.found.entry(symptoms).or_default();
        if !self.one_fault || faults.is_empty() {
            let targets = fault.targets.len() + fault.flipped_paulis.len();
            self.bytes += 2 * (size_of::<Fault>() + 56 * targets) as u128;
            faults.push(fault);
            return check_memory(self.bytes, "the list of faults");
        }
        if fault.is_simpler_than(&faults[0]) {
            faults[0] = fault;
        }
        Ok(())
    }
}

// ------------------------------------------------------------------ text

fn write_coords(out: &mut String, coords: &[f64]) {
    if !coords.is_empty() {
        let c: Vec<String> = coords.iter().map(|&x| format_number(x)).collect();
        write!(out, "[coords {}]", c.join(",")).unwrap();
    }
}

fn joined(targets: &[WithCoords<Target>], between: &str) -> String {
    let mut out = String::new();
    let mut glue = "";
    for t in targets {
        if t.target.is_combiner() {
            glue = "*";
            continue;
        }
        write!(out, "{glue}{}", t.target).unwrap();
        write_coords(&mut out, &t.coords);
        glue = between;
    }
    out
}

impl fmt::Display for Fault {
    /// Stim's `CircuitErrorLocation` text.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        writeln!(f, "CircuitErrorLocation {{")?;
        if !self.tag.is_empty() {
            writeln!(f, "    noise_tag: {}", self.tag)?;
        }
        if !self.flipped_paulis.is_empty() {
            let paulis = joined(&self.flipped_paulis, "*");
            writeln!(f, "    flipped_pauli_product: {paulis}")?;
        }
        if let Some(m) = &self.flipped_measurement {
            let name = "    flipped_measurement.measure";
            writeln!(f, "{name}ment_record_index: {}", m.record_index)?;
            if !m.observable.is_empty() {
                writeln!(f, "{name}d_observable: {}", joined(&m.observable, "*"))?;
            }
        }
        writeln!(f, "    Circuit location stack trace:")?;
        writeln!(f, "        (after {} TICKs)", self.ticks_before)?;
        for (depth, frame) in self.stack.iter().enumerate() {
            if depth > 0 {
                writeln!(f, "        after {} completed iterations", frame.iteration)?;
            }
            let what = if frame.repetitions > 0 {
                format!("a REPEAT {} block", frame.repetitions)
            } else {
                self.gate.name().to_string()
            };
            let place = if depth > 0 { "REPEAT block" } else { "circuit" };
            let number = frame.instruction + 1;
            writeln!(
                f,
                "        at instruction #{number} ({what}) in the {place}"
            )?;
        }
        let (start, end) = (self.target_range.start + 1, self.target_range.end);
        if start == end {
            writeln!(f, "        at target #{start} of the instruction")?;
        } else {
            writeln!(
                f,
                "        at targets #{start} to #{end} of the instruction"
            )?;
        }
        let mut call = self.gate.name().to_string();
        write_tag(&mut call, &self.tag);
        let args: Vec<String> = self.args.iter().map(|&a| format_number(a)).collect();
        write!(call, "({}) {}", args.join(", "), joined(&self.targets, " "))?;
        write!(f, "        resolving to {call}\n}}")
    }
}

impl fmt::Display for ExplainedError {
    /// Stim's `ExplainedError` text.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "ExplainedError {{\n    dem_error_terms:")?;
        for s in &self.symptoms {
            write_target(f, s.target)?;
            let mut coords = String::new();
            write_coords(&mut coords, &s.coords);
            write!(f, "{coords}")?;
        }
        writeln!(f)?;
        if self.faults.is_empty() {
            writeln!(f, "    [no single circuit error had these exact symptoms]")?;
        }
        for fault in &self.faults {
            for line in fault.to_string().lines() {
                writeln!(f, "    {line}")?;
            }
        }
        write!(f, "}}")
    }
}

//! Circuit data structure for the Stim circuit format.
//!
//! Layout follows Stim (`src/stim/circuit/circuit.h`): instructions point into
//! shared target/argument/tag buffers, so a circuit is a few large vectors
//! instead of one allocation per instruction. REPEAT bodies are separate
//! circuits in `blocks`.

use crate::gates::*;
use crate::limits::MAX_BLOCK_DEPTH;
use std::fmt;
use std::ops::Range;

// Target encoding, identical to Stim (`gate_target.h`): 24-bit value + flags.
pub const TARGET_VALUE_MASK: u32 = (1 << 24) - 1;
pub const TARGET_INVERTED_BIT: u32 = 1 << 31;
pub const TARGET_PAULI_X_BIT: u32 = 1 << 30;
pub const TARGET_PAULI_Z_BIT: u32 = 1 << 29;
pub const TARGET_RECORD_BIT: u32 = 1 << 28;
pub const TARGET_COMBINER: u32 = 1 << 27;
pub const TARGET_SWEEP_BIT: u32 = 1 << 26;

/// One gate target: a qubit, `!qubit`, `rec[-k]`, `sweep[k]`, a Pauli target
/// like `X3`, or the combiner `*`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Target(pub u32);

impl Target {
    pub fn qubit(q: u32) -> Target {
        Target(q)
    }
    pub fn rec(lookback: u32) -> Target {
        Target(lookback | TARGET_RECORD_BIT)
    }
    pub fn sweep(index: u32) -> Target {
        Target(index | TARGET_SWEEP_BIT)
    }
    pub fn pauli(q: u32, x: bool, z: bool) -> Target {
        let mut t = q;
        if x {
            t |= TARGET_PAULI_X_BIT;
        }
        if z {
            t |= TARGET_PAULI_Z_BIT;
        }
        Target(t)
    }
    pub fn combiner() -> Target {
        Target(TARGET_COMBINER)
    }
    pub fn inverted(self) -> Target {
        Target(self.0 ^ TARGET_INVERTED_BIT)
    }

    /// The qubit index, lookback or sweep index, without flags.
    pub fn value(self) -> u32 {
        self.0 & TARGET_VALUE_MASK
    }
    pub fn is_combiner(self) -> bool {
        self.0 == TARGET_COMBINER
    }
    pub fn is_record(self) -> bool {
        self.0 & TARGET_RECORD_BIT != 0
    }
    pub fn is_sweep(self) -> bool {
        self.0 & TARGET_SWEEP_BIT != 0
    }
    pub fn is_inverted(self) -> bool {
        self.0 & TARGET_INVERTED_BIT != 0
    }
    pub fn is_pauli(self) -> bool {
        self.0 & (TARGET_PAULI_X_BIT | TARGET_PAULI_Z_BIT) != 0
    }
    pub fn is_bit(self) -> bool {
        self.is_record() || self.is_sweep()
    }
    /// True for targets that name a qubit (plain, inverted or Pauli).
    pub fn has_qubit(self) -> bool {
        !self.is_bit() && !self.is_combiner()
    }
}

impl fmt::Display for Target {
    /// Same text as Stim's `GateTarget::write_succinct`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.is_combiner() {
            return f.write_str("*");
        }
        if self.is_inverted() {
            f.write_str("!")?;
        }
        if self.is_pauli() {
            let x = self.0 & TARGET_PAULI_X_BIT != 0;
            let z = self.0 & TARGET_PAULI_Z_BIT != 0;
            f.write_str(["I", "X", "Z", "Y"][x as usize + 2 * z as usize])?;
        }
        if self.is_record() {
            write!(f, "rec[-{}]", self.value())
        } else if self.is_sweep() {
            write!(f, "sweep[{}]", self.value())
        } else {
            write!(f, "{}", self.value())
        }
    }
}

#[derive(Clone, Debug)]
struct Op {
    gate: Gate,
    targets: Range<usize>,
    args: Range<usize>,
    tag: Range<usize>,
    /// REPEAT only: repetition count and index into `blocks`.
    repeat: Option<(u64, usize)>,
    /// Source line (1-based) of the first instruction fused into this one; 0 if built in code.
    line: usize,
}

/// A borrowed view of one instruction.
#[derive(Clone, Copy, Debug)]
pub struct Instruction<'a> {
    pub gate: Gate,
    pub targets: &'a [Target],
    pub args: &'a [f64],
    pub tag: &'a str,
    pub line: usize,
}

/// One item of a circuit: an instruction or a REPEAT block.
#[derive(Clone, Copy, Debug)]
pub enum Item<'a> {
    Instruction(Instruction<'a>),
    Repeat {
        count: u64,
        body: &'a Circuit,
        tag: &'a str,
        line: usize,
    },
}

/// A quantum circuit in the Stim circuit format.
#[derive(Clone, Debug, Default)]
pub struct Circuit {
    ops: Vec<Op>,
    targets: Vec<Target>,
    args: Vec<f64>,
    tags: String,
    blocks: Vec<Circuit>,
    /// Nesting depth of the REPEAT blocks (0 without any), at most [`MAX_BLOCK_DEPTH`].
    depth: usize,
}

/// Sizes of a circuit, counted through REPEAT blocks (with saturating arithmetic).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Stats {
    pub num_qubits: u64,
    pub num_measurements: u64,
    pub num_detectors: u64,
    pub num_observables: u64,
    pub num_ticks: u64,
    pub num_sweep_bits: u64,
    pub max_lookback: u64,
}

/// A problem found by [`Circuit::check`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Issue {
    pub line: usize,
    pub message: String,
}

impl Circuit {
    pub fn new() -> Circuit {
        Circuit::default()
    }

    /// Number of top-level items (instructions and REPEAT blocks).
    pub fn len(&self) -> usize {
        self.ops.len()
    }

    pub fn is_empty(&self) -> bool {
        self.ops.is_empty()
    }

    pub fn item(&self, index: usize) -> Item<'_> {
        let op = &self.ops[index];
        let tag = &self.tags[op.tag.clone()];
        match op.repeat {
            Some((count, block)) => Item::Repeat {
                count,
                body: &self.blocks[block],
                tag,
                line: op.line,
            },
            None => Item::Instruction(Instruction {
                gate: op.gate,
                targets: &self.targets[op.targets.clone()],
                args: &self.args[op.args.clone()],
                tag,
                line: op.line,
            }),
        }
    }

    pub fn items(&self) -> impl Iterator<Item = Item<'_>> + '_ {
        (0..self.ops.len()).map(|k| self.item(k))
    }

    /// Calls `f` for every instruction in execution order, unrolling REPEAT blocks.
    pub fn for_each_instruction(&self, f: &mut impl FnMut(&Instruction<'_>)) {
        for item in self.items() {
            match item {
                Item::Instruction(inst) => f(&inst),
                Item::Repeat { count, body, .. } => {
                    for _ in 0..count {
                        body.for_each_instruction(f);
                    }
                }
            }
        }
    }

    /// Appends an instruction after validating it (same rules as Stim).
    /// Fuses it into the previous instruction when Stim would.
    pub fn append(
        &mut self,
        gate: Gate,
        targets: &[Target],
        args: &[f64],
        tag: &str,
    ) -> Result<(), String> {
        self.append_at_line(gate, targets, args, tag, 0)
    }

    pub(crate) fn append_at_line(
        &mut self,
        gate: Gate,
        targets: &[Target],
        args: &[f64],
        tag: &str,
        line: usize,
    ) -> Result<(), String> {
        if gate.has(IS_BLOCK) {
            return Err("Use append_repeat for REPEAT blocks.".to_string());
        }
        validate(gate, targets, args)?;

        // Fuse: same gate, args and tag, fusable, and the previous targets end the buffer.
        if let Some(last) = self.ops.last_mut()
            && last.repeat.is_none()
            && last.gate == gate
            && !gate.has(IS_NOT_FUSABLE)
            && last.targets.end == self.targets.len()
            && self.args[last.args.clone()] == *args
            && self.tags[last.tag.clone()] == *tag
        {
            self.targets.extend_from_slice(targets);
            last.targets.end = self.targets.len();
            return Ok(());
        }

        let t0 = self.targets.len();
        self.targets.extend_from_slice(targets);
        let a0 = self.args.len();
        self.args.extend_from_slice(args);
        let g0 = self.tags.len();
        self.tags.push_str(tag);
        self.ops.push(Op {
            gate,
            targets: t0..self.targets.len(),
            args: a0..self.args.len(),
            tag: g0..self.tags.len(),
            repeat: None,
            line,
        });
        Ok(())
    }

    /// Appends `other` (Stim's `circuit += other`): its first instruction fuses into the
    /// last one here when Stim would fuse them.
    pub fn extend(&mut self, other: &Circuit) {
        for item in other.items() {
            match item {
                Item::Instruction(i) => self
                    .append_at_line(i.gate, i.targets, i.args, i.tag, i.line)
                    .expect("instructions of a circuit are valid"),
                Item::Repeat {
                    count,
                    body,
                    tag,
                    line,
                } => self
                    .append_repeat_at_line(count, body.clone(), tag, line)
                    .expect("REPEAT counts of a circuit are valid"),
            }
        }
    }

    /// The circuit repeated `n` times (Stim's `circuit * n`): empty for 0, a copy for 1,
    /// otherwise a REPEAT block. A circuit that is a single REPEAT block gets its count
    /// multiplied instead of being nested.
    pub fn repeated(&self, n: u64) -> Result<Circuit, String> {
        let mut out = Circuit::new();
        match n {
            0 => {}
            1 => out = self.clone(),
            _ => match (self.len(), self.items().next()) {
                (1, Some(Item::Repeat { count, body, .. })) => {
                    let total = count
                        .checked_mul(n)
                        .ok_or("Fused repetition count is too large.")?;
                    out.append_repeat(total, body.clone(), "")?;
                }
                _ => out.append_repeat(n, self.clone(), "")?,
            },
        }
        Ok(out)
    }

    /// Appends a REPEAT block. Stim rejects a count of zero.
    pub fn append_repeat(&mut self, count: u64, body: Circuit, tag: &str) -> Result<(), String> {
        self.append_repeat_at_line(count, body, tag, 0)
    }

    pub(crate) fn append_repeat_at_line(
        &mut self,
        count: u64,
        body: Circuit,
        tag: &str,
        line: usize,
    ) -> Result<(), String> {
        if count == 0 {
            return Err("Repeating 0 times is not supported.".to_string());
        }
        if count >= 1 << 63 {
            return Err("Number too large.".to_string());
        }
        if body.depth >= MAX_BLOCK_DEPTH {
            return Err(too_deep());
        }
        self.depth = self.depth.max(body.depth + 1);
        let g0 = self.tags.len();
        self.tags.push_str(tag);
        self.blocks.push(body);
        let empty = self.targets.len()..self.targets.len();
        self.ops.push(Op {
            gate: Gate::Repeat,
            targets: empty,
            args: self.args.len()..self.args.len(),
            tag: g0..self.tags.len(),
            repeat: Some((count, self.blocks.len() - 1)),
            line,
        });
        Ok(())
    }

    /// Steps of running the circuit once, REPEAT blocks counted in full (saturating): one
    /// per instruction, per target and per iteration of a block.
    pub fn work(&self) -> u128 {
        self.items()
            .map(|item| match item {
                Item::Instruction(inst) => 1 + inst.targets.len() as u128,
                Item::Repeat { count, body, .. } => (count as u128)
                    .saturating_mul(body.work().saturating_add(1))
                    .saturating_add(1),
            })
            .fold(0, u128::saturating_add)
    }

    /// Counts qubits, measurements, detectors etc. without unrolling REPEAT blocks.
    ///
    /// One deliberate difference from Stim: MPAD targets are result values
    /// (0 or 1), not qubits, so they don't count towards `num_qubits`
    /// (Stim counts `MPAD 1` as using qubit 1).
    pub fn stats(&self) -> Stats {
        let mut s = Stats::default();
        for item in self.items() {
            match item {
                Item::Instruction(inst) => {
                    let g = inst.gate;
                    for t in inst.targets {
                        if t.is_record() {
                            s.max_lookback = s.max_lookback.max(t.value() as u64);
                        } else if t.is_sweep() {
                            s.num_sweep_bits = s.num_sweep_bits.max(t.value() as u64 + 1);
                        } else if !t.is_combiner() && g != Gate::Mpad {
                            s.num_qubits = s.num_qubits.max(t.value() as u64 + 1);
                        }
                    }
                    s.num_measurements = s.num_measurements.saturating_add(count_results(&inst));
                    match g {
                        Gate::Detector => s.num_detectors = s.num_detectors.saturating_add(1),
                        Gate::Tick => s.num_ticks = s.num_ticks.saturating_add(1),
                        Gate::ObservableInclude => {
                            s.num_observables = s.num_observables.max(inst.args[0] as u64 + 1)
                        }
                        _ => {}
                    }
                }
                Item::Repeat { count, body, .. } => {
                    let b = body.stats();
                    s.num_qubits = s.num_qubits.max(b.num_qubits);
                    s.num_observables = s.num_observables.max(b.num_observables);
                    s.num_sweep_bits = s.num_sweep_bits.max(b.num_sweep_bits);
                    s.max_lookback = s.max_lookback.max(b.max_lookback);
                    s.num_measurements = s
                        .num_measurements
                        .saturating_add(b.num_measurements.saturating_mul(count));
                    s.num_detectors = s
                        .num_detectors
                        .saturating_add(b.num_detectors.saturating_mul(count));
                    s.num_ticks = s
                        .num_ticks
                        .saturating_add(b.num_ticks.saturating_mul(count));
                }
            }
        }
        s
    }

    /// Stricter checks than Stim's parser, for problems Stim only reports when
    /// simulating (or never):
    /// - `rec[-0]` (lookback must be at least 1),
    /// - `rec[-k]` reaching before the first measurement,
    /// - a measurement record or sweep bit used as the target of a controlled gate,
    /// - an anti-Hermitian Pauli product in MPP/SPP, like `X0*Z0` (Stim fails while simulating).
    pub fn check(&self) -> Vec<Issue> {
        let mut issues = Vec::new();
        self.check_into(0, &mut issues);
        issues
    }

    /// Returns the number of measurements after this circuit runs once.
    fn check_into(&self, mut measurements: u64, issues: &mut Vec<Issue>) -> u64 {
        for item in self.items() {
            match item {
                Item::Instruction(inst) => {
                    let mut report = |message: String| {
                        issues.push(Issue {
                            line: inst.line,
                            message,
                        })
                    };
                    for t in inst.targets.iter().filter(|t| t.is_record()) {
                        if t.value() == 0 {
                            report(format!(
                                "{} uses rec[-0]; lookbacks start at rec[-1].",
                                inst.gate.name()
                            ));
                        } else if t.value() as u64 > measurements {
                            report(format!(
                                "{} uses {t}, but only {measurements} measurements happened before it.",
                                inst.gate.name()
                            ));
                        }
                    }
                    if let Some(position) = bit_forbidden_position(inst.gate) {
                        for pair in inst.targets.chunks(2) {
                            if let Some(t) = pair.get(position).filter(|t| t.is_bit()) {
                                report(format!(
                                    "{} uses the classical bit {t} as the target it acts on; bits can only be controls.",
                                    inst.gate.name()
                                ));
                            }
                        }
                    }
                    if matches!(inst.gate, Gate::Mpp | Gate::Spp | Gate::SppDag) {
                        for product in pauli_products(inst.targets) {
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
                            if crate::tableau::combine_terms(&terms, false).is_none() {
                                let text: Vec<String> =
                                    product.iter().map(|t| t.to_string()).collect();
                                report(format!(
                                    "{} acts on the anti-Hermitian product {} (e.g. X0*Z0 instead of Y0).",
                                    inst.gate.name(),
                                    text.join("*")
                                ));
                            }
                        }
                    }
                    measurements = measurements.saturating_add(count_results(&inst));
                }
                Item::Repeat { count, body, .. } => {
                    // Lookbacks only get easier in later iterations, so checking the first is enough.
                    let after_one = body.check_into(measurements, issues);
                    let per_iteration = after_one - measurements;
                    measurements = measurements.saturating_add(per_iteration.saturating_mul(count));
                }
            }
        }
        measurements
    }
}

/// The error for blocks nested deeper than [`MAX_BLOCK_DEPTH`].
pub(crate) fn too_deep() -> String {
    format!("REPEAT blocks are nested more than {MAX_BLOCK_DEPTH} deep.")
}

/// Splits targets joined by combiners (`X0*Y1 Z2` -> `[X0, Y1], [Z2]`).
fn pauli_products(targets: &[Target]) -> Vec<Vec<Target>> {
    let mut out: Vec<Vec<Target>> = Vec::new();
    let mut joined = false;
    for &t in targets {
        if t.is_combiner() {
            joined = true;
        } else if joined {
            out.last_mut()
                .expect("validated: combiners sit between targets")
                .push(t);
            joined = false;
        } else {
            out.push(vec![t]);
        }
    }
    out
}

/// For gates that accept bits, which position in each pair must not be a bit.
fn bit_forbidden_position(gate: Gate) -> Option<usize> {
    match gate {
        Gate::Cx | Gate::Cy => Some(1),
        Gate::Xcz | Gate::Ycz => Some(0),
        _ => None, // CZ is symmetric: either side may be a bit.
    }
}

/// Number of measurement results an instruction produces (Stim's `count_measurement_results`).
pub fn count_results(inst: &Instruction<'_>) -> u64 {
    let g = inst.gate;
    if !g.has(PRODUCES_RESULTS) {
        return 0;
    }
    let n = inst.targets.len() as u64;
    if g.has(TARGETS_PAIRS) {
        n / 2
    } else if g.has(TARGETS_COMBINERS) {
        n - 2 * inst.targets.iter().filter(|t| t.is_combiner()).count() as u64
    } else {
        n
    }
}

/// Validates one instruction with the same rules as Stim's `CircuitInstruction::validate`.
pub fn validate(gate: Gate, targets: &[Target], args: &[f64]) -> Result<(), String> {
    let name = gate.name();
    let info = gate.info();

    if gate.has(TARGETS_PAIRS) {
        if targets.len() % 2 == 1 {
            return Err(format!(
                "Two qubit gate {name} requires an even number of targets."
            ));
        }
        for pair in targets.chunks(2) {
            if pair[0] == pair[1] {
                return Err(format!(
                    "The two qubit gate {name} was applied to a target pair with the same target ({}) twice.",
                    pair[0]
                ));
            }
        }
    }

    match info.args {
        ArgCount::ZeroOrOne if args.len() > 1 => {
            return Err(format!(
                "Gate {name} takes 0 or 1 parens arguments but was given {}.",
                args.len()
            ));
        }
        ArgCount::Exactly(n) if args.len() != n as usize => {
            return Err(format!(
                "Gate {name} takes {n} parens arguments but was given {}.",
                args.len()
            ));
        }
        _ => {}
    }

    if gate.has(TAKES_NO_TARGETS) && !targets.is_empty() {
        return Err(format!("Gate {name} takes no targets."));
    }

    if gate.has(ARGS_ARE_DISJOINT_PROBABILITIES) {
        if args.iter().any(|p| !(0.0..=1.0).contains(p)) {
            return Err(format!("Gate {name} only takes probability arguments."));
        }
        if args.iter().sum::<f64>() > 1.0000001 {
            return Err(format!(
                "The disjoint probability arguments given to gate {name} sum to more than 1."
            ));
        }
    } else if gate.has(ARGS_ARE_UNSIGNED_INTEGERS)
        && args.iter().any(|&p| p < 0.0 || p != p.round())
    {
        return Err(format!(
            "Gate {name} only takes non-negative integer arguments."
        ));
    } else if gate == Gate::ObservableInclude && args[0] >= (1u64 << 63) as f64 {
        // Observable ids share 64 bits with the flag that marks them in error models.
        return Err(format!(
            "Gate {name} takes an observable index below 2^63, not {}.",
            args[0]
        ));
    }

    let mut valid_mask = TARGET_VALUE_MASK;
    if gate.has(TARGETS_COMBINERS) {
        // Each combiner must sit between two non-combiner targets.
        let mut allowed = false;
        let mut last_was_combiner = false;
        let mut failed = false;
        for t in targets {
            if t.is_combiner() {
                failed |= !allowed;
                allowed = false;
                last_was_combiner = true;
            } else {
                allowed = true;
                last_was_combiner = false;
            }
        }
        if failed || last_was_combiner {
            return Err(format!(
                "Gate {name} given combiners ('*') that aren't between other targets."
            ));
        }
        valid_mask |= TARGET_COMBINER;
    }
    if gate.has(PRODUCES_RESULTS) {
        valid_mask |= TARGET_INVERTED_BIT;
    }
    if gate.has(CAN_TARGET_BITS) {
        valid_mask |= TARGET_RECORD_BIT | TARGET_SWEEP_BIT;
    }

    if gate.has(ONLY_TARGETS_MEASUREMENT_RECORD) {
        let pauli_ok = gate.has(TARGETS_PAULI_STRING);
        if targets
            .iter()
            .any(|t| !(t.is_record() || pauli_ok && t.is_pauli()))
        {
            return Err(if pauli_ok {
                format!("Gate {name} only takes measurement record targets and Pauli targets.")
            } else {
                format!("Gate {name} only takes measurement record targets (rec[-k]).")
            });
        }
    } else if gate.has(TARGETS_PAULI_STRING) {
        let mut allowed = TARGET_PAULI_X_BIT | TARGET_PAULI_Z_BIT | TARGET_COMBINER;
        if gate.has(CAN_TARGET_BITS) {
            allowed |= TARGET_RECORD_BIT | TARGET_SWEEP_BIT;
        }
        if targets.iter().any(|t| t.0 & allowed == 0) {
            return Err(format!(
                "Gate {name} only takes Pauli targets ('X2', 'Y3', 'Z5', etc)."
            ));
        }
    } else if let Some(t) = targets.iter().find(|t| t.0 & !valid_mask != 0) {
        return Err(format!(
            "Target {t} has invalid modifiers for gate type '{name}'."
        ));
    }

    if gate == Gate::Mpad
        && let Some(t) = targets.iter().find(|t| t.0 > 1)
    {
        return Err(format!("Target {t} is not valid for gate type 'MPAD'."));
    }
    Ok(())
}

impl PartialEq for Circuit {
    /// Two circuits are equal when they have the same items with the same
    /// gates, targets, arguments, tags and REPEAT structure.
    fn eq(&self, other: &Circuit) -> bool {
        self.len() == other.len()
            && self.items().zip(other.items()).all(|pair| match pair {
                (Item::Instruction(a), Item::Instruction(b)) => {
                    a.gate == b.gate && a.targets == b.targets && a.args == b.args && a.tag == b.tag
                }
                (
                    Item::Repeat {
                        count: c1,
                        body: b1,
                        tag: t1,
                        ..
                    },
                    Item::Repeat {
                        count: c2,
                        body: b2,
                        tag: t2,
                        ..
                    },
                ) => c1 == c2 && t1 == t2 && b1 == b2,
                _ => false,
            })
    }
}

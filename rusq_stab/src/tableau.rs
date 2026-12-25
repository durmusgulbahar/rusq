//! Stabilizer tableau simulator and reference samples.
//!
//! The state is `T|0...0>` for a Clifford `T`. Like Stim, we store the *inverse*
//! tableau: for each qubit `q`, the Pauli strings `T^-1 X_q T` and `T^-1 Z_q T`
//! (rows `q` and `n + q`). Then:
//! - a gate `U` costs O(n/64): new rows are products of old rows given by `U^-1 G U`,
//! - `Z_q` is deterministic iff row `n + q` has no X part, and its value is that
//!   row's sign: O(n/64),
//! - a random `Z_q` measurement collapses with operations "at the beginning of
//!   time" (column operations on all rows), exactly as Stim's `collapse_qubit_z`.
//!
//! Random measurement results come from an optional RNG; without one they are 0
//! (the +1 eigenstate). That rule, which Stim's reference sample uses too, makes
//! the reference sample a deterministic function of the circuit. Noise channels
//! are ignored (a tableau run is noiseless); noise is the frame simulator's job.
//!
//! Collapse order matters when random results are correlated, so it follows Stim:
//! Z-basis targets in target order; X/Y-basis targets in increasing qubit order;
//! MPP products in order; MXX/MYY pairs in each disjoint segment by first qubit.

use crate::circuit::{Circuit, Instruction, Item, TARGET_PAULI_X_BIT, TARGET_PAULI_Z_BIT, Target};
use crate::frame::FrameSim;
use crate::gates::{Gate, TARGETS_PAIRS, tableau};
use crate::limits::{MAX_WORK, check_memory, check_work};
use crate::rng::Rng;
use std::sync::OnceLock;

/// One Pauli factor: (qubit, has X, has Z); X and Z together mean Y.
pub type Term = (usize, bool, bool);

/// A Pauli string in "X^x Z^z" form with a phase `i^phase`.
#[derive(Clone)]
struct Acc {
    xs: Vec<u64>,
    zs: Vec<u64>,
    phase: u32,
}

impl Acc {
    fn identity(words: usize, phase: u32) -> Acc {
        Acc {
            xs: vec![0; words],
            zs: vec![0; words],
            phase,
        }
    }

    /// Hermitian Pauli as (sign, X bits, Z bits) in the usual Y = iXZ convention.
    /// None if the phase is imaginary.
    fn sign(&self) -> Option<bool> {
        let ys: u32 = self
            .xs
            .iter()
            .zip(&self.zs)
            .map(|(x, z)| (x & z).count_ones())
            .sum();
        let e = (self.phase + 4 - ys % 4) % 4;
        match e {
            0 => Some(false),
            2 => Some(true),
            _ => None,
        }
    }
}

pub struct TableauSim {
    pub num_qubits: usize,
    words: usize,
    /// Rows `0..n` are `T^-1 X_q T`; rows `n..2n` are `T^-1 Z_q T`.
    xs: Vec<u64>,
    zs: Vec<u64>,
    signs: Vec<bool>,
    /// Measurement results so far.
    pub record: Vec<bool>,
    rng: Option<Rng>,
}

/// Per gate: for each generator `G` of its qubits (order X0, Z0, X1, Z1), the
/// local Pauli `U^-1 G U` as (Y-form bits x0 z0 x1 z1, sign).
fn inverse_images(gate: Gate) -> &'static [(u8, bool)] {
    static TABLES: OnceLock<Vec<Vec<(u8, bool)>>> = OnceLock::new();
    let tables = TABLES.get_or_init(|| {
        crate::gates::ALL_GATES
            .iter()
            .map(|&g| {
                let Some(images) = tableau(g) else {
                    return Vec::new();
                };
                let k = images.len() / 2;
                let forward = |p: u8| -> (u8, bool) { conjugate_local(images, p) };
                (0..2 * k)
                    .map(|g| {
                        let target = 1u8 << g;
                        (1..(1u8 << (2 * k)))
                            .find_map(|p| {
                                let (bits, sign) = forward(p);
                                (bits == target).then_some((p, sign))
                            })
                            .expect("a Clifford is invertible")
                    })
                    .collect()
            })
            .collect()
    });
    &tables[gate as usize]
}

/// Local Pauli bits (x0 z0 x1 z1, Y-form) of a signed image string like "-XY".
fn image_bits(image: &str) -> (u8, bool) {
    let mut bits = 0u8;
    for (q, c) in image.bytes().skip(1).enumerate() {
        if matches!(c, b'X' | b'Y') {
            bits |= 1 << (2 * q);
        }
        if matches!(c, b'Z' | b'Y') {
            bits |= 1 << (2 * q + 1);
        }
    }
    (bits, image.starts_with('-'))
}

/// Multiplies local Paulis given as XZ-form (bits, phase); returns the product.
fn mul_local(a: (u8, u32), b: (u8, u32)) -> (u8, u32) {
    // Z bits of a (odd positions) against X bits of b (even positions).
    let az = (a.0 >> 1) & 0b0101;
    let bx = b.0 & 0b0101;
    (a.0 ^ b.0, (a.1 + b.1 + 2 * (az & bx).count_ones()) % 4)
}

fn y_count(bits: u8) -> u32 {
    (bits & (bits >> 1) & 0b0101).count_ones()
}

/// `U P U^-1` for the local Y-form Pauli `p`, as (Y-form bits, sign).
pub(crate) fn conjugate_local(images: &[&str], p: u8) -> (u8, bool) {
    let mut acc = (0u8, y_count(p)); // P = i^{#Y} X^x Z^z
    for (g, image) in images.iter().enumerate() {
        if p >> g & 1 == 1 {
            let (bits, neg) = image_bits(image);
            acc = mul_local(acc, (bits, (2 * neg as u32 + y_count(bits)) % 4));
        }
    }
    let e = (acc.1 + 4 - y_count(acc.0) % 4) % 4;
    debug_assert!(
        e.is_multiple_of(2),
        "conjugating a Hermitian Pauli gives a Hermitian Pauli"
    );
    (acc.0, e == 2)
}

impl TableauSim {
    /// `|0...0>` on `num_qubits` qubits. Random results come from `rng`, or are 0 without one.
    /// Takes about `num_qubits^2 / 2` bytes, unchecked (see [`TableauSim::memory`]).
    pub fn new(num_qubits: usize, rng: Option<Rng>) -> TableauSim {
        let words = num_qubits.div_ceil(64).max(1);
        let n = num_qubits;
        let mut sim = TableauSim {
            num_qubits: n,
            words,
            xs: vec![0; 2 * n * words],
            zs: vec![0; 2 * n * words],
            signs: vec![false; 2 * n],
            record: Vec::new(),
            rng,
        };
        for q in 0..n {
            sim.xs[q * words + q / 64] |= 1 << (q % 64);
            sim.zs[(n + q) * words + q / 64] |= 1 << (q % 64);
        }
        sim
    }

    /// Bytes a simulator of `num_qubits` qubits takes: 2n rows of n bits, for X and for Z.
    pub fn memory(num_qubits: u64) -> u128 {
        let n = num_qubits as u128;
        2 * n * (2 * n.div_ceil(64) * 8 + 1)
    }

    fn bit(v: &[u64], row: usize, words: usize, col: usize) -> bool {
        (v[row * words + col / 64] >> (col % 64)) & 1 == 1
    }

    /// `acc *= row`.
    fn mul_row(&self, acc: &mut Acc, row: usize) {
        let base = row * self.words;
        let mut cross = 0u32;
        let mut ys = 0u32;
        for w in 0..self.words {
            let (x, z) = (self.xs[base + w], self.zs[base + w]);
            cross += (acc.zs[w] & x).count_ones();
            ys += (x & z).count_ones();
            acc.xs[w] ^= x;
            acc.zs[w] ^= z;
        }
        acc.phase = (acc.phase + 2 * self.signs[row] as u32 + ys + 2 * cross) % 4;
    }

    /// `T^-1 P T` for a Pauli product given as (qubit, x, z) terms with an extra sign.
    /// The terms are multiplied in order (so `X0*Z0` is `X0 Z0`).
    fn conjugated(&self, terms: &[Term], negative: bool) -> Acc {
        let mut acc = Acc::identity(self.words, 2 * negative as u32);
        let n = self.num_qubits;
        for &(q, x, z) in terms {
            // Term = X^x Z^z times i if it is a Y.
            acc.phase = (acc.phase + (x && z) as u32) % 4;
            if x {
                self.mul_row(&mut acc, q);
            }
            if z {
                self.mul_row(&mut acc, n + q);
            }
        }
        acc
    }

    // ------------------------------------------------------------ gates on the state

    /// Applies a unitary gate with a tableau to qubits `a` (and `b`).
    pub fn apply_gate(&mut self, gate: Gate, a: usize, b: Option<usize>) {
        let n = self.num_qubits;
        let words = self.words;
        let inv = inverse_images(gate);
        let k = inv.len();
        let mut rows = [a, n + a, 0, 0];
        if let Some(b) = b {
            rows[2] = b;
            rows[3] = n + b;
        }
        // New row j is the product of the old rows selected by inv[j], in order.
        // Rows are combined word by word (each word only depends on the same
        // word of the old rows); phases are summed across words.
        let mut phase = [0u32; 4];
        for (j, &(p, neg)) in inv.iter().enumerate() {
            phase[j] = 2 * neg as u32 + y_count(p);
            for (g, &row) in rows[..k].iter().enumerate() {
                phase[j] += (p >> g & 1) as u32 * 2 * self.signs[row] as u32;
            }
        }
        let mut result_ys = [0u32; 4];
        for w in 0..words {
            let old: [(u64, u64); 4] = std::array::from_fn(|g| {
                if g < k {
                    (self.xs[rows[g] * words + w], self.zs[rows[g] * words + w])
                } else {
                    (0, 0)
                }
            });
            let mut out = [(0u64, 0u64); 4];
            for (j, &(p, _)) in inv.iter().enumerate() {
                let (mut x, mut z) = (0u64, 0u64);
                for (g, &(gx, gz)) in old[..k].iter().enumerate() {
                    if p >> g & 1 == 1 {
                        phase[j] += (gx & gz).count_ones() + 2 * (z & gx).count_ones();
                        x ^= gx;
                        z ^= gz;
                    }
                }
                result_ys[j] += (x & z).count_ones();
                out[j] = (x, z);
            }
            for j in 0..k {
                self.xs[rows[j] * words + w] = out[j].0;
                self.zs[rows[j] * words + w] = out[j].1;
            }
        }
        for j in 0..k {
            let e = (phase[j] + 4 - result_ys[j] % 4) % 4;
            debug_assert!(e.is_multiple_of(2), "rows stay Hermitian");
            self.signs[rows[j]] = e == 2;
        }
    }

    /// Applies Pauli `X^x Z^z` (up to phase) to qubit `q` of the state.
    fn apply_pauli(&mut self, q: usize, x: bool, z: bool) {
        let n = self.num_qubits;
        // X_q anticommutes with Z_q: the sign of T^-1 Z_q T flips, and so on.
        self.signs[n + q] ^= x;
        self.signs[q] ^= z;
    }

    // ------------------------------------------------------------ column operations

    /// Conjugates every row by a self-inverse gate (CX, H, H_YZ or X) acting on
    /// columns `a` (and `b`): an operation "at the beginning of time", acting on
    /// the initial `|0...0>`. Bit formulas per row, with signs as in Aaronson-Gottesman.
    fn column_gate(&mut self, gate: Gate, a: usize, b: Option<usize>) {
        let words = self.words;
        let (wa, ma) = (a / 64, a % 64);
        let (wb, mb) = b.map_or((0, 0), |b| (b / 64, b % 64));
        for row in 0..2 * self.num_qubits {
            let base = row * words;
            let xa = (self.xs[base + wa] >> ma) & 1;
            let za = (self.zs[base + wa] >> ma) & 1;
            match gate {
                // X anticommutes with Z and Y.
                Gate::X => self.signs[row] ^= za == 1,
                // X <-> Z, Y -> -Y.
                Gate::H => {
                    self.signs[row] ^= xa & za == 1;
                    self.xs[base + wa] ^= (xa ^ za) << ma;
                    self.zs[base + wa] ^= (xa ^ za) << ma;
                }
                // X -> -X, Z -> Y, Y -> Z.
                Gate::HYz => {
                    self.signs[row] ^= xa & (za ^ 1) == 1;
                    self.xs[base + wa] ^= za << ma;
                }
                // Control a, target b: X_a -> X_a X_b, Z_b -> Z_a Z_b.
                Gate::Cx => {
                    let xb = (self.xs[base + wb] >> mb) & 1;
                    let zb = (self.zs[base + wb] >> mb) & 1;
                    self.signs[row] ^= xa & zb & (xb ^ za ^ 1) == 1;
                    self.xs[base + wb] ^= xa << mb;
                    self.zs[base + wa] ^= zb << ma;
                }
                _ => unreachable!("column_gate supports CX, H, H_YZ and X"),
            }
        }
    }

    /// Makes `Z_q` deterministic (Stim's `collapse_qubit_z`), choosing a random
    /// result when it isn't. Afterwards row `n + q` has no X part.
    fn collapse_z(&mut self, q: usize) {
        let n = self.num_qubits;
        let words = self.words;
        let row = n + q;
        let Some(pivot) = (0..n).find(|&c| Self::bit(&self.xs, row, words, c)) else {
            return;
        };
        for k in pivot + 1..n {
            if Self::bit(&self.xs, row, words, k) {
                self.column_gate(Gate::Cx, pivot, Some(k));
            }
        }
        let g = if Self::bit(&self.zs, row, words, pivot) {
            Gate::HYz
        } else {
            Gate::H
        };
        self.column_gate(g, pivot, None);
        let result = match &mut self.rng {
            Some(rng) => rng.next_u64() & 1 == 1,
            None => false,
        };
        if self.signs[row] != result {
            self.column_gate(Gate::X, pivot, None);
        }
    }

    /// Value of `Z_q`, `X_q` or `Y_q` (`basis` 'Z', 'X', 'Y') after collapsing it.
    fn measure(&mut self, q: usize, basis: u8) -> bool {
        match basis {
            b'Z' => {
                self.collapse_z(q);
                self.signs[self.num_qubits + q]
            }
            b'X' => {
                self.apply_gate(Gate::H, q, None);
                self.collapse_z(q);
                self.apply_gate(Gate::H, q, None);
                self.signs[q]
            }
            _ => {
                self.apply_gate(Gate::HYz, q, None);
                self.collapse_z(q);
                self.apply_gate(Gate::HYz, q, None);
                self.y_sign(q)
            }
        }
    }

    fn y_sign(&self, q: usize) -> bool {
        let acc = self.conjugated(&[(q, true, true)], false);
        acc.sign().unwrap()
    }

    /// Resets qubit `q`, already collapsed by `gate`, to the +1 eigenstate.
    /// Mirrors Stim's sign updates for each reset kind.
    fn reset_collapsed(&mut self, q: usize, gate: Gate) {
        let n = self.num_qubits;
        match gate {
            Gate::Mry => {
                let s = self.y_sign(q);
                self.signs[n + q] ^= s;
            }
            Gate::Ry => {
                self.signs[q] = false;
                self.signs[n + q] = false;
                let s = self.y_sign(q);
                self.signs[n + q] ^= s;
            }
            _ => {
                self.signs[q] = false;
                self.signs[n + q] = false;
            }
        }
    }

    /// Measures a Hermitian Pauli product (terms with distinct qubits not required).
    /// Returns its value (`negative` flips it). Identity products give `negative`.
    fn measure_product(&mut self, terms: &[Term], negative: bool) -> bool {
        // Combine terms into one Pauli string per qubit, tracking the sign.
        let (support, sign) = combine_terms(terms, negative)
            .expect("anti-Hermitian products are rejected by check()");
        if support.is_empty() {
            return sign;
        }
        // Basis change mapping the product to +Z on its first qubit (as Stim does).
        let focus = support[0].0;
        let basis = |sim: &mut TableauSim| {
            for &(q, x, z) in &support {
                if x {
                    sim.apply_gate(if z { Gate::HYz } else { Gate::H }, q, None);
                }
            }
            for &(q, _, _) in &support[1..] {
                sim.apply_gate(Gate::Cx, q, Some(focus));
            }
        };
        basis(self);
        self.collapse_z(focus);
        let value = self.signs[self.num_qubits + focus];
        // Undo (each piece is self-inverse; reverse order).
        for &(q, _, _) in support[1..].iter().rev() {
            self.apply_gate(Gate::Cx, q, Some(focus));
        }
        for &(q, x, z) in &support {
            if x {
                self.apply_gate(if z { Gate::HYz } else { Gate::H }, q, None);
            }
        }
        value ^ sign
    }

    // ------------------------------------------------------------ running circuits

    /// Runs a circuit. Noise is ignored and random results follow the RNG rule.
    pub fn run(&mut self, circuit: &Circuit) -> Result<(), String> {
        if let Some(issue) = circuit.check().into_iter().next() {
            return Err(format!("line {}: {}", issue.line, issue.message));
        }
        if circuit.stats().num_qubits as usize > self.num_qubits {
            return Err("simulator has too few qubits for this circuit".to_string());
        }
        check_work(circuit.work(), MAX_WORK)?;
        let results = circuit.stats().num_measurements;
        check_memory(results as u128, "the measurement record")?;
        self.record.reserve_exact(results as usize);
        self.run_items(circuit);
        Ok(())
    }

    fn run_items(&mut self, circuit: &Circuit) {
        for item in circuit.items() {
            match item {
                Item::Instruction(inst) => self.apply(&inst),
                Item::Repeat { count, body, .. } => {
                    for _ in 0..count {
                        self.run_items(body);
                    }
                }
            }
        }
    }

    fn lookback(&self, t: Target) -> bool {
        self.record[self.record.len() - t.value() as usize]
    }

    fn apply(&mut self, inst: &Instruction<'_>) {
        use Gate::*;
        let t = inst.targets;
        match inst.gate {
            M | Mr | R => {
                for &target in t {
                    let q = target.value() as usize;
                    let v = self.measure(q, b'Z');
                    if inst.gate != R {
                        self.record.push(v ^ target.is_inverted());
                    }
                    if inst.gate != M {
                        self.reset_collapsed(q, inst.gate);
                    }
                }
            }
            Mx | My | Mrx | Mry | Rx | Ry => {
                let basis = if matches!(inst.gate, Mx | Mrx | Rx) {
                    b'X'
                } else {
                    b'Y'
                };
                // Collapse in increasing qubit order first (Stim's order), then read.
                let mut qs: Vec<usize> = t.iter().map(|t| t.value() as usize).collect();
                qs.sort_unstable();
                qs.dedup();
                for &q in &qs {
                    self.measure(q, basis);
                }
                for &target in t {
                    let q = target.value() as usize;
                    let v = self.measure(q, basis); // Deterministic now (or re-collapsed after a reset).
                    if !matches!(inst.gate, Rx | Ry) {
                        self.record.push(v ^ target.is_inverted());
                    }
                    if !matches!(inst.gate, Mx | My) {
                        self.reset_collapsed(q, inst.gate);
                    }
                }
            }
            Mpp => {
                for product in products(t) {
                    let terms: Vec<_> = product.iter().map(|t| term(*t)).collect();
                    let negative = product.iter().fold(false, |acc, t| acc ^ t.is_inverted());
                    let v = self.measure_product(&terms, negative);
                    self.record.push(v);
                }
            }
            Mxx | Myy | Mzz => {
                let (x, z) = match inst.gate {
                    Mxx => (true, false),
                    Myy => (true, true),
                    _ => (false, true),
                };
                for segment in disjoint_pair_segments(t) {
                    let mut order: Vec<usize> = (0..segment.len() / 2).collect();
                    if inst.gate != Mzz {
                        order.sort_by_key(|&k| segment[2 * k].value());
                    }
                    let mut values = vec![false; order.len()];
                    for k in order {
                        let (a, b) = (segment[2 * k], segment[2 * k + 1]);
                        let terms = [(a.value() as usize, x, z), (b.value() as usize, x, z)];
                        values[k] = self.measure_product(&terms, a.is_inverted() ^ b.is_inverted());
                    }
                    self.record.extend(values);
                }
            }
            Spp | SppDag => {
                for product in products(t) {
                    let terms: Vec<_> = product.iter().map(|t| term(*t)).collect();
                    let negative = product.iter().fold(false, |acc, t| acc ^ t.is_inverted());
                    let (support, sign) = combine_terms(&terms, negative).expect("checked");
                    let Some(&(focus, _, _)) = support.first() else {
                        continue;
                    };
                    for &(q, x, z) in &support {
                        if x {
                            self.apply_gate(if z { HYz } else { H }, q, None);
                        }
                    }
                    for &(q, _, _) in &support[1..] {
                        self.apply_gate(Cx, q, Some(focus));
                    }
                    let s = if sign ^ (inst.gate == SppDag) {
                        SDag
                    } else {
                        S
                    };
                    self.apply_gate(s, focus, None);
                    for &(q, _, _) in support[1..].iter().rev() {
                        self.apply_gate(Cx, q, Some(focus));
                    }
                    for &(q, x, z) in &support {
                        if x {
                            self.apply_gate(if z { HYz } else { H }, q, None);
                        }
                    }
                }
            }
            Mpad => {
                for target in t {
                    self.record.push(target.value() == 1);
                }
            }
            HeraldedErase | HeraldedPauliChannel1 => {
                self.record.extend(std::iter::repeat_n(false, t.len()));
            }
            Cx | Cy | Cz | Xcz | Ycz if t.iter().any(|t| t.is_bit()) => {
                for pair in t.chunks(2) {
                    self.controlled_pair(inst.gate, pair[0], pair[1]);
                }
            }
            Detector | ObservableInclude | Tick | QubitCoords | ShiftCoords => {}
            Repeat => unreachable!(),
            g if g.has(crate::gates::IS_NOISY) => {} // Noiseless run.
            g => {
                if g.has(TARGETS_PAIRS) {
                    for pair in t.chunks(2) {
                        self.apply_gate(
                            g,
                            pair[0].value() as usize,
                            Some(pair[1].value() as usize),
                        );
                    }
                } else {
                    for target in t {
                        self.apply_gate(g, target.value() as usize, None);
                    }
                }
            }
        }
    }

    fn controlled_pair(&mut self, gate: Gate, a: Target, b: Target) {
        if !a.is_bit() && !b.is_bit() {
            self.apply_gate(gate, a.value() as usize, Some(b.value() as usize));
            return;
        }
        let (control, target, x, z) = match gate {
            Gate::Cx => (a, b, true, false),
            Gate::Cy => (a, b, true, true),
            Gate::Xcz => (b, a, true, false),
            Gate::Ycz => (b, a, true, true),
            _ if a.is_bit() => (a, b, false, true),
            _ => (b, a, false, true),
        };
        if target.is_bit() || control.is_sweep() || !self.lookback(control) {
            return;
        }
        self.apply_pauli(target.value() as usize, x, z);
    }

    // ------------------------------------------------------------ inspection

    /// Expectation of a Pauli product on the current state: +1, -1 or 0.
    /// `terms` are (qubit, x, z).
    pub fn expectation(&self, terms: &[Term]) -> i8 {
        let Some((support, sign)) = combine_terms(terms, false) else {
            return 0;
        };
        let acc = self.conjugated(&support, sign);
        if acc.xs.iter().any(|&w| w != 0) {
            return 0;
        }
        if acc.sign().unwrap() { -1 } else { 1 }
    }
}

pub(crate) fn term(t: Target) -> (usize, bool, bool) {
    (
        t.value() as usize,
        t.0 & TARGET_PAULI_X_BIT != 0,
        t.0 & TARGET_PAULI_Z_BIT != 0,
    )
}

/// Splits MPP/SPP targets into products (joined by combiners).
pub(crate) fn products(targets: &[Target]) -> Vec<Vec<Target>> {
    let mut out: Vec<Vec<Target>> = Vec::new();
    let mut joined = false;
    for &t in targets {
        if t.is_combiner() {
            joined = true;
        } else if joined {
            out.last_mut().unwrap().push(t);
            joined = false;
        } else {
            out.push(vec![t]);
        }
    }
    out
}

/// Pairs of an MXX/MYY/MZZ instruction cut into segments with no shared qubits
/// (Stim's `decompose_pair_instruction_into_disjoint_segments`).
pub(crate) fn disjoint_pair_segments(targets: &[Target]) -> Vec<&[Target]> {
    let mut out = Vec::new();
    let mut used = std::collections::HashSet::new();
    let mut start = 0;
    for k in (0..targets.len()).step_by(2) {
        let (a, b) = (targets[k].value(), targets[k + 1].value());
        if used.contains(&a) || used.contains(&b) {
            out.push(&targets[start..k]);
            used.clear();
            start = k;
        }
        used.insert(a);
        used.insert(b);
    }
    if start < targets.len() {
        out.push(&targets[start..]);
    }
    out
}

/// Multiplies Pauli terms (qubit, x, z) in order. Returns the non-identity factors
/// in increasing qubit order and the overall sign, or None if the product is
/// anti-Hermitian (like `X0*Z0`).
pub(crate) fn combine_terms(terms: &[Term], negative: bool) -> Option<(Vec<Term>, bool)> {
    let mut per_qubit: std::collections::BTreeMap<usize, (u8, u32)> =
        std::collections::BTreeMap::new();
    let mut phase = 2 * negative as u32;
    for &(q, x, z) in terms {
        let bits = x as u8 | (z as u8) << 1;
        let term = (bits, (x && z) as u32); // Y = i X Z
        let cur = per_qubit.entry(q).or_insert((0, 0));
        let prod = mul_local(*cur, term);
        *cur = prod;
    }
    let mut support = Vec::new();
    for (&q, &(bits, ph)) in &per_qubit {
        phase += ph;
        // Convert back to Y-form: X^x Z^z = i^-(x&z) * (Y if both).
        let (x, z) = (bits & 1 == 1, bits & 2 == 2);
        phase += 4 - (x && z) as u32;
        if x || z {
            support.push((q, x, z));
        }
    }
    match phase % 4 {
        0 => Some((support, false)),
        2 => Some((support, true)),
        _ => None,
    }
}

/// Reference sample: the measurement results of a noiseless run in which every
/// random result is 0. Equal to Stim's `Circuit.reference_sample()`.
pub fn reference_sample(circuit: &Circuit) -> Result<Vec<bool>, String> {
    let n = circuit.stats().num_qubits;
    check_memory(TableauSim::memory(n), &format!("a tableau of {n} qubits"))?;
    let mut sim = TableauSim::new(n as usize, None);
    sim.run(circuit)?;
    Ok(sim.record)
}

/// Measurement results of many shots, measurement-major: row `m` holds measurement `m`.
pub struct MeasurementSamples {
    pub shots: usize,
    pub num_measurements: usize,
    words: usize,
    bits: Vec<u64>,
}

impl MeasurementSamples {
    pub fn get(&self, shot: usize, m: usize) -> bool {
        (self.bits[m * self.words + shot / 64] >> (shot % 64)) & 1 == 1
    }
    /// Measurement `m` of every shot, one bit per shot (bits past the last shot are 0).
    pub fn row(&self, m: usize) -> &[u64] {
        &self.bits[m * self.words..(m + 1) * self.words]
    }
    pub fn count(&self, m: usize) -> u64 {
        self.bits[m * self.words..(m + 1) * self.words]
            .iter()
            .map(|w| w.count_ones() as u64)
            .sum()
    }
}

/// Samples measurement results: the reference sample XOR the frame simulator's flips
/// (Stim's `compile_sampler`). Batches and seeds work as in `sample_detectors`.
pub fn sample_measurements(
    circuit: &Circuit,
    shots: usize,
    seed: u64,
) -> Result<MeasurementSamples, String> {
    let reference = reference_sample(circuit)?;
    let s = circuit.stats();
    let nm = reference.len();
    let words = shots.div_ceil(64);
    let batch = shots.min(crate::frame::BATCH_SHOTS);
    check_memory(
        (nm as u128 * words as u128 * 8)
            .saturating_add(crate::frame::frame_bytes(&s, batch, nm as u64)),
        "sampling",
    )?;
    let mut bits = vec![0u64; nm * words];
    for (b, start) in (0..shots).step_by(crate::frame::BATCH_SHOTS).enumerate() {
        let n = crate::frame::BATCH_SHOTS.min(shots - start);
        let mut sim = FrameSim::new(
            s.num_qubits as usize,
            n,
            nm,
            s.num_detectors as usize,
            s.num_observables as usize,
            Rng::stream(seed, b as u64),
            true,
        );
        sim.run(circuit)?;
        // BATCH_SHOTS is a multiple of 64, so batches start on word boundaries.
        let (first, batch_words) = (start / 64, n.div_ceil(64));
        let tail = if n.is_multiple_of(64) {
            !0
        } else {
            (1u64 << (n % 64)) - 1
        };
        for (m, &r) in reference.iter().enumerate() {
            let row = sim.measurement_row(m as u64);
            let flip = if r { !0u64 } else { 0 };
            let out = &mut bits[m * words + first..m * words + first + batch_words];
            for (w, (o, &f)) in out.iter_mut().zip(row).enumerate() {
                *o = (f ^ flip) & if w + 1 == batch_words { tail } else { !0 };
            }
        }
    }
    Ok(MeasurementSamples {
        shots,
        num_measurements: nm,
        words,
        bits,
    })
}

//! Pauli strings, and tableaus: Clifford operations as what they do to Pauli strings.
//! Same conventions and text as Stim's `PauliString` and `Tableau`.
//!
//! ```
//! use rusq_stab::{Circuit, PauliString, Tableau};
//!
//! let p: PauliString = "X_".parse().unwrap();
//! let bell = Circuit::from_stim_str("H 0\nCX 0 1").unwrap();
//! assert_eq!(p.after(&bell).unwrap().to_string(), "+Z_");
//! let t = Tableau::from_circuit(&bell).unwrap();
//! assert_eq!(t.z_output(0).to_string(), "+XX"); // a stabilizer of the Bell state
//! assert_eq!(t.then(&t.inverse()).unwrap(), Tableau::identity(2));
//! ```

use crate::circuit::{Circuit, Instruction, Item, Target};
use crate::gates::{
    Gate, HAS_NO_EFFECT_ON_QUBITS, IS_NOISY, IS_RESET, IS_UNITARY, PRODUCES_RESULTS, TARGETS_PAIRS,
    tableau,
};
use crate::limits::{MAX_WORK, check_memory, check_work};
use crate::rng::Rng;
use crate::tableau::{Term, combine_terms, conjugate_local, products, term};
use std::fmt;
use std::ops::{Mul, MulAssign, Neg};
use std::str::FromStr;
use std::sync::OnceLock;

/// A product of Paulis on qubits `0..len`, with a sign: +1, i, -1 or -i.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct PauliString {
    len: usize,
    /// Which qubits have an X part and a Z part; Y has both.
    xs: Vec<u64>,
    zs: Vec<u64>,
    /// The sign is `i^phase`, `phase` in 0..4.
    phase: u8,
}

fn ones(words: impl Iterator<Item = u64>) -> u32 {
    words.map(u64::count_ones).sum()
}

impl PauliString {
    /// `len` identities.
    pub fn identity(len: usize) -> PauliString {
        PauliString {
            len,
            xs: vec![0; len.div_ceil(64)],
            zs: vec![0; len.div_ceil(64)],
            phase: 0,
        }
    }

    /// Each of the 4^len Pauli strings with sign +1 or -1 equally likely.
    pub fn random(len: usize, rng: &mut Rng) -> PauliString {
        let mut p = PauliString::identity(len);
        for q in 0..len {
            let bits = rng.next_u64();
            p.set(q, bits & 1 != 0, bits & 2 != 0);
        }
        p.phase = 2 * (rng.next_u64() & 1) as u8;
        p
    }

    /// Number of qubits, identities included.
    pub fn len(&self) -> usize {
        self.len
    }
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }
    /// The sign as a power of i, 0 to 3.
    pub fn phase(&self) -> u8 {
        self.phase
    }
    pub fn set_phase(&mut self, phase: u8) {
        self.phase = phase % 4;
    }
    /// Whether the factor on qubit `q` has an X part and a Z part (Y has both).
    pub fn get(&self, q: usize) -> (bool, bool) {
        assert!(q < self.len, "qubit {q} is outside the Pauli string");
        let bit = |v: &[u64]| v[q / 64] >> (q % 64) & 1 == 1;
        (bit(&self.xs), bit(&self.zs))
    }
    pub fn set(&mut self, q: usize, x: bool, z: bool) {
        assert!(q < self.len, "qubit {q} is outside the Pauli string");
        for (v, on) in [(&mut self.xs, x), (&mut self.zs, z)] {
            v[q / 64] = v[q / 64] & !(1 << (q % 64)) | (on as u64) << (q % 64);
        }
    }
    /// Number of factors that are not the identity.
    pub fn weight(&self) -> usize {
        ones(self.xs.iter().zip(&self.zs).map(|(x, z)| x | z)) as usize
    }

    /// The same string on `len` qubits or more, with identities added at the end.
    pub fn padded(mut self, len: usize) -> PauliString {
        self.len = self.len.max(len);
        self.xs.resize(self.len.div_ceil(64), 0);
        self.zs.resize(self.len.div_ceil(64), 0);
        self
    }

    /// Whether the two commute. Qubits past the end of one of them count as identities.
    pub fn commutes(&self, other: &PauliString) -> bool {
        let half = |a: &[u64], b: &[u64]| ones(a.iter().zip(b).map(|(x, z)| x & z));
        (half(&self.xs, &other.zs) + half(&self.zs, &other.xs)).is_multiple_of(2)
    }

    fn ys(&self) -> u32 {
        ones(self.xs.iter().zip(&self.zs).map(|(x, z)| x & z))
    }

    /// Replaces the factors on qubits `a` (and `b`) by what `gate` (or its inverse) turns
    /// them into.
    fn conjugate(&mut self, gate: Gate, inverse: bool, a: usize, b: Option<usize>) {
        let (x, z) = self.get(a);
        let mut bits = x as u8 | (z as u8) << 1;
        if let Some(b) = b {
            let (x, z) = self.get(b);
            bits |= (x as u8) << 2 | (z as u8) << 3;
        }
        let (bits, negative) = local_images(gate, inverse)[bits as usize];
        self.set(a, bits & 1 != 0, bits & 2 != 0);
        if let Some(b) = b {
            self.set(b, bits & 4 != 0, bits & 8 != 0);
        }
        self.phase = (self.phase + 2 * negative as u8) % 4;
    }

    /// `U P U^-1` for the unitary `U` of a circuit. Measurements and resets are allowed if
    /// they leave the string a definite meaning (as in Stim: it must commute with what is
    /// measured, and not touch what is reset), and so is noise on other qubits.
    pub fn after(&self, circuit: &Circuit) -> Result<PauliString, String> {
        check_work(circuit.work(), MAX_WORK)?;
        let mut p = self.clone();
        p.pass(circuit, false)?;
        Ok(p)
    }

    /// The Pauli string that [`PauliString::after`] turns into this one. Before a reset, a
    /// factor in the basis of the reset becomes the identity.
    pub fn before(&self, circuit: &Circuit) -> Result<PauliString, String> {
        check_work(circuit.work(), MAX_WORK)?;
        let mut p = self.clone();
        p.pass(circuit, true)?;
        Ok(p)
    }

    fn pass(&mut self, circuit: &Circuit, backwards: bool) -> Result<(), String> {
        for i in 0..circuit.len() {
            let i = if backwards { circuit.len() - 1 - i } else { i };
            match circuit.item(i) {
                Item::Repeat { count, body, .. } => {
                    for _ in 0..count {
                        self.pass(body, backwards)?;
                    }
                }
                Item::Instruction(inst) => {
                    let known = self.pass_unitary(&inst, backwards)?;
                    if !known {
                        self.pass_other(&inst, backwards)?;
                    }
                }
            }
        }
        Ok(())
    }

    /// Passes a unitary operation. False, and nothing done, if `inst` is something else.
    fn pass_unitary(&mut self, inst: &Instruction<'_>, backwards: bool) -> Result<bool, String> {
        let gate = inst.gate;
        if !gate.has(IS_UNITARY) {
            return Ok(false);
        }
        let outside = inst.targets.iter().filter(|t| t.has_qubit());
        if outside.map(|t| t.value() as usize).any(|q| q >= self.len) {
            return Err(self.problem(inst, "it targets qubits outside the string"));
        }
        let order = |k: usize, n: usize| if backwards { n - 1 - k } else { k };
        if matches!(gate, Gate::Spp | Gate::SppDag) {
            let products = products(inst.targets);
            for k in 0..products.len() {
                let p = self.product(&products[order(k, products.len())], inst)?;
                if !self.commutes(&p) {
                    // The square root of P turns Q into iQP.
                    *self *= p;
                    let i = (gate == Gate::Spp) != backwards;
                    self.phase = (self.phase + if i { 1 } else { 3 }) % 4;
                }
            }
        } else if gate.has(TARGETS_PAIRS) {
            let pairs: Vec<&[Target]> = inst.targets.chunks(2).collect();
            for k in 0..pairs.len() {
                let pair = pairs[order(k, pairs.len())];
                let (a, b) = (pair[0], pair[1]);
                if a.is_bit() || b.is_bit() {
                    self.pass_feedback(inst, a, b)?;
                } else {
                    let (a, b) = (a.value() as usize, b.value() as usize);
                    self.conjugate(gate, backwards, a, Some(b));
                }
            }
        } else {
            for t in inst.targets {
                self.conjugate(gate, backwards, t.value() as usize, None);
            }
        }
        Ok(true)
    }

    /// A Pauli that is applied or not, depending on a measurement result.
    fn pass_feedback(&self, inst: &Instruction<'_>, a: Target, b: Target) -> Result<(), String> {
        let target = if a.is_bit() { b } else { a };
        if target.is_bit() {
            return Ok(());
        }
        let (x, z) = self.get(target.value() as usize);
        let anticommutes = match inst.gate {
            Gate::Cx | Gate::Xcz => z,
            Gate::Cy | Gate::Ycz => x != z,
            _ => x,
        };
        if anticommutes {
            return Err(self.problem(inst, "its sign depends on a measurement result"));
        }
        Ok(())
    }

    /// Passes measurements, resets, noise and annotations.
    fn pass_other(&mut self, inst: &Instruction<'_>, backwards: bool) -> Result<(), String> {
        let gate = inst.gate;
        let resets = gate.has(IS_RESET);
        // The targets of MPAD are bits, not qubits.
        if gate.has(HAS_NO_EFFECT_ON_QUBITS) || gate == Gate::Mpad {
            return Ok(());
        }
        let outside = inst.targets.iter().filter(|t| t.has_qubit());
        if outside.map(|t| t.value() as usize).any(|q| q >= self.len) {
            return Err(self.problem(inst, "it targets qubits outside the string"));
        }
        if matches!(gate, Gate::IError | Gate::IiError) {
            return Ok(());
        }
        if gate.has(IS_NOISY) && !gate.has(PRODUCES_RESULTS)
            || matches!(gate, Gate::HeraldedErase | Gate::HeraldedPauliChannel1)
        {
            let mut touched = inst.targets.iter().filter(|t| t.has_qubit());
            if touched.any(|t| self.get(t.value() as usize) != (false, false)) {
                return Err(self.problem(inst, "it is noisy"));
            }
            return Ok(());
        }
        let basis = match gate {
            Gate::Mx | Gate::Mrx | Gate::Rx | Gate::Mxx => (true, false),
            Gate::My | Gate::Mry | Gate::Ry | Gate::Myy => (true, true),
            _ => (false, true),
        };
        if resets {
            for t in inst.targets {
                let q = t.value() as usize;
                let factor = self.get(q);
                if backwards && factor == basis {
                    self.set(q, false, false);
                } else if factor != (false, false) {
                    return Err(self.problem(inst, "a reset loses it"));
                }
            }
            return Ok(());
        }
        let in_basis = |t: &Target| Target::pauli(t.value(), basis.0, basis.1);
        let measured = match gate {
            Gate::Mpp => products(inst.targets),
            g => {
                let size = 1 + g.has(TARGETS_PAIRS) as usize;
                let groups = inst.targets.chunks(size);
                groups.map(|c| c.iter().map(in_basis).collect()).collect()
            }
        };
        for m in measured {
            if !self.commutes(&self.product(&m, inst)?) {
                return Err(self.problem(inst, "it anticommutes with what is measured"));
            }
        }
        Ok(())
    }

    /// The product of Pauli targets as a string as long as this one.
    fn product(&self, targets: &[Target], inst: &Instruction<'_>) -> Result<PauliString, String> {
        let terms: Vec<Term> = targets.iter().map(|t| term(*t)).collect();
        let negative = targets.iter().filter(|t| t.is_inverted()).count() % 2 == 1;
        let (terms, negative) = combine_terms(&terms, negative)
            .ok_or_else(|| self.problem(inst, "it has an anti-Hermitian product"))?;
        let mut p = PauliString::identity(self.len);
        terms.iter().for_each(|&(q, x, z)| p.set(q, x, z));
        p.phase = 2 * negative as u8;
        Ok(p)
    }

    fn problem(&self, inst: &Instruction<'_>, why: &str) -> String {
        let name = inst.gate.name();
        format!(
            "{self} has no definite value across '{name}' (line {}): {why}",
            inst.line
        )
    }
}

/// For each local Pauli (bits x0 z0 x1 z1), what a gate or its inverse turns it into.
type LocalImages = [(u8, bool); 16];

fn local_images(gate: Gate, inverse: bool) -> &'static LocalImages {
    static TABLES: OnceLock<Vec<[LocalImages; 2]>> = OnceLock::new();
    let tables = TABLES.get_or_init(|| {
        let of = |&g: &Gate| {
            let mut t = [[(0, false); 16]; 2];
            if let Some(images) = tableau(g) {
                for p in 0..1u8 << images.len() {
                    let (bits, sign) = conjugate_local(images, p);
                    t[0][p as usize] = (bits, sign);
                    t[1][bits as usize] = (p, sign);
                }
            }
            t
        };
        crate::gates::ALL_GATES.iter().map(of).collect()
    });
    &tables[gate as usize][inverse as usize]
}

impl MulAssign<PauliString> for PauliString {
    fn mul_assign(&mut self, other: PauliString) {
        *self *= &other;
    }
}

impl MulAssign<&PauliString> for PauliString {
    fn mul_assign(&mut self, other: &PauliString) {
        if other.len > self.len {
            *self = std::mem::replace(self, PauliString::identity(0)).padded(other.len);
        }
        // With Y = iXZ, moving the Zs past the Xs of `other` gives a -1 for each pair.
        let swaps = ones(self.zs.iter().zip(&other.xs).map(|(z, x)| z & x));
        let ys = self.ys() + other.ys();
        let xor = |a: &mut [u64], b: &[u64]| a.iter_mut().zip(b).for_each(|(a, b)| *a ^= b);
        xor(&mut self.xs, &other.xs);
        xor(&mut self.zs, &other.zs);
        let phase = (self.phase + other.phase) as u32 + ys + 2 * swaps + 3 * self.ys();
        self.phase = (phase % 4) as u8;
    }
}

impl Mul for &PauliString {
    type Output = PauliString;
    fn mul(self, other: &PauliString) -> PauliString {
        let mut p = self.clone();
        p *= other;
        p
    }
}

impl Neg for PauliString {
    type Output = PauliString;
    fn neg(mut self) -> PauliString {
        self.phase = (self.phase + 2) % 4;
        self
    }
}

impl fmt::Display for PauliString {
    /// `+XYZ_`, `-iX`
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(["+", "+i", "-", "-i"][self.phase as usize])?;
        (0..self.len).try_for_each(|q| {
            let (x, z) = self.get(q);
            f.write_str(["_", "X", "Z", "Y"][x as usize + 2 * z as usize])
        })
    }
}

impl FromStr for PauliString {
    type Err = String;

    /// One letter per qubit (`XYZ_`, `I` for `_`, any case), or factors like `X1*Z5`;
    /// before it an optional sign `+`, `-`, `i`, `+i` or `-i`.
    fn from_str(text: &str) -> Result<PauliString, String> {
        let bad = || format!("'{text}' is not a Pauli string");
        let (rest, minus) = match text.strip_prefix('-') {
            Some(rest) => (rest, 2),
            None => (text.strip_prefix('+').unwrap_or(text), 0),
        };
        let (rest, i) = rest.strip_prefix('i').map_or((rest, 0), |r| (r, 1));
        let pauli = |c: char| match c.to_ascii_uppercase() {
            'I' | '_' => Some((false, false)),
            'X' => Some((true, false)),
            'Y' => Some((true, true)),
            'Z' => Some((false, true)),
            _ => None,
        };
        let mut p = PauliString::identity(0);
        if rest.contains(|c: char| c.is_ascii_digit()) {
            for factor in rest.split('*') {
                let mut chars = factor.chars();
                let (x, z) = chars.next().and_then(pauli).ok_or_else(bad)?;
                let digits = chars.as_str();
                if !digits.bytes().all(|b| b.is_ascii_digit()) {
                    return Err(bad());
                }
                let q: u32 = digits.parse().map_err(|_| bad())?;
                if q >= 1 << 24 {
                    return Err(format!("qubit {q} is too large"));
                }
                let mut one = PauliString::identity(q as usize + 1);
                one.set(q as usize, x, z);
                p *= one;
            }
        } else {
            let factors: Option<Vec<(bool, bool)>> = rest.chars().map(pauli).collect();
            let factors = factors.ok_or_else(bad)?;
            p = PauliString::identity(factors.len());
            for (q, (x, z)) in factors.into_iter().enumerate() {
                p.set(q, x, z);
            }
        }
        p.phase = (p.phase + minus + i) % 4;
        Ok(p)
    }
}

// ------------------------------------------------------------------ tableau

/// A Clifford operation, up to a global phase: what it turns each `X_q` and `Z_q` into.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Tableau {
    xs: Vec<PauliString>,
    zs: Vec<PauliString>,
}

/// Which parts of a circuit to leave out when making its tableau.
#[derive(Clone, Copy, Debug, Default)]
pub struct Ignore {
    pub noise: bool,
    pub measurement: bool,
    pub reset: bool,
}

/// A gate on one or two qubits.
type Op = (Gate, usize, Option<usize>);

impl Tableau {
    pub fn identity(num_qubits: usize) -> Tableau {
        let one = |q: usize, x: bool| {
            let mut p = PauliString::identity(num_qubits);
            p.set(q, x, !x);
            p
        };
        Tableau {
            xs: (0..num_qubits).map(|q| one(q, true)).collect(),
            zs: (0..num_qubits).map(|q| one(q, false)).collect(),
        }
    }

    /// The tableau of a unitary gate with one or two qubits; None for other gates.
    pub fn from_gate(gate: Gate) -> Option<Tableau> {
        let images = tableau(gate)?;
        let image = |s: &&str| s.parse().expect("the gate table is valid");
        let images: Vec<PauliString> = images.iter().map(image).collect();
        Some(Tableau {
            xs: images.iter().step_by(2).cloned().collect(),
            zs: images.iter().skip(1).step_by(2).cloned().collect(),
        })
    }

    /// The operation of a circuit of unitary gates (and annotations).
    pub fn from_circuit(circuit: &Circuit) -> Result<Tableau, String> {
        Tableau::from_circuit_ignoring(circuit, Ignore::default())
    }

    /// The operation of the unitary gates of a circuit.
    pub fn from_circuit_ignoring(circuit: &Circuit, ignore: Ignore) -> Result<Tableau, String> {
        let n = circuit.stats().num_qubits as usize;
        check_work(circuit.work().saturating_mul(2 * n as u128), MAX_WORK)?;
        check_memory(n as u128 * (n as u128 / 2 + 128), "the tableau")?;
        let mut t = Tableau::identity(n);
        let mut result = Ok(());
        circuit.for_each_instruction(&mut |inst| {
            if result.is_ok() {
                result = t.append(inst, ignore);
            }
        });
        result.map(|()| t)
    }

    fn append(&mut self, inst: &Instruction<'_>, ignore: Ignore) -> Result<(), String> {
        let (gate, name, line) = (inst.gate, inst.gate.name(), inst.line);
        if !gate.has(IS_UNITARY) {
            let measures = gate.has(PRODUCES_RESULTS);
            // `M(0.1)` is noise too, plain `M` is not.
            let noisy = gate.has(IS_NOISY) && !(measures && inst.args.is_empty());
            for (is_it, ignored, what) in [
                (noisy, ignore.noise, "noise"),
                (measures, ignore.measurement, "a measurement"),
                (gate.has(IS_RESET), ignore.reset, "a reset"),
            ] {
                if is_it && !ignored {
                    return Err(format!(
                        "line {line}: '{name}' is {what}, it has no tableau"
                    ));
                }
            }
            return Ok(());
        }
        if inst.targets.iter().any(|t| t.is_bit()) {
            return Err(format!(
                "line {line}: '{name}' depends on a result, it has no tableau"
            ));
        }
        let mut rows = self.xs.iter_mut().chain(&mut self.zs);
        rows.try_for_each(|row| row.pass_unitary(inst, false).map(|_| ()))
    }

    /// The Clifford operation with these outputs; an error if there is none.
    pub fn from_outputs(xs: Vec<PauliString>, zs: Vec<PauliString>) -> Result<Tableau, String> {
        let n = xs.len();
        if zs.len() != n || xs.iter().chain(&zs).any(|p| p.len != n) {
            return Err(format!(
                "expected {n} outputs for X and for Z, on {n} qubits each"
            ));
        }
        if xs.iter().chain(&zs).any(|p| p.phase % 2 == 1) {
            return Err("an output has an imaginary sign".into());
        }
        for a in 0..n {
            for b in 0..n {
                let fine = (b >= a || xs[a].commutes(&xs[b]) && zs[a].commutes(&zs[b]))
                    && xs[a].commutes(&zs[b]) == (a != b);
                if !fine {
                    return Err(format!(
                        "the outputs for qubits {a} and {b} do not commute like the inputs"
                    ));
                }
            }
        }
        Ok(Tableau { xs, zs })
    }

    pub fn num_qubits(&self) -> usize {
        self.xs.len()
    }
    /// What it turns `X_q` into.
    pub fn x_output(&self, q: usize) -> &PauliString {
        &self.xs[q]
    }
    /// What it turns `Z_q` into. For a circuit started in |0...0>, a stabilizer of the state.
    pub fn z_output(&self, q: usize) -> &PauliString {
        &self.zs[q]
    }
    pub fn y_output(&self, q: usize) -> PauliString {
        let mut y = &self.xs[q] * &self.zs[q];
        y.phase = (y.phase + 1) % 4; // Y = iXZ
        y
    }

    /// `T P T^-1`
    pub fn apply(&self, p: &PauliString) -> Result<PauliString, String> {
        let n = self.num_qubits();
        if p.len != n {
            return Err(format!(
                "the Pauli string has {} qubits, the tableau {n}",
                p.len
            ));
        }
        let mut out = PauliString::identity(n);
        out.phase = ((p.phase as u32 + p.ys()) % 4) as u8;
        for q in 0..n {
            let (x, z) = p.get(q);
            if x {
                out *= &self.xs[q];
            }
            if z {
                out *= &self.zs[q];
            }
        }
        Ok(out)
    }

    /// First this operation, then `next`.
    pub fn then(&self, next: &Tableau) -> Result<Tableau, String> {
        let all = |rows: &[PauliString]| -> Result<Vec<PauliString>, String> {
            rows.iter().map(|p| next.apply(p)).collect()
        };
        if self.num_qubits() != next.num_qubits() {
            return Err("the tableaus have different numbers of qubits".into());
        }
        Ok(Tableau {
            xs: all(&self.xs)?,
            zs: all(&self.zs)?,
        })
    }

    pub fn inverse(&self) -> Tableau {
        let n = self.num_qubits();
        let mut inv = Tableau::identity(n);
        for q in 0..n {
            for k in 0..n {
                // P_q occurs in T^-1(G) iff G anticommutes with T of the partner of P_q.
                let ((xx, xz), (zx, zz)) = (self.xs[k].get(q), self.zs[k].get(q));
                inv.xs[q].set(k, zz, xz);
                inv.zs[q].set(k, zx, xx);
            }
        }
        for row in inv.xs.iter_mut().chain(&mut inv.zs) {
            row.phase = self.apply(row).expect("the same size").phase;
        }
        inv
    }

    /// A circuit of H, S, S_DAG, CX, X and Z gates for this operation.
    pub fn to_circuit(&self) -> Circuit {
        let n = self.num_qubits();
        let mut rows: Vec<PauliString> = self.xs.iter().chain(&self.zs).cloned().collect();
        let mut ops = Vec::new();
        for q in 0..n {
            sweep_to_x(&mut rows, q, q, &mut ops);
            sweep_partner_to_z(&mut rows, n + q, q, &mut ops);
        }
        circuit_of(inverted(ops), n)
    }

    /// A tableau with `z_output(k) == stabilizers[k]`: the state it makes from |0...0> has
    /// these stabilizers. `allow_redundant`: leave out those that follow from earlier ones.
    /// `allow_underconstrained`: fewer than one per qubit.
    pub fn from_stabilizers(
        stabilizers: &[PauliString],
        allow_redundant: bool,
        allow_underconstrained: bool,
    ) -> Result<Tableau, String> {
        let n = stabilizers.iter().map(|s| s.len).max().unwrap_or(0);
        for (k, s) in stabilizers.iter().enumerate() {
            if s.phase % 2 == 1 {
                return Err(format!("stabilizer {k}, {s}, has an imaginary sign"));
            }
            if let Some(j) = stabilizers[..k].iter().position(|t| !t.commutes(s)) {
                return Err(format!("stabilizers {j} and {k} anticommute"));
            }
        }
        let mut rows: Vec<PauliString> = Vec::new();
        rows.extend(stabilizers.iter().map(|s| s.clone().padded(n)));
        let mut ops = Vec::new();
        let mut k = 0;
        for i in 0..rows.len() {
            // Before qubit k only Zs are left, products of the earlier stabilizers.
            if (k..n).all(|q| rows[i].get(q) == (false, false)) {
                if rows[i].phase != 0 {
                    return Err(format!("stabilizer {i} contradicts the earlier ones"));
                }
                if !allow_redundant {
                    return Err(format!("stabilizer {i} is redundant"));
                }
                continue;
            }
            sweep_to_x(&mut rows, i, k, &mut ops);
            act(&mut rows, &mut ops, (Gate::H, k, None));
            for q in (0..k)
                .filter(|&q| rows[i].get(q) != (false, false))
                .collect::<Vec<_>>()
            {
                act(&mut rows, &mut ops, (Gate::Cx, q, Some(k)));
            }
            k += 1;
        }
        if k < n && !allow_underconstrained {
            return Err(format!(
                "{k} independent stabilizers do not fix a state of {n} qubits"
            ));
        }
        Ok(tableau_of(inverted(ops), n))
    }

    /// Each Clifford operation equally likely.
    pub fn random(num_qubits: usize, rng: &mut Rng) -> Tableau {
        // What X_q and Z_q become is a random anticommuting pair on the qubits from q on,
        // followed by the gates of the earlier pairs.
        let mut ops = Vec::new();
        for q in 0..num_qubits {
            let mut one = || {
                let part = PauliString::random(num_qubits - q, rng);
                let mut p = PauliString::identity(num_qubits);
                (q..num_qubits).for_each(|k| {
                    let (x, z) = part.get(k - q);
                    p.set(k, x, z);
                });
                p.phase = part.phase;
                p
            };
            let mut rows = loop {
                let pair = [one(), one()];
                if !pair[0].commutes(&pair[1]) {
                    break pair;
                }
            };
            sweep_to_x(&mut rows, 0, q, &mut ops);
            sweep_partner_to_z(&mut rows, 1, q, &mut ops);
        }
        tableau_of(inverted(ops), num_qubits)
    }
}

fn act(rows: &mut [PauliString], ops: &mut Vec<Op>, (gate, a, b): Op) {
    rows.iter_mut().for_each(|r| r.conjugate(gate, false, a, b));
    ops.push((gate, a, b));
}

/// Gates on the qubits from `q` on that turn those of `rows[r]` into just `X_q`, with a
/// positive sign. The row must not be all identities there. Acts on all rows.
fn sweep_to_x(rows: &mut [PauliString], r: usize, q: usize, ops: &mut Vec<Op>) {
    let n = rows[r].len;
    for k in q..n {
        match rows[r].get(k) {
            (true, true) => act(rows, ops, (Gate::S, k, None)),
            (false, true) => act(rows, ops, (Gate::H, k, None)),
            _ => {}
        }
    }
    let on = |rows: &[PauliString], k: usize| rows[r].get(k).0;
    if !on(rows, q) {
        let k = (q..n).find(|&k| on(rows, k)).expect("not all identities");
        act(rows, ops, (Gate::Cx, k, Some(q)));
    }
    for k in q + 1..n {
        if on(rows, k) {
            act(rows, ops, (Gate::Cx, q, Some(k)));
        }
    }
    if rows[r].phase == 2 {
        act(rows, ops, (Gate::Z, q, None));
    }
}

/// Turns `rows[r]`, which anticommutes with `X_q` and is the identity before `q`, into
/// `Z_q` with gates that keep `X_q`.
fn sweep_partner_to_z(rows: &mut [PauliString], r: usize, q: usize, ops: &mut Vec<Op>) {
    for k in q + 1..rows[r].len {
        if rows[r].get(k) == (true, true) {
            act(rows, ops, (Gate::S, k, None));
        }
        if rows[r].get(k) == (true, false) {
            act(rows, ops, (Gate::H, k, None));
        }
        if rows[r].get(k) == (false, true) {
            act(rows, ops, (Gate::Cx, k, Some(q)));
        }
    }
    if rows[r].get(q) == (true, true) {
        // sqrt(X), out of H and S
        for gate in [Gate::H, Gate::S, Gate::H] {
            act(rows, ops, (gate, q, None));
        }
    }
    if rows[r].phase == 2 {
        act(rows, ops, (Gate::X, q, None));
    }
}

fn inverted(mut ops: Vec<Op>) -> Vec<Op> {
    ops.reverse();
    for op in &mut ops {
        if op.0 == Gate::S {
            op.0 = Gate::SDag;
        }
    }
    ops
}

fn tableau_of(ops: Vec<Op>, num_qubits: usize) -> Tableau {
    let mut t = Tableau::identity(num_qubits);
    for (gate, a, b) in ops {
        for row in t.xs.iter_mut().chain(&mut t.zs) {
            row.conjugate(gate, false, a, b);
        }
    }
    t
}

fn circuit_of(ops: Vec<Op>, num_qubits: usize) -> Circuit {
    let used = ops.iter().map(|op| op.1.max(op.2.unwrap_or(0)) + 1).max();
    let used = used.unwrap_or(0);
    let mut c = Circuit::new();
    let mut push = |gate, a: usize, b: Option<usize>| {
        let qubits = [Some(a), b].into_iter().flatten();
        let targets: Vec<Target> = qubits.map(|q| Target::qubit(q as u32)).collect();
        c.append(gate, &targets, &[], "").expect("valid gates");
    };
    for (gate, a, b) in ops {
        push(gate, a, b);
    }
    // Name the last qubit, so that the circuit has as many as the tableau.
    if num_qubits > used {
        push(Gate::I, num_qubits - 1, None);
    }
    c
}

impl fmt::Display for Tableau {
    /// The outputs, one per line: `X0 -> +XX`.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let lines = |f: &mut fmt::Formatter<'_>, name: &str, rows: &[PauliString]| {
            let mut rows = rows.iter().enumerate();
            rows.try_for_each(|(q, p)| writeln!(f, "{name}{q} -> {p}"))
        };
        lines(f, "X", &self.xs)?;
        lines(f, "Z", &self.zs)
    }
}

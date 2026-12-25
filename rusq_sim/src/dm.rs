use crate::kernel;
use ndarray::Array2;
use num_complex::Complex64;
use rusq_core::limits::check_memory;
use rusq_core::{Gate, Matrix, QuantumCircuit, RusqError};
use std::collections::BTreeMap;
use std::collections::btree_map::Entry;

// ─── DensityMatrix ────────────────────────────────────────────────────────

/// An n-qubit density matrix ρ ∈ ℂ^{2^n × 2^n}.
///
/// Row/column indices use the same little-endian bit convention as the
/// statevector simulator: qubit 0 is bit 0 (LSB).
#[derive(Debug, Clone, PartialEq)]
pub struct DensityMatrix {
    pub data: Array2<Complex64>,
    pub num_qubits: usize,
}

impl DensityMatrix {
    /// |0…0⟩⟨0…0| — the standard initial state. An error if it needs too much memory.
    pub fn zero_state(num_qubits: usize) -> Result<Self, RusqError> {
        let bytes = crate::bytes_of_amplitudes(2 * num_qubits.min(50));
        check_memory(bytes, "the density matrix").map_err(RusqError::TooLarge)?;
        let dim = 1 << num_qubits;
        let mut data = Array2::<Complex64>::zeros((dim, dim));
        data[[0, 0]] = Complex64::new(1.0, 0.0);
        Ok(DensityMatrix { data, num_qubits })
    }

    /// Diagonal of ρ: P(basis state k) = ρ_{kk}.
    pub fn probabilities(&self) -> Vec<f64> {
        let dim = 1 << self.num_qubits;
        (0..dim).map(|k| self.data[[k, k]].re).collect()
    }

    /// Tr(ρ²) = Σ_{ij} |ρ_{ij}|² — equals 1.0 for pure states, < 1.0 for mixed.
    pub fn purity(&self) -> f64 {
        self.data.iter().map(|x| x.norm_sqr()).sum()
    }

    /// ⟨Z_q⟩ = P(qubit q = 0) − P(qubit q = 1).
    pub fn expectation_z(&self, qubit: usize) -> f64 {
        let dim = 1 << self.num_qubits;
        let (mut p0, mut p1) = (0.0_f64, 0.0_f64);
        for k in 0..dim {
            let prob = self.data[[k, k]].re;
            if (k >> qubit) & 1 == 0 {
                p0 += prob;
            } else {
                p1 += prob;
            }
        }
        p0 - p1
    }

    /// ⟨ψ|ρ|ψ⟩ — fidelity between ρ and a pure state |ψ⟩.
    pub fn fidelity_with_pure(&self, psi: &[Complex64]) -> f64 {
        let dim = 1 << self.num_qubits;
        assert_eq!(psi.len(), dim, "psi length must equal 2^n");
        let mut acc = Complex64::new(0.0, 0.0);
        for i in 0..dim {
            for j in 0..dim {
                acc += psi[i].conj() * self.data[[i, j]] * psi[j];
            }
        }
        acc.re.clamp(0.0, 1.0)
    }
}

// ─── DensityMatrixSimulator ───────────────────────────────────────────────

/// Exact (non-stochastic) density matrix simulator.
///
/// Unlike the trajectory-based `StatevectorSimulator`, this applies noise
/// channels exactly via Kraus operators: ρ → Σ_k K_k ρ K_k†.  No random
/// sampling is needed — a single `simulate()` call gives the exact mixed state.
pub struct DensityMatrixSimulator;

/// The (unnormalized) state for each history of measurement results, by classical bits. The
/// trace of a state is the probability of these bits.
type Branches = BTreeMap<Vec<u8>, DensityMatrix>;

impl DensityMatrixSimulator {
    /// Simulate `circuit` and return the exact final density matrix.
    ///
    /// Mid-circuit measurements are exact: every outcome is kept as a separate
    /// branch (weighted by its probability) so `if` blocks see the right bit.
    /// The returned state is the average over all measurement outcomes.
    ///
    /// An error if the circuit is invalid, has free parameters, or needs more memory than
    /// [`max_memory`](rusq_core::limits::max_memory): 16 bytes for each of the 4^n entries,
    /// at least three times, and more with each measured bit.
    pub fn simulate(&self, circuit: &QuantumCircuit) -> Result<DensityMatrix, RusqError> {
        crate::check_circuit(circuit)?;
        check_branches(1, circuit.num_qubits, circuit.num_bits)?;
        let start = DensityMatrix::zero_state(circuit.num_qubits)?;
        let mut branches = Branches::from([(vec![0; circuit.num_bits], start)]);
        run(&circuit.instructions, &mut branches)?;

        let mut states = branches.into_values();
        let mut total = states.next().expect("the probabilities add up to 1");
        for rho in states {
            total.data += &rho.data;
        }
        Ok(total)
    }
}

/// Fails if this many branches take too much memory (with two more matrices to work with).
fn check_branches(branches: usize, num_qubits: usize, num_bits: usize) -> Result<(), RusqError> {
    let matrices = crate::bytes_of_amplitudes(2 * num_qubits.min(50));
    let bytes = matrices.saturating_mul(branches as u128 + 2);
    let bits = (num_bits as u128 + 64).saturating_mul(branches as u128);
    let what = format!("the density matrix, with {branches} histories of measurement results,");
    check_memory(bytes.saturating_add(bits), &what).map_err(RusqError::TooLarge)
}

fn run(instructions: &[Gate], branches: &mut Branches) -> Result<(), RusqError> {
    for gate in instructions {
        match gate {
            Gate::Measure(q, bit) => {
                if let Some((bits, rho)) = branches.first_key_value() {
                    check_branches(2 * branches.len(), rho.num_qubits, bits.len())?;
                }
                for (mut bits, rho) in std::mem::take(branches) {
                    for outcome in [0, 1] {
                        let rho = project(&rho, q.0, outcome);
                        if trace(&rho) > 1e-15 {
                            bits[bit.0] = outcome as u8;
                            add_branch(branches, bits.clone(), rho);
                        }
                    }
                }
            }
            Gate::If {
                condition: (bit, expected),
                then_branch,
            } => {
                let (mut taken, skipped): (Branches, Branches) = std::mem::take(branches)
                    .into_iter()
                    .partition(|(bits, _)| bits[bit.0] == *expected as u8);
                run(then_branch, &mut taken)?;
                *branches = skipped;
                for (bits, rho) in taken {
                    add_branch(branches, bits, rho);
                }
            }
            _ => branches.values_mut().for_each(|rho| apply_gate(rho, gate)),
        }
    }
    Ok(())
}

/// Adds a branch; if there is one with the same classical bits, their states add up.
fn add_branch(branches: &mut Branches, bits: Vec<u8>, rho: DensityMatrix) {
    match branches.entry(bits) {
        Entry::Occupied(mut same) => same.get_mut().data += &rho.data,
        Entry::Vacant(new) => drop(new.insert(rho)),
    }
}

fn trace(dm: &DensityMatrix) -> f64 {
    dm.data.diag().iter().map(|x| x.re).sum()
}

/// P ρ P with P = projector onto `qubit` = `outcome` (not renormalized).
fn project(dm: &DensityMatrix, qubit: usize, outcome: usize) -> DensityMatrix {
    let mut data = dm.data.clone();
    for ((i, j), x) in data.indexed_iter_mut() {
        if (i >> qubit) & 1 != outcome || (j >> qubit) & 1 != outcome {
            *x = Complex64::new(0.0, 0.0);
        }
    }
    DensityMatrix {
        data,
        num_qubits: dm.num_qubits,
    }
}

fn apply_gate(dm: &mut DensityMatrix, gate: &Gate) {
    match gate {
        Gate::Reset(q) => reset_dm(dm, q.0),
        Gate::Barrier(_) => {}

        // Exact Kraus noise channels
        Gate::DepolarizingNoise(t, p) => apply_depolarizing(dm, t.0, *p),
        Gate::BitFlip(t, p) => apply_bit_flip(dm, t.0, *p),
        Gate::PhaseFlip(t, p) => apply_phase_flip(dm, t.0, *p),
        Gate::AmplitudeDamping(t, p) => apply_amplitude_damping_dm(dm, t.0, *p),
        Gate::PhaseDamping(t, p) => apply_phase_damping_dm(dm, t.0, *p),

        Gate::Measure(..) | Gate::If { .. } => unreachable!("handled in run()"),

        unitary => {
            let u = unitary.unitary().expect("a checked circuit");
            let (data, n) = (&mut dm.data, dm.num_qubits);
            sandwich(data, n, kernel::mask(&u.controls), &u.targets, &u.matrix);
        }
    }
}

/// ρ → K ρ K†. In memory the row index is above the column index, so ρ is like a state
/// of twice as many qubits: K acts on the upper half, its conjugate on the lower.
fn sandwich(
    data: &mut Array2<Complex64>,
    num_qubits: usize,
    controls: usize,
    targets: &[usize],
    matrix: &Matrix,
) {
    let amps = data.as_slice_mut().expect("contiguous");
    let rows: Vec<usize> = targets.iter().map(|t| t + num_qubits).collect();
    kernel::apply(amps, controls << num_qubits, &rows, matrix);
    kernel::apply(amps, controls, targets, &kernel::conjugated(matrix));
}

/// ρ → Σ_k K_k ρ K_k† for operators on one qubit.
fn apply_kraus1(dm: &mut DensityMatrix, qubit: usize, kraus: &[[[Complex64; 2]; 2]]) {
    let mut out = Array2::<Complex64>::zeros(dm.data.dim());
    for k in kraus {
        let mut term = dm.data.clone();
        sandwich(&mut term, dm.num_qubits, 0, &[qubit], &Matrix::One(*k));
        out += &term;
    }
    dm.data = out;
}

// ─── Reset ────────────────────────────────────────────────────────────────

fn reset_dm(dm: &mut DensityMatrix, qubit: usize) {
    // ρ → K0 ρ K0† + K1 ρ K1†  with  K0 = |0⟩⟨0|, K1 = |0⟩⟨1|
    // ⇒ ρ'[i0, j0] = ρ[i0, j0] + ρ[i1, j1]  (only blocks with bit = 0 survive)
    let dim = 1 << dm.num_qubits;
    let mut out = Array2::<Complex64>::zeros((dim, dim));
    let bit = 1 << qubit;
    for i in (0..dim).filter(|i| i & bit == 0) {
        for j in (0..dim).filter(|j| j & bit == 0) {
            out[[i, j]] = dm.data[[i, j]] + dm.data[[i | bit, j | bit]];
        }
    }
    dm.data = out;
}

// ─── Exact Noise Channels ────────────────────────────────────────────────

fn c(re: f64, im: f64) -> Complex64 {
    Complex64::new(re, im)
}

fn apply_depolarizing(dm: &mut DensityMatrix, qubit: usize, p: f64) {
    // ρ → (1-p)ρ + (p/3)(XρX + YρY + ZρZ)
    // Equivalent Kraus set: K0=√(1-p)I, K1=√(p/3)X, K2=√(p/3)Y, K3=√(p/3)Z
    let s = (p / 3.0).sqrt();
    let r = (1.0 - p).sqrt();
    let kraus: [[[Complex64; 2]; 2]; 4] = [
        [[c(r, 0.0), c(0.0, 0.0)], [c(0.0, 0.0), c(r, 0.0)]], // √(1-p) I
        [[c(0.0, 0.0), c(s, 0.0)], [c(s, 0.0), c(0.0, 0.0)]], // √(p/3) X
        [[c(0.0, 0.0), c(0.0, -s)], [c(0.0, s), c(0.0, 0.0)]], // √(p/3) Y
        [[c(s, 0.0), c(0.0, 0.0)], [c(0.0, 0.0), c(-s, 0.0)]], // √(p/3) Z
    ];
    apply_kraus1(dm, qubit, &kraus);
}

fn apply_bit_flip(dm: &mut DensityMatrix, qubit: usize, p: f64) {
    // K0 = √(1-p) I, K1 = √p X
    let r = (1.0 - p).sqrt();
    let s = p.sqrt();
    let kraus: [[[Complex64; 2]; 2]; 2] = [
        [[c(r, 0.0), c(0.0, 0.0)], [c(0.0, 0.0), c(r, 0.0)]],
        [[c(0.0, 0.0), c(s, 0.0)], [c(s, 0.0), c(0.0, 0.0)]],
    ];
    apply_kraus1(dm, qubit, &kraus);
}

fn apply_phase_flip(dm: &mut DensityMatrix, qubit: usize, p: f64) {
    // K0 = √(1-p) I, K1 = √p Z
    let r = (1.0 - p).sqrt();
    let s = p.sqrt();
    let kraus: [[[Complex64; 2]; 2]; 2] = [
        [[c(r, 0.0), c(0.0, 0.0)], [c(0.0, 0.0), c(r, 0.0)]],
        [[c(s, 0.0), c(0.0, 0.0)], [c(0.0, 0.0), c(-s, 0.0)]],
    ];
    apply_kraus1(dm, qubit, &kraus);
}

fn apply_amplitude_damping_dm(dm: &mut DensityMatrix, qubit: usize, p: f64) {
    // K0 = [[1, 0], [0, √(1-p)]],  K1 = [[0, √p], [0, 0]]
    let kraus: [[[Complex64; 2]; 2]; 2] = [
        [
            [c(1.0, 0.0), c(0.0, 0.0)],
            [c(0.0, 0.0), c((1.0 - p).sqrt(), 0.0)],
        ],
        [[c(0.0, 0.0), c(p.sqrt(), 0.0)], [c(0.0, 0.0), c(0.0, 0.0)]],
    ];
    apply_kraus1(dm, qubit, &kraus);
}

fn apply_phase_damping_dm(dm: &mut DensityMatrix, qubit: usize, p: f64) {
    // K0 = [[1, 0], [0, √(1-p)]],  K1 = [[0, 0], [0, √p]]
    let kraus: [[[Complex64; 2]; 2]; 2] = [
        [
            [c(1.0, 0.0), c(0.0, 0.0)],
            [c(0.0, 0.0), c((1.0 - p).sqrt(), 0.0)],
        ],
        [[c(0.0, 0.0), c(0.0, 0.0)], [c(0.0, 0.0), c(p.sqrt(), 0.0)]],
    ];
    apply_kraus1(dm, qubit, &kraus);
}

// ─── Unit Tests ───────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use rusq_core::QuantumCircuit;

    fn approx(a: f64, b: f64) -> bool {
        (a - b).abs() < 1e-9
    }

    #[test]
    fn test_zero_state_purity() {
        let dm = DensityMatrix::zero_state(1).unwrap();
        assert!(
            approx(dm.purity(), 1.0),
            "pure state purity = {}",
            dm.purity()
        );
    }

    #[test]
    fn test_x_gate_dm() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.x(0);
        let dm = DensityMatrixSimulator.simulate(&qc).unwrap();
        let p = dm.probabilities();
        assert!(approx(p[0], 0.0));
        assert!(approx(p[1], 1.0));
    }

    #[test]
    fn test_h_gate_dm() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.h(0);
        let dm = DensityMatrixSimulator.simulate(&qc).unwrap();
        let p = dm.probabilities();
        assert!(approx(p[0], 0.5));
        assert!(approx(p[1], 0.5));
        // Superposition is pure
        assert!(approx(dm.purity(), 1.0), "purity = {}", dm.purity());
    }

    #[test]
    fn test_bell_state_dm() {
        let mut qc = QuantumCircuit::new();
        let q = qc.add_register("q", 2);
        qc.h(q);
        qc.cx(q, q + 1);
        let dm = DensityMatrixSimulator.simulate(&qc).unwrap();
        let p = dm.probabilities();
        // |00⟩ = 0.5, |01⟩ = 0, |10⟩ = 0, |11⟩ = 0.5
        assert!(approx(p[0], 0.5));
        assert!(approx(p[1], 0.0));
        assert!(approx(p[2], 0.0));
        assert!(approx(p[3], 0.5));
        // Bell state is pure
        assert!(approx(dm.purity(), 1.0), "purity = {}", dm.purity());
    }

    #[test]
    fn test_depolarizing_reduces_purity() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.h(0);
        qc.depolarizing(0, 0.3);
        let dm = DensityMatrixSimulator.simulate(&qc).unwrap();
        assert!(dm.purity() < 1.0, "depolarizing noise must reduce purity");
        assert!(dm.purity() > 0.0);
    }

    #[test]
    fn test_amplitude_damping_dm() {
        // Fully excited state → amplitude damping → partial decay
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.x(0);
        qc.amplitude_damping(0, 0.5);
        let dm = DensityMatrixSimulator.simulate(&qc).unwrap();
        let p = dm.probabilities();
        // P(|0⟩) = p = 0.5, P(|1⟩) = 1-p = 0.5
        assert!(approx(p[0], 0.5), "P(0) = {}", p[0]);
        assert!(approx(p[1], 0.5), "P(1) = {}", p[1]);
        assert!(dm.purity() < 1.0);
    }

    #[test]
    fn test_phase_damping_preserves_populations() {
        // Phase damping kills coherence but preserves |0⟩/|1⟩ populations
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.h(0);
        qc.phase_damping(0, 0.8);
        let dm = DensityMatrixSimulator.simulate(&qc).unwrap();
        let p = dm.probabilities();
        assert!(approx(p[0], 0.5), "P(0) = {}", p[0]);
        assert!(approx(p[1], 0.5), "P(1) = {}", p[1]);
        // Off-diagonal should be reduced
        let coherence = dm.data[[0, 1]].norm();
        assert!(coherence < 0.5, "coherence = {}", coherence);
    }

    #[test]
    fn test_fidelity_pure_state() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.h(0);
        let dm = DensityMatrixSimulator.simulate(&qc).unwrap();
        let s = 1.0 / 2.0_f64.sqrt();
        let psi = vec![Complex64::new(s, 0.0), Complex64::new(s, 0.0)];
        let f = dm.fidelity_with_pure(&psi);
        assert!(approx(f, 1.0), "fidelity = {}", f);
    }

    #[test]
    fn test_expectation_z() {
        // |0⟩ → ⟨Z⟩ = 1
        let dm = DensityMatrix::zero_state(1).unwrap();
        assert!(approx(dm.expectation_z(0), 1.0));
    }

    #[test]
    fn test_reset_dm() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.x(0);
        qc.reset(0);
        let dm = DensityMatrixSimulator.simulate(&qc).unwrap();
        let p = dm.probabilities();
        assert!(approx(p[0], 1.0));
        assert!(approx(p[1], 0.0));
    }

    #[test]
    fn test_bit_flip_channel() {
        // p=1.0: X applied deterministically → |0⟩ → |1⟩
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.bit_flip(0, 1.0);
        let dm = DensityMatrixSimulator.simulate(&qc).unwrap();
        let p = dm.probabilities();
        assert!(approx(p[1], 1.0));
    }

    #[test]
    fn test_ccx_dm() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 3);
        qc.x(0);
        qc.x(1);
        qc.ccx(0, 1, 2);
        let dm = DensityMatrixSimulator.simulate(&qc).unwrap();
        let p = dm.probabilities();
        // |111⟩ = index 7
        assert!(approx(p[7], 1.0), "P(111) = {}", p[7]);
    }
}

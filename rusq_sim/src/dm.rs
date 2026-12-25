use crate::kernel;
use ndarray::Array2;
use num_complex::Complex64;
use rusq_core::{Gate, Matrix, QuantumCircuit};

// ─── DensityMatrix ────────────────────────────────────────────────────────

/// An n-qubit density matrix ρ ∈ ℂ^{2^n × 2^n}.
///
/// Row/column indices use the same little-endian bit convention as the
/// statevector simulator: qubit 0 is bit 0 (LSB).
pub struct DensityMatrix {
    pub data: Array2<Complex64>,
    pub num_qubits: usize,
}

impl DensityMatrix {
    /// |0…0⟩⟨0…0| — the standard initial state.
    pub fn zero_state(num_qubits: usize) -> Self {
        let dim = 1 << num_qubits;
        let mut data = Array2::<Complex64>::zeros((dim, dim));
        data[[0, 0]] = Complex64::new(1.0, 0.0);
        DensityMatrix { data, num_qubits }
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

/// One classical outcome history and the (unnormalized) state that goes with it.
/// The trace of `rho` is the probability of reaching this classical state.
struct Branch {
    classical: Vec<u8>,
    rho: DensityMatrix,
}

impl DensityMatrixSimulator {
    /// Simulate `circuit` and return the exact final density matrix.
    ///
    /// Mid-circuit measurements are exact: every outcome is kept as a separate
    /// branch (weighted by its probability) so `if` blocks see the right bit.
    /// The returned state is the average over all measurement outcomes.
    pub fn simulate(&self, circuit: &QuantumCircuit) -> DensityMatrix {
        crate::assert_valid(circuit);
        let mut branches = vec![Branch {
            classical: vec![0; circuit.num_bits],
            rho: DensityMatrix::zero_state(circuit.num_qubits),
        }];
        run(&circuit.instructions, &mut branches);

        let mut total = DensityMatrix::zero_state(circuit.num_qubits);
        total.data.fill(Complex64::new(0.0, 0.0));
        for b in branches {
            total.data += &b.rho.data;
        }
        total
    }
}

fn run(instructions: &[Gate], branches: &mut Vec<Branch>) {
    for gate in instructions {
        match gate {
            Gate::Measure(q, bit) => {
                let mut next = Vec::new();
                for b in branches.drain(..) {
                    for outcome in [0, 1] {
                        let rho = project(&b.rho, q.0, outcome);
                        if trace(&rho) > 1e-15 {
                            let mut classical = b.classical.clone();
                            classical[bit.0] = outcome as u8;
                            add_branch(&mut next, Branch { classical, rho });
                        }
                    }
                }
                *branches = next;
            }
            Gate::If {
                condition: (bit, expected),
                then_branch,
            } => {
                let (mut taken, skipped): (Vec<_>, Vec<_>) = branches
                    .drain(..)
                    .partition(|b| b.classical[bit.0] == *expected as u8);
                run(then_branch, &mut taken);
                *branches = skipped;
                for b in taken {
                    add_branch(branches, b);
                }
            }
            _ => {
                for b in branches.iter_mut() {
                    apply_gate(&mut b.rho, gate);
                }
            }
        }
    }
}

/// Add `branch`, merging it into an existing branch with the same classical bits.
fn add_branch(branches: &mut Vec<Branch>, branch: Branch) {
    match branches
        .iter_mut()
        .find(|b| b.classical == branch.classical)
    {
        Some(existing) => existing.rho.data += &branch.rho.data,
        None => branches.push(branch),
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
            let u = unitary.unitary().unwrap_or_else(|e| panic!("{e}"));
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
        let dm = DensityMatrix::zero_state(1);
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
        let dm = DensityMatrixSimulator.simulate(&qc);
        let p = dm.probabilities();
        assert!(approx(p[0], 0.0));
        assert!(approx(p[1], 1.0));
    }

    #[test]
    fn test_h_gate_dm() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.h(0);
        let dm = DensityMatrixSimulator.simulate(&qc);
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
        let dm = DensityMatrixSimulator.simulate(&qc);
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
        let dm = DensityMatrixSimulator.simulate(&qc);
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
        let dm = DensityMatrixSimulator.simulate(&qc);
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
        let dm = DensityMatrixSimulator.simulate(&qc);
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
        let dm = DensityMatrixSimulator.simulate(&qc);
        let s = 1.0 / 2.0_f64.sqrt();
        let psi = vec![Complex64::new(s, 0.0), Complex64::new(s, 0.0)];
        let f = dm.fidelity_with_pure(&psi);
        assert!(approx(f, 1.0), "fidelity = {}", f);
    }

    #[test]
    fn test_expectation_z() {
        // |0⟩ → ⟨Z⟩ = 1
        let dm = DensityMatrix::zero_state(1);
        assert!(approx(dm.expectation_z(0), 1.0));
    }

    #[test]
    fn test_reset_dm() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.x(0);
        qc.reset(0);
        let dm = DensityMatrixSimulator.simulate(&qc);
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
        let dm = DensityMatrixSimulator.simulate(&qc);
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
        let dm = DensityMatrixSimulator.simulate(&qc);
        let p = dm.probabilities();
        // |111⟩ = index 7
        assert!(approx(p[7], 1.0), "P(111) = {}", p[7]);
    }
}

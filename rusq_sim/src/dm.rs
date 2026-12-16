use ndarray::Array2;
use num_complex::Complex64;
use rusq_core::{Gate, QuantumCircuit};
use std::f64::consts::FRAC_1_SQRT_2;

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
        Gate::X(t) => apply_sq(dm, t.0, gate_x()),
        Gate::Y(t) => apply_sq(dm, t.0, gate_y()),
        Gate::Z(t) => apply_sq(dm, t.0, gate_z()),
        Gate::H(t) => apply_sq(dm, t.0, gate_h()),

        Gate::S(t) => apply_sq(dm, t.0, gate_phase(std::f64::consts::FRAC_PI_2)),
        Gate::Sdg(t) => apply_sq(dm, t.0, gate_phase(-std::f64::consts::FRAC_PI_2)),
        Gate::T(t) => apply_sq(dm, t.0, gate_phase(std::f64::consts::FRAC_PI_4)),
        Gate::Tdg(t) => apply_sq(dm, t.0, gate_phase(-std::f64::consts::FRAC_PI_4)),

        Gate::RX(t, theta) => apply_sq(dm, t.0, gate_rx(theta.to_f64())),
        Gate::RY(t, theta) => apply_sq(dm, t.0, gate_ry(theta.to_f64())),
        Gate::RZ(t, theta) => apply_sq(dm, t.0, gate_rz(theta.to_f64())),

        Gate::CX(c, t) => apply_cx_dm(dm, c.0, t.0),
        Gate::CZ(c, t) => apply_cz_dm(dm, c.0, t.0),
        Gate::CP(c, t, expr) => apply_cp_dm(dm, c.0, t.0, expr.to_f64()),
        Gate::SWAP(a, b) => apply_swap_dm(dm, a.0, b.0),
        Gate::CCX(c1, c2, t) => apply_ccx_dm(dm, c1.0, c2.0, t.0),

        Gate::Reset(q) => reset_dm(dm, q.0),
        Gate::Barrier(_) => {}

        // Exact Kraus noise channels
        Gate::DepolarizingNoise(t, p) => apply_depolarizing(dm, t.0, *p),
        Gate::BitFlip(t, p) => apply_bit_flip(dm, t.0, *p),
        Gate::PhaseFlip(t, p) => apply_phase_flip(dm, t.0, *p),
        Gate::AmplitudeDamping(t, p) => apply_amplitude_damping_dm(dm, t.0, *p),
        Gate::PhaseDamping(t, p) => apply_phase_damping_dm(dm, t.0, *p),

        Gate::Measure(..) | Gate::If { .. } => unreachable!("handled in run()"),
    }
}

// ─── Single-Qubit Gate Application ───────────────────────────────────────
//
// ρ → U_q ρ U_q†
//
// Left multiply:  for each column j, pair rows where bit `qubit` = 0 and 1.
// Right multiply: for each row i, pair columns where bit `qubit` = 0 and 1.

fn apply_sq(dm: &mut DensityMatrix, qubit: usize, u: [[Complex64; 2]; 2]) {
    let dim = 1 << dm.num_qubits;

    // Left: ρ ← U ⊗_q ρ  (apply U to row index)
    for j in 0..dim {
        for i in 0..dim {
            if (i >> qubit) & 1 == 0 {
                let i1 = i | (1 << qubit);
                let v0 = dm.data[[i, j]];
                let v1 = dm.data[[i1, j]];
                dm.data[[i, j]] = u[0][0] * v0 + u[0][1] * v1;
                dm.data[[i1, j]] = u[1][0] * v0 + u[1][1] * v1;
            }
        }
    }

    // Right: ρ ← ρ U† (apply U† to column index)
    // (ρ U†)_{i,j} = Σ_k ρ_{i,k} U†_{k,j} = Σ_k ρ_{i,k} U_{j,k}*
    // For j with bit_q=0: result = ρ[i,j]*U[0][0]* + ρ[i,j1]*U[0][1]*
    // For j1 with bit_q=1: result = ρ[i,j]*U[1][0]* + ρ[i,j1]*U[1][1]*
    for i in 0..dim {
        for j in 0..dim {
            if (j >> qubit) & 1 == 0 {
                let j1 = j | (1 << qubit);
                let v0 = dm.data[[i, j]];
                let v1 = dm.data[[i, j1]];
                dm.data[[i, j]] = u[0][0].conj() * v0 + u[0][1].conj() * v1;
                dm.data[[i, j1]] = u[1][0].conj() * v0 + u[1][1].conj() * v1;
            }
        }
    }
}

// ─── Kraus Channel Application ────────────────────────────────────────────
//
// ρ → Σ_k K_k ρ K_k†
//
// For single-qubit Kraus operators acting on qubit `q` in an n-qubit space,
// each K_k is a 2×2 matrix embedded as K_k ⊗ I_{rest}.

fn apply_kraus1(dm: &mut DensityMatrix, qubit: usize, kraus: &[[[Complex64; 2]; 2]]) {
    let dim = 1 << dm.num_qubits;
    let mut out = Array2::<Complex64>::zeros((dim, dim));

    for k in kraus {
        // Compute K ρ K†: start with a fresh copy of dm.data
        let mut tmp = dm.data.clone();

        // Left: tmp ← K tmp (act on row index)
        for j in 0..dim {
            for i in 0..dim {
                if (i >> qubit) & 1 == 0 {
                    let i1 = i | (1 << qubit);
                    let v0 = tmp[[i, j]];
                    let v1 = tmp[[i1, j]];
                    tmp[[i, j]] = k[0][0] * v0 + k[0][1] * v1;
                    tmp[[i1, j]] = k[1][0] * v0 + k[1][1] * v1;
                }
            }
        }

        // Right: tmp ← tmp K† (act on column index)
        // (tmp K†)_{i,j} = Σ_k tmp_{i,k} K†_{k,j} = Σ_k tmp_{i,k} K_{j,k}*
        // For j with bit_q=0: result = tmp[i,j]*K[0][0]* + tmp[i,j1]*K[0][1]*
        // For j1 with bit_q=1: result = tmp[i,j]*K[1][0]* + tmp[i,j1]*K[1][1]*
        for i in 0..dim {
            for j in 0..dim {
                if (j >> qubit) & 1 == 0 {
                    let j1 = j | (1 << qubit);
                    let v0 = tmp[[i, j]];
                    let v1 = tmp[[i, j1]];
                    tmp[[i, j]] = k[0][0].conj() * v0 + k[0][1].conj() * v1;
                    tmp[[i, j1]] = k[1][0].conj() * v0 + k[1][1].conj() * v1;
                }
            }
        }

        out += &tmp;
    }

    dm.data = out;
}

// ─── Two- and Three-Qubit Gate Kernels ────────────────────────────────────
//
// These manipulate rows and columns directly using the same index-bit tricks
// as the statevector kernels, but applied to both row and column indices.

fn permute_index(idx: usize, qa: usize, qb: usize) -> usize {
    let bit_a = (idx >> qa) & 1;
    let bit_b = (idx >> qb) & 1;
    let cleared = idx & !(1 << qa) & !(1 << qb);
    cleared | (bit_b << qa) | (bit_a << qb)
}

fn apply_cx_dm(dm: &mut DensityMatrix, ctrl: usize, tgt: usize) {
    apply_controlled_perm(dm, ctrl, tgt, |t_idx, qubit| t_idx ^ (1 << qubit));
}

fn apply_cz_dm(dm: &mut DensityMatrix, ctrl: usize, tgt: usize) {
    let dim = 1 << dm.num_qubits;
    for i in 0..dim {
        for j in 0..dim {
            let sign_i = if (i >> ctrl) & 1 == 1 && (i >> tgt) & 1 == 1 {
                -1.0
            } else {
                1.0
            };
            let sign_j = if (j >> ctrl) & 1 == 1 && (j >> tgt) & 1 == 1 {
                -1.0
            } else {
                1.0
            };
            dm.data[[i, j]] *= sign_i * sign_j;
        }
    }
}

fn apply_cp_dm(dm: &mut DensityMatrix, ctrl: usize, tgt: usize, theta: f64) {
    let dim = 1 << dm.num_qubits;
    let phase = Complex64::from_polar(1.0, theta);
    for i in 0..dim {
        for j in 0..dim {
            let ph_i = if (i >> ctrl) & 1 == 1 && (i >> tgt) & 1 == 1 {
                phase
            } else {
                Complex64::new(1.0, 0.0)
            };
            let ph_j = if (j >> ctrl) & 1 == 1 && (j >> tgt) & 1 == 1 {
                phase.conj()
            } else {
                Complex64::new(1.0, 0.0)
            };
            dm.data[[i, j]] *= ph_i * ph_j;
        }
    }
}

fn apply_swap_dm(dm: &mut DensityMatrix, qa: usize, qb: usize) {
    let dim = 1 << dm.num_qubits;
    let mut out = Array2::<Complex64>::zeros((dim, dim));
    for i in 0..dim {
        for j in 0..dim {
            out[[permute_index(i, qa, qb), permute_index(j, qa, qb)]] = dm.data[[i, j]];
        }
    }
    dm.data = out;
}

fn apply_ccx_dm(dm: &mut DensityMatrix, c1: usize, c2: usize, tgt: usize) {
    let dim = 1 << dm.num_qubits;
    let ccx_map = |idx: usize| -> usize {
        if (idx >> c1) & 1 == 1 && (idx >> c2) & 1 == 1 {
            idx ^ (1 << tgt)
        } else {
            idx
        }
    };
    let mut out = Array2::<Complex64>::zeros((dim, dim));
    for i in 0..dim {
        for j in 0..dim {
            out[[ccx_map(i), ccx_map(j)]] = dm.data[[i, j]];
        }
    }
    dm.data = out;
}

// Controlled permutation helper for CX-like gates.
fn apply_controlled_perm<F>(dm: &mut DensityMatrix, ctrl: usize, tgt: usize, flip: F)
where
    F: Fn(usize, usize) -> usize,
{
    let dim = 1 << dm.num_qubits;
    let map = |idx: usize| -> usize {
        if (idx >> ctrl) & 1 == 1 {
            flip(idx, tgt)
        } else {
            idx
        }
    };
    let mut out = Array2::<Complex64>::zeros((dim, dim));
    for i in 0..dim {
        for j in 0..dim {
            out[[map(i), map(j)]] = dm.data[[i, j]];
        }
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

// ─── Unitary Matrices ─────────────────────────────────────────────────────

fn gate_x() -> [[Complex64; 2]; 2] {
    [[c(0.0, 0.0), c(1.0, 0.0)], [c(1.0, 0.0), c(0.0, 0.0)]]
}
fn gate_y() -> [[Complex64; 2]; 2] {
    [[c(0.0, 0.0), c(0.0, -1.0)], [c(0.0, 1.0), c(0.0, 0.0)]]
}
fn gate_z() -> [[Complex64; 2]; 2] {
    [[c(1.0, 0.0), c(0.0, 0.0)], [c(0.0, 0.0), c(-1.0, 0.0)]]
}
fn gate_h() -> [[Complex64; 2]; 2] {
    let s = FRAC_1_SQRT_2;
    [[c(s, 0.0), c(s, 0.0)], [c(s, 0.0), c(-s, 0.0)]]
}
fn gate_phase(theta: f64) -> [[Complex64; 2]; 2] {
    let e = Complex64::from_polar(1.0, theta);
    [[c(1.0, 0.0), c(0.0, 0.0)], [c(0.0, 0.0), e]]
}
fn gate_rx(theta: f64) -> [[Complex64; 2]; 2] {
    let cos = Complex64::new((theta / 2.0).cos(), 0.0);
    let sin = Complex64::new(0.0, -(theta / 2.0).sin());
    [[cos, sin], [sin, cos]]
}
fn gate_ry(theta: f64) -> [[Complex64; 2]; 2] {
    let cos = Complex64::new((theta / 2.0).cos(), 0.0);
    let sin = Complex64::new((theta / 2.0).sin(), 0.0);
    [[cos, -sin], [sin, cos]]
}
fn gate_rz(theta: f64) -> [[Complex64; 2]; 2] {
    let ep = Complex64::from_polar(1.0, theta / 2.0);
    let em = Complex64::from_polar(1.0, -theta / 2.0);
    [[em, c(0.0, 0.0)], [c(0.0, 0.0), ep]]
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

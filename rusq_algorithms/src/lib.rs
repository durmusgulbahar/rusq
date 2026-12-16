use rusq_core::{Parameter, QuantumCircuit};
use std::f64::consts::PI;

// ─── QFT ──────────────────────────────────────────────────────────────────

/// Quantum Fourier Transform on `n` qubits.
///
/// Uses the same little-endian convention as the rest of Rusq (qubit 0 is the
/// least-significant bit), so for a basis state |x⟩:
///
/// QFT|x⟩ = 1/√N · Σ_k e^{2πi·xk/N} |k⟩,  N = 2ⁿ.
///
/// Gate count: n Hadamards + n(n-1)/2 CP gates + ⌊n/2⌋ SWAPs.
///
/// # Example
/// ```
/// use rusq_algorithms::qft;
/// let circuit = qft(3);
/// assert_eq!(circuit.num_qubits, 3);
/// ```
pub fn qft(n: usize) -> QuantumCircuit {
    assert!(n >= 1, "QFT requires at least 1 qubit");
    let mut qc = QuantumCircuit::new();
    qc.add_register("q", n);

    // Start from the most-significant qubit
    for i in (0..n).rev() {
        qc.h(i);
        for j in (0..i).rev() {
            qc.cp(j, i, PI / (1_u64 << (i - j)) as f64);
        }
    }

    // Bit reversal
    for i in 0..n / 2 {
        qc.swap(i, n - 1 - i);
    }

    qc
}

/// Inverse QFT (QFT†) on `n` qubits: the gates of [`qft`] in reverse order
/// with negated angles.
pub fn inverse_qft(n: usize) -> QuantumCircuit {
    assert!(n >= 1, "Inverse QFT requires at least 1 qubit");
    let mut qc = QuantumCircuit::new();
    qc.add_register("q", n);

    for i in 0..n / 2 {
        qc.swap(i, n - 1 - i);
    }

    for i in 0..n {
        for j in 0..i {
            qc.cp(j, i, -PI / (1_u64 << (i - j)) as f64);
        }
        qc.h(i);
    }

    qc
}

// ─── Grover's Search ──────────────────────────────────────────────────────

/// Build a phase-flip oracle that marks basis state `target` with a −1 phase.
///
/// Works for 1, 2, or 3 qubits. For larger systems, decompose with ancilla
/// qubits or a custom multi-controlled-Z.
pub fn grover_oracle(n_qubits: usize, target: usize) -> QuantumCircuit {
    assert!(
        (1..=3).contains(&n_qubits),
        "grover_oracle: supports 1–3 qubits (n={n_qubits} requires ancilla, not yet implemented)"
    );
    assert!(
        target < (1 << n_qubits),
        "grover_oracle: target {target} does not fit in {n_qubits} qubits"
    );
    let mut qc = QuantumCircuit::new();
    qc.add_register("q", n_qubits);

    // Flip qubits where target bit is 0 so the all-|1⟩ state maps to |target⟩
    for i in 0..n_qubits {
        if (target >> i) & 1 == 0 {
            qc.x(i);
        }
    }

    // Multi-controlled phase flip on |11…1⟩
    mcz(&mut qc, n_qubits);

    // Undo flips
    for i in 0..n_qubits {
        if (target >> i) & 1 == 0 {
            qc.x(i);
        }
    }

    qc
}

/// Grover's search circuit: initialise, then apply oracle + diffusion `iterations` times.
///
/// Use [`optimal_iterations`] to compute the theoretically best iteration count.
///
/// # Example
/// ```
/// use rusq_algorithms::{grover, optimal_iterations};
/// // Search for |101⟩ = 5 in a 3-qubit space
/// let iters = optimal_iterations(3);
/// let circuit = grover(3, 5, iters);
/// ```
pub fn grover(n_qubits: usize, target: usize, iterations: usize) -> QuantumCircuit {
    assert!(
        (1..=3).contains(&n_qubits),
        "grover: supports 1–3 qubits (n={n_qubits} requires ancilla, not yet implemented)"
    );
    let oracle = grover_oracle(n_qubits, target);
    let diffusion = grover_diffusion(n_qubits);

    let mut qc = QuantumCircuit::new();
    qc.add_register("q", n_qubits);

    // Equal superposition
    for i in 0..n_qubits {
        qc.h(i);
    }

    for _ in 0..iterations {
        qc.compose(&oracle);
        qc.compose(&diffusion);
    }

    qc
}

/// Optimal Grover iterations for `n_qubits` with a single solution.
///
/// After k iterations the success probability is sin²((2k+1)θ) with
/// θ = asin(1/√N); it is maximal at k = ⌊π / (4θ)⌋.
/// (The common shortcut round(π/4·√N) is wrong for small N, e.g. N = 4.)
pub fn optimal_iterations(n_qubits: usize) -> usize {
    let n = (1_usize << n_qubits) as f64;
    let theta = (1.0 / n.sqrt()).asin();
    (PI / (4.0 * theta)).floor() as usize
}

/// Grover diffusion operator: 2|ψ⟩⟨ψ| − I
fn grover_diffusion(n: usize) -> QuantumCircuit {
    let mut qc = QuantumCircuit::new();
    qc.add_register("q", n);

    for i in 0..n {
        qc.h(i);
    }
    for i in 0..n {
        qc.x(i);
    }
    mcz(&mut qc, n);
    for i in 0..n {
        qc.x(i);
    }
    for i in 0..n {
        qc.h(i);
    }

    qc
}

/// Multi-controlled Z gate for 1–3 qubits.
/// For n=3 uses H·CCX·H decomposition (CCZ = H₂·CCX·H₂).
fn mcz(qc: &mut QuantumCircuit, n: usize) {
    match n {
        1 => qc.z(0),
        2 => qc.cz(0, 1),
        3 => {
            qc.h(2);
            qc.ccx(0, 1, 2);
            qc.h(2);
        }
        _ => panic!("mcz: n={n} requires ancilla (not yet supported)"),
    }
}

// ─── QAOA – MaxCut ────────────────────────────────────────────────────────

/// QAOA circuit for the MaxCut problem with `p` layers.
///
/// Returns a **parameterized** circuit. Parameters are named `gamma_0..gamma_{p-1}`
/// (problem unitary angles) and `beta_0..beta_{p-1}` (mixer unitary angles).
/// Call `circuit.bind(&params)` with a concrete angle map before simulation.
///
/// # Circuit structure (per layer)
/// - Problem unitary U_C(γ): for each edge (i,j) — CNOT(i,j) · RZ(γ, j) · CNOT(i,j)
///   (implements e^{−iγ Z_i Z_j / 2})
/// - Mixer unitary U_B(β): RX(β) on every qubit
///
/// # Example
/// ```
/// use rusq_algorithms::qaoa_maxcut;
/// use std::collections::HashMap;
///
/// let edges = vec![(0, 1), (1, 2), (2, 0)];
/// let circuit = qaoa_maxcut(&edges, 3, 1);
///
/// let mut params = HashMap::new();
/// params.insert("gamma_0", 0.5_f64);
/// params.insert("beta_0",  0.3_f64);
/// let bound = circuit.bind(&params).unwrap();
/// assert_eq!(bound.parameters().len(), 0);
/// ```
pub fn qaoa_maxcut(edges: &[(usize, usize)], n_qubits: usize, p_layers: usize) -> QuantumCircuit {
    assert!(p_layers >= 1, "QAOA requires at least 1 layer");

    let gammas: Vec<Parameter> = (0..p_layers)
        .map(|i| Parameter::new(&format!("gamma_{i}")))
        .collect();
    let betas: Vec<Parameter> = (0..p_layers)
        .map(|i| Parameter::new(&format!("beta_{i}")))
        .collect();

    let mut qc = QuantumCircuit::new();
    qc.add_register("q", n_qubits);

    // Initial state: uniform superposition |+⟩^⊗n
    for i in 0..n_qubits {
        qc.h(i);
    }

    for layer in 0..p_layers {
        // ── Problem unitary U_C(γ) ─────────────────────────────────────
        // ZZ interaction: e^{−iγ Z_i Z_j / 2} via CNOT · RZ(γ) · CNOT
        for &(i, j) in edges {
            qc.cx(i, j);
            qc.rz(j, gammas[layer].clone());
            qc.cx(i, j);
        }

        // ── Mixer unitary U_B(β) ───────────────────────────────────────
        for i in 0..n_qubits {
            qc.rx(i, betas[layer].clone());
        }
    }

    qc
}

// ─── Unit Tests ───────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

    // ── QFT ─────────────────────────────────────────────────────────────

    #[test]
    fn test_qft_gate_count_1() {
        // 1 qubit: just H
        let qc = qft(1);
        assert_eq!(qc.num_qubits, 1);
        assert_eq!(qc.instructions.len(), 1); // H only
    }

    #[test]
    fn test_qft_gate_count_2() {
        // 2 qubits: H + CP + H + SWAP
        let qc = qft(2);
        assert_eq!(qc.num_qubits, 2);
        // H(0), CP(1,0), H(1), SWAP(0,1) = 4 gates
        assert_eq!(qc.instructions.len(), 4);
    }

    #[test]
    fn test_qft_gate_count_3() {
        // H(0) + CP(1,0) + CP(2,0) + H(1) + CP(2,1) + H(2) + SWAP(0,2) = 7
        let qc = qft(3);
        assert_eq!(qc.instructions.len(), 7);
    }

    #[test]
    fn test_inverse_qft_same_gate_count() {
        for n in 1..=4 {
            assert_eq!(qft(n).instructions.len(), inverse_qft(n).instructions.len());
        }
    }

    #[test]
    fn test_qft_has_no_unbound_params() {
        assert!(qft(4).parameters().is_empty());
    }

    // ── Grover ──────────────────────────────────────────────────────────

    #[test]
    fn test_optimal_iterations() {
        assert_eq!(optimal_iterations(1), 1);
        // N = 4: θ = π/6, one iteration gives sin²(π/2) = 1 exactly
        assert_eq!(optimal_iterations(2), 1);
        assert_eq!(optimal_iterations(3), 2);
    }

    /// The chosen k is the first peak of sin²((2k+1)θ): no smaller k and not the
    /// next one does better. (Much later k can come closer to 1 by periodicity.)
    #[test]
    fn test_optimal_iterations_maximise_success() {
        for n in 1..=12 {
            let theta = (1.0 / ((1_usize << n) as f64).sqrt()).asin();
            let success = |k: usize| ((2 * k + 1) as f64 * theta).sin().powi(2);
            let best = optimal_iterations(n);
            for k in 0..=best + 1 {
                assert!(
                    success(best) >= success(k) - 1e-12,
                    "n={n}: k={k} beats k={best}"
                );
            }
        }
    }

    #[test]
    fn test_grover_oracle_structure() {
        // Oracle for |10⟩ = 2 on 2 qubits:
        // X(0) [flip bit 0 since bit 0 of 2 is 0], CZ(0,1), X(0)
        let oracle = grover_oracle(2, 2); // target = 0b10
        assert_eq!(oracle.num_qubits, 2);
        // 3 gates: X(0), CZ(0,1), X(0)
        assert_eq!(oracle.instructions.len(), 3);
    }

    #[test]
    fn test_grover_circuit_structure() {
        let n = 2;
        let iters = optimal_iterations(n);
        let qc = grover(n, 3, iters); // search for |11⟩ = 3
        // H⊗2 + iters × (oracle_len + diffusion_len)
        assert_eq!(qc.num_qubits, n);
        // Just verify it compiles and has instructions
        assert!(!qc.instructions.is_empty());
    }

    // ── QAOA ────────────────────────────────────────────────────────────

    #[test]
    fn test_qaoa_parameter_names() {
        let edges = vec![(0, 1), (1, 2)];
        let qc = qaoa_maxcut(&edges, 3, 2);
        let params = qc.parameters();
        // 2 layers × 2 types = 4 parameters
        assert_eq!(params.len(), 4);
        let names: Vec<&str> = params.iter().map(|p| p.name.as_str()).collect();
        assert!(names.contains(&"gamma_0"));
        assert!(names.contains(&"gamma_1"));
        assert!(names.contains(&"beta_0"));
        assert!(names.contains(&"beta_1"));
    }

    #[test]
    fn test_qaoa_bind_and_no_unbound_params() {
        let edges = vec![(0, 1)];
        let qc = qaoa_maxcut(&edges, 2, 1);
        let mut map = HashMap::new();
        map.insert("gamma_0", 0.5_f64);
        map.insert("beta_0", 0.3_f64);
        let bound = qc.bind(&map).unwrap();
        assert!(bound.parameters().is_empty());
    }

    #[test]
    fn test_qaoa_qubit_count() {
        let edges = vec![(0, 1), (1, 2), (2, 0)];
        let qc = qaoa_maxcut(&edges, 3, 1);
        assert_eq!(qc.num_qubits, 3);
    }

    #[test]
    fn test_qaoa_structure_per_layer() {
        // Triangle graph, p=1:
        // H⊗3 (3) + 3 edges × (CX+RZ+CX) (9) + RX⊗3 (3) = 15 gates
        let edges = vec![(0, 1), (1, 2), (2, 0)];
        let qc = qaoa_maxcut(&edges, 3, 1);
        assert_eq!(qc.instructions.len(), 15);
    }
}

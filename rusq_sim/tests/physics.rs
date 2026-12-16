//! Physics checks for both simulators.
//!
//! 1. Exact expectations for single operations (reset, damping, measurement).
//! 2. Cross-check: the statevector simulator's shot statistics must match the
//!    density-matrix simulator's exact probabilities on the same circuit.

use rusq_core::QuantumCircuit;
use rusq_sim::{DensityMatrixSimulator, StatevectorSimulator};

const SHOTS: usize = 20_000;
/// ~6 standard deviations for p = 0.5 at 20k shots.
const TOL: f64 = 0.025;

fn circuit(n: usize) -> QuantumCircuit {
    let mut qc = QuantumCircuit::new();
    qc.add_register("q", n);
    qc
}

/// P(outcome) for each final-measurement bit string, from SV shots.
/// Only the trailing `meas` bits (added by `measure_all`) are kept.
fn sv_distribution(qc: &QuantumCircuit) -> Vec<f64> {
    let n = qc.num_qubits;
    let mut measured = qc.clone();
    measured.measure_all();
    let result = StatevectorSimulator.run(&measured, SHOTS);
    let mut probs = vec![0.0; 1 << n];
    for (bits, count) in &result.counts {
        let tail = &bits[bits.len() - n..];
        // meas[i] is character i  →  basis index bit i
        let idx = tail
            .chars()
            .enumerate()
            .fold(0, |acc, (i, ch)| acc | (((ch == '1') as usize) << i));
        probs[idx] += *count as f64 / SHOTS as f64;
    }
    probs
}

fn assert_close(sv: &[f64], dm: &[f64], label: &str) {
    for (k, (a, b)) in sv.iter().zip(dm).enumerate() {
        assert!(
            (a - b).abs() < TOL,
            "{label}: P({k}) statevector={a:.4} density-matrix={b:.4}\nsv={sv:?}\ndm={dm:?}"
        );
    }
}

fn cross_check(qc: &QuantumCircuit, label: &str) {
    let dm = DensityMatrixSimulator.simulate(qc);
    let trace: f64 = dm.probabilities().iter().sum();
    assert!((trace - 1.0).abs() < 1e-9, "{label}: trace = {trace}");
    assert_close(&sv_distribution(qc), &dm.probabilities(), label);
}

// ─── Reset ────────────────────────────────────────────────────────────────

#[test]
fn sv_reset_of_minus_state_gives_zero_state() {
    // |−⟩ → reset → |0⟩ → H → |+⟩ : 50/50
    let mut qc = circuit(1);
    qc.h(0);
    qc.z(0);
    qc.reset(0);
    qc.h(0);
    let p = sv_distribution(&qc);
    assert!((p[1] - 0.5).abs() < TOL, "P(1) = {}", p[1]);
}

#[test]
fn sv_reset_destroys_entanglement() {
    // Bell, reset q0 → q1 is maximally mixed, so H on q1 gives 50/50
    let mut qc = circuit(2);
    qc.h(0);
    qc.cx(0, 1);
    qc.reset(0);
    qc.h(1);
    let p = sv_distribution(&qc);
    assert!((p[0b10] - 0.5).abs() < TOL, "P(q1=1) = {}", p[0b10]);
}

#[test]
fn dm_reset_keeps_trace_and_gives_zero() {
    let mut qc = circuit(1);
    qc.h(0);
    qc.reset(0);
    let p = DensityMatrixSimulator.simulate(&qc).probabilities();
    assert!((p[0] - 1.0).abs() < 1e-12 && p[1].abs() < 1e-12, "{p:?}");
}

#[test]
fn dm_reset_of_entangled_qubit_leaves_partner_mixed() {
    let mut qc = circuit(2);
    qc.h(0);
    qc.cx(0, 1);
    qc.reset(0);
    let dm = DensityMatrixSimulator.simulate(&qc);
    let p = dm.probabilities();
    assert!(
        (p[0b00] - 0.5).abs() < 1e-12 && (p[0b10] - 0.5).abs() < 1e-12,
        "{p:?}"
    );
    assert!(
        (dm.purity() - 0.5).abs() < 1e-12,
        "purity = {}",
        dm.purity()
    );
}

// ─── Amplitude damping ────────────────────────────────────────────────────

#[test]
fn sv_full_amplitude_damping_gives_zero_state() {
    // |−⟩ with p = 1 always decays to |0⟩ → H → 50/50
    let mut qc = circuit(1);
    qc.h(0);
    qc.z(0);
    qc.amplitude_damping(0, 1.0);
    qc.h(0);
    let p = sv_distribution(&qc);
    assert!((p[1] - 0.5).abs() < TOL, "P(1) = {}", p[1]);
}

// ─── Measurement in the density-matrix simulator ──────────────────────────

#[test]
fn dm_measurement_of_bell_state_is_a_mixture() {
    let mut qc = circuit(2);
    qc.add_classical_register("c", 1);
    qc.h(0);
    qc.cx(0, 1);
    qc.measure(0, 0);
    let dm = DensityMatrixSimulator.simulate(&qc);
    let p = dm.probabilities();
    assert!(
        (p[0b00] - 0.5).abs() < 1e-12 && (p[0b11] - 0.5).abs() < 1e-12,
        "{p:?}"
    );
    // Measurement removes the coherence between |00⟩ and |11⟩
    assert!(dm.data[[0b00, 0b11]].norm() < 1e-12);
}

#[test]
fn dm_feed_forward_uses_the_measured_outcome() {
    // Measure |+⟩, flip back if 1 → always |0⟩ (a "reset by feed-forward")
    let mut qc = circuit(1);
    qc.add_classical_register("c", 1);
    qc.h(0);
    qc.measure(0, 0);
    let mut fix = QuantumCircuit::new();
    fix.x(0);
    qc.if_true(0, fix);
    let p = DensityMatrixSimulator.simulate(&qc).probabilities();
    assert!((p[0] - 1.0).abs() < 1e-12, "{p:?}");
}

// ─── RZ convention ────────────────────────────────────────────────────────

#[test]
fn sv_rz_is_the_standard_rotation() {
    // RZ(θ) = diag(e^{-iθ/2}, e^{iθ/2})
    let theta: f64 = 0.7;
    let mut qc = circuit(1);
    qc.rz(0, theta);
    let s = StatevectorSimulator.run_statevector(&qc);
    let want = num_complex::Complex64::from_polar(1.0, -theta / 2.0);
    assert!((s[0] - want).norm() < 1e-12, "amp = {}", s[0]);
}

// ─── Cross-checks: statevector shots vs. exact density matrix ────────────

#[test]
fn cross_check_unitary_circuit() {
    let mut qc = circuit(3);
    qc.h(0);
    qc.ry(1, 0.9);
    qc.cx(0, 2);
    qc.rx(2, 1.3);
    qc.cp(1, 2, 0.4);
    qc.rz(0, 0.3);
    qc.h(0);
    qc.ccx(0, 1, 2);
    qc.swap(0, 1);
    qc.cz(1, 2);
    qc.t(2);
    qc.sdg(1);
    qc.h(1);
    cross_check(&qc, "unitary");
}

#[test]
fn cross_check_noise_channels() {
    let mut qc = circuit(2);
    qc.h(0);
    qc.cx(0, 1);
    qc.depolarizing(0, 0.3);
    qc.bit_flip(1, 0.2);
    qc.phase_flip(0, 0.25);
    qc.amplitude_damping(1, 0.4);
    qc.phase_damping(0, 0.35);
    qc.h(0);
    qc.ry(1, 0.6);
    cross_check(&qc, "noise");
}

#[test]
fn cross_check_amplitude_damping_on_entangled_state() {
    let mut qc = circuit(2);
    qc.h(0);
    qc.cx(0, 1);
    qc.amplitude_damping(0, 0.6);
    qc.h(0);
    qc.h(1);
    cross_check(&qc, "AD entangled");
}

#[test]
fn cross_check_reset_mid_circuit() {
    let mut qc = circuit(2);
    qc.h(0);
    qc.cx(0, 1);
    qc.ry(0, 0.8);
    qc.reset(0);
    qc.h(0);
    qc.cx(0, 1);
    cross_check(&qc, "reset");
}

#[test]
fn cross_check_mid_circuit_measurement_and_feed_forward() {
    // Teleport-like pattern: measure q0, conditionally correct q1
    let mut qc = circuit(2);
    qc.add_classical_register("c", 1);
    qc.ry(0, 1.1);
    qc.cx(0, 1);
    qc.h(0);
    qc.measure(0, 0);
    let mut fix = QuantumCircuit::new();
    fix.z(1);
    fix.x(0);
    qc.if_true(0, fix);
    qc.h(1);
    cross_check(&qc, "feed-forward");
}

#[test]
fn cross_check_repetition_code_round() {
    // 3 data + 2 ancilla, noisy, syndrome extraction + correction
    let mut qc = QuantumCircuit::new();
    let d = qc.add_register("data", 3);
    let a = qc.add_register("anc", 2);
    let s = qc.add_classical_register("syn", 2);
    for q in 0..3 {
        qc.bit_flip(d + q, 0.2);
    }
    qc.cx(d, a);
    qc.cx(d + 1, a);
    qc.cx(d + 1, a + 1);
    qc.cx(d + 2, a + 1);
    qc.measure(a, s);
    qc.measure(a + 1, s + 1);
    qc.reset(a);
    qc.reset(a + 1);
    let fix = |q: usize| {
        let mut c = QuantumCircuit::new();
        c.x(q);
        c
    };
    let mut s0_only = QuantumCircuit::new();
    s0_only.if_eq(s + 1, false, fix(d));
    qc.if_true(s, s0_only);
    let mut both = QuantumCircuit::new();
    both.if_true(s + 1, fix(d + 1));
    qc.if_true(s, both);
    let mut s1_only = QuantumCircuit::new();
    s1_only.if_true(s + 1, fix(d + 2));
    qc.if_eq(s, false, s1_only);
    cross_check(&qc, "repetition code");
}

// ─── Fast path (terminal measurements only) ───────────────────────────────

#[test]
fn terminal_measurement_fast_path_matches_exact_probabilities() {
    let mut qc = circuit(3);
    qc.h(0);
    qc.ry(1, 1.2);
    qc.cx(0, 2);
    qc.cp(1, 2, 0.9);
    qc.h(2);
    // Measure in a scrambled order into a separate register
    let c = qc.add_classical_register("c", 3);
    qc.measure(2, c);
    qc.measure(0, c + 1);
    qc.measure(1, c + 2);
    let exact = DensityMatrixSimulator.simulate(&qc).probabilities();
    let result = StatevectorSimulator.run(&qc, SHOTS);
    for (idx, p) in exact.iter().enumerate() {
        let bit = |q: usize| if (idx >> q) & 1 == 1 { '1' } else { '0' };
        let key: String = [bit(2), bit(0), bit(1)].iter().collect();
        let got = result.probability(&key);
        assert!((got - p).abs() < TOL, "P({key}) = {got}, exact {p}");
    }
}

#[test]
fn same_qubit_measured_twice_gives_identical_bits() {
    let mut qc = circuit(1);
    let c = qc.add_classical_register("c", 2);
    qc.h(0);
    qc.measure(0, c);
    qc.measure(0, c + 1);
    let result = StatevectorSimulator.run(&qc, 2_000);
    assert_eq!(result.probability("01") + result.probability("10"), 0.0);
}

// ─── Invalid circuits fail with a clear message ──────────────────────────

#[test]
#[should_panic(expected = "invalid circuit: Qubit index 3 out of bounds")]
fn statevector_rejects_out_of_range_qubit() {
    let mut qc = circuit(1);
    qc.x(3);
    StatevectorSimulator.run(&qc, 1);
}

#[test]
#[should_panic(expected = "invalid circuit: Classical bit index 7 out of bounds")]
fn statevector_rejects_missing_classical_bit() {
    let mut qc = circuit(1);
    qc.add_classical_register("c", 1);
    qc.measure(0, 7);
    StatevectorSimulator.run(&qc, 1);
}

#[test]
#[should_panic(expected = "invalid circuit: Invalid noise probability 1.5")]
fn density_matrix_rejects_bad_probability() {
    let mut qc = circuit(1);
    qc.depolarizing(0, 1.5);
    DensityMatrixSimulator.simulate(&qc);
}

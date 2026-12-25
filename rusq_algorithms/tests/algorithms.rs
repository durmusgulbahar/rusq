//! Algorithm circuits checked against their mathematical definitions.

use num_complex::Complex64;
use rusq_algorithms::{grover, grover_oracle, inverse_qft, optimal_iterations, qft};
use rusq_core::QuantumCircuit;
use rusq_sim::StatevectorSimulator;
use std::f64::consts::PI;

/// Statevector after preparing basis state |x⟩ (qubit 0 = LSB) and applying `op`.
fn apply_to_basis(n: usize, x: usize, op: &QuantumCircuit) -> Vec<Complex64> {
    let mut qc = QuantumCircuit::new();
    qc.add_register("q", n);
    for b in 0..n {
        if (x >> b) & 1 == 1 {
            qc.x(b);
        }
    }
    qc.compose(op);
    StatevectorSimulator.run_statevector(&qc).unwrap().to_vec()
}

/// QFT|x⟩ = 1/√N Σ_k e^{2πi·xk/N} |k⟩, sign = +1; inverse uses sign = −1.
fn assert_is_dft(op: &QuantumCircuit, n: usize, sign: f64) {
    let dim = 1 << n;
    for x in 0..dim {
        let state = apply_to_basis(n, x, op);
        for (k, amp) in state.iter().enumerate() {
            let phase = sign * 2.0 * PI * (x * k) as f64 / dim as f64;
            let want = Complex64::from_polar(1.0 / (dim as f64).sqrt(), phase);
            assert!(
                (amp - want).norm() < 1e-10,
                "n={n} x={x} k={k}: got {amp}, want {want}"
            );
        }
    }
}

#[test]
fn qft_matches_dft_on_little_endian_index() {
    for n in 1..=5 {
        assert_is_dft(&qft(n), n, 1.0);
    }
}

#[test]
fn inverse_qft_matches_inverse_dft() {
    for n in 1..=5 {
        assert_is_dft(&inverse_qft(n), n, -1.0);
    }
}

#[test]
fn grover_finds_every_target() {
    // n = 1 is excluded: with N = 2 Grover cannot amplify (always 50/50)
    for n in 2..=6 {
        for target in 0..(1 << n) {
            let mut qc = grover(n, target, optimal_iterations(n));
            qc.measure_all();
            let result = StatevectorSimulator.run(&qc, 4_000).unwrap();
            let (best, _) = result.most_probable().unwrap();
            let want: String = (0..n)
                .map(|b| if (target >> b) & 1 == 1 { '1' } else { '0' })
                .collect();
            assert_eq!(
                best, want,
                "n={n} target={target} counts={:?}",
                result.counts
            );
        }
    }
}

#[test]
fn large_qft_has_the_smallest_angles() {
    // 2^-69 π and smaller: once this overflowed an integer.
    let mut angles: Vec<f64> = qft(70)
        .instructions
        .iter()
        .flat_map(|g| g.angles().into_iter().map(|a| a.to_f64()))
        .collect();
    angles.sort_by(f64::total_cmp);
    assert_eq!(angles[0], std::f64::consts::PI / 2_f64.powi(69));
    let undo = inverse_qft(70);
    let first = undo.instructions.iter().flat_map(|g| g.angles());
    assert_eq!(
        first.map(|a| a.to_f64()).fold(f64::MIN, f64::max),
        -angles[0]
    );
    assert_eq!(optimal_iterations(20), 804);
}

#[test]
#[should_panic(expected = "target 9 does not fit in 2 qubits")]
fn grover_rejects_target_that_does_not_fit() {
    grover_oracle(2, 9);
}

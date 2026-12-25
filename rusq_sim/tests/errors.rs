//! What the simulators cannot run is an error, never a panic or an abort.

use rusq_core::{Gate, Parameter, QuantumCircuit, RusqError, VirtualBit, VirtualQubit};
use rusq_sim::{DensityMatrix, DensityMatrixSimulator, StatevectorSimulator};

fn circuit(qubits: usize, bits: usize) -> QuantumCircuit {
    let mut qc = QuantumCircuit::new();
    qc.add_register("q", qubits);
    qc.add_classical_register("c", bits);
    qc
}

/// The errors of all three ways to run a circuit.
fn errors(qc: &QuantumCircuit) -> [RusqError; 3] {
    [
        StatevectorSimulator.run(qc, 10).unwrap_err(),
        StatevectorSimulator.run_statevector(qc).unwrap_err(),
        DensityMatrixSimulator.simulate(qc).unwrap_err(),
    ]
}

#[test]
fn invalid_circuits() {
    type Build<'a> = &'a dyn Fn(&mut QuantumCircuit);
    let cases: [(Build, &str); 9] = [
        (
            &|c| c.x(3),
            "Qubit index 3 out of bounds (circuit has 2 qubits)",
        ),
        (
            &|c| c.measure(0, 7),
            "Classical bit index 7 out of bounds (circuit has 1 bits)",
        ),
        (
            &|c| c.cx(1, 1),
            "Qubit 1 is used more than once in a single gate",
        ),
        (
            &|c| c.depolarizing(0, 1.5),
            "Invalid noise probability 1.5: must be in [0.0, 1.0]",
        ),
        (
            &|c| c.bit_flip(0, f64::NAN),
            "Invalid noise probability NaN: must be in [0.0, 1.0]",
        ),
        (
            &|c| c.rx(0, f64::NAN),
            "Invalid angle NaN: must be a finite number",
        ),
        (
            &|c| c.controlled(&[0], Gate::Reset(VirtualQubit(1))),
            "'reset' is not a unitary gate",
        ),
        (
            &|c| c.crx(0, 1, Parameter::new("theta") * 2.0),
            "Unbound parameter 'theta': call circuit.bind() before simulation",
        ),
        (
            &|c| {
                let mut body = c.clone();
                body.rz(1, Parameter::new("phi"));
                c.if_true(0, body);
            },
            "Unbound parameter 'phi': call circuit.bind() before simulation",
        ),
    ];
    for (build, wanted) in cases {
        let mut qc = circuit(2, 1);
        build(&mut qc);
        for e in errors(&qc) {
            assert_eq!(e.to_string(), wanted);
        }
        // Also where it would never run.
        let mut outer = circuit(2, 1);
        outer.if_true(0, qc);
        for e in errors(&outer) {
            assert_eq!(e.to_string(), wanted);
        }
    }
}

#[test]
fn circuits_that_do_not_fit_into_memory() {
    // The last ones would overflow the number of amplitudes.
    for n in [34, 50, 63, 64, 65, 128, 1 << 40, usize::MAX] {
        for measured in [false, true] {
            let mut qc = circuit(n, 1);
            qc.h(n - 1);
            if measured {
                // Not the last operation: a state for each shot.
                qc.measure(0, 0);
                qc.h(0);
            }
            for e in errors(&qc) {
                assert!(matches!(e, RusqError::TooLarge(_)), "{n}: {e}");
                assert!(e.to_string().contains("RUSQ_MAX_MEMORY_GIB"), "{e}");
            }
        }
        assert!(matches!(
            DensityMatrix::zero_state(n),
            Err(RusqError::TooLarge(_))
        ));
    }
    // 28 qubits: 4 GiB for the state, but the distribution to sample from takes 2 more.
    let e = StatevectorSimulator.run(&circuit(28, 0), 1).unwrap_err();
    assert!(e.to_string().contains("its distribution"), "{e}");
    // 14 qubits: 4 GiB for one density matrix, but it takes three to work.
    let e = DensityMatrixSimulator.simulate(&circuit(14, 0)).err();
    assert!(matches!(e, Some(RusqError::TooLarge(_))));
}

#[test]
fn too_many_classical_bits() {
    let mut qc = circuit(1, 1 << 40);
    qc.measure(0, 0);
    for e in errors(&qc) {
        assert!(matches!(e, RusqError::TooLarge(_)), "{e}");
    }
    // A million bits are fine for a few shots, but not for the strings of 10^6 outcomes.
    let mut qc = circuit(1, 1_000_000);
    for bit in 0..30 {
        qc.h(0);
        qc.measure(0, bit);
    }
    assert_eq!(StatevectorSimulator.run(&qc, 3).unwrap().shots, 3);
    let e = StatevectorSimulator.run(&qc, 1_000_000).err();
    assert!(matches!(e, Some(RusqError::TooLarge(_))));
    let mut inside = circuit(1, 1_000_000);
    inside.if_eq(999_999, false, qc);
    let e = StatevectorSimulator.run(&inside, 1_000_000).err();
    assert!(matches!(e, Some(RusqError::TooLarge(_))));
}

#[test]
fn a_density_matrix_for_each_history() {
    // 2^k histories, all of the same probability.
    let measured = |qubits: usize, k: usize| {
        let mut qc = circuit(qubits, k);
        for bit in 0..k {
            qc.h(0);
            qc.measure(0, bit);
        }
        qc
    };
    let rho = DensityMatrixSimulator.simulate(&measured(1, 12)).unwrap();
    assert!((rho.data[[0, 0]].re - 0.5).abs() < 1e-12);
    assert!((rho.data[[1, 1]].re - 0.5).abs() < 1e-12);
    // 8 qubits: 1 MiB each, 2^40 of them. Found out before the memory is full.
    let e = DensityMatrixSimulator
        .simulate(&measured(8, 40))
        .err()
        .unwrap();
    assert!(
        e.to_string().contains("histories of measurement results"),
        "{e}"
    );
    // 13 qubits: 1 GiB for each matrix. Two histories, and two matrices to work with.
    let e = DensityMatrixSimulator
        .simulate(&measured(13, 1))
        .unwrap_err();
    assert!(e.to_string().contains("with 2 histories"), "{e}");
    // The same bit again and again has only two. Both histories of the first measurement
    // lead to each, so their states add up.
    let mut qc = circuit(8, 1);
    for _ in 0..40 {
        qc.h(0);
        qc.measure(0, 0);
    }
    let rho = DensityMatrixSimulator.simulate(&qc).unwrap();
    assert!((rho.probabilities()[0] - 0.5).abs() < 1e-12);
    assert!((rho.probabilities()[1] - 0.5).abs() < 1e-12);
}

#[test]
fn no_shots_and_no_qubits() {
    let mut qc = circuit(1, 1);
    qc.h(0);
    qc.measure(0, 0);
    let none = StatevectorSimulator.run(&qc, 0).unwrap();
    assert!(none.counts.is_empty());
    qc.h(0); // now with a state for each shot
    assert!(StatevectorSimulator.run(&qc, 0).unwrap().counts.is_empty());
    let empty = QuantumCircuit::new();
    assert_eq!(
        StatevectorSimulator.run_statevector(&empty).unwrap().len(),
        1
    );
    assert_eq!(StatevectorSimulator.run(&empty, 5).unwrap().counts[""], 5);
    assert_eq!(
        DensityMatrixSimulator.simulate(&empty).unwrap().data.len(),
        1
    );
}

#[test]
fn every_shot_starts_from_zero() {
    // The threads use their state and bits again for the next shot.
    let mut qc = circuit(2, 2);
    qc.measure(1, 1);
    qc.x(1);
    let mut body = circuit(2, 2);
    body.x(0);
    body.instructions
        .push(Gate::Measure(VirtualQubit(0), VirtualBit(0)));
    qc.if_true(1, body);
    let result = StatevectorSimulator.run(&qc, 5_000).unwrap();
    assert_eq!(result.counts.len(), 1);
    assert_eq!(result.counts["00"], 5_000);

    // The second bit is set only where the first is 1.
    let mut body = circuit(2, 2);
    body.measure(1, 1);
    let mut qc = circuit(2, 2);
    qc.x(1);
    qc.h(0);
    qc.measure(0, 0);
    qc.if_true(0, body);
    let result = StatevectorSimulator.run(&qc, 5_000).unwrap();
    assert_eq!(result.counts["00"] + result.counts["11"], 5_000);
}

//! Circuits go to the qubits where they most likely succeed, and never to broken ones.

use rand::rngs::StdRng;
use rand::seq::SliceRandom;
use rand::{Rng, SeedableRng};
use rusq_core::{Gate, QuantumCircuit, RusqError};
use rusq_sim::StatevectorSimulator;
use rusq_transpile::{CouplingMap, Device, ErrorRates, TwoQubitGate, for_device};
use std::collections::BTreeSet;

fn circuit(qubits: usize) -> QuantumCircuit {
    let mut qc = QuantumCircuit::new();
    qc.add_register("q", qubits);
    qc
}

/// A device with errors at random; each connection is broken with this probability.
fn device(coupling_map: CouplingMap, broken: f64, rng: &mut StdRng) -> Device {
    let n = coupling_map.num_qubits;
    let mut errors = ErrorRates::default();
    for a in 0..n {
        errors.one_qubit.insert(a, rng.gen_range(1e-4..5e-3));
        errors.readout.insert(a, rng.gen_range(1e-3..0.1));
        for b in coupling_map.neighbors(a).into_iter().filter(|b| a < *b) {
            // Broken: missing, an error of 1, or not a number.
            let error = match rng.gen_bool(broken) {
                true => [None, Some(1.0), Some(f64::NAN)][rng.gen_range(0..3)],
                false => Some(rng.gen_range(1e-3..0.05)),
            };
            errors.two_qubit.extend(error.map(|e| ((a, b), e)));
        }
    }
    Device {
        errors: Some(errors),
        ..Device::new(coupling_map, TwoQubitGate::Cz)
    }
}

/// All ways to put `k` qubits on `n` places.
fn layouts(k: usize, n: usize) -> Vec<Vec<usize>> {
    (0..k).fold(vec![vec![]], |all, _| {
        let longer = |l: Vec<usize>| {
            let free = (0..n).filter(|p| !l.contains(p)).collect::<Vec<_>>();
            free.into_iter().map(move |p| [l.clone(), vec![p]].concat())
        };
        all.into_iter().flat_map(longer).collect()
    })
}

fn pairs(gates: &[Gate]) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    for gate in gates {
        match (gate, &gate.qubits()[..]) {
            (Gate::If { then_branch, .. }, _) => out.extend(pairs(then_branch)),
            (Gate::Barrier(_), _) => {}
            (_, &[a, b]) => out.push((a.min(b), a.max(b))),
            _ => {}
        }
    }
    out
}

/// None of all layouts is better.
#[test]
fn the_best_of_all_layouts() {
    let mut rng = StdRng::seed_from_u64(1);
    let maps = [
        CouplingMap::grid(2, 3),
        CouplingMap::ring(6),
        CouplingMap::linear(6),
        CouplingMap::fully_connected(5),
    ];
    for round in 0..40 {
        let device = device(maps[round % 4].clone(), 0.0, &mut rng);
        let errors = device.errors.as_ref().unwrap();
        // Gates along a line, so that no swaps are needed; some qubits only have one gate.
        let mut qc = circuit(4);
        qc.add_classical_register("c", 4);
        let mut names = [0, 1, 2, 3];
        names.shuffle(&mut rng);
        for _ in 0..rng.gen_range(1..8) {
            let k = rng.gen_range(0..3);
            qc.cx(names[k], names[k + 1]);
            qc.rx(names[rng.gen_range(0..4)], 0.3);
        }
        for q in 0..rng.gen_range(1..5) {
            qc.measure(q, q);
        }
        let success = |layout: Option<&[usize]>| {
            let out = for_device(&qc, &device, layout).unwrap();
            if let Some(layout) = layout {
                assert_eq!(out.initial_layout, layout);
            }
            // Also idle qubits have a place of their own.
            for layout in [&out.initial_layout, &out.final_layout] {
                assert_eq!(BTreeSet::from_iter(layout).len(), 4, "{layout:?}");
            }
            let gates = pairs(&out.circuit.instructions).len();
            (errors.success(&out.circuit), gates, out.initial_layout)
        };
        let (ours, gates, initial_layout) = success(None);
        // The layout is where the circuit is.
        let (again, ..) = success(Some(&initial_layout));
        assert!((again - ours).abs() < 1e-12, "{again} {ours}");
        for layout in layouts(4, device.coupling_map.num_qubits) {
            let (theirs, num, _) = success(Some(&layout));
            assert!(num >= gates);
            // (More gates on better connections can be better, but the router looks for few.)
            assert!(num > gates || theirs <= ours * (1.0 + 1e-12), "{layout:?}");
        }
    }
}

/// The circuit does the same on the new places, and the layouts are right.
#[test]
fn the_same_state_on_connections_that_work() {
    let mut rng = StdRng::seed_from_u64(2);
    for round in 0..60 {
        let map = [CouplingMap::grid(3, 3), CouplingMap::ring(9)][round % 2].clone();
        let mut device = device(map, 0.1, &mut rng);
        let broken_qubit = rng.gen_range(0..9);
        let errors = device.errors.as_mut().unwrap();
        match round % 3 {
            0 => errors.one_qubit.insert(broken_qubit, 1.0),
            _ => errors.one_qubit.remove(&broken_qubit),
        };
        let mut qc = circuit(5);
        for _ in 0..12 {
            let a = rng.gen_range(0..5);
            qc.u(a, rng.gen_range(0.3..3.0), 0.4, rng.gen_range(0.3..3.0));
            qc.cp(a, (a + rng.gen_range(1..5)) % 5, rng.gen_range(0.3..3.0));
            if rng.gen_bool(0.1) {
                qc.swap(a, (a + 1) % 5);
            }
        }
        let layout = [None, Some(vec![4, 1, 0, 3, 5])][round / 2 % 2].clone();
        let out = match for_device(&qc, &device, layout.as_deref()) {
            Ok(out) => out,
            // Too many connections are broken.
            Err(RusqError::InvalidLayout(_) | RusqError::NotConnected(..)) => continue,
            Err(e) => panic!("{e}"),
        };
        if let Some(layout) = layout {
            assert_eq!(out.initial_layout, layout);
        }
        let errors = device.errors.as_ref().unwrap();
        for (a, b) in pairs(&out.circuit.instructions) {
            assert!(device.coupling_map.is_connected(a, b));
            assert!(errors.two_qubit[&(a, b)] < 1.0);
            assert!(a != broken_qubit && b != broken_qubit);
        }
        let state = |qc| StatevectorSimulator.run_statevector(qc).unwrap();
        let (a, b) = (state(&qc), state(&out.circuit));
        let at = &out.final_layout;
        let on_device = |i: usize| (0..5).map(|q| (i >> q & 1) << at[q]).sum::<usize>();
        let overlap = (0..32).map(|i| a[i].conj() * b[on_device(i)]);
        let overlap = overlap.fold(Default::default(), |x: num_complex::Complex64, y| x + y);
        assert!((overlap.norm() - 1.0).abs() < 1e-10, "{overlap}");
    }
}

/// With swaps no result is the best for sure. The sum here was 13.1; with the worst of the
/// compared routes instead of the best it is 15.3.
#[test]
fn few_errors_with_swaps() {
    let mut rng = StdRng::seed_from_u64(4);
    let mut loss = 0.0;
    for _ in 0..30 {
        let device = device(CouplingMap::grid(3, 3), 0.1, &mut rng);
        let mut qc = circuit(6);
        for _ in 0..12 {
            let a = rng.gen_range(0..6);
            qc.u(a, rng.gen_range(0.3..3.0), 0.4, 0.5);
            qc.cx(a, (a + rng.gen_range(1..6)) % 6);
        }
        if let Ok(out) = for_device(&qc, &device, None) {
            loss -= device.errors.unwrap().success(&out.circuit).ln();
        }
    }
    assert!(loss < 14.0, "{loss}");
}

#[test]
fn success_of_a_circuit() {
    let errors = ErrorRates {
        one_qubit: [(0, 0.1), (1, 0.2)].into(),
        readout: [(0, 0.3)].into(),
        two_qubit: [((0, 1), 0.4)].into(),
    };
    let mut qc = circuit(3);
    qc.add_classical_register("c", 1);
    qc.rz(2, 0.5);
    qc.sx(0);
    qc.x(1);
    qc.x(1);
    qc.barrier_qubits(vec![1, 2]);
    qc.cz(1, 0);
    qc.measure(0, 0);
    let mut body = circuit(2);
    body.cz(0, 1);
    qc.if_true(0, body);
    let expected = 0.9 * 0.8 * 0.8 * 0.6 * 0.7 * 0.6;
    assert!((errors.success(&qc) - expected).abs() < 1e-12);
    assert_eq!(errors.success(&circuit(2)), 1.0);
    // Nothing is known about qubit 2.
    qc.x(2);
    assert!(errors.success(&qc) < 1e-8);
}

#[test]
fn too_many_broken_connections() {
    let mut rng = StdRng::seed_from_u64(3);
    let mut device = device(CouplingMap::linear(4), 0.0, &mut rng);
    let errors = device.errors.as_mut().unwrap();
    errors.two_qubit.insert((1, 2), 1.0);
    let mut qc = circuit(3);
    qc.cx(0, 1);
    qc.cx(1, 2);
    let error = for_device(&qc, &device, None).unwrap_err();
    assert!(matches!(error, RusqError::InvalidLayout(_)), "{error}");
    let error = for_device(&qc, &device, Some(&[0, 1, 2])).unwrap_err();
    assert!(matches!(error, RusqError::NotConnected(1, 2)), "{error}");
    device.errors = None;
    assert!(for_device(&qc, &device, None).is_ok());
}

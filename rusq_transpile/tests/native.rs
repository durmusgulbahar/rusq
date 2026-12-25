//! The translation into the gates of a device keeps what a circuit does.

use num_complex::Complex64;
use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rusq_core::{Gate, ParameterExpr, QuantumCircuit, RusqError, VirtualQubit};
use rusq_sim::{DensityMatrixSimulator, StatevectorSimulator};
use rusq_transpile::{CouplingMap, Device, NativeGates, TranspilerPass, TwoQubitGate, for_device};
use std::collections::HashMap;
use std::f64::consts::{FRAC_PI_2, PI, TAU};

const BOTH: [TwoQubitGate; 2] = [TwoQubitGate::Cz, TwoQubitGate::Cx];

fn circuit(qubits: usize, bits: usize) -> QuantumCircuit {
    let mut qc = QuantumCircuit::new();
    qc.add_register("q", qubits);
    if bits > 0 {
        qc.add_classical_register("c", bits);
    }
    qc
}

fn native(qc: &QuantumCircuit, two_qubit: TwoQubitGate) -> QuantumCircuit {
    let out = NativeGates { two_qubit }.run(qc.clone()).unwrap();
    assert_native(&out.instructions, two_qubit);
    out
}

fn assert_native(gates: &[Gate], two_qubit: TwoQubitGate) {
    for gate in gates {
        match (gate, two_qubit) {
            (Gate::RZ(_, ParameterExpr::Literal(v)), _) => {
                assert!(v.abs() <= PI + 1e-12 && *v != 0.0, "{gate:?}")
            }
            (Gate::RZ(..) | Gate::SX(_) | Gate::X(_), _) => {}
            (Gate::CZ(..), TwoQubitGate::Cz) | (Gate::CX(..), TwoQubitGate::Cx) => {}
            (Gate::If { then_branch, .. }, _) => assert_native(then_branch, two_qubit),
            _ => assert!(!gate.is_unitary(), "{gate:?}"),
        }
    }
}

fn count(qc: &QuantumCircuit, name: &str) -> usize {
    qc.count_ops().get(name).copied().unwrap_or(0)
}

/// Gates that lead to a state in which every amplitude is different.
fn scramble(qc: &mut QuantumCircuit, rng: &mut StdRng) {
    let n = qc.num_qubits;
    for _ in 0..2 {
        for q in 0..n {
            let [a, b, c] = std::array::from_fn(|_| rng.gen_range(-PI..PI));
            qc.u(q, a, b, c);
        }
        for q in 1..n {
            qc.cx(q - 1, q);
        }
    }
}

fn state(qc: &QuantumCircuit) -> Vec<Complex64> {
    StatevectorSimulator.run_statevector(qc).unwrap().to_vec()
}

/// How far two states are from each other, if one can have another global phase.
fn distance(a: &[Complex64], b: &[Complex64]) -> f64 {
    let overlap: Complex64 = a.iter().zip(b).map(|(x, y)| x.conj() * y).sum();
    let phase = overlap / overlap.norm();
    let far = a.iter().zip(b).map(|(x, y)| (x * phase - y).norm_sqr());
    far.sum::<f64>().sqrt()
}

fn q(i: usize) -> VirtualQubit {
    VirtualQubit(i)
}

/// Every gate on one or two qubits, on the qubits 0 and 1.
fn gates(a: ParameterExpr, b: ParameterExpr, c: ParameterExpr) -> Vec<Gate> {
    vec![
        Gate::I(q(0)),
        Gate::H(q(0)),
        Gate::X(q(0)),
        Gate::Y(q(0)),
        Gate::Z(q(0)),
        Gate::S(q(0)),
        Gate::Sdg(q(0)),
        Gate::T(q(0)),
        Gate::Tdg(q(0)),
        Gate::SX(q(0)),
        Gate::SXdg(q(0)),
        Gate::P(q(0), a.clone()),
        Gate::RX(q(0), a.clone()),
        Gate::RY(q(0), a.clone()),
        Gate::RZ(q(0), a.clone()),
        Gate::U(q(0), a.clone(), b, c),
        Gate::CX(q(0), q(1)),
        Gate::CZ(q(1), q(0)),
        Gate::CP(q(0), q(1), a.clone()),
        Gate::SWAP(q(0), q(1)),
        Gate::RXX(q(0), q(1), a.clone()),
        Gate::RYY(q(0), q(1), a.clone()),
        Gate::RZZ(q(0), q(1), a),
        Gate::ECR(q(0), q(1)),
    ]
}

#[test]
fn every_gate_with_controls_and_idle_qubits() {
    let mut rng = StdRng::seed_from_u64(1);
    let special = [
        0.0,
        FRAC_PI_2,
        -FRAC_PI_2,
        PI,
        -PI,
        TAU,
        3.0 * PI,
        1e-7,
        1e-9,
        1e-13,
        PI - 1e-9,
    ];
    for round in 0..special.len() + 4 {
        let mut angle = || match special.get(round) {
            Some(v) if rng.gen_bool(0.7) => *v,
            _ => rng.gen_range(-7.0..7.0),
        };
        let literal = ParameterExpr::Literal;
        let list = gates(literal(angle()), literal(angle()), literal(angle()));
        for (gate, controls, idle) in list.iter().flat_map(|g| {
            let sizes = (0..5).flat_map(|c| (0..3).map(move |i| (c, i)));
            sizes.map(move |(c, i)| (g, c, i))
        }) {
            let mut qc = circuit(2 + controls + idle, 0);
            scramble(&mut qc, &mut rng);
            let before = qc.instructions.len();
            qc.controlled(&(2..2 + controls).collect::<Vec<_>>(), gate.clone());
            for two_qubit in BOTH {
                let mut alone = qc.clone();
                alone.instructions.drain(..before);
                let mut translated = qc.clone();
                translated.instructions.truncate(before);
                translated.compose(&native(&alone, two_qubit));
                let d = distance(&state(&qc), &state(&translated));
                assert!(d < 1e-10, "{controls} controls, {idle} idle, {gate:?}: {d}");
            }
        }
    }
}

/// The same for the gates that a translation of a whole circuit merges.
#[test]
fn random_circuits() {
    let mut rng = StdRng::seed_from_u64(2);
    for _ in 0..300 {
        let n = rng.gen_range(2..6);
        let mut qc = circuit(n, 0);
        for _ in 0..rng.gen_range(1..40) {
            qc.add_gate(random_gate(n, &mut rng));
        }
        for two_qubit in BOTH {
            let d = distance(&state(&qc), &state(&native(&qc, two_qubit)));
            assert!(d < 1e-10, "{d}: {:?}", qc.instructions);
        }
    }
}

/// One of `gates` on any of `n` qubits, with up to two controls.
fn random_gate(n: usize, rng: &mut StdRng) -> Gate {
    let mut angle = || match rng.gen_bool(0.5) {
        true => {
            // Also a little beside of the special angles.
            let beside = [0.0, 0.0, 1e-9, -1e-6][rng.gen_range(0..4)];
            ParameterExpr::Literal(FRAC_PI_2 * rng.gen_range(-4..5) as f64 + beside)
        }
        false => ParameterExpr::Literal(rng.gen_range(-7.0..7.0)),
    };
    let list = gates(angle(), angle(), angle());
    let gate = &list[rng.gen_range(0..list.len())];
    let mut order: Vec<usize> = (0..n).collect();
    for i in (1..n).rev() {
        order.swap(i, rng.gen_range(0..i + 1));
    }
    let controls = rng.gen_range(0..3);
    let moved = gate.map(&|q| VirtualQubit(order[q.0]), &|e| {
        Ok::<_, RusqError>(e.clone())
    });
    let controls = order[2..].iter().take(controls);
    Gate::controlled(controls.map(|c| q(*c)).collect(), moved.unwrap())
}

/// Parameters stay symbols, and the values can be put in before or after.
#[test]
fn parameters() {
    let mut rng = StdRng::seed_from_u64(3);
    let symbols = ["a", "b", "c"].map(rusq_core::Parameter::new);
    let [a, b, c] = symbols.map(ParameterExpr::Param);
    let list = gates(a.clone() * 2.0 - b.clone(), b, c / 3.0 + 0.5);
    for gate in list.iter().filter(|g| !g.angles().is_empty()) {
        for controls in 0..4 {
            for two_qubit in BOTH {
                let mut qc = circuit(2 + controls, 0);
                scramble(&mut qc, &mut rng);
                qc.controlled(&(2..2 + controls).collect::<Vec<_>>(), gate.clone());
                qc.h(0);
                let translated = native(&qc, two_qubit);
                assert_eq!(translated.parameters().len(), qc.parameters().len());
                let mut value = || rng.gen_range(-7.0..7.0);
                let values = HashMap::from([("a", value()), ("b", value()), ("c", value())]);
                let used: HashMap<&str, f64> = values
                    .into_iter()
                    .filter(|(name, _)| qc.parameters().iter().any(|p| p.name == *name))
                    .collect();
                let qc = qc.bind(&used).unwrap();
                let d = distance(&state(&qc), &state(&translated.bind(&used).unwrap()));
                assert!(d < 1e-10, "{controls} controls, {gate:?}: {d}");
            }
        }
    }
}

#[test]
fn few_gates() {
    let ops = |build: &dyn Fn(&mut QuantumCircuit), two_qubit| {
        let mut qc = circuit(4, 0);
        build(&mut qc);
        let ops = native(&qc, two_qubit).count_ops();
        ["rz", "sx", "x", "cz", "cx"].map(|name| ops.get(name).copied().unwrap_or(0))
    };
    use TwoQubitGate::{Cx, Cz};
    assert_eq!(ops(&|qc| qc.id(0), Cz), [0; 5]);
    assert_eq!(ops(&|qc| qc.x(0), Cz), [0, 0, 1, 0, 0]);
    assert_eq!(ops(&|qc| qc.y(0), Cz), [1, 0, 1, 0, 0]);
    assert_eq!(ops(&|qc| qc.sx(0), Cz), [0, 1, 0, 0, 0]);
    assert_eq!(ops(&|qc| qc.t(0), Cz), [1, 0, 0, 0, 0]);
    assert_eq!(ops(&|qc| qc.h(0), Cz), [2, 1, 0, 0, 0]);
    assert_eq!(ops(&|qc| qc.u(0, 1.0, 2.0, 3.0), Cz), [3, 2, 0, 0, 0]);
    assert_eq!(ops(&|qc| qc.cz(0, 1), Cz), [0, 0, 0, 1, 0]);
    assert_eq!(ops(&|qc| qc.cx(0, 1), Cx), [0, 0, 0, 0, 1]);
    assert_eq!(ops(&|qc| qc.cx(0, 1), Cz), [4, 2, 0, 1, 0]);
    assert_eq!(ops(&|qc| qc.swap(0, 1), Cx), [0, 0, 0, 0, 3]);
    assert_eq!(ops(&|qc| qc.swap(0, 1), Cz)[3], 3);
    assert_eq!(ops(&|qc| qc.rzz(0, 1, 0.3), Cx), [1, 0, 0, 0, 2]);
    assert_eq!(ops(&|qc| qc.cp(0, 1, 0.3), Cx), [3, 0, 0, 0, 2]);
    assert_eq!(ops(&|qc| qc.crz(0, 1, 0.3), Cx), [2, 0, 0, 0, 2]);
    assert_eq!(ops(&|qc| qc.ecr(0, 1), Cx)[4], 1);
    assert_eq!(ops(&|qc| qc.ccx(0, 1, 2), Cx)[4], 6);
    assert_eq!(ops(&|qc| qc.ccz(0, 1, 2), Cx)[4], 6);
    assert_eq!(ops(&|qc| qc.cswap(0, 1, 2), Cx)[4], 7);
    // Gates on both sides of a barrier stay apart.
    for barrier in [vec![], vec![1]] {
        let apart = |qc: &mut QuantumCircuit| {
            qc.cx(0, 1);
            qc.barrier_qubits(barrier.clone());
            qc.cx(0, 1);
        };
        assert_eq!(ops(&apart, Cx)[4], 2);
    }
    // What follows on one qubit becomes one gate.
    let many = |qc: &mut QuantumCircuit| {
        for _ in 0..50 {
            qc.h(0);
            qc.t(0);
            qc.ry(0, 0.1);
        }
    };
    assert_eq!(ops(&many, Cz), [3, 2, 0, 0, 0]);
    let nothing = |qc: &mut QuantumCircuit| {
        qc.h(0);
        qc.cx(0, 1);
        qc.h(1);
        qc.h(1);
        qc.h(0);
        qc.h(0);
    };
    assert_eq!(ops(&nothing, Cx), [2, 1, 0, 0, 1]);
}

#[test]
fn many_controls() {
    let mut rng = StdRng::seed_from_u64(6);
    for controls in 3..9 {
        for idle in [0, 1, 2, controls - 2] {
            for gate in [Gate::X(q(0)), Gate::P(q(0), ParameterExpr::Literal(0.7))] {
                let mut qc = circuit(1 + controls + idle, 0);
                scramble(&mut qc, &mut rng);
                qc.controlled(&(1..1 + controls).collect::<Vec<_>>(), gate);
                let d = distance(&state(&qc), &state(&native(&qc, TwoQubitGate::Cz)));
                assert!(d < 1e-10, "{controls} controls, {idle} idle: {d}");
            }
        }
    }
}

/// With an idle qubit the number of gates grows with the number of controls, not with its
/// square.
#[test]
fn number_of_gates_for_many_controls() {
    let two_qubit_gates = |controls: usize, idle: usize| {
        let mut qc = circuit(controls + 1 + idle, 0);
        qc.mcx(&(0..controls).collect::<Vec<_>>(), controls);
        count(&native(&qc, TwoQubitGate::Cx), "cx")
    };
    for n in 3..60 {
        assert_eq!(two_qubit_gates(n, n - 2), 12 * n - 18, "{n} controls");
        assert!(two_qubit_gates(n, 1) <= 24 * n, "{n} controls");
    }
    let without_idle: Vec<usize> = (3..12).map(|n| two_qubit_gates(n, 0)).collect();
    assert_eq!(without_idle, [24, 62, 162, 274, 470, 654, 946, 1202, 1590]);
}

/// Measurements, resets, noise, barriers and `if` blocks: the average state of all shots.
#[test]
fn circuits_with_measurements() {
    let mut rng = StdRng::seed_from_u64(4);
    for _ in 0..150 {
        let mut qc = circuit(4, 3);
        for _ in 0..25 {
            let (a, b) = (rng.gen_range(0..4), rng.gen_range(0..3));
            match rng.gen_range(0..12) {
                0 => qc.measure(a, b),
                1 => qc.reset(a),
                2 => qc.barrier(),
                3 => qc.barrier_qubits(vec![a]),
                4 => qc.amplitude_damping(a, 0.3),
                5 => {
                    let mut body = circuit(4, 3);
                    for _ in 0..rng.gen_range(1..5) {
                        body.add_gate(random_gate(4, &mut rng));
                    }
                    if rng.gen_bool(0.3) {
                        body.measure(a, (b + 1) % 3);
                        body.sx(a);
                    }
                    qc.if_eq(b, rng.gen_bool(0.5), body);
                }
                _ => qc.add_gate(random_gate(4, &mut rng)),
            }
        }
        for two_qubit in BOTH {
            let simulate = |qc| DensityMatrixSimulator.simulate(qc).unwrap().data;
            let (a, b) = (simulate(&qc), simulate(&native(&qc, two_qubit)));
            let far = (&a - &b).iter().map(|x| x.norm()).fold(0.0, f64::max);
            assert!(far < 1e-9, "{far}: {:?}", qc.instructions);
        }
    }
}

fn devices() -> Vec<CouplingMap> {
    let mut star = CouplingMap::new(6);
    (1..6).for_each(|q| star.add_edge(0, q));
    vec![
        CouplingMap::linear(6),
        CouplingMap::linear(8),
        CouplingMap::ring(7),
        CouplingMap::grid(2, 4),
        CouplingMap::fully_connected(6),
        star,
    ]
}

fn assert_connected(gates: &[Gate], device: &CouplingMap) {
    for gate in gates {
        if let Gate::If { then_branch, .. } = gate {
            assert_connected(then_branch, device);
        } else if gate.is_unitary() && gate.qubits().len() > 1 {
            let [a, b] = gate.qubits()[..] else {
                panic!("{gate:?}");
            };
            assert!(device.is_connected(a, b), "{gate:?}");
        }
    }
}

/// The exact probabilities of the bits, for measurements at the end.
fn distribution(qc: &QuantumCircuit) -> Vec<f64> {
    let mut unitary = qc.clone();
    unitary
        .instructions
        .retain(|g| !matches!(g, Gate::Measure(..)));
    let measured = qc.instructions.iter().filter_map(|g| match g {
        Gate::Measure(q, b) => Some((q.0, b.0)),
        _ => None,
    });
    let measured: Vec<_> = measured.collect();
    let mut out = vec![0.0; 1 << qc.num_bits];
    for (i, amplitude) in state(&unitary).iter().enumerate() {
        let bits: usize = measured.iter().map(|(q, b)| (i >> q & 1) << b).sum();
        out[bits] += amplitude.norm_sqr();
    }
    out
}

#[test]
fn circuits_for_devices() {
    let mut rng = StdRng::seed_from_u64(5);
    for device in devices() {
        for _ in 0..15 {
            let mut qc = circuit(6, 6);
            for _ in 0..rng.gen_range(1..25) {
                qc.add_gate(random_gate(6, &mut rng));
            }
            (0..6).for_each(|q| qc.measure(q, 5 - q));
            for two_qubit in BOTH {
                let out = for_device(&qc, &Device::new(device.clone(), two_qubit), None)
                    .unwrap()
                    .circuit;
                assert_native(&out.instructions, two_qubit);
                assert_connected(&out.instructions, &device);
                assert_eq!((out.num_qubits, out.num_bits), (device.num_qubits, 6));
                let (a, b) = (distribution(&qc), distribution(&out));
                let far = a.iter().zip(&b).map(|(x, y)| (x - y).abs());
                // Some angles are 1e-9 or 1e-6 beside those that need fewer gates.
                assert!(far.fold(0.0, f64::max) < 2e-6);
                // Nothing is left to do.
                let again = for_device(&out, &Device::new(device.clone(), two_qubit), None)
                    .unwrap()
                    .circuit;
                assert_eq!(count(&again, "sx"), count(&out, "sx"));
            }
        }
    }
}

#[test]
fn corrections_after_measurements_on_a_device() {
    // Teleportation of a state to a qubit at the other end of the device.
    let mut qc = circuit(5, 3);
    qc.u(0, 1.1, 0.4, -0.8);
    qc.h(2);
    qc.cx(2, 4);
    qc.cx(0, 2);
    qc.h(0);
    qc.measure(0, 0);
    qc.measure(2, 1);
    for (bit, gate) in [(1, Gate::X(q(4))), (0, Gate::Z(q(4)))] {
        let mut body = circuit(5, 3);
        body.add_gate(gate);
        qc.if_true(bit, body);
    }
    qc.u(4, -1.1, 0.8, -0.4);
    qc.measure(4, 2);
    for device in [CouplingMap::linear(5), CouplingMap::ring(6)] {
        let out = for_device(&qc, &Device::new(device, TwoQubitGate::Cz), None)
            .unwrap()
            .circuit;
        let result = StatevectorSimulator.run(&out, 2_000).unwrap();
        assert!(result.counts.keys().all(|k| k.ends_with('0')), "{result:?}");
        assert_eq!(result.counts.len(), 4);
    }
}

/// A device does not get two-qubit gates for rotations it cannot tell from nothing.
#[test]
fn negligible_rotations() {
    let cz = |angle: f64| {
        let mut qc = circuit(3, 0);
        qc.cp(0, 1, angle);
        qc.rxx(1, 2, FRAC_PI_2 + angle);
        let line = Device::new(CouplingMap::linear(3), TwoQubitGate::Cz);
        let device = for_device(&qc, &line, None).unwrap();
        [
            count(&device.circuit, "cz"),
            count(&native(&qc, TwoQubitGate::Cz), "cz"),
        ]
    };
    assert_eq!(cz(0.0), [1, 1]);
    assert_eq!(cz(1e-7), [1, 4]);
    assert_eq!(cz(-1e-7), [1, 4]);
    assert_eq!(cz(1e-5), [4, 4]);
}

#[test]
fn errors() {
    let line = |n| Device::new(CouplingMap::linear(n), TwoQubitGate::Cz);
    let error = |qc: &QuantumCircuit, device| for_device(qc, &device, None).unwrap_err();
    let mut qc = circuit(3, 0);
    qc.cx(0, 2);
    assert!(matches!(
        error(&qc, line(2)),
        RusqError::TooManyQubits(3, 2)
    ));
    let apart = Device::new(CouplingMap::new(3), TwoQubitGate::Cz);
    assert!(matches!(error(&qc, apart), RusqError::InvalidLayout(_)));
    qc.cx(1, 1);
    assert!(for_device(&qc, &line(3), None).is_err());
    let pass = NativeGates {
        two_qubit: TwoQubitGate::Cz,
    };
    assert!(pass.run(qc).is_err());
}

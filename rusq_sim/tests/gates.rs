//! Every gate against Qiskit's matrix, in both simulators.

use num_complex::Complex64;
use rusq_core::{Gate, IntoParamExpr, ParameterExpr, QuantumCircuit, VirtualQubit};
use rusq_sim::{DensityMatrixSimulator, StatevectorSimulator};
use serde::Deserialize;

#[derive(Deserialize)]
struct Fixture {
    name: String,
    angles: Vec<f64>,
    qubits: usize,
    matrix: Vec<Vec<(f64, f64)>>,
}

fn fixtures() -> Vec<Fixture> {
    serde_json::from_str(include_str!("data/gates.json")).unwrap()
}

/// The gate with this Qiskit name on the qubits `q`, from the builder methods.
fn gate(name: &str, a: &[f64], q: &[usize], num_qubits: usize) -> QuantumCircuit {
    let mut c = QuantumCircuit::new();
    c.add_register("q", num_qubits);
    match name {
        "id" => c.id(q[0]),
        "x" => c.x(q[0]),
        "y" => c.y(q[0]),
        "z" => c.z(q[0]),
        "h" => c.h(q[0]),
        "s" => c.s(q[0]),
        "sdg" => c.sdg(q[0]),
        "t" => c.t(q[0]),
        "tdg" => c.tdg(q[0]),
        "sx" => c.sx(q[0]),
        "sxdg" => c.sxdg(q[0]),
        "p" => c.p(q[0], a[0]),
        "rx" => c.rx(q[0], a[0]),
        "ry" => c.ry(q[0], a[0]),
        "rz" => c.rz(q[0], a[0]),
        "u" => c.u(q[0], a[0], a[1], a[2]),
        "cx" => c.cx(q[0], q[1]),
        "cy" => c.cy(q[0], q[1]),
        "cz" => c.cz(q[0], q[1]),
        "ch" => c.ch(q[0], q[1]),
        "csx" => c.csx(q[0], q[1]),
        "cp" => c.cp(q[0], q[1], a[0]),
        "crx" => c.crx(q[0], q[1], a[0]),
        "cry" => c.cry(q[0], q[1], a[0]),
        "crz" => c.crz(q[0], q[1], a[0]),
        "cu" => c.cu(q[0], q[1], a[0], a[1], a[2]),
        "swap" => c.swap(q[0], q[1]),
        "rxx" => c.rxx(q[0], q[1], a[0]),
        "ryy" => c.ryy(q[0], q[1], a[0]),
        "rzz" => c.rzz(q[0], q[1], a[0]),
        "ecr" => c.ecr(q[0], q[1]),
        "ccx" => c.ccx(q[0], q[1], q[2]),
        "ccz" => c.ccz(q[0], q[1], q[2]),
        "cswap" => c.cswap(q[0], q[1], q[2]),
        "mcx" => c.mcx(&q[..3], q[3]),
        other => panic!("no gate {other}"),
    }
    c
}

fn close(a: Complex64, b: Complex64) -> bool {
    (a - b).norm() < 1e-12
}

/// Orders of the qubits, on more qubits than the gate has.
const PLACES: [[usize; 4]; 4] = [[0, 1, 2, 3], [3, 2, 1, 0], [4, 0, 3, 1], [1, 4, 0, 2]];

#[test]
fn matrices_are_those_of_qiskit() {
    for f in fixtures() {
        for place in PLACES {
            let on = &place[..f.qubits];
            for (input, column) in f.matrix.iter().enumerate() {
                // A gate on all states where the qubits that it does not use are 1.
                let mut c = QuantumCircuit::new();
                c.add_register("q", 5);
                let spread = |index: usize| -> usize {
                    let rest = (0..5).filter(|q| !on.contains(q)).map(|q| 1 << q);
                    let bits = on.iter().enumerate().map(|(k, q)| (index >> k & 1) << q);
                    rest.chain(bits).sum()
                };
                (0..5)
                    .filter(|q| spread(input) >> q & 1 == 1)
                    .for_each(|q| c.x(q));
                c.compose(&gate(&f.name, &f.angles, on, 5));
                let state = StatevectorSimulator.run_statevector(&c).unwrap();
                let mut wanted = vec![Complex64::ZERO; 32];
                for (output, (re, im)) in column.iter().enumerate() {
                    wanted[spread(output)] = Complex64::new(*re, *im);
                }
                for (k, w) in wanted.iter().enumerate() {
                    assert!(close(state[k], *w), "{} on {on:?}, {input}", f.name);
                }
            }
        }
    }
}

/// A state in which no amplitude is 0.
fn prepared(num_qubits: usize) -> QuantumCircuit {
    let mut c = QuantumCircuit::new();
    c.add_register("q", num_qubits);
    for q in 0..num_qubits {
        c.u(q, 0.4 + 0.3 * q as f64, 1.1 * q as f64, 0.2);
    }
    for q in 1..num_qubits {
        c.cx(q - 1, q);
    }
    c
}

#[test]
fn both_simulators_agree() {
    for f in fixtures() {
        let mut c = prepared(5);
        c.compose(&gate(&f.name, &f.angles, &PLACES[2][..f.qubits], 5));
        let state = StatevectorSimulator.run_statevector(&c).unwrap();
        let rho = DensityMatrixSimulator.simulate(&c).unwrap();
        for ((row, column), x) in rho.data.indexed_iter() {
            let wanted = state[row] * state[column].conj();
            assert!(close(*x, wanted), "{} at {row}, {column}", f.name);
        }
    }
}

#[test]
fn inverses_undo_their_gates() {
    for f in fixtures() {
        let c = gate(&f.name, &f.angles, &PLACES[3][..f.qubits], 5);
        let mut both = prepared(5);
        let before = StatevectorSimulator.run_statevector(&both).unwrap();
        both.compose(&c);
        both.compose(&c.inverse().unwrap());
        let after = StatevectorSimulator.run_statevector(&both).unwrap();
        let same = before.iter().zip(&after).all(|(a, b)| close(*a, *b));
        assert!(same, "{}", f.name);
        assert_eq!(c.power(2).unwrap().instructions.len(), 2);
    }
}

#[test]
fn names_are_those_of_qiskit() {
    for f in fixtures() {
        let c = gate(&f.name, &f.angles, &PLACES[0][..f.qubits], 5);
        let wanted = if f.name == "mcx" { "cccx" } else { &f.name };
        assert_eq!(c.instructions[0].name(), wanted);
        let angles: Vec<f64> = c.instructions[0]
            .angles()
            .iter()
            .map(|a| a.to_f64())
            .collect();
        assert_eq!(angles, f.angles[..angles.len()], "{}", f.name);
    }
}

#[test]
fn many_controls() {
    // With 6 controls on 0..6 and all of them 1, the gate acts; else it does not.
    let theta = 0.9;
    let angle = || -> ParameterExpr { theta.into_param_expr() };
    for off in [None, Some(0), Some(3), Some(5)] {
        let mut c = QuantumCircuit::new();
        c.add_register("q", 7);
        (0..6).filter(|q| Some(*q) != off).for_each(|q| c.x(q));
        c.controlled(&[0, 1, 2, 3, 4, 5], Gate::RY(VirtualQubit(6), angle()));
        let state = StatevectorSimulator.run_statevector(&c).unwrap();
        let one: f64 = state.iter().skip(64).map(|x| x.norm_sqr()).sum();
        let wanted = match off {
            None => (theta / 2.0).sin().powi(2),
            Some(_) => 0.0,
        };
        assert!((one - wanted).abs() < 1e-12, "{off:?}: {one}");
    }
}

//! Routing must preserve behaviour and respect the coupling map.

use rusq_core::{Gate, QuantumCircuit, RusqError};
use rusq_sim::StatevectorSimulator;
use rusq_transpile::{BasicSwapRouter, CouplingMap, OptimizationPass, PassManager, TranspilerPass};

const SHOTS: usize = 20_000;
const TOL: f64 = 0.025;

fn route(qc: &QuantumCircuit, cm: CouplingMap) -> QuantumCircuit {
    BasicSwapRouter { coupling_map: cm }
        .run(qc.clone())
        .unwrap()
}

/// Every multi-qubit gate (also inside `if` bodies) must act on connected qubits.
fn assert_respects(gates: &[Gate], cm: &CouplingMap) {
    for g in gates {
        match g {
            Gate::CX(a, b) | Gate::CZ(a, b) | Gate::SWAP(a, b) | Gate::CP(a, b, _) => {
                assert!(cm.is_connected(a.0, b.0), "{g:?} is not on an edge")
            }
            Gate::If { then_branch, .. } => assert_respects(then_branch, cm),
            _ => {}
        }
    }
}

/// Same measurement distribution before and after routing.
fn assert_equivalent(qc: &QuantumCircuit, cm: CouplingMap) {
    let routed = route(qc, cm);
    let a = StatevectorSimulator.run(qc, SHOTS).unwrap();
    let b = StatevectorSimulator.run(&routed, SHOTS).unwrap();
    for key in a.counts.keys().chain(b.counts.keys()) {
        let (pa, pb) = (a.probability(key), b.probability(key));
        assert!(
            (pa - pb).abs() < TOL,
            "P({key}): original {pa}, routed {pb}"
        );
    }
}

#[test]
fn logical_swap_is_applied_once() {
    let mut qc = QuantumCircuit::new();
    qc.add_register("q", 2);
    qc.add_classical_register("c", 2);
    qc.x(0);
    qc.swap(0, 1);
    qc.measure(0, 0);
    qc.measure(1, 1);
    let routed = route(&qc, CouplingMap::fully_connected(2));
    assert_eq!(
        StatevectorSimulator
            .run(&routed, 10)
            .unwrap()
            .probability("01"),
        1.0
    );
}

#[test]
fn controlled_phase_is_routed() {
    let mut qc = QuantumCircuit::new();
    qc.add_register("q", 3);
    qc.cp(0, 2, 1.0);
    let cm = CouplingMap::linear(3);
    let routed = route(&qc, CouplingMap::linear(3));
    assert_respects(&routed.instructions, &cm);
}

#[test]
fn qft_on_linear_chain_is_equivalent_and_legal() {
    let mut qc = QuantumCircuit::new();
    qc.add_register("q", 4);
    qc.x(0);
    qc.h(2);
    qc.compose(&rusq_algorithms::qft(4));
    qc.measure_all();
    let routed = route(&qc, CouplingMap::linear(4));
    assert_respects(&routed.instructions, &CouplingMap::linear(4));
    assert_equivalent(&qc, CouplingMap::linear(4));
}

#[test]
fn entangling_circuit_on_grid_is_equivalent_and_legal() {
    let mut qc = QuantumCircuit::new();
    qc.add_register("q", 4);
    qc.h(0);
    qc.cx(0, 3);
    qc.ry(1, 0.7);
    qc.cz(1, 3);
    qc.swap(0, 2);
    qc.cp(2, 1, 0.5);
    qc.h(3);
    qc.cx(3, 0);
    qc.measure_all();
    let routed = route(&qc, CouplingMap::grid(2, 2));
    assert_respects(&routed.instructions, &CouplingMap::grid(2, 2));
    assert_equivalent(&qc, CouplingMap::grid(2, 2));
}

#[test]
fn spare_physical_qubits_can_be_used_as_a_path() {
    // Physical map 0 — 2 — 1 : virtual 0 and 1 are only linked through qubit 2
    let make_map = || {
        let mut cm = CouplingMap::new(3);
        cm.add_edge(0, 2);
        cm.add_edge(2, 1);
        cm
    };
    let mut qc = QuantumCircuit::new();
    qc.add_register("q", 2);
    qc.h(0);
    qc.cx(0, 1);
    qc.measure_all();
    let routed = route(&qc, make_map());
    assert_eq!(routed.num_qubits, 3);
    assert_respects(&routed.instructions, &make_map());
    assert_equivalent(&qc, make_map());
}

#[test]
fn gates_inside_if_blocks_are_routed_and_layout_is_restored() {
    let mut qc = QuantumCircuit::new();
    qc.add_register("q", 3);
    let c = qc.add_classical_register("c", 1);
    qc.h(0);
    qc.measure(0, c);
    let mut body = QuantumCircuit::new();
    body.x(2);
    body.cx(2, 0);
    qc.if_true(c, body);
    qc.cx(0, 2);
    qc.h(1);
    qc.measure_all();
    let routed = route(&qc, CouplingMap::linear(3));
    assert_respects(&routed.instructions, &CouplingMap::linear(3));
    assert_equivalent(&qc, CouplingMap::linear(3));
}

#[test]
fn circuits_that_cannot_be_routed_are_errors() {
    let circuit = |n: usize| {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", n);
        qc
    };
    let error = |qc: QuantumCircuit, coupling_map: CouplingMap| {
        let mut passes = PassManager::new();
        passes.add_pass(OptimizationPass);
        passes.add_pass(BasicSwapRouter { coupling_map });
        passes.run(qc).unwrap_err()
    };
    let mut twice = circuit(2);
    twice.cx(1, 1);
    let e = error(twice, CouplingMap::linear(2));
    assert!(matches!(e, RusqError::DuplicateQubit(1)), "{e}");

    let e = error(circuit(3), CouplingMap::linear(2));
    assert_eq!(
        e.to_string(),
        "The circuit needs 3 qubits, the device has 2"
    );

    // Two halves without a connection, also inside of an `if`.
    let mut halves = CouplingMap::new(4);
    halves.add_edge(0, 1);
    halves.add_edge(2, 3);
    let mut body = circuit(4);
    body.cx(1, 2);
    let mut qc = circuit(4);
    qc.add_classical_register("c", 1);
    qc.cx(0, 1);
    qc.if_true(0, body);
    let e = error(qc, halves);
    assert!(matches!(e, RusqError::NotConnected(1, 2)), "{e}");
}

#[test]
fn routing_gives_the_same_circuit_every_time() {
    let mut qc = QuantumCircuit::new();
    qc.add_register("q", 25);
    (0..12).for_each(|k| qc.cx(k, 24 - k));
    // A new map each time: with a hash set each would have another order.
    let route = || format!("{:?}", route(&qc, CouplingMap::grid(5, 5)).instructions);
    let first = route();
    assert!((0..10).all(|_| route() == first));
}

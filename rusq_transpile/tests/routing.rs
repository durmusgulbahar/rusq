//! Routing must preserve behaviour and respect the coupling map.

use rusq_core::{Gate, QuantumCircuit};
use rusq_sim::StatevectorSimulator;
use rusq_transpile::{BasicSwapRouter, CouplingMap, TranspilerPass};

const SHOTS: usize = 20_000;
const TOL: f64 = 0.025;

fn route(qc: &QuantumCircuit, cm: CouplingMap) -> QuantumCircuit {
    BasicSwapRouter { coupling_map: cm }.run(qc.clone())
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
    let a = StatevectorSimulator.run(qc, SHOTS);
    let b = StatevectorSimulator.run(&routed, SHOTS);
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
    assert_eq!(StatevectorSimulator.run(&routed, 10).probability("01"), 1.0);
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
#[should_panic(expected = "used more than once")]
fn gate_on_the_same_qubit_twice_is_rejected() {
    let mut qc = QuantumCircuit::new();
    qc.add_register("q", 2);
    qc.cx(1, 1);
    route(&qc, CouplingMap::linear(2));
}

//! 3-qubit bit-flip repetition code, used by `benchmarks/rep3/compare.py`.
//!
//! Usage: `cargo run --release --example rep3 -- <shots>`
//! Prints one JSON line: shots, simulation seconds, logical error, counts.
//! Count keys are "s0s1 r0r1r2" (syndrome, then corrected data).

use rusq_core::QuantumCircuit;
use rusq_sim::StatevectorSimulator;
use std::time::Instant;

/// Rusq depolarizing: X, Y, Z with p/3 each. 0.375 equals Qiskit's p = 0.5.
const P: f64 = 0.375;

fn main() {
    let shots: usize = std::env::args()
        .nth(1)
        .map(|s| s.parse().expect("shots must be a number"))
        .unwrap_or(1000);

    let circuit = repetition_code(P);
    let start = Instant::now();
    let result = StatevectorSimulator.run(&circuit, shots).unwrap();
    let seconds = start.elapsed().as_secs_f64();

    // Bit order: bit[0] is the leftmost character: s0 s1 r0 r1 r2.
    let failed: usize = result
        .counts
        .iter()
        .filter(|(bits, _)| &bits[2..] != "000")
        .map(|(_, &n)| n)
        .sum();

    let counts: Vec<String> = result
        .counts
        .iter()
        .map(|(bits, n)| format!("\"{} {}\": {}", &bits[..2], &bits[2..], n))
        .collect();
    println!(
        "{{\"shots\": {}, \"seconds\": {}, \"logical_error\": {}, \"counts\": {{{}}}}}",
        shots,
        seconds,
        failed as f64 / shots as f64,
        counts.join(", ")
    );
}

/// Qubits: data 0..3, ancilla 3..5. Bits: syndrome 0..2, result 2..5.
fn repetition_code(p: f64) -> QuantumCircuit {
    let mut qc = QuantumCircuit::new();
    qc.add_register("data", 3);
    qc.add_register("ancilla", 2);
    qc.add_classical_register("syndrome", 2);
    qc.add_classical_register("result", 3);

    for d in 0..3 {
        qc.depolarizing(d, p);
    }

    qc.cx(0, 3);
    qc.cx(1, 3);
    qc.measure(3, 0);
    qc.cx(1, 4);
    qc.cx(2, 4);
    qc.measure(4, 1);
    qc.reset(3);
    qc.reset(4);

    // (s0, s1) -> qubit to flip: 10 -> d0, 11 -> d1, 01 -> d2.
    for (s0, s1, target) in [(true, false, 0), (true, true, 1), (false, true, 2)] {
        let mut fix = QuantumCircuit::new();
        fix.x(target);
        let mut inner = QuantumCircuit::new();
        inner.if_eq(1, s1, fix);
        qc.if_eq(0, s0, inner);
    }

    for d in 0..3 {
        qc.measure(d, 2 + d);
    }
    qc
}

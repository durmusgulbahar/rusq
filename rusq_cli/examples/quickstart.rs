//! Build a Bell state, draw it, simulate it, and export it to OpenQASM 3.
//!
//! Run with: `cargo run --example quickstart`

use rusq_core::QuantumCircuit;
use rusq_qasm::{OpenQasm3Generator, QuantumBackend};
use rusq_sim::StatevectorSimulator;

fn main() {
    let mut qc = QuantumCircuit::new();
    let q = qc.add_register("q", 2);
    let c = qc.add_classical_register("c", 2);
    qc.h(q);
    qc.cx(q, q + 1);
    qc.measure(q, c);
    qc.measure(q + 1, c + 1);

    println!("{}", qc.draw());

    let result = StatevectorSimulator.run(&qc, 1000).unwrap();
    let mut counts: Vec<_> = result.counts.iter().collect();
    counts.sort();
    println!("{counts:?}");

    println!("{}", OpenQasm3Generator.generate(&qc).unwrap());
}

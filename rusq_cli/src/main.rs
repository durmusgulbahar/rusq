use rusq_core::QuantumCircuit;
use rusq_qasm::{OpenQasm3Generator, QuantumBackend};

mod optimizer;
mod sim;
mod sim_test;

fn main() {
    
    run_qec_demo();
    // Diğer demoları açmak için yorum satırını kaldırın:
    // run_bell_state_sim();
    // run_optimizer_demo();
    //run_named_register_demo();
}

fn run_qec_demo() {
    sim_test::sim_test();
}

#[allow(dead_code)]
fn run_bell_state_sim() {
    sim::sim();
}

#[allow(dead_code)]
fn run_optimizer_demo() {
    optimizer::optimizer();
}

#[allow(dead_code)]
fn run_named_register_demo() {
    println!("--- Rusq: Named Registers + OpenQASM 3.0 Demo ---\n");

    let mut qc = QuantumCircuit::new();

    let data    = qc.add_register("data",    2);
    let ancilla = qc.add_register("ancilla", 1);
    let meas    = qc.add_classical_register("meas", 1);

    let d0 = data;
    let d1 = data + 1;
    let a0 = ancilla;

    qc.h(d0);
    qc.h(d1);
    qc.barrier();

    // Syndrome extraction (parity check)
    qc.cx(d0, a0);
    qc.cx(d1, a0);
    qc.measure(a0, meas);

    let backend = OpenQasm3Generator;
    match backend.generate(&qc) {
        Ok(code) => println!("{}", code),
        Err(e)   => eprintln!("Error: {}", e),
    }
}

use rusq_core::QuantumCircuit;

fn main() {
    // Bell state
    let mut qc = QuantumCircuit::new();
    let q = qc.add_register("q", 2);
    let c = qc.add_classical_register("c", 2);
    qc.h(q);
    qc.cx(q, q + 1);
    qc.measure(q,     c);
    qc.measure(q + 1, c + 1);
    println!("── Bell state ──────────────────────────");
    println!("{}", qc.draw());

    println!("\n── QFT(3) ──────────────────────────────");
    let qft = rusq_algorithms::qft(3);
    println!("{}", qft.draw());

    println!("\n── Toffoli gate ────────────────────────");
    let mut toff = QuantumCircuit::new();
    toff.add_register("q", 3);
    toff.x(0); toff.x(1);
    toff.ccx(0, 1, 2);
    println!("{}", toff.draw());

    println!("\n── RX rotation ─────────────────────────");
    let mut rot = QuantumCircuit::new();
    rot.add_register("q", 1);
    rot.rx(0, std::f64::consts::FRAC_PI_4);
    println!("{}", rot.draw());
}

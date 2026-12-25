use rusq_core::QuantumCircuit;
use rusq_sim::StatevectorSimulator;

#[allow(dead_code)]
pub fn sim() {
    println!("--- Rusq: Bell State Simulation ---\n");

    // Analytical statevector (no measurements, noise-free)
    let mut qc_sv = QuantumCircuit::new();
    let q = qc_sv.add_register("q", 2);
    qc_sv.h(q);
    qc_sv.cx(q, q + 1);

    let simulator = StatevectorSimulator;
    let sv = simulator.run_statevector(&qc_sv).unwrap();

    println!("Statevector:");
    for (idx, amplitude) in sv.iter().enumerate() {
        if amplitude.norm() > 1e-6 {
            let binary = format!("{:0>width$b}", idx, width = qc_sv.num_qubits());
            let prob = amplitude.norm_sqr();
            println!(
                "|{}> : {:.4}  (Prob: {:.1}%)",
                binary,
                amplitude,
                prob * 100.0
            );
        }
    }

    // Shot-based sampling with measurements
    let mut qc_shots = QuantumCircuit::new();
    let q = qc_shots.add_register("q", 2);
    let c = qc_shots.add_classical_register("c", 2);
    qc_shots.h(q);
    qc_shots.cx(q, q + 1);
    qc_shots.measure(q, c);
    qc_shots.measure(q + 1, c + 1);

    let shots = 1000;
    let result = simulator.run(&qc_shots, shots).unwrap();

    println!("\nMeasurement counts ({} shots):", shots);
    let mut pairs: Vec<_> = result.counts.iter().collect();
    pairs.sort_by_key(|(k, _)| *k);
    for (outcome, count) in &pairs {
        let pct = **count as f64 / shots as f64 * 100.0;
        println!("  |{}> : {:4}  ({:.1}%)", outcome, count, pct);
    }

    if let Some((best, count)) = result.most_probable() {
        println!("\nMost probable: |{}> ({} times)", best, count);
    }
}

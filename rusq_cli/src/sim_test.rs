use rusq_core::QuantumCircuit;
use rusq_sim::StatevectorSimulator;
use std::time::Instant; // Süre ölçümü için gerekli modül
pub fn sim_test() {
    println!("=== Rusq: 3-Qubit Repetition Code QEC Demo ===\n");


    // We choose a physical error rate p=0.375 (derived from Qiskit's depolarizing channel with p=0.5)
    // This is a high error rate to clearly demonstrate the error correction capability of the code.
    //qiskit te eğer error rate 0.5 verirsek  p olasılığı durumu tamamen karışık duruma sokuyor
    //I = 1 - 3p/4, X = Y = Z = p/4. Yani p=0.5 için I = 0.125, X=Y=Z=0.125 oluyor ve bu da tamamen karışık bir durum yaratıyor.
    //ama rusq için durum şu şekilde oluyor  X Y Z hataları için  p/3 olasılık veriyor p = 0.5 için I = 1 - p = 0.5, X=Y=Z=0.1667 oluyor ve bu da hataların etkisini azaltıyor.
    let qiskit_p = 0.5;
    let error_rate = qiskit_p * 0.75; // 0.375
    let shots = 1000000;

    println!("> Noise Model: Depolarizing (p={:.2})", error_rate);
    println!("> Shots: {}\n", shots);

    let circuit = build_repetition_code(error_rate);
    let simulator = StatevectorSimulator;

    println!("> Running simulation...");

    let start_time = Instant::now();

    let result = simulator.run(&circuit, shots);

    // Classical register layout: syndrome[0,1] then result[0,1,2]
    // Success: result bits (positions 2,3,4) are all '0'
    let success_count: usize = result.counts.iter()
        .filter(|(bits, _)| bits.len() == 5 && &bits[2..] == "000")
        .map(|(_, &count)| count)
        .sum();
    let fail_count = shots - success_count;

    let duration = start_time.elapsed();
    
    println!("\n=== SÜRE ÖLÇÜM SONUÇLARI ===");
    // as_secs_f64() ile süreyi küsuratlı saniye cinsinden alıyoruz
    println!("Rust (rusq) net simülasyon süresi: {:.4} saniye", duration.as_secs_f64());


    println!("\n=== RESULTS ===");
    println!("Total shots:             {}", shots);
    println!("Corrected (success):     {}", success_count);
    println!("Failed:                  {}", fail_count);

    let logical_error = fail_count as f64 / shots as f64;
    println!("Physical error rate (p): {:.4}", error_rate);
    println!("Logical error rate (PL): {:.4}", logical_error);

    if logical_error < error_rate {
        println!("\n[SUCCESS] QEC works — logical error < physical error.");
        println!("  (Theory: 3-qubit code reduces p=0.10 to ~3p^2 = 0.030)");
    } else {
        println!("\n[FAIL] Logical error still too high.");
    }

    println!("\nMeasurement counts (top outcomes):");
    let mut pairs: Vec<_> = result.counts.iter().collect();
    pairs.sort_by(|a, b| b.1.cmp(a.1));
    for (outcome, count) in pairs.iter().take(6) {
        let syndrome = &outcome[..2];
        let data     = &outcome[2..];
        let pct = **count as f64 / shots as f64 * 100.0;
        println!("  syndrome={} data={} : {:4}  ({:.1}%)", syndrome, data, count, pct);
    }
}

/// 3-qubit bit-flip repetition code with full syndrome correction.
///
/// Qubit layout:
///   data[0..2]     — logical qubit spread across 3 physical qubits
///   ancilla[0..1]  — syndrome measurement ancillae
///
/// Classical layout:
///   syndrome[0..1] — parity check results  (bits 0,1)
///   result[0..2]   — final data qubit readout (bits 2,3,4)
fn build_repetition_code(p: f64) -> QuantumCircuit {
    let mut qc = QuantumCircuit::new();

    let data     = qc.add_register("data",    3);
    let ancilla  = qc.add_register("ancilla", 2);
    let syndrome = qc.add_classical_register("syndrome", 2);
    let result   = qc.add_classical_register("result",   3);

    let d0 = data;
    let d1 = data + 1;
    let d2 = data + 2;
    let a0 = ancilla;
    let a1 = ancilla + 1;
    let s0 = syndrome;
    let s1 = syndrome + 1;
    let r0 = result;
    let r1 = result + 1;
    let r2 = result + 2;

    // Encoding: logical |0⟩ is already |000⟩

    // Noise injection on all three data qubits
    qc.depolarizing(d0, p);
    qc.depolarizing(d1, p);
    qc.depolarizing(d2, p);
    qc.barrier();

    // Syndrome extraction
    qc.cx(d0, a0);
    qc.cx(d1, a0);
    qc.measure(a0, s0);

    qc.cx(d1, a1);
    qc.cx(d2, a1);
    qc.measure(a1, s1);

    qc.reset(a0);
    qc.reset(a1);

    // Correction logic (feed-forward)
    // Syndrome 10 → error on d0
    let mut fix_d0 = QuantumCircuit::new();
    fix_d0.x(d0);
    let mut when_s1_zero = QuantumCircuit::new();
    when_s1_zero.if_eq(s1, false, fix_d0);
    qc.if_eq(s0, true, when_s1_zero);

    // Syndrome 11 → error on d1
    let mut fix_d1 = QuantumCircuit::new();
    fix_d1.x(d1);
    let mut when_s1_one_a = QuantumCircuit::new();
    when_s1_one_a.if_eq(s1, true, fix_d1);
    qc.if_eq(s0, true, when_s1_one_a);

    // Syndrome 01 → error on d2
    let mut fix_d2 = QuantumCircuit::new();
    fix_d2.x(d2);
    let mut when_s1_one_b = QuantumCircuit::new();
    when_s1_one_b.if_eq(s1, true, fix_d2);
    qc.if_eq(s0, false, when_s1_one_b);

    // Final measurement of data qubits
    qc.measure(d0, r0);
    qc.measure(d1, r1);
    qc.measure(d2, r2);

    qc
}

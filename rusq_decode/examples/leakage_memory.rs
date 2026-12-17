//! Surface code memory with leakage: logical error rates and the cost of tracking it.
//!
//! ```text
//! cargo run --release -p rusq_decode --example leakage_memory [SHOTS] [THREADS]
//! ```
//!
//! Rotated surface code (Z memory, d rounds, uniform circuit noise p = 0.001). After
//! every CX layer each qubit leaks with probability `leak` and each leaked qubit
//! returns with probability `seep`. Measure qubits are reset every round (MR), which
//! clears their leakage; data qubits are not. The decoder is built from the circuit's
//! DEM, which does not know about leakage, as a real decoder would not. Prints a
//! markdown table: logical errors with plain and correlated matching, and the time of
//! sampling alone with and without leakage.
use rusq_decode::{
    matching_from_dem, matching_from_dem_with_correlations, sample_and_count_logical_errors,
};
use rusq_stab::{
    Circuit, DemOptions, Noise, detector_error_model, generate, sample_detectors_parallel,
};
use std::time::Instant;

fn with_leakage(clean: &Circuit, leak: f64, seep: f64) -> Circuit {
    let n = clean.stats().num_qubits;
    let all: Vec<String> = (0..n).map(|q| q.to_string()).collect();
    let extra = format!(
        "I_ERROR[LEAK]({leak}) {0}\nI_ERROR[SEEP]({seep}) {0}",
        all.join(" ")
    );
    let text: Vec<String> = clean
        .to_string()
        .lines()
        .flat_map(|l| {
            let mut v = vec![l.to_string()];
            if l.trim_start().starts_with("CX") {
                v.push(extra.clone());
            }
            v
        })
        .collect();
    Circuit::from_stim_str(&text.join("\n")).unwrap()
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let shots: usize = a.get(1).map_or(200_000, |s| s.parse().unwrap());
    let threads: usize = a.get(2).map_or(8, |s| s.parse().unwrap());
    let opts = DemOptions {
        decompose_errors: true,
        ..DemOptions::default()
    };
    println!(
        "| d | leak | seep | plain errors | correlated errors | sampling s (no leak) | sampling s (leak) |"
    );
    println!("|---|---|---|---|---|---|---|");
    for d in [3u32, 5, 7] {
        let clean = generate(
            "surface_code:rotated_memory_z",
            d,
            d as u64,
            Noise::uniform(0.001),
        )
        .unwrap();
        let dem = detector_error_model(&clean, &opts).unwrap();
        let plain = matching_from_dem(&dem).unwrap();
        let corr = matching_from_dem_with_correlations(&dem).unwrap();
        for (leak, seep) in [
            (0.0, 0.0),
            (1e-4, 0.1),
            (1e-3, 0.1),
            (1e-3, 0.01),
            (3e-3, 0.1),
        ] {
            let c = with_leakage(&clean, leak, seep);
            let e_plain = sample_and_count_logical_errors(&plain, &c, shots, 1, threads).unwrap();
            let e_corr = sample_and_count_logical_errors(&corr, &c, shots, 1, threads).unwrap();
            let t = Instant::now();
            sample_detectors_parallel(&clean, shots, 1, threads).unwrap();
            let t_clean = t.elapsed().as_secs_f64();
            let t = Instant::now();
            sample_detectors_parallel(&c, shots, 1, threads).unwrap();
            let t_leak = t.elapsed().as_secs_f64();
            println!(
                "| {d} | {leak} | {seep} | {e_plain} | {e_corr} | {t_clean:.3} | {t_leak:.3} |"
            );
        }
    }
}

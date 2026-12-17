//! Logical error rate of a circuit with Rusq's DEM, sampler and matching decoder.
//!
//! cargo run --release -p rusq_decode --example logical_error_rate -- circuit.stim [shots] [seed] [threads]

use rusq_decode::{count_logical_errors_parallel, matching_from_dem};
use rusq_stab::{Circuit, DemOptions, detector_error_model, sample_detectors};
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let text = std::fs::read_to_string(&args[1]).expect("circuit file");
    let shots: usize = args.get(2).map_or(100_000, |s| s.parse().unwrap());
    let seed: u64 = args.get(3).map_or(0, |s| s.parse().unwrap());
    let threads: usize = args.get(4).map_or(1, |s| s.parse().unwrap());
    let circuit = Circuit::from_stim_str(&text).unwrap();
    let t = Instant::now();
    let opts = DemOptions {
        decompose_errors: true,
        ..DemOptions::default()
    };
    let dem = detector_error_model(&circuit, &opts).unwrap();
    let mut m = matching_from_dem(&dem).unwrap();
    m.prepare().unwrap();
    let t_dem = t.elapsed();
    let t = Instant::now();
    let samples = sample_detectors(&circuit, shots, seed).unwrap();
    let t_sample = t.elapsed();
    let t = Instant::now();
    let errors = count_logical_errors_parallel(&m, &samples, threads).unwrap();
    let t_decode = t.elapsed();
    println!(
        "errors {errors}/{shots} = {:.6}  (dem {:.3}s, sample {:.3}s, decode {:.3}s = {:.2} us/shot)",
        errors as f64 / shots as f64,
        t_dem.as_secs_f64(),
        t_sample.as_secs_f64(),
        t_decode.as_secs_f64(),
        t_decode.as_secs_f64() * 1e6 / shots as f64
    );
}

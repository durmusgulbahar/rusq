//! Times detection-event sampling: `cargo run --release --example sample_detectors -- circuit.stim SHOTS`.
use rusq_stab::{Circuit, sample_detectors};
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let text = std::fs::read_to_string(&args[1]).expect("circuit file");
    let shots: usize = args[2].parse().expect("shots");
    let c = Circuit::from_stim_str(&text).expect("valid circuit");
    let t0 = Instant::now();
    let s = sample_detectors(&c, shots, 1).expect("sampling");
    let secs = t0.elapsed().as_secs_f64();
    let fired: u64 = (0..s.num_detectors).map(|d| s.detector_count(d)).sum();
    println!("{{\"seconds\": {secs}, \"detection_events\": {fired}}}");
}

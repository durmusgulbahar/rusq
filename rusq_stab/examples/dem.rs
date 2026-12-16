//! Times `detector_error_model` on a `.stim` file and prints the model.
//!
//! cargo run --release -p rusq_stab --example dem -- circuit.stim [repeats] [decompose]

use rusq_stab::{Circuit, DemOptions, detector_error_model};
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let text = std::fs::read_to_string(&args[1]).expect("readable circuit file");
    let repeats: usize = args.get(2).map_or(1, |r| r.parse().unwrap());
    let opts = DemOptions {
        decompose_errors: args.get(3).is_some_and(|a| a == "decompose"),
        ..DemOptions::default()
    };
    let circuit = Circuit::from_stim_str(&text).expect("valid circuit");
    let mut best = f64::INFINITY;
    let mut dem = None;
    for _ in 0..repeats {
        let t = Instant::now();
        dem = Some(detector_error_model(&circuit, &opts).expect("analyzable circuit"));
        best = best.min(t.elapsed().as_secs_f64());
    }
    eprintln!("best of {repeats}: {:.3} ms", best * 1e3);
    println!("{}", dem.unwrap());
}

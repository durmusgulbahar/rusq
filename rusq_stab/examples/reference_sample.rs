//! Times `reference_sample` on a `.stim` file and prints the result bits.
//!
//! cargo run --release -p rusq_stab --example reference_sample -- circuit.stim [repeats]

use rusq_stab::{Circuit, reference_sample};
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let text = std::fs::read_to_string(&args[1]).expect("readable circuit file");
    let repeats: usize = args.get(2).map_or(1, |r| r.parse().unwrap());
    let circuit = Circuit::from_stim_str(&text).expect("valid circuit");
    let mut best = f64::INFINITY;
    let mut bits = Vec::new();
    for _ in 0..repeats {
        let t = Instant::now();
        bits = reference_sample(&circuit).expect("runnable circuit");
        best = best.min(t.elapsed().as_secs_f64());
    }
    eprintln!("best of {repeats}: {:.3} ms", best * 1e3);
    println!(
        "{}",
        bits.iter()
            .map(|&b| if b { '1' } else { '0' })
            .collect::<String>()
    );
}

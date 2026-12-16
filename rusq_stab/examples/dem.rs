//! Times `detector_error_model` on a `.stim` file and prints the model.
//!
//! cargo run --release -p rusq_stab --example dem -- circuit.stim [repeats] [fold]
//!     [decompose] [gauge] [ignore] [block] [approx=P]
//!
//! A number is how many times to build the model (the best time goes to stderr); the
//! words turn on the `DemOptions` of the same meaning.

use rusq_stab::{Circuit, DemOptions, detector_error_model};
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let text = std::fs::read_to_string(&args[1]).expect("readable circuit file");
    let rest = &args[2..];
    let has = |f: &str| rest.iter().any(|x| x == f);
    let repeats: usize = rest.iter().find_map(|x| x.parse().ok()).unwrap_or(1);
    let opts = DemOptions {
        fold_loops: has("fold"),
        decompose_errors: has("decompose"),
        allow_gauge_detectors: has("gauge"),
        ignore_decomposition_failures: has("ignore"),
        block_decomposition_from_introducing_remnant_edges: has("block"),
        approximate_disjoint_errors: rest
            .iter()
            .find_map(|x| x.strip_prefix("approx="))
            .map_or(0.0, |p| p.parse().unwrap()),
    };
    let circuit = Circuit::from_stim_str(&text).expect("valid circuit");
    let mut best = f64::INFINITY;
    let mut dem = None;
    for _ in 0..repeats {
        let t = Instant::now();
        dem = Some(detector_error_model(&circuit, &opts));
        best = best.min(t.elapsed().as_secs_f64());
    }
    eprintln!("best of {repeats}: {:.3} ms", best * 1e3);
    match dem.unwrap() {
        Ok(dem) => println!("{dem}"),
        Err(e) => println!("error: {e}"),
    }
}

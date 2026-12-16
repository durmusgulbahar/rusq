//! Decodes detection events from a Stim `b8` file with Rusq's matching decoder.
//!
//! cargo run --release -p rusq_decode --example decode_b8 -- circuit.stim dets.b8 obs.b8 shots
//!
//! Prints the decoding time (parsing excluded), the logical error count and the
//! predictions as hex, one shot per line, to compare with PyMatching
//! (`benchmarks/decode/compare.py`).

use rusq_decode::Matching;
use rusq_stab::{Circuit, DemOptions, detector_error_model};
use std::time::Instant;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let circuit = Circuit::from_stim_str(&std::fs::read_to_string(&args[1]).unwrap()).unwrap();
    let dets = std::fs::read(&args[2]).unwrap();
    let obs = std::fs::read(&args[3]).unwrap();
    let shots: usize = args[4].parse().unwrap();
    let stats = circuit.stats();
    let (nd, no) = (stats.num_detectors as usize, stats.num_observables as usize);
    let (dw, ow) = (nd.div_ceil(8), no.div_ceil(8));
    let opts = DemOptions {
        decompose_errors: true,
        ..DemOptions::default()
    };
    let mut m = Matching::from_dem(&detector_error_model(&circuit, &opts).unwrap()).unwrap();
    let events: Vec<Vec<usize>> = (0..shots)
        .map(|s| {
            (0..nd)
                .filter(|&d| dets[s * dw + d / 8] >> (d % 8) & 1 == 1)
                .collect()
        })
        .collect();
    let actual: Vec<u64> = (0..shots)
        .map(|s| {
            (0..no).fold(0, |a, k| {
                a | ((obs[s * ow + k / 8] >> (k % 8) & 1) as u64) << k
            })
        })
        .collect();
    m.decode(&events[0]).unwrap(); // builds the graph
    let t = Instant::now();
    let predictions: Vec<u64> = events.iter().map(|e| m.decode(e).unwrap()).collect();
    let seconds = t.elapsed().as_secs_f64();
    let errors = predictions
        .iter()
        .zip(&actual)
        .filter(|(p, a)| p != a)
        .count();
    println!("seconds {seconds}");
    println!("errors {errors}");
    for p in predictions {
        println!("{p:x}");
    }
}

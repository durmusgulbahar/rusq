//! One stage of the QEC pipeline at a time, for time and memory measurements against
//! Stim's command line and PyMatching (`benchmarks/pipeline/compare.py`).
//!
//! ```text
//! pipeline dem    CIRCUIT                          # detector error model (decomposed)
//! pipeline detect CIRCUIT SHOTS THREADS OUT        # sample; write detection events as b8 (OUT = "-": don't write)
//! pipeline decode CIRCUIT DETS_B8 SHOTS THREADS    # decode a b8 file with matching
//! pipeline stream CIRCUIT SHOTS THREADS            # sample and decode batch by batch
//! ```
//!
//! Prints one JSON line: seconds of the stage (reading the circuit excluded) and counts.

use rusq_decode::{Matching, matching_from_dem, sample_and_count_logical_errors};
use rusq_stab::{Circuit, DemOptions, detector_error_model, sample_detectors_parallel};
use std::io::Write;
use std::time::Instant;

fn matching(circuit: &Circuit) -> Matching {
    let opts = DemOptions {
        decompose_errors: true,
        ..DemOptions::default()
    };
    let mut m = matching_from_dem(&detector_error_model(circuit, &opts).unwrap()).unwrap();
    m.prepare().unwrap();
    m
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let circuit = Circuit::from_stim_str(&std::fs::read_to_string(&args[2]).unwrap()).unwrap();
    let arg = |i: usize| args[i].parse::<usize>().unwrap();
    let t = Instant::now();
    let report = match args[1].as_str() {
        "dem" => {
            let opts = DemOptions {
                decompose_errors: true,
                ..DemOptions::default()
            };
            let dem = detector_error_model(&circuit, &opts).unwrap();
            format!("\"instructions\": {}", dem.instructions.len())
        }
        "detect" => {
            let (shots, threads) = (arg(3), arg(4));
            let samples = sample_detectors_parallel(&circuit, shots, 1, threads).unwrap();
            let mut events = 0;
            if args[5] != "-" {
                let file = std::fs::File::create(&args[5]).unwrap();
                let mut out = std::io::BufWriter::new(file);
                let mut row = vec![0u8; samples.num_detectors.div_ceil(8)];
                samples.for_each_shot(|_, fired, _| {
                    row.fill(0);
                    for &d in fired {
                        row[d / 8] |= 1 << (d % 8);
                    }
                    events += fired.len();
                    out.write_all(&row).unwrap();
                });
                out.flush().unwrap();
            } else {
                events = (0..samples.num_detectors)
                    .map(|d| samples.detector_count(d) as usize)
                    .sum();
            }
            format!("\"detection_events\": {events}")
        }
        "decode" => {
            let (shots, threads) = (arg(4), arg(5));
            let m = matching(&circuit);
            let bytes = std::fs::read(&args[3]).unwrap();
            let t = Instant::now();
            let nd = circuit.stats().num_detectors as usize;
            let width = nd.div_ceil(8);
            let chunk = shots.div_ceil(threads.max(1)).max(1);
            let flips: usize = std::thread::scope(|scope| {
                let handles: Vec<_> = (0..shots)
                    .step_by(chunk)
                    .map(|start| {
                        let (mut d, bytes) = (m.clone(), &bytes);
                        scope.spawn(move || {
                            let mut events = Vec::new();
                            let mut flips = 0;
                            for s in start..(start + chunk).min(shots) {
                                events.clear();
                                let row = &bytes[s * width..(s + 1) * width];
                                events.extend((0..nd).filter(|&k| row[k / 8] >> (k % 8) & 1 == 1));
                                flips += (d.decode(&events).unwrap() != 0) as usize;
                            }
                            flips
                        })
                    })
                    .collect();
                handles.into_iter().map(|h| h.join().unwrap()).sum()
            });
            // Decoding time only, as for PyMatching.
            println!(
                "{{\"seconds\": {}, \"predicted_flips\": {flips}}}",
                t.elapsed().as_secs_f64()
            );
            return;
        }
        "stream" => {
            let (shots, threads) = (arg(3), arg(4));
            let m = matching(&circuit);
            let errors = sample_and_count_logical_errors(&m, &circuit, shots, 1, threads).unwrap();
            format!("\"errors\": {errors}")
        }
        other => panic!("unknown stage {other}"),
    };
    println!("{{\"seconds\": {}, {report}}}", t.elapsed().as_secs_f64());
}

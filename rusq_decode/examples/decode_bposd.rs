//! Decodes Stim b8 detection events with BP+OSD and counts logical errors:
//! `decode_bposd CIRCUIT DETS_B8 OBS_B8 SHOTS THREADS MAX_ITER OSD ORDER PREDICTIONS_OUT`
//! (OSD: osd0, osd_cs or osd_e; min-sum, scaling 0.625, parallel schedule). Prints JSON.
use rusq_decode::{BpMethod, BpOsd, BpOsdOptions, BpSchedule, Decoder, OsdMethod};
use rusq_stab::{Circuit, DemOptions, detector_error_model};
use std::time::Instant;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let circuit = Circuit::from_stim_str(&std::fs::read_to_string(&a[1]).unwrap()).unwrap();
    let dets = std::fs::read(&a[2]).unwrap();
    let obs = std::fs::read(&a[3]).unwrap();
    let n = |i: usize| a[i].parse::<usize>().unwrap();
    let (shots, threads, max_iter, order) = (n(4), n(5), n(6), n(8));
    let opts = BpOsdOptions {
        max_iter,
        bp_method: BpMethod::MinimumSum,
        ms_scaling_factor: 0.625,
        schedule: BpSchedule::Parallel,
        osd_method: match a[7].as_str() {
            "osd0" => OsdMethod::Osd0,
            "osd_cs" => OsdMethod::CombinationSweep,
            _ => OsdMethod::Exhaustive,
        },
        osd_order: order,
    };
    let dem = detector_error_model(&circuit, &DemOptions::default()).unwrap();
    let decoder = BpOsd::from_dem(&dem, opts).unwrap();
    let stats = circuit.stats();
    let (nd, no) = (stats.num_detectors as usize, stats.num_observables as usize);
    let (dw, ow) = (nd.div_ceil(8), no.div_ceil(8));
    let t = Instant::now();
    let chunk = shots.div_ceil(threads.max(1)).max(1);
    let predictions: Vec<u64> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..shots)
            .step_by(chunk)
            .map(|start| {
                let (mut d, dets) = (decoder.clone(), &dets);
                scope.spawn(move || {
                    (start..(start + chunk).min(shots))
                        .map(|s| {
                            let row = &dets[s * dw..(s + 1) * dw];
                            let events: Vec<usize> = (0..nd)
                                .filter(|&k| row[k / 8] >> (k % 8) & 1 == 1)
                                .collect();
                            d.decode(&events).unwrap()
                        })
                        .collect::<Vec<u64>>()
                })
            })
            .collect();
        handles
            .into_iter()
            .flat_map(|h| h.join().unwrap())
            .collect()
    });
    let seconds = t.elapsed().as_secs_f64();
    let actual = |s: usize| {
        (0..no).fold(0u64, |m, k| {
            m | ((obs[s * ow + k / 8] >> (k % 8) & 1) as u64) << k
        })
    };
    let errors = (0..shots).filter(|&s| predictions[s] != actual(s)).count();
    let out: Vec<u8> = predictions
        .iter()
        .flat_map(|p| p.to_le_bytes()[..ow].to_vec())
        .collect();
    std::fs::write(&a[9], out).unwrap();
    println!(
        "{{\"seconds\": {seconds}, \"errors\": {errors}, \"columns\": {}}}",
        decoder.num_columns()
    );
}

//! Decodes Stim b8 detection events and counts logical errors. Prints JSON.
//!
//! ```text
//! decode_b8 CIRCUIT DETS_B8 OBS_B8 SHOTS THREADS DECODER PREDICTIONS_OUT
//! DECODER: bposd:MAX_ITER:OSD:ORDER   (OSD: osd0, osd_cs, osd_e; min-sum 0.625, parallel)
//!          relay:PRE_ITER:NUM_SETS:SET_MAX_ITER:STOP_NCONV   (gamma0 0.1, other defaults)
//!          matching | matching_corr   (decomposed DEM; matching_corr: two-pass correlated)
//! ```
use rusq_decode::{
    BpMethod, BpOsd, BpOsdOptions, BpSchedule, Decoder, Matching, OsdMethod, RelayBp, RelayOptions,
    StoppingCriterion, matching_from_dem, matching_from_dem_with_correlations,
};
use rusq_stab::{Circuit, DemOptions, detector_error_model};
use std::time::Instant;

// Cloned once per thread: the size of the variants does not matter.
#[allow(clippy::large_enum_variant)]
#[derive(Clone)]
enum Any {
    BpOsd(BpOsd),
    Relay(RelayBp),
    Matching(Matching),
}

impl Any {
    fn decode(&mut self, events: &[usize]) -> u64 {
        match self {
            Any::BpOsd(d) => d.decode(events).unwrap(),
            Any::Relay(d) => d.decode(events).unwrap(),
            Any::Matching(d) => Decoder::decode(d, events).unwrap(),
        }
    }

    fn num_columns(&self) -> usize {
        match self {
            Any::BpOsd(d) => d.num_columns(),
            Any::Relay(d) => d.num_columns(),
            Any::Matching(d) => d.num_edges(),
        }
    }
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let circuit = Circuit::from_stim_str(&std::fs::read_to_string(&a[1]).unwrap()).unwrap();
    let dets = std::fs::read(&a[2]).unwrap();
    let obs = std::fs::read(&a[3]).unwrap();
    let (shots, threads): (usize, usize) = (a[4].parse().unwrap(), a[5].parse().unwrap());
    let spec: Vec<&str> = a[6].split(':').collect();
    let n = |i: usize| spec[i].parse::<usize>().unwrap();
    let options = DemOptions {
        decompose_errors: spec[0].starts_with("matching"),
        ..DemOptions::default()
    };
    let dem = detector_error_model(&circuit, &options).unwrap();
    let decoder = match spec[0] {
        "bposd" => Any::BpOsd(
            BpOsd::from_dem(
                &dem,
                BpOsdOptions {
                    max_iter: n(1),
                    bp_method: BpMethod::MinimumSum,
                    ms_scaling_factor: 0.625,
                    schedule: BpSchedule::Parallel,
                    osd_method: match spec[2] {
                        "osd0" => OsdMethod::Osd0,
                        "osd_cs" => OsdMethod::CombinationSweep,
                        _ => OsdMethod::Exhaustive,
                    },
                    osd_order: n(3),
                },
            )
            .unwrap(),
        ),
        "relay" => Any::Relay(
            RelayBp::from_dem(
                &dem,
                RelayOptions {
                    pre_iter: n(1),
                    num_sets: n(2),
                    set_max_iter: n(3),
                    stopping: StoppingCriterion::NConv(n(4)),
                    ..RelayOptions::default()
                },
            )
            .unwrap(),
        ),
        "matching" => Any::Matching(matching_from_dem(&dem).unwrap()),
        "matching_corr" => Any::Matching(matching_from_dem_with_correlations(&dem).unwrap()),
        other => panic!("unknown decoder {other}"),
    };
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
                            d.decode(&events)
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
    std::fs::write(&a[7], out).unwrap();
    let columns = decoder.num_columns();
    println!("{{\"seconds\": {seconds}, \"errors\": {errors}, \"columns\": {columns}}}");
}

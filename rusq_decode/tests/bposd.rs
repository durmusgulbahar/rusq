//! BP+OSD against `ldpc` 2.4 (`tests/data/bposd.json`, from `gen_bposd_fixtures.py`).
//!
//! - BP alone: decoding, convergence, iteration count and every log-probability ratio,
//!   bit for bit, over BB [[72,12,6]], surface code and random matrices, both methods,
//!   both schedules, three min-sum scalings, 1/4/n iterations.
//! - BP+OSD (OSD-0, combination sweep, exhaustive): the decoding, bit for bit, whenever
//!   BP's LLRs have no ties. With ties `ldpc`'s column order depends on C's unstable
//!   `qsort`, so only validity is required: the decoding must reproduce the syndrome.
//! - DEMs of Stim circuits (color, surface, repetition codes):
//!   - on `ldpc`'s own check matrices, predictions equal `ldpc`'s (same tie rule);
//!   - Rusq's conversion equals `ldpc`'s, except that errors with the same detectors and
//!     different observables stay apart (`ldpc` keeps the last one's observables; the
//!     color code d=3 DEM has 8 such sets). Their probabilities combined equal `ldpc`'s.
//! - `ldpc`'s `BpDecoder` skips BP for an all-zero syndrome and reports the previous
//!   shot's LLRs and iteration count, so those shots compare decoding and convergence only.

use rusq_decode::{BpMethod, BpOsd, BpOsdOptions, BpSchedule, Decoder, OsdMethod};
use rusq_stab::{Circuit, DemOptions, detector_error_model};
use serde::Deserialize;
use serde_json::Value;

#[derive(Deserialize)]
struct BpShot {
    syndrome: Vec<usize>,
    decoding: Vec<usize>,
    converged: bool,
    iterations: usize,
    llr: Vec<Value>,
}

#[derive(Deserialize)]
struct BpCase {
    name: String,
    m: usize,
    columns: Vec<Vec<usize>>,
    priors: Vec<f64>,
    bp_method: String,
    schedule: String,
    ms_scaling_factor: f64,
    max_iter: usize,
    shots: Vec<BpShot>,
}

#[derive(Deserialize)]
struct OsdShot {
    syndrome: Vec<usize>,
    decoding: Vec<usize>,
    osd_ran: bool,
    llr_ties: bool,
}

#[derive(Deserialize)]
struct OsdCase {
    name: String,
    m: usize,
    columns: Vec<Vec<usize>>,
    priors: Vec<f64>,
    bp_method: String,
    schedule: String,
    ms_scaling_factor: f64,
    max_iter: usize,
    osd_method: String,
    osd_order: usize,
    shots: Vec<OsdShot>,
}

#[derive(Deserialize)]
struct DemShot {
    events: Vec<usize>,
    prediction: u64,
    osd_ran: bool,
    llr_ties: bool,
}

#[derive(Deserialize)]
struct DemCase {
    name: String,
    circuit: String,
    osd_method: String,
    osd_order: usize,
    columns: Vec<Vec<usize>>,
    column_observables: Vec<u64>,
    priors: Vec<f64>,
    shots: Vec<DemShot>,
}

#[derive(Deserialize)]
struct Fixture {
    bp: Vec<BpCase>,
    osd: Vec<OsdCase>,
    dems: Vec<DemCase>,
}

fn load() -> Fixture {
    let path = format!("{}/tests/data/bposd.json", env!("CARGO_MANIFEST_DIR"));
    serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
}

fn options(
    method: &str,
    schedule: &str,
    ms: f64,
    max_iter: usize,
    osd: &str,
    order: usize,
) -> BpOsdOptions {
    BpOsdOptions {
        max_iter,
        bp_method: match method {
            "product_sum" => BpMethod::ProductSum,
            _ => BpMethod::MinimumSum,
        },
        ms_scaling_factor: ms,
        schedule: match schedule {
            "parallel" => BpSchedule::Parallel,
            _ => BpSchedule::Serial,
        },
        osd_method: match osd {
            "off" => OsdMethod::Off,
            "osd0" => OsdMethod::Osd0,
            "osd_cs" => OsdMethod::CombinationSweep,
            _ => OsdMethod::Exhaustive,
        },
        osd_order: order,
    }
}

fn dense(m: usize, ones: &[usize]) -> Vec<u8> {
    let mut v = vec![0u8; m];
    ones.iter().for_each(|&i| v[i] = 1);
    v
}

fn ones(v: &[u8]) -> Vec<usize> {
    (0..v.len()).filter(|&i| v[i] == 1).collect()
}

fn llr_value(v: &Value) -> f64 {
    match v {
        Value::Number(x) => x.as_f64().unwrap(),
        Value::String(s) => match s.as_str() {
            "inf" => f64::INFINITY,
            "-inf" => f64::NEG_INFINITY,
            _ => f64::NAN,
        },
        _ => panic!("bad LLR {v}"),
    }
}

#[test]
fn bp_matches_ldpc_bit_for_bit() {
    let fixture = load();
    let (mut shots, mut not_converged, mut failures) = (0, 0, Vec::new());
    for c in &fixture.bp {
        let opts = options(
            &c.bp_method,
            &c.schedule,
            c.ms_scaling_factor,
            c.max_iter,
            "off",
            0,
        );
        let mut d = BpOsd::new(c.m, &c.columns, &c.priors, opts).unwrap();
        let label = format!(
            "{} {} {} ms={} it={}",
            c.name, c.bp_method, c.schedule, c.ms_scaling_factor, c.max_iter
        );
        for (k, s) in c.shots.iter().enumerate() {
            shots += 1;
            let decoding = ones(d.bp_decode(&dense(c.m, &s.syndrome)).unwrap());
            not_converged += !s.converged as usize;
            let llr_equal = d.log_prob_ratios().iter().zip(&s.llr).all(|(a, b)| {
                a.to_bits() == llr_value(b).to_bits() || (a.is_nan() && llr_value(b).is_nan())
            });
            // The fixtures come from ldpc on macOS. Elsewhere ldpc's own LLRs differ in the
            // last bits (ldpc on Linux x86-64 does not reproduce them either), so LLRs are
            // compared bit for bit on macOS only; decisions, convergence and iteration
            // counts must match everywhere.
            let llr_equal = llr_equal || !cfg!(target_os = "macos");
            let zero = s.syndrome.is_empty(); // ldpc skips BP: stale LLRs and iterations
            let same_run = zero || (d.iterations() == s.iterations && llr_equal);
            if decoding != s.decoding || d.converged() != s.converged || !same_run {
                failures.push(format!(
                    "{label} shot {k}: decoding {}, converged {}/{}, iterations {}/{}, LLRs equal {llr_equal}",
                    decoding == s.decoding,
                    d.converged(),
                    s.converged,
                    d.iterations(),
                    s.iterations
                ));
            }
        }
    }
    eprintln!("BP: {shots} shots, {not_converged} not converged");
    assert!(
        shots > 4000 && not_converged > 500,
        "{shots} shots, {not_converged} not converged"
    );
    assert!(
        failures.is_empty(),
        "{} of {shots} differ:\n{}",
        failures.len(),
        failures[..failures.len().min(15)].join("\n")
    );
}

/// Does `x` (ones of a decoding) reproduce `syndrome` for the given columns?
fn reproduces(columns: &[Vec<usize>], m: usize, x: &[usize], syndrome: &[usize]) -> bool {
    let mut s = vec![0u8; m];
    for &j in x {
        columns[j].iter().for_each(|&r| s[r] ^= 1);
    }
    ones(&s) == syndrome
}

#[test]
fn bp_osd_matches_ldpc() {
    let fixture = load();
    let (mut osd_shots, mut exact, mut tied, mut tied_equal, mut failures) =
        (0, 0, 0, 0, Vec::new());
    for c in &fixture.osd {
        let opts = options(
            &c.bp_method,
            &c.schedule,
            c.ms_scaling_factor,
            c.max_iter,
            &c.osd_method,
            c.osd_order,
        );
        let mut d = BpOsd::new(c.m, &c.columns, &c.priors, opts).unwrap();
        let label = format!(
            "{} {} {} it={} {} order {}",
            c.name, c.bp_method, c.schedule, c.max_iter, c.osd_method, c.osd_order
        );
        for (k, s) in c.shots.iter().enumerate() {
            let x = ones(&d.decode_syndrome(&dense(c.m, &s.syndrome)).unwrap());
            osd_shots += s.osd_ran as usize;
            if !s.llr_ties || !s.osd_ran {
                exact += s.osd_ran as usize;
                if x != s.decoding {
                    failures.push(format!(
                        "{label} shot {k}: differs (OSD ran: {})",
                        s.osd_ran
                    ));
                }
            } else {
                tied += 1;
                tied_equal += (x == s.decoding) as usize;
                // ldpc's own answer is valid; Rusq's must be too.
                if reproduces(&c.columns, c.m, &s.decoding, &s.syndrome)
                    && !reproduces(&c.columns, c.m, &x, &s.syndrome)
                {
                    failures.push(format!("{label} shot {k}: invalid decoding with tied LLRs"));
                }
            }
        }
    }
    eprintln!(
        "BP+OSD: {osd_shots} shots ran OSD, {exact} without LLR ties (compared exactly), {tied} tied ({tied_equal} equal anyway)"
    );
    assert!(
        osd_shots > 3000 && exact > 1000,
        "{osd_shots} OSD shots, {exact} without ties, {tied} tied"
    );
    assert!(
        failures.is_empty(),
        "{} differ:\n{}",
        failures.len(),
        failures[..failures.len().min(15)].join("\n")
    );
}

#[test]
fn dem_decoding_matches_ldpc() {
    let fixture = load();
    let (mut shots, mut exact, mut conflicts, mut failures) = (0, 0, 0, Vec::new());
    for c in &fixture.dems {
        let circuit = Circuit::from_stim_str(&c.circuit).unwrap();
        let dem = detector_error_model(&circuit, &DemOptions::default()).unwrap();
        let opts = options(
            "minimum_sum",
            "parallel",
            0.625,
            6,
            &c.osd_method,
            c.osd_order,
        );
        let ours = BpOsd::from_dem(&dem, opts).unwrap();
        // Rusq's columns, grouped by detectors, against ldpc's single column per set.
        let mut by_dets: std::collections::HashMap<Vec<usize>, Vec<usize>> = Default::default();
        (0..ours.num_columns()).for_each(|j| by_dets.entry(ours.column(j)).or_default().push(j));
        assert_eq!(by_dets.len(), c.columns.len(), "{}", c.name);
        for (j, rows) in c.columns.iter().enumerate() {
            let group = &by_dets[rows];
            if let [single] = group[..] {
                assert_eq!(
                    ours.column_observables(single),
                    c.column_observables[j],
                    "{} column {j}",
                    c.name
                );
                assert_eq!(
                    ours.priors()[single].to_bits(),
                    c.priors[j].to_bits(),
                    "{} column {j}",
                    c.name
                );
            } else {
                conflicts += 1;
                let merged = group.iter().fold(0.0, |q, &i| {
                    q * (1.0 - ours.priors()[i]) + ours.priors()[i] * (1.0 - q)
                });
                assert!(
                    (merged - c.priors[j]).abs() < 1e-15,
                    "{} column {j}",
                    c.name
                );
                assert!(
                    group
                        .iter()
                        .any(|&i| ours.column_observables(i) == c.column_observables[j])
                );
            }
        }
        // Decode on ldpc's own matrices: the predictions must be ldpc's.
        let mut d = BpOsd::new(dem_detectors(&circuit), &c.columns, &c.priors, opts).unwrap();
        d.set_column_observables(&c.column_observables).unwrap();
        for (k, s) in c.shots.iter().enumerate() {
            shots += 1;
            let prediction = d.decode(&s.events).unwrap();
            if !s.llr_ties || !s.osd_ran {
                exact += 1;
                if prediction != s.prediction {
                    failures.push(format!(
                        "{} {} shot {k}: {prediction} vs {}",
                        c.name, c.osd_method, s.prediction
                    ));
                }
            }
        }
    }
    eprintln!("DEMs: {shots} shots, {exact} compared exactly");
    assert!(shots >= 1200 && exact > 600, "{shots} shots, {exact} exact");
    assert_eq!(
        conflicts,
        2 * 8,
        "conflicting detector sets (color d=3, twice)"
    );
    assert!(
        failures.is_empty(),
        "{} differ:\n{}",
        failures.len(),
        failures[..failures.len().min(15)].join("\n")
    );
}

fn dem_detectors(circuit: &Circuit) -> usize {
    circuit.stats().num_detectors as usize
}

/// A folded model too large to expand is refused at once, not expanded into memory.
#[test]
fn huge_folded_models_are_refused() {
    let dem = rusq_stab::Dem::from_dem_str(
        "repeat 1000000000000 {\n    error(0.01) D0 D1 L0\n    shift_detectors 2\n}\n",
    )
    .unwrap();
    let start = std::time::Instant::now();
    let e = BpOsd::from_dem(&dem, BpOsdOptions::default()).unwrap_err();
    assert!(e.contains("more than the"), "{e}");
    assert!(start.elapsed().as_secs_f64() < 1.0);
}

#[test]
fn an_order_without_a_search_is_refused() {
    let columns = [vec![0], vec![0, 1], vec![1]];
    let mut opts = BpOsdOptions {
        osd_order: 2,
        ..BpOsdOptions::default()
    };
    let e = BpOsd::new(2, &columns, &[0.1; 3], opts).unwrap_err();
    assert!(e.contains("osd_order has no effect"), "{e}");
    opts.osd_method = OsdMethod::CombinationSweep;
    assert!(BpOsd::new(2, &columns, &[0.1; 3], opts).is_ok());
}

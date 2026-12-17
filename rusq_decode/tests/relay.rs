//! Relay-BP against IBM's `relay-bp` 0.3.0 (`tests/data/relay.json`, from
//! `gen_relay_fixtures.py`).
//!
//! - Check matrices (BB [[72,12,6]] Hx, surface code, random sparse; uniform, random and
//!   edge priors 0 / ½ / 1) under every option: decoding, convergence, total iterations
//!   and every posterior of the answer, bit for bit.
//! - Stim circuits (BB [[72,12,6]] memory, color and surface codes): `from_dem` builds the
//!   same columns, observables and priors (bit for bit, in order) as the generator's own
//!   conversion of Stim's unfolded DEM, and predictions, convergence and
//!   iterations equal `relay-bp`'s.

use rusq_decode::{Decoder, DemMatrices, RelayBp, RelayOptions, StoppingCriterion};
use rusq_stab::{Circuit, DemOptions, detector_error_model};
use serde::Deserialize;
use serde_json::Value;

#[derive(Deserialize)]
struct Shot {
    syndrome: Vec<usize>,
    decoding: Vec<usize>,
    converged: bool,
    iterations: usize,
    posteriors: Vec<Value>,
}

#[derive(Deserialize)]
struct MatrixCase {
    name: String,
    prior_kind: String,
    num_checks: usize,
    columns: Vec<Vec<usize>>,
    priors: Vec<f64>,
    options: serde_json::Map<String, Value>,
    shots: Vec<Shot>,
}

#[derive(Deserialize)]
struct DemShot {
    events: Vec<usize>,
    prediction: u64,
    actual: u64,
    converged: bool,
    iterations: usize,
}

#[derive(Deserialize)]
struct DemCase {
    name: String,
    circuit: String,
    options: serde_json::Map<String, Value>,
    columns: Vec<Vec<usize>>,
    column_observables: Vec<u64>,
    priors: Vec<f64>,
    shots: Vec<DemShot>,
}

#[derive(Deserialize)]
struct Fixture {
    matrices: Vec<MatrixCase>,
    dems: Vec<DemCase>,
}

fn fixture() -> Fixture {
    load("relay.json")
}

fn load(name: &str) -> Fixture {
    let path = format!("{}/tests/data/{name}", env!("CARGO_MANIFEST_DIR"));
    serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
}

/// The fixtures of the decoder runs on this platform.
///
/// `relay.json` comes from relay-bp on macOS arm64. Relay-BP iterates for hundreds of
/// steps and amplifies the last bit of `ln` (the log prior ratios), and x86-64 glibc's
/// `ln` differs from macOS's in the last bit for some priors. So relay-bp itself decides
/// differently on Linux x86-64. `relay_linux_x86_64.json` holds its matrix cases from
/// there: the same generator run in Docker (linux/amd64).
fn platform_fixture() -> Fixture {
    if cfg!(all(target_os = "linux", target_arch = "x86_64")) {
        load("relay_linux_x86_64.json")
    } else {
        fixture()
    }
}

/// `relay_bp.RelayDecoderF64` keyword arguments as [`RelayOptions`].
fn options(o: &serde_json::Map<String, Value>) -> RelayOptions {
    let mut r = RelayOptions::default();
    let f = |k: &str| o[k].as_f64().unwrap();
    let u = |k: &str| o[k].as_u64().unwrap() as usize;
    if o.contains_key("alpha") {
        r.alpha = Some(f("alpha"));
    }
    if o.contains_key("alpha_iteration_scaling_factor") {
        r.alpha_scaling = f("alpha_iteration_scaling_factor");
    }
    if o.contains_key("gamma0") {
        r.gamma0 = o["gamma0"].as_f64();
    }
    for (k, field) in [
        ("pre_iter", &mut r.pre_iter),
        ("num_sets", &mut r.num_sets),
        ("set_max_iter", &mut r.set_max_iter),
    ] {
        if o.contains_key(k) {
            *field = u(k);
        }
    }
    if o.contains_key("seed") {
        r.seed = o["seed"].as_u64().unwrap();
    }
    if let Some(Value::Array(g)) = o.get("gamma_dist_interval") {
        r.gamma_interval = (g[0].as_f64().unwrap(), g[1].as_f64().unwrap());
    }
    if let Some(Value::Array(rows)) = o.get("explicit_gammas") {
        r.explicit_gammas = Some(
            rows.iter()
                .map(|row| {
                    row.as_array()
                        .unwrap()
                        .iter()
                        .map(|x| x.as_f64().unwrap())
                        .collect()
                })
                .collect(),
        );
    }
    let nconv = if o.contains_key("stop_nconv") {
        u("stop_nconv")
    } else {
        1
    };
    r.stopping = match o.get("stopping_criterion").and_then(|v| v.as_str()) {
        Some("pre_iter") => StoppingCriterion::PreIter,
        Some("all") => StoppingCriterion::All,
        _ => StoppingCriterion::NConv(nconv),
    };
    r
}

fn value(v: &Value) -> f64 {
    match v {
        Value::Number(x) => x.as_f64().unwrap(),
        Value::String(s) => match s.as_str() {
            "inf" => f64::INFINITY,
            "-inf" => f64::NEG_INFINITY,
            _ => f64::NAN,
        },
        _ => panic!("bad posterior {v}"),
    }
}

#[test]
fn relay_matches_relay_bp_bit_for_bit() {
    let fixture = platform_fixture();
    let (mut shots, mut not_converged, mut multi_set, mut failures) = (0, 0, 0, Vec::new());
    for c in &fixture.matrices {
        let opts = options(&c.options);
        let mut d = RelayBp::new(c.num_checks, &c.columns, &c.priors, opts.clone()).unwrap();
        for (k, s) in c.shots.iter().enumerate() {
            let mut syndrome = vec![0u8; c.num_checks];
            s.syndrome.iter().for_each(|&i| syndrome[i] = 1);
            let x = d.decode_syndrome(&syndrome).unwrap();
            let decoding: Vec<usize> = (0..x.len()).filter(|&j| x[j] == 1).collect();
            let posteriors_equal = d.posteriors().len() == s.posteriors.len()
                && d.posteriors().iter().zip(&s.posteriors).all(|(a, b)| {
                    let b = value(b);
                    a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan())
                });
            shots += 1;
            not_converged += !s.converged as usize;
            multi_set += (s.iterations > opts.pre_iter) as usize;
            if decoding != s.decoding
                || d.converged() != s.converged
                || d.iterations() != s.iterations
                || !posteriors_equal
            {
                failures.push(format!(
                    "{} {} {:?} shot {k}: decoding {decoding:?} vs {:?}, converged {} vs {}, iterations {} vs {}, posteriors equal {posteriors_equal}",
                    c.name,
                    c.prior_kind,
                    c.options.keys().collect::<Vec<_>>(),
                    s.decoding,
                    d.converged(),
                    s.converged,
                    d.iterations(),
                    s.iterations
                ));
            }
        }
    }
    eprintln!("Relay-BP: {shots} shots, {not_converged} not converged, {multi_set} ran relay sets");
    assert!(
        failures.is_empty(),
        "{} of {shots} differ:\n{}",
        failures.len(),
        failures[..failures.len().min(10)].join("\n")
    );
    assert!(
        shots > 2500 && not_converged > 100 && multi_set > 500,
        "{shots} {not_converged} {multi_set}"
    );
}

#[test]
fn dem_decoding_matches_relay_bp() {
    let fixture = fixture();
    let (mut shots, mut errors) = (0, 0);
    for c in &fixture.dems {
        let circuit = Circuit::from_stim_str(&c.circuit).unwrap();
        let dem = detector_error_model(&circuit, &DemOptions::default()).unwrap();
        // Rusq's conversion equals the generator's independent one, in order.
        let m = DemMatrices::new(&dem).unwrap();
        assert_eq!(m.columns, c.columns, "{}", c.name);
        assert_eq!(m.observables, c.column_observables, "{}", c.name);
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(&m.priors), bits(&c.priors), "{}", c.name);
        let mut d = RelayBp::from_dem(&dem, options(&c.options)).unwrap();
        for (k, s) in c.shots.iter().enumerate() {
            let prediction = d.decode(&s.events).unwrap();
            assert_eq!(
                (prediction, d.converged(), d.iterations()),
                (s.prediction, s.converged, s.iterations),
                "{} shot {k}",
                c.name
            );
            shots += 1;
            errors += (prediction != s.actual) as usize;
        }
    }
    eprintln!("Relay-BP DEMs: {shots} shots, {errors} logical errors");
    assert!(shots >= 360);
}

#[test]
fn bad_inputs_are_rejected() {
    let o = RelayOptions::default();
    assert!(RelayBp::new(2, &[vec![0, 0]], &[0.1], o.clone()).is_err());
    assert!(RelayBp::new(2, &[vec![2]], &[0.1], o.clone()).is_err());
    assert!(RelayBp::new(2, &[vec![1]], &[0.1, 0.2], o.clone()).is_err());
    let bad = |f: fn(&mut RelayOptions)| {
        let mut o = RelayOptions::default();
        f(&mut o);
        RelayBp::new(1, &[vec![0]], &[0.1], o).is_err()
    };
    assert!(bad(|o| o.gamma_interval = (0.5, 0.5)));
    assert!(bad(|o| o.gamma_interval = (f64::NAN, 0.5)));
    assert!(bad(|o| o.explicit_gammas = Some(vec![])));
    assert!(bad(|o| o.explicit_gammas = Some(vec![vec![0.1, 0.2]])));
    assert!(bad(|o| o.stopping = StoppingCriterion::NConv(0)));
    let mut d = RelayBp::new(2, &[vec![0, 1]], &[0.1], o).unwrap();
    assert!(d.decode_syndrome(&[1]).is_err());
    assert!(d.decode(&[2]).is_err());
    assert!(d.set_column_observables(&[1, 2]).is_err());
}

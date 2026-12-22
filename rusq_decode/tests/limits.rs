//! Models that ask for huge memory or stack, and indices past their range, get an error
//! from every decoder (P-01, P-02 and P-08 of the 2026-12-22 security review).

use rusq_decode::bposd::DemMatrices;
use rusq_decode::{
    BpOsd, BpOsdOptions, OsdMethod, RelayBp, RelayOptions, matching_from_dem,
    matching_from_dem_with_correlations, to_matching_dem,
};
use rusq_stab::limits::MAX_BLOCK_DEPTH;
use rusq_stab::{Dem, DemInstruction};
use std::time::Instant;

fn dem(text: &str) -> Dem {
    Dem::from_dem_str(text).unwrap()
}

fn refused<T>(what: &str, r: Result<T, String>, parts: &[&str]) {
    match r {
        Ok(_) => panic!("{what}: accepted"),
        Err(e) => assert!(parts.iter().any(|p| e.contains(p)), "{what}: {e}"),
    }
}

#[test]
fn large_detector_indices_are_refused_by_every_decoder() {
    let start = Instant::now();
    let d = dem("error(0.1) D4000000000");
    let limit = ["bytes of memory", "largest supported index"];
    refused("matching", matching_from_dem(&d), &limit);
    refused(
        "correlated",
        matching_from_dem_with_correlations(&d),
        &limit,
    );
    refused(
        "bposd",
        BpOsd::from_dem(&d, BpOsdOptions::default()),
        &limit,
    );
    refused(
        "relay",
        RelayBp::from_dem(&d, RelayOptions::default()),
        &limit,
    );
    // Many columns, each dense in the detectors.
    let many: String = (0..100_000)
        .map(|k| format!("error(0.1) D{}\n", k * 10))
        .collect();
    let r = BpOsd::from_dem(&dem(&many), BpOsdOptions::default());
    refused("dense", r, &limit);
    // Exhaustive search over 2^60 patterns.
    let opts = BpOsdOptions {
        osd_method: OsdMethod::Exhaustive,
        osd_order: 60,
        ..BpOsdOptions::default()
    };
    refused(
        "patterns",
        BpOsd::from_dem(&dem("error(0.1) D0"), opts),
        &limit,
    );
    let opts = BpOsdOptions {
        osd_order: usize::MAX,
        ..opts
    };
    refused(
        "patterns",
        BpOsd::from_dem(&dem("error(0.1) D0"), opts),
        &limit,
    );
    assert!(start.elapsed().as_secs_f64() < 10.0);
}

#[test]
fn shifted_indices_do_not_wrap() {
    let max = i64::MAX;
    for text in [
        format!("shift_detectors {max}\nerror(0.1) D1"),
        format!("shift_detectors {max}\ndetector D1"),
        format!("shift_detectors {max}\nshift_detectors {max}\nshift_detectors 2\nerror(0.1) D0"),
    ] {
        refused(&text, DemMatrices::new(&dem(&text)), &["2^63 - 1"]);
        assert!(matching_from_dem(&dem(&text)).is_err());
    }
    let m = DemMatrices::new(&dem("shift_detectors 5\nerror(0.1) D1 L2")).unwrap();
    assert_eq!((m.num_detectors, m.num_observables), (7, 3));
    assert_eq!(m.columns, [[6]]);
}

#[test]
fn nested_models_convert_without_copying_their_blocks_again() {
    let mut text =
        String::from("error(0.1) D0 ^ D1 L0\ndetector(1, 2) D1\nlogical_observable L0\n");
    text += "shift_detectors(3) 2\n";
    // Large blocks at every level: cloning each subtree again took quadratic time.
    let leaf = "error[a](0.1) D0 D1 L0\n".repeat(400);
    let nested = |n: usize| {
        format!("repeat[t] 1 {{\n{leaf}").repeat(n) + "error(0.1) D5\n" + &"}\n".repeat(n)
    };
    let d = dem(&(text + &nested(MAX_BLOCK_DEPTH)));
    let start = Instant::now();
    let m = to_matching_dem(&d);
    assert!(start.elapsed().as_secs_f64() < 2.0);
    // Nothing is lost: rust_matching prints nothing, so compare through its own parser.
    let theirs: rust_matching::Dem = d.to_string().parse().unwrap();
    assert_eq!(m, theirs);
    assert_eq!(matching_from_dem(&d).unwrap().num_nodes(), 8);
    // Too deep, built in code.
    let mut deep = d;
    deep = Dem {
        instructions: vec![DemInstruction::Repeat {
            count: 1,
            body: deep,
            tag: String::new(),
        }],
    };
    refused("deep", matching_from_dem(&deep), &["nested"]);
}

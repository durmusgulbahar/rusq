//! Diagrams: the text against Stim's (`tests/data/diagrams.json`, from
//! `gen_diagram_fixtures.py`), the SVG by its parts.

use rusq_stab::Circuit;
use rusq_stab::diagram::{timeline_svg, timeline_text};
use serde_json::Value;

fn circuit(text: &str) -> Circuit {
    Circuit::from_stim_str(text).unwrap()
}

#[test]
fn text_matches_stim() {
    let path = format!("{}/tests/data/diagrams.json", env!("CARGO_MANIFEST_DIR"));
    let cases: Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let cases = cases.as_array().unwrap();
    assert!(cases.len() > 200);
    for case in cases {
        let text = case["text"].as_str().unwrap();
        let ours = timeline_text(&circuit(text)).unwrap();
        let theirs = case["diagram"].as_str().unwrap();
        assert!(ours == theirs, "{text}\n-- Stim\n{theirs}\n-- ours\n{ours}");
    }
}

#[test]
fn svg_has_every_label() {
    let c = circuit("H 0\nCX 0 1\nTICK\nREPEAT 5 {\nMZZ 0 1\nDETECTOR rec[-1]\n}");
    let svg = timeline_svg(&c).unwrap();
    assert!(svg.starts_with("<svg ") && svg.ends_with("</svg>\n"));
    for label in [
        "q0: ",
        "q1: ",
        "H",
        "X",
        "REP 5",
        "MZZ:rec[0+iter]",
        "DETECTOR:D[0+iter]=rec[0+iter]",
    ] {
        assert!(svg.contains(&format!(">{label}</text>")), "{label}");
    }
    // The control of CX is the only circle, and its connection starts there.
    let (_, circle) = svg.split_once("<circle cx=\"").unwrap();
    assert!(!circle.contains("<circle"));
    let x = circle.split_once('"').unwrap().0;
    assert!(
        svg.contains(&format!("<path d=\"M{x} 27.0L{x} 63.0\"")),
        "{svg}"
    );
    assert!(!svg.contains("NaN"));
}

#[test]
fn bad_or_huge_circuits_are_refused() {
    assert!(
        timeline_text(&circuit("DETECTOR rec[-1]"))
            .unwrap_err()
            .contains("line 1")
    );
    let start = std::time::Instant::now();
    assert!(timeline_text(&circuit("H 16777214")).is_err());
    // Long loops are drawn once.
    let c = circuit("REPEAT 1000000000000 {\nM 0\n}\nDETECTOR rec[-7]");
    let text = timeline_text(&c).unwrap();
    assert!(text.contains("DETECTOR:D0=rec[999999999993]"), "{text}");
    assert!(start.elapsed().as_secs() < 2);
}

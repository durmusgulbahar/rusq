//! Differential tests against Stim 1.16.0.
//!
//! The fixtures in `tests/data/` are produced by `gen_fixtures.py` from Stim
//! itself. Every test reports all mismatches at once, not only the first.

use rusq_stab::circuit::Item;
use rusq_stab::gates::{self, ArgCount, Gate};
use rusq_stab::{Circuit, Stats};
use serde::Deserialize;

fn load<T: for<'de> Deserialize<'de>>(name: &str) -> T {
    let path = format!("{}/tests/data/{name}", env!("CARGO_MANIFEST_DIR"));
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
    serde_json::from_str(&text).unwrap_or_else(|e| panic!("{path}: {e}"))
}

// ------------------------------------------------------------------ fixture types

#[derive(Deserialize, Debug, PartialEq)]
#[serde(untagged)]
enum JsonItem {
    Repeat {
        repeat: u64,
        tag: String,
        body: Vec<JsonItem>,
    },
    Instruction {
        gate: String,
        tag: String,
        args: Vec<f64>,
        targets: Vec<u32>,
    },
}

#[derive(Deserialize, Debug, PartialEq, Clone, Copy)]
struct JsonStats {
    num_qubits: u64,
    num_measurements: u64,
    num_detectors: u64,
    num_observables: u64,
    num_ticks: u64,
    num_sweep_bits: u64,
}

#[derive(Deserialize)]
struct CorpusCase {
    name: String,
    text: String,
    stim_str: String,
    items: Vec<JsonItem>,
    stats: JsonStats,
}

#[derive(Deserialize)]
struct FuzzCase {
    text: String,
    ok: bool,
    #[serde(default)]
    error: String,
    #[serde(default)]
    items: Vec<JsonItem>,
    stats: Option<JsonStats>,
    #[serde(default)]
    stim_hangs: bool,
}

#[derive(Deserialize)]
struct GateCase {
    name: String,
    aliases: Vec<String>,
    args_min: u32,
    args_max: u32,
    is_noisy_gate: bool,
    is_reset: bool,
    is_single_qubit_gate: bool,
    is_two_qubit_gate: bool,
    is_unitary: bool,
    produces_measurements: bool,
    takes_measurement_record_targets: bool,
    takes_pauli_targets: bool,
}

// ------------------------------------------------------------------ helpers

fn to_json(c: &Circuit) -> Vec<JsonItem> {
    c.items()
        .map(|item| match item {
            Item::Repeat {
                count, body, tag, ..
            } => JsonItem::Repeat {
                repeat: count,
                tag: tag.to_string(),
                body: to_json(body),
            },
            Item::Instruction(inst) => JsonItem::Instruction {
                gate: inst.gate.name().to_string(),
                tag: inst.tag.to_string(),
                args: inst.args.to_vec(),
                targets: inst.targets.iter().map(|t| t.0).collect(),
            },
        })
        .collect()
}

/// True if any MPAD instruction is present (Rusq doesn't count MPAD targets as qubits; Stim does).
fn has_mpad(items: &[JsonItem]) -> bool {
    items.iter().any(|i| match i {
        JsonItem::Repeat { body, .. } => has_mpad(body),
        JsonItem::Instruction { gate, .. } => gate == "MPAD",
    })
}

/// Compares Rusq stats with Stim's. Returns a description of the differences.
fn stats_diff(ours: Stats, stim: JsonStats, items: &[JsonItem]) -> Option<String> {
    let mut d = Vec::new();
    let mut cmp = |name: &str, a: u64, b: u64| {
        if a != b {
            d.push(format!("{name}: rusq={a} stim={b}"));
        }
    };
    if !has_mpad(items) {
        cmp("num_qubits", ours.num_qubits, stim.num_qubits);
    }
    cmp(
        "num_measurements",
        ours.num_measurements,
        stim.num_measurements,
    );
    cmp("num_detectors", ours.num_detectors, stim.num_detectors);
    cmp(
        "num_observables",
        ours.num_observables,
        stim.num_observables,
    );
    cmp("num_ticks", ours.num_ticks, stim.num_ticks);
    cmp("num_sweep_bits", ours.num_sweep_bits, stim.num_sweep_bits);
    if d.is_empty() {
        None
    } else {
        Some(d.join(", "))
    }
}

fn finish(failures: Vec<String>, total: usize) {
    if !failures.is_empty() {
        let shown: Vec<_> = failures.iter().take(20).cloned().collect();
        panic!(
            "{} of {total} cases failed:\n\n{}",
            failures.len(),
            shown.join("\n\n")
        );
    }
}

// ------------------------------------------------------------------ gate table

#[test]
fn gate_table_matches_stim() {
    let cases: Vec<GateCase> = load("gates.json");
    assert_eq!(
        cases.len(),
        gates::ALL_GATES.len(),
        "Stim and Rusq have a different number of gates"
    );

    let mut failures = Vec::new();
    for case in &cases {
        let Some(g) = Gate::from_name(&case.name) else {
            failures.push(format!("{}: missing in Rusq", case.name));
            continue;
        };
        let mut check = |what: &str, ours: bool, stim: bool| {
            if ours != stim {
                failures.push(format!("{}: {what} rusq={ours} stim={stim}", case.name));
            }
        };
        check("canonical name", g.name() == case.name, true);
        check("is_noisy_gate", g.has(gates::IS_NOISY), case.is_noisy_gate);
        check("is_reset", g.has(gates::IS_RESET), case.is_reset);
        check(
            "is_single_qubit_gate",
            g.has(gates::IS_SINGLE_QUBIT_GATE),
            case.is_single_qubit_gate,
        );
        check(
            "is_two_qubit_gate",
            g.has(gates::TARGETS_PAIRS),
            case.is_two_qubit_gate,
        );
        check("is_unitary", g.has(gates::IS_UNITARY), case.is_unitary);
        check(
            "produces_measurements",
            g.has(gates::PRODUCES_RESULTS),
            case.produces_measurements,
        );
        check(
            "takes_measurement_record_targets",
            g.has(gates::CAN_TARGET_BITS) || g.has(gates::ONLY_TARGETS_MEASUREMENT_RECORD),
            case.takes_measurement_record_targets,
        );
        check(
            "takes_pauli_targets",
            g.has(gates::TARGETS_PAULI_STRING),
            case.takes_pauli_targets,
        );

        let (lo, hi) = match g.info().args {
            ArgCount::Exactly(n) => (n as u32, n as u32),
            ArgCount::ZeroOrOne => (0, 1),
            ArgCount::Any => (0, 255),
        };
        // Stim reports REPEAT as taking 0 args even though its parser skips them.
        if (lo, hi) != (case.args_min, case.args_max) {
            failures.push(format!(
                "{}: arg range rusq={lo}..={hi} stim={}..={}",
                case.name, case.args_min, case.args_max
            ));
        }

        for alias in &case.aliases {
            for spelling in [alias.clone(), alias.to_lowercase()] {
                if Gate::from_name(&spelling) != Some(g) {
                    failures.push(format!(
                        "{}: alias {spelling} doesn't resolve to it",
                        case.name
                    ));
                }
            }
        }
    }

    // Every Rusq alias must be a Stim alias too.
    for (alias, g) in gates::ALIASES {
        let stim = cases
            .iter()
            .find(|c| c.name == g.name())
            .expect("gate checked above");
        if !stim.aliases.iter().any(|a| a == alias) {
            failures.push(format!(
                "Rusq alias {alias} for {} is unknown to Stim",
                g.name()
            ));
        }
    }
    finish(failures, cases.len());
}

// ------------------------------------------------------------------ corpus

#[test]
fn corpus_parses_exactly_like_stim() {
    let cases: Vec<CorpusCase> = load("corpus.json");
    let mut failures = Vec::new();
    for case in &cases {
        let c = match Circuit::from_stim_str(&case.text) {
            Ok(c) => c,
            Err(e) => {
                failures.push(format!("[{}] Stim accepts, Rusq rejects: {e}", case.name));
                continue;
            }
        };
        if to_json(&c) != case.items {
            failures.push(format!("[{}] structure differs from Stim", case.name));
        }
        if let Some(d) = stats_diff(c.stats(), case.stats, &case.items) {
            failures.push(format!("[{}] stats differ: {d}", case.name));
        }
    }
    finish(failures, cases.len());
}

#[test]
fn corpus_round_trips_without_loss() {
    let cases: Vec<CorpusCase> = load("corpus.json");
    let mut failures = Vec::new();
    for case in &cases {
        let c =
            Circuit::from_stim_str(&case.text).expect("checked by corpus_parses_exactly_like_stim");
        let printed = c.to_stim_string();
        match Circuit::from_stim_str(&printed) {
            Ok(back) if back == c => {}
            Ok(_) => failures.push(format!(
                "[{}] print -> parse changed the circuit",
                case.name
            )),
            Err(e) => failures.push(format!(
                "[{}] printed text doesn't parse: {e}\n{printed}",
                case.name
            )),
        }
        // Printing is a fixed point.
        let again = Circuit::from_stim_str(&printed).map(|b| b.to_stim_string());
        if again.as_deref() != Ok(printed.as_str()) {
            failures.push(format!("[{}] print is not idempotent", case.name));
        }
    }
    finish(failures, cases.len());
}

/// Where Stim's printing is lossless, Rusq prints the very same text.
/// Where it is lossy, Rusq keeps the exact value and Stim's text is within its 6 digits.
#[test]
fn printing_matches_stim_where_stim_is_lossless() {
    let cases: Vec<CorpusCase> = load("corpus.json");
    let mut failures = Vec::new();
    let (mut same, mut stim_lossy) = (0, 0);
    for case in &cases {
        let c = Circuit::from_stim_str(&case.text).unwrap();
        let from_stim_text =
            Circuit::from_stim_str(&case.stim_str).expect("Stim's own output must parse");
        if from_stim_text == c {
            same += 1;
            if c.to_stim_string() != case.stim_str {
                failures.push(format!(
                    "[{}] text differs from Stim:\n--- rusq\n{}\n--- stim\n{}",
                    case.name,
                    c.to_stim_string(),
                    case.stim_str
                ));
            }
        } else {
            stim_lossy += 1;
            if !approx_equal(&to_json(&from_stim_text), &to_json(&c), 5e-6) {
                failures.push(format!(
                    "[{}] Stim's text differs by more than rounding",
                    case.name
                ));
            }
        }
    }
    println!("identical text: {same}, Stim's text lost precision: {stim_lossy}");
    assert!(
        stim_lossy > 0,
        "corpus should contain arguments Stim can't print exactly"
    );
    finish(failures, cases.len());
}

fn approx_equal(a: &[JsonItem], b: &[JsonItem], rel: f64) -> bool {
    a.len() == b.len()
        && a.iter().zip(b).all(|pair| match pair {
            (
                JsonItem::Repeat {
                    repeat: r1,
                    tag: t1,
                    body: b1,
                },
                JsonItem::Repeat {
                    repeat: r2,
                    tag: t2,
                    body: b2,
                },
            ) => r1 == r2 && t1 == t2 && approx_equal(b1, b2, rel),
            (
                JsonItem::Instruction {
                    gate: g1,
                    tag: t1,
                    args: a1,
                    targets: x1,
                },
                JsonItem::Instruction {
                    gate: g2,
                    tag: t2,
                    args: a2,
                    targets: x2,
                },
            ) => {
                g1 == g2
                    && t1 == t2
                    && x1 == x2
                    && a1.len() == a2.len()
                    && a1
                        .iter()
                        .zip(a2)
                        .all(|(p, q)| (p - q).abs() <= rel * p.abs().max(q.abs()))
            }
            _ => false,
        })
}

// ------------------------------------------------------------------ fuzz

/// Thousands of randomly mutated circuits: Rusq must accept exactly what Stim
/// accepts, with the same structure, and reject everything Stim rejects.
#[test]
fn fuzz_verdicts_match_stim() {
    let cases: Vec<FuzzCase> = load("fuzz.json");
    let mut failures = Vec::new();
    let mut hangs = 0;
    for case in &cases {
        hangs += case.stim_hangs as usize;
        match (Circuit::from_stim_str(&case.text), case.ok) {
            (Ok(c), true) => {
                if to_json(&c) != case.items {
                    failures.push(format!("{:?}: structure differs from Stim", case.text));
                }
                if let Some(d) = stats_diff(c.stats(), case.stats.unwrap(), &case.items) {
                    failures.push(format!("{:?}: stats differ: {d}", case.text));
                }
            }
            (Err(_), false) => {}
            (Ok(c), false) => failures.push(format!(
                "{:?}: Stim rejects ({}), Rusq accepts as {:?}",
                case.text,
                case.error,
                c.to_stim_string()
            )),
            (Err(e), true) => {
                failures.push(format!("{:?}: Stim accepts, Rusq rejects: {e}", case.text))
            }
        }
    }
    assert!(
        hangs >= 5,
        "fixture should include the inputs Stim hangs on"
    );
    finish(failures, cases.len());
}

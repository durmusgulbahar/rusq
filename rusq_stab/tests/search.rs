//! Searches for undetectable logical errors, and errors explained by faults.
//!
//! - Against Stim, text for text: `tests/data/search.json` from `gen_search_fixtures.py`
//!   (QEC circuits, random noisy circuits and random models).
//! - Without Stim: the searches and the SAT problems against trying every set of errors,
//!   and every explained fault against a simulation of just that fault.

use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};
use rusq_stab::circuit::count_results;
use rusq_stab::dem::explain::search_options;
use rusq_stab::dem::{OBSERVABLE_BIT, is_detector};
use rusq_stab::search::{likeliest_error_sat_problem, shortest_error_sat_problem};
use rusq_stab::{
    Circuit, Dem, DemInstruction, Fault, Gate, Item, SearchLimits, detector_error_model,
    explain_errors, explain_shortest_graphlike_error, explain_undetectable_logical_error,
    sample_detectors, shortest_graphlike_error, undetectable_logical_error,
};
use serde_json::Value;
use std::collections::BTreeSet;
use std::fmt::Display;

fn load() -> Value {
    let path = format!("{}/tests/data/search.json", env!("CARGO_MANIFEST_DIR"));
    serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
}

fn text<T: Display>(list: Result<Vec<T>, String>) -> Option<String> {
    let lines: Vec<String> = list.ok()?.iter().map(T::to_string).collect();
    Some(lines.join("\n"))
}

fn limits(max_detection_events: usize, max_error_degree: usize, shrink: bool) -> SearchLimits {
    SearchLimits {
        max_detection_events,
        max_error_degree,
        only_shrinking: shrink,
    }
}

// ------------------------------------------------------------------ against Stim

#[test]
fn circuits_match_stim() {
    let data = load();
    let cases = data["circuits"].as_array().unwrap();
    assert!(cases.len() >= 300);
    let mut sat_problems = 0;
    for case in cases {
        let source = case["text"].as_str().unwrap();
        let c = Circuit::from_stim_str(source).unwrap();
        let same = |key: &str, ours: Option<String>| {
            assert_eq!(ours.as_deref(), case[key].as_str(), "{key} of\n{source}");
        };
        same("all", text(explain_errors(&c, None, false)));
        same("one", text(explain_errors(&c, None, true)));
        let graphlike = |ignore, one| text(explain_shortest_graphlike_error(&c, ignore, one));
        same("graphlike", graphlike(true, false));
        same("graphlike_decomposed", graphlike(false, true));
        let l = &case["limits"];
        let l = limits(
            l[0].as_u64().unwrap() as usize,
            l[1].as_u64().unwrap() as usize,
            l[2].as_bool().unwrap(),
        );
        let undetectable = explain_undetectable_logical_error(&c, &l, false);
        same("undetectable", text(undetectable));
        let Ok(dem) = detector_error_model(&c, &search_options()) else {
            assert!(case["shortest_sat"].is_null()); // a detector without a fixed value
            continue;
        };
        for (key, ours) in [
            ("shortest_sat", shortest_error_sat_problem(&dem)),
            ("likeliest_sat", likeliest_error_sat_problem(&dem, 100)),
        ] {
            if !case[key].is_null() {
                same(key, Some(ours.unwrap()));
                sat_problems += 1;
            }
        }
    }
    assert!(sat_problems > 300, "{sat_problems}");
}

#[test]
fn models_match_stim() {
    let data = load();
    let cases = data["models"].as_array().unwrap();
    assert!(cases.len() >= 400);
    for case in cases {
        let source = case["text"].as_str().unwrap();
        let dem = Dem::from_dem_str(source).unwrap();
        for (key, ignore) in [("graphlike", true), ("graphlike_decomposed", false)] {
            let ours = shortest_graphlike_error(&dem, ignore).ok();
            let ours = ours.map(|d| d.to_string());
            assert_eq!(ours.as_deref(), case[key].as_str(), "{key} of\n{source}");
        }
    }
}

// ------------------------------------------------------------------ every set of errors

/// Bit masks of the detectors and observables of each error, and its probability.
type Errors = Vec<(u64, u64, f64)>;

fn masks(dem: &Dem) -> Errors {
    let mut out = Vec::new();
    for i in &dem.instructions {
        if let DemInstruction::Error {
            probability,
            targets,
            ..
        } = i
        {
            let (mut d, mut o) = (0, 0);
            for &t in targets {
                if is_detector(t) {
                    d ^= 1 << t;
                } else {
                    o ^= 1 << (t & !OBSERVABLE_BIT);
                }
            }
            out.push((d, o, *probability));
        }
    }
    out
}

/// The least cost of a set of errors that flips an observable and fires no detector.
fn cheapest(errors: &Errors, cost: impl Fn(&[bool]) -> u64) -> Option<u64> {
    let sets = (0..1u32 << errors.len()).map(|set| -> Vec<bool> {
        let in_set = |i| set >> i & 1 == 1;
        (0..errors.len()).map(in_set).collect()
    });
    sets.filter(|set| {
        let chosen = errors.iter().zip(set).filter(|(_, s)| **s);
        let (d, o) = chosen.fold((0, 0), |(d, o), (e, _)| (d ^ e.0, o ^ e.1));
        d == 0 && o != 0
    })
    .map(|set| cost(&set))
    .min()
}

fn size(set: &[bool]) -> u64 {
    set.iter().filter(|&&s| s).count() as u64
}

/// A random model of up to `errors` errors with at most `degree` detectors each.
fn random_model(rng: &mut StdRng, errors: usize, detectors: u64, degree: usize) -> Dem {
    let mut out = Vec::new();
    for _ in 0..rng.gen_range(1..=errors) {
        let mut targets: BTreeSet<u64> = (0..rng.gen_range(0..=degree))
            .map(|_| rng.gen_range(0..detectors))
            .collect();
        if targets.is_empty() || rng.gen_bool(0.3) {
            targets.insert(OBSERVABLE_BIT | rng.gen_range(0..2));
        }
        out.push(DemInstruction::Error {
            probability: [0.01, 0.1, 0.3, 0.5, 0.8][rng.gen_range(0..5)],
            targets: targets.into_iter().collect(),
            tag: String::new(),
        });
    }
    Dem { instructions: out }
}

/// Checks that `found` is a set of errors of the model without symptoms but for a logical
/// flip, and gives its size.
fn checked_size(found: &Dem, model: &Errors) -> u64 {
    let used = masks(found);
    let distinct: BTreeSet<(u64, u64)> = used.iter().map(|&(d, o, _)| (d, o)).collect();
    assert_eq!(distinct.len(), used.len(), "an error is used twice");
    let known = |e: &(u64, u64)| model.iter().any(|m| (m.0, m.1) == *e);
    assert!(distinct.iter().all(known));
    let (d, o) = used.iter().fold((0, 0), |(d, o), e| (d ^ e.0, o ^ e.1));
    assert!(d == 0 && o != 0);
    used.len() as u64
}

#[test]
fn searches_find_the_smallest_set() {
    let mut rng = StdRng::seed_from_u64(1);
    let (mut found, mut none, mut longest) = (0, 0, 0);
    for _ in 0..3000 {
        let dem = random_model(&mut rng, 11, 6, 3);
        let errors = masks(&dem);
        let least = cheapest(&errors, size);
        // Without limits the search is exact.
        let exact = undetectable_logical_error(&dem, &limits(99, 99, false));
        assert_eq!(
            exact.as_ref().ok().map(|d| checked_size(d, &errors)),
            least,
            "{dem}"
        );
        // With limits it can only find larger sets, or none.
        let l = limits(rng.gen_range(1..4), rng.gen_range(1..4), rng.gen_bool(0.5));
        if let Ok(d) = undetectable_logical_error(&dem, &l) {
            assert!(checked_size(&d, &errors) >= least.unwrap(), "{dem}");
        }
        let graphlike = errors.iter().filter(|e| e.0.count_ones() <= 2);
        let graphlike: Errors = graphlike.copied().collect();
        let ours = shortest_graphlike_error(&dem, true).ok();
        let ours = ours.map(|d| checked_size(&d, &graphlike));
        assert_eq!(ours, cheapest(&graphlike, size), "{dem}");
        match least {
            Some(n) => (found, longest) = (found + 1, longest.max(n)),
            None => none += 1,
        }
    }
    assert!(
        found > 1000 && none > 300 && longest >= 4,
        "{found} {none} {longest}"
    );
}

/// The least weight of violated clauses, by trying every assignment. None if the hard
/// clauses cannot be satisfied.
fn solve(wcnf: &str) -> Option<u64> {
    let numbers = |line: &str| -> Vec<i64> {
        let words = line.split_whitespace();
        words.filter_map(|w| w.parse().ok()).collect()
    };
    let mut lines = wcnf.lines();
    let header = numbers(lines.next().unwrap());
    let clauses: Vec<Vec<i64>> = lines.map(numbers).collect();
    let (variables, hard) = (header[0], header[2]);
    assert_eq!(clauses.len() as i64, header[1], "{wcnf}");
    let mut parsed = Vec::new();
    for c in &clauses {
        let (weight, literals) = (c[0], &c[1..c.len() - 1]);
        assert!(weight > 0 && c.last() == Some(&0) && !literals.is_empty());
        let (mut yes, mut no) = (0u32, 0u32);
        for l in literals {
            assert!((1..=variables).contains(&l.abs()), "{wcnf}");
            *(if *l > 0 { &mut yes } else { &mut no }) |= 1 << (l.abs() - 1);
        }
        parsed.push((weight, yes, no));
    }
    let soft: i64 = parsed.iter().map(|c| c.0).filter(|w| *w < hard).sum();
    assert!(soft < hard, "a hard clause is cheaper than the soft ones");
    let cost = |x: u32| {
        let violated = parsed
            .iter()
            .filter(|(_, yes, no)| x & yes == 0 && !x & no == 0);
        violated.map(|c| c.0).sum::<i64>()
    };
    let best = (0..1u32 << variables).map(cost).min().unwrap();
    (best < hard).then_some(best as u64)
}

#[test]
fn sat_problems_have_the_right_optimum() {
    let mut rng = StdRng::seed_from_u64(2);
    let (mut solved, mut without) = (0, 0);
    while solved < 400 {
        let dem = random_model(&mut rng, 6, 3, 2);
        let shortest = shortest_error_sat_problem(&dem).unwrap();
        let variables = shortest.split(' ').nth(2).unwrap();
        if variables.parse::<u32>().unwrap() > 14 {
            continue; // too many to try
        }
        let errors = masks(&dem);
        let least = cheapest(&errors, size);
        assert_eq!(solve(&shortest), least, "{dem}\n{shortest}");
        // Errors likelier than not cost something if they do NOT happen.
        let odds = |p: f64| ((1.0 - p) / p).ln();
        let largest = errors.iter().map(|e| odds(e.2).abs()).fold(0.0, f64::max);
        let weight = |p: f64| (odds(p).abs() / largest * 1000.0).round() as u64;
        let likeliest = likeliest_error_sat_problem(&dem, 1000).unwrap();
        if largest > 0.0 {
            let cost = |set: &[bool]| {
                let paid = errors.iter().zip(set).filter(|(e, s)| **s != (e.2 > 0.5));
                paid.map(|(e, _)| weight(e.2)).sum()
            };
            let least = cheapest(&errors, cost);
            assert_eq!(solve(&likeliest), least, "{dem}\n{likeliest}");
        }
        solved += 1;
        without += least.is_none() as u32;
    }
    assert!(without > 40 && without < 360, "{without}");
}

// ------------------------------------------------------------------ simulated faults

/// The circuit without noise and loops, as text, but with the Paulis of `fault` applied
/// where it says, and the measurements in each detector and observable.
struct Injected<'a> {
    fault: &'a Fault,
    text: String,
    measurements: u64,
    detectors: Vec<BTreeSet<u64>>,
    observables: Vec<BTreeSet<u64>>,
    hits: usize,
}

fn toggle(set: &mut BTreeSet<u64>, x: u64) {
    if !set.remove(&x) {
        set.insert(x);
    }
}

impl Injected<'_> {
    fn block(&mut self, circuit: &Circuit, stack: &mut Vec<(usize, u64)>, iteration: u64) {
        for (index, item) in circuit.items().enumerate() {
            stack.push((index, iteration));
            match item {
                Item::Repeat { count, body, .. } => {
                    (0..count).for_each(|i| self.block(body, stack, i));
                }
                Item::Instruction(inst) => {
                    let place = self.fault.stack.iter();
                    let place: Vec<_> = place.map(|f| (f.instruction, f.iteration)).collect();
                    let here = place == *stack;
                    let targets: Vec<String> = inst.targets.iter().map(|t| t.to_string()).collect();
                    let (name, targets) = (inst.gate.name(), targets.join(" "));
                    if here {
                        assert_eq!(self.fault.gate, inst.gate);
                        let shown = &inst.targets[self.fault.target_range.clone()];
                        assert!(self.fault.targets.iter().map(|t| &t.target).eq(shown));
                        let paulis = self.fault.flipped_paulis.iter();
                        let paulis: Vec<String> = paulis.map(|t| t.target.to_string()).collect();
                        self.text += &format!("E(1) {}\n", paulis.join(" "));
                        self.hits += 1;
                    }
                    match inst.gate {
                        Gate::HeraldedErase | Gate::HeraldedPauliChannel1 => {
                            let zeros = "0 ".repeat(inst.targets.len());
                            self.text += &format!("MPAD {zeros}\n");
                        }
                        Gate::Detector | Gate::ObservableInclude => {
                            self.text += name;
                            let set = if inst.gate == Gate::Detector {
                                self.detectors.push(BTreeSet::new());
                                self.detectors.last_mut().unwrap()
                            } else {
                                let k = inst.args[0] as usize;
                                self.text += &format!("({k})");
                                self.observables
                                    .resize(self.observables.len().max(k + 1), BTreeSet::new());
                                &mut self.observables[k]
                            };
                            for t in inst.targets {
                                toggle(set, self.measurements - t.value() as u64);
                            }
                            self.text += &format!(" {targets}\n");
                        }
                        g if g.has(rusq_stab::gates::IS_NOISY)
                            && !g.has(rusq_stab::gates::PRODUCES_RESULTS) => {}
                        _ => self.text += &format!("{name} {targets}\n"),
                    }
                    self.measurements += count_results(&inst);
                }
            }
            stack.pop();
        }
    }
}

/// What a simulation of the fault flips: detectors, then observables, in Stim's encoding.
fn simulated(circuit: &Circuit, fault: &Fault) -> Vec<u64> {
    let mut i = Injected {
        fault,
        text: String::new(),
        measurements: 0,
        detectors: Vec::new(),
        observables: Vec::new(),
        hits: 0,
    };
    i.block(circuit, &mut Vec::new(), 0);
    assert_eq!(i.hits, 1, "{fault}");
    let noiseless = Circuit::from_stim_str(&i.text).unwrap();
    let shots = sample_detectors(&noiseless, 64, 3).unwrap();
    let flipped = |count: u64, records: &BTreeSet<u64>| {
        assert!(count == 0 || count == 64, "not deterministic");
        let m = fault.flipped_measurement.as_ref();
        (count == 64) != m.is_some_and(|m| records.contains(&m.record_index))
    };
    let detectors = i.detectors.iter().enumerate();
    let detectors = detectors.filter(|(d, r)| flipped(shots.parity_count(&[*d], &[]), r));
    let observables = i.observables.iter().enumerate();
    let observables = observables.filter(|(k, r)| flipped(shots.parity_count(&[], &[*k]), r));
    let mut out: Vec<u64> = detectors.map(|(d, _)| d as u64).collect();
    out.extend(observables.map(|(k, _)| k as u64 | OBSERVABLE_BIT));
    out
}

/// Every reported fault, on its own, has exactly the symptoms it is listed under.
#[test]
fn explained_faults_have_their_symptoms_when_simulated() {
    let data = load();
    let (mut faults, mut looped, mut measured) = (0, 0, 0);
    for case in data["circuits"].as_array().unwrap() {
        let c = Circuit::from_stim_str(case["text"].as_str().unwrap()).unwrap();
        if detector_error_model(&c, &search_options()).is_err() {
            continue; // a detector without a fixed value
        }
        for e in explain_errors(&c, None, c.stats().num_detectors > 20).unwrap() {
            let symptoms: Vec<u64> = e.symptoms.iter().map(|s| s.target).collect();
            for f in &e.faults {
                assert_eq!(simulated(&c, f), symptoms, "{e}\n{}", c.to_stim_string());
                faults += 1;
                looped += (f.stack.len() > 1) as u32;
                measured += f.flipped_measurement.is_some() as u32;
            }
        }
    }
    assert!(
        faults > 3000 && looped > 1000 && measured > 1000,
        "{faults} {looped} {measured}"
    );
}

// ------------------------------------------------------------------ edge cases

#[test]
fn filter_lists_exactly_the_errors_asked_for() {
    let c = Circuit::from_stim_str(
        "R 0 1\nX_ERROR[data](0.1) 0 1\nM(0.2) 0 1\nDETECTOR(4, 5) rec[-1]\nDETECTOR rec[-2]\n\
         OBSERVABLE_INCLUDE(3) rec[-2]",
    )
    .unwrap();
    let explain = |filter: &str| {
        let dem = Dem::from_dem_str(filter).unwrap();
        explain_errors(&c, Some(&dem), false).unwrap()
    };
    // Parts are joined, targets that occur twice cancel, probabilities do not matter.
    let found = explain("error(0) D1 ^ L3 D0 D0\nerror(0.1) D7");
    assert_eq!(found.len(), 2);
    assert_eq!(found[0].symptoms.len(), 2);
    assert_eq!(found[0].faults.len(), 2);
    assert_eq!(found[0].faults[1].tag, "data");
    assert!(found[1].faults.is_empty());
    assert!(
        found[1]
            .to_string()
            .contains("[no single circuit error had these exact symptoms]")
    );
    assert!(explain("").is_empty());
    let all = explain_errors(&c, None, false).unwrap();
    assert_eq!(all[0].symptoms[0].coords, [4.0, 5.0]);
    assert_eq!(all.len(), 2);
}

/// Stim leaves out the noise of `MPAD`; we report it.
#[test]
fn padding_noise_is_explained() {
    let c = Circuit::from_stim_str("MPAD(0.1) 0 1\nDETECTOR rec[-2]").unwrap();
    let found = explain_errors(&c, None, false).unwrap();
    assert_eq!(found.len(), 1);
    let fault = &found[0].faults[0];
    let m = fault.flipped_measurement.as_ref().unwrap();
    assert_eq!((m.record_index, m.observable.len()), (0, 0));
    assert_eq!(fault.target_range, 0..1);
}

/// A detector that occurs twice in an error cancels. Stim 1.16 counts it twice.
#[test]
fn repeated_detectors_cancel() {
    let dem = Dem::from_dem_str("error(0.1) D0 D1 L0 D1\nerror(0.1) D0 D2 D2").unwrap();
    let found = shortest_graphlike_error(&dem, true).unwrap();
    assert_eq!(found.to_string(), "error(1) D0\nerror(1) D0 L0");
}

#[test]
fn unusable_input_is_refused() {
    let error = |r: Result<Dem, String>| r.unwrap_err();
    let dem = |text: &str| Dem::from_dem_str(text).unwrap();
    let nothing = error(shortest_graphlike_error(&dem("error(0.1) D0"), true));
    assert!(nothing.contains("no "), "{nothing}");
    let e = error(shortest_graphlike_error(&dem("error(0.1) D0 D1 D2"), false));
    assert!(e.contains("more than two"), "{e}");
    let many: String = (0..129)
        .map(|k| format!("error(0.1) D{k} L{k}\n"))
        .collect();
    let e = error(shortest_graphlike_error(&dem(&many), true));
    assert!(e.contains("129 observables"), "{e}");
    assert!(shortest_graphlike_error(&dem("error(0.1) D99999999999 L0"), true).is_err());
    assert!(likeliest_error_sat_problem(&dem("error(0.1) L0"), 0).is_err());
    // A circuit that is not valid, and one with far too much to walk through.
    let bad = Circuit::from_stim_str("DETECTOR rec[-1]").unwrap();
    assert!(explain_errors(&bad, None, false).is_err());
    let huge =
        "REPEAT 1000000000 {\nREPEAT 1000000000 {\nX_ERROR(0.1) 0\n}\n}\nM 0\nDETECTOR rec[-1]";
    let huge = Circuit::from_stim_str(huge).unwrap();
    let start = std::time::Instant::now();
    assert!(explain_errors(&huge, None, false).is_err());
    assert!(start.elapsed().as_secs() < 2);
}

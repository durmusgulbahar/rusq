//! Pauli strings and tableaus, checked without Stim: products against matrices, circuits
//! against the stabilizer simulator, random tableaus against the known number of Clifford
//! operations. (The comparison with Stim is in `rusq_py/tests`.)

use rusq_stab::pauli::Ignore;
use rusq_stab::rng::Rng;
use rusq_stab::tableau::Term;
use rusq_stab::{Circuit, PauliString, Tableau, TableauSim};
use std::collections::HashMap;

fn p(text: &str) -> PauliString {
    text.parse().unwrap()
}

/// A Pauli string as a matrix with entries i^k: for each column, the row of its only
/// entry, and k.
fn matrix(p: &PauliString) -> Vec<(usize, u8)> {
    let column = |c: usize| {
        let (mut row, mut k) = (c, p.phase());
        for q in 0..p.len() {
            let one = c >> q & 1 == 1;
            // X|b> = |!b>, Z|b> = (-1)^b |b>, Y|0> = i|1>, Y|1> = -i|0>
            match p.get(q) {
                (false, false) => {}
                (true, false) => row ^= 1 << q,
                (false, true) => k += 2 * one as u8,
                (true, true) => {
                    row ^= 1 << q;
                    k += if one { 3 } else { 1 };
                }
            }
        }
        (row, k % 4)
    };
    (0..1 << p.len()).map(column).collect()
}

fn random(len: usize, rng: &mut Rng) -> PauliString {
    let mut p = PauliString::random(len, rng);
    p.set_phase((rng.next_u64() % 4) as u8);
    p
}

#[test]
fn products_are_matrix_products() {
    let mut rng = Rng::new(1);
    for _ in 0..3000 {
        let n = 1 + (rng.next_u64() % 4) as usize;
        let (a, b) = (random(n, &mut rng), random(n, &mut rng));
        let (ma, mb) = (matrix(&a), matrix(&b));
        let product = |x: &[(usize, u8)], y: &[(usize, u8)]| -> Vec<(usize, u8)> {
            let entry = |&(r, k): &(usize, u8)| (x[r].0, (x[r].1 + k) % 4);
            y.iter().map(entry).collect()
        };
        assert_eq!(matrix(&(&a * &b)), product(&ma, &mb), "{a} * {b}");
        assert_eq!(a.commutes(&b), product(&ma, &mb) == product(&mb, &ma));
        let weight = (0..n).filter(|&q| a.get(q) != (false, false)).count();
        assert_eq!(a.weight(), weight);
        assert_eq!(p(&a.to_string()), a);
    }
}

#[test]
fn long_strings_and_different_lengths() {
    let mut rng = Rng::new(2);
    for n in [63, 64, 65, 200] {
        let (a, b) = (random(n, &mut rng), random(n + 70, &mut rng));
        let ab = &a * &b;
        assert_eq!(ab.len(), n + 70);
        assert_eq!(&ab * &b, {
            // b*b is its sign squared.
            let mut a = a.clone().padded(n + 70);
            a.set_phase(a.phase() + 2 * b.phase());
            a
        });
        let ba = &b * &a;
        assert_eq!(a.commutes(&b), ab == ba);
        assert!(a.commutes(&b) || ab == -ba);
    }
}

#[test]
fn text() {
    for (text, expected) in [
        ("xYz_I", "+XYZ__"),
        ("", "+"),
        ("-", "-"),
        ("iX", "+iX"),
        ("-iX2*Z0", "-iZ_X"),
        ("X1*Y1", "+i_Z"),
        ("Z0*I3", "+Z___"),
    ] {
        assert_eq!(p(text).to_string(), expected);
    }
    for bad in [
        "+-X",
        "XQ",
        "X*Y",
        "1X",
        "X1*",
        "X-1",
        "X1Z2",
        "X99999999999",
        "X16777216",
        "ü",
    ] {
        assert!(bad.parse::<PauliString>().is_err(), "{bad}");
    }
}

const GATES_1: [&str; 6] = ["H", "S", "SQRT_X", "C_XYZ", "Y", "H_NXZ"];
const GATES_2: [&str; 6] = ["CX", "YCZ", "ISWAP", "SQRT_YY_DAG", "CZSWAP", "SWAP"];

fn random_circuit(n: usize, gates: usize, rng: &mut Rng) -> Circuit {
    let mut text = format!("I {}\n", n - 1);
    let mut below = |k: usize| (rng.next_u64() % k as u64) as usize;
    for _ in 0..gates {
        let (g, a, b) = (below(6), below(n), below(n - 1));
        let b = if b >= a { b + 1 } else { b };
        text += &match below(5) {
            0 | 1 => format!("{} {a}\n", GATES_1[g]),
            2 | 3 => format!("{} {a} {b}\n", GATES_2[g]),
            _ => format!("REPEAT 3 {{\nSPP X{a}*!Z{b} Y{b}\nSPP_DAG Y{a}\n}}\n"),
        };
    }
    Circuit::from_stim_str(&text).unwrap()
}

/// <P> in the state a circuit makes from |0...0>: -1, 0 or 1.
fn expectation(circuit: &Circuit, p: &PauliString) -> i8 {
    let mut sim = TableauSim::new(p.len(), None);
    sim.run(circuit).unwrap();
    let factor = |q: usize| -> Term { (q, p.get(q).0, p.get(q).1) };
    let factors: Vec<Term> = (0..p.len()).map(factor).filter(|t| t.1 || t.2).collect();
    let sign = if p.phase() == 2 { -1 } else { 1 };
    sign * sim.expectation(&factors)
}

#[test]
fn circuits_against_the_stabilizer_simulator() {
    let mut rng = Rng::new(3);
    let mut definite = 0;
    for _ in 0..600 {
        let n = 2 + (rng.next_u64() % 5) as usize;
        let first = random_circuit(n, 8, &mut rng);
        let c = random_circuit(n, 6, &mut rng);
        let mut both = first.clone();
        both.extend(&c);
        let t = Tableau::from_circuit(&c).unwrap();
        // Stabilizers of the first state, so that expectations are not all 0.
        let before = Tableau::from_circuit(&first).unwrap();
        let mut s = before.z_output(0).clone();
        for q in 1..n {
            if rng.next_u64() & 1 == 1 {
                s *= before.z_output(q);
            }
        }
        for s in [s, PauliString::random(n, &mut rng)] {
            let after = s.after(&c).unwrap();
            assert_eq!(expectation(&first, &s), expectation(&both, &after));
            assert_eq!(after.before(&c).unwrap(), s);
            assert_eq!(t.apply(&s).unwrap(), after);
            definite += (expectation(&first, &s) != 0) as u32;
        }
        // Y = iXZ
        let mut y = PauliString::identity(n);
        y.set(n - 1, true, true);
        assert_eq!(t.y_output(n - 1), y.after(&c).unwrap());
    }
    assert!(definite >= 600);
}

#[test]
fn tableau_algebra() {
    let mut rng = Rng::new(4);
    for k in 0..200 {
        let n = 1 + k % 9;
        let (a, b) = (Tableau::random(n, &mut rng), Tableau::random(n, &mut rng));
        let s = random(n, &mut rng);
        let ab = a.then(&b).unwrap();
        assert_eq!(
            ab.apply(&s).unwrap(),
            b.apply(&a.apply(&s).unwrap()).unwrap()
        );
        assert_eq!(a.then(&a.inverse()).unwrap(), Tableau::identity(n));
        assert_eq!(a.inverse().then(&a).unwrap(), Tableau::identity(n));
        let circuit = a.to_circuit();
        assert_eq!(Tableau::from_circuit(&circuit).unwrap(), a);
        let rows =
            |f: fn(&Tableau, usize) -> &PauliString| (0..n).map(|q| f(&a, q).clone()).collect();
        let (xs, zs) = (rows(Tableau::x_output), rows(Tableau::z_output));
        assert_eq!(Tableau::from_outputs(xs, zs).unwrap(), a);
    }
    // More than one word per row.
    let big = Tableau::random(130, &mut rng);
    assert_eq!(big.then(&big.inverse()).unwrap(), Tableau::identity(130));
    assert_eq!(Tableau::from_circuit(&big.to_circuit()).unwrap(), big);
    assert!(big.then(&Tableau::identity(3)).is_err());
    assert!(big.apply(&p("X")).is_err());
}

/// There are 24 Clifford operations on one qubit and 11520 on two; each comes up as often
/// as the others.
#[test]
fn random_tableaus_are_uniform() {
    let mut rng = Rng::new(5);
    for (n, number, samples) in [(1, 24, 24_000), (2, 11_520, 230_400)] {
        let mut counts: HashMap<String, u32> = HashMap::new();
        for _ in 0..samples {
            *counts
                .entry(Tableau::random(n, &mut rng).to_string())
                .or_default() += 1;
        }
        assert_eq!(counts.len(), number);
        let mean = samples as f64 / number as f64;
        let chi2: f64 = counts
            .values()
            .map(|&c| (c as f64 - mean).powi(2) / mean)
            .sum();
        let freedom = (number - 1) as f64;
        assert!(
            (chi2 - freedom).abs() < 5.0 * (2.0 * freedom).sqrt(),
            "{chi2}"
        );
    }
}

#[test]
fn stabilizers() {
    let mut rng = Rng::new(6);
    for k in 0..300 {
        let n = 1 + k % 7;
        let t = Tableau::random(n, &mut rng);
        let all: Vec<PauliString> = (0..n).map(|q| t.z_output(q).clone()).collect();
        let made = Tableau::from_stabilizers(&all, false, false).unwrap();
        assert!((0..n).all(|q| *made.z_output(q) == all[q]));
        // Some of them, with a product of two in between that adds nothing.
        let some = &all[..n.div_ceil(2)];
        let mut more = some.to_vec();
        more.insert(more.len() / 2 + 1, &all[0] * &some[some.len() / 2]);
        let made = Tableau::from_stabilizers(&more, true, true).unwrap();
        for s in some {
            // Each is a product of Z outputs with sign +1.
            let inside = made.inverse().apply(s).unwrap();
            assert_eq!(inside.phase(), 0);
            assert!((0..n).all(|q| !inside.get(q).0 && (q < some.len() || !inside.get(q).1)));
        }
    }
    let refused = |list: &[&str], redundant, underconstrained| {
        let list: Vec<PauliString> = list.iter().map(|s| p(s)).collect();
        Tableau::from_stabilizers(&list, redundant, underconstrained).unwrap_err()
    };
    assert!(refused(&["ZZ", "X_"], true, true).contains("0 and 1 anticommute"));
    assert!(refused(&["ZZ", "XX", "YY"], true, true).contains("2 contradicts"));
    assert!(refused(&["ZZ", "XX", "-YY"], false, true).contains("2 is redundant"));
    assert!(refused(&["ZZ"], true, false).contains("do not fix"));
    assert!(refused(&["iZ"], true, true).contains("imaginary"));
}

#[test]
fn what_has_no_definite_value_is_refused() {
    let circuit = |c: &str| Circuit::from_stim_str(c).unwrap();
    for (s, c, after, before) in [
        ("X", "M 0", None, None),
        ("Z", "M 0", Some("+Z"), Some("+Z")),
        ("Z", "R 0", None, Some("+_")),
        ("X", "MRX 0", None, Some("+_")),
        ("Y", "RY 0", None, Some("+_")),
        ("_", "MR 0", Some("+_"), Some("+_")),
        ("XX", "MZZ 0 1", Some("+XX"), Some("+XX")),
        ("X_", "MZZ 0 1", None, None),
        ("ZZ", "MPP X0*X1 !Z0", Some("+ZZ"), Some("+ZZ")),
        ("Z", "X_ERROR(0.1) 0", None, None),
        ("Z_", "X_ERROR(0.1) 1", Some("+Z_"), Some("+Z_")),
        ("Z", "HERALDED_ERASE(0.1) 0", None, None),
        ("Z", "H 1", None, None),
        ("X", "CX rec[-1] 0", Some("+X"), Some("+X")),
        ("Z", "CX rec[-1] 0", None, None),
        ("X", "CZ 0 sweep[1]", None, None),
        ("Y", "CY rec[-1] 0", Some("+Y"), Some("+Y")),
        ("Z", "YCZ 0 sweep[1]", None, None),
        ("X", "CY sweep[0] 0", None, None),
        (
            "X",
            "TICK\nDETECTOR(3)\nQUBIT_COORDS(1) 5\nMPAD 1",
            Some("+X"),
            Some("+X"),
        ),
        ("X", "MPAD(0.1) 0", Some("+X"), Some("+X")),
        ("X", "I_ERROR(0.1) 0", Some("+X"), Some("+X")),
        ("X", "I_ERROR(0.1) 1", None, None),
        ("Z", "SPP X0", Some("-Y"), Some("+Y")),
    ] {
        let c = circuit(c);
        let text = |r: Result<PauliString, String>| r.ok().map(|p| p.to_string());
        assert_eq!(text(p(s).after(&c)).as_deref(), after, "{s} after {c}");
        assert_eq!(text(p(s).before(&c)).as_deref(), before, "{s} before {c}");
    }
    let e = p("X").after(&circuit("H 0\nR 0")).unwrap_err();
    assert_eq!(
        e,
        "+Z has no definite value across 'R' (line 2): a reset loses it"
    );

    let bad = |text: &str| Tableau::from_circuit(&circuit(text)).unwrap_err();
    assert!(bad("H 0\nM 0").contains("line 2: 'M' is a measurement"));
    assert!(bad("X_ERROR(0.1) 0").contains("noise"));
    assert!(bad("M(0.1) 0").contains("noise"));
    assert!(bad("R 0").contains("a reset"));
    assert!(bad("CX rec[-1] 0").contains("depends on a result"));
    let ignore = Ignore {
        noise: true,
        measurement: true,
        reset: true,
    };
    let c = circuit("H 0\nM(0.1) 0\nR 0\nX_ERROR(0.1) 0");
    let t = Tableau::from_circuit_ignoring(&c, ignore).unwrap();
    assert_eq!(t, Tableau::from_circuit(&circuit("H 0")).unwrap());

    let outputs = |xs: &[&str], zs: &[&str]| {
        let all = |v: &[&str]| v.iter().map(|s| p(s)).collect();
        Tableau::from_outputs(all(xs), all(zs))
    };
    assert!(outputs(&["X"], &["X"]).is_err());
    assert!(outputs(&["X_", "_X"], &["Z_", "ZZ"]).is_err());
    assert!(outputs(&["X_"], &["Z_"]).is_err());
    assert!(outputs(&["iX"], &["Z"]).is_err());
    assert!(outputs(&["XX", "_X"], &["Z_", "ZZ"]).is_ok());
}

#[test]
fn endless_circuits_are_refused() {
    let text = "REPEAT 1000000000 {\nREPEAT 1000000000 {\nH 0\n}\n}";
    let c = Circuit::from_stim_str(text).unwrap();
    let start = std::time::Instant::now();
    assert!(p("X").after(&c).is_err() && p("X").before(&c).is_err());
    assert!(Tableau::from_circuit(&c).is_err());
    let wide = Circuit::from_stim_str("H 16777214").unwrap();
    assert!(Tableau::from_circuit(&wide).unwrap_err().contains("memory"));
    assert!(start.elapsed().as_secs() < 2);
}

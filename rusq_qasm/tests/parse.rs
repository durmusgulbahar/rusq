//! Reading OpenQASM: against the definitions of the specification, against Qiskit, and what
//! the reader refuses.

use num_complex::Complex64;
use rusq_core::{
    Gate, IntoParamExpr, Parameter, QuantumCircuit, RusqError, VirtualBit, VirtualQubit,
};
use rusq_qasm::{OpenQasm3Generator, QuantumBackend, parse};
use rusq_sim::StatevectorSimulator;
use serde::Deserialize;
use std::collections::HashMap;

const HEADER: &str = "OPENQASM 3.0;\ninclude \"stdgates.inc\";\n";

fn read(body: &str) -> QuantumCircuit {
    parse(&format!("{HEADER}{body}")).unwrap_or_else(|e| panic!("{e}\n{body}"))
}

/// The error for a program; the body begins in line 3.
fn refusal(body: &str) -> String {
    match parse(&format!("{HEADER}{body}")) {
        Ok(c) => panic!("accepted: {body}\n{:?}", c.instructions),
        Err(RusqError::OpenQasm(e)) => e,
        Err(e) => panic!("{e}"),
    }
}

fn state(c: &QuantumCircuit) -> Vec<Complex64> {
    StatevectorSimulator.run_statevector(c).unwrap().to_vec()
}

/// Largest difference between two states, also in their phase.
fn distance(a: &[Complex64], b: &[Complex64]) -> f64 {
    assert_eq!(a.len(), b.len());
    let differences = a.iter().zip(b).map(|(x, y)| (x - y).norm());
    differences.fold(0.0, f64::max)
}

const Q: fn(usize) -> VirtualQubit = VirtualQubit;

// ------------------------------------------------------------------ the specification

/// Definitions in stdgates.inc of the specification: name, number of angles and qubits, body.
/// (`sx` is `pow(1/2) @ x` there, which is tested by its square. `CX` is `ctrl @ U(π, 0, π)`,
/// which is not quite the CNOT it is said to be: the U of OpenQASM 3 has a phase. We take
/// it as the CNOT, as Qiskit does.)
const DEFINITIONS: &[(&str, usize, usize, &str)] = &[
    ("p", 1, 1, "ctrl @ gphase(a) q;"),
    ("x", 0, 1, "U(π, 0, π) q; gphase(-π/2);"),
    ("y", 0, 1, "U(π, π/2, π/2) q; gphase(-π/2);"),
    ("z", 0, 1, "p(π) q;"),
    ("h", 0, 1, "U(π/2, 0, π) q; gphase(-π/4);"),
    ("s", 0, 1, "pow(2) @ t q;"),
    ("sdg", 0, 1, "inv @ s q;"),
    ("t", 0, 1, "p(π/4) q;"),
    ("tdg", 0, 1, "inv @ t q;"),
    ("x", 0, 1, "sx q; sx q;"),
    ("rx", 1, 1, "U(a, -π/2, π/2) q; gphase(-a/2);"),
    ("ry", 1, 1, "U(a, 0, 0) q; gphase(-a/2);"),
    ("rz", 1, 1, "gphase(-a/2); U(0, 0, a) q;"),
    ("cx", 0, 2, "ctrl @ x q, r;"),
    ("cy", 0, 2, "ctrl @ y q, r;"),
    ("cz", 0, 2, "ctrl @ z q, r;"),
    ("cp", 1, 2, "ctrl @ p(a) q, r;"),
    ("crx", 1, 2, "ctrl @ rx(a) q, r;"),
    ("cry", 1, 2, "ctrl @ ry(a) q, r;"),
    ("crz", 1, 2, "ctrl @ rz(a) q, r;"),
    ("ch", 0, 2, "ctrl @ h q, r;"),
    ("swap", 0, 2, "cx q, r; cx r, q; cx q, r;"),
    ("ccx", 0, 3, "ctrl @ ctrl @ x q, r, s;"),
    ("cswap", 0, 3, "ctrl @ swap q, r, s;"),
    ("cu", 4, 2, "p(d-a/2) q; ctrl @ U(a, b, c) q, r;"),
    ("CX", 0, 2, "cx q, r;"),
    ("phase", 1, 1, "U(0, 0, a) q;"),
    ("cphase", 1, 2, "ctrl @ phase(a) q, r;"),
    ("id", 0, 1, "U(0, 0, 0) q;"),
    ("u1", 1, 1, "U(0, 0, a) q;"),
    ("u2", 2, 1, "gphase(-(a+b+π/2)/2); U(π/2, a, b) q;"),
    ("u3", 3, 1, "gphase(-(b+c+a)/2); U(a, b, c) q;"),
];

/// Applies both under a control, so that global phases count.
fn assert_same_gate(name: &str, num_angles: usize, num_qubits: usize, definition: &str) {
    let angles = |all: [&str; 4]| match num_angles {
        0 => String::new(),
        n => format!("({})", all[..n].join(", ")),
    };
    let qubits = ["q", "r", "s"][..num_qubits].join(", ");
    let header = angles(["a", "b", "c", "d"]);
    let values = angles(["0.7", "-1.3", "2.9", "0.4"]);
    let program = |gate: &str| {
        let on = ["w[2]", "w[0]", "w[3]"][..num_qubits].join(", ");
        format!(
            "gate mine{header} {qubits} {{ {definition} }}
             qubit[4] w;
             U(0.3, 0.1, 0.2) w[0]; U(1.3, 0.5, 0.6) w[1];
             U(1.9, 0.8, 0.9) w[2]; U(2.3, 1.1, 1.2) w[3];
             ctrl @ {gate}{values} w[1], {on};"
        )
    };
    let (ours, wanted) = (read(&program(name)), read(&program("mine")));
    let difference = distance(&state(&ours), &state(&wanted));
    assert!(difference < 1e-12, "{name}: {difference}");
}

#[test]
fn standard_gates_are_those_of_the_specification() {
    for (name, angles, qubits, definition) in DEFINITIONS {
        assert_same_gate(name, *angles, *qubits, definition);
    }
}

#[test]
fn u_has_the_matrix_of_the_specification() {
    // 1/2 [[1 + e^{iθ}, -i e^{iλ} (1 - e^{iθ})], [i e^{iφ} (1 - e^{iθ}), e^{i(φ+λ)} (1 + e^{iθ})]]
    let (theta, phi, lambda) = (0.7, -1.3, 2.9);
    let e = |x: f64| Complex64::from_polar(1.0, x);
    let i = Complex64::I;
    let (plus, minus) = ((1.0 + e(theta)) / 2.0, (1.0 - e(theta)) / 2.0);
    let columns = [
        [plus, i * e(phi) * minus],
        [-i * e(lambda) * minus, e(phi + lambda) * plus],
    ];
    for (input, column) in columns.iter().enumerate() {
        let x = ["", "x q[1];"][input];
        // With the control at |+⟩, the half with control 0 shows the phase.
        let c = read(&format!(
            "qubit[2] q; h q[0]; {x} ctrl @ U(0.7, -1.3, 2.9) q[0], q[1];"
        ));
        let half = std::f64::consts::FRAC_1_SQRT_2;
        let mut wanted = [Complex64::ZERO; 4];
        wanted[input << 1] = half.into();
        wanted[1] = column[0] * half;
        wanted[3] = column[1] * half;
        assert!(distance(&state(&c), &wanted) < 1e-12);
    }
}

#[test]
fn our_definitions_are_our_gates() {
    // The definitions that the writer adds, under other names so that they are expanded.
    let mut c = QuantumCircuit::new();
    c.add_register("q", 2);
    c.rxx(0, 1, 0.7);
    c.ryy(0, 1, 0.7);
    c.rzz(0, 1, 0.7);
    c.ecr(0, 1);
    let program = OpenQasm3Generator.generate(&c).unwrap();
    for (k, name) in ["rxx", "ryy", "rzz", "ecr"].iter().enumerate() {
        let line = program
            .lines()
            .find(|l| l.contains(&format!("gate {name}")));
        let definition = line.unwrap().replace(name, "other");
        let call = if *name == "ecr" {
            "other"
        } else {
            "other(0.7)"
        };
        let prepare = "qubit[3] q; U(0.3, 0.1, 0.2) q[0]; U(1.3, 0.5, 0.6) q[1]; h q[2];";
        let expanded = read(&format!(
            "{definition} {prepare} ctrl @ {call} q[2], q[0], q[1];"
        ));
        let mut native = read(prepare);
        native.controlled(&[2], c.instructions[k].clone());
        assert!(expanded.instructions.len() > native.instructions.len());
        assert!(
            distance(&state(&expanded), &state(&native)) < 1e-12,
            "{name}"
        );
    }
}

#[test]
fn other_gates_with_the_names_of_ours() {
    let c = read("gate rzz(theta) a, b { cx a, b; } qubit[2] q; rzz(0.5) q[0], q[1];");
    assert_eq!(c.instructions, [Gate::CX(Q(0), Q(1))]);
}

#[test]
fn modifiers() {
    use Gate::*;
    let gates = |body: &str| read(&format!("qubit[4] q; {body}")).instructions;
    let c =
        |controls: &[usize], g: Gate| Gate::controlled(controls.iter().map(|q| Q(*q)).collect(), g);
    assert_eq!(gates("ctrl @ h q[2], q[0];"), [c(&[2], H(Q(0)))]);
    assert_eq!(
        gates("ctrl(2) @ s q[2], q[0], q[1];"),
        [c(&[2, 0], S(Q(1)))]
    );
    assert_eq!(
        gates("ctrl @ cx q[3], q[0], q[1];"),
        [CCX(Q(3), Q(0), Q(1))]
    );
    let negative = [X(Q(3)), c(&[3], H(Q(0))), X(Q(3))];
    assert_eq!(gates("negctrl @ h q[3], q[0];"), negative);
    assert_eq!(gates("inv @ s q[0];"), [Sdg(Q(0))]);
    assert_eq!(gates("inv @ ctrl @ t q[1], q[0];"), [c(&[1], Tdg(Q(0)))]);
    let defined = "gate g a, b { h a; cx a, b; t b; } inv @ g q[1], q[0];";
    assert_eq!(gates(defined), [Tdg(Q(0)), CX(Q(1), Q(0)), H(Q(1))]);
    assert_eq!(gates("pow(3) @ t q[0];"), [T(Q(0)), T(Q(0)), T(Q(0))]);
    assert_eq!(gates("pow(-2) @ t q[0];"), [Tdg(Q(0)), Tdg(Q(0))]);
    assert_eq!(gates("pow(0) @ t q[0];"), []);
    // The first modifier is applied last, and its control comes first.
    let mixed = [X(Q(1)), c(&[0, 1], H(Q(2))), X(Q(1))];
    assert_eq!(gates("ctrl @ negctrl @ h q[0], q[1], q[2];").len(), 3);
    let same = [
        "ctrl @ negctrl @ h q[0], q[1], q[2];",
        "x q[1]; ctrl(2) @ h q[0], q[1], q[2]; x q[1];",
    ];
    let prepare = "qubit[4] q; U(0.3, 0.1, 0.2) q[0]; U(1.3, 0.5, 0.6) q[1]; h q[3];";
    let [a, b] = same.map(|s| state(&read(&format!("{prepare} {s}"))));
    assert!(distance(&a, &b) < 1e-12);
    assert_eq!(gates(same[1]), mixed);
    // A phase counts once it is controlled, and only then.
    assert_eq!(gates("gphase(0.5);"), []);
    let half = || 0.5.into_param_expr();
    assert_eq!(gates("ctrl @ gphase(0.5) q[2];"), [P(Q(2), half())]);
    let two = [CP(Q(2), Q(1), half())];
    assert_eq!(gates("ctrl(2) @ gphase(0.5) q[2], q[1];"), two);
    let six = [P(Q(2), (-1.5).into_param_expr())];
    assert_eq!(gates("ctrl @ pow(-3) @ gphase(0.5) q[2];"), six);
}

// ------------------------------------------------------------------ Qiskit

#[derive(Deserialize)]
struct Fixture {
    qasm2: String,
    qasm3: String,
    state: Vec<(f64, f64)>,
}

#[test]
fn circuits_written_by_qiskit() {
    let text = include_str!("data/qiskit.json");
    let fixtures: Vec<Fixture> = serde_json::from_str(text).unwrap();
    assert_eq!(fixtures.len(), 30);
    for f in fixtures {
        let wanted: Vec<_> = f.state.iter().map(|x| Complex64::new(x.0, x.1)).collect();
        for program in [f.qasm2, f.qasm3] {
            let c = parse(&program).unwrap_or_else(|e| panic!("{e}\n{program}"));
            let ours = state(&c);
            // Files say nothing about the global phase of a circuit.
            let overlap: Complex64 = ours.iter().zip(&wanted).map(|(a, b)| a.conj() * b).sum();
            assert!((overlap.norm() - 1.0).abs() < 1e-12, "{program}");
            let written = OpenQasm3Generator.generate(&c).unwrap();
            assert_eq!(parse(&written).unwrap().instructions, c.instructions);
        }
    }
}

// ------------------------------------------------------------------ the language

#[test]
fn what_we_write_is_read_as_the_same_circuit() {
    let theta = Parameter::new("theta");
    let phi = Parameter::new("φ_2");
    let mut inner = QuantumCircuit::new();
    inner.add_register("inner", 5);
    inner.add_classical_register("inner_c", 3);
    inner.x(1);
    inner.measure(1, 2);
    let mut outer = inner.clone();
    outer.if_eq(2, false, inner.clone());

    let mut c = QuantumCircuit::new();
    c.add_register("a", 2);
    c.add_register("b", 3);
    c.add_classical_register("m", 2);
    c.add_classical_register("n", 1);
    for q in 0..5 {
        c.id(q);
        c.sxdg(q);
    }
    c.u(0, theta.clone() * 2.0 + 0.25, -phi.clone(), 1e-300);
    c.cu(0, 4, theta.clone() / 3.0, phi + theta.clone() * -0.1, 5.0);
    c.controlled(
        &[0, 1, 2],
        Gate::U(
            Q(3),
            0.1.into_param_expr(),
            0.2.into_param_expr(),
            1e22.into_param_expr(),
        ),
    );
    c.rxx(0, 3, theta.clone());
    c.ryy(0, 3, theta.clone());
    c.rzz(0, 3, theta - 1.0);
    c.ecr(3, 1);
    c.controlled(&[2], Gate::ECR(Q(3), Q(1)));
    c.controlled(&[4, 1], Gate::SXdg(Q(0)));
    c.cswap(0, 3, 2);
    c.mcx(&[0, 1, 2, 3], 4);
    c.ccz(0, 1, 2);
    c.barrier_qubits(vec![0, 4]);
    c.reset(3);
    c.if_true(0, outer);
    c.measure_all();

    let program = OpenQasm3Generator.generate(&c).unwrap();
    let back = parse(&program).unwrap_or_else(|e| panic!("{e}\n{program}"));
    assert_eq!(back.instructions, c.instructions, "{program}");
    assert_eq!((back.num_qubits, back.num_bits), (c.num_qubits, c.num_bits));
    assert_eq!(OpenQasm3Generator.generate(&back).unwrap(), program);
}

#[test]
fn definitions_for_gates_inside_of_an_if() {
    let mut body = QuantumCircuit::new();
    body.add_register("q", 2);
    body.ecr(0, 1);
    let mut inner = body.clone();
    inner.rzz(0, 1, 0.5);
    body.if_true(0, inner);
    let mut c = QuantumCircuit::new();
    c.add_register("q", 2);
    c.add_classical_register("c", 1);
    c.if_true(0, body);
    let program = OpenQasm3Generator.generate(&c).unwrap();
    assert_eq!(program.matches("gate ").count(), 2, "{program}");
    assert_eq!(parse(&program).unwrap().instructions, c.instructions);
}

#[test]
fn openqasm_2() {
    use Gate::*;
    let c = parse(
        "// a comment before the version
        OPENQASM 2.0;
        include \"qelib1.inc\";
        gate majority a, b, c { cx c, b; cx c, a; ccx a, b, c; }
        gate turn(x, y) q { rx(x/2) q; barrier q; rz(-y^2) q; }
        opaque; qreg q[3];"
            .replace("opaque; ", "")
            .as_str(),
    );
    assert_eq!(c.unwrap().num_qubits, 3);
    let c = parse(
        "OPENQASM 2.0; include \"qelib1.inc\";
        gate turn(x, y) q { rx(x/2) q; barrier q; rz(-y^2) q; }
        qreg q[2]; qreg r[2]; creg c[2]; creg d[1];
        turn(pi, 3) r[1];
        CX q, r;
        cx q[1], r;
        h q;
        if (c == 2) x q[0];
        measure q -> c; measure r[1] -> d[0];
        reset q;",
    );
    let on = |bit, value, body| If {
        condition: (VirtualBit(bit), value),
        then_branch: vec![body],
    };
    let wanted = vec![
        RX(Q(3), (std::f64::consts::PI / 2.0).into_param_expr()),
        RZ(Q(3), (-9.0).into_param_expr()),
        CX(Q(0), Q(2)),
        CX(Q(1), Q(3)),
        CX(Q(1), Q(2)),
        CX(Q(1), Q(3)),
        H(Q(0)),
        H(Q(1)),
        on(0, false, on(1, true, X(Q(0)))),
        Measure(Q(0), VirtualBit(0)),
        Measure(Q(1), VirtualBit(1)),
        Measure(Q(3), VirtualBit(2)),
        Reset(Q(0)),
        Reset(Q(1)),
    ];
    assert_eq!(c.unwrap().instructions, wanted);
}

#[test]
fn old_programs_can_define_gates_of_newer_includes() {
    // qelib1.inc had no `sx` at first; here it is something else, also inside of `mine`,
    // but not in what was defined before.
    let c = parse(
        "OPENQASM 2.0; include \"qelib1.inc\";
        gate before a { sx a; }
        gate sx a { x a; }
        gate mine a { sx a; }
        qreg p[1]; before p[0]; sx p[0]; mine p[0];",
    );
    let wanted = [Gate::SX(Q(0)), Gate::X(Q(0)), Gate::X(Q(0))];
    assert_eq!(c.unwrap().instructions, wanted);
}

#[test]
fn registers_ranges_and_single_qubits() {
    let c = read(
        "qubit[4] q; qubit one; bit[3] c; bit b;
        h q[1:2]; x q[-1]; cx one, q[0:1];
        c[1:2] = measure q[0:1]; b = measure one; measure q[3] -> c[0];
        bit d = measure q[2];
        barrier q[0], one; barrier;",
    );
    use Gate::*;
    let measure = |q, b| Measure(Q(q), VirtualBit(b));
    let wanted = vec![
        H(Q(1)),
        H(Q(2)),
        X(Q(3)),
        CX(Q(4), Q(0)),
        CX(Q(4), Q(1)),
        measure(0, 1),
        measure(1, 2),
        measure(4, 3),
        measure(3, 0),
        measure(2, 4),
        Barrier(vec![Q(0), Q(4)]),
        Barrier(vec![]),
    ];
    assert_eq!(c.instructions, wanted);
    assert_eq!((c.num_qubits, c.num_bits), (5, 5));
}

#[test]
fn expressions() {
    use std::f64::consts::{E, PI, TAU};
    let cases = [
        ("1 + 2 * 3", 7.0),
        ("(1 + 2) * 3", 9.0),
        ("7 - 2 - 1", 4.0),
        ("8 / 4 / 2", 1.0),
        ("-2 ** 2", -4.0),
        ("2 ** 3 ** 2", 512.0),
        ("2 ** -1", 0.5),
        ("- - +3", 3.0),
        ("pi / 2 + π", 1.5 * PI),
        ("tau - τ/2", TAU - PI),
        ("euler * ℇ", E * E),
        ("1_000.5e-1", 100.05),
        (".5 + 5. + 1E+2", 105.5),
        ("sin(pi/6)", 0.5),
        ("cos(0) + tan(0) + exp(0)", 2.0),
        ("log(exp(2)) + ln(1) + sqrt(16)", 6.0),
        ("arcsin(1) + arccos(1) + arctan(1)", 0.75 * PI),
        ("/* a */ 3 // b\n", 3.0),
    ];
    for (text, wanted) in cases {
        let c = read(&format!("qubit q; rx({text}) q;"));
        let got = c.instructions[0].angles()[0].to_f64();
        assert!((got - wanted).abs() < 1e-12, "{text} = {got}");
    }
}

#[test]
fn inputs_are_parameters() {
    let c = read(
        "input float[64] a; input angle b; input angle[32] c;
        gate twice(x) q { rz(2*x) q; }
        qubit q; rx(-(a - b)/2 + pi) q; twice(c*0.5) q; ry(a - a + 1) q; U(a, b, c) q;",
    );
    let names: Vec<String> = c.parameters().iter().map(|p| p.name.clone()).collect();
    assert_eq!(names, ["a", "b", "c"]);
    let values = HashMap::from([("a", 0.3), ("b", 0.7), ("c", 1.9)]);
    let bound = c.bind(&values).unwrap();
    let angle = |k: usize| bound.instructions[k].angles()[0].to_f64();
    assert!((angle(0) - (0.2 + std::f64::consts::PI)).abs() < 1e-12);
    assert_eq!((angle(1), angle(2), angle(3)), (1.9, 1.0, 0.3));
    assert!(refusal("input angle a; qubit q; rx(a*a) q;").contains("only sums and multiples"));
    assert!(refusal("input angle a; qubit q; rx(sin(a)) q;").contains("only sums and multiples"));
}

/// Which of the bits' values lead to an x: runs the program for all 8 of them.
fn taken(condition: &str, otherwise: bool) -> Vec<usize> {
    let mut out = Vec::new();
    for value in 0..8 {
        let set: String = (0..3)
            .filter(|b| value >> b & 1 == 1)
            .map(|b| format!("x q[{b}];"))
            .collect();
        let otherwise = if otherwise { "else x q[4];" } else { "" };
        let c = read(&format!(
            "qubit[5] q; bit[2] c; bit d; {set} measure q[0:1] -> c; d = measure q[2];
             if ({condition}) x q[3]; {otherwise}"
        ));
        let state = state(&c);
        let index = state.iter().position(|a| a.norm() > 0.5).unwrap();
        match index >> 3 {
            1 => out.push(value),
            left if left == 2 * otherwise.len().min(1) => {}
            both => panic!("{condition} with {value}: {both}"),
        }
    }
    out
}

#[test]
fn conditions() {
    let all: Vec<usize> = (0..8).collect();
    for otherwise in [false, true] {
        let check = |condition: &str, wanted: &[usize]| {
            assert_eq!(taken(condition, otherwise), wanted, "{condition}");
        };
        check("c == 2", &[2, 6]);
        check("c[0]", &[1, 3, 5, 7]);
        check("!d", &[0, 1, 2, 3]);
        check("d == 0", &[0, 1, 2, 3]);
        check("d != 1", &[0, 1, 2, 3]);
        check("d == true", &[4, 5, 6, 7]);
        check("c[1] != false && d", &[6, 7]);
        check("(c == 1) && !d", &[1]);
        check("c[0:1] == 3 && d == 1", &[7]);
        check("c == 1 && c[0]", &[1, 5]);
        // Never and always.
        check("c == 4", &[]);
        check("c == 1 && c[1]", &[]);
        check("d == 2", &[]);
        check("d != 2", &all);
    }
}

#[test]
fn if_blocks() {
    let c = read(
        "qubit[2] q; bit[2] c;
        if (c[0]) { h q[0]; c[1] = measure q[0]; if (c[1]) x q[1]; }
        if (c[0]) { } else { x q; }",
    );
    let on = |bit, value, then_branch| Gate::If {
        condition: (VirtualBit(bit), value),
        then_branch,
    };
    let wanted = vec![
        on(
            0,
            true,
            vec![
                Gate::H(Q(0)),
                Gate::Measure(Q(0), VirtualBit(1)),
                on(1, true, vec![Gate::X(Q(1))]),
            ],
        ),
        on(0, true, vec![]),
        on(0, false, vec![Gate::X(Q(0)), Gate::X(Q(1))]),
    ];
    assert_eq!(c.instructions, wanted);
}

// ------------------------------------------------------------------ errors

#[test]
fn errors_name_the_line_and_the_reason() {
    let cases = [
        (
            "qubit q;\nfoo q;",
            "line 4: 'foo' is not supported, or not defined",
        ),
        (
            "qubit q;\n\n/* \n */ x r;",
            "line 6: there is no qubit register 'r'",
        ),
        (
            "qubit[2] q; x q[2];",
            "line 3: q[2] does not exist, the size is 2",
        ),
        (
            "qubit[2] q; x q[-3];",
            "line 3: q[-3] does not exist, the size is 2",
        ),
        ("qubit[2] q; x q[1:0];", "line 3: q[1:0] is empty"),
        (
            "qubit[2] q; cx q[0], q[0];",
            "line 3: 'cx' uses a qubit twice",
        ),
        ("qubit[2] q; cx q, q[0];", "line 3: 'cx' uses a qubit twice"),
        (
            "qubit[2] q; qubit[3] r; cx q, r;",
            "line 3: the registers have different sizes",
        ),
        (
            "qubit q; rx q;",
            "line 3: 'rx' takes 1 angles and 1 qubits, not 0 and 1",
        ),
        (
            "qubit[2] q; ctrl @ x q[0];",
            "line 3: 'x' takes 0 angles and 1 qubits, not 0 and 0",
        ),
        (
            "qubit q; ctrl(3) @ x q;",
            "line 3: 'x' has too few qubits for its controls",
        ),
        (
            "qubit q; ctrl(0) @ x q;",
            "line 3: the number of controls must be positive",
        ),
        (
            "qubit q; pow(0.5) @ x q;",
            "line 3: expected a whole number, not 0.5",
        ),
        ("qubit q; rx(1/0) q;", "line 3: an angle of 'rx' is inf"),
        ("qubit q; rx(foo) q;", "line 3: 'foo' has no value here"),
        ("qubit q; rx(1 q;", "line 3: expected ')', found 'q'"),
        ("qubit q; rx(2^2) q;", "line 3: expected ')', found '^'"),
        (
            "qubit q; x q",
            "line 3: expected ';', found the end of the program",
        ),
        ("qubit q; qubit q;", "line 3: the name 'q' is already used"),
        ("qubit x;", "line 3: the name 'x' is already used"),
        ("qubit[0] q;", "line 3: 0 is not a size"),
        ("qubit[1.5] q;", "line 3: expected a whole number, not 1.5"),
        ("gate x a { }", "line 3: the gate 'x' is already defined"),
        (
            "gate g a { g a; }",
            "line 3: 'g' is not supported, or not defined",
        ),
        ("gate g a { x b; }", "line 3: 'b' is not a qubit of 'g'"),
        (
            "gate g(t) a { rx(u) a; }",
            "line 3: 'u' is not an angle of 'g'",
        ),
        (
            "gate g a, a { }",
            "line 3: two arguments of 'g' have the same name",
        ),
        (
            "gate g a, b { cx a, a; }",
            "line 3: 'cx' uses a qubit twice",
        ),
        (
            "gate g a { x a; } qubit[2] q; g q[0], q[1];",
            "line 3: 'g' takes 0 angles and 1 qubits, not 0 and 2",
        ),
        (
            "qubit[2] q; bit c; c = measure q;",
            "line 3: 2 qubits are measured into 1 bits",
        ),
        (
            "qubit q; bit c; c = 1;",
            "line 3: bits can only be set by measurements",
        ),
        (
            "qubit q; bit[2] c; if (c) x q;",
            "line 3: a register needs a comparison, such as c == 1",
        ),
        (
            "qubit q; bit[2] c; if (c != 1) x q;",
            "line 3: '!=' is only supported for single bits",
        ),
        (
            "qubit q; bit c; if (c) c = measure q; else x q;",
            "line 3: an 'if' with 'else' that measures into its condition",
        ),
        (
            "qubit q; bit c; if (c) x q; else if (!c) c = measure q;",
            "line 3: an 'if' with 'else' that measures into its condition",
        ),
        (
            "qubit q; bit c; if (c) { qubit r; }",
            "line 3: 'qubit' inside of an 'if' is not supported",
        ),
        (
            "include \"other.inc\";",
            "line 3: cannot include \"other.inc\": only qelib1.inc and stdgates.inc are known",
        ),
        (
            "for int i in [0:3] { }",
            "line 3: 'for' is not supported, or not defined",
        ),
        ("x $a;", "line 3: '$a' is not a qubit"),
        ("x $;", "line 3: '$' is not a qubit"),
        ("x $99999999;", "line 3: '$99999999' is not a qubit"),
        ("x $0[0];", "line 3: '$0' is not a register"),
        (
            "bit c; c = measure $0; x $c;",
            "line 3: '$c' is not a qubit",
        ),
        (
            "qubit q; x $0;",
            "line 3: '$0' in a program with registers of qubits",
        ),
        (
            "x $0; qubit q;",
            "line 3: the register 'q' in a program with qubits like '$0'",
        ),
        (
            "qubit q; cu1(1) q, q;",
            "line 3: the gate 'cu1' is only in qelib1.inc",
        ),
        (
            "input int n;",
            "line 3: inputs of type 'int' are not supported",
        ),
        ("qubit q; #", "line 3: unexpected '#'"),
        ("/* open", "line 3: open comment"),
        ("include \"open", "line 3: open string"),
        ("qubit q; rx(1.5ns) q;", "line 3: '1.5ns' is not a number"),
        ("qubit q; rx(1e) q;", "line 3: '1e' is not a number"),
        (
            "qubit[99999999999999999999] q;",
            "line 3: the number '99999999999999999999' is too large",
        ),
    ];
    for (body, wanted) in cases {
        assert_eq!(refusal(body), wanted, "{body}");
    }
    let whole = |program: &str| parse(program).unwrap_err().to_string();
    assert_eq!(
        whole("OPENQASM 4.0;"),
        "OpenQASM: line 1: OpenQASM 4 is not supported, only 2 and 3"
    );
    assert_eq!(
        whole("OPENQASM 3; qubit q; x q;"),
        "OpenQASM: line 1: there is no gate 'x' without including stdgates.inc or qelib1.inc"
    );
    assert_eq!(
        whole("OPENQASM 2.0; qreg q[2]; ctrl @ CX q[0], q[1];"),
        "OpenQASM: line 1: 'ctrl' needs OpenQASM 3"
    );
    assert_eq!(
        whole("qubit q; OPENQASM 3;"),
        "OpenQASM: line 1: the version must come first"
    );
}

/// 2^60 calls. (These three take a while without optimization: tests of their own, so that
/// they run at the same time.)
fn doubling(first: &str) -> String {
    let more = (0..60).map(|k| format!("gate g{} a {{ g{k} a; g{k} a; }}\n", k + 1));
    let more: String = more.collect();
    format!("gate g0 a {{ {first} }}\n{more}qubit q; g60 q;")
}

#[test]
fn gates_that_double() {
    assert!(refusal(&doubling("x a;")).contains("more than 10000000 operations"));
}

#[test]
fn empty_gates_that_double() {
    assert!(refusal(&doubling("")).contains("more than 10000000 operations"));
}

#[test]
fn long_angles_on_many_qubits() {
    let inputs: String = (0..3000).map(|k| format!("input angle a{k};\n")).collect();
    let sum = (0..3000).map(|k| format!("a{k}"));
    let sum = sum.collect::<Vec<_>>().join("+");
    let error = refusal(&format!("{inputs}qubit[1000000] q; rx({sum}) q;"));
    assert!(error.contains("too long to work out"), "{error}");

    // Quick to work out, but 2^17 copies of a sum of 1000 terms.
    let inputs: String = (0..1000).map(|k| format!("input angle a{k};\n")).collect();
    let sum = (0..1000).map(|k| format!("a{k}"));
    let sum = sum.collect::<Vec<_>>().join("+");
    let more = (0..17).map(|k| format!("gate g{}(t) a {{ g{k}(t) a; g{k}(t) a; }}\n", k + 1));
    let more: String = more.collect();
    let gates = format!("gate g0(t) a {{ rx(t) a; }}\n{more}");
    let error = refusal(&format!("{inputs}{gates}qubit q; g17({sum}) q;"));
    assert!(error.contains("more than 10000000 operations"), "{error}");
}

#[test]
fn small_programs_that_would_be_huge_circuits() {
    let chain: String = (0..200)
        .map(|k| format!("gate g{} a {{ g{k} a; }}\n", k + 1))
        .collect();
    let deep = |open: &str, middle: &str, close: &str| {
        let (open, close) = (open.repeat(100_000), close.repeat(100_000));
        format!("qubit q; bit c; {open}{middle}{close}")
    };
    let operations = "more than 10000000 operations";
    let cases = [
        (format!("gate g0 a {{ x a; }}\n{chain}"), "nested too deep"),
        ("qubit q; pow(1e14) @ x q;".into(), operations),
        (
            format!("qubit q; {} x q;", "pow(-1000) @ ".repeat(9)),
            operations,
        ),
        ("qubit[16000000] q; barrier q; x q;".into(), operations),
        (
            "qubit[16000000] q; qubit[16000000] r;".into(),
            "more than 16777216 qubits",
        ),
        (
            "qubit[1000000] q; bit[90000000000] c;".into(),
            "more than 16777216 qubits",
        ),
        (
            "qubit q; bit[16000000] c; if (c == 1) x q;".into(),
            "too many bits",
        ),
        (deep("rx(-", "", "(").replacen("rx(", "rx((", 1), "expected"),
        (
            format!(
                "qubit q; rx({}1{}) q;",
                "(".repeat(100_000),
                ")".repeat(100_000)
            ),
            "nested too deep",
        ),
        (
            format!("qubit q; rx({}1) q;", "-".repeat(100_000)),
            "nested too deep",
        ),
        (
            format!("qubit q; rx({}1) q;", "2**".repeat(100_000)),
            "nested too deep",
        ),
        (deep("if (c) {", "x q;", "}"), "nested too deep"),
        (deep("if (c) ", "x q;", ""), "nested too deep"),
    ];
    for (body, wanted) in cases {
        let error = refusal(&body);
        assert!(error.contains(wanted), "{error}");
    }
    // Long is not deep.
    let long = format!(
        "qubit q; rx({}1) q; {} x q;",
        "1+".repeat(100_000),
        "inv @ ".repeat(100_001)
    );
    let c = read(&long);
    assert_eq!(c.instructions[0].angles()[0].to_f64(), 100_001.0);
    assert_eq!(c.instructions[1], Gate::X(Q(0)));
}

#[test]
fn damaged_programs_do_not_panic() {
    let text = include_str!("data/qiskit.json");
    let fixtures: Vec<Fixture> = serde_json::from_str(text).unwrap();
    let extra = "input angle a; bit[2] c; if (c == 1 && !c[0]) { ctrl(2) @ pow(-2) @ rx(a**2) q; } else c = measure q[0:1];";
    let mut random = 1_u64;
    let mut next = |n: usize| {
        random = random
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (random >> 33) as usize % n
    };
    let mut accepted = 0;
    for round in 0..4000 {
        let f = &fixtures[round % fixtures.len()];
        let source = if round % 2 == 0 { &f.qasm2 } else { &f.qasm3 };
        let mut words: Vec<String> = Vec::new();
        let extra = if round % 2 == 0 { "" } else { extra };
        for c in format!("{source}{extra}").chars() {
            match words.last_mut() {
                Some(w) if c.is_alphanumeric() && w.ends_with(char::is_alphanumeric) => w.push(c),
                _ => words.push(c.to_string()),
            }
        }
        for _ in 0..1 + next(3) {
            if words.is_empty() {
                break;
            }
            let (i, j) = (next(words.len()), next(words.len()));
            match next(4) {
                0 => drop(words.remove(i)),
                1 => words.swap(i, j),
                2 => words.insert(i, words[j].clone()),
                _ => words.truncate(i.max(1)),
            }
        }
        if let Ok(c) = parse(&words.concat()) {
            accepted += 1;
            c.validate().unwrap();
            let written = OpenQasm3Generator.generate(&c);
            if let Ok(written) = written {
                assert_eq!(parse(&written).unwrap().instructions, c.instructions);
            }
        }
    }
    assert!(accepted > 100, "{accepted}");
}

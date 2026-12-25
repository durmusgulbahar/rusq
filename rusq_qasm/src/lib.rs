//! OpenQASM: writing version 3 ([`OpenQasm3Generator`], [`DeviceQasm3Generator`]), reading
//! versions 2 and 3 ([`parse()`]).

mod parse;

pub use parse::parse;

use rusq_core::{Gate, QuantumCircuit, Register, RusqError};
use std::collections::HashSet;
use std::fmt::Write;

/// The Universal Backend Trait
/// Any generator (QASM, Quil, Simulator) must implement this.
pub trait QuantumBackend {
    fn generate(&self, circuit: &QuantumCircuit) -> Result<String, RusqError>;
}

pub struct OpenQasm3Generator;

impl QuantumBackend for OpenQasm3Generator {
    fn generate(&self, circuit: &QuantumCircuit) -> Result<String, RusqError> {
        circuit.validate()?;
        check_names(circuit)
            .and_then(|()| write_program(circuit))
            .map_err(RusqError::OpenQasm)
    }
}

/// Writes a circuit for a device: instead of registers of qubits it has `$3`, which is
/// qubit 3 of the device.
pub struct DeviceQasm3Generator;

impl QuantumBackend for DeviceQasm3Generator {
    fn generate(&self, circuit: &QuantumCircuit) -> Result<String, RusqError> {
        circuit.validate()?;
        let mut circuit = circuit.clone();
        circuit.registers.clear();
        check_names(&circuit).map_err(RusqError::OpenQasm)?;
        circuit.registers.push(Register {
            name: DEVICE.into(),
            size: circuit.num_qubits,
            offset: 0,
        });
        write_program(&circuit).map_err(RusqError::OpenQasm)
    }
}

/// The name of the register that stands for the qubits of a device. No other register can
/// have it, see `check_names`.
const DEVICE: &str = "$";

fn write_program(circuit: &QuantumCircuit) -> Result<String, String> {
    let mut code = String::new();

    writeln!(&mut code, "OPENQASM 3.0;\ninclude \"stdgates.inc\";\n").unwrap();

    let mut used = [false; DEFINED.len()];
    used_definitions(&circuit.instructions, &mut used);
    for ((_, definition), _) in DEFINED.iter().zip(used).filter(|(_, used)| *used) {
        writeln!(&mut code, "{definition}").unwrap();
    }

    // Qubit register declarations
    if circuit.registers.is_empty() {
        if circuit.num_qubits > 0 {
            writeln!(&mut code, "qubit[{}] q;", circuit.num_qubits).unwrap();
        }
    } else {
        for reg in circuit.registers.iter().filter(|r| r.name != DEVICE) {
            writeln!(&mut code, "qubit[{}] {};", reg.size, reg.name).unwrap();
        }
    }

    // Classical register declarations — named if available, fallback to 'c'
    if circuit.classical_registers.is_empty() {
        if circuit.num_bits > 0 {
            writeln!(&mut code, "bit[{}] c;\n", circuit.num_bits).unwrap();
        }
    } else {
        for reg in &circuit.classical_registers {
            writeln!(&mut code, "bit[{}] {};", reg.size, reg.name).unwrap();
        }
        writeln!(&mut code).unwrap();
    }

    // Free (unbound) parameters become program inputs
    let params = circuit.parameters();
    for param in &params {
        writeln!(&mut code, "input float[64] {};", param.name).unwrap();
    }
    if !params.is_empty() {
        writeln!(&mut code).unwrap();
    }

    // Translate instructions
    for gate in &circuit.instructions {
        let line = translate_gate(gate, 0, circuit)?;
        writeln!(&mut code, "{}", line).map_err(|e| e.to_string())?;
    }

    Ok(code)
}

/// The gates of `stdgates.inc`.
const STANDARD: &[&str] = &[
    "p", "x", "y", "z", "h", "s", "sdg", "t", "tdg", "sx", "rx", "ry", "rz", "cx", "cy", "cz",
    "cp", "crx", "cry", "crz", "ch", "swap", "ccx", "cswap", "cu", "CX", "phase", "cphase", "id",
    "u1", "u2", "u3",
];

/// Gates that `stdgates.inc` does not have. The definitions are right up to a global phase
/// (exactly right for `ecr`, whose phase `gphase` sets), so that they can be controlled.
const DEFINED: [(&str, &str); 4] = [
    (
        "rxx",
        "gate rxx(theta) a, b { h a; h b; cx a, b; rz(theta) b; cx a, b; h b; h a; }",
    ),
    (
        "ryy",
        "gate ryy(theta) a, b { rx(pi/2) a; rx(pi/2) b; cx a, b; rz(theta) b; cx a, b; \
         rx(-pi/2) b; rx(-pi/2) a; }",
    ),
    (
        "rzz",
        "gate rzz(theta) a, b { cx a, b; rz(theta) b; cx a, b; }",
    ),
    (
        "ecr",
        "gate ecr a, b { gphase(-pi/4); s a; sx b; cx a, b; x a; }",
    ),
];

/// OpenQASM 3 keywords, types and built-in constants and functions: names a program cannot
/// declare. (Nor those of the gates above.)
const RESERVED: &[&str] = &[
    "OPENQASM",
    "include",
    "defcalgrammar",
    "def",
    "cal",
    "defcal",
    "gate",
    "extern",
    "box",
    "let",
    "break",
    "continue",
    "if",
    "else",
    "end",
    "return",
    "for",
    "while",
    "in",
    "switch",
    "case",
    "default",
    "nop",
    "pragma",
    "input",
    "output",
    "const",
    "readonly",
    "mutable",
    "qreg",
    "qubit",
    "creg",
    "bool",
    "bit",
    "int",
    "uint",
    "float",
    "angle",
    "complex",
    "array",
    "void",
    "duration",
    "stretch",
    "gphase",
    "inv",
    "pow",
    "ctrl",
    "negctrl",
    "durationof",
    "delay",
    "reset",
    "measure",
    "barrier",
    "true",
    "false",
    "im",
    "pi",
    "π",
    "tau",
    "τ",
    "euler",
    "ℇ",
    "arccos",
    "arcsin",
    "arctan",
    "ceiling",
    "cos",
    "exp",
    "floor",
    "log",
    "mod",
    "popcount",
    "real",
    "imag",
    "rotl",
    "rotr",
    "sin",
    "sizeof",
    "sqrt",
    "tan",
    "U",
];

fn is_reserved(name: &str) -> bool {
    let is_defined = DEFINED.iter().any(|(gate, _)| *gate == name);
    is_defined || RESERVED.contains(&name) || STANDARD.contains(&name)
}

/// Register and parameter names go into the program as they are, so a name such as
/// `q; reset r` would add statements to it. Each must be a new identifier.
fn check_names(circuit: &QuantumCircuit) -> Result<(), String> {
    let params = circuit.parameters();
    let mut names: Vec<&str> = Vec::new();
    if circuit.registers.is_empty() {
        names.push("q");
    }
    if circuit.classical_registers.is_empty() {
        names.push("c");
    }
    names.extend(circuit.registers.iter().map(|r| r.name.as_str()));
    names.extend(circuit.classical_registers.iter().map(|r| r.name.as_str()));
    names.extend(params.iter().map(|p| p.name.as_str()));
    let mut seen = HashSet::new();
    for name in names {
        let letter = |c: char| c.is_alphabetic() || c == '_';
        if !name.starts_with(letter) || !name.chars().all(|c| letter(c) || c.is_ascii_digit()) {
            return Err(format!(
                "{name:?} is not a valid name: use letters, digits and '_', not starting with \
                 a digit"
            ));
        }
        if is_reserved(name) {
            return Err(format!("{name:?} is a reserved word of OpenQASM 3"));
        }
        if !seen.insert(name) {
            return Err(format!("the name {name:?} is used twice"));
        }
    }
    Ok(())
}

fn indent(level: usize) -> String {
    "    ".repeat(level)
}

fn resolve_qubit(index: usize, circuit: &QuantumCircuit) -> Result<String, String> {
    if circuit.registers.is_empty() {
        return Ok(format!("q[{}]", index));
    }
    circuit
        .registers
        .iter()
        .find(|reg| (reg.offset..reg.offset + reg.size).contains(&index))
        .map(|reg| match reg.name.as_str() {
            DEVICE => format!("${index}"),
            name => format!("{name}[{}]", index - reg.offset),
        })
        .ok_or_else(|| {
            format!(
                "qubit index {index} is outside every register (circuit has {} qubits)",
                circuit.num_qubits
            )
        })
}

fn resolve_bit(index: usize, circuit: &QuantumCircuit) -> Result<String, String> {
    if circuit.classical_registers.is_empty() {
        return Ok(format!("c[{}]", index));
    }
    circuit
        .classical_registers
        .iter()
        .find(|reg| (reg.offset..reg.offset + reg.size).contains(&index))
        .map(|reg| format!("{}[{}]", reg.name, index - reg.offset))
        .ok_or_else(|| {
            format!(
                "bit index {index} is outside every classical register (circuit has {} bits)",
                circuit.num_bits
            )
        })
}

/// A gate as OpenQASM writes it, with modifiers and angles, without the qubits.
fn call(gate: &Gate) -> String {
    let (controls, base) = gate.split_controls();
    let mut angles: Vec<String> = base.angles().iter().map(|a| a.to_string()).collect();
    let mut num_controls = controls.len();
    let mut name = gate.name();
    if matches!(base, Gate::U(..)) {
        name = "U".into();
        if num_controls > 0 {
            // Not `ctrl @ U`: the U of OpenQASM 3 has another phase, and not every reader
            // knows that. All agree on `cu`.
            name = "cu".into();
            num_controls -= 1;
            angles.push("0.0".into());
        }
    } else if STANDARD.contains(&name.as_str()) {
        num_controls = 0;
    } else {
        name = match base {
            Gate::SXdg(_) => "inv @ sx".into(),
            _ => base.name(),
        };
    }
    let modifier = match num_controls {
        0 => String::new(),
        1 => "ctrl @ ".into(),
        n => format!("ctrl({n}) @ "),
    };
    match angles.is_empty() {
        true => modifier + &name,
        false => format!("{modifier}{name}({})", angles.join(", ")),
    }
}

/// Which of the gates in `DEFINED` are used.
fn used_definitions(gates: &[Gate], used: &mut [bool; DEFINED.len()]) {
    for gate in gates {
        if let Gate::If { then_branch, .. } = gate {
            used_definitions(then_branch, used);
        }
        let name = gate.split_controls().1.name();
        if let Some(k) = DEFINED.iter().position(|(n, _)| *n == name) {
            used[k] = true;
        }
    }
}

fn translate_gate(gate: &Gate, level: usize, ctx: &QuantumCircuit) -> Result<String, String> {
    let prefix = indent(level);

    match gate {
        // --- Measurement & Reset ---
        Gate::Measure(q, b) => Ok(format!(
            "{}{} = measure {};",
            prefix,
            resolve_bit(b.0, ctx)?,
            resolve_qubit(q.0, ctx)?
        )),
        Gate::Reset(q) => Ok(format!("{}reset {};", prefix, resolve_qubit(q.0, ctx)?)),

        // --- Barrier ---
        Gate::Barrier(qubits) => {
            if qubits.is_empty() {
                Ok(format!("{}barrier;", prefix))
            } else {
                let args = qubits
                    .iter()
                    .map(|q| resolve_qubit(q.0, ctx))
                    .collect::<Result<Vec<_>, _>>()?;
                Ok(format!("{}barrier {};", prefix, args.join(", ")))
            }
        }

        // --- Noise (not representable in standard QASM — skip with comment) ---
        Gate::DepolarizingNoise(q, p) => Ok(format!(
            "{}// depolarizing_noise({}, p={:.6});",
            prefix,
            resolve_qubit(q.0, ctx)?,
            p
        )),
        Gate::AmplitudeDamping(q, p) => Ok(format!(
            "{}// amplitude_damping({}, p={:.6});",
            prefix,
            resolve_qubit(q.0, ctx)?,
            p
        )),
        Gate::PhaseDamping(q, p) => Ok(format!(
            "{}// phase_damping({}, p={:.6});",
            prefix,
            resolve_qubit(q.0, ctx)?,
            p
        )),
        Gate::BitFlip(q, p) => Ok(format!(
            "{}// bit_flip({}, p={:.6});",
            prefix,
            resolve_qubit(q.0, ctx)?,
            p
        )),
        Gate::PhaseFlip(q, p) => Ok(format!(
            "{}// phase_flip({}, p={:.6});",
            prefix,
            resolve_qubit(q.0, ctx)?,
            p
        )),

        // --- Recursive: If block ---
        Gate::If {
            condition,
            then_branch,
        } => {
            let bit_idx = (condition.0).0;
            // `true` and not `1`: Qiskit compares a bit only with a `bool`.
            let val = condition.1;
            let mut block = format!(
                "{}if ({} == {}) {{\n",
                prefix,
                resolve_bit(bit_idx, ctx)?,
                val
            );
            for inner_gate in then_branch {
                let inner_line = translate_gate(inner_gate, level + 1, ctx)?;
                block.push_str(&inner_line);
                block.push('\n');
            }
            block.push_str(&format!("{}}}", prefix));
            Ok(block)
        }

        unitary => {
            let qubits = unitary.qubits().into_iter().map(|q| resolve_qubit(q, ctx));
            let qubits = qubits.collect::<Result<Vec<_>, _>>()?.join(", ");
            Ok(format!("{prefix}{} {qubits};", call(unitary)))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rusq_core::Parameter;

    fn emit(qc: &QuantumCircuit) -> String {
        OpenQasm3Generator.generate(qc).expect("generation failed")
    }

    fn bell() -> QuantumCircuit {
        let mut qc = QuantumCircuit::new();
        let q = qc.add_register("q", 2);
        let c = qc.add_classical_register("c", 2);
        qc.h(q);
        qc.cx(q, q + 1);
        qc.measure(q, c);
        qc.measure(q + 1, c + 1);
        qc
    }

    #[test]
    fn header_and_declarations() {
        let out = emit(&bell());
        assert!(out.starts_with("OPENQASM 3.0;\ninclude \"stdgates.inc\";\n"));
        assert!(out.contains("qubit[2] q;"));
        assert!(out.contains("bit[2] c;"));
    }

    #[test]
    fn bell_state_body() {
        let out = emit(&bell());
        assert!(out.contains("h q[0];"));
        assert!(out.contains("cx q[0], q[1];"));
        assert!(out.contains("c[0] = measure q[0];"));
        assert!(out.contains("c[1] = measure q[1];"));
    }

    #[test]
    fn named_registers_resolve_offsets() {
        let mut qc = QuantumCircuit::new();
        let data = qc.add_register("data", 3);
        let anc = qc.add_register("ancilla", 2);
        let syn = qc.add_classical_register("syndrome", 2);
        qc.cx(data + 2, anc + 1);
        qc.measure(anc + 1, syn + 1);
        let out = emit(&qc);
        assert!(out.contains("qubit[3] data;"));
        assert!(out.contains("qubit[2] ancilla;"));
        assert!(out.contains("cx data[2], ancilla[1];"));
        assert!(out.contains("syndrome[1] = measure ancilla[1];"));
    }

    #[test]
    fn all_fixed_gates_translate() {
        let mut qc = QuantumCircuit::new();
        let q = qc.add_register("q", 3);
        qc.x(q);
        qc.y(q);
        qc.z(q);
        qc.s(q);
        qc.sdg(q);
        qc.t(q);
        qc.tdg(q);
        qc.cz(q, q + 1);
        qc.swap(q, q + 1);
        qc.ccx(q, q + 1, q + 2);
        qc.reset(q);
        let out = emit(&qc);
        for line in [
            "x q[0];",
            "y q[0];",
            "z q[0];",
            "s q[0];",
            "sdg q[0];",
            "t q[0];",
            "tdg q[0];",
            "cz q[0], q[1];",
            "swap q[0], q[1];",
            "ccx q[0], q[1], q[2];",
            "reset q[0];",
        ] {
            assert!(out.contains(line), "missing `{line}` in:\n{out}");
        }
    }

    #[test]
    fn barrier_variants() {
        let mut qc = QuantumCircuit::new();
        let q = qc.add_register("q", 2);
        qc.barrier();
        qc.barrier_qubits(vec![q, q + 1]);
        let out = emit(&qc);
        assert!(out.contains("barrier;"));
        assert!(out.contains("barrier q[0], q[1];"));
    }

    #[test]
    fn nested_if_is_indented() {
        let mut inner = QuantumCircuit::new();
        inner.x(0);
        let mut qc = QuantumCircuit::new();
        let q = qc.add_register("q", 1);
        let c = qc.add_classical_register("c", 1);
        qc.measure(q, c);
        qc.if_true(c, inner);
        let out = emit(&qc);
        assert!(out.contains("if (c[0] == true) {\n    x q[0];\n}"), "{out}");
    }

    #[test]
    fn noise_channels_become_comments() {
        let mut qc = QuantumCircuit::new();
        let q = qc.add_register("q", 1);
        qc.depolarizing(q, 0.01);
        let out = emit(&qc);
        assert!(out.contains("// depolarizing_noise(q[0], p=0.010000);"));
    }

    #[test]
    fn literal_rotation_angle() {
        let mut qc = QuantumCircuit::new();
        let q = qc.add_register("q", 1);
        qc.rx(q, 0.5);
        assert!(emit(&qc).contains("rx(0.5) q[0];"));
    }

    /// Free parameters must be declared as `input` so the program is valid OpenQASM 3.
    #[test]
    fn free_parameters_are_declared_as_inputs() {
        let mut qc = QuantumCircuit::new();
        let q = qc.add_register("q", 2);
        qc.rx(q, Parameter::new("theta"));
        qc.ry(q + 1, Parameter::new("theta"));
        qc.cp(q, q + 1, Parameter::new("phi"));
        let out = emit(&qc);
        assert_eq!(out.matches("input float[64] theta;").count(), 1, "{out}");
        assert!(out.contains("input float[64] phi;"), "{out}");
        let decl = out.find("input float[64] theta;").unwrap();
        let use_ = out.find("rx(theta) q[0];").unwrap();
        assert!(decl < use_, "parameter must be declared before use");
    }

    #[test]
    fn bound_circuit_has_no_inputs() {
        let mut qc = QuantumCircuit::new();
        let q = qc.add_register("q", 1);
        qc.rz(q, Parameter::new("theta"));
        let bound = qc
            .bind(&std::collections::HashMap::from([("theta", 1.0)]))
            .unwrap();
        assert!(!emit(&bound).contains("input"));
    }

    #[test]
    fn names_cannot_add_statements() {
        let bad = [
            "q; reset r; qubit[5] r",
            "q\nreset r",
            "",
            "1q",
            "q r",
            "q[0]",
            "q//",
            "²",
            "a²",
            "π",
            "ecr",
            "sx",
            "p",
            "cu",
            "qubit",
            "measure",
            "pi",
            "cx",
            "$0",
            "q-r",
            "\"",
        ];
        for name in bad {
            let mut a = QuantumCircuit::new();
            a.add_register(name, 1);
            let mut b = QuantumCircuit::new();
            b.add_classical_register(name, 1);
            let mut c = QuantumCircuit::new();
            c.num_qubits = 1;
            c.rx(0, Parameter::new(name));
            // A parameter only used inside an `if` is declared too.
            let mut d = QuantumCircuit::new();
            let bit = d.add_classical_register("m", 1);
            d.add_register("data", 1);
            d.if_true(bit, c.clone());
            for (what, qc) in [("register", a), ("bits", b), ("parameter", c), ("if", d)] {
                let e = OpenQasm3Generator.generate(&qc).unwrap_err().to_string();
                assert!(
                    e.contains("name") || e.contains("reserved"),
                    "{what} {name:?}: {e}"
                );
            }
        }
        for name in ["_", "q_1", "Theta", "register", "IF", "x1"] {
            let mut qc = QuantumCircuit::new();
            qc.add_register(name, 1);
            assert!(emit(&qc).contains(&format!("qubit[1] {name};")));
        }
        // One name for two things.
        let mut qc = QuantumCircuit::new();
        qc.add_register("a", 1);
        qc.add_classical_register("a", 1);
        assert!(
            OpenQasm3Generator
                .generate(&qc)
                .unwrap_err()
                .to_string()
                .contains("twice")
        );
        let mut qc = QuantumCircuit::new();
        qc.num_qubits = 1;
        qc.rx(0, Parameter::new("q")); // the default register
        assert!(
            OpenQasm3Generator
                .generate(&qc)
                .unwrap_err()
                .to_string()
                .contains("twice")
        );
    }

    /// Referencing a qubit outside every register is a user error, not valid QASM.
    #[test]
    fn out_of_range_qubit_is_an_error() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.x(5);
        assert!(OpenQasm3Generator.generate(&qc).is_err());
    }

    #[test]
    fn invalid_circuits_are_errors_of_the_circuit() {
        type Build<'a> = &'a dyn Fn(&mut QuantumCircuit);
        let builds: [Build; 4] = [
            &|qc| qc.cx(1, 1),
            &|qc| qc.rx(0, f64::INFINITY),
            &|qc| qc.bit_flip(0, 2.0),
            &|qc| qc.controlled(&[0], Gate::Reset(rusq_core::VirtualQubit(1))),
        ];
        for build in builds {
            let mut qc = QuantumCircuit::new();
            qc.add_register("q", 2);
            build(&mut qc);
            let error = OpenQasm3Generator.generate(&qc).unwrap_err();
            assert_eq!(error.to_string(), qc.validate().unwrap_err().to_string());
        }
    }

    #[test]
    fn qubits_of_a_device() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("a", 2);
        qc.add_register("b", 11);
        qc.add_classical_register("c", 2);
        qc.sx(1);
        qc.cz(12, 0);
        qc.barrier_qubits(vec![0, 12]);
        qc.measure(12, 1);
        let mut body = QuantumCircuit::new();
        body.add_register("q", 13);
        body.x(3);
        qc.if_true(1, body);
        let out = DeviceQasm3Generator.generate(&qc).unwrap();
        let expected = "bit[2] c;

sx $1;
cz $12, $0;
barrier $0, $12;
c[1] = measure $12;
if (c[1] == true) {
    x $3;
}
";
        assert!(out.ends_with(expected), "{out}");
        assert!(!out.contains("qubit"), "{out}");

        let read = crate::parse(&out).unwrap();
        assert_eq!(read.num_qubits, 13);
        assert_eq!(
            format!("{:?}", read.instructions),
            format!("{:?}", qc.instructions)
        );

        // Only the device has this name.
        let mut qc = QuantumCircuit::new();
        qc.add_register("$", 1);
        assert!(OpenQasm3Generator.generate(&qc).is_err());
        assert!(DeviceQasm3Generator.generate(&qc).is_ok());
        qc.x(7);
        assert!(DeviceQasm3Generator.generate(&qc).is_err());
    }
}

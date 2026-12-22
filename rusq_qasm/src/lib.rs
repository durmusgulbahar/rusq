use rusq_core::{Gate, QuantumCircuit};
use std::collections::HashSet;
use std::fmt::Write;

/// The Universal Backend Trait
/// Any generator (QASM, Quil, Simulator) must implement this.
pub trait QuantumBackend {
    fn generate(&self, circuit: &QuantumCircuit) -> Result<String, String>;
}

pub struct OpenQasm3Generator;

impl QuantumBackend for OpenQasm3Generator {
    fn generate(&self, circuit: &QuantumCircuit) -> Result<String, String> {
        circuit.validate().map_err(|e| e.to_string())?;
        check_names(circuit)?;
        let mut code = String::new();

        writeln!(&mut code, "OPENQASM 3.0;\ninclude \"stdgates.inc\";\n").unwrap();

        // Qubit register declarations
        if circuit.registers.is_empty() {
            if circuit.num_qubits > 0 {
                writeln!(&mut code, "qubit[{}] q;", circuit.num_qubits).unwrap();
            }
        } else {
            for reg in &circuit.registers {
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
}

/// OpenQASM 3 keywords, types and built-in constants and functions, and the gates this
/// generator uses from `stdgates.inc`: names a program cannot declare again.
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
    "tau",
    "euler",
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
    "CX",
    "h",
    "x",
    "y",
    "z",
    "s",
    "sdg",
    "t",
    "tdg",
    "rx",
    "ry",
    "rz",
    "cx",
    "cz",
    "cp",
    "swap",
    "ccx",
];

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
        let letter = |c: char| c.is_ascii_alphabetic() || c == '_';
        if !name.starts_with(letter) || !name.chars().all(|c| letter(c) || c.is_ascii_digit()) {
            return Err(format!(
                "{name:?} is not a valid name: use letters, digits and '_', not starting with \
                 a digit"
            ));
        }
        if RESERVED.contains(&name) {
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
        .map(|reg| format!("{}[{}]", reg.name, index - reg.offset))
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

fn translate_gate(gate: &Gate, level: usize, ctx: &QuantumCircuit) -> Result<String, String> {
    let prefix = indent(level);

    match gate {
        // --- Single Qubit Gates ---
        Gate::H(q) => Ok(format!("{}h {};", prefix, resolve_qubit(q.0, ctx)?)),
        Gate::X(q) => Ok(format!("{}x {};", prefix, resolve_qubit(q.0, ctx)?)),
        Gate::Y(q) => Ok(format!("{}y {};", prefix, resolve_qubit(q.0, ctx)?)),
        Gate::Z(q) => Ok(format!("{}z {};", prefix, resolve_qubit(q.0, ctx)?)),
        Gate::S(q) => Ok(format!("{}s {};", prefix, resolve_qubit(q.0, ctx)?)),
        Gate::Sdg(q) => Ok(format!("{}sdg {};", prefix, resolve_qubit(q.0, ctx)?)),
        Gate::T(q) => Ok(format!("{}t {};", prefix, resolve_qubit(q.0, ctx)?)),
        Gate::Tdg(q) => Ok(format!("{}tdg {};", prefix, resolve_qubit(q.0, ctx)?)),

        // --- Parametric Gates (Rotations) ---
        Gate::RX(q, expr) => Ok(format!(
            "{}rx({}) {};",
            prefix,
            expr,
            resolve_qubit(q.0, ctx)?
        )),
        Gate::RY(q, expr) => Ok(format!(
            "{}ry({}) {};",
            prefix,
            expr,
            resolve_qubit(q.0, ctx)?
        )),
        Gate::RZ(q, expr) => Ok(format!(
            "{}rz({}) {};",
            prefix,
            expr,
            resolve_qubit(q.0, ctx)?
        )),

        // --- Multi-Qubit Gates ---
        Gate::CX(c, t) => Ok(format!(
            "{}cx {}, {};",
            prefix,
            resolve_qubit(c.0, ctx)?,
            resolve_qubit(t.0, ctx)?
        )),
        Gate::CZ(c, t) => Ok(format!(
            "{}cz {}, {};",
            prefix,
            resolve_qubit(c.0, ctx)?,
            resolve_qubit(t.0, ctx)?
        )),
        Gate::CP(c, t, e) => Ok(format!(
            "{}cp({}) {}, {};",
            prefix,
            e,
            resolve_qubit(c.0, ctx)?,
            resolve_qubit(t.0, ctx)?
        )),
        Gate::SWAP(a, b) => Ok(format!(
            "{}swap {}, {};",
            prefix,
            resolve_qubit(a.0, ctx)?,
            resolve_qubit(b.0, ctx)?
        )),
        Gate::CCX(c1, c2, t) => Ok(format!(
            "{}ccx {}, {}, {};",
            prefix,
            resolve_qubit(c1.0, ctx)?,
            resolve_qubit(c2.0, ctx)?,
            resolve_qubit(t.0, ctx)?
        )),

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
            let val = if condition.1 { 1 } else { 0 };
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
        assert!(out.contains("if (c[0] == 1) {\n    x q[0];\n}"), "{out}");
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
        assert!(emit(&qc).contains("rx(0.5000000000) q[0];"));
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
            "é",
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
                let e = OpenQasm3Generator.generate(&qc).unwrap_err();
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
                .contains("twice")
        );
        let mut qc = QuantumCircuit::new();
        qc.num_qubits = 1;
        qc.rx(0, Parameter::new("q")); // the default register
        assert!(
            OpenQasm3Generator
                .generate(&qc)
                .unwrap_err()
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
}

use rusq_core::{Gate, QuantumCircuit};
use std::fmt::Write;

/// The Universal Backend Trait
/// Any generator (QASM, Quil, Simulator) must implement this.
pub trait QuantumBackend {
    fn generate(&self, circuit: &QuantumCircuit) -> Result<String, String>;
}

pub struct OpenQasm3Generator;

impl QuantumBackend for OpenQasm3Generator {
    fn generate(&self, circuit: &QuantumCircuit) -> Result<String, String> {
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

        // Translate instructions
        for gate in &circuit.instructions {
            let line = translate_gate(gate, 0, circuit)?;
            writeln!(&mut code, "{}", line).map_err(|e| e.to_string())?;
        }

        Ok(code)
    }
}

fn indent(level: usize) -> String {
    "    ".repeat(level)
}

fn resolve_qubit(index: usize, circuit: &QuantumCircuit) -> String {
    if circuit.registers.is_empty() {
        return format!("q[{}]", index);
    }
    for reg in &circuit.registers {
        if index >= reg.offset && index < (reg.offset + reg.size) {
            return format!("{}[{}]", reg.name, index - reg.offset);
        }
    }
    format!("unknown_q[{}]", index)
}

fn resolve_bit(index: usize, circuit: &QuantumCircuit) -> String {
    if circuit.classical_registers.is_empty() {
        return format!("c[{}]", index);
    }
    for reg in &circuit.classical_registers {
        if index >= reg.offset && index < (reg.offset + reg.size) {
            return format!("{}[{}]", reg.name, index - reg.offset);
        }
    }
    format!("unknown_c[{}]", index)
}

fn translate_gate(gate: &Gate, level: usize, ctx: &QuantumCircuit) -> Result<String, String> {
    let prefix = indent(level);

    match gate {
        // --- Single Qubit Gates ---
        Gate::H(q)   => Ok(format!("{}h {};",   prefix, resolve_qubit(q.0, ctx))),
        Gate::X(q)   => Ok(format!("{}x {};",   prefix, resolve_qubit(q.0, ctx))),
        Gate::Y(q)   => Ok(format!("{}y {};",   prefix, resolve_qubit(q.0, ctx))),
        Gate::Z(q)   => Ok(format!("{}z {};",   prefix, resolve_qubit(q.0, ctx))),
        Gate::S(q)   => Ok(format!("{}s {};",   prefix, resolve_qubit(q.0, ctx))),
        Gate::Sdg(q) => Ok(format!("{}sdg {};", prefix, resolve_qubit(q.0, ctx))),
        Gate::T(q)   => Ok(format!("{}t {};",   prefix, resolve_qubit(q.0, ctx))),
        Gate::Tdg(q) => Ok(format!("{}tdg {};", prefix, resolve_qubit(q.0, ctx))),

        // --- Parametric Gates (Rotations) ---
        Gate::RX(q, expr) => Ok(format!("{}rx({}) {};", prefix, expr, resolve_qubit(q.0, ctx))),
        Gate::RY(q, expr) => Ok(format!("{}ry({}) {};", prefix, expr, resolve_qubit(q.0, ctx))),
        Gate::RZ(q, expr) => Ok(format!("{}rz({}) {};", prefix, expr, resolve_qubit(q.0, ctx))),

        // --- Multi-Qubit Gates ---
        Gate::CX(c, t)   => Ok(format!("{}cx {}, {};",   prefix, resolve_qubit(c.0, ctx), resolve_qubit(t.0, ctx))),
        Gate::CZ(c, t)   => Ok(format!("{}cz {}, {};",   prefix, resolve_qubit(c.0, ctx), resolve_qubit(t.0, ctx))),
        Gate::CP(c, t, e) => Ok(format!("{}cp({}) {}, {};", prefix, e, resolve_qubit(c.0, ctx), resolve_qubit(t.0, ctx))),
        Gate::SWAP(a, b) => Ok(format!("{}swap {}, {};", prefix, resolve_qubit(a.0, ctx), resolve_qubit(b.0, ctx))),
        Gate::CCX(c1, c2, t) => Ok(format!(
            "{}ccx {}, {}, {};",
            prefix,
            resolve_qubit(c1.0, ctx),
            resolve_qubit(c2.0, ctx),
            resolve_qubit(t.0, ctx)
        )),

        // --- Measurement & Reset ---
        Gate::Measure(q, b) => Ok(format!(
            "{}{} = measure {};",
            prefix,
            resolve_bit(b.0, ctx),
            resolve_qubit(q.0, ctx)
        )),
        Gate::Reset(q) => Ok(format!("{}reset {};", prefix, resolve_qubit(q.0, ctx))),

        // --- Barrier ---
        Gate::Barrier(qubits) => {
            if qubits.is_empty() {
                Ok(format!("{}barrier;", prefix))
            } else {
                let args: Vec<String> = qubits.iter().map(|q| resolve_qubit(q.0, ctx)).collect();
                Ok(format!("{}barrier {};", prefix, args.join(", ")))
            }
        }

        // --- Noise (not representable in standard QASM — skip with comment) ---
        Gate::DepolarizingNoise(q, p) => Ok(format!(
            "{}// depolarizing_noise({}, p={:.6});",
            prefix,
            resolve_qubit(q.0, ctx),
            p
        )),
        Gate::AmplitudeDamping(q, p) => Ok(format!(
            "{}// amplitude_damping({}, p={:.6});",
            prefix,
            resolve_qubit(q.0, ctx),
            p
        )),
        Gate::PhaseDamping(q, p) => Ok(format!(
            "{}// phase_damping({}, p={:.6});",
            prefix,
            resolve_qubit(q.0, ctx),
            p
        )),
        Gate::BitFlip(q, p) => Ok(format!(
            "{}// bit_flip({}, p={:.6});",
            prefix,
            resolve_qubit(q.0, ctx),
            p
        )),
        Gate::PhaseFlip(q, p) => Ok(format!(
            "{}// phase_flip({}, p={:.6});",
            prefix,
            resolve_qubit(q.0, ctx),
            p
        )),

        // --- Recursive: If block ---
        Gate::If { condition, then_branch } => {
            let bit_idx = (condition.0).0;
            let val = if condition.1 { 1 } else { 0 };
            let mut block = format!(
                "{}if ({} == {}) {{\n",
                prefix,
                resolve_bit(bit_idx, ctx),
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

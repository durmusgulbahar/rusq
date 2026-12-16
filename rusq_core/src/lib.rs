pub mod draw;
pub mod error;
pub mod optimization;

pub use draw::draw as draw_circuit;
pub use error::RusqError;

use std::collections::HashMap;

// ─── Primitive Wrapper Types ───────────────────────────────────────────────

/// Type-safe qubit index wrapper. Prevents mixing qubit/bit indices at compile time.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct VirtualQubit(pub usize);

/// Type-safe classical bit index wrapper.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct VirtualBit(pub usize);

// ─── Parameter Types ───────────────────────────────────────────────────────

/// A named symbolic parameter for use in rotation gates.
///
/// ```
/// use rusq_core::{Parameter, ParameterExpr};
///
/// let theta = Parameter::new("theta");
/// ```
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct Parameter {
    pub name: String,
}

impl Parameter {
    pub fn new(name: &str) -> Self {
        Self {
            name: name.to_string(),
        }
    }
}

impl std::fmt::Display for Parameter {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.name)
    }
}

/// Either a concrete angle (radians) or a symbolic parameter placeholder.
#[derive(Debug, Clone, PartialEq)]
pub enum ParameterExpr {
    Literal(f64),
    Param(Parameter),
}

impl ParameterExpr {
    /// Extract the concrete f64 value. Panics if the parameter is not yet bound.
    pub fn to_f64(&self) -> f64 {
        match self {
            ParameterExpr::Literal(v) => *v,
            ParameterExpr::Param(p) => panic!(
                "Parameter '{}' is unbound — call circuit.bind() before simulation.",
                p.name
            ),
        }
    }

    fn substitute(&self, map: &HashMap<String, f64>) -> Result<ParameterExpr, RusqError> {
        match self {
            ParameterExpr::Literal(v) => Ok(ParameterExpr::Literal(*v)),
            ParameterExpr::Param(p) => map
                .get(&p.name)
                .map(|&v| ParameterExpr::Literal(v))
                .ok_or_else(|| RusqError::UnboundParameter(p.name.clone())),
        }
    }
}

impl std::fmt::Display for ParameterExpr {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            ParameterExpr::Literal(v) => write!(f, "{:.10}", v),
            ParameterExpr::Param(p) => write!(f, "{}", p.name),
        }
    }
}

/// Conversion trait so both `f64` and `Parameter` can be passed to rotation methods.
pub trait IntoParamExpr {
    fn into_param_expr(self) -> ParameterExpr;
}

impl IntoParamExpr for f64 {
    fn into_param_expr(self) -> ParameterExpr {
        ParameterExpr::Literal(self)
    }
}

impl IntoParamExpr for Parameter {
    fn into_param_expr(self) -> ParameterExpr {
        ParameterExpr::Param(self)
    }
}

impl IntoParamExpr for ParameterExpr {
    fn into_param_expr(self) -> ParameterExpr {
        self
    }
}

// ─── Gate Enum (IR Nodes) ──────────────────────────────────────────────────

/// All quantum and classical operations representable in Rusq IR.
#[derive(Debug, Clone, PartialEq)]
pub enum Gate {
    // --- Single-Qubit Gates ---
    H(VirtualQubit),
    X(VirtualQubit),
    Y(VirtualQubit),
    Z(VirtualQubit),

    // --- Phase Gates ---
    S(VirtualQubit),   // Phase π/2
    Sdg(VirtualQubit), // Phase −π/2 (inverse S)
    T(VirtualQubit),   // Phase π/4
    Tdg(VirtualQubit), // Phase −π/4 (inverse T)

    // --- Rotation Gates (angles may be symbolic) ---
    RX(VirtualQubit, ParameterExpr),
    RY(VirtualQubit, ParameterExpr),
    RZ(VirtualQubit, ParameterExpr),

    // --- Two-Qubit Gates ---
    CX(VirtualQubit, VirtualQubit), // CNOT: (control, target)
    CZ(VirtualQubit, VirtualQubit),
    SWAP(VirtualQubit, VirtualQubit),
    /// Controlled-phase gate: applies e^{iθ} to |11⟩. (control, target, angle)
    CP(VirtualQubit, VirtualQubit, ParameterExpr),

    // --- Three-Qubit Gates ---
    CCX(VirtualQubit, VirtualQubit, VirtualQubit), // Toffoli

    // --- Measurement & Control ---
    Measure(VirtualQubit, VirtualBit),
    Reset(VirtualQubit),
    Barrier(Vec<VirtualQubit>),

    // --- Noise Channels (for Monte Carlo / density-matrix simulation) ---
    /// Pauli depolarizing channel: applies X, Y, or Z with equal probability p/3 each.
    DepolarizingNoise(VirtualQubit, f64),
    /// Amplitude damping (T1 decay): |1⟩ → |0⟩ with probability p.
    AmplitudeDamping(VirtualQubit, f64),
    /// Phase damping (T2 dephasing): kills off-diagonal coherences with probability p.
    PhaseDamping(VirtualQubit, f64),
    /// Bit-flip channel: applies X with probability p.
    BitFlip(VirtualQubit, f64),
    /// Phase-flip channel: applies Z with probability p.
    PhaseFlip(VirtualQubit, f64),

    // --- Dynamic Circuits (feed-forward) ---
    If {
        condition: (VirtualBit, bool),
        then_branch: Vec<Gate>,
    },
}

impl Gate {
    /// Qubits this gate acts on directly (an `If` returns none; see its body).
    pub fn qubits(&self) -> Vec<usize> {
        match self {
            Gate::H(q)
            | Gate::X(q)
            | Gate::Y(q)
            | Gate::Z(q)
            | Gate::S(q)
            | Gate::Sdg(q)
            | Gate::T(q)
            | Gate::Tdg(q)
            | Gate::RX(q, _)
            | Gate::RY(q, _)
            | Gate::RZ(q, _)
            | Gate::Measure(q, _)
            | Gate::Reset(q)
            | Gate::DepolarizingNoise(q, _)
            | Gate::AmplitudeDamping(q, _)
            | Gate::PhaseDamping(q, _)
            | Gate::BitFlip(q, _)
            | Gate::PhaseFlip(q, _) => vec![q.0],
            Gate::CX(a, b) | Gate::CZ(a, b) | Gate::SWAP(a, b) | Gate::CP(a, b, _) => {
                vec![a.0, b.0]
            }
            Gate::CCX(a, b, c) => vec![a.0, b.0, c.0],
            Gate::Barrier(qs) => qs.iter().map(|q| q.0).collect(),
            Gate::If { .. } => vec![],
        }
    }
}

// ─── Register Types ────────────────────────────────────────────────────────

/// A named group of qubits (e.g. "data", "ancilla").
#[derive(Debug, Clone)]
pub struct Register {
    pub name: String,
    pub size: usize,
    pub offset: usize,
}

/// A named group of classical bits (e.g. "syndrome", "result").
#[derive(Debug, Clone)]
pub struct ClassicalRegister {
    pub name: String,
    pub size: usize,
    pub offset: usize,
}

// ─── QuantumCircuit ────────────────────────────────────────────────────────

/// The central IR struct for Rusq.
///
/// `QuantumCircuit` holds a flat instruction list plus a symbol table of named
/// qubit and classical registers. It is backend-agnostic: the same circuit can
/// be compiled to OpenQASM, simulated with `StatevectorSimulator`, or analysed
/// by a compiler pass.
///
/// # Example
/// ```
/// use rusq_core::QuantumCircuit;
///
/// let mut qc = QuantumCircuit::new();
/// let q = qc.add_register("q", 2);
/// let c = qc.add_classical_register("c", 2);
///
/// qc.h(q);
/// qc.cx(q, q + 1);
/// qc.measure(q,     c);
/// qc.measure(q + 1, c + 1);
/// ```
#[derive(Debug, Clone)]
pub struct QuantumCircuit {
    pub instructions: Vec<Gate>,
    pub num_qubits: usize,
    pub num_bits: usize,
    pub registers: Vec<Register>,
    pub classical_registers: Vec<ClassicalRegister>,
}

impl QuantumCircuit {
    pub fn new() -> Self {
        Self {
            instructions: Vec::new(),
            num_qubits: 0,
            num_bits: 0,
            registers: Vec::new(),
            classical_registers: Vec::new(),
        }
    }

    /// Adds a named qubit register. Returns the global start index (offset).
    pub fn add_register(&mut self, name: &str, size: usize) -> usize {
        let offset = self.num_qubits;
        self.registers.push(Register {
            name: name.to_string(),
            size,
            offset,
        });
        self.num_qubits += size;
        offset
    }

    /// Adds a named classical register. Returns the global start index (offset).
    pub fn add_classical_register(&mut self, name: &str, size: usize) -> usize {
        let offset = self.num_bits;
        self.classical_registers.push(ClassicalRegister {
            name: name.to_string(),
            size,
            offset,
        });
        self.num_bits += size;
        offset
    }

    pub fn add_gate(&mut self, gate: Gate) {
        self.instructions.push(gate);
    }

    pub fn num_qubits(&self) -> usize {
        self.num_qubits
    }
    pub fn num_bits(&self) -> usize {
        self.num_bits
    }

    // --- Single-Qubit Gates ---
    pub fn h(&mut self, qubit: usize) {
        self.add_gate(Gate::H(VirtualQubit(qubit)));
    }
    pub fn x(&mut self, qubit: usize) {
        self.add_gate(Gate::X(VirtualQubit(qubit)));
    }
    pub fn y(&mut self, qubit: usize) {
        self.add_gate(Gate::Y(VirtualQubit(qubit)));
    }
    pub fn z(&mut self, qubit: usize) {
        self.add_gate(Gate::Z(VirtualQubit(qubit)));
    }
    pub fn s(&mut self, qubit: usize) {
        self.add_gate(Gate::S(VirtualQubit(qubit)));
    }
    pub fn sdg(&mut self, qubit: usize) {
        self.add_gate(Gate::Sdg(VirtualQubit(qubit)));
    }
    pub fn t(&mut self, qubit: usize) {
        self.add_gate(Gate::T(VirtualQubit(qubit)));
    }
    pub fn tdg(&mut self, qubit: usize) {
        self.add_gate(Gate::Tdg(VirtualQubit(qubit)));
    }

    // --- Rotation Gates (accept f64 or Parameter via IntoParamExpr) ---
    pub fn rx(&mut self, qubit: usize, theta: impl IntoParamExpr) {
        self.add_gate(Gate::RX(VirtualQubit(qubit), theta.into_param_expr()));
    }
    pub fn ry(&mut self, qubit: usize, theta: impl IntoParamExpr) {
        self.add_gate(Gate::RY(VirtualQubit(qubit), theta.into_param_expr()));
    }
    pub fn rz(&mut self, qubit: usize, theta: impl IntoParamExpr) {
        self.add_gate(Gate::RZ(VirtualQubit(qubit), theta.into_param_expr()));
    }

    // --- Two-Qubit Gates ---
    pub fn cx(&mut self, control: usize, target: usize) {
        self.add_gate(Gate::CX(VirtualQubit(control), VirtualQubit(target)));
    }
    pub fn cz(&mut self, control: usize, target: usize) {
        self.add_gate(Gate::CZ(VirtualQubit(control), VirtualQubit(target)));
    }
    /// Controlled-phase: applies e^{iθ} to |11⟩. Accepts f64 or Parameter.
    pub fn cp(&mut self, control: usize, target: usize, theta: impl IntoParamExpr) {
        self.add_gate(Gate::CP(
            VirtualQubit(control),
            VirtualQubit(target),
            theta.into_param_expr(),
        ));
    }
    pub fn swap(&mut self, q1: usize, q2: usize) {
        self.add_gate(Gate::SWAP(VirtualQubit(q1), VirtualQubit(q2)));
    }

    // --- Three-Qubit Gates ---
    pub fn ccx(&mut self, c1: usize, c2: usize, target: usize) {
        self.add_gate(Gate::CCX(
            VirtualQubit(c1),
            VirtualQubit(c2),
            VirtualQubit(target),
        ));
    }

    // --- Measurement & Control ---
    pub fn measure(&mut self, qubit: usize, bit: usize) {
        self.add_gate(Gate::Measure(VirtualQubit(qubit), VirtualBit(bit)));
    }
    /// Measure every qubit into a new classical register named `meas`.
    ///
    /// Qubit `i` is measured into `meas[i]`. Existing classical bits are kept,
    /// so `meas` starts after them.
    pub fn measure_all(&mut self) {
        let n = self.num_qubits;
        let offset = self.add_classical_register("meas", n);
        for q in 0..n {
            self.measure(q, offset + q);
        }
    }

    pub fn reset(&mut self, qubit: usize) {
        self.add_gate(Gate::Reset(VirtualQubit(qubit)));
    }
    pub fn barrier(&mut self) {
        self.add_gate(Gate::Barrier(vec![]));
    }
    pub fn barrier_qubits(&mut self, qubits: Vec<usize>) {
        self.add_gate(Gate::Barrier(
            qubits.into_iter().map(VirtualQubit).collect(),
        ));
    }

    // --- Noise Channels ---

    /// Depolarizing noise: X, Y, or Z applied with probability p/3 each.
    pub fn depolarizing(&mut self, qubit: usize, p: f64) {
        self.add_gate(Gate::DepolarizingNoise(VirtualQubit(qubit), p));
    }

    /// Amplitude damping (T1 decay): |1⟩ → |0⟩ with probability p.
    pub fn amplitude_damping(&mut self, qubit: usize, p: f64) {
        self.add_gate(Gate::AmplitudeDamping(VirtualQubit(qubit), p));
    }

    /// Phase damping (T2 dephasing): off-diagonal coherence decay with probability p.
    pub fn phase_damping(&mut self, qubit: usize, p: f64) {
        self.add_gate(Gate::PhaseDamping(VirtualQubit(qubit), p));
    }

    /// Bit-flip channel: X applied with probability p.
    pub fn bit_flip(&mut self, qubit: usize, p: f64) {
        self.add_gate(Gate::BitFlip(VirtualQubit(qubit), p));
    }

    /// Phase-flip channel: Z applied with probability p.
    pub fn phase_flip(&mut self, qubit: usize, p: f64) {
        self.add_gate(Gate::PhaseFlip(VirtualQubit(qubit), p));
    }

    pub fn add_noise(&mut self, qubit: usize, p: f64) {
        self.depolarizing(qubit, p);
    }

    // --- Dynamic Circuits ---

    /// Conditionally execute `sub_circuit` if classical bit `bit` == 1.
    pub fn if_true(&mut self, bit: usize, sub_circuit: QuantumCircuit) {
        self.add_gate(Gate::If {
            condition: (VirtualBit(bit), true),
            then_branch: sub_circuit.instructions,
        });
    }

    /// Conditionally execute `sub_circuit` if classical bit `bit` equals `value`.
    pub fn if_eq(&mut self, bit: usize, value: bool, sub_circuit: QuantumCircuit) {
        self.add_gate(Gate::If {
            condition: (VirtualBit(bit), value),
            then_branch: sub_circuit.instructions,
        });
    }

    /// Append all gates from `other` onto this circuit.
    pub fn compose(&mut self, other: &QuantumCircuit) {
        self.instructions.extend(other.instructions.clone());
    }

    // --- Parameterized Circuits ---

    /// Return all unique unbound parameters in this circuit (depth-first order).
    pub fn parameters(&self) -> Vec<Parameter> {
        fn collect(instructions: &[Gate], out: &mut Vec<Parameter>) {
            for gate in instructions {
                match gate {
                    Gate::RX(_, ParameterExpr::Param(p))
                    | Gate::RY(_, ParameterExpr::Param(p))
                    | Gate::RZ(_, ParameterExpr::Param(p))
                    | Gate::CP(_, _, ParameterExpr::Param(p)) => {
                        if !out.contains(p) {
                            out.push(p.clone());
                        }
                    }
                    Gate::If { then_branch, .. } => collect(then_branch, out),
                    _ => {}
                }
            }
        }
        let mut params = Vec::new();
        collect(&self.instructions, &mut params);
        params
    }

    /// Substitute symbolic parameters with concrete `f64` values.
    ///
    /// Returns a new fully-bound circuit; the original is unchanged.
    /// Returns `Err` if any parameter listed in the circuit is missing from `params`.
    pub fn bind(&self, params: &HashMap<&str, f64>) -> Result<QuantumCircuit, RusqError> {
        let map: HashMap<String, f64> = params.iter().map(|(&k, &v)| (k.to_string(), v)).collect();

        fn bind_gate(gate: &Gate, map: &HashMap<String, f64>) -> Result<Gate, RusqError> {
            match gate {
                Gate::RX(q, expr) => Ok(Gate::RX(*q, expr.substitute(map)?)),
                Gate::RY(q, expr) => Ok(Gate::RY(*q, expr.substitute(map)?)),
                Gate::RZ(q, expr) => Ok(Gate::RZ(*q, expr.substitute(map)?)),
                Gate::CP(c, t, expr) => Ok(Gate::CP(*c, *t, expr.substitute(map)?)),
                Gate::If {
                    condition,
                    then_branch,
                } => {
                    let bound = then_branch
                        .iter()
                        .map(|g| bind_gate(g, map))
                        .collect::<Result<Vec<_>, _>>()?;
                    Ok(Gate::If {
                        condition: *condition,
                        then_branch: bound,
                    })
                }
                other => Ok(other.clone()),
            }
        }

        let mut result = self.clone();
        result.instructions = self
            .instructions
            .iter()
            .map(|g| bind_gate(g, &map))
            .collect::<Result<Vec<_>, _>>()?;

        Ok(result)
    }

    /// Check that the circuit is well formed:
    /// every qubit and bit index exists, no gate uses the same qubit twice,
    /// and every noise probability is in `[0, 1]`.
    pub fn validate(&self) -> Result<(), RusqError> {
        fn check(qc: &QuantumCircuit, gates: &[Gate]) -> Result<(), RusqError> {
            for gate in gates {
                let qubits = gate.qubits();
                for (i, &q) in qubits.iter().enumerate() {
                    if q >= qc.num_qubits {
                        return Err(RusqError::QubitOutOfBounds(q, qc.num_qubits));
                    }
                    if !matches!(gate, Gate::Barrier(_)) && qubits[..i].contains(&q) {
                        return Err(RusqError::DuplicateQubit(q));
                    }
                }
                match gate {
                    Gate::Measure(_, b)
                    | Gate::If {
                        condition: (b, _), ..
                    } if b.0 >= qc.num_bits => {
                        return Err(RusqError::BitOutOfBounds(b.0, qc.num_bits));
                    }
                    Gate::DepolarizingNoise(_, p)
                    | Gate::AmplitudeDamping(_, p)
                    | Gate::PhaseDamping(_, p)
                    | Gate::BitFlip(_, p)
                    | Gate::PhaseFlip(_, p)
                        if !(0.0..=1.0).contains(p) =>
                    {
                        return Err(RusqError::InvalidProbability(*p));
                    }
                    Gate::If { then_branch, .. } => check(qc, then_branch)?,
                    _ => {}
                }
            }
            Ok(())
        }
        check(self, &self.instructions)
    }

    /// Return an ASCII diagram of the circuit as a `String`.
    ///
    /// Qubit wires use `─`, classical wires use `═`.
    /// Multi-qubit gate spans are connected with `│`.
    pub fn draw(&self) -> String {
        crate::draw::draw(self)
    }
}

impl Default for QuantumCircuit {
    fn default() -> Self {
        Self::new()
    }
}

// ─── Unit Tests ───────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

    #[test]
    fn test_parameter_creation() {
        let theta = Parameter::new("theta");
        assert_eq!(theta.name, "theta");
    }

    #[test]
    fn test_rx_with_f64() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.rx(0, std::f64::consts::FRAC_PI_2);
        assert_eq!(qc.parameters().len(), 0);
        matches!(&qc.instructions[0], Gate::RX(_, ParameterExpr::Literal(_)));
    }

    #[test]
    fn test_rx_with_parameter() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        let theta = Parameter::new("theta");
        qc.rx(0, theta.clone());
        let params = qc.parameters();
        assert_eq!(params.len(), 1);
        assert_eq!(params[0], theta);
    }

    #[test]
    fn test_bind_replaces_parameter() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.rx(0, Parameter::new("theta"));

        let mut map = HashMap::new();
        map.insert("theta", std::f64::consts::FRAC_PI_2);
        let bound = qc.bind(&map).expect("bind should succeed");

        assert_eq!(bound.parameters().len(), 0);
        match &bound.instructions[0] {
            Gate::RX(_, ParameterExpr::Literal(v)) => {
                assert!((v - std::f64::consts::FRAC_PI_2).abs() < 1e-10);
            }
            _ => panic!("expected RX with Literal after bind"),
        }
    }

    #[test]
    fn test_bind_error_on_missing_parameter() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.rx(0, Parameter::new("theta"));

        let result = qc.bind(&HashMap::new());
        assert!(result.is_err(), "bind should fail for missing parameter");
        assert!(matches!(
            result.unwrap_err(),
            RusqError::UnboundParameter(_)
        ));
    }

    #[test]
    fn test_parameters_deduplicated() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 2);
        let theta = Parameter::new("theta");
        qc.rx(0, theta.clone());
        qc.ry(1, theta.clone());
        // Same parameter used twice — should appear once in parameters()
        assert_eq!(qc.parameters().len(), 1);
    }

    #[test]
    fn test_multiple_distinct_parameters() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 2);
        qc.rx(0, Parameter::new("theta"));
        qc.ry(1, Parameter::new("phi"));
        assert_eq!(qc.parameters().len(), 2);
    }

    #[test]
    fn test_bind_nested_if() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.add_classical_register("c", 1);

        let mut inner = QuantumCircuit::new();
        inner.rx(0, Parameter::new("theta"));
        qc.if_true(0, inner);

        let mut map = HashMap::new();
        map.insert("theta", 1.0_f64);
        let bound = qc.bind(&map).expect("bind nested should succeed");
        assert_eq!(bound.parameters().len(), 0);
    }

    #[test]
    fn test_param_expr_display_literal() {
        let expr = ParameterExpr::Literal(std::f64::consts::FRAC_PI_2);
        assert!(expr.to_string().starts_with("1.57079632"));
    }

    fn small() -> QuantumCircuit {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 2);
        qc.add_classical_register("c", 1);
        qc
    }

    #[test]
    fn test_validate_accepts_valid_circuit() {
        let mut qc = small();
        qc.h(0);
        qc.cx(0, 1);
        qc.depolarizing(1, 0.0);
        qc.bit_flip(0, 1.0);
        qc.measure(1, 0);
        let mut fix = QuantumCircuit::new();
        fix.x(1);
        qc.if_true(0, fix);
        assert!(qc.validate().is_ok());
    }

    #[test]
    fn test_validate_rejects_qubit_out_of_range() {
        let mut qc = small();
        qc.x(5);
        assert!(matches!(
            qc.validate(),
            Err(RusqError::QubitOutOfBounds(5, 2))
        ));
    }

    #[test]
    fn test_validate_rejects_qubit_out_of_range_inside_if() {
        let mut qc = small();
        let mut inner = QuantumCircuit::new();
        inner.cx(0, 9);
        qc.if_true(0, inner);
        assert!(matches!(
            qc.validate(),
            Err(RusqError::QubitOutOfBounds(9, 2))
        ));
    }

    #[test]
    fn test_validate_rejects_bit_out_of_range() {
        let mut qc = small();
        qc.measure(0, 7);
        assert!(matches!(
            qc.validate(),
            Err(RusqError::BitOutOfBounds(7, 1))
        ));
        let mut qc = small();
        qc.if_true(3, QuantumCircuit::new());
        assert!(matches!(
            qc.validate(),
            Err(RusqError::BitOutOfBounds(3, 1))
        ));
    }

    #[test]
    fn test_validate_rejects_repeated_qubit_in_gate() {
        let mut qc = small();
        qc.cx(1, 1);
        assert!(matches!(qc.validate(), Err(RusqError::DuplicateQubit(1))));
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 3);
        qc.ccx(0, 2, 0);
        assert!(matches!(qc.validate(), Err(RusqError::DuplicateQubit(0))));
    }

    #[test]
    fn test_validate_rejects_bad_probabilities() {
        for p in [-0.1, 1.5, f64::NAN] {
            let mut qc = small();
            qc.amplitude_damping(0, p);
            assert!(
                matches!(qc.validate(), Err(RusqError::InvalidProbability(_))),
                "p = {p}"
            );
        }
    }

    #[test]
    fn test_measure_all_adds_register_and_measurements() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 3);
        qc.h(0);
        qc.measure_all();
        assert_eq!(qc.num_bits(), 3);
        assert_eq!(qc.classical_registers.last().unwrap().name, "meas");
        let measures: Vec<_> = qc
            .instructions
            .iter()
            .filter_map(|g| match g {
                Gate::Measure(q, b) => Some((q.0, b.0)),
                _ => None,
            })
            .collect();
        assert_eq!(measures, vec![(0, 0), (1, 1), (2, 2)]);
    }

    #[test]
    fn test_measure_all_appends_after_existing_bits() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 2);
        qc.add_classical_register("syndrome", 1);
        qc.measure_all();
        assert_eq!(qc.num_bits(), 3);
        assert!(
            qc.instructions
                .contains(&Gate::Measure(VirtualQubit(1), VirtualBit(2)))
        );
    }

    #[test]
    fn test_param_expr_display_param() {
        let expr = ParameterExpr::Param(Parameter::new("theta"));
        assert_eq!(expr.to_string(), "theta");
    }
}

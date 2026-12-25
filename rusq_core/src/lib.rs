pub mod draw;
pub mod error;
pub mod gate;
pub mod limits;
pub mod optimization;
pub mod param;

pub use draw::draw as draw_circuit;
pub use error::RusqError;
pub use gate::{Gate, Matrix, Unitary};
pub use param::{IntoParamExpr, Parameter, ParameterExpr};

use std::collections::{BTreeMap, HashMap};

// ─── Primitive Wrapper Types ───────────────────────────────────────────────

/// Type-safe qubit index wrapper. Prevents mixing qubit/bit indices at compile time.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct VirtualQubit(pub usize);

/// Type-safe classical bit index wrapper.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct VirtualBit(pub usize);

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
    /// Does nothing (an idle qubit).
    pub fn id(&mut self, qubit: usize) {
        self.add_gate(Gate::I(VirtualQubit(qubit)));
    }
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

    /// √X
    pub fn sx(&mut self, qubit: usize) {
        self.add_gate(Gate::SX(VirtualQubit(qubit)));
    }
    pub fn sxdg(&mut self, qubit: usize) {
        self.add_gate(Gate::SXdg(VirtualQubit(qubit)));
    }

    // --- Rotation Gates (accept f64 or Parameter via IntoParamExpr) ---
    /// Phase: applies e^{iλ} to |1⟩.
    pub fn p(&mut self, qubit: usize, lambda: impl IntoParamExpr) {
        self.add_gate(Gate::P(VirtualQubit(qubit), lambda.into_param_expr()));
    }
    /// Any single-qubit gate, up to a global phase; see [`Gate::U`].
    pub fn u(
        &mut self,
        qubit: usize,
        theta: impl IntoParamExpr,
        phi: impl IntoParamExpr,
        lambda: impl IntoParamExpr,
    ) {
        let (theta, phi) = (theta.into_param_expr(), phi.into_param_expr());
        let lambda = lambda.into_param_expr();
        self.add_gate(Gate::U(VirtualQubit(qubit), theta, phi, lambda));
    }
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

    /// exp(-iθ/2 X⊗X)
    pub fn rxx(&mut self, q1: usize, q2: usize, theta: impl IntoParamExpr) {
        let (a, b) = (VirtualQubit(q1), VirtualQubit(q2));
        self.add_gate(Gate::RXX(a, b, theta.into_param_expr()));
    }
    /// exp(-iθ/2 Y⊗Y)
    pub fn ryy(&mut self, q1: usize, q2: usize, theta: impl IntoParamExpr) {
        let (a, b) = (VirtualQubit(q1), VirtualQubit(q2));
        self.add_gate(Gate::RYY(a, b, theta.into_param_expr()));
    }
    /// exp(-iθ/2 Z⊗Z)
    pub fn rzz(&mut self, q1: usize, q2: usize, theta: impl IntoParamExpr) {
        let (a, b) = (VirtualQubit(q1), VirtualQubit(q2));
        self.add_gate(Gate::RZZ(a, b, theta.into_param_expr()));
    }
    /// Echoed cross-resonance.
    pub fn ecr(&mut self, q1: usize, q2: usize) {
        self.add_gate(Gate::ECR(VirtualQubit(q1), VirtualQubit(q2)));
    }

    // --- Controlled Gates ---
    /// `gate`, only where all `controls` are |1⟩.
    ///
    /// ```
    /// use rusq_core::{Gate, QuantumCircuit, VirtualQubit};
    ///
    /// let mut qc = QuantumCircuit::new();
    /// qc.add_register("q", 4);
    /// qc.controlled(&[0, 1, 2], Gate::X(VirtualQubit(3)));
    /// assert_eq!(qc.instructions[0].name(), "cccx");
    /// ```
    pub fn controlled(&mut self, controls: &[usize], gate: Gate) {
        let controls = controls.iter().map(|&q| VirtualQubit(q)).collect();
        self.add_gate(Gate::controlled(controls, gate));
    }
    pub fn cy(&mut self, control: usize, target: usize) {
        self.controlled(&[control], Gate::Y(VirtualQubit(target)));
    }
    pub fn ch(&mut self, control: usize, target: usize) {
        self.controlled(&[control], Gate::H(VirtualQubit(target)));
    }
    pub fn csx(&mut self, control: usize, target: usize) {
        self.controlled(&[control], Gate::SX(VirtualQubit(target)));
    }
    pub fn crx(&mut self, control: usize, target: usize, theta: impl IntoParamExpr) {
        let gate = Gate::RX(VirtualQubit(target), theta.into_param_expr());
        self.controlled(&[control], gate);
    }
    pub fn cry(&mut self, control: usize, target: usize, theta: impl IntoParamExpr) {
        let gate = Gate::RY(VirtualQubit(target), theta.into_param_expr());
        self.controlled(&[control], gate);
    }
    pub fn crz(&mut self, control: usize, target: usize, theta: impl IntoParamExpr) {
        let gate = Gate::RZ(VirtualQubit(target), theta.into_param_expr());
        self.controlled(&[control], gate);
    }
    /// Controlled [`Gate::U`] (Qiskit's `cu` with γ = 0).
    pub fn cu(
        &mut self,
        control: usize,
        target: usize,
        theta: impl IntoParamExpr,
        phi: impl IntoParamExpr,
        lambda: impl IntoParamExpr,
    ) {
        let (theta, phi) = (theta.into_param_expr(), phi.into_param_expr());
        let gate = Gate::U(VirtualQubit(target), theta, phi, lambda.into_param_expr());
        self.controlled(&[control], gate);
    }
    /// Swaps two qubits where the control is |1⟩ (Fredkin).
    pub fn cswap(&mut self, control: usize, q1: usize, q2: usize) {
        self.controlled(&[control], Gate::SWAP(VirtualQubit(q1), VirtualQubit(q2)));
    }
    pub fn ccz(&mut self, c1: usize, c2: usize, target: usize) {
        self.controlled(&[c1, c2], Gate::Z(VirtualQubit(target)));
    }
    /// X with any number of controls.
    pub fn mcx(&mut self, controls: &[usize], target: usize) {
        self.controlled(controls, Gate::X(VirtualQubit(target)));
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

    // --- Whole circuits ---

    /// The circuit that undoes this one. An error if it measures, resets or has noise.
    ///
    /// ```
    /// use rusq_core::QuantumCircuit;
    ///
    /// let mut qc = QuantumCircuit::new();
    /// qc.add_register("q", 2);
    /// qc.s(0);
    /// qc.cx(0, 1);
    /// let undo = qc.inverse().unwrap();
    /// let names: Vec<String> = undo.instructions.iter().map(|g| g.name()).collect();
    /// assert_eq!(names, ["cx", "sdg"]);
    /// ```
    pub fn inverse(&self) -> Result<QuantumCircuit, RusqError> {
        Ok(QuantumCircuit {
            instructions: gate::inverse_of(&self.instructions)?,
            ..self.clone()
        })
    }

    /// The circuit `n` times in a row; its inverse if `n` is negative.
    pub fn power(&self, n: i32) -> Result<QuantumCircuit, RusqError> {
        let one = if n < 0 { self.inverse()? } else { self.clone() };
        let times = 0..n.unsigned_abs();
        Ok(QuantumCircuit {
            instructions: times.flat_map(|_| one.instructions.clone()).collect(),
            ..one.clone()
        })
    }

    /// Number of steps if everything runs as early as possible: the longest chain of
    /// operations that wait for each other. Operations wait for their qubits and classical
    /// bits, and at barriers. Barriers and noise take no time; an `if` counts as one step.
    pub fn depth(&self) -> usize {
        fn wires(gate: &Gate, circuit: &QuantumCircuit, out: &mut Vec<usize>) {
            match gate {
                Gate::Barrier(qs) if qs.is_empty() => out.extend(0..circuit.num_qubits),
                Gate::Measure(q, b) => out.extend([q.0, circuit.num_qubits + b.0]),
                Gate::If {
                    condition: (b, _),
                    then_branch,
                } => {
                    out.push(circuit.num_qubits + b.0);
                    then_branch.iter().for_each(|g| wires(g, circuit, out));
                }
                _ => out.extend(gate.qubits()),
            }
        }
        let mut busy: HashMap<usize, usize> = HashMap::new();
        let mut depth = 0;
        for gate in &self.instructions {
            let mut on = Vec::new();
            wires(gate, self, &mut on);
            let start = on.iter().filter_map(|w| busy.get(w)).max();
            let is_timed = !matches!(gate, Gate::Barrier(_)) && !gate.is_noise();
            let end = start.copied().unwrap_or(0) + is_timed as usize;
            busy.extend(on.into_iter().map(|w| (w, end)));
            depth = depth.max(end);
        }
        depth
    }

    /// How often each operation occurs, by name (`h`, `cx`, `measure`, …; see
    /// [`Gate::name`]). An `if` block counts as one `if_else`, without its body.
    pub fn count_ops(&self) -> BTreeMap<String, usize> {
        let mut counts = BTreeMap::new();
        for gate in &self.instructions {
            *counts.entry(gate.name()).or_insert(0) += 1;
        }
        counts
    }

    // --- Parameterized Circuits ---

    /// Return all unique unbound parameters in this circuit (depth-first order).
    pub fn parameters(&self) -> Vec<Parameter> {
        fn collect(instructions: &[Gate], out: &mut Vec<Parameter>) {
            for gate in instructions {
                if let Gate::If { then_branch, .. } = gate {
                    collect(then_branch, out);
                }
                for p in gate.angles().into_iter().flat_map(|e| e.parameters()) {
                    if !out.contains(p) {
                        out.push(p.clone());
                    }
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
        let bind = |g: &Gate| g.map(&|q| q, &|e| e.substitute(params));
        let instructions = self.instructions.iter().map(bind);
        Ok(QuantumCircuit {
            instructions: instructions.collect::<Result<_, _>>()?,
            ..self.clone()
        })
    }

    /// Check that the circuit is well formed:
    /// every qubit and bit index exists, no gate uses the same qubit twice, only unitary
    /// gates are controlled, every angle is finite and every noise probability is in
    /// `[0, 1]`.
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
                for angle in gate.angles() {
                    if let Ok(v) = angle.value()
                        && !v.is_finite()
                    {
                        return Err(RusqError::InvalidAngle(v));
                    }
                }
                match gate {
                    Gate::Controlled(..) if !gate.is_unitary() => {
                        return Err(RusqError::NotUnitary(gate.split_controls().1.name()));
                    }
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

    // --- Gates, inverse, depth ---

    const Q: fn(usize) -> VirtualQubit = VirtualQubit;

    #[test]
    fn test_controlled_uses_the_simplest_form() {
        let angle = || ParameterExpr::Literal(0.5);
        let c = |q: &[usize], g: Gate| Gate::controlled(q.iter().map(|q| Q(*q)).collect(), g);
        assert_eq!(c(&[], Gate::H(Q(0))), Gate::H(Q(0)));
        assert_eq!(c(&[1], Gate::Z(Q(0))), Gate::CZ(Q(1), Q(0)));
        assert_eq!(
            c(&[1], Gate::P(Q(0), angle())),
            Gate::CP(Q(1), Q(0), angle())
        );
        assert_eq!(c(&[2], c(&[1], Gate::X(Q(0)))), Gate::CCX(Q(2), Q(1), Q(0)));
        let three = c(&[3], Gate::CCX(Q(2), Q(1), Q(0)));
        assert_eq!(
            three,
            Gate::Controlled(vec![Q(3), Q(2), Q(1)], Box::new(Gate::X(Q(0))))
        );
        assert_eq!(three.name(), "cccx");
        assert_eq!(three.qubits(), [3, 2, 1, 0]);
        // A nested one, built by hand, means the same.
        let nested = Gate::Controlled(vec![Q(3)], Box::new(Gate::CCX(Q(2), Q(1), Q(0))));
        assert_eq!(nested.split_controls(), three.split_controls());
        assert_eq!(nested.inverse(), Some(three));
    }

    #[test]
    fn test_inverse_and_power() {
        let theta = Parameter::new("theta");
        let mut qc = small();
        qc.instructions.clear();
        qc.u(0, theta.clone(), 0.2, 0.3);
        qc.csx(0, 1);
        qc.rzz(0, 1, theta.clone() * 2.0);
        qc.barrier();
        let mut body = small();
        body.instructions.clear();
        body.s(0);
        body.h(1);
        qc.if_true(0, body);
        let undo = qc.inverse().unwrap();
        let names: Vec<String> = undo.instructions.iter().map(|g| g.name()).collect();
        assert_eq!(names, ["if_else", "barrier", "rzz", "csxdg", "u"]);
        assert_eq!(undo.instructions[4], {
            let (a, b) = (ParameterExpr::Literal(-0.3), ParameterExpr::Literal(-0.2));
            Gate::U(Q(0), -theta, a, b)
        });
        let Gate::If { then_branch, .. } = &undo.instructions[0] else {
            panic!("no if")
        };
        assert_eq!(then_branch, &[Gate::H(Q(1)), Gate::Sdg(Q(0))]);
        assert_eq!(undo.inverse().unwrap().instructions, qc.instructions);

        assert_eq!(qc.power(0).unwrap().instructions, []);
        assert_eq!(qc.power(3).unwrap().instructions.len(), 15);
        let back = qc.power(-2).unwrap().instructions;
        assert_eq!(
            back,
            [undo.instructions.clone(), undo.instructions].concat()
        );

        for add in [
            |c: &mut QuantumCircuit| c.measure(0, 0),
            |c: &mut QuantumCircuit| c.reset(0),
            |c: &mut QuantumCircuit| c.bit_flip(0, 0.1),
        ] {
            let mut qc = small();
            add(&mut qc);
            assert!(matches!(qc.inverse(), Err(RusqError::NotUnitary(_))));
            assert!(matches!(qc.power(-1), Err(RusqError::NotUnitary(_))));
        }
    }

    #[test]
    fn test_depth_and_count_ops() {
        let new = || {
            let mut qc = QuantumCircuit::new();
            qc.add_register("q", 3);
            qc.add_classical_register("c", 2);
            qc
        };
        let depth = |build: &dyn Fn(&mut QuantumCircuit)| {
            let mut qc = new();
            build(&mut qc);
            qc.depth()
        };
        assert_eq!(depth(&|_| {}), 0);
        assert_eq!(depth(&|c| (0..3).for_each(|q| c.h(q))), 1);
        assert_eq!(
            depth(&|c| [(0, 1), (1, 2)].iter().for_each(|p| c.cx(p.0, p.1))),
            2
        );
        // Gates wait at a barrier, which takes no time itself.
        assert_eq!(
            depth(&|c| {
                c.h(0);
                c.barrier();
                c.h(1);
            }),
            2
        );
        assert_eq!(
            depth(&|c| {
                c.h(0);
                c.barrier_qubits(vec![1, 2]);
                c.h(1);
            }),
            1
        );
        assert_eq!(
            depth(&|c| {
                c.h(0);
                c.barrier_qubits(vec![0, 2]);
                c.h(2);
            }),
            2
        );
        assert_eq!(
            depth(&|c| {
                c.h(0);
                c.bit_flip(0, 0.1);
                c.h(0);
            }),
            2
        );
        // Measurements and conditions wait for their bits.
        assert_eq!(
            depth(&|c| {
                c.measure(0, 0);
                c.measure(1, 0);
            }),
            2
        );
        assert_eq!(
            depth(&|c| {
                c.measure(0, 0);
                c.measure(1, 1);
            }),
            1
        );
        let mut body = new();
        body.h(1);
        body.x(1);
        assert_eq!(
            depth(&|c| {
                c.measure(0, 0);
                c.if_true(0, body.clone());
                c.h(1);
            }),
            3
        );
        assert_eq!(
            depth(&|c| {
                c.measure(0, 0);
                c.if_true(1, body.clone());
            }),
            1
        );

        let mut qc = new();
        qc.h(0);
        qc.h(1);
        qc.mcx(&[0, 1], 2);
        qc.cswap(0, 1, 2);
        qc.if_true(0, body);
        qc.measure_all();
        let ops = qc.count_ops();
        let ops: Vec<(&str, usize)> = ops.iter().map(|(k, v)| (k.as_str(), *v)).collect();
        assert_eq!(
            ops,
            [
                ("ccx", 1),
                ("cswap", 1),
                ("h", 2),
                ("if_else", 1),
                ("measure", 3)
            ]
        );
    }

    #[test]
    fn test_parameter_arithmetic() {
        let (a, b) = (Parameter::new("a"), Parameter::new("b"));
        let e = (a.clone() * 3.0 - b.clone()) / 2.0 + 0.5 - a.clone();
        assert_eq!(e.to_string(), "0.5*a + -0.5*b + 0.5");
        let mut qc = small();
        qc.instructions.clear();
        qc.rx(0, e.clone());
        let bound = qc.bind(&HashMap::from([("a", 4.0), ("b", 3.0)])).unwrap();
        assert_eq!(bound.instructions[0].angles()[0].to_f64(), 1.0);
        // What cancels is gone, and what is only a parameter again is one.
        assert_eq!(e.clone() - e, ParameterExpr::Literal(0.0));
        assert_eq!(a.clone() * 2.0 - a.clone(), ParameterExpr::Param(a.clone()));
        assert_eq!(-(-a.clone()), ParameterExpr::Param(a.clone()));
        assert_eq!(a.clone() * 0.0 + 1.5, ParameterExpr::Literal(1.5));
        assert!(matches!(
            (a + b).value(),
            Err(RusqError::UnboundParameter(_))
        ));
    }

    #[test]
    fn test_validate_checks_the_new_gates() {
        let rejects = |build: &dyn Fn(&mut QuantumCircuit)| {
            let mut qc = QuantumCircuit::new();
            qc.add_register("q", 3);
            qc.add_classical_register("c", 1);
            build(&mut qc);
            qc.validate().unwrap_err()
        };
        assert!(matches!(
            rejects(&|c| c.cswap(0, 1, 1)),
            RusqError::DuplicateQubit(_)
        ));
        assert!(matches!(
            rejects(&|c| c.mcx(&[0, 1, 2], 1)),
            RusqError::DuplicateQubit(_)
        ));
        assert!(matches!(
            rejects(&|c| c.crx(0, 3, 0.1)),
            RusqError::QubitOutOfBounds(3, 3)
        ));
        assert!(matches!(
            rejects(&|c| c.u(0, 0.1, f64::NAN, 0.2)),
            RusqError::InvalidAngle(_)
        ));
        assert!(matches!(
            rejects(&|c| c.crz(0, 1, f64::INFINITY)),
            RusqError::InvalidAngle(_)
        ));
        let measure = || Gate::Measure(Q(1), VirtualBit(0));
        assert!(matches!(
            rejects(&|c| c.controlled(&[0], measure())),
            RusqError::NotUnitary(_)
        ));
        assert!(matches!(
            rejects(&|c| c.controlled(&[0], Gate::Reset(Q(1)))),
            RusqError::NotUnitary(_)
        ));
    }
}

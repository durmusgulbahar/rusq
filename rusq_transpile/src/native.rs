//! Translation into the gates of a device: RZ, SX, X and one two-qubit gate.
//!
//! Global phases are dropped, as nothing can measure them. Parameters stay symbolic.

use crate::blocks::Blocks;
use crate::device::move_to_best_qubits;
use crate::{Device, OptimizationPass, Routed, SabreRouter, TranspilerPass};
use num_complex::Complex64;
use rayon::prelude::*;
use rusq_core::{Gate, IntoParamExpr, Matrix, ParameterExpr, QuantumCircuit, RusqError};
use rusq_core::{Unitary, VirtualQubit};
use std::collections::{BTreeMap, HashMap};
use std::convert::Infallible;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI, TAU};

/// Angles closer than this are the same.
pub(crate) const EPSILON: f64 = 1e-12;

/// Angles between two qubits smaller than this are not worth a two-qubit gate on a device.
const NEGLIGIBLE: f64 = 1e-6;

/// How many of the best routes are compared by their errors.
const ROUTES: usize = 5;

/// The two-qubit gate of a device.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TwoQubitGate {
    /// IBM's Heron and Nighthawk processors.
    Cz,
    Cx,
}

/// Translates every unitary gate into RZ, SX, X and the two-qubit gate of the device.
///
/// Gates that follow each other on one qubit become one: at most three RZ and two SX.
/// Measurements, resets, barriers and `if` blocks stay (with translated bodies); so does
/// noise. Gates do not have to act on connected qubits yet, see [`for_device`].
pub struct NativeGates {
    pub two_qubit: TwoQubitGate,
}

impl TranspilerPass for NativeGates {
    fn name(&self) -> &str {
        "NativeGates"
    }

    fn run(&self, circuit: QuantumCircuit) -> Result<QuantumCircuit, RusqError> {
        circuit.validate()?;
        Ok(translate(circuit, self.two_qubit, 10.0 * EPSILON))
    }
}

/// The circuit as a device can run it: only its gates, two-qubit gates only on connected
/// qubits.
///
/// Without a `layout`, [`SabreRouter`] chooses where the qubits start, and if the error rates
/// of the device are known, the circuit goes to the qubits where it most likely succeeds. A
/// `layout` names the qubit of the device for each qubit of the circuit. The result says where
/// the qubits start, and where they are at the end. Measurements write into the same classical
/// bits as before.
///
/// Interactions of two qubits by less than a millionth of a radian are left out: that
/// changes the fidelity by 1e-12, while a CX on today's devices has an error of about 1e-3.
/// ([`NativeGates`] alone leaves out nothing.)
///
/// ```
/// use rusq_core::QuantumCircuit;
/// use rusq_transpile::{CouplingMap, Device, TwoQubitGate, for_device};
///
/// let mut qc = QuantumCircuit::new();
/// qc.add_register("q", 3);
/// qc.h(0);
/// qc.cx(0, 2);
/// qc.cx(2, 1);
/// qc.measure_all();
/// // On a line, qubit 2 has to be between the others.
/// let device = Device::new(CouplingMap::linear(3), TwoQubitGate::Cz);
/// let native = for_device(&qc, &device, None).unwrap();
/// assert_eq!(native.initial_layout[2], 1);
/// assert_eq!(native.circuit.count_ops()["cz"], 2);
/// ```
pub fn for_device(
    circuit: &QuantumCircuit,
    device: &Device,
    layout: Option<&[usize]>,
) -> Result<Routed, RusqError> {
    circuit.validate()?;
    let (circuit, names) = without_swaps(circuit);
    // First to have only gates on one or two qubits, which can be routed; then for the
    // swaps of the router.
    let circuit = translate(OptimizationPass.run(circuit)?, device.two_qubit, NEGLIGIBLE);
    let connections = device.working_connections();
    let mut router = SabreRouter::new(connections.clone());
    router.layout = layout.map(<[usize]>::to_vec);
    let mut routed = match &device.errors {
        None => shorten(router.route(&circuit)?, device.two_qubit)?,
        Some(errors) => {
            let routes = router.routes(&circuit, ROUTES)?;
            let finished: Result<Vec<(f64, Routed)>, RusqError> = routes
                .into_par_iter()
                .map(|routed| {
                    let mut routed = shorten(routed, device.two_qubit)?;
                    let loss = match layout {
                        Some(_) => errors.loss_of(&routed.circuit),
                        None => move_to_best_qubits(&mut routed, errors, &connections),
                    };
                    Ok((loss, routed))
                })
                .collect();
            let best = finished?.into_iter().min_by(|a, b| a.0.total_cmp(&b.0));
            best.expect("there is at least one trial").1
        }
    };
    routed.final_layout = names.iter().map(|&q| routed.final_layout[q]).collect();
    Ok(routed)
}

/// Into the gates of the device, again and again: two-qubit gates that cancel leave gates
/// that can be merged, and so on.
fn shorten(mut routed: Routed, to: TwoQubitGate) -> Result<Routed, RusqError> {
    routed.circuit = translate(routed.circuit, to, NEGLIGIBLE);
    loop {
        let before = routed.circuit.instructions.len();
        routed.circuit = translate(OptimizationPass.run(routed.circuit)?, to, NEGLIGIBLE);
        if routed.circuit.instructions.len() >= before {
            return Ok(routed);
        }
    }
}

/// Instead of a SWAP, the gates after it act on the other qubit. Also returns which qubit
/// each one is at the end.
fn without_swaps(circuit: &QuantumCircuit) -> (QuantumCircuit, Vec<usize>) {
    let mut names: Vec<usize> = (0..circuit.num_qubits).collect();
    let mut out = circuit.clone();
    out.instructions.clear();
    for gate in &circuit.instructions {
        match gate {
            Gate::SWAP(a, b) => names.swap(a.0, b.0),
            gate => out.instructions.push(on_qubits(gate, &names)),
        }
    }
    (out, names)
}

/// The gate on the qubits with these numbers.
pub(crate) fn on_qubits(gate: &Gate, numbers: &[usize]) -> Gate {
    let same = |e: &ParameterExpr| Ok::<_, Infallible>(e.clone());
    let Ok(gate) = gate.map(&|q| VirtualQubit(numbers[q.0]), &same);
    gate
}

/// `tolerance` is for the angles between two qubits, see [`Blocks`].
fn translate(mut circuit: QuantumCircuit, to: TwoQubitGate, tolerance: f64) -> QuantumCircuit {
    let gates = &circuit.instructions;
    circuit.instructions = translate_gates(gates, circuit.num_qubits, to, tolerance);
    circuit
}

fn translate_gates(
    gates: &[Gate],
    num_qubits: usize,
    two_qubit: TwoQubitGate,
    tolerance: f64,
) -> Vec<Gate> {
    let mut writer = Writer {
        two_qubit,
        out: Vec::new(),
        waiting: BTreeMap::new(),
        last_rz: HashMap::new(),
    };
    let mut blocks = Blocks::new(num_qubits, tolerance);
    for gate in gates {
        match gate {
            Gate::If {
                condition,
                then_branch,
            } => {
                blocks.close_all(&mut |g| writer.unitary(g));
                writer.other(Gate::If {
                    condition: *condition,
                    then_branch: translate_gates(then_branch, num_qubits, two_qubit, tolerance),
                });
            }
            unitary if unitary.is_unitary() => {
                let on = unitary.qubits();
                let idle = (0..num_qubits).filter(|q| !on.contains(q));
                let idle: Vec<VirtualQubit> = idle.take(on.len()).map(VirtualQubit).collect();
                let mut simple = Vec::new();
                expand(unitary, &idle, &mut simple);
                for g in simple {
                    blocks.add(g, &mut |g| writer.unitary(g));
                }
            }
            other => {
                match &other.qubits()[..] {
                    [] => blocks.close_all(&mut |g| writer.unitary(g)),
                    on => blocks.close(on, &mut |g| writer.unitary(g)),
                }
                writer.other(other.clone());
            }
        }
    }
    blocks.close_all(&mut |g| writer.unitary(g));
    writer.finish()
}

// ------------------------------------------------- into gates on one qubit, CX and CZ

fn literal(x: f64) -> ParameterExpr {
    ParameterExpr::Literal(x)
}

fn is_zero(e: &ParameterExpr) -> bool {
    *e == literal(0.0)
}

/// Appends the gate as CX, CZ and gates on one qubit. `idle` qubits, in any state, help
/// with many controls and are as before at the end.
fn expand(gate: &Gate, idle: &[VirtualQubit], out: &mut Vec<Gate>) {
    let (controls, base) = gate.split_controls();
    let controlled = |g: Gate| Gate::controlled(controls.clone(), g);
    match base {
        Gate::SWAP(a, b) => {
            out.push(Gate::CX(b, a));
            mcx(&[controls, vec![a]].concat(), b, idle, out);
            out.push(Gate::CX(b, a));
        }
        Gate::RZZ(a, b, angle) => {
            out.push(Gate::CX(a, b));
            expand(&controlled(Gate::RZ(b, angle)), idle, out);
            out.push(Gate::CX(a, b));
        }
        Gate::RXX(a, b, angle) => {
            out.extend([Gate::H(a), Gate::H(b)]);
            expand(&controlled(Gate::RZZ(a, b, angle)), idle, out);
            out.extend([Gate::H(a), Gate::H(b)]);
        }
        Gate::RYY(a, b, angle) => {
            out.extend([a, b].map(|q| Gate::RX(q, literal(FRAC_PI_2))));
            expand(&controlled(Gate::RZZ(a, b, angle)), idle, out);
            out.extend([a, b].map(|q| Gate::RX(q, literal(-FRAC_PI_2))));
        }
        Gate::ECR(a, b) => {
            for g in [Gate::S(a), Gate::SX(b), Gate::CX(a, b), Gate::X(a)] {
                expand(&controlled(g), idle, out);
            }
            phase(&controls, literal(-FRAC_PI_4), idle, out);
        }
        one if controls.is_empty() => out.push(one),
        Gate::X(t) => mcx(&controls, t, idle, out),
        Gate::Y(t) => {
            out.push(Gate::Sdg(t));
            mcx(&controls, t, idle, out);
            out.push(Gate::S(t));
        }
        Gate::Z(t) if controls.len() == 1 => out.push(Gate::CZ(controls[0], t)),
        Gate::Z(t) => {
            out.push(Gate::H(t));
            mcx(&controls, t, idle, out);
            out.push(Gate::H(t));
        }
        Gate::H(t) => {
            out.push(Gate::RY(t, literal(-FRAC_PI_4)));
            expand(&controlled(Gate::Z(t)), idle, out);
            out.push(Gate::RY(t, literal(FRAC_PI_4)));
        }
        one => {
            let t = VirtualQubit(one.qubits()[0]);
            let [theta, phi, lambda, global] = angles(&one);
            // U(θ, φ, λ) = e^{i(φ+λ)/2} RZ(φ) RY(θ) RZ(λ)
            let half_sum = (phi.clone() + lambda.clone()) / 2.0;
            let on_controls = global.clone() + half_sum.clone();
            if is_zero(&theta) && !is_zero(&on_controls) {
                mcp(&controls, t, phi + lambda, idle, out);
                phase(&controls, global, idle, out);
                return;
            }
            // Between two X, RZ and RY turn the other way: with the controls the angles
            // add up, without them they cancel.
            out.push(Gate::RZ(t, (lambda - phi.clone()) / 2.0));
            mcx(&controls, t, idle, out);
            out.push(Gate::RZ(t, -half_sum));
            out.push(Gate::RY(t, theta.clone() / -2.0));
            mcx(&controls, t, idle, out);
            out.push(Gate::RY(t, theta / 2.0));
            out.push(Gate::RZ(t, phi));
            phase(&controls, on_controls, idle, out);
        }
    }
}

/// θ, φ, λ and γ with e^{iγ} U(θ, φ, λ) = the gate, which acts on one qubit.
fn angles(gate: &Gate) -> [ParameterExpr; 4] {
    let of = |values: [f64; 4]| values.map(literal);
    let phase = |e: ParameterExpr| [literal(0.0), literal(0.0), e, literal(0.0)];
    match gate.clone() {
        Gate::I(_) => phase(literal(0.0)),
        Gate::H(_) => of([FRAC_PI_2, 0.0, PI, 0.0]),
        Gate::X(_) => of([PI, 0.0, PI, 0.0]),
        Gate::Y(_) => of([PI, FRAC_PI_2, FRAC_PI_2, 0.0]),
        Gate::Z(_) => phase(literal(PI)),
        Gate::S(_) => phase(literal(FRAC_PI_2)),
        Gate::Sdg(_) => phase(literal(-FRAC_PI_2)),
        Gate::T(_) => phase(literal(FRAC_PI_4)),
        Gate::Tdg(_) => phase(literal(-FRAC_PI_4)),
        Gate::P(_, e) => phase(e),
        Gate::SX(_) => of([FRAC_PI_2, -FRAC_PI_2, FRAC_PI_2, FRAC_PI_4]),
        Gate::SXdg(_) => of([FRAC_PI_2, FRAC_PI_2, -FRAC_PI_2, -FRAC_PI_4]),
        Gate::RX(_, e) => [e, literal(-FRAC_PI_2), literal(FRAC_PI_2), literal(0.0)],
        Gate::RY(_, e) => [e, literal(0.0), literal(0.0), literal(0.0)],
        Gate::RZ(_, e) => [literal(0.0), literal(0.0), e.clone(), e / -2.0],
        Gate::U(_, theta, phi, lambda) => [theta, phi, lambda, literal(0.0)],
        other => unreachable!("{} is not a gate on one qubit", other.name()),
    }
}

/// e^{i angle} where all these qubits are 1.
fn phase(
    qubits: &[VirtualQubit],
    angle: ParameterExpr,
    idle: &[VirtualQubit],
    out: &mut Vec<Gate>,
) {
    if let Some((last, others)) = qubits.split_last()
        && !is_zero(&angle)
    {
        mcp(others, *last, angle, idle, out);
    }
}

/// A phase gate with any number of controls (Barenco et al. 1995, lemma 7.5).
fn mcp(
    controls: &[VirtualQubit],
    t: VirtualQubit,
    mut angle: ParameterExpr,
    idle: &[VirtualQubit],
    out: &mut Vec<Gate>,
) {
    let mut controls = controls.to_vec();
    let mut idle = [idle, &[t]].concat();
    while let Some(last) = controls.pop() {
        let half = angle.clone() / 2.0;
        if controls.is_empty() {
            out.extend([Gate::P(last, half.clone()), Gate::P(t, half.clone())]);
            out.extend([Gate::CX(last, t), Gate::P(t, -half), Gate::CX(last, t)]);
            return;
        }
        mcp(&[last], t, half.clone(), &[], out);
        mcx(&controls, last, &idle, out);
        mcp(&[last], t, -half.clone(), &[], out);
        mcx(&controls, last, &idle, out);
        idle.push(last);
        angle = half;
    }
    out.push(Gate::P(t, angle));
}

/// An X with any number of controls (Barenco et al. 1995, lemmas 7.2 to 7.5): the number
/// of gates grows linearly with the controls if a qubit is idle, else quadratically.
fn mcx(controls: &[VirtualQubit], t: VirtualQubit, idle: &[VirtualQubit], out: &mut Vec<Gate>) {
    let n = controls.len();
    match controls {
        [] => out.push(Gate::X(t)),
        [c] => out.push(Gate::CX(*c, t)),
        [a, b] => ccx(*a, *b, t, out),
        _ if idle.len() >= n - 2 => {
            // Each step adds a control: idle[k] flips if controls 0 to k+1 are 1. Done
            // twice, so that what was in the idle qubits cancels, and so do the signs of
            // the cheaper gates.
            let mut steps = vec![(controls[0], controls[1], idle[0])];
            for k in 2..n {
                let target = if k == n - 1 { t } else { idle[k - 1] };
                steps.push((controls[k], idle[k - 2], target));
            }
            for steps in [&steps[..], &steps[..n - 2]] {
                let down = steps.iter().rev();
                for &(a, b, target) in down.chain(&steps[1..]) {
                    match target == t {
                        true => ccx(a, b, t, out),
                        false => margolus(a, b, target, out),
                    }
                }
            }
        }
        _ if !idle.is_empty() => {
            let (first, second) = controls.split_at(n.div_ceil(2));
            let with_idle = [second, &idle[..1]].concat();
            for _ in 0..2 {
                mcx(first, idle[0], &[second, &[t]].concat(), out);
                mcx(&with_idle, t, first, out);
            }
        }
        _ => {
            out.push(Gate::H(t));
            mcp(controls, t, literal(PI), &[], out);
            out.push(Gate::H(t));
        }
    }
}

fn ccx(a: VirtualQubit, b: VirtualQubit, t: VirtualQubit, out: &mut Vec<Gate>) {
    use Gate::*;
    out.extend([H(t), CX(b, t), Tdg(t), CX(a, t), T(t), CX(b, t), Tdg(t)]);
    out.extend([CX(a, t), T(b), T(t), H(t), CX(a, b), T(a), Tdg(b), CX(a, b)]);
}

/// A CCX, but with the sign -1 if a = 1, b = 0 and t = 1: three CX instead of six. It is its
/// own inverse.
fn margolus(a: VirtualQubit, b: VirtualQubit, t: VirtualQubit, out: &mut Vec<Gate>) {
    let turn = |angle| Gate::RY(t, literal(angle));
    out.extend([
        turn(FRAC_PI_4),
        Gate::CX(b, t),
        turn(FRAC_PI_4),
        Gate::CX(a, t),
    ]);
    out.extend([turn(-FRAC_PI_4), Gate::CX(b, t), turn(-FRAC_PI_4)]);
}

// ------------------------------------------------- into the gates of the device

pub(crate) type Matrix2 = [[Complex64; 2]; 2];

struct Writer {
    two_qubit: TwoQubitGate,
    out: Vec<Gate>,
    /// The product of the gates on a qubit that are not written yet.
    waiting: BTreeMap<usize, Matrix2>,
    /// Where in `out` the RZ is that was the last operation on a qubit.
    last_rz: HashMap<usize, usize>,
}

impl Writer {
    /// Writes a CX, a CZ or a gate on one qubit.
    fn unitary(&mut self, gate: Gate) {
        use TwoQubitGate::{Cx, Cz};
        match (&gate, self.two_qubit) {
            (&Gate::CX(c, t), Cz) => self.between_h(Gate::CZ(c, t), t),
            (&Gate::CZ(c, t), Cx) => self.between_h(Gate::CX(c, t), t),
            (Gate::CX(..) | Gate::CZ(..), _) => self.other(gate),
            _ => {
                let q = gate.qubits()[0];
                if let Ok(Unitary {
                    matrix: Matrix::One(m),
                    ..
                }) = gate.unitary()
                {
                    let product = match self.waiting.get(&q) {
                        Some(before) => multiply(&m, before),
                        None => m,
                    };
                    self.waiting.insert(q, product);
                } else {
                    self.write_waiting(q);
                    let [theta, phi, lambda, _] = angles(&gate);
                    self.rotations(q, theta, phi, lambda);
                }
            }
        }
    }

    fn between_h(&mut self, gate: Gate, target: VirtualQubit) {
        self.unitary(Gate::H(target));
        self.other(gate);
        self.unitary(Gate::H(target));
    }

    /// Writes an operation as it is, after all that waits on its qubits.
    fn other(&mut self, gate: Gate) {
        let on = gate.qubits();
        if on.is_empty() {
            // An `if`, or a barrier on all qubits.
            self.write_all();
            self.last_rz.clear();
        }
        for q in on {
            self.write_waiting(q);
            self.last_rz.remove(&q);
        }
        self.out.push(gate);
    }

    fn write_all(&mut self) {
        let qubits: Vec<usize> = self.waiting.keys().copied().collect();
        qubits.into_iter().for_each(|q| self.write_waiting(q));
    }

    fn write_waiting(&mut self, q: usize) {
        if let Some(matrix) = self.waiting.remove(&q) {
            let [theta, phi, lambda] = angles_of(&matrix);
            self.rotations(q, literal(theta), literal(phi), literal(lambda));
        }
    }

    /// U(θ, φ, λ) up to a phase, with as few SX and X as possible.
    fn rotations(
        &mut self,
        q: usize,
        theta: ParameterExpr,
        phi: ParameterExpr,
        lambda: ParameterExpr,
    ) {
        let is =
            |angle: f64| matches!(theta, ParameterExpr::Literal(v) if (v - angle).abs() < EPSILON);
        if is(0.0) {
            self.rz(q, phi + lambda);
        } else if is(PI) {
            self.rz(q, lambda - phi + PI);
            self.pulse(Gate::X(VirtualQubit(q)));
        } else if is(FRAC_PI_2) {
            self.rz(q, lambda - FRAC_PI_2);
            self.pulse(Gate::SX(VirtualQubit(q)));
            self.rz(q, phi + FRAC_PI_2);
        } else {
            self.rz(q, lambda);
            self.pulse(Gate::SX(VirtualQubit(q)));
            self.rz(q, theta + PI);
            self.pulse(Gate::SX(VirtualQubit(q)));
            self.rz(q, phi + PI);
        }
    }

    fn pulse(&mut self, gate: Gate) {
        self.last_rz.remove(&gate.qubits()[0]);
        self.out.push(gate);
    }

    fn rz(&mut self, q: usize, angle: ParameterExpr) {
        match self.last_rz.get(&q) {
            Some(&k) => {
                let before = self.out[k].angles()[0].clone();
                self.out[k] = Gate::RZ(VirtualQubit(q), in_one_turn(before + angle));
            }
            None => {
                self.last_rz.insert(q, self.out.len());
                self.out.push(Gate::RZ(VirtualQubit(q), in_one_turn(angle)));
            }
        }
    }

    fn finish(mut self) -> Vec<Gate> {
        self.write_all();
        self.out
            .retain(|g| !matches!(g, Gate::RZ(_, ParameterExpr::Literal(v)) if v.abs() < EPSILON));
        self.out
    }
}

/// The same angle between -π and π, if it is a number. (RZ has another sign after a full
/// turn, which is a global phase.)
fn in_one_turn(angle: ParameterExpr) -> ParameterExpr {
    match angle {
        ParameterExpr::Literal(v) => (v - TAU * (v / TAU).round()).into_param_expr(),
        symbolic => symbolic,
    }
}

/// θ, φ, λ with U(θ, φ, λ) = the matrix, up to a phase.
fn angles_of(&[[a, b], [c, d]]: &Matrix2) -> [f64; 3] {
    // An entry near 0 has no exact phase, so the phases of the two large entries must not
    // depend on it.
    let theta = 2.0 * c.norm().atan2(a.norm());
    match theta < FRAC_PI_2 {
        true => [theta, c.arg() - a.arg(), d.arg() - c.arg()],
        false => [theta, c.arg() - a.arg(), (-b).arg() - a.arg()],
    }
}

/// The gate with this matrix, up to a phase.
pub(crate) fn gate_of(q: VirtualQubit, matrix: &Matrix2) -> Gate {
    let [theta, phi, lambda] = angles_of(matrix).map(literal);
    Gate::U(q, theta, phi, lambda)
}

pub(crate) fn multiply(a: &Matrix2, b: &Matrix2) -> Matrix2 {
    let entry = |i: usize, j: usize| a[i][0] * b[0][j] + a[i][1] * b[1][j];
    [[entry(0, 0), entry(0, 1)], [entry(1, 0), entry(1, 1)]]
}

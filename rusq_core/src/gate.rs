//! The operations of a circuit, and what the other crates need to know about each: its
//! name, qubits, angles, inverse and matrix.

use crate::{ParameterExpr, RusqError, VirtualBit, VirtualQubit};
use num_complex::Complex64;

/// All quantum and classical operations representable in Rusq IR.
///
/// The matrices are Qiskit's, including the global phase (it matters once a gate is
/// controlled).
#[derive(Debug, Clone, PartialEq)]
pub enum Gate {
    // --- Single-Qubit Gates ---
    /// Does nothing (an idle qubit).
    I(VirtualQubit),
    H(VirtualQubit),
    X(VirtualQubit),
    Y(VirtualQubit),
    Z(VirtualQubit),

    // --- Phase Gates ---
    S(VirtualQubit),   // Phase π/2
    Sdg(VirtualQubit), // Phase −π/2 (inverse S)
    T(VirtualQubit),   // Phase π/4
    Tdg(VirtualQubit), // Phase −π/4 (inverse T)
    /// Phase e^{iλ} on |1⟩.
    P(VirtualQubit, ParameterExpr),

    /// √X
    SX(VirtualQubit),
    SXdg(VirtualQubit),

    // --- Rotation Gates (angles may be symbolic) ---
    RX(VirtualQubit, ParameterExpr),
    RY(VirtualQubit, ParameterExpr),
    RZ(VirtualQubit, ParameterExpr),
    /// Any single-qubit gate, up to a global phase: angles θ, φ, λ.
    /// `[[cos θ/2, -e^{iλ} sin θ/2], [e^{iφ} sin θ/2, e^{i(φ+λ)} cos θ/2]]`
    U(VirtualQubit, ParameterExpr, ParameterExpr, ParameterExpr),

    // --- Two-Qubit Gates ---
    CX(VirtualQubit, VirtualQubit), // CNOT: (control, target)
    CZ(VirtualQubit, VirtualQubit),
    SWAP(VirtualQubit, VirtualQubit),
    /// Controlled-phase gate: applies e^{iθ} to |11⟩. (control, target, angle)
    CP(VirtualQubit, VirtualQubit, ParameterExpr),
    /// exp(-iθ/2 X⊗X)
    RXX(VirtualQubit, VirtualQubit, ParameterExpr),
    /// exp(-iθ/2 Y⊗Y)
    RYY(VirtualQubit, VirtualQubit, ParameterExpr),
    /// exp(-iθ/2 Z⊗Z)
    RZZ(VirtualQubit, VirtualQubit, ParameterExpr),
    /// Echoed cross-resonance, the two-qubit gate of IBM's Eagle devices.
    ECR(VirtualQubit, VirtualQubit),

    // --- Three-Qubit Gates ---
    CCX(VirtualQubit, VirtualQubit, VirtualQubit), // Toffoli

    /// A gate that acts where all controls are |1⟩. Make it with [`Gate::controlled`],
    /// which gives `CX`, `CZ`, `CP` and `CCX` where they apply.
    Controlled(Vec<VirtualQubit>, Box<Gate>),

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

/// What a unitary gate does: `matrix` on `targets`, where all `controls` are 1.
#[derive(Debug, Clone, PartialEq)]
pub struct Unitary {
    pub controls: Vec<usize>,
    pub targets: Vec<usize>,
    pub matrix: Matrix,
}

/// The matrix of a gate on one or two qubits. The first target is the lowest bit of the
/// index.
#[derive(Debug, Clone, PartialEq)]
pub enum Matrix {
    One([[Complex64; 2]; 2]),
    Two([[Complex64; 4]; 4]),
    Swap,
}

impl Gate {
    /// `gate` with more controls.
    ///
    /// ```
    /// use rusq_core::{Gate, VirtualQubit as Q};
    ///
    /// let cx = Gate::controlled(vec![Q(0)], Gate::X(Q(1)));
    /// assert_eq!(cx, Gate::CX(Q(0), Q(1)));
    /// assert_eq!(Gate::controlled(vec![Q(2)], cx), Gate::CCX(Q(2), Q(0), Q(1)));
    /// ```
    pub fn controlled(mut controls: Vec<VirtualQubit>, gate: Gate) -> Gate {
        let (more, base) = gate.split_controls();
        controls.extend(more);
        match (controls.as_slice(), base) {
            ([], base) => base,
            (&[c], Gate::X(t)) => Gate::CX(c, t),
            (&[c], Gate::Z(t)) => Gate::CZ(c, t),
            (&[c], Gate::P(t, e)) => Gate::CP(c, t, e),
            (&[a, b], Gate::X(t)) => Gate::CCX(a, b, t),
            (_, base) => Gate::Controlled(controls, Box::new(base)),
        }
    }

    /// The controls, and the gate that they control.
    pub fn split_controls(&self) -> (Vec<VirtualQubit>, Gate) {
        match self {
            Gate::CX(c, t) => (vec![*c], Gate::X(*t)),
            Gate::CZ(c, t) => (vec![*c], Gate::Z(*t)),
            Gate::CP(c, t, e) => (vec![*c], Gate::P(*t, e.clone())),
            Gate::CCX(a, b, t) => (vec![*a, *b], Gate::X(*t)),
            Gate::Controlled(controls, gate) => {
                let (more, base) = gate.split_controls();
                ([controls.as_slice(), &more].concat(), base)
            }
            other => (vec![], other.clone()),
        }
    }

    /// The name in OpenQASM and Qiskit, with a `c` for each control: `h`, `cx`, `cswap`.
    pub fn name(&self) -> String {
        let (controls, base) = self.split_controls();
        let base = match base {
            Gate::I(_) => "id",
            Gate::H(_) => "h",
            Gate::X(_) => "x",
            Gate::Y(_) => "y",
            Gate::Z(_) => "z",
            Gate::S(_) => "s",
            Gate::Sdg(_) => "sdg",
            Gate::T(_) => "t",
            Gate::Tdg(_) => "tdg",
            Gate::P(..) => "p",
            Gate::SX(_) => "sx",
            Gate::SXdg(_) => "sxdg",
            Gate::RX(..) => "rx",
            Gate::RY(..) => "ry",
            Gate::RZ(..) => "rz",
            Gate::U(..) => "u",
            Gate::SWAP(..) => "swap",
            Gate::RXX(..) => "rxx",
            Gate::RYY(..) => "ryy",
            Gate::RZZ(..) => "rzz",
            Gate::ECR(..) => "ecr",
            Gate::Measure(..) => "measure",
            Gate::Reset(_) => "reset",
            Gate::Barrier(_) => "barrier",
            Gate::DepolarizingNoise(..) => "depolarizing",
            Gate::AmplitudeDamping(..) => "amplitude_damping",
            Gate::PhaseDamping(..) => "phase_damping",
            Gate::BitFlip(..) => "bit_flip",
            Gate::PhaseFlip(..) => "phase_flip",
            Gate::If { .. } => "if_else",
            Gate::CX(..) | Gate::CZ(..) | Gate::CP(..) | Gate::CCX(..) | Gate::Controlled(..) => {
                unreachable!("split above")
            }
        };
        "c".repeat(controls.len()) + base
    }

    /// Qubits this gate acts on directly (an `If` returns none; see its body).
    pub fn qubits(&self) -> Vec<usize> {
        match self {
            Gate::I(q)
            | Gate::H(q)
            | Gate::X(q)
            | Gate::Y(q)
            | Gate::Z(q)
            | Gate::S(q)
            | Gate::Sdg(q)
            | Gate::T(q)
            | Gate::Tdg(q)
            | Gate::P(q, _)
            | Gate::SX(q)
            | Gate::SXdg(q)
            | Gate::RX(q, _)
            | Gate::RY(q, _)
            | Gate::RZ(q, _)
            | Gate::U(q, ..)
            | Gate::Measure(q, _)
            | Gate::Reset(q)
            | Gate::DepolarizingNoise(q, _)
            | Gate::AmplitudeDamping(q, _)
            | Gate::PhaseDamping(q, _)
            | Gate::BitFlip(q, _)
            | Gate::PhaseFlip(q, _) => vec![q.0],
            Gate::CX(a, b)
            | Gate::CZ(a, b)
            | Gate::SWAP(a, b)
            | Gate::CP(a, b, _)
            | Gate::RXX(a, b, _)
            | Gate::RYY(a, b, _)
            | Gate::RZZ(a, b, _)
            | Gate::ECR(a, b) => vec![a.0, b.0],
            Gate::CCX(a, b, c) => vec![a.0, b.0, c.0],
            Gate::Controlled(controls, gate) => {
                let mut qubits: Vec<usize> = controls.iter().map(|q| q.0).collect();
                qubits.extend(gate.qubits());
                qubits
            }
            Gate::Barrier(qs) => qs.iter().map(|q| q.0).collect(),
            Gate::If { .. } => vec![],
        }
    }

    /// The angles (an `If` returns none; see its body).
    pub fn angles(&self) -> Vec<&ParameterExpr> {
        match self {
            Gate::P(_, e)
            | Gate::RX(_, e)
            | Gate::RY(_, e)
            | Gate::RZ(_, e)
            | Gate::CP(_, _, e)
            | Gate::RXX(_, _, e)
            | Gate::RYY(_, _, e)
            | Gate::RZZ(_, _, e) => vec![e],
            Gate::U(_, theta, phi, lambda) => vec![theta, phi, lambda],
            Gate::Controlled(_, gate) => gate.angles(),
            _ => vec![],
        }
    }

    /// The same gate on other qubits and with other angles, also inside of `if` blocks.
    pub fn map<E>(
        &self,
        qubit: &dyn Fn(VirtualQubit) -> VirtualQubit,
        angle: &dyn Fn(&ParameterExpr) -> Result<ParameterExpr, E>,
    ) -> Result<Gate, E> {
        let q = |x: &VirtualQubit| qubit(*x);
        Ok(match self {
            Gate::I(a) => Gate::I(q(a)),
            Gate::H(a) => Gate::H(q(a)),
            Gate::X(a) => Gate::X(q(a)),
            Gate::Y(a) => Gate::Y(q(a)),
            Gate::Z(a) => Gate::Z(q(a)),
            Gate::S(a) => Gate::S(q(a)),
            Gate::Sdg(a) => Gate::Sdg(q(a)),
            Gate::T(a) => Gate::T(q(a)),
            Gate::Tdg(a) => Gate::Tdg(q(a)),
            Gate::P(a, e) => Gate::P(q(a), angle(e)?),
            Gate::SX(a) => Gate::SX(q(a)),
            Gate::SXdg(a) => Gate::SXdg(q(a)),
            Gate::RX(a, e) => Gate::RX(q(a), angle(e)?),
            Gate::RY(a, e) => Gate::RY(q(a), angle(e)?),
            Gate::RZ(a, e) => Gate::RZ(q(a), angle(e)?),
            Gate::U(a, t, p, l) => Gate::U(q(a), angle(t)?, angle(p)?, angle(l)?),
            Gate::CX(a, b) => Gate::CX(q(a), q(b)),
            Gate::CZ(a, b) => Gate::CZ(q(a), q(b)),
            Gate::SWAP(a, b) => Gate::SWAP(q(a), q(b)),
            Gate::CP(a, b, e) => Gate::CP(q(a), q(b), angle(e)?),
            Gate::RXX(a, b, e) => Gate::RXX(q(a), q(b), angle(e)?),
            Gate::RYY(a, b, e) => Gate::RYY(q(a), q(b), angle(e)?),
            Gate::RZZ(a, b, e) => Gate::RZZ(q(a), q(b), angle(e)?),
            Gate::ECR(a, b) => Gate::ECR(q(a), q(b)),
            Gate::CCX(a, b, c) => Gate::CCX(q(a), q(b), q(c)),
            Gate::Controlled(controls, gate) => {
                let gate = gate.map(qubit, angle)?;
                Gate::Controlled(controls.iter().map(q).collect(), Box::new(gate))
            }
            Gate::Measure(a, bit) => Gate::Measure(q(a), *bit),
            Gate::Reset(a) => Gate::Reset(q(a)),
            Gate::Barrier(qs) => Gate::Barrier(qs.iter().map(q).collect()),
            Gate::DepolarizingNoise(a, p) => Gate::DepolarizingNoise(q(a), *p),
            Gate::AmplitudeDamping(a, p) => Gate::AmplitudeDamping(q(a), *p),
            Gate::PhaseDamping(a, p) => Gate::PhaseDamping(q(a), *p),
            Gate::BitFlip(a, p) => Gate::BitFlip(q(a), *p),
            Gate::PhaseFlip(a, p) => Gate::PhaseFlip(q(a), *p),
            Gate::If {
                condition,
                then_branch,
            } => Gate::If {
                condition: *condition,
                then_branch: then_branch
                    .iter()
                    .map(|g| g.map(qubit, angle))
                    .collect::<Result<_, E>>()?,
            },
        })
    }

    /// The gate that undoes this one, or `None` for measurements, resets and noise.
    pub fn inverse(&self) -> Option<Gate> {
        let (controls, base) = self.split_controls();
        let inverse = match base {
            Gate::S(q) => Gate::Sdg(q),
            Gate::Sdg(q) => Gate::S(q),
            Gate::T(q) => Gate::Tdg(q),
            Gate::Tdg(q) => Gate::T(q),
            Gate::SX(q) => Gate::SXdg(q),
            Gate::SXdg(q) => Gate::SX(q),
            Gate::P(q, e) => Gate::P(q, -e),
            Gate::RX(q, e) => Gate::RX(q, -e),
            Gate::RY(q, e) => Gate::RY(q, -e),
            Gate::RZ(q, e) => Gate::RZ(q, -e),
            Gate::U(q, theta, phi, lambda) => Gate::U(q, -theta, -lambda, -phi),
            Gate::RXX(a, b, e) => Gate::RXX(a, b, -e),
            Gate::RYY(a, b, e) => Gate::RYY(a, b, -e),
            Gate::RZZ(a, b, e) => Gate::RZZ(a, b, -e),
            Gate::If {
                condition,
                then_branch,
            } => Gate::If {
                condition,
                then_branch: inverse_of(&then_branch).ok()?,
            },
            Gate::I(_)
            | Gate::H(_)
            | Gate::X(_)
            | Gate::Y(_)
            | Gate::Z(_)
            | Gate::SWAP(..)
            | Gate::ECR(..)
            | Gate::Barrier(_) => base,
            _ => return None,
        };
        Some(Gate::controlled(controls, inverse))
    }

    /// The matrix, with controls apart. An error for operations that have none, and for
    /// parameters that are not bound.
    pub fn unitary(&self) -> Result<Unitary, RusqError> {
        let (controls, base) = self.split_controls();
        let c = Complex64::new;
        let (zero, one, i) = (c(0.0, 0.0), c(1.0, 0.0), c(0.0, 1.0));
        let turn = |angle: f64| Complex64::from_polar(1.0, angle);
        let diagonal = |a, b| Matrix::One([[a, zero], [zero, b]]);
        let half = |e: &ParameterExpr| e.value().map(|v| v / 2.0);
        // cos(θ/2) - i sin(θ/2) P, for a P with entries `p[k]` in row k, column `column(k)`
        let rotation = |e: &ParameterExpr, p: [f64; 4], column: fn(usize) -> usize| {
            half(e).map(|h| {
                let mut m = [[zero; 4]; 4];
                for k in 0..4 {
                    m[k][k] += h.cos();
                    m[k][column(k)] -= i * h.sin() * p[k];
                }
                Matrix::Two(m)
            })
        };
        let r = std::f64::consts::FRAC_1_SQRT_2;
        let matrix = match &base {
            Gate::I(_) => diagonal(one, one),
            Gate::H(_) => Matrix::One([[c(r, 0.0), c(r, 0.0)], [c(r, 0.0), c(-r, 0.0)]]),
            Gate::X(_) => Matrix::One([[zero, one], [one, zero]]),
            Gate::Y(_) => Matrix::One([[zero, -i], [i, zero]]),
            Gate::Z(_) => diagonal(one, -one),
            Gate::S(_) => diagonal(one, i),
            Gate::Sdg(_) => diagonal(one, -i),
            Gate::T(_) => diagonal(one, c(r, r)),
            Gate::Tdg(_) => diagonal(one, c(r, -r)),
            Gate::P(_, e) => diagonal(one, turn(e.value()?)),
            Gate::SX(_) => Matrix::One([[c(0.5, 0.5), c(0.5, -0.5)], [c(0.5, -0.5), c(0.5, 0.5)]]),
            Gate::SXdg(_) => {
                Matrix::One([[c(0.5, -0.5), c(0.5, 0.5)], [c(0.5, 0.5), c(0.5, -0.5)]])
            }
            Gate::RX(_, e) => {
                let (sin, cos) = half(e)?.sin_cos();
                Matrix::One([[c(cos, 0.0), c(0.0, -sin)], [c(0.0, -sin), c(cos, 0.0)]])
            }
            Gate::RY(_, e) => {
                let (sin, cos) = half(e)?.sin_cos();
                Matrix::One([[c(cos, 0.0), c(-sin, 0.0)], [c(sin, 0.0), c(cos, 0.0)]])
            }
            Gate::RZ(_, e) => diagonal(turn(-half(e)?), turn(half(e)?)),
            Gate::U(_, theta, phi, lambda) => {
                let (sin, cos) = half(theta)?.sin_cos();
                let (phi, lambda) = (phi.value()?, lambda.value()?);
                Matrix::One([
                    [c(cos, 0.0), -turn(lambda) * sin],
                    [turn(phi) * sin, turn(phi + lambda) * cos],
                ])
            }
            Gate::SWAP(..) => Matrix::Swap,
            Gate::RXX(_, _, e) => rotation(e, [1.0; 4], |k| 3 - k)?,
            Gate::RYY(_, _, e) => rotation(e, [-1.0, 1.0, 1.0, -1.0], |k| 3 - k)?,
            Gate::RZZ(_, _, e) => rotation(e, [1.0, -1.0, -1.0, 1.0], |k| k)?,
            Gate::ECR(..) => {
                let (r, j) = (c(r, 0.0), c(0.0, r));
                Matrix::Two([
                    [zero, r, zero, j],
                    [r, zero, -j, zero],
                    [zero, j, zero, r],
                    [-j, zero, r, zero],
                ])
            }
            _ => return Err(RusqError::NotUnitary(self.name())),
        };
        Ok(Unitary {
            controls: controls.iter().map(|q| q.0).collect(),
            targets: base.qubits(),
            matrix,
        })
    }

    /// Whether the operation is a noise channel.
    pub fn is_noise(&self) -> bool {
        matches!(
            self,
            Gate::DepolarizingNoise(..)
                | Gate::AmplitudeDamping(..)
                | Gate::PhaseDamping(..)
                | Gate::BitFlip(..)
                | Gate::PhaseFlip(..)
        )
    }

    /// Whether the operation is a unitary gate (with or without unbound parameters).
    pub fn is_unitary(&self) -> bool {
        !matches!(self.unitary(), Err(RusqError::NotUnitary(_)))
    }
}

/// The inverses in reverse order. An error if there is none.
pub(crate) fn inverse_of(gates: &[Gate]) -> Result<Vec<Gate>, RusqError> {
    let inverse = |g: &Gate| g.inverse().ok_or_else(|| RusqError::NotUnitary(g.name()));
    gates.iter().rev().map(inverse).collect()
}

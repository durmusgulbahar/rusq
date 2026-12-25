//! Gates that follow each other on the same two qubits, with as few CX as possible: at most
//! three (Vatan and Williams 2004, arXiv:quant-ph/0308006).

use crate::native::{Matrix2, gate_of, multiply};
use num_complex::Complex64;
use rusq_core::{Gate, Matrix, ParameterExpr, VirtualQubit};
use std::array::from_fn;
use std::f64::consts::{FRAC_1_SQRT_2, FRAC_PI_2, FRAC_PI_4};

/// Rows and columns are 2·(first qubit) + (second qubit).
type Matrix4 = [[Complex64; 4]; 4];

const ZERO: Complex64 = Complex64::ZERO;
const ONE: Complex64 = Complex64::ONE;
const I: Complex64 = Complex64::I;

/// Takes CX, CZ and gates on one qubit, and gives them back with fewer CX.
pub(crate) struct Blocks {
    /// For each qubit that is in a block, the first qubit of the block.
    of: Vec<Option<usize>>,
    /// Each block is at the number of its first qubit.
    blocks: Vec<Block>,
    /// Angles this close to 0 or π/4 count as that.
    tolerance: f64,
}

struct Block {
    qubits: [VirtualQubit; 2],
    gates: Vec<Gate>,
    num_cx: usize,
    product: Matrix4,
}

impl Blocks {
    pub fn new(num_qubits: usize, tolerance: f64) -> Self {
        Self {
            of: vec![None; num_qubits],
            blocks: (0..num_qubits).map(|q| Block::new(q, q)).collect(),
            tolerance,
        }
    }

    /// Adds a gate; what is ready goes to `out`.
    pub fn add(&mut self, gate: Gate, out: &mut dyn FnMut(Gate)) {
        let on = gate.qubits();
        let known = gate.unitary().ok();
        match (&on[..], known.map(|u| u.matrix)) {
            (&[q], Some(Matrix::One(m))) => match self.of[q] {
                Some(k) => {
                    let block = &mut self.blocks[k];
                    let m = match block.qubits[0].0 == q {
                        true => both(&m, &IDENTITY),
                        false => both(&IDENTITY, &m),
                    };
                    block.push(gate, &m);
                }
                None => out(gate),
            },
            (&[a, b], Some(_)) => {
                if self.of[a].is_none() || self.of[a] != self.of[b] {
                    self.close(&on, out);
                    self.of[a] = Some(a);
                    self.of[b] = Some(a);
                    self.blocks[a] = Block::new(a, b);
                }
                let block = &mut self.blocks[self.of[a].unwrap_or_default()];
                let m = match gate {
                    Gate::CX(control, _) => cx(control == block.qubits[0]),
                    _ => CZ,
                };
                block.num_cx += 1;
                block.push(gate, &m);
            }
            // Angles that are not known yet.
            _ => {
                self.close(&on, out);
                out(gate);
            }
        }
    }

    /// Ends the blocks on these qubits.
    pub fn close(&mut self, qubits: &[usize], out: &mut dyn FnMut(Gate)) {
        for &q in qubits {
            if let Some(k) = self.of[q] {
                let block = &mut self.blocks[k];
                block.qubits.iter().for_each(|q| self.of[q.0] = None);
                block.simplify(self.tolerance);
                std::mem::take(&mut block.gates)
                    .into_iter()
                    .for_each(&mut *out);
            }
        }
    }

    pub fn close_all(&mut self, out: &mut dyn FnMut(Gate)) {
        let all: Vec<usize> = (0..self.of.len()).collect();
        self.close(&all, out);
    }
}

impl Block {
    fn new(a: usize, b: usize) -> Self {
        Self {
            qubits: [a, b].map(VirtualQubit),
            gates: Vec::new(),
            num_cx: 0,
            product: both(&IDENTITY, &IDENTITY),
        }
    }

    fn push(&mut self, gate: Gate, matrix: &Matrix4) {
        self.product = times(matrix, &self.product);
        self.gates.push(gate);
    }

    /// Replaces the gates if fewer CX are enough.
    fn simplify(&mut self, tolerance: f64) {
        if self.num_cx < 2 {
            return;
        }
        let parts = Parts::of(&self.product, tolerance);
        if parts.num_cx() < self.num_cx {
            self.gates = parts.gates(self.qubits);
        }
    }
}

/// after · e^{i(x·XX + y·YY + z·ZZ)} · before, up to a phase. (Every gate on two qubits is
/// like that.) The angles are between -π/4 and π/4, and exactly 0 or ±π/4 if
/// they are close to it.
struct Parts {
    after: [Matrix2; 2],
    angles: [f64; 3],
    before: [Matrix2; 2],
}

impl Parts {
    fn of(u: &Matrix4, tolerance: f64) -> Self {
        // In this basis gates on one qubit are real, and XX, YY and ZZ are diagonal. So the
        // matrix is real · diagonal · real, and its transpose times itself has the second
        // real matrix as eigenvectors.
        let u = times(&adjoint(&MAGIC), &times(u, &MAGIC));
        let vectors = common_eigenvectors(&times(&transpose(&u), &u));
        let vectors = vectors.map(|row| row.map(Complex64::from));
        let half = times(&u, &vectors);
        let square = times(&transpose(&half), &half);
        let mut phases: [f64; 4] = from_fn(|k| square[k][k].arg() / 2.0);
        let left = |phases: &[f64; 4]| -> Matrix4 {
            from_fn(|i| from_fn(|k| half[i][k] * Complex64::cis(-phases[k])))
        };
        if determinant(&left(&phases).map(|row| row.map(|x| x.re))) < 0.0 {
            phases[0] += std::f64::consts::PI;
        }
        let standard = |m: &Matrix4| times(&MAGIC, &times(m, &adjoint(&MAGIC)));
        let mut after = split(&standard(&left(&phases)));
        let before = split(&standard(&transpose(&vectors)));

        // The signs of XX, YY and ZZ for the vectors of the basis.
        let [p, q, r, s] = phases;
        let mut angles = [p + r - q - s, q + r - p - s, p + q - r - s].map(|sum| sum / 4.0);
        for (angle, pauli) in angles.iter_mut().zip(&PAULIS) {
            // A quarter turn more is a Pauli gate on each qubit.
            let quarters = (*angle / FRAC_PI_2).round();
            *angle -= quarters * FRAC_PI_2;
            if quarters.rem_euclid(2.0) == 1.0 {
                after = after.map(|m| multiply(&m, pauli));
            }
            if angle.abs() < tolerance {
                *angle = 0.0;
            } else if angle.abs() > FRAC_PI_4 - tolerance {
                *angle = FRAC_PI_4.copysign(*angle);
            }
        }
        Self {
            after,
            angles,
            before,
        }
    }

    fn num_cx(&self) -> usize {
        let is_quarter = |x: &f64| x.abs() == FRAC_PI_4;
        match self.angles.iter().filter(|x| **x != 0.0).count() {
            1 if self.angles.iter().any(is_quarter) => 1,
            1 => 2,
            n => n,
        }
    }

    fn gates(&self, [a, b]: [VirtualQubit; 2]) -> Vec<Gate> {
        type Turn = fn(VirtualQubit, ParameterExpr) -> Gate;
        let turn = |make: Turn, q, angle: f64| make(q, ParameterExpr::Literal(angle));
        // The same turn on both qubits moves one of XX, YY and ZZ to another.
        let turn_both = |make: Option<Turn>, angle: f64| {
            let gates = make.map(|make| [a, b].map(|q| turn(make, q, angle)));
            gates.into_iter().flatten()
        };
        let [x, y, z] = self.angles;
        let mut gates = vec![gate_of(a, &self.before[0]), gate_of(b, &self.before[1])];
        match self.num_cx() {
            0 => {}
            1 => {
                // e^{±iπ/4 ZZ} is a CZ and an S, or its inverse, on each qubit.
                let to_zz: Option<Turn> = match (x != 0.0, y != 0.0) {
                    (true, _) => Some(Gate::RY),
                    (_, true) => Some(Gate::RX),
                    _ => None,
                };
                let phase = if x + y + z > 0.0 { Gate::Sdg } else { Gate::S };
                gates.extend(turn_both(to_zz, -FRAC_PI_2));
                gates.extend([Gate::CZ(a, b), phase(a), phase(b)]);
                gates.extend(turn_both(to_zz, FRAC_PI_2));
            }
            2 => {
                // Between two CX, X on the first qubit is XX and Z on the second is ZZ.
                let (without_yy, xx, zz): (Option<Turn>, _, _) = match (y == 0.0, z == 0.0) {
                    (true, _) => (None, x, z),
                    (_, true) => (Some(Gate::RX), x, y),
                    _ => (Some(Gate::RZ), y, z),
                };
                gates.extend(turn_both(without_yy, -FRAC_PI_2));
                gates.push(Gate::CX(a, b));
                gates.push(turn(Gate::RX, a, -2.0 * xx));
                gates.push(turn(Gate::RZ, b, -2.0 * zz));
                gates.push(Gate::CX(a, b));
                gates.extend(turn_both(without_yy, FRAC_PI_2));
            }
            _ => gates.extend([
                turn(Gate::RZ, b, FRAC_PI_2),
                Gate::CX(b, a),
                turn(Gate::RZ, a, FRAC_PI_2 - 2.0 * z),
                turn(Gate::RY, b, FRAC_PI_2 - 2.0 * x),
                Gate::CX(a, b),
                turn(Gate::RY, b, 2.0 * y - FRAC_PI_2),
                Gate::CX(b, a),
                turn(Gate::RZ, a, -FRAC_PI_2),
            ]),
        }
        gates.extend([gate_of(a, &self.after[0]), gate_of(b, &self.after[1])]);
        gates
    }
}

// ------------------------------------------------------------------- matrices

const IDENTITY: Matrix2 = [[ONE, ZERO], [ZERO, ONE]];
const MINUS_ONE: Complex64 = Complex64::new(-1.0, 0.0);
const MINUS_I: Complex64 = Complex64::new(0.0, -1.0);
const PAULIS: [Matrix2; 3] = [
    [[ZERO, ONE], [ONE, ZERO]],
    [[ZERO, MINUS_I], [I, ZERO]],
    [[ONE, ZERO], [ZERO, MINUS_ONE]],
];
const CZ: Matrix4 = [
    [ONE, ZERO, ZERO, ZERO],
    [ZERO, ONE, ZERO, ZERO],
    [ZERO, ZERO, ONE, ZERO],
    [ZERO, ZERO, ZERO, MINUS_ONE],
];
const HALF: Complex64 = Complex64::new(FRAC_1_SQRT_2, 0.0);
const HALF_I: Complex64 = Complex64::new(0.0, FRAC_1_SQRT_2);
const MINUS_HALF: Complex64 = Complex64::new(-FRAC_1_SQRT_2, 0.0);
const MINUS_HALF_I: Complex64 = Complex64::new(0.0, -FRAC_1_SQRT_2);
/// The columns are the Bell states, with phases that make gates on one qubit real.
const MAGIC: Matrix4 = [
    [HALF, HALF_I, ZERO, ZERO],
    [ZERO, ZERO, HALF_I, HALF],
    [ZERO, ZERO, HALF_I, MINUS_HALF],
    [HALF, MINUS_HALF_I, ZERO, ZERO],
];

fn cx(first_controls: bool) -> Matrix4 {
    from_fn(|i| {
        let to = match first_controls {
            true => [0, 1, 3, 2][i],
            false => [0, 3, 2, 1][i],
        };
        from_fn(|j| if j == to { ONE } else { ZERO })
    })
}

fn times(a: &Matrix4, b: &Matrix4) -> Matrix4 {
    from_fn(|i| from_fn(|j| (0..4).map(|k| a[i][k] * b[k][j]).sum()))
}

fn transpose(a: &Matrix4) -> Matrix4 {
    from_fn(|i| from_fn(|j| a[j][i]))
}

fn adjoint(a: &Matrix4) -> Matrix4 {
    from_fn(|i| from_fn(|j| a[j][i].conj()))
}

/// Each matrix on its qubit.
fn both(first: &Matrix2, second: &Matrix2) -> Matrix4 {
    from_fn(|i| from_fn(|j| first[i / 2][j / 2] * second[i % 2][j % 2]))
}

/// The other way round, up to a phase.
fn split(m: &Matrix4) -> [Matrix2; 2] {
    let size = |&(i, j): &(usize, usize)| m[i][j].norm();
    let entries = (0..4).flat_map(|i| (0..4).map(move |j| (i, j)));
    let largest = entries.max_by(|a, b| size(a).total_cmp(&size(b)));
    let (r, c) = largest.unwrap_or_default();
    let first = from_fn(|i| from_fn(|j| m[2 * i + r % 2][2 * j + c % 2]));
    let second = from_fn(|i| from_fn(|j| m[r / 2 * 2 + i][c / 2 * 2 + j]));
    [first, second].map(|m: Matrix2| {
        let size = (m[0][0].norm_sqr() + m[0][1].norm_sqr()).sqrt();
        m.map(|row| row.map(|x| x / size))
    })
}

fn determinant(m: &[[f64; 4]; 4]) -> f64 {
    let minor = |a: usize, b: usize, r: usize| m[r][a] * m[r + 1][b] - m[r][b] * m[r + 1][a];
    let pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
    let signs = [1.0, -1.0, 1.0, 1.0, -1.0, 1.0];
    let terms = (0..6).map(|k| {
        let ((a, b), (c, d)) = (pairs[k], pairs[5 - k]);
        signs[k] * minor(a, b, 0) * minor(c, d, 2)
    });
    terms.sum()
}

/// The eigenvectors (columns) of a symmetric unitary matrix. They are real, and those of its
/// real and of its imaginary part: both are made diagonal together with Jacobi rotations
/// (Cardoso and Souloumiac 1996). Equal eigenvalues are no problem. The determinant is 1.
fn common_eigenvectors(m: &Matrix4) -> [[f64; 4]; 4] {
    let mut m = *m;
    let mut vectors: [[f64; 4]; 4] = from_fn(|i| from_fn(|j| f64::from(i == j)));
    for _ in 0..50 {
        let mut largest: f64 = 0.0;
        for p in 0..3 {
            for q in p + 1..4 {
                let difference = m[p][p] - m[q][q];
                let sum = m[p][q] + m[q][p];
                let on = difference.norm_sqr() - sum.norm_sqr();
                let off = 2.0 * (difference * sum.conj()).re;
                let angle = 0.25 * off.atan2(on);
                let (s, c) = angle.sin_cos();
                largest = largest.max(s.abs());
                for row in &mut m {
                    (row[p], row[q]) = (row[p] * c + row[q] * s, row[q] * c - row[p] * s);
                }
                for row in &mut vectors {
                    (row[p], row[q]) = (row[p] * c + row[q] * s, row[q] * c - row[p] * s);
                }
                let (above, below) = (m[p], m[q]);
                m[p] = from_fn(|k| above[k] * c + below[k] * s);
                m[q] = from_fn(|k| below[k] * c - above[k] * s);
            }
        }
        if largest < 1e-15 {
            break;
        }
    }
    vectors
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::rngs::StdRng;
    use rand::{Rng, SeedableRng};

    fn matrix_of(gates: &[Gate], a: VirtualQubit) -> Matrix4 {
        gates.iter().fold(both(&IDENTITY, &IDENTITY), |m, gate| {
            let step = match (gate, gate.unitary().unwrap().matrix) {
                (Gate::CX(control, _), _) => cx(*control == a),
                (Gate::CZ(..), _) => CZ,
                (g, Matrix::One(m)) if g.qubits()[0] == a.0 => both(&m, &IDENTITY),
                (_, Matrix::One(m)) => both(&IDENTITY, &m),
                _ => unreachable!(),
            };
            times(&step, &m)
        })
    }

    /// 1 if the matrices are the same up to a phase.
    fn overlap(a: &Matrix4, b: &Matrix4) -> f64 {
        let product = times(&adjoint(a), b);
        (0..4).map(|k| product[k][k]).sum::<Complex64>().norm() / 4.0
    }

    /// after · e^{i(x·XX + y·YY + z·ZZ)} · before
    fn matrix_of_parts(parts: &Parts) -> Matrix4 {
        let mut m = both(&parts.before[0], &parts.before[1]);
        for (angle, pauli) in parts.angles.iter().zip(&PAULIS) {
            let (s, c) = angle.sin_cos();
            let (one, two) = (both(&IDENTITY, &IDENTITY), both(pauli, pauli));
            m = times(
                &from_fn(|i| from_fn(|j| one[i][j] * c + I * two[i][j] * s)),
                &m,
            );
        }
        times(&both(&parts.after[0], &parts.after[1]), &m)
    }

    fn random_gate(rng: &mut StdRng) -> Matrix2 {
        let [t, p, l] = from_fn(|_| ParameterExpr::Literal(rng.gen_range(-7.0..7.0)));
        match Gate::U(VirtualQubit(0), t, p, l).unitary().unwrap().matrix {
            Matrix::One(m) => m,
            _ => unreachable!(),
        }
    }

    #[test]
    fn eigenvectors() {
        let mut rng = StdRng::seed_from_u64(1);
        for equal in [false, true] {
            // real orthogonal · phases · its transpose
            let locals = both(&random_gate(&mut rng), &random_gate(&mut rng));
            let mut real = times(&adjoint(&MAGIC), &times(&locals, &MAGIC));
            let phase = real[0].iter().max_by(|a, b| a.norm().total_cmp(&b.norm()));
            let phase = phase.unwrap() / phase.unwrap().norm();
            real = real.map(|row| row.map(|x| Complex64::from((x / phase).re)));
            let mut phases: [f64; 4] = from_fn(|_| rng.gen_range(-3.0..3.0));
            if equal {
                phases[1] = phases[0];
                phases[3] = phases[2];
            }
            let scaled = from_fn(|i| from_fn(|k| real[i][k] * Complex64::cis(phases[k])));
            let m = times(&scaled, &transpose(&real));
            let vectors = common_eigenvectors(&m).map(|row| row.map(Complex64::from));
            let one = times(&transpose(&vectors), &vectors);
            let diagonal = times(&transpose(&vectors), &times(&m, &vectors));
            for (i, j) in (0..4).flat_map(|i| (0..4).map(move |j| (i, j))) {
                assert!((one[i][j] - f64::from(i == j)).norm() < 1e-14);
                assert!(i == j || diagonal[i][j].norm() < 1e-14, "{diagonal:?}");
            }
        }
    }

    #[test]
    fn any_gate_with_the_fewest_cx() {
        let mut rng = StdRng::seed_from_u64(2);
        let special = [
            0.0, FRAC_PI_4, -FRAC_PI_4, FRAC_PI_2, 1e-9, 1e-5, 0.3, -0.7, 2.0,
        ];
        for round in 0..3000 {
            let angles: [f64; 3] = from_fn(|_| match rng.gen_bool(0.8) {
                true => special[rng.gen_range(0..special.len())],
                false => rng.gen_range(-3.0..3.0),
            });
            let given = Parts {
                after: from_fn(|_| random_gate(&mut rng)),
                angles,
                before: from_fn(|_| random_gate(&mut rng)),
            };
            let m = matrix_of_parts(&given);
            let parts = Parts::of(&m, 1e-6);
            assert!(
                (overlap(&m, &matrix_of_parts(&parts)) - 1.0).abs() < 1e-14,
                "{angles:?}"
            );
            let [a, b] = [VirtualQubit(4), VirtualQubit(2)];
            let gates = parts.gates([a, b]);
            assert!(
                (overlap(&m, &matrix_of(&gates, a)) - 1.0).abs() < 1e-14,
                "{angles:?}"
            );

            // Multiples of π/2 are gates on one qubit, and π/4 is a CX.
            let folded = angles.map(|x| (x - (x / FRAC_PI_2).round() * FRAC_PI_2).abs());
            let count = |size: f64| folded.iter().filter(|x| (**x - size).abs() < 1e-8).count();
            let expected = match (count(0.0), count(FRAC_PI_4)) {
                (3, _) => 0,
                (2, 1) => 1,
                (2, _) | (1, _) => 2,
                _ => 3,
            };
            let num_cx = gates.iter().filter(|g| g.qubits().len() == 2).count();
            assert_eq!(num_cx, expected, "{round}: {angles:?}");
        }
    }

    /// Circuits from exact gates, where many entries are 0 and many eigenvalues are equal.
    #[test]
    fn exact_gates() {
        let mut rng = StdRng::seed_from_u64(3);
        let [a, b] = [VirtualQubit(0), VirtualQubit(1)];
        for _ in 0..5000 {
            let gates: Vec<Gate> = (0..rng.gen_range(1..12))
                .map(|_| {
                    let (q, r) = if rng.gen_bool(0.5) { (a, b) } else { (b, a) };
                    let one = [Gate::H, Gate::S, Gate::X, Gate::Y, Gate::T, Gate::SX];
                    match rng.gen_range(0..10) {
                        0..3 => Gate::CX(q, r),
                        3 => Gate::CZ(q, r),
                        k => one[k - 4](q),
                    }
                })
                .collect();
            let m = matrix_of(&gates, a);
            let parts = Parts::of(&m, 1e-6);
            let same = overlap(&m, &matrix_of(&parts.gates([a, b]), a));
            assert!((same - 1.0).abs() < 1e-13, "{same}: {gates:?}");
        }
    }
}

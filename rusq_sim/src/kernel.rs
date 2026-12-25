//! The one place where gates act on amplitudes, for both simulators.

use num_complex::Complex64;
use rusq_core::Matrix;

/// Applies `matrix` to the bits `targets` of the index of `amps`, where all bits of
/// `controls` are 1. The matrix need not be unitary.
pub(crate) fn apply(amps: &mut [Complex64], controls: usize, targets: &[usize], matrix: &Matrix) {
    match matrix {
        Matrix::One(m) => one(amps, controls, targets[0], m),
        Matrix::Two(m) => {
            let (a, b) = (1 << targets[0], 1 << targets[1]);
            for i in (0..amps.len()).filter(|i| i & (a | b) == 0 && i & controls == controls) {
                let at = [i, i | a, i | b, i | a | b];
                let old = at.map(|k| amps[k]);
                for (k, row) in at.into_iter().zip(m) {
                    amps[k] = row.iter().zip(old).map(|(x, y)| x * y).sum();
                }
            }
        }
        Matrix::Swap => {
            let (a, b) = (1 << targets[0], 1 << targets[1]);
            for i in (0..amps.len()).filter(|i| i & (a | b) == a && i & controls == controls) {
                amps.swap(i, i ^ (a | b));
            }
        }
    }
}

fn one(amps: &mut [Complex64], controls: usize, target: usize, m: &[[Complex64; 2]; 2]) {
    let zero = Complex64::new(0.0, 0.0);
    let [[m00, m01], [m10, m11]] = *m;
    if m01 == zero && m10 == zero {
        each_pair(amps, controls, target, |a, b| (m00 * a, m11 * b));
    } else if m00 == zero && m11 == zero {
        each_pair(amps, controls, target, |a, b| (m01 * b, m10 * a));
    } else if m.as_flattened().iter().all(|x| x.im == 0.0) {
        let [m00, m01, m10, m11] = [m00.re, m01.re, m10.re, m11.re];
        let f = |a, b| (a * m00 + b * m01, a * m10 + b * m11);
        each_pair(amps, controls, target, f);
    } else {
        let f = |a, b| (m00 * a + m01 * b, m10 * a + m11 * b);
        each_pair(amps, controls, target, f);
    }
}

/// Replaces all pairs of amplitudes that differ in the bit `target`.
fn each_pair(
    amps: &mut [Complex64],
    controls: usize,
    target: usize,
    f: impl Fn(Complex64, Complex64) -> (Complex64, Complex64),
) {
    let bit = 1 << target;
    // The controls below the target select within a block, the others whole blocks.
    let low = controls & (bit - 1);
    let high = controls & !(bit - 1);
    for (k, block) in amps.chunks_exact_mut(2 * bit).enumerate() {
        if (k * 2 * bit) & high != high {
            continue;
        }
        let (zeros, ones) = block.split_at_mut(bit);
        let pairs = zeros.iter_mut().zip(ones);
        if low == 0 {
            pairs.for_each(|(a, b)| (*a, *b) = f(*a, *b));
        } else {
            let pairs = pairs.enumerate().filter(|(i, _)| i & low == low);
            pairs.for_each(|(_, (a, b))| (*a, *b) = f(*a, *b));
        }
    }
}

/// The matrix with every entry conjugated.
pub(crate) fn conjugated(matrix: &Matrix) -> Matrix {
    match matrix {
        Matrix::One(m) => Matrix::One(m.map(|row| row.map(|x| x.conj()))),
        Matrix::Two(m) => Matrix::Two(m.map(|row| row.map(|x| x.conj()))),
        Matrix::Swap => Matrix::Swap,
    }
}

/// A set of qubits as bits of an index.
pub(crate) fn mask(qubits: &[usize]) -> usize {
    qubits.iter().map(|q| 1 << q).sum()
}

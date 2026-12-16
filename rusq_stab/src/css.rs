//! CSS codes from parity-check matrices, qLDPC code families, and memory-experiment
//! circuits for any CSS code (Stim and Qiskit have no qLDPC generators).
//!
//! - [`CssCode::new`]: any code given by its X and Z checks (checked to commute).
//! - [`CssCode::bivariate_bicycle`]: the bivariate bicycle codes of Bravyi et al.,
//!   "High-threshold and low-overhead fault-tolerant quantum memory" (Nature 2024),
//!   e.g. the gross code [[144, 12, 12]].
//! - [`CssCode::hypergraph_product`]: Tillich-Zémor hypergraph products.
//! - [`CssCode::memory_circuit`]: prepare all logical qubits in the Z (or X) basis,
//!   measure every check for some rounds with one ancilla per check, measure the data.
//!   Detectors compare each check with its previous value; one observable per logical
//!   qubit.

use crate::circuit::{Circuit, TARGET_RECORD_BIT, Target};
use crate::codes::Noise;
use crate::gates::Gate;

/// A row of a binary matrix, as bits packed into `u64` words.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct BitRow(Vec<u64>);

impl BitRow {
    pub fn zeros(n: usize) -> BitRow {
        BitRow(vec![0; n.div_ceil(64)])
    }
    pub fn from_ones(n: usize, ones: &[usize]) -> BitRow {
        let mut r = BitRow::zeros(n);
        for &i in ones {
            r.flip(i);
        }
        r
    }
    pub fn get(&self, i: usize) -> bool {
        self.0[i / 64] >> (i % 64) & 1 == 1
    }
    pub fn flip(&mut self, i: usize) {
        self.0[i / 64] ^= 1 << (i % 64);
    }
    pub fn xor(&mut self, other: &BitRow) {
        self.0.iter_mut().zip(&other.0).for_each(|(a, b)| *a ^= b);
    }
    pub fn is_zero(&self) -> bool {
        self.0.iter().all(|&w| w == 0)
    }
    pub fn weight(&self) -> usize {
        self.0.iter().map(|w| w.count_ones() as usize).sum()
    }
    /// Parity of the overlap with `other`.
    pub fn dot(&self, other: &BitRow) -> bool {
        self.0
            .iter()
            .zip(&other.0)
            .map(|(a, b)| (a & b).count_ones())
            .sum::<u32>()
            % 2
            == 1
    }
    /// Indices of the ones, in increasing order.
    pub fn ones(&self) -> Vec<usize> {
        let mut out = Vec::new();
        for (w, &word) in self.0.iter().enumerate() {
            let mut x = word;
            while x != 0 {
                out.push(w * 64 + x.trailing_zeros() as usize);
                x &= x - 1;
            }
        }
        out
    }
}

/// Row-reduces `rows` in place over GF(2); returns the pivot column of each kept row.
/// Rows that become zero are removed.
fn row_reduce(rows: &mut Vec<BitRow>, n: usize) -> Vec<usize> {
    let mut pivots = Vec::new();
    let mut r = 0;
    for col in 0..n {
        let Some(p) = (r..rows.len()).find(|&i| rows[i].get(col)) else {
            continue;
        };
        rows.swap(r, p);
        let pivot = rows[r].clone();
        for (i, row) in rows.iter_mut().enumerate() {
            if i != r && row.get(col) {
                row.xor(&pivot);
            }
        }
        pivots.push(col);
        r += 1;
    }
    rows.truncate(r);
    pivots
}

/// Rank over GF(2).
pub fn rank(rows: &[BitRow], n: usize) -> usize {
    row_reduce(&mut rows.to_vec(), n).len()
}

/// A basis of the null space `{v : row · v = 0 for every row}`.
fn kernel(rows: &[BitRow], n: usize) -> Vec<BitRow> {
    let mut reduced = rows.to_vec();
    let pivots = row_reduce(&mut reduced, n);
    let mut is_pivot = vec![false; n];
    pivots.iter().for_each(|&c| is_pivot[c] = true);
    (0..n)
        .filter(|&f| !is_pivot[f])
        .map(|f| {
            let mut v = BitRow::zeros(n);
            v.flip(f);
            for (row, &c) in reduced.iter().zip(&pivots) {
                if row.get(f) {
                    v.flip(c);
                }
            }
            v
        })
        .collect()
}

/// A CSS code on `n` qubits: X checks and Z checks, each a list of qubits.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CssCode {
    pub n: usize,
    pub x_checks: Vec<Vec<usize>>,
    pub z_checks: Vec<Vec<usize>>,
}

impl CssCode {
    /// Checks that every X check overlaps every Z check on an even number of qubits.
    pub fn new(
        n: usize,
        x_checks: Vec<Vec<usize>>,
        z_checks: Vec<Vec<usize>>,
    ) -> Result<CssCode, String> {
        for (kind, checks) in [("X", &x_checks), ("Z", &z_checks)] {
            for (i, c) in checks.iter().enumerate() {
                if let Some(&q) = c.iter().find(|&&q| q >= n) {
                    return Err(format!("{kind} check {i} acts on qubit {q}, but n = {n}"));
                }
                let mut sorted = c.clone();
                sorted.sort_unstable();
                if sorted.windows(2).any(|w| w[0] == w[1]) {
                    return Err(format!("{kind} check {i} lists a qubit twice"));
                }
            }
        }
        let code = CssCode {
            n,
            x_checks,
            z_checks,
        };
        let (hx, hz) = (code.hx(), code.hz());
        for (i, x) in hx.iter().enumerate() {
            if let Some(j) = hz.iter().position(|z| x.dot(z)) {
                return Err(format!("X check {i} and Z check {j} anticommute"));
            }
        }
        Ok(code)
    }

    pub fn hx(&self) -> Vec<BitRow> {
        self.x_checks
            .iter()
            .map(|c| BitRow::from_ones(self.n, c))
            .collect()
    }
    pub fn hz(&self) -> Vec<BitRow> {
        self.z_checks
            .iter()
            .map(|c| BitRow::from_ones(self.n, c))
            .collect()
    }

    /// Number of logical qubits: n - rank(Hx) - rank(Hz).
    pub fn k(&self) -> usize {
        self.n - rank(&self.hx(), self.n) - rank(&self.hz(), self.n)
    }

    /// Logical operators `(xs, zs)`, `k` of each, paired: `xs[i]` anticommutes with
    /// `zs[j]` exactly when `i == j`. `zs` commute with the X checks, `xs` with the Z checks.
    pub fn logicals(&self) -> (Vec<BitRow>, Vec<BitRow>) {
        let n = self.n;
        // Logical Z: kernel of Hx, minus the span of Hz. Extend a basis of rowspace(Hz).
        let pick = |kernel_of: &[BitRow], span: &[BitRow]| {
            let mut basis = span.to_vec();
            let r0 = rank(&basis, n);
            let mut chosen = Vec::new();
            for v in kernel(kernel_of, n) {
                basis.push(v.clone());
                if rank(&basis, n) > r0 + chosen.len() {
                    chosen.push(v);
                } else {
                    basis.pop();
                }
            }
            chosen
        };
        let zs = pick(&self.hx(), &self.hz());
        let mut xs = pick(&self.hz(), &self.hx());
        // Make the pairing the identity: Gaussian elimination on the k×k matrix xs·zs.
        // Adding xs[i] to other rows never changes an earlier column, already cleared.
        for i in 0..xs.len() {
            let j = (i..xs.len())
                .find(|&j| xs[j].dot(&zs[i]))
                .expect("logicals pair up");
            xs.swap(i, j);
            for j in 0..xs.len() {
                if j != i && xs[j].dot(&zs[i]) {
                    let xi = xs[i].clone();
                    xs[j].xor(&xi);
                }
            }
        }
        (xs, zs)
    }

    /// The bivariate bicycle code with `A = a[0] + a[1] + a[2]` and `B = b[0] + b[1] + b[2]`,
    /// each term `('x', p)` = x^p or `('y', p)` = y^p, where `x` and `y` are the cyclic
    /// shifts of the `l`- and `m`-cycles. `Hx = [A | B]`, `Hz = [Bᵀ | Aᵀ]`, n = 2lm.
    pub fn bivariate_bicycle(
        l: usize,
        m: usize,
        a: [(char, usize); 3],
        b: [(char, usize); 3],
    ) -> Result<CssCode, String> {
        let lm = l * m;
        // Column hit by row `r` of the permutation x^p (shift in i) or y^p (shift in j),
        // with index i*m + j.
        let term = |(var, p): (char, usize), r: usize| -> Result<usize, String> {
            let (i, j) = (r / m, r % m);
            match var {
                'x' => Ok((i + p) % l * m + j),
                'y' => Ok(i * m + (j + p) % m),
                _ => Err(format!("term variable must be 'x' or 'y', not {var:?}")),
            }
        };
        let mut x_checks = Vec::with_capacity(lm);
        let mut z_checks = Vec::with_capacity(lm);
        for r in 0..lm {
            // X check r: row r of A on the left block, of B on the right block.
            let mut xc = Vec::new();
            for t in a {
                xc.push(term(t, r)?);
            }
            for t in b {
                xc.push(lm + term(t, r)?);
            }
            x_checks.push(xc);
        }
        // Row r of Aᵀ hits column c where A has a one at (c, r).
        let transpose = |terms: [(char, usize); 3]| -> Result<Vec<Vec<usize>>, String> {
            let mut rows = vec![Vec::new(); lm];
            for t in terms {
                for c in 0..lm {
                    rows[term(t, c)?].push(c);
                }
            }
            Ok(rows)
        };
        let (bt, at) = (transpose(b)?, transpose(a)?);
        for r in 0..lm {
            let mut zc = bt[r].clone();
            zc.extend(at[r].iter().map(|&c| lm + c));
            z_checks.push(zc);
        }
        CssCode::new(2 * lm, x_checks, z_checks)
    }

    /// The gross code [[144, 12, 12]]: l = 12, m = 6, A = x³ + y + y², B = y³ + x + x².
    pub fn gross() -> CssCode {
        CssCode::bivariate_bicycle(
            12,
            6,
            [('x', 3), ('y', 1), ('y', 2)],
            [('y', 3), ('x', 1), ('x', 2)],
        )
        .expect("valid code")
    }

    /// Hypergraph product of classical codes with parity checks `h1` (r1 × n1) and `h2`
    /// (r2 × n2), rows as lists of bits: n = n1·n2 + r1·r2 qubits,
    /// `Hx = [H1 ⊗ I | I ⊗ H2ᵀ]`, `Hz = [I ⊗ H2 | H1ᵀ ⊗ I]`.
    pub fn hypergraph_product(
        h1: &[Vec<usize>],
        n1: usize,
        h2: &[Vec<usize>],
        n2: usize,
    ) -> Result<CssCode, String> {
        let (r1, r2) = (h1.len(), h2.len());
        let left = |bit1: usize, bit2: usize| bit1 * n2 + bit2; // n1 × n2 block
        let right = |chk1: usize, chk2: usize| n1 * n2 + chk1 * r2 + chk2; // r1 × r2 block
        // X checks indexed by (check of h1, bit of h2).
        let mut x_checks = Vec::new();
        for (c1, row1) in h1.iter().enumerate() {
            for b2 in 0..n2 {
                let mut q: Vec<usize> = row1.iter().map(|&b1| left(b1, b2)).collect();
                q.extend(
                    (0..r2)
                        .filter(|&c2| h2[c2].contains(&b2))
                        .map(|c2| right(c1, c2)),
                );
                x_checks.push(q);
            }
        }
        // Z checks indexed by (bit of h1, check of h2).
        let mut z_checks = Vec::new();
        for b1 in 0..n1 {
            for (c2, row2) in h2.iter().enumerate() {
                let mut q: Vec<usize> = row2.iter().map(|&b2| left(b1, b2)).collect();
                q.extend(
                    (0..r1)
                        .filter(|&c1| h1[c1].contains(&b1))
                        .map(|c1| right(c1, c2)),
                );
                z_checks.push(q);
            }
        }
        CssCode::new(n1 * n2 + r1 * r2, x_checks, z_checks)
    }

    /// A memory experiment: prepare every logical qubit in `basis` (`'Z'` or `'X'`),
    /// measure all checks `rounds` times, then measure the data in `basis`.
    ///
    /// Qubits: data `0..n`, then one ancilla per X check, then one per Z check. Each round
    /// measures all X checks, then all Z checks; CNOTs are packed into layers where no
    /// qubit is used twice (greedy, checks in order). Noise follows
    /// [`crate::codes::generate`]: depolarizing after H and CNOT, data depolarizing at the
    /// start of each round, flips after resets and before measurements.
    ///
    /// Detectors: in the first round the checks of `basis` (deterministic there), later
    /// every check against its previous round, and at the end the checks of `basis`
    /// against the data measurements. Observable `i` is logical `i` of `basis`.
    /// Coordinates: `(check index, 0 for X / 1 for Z, round)`.
    pub fn memory_circuit(
        &self,
        basis: char,
        rounds: u64,
        noise: Noise,
    ) -> Result<Circuit, String> {
        if basis != 'X' && basis != 'Z' {
            return Err(format!("basis must be 'X' or 'Z', not {basis:?}"));
        }
        if rounds < 1 {
            return Err("Need rounds >= 1.".to_string());
        }
        let k = self.k();
        if k == 0 {
            return Err("the code encodes no logical qubits".to_string());
        }
        let n = self.n as u32;
        let (mx, mz) = (self.x_checks.len() as u32, self.z_checks.len() as u32);
        let data: Vec<u32> = (0..n).collect();
        let x_anc: Vec<u32> = (n..n + mx).collect();
        let ancillas: Vec<u32> = (n..n + mx + mz).collect();
        let is_x = basis == 'X';
        let (xs, zs) = self.logicals();
        let observables = if is_x { xs } else { zs };

        let layers = |checks: &[Vec<usize>], anc0: u32, ancilla_controls: bool| {
            let mut layers: Vec<Vec<u32>> = Vec::new();
            let mut busy: Vec<Vec<bool>> = Vec::new(); // busy[layer][qubit]
            let total = (n + mx + mz) as usize;
            for (c, qubits) in checks.iter().enumerate() {
                let a = anc0 + c as u32;
                for &q in qubits {
                    let layer = (0..)
                        .find(|&l| l >= busy.len() || !busy[l][a as usize] && !busy[l][q])
                        .unwrap();
                    if layer == busy.len() {
                        busy.push(vec![false; total]);
                        layers.push(Vec::new());
                    }
                    busy[layer][a as usize] = true;
                    busy[layer][q] = true;
                    if ancilla_controls {
                        layers[layer].extend([a, q as u32]);
                    } else {
                        layers[layer].extend([q as u32, a]);
                    }
                }
            }
            layers
        };
        let x_layers = layers(&self.x_checks, n, true);
        let z_layers = layers(&self.z_checks, n + mx, false);

        let p = noise;
        let push = |c: &mut Circuit, gate: &str, targets: &[u32], args: &[f64]| {
            let g = Gate::from_name(gate).expect("known gate");
            let t: Vec<Target> = targets.iter().map(|&q| Target(q)).collect();
            c.append(g, &t, args, "").expect("valid instruction");
        };
        let noisy = |c: &mut Circuit, gate: &str, prob: f64, targets: &[u32]| {
            if prob > 0.0 && !targets.is_empty() {
                push(c, gate, targets, &[prob]);
            }
        };
        let rec = |k: u32| k | TARGET_RECORD_BIT;

        let mut cycle = Circuit::new();
        push(&mut cycle, "TICK", &[], &[]);
        noisy(
            &mut cycle,
            "DEPOLARIZE1",
            p.before_round_data_depolarization,
            &data,
        );
        push(&mut cycle, "H", &x_anc, &[]);
        noisy(
            &mut cycle,
            "DEPOLARIZE1",
            p.after_clifford_depolarization,
            &x_anc,
        );
        for layer in x_layers.iter().chain(&z_layers) {
            push(&mut cycle, "TICK", &[], &[]);
            push(&mut cycle, "CX", layer, &[]);
            noisy(
                &mut cycle,
                "DEPOLARIZE2",
                p.after_clifford_depolarization,
                layer,
            );
        }
        push(&mut cycle, "TICK", &[], &[]);
        push(&mut cycle, "H", &x_anc, &[]);
        noisy(
            &mut cycle,
            "DEPOLARIZE1",
            p.after_clifford_depolarization,
            &x_anc,
        );
        push(&mut cycle, "TICK", &[], &[]);
        noisy(
            &mut cycle,
            "X_ERROR",
            p.before_measure_flip_probability,
            &ancillas,
        );
        push(&mut cycle, "MR", &ancillas, &[]);
        noisy(
            &mut cycle,
            "X_ERROR",
            p.after_reset_flip_probability,
            &ancillas,
        );

        let m = mx + mz; // ancilla results per round; check c's result is rec(m - c)
        let coords = |c: u32, round: f64| {
            if c < mx {
                [c as f64, 0.0, round]
            } else {
                [(c - mx) as f64, 1.0, round]
            }
        };
        let basis_checks: Vec<u32> = if is_x {
            (0..mx).collect()
        } else {
            (mx..m).collect()
        };

        let mut head = Circuit::new();
        push(&mut head, if is_x { "RX" } else { "R" }, &data, &[]);
        noisy(
            &mut head,
            if is_x { "Z_ERROR" } else { "X_ERROR" },
            p.after_reset_flip_probability,
            &data,
        );
        push(&mut head, "R", &ancillas, &[]);
        noisy(
            &mut head,
            "X_ERROR",
            p.after_reset_flip_probability,
            &ancillas,
        );
        head.extend(&cycle);
        for &c in &basis_checks {
            push(&mut head, "DETECTOR", &[rec(m - c)], &coords(c, 0.0));
        }

        let mut body = cycle;
        push(&mut body, "SHIFT_COORDS", &[], &[0.0, 0.0, 1.0]);
        for c in 0..m {
            push(
                &mut body,
                "DETECTOR",
                &[rec(m - c), rec(2 * m - c)],
                &coords(c, 0.0),
            );
        }

        let mut tail = Circuit::new();
        noisy(
            &mut tail,
            if is_x { "Z_ERROR" } else { "X_ERROR" },
            p.before_measure_flip_probability,
            &data,
        );
        push(&mut tail, if is_x { "MX" } else { "M" }, &data, &[]);
        let checks = if is_x { &self.x_checks } else { &self.z_checks };
        for (i, &c) in basis_checks.iter().enumerate() {
            let mut t: Vec<u32> = checks[i].iter().map(|&q| rec(n - q as u32)).collect();
            t.push(rec(n + m - c));
            t.sort_unstable();
            push(&mut tail, "DETECTOR", &t, &coords(c, 1.0));
        }
        for (i, obs) in observables.iter().enumerate() {
            let t: Vec<u32> = obs
                .ones()
                .iter()
                .rev()
                .map(|&q| rec(n - q as u32))
                .collect();
            push(&mut tail, "OBSERVABLE_INCLUDE", &t, &[i as f64]);
        }

        let mut out = head;
        out.extend(&body.repeated(rounds - 1)?);
        out.extend(&tail);
        Ok(out)
    }
}

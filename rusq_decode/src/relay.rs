//! Relay-BP decoder for qLDPC codes (Müller et al., arXiv:2506.01779).
//!
//! A port of IBM's `relay-bp` 0.3.0 (Apache-2.0, (C) Copyright IBM 2025), the
//! floating-point `RelayDecoderF64` (`crates/relay_bp/src/bp/min_sum.rs` and `relay.rs`);
//! modified: plain vectors instead of `ndarray`/`sprs`, no logging, no fixed-point types.
//!
//! - **Mem-BP:** min-sum BP whose prior for each bit mixes its log prior ratio with its
//!   own last posterior: `(1 − γ)·ln((1−p)/p) + γ·posterior`.
//! - **Relay:** the first run uses one memory strength `gamma0` for every bit. Each later
//!   "set" draws a strength per bit uniformly from `gamma_interval`, and starts from the
//!   posteriors the previous set left behind.
//! - **Answer:** among the converged runs, the decoding of least weight Σ ln((1−p)/p).
//!   Stops after `stop_after` converged runs.
//!
//! Message order, floating-point operations and random draws (`StdRng`, reseeded with
//! `seed` for every shot) follow `relay-bp`, so decodings, posteriors and iteration counts
//! are bit-identical to it (tested against its Python package).
use crate::bposd::DemMatrices;
use rand::SeedableRng;
use rand::distributions::{Distribution, Uniform};
use rand::rngs::StdRng;
use rusq_stab::Dem;
use rusq_stab::limits::check_memory;

/// When Relay-BP stops.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StoppingCriterion {
    /// After the first run if it converged; otherwise after all sets.
    PreIter,
    /// After this many converged runs (counting the first), or after all sets.
    NConv(usize),
    /// After all sets.
    All,
}

/// Relay-BP settings. The defaults are those of `relay_bp.RelayDecoderF64`.
#[derive(Clone, Debug, PartialEq)]
pub struct RelayOptions {
    /// Min-sum scaling factor: `None` is 1; `Some(0.0)` is adaptive, 1 − 2^(−t/`alpha_scaling`)
    /// at iteration t (from 1); a negative value is 1.
    pub alpha: Option<f64>,
    pub alpha_scaling: f64,
    /// Memory strength of the first run; `None` is plain min-sum BP.
    pub gamma0: Option<f64>,
    /// Iterations of the first run.
    pub pre_iter: usize,
    /// Number of relay sets after the first run.
    pub num_sets: usize,
    /// Iterations of each set.
    pub set_max_iter: usize,
    /// Memory strengths of a set are drawn uniformly from [low, high).
    pub gamma_interval: (f64, f64),
    /// Memory strengths per set (`[set % len][bit]`) instead of random ones.
    pub explicit_gammas: Option<Vec<Vec<f64>>>,
    pub stopping: StoppingCriterion,
    pub seed: u64,
}

impl Default for RelayOptions {
    fn default() -> Self {
        RelayOptions {
            alpha: None,
            alpha_scaling: 1.0,
            gamma0: Some(0.1),
            pre_iter: 80,
            num_sets: 300,
            set_max_iter: 60,
            gamma_interval: (-0.24, 0.66),
            explicit_gammas: None,
            stopping: StoppingCriterion::NConv(1),
            seed: 0,
        }
    }
}

/// Relay-BP decoder over a sparse check matrix. Messages are kept twice, as `relay-bp`
/// does: bit-to-check in row order (CSR), check-to-bit in column order (CSC).
#[derive(Clone, Debug)]
pub struct RelayBp {
    m: usize,
    n: usize,
    opts: RelayOptions,
    /// CSR: `row_ptr`, the column of each edge, and its CSC index.
    row_ptr: Vec<usize>,
    row_col: Vec<usize>,
    row_to_csc: Vec<usize>,
    /// CSC: `col_ptr` and the CSR index of each edge.
    col_ptr: Vec<usize>,
    col_to_csr: Vec<usize>,
    col_obs: Vec<u64>,
    num_observables: usize,
    /// ln((1−p)/p), +inf mapped to `f64::MAX` (as `relay-bp`).
    log_prior_ratios: Vec<f64>,
    /// ln((1−p)/p) unmapped, for the decoding weight.
    weights: Vec<f64>,
    bit_to_check: Vec<f64>,
    check_to_bit: Vec<f64>,
    posterior: Vec<f64>,
    memory: Vec<f64>,
    decoding: Vec<u8>,
    iteration: usize,
    // Result of the last decode.
    best: Vec<u8>,
    best_posterior: Vec<f64>,
    converged: bool,
    iterations: usize,
    weight: f64,
    syndrome: Vec<u8>,
}

impl RelayBp {
    /// A decoder for the check matrix whose column j has ones in rows `columns[j]`, and
    /// whose bit j fails with probability `priors[j]`.
    pub fn new(
        num_checks: usize,
        columns: &[Vec<usize>],
        priors: &[f64],
        opts: RelayOptions,
    ) -> Result<RelayBp, String> {
        let n = columns.len();
        if priors.len() != n {
            return Err(format!("{} priors for {n} columns", priors.len()));
        }
        let (low, high) = opts.gamma_interval;
        if low >= high || !low.is_finite() || !high.is_finite() {
            return Err(format!("bad gamma interval ({low}, {high})"));
        }
        if let Some(g) = &opts.explicit_gammas
            && (g.is_empty() || g.iter().any(|row| row.len() != n))
        {
            return Err(format!(
                "explicit gammas must be non-empty rows of {n} values"
            ));
        }
        if opts.stopping == StoppingCriterion::NConv(0) {
            return Err("NConv needs at least 1 converged run".into());
        }
        check_memory(64 * num_checks as u128, "the Relay-BP decoder")?;
        let mut col_ptr = vec![0];
        let mut col_row = Vec::new();
        let mut row_count = vec![0usize; num_checks];
        for (j, rows) in columns.iter().enumerate() {
            let mut sorted = rows.clone();
            sorted.sort_unstable();
            if sorted.windows(2).any(|w| w[0] == w[1]) {
                return Err(format!("column {j} has a repeated row"));
            }
            if let Some(&r) = sorted.last()
                && r >= num_checks
            {
                return Err(format!(
                    "column {j}: row {r} out of range ({num_checks} checks)"
                ));
            }
            sorted.iter().for_each(|&r| row_count[r] += 1);
            col_row.extend(sorted);
            col_ptr.push(col_row.len());
        }
        let nnz = col_row.len();
        let mut row_ptr = vec![0usize; num_checks + 1];
        for r in 0..num_checks {
            row_ptr[r + 1] = row_ptr[r] + row_count[r];
        }
        let mut next = row_ptr.clone();
        let (mut row_col, mut row_to_csc, mut col_to_csr) =
            (vec![0; nnz], vec![0; nnz], vec![0; nnz]);
        for j in 0..n {
            for e in col_ptr[j]..col_ptr[j + 1] {
                let r = col_row[e];
                let k = next[r];
                next[r] += 1;
                row_col[k] = j;
                row_to_csc[k] = e;
                col_to_csr[e] = k;
            }
        }
        let weights: Vec<f64> = priors.iter().map(|&p| ((1.0 - p) / p).ln()).collect();
        let log_prior_ratios = weights
            .iter()
            .map(|&w| if w == f64::INFINITY { f64::MAX } else { w })
            .collect();
        Ok(RelayBp {
            m: num_checks,
            n,
            opts,
            row_ptr,
            row_col,
            row_to_csc,
            col_ptr,
            col_to_csr,
            col_obs: vec![0; n],
            num_observables: 0,
            log_prior_ratios,
            weights,
            bit_to_check: vec![0.0; nnz],
            check_to_bit: vec![0.0; nnz],
            posterior: vec![0.0; n],
            memory: vec![0.0; n],
            decoding: vec![0; n],
            iteration: 0,
            best: vec![0; n],
            best_posterior: vec![0.0; n],
            converged: false,
            iterations: 0,
            weight: f64::MAX,
            syndrome: vec![0; num_checks],
        })
    }

    /// A decoder for a detector error model, with the same columns as
    /// [`crate::BpOsd::from_dem`] (at most 64 observables).
    pub fn from_dem(dem: &Dem, opts: RelayOptions) -> Result<RelayBp, String> {
        let m = DemMatrices::new(dem)?;
        let mut d = RelayBp::new(m.num_detectors, &m.columns, &m.priors, opts)?;
        d.col_obs = m.observables;
        d.num_observables = m.num_observables;
        Ok(d)
    }

    /// Sets the observables flipped by each column (bit k = observable k).
    pub fn set_column_observables(&mut self, observables: &[u64]) -> Result<(), String> {
        if observables.len() != self.n {
            return Err(format!(
                "{} column observables for {} columns",
                observables.len(),
                self.n
            ));
        }
        self.col_obs = observables.to_vec();
        let top = observables.iter().fold(0, |a, &o| a | o);
        self.num_observables = self.num_observables.max(64 - top.leading_zeros() as usize);
        Ok(())
    }

    pub fn num_checks(&self) -> usize {
        self.m
    }
    pub fn num_columns(&self) -> usize {
        self.n
    }
    pub fn num_observables(&self) -> usize {
        self.num_observables
    }
    /// Whether the last decode converged.
    pub fn converged(&self) -> bool {
        self.converged
    }
    /// Total BP iterations of the last decode (over every run, as `relay-bp` reports).
    pub fn iterations(&self) -> usize {
        self.iterations
    }
    /// Posterior log ratios of the returned decoding.
    pub fn posteriors(&self) -> &[f64] {
        &self.best_posterior
    }
    /// Σ ln((1−p)/p) over the returned decoding if it converged, else `f64::MAX`.
    pub fn decoding_weight(&self) -> f64 {
        self.weight
    }

    /// Decodes a syndrome (one byte per check, 0 or 1) into an error (one byte per column).
    pub fn decode_syndrome(&mut self, syndrome: &[u8]) -> Result<Vec<u8>, String> {
        if syndrome.len() != self.m {
            return Err(format!(
                "syndrome of length {} for {} checks",
                syndrome.len(),
                self.m
            ));
        }
        self.syndrome
            .iter_mut()
            .zip(syndrome)
            .for_each(|(a, &b)| *a = (b != 0) as u8);
        self.relay();
        Ok(self.best.clone())
    }

    fn relay(&mut self) {
        let mut rng = StdRng::seed_from_u64(self.opts.seed);
        let uniform = Uniform::new(self.opts.gamma_interval.0, self.opts.gamma_interval.1);
        // First run: Mem-BP with uniform memory gamma0, posteriors start at the priors.
        self.iteration = 0;
        self.memory.fill(self.opts.gamma0.unwrap_or(0.0));
        self.reset_messages();
        if self.opts.gamma0.is_some() {
            self.posterior.copy_from_slice(&self.log_prior_ratios);
        }
        let mut converged = self.run(self.opts.pre_iter);
        self.keep_result(converged);
        let mut total = self.iteration;
        let (mut num_conv, mut min_weight) = (0, f64::MAX);
        if converged {
            num_conv = 1;
            min_weight = self.weight;
            let done = match self.opts.stopping {
                StoppingCriterion::PreIter => true,
                StoppingCriterion::NConv(k) => num_conv >= k,
                StoppingCriterion::All => false,
            };
            if done {
                return;
            }
        }
        for set in 1..=self.opts.num_sets {
            match &self.opts.explicit_gammas {
                Some(g) => self.memory.copy_from_slice(&g[set % g.len()]),
                None => self
                    .memory
                    .iter_mut()
                    .for_each(|x| *x = uniform.sample(&mut rng)),
            }
            // Relay: keep the posteriors, restart the messages.
            self.iteration = 0;
            self.reset_messages();
            converged = self.run(self.opts.set_max_iter);
            total += self.iteration;
            if converged {
                num_conv += 1;
                let w = self.weight_of(&self.decoding);
                if w < min_weight {
                    min_weight = w;
                    self.keep_result(true);
                }
                if let StoppingCriterion::NConv(k) = self.opts.stopping
                    && num_conv >= k
                {
                    break;
                }
            }
        }
        self.iterations = total;
    }

    fn keep_result(&mut self, converged: bool) {
        self.best.copy_from_slice(&self.decoding);
        self.best_posterior.copy_from_slice(&self.posterior);
        self.converged = converged;
        self.iterations = self.iteration;
        self.weight = if converged {
            self.weight_of(&self.decoding)
        } else {
            f64::MAX
        };
    }

    fn weight_of(&self, decoding: &[u8]) -> f64 {
        let mut w = 0.0;
        for (i, &x) in decoding.iter().enumerate() {
            if x == 1 && self.weights[i].is_finite() {
                w += self.weights[i];
            }
        }
        w
    }

    fn reset_messages(&mut self) {
        self.check_to_bit.fill(0.0);
        for (k, &j) in self.row_col.iter().enumerate() {
            self.bit_to_check[k] = self.log_prior_ratios[j];
        }
    }

    /// Up to `max_iter` iterations; true if the decoding reproduces the syndrome.
    fn run(&mut self, max_iter: usize) -> bool {
        for _ in 0..max_iter {
            self.check_update();
            self.bit_update();
            self.iteration += 1;
            if self.satisfies_syndrome() {
                return true;
            }
        }
        false
    }

    fn alpha(&self) -> f64 {
        let a = match self.opts.alpha {
            Some(0.0) => {
                1.0 - 2f64.powf(-(((self.iteration + 1) as f64) / self.opts.alpha_scaling))
            }
            Some(a) => a,
            None => 1.0,
        };
        if a < 0.0 { 1.0 } else { a }
    }

    fn check_update(&mut self) {
        let alpha = self.alpha();
        for r in 0..self.m {
            let range = self.row_ptr[r]..self.row_ptr[r + 1];
            if range.is_empty() {
                continue;
            }
            let msgs = &self.bit_to_check[range.clone()];
            let mut sign = self.syndrome[r] == 1;
            for x in msgs {
                sign ^= x.is_sign_negative();
            }
            let (min1, min2) = two_smallest(msgs);
            let (out_min, out_second) = (alpha * min1, alpha * min2);
            for k in range {
                let x = self.bit_to_check[k];
                let mut v = if x.abs() == min1 { out_second } else { out_min };
                if sign ^ x.is_sign_negative() {
                    v = -v;
                }
                self.check_to_bit[self.row_to_csc[k]] = v;
            }
        }
    }

    fn bit_update(&mut self) {
        let mem = self.opts.gamma0.is_some();
        for j in 0..self.n {
            let lpr = self.log_prior_ratios[j];
            let mut sum = if mem && lpr != f64::MAX {
                lpr * (1.0 - self.memory[j]) + self.posterior[j] * self.memory[j]
            } else {
                lpr
            };
            let range = self.col_ptr[j]..self.col_ptr[j + 1];
            for e in range.clone() {
                self.bit_to_check[self.col_to_csr[e]] = sum;
                sum += self.check_to_bit[e];
            }
            self.posterior[j] = sum;
            let mut suffix = 0.0;
            for e in range.rev() {
                self.bit_to_check[self.col_to_csr[e]] += suffix;
                suffix += self.check_to_bit[e];
            }
            self.decoding[j] = (sum <= 0.0) as u8;
        }
    }

    fn satisfies_syndrome(&self) -> bool {
        (0..self.m).all(|r| {
            let parity = (self.row_ptr[r]..self.row_ptr[r + 1])
                .fold(0u8, |a, k| a ^ self.decoding[self.row_col[k]]);
            parity == self.syndrome[r]
        })
    }
}

/// The two smallest magnitudes, `f64::MAX` when missing (as `relay-bp`'s
/// `min_two_magnitudes`; equal values give min1 == min2).
fn two_smallest(msgs: &[f64]) -> (f64, f64) {
    let (mut min1, mut min2) = (f64::MAX, f64::MAX);
    for x in msgs {
        let a = x.abs();
        if a < min1 {
            min2 = min1;
            min1 = a;
        } else if a < min2 {
            min2 = a;
        }
    }
    (min1, min2)
}

impl crate::Decoder for RelayBp {
    fn decode(&mut self, detection_events: &[usize]) -> Result<u64, String> {
        let mut syndrome = vec![0u8; self.m];
        for &d in detection_events {
            if d >= self.m {
                return Err(format!(
                    "detection event {d} out of range ({} detectors)",
                    self.m
                ));
            }
            syndrome[d] ^= 1;
        }
        let x = self.decode_syndrome(&syndrome)?;
        Ok((0..self.n)
            .filter(|&j| x[j] == 1)
            .fold(0, |o, j| o ^ self.col_obs[j]))
    }
}

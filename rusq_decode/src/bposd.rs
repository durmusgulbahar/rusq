//! Belief propagation with ordered-statistics post-processing (BP+OSD), a port of the
//! `ldpc` package 2.4 (Roffe et al., `src_cpp/bp.hpp`, `src_cpp/osd.hpp`; MIT licence),
//! for qLDPC codes and any detector error model, hyperedges included.
//!
//! BP is ported operation for operation, so decodings and log-probability ratios equal
//! `ldpc`'s bit for bit. OSD's answer depends only on the column order (the pivots are
//! the first independent columns in that order, and the solution on them is unique),
//! so it is computed with plain dense GF(2) elimination instead of `ldpc`'s sparse LU.
//! Two deliberate differences:
//! - Columns are sorted by log-probability ratio with a stable sort (ties by index).
//!   `ldpc` uses C's `qsort`, which is not stable, so its order of tied columns depends
//!   on the C library.
//! - [`BpOsd::from_dem`] keeps errors with the same detectors but different observables
//!   apart. `ldpc`'s `detector_error_model_to_check_matrices` merges them and keeps the
//!   observables of the last one, so a likelier error's observables can be lost.
//!
//! Not ported yet: the serial-relative and random serial schedules, soft-syndrome BP.

use rusq_stab::Dem;
use rusq_stab::dem::{DemInstruction, MAX_DETECTOR_ID, OBSERVABLE_BIT, SEPARATOR};
use rusq_stab::limits::check_memory;
use std::collections::HashMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BpMethod {
    ProductSum,
    MinimumSum,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BpSchedule {
    /// All checks, then all bits, each iteration (flooding).
    Parallel,
    /// Bit by bit in index order, each bit using the latest messages.
    Serial,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OsdMethod {
    /// Return BP's decoding even when it does not satisfy the syndrome.
    Off,
    /// OSD-0: the solution on the most likely independent columns.
    Osd0,
    /// Also try every pattern on the first `osd_order` non-pivot columns.
    Exhaustive,
    /// Combination sweep: every single non-pivot column, and every pair among the first
    /// `osd_order`.
    CombinationSweep,
}

/// Settings, with the defaults of `ldpc.BpOsdDecoder`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BpOsdOptions {
    /// 0 means the number of columns.
    pub max_iter: usize,
    pub bp_method: BpMethod,
    /// Min-sum scaling factor; 0 means `1 - 2^-iteration`.
    pub ms_scaling_factor: f64,
    pub schedule: BpSchedule,
    pub osd_method: OsdMethod,
    pub osd_order: usize,
}

impl Default for BpOsdOptions {
    fn default() -> BpOsdOptions {
        BpOsdOptions {
            max_iter: 0,
            bp_method: BpMethod::MinimumSum,
            ms_scaling_factor: 1.0,
            schedule: BpSchedule::Parallel,
            osd_method: OsdMethod::Osd0,
            osd_order: 0,
        }
    }
}

/// A BP+OSD decoder for a parity-check matrix with error probabilities per column.
#[derive(Clone, Debug)]
pub struct BpOsd {
    m: usize,
    n: usize,
    opts: BpOsdOptions,
    max_iter: usize,
    priors: Vec<f64>,
    /// Observables flipped by each column (bit k = observable k).
    col_obs: Vec<u64>,
    num_observables: usize,
    // The matrix: edges sorted by (row, column); per column, its edges by row.
    row_start: Vec<usize>,
    edge_row: Vec<usize>,
    edge_col: Vec<usize>,
    col_start: Vec<usize>,
    col_edges: Vec<usize>,
    bit_to_check: Vec<f64>,
    check_to_bit: Vec<f64>,
    initial_llr: Vec<f64>,
    llr: Vec<f64>,
    decoding: Vec<u8>,
    candidate_syndrome: Vec<u8>,
    syndrome: Vec<u8>,
    converged: bool,
    iterations: usize,
    // OSD.
    dense: Vec<Vec<u64>>,
    k: usize,
    candidates: Vec<Vec<usize>>,
}

impl BpOsd {
    /// `columns[j]` lists the checks of column `j` (each at most once), `priors[j]` its
    /// error probability.
    pub fn new(
        num_checks: usize,
        columns: &[Vec<usize>],
        priors: &[f64],
        opts: BpOsdOptions,
    ) -> Result<BpOsd, String> {
        let (m, n) = (num_checks, columns.len());
        if priors.len() != n {
            return Err(
                "Channel probabilities vector must have length equal to the number of bits"
                    .to_string(),
            );
        }
        if opts.osd_order > 0 && opts.osd_method == OsdMethod::Osd0 {
            return Err("osd_order has no effect with osd_method osd0: use osd_cs or osd_e".into());
        }
        // The dense columns, the eliminated ones with their combinations (at most as many
        // again, twice), some vectors per check and column, and the OSD patterns.
        let columns_bytes = 3 * n as u128 * (m.div_ceil(64) as u128 * 8 + 48);
        let patterns = match opts.osd_method {
            OsdMethod::Exhaustive => 1u128 << opts.osd_order.min(100),
            _ => 0,
        };
        check_memory(
            columns_bytes + 32 * m as u128 + 64 * patterns,
            "the BP+OSD decoder",
        )?;
        let mut entries: Vec<(usize, usize)> = Vec::new();
        for (j, rows) in columns.iter().enumerate() {
            let mut sorted = rows.clone();
            sorted.sort_unstable();
            if sorted.windows(2).any(|w| w[0] == w[1]) {
                return Err(format!("column {j} lists a check twice"));
            }
            if let Some(&r) = sorted.last().filter(|&&r| r >= m) {
                return Err(format!(
                    "column {j} has check {r}, but there are {m} checks"
                ));
            }
            entries.extend(sorted.iter().map(|&r| (r, j)));
        }
        entries.sort_unstable();
        let mut row_start = vec![0; m + 1];
        entries.iter().for_each(|&(r, _)| row_start[r + 1] += 1);
        (0..m).for_each(|r| row_start[r + 1] += row_start[r]);
        let edge_row: Vec<usize> = entries.iter().map(|e| e.0).collect();
        let edge_col: Vec<usize> = entries.iter().map(|e| e.1).collect();
        let mut col_start = vec![0; n + 1];
        edge_col.iter().for_each(|&c| col_start[c + 1] += 1);
        (0..n).for_each(|c| col_start[c + 1] += col_start[c]);
        let mut fill = col_start.clone();
        let mut col_edges = vec![0; entries.len()];
        for (e, &c) in edge_col.iter().enumerate() {
            col_edges[fill[c]] = e; // edges come in row order, so each column is sorted
            fill[c] += 1;
        }
        let words = m.div_ceil(64);
        let mut dense = vec![vec![0u64; words]; n];
        for &(r, c) in &entries {
            dense[c][r / 64] ^= 1 << (r % 64);
        }
        let mut d = BpOsd {
            m,
            n,
            opts,
            max_iter: if opts.max_iter == 0 { n } else { opts.max_iter },
            priors: priors.to_vec(),
            col_obs: vec![0; n],
            num_observables: 0,
            row_start,
            edge_row,
            edge_col,
            col_start,
            col_edges,
            bit_to_check: vec![0.0; entries.len()],
            check_to_bit: vec![0.0; entries.len()],
            initial_llr: vec![0.0; n],
            llr: vec![0.0; n],
            decoding: vec![0; n],
            candidate_syndrome: vec![0; m],
            syndrome: vec![0; m],
            converged: false,
            iterations: 0,
            dense,
            k: 0,
            candidates: Vec::new(),
        };
        d.osd_setup();
        Ok(d)
    }

    /// The decoder of a detector error model: one column per distinct pair of
    /// (detectors, observables), the parts of an error XORed together, the probabilities
    /// of merged errors combined as independent (`ldpc`'s conversion, without its
    /// observable loss; see the module notes). At most 64 observables.
    pub fn from_dem(dem: &Dem, opts: BpOsdOptions) -> Result<BpOsd, String> {
        let m = DemMatrices::new(dem)?;
        let mut d = BpOsd::new(m.num_detectors, &m.columns, &m.priors, opts)?;
        d.col_obs = m.observables;
        d.num_observables = m.num_observables;
        Ok(d)
    }

    /// Sets the observables flipped by each column (bit k = observable k), for a decoder
    /// built with [`BpOsd::new`].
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
    /// Error probability of each column.
    pub fn priors(&self) -> &[f64] {
        &self.priors
    }
    /// Checks of column `j`, in increasing order.
    pub fn column(&self, j: usize) -> Vec<usize> {
        self.col_edges[self.col_start[j]..self.col_start[j + 1]]
            .iter()
            .map(|&e| self.edge_row[e])
            .collect()
    }
    /// Observables flipped by column `j` (bit k = observable k).
    pub fn column_observables(&self, j: usize) -> u64 {
        self.col_obs[j]
    }
    /// Log-probability ratios after the last BP run.
    pub fn log_prob_ratios(&self) -> &[f64] {
        &self.llr
    }
    /// Whether the last BP run found a decoding matching the syndrome.
    pub fn converged(&self) -> bool {
        self.converged
    }
    /// BP iterations of the last run.
    pub fn iterations(&self) -> usize {
        self.iterations
    }

    /// BP alone: the decoding after BP (also when it did not converge).
    pub fn bp_decode(&mut self, syndrome: &[u8]) -> Result<&[u8], String> {
        self.set_syndrome(syndrome)?;
        match self.opts.schedule {
            BpSchedule::Parallel => self.bp_parallel(),
            BpSchedule::Serial => self.bp_serial(),
        }
        Ok(&self.decoding)
    }

    /// BP, then OSD if BP did not converge (as `ldpc.BpOsdDecoder.decode`): the
    /// estimated error, one byte (0 or 1) per column.
    pub fn decode_syndrome(&mut self, syndrome: &[u8]) -> Result<Vec<u8>, String> {
        self.set_syndrome(syndrome)?;
        if self.syndrome.iter().all(|&s| s == 0) {
            self.converged = true;
            return Ok(vec![0; self.n]);
        }
        self.bp_decode(syndrome)?;
        if self.converged || self.opts.osd_method == OsdMethod::Off {
            return Ok(self.decoding.clone());
        }
        Ok(self.osd())
    }

    fn set_syndrome(&mut self, syndrome: &[u8]) -> Result<(), String> {
        if syndrome.len() != self.m {
            return Err(format!(
                "The syndrome must have length {}. Not {}.",
                self.m,
                syndrome.len()
            ));
        }
        self.syndrome.copy_from_slice(syndrome);
        Ok(())
    }

    fn row(&self, i: usize) -> std::ops::Range<usize> {
        self.row_start[i]..self.row_start[i + 1]
    }
    fn col(&self, j: usize) -> std::ops::Range<usize> {
        self.col_start[j]..self.col_start[j + 1]
    }

    fn initialise(&mut self) {
        for i in 0..self.n {
            let p = self.priors[i];
            self.initial_llr[i] = ((1.0 - p) / p).ln();
            for k in self.col(i) {
                self.bit_to_check[self.col_edges[k]] = self.initial_llr[i];
            }
        }
    }

    fn alpha(&self, it: usize) -> f64 {
        if self.opts.ms_scaling_factor == 0.0 {
            1.0 - 2f64.powf(-(it as f64))
        } else {
            self.opts.ms_scaling_factor
        }
    }

    /// `ldpc`'s `bp_decode_parallel`.
    fn bp_parallel(&mut self) {
        self.converged = false;
        self.initialise();
        for it in 1..=self.max_iter {
            match self.opts.bp_method {
                BpMethod::ProductSum => {
                    for i in 0..self.m {
                        self.candidate_syndrome[i] = 0;
                        let mut temp = 1.0;
                        for e in self.row(i) {
                            self.check_to_bit[e] = temp;
                            temp *= (self.bit_to_check[e] / 2.0).tanh();
                        }
                        temp = 1.0;
                        let sign = if self.syndrome[i] != 0 { -1.0 } else { 1.0 };
                        for e in self.row(i).rev() {
                            self.check_to_bit[e] *= temp;
                            let x = self.check_to_bit[e];
                            self.check_to_bit[e] = sign * ((1.0 + x) / (1.0 - x)).ln();
                            temp *= (self.bit_to_check[e] / 2.0).tanh();
                        }
                    }
                }
                BpMethod::MinimumSum => {
                    let alpha = self.alpha(it);
                    for i in 0..self.m {
                        self.candidate_syndrome[i] = 0;
                        let mut total_sgn = self.syndrome[i] as i32;
                        let mut temp = f64::MAX;
                        for e in self.row(i) {
                            if self.bit_to_check[e] <= 0.0 {
                                total_sgn += 1;
                            }
                            self.check_to_bit[e] = temp;
                            temp = temp.min(self.bit_to_check[e].abs());
                        }
                        temp = f64::MAX;
                        for e in self.row(i).rev() {
                            let mut sgn = total_sgn;
                            if self.bit_to_check[e] <= 0.0 {
                                sgn += 1;
                            }
                            if temp < self.check_to_bit[e] {
                                self.check_to_bit[e] = temp;
                            }
                            let sign = if sgn % 2 == 0 { 1.0 } else { -1.0 };
                            self.check_to_bit[e] *= sign * alpha;
                            temp = temp.min(self.bit_to_check[e].abs());
                        }
                    }
                }
            }
            for i in 0..self.n {
                let mut temp = self.initial_llr[i];
                for k in self.col(i) {
                    let e = self.col_edges[k];
                    self.bit_to_check[e] = temp;
                    temp += self.check_to_bit[e];
                }
                self.llr[i] = temp;
                if temp <= 0.0 {
                    self.decoding[i] = 1;
                    for k in self.col(i) {
                        self.candidate_syndrome[self.edge_row[self.col_edges[k]]] ^= 1;
                    }
                } else {
                    self.decoding[i] = 0;
                }
            }
            self.iterations = it;
            if self.candidate_syndrome == self.syndrome {
                self.converged = true;
                return;
            }
            for i in 0..self.n {
                let mut temp = 0.0;
                for k in self.col(i).rev() {
                    let e = self.col_edges[k];
                    self.bit_to_check[e] += temp;
                    temp += self.check_to_bit[e];
                }
            }
        }
    }

    /// `ldpc`'s `bp_decode_serial` with the schedule 0, 1, ..., n-1.
    fn bp_serial(&mut self) {
        self.converged = false;
        self.initialise();
        for it in 1..=self.max_iter {
            let alpha = self.alpha(it);
            for bit in 0..self.n {
                let p = self.priors[bit];
                self.llr[bit] = ((1.0 - p) / p).ln();
                for k in self.col(bit) {
                    let e = self.col_edges[k];
                    let check = self.edge_row[e];
                    match self.opts.bp_method {
                        BpMethod::ProductSum => {
                            let mut msg = 1.0;
                            for g in self.row(check) {
                                if g != e {
                                    msg *= (self.bit_to_check[g] / 2.0).tanh();
                                }
                            }
                            let sign = if self.syndrome[check] != 0 { -1.0 } else { 1.0 };
                            self.check_to_bit[e] = sign * ((1.0 + msg) / (1.0 - msg)).ln();
                        }
                        BpMethod::MinimumSum => {
                            let mut sgn = self.syndrome[check] as i32;
                            let mut temp = f64::MAX;
                            for g in self.row(check) {
                                if g != e {
                                    temp = temp.min(self.bit_to_check[g].abs());
                                    if self.bit_to_check[g] <= 0.0 {
                                        sgn += 1;
                                    }
                                }
                            }
                            let sign = if sgn % 2 == 0 { 1.0 } else { -1.0 };
                            self.check_to_bit[e] = alpha * sign * temp;
                        }
                    }
                    self.bit_to_check[e] = self.llr[bit];
                    self.llr[bit] += self.check_to_bit[e];
                }
                self.decoding[bit] = (self.llr[bit] <= 0.0) as u8;
                let mut temp = 0.0;
                for k in self.col(bit).rev() {
                    let e = self.col_edges[k];
                    self.bit_to_check[e] += temp;
                    temp += self.check_to_bit[e];
                }
            }
            self.candidate_syndrome.fill(0);
            for e in 0..self.edge_row.len() {
                self.candidate_syndrome[self.edge_row[e]] ^= self.decoding[self.edge_col[e]];
            }
            self.iterations = it;
            if self.candidate_syndrome == self.syndrome {
                self.converged = true;
                return;
            }
        }
    }

    /// `ldpc`'s `osd_setup`: k and the candidate patterns over the non-pivot columns.
    fn osd_setup(&mut self) {
        self.candidates.clear();
        if self.opts.osd_method == OsdMethod::Off {
            return;
        }
        let order: Vec<usize> = (0..self.n).collect();
        self.k = self.n - Elimination::new(&self.dense, &order, self.m).pivots.len();
        let w = self.opts.osd_order;
        if self.opts.osd_method == OsdMethod::Osd0 || w == 0 {
            return;
        }
        match self.opts.osd_method {
            OsdMethod::Exhaustive => {
                for i in 1..1usize << w {
                    // Bit b of i sets non-pivot column b (b < k).
                    self.candidates
                        .push((0..w.min(self.k)).filter(|&b| i >> b & 1 == 1).collect());
                }
            }
            OsdMethod::CombinationSweep => {
                for i in 0..self.k {
                    self.candidates.push(vec![i]);
                }
                // ldpc writes past the end of its patterns when osd_order > k; stop at k.
                let w = w.min(self.k);
                for i in 0..w {
                    for j in i + 1..w {
                        self.candidates.push(vec![i, j]);
                    }
                }
            }
            _ => {}
        }
    }

    /// `ldpc`'s `OsdDecoder::decode`, given BP's log-probability ratios.
    fn osd(&self) -> Vec<u8> {
        let mut order: Vec<usize> = (0..self.n).collect();
        order.sort_by(|&a, &b| self.llr[a].total_cmp(&self.llr[b]));
        let elim = Elimination::new(&self.dense, &order, self.m);
        let syndrome = pack(&self.syndrome, self.m.div_ceil(64));
        let osd0 = elim.solve_slots(&syndrome);
        let mut best = vec![0u8; self.n];
        if self.opts.osd_order == 0 || self.candidates.is_empty() {
            elim.columns(&osd0).into_iter().for_each(|c| best[c] = 1);
            return best;
        }
        // A candidate sets some non-pivot columns; the pivots then solve
        // syndrome + those columns. By linearity that is osd0 XOR each column's own
        // representation, which the elimination found when the column reduced to zero.
        let mut is_pivot = vec![false; self.n];
        elim.pivots.iter().for_each(|&c| is_pivot[c] = true);
        let non_pivots: Vec<usize> = order.iter().copied().filter(|&c| !is_pivot[c]).collect();
        let reps: Vec<Vec<u64>> = non_pivots
            .iter()
            .map(|&c| {
                elim.reps
                    .get(&c)
                    .cloned()
                    .unwrap_or_else(|| elim.solve_slots(&self.dense[c]))
            })
            .collect();
        // ldpc's weight: sum of ln(1/p) over the ones, in column order.
        let weight = |columns: &mut Vec<usize>| -> f64 {
            columns.sort_unstable();
            columns.iter().map(|&i| (1.0 / self.priors[i]).ln()).sum()
        };
        let mut min_weight = weight(&mut elim.columns(&osd0));
        let mut best_choice: Option<(Vec<u64>, &[usize])> = None;
        for cand in &self.candidates {
            let mut slots = osd0.clone();
            for &i in cand {
                slots.iter_mut().zip(&reps[i]).for_each(|(a, b)| *a ^= b);
            }
            let mut columns = elim.columns(&slots);
            columns.extend(cand.iter().map(|&i| non_pivots[i]));
            let w = weight(&mut columns);
            if w < min_weight {
                min_weight = w;
                best_choice = Some((slots, cand));
            }
        }
        match best_choice {
            None => elim.columns(&osd0).into_iter().for_each(|c| best[c] = 1),
            Some((slots, cand)) => {
                elim.columns(&slots).into_iter().for_each(|c| best[c] = 1);
                cand.iter().for_each(|&i| best[non_pivots[i]] = 1);
            }
        }
        best
    }
}

/// A detector error model as a check matrix: one column per distinct
/// (detectors, observables) pair, whose prior combines its errors
/// (p ← p(1−q) + q(1−p)). Errors with the same detectors but different observables stay
/// apart. Shared by [`BpOsd`] and [`crate::RelayBp`].
#[derive(Clone, Debug, PartialEq)]
pub struct DemMatrices {
    pub num_detectors: usize,
    pub num_observables: usize,
    /// The detectors of each column, ascending.
    pub columns: Vec<Vec<usize>>,
    /// The observables of each column (bit k = observable k).
    pub observables: Vec<u64>,
    pub priors: Vec<f64>,
}

impl DemMatrices {
    pub fn new(dem: &Dem) -> Result<DemMatrices, String> {
        let mut ids: HashMap<(Vec<usize>, u64), usize> = HashMap::new();
        let mut columns: Vec<Vec<usize>> = Vec::new();
        let mut observables: Vec<u64> = Vec::new();
        let mut priors: Vec<f64> = Vec::new();
        let (mut shift, mut num_detectors, mut num_observables) = (0u64, 0u64, 0u64);
        // `repeat` blocks are expanded in order, as Stim's `flattened` does.
        let flat;
        let dem = if dem.has_repeats() {
            flat = dem.flattened()?;
            &flat
        } else {
            dem
        };
        let too_large = || "a shifted detector index is past the largest, 2^63 - 1".to_string();
        let shifted = |t: u64, shift: u64| {
            t.checked_add(shift)
                .filter(|&d| d <= MAX_DETECTOR_ID)
                .ok_or_else(too_large)
        };
        for inst in &dem.instructions {
            match inst {
                DemInstruction::Error {
                    probability: p,
                    targets,
                    ..
                } => {
                    let mut dets: Vec<usize> = Vec::new();
                    let mut obs = 0u64;
                    for &t in targets {
                        if t == SEPARATOR {
                            continue;
                        } else if t & OBSERVABLE_BIT != 0 {
                            let k = t & !OBSERVABLE_BIT;
                            if k >= 64 {
                                return Err(format!("observable {k}: at most 64 are supported"));
                            }
                            obs ^= 1 << k;
                            num_observables = num_observables.max(k + 1);
                        } else {
                            let d = shifted(t, shift)?;
                            dets.push(d as usize);
                            num_detectors = num_detectors.max(d + 1);
                        }
                    }
                    // XOR of the parts: detectors appearing an even number of times cancel.
                    dets.sort_unstable();
                    let mut xored: Vec<usize> = Vec::new();
                    for d in dets {
                        if xored.last() == Some(&d) {
                            xored.pop();
                        } else {
                            xored.push(d);
                        }
                    }
                    let id = *ids.entry((xored.clone(), obs)).or_insert_with(|| {
                        columns.push(xored);
                        observables.push(obs);
                        priors.push(0.0);
                        columns.len() - 1
                    });
                    priors[id] = priors[id] * (1.0 - p) + p * (1.0 - priors[id]);
                }
                DemInstruction::Detector { target, .. } => {
                    num_detectors = num_detectors.max(shifted(*target, shift)? + 1);
                }
                DemInstruction::LogicalObservable { target, .. } => {
                    num_observables = num_observables.max((target & !OBSERVABLE_BIT) + 1);
                }
                DemInstruction::ShiftDetectors { shift: s, .. } => {
                    shift = shift.checked_add(*s).ok_or_else(too_large)?;
                }
                DemInstruction::Repeat { .. } => unreachable!("flattened above"),
            }
        }
        if num_observables > 64 {
            return Err(format!(
                "{num_observables} observables: at most 64 are supported"
            ));
        }
        Ok(DemMatrices {
            num_detectors: num_detectors as usize,
            num_observables: num_observables as usize,
            columns,
            observables,
            priors,
        })
    }
}

fn pack(bits: &[u8], words: usize) -> Vec<u64> {
    let mut v = vec![0u64; words];
    for (i, &b) in bits.iter().enumerate() {
        v[i / 64] |= (b as u64 & 1) << (i % 64);
    }
    v
}

/// Gaussian elimination over GF(2) taking columns in a given order: the pivots are the
/// first columns independent of the earlier ones.
struct Elimination {
    /// Pivot columns, in the order they were found.
    pivots: Vec<usize>,
    /// Reduced pivot vectors: each is zero at the leading bits of the earlier ones.
    vecs: Vec<Vec<u64>>,
    lead: Vec<usize>,
    /// `vecs[s]` as a sum of pivot columns (bit t = pivot t).
    comb: Vec<Vec<u64>>,
    /// Columns that reduced to zero, as sums of pivot columns.
    reps: HashMap<usize, Vec<u64>>,
}

impl Elimination {
    fn new(dense: &[Vec<u64>], order: &[usize], m: usize) -> Elimination {
        let words = m.div_ceil(64);
        let cwords = m.min(dense.len()).div_ceil(64).max(1);
        let mut e = Elimination {
            pivots: Vec::new(),
            vecs: Vec::new(),
            lead: Vec::new(),
            comb: Vec::new(),
            reps: HashMap::new(),
        };
        for &c in order {
            if e.pivots.len() == m {
                break;
            }
            let mut v = dense[c].clone();
            let mut comb = vec![0u64; cwords];
            for s in 0..e.vecs.len() {
                let b = e.lead[s];
                if v[b / 64] >> (b % 64) & 1 == 1 {
                    v.iter_mut().zip(&e.vecs[s]).for_each(|(a, x)| *a ^= x);
                    comb.iter_mut().zip(&e.comb[s]).for_each(|(a, x)| *a ^= x);
                }
            }
            let Some(w) = (0..words).find(|&w| v[w] != 0) else {
                e.reps.insert(c, comb);
                continue;
            };
            let slot = e.pivots.len();
            comb[slot / 64] ^= 1 << (slot % 64);
            e.lead.push(w * 64 + v[w].trailing_zeros() as usize);
            e.vecs.push(v);
            e.comb.push(comb);
            e.pivots.push(c);
        }
        e
    }

    /// The pivots summing to `y`, as a bitset over pivot slots (the part of `y` outside
    /// their span is ignored).
    fn solve_slots(&self, y: &[u64]) -> Vec<u64> {
        let mut v = y.to_vec();
        let mut x = vec![0u64; self.comb.first().map_or(1, |c| c.len())];
        for s in 0..self.vecs.len() {
            let b = self.lead[s];
            if v[b / 64] >> (b % 64) & 1 == 1 {
                v.iter_mut().zip(&self.vecs[s]).for_each(|(a, t)| *a ^= t);
                x.iter_mut().zip(&self.comb[s]).for_each(|(a, t)| *a ^= t);
            }
        }
        x
    }

    /// The pivot columns of a slot bitset.
    fn columns(&self, slots: &[u64]) -> Vec<usize> {
        let mut out = Vec::new();
        for (w, &word) in slots.iter().enumerate() {
            let mut bits = word;
            while bits != 0 {
                out.push(self.pivots[w * 64 + bits.trailing_zeros() as usize]);
                bits &= bits - 1;
            }
        }
        out
    }
}

impl crate::Decoder for BpOsd {
    /// Predicted observable flips: those of the columns in the estimated error.
    fn decode(&mut self, detection_events: &[usize]) -> Result<u64, String> {
        let mut syndrome = vec![0u8; self.m];
        for &d in detection_events {
            if d >= self.m {
                return Err(format!(
                    "detection event {d}, but there are {} detectors",
                    self.m
                ));
            }
            syndrome[d] ^= 1;
        }
        let error = self.decode_syndrome(&syndrome)?;
        Ok((0..self.n)
            .filter(|&j| error[j] == 1)
            .fold(0, |acc, j| acc ^ self.col_obs[j]))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Decoder;
    use rusq_stab::DemInstruction::{Detector, Error, ShiftDetectors};

    fn err(p: f64, targets: &[u64]) -> DemInstruction {
        Error {
            probability: p,
            targets: targets.to_vec(),
            tag: String::new(),
        }
    }

    #[test]
    fn dem_conversion_xors_parts_merges_and_keeps_observables_apart() {
        let l0 = OBSERVABLE_BIT;
        let dem = Dem {
            instructions: vec![
                err(0.1, &[0, 1, SEPARATOR, 1, 2, l0]), // parts XOR to D0 D2 L0
                err(0.2, &[0, 2, l0]),                  // same column: merged
                err(0.3, &[0, 2]),                      // same detectors, no observable: apart
                ShiftDetectors {
                    coords: vec![],
                    shift: 5,
                    tag: String::new(),
                },
                err(0.05, &[1]), // D6
                Detector {
                    coords: vec![],
                    target: 3, // D8
                    tag: String::new(),
                },
            ],
        };
        let d = BpOsd::from_dem(&dem, BpOsdOptions::default()).unwrap();
        assert_eq!(
            (d.num_checks(), d.num_columns(), d.num_observables()),
            (9, 3, 1)
        );
        assert_eq!((d.column(0), d.column_observables(0)), (vec![0, 2], 1));
        assert_eq!((d.column(1), d.column_observables(1)), (vec![0, 2], 0));
        assert_eq!((d.column(2), d.column_observables(2)), (vec![6], 0));
        let merged = 0.1 * (1.0 - 0.2) + 0.2 * (1.0 - 0.1);
        assert_eq!(d.priors(), &[merged, 0.3, 0.05]);
        // D0 D2: the observable-free error (0.3) is likelier than the merged one (0.26).
        let mut d = d;
        assert_eq!(d.decode(&[0, 2]).unwrap(), 0);
        assert_eq!(d.decode(&[]).unwrap(), 0);
        assert!(d.decode(&[9]).is_err());
    }

    #[test]
    fn bad_inputs_are_rejected() {
        let o = BpOsdOptions::default();
        assert!(BpOsd::new(2, &[vec![0, 0]], &[0.1], o).is_err());
        assert!(BpOsd::new(2, &[vec![2]], &[0.1], o).is_err());
        assert!(BpOsd::new(2, &[vec![1]], &[0.1, 0.2], o).is_err());
        let mut d = BpOsd::new(2, &[vec![0, 1]], &[0.1], o).unwrap();
        assert!(d.decode_syndrome(&[1]).is_err());
        assert!(d.set_column_observables(&[1, 2]).is_err());
    }
}

//! Pauli frame simulator: samples detection events and observable flips.
//!
//! Same model as Stim's `FrameSimulator`. Each shot carries a Pauli frame, the
//! difference between the noisy run and a noiseless reference run. Measurement
//! results are stored as flips relative to that reference. Detection events are
//! deviations from the noiseless detector values, so no reference sample is needed.
//!
//! Layout: one bit per shot. Row `q` of `x`/`z` holds the X/Z frame component of
//! qubit `q` for every shot of the batch, `words` u64s per row.
//!
//! Frame randomization ("gauge" randomization): after a collapse, the measured
//! Pauli stabilizes the state, so applying it changes nothing physically. Applying
//! it at random makes later non-deterministic measurements come out random, as
//! they should. Turning it off (`randomize = false`) makes runs deterministic,
//! which the tests use to compare with Stim bit for bit.
//!
//! Leakage (not in Stim or Aer): a qubit can leave the qubit subspace. It is written
//! with Stim's tagged no-op noise, so circuits stay valid Stim (Stim, and Rusq's DEM,
//! ignore it): `I_ERROR[LEAK](p) q...` leaks each qubit with probability `p`, and
//! `I_ERROR[SEEP](p) q...` returns each leaked qubit with probability `p`, in a fully
//! mixed state (a uniformly random Pauli frame). While a qubit is leaked:
//! - measuring it gives a uniformly random result (also in MPP/MXX/... products);
//! - a two-qubit gate with it fully depolarizes its partner (uniformly random frame);
//! - resets (R/RX/RY and the reset of MR/MRX/MRY) return it, reset as usual;
//! - its frame is meaningless; one-qubit gates and noise on it change nothing that is
//!   later observed. Leakage does not move between qubits.
//!
//! One extra row per qubit (`leak`) holds the leaked flag of every shot, allocated at
//! the first leakage instruction: circuits without leakage cost nothing more and draw
//! the same random numbers as before.

// Word loops index several rows of the same buffers at once; iterators would obscure that.
#![allow(clippy::needless_range_loop)]

use crate::circuit::{Circuit, Instruction, Item, Stats, Target};
use crate::gates::{Gate, frame_matrix};
use crate::limits::{MAX_WORK, check_memory, check_work};
use crate::rng::Rng;

/// Shots simulated together in one pass over the circuit.
pub const BATCH_SHOTS: usize = 1024;

pub struct FrameSim {
    pub num_qubits: usize,
    /// Shots in this batch (bits beyond it in the last word are unused).
    pub shots: usize,
    words: usize,
    x: Vec<u64>,
    z: Vec<u64>,
    /// Ring buffer of measurement result flips, `cap` rows.
    rec: Vec<u64>,
    rec_cap: usize,
    rec_count: u64,
    dets: Vec<u64>,
    det_count: usize,
    obs: Vec<u64>,
    /// Per shot: whether an error of the current E / ELSE_CORRELATED_ERROR chain happened.
    chain: Vec<u64>,
    /// Leaked flags, one row per qubit like `x`/`z`; empty until the first leakage.
    leak: Vec<u64>,
    /// Reused buffer of noise hits (trial indices).
    hits: Vec<usize>,
    rng: Rng,
    randomize: bool,
}

impl FrameSim {
    /// `keep_measurements` is how many of the latest measurement results stay
    /// readable (at least the circuit's `max_lookback`). Allocates what the sizes ask
    /// for, unchecked: see [`FrameSim::for_circuit`] for circuits from outside.
    pub fn new(
        num_qubits: usize,
        shots: usize,
        keep_measurements: usize,
        num_detectors: usize,
        num_observables: usize,
        rng: Rng,
        randomize: bool,
    ) -> FrameSim {
        let words = shots.div_ceil(64);
        let rec_cap = keep_measurements.max(1);
        let mut sim = FrameSim {
            num_qubits,
            shots,
            words,
            x: vec![0; num_qubits * words],
            z: vec![0; num_qubits * words],
            rec: vec![0; rec_cap * words],
            rec_cap,
            rec_count: 0,
            dets: vec![0; num_detectors * words],
            det_count: 0,
            obs: vec![0; num_observables * words],
            chain: vec![0; words],
            leak: Vec::new(),
            hits: Vec::new(),
            rng,
            randomize,
        };
        if randomize {
            for w in 0..sim.z.len() {
                sim.z[w] = sim.rng.next_u64();
            }
        }
        sim
    }

    /// A simulator sized for `circuit`, keeping only the measurements detectors need.
    /// Fails if it would take more than [`limits::max_memory`](crate::limits::max_memory).
    pub fn for_circuit(circuit: &Circuit, shots: usize, rng: Rng) -> Result<FrameSim, String> {
        let s = circuit.stats();
        check_memory(
            frame_bytes(&s, shots, s.max_lookback),
            "the frame simulator",
        )?;
        Ok(FrameSim::new(
            s.num_qubits as usize,
            shots,
            s.max_lookback as usize,
            s.num_detectors as usize,
            s.num_observables as usize,
            rng,
            true,
        ))
    }

    // ------------------------------------------------------------ frame access

    pub fn frame(&self, shot: usize, q: usize) -> (bool, bool) {
        let (w, b) = (q * self.words + shot / 64, shot % 64);
        ((self.x[w] >> b) & 1 == 1, (self.z[w] >> b) & 1 == 1)
    }

    pub fn set_frame(&mut self, shot: usize, q: usize, x: bool, z: bool) {
        let (w, b) = (q * self.words + shot / 64, shot % 64);
        self.x[w] = (self.x[w] & !(1 << b)) | ((x as u64) << b);
        self.z[w] = (self.z[w] & !(1 << b)) | ((z as u64) << b);
    }

    /// Flip of measurement `k` (counted from the start) in `shot`; it must still be kept.
    pub fn measurement(&self, k: u64, shot: usize) -> bool {
        assert!(
            k < self.rec_count && self.rec_count - k <= self.rec_cap as u64,
            "measurement {k} not kept"
        );
        let row = (k % self.rec_cap as u64) as usize;
        (self.rec[row * self.words + shot / 64] >> (shot % 64)) & 1 == 1
    }

    /// Measurement `k` for every shot, one bit per shot (64 shots per word).
    /// Bits past the last shot in the final word are unspecified.
    pub fn measurement_row(&self, k: u64) -> &[u64] {
        assert!(
            k < self.rec_count && self.rec_count - k <= self.rec_cap as u64,
            "measurement {k} not kept"
        );
        let row = (k % self.rec_cap as u64) as usize;
        &self.rec[row * self.words..(row + 1) * self.words]
    }

    /// Whether qubit `q` is leaked in `shot`.
    pub fn leaked(&self, shot: usize, q: usize) -> bool {
        !self.leak.is_empty() && (self.leak[q * self.words + shot / 64] >> (shot % 64)) & 1 == 1
    }

    /// Number of shots in which qubit `q` is leaked.
    pub fn leaked_count(&self, q: usize) -> u64 {
        if self.leak.is_empty() {
            return 0;
        }
        self.leak[self.row(q)]
            .iter()
            .map(|w| w.count_ones() as u64)
            .sum()
    }

    pub fn num_measurements(&self) -> u64 {
        self.rec_count
    }

    pub fn detector(&self, k: usize, shot: usize) -> bool {
        (self.dets[k * self.words + shot / 64] >> (shot % 64)) & 1 == 1
    }

    pub fn observable(&self, k: usize, shot: usize) -> bool {
        (self.obs[k * self.words + shot / 64] >> (shot % 64)) & 1 == 1
    }

    /// Detection events as rows of words, one row per detector.
    pub fn detector_rows(&self) -> &[u64] {
        &self.dets[..self.det_count * self.words]
    }

    pub fn observable_rows(&self) -> &[u64] {
        &self.obs
    }

    // ------------------------------------------------------------ running

    /// Runs the whole circuit. Fails on problems `Circuit::check` reports
    /// (Stim fails on the same circuits while sampling).
    pub fn run(&mut self, circuit: &Circuit) -> Result<(), String> {
        check_runnable(circuit)?;
        let s = circuit.stats();
        if s.num_qubits as usize > self.num_qubits
            || s.max_lookback as usize > self.rec_cap
            || s.num_observables as usize * self.words > self.obs.len()
            || s.num_detectors as usize * self.words > self.dets.len() - self.det_count * self.words
        {
            return Err("simulator is too small for this circuit".to_string());
        }
        self.run_items(circuit);
        Ok(())
    }

    fn run_items(&mut self, circuit: &Circuit) {
        for item in circuit.items() {
            match item {
                Item::Instruction(inst) => self.apply(&inst),
                Item::Repeat { count, body, .. } => {
                    for _ in 0..count {
                        self.run_items(body);
                    }
                }
            }
        }
    }

    fn row(&self, q: usize) -> std::ops::Range<usize> {
        q * self.words..(q + 1) * self.words
    }

    fn random_row(&mut self) -> Vec<u64> {
        (0..self.words).map(|_| self.rng.next_u64()).collect()
    }

    fn apply(&mut self, inst: &Instruction<'_>) {
        use Gate::*;
        let t = inst.targets;
        let p = inst.args.first().copied().unwrap_or(0.0);
        match inst.gate {
            IError if leakage(inst) == Some(Leakage::Leak) => {
                if self.leak.is_empty() {
                    self.leak = vec![0; self.num_qubits * self.words];
                }
                let shots = self.shots;
                let mut hits = Vec::new();
                self.rng.for_each_hit(p, t.len() * shots, |k| hits.push(k));
                for k in hits {
                    let (q, s) = (t[k / shots].value() as usize, k % shots);
                    self.leak[q * self.words + s / 64] |= 1 << (s % 64);
                }
            }
            IError if leakage(inst) == Some(Leakage::Seep) => {
                // Only leaked qubits can seep: one draw per leaked qubit and shot.
                if self.leak.is_empty() {
                    return;
                }
                for target in t {
                    let q = target.value() as usize;
                    for w in 0..self.words {
                        let mut m = self.leak[q * self.words + w];
                        while m != 0 {
                            let bit = m.trailing_zeros() as usize;
                            m &= m - 1;
                            if self.rng.next_f64() < p {
                                self.leak[q * self.words + w] &= !(1 << bit);
                                let r = self.rng.next_u64();
                                self.set_frame(w * 64 + bit, q, r & 1 == 1, r & 2 == 2);
                            }
                        }
                    }
                }
            }
            // No effect on frames.
            Tick | QubitCoords | ShiftCoords | I | X | Y | Z | Ii | IError | IiError => {}

            Detector => {
                let base = self.det_count * self.words;
                self.dets[base..base + self.words].fill(0);
                for target in t {
                    let r = self.lookback_start(target.value() as u64);
                    for w in 0..self.words {
                        self.dets[base + w] ^= self.rec[r + w];
                    }
                }
                self.det_count += 1;
            }
            ObservableInclude => {
                let k = inst.args[0] as usize;
                for &target in t {
                    let row = if target.is_record() {
                        self.lookback(target.value() as u64).to_vec()
                    } else {
                        self.anticommutation(&[target])
                    };
                    for w in 0..self.words {
                        self.obs[k * self.words + w] ^= row[w];
                    }
                }
            }

            M | Mx | My | Mr | Mrx | Mry => {
                for &target in t {
                    let q = target.value() as usize;
                    let r = self.row(q).start;
                    let out = self.begin_result();
                    let rec = &mut self.rec[out..out + self.words];
                    let (x, z) = (&self.x[r..r + self.words], &self.z[r..r + self.words]);
                    match inst.gate {
                        M | Mr => rec.copy_from_slice(x),
                        Mx | Mrx => rec.copy_from_slice(z),
                        _ => rec
                            .iter_mut()
                            .zip(x.iter().zip(z))
                            .for_each(|(o, (a, b))| *o = a ^ b),
                    }
                    self.randomize_leaked(&[q], out);
                    self.finish_result(out, p);
                    match inst.gate {
                        M => self.randomize_component(q, false, true),
                        Mx => self.randomize_component(q, true, false),
                        My => self.randomize_component(q, true, true),
                        Mr => self.reset(q, Gate::R),
                        Mrx => self.reset(q, Gate::Rx),
                        _ => self.reset(q, Gate::Ry),
                    }
                }
            }
            R | Rx | Ry => {
                for &target in t {
                    self.reset(target.value() as usize, inst.gate);
                }
            }

            Mpp | Mxx | Myy | Mzz => {
                for product in pauli_products(inst.gate, t) {
                    let result = self.anticommutation(&product);
                    let qubits: Vec<usize> = product
                        .iter()
                        .filter(|t| !t.is_combiner())
                        .map(|t| t.value() as usize)
                        .collect();
                    let out = self.begin_result();
                    self.rec[out..out + self.words].copy_from_slice(&result);
                    self.randomize_leaked(&qubits, out);
                    self.finish_result(out, p);
                    if self.randomize {
                        let r = self.random_row();
                        self.xor_pauli(&product, &r);
                    }
                }
            }
            Spp | SppDag => {
                for product in pauli_products(inst.gate, t) {
                    let c = self.anticommutation(&product);
                    self.xor_pauli(&product, &c);
                }
            }
            Mpad => {
                for _ in t {
                    self.push_result(vec![0; self.words], p);
                }
            }

            XError | YError | ZError | Depolarize1 | PauliChannel1 => {
                // Disjoint Pauli probabilities [px, py, pz].
                let probs = match inst.gate {
                    XError => [p, 0.0, 0.0],
                    YError => [0.0, p, 0.0],
                    ZError => [0.0, 0.0, p],
                    Depolarize1 => [p / 3.0; 3],
                    _ => [inst.args[0], inst.args[1], inst.args[2]],
                };
                self.pauli_channel(t, 1, &probs);
            }
            Depolarize2 | PauliChannel2 => {
                let probs: Vec<f64> = if inst.gate == Depolarize2 {
                    vec![p / 15.0; 15]
                } else {
                    inst.args.to_vec()
                };
                self.pauli_channel(t, 2, &probs);
            }
            CorrelatedError | ElseCorrelatedError => {
                if inst.gate == CorrelatedError {
                    self.chain.iter_mut().for_each(|w| *w = 0);
                }
                let mut hits = vec![0u64; self.words];
                self.rng
                    .for_each_hit(p, self.shots, |s| hits[s / 64] |= 1 << (s % 64));
                for w in 0..self.words {
                    hits[w] &= !self.chain[w];
                    self.chain[w] |= hits[w];
                }
                self.xor_pauli(t, &hits);
            }
            HeraldedErase | HeraldedPauliChannel1 => {
                // Disjoint probabilities of [herald+I, herald+X, herald+Y, herald+Z].
                let probs = if inst.gate == HeraldedErase {
                    [p / 4.0; 4]
                } else {
                    [inst.args[0], inst.args[1], inst.args[2], inst.args[3]]
                };
                let total: f64 = probs.iter().sum();
                let first = self.rec_count;
                for _ in t {
                    self.push_result(vec![0; self.words], 0.0);
                }
                let shots = self.shots;
                let mut hits = Vec::new();
                self.rng
                    .for_each_hit(total, t.len() * shots, |k| hits.push(k));
                for k in hits {
                    let (ti, s) = (k / shots, k % shots);
                    let pauli = choose(&probs, self.rng.next_f64() * total);
                    self.flip(t[ti].value() as usize, s, pauli);
                    if t.len() - ti > self.rec_cap {
                        continue; // This herald is already outside the kept records.
                    }
                    let row = ((first + ti as u64) % self.rec_cap as u64) as usize;
                    self.rec[row * self.words + s / 64] |= 1 << (s % 64);
                }
            }

            Cx | Cy | Cz | Xcz | Ycz if t.iter().any(|t| t.is_bit()) => {
                for pair in t.chunks(2) {
                    self.controlled_pair(inst.gate, pair[0], pair[1]);
                }
            }

            Repeat => unreachable!("REPEAT is an item, not an instruction"),

            g => {
                let m = frame_matrix(g).expect("every remaining gate is unitary");
                if g.has(crate::gates::TARGETS_PAIRS) {
                    for pair in t.chunks(2) {
                        self.apply_matrix2(&m, pair[0].value() as usize, pair[1].value() as usize);
                    }
                } else {
                    for &target in t {
                        self.apply_matrix1(&m, target.value() as usize);
                    }
                }
            }
        }
    }

    /// One-qubit gate on the frames of qubit `q`. Branch-free word loops over the row,
    /// which the compiler vectorizes (NEON on aarch64, SSE/AVX2 on x86_64).
    fn apply_matrix1(&mut self, m: &[u8; 4], q: usize) {
        let r = self.row(q);
        let (x, z) = (&mut self.x[r.clone()], &mut self.z[r]);
        match (m[0], m[1]) {
            (0b01, 0b10) => {}                    // identity on frames (Paulis)
            (0b10, 0b01) => x.swap_with_slice(z), // H-like: X <-> Z
            (0b11, 0b10) => x.iter_mut().zip(z.iter()).for_each(|(a, b)| *a ^= b), // S-like
            (0b01, 0b11) => z.iter_mut().zip(x.iter()).for_each(|(b, a)| *b ^= a), // SQRT_X-like
            _ => {
                let mask = |row: u8, i: u8| 0u64.wrapping_sub((row >> i & 1) as u64);
                let [mxx, mxz, mzx, mzz] =
                    [mask(m[0], 0), mask(m[0], 1), mask(m[1], 0), mask(m[1], 1)];
                for (a, b) in x.iter_mut().zip(z.iter_mut()) {
                    let (ix, iz) = (*a, *b);
                    *a = (ix & mxx) ^ (iz & mxz);
                    *b = (ix & mzx) ^ (iz & mzz);
                }
            }
        }
    }

    /// Two-qubit gate on the frames of qubits `a` and `b` (distinct).
    fn apply_matrix2(&mut self, m: &[u8; 4], a: usize, b: usize) {
        let words = self.words;
        let (xa, xb) = two_rows(&mut self.x, a, b, words);
        let (za, zb) = two_rows(&mut self.z, a, b, words);
        // Rows of `m` for CX ([x0, z0, x1, z1] inputs) and CZ.
        const CX: [u8; 4] = [0b0001, 0b1010, 0b0101, 0b1000];
        const CZ: [u8; 4] = [0b0001, 0b0110, 0b0100, 0b1001];
        if *m == CX {
            xb.iter_mut().zip(xa.iter()).for_each(|(t, c)| *t ^= c);
            za.iter_mut().zip(zb.iter()).for_each(|(c, t)| *c ^= t);
        } else if *m == CZ {
            za.iter_mut().zip(xb.iter()).for_each(|(c, t)| *c ^= t);
            zb.iter_mut().zip(xa.iter()).for_each(|(t, c)| *t ^= c);
        } else {
            let mask = |row: u8, i: u8| 0u64.wrapping_sub((row >> i & 1) as u64);
            let mm: [[u64; 4]; 4] =
                std::array::from_fn(|j| std::array::from_fn(|i| mask(m[j], i as u8)));
            for w in 0..words {
                let i = [xa[w], za[w], xb[w], zb[w]];
                let o = |j: usize| {
                    (i[0] & mm[j][0]) ^ (i[1] & mm[j][1]) ^ (i[2] & mm[j][2]) ^ (i[3] & mm[j][3])
                };
                (xa[w], za[w], xb[w], zb[w]) = (o(0), o(1), o(2), o(3));
            }
        }
        if !self.leak.is_empty() {
            self.depolarize_leak_partners(a, b);
        }
    }

    /// After a two-qubit gate: a qubit whose partner is leaked (and it is not) gets a
    /// uniformly random frame.
    fn depolarize_leak_partners(&mut self, a: usize, b: usize) {
        let (ra, rb) = (self.row(a).start, self.row(b).start);
        for w in 0..self.words {
            let (la, lb) = (self.leak[ra + w], self.leak[rb + w]);
            for (r, mask) in [(ra, lb & !la), (rb, la & !lb)] {
                if mask != 0 {
                    self.x[r + w] ^= self.rng.next_u64() & mask;
                    self.z[r + w] ^= self.rng.next_u64() & mask;
                }
            }
        }
    }

    /// Puts uniformly random bits into the result row starting at `out`, in the shots
    /// where any of the measured qubits is leaked.
    fn randomize_leaked(&mut self, qubits: &[usize], out: usize) {
        if self.leak.is_empty() {
            return;
        }
        for w in 0..self.words {
            let mask = qubits
                .iter()
                .fold(0, |m, &q| m | self.leak[q * self.words + w]);
            if mask != 0 {
                self.rec[out + w] ^= self.rng.next_u64() & mask;
            }
        }
    }

    /// CX/CY/CZ/XCZ/YCZ pairs where a measurement record or sweep bit is involved.
    fn controlled_pair(&mut self, gate: Gate, a: Target, b: Target) {
        // Normalize to (control, target, flips X?, flips Z?) with a Z-type control.
        let (control, target, fx, fz) = match gate {
            Gate::Cx => (a, b, true, false),
            Gate::Cy => (a, b, true, true),
            Gate::Xcz => (b, a, true, false),
            Gate::Ycz => (b, a, true, true),
            _ if a.is_bit() => (a, b, false, true), // CZ is symmetric.
            _ => (b, a, false, true),
        };
        if !control.is_bit() {
            // Both qubits: use the unitary action.
            let m = frame_matrix(gate).unwrap();
            self.apply_matrix2(&m, a.value() as usize, b.value() as usize);
            return;
        }
        if target.is_bit() || control.is_sweep() {
            return; // Two bits, or a sweep bit (no sweep data, so it is 0): no effect.
        }
        let bits = self.lookback(control.value() as u64).to_vec();
        let r = self.row(target.value() as usize);
        for w in 0..self.words {
            if fx {
                self.x[r.start + w] ^= bits[w];
            }
            if fz {
                self.z[r.start + w] ^= bits[w];
            }
        }
    }

    // ------------------------------------------------------------ helpers

    fn lookback_start(&self, k: u64) -> usize {
        ((self.rec_count - k) % self.rec_cap as u64) as usize * self.words
    }

    fn lookback(&self, k: u64) -> &[u64] {
        let start = self.lookback_start(k);
        &self.rec[start..start + self.words]
    }

    /// Appends a measurement result row, flipping each shot with probability `p`.
    fn push_result(&mut self, result: Vec<u64>, p: f64) {
        let out = self.begin_result();
        self.rec[out..out + self.words].copy_from_slice(&result);
        self.finish_result(out, p);
    }

    /// Starts a new result row (overwriting the oldest kept one); returns its start.
    fn begin_result(&mut self) -> usize {
        let row = (self.rec_count % self.rec_cap as u64) as usize;
        self.rec_count += 1;
        row * self.words
    }

    /// Flips each shot of the result row at `out` with probability `p`.
    fn finish_result(&mut self, out: usize, p: f64) {
        let rec = &mut self.rec[out..out + self.words];
        self.rng
            .for_each_hit(p, self.shots, |s| rec[s / 64] ^= 1 << (s % 64));
    }

    /// Per shot: does the frame anticommute with the product of these Pauli targets?
    fn anticommutation(&self, product: &[Target]) -> Vec<u64> {
        let mut row = vec![0u64; self.words];
        for t in product {
            let r = self.row(t.value() as usize);
            let (tx, tz) = pauli_bits(*t);
            for w in 0..self.words {
                if tx {
                    row[w] ^= self.z[r.start + w];
                }
                if tz {
                    row[w] ^= self.x[r.start + w];
                }
            }
        }
        row
    }

    /// Multiplies the Pauli product into the frame of the shots set in `mask`.
    fn xor_pauli(&mut self, product: &[Target], mask: &[u64]) {
        for t in product.iter().filter(|t| !t.is_combiner()) {
            let r = self.row(t.value() as usize);
            let (tx, tz) = pauli_bits(*t);
            for w in 0..self.words {
                if tx {
                    self.x[r.start + w] ^= mask[w];
                }
                if tz {
                    self.z[r.start + w] ^= mask[w];
                }
            }
        }
    }

    fn randomize_component(&mut self, q: usize, x: bool, z: bool) {
        if !self.randomize {
            return;
        }
        let r = self.row(q);
        for w in 0..self.words {
            let rand = self.rng.next_u64();
            if x {
                self.x[r.start + w] ^= rand;
            }
            if z {
                self.z[r.start + w] ^= rand;
            }
        }
    }

    /// Reset frames, as in Stim: the measured basis component is cleared and the
    /// gauge component is randomized (kept when randomization is off).
    fn reset(&mut self, q: usize, gate: Gate) {
        let r = self.row(q);
        if !self.leak.is_empty() {
            self.leak[r.clone()].iter_mut().for_each(|w| *w = 0);
        }
        for i in r {
            let rand = if self.randomize {
                Some(self.rng.next_u64())
            } else {
                None
            };
            match gate {
                Gate::R => {
                    self.x[i] = 0;
                    if let Some(rand) = rand {
                        self.z[i] = rand;
                    }
                }
                Gate::Rx => {
                    self.z[i] = 0;
                    if let Some(rand) = rand {
                        self.x[i] = rand;
                    }
                }
                _ => {
                    if let Some(rand) = rand {
                        self.z[i] = rand;
                    }
                    self.x[i] = self.z[i];
                }
            }
        }
    }

    /// Applies one of `probs.len()` disjoint Pauli errors to each target group.
    /// `probs[k-1]` is the probability of Pauli index `k`: per qubit 1=X, 2=Y, 3=Z,
    /// first target in the higher digit (Stim's PAULI_CHANNEL_2 order IX, IY, ..., ZZ).
    fn pauli_channel(&mut self, targets: &[Target], arity: usize, probs: &[f64]) {
        let total: f64 = probs.iter().sum();
        let shots = self.shots;
        let mut hits = std::mem::take(&mut self.hits);
        hits.clear();
        self.rng
            .for_each_hit(total, targets.len() / arity * shots, |k| hits.push(k));
        for &k in &hits {
            let (group, s) = (k / shots, k % shots);
            let index = choose(probs, self.rng.next_f64() * total) + 1;
            if arity == 1 {
                self.flip(targets[group].value() as usize, s, index);
            } else {
                self.flip(targets[2 * group].value() as usize, s, index / 4);
                self.flip(targets[2 * group + 1].value() as usize, s, index % 4);
            }
        }
        self.hits = hits;
    }

    /// Multiplies Pauli `p` (0=I, 1=X, 2=Y, 3=Z) into the frame of one qubit in one shot.
    fn flip(&mut self, q: usize, shot: usize, p: usize) {
        let (w, b) = (q * self.words + shot / 64, shot % 64);
        if p == 1 || p == 2 {
            self.x[w] ^= 1 << b;
        }
        if p == 2 || p == 3 {
            self.z[w] ^= 1 << b;
        }
    }
}

/// The leakage instructions (see the module documentation).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Leakage {
    /// `I_ERROR[LEAK](p)`: each qubit leaks with probability `p`.
    Leak,
    /// `I_ERROR[SEEP](p)`: each leaked qubit returns with probability `p`.
    Seep,
}

/// Which leakage instruction `inst` is, if any (tags are matched ignoring ASCII case).
pub fn leakage(inst: &Instruction<'_>) -> Option<Leakage> {
    if inst.gate != Gate::IError {
        return None;
    }
    if inst.tag.eq_ignore_ascii_case("LEAK") {
        Some(Leakage::Leak)
    } else if inst.tag.eq_ignore_ascii_case("SEEP") {
        Some(Leakage::Seep)
    } else {
        None
    }
}

/// Memory of a [`FrameSim`] with `shots` shots, keeping `records` measurements: X, Z and
/// leaked rows per qubit, and a row per record, detector and observable.
pub(crate) fn frame_bytes(s: &Stats, shots: usize, records: u64) -> u128 {
    let rows = 3 * s.num_qubits as u128
        + records as u128
        + s.num_detectors as u128
        + s.num_observables as u128;
    rows * shots.div_ceil(64) as u128 * 8
}

/// What [`FrameSim::run`] checks before running a circuit.
fn check_runnable(circuit: &Circuit) -> Result<(), String> {
    if let Some(issue) = circuit.check().into_iter().next() {
        return Err(format!("line {}: {}", issue.line, issue.message));
    }
    check_leakage(circuit)?;
    check_work(circuit.work(), MAX_WORK)
}

/// Leakage instructions take one probability.
fn check_leakage(circuit: &Circuit) -> Result<(), String> {
    for item in circuit.items() {
        match item {
            Item::Instruction(inst) => {
                if leakage(&inst).is_some()
                    && !(inst.args.len() == 1 && (0.0..=1.0).contains(&inst.args[0]))
                {
                    return Err(format!(
                        "line {}: I_ERROR[{}] takes one probability",
                        inst.line, inst.tag
                    ));
                }
            }
            Item::Repeat { body, .. } => check_leakage(body)?,
        }
    }
    Ok(())
}

/// Rows `a` and `b` (distinct) of a row-major buffer, both mutable.
fn two_rows(v: &mut [u64], a: usize, b: usize, words: usize) -> (&mut [u64], &mut [u64]) {
    assert_ne!(a, b, "a two-qubit gate needs two distinct qubits");
    if a < b {
        let (lo, hi) = v.split_at_mut(b * words);
        (&mut lo[a * words..(a + 1) * words], &mut hi[..words])
    } else {
        let (lo, hi) = v.split_at_mut(a * words);
        (&mut hi[..words], &mut lo[b * words..(b + 1) * words])
    }
}

/// Index of the disjoint outcome that `u` (in `[0, sum)`) falls into.
fn choose(probs: &[f64], u: f64) -> usize {
    let mut acc = 0.0;
    for (k, &p) in probs.iter().enumerate() {
        acc += p;
        if u < acc {
            return k;
        }
    }
    // Rounding: take the last outcome with non-zero probability.
    probs.iter().rposition(|&p| p > 0.0).unwrap_or(0)
}

fn pauli_bits(t: Target) -> (bool, bool) {
    (
        t.0 & crate::circuit::TARGET_PAULI_X_BIT != 0,
        t.0 & crate::circuit::TARGET_PAULI_Z_BIT != 0,
    )
}

/// Splits the targets of MPP/SPP (by `*`) or MXX/MYY/MZZ (by pairs) into Pauli products.
fn pauli_products(gate: Gate, targets: &[Target]) -> Vec<Vec<Target>> {
    let pauli = match gate {
        Gate::Mxx => Some((true, false)),
        Gate::Myy => Some((true, true)),
        Gate::Mzz => Some((false, true)),
        _ => None,
    };
    if let Some((x, z)) = pauli {
        return targets
            .chunks(2)
            .map(|p| p.iter().map(|t| Target::pauli(t.value(), x, z)).collect())
            .collect();
    }
    let mut products: Vec<Vec<Target>> = Vec::new();
    let mut joined = false;
    for &t in targets {
        if t.is_combiner() {
            joined = true;
        } else if joined {
            products.last_mut().unwrap().push(t);
            joined = false;
        } else {
            products.push(vec![t]);
        }
    }
    products
}

/// Detection events and observable flips of many shots.
///
/// Stored detector-major: row `d` holds detector `d` for every shot, one bit per shot.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DetectorSamples {
    pub shots: usize,
    pub num_detectors: usize,
    pub num_observables: usize,
    words: usize,
    dets: Vec<u64>,
    obs: Vec<u64>,
}

impl DetectorSamples {
    /// Room for `shots` shots, for `threads` simulators to fill: checks the memory of all.
    fn zeros(circuit: &Circuit, shots: usize, threads: usize) -> Result<DetectorSamples, String> {
        let s = circuit.stats();
        let rows = s.num_detectors as u128 + s.num_observables as u128;
        let threads = threads.clamp(1, shots.div_ceil(BATCH_SHOTS).max(1));
        check_memory(
            (rows * shots.div_ceil(64) as u128 * 8).saturating_add(
                frame_bytes(&s, shots.min(BATCH_SHOTS), s.max_lookback) * threads as u128,
            ),
            "sampling",
        )?;
        let (nd, no) = (s.num_detectors as usize, s.num_observables as usize);
        let words = shots.div_ceil(64);
        Ok(DetectorSamples {
            shots,
            num_detectors: nd,
            num_observables: no,
            words,
            dets: vec![0; nd * words],
            obs: vec![0; no * words],
        })
    }

    pub fn detector(&self, shot: usize, d: usize) -> bool {
        (self.dets[d * self.words + shot / 64] >> (shot % 64)) & 1 == 1
    }
    pub fn observable(&self, shot: usize, k: usize) -> bool {
        (self.obs[k * self.words + shot / 64] >> (shot % 64)) & 1 == 1
    }
    /// Detector `d` of every shot, one bit per shot (bits past the last shot are 0).
    pub fn detector_row(&self, d: usize) -> &[u64] {
        &self.dets[d * self.words..(d + 1) * self.words]
    }
    /// Observable `k` of every shot, one bit per shot (bits past the last shot are 0).
    pub fn observable_row(&self, k: usize) -> &[u64] {
        &self.obs[k * self.words..(k + 1) * self.words]
    }
    /// Number of shots in which detector `d` fired.
    pub fn detector_count(&self, d: usize) -> u64 {
        self.dets[d * self.words..(d + 1) * self.words]
            .iter()
            .map(|w| w.count_ones() as u64)
            .sum()
    }
    /// Number of shots in which the XOR of the given detectors and observables is 1.
    pub fn parity_count(&self, detectors: &[usize], observables: &[usize]) -> u64 {
        let mut acc = vec![0u64; self.words];
        let rows = detectors
            .iter()
            .map(|&d| &self.dets[d * self.words..(d + 1) * self.words])
            .chain(
                observables
                    .iter()
                    .map(|&k| &self.obs[k * self.words..(k + 1) * self.words]),
            );
        for row in rows {
            acc.iter_mut().zip(row).for_each(|(a, r)| *a ^= r);
        }
        acc.iter().map(|w| w.count_ones() as u64).sum()
    }
    /// Calls `f(shot, fired detectors, observable flips)` for every shot, in order.
    /// Bit `k` of the flips is observable `k`; only the first 64 observables are given.
    pub fn for_each_shot(&self, f: impl FnMut(usize, &[usize], u64)) {
        self.for_each_shot_in(0..self.shots, f);
    }

    /// [`DetectorSamples::for_each_shot`] for the shots in `range`, whose start must be
    /// a multiple of 64.
    pub fn for_each_shot_in(
        &self,
        range: std::ops::Range<usize>,
        mut f: impl FnMut(usize, &[usize], u64),
    ) {
        assert!(range.start.is_multiple_of(64) && range.end <= self.shots);
        let mut events: Vec<Vec<usize>> = vec![Vec::new(); 64];
        for w in range.start / 64..range.end.div_ceil(64) {
            events.iter_mut().for_each(Vec::clear);
            for d in 0..self.num_detectors {
                let mut x = self.dets[d * self.words + w];
                while x != 0 {
                    events[x.trailing_zeros() as usize].push(d);
                    x &= x - 1;
                }
            }
            let mut obs = [0u64; 64];
            for k in 0..self.num_observables.min(64) {
                let mut x = self.obs[k * self.words + w];
                while x != 0 {
                    obs[x.trailing_zeros() as usize] |= 1 << k;
                    x &= x - 1;
                }
            }
            for b in 0..64.min(range.end - w * 64) {
                f(w * 64 + b, &events[b], obs[b]);
            }
        }
    }
    pub fn observable_count(&self, k: usize) -> u64 {
        self.obs[k * self.words..(k + 1) * self.words]
            .iter()
            .map(|w| w.count_ones() as u64)
            .sum()
    }
}

/// Samples detection events and observable flips.
///
/// Shots run in batches of [`BATCH_SHOTS`]; batch `b` uses the random stream
/// `(seed, b)`, so results depend only on `seed` and `shots`.
pub fn sample_detectors(
    circuit: &Circuit,
    shots: usize,
    seed: u64,
) -> Result<DetectorSamples, String> {
    sample_detectors_range(circuit, 0..shots, seed)
}

/// The shots `range` of [`sample_detectors`]`(circuit, shots, seed)`, bit for bit: shot
/// `range.start + i` of the full run is shot `i` here. `range.start` must be a multiple of
/// [`BATCH_SHOTS`], and `range.end` too unless it is `shots` (a batch cut short draws
/// different random numbers). Lets callers sample and process a run piece by piece.
pub fn sample_detectors_range(
    circuit: &Circuit,
    range: std::ops::Range<usize>,
    seed: u64,
) -> Result<DetectorSamples, String> {
    let mut out = DetectorSamples::zeros(circuit, range.len(), 1)?;
    let words = out.words;
    let mut dets: Vec<&mut [u64]> = out.dets.chunks_mut(words.max(1)).collect();
    let mut obs: Vec<&mut [u64]> = out.obs.chunks_mut(words.max(1)).collect();
    fill(circuit, range, seed, &mut dets, &mut obs)?;
    Ok(out)
}

/// [`sample_detectors`] on `threads` threads; the result is identical, bit for bit.
/// Each thread writes its shots straight into the result, so no extra copy is held.
pub fn sample_detectors_parallel(
    circuit: &Circuit,
    shots: usize,
    seed: u64,
    threads: usize,
) -> Result<DetectorSamples, String> {
    let mut out = DetectorSamples::zeros(circuit, shots, threads)?;
    let words = out.words;
    let per_thread = shots.div_ceil(BATCH_SHOTS).div_ceil(threads.max(1)).max(1) * BATCH_SHOTS;
    let starts: Vec<usize> = (0..shots).step_by(per_thread).collect();
    // pieces[t]: thread t's words of every detector row, then of every observable row.
    let mut det_pieces: Vec<Vec<&mut [u64]>> = starts.iter().map(|_| Vec::new()).collect();
    let mut obs_pieces: Vec<Vec<&mut [u64]>> = starts.iter().map(|_| Vec::new()).collect();
    for (rows, pieces) in [
        (&mut out.dets, &mut det_pieces),
        (&mut out.obs, &mut obs_pieces),
    ] {
        for mut row in rows.chunks_mut(words.max(1)) {
            for piece in pieces.iter_mut() {
                let (mine, rest) = row.split_at_mut((per_thread / 64).min(row.len()));
                piece.push(mine);
                row = rest;
            }
        }
    }
    std::thread::scope(|scope| {
        let handles: Vec<_> = starts
            .iter()
            .zip(det_pieces.iter_mut().zip(obs_pieces.iter_mut()))
            .map(|(&s, (d, o))| {
                scope.spawn(move || fill(circuit, s..(s + per_thread).min(shots), seed, d, o))
            })
            .collect();
        handles.into_iter().try_for_each(|h| h.join().unwrap())
    })?;
    Ok(out)
}

/// Samples the shots `range` into `dets`/`obs`: one slice per detector/observable row,
/// word 0 of each slice holding shots `range.start..range.start + 64`.
fn fill<'a>(
    circuit: &Circuit,
    range: std::ops::Range<usize>,
    seed: u64,
    dets: &mut [&'a mut [u64]],
    obs: &mut [&'a mut [u64]],
) -> Result<(), String> {
    assert!(
        range.start.is_multiple_of(BATCH_SHOTS),
        "range must start at a batch boundary"
    );
    // Checked once here, not for every batch.
    check_runnable(circuit)?;
    let stats = circuit.stats();
    for start in range.clone().step_by(BATCH_SHOTS) {
        let n = BATCH_SHOTS.min(range.end - start);
        let mut sim = FrameSim::new(
            stats.num_qubits as usize,
            n,
            stats.max_lookback as usize,
            stats.num_detectors as usize,
            stats.num_observables as usize,
            Rng::stream(seed, (start / BATCH_SHOTS) as u64),
            true,
        );
        sim.run_items(circuit);
        let (bw, w0) = (n.div_ceil(64), (start - range.start) / 64);
        // Clear the unused bits of the last word, then copy the batch into place.
        let tail = if n.is_multiple_of(64) {
            u64::MAX
        } else {
            (1u64 << (n % 64)) - 1
        };
        for (rows, src) in [(&mut *dets, &sim.dets), (&mut *obs, &sim.obs)] {
            for (r, row) in rows.iter_mut().enumerate() {
                for w in 0..bw {
                    let mask = if w + 1 == bw { tail } else { u64::MAX };
                    row[w0 + w] = src[r * bw + w] & mask;
                }
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gates::{ALL_GATES, TARGETS_PAIRS};

    /// The word-level gate code (fast paths for H, S, SQRT_X, CX, CZ and the masked
    /// general case) against the gate's matrix applied one shot at a time.
    #[test]
    fn gate_word_loops_match_the_matrix_shot_by_shot() {
        let shots = 200; // a partial last word
        let mut checked = 0;
        for &g in ALL_GATES {
            let Some(m) = frame_matrix(g) else { continue };
            let pair = g.has(TARGETS_PAIRS);
            for (a, b) in [(0, 1), (2, 0)] {
                let mut sim = FrameSim::new(3, shots, 1, 0, 0, Rng::new(checked), false);
                let mut rng = Rng::new(1000 + checked);
                for w in 0..sim.x.len() {
                    sim.x[w] = rng.next_u64();
                    sim.z[w] = rng.next_u64();
                }
                let before: Vec<Vec<(bool, bool)>> = (0..shots)
                    .map(|s| (0..3).map(|q| sim.frame(s, q)).collect())
                    .collect();
                if pair {
                    sim.apply_matrix2(&m, a, b);
                } else {
                    sim.apply_matrix1(&m, a);
                }
                for (s, f) in before.iter().enumerate() {
                    let input = [f[a].0, f[a].1, f[b].0, f[b].1];
                    let out = |row: u8| {
                        (0..4)
                            .filter(|i| row >> i & 1 == 1)
                            .fold(false, |acc, i| acc ^ input[i])
                    };
                    let (wa, wb) = if pair {
                        ((out(m[0]), out(m[1])), (out(m[2]), out(m[3])))
                    } else {
                        ((out(m[0]), out(m[1])), f[b])
                    };
                    assert_eq!(sim.frame(s, a), wa, "{} shot {s}", g.name());
                    assert_eq!(sim.frame(s, b), wb, "{} shot {s}", g.name());
                    let other = 3 - a - b;
                    assert_eq!(sim.frame(s, other), f[other], "{} shot {s}", g.name());
                }
                checked += 1;
            }
        }
        assert_eq!(checked, 92); // 46 gates with a frame matrix, two qubit pairs each
    }
}

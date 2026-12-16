pub mod dm;
pub use dm::{DensityMatrix, DensityMatrixSimulator};

use ndarray::Array1;
use num_complex::Complex64;
use rand::Rng;
use rayon::prelude::*;
use rusq_core::{Gate, QuantumCircuit};
use std::collections::HashMap;
use std::f64::consts::FRAC_1_SQRT_2;

// ─── SimulationResult ─────────────────────────────────────────────────────

/// Returned by `StatevectorSimulator::run`. Holds shot-based measurement counts.
///
/// Bit strings are ordered left-to-right matching the classical register:
/// `bit[0]` is the leftmost character.
pub struct SimulationResult {
    pub counts: HashMap<String, usize>,
    pub shots: usize,
    pub num_bits: usize,
}

impl SimulationResult {
    /// Fraction of shots that produced `outcome`.
    pub fn probability(&self, outcome: &str) -> f64 {
        self.counts.get(outcome).copied().unwrap_or(0) as f64 / self.shots as f64
    }

    /// The outcome string with the highest count, and that count.
    pub fn most_probable(&self) -> Option<(&str, usize)> {
        self.counts
            .iter()
            .max_by_key(|&(_, &c)| c)
            .map(|(k, &v)| (k.as_str(), v))
    }

    /// ⟨Z⟩ for classical `bit` index: P(0) − P(1).
    pub fn expectation_z(&self, bit: usize) -> f64 {
        let (mut p0, mut p1) = (0usize, 0usize);
        for (outcome, &count) in &self.counts {
            match outcome.chars().nth(bit) {
                Some('0') => p0 += count,
                Some('1') => p1 += count,
                _ => {}
            }
        }
        (p0 as f64 - p1 as f64) / self.shots as f64
    }
}

/// Panic with a readable message if the circuit is malformed.
pub(crate) fn assert_valid(circuit: &QuantumCircuit) {
    if let Err(e) = circuit.validate() {
        panic!("invalid circuit: {e}");
    }
}

// ─── Simulator ────────────────────────────────────────────────────────────

pub struct StatevectorSimulator;

impl StatevectorSimulator {
    /// Run the circuit `shots` times in parallel and return measurement statistics.
    ///
    /// Each shot is independent: it starts from |0…0⟩, executes all instructions
    /// (including noise and mid-circuit measurements) with its own thread-local RNG,
    /// then records the classical register state as a bit string.
    ///
    /// Shots are distributed across all available CPU cores via Rayon.
    pub fn run(&self, circuit: &QuantumCircuit, shots: usize) -> SimulationResult {
        assert_valid(circuit);
        if let Some(result) = self.run_sampled(circuit, shots) {
            return result;
        }
        // Each Rayon thread folds into a local HashMap, then we merge all maps.
        let counts: HashMap<String, usize> = (0..shots)
            .into_par_iter()
            .fold(HashMap::new, |mut local_counts, _| {
                let size = 1 << circuit.num_qubits;
                let mut state = Array1::<Complex64>::zeros(size);
                state[0] = Complex64::new(1.0, 0.0);
                let mut classical_store = vec![0u8; circuit.num_bits];
                // thread_rng() is thread-local — safe and fast with Rayon
                let mut rng = rand::thread_rng();

                self.execute_instructions(
                    &circuit.instructions,
                    &mut state,
                    &mut classical_store,
                    &mut rng,
                );

                let bitstring: String = classical_store.iter().map(|b| b.to_string()).collect();
                *local_counts.entry(bitstring).or_insert(0) += 1;
                local_counts
            })
            .reduce(HashMap::new, |mut a, b| {
                for (k, v) in b {
                    *a.entry(k).or_insert(0) += v;
                }
                a
            });

        SimulationResult {
            counts,
            shots,
            num_bits: circuit.num_bits,
        }
    }

    /// Fast path for circuits whose only measurements come at the very end and
    /// which have no noise, resets or `if` blocks: simulate the state once, then
    /// draw every shot from its probability distribution.
    ///
    /// Returns `None` when the circuit does not qualify.
    fn run_sampled(&self, circuit: &QuantumCircuit, shots: usize) -> Option<SimulationResult> {
        let first_measure = circuit
            .instructions
            .iter()
            .position(|g| matches!(g, Gate::Measure(..)))
            .unwrap_or(circuit.instructions.len());
        let (body, tail) = circuit.instructions.split_at(first_measure);

        let body_is_unitary = body.iter().all(|g| {
            !matches!(
                g,
                Gate::Reset(_)
                    | Gate::If { .. }
                    | Gate::DepolarizingNoise(..)
                    | Gate::AmplitudeDamping(..)
                    | Gate::PhaseDamping(..)
                    | Gate::BitFlip(..)
                    | Gate::PhaseFlip(..)
            )
        });
        let tail_is_measurements = tail
            .iter()
            .all(|g| matches!(g, Gate::Measure(..) | Gate::Barrier(_)));
        if !body_is_unitary || !tail_is_measurements {
            return None;
        }

        let mut unitary = circuit.clone();
        unitary.instructions = body.to_vec();
        let state = self.run_statevector(&unitary);

        // Cumulative distribution over basis states
        let mut cumulative = Vec::with_capacity(state.len());
        let mut acc = 0.0;
        for amp in state.iter() {
            acc += amp.norm_sqr();
            cumulative.push(acc);
        }

        let measurements: Vec<(usize, usize)> = tail
            .iter()
            .filter_map(|g| match g {
                Gate::Measure(q, b) => Some((q.0, b.0)),
                _ => None,
            })
            .collect();

        let counts = (0..shots)
            .into_par_iter()
            .fold(HashMap::new, |mut local_counts, _| {
                let r: f64 = rand::thread_rng().r#gen::<f64>() * acc;
                let idx = cumulative.partition_point(|&c| c <= r).min(state.len() - 1);
                let mut bits = vec![b'0'; circuit.num_bits];
                for &(q, b) in &measurements {
                    bits[b] = if (idx >> q) & 1 == 1 { b'1' } else { b'0' };
                }
                let key = String::from_utf8(bits).expect("ASCII bits");
                *local_counts.entry(key).or_insert(0) += 1;
                local_counts
            })
            .reduce(HashMap::new, |mut a, b| {
                for (k, v) in b {
                    *a.entry(k).or_insert(0) += v;
                }
                a
            });

        Some(SimulationResult {
            counts,
            shots,
            num_bits: circuit.num_bits,
        })
    }

    /// Run the circuit once and return the raw statevector without shot sampling.
    ///
    /// Useful for inspecting amplitudes directly in noise-free circuits.
    /// Index ordering: qubit 0 is the least-significant bit.
    pub fn run_statevector(&self, circuit: &QuantumCircuit) -> Array1<Complex64> {
        assert_valid(circuit);
        let size = 1 << circuit.num_qubits;
        let mut state = Array1::<Complex64>::zeros(size);
        state[0] = Complex64::new(1.0, 0.0);

        let mut classical_store = vec![0u8; circuit.num_bits];
        let mut rng = rand::thread_rng();

        self.execute_instructions(
            &circuit.instructions,
            &mut state,
            &mut classical_store,
            &mut rng,
        );

        state
    }

    // ── Recursive instruction executor ──────────────────────────────────

    fn execute_instructions(
        &self,
        instructions: &[Gate],
        state: &mut Array1<Complex64>,
        classical_store: &mut [u8],
        rng: &mut impl Rng,
    ) {
        for gate in instructions {
            match gate {
                // --- Single-Qubit Gates ---
                Gate::X(t) => self.apply_x(state, t.0),
                Gate::Y(t) => self.apply_y(state, t.0),
                Gate::Z(t) => self.apply_phase(state, t.0, Complex64::new(-1.0, 0.0)),
                Gate::H(t) => self.apply_h(state, t.0),

                // --- Phase Gates ---
                Gate::S(t) => self.apply_phase(state, t.0, Complex64::new(0.0, 1.0)),
                Gate::Sdg(t) => self.apply_phase(state, t.0, Complex64::new(0.0, -1.0)),
                Gate::T(t) => {
                    self.apply_phase(state, t.0, Complex64::new(FRAC_1_SQRT_2, FRAC_1_SQRT_2))
                }
                Gate::Tdg(t) => {
                    self.apply_phase(state, t.0, Complex64::new(FRAC_1_SQRT_2, -FRAC_1_SQRT_2))
                }

                // --- Rotation Gates ---
                Gate::RX(t, theta) => self.apply_rx(state, t.0, theta.to_f64()),
                Gate::RY(t, theta) => self.apply_ry(state, t.0, theta.to_f64()),
                Gate::RZ(t, theta) => {
                    let half = theta.to_f64() / 2.0;
                    self.apply_phase(state, t.0, Complex64::from_polar(1.0, 2.0 * half));
                    let global = Complex64::from_polar(1.0, -half);
                    state.mapv_inplace(|a| a * global);
                }

                // --- Multi-Qubit Gates ---
                Gate::CX(c, t) => self.apply_cx(state, c.0, t.0),
                Gate::CZ(c, t) => self.apply_cz(state, c.0, t.0),
                Gate::CP(c, t, expr) => {
                    let phase = Complex64::from_polar(1.0, expr.to_f64());
                    let size = state.len();
                    for i in 0..size {
                        if (i >> c.0) & 1 == 1 && (i >> t.0) & 1 == 1 {
                            state[i] *= phase;
                        }
                    }
                }
                Gate::SWAP(a, b) => self.apply_swap(state, a.0, b.0),
                Gate::CCX(c1, c2, t) => self.apply_ccx(state, c1.0, c2.0, t.0),

                // --- Measurement ---
                Gate::Measure(q, c) => {
                    self.measure_and_collapse(state, q.0, c.0, classical_store, rng);
                }

                // --- Reset ---
                Gate::Reset(q) => self.apply_reset(state, q.0, rng),

                // --- Dynamic Control Flow ---
                Gate::If {
                    condition,
                    then_branch,
                } => {
                    let (bit, expected) = condition;
                    let expected_val: u8 = if *expected { 1 } else { 0 };
                    if classical_store[bit.0] == expected_val {
                        self.execute_instructions(then_branch, state, classical_store, rng);
                    }
                }

                // --- Barrier (no-op in simulation) ---
                Gate::Barrier(_) => {}

                // ── Noise Channels (Monte Carlo / trajectory method) ──────
                Gate::DepolarizingNoise(t, p) => {
                    let roll: f64 = rng.r#gen();
                    if roll < p / 3.0 {
                        self.apply_x(state, t.0);
                    } else if roll < 2.0 * p / 3.0 {
                        self.apply_y(state, t.0);
                    } else if roll < *p {
                        self.apply_phase(state, t.0, Complex64::new(-1.0, 0.0));
                    }
                }

                Gate::BitFlip(t, p) => {
                    let roll: f64 = rng.r#gen();
                    if roll < *p {
                        self.apply_x(state, t.0);
                    }
                }

                Gate::PhaseFlip(t, p) => {
                    let roll: f64 = rng.r#gen();
                    if roll < *p {
                        self.apply_phase(state, t.0, Complex64::new(-1.0, 0.0));
                    }
                }

                // Amplitude damping: |1⟩ → |0⟩ with probability p.
                // Kraus operators K0 = [[1,0],[0,√(1-p)]], K1 = [[0,√p],[0,0]].
                // In the trajectory method we either apply K1 (jump) or K0 (no-jump).
                Gate::AmplitudeDamping(t, p) => {
                    self.apply_amplitude_damping(state, t.0, *p, rng);
                }

                // Phase damping: kills coherence with probability p.
                // Kraus K0 = [[1,0],[0,√(1-p)]], K1 = [[0,0],[0,√p]].
                Gate::PhaseDamping(t, p) => {
                    self.apply_phase_damping(state, t.0, *p, rng);
                }
            }
        }
    }

    // ── Gate Kernels ──────────────────────────────────────────────────────

    fn apply_x(&self, state: &mut Array1<Complex64>, target: usize) {
        let size = state.len();
        for i in 0..size {
            if (i >> target) & 1 == 0 {
                let j = i | (1 << target);
                state.swap(i, j);
            }
        }
    }

    fn apply_y(&self, state: &mut Array1<Complex64>, target: usize) {
        let size = state.len();
        let i_unit = Complex64::new(0.0, 1.0);
        for i in 0..size {
            if (i >> target) & 1 == 0 {
                let j = i | (1 << target);
                let v0 = state[i];
                let v1 = state[j];
                state[i] = -i_unit * v1;
                state[j] = i_unit * v0;
            }
        }
    }

    /// Applies a diagonal phase to all |…1…⟩ basis states (qubit `target` = 1).
    fn apply_phase(&self, state: &mut Array1<Complex64>, target: usize, phase: Complex64) {
        let size = state.len();
        for i in 0..size {
            if (i >> target) & 1 == 1 {
                state[i] *= phase;
            }
        }
    }

    fn apply_h(&self, state: &mut Array1<Complex64>, target: usize) {
        let size = state.len();
        let s = Complex64::new(FRAC_1_SQRT_2, 0.0);
        for i in 0..size {
            if (i >> target) & 1 == 0 {
                let j = i | (1 << target);
                let v0 = state[i];
                let v1 = state[j];
                state[i] = (v0 + v1) * s;
                state[j] = (v0 - v1) * s;
            }
        }
    }

    fn apply_rx(&self, state: &mut Array1<Complex64>, target: usize, theta: f64) {
        let size = state.len();
        let c = Complex64::new((theta / 2.0).cos(), 0.0);
        let s = Complex64::new(0.0, -(theta / 2.0).sin());
        for i in 0..size {
            if (i >> target) & 1 == 0 {
                let j = i | (1 << target);
                let v0 = state[i];
                let v1 = state[j];
                state[i] = c * v0 + s * v1;
                state[j] = s * v0 + c * v1;
            }
        }
    }

    fn apply_ry(&self, state: &mut Array1<Complex64>, target: usize, theta: f64) {
        let size = state.len();
        let c = Complex64::new((theta / 2.0).cos(), 0.0);
        let s = Complex64::new((theta / 2.0).sin(), 0.0);
        for i in 0..size {
            if (i >> target) & 1 == 0 {
                let j = i | (1 << target);
                let v0 = state[i];
                let v1 = state[j];
                state[i] = c * v0 - s * v1;
                state[j] = s * v0 + c * v1;
            }
        }
    }

    fn apply_cx(&self, state: &mut Array1<Complex64>, control: usize, target: usize) {
        let size = state.len();
        for i in 0..size {
            if (i >> control) & 1 == 1 && (i >> target) & 1 == 0 {
                let j = i | (1 << target);
                state.swap(i, j);
            }
        }
    }

    fn apply_cz(&self, state: &mut Array1<Complex64>, control: usize, target: usize) {
        let size = state.len();
        for i in 0..size {
            if (i >> control) & 1 == 1 && (i >> target) & 1 == 1 {
                state[i] = -state[i];
            }
        }
    }

    fn apply_ccx(&self, state: &mut Array1<Complex64>, c1: usize, c2: usize, target: usize) {
        let size = state.len();
        for i in 0..size {
            if (i >> c1) & 1 == 1 && (i >> c2) & 1 == 1 && (i >> target) & 1 == 0 {
                let j = i | (1 << target);
                state.swap(i, j);
            }
        }
    }

    fn apply_swap(&self, state: &mut Array1<Complex64>, q1: usize, q2: usize) {
        let size = state.len();
        for i in 0..size {
            // Only process pairs once: when bit q1=0, bit q2=1
            if (i >> q1) & 1 == 0 && (i >> q2) & 1 == 1 {
                let j = (i | (1 << q1)) & !(1 << q2);
                state.swap(i, j);
            }
        }
    }

    /// Reset to |0⟩: measure the qubit, then flip it if the outcome was 1.
    fn apply_reset(&self, state: &mut Array1<Complex64>, target: usize, rng: &mut impl Rng) {
        if self.collapse(state, target, rng) == 1 {
            self.apply_x(state, target);
        }
    }

    /// Measurement: probabilistic collapse, outcome stored in the classical bit.
    fn measure_and_collapse(
        &self,
        state: &mut Array1<Complex64>,
        qubit: usize,
        bit: usize,
        classical_store: &mut [u8],
        rng: &mut impl Rng,
    ) {
        classical_store[bit] = self.collapse(state, qubit, rng);
    }

    /// Projectively measure `qubit` in the Z basis and return the outcome (0 or 1).
    fn collapse(&self, state: &mut Array1<Complex64>, qubit: usize, rng: &mut impl Rng) -> u8 {
        let prob_1: f64 = (0..state.len())
            .filter(|i| (i >> qubit) & 1 == 1)
            .map(|i| state[i].norm_sqr())
            .sum();
        let outcome = (rng.r#gen::<f64>() < prob_1) as usize;
        let keep = if outcome == 1 { prob_1 } else { 1.0 - prob_1 };
        let scale = 1.0 / keep.sqrt();
        for i in 0..state.len() {
            if (i >> qubit) & 1 == outcome {
                state[i] *= scale;
            } else {
                state[i] = Complex64::new(0.0, 0.0);
            }
        }
        outcome as u8
    }

    /// Amplitude damping via quantum trajectory method.
    fn apply_amplitude_damping(
        &self,
        state: &mut Array1<Complex64>,
        target: usize,
        p: f64,
        rng: &mut impl Rng,
    ) {
        let size = state.len();

        // Probability of the "jump" (decay) event
        let prob_jump: f64 = (0..size)
            .filter(|i| (i >> target) & 1 == 1)
            .map(|i| state[i].norm_sqr())
            .sum::<f64>()
            * p;

        if rng.r#gen::<f64>() < prob_jump {
            // Jump: K1 = √p |0⟩⟨1| — the |1⟩ part moves to |0⟩ and replaces it
            // (K1 annihilates the old |0⟩ part; renormalization handles √p)
            for i in 0..size {
                if (i >> target) & 1 == 1 {
                    let j = i & !(1 << target);
                    state[j] = state[i];
                    state[i] = Complex64::new(0.0, 0.0);
                }
            }
        } else {
            // No-jump: K0 operator — damps |1⟩ amplitude by √(1-p)
            let damp = (1.0 - p).sqrt();
            for i in 0..size {
                if (i >> target) & 1 == 1 {
                    state[i] *= damp;
                }
            }
        }

        // Renormalize trajectory
        let norm_sq: f64 = state.iter().map(|a| a.norm_sqr()).sum();
        if norm_sq > 1e-15 {
            let scale = norm_sq.sqrt().recip();
            state.mapv_inplace(|a| a * scale);
        }
    }

    /// Phase damping via quantum trajectory method.
    fn apply_phase_damping(
        &self,
        state: &mut Array1<Complex64>,
        target: usize,
        p: f64,
        rng: &mut impl Rng,
    ) {
        let size = state.len();

        // Jump probability proportional to |1⟩ population
        let prob_jump: f64 = (0..size)
            .filter(|i| (i >> target) & 1 == 1)
            .map(|i| state[i].norm_sqr())
            .sum::<f64>()
            * p;

        if rng.r#gen::<f64>() < prob_jump {
            // Jump: project onto |1⟩ subspace (kills coherence)
            for i in 0..size {
                if (i >> target) & 1 == 0 {
                    state[i] = Complex64::new(0.0, 0.0);
                }
            }
        } else {
            // No-jump: damp |1⟩ amplitudes by √(1-p)
            let damp = (1.0 - p).sqrt();
            for i in 0..size {
                if (i >> target) & 1 == 1 {
                    state[i] *= damp;
                }
            }
        }

        // Renormalize
        let norm_sq: f64 = state.iter().map(|a| a.norm_sqr()).sum();
        if norm_sq > 1e-15 {
            let scale = norm_sq.sqrt().recip();
            state.mapv_inplace(|a| a * scale);
        }
    }
}

// ─── Unit Tests ───────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use rusq_core::QuantumCircuit;

    fn approx_eq(a: f64, b: f64) -> bool {
        (a - b).abs() < 1e-9
    }

    /// X|0⟩ = |1⟩
    #[test]
    fn test_x_gate() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.x(0);
        let sim = StatevectorSimulator;
        let state = sim.run_statevector(&qc);
        assert!(approx_eq(state[0].norm_sqr(), 0.0), "|0> should be 0");
        assert!(approx_eq(state[1].norm_sqr(), 1.0), "|1> should be 1");
    }

    /// H|0⟩ = (|0⟩ + |1⟩) / √2  →  both amplitudes = 1/√2
    #[test]
    fn test_h_gate_superposition() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.h(0);
        let state = StatevectorSimulator.run_statevector(&qc);
        let expected = 0.5; // |amplitude|² = 0.5
        assert!(approx_eq(state[0].norm_sqr(), expected));
        assert!(approx_eq(state[1].norm_sqr(), expected));
    }

    /// Bell state: (|00⟩ + |11⟩) / √2
    #[test]
    fn test_bell_state() {
        let mut qc = QuantumCircuit::new();
        let q = qc.add_register("q", 2);
        qc.h(q);
        qc.cx(q, q + 1);
        let state = StatevectorSimulator.run_statevector(&qc);
        // |00⟩ = index 0, |11⟩ = index 3; |01⟩ = 1, |10⟩ = 2 should be 0
        assert!(approx_eq(state[0].norm_sqr(), 0.5));
        assert!(approx_eq(state[3].norm_sqr(), 0.5));
        assert!(approx_eq(state[1].norm_sqr(), 0.0));
        assert!(approx_eq(state[2].norm_sqr(), 0.0));
    }

    /// Z gate flips the phase of |1⟩
    #[test]
    fn test_z_gate() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.x(0); // |0⟩ → |1⟩
        qc.z(0); // |1⟩ → -|1⟩
        let state = StatevectorSimulator.run_statevector(&qc);
        assert!(approx_eq(state[1].re, -1.0));
        assert!(approx_eq(state[1].im, 0.0));
    }

    /// X·X = I
    #[test]
    fn test_xx_identity() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.x(0);
        qc.x(0);
        let state = StatevectorSimulator.run_statevector(&qc);
        assert!(approx_eq(state[0].norm_sqr(), 1.0));
        assert!(approx_eq(state[1].norm_sqr(), 0.0));
    }

    /// Reset on |1⟩ → |0⟩
    #[test]
    fn test_reset() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.x(0); // |0⟩ → |1⟩
        qc.reset(0); // |1⟩ → |0⟩
        let state = StatevectorSimulator.run_statevector(&qc);
        assert!(approx_eq(state[0].norm_sqr(), 1.0));
        assert!(approx_eq(state[1].norm_sqr(), 0.0));
    }

    /// Statevector normalization is preserved after measurement collapse
    #[test]
    fn test_measure_normalization() {
        let mut qc = QuantumCircuit::new();
        let q = qc.add_register("q", 1);
        let c = qc.add_classical_register("c", 1);
        qc.h(0);
        qc.measure(q, c);
        let state = StatevectorSimulator.run_statevector(&qc);
        let total_prob: f64 = state.iter().map(|a| a.norm_sqr()).sum();
        assert!(approx_eq(total_prob, 1.0), "norm = {}", total_prob);
    }

    /// S·Sdg = I  (phase gates cancel)
    #[test]
    fn test_s_sdg_identity() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.x(0); // put in |1⟩ so phase gates have visible effect
        qc.s(0);
        qc.sdg(0);
        let state = StatevectorSimulator.run_statevector(&qc);
        assert!(approx_eq(state[1].norm_sqr(), 1.0));
    }

    /// run() shot sampling: a Bell state should give ~50% "00" and ~50% "11"
    #[test]
    fn test_run_shot_counts() {
        let mut qc = QuantumCircuit::new();
        let q = qc.add_register("q", 2);
        let c = qc.add_classical_register("c", 2);
        qc.h(q);
        qc.cx(q, q + 1);
        qc.measure(q, c);
        qc.measure(q + 1, c + 1);
        let result = StatevectorSimulator.run(&qc, 2000);
        // Only "00" and "11" should appear
        assert!(result.counts.get("01").copied().unwrap_or(0) == 0);
        assert!(result.counts.get("10").copied().unwrap_or(0) == 0);
        // Both outcomes should be non-zero
        assert!(result.counts.get("00").copied().unwrap_or(0) > 0);
        assert!(result.counts.get("11").copied().unwrap_or(0) > 0);
        // expectation_z for each bit should be ~0 (equal mix of 0 and 1)
        let ez0 = result.expectation_z(0).abs();
        let ez1 = result.expectation_z(1).abs();
        assert!(ez0 < 0.1, "E[Z0] = {}", ez0);
        assert!(ez1 < 0.1, "E[Z1] = {}", ez1);
    }

    /// CX entangles two qubits correctly
    #[test]
    fn test_cx_gate() {
        // |10⟩ → CX(0,1) → |11⟩
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 2);
        qc.x(0); // control = qubit 0
        qc.cx(0, 1);
        let state = StatevectorSimulator.run_statevector(&qc);
        // qubit 0 = 1 (bit 0), qubit 1 = 1 (bit 1) → index = 0b11 = 3
        assert!(approx_eq(state[3].norm_sqr(), 1.0));
    }

    /// Toffoli: |110⟩ → |111⟩
    #[test]
    fn test_ccx_gate() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 3);
        qc.x(0);
        qc.x(1);
        qc.ccx(0, 1, 2);
        let state = StatevectorSimulator.run_statevector(&qc);
        // qubit 0=1, 1=1, 2=1 → index = 0b111 = 7
        assert!(approx_eq(state[7].norm_sqr(), 1.0));
    }
}

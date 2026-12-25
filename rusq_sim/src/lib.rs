pub mod dm;
mod kernel;
pub use dm::{DensityMatrix, DensityMatrixSimulator};

use ndarray::Array1;
use num_complex::Complex64;
use rand::Rng;
use rayon::prelude::*;
use rusq_core::limits::{check_memory, max_memory};
use rusq_core::{Gate, QuantumCircuit, RusqError, VirtualQubit};
use std::collections::HashMap;
use std::sync::atomic::{AtomicUsize, Ordering};

// ─── SimulationResult ─────────────────────────────────────────────────────

/// Returned by `StatevectorSimulator::run`. Holds shot-based measurement counts.
///
/// Bit strings are ordered left-to-right matching the classical register:
/// `bit[0]` is the leftmost character.
#[derive(Debug, Clone, PartialEq)]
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

/// What both simulators need of a circuit: no mistakes and no free parameters.
pub(crate) fn check_circuit(circuit: &QuantumCircuit) -> Result<(), RusqError> {
    circuit.validate()?;
    match circuit.parameters().into_iter().next() {
        Some(p) => Err(RusqError::UnboundParameter(p.name)),
        None => Ok(()),
    }
}

/// Bytes of 2^n complex numbers. (More than any limit from 100 on, without overflow.)
pub(crate) fn bytes_of_amplitudes(n: usize) -> u128 {
    16 << n.min(100)
}

/// Fails if the counts of a run could take too much memory: a bit string for each outcome.
fn check_counts(circuit: &QuantumCircuit, shots: usize) -> Result<(), RusqError> {
    fn measurements(gates: &[Gate]) -> u32 {
        let of = |g: &Gate| match g {
            Gate::Measure(..) => 1,
            Gate::If { then_branch, .. } => measurements(then_branch),
            _ => 0,
        };
        gates.iter().map(of).sum()
    }
    let outcomes = 1_usize.checked_shl(measurements(&circuit.instructions));
    let outcomes = outcomes.unwrap_or(usize::MAX).min(shots);
    // Every thread has a register of its own while it runs.
    let strings = outcomes.max(rayon::current_num_threads()) as u128;
    let bytes = strings.saturating_mul(circuit.num_bits as u128 + 64);
    check_memory(bytes, "the classical bits of all outcomes").map_err(RusqError::TooLarge)
}

/// Applies a unitary gate of a circuit that `check_circuit` accepts.
fn apply_unitary(state: &mut Array1<Complex64>, gate: &Gate) {
    let u = gate.unitary().expect("a checked circuit");
    let amps = state.as_slice_mut().expect("contiguous");
    kernel::apply(amps, kernel::mask(&u.controls), &u.targets, &u.matrix);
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
    /// Shots are distributed across all available CPU cores via Rayon, or fewer if there
    /// is not enough memory for a state on each.
    ///
    /// An error if the circuit is invalid, has free parameters, or needs more memory than
    /// [`max_memory`]: 16 bytes for each of the 2^n amplitudes, 24 if all measurements come
    /// last.
    pub fn run(
        &self,
        circuit: &QuantumCircuit,
        shots: usize,
    ) -> Result<SimulationResult, RusqError> {
        check_circuit(circuit)?;
        check_counts(circuit, shots)?;
        if let Some(result) = self.run_sampled(circuit, shots)? {
            return Ok(result);
        }
        let bytes = bytes_of_amplitudes(circuit.num_qubits);
        check_memory(bytes, "the state").map_err(RusqError::TooLarge)?;
        let states = (max_memory() as u128 / bytes) as usize;
        let threads = rayon::current_num_threads().min(states).min(shots);
        // Threads take a few shots at a time, so that none has to wait at the end.
        let block = (shots / (64 * threads.max(1))).max(1);
        let shots_begun = AtomicUsize::new(0);
        // Each thread counts its own shots, then we merge all maps.
        let counts: HashMap<String, usize> = (0..threads)
            .into_par_iter()
            .map(|_| {
                let mut local_counts = HashMap::new();
                let mut state = Array1::<Complex64>::zeros(1 << circuit.num_qubits);
                let mut classical_store = vec![0u8; circuit.num_bits];
                let mut rng = rand::thread_rng();
                loop {
                    let begin = shots_begun.fetch_add(block, Ordering::Relaxed);
                    if begin >= shots {
                        break;
                    }
                    for _ in begin..shots.min(begin + block) {
                        state.fill(Complex64::ZERO);
                        state[0] = Complex64::ONE;
                        classical_store.fill(0);
                        self.execute_instructions(
                            &circuit.instructions,
                            &mut state,
                            &mut classical_store,
                            &mut rng,
                        );
                        let bitstring: String =
                            classical_store.iter().map(|b| b.to_string()).collect();
                        *local_counts.entry(bitstring).or_insert(0) += 1;
                    }
                }
                local_counts
            })
            .reduce(HashMap::new, |mut a, b| {
                for (k, v) in b {
                    *a.entry(k).or_insert(0) += v;
                }
                a
            });

        Ok(SimulationResult {
            counts,
            shots,
            num_bits: circuit.num_bits,
        })
    }

    /// Fast path for circuits whose only measurements come at the very end and
    /// which have no noise, resets or `if` blocks: simulate the state once, then
    /// draw every shot from its probability distribution.
    ///
    /// Returns `None` when the circuit does not qualify.
    fn run_sampled(
        &self,
        circuit: &QuantumCircuit,
        shots: usize,
    ) -> Result<Option<SimulationResult>, RusqError> {
        let first_measure = circuit
            .instructions
            .iter()
            .position(|g| matches!(g, Gate::Measure(..)))
            .unwrap_or(circuit.instructions.len());
        let (body, tail) = circuit.instructions.split_at(first_measure);

        let body_is_unitary = body
            .iter()
            .all(|g| !matches!(g, Gate::Reset(_) | Gate::If { .. }) && !g.is_noise());
        let tail_is_measurements = tail
            .iter()
            .all(|g| matches!(g, Gate::Measure(..) | Gate::Barrier(_)));
        if !body_is_unitary || !tail_is_measurements {
            return Ok(None);
        }

        // The state, and half as much for the distribution.
        let bytes = bytes_of_amplitudes(circuit.num_qubits) / 2 * 3;
        check_memory(bytes, "the state and its distribution").map_err(RusqError::TooLarge)?;
        let mut unitary = circuit.clone();
        unitary.instructions = body.to_vec();
        let state = self.run_statevector(&unitary)?;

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

        Ok(Some(SimulationResult {
            counts,
            shots,
            num_bits: circuit.num_bits,
        }))
    }

    /// Run the circuit once and return the raw statevector without shot sampling.
    ///
    /// Useful for inspecting amplitudes directly in noise-free circuits.
    /// Index ordering: qubit 0 is the least-significant bit.
    ///
    /// An error if the circuit is invalid, has free parameters, or if its 2^n amplitudes of
    /// 16 bytes need more memory than [`max_memory`].
    pub fn run_statevector(
        &self,
        circuit: &QuantumCircuit,
    ) -> Result<Array1<Complex64>, RusqError> {
        check_circuit(circuit)?;
        check_counts(circuit, 1)?;
        let bytes = bytes_of_amplitudes(circuit.num_qubits);
        check_memory(bytes, "the state").map_err(RusqError::TooLarge)?;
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

        Ok(state)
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
                        apply_unitary(state, &Gate::X(*t));
                    } else if roll < 2.0 * p / 3.0 {
                        apply_unitary(state, &Gate::Y(*t));
                    } else if roll < *p {
                        apply_unitary(state, &Gate::Z(*t));
                    }
                }

                Gate::BitFlip(t, p) => {
                    let roll: f64 = rng.r#gen();
                    if roll < *p {
                        apply_unitary(state, &Gate::X(*t));
                    }
                }

                Gate::PhaseFlip(t, p) => {
                    let roll: f64 = rng.r#gen();
                    if roll < *p {
                        apply_unitary(state, &Gate::Z(*t));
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

                unitary => apply_unitary(state, unitary),
            }
        }
    }

    /// Reset to |0⟩: measure the qubit, then flip it if the outcome was 1.
    fn apply_reset(&self, state: &mut Array1<Complex64>, target: usize, rng: &mut impl Rng) {
        if self.collapse(state, target, rng) == 1 {
            apply_unitary(state, &Gate::X(VirtualQubit(target)));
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
        let state = sim.run_statevector(&qc).unwrap();
        assert!(approx_eq(state[0].norm_sqr(), 0.0), "|0> should be 0");
        assert!(approx_eq(state[1].norm_sqr(), 1.0), "|1> should be 1");
    }

    /// H|0⟩ = (|0⟩ + |1⟩) / √2  →  both amplitudes = 1/√2
    #[test]
    fn test_h_gate_superposition() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.h(0);
        let state = StatevectorSimulator.run_statevector(&qc).unwrap();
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
        let state = StatevectorSimulator.run_statevector(&qc).unwrap();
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
        let state = StatevectorSimulator.run_statevector(&qc).unwrap();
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
        let state = StatevectorSimulator.run_statevector(&qc).unwrap();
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
        let state = StatevectorSimulator.run_statevector(&qc).unwrap();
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
        let state = StatevectorSimulator.run_statevector(&qc).unwrap();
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
        let state = StatevectorSimulator.run_statevector(&qc).unwrap();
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
        let result = StatevectorSimulator.run(&qc, 2000).unwrap();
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
        let state = StatevectorSimulator.run_statevector(&qc).unwrap();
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
        let state = StatevectorSimulator.run_statevector(&qc).unwrap();
        // qubit 0=1, 1=1, 2=1 → index = 0b111 = 7
        assert!(approx_eq(state[7].norm_sqr(), 1.0));
    }
}

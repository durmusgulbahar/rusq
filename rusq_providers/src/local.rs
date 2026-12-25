use std::collections::HashMap;
use std::sync::{Arc, Mutex};

use rusq_core::QuantumCircuit;
use rusq_sim::{SimulationResult, StatevectorSimulator};

use crate::{JobId, JobStatus, ProviderError, QuantumProvider};

// ─── Stored Job ───────────────────────────────────────────────────────────

struct StoredJob {
    status: JobStatus,
    result: Option<SimulationResult>,
}

// ─── LocalSimulatorProvider ───────────────────────────────────────────────

/// A `QuantumProvider` backed by `StatevectorSimulator` — no network required.
///
/// Useful for local development, CI, and testing before submitting to real
/// hardware. `submit()` executes the circuit immediately in the same thread
/// and stores the result so `result()` can return it.
///
/// # Example
/// ```
/// use rusq_providers::{LocalSimulatorProvider, QuantumProvider};
/// use rusq_core::QuantumCircuit;
///
/// let mut qc = QuantumCircuit::new();
/// let q = qc.add_register("q", 2);
/// let c = qc.add_classical_register("c", 2);
/// qc.h(q);
/// qc.cx(q, q + 1);
/// qc.measure(q,     c);
/// qc.measure(q + 1, c + 1);
///
/// let provider = LocalSimulatorProvider::new();
/// let result = provider.run(&qc, 1024).unwrap();
/// // Bell state: only "00" and "11" should appear
/// assert!(result.counts.get("01").copied().unwrap_or(0) == 0);
/// assert!(result.counts.get("10").copied().unwrap_or(0) == 0);
/// ```
pub struct LocalSimulatorProvider {
    sim: StatevectorSimulator,
    jobs: Arc<Mutex<HashMap<String, StoredJob>>>,
    next_id: Arc<Mutex<usize>>,
}

impl LocalSimulatorProvider {
    pub fn new() -> Self {
        Self {
            sim: StatevectorSimulator,
            jobs: Arc::new(Mutex::new(HashMap::new())),
            next_id: Arc::new(Mutex::new(0)),
        }
    }

    fn fresh_id(&self) -> String {
        let mut n = self.next_id.lock().unwrap();
        let id = format!("local-job-{:04}", *n);
        *n += 1;
        id
    }
}

impl Default for LocalSimulatorProvider {
    fn default() -> Self {
        Self::new()
    }
}

impl QuantumProvider for LocalSimulatorProvider {
    /// Execute the circuit immediately and cache the result.
    fn submit(&self, circuit: &QuantumCircuit, shots: usize) -> Result<JobId, ProviderError> {
        let result = self.sim.run(circuit, shots)?;
        let id = self.fresh_id();
        let mut jobs = self.jobs.lock().unwrap();
        jobs.insert(
            id.clone(),
            StoredJob {
                status: JobStatus::Completed,
                result: Some(result),
            },
        );
        Ok(JobId(id))
    }

    fn status(&self, job_id: &JobId) -> Result<JobStatus, ProviderError> {
        let jobs = self.jobs.lock().unwrap();
        jobs.get(&job_id.0)
            .map(|j| j.status.clone())
            .ok_or_else(|| ProviderError::Submission(format!("unknown job: {}", job_id)))
    }

    fn result(&self, job_id: &JobId) -> Result<SimulationResult, ProviderError> {
        let mut jobs = self.jobs.lock().unwrap();
        let job = jobs
            .get_mut(&job_id.0)
            .ok_or_else(|| ProviderError::Submission(format!("unknown job: {}", job_id)))?;
        match &job.status {
            JobStatus::Completed => job
                .result
                .take()
                .ok_or_else(|| ProviderError::Submission("result already consumed".into())),
            JobStatus::Failed(msg) => Err(ProviderError::JobFailed(msg.clone())),
            JobStatus::Cancelled => Err(ProviderError::JobFailed("job was cancelled".into())),
            _ => Err(ProviderError::Submission("job not yet complete".into())),
        }
    }
}

// ─── Unit Tests ───────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    fn bell_circuit() -> QuantumCircuit {
        let mut qc = QuantumCircuit::new();
        let q = qc.add_register("q", 2);
        let c = qc.add_classical_register("c", 2);
        qc.h(q);
        qc.cx(q, q + 1);
        qc.measure(q, c);
        qc.measure(q + 1, c + 1);
        qc
    }

    #[test]
    fn test_local_run_bell() {
        let provider = LocalSimulatorProvider::new();
        let result = provider.run(&bell_circuit(), 2000).unwrap();
        assert_eq!(result.shots, 2000);
        assert_eq!(result.counts.get("01").copied().unwrap_or(0), 0);
        assert_eq!(result.counts.get("10").copied().unwrap_or(0), 0);
        assert!(result.counts.get("00").copied().unwrap_or(0) > 0);
        assert!(result.counts.get("11").copied().unwrap_or(0) > 0);
    }

    #[test]
    fn test_local_invalid_circuit_is_an_error() {
        let provider = LocalSimulatorProvider::new();
        let mut qc = bell_circuit();
        qc.cx(0, 5);
        let error = provider.submit(&qc, 10).unwrap_err();
        assert!(matches!(error, ProviderError::Circuit(_)), "{error}");
        let wanted = "Circuit error: Qubit index 5 out of bounds (circuit has 2 qubits)";
        assert_eq!(error.to_string(), wanted);
        // The provider still works.
        assert_eq!(provider.run(&bell_circuit(), 10).unwrap().shots, 10);
    }

    #[test]
    fn test_local_submit_then_result() {
        let provider = LocalSimulatorProvider::new();
        let qc = bell_circuit();
        let job_id = provider.submit(&qc, 500).unwrap();
        assert_eq!(provider.status(&job_id).unwrap(), JobStatus::Completed);
        let result = provider.result(&job_id).unwrap();
        assert_eq!(result.shots, 500);
    }

    #[test]
    fn test_local_unique_job_ids() {
        let provider = LocalSimulatorProvider::new();
        let qc = bell_circuit();
        let id1 = provider.submit(&qc, 100).unwrap();
        // consume result so the second call can proceed cleanly
        provider.result(&id1).unwrap();
        let id2 = provider.submit(&qc, 100).unwrap();
        assert_ne!(id1, id2);
    }

    #[test]
    fn test_local_unknown_job_error() {
        let provider = LocalSimulatorProvider::new();
        let bogus = JobId("does-not-exist".to_string());
        assert!(provider.status(&bogus).is_err());
        assert!(provider.result(&bogus).is_err());
    }

    #[test]
    fn test_most_probable_grover() {
        use rusq_algorithms::optimal_iterations;
        let provider = LocalSimulatorProvider::new();
        // 3 qubits: N=8, optimal k=2 gives P(target) ≈ 94% — reliable enough to test
        let n = 3;
        let target = 5; // |101⟩
        let iters = optimal_iterations(n);
        let mut qc = rusq_algorithms::grover(n, target, iters);
        let c = qc.add_classical_register("c", n);
        for i in 0..n {
            qc.measure(i, c + i);
        }
        let result = provider.run(&qc, 2048).unwrap();
        let (outcome, _) = result.most_probable().unwrap();
        // target=5 = 0b101 → little-endian bit-string "101"
        assert_eq!(outcome, "101", "counts: {:?}", result.counts);
    }
}

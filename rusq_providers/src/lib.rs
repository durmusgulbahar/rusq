pub mod ibm;
pub mod local;

pub use ibm::IbmQuantumProvider;
pub use local::LocalSimulatorProvider;

use rusq_core::QuantumCircuit;
use rusq_sim::SimulationResult;
use std::collections::HashMap;

// ─── Error Type ───────────────────────────────────────────────────────────

#[derive(Debug, thiserror::Error)]
pub enum ProviderError {
    #[error("HTTP error: {0}")]
    Http(#[from] reqwest::Error),

    #[error("Authentication failed: {0}")]
    Auth(String),

    #[error("Job submission failed: {0}")]
    Submission(String),

    #[error("Job failed on backend: {0}")]
    JobFailed(String),

    #[error("Circuit compilation error: {0}")]
    Compilation(String),

    #[error("JSON parse error: {0}")]
    Json(#[from] serde_json::Error),

    #[error("Timeout waiting for job {0}")]
    Timeout(String),
}

// ─── Job Primitives ───────────────────────────────────────────────────────

/// Opaque job identifier returned by a provider after circuit submission.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct JobId(pub String);

impl std::fmt::Display for JobId {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.0)
    }
}

/// Current execution status of a submitted job.
#[derive(Debug, Clone, PartialEq)]
pub enum JobStatus {
    /// Waiting in the queue.
    Queued,
    /// Currently running on the backend.
    Running,
    /// Finished successfully — call `result()` to retrieve counts.
    Completed,
    /// Backend reported an error.
    Failed(String),
    /// Job was cancelled by the user or the system.
    Cancelled,
}

impl JobStatus {
    pub fn is_terminal(&self) -> bool {
        matches!(self, JobStatus::Completed | JobStatus::Failed(_) | JobStatus::Cancelled)
    }
}

// ─── QuantumProvider Trait ────────────────────────────────────────────────

/// A backend that can execute quantum circuits and return measurement statistics.
///
/// Implementors may be local simulators, cloud simulator endpoints, or real
/// quantum hardware providers such as IBM Quantum.
///
/// # Example
/// ```no_run
/// use rusq_providers::{QuantumProvider, LocalSimulatorProvider};
/// use rusq_core::QuantumCircuit;
///
/// let mut qc = QuantumCircuit::new();
/// let q = qc.add_register("q", 1);
/// let c = qc.add_classical_register("c", 1);
/// qc.h(q);
/// qc.measure(q, c);
///
/// let provider = LocalSimulatorProvider::new();
/// let result = provider.run(&qc, 1024).unwrap();
/// println!("{:?}", result.counts);
/// ```
pub trait QuantumProvider {
    /// Submit the circuit for execution and return a job handle immediately.
    fn submit(&self, circuit: &QuantumCircuit, shots: usize) -> Result<JobId, ProviderError>;

    /// Poll the current status of a previously submitted job.
    fn status(&self, job_id: &JobId) -> Result<JobStatus, ProviderError>;

    /// Block until the job reaches a terminal state and return the result.
    ///
    /// Returns `Err(ProviderError::Timeout)` after `max_polls` attempts
    /// separated by `poll_interval_secs` seconds.
    fn result(&self, job_id: &JobId) -> Result<SimulationResult, ProviderError>;

    /// Submit a circuit, wait for completion, and return counts.
    ///
    /// This is the primary convenience method for one-shot execution.
    fn run(&self, circuit: &QuantumCircuit, shots: usize) -> Result<SimulationResult, ProviderError> {
        let id = self.submit(circuit, shots)?;
        self.result(&id)
    }
}

// ─── Shared Utility ───────────────────────────────────────────────────────

/// Parse a map of hex-encoded bitstring counts into the `SimulationResult` format.
///
/// IBM Quantum returns counts as `{"0x0": 512, "0x3": 512}` for a 2-qubit circuit.
/// This function converts those hex keys to zero-padded binary strings.
pub fn hex_counts_to_result(
    hex_counts: &HashMap<String, usize>,
    shots: usize,
    num_bits: usize,
) -> SimulationResult {
    let counts: HashMap<String, usize> = hex_counts
        .iter()
        .map(|(hex, &count)| {
            let val = usize::from_str_radix(hex.trim_start_matches("0x"), 16).unwrap_or(0);
            let bits = format!("{:0>width$b}", val, width = num_bits);
            (bits, count)
        })
        .collect();
    SimulationResult { counts, shots, num_bits }
}

// ─── Unit Tests ───────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_hex_counts_conversion() {
        let mut hex = HashMap::new();
        hex.insert("0x0".to_string(), 600);
        hex.insert("0x3".to_string(), 400);
        let result = hex_counts_to_result(&hex, 1000, 2);
        assert_eq!(result.counts.get("00"), Some(&600));
        assert_eq!(result.counts.get("11"), Some(&400));
        assert_eq!(result.shots, 1000);
    }

    #[test]
    fn test_job_status_terminal() {
        assert!(JobStatus::Completed.is_terminal());
        assert!(JobStatus::Failed("oops".into()).is_terminal());
        assert!(JobStatus::Cancelled.is_terminal());
        assert!(!JobStatus::Queued.is_terminal());
        assert!(!JobStatus::Running.is_terminal());
    }

    #[test]
    fn test_job_id_display() {
        let id = JobId("abc-123".to_string());
        assert_eq!(id.to_string(), "abc-123");
    }
}

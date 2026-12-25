pub mod ibm;
pub mod local;

pub use ibm::{IbmDevice, IbmQuantumProvider};
pub use local::LocalSimulatorProvider;

use rusq_core::{QuantumCircuit, RusqError};
use rusq_sim::SimulationResult;
use std::collections::HashMap;

// ─── Error Type ───────────────────────────────────────────────────────────

#[derive(Debug, thiserror::Error)]
pub enum ProviderError {
    #[error("HTTP error: {0}")]
    Http(#[from] reqwest::Error),

    #[error("Authentication failed: {0}")]
    Auth(String),

    #[error("Device not supported: {0}")]
    Device(String),

    /// What the service says when it does not do what was asked.
    #[error("Refused: {0}")]
    Refused(String),

    #[error("Job failed on backend: {0}")]
    JobFailed(String),

    #[error("Circuit error: {0}")]
    Circuit(#[from] RusqError),

    #[error("JSON parse error: {0}")]
    Json(#[from] serde_json::Error),

    #[error("Invalid job id {0:?}: expected letters, digits, '-' and '_'")]
    InvalidJobId(String),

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
        matches!(
            self,
            JobStatus::Completed | JobStatus::Failed(_) | JobStatus::Cancelled
        )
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
    fn run(
        &self,
        circuit: &QuantumCircuit,
        shots: usize,
    ) -> Result<SimulationResult, ProviderError> {
        let id = self.submit(circuit, shots)?;
        self.result(&id)
    }
}

// ─── Shared Utility ───────────────────────────────────────────────────────

/// Convert a hex-encoded measurement (IBM format) to a Rusq bit string.
///
/// In the hex value, classical bit `i` is bit `i` of the integer (bit 0 = LSB).
/// Rusq bit strings put `bit[0]` first, so the binary digits are reversed.
///
/// Returns `None` if `hex` is not valid hexadecimal or wider than 128 bits.
pub fn hex_to_bits(hex: &str, num_bits: usize) -> Option<String> {
    let value = u128::from_str_radix(hex.trim_start_matches("0x"), 16).ok()?;
    Some(
        (0..num_bits)
            .map(|i| {
                if i < 128 && (value >> i) & 1 == 1 {
                    '1'
                } else {
                    '0'
                }
            })
            .collect(),
    )
}

/// Parse a map of hex-encoded counts (e.g. `{"0x0": 512, "0x3": 512}`) into a
/// `SimulationResult` using Rusq's bit order (see [`hex_to_bits`]).
/// Keys that are not valid hex are skipped.
pub fn hex_counts_to_result(
    hex_counts: &HashMap<String, usize>,
    shots: usize,
    num_bits: usize,
) -> SimulationResult {
    let mut counts = HashMap::new();
    for (hex, &count) in hex_counts {
        if let Some(bits) = hex_to_bits(hex, num_bits) {
            *counts.entry(bits).or_insert(0) += count;
        }
    }
    SimulationResult {
        counts,
        shots,
        num_bits,
    }
}

// ─── Unit Tests ───────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    /// Bit 0 of the hex value is classical bit 0, which Rusq prints first.
    #[test]
    fn test_hex_bit_order_matches_local_simulator() {
        assert_eq!(hex_to_bits("0x1", 2).as_deref(), Some("10"));
        assert_eq!(hex_to_bits("0x2", 2).as_deref(), Some("01"));
        assert_eq!(hex_to_bits("0x6", 4).as_deref(), Some("0110"));
        assert_eq!(hex_to_bits("0xzz", 2), None);

        // Same circuit on the local simulator: X on qubit 0, measure both
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 2);
        qc.add_classical_register("c", 2);
        qc.x(0);
        qc.measure(0, 0);
        qc.measure(1, 1);
        let local = LocalSimulatorProvider::new().run(&qc, 10).unwrap();
        assert_eq!(local.probability("10"), 1.0);
    }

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

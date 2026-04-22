//! IBM Quantum provider — targets the Qiskit Runtime REST API v2.
//!
//! ## Authentication
//! Set your IBM Quantum API token at construction time via
//! [`IbmQuantumProvider::new`] or the builder methods. Tokens can be
//! obtained from <https://quantum.ibm.com/> → "Manage account" → "API token".
//!
//! ## API version
//! This implementation targets:
//! - Auth:    `POST https://auth.quantum-computing.ibm.com/api/users/loginWithToken`
//! - Runtime: `https://us-east.quantum-computing.ibm.com/v2/`
//!
//! ## Example
//! ```no_run
//! use rusq_providers::{IbmQuantumProvider, QuantumProvider};
//! use rusq_core::QuantumCircuit;
//!
//! let provider = IbmQuantumProvider::new("MY_API_TOKEN", "ibm_brisbane");
//!
//! let mut qc = QuantumCircuit::new();
//! let q = qc.add_register("q", 1);
//! let c = qc.add_classical_register("c", 1);
//! qc.h(q);
//! qc.measure(q, c);
//!
//! let result = provider.run(&qc, 1024).unwrap();
//! println!("{:?}", result.counts);
//! ```

use std::collections::HashMap;
use std::thread;
use std::time::Duration;

use serde::{Deserialize, Serialize};

use rusq_core::QuantumCircuit;
use rusq_qasm::{OpenQasm3Generator, QuantumBackend};
use rusq_sim::SimulationResult;

use crate::{JobId, JobStatus, ProviderError, QuantumProvider};

// ─── API Constants ────────────────────────────────────────────────────────

const AUTH_URL: &str = "https://auth.quantum-computing.ibm.com/api/users/loginWithToken";
const RUNTIME_BASE: &str = "https://us-east.quantum-computing.ibm.com/v2";

const DEFAULT_POLL_INTERVAL_SECS: u64 = 5;
const DEFAULT_MAX_POLLS: usize = 120; // 10 minutes max

// ─── Request / Response DTOs ─────────────────────────────────────────────

#[derive(Serialize)]
struct LoginRequest<'a> {
    #[serde(rename = "apiToken")]
    api_token: &'a str,
}

#[derive(Deserialize)]
struct LoginResponse {
    id: String, // session access token
}

#[derive(Serialize)]
struct JobSubmitRequest<'a> {
    program_id: &'a str,
    backend: &'a str,
    hub: &'a str,
    group: &'a str,
    project: &'a str,
    params: SamplerParams,
}

#[derive(Serialize)]
struct SamplerParams {
    /// List of (circuit_qasm, shots) tuples — one per pub.
    pubs: Vec<(String, usize)>,
}

#[derive(Deserialize)]
struct JobSubmitResponse {
    id: String,
}

#[derive(Deserialize)]
struct JobStatusResponse {
    state: JobStateDto,
    #[serde(default)]
    #[allow(dead_code)]
    reason_code: Option<u32>,
    #[serde(default)]
    reason: Option<String>,
}

#[derive(Deserialize)]
struct JobStateDto {
    status: String, // "Queued", "Running", "Done", "Error", "Cancelled"
}

#[derive(Deserialize)]
struct JobResultsResponse {
    results: Vec<PubResult>,
}

#[derive(Deserialize)]
struct PubResult {
    data: PubData,
    metadata: PubMetadata,
}

#[derive(Deserialize)]
struct PubData {
    // Classical register name → bit array info
    // IBM may return different register names; we take the first one found.
    #[serde(flatten)]
    registers: HashMap<String, RegisterData>,
}

#[derive(Deserialize)]
struct RegisterData {
    /// Per-shot results as hex strings, e.g. ["0x0", "0x3", "0x0", ...]
    #[serde(default)]
    samples: Vec<String>,
    /// Number of classical bits in this register
    #[serde(default)]
    num_bits: usize,
}

#[derive(Deserialize)]
struct PubMetadata {
    #[serde(default)]
    shots: usize,
}

// ─── IbmQuantumProvider ───────────────────────────────────────────────────

/// IBM Quantum cloud backend via the Qiskit Runtime REST API.
///
/// Converts circuits to OpenQASM 3.0, submits them to the Sampler primitive,
/// polls for completion, and parses the histogram results.
pub struct IbmQuantumProvider {
    api_token: String,
    backend: String,
    hub: String,
    group: String,
    project: String,
    poll_interval: Duration,
    max_polls: usize,
    client: reqwest::blocking::Client,
}

impl IbmQuantumProvider {
    /// Create a provider targeting `backend` (e.g. `"ibm_brisbane"`).
    ///
    /// Uses the default IBM Quantum open-access hub/group/project.
    pub fn new(api_token: impl Into<String>, backend: impl Into<String>) -> Self {
        Self {
            api_token:     api_token.into(),
            backend:       backend.into(),
            hub:           "ibm-q".into(),
            group:         "open".into(),
            project:       "main".into(),
            poll_interval: Duration::from_secs(DEFAULT_POLL_INTERVAL_SECS),
            max_polls:     DEFAULT_MAX_POLLS,
            client:        reqwest::blocking::Client::new(),
        }
    }

    /// Override the hub / group / project (for premium accounts).
    pub fn with_instance(
        mut self,
        hub: impl Into<String>,
        group: impl Into<String>,
        project: impl Into<String>,
    ) -> Self {
        self.hub     = hub.into();
        self.group   = group.into();
        self.project = project.into();
        self
    }

    /// Override the job polling interval.
    pub fn with_poll_interval(mut self, secs: u64) -> Self {
        self.poll_interval = Duration::from_secs(secs);
        self
    }

    /// Override the maximum number of polling attempts before timing out.
    pub fn with_max_polls(mut self, n: usize) -> Self {
        self.max_polls = n;
        self
    }

    // ── Internal ─────────────────────────────────────────────────────────

    /// Exchange the IBM API token for a short-lived session access token.
    fn access_token(&self) -> Result<String, ProviderError> {
        let resp: LoginResponse = self.client
            .post(AUTH_URL)
            .json(&LoginRequest { api_token: &self.api_token })
            .send()
            .map_err(ProviderError::Http)?
            .error_for_status()
            .map_err(|e| ProviderError::Auth(e.to_string()))?
            .json()
            .map_err(ProviderError::Http)?;
        Ok(resp.id)
    }

    fn jobs_url(&self) -> String {
        format!("{}/jobs", RUNTIME_BASE)
    }

    fn job_url(&self, job_id: &str) -> String {
        format!("{}/jobs/{}", RUNTIME_BASE, job_id)
    }

    fn results_url(&self, job_id: &str) -> String {
        format!("{}/jobs/{}/results", RUNTIME_BASE, job_id)
    }

    fn parse_job_results(
        &self,
        raw: JobResultsResponse,
        shots: usize,
    ) -> Result<SimulationResult, ProviderError> {
        let pub_result = raw.results.into_iter().next()
            .ok_or_else(|| ProviderError::JobFailed("no result pubs returned".into()))?;

        // Take the first classical register we find
        let reg = pub_result.data.registers.into_values().next()
            .ok_or_else(|| ProviderError::JobFailed("no classical registers in result".into()))?;

        let num_bits = if reg.num_bits > 0 { reg.num_bits } else {
            // Infer from the widest sample
            reg.samples.iter()
                .map(|s| {
                    let v = usize::from_str_radix(s.trim_start_matches("0x"), 16).unwrap_or(0);
                    if v == 0 { 1 } else { (usize::BITS - v.leading_zeros()) as usize }
                })
                .max()
                .unwrap_or(1)
        };

        // Tally shot samples into a count map
        let mut counts: HashMap<String, usize> = HashMap::new();
        for sample in &reg.samples {
            let val = usize::from_str_radix(sample.trim_start_matches("0x"), 16).unwrap_or(0);
            let bits = format!("{:0>width$b}", val, width = num_bits);
            *counts.entry(bits).or_insert(0) += 1;
        }

        let actual_shots = if pub_result.metadata.shots > 0 {
            pub_result.metadata.shots
        } else {
            shots
        };

        Ok(SimulationResult { counts, shots: actual_shots, num_bits })
    }
}

impl QuantumProvider for IbmQuantumProvider {
    fn submit(&self, circuit: &QuantumCircuit, shots: usize) -> Result<JobId, ProviderError> {
        let qasm = OpenQasm3Generator
            .generate(circuit)
            .map_err(|e| ProviderError::Compilation(e))?;

        let token = self.access_token()?;

        let body = JobSubmitRequest {
            program_id: "sampler",
            backend:    &self.backend,
            hub:        &self.hub,
            group:      &self.group,
            project:    &self.project,
            params:     SamplerParams { pubs: vec![(qasm, shots)] },
        };

        let resp: JobSubmitResponse = self.client
            .post(&self.jobs_url())
            .bearer_auth(&token)
            .json(&body)
            .send()
            .map_err(ProviderError::Http)?
            .error_for_status()
            .map_err(|e| ProviderError::Submission(e.to_string()))?
            .json()
            .map_err(ProviderError::Http)?;

        Ok(JobId(resp.id))
    }

    fn status(&self, job_id: &JobId) -> Result<JobStatus, ProviderError> {
        let token = self.access_token()?;

        let resp: JobStatusResponse = self.client
            .get(&self.job_url(&job_id.0))
            .bearer_auth(&token)
            .send()
            .map_err(ProviderError::Http)?
            .error_for_status()
            .map_err(|e| ProviderError::Http(e))?
            .json()
            .map_err(ProviderError::Http)?;

        let status = match resp.state.status.as_str() {
            "Queued"                  => JobStatus::Queued,
            "Running"                 => JobStatus::Running,
            "Done" | "Completed"      => JobStatus::Completed,
            "Cancelled" | "Canceled"  => JobStatus::Cancelled,
            other => {
                let msg = resp.reason.unwrap_or_else(|| other.to_string());
                JobStatus::Failed(msg)
            }
        };

        Ok(status)
    }

    /// Poll until the job is done (or times out) then download and parse results.
    fn result(&self, job_id: &JobId) -> Result<SimulationResult, ProviderError> {
        for attempt in 0..self.max_polls {
            let st = self.status(job_id)?;
            match st {
                JobStatus::Completed => break,
                JobStatus::Failed(msg) => return Err(ProviderError::JobFailed(msg)),
                JobStatus::Cancelled => return Err(ProviderError::JobFailed("job cancelled".into())),
                JobStatus::Queued | JobStatus::Running => {
                    if attempt + 1 < self.max_polls {
                        thread::sleep(self.poll_interval);
                    }
                }
            }
        }

        // Verify it really completed (handles the case where we exhausted polls)
        if !matches!(self.status(job_id)?, JobStatus::Completed) {
            return Err(ProviderError::Timeout(job_id.to_string()));
        }

        let token = self.access_token()?;
        let raw: JobResultsResponse = self.client
            .get(&self.results_url(&job_id.0))
            .bearer_auth(&token)
            .send()
            .map_err(ProviderError::Http)?
            .error_for_status()
            .map_err(|e| ProviderError::Http(e))?
            .json()
            .map_err(ProviderError::Http)?;

        self.parse_job_results(raw, 0)
    }
}

// ─── Unit Tests ───────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_hex_samples() {
        // Simulate IBM result parsing directly
        let raw = JobResultsResponse {
            results: vec![PubResult {
                data: PubData {
                    registers: {
                        let mut m = HashMap::new();
                        m.insert("c".to_string(), RegisterData {
                            samples: vec!["0x0".into(), "0x3".into(), "0x0".into(), "0x3".into()],
                            num_bits: 2,
                        });
                        m
                    },
                },
                metadata: PubMetadata { shots: 4 },
            }],
        };
        let provider = IbmQuantumProvider::new("token", "ibm_test");
        let result = provider.parse_job_results(raw, 4).unwrap();
        assert_eq!(result.counts.get("00"), Some(&2));
        assert_eq!(result.counts.get("11"), Some(&2));
        assert_eq!(result.shots, 4);
        assert_eq!(result.num_bits, 2);
    }

    #[test]
    fn test_parse_empty_results_error() {
        let raw = JobResultsResponse { results: vec![] };
        let provider = IbmQuantumProvider::new("token", "ibm_test");
        assert!(provider.parse_job_results(raw, 0).is_err());
    }

    #[test]
    fn test_provider_builder() {
        let p = IbmQuantumProvider::new("tok", "ibm_brisbane")
            .with_instance("my-hub", "my-group", "my-project")
            .with_poll_interval(2)
            .with_max_polls(30);
        assert_eq!(p.hub, "my-hub");
        assert_eq!(p.max_polls, 30);
        assert_eq!(p.poll_interval, Duration::from_secs(2));
    }
}

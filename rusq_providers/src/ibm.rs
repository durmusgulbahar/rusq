//! IBM Quantum provider — the IBM Quantum Platform REST API on IBM Cloud
//! (`quantum.cloud.ibm.com`, the platform that replaced IBM Quantum Classic in July 2025).
//!
//! ## Credentials
//! You need an **IBM Cloud API key** and the **CRN of your Qiskit Runtime instance**
//! (both shown on <https://quantum.cloud.ibm.com/>).
//! The API key is exchanged for a short-lived IAM bearer token, which is cached
//! and refreshed shortly before it expires.
//!
//! ## Circuits must match the device
//! IBM hardware rejects circuits that are not written in the device's native
//! gate set and connectivity ("ISA circuits"). Rusq does not yet translate to
//! native gates, so for now submit circuits that already use them, e.g. after
//! routing with `rusq_transpile` and using only gates the backend supports.
//!
//! ## Not yet verified against a live account
//! Endpoints, headers, the job body and status values follow IBM's REST API
//! reference. The results format (hex `samples` per classical register) and
//! the use of `options.default_shots` still need confirming with a real job.
//!
//! ## Example
//! ```no_run
//! use rusq_providers::{IbmQuantumProvider, QuantumProvider};
//! use rusq_core::QuantumCircuit;
//!
//! let provider = IbmQuantumProvider::new("MY_API_KEY", "crn:v1:bluemix:...", "ibm_torino");
//!
//! let mut qc = QuantumCircuit::new();
//! qc.add_register("q", 1);
//! qc.x(0);
//! qc.measure_all();
//!
//! let result = provider.run(&qc, 1024).unwrap();
//! println!("{:?}", result.counts);
//! ```

use std::collections::HashMap;
use std::sync::Mutex;
use std::thread;
use std::time::{Duration, Instant};

use serde::Deserialize;
use serde_json::{Value, json};

use rusq_core::QuantumCircuit;
use rusq_qasm::{OpenQasm3Generator, QuantumBackend};
use rusq_sim::SimulationResult;

use crate::{JobId, JobStatus, ProviderError, QuantumProvider, hex_to_bits};

// ─── API Constants ────────────────────────────────────────────────────────

const IAM_URL: &str = "https://iam.cloud.ibm.com/identity/token";
const API_BASE: &str = "https://quantum.cloud.ibm.com/api/v1";
/// Value of the required `IBM-API-Version` header (a date, per IBM's API reference).
const API_VERSION: &str = "2026-04-15";

const DEFAULT_POLL_INTERVAL_SECS: u64 = 5;
const DEFAULT_MAX_POLLS: usize = 120; // 10 minutes max
/// Refresh the IAM token this long before it expires.
const TOKEN_MARGIN: Duration = Duration::from_secs(60);

// ─── Response DTOs ────────────────────────────────────────────────────────

#[derive(Deserialize)]
struct IamTokenResponse {
    access_token: String,
    expires_in: u64,
}

#[derive(Deserialize)]
struct JobCreated {
    id: String,
}

#[derive(Deserialize)]
struct JobDetails {
    status: String,
    #[serde(default)]
    state: Option<JobState>,
}

#[derive(Deserialize)]
struct JobState {
    #[serde(default)]
    reason: Option<String>,
}

#[derive(Deserialize)]
struct JobResults {
    results: Vec<PubResult>,
}

#[derive(Deserialize)]
struct PubResult {
    /// Classical register name → samples
    data: HashMap<String, RegisterData>,
}

#[derive(Deserialize)]
struct RegisterData {
    /// One hex string per shot, e.g. ["0x0", "0x3", ...]
    samples: Vec<String>,
    num_bits: usize,
}

// ─── IbmQuantumProvider ───────────────────────────────────────────────────

/// IBM Quantum hardware via the IBM Quantum Platform REST API (Sampler V2).
///
/// Converts circuits to OpenQASM 3.0, submits them to the Sampler primitive,
/// polls until the job finishes, and converts the samples to Rusq bit strings.
pub struct IbmQuantumProvider {
    api_key: String,
    instance_crn: String,
    backend: String,
    poll_interval: Duration,
    max_polls: usize,
    client: reqwest::blocking::Client,
    /// Cached IAM bearer token and the moment it expires.
    token: Mutex<Option<(String, Instant)>>,
}

impl IbmQuantumProvider {
    /// Create a provider for `backend` (e.g. `"ibm_torino"`) on the Qiskit Runtime
    /// instance identified by `instance_crn`, authenticating with an IBM Cloud API key.
    pub fn new(
        api_key: impl Into<String>,
        instance_crn: impl Into<String>,
        backend: impl Into<String>,
    ) -> Self {
        Self {
            api_key: api_key.into(),
            instance_crn: instance_crn.into(),
            backend: backend.into(),
            poll_interval: Duration::from_secs(DEFAULT_POLL_INTERVAL_SECS),
            max_polls: DEFAULT_MAX_POLLS,
            client: reqwest::blocking::Client::new(),
            token: Mutex::new(None),
        }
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

    /// A valid IAM bearer token, fetching a new one only when needed.
    fn bearer_token(&self) -> Result<String, ProviderError> {
        let mut cached = self.token.lock().unwrap();
        if let Some((token, expires)) = cached.as_ref()
            && Instant::now() + TOKEN_MARGIN < *expires
        {
            return Ok(token.clone());
        }

        let resp: IamTokenResponse = self
            .client
            .post(IAM_URL)
            .form(&[
                ("grant_type", "urn:ibm:params:oauth:grant-type:apikey"),
                ("apikey", self.api_key.as_str()),
            ])
            .send()?
            .error_for_status()
            .map_err(|e| ProviderError::Auth(e.to_string()))?
            .json()?;

        let expires = Instant::now() + Duration::from_secs(resp.expires_in);
        *cached = Some((resp.access_token.clone(), expires));
        Ok(resp.access_token)
    }

    /// GET or POST to the runtime API with all required headers.
    fn request(
        &self,
        method: reqwest::Method,
        path: &str,
    ) -> Result<reqwest::blocking::RequestBuilder, ProviderError> {
        Ok(self
            .client
            .request(method, format!("{API_BASE}{path}"))
            .bearer_auth(self.bearer_token()?)
            .header("Service-CRN", &self.instance_crn)
            .header("IBM-API-Version", API_VERSION)
            .header("Accept", "application/json"))
    }

    /// JSON body for a Sampler V2 job running `circuit` for `shots` shots.
    ///
    /// All classical registers are merged into one register `c`, so IBM returns
    /// every bit of the circuit in a single, correctly ordered sample.
    fn job_body(&self, circuit: &QuantumCircuit, shots: usize) -> Result<Value, ProviderError> {
        let mut flat = circuit.clone();
        flat.classical_registers.clear();
        let qasm = OpenQasm3Generator
            .generate(&flat)
            .map_err(ProviderError::Compilation)?;

        Ok(json!({
            "program_id": "sampler",
            "backend": self.backend,
            "params": {
                "pubs": [[qasm]],
                "options": { "default_shots": shots },
                "version": 2
            }
        }))
    }
}

/// Map IBM's job `status` string to a [`JobStatus`].
fn parse_status(details: JobDetails) -> JobStatus {
    match details.status.as_str() {
        "Queued" => JobStatus::Queued,
        "Running" => JobStatus::Running,
        "Completed" => JobStatus::Completed,
        s if s.starts_with("Cancelled") => JobStatus::Cancelled,
        other => JobStatus::Failed(
            details
                .state
                .and_then(|st| st.reason)
                .unwrap_or_else(|| other.to_string()),
        ),
    }
}

/// Convert IBM Sampler results (single merged register `c`) into counts.
fn parse_results(raw: JobResults) -> Result<SimulationResult, ProviderError> {
    let mut pub_result = raw
        .results
        .into_iter()
        .next()
        .ok_or_else(|| ProviderError::JobFailed("no results returned".into()))?;

    let reg = match pub_result.data.remove("c") {
        Some(reg) => reg,
        None if pub_result.data.len() == 1 => pub_result.data.into_values().next().unwrap(),
        None => {
            let mut names: Vec<_> = pub_result.data.keys().cloned().collect();
            names.sort();
            return Err(ProviderError::JobFailed(format!(
                "expected one classical register `c`, got {names:?}"
            )));
        }
    };

    let mut counts = HashMap::new();
    for sample in &reg.samples {
        let bits = hex_to_bits(sample, reg.num_bits)
            .ok_or_else(|| ProviderError::JobFailed(format!("bad sample {sample:?}")))?;
        *counts.entry(bits).or_insert(0) += 1;
    }

    Ok(SimulationResult {
        counts,
        shots: reg.samples.len(),
        num_bits: reg.num_bits,
    })
}

/// The API path of a job. The id goes into the URL as it is, so one such as `../backends`
/// or `x?y` would call something else.
fn job_path(job_id: &JobId) -> Result<String, ProviderError> {
    let id = &job_id.0;
    if id.is_empty()
        || !id
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b == b'-' || b == b'_')
    {
        return Err(ProviderError::InvalidJobId(id.clone()));
    }
    Ok(format!("/jobs/{id}"))
}

impl QuantumProvider for IbmQuantumProvider {
    fn submit(&self, circuit: &QuantumCircuit, shots: usize) -> Result<JobId, ProviderError> {
        let body = self.job_body(circuit, shots)?;
        let created: JobCreated = self
            .request(reqwest::Method::POST, "/jobs")?
            .json(&body)
            .send()?
            .error_for_status()
            .map_err(|e| ProviderError::Submission(e.to_string()))?
            .json()?;
        Ok(JobId(created.id))
    }

    fn status(&self, job_id: &JobId) -> Result<JobStatus, ProviderError> {
        let details: JobDetails = self
            .request(reqwest::Method::GET, &job_path(job_id)?)?
            .send()?
            .error_for_status()?
            .json()?;
        Ok(parse_status(details))
    }

    /// Poll until the job is done (or times out), then download and parse results.
    fn result(&self, job_id: &JobId) -> Result<SimulationResult, ProviderError> {
        for attempt in 0..self.max_polls {
            match self.status(job_id)? {
                JobStatus::Completed => {
                    let raw: JobResults = self
                        .request(
                            reqwest::Method::GET,
                            &format!("{}/results", job_path(job_id)?),
                        )?
                        .send()?
                        .error_for_status()?
                        .json()?;
                    return parse_results(raw);
                }
                JobStatus::Failed(msg) => return Err(ProviderError::JobFailed(msg)),
                JobStatus::Cancelled => {
                    return Err(ProviderError::JobFailed("job cancelled".into()));
                }
                JobStatus::Queued | JobStatus::Running => {
                    if attempt + 1 < self.max_polls {
                        thread::sleep(self.poll_interval);
                    }
                }
            }
        }
        Err(ProviderError::Timeout(job_id.to_string()))
    }
}

// ─── Unit Tests ───────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn job_ids_stay_one_path_segment() {
        for id in ["d1a2b3c4e5f6", "9f3c-ab_12"] {
            assert_eq!(job_path(&JobId(id.into())).unwrap(), format!("/jobs/{id}"));
        }
        for id in [
            "",
            "..",
            "../backends",
            "a/b",
            "a?b=c",
            "a#b",
            "a%2e",
            "a b",
            "a\r\nX: y",
            "é",
        ] {
            let e = job_path(&JobId(id.into())).unwrap_err();
            assert!(matches!(e, ProviderError::InvalidJobId(_)), "{id:?}: {e}");
        }
    }

    fn results(json: Value) -> JobResults {
        serde_json::from_value(json).unwrap()
    }

    #[test]
    fn test_parse_results_uses_rusq_bit_order() {
        // c[0] = 1, c[1] = 0  →  hex 0x1  →  Rusq "10"
        let raw = results(json!({
            "results": [{ "data": { "c": {
                "samples": ["0x1", "0x1", "0x0", "0x3"],
                "num_bits": 2
            }}}]
        }));
        let r = parse_results(raw).unwrap();
        assert_eq!(r.counts.get("10"), Some(&2));
        assert_eq!(r.counts.get("00"), Some(&1));
        assert_eq!(r.counts.get("11"), Some(&1));
        assert_eq!(r.shots, 4);
    }

    #[test]
    fn test_parse_results_rejects_ambiguous_registers() {
        let raw = results(json!({
            "results": [{ "data": {
                "syndrome": { "samples": ["0x0"], "num_bits": 2 },
                "result":   { "samples": ["0x1"], "num_bits": 3 }
            }}]
        }));
        assert!(parse_results(raw).is_err());
    }

    #[test]
    fn test_parse_results_errors() {
        assert!(parse_results(results(json!({ "results": [] }))).is_err());
        let bad = results(json!({
            "results": [{ "data": { "c": { "samples": ["0xZZ"], "num_bits": 1 }}}]
        }));
        assert!(parse_results(bad).is_err());
    }

    #[test]
    fn test_parse_status() {
        let st = |s: &str| parse_status(serde_json::from_value(json!({ "status": s })).unwrap());
        assert_eq!(st("Queued"), JobStatus::Queued);
        assert_eq!(st("Running"), JobStatus::Running);
        assert_eq!(st("Completed"), JobStatus::Completed);
        assert_eq!(st("Cancelled"), JobStatus::Cancelled);
        assert_eq!(st("Cancelled - Ran too long"), JobStatus::Cancelled);
        let failed: JobDetails = serde_json::from_value(
            json!({ "status": "Failed", "state": { "status": "Failed", "reason": "boom" } }),
        )
        .unwrap();
        assert_eq!(parse_status(failed), JobStatus::Failed("boom".into()));
    }

    /// Several classical registers are merged into a single `c` register in the QASM.
    #[test]
    fn test_job_body_merges_classical_registers() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 2);
        let syn = qc.add_classical_register("syndrome", 1);
        let res = qc.add_classical_register("result", 2);
        qc.measure(0, syn);
        qc.measure(1, res + 1);

        let provider = IbmQuantumProvider::new("key", "crn:test", "ibm_test");
        let body = provider.job_body(&qc, 512).unwrap();
        let qasm = body["params"]["pubs"][0][0].as_str().unwrap();
        assert!(qasm.contains("bit[3] c;"), "{qasm}");
        assert!(qasm.contains("c[2] = measure q[1];"), "{qasm}");
        assert!(!qasm.contains("syndrome"), "{qasm}");
        assert_eq!(body["params"]["version"], 2);
        assert_eq!(body["params"]["options"]["default_shots"], 512);
        assert_eq!(body["program_id"], "sampler");
        assert_eq!(body["backend"], "ibm_test");
    }

    #[test]
    fn test_job_body_rejects_invalid_circuit() {
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 1);
        qc.x(4);
        let provider = IbmQuantumProvider::new("key", "crn:test", "ibm_test");
        assert!(provider.job_body(&qc, 1).is_err());
    }

    #[test]
    fn test_provider_builder() {
        let p = IbmQuantumProvider::new("key", "crn:test", "ibm_torino")
            .with_poll_interval(2)
            .with_max_polls(30);
        assert_eq!(p.instance_crn, "crn:test");
        assert_eq!(p.max_polls, 30);
        assert_eq!(p.poll_interval, Duration::from_secs(2));
    }
}

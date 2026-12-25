//! IBM Quantum provider — the IBM Quantum Platform REST API on IBM Cloud
//! (`quantum.cloud.ibm.com`, the platform that replaced IBM Quantum Classic in July 2025).
//!
//! ## Credentials
//! You need an **IBM Cloud API key** and the **CRN of your Qiskit Runtime instance**
//! (both shown on <https://quantum.cloud.ibm.com/>).
//! The API key is exchanged for a short-lived IAM bearer token, which is cached
//! and refreshed shortly before it expires.
//!
//! ## Any circuit can be submitted
//! IBM hardware rejects circuits that are not written in the device's own gates and
//! connections ("ISA circuits"). [`IbmQuantumProvider`] asks for the configuration of the
//! device and translates with [`rusq_transpile::for_device`], which also chooses the qubits.
//! It looks only at the connections, not at the error rates of the qubits. To choose them
//! yourself, write the circuit with their numbers and with gates only on connected qubits:
//! then they stay. Noise channels and free parameters are errors.
//!
//! ## Not yet verified against a live account
//! Endpoints, headers, bodies and status values follow IBM's REST API reference and its
//! Sampler guide; translated circuits pass the check of `qiskit-ibm-runtime`. A real job
//! has not been run yet.
//!
//! ## Example
//! ```no_run
//! use rusq_providers::{IbmQuantumProvider, QuantumProvider};
//! use rusq_core::QuantumCircuit;
//!
//! let provider = IbmQuantumProvider::new("MY_API_KEY", "crn:v1:bluemix:...", "ibm_fez");
//!
//! let mut qc = QuantumCircuit::new();
//! qc.add_register("q", 2);
//! qc.h(0);
//! qc.cx(0, 1);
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

use rusq_core::{Gate, QuantumCircuit, RusqError};
use rusq_qasm::{DeviceQasm3Generator, QuantumBackend};
use rusq_sim::SimulationResult;
use rusq_transpile::{CouplingMap, TwoQubitGate, for_device};

use crate::{JobId, JobStatus, ProviderError, QuantumProvider, hex_to_bits};

// ─── API Constants ────────────────────────────────────────────────────────

const IAM_URL: &str = "https://iam.cloud.ibm.com/identity/token";
const API_BASE: &str = "https://quantum.cloud.ibm.com/api/v1";
const API_BASE_EU: &str = "https://eu-de.quantum.cloud.ibm.com/api/v1";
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

/// What a device can do (`/backends/{id}/configuration`).
#[derive(Deserialize)]
struct Configuration {
    n_qubits: usize,
    basis_gates: Vec<String>,
    coupling_map: Vec<[usize; 2]>,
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
/// Translates circuits for the device, submits them to the Sampler primitive as
/// OpenQASM 3.0, polls until the job finishes, and converts the samples to Rusq bit strings.
pub struct IbmQuantumProvider {
    api_key: String,
    instance_crn: String,
    backend: String,
    iam_url: String,
    api_base: String,
    poll_interval: Duration,
    max_polls: usize,
    client: reqwest::blocking::Client,
    /// Cached IAM bearer token and the moment it expires.
    token: Mutex<Option<(String, Instant)>>,
}

impl IbmQuantumProvider {
    /// Create a provider for `backend` (e.g. `"ibm_fez"`) on the Qiskit Runtime
    /// instance identified by `instance_crn`, authenticating with an IBM Cloud API key.
    pub fn new(
        api_key: impl Into<String>,
        instance_crn: impl Into<String>,
        backend: impl Into<String>,
    ) -> Self {
        let instance_crn = instance_crn.into();
        // Part 6 of a CRN is the region; instances in Frankfurt have their own address.
        let api_base = match instance_crn.split(':').nth(5) {
            Some("eu-de") => API_BASE_EU,
            _ => API_BASE,
        };
        Self {
            api_key: api_key.into(),
            instance_crn,
            backend: backend.into(),
            iam_url: IAM_URL.into(),
            api_base: api_base.into(),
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
            .post(&self.iam_url)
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
            .request(method, format!("{}{path}", self.api_base))
            .bearer_auth(self.bearer_token()?)
            .header("Service-CRN", &self.instance_crn)
            .header("IBM-API-Version", API_VERSION)
            .header("Accept", "application/json"))
    }

    /// The connections of the device and its two-qubit gate, as they are now.
    fn device(&self) -> Result<(CouplingMap, TwoQubitGate), ProviderError> {
        if !is_path_segment(&self.backend) {
            return Err(ProviderError::Device(format!(
                "{:?} is not the name of a device",
                self.backend
            )));
        }
        let path = format!("/backends/{}/configuration", self.backend);
        let configuration: Configuration = self
            .request(reqwest::Method::GET, &path)?
            .send()?
            .error_for_status()?
            .json()?;
        read_configuration(&configuration)
    }

    /// JSON body for a Sampler V2 job running `circuit`, which is already translated for
    /// the device, for `shots` shots.
    ///
    /// All classical registers are merged into one register `c`, so IBM returns
    /// every bit of the circuit in a single, correctly ordered sample.
    fn job_body(&self, circuit: &QuantumCircuit, shots: usize) -> Result<Value, ProviderError> {
        let mut flat = circuit.clone();
        flat.classical_registers.clear();
        let qasm = DeviceQasm3Generator.generate(&flat)?;

        Ok(json!({
            "program_id": "sampler",
            "backend": self.backend,
            "params": {
                "pubs": [[qasm, null, shots]],
                "version": 2
            }
        }))
    }
}

fn read_configuration(c: &Configuration) -> Result<(CouplingMap, TwoQubitGate), ProviderError> {
    let has = |name: &str| c.basis_gates.iter().any(|g| g == name);
    let two_qubit = match (["rz", "sx", "x"].into_iter().all(has), has("cz"), has("cx")) {
        (true, true, _) => TwoQubitGate::Cz,
        (true, false, true) => TwoQubitGate::Cx,
        _ => {
            return Err(ProviderError::Device(format!(
                "its gates are {:?}, needed are rz, sx, x and cz or cx",
                c.basis_gates
            )));
        }
    };
    let mut coupling_map = CouplingMap::new(c.n_qubits);
    for &[a, b] in &c.coupling_map {
        if a.max(b) >= c.n_qubits {
            return Err(ProviderError::Device(format!(
                "it connects the qubits {a} and {b} but has only {}",
                c.n_qubits
            )));
        }
        coupling_map.add_edge(a, b);
    }
    Ok((coupling_map, two_qubit))
}

/// Fails if a device cannot run the circuit in any translation. (Noise channels would be
/// comments in OpenQASM, and the job would run without them.)
fn check_runs_on_hardware(circuit: &QuantumCircuit) -> Result<(), RusqError> {
    fn noise(gates: &[Gate]) -> Option<&Gate> {
        gates.iter().find_map(|g| match g {
            Gate::If { then_branch, .. } => noise(then_branch),
            g => g.is_noise().then_some(g),
        })
    }
    circuit.validate()?;
    if let Some(gate) = noise(&circuit.instructions) {
        let name = gate.name();
        return Err(RusqError::UnsupportedGate(format!("{name} on hardware")));
    }
    match circuit.parameters().into_iter().next() {
        Some(p) => Err(RusqError::UnboundParameter(p.name)),
        None => Ok(()),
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

/// Names go into the URL as they are, so one such as `../backends` or `x?y` would call
/// something else.
fn is_path_segment(name: &str) -> bool {
    let allowed = |b: u8| b.is_ascii_alphanumeric() || b == b'-' || b == b'_';
    !name.is_empty() && name.bytes().all(allowed)
}

/// The API path of a job.
fn job_path(job_id: &JobId) -> Result<String, ProviderError> {
    match is_path_segment(&job_id.0) {
        true => Ok(format!("/jobs/{}", job_id.0)),
        false => Err(ProviderError::InvalidJobId(job_id.0.clone())),
    }
}

impl QuantumProvider for IbmQuantumProvider {
    fn submit(&self, circuit: &QuantumCircuit, shots: usize) -> Result<JobId, ProviderError> {
        check_runs_on_hardware(circuit)?;
        let (coupling_map, two_qubit) = self.device()?;
        let native = for_device(circuit, coupling_map, two_qubit)?.circuit;
        let body = self.job_body(&native, shots)?;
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
        assert!(qasm.contains("c[2] = measure $1;"), "{qasm}");
        assert!(!qasm.contains("syndrome"), "{qasm}");
        assert_eq!(body["params"]["version"], 2);
        assert_eq!(body["params"]["pubs"][0][1], Value::Null);
        assert_eq!(body["params"]["pubs"][0][2], 512);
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
        let p = IbmQuantumProvider::new("key", "crn:test", "ibm_fez")
            .with_poll_interval(2)
            .with_max_polls(30);
        assert_eq!(p.instance_crn, "crn:test");
        assert_eq!(p.max_polls, 30);
        assert_eq!(p.poll_interval, Duration::from_secs(2));
    }

    #[test]
    fn region_of_the_instance() {
        let base = |crn: &str| IbmQuantumProvider::new("key", crn, "ibm_fez").api_base;
        let crn = |region| format!("crn:v1:bluemix:public:quantum-computing:{region}:a/1:2::");
        assert_eq!(base(&crn("us-east")), API_BASE);
        assert_eq!(base(&crn("eu-de")), API_BASE_EU);
        assert_eq!(base("crn:test"), API_BASE);
    }

    fn configuration(gates: &[&str], coupling_map: Value) -> Configuration {
        let json = json!({ "backend_name": "ibm_test", "n_qubits": 4, "basis_gates": gates,
            "coupling_map": coupling_map, "gates": [] });
        serde_json::from_value(json).unwrap()
    }

    #[test]
    fn configurations_of_devices() {
        let line = json!([[0, 1], [1, 0], [1, 2], [2, 1], [2, 3], [3, 2]]);
        let heron = ["cz", "id", "rx", "rz", "rzz", "sx", "x", "xslow"];
        let read = |gates: &[&str], map| read_configuration(&configuration(gates, map));
        let expected = (CouplingMap::linear(4), TwoQubitGate::Cz);
        assert_eq!(read(&heron, line.clone()).unwrap(), expected);
        let older = read(&["id", "rz", "sx", "x", "cx", "reset"], line.clone());
        assert_eq!(older.unwrap(), (CouplingMap::linear(4), TwoQubitGate::Cx));
        for gates in [&["ecr", "id", "rz", "sx", "x"][..], &["cz", "rz", "x"], &[]] {
            let error = read(gates, line.clone()).unwrap_err();
            assert!(matches!(error, ProviderError::Device(_)), "{error}");
        }
        let error = read(&heron, json!([[0, 1], [3, 4]])).unwrap_err();
        assert!(matches!(error, ProviderError::Device(_)), "{error}");
    }

    /// Answers one request after the other with these bodies, and returns the requests.
    fn serve(answers: Vec<Value>) -> (String, thread::JoinHandle<Vec<String>>) {
        use std::io::{BufRead, BufReader, Read, Write};
        let listener = std::net::TcpListener::bind("127.0.0.1:0").unwrap();
        let address = format!("http://{}", listener.local_addr().unwrap());
        let server = thread::spawn(move || {
            let mut requests = Vec::new();
            for answer in answers {
                let (mut stream, _) = listener.accept().unwrap();
                let mut reader = BufReader::new(stream.try_clone().unwrap());
                let mut request = String::new();
                while !request.ends_with("\r\n\r\n") {
                    assert!(reader.read_line(&mut request).unwrap() > 0);
                }
                let length = request.lines().find_map(|line| {
                    let (name, value) = line.split_once(':')?;
                    let is_length = name.eq_ignore_ascii_case("content-length");
                    is_length.then(|| value.trim().parse::<usize>().unwrap())
                });
                let mut body = vec![0; length.unwrap_or(0)];
                reader.read_exact(&mut body).unwrap();
                requests.push(request + &String::from_utf8(body).unwrap());
                let answer = answer.to_string();
                write!(
                    stream,
                    "HTTP/1.1 200 OK\r\nContent-Type: application/json\r\n\
                     Content-Length: {}\r\nConnection: close\r\n\r\n{answer}",
                    answer.len()
                )
                .unwrap();
            }
            requests
        });
        (address, server)
    }

    /// A job from the circuit to the counts, with answers like those in IBM's documentation.
    #[test]
    fn a_job_from_start_to_end() {
        let (address, server) = serve(vec![
            json!({ "access_token": "TOKEN", "expires_in": 3600, "token_type": "Bearer" }),
            json!({ "backend_name": "ibm_test", "n_qubits": 4, "coords": [[1, 1]],
                "basis_gates": ["cz", "id", "rx", "rz", "rzz", "sx", "x", "xslow"],
                "coupling_map": [[0, 1], [1, 0], [1, 2], [2, 1], [2, 3], [3, 2]] }),
            json!({ "id": "c5dge2d3rn7breq27i9g", "backend": "ibm_test" }),
            json!({ "id": "c5dge2d3rn7breq27i9g", "status": "Queued" }),
            json!({ "id": "c5dge2d3rn7breq27i9g", "status": "Completed",
                "state": { "status": "Completed" } }),
            json!({ "results": [{ "data": { "c": {
                "samples": ["0x0", "0x3", "0x3"], "num_bits": 2 } }, "metadata": {} }] }),
        ]);
        let mut provider =
            IbmQuantumProvider::new("KEY", "crn:test", "ibm_test").with_poll_interval(0);
        provider.iam_url = format!("{address}/identity/token");
        provider.api_base = format!("{address}/api/v1");

        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 3);
        qc.add_classical_register("first", 1);
        qc.add_classical_register("second", 1);
        qc.h(0);
        qc.cx(0, 2);
        qc.measure(0, 0);
        qc.measure(2, 1);
        let result = provider.run(&qc, 3).unwrap();
        assert_eq!(
            result.counts,
            HashMap::from([("00".into(), 1), ("11".into(), 2)])
        );

        let requests = server.join().unwrap();
        let first_lines: Vec<&str> = requests.iter().map(|r| r.lines().next().unwrap()).collect();
        let job = "GET /api/v1/jobs/c5dge2d3rn7breq27i9g HTTP/1.1";
        assert_eq!(
            first_lines,
            [
                "POST /identity/token HTTP/1.1",
                "GET /api/v1/backends/ibm_test/configuration HTTP/1.1",
                "POST /api/v1/jobs HTTP/1.1",
                job,
                job,
                "GET /api/v1/jobs/c5dge2d3rn7breq27i9g/results HTTP/1.1",
            ]
        );
        assert!(requests[0].ends_with("apikey=KEY"), "{}", requests[0]);
        for request in &requests[1..] {
            let head = request.to_ascii_lowercase();
            for header in [
                "authorization: bearer token\r\n",
                "service-crn: crn:test\r\n",
                "ibm-api-version: 2026-04-15\r\n",
            ] {
                assert!(head.contains(header), "{request}");
            }
        }

        // The program is the circuit, in the gates and on the qubits of the device.
        let body: Value = serde_json::from_str(requests[2].lines().last().unwrap()).unwrap();
        assert_eq!(body["params"]["pubs"][0][2], 3);
        let program = body["params"]["pubs"][0][0].as_str().unwrap();
        assert!(!program.contains("qubit["), "{program}");
        let sent = rusq_qasm::parse(program).unwrap();
        let names: Vec<String> = sent.count_ops().into_keys().collect();
        assert_eq!(names, ["cz", "measure", "rz", "sx"]);
        let ideal = rusq_sim::StatevectorSimulator.run(&sent, 1000).unwrap();
        assert!(
            ideal.counts.keys().all(|k| k == "00" || k == "11"),
            "{ideal:?}"
        );
        assert_eq!(ideal.counts.len(), 2);
    }

    /// Nothing is sent for circuits that no device can run.
    #[test]
    fn circuits_that_hardware_cannot_run() {
        type Build<'a> = &'a dyn Fn(&mut QuantumCircuit);
        let mut provider = IbmQuantumProvider::new("key", "crn:test", "ibm_test");
        provider.iam_url = "http://127.0.0.1:1".into();
        let builds: [Build; 4] = [
            &|qc| qc.x(4),
            &|qc| qc.bit_flip(0, 0.1),
            &|qc| {
                let mut body = QuantumCircuit::new();
                body.add_register("q", 1);
                body.phase_flip(0, 0.1);
                qc.if_true(0, body);
            },
            &|qc| qc.rx(0, rusq_core::Parameter::new("theta")),
        ];
        for build in builds {
            let mut qc = QuantumCircuit::new();
            qc.add_register("q", 1);
            qc.add_classical_register("c", 1);
            build(&mut qc);
            let error = provider.submit(&qc, 1).unwrap_err();
            assert!(matches!(error, ProviderError::Circuit(_)), "{error}");
        }
        let provider = IbmQuantumProvider::new("key", "crn:test", "../jobs");
        let error = provider.submit(&QuantumCircuit::new(), 1).unwrap_err();
        assert!(matches!(error, ProviderError::Device(_)), "{error}");
    }
}

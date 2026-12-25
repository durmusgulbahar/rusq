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
//! device and its latest calibration, and translates with [`rusq_transpile::for_device`]: the
//! circuit goes to the qubits where it most likely succeeds, and never to broken ones. To
//! choose the qubits yourself, use [`IbmQuantumProvider::with_layout`]. Noise channels and
//! free parameters are errors.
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
use serde::de::DeserializeOwned;
use serde_json::{Value, json};

use rusq_core::{Gate, QuantumCircuit, RusqError};
use rusq_qasm::{DeviceQasm3Generator, QuantumBackend};
use rusq_sim::SimulationResult;
use rusq_transpile::{CouplingMap, Device, ErrorRates, TwoQubitGate, for_device};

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

/// The latest calibration of a device (`/backends/{id}/properties`).
#[derive(Deserialize, Default)]
#[serde(default)]
struct Properties {
    qubits: Vec<Vec<Parameter>>,
    gates: Vec<GateProperties>,
}

#[derive(Deserialize)]
struct GateProperties {
    gate: String,
    qubits: Vec<usize>,
    parameters: Vec<Parameter>,
}

#[derive(Deserialize)]
struct Parameter {
    name: String,
    value: Option<f64>,
}

#[derive(Deserialize)]
struct DeviceList {
    devices: Vec<ListedDevice>,
}

#[derive(Deserialize)]
struct ListedDevice {
    name: String,
    status: DeviceStatus,
    queue_length: usize,
    #[serde(default)]
    qubits: usize,
}

#[derive(Deserialize)]
struct DeviceStatus {
    name: String,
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

/// One of the devices of an instance.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IbmDevice {
    pub name: String,
    pub num_qubits: usize,
    /// `online`, or for example `paused`.
    pub status: String,
    /// Jobs that wait.
    pub queue_length: usize,
}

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
    layout: Option<Vec<usize>>,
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
            layout: None,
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

    /// Start on these qubits of the device, one for each qubit of the circuit, instead of the
    /// best ones.
    pub fn with_layout(mut self, layout: Vec<usize>) -> Self {
        self.layout = Some(layout);
        self
    }

    /// Use other addresses for the login and for the API, for example those of a test server.
    pub fn with_urls(mut self, login: impl Into<String>, api: impl Into<String>) -> Self {
        self.iam_url = login.into();
        self.api_base = api.into();
        self
    }

    /// The devices of the instance.
    pub fn devices(&self) -> Result<Vec<IbmDevice>, ProviderError> {
        let list: DeviceList = self.get("/backends")?;
        let devices = list.devices.into_iter().map(|d| IbmDevice {
            name: d.name,
            num_qubits: d.qubits,
            status: d.status.name,
            queue_length: d.queue_length,
        });
        Ok(devices.collect())
    }

    /// The gates and connections of the device, and its error rates in the latest calibration.
    pub fn device(&self) -> Result<Device, ProviderError> {
        if !is_path_segment(&self.backend) {
            return Err(ProviderError::Device(format!(
                "{:?} is not the name of a device",
                self.backend
            )));
        }
        let path = format!("/backends/{}", self.backend);
        let configuration = self.get(&format!("{path}/configuration"))?;
        let mut device = read_configuration(&configuration)?;
        let properties: Properties = self.get(&format!("{path}/properties"))?;
        device.errors = read_errors(&properties, device.two_qubit);
        Ok(device)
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

        let request = self.client.post(&self.iam_url).form(&[
            ("grant_type", "urn:ibm:params:oauth:grant-type:apikey"),
            ("apikey", self.api_key.as_str()),
        ]);
        let resp: IamTokenResponse = answer(request).map_err(|e| match e {
            ProviderError::Refused(why) => ProviderError::Auth(why),
            other => other,
        })?;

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

    fn get<T: DeserializeOwned>(&self, path: &str) -> Result<T, ProviderError> {
        answer(self.request(reqwest::Method::GET, path)?)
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

/// Sends the request and reads the answer. If IBM refuses, the error is what IBM says.
fn answer<T: DeserializeOwned>(
    request: reqwest::blocking::RequestBuilder,
) -> Result<T, ProviderError> {
    let response = request.send()?;
    let status = response.status();
    if !status.is_success() {
        let text = response.text().unwrap_or_default();
        return Err(ProviderError::Refused(format!("{status}: {text}")));
    }
    Ok(response.json()?)
}

fn read_configuration(c: &Configuration) -> Result<Device, ProviderError> {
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
    Ok(Device::new(coupling_map, two_qubit))
}

/// `None` if there is no calibration. Parts that are not in it, or not operational, count as
/// broken.
fn read_errors(properties: &Properties, two_qubit: TwoQubitGate) -> Option<ErrorRates> {
    if properties.qubits.is_empty() && properties.gates.is_empty() {
        return None;
    }
    let read = |parameters: &[Parameter], name: &str| -> Option<f64> {
        let find = |name| parameters.iter().find(|p| p.name == name);
        let works = find("operational").is_none_or(|p| p.value != Some(0.0));
        find(name)?.value.filter(|_| works)
    };
    let two_qubit = match two_qubit {
        TwoQubitGate::Cz => "cz",
        TwoQubitGate::Cx => "cx",
    };
    let mut errors = ErrorRates::default();
    for (q, parameters) in properties.qubits.iter().enumerate() {
        errors
            .readout
            .extend(read(parameters, "readout_error").map(|e| (q, e)));
    }
    for gate in &properties.gates {
        // What is not known counts as an error of 1.
        let error = read(&gate.parameters, "gate_error").unwrap_or(1.0);
        match gate.qubits[..] {
            [q] if gate.gate == "sx" => {
                errors.one_qubit.insert(q, error);
            }
            // Both directions can be listed: the worse one counts.
            [a, b] if gate.gate == two_qubit => {
                let known = errors.two_qubit.entry((a.min(b), a.max(b))).or_insert(0.0);
                *known = known.max(error);
            }
            _ => {}
        }
    }
    Some(errors)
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
        let native = for_device(circuit, &self.device()?, self.layout.as_deref())?.circuit;
        let body = self.job_body(&native, shots)?;
        let request = self.request(reqwest::Method::POST, "/jobs")?;
        let created: JobCreated = answer(request.json(&body))?;
        Ok(JobId(created.id))
    }

    fn status(&self, job_id: &JobId) -> Result<JobStatus, ProviderError> {
        let details: JobDetails = self.get(&job_path(job_id)?)?;
        Ok(parse_status(details))
    }

    /// Poll until the job is done (or times out), then download and parse results.
    fn result(&self, job_id: &JobId) -> Result<SimulationResult, ProviderError> {
        for attempt in 0..self.max_polls {
            match self.status(job_id)? {
                JobStatus::Completed => {
                    let raw = self.get(&format!("{}/results", job_path(job_id)?))?;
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
        let expected = |gate| Device::new(CouplingMap::linear(4), gate);
        let device = read(&heron, line.clone()).unwrap();
        assert_eq!(device, expected(TwoQubitGate::Cz));
        let older = read(&["id", "rz", "sx", "x", "cx", "reset"], line.clone());
        assert_eq!(older.unwrap(), expected(TwoQubitGate::Cx));
        for gates in [&["ecr", "id", "rz", "sx", "x"][..], &["cz", "rz", "x"], &[]] {
            let error = read(gates, line.clone()).unwrap_err();
            assert!(matches!(error, ProviderError::Device(_)), "{error}");
        }
        let error = read(&heron, json!([[0, 1], [3, 4]])).unwrap_err();
        assert!(matches!(error, ProviderError::Device(_)), "{error}");
    }

    fn gate(name: &str, qubits: &[usize], error: Value) -> Value {
        json!({ "gate": name, "qubits": qubits, "name": "any", "parameters": [
            { "date": "2021-07-05T06:44:33Z", "name": "gate_length", "unit": "ns", "value": 84 },
            { "date": "2021-07-05T06:44:33Z", "name": "gate_error", "unit": "", "value": error }] })
    }

    fn qubit(readout_error: f64, operational: f64) -> Value {
        json!([{ "name": "T1", "unit": "us", "value": 48.8 },
            { "name": "readout_error", "unit": "", "value": readout_error },
            { "name": "operational", "unit": "", "value": operational }])
    }

    #[test]
    fn calibrations_of_devices() {
        let read = |json| read_errors(&serde_json::from_value(json).unwrap(), TwoQubitGate::Cz);
        assert_eq!(read(json!({})), None);
        let errors = read(json!({ "backend_name": "ibm_test",
            "qubits": [qubit(0.01, 1.0), qubit(0.02, 0.0), [{ "name": "readout_error", "value": 0.03 }], []],
            "gates": [
                gate("sx", &[0], json!(0.001)), gate("x", &[0], json!(0.5)),
                gate("sx", &[1], json!(null)), gate("rz", &[2], json!(0)),
                gate("cz", &[1, 0], json!(0.004)), gate("cz", &[0, 1], json!(0.003)),
                gate("cz", &[1, 2], json!(1)), gate("rzz", &[2, 3], json!(0.002)),
                gate("cx", &[2, 3], json!(0.002)),
                { "gate": "cz", "qubits": [2, 3], "parameters": [
                    { "name": "gate_error", "value": 0.002 }, { "name": "operational", "value": 0 }] },
            ] }));
        let expected = ErrorRates {
            one_qubit: [(0, 0.001), (1, 1.0)].into(),
            readout: [(0, 0.01), (2, 0.03)].into(),
            two_qubit: [((0, 1), 0.004), ((1, 2), 1.0), ((2, 3), 1.0)].into(),
        };
        assert_eq!(errors, Some(expected));
    }

    /// Answers one request after the other with these bodies, and returns the requests.
    fn serve(answers: Vec<Value>) -> (String, thread::JoinHandle<Vec<String>>) {
        serve_with("200 OK", answers)
    }

    fn serve_with(
        last_status: &'static str,
        answers: Vec<Value>,
    ) -> (String, thread::JoinHandle<Vec<String>>) {
        use std::io::{BufRead, BufReader, Read, Write};
        let listener = std::net::TcpListener::bind("127.0.0.1:0").unwrap();
        let address = format!("http://{}", listener.local_addr().unwrap());
        let server = thread::spawn(move || {
            let mut requests = Vec::new();
            let last = answers.len() - 1;
            for (k, answer) in answers.into_iter().enumerate() {
                let status = if k == last { last_status } else { "200 OK" };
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
                    "HTTP/1.1 {status}\r\nContent-Type: application/json\r\n\
                     Content-Length: {}\r\nConnection: close\r\n\r\n{answer}",
                    answer.len()
                )
                .unwrap();
            }
            requests
        });
        (address, server)
    }

    fn line_of_four() -> Value {
        json!({ "backend_name": "ibm_test", "n_qubits": 4, "coords": [[1, 1]],
                "basis_gates": ["cz", "id", "rx", "rz", "rzz", "sx", "x", "xslow"],
                "coupling_map": [[0, 1], [1, 0], [1, 2], [2, 1], [2, 3], [3, 2]] })
    }

    /// The best connection is the one between 0 and 1. (Without the error rates, the circuit goes to 2 and 3.)
    fn calibration_of_four() -> Value {
        json!({ "backend_name": "ibm_test",
                "qubits": [qubit(0.01, 1.0), qubit(0.01, 1.0), qubit(0.01, 1.0), qubit(0.01, 1.0)],
                "gates": [gate("sx", &[0], json!(1e-4)), gate("sx", &[1], json!(1e-4)),
                    gate("sx", &[2], json!(1e-4)), gate("sx", &[3], json!(1e-4)),
                    gate("cz", &[0, 1], json!(0.002)), gate("cz", &[1, 2], json!(1)),
                    gate("cz", &[2, 3], json!(0.01))] })
    }

    /// A job from the circuit to the counts, with answers like those in IBM's documentation.
    #[test]
    fn a_job_from_start_to_end() {
        let (address, server) = serve(vec![
            json!({ "access_token": "TOKEN", "expires_in": 3600, "token_type": "Bearer" }),
            line_of_four(),
            calibration_of_four(),
            json!({ "id": "c5dge2d3rn7breq27i9g", "backend": "ibm_test" }),
            json!({ "id": "c5dge2d3rn7breq27i9g", "status": "Queued" }),
            json!({ "id": "c5dge2d3rn7breq27i9g", "status": "Completed",
                "state": { "status": "Completed" } }),
            json!({ "results": [{ "data": { "c": {
                "samples": ["0x0", "0x3", "0x3"], "num_bits": 2 } }, "metadata": {} }] }),
        ]);
        let provider = IbmQuantumProvider::new("KEY", "crn:test", "ibm_test")
            .with_poll_interval(0)
            .with_urls(
                format!("{address}/identity/token"),
                format!("{address}/api/v1"),
            );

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
                "GET /api/v1/backends/ibm_test/properties HTTP/1.1",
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
        let body: Value = serde_json::from_str(requests[3].lines().last().unwrap()).unwrap();
        assert_eq!(body["params"]["pubs"][0][2], 3);
        let program = body["params"]["pubs"][0][0].as_str().unwrap();
        assert!(!program.contains("qubit["), "{program}");
        assert!(
            program.contains("$0, $1") || program.contains("$1, $0"),
            "{program}"
        );
        assert!(
            !program.contains("$2") && !program.contains("$3"),
            "{program}"
        );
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

    #[test]
    fn a_layout_from_the_user_stays() {
        let (address, server) = serve(vec![
            json!({ "access_token": "TOKEN", "expires_in": 3600 }),
            line_of_four(),
            calibration_of_four(),
            json!({ "id": "abc" }),
        ]);
        let provider = IbmQuantumProvider::new("KEY", "crn:test", "ibm_test")
            .with_urls(&address, &address)
            .with_layout(vec![3, 2]);
        let mut qc = QuantumCircuit::new();
        qc.add_register("q", 2);
        qc.h(0);
        qc.cx(0, 1);
        qc.measure_all();
        assert_eq!(provider.submit(&qc, 10).unwrap(), JobId("abc".into()));
        let requests = server.join().unwrap();
        let program = requests[3].lines().last().unwrap();
        assert!(program.contains("c[0] = measure $3;"), "{program}");
        assert!(program.contains("c[1] = measure $2;"), "{program}");
    }

    #[test]
    fn the_devices_of_an_instance() {
        let (address, server) = serve(vec![
            json!({ "access_token": "TOKEN", "expires_in": 3600 }),
            json!({ "devices": [
                { "name": "ibm_a", "status": { "name": "online" }, "is_simulator": false,
                    "qubits": 156, "clops": null, "queue_length": 7 },
                { "name": "ibm_b", "status": { "name": "paused", "reason": "Maintenance" },
                    "qubits": 133, "queue_length": 0 }] }),
        ]);
        let provider = IbmQuantumProvider::new("KEY", "crn:test", "").with_urls(&address, &address);
        let devices = provider.devices().unwrap();
        let device = |name: &str, num_qubits, status: &str, queue_length| IbmDevice {
            name: name.into(),
            num_qubits,
            status: status.into(),
            queue_length,
        };
        let expected = [
            device("ibm_a", 156, "online", 7),
            device("ibm_b", 133, "paused", 0),
        ];
        assert_eq!(devices, expected);
        assert!(server.join().unwrap()[1].starts_with("GET /backends HTTP/1.1"));
    }

    /// The error says what the service says, but not the key.
    #[test]
    fn what_ibm_says_is_in_the_error() {
        let refuse = |status, before: Vec<Value>| {
            let why =
                json!({ "errors": [{ "code": 1217, "message": "Session has been closed." }] });
            let (address, server) = serve_with(status, [before, vec![why]].concat());
            let provider = IbmQuantumProvider::new("SECRET", "crn:test", "ibm_test")
                .with_urls(&address, &address);
            let error = provider.status(&JobId("abc".into())).unwrap_err();
            server.join().unwrap();
            assert!(
                error.to_string().contains("Session has been closed."),
                "{error}"
            );
            assert!(!format!("{error:?}").contains("SECRET"), "{error:?}");
            error
        };
        let error = refuse("400 Bad Request", vec![]);
        assert!(matches!(error, ProviderError::Auth(_)), "{error}");
        let token = json!({ "access_token": "TOKEN", "expires_in": 3600 });
        let error = refuse("409 Conflict", vec![token]);
        assert!(
            matches!(&error, ProviderError::Refused(why) if why.starts_with("409")),
            "{error}"
        );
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

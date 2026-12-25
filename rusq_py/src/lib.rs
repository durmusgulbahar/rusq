//! Python bindings of Rusq's QEC layer: `import rusq`.
//!
//! Names follow Stim and PyMatching where they exist (`Circuit.generated`,
//! `compile_detector_sampler`, `detector_error_model`, `Matching.decode_batch`), so code
//! written for them ports with few changes. Arrays are NumPy arrays; heavy work runs
//! without the GIL and on all cores, with results that do not depend on the core count.

use numpy::Complex64;
use numpy::ndarray::{Array2, ArrayView2};
use numpy::{IntoPyArray, PyArray1, PyArray2, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::{PyIndexError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PySlice};
use rusq_decode::DecoderSpec;
use rusq_decode::collect::{CollectOptions, Task, TaskStats};
use rusq_decode::{
    BpMethod, BpOsd, BpOsdOptions, Decoder, OsdMethod, RelayBp, RelayOptions, StoppingCriterion,
};
use rusq_stab::dem::explain::{StackFrame, WithCoords};
use rusq_stab::limits::check_memory;
use rusq_stab::rng::{Rng, random_seed};
use rusq_stab::{DemOptions, Noise, SearchLimits};

fn err(e: impl ToString) -> PyErr {
    PyValueError::new_err(e.to_string())
}

fn all_cores() -> usize {
    std::thread::available_parallelism().map_or(1, |n| n.get())
}

/// The seed of the `k`-th call of a sampler (SplitMix64 of seed and k), so that
/// successive calls give fresh shots and the same seed gives the same calls.
fn call_seed(seed: u64, k: u64) -> u64 {
    let mut z = seed ^ k.wrapping_mul(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Bit rows (one per measurement/detector, one bit per shot) to a (shots, rows) array.
fn rows_to_array(rows: &[&[u64]], shots: usize) -> Array2<bool> {
    let n = rows.len();
    let packed = rusq_stab::formats::rows_to_shots(rows, shots);
    let per = n.div_ceil(64);
    Array2::from_shape_fn((shots, n), |(s, r)| {
        packed[s * per + r / 64] >> (r % 64) & 1 == 1
    })
}

/// Fails if the bool arrays of a sampler's results would take too much memory.
fn check_results(rows: u64, shots: usize) -> Result<(), String> {
    check_memory(rows as u128 * shots as u128, "the sampled array")
}

/// Packs the last axis into bytes, little-endian bits, as `bit_packed=True` in Stim.
fn pack(a: &Array2<bool>) -> Array2<u8> {
    let (shots, n) = a.dim();
    Array2::from_shape_fn((shots, n.div_ceil(8)), |(s, byte)| {
        (0..8)
            .filter(|b| byte * 8 + b < n && a[(s, byte * 8 + b)])
            .fold(0u8, |v, b| v | 1 << b)
    })
}

// ------------------------------------------------------------------ circuits

/// A stabilizer circuit in Stim's `.stim` format.
#[pyclass(module = "rusq", frozen)]
#[derive(Clone)]
struct Circuit {
    inner: rusq_stab::Circuit,
}

#[pymethods]
impl Circuit {
    #[new]
    #[pyo3(signature = (text = ""))]
    fn new(text: &str) -> PyResult<Circuit> {
        Ok(Circuit {
            inner: rusq_stab::Circuit::from_stim_str(text).map_err(err)?,
        })
    }

    /// A generated QEC circuit, as `stim.Circuit.generated`.
    #[staticmethod]
    #[pyo3(signature = (code_task, *, distance, rounds, after_clifford_depolarization = 0.0,
        before_round_data_depolarization = 0.0, before_measure_flip_probability = 0.0,
        after_reset_flip_probability = 0.0))]
    fn generated(
        code_task: &str,
        distance: u32,
        rounds: u64,
        after_clifford_depolarization: f64,
        before_round_data_depolarization: f64,
        before_measure_flip_probability: f64,
        after_reset_flip_probability: f64,
    ) -> PyResult<Circuit> {
        let noise = Noise {
            after_clifford_depolarization,
            before_round_data_depolarization,
            before_measure_flip_probability,
            after_reset_flip_probability,
        };
        Ok(Circuit {
            inner: rusq_stab::generate(code_task, distance, rounds, noise).map_err(err)?,
        })
    }

    #[getter]
    fn num_qubits(&self) -> u64 {
        self.inner.stats().num_qubits
    }
    #[getter]
    fn num_measurements(&self) -> u64 {
        self.inner.stats().num_measurements
    }
    #[getter]
    fn num_detectors(&self) -> u64 {
        self.inner.stats().num_detectors
    }
    #[getter]
    fn num_observables(&self) -> u64 {
        self.inner.stats().num_observables
    }

    fn __str__(&self) -> String {
        self.inner.to_string()
    }
    fn __repr__(&self) -> String {
        format!("rusq.Circuit(\"\"\"\n{}\n\"\"\")", self.inner)
    }

    /// The detector error model, with Stim's options and defaults (loops folded).
    // Python keyword arguments, Stim's names.
    #[allow(clippy::too_many_arguments)]
    #[pyo3(signature = (*, decompose_errors = false, flatten_loops = false,
        allow_gauge_detectors = false, approximate_disjoint_errors = 0.0,
        ignore_decomposition_failures = false,
        block_decomposition_from_introducing_remnant_edges = false))]
    fn detector_error_model(
        &self,
        py: Python<'_>,
        decompose_errors: bool,
        flatten_loops: bool,
        allow_gauge_detectors: bool,
        approximate_disjoint_errors: f64,
        ignore_decomposition_failures: bool,
        block_decomposition_from_introducing_remnant_edges: bool,
    ) -> PyResult<DetectorErrorModel> {
        let opts = DemOptions {
            decompose_errors,
            fold_loops: !flatten_loops,
            allow_gauge_detectors,
            approximate_disjoint_errors,
            ignore_decomposition_failures,
            block_decomposition_from_introducing_remnant_edges,
        };
        let c = &self.inner;
        let dem = py
            .detach(|| rusq_stab::detector_error_model(c, &opts))
            .map_err(err)?;
        Ok(DetectorErrorModel { inner: dem })
    }

    /// A picture of the circuit: "timeline-text" or "timeline-svg". Print it, or show it
    /// in a notebook.
    #[pyo3(signature = (r#type = "timeline-text"))]
    fn diagram(&self, r#type: &str) -> PyResult<Diagram> {
        let (content, svg) = match r#type {
            "timeline-text" => (rusq_stab::diagram::timeline_text(&self.inner), false),
            "timeline-svg" => (rusq_stab::diagram::timeline_svg(&self.inner), true),
            other => Err(format!(
                "unknown diagram '{other}' (timeline-text, timeline-svg)"
            ))
            .map_err(err)?,
        };
        let content = content.map_err(err)?;
        Ok(Diagram { content, svg })
    }

    /// The Clifford operation of the circuit. Parts that have none raise an error unless
    /// they are ignored.
    #[pyo3(signature = (*, ignore_noise = false, ignore_measurement = false,
        ignore_reset = false))]
    fn to_tableau(
        &self,
        ignore_noise: bool,
        ignore_measurement: bool,
        ignore_reset: bool,
    ) -> PyResult<Tableau> {
        Tableau::from_circuit(self, ignore_noise, ignore_measurement, ignore_reset)
    }

    /// The faults in the circuit behind each error of its detector error model, or behind
    /// the errors of `dem_filter`.
    #[pyo3(signature = (*, dem_filter = None, reduce_to_one_representative_error = false))]
    fn explain_detector_error_model_errors(
        &self,
        py: Python<'_>,
        dem_filter: Option<&Bound<'_, PyAny>>,
        reduce_to_one_representative_error: bool,
    ) -> PyResult<Vec<ExplainedError>> {
        let filter = dem_filter.map(to_dem).transpose()?;
        let one = reduce_to_one_representative_error;
        explained(py, || {
            rusq_stab::explain_errors(&self.inner, filter.as_ref(), one)
        })
    }

    /// The smallest set of errors with at most two detectors each that flips an observable
    /// and fires no detector. Its length bounds the distance of the circuit from above.
    #[pyo3(signature = (*, ignore_ungraphlike_errors = true, canonicalize_circuit_errors = false))]
    fn shortest_graphlike_error(
        &self,
        py: Python<'_>,
        ignore_ungraphlike_errors: bool,
        canonicalize_circuit_errors: bool,
    ) -> PyResult<Vec<ExplainedError>> {
        explained(py, || {
            rusq_stab::explain_shortest_graphlike_error(
                &self.inner,
                ignore_ungraphlike_errors,
                canonicalize_circuit_errors,
            )
        })
    }

    /// A small set of errors that flips an observable and fires no detector, also using
    /// errors with more than two detectors. A heuristic: smaller sets may exist.
    #[pyo3(signature = (*, dont_explore_detection_event_sets_with_size_above,
        dont_explore_edges_with_degree_above, dont_explore_edges_increasing_symptom_degree,
        canonicalize_circuit_errors = false))]
    fn search_for_undetectable_logical_errors(
        &self,
        py: Python<'_>,
        dont_explore_detection_event_sets_with_size_above: usize,
        dont_explore_edges_with_degree_above: usize,
        dont_explore_edges_increasing_symptom_degree: bool,
        canonicalize_circuit_errors: bool,
    ) -> PyResult<Vec<ExplainedError>> {
        let limits = SearchLimits {
            max_detection_events: dont_explore_detection_event_sets_with_size_above,
            max_error_degree: dont_explore_edges_with_degree_above,
            only_shrinking: dont_explore_edges_increasing_symptom_degree,
        };
        explained(py, || {
            rusq_stab::explain_undetectable_logical_error(
                &self.inner,
                &limits,
                canonicalize_circuit_errors,
            )
        })
    }

    /// The distance of the circuit as a maxSAT problem in WDIMACS format.
    fn shortest_error_sat_problem(&self) -> PyResult<String> {
        let opts = rusq_stab::dem::explain::search_options();
        let dem = rusq_stab::detector_error_model(&self.inner, &opts).map_err(err)?;
        rusq_stab::search::shortest_error_sat_problem(&dem).map_err(err)
    }

    /// The likeliest undetectable logical error as a maxSAT problem in WDIMACS format.
    #[pyo3(signature = (*, quantization = 100))]
    fn likeliest_error_sat_problem(&self, quantization: u32) -> PyResult<String> {
        let opts = rusq_stab::dem::explain::search_options();
        let dem = rusq_stab::detector_error_model(&self.inner, &opts).map_err(err)?;
        rusq_stab::search::likeliest_error_sat_problem(&dem, quantization).map_err(err)
    }

    /// A sampler of detection events and observable flips.
    #[pyo3(signature = (*, seed = None))]
    fn compile_detector_sampler(&self, seed: Option<u64>) -> DetectorSampler {
        DetectorSampler {
            circuit: self.inner.clone(),
            seed: seed.unwrap_or_else(random_seed),
            calls: std::sync::atomic::AtomicU64::new(0),
        }
    }

    /// A sampler of measurement results.
    #[pyo3(signature = (*, seed = None))]
    fn compile_sampler(&self, seed: Option<u64>) -> MeasurementSampler {
        MeasurementSampler {
            circuit: self.inner.clone(),
            seed: seed.unwrap_or_else(random_seed),
            calls: std::sync::atomic::AtomicU64::new(0),
        }
    }
}

/// Samples detection events; each call gives new shots, the same seed the same calls.
#[pyclass(module = "rusq", frozen)]
struct DetectorSampler {
    circuit: rusq_stab::Circuit,
    seed: u64,
    calls: std::sync::atomic::AtomicU64,
}

#[pymethods]
impl DetectorSampler {
    /// `(detectors, observables)` as bool arrays of shape (shots, n), or one array with
    /// the observables appended when `separate_observables=False` (and
    /// `append_observables=True`). `bit_packed=True` packs the last axis into uint8.
    #[pyo3(signature = (shots, *, separate_observables = false, append_observables = false,
        bit_packed = false))]
    fn sample<'py>(
        &self,
        py: Python<'py>,
        shots: usize,
        separate_observables: bool,
        append_observables: bool,
        bit_packed: bool,
    ) -> PyResult<Bound<'py, PyAny>> {
        let k = self
            .calls
            .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let seed = call_seed(self.seed, k);
        let c = &self.circuit;
        let (dets, obs) = py
            .detach(|| {
                let n = c.stats();
                check_results(n.num_detectors.saturating_add(n.num_observables), shots)?;
                let s = rusq_stab::sample_detectors_parallel(c, shots, seed, all_cores())?;
                let det_rows: Vec<&[u64]> =
                    (0..s.num_detectors).map(|d| s.detector_row(d)).collect();
                let obs_rows: Vec<&[u64]> = (0..s.num_observables)
                    .map(|k| s.observable_row(k))
                    .collect();
                Ok::<_, String>((
                    rows_to_array(&det_rows, shots),
                    rows_to_array(&obs_rows, shots),
                ))
            })
            .map_err(err)?;
        let out = |a: Array2<bool>| -> Bound<'py, PyAny> {
            if bit_packed {
                pack(&a).into_pyarray(py).into_any()
            } else {
                a.into_pyarray(py).into_any()
            }
        };
        if separate_observables {
            return Ok((out(dets), out(obs)).into_pyobject(py)?.into_any());
        }
        if append_observables {
            let joined =
                numpy::ndarray::concatenate(numpy::ndarray::Axis(1), &[dets.view(), obs.view()])
                    .map_err(err)?;
            return Ok(out(joined));
        }
        Ok(out(dets))
    }
}

/// Samples measurement results (reference sample XOR frame flips, as Stim's sampler).
#[pyclass(module = "rusq", frozen)]
struct MeasurementSampler {
    circuit: rusq_stab::Circuit,
    seed: u64,
    calls: std::sync::atomic::AtomicU64,
}

#[pymethods]
impl MeasurementSampler {
    /// A bool array of shape (shots, measurements); `bit_packed=True` packs into uint8.
    #[pyo3(signature = (shots, *, bit_packed = false))]
    fn sample<'py>(
        &self,
        py: Python<'py>,
        shots: usize,
        bit_packed: bool,
    ) -> PyResult<Bound<'py, PyAny>> {
        let k = self
            .calls
            .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let seed = call_seed(self.seed, k);
        let c = &self.circuit;
        let a = py
            .detach(|| {
                check_results(c.stats().num_measurements, shots)?;
                let s = rusq_stab::sample_measurements(c, shots, seed)?;
                let rows: Vec<&[u64]> = (0..s.num_measurements).map(|m| s.row(m)).collect();
                Ok::<_, String>(rows_to_array(&rows, shots))
            })
            .map_err(err)?;
        Ok(if bit_packed {
            pack(&a).into_pyarray(py).into_any()
        } else {
            a.into_pyarray(py).into_any()
        })
    }
}

// ------------------------------------------------------------------ error models

/// A detector error model in Stim's `.dem` format.
#[pyclass(module = "rusq", frozen)]
#[derive(Clone)]
struct DetectorErrorModel {
    inner: rusq_stab::Dem,
}

/// Detector and observable counts, as Stim counts them; `repeat` blocks not expanded.
fn dem_counts(dem: &rusq_stab::Dem) -> PyResult<(usize, usize)> {
    let c = dem.counts().map_err(err)?;
    Ok((c.num_detectors as usize, c.num_observables as usize))
}

#[pymethods]
impl DetectorErrorModel {
    #[new]
    #[pyo3(signature = (text = ""))]
    fn new(text: &str) -> PyResult<DetectorErrorModel> {
        Ok(DetectorErrorModel {
            inner: rusq_stab::Dem::from_dem_str(text).map_err(err)?,
        })
    }
    #[getter]
    fn num_detectors(&self) -> PyResult<usize> {
        Ok(dem_counts(&self.inner)?.0)
    }
    #[getter]
    fn num_observables(&self) -> PyResult<usize> {
        Ok(dem_counts(&self.inner)?.1)
    }
    /// The model with `repeat` blocks unrolled.
    fn flattened(&self) -> PyResult<DetectorErrorModel> {
        Ok(DetectorErrorModel {
            inner: self.inner.flattened().map_err(err)?,
        })
    }
    fn __str__(&self) -> String {
        self.inner.to_string()
    }
    fn __repr__(&self) -> String {
        format!("rusq.DetectorErrorModel(\"\"\"\n{}\n\"\"\")", self.inner)
    }
    fn __eq__(&self, other: &DetectorErrorModel) -> bool {
        self.inner == other.inner
    }

    /// The smallest set of errors with at most two detectors each that flips an observable
    /// and fires no detector, as a model of `error(1)` lines.
    #[pyo3(signature = (ignore_ungraphlike_errors = true))]
    fn shortest_graphlike_error(
        &self,
        py: Python<'_>,
        ignore_ungraphlike_errors: bool,
    ) -> PyResult<DetectorErrorModel> {
        let dem = &self.inner;
        let found =
            py.detach(|| rusq_stab::shortest_graphlike_error(dem, ignore_ungraphlike_errors));
        Ok(DetectorErrorModel {
            inner: found.map_err(err)?,
        })
    }
}

/// What `Circuit.diagram` returns.
#[pyclass(module = "rusq", frozen)]
struct Diagram {
    content: String,
    svg: bool,
}

#[pymethods]
impl Diagram {
    fn __str__(&self) -> &str {
        &self.content
    }
    fn __repr__(&self) -> &str {
        &self.content
    }
    fn _repr_svg_(&self) -> Option<&str> {
        self.svg.then_some(&self.content)
    }
}

// ------------------------------------------------------------------ Paulis and tableaus

/// The sign as a Python number: 1, 1j, -1, -1j.
fn sign_of(phase: u8) -> Complex64 {
    [(1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.0, -1.0)].map(|(re, im)| Complex64::new(re, im))
        [phase as usize % 4]
}

fn phase_of(sign: Complex64) -> PyResult<u8> {
    let found = (0..4).find(|&p| sign_of(p) == sign);
    found.ok_or_else(|| err(format!("the sign must be 1, -1, 1j or -1j, not {sign}")))
}

/// A product of Paulis with a sign, like `stim.PauliString`.
///
/// Made from text (`"+XYZ_"`, `"-X1*Z5"`), a number of identities, or a list of `"X"` or
/// 0, 1, 2, 3 for I, X, Y, Z.
#[pyclass(module = "rusq", from_py_object)]
#[derive(Clone)]
struct PauliString {
    inner: rusq_stab::PauliString,
}

/// Refuses strings and tableaus that would not fit in memory.
fn check_paulis(num_strings: usize, num_qubits: usize) -> PyResult<()> {
    let bytes = num_strings as u128 * (num_qubits as u128 / 4 + 64);
    check_memory(bytes, "the Pauli strings").map_err(err)
}

fn pauli(value: &Bound<'_, PyAny>) -> PyResult<(bool, bool)> {
    let index = match value.extract::<usize>() {
        Ok(i) => Some(i),
        Err(_) => {
            let text: String = value.extract()?;
            ["I", "X", "Y", "Z", "_"]
                .iter()
                .position(|p| *p == text)
                .map(|i| i % 4)
        }
    };
    let paulis = [(false, false), (true, false), (true, true), (false, true)];
    let found = index.and_then(|i| paulis.get(i).copied());
    found.ok_or_else(|| err(format!("{value} is not a Pauli: I, X, Y, Z, _ or 0 to 3")))
}

fn pauli_index((x, z): (bool, bool)) -> u8 {
    [0, 1, 3, 2][x as usize + 2 * z as usize]
}

impl PauliString {
    fn index(&self, q: isize) -> PyResult<usize> {
        let n = self.inner.len();
        let i = if q < 0 { q + n as isize } else { q };
        match usize::try_from(i) {
            Ok(i) if i < n => Ok(i),
            _ => Err(PyIndexError::new_err(format!("qubit {q} of {n}"))),
        }
    }
}

#[pymethods]
impl PauliString {
    #[new]
    #[pyo3(signature = (arg = None))]
    fn new(arg: Option<&Bound<'_, PyAny>>) -> PyResult<PauliString> {
        let Some(arg) = arg else {
            let inner = rusq_stab::PauliString::identity(0);
            return Ok(PauliString { inner });
        };
        if let Ok(p) = arg.cast::<PauliString>() {
            return Ok(p.borrow().clone());
        }
        let inner = if let Ok(text) = arg.extract::<String>() {
            text.parse().map_err(err)?
        } else if let Ok(n) = arg.extract::<usize>() {
            check_paulis(1, n)?;
            rusq_stab::PauliString::identity(n)
        } else {
            let factors: PyResult<Vec<_>> = arg.try_iter()?.map(|f| pauli(&f?)).collect();
            let factors = factors?;
            let mut p = rusq_stab::PauliString::identity(factors.len());
            for (q, (x, z)) in factors.into_iter().enumerate() {
                p.set(q, x, z);
            }
            p
        };
        Ok(PauliString { inner })
    }

    /// A random string with sign +1 or -1.
    #[staticmethod]
    #[pyo3(signature = (num_qubits, *, seed = None))]
    fn random(num_qubits: usize, seed: Option<u64>) -> PyResult<PauliString> {
        check_paulis(1, num_qubits)?;
        let mut rng = Rng::new(seed.unwrap_or_else(random_seed));
        let inner = rusq_stab::PauliString::random(num_qubits, &mut rng);
        Ok(PauliString { inner })
    }

    /// From two boolean arrays: which qubits have an X part and a Z part (Y has both).
    #[staticmethod]
    #[pyo3(signature = (*, xs, zs, sign = Complex64::new(1.0, 0.0)))]
    fn from_numpy(
        xs: PyReadonlyArray1<'_, bool>,
        zs: PyReadonlyArray1<'_, bool>,
        sign: Complex64,
    ) -> PyResult<PauliString> {
        let (xs, zs) = (xs.as_array(), zs.as_array());
        if xs.len() != zs.len() {
            return Err(err("xs and zs must have the same length"));
        }
        let mut inner = rusq_stab::PauliString::identity(xs.len());
        for (q, (x, z)) in xs.iter().zip(zs).enumerate() {
            inner.set(q, *x, *z);
        }
        inner.set_phase(phase_of(sign)?);
        Ok(PauliString { inner })
    }

    /// `(xs, zs)`, see `from_numpy`.
    fn to_numpy<'py>(
        &self,
        py: Python<'py>,
    ) -> (Bound<'py, PyArray1<bool>>, Bound<'py, PyArray1<bool>>) {
        let all = 0..self.inner.len();
        let (xs, zs): (Vec<bool>, Vec<bool>) = all.map(|q| self.inner.get(q)).unzip();
        (xs.into_pyarray(py), zs.into_pyarray(py))
    }

    /// 1, -1, 1j or -1j
    #[getter]
    fn sign(&self) -> Complex64 {
        sign_of(self.inner.phase())
    }
    #[setter]
    fn set_sign(&mut self, sign: Complex64) -> PyResult<()> {
        self.inner.set_phase(phase_of(sign)?);
        Ok(())
    }
    /// Number of factors that are not the identity.
    #[getter]
    fn weight(&self) -> usize {
        self.inner.weight()
    }
    /// The qubits with one of these factors.
    #[pyo3(signature = (included_paulis = "XYZ"))]
    fn pauli_indices(&self, included_paulis: &str) -> PyResult<Vec<usize>> {
        let mut wanted = [false; 4];
        for c in included_paulis.chars() {
            let k = "IXYZ_".find(c.to_ascii_uppercase());
            let k = k.ok_or_else(|| err(format!("'{c}' is not a Pauli")))?;
            wanted[k % 4] = true;
        }
        let is_wanted = |q: &usize| wanted[pauli_index(self.inner.get(*q)) as usize];
        Ok((0..self.inner.len()).filter(is_wanted).collect())
    }
    fn commutes(&self, other: &PauliString) -> bool {
        self.inner.commutes(&other.inner)
    }
    /// What the circuit (or the tableau, on the qubits `targets`) turns the string into.
    #[pyo3(signature = (operation, targets = None))]
    fn after(
        &self,
        operation: &Bound<'_, PyAny>,
        targets: Option<Vec<usize>>,
    ) -> PyResult<PauliString> {
        self.through(operation, targets, false)
    }
    /// The string that the circuit (or the tableau) turns into this one.
    #[pyo3(signature = (operation, targets = None))]
    fn before(
        &self,
        operation: &Bound<'_, PyAny>,
        targets: Option<Vec<usize>>,
    ) -> PyResult<PauliString> {
        self.through(operation, targets, true)
    }
    fn copy(&self) -> PauliString {
        self.clone()
    }

    fn __len__(&self) -> usize {
        self.inner.len()
    }
    /// 0, 1, 2, 3 for I, X, Y, Z; a slice gives a Pauli string.
    fn __getitem__(&self, py: Python<'_>, index: &Bound<'_, PyAny>) -> PyResult<Py<PyAny>> {
        if let Ok(slice) = index.cast::<PySlice>() {
            let s = slice.indices(self.inner.len() as isize)?;
            let mut p = rusq_stab::PauliString::identity(s.slicelength);
            for k in 0..s.slicelength {
                let (x, z) = self.inner.get((s.start + k as isize * s.step) as usize);
                p.set(k, x, z);
            }
            return Ok(Py::new(py, PauliString { inner: p })?.into_any());
        }
        let q = self.index(index.extract()?)?;
        Ok(pauli_index(self.inner.get(q))
            .into_pyobject(py)?
            .into_any()
            .unbind())
    }
    fn __setitem__(&mut self, index: isize, value: &Bound<'_, PyAny>) -> PyResult<()> {
        let q = self.index(index)?;
        let (x, z) = pauli(value)?;
        self.inner.set(q, x, z);
        Ok(())
    }
    /// Products with a string or a sign; `p * 3` is three copies of `p` side by side.
    fn __mul__(&self, other: &Bound<'_, PyAny>) -> PyResult<PauliString> {
        if let Ok(p) = other.cast::<PauliString>() {
            let inner = &self.inner * &p.borrow().inner;
            return Ok(PauliString { inner });
        }
        if let Ok(times) = other.extract::<usize>() {
            let n = self.inner.len();
            let total = n.saturating_mul(times);
            check_paulis(1, total)?;
            let mut inner = rusq_stab::PauliString::identity(total);
            for q in 0..total {
                let (x, z) = self.inner.get(q % n);
                inner.set(q, x, z);
            }
            inner.set_phase(self.inner.phase() * (times % 4) as u8);
            return Ok(PauliString { inner });
        }
        let mut out = self.clone();
        let phase = phase_of(other.extract()?)?;
        out.inner.set_phase(self.inner.phase() + phase);
        Ok(out)
    }
    fn __rmul__(&self, other: &Bound<'_, PyAny>) -> PyResult<PauliString> {
        self.__mul__(other)
    }
    /// The two strings side by side.
    fn __add__(&self, other: &PauliString) -> PauliString {
        let n = self.inner.len();
        let mut inner = self.inner.clone().padded(n + other.inner.len());
        for q in 0..other.inner.len() {
            let (x, z) = other.inner.get(q);
            inner.set(n + q, x, z);
        }
        inner.set_phase(self.inner.phase() + other.inner.phase());
        PauliString { inner }
    }
    fn __neg__(&self) -> PauliString {
        let inner = -self.inner.clone();
        PauliString { inner }
    }
    fn __eq__(&self, other: &PauliString) -> bool {
        self.inner == other.inner
    }
    fn __str__(&self) -> String {
        self.inner.to_string()
    }
    fn __repr__(&self) -> String {
        format!("rusq.PauliString(\"{}\")", self.inner)
    }
}

impl PauliString {
    fn through(
        &self,
        operation: &Bound<'_, PyAny>,
        targets: Option<Vec<usize>>,
        backwards: bool,
    ) -> PyResult<PauliString> {
        if let Ok(t) = operation.cast::<Tableau>() {
            let t = t.borrow();
            let targets = targets.ok_or_else(|| err("a tableau needs targets"))?;
            let (n, k) = (self.inner.len(), t.inner.num_qubits());
            // Like the targets of a gate: one group after the other.
            let mut groups: Vec<&[usize]> = targets.chunks(k.max(1)).collect();
            let is_bad = |g: &&[usize]| {
                let distinct: std::collections::HashSet<_> = g.iter().collect();
                g.len() != k || distinct.len() != k || g.iter().any(|&q| q >= n)
            };
            if groups.iter().any(is_bad) {
                return Err(err(format!(
                    "targets must be groups of {k} different qubits below {n}"
                )));
            }
            let inverse = backwards.then(|| t.inner.inverse());
            if backwards {
                groups.reverse();
            }
            let mut inner = self.inner.clone();
            for group in groups {
                let mut part = rusq_stab::PauliString::identity(k);
                for (i, &q) in group.iter().enumerate() {
                    let (x, z) = inner.get(q);
                    part.set(i, x, z);
                }
                let part = inverse
                    .as_ref()
                    .unwrap_or(&t.inner)
                    .apply(&part)
                    .map_err(err)?;
                for (i, &q) in group.iter().enumerate() {
                    let (x, z) = part.get(i);
                    inner.set(q, x, z);
                }
                inner.set_phase(inner.phase() + part.phase());
            }
            return Ok(PauliString { inner });
        }
        if targets.is_some() {
            return Err(err("targets are only for tableaus"));
        }
        let circuit = operation.cast::<Circuit>()?;
        let c = &circuit.get().inner;
        let inner = match backwards {
            true => self.inner.before(c),
            false => self.inner.after(c),
        };
        Ok(PauliString {
            inner: inner.map_err(err)?,
        })
    }
}

/// A Clifford operation, up to a global phase, like `stim.Tableau`.
#[pyclass(module = "rusq", frozen)]
#[derive(Clone)]
struct Tableau {
    inner: rusq_stab::Tableau,
}

impl Tableau {
    fn check(&self, q: usize) -> PyResult<usize> {
        let n = self.inner.num_qubits();
        match q < n {
            true => Ok(q),
            false => Err(PyIndexError::new_err(format!("qubit {q} of {n}"))),
        }
    }
}

#[pymethods]
impl Tableau {
    /// The identity.
    #[new]
    fn new(num_qubits: usize) -> PyResult<Tableau> {
        check_paulis(num_qubits.saturating_mul(2), num_qubits)?;
        let inner = rusq_stab::Tableau::identity(num_qubits);
        Ok(Tableau { inner })
    }
    /// Each Clifford operation equally likely.
    #[staticmethod]
    #[pyo3(signature = (num_qubits, *, seed = None))]
    fn random(num_qubits: usize, seed: Option<u64>) -> PyResult<Tableau> {
        check_paulis(num_qubits.saturating_mul(4), num_qubits)?;
        let mut rng = Rng::new(seed.unwrap_or_else(random_seed));
        let inner = rusq_stab::Tableau::random(num_qubits, &mut rng);
        Ok(Tableau { inner })
    }
    #[staticmethod]
    fn from_named_gate(name: &str) -> PyResult<Tableau> {
        let gate = rusq_stab::Gate::from_name(name);
        let inner = gate.and_then(rusq_stab::Tableau::from_gate);
        let inner = inner.ok_or_else(|| err(format!("'{name}' is not a unitary gate")))?;
        Ok(Tableau { inner })
    }
    #[staticmethod]
    #[pyo3(signature = (circuit, *, ignore_noise = false, ignore_measurement = false,
        ignore_reset = false))]
    fn from_circuit(
        circuit: &Circuit,
        ignore_noise: bool,
        ignore_measurement: bool,
        ignore_reset: bool,
    ) -> PyResult<Tableau> {
        let ignore = rusq_stab::pauli::Ignore {
            noise: ignore_noise,
            measurement: ignore_measurement,
            reset: ignore_reset,
        };
        let inner = rusq_stab::Tableau::from_circuit_ignoring(&circuit.inner, ignore);
        Ok(Tableau {
            inner: inner.map_err(err)?,
        })
    }
    /// From what each X and each Z becomes.
    #[staticmethod]
    #[pyo3(signature = (*, xs, zs))]
    fn from_conjugated_generators(xs: Vec<PauliString>, zs: Vec<PauliString>) -> PyResult<Tableau> {
        let all = |v: Vec<PauliString>| v.into_iter().map(|p| p.inner).collect();
        let inner = rusq_stab::Tableau::from_outputs(all(xs), all(zs));
        Ok(Tableau {
            inner: inner.map_err(err)?,
        })
    }
    /// A tableau whose Z outputs are these stabilizers.
    #[staticmethod]
    #[pyo3(signature = (stabilizers, *, allow_redundant = false, allow_underconstrained = false))]
    fn from_stabilizers(
        stabilizers: Vec<PauliString>,
        allow_redundant: bool,
        allow_underconstrained: bool,
    ) -> PyResult<Tableau> {
        let all: Vec<_> = stabilizers.into_iter().map(|p| p.inner).collect();
        let inner =
            rusq_stab::Tableau::from_stabilizers(&all, allow_redundant, allow_underconstrained);
        Ok(Tableau {
            inner: inner.map_err(err)?,
        })
    }

    fn x_output(&self, target: usize) -> PyResult<PauliString> {
        let inner = self.inner.x_output(self.check(target)?).clone();
        Ok(PauliString { inner })
    }
    fn y_output(&self, target: usize) -> PyResult<PauliString> {
        let inner = self.inner.y_output(self.check(target)?);
        Ok(PauliString { inner })
    }
    fn z_output(&self, target: usize) -> PyResult<PauliString> {
        let inner = self.inner.z_output(self.check(target)?).clone();
        Ok(PauliString { inner })
    }
    /// The Z outputs: stabilizers of the state it makes from all qubits in |0>.
    fn to_stabilizers(&self) -> PyResult<Vec<PauliString>> {
        (0..self.inner.num_qubits())
            .map(|q| self.z_output(q))
            .collect()
    }
    /// A circuit of H, S, S_DAG, CX, X and Z gates.
    fn to_circuit(&self) -> Circuit {
        Circuit {
            inner: self.inner.to_circuit(),
        }
    }
    fn inverse(&self) -> Tableau {
        Tableau {
            inner: self.inner.inverse(),
        }
    }
    /// First this operation, then `second`.
    fn then(&self, second: &Tableau) -> PyResult<Tableau> {
        let inner = self.inner.then(&second.inner).map_err(err)?;
        Ok(Tableau { inner })
    }
    /// `a * b` as matrices: first `b`, then `a`.
    fn __mul__(&self, other: &Tableau) -> PyResult<Tableau> {
        other.then(self)
    }
    /// What the operation turns a Pauli string into.
    fn __call__(&self, pauli_string: &PauliString) -> PyResult<PauliString> {
        let inner = self.inner.apply(&pauli_string.inner).map_err(err)?;
        Ok(PauliString { inner })
    }
    fn __len__(&self) -> usize {
        self.inner.num_qubits()
    }
    fn __eq__(&self, other: &Tableau) -> bool {
        self.inner == other.inner
    }
    fn __str__(&self) -> String {
        self.inner.to_string()
    }
    fn __repr__(&self) -> String {
        format!("<rusq.Tableau\n{}>", self.inner)
    }
}

// ------------------------------------------------------------------ explanations

/// Targets as text, with their coordinates.
type Terms = Vec<(String, Vec<f64>)>;

fn terms<T: Copy>(targets: &[WithCoords<T>], name: impl Fn(T) -> String) -> Terms {
    let one = |t: &WithCoords<T>| (name(t.target), t.coords.clone());
    targets.iter().map(one).collect()
}

/// One error of a detector error model, and the faults in the circuit that cause it.
#[pyclass(module = "rusq", frozen)]
struct ExplainedError {
    inner: rusq_stab::ExplainedError,
}

#[pymethods]
impl ExplainedError {
    /// The detectors and observables it flips, `("D3", coordinates)`.
    #[getter]
    fn dem_error_terms(&self) -> Terms {
        terms(&self.inner.symptoms, rusq_stab::dem::target_name)
    }
    /// The faults that cause it on their own; empty if none does.
    #[getter]
    fn circuit_error_locations(&self) -> Vec<CircuitErrorLocation> {
        let one = |f: &rusq_stab::Fault| CircuitErrorLocation { inner: f.clone() };
        self.inner.faults.iter().map(one).collect()
    }
    fn __str__(&self) -> String {
        self.inner.to_string()
    }
    fn __repr__(&self) -> String {
        self.inner.to_string()
    }
}

/// One thing that can go wrong at one place in a circuit.
#[pyclass(module = "rusq", frozen)]
struct CircuitErrorLocation {
    inner: rusq_stab::Fault,
}

#[pymethods]
impl CircuitErrorLocation {
    /// The Paulis the noise applies, `("X4", coordinates)`.
    #[getter]
    fn flipped_pauli_product(&self) -> Terms {
        terms(&self.inner.flipped_paulis, |t| t.to_string())
    }
    /// `(index in the measurement record, what is measured)`, or None.
    #[getter]
    fn flipped_measurement(&self) -> Option<(u64, Terms)> {
        let m = self.inner.flipped_measurement.as_ref()?;
        Some((m.record_index, terms(&m.observable, |t| t.to_string())))
    }
    #[getter]
    fn tick_offset(&self) -> u64 {
        self.inner.ticks_before
    }
    #[getter]
    fn noise_tag(&self) -> &str {
        &self.inner.tag
    }
    /// The instruction, outermost block first: `(instruction_offset, iteration_index,
    /// instruction_repetitions_arg)`.
    #[getter]
    fn stack_frames(&self) -> Vec<(usize, u64, u64)> {
        let one = |s: &StackFrame| (s.instruction, s.iteration, s.repetitions);
        self.inner.stack.iter().map(one).collect()
    }
    #[getter]
    fn gate(&self) -> &str {
        self.inner.gate.name()
    }
    #[getter]
    fn args(&self) -> Vec<f64> {
        self.inner.args.clone()
    }
    #[getter]
    fn target_range(&self) -> (usize, usize) {
        (self.inner.target_range.start, self.inner.target_range.end)
    }
    #[getter]
    fn targets_in_range(&self) -> Terms {
        terms(&self.inner.targets, |t| t.to_string())
    }
    fn __str__(&self) -> String {
        self.inner.to_string()
    }
    fn __repr__(&self) -> String {
        self.inner.to_string()
    }
}

fn explained(
    py: Python<'_>,
    f: impl FnOnce() -> Result<Vec<rusq_stab::ExplainedError>, String> + Send,
) -> PyResult<Vec<ExplainedError>> {
    let found = py.detach(f).map_err(err)?;
    Ok(found
        .into_iter()
        .map(|inner| ExplainedError { inner })
        .collect())
}

// ------------------------------------------------------------------ decoders

/// Accepts a model or its text.
fn to_dem(dem: &Bound<'_, PyAny>) -> PyResult<rusq_stab::Dem> {
    if let Ok(d) = dem.cast::<DetectorErrorModel>() {
        return Ok(d.get().inner.clone());
    }
    if let Ok(s) = dem.extract::<String>() {
        return rusq_stab::Dem::from_dem_str(&s).map_err(err);
    }
    // stim.DetectorErrorModel and anything else printable as `.dem` text.
    rusq_stab::Dem::from_dem_str(&dem.str()?.to_string()).map_err(err)
}

/// Detection events of one shot: indices of the true entries of a 1D array.
fn events_of(row: numpy::ndarray::ArrayView1<'_, u8>) -> Vec<usize> {
    row.iter()
        .enumerate()
        .filter(|&(_, &v)| v != 0)
        .map(|(i, _)| i)
        .collect()
}

/// Shots (one row each, nonzero = fired) to predictions, in order, on all cores.
fn decode_rows<D: Decoder + Clone + Send>(
    decoder: &D,
    shots: ArrayView2<'_, u8>,
    num_observables: usize,
    threads: usize,
) -> Result<Array2<u8>, String> {
    let n = shots.nrows();
    let chunk = n.div_ceil(threads.max(1)).max(1);
    let predictions: Vec<u64> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..n)
            .step_by(chunk)
            .map(|start| {
                let mut d = decoder.clone();
                let shots = &shots;
                scope.spawn(move || {
                    (start..(start + chunk).min(n))
                        .map(|s| d.decode(&events_of(shots.row(s))))
                        .collect::<Result<Vec<u64>, String>>()
                })
            })
            .collect();
        let mut out = Vec::with_capacity(n);
        for h in handles {
            out.extend(h.join().unwrap()?);
        }
        Ok::<_, String>(out)
    })?;
    Ok(Array2::from_shape_fn((n, num_observables), |(s, k)| {
        (predictions[s] >> k & 1) as u8
    }))
}

/// Unpacks `bit_packed` rows (uint8, little-endian bits) into one byte per detector.
fn unpack(shots: ArrayView2<'_, u8>, num_detectors: usize) -> Array2<u8> {
    Array2::from_shape_fn((shots.nrows(), num_detectors), |(s, d)| {
        shots[(s, d / 8)] >> (d % 8) & 1
    })
}

fn as_u8_rows<'py>(shots: &Bound<'py, PyAny>) -> PyResult<PyReadonlyArray2<'py, u8>> {
    // bool arrays are viewed as uint8 without copying.
    let np = shots.py().import("numpy")?;
    let arr = np.call_method1("asarray", (shots,))?;
    let arr = if arr.getattr("dtype")?.str()? == "bool" {
        arr.call_method1("view", (np.getattr("uint8")?,))?
    } else {
        arr
    };
    arr.extract()
        .map_err(|_| err("expected a 2D array of bool or uint8"))
}

fn as_u8_row<'py>(syndrome: &Bound<'py, PyAny>) -> PyResult<PyReadonlyArray1<'py, u8>> {
    let np = syndrome.py().import("numpy")?;
    let arr = np.call_method1("asarray", (syndrome,))?;
    // Not a cast, which would turn 256 into 0.
    let arr = arr
        .call_method1("__ne__", (0,))?
        .call_method1("astype", (np.getattr("uint8")?,))?;
    arr.extract()
        .map_err(|_| err("expected a 1D array of bool or uint8"))
}

/// One `#[pymethods]` block per class: the constructors given, plus the shared methods.
macro_rules! decoder_methods {
    ($ty:ident, { $($ctor:tt)* }) => {
        #[pymethods]
        impl $ty {
            $($ctor)*

            #[getter]
            fn num_detectors(&self) -> usize {
                self.num_detectors
            }
            #[getter]
            fn num_observables(&self) -> usize {
                self.num_observables
            }

            /// Predicted observable flips (uint8 array) for one shot's detection events
            /// (1D array of bool/uint8, one entry per detector).
            fn decode<'py>(
                &self,
                py: Python<'py>,
                syndrome: &Bound<'py, PyAny>,
            ) -> PyResult<Bound<'py, PyArray1<u8>>> {
                let row = as_u8_row(syndrome)?;
                let events = events_of(row.as_array());
                if events.iter().any(|&d| d >= self.num_detectors) {
                    return Err(err("the syndrome has more detectors than the model"));
                }
                let mut d = self.inner.clone();
                // The trait method: `Matching` has its own `decode`, which is never correlated.
                let p = Decoder::decode(&mut d, &events).map_err(err)?;
                let bits: Vec<u8> = (0..self.num_observables)
                    .map(|k| (p >> k & 1) as u8)
                    .collect();
                Ok(bits.into_pyarray(py))
            }

            /// Predictions for many shots: a (shots, detectors) array of bool/uint8, or
            /// (shots, ceil(detectors/8)) uint8 with `bit_packed_shots=True`. Returns a
            /// (shots, observables) uint8 array, packed with `bit_packed_predictions=True`.
            #[pyo3(signature = (shots, *, bit_packed_shots = false,
                bit_packed_predictions = false, threads = None))]
            fn decode_batch<'py>(
                &self,
                py: Python<'py>,
                shots: &Bound<'py, PyAny>,
                bit_packed_shots: bool,
                bit_packed_predictions: bool,
                threads: Option<usize>,
            ) -> PyResult<Bound<'py, PyArray2<u8>>> {
                let arr = as_u8_rows(shots)?;
                let view = arr.as_array();
                let unpacked;
                let width = self.num_detectors.div_ceil(8);
                if bit_packed_shots && view.ncols() != width {
                    return Err(err(format!(
                        "bit-packed shots have {} bytes each but {} detectors take {width}",
                        view.ncols(),
                        self.num_detectors
                    )));
                }
                let view = if bit_packed_shots {
                    unpacked = unpack(view, self.num_detectors);
                    unpacked.view()
                } else {
                    view
                };
                if view.ncols() > self.num_detectors {
                    return Err(err(format!(
                        "shots have {} columns but the model has {} detectors",
                        view.ncols(),
                        self.num_detectors
                    )));
                }
                let (d, no) = (&self.inner, self.num_observables);
                let threads = threads.unwrap_or_else(all_cores);
                let out = py
                    .detach(|| decode_rows(d, view, no, threads))
                    .map_err(err)?;
                let out = if bit_packed_predictions {
                    pack(&out.mapv(|v| v != 0))
                } else {
                    out
                };
                Ok(out.into_pyarray(py))
            }
        }
    };
}

/// Minimum-weight perfect matching (PyMatching 2's sparse blossom, same predictions).
#[pyclass(module = "rusq", frozen)]
struct Matching {
    inner: rusq_decode::Matching,
    num_detectors: usize,
    num_observables: usize,
}

decoder_methods!(Matching, {
    /// From a decomposed model (`decompose_errors=True`), as PyMatching's
    /// `Matching.from_detector_error_model`.
    #[new]
    #[pyo3(signature = (dem, *, enable_correlations = false))]
    fn new(dem: &Bound<'_, PyAny>, enable_correlations: bool) -> PyResult<Matching> {
        let dem = to_dem(dem)?;
        let (nd, no) = dem_counts(&dem)?;
        if no > 64 {
            return Err(err("at most 64 observables"));
        }
        let mut inner = if enable_correlations {
            rusq_decode::matching_from_dem_with_correlations(&dem)
        } else {
            rusq_decode::matching_from_dem(&dem)
        }
        .map_err(err)?;
        inner.prepare().map_err(err)?;
        Ok(Matching {
            inner,
            num_detectors: nd,
            num_observables: no,
        })
    }

    #[staticmethod]
    #[pyo3(signature = (dem, *, enable_correlations = false))]
    fn from_detector_error_model(
        dem: &Bound<'_, PyAny>,
        enable_correlations: bool,
    ) -> PyResult<Matching> {
        Matching::new(dem, enable_correlations)
    }
});

/// BP+OSD (port of the `ldpc` package), for hyperedge models and qLDPC codes.
#[pyclass(module = "rusq", frozen)]
struct BpOsdDecoder {
    inner: BpOsd,
    num_detectors: usize,
    num_observables: usize,
}

decoder_methods!(BpOsdDecoder, {
    #[new]
    #[pyo3(signature = (dem, *, max_iter = 0, osd_method = "osd0", osd_order = 0,
        ms_scaling_factor = 1.0))]
    fn new(
        dem: &Bound<'_, PyAny>,
        max_iter: usize,
        osd_method: &str,
        osd_order: usize,
        ms_scaling_factor: f64,
    ) -> PyResult<BpOsdDecoder> {
        let dem = to_dem(dem)?;
        let (nd, no) = dem_counts(&dem)?;
        let osd_method = match osd_method {
            "osd0" => OsdMethod::Osd0,
            "osd_cs" => OsdMethod::CombinationSweep,
            "osd_e" => OsdMethod::Exhaustive,
            m => {
                return Err(err(format!(
                    "unknown osd_method '{m}' (osd0, osd_cs, osd_e)"
                )));
            }
        };
        let opts = BpOsdOptions {
            max_iter,
            bp_method: BpMethod::MinimumSum,
            ms_scaling_factor,
            osd_method,
            osd_order,
            ..BpOsdOptions::default()
        };
        Ok(BpOsdDecoder {
            inner: BpOsd::from_dem(&dem, opts).map_err(err)?,
            num_detectors: nd,
            num_observables: no,
        })
    }
});

/// Relay-BP (port of IBM's `relay-bp`), for qLDPC codes.
#[pyclass(module = "rusq", frozen)]
struct RelayBpDecoder {
    inner: RelayBp,
    num_detectors: usize,
    num_observables: usize,
}

decoder_methods!(RelayBpDecoder, {
    #[new]
    #[pyo3(signature = (dem, *, pre_iter = 80, num_sets = 300, set_max_iter = 60,
        gamma0 = 0.1, stop_nconv = 1))]
    fn new(
        dem: &Bound<'_, PyAny>,
        pre_iter: usize,
        num_sets: usize,
        set_max_iter: usize,
        gamma0: f64,
        stop_nconv: usize,
    ) -> PyResult<RelayBpDecoder> {
        let dem = to_dem(dem)?;
        let (nd, no) = dem_counts(&dem)?;
        let opts = RelayOptions {
            pre_iter,
            num_sets,
            set_max_iter,
            gamma0: Some(gamma0),
            stopping: StoppingCriterion::NConv(stop_nconv),
            ..RelayOptions::default()
        };
        Ok(RelayBpDecoder {
            inner: RelayBp::from_dem(&dem, opts).map_err(err)?,
            num_detectors: nd,
            num_observables: no,
        })
    }
});

// ------------------------------------------------------------------ estimate

/// Samples `shots` shots of `circuit`, decodes them with matching and counts logical
/// errors, batch by batch on all cores (memory stays small). Returns a dict.
#[pyfunction]
#[pyo3(signature = (circuit, shots, *, seed = None, threads = None,
    enable_correlations = false))]
fn estimate<'py>(
    py: Python<'py>,
    circuit: &Circuit,
    shots: usize,
    seed: Option<u64>,
    threads: Option<usize>,
    enable_correlations: bool,
) -> PyResult<Bound<'py, PyDict>> {
    let seed = seed.unwrap_or_else(random_seed);
    let threads = threads.unwrap_or_else(all_cores);
    let c = &circuit.inner;
    let errors = py
        .detach(|| {
            let opts = DemOptions {
                decompose_errors: true,
                ..DemOptions::default()
            };
            let dem = rusq_stab::detector_error_model(c, &opts)?;
            let mut m = if enable_correlations {
                rusq_decode::matching_from_dem_with_correlations(&dem)?
            } else {
                rusq_decode::matching_from_dem(&dem)?
            };
            m.prepare().map_err(|e| e.to_string())?;
            rusq_decode::sample_and_count_logical_errors(&m, c, shots, seed, threads)
        })
        .map_err(err)?;
    let rate = errors as f64 / shots.max(1) as f64;
    let d = PyDict::new(py);
    d.set_item("shots", shots)?;
    d.set_item("errors", errors)?;
    d.set_item("logical_error_rate", rate)?;
    d.set_item(
        "standard_error",
        (rate * (1.0 - rate) / shots.max(1) as f64).sqrt(),
    )?;
    d.set_item("seed", seed)?;
    Ok(d)
}

/// Logical error rates of many circuits and decoders, with a stopping rule, saved while
/// they run and resumed where they stopped. Names and file format follow `sinter.collect`.
///
/// - `tasks`: pairs `(circuit, metadata)`; the metadata is a dict such as `{"d": 5}`.
/// - `decoders`: `"matching"`, `"matching_correlated"`, `"bposd"`, `"relay"`, with options
///   after the name: `"bposd max_iter=30 osd_method=osd_cs osd_order=5"`.
/// - `max_shots` is rounded up to whole batches of 1024. `max_errors` stops a task early.
/// - `progress`: called with the dict of a task whenever its progress has been saved.
///
/// Returns a list of dicts, for each circuit one per decoder. The counts depend only on the
/// tasks, the limits and `seed`: not on `threads`, and not on interruptions.
#[pyfunction]
#[pyo3(signature = (tasks, *, max_shots, max_errors = None, decoders = None,
    save_resume_filepath = None, seed = 0, threads = None, progress = None))]
#[allow(clippy::too_many_arguments)]
fn collect<'py>(
    py: Python<'py>,
    tasks: Vec<(Py<Circuit>, Bound<'py, PyDict>)>,
    max_shots: u64,
    max_errors: Option<u64>,
    decoders: Option<Vec<String>>,
    save_resume_filepath: Option<std::path::PathBuf>,
    seed: u64,
    threads: Option<usize>,
    progress: Option<Py<PyAny>>,
) -> PyResult<Vec<Py<PyDict>>> {
    let decoders = decoders.unwrap_or_else(|| vec!["matching".into()]);
    let decoders: Result<Vec<DecoderSpec>, String> = decoders.iter().map(|d| d.parse()).collect();
    let decoders = decoders.map_err(err)?;
    let kwargs = PyDict::new(py);
    kwargs.set_item("sort_keys", true)?;
    kwargs.set_item("separators", (",", ":"))?;
    let dumps = py.import("json")?.getattr("dumps")?;
    let (mut all, mut labels) = (Vec::new(), Vec::new());
    for (circuit, metadata) in &tasks {
        let text: String = dumps.call((metadata,), Some(&kwargs))?.extract()?;
        for decoder in &decoders {
            all.push(Task {
                circuit: circuit.get().inner.clone(),
                decoder: decoder.clone(),
                metadata: text.clone(),
            });
            labels.push(metadata.clone().unbind());
        }
    }
    let options = CollectOptions {
        max_shots,
        max_errors,
        save: save_resume_filepath,
        seed,
        threads: threads.unwrap_or_else(all_cores),
        // Ctrl+C is noticed between two saves.
        save_every: std::time::Duration::from_secs(2),
    };
    let dict = |py: Python<'_>, i: usize, s: &TaskStats| -> PyResult<Py<PyDict>> {
        let d = PyDict::new(py);
        d.set_item("json_metadata", labels[i].bind(py))?;
        d.set_item("decoder", all[i].decoder.to_string())?;
        d.set_item("shots", s.shots)?;
        d.set_item("errors", s.errors)?;
        d.set_item("logical_error_rate", s.rate())?;
        d.set_item("standard_error", s.standard_error())?;
        d.set_item("seconds", s.seconds)?;
        d.set_item("strong_id", all[i].id(seed))?;
        Ok(d.unbind())
    };
    // An exception from Python, on its way through Rust.
    let mut raised = None;
    let found = py.detach(|| {
        rusq_decode::collect::collect(&all, &options, |i, s| {
            let called = Python::attach(|py| {
                py.check_signals()?;
                if let Some(f) = &progress {
                    f.call1(py, (dict(py, i, s)?,))?;
                }
                Ok(())
            });
            called.map_err(|e: PyErr| {
                raised = Some(e);
                String::new()
            })
        })
    });
    if let Some(e) = raised {
        return Err(e);
    }
    let found = found.map_err(err)?;
    found
        .iter()
        .enumerate()
        .map(|(i, s)| dict(py, i, s))
        .collect()
}

#[pymodule]
fn rusq(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Circuit>()?;
    m.add_class::<DetectorSampler>()?;
    m.add_class::<MeasurementSampler>()?;
    m.add_class::<DetectorErrorModel>()?;
    m.add_class::<Diagram>()?;
    m.add_class::<PauliString>()?;
    m.add_class::<Tableau>()?;
    m.add_class::<ExplainedError>()?;
    m.add_class::<CircuitErrorLocation>()?;
    m.add_class::<Matching>()?;
    m.add_class::<BpOsdDecoder>()?;
    m.add_class::<RelayBpDecoder>()?;
    m.add_function(wrap_pyfunction!(estimate, m)?)?;
    m.add_function(wrap_pyfunction!(collect, m)?)?;
    Ok(())
}

"""The Python bindings against Stim, PyMatching, ldpc and relay-bp.

Build and run from the repo root:
    (cd rusq_py && VIRTUAL_ENV=../.venv ../.venv/bin/maturin develop --release)
    .venv/bin/python -m pytest rusq_py/tests -q
"""

import re
from pathlib import Path
from xml.etree import ElementTree

import numpy as np
import pymatching
import pytest
import sinter
import stim

import rusq

TASKS = [
    ("surface_code:rotated_memory_z", 3, 3),
    ("surface_code:rotated_memory_x", 5, 2),
    ("surface_code:unrotated_memory_z", 3, 2),
    ("repetition_code:memory", 7, 5),
    ("color_code:memory_xyz", 5, 3),
]
NOISE = dict(after_clifford_depolarization=0.004, before_measure_flip_probability=0.003,
             after_reset_flip_probability=0.002, before_round_data_depolarization=0.001)


def both(task, d, r, **noise):
    return (rusq.Circuit.generated(task, distance=d, rounds=r, **noise),
            stim.Circuit.generated(task, distance=d, rounds=r, **noise))


@pytest.mark.parametrize("task,d,r", TASKS)
def test_generated_circuits_and_counts_match_stim(task, d, r):
    ours, theirs = both(task, d, r, **NOISE)
    assert str(ours) == str(theirs)
    assert (ours.num_qubits, ours.num_measurements, ours.num_detectors, ours.num_observables) == (
        theirs.num_qubits, theirs.num_measurements, theirs.num_detectors, theirs.num_observables)
    # Parsing Stim's text gives the same circuit back.
    assert str(rusq.Circuit(str(theirs))) == str(theirs)


@pytest.mark.parametrize("task,d,r", TASKS)
@pytest.mark.parametrize("opts", [{}, {"decompose_errors": True}, {"flatten_loops": True},
                                  {"decompose_errors": True, "flatten_loops": True}])
def test_detector_error_models_match_stim(task, d, r, opts):
    ours, theirs = both(task, d, r, **NOISE)
    if task.startswith("color") and opts.get("decompose_errors"):
        with pytest.raises(ValueError, match="decompose"):
            ours.detector_error_model(**opts)
        return
    dem = ours.detector_error_model(**opts)
    expected = theirs.detector_error_model(**opts)
    assert stim.DetectorErrorModel(str(dem)).approx_equals(expected, atol=1e-12)
    assert (dem.num_detectors, dem.num_observables) == (expected.num_detectors, expected.num_observables)
    # Stim's text parses to the same model up to rounding.
    assert stim.DetectorErrorModel(str(rusq.DetectorErrorModel(str(expected)))).approx_equals(
        expected, atol=1e-12)


def test_approximate_disjoint_errors_threshold():
    # A PAULI_CHANNEL_2 component of 0.6: approximated below a threshold of 1, refused at 0.5.
    text = ("R 0 1\nPAULI_CHANNEL_2(0, 0, 0, 0.6, 0, 0, 0, 0, 0, 0, 0, 0, 0.1, 0, 0) 0 1\n"
            "M 0 1\nDETECTOR rec[-1]\nDETECTOR rec[-2]\n")
    dem = rusq.Circuit(text).detector_error_model(approximate_disjoint_errors=1)
    expected = stim.Circuit(text).detector_error_model(approximate_disjoint_errors=1)
    assert stim.DetectorErrorModel(str(dem)).approx_equals(expected, atol=1e-12)
    with pytest.raises(ValueError, match="approximate_disjoint_errors"):
        rusq.Circuit(text).detector_error_model(approximate_disjoint_errors=0.5)


def test_noiseless_sampling_matches_stim_exactly():
    text = "X 1 3\nH 4\nH 4\nCX 3 5\nM 0 1 2 3 4 5\nRX 7\nMX 7\nMPP Z0*Z1\nM !1\nDETECTOR rec[-1] rec[-2]\n"
    ours = rusq.Circuit(text).compile_sampler(seed=1).sample(100)
    theirs = stim.Circuit(text).compile_sampler(seed=1).sample(100)
    assert ours.dtype == np.bool_ and np.array_equal(ours, theirs)
    packed = rusq.Circuit(text).compile_sampler(seed=1).sample(100, bit_packed=True)
    assert np.array_equal(packed, np.packbits(theirs, axis=1, bitorder="little"))


def z_scores(a, b):
    """Per-column z-scores of the difference of two Bernoulli sample means."""
    pa, pb = a.mean(axis=0), b.mean(axis=0)
    p = (pa + pb) / 2
    se = np.sqrt(np.maximum(p * (1 - p), 1e-12) * (1 / len(a) + 1 / len(b)))
    return np.abs(pa - pb) / se


def test_detector_and_measurement_rates_match_stim():
    ours, theirs = both("surface_code:rotated_memory_z", 3, 3, **NOISE)
    shots = 200_000
    d1, o1 = ours.compile_detector_sampler(seed=5).sample(shots, separate_observables=True)
    d2, o2 = theirs.compile_detector_sampler(seed=5).sample(shots, separate_observables=True)
    z = z_scores(np.hstack([d1, o1]), np.hstack([d2, o2]))
    assert z.max() < 5, z.max()
    # Pairs of detectors too: correlations, not only marginals.
    pairs = [(i, j) for i in range(0, d1.shape[1], 3) for j in range(i + 1, d1.shape[1], 5)]
    a = np.array([d1[:, i] & d1[:, j] for i, j in pairs]).T
    b = np.array([d2[:, i] & d2[:, j] for i, j in pairs]).T
    assert z_scores(a, b).max() < 5
    m1 = ours.compile_sampler(seed=2).sample(100_000)
    m2 = theirs.compile_sampler(seed=2).sample(100_000)
    assert z_scores(m1, m2).max() < 5


def test_sampler_seeds_shapes_and_layouts():
    c = rusq.Circuit.generated("surface_code:rotated_memory_z", distance=3, rounds=3, **NOISE)
    s1, s2 = c.compile_detector_sampler(seed=9), c.compile_detector_sampler(seed=9)
    a1, a2 = s1.sample(3000), s2.sample(3000)
    assert np.array_equal(a1, a2), "the same seed gives the same shots"
    assert not np.array_equal(s1.sample(3000), a1), "the next call gives new shots"
    dets, obs = c.compile_detector_sampler(seed=9).sample(3000, separate_observables=True)
    assert np.array_equal(dets, a1)
    assert dets.shape == (3000, c.num_detectors) and obs.shape == (3000, c.num_observables)
    joined = c.compile_detector_sampler(seed=9).sample(3000, append_observables=True)
    assert np.array_equal(joined, np.hstack([dets, obs]))
    packed = c.compile_detector_sampler(seed=9).sample(3000, append_observables=True, bit_packed=True)
    assert np.array_equal(packed, np.packbits(joined, axis=1, bitorder="little"))
    assert c.compile_detector_sampler(seed=9).sample(0).shape == (0, c.num_detectors)


@pytest.mark.parametrize("task,d,r", TASKS[:4])
@pytest.mark.parametrize("correlations", [False, True])
def test_matching_matches_pymatching(task, d, r, correlations):
    ours, theirs = both(task, d, r, **NOISE)
    dem = theirs.detector_error_model(decompose_errors=True)
    pm = pymatching.Matching.from_detector_error_model(dem, enable_correlations=correlations)
    dets, obs = theirs.compile_detector_sampler(seed=7).sample(20_000, separate_observables=True)
    expected = pm.decode_batch(dets, enable_correlations=correlations)
    m = rusq.Matching(ours.detector_error_model(decompose_errors=True), enable_correlations=correlations)
    assert np.array_equal(m.decode_batch(dets), expected)
    assert np.array_equal(m.decode_batch(dets, threads=1), expected)
    # From Stim's model object and from text, bit-packed in and out, single shots.
    m2 = rusq.Matching.from_detector_error_model(dem, enable_correlations=correlations)
    packed = np.packbits(dets, axis=1, bitorder="little")
    got = m2.decode_batch(packed, bit_packed_shots=True, bit_packed_predictions=True)
    assert np.array_equal(got, np.packbits(expected, axis=1, bitorder="little"))
    # Single shots, including every shot (up to 200) that plain and correlated matching
    # decode differently: random shots rarely tell the two apart.
    other = pymatching.Matching.from_detector_error_model(dem, enable_correlations=True)
    telling = np.flatnonzero((other.decode_batch(dets, enable_correlations=False)
                              != other.decode_batch(dets, enable_correlations=True)).any(axis=1))
    if task.startswith("surface_code"):
        assert len(telling) > 0
    for i in [*range(0, 20_000, 997), *telling[:200]]:
        assert np.array_equal(m.decode(dets[i]), expected[i]), i
        assert np.array_equal(m.decode(dets[i]), pm.decode(dets[i], enable_correlations=correlations)), i
    assert (m.num_detectors, m.num_observables) == (pm.num_detectors, pm.num_fault_ids)


def test_bposd_matches_ldpc():
    from ldpc import BpOsdDecoder
    from ldpc.ckt_noise.dem_matrices import detector_error_model_to_check_matrices
    ours, theirs = both("color_code:memory_xyz", 5, 5, after_clifford_depolarization=0.003,
                        before_measure_flip_probability=0.003, after_reset_flip_probability=0.003,
                        before_round_data_depolarization=0.003)
    dets, obs = theirs.compile_detector_sampler(seed=3).sample(400, separate_observables=True)
    mats = detector_error_model_to_check_matrices(theirs.detector_error_model(),
                                                  allow_undecomposed_hyperedges=True)
    ref = BpOsdDecoder(mats.check_matrix, error_channel=list(mats.priors), max_iter=30,
                       bp_method="minimum_sum", ms_scaling_factor=0.625, schedule="parallel",
                       osd_method="osd_cs", osd_order=4)
    d8 = dets.astype(np.uint8)
    expected = np.array([mats.observables_matrix @ ref.decode(d8[i]) % 2 for i in range(len(d8))],
                        dtype=np.uint8)
    dec = rusq.BpOsdDecoder(ours.detector_error_model(), max_iter=30, ms_scaling_factor=0.625,
                            osd_method="osd_cs", osd_order=4)
    assert np.array_equal(dec.decode_batch(dets), expected)


def relay_matrices(dem):
    """Merged columns of a flat model, as Rusq's Relay-BP builds them."""
    ids, cols, obs, priors = {}, [], [], []
    for inst in dem.flattened():
        if inst.type != "error":
            continue
        p = inst.args_copy()[0]
        dets, o = set(), 0
        for t in inst.targets_copy():
            if t.is_relative_detector_id():
                dets ^= {t.val}
            elif t.is_logical_observable_id():
                o ^= 1 << t.val
        key = (tuple(sorted(dets)), o)
        if key not in ids:
            ids[key] = len(cols)
            cols.append(list(key[0]))
            obs.append(o)
            priors.append(0.0)
        q = priors[ids[key]]
        priors[ids[key]] = q * (1 - p) + p * (1 - q)
    return cols, obs, priors


def test_relay_bp_matches_relay_bp():
    import relay_bp
    from scipy.sparse import csr_matrix
    # Noisy, with few pre-iterations, so that the relay legs and their options matter.
    noisy = {k: 0.008 for k in NOISE}
    _, theirs = both("surface_code:rotated_memory_z", 5, 5, **noisy)
    dets, _ = theirs.compile_detector_sampler(seed=4).sample(400, separate_observables=True)
    # The same text for both. Stim prints fewer digits than its numbers have, and Rusq reads
    # the text; Relay-BP can turn a difference in the last bit into another answer.
    text = str(theirs.detector_error_model())
    cols, col_obs, priors = relay_matrices(stim.DetectorErrorModel(text))
    h = np.zeros((theirs.num_detectors, len(cols)), dtype=np.uint8)
    a = np.zeros((theirs.num_observables, len(cols)), dtype=np.uint8)
    for j, rows in enumerate(cols):
        h[rows, j] = 1
        a[0, j] = col_obs[j] & 1
    opts = dict(gamma0=0.3, pre_iter=5, num_sets=12, set_max_iter=15, stop_nconv=3)
    ref = relay_bp.RelayDecoderF64(csr_matrix(h), error_priors=np.array(priors), **opts)
    runner = relay_bp.ObservableDecoderRunner(ref, csr_matrix(a))
    expected = runner.decode_observables_batch(dets.astype(np.uint8)).astype(np.uint8)
    dec = rusq.RelayBpDecoder(text, **opts)
    assert np.array_equal(dec.decode_batch(dets), expected)


def test_estimate_counts_matching_errors():
    ours, theirs = both("surface_code:rotated_memory_z", 3, 3, **NOISE)
    r1 = rusq.estimate(ours, 50_000, seed=11)
    r2 = rusq.estimate(ours, 50_000, seed=11, threads=1)
    assert r1 == r2 and r1["shots"] == 50_000 and r1["seed"] == 11
    assert r1["logical_error_rate"] == r1["errors"] / 50_000
    # Close to PyMatching on Stim's samples (a different random stream).
    pm = pymatching.Matching.from_detector_error_model(theirs.detector_error_model(decompose_errors=True))
    dets, obs = theirs.compile_detector_sampler(seed=11).sample(50_000, separate_observables=True)
    theirs_errors = int(np.any(pm.decode_batch(dets) != obs, axis=1).sum())
    se = np.sqrt(r1["errors"] + theirs_errors)
    assert abs(r1["errors"] - theirs_errors) < 5 * se, (r1["errors"], theirs_errors)


def test_bad_input_raises_value_error():
    with pytest.raises(ValueError, match="FOO"):
        rusq.Circuit("FOO 0")
    with pytest.raises(ValueError):
        rusq.Circuit.generated("surface_code:nope", distance=3, rounds=1)
    with pytest.raises(ValueError):
        rusq.DetectorErrorModel("error(2) D0")
    with pytest.raises(ValueError, match="osd_method"):
        rusq.BpOsdDecoder("error(0.1) D0 L0", osd_method="magic")
    m = rusq.Matching("error(0.1) D0 L0\nerror(0.1) D0 D1")
    with pytest.raises(ValueError, match="detectors"):
        m.decode_batch(np.zeros((3, 5), dtype=bool))
    with pytest.raises(ValueError, match="detectors"):
        m.decode(np.ones(4, dtype=bool))
    assert np.array_equal(m.decode(np.array([1, 0], dtype=np.uint8)), [1])
    assert m.decode_batch(np.zeros((0, 2), dtype=bool)).shape == (0, 1)


def test_nonzero_syndrome_entries_are_events_in_every_dtype():
    m = rusq.Matching("error(0.1) D0 L0\nerror(0.1) D1 L1")
    for value, dtype in [(256, np.int64), (512, np.uint16), (-256, np.int32), (0.5, float),
                         (True, bool), (1, np.uint8)]:
        assert m.decode(np.array([value, 0], dtype=dtype)).tolist() == [1, 0], (value, dtype)


def test_bit_packed_shots_must_have_the_width_of_the_model():
    m = rusq.Matching("error(0.1) D0 L0\nerror(0.1) D9 L1")  # 10 detectors: 2 bytes
    good = np.array([[1, 0], [0, 2]], dtype=np.uint8)
    assert m.decode_batch(good, bit_packed_shots=True).tolist() == [[1, 0], [0, 1]]
    for width in [0, 1, 3]:
        with pytest.raises(ValueError, match="take 2"):
            m.decode_batch(np.zeros((2, width), dtype=np.uint8), bit_packed_shots=True)


def test_huge_requests_raise_value_error():
    small = rusq.Circuit("M 0\nDETECTOR rec[-1]")
    for sampler in [small.compile_sampler(seed=1), small.compile_detector_sampler(seed=1)]:
        for shots in [10**11, 2**63]:
            with pytest.raises(ValueError, match="memory"):
                sampler.sample(shots)
    with pytest.raises(ValueError, match="memory"):
        rusq.Circuit("H 16777215").compile_sampler().sample(1)
    with pytest.raises(ValueError, match="steps"):
        rusq.Circuit("REPEAT 9000000000000000000 {\nTICK\n}").compile_detector_sampler().sample(1)
    with pytest.raises(ValueError, match="nested"):
        rusq.Circuit("REPEAT 1 {\n" * 20000 + "M 0\n" + "}\n" * 20000)
    for decoder in [rusq.Matching, rusq.BpOsdDecoder, rusq.RelayBpDecoder]:
        with pytest.raises(ValueError, match="memory|largest supported"):
            decoder("error(0.1) D4000000000")


# ------------------------------------------------------------------ logical errors, explained

SEARCH = dict(dont_explore_detection_event_sets_with_size_above=4,
              dont_explore_edges_with_degree_above=4,
              dont_explore_edges_increasing_symptom_degree=True)


@pytest.mark.parametrize("task,d,r", TASKS)
def test_logical_errors_and_explanations_match_stim(task, d, r):
    ours, theirs = both(task, d, r, **NOISE)
    text = lambda errors: [str(e) for e in errors]
    for one in (False, True):
        kw = dict(reduce_to_one_representative_error=one)
        assert text(ours.explain_detector_error_model_errors(**kw)) == text(
            theirs.explain_detector_error_model_errors(**kw))
        kw = dict(canonicalize_circuit_errors=one)
        found = ours.shortest_graphlike_error(**kw)
        assert text(found) == text(theirs.shortest_graphlike_error(**kw))
        assert text(ours.search_for_undetectable_logical_errors(**SEARCH, **kw)) == text(
            theirs.search_for_undetectable_logical_errors(**SEARCH, **kw))
    assert len(found) == {"color_code:memory_xyz": 3}.get(task, d)
    assert ours.shortest_error_sat_problem() == theirs.shortest_error_sat_problem()
    assert (ours.likeliest_error_sat_problem(quantization=50)
            == theirs.likeliest_error_sat_problem(quantization=50))
    dem, expected = ours.detector_error_model(), theirs.detector_error_model()
    assert str(dem.shortest_graphlike_error()) == str(expected.shortest_graphlike_error())
    # Only the errors asked for.
    kw = dict(dem_filter=dem.shortest_graphlike_error())
    assert text(ours.explain_detector_error_model_errors(**kw)) == text(
        ours.shortest_graphlike_error())


def test_fields_of_an_explained_error_match_stim():
    text = """QUBIT_COORDS(2, 3) 1
        REPEAT 3 {
            TICK
            DEPOLARIZE2[pair](0.1) 0 1
            MPP(0.2) Z0*Z1
            DETECTOR(1, 5) rec[-1]
        }
        OBSERVABLE_INCLUDE(2) rec[-1]"""
    ours = rusq.Circuit(text).explain_detector_error_model_errors()
    theirs = stim.Circuit(text).explain_detector_error_model_errors()
    assert len(ours) == len(theirs) > 0
    for a, b in zip(ours, theirs):
        assert a.dem_error_terms == [(str(t.dem_target), list(t.coords)) for t in b.dem_error_terms]
        assert len(a.circuit_error_locations) == len(b.circuit_error_locations) > 0
        for f, g in zip(a.circuit_error_locations, b.circuit_error_locations):
            assert str(f) == str(g)
            assert (f.tick_offset, f.noise_tag) == (g.tick_offset, g.noise_tag)
            assert f.stack_frames == [(s.instruction_offset, s.iteration_index, s.instruction_repetitions_arg)
                                      for s in g.stack_frames]
            t = g.instruction_targets
            assert (f.gate, f.args) == (t.gate, list(t.args))
            assert f.target_range == (t.target_range_start, t.target_range_end)
            assert [c for _, c in f.flipped_pauli_product] == [list(p.coords) for p in g.flipped_pauli_product]
            if g.flipped_measurement is None:
                assert f.flipped_measurement is None
            else:
                index, observable = f.flipped_measurement
                assert index == g.flipped_measurement.record_index
                assert [c for _, c in observable] == [list(p.coords) for p in g.flipped_measurement.observable]


def test_searches_without_a_result_raise():
    circuit = rusq.Circuit("M(0.1) 0\nDETECTOR rec[-1]")
    with pytest.raises(ValueError):
        circuit.shortest_graphlike_error()
    with pytest.raises(ValueError):
        circuit.search_for_undetectable_logical_errors(**SEARCH)
    with pytest.raises(ValueError):
        circuit.detector_error_model().shortest_graphlike_error()
    with pytest.raises(ValueError, match="quantization"):
        circuit.likeliest_error_sat_problem(quantization=0)


# ------------------------------------------------------------------ experiments

def sweep():
    tasks = []
    for d in (3, 5):
        for p in (0.004, 0.01):
            c = rusq.Circuit.generated("surface_code:rotated_memory_z", distance=d, rounds=d,
                                       after_clifford_depolarization=p,
                                       before_measure_flip_probability=p)
            tasks.append((c, {"d": d, "p": p, "note": 'a, "b"'}))
    return tasks


def counts(stats):
    return [(s["shots"], s["errors"]) for s in stats]


def test_collect_agrees_with_sinter(tmp_path):
    tasks, file = sweep(), tmp_path / "x.csv"
    ours = rusq.collect(tasks, max_shots=200_000, max_errors=2000, decoders=["matching"],
                        save_resume_filepath=file)
    assert [s["json_metadata"] for s in ours] == [m for _, m in tasks]
    # Sinter reads the file, and finds the same counts.
    read = {s.strong_id: s for s in sinter.read_stats_from_csv_files(file)}
    assert len(read) == 4
    for s in ours:
        r = read[s["strong_id"]]
        assert (r.shots, r.errors, r.decoder) == (s["shots"], s["errors"], "matching")
        assert r.json_metadata == s["json_metadata"]
    # Sampling with Stim and decoding with PyMatching gives the same rates.
    for (circuit, _), s in zip(tasks, ours):
        c = stim.Circuit(str(circuit))
        dets, obs = c.compile_detector_sampler(seed=3).sample(200_000, separate_observables=True)
        m = pymatching.Matching(c.detector_error_model(decompose_errors=True))
        rate = (m.decode_batch(dets) != obs).any(axis=1).mean()
        sigma = np.hypot(s["standard_error"], np.sqrt(rate / 200_000))
        assert abs(rate - s["logical_error_rate"]) < 5 * sigma


def test_collect_resumes_after_an_exception(tmp_path):
    tasks, file = sweep(), tmp_path / "x.csv"
    kw = dict(max_shots=10_000, max_errors=300, decoders=["matching", "bposd max_iter=5"], seed=4)
    whole = rusq.collect(tasks, **kw)
    assert len(whole) == 8 and whole[1]["decoder"] == "bposd max_iter=5"

    class Stop(Exception):
        pass

    seen = []

    def stop(stats):
        seen.append(stats)
        if len(seen) == 3:
            raise Stop

    with pytest.raises(Stop):
        rusq.collect(tasks, progress=stop, save_resume_filepath=file, threads=1, **kw)
    assert len(sinter.read_stats_from_csv_files(file)) == 3
    assert counts(rusq.collect(tasks, save_resume_filepath=str(file), **kw)) == counts(whole)
    assert seen[0]["json_metadata"] == tasks[0][1] and seen[0]["errors"] > 0


def test_collect_refuses_bad_arguments():
    tasks = sweep()[:1]
    with pytest.raises(ValueError, match="unknown decoder"):
        rusq.collect(tasks, max_shots=10, decoders=["pymatching"])
    with pytest.raises(TypeError):
        rusq.collect([(tasks[0][0], {"d": object()})], max_shots=10)
    with pytest.raises(TypeError):
        rusq.collect(tasks)
    assert rusq.collect([], max_shots=10) == []


# ------------------------------------------------------------ Pauli strings, tableaus


def outcome(f):
    """What a call gives as text, or "an error"."""
    try:
        x = f()
    except (ValueError, IndexError):  # Stim is not always consistent about which
        return "an error"
    return x if isinstance(x, (bool, int, list, complex)) else str(x)


@pytest.mark.parametrize("arg", [
    "", "XYZ_", "xyz_I", "-iXX", "X1*Z5", "-iX1*Y1*Z0", "+-X", "X*Y", "Q", 3, 0, [1, 2, "Z", "_"],
    ["X"], [4], ["Q"],
])
def test_pauli_strings_are_made_like_in_stim(arg):
    assert outcome(lambda: rusq.PauliString(arg)) == outcome(lambda: stim.PauliString(arg))


EXPRESSIONS = [
    "p*q", "q*p", "p+q", "-p", "p*3", "2*p", "p*0", "p*1j", "-1j*p", "p[0]", "p[-1]",
    "p[99]", "p[1:]", "p[::-2]", "p.sign", "p.weight", "p.pauli_indices()", "p.pauli_indices('IY')",
    "p.commutes(q)", "p==q", "p==P(p)", "p!=q", "len(p)", "P('X')==P('X_')",
    "p.after(T.from_named_gate('CX'), targets=[2, 0])", "p.after(T.from_named_gate('CX'), targets=[2, 9])",
    "p.before(T.from_named_gate('C_XYZ'), targets=[1])", "p.after(T.from_named_gate('H'), targets=[0, 1])",
    "p.after(T.from_named_gate('ISWAP'), targets=[0, 1, 1, 2])", "p.after(T.from_named_gate('CX'), targets=[1])",
    "p.before(T.from_named_gate('CXSWAP'), targets=[0, 1, 1, 2])",
    "p.after(T.from_named_gate('S'), targets=[0, 0, 1])", "p.after(T.from_named_gate('S'), targets=[])",
]


@pytest.mark.parametrize("expression", EXPRESSIONS)
def test_pauli_string_operations_match_stim(expression):
    for a, b in [("-iXYZ_", "YYX"), ("+ZZZ", "-X_X"), ("XXXXX", "iZZ_YY")]:
        ours, theirs = [
            outcome(lambda: eval(expression, {
                "P": m.PauliString, "T": m.Tableau, "p": m.PauliString(a), "q": m.PauliString(b)}))
            for m in (rusq, stim)
        ]
        assert ours == theirs, (a, b)


def test_pauli_strings_and_numpy():
    p = rusq.PauliString("-XY_Z")
    xs, zs = p.to_numpy()
    assert xs.tolist() == [True, True, False, False] and zs.tolist() == [False, True, False, True]
    assert rusq.PauliString.from_numpy(xs=xs, zs=zs, sign=-1) == p
    with pytest.raises(ValueError):
        rusq.PauliString.from_numpy(xs=xs, zs=zs[:2])
    q = p.copy()
    q[2], q[0], q.sign = "X", 0, 1j
    assert (str(q), str(p)) == ("+i_YXZ", "-XY_Z")
    assert repr(p) == 'rusq.PauliString("-XY_Z")'
    assert rusq.PauliString.random(50, seed=1) == rusq.PauliString.random(50, seed=1)
    assert rusq.PauliString.random(50) != rusq.PauliString.random(50)
    with pytest.raises(TypeError):
        hash(p)  # it can change


UNITARY = [n for n, g in stim.gate_data().items() if g.is_unitary and n not in ("SPP", "SPP_DAG")]


@pytest.mark.parametrize("name", [*UNITARY, "CNOT", "M", "X_ERROR", "TICK", "NOPE"])
def test_gate_tableaus_match_stim(name):
    def rows(t):
        return [str(f(q)) for q in range(len(t)) for f in (t.x_output, t.y_output, t.z_output)]
    try:
        theirs = rows(stim.Tableau.from_named_gate(name))
    except (ValueError, IndexError):
        with pytest.raises(ValueError):
            rusq.Tableau.from_named_gate(name)
        return
    ours = rusq.Tableau.from_named_gate(name)
    assert rows(ours) == theirs
    assert rows(ours.inverse()) == rows(stim.Tableau.from_named_gate(name).inverse())


def test_circuits_and_random_tableaus_match_stim():
    def rows(t):
        return [str(p) for q in range(len(t)) for p in (t.x_output(q), t.y_output(q), t.z_output(q))]

    def ours(t):
        n = range(len(t))
        return rusq.Tableau.from_conjugated_generators(
            xs=[rusq.PauliString(str(t.x_output(q))) for q in n],
            zs=[rusq.PauliString(str(t.z_output(q))) for q in n])

    for n in [1, 2, 3, 5, 9, 70]:
        a, b = stim.Tableau.random(n), stim.Tableau.random(n)
        x, y = ours(a), ours(b)
        assert rows(x) == rows(a) and rows(x.inverse()) == rows(a.inverse())
        assert rows(x.then(y)) == rows(a.then(b)) and rows(x * y) == rows(a * b)
        assert x.then(x.inverse()) == rusq.Tableau(n) and x != rusq.Tableau(n + 1)
        circuit = x.to_circuit()
        assert rows(stim.Circuit(str(circuit)).to_tableau()) == rows(a)
        assert circuit.to_tableau() == x
        p = stim.PauliString.random(n)
        q = rusq.PauliString(str(p))
        assert str(x(q)) == str(a(p)) == str(q.after(circuit))
        assert q.after(circuit).before(circuit) == q
        s = x.to_stabilizers()
        assert [str(p) for p in s] == [str(p) for p in a.to_stabilizers()]
        assert rusq.Tableau.from_stabilizers(s).to_stabilizers() == s
    assert rusq.Tableau.random(4, seed=2) == rusq.Tableau.random(4, seed=2)


@pytest.mark.parametrize("text", [
    "M 0", "H 0\nM(0.1) 0", "R 0", "X_ERROR(0.1) 0", "MR 0", "H 0\nTICK\nCX 0 1", "CX rec[-1] 0",
    "MPP X0*X1\nS 1", "REPEAT 3 {\nS 0\n}",
])
def test_what_has_a_tableau_matches_stim(text):
    flags = ["ignore_noise", "ignore_measurement", "ignore_reset"]
    for k in range(8):
        kw = {f: bool(k >> i & 1) for i, f in enumerate(flags)}
        results = []
        for m in (rusq, stim):
            def rows():
                t = m.Circuit(text).to_tableau(**kw)
                return [str(f(q)) for q in range(len(t)) for f in (t.x_output, t.z_output)]
            results.append(outcome(rows))
        assert results[0] == results[1], kw


def test_wrong_tableau_arguments_raise():
    P, T = rusq.PauliString, rusq.Tableau
    for bad in [
        lambda: T.from_stabilizers([P("X"), P("Z")]),
        lambda: T.from_stabilizers([P("XX")]),
        lambda: T.from_conjugated_generators(xs=[P("X")], zs=[P("X")]),
        lambda: T.from_conjugated_generators(xs=[P("X")], zs=[]),
        lambda: T(2).then(T(3)),
        lambda: T(2)(P("X")),
        lambda: P("XX").after(T(2)),
        lambda: P("XX").after(T(2), targets=[0, 0]),
        lambda: P("XX").after(T(2), targets=[0]),
        lambda: P("XX").after(T(2), targets=[0, 2]),
        lambda: P("XX").after(rusq.Circuit("H 0"), targets=[0]),
        lambda: P("X").after(rusq.Circuit("H 1")),
        lambda: P(10**15),
        lambda: rusq.Circuit("H 16777214").to_tableau(),
        lambda: T(10**9),
        lambda: P("XX") * 10**15,
        lambda: P.random(10**15),
        lambda: T.random(10**9),
        lambda: P("XX") * 2j,
    ]:
        with pytest.raises(ValueError):
            bad()
    for bad in [lambda: T(2).x_output(2), lambda: P("XX")[2], lambda: P("XX")[-3]]:
        with pytest.raises(IndexError):
            bad()


def test_without_a_seed_every_sampler_is_different():
    """The seed came from the clock: two samplers made in the same microsecond agreed."""
    qubits = " ".join(map(str, range(60)))
    circuit = rusq.Circuit(f"X_ERROR(0.5) {qubits}\nM {qubits}")
    samplers = [circuit.compile_sampler() for _ in range(2000)]
    assert len({s.sample(1).tobytes() for s in samplers}) == 2000
    assert len({str(rusq.PauliString.random(40)) for _ in range(2000)}) == 2000


# ------------------------------------------------------------ diagrams, the guide


@pytest.mark.parametrize("task", ["surface_code:unrotated_memory_x", "color_code:memory_xyz"])
def test_diagrams_match_stim(task):
    ours, theirs = both(task, 3, 50, after_clifford_depolarization=0.01)
    assert str(ours.diagram()) == str(theirs.diagram("timeline-text"))
    assert ours.diagram()._repr_svg_() is None
    svg = ours.diagram("timeline-svg")
    assert ElementTree.fromstring(svg._repr_svg_()).tag.endswith("svg")
    with pytest.raises(ValueError):
        ours.diagram("match-graph")


def test_the_guide_runs_and_prints_what_it_says(tmp_path, monkeypatch, capsys):
    guide = Path(__file__, "../../../docs/guide.md").resolve().read_text()
    blocks = re.findall(r"^```(\w+)\n(.*?)^```$", guide, re.M | re.S)
    monkeypatch.chdir(tmp_path)
    names, checked = {}, 0
    for (kind, code), (next_kind, printed) in zip(blocks, blocks[1:] + [("", "")]):
        if kind == "python":
            exec(compile(code, "docs/guide.md", "exec"), names)
            out = capsys.readouterr().out
            assert out == (printed if next_kind == "text" else ""), code
            checked += 1
    assert checked >= 10

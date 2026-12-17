# rust_matching: the sparse blossom decoder as a standalone crate

Date: 2026-12-17. Status: **extracted** into its own repository,
https://github.com/durmusgulbahar/rust_matching (public since 2026-12-17), first commit
`617759b`. Rusq
depends on it. Not published: `publish = false` until the test plan below is done.

## Decision
- **Publish only the matching decoder first,** as its own crate, named `rust_matching`.
  The name is free on crates.io; the API returned 404 on 2026-12-17.
- **The rest of Rusq waits.** It gets a new name and is published only once it is mature
  (see `cargo-crate-open-source-roadmap.md`).
- **Why matching first:**
  - It is the most self-contained part of Rusq and the best tested.
  - It is bit-identical to PyMatching 2.4, the decoder the field uses.
  - Rust has no maintained, pure-Rust PyMatching-grade decoder. `fusion-blossom` measured
    12–46x slower than PyMatching. The `pymatching` crate is bindings to the C++ library,
    not a Rust implementation.

## Extraction (2026-12-17)
- **The `rust_matching` repository holds:**
  - the decoder: `src/lib.rs` (was `mod.rs`), `flooder.rs`, `mwpm.rs`, `search.rs`;
  - `src/dem.rs`: Rusq's DEM types, `from_dem_str` and `flattened`, nothing else. The
    crate has no dependencies;
  - the tests that only need the decoder: exact against PyMatching (QEC, DEMs, graphs,
    correlated) and brute force, plus a new `tests/dem.rs` for the parser (3 tests);
  - the fixtures and their generators; Apache-2.0 `LICENSE`, `NOTICE` crediting PyMatching
    (and Stim for the format); a README; CI on Linux, macOS, Windows and the MSRV (1.88).
  - 21 tests in all, clippy and fmt clean.
- **Rusq uses it** as a git dependency pinned to a commit (workspace `Cargo.toml`):
  - `rusq_decode` re-exports `Matching` and `MergeStrategy`, and keeps
    `rusq_decode::matching` as an alias of the crate.
  - `to_matching_dem` copies a Rusq `Dem` into the crate's `Dem`, instruction for
    instruction, so probabilities are not rounded.
  - `matching_from_dem` and `matching_from_dem_with_correlations` take a Rusq DEM; they
    replace `Matching::from_dem` at Rusq's call sites.
  - The `Decoder` impl for `Matching` moved to `rusq_decode`.
- **Rusq's matching tests stay:** they now run against the dependency, through the
  conversion, and they also cover the sampling pipeline.
- **Checks after the split:**
  - workspace: 276 tests passed (286 before, minus the 10 unit tests that moved);
  - Python: 41 tests passed;
  - `rusq predict` at d=21 with 50k shots gave the same predictions byte for byte, at
    2.0 s on one thread (2.38 s before the split, one run).
- **CI:** Rusq's CI could not fetch the repository while it was private. The user made it
  public, so cargo fetches it with no credentials (checked with an empty `CARGO_HOME`).

## What it was before the extraction
`rusq_decode/src/matching/`, 2832 lines: a line-by-line Rust port of PyMatching 2.4's
sparse blossom.

| file | lines | content |
|---|---|---|
| `mod.rs` | 917 | public `Matching`: graph building (edge by edge or from a DEM), merge strategies, weight discretization (≤ 2^24, as PyMatching), decoding, correlated reweighting |
| `flooder.rs` | 968 | graph flooder: region growth, radix-heap event queue, collisions |
| `mwpm.rs` | 569 | blossom logic: alternating trees, blossom formation and shattering, match extraction |
| `search.rs` | 378 | bidirectional Dijkstra for decoding to edges and correlated matching |

Public API:
- **Building the graph:**
  - `Matching::new` builds an empty graph, which `add_edge`, `add_boundary_edge` and
    `set_boundary_nodes` fill in.
  - `Matching::from_dem` builds it from a model, and
    `Matching::from_dem_with_correlations` adds correlated weights.
  - `MergeStrategy` and `merge_weights` decide what happens to parallel edges.
- **Inspecting it:** `num_nodes`, `num_detectors`, `num_observables`, `num_edges`, `edge`
  and `ignored_hyperedges`.
- **Decoding:** `prepare`, then `decode` / `decode_with_weight`, and
  `decode_correlated(_with_weight)`. `decode_to_edges(_correlated)` returns the solution
  as edges.
- **Through the `Decoder` trait:** with `decode_samples` (and its parallel version) and
  `sample_and_count_logical_errors`.

Dependencies to remove for a standalone crate:
- **`rusq_stab::Dem`**, used in `from_dem`. The `.dem` text format is small, and
  `Dem::from_dem_str` is about 150 lines.
- **The `Decoder` trait and batch helpers in `rusq_decode`.** The helpers that need
  `rusq_stab` sampling stay in Rusq.

### Performance (M3, against PyMatching 2.4, identical predictions on every shot)

| d | p | PyMatching µs/shot | rust_matching µs/shot | ratio |
|---|---|---|---|---|
| 5 | 0.001 | 0.25 | 0.21 | 0.86 |
| 9 | 0.01 | 32.39 | 33.29 | 1.03 |
| 17 | 0.001 | 11.77 | 9.47 | 0.80 |
| 21 | 0.001 | 22.85 | 18.61 | 0.81 |
| 21 | 0.005 | 200.62 | 200.95 | 1.00 |

- **One thread:** 20% faster at low p, at parity at high p.
- **Threads:** one graph is shared across threads (`Arc`); 8 threads give about 4x.
- **Correlated matching** (d=5, p=0.005, 100k shots): PyMatching 0.43 s, ours 0.45 s on 1
  thread and 0.10 s on 8, with the same predictions.
- **Memory:** decoding 1M shots of d=5 takes 17 MB in Rust; PyMatching's Python flow
  takes 122 MB.

## Tests today
`rusq_decode/tests/matching.rs`, `rusq_decode/tests/correlated.rs`:

| test | oracle | size |
|---|---|---|
| `qec_shots_match_pymatching_exactly` | PyMatching 2.4: prediction and weight | 27 QEC circuits |
| `dem_shots_match_pymatching_exactly` | PyMatching | 76 DEMs |
| `graph_shots_match_pymatching_exactly` | PyMatching, all merge strategies | 250 hand-built and random graphs |
| `matches_exact_minimum_weight_on_small_graphs` | brute force over all edge subsets (independent of PyMatching) | 300 graphs of 2–8 nodes, every syndrome |
| `logical_error_rates_match_stim_and_pymatching` | Stim + PyMatching curves | 7 curves |
| `batch_helpers_agree_with_single_shots`, `parallel_decoding_does_not_depend_on_threads` | self-consistency | — |
| `correlated_decoding_matches_pymatching_exactly` | PyMatching `enable_correlations` | 203 cases, 13,260 shots |
| `solution_edges_explain_the_syndrome_and_carry_the_weight` | property | correlated fixture |
| `correlations_lower_weights_and_need_correlated_errors` | property and a hand example | — |

Also from earlier work:
- Sabotage rounds on the port caught every injected bug (14/14 for correlated matching).
- The CLI and the Python bindings are checked against PyMatching's command line and
  Python API.

## Differential fuzzing results (2026-12-17)
- **Harness:**
  - `examples/diff_pymatching.rs` reads cases as JSON lines.
  - `fuzz/diff_pymatching.py` generates them with a seed and builds each in PyMatching
    2.4.
  - Three families:
    - Stim QEC circuits: random code, distance, rounds and noise, with `repeat` blocks;
      half loaded with correlations.
    - Random DEMs: up to 200 detectors and 64 observables, probabilities above, at and
      far below 0.5, hyperedges, separators, shifts, `repeat`. Half decomposed; most of
      those loaded with correlations.
    - Random graphs: up to 300 nodes; integral, float, log-likelihood and extreme
      weights (around 2^24 − 1, above it, 1e-9); every merge strategy; boundary nodes;
      observables up to 63.
  - Compared on every shot:
    - prediction and weight, as exact doubles;
    - solution edges, in PyMatching's order;
    - correlated prediction, weight and edges;
    - refusals of models, edges and unmatchable syndromes.
- **Bug in the first version of the harness:** it fed rust_matching the raw DEM text
  (17 digits), while PyMatching reads Stim's 16-digit printing. Fixed: both now read
  Stim's text.
- **Finding: PyMatching is not the same on every platform.**
  - Its macOS arm64 wheel is built with clang, which fuses
    `p_new * (1 - p_old) + p_old * (1 - p_new)` into `fma(p_new, 1 - p_old, p_old * (1 - p_new))`
    when parallel errors merge. Checked on four merged edges: the fused formula
    reproduces PyMatching's probabilities, the plain one does not.
  - The merged probabilities feed correlated matching's implied weights and the
    normalising constant, so a solution weight can differ in the last bits.
  - PyMatching's Linux x86-64 wheel does not fuse. On the same case its probabilities
    and both weights equal rust_matching's bit for bit (Docker, linux/amd64).
  - rust_matching is unchanged. Rust never fuses, so it gives the same results on every
    platform, and they are Linux x86-64 PyMatching's.
  - On macOS arm64 the harness counts weights within 8 ulps, with everything else equal,
    as "fma" rather than failures. About 1 in 2000 QEC cases has one.
- **Results:**
  - **Linux x86-64**, exact: 20,000 cases, 659,000 shots, no difference.
  - **macOS arm64:** 12,300 cases. No difference apart from 146 fma-only weights.
  - **Sabotage**, 5 bugs planted in the decoder, 300 cases each; every one caught:

    | planted bug | failing cases |
    |---|---|
    | boundary tie-break | 5 |
    | normalising constant off by one | 277 |
    | implied-weight cap 0.45 | 64 |
    | sign dropped in `merge_weights` | 74 |
    | edge order reversed | 288 |
- **CI:** the rust_matching CI runs 1500 new cases on every push, on Linux x86-64.

## Detailed test plan (before publishing)
Each item names its oracle. A test without an independent oracle only counts as a
property check.

1. **Differential fuzzing against PyMatching, at scale.** A generator script writes
   graphs of kinds the fixtures don't cover yet:
   - negative and zero weights;
   - disconnected components;
   - boundary-heavy graphs and many boundary nodes;
   - high-degree nodes;
   - all 64 observables;
   - weights near the 2^24 discretization limit, and mixed tiny/huge weights;
   - parallel edges under every merge strategy;
   - detectors with no edges.

   Aim for about 10k graphs × many syndromes, all identical to PyMatching. Reproducible
   with a seed, fixtures kept small or generated on demand.

   **Done 2026-12-17** (`fuzz/diff_pymatching.py` in the rust_matching repository; see
   "Differential fuzzing results" below).
2. **Wider brute-force oracle.**
   - Exact minimum weight by dynamic programming over subsets of the detection events,
     with all-pairs shortest paths. This reaches about 16–18 events instead of 8 nodes.
   - Also cover boundary, negative weights and non-planar random graphs.
   - The oracle doesn't depend on PyMatching.

   **Done 2026-12-17** (`tests/oracle.rs`, rust_matching `76a1338`):
   - Floyd–Warshall keeps, for every pair of nodes, the shortest distance and the set of
     observable masks of the shortest paths. A DP over subsets of the events pairs the
     lowest event with another one or with the boundary. Negative edges are taken first,
     as in any minimum T-join.
   - Random non-planar graphs of 10–60 nodes, with boundary edges, boundary nodes (30%
     of graphs) and negative edges (half of the graphs).
   - 9027 shots, of which 1437 have 14–18 events, 1014 have no correction and 1588 have
     several optimal observable masks.
   - Checked: the exact weight, the observables among the optimal ones, and failure
     exactly when no correction exists.
   - The oracle itself agrees with edge-subset enumeration on 300 small graphs.
   - Sabotage: 4 planted bugs (late boundary collision, blossom shattering parity,
     shattering offset, a negative edge flipping one end) were all caught.
     - Rounding collision times up is an equivalent mutant: with a debug assertion, no
       collision time was ever odd in any test.
     - A change to `merge_weights` is outside this test (no parallel edges here); the
       fuzzer covers it.
   - Takes 6 s in release, 160 s in debug; CI runs it in release.
3. **Property tests** on random graphs and syndromes:
   - the solution's edges explain the syndrome;
   - the reported weight is the sum of the edges' weights;
   - relabelling detectors leaves the weight unchanged;
   - decoding is deterministic, and order-independent across batch, parallel and single
     shot;
   - adding a detection event pair that cancels changes nothing.

   **Done 2026-12-17** (`tests/properties.rs`, rust_matching `d2de05d`):
   - 600 graphs of up to 80 nodes, integral and float weights, negative edges, boundary
     nodes; 9328 shots for the solution properties, 8000 for relabelling and scaling,
     6000 for determinism.
   - Checked:
     - the edges flip exactly the events, and their weights add up to the reported
       weight (exactly for integral weights, within the discretization otherwise);
     - no correction (the flipped edges) weighs less;
     - relabelling nodes keeps the weight; scaling weights by c keeps the prediction and
       scales the weight;
     - repeats, clones, threads and event order give the same answer;
     - events on boundary nodes are ignored.
   - "An event pair that cancels" became "events on boundary nodes are ignored". A
     repeated event is an error, as in PyMatching (item 4).
   - **Fix found:** ties were broken by the order the caller listed the events in, so an
     unsorted list could give another optimal answer than PyMatching (whose syndromes
     are dense, so always ascending). Events are now sorted first, with no copy when
     already sorted. Rusq passes sorted events, so its results don't change.
   - **Behaviour found (shared with PyMatching):** with tied shortest paths,
     `decode_to_edges` can return another optimal correction than the one whose
     observables `decode` reports. The prediction comes from the flooder's regions, the
     edges from a separate shortest-path search. Checked on one case against PyMatching:
     same edges, same prediction. Seen in 33 of 9328 shots, all with integral weights.
     The README documents it.
   - Sabotage: 3 of 3 caught (no sorting, a dropped negative edge, a weight off by one
     unit).
   - Rusq now pins rust_matching `d2de05d`: 276 workspace and 41 Python tests pass.
4. **Bad input:**
   - NaN, infinite or negative probabilities;
   - out-of-range detectors, and syndromes with repeated detectors;
   - empty graphs;
   - no perfect matching (an odd component without a boundary);
   - more than 64 observables.

   Each must return an `Err` with a message, never panic or loop.

   **Done 2026-12-17** (`tests/bad_input.rs`, rust_matching `4371b69`):
   - A probe of 40 bad inputs found these accepted silently, or hanging:
     - NaN weights (decoded to weight 0);
     - probabilities outside [0, 1] on edges;
     - `add_edge(0, usize::MAX)` (read as a boundary edge);
     - node indices above `u32` (truncated, or minutes of allocation);
     - an observable index of `usize::MAX` (overflow);
     - DEM probabilities NaN, negative, above 1 or infinite when built in code (an edge
       dropped or a NaN weight);
     - `D18446744073709551615` (it equals the separator) and ids ≥ 2^63 (the observable
       bit);
     - a huge `shift_detectors` (wrapped);
     - `repeat 10^12` (the process ran out of memory and was killed).
   - **Fixed:**
     - node indices are limited to `MAX_NODE_INDEX` (2^32 − 2), since the decoder stores
       them as `u32`;
     - NaN weights and probabilities outside [0, 1] are refused;
     - counts use saturating or checked arithmetic, and the shift is checked;
     - the parser refuses ids ≥ 2^63;
     - `repeat` blocks are walked instead of expanded in memory, and models expanding to
       more than 2^32 − 1 instructions are refused;
     - clearer messages: the probability error says so, and boundary edges print as
       "boundary".
   - Where PyMatching accepts these silently (NaN weights, probability 2 read as
     "unknown"), rust_matching now returns an error.
   - The test: 4 groups, each case on its own thread with a 10 s limit and panics
     caught. Every case must return an error with the expected message, and the decoder
     must stay usable after one. It also passes in debug, with overflow checks on.
   - Sabotage: 5 of 5 caught. Without the expansion limit the case hits the 10 s limit.
   - Fixture tests map PyMatching's −1 ("unknown probability") to `None`.
   - Rusq pins `4371b69`: 276 workspace and 41 Python tests pass, `predict` gives the
     same predictions at the same speed.
5. **Fuzzing for crashes:** `cargo-fuzz` targets for the DEM parser, graph building and
   decoding. Run them for hours before 0.1.0, and keep the corpus.
6. **Regression corpus:** every bug found by 1–5 becomes a fixture.

   **5 and 6 done 2026-12-17** (`fuzz/`, nightly Rust, `cargo fuzz run -O -a`, overflow
   checks on):
   - **Targets:**
     - `dem_text`: arbitrary `.dem` text;
     - `dem_struct`: models built in code (any targets, probabilities, shifts, nested
       `repeat`s);
     - `graph`: graphs edge by edge (any weights, probabilities, observables, merge
       strategies, boundary nodes, huge node ids).
   - Whatever loads is decoded with all four decoding functions. Valid but large models
     (above 500 nodes or 10^6 load steps) are loaded but not decoded: their cost is
     by design.
   - About 2 hours of CPU in five rounds; dem_text ran about 50 million times, graph
     about 8 million.
   - **Found and fixed:**
     - **A hang inherited from PyMatching.** A node's cached radius is an `int32_t` in
       PyMatching, while regions grow in 64-bit time. Weights are scaled so the largest
       is 2^24 − 1, so a region growing past 2^31 (about 64 edges at the largest weight)
       overflows it, and decoding never ends.
       - Found as a 39,640-node model. Shrunk automatically (delta debugging) to a path
         of 66 edges with one event.
       - Realistic case: one event 70 edges from the boundary, uniform non-integer
         weights (a distance-140 repetition code from a DEM). PyMatching 2.4 hangs too;
         integer weights escape, because they are not scaled.
       - Fixed by keeping the value in 64 bits. Below the threshold results are
         unchanged, bit for bit: all fixture tests and 3000 differential cases agree.
       - Worth reporting upstream (needs the user's approval).
     - **Subnormal weights.** When every weight is below about 1e-301, the scaling
       constant is infinite, `inf as i32` saturates and `× 2` overflowed. In release
       builds that would silently give a negative weight. Now refused with a clear error.
     - **`repeat` cost undercounted.** Empty and nested blocks cost their iterations but
       were counted as nothing: `repeat 10^5 { repeat 10^5 { } }` walked 10^10 steps.
       The limit now counts every iteration (`MAX_LOAD_STEPS`). It was lowered from
       2^32 to 2^30, since loading runs at 10^7–10^8 steps a second.
     - **Unused helpers removed.** `Dem::flattened` and `total_detector_shift` had
       unchecked additions and expanded everything in memory. Matching no longer needs
       them.
   - **Found, not a bug:** sparse blossom is slow on adversarial graphs, as in
     PyMatching. Both are models with p > 0.5, so most edges are negative:
     - 50,000 nodes: 3.6 s per decode (PyMatching: 6.6 s), ×4 per doubling;
     - 13,372 nodes: 32 s (PyMatching: 40 s), the same answer.

     The fuzzer decodes models up to 500 nodes, with 30 s per input on CI.
   - **False alarms:** timeouts on tiny inputs while three ASan fuzzers saturated the
     machine. Replayed alone, they run in 1 ms.
   - **Regression corpus:**
     - every input that failed is a case in `tests/bad_input.rs`: path hangs, a line far
       from the boundary, subnormal weights, repeat costs;
     - the minimized fuzz corpus is in `fuzz/corpus` (about 1 MB);
     - CI fuzzes each target for a minute from it on every push.
   - **Sabotage:**
     - with the radius fix reverted, both hang tests hit the 10 s limit;
     - without the per-iteration count, the repeat case hits the limit.
7. **Sabotage round** on the new tests, as for every step; a missed bug means a new test.
8. **Platforms:** tests and benchmarks in CI on Linux x86_64, macOS ARM and Windows. MSRV
   is pinned and tested.
9. **Benchmarks shipped with the crate:**
   - Criterion benchmarks on surface codes, d = 5 to 21;
   - a script that compares with PyMatching on the same machine.

   **Done 2026-12-17** (rust_matching `e5af1b7`):
   - **`benches/decode.rs`:** Criterion benchmarks of plain and correlated decoding,
     d = 5 to 21, and of loading. The models are rotated surface code memory
     experiments made by `benches/data/gen_dems.py` with Stim, stored gzipped (750 KB).
     Shots are sampled in Rust with a fixed seed.
   - **`benches/compare_pymatching.py`:** Stim samples the shots, both decoders decode
     the same shots, and the script checks that predictions are identical and prints
     the time per shot. All 14 rows are identical.
   - **Speed (Apple M3):** rust_matching is 5–26% faster at p = 0.001 (correlated d=21:
     58 vs 79 µs/shot). At high noise it is within 8%: plain d=9 at p=0.01 is 8% slower,
     d=21 at p=0.005 1% slower.

   **Detailed benchmark, 2026-12-17** (rust_matching `6fd2300`, `benches/detailed.py`;
   reports in `benches/results`):
   - **What it covers:** three platforms (Apple M3, Linux x86-64 and Linux ARM64 GitHub
     runners); rotated surface code d 5–25 × p 0.0005–0.01, unrotated surface code, and
     repetition code up to d = 401 (160,800 detectors); plain and correlated decoding.
     That is 84 measurements per platform, each the median of 5 repeats. Predictions
     were identical in all 252.
   - **Speed** (geometric mean of rust_matching / PyMatching time): M3 0.86, x86-64
     0.83, ARM64 0.69. The best rows, on large or correlated models, are 0.37–0.57.
     Plain decoding at p ≥ 0.005 is about even, up to 9% slower in some rows. That is a
     place to look for speed later.
   - **Resources:** load time 0.36–0.46× PyMatching's, peak memory 0.48–0.52× (rotated
     d=25 correlated: 129 MB against 294 MB).
   - **Latency** (rust_matching only): rotated d=25, p=0.001, plain: p50 36.5 µs, p99
     52 µs, max 126 µs.
   - **Threads:** about 1.95× at 2 threads; near-linear up to the physical core count
     (the x86 runner has 2 cores with SMT, the ARM runner 4).
   - **Found while measuring:** on Linux, `ru_maxrss` from `wait4` carries the parent's
     peak over across `exec`, so both decoders first showed the Python parent's memory.
     Each process now reports its own `VmHWM`.

## Crate design
- **Name:** `rust_matching`. Library name `rust_matching`, so code says
  `use rust_matching::Matching`.
- **No dependency on the rest of Rusq.** It carries:
  - a small `.dem` parser, moved from `rusq_stab::Dem::from_dem_str`, which handles only
    what matching needs: `error`, `detector`, `logical_observable`, `shift_detectors`,
    `repeat`, and `^` separators;
  - `Matching::from_dem_str(&str)`.
- **Rusq uses `rust_matching` as a dependency,** so there is one copy of the code.
- **Optional features, all off by default:**
  - `rayon` or std-thread batch helpers (`decode_batch`, from packed bits);
  - `serde`.
- **License:** Apache-2.0 only.
  - The code is derived from PyMatching, which is Apache-2.0. Dual MIT licensing of a
    derived work is not ours to give.
  - Keep a `NOTICE` file crediting PyMatching (Copyright 2022 PyMatching Contributors).
  - List the changes, as the Apache license asks.
  - Keep the attribution header in the source.
  - Cite the sparse blossom paper (Higgott & Gidney, 2023) in the README.
- **Package:**
  - `exclude` the fixtures (23 MB; crates.io's limit is 10 MB);
  - check the size with `cargo package --list`;
  - fixtures stay in the repository, with their generator scripts.
- **Docs:**
  - a README with a quick start, the exactness claim and how it is tested, benchmarks,
    and the relation to PyMatching;
  - rustdoc on every public item;
  - examples: decoding a DEM, and a decoding loop over a b8 file.
- **Versioning:** 0.x until the API settles. Semver from then on, with a CHANGELOG.

## Publication checklist
- [x] Tests 1–9 above done and green; sabotage rounds reported (2026-12-17).
- [x] The crate extracted into its own repository; Rusq switched to it; all Rusq tests
      still green.
- [x] LICENSE, NOTICE, README, CHANGELOG, rustdoc (every public item, `missing_docs`
      enforced, built in CI with `-D warnings`), examples.
- [x] CI green on Linux, macOS and Windows; MSRV 1.88 set and tested. (macOS runners
      sometimes never start, from GitHub capacity limits; a rerun passes.)
- [x] Pushed to the public repository, so the crate's `repository` link shows the code.
- [x] Package check: `cargo package` builds the 54 KB package on its own, and its 26
      tests pass. `cargo publish --dry-run` itself waits for `publish = false` to be
      removed, at release time.
- [ ] The user runs `cargo login` and approves `cargo publish`. Only the user's account
      publishes, and the token never passes through Claude.
- [ ] After release: a docs.rs check and a tagged GitHub release.

## Open questions for the user
- **Where the crate lives:** decided 2026-12-17: its own repository, `rust_matching`.
- **PyPI:** decided 2026-12-17: no separate Python package. Python users have
  PyMatching, and Rusq's Python package already uses rust_matching; the hang fix can
  go upstream instead.

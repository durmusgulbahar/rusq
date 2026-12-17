# Cargo crate and open-source roadmap

Date: 2026-12-17.

## Decisions so far
1. **Publish `rust_matching` first.** It is the sparse blossom decoder as a standalone
   crate (plan in `rust_matching.md`).
2. **The rest of Rusq is not published yet.** The SDK gets a new name before release: the
   crates.io name `rusq` is taken by someone else (version 0.1.1, "Quantum computing
   simulator library in Rust").
3. **The SDK is published only once it is mature,** by the criteria in phase 3.
4. **Nothing goes out without the user's approval.** That covers pushes, crates.io and
   PyPI.
5. **`rust_matching` has its own repository** (2026-12-17), and Rusq depends on it.
   Nothing is published yet: development and tests continue first.

## Phase 0: make the repository publishable
- **Merge the stacked branches into `main`, in order.** The order is: correlated matching,
  leakage, the Relay rerun, SIMD, the CLI, Python, the Z-bias comparison, then this
  roadmap. Then push. This needs the user's approval.
- **CI** (`.github/workflows/ci.yml`):
  - fmt, clippy and tests on Linux x86_64, macOS ARM and Windows;
  - a pinned MSRV;
  - the Python bindings built with maturin and tested with pytest on Linux and macOS.
- **Licensing:**
  - a `NOTICE` at the root listing the ported code and its licenses:
    - PyMatching, Apache-2.0;
    - `ldpc`, MIT;
    - `relay-bp`, Apache-2.0;
    - the parts of Stim's behaviour and formats we follow, Apache-2.0.
  - Crates holding ported Apache code are licensed Apache-2.0 only.
- **Test data stays in the repository but out of the packages** (`exclude`). It is 64 MB
  in total.
- **The user's personal files are untouched:** `mwpm.jsx` and the screenshots.

## Phase 1: `rust_matching` 0.1.0
Follows `rust_matching.md`:
- the detailed tests (differential fuzzing, the wider brute force, properties, bad input,
  cargo-fuzz, sabotage);
- extracting the crate;
- docs, a dry run, then a publish run by the user.

Done when:
- the crate is on crates.io and docs.rs;
- Rusq depends on it;
- the README shows bit-identity with PyMatching and the benchmarks.

## Phase 2: feedback and hardening of `rust_matching`
- **Open the repository for issues.** Write a short announcement, and only with the
  user's approval: QEC community channels, the Rust scientific-computing community.
- **Watch for bug reports on inputs we haven't seen.** Each one becomes a fixture and a
  patch release.
- **Port the missing PyMatching features:**
  - more than 64 observables (PyMatching's search-graph path);
  - decoding to matched pairs.
- **Report upstream the issues we found** in Stim, PyMatching, `ldpc` and Aer's seeding
  behaviour (Aer's is documented behaviour). This needs the user's approval.

## Phase 3: maturity criteria for the SDK
The SDK is published when all of these hold, not before.

1. **Benchmarks (the planned benchmark step):**
   - one reproducible suite measuring time and peak memory;
   - single-thread and multi-thread numbers reported separately;
   - Stim with and without `--fold_loops`;
   - run on Linux x86_64 (AVX2) as well as Apple ARM;
   - results versioned in the repository.
2. **Correctness on every platform:** the full test suite green in CI on all three OSes;
   bit-identical sampling across platforms, as checked so far for macOS ARM and x86
   (under Rosetta).
3. **Breadth needed by users:**
   - analysis tools (shortest graphlike error, search for undetectable logical errors,
     explaining errors);
   - a sinter-like Monte Carlo runner (stopping criteria, results files);
   - circuit diagrams;
   - `PauliString` and `Tableau` in Python.
4. **API stability:**
   - the public API of each crate reviewed;
   - unneeded public items made private;
   - `#[non_exhaustive]` where growth is expected;
   - a deprecation policy.
5. **Docs:** a user guide (QEC workflow from circuit to logical error rate), rustdoc on
   all public items, examples, Python docs.
6. **Agent layer:** decided by the user. It is not a requirement for the first release.

## Phase 4: the new name
- **What it needs:**
  - short and easy to type;
  - not taken on crates.io, PyPI or GitHub;
  - not confusable with Stim, Qiskit, PyMatching or the existing `rusq` crate;
  - no trademark conflicts;
  - works as a crate prefix (`<name>_stab`, `<name>_decode`).
- **How to choose it:**
  - The user picks it.
  - Claude prepares a shortlist with availability checked on crates.io, PyPI and GitHub
    on the same day.
  - The repository, crate names, Python module, CLI binary and docs are renamed in one
    commit.
- **`rust_matching` keeps its name.** It is a standalone crate, so the rename doesn't
  touch it.

## Phase 5: publishing the SDK
Order, because of the dependencies:
1. `<name>_stab`: circuits, simulators, DEMs.
2. `rust_matching` is already out. Then `<name>_decode`: BP+OSD, Relay-BP, the `Decoder`
   trait, batch and streaming helpers.
3. `<name>_cli`: the command-line binary, installable with `cargo install`.
4. The general-purpose crates (`rusq_core`, `rusq_sim`, `rusq_qasm`, `rusq_transpile`,
   `rusq_algorithms`, `rusq_providers`). These only when they meet the same bar; until
   then they stay `publish = false`.
5. Python: wheels for Linux, macOS and Windows built in CI (maturin), published to PyPI
   under the new name.

Each release:
- versions bumped together, with a CHANGELOG entry and a git tag;
- `cargo publish --dry-run` before the real publish, which the user runs;
- docs.rs checked afterwards.

## Phase 6: open-source project hygiene
- CONTRIBUTING (exists), a code of conduct, issue and PR templates, SECURITY.md.
- A ROADMAP.md rewritten to the current steps. This was offered earlier and is still open.
- The dated reports stay as the project's engineering log; the README links the latest
  benchmarks.
- Citation: a `CITATION.cff`, and a short paper or thesis chapter on the design and the
  verification method. Rusq started as a master's thesis.

## Summary

| phase | output | gate |
|---|---|---|
| 0 | merged and pushed repository, CI, NOTICE | user approves the push |
| 1 | `rust_matching` 0.1.0 on crates.io | tests and checklist in `rust_matching.md`; user publishes |
| 2 | patch releases, upstream reports | user approves outreach and reports |
| 3 | benchmark suite, analysis tools, docs, stable API | criteria above |
| 4 | new SDK name | user picks |
| 5 | SDK crates and PyPI wheels | user publishes |
| 6 | community files, ROADMAP, citation | — |

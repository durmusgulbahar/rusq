# Publishing rust_matching on PyPI: status and to-do list

**Status: the code is ready, the packaging is not.** The goal is `pip install rust-matching`
with no Rust needed. Three things block it: the wheel lacks the license files, there is no
project page text, and there is no workflow that builds wheels for each platform. Nothing has
been uploaded. PyPI does not depend on crates.io: either can come first. Commands in full:
[publishing guide](rust_matching-publishing-guide.md), section 4.

## Test results behind this report

rust_matching `5b115c2`, Linux x86-64 (WSL2), Ryzen 5 7500F, 2026-12-22. Full report:
[2026-12-22-linux-x86_64.md](2026-12-22-linux-x86_64.md).

| Check | Result |
|---|---|
| Rust tests | 49 of 49 (one of them normally ignored) |
| Python tests | 23 of 23 |
| Differential test against PyMatching 2.4.0 | 8,000 cases, 256,761 shots: 0 failed, 0 fma weights |
| Crash fuzzing | 3 targets, 5 minutes each: no crash |
| CI on `main` (Linux, macOS, Windows) | passed |
| Time against PyMatching | 0.83 times on average (geometric mean, 84 configurations, 0.40 to 1.16): faster on large codes, 6-16% slower on some d = 5 codes |

## Packaging checks

Run in a scratch copy and clean virtual environments, with Python 3.14.

| Check | Result |
|---|---|
| Source package (`maturin sdist`), installed and tested | 23 of 23 tests pass |
| One wheel for Python 3.9 and later (pyo3's `abi3-py39`) | builds; 23 of 23 tests pass on 3.14. Python 3.9 to 3.13 and its speed not tested |
| `LICENSE` and `NOTICE` in the wheel | **missing** (the source package has them) |
| README, author, links, classifiers in the metadata | **missing**: the PyPI page would be nearly empty |
| Linux compatibility of a wheel built on this machine | **glibc 2.34 or later only** (`manylinux_2_34`) |
| Release workflow | **missing** |
| Name `rust-matching` | not taken on PyPI or TestPyPI on 2026-12-22 |

## To do

### Blocking, in the repository

- [ ] **License files in the wheel.** rust_matching derives from PyMatching (Apache-2.0), so
      `NOTICE` must travel with it. Check the contents of the built wheel afterwards.
- [ ] **`python/pyproject.toml`:** `readme`, `authors`, `[project.urls]`, classifiers.
- [ ] **`python/README.md`:** `pip install rust-matching` in place of "Not on PyPI yet"; full
      URLs instead of `../` links, which do not work on PyPI.
- [ ] **One wheel per platform:** turn on `abi3-py39`; test it on the oldest and newest Python
      and compare its speed with the current build. Otherwise, one wheel per Python version.
- [ ] **`.github/workflows/release.yml`,** started by a version tag:
  - Linux x86-64 and ARM64, built in a manylinux container for older systems;
  - macOS ARM64 and x86-64; Windows x86-64; the source package;
  - `python/tests` run on each wheel before publishing;
  - trusted publishing, so no token is stored.

### By the author

- [x] Name: `rust-matching` on PyPI, `import rust_matching` in Python (decided 2026-12-22; PyPI
      treats `-` and `_` as the same).
- [ ] Accounts on <https://pypi.org> and <https://test.pypi.org>, with two-factor authentication.
- [ ] On both, add a pending publisher: project `rust-matching`, owner `durmusgulbahar`,
      repository `rust_matching`, workflow `release.yml`, environment `pypi` (`testpypi` on TestPyPI).
- [ ] In GitHub, Settings, Environments: create `pypi` and `testpypi`; require your approval for `pypi`.
- [ ] Rehearsal: tag `v0.1.0rc1`, install from TestPyPI on a clean machine, check the page.
- [ ] Release: tag `v0.1.0`, approve the `pypi` job, then try `pip install rust-matching`.

### Afterwards

- [ ] Tell sinter and Stim users, with an example. A fair claim: "the same predictions as
      PyMatching 2.4 (checked on Linux x86-64), up to 2.5 times faster on large codes". Not
      "always faster": some d = 5 codes are slower.
- [ ] Later versions: NetworkX and rustworkx graphs, `draw`, `add_noise`, which PyMatching has
      and this package does not.

## Cannot be undone

- A version number can be uploaded only once, even if the release is deleted.
- A project cannot be renamed.

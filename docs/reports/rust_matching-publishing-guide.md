# Publishing rust_matching to crates.io and PyPI: step-by-step guide

Written 2026-12-19. Nothing here has been run against crates.io or PyPI: every upload is
done by the author. The checks marked "verified" were run locally without uploading.

## 0. State today (verified)

| Item | State |
|---|---|
| Names | `rust_matching` and `rust-matching` free on crates.io; `rust-matching` free on PyPI and TestPyPI (PyPI treats `rust_matching`, `rust-matching` and `rust.matching` as one name) |
| Crate | `cargo package` builds and verifies `rust_matching-0.1.0.crate`, 64 KB (fixtures, benches, fuzz and `python/` are excluded); `publish = false` still set |
| Python | `maturin sdist` builds `rust_matching-0.1.0.tar.gz` (29 files); installed from it in a clean venv, the 14 tests pass against PyMatching 2.4 and sinter 1.16 |
| Repository | public; no tags or releases yet, no description or topics, no `CITATION.cff` |
| CI | Linux, macOS and Windows tests, MSRV 1.88, differential fuzzing, Python job |

## 1. Decide before anything is uploaded

These cannot be undone after the first upload.

1. **The name.** A crates.io or PyPI name is yours for good, and cannot be renamed, only
   abandoned. `rust_matching` says what it is; if a different name is wanted (for the
   paper, or to match the Rusq rename), choose it now.
2. **The version.** Uploaded versions are immutable on both sites: a broken 0.1.0 is
   fixed by 0.1.1, never replaced. Start with `0.1.0`. Before 1.0, a minor bump
   (0.2.0) may break the API.
3. **The license.** Apache-2.0, as PyMatching. Keep `NOTICE` (it credits PyMatching);
   both packages include it (verified).
4. **When.** JOSS reads tagged releases as evidence of development over time, so an
   early 0.1.0 and regular releases afterwards help the paper.

## 2. Preparation in the repository (Claude can do this, on request)

- [ ] GitHub repository description and topics (`quantum-error-correction`, `decoder`,
      `rust`, `python`, `stim`, `sinter`).
- [ ] `CITATION.cff` (GitHub then shows "Cite this repository"), pointing to the Zenodo
      DOI once it exists (step 5).
- [ ] `CHANGELOG.md`: turn "Unreleased" into `## 0.1.0 - <date>`.
- [ ] `Cargo.toml`: remove `publish = false` (in the release commit only).
      `python/Cargo.toml` keeps `publish = false`: the bindings crate is not for
      crates.io.
- [ ] `python/pyproject.toml`: add `authors`, `readme = "README.md"` (the Python one),
      `[project.urls]` (repository, changelog), classifiers (`Programming Language :: Rust`,
      `Topic :: Scientific/Engineering :: Physics`, the Python versions).
- [ ] A release workflow, `.github/workflows/release.yml`, that builds the wheels and the
      sdist on a tag push and publishes them to PyPI with trusted publishing (step 4).
      `maturin generate-ci github` writes a starting point.
- [ ] Test the wheels: install each built wheel on its platform in CI and run
      `python/tests`, before the publish job.

## 3. crates.io (the author runs these)

1. **Account.** Log in at <https://crates.io> with GitHub; verify the e-mail address in
   Account Settings (required to publish).
2. **Token.** Account Settings, API Tokens, New Token:
   - scopes: `publish-new` and `publish-update`;
   - crate name pattern: `rust_matching`;
   - an expiry date (for example 30 days).
3. **Log in on your machine, in your own terminal** (the token must not be pasted to
   Claude or into any file in a repository):
   ```sh
   cargo login
   # paste the token when asked; it is stored in ~/.cargo/credentials.toml
   ```
4. **Release commit.** On a branch: the preparation of step 2, `publish = false`
   removed. CI green. Merge to `main`.
5. **Dry run** (uploads nothing):
   ```sh
   cd rust_matching
   git status            # must be clean
   cargo publish --dry-run
   cargo package --list  # check the file list once more
   ```
6. **Publish:**
   ```sh
   cargo publish
   ```
7. **Tag and release.** Pushing `v0.1.0` also starts the PyPI release workflow (section
   4), which then waits for your approval: do the TestPyPI rehearsal (4.3) first.
   ```sh
   git tag -a v0.1.0 -m "rust_matching 0.1.0"
   git push origin v0.1.0
   gh release create v0.1.0 --title "rust_matching 0.1.0" --notes-file <(sed -n '/## 0.1.0/,/## /p' CHANGELOG.md)
   ```
8. **Check:** <https://crates.io/crates/rust_matching> shows the README;
   <https://docs.rs/rust_matching> builds the documentation within minutes (`cargo doc`
   with `-D warnings` already passes in CI). In a scratch project, `cargo add
   rust_matching` and run the README example.
9. **Afterwards:** delete or let the token expire. Later releases can use crates.io's
   trusted publishing from GitHub Actions instead of a token (optional).

**If something is wrong:** `cargo yank --version 0.1.0` stops new projects from picking
the version; it does not delete it. Publish 0.1.1 with the fix.

## 4. PyPI

### 4.1 Wheels to build

Users get a prebuilt wheel or, failing that, build from the sdist, which needs Rust.
Build:

| Platform | Targets |
|---|---|
| Linux | manylinux x86_64 and aarch64 |
| macOS | arm64 and x86_64 (or one universal2 wheel) |
| Windows | x86_64 |
| any | the sdist |

Python versions: without the stable ABI each wheel is built per Python version (3.9 to
3.14). With pyo3's `abi3-py39` feature one wheel per platform covers them all; check that
the `numpy` crate builds with `abi3` first, and keep per-version wheels if it does not.

### 4.2 Trusted publishing (no token)

1. Create accounts on <https://test.pypi.org> and <https://pypi.org>; enable two-factor
   authentication (required).
2. On each, Account, Publishing, **Add a pending publisher**:
   - project name `rust-matching`;
   - owner `durmusgulbahar`, repository `rust_matching`;
   - workflow `release.yml`, environment `pypi` (TestPyPI: `testpypi`).
3. In the GitHub repository, Settings, Environments: create `pypi` and `testpypi`;
   protect `pypi` with a required reviewer (you), so nothing reaches PyPI without your
   click.

### 4.3 Rehearse on TestPyPI

1. Push a pre-release tag, for example `v0.1.0rc1`; the workflow publishes to TestPyPI.
2. In a clean environment on each platform you have:
   ```sh
   python -m venv /tmp/rm && . /tmp/rm/bin/activate
   pip install -i https://test.pypi.org/simple/ --extra-index-url https://pypi.org/simple/ rust-matching
   pip install pytest stim sinter==1.16.0 pymatching==2.4.0
   pytest rust_matching/python/tests
   ```
3. Check the project page: description, links, license, classifiers.

### 4.4 Publish

Push `v0.1.0` (the same tag as the crate). The workflow builds, tests, and waits for your
approval of the `pypi` environment; approve it. Check
<https://pypi.org/project/rust-matching/> and `pip install rust-matching` on a clean
machine.

**If something is wrong:** PyPI can "yank" a release (pip then skips it unless pinned) or
delete it, but the version number can never be uploaded again. Release 0.1.1.

## 5. After the release

1. **Zenodo DOI:** log in to <https://zenodo.org> with GitHub, enable the
   `rust_matching` repository; every GitHub release then gets a DOI. Put it in
   `CITATION.cff` and the README.
2. **Rusq:** switch the dependency from the git revision to `rust_matching = "0.1"`.
   Rusq cannot be published to crates.io with a git dependency.
3. **Tell users:** a short note in the README of how to use it with sinter
   (`sinter collect --custom_decoders_module_function rust_matching:sinter_decoders --decoders rust_matching ...`), and, with your
   approval, to the communities that would use it (Stim/sinter users, QEC groups).
4. **Keep releasing:** regular, small, tagged releases with a changelog; they are the
   development history JOSS reviews.

## 6. Order of work, in short

1. Decide the name and the timing (section 1).
2. Claude prepares the release branch (section 2), CI green, merge.
3. You: TestPyPI rehearsal with tag `v0.1.0rc1` (section 4.3).
4. You: `cargo publish --dry-run`, `cargo publish`, push tag `v0.1.0`, approve the PyPI
   publish the tag starts.
5. Zenodo DOI, `CITATION.cff`, Rusq dependency switch.

# Publishing rust_matching on crates.io: status and to-do list

**Status: technically ready.** The package builds, and its tests pass from the packaged
files. What is left is release metadata, an account and the upload itself. Nothing has been
uploaded. Commands in full: [publishing guide](rust_matching-publishing-guide.md), section 3.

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

Run in a scratch copy with `publish = false` removed; the repository was not changed.

| Check | Result |
|---|---|
| `cargo publish --dry-run` | passes: 24 files, 256 KiB (68 KiB compressed) |
| `cargo publish --dry-run`, repository as it is | refused, because of `publish = false` (intended until the release) |
| Tests run from the packaged files | 41 passed, 0 failed, 1 ignored |
| Tests with Rust 1.88, the oldest supported | 48 passed, 0 failed, 1 ignored |
| `cargo doc` with warnings as errors | passes |
| `LICENSE` and `NOTICE` in the package | yes |
| Name `rust_matching` | not taken on 2026-12-22 |

## To do

### In the repository

- [ ] `Cargo.toml`: remove `publish = false` and the comment above it (release commit only).
- [ ] `CHANGELOG.md`: "Unreleased" becomes `0.1.0 - <date>`.
- [ ] `README.md`: replace "not published on crates.io yet"; add `cargo add rust_matching`.
- [ ] Merge with CI green, then repeat `cargo publish --dry-run` on the clean `main`.

### By the author

- [x] Name: `rust_matching` (decided 2026-12-22).
- [ ] Confirm the version, `0.1.0`.
- [ ] Log in to <https://crates.io> with GitHub and verify the e-mail address.
- [ ] Create a token limited to `publish-new`, `publish-update` and this crate, with an
      expiry date. Enter it with `cargo login` in your own terminal, never in a chat or file.
- [ ] `cargo publish`
- [ ] Tag `v0.1.0` and create the GitHub release. If the PyPI workflow exists by then, the
      tag starts it: finish the TestPyPI rehearsal first.

### Afterwards

- [ ] Check the crates.io page and <https://docs.rs/rust_matching>; try `cargo add` in a new project.
- [ ] Rusq: depend on `rust_matching = "0.1"` instead of a git commit. The name `rusq` is
      already taken on crates.io, so publishing Rusq there needs another name.

### Optional

- [ ] GitHub description and topics (both empty today), `CITATION.cff`, Zenodo DOI.

## Cannot be undone

- A published version cannot be replaced: a mistake in 0.1.0 is fixed by 0.1.1.
  `cargo yank` keeps new projects from choosing a version, but does not delete it.
- A crate cannot be renamed.

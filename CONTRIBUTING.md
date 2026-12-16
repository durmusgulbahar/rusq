# Contributing to Rusq

Thanks for your interest in Rusq! Bug reports, feature ideas, docs fixes and
code are all welcome.

## Getting started

1. Install Rust (stable) via [rustup](https://rustup.rs).
2. Fork and clone the repository.
3. Make sure everything passes before you start:

   ```sh
   cargo test --workspace
   cargo clippy --workspace --all-targets -- -D warnings
   cargo fmt --all -- --check
   ```

## Finding something to work on

- Look at [ROADMAP.md](ROADMAP.md) for planned work.
- Issues labelled `good first issue` are a good entry point.
- For larger changes, please open an issue first so we can agree on the design.

## Pull request checklist

- [ ] New behaviour is covered by tests (write the failing test first when fixing a bug).
- [ ] Physics changes are checked against a known result (textbook value,
      another simulator, or an analytic formula) and the reference is cited in a comment or test.
- [ ] `cargo fmt`, `cargo clippy -D warnings` and `cargo test` pass.
- [ ] Public items have doc comments.
- [ ] `CHANGELOG.md` has an entry under **Unreleased** for user-visible changes.

## Conventions

- **Qubit ordering:** qubit 0 is the least-significant bit of a statevector index.
- **Bit strings:** in `SimulationResult::counts`, `bit[0]` is the leftmost character.
- **Code and docs are written in English.**
- Keep crates layered: `rusq_core` must not depend on any other Rusq crate.

## License

By contributing, you agree that your contributions will be dual licensed under
MIT OR Apache-2.0, as described in the [README](README.md#license).

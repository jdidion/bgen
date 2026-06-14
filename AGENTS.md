# AGENTS.md: bgen

Rust workspace: a BGEN-format genotype reader. Two crates: `bgen-lib` (the
`bgen` library) and `bgen-cli` (a CLI binary).

## Trunk and branches
- Trunk is `main`. Branch off it; do not commit directly to `main`.
- Branch naming convention (see `docs/DEVELOPING.md`):
  `<issue>/<user>/<type>-<description>`.
- Never push, open/merge PRs, force-push, or publish without explicit human
  approval. Local commits only.

## Build
- Whole workspace: `cargo build --workspace`.
- Library only: `cargo build -p bgen`.
- Note: `bgen-cli` is currently non-compiling scaffolding (missing `once_cell`
  dependency, `DELETEME` boilerplate). Prefer `-p bgen` until the CLI is wired
  up. See `ARCHITECTURE-NOTES.md`, Finding 9.

## Test
- `cargo test -p bgen` runs the full suite (141 tests, real fixtures under
  `bgen-lib/tests/data/`).
- CI uses `cargo nextest` via the `ci-test` alias (`cargo ci-test`); `ci-fmt`
  and `ci-lint` mirror the formatting and clippy checks.
- Coverage: `cargo llvm-cov -p bgen --summary-only`. The Homebrew Rust toolchain
  lacks `llvm-profdata`; run through the rustup toolchain if the merge step
  fails (`rustup run stable cargo llvm-cov ...`).

## Conventions
- Conventional Commits (`fix`, `feat`, `docs`, `refactor`, ...); these drive
  release-plz versioning. See `docs/DEVELOPING.md`.
- `#![deny(unsafe_code)]` is in force in both crates; keep it.
- Format with `rustfmt` (`rustfmt.toml`), lint with `clippy` (`clippy.toml`).

## Release
- Automated via `release-plz` on merge to `main` (publishes to crates.io and
  cuts a GitHub release). Do not publish manually.

## Architecture
- `ARCHITECTURE-NOTES.md` at the repo root holds the current design assessment
  and the open structural issues (parse-path duplication, header free-data
  arithmetic, bio coordinate/identifier contracts). Read it before non-trivial
  changes to `parser.rs` or `reader.rs`.

#!/usr/bin/env bash
# Everything a change of the front end must pass. The parts that need more are skipped without it:
#   MOOSE_RS_SOLVER   the solver, for the tests that run it
#   MOOSE_DIR         a checkout of MOOSE, for the tests on its inputs
set -euo pipefail
cd "$(dirname "$0")/.."
cargo fmt --all --check
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace
cargo check -p mrs-gui --lib --target wasm32-unknown-unknown
if command -v cargo-deny >/dev/null; then cargo deny check; fi

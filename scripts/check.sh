#!/usr/bin/env bash
# Everything a change must pass before it is merged. Needs no upstream sources.
set -euo pipefail
cd "$(dirname "$0")/.."
cargo fmt --all --check
cargo clippy --workspace --all-targets --release -- -D warnings
cargo test --workspace --release
if command -v cargo-deny >/dev/null; then cargo deny check; fi

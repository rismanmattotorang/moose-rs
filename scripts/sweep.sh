#!/usr/bin/env bash
# Runs the upstream specs of the current phase unchanged and checks them against the exceptions.
# usage: scripts/sweep.sh [spec directory...]     env: JOBS (default 2), MOOSE_DIR
set -euo pipefail
cd "$(dirname "$0")/.."
ROOT="${MOOSE_DIR:-vendors/moose}"
[ $# -gt 0 ] || set -- kernels bcs ics functions postprocessors materials mesh misc \
  userobjects vectorpostprocessors auxkernels outputs time_integrators time_steppers
cargo build --release -p mrs-cli
WORK="$(mktemp -d "${TMPDIR:-/tmp}/moose-rs-specs.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
mkdir -p target/reports
reports=()
for d in "$@"; do
  # failures are judged by `xtask parity`, which knows the listed exceptions
  "${CARGO_TARGET_DIR:-target}/release/moose-rs" test --root "$ROOT" --spec "test/tests/$d" --work "$WORK/$d" \
    -j "${JOBS:-2}" --report "target/reports/$d.json" | tail -1 | sed "s|^|$d: |" || true
  reports+=("target/reports/$d.json")
done
cargo xtask parity "${reports[@]}"

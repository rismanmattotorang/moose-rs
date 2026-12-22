#!/usr/bin/env bash
# Runs the upstream specs of the current phase unchanged and checks them against the exceptions.
# usage: scripts/sweep.sh [spec directory...]     env: JOBS (default 2), MOOSE_DIR
set -euo pipefail
cd "$(dirname "$0")/.."
ROOT="${MOOSE_DIR:-vendors/moose}"
[ $# -gt 0 ] || set -- kernels bcs ics functions postprocessors materials mesh misc \
  userobjects vectorpostprocessors auxkernels outputs time_integrators time_steppers \
  dgkernels interfacekernels dirackernels controls reporters restart meshgenerators modules/heat_transfer
cargo build --release -p mrs-cli
WORK="$(mktemp -d "${TMPDIR:-/tmp}/moose-rs-specs.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
mkdir -p target/reports
reports=()
for d in "$@"; do
  # failures are judged by `xtask parity`, which knows the listed exceptions
  case "$d" in modules/*) spec="$d/test/tests" ;; *) spec="test/tests/$d" ;; esac
  report="target/reports/${d#modules/}.json"
  "${CARGO_TARGET_DIR:-target}/release/moose-rs" test --root "$ROOT" --spec "$spec" --work "$WORK/$d" \
    -j "${JOBS:-2}" --report "$report" | tail -1 | sed "s|^|$d: |" || true
  reports+=("$report")
done
cargo xtask parity "${reports[@]}"

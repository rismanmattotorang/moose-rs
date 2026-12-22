#!/usr/bin/env bash
# Runs the upstream specs of the current phase unchanged and checks them against the exceptions.
# usage: scripts/sweep.sh [spec directory...]     env: JOBS (default 2), MOOSE_DIR,
#        PETSC=1 to solve with PETSc (docs/PETSC.md)
set -euo pipefail
cd "$(dirname "$0")/.."
ROOT="${MOOSE_DIR:-vendors/moose}"
[ $# -gt 0 ] || set -- kernels bcs ics functions postprocessors materials mesh misc \
  userobjects vectorpostprocessors auxkernels outputs time_integrators time_steppers \
  dgkernels interfacekernels dirackernels dampers controls nodalkernels reporters restart meshgenerators \
  chaincontrols constraints geomsearch scaling quadrature problems executioners preconditioners convergence \
  variables scalar_kernels auxscalarkernels coord_type parser actions globalparams usability utils tag \
  restrictable interfaces fixedbugs modules/heat_transfer
solver=()
if [ -n "${PETSC:-}" ]; then
  solver=(--petsc)
  cargo build --release -p mrs-cli --features petsc
else
  cargo build --release -p mrs-cli
fi
WORK="$(mktemp -d "${TMPDIR:-/tmp}/moose-rs-specs.XXXXXX")"
trap 'rm -rf "$WORK"' EXIT
OUT="target/reports${PETSC:+-petsc}"
mkdir -p "$OUT"
reports=()
for d in "$@"; do
  # failures are judged by `xtask parity`, which knows the listed exceptions
  case "$d" in modules/*) spec="$d/test/tests" ;; *) spec="test/tests/$d" ;; esac
  report="$OUT/${d#modules/}.json"
  "${CARGO_TARGET_DIR:-target}/release/moose-rs" test ${solver[@]+"${solver[@]}"} --root "$ROOT" --spec "$spec" --work "$WORK/$d" \
    -j "${JOBS:-2}" --report "$report" | tail -1 | sed "s|^|$d: |" || true
  reports+=("$report")
done
cargo xtask parity ${solver[@]+"${solver[@]}"} "${reports[@]}"

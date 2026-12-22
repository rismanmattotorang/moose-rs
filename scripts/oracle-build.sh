#!/usr/bin/env bash
# Builds the pinned upstream MOOSE test application ("the oracle") into ./oracle.
#
# vendors/ is read-only, so the sources are cloned locally from vendors/moose and the
# libMesh, PETSc and WASP submodules are fetched at the commits *MOOSE itself pins*
# (these differ from the reading copies in vendors/libmesh and vendors/petsc).
#
# usage: scripts/oracle-build.sh [stage...]     stages: sources petsc solvers libmesh wasp moose heat
# env:   ORACLE_JOBS (default 2), ORACLE_NICE (default 10)
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
ORACLE="$ROOT/oracle"; SRC="$ORACLE/moose"; LOGS="$ORACLE/logs"
JOBS="${ORACLE_JOBS:-2}"; NICE="${ORACLE_NICE:-10}"
PIN=84fc6272
export METHODS=opt METHOD=opt MOOSE_JOBS="$JOBS" LIBMESH_JOBS="$JOBS"
export PETSC_DIR="$SRC/petsc" PETSC_ARCH=arch-moose
export CC=mpicc CXX=mpicxx FC=mpif90
mkdir -p "$LOGS"
renice -n "$NICE" $$ >/dev/null 2>&1 || true

stage_sources() {
  [ -d "$SRC/.git" ] || git clone --quiet "file://$ROOT/vendors/moose" "$SRC"
  test "$(git -C "$SRC" rev-parse --short=8 HEAD)" = "$PIN"
  # relative submodule URLs must resolve against GitHub, not the local clone
  git -C "$SRC" remote set-url origin https://github.com/idaholab/moose.git
  git -C "$SRC" submodule sync --quiet
  git -C "$SRC" submodule update --init --depth 1 petsc libmesh framework/contrib/wasp
  git -C "$SRC/libmesh" submodule update --init --recursive --depth 1
  git -C "$SRC/framework/contrib/wasp" submodule update --init --recursive --depth 1
}
stage_petsc() {   # reduced package set: hypre only, no Fortran packages
  cd "$PETSC_DIR"
  ./configure --with-debugging=0 --with-shared-libraries=1 --with-cxx-dialect=C++17 \
    --with-fc=0 --with-mpi=1 --with-openmp=0 --with-x=0 --with-ssl=0 --download-hypre=1
  make MAKE_NP="$JOBS" all
}
# The same PETSc with the direct solvers and partitioners that some specs ask for, in an arch of
# its own. The binaries built against arch-moose use it with
#   DYLD_LIBRARY_PATH (Linux: LD_LIBRARY_PATH) = oracle/moose/petsc/arch-full/lib
stage_solvers() {
  cd "$PETSC_DIR"; export PETSC_ARCH=arch-full
  ./configure --with-debugging=0 --with-shared-libraries=1 --with-cxx-dialect=C++17 \
    --with-cc=mpicc --with-cxx=mpicxx --with-fc=mpif90 --with-clean=1 --with-openmp=0 --with-x=0 --with-ssl=0 --download-hypre=1 \
    --download-metis=1 --download-parmetis=1 --download-scalapack=1 --download-mumps=1 \
    --download-superlu_dist=1
  make MAKE_NP="$JOBS" all
}
stage_libmesh() { # Apple's clang has no OpenMP; the last option given to configure wins
  cd "$SRC" && ./scripts/update_and_rebuild_libmesh.sh --skip-submodule-update --with-thread-model=pthread
}
stage_wasp()    { cd "$SRC" && ./scripts/update_and_rebuild_wasp.sh --skip-submodule-update; }
stage_moose()   {
  # Apple clang 17 insists on the keyword `template` in four generic loops; the meaning is the same.
  # Only the build copy in ./oracle is changed.
  sed -i.orig 's/_all_kernels_query\.clone()\.condition</_all_kernels_query.clone().template condition</' \
    "$SRC"/framework/src/loops/Compute{Nodal,Elem}Aux{Bcs,Vars}Thread.C
  cd "$SRC/test" && make -k -j "$JOBS"
}
stage_heat()    { cd "$SRC/modules/heat_transfer" && make -k -j "$JOBS"; } # and the modules it needs

[ $# -gt 0 ] || set -- sources petsc libmesh wasp moose
for s in "$@"; do
  echo "== $s $(date '+%H:%M:%S')"
  ( "stage_$s" ) > "$LOGS/$s.log" 2>&1 || { echo "stage $s failed; see $LOGS/$s.log"; tail -20 "$LOGS/$s.log"; exit 1; }
done
echo "== done $(date '+%H:%M:%S')"

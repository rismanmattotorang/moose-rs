# Solving with PETSc

moose-rs has its own solvers and needs no other library. It can also be built against an installed
[PETSc](https://petsc.org), and then solves the way MOOSE does: the same nonlinear and linear
solvers, options, preconditioners, tolerances and numbering of the unknowns.

```bash
export PETSC_DIR=/path/to/petsc PETSC_ARCH=arch-name   # or a PETSc that pkg-config finds
cargo build --release -p mrs-cli --features petsc
target/release/moose-rs --petsc -i examples/heat_block.i
```

PETSc 3.24 or later is needed, with real numbers in double precision. `scripts/oracle-build.sh`
builds one with hypre, MUMPS and SuperLU_DIST.

## What `--petsc` changes

| | Built-in solver | `--petsc` |
|---|---|---|
| Nonlinear solver | Newton with the exact Jacobian and backtracking | SNES; `solve_type`, `line_search` and `mffd_type` as in MOOSE |
| Linear solver | Factorisation, or GMRES with ILU(0), to 1e-12 | KSP and PC from `petsc_options*` and the command line, to `l_tol` |
| `[Preconditioning]` | The complete Jacobian is always used | `full`, `off_diag_row`, `off_diag_column`, `coupled_groups`, `ksp_norm`, `pc_side` |
| Options such as `-snes_view`, `-ksp_view_pmat`, `-pc_svd_monitor` | No effect, or refused | Printed by PETSc |

## Evidence

The upstream tests run with both solvers. `PETSC=1 scripts/sweep.sh` writes
[PARITY-PETSC.md](PARITY-PETSC.md) and fails on a failure that `tests/exceptions-petsc.txt` does not
explain. All 16 upstream tests that compare the iteration counts of time integrators pass with
PETSc. With the change that completes Phase 3 (2026-12-24, iMac, Core i3-8100, macOS 15.8) 2,711
tests passed and 9 failed with PETSc; with the built-in solver 2,728 passed and 37 failed. Mesh
adaptivity together with `--petsc` stops as *not ported*: 20 upstream tests differed from their
references with that combination, and the built-in solver passes them.

## Limits

* No mesh adaptivity with `--petsc` yet.
* One process. Distributed vectors and matrices are open ([PARALLEL.md](PARALLEL.md)).
* The line searches `contact` and `project` are refused as not ported.
* Results depend on the build of PETSc. The statement that they do not depend on the number of
  threads holds for the assembly, and for the whole program only with the built-in solver.

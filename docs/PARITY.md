# Parity with the MOOSE test corpus

Written by `cargo xtask parity`; do not edit. The specs, inputs, gold files and tolerances are
those of the pinned MOOSE tree and are used unchanged. *Not ported* means that moose-rs
stopped with a `NOT PORTED` error that names the missing feature. *Skipped* tests need
MPI, optional libraries, or a test that did not pass.

| Directory of `test/tests` | Passed | Failed | Not ported | Skipped | Total |
|---|---:|---:|---:|---:|---:|
| bcs | 29 | 0 | 75 | 14 | 118 |
| functions | 20 | 0 | 60 | 26 | 106 |
| ics | 11 | 0 | 41 | 9 | 61 |
| kernels | 73 | 3 | 158 | 28 | 262 |
| postprocessors | 33 | 3 | 193 | 12 | 241 |
| **Total** | **166** | **6** | **527** | **89** | **788** |

## Known failures

* `kernels/ad_coupled_value.trust_user_and_then_error`: expects PETSc to stop on a missing matrix entry; the pattern here is always complete
* `kernels/simple_transient_diffusion.cant-solve-large-transient-changes`: expects the solver to fail on a badly scaled system; the direct solver used here solves it
* `kernels/simple_transient_diffusion.cant-solve-poorly-scaled`: expects the solver to fail on a badly scaled system; the direct solver used here solves it
* `postprocessors/num_iterations.time_integrators/bdf2`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one
* `postprocessors/num_iterations.time_integrators/crank_nicolson`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one
* `postprocessors/num_iterations.time_integrators/implicit_euler`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one

# Parity with the MOOSE test corpus

Written by `cargo xtask parity`; do not edit. The specs, inputs, gold files and tolerances are
those of the pinned MOOSE tree and are used unchanged. *Not ported* means that moose-rs
stopped with a `NOT PORTED` error that names the missing feature. *Skipped* tests need
MPI, optional libraries, or a test that did not pass.

| Directory of `test/tests` | Passed | Failed | Not ported | Skipped | Total |
|---|---:|---:|---:|---:|---:|
| auxkernels | 27 | 0 | 126 | 16 | 169 |
| bcs | 74 | 0 | 34 | 10 | 118 |
| functions | 37 | 0 | 43 | 26 | 106 |
| ics | 28 | 0 | 25 | 8 | 61 |
| kernels | 152 | 1 | 91 | 18 | 262 |
| materials | 103 | 0 | 143 | 20 | 266 |
| mesh | 17 | 1 | 91 | 33 | 142 |
| misc | 92 | 3 | 160 | 75 | 330 |
| outputs | 42 | 1 | 182 | 69 | 294 |
| postprocessors | 91 | 3 | 137 | 10 | 241 |
| userobjects | 62 | 0 | 138 | 21 | 221 |
| vectorpostprocessors | 62 | 0 | 39 | 13 | 114 |
| **Total** | **787** | **9** | **1209** | **319** | **2324** |

## Known failures

* `kernels/ad_coupled_value.trust_user_and_then_error`: expects PETSc to stop on a missing matrix entry; the pattern here is always complete
* `mesh/node_list_from_side_list.test`: the unknown name is reported without the number of the set
* `misc/check_error.checked_pointer_param_test`: the error gives a position here, not a range of columns
* `misc/check_error.missing_req_par_action_obj_test`: the input has several errors; the expected one belongs to the ConvectionDiffusion action, which is not ported
* `misc/check_error.steady_no_converge`: expects the solver to fail on a badly scaled system; the direct solver used here solves it
* `outputs/residuals_output.no_nonlinear_residuals`: expects the history of the linear solver; the direct solver used here has none
* `postprocessors/num_iterations.time_integrators/bdf2`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one
* `postprocessors/num_iterations.time_integrators/crank_nicolson`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one
* `postprocessors/num_iterations.time_integrators/implicit_euler`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one

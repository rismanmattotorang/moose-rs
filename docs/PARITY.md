# Parity with the MOOSE test corpus

Written by `cargo xtask parity`; do not edit. The specs, inputs, gold files and tolerances are
those of the pinned MOOSE tree and are used unchanged. *Not ported* means that moose-rs
stopped with a `NOT PORTED` error that names the missing feature. *Skipped* tests need
MPI, optional libraries, or a test that did not pass.

| Directory of `test/tests` | Passed | Failed | Not ported | Skipped | Total |
|---|---:|---:|---:|---:|---:|
| bcs | 72 | 0 | 36 | 10 | 118 |
| functions | 34 | 0 | 46 | 26 | 106 |
| ics | 28 | 0 | 25 | 8 | 61 |
| kernels | 146 | 1 | 97 | 18 | 262 |
| materials | 4 | 0 | 233 | 29 | 266 |
| mesh | 14 | 1 | 94 | 33 | 142 |
| misc | 86 | 4 | 165 | 75 | 330 |
| postprocessors | 78 | 3 | 149 | 11 | 241 |
| **Total** | **462** | **9** | **845** | **210** | **1526** |

## Known failures

* `kernels/ad_coupled_value.trust_user_and_then_error`: expects PETSc to stop on a missing matrix entry; the pattern here is always complete
* `mesh/node_list_from_side_list.test`: the unknown name is reported without the number of the set
* `misc/check_error.checked_pointer_param_test`: the error gives a position here, not a range of columns
* `misc/check_error.double_restrict_uo_test`: the input has two errors, and the other one is reported first
* `misc/check_error.missing_req_par_action_obj_test`: the input has several errors; the expected one belongs to the ConvectionDiffusion action, which is not ported
* `misc/check_error.steady_no_converge`: expects the solver to fail on a badly scaled system; the direct solver used here solves it
* `postprocessors/num_iterations.time_integrators/bdf2`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one
* `postprocessors/num_iterations.time_integrators/crank_nicolson`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one
* `postprocessors/num_iterations.time_integrators/implicit_euler`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one

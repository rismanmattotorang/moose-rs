# Parity with the MOOSE test corpus

Written by `cargo xtask parity`; do not edit. The specs, inputs, gold files and tolerances are
those of the pinned MOOSE tree and are used unchanged. *Not ported* means that moose-rs
stopped with a `NOT PORTED` error that names the missing feature. *Skipped* tests need
MPI, optional libraries, or a test that did not pass.

| Directory of `test/tests`, or module | Passed | Failed | Not ported | Skipped | Total |
|---|---:|---:|---:|---:|---:|
| auxkernels | 30 | 0 | 123 | 16 | 169 |
| bcs | 75 | 0 | 33 | 10 | 118 |
| dgkernels | 9 | 0 | 15 | 5 | 29 |
| functions | 37 | 0 | 43 | 26 | 106 |
| ics | 29 | 0 | 25 | 7 | 61 |
| interfacekernels | 31 | 0 | 17 | 6 | 54 |
| kernels | 152 | 1 | 91 | 18 | 262 |
| materials | 111 | 0 | 136 | 19 | 266 |
| mesh | 23 | 1 | 85 | 33 | 142 |
| meshgenerators | 171 | 0 | 608 | 102 | 881 |
| misc | 113 | 3 | 139 | 75 | 330 |
| modules/heat_transfer | 55 | 1 | 203 | 52 | 311 |
| outputs | 44 | 1 | 180 | 69 | 294 |
| postprocessors | 97 | 14 | 120 | 10 | 241 |
| time_integrators | 71 | 1 | 23 | 5 | 100 |
| time_steppers | 34 | 1 | 26 | 11 | 72 |
| userobjects | 64 | 0 | 136 | 21 | 221 |
| vectorpostprocessors | 65 | 0 | 36 | 13 | 114 |
| **Total** | **1211** | **23** | **2039** | **498** | **3771** |

## Known failures

* `kernels/ad_coupled_value.trust_user_and_then_error`: expects PETSc to stop on a missing matrix entry; the pattern here is always complete
* `mesh/node_list_from_side_list.test`: the unknown name is reported without the number of the set
* `misc/check_error.checked_pointer_param_test`: the error gives a position here, not a range of columns
* `misc/check_error.missing_req_par_action_obj_test`: the input has several errors; the expected one belongs to the ConvectionDiffusion action, which is not ported
* `misc/check_error.steady_no_converge`: expects the solver to fail on a badly scaled system; the direct solver used here solves it
* `modules/heat_transfer/joule_heating.ad_joule_heating_jacobian`: the absolute tolerance is for a matrix that MOOSE scales first; the relative difference here is 2.1e-11 against a limit of 3.2e-6
* `outputs/residuals_output.no_nonlinear_residuals`: expects the history of the linear solver; the direct solver used here has none
* `postprocessors/num_iterations.time_integrators/a_stable_dirk4`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one
* `postprocessors/num_iterations.time_integrators/actually_explicit_euler_lump_preconditioned`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one
* `postprocessors/num_iterations.time_integrators/bdf2`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one
* `postprocessors/num_iterations.time_integrators/crank_nicolson`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one
* `postprocessors/num_iterations.time_integrators/explicit_euler`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one
* `postprocessors/num_iterations.time_integrators/explicit_midpoint`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one
* `postprocessors/num_iterations.time_integrators/explicit_tvd_rk2`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one
* `postprocessors/num_iterations.time_integrators/heun`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one
* `postprocessors/num_iterations.time_integrators/implicit_euler`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one
* `postprocessors/num_iterations.time_integrators/implicit_midpoint`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one
* `postprocessors/num_iterations.time_integrators/l_stable_dirk2`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one
* `postprocessors/num_iterations.time_integrators/l_stable_dirk3`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one
* `postprocessors/num_iterations.time_integrators/l_stable_dirk4`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one
* `postprocessors/num_iterations.time_integrators/ralston`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one
* `time_integrators/scalar.group/scalar`: the reference stops its iteration earlier; the error of Crank-Nicolson after the second step is 1.6700e-10 as computed here
* `time_steppers/postprocessor_dt.test`: the specification gives '1-e8' as a tolerance, which is not a number

# Parity with the MOOSE test corpus

Written by `cargo xtask parity`; do not edit. The specs, inputs, gold files and tolerances are
those of the pinned MOOSE tree and are used unchanged. *Not ported* means that moose-rs
stopped with a `NOT PORTED` error that names the missing feature. *Skipped* tests need
MPI, optional libraries, or a test that did not pass.

| Directory of `test/tests`, or module | Passed | Failed | Not ported | Skipped | Total |
|---|---:|---:|---:|---:|---:|
| auxkernels | 55 | 0 | 100 | 14 | 169 |
| bcs | 75 | 0 | 33 | 10 | 118 |
| controls | 52 | 1 | 17 | 36 | 106 |
| dampers | 13 | 0 | 0 | 2 | 15 |
| dgkernels | 9 | 0 | 15 | 5 | 29 |
| dirackernels | 24 | 0 | 9 | 2 | 35 |
| functions | 59 | 0 | 21 | 26 | 106 |
| ics | 38 | 0 | 18 | 5 | 61 |
| interfacekernels | 31 | 0 | 17 | 6 | 54 |
| kernels | 155 | 1 | 88 | 18 | 262 |
| materials | 124 | 0 | 125 | 17 | 266 |
| mesh | 43 | 0 | 66 | 33 | 142 |
| meshgenerators | 340 | 0 | 463 | 78 | 881 |
| misc | 116 | 3 | 141 | 70 | 330 |
| modules/heat_transfer | 141 | 3 | 119 | 48 | 311 |
| outputs | 103 | 2 | 137 | 52 | 294 |
| postprocessors | 102 | 14 | 115 | 10 | 241 |
| reporters | 26 | 0 | 23 | 11 | 60 |
| restart | 23 | 0 | 14 | 26 | 63 |
| time_integrators | 71 | 1 | 23 | 5 | 100 |
| time_steppers | 45 | 2 | 20 | 5 | 72 |
| userobjects | 74 | 0 | 128 | 19 | 221 |
| vectorpostprocessors | 65 | 0 | 36 | 13 | 114 |
| **Total** | **1784** | **27** | **1728** | **511** | **4050** |

## Known failures

* `controls/time_periods/dampers.control`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one
* `kernels/ad_coupled_value.trust_user_and_then_error`: expects PETSc to stop on a missing matrix entry; the pattern here is always complete
* `misc/check_error.checked_pointer_param_test`: the error gives a position here, not a range of columns
* `misc/check_error.missing_req_par_action_obj_test`: the input has several errors; the expected one belongs to the ConvectionDiffusion action, which is not ported
* `misc/check_error.steady_no_converge`: expects the solver to fail on a badly scaled system; the direct solver used here solves it
* `modules/heat_transfer/gap_heat_transfer_radiation.cylinder`: the reference stops at a residual of 4e-4; with nl_rel_tol=1e-15 and l_tol=1e-8 it gives the fluxes computed here
* `modules/heat_transfer/gap_heat_transfer_radiation.sphere`: the reference stops its iteration early; with nl_rel_tol=1e-15 and l_tol=1e-8 it gives the fluxes computed here
* `modules/heat_transfer/joule_heating.ad_joule_heating_jacobian`: the absolute tolerance is for a matrix that MOOSE scales first; the relative difference here is 2.1e-11 against a limit of 3.2e-6
* `outputs/checkpoint.block/wall_time_interval_recover`: the first run writes a checkpoint after 0.02 s; here the whole run takes less
* `outputs/checkpoint.default/wall_time_interval_recover`: the first run writes a checkpoint after 0.02 s; here the whole run takes less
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
* `time_steppers/iteration_adaptive.shrink_init_dt`: the step sizes follow the iteration counts of PETSc's GMRES; the direct solver used here needs one
* `time_steppers/postprocessor_dt.test`: the specification gives '1-e8' as a tolerance, which is not a number

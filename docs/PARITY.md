# Parity with the MOOSE test corpus

Written by `cargo xtask parity`; do not edit. The specs, inputs, gold files and tolerances are
those of the pinned MOOSE tree and are used unchanged. *Not ported* means that moose-rs
stopped with a `NOT PORTED` error that names the missing feature. *Skipped* tests need
MPI, optional libraries, or a test that did not pass.

| Directory of `test/tests`, or module | Passed | Failed | Not ported | Skipped | Total |
|---|---:|---:|---:|---:|---:|
| actions | 11 | 0 | 11 | 0 | 22 |
| auxkernels | 85 | 0 | 72 | 12 | 169 |
| auxscalarkernels | 5 | 0 | 1 | 0 | 6 |
| bcs | 88 | 0 | 20 | 10 | 118 |
| chaincontrols | 20 | 0 | 0 | 0 | 20 |
| constraints | 39 | 0 | 9 | 1 | 49 |
| controls | 54 | 1 | 15 | 36 | 106 |
| convergence | 45 | 2 | 16 | 1 | 64 |
| coord_type | 4 | 0 | 1 | 0 | 5 |
| dampers | 13 | 0 | 0 | 2 | 15 |
| dgkernels | 12 | 0 | 12 | 5 | 29 |
| dirackernels | 26 | 0 | 7 | 2 | 35 |
| executioners | 17 | 1 | 29 | 5 | 52 |
| fixedbugs | 1 | 0 | 0 | 0 | 1 |
| functions | 63 | 0 | 17 | 26 | 106 |
| geomsearch | 64 | 4 | 10 | 2 | 80 |
| globalparams | 1 | 0 | 2 | 0 | 3 |
| ics | 47 | 0 | 11 | 3 | 61 |
| interfacekernels | 38 | 0 | 10 | 6 | 54 |
| interfaces | 1 | 0 | 51 | 7 | 59 |
| kernels | 159 | 1 | 84 | 18 | 262 |
| materials | 141 | 0 | 108 | 17 | 266 |
| mesh | 55 | 0 | 54 | 33 | 142 |
| meshgenerators | 590 | 0 | 213 | 78 | 881 |
| misc | 147 | 3 | 114 | 66 | 330 |
| modules/heat_transfer | 163 | 2 | 100 | 46 | 311 |
| nodalkernels | 17 | 0 | 13 | 1 | 31 |
| outputs | 117 | 2 | 125 | 50 | 294 |
| parser | 27 | 0 | 11 | 4 | 42 |
| postprocessors | 105 | 14 | 112 | 10 | 241 |
| preconditioners | 5 | 0 | 24 | 9 | 38 |
| problems | 29 | 2 | 18 | 60 | 109 |
| quadrature | 1 | 0 | 9 | 0 | 10 |
| reporters | 26 | 0 | 23 | 11 | 60 |
| restart | 24 | 0 | 15 | 24 | 63 |
| restrictable | 1 | 0 | 18 | 0 | 19 |
| scalar_kernels | 8 | 0 | 2 | 0 | 10 |
| scaling | 11 | 0 | 8 | 0 | 19 |
| tag | 19 | 0 | 11 | 1 | 31 |
| time_integrators | 73 | 1 | 21 | 5 | 100 |
| time_steppers | 45 | 2 | 20 | 5 | 72 |
| usability | 5 | 0 | 0 | 2 | 7 |
| userobjects | 75 | 0 | 127 | 19 | 221 |
| utils | 6 | 1 | 16 | 19 | 42 |
| variables | 19 | 0 | 47 | 3 | 69 |
| vectorpostprocessors | 79 | 0 | 22 | 13 | 114 |
| **Total** | **2581** | **36** | **1609** | **612** | **4838** |

## Known failures

* `controls/time_periods/dampers.control`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one
* `convergence/reference_residual_convergence.abs_ref_acceptable`: needs the slow convergence of an inexact linear solve; the direct solver used here converges normally (passes with PETSc)
* `convergence/reference_residual_convergence.no_ref`: the reference stops its iteration early, with 4 % error; the direct solver used here gives the exact values (passes with PETSc)
* `executioners/transient_sync_time.testsynctimes`: the reference stops its iteration earlier; values of the size 1e-7 differ by 1e-12
* `geomsearch/3d_moving_penetration_smoothing.disjoint/pl_test3ns`: the reference stops its iteration at an error of 1.8e-10; the direct solver used here leaves 1e-16
* `geomsearch/3d_moving_penetration_smoothing.disjoint/pl_test3qnstt`: the reference stops its iteration at an error of 5.8e-10; the direct solver used here leaves 1e-15
* `geomsearch/3d_moving_penetration_smoothing.overlapping/pl_test4ns`: the reference stops its iteration at an error of 1.8e-10; the direct solver used here leaves 1e-16
* `geomsearch/3d_moving_penetration_smoothing.overlapping/pl_test4qnstt`: the reference stops its iteration at an error of 5.8e-10; the direct solver used here leaves 1e-15
* `kernels/ad_coupled_value.trust_user_and_then_error`: expects PETSc to stop on a missing matrix entry; the pattern here is always complete
* `misc/check_error.checked_pointer_param_test`: the error gives a position here, not a range of columns
* `misc/check_error.missing_req_par_action_obj_test`: the input has several errors; the expected one belongs to the ConvectionDiffusion action, which is not ported
* `misc/check_error.steady_no_converge`: expects the solver to fail on a badly scaled system; the direct solver used here solves it
* `modules/heat_transfer/gap_heat_transfer_radiation.cylinder`: the reference stops at a residual of 4e-4; with nl_rel_tol=1e-15 and l_tol=1e-8 it gives the fluxes computed here
* `modules/heat_transfer/gap_heat_transfer_radiation.sphere`: the reference stops its iteration early; with nl_rel_tol=1e-15 and l_tol=1e-8 it gives the fluxes computed here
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
* `problems/reference_residual_problem.abs_ref_acceptable`: needs the slow convergence of an inexact linear solve; the direct solver used here converges normally (passes with PETSc)
* `problems/reference_residual_problem.no_ref`: the reference stops its iteration early, with 4 % error; the direct solver used here gives the exact values (passes with PETSc)
* `time_integrators/scalar.group/scalar`: the reference stops its iteration earlier; the error of Crank-Nicolson after the second step is 1.6700e-10 as computed here
* `time_steppers/iteration_adaptive.shrink_init_dt`: the step sizes follow the iteration counts of PETSc's GMRES; the direct solver used here needs one
* `time_steppers/postprocessor_dt.test`: the specification gives '1-e8' as a tolerance, which is not a number
* `utils/mffd.mffd_test`: expects a line that the viewer of PETSc prints

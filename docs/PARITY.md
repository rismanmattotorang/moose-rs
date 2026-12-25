# Parity with the MOOSE test corpus

Written by `cargo xtask parity`; do not edit. The specs, inputs, gold files and tolerances are
those of the pinned MOOSE tree and are used unchanged. *Not ported* means that moose-rs
stopped with a `NOT PORTED` error that names the missing feature. *Skipped* tests need
MPI, optional libraries, or a test that did not pass.

| Directory of `test/tests`, or module | Passed | Failed | Not ported | Skipped | Total |
|---|---:|---:|---:|---:|---:|
| actions | 11 | 0 | 11 | 0 | 22 |
| adaptivity | 14 | 0 | 3 | 10 | 27 |
| auxkernels | 85 | 0 | 72 | 12 | 169 |
| auxscalarkernels | 5 | 0 | 1 | 0 | 6 |
| bcs | 88 | 1 | 19 | 10 | 118 |
| chaincontrols | 20 | 0 | 0 | 0 | 20 |
| constraints | 43 | 0 | 5 | 1 | 49 |
| controls | 59 | 1 | 10 | 36 | 106 |
| convergence | 50 | 2 | 11 | 1 | 64 |
| coord_type | 4 | 0 | 1 | 0 | 5 |
| dampers | 13 | 0 | 0 | 2 | 15 |
| dgkernels | 16 | 0 | 8 | 5 | 29 |
| dirackernels | 28 | 0 | 5 | 2 | 35 |
| executioners | 18 | 1 | 28 | 5 | 52 |
| fixedbugs | 1 | 0 | 0 | 0 | 1 |
| functions | 63 | 0 | 17 | 26 | 106 |
| geomsearch | 65 | 4 | 9 | 2 | 80 |
| globalparams | 2 | 0 | 1 | 0 | 3 |
| ics | 47 | 0 | 11 | 3 | 61 |
| interfacekernels | 41 | 0 | 7 | 6 | 54 |
| interfaces | 1 | 0 | 51 | 7 | 59 |
| kernels | 165 | 1 | 81 | 15 | 262 |
| materials | 143 | 0 | 106 | 17 | 266 |
| mesh | 62 | 0 | 47 | 33 | 142 |
| meshgenerators | 605 | 0 | 198 | 78 | 881 |
| misc | 150 | 3 | 111 | 66 | 330 |
| modules/heat_transfer | 163 | 2 | 100 | 46 | 311 |
| mortar | 44 | 0 | 23 | 52 | 119 |
| multiapps | 178 | 1 | 15 | 11 | 205 |
| nodalkernels | 17 | 0 | 13 | 1 | 31 |
| outputs | 151 | 2 | 92 | 49 | 294 |
| parser | 31 | 0 | 8 | 3 | 42 |
| postprocessors | 121 | 14 | 96 | 10 | 241 |
| preconditioners | 7 | 0 | 22 | 9 | 38 |
| problems | 29 | 2 | 18 | 60 | 109 |
| quadrature | 1 | 0 | 9 | 0 | 10 |
| reporters | 27 | 0 | 22 | 11 | 60 |
| restart | 43 | 0 | 7 | 13 | 63 |
| restrictable | 1 | 0 | 18 | 0 | 19 |
| scalar_kernels | 8 | 0 | 2 | 0 | 10 |
| scaling | 11 | 0 | 8 | 0 | 19 |
| tag | 19 | 0 | 11 | 1 | 31 |
| time_integrators | 79 | 1 | 15 | 5 | 100 |
| time_steppers | 48 | 2 | 17 | 5 | 72 |
| transfers | 324 | 4 | 15 | 15 | 358 |
| usability | 5 | 0 | 0 | 2 | 7 |
| userobjects | 76 | 1 | 125 | 19 | 221 |
| utils | 6 | 1 | 16 | 19 | 42 |
| variables | 19 | 0 | 47 | 3 | 69 |
| vectorpostprocessors | 80 | 0 | 21 | 13 | 114 |
| **Total** | **3287** | **43** | **1533** | **684** | **5547** |

## Known failures

* `bcs/periodic.testlevel1`: where the refinement level changes along a periodic boundary, the reference is not periodic (0.030 at (0,6) and 0.007 at (20,6) after the second step); here these unknowns stay tied, as the others are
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
* `multiapps/petsc_options.test`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one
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
* `transfers/general_field/user_object/duplicated_user_object_tests.transfer/from_sub`: three values near 1e-10 beside a solution of 1 carry the error of the reference's linear solver; the reference itself gives the values obtained here with a tight solver tolerance
* `transfers/multiapp_conservative_transfer.userobject_transfer`: three values near 1e-10 beside a solution of 1 carry the error of the reference's linear solver; the reference itself gives the values obtained here with a tight solver tolerance
* `transfers/multiapp_userobject_transfer.transfer/from_sub`: three values near 1e-10 beside a solution of 1 carry the error of the reference's linear solver; the reference itself gives the values obtained here with a tight solver tolerance
* `transfers/multiapp_userobject_transfer.transfer/from_sub_nearest_sub_app`: three values near 1e-10 beside a solution of 1 carry the error of the reference's linear solver; the reference itself gives the values obtained here with a tight solver tolerance
* `userobjects/toggle_mesh_adaptivity.toggle_mesh_adaptivity/toggle_mesh_adaptivity_gaussian_ic_stop_time`: the reference writes the initial values of both sides of a periodic boundary before they are tied; here both sides share their unknowns
* `utils/mffd.mffd_test`: expects a line that the viewer of PETSc prints

# Parity with the MOOSE test corpus

Written by `cargo xtask parity`; do not edit. The specs, inputs, gold files and tolerances are
those of the pinned MOOSE tree and are used unchanged. *Not ported* means that moose-rs
stopped with a `NOT PORTED` error that names the missing feature. *Skipped* tests need
MPI, optional libraries, or a test that did not pass.

| Directory of `test/tests`, or module | Passed | Failed | Not ported | Skipped | Total |
|---|---:|---:|---:|---:|---:|
| actions | 11 | 0 | 11 | 0 | 22 |
| auxkernels | 55 | 0 | 100 | 14 | 169 |
| auxscalarkernels | 5 | 0 | 1 | 0 | 6 |
| bcs | 75 | 0 | 33 | 10 | 118 |
| chaincontrols | 20 | 0 | 0 | 0 | 20 |
| constraints | 38 | 0 | 10 | 1 | 49 |
| controls | 53 | 1 | 16 | 36 | 106 |
| convergence | 0 | 0 | 62 | 2 | 64 |
| coord_type | 4 | 0 | 1 | 0 | 5 |
| dampers | 13 | 0 | 0 | 2 | 15 |
| dgkernels | 9 | 0 | 15 | 5 | 29 |
| dirackernels | 24 | 0 | 9 | 2 | 35 |
| executioners | 11 | 1 | 35 | 5 | 52 |
| fixedbugs | 1 | 0 | 0 | 0 | 1 |
| functions | 59 | 0 | 21 | 26 | 106 |
| geomsearch | 11 | 1 | 64 | 4 | 80 |
| globalparams | 1 | 0 | 2 | 0 | 3 |
| ics | 38 | 0 | 18 | 5 | 61 |
| interfacekernels | 31 | 0 | 17 | 6 | 54 |
| interfaces | 1 | 0 | 51 | 7 | 59 |
| kernels | 155 | 1 | 88 | 18 | 262 |
| materials | 124 | 0 | 125 | 17 | 266 |
| mesh | 43 | 0 | 66 | 33 | 142 |
| meshgenerators | 340 | 0 | 463 | 78 | 881 |
| misc | 117 | 3 | 140 | 70 | 330 |
| modules/heat_transfer | 144 | 2 | 117 | 48 | 311 |
| outputs | 103 | 2 | 137 | 52 | 294 |
| parser | 18 | 0 | 20 | 4 | 42 |
| postprocessors | 102 | 14 | 115 | 10 | 241 |
| preconditioners | 5 | 0 | 24 | 9 | 38 |
| problems | 8 | 0 | 40 | 61 | 109 |
| quadrature | 1 | 0 | 9 | 0 | 10 |
| reporters | 26 | 0 | 23 | 11 | 60 |
| restart | 23 | 0 | 14 | 26 | 63 |
| restrictable | 1 | 0 | 18 | 0 | 19 |
| scalar_kernels | 5 | 0 | 5 | 0 | 10 |
| scaling | 7 | 0 | 12 | 0 | 19 |
| tag | 1 | 0 | 29 | 1 | 31 |
| time_integrators | 73 | 1 | 21 | 5 | 100 |
| time_steppers | 45 | 2 | 20 | 5 | 72 |
| usability | 5 | 0 | 0 | 2 | 7 |
| userobjects | 74 | 0 | 128 | 19 | 221 |
| utils | 1 | 1 | 20 | 20 | 42 |
| variables | 14 | 0 | 52 | 3 | 69 |
| vectorpostprocessors | 65 | 0 | 36 | 13 | 114 |
| **Total** | **1960** | **29** | **2188** | **630** | **4807** |

## Known failures

* `controls/time_periods/dampers.control`: compares iteration counts of PETSc's GMRES; the direct solver used here needs one
* `executioners/transient_sync_time.testsynctimes`: the reference stops its iteration earlier; values of the size 1e-7 differ by 1e-12
* `geomsearch/3d_penetration_locator.test`: compares coordinates that are zero but for rounding, of the size 1e-17, by their ratio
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
* `time_integrators/scalar.group/scalar`: the reference stops its iteration earlier; the error of Crank-Nicolson after the second step is 1.6700e-10 as computed here
* `time_steppers/iteration_adaptive.shrink_init_dt`: the step sizes follow the iteration counts of PETSc's GMRES; the direct solver used here needs one
* `time_steppers/postprocessor_dt.test`: the specification gives '1-e8' as a tolerance, which is not a number
* `utils/mffd.mffd_test`: expects a line that the viewer of PETSc prints

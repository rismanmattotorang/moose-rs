# Parity with the MOOSE test corpus, solving with PETSc

Written by `cargo xtask parity`; do not edit. The specs, inputs, gold files and tolerances are
those of the pinned MOOSE tree and are used unchanged. *Not ported* means that moose-rs
stopped with a `NOT PORTED` error that names the missing feature. *Skipped* tests need
MPI, optional libraries, or a test that did not pass.

| Directory of `test/tests`, or module | Passed | Failed | Not ported | Skipped | Total |
|---|---:|---:|---:|---:|---:|
| auxkernels | 32 | 0 | 121 | 16 | 169 |
| bcs | 75 | 0 | 33 | 10 | 118 |
| controls | 44 | 0 | 26 | 36 | 106 |
| dgkernels | 9 | 0 | 15 | 5 | 29 |
| dirackernels | 15 | 0 | 18 | 2 | 35 |
| functions | 37 | 0 | 43 | 26 | 106 |
| ics | 32 | 0 | 23 | 6 | 61 |
| interfacekernels | 30 | 0 | 18 | 6 | 54 |
| kernels | 151 | 2 | 89 | 20 | 262 |
| materials | 112 | 0 | 135 | 19 | 266 |
| mesh | 33 | 0 | 76 | 33 | 142 |
| meshgenerators | 303 | 0 | 500 | 78 | 881 |
| misc | 115 | 2 | 143 | 70 | 330 |
| modules/heat_transfer | 94 | 2 | 167 | 48 | 311 |
| outputs | 102 | 0 | 140 | 52 | 294 |
| postprocessors | 115 | 0 | 116 | 10 | 241 |
| reporters | 26 | 0 | 23 | 11 | 60 |
| restart | 23 | 0 | 14 | 26 | 63 |
| time_integrators | 71 | 1 | 23 | 5 | 100 |
| time_steppers | 46 | 2 | 20 | 4 | 72 |
| userobjects | 66 | 0 | 134 | 21 | 221 |
| vectorpostprocessors | 65 | 0 | 36 | 13 | 114 |
| **Total** | **1596** | **9** | **1913** | **517** | **4035** |

## Known failures

* `kernels/ad_coupled_value.trust_user_and_then_error`: expects PETSc to stop on a missing matrix entry; entries outside the coupling are left out here
* `kernels/ode.test_coupled_ode_td`: the kernel puts a derivative into the wrong column upstream; with the exact, zero diagonal ILU has no pivot
* `misc/check_error.checked_pointer_param_test`: the error gives a position here, not a range of columns
* `misc/check_error.missing_req_par_action_obj_test`: the input has several errors; the expected one belongs to the ConvectionDiffusion action, which is not ported
* `modules/heat_transfer/gap_heat_transfer_radiation.cylinder`: the reference stops at a residual of 4e-4; with nl_rel_tol=1e-15 and l_tol=1e-8 it gives the fluxes computed here
* `modules/heat_transfer/gap_heat_transfer_radiation.sphere`: the reference stops its iteration early; with nl_rel_tol=1e-15 and l_tol=1e-8 it gives the fluxes computed here
* `time_integrators/scalar.group/scalar`: an error of 1.69e-10 is compared to a relative 5.5e-6; it depends on the rounding of matrix-free products
* `time_steppers/postprocessor_dt.test`: the specification gives '1-e8' as a tolerance, which is not a number
* `time_steppers/timesequence_stepper.general_restart/restart_from_steady`: the solution is exact after one step; the residual that remains is 0 in MOOSE and 1.3e-16 here, which no step can reduce

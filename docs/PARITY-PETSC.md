# Parity with the MOOSE test corpus, solving with PETSc

Written by `cargo xtask parity`; do not edit. The specs, inputs, gold files and tolerances are
those of the pinned MOOSE tree and are used unchanged. *Not ported* means that moose-rs
stopped with a `NOT PORTED` error that names the missing feature. *Skipped* tests need
MPI, optional libraries, or a test that did not pass.

| Directory of `test/tests`, or module | Passed | Failed | Not ported | Skipped | Total |
|---|---:|---:|---:|---:|---:|
| auxkernels | 55 | 0 | 100 | 14 | 169 |
| bcs | 75 | 0 | 33 | 10 | 118 |
| controls | 53 | 0 | 17 | 36 | 106 |
| dampers | 13 | 0 | 0 | 2 | 15 |
| dgkernels | 9 | 0 | 15 | 5 | 29 |
| dirackernels | 24 | 0 | 9 | 2 | 35 |
| functions | 59 | 0 | 21 | 26 | 106 |
| ics | 38 | 0 | 18 | 5 | 61 |
| interfacekernels | 30 | 0 | 18 | 6 | 54 |
| kernels | 152 | 2 | 88 | 20 | 262 |
| materials | 124 | 0 | 125 | 17 | 266 |
| mesh | 43 | 0 | 66 | 33 | 142 |
| meshgenerators | 340 | 0 | 463 | 78 | 881 |
| misc | 117 | 2 | 141 | 70 | 330 |
| modules/heat_transfer | 132 | 2 | 129 | 48 | 311 |
| outputs | 105 | 0 | 137 | 52 | 294 |
| postprocessors | 116 | 0 | 115 | 10 | 241 |
| reporters | 26 | 0 | 23 | 11 | 60 |
| restart | 23 | 0 | 14 | 26 | 63 |
| time_integrators | 71 | 1 | 23 | 5 | 100 |
| time_steppers | 46 | 2 | 20 | 4 | 72 |
| userobjects | 74 | 0 | 128 | 19 | 221 |
| vectorpostprocessors | 65 | 0 | 36 | 13 | 114 |
| **Total** | **1790** | **9** | **1739** | **512** | **4050** |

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

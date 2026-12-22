# Parity with the MOOSE test corpus, solving with PETSc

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
| controls | 55 | 0 | 15 | 36 | 106 |
| convergence | 47 | 0 | 16 | 1 | 64 |
| coord_type | 4 | 0 | 1 | 0 | 5 |
| dampers | 13 | 0 | 0 | 2 | 15 |
| dgkernels | 12 | 0 | 12 | 5 | 29 |
| dirackernels | 26 | 0 | 7 | 2 | 35 |
| executioners | 18 | 0 | 29 | 5 | 52 |
| fixedbugs | 1 | 0 | 0 | 0 | 1 |
| functions | 63 | 0 | 17 | 26 | 106 |
| geomsearch | 68 | 0 | 10 | 2 | 80 |
| globalparams | 1 | 0 | 2 | 0 | 3 |
| ics | 47 | 0 | 11 | 3 | 61 |
| interfacekernels | 38 | 0 | 10 | 6 | 54 |
| interfaces | 1 | 0 | 51 | 7 | 59 |
| kernels | 156 | 2 | 84 | 20 | 262 |
| materials | 141 | 0 | 108 | 17 | 266 |
| mesh | 55 | 0 | 54 | 33 | 142 |
| meshgenerators | 590 | 0 | 213 | 78 | 881 |
| misc | 148 | 2 | 114 | 66 | 330 |
| modules/heat_transfer | 163 | 2 | 100 | 46 | 311 |
| nodalkernels | 17 | 0 | 13 | 1 | 31 |
| outputs | 119 | 0 | 125 | 50 | 294 |
| parser | 27 | 0 | 11 | 4 | 42 |
| postprocessors | 119 | 0 | 112 | 10 | 241 |
| preconditioners | 5 | 0 | 24 | 9 | 38 |
| problems | 31 | 0 | 18 | 60 | 109 |
| quadrature | 1 | 0 | 9 | 0 | 10 |
| reporters | 26 | 0 | 23 | 11 | 60 |
| restart | 24 | 0 | 15 | 24 | 63 |
| restrictable | 1 | 0 | 18 | 0 | 19 |
| scalar_kernels | 8 | 0 | 2 | 0 | 10 |
| scaling | 11 | 0 | 8 | 0 | 19 |
| tag | 19 | 0 | 11 | 1 | 31 |
| time_integrators | 73 | 1 | 21 | 5 | 100 |
| time_steppers | 46 | 2 | 20 | 4 | 72 |
| usability | 5 | 0 | 0 | 2 | 7 |
| userobjects | 75 | 0 | 127 | 19 | 221 |
| utils | 7 | 0 | 16 | 19 | 42 |
| variables | 19 | 0 | 47 | 3 | 69 |
| vectorpostprocessors | 79 | 0 | 22 | 13 | 114 |
| **Total** | **2607** | **9** | **1609** | **613** | **4838** |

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

# Speed compared with MOOSE

Measured on 22 December 2026 with `cargo xtask bench 3` at commit `2904613` against the reference
build of MOOSE (`scripts/oracle-build.sh`, method `opt`) on one desktop machine: Intel Core i3-8100,
macOS, one thread for both programs.

**Read the numbers with these limits.** It is one machine with other programs running, so the table
uses processor time and takes the least of three runs. The instruction counts, which other programs
hardly disturb, confirm the direction. The meshes are small, the physics is one diffusion equation
with a time derivative, and nothing here says how the programs compare on many cores or on a
cluster. MOOSE offers far more per element than moose-rs does today, and part of its time pays for
that generality.

Assembly: residual and Jacobian, one thread, least of 3 runs

| Element | Elements | Physics | MOOSE, ms | moose-rs, ms | Ratio of time | Ratio of instructions |
|---|---:|---|---:|---:|---:|---:|
| TRI3 | 28800 | linear, hand-written in MOOSE | 148.0 | 50.0 | 3.0 | 2.3 |
| TRI3 | 28800 | nonlinear, AD | 407.0 | 127.0 | 3.2 | 2.8 |
| QUAD4 | 22500 | linear, hand-written in MOOSE | 145.0 | 44.0 | 3.3 | 2.6 |
| QUAD4 | 22500 | nonlinear, AD | 399.0 | 104.0 | 3.8 | 3.5 |
| QUAD9 | 8100 | linear, hand-written in MOOSE | 216.0 | 51.0 | 4.2 | 3.0 |
| QUAD9 | 8100 | nonlinear, AD | 594.0 | 96.0 | 6.2 | 5.9 |
| TET4 | 41472 | linear, hand-written in MOOSE | 313.0 | 132.0 | 2.4 | 2.3 |
| TET4 | 41472 | nonlinear, AD | 864.0 | 261.0 | 3.3 | 3.3 |
| HEX8 | 13824 | linear, hand-written in MOOSE | 277.0 | 76.0 | 3.6 | 2.7 |
| HEX8 | 13824 | nonlinear, AD | 810.0 | 141.0 | 5.7 | 5.3 |
| HEX27 | 1000 | linear, hand-written in MOOSE | 377.0 | 70.0 | 5.4 | 3.4 |
| HEX27 | 1000 | nonlinear, AD | 844.0 | 87.0 | 9.7 | 8.4 |

Whole runs with the nonlinear physics, 5 time steps, one thread

| Element | Elements | MOOSE with LU, s | MOOSE with BoomerAMG, s | moose-rs, s |
|---|---:|---:|---:|---:|
| QUAD4 | 10000 | 5.93 | 5.67 | 2.75 |
| HEX8 | 4096 | 8.99 | 6.87 | 1.02 |
| HEX8 | 27000 | not run | 39.47 | 8.11 |

*Assembly* is what one Newton iteration needs: one residual and one Jacobian. It is the difference
between runs with 12 and with 2 assemblies, which removes the start-up. In the linear cases MOOSE
uses hand-written Jacobians; moose-rs uses automatic differentiation in all cases.

*Whole runs* include reading the input, the mesh and all solves. moose-rs has one linear solver of
its own; MOOSE runs with PETSc's LU factorisation and with BoomerAMG from hypre. The LU run of the
largest case was left out because it takes too long.

Hypothesis H1 of [SPECS.md](../SPECS.md) asks for assembly at least 1.2 times and whole runs at least
0.95 times as fast as MOOSE. Both hold on these cases. The hypothesis stays open for the full
reference set, which needs mechanics and larger meshes.

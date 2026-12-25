# Development roadmap

Version 1.3, 24 December 2026. This file schedules the work; `SPECS.md` defines it. A phase ends
at a gate, and a gate passes on measured evidence only. Requirement numbers (F-nn, N-nn),
hypotheses (H1–H6) and tolerance classes (T0–T8) are those of `SPECS.md`.

| Phase | Goal | State |
|---|---|---|
| **0 Foundations** | Read every MOOSE input; measure the corpus; plan the port from data | **Done**; two gate items partly open, see below |
| **1 Native CPU skeleton** | Solve real MOOSE inputs from file to Exodus and pass their specs unchanged | **Done**; gate split, see below |
| **2 Framework breadth** | Most of the framework tests on one node: PETSc, more variable types, user objects, heat transfer | **In progress** |
| **3 Coupling and lifecycle** | MultiApps, transfers, adaptivity, restart, first panel | **In progress** |
| 4 Devices | GPU kernels from the same object source | Planned |
| 5 Domain physics | Solid mechanics, phase field, electromagnetics; biophysics and cosmetics modules | Planned |
| 6 Lanes | Forms from FEniCSx, coupling with openCFS | Planned |
| 7 Models and agents | Learned materials, molecular models, agent server | Planned |
| 8 Breadth to 1.0 | Finite volumes, flow, porous media, statistics | Planned |

## Gate results

### G0: foundations

| Criterion | Result |
|---|---|
| All 3,111 specs indexed | Met (`cargo xtask corpus index`): 3,111 specs, 15,738 test cases |
| Inputs parse and round-trip | Met (`cargo xtask corpus roundtrip`): 10,102 of 10,106; the other 4 are invalid on purpose and are rejected |
| Test runner | Met: Exodiff, CSVDiff, JSONDiff, RunException, RunApp, PetscJacobianTester and CheckFiles run unchanged specs |
| Planner on the dependency graph | Met (`cargo xtask plan`): 1,406 of the 14,907 cases with an input use only ported objects; whether they pass depends on the features they use |
| Parsers fuzzed | Met: input files, expressions, Exodus files, checkpoints and STL files, 30 to 80 s each. Four defects in writing input files back, fixed |
| Schema parity with MOOSE | **Met for the ported classes** (`cargo xtask parity schema`): 816 classes, 13,141 parameters (measured 2026-12-24; the 24 domain classes added on 2026-12-25 have no upstream counterpart), no contradicting default and no missing requirement. 1,649 further parameters stop the run as *not ported*. 886 notes remain, mostly tag defaults that the code applies without declaring them and old names that MOOSE renamed |
| Reference build passes ≥ 98 % | **Met** with MUMPS, SuperLU_DIST and ParMETIS built (`scripts/oracle-build.sh`, stage `solvers`): the original MOOSE, run by our runner, passes all 748 tests it runs in `kernels`, `bcs`, `ics`, `functions` and `postprocessors`. It was 716 of 742 without these solvers |
| Run-to-run spread measured | Partly: over the 118 file comparisons that both programs pass, the median of the largest relative difference to the reference files is 5e-13 for MOOSE on this machine and 2e-12 for moose-rs; the maximum is 7e-8 for both. Every test that moose-rs passes, MOOSE passes too. A spread over compilers and machines is open |
| Input files written like upstream | 9,997 of 10,106 identical to `hit format` (`cargo xtask corpus compare-hit`); 107 of the others contain the constructs that moose-rs formats differently on purpose, such as comments behind a closing bracket; 2 repeat a top-level block, which upstream merges when it formats |

### G1: walking skeleton

Version 1.0 of the plan put PETSc and libMesh under the skeleton. The review moved both to
Phase 2, because the elements that the first specs need are a small closed set and a build without
C++ lets anyone, and any agent, compile and test in minutes. The gate is split accordingly.

| Criterion | Result |
|---|---|
| **G1a** End-to-end run: input, mesh, assembly, Newton, time stepping, Exodus and CSV | Met |
| **G1a** Specs of `kernels`, `bcs`, `ics`, `functions` and `postprocessors` whose features are ported pass unchanged, or are listed with a reason | Met: see [PARITY.md](PARITY.md) |
| **G1a** Results bitwise independent of the thread count (N-03) | Met on 1, 2, 3 and 7 threads |
| **G1a** Convergence rates of theory | Met: 11 element types, L2 and H1; three time integrators |
| **G1a** Independent review | Done: 19 defects found by an agent without the author's context, all fixed, with regression tests for the ones in the solver, parsers and runner |
| **G1a** Jacobians exact | Met: dual numbers against differences of the residual, and the upstream Jacobian tests |
| **G1b** ≥ 95 % of all specs of the four directories | **Open, moved to Phase 2**: most need variable types and systems that are not ported |
| **G1b** Assembly ≥ 0.9× MOOSE (H1) | **Met on the first benchmark** (`cargo xtask bench`): 2.4 to 9.7 times less processor time for residual and Jacobian on six element types, one thread, one machine. Method, numbers and limits: [BENCHMARK.md](BENCHMARK.md) |
| **G1b** Entry-by-entry comparison (T2, T3) | **Met with ten explained differences** (`cargo xtask parity system kernels bcs ics functions postprocessors dgkernels interfacekernels modules/heat_transfer`): 363 of 373 first residuals and Jacobians agree to 1e-12 of the sum of the absolute summands of each entry. Both programs run without automatic scaling, and derivatives across gaps are compared apart, within 1e-6 of the largest: none contradicts MOOSE in 40 systems, and in 19 of them MOOSE leaves some out. In 17 systems, entries without any summand here are below 1e-14 of the largest summand in MOOSE, which finds the points on a neighbour by inverting its map; the comparison accepts such entries and prints how many systems have them. The ten others: rounding of a penalty of 1e6 (two, at 1.1e-11); a derivative that MOOSE puts in the wrong column (three, `kernels/ode`); derivatives that MOOSE leaves out (two, `convective_heat_flux` and `joule_heating`); entries that MOOSE puts elsewhere for a constrained node (two, `truss_heat_conduction`); and `GapPerfectConductance`, which upstream does not multiply by the test function, so that it also acts on nodes away from the gap (one; here it is multiplied). 92 cases have no system to compare. 341 of the 373 iteration histories agree. Of the 32 others, 23 are in heat transfer, mostly with gaps or cavities, where the matrix-free products here contain derivatives that MOOSE leaves out; they were not examined one by one. Five differ because PETSc's line search fits a parabola where this one halves the step, three belong to `kernels/ode`, and `postprocessors/scalar_variable` is not explained yet |

## Phase 2: framework breadth

Goal: a user can run most framework inputs and the heat transfer module on one machine.

Order of work. Each package is a list of port units for the `/port` command; packages in the same
row of the *Needs* column can run at the same time, one agent per crate.

| # | Work package | Unlocks | Needs |
|---|---|---|---|
| 2.1 | Reference build with MUMPS, SuperLU_DIST and ParMETIS, cached for CI; schema parity as a CI gate; residual and Jacobian comparison; spread over machines; benchmark P1 | Done except: reference build in CI, spread over machines, benchmark of the full set | — |
| 2.2 | Variables: vector and array fields, scalar variables with their kernels, and kernels at nodes are done; third-order and further discontinuous elements are open | The largest share of the tests that now report *not ported* | — |
| 2.3 | User objects and vector postprocessors; reporters with JSON output are done for sixteen classes, and the console prints residuals and tables in the layout of MOOSE; fields from the Exodus files of earlier runs and property tables from CSV files are done; XDA files and the remaining reporters are open | `userobjects`, `vectorpostprocessors`, `reporters` | — |
| 2.4 | Mesh generators in planner order: 76 are done (surfaces from STL files, blocks inside a closed surface, triangles joined to quadrilaterals, joining, stitching, cutting and separating meshes, conversion to simplices and between layers of element types, cuts along planes, lines and level sets, extra numbers on elements, mesh diagnostics, extrusion, side and node sets by conditions, curves and splines, areas between curves or sides, discs, balls, rings, smoothing, data attached to a mesh, transformations), as are batches of generators and `--mesh-only`; meshing from outlines and refinement by blocks are open; periodic boundaries are done, and so is the search for closest points on a boundary | `meshgenerators` | — |
| 2.5 | Materials: stateful properties, derivative materials and output of properties are done, and so are functor materials: generic, parsed and by blocks, with the kernels, boundary and initial conditions, auxiliary kernels and postprocessors that read them; vector functors, functors that are evaluated on faces or at element centres, and functors that differ between blocks at nodes are open | `materials`, `functors` | 2.3 |
| 2.6 | Solving with PETSc is done for one process, as an optional build ([PETSC.md](PETSC.md)): options, preconditioners, coupling and iteration counts as in MOOSE. Field split is open | Larger problems, iteration-count tests, field split | 2.1 |
| 2.7 | Discontinuous Galerkin and interface kernels with interface materials are done, on one mesh without adaptivity; point sources, seven control classes with `--show-controls`, the chained controls, the dampers and the constraints between nodes and between touching boundaries are done; so are meshes that move with the solution, with the kernels, boundary conditions, gaps and searches on them; mortar constraints are done in Phase 3 | `dgkernels`, `interfacekernels`, `dirackernels`, `dampers`, `controls`, `chaincontrols`, `constraints` | 2.2 |
| 2.8 | Time integrators and steppers; checkpoints, recovery and restart are done on an unchanged mesh, also from Exodus files, except recovery with controls; the predictor is open. Convergence objects with chosen criteria, also against a reference residual, are done, and so are vector and matrix tags, except solution tags and tags that are not reset | `time_integrators`, `time_steppers`, `restart` | 2.3 |
| 2.9 | `mrs-mod-heat-transfer`: conduction, storage, convection, radiation and Joule heating are done, and all but five first systems agree with the original module (gate G1b explains the others); interface kernels are done too, as are gaps between fixed meshes with `[ThermalContact]`; radiation between the surfaces of a cavity with `[GrayDiffuseRadiation]`, and shadows, are done; gaps on displaced meshes are done as well; view factors by ray tracing, mortar constraints and the physics syntax are open | Heat transfer module | 2.5, 2.7 |

**Gate G2.** ≥ 95 % of the specs of the directories above pass or are listed with a reason; ≥ 90 %
of the heat transfer specs; schema parity exact for ported classes; assembly ≥ 1.2× and whole runs
≥ 0.95× MOOSE on one node (H1). *Pivot:* hand-written Jacobians for the ten hottest kernels.

**G2 measured** (from the tables of [PARITY.md](PARITY.md) as regenerated on 2026-12-25, built-in
solver, share of the tests that are not skipped): over all directories of `scripts/sweep.sh`,
3,287 of 4,863 pass (68 %), 43 fail for listed reasons and 1,533 stop as *not ported*; in the heat
transfer module 163 of 265 pass (62 %). The gate is **not met** in either. Schema parity is exact
for the ported classes (G0). H1 is measured for assembly on one diffusion equation only
([BENCHMARK.md](BENCHMARK.md)); whole runs are not measured against the 0.95 of the gate.

## Phase 3: coupling and lifecycle

| # | Work package | State |
|---|---|---|
| 3.1 | MultiApps: full-solve, transient and centroid applications, sub-cycling, catch-up, resets and moves, fixed-point iteration by Picard, secant and Steffensen steps, which reports its contraction factor | **Done** (new crate `mrs-multiapp`), with recovery of coupled runs; applications at quadrature points and control of applications are open |
| 3.2 | Transfers with a declared kind: copies, values, vectors and reporters, the general field transfers (shape functions, nearest places, user objects, functors, projection), the older field transfers, conserved integrals, turned and scaled frames; lists of positions (13 classes) and divisions of the mesh (9 classes) | **Done**, except interpolation by radial basis functions |
| 3.3 | Mesh adaptivity: local refinement and coarsening, hanging nodes, indicators, markers. Written in Rust like the rest of the mesh, so that no binding to libMesh is needed | **Done** for lines, triangles, quadrilaterals, tetrahedra and hexahedra with time integrators, periodic boundaries and `RefineBlockGenerator`; open: lower-dimensional elements and joined boundaries on adapted meshes, `RandomHitMarker`, `LaplacianJumpIndicator` |
| 3.4 | Mortar constraints and lower-dimensional sides | **Done** in 2D and 3D with dual bases (44 of the 44 mortar tests that run pass; 23 stop as not ported); open: the segment mesh reporter, variable condensation and the mortar classes of the heat transfer module |
| 3.5 | Recovery and restart of coupled and adapted runs | **Done**; `restart` passes 43 tests, 7 stop as not ported |
| 3.6 | Several processes (MPI) | **First step done** (new crate `mrs-parallel`, [PARALLEL.md](PARALLEL.md)): processes hold the whole problem and share the assembly loops; output files are identical byte for byte with 1, 2 and 3 processes. The exchange through MPI compiles but was not run with two processes, because Open MPI does not start on the test machine. Distributed meshes, vectors and solves are open |
| 3.7 | Control plane, terminal panel, web panel | **Partly done** (new crates `mrs-control`, `mrs-tui`, [PANEL.md](PANEL.md)): events of a run, the commands stop and checkpoint, and the terminal panel. The desktop and browser workbench is in `gui/`. Open: registry and queue of runs, gRPC and WebSocket interfaces |

**Gate G3:** ≥ 90 % of the `multiapps`,
`transfers`, `restart` and `mesh/adapt` specs; results independent of the number of ranks.
*Pivot:* the terminal panel ships before the web panel.

**G3 measured** (2026-12-24, iMac, Core i3-8100, macOS 15, built-in solver, share of the tests that
are not skipped): `multiapps` 178 of 194 pass (92 %), `transfers` 324 of 343 (94 %), `restart`
43 of 50 (86 %), `mesh/adapt` 6 of 7 (86 %); `adaptivity` 14 of 17 and `mortar` 44 of 67 beside
them. The gate is **met for coupled problems and transfers and not met for restart and mesh
adaptivity**, where the tests that do not pass stop as *not ported*. Five tests fail in
`multiapps` and `transfers`: one expects the output of a PETSc option, four differ from their
references by 1e-5 to 3e-5 in a transfer from user objects. These two directories, `adaptivity`
and `mortar` are not yet part of `scripts/sweep.sh`. Independence of the number of processes is
shown for three cases ([PARALLEL.md](PARALLEL.md)); with MPI itself it is open. Mesh adaptivity
together with `--petsc` stops as *not ported*: 20 upstream tests differed from their references
with that combination.

## Phase 4: devices

The kernel bodies are already straight-line arithmetic over a quadrature point; this phase adds the
launchers, CubeCL kernels in double precision and device matrices. **Gate G4 (H2):** ≥ 0.9× the
Kokkos back end of MOOSE on its own objects. *Pivot:* code emitters, then a Kokkos shim.

## Phase 5: domain physics

Solid mechanics, phase field, electromagnetics and chemical reactions in planner order, then the
modules `biophysics` (heat in perfused tissue, thermal damage, optics) and `cosmetics` (diffusion
through layered skin, drying films). **Gate G5:** ≥ 90 % of the selected module specs, and
validation reports against published measurements. moose-rs is not a medical device, and no result
of it is clinical evidence.

## Phases 6 to 8

* **6 Lanes.** Seven reference forms agree between moose-rs, imported FFCx kernels and DOLFINx;
  three coupled openCFS problems reproduce their references (G6).
* **7 Models and agents.** Learned materials and molecular properties enter only with an interval
  and provenance; the agent server passes the tests A1–A5 (G7).
* **8 Breadth to 1.0.** Finite volumes and incompressible flow, porous flow, fluid properties,
  statistics; release audit (G8).

## How the work is done

1. `cargo xtask plan` ranks the bundles: test directories by missing objects per unlocked test.
2. The `/port` command gives one bundle to the `porter` agent: C++ source first, tests first, weak
   form once, exact Jacobian for free.
3. The `reviewer` agent, without the author's context, tries to prove the unit wrong.
4. `scripts/check.sh` (format, lint, tests, licences) and `scripts/sweep.sh` (upstream specs against
   the listed exceptions) must pass. CI runs both on every push.
5. At a gate the next phase is planned again from the measured rate of ported units.

One agent works in one crate at a time; changes to `mrs-core`, `mrs-objects/src/lib.rs` or
`mrs-assembly` are made alone.

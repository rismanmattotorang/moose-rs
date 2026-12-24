<p align="center"><img src="docs/assets/hero.svg" alt="moose-rs: multiphysics simulation, rebuilt in Rust. By Gaussian.id" width="100%"></p>

<p align="center">
  <a href="https://github.com/rismanmattotorang/moose-rs/actions/workflows/ci.yml"><img src="https://github.com/rismanmattotorang/moose-rs/actions/workflows/ci.yml/badge.svg" alt="CI status"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/licence-LGPL--2.1-blue" alt="Licence LGPL-2.1"></a>
  <img src="https://img.shields.io/badge/Rust-2024-orange" alt="Rust edition 2024">
  <img src="https://img.shields.io/badge/status-phases%200--1%20done%2C%202--3%20in%20progress-f08a24" alt="Phases 0 and 1 done, 2 and 3 in progress">
</p>

<p align="center"><b>
<a href="#run-it-in-two-minutes">Run it</a> ·
<a href="#what-we-can-prove-today">Evidence</a> ·
<a href="#how-it-works">How it works</a> ·
<a href="docs/ROADMAP.md">Roadmap</a> ·
<a href="#build-with-us">Build with us</a>
</b></p>

## Physics engines should be as easy to ship as any other software

Heat, stress, flow, diffusion and electromagnetics decide whether a battery, an implant or a
coating works. The best open engine for solving them together is
[MOOSE](https://mooseframework.inl.gov), built at Idaho National Laboratory: decades of validated
physics, and a C++ stack that takes hours to build and an expert to extend.

**moose-rs brings that physics to Rust.** It reads the same input files, uses the same object
names, and is accepted or rejected by the same tests. What changes is everything around the
physics: one binary, no C++ dependencies, errors that point at the line, and a code base that
engineers and AI agents can extend safely.

![Temperature of a plate while a heat source runs once around it](docs/assets/moving-source.png)

<p align="center"><sub>Solved by moose-rs: a heat source circles a plate whose conductivity falls with temperature.
80 × 80 elements, 100 implicit time steps. Input: <a href="examples/moving_source.i">examples/moving_source.i</a></sub></p>

## Why it matters

| | |
|---|---|
| **Correct by comparison** | Every ported object is judged by MOOSE's own test files, unchanged: same inputs, same reference results, same tolerances. |
| **Exact derivatives, written once** | You write the physics as a formula. Its Jacobian comes from automatic differentiation, so Newton's method converges and nobody debugs hand-made derivatives. |
| **The same answer every time** | Results are identical to the last bit on 1, 2, 3 or 7 threads. Regression tests and audits become simple. |
| **Honest about its limits** | A feature that is not ported stops the run and says so by name. moose-rs never quietly computes something else. |
| **Built with AI agents** | A planner ranks what to port next, one agent ports it, a second one tries to prove it wrong, and the upstream tests decide. |

## Run it in two minutes

You need [Rust](https://rustup.rs). No MPI, no PETSc and no C++ libraries. (With PETSc
installed, `--petsc` solves with [the solver set-up of MOOSE](docs/PETSC.md).)

```bash
git clone https://github.com/rismanmattotorang/moose-rs && cd moose-rs
cargo run --release -p mrs-cli -- -i examples/heat_block.i
```

The results are an Exodus file that opens in [ParaView](https://www.paraview.org) and a CSV table.
An input is a plain text file:

```ini
[Kernels]
  [conduction]
    type = ADMatDiffusion
    variable = T
    diffusivity = k
  []
[]

[Materials]
  [k] # conductivity falls with temperature
    type = ADParsedMaterial
    property_name = k
    coupled_variables = T
    expression = '20+30*exp(-(T-300)/400)'
  []
[]
```

### Use it in a window or in the browser

<img src="gui/assets/logo.svg" alt="Logo of the workbench: a moose of finite elements" width="112" align="right">

The workbench shows an input as a tree of blocks with the documentation of every parameter, checks it
while you type, runs it, and draws fields, curves and studies. One Rust code base on
[GPUI](https://gpui.rs) serves the desktop and the browser.

![The workbench with examples/hot_corner.i](docs/gui/workbench.png)

```bash
cd gui && cargo run --release -p mrs-gui -- ../examples/heat_block.i
```

[Guide](docs/gui/GUIDE.md) · [specification](docs/gui/SPECS.md) · [state and plan](docs/gui/ROADMAP.md)

## What we can prove today

Measured on 22 to 24 December 2026 on one desktop machine (Intel Core i3-8100, 4 cores, macOS) with the code
of this repository at that date. Each line names the command that repeats it.

| Claim | Evidence |
|---|---|
| Reads the MOOSE input language | 10,102 of the 10,106 inputs in the MOOSE repository parse and round-trip; the other 4 are invalid on purpose. `cargo xtask corpus roundtrip` |
| Passes MOOSE's own tests | **2,728 tests pass unchanged** in forty-five framework directories and the heat transfer module, 37 fail for listed reasons, 1,477 stop with "not ported" and 596 are skipped. `scripts/sweep.sh`, [full table](docs/PARITY.md) |
| Builds the same equations | 363 of 373 first linear systems agree with MOOSE entry by entry to 1e-12 of the size of their summands; the other 10 are [explained](docs/ROADMAP.md). `cargo xtask parity system` |
| Agrees with the original program | In five directories (kernels, boundary and initial conditions, functions, postprocessors), MOOSE built on the same machine passes every test that moose-rs passes. Over 118 file comparisons among them, the largest relative difference to the reference files is 7e-8 for both programs |
| Is fast | A residual with its Jacobian takes 2.4 to 9.7 times less processor time than in MOOSE on six element types, one thread. `cargo xtask bench`, [method and limits](docs/BENCHMARK.md) |
| Knows MOOSE's parameters | 816 ported classes, 13,141 parameters compared with MOOSE: no contradicting default. `cargo xtask parity schema` |
| Converges as theory predicts | Eleven element types reach their theoretical order in both norms. `cargo test --release -p mrs-actions` |
| Has exact Jacobians | Checked against differences of the residual, and by MOOSE's Jacobian tests |
| Does not depend on the thread count | Bitwise equal results on 1, 2, 3 and 7 threads |
| Does not depend on the number of processes | Three cases give the same output files, byte for byte, with 1, 2 and 3 processes that share the assembly. The exchange through MPI itself is not yet run, see [limits](docs/PARALLEL.md) |
| Can be watched and stopped | A run reports steps, residuals and postprocessor values as events and takes `stop` and `checkpoint`; `moose-rs tui -i FILE` shows them in the terminal. [Protocol](docs/PANEL.md) |
| Goes on after an interruption | A run stopped half way and recovered from its checkpoint ends with the same bits as one without a break, for three time integrators. `cargo test --release -p mrs-actions recovered` |
| Survives bad input | The parsers for inputs, expressions, Exodus files, checkpoints and STL files are fuzzed. `unsafe` code exists in one file, the assembly scatter, and in the optional PETSc interface |

**What we do not claim.** The speed comparison covers one equation on small meshes with one thread of one
machine. moose-rs runs on one machine, on CPUs, and covers a small
part of MOOSE: the gates of Phases 2 and 3 are not met yet ([roadmap](docs/ROADMAP.md)). It is research software, not a medical device or a certified engineering tool.

### What works now

Steady and transient problems in one, two and three dimensions; coupled nonlinear variables;
vector, array and scalar variables; constraints with multipliers; periodic boundaries;
Lagrange elements of first and second order; lines and surfaces inside a 3D mesh; fifteen implicit and explicit
time integrators; adaptive time steps; materials with memory; heat conduction, convection,
radiation to the surroundings and Joule heating; generated
and Exodus meshes; parsed functions and materials; auxiliary variables; postprocessors; Exodus,
CSV and JSON output; checkpoints, recovery and restart; coupled applications (MultiApps) with transfers; mesh
adaptivity; mortar constraints. `moose-rs --json` prints every ported class with its parameters.

## How it works

```mermaid
flowchart LR
  I[MOOSE input file] --> P[Parser and<br/>parameter checks]
  P --> O[Kernels, materials,<br/>boundary conditions]
  O --> A[Coloured parallel assembly<br/>with automatic differentiation]
  A --> N[Newton and<br/>time stepping]
  N --> R[Exodus, CSV]
  M[Mesh and finite elements] --> A
  T[MOOSE's own tests] -. judge .-> R
```

* **One formula per physics.** A kernel is a few lines of arithmetic at a point. The same source
  gives the residual, the exact Jacobian and, in Phase 4, the GPU version.
* **No locks in the hot loop.** Elements are coloured so that neighbours are never assembled
  together. That is what makes results repeatable.
* **Small crates.** 22 crates, each depending only on lower layers. All but the assembly and the PETSc interface forbid
  `unsafe` code.

The design and its reasons are in [SPECS.md](SPECS.md).

## Where it is going

| Phase | You get | State |
|---|---|---|
| 0–1 | Input language, test runner, CPU solver | **Done** |
| 2 | Most framework features on one machine, PETSc solvers, heat transfer module | In progress |
| 3 | Coupled multi-app simulations, adaptivity, terminal panel, several processes, web panel | In progress |
| 4 | GPUs from the same source | Planned |
| 5 | Solid mechanics, phase field, electromagnetics; tissue heating and skin transport models | Planned |
| 6–7 | FEniCSx forms, openCFS coupling, learned materials with error bars, agent server | Planned |
| 8 | Flow, porous media, statistics: version 1.0 | Planned |

Gates, work packages and open items: [docs/ROADMAP.md](docs/ROADMAP.md).

## Build with us

* **Engineers and researchers:** run your own MOOSE input. If it stops with *not ported*, open an
  issue with the message; demand decides the order of work.
* **Contributors:** read [CLAUDE.md](CLAUDE.md), the working rules for people and agents alike.
  `scripts/check.sh` must pass. With Claude Code, `/port` takes the next unit from the planner.
* **Industry partners:** moose-rs is built by the Gaussian R&D Team at
  [Gaussian.id](https://gaussian.id).

## Licence and credit

LGPL-2.1, like MOOSE. moose-rs is a derivative work of MOOSE and libMesh; their notices are in
[COPYRIGHT](COPYRIGHT) and the exact upstream commits in [PORTING.toml](PORTING.toml). It is an
independent project and is not affiliated with or endorsed by Idaho National Laboratory, Battelle
Energy Alliance or the MOOSE team.

<p align="center"><img src="docs/assets/hero.svg" alt="moose-rs by Gaussian.id: multiphysics simulation, rebuilt in Rust" width="100%"></p>

<p align="center">
  <a href="https://github.com/rismanmattotorang/moose-rs/actions/workflows/ci.yml"><img src="https://github.com/rismanmattotorang/moose-rs/actions/workflows/ci.yml/badge.svg" alt="CI status"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/licence-LGPL--2.1-0a7564" alt="Licence LGPL-2.1"></a>
  <img src="https://img.shields.io/badge/Rust-2024-0a7564" alt="Rust edition 2024">
  <img src="https://img.shields.io/badge/stage-research%20software-4a5fc1" alt="Research software">
</p>

<p align="center">
<a href="https://rismanmattotorang.github.io/moose-rs/"><b>Website</b></a> &nbsp;·&nbsp;
<a href="#run-it-in-two-minutes"><b>Get started</b></a> &nbsp;·&nbsp;
<a href="#what-we-can-prove-today"><b>Evidence</b></a> &nbsp;·&nbsp;
<a href="#how-it-works"><b>Technology</b></a> &nbsp;·&nbsp;
<a href="#from-molecule-to-report"><b>Pipelines</b></a> &nbsp;·&nbsp;
<a href="site/paper/moose-rs.pdf"><b>Technical paper</b></a> &nbsp;·&nbsp;
<a href="#build-with-us"><b>Work with us</b></a>
</p>

<br>

<h2 align="center">Physics engines should be as easy to ship as any other software</h2>

<p align="center">
Heat, stress, flow, diffusion and electromagnetics decide whether a battery, an implant or a coating works.<br>
<a href="https://mooseframework.inl.gov">MOOSE</a>, built at Idaho National Laboratory, is a leading open engine for solving them together, with a C++ stack that takes hours to build and an expert to extend.<br>
<b>moose-rs brings that physics to Rust:</b> the same input files, the same object names, judged by the same tests.
</p>

<br>

<table>
<tr>
<td width="25%" align="center" valign="top"><h3>3,287</h3>MOOSE tests passing unchanged</td>
<td width="25%" align="center" valign="top"><h3>363 / 373</h3>first linear systems equal to MOOSE within 1e-12</td>
<td width="25%" align="center" valign="top"><h3>2.4–9.7×</h3>faster assembly on one diffusion benchmark, one thread</td>
<td width="25%" align="center" valign="top"><h3>1 binary</h3>no MPI, PETSc or C++ libraries required</td>
</tr>
</table>

<p align="center"><sub>Scope and commands for every number: <a href="#what-we-can-prove-today">What we can prove today</a>.</sub></p>

<p align="center"><a href="site/video/moose-rs-intro.mp4"><img src="site/video/poster.jpg" alt="Introduction video, 75 seconds, English narration" width="70%"></a><br><sub>▶ 75-second introduction with narration (<a href="site/video/moose-rs-intro.mp4">mp4</a>)</sub></p>

## Why teams choose it

<table>
<tr>
<td width="33%" valign="top"><h3>Correct by comparison</h3>Ported objects are judged by MOOSE's own test files: same inputs, same reference results, same tolerances.</td>
<td width="33%" valign="top"><h3>Exact derivatives</h3>Write the physics as a formula. Automatic differentiation supplies the Jacobian that Newton's method needs.</td>
<td width="33%" valign="top"><h3>Repeatable to the bit</h3>The same results on 1, 2, 3 or 7 threads, which keeps regression tests and audits simple.</td>
</tr>
<tr>
<td valign="top"><h3>Honest about limits</h3>A feature that is not ported stops the run and says so by name. Nothing is silently substituted.</td>
<td valign="top"><h3>Simple to deploy</h3>One Rust binary. Errors point at the line of the input that caused them.</td>
<td valign="top"><h3>Built with AI agents</h3>One agent ports, a second tries to prove it wrong, and the upstream tests decide.</td>
</tr>
</table>

![Temperature of a plate while a heat source runs once around it](docs/assets/moving-source.png)

<p align="center"><sub>Solved by moose-rs: a heat source circles a plate whose conductivity falls with temperature.
80 × 80 elements, 100 implicit time steps. Input: <a href="examples/moving_source.i">examples/moving_source.i</a></sub></p>

## One platform, from the equation to the report

<table>
<tr>
<td width="25%" valign="top"><h3>Solve</h3>MOOSE input files, 840 registered classes, heat transfer, diffusion, coupled applications, adaptivity, mortar constraints.</td>
<td width="25%" valign="top"><h3>Watch</h3>A workbench for desktop and browser, a terminal panel, a service with a Rust client and a Python package.</td>
<td width="25%" valign="top"><h3>Model</h3>Tissue heating and skin transport, with intervals and provenance in place of single numbers.</td>
<td width="25%" valign="top"><h3>Report</h3>Pipelines from a molecule or a tissue to an HTML report, and a Blender bridge to prepare the geometry.</td>
</tr>
</table>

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

## Drive it from anywhere

```bash
moose-rs serve --dir runs          # loopback service: token, run queue, event stream, audit log
```

```python
import moose_rs                    # pure Python, no dependencies

with moose_rs.Service.start(".") as service:
    run = service.run("examples/heat_block.i")
    for event in run.events():     # steps, residuals, postprocessor values as they happen
        if event["kind"] == "step":
            print(event["step"], event["time"])
    print(run.csv("heat_block_out.csv")["T_max"][-1])
```

The same interface is available from Rust (`mrs-sdk`) and as plain HTTP with server-sent events. A run can also name
`--engine upstream` to hand a problem that is not ported yet to an unmodified MOOSE build, in the same place and with the
same events; the choice is always explicit. [Service guide](docs/SERVICE.md) · [terminal panel](docs/PANEL.md)

## A workbench for desktop and browser

<img src="gui/assets/logo.svg" alt="Logo of the workbench: a moose of finite elements" width="112" align="right">

The workbench shows an input as a tree of blocks with the documentation of every parameter, checks it
while you type, runs it, and draws fields, curves and studies. One Rust code base on
[GPUI](https://gpui.rs) serves the desktop and the browser.

![The workbench with examples/hot_corner.i](docs/gui/workbench.png)

```bash
cd gui && cargo run --release -p mrs-gui -- ../examples/heat_block.i
```

[Guide](docs/gui/GUIDE.md) · [specification](docs/gui/SPECS.md)

## From molecule to report

Two sample pipelines run the whole path with the real solver: a description of the problem goes in, an HTML report comes out.
[Pipelines guide](pipelines/README.md)

| | Skin permeation of a cosmetic active | Laser heating of liver tissue |
|---|---|---|
| Input | A molecule as SMILES (caffeine by default) | Power density, 3, 5 and 8 W/cm² |
| Model | RDKit descriptors → Potts–Guy permeability **interval** → layered diffusion with partition jumps | Pennes bioheat equation with perfusion, Beer–Lambert source, Arrhenius damage, CEM43 dose |
| Result | 78.7 % of the dose absorbed in 24 h, range **28.1–99.5 %** across the interval; mass balance closes to 2e-5 | Peak 53.5, 72.5 and 100.7 °C; damaged area 0, 26.5 and 76 mm² |
| Report | [Open the sample](site/reports/skin-permeation-caffeine.html) | [Open the sample](site/reports/tissue-heating-liver.html) |

<p align="center"><img src="docs/assets/pipeline-skin-0.png" width="49%" alt="Dose across the skin layers as time passes"> <img src="docs/assets/pipeline-heat-0.png" width="49%" alt="Temperature field around the laser spot"></p>

The models are textbook models with literature parameters. They are **not validated against measurements**, and the 100 °C
case is flagged in its report because CEM43 has no meaning above the boiling point. moose-rs is not a medical device.

## Prepare cases in Blender

A Blender 4.5 extension marks surfaces as regions, assigns materials and boundary conditions, meshes with Gmsh, runs moose-rs
and brings the temperature back as a coloured object. Its 62 library tests and 38 checks in a headless Blender pass; the
interface temperature of a two-material bar is exact to nine digits. [Guide](blender/README.md) · [specification](BlenderAI.md)

![A steel and ceramic bar, solved, shown in Blender](docs/assets/blender-heat.png)

## What it does not do yet

Solid mechanics (0 of 439 classes), phase field (0 of 271), Navier–Stokes (0 of 408) and porous flow (0 of 188) are not ported, and a
run that asks for them stops with a message that names the object. 814 of the 4,213 classes of a registered MOOSE application
are ported (19 %). The full list per module is generated: [docs/MODULES.md](docs/MODULES.md).

## What we can prove today

Measured on 22 to 25 December 2026 on one desktop machine (Intel Core i3-8100, 4 cores, macOS) with the code
of this repository at that date. Each line names the command that repeats it.

| Claim | Evidence |
|---|---|
| Reads the MOOSE input language | 10,102 of the 10,106 inputs in the MOOSE repository parse and round-trip; the other 4 are invalid on purpose. `cargo xtask corpus roundtrip` |
| Passes MOOSE's own tests | **3,287 tests pass unchanged** in fifty framework and module directories, 43 fail for listed reasons, 1,533 stop with "not ported" and 684 are skipped (measured 25 December). `scripts/sweep.sh`, [full table](docs/PARITY.md) |
| Builds the same equations | 363 of 373 first linear systems agree with MOOSE entry by entry to 1e-12 of the size of their summands; the other 10 are [explained](docs/ROADMAP.md). `cargo xtask parity system` |
| Agrees with the original program | In five directories (kernels, boundary and initial conditions, functions, postprocessors), MOOSE built on the same machine passes every test that moose-rs passes. Over 118 file comparisons among them, the largest relative difference to the reference files is 7e-8 for both programs |
| Is fast | A residual with its Jacobian takes 2.4 to 9.7 times less processor time than in MOOSE on six element types, one thread. `cargo xtask bench`, [method and limits](docs/BENCHMARK.md) |
| Knows MOOSE's parameters | 816 ported classes (840 with the 24 new domain classes), 13,141 parameters compared with MOOSE: no contradicting default. `cargo xtask parity schema` |
| Converges as theory predicts | Eleven element types reach their theoretical order in both norms. `cargo test --release -p mrs-actions` |
| Has exact Jacobians | Checked against differences of the residual, and by MOOSE's Jacobian tests |
| Does not depend on the thread count | Bitwise equal results on 1, 2, 3 and 7 threads |
| Does not depend on the number of processes | Three cases give the same output files, byte for byte, with 1, 2 and 3 processes that share the assembly. The exchange through MPI itself is not yet run, see [limits](docs/PARALLEL.md) |
| Can be watched and stopped | A run reports steps, residuals and postprocessor values as events and takes `stop` and `checkpoint`; `moose-rs tui -i FILE` shows them in the terminal, and `moose-rs serve` offers them to other programs. [Protocol](docs/PANEL.md) |
| Goes on after an interruption | A run stopped half way and recovered from its checkpoint ends with the same bits as one without a break, for three time integrators. `cargo test --release -p mrs-actions recovered` |
| Survives bad input | The parsers for inputs, expressions, Exodus files, checkpoints and STL files are fuzzed. `unsafe` code exists in one file, the assembly scatter, and in the optional PETSc interface |

**What we do not claim.** The speed comparison covers one equation on small meshes with one thread of one
machine. moose-rs runs on one machine, on CPUs, and covers a small
part of MOOSE: the acceptance gates of the specification for restart, adaptivity and parallel runs are not met yet ([status](docs/ROADMAP.md)). It is research software, not a medical device or a certified engineering tool.

### Speed

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/assets/benchmark-dark.svg">
  <img alt="Bar chart: assembly is 2.4 to 9.7 times faster than MOOSE on six element types" src="docs/assets/benchmark-light.svg" width="100%">
</picture>

The chart covers one diffusion equation on small meshes, one thread and one machine. It says nothing yet about mechanics,
many cores or clusters. [Method and limits](docs/BENCHMARK.md).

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

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/assets/architecture-dark.svg">
  <img alt="Pipeline from input file through set-up, assembly and solve to results, checked against MOOSE" src="docs/assets/architecture-light.svg" width="100%">
</picture>

* **One formula per physics.** A kernel is a few lines of arithmetic at a point. The same source gives the residual and
  the exact Jacobian; GPU kernels from that source are the next engineering step.
* **No locks in the hot loop.** Elements are coloured so that neighbours are never assembled together.
* **Small crates.** 22 crates, each depending only on its own or a lower layer. All but the assembly and the PETSc
  interface forbid `unsafe` code.

The design and its reasons are in [SPECS.md](SPECS.md) and the [technical paper](site/paper/moose-rs.pdf).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/assets/porting-loop-dark.svg">
  <img alt="Porting loop: plan, port, review, judge, then the next unit" src="docs/assets/porting-loop-light.svg" width="100%">
</picture>

## Research directions

What the first release opens up, for healthcare and for cosmetic science. None of it exists yet.

| Healthcare | Cosmetic science |
|---|---|
| Patient-specific thermal therapy with perfusion that changes with damage | Stratum corneum as bricks and mortar; hair follicles and sweat ducts as shunts |
| Validation of ablation models against phantom and ex-vivo data | Film drying with moving surfaces; emulsions and rheology by phase field |
| Cryotherapy and hyperthermia planning with intervals on every parameter | Learned permeabilities accepted only with an interval and a residual certificate |
| Focused ultrasound and radio-frequency coupling through openCFS | Batch safety assessment: exposure distributions, not single values |

Details and open questions: [technical paper](site/paper/moose-rs.pdf), section VIII-B onward.

## Build with us

<table>
<tr>
<td width="33%" valign="top"><h3>Engineers and researchers</h3>Run your own MOOSE input. If it stops with <i>not ported</i>, <a href="https://github.com/rismanmattotorang/moose-rs/issues">open an issue</a> with the message; demand decides the order of work.</td>
<td width="33%" valign="top"><h3>Contributors</h3>Read <a href="CLAUDE.md">CLAUDE.md</a>, the working rules for people and agents. <code>scripts/check.sh</code> must pass. With Claude Code, <code>/port</code> takes the next unit.</td>
<td width="33%" valign="top"><h3>Industry partners</h3>moose-rs is built by the Gaussian R&amp;D Team at <a href="https://gaussian.id">Gaussian.id</a>.</td>
</tr>
</table>

## Licence and credit

LGPL-2.1, like MOOSE. moose-rs is a derivative work of MOOSE and libMesh; their notices are in
[COPYRIGHT](COPYRIGHT) and the exact upstream commits in [PORTING.toml](PORTING.toml). It is an
independent project and is not affiliated with or endorsed by Idaho National Laboratory, Battelle
Energy Alliance or the MOOSE team.

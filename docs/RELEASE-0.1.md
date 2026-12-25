# Release 0.1 (MVP): revised brief and plan

25 December 2026. This file is the brief of 25 December, rewritten against the measured state of
the repository, followed by the plan that executes it. `SPECS.md` stays normative;
`docs/ROADMAP.md` keeps the gates. Where this file and the first brief differ, the reason is given.

## 1. Where the project stands (measured, `docs/ROADMAP.md` v1.3)

| Area of the brief | State on 24 December 2026 |
|---|---|
| Foundation: input language, exact derivatives, test runner | Done (G0, G1a) |
| Numerics and files: meshes, elements, matrices, formats | Done for the closed Lagrange set, 76 mesh generators, Exodus, CSV, checkpoints; open: third-order elements, XDA, meshing from outlines |
| Engine | Done on one machine; PETSc optional for one process; field split open |
| Framework breadth | 2,728 of 4,242 upstream tests pass (64 %); gate G2 asks for 95 % |
| Heat transfer module | 163 of 265 pass (62 %); gate asks for 90 % |
| Coupling and lifecycle | multiapps 92 %, transfers 94 %, restart 86 %, mesh/adapt 86 %; MPI exchange not run; no service for several runs |
| Clients | Terminal panel and GPUI workbench (desktop, browser) exist; no SDK, no Python binding, no run registry |
| Devices, domain physics, lanes, models, agents, finite volumes, flow, porous media, statistics | Not started (Phases 4 to 8) |
| Blender, sample pipelines | Not started; `BlenderAI.md` is a draft written for MOOSE on Linux with Gmsh |

## 2. What the first brief asked that had to change

1. **"Complete all physics modules."** The modules of MOOSE are about 600,000 lines of C++. They
   cannot all be ported and verified in one release, and invariant 12 forbids shipping something
   that only resembles an object. Release 0.1 therefore ships (a) every class that passes its
   upstream specs, (b) a generated gap list per module (`docs/MODULES.md`) that is the technical
   specification of what is missing, in planner order, and (c) the route of item 2 for the rest.
2. **"Reuse the core MOOSE C++."** Decisions D12 and section 5 of `SPECS.md` already keep C and
   C++ where it earns its place: PETSc behind `mrs-petsc-sys`, and unmodified MOOSE as the oracle.
   A second C++ link (libMesh, MOOSE itself) inside the solver process would bring an hours-long
   build to every user and memory unsafety into the process. Release 0.1 reuses the C++ core in
   two ways that are safe: PETSc through the audited FFI crate, and an **upstream engine**
   (decision D21): `moose-rs run --engine upstream` starts a MOOSE executable that the user has
   built as a child process, with the same events, commands and result files as a native run.
   It is chosen explicitly, never silently; the default for an unported object stays the structured
   error, which now names this option. Isolation by process is what makes the boundary safe.
3. **"cmx command."** No such command exists in the repository. It is read as the control plane
   (`mrs-control`) and the `moose-rs` command that all clients connect to.
4. **"Outperform Palantir / world-class / superior."** Kept as the measure of design quality, not
   as a claim. No page, README or paper states a comparison that was not measured (CLAUDE.md,
   *Prohibited*). The commercial benchmark for the workbench stays COMSOL Multiphysics, for the
   site the product pages of Palantir.
5. **"GPU kernels, tested later."** Kernels are generated from the same object source and checked
   on the CPU launcher bit for bit; no device throughput is reported until it is measured.
6. **Smiley Core and API keys.** `vendors/smiley` is private and is not sent anywhere. Keys are
   read from the environment by the user's process; they are never stored, logged or typed by an
   agent.
7. **"Once all passed green."** Green means: `scripts/check.sh`, `gui/scripts/check.sh` and
   `scripts/sweep.sh` pass, the last one against the listed exceptions. It does not mean that
   gates G2 to G8 are met; their measured values are printed as they are.

## 3. The revised brief

> Release moose-rs 0.1 as an MVP that is honest about its extent and excellent inside it.
>
> **Keep the method.** MOOSE is the oracle; port order comes from `cargo xtask plan`; every number
> is measured in the change that states it; an unported object is a structured error.
>
> **R1 Framework and lifecycle.** Raise the pass rates of G2 and G3 by planner bundles, restart
> and mesh adaptivity first; add `multiapps`, `transfers`, `adaptivity` and `mortar` to the sweep.
>
> **R2 Command and control.** One service in `mrs-control` with a registry and queue of runs over
> HTTP and WebSocket on the loopback address; a Rust SDK (`mrs-sdk`) and a Python package
> (`moose_rs`) on top of it; the upstream engine of D21. Then the three clients on that service:
> terminal panel, desktop and browser workbench, each reviewed against COMSOL as a UI/UX engineer
> would: guided set-up from a physics and a mesh, runs and queue, arrows and streamlines, kept
> preferences, reports, keyboard first, empty and error states, light and dark.
>
> **R3 Modules.** Generate `docs/MODULES.md`: for each MOOSE module the registered classes, the
> ported ones, the specs unlocked per missing class. Port the first bundles of solid mechanics,
> phase field, electromagnetics, and of finite volumes, flow, porous flow and statistics, in that
> order, as far as the specs pass.
>
> **R4 Domain physics.** `mrs-mod-biophysics` (Pennes bioheat, Arrhenius thermal damage, optical
> source) and `mrs-mod-cosmetics` (diffusion through layered skin with partition, drying film),
> each object with its equation, units and a verification case against an analytic solution.
>
> **R5 Devices.** The device dialect of the kernels compiled by one launcher interface for CPU and
> GPU; the CPU launcher reproduces the host path bit for bit. Device runs on NVIDIA and AMD later.
>
> **R6 Lanes, models, agents.** `mrs-fm`: properties with interval and provenance, back ends for a
> local Smiley Core and for hosted models by API key; `mrs-agent`: an MCP server with budgets,
> scoped file access and an audit log. Imported FFCx forms and openCFS coupling are specified and
> started only where their tools are installed.
>
> **R7 Blender.** Revise `BlenderAI.md` for moose-rs on macOS: the solver is moose-rs, the
> volume mesh comes from its own generators where they suffice and from Gmsh otherwise, the
> assistant uses `mrs-agent`. Implement the case library, the extension and the result import, and
> validate with the acceptance tests of the draft in Blender run without a window.
>
> **R8 Sample pipelines.** From published work in healthcare and cosmetics, build two pipelines
> that start at a molecule or a device, build its surroundings, add the simulation settings, run,
> and write a report with figures: skin permeation of an active ingredient, and heating of
> perfused tissue. Each report states its sources, its uncertainty and that it is not clinical
> evidence.
>
> **R9 Release.** Final sweep; new screenshots; README as the landing page; the paper without the
> roadmap, with the current capabilities and proposed research for contributors, author *Gaussian
> R&D Team*; the website likewise, with research directions for healthcare and beauty; a narrated
> introduction video. Commit and push to `main`. Then remove the vendored sources that nothing
> uses, and `cargo clean`.

## 4. Order and gates of the release

| Phase | Closed by |
|---|---|
| R0 Baseline | `scripts/check.sh` and the sweep reproduce the numbers of 24 December |
| R1 | Sweep with the four new directories; pass rates printed in `docs/PARITY.md` |
| R2 | SDK and Python tests against a running service; workbench and panel tests in a window and a terminal |
| R3 | `docs/MODULES.md` generated; each ported bundle passes its specs |
| R4 | Verification cases with the convergence order of theory |
| R5 | Bit-for-bit equality of host path and CPU launcher |
| R6 | Agent tests A1 to A5 of `SPECS.md` 12.5 as far as they apply; interval tests of `mrs-fm` |
| R7 | Acceptance tests 1 to 6 of `BlenderAI.md` |
| R8 | Two reports generated by one command each |
| R9 | All checks green; pushed |

Phases with different crates run at the same time. Each phase is committed when its gate is met;
what a phase leaves open is written into `docs/ROADMAP.md` in the same commit.

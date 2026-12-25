# Blender and moose-rs: specification of the modelling bridge

Gaussian R&D Team · 25 December 2026 · version 0.2 (replaces the draft of 25 December, which was
written for the original MOOSE on Linux or WSL; what changed is in section 12)

The implementation of this specification is in [`blender/`](blender/); how to install and run it is
in [`blender/README.md`](blender/README.md). Numbers in section 10 were measured with the commands
printed there.

## 1. What this is

Blender models surfaces; moose-rs solves on volume meshes with named regions and boundaries. The
bridge turns a tagged Blender scene into a mesh, a case and a moose-rs input, runs the solver as a
separate process, and brings the field back onto the geometry. An assistant (a language model) may
drive the same steps, but only through typed tools with confirmations.

**Scope of version 1.** Steady and transient heat conduction in three dimensions, several materials
with conformal interfaces, tetrahedral meshes of first order, local runs on macOS. Linear
elasticity and thermal expansion are **declared and refused**: moose-rs has not ported the solid
mechanics classes yet (`docs/MODULES.md`), and the case schema names them as not available rather
than writing an input that cannot run. Out of scope: flow, contact, large deformation, phase field,
reactor physics, remote clusters.

## 2. What moose-rs itself can do, measured

Before choosing a mesher, the mesh generators of moose-rs were read and tried
(`crates/mrs-mesh`, `docs/ROADMAP.md` 2.4; 76 generators are ported).

| Question | Answer |
|---|---|
| Which mesh files does `FileMeshGenerator` read? | Exodus II (`.e`) and the meshes written by moose-rs itself. Gmsh `.msh` is **not** read by this build |
| Can it mesh the inside of a closed surface with tetrahedra? | No. `SideSetsFromSTL`-style generators read a surface and `BlockInsideSurface`-style ones mark elements of an **existing** volume mesh inside it; neither creates tetrahedra from a surface |
| Can it refine and transform meshes? | Yes, and it writes Exodus |

So the volume mesh comes from **Gmsh** (python package `gmsh`, GPL-2.0-or-later), run as its own
process, and the result is written as **Exodus** by this project's own writer, because that is what
the solver reads. No NetCDF or HDF5 library is needed: `moosecase/netcdf3.py` writes and reads the
classic NetCDF-3 form that Exodus uses, in about 300 lines.

## 3. Architecture

```mermaid
flowchart LR
  U[User in Blender] --> B[Extension moose_bridge GPL]
  A[Assistant] --> T[Typed tools with confirmation]
  T --> C
  B --> C[Library moosecase MIT, no bpy]
  C --> P[Patch file and case.json]
  P --> G[Mesher process: Gmsh]
  G --> M[mesh.e Exodus]
  C --> I[input.i]
  M --> R[moose-rs]
  I --> R
  R --> X[Exodus and CSV]
  X --> C
  C --> B
```

| Part | Responsibility | Licence |
|---|---|---|
| `moose_bridge` (Blender extension) | Panels, tagging, validation, job control, result import | GPL-3.0-or-later (it imports `bpy`) |
| `moosecase` (library, no Blender) | Case schema, input writer, surface complex, mesher process, runner, Exodus, colour maps | MIT: compatible with the GPL extension above it and with the LGPL-2.1 crates beside it |
| Mesher process | Gmsh through its Python package | GPL-2.0-or-later, a separate program, spoken to through files only |
| `moose-rs` | Solver, started as a child process | LGPL-2.1 |

Nothing is copied between the licences: the extension calls the library, the library starts
processes. Gmsh is never linked, and the solver crates never import either.

**Why processes.** A crash of the mesher or the solver cannot take down the modeller, and the
licence boundaries stay where the files are.

## 4. Geometry and tagging

| Tag | In Blender | In moose-rs |
|---|---|---|
| Material region | one closed mesh object | a block (subdomain) with the object's name |
| Boundary | a named face selection, stored as a face attribute | a sideset |
| Interface | faces that two regions share | an internal sideset, named `a__b` |
| Mesh size | per object or per boundary | a Gmsh size field |

**Export.** The evaluated geometry is copied, transforms are applied, units are converted to
metres, and everything is triangulated; the original scene is never changed. The regions are merged
into **one surface complex**, so that both sides of an interface use the very same vertices and
triangles. The complex is checked: every region closed and orientable, consistent normals, no
degenerate or duplicate triangles, no region intersecting another except on shared faces. Failures
name the object and the triangles, and the export stops.

The patches of the complex go to the mesher with their names (an `.npz` file plus `case.json`);
Gmsh builds discrete surfaces, surface loops and volumes, keeps the given triangles as they are and
fills only the volumes, so that every tagged face survives exactly. Each volume and each named
surface gets a physical group, and the mesh is written as Exodus with blocks and sidesets.

**Quality.** The mesher reports the number of elements and the shape measure of the worst
tetrahedra; a mesh with inverted or zero-volume elements is refused, a poor one warns. A refinement
study with three sizes is offered and reports how the chosen result changes.

Sharp features of CAD parts are smoothed by triangulation; for those, meshing the original STEP
file in Gmsh is better than passing it through Blender. The specification says so where the user
chooses.

## 5. Case and input

The case is JSON with a version, validated against a schema before anything runs
(`moosecase/case.py`). It names the physics, the mesh size and order, the materials by block, the
boundary conditions by sideset, the heat sources, the time stepping and the probes.

The input writer refuses to write a class that the solver has not registered: it reads
`moose-rs --json` and compares. So a case that asks for elasticity fails with "the solver has not
registered `ADStressDivergenceTensors`" instead of producing an input that dies later. The written
input is shown before a run and is never overwritten after the user edited it without asking
(`runner.input_was_edited`).

Every run keeps its own folder: case, patch file, mesh, input, log, events, result files, the
version of the solver and the SHA-256 of the input.

## 6. Results in Blender

| From the solver | In Blender |
|---|---|
| Nodal temperature | colour attribute on the surface, with a legend and the range as numbers |
| Time steps | frames mapped to physical time |
| Probes (CSV) | a table and a simple plot in the panel |

Values shown to the user come from the solver's files, never from pixels. Second-order meshes are
drawn at their corner nodes in version 1.

## 7. The assistant

The assistant never writes Python, never runs a shell command and never touches a path outside the
project folder. It acts through `moosecase/tools.py`: each tool is a typed function with a JSON
schema, validated before it runs, and a confirmation rule.

| Tool | What it does | Confirmation |
|---|---|---|
| `inspect_scene` | objects, sizes, tags | no |
| `check_geometry` | report defects | no |
| `tag_region`, `tag_boundary` | assign names | yes |
| `set_case` | materials, conditions, mesh size | yes, with a difference |
| `build_mesh` | run the mesher within limits | no |
| `validate_input` | check the input | no |
| `run_solve` | start the solver | always |
| `diagnose` | explain a log | no |
| `import_results` | load a field | no |

The approver is supplied by the application (a dialog in Blender, a question in a terminal) and is
not reachable through the arguments, so a model cannot approve its own call; without an approver
every such call is refused. Every changing call is appended to `audit.jsonl`. `TOOLS` carries the
schemas in the shape an MCP server can serve, so `mrs-agent` (`SPECS.md` section 8) can expose them
unchanged when it exists.

**Hybrid AI.** Two back ends are foreseen, neither of them required: a **local** model (Smiley
Core, a private repository: nothing of it is read, copied or sent anywhere by this project) and a
**hosted** model, whose key the user's own process holds in an environment variable. Keys are never
written into the `.blend` file, the case, the run folder or a log, and never passed to a tool. What
a hosted model receives is stated to the user before the first call: object names, tags, case
values and excerpts of logs — never mesh coordinates, result files or the key of another service.

**Data, not instructions.** File contents, object names, logs and model answers are data. A model
answer is parsed against the tool schema; it cannot name a path, a class or a command that the
schema does not allow.

**Not proof.** A passing input check says nothing about the physics. Results stay marked
*unvalidated* until a benchmark or a refinement study passes.

## 8. Material values

A material value carries a source. Values proposed by a model are refused unless they come with a
named source or the user approves them explicitly, as in invariant 10 of `CLAUDE.md`: a learned
quantity is never trusted without a certificate.

## 9. What was built

* `blender/moosecase/` — case schema and validation, units, surface complex, mesher process, Exodus
  reader and writer over an own NetCDF-3 implementation, input writer, runner, colour maps, tools.
* `blender/moose_bridge/` — the extension: panels for regions, boundaries, case and run; validation
  with the offending geometry selected; export, mesh, solve and import as operators.
* `blender/tests/` — tests of the library without Blender, and acceptance tests inside Blender
  without a window.
* `blender/scripts/build_extension.py`, `blender/scripts/test_blender.sh`.

## 10. Validation

Measured on this machine (iMac, Intel Core i3-8100, macOS 15, Blender 4.5.18 LTS, Gmsh 5.0.0,
moose-rs built from the commit of this change). Commands:

```bash
cd blender && .venv/bin/python -m pytest tests -q      # library, no Blender
cd blender && sh scripts/test_blender.sh               # acceptance, inside Blender
```

The library: **62 tests pass** (case schema, units, surface complex, Exodus, input writer, runner,
tools, rejections). Inside Blender: **38 checks pass, none fails**. The ones that answer section 10
of the draft:

| Acceptance test | Measured |
|---|---|
| 1. Slab, linear profile | max \|T − exact\| = 4.47e-06 K over the imported surface (the attribute is single precision); heat flow 56.250000838 W against 56.25 W exactly |
| 2. Two materials, interface | temperature 392.307692308 K against 392.307692308 K exactly; flow through the interface 5.769230856 W against 5.769230769 W |
| 3. Cantilever | **not run**: the solver has no solid mechanics classes yet; the case schema refuses the physics instead of writing an input |
| 4. Boundary names and areas | side sets `hot`, `cold`, `top_a`, `front`, `steel_ceramic` all present; areas 1.999999985e-03, 1.999999985e-03, 5.999999955e-03, 7.999999642e-03 m² against 2e-03, 2e-03, 6e-03, 8e-03 m² |
| 5. Bad geometry refused | an open region, two overlapping regions, and two regions that touch without sharing faces are each refused with the place named; nothing is written |
| 6. Approval | the assistant's `tag_region` and `run_solve` are refused without an approver and nothing is started; an approved chain tags, meshes, solves and imports; an input edited by hand is not overwritten until the user ticks the box |

Meshes: 2,646 elements for the slab, 4,066 for the two materials, worst tetrahedron shape 0.19 and
0.18 of the regular one. Solve times 0.6 to 1.0 s. A transient case gives 11 steps whose mean
surface temperature rises, and the frames follow physical time.

**Where the last digits go.** Blender keeps vertex coordinates in single precision, so the areas
arrive with about 7.5e-9 of relative error before the solver sees them, and the flows through them
with about 1.5e-8. The tolerances of the acceptance tests are 1e-6 relative for those quantities
and say so; they are not the tolerances of the solver, which is exact on the interface temperature
to the digits printed above.

**Not validated:** nothing here is a benchmark against measurement. Results carry the mark
*unvalidated*; the word is in the run record, in the answer of the import tool and in the panel.

## 11. Risks and open items

| Risk | What is done about it |
|---|---|
| Poor volume meshes from artistic geometry | the complex is checked before meshing; the mesher refuses inverted elements and reports quality |
| Interfaces that do not share nodes | one surface complex, triangles kept by Gmsh |
| A case the solver cannot run | the writer compares with the registered classes and refuses |
| Licence conflict | extension GPL-3.0-or-later in its own folder with its own licence file; library MIT; Gmsh and the solver are separate processes |
| A model that proposes wrong physics | typed tools, confirmations, sources for material values, results marked unvalidated |

**Open:** second-order tetrahedra are meshed but drawn at corner nodes; elasticity and thermal
expansion wait for the solid mechanics module; no STEP route yet; Windows and Linux are untried;
`mrs-agent` does not exist yet, so the tools are only reachable from Python.

## 12. What changed against the draft of 25 December

| Draft | Now | Why |
|---|---|---|
| Solver: a user-built MOOSE on Linux or WSL | moose-rs on macOS; original MOOSE only through `--engine upstream` | the project's own solver; no hours-long C++ build for a modeller |
| Blender 5.2 LTS | Blender 4.5.18 LTS, the version installed here; manifest asks for 4.2 or newer | measured, not assumed |
| Mesh handed to MOOSE as Gmsh `.msh` 2.2 | Exodus, written here | this build of moose-rs does not read `.msh` (section 2) |
| Exodus read through VTK | own NetCDF-3 reader, ~300 lines | VTK is a large dependency for a format we also write |
| Assistant through MOOSEnger or a general Blender MCP server | typed tools in the project, ready for `mrs-agent` | a general server would remove the protection the draft itself asks for |
| Milestones in weeks | the state of section 9 and the measurements of section 10 | the work is done; a plan of weeks would say less than the results |
| "MOOSE lattice" questions open | out of scope for version 1 | nothing in this bridge depends on the answer |

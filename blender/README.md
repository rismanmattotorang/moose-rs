# The Blender bridge

Model in Blender, solve with moose-rs, see the field on the geometry. The specification is
[`BlenderAI.md`](../BlenderAI.md) in the repository root.

Two parts, with different licences, which never share code:

| Folder | What | Licence |
|---|---|---|
| `moosecase/` | the library: case, mesher, input writer, runner, Exodus, tools. No Blender |
| `moose_bridge/` | the Blender extension (it imports `bpy`) | GPL-3.0-or-later |
| `moosecase/` | — | MIT |

## Install on macOS

Blender 4.2 or newer; tested with 4.5.18 LTS at `/Applications/Blender.app`.

```bash
cd blender
uv venv .venv && uv pip install --python .venv/bin/python gmsh numpy pytest
cargo build --release -p mrs-cli          # from the repository root: the solver
python3 scripts/build_extension.py        # writes dist/moose_bridge-0.1.0.zip
```

Then in Blender: *Edit › Preferences › Get Extensions › Install from Disk*, choose the zip. In the
extension's preferences give the path to `moose-rs` (the build above) and to the interpreter of
`.venv`, which has Gmsh. The environment variables `MOOSE_RS` and `MOOSECASE_MESHER_PYTHON` are
used when they are set.

Gmsh is GPL-2.0-or-later and runs as its own program; it is not part of the extension and not
linked to anything here.

## Use

1. Give every region a closed mesh object; its name becomes the block.
2. In the *MOOSE* panel of the sidebar (press `N`), select faces and *Add boundary* with a name.
3. Set the physics, materials and boundary conditions; press *Validate*. Bad geometry selects the
   offending edges or faces.
4. *Export* writes the run folder; *Mesh* builds tetrahedra with Gmsh; *Solve* starts moose-rs.
5. *Import results* brings the field back as a colour attribute with a legend; a transient run
   becomes frames.

The run folder (`<project>/runs/<name>/`) keeps the case, the mesh, `input.i`, the log, the result
files, the version of the solver and the hash of the input. An `input.i` that you edited by hand is
not overwritten unless you tick the box.

## What it can and cannot do

Steady and transient heat conduction in three dimensions, several materials with conformal
interfaces, tetrahedra of first order. Elasticity and thermal expansion are refused with a reason:
the solver has not registered those classes yet. Fluid flow, contact and large deformation are out
of scope.

## Tests

```bash
.venv/bin/python -m pytest tests -q        # the library, without Blender
sh scripts/test_blender.sh                 # inside Blender, without a window
```

The second builds the extension, installs it into a temporary user directory (your Blender settings
are not touched), builds scenes by script, solves them and checks the results against analytic
values. Measured results are in section 10 of [`BlenderAI.md`](../BlenderAI.md). `KEEP=1` keeps the
temporary folder, whose path the script prints.

## The assistant's tools

`moosecase/tools.py` is a table of typed tools with JSON schemas and a confirmation rule each. The
host supplies an approver; without one, every tool that changes something is refused. No tool runs
Python, a shell command, or touches a path outside the project folder. Every changing call is
appended to `audit.jsonl`. An MCP server (`mrs-agent`) can serve the same table unchanged.

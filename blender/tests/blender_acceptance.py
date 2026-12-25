# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (c) 2026 Gaussian R&D Team
"""Acceptance tests inside Blender without a window (run by scripts/test_blender.sh):

    Blender -b --factory-startup --python tests/blender_acceptance.py -- WORKDIR

Builds scenes by script, tags them through the operators of the extension, exports, meshes
with Gmsh, solves with moose-rs and imports the result. Prints one line per check and exits
with 1 if any failed.
"""
import json
import os
import sys
import traceback
from pathlib import Path

import bpy
import numpy as np

WORK = Path(sys.argv[sys.argv.index("--") + 1])
MODULE = "bl_ext.user_default.moose_bridge"
failed = []


def check(name, ok, detail=""):
    print(f"{'PASS' if ok else 'FAIL'}  {name}  {detail}")
    if not ok:
        failed.append(name)


def close(a, b, tol):
    return abs(a - b) <= tol


def reset():
    for o in list(bpy.data.objects):
        bpy.data.objects.remove(o, do_unlink=True)
    s = bpy.context.scene.moose
    s.boundaries.clear()
    s.issues.clear()
    s.project = str(WORK)


def cube(name, lo, hi):
    """A cube primitive, moved and scaled as an object (the transform is not applied)."""
    lo, hi = np.array(lo, float), np.array(hi, float)
    bpy.ops.mesh.primitive_cube_add(size=1.0, location=tuple((lo + hi) / 2))
    o = bpy.context.active_object
    o.name = name
    o.scale = tuple(hi - lo)
    bpy.context.view_layer.update()
    return o


def only(o):
    bpy.ops.object.select_all(action="DESELECT")
    o.select_set(True)
    bpy.context.view_layer.objects.active = o


def tag_region(o, k, source="test"):
    only(o)
    bpy.ops.moose.tag_region(name=o.name.lower())
    o.moose_conductivity = k
    o.moose_source = source


def tag_faces(o, boundary, axis, sign):
    """Selects the faces whose world normal looks along the axis and assigns the boundary."""
    s = bpy.context.scene.moose
    names = [b.name for b in s.boundaries]
    if boundary not in names:
        bpy.ops.moose.boundary_add(name=boundary)
    s.active_boundary = [b.name for b in s.boundaries].index(boundary)
    only(o)
    rot = np.array(o.matrix_world)[:3, :3]
    n = 0
    for p in o.data.polygons:
        w = rot @ np.array(p.normal)
        p.select = bool(sign * w[axis] / np.linalg.norm(w) > 0.9)
        n += p.select
    bpy.ops.moose.boundary_assign(clear=False)
    return n


def bc(name, kind, **values):
    b = bpy.context.scene.moose.boundaries[name]
    b.kind = kind
    for k, v in values.items():
        setattr(b, k, v)


def op(fn, **kw):
    """Runs an operator; returns (finished, message of the error report)."""
    try:
        return fn(**kw) == {"FINISHED"}, ""
    except RuntimeError as e:
        return False, str(e).strip()


def table(run):
    import csv
    with open(WORK / "runs" / run / "input_out.csv") as f:
        rows = list(csv.DictReader(f))
    return {k: float(v) for k, v in rows[-1].items()}


def test_extension_loaded():
    check("extension is installed and enabled", hasattr(bpy.types.Scene, "moose") and hasattr(bpy.ops.moose, "export"))
    p = bpy.context.preferences.addons[MODULE].preferences
    p.solver = os.environ["MOOSE_RS"]
    p.mesher_python = os.environ["MOOSECASE_MESHER_PYTHON"]


def test_slab():
    reset()
    s = bpy.context.scene.moose
    bar = cube("Bar", (0, 0, 0), (0.2, 0.05, 0.05))
    tag_region(bar, 45.0)
    check("slab: one face per end tagged", tag_faces(bar, "hot", 0, -1) == 1 and tag_faces(bar, "cold", 0, 1) == 1)
    bc("hot", "temperature", value=400.0)
    bc("cold", "temperature", value=300.0)
    s.mesh_size, s.run = 0.0125, "slab"
    ok, msg = op(bpy.ops.moose.validate)
    check("slab: validation passes", ok and not [i for i in s.issues if i.level == "error"], msg)
    ok, msg = op(bpy.ops.moose.export)
    check("slab: export and mesh", ok and (WORK / "runs/slab/mesh.e").exists(), msg or s.status)
    ok, msg = op(bpy.ops.moose.solve, wait=True)
    check("slab: solve", ok and (WORK / "runs/slab/input_out.e").exists(), msg or s.status)
    ok, msg = op(bpy.ops.moose.import_results)
    obj = bpy.data.objects.get("MOOSE slab")
    check("slab: result object", ok and obj is not None, msg)
    if obj is None:
        return
    val = np.zeros(len(obj.data.vertices), dtype=np.float32)
    obj.data.attributes["moose_value"].data.foreach_get("value", val)
    x = np.array([v.co.x for v in obj.data.vertices])
    err = float(np.abs(val - (400.0 - 500.0 * x)).max())
    check("1 slab: linear profile on the imported surface", err < 2e-4, f"max |T - exact| = {err:.2e} K (float32 attribute)")
    pp = table("slab")
    q = 45 * 100 / 0.2 * 0.0025
    # Blender keeps vertex coordinates in single precision, so areas and the flows through them
    # carry about 1e-7 of relative error before the solver is reached (measured: 7.5e-9 on the
    # areas of this slab). The tolerance is of that order, not of the solver's.
    check("1 slab: heat flow from the result table", close(pp["flow_cold"], q, 1e-6 * q), f"{pp['flow_cold']:.9f} W, exact {q:.9f}")
    col = obj.data.color_attributes.get("moose_colour")
    check("slab: colour attribute and material", col is not None and obj.data.materials[0].name == "MOOSE field")
    legend = [o for o in bpy.data.objects if o.get("moose_legend")]
    texts = sorted(o.data.body for o in legend if o.type == "FONT")
    check("slab: legend with ticks", "300 K" in texts and "400 K" in texts and "T (K)" in texts, str(texts))
    check("slab: source object hidden, not changed", bar.hide_get() and len(bar.data.polygons) == 6)
    run = json.loads((WORK / "runs/slab/run.json").read_text())
    check("slab: run record", run["status"] == "unvalidated" and len(run["mesh_sha256"]) == 64)


def test_two_materials_and_areas():
    reset()
    s = bpy.context.scene.moose
    a = cube("Steel", (0, 0, 0), (0.12, 0.05, 0.04))
    b = cube("Ceramic", (0.12, 0, 0), (0.2, 0.05, 0.04))
    b.rotation_euler = (np.pi, 0, 0)  # the shared face is met with another vertex order
    bpy.context.view_layer.update()
    tag_region(a, 45.0)
    tag_region(b, 2.5)
    tag_faces(a, "hot", 0, -1)
    tag_faces(b, "cold", 0, 1)
    tag_faces(a, "top_a", 2, 1)
    tag_faces(a, "front", 1, -1)
    tag_faces(b, "front", 1, -1)
    bc("hot", "temperature", value=400.0)
    bc("cold", "temperature", value=300.0)
    s.mesh_size, s.run = 0.01, "two"
    for step in (bpy.ops.moose.validate, bpy.ops.moose.export):
        ok, msg = op(step)
        check(f"two materials: {step.idname_py()}", ok, msg or s.status)
    ok, msg = op(bpy.ops.moose.solve, wait=True)
    check("two materials: solve", ok, msg or s.status)
    pp = table("two")
    k1, k2, l1, l2, area = 45.0, 2.5, 0.12, 0.08, 0.05 * 0.04
    q = 100.0 / (l1 / k1 + l2 / k2)
    ti = 400.0 - q * l1 / k1
    check("2 two materials: interface temperature", close(pp["T_avg_steel_ceramic"], ti, 1e-6),
          f"{pp['T_avg_steel_ceramic']:.9f} K, exact {ti:.9f}")
    check("2 two materials: heat flow through the interface", close(pp["flow_steel_ceramic"], q * area, 1e-6 * q * area),
          f"{pp['flow_steel_ceramic']:.9f} W, exact {q * area:.9f}")
    want = {"hot": 0.05 * 0.04, "cold": 0.05 * 0.04, "top_a": 0.12 * 0.05, "front": 0.2 * 0.04}
    for name, ar in want.items():
        # single-precision coordinates again: 1e-6 of relative error, not of the mesh or the solver
        check(f"4 boundary '{name}': name and area in moose-rs", close(pp.get(f"area_{name}", -1), ar, 1e-6 * ar),
              f"{pp.get('area_' + name, float('nan')):.9e} m^2, tagged {ar:.9e}")
    report = json.loads((WORK / "runs/two/mesh.mesh.json").read_text())
    check("4 side sets of the mesh", sorted(x["name"] for x in report["side_sets"]) == sorted(list(want) + ["steel_ceramic"]),
          str([x["name"] for x in report["side_sets"]]))
    ok, msg = op(bpy.ops.moose.import_results)
    check("two materials: import", ok, msg)


def test_rejections():
    reset()
    s = bpy.context.scene.moose
    bar = cube("Bar", (0, 0, 0), (0.2, 0.05, 0.05))
    tag_region(bar, 45.0)
    tag_faces(bar, "hot", 0, -1)
    bc("hot", "temperature", value=400.0)
    only(bar)
    bpy.ops.object.mode_set(mode="EDIT")
    bpy.ops.mesh.select_all(action="DESELECT")
    bpy.ops.object.mode_set(mode="OBJECT")
    bar.data.polygons[5].select = True
    bpy.ops.object.mode_set(mode="EDIT")
    bpy.ops.mesh.delete(type="ONLY_FACE")
    bpy.ops.object.mode_set(mode="OBJECT")
    s.run = "bad"
    ok, msg = op(bpy.ops.moose.export)
    check("5 open geometry is rejected", not ok and "region 'bar' is not closed" in msg, msg[:120])
    check("5 nothing is written for a rejected scene", not (WORK / "runs/bad").exists())

    reset()
    a = cube("A", (0, 0, 0), (1, 1, 1))
    b = cube("B", (0.5, 0.25, 0.25), (1.5, 0.75, 0.75))
    tag_region(a, 1.0)
    tag_region(b, 1.0)
    ok, msg = op(bpy.ops.moose.validate)
    check("5 overlapping regions are rejected", not ok and "regions 'a' and 'b' overlap" in msg, msg[:120])

    reset()
    a = cube("A", (0, 0, 0), (1, 1, 1))
    b = cube("B", (1, 0.25, 0.25), (2, 0.75, 0.75))
    tag_region(a, 1.0)
    tag_region(b, 1.0)
    ok, msg = op(bpy.ops.moose.validate)
    check("5 touching without shared faces is rejected", not ok and "touch without sharing faces" in msg, msg[:120])

    reset()
    a = cube("A", (0, 0, 0), (1, 1, 1))
    tag_region(a, 0.0)
    tag_faces(a, "hot", 0, -1)
    bc("hot", "temperature", value=400.0)
    ok, msg = op(bpy.ops.moose.validate)
    check("case: a conductivity of zero is rejected", not ok and "not possible" in msg, msg[:120])


def test_edited_input_is_kept():
    s = bpy.context.scene.moose
    reset()
    bar = cube("Bar", (0, 0, 0), (0.2, 0.05, 0.05))
    tag_region(bar, 45.0)
    tag_faces(bar, "hot", 0, -1)
    bc("hot", "temperature", value=400.0)
    s.mesh_size, s.run = 0.025, "edit"
    ok, msg = op(bpy.ops.moose.export)
    check("edited input: first export", ok, msg)
    f = WORK / "runs/edit/input.i"
    text = f.read_text().replace("value = 400.0", "value = 410.0")
    f.write_text(text)
    ok, msg = op(bpy.ops.moose.export)
    check("6 an edited input is not overwritten by export", not ok and f.read_text() == text and "edited by hand" in msg, msg[:100])
    s.allow_overwrite = True
    ok, msg = op(bpy.ops.moose.export)
    check("6 it is replaced after the user ticks the box", ok and "value = 400.0" in f.read_text(), msg)


def test_tools_in_blender():
    from bl_ext.user_default.moose_bridge import bridge
    from bl_ext.user_default.moose_bridge.mc import tools
    reset()
    cube("Bar", (0, 0, 0), (0.2, 0.05, 0.05))
    h = tools.ToolHost(WORK / "assistant", scene=bridge.BlenderScene(), solver=os.environ["MOOSE_RS"],
                       mesher_python=os.environ["MOOSECASE_MESHER_PYTHON"])
    out = h.call("tag_region", {"object": "Bar", "region": "bar"})
    check("6 tools in Blender: tagging without approval is refused",
          out["status"] == "refused" and bpy.data.objects["Bar"].moose_region == "", out["message"][:80])
    h.approver = lambda request: True
    h.call("tag_region", {"object": "Bar", "region": "bar"})
    for name, end in (("hot", "min"), ("cold", "max")):
        h.call("tag_boundary", {"object": "Bar", "boundary": name, "select": {"by": "side", "axis": "x", "end": end}})
    tags = bridge.face_tags(bpy.data.objects["Bar"].data)
    check("tools in Blender: tags are face attributes", bpy.data.objects["Bar"].moose_region == "bar" and (tags > 0).sum() == 2)
    case = {"schema": "1.0", "physics": "heat_conduction_steady", "mesh": {"size": 0.025},
            "materials": [{"block": "bar", "thermal_conductivity": "45 W/(m K)", "source": "test"}],
            "boundary_conditions": [{"boundary": "hot", "type": "temperature", "value": "127 degC"},
                                    {"boundary": "cold", "type": "temperature", "value": 300}]}
    out = [h.call("set_case", {"case": case}), h.call("build_mesh", {"run": "a1"})]
    h.approver = None
    refused = h.call("run_solve", {"run": "a1"})
    check("6 tools in Blender: run_solve without approval starts nothing",
          refused["status"] == "refused" and not (WORK / "assistant/runs/a1/input_out.e").exists(), refused["message"][:70])
    h.approver = lambda request: True
    out += [h.call("run_solve", {"run": "a1"}), h.call("import_results", {"run": "a1"})]
    ok = all(o["status"] == "ok" for o in out)
    tmax = out[-1].get("fields", {}).get("T", {}).get("max", 0) if ok else 0
    check("tools in Blender: approved chain runs to a result object",
          ok and close(tmax, 400.15, 1e-6) and bpy.data.objects.get("MOOSE a1") is not None,
          "" if ok else str([o.get("message") for o in out]))


def test_transient_animation():
    reset()
    s = bpy.context.scene.moose
    bar = cube("Bar", (0, 0, 0), (0.2, 0.05, 0.05))
    tag_region(bar, 400.0)
    bar.moose_density, bar.moose_specific_heat = 8900.0, 385.0
    tag_faces(bar, "hot", 0, -1)
    bc("hot", "temperature", value=400.0)
    s.physics = "heat_conduction_transient"
    s.initial_temperature, s.end_time, s.dt = 300.0, 100.0, 10.0
    s.mesh_size, s.run = 0.025, "warm"
    ok = all(op(f, **kw)[0] for f, kw in ((bpy.ops.moose.export, {}), (bpy.ops.moose.solve, {"wait": True}),
                                          (bpy.ops.moose.import_results, {})))
    obj = bpy.data.objects.get("MOOSE warm")
    check("transient: solved and imported", ok and obj is not None, s.status)
    s.physics = "heat_conduction_steady"
    if obj is None:
        return
    means = []
    val = np.zeros(len(obj.data.vertices), dtype=np.float32)
    for frame in (2, 6, 11):
        bpy.context.scene.frame_set(frame)
        obj.data.attributes["moose_value"].data.foreach_get("value", val)
        means.append(float(val.mean()))
    check("transient: frames show the time steps", obj["moose_steps"] == 11 and means[0] < means[1] < means[2],
          f"mean surface T at frames 2, 6, 11: {means[0]:.2f}, {means[1]:.2f}, {means[2]:.2f} K")


for t in (test_extension_loaded, test_slab, test_two_materials_and_areas, test_rejections,
          test_edited_input_is_kept, test_tools_in_blender, test_transient_animation):
    try:
        t()
    except Exception:
        traceback.print_exc()
        check(f"{t.__name__} ran to its end", False)
print(f"\n{'ALL PASSED' if not failed else str(len(failed)) + ' FAILED: ' + ', '.join(failed)}")
sys.stdout.flush()
os._exit(1 if failed else 0)

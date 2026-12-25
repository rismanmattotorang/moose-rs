# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (c) 2026 Gaussian R&D Team
"""Renders a solved case for the documentation, inside Blender and without a window:

    sh scripts/test_blender.sh scripts/picture.py OUTDIR

Builds a two-material bar, tags it, meshes it, solves it with moose-rs, imports the field and
renders it with its legend. Everything shown comes from the solver's own output files.
"""
import os
import sys
from pathlib import Path

import bpy
import numpy as np

WORK = Path(sys.argv[sys.argv.index("--") + 1])
OUT = Path(sys.argv[sys.argv.index("--") + 2]) if len(sys.argv) > sys.argv.index("--") + 2 \
    else Path(__file__).resolve().parents[2] / "docs/assets"
MODULE = "bl_ext.user_default.moose_bridge"


def cube(name, lo, hi):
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


def tag_region(o, k, source):
    only(o)
    bpy.ops.moose.tag_region(name=o.name.lower())
    o.moose_conductivity = k
    o.moose_source = source


def tag_faces(o, boundary, axis, sign):
    s = bpy.context.scene.moose
    if boundary not in [b.name for b in s.boundaries]:
        bpy.ops.moose.boundary_add(name=boundary)
    s.active_boundary = [b.name for b in s.boundaries].index(boundary)
    only(o)
    rot = np.array(o.matrix_world)[:3, :3]
    for p in o.data.polygons:
        w = rot @ np.array(p.normal)
        p.select = bool(sign * w[axis] / np.linalg.norm(w) > 0.9)
    bpy.ops.moose.boundary_assign(clear=False)


def main() -> int:
    p = bpy.context.preferences.addons[MODULE].preferences
    p.solver = os.environ["MOOSE_RS"]
    p.mesher_python = os.environ["MOOSECASE_MESHER_PYTHON"]
    s = bpy.context.scene.moose
    s.project = str(WORK)

    for o in list(bpy.data.objects):
        bpy.data.objects.remove(o, do_unlink=True)

    a = cube("Steel", (0, 0, 0), (0.12, 0.05, 0.04))
    b = cube("Ceramic", (0.12, 0, 0), (0.2, 0.05, 0.04))
    tag_region(a, 45.0, "steel, textbook value")
    tag_region(b, 2.5, "ceramic, textbook value")
    tag_faces(a, "hot", 0, -1)
    tag_faces(b, "cold", 0, 1)
    s.boundaries["hot"].kind = "temperature"
    s.boundaries["hot"].value = 400.0
    s.boundaries["cold"].kind = "temperature"
    s.boundaries["cold"].value = 300.0
    s.mesh_size, s.run = 0.004, "picture"

    for step in (bpy.ops.moose.validate, bpy.ops.moose.export):
        if step() != {"FINISHED"}:
            print("FAILED:", s.status)
            return 1
    if bpy.ops.moose.solve(wait=True) != {"FINISHED"} or bpy.ops.moose.import_results() != {"FINISHED"}:
        print("FAILED:", s.status)
        return 1
    print("solved:", s.status)

    # ---- the picture
    scene = bpy.context.scene
    for o in bpy.data.objects:
        if o.name in ("Steel", "Ceramic"):
            o.hide_render = True

    shown = [o for o in bpy.data.objects
             if (o.get("moose_result") or o.get("moose_legend")) and not o.hide_render]
    corners = np.array([np.array(o.matrix_world) @ np.array([*c, 1.0])
                        for o in shown for c in o.bound_box])[:, :3]
    centre, extent = (corners.min(0) + corners.max(0)) / 2, corners.max(0) - corners.min(0)

    # an orthographic camera along a fixed direction, far enough that everything fits
    direction = np.array([0.78, -1.0, 0.52])
    direction /= np.linalg.norm(direction)
    bpy.ops.object.camera_add(location=tuple(centre + direction * float(np.linalg.norm(extent)) * 3))
    cam = bpy.context.active_object
    cam.data.type = "ORTHO"
    cam.data.ortho_scale = 1.06 * float(np.linalg.norm(extent[:2]) + extent[2] * 0.5)
    aim = cam.constraints.new("TRACK_TO")
    bpy.ops.object.empty_add(location=tuple(centre))
    aim.target = bpy.context.active_object
    scene.camera = cam

    # soft light from two sides; the field colours must read as they are, so the lamps stay weak
    for loc, energy, size, rot in (((0.35, -0.45, 0.45), 25.0, 0.6, (40, 0, 38)),
                                   ((-0.40, -0.25, 0.30), 9.0, 0.8, (65, 0, -55))):
        bpy.ops.object.light_add(type="AREA", location=loc)
        lamp = bpy.context.active_object
        lamp.data.energy, lamp.data.size = energy, size
        lamp.rotation_euler = tuple(np.radians(r) for r in rot)

    world = bpy.data.worlds.new("picture") if not scene.world else scene.world
    scene.world = world
    world.use_nodes = True
    world.node_tree.nodes["Background"].inputs[0].default_value = (0.04, 0.045, 0.055, 1.0)
    world.node_tree.nodes["Background"].inputs[1].default_value = 1.0

    scene.render.engine = "BLENDER_EEVEE_NEXT"
    scene.render.resolution_x, scene.render.resolution_y = 1600, 820
    scene.render.film_transparent = False
    scene.view_settings.view_transform = "Standard"
    OUT.mkdir(parents=True, exist_ok=True)
    scene.render.filepath = str(OUT / "blender-heat.png")
    bpy.ops.render.render(write_still=True)
    print("wrote", scene.render.filepath)
    return 0


sys.exit(main())

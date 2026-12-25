# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (c) 2026 Gaussian R&D Team
"""Between Blender data and the scene of `moosecase`: geometry out, tags and results in.

Region names are an object property, boundary names a whole-number face attribute
(`moose_boundary`) that holds the identifier of an entry of the scene's boundary list.
"""

from __future__ import annotations

from pathlib import Path

import bpy
import numpy as np
from bpy.app.handlers import persistent

from .mc import colormap, runner
from .mc import exodus as exo
from .mc import scene as _scene

Scene, SceneObject = _scene.Scene, _scene.SceneObject

ATTR = "moose_boundary"
RESULT_COLLECTION = "MOOSE results"
LEGEND_COLLECTION = "MOOSE legend"


def boundary_names(scene) -> dict[int, str]:
    return {b.uid: b.name for b in scene.moose.boundaries}


def face_tags(mesh) -> np.ndarray:
    """Boundary identifier of each face (0: none)."""
    out = np.zeros(len(mesh.polygons), dtype=np.int32)
    a = mesh.attributes.get(ATTR)
    if a is not None and a.domain == "FACE" and a.data_type == "INT":
        a.data.foreach_get("value", out)
    return out


def set_face_tags(mesh, tags: np.ndarray) -> None:
    a = mesh.attributes.get(ATTR)
    if a is not None and (a.domain != "FACE" or a.data_type != "INT"):
        mesh.attributes.remove(a)
        a = None
    if a is None:
        a = mesh.attributes.new(ATTR, "INT", "FACE")
    a.data.foreach_set("value", np.asarray(tags, dtype=np.int32))
    mesh.update()


def is_result(obj) -> bool:
    return bool(obj.get("moose_result")) or bool(obj.get("moose_legend"))


def scene_from_blender(context) -> Scene:
    """Every visible mesh object with its evaluated geometry in metres, world axes.
    Nothing in the scene is changed."""
    scene = context.scene
    names = boundary_names(scene)
    scale = scene.unit_settings.scale_length or 1.0
    deps = context.evaluated_depsgraph_get()
    out = []
    for obj in scene.objects:
        if obj.type != "MESH" or is_result(obj) or obj.hide_get() and not obj.moose_region:
            continue
        ev = obj.evaluated_get(deps)
        mesh = ev.to_mesh()
        try:
            n = len(mesh.vertices)
            co = np.zeros(n * 3)
            mesh.vertices.foreach_get("co", co)
            m = np.array(obj.matrix_world)
            v = (co.reshape(-1, 3) @ m[:3, :3].T + m[:3, 3]) * scale
            polys = [list(p.vertices) for p in mesh.polygons]
            tags = face_tags(mesh)
        finally:
            ev.to_mesh_clear()
        size = obj.moose_mesh_size * scale if obj.moose_mesh_size > 0 else None
        out.append(SceneObject(obj.name, v, polys, obj.moose_region or None,
                               [names.get(int(t), "") for t in tags], size))
    return Scene(out)


class BlenderScene:
    """The scene provider of `moosecase.tools.ToolHost` inside Blender."""

    def __init__(self, context=None):
        self.context = context or bpy.context

    def load(self) -> Scene:
        return scene_from_blender(self.context)

    def store(self, scene: Scene) -> None:
        """Writes region names, mesh sizes and face tags back. Tags are written only to
        objects whose evaluated mesh has the faces of the stored mesh (no modifier that
        changes the topology)."""
        bscene = self.context.scene
        ids = {b.name: b.uid for b in bscene.moose.boundaries}
        for o in scene.objects:
            obj = bscene.objects.get(o.name)
            if obj is None or obj.type != "MESH":
                continue
            obj.moose_region = o.region or ""
            obj.moose_mesh_size = (o.size or 0.0) / (bscene.unit_settings.scale_length or 1.0)
            if len(obj.data.polygons) != len(o.polygons):
                if any(o.face_boundary):
                    raise ValueError(
                        f"object '{o.name}' has modifiers that change its faces; "
                        "apply them before tagging boundaries"
                    )
                continue
            tags = np.zeros(len(o.polygons), dtype=np.int32)
            for k, b in enumerate(o.face_boundary):
                if b:
                    if b not in ids:
                        ids[b] = add_boundary(bscene, b).uid
                    tags[k] = ids[b]
            set_face_tags(obj.data, tags)

    def show_results(self, folder: Path) -> dict:
        obj = import_results(self.context, Path(folder))
        return {"object": obj.name}


def add_boundary(scene, name: str):
    s = scene.moose
    item = s.boundaries.add()
    item.name = name
    s.next_uid += 1
    item.uid = s.next_uid
    return item


# ---------------------------------------------------------------------------------------------
# results


def _collection(scene, name: str):
    c = bpy.data.collections.get(name)
    if c is None:
        c = bpy.data.collections.new(name)
    if c.name not in scene.collection.children:
        scene.collection.children.link(c)
    return c


def field_material(attribute: str = "moose_colour"):
    """A material that shows a colour attribute, lit, with a little emission so that the
    colours stay readable in shadow."""
    name = "MOOSE field"
    mat = bpy.data.materials.get(name)
    if mat is None:
        mat = bpy.data.materials.new(name)
        mat.use_nodes = True
        nt = mat.node_tree
        nt.nodes.clear()
        out = nt.nodes.new("ShaderNodeOutputMaterial")
        bsdf = nt.nodes.new("ShaderNodeBsdfPrincipled")
        att = nt.nodes.new("ShaderNodeAttribute")
        att.attribute_name = attribute
        att.attribute_type = "GEOMETRY"
        bsdf.inputs["Roughness"].default_value = 0.55
        nt.links.new(att.outputs["Color"], bsdf.inputs["Base Color"])
        if "Emission Color" in bsdf.inputs:
            nt.links.new(att.outputs["Color"], bsdf.inputs["Emission Color"])
            bsdf.inputs["Emission Strength"].default_value = 0.25
        nt.links.new(bsdf.outputs["BSDF"], out.inputs["Surface"])
        att.location, bsdf.location, out.location = (-300, 0), (0, 0), (300, 0)
    return mat


def _set_colours(mesh, values: np.ndarray, vmin: float, vmax: float, cmap: str) -> None:
    rgba = colormap.srgb_to_linear(colormap.colours(values, vmin, vmax, cmap))
    a = mesh.attributes.get("moose_colour")
    if a is None:
        a = mesh.color_attributes.new("moose_colour", "FLOAT_COLOR", "POINT")
    a.data.foreach_set("color", rgba.reshape(-1).astype(np.float32))
    f = mesh.attributes.get("moose_value")
    if f is None:
        f = mesh.attributes.new("moose_value", "FLOAT", "POINT")
    f.data.foreach_set("value", np.asarray(values, dtype=np.float32))
    mesh.update()


def import_results(context, folder: Path, field: str | None = None, cmap: str = "thermal",
                   vmin: float | None = None, vmax: float | None = None, hide_sources: bool = True):
    """Makes an object of the outer surface of the solved mesh, coloured by a nodal field.

    The numbers that are reported come from the result file; the colours are a picture of
    them. With several time steps the object follows the frame: frame 1 is the first step.
    """
    scene = context.scene
    res, _ = runner.results(folder)
    if not res.nodal:
        raise ValueError("the result file has no nodal field")
    field = field or ("T" if "T" in res.nodal else sorted(res.nodal)[0])
    if field not in res.nodal:
        raise ValueError(f"the result file has no field '{field}' (fields: {', '.join(res.nodal)})")
    steps = res.nodal[field]
    nodes, tris, owner = exo.boundary_surface(res.mesh)
    # corner nodes only: mid-edge nodes of second-order elements are not drawn
    scale = scene.unit_settings.scale_length or 1.0
    name = f"MOOSE {Path(folder).name}"
    old = bpy.data.objects.get(name)
    if old is not None:
        bpy.data.objects.remove(old, do_unlink=True)
    mesh = bpy.data.meshes.new(name)
    mesh.from_pydata((res.mesh.coords[nodes] / scale).tolist(), [], tris.tolist())
    mesh.update()
    lo = float(steps[:, nodes].min()) if vmin is None else vmin
    hi = float(steps[:, nodes].max()) if vmax is None else vmax
    obj = bpy.data.objects.new(name, mesh)
    _collection(scene, RESULT_COLLECTION).objects.link(obj)
    mesh.materials.append(field_material())
    series = Path(folder) / f"surface_{field}.npy"
    np.save(series, steps[:, nodes].astype(np.float32))
    obj["moose_result"] = True
    obj["moose_folder"] = str(folder)
    obj["moose_field"] = field
    obj["moose_series"] = str(series)
    obj["moose_min"], obj["moose_max"] = lo, hi
    obj["moose_cmap"] = cmap
    obj["moose_steps"] = int(len(steps))
    obj["moose_times"] = [float(t) for t in res.times]
    _set_colours(mesh, steps[-1, nodes], lo, hi, cmap)
    mesh.color_attributes.active_color = mesh.color_attributes["moose_colour"]
    mesh.color_attributes.render_color_index = mesh.color_attributes.find("moose_colour")
    if len(steps) > 1:
        scene.frame_start, scene.frame_end = 1, len(steps)
        scene.frame_set(len(steps))
    if hide_sources:
        for o in scene.objects:
            if o.type == "MESH" and o.moose_region and not is_result(o):
                o.hide_set(True)
                o.hide_render = True
    return obj


@persistent
def on_frame(scene, _deps=None):
    """Shows the time step that belongs to the frame on every result object."""
    for obj in scene.objects:
        if not obj.get("moose_result") or obj.get("moose_steps", 1) < 2:
            continue
        try:
            series = np.load(obj["moose_series"], mmap_mode="r", allow_pickle=False)
        except (OSError, ValueError, KeyError):
            continue
        k = min(max(scene.frame_current - 1, 0), len(series) - 1)
        if series.shape[1] == len(obj.data.vertices):
            _set_colours(obj.data, np.asarray(series[k]), obj["moose_min"], obj["moose_max"], obj["moose_cmap"])


def add_legend(context, obj, unit: str = "K", height: float | None = None):
    """A colour bar with ticks next to a result object. Returns the objects made."""
    scene = context.scene
    coll = _collection(scene, LEGEND_COLLECTION)
    for o in list(coll.objects):
        bpy.data.objects.remove(o, do_unlink=True)
    lo, hi, cmap = obj["moose_min"], obj["moose_max"], obj["moose_cmap"]
    corners = np.array([obj.matrix_world @ v.co for v in obj.data.vertices])
    bmin, bmax = corners.min(axis=0), corners.max(axis=0)
    h = height or float(max(bmax[2] - bmin[2], 0.35 * (bmax - bmin).max()))
    w = 0.07 * h
    x0 = float(bmax[0] + 0.12 * (bmax - bmin).max())
    y0, z0 = float(bmin[1]), float(bmin[2])
    n = 64
    verts, faces, vals = [], [], []
    for k in range(n + 1):
        z = z0 + h * k / n
        verts += [(x0, y0, z), (x0 + w, y0, z)]
        vals += [lo + (hi - lo) * k / n] * 2
        if k:
            a = 2 * (k - 1)
            faces.append((a, a + 1, a + 3, a + 2))
    mesh = bpy.data.meshes.new("MOOSE legend bar")
    mesh.from_pydata(verts, [], faces)
    _set_colours(mesh, np.array(vals), lo, hi, cmap)
    mat = bpy.data.materials.get("MOOSE legend")
    if mat is None:
        mat = bpy.data.materials.new("MOOSE legend")
        mat.use_nodes = True
        nt = mat.node_tree
        nt.nodes.clear()
        out = nt.nodes.new("ShaderNodeOutputMaterial")
        em = nt.nodes.new("ShaderNodeEmission")
        att = nt.nodes.new("ShaderNodeAttribute")
        att.attribute_name = "moose_colour"
        nt.links.new(att.outputs["Color"], em.inputs["Color"])
        nt.links.new(em.outputs["Emission"], out.inputs["Surface"])
    mesh.materials.append(mat)
    bar = bpy.data.objects.new("MOOSE legend bar", mesh)
    bar["moose_legend"] = True
    coll.objects.link(bar)
    made = [bar]
    text_mat = bpy.data.materials.get("MOOSE legend text")
    if text_mat is None:
        text_mat = bpy.data.materials.new("MOOSE legend text")
        text_mat.use_nodes = True
        nt = text_mat.node_tree
        nt.nodes.clear()
        out = nt.nodes.new("ShaderNodeOutputMaterial")
        em = nt.nodes.new("ShaderNodeEmission")
        em.inputs["Color"].default_value = (0.9, 0.9, 0.9, 1)
        nt.links.new(em.outputs["Emission"], out.inputs["Surface"])
    labels = [(v, colormap.label(v, unit)) for v in colormap.ticks(lo, hi, 5)]
    title = f"{obj['moose_field']} ({unit})"
    for v, text in labels + [(None, title)]:
        cu = bpy.data.curves.new("MOOSE legend text", "FONT")
        cu.body = text
        cu.size = 0.055 * h if v is not None else 0.065 * h
        cu.align_y = "CENTER"
        cu.materials.append(text_mat)
        t = bpy.data.objects.new("MOOSE legend text", cu)
        t["moose_legend"] = True
        z = z0 + h * (v - lo) / (hi - lo) if v is not None and hi > lo else z0 + h * 1.08
        t.location = (x0 + (1.4 * w if v is not None else 0.0), y0, z)
        t.rotation_euler = (np.pi / 2, 0, 0)
        coll.objects.link(t)
        made.append(t)
    return made

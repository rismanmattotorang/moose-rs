# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (c) 2026 Gaussian R&D Team
"""Properties, operators and panels (3D viewport, sidebar, tab "MOOSE")."""

from __future__ import annotations

import os
import threading
from pathlib import Path

import bmesh
import bpy
import numpy as np
from bpy.props import (
    BoolProperty,
    CollectionProperty,
    EnumProperty,
    FloatProperty,
    IntProperty,
    PointerProperty,
    StringProperty,
)

from . import bridge
from .mc import case as case_mod
from .mc import colormap, mesher, runner, surface, writer

# ---------------------------------------------------------------------------------------------
# properties


class MooseBoundary(bpy.types.PropertyGroup):
    uid: IntProperty()
    kind: EnumProperty(
        name="Condition",
        items=[
            ("insulated", "Insulated", "No heat crosses the boundary"),
            ("temperature", "Temperature", "Fixed temperature"),
            ("heat_flux", "Heat flux", "Heat entering the body per area"),
            ("convection", "Convection", "Exchange with a fluid of given temperature"),
        ],
        default="insulated",
    )
    value: FloatProperty(name="Value", default=300.0, description="K for a temperature, W/m² for a flux", precision=4)
    coefficient: FloatProperty(name="h", default=10.0, min=0.0, description="Heat transfer coefficient, W/(m² K)")
    ambient: FloatProperty(name="Ambient", default=293.15, min=0.0, description="Temperature of the fluid, K")


class MooseIssue(bpy.types.PropertyGroup):
    level: StringProperty()
    message: StringProperty()


class MooseSettings(bpy.types.PropertyGroup):
    boundaries: CollectionProperty(type=MooseBoundary)
    active_boundary: IntProperty()
    next_uid: IntProperty()
    issues: CollectionProperty(type=MooseIssue)
    physics: EnumProperty(
        name="Physics",
        items=[
            ("heat_conduction_steady", "Heat conduction, steady", ""),
            ("heat_conduction_transient", "Heat conduction, transient", ""),
        ],
    )
    mesh_size: FloatProperty(name="Mesh size", default=0.01, min=1e-9, unit="LENGTH",
                             description="Target edge length of the tetrahedra", precision=5)
    mesh_order: EnumProperty(name="Order", items=[("1", "Linear", ""), ("2", "Quadratic", "")])
    max_elements: IntProperty(name="Element limit", default=500_000, min=1)
    initial_temperature: FloatProperty(name="Initial temperature", default=293.15, min=0.0, description="K")
    end_time: FloatProperty(name="End time", default=60.0, min=0.0, description="s")
    dt: FloatProperty(name="Time step", default=1.0, min=0.0, description="s")
    project: StringProperty(name="Project folder", subtype="DIR_PATH", default="//moose")
    run: StringProperty(name="Run", default="run1")
    status: StringProperty(default="")
    busy: BoolProperty(default=False)
    cmap: EnumProperty(name="Colours", items=[(n, n.capitalize(), "") for n in colormap.names()])
    allow_overwrite: BoolProperty(
        name="Overwrite an edited input", default=False,
        description="input.i of the run was changed by hand; tick to replace it")


class MoosePreferences(bpy.types.AddonPreferences):
    bl_idname = __package__

    solver: StringProperty(name="moose-rs", subtype="FILE_PATH",
                           description="The moose-rs executable; empty: $MOOSE_RS, then the PATH")
    mesher_python: StringProperty(
        name="Python with Gmsh", subtype="FILE_PATH",
        description="An interpreter that has the 'gmsh' package (a virtual environment); "
                    "empty: $MOOSECASE_MESHER_PYTHON")

    def draw(self, _context):
        self.layout.prop(self, "solver")
        self.layout.prop(self, "mesher_python")
        self.layout.label(text="API keys are never stored here, in the .blend file or in a run folder.")


def prefs(context):
    a = context.preferences.addons.get(__package__)
    return a.preferences if a else None


def solver_path(context) -> str | None:
    p = prefs(context)
    return bpy.path.abspath(p.solver) if p and p.solver else None


def mesher_python(context) -> str | None:
    p = prefs(context)
    return bpy.path.abspath(p.mesher_python) if p and p.mesher_python else None


def run_folder(context) -> Path:
    s = context.scene.moose
    if not surface.NAME.match(s.run or ""):
        raise ValueError("the run name must consist of letters, digits and '_'")
    base = bpy.path.abspath(s.project)
    if s.project.startswith("//") and not bpy.data.filepath:
        raise ValueError("save the .blend file first, or choose a project folder that is not relative to it")
    return Path(base) / "runs" / s.run


def case_from_scene(context) -> dict:
    """The case as the panels describe it. Values are SI."""
    scene = context.scene
    s = scene.moose
    transient = s.physics == "heat_conduction_transient"
    case = {
        "schema": case_mod.SCHEMA_VERSION,
        "physics": s.physics,
        "mesh": {"size": s.mesh_size * (scene.unit_settings.scale_length or 1.0), "order": int(s.mesh_order),
                 "max_elements": s.max_elements},
        "initial_temperature": s.initial_temperature,
        "materials": [],
        "boundary_conditions": [],
    }
    sources = []
    for obj in scene.objects:
        if obj.type != "MESH" or not obj.moose_region or bridge.is_result(obj):
            continue
        m = {"block": obj.moose_region, "thermal_conductivity": obj.moose_conductivity}
        if transient:
            m["density"], m["specific_heat"] = obj.moose_density, obj.moose_specific_heat
        if obj.moose_source.strip():
            m["source"] = obj.moose_source.strip()
        case["materials"].append(m)
        if obj.moose_heat_source != 0.0:
            sources.append({"block": obj.moose_region, "value": obj.moose_heat_source})
    if sources:
        case["heat_sources"] = sources
    for b in s.boundaries:
        bc = {"boundary": b.name, "type": b.kind}
        if b.kind in ("temperature", "heat_flux"):
            bc["value"] = b.value
        elif b.kind == "convection":
            bc["heat_transfer_coefficient"], bc["ambient_temperature"] = b.coefficient, b.ambient
        case["boundary_conditions"].append(bc)
    if transient:
        case["time"] = {"end": s.end_time, "dt": s.dt}
    return case


def _report(context, issues, clear=True) -> int:
    s = context.scene.moose
    if clear:
        s.issues.clear()
    errors = 0
    for i in issues:
        item = s.issues.add()
        item.level, item.message = i.level, i.message
        errors += i.level == "error"
    return errors


def validate(context):
    """Geometry and case checks. Returns (complex or None, case or None, number of errors)."""
    scene = bridge.scene_from_blender(context)
    try:
        cplx = surface.build_complex(scene.regions())
    except surface.GeometryError as e:
        return None, None, _report(context, e.issues)
    case = case_from_scene(context)
    # a boundary of the list that is on no face of a region
    unused = [b.name for b in context.scene.moose.boundaries if b.name not in cplx.boundaries]
    extra = [surface.Issue("warning", "unused-boundary", f"boundary '{n}' is on no face of a region") for n in unused]
    case["boundary_conditions"] = [bc for bc in case["boundary_conditions"] if bc["boundary"] not in unused]
    ext = float((cplx.points.max(axis=0) - cplx.points.min(axis=0)).max())
    try:
        _, warns = case_mod.normalise(case, cplx.regions, cplx.boundaries, ext)
    except case_mod.CaseError as e:
        return cplx, None, _report(context, cplx.issues + extra + e.issues)
    _report(context, cplx.issues + extra + warns)
    return cplx, case, 0


# ---------------------------------------------------------------------------------------------
# operators


class MOOSE_OT_tag_region(bpy.types.Operator):
    """Name the selected objects as material regions (blocks of the mesh)"""

    bl_idname = "moose.tag_region"
    bl_label = "Tag as region"
    bl_options = {"REGISTER", "UNDO"}

    name: StringProperty(name="Region", description="Empty: the object's name")

    def execute(self, context):
        objs = [o for o in context.selected_objects if o.type == "MESH"]
        if not objs:
            self.report({"ERROR"}, "Select a mesh object")
            return {"CANCELLED"}
        for o in objs:
            base = self.name if self.name and len(objs) == 1 else bpy.path.clean_name(o.name)
            if not surface.NAME.match(base):
                self.report({"ERROR"}, f"'{base}' is not a usable region name")
                return {"CANCELLED"}
            o.moose_region = base
        return {"FINISHED"}


class MOOSE_OT_untag_region(bpy.types.Operator):
    """Remove the region name from the selected objects"""

    bl_idname = "moose.untag_region"
    bl_label = "Remove region"
    bl_options = {"REGISTER", "UNDO"}

    def execute(self, context):
        for o in context.selected_objects:
            if o.type == "MESH":
                o.moose_region = ""
        return {"FINISHED"}


class MOOSE_OT_boundary_add(bpy.types.Operator):
    """Add a boundary name"""

    bl_idname = "moose.boundary_add"
    bl_label = "Add boundary"
    bl_options = {"REGISTER", "UNDO"}

    name: StringProperty(name="Name", default="boundary")

    def execute(self, context):
        s = context.scene.moose
        if not surface.NAME.match(self.name):
            self.report({"ERROR"}, f"'{self.name}' is not a usable boundary name")
            return {"CANCELLED"}
        if any(b.name == self.name for b in s.boundaries):
            self.report({"ERROR"}, f"There is a boundary '{self.name}' already")
            return {"CANCELLED"}
        bridge.add_boundary(context.scene, self.name)
        s.active_boundary = len(s.boundaries) - 1
        return {"FINISHED"}

    def invoke(self, context, _event):
        return context.window_manager.invoke_props_dialog(self)


class MOOSE_OT_boundary_remove(bpy.types.Operator):
    """Remove the boundary name and clear it from all faces"""

    bl_idname = "moose.boundary_remove"
    bl_label = "Remove boundary"
    bl_options = {"REGISTER", "UNDO"}

    def execute(self, context):
        s = context.scene.moose
        if not (0 <= s.active_boundary < len(s.boundaries)):
            return {"CANCELLED"}
        uid = s.boundaries[s.active_boundary].uid
        for o in context.scene.objects:
            if o.type == "MESH" and o.mode == "OBJECT" and bridge.ATTR in o.data.attributes:
                tags = bridge.face_tags(o.data)
                if (tags == uid).any():
                    tags[tags == uid] = 0
                    bridge.set_face_tags(o.data, tags)
        s.boundaries.remove(s.active_boundary)
        s.active_boundary = max(0, s.active_boundary - 1)
        return {"FINISHED"}


def _selected_faces(obj) -> np.ndarray:
    if obj.mode == "EDIT":
        bm = bmesh.from_edit_mesh(obj.data)
        return np.array([f.select for f in bm.faces], dtype=bool)
    sel = np.zeros(len(obj.data.polygons), dtype=bool)
    obj.data.polygons.foreach_get("select", sel)
    return sel


class MOOSE_OT_boundary_assign(bpy.types.Operator):
    """Give the selected faces the active boundary name (or clear their name)"""

    bl_idname = "moose.boundary_assign"
    bl_label = "Assign faces"
    bl_options = {"REGISTER", "UNDO"}

    clear: BoolProperty(default=False)

    def execute(self, context):
        s = context.scene.moose
        obj = context.active_object
        if obj is None or obj.type != "MESH":
            self.report({"ERROR"}, "Select faces of a mesh object")
            return {"CANCELLED"}
        if not self.clear and not (0 <= s.active_boundary < len(s.boundaries)):
            self.report({"ERROR"}, "Add a boundary first")
            return {"CANCELLED"}
        uid = 0 if self.clear else s.boundaries[s.active_boundary].uid
        was_edit = obj.mode == "EDIT"
        sel = _selected_faces(obj)
        if was_edit:
            bpy.ops.object.mode_set(mode="OBJECT")
        tags = bridge.face_tags(obj.data)
        tags[sel] = uid
        bridge.set_face_tags(obj.data, tags)
        if was_edit:
            bpy.ops.object.mode_set(mode="EDIT")
        self.report({"INFO"}, f"{int(sel.sum())} faces")
        return {"FINISHED"}


class MOOSE_OT_boundary_select(bpy.types.Operator):
    """Select the faces of the active boundary on the active object"""

    bl_idname = "moose.boundary_select"
    bl_label = "Select faces"
    bl_options = {"REGISTER", "UNDO"}

    def execute(self, context):
        s = context.scene.moose
        obj = context.active_object
        if obj is None or obj.type != "MESH" or not (0 <= s.active_boundary < len(s.boundaries)):
            return {"CANCELLED"}
        uid = s.boundaries[s.active_boundary].uid
        was_edit = obj.mode == "EDIT"
        if was_edit:
            bpy.ops.object.mode_set(mode="OBJECT")
        tags = bridge.face_tags(obj.data)
        obj.data.polygons.foreach_set("select", tags == uid)
        if was_edit:
            bpy.ops.object.mode_set(mode="EDIT")
        return {"FINISHED"}


class MOOSE_OT_validate(bpy.types.Operator):
    """Check the regions (closed, not overlapping, shared faces) and the case (names, units, ranges)"""

    bl_idname = "moose.validate"
    bl_label = "Validate"

    def execute(self, context):
        _, _, errors = validate(context)
        s = context.scene.moose
        s.status = f"{errors} errors" if errors else "The geometry and the case are consistent"
        if errors:
            self.report({"ERROR"}, s.issues[0].message if len(s.issues) else "validation failed")
            return {"CANCELLED"}
        return {"FINISHED"}


class MOOSE_OT_export(bpy.types.Operator):
    """Write the run folder: patches, case, volume mesh (Gmsh, separate process) and input file"""

    bl_idname = "moose.export"
    bl_label = "Export and mesh"

    def execute(self, context):
        s = context.scene.moose
        cplx, case, errors = validate(context)
        if errors or cplx is None or case is None:
            self.report({"ERROR"}, s.issues[0].message if len(s.issues) else "validation failed")
            return {"CANCELLED"}
        try:
            folder = run_folder(context)
            if runner.input_was_edited(folder) and not s.allow_overwrite:
                raise runner.RunError("input.i of this run was edited by hand; tick "
                                      "'Overwrite an edited input' or choose another run name")
            report = runner.prepare(folder, cplx, case, solver_path(context), mesher_python(context))
        except (ValueError, OSError, mesher.MeshError, runner.RunError, writer.WriterError) as e:
            s.status = str(e)
            self.report({"ERROR"}, str(e))
            return {"CANCELLED"}
        s.allow_overwrite = False
        s.status = (f"Mesh: {report['elements']} elements, {report['nodes']} nodes, "
                    f"smallest shape {report['quality']['min']:.2f}")
        for w in report["warnings"]:
            item = s.issues.add()
            item.level, item.message = "warning", w
        return {"FINISHED"}


_job: dict = {}


class MOOSE_OT_solve(bpy.types.Operator):
    """Check the input and start moose-rs on the run folder as a separate process"""

    bl_idname = "moose.solve"
    bl_label = "Solve"

    wait: BoolProperty(default=False, description="Block until the solver has finished (for scripts)")

    def _finish(self, context):
        s = context.scene.moose
        s.busy = False
        err = _job.get("error")
        if err:
            s.status = err
            self.report({"ERROR"}, err)
            return {"CANCELLED"}
        s.status = f"Solved in {_job['record']['seconds']} s (unvalidated)"
        return {"FINISHED"}

    def execute(self, context):
        s = context.scene.moose
        if s.busy:
            self.report({"ERROR"}, "A solve is running")
            return {"CANCELLED"}
        try:
            folder = run_folder(context)
            if not (folder / "input.i").exists():
                raise ValueError("export the run first")
            reasons = writer.check_text((folder / "input.i").read_text())
            if reasons:
                raise ValueError("the input is not approved for running: " + "; ".join(reasons))
        except (ValueError, OSError) as e:
            self.report({"ERROR"}, str(e))
            return {"CANCELLED"}
        solver = solver_path(context)
        _job.clear()

        def work():
            try:
                _job["record"] = runner.solve(folder, solver)
            except runner.RunError as e:
                _job["error"] = str(e)
            except Exception as e:  # shown to the user, never swallowed
                _job["error"] = f"{type(e).__name__}: {e}"

        s.busy = True
        if self.wait or bpy.app.background:
            work()
            return self._finish(context)
        s.status = "Solving ..."
        self._thread = threading.Thread(target=work, daemon=True)
        self._thread.start()
        wm = context.window_manager
        self._timer = wm.event_timer_add(0.5, window=context.window)
        wm.modal_handler_add(self)
        return {"RUNNING_MODAL"}

    def modal(self, context, event):
        if event.type != "TIMER" or self._thread.is_alive():
            return {"PASS_THROUGH"}
        context.window_manager.event_timer_remove(self._timer)
        out = self._finish(context)
        for area in context.screen.areas:
            area.tag_redraw()
        return out


class MOOSE_OT_import(bpy.types.Operator):
    """Show the solved temperature on the outer surface, with a legend"""

    bl_idname = "moose.import_results"
    bl_label = "Import results"
    bl_options = {"REGISTER", "UNDO"}

    legend: BoolProperty(name="Legend", default=True)

    def execute(self, context):
        s = context.scene.moose
        try:
            folder = run_folder(context)
            obj = bridge.import_results(context, folder, cmap=s.cmap)
            if self.legend:
                bridge.add_legend(context, obj)
        except (ValueError, OSError, runner.RunError) as e:
            self.report({"ERROR"}, str(e))
            return {"CANCELLED"}
        s.status = (f"{obj['moose_field']}: {obj['moose_min']:.6g} to {obj['moose_max']:.6g} K, "
                    f"{obj['moose_steps']} steps (unvalidated)")
        return {"FINISHED"}


# ---------------------------------------------------------------------------------------------
# panels


class MOOSE_UL_boundaries(bpy.types.UIList):
    def draw_item(self, _context, layout, _data, item, _icon, _active_data, _active_propname):
        row = layout.row(align=True)
        row.prop(item, "name", text="", emboss=False, icon="FACESEL")
        row.label(text=item.kind.replace("_", " "))


class _Panel:
    bl_space_type = "VIEW_3D"
    bl_region_type = "UI"
    bl_category = "MOOSE"


class MOOSE_PT_regions(_Panel, bpy.types.Panel):
    bl_label = "Regions and materials"
    bl_idname = "MOOSE_PT_regions"

    def draw(self, context):
        layout = self.layout
        row = layout.row(align=True)
        row.operator("moose.tag_region", icon="MESH_CUBE")
        row.operator("moose.untag_region", text="", icon="X")
        obj = context.active_object
        if obj is None or obj.type != "MESH" or bridge.is_result(obj):
            layout.label(text="Select a closed mesh object")
            return
        if not obj.moose_region:
            layout.label(text=f"'{obj.name}' is not a region")
            return
        col = layout.column()
        col.prop(obj, "moose_region")
        col.prop(obj, "moose_conductivity")
        if context.scene.moose.physics == "heat_conduction_transient":
            col.prop(obj, "moose_density")
            col.prop(obj, "moose_specific_heat")
        col.prop(obj, "moose_heat_source")
        col.prop(obj, "moose_source")
        col.prop(obj, "moose_mesh_size")


class MOOSE_PT_boundaries(_Panel, bpy.types.Panel):
    bl_label = "Boundaries"
    bl_idname = "MOOSE_PT_boundaries"

    def draw(self, context):
        layout = self.layout
        s = context.scene.moose
        row = layout.row()
        row.template_list("MOOSE_UL_boundaries", "", s, "boundaries", s, "active_boundary", rows=3)
        col = row.column(align=True)
        col.operator("moose.boundary_add", text="", icon="ADD")
        col.operator("moose.boundary_remove", text="", icon="REMOVE")
        row = layout.row(align=True)
        row.operator("moose.boundary_assign", text="Assign").clear = False
        row.operator("moose.boundary_assign", text="Clear").clear = True
        row.operator("moose.boundary_select", text="Select")
        if 0 <= s.active_boundary < len(s.boundaries):
            b = s.boundaries[s.active_boundary]
            col = layout.column()
            col.prop(b, "kind")
            if b.kind == "temperature":
                col.prop(b, "value", text="Temperature (K)")
            elif b.kind == "heat_flux":
                col.prop(b, "value", text="Flux into the body (W/m²)")
            elif b.kind == "convection":
                col.prop(b, "coefficient", text="h (W/(m² K))")
                col.prop(b, "ambient", text="Ambient (K)")
        layout.label(text="Faces without a name are insulated.")


class MOOSE_PT_case(_Panel, bpy.types.Panel):
    bl_label = "Case and run"
    bl_idname = "MOOSE_PT_case"

    def draw(self, context):
        layout = self.layout
        s = context.scene.moose
        col = layout.column()
        col.prop(s, "physics")
        col.prop(s, "mesh_size")
        col.prop(s, "mesh_order")
        col.prop(s, "max_elements")
        col.prop(s, "initial_temperature", text="Initial temperature (K)")
        if s.physics == "heat_conduction_transient":
            col.prop(s, "end_time", text="End time (s)")
            col.prop(s, "dt", text="Time step (s)")
        col.prop(s, "project")
        col.prop(s, "run")
        layout.operator("moose.validate", icon="CHECKMARK")
        try:
            edited = runner.input_was_edited(run_folder(context))
        except ValueError:
            edited = False
        if edited:
            layout.prop(s, "allow_overwrite")
        layout.operator("moose.export", icon="EXPORT")
        row = layout.row()
        row.enabled = not s.busy
        row.operator("moose.solve", icon="PLAY")
        row = layout.row(align=True)
        row.prop(s, "cmap", text="")
        row.operator("moose.import_results", icon="IMPORT")
        if s.status:
            layout.label(text=s.status)
        for i in s.issues:
            layout.label(text=i.message[:160], icon="ERROR" if i.level == "error" else "INFO")
        if not os.environ.get("MOOSE_RS") and not solver_path(context):
            layout.label(text="Set the moose-rs executable in the add-on preferences", icon="INFO")


CLASSES = [
    MooseBoundary, MooseIssue, MooseSettings, MoosePreferences,
    MOOSE_OT_tag_region, MOOSE_OT_untag_region, MOOSE_OT_boundary_add, MOOSE_OT_boundary_remove,
    MOOSE_OT_boundary_assign, MOOSE_OT_boundary_select, MOOSE_OT_validate, MOOSE_OT_export,
    MOOSE_OT_solve, MOOSE_OT_import,
    MOOSE_UL_boundaries, MOOSE_PT_regions, MOOSE_PT_boundaries, MOOSE_PT_case,
]

_OBJECT_PROPS = {
    "moose_region": StringProperty(name="Region", description="Block name in the mesh; empty: not part of the case"),
    "moose_conductivity": FloatProperty(name="Conductivity", default=1.0, min=0.0, precision=4,
                                        description="Thermal conductivity, W/(m K)"),
    "moose_density": FloatProperty(name="Density", default=1000.0, min=0.0, description="kg/m³"),
    "moose_specific_heat": FloatProperty(name="Specific heat", default=1000.0, min=0.0, description="J/(kg K)"),
    "moose_heat_source": FloatProperty(name="Heat source", default=0.0, description="W/m³"),
    "moose_source": StringProperty(name="Source of values",
                                   description="Where the material values come from (handbook, data sheet)"),
    "moose_mesh_size": FloatProperty(name="Mesh size here", default=0.0, min=0.0, unit="LENGTH", precision=5,
                                     description="Target edge length on and in this region; 0: the size of the case"),
}


def register():
    for c in CLASSES:
        bpy.utils.register_class(c)
    bpy.types.Scene.moose = PointerProperty(type=MooseSettings)
    for name, prop in _OBJECT_PROPS.items():
        setattr(bpy.types.Object, name, prop)
    if bridge.on_frame not in bpy.app.handlers.frame_change_post:
        bpy.app.handlers.frame_change_post.append(bridge.on_frame)


def unregister():
    if bridge.on_frame in bpy.app.handlers.frame_change_post:
        bpy.app.handlers.frame_change_post.remove(bridge.on_frame)
    for name in _OBJECT_PROPS:
        delattr(bpy.types.Object, name)
    del bpy.types.Scene.moose
    for c in reversed(CLASSES):
        bpy.utils.unregister_class(c)

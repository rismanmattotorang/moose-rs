# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Gaussian R&D Team
"""The case: what is solved on which mesh, as plain data with a schema.

`normalise()` checks a case as it comes from a file, a panel or an assistant and returns it
with every quantity in SI, or raises `CaseError` with all findings. Nothing in a case is
executed: names are checked against a pattern, numbers are numbers, and unknown keys are
errors.
"""

from __future__ import annotations

import copy
import json
from pathlib import Path

from . import units
from .surface import NAME, Issue

SCHEMA_VERSION = "1.0"

PHYSICS = ("heat_conduction_steady", "heat_conduction_transient")
#: named in the schema so that a request for it gets a precise answer; see writer.missing_classes
PHYSICS_NOT_AVAILABLE = ("linear_elasticity", "thermal_expansion")

BC_TYPES = {
    "temperature": {"value": "temperature"},
    "heat_flux": {"value": "heat_flux"},
    "convection": {"heat_transfer_coefficient": "heat_transfer_coefficient", "ambient_temperature": "temperature"},
    "insulated": {},
}
MATERIAL_FIELDS = {
    "thermal_conductivity": "thermal_conductivity",
    "density": "density",
    "specific_heat": "specific_heat",
}

_quantity = {"type": ["number", "string"], "description": "SI number, or a string with a unit such as '45 W/(m K)'"}
_name = {"type": "string", "pattern": NAME.pattern}

#: JSON Schema (draft 2020-12) of a case file.
CASE_SCHEMA = {
    "$schema": "https://json-schema.org/draft/2020-12/schema",
    "title": "moosecase case",
    "type": "object",
    "additionalProperties": False,
    "required": ["schema", "physics", "mesh", "materials", "boundary_conditions"],
    "properties": {
        "schema": {"const": SCHEMA_VERSION},
        "title": {"type": "string", "maxLength": 200},
        "physics": {"enum": list(PHYSICS + PHYSICS_NOT_AVAILABLE)},
        "mesh": {
            "type": "object",
            "additionalProperties": False,
            "required": ["size"],
            "properties": {
                "size": {**_quantity, "description": "target edge length (m)"},
                "order": {"enum": [1, 2]},
                "max_elements": {"type": "integer", "minimum": 1},
            },
        },
        "initial_temperature": _quantity,
        "materials": {
            "type": "array",
            "items": {
                "type": "object",
                "additionalProperties": False,
                "required": ["block", "thermal_conductivity"],
                "properties": {
                    "block": _name,
                    "thermal_conductivity": _quantity,
                    "density": _quantity,
                    "specific_heat": _quantity,
                    "source": {"type": "string", "maxLength": 300,
                               "description": "where the values come from (handbook, data sheet, measurement)"},
                },
            },
        },
        "boundary_conditions": {
            "type": "array",
            "items": {
                "type": "object",
                "additionalProperties": False,
                "required": ["boundary", "type"],
                "properties": {
                    "boundary": _name,
                    "type": {"enum": list(BC_TYPES)},
                    "value": _quantity,
                    "heat_transfer_coefficient": _quantity,
                    "ambient_temperature": _quantity,
                },
            },
        },
        "heat_sources": {
            "type": "array",
            "items": {
                "type": "object",
                "additionalProperties": False,
                "required": ["block", "value"],
                "properties": {"block": _name, "value": {**_quantity, "description": "W/m^3"}},
            },
        },
        "time": {
            "type": "object",
            "additionalProperties": False,
            "required": ["end", "dt"],
            "properties": {"end": _quantity, "dt": _quantity, "scheme": {"enum": ["implicit-euler", "bdf2"]}},
        },
        "probes": {
            "type": "array",
            "items": {
                "type": "object",
                "additionalProperties": False,
                "required": ["name", "point"],
                "properties": {
                    "name": _name,
                    "point": {"type": "array", "items": {"type": "number"}, "minItems": 3, "maxItems": 3},
                },
            },
        },
    },
}


class CaseError(ValueError):
    def __init__(self, issues: list[Issue]):
        self.issues = issues
        super().__init__("; ".join(str(i) for i in issues if i.level == "error") or "case rejected")


def _keys(obj: dict, spec: dict, where: str, issues: list[Issue]) -> bool:
    if not isinstance(obj, dict):
        issues.append(Issue("error", "type", f"{where} must be an object", where))
        return False
    ok = True
    for k in obj:
        if k not in spec["properties"]:
            issues.append(Issue("error", "unknown-key", f"{where} has an unknown key '{k}'", where))
            ok = False
    for k in spec.get("required", []):
        if k not in obj:
            issues.append(Issue("error", "missing", f"{where} lacks '{k}'", where))
            ok = False
    return ok


def normalise(case: dict, regions: list[str] | None = None, boundaries: list[str] | None = None,
              extent: float | None = None) -> tuple[dict, list[Issue]]:
    """Returns the case in SI and the warnings; raises `CaseError` if anything is wrong.

    With `regions` and `boundaries` (from the geometry) the names in the case are checked
    against them: every region needs exactly one material and every condition an existing
    boundary.
    """
    issues: list[Issue] = []
    err = lambda code, msg, where="": issues.append(Issue("error", code, msg, where))  # noqa: E731
    warn = lambda code, msg, where="": issues.append(Issue("warning", code, msg, where))  # noqa: E731
    if not _keys(case, CASE_SCHEMA, "the case", issues):
        raise CaseError(issues)
    out = copy.deepcopy(case)
    if case["schema"] != SCHEMA_VERSION:
        err("schema", f"schema '{case['schema']}' is not supported; this is version {SCHEMA_VERSION}")
    physics = case["physics"]
    if physics in PHYSICS_NOT_AVAILABLE:
        err("physics", f"physics '{physics}' is not available: moose-rs has not registered the classes "
                       "of solid mechanics that it needs (see BlenderAI.md, section 3)")
    elif physics not in PHYSICS:
        err("physics", f"unknown physics '{physics}'; available: {', '.join(PHYSICS)}")
    transient = physics == "heat_conduction_transient"

    def q(obj, key, kind, where, required=True):
        if key not in obj:
            if required:
                err("missing", f"{where} lacks '{key}'", where)
            return None
        try:
            x = units.to_si(obj[key], kind)
        except units.UnitError as e:
            err("unit", f"{where}, {key}: {e}", where)
            return None
        odd = units.unusual(x, kind)
        if odd:
            warn("unusual", f"{where}, {key}: {odd}", where)
        obj[key] = x
        return x

    mesh = out["mesh"]
    if _keys(mesh, CASE_SCHEMA["properties"]["mesh"], "mesh", issues):
        size = q(mesh, "size", "length", "mesh")
        mesh.setdefault("order", 1)
        if mesh["order"] not in (1, 2):
            err("order", "mesh, order: must be 1 or 2", "mesh")
        if "max_elements" in mesh and not (isinstance(mesh["max_elements"], int) and mesh["max_elements"] > 0):
            err("type", "mesh, max_elements: must be a positive whole number", "mesh")
        if size and extent:
            if size > extent:
                warn("coarse", f"the mesh size {size:g} m is larger than the model ({extent:g} m)", "mesh")
            if extent / size > 400:
                warn("fine", f"the mesh size {size:g} m is {extent / size:.0f} times smaller than the model; "
                             "the mesh will be very large", "mesh")
    if "initial_temperature" in out:
        q(out, "initial_temperature", "temperature", "the case")
    elif transient:
        err("missing", "a transient case needs 'initial_temperature'")

    seen = set()
    if not isinstance(out["materials"], list) or not out["materials"]:
        err("missing", "the case has no material")
        out["materials"] = []
    for k, m in enumerate(out["materials"]):
        where = f"material {k + 1}"
        if not _keys(m, CASE_SCHEMA["properties"]["materials"]["items"], where, issues):
            continue
        b = m["block"]
        where = f"material of '{b}'"
        if not isinstance(b, str) or not NAME.match(b):
            err("name", f"{where}: not a usable block name", where)
            continue
        if b in seen:
            err("duplicate", f"block '{b}' has two materials", where)
        seen.add(b)
        if regions is not None and b not in regions:
            err("unknown-block", f"{where}: there is no region '{b}' (regions: {', '.join(regions) or 'none'})", where)
        q(m, "thermal_conductivity", "thermal_conductivity", where)
        q(m, "density", "density", where, required=transient)
        q(m, "specific_heat", "specific_heat", where, required=transient)
        if not str(m.get("source", "")).strip():
            warn("no-source", f"{where}: no source is named for the values", where)
    for r in regions or []:
        if r not in seen:
            err("no-material", f"region '{r}' has no material", r)

    fixes = 0
    seen_b = set()
    if not isinstance(out["boundary_conditions"], list):
        err("type", "boundary_conditions must be a list")
        out["boundary_conditions"] = []
    for k, bc in enumerate(out["boundary_conditions"]):
        where = f"condition {k + 1}"
        if not _keys(bc, CASE_SCHEMA["properties"]["boundary_conditions"]["items"], where, issues):
            continue
        b, t = bc["boundary"], bc["type"]
        where = f"condition on '{b}'"
        if not isinstance(b, str) or not NAME.match(b):
            err("name", f"{where}: not a usable boundary name", where)
            continue
        if t not in BC_TYPES:
            err("bc-type", f"{where}: unknown type '{t}'; available: {', '.join(BC_TYPES)}", where)
            continue
        if b in seen_b:
            err("duplicate", f"boundary '{b}' has two conditions", where)
        seen_b.add(b)
        if boundaries is not None and b not in boundaries:
            err("unknown-boundary",
                f"{where}: there is no boundary '{b}' (boundaries: {', '.join(boundaries) or 'none'})", where)
        fields = BC_TYPES[t]
        for key in ("value", "heat_transfer_coefficient", "ambient_temperature"):
            if key in bc and key not in fields:
                err("unknown-key", f"{where}: '{key}' does not belong to type '{t}'", where)
        for key, kind in fields.items():
            q(bc, key, kind, where)
        if t == "temperature" or (t == "convection" and bc.get("heat_transfer_coefficient")):
            fixes += 1
    for b in boundaries or []:
        if b not in seen_b:
            warn("unused-boundary", f"boundary '{b}' has no condition; it is insulated", b)
    if physics == "heat_conduction_steady" and fixes == 0:
        err("singular", "a steady case needs at least one boundary with a temperature or with convection; "
                        "otherwise the temperature is not determined")

    for k, s in enumerate(out.get("heat_sources", [])):
        where = f"heat source {k + 1}"
        if not _keys(s, CASE_SCHEMA["properties"]["heat_sources"]["items"], where, issues):
            continue
        if not isinstance(s["block"], str) or not NAME.match(s["block"]):
            err("name", f"{where}: not a usable block name", where)
            continue
        if regions is not None and s["block"] not in regions:
            err("unknown-block", f"{where}: there is no region '{s['block']}'", where)
        q(s, "value", "volumetric_heat_source", where)

    if transient:
        if "time" not in out:
            err("missing", "a transient case needs 'time' with 'end' and 'dt'")
        elif _keys(out["time"], CASE_SCHEMA["properties"]["time"], "time", issues):
            t = out["time"]
            end, dt = q(t, "end", "time", "time"), q(t, "dt", "time", "time")
            t.setdefault("scheme", "implicit-euler")
            if t["scheme"] not in ("implicit-euler", "bdf2"):
                err("scheme", "time, scheme: must be 'implicit-euler' or 'bdf2'", "time")
            if end is not None and dt is not None:
                if not (dt > 0 and end > 0):
                    err("time", "time: 'end' and 'dt' must be positive", "time")
                elif dt > end:
                    err("time", "time: 'dt' is larger than 'end'", "time")
                elif end / dt > 100_000:
                    err("time", f"time: {end / dt:.0f} steps are more than the limit of 100000", "time")
    elif "time" in out:
        err("unknown-key", "a steady case has no 'time'")

    names = set()
    for k, p in enumerate(out.get("probes", [])):
        where = f"probe {k + 1}"
        if not _keys(p, CASE_SCHEMA["properties"]["probes"]["items"], where, issues):
            continue
        pt = p["point"]
        ok = isinstance(pt, list) and len(pt) == 3 and all(
            isinstance(x, (int, float)) and not isinstance(x, bool) and x == x and abs(x) != float("inf") for x in pt
        )
        if not ok:
            err("type", f"{where}: 'point' must be three numbers (m)", where)
        if not isinstance(p["name"], str) or not NAME.match(p["name"]) or p["name"] in names:
            err("name", f"{where}: the name is not usable or used twice", where)
        names.add(p["name"])
    if "title" in out and (not isinstance(out["title"], str) or len(out["title"]) > 200 or "\n" in out["title"]):
        err("type", "title: must be one line of at most 200 characters")

    if any(i.level == "error" for i in issues):
        raise CaseError(issues)
    return out, issues


def load(path: str | Path) -> dict:
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def save(case: dict, path: str | Path) -> None:
    Path(path).write_text(json.dumps(case, indent=2) + "\n", encoding="utf-8")


def diff(old: dict, new: dict, prefix: str = "") -> list[str]:
    """Lines that say what changes from `old` to `new`, for a confirmation dialog."""
    lines = []
    if isinstance(old, dict) and isinstance(new, dict):
        for k in sorted(set(old) | set(new)):
            p = f"{prefix}.{k}" if prefix else k
            if k not in old:
                lines.append(f"+ {p} = {json.dumps(new[k])}")
            elif k not in new:
                lines.append(f"- {p} = {json.dumps(old[k])}")
            else:
                lines += diff(old[k], new[k], p)
    elif isinstance(old, list) and isinstance(new, list):
        for k in range(max(len(old), len(new))):
            p = f"{prefix}[{k}]"
            if k >= len(old):
                lines.append(f"+ {p} = {json.dumps(new[k])}")
            elif k >= len(new):
                lines.append(f"- {p} = {json.dumps(old[k])}")
            else:
                lines += diff(old[k], new[k], p)
    elif old != new:
        lines.append(f"~ {prefix}: {json.dumps(old)} -> {json.dumps(new)}")
    return lines

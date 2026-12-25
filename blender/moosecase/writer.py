# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Gaussian R&D Team
"""Input files of moose-rs from a case, from templates per physics.

Only classes of a fixed list are written (`CLASSES`), and before a file is written the list
is compared with what the solver has registered (`moose-rs --json`): a class that is missing
is an error that names it, never a substitution. `check_text` applies the same list to an
input that a person or an assistant has edited.
"""

from __future__ import annotations

import re

from .surface import NAME

#: physics -> classes its template may write
CLASSES = {
    "heat_conduction_steady": [
        "FileMeshGenerator", "HeatConduction", "BodyForce", "GenericConstantMaterial",
        "DirichletBC", "NeumannBC", "ConvectiveFluxFunction",
        "AreaPostprocessor", "VolumePostprocessor", "SideAverageValue", "SideDiffusiveFluxIntegral",
        "NodalExtremeValue", "PointValue", "Steady",
    ],
    "heat_conduction_transient": [
        "FileMeshGenerator", "HeatConduction", "HeatConductionTimeDerivative", "BodyForce",
        "GenericConstantMaterial", "DirichletBC", "NeumannBC", "ConvectiveFluxFunction",
        "AreaPostprocessor", "VolumePostprocessor", "SideAverageValue", "SideDiffusiveFluxIntegral",
        "NodalExtremeValue", "PointValue", "Transient", "ImplicitEuler", "BDF2",
    ],
}
#: what linear elasticity would need; none of it is registered in moose-rs 0.1
CLASSES_NOT_WRITTEN = {
    "linear_elasticity": ["ComputeIsotropicElasticityTensor", "ComputeSmallStrain",
                          "ComputeLinearElasticStress", "StressDivergenceTensors"],
}
ALLOWED = sorted({c for v in CLASSES.values() for c in v})


class WriterError(ValueError):
    pass


def missing_classes(physics: str, registered: set[str] | None) -> list[str]:
    """Classes the template of `physics` needs that the solver has not registered."""
    need = CLASSES.get(physics) or CLASSES_NOT_WRITTEN.get(physics, [])
    if registered is None:
        return []
    return [c for c in need if c not in registered]


def _num(x: float) -> str:
    return repr(float(x))


class _Out:
    def __init__(self):
        self.lines: list[str] = []

    def block(self, name: str, entries: list[tuple[str, dict]] | None = None, **params):
        self.lines.append(f"[{name}]")
        for k, v in params.items():
            self.lines.append(f"  {k} = {v}")
        for sub, p in entries or []:
            self.lines.append(f"  [{sub}]")
            for k, v in p.items():
                self.lines.append(f"    {k} = {v}")
            self.lines.append("  []")
        self.lines.append("[]")
        self.lines.append("")


def write_input(case: dict, mesh_file: str = "mesh.e", side_sets: list[str] | None = None,
                blocks: list[str] | None = None, registered: set[str] | None = None) -> str:
    """The input file of a normalised case (`case.normalise`) as text.

    `side_sets` and `blocks` are the names in the mesh; each gets its area or volume and, for
    side sets, the average temperature and the conducted heat flow as postprocessors. With
    `registered` (class names of the solver) a missing class raises `WriterError`.
    """
    physics = case["physics"]
    if physics not in CLASSES:
        need = CLASSES_NOT_WRITTEN.get(physics)
        if need:
            raise WriterError(
                f"physics '{physics}' is not written: moose-rs has not registered "
                f"{', '.join(need)}"
            )
        raise WriterError(f"unknown physics '{physics}'")
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", mesh_file) or ".." in mesh_file:
        raise WriterError("the mesh file must be a plain file name in the run folder")
    transient = physics == "heat_conduction_transient"
    used: set[str] = set()
    o = _Out()
    title = case.get("title", "")
    o.lines.append(f"# {physics}{': ' + title if title else ''}")
    o.lines.append("# Written by moosecase from case.json. SI units; temperatures in kelvin.")
    o.lines.append("# Boundaries without a condition are insulated.")
    o.lines.append("")

    def obj(type_: str, **p) -> dict:
        used.add(type_)
        return {"type": type_, **p}

    o.block("Mesh", [("file", obj("FileMeshGenerator", file=mesh_file))])
    var = {"initial_condition": _num(case.get("initial_temperature", 300.0))}
    if case["mesh"].get("order", 1) == 2:
        var = {"order": "SECOND", **var}
    o.block("Variables", [("T", var)])

    kernels = [("conduction", obj("HeatConduction", variable="T"))]
    if transient:
        kernels.append(("storage", obj("HeatConductionTimeDerivative", variable="T")))
    for s in case.get("heat_sources", []):
        kernels.append((f"source_{s['block']}", obj("BodyForce", variable="T", block=s["block"], value=_num(s["value"]))))
    o.block("Kernels", kernels)

    mats = []
    for m in case["materials"]:
        names, values = ["thermal_conductivity"], [_num(m["thermal_conductivity"])]
        if transient:
            names += ["density", "specific_heat"]
            values += [_num(m["density"]), _num(m["specific_heat"])]
        mats.append((m["block"], obj("GenericConstantMaterial", block=m["block"],
                                     prop_names=f"'{' '.join(names)}'", prop_values=f"'{' '.join(values)}'")))
    o.block("Materials", mats)

    bcs = []
    for bc in case["boundary_conditions"]:
        b, t = bc["boundary"], bc["type"]
        if t == "temperature":
            bcs.append((b, obj("DirichletBC", variable="T", boundary=b, value=_num(bc["value"]))))
        elif t == "heat_flux":
            # NeumannBC adds `value` to the residual as heat entering the body, W/m^2
            bcs.append((b, obj("NeumannBC", variable="T", boundary=b, value=_num(bc["value"]))))
        elif t == "convection":
            bcs.append((b, obj("ConvectiveFluxFunction", variable="T", boundary=b,
                               coefficient=_num(bc["heat_transfer_coefficient"]),
                               T_infinity=_num(bc["ambient_temperature"]))))
    if bcs:
        o.block("BCs", bcs)

    pps = []
    for b in side_sets or []:
        pps.append((f"area_{b}", obj("AreaPostprocessor", boundary=b)))
        pps.append((f"T_avg_{b}", obj("SideAverageValue", variable="T", boundary=b)))
        pps.append((f"flow_{b}", obj("SideDiffusiveFluxIntegral", variable="T", boundary=b,
                                     diffusivity="thermal_conductivity")))
    for b in blocks or []:
        pps.append((f"volume_{b}", obj("VolumePostprocessor", block=b)))
    pps.append(("T_min", obj("NodalExtremeValue", variable="T", value_type="min")))
    pps.append(("T_max", obj("NodalExtremeValue", variable="T", value_type="max")))
    for p in case.get("probes", []):
        pps.append((f"probe_{p['name']}", obj("PointValue", variable="T",
                                              point=f"'{' '.join(_num(x) for x in p['point'])}'")))
    for name, _ in pps:
        if len(name) > 32 or not NAME.match(name):
            raise WriterError(f"the postprocessor name '{name}' is too long; shorten the boundary or block name")
    o.block("Postprocessors", pps)

    if transient:
        t = case["time"]
        scheme = {"implicit-euler": "ImplicitEuler", "bdf2": "BDF2"}[t.get("scheme", "implicit-euler")]
        used.update(("Transient", scheme))
        o.block("Executioner", [("TimeIntegrator", {"type": scheme})], type="Transient",
                solve_type="NEWTON", dt=_num(t["dt"]), end_time=_num(t["end"]),
                nl_rel_tol="1e-10", nl_abs_tol="1e-12", l_tol="1e-10", l_max_its="500")
    else:
        used.add("Steady")
        o.block("Executioner", type="Steady", solve_type="NEWTON",
                nl_rel_tol="1e-10", nl_abs_tol="1e-12", l_tol="1e-10", l_max_its="500")
    o.block("Outputs", exodus="true", csv="true")

    if registered is not None:
        lack = sorted(c for c in used if c not in registered)
        if lack:
            raise WriterError(f"moose-rs has not registered {', '.join(lack)}; the input is not written")
    return "\n".join(o.lines).rstrip() + "\n"


_TYPE = re.compile(r"^\s*type\s*=\s*(\S+)", re.M)
_PATH_PARAM = re.compile(r"^\s*(\w*file\w*|\w*path\w*|\w*dir\w*|file_base|input_files)\s*=\s*(.+?)\s*(?:#.*)?$", re.M | re.I)
_FORBIDDEN_BLOCKS = re.compile(r"^\s*\[\s*(MultiApps|Transfers|Controls|UserObjects|Problem|Application)\s*\]", re.M)


def check_text(text: str) -> list[str]:
    """Reasons why an edited input must not be run by the tools; empty if there is none.

    This is a filter over the text, not a parser: it refuses classes outside `ALLOWED`,
    blocks that start other programs or load code, includes, and file parameters that leave
    the run folder. The solver's own `--check-input` still decides whether the input is valid.
    """
    out = []
    for t in _TYPE.findall(text):
        t = t.strip("'\"")
        if t not in ALLOWED:
            out.append(f"class '{t}' is not on the list of approved classes")
    for b in _FORBIDDEN_BLOCKS.findall(text):
        out.append(f"block [{b}] is not approved")
    if re.search(r"^\s*!include\b", text, re.M):
        out.append("'!include' is not approved")
    if "${" in text:
        out.append("'${...}' expressions are not approved")
    for name, value in _PATH_PARAM.findall(text):
        v = value.strip("'\" ")
        if "/" in v or "\\" in v or ".." in v or v.startswith("~"):
            out.append(f"parameter '{name}' leaves the run folder: {v}")
    return sorted(set(out))

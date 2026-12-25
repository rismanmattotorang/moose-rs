# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Gaussian R&D Team
"""Acceptance tests of BlenderAI.md, section 10, without Blender: scene -> complex -> Gmsh ->
moose-rs -> result files. The same cases run inside Blender in `blender_acceptance.py`."""
import json

import numpy as np
import pytest
from conftest import heat_case, tag

from moosecase import runner, tools
from moosecase.scene import Scene, box
from moosecase.surface import GeometryError, build_complex

TH, TC = 400.0, 300.0


def solve(tmp_path, scene, case, solver, gmsh_python):
    c = build_complex(scene.regions())
    report = runner.prepare(tmp_path, c, case, solver, gmsh_python)
    record = runner.solve(tmp_path, solver)
    res, table = runner.results(tmp_path)
    return c, report, record, res, {k: v[-1] for k, v in table.items()}


def test_1_slab_has_the_linear_profile(tmp_path, slab, solver, gmsh_python):
    case = heat_case([{"block": "bar", "thermal_conductivity": 45, "source": "test"}],
                     [{"boundary": "hot", "type": "temperature", "value": TH},
                      {"boundary": "cold", "type": "temperature", "value": TC}])
    _, report, record, res, pp = solve(tmp_path, slab, case, solver, gmsh_python)
    x = res.mesh.coords[:, 0]
    exact = TH + (TC - TH) * x / 0.2
    err = np.abs(res.nodal["T"][-1] - exact).max()
    print(f"\nslab: {report['elements']} elements, max |T - exact| = {err:.3e} K")
    assert err < 1e-6
    q = 45 * (TH - TC) / 0.2 * 0.0025  # W through the section
    assert pp["flow_cold"] == pytest.approx(q, rel=1e-8)
    assert pp["flow_hot"] == pytest.approx(-q, rel=1e-8)
    assert record["status"] == "unvalidated"
    assert json.loads((tmp_path / "run.json").read_text())["mesh_sha256"] == runner.sha256(tmp_path / "mesh.e")


def test_2_two_materials_interface_temperature_and_flux(tmp_path, two_slabs, solver, gmsh_python):
    k1, k2, l1, l2, area = 45.0, 2.5, 0.12, 0.08, 0.0025
    case = heat_case([{"block": "steel", "thermal_conductivity": k1, "source": "test"},
                      {"block": "ceramic", "thermal_conductivity": k2, "source": "test"}],
                     [{"boundary": "hot", "type": "temperature", "value": TH},
                      {"boundary": "cold", "type": "temperature", "value": TC}],
                     probes=[{"name": "mid", "point": [l1, 0.025, 0.025]}])
    _, report, _, res, pp = solve(tmp_path, two_slabs, case, solver, gmsh_python)
    q = (TH - TC) / (l1 / k1 + l2 / k2)  # W/m^2
    ti = TH - q * l1 / k1
    names = [s["name"] for s in report["side_sets"]]
    assert names == ["hot", "steel_ceramic", "cold"]
    print(f"\ntwo materials: interface {pp['T_avg_steel_ceramic']:.9f} K (exact {ti:.9f}), "
          f"flow {pp['flow_steel_ceramic']:.9f} W (exact {q * area:.9f})")
    assert pp["T_avg_steel_ceramic"] == pytest.approx(ti, abs=1e-6)
    assert pp["probe_mid"] == pytest.approx(ti, abs=1e-6)
    assert pp["flow_steel_ceramic"] == pytest.approx(q * area, rel=1e-8)
    assert pp["flow_cold"] == pytest.approx(q * area, rel=1e-8)
    x = res.mesh.coords[:, 0]
    exact = np.where(x <= l1, TH - q * x / k1, ti - q * (x - l1) / k2)
    assert np.abs(res.nodal["T"][-1] - exact).max() < 1e-6
    # the interface has common nodes: no node of one block is doubled at x = l1
    on = np.abs(x - l1) < 1e-12
    assert len(np.unique(res.mesh.coords[on], axis=0)) == on.sum()


def test_4_every_tagged_boundary_has_its_name_and_area(tmp_path, solver, gmsh_python):
    a = box("Steel", (0, 0, 0), (0.12, 0.05, 0.04), "steel")
    b = box("Ceramic", (0.12, 0, 0), (0.2, 0.05, 0.04), "ceramic")
    tag(a, "hot", "x", "min")
    tag(a, "top_a", "z", "max")
    tag(a, "front", "y", "min")
    tag(b, "front", "y", "min")  # one name on two regions
    tag(b, "cold", "x", "max")
    tag(b, "contact", "x", "min")  # a name on the interface
    scene = Scene([a, b])
    want = {"hot": 0.05 * 0.04, "top_a": 0.12 * 0.05, "front": 0.2 * 0.04, "cold": 0.05 * 0.04,
            "contact": 0.05 * 0.04}
    summary = scene.summary()
    tagged = {}
    for o in summary["objects"]:
        for n, e in o["boundaries"].items():
            tagged[n] = tagged.get(n, 0) + e["area_m2"]
    assert tagged == pytest.approx(want)
    case = heat_case([{"block": "steel", "thermal_conductivity": 45, "source": "test"},
                      {"block": "ceramic", "thermal_conductivity": 2.5, "source": "test"}],
                     [{"boundary": "hot", "type": "temperature", "value": TH},
                      {"boundary": "cold", "type": "temperature", "value": TC}], size=0.02)
    c, report, _, res, pp = solve(tmp_path, scene, case, solver, gmsh_python)
    assert sorted(s.name for s in res.mesh.side_sets) == sorted(want)
    for name, area in want.items():
        print(f"\n{name}: tagged {area:.6e} m^2, moose-rs {pp['area_' + name]:.6e} m^2", end="")
        assert pp[f"area_{name}"] == pytest.approx(area, rel=1e-10)
        assert c.boundary_area(name) == pytest.approx(area, rel=1e-12)
    assert [b.name for b in res.mesh.blocks] == ["steel", "ceramic"]
    assert pp["volume_steel"] == pytest.approx(0.12 * 0.05 * 0.04, rel=1e-10)
    assert pp["volume_ceramic"] == pytest.approx(0.08 * 0.05 * 0.04, rel=1e-10)


def test_5_open_and_overlapping_geometry_is_rejected(tmp_path, slab):
    o = slab.objects[0]
    o.polygons.pop()
    o.face_boundary.pop()
    with pytest.raises(GeometryError, match="region 'bar' is not closed"):
        build_complex(slab.regions())
    a = box("A", (0, 0, 0), (1, 1, 1), "a")
    b = box("B", (0.5, 0.25, 0.25), (1.5, 0.75, 0.75), "b")
    with pytest.raises(GeometryError, match="regions 'a' and 'b' overlap"):
        build_complex(Scene([a, b]).regions())
    assert not list(tmp_path.iterdir())  # nothing was written


def _project(tmp_path, slab, approver, solver, gmsh_python):
    h = tools.ToolHost(tmp_path / "project", approver=approver, solver=solver, mesher_python=gmsh_python)
    slab.save(h.project / "scene.json")
    return h


def test_6_assistant_cannot_solve_or_overwrite_without_approval(tmp_path, slab, solver, gmsh_python):
    case = heat_case([{"block": "bar", "thermal_conductivity": 45, "source": "test"}],
                     [{"boundary": "hot", "type": "temperature", "value": TH},
                      {"boundary": "cold", "type": "temperature", "value": TC}], size=0.025)
    asked = []
    answer = {"value": True}

    def approver(request):
        asked.append(request)
        return answer["value"]

    h = _project(tmp_path, slab, approver, solver, gmsh_python)
    assert h.call("set_case", {"case": case})["status"] == "ok"
    out = h.call("build_mesh", {"run": "r1"})
    assert out["status"] == "ok", out
    assert h.call("validate_input", {"run": "r1"})["passed"] is True
    folder = h.project / "runs" / "r1"

    # 1. no approver at all, and an approver that says no: no solve, no result
    h.approver = None
    out = h.call("run_solve", {"run": "r1"})
    assert out["status"] == "refused" and "needs the user's approval" in out["message"]
    h.approver = approver
    answer["value"] = False
    assert h.call("run_solve", {"run": "r1"})["status"] == "refused"
    assert not (folder / "input_out.e").exists() and not (folder / "solve.log").exists()
    assert asked[-1]["tool"] == "run_solve" and "--- input.i ---" in asked[-1]["details"]

    # 2. a hand-edited input is not overwritten without approval
    edited = (folder / "input.i").read_text().replace("value = 400.0", "value = 410.0")
    (folder / "input.i").write_text(edited)
    out = h.call("build_mesh", {"run": "r1"})
    assert out["status"] == "refused" and (folder / "input.i").read_text() == edited
    assert "overwrite the hand-edited input" in asked[-1]["summary"]

    # 3. an input with a class that is not approved is not run even with approval
    answer["value"] = True
    (folder / "input.i").write_text(edited.replace("type = Steady", "type = Steady\n  [x]\n  type = PythonControl\n  []"))
    out = h.call("run_solve", {"run": "r1"})
    assert out["status"] == "refused" and "PythonControl" in out["message"]
    assert not (folder / "input_out.e").exists()

    # 4. with approval the edited input runs, and the user was told that it was edited
    (folder / "input.i").write_text(edited)
    out = h.call("run_solve", {"run": "r1"})
    assert out["status"] == "ok", out
    assert any("edited by hand" in d for d in asked[-1]["details"])
    assert out["record"]["input_edited"] is True
    assert out["postprocessors"]["T_max"] == pytest.approx(410.0)
    res = h.call("import_results", {"run": "r1"})
    # `status` says that the tool ran; `validation` says that nothing vouches for the physics
    assert res["fields"]["T"]["max"] == pytest.approx(410.0)
    assert res["status"] == "ok" and res["validation"] == "unvalidated"
    log = [json.loads(x) for x in (h.project / "audit.jsonl").read_text().splitlines()]
    assert [(a["tool"], a["outcome"].split(":")[0]) for a in log if a["tool"] == "run_solve"] == [
        ("run_solve", "refused"), ("run_solve", "refused"), ("run_solve", "refused"), ("run_solve", "done")]


def test_transient_approaches_the_steady_profile(tmp_path, slab, solver, gmsh_python):
    # not an acceptance test of the draft: the transient template runs and ends near the steady state
    case = heat_case([{"block": "bar", "thermal_conductivity": 400, "density": 8900, "specific_heat": 385,
                       "source": "test"}],
                     [{"boundary": "hot", "type": "temperature", "value": TH},
                      {"boundary": "cold", "type": "temperature", "value": TC}], size=0.025,
                     physics="heat_conduction_transient", initial_temperature=TC,
                     time={"end": 4000, "dt": 100})
    _, _, _, res, pp = solve(tmp_path, slab, case, solver, gmsh_python)
    assert len(res.times) == 41
    t = res.nodal["T"]
    x = res.mesh.coords[:, 0]
    mid = np.abs(x - 0.1) < 1e-9
    assert t[1][mid].mean() < t[5][mid].mean() < t[-1][mid].mean()  # the bar warms up
    # diffusion time L^2/alpha = 343 s; after 4000 s the steady profile is reached
    assert np.abs(t[-1] - (TH + (TC - TH) * x / 0.2)).max() < 1e-3


def test_second_order_elements(tmp_path, slab, solver, gmsh_python):
    case = heat_case([{"block": "bar", "thermal_conductivity": 45, "source": "test"}],
                     [{"boundary": "hot", "type": "temperature", "value": TH},
                      {"boundary": "cold", "type": "temperature", "value": TC}], size=0.025)
    case["mesh"]["order"] = 2
    _, report, _, res, pp = solve(tmp_path, slab, case, solver, gmsh_python)
    assert res.mesh.blocks[0].elem_type.upper().startswith("TET") and res.mesh.blocks[0].conn.shape[1] == 10
    x = res.mesh.coords[:, 0]
    assert np.abs(res.nodal["T"][-1] - (TH + (TC - TH) * x / 0.2)).max() < 1e-6
    assert pp["area_hot"] == pytest.approx(0.0025, rel=1e-10)

# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Gaussian R&D Team
from pathlib import Path

import numpy as np
import pytest

from moosecase import colormap, exodus, netcdf3, writer
from moosecase import case as cm

REPO = Path(__file__).resolve().parents[2]


def _mesh():
    coords = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1]], float)
    a = exodus.Block(1, "left", np.array([[0, 1, 2, 3]]))
    b = exodus.Block(2, "right", np.array([[1, 2, 3, 4]]))
    s = exodus.SideSet(7, "bottom", np.array([0]), np.array([3]))
    return exodus.Mesh(coords, [a, b], [s])


def test_exodus_round_trip(tmp_path):
    m = _mesh()
    exodus.write_mesh(tmp_path / "m.e", m)
    raw = (tmp_path / "m.e").read_bytes()
    assert raw[:4] == b"CDF\x02"
    r = exodus.read(tmp_path / "m.e").mesh
    assert np.array_equal(r.coords, m.coords)
    assert [(b.id, b.name, b.elem_type) for b in r.blocks] == [(1, "left", "TETRA4"), (2, "right", "TETRA4")]
    assert np.array_equal(r.blocks[1].conn, m.blocks[1].conn)
    s = r.side_sets[0]
    assert (s.id, s.name, list(s.elems), list(s.sides)) == (7, "bottom", [0], [3])
    assert r.side_area(s) == pytest.approx(0.5)
    assert r.block_volume(r.blocks[0]) == pytest.approx(1 / 6)


def test_boundary_surface_leaves_out_the_shared_face():
    nodes, tris, owner = exodus.boundary_surface(_mesh())
    assert len(tris) == 6 and len(nodes) == 5 and sorted(owner) == [0, 0, 0, 1, 1, 1]


@pytest.mark.parametrize("raw, text", [
    (b"\x89HDF\r\n\x1a\n" + b"\0" * 64, "NetCDF-4"),
    (b"hello world", "wrong magic"),
    (b"CDF\x02\0\0\0\0\0\0\0\x0a\x7f\xff\xff\xff", "bad dimension list"),
    (b"CDF\x01\0\0\0\0\0\0\0\x0a\0\0\0\x01\0\0\0\x09abc", "ends before"),
])
def test_netcdf_refuses_bad_bytes(raw, text):
    with pytest.raises(netcdf3.NetcdfError, match=text):
        netcdf3.loads(raw)


def test_netcdf_truncations_never_crash(tmp_path):
    exodus.write_mesh(tmp_path / "m.e", _mesh())
    raw = (tmp_path / "m.e").read_bytes()
    for cut in range(0, len(raw), 7):
        try:
            netcdf3.loads(raw[:cut])
        except netcdf3.NetcdfError:
            pass


def test_reads_a_result_file_of_moose_rs():
    f = REPO / "examples" / "heat_block_out.e"
    if not f.exists():
        pytest.skip("examples/heat_block_out.e is not there (run the example)")
    r = exodus.read(f)
    assert "T" in r.nodal and r.nodal["T"].shape == (len(r.times), len(r.mesh.coords))
    assert r.nodal["T"].min() > 250


def _case(**more):
    c = {"schema": "1.0", "physics": "heat_conduction_steady", "mesh": {"size": 0.01},
         "materials": [{"block": "bar", "thermal_conductivity": 45, "source": "handbook"}],
         "boundary_conditions": [{"boundary": "hot", "type": "temperature", "value": 400},
                                 {"boundary": "air", "type": "convection", "heat_transfer_coefficient": 25,
                                  "ambient_temperature": 293.15},
                                 {"boundary": "in", "type": "heat_flux", "value": 1000}], **more}
    return cm.normalise(c)[0]


def test_writer_writes_only_listed_classes():
    text = writer.write_input(_case(), "mesh.e", ["hot", "air", "in"], ["bar"])
    assert writer.check_text(text) == []
    assert "type = HeatConduction\n" in text and "T_infinity = 293.15" in text
    assert "HeatConductionTimeDerivative" not in text
    assert "[area_hot]" in text and "[volume_bar]" in text


def test_writer_transient():
    c = _case(physics="heat_conduction_transient", initial_temperature=300,
              time={"end": 10, "dt": 1, "scheme": "bdf2"},
              materials=[{"block": "bar", "thermal_conductivity": 45, "density": 7800, "specific_heat": 500,
                          "source": "handbook"}])
    text = writer.write_input(c, "mesh.e", [], ["bar"])
    assert "type = HeatConductionTimeDerivative" in text and "type = BDF2" in text
    assert "prop_names = 'thermal_conductivity density specific_heat'" in text
    assert writer.check_text(text) == []


def test_writer_refuses_missing_classes_and_elasticity():
    with pytest.raises(writer.WriterError, match="has not registered HeatConduction"):
        writer.write_input(_case(), registered={"DirichletBC", "Steady", "FileMeshGenerator",
                                                "GenericConstantMaterial", "NodalExtremeValue",
                                                "NeumannBC", "ConvectiveFluxFunction"})
    with pytest.raises(writer.WriterError, match="ComputeLinearElasticStress"):
        writer.write_input({"physics": "linear_elasticity"})
    with pytest.raises(writer.WriterError, match="plain file name"):
        writer.write_input(_case(), "../mesh.e")


def test_edited_input_filter():
    text = writer.write_input(_case(), "mesh.e", ["hot"], ["bar"])
    bad = text.replace("type = HeatConduction\n", "type = PythonControl\n")
    bad += "[MultiApps]\n[]\n!include other.i\n[Outputs]\n  file_base = /tmp/x\n[]\n"
    reasons = writer.check_text(bad)
    assert any("PythonControl" in r for r in reasons)
    assert any("MultiApps" in r for r in reasons)
    assert any("!include" in r for r in reasons)
    assert any("leaves the run folder" in r for r in reasons)


def test_colour_map_and_ticks():
    c = colormap.colours(np.array([0.0, 0.5, 1.0, 2.0]), 0, 1)
    assert c.shape == (4, 4) and (c[3] == c[2]).all()
    lum = c[:3, :3] @ np.array([0.2126, 0.7152, 0.0722])
    assert lum[0] < lum[1] < lum[2]
    assert colormap.ticks(300, 400) == [300, 325, 350, 375, 400]
    assert colormap.ticks(5, 5) == [5]

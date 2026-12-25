# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Gaussian R&D Team
import numpy as np
import pytest

from moosecase.scene import Scene, box
from moosecase.surface import Complex, GeometryError, Region, build_complex, refine


def codes(scene):
    with pytest.raises(GeometryError) as e:
        build_complex(scene.regions())
    return {i.code for i in e.value.issues if i.level == "error"}, str(e.value)


def test_one_box(slab):
    c = build_complex(slab.regions())
    assert c.regions == ["bar"] and c.boundaries == ["hot", "cold"]
    assert c.region_volume("bar") == pytest.approx(0.2 * 0.05 * 0.05)
    assert c.boundary_area("hot") == pytest.approx(0.0025)
    assert len(c.triangles) == 12


def test_shared_face_becomes_one_interface(two_slabs):
    c = build_complex(two_slabs.regions())
    inter = c.sides[:, 1] >= 0
    assert inter.sum() == 2  # one quadrilateral, stored once
    assert c.areas()[inter].sum() == pytest.approx(0.0025)
    assert len(c.triangles) == 22
    assert c.region_volume("steel") == pytest.approx(0.12 * 0.0025)
    assert c.region_volume("ceramic") == pytest.approx(0.08 * 0.0025)


def test_shared_face_with_different_diagonals_still_matches():
    a = box("A", (0, 0, 0), (1, 1, 1), "a")
    b = box("B", (1, 0, 0), (2, 1, 1), "b")
    # start the shared quadrilateral of b at another corner
    b.polygons[0] = b.polygons[0][1:] + b.polygons[0][:1]
    c = build_complex(Scene([a, b]).regions())
    assert (c.sides[:, 1] >= 0).sum() == 2


def test_open_surface_is_rejected(slab):
    slab.objects[0].polygons.pop()
    slab.objects[0].face_boundary.pop()
    got, text = codes(slab)
    assert got == {"open"} and "region 'bar' is not closed: 4 edges" in text


def test_overlapping_regions_are_rejected():
    a = box("A", (0, 0, 0), (1, 1, 1), "a")
    b = box("B", (0.5, 0.25, 0.25), (1.5, 0.75, 0.75), "b")
    got, text = codes(Scene([a, b]))
    assert got == {"overlap"} and "'a' and 'b' overlap" in text


def test_region_inside_another_is_rejected():
    a = box("A", (0, 0, 0), (1, 1, 1), "a")
    b = box("B", (0.25, 0.25, 0.25), (0.75, 0.75, 0.75), "b")
    assert codes(Scene([a, b]))[0] == {"overlap"}


def test_identical_regions_are_rejected():
    a = box("A", (0, 0, 0), (1, 1, 1), "a")
    b = box("B", (0, 0, 0), (1, 1, 1), "b")
    assert codes(Scene([a, b]))[0] == {"overlap"}


def test_touching_without_shared_faces_is_rejected():
    a = box("A", (0, 0, 0), (1, 1, 1), "a")
    b = box("B", (1, 0.25, 0.25), (2, 0.75, 0.75), "b")
    got, text = codes(Scene([a, b]))
    assert got == {"nonconforming"} and "touch without sharing faces" in text


def test_separate_regions_are_accepted():
    a = box("A", (0, 0, 0), (1, 1, 1), "a")
    b = box("B", (2, 0, 0), (3, 1, 1), "b")
    assert len(build_complex(Scene([a, b]).regions()).triangles) == 24


def test_inward_normals_are_reversed_with_a_warning(slab):
    o = slab.objects[0]
    o.polygons = [p[::-1] for p in o.polygons]
    c = build_complex(slab.regions())
    assert [i.code for i in c.issues] == ["flipped"]
    assert c.region_volume("bar") > 0


def test_one_flipped_face_is_rejected(slab):
    o = slab.objects[0]
    o.polygons[2] = o.polygons[2][::-1]
    assert codes(slab)[0] == {"normals"}


def test_duplicate_face_and_bad_names_are_rejected(slab):
    o = slab.objects[0]
    o.polygons.append(list(o.polygons[0]))
    o.face_boundary.append("")
    assert codes(slab)[0] == {"duplicate-face"}
    bad = box("B", (0, 0, 0), (1, 1, 1), "1 bad name")
    assert codes(Scene([bad]))[0] == {"name"}


def test_self_intersection_is_rejected():
    # a box with one top corner pushed through its bottom face
    o = box("A", (0, 0, 0), (1, 1, 1), "a")
    v = o.vertices.copy()
    v[7] = (0.2, 0.3, -0.5)
    o.vertices = v
    got, text = codes(Scene([o]))
    assert got == {"self-intersection"} and "intersects itself" in text


def test_refine_keeps_areas_volumes_and_closedness(two_slabs):
    c = build_complex(two_slabs.regions())
    r = refine(c, 0.0125)
    p = r.points[r.triangles]
    edges = np.linalg.norm(p - np.roll(p, 1, axis=1), axis=2)
    assert edges.max() <= 1.4 * 0.0125 * (1 + 1e-12)
    assert r.boundary_area("hot") == pytest.approx(0.0025)
    assert r.region_volume("steel") == pytest.approx(0.12 * 0.0025)
    assert r.areas().min() > 0
    # still closed: every edge of every region twice
    for k in range(2):
        t = r.triangles[(r.sides == k).any(axis=1)]
        e = np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1)
        assert (np.unique(e, axis=0, return_counts=True)[1] == 2).all()


def test_patch_file_round_trip_and_refusal(tmp_path, two_slabs):
    c = build_complex(two_slabs.regions())
    c.save(tmp_path / "p.npz")
    d = Complex.load(tmp_path / "p.npz")
    assert d.regions == c.regions and (d.triangles == c.triangles).all()
    c.triangles[0, 0] = 10_000
    c.save(tmp_path / "bad.npz")
    with pytest.raises(ValueError, match="not a consistent patch file"):
        Complex.load(tmp_path / "bad.npz")


def test_region_api_direct():
    v = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float)
    tet = Region("t", v, [[0, 2, 1], [0, 1, 3], [1, 2, 3], [0, 3, 2]])
    assert build_complex([tet]).region_volume("t") == pytest.approx(1 / 6)


def test_polygon_that_is_not_convex():
    # an L-shaped prism: two caps of six corners each
    ring = [(0, 0), (2, 0), (2, 1), (1, 1), (1, 2), (0, 2)]
    v = np.array([[x, y, z] for z in (0, 1) for x, y in ring], float)
    polys = [[5, 4, 3, 2, 1, 0], [6, 7, 8, 9, 10, 11]]
    polys += [[k, (k + 1) % 6, 6 + (k + 1) % 6, 6 + k] for k in range(6)]
    c = build_complex([Region("L", v, polys, ["cap"] + [None] * 7)])
    assert c.region_volume("L") == pytest.approx(3.0)
    assert c.boundary_area("cap") == pytest.approx(3.0)
    # the same cap seen from a second region gives the same triangles
    w = v.copy()
    w[:, 2] -= 1
    d = build_complex([Region("L", v, polys), Region("M", w, polys)])
    assert (d.sides[:, 1] >= 0).sum() == 4 and d.region_volume("M") == pytest.approx(3.0)

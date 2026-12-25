# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Gaussian R&D Team
import importlib.util
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from moosecase import runner  # noqa: E402
from moosecase.scene import Scene, box  # noqa: E402


@pytest.fixture(scope="session")
def solver():
    """The moose-rs executable; tests that need it are skipped when it is not built."""
    try:
        s = runner.find_solver()
    except runner.RunError:
        pytest.skip("moose-rs is not built (cargo build --release -p mrs-cli)")
    if not Path(s).exists():
        pytest.skip(f"{s} does not exist")
    return s


@pytest.fixture(scope="session")
def gmsh_python():
    """An interpreter with gmsh; tests that mesh are skipped without it."""
    from moosecase import mesher

    py = mesher.find_python()
    if py == sys.executable and importlib.util.find_spec("gmsh") is None:
        pytest.skip("no interpreter with the gmsh package (uv pip install gmsh)")
    return py


def tag(obj, name, axis, end):
    for f in obj.select({"by": "side", "axis": axis, "end": end}):
        obj.face_boundary[f] = name


@pytest.fixture
def slab():
    """A bar 0.2 m long with a 0.05 m square section, ends named hot and cold."""
    o = box("Bar", (0, 0, 0), (0.2, 0.05, 0.05), "bar")
    tag(o, "hot", "x", "min")
    tag(o, "cold", "x", "max")
    return Scene([o])


@pytest.fixture
def two_slabs():
    """Steel (0.12 m) against ceramic (0.08 m) along x, sharing the face between them."""
    a = box("Steel", (0, 0, 0), (0.12, 0.05, 0.05), "steel")
    b = box("Ceramic", (0.12, 0, 0), (0.2, 0.05, 0.05), "ceramic")
    tag(a, "hot", "x", "min")
    tag(b, "cold", "x", "max")
    return Scene([a, b])


def heat_case(materials, bcs, size=0.0125, **more):
    return {"schema": "1.0", "physics": "heat_conduction_steady", "mesh": {"size": size},
            "materials": materials, "boundary_conditions": bcs, **more}

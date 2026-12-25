# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Gaussian R&D Team
"""Volume mesher: a patch file in, an Exodus file of tetrahedra out.

Runs as its own process (`python -m moosecase.mesher patches.npz mesh.e --size 0.002`) in an
interpreter that has the `gmsh` package, so that a crash of the mesher cannot take down the
modeller, and so that Gmsh (GPL) stays a separate program that is only spoken to through
files. `run()` starts that process; `mesh_complex()` is what the process does.

The surface triangles are refined here (`surface.refine`) and then kept by Gmsh as they are;
Gmsh only fills the volumes. Tagged patches and interfaces therefore survive exactly.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

from . import exodus
from .surface import Complex, refine

#: refuse to build meshes above this number of elements unless told otherwise
DEFAULT_MAX_ELEMENTS = 2_000_000


class MeshError(RuntimeError):
    pass


def quality(coords: np.ndarray, conn: np.ndarray) -> np.ndarray:
    """Shape of each tetrahedron: 1 for the regular one, 0 for a flat one
    (volume against the cube of the root-mean-square edge length)."""
    p = coords[conn[:, :4]]
    vol = exodus.tet_volumes(coords, conn)
    pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    l2 = sum(((p[:, i] - p[:, j]) ** 2).sum(axis=1) for i, j in pairs) / 6
    return 6 * np.sqrt(2) * vol / np.maximum(l2, 1e-300) ** 1.5


def mesh_complex(c: Complex, size: float, order: int = 1, max_elements: int = DEFAULT_MAX_ELEMENTS,
                 optimize: bool = True) -> tuple[exodus.Mesh, dict]:
    """Fills the regions of `c` with tetrahedra. Returns the mesh and a report."""
    import gmsh  # only in the mesher process

    if order not in (1, 2):
        raise MeshError("the element order must be 1 or 2")
    if not (size > 0 and np.isfinite(size)):
        raise MeshError("the mesh size must be positive")
    c = refine(c, size)
    patches = c.patches()
    gmsh.initialize(readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("Mesh.MeshSizeMax", float(size))
        gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 1)
        gmsh.option.setNumber("Mesh.Optimize", 1 if optimize else 0)
        gmsh.model.add("case")
        n = len(c.points)
        of_patch = {}
        first = True
        keys = np.column_stack([c.sides, c.tag])
        for k, patch in enumerate(patches, 1):
            s = gmsh.model.addDiscreteEntity(2, k)
            of_patch[patch] = s
            if first:
                # all nodes live on the first surface; the others refer to them
                gmsh.model.mesh.addNodes(2, s, list(range(1, n + 1)), c.points.reshape(-1).tolist())
                first = False
            t = c.triangles[(keys == np.array(patch)).all(axis=1)]
            gmsh.model.mesh.addElementsByType(s, 2, [], (t + 1).reshape(-1).tolist())
        for r in range(len(c.regions)):
            loop = [of_patch[p] for p in patches if r in p[:2]]
            sl = gmsh.model.geo.addSurfaceLoop(loop, r + 1)
            gmsh.model.geo.addVolume([sl], r + 1)
        gmsh.model.geo.synchronize()
        try:
            gmsh.model.mesh.generate(3)
        except Exception as e:  # gmsh raises plain Exception
            raise MeshError(f"Gmsh could not fill the volumes: {e}") from e
        if order == 2:
            gmsh.model.mesh.setOrder(2)
        tags, xyz, _ = gmsh.model.mesh.getNodes()
        tags = np.asarray(tags, dtype=np.int64)
        index = np.full(int(tags.max()) + 1, -1, dtype=np.int64)
        index[tags] = np.arange(len(tags))
        coords = np.asarray(xyz, dtype=float).reshape(-1, 3)
        etype = 4 if order == 1 else 11
        npe = 4 if order == 1 else 10
        blocks = []
        for r, name in enumerate(c.regions):
            _, nodes = gmsh.model.mesh.getElementsByType(etype, r + 1)
            conn = index[np.asarray(nodes, dtype=np.int64)].reshape(-1, npe)
            if order == 2:
                # Gmsh numbers the last two edge nodes (2-3, 1-3) the other way round
                conn = conn[:, [0, 1, 2, 3, 4, 5, 6, 7, 9, 8]]
            if len(conn) == 0:
                raise MeshError(f"Gmsh made no element in region '{name}'")
            blocks.append(exodus.Block(r + 1, name, conn, "TETRA4" if order == 1 else "TETRA10"))
        version = gmsh.option.getString("General.Version")
    finally:
        gmsh.finalize()

    # the surface nodes keep their numbers if Gmsh kept the surface; do not rely on it
    mesh = exodus.Mesh(coords, blocks)
    n_elems = mesh.n_elems
    if n_elems > max_elements:
        raise MeshError(
            f"the mesh has {n_elems} elements, more than the limit of {max_elements}; "
            "increase the mesh size or the limit"
        )
    # make every element positively oriented, then find the sides of the patches
    for b in blocks:
        v = exodus.tet_volumes(coords, b.conn)
        if (v == 0).any():
            raise MeshError(f"region '{b.name}' has {int((v == 0).sum())} elements without volume")
        neg = v < 0
        if neg.any():
            if order == 2:
                raise MeshError(f"region '{b.name}' has inverted elements")
            b.conn[neg] = b.conn[neg][:, [0, 2, 1, 3]]
    conn = mesh.all_conn()
    block_of = np.concatenate([np.full(len(b.conn), k) for k, b in enumerate(blocks)])
    faces = conn[:, exodus.TET_SIDES]  # (ne, 4, 3)
    fkey = np.sort(faces.reshape(-1, 3), axis=1)
    scale = int(fkey.max()) + 1
    fid = (fkey[:, 0] * scale + fkey[:, 1]) * scale + fkey[:, 2]
    order_f = np.argsort(fid, kind="stable")
    fid_sorted = fid[order_f]
    # match the surface triangles by position, since node numbers may have changed
    from_surface = _match_points(c.points, coords)
    tkey = np.sort(from_surface[c.triangles], axis=1)
    tid = (tkey[:, 0] * scale + tkey[:, 1]) * scale + tkey[:, 2]
    lo = np.searchsorted(fid_sorted, tid, side="left")
    hi = np.searchsorted(fid_sorted, tid, side="right")
    if ((hi - lo) < 1).any():
        raise MeshError("Gmsh changed the surface triangles; the patches cannot be found again")
    side_sets = []
    report_sets = []
    next_id = 1
    names_used = set(c.boundaries)
    for patch in patches:
        r0, r1, g = patch
        if g < 0 and r1 < 0:
            continue  # untagged outer surface: insulated
        if g >= 0:
            name = c.boundaries[g]
        else:
            a, b = sorted((r0, r1))
            name = c.interface_name(a, b)
            if name in names_used or name in c.regions:
                name = (name[:27] + "_face")[:32]
            r0 = a
        sel = np.nonzero((keys == np.array(patch)).all(axis=1))[0]
        elems, sides = [], []
        for t in sel:
            cand = order_f[lo[t] : hi[t]]
            e = cand // 4
            pick = cand[block_of[e] == r0]
            if len(pick) != 1:
                raise MeshError(f"a face of boundary '{name}' has no element in region '{c.regions[r0]}'")
            elems.append(pick[0] // 4)
            sides.append(pick[0] % 4)
        existing = next((s for s in side_sets if s.name == name), None)
        if existing is not None:
            existing.elems = np.concatenate([existing.elems, np.array(elems)])
            existing.sides = np.concatenate([existing.sides, np.array(sides)])
        else:
            side_sets.append(exodus.SideSet(next_id, name, np.array(elems), np.array(sides)))
            names_used.add(name)
            next_id += 1
    mesh.side_sets = side_sets
    q = np.concatenate([quality(coords, b.conn) for b in blocks])
    for s in side_sets:
        report_sets.append({"name": s.name, "id": s.id, "sides": int(len(s.elems)), "area": mesh.side_area(s)})
    report = {
        "gmsh": version,
        "order": order,
        "size": size,
        "nodes": int(len(coords)),
        "elements": int(n_elems),
        "surface_triangles": int(len(c.triangles)),
        "blocks": [
            {"name": b.name, "id": b.id, "elements": int(len(b.conn)), "volume": mesh.block_volume(b)}
            for b in blocks
        ],
        "side_sets": report_sets,
        "quality": {"min": float(q.min()), "mean": float(q.mean()), "below_0.1": int((q < 0.1).sum())},
        "warnings": [],
    }
    if q.min() < 0.02:
        report["warnings"].append(
            f"{int((q < 0.02).sum())} elements are nearly flat (shape below 0.02, smallest {q.min():.3g})"
        )
    return mesh, report


def _match_points(surface: np.ndarray, coords: np.ndarray) -> np.ndarray:
    """Index in `coords` of each surface point (they are bitwise or nearly the same)."""
    if len(coords) >= len(surface) and np.array_equal(coords[: len(surface)], surface):
        return np.arange(len(surface))
    ext = float(np.ptp(coords, axis=0).max()) or 1.0
    g = lambda a: np.round(a / (1e-9 * ext)).astype(np.int64)  # noqa: E731
    table = {tuple(k): i for i, k in enumerate(g(coords))}
    try:
        return np.array([table[tuple(k)] for k in g(surface)])
    except KeyError:
        raise MeshError("Gmsh moved the surface nodes; the patches cannot be found again") from None


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="moosecase.mesher", description=__doc__.split("\n\n")[0])
    ap.add_argument("patches", type=Path, help="patch file written by Complex.save")
    ap.add_argument("out", type=Path, help="Exodus file to write")
    ap.add_argument("--size", type=float, required=True, help="target edge length in metres")
    ap.add_argument("--order", type=int, default=1, choices=(1, 2))
    ap.add_argument("--max-elements", type=int, default=DEFAULT_MAX_ELEMENTS)
    ap.add_argument("--report", type=Path, help="where to write the report (JSON)")
    a = ap.parse_args(argv)
    try:
        c = Complex.load(a.patches)
        mesh, report = mesh_complex(c, a.size, a.order, a.max_elements)
        exodus.write_mesh(a.out, mesh)
    except (MeshError, ValueError, OSError) as e:
        print(f"mesher: {e}", file=sys.stderr)
        if a.report:
            a.report.write_text(json.dumps({"error": str(e)}))
        return 2
    text = json.dumps(report, indent=1)
    if a.report:
        a.report.write_text(text)
    print(text)
    return 0


def find_python() -> str:
    """The interpreter that has `gmsh`: $MOOSECASE_MESHER_PYTHON, else the virtual environment
    next to this package, else the running interpreter."""
    env = os.environ.get("MOOSECASE_MESHER_PYTHON")
    if env:
        return env
    here = Path(__file__).resolve().parent
    for base in (here.parent, here.parent.parent):
        p = base / ".venv" / "bin" / "python"
        if p.exists():
            return str(p)
    return sys.executable


def run(patches: Path, out: Path, size: float, order: int = 1,
        max_elements: int = DEFAULT_MAX_ELEMENTS, python: str | None = None,
        timeout: float = 1800.0) -> dict:
    """Starts the mesher process and returns its report. Raises `MeshError` if it fails."""
    report = Path(out).with_suffix(".mesh.json")
    cmd = [
        python or find_python(), "-m", "moosecase.mesher", str(patches), str(out),
        "--size", repr(float(size)), "--order", str(order),
        "--max-elements", str(max_elements), "--report", str(report),
    ]
    env = dict(os.environ)
    env["PYTHONPATH"] = str(Path(__file__).resolve().parent.parent)
    env.pop("PYTHONHOME", None)
    try:
        p = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout, env=env)
    except subprocess.TimeoutExpired:
        raise MeshError(f"the mesher did not finish within {timeout:.0f} s") from None
    except OSError as e:
        raise MeshError(f"cannot start the mesher ({cmd[0]}): {e}") from None
    if p.returncode != 0:
        msg = p.stderr.strip().splitlines()[-1:] or [f"exit code {p.returncode}"]
        if "No module named 'gmsh'" in p.stderr:
            msg = [f"the interpreter {cmd[0]} has no 'gmsh' package; see blender/README.md"]
        raise MeshError(msg[0].removeprefix("mesher: "))
    return json.loads(report.read_text())


if __name__ == "__main__":
    sys.exit(main())

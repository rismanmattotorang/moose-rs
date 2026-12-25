# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Gaussian R&D Team
"""Exodus II files of tetrahedra: the mesh that goes to moose-rs and the results it writes.

Only what this pipeline needs is implemented: blocks of one element type each, side sets,
node sets, nodal and global variables over time. Numbering in this module is zero-based;
the file is one-based as the format demands.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from . import netcdf3

LEN_NAME = 33

#: Exodus side of a tetrahedron (zero-based) -> its three corner nodes, outward orientation.
TET_SIDES = np.array([[0, 1, 3], [1, 2, 3], [0, 3, 2], [0, 2, 1]])
#: Exodus side of a triangle or quadrilateral in the plane -> its two nodes.
_ELEM_NAMES = {4: "TETRA4", 10: "TETRA10"}


@dataclass
class Block:
    id: int
    name: str
    conn: np.ndarray  # (n_elems, nodes_per_elem), zero-based
    elem_type: str = "TETRA4"


@dataclass
class SideSet:
    id: int
    name: str
    elems: np.ndarray  # zero-based, over all blocks in file order
    sides: np.ndarray  # zero-based Exodus side


@dataclass
class Mesh:
    coords: np.ndarray  # (n_nodes, 3)
    blocks: list[Block]
    side_sets: list[SideSet] = field(default_factory=list)

    @property
    def n_elems(self) -> int:
        return sum(len(b.conn) for b in self.blocks)

    def all_conn(self) -> np.ndarray:
        """Corner nodes of all elements in file order (only for blocks of tetrahedra)."""
        return np.concatenate([b.conn[:, :4] for b in self.blocks])

    def side_nodes(self, s: SideSet) -> np.ndarray:
        """Corner nodes of every side of a side set of tetrahedra, shape (n, 3)."""
        conn = self.all_conn()
        return conn[s.elems[:, None], TET_SIDES[s.sides]]

    def side_area(self, s: SideSet) -> float:
        p = self.coords[self.side_nodes(s)]
        return float(
            0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1).sum()
        )

    def block_volume(self, b: Block) -> float:
        return float(tet_volumes(self.coords, b.conn).sum())


def tet_volumes(coords: np.ndarray, conn: np.ndarray) -> np.ndarray:
    p = coords[conn[:, :4]]
    return np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p[:, 3] - p[:, 0]) / 6


def _pack(names: list[str]) -> np.ndarray:
    out = np.zeros((len(names), LEN_NAME), dtype="S1")
    for k, n in enumerate(names):
        raw = n.encode()[: LEN_NAME - 1]
        out[k, : len(raw)] = np.frombuffer(raw, dtype="S1")
    return out


def write_mesh(path: str | Path, mesh: Mesh, title: str = "moosecase") -> None:
    """Writes `mesh` as Exodus II on the classic NetCDF container, which moose-rs reads."""
    f = netcdf3.File()
    V = netcdf3.Variable
    n_nodes = len(mesh.coords)
    f.dims.update(
        len_name=LEN_NAME,
        time_step=0,
        num_dim=3,
        num_nodes=n_nodes,
        num_elem=mesh.n_elems,
        num_el_blk=len(mesh.blocks),
    )
    f.record_dim = "time_step"
    f.atts.update(
        api_version=np.array([8.03]),
        version=np.array([8.03]),
        floating_point_word_size=np.array([8]),
        file_size=np.array([1]),
        maximum_name_length=np.array([LEN_NAME - 1]),
        int64_status=np.array([0]),
        title=title,
    )

    def add(var, dims, data, atts=None):
        f.vars[var] = V(var, dims, np.asarray(data), dict(atts or {}))

    add("time_whole", ("time_step",), np.zeros(0))
    for k, axis in enumerate(("coordx", "coordy", "coordz")):
        add(axis, ("num_nodes",), mesh.coords[:, k].astype(float))
    add("coor_names", ("num_dim", "len_name"), _pack(["x", "y", "z"]))
    nb = len(mesh.blocks)
    add("eb_status", ("num_el_blk",), np.ones(nb, dtype=int))
    add("eb_prop1", ("num_el_blk",), np.array([b.id for b in mesh.blocks]), {"name": "ID"})
    add("eb_names", ("num_el_blk", "len_name"), _pack([b.name for b in mesh.blocks]))
    for i, b in enumerate(mesh.blocks, 1):
        e, p = f"num_el_in_blk{i}", f"num_nod_per_el{i}"
        f.dims[e], f.dims[p] = b.conn.shape
        add(f"connect{i}", (e, p), b.conn + 1, {"elem_type": b.elem_type})
    sets = [s for s in mesh.side_sets if len(s.elems)]
    if sets:
        f.dims["num_side_sets"] = len(sets)
        add("ss_status", ("num_side_sets",), np.ones(len(sets), dtype=int))
        add("ss_prop1", ("num_side_sets",), np.array([s.id for s in sets]), {"name": "ID"})
        add("ss_names", ("num_side_sets", "len_name"), _pack([s.name for s in sets]))
        for i, s in enumerate(sets, 1):
            d = f"num_side_ss{i}"
            f.dims[d] = len(s.elems)
            add(f"elem_ss{i}", (d,), s.elems + 1)
            add(f"side_ss{i}", (d,), s.sides + 1)
    netcdf3.write(path, f)


@dataclass
class Results:
    """What a result file of moose-rs holds."""

    mesh: Mesh
    times: np.ndarray
    nodal: dict[str, np.ndarray]  # name -> (n_steps, n_nodes)
    globals: dict[str, np.ndarray]  # name -> (n_steps,)


def read(path: str | Path) -> Results:
    f = netcdf3.read(path)

    def ints(name):
        return f.vars[name].data.astype(np.int64)

    def names(name):
        return netcdf3.strings(f.vars[name]) if name in f.vars else []

    n_nodes = f.dims.get("num_nodes", 0)
    if "coordx" in f.vars:
        cols = [f.vars[a].data for a in ("coordx", "coordy", "coordz") if a in f.vars]
    elif "coord" in f.vars:
        cols = list(f.vars["coord"].data.reshape(-1, n_nodes))
    else:
        raise netcdf3.NetcdfError("not an Exodus file: no coordinates")
    coords = np.zeros((n_nodes, 3))
    for k, c in enumerate(cols[:3]):
        coords[:, k] = c
    nb = f.dims.get("num_el_blk", 0)
    ids = ints("eb_prop1") if "eb_prop1" in f.vars else np.arange(1, nb + 1)
    eb = names("eb_names")
    blocks = []
    for i in range(nb):
        v = f.vars[f"connect{i + 1}"]
        conn = v.data.astype(np.int64) - 1
        if conn.size and (conn.min() < 0 or conn.max() >= n_nodes):
            raise netcdf3.NetcdfError(f"block {i + 1} names a node that does not exist")
        name = eb[i] if i < len(eb) else ""
        blocks.append(Block(int(ids[i]), name, conn, str(v.atts.get("elem_type", ""))))
    mesh = Mesh(coords, blocks)
    ns = f.dims.get("num_side_sets", 0)
    if ns:
        ids = ints("ss_prop1") if "ss_prop1" in f.vars else np.arange(1, ns + 1)
        sn = names("ss_names")
        for i in range(ns):
            if f"elem_ss{i + 1}" not in f.vars:
                continue
            e, s = ints(f"elem_ss{i + 1}") - 1, ints(f"side_ss{i + 1}") - 1
            if e.size and (e.min() < 0 or e.max() >= mesh.n_elems):
                raise netcdf3.NetcdfError(f"side set {i + 1} names an element that does not exist")
            mesh.side_sets.append(SideSet(int(ids[i]), sn[i] if i < len(sn) else "", e, s))
    times = f.vars["time_whole"].data.astype(float) if "time_whole" in f.vars else np.zeros(0)
    nodal = {}
    for i, n in enumerate(names("name_nod_var")):
        v = f.vars.get(f"vals_nod_var{i + 1}")
        if v is not None:
            nodal[n] = v.data.astype(float)
        elif "vals_nod_var" in f.vars:  # old layout [step][var][node]
            nodal[n] = f.vars["vals_nod_var"].data[:, i, :].astype(float)
    glob = {}
    if "vals_glo_var" in f.vars:
        g = f.vars["vals_glo_var"].data.astype(float)
        for i, n in enumerate(names("name_glo_var")):
            glob[n] = g[:, i]
    return Results(mesh, times, nodal, glob)


def boundary_surface(mesh: Mesh) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Outer surface of a mesh of tetrahedra, with the faces between blocks left out.

    Returns `(nodes, triangles, block)`: the node numbers used by the surface, the triangles
    in indices into `nodes` (outward orientation), and the block index of each triangle.
    """
    tris, owner = [], []
    for k, b in enumerate(mesh.blocks):
        t = b.conn[:, :4][:, TET_SIDES].reshape(-1, 3)
        tris.append(t)
        owner.append(np.full(len(t), k))
    if not tris:
        return np.zeros(0, int), np.zeros((0, 3), int), np.zeros(0, int)
    tris, owner = np.concatenate(tris), np.concatenate(owner)
    key = np.sort(tris, axis=1)
    _, inverse, counts = np.unique(key, axis=0, return_inverse=True, return_counts=True)
    keep = counts[inverse.reshape(-1)] == 1
    tris, owner = tris[keep], owner[keep]
    nodes, local = np.unique(tris, return_inverse=True)
    return nodes, local.reshape(-1, 3), owner

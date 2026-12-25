# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Gaussian R&D Team
"""A scene as the tools see it: objects with faces, region names and boundary names.

The Blender extension fills this from the evaluated geometry and writes tags back to face
attributes; without Blender the same data is kept in a file (`FileScene`), which is what the
tests and an MCP server use. Coordinates are metres in world axes.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .surface import Region


@dataclass
class SceneObject:
    name: str
    vertices: np.ndarray  # (n, 3)
    polygons: list[list[int]]
    region: str | None = None
    #: boundary name of each polygon ("" for none)
    face_boundary: list[str] = field(default_factory=list)
    size: float | None = None

    def __post_init__(self):
        self.vertices = np.asarray(self.vertices, dtype=float).reshape(-1, 3)
        if not self.face_boundary:
            self.face_boundary = [""] * len(self.polygons)

    def centroids(self) -> np.ndarray:
        return np.array([self.vertices[p].mean(axis=0) for p in self.polygons]).reshape(-1, 3)

    def normals_areas(self) -> tuple[np.ndarray, np.ndarray]:
        """Unit normal and area of each polygon (Newell's method)."""
        n = np.zeros((len(self.polygons), 3))
        for k, p in enumerate(self.polygons):
            v = self.vertices[p]
            n[k] = 0.5 * np.cross(v, np.roll(v, -1, axis=0)).sum(axis=0)
        a = np.linalg.norm(n, axis=1)
        return n / np.where(a > 0, a, 1)[:, None], a

    def select(self, how: dict) -> list[int]:
        """Faces chosen by a typed rule; see `SELECT_SCHEMA`."""
        c = self.centroids()
        n, _ = self.normals_areas()
        lo, hi = self.vertices.min(axis=0), self.vertices.max(axis=0)
        ext = float((hi - lo).max()) or 1.0
        by = how["by"]
        if by == "side":
            ax = "xyz".index(how["axis"])
            end = how["end"]
            want = hi[ax] if end == "max" else lo[ax]
            sign = 1.0 if end == "max" else -1.0
            tol = how.get("tolerance", 1e-4 * ext)
            ok = (np.abs(c[:, ax] - want) <= tol) & (sign * n[:, ax] > 0.5)
        elif by == "normal":
            d = np.asarray(how["direction"], dtype=float)
            ln = np.linalg.norm(d)
            if ln == 0:
                raise ValueError("the direction must not be zero")
            cos = np.cos(np.radians(how.get("tolerance_deg", 10.0)))
            ok = n @ (d / ln) >= cos
        elif by == "box":
            a, b = np.asarray(how["min"], float), np.asarray(how["max"], float)
            ok = ((c >= a) & (c <= b)).all(axis=1)
        elif by == "all":
            ok = np.ones(len(c), dtype=bool)
        else:
            raise ValueError(f"unknown selection '{by}'")
        return [int(i) for i in np.nonzero(ok)[0]]


SELECT_SCHEMA = {
    "type": "object",
    "required": ["by"],
    "additionalProperties": False,
    "properties": {
        "by": {"enum": ["side", "normal", "box", "all"],
               "description": "side: the flat end of the object along an axis; normal: faces that look "
                              "in a direction; box: faces whose centre lies in a box; all: every face"},
        "axis": {"enum": ["x", "y", "z"]},
        "end": {"enum": ["min", "max"]},
        "tolerance": {"type": "number", "exclusiveMinimum": 0, "description": "m"},
        "direction": {"type": "array", "items": {"type": "number"}, "minItems": 3, "maxItems": 3},
        "tolerance_deg": {"type": "number", "minimum": 0, "maximum": 90},
        "min": {"type": "array", "items": {"type": "number"}, "minItems": 3, "maxItems": 3},
        "max": {"type": "array", "items": {"type": "number"}, "minItems": 3, "maxItems": 3},
    },
}


@dataclass
class Scene:
    objects: list[SceneObject] = field(default_factory=list)

    def get(self, name: str) -> SceneObject:
        for o in self.objects:
            if o.name == name:
                return o
        raise KeyError(f"there is no object '{name}' (objects: {', '.join(o.name for o in self.objects) or 'none'})")

    def regions(self) -> list[Region]:
        """The tagged objects as regions for `surface.build_complex`."""
        return [
            Region(o.region, o.vertices, o.polygons, [b or None for b in o.face_boundary], o.size)
            for o in self.objects
            if o.region
        ]

    def summary(self) -> dict:
        out = []
        for o in self.objects:
            _, areas = o.normals_areas() if o.polygons else (None, np.zeros(0))
            bounds: dict[str, dict] = {}
            for b, a in zip(o.face_boundary, areas):
                if b:
                    e = bounds.setdefault(b, {"faces": 0, "area_m2": 0.0})
                    e["faces"] += 1
                    e["area_m2"] += float(a)
            lo, hi = (o.vertices.min(axis=0), o.vertices.max(axis=0)) if len(o.vertices) else (np.zeros(3), np.zeros(3))
            out.append({
                "name": o.name,
                "region": o.region,
                "vertices": int(len(o.vertices)),
                "faces": len(o.polygons),
                "min_m": [float(x) for x in lo],
                "max_m": [float(x) for x in hi],
                "boundaries": bounds,
                "mesh_size_m": o.size,
            })
        return {"units": "m", "objects": out}

    def save(self, path: str | Path) -> None:
        data = {"schema": "1.0", "objects": [
            {"name": o.name, "region": o.region, "size": o.size,
             "vertices": o.vertices.tolist(), "polygons": [list(map(int, p)) for p in o.polygons],
             "face_boundary": list(o.face_boundary)}
            for o in self.objects]}
        Path(path).write_text(json.dumps(data), encoding="utf-8")

    @staticmethod
    def load(path: str | Path) -> "Scene":
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        objs = []
        for d in data.get("objects", []):
            o = SceneObject(str(d["name"]), d["vertices"], [list(map(int, p)) for p in d["polygons"]],
                            d.get("region") or None, [str(b or "") for b in d.get("face_boundary", [])],
                            d.get("size"))
            if len(o.face_boundary) != len(o.polygons):
                raise ValueError(f"object '{o.name}': one boundary entry per face is needed")
            if any(min(p) < 0 or max(p) >= len(o.vertices) for p in o.polygons):
                raise ValueError(f"object '{o.name}': a face names a vertex that does not exist")
            objs.append(o)
        return Scene(objs)


class FileScene:
    """Scene kept in `scene.json` of a project folder."""

    def __init__(self, path: str | Path):
        self.path = Path(path)

    def load(self) -> Scene:
        return Scene.load(self.path)

    def store(self, scene: Scene) -> None:
        scene.save(self.path)


def box(name: str, lo, hi, region: str | None = None) -> SceneObject:
    """An axis-aligned box of six quadrilaterals with outward normals."""
    (x0, y0, z0), (x1, y1, z1) = lo, hi
    v = [[x, y, z] for x in (x0, x1) for y in (y0, y1) for z in (z0, z1)]
    polys = [[0, 1, 3, 2], [4, 6, 7, 5], [0, 4, 5, 1], [2, 3, 7, 6], [0, 2, 6, 4], [1, 5, 7, 3]]
    return SceneObject(name, np.array(v, dtype=float), polys, region)

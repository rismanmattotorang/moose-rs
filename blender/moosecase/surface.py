# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Gaussian R&D Team
"""The surface complex: closed regions merged into one set of triangles with shared interfaces.

A region is a closed surface with outward normals. Where two regions touch they must use the
same vertices and faces; such faces become one interface patch that both volumes share, so
the volume mesh has common nodes there. Everything else (open surfaces, faces used twice,
regions that overlap or touch without sharing faces) is refused with a message that names
the region.

What the checks do not find is listed in `BlenderAI.md`, section 5.3.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

NAME = re.compile(r"^[A-Za-z_][A-Za-z0-9_]{0,31}$")
#: pairs of edge and triangle above which the intersection test is skipped (with a warning)
MAX_PAIRS = 40_000_000


@dataclass
class Issue:
    """One finding of a check. `level` is 'error' or 'warning'."""

    level: str
    code: str
    message: str
    where: str = ""

    def __str__(self) -> str:
        at = f" [{self.where}]" if self.where else ""
        return f"{self.level}: {self.message}{at}"

    def as_dict(self) -> dict:
        return {"level": self.level, "code": self.code, "message": self.message, "where": self.where}


class GeometryError(ValueError):
    """The geometry cannot become a volume mesh. `issues` holds every finding."""

    def __init__(self, issues: list[Issue]):
        self.issues = issues
        errors = [i for i in issues if i.level == "error"]
        super().__init__("; ".join(str(i) for i in errors) or "geometry rejected")


@dataclass
class Region:
    """A closed surface as it leaves the modeller: metres, world coordinates."""

    name: str
    vertices: np.ndarray  # (n, 3)
    polygons: list[list[int]]
    #: boundary name of each polygon, or None
    boundaries: list[str | None] | None = None
    #: target edge length inside and on this region; None: the size of the case
    size: float | None = None


@dataclass
class Complex:
    """Triangles of all regions, each stored once."""

    points: np.ndarray  # (n, 3)
    triangles: np.ndarray  # (m, 3)
    #: region in front of the triangle's back (the one it bounds with outward normal), and the
    #: region on the other side or -1
    sides: np.ndarray  # (m, 2)
    #: index into `boundaries`, or -1
    tag: np.ndarray  # (m,)
    regions: list[str]
    boundaries: list[str]
    sizes: list[float | None] = field(default_factory=list)
    issues: list[Issue] = field(default_factory=list)

    def areas(self) -> np.ndarray:
        p = self.points[self.triangles]
        return 0.5 * np.linalg.norm(np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), axis=1)

    def boundary_area(self, name: str) -> float:
        k = self.boundaries.index(name)
        return float(self.areas()[self.tag == k].sum())

    def region_volume(self, name: str) -> float:
        r = self.regions.index(name)
        p = self.points[self.triangles]
        v = np.einsum("ij,ij->i", np.cross(p[:, 0], p[:, 1]), p[:, 2]) / 6
        return float(v[self.sides[:, 0] == r].sum() - v[self.sides[:, 1] == r].sum())

    def patches(self) -> list[tuple[int, int, int]]:
        """The distinct (front region, back region, boundary) triples, sorted."""
        keys = np.column_stack([self.sides, self.tag])
        return [tuple(int(x) for x in k) for k in np.unique(keys, axis=0)]

    def interface_name(self, a: int, b: int) -> str:
        return f"{self.regions[a]}_{self.regions[b]}"[:32]

    def save(self, path: str | Path) -> None:
        """The neutral patch file: arrays only, read back without pickle."""
        np.savez(
            path,
            points=self.points,
            triangles=self.triangles,
            sides=self.sides,
            tag=self.tag,
            regions=np.array(self.regions, dtype="U32"),
            boundaries=np.array(self.boundaries, dtype="U32"),
            sizes=np.array([np.nan if s is None else s for s in self.sizes], dtype=float),
        )

    @staticmethod
    def load(path: str | Path) -> "Complex":
        with np.load(path, allow_pickle=False) as z:
            c = Complex(
                points=np.asarray(z["points"], dtype=float).reshape(-1, 3),
                triangles=np.asarray(z["triangles"], dtype=np.int64).reshape(-1, 3),
                sides=np.asarray(z["sides"], dtype=np.int64).reshape(-1, 2),
                tag=np.asarray(z["tag"], dtype=np.int64).reshape(-1),
                regions=[str(s) for s in z["regions"]],
                boundaries=[str(s) for s in z["boundaries"]],
                sizes=[None if np.isnan(s) else float(s) for s in z["sizes"]],
            )
        n, m = len(c.points), len(c.triangles)
        ok = (
            len(c.sides) == m
            and len(c.tag) == m
            and len(c.sizes) == len(c.regions)
            and np.isfinite(c.points).all()
            and (m == 0 or (c.triangles.min() >= 0 and c.triangles.max() < n))
            and (m == 0 or (c.sides.min() >= -1 and c.sides.max() < len(c.regions)))
            and (m == 0 or (c.tag.min() >= -1 and c.tag.max() < len(c.boundaries)))
            and all(NAME.match(s) for s in c.regions + c.boundaries)
        )
        if not ok:
            raise ValueError(f"{path}: not a consistent patch file")
        return c


def check_name(name: str, what: str) -> Issue | None:
    if not NAME.match(name or ""):
        return Issue(
            "error",
            "name",
            f"the {what} name '{name}' is not usable: letters, digits and '_' only, "
            "not starting with a digit, at most 32 characters",
            name,
        )
    return None


def _triangulate(ring: list[int], points: np.ndarray) -> list[tuple[int, int, int]]:
    """Triangles of a polygon (ear clipping), also if it is not convex.

    The ring is first brought into a form that does not depend on where it starts or which
    way it runs, so that the two regions that share a face cut it into the same triangles.
    """
    n = len(ring)
    s = ring.index(min(ring))
    ring = ring[s:] + ring[:s]
    if n == 3:
        return [tuple(ring)]
    flip = ring[-1] < ring[1]
    if flip:
        ring = [ring[0]] + ring[:0:-1]
    v = points[ring]
    normal = np.cross(v, np.roll(v, -1, axis=0)).sum(axis=0)  # Newell
    idx = list(range(n))
    out = []
    guard = 0
    while len(idx) > 3 and guard < n * n:
        guard += 1
        best = None
        m = len(idx)
        for k in range(m):
            a, b, c = idx[k - 1], idx[k], idx[(k + 1) % m]
            cr = np.cross(v[b] - v[a], v[c] - v[b])
            if cr @ normal <= 0:
                continue  # reflex corner
            inside = False
            for j in idx:
                if j in (a, b, c):
                    continue
                d = [np.cross(v[y] - v[x], v[j] - v[x]) @ normal for x, y in ((a, b), (b, c), (c, a))]
                if min(d) >= 0:
                    inside = True
                    break
            if not inside:
                best = k
                break
        if best is None:
            best = 0  # degenerate ring: cut anyway; the area check reports it
        a, b, c = idx[best - 1], idx[best], idx[(best + 1) % len(idx)]
        out.append((a, b, c))
        idx.pop(best)
    out.append(tuple(idx))
    tris = [(ring[a], ring[b], ring[c]) for a, b, c in out]
    return [(a, c, b) for a, b, c in tris] if flip else tris


def _edges(tris: np.ndarray) -> np.ndarray:
    """Directed edges of triangles, shape (3 m, 2)."""
    return np.concatenate([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]])


def _region_checks(name: str, pts: np.ndarray, tris: np.ndarray, issues: list[Issue]) -> bool:
    """Closedness and orientation of one region. Returns whether the region must be flipped."""
    err = lambda code, msg: issues.append(Issue("error", code, msg, name))  # noqa: E731
    key = np.sort(tris, axis=1)
    _, counts = np.unique(key, axis=0, return_counts=True)
    if (counts > 1).any():
        err("duplicate-face", f"region '{name}' has {int((counts > 1).sum())} faces used twice")
        return False
    e = _edges(tris)
    und = np.sort(e, axis=1)
    uniq, inv, counts = np.unique(und, axis=0, return_inverse=True, return_counts=True)
    n_open, n_many = int((counts == 1).sum()), int((counts > 2).sum())
    if n_open:
        p = pts[uniq[counts == 1][0]].mean(axis=0)
        err(
            "open",
            f"region '{name}' is not closed: {n_open} edges belong to one face only "
            f"(one of them near x={p[0]:.4g}, y={p[1]:.4g}, z={p[2]:.4g} m)",
        )
    if n_many:
        err("non-manifold", f"region '{name}' has {n_many} edges shared by more than two faces")
    if n_open or n_many:
        return False
    _, dcounts = np.unique(e, axis=0, return_counts=True)
    if (dcounts > 1).any():
        err(
            "normals",
            f"region '{name}' has inconsistent face normals "
            f"({int((dcounts > 1).sum())} edges run the same way in both faces); recalculate them",
        )
        return False
    # connected shells
    parent = np.arange(len(tris))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    order = np.argsort(inv.reshape(-1), kind="stable")
    owner = np.tile(np.arange(len(tris)), 3)[order].reshape(-1, 2)
    for a, b in owner:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
    shells = len({find(i) for i in range(len(tris))})
    if shells > 1:
        err(
            "shells",
            f"region '{name}' consists of {shells} separate closed surfaces; "
            "one region is one closed surface (cavities are not supported)",
        )
        return False
    p = pts[tris]
    vol = float(np.einsum("ij,ij->i", np.cross(p[:, 0], p[:, 1]), p[:, 2]).sum() / 6)
    scale = float(np.ptp(pts[np.unique(tris)], axis=0).max()) ** 3
    if abs(vol) <= 1e-12 * scale:
        err("volume", f"region '{name}' encloses no volume")
        return False
    if vol < 0:
        issues.append(
            Issue(
                "warning",
                "flipped",
                f"the normals of region '{name}' point inwards; they are reversed in the export",
                name,
            )
        )
        return True
    return False


def _crossings(pts: np.ndarray, edges: np.ndarray, tris: np.ndarray, eps: float) -> int:
    """Number of (edge, triangle) pairs where the edge passes through the triangle's inside."""
    if len(edges) == 0 or len(tris) == 0:
        return 0
    a, b = pts[edges[:, 0]], pts[edges[:, 1]]
    t = pts[tris]
    n = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])
    ln = np.linalg.norm(n, axis=1)
    good = ln > 0
    n = n / np.where(good, ln, 1)[:, None]
    lo, hi = t.min(axis=1) - eps, t.max(axis=1) + eps
    count = 0
    chunk = max(1, 2_000_000 // max(1, len(tris)))
    for s in range(0, len(edges), chunk):
        A, B = a[s : s + chunk, None, :], b[s : s + chunk, None, :]
        box = (np.minimum(A, B) <= hi[None]).all(axis=2) & (np.maximum(A, B) >= lo[None]).all(axis=2)
        ie, it = np.nonzero(box & good[None])
        if len(ie) == 0:
            continue
        pa, pb = a[s + ie], b[s + ie]
        t0, nn = t[it, 0], n[it]
        da = np.einsum("ij,ij->i", pa - t0, nn)
        db = np.einsum("ij,ij->i", pb - t0, nn)
        opp = ((da > eps) & (db < -eps)) | ((da < -eps) & (db > eps))
        if not opp.any():
            continue
        pa, pb, da, db, it2 = pa[opp], pb[opp], da[opp], db[opp], it[opp]
        x = pa + (da / (da - db))[:, None] * (pb - pa)
        tt = t[it2]
        inside = np.ones(len(x), dtype=bool)
        for k in range(3):
            p0, p1 = tt[:, k], tt[:, (k + 1) % 3]
            edge = p1 - p0
            # distance of x from the edge line, positive inside
            d = np.einsum("ij,ij->i", np.cross(n[it2], edge), x - p0)
            inside &= d > eps * np.linalg.norm(edge, axis=1)
        count += int(inside.sum())
    return count


def winding(pts: np.ndarray, tris: np.ndarray, q: np.ndarray) -> np.ndarray:
    """Winding number of the closed surface `tris` around each point of `q`
    (1 inside, 0 outside, about 0.5 on the surface)."""
    out = np.zeros(len(q))
    t = pts[tris]
    chunk = max(1, 1_000_000 // max(1, len(tris)))
    for s in range(0, len(q), chunk):
        a = t[None, :, 0] - q[s : s + chunk, None]
        b = t[None, :, 1] - q[s : s + chunk, None]
        c = t[None, :, 2] - q[s : s + chunk, None]
        la, lb, lc = (np.linalg.norm(v, axis=2) for v in (a, b, c))
        num = np.einsum("ijk,ijk->ij", a, np.cross(b, c))
        den = (
            la * lb * lc
            + np.einsum("ijk,ijk->ij", a, b) * lc
            + np.einsum("ijk,ijk->ij", b, c) * la
            + np.einsum("ijk,ijk->ij", c, a) * lb
        )
        angle = np.arctan2(num, den)
        # a point in a triangle sees it under half of everything, with a sign that rounding
        # decides; such a triangle is left out, so that a point on the surface gets 0.5
        on = (den < 0) & (np.abs(num) <= 1e-9 * la * lb * lc)
        angle[on] = 0.0
        out[s : s + chunk] = angle.sum(axis=1) / (2 * np.pi)
    return out


def build_complex(regions: list[Region], tolerance: float | None = None) -> Complex:
    """Merges closed regions into one complex, or raises `GeometryError` with every finding.

    `tolerance` is the distance below which two vertices are the same point; the default is
    1e-6 of the largest extent of the scene.
    """
    issues: list[Issue] = []
    if not regions:
        raise GeometryError([Issue("error", "empty", "there is no region; tag at least one object")])
    seen = set()
    for r in regions:
        i = check_name(r.name, "region")
        if i:
            issues.append(i)
        if r.name in seen:
            issues.append(Issue("error", "name", f"two regions are named '{r.name}'", r.name))
        seen.add(r.name)
        v = np.asarray(r.vertices, dtype=float).reshape(-1, 3)
        if len(v) == 0 or not r.polygons:
            issues.append(Issue("error", "empty", f"region '{r.name}' has no faces", r.name))
        elif not np.isfinite(v).all():
            issues.append(Issue("error", "nan", f"region '{r.name}' has coordinates that are not numbers", r.name))
        elif max(max(p) for p in r.polygons) >= len(v) or min(min(p) for p in r.polygons) < 0:
            issues.append(Issue("error", "index", f"region '{r.name}' names a vertex that does not exist", r.name))
        if r.size is not None and not (r.size > 0 and np.isfinite(r.size)):
            issues.append(Issue("error", "size", f"the mesh size of region '{r.name}' must be positive", r.name))
    if any(i.level == "error" for i in issues):
        raise GeometryError(issues)

    allv = np.concatenate([np.asarray(r.vertices, dtype=float).reshape(-1, 3) for r in regions])
    extent = float(np.ptp(allv, axis=0).max())
    if extent <= 0:
        raise GeometryError([Issue("error", "volume", "the scene has no extent")])
    tol = tolerance if tolerance is not None else 1e-6 * extent
    grid = np.round(allv / tol).astype(np.int64)
    _, first, weld = np.unique(grid, axis=0, return_index=True, return_inverse=True)
    points = allv[first]
    weld = weld.reshape(-1)

    bnames: list[str] = []
    per_region = []  # triangles (welded indices), tags
    offset = 0
    for r in regions:
        n = len(np.asarray(r.vertices).reshape(-1, 3))
        idx = weld[offset : offset + n]
        offset += n
        tris, tags = [], []
        degenerate = 0
        for k, poly in enumerate(r.polygons):
            p = [int(idx[i]) for i in poly]
            # leave out repeated neighbours, which welding can produce
            p = [x for j, x in enumerate(p) if x != p[j - 1]]
            if len(p) < 3 or len(set(p)) != len(p):
                degenerate += 1
                continue
            b = r.boundaries[k] if r.boundaries else None
            t = -1
            if b:
                i = check_name(b, "boundary")
                if i and b not in bnames:
                    issues.append(i)
                if b not in bnames:
                    bnames.append(b)
                t = bnames.index(b)
            for tri in _triangulate(p, points):
                tris.append(tri)
                tags.append(t)
        if degenerate:
            issues.append(
                Issue("error", "degenerate", f"region '{r.name}' has {degenerate} faces without area", r.name)
            )
        tris = np.array(tris, dtype=np.int64).reshape(-1, 3)
        tags = np.array(tags, dtype=np.int64)
        if len(tris):
            pt = points[tris]
            area = 0.5 * np.linalg.norm(np.cross(pt[:, 1] - pt[:, 0], pt[:, 2] - pt[:, 0]), axis=1)
            thin = int((area <= 1e-14 * extent**2).sum())
            if thin:
                issues.append(
                    Issue("error", "degenerate", f"region '{r.name}' has {thin} triangles without area", r.name)
                )
            if _region_checks(r.name, points, tris, issues):
                tris = tris[:, ::-1]
                # keep the lowest index first after the flip
                tris = np.roll(tris, 1, axis=1)
        per_region.append((tris, tags))
    for b in bnames:
        if b in seen:
            issues.append(Issue("error", "name", f"'{b}' names both a region and a boundary", b))
    if any(i.level == "error" for i in issues):
        raise GeometryError(issues)

    # intersections of a region with itself
    eps = 1e-9 * extent
    skipped = False
    for r, (tris, _) in zip(regions, per_region):
        und = np.unique(np.sort(_edges(tris), axis=1), axis=0)
        if len(und) * len(tris) > MAX_PAIRS:
            skipped = True
            continue
        n = _crossings(points, und, tris, eps)
        if n:
            issues.append(
                Issue("error", "self-intersection", f"region '{r.name}' intersects itself in {n} places", r.name)
            )

    # one entry per triangle; a triangle used by two regions is an interface
    alltris = np.concatenate([t for t, _ in per_region])
    alltags = np.concatenate([t for _, t in per_region])
    owner = np.concatenate([np.full(len(t), k) for k, (t, _) in enumerate(per_region)])
    key = np.sort(alltris, axis=1)
    uniq, first, inv, counts = np.unique(key, axis=0, return_index=True, return_inverse=True, return_counts=True)
    inv = inv.reshape(-1)
    if (counts > 2).any():
        issues.append(Issue("error", "overlap", "a face belongs to more than two regions"))
        raise GeometryError(issues)
    triangles = alltris[first]
    sides = np.column_stack([owner[first], np.full(len(first), -1)])
    tag = alltags[first].copy()
    second = np.setdiff1d(np.arange(len(alltris)), first)
    for j in second:
        u = inv[j]
        a = triangles[u]
        b = alltris[j]
        # the same triangle seen from the other region runs the other way
        same = any((np.roll(b, s) == a).all() for s in range(3))
        ra, rb = regions[sides[u, 0]].name, regions[owner[j]].name
        if same:
            issues.append(
                Issue(
                    "error",
                    "overlap",
                    f"regions '{ra}' and '{rb}' overlap: they share a face with the same outward normal",
                    f"{ra},{rb}",
                )
            )
            continue
        sides[u, 1] = owner[j]
        if alltags[j] >= 0:
            if tag[u] >= 0 and tag[u] != alltags[j]:
                issues.append(
                    Issue(
                        "error",
                        "tag",
                        f"a face between '{ra}' and '{rb}' has two boundary names: "
                        f"'{bnames[tag[u]]}' and '{bnames[alltags[j]]}'",
                        f"{ra},{rb}",
                    )
                )
            elif tag[u] < 0:
                # the name was given on the second region: the side set lies on its side
                tag[u] = alltags[j]
                triangles[u] = b
                sides[u] = (owner[j], sides[u, 0])

    # regions that overlap or touch without sharing faces
    shared = counts[inv] == 2
    for i in range(len(regions)):
        for j in range(i + 1, len(regions)):
            ti, tj = per_region[i][0], per_region[j][0]
            pi, pj = points[np.unique(ti)], points[np.unique(tj)]
            if (pi.min(axis=0) > pj.max(axis=0) + eps).any() or (pj.min(axis=0) > pi.max(axis=0) + eps).any():
                continue
            ni, nj = regions[i].name, regions[j].name
            found = None
            for (a, ta, na), (b, tb, nb) in (((i, ti, ni), (j, tj, nj)), ((j, tj, nj), (i, ti, ni))):
                free = ta[~shared[owner == a]]
                if len(free) == 0:
                    continue
                w = winding(points, tb, points[free].mean(axis=1))
                if (w > 0.75).any():
                    found = ("overlap", f"regions '{na}' and '{nb}' overlap: part of '{na}' lies inside '{nb}'")
                    break
                if (np.abs(w - 0.5) < 0.2).any() and found is None:
                    found = (
                        "nonconforming",
                        f"regions '{na}' and '{nb}' touch without sharing faces; "
                        "give both the same vertices and faces where they meet",
                    )
            if found is None:
                ei = np.unique(np.sort(_edges(ti), axis=1), axis=0)
                ej = np.unique(np.sort(_edges(tj), axis=1), axis=0)
                if max(len(ei) * len(tj), len(ej) * len(ti)) > MAX_PAIRS:
                    skipped = True
                elif _crossings(points, ei, tj, eps) or _crossings(points, ej, ti, eps):
                    found = ("overlap", f"regions '{ni}' and '{nj}' overlap: their surfaces cross")
            if found:
                issues.append(Issue("error", found[0], found[1], f"{ni},{nj}"))
    if skipped:
        issues.append(
            Issue(
                "warning",
                "unchecked",
                "the surfaces are too large for the intersection test; it was skipped",
            )
        )
    if any(i.level == "error" for i in issues):
        raise GeometryError(issues)
    used, local = np.unique(triangles, return_inverse=True)
    return Complex(
        points=points[used],
        triangles=local.reshape(-1, 3),
        sides=sides,
        tag=tag,
        regions=[r.name for r in regions],
        boundaries=bnames,
        sizes=[r.size for r in regions],
        issues=issues,
    )


def refine(c: Complex, size: float, factor: float = 1.4, max_passes: int = 40) -> Complex:
    """Splits edges until none is longer than `factor` times the target length.

    The target of an edge is the smallest size of the regions its triangles bound (`size`
    where a region has none). Vertices are only added on existing edges, so tagged patches,
    sharp edges and interfaces keep their exact shape.
    """
    pts = [tuple(p) for p in c.points]
    tris, sides, tag = c.triangles.copy(), c.sides.copy(), c.tag.copy()
    rsize = np.array([size if s is None else s for s in c.sizes] + [np.inf])
    for _ in range(max_passes):
        P = np.array(pts)
        h = np.minimum(rsize[sides[:, 0]], rsize[sides[:, 1]])  # -1 -> inf
        e = np.sort(_edges(tris), axis=1)
        eh = np.tile(h, 3)
        uniq, inv = np.unique(e, axis=0, return_inverse=True)
        inv = inv.reshape(-1)
        target = np.full(len(uniq), np.inf)
        np.minimum.at(target, inv, eh)
        length = np.linalg.norm(P[uniq[:, 0]] - P[uniq[:, 1]], axis=1)
        mark = length > factor * target
        if not mark.any():
            break
        mid = np.full(len(uniq), -1)
        for k in np.nonzero(mark)[0]:
            mid[k] = len(pts)
            pts.append(tuple((P[uniq[k, 0]] + P[uniq[k, 1]]) / 2))
        m = len(tris)
        tm = np.column_stack([mid[inv[:m]], mid[inv[m : 2 * m]], mid[inv[2 * m :]]])  # on 01, 12, 20
        P = np.array(pts)
        nt, ns, ng = [], [], []
        for t, (a, b, cc), mm, s, g in zip(range(m), tris, tm, sides, tag):
            k = int((mm >= 0).sum())
            if k == 0:
                new = [(a, b, cc)]
            elif k == 3:
                new = [(a, mm[0], mm[2]), (mm[0], b, mm[1]), (mm[2], mm[1], cc), (mm[0], mm[1], mm[2])]
            else:
                # rotate so that the first marked edge is 01 (and for two marks, the second is 12)
                v, q = [a, b, cc], list(mm)
                if k == 1:
                    r = q.index(max(q))
                else:
                    r = next(i for i in range(3) if q[i] >= 0 and q[(i + 1) % 3] >= 0)
                v, q = v[r:] + v[:r], q[r:] + q[:r]
                if k == 1:
                    new = [(v[0], q[0], v[2]), (q[0], v[1], v[2])]
                else:
                    new = [(q[0], v[1], q[1])]
                    # the quadrilateral v0 q0 q1 v2 is cut along its shorter diagonal
                    if np.linalg.norm(P[v[0]] - P[q[1]]) <= np.linalg.norm(P[q[0]] - P[v[2]]):
                        new += [(v[0], q[0], q[1]), (v[0], q[1], v[2])]
                    else:
                        new += [(v[0], q[0], v[2]), (q[0], q[1], v[2])]
            nt += new
            ns += [s] * len(new)
            ng += [g] * len(new)
        tris = np.array(nt, dtype=np.int64)
        sides = np.array(ns, dtype=np.int64)
        tag = np.array(ng, dtype=np.int64)
    return Complex(np.array(pts), tris, sides, tag, c.regions, c.boundaries, c.sizes, c.issues)

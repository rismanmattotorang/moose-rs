// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Closest points on a boundary: `PenetrationLocator`, `PenetrationThread` and
//! `findContactPoint` of MOOSE. The forces and slip of mechanical contact are not ported.

use crate::{FeType, geometric, shape};
use mrs_mesh::{ElemType, Mesh, Point};

/// The point of a boundary that belongs to a point elsewhere (`PenetrationInfo`).
#[derive(Clone, Debug)]
pub struct Contact {
    pub elem: usize,
    pub side: usize,
    /// Outward normal of the boundary there.
    pub normal: Point,
    /// Negative while the point is outside the body behind the boundary.
    pub distance: f64,
    /// How far the projection lies beside the face.
    pub tangential: f64,
    pub closest: Point,
    /// Reference coordinates of `closest` on the side.
    pub at: [f64; 3],
    /// Nodes of the edge or corner beyond which the projection lies.
    off: Vec<u32>,
}

/// Finds the closest points on one boundary.
pub struct Locator<'a> {
    mesh: &'a Mesh,
    tolerance: f64,
    /// Width of the strip along the edges of a face where the normals of its neighbours are
    /// mixed in; the normals on ridges are those of the faces whenever this is present.
    pub smoothing: Option<f64>,
    /// Nodes of the boundary, ascending.
    nodes: Vec<u32>,
    /// Sides of the boundary at each of these nodes, by element and side. As upstream, those of
    /// an element end before the first of its sides on the boundary that lacks the node.
    sides: Vec<Vec<(usize, usize)>>,
}

fn dot(a: Point, b: Point) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|k| a[k] - b[k])
}
fn norm(a: Point) -> f64 {
    dot(a, a).sqrt()
}
fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn unit(a: Point) -> Point {
    let n = norm(a);
    if n > 1e-15 { a.map(|x| x / n) } else { a }
}
/// `MooseUtils::absoluteFuzzyEqual`.
fn same(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-12
}

/// The geometry of one side as a surface in space.
struct Surface {
    kind: ElemType,
    nodes: Vec<u32>,
    coords: Vec<Point>,
    /// Normal of the plane of a two-dimensional element.
    out_of_plane: Point,
}

impl Surface {
    fn new(mesh: &Mesh, e: usize, side: usize) -> Self {
        let t = mesh.types[e];
        let at = |n: u32| mesh.nodes[n as usize];
        let nodes = mesh.side_nodes(e, side);
        let c = mesh.elem(e);
        let out_of_plane = if t.dim() == 2 {
            let p = at(c[0]);
            unit(cross(sub(at(c[1]), p), sub(at(c[2]), p)))
        } else {
            [0.0, 0.0, 1.0]
        };
        Self {
            kind: t.side_type(side),
            coords: nodes.iter().map(|&n| at(n)).collect(),
            nodes,
            out_of_plane,
        }
    }
    fn dim(&self) -> usize {
        self.kind.dim()
    }
    /// Position and tangents at reference coordinates.
    fn at(&self, r: [f64; 3]) -> (Point, [Point; 2]) {
        let (mut x, mut t) = ([0.0; 3], [[0.0; 3]; 2]);
        for (i, c) in self.coords.iter().enumerate() {
            let (v, d) = geometric(self.kind, i, r);
            for k in 0..3 {
                x[k] += v * c[k];
                t[0][k] += d[0] * c[k];
                t[1][k] += d[1] * c[k];
            }
        }
        (x, t)
    }
    /// Second derivatives of the position. The tangents are at most quadratic along each
    /// reference coordinate, so central differences are exact.
    fn curvature(&self, r: [f64; 3]) -> [Point; 3] {
        let change = |k: usize| {
            let (mut a, mut b) = (r, r);
            a[k] += 0.5;
            b[k] -= 0.5;
            let (a, b) = (self.at(a).1, self.at(b).1);
            [sub(a[0], b[0]), sub(a[1], b[1])]
        };
        let along = change(0);
        let across = if self.dim() == 2 {
            change(1)
        } else {
            [[0.0; 3]; 2]
        };
        [along[0], along[1], across[1]]
    }
    fn normal(&self, t: [Point; 2]) -> Point {
        unit(if self.dim() == 2 {
            cross(t[0], t[1])
        } else {
            cross(t[0], self.out_of_plane)
        })
    }
    fn centre(&self) -> [f64; 3] {
        match self.kind.linear() {
            ElemType::Tri3 => [1.0 / 3.0, 1.0 / 3.0, 0.0],
            _ => [0.0; 3],
        }
    }
    /// Reference coordinates where the vector to `p` is orthogonal to the surface.
    fn project(&self, p: Point) -> Option<[f64; 3]> {
        let mut r = self.centre();
        let two = self.dim() == 2;
        // least squares first, then Newton's method, as upstream
        let mut size = f64::INFINITY;
        for it in 0..28 {
            let newton = it >= 3;
            if size <= if newton { 1e-9 } else { 1e-3 } {
                if newton {
                    return Some(r);
                }
                continue;
            }
            let (x, t) = self.at(r);
            let d = sub(p, x);
            let c = if newton {
                self.curvature(r).map(|c| dot(c, d))
            } else {
                [0.0; 3]
            };
            let (a, b) = (dot(t[0], t[0]) - c[0], dot(t[0], t[1]) - c[1]);
            let (f, g) = (dot(t[0], d), dot(t[1], d));
            let step = if two {
                let e = dot(t[1], t[1]) - c[2];
                let det = a * e - b * b;
                [(f * e - g * b) / det, (g * a - f * b) / det]
            } else {
                [f / a, 0.0]
            };
            if !step.iter().all(|s| s.is_finite()) {
                return None;
            }
            r[0] += step[0];
            r[1] += step[1];
            size = step[0].hypot(step[1]);
            if it == 2 {
                size = f64::INFINITY; // Newton's method takes at least one step
            }
        }
        (size <= 1e-9).then_some(r)
    }
    /// `on_reference_element` of libMesh, with its tolerance.
    fn contains(&self, r: [f64; 3]) -> bool {
        const EPS: f64 = 1e-6;
        match self.kind.linear() {
            ElemType::Tri3 => r[0] >= -EPS && r[1] >= -EPS && r[0] + r[1] <= 1.0 + EPS,
            _ => r[..self.dim()].iter().all(|x| x.abs() <= 1.0 + EPS),
        }
    }
    /// Moves a point beside the face onto its edge (`Moose::restrictPointToFace`).
    fn restrict(&self, r: &mut [f64; 3]) -> Vec<u32> {
        let [x, y, _] = *r;
        let (to, off): ([f64; 2], &[usize]) = match self.kind.linear() {
            ElemType::Edge2 => match x {
                x if x < -1.0 => ([-1.0, 0.0], &[0]),
                x if x > 1.0 => ([1.0, 0.0], &[1]),
                _ => ([x, 0.0], &[]),
            },
            ElemType::Tri3 => {
                if x <= 0.0 && y <= 0.0 {
                    ([0.0, 0.0], &[0])
                } else if x > 0.0 && x < 1.0 && y < 0.0 {
                    ([x, 0.0], &[0, 1])
                } else if y > 0.0 && y < 1.0 && x < 0.0 {
                    ([0.0, y], &[2, 0])
                } else if x >= 1.0 && y - x <= -1.0 {
                    ([1.0, 0.0], &[1])
                } else if y >= 1.0 && y - x >= 1.0 {
                    ([0.0, 1.0], &[2])
                } else if x + y > 1.0 {
                    let d = (x + y - 1.0) / 2.0;
                    ([x - d, y - d], &[1, 2])
                } else {
                    ([x, y], &[])
                }
            }
            _ => {
                let off: &[usize] = match (x < -1.0, x > 1.0, y < -1.0, y > 1.0) {
                    (true, _, true, _) => &[0],
                    (true, _, _, true) => &[3],
                    (true, ..) => &[3, 0],
                    (_, true, true, _) => &[1],
                    (_, true, _, true) => &[2],
                    (_, true, ..) => &[1, 2],
                    (_, _, true, _) => &[0, 1],
                    (_, _, _, true) => &[2, 3],
                    _ => &[],
                };
                ([x.clamp(-1.0, 1.0), y.clamp(-1.0, 1.0)], off)
            }
        };
        r[..2].copy_from_slice(&to);
        off.iter().map(|&i| self.nodes[i]).collect()
    }
    /// Moves a point that lies beyond the edge of the given nodes onto it. The second value is
    /// the end of the edge beyond which it still lies (`restrictPointToSpecifiedEdgeOfFace`).
    fn restrict_to(&self, r: &mut [f64; 3], edge: &[u32]) -> Option<Option<u32>> {
        let mut at: Vec<usize> = (edge.iter())
            .filter_map(|n| self.nodes.iter().position(|m| m == n))
            .collect();
        at.sort_unstable();
        let node = |i: usize| Some(self.nodes[i]);
        // position along the edge, its range, and the nodes at the two ends
        let beyond = |s: f64, [lo, hi]: [f64; 2], a: usize, b: usize| {
            if s < lo {
                node(a)
            } else if s > hi {
                node(b)
            } else {
                None
            }
        };
        let [x, y, _] = *r;
        let square = [-1.0, 1.0];
        match (self.kind.linear(), &at[..]) {
            (ElemType::Edge2, [i]) => {
                let end = if *i == 0 { -1.0 } else { 1.0 };
                (x * end >= 1.0).then(|| {
                    r[0] = end;
                    node(*i)
                })
            }
            (ElemType::Tri3, [0, 1]) => (y <= 0.0).then(|| {
                r[1] = 0.0;
                beyond(x, [0.0, 1.0], 0, 1)
            }),
            (ElemType::Tri3, [1, 2]) => (x + y > 1.0).then(|| {
                let d = (x + y - 1.0) / 2.0;
                (r[0], r[1]) = (x - d, y - d);
                beyond(r[0], [0.0, 1.0], 2, 1)
            }),
            (ElemType::Tri3, [0, 2]) => (x <= 0.0).then(|| {
                r[0] = 0.0;
                beyond(y, [0.0, 1.0], 0, 2)
            }),
            (ElemType::Quad4, [0, 1]) => (y <= -1.0).then(|| {
                r[1] = -1.0;
                beyond(x, square, 0, 1)
            }),
            (ElemType::Quad4, [1, 2]) => (x >= 1.0).then(|| {
                r[0] = 1.0;
                beyond(y, square, 1, 2)
            }),
            (ElemType::Quad4, [2, 3]) => (y >= 1.0).then(|| {
                r[1] = 1.0;
                beyond(x, square, 3, 2)
            }),
            (ElemType::Quad4, [0, 3]) => (x <= -1.0).then(|| {
                r[0] = -1.0;
                beyond(y, square, 0, 3)
            }),
            _ => None,
        }
    }
    /// Edges closer to a point than `width`, and the weights of the faces beyond them
    /// (`getSmoothingEdgeNodesAndWeights`).
    fn strips(&self, [x, y, _]: [f64; 3], width: f64) -> Vec<(Vec<u32>, f64)> {
        // distance from each edge, as upstream measures it, also for triangles
        let edges: Vec<(f64, &[usize])> = match self.kind.linear() {
            ElemType::Edge2 => match x < width - 1.0 {
                true => vec![(1.0 + x, &[0])],
                false => vec![(1.0 - x, &[1])],
            },
            ElemType::Tri3 => vec![
                (1.0 + y, &[0, 1]),
                (1.0 - x - y, &[1, 2]),
                (1.0 + x, &[2, 0]),
            ],
            ElemType::Quad4 => vec![
                (1.0 + y, &[0, 1]),
                (1.0 - x, &[1, 2]),
                (1.0 - y, &[2, 3]),
                (1.0 + x, &[3, 0]),
            ],
            _ => Vec::new(),
        };
        (edges.into_iter().filter(|e| e.0 < width))
            .map(|(d, at)| {
                let nodes = at.iter().map(|&i| self.nodes[i]).collect();
                (nodes, (0.5 - d / (2.0 * width)).min(0.5))
            })
            .collect()
    }
    fn corners(&self) -> &[u32] {
        &self.nodes[..self.kind.n_vertices()]
    }
    /// Whether the face can be the one closest to `p` (`isFaceReasonableCandidate`).
    fn plausible(&self, p: Point, tolerance: f64) -> bool {
        // upstream evaluates at the origin of the reference element
        let (x, t) = self.at([0.0; 3]);
        let d = sub(p, x);
        let n = self.normal(t);
        let along = dot(d, n);
        let beside = norm(std::array::from_fn(|k| d[k] - along * n[k]));
        let mut size = 0.0f64;
        for a in &self.coords[..self.kind.n_vertices()] {
            for b in &self.coords[..self.kind.n_vertices()] {
                size = size.max(norm(sub(*a, *b)));
            }
        }
        let grow = 2.0 * (1.0 + along.abs() / norm(d));
        // a point at the origin itself gives NaN, which must not reject the face
        !(beside > grow * (size + 2.8284 * tolerance))
    }
}

/// Which of two faces takes a point.
enum Winner {
    First,
    Second,
    Neither,
}

impl<'a> Locator<'a> {
    pub fn new(mesh: &'a Mesh, boundary: i32, tolerance: f64) -> Self {
        let mut nodes = mesh.node_sets.get(&boundary).cloned().unwrap_or_default();
        nodes.sort_unstable();
        nodes.dedup();
        let mut sides = vec![Vec::new(); nodes.len()];
        let mut of: Vec<(usize, usize)> = (mesh.side_sets.get(&boundary).into_iter().flatten())
            .map(|&(e, s)| (e as usize, s as usize))
            .collect();
        of.sort_unstable();
        of.dedup();
        for all in of.chunk_by(|a, b| a.0 == b.0) {
            let on: Vec<Vec<u32>> = all.iter().map(|&(e, s)| mesh.side_nodes(e, s)).collect();
            for n in &on[0] {
                if let Ok(i) = nodes.binary_search(n) {
                    let with = all.iter().zip(&on).take_while(|(_, m)| m.contains(n));
                    sides[i].extend(with.map(|(&at, _)| at));
                }
            }
        }
        Self {
            mesh,
            tolerance,
            smoothing: None,
            nodes,
            sides,
        }
    }

    /// The closest point to `p`; `None` where no face lies opposite to it. The face `before`,
    /// found by an earlier search, is kept while `p` still projects onto it.
    pub fn find(&self, p: Point, before: Option<&Contact>) -> Option<Contact> {
        self.find_among(p, before, None)
    }

    /// The `n` nodes of the boundary that are closest to `p`, or nothing if it has no more.
    pub fn patch(&self, p: Point, n: usize) -> Option<Vec<u32>> {
        if self.nodes.len() <= n {
            return None;
        }
        let mut all: Vec<(f64, u32)> = (self.nodes.iter().enumerate())
            .map(|(i, &m)| {
                let d = sub(self.mesh.nodes[m as usize], p);
                (dot(d, d), i as u32)
            })
            .collect();
        all.sort_unstable_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        Some(all[..n].iter().map(|x| x.1).collect())
    }

    /// [`Self::find`] where only the nodes of a patch count.
    pub fn find_among(
        &self,
        p: Point,
        before: Option<&Contact>,
        patch: Option<&[u32]>,
    ) -> Option<Contact> {
        if let Some(c) = before.and_then(|b| self.still(p, b)) {
            return Some(self.smooth(c, &[], p));
        }
        let far = |n: u32| {
            let d = sub(self.mesh.nodes[n as usize], p);
            dot(d, d)
        };
        let order = |a: &usize, b: &usize| far(self.nodes[*a]).total_cmp(&far(self.nodes[*b]));
        let nearest = match patch {
            Some(of) => of.iter().map(|&i| i as usize).min_by(order)?,
            None => (0..self.nodes.len()).min_by(order)?,
        };
        let mut found: Vec<(Contact, Surface)> = Vec::new();
        let mut done = None;
        for &(e, s) in &self.sides[nearest] {
            // upstream leaves an element at the first side that does not qualify
            if done == Some(e) {
                continue;
            }
            let f = Surface::new(self.mesh, e, s);
            if f.dim() > 0 && !f.plausible(p, self.tolerance) {
                done = Some(e);
                continue;
            }
            if let Some(c) = self.on(&f, e, s, p) {
                found.push((c, f));
            }
        }
        let best = match &found[..] {
            [] => None,
            [one] => Some(one.0.clone()),
            _ => (self.on_ridge(&found, p)).or_else(|| self.compete(&found)),
        };
        let best = best.filter(|c| c.tangential <= self.tolerance)?;
        Some(self.smooth(best, &found, p))
    }

    /// The point on the face of an earlier search, if it stays there.
    fn still(&self, p: Point, before: &Contact) -> Option<Contact> {
        let f = Surface::new(self.mesh, before.elem, before.side);
        let c = self.on(&f, before.elem, before.side, p)?;
        // upstream does not call a point at the end of a line inside
        if f.dim() == 0 {
            return None;
        }
        let beside = before.tangential > 0.0
            && c.tangential <= self.tolerance
            && (f.dim() != 2 || c.off.len() > 1);
        (c.tangential <= 0.0 || beside).then_some(c)
    }

    /// Mixes in the normals of the neighbours near the edges of a face
    /// (`PenetrationThread::smoothNormal`, edge based).
    fn smooth(&self, mut c: Contact, found: &[(Contact, Surface)], p: Point) -> Contact {
        let Some(width) = self.smoothing.filter(|w| *w > 0.0) else {
            return c;
        };
        let f = Surface::new(self.mesh, c.elem, c.side);
        let mut near: Vec<(Vec<u32>, f64, Contact)> = Vec::new();
        for (edge, w) in f.strips(c.at, width) {
            let next = self.beside(&edge, &[c.elem], found, p);
            if let Some(n) = next.into_iter().next() {
                near.push((edge, w, n));
            }
        }
        let mut parts: Vec<(f64, Point)> = near.iter().map(|n| (n.1, n.2.normal)).collect();
        if let [a, b] = &near[..] {
            let corner: Vec<u32> = (a.0.iter().copied()).filter(|n| b.0.contains(n)).collect();
            let known = [c.elem, a.2.elem, b.2.elem];
            let more = self.beside(&corner, &known, found, p);
            if !more.is_empty() {
                (parts[0].0, parts[1].0) = (a.1 * (1.0 - b.1), b.1 * (1.0 - a.1));
                let w = a.1 * b.1 / more.len() as f64;
                parts.extend(more.iter().map(|m| (w, m.normal)));
            }
        }
        if !parts.is_empty() {
            let own = 1.0 - parts.iter().map(|x| x.0).sum::<f64>();
            parts.push((own, c.normal));
            c.normal = unit(std::array::from_fn(|k| {
                parts.iter().map(|(w, n)| w * n[k]).sum()
            }));
        }
        c
    }

    /// Projections of `p` onto the other faces of the boundary at an edge or corner
    /// (`getInfoForFacesWithCommonNodes`): one for an edge, all for a corner of a surface.
    fn beside(
        &self,
        edge: &[u32],
        not: &[usize],
        found: &[(Contact, Surface)],
        p: Point,
    ) -> Vec<Contact> {
        let mut out: Vec<Contact> = Vec::new();
        let Some(Ok(at)) = edge.first().map(|n| self.nodes.binary_search(n)) else {
            return out;
        };
        let all = self.mesh.dim == 3 && edge.len() == 1;
        for &(e, s) in &self.sides[at] {
            if not.contains(&e) {
                continue;
            }
            let f = Surface::new(self.mesh, e, s);
            if !edge.iter().all(|n| f.nodes.contains(n)) {
                continue;
            }
            let known = found.iter().find(|x| (x.0.elem, x.0.side) == (e, s));
            let c = known.map_or_else(|| self.on(&f, e, s, p), |x| Some(x.0.clone()));
            out.extend(c);
            if !all && !out.is_empty() {
                break;
            }
        }
        out
    }

    /// Projection onto one side (`findContactPoint`).
    fn on(&self, f: &Surface, elem: usize, side: usize, p: Point) -> Option<Contact> {
        if f.dim() == 0 {
            let x = f.coords[0];
            let c = self.mesh.elem(elem);
            let ends = [c[0], c[1]].map(|n| self.mesh.nodes[n as usize]);
            let mut normal = unit(sub(ends[1], ends[0]));
            if f.nodes[0] == c[0] {
                normal = normal.map(|v| -v);
            }
            let d = sub(x, p);
            let distance = dot(d, normal);
            return Some(Contact {
                elem,
                side,
                normal,
                distance,
                tangential: norm(std::array::from_fn(|k| d[k] - distance * normal[k])),
                closest: x,
                at: [0.0; 3],
                off: Vec::new(),
            });
        }
        let at = f.project(p)?;
        let (closest, t) = f.at(at);
        let normal = f.normal(t);
        let d = sub(p, closest);
        let mut c = Contact {
            elem,
            side,
            normal,
            distance: if dot(d, normal) > 0.0 {
                -norm(d)
            } else {
                norm(d)
            },
            tangential: 0.0,
            closest,
            at,
            off: Vec::new(),
        };
        if !f.contains(at) {
            let mut r = at;
            c.off = f.restrict(&mut r);
            c.tangential = norm(sub(f.at(r).0, closest));
        }
        Some(c)
    }

    /// A point on the edge between two faces, or at the corner between several.
    fn on_ridge(&self, found: &[(Contact, Surface)], p: Point) -> Option<Contact> {
        /// A point on the edge of two faces, held by one of them.
        struct Ridge {
            x: Point,
            tangential: f64,
            end: Option<u32>,
            face: usize,
            at: [f64; 3],
        }
        let mut sets: Vec<Vec<Ridge>> = Vec::new();
        for i in 0..found.len() {
            for j in i + 1..found.len() {
                let ((a, f), (b, g)) = (&found[i], &found[j]);
                let common: Vec<u32> = (f.corners().iter().copied())
                    .filter(|n| g.corners().contains(n))
                    .collect();
                if common.len() != f.dim() {
                    continue;
                }
                let (mut ra, mut rb) = (a.at, b.at);
                let (Some(end), Some(_)) = (
                    f.restrict_to(&mut ra, &common),
                    g.restrict_to(&mut rb, &common),
                ) else {
                    continue;
                };
                // the face onto which the point nearly projects
                let (da, db) = (a.distance.abs(), b.distance.abs());
                let first = same(da, db) || da > db;
                let (face, at) = if first { (i, ra) } else { (j, rb) };
                let x = found[face].1.at(at).0;
                let end = end.filter(|_| f.dim() == 2);
                let r = Ridge {
                    x,
                    tangential: end.map_or(0.0, |n| norm(sub(self.mesh.nodes[n as usize], x))),
                    end,
                    face,
                    at,
                };
                match sets
                    .iter_mut()
                    .find(|s| r.end.is_some() && s[0].end == r.end)
                {
                    Some(s) => s.push(r),
                    None => sets.push(vec![r]),
                }
            }
        }
        // closest point of each set, unless it lies too far beyond the end of its edge
        let place = |s: &[Ridge]| match s[0].end {
            Some(n) if s.len() > 1 => Some(self.mesh.nodes[n as usize]),
            Some(_) if s[0].tangential > self.tolerance => None,
            _ => Some(s[0].x),
        };
        let mut best: Option<(f64, Point, &Vec<Ridge>)> = None;
        for s in &sets {
            let Some(x) = place(s) else { continue };
            let d = norm(sub(p, x));
            if best.as_ref().is_none_or(|b| d < b.0) {
                best = Some((d, x, s));
            }
        }
        let (d, x, set) = best?;
        let face = set.iter().map(|r| r.face).min()?;
        let mut c = found[face].0.clone();
        c.closest = x;
        c.distance = if c.distance >= 0.0 { d } else { -d };
        if self.smoothing.is_none() {
            let n = unit(sub(x, p));
            c.normal = if dot(n, c.normal) < 0.0 {
                n.map(|v| -v)
            } else {
                n
            };
        }
        if let [one] = &set[..] {
            (c.tangential, c.at) = (one.tangential, one.at);
        } else {
            c.tangential = 0.0;
            let mut r = c.at;
            found[face].1.restrict(&mut r);
            c.at = r;
        }
        Some(c)
    }

    fn compete(&self, found: &[(Contact, Surface)]) -> Option<Contact> {
        let (mut best, mut i) = (0, 1);
        while i < found.len() && best < found.len() {
            match self.winner(&found[best].0, &found[i].0) {
                Winner::First => i += 1,
                Winner::Second => {
                    best = i;
                    i += 1;
                }
                Winner::Neither => {
                    best = i + 1;
                    i += 2;
                }
            }
        }
        found.get(best).map(|f| f.0.clone())
    }

    fn winner(&self, a: &Contact, b: &Contact) -> Winner {
        let tol = self.tolerance;
        let (ta, tb) = (a.tangential, b.tangential);
        if ta > tol && tb > tol {
            return Winner::Neither;
        }
        if ta == 0.0 && tb > 0.0 || tb > tol {
            return Winner::First;
        }
        if tb == 0.0 && ta > 0.0 || ta > tol {
            return Winner::Second;
        }
        if ta > 0.0 || tb > 0.0 {
            let shared = a.off.iter().filter(|n| b.off.contains(n)).count();
            if shared > 0 {
                return match (a.off.len(), b.off.len()) {
                    (2, 1) => Winner::First,
                    (1, 2) => Winner::Second,
                    (2, 2) if shared == 1 => self.nearer(a, b),
                    // a ridge that was rejected before
                    _ => Winner::Neither,
                };
            }
        }
        self.nearer(a, b)
    }

    fn nearer(&self, a: &Contact, b: &Contact) -> Winner {
        let (da, db) = (a.distance, b.distance);
        // `relativeFuzzyLessThan`
        let less = |x: f64, y: f64| x < y - 1e-12 * (x.abs() + y.abs());
        let first = match (da >= 0.0, db >= 0.0) {
            (true, false) => true,
            (false, true) => false,
            _ if less(da.abs(), db.abs()) => true,
            _ if less(db.abs(), da.abs()) => false,
            _ => a.elem < b.elem,
        };
        if first { Winner::First } else { Winner::Second }
    }
}

impl Contact {
    /// Nodes of the side whose Lagrange functions of some order do not vanish there, with the
    /// values of these functions.
    pub fn weights(&self, mesh: &Mesh, fe: FeType) -> Vec<(u32, f64)> {
        let t = mesh.types[self.elem].side_type(self.side);
        let nodes = mesh.side_nodes(self.elem, self.side);
        if t.dim() == 0 {
            return vec![(nodes[0], 1.0)];
        }
        (0..fe.n_dofs(t))
            .map(|i| (nodes[i], shape(fe, t, i, self.at).0))
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::{FeType, Locator, Mesh, norm, sub};
    use mrs_mesh::{Box3, ElemType, generate};

    fn block(dim: usize, t: ElemType, n: usize) -> Mesh {
        let b = Box3 {
            dim,
            n: [n; 3],
            min: [0.0; 3],
            max: [1.0; 3],
            bias: [1.0; 3],
        };
        let mut m = generate(&b, t).unwrap();
        m.node_sets_from_side_sets();
        m
    }

    #[test]
    fn a_point_outside_projects_with_negative_distance() {
        use ElemType::*;
        for (dim, t) in [
            (1, Edge2),
            (2, Quad4),
            (2, Quad9),
            (2, Tri3),
            (3, Hex8),
            (3, Hex27),
            (3, Tet4),
        ] {
            let m = block(dim, t, 3);
            // the boundary at x = 1
            let id = m.boundary_id("right").unwrap();
            let l = Locator::new(&m, id, 0.0);
            let mut p = [1.5, 0.4, 0.3];
            p[dim..].fill(0.0);
            let c = l.find(p, None).unwrap();
            assert!((c.distance + 0.5).abs() < 1e-12, "{t:?} {c:?}");
            assert!((c.normal[0] - 1.0).abs() < 1e-12, "{t:?} {c:?}");
            for k in 1..dim {
                assert!((c.closest[k] - p[k]).abs() < 1e-12, "{t:?} {c:?}");
            }
            let w = c.weights(&m, FeType::P1);
            let x: [f64; 3] =
                std::array::from_fn(|k| w.iter().map(|(n, w)| w * m.nodes[*n as usize][k]).sum());
            assert!(norm(sub(x, c.closest)) < 1e-12, "{t:?}");
            // beside the face there is none, unless the tolerance admits it
            if dim > 1 {
                let beside = [1.5, 1.05, p[2]];
                assert!(l.find(beside, None).is_none(), "{t:?}");
                let wide = Locator::new(&m, id, 0.1).find(beside, None).unwrap();
                // on triangles the way back to the edge is orthogonal only in reference space
                let slack = if t == Tet4 { 0.05 } else { 1e-12 };
                assert!(
                    (0.05 - 1e-12..=0.05 + slack).contains(&wide.tangential),
                    "{t:?} {wide:?}"
                );
            }
        }
    }
}

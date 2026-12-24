// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! The common refinement of two surfaces that face each other (`AutomaticMortarGeneration` and
//! `MortarSegmentHelper`, in three dimensions).
//!
//! Every face is divided into flat triangles and quadrilaterals. Those of the primary surface are
//! projected on the plane of one of the secondary surface and cut with it; what they share is
//! divided into triangles, which are the segments.

use crate::geometric;
use mrs_core::{Error, Result};
use mrs_mesh::{ElemType, Flat, Mesh, Mortar, Point, Segment, Segments, Triangulation};
use std::collections::{BTreeMap, BTreeSet};

/// Upstream's `TOLERANCE`.
const TOLERANCE: f64 = 1e-6;
/// Relative size of what is nothing in the plane of a face.
const SMALL: f64 = 1e-8;

fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|k| a[k] - b[k])
}
fn dot(a: Point, b: Point) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn norm(a: Point) -> f64 {
    dot(a, a).sqrt()
}
fn unit(a: Point) -> Point {
    let size = norm(a);
    if size > 0.0 { a.map(|x| x / size) } else { a }
}

type P2 = [f64; 2];
fn sub2(a: P2, b: P2) -> P2 {
    [a[0] - b[0], a[1] - b[1]]
}
fn cross2(a: P2, b: P2) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}
fn norm2(a: P2) -> f64 {
    a[0].hypot(a[1])
}
/// Twice the area of a triangle, positive if it turns to the left.
fn turn(a: P2, b: P2, c: P2) -> f64 {
    cross2(sub2(b, a), sub2(c, a))
}
fn area(p: &[P2]) -> f64 {
    let next = |i: usize| p[(i + 1) % p.len()];
    0.5 * (0..p.len()).map(|i| cross2(p[i], next(i))).sum::<f64>()
}
fn mean(p: &[P2]) -> P2 {
    let n = p.len() as f64;
    [0, 1].map(|k| p.iter().map(|x| x[k]).sum::<f64>() / n)
}

/// Nodes of the flat parts of a face (`getMortarSubElementNodeIndices`).
fn parts(t: ElemType) -> Result<&'static [&'static [usize]]> {
    let all: &'static [&'static [usize]] = match t {
        ElemType::Tri3 => &[&[0, 1, 2]],
        ElemType::Quad4 => &[&[0, 1, 2, 3]],
        ElemType::Tri6 => &[&[0, 3, 5], &[3, 4, 5], &[3, 1, 4], &[5, 4, 2]],
        ElemType::Quad8 => &[
            &[0, 4, 7],
            &[4, 1, 5],
            &[5, 2, 6],
            &[7, 6, 3],
            &[4, 5, 6, 7],
        ],
        ElemType::Quad9 => &[&[0, 4, 8, 7], &[4, 1, 5, 8], &[8, 5, 2, 6], &[7, 8, 6, 3]],
        t => {
            return Err(Error::input(format!(
                "Face element type: {t:?} not supported for 3D mortar"
            )));
        }
    };
    Ok(all)
}

/// A place in the reference element of a flat part with these corners, given a point in its
/// plane. `None` if it is outside, or if the part is folded.
fn inverse(corners: &[P2], at: P2) -> Option<P2> {
    let size = (0..corners.len())
        .map(|i| norm2(sub2(corners[(i + 1) % corners.len()], corners[i])))
        .fold(0.0, f64::max);
    if size.is_nan() || size <= 0.0 {
        return None;
    }
    let x: Vec<P2> = (corners.iter())
        .map(|c| sub2(*c, corners[0]).map(|v| v / size))
        .collect();
    let at = sub2(at, corners[0]).map(|v| v / size);
    if x.len() == 3 {
        let det = cross2(x[1], x[2]);
        if det.abs() <= 1e-12 {
            return None;
        }
        let r = [cross2(at, x[2]) / det, cross2(x[1], at) / det];
        let all = [1.0 - r[0] - r[1], r[0], r[1]];
        if all.iter().any(|v| *v < -SMALL) {
            return None;
        }
        // rounding at an edge
        let all = all.map(|v| v.clamp(0.0, 1.0));
        let sum: f64 = all.iter().sum();
        return Some([all[1] / sum, all[2] / sum]);
    }
    // c + a xi + b eta + d xi eta
    let of = |s: [f64; 4]| [0, 1].map(|k| 0.25 * (0..4).map(|i| s[i] * x[i][k]).sum::<f64>());
    let c = of([1.0; 4]);
    let a = of([-1.0, 1.0, 1.0, -1.0]);
    let b = of([-1.0, -1.0, 1.0, 1.0]);
    let d = of([1.0, -1.0, 1.0, -1.0]);
    // without folds, the map of the square is one to one, and Newton's method finds the place
    // from one of these
    for start in [
        [0.0, 0.0],
        [-0.9, -0.9],
        [0.9, -0.9],
        [0.9, 0.9],
        [-0.9, 0.9],
    ] {
        let [mut xi, mut eta] = start;
        for _ in 0..30 {
            let r = [0, 1].map(|k| c[k] + a[k] * xi + b[k] * eta + d[k] * xi * eta - at[k]);
            if norm2(r) < 1e-14 {
                break;
            }
            let (u, v) = (
                [0, 1].map(|k| a[k] + d[k] * eta),
                [0, 1].map(|k| b[k] + d[k] * xi),
            );
            let det = cross2(u, v);
            if det.abs() <= 1e-12 {
                break;
            }
            xi -= cross2(r, v) / det;
            eta -= cross2(u, r) / det;
        }
        let r = [0, 1].map(|k| c[k] + a[k] * xi + b[k] * eta + d[k] * xi * eta - at[k]);
        let inside = xi.abs() <= 1.0 + SMALL && eta.abs() <= 1.0 + SMALL;
        if inside && norm2(r) <= 1e-10 {
            return Some([xi.clamp(-1.0, 1.0), eta.clamp(-1.0, 1.0)]);
        }
    }
    None
}

/// The place in the reference element of a face that belongs to one in a flat part of it.
fn in_face(t: ElemType, nodes: &[usize], at: P2) -> Point {
    let part = [ElemType::Tri3, ElemType::Quad4][nodes.len() - 3];
    let mut out = [0.0; 3];
    for (i, &n) in nodes.iter().enumerate() {
        let (w, x) = (geometric(part, i, [at[0], at[1], 0.0]).0, t.node_ref(n));
        (0..3).for_each(|k| out[k] += w * x[k]);
    }
    out
}

/// Where a point of a segment (in the reference triangle) lies in the reference elements of the
/// secondary and the primary face (`projectQPoints3d`, `mapQPoints3dFromReference`).
pub fn faces_at(m: &Mesh, s: &Segment, flat: &Flat, r: P2) -> Result<[Point; 2]> {
    let w = [1.0 - r[0] - r[1], r[0], r[1]];
    let mix = |p: &[Point]| -> Point {
        std::array::from_fn(|k| (0..3).map(|i| w[i] * p[i][k]).sum::<f64>())
    };
    if let Some(c) = &flat.corners {
        return Ok([mix(&c[0]), mix(&c[1])]);
    }
    let u = unit(sub(s.points[1], s.points[0]));
    let normal = unit(cross(u, sub(s.points[2], s.points[0])));
    let v = cross(normal, u);
    let flatten = |p: Point| [dot(sub(p, s.points[0]), u), dot(sub(p, s.points[0]), v)];
    let at = flatten(mix(&s.points));
    let place = |k: usize| -> Result<Point> {
        let e = [s.secondary, s.primary][k] as usize;
        let nodes = parts(m.types[e])?[usize::from(flat.part[k])];
        let corner = |&n: &usize| flatten(m.nodes[m.elem(e)[n] as usize]);
        let corners: Vec<P2> = nodes.iter().map(corner).collect();
        let found = inverse(&corners, at).ok_or_else(|| {
            Error::solve(format!(
                "Unable to map 3D mortar quadrature point to subpatch {} of parent element {e}",
                flat.part[k]
            ))
        })?;
        Ok(in_face(m.types[e], nodes, found))
    };
    Ok([place(0)?, place(1)?])
}

/// `validateProjectedQuadrilateral`
fn check(p: &[P2], side: &str) -> Result<()> {
    if p.len() != 4 {
        return Ok(());
    }
    // the sine of each angle, all with the same sign
    let sine = |i: usize| {
        let (a, b) = (sub2(p[(i + 1) % 4], p[i]), sub2(p[(i + 3) % 4], p[i]));
        cross2(a, b) / (norm2(a) * norm2(b))
    };
    let all = [0, 1, 2, 3].map(sine);
    if all.iter().all(|s| *s > SMALL) || all.iter().all(|s| *s < -SMALL) {
        return Ok(());
    }
    Err(Error::solve(format!(
        "The projected {side} mortar quadrilateral is folded, singular, or non-injective in the clipping plane."
    )))
}

/// The unoriented normal of a flat part at its middle.
fn normal_of(p: &[Point]) -> Result<Point> {
    let (a, b) = if p.len() == 3 {
        (sub(p[1], p[0]), sub(p[2], p[0]))
    } else {
        let of = |i: usize, j: usize, k: usize, l: usize| {
            std::array::from_fn(|d| 0.25 * (p[i][d] + p[j][d] - p[k][d] - p[l][d]))
        };
        (of(1, 2, 0, 3), of(2, 3, 0, 1))
    };
    let n = cross(a, b);
    if norm(n) <= TOLERANCE * norm(a) * norm(b) {
        return Err(Error::solve(
            "GEOMETRIC_NORMAL 3D mortar subpatch plane construction encountered a degenerate subpatch.",
        ));
    }
    Ok(unit(n))
}

/// A flat part of the secondary surface with its plane (`MortarSegmentHelper`).
struct Plane {
    center: Point,
    normal: Point,
    u: Point,
    v: Point,
    /// Its corners in the plane, turning to the left.
    poly: Vec<P2>,
    area_tol: f64,
    length_tol: f64,
    /// Part of it that has no partner yet.
    left: f64,
}

/// A polygon with its division into triangles.
type Cut = (Vec<P2>, Vec<[usize; 3]>);

impl Plane {
    fn new(nodes: &[Point], normal: Point) -> Result<Self> {
        let n = nodes.len() as f64;
        let center = std::array::from_fn(|k| nodes.iter().map(|p| p[k]).sum::<f64>() / n);
        let (a, b) = (sub(nodes[0], nodes[1]), sub(nodes[2], nodes[1]));
        let orient = dot(cross(b, a), normal);
        let u = unit(cross(normal, sub(nodes[0], center)));
        let v = match orient > 0.0 {
            true => unit(cross(normal, u)),
            false => unit(cross(u, normal)),
        };
        let mut out = Self {
            center,
            normal,
            u,
            v,
            poly: Vec::new(),
            area_tol: 0.0,
            length_tol: 0.0,
            left: 1.0,
        };
        out.poly = nodes.iter().map(|p| out.flatten(*p)).collect();
        check(&out.poly, "secondary")?;
        let size = area(&out.poly);
        out.area_tol = SMALL * size;
        out.length_tol = SMALL * size.sqrt();
        Ok(out)
    }
    fn flatten(&self, p: Point) -> P2 {
        let d = sub(p, self.center);
        [dot(d, self.u), dot(d, self.v)]
    }
    fn lift(&self, p: P2) -> Point {
        std::array::from_fn(|k| p[0] * self.u[k] + p[1] * self.v[k] + self.center[k])
    }

    /// Whether all points lie outside of one edge (`isDisjoint`).
    fn apart(&self, other: &[P2]) -> bool {
        let n = self.poly.len();
        (0..n).any(|i| {
            let (a, b) = (self.poly[i], self.poly[(i + 1) % n]);
            !other.iter().any(|p| -turn(a, b, *p) < -self.area_tol)
        })
    }

    /// The part of this face inside of a polygon (`clipProjectedPoly`).
    fn clip(&self, by: &[P2]) -> Vec<P2> {
        if self.apart(by) {
            return Vec::new();
        }
        let mut out = self.poly.clone();
        for i in 0..by.len() {
            if out.len() < 3 {
                return Vec::new();
            }
            let old = std::mem::take(&mut out);
            let (a, b) = (by[i], by[(i + 1) % by.len()]);
            // close to an edge counts as inside: where edges coincide, their intersection is not
            // determined
            let inside = |p: P2| -turn(a, b, p) < self.area_tol;
            let crossing = |p: P2, q: P2| {
                let (dp, dq) = (sub2(q, p), sub2(b, a));
                let s = (cross2(sub2(a, p), dq) / cross2(dp, dq)).clamp(0.0, 1.0);
                (s, [p[0] + s * dp[0], p[1] + s * dp[1]])
            };
            for j in 0..old.len() {
                let (before, now) = (old[j], old[(j + 1) % old.len()]);
                match (inside(before), inside(now)) {
                    (false, true) => {
                        let (s, x) = crossing(before, now);
                        if s < 1.0 - SMALL {
                            out.push(x);
                        }
                        out.push(now);
                    }
                    (true, true) => out.push(now),
                    (true, false) => {
                        let (s, x) = crossing(before, now);
                        if s > SMALL {
                            out.push(x);
                        }
                    }
                    (false, false) => {}
                }
            }
        }
        if out.len() < 3 {
            return Vec::new();
        }
        let mut clean = vec![out[out.len() - 1]];
        for p in &out[..out.len() - 1] {
            if norm2(sub2(*p, clean[clean.len() - 1])) > self.length_tol {
                clean.push(*p);
            }
        }
        clean
    }

    /// Leaves out corners that are none (`canonicalize_polygon`).
    fn tidy(&self, p: &mut Vec<P2>) {
        if area(p) < 0.0 {
            p.reverse();
        }
        while p.len() > 3 {
            let n = p.len();
            let needless = (0..n).find(|&i| {
                let (a, b, c) = (p[(i + n - 1) % n], p[i], p[(i + 1) % n]);
                norm2(sub2(b, a)) <= self.length_tol
                    || norm2(sub2(c, b)) <= self.length_tol
                    || 0.5 * turn(a, b, c).abs() <= self.area_tol
            });
            match needless {
                Some(i) => p.remove(i),
                None => break,
            };
        }
        if area(p) < 0.0 {
            p.reverse();
        }
    }

    /// `triangulatePoly`; the polygon is convex, as the common part of two convex ones.
    fn divide(&self, mut p: Vec<P2>, how: Triangulation, again: bool) -> Cut {
        let plain = how == Triangulation::Centroid && !again;
        if !plain {
            self.tidy(&mut p);
        }
        let n = p.len();
        if n < 3 {
            return (p, Vec::new());
        }
        let large = |a: P2, b: P2, c: P2| 0.5 * turn(a, b, c).abs() > self.area_tol;
        if n == 3 && !again {
            let all = match plain || large(p[0], p[1], p[2]) {
                true => vec![[0, 1, 2]],
                false => Vec::new(),
            };
            return (p, all);
        }
        if n == 3 || how == Triangulation::Centroid {
            let center = if plain { mean(&p) } else { centroid(&p) };
            let all: Vec<[usize; 3]> = (0..n)
                .map(|i| [i, (i + 1) % n, n])
                .filter(|t| plain || large(p[t[0]], p[t[1]], center))
                .collect();
            p.push(center);
            return (p, all);
        }
        let mut all: Vec<[usize; 3]> = (1..n - 1).map(|i| [0, i, i + 1]).collect();
        if how == Triangulation::Delaunay {
            flip(&p, &mut all);
        }
        all.retain(|t| large(p[t[0]], p[t[1]], p[t[2]]));
        (p, all)
    }
}

/// `polygon_centroid`
fn centroid(p: &[P2]) -> P2 {
    let (mut twice, mut sum) = (0.0, [0.0; 2]);
    for i in 0..p.len() {
        let (a, b) = (p[i], p[(i + 1) % p.len()]);
        let c = cross2(a, b);
        twice += c;
        (0..2).for_each(|k| sum[k] += (a[k] + b[k]) * c);
    }
    if twice.abs() <= TOLERANCE {
        return mean(p);
    }
    sum.map(|v| v / (3.0 * twice))
}

/// Exchanges diagonals until no corner lies in the circle of a triangle
/// (`performLocalDelaunayFlips`).
fn flip(p: &[P2], all: &mut [[usize; 3]]) {
    let within = |[a, b, c]: [usize; 3], q: usize| {
        let [a, b, c] = [a, b, c].map(|i| sub2(p[i], p[q]));
        let square = |x: P2| x[0] * x[0] + x[1] * x[1];
        let both = |x: P2, y: P2| (x[0] * y[1]).abs() + (x[1] * y[0]).abs();
        let det = square(a) * cross2(b, c) - square(b) * cross2(a, c) + square(c) * cross2(a, b);
        // four corners on one circle keep the diagonal they have
        let size = square(a) * both(b, c) + square(b) * both(a, c) + square(c) * both(a, b);
        det > TOLERANCE * size
    };
    // each exchange lowers the surface over a paraboloid, so no diagonal comes back
    for _ in 0..p.len() * p.len() {
        let mut found = None;
        'search: for i in 0..all.len() {
            for j in i + 1..all.len() {
                let shared: Vec<usize> = (all[i].iter().copied())
                    .filter(|v| all[j].contains(v))
                    .collect();
                let [a, b] = shared[..] else { continue };
                let apex = |t: &[usize; 3]| t.iter().copied().find(|v| *v != a && *v != b);
                let (Some(c), Some(d)) = (apex(&all[i]), apex(&all[j])) else {
                    continue;
                };
                let long = norm2(sub2(p[d], p[c])).powi(4);
                let convex = turn(p[c], p[d], p[a]) * turn(p[c], p[d], p[b]) < -TOLERANCE * long;
                if convex && within(all[i], d) {
                    found = Some((i, j, a, b, c, d));
                    break 'search;
                }
            }
        }
        let Some((i, j, a, b, c, d)) = found else {
            return;
        };
        let left = |x: usize, y: usize, z: usize| match turn(p[x], p[y], p[z]) >= 0.0 {
            true => [x, y, z],
            false => [x, z, y],
        };
        (all[i], all[j]) = (left(c, d, b), left(d, c, a));
    }
}

/// Weights of the nodes of a face (`QNodal`).
fn node_weights(t: ElemType) -> Vec<f64> {
    let of = |n: usize, a: f64, m: usize, b: f64| [vec![a; n], vec![b; m]].concat();
    match t {
        ElemType::Tri3 => vec![1.0 / 6.0; 3],
        ElemType::Quad4 => vec![1.0; 4],
        ElemType::Tri6 => of(3, 1.0 / 38.0, 3, 8.0 / 57.0),
        ElemType::Quad8 => of(4, 12.0 / 79.0, 4, 67.0 / 79.0),
        _ => [of(4, 1.0 / 9.0, 4, 4.0 / 9.0), vec![16.0 / 9.0]].concat(),
    }
}

/// Mean normals at the nodes of the secondary surface (`computeNodalGeometry`).
fn normals(m: &Mesh, how: &Mortar, faces: &[u32]) -> Result<BTreeMap<u32, Point>> {
    let sign = if how.inward { -1.0 } else { 1.0 };
    let mut sums: BTreeMap<u32, Point> = BTreeMap::new();
    for &e in faces {
        let Some(&parent) = m.parents.get(&e) else {
            return Err(Error::input(format!(
                "No interior parent exists for element {e}. There may be a problem with your sideset set-up."
            )));
        };
        let (t, nodes) = (m.types[e as usize], m.elem(e as usize));
        parts(t)?;
        let inside = m.centroid(parent as usize);
        for (k, w) in node_weights(t).into_iter().enumerate() {
            let (mut a, mut b) = ([0.0; 3], [0.0; 3]);
            for (i, &n) in nodes.iter().enumerate() {
                let g = geometric(t, i, t.node_ref(k)).1;
                for d in 0..3 {
                    a[d] += g[0] * m.nodes[n as usize][d];
                    b[d] += g[1] * m.nodes[n as usize][d];
                }
            }
            let mut normal = cross(a, b);
            if dot(normal, sub(m.nodes[nodes[k] as usize], inside)) < 0.0 {
                normal = normal.map(|v| -v);
            }
            let sum = sums.entry(nodes[k]).or_default();
            (0..3).for_each(|d| sum[d] += sign * w * normal[d]);
        }
    }
    Ok(sums.into_iter().map(|(n, v)| (n, unit(v))).collect())
}

/// Elements of the primary surface beyond the edges of each.
fn neighbors(m: &Mesh, faces: &[u32]) -> BTreeMap<u32, Vec<u32>> {
    let mut edges: BTreeMap<[u32; 2], Vec<u32>> = BTreeMap::new();
    let ends = |e: u32| {
        let n = if m.types[e as usize].linear() == ElemType::Tri3 {
            3
        } else {
            4
        };
        let nodes = &m.elem(e as usize)[..n];
        (0..n).map(move |i| {
            let (a, b) = (nodes[i], nodes[(i + 1) % n]);
            [a.min(b), a.max(b)]
        })
    };
    for &e in faces {
        ends(e).for_each(|k| edges.entry(k).or_default().push(e));
    }
    let beyond = |e: u32| {
        let all = ends(e).flat_map(|k| edges[&k].iter().copied());
        all.filter(|&x| x != e).collect()
    };
    faces.iter().map(|&e| (e, beyond(e))).collect()
}

/// Builds the segments between two surfaces (`buildMortarSegmentMesh3d`).
pub fn mortar_surfaces(m: &Mesh, how: Mortar) -> Result<Segments> {
    let of = |block: i32| -> Vec<u32> {
        (0..m.n_elems() as u32)
            .filter(|&e| m.subdomain[e as usize] == block)
            .collect()
    };
    let (secondary, primary) = (of(how.secondary), of(how.primary));
    let normals = normals(m, &how, &secondary)?;
    let beyond = neighbors(m, &primary);
    let mut around: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    for &e in &primary {
        for &n in m.elem(e as usize) {
            around.entry(n).or_default().push(e);
        }
    }
    let flat = how.averaged;
    // near-orthogonal faces do not face each other
    let least = if flat {
        0.0
    } else {
        how.angle.to_radians().sin()
    };
    let at = |e: u32, n: usize| m.nodes[m.elem(e as usize)[n] as usize];
    let mut out = Segments::default();
    let mut covered: BTreeMap<u32, f64> = BTreeMap::new();
    for &s in &secondary {
        let t = m.types[s as usize];
        let volume = crate::volume(m, s as usize);
        let mut planes = Vec::new();
        for part in parts(t)? {
            let nodes: Vec<Point> = part.iter().map(|&n| at(s, n)).collect();
            let mut normal = [0.0; 3];
            for &n in *part {
                let v = normals[&m.elem(s as usize)[n]];
                (0..3).for_each(|k| normal[k] += v[k]);
            }
            normal = unit(normal);
            if !flat {
                let own = normal_of(&nodes)?;
                let sign = if dot(own, normal) < 0.0 { -1.0 } else { 1.0 };
                normal = own.map(|v| sign * v);
            }
            planes.push(Plane::new(&nodes, normal)?);
        }
        let center = match t {
            ElemType::Tri6 => planes[1].center,
            ElemType::Quad8 => planes[4].center,
            ElemType::Quad9 => at(s, 8),
            _ => planes[0].center,
        };
        let mut near: Vec<(f64, u32)> = Vec::with_capacity(4);
        for &n in around.keys() {
            let d = sub(m.nodes[n as usize], center);
            let d = dot(d, d);
            let place = near.partition_point(|x| x.0 <= d);
            if place < 3 {
                near.insert(place, (d, n));
                near.truncate(3);
            }
        }
        let mut open: BTreeSet<u32> = (near.iter())
            .flat_map(|x| around[&x.1].iter().copied())
            .collect();
        let mut done: BTreeSet<u32> = BTreeSet::new();
        let (mut found, first) = (false, out.all.len());
        while let Some(p) = open.pop_first() {
            if !done.insert(p) {
                continue;
            }
            let mut overlaps = false;
            let tp = m.types[p as usize];
            for (k, part) in parts(tp)?.iter().enumerate() {
                let nodes: Vec<Point> = part.iter().map(|&n| at(p, n)).collect();
                let own = if flat { [0.0; 3] } else { normal_of(&nodes)? };
                for (j, plane) in planes.iter_mut().enumerate() {
                    if !flat && dot(own, plane.normal).abs() < least {
                        continue;
                    }
                    let mut poly: Vec<P2> = nodes.iter().map(|x| plane.flatten(*x)).collect();
                    let (a, b) = (sub(nodes[0], nodes[1]), sub(nodes[2], nodes[1]));
                    let mut order = part.to_vec();
                    if dot(cross(b, a), cross(plane.u, plane.v)) <= 0.0 {
                        poly.reverse();
                        order.reverse();
                    }
                    check(&poly, "primary")?;
                    let cut = plane.clip(&poly);
                    if cut.len() < 3 {
                        continue;
                    }
                    plane.left -= area(&cut) / area(&plane.poly);
                    let (cut, triangles) = plane.divide(cut, how.triangulation, how.again);
                    for tri in triangles {
                        let [a, b, c] = tri.map(|i| cut[i]);
                        if 0.5 * turn(a, b, c).abs() / volume < TOLERANCE {
                            continue;
                        }
                        overlaps = true;
                        let mut corners = None;
                        if how.by_corners {
                            let of = |t: ElemType, nodes: &[usize], poly: &[P2]| -> Result<_> {
                                let mut x = [[0.0; 3]; 3];
                                for (x, p) in x.iter_mut().zip([a, b, c]) {
                                    let at = inverse(poly, p).ok_or_else(|| Error::solve("Unable to recover the parent reference point of a 3D mortar overlap vertex. Reference interpolation does not fall back to normal projection."))?;
                                    *x = in_face(t, nodes, at);
                                }
                                Ok(x)
                            };
                            let own = parts(t)?[j];
                            corners = Some([of(t, own, &plane.poly)?, of(tp, &order, &poly)?]);
                        }
                        *covered.entry(s).or_default() += 0.5 * turn(a, b, c).abs();
                        out.all.push(Segment {
                            secondary: s,
                            primary: p,
                            xi: [[0.0; 2]; 2],
                            points: [a, b, c].map(|x| plane.lift(x)).to_vec(),
                            flat: Some(Flat {
                                part: [j as u8, k as u8],
                                corners,
                            }),
                        });
                    }
                }
            }
            if overlaps {
                if !std::mem::replace(&mut found, true) {
                    open.clear();
                }
                open.extend(beyond[&p].iter().filter(|x| !done.contains(x)));
            }
        }
        out.alone |= match flat {
            true => planes.iter().any(|p| p.left == 1.0),
            false => out.all.len() == first,
        };
    }
    // the segments lie on flat parts, whose area is not that of a curved face
    let whole = |e: u32| {
        let part = covered.get(&e).copied().unwrap_or(0.0);
        (part / crate::volume(m, e as usize) - 1.0).abs() <= 0.1
    };
    out.idle(m, &secondary, &covered, how.partial, whole);
    out.normals = normals;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    const HOW: Mortar = Mortar {
        primary: 20,
        secondary: 10,
        inward: false,
        partial: false,
        angle: 40.0,
        averaged: false,
        by_corners: false,
        triangulation: Triangulation::Centroid,
        again: false,
    };

    /// Two unit cubes on top of each other whose faces have `n` and `k` elements along each edge.
    fn pair(n: usize, k: usize) -> Mesh {
        let mut m = Mesh::new(3);
        for (z, n, block) in [(0.0, n, 10), (1.0, k, 20)] {
            let first = m.nodes.len();
            for l in 0..2 {
                for j in 0..=n {
                    for i in 0..=n {
                        let of = |i: usize| i as f64 / n as f64;
                        m.nodes.push([of(i), of(j), z + l as f64]);
                    }
                }
            }
            let at =
                |i: usize, j: usize, l: usize| (first + i + (n + 1) * (j + (n + 1) * l)) as u32;
            let mut faces = Vec::new();
            for j in 0..n {
                for i in 0..n {
                    let ring = |l: usize| {
                        [
                            at(i, j, l),
                            at(i + 1, j, l),
                            at(i + 1, j + 1, l),
                            at(i, j + 1, l),
                        ]
                    };
                    let parent = m.n_elems() as u32;
                    m.add_elem(ElemType::Hex8, &[ring(0), ring(1)].concat(), 0);
                    faces.push((parent, ring(usize::from(block == 10))));
                }
            }
            for (parent, nodes) in faces {
                let e = m.n_elems() as u32;
                m.add_elem(ElemType::Quad4, &nodes, block);
                m.parents.insert(e, parent);
            }
        }
        m
    }

    #[test]
    fn segments_cover_the_surface() {
        use Triangulation::*;
        for (n, k) in [(1, 1), (2, 3), (3, 2)] {
            let m = pair(n, k);
            for triangulation in [Centroid, Vertex, Delaunay] {
                for (again, by_corners) in [(false, false), (true, true)] {
                    let how = Mortar {
                        triangulation,
                        again,
                        by_corners,
                        ..HOW
                    };
                    let s = mortar_surfaces(&m, how).unwrap();
                    let mut sum = 0.0;
                    for x in &s.all {
                        let p = &x.points;
                        sum += 0.5 * norm(cross(sub(p[1], p[0]), sub(p[2], p[0])));
                        // both faces give the same place
                        let r = [0.2, 0.3];
                        let at = faces_at(&m, x, x.flat.as_ref().unwrap(), r).unwrap();
                        let place = |e: u32, r: Point| -> Point {
                            let mut out = [0.0; 3];
                            for (i, &n) in m.elem(e as usize).iter().enumerate() {
                                let w = geometric(ElemType::Quad4, i, r).0;
                                (0..3).for_each(|d| out[d] += w * m.nodes[n as usize][d]);
                            }
                            out
                        };
                        let gap = sub(place(x.secondary, at[0]), place(x.primary, at[1]));
                        assert!(norm(gap) < 1e-12);
                    }
                    assert!((sum - 1.0).abs() < 1e-12, "{n} {k}: {sum}");
                    assert!(s.idle_nodes.is_empty() && s.idle_elems.is_empty() && !s.alone);
                }
            }
        }
    }

    #[test]
    fn delaunay_exchanges_the_long_diagonal() {
        let p = [[0.0, 0.0], [1.0, -0.2], [2.0, 0.0], [1.0, 0.2]];
        let mut all = vec![[0, 1, 2], [0, 2, 3]];
        flip(&p, &mut all);
        assert!(all.iter().all(|t| t.contains(&1) && t.contains(&3)));
    }
}

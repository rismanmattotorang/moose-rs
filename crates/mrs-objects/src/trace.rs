// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.
//! Path of a line through the mesh, ported from `framework/src/utils/RayTracing.C` and
//! `framework/src/geometries/LineSegment.C`.

use crate::user::World;
use mrs_mesh::Point;

fn sub(a: &Point, b: &Point) -> Point {
    std::array::from_fn(|k| a[k] - b[k])
}
fn dot(a: &Point, b: &Point) -> f64 {
    (0..3).map(|k| a[k] * b[k]).sum()
}
fn cross(a: &Point, b: &Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn norm(a: &Point) -> f64 {
    dot(a, a).sqrt()
}
fn at(p: &Point, d: &Point, t: f64) -> Point {
    std::array::from_fn(|k| p[k] + t * d[k])
}

type Segment = (Point, Point);

fn contains(s: &Segment, p: &Point) -> bool {
    let d = sub(&s.1, &s.0);
    let t = dot(&sub(p, &s.0), &d) / dot(&d, &d);
    let gap = sub(&at(&s.0, &d, t), p);
    (0.0..=1.0).contains(&t) && gap.iter().map(|g| g.abs()).sum::<f64>() <= 1e-6
}

/// Intersection with the plane through three points.
fn with_plane(s: &Segment, q: [Point; 3]) -> Option<Point> {
    let d = sub(&s.1, &s.0);
    let l = norm(&d);
    let dir = d.map(|x| x / l);
    let n = cross(&sub(&q[1], &q[0]), &sub(&q[2], &q[0]));
    let n = n.map(|x| x / norm(&n));
    let (top, bottom) = (dot(&sub(&q[0], &s.0), &n), dot(&dir, &n));
    if bottom.abs() < 1e-10 {
        return (top.abs() < 1e-10).then_some(s.0);
    }
    let t = top / bottom;
    (t >= -1e-6 && t <= l + 1e-6).then(|| at(&s.0, &dir, t))
}

fn with_segment(s: &Segment, l: &Segment) -> Option<Point> {
    let (a, b, c) = (sub(&s.1, &s.0), sub(&l.1, &l.0), sub(&l.0, &s.0));
    let v = cross(&a, &b);
    if norm(&v) < 1e-10 {
        if norm(&cross(&c, &a)) >= 1e-10 {
            return None;
        }
        return if contains(s, &l.0) {
            Some(l.0)
        } else if contains(s, &l.1) {
            Some(l.1)
        } else if contains(l, &s.0) {
            Some(s.0)
        } else {
            contains(l, &s.1).then_some(s.1)
        };
    }
    if dot(&c, &v).abs() > 1e-10 {
        return None;
    }
    let u = dot(&cross(&c, &b), &v) / dot(&v, &v);
    let t = dot(&cross(&c, &a), &v) / dot(&v, &v);
    let inside = |x: f64| (0.0..=1.0).contains(&x);
    (inside(u) && inside(t)).then(|| at(&s.0, &a, u))
}

/// The side through which the segment leaves an element, preferring sides with a neighbour.
fn exit(
    w: &dyn World,
    next: &[Vec<Option<u32>>],
    e: usize,
    entry: Option<usize>,
    s: &Segment,
) -> Option<(usize, Point)> {
    let mesh = w.mesh();
    let t = mesh.types[e];
    let mut outer = None;
    for side in (0..t.n_sides()).filter(|&i| Some(i) != entry) {
        let nodes = mesh.side_nodes(e, side);
        let p = |i: usize| mesh.nodes[nodes[i] as usize];
        let hit = match t.dim() {
            3 => with_plane(s, [p(0), p(1), p(2)]),
            2 => with_segment(s, &(p(0), p(1))),
            _ => contains(s, &p(0)).then(|| p(0)),
        };
        let Some(hit) = hit else { continue };
        if t.dim() > 1 && !w.on_side(e, side, hit) {
            continue;
        }
        if next[e][side].is_some() {
            return Some((side, hit));
        }
        // upstream searches on, and falls back to the last outer side
        outer = Some((side, hit));
    }
    outer
}

/// Elements on the way from `from` to `to`, each with the point where the path leaves it.
pub(crate) fn along(w: &dyn World, from: Point, to: Point) -> Vec<(usize, Point)> {
    let Some(&first) = w.elements_at(from).first() else {
        return Vec::new();
    };
    let next = w.mesh().neighbors();
    let mut out: Vec<(usize, Point)> = Vec::new();
    let (mut e, mut entry) = (first, None);
    // a path cannot be longer than the number of elements unless it runs in circles
    while out.len() < w.mesh().n_elems() {
        let hit = exit(w, &next, e, entry, &(from, to));
        let onward = hit.and_then(|(s, p)| next[e][s].map(|n| (n as usize, p)));
        let Some((n, p)) = onward else {
            out.push((e, to));
            break;
        };
        out.push((e, p));
        entry = next[n].iter().position(|&x| x == Some(e as u32));
        e = n;
    }
    out
}

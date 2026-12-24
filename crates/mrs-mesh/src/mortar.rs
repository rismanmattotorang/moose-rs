// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! The common refinement of two lines that face each other (`AutomaticMortarGeneration`, in two
//! dimensions).
//!
//! The nodes of the secondary line are projected on the primary line along their mean normals, the
//! nodes of the primary line on the secondary line against the interpolated normals. Between two
//! neighbouring projections lies a segment that belongs to one element of either line.

use crate::{ElemType, Mesh, Point};
use mrs_core::{Error, Result};
use std::collections::{BTreeMap, BTreeSet};

const NEWTON: f64 = 1e-12;
const XI: f64 = 1e-6;
/// Upstream's `TOLERANCE`.
const TOLERANCE: f64 = 1e-6;
/// A projection that does not exist (`MortarSegmentInfo::invalid_xi`).
const NONE: f64 = f64::MAX;

/// Which lines to refine, and how.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Mortar {
    /// Blocks of the elements on the two lines.
    pub primary: i32,
    pub secondary: i32,
    /// The normals point into the body (`periodic`).
    pub inward: bool,
    /// An element of the secondary line counts if some of it has a partner
    /// (`correct_edge_dropping`).
    pub partial: bool,
    /// In degrees; lines that meet the normals under a smaller angle have no projection.
    pub angle: f64,
    /// Surfaces: the planes of their parts are orthogonal to the mean normals at the nodes, and
    /// not to their own (`mortar_3d_subpatch_plane`).
    pub averaged: bool,
    /// Surfaces: a place on a segment follows from the corners of the segment
    /// (`mortar_3d_qp_mapping`).
    pub by_corners: bool,
    /// Surfaces: how polygons are divided, and whether triangles are too.
    pub triangulation: Triangulation,
    pub again: bool,
}

/// How the common part of two faces is divided into triangles.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Triangulation {
    /// From a point in the middle.
    #[default]
    Centroid,
    /// From the first corner.
    Vertex,
    /// So that no corner lies in the circle of a triangle. The polygons are convex, so upstream's
    /// `ear_clipping` and `delaunay` have the same result, but for corners on one circle.
    Delaunay,
}

/// Where a triangle between two surfaces lies.
#[derive(Clone, Debug, PartialEq)]
pub struct Flat {
    /// Flat parts of the secondary and the primary face.
    pub part: [u8; 2],
    /// Its corners in the reference elements of the two faces.
    pub corners: Option<[[Point; 3]; 2]>,
}

/// A piece of an element of the secondary line, and the element it faces.
#[derive(Clone, Debug, PartialEq)]
pub struct Segment {
    pub secondary: u32,
    pub primary: u32,
    /// Its ends in the reference coordinates of the two elements.
    pub xi: [[f64; 2]; 2],
    /// Its ends, and its middle if the element has one.
    pub points: Vec<Point>,
    /// For a triangle.
    pub flat: Option<Flat>,
}

/// The segments between two lines.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Segments {
    /// In the order of the elements of the secondary line, and along each of them.
    pub all: Vec<Segment>,
    /// Mean outward normals at the nodes of the secondary line, as they were used: with
    /// `inward`, they point inwards.
    pub normals: BTreeMap<u32, Point>,
    /// Nodes and elements of the secondary line without a partner.
    pub idle_nodes: BTreeSet<u32>,
    pub idle_elems: BTreeSet<u32>,
    /// Some projection was so oblique that the segment there was not split.
    pub oblique: bool,
    /// Some face of the secondary surface has no partner.
    pub alone: bool,
}
impl Segments {
    /// Finds what has no partner, given the size of the part of each element that has one.
    pub fn idle(
        &mut self,
        m: &Mesh,
        elems: &[u32],
        covered: &BTreeMap<u32, f64>,
        partial: bool,
        whole: impl Fn(u32) -> bool,
    ) {
        let nodes = |e: &u32| m.elem(*e as usize).iter().copied();
        self.idle_elems = (elems.iter().copied())
            .filter(|e| !covered.contains_key(e) || !partial && !whole(*e))
            .collect();
        self.idle_nodes = if partial {
            // a node is idle if no element at it has a segment
            let active: BTreeSet<u32> = covered.keys().flat_map(nodes).collect();
            let all = elems.iter().flat_map(nodes);
            all.filter(|n| !active.contains(n)).collect()
        } else {
            self.idle_elems.iter().flat_map(nodes).collect()
        };
    }
}

fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|k| a[k] - b[k])
}
fn dot(a: Point, b: Point) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn norm(a: Point) -> f64 {
    dot(a, a).sqrt()
}
fn cross_z(a: Point, b: Point) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

/// Shape functions of a line and their derivatives.
fn shapes(n: usize, xi: f64) -> [(f64, f64); 3] {
    match n {
        3 => [
            (0.5 * xi * (xi - 1.0), xi - 0.5),
            (0.5 * xi * (xi + 1.0), xi + 0.5),
            ((1.0 - xi) * (1.0 + xi), -2.0 * xi),
        ],
        _ => [
            (0.5 * (1.0 - xi), -0.5),
            (0.5 * (1.0 + xi), 0.5),
            (0.0, 0.0),
        ],
    }
}

/// A combination of values at the nodes of a line, and its derivative.
fn along(values: &[Point], xi: f64) -> (Point, Point) {
    let (mut x, mut d) = ([0.0; 3], [0.0; 3]);
    for (v, (s, ds)) in values.iter().zip(shapes(values.len(), xi)) {
        for k in 0..3 {
            x[k] += s * v[k];
            d[k] += ds * v[k];
        }
    }
    (x, d)
}

/// Length of a piece of a line given by its nodes, by Gauss's rule of three points.
fn length(points: &[Point]) -> f64 {
    let g = 0.6_f64.sqrt();
    [(-g, 5.0 / 9.0), (0.0, 8.0 / 9.0), (g, 5.0 / 9.0)]
        .iter()
        .map(|&(x, w)| w * norm(along(points, x).1))
        .sum()
}

type Key = (u32, u32);

struct Lines<'a> {
    m: &'a Mesh,
    how: Mortar,
    /// Elements at each node of the two lines.
    primary: BTreeMap<u32, Vec<u32>>,
    secondary: BTreeMap<u32, Vec<u32>>,
    normals: BTreeMap<u32, Point>,
    /// Where a node of the secondary line lies on an element of the primary one, for each
    /// element at the node.
    down: BTreeMap<Key, (f64, u32)>,
    /// The same for nodes of the primary line; no element if there is none beyond the end.
    up: BTreeMap<Key, (f64, Option<u32>)>,
    failed: BTreeSet<u32>,
}

impl Mesh {
    /// The side of an element of higher dimension on which an element of a line or surface lies.
    pub fn side_of_parent(&self, e: u32) -> Option<(u32, u8)> {
        let mut own: Vec<u32> = self.elem(e as usize).to_vec();
        own.sort_unstable();
        let &p = self.parents.get(&e)?;
        (0..self.types[p as usize].n_sides()).find_map(|s| {
            let mut side = self.side_nodes(p as usize, s);
            side.sort_unstable();
            (side == own).then_some((p, s as u8))
        })
    }
}

impl<'a> Lines<'a> {
    fn new(m: &'a Mesh, how: Mortar) -> Result<Self> {
        let at_nodes = |block: i32| -> Result<BTreeMap<u32, Vec<u32>>> {
            let mut out: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
            for e in (0..m.n_elems()).filter(|&e| m.subdomain[e] == block) {
                if !matches!(m.types[e], ElemType::Edge2 | ElemType::Edge3) {
                    return Err(Error::input(format!(
                        "Block {block} of a mortar interface must consist of lines"
                    )));
                }
                for &n in m.elem(e) {
                    out.entry(n).or_default().push(e as u32);
                }
            }
            Ok(out)
        };
        let mut out = Self {
            m,
            how,
            primary: at_nodes(how.primary)?,
            secondary: at_nodes(how.secondary)?,
            normals: BTreeMap::new(),
            down: BTreeMap::new(),
            up: BTreeMap::new(),
            failed: BTreeSet::new(),
        };
        out.find_normals()?;
        Ok(out)
    }

    fn points(&self, e: u32) -> Vec<Point> {
        let nodes = self.m.elem(e as usize).iter();
        nodes.map(|&n| self.m.nodes[n as usize]).collect()
    }
    fn ends(&self, e: u32) -> [u32; 2] {
        let n = self.m.elem(e as usize);
        [n[0], n[1]]
    }
    fn elems(&self, block: i32) -> impl Iterator<Item = u32> + use<'a> {
        let m = self.m;
        (0..m.n_elems() as u32).filter(move |&e| m.subdomain[e as usize] == block)
    }

    /// `computeNodalGeometry`
    fn find_normals(&mut self) -> Result<()> {
        let sign = if self.how.inward { -1.0 } else { 1.0 };
        let mut sums: BTreeMap<u32, Point> = BTreeMap::new();
        for e in self.elems(self.how.secondary) {
            let Some(&parent) = self.m.parents.get(&e) else {
                return Err(Error::input(format!(
                    "No interior parent exists for element {e}. There may be a problem with your sideset set-up."
                )));
            };
            let x = self.points(e);
            let inside = self.m.centroid(parent as usize);
            // Simpson's rule has the same weight at both ends, and four times that in the middle
            let weights: &[f64] = match x.len() {
                3 => &[1.0 / 3.0, 1.0 / 3.0, 4.0 / 3.0],
                _ => &[1.0, 1.0],
            };
            for ((&n, xi), w) in self
                .m
                .elem(e as usize)
                .iter()
                .zip([-1.0, 1.0, 0.0])
                .zip(weights)
            {
                let (at, t) = along(&x, xi);
                // the size of the tangent is the measure
                let mut normal = [t[1], -t[0], 0.0];
                if dot(normal, sub(at, inside)) < 0.0 {
                    normal = normal.map(|v| -v);
                }
                let sum = sums.entry(n).or_default();
                (0..3).for_each(|k| sum[k] += sign * w * normal[k]);
            }
        }
        self.normals = sums
            .into_iter()
            .map(|(n, v)| {
                let size = norm(v);
                (n, if size > 0.0 { v.map(|x| x / size) } else { v })
            })
            .collect();
        Ok(())
    }

    /// Up to three nodes of a line that are closest to a point, the closest first.
    fn near(&self, at: Point, line: &BTreeMap<u32, Vec<u32>>) -> Vec<u32> {
        let mut best: Vec<(f64, u32)> = Vec::with_capacity(4);
        for &n in line.keys() {
            let d = sub(self.m.nodes[n as usize], at);
            let d = dot(d, d);
            let place = best.partition_point(|b| b.0 <= d);
            if place < 3 {
                best.insert(place, (d, n));
                best.truncate(3);
            }
        }
        best.into_iter().map(|b| b.1).collect()
    }

    /// Whether the line through an element is far enough from the direction of a normal.
    fn steep(&self, e: u32, normal: Point) -> bool {
        let x = self.points(e);
        let t = sub(x[0], x[1]);
        (dot(t, normal) / (norm(t) * norm(normal))).abs() < self.how.angle.to_radians().cos()
    }

    /// `projectSecondaryNodesSinglePair`
    fn project_secondary(&mut self) {
        for e in self.elems(self.how.secondary) {
            for n in self.ends(e) {
                let around = &self.secondary[&n];
                if around.iter().all(|&a| self.down.contains_key(&(n, a))) {
                    continue;
                }
                let (at, normal) = (self.m.nodes[n as usize], self.normals[&n]);
                let mut rejected = BTreeSet::new();
                let mut done = false;
                'search: for near in self.near(at, &self.primary) {
                    for c in self.primary[&near].clone() {
                        if rejected.contains(&c) {
                            continue;
                        }
                        let x = self.points(c);
                        let found = newton(|xi| {
                            let (p, d) = along(&x, xi);
                            (cross_z(sub(p, at), normal), cross_z(d, normal))
                        });
                        let hit =
                            found.filter(|xi| xi.abs() <= 1.0 + 5.0 * XI && self.steep(c, normal));
                        let Some(xi) = hit else {
                            rejected.insert(c);
                            continue;
                        };
                        if (xi.abs() - 1.0).abs() <= 5.0 * XI {
                            let other = self.ends(c)[usize::from(xi >= 0.0)];
                            if !self.align(n, other, normal) {
                                rejected.insert(c);
                                continue;
                            }
                        } else {
                            for a in self.secondary[&n].clone() {
                                self.down.entry((n, a)).or_insert((xi, c));
                            }
                        }
                        done = true;
                        break 'search;
                    }
                }
                if !done {
                    self.failed.insert(n);
                }
            }
        }
    }

    /// Pairs the elements at a node of either line that lie at the same place, by the side of the
    /// normal on which they lie (`processAlignedNodes`).
    fn align(&mut self, secondary: u32, primary: u32, normal: Point) -> bool {
        let side = |e: u32, n: u32| {
            let [a, b] = self.ends(e);
            let other = if a == n { b } else { a };
            cross_z(
                normal,
                sub(self.m.nodes[other as usize], self.m.nodes[n as usize]),
            )
        };
        let end = |e: u32, n: u32| if self.ends(e)[0] == n { -1.0 } else { 1.0 };
        let (here, there) = (&self.secondary[&secondary], &self.primary[&primary]);
        let mut mapped = vec![false; there.len()];
        let mut found = false;
        let (mut down, mut up) = (Vec::new(), Vec::new());
        for &s in here {
            for (k, &p) in there.iter().enumerate() {
                if side(s, secondary) * side(p, primary) <= 0.0 {
                    continue;
                }
                found = true;
                if std::mem::replace(&mut mapped[k], true) {
                    continue;
                }
                down.push(((secondary, s), (end(p, primary), p)));
                up.push(((primary, p), (end(s, secondary), Some(s))));
            }
        }
        if !found {
            return false;
        }
        if here.len() == 1 && there.len() == 2 {
            let rest = there.iter().zip(&mapped).filter(|(_, m)| !**m);
            up.extend(rest.map(|(&p, _)| ((primary, p), (1.0, None))));
        }
        for (k, v) in down {
            self.down.entry(k).or_insert(v);
        }
        for (k, v) in up {
            self.up.entry(k).or_insert(v);
        }
        true
    }

    /// `projectPrimaryNodesSinglePair`
    fn project_primary(&mut self) {
        let mut visited = BTreeSet::new();
        for e in self.elems(self.how.primary) {
            for n in self.ends(e) {
                let first = self.primary[&n][0];
                if !visited.insert(n) || self.up.contains_key(&(n, first)) {
                    continue;
                }
                let at = self.m.nodes[n as usize];
                let mut rejected = BTreeSet::new();
                'search: for near in self.near(at, &self.secondary) {
                    for c in self.secondary[&near].clone() {
                        if rejected.contains(&c) {
                            continue;
                        }
                        let x = self.points(c);
                        let normals = self.normals_of(c);
                        let found = newton(|xi| {
                            let ((p, d), (v, dv)) = (along(&x, xi), along(&normals, xi));
                            let u = sub(p, at);
                            (cross_z(u, v), cross_z(d, v) + cross_z(u, dv))
                        });
                        let hit = found.filter(|&xi| {
                            xi.abs() <= 1.0 + XI && self.steep(e, along(&normals, xi).0)
                        });
                        let Some(xi) = hit else {
                            rejected.insert(c);
                            continue;
                        };
                        if (xi.abs() - 1.0).abs() < XI {
                            // rare: the places are the same only within the tolerance of one side
                            let other = self.ends(c)[usize::from(xi >= 0.0)];
                            let again = self.failed.contains(&other);
                            if !again || !self.align(other, n, along(&normals, xi).0) {
                                rejected.insert(c);
                                continue;
                            }
                        } else {
                            self.up.entry((n, first)).or_insert((xi, Some(c)));
                        }
                        break 'search;
                    }
                }
            }
        }
    }

    fn normals_of(&self, e: u32) -> Vec<Point> {
        let nodes = self.m.elem(e as usize).iter();
        nodes.map(|n| self.normals[n]).collect()
    }

    /// `buildMortarSegmentMesh`
    fn segments(&self) -> Result<(Vec<Segment>, bool)> {
        struct Piece {
            xi1: [f64; 2],
            xi2: [f64; 2],
            primary: Option<u32>,
            points: Vec<Point>,
        }
        let mut pieces: BTreeMap<u32, Vec<Piece>> = BTreeMap::new();
        for e in self.elems(self.how.secondary) {
            let at = self.ends(e).map(|n| self.down.get(&(n, e)));
            let (a, b) = (at[0].map(|x| x.1), at[1].map(|x| x.1));
            pieces.entry(e).or_default().push(Piece {
                xi1: [-1.0, 1.0],
                xi2: at.map(|x| x.map_or(NONE, |x| x.0)),
                primary: a.filter(|_| a == b),
                points: self.points(e),
            });
        }
        let mut oblique = false;
        for (&(n, _), &(xi, secondary)) in &self.up {
            if (xi.abs() - 1.0).abs() < XI {
                continue;
            }
            let Some(e) = secondary else { continue };
            let x = along(&self.points(e), xi).0;
            let list = pieces.entry(e).or_default();
            let Some(k) = list.iter().position(|p| p.xi1[0] <= xi && xi <= p.xi1[1]) else {
                return Err(Error::solve(
                    "Unable to find appropriate mortar segment during linear search!",
                ));
            };
            if list[k].xi1.contains(&xi) {
                continue;
            }
            // which element of the primary line lies on which side
            let normal = along(&self.normals_of(e), xi).0;
            let normal = if self.how.inward {
                normal.map(|v| -v)
            } else {
                normal
            };
            let towards = |m: u32| cross_z(normal, sub(self.m.nodes[m as usize], x));
            let here = self.ends(e).map(towards);
            let around = &self.primary[&n];
            let there: Vec<f64> = around
                .iter()
                .map(|&p| {
                    let [a, b] = self.ends(p);
                    towards(if a == n { b } else { a })
                })
                .collect();
            let fits = match there[..] {
                [a] => [here[0] * a > 0.0, here[1] * a > 0.0],
                [a, b] => [
                    here[0] * a > 0.0 && here[1] * b > 0.0,
                    here[0] * b > 0.0 && here[1] * a > 0.0,
                ],
                _ => {
                    return Err(Error::input(format!(
                        "We must have either 1 or 2 primary side nodal neighbors, but we had {}",
                        there.len()
                    )));
                }
            };
            if fits == [true, true] {
                return Err(Error::solve(
                    "AutomaticMortarGeneration: Both orientations cannot simultaneously be valid.",
                ));
            }
            if fits == [false, false] {
                oblique = true;
                continue;
            }
            let mut beside = [Some(around[0]), around.get(1).copied()];
            if fits[1] {
                beside.swap(0, 1);
            }
            let ends = beside.map(|p| match p {
                Some(p) if self.ends(p)[0] == n => -1.0,
                Some(_) => 1.0,
                None => NONE,
            });
            let old = list.remove(k);
            // a point of the old piece, as upstream takes it
            let middle = |a: f64, b: f64| {
                let [from, to] = old.xi1;
                along(&old.points, ((a + b) - from - to) / (to - from)).0
            };
            let points = |a: Point, b: Point, mid: Point| match old.points.len() {
                3 => vec![a, b, mid],
                _ => vec![a, b],
            };
            let left = Piece {
                xi1: [old.xi1[0], xi],
                xi2: [old.xi2[0], ends[0]],
                primary: beside[0],
                points: points(old.points[0], x, middle(old.xi1[0], xi)),
            };
            let right = Piece {
                xi1: [xi, old.xi1[1]],
                xi2: [ends[1], old.xi2[1]],
                primary: beside[1],
                points: points(x, old.points[1], middle(xi, old.xi1[1])),
            };
            list.splice(k..k, [left, right]);
        }
        let mut all = Vec::new();
        for (e, list) in pieces {
            for p in list {
                let Some(primary) = p.primary else { continue };
                if p.xi2.iter().all(|x| x.abs() <= 1.0 + TOLERANCE) {
                    all.push(Segment {
                        secondary: e,
                        primary,
                        xi: [p.xi1, p.xi2],
                        points: p.points,
                        flat: None,
                    });
                }
            }
        }
        Ok((all, oblique))
    }
}

/// Newton's method from the middle of an element; `None` if it does not converge.
fn newton(f: impl Fn(f64) -> (f64, f64)) -> Option<f64> {
    let mut xi = 0.0;
    for _ in 0..10 {
        let (v, d) = f(xi);
        if v.abs() < NEWTON {
            return Some(xi);
        }
        if d == 0.0 {
            return None;
        }
        xi -= v / d;
    }
    None
}

/// Builds the segments between two lines.
pub fn mortar(m: &Mesh, how: Mortar) -> Result<Segments> {
    let mut lines = Lines::new(m, how)?;
    if lines.primary.is_empty() || lines.secondary.is_empty() {
        return Ok(Segments::default());
    }
    lines.project_secondary();
    lines.project_primary();
    let (all, oblique) = lines.segments()?;
    let mut covered: BTreeMap<u32, f64> = BTreeMap::new();
    for s in &all {
        *covered.entry(s.secondary).or_default() += length(&s.points);
    }
    let elems: Vec<u32> = lines.elems(how.secondary).collect();
    let whole = |e: u32| {
        let part = covered.get(&e).copied().unwrap_or(0.0);
        (part / length(&lines.points(e)) - 1.0).abs() <= TOLERANCE
    };
    let mut out = Segments {
        all,
        oblique,
        ..Segments::default()
    };
    out.idle(m, &elems, &covered, how.partial, whole);
    out.normals = lines.normals;
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Two unit squares side by side with `n` and `k` elements on the lines that face each other,
    /// the second one shifted up; the lines are blocks 10 (left, secondary) and 20.
    fn pair(n: usize, k: usize, shift: f64) -> Mesh {
        let mut m = Mesh::new(2);
        for (x0, count, dy, block) in [(0.0, n, 0.0, 10), (1.0, k, shift, 20)] {
            let first = m.nodes.len() as u32;
            for j in 0..=count {
                for i in 0..2 {
                    m.nodes
                        .push([x0 + i as f64, dy + j as f64 / count as f64, 0.0]);
                }
            }
            let mut lines = Vec::new();
            for j in 0..count as u32 {
                let a = first + 2 * j;
                let at = m.n_elems() as u32;
                m.add_elem(ElemType::Quad4, &[a, a + 1, a + 3, a + 2], 0);
                lines.push(match block {
                    10 => (at, [a + 1, a + 3]),
                    _ => (at, [a + 2, a]),
                });
            }
            for (parent, nodes) in lines {
                let at = m.n_elems() as u32;
                m.add_elem(ElemType::Edge2, &nodes, block);
                m.parents.insert(at, parent);
            }
        }
        m
    }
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

    fn check(m: &Mesh, s: &Segments) {
        for g in &s.all {
            for end in 0..2 {
                let at = |k: usize, e: u32| {
                    let x: Vec<Point> = (m.elem(e as usize).iter())
                        .map(|&n| m.nodes[n as usize])
                        .collect();
                    along(&x, g.xi[k][end]).0
                };
                let (a, b) = (at(0, g.secondary), at(1, g.primary));
                assert!(norm(sub(a, b)) < 1e-9, "{a:?} {b:?}");
                assert!(norm(sub(a, g.points[end])) < 1e-9);
            }
        }
    }

    #[test]
    fn lines_with_different_nodes_are_split_at_the_nodes_of_both() {
        let m = pair(3, 4, 0.0);
        let s = mortar(&m, HOW).unwrap();
        // 3 + 4 elements share the two ends only
        assert_eq!(s.all.len(), 6);
        check(&m, &s);
        let total: f64 = s.all.iter().map(|g| length(&g.points)).sum();
        assert!((total - 1.0).abs() < 1e-12);
        assert!(s.idle_nodes.is_empty() && s.idle_elems.is_empty());
        assert!(s.normals.values().all(|n| (n[0] - 1.0).abs() < 1e-12));
    }

    #[test]
    fn equal_lines_have_one_segment_for_each_element() {
        let m = pair(5, 5, 0.0);
        let s = mortar(&m, HOW).unwrap();
        assert_eq!(s.all.len(), 5);
        check(&m, &s);
        assert!(s.all.iter().all(|g| g.xi[0] == [-1.0, 1.0]));
    }

    #[test]
    fn elements_without_a_whole_partner_are_idle_unless_parts_count() {
        let m = pair(4, 4, 0.375);
        let s = mortar(&m, HOW).unwrap();
        check(&m, &s);
        assert_eq!(s.idle_elems.len(), 2);
        assert_eq!(s.idle_nodes.len(), 3);
        let s = mortar(
            &m,
            Mortar {
                partial: true,
                ..HOW
            },
        )
        .unwrap();
        assert_eq!(s.idle_elems.len(), 1);
        assert_eq!(s.idle_nodes.len(), 1);
    }

    #[test]
    fn the_side_of_the_parent_is_found() {
        let m = pair(1, 1, 0.0);
        assert_eq!(m.side_of_parent(1), Some((0, 1)));
        assert_eq!(m.side_of_parent(3), Some((2, 3)));
        assert_eq!(m.side_of_parent(0), None);
    }
}

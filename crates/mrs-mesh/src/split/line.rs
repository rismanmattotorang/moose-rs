// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Cuts of plane meshes along a straight line, after `MooseMeshXYCuttingUtils`.

use super::{Splitter, TOLERANCE, cross, dot, sub};
use crate::ElemType::{self, *};
use crate::{Mesh, Point, delete_elements, next_boundary_id, renumber_boundary};
use mrs_core::{Error, Result};
use std::collections::{BTreeMap, BTreeSet, HashMap};

/// The tolerance of libMesh, for the side of the line that a point is on.
const NEAR: f64 = 1e-6;

/// A cut of a plane mesh: the part with `a x + b y + c > 0` goes away.
pub struct LineCut<'a> {
    pub line: [f64; 3],
    /// Boundary of the sides at the cut.
    pub face: i32,
    /// Quadrilaterals that become triangles go to the block this much above theirs.
    pub shift: i32,
    /// What the names of these blocks end with.
    pub suffix: &'a str,
}

impl LineCut<'_> {
    fn value(&self, p: Point) -> f64 {
        p[0] * self.line[0] + p[1] * self.line[1] + self.line[2]
    }
    fn on(&self, p: Point) -> bool {
        self.value(p).abs() <= NEAR
    }
    fn outside(&self, p: Point) -> bool {
        self.value(p) >= NEAR
    }
    /// Where the line through two points meets the cut (`twoPointandLineIntersection`).
    fn between(&self, p: Point, q: Point) -> Point {
        let [a, b, c] = self.line;
        let (d, e) = (q[1] - p[1], p[0] - q[0]);
        let f = q[0] * p[1] - p[0] * q[1];
        [
            (b * f - e * c) / (a * e - d * b),
            (c * d - f * a) / (a * e - d * b),
            0.0,
        ]
    }
    /// The point of the cut that is nearest to a point.
    fn foot(&self, p: Point) -> Point {
        let [a, b, c] = self.line;
        let l = a * a + b * b;
        [
            (b * (b * p[0] - a * p[1]) - a * c) / l,
            (a * (-b * p[0] + a * p[1]) - b * c) / l,
            p[2],
        ]
    }

    /// Names the blocks of the new triangles.
    fn name(&self, m: &mut Mesh, blocks: &BTreeSet<i32>) -> Result<()> {
        for &b in blocks {
            let old = m.block_names.get(&b).cloned();
            let new = format!("{}_{}", old.unwrap_or_else(|| b.to_string()), self.suffix);
            if m.block_names.values().any(|n| *n == new) {
                return Err(Error::input(
                    "The new subdomain name already exists in the mesh.",
                ));
            }
            m.block_names.insert(b + self.shift, new);
        }
        Ok(())
    }
}

fn length(a: Point) -> f64 {
    dot(a, a).sqrt()
}

fn flat(m: &Mesh, function: &str) -> Result<()> {
    if m.nodes.iter().all(|p| p[2].abs() <= TOLERANCE) {
        return Ok(());
    }
    Err(Error::input(format!(
        "MooseMeshXYCuttingUtils::{function}() only works for 2D meshes in XY plane."
    )))
}

fn middle(m: &Mesh, e: usize) -> Point {
    m.centroid(e)
}

/// Cuts the elements that the line crosses into triangles (`lineRemoverCutElem`). With `improve`
/// thin triangles at the cut are joined.
pub fn cut_by_line(m: &Mesh, by: &LineCut, improve: bool) -> Result<Mesh> {
    flat(m, "lineRemoverCutElemTri")?;
    let face = next_boundary_id(m);
    let mut out = triangles(&halves(m, by)?, by, face)?;
    if improve {
        if !out.side_sets.contains_key(&face) {
            return Err(Error::input(
                "MooseMeshXYCuttingUtils::boundaryTriElemImprover(): The boundary_to_improve provided does not exist in the given mesh.",
            ));
        }
        out = joined(&out, face)?;
    }
    renumber_boundary(&mut out, face, by.face);
    Ok(out)
}

/// Splits the quadrilaterals that the line crosses (`quadToTriOnLine`).
fn halves(m: &Mesh, by: &LineCut) -> Result<Mesh> {
    let mut x = Splitter::new(m, &middle);
    let mut blocks = BTreeSet::new();
    for e in 0..m.n_elems() {
        let t = m.types[e];
        if t.n_vertices() != 4 {
            continue;
        }
        let v = m.elem(e).to_vec();
        let p: [Point; 4] = std::array::from_fn(|k| m.nodes[v[k] as usize]);
        let off = p.iter().filter(|p| !by.on(**p)).count();
        let out = p.iter().filter(|p| by.outside(**p)).count();
        if out == 0 || out == off {
            continue;
        }
        // the diagonal that leads to triangles of similar size
        let area = |a: usize, b: usize, c: usize| length(cross(sub(p[b], p[a]), sub(p[c], p[a])));
        let first = (area(0, 1, 3) - area(2, 1, 3)).abs() > (area(1, 0, 2) - area(3, 0, 2)).abs();
        // corners, and the side of the quadrilateral that each side lies on
        let parts: [([usize; 3], [Option<usize>; 3]); 2] = if first {
            [
                ([0, 1, 2], [Some(0), Some(1), None]),
                ([0, 2, 3], [None, Some(2), Some(3)]),
            ]
        } else {
            [
                ([0, 1, 3], [Some(0), None, Some(3)]),
                ([1, 2, 3], [Some(1), Some(2), None]),
            ]
        };
        for (corners, sides) in parts {
            let block = m.subdomain[e] + by.shift;
            let new = x.add(Tri3, &corners.map(|c| v[c]), e, block);
            for (s, of) in sides.into_iter().enumerate() {
                if let Some(of) = of {
                    x.copy_sides(new, s, e, of);
                }
            }
        }
        x.gone[e] = true;
        blocks.insert(m.subdomain[e]);
    }
    by.name(&mut x.mesh, &blocks)?;
    Ok(x.finish())
}

/// Cuts triangles at the line and removes what is behind it (`lineRemoverCutElemTri`).
fn triangles(m: &Mesh, by: &LineCut, face: i32) -> Result<Mesh> {
    let remove = m.subdomain.iter().max().map_or(0, |b| b + 1);
    let mut x = Splitter::new(m, &middle);
    // the node at the line of a pair (outside, inside), and whether it is new
    let mut at: HashMap<(u32, u32), (u32, bool)> = HashMap::new();
    for e in 0..m.n_elems() {
        let t = m.types[e];
        let v = m.elem(e)[..t.n_vertices()].to_vec();
        let p = |n: u32| m.nodes[n as usize];
        let off = v.iter().filter(|&&n| !by.on(p(n))).count();
        let out: Vec<bool> = v.iter().map(|&n| by.outside(p(n))).collect();
        let count = out.iter().filter(|o| **o).count();
        if count == off {
            x.mesh.subdomain[e] = remove;
            continue;
        }
        if count == 0 {
            continue;
        }
        if t != Tri3 {
            return Err(Error::input(
                "The element across the cutting line is not TRI3, which is not supported.",
            ));
        }
        let mut pairs = Vec::new();
        for i in 0..3 {
            let j = (i + 1) % 3;
            match (out[i], out[j]) {
                (true, false) => pairs.push((v[i], v[j])),
                (false, true) => pairs.push((v[j], v[i])),
                _ => {}
            }
        }
        let mut found = [(0, false); 2];
        for (f, &(a, b)) in found.iter_mut().zip(&pairs) {
            *f = match at.get(&(a, b)) {
                Some(n) => *n,
                None => {
                    let q = by.between(p(a), p(b));
                    let n = if length(sub(q, p(a))) < NEAR {
                        (a, false)
                    } else if length(sub(q, p(b))) < NEAR {
                        (b, false)
                    } else {
                        (x.node(q), true)
                    };
                    at.insert((a, b), n);
                    n
                }
            };
        }
        let block = m.subdomain[e];
        let place = |n: u32| v.iter().position(|k| *k == n);
        match found {
            [(a, true), (b, true)] => {
                let single = pairs[0].0 == pairs[1].0;
                let shared = if single { pairs[0].0 } else { pairs[0].1 };
                let s = place(shared).unwrap_or(0);
                let (one, two) = if single {
                    (remove, block)
                } else {
                    (block, remove)
                };
                let [n0, n1, n2] = [0, 1, 2].map(|k| v[(s + k) % 3]);
                let q = x.mesh.nodes[a as usize];
                let near = length(cross(sub(q, p(n0)), sub(p(n1), p(n0)))) <= TOLERANCE;
                let (m1, m2) = if near { (a, b) } else { (b, a) };
                let sides = [0, 1, 2].map(|k| (s + k) % 3);
                let new = x.add(Tri3, &[n0, m1, m2], e, one);
                x.copy_sides(new, 0, e, sides[0]);
                x.copy_sides(new, 2, e, sides[2]);
                let new = x.add(Tri3, &[n1, m2, m1], e, two);
                x.copy_sides(new, 2, e, sides[0]);
                let new = x.add(Tri3, &[n2, m2, n1], e, two);
                x.copy_sides(new, 2, e, sides[1]);
                x.copy_sides(new, 0, e, sides[2]);
                x.gone[e] = true;
            }
            [(_, false), (_, false)] => {
                if by.outside(m.centroid(e)) {
                    x.mesh.subdomain[e] = remove;
                }
            }
            [(a, old), (b, _)] => {
                // one node of the triangle is at the line, the other node divides its far side
                let (node, new, pair) = if old {
                    (b, a, pairs[0])
                } else {
                    (a, b, pairs[1])
                };
                let s = place(node).unwrap_or(0);
                let [n0, n1, n2] = [0, 1, 2].map(|k| v[(s + k) % 3]);
                let (one, two) = if n1 == pair.0 {
                    (remove, block)
                } else {
                    (block, remove)
                };
                let sides = [0, 1, 2].map(|k| (s + k) % 3);
                let first = x.add(Tri3, &[n0, n1, new], e, one);
                x.copy_sides(first, 0, e, sides[0]);
                x.copy_sides(first, 1, e, sides[1]);
                let second = x.add(Tri3, &[n0, new, n2], e, two);
                x.copy_sides(second, 1, e, sides[1]);
                x.copy_sides(second, 2, e, sides[2]);
                x.gone[e] = true;
            }
        }
    }
    let all = x.finish();
    let gone: Vec<bool> = all.subdomain.iter().map(|b| *b == remove).collect();
    let mut out = delete_elements(&all, &gone, Some((face, "")));
    out.boundary_names.remove(&face);
    Ok(out)
}

/// Replaces the triangles between a node and the boundary by one, two or three of better shape
/// (`boundaryTriElemImprover`).
fn joined(m: &Mesh, face: i32) -> Result<Mesh> {
    let mut x = Splitter::new(m, &middle);
    // for every node off the boundary the triangles at the boundary, with the boundary side
    let mut fans: BTreeMap<u32, Vec<(usize, usize)>> = BTreeMap::new();
    for &(e, s) in m.side_sets.get(&face).into_iter().flatten() {
        let (e, s) = (e as usize, s as usize);
        if m.types[e] == Tri3 {
            fans.entry(m.elem(e)[(s + 2) % 3]).or_default().push((e, s));
        }
    }
    for (tip, mut fan) in fans {
        let ends = |&(e, s): &(usize, usize)| (m.elem(e)[s], m.elem(e)[(s + 1) % 3]);
        let first = fan
            .iter()
            .position(|t| !fan.iter().any(|o| ends(o).1 == ends(t).0))
            .unwrap_or(0);
        let mut chain = vec![fan.swap_remove(first)];
        while let Some(last) = chain.last().map(|t| ends(t).1).filter(|_| !fan.is_empty()) {
            let next = fan.iter().position(|t| ends(t).0 == last).ok_or_else(|| {
                Error::input("The node list provided has more than one segments.")
            })?;
            chain.push(fan.swap_remove(next));
        }
        // triangles are joined only within a block and within equal extra numbers
        let same = |a: &(usize, usize), b: &(usize, usize)| {
            let equal = |(_, v): &(String, Vec<u64>)| v[a.0] == v[b.0];
            m.subdomain[a.0] == m.subdomain[b.0] && m.integers.iter().all(equal)
        };
        for part in chain.chunk_by(same) {
            let (Some(&(e0, s0)), Some(&(e1, s1))) = (part.first(), part.last()) else {
                continue;
            };
            let (from, to) = (ends(&(e0, s0)).0, ends(&(e1, s1)).1);
            let [p0, p1, p2] = [tip, from, to].map(|n| m.nodes[n as usize]);
            let (v1, v2) = (sub(p1, p0), sub(p2, p0));
            let angle = (dot(v1, v2) / length(v1) / length(v2)).acos().to_degrees();
            let count = match angle {
                a if a < 90.0 => 1,
                a if a < 135.0 => 2,
                _ => 3,
            };
            if count == 1 && part.len() == 1 {
                continue;
            }
            let mut row = vec![from];
            for k in 1..count {
                let (a, b) = ((count - k) as f64, k as f64);
                let q = std::array::from_fn(|i| (p1[i] * a + p2[i] * b) / count as f64);
                row.push(x.node(q));
            }
            row.push(to);
            for (k, w) in row.windows(2).enumerate() {
                let new = x.add(Tri3, &[tip, w[0], w[1]], e0, m.subdomain[e0]);
                x.bound(new, 1, face);
                if k == 0 {
                    x.copy_sides(new, 0, e0, (s0 + 2) % 3);
                }
                if k + 1 == count {
                    x.copy_sides(new, 2, e1, (s1 + 1) % 3);
                }
            }
            part.iter().for_each(|(e, _)| x.gone[*e] = true);
        }
    }
    Ok(x.finish())
}

/// Moves the nodes next to the line onto it (`lineRemoverMoveNode`, `quasiTriElementsFixer`).
/// Nodes of the `external` boundary and of the boundaries `keep` move along these.
pub fn move_to_line(m: &Mesh, by: &LineCut, external: i32, keep: &[i32]) -> Result<Mesh> {
    flat(m, "lineRemoverMoveNode")?;
    let face = next_boundary_id(m);
    let near = m.neighbors();
    let mut gone = vec![false; m.n_elems()];
    let mut crossed = vec![false; m.n_elems()];
    for e in 0..m.n_elems() {
        let v = &m.elem(e)[..m.types[e].n_vertices()];
        gone[e] = v.iter().all(|&n| by.outside(m.nodes[n as usize]));
        crossed[e] = !gone[e] && by.outside(m.centroid(e));
    }
    for e in (0..m.n_elems()).filter(|&e| crossed[e]) {
        let stays = |o: usize| !gone[o] && !crossed[o] && m.subdomain[o] != m.subdomain[e];
        // an element at another block that stays keeps the shape of that block
        if !near[e].iter().flatten().any(|&o| stays(o as usize)) {
            gone[e] = true;
        }
    }
    let mut out = m.clone();
    let mut nodes = BTreeSet::new();
    let mut cut = Vec::new();
    for e in (0..m.n_elems()).filter(|&e| !gone[e]) {
        for (s, o) in near[e].iter().enumerate() {
            if o.is_some_and(|o| gone[o as usize]) {
                nodes.extend(&m.side_nodes(e, s)[..2]);
                cut.push((e as u32, s as u8));
            }
        }
    }
    let mut to: HashMap<u32, Point> = HashMap::new();
    for id in std::iter::once(&external).chain(keep) {
        for &(e, s) in m.side_sets.get(id).into_iter().flatten() {
            let v = m.side_nodes(e as usize, s as usize);
            let (a, b) = (v[0], v[1]);
            let (p, q) = (m.nodes[a as usize], m.nodes[b as usize]);
            let crosses = by.outside(p) != by.outside(q);
            match (nodes.contains(&a), nodes.contains(&b)) {
                // the side becomes a part of the cut
                (true, true) => {
                    if let Some(set) = out.side_sets.get_mut(id) {
                        set.retain(|t| *t != (e, s));
                    }
                }
                (true, false) if crosses => {
                    to.insert(a, by.between(p, q));
                }
                (false, true) if crosses => {
                    to.insert(b, by.between(p, q));
                }
                _ => {}
            }
        }
    }
    for n in nodes {
        let p = out.nodes[n as usize];
        out.nodes[n as usize] = to.get(&n).copied().unwrap_or_else(|| by.foot(p));
    }
    out.side_sets.insert(face, cut);
    let out = delete_elements(&out, &gone, None);
    let mut out = without_flat(&out, face, external);
    out = corners(&out, by)?;
    // the nodes of the boundaries follow from the sides
    out.node_sets.clear();
    for (id, name) in &m.boundary_names {
        if out.side_sets.contains_key(id) {
            out.boundary_names.entry(*id).or_insert(name.clone());
        }
    }
    renumber_boundary(&mut out, face, by.face);
    Ok(out)
}

fn corner_points(m: &Mesh, e: usize) -> Vec<Point> {
    let v = &m.elem(e)[..m.types[e].n_vertices()];
    v.iter().map(|&n| m.nodes[n as usize]).collect()
}

/// Removes elements without area; their neighbours get their boundaries.
fn without_flat(m: &Mesh, face: i32, external: i32) -> Mesh {
    let empty: Vec<bool> = (0..m.n_elems())
        .map(|e| {
            let p = corner_points(m, e);
            let next = p.iter().cycle().skip(1);
            let twice: f64 = p
                .iter()
                .zip(next)
                .map(|(a, b)| a[0] * b[1] - b[0] * a[1])
                .sum();
            twice.abs() / 2.0 <= TOLERANCE
        })
        .collect();
    let mut out = m.clone();
    let near = m.neighbors();
    for e in (0..m.n_elems()).filter(|&e| empty[e]) {
        for o in near[e].iter().flatten() {
            let back = near[*o as usize].iter().position(|n| *n == Some(e as u32));
            for id in [external, face] {
                let set = out.side_sets.entry(id).or_default();
                set.extend(back.map(|s| (*o, s as u8)).filter(|s| !set.contains(s)));
            }
        }
    }
    delete_elements(&out, &empty, None)
}

/// Turns quadrilaterals with three corners in a row, or with two at one place, into triangles.
fn corners(m: &Mesh, by: &LineCut) -> Result<Mesh> {
    let near = m.neighbors();
    let mut x = Splitter::new(m, &middle);
    let mut blocks = BTreeSet::new();
    for e in (0..m.n_elems()).filter(|&e| m.types[e] == ElemType::Quad4) {
        let p = corner_points(m, e);
        let angle = |i: usize| {
            let (a, b) = (sub(p[(i + 3) % 4], p[i]), sub(p[(i + 1) % 4], p[i]));
            (dot(a, b) / length(a) / length(b)).clamp(-1.0, 1.0).acos()
        };
        let far = |i: usize| length(sub(p[(i + 1) % 4], p[i]));
        let straight = (0..4)
            .rev()
            .find(|&i| (angle(i) - std::f64::consts::PI).abs() <= 1e-3);
        let double = (0..4).find(|&i| far(i) <= TOLERANCE);
        let Some(i) = straight.or(double) else {
            continue;
        };
        if straight.is_some() && (near[e][i].is_some() || near[e][(i + 3) % 4].is_some()) {
            return Err(Error::input(
                "The input mesh has degenerate quad element before trimming.",
            ));
        }
        let v = [1, 2, 3].map(|k| m.elem(e)[(i + k) % 4]);
        let new = x.add(Tri3, &v, e, m.subdomain[e] + by.shift);
        for (s, of) in [(2, i), (2, i + 3), (0, i + 1), (1, i + 2)] {
            x.copy_sides(new, s, e, of % 4);
        }
        x.gone[e] = true;
        blocks.insert(m.subdomain[e]);
    }
    by.name(&mut x.mesh, &blocks)?;
    Ok(x.finish())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Box3, generate};

    fn area(m: &Mesh) -> f64 {
        let twice = |p: Vec<Point>| -> f64 {
            let next = p.iter().cycle().skip(1);
            p.iter()
                .zip(next)
                .map(|(a, b)| a[0] * b[1] - b[0] * a[1])
                .sum()
        };
        // negative parts would show as a wrong sum
        (0..m.n_elems())
            .map(|e| twice(corner_points(m, e)) / 2.0)
            .sum()
    }

    /// Both ways to cut leave the part of the square below the line, with the new boundary on it.
    #[test]
    fn cuts_leave_the_part_below_the_line() {
        let b = Box3 {
            dim: 2,
            n: [5, 4, 1],
            min: [0.0; 3],
            max: [1.0; 3],
            bias: [1.0; 3],
        };
        for t in [Quad4, Tri3] {
            let mut m = generate(&b, t).unwrap();
            let all: Vec<_> = m.side_sets.values().flatten().copied().collect();
            m.side_sets.insert(100, all);
            // y < 0.35 + 0.4 x
            let by = LineCut {
                line: [-0.4, 1.0, -0.35],
                face: 20,
                shift: 5,
                suffix: "tri",
            };
            let cuts = [
                cut_by_line(&m, &by, false),
                cut_by_line(&m, &by, true),
                move_to_line(&m, &by, 100, &[]),
            ];
            for (k, out) in cuts.into_iter().enumerate() {
                let out = out.unwrap();
                assert!(
                    (area(&out) - 0.55).abs() < 1e-12,
                    "{t:?} {k}: {}",
                    area(&out)
                );
                let cut = &out.side_sets[&20];
                assert!(!cut.is_empty());
                for &(e, s) in cut {
                    assert!(by.on(out.side_centroid(e as usize, s as usize)));
                }
            }
        }
    }
}

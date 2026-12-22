// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Choice of element sides for new side sets, as in MOOSE's `SideSetsGeneratorBase`.

use crate::{Mesh, Point};
use std::collections::BTreeSet;

/// Neighbours of every side, from [`Mesh::neighbors`].
pub type Neighbors = [Vec<Option<u32>>];

/// Conditions on a side; an absent one always holds.
#[derive(Clone, Debug, Default)]
pub struct SideFilter {
    pub boundaries: Option<Vec<i32>>,
    pub not_boundaries: Option<Vec<i32>>,
    pub blocks: Option<Vec<i32>>,
    /// Blocks of the neighbour, which must exist.
    pub neighbors: Option<Vec<i32>>,
    pub only_external: bool,
    /// Unit vector and the largest deviation of its product with the side's normal from one.
    pub normal: Option<(Point, f64)>,
}

impl SideFilter {
    fn inside(&self, m: &Mesh, e: usize) -> bool {
        (self.blocks.as_ref()).is_none_or(|b| b.contains(&m.subdomain[e]))
    }

    /// Sides that meet the conditions, by element and side.
    pub fn sides(&self, m: &Mesh, nb: &Neighbors) -> Vec<(u32, u8)> {
        let test = self.on_boundaries(m);
        let mut out = Vec::new();
        for e in (0..m.n_elems()).filter(|&e| self.inside(m, e)) {
            for s in 0..m.types[e].n_sides() {
                let near = self.normal.is_none_or(|n| aligned(m, e, s, n));
                if near && test(e, s, nb) {
                    out.push((e as u32, s as u8));
                }
            }
        }
        out
    }

    /// The conditions besides those on the block and the normal.
    fn on_boundaries<'a>(&'a self, m: &'a Mesh) -> impl Fn(usize, usize, &Neighbors) -> bool + 'a {
        let members = |ids: &Option<Vec<i32>>| {
            ids.as_ref().map(|ids| -> BTreeSet<(u32, u8)> {
                (ids.iter().filter_map(|i| m.side_sets.get(i)).flatten())
                    .copied()
                    .collect()
            })
        };
        let (within, without) = (members(&self.boundaries), members(&self.not_boundaries));
        move |e, s, nb| {
            let side = (e as u32, s as u8);
            let other = nb[e][s];
            !(self.only_external && other.is_some())
                && within.as_ref().is_none_or(|w| w.contains(&side))
                && !without.as_ref().is_some_and(|w| w.contains(&side))
                && (self.neighbors.as_ref())
                    .is_none_or(|b| other.is_some_and(|o| b.contains(&m.subdomain[o as usize])))
        }
    }

    /// Sides reached from element `start` through neighbours, along sides whose normal is close
    /// to `normal`. Unless `fixed`, the normal follows the sides around a curve. `seen` holds the
    /// elements visited before.
    pub fn flood(
        &self,
        m: &Mesh,
        nb: &Neighbors,
        start: u32,
        (normal, tol): (Point, f64),
        fixed: bool,
        seen: &mut BTreeSet<u32>,
    ) -> Vec<(u32, u8)> {
        struct Visit {
            e: u32,
            normal: Point,
            side: usize,
            /// Normal to carry on, and the next neighbour to visit with it.
            onward: Option<(Point, usize)>,
        }
        let test = self.on_boundaries(m);
        let mut out = Vec::new();
        let mut enter = |e: u32| self.inside(m, e as usize) && seen.insert(e);
        let visit = |e, normal| Visit {
            e,
            normal,
            side: 0,
            onward: None,
        };
        let mut stack = Vec::new();
        if enter(start) {
            stack.push(visit(start, normal));
        }
        while let Some(v) = stack.last_mut() {
            let e = v.e as usize;
            if let Some((n, k)) = &mut v.onward {
                let n = *n;
                match nb[e].get(*k) {
                    Some(other) => {
                        *k += 1;
                        if let Some(o) = other.filter(|&o| enter(o)) {
                            stack.push(visit(o, n));
                        }
                    }
                    None => v.onward = None,
                }
                continue;
            }
            if v.side == nb[e].len() {
                stack.pop();
                continue;
            }
            let s = v.side;
            v.side += 1;
            if test(e, s, nb) && aligned(m, e, s, (v.normal, tol)) {
                out.push((v.e, s as u8));
                let n = if fixed {
                    v.normal
                } else {
                    outward_normal(m, e, s)
                };
                v.onward = Some((n, 0));
            }
        }
        out
    }
}

/// Whether the outward normal of a side is close to a unit vector.
fn aligned(m: &Mesh, e: usize, s: usize, (n, tol): (Point, f64)) -> bool {
    let f = outward_normal(m, e, s);
    1.0 - (0..3).map(|k| f[k] * n[k]).sum::<f64>() <= tol
}

/// Unit outward normal of a side, taken from its vertices.
pub fn outward_normal(m: &Mesh, e: usize, s: usize) -> Point {
    let at = |i: u8| m.nodes[m.elem(e)[i as usize] as usize];
    let sub = |a: Point, b: Point| -> Point { std::array::from_fn(|k| a[k] - b[k]) };
    let dot = |a: Point, b: Point| -> f64 { (0..3).map(|k| a[k] * b[k]).sum() };
    let cross = |a: Point, b: Point| -> Point {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let v = m.types[e].side_vertices(s);
    let out = sub(at(v[0]), m.centroid(e));
    let w = match m.types[e].dim() {
        1 => out,
        2 => {
            // in the plane of the element, across the side
            let t = sub(at(v[1]), at(v[0]));
            let along = dot(out, t) / dot(t, t);
            std::array::from_fn(|k| out[k] - along * t[k])
        }
        _ => {
            let w = cross(sub(at(v[1]), at(v[0])), sub(at(v[2]), at(v[0])));
            if dot(w, out) < 0.0 { w.map(|x| -x) } else { w }
        }
    };
    let length = dot(w, w).sqrt();
    w.map(|x| x / length)
}

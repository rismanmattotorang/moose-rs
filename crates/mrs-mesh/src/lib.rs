// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Native unstructured mesh for the closed element set of `SPECS.md` §5.2.
//!
//! Local node and side numbering is libMesh's; conversion to Exodus numbering happens in
//! `mrs-io`.
#![forbid(unsafe_code)]

mod ball;
mod closed;
mod combine;
mod disc;
mod elem;
mod extrude;
mod forest;
mod generate;
mod modify;
mod mortar;
mod quads;
mod refine;
mod sides;
mod split;
mod stitch;
mod tree;
mod wrap;

pub use ball::ball;
pub use closed::ClosedSurface;
pub use combine::*;
pub use disc::{Disc, quarter_disc};
pub use elem::{ElemType, PRISM_NODES};
pub use extrude::{Extruded, Layers, extrude, section_order, wall};
pub use forest::{Change, Forest, Mark, Origin};
pub use generate::{Box3, generate, rectilinear};
pub use modify::*;
pub use mortar::{Flat, Mortar, Segment, Segments, Triangulation, mortar};
pub use quads::{merge, subdivide};
pub use refine::{Child, on_side, refine};
pub use sides::{SideFilter, outward_normal};
pub use split::{
    Cut, LineCut, Suffixes, all_tets, blocks_fit, cut, cut_by_line, move_to_line, simplices,
    transition,
};
pub use stitch::{Stitch, renumber_boundary, smooth, stitch, stitch_row, stitch_surfaces};
pub use tree::Tree;
pub use wrap::{Wrap, Wrapped};

use mrs_core::{Error, Result};
use std::collections::{BTreeMap, BTreeSet};

pub type Point = [f64; 3];

/// Name accepted wherever a list of blocks or boundaries is expected.
pub const ANY: &str = "ANY_BLOCK_ID";

/// Elements, nodes and the sets defined on them.
#[derive(Clone, Debug, Default)]
pub struct Mesh {
    pub dim: usize,
    pub nodes: Vec<Point>,
    pub types: Vec<ElemType>,
    /// `conn[offsets[e]..offsets[e + 1]]` are the nodes of element `e`.
    pub offsets: Vec<u32>,
    pub conn: Vec<u32>,
    pub subdomain: Vec<i32>,
    /// Further numbers of the elements, by name; an element without one has [`NO_ID`].
    pub integers: Vec<(String, Vec<u64>)>,
    pub side_sets: BTreeMap<i32, Vec<(u32, u8)>>,
    pub node_sets: BTreeMap<i32, Vec<u32>>,
    pub block_names: BTreeMap<i32, String>,
    pub boundary_names: BTreeMap<i32, String>,
    /// Pairs of side sets that touch without common nodes; their sides are neighbours.
    pub joined: Vec<(i32, i32)>,
    /// Elements made from a side of another element, with that element.
    pub parents: BTreeMap<u32, u32>,
    /// Numbers of the nodes in the file they come from; without meaning once nodes are added
    /// or removed.
    pub file_numbers: Vec<u32>,
    /// Set by `allow_renumbering = false`, and by generators that give their nodes numbers.
    pub keeps_numbers: bool,
    /// Data that generators attach, by name: its type and its value as text.
    pub data: BTreeMap<String, (String, String)>,
    /// How often each element was split; empty if none ever was.
    pub levels: Vec<u8>,
    /// Sides where levels meet: fine element, its side, coarse element, its side.
    pub hanging: Vec<[u32; 4]>,
    /// The same across periodic boundaries.
    pub wrapped: Vec<Wrapped>,
}

/// The number of an element that has none.
pub const NO_ID: u64 = u64::MAX;

/// Numbers the different combinations of the named numbers in ascending order, for the elements
/// that take part, and lists them (`MooseMeshUtils::getExtraIDUniqueCombinationMap`).
pub fn combinations(columns: &[&[u64]], part: &[bool]) -> (Vec<Option<usize>>, Vec<Vec<u64>>) {
    let key = |e: usize| -> Vec<u64> { columns.iter().map(|c| c[e]).collect() };
    let inside = || (0..part.len()).filter(|&e| part[e]);
    let all: BTreeSet<Vec<u64>> = inside().map(key).collect();
    let all: Vec<Vec<u64>> = all.into_iter().collect();
    let mut out = vec![None; part.len()];
    for e in inside() {
        out[e] = all.binary_search(&key(e)).ok();
    }
    (out, all)
}

impl Mesh {
    pub fn new(dim: usize) -> Self {
        Self {
            dim,
            offsets: vec![0],
            ..Self::default()
        }
    }
    pub fn n_elems(&self) -> usize {
        self.types.len()
    }
    pub fn n_nodes(&self) -> usize {
        self.nodes.len()
    }
    pub fn elem(&self, e: usize) -> &[u32] {
        &self.conn[self.offsets[e] as usize..self.offsets[e + 1] as usize]
    }
    pub fn add_elem(&mut self, t: ElemType, nodes: &[u32], subdomain: i32) {
        self.types.push(t);
        self.conn.extend_from_slice(nodes);
        self.offsets.push(self.conn.len() as u32);
        self.subdomain.push(subdomain);
        self.integers.iter_mut().for_each(|c| c.1.push(NO_ID));
    }
    /// Place of the further numbers of this name.
    pub fn integer(&self, name: &str) -> Option<usize> {
        self.integers.iter().position(|c| c.0 == name)
    }
    /// The same, adding them if they are missing.
    pub fn add_integer(&mut self, name: &str) -> usize {
        self.integer(name).unwrap_or_else(|| {
            let none = vec![NO_ID; self.n_elems()];
            self.integers.push((name.to_string(), none));
            self.integers.len() - 1
        })
    }
    /// Gives the elements from `first` on the further numbers of their `parents` in `from`.
    pub fn inherit(&mut self, from: &Self, first: usize, parents: impl Iterator<Item = usize>) {
        if from.integers.is_empty() {
            return;
        }
        let parents: Vec<usize> = parents.collect();
        for (name, ids) in &from.integers {
            let k = self.add_integer(name);
            for (to, &p) in self.integers[k].1[first..].iter_mut().zip(&parents) {
                *to = ids[p];
            }
        }
    }
    /// Average of the vertices of an element.
    pub fn centroid(&self, e: usize) -> Point {
        let nv = self.types[e].n_vertices();
        let mut c = [0.0; 3];
        for &n in &self.elem(e)[..nv] {
            for k in 0..3 {
                c[k] += self.nodes[n as usize][k];
            }
        }
        c.map(|c| c / nv as f64)
    }
    /// Average of the vertices of a side.
    pub fn side_centroid(&self, e: usize, side: usize) -> Point {
        let v = self.types[e].side_vertices(side);
        std::array::from_fn(|k| {
            let at = |&i: &u8| self.nodes[self.elem(e)[i as usize] as usize][k];
            v.iter().map(at).sum::<f64>() / v.len() as f64
        })
    }
    /// Whether a point lies on a side with straight edges.
    pub fn side_contains(&self, e: usize, side: usize, x: Point) -> bool {
        let v: Vec<Point> = (self.types[e].side_vertices(side).iter())
            .map(|&i| self.nodes[self.elem(e)[i as usize] as usize])
            .collect();
        let far = |a: Point, b: Point| -> f64 {
            (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt()
        };
        let area = |a: Point, b: Point, c: Point| -> f64 {
            let [u, w] = [b, c].map(|p| -> Point { std::array::from_fn(|k| p[k] - a[k]) });
            let n = [
                u[1] * w[2] - u[2] * w[1],
                u[2] * w[0] - u[0] * w[2],
                u[0] * w[1] - u[1] * w[0],
            ];
            n.iter().map(|x| x * x).sum::<f64>().sqrt()
        };
        // the parts between the point and the edges have the size of the whole
        let near = |parts: f64, whole: f64| parts <= whole * (1.0 + 1e-6);
        match v[..] {
            [a] => far(a, x) <= 1e-6,
            [a, b] => near(far(a, x) + far(x, b), far(a, b)),
            [a, b, c] => near(area(a, b, x) + area(b, c, x) + area(c, a, x), area(a, b, c)),
            [a, b, c, d] => near(
                area(a, b, x) + area(b, c, x) + area(c, d, x) + area(d, a, x),
                area(a, b, c) + area(a, c, d),
            ),
            _ => false,
        }
    }
    /// Adds an offset to the numbers of all boundaries.
    pub fn shift_boundaries(&mut self, offset: i32) {
        fn moved<T>(sets: &mut BTreeMap<i32, T>, offset: i32) {
            let old = std::mem::take(sets).into_iter();
            *sets = old.map(|(k, v)| (k + offset, v)).collect();
        }
        moved(&mut self.side_sets, offset);
        moved(&mut self.node_sets, offset);
        moved(&mut self.boundary_names, offset);
        for (a, b) in &mut self.joined {
            *a += offset;
            *b += offset;
        }
    }
    /// Number of every node as libMesh reports it. Its renumbering counts nodes in the order in
    /// which the elements name them; without it, their order stays and gaps are closed.
    pub fn renumbered_nodes(&self) -> Vec<u32> {
        if self.keeps_numbers {
            let mut order: Vec<u32> = (0..self.n_nodes() as u32).collect();
            if self.file_numbers.len() == order.len() {
                order.sort_by_key(|&n| self.file_numbers[n as usize]);
            }
            let mut to = vec![0; order.len()];
            for (i, n) in order.into_iter().enumerate() {
                to[n as usize] = i as u32;
            }
            return to;
        }
        let mut to = vec![u32::MAX; self.n_nodes()];
        let mut next = 0;
        let alone = 0..self.n_nodes() as u32;
        for n in self.conn.iter().copied().chain(alone) {
            if to[n as usize] == u32::MAX {
                to[n as usize] = next;
                next += 1;
            }
        }
        to
    }
    /// Subdomain ids present in the mesh, ascending.
    pub fn blocks(&self) -> Vec<i32> {
        let mut b = self.subdomain.clone();
        b.sort_unstable();
        b.dedup();
        b
    }
    /// Global nodes of a side.
    pub fn side_nodes(&self, e: usize, side: usize) -> Vec<u32> {
        let en = self.elem(e);
        self.types[e]
            .side_nodes(side)
            .iter()
            .map(|&i| en[i as usize])
            .collect()
    }

    /// The same elements without common nodes. Node sets keep the first copy of each node.
    pub fn torn(&self) -> Self {
        let mut out = self.clone();
        let mut first = vec![0; self.n_nodes()];
        for (k, &n) in self.conn.iter().enumerate().rev() {
            first[n as usize] = k as u32;
        }
        out.nodes = self.conn.iter().map(|&n| self.nodes[n as usize]).collect();
        out.conn = (0..self.conn.len() as u32).collect();
        for n in out.node_sets.values_mut().flatten() {
            *n = first[*n as usize];
        }
        out
    }

    /// Makes every side set also a node set, as MOOSE does when it prepares a mesh.
    pub fn node_sets_from_side_sets(&mut self) {
        let sets: Vec<(i32, Vec<u32>)> = self
            .side_sets
            .iter()
            .map(|(&id, sides)| {
                let nodes = sides
                    .iter()
                    .flat_map(|&(e, s)| self.side_nodes(e as usize, s as usize))
                    .collect();
                (id, nodes)
            })
            .collect();
        for (id, nodes) in sets {
            let set = self.node_sets.entry(id).or_default();
            set.extend(nodes);
            set.sort_unstable();
            set.dedup();
        }
    }

    /// Resolves a block name or number.
    pub fn block_id(&self, name: &str) -> Option<i32> {
        lookup(&self.block_names, name)
    }
    /// Resolves a boundary name or number.
    pub fn boundary_id(&self, name: &str) -> Option<i32> {
        lookup(&self.boundary_names, name)
    }
    /// Resolves block names; every one must exist in the mesh. An empty list means all blocks.
    pub fn resolve_blocks(&self, names: &[String]) -> Result<Vec<i32>> {
        let present = self.blocks();
        if names.is_empty() || names.iter().any(|n| n == ANY) {
            return Ok(present);
        }
        names
            .iter()
            .map(|n| match self.block_id(n) {
                Some(id) if present.binary_search(&id).is_ok() => Ok(id),
                _ => Err(Error::input(format!(
                    "the following blocks (ids) do not exist on the mesh: {n}"
                ))),
            })
            .collect()
    }
    /// Resolves boundary names; every one must exist in the mesh.
    pub fn resolve_boundaries(&self, names: &[String]) -> Result<Vec<i32>> {
        if names.iter().any(|n| n == "ANY_BOUNDARY_ID") {
            let mut ids: Vec<i32> = self
                .side_sets
                .keys()
                .chain(self.node_sets.keys())
                .copied()
                .collect();
            ids.sort_unstable();
            ids.dedup();
            return Ok(ids);
        }
        names
            .iter()
            .map(|n| match self.boundary_id(n) {
                Some(id)
                    if self.side_sets.contains_key(&id) || self.node_sets.contains_key(&id) =>
                {
                    Ok(id)
                }
                _ => Err(Error::input(format!(
                    "the following side sets or node sets do not exist on the mesh: {n}"
                ))),
            })
            .collect()
    }

    /// Pairs of element sides that are the same side: element, side, other element, its side.
    /// The first element is the finer one, or else has the lower number; the pairs are in the
    /// order of the first.
    pub fn internal_sides(&self) -> Vec<[u32; 4]> {
        let mut out = self.side_pairs();
        if !self.levels.is_empty() {
            for p in &mut out {
                if self.levels[p[0] as usize] < self.levels[p[2] as usize] {
                    *p = [p[2], p[3], p[0], p[1]];
                }
            }
        }
        out.sort_unstable();
        out
    }

    /// For every element side: the element on the other side, if any.
    pub fn neighbors(&self) -> Vec<Vec<Option<u32>>> {
        let mut out: Vec<Vec<Option<u32>>> =
            self.types.iter().map(|t| vec![None; t.n_sides()]).collect();
        for [a, s, b, t] in self.side_pairs() {
            out[a as usize][s as usize] = Some(b);
            out[b as usize][t as usize] = Some(a);
        }
        out
    }

    fn side_pairs(&self) -> Vec<[u32; 4]> {
        let mut owner: std::collections::HashMap<Vec<u32>, (usize, usize)> =
            std::collections::HashMap::new();
        let mut out = Vec::new();
        for e in 0..self.n_elems() {
            for s in 0..self.types[e].n_sides() {
                let mut key: Vec<u32> = self.types[e]
                    .side_vertices(s)
                    .iter()
                    .map(|&i| self.elem(e)[i as usize])
                    .collect();
                key.sort_unstable();
                if let Some((f, t)) = owner.insert(key, (e, s)) {
                    out.push([f, t, e, s].map(|i| i as u32));
                }
            }
        }
        out.extend(self.joined_sides());
        out.extend(&self.hanging);
        out
    }

    /// Pairs of sides of the `joined` side sets at the same place.
    fn joined_sides(&self) -> Vec<[u32; 4]> {
        type Cell = [i64; 3];
        let mut out = Vec::new();
        for (a, b) in &self.joined {
            let (Some(a), Some(b)) = (self.side_sets.get(a), self.side_sets.get(b)) else {
                continue;
            };
            let middle = |&(e, s): &(u32, u8)| self.side_centroid(e as usize, s as usize);
            let all: Vec<Point> = a.iter().chain(b).map(middle).collect();
            let size = all.iter().flatten().fold(0.0, |m: f64, x| m.max(x.abs()));
            let h = f64::max(size * 1e-9, f64::MIN_POSITIVE);
            let cell = |p: &Point| -> Cell { p.map(|x| (x / h).round() as i64) };
            let mut at: std::collections::HashMap<Cell, usize> = Default::default();
            for (i, p) in all[a.len()..].iter().enumerate() {
                at.insert(cell(p), i);
            }
            for (&(e, s), p) in a.iter().zip(&all) {
                // rounding may put equal points into cells next to each other
                let c = cell(p);
                let near = (0..27).find_map(|n| {
                    let d = [n % 3, n / 3 % 3, n / 9].map(|x| [0, 1, -1][x]);
                    at.get(&std::array::from_fn(|k| c[k] + d[k]))
                });
                if let Some(&i) = near {
                    let (f, t) = b[i];
                    let pair = [[e, u32::from(s)], [f, u32::from(t)]];
                    let [x, y] = if e < f { pair } else { [pair[1], pair[0]] };
                    out.push([x[0], x[1], y[0], y[1]]);
                }
            }
        }
        out
    }
}

fn lookup(names: &BTreeMap<i32, String>, name: &str) -> Option<i32> {
    names
        .iter()
        .find(|(_, v)| v.eq_ignore_ascii_case(name))
        .map(|(&k, _)| k)
        .or_else(|| name.parse().ok())
}

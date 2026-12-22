// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Native unstructured mesh for the closed element set of `SPECS.md` §5.2.
//!
//! Local node and side numbering is libMesh's; conversion to Exodus numbering happens in
//! `mrs-io`.
#![forbid(unsafe_code)]

mod elem;
mod generate;
mod modify;
mod refine;

pub use elem::ElemType;
pub use generate::{Box3, generate, rectilinear};
pub use modify::*;
pub use refine::refine;

use mrs_core::{Error, Result};
use std::collections::BTreeMap;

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
    pub side_sets: BTreeMap<i32, Vec<(u32, u8)>>,
    pub node_sets: BTreeMap<i32, Vec<u32>>,
    pub block_names: BTreeMap<i32, String>,
    pub boundary_names: BTreeMap<i32, String>,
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
    }
    /// Average of the vertices of an element.
    pub fn centroid(&self, e: usize) -> Point {
        let nv = self.types[e].n_vertices();
        let mut c = [0.0; 3];
        for &n in &self.elem(e)[..nv] {
            for k in 0..3 {
                c[k] += self.nodes[n as usize][k] / nv as f64;
            }
        }
        c
    }
    /// Number of every node after libMesh's renumbering, which counts nodes in the order in which
    /// the elements name them.
    pub fn renumbered_nodes(&self) -> Vec<u32> {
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
                    "Block '{n}' does not exist in the mesh"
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
    /// The first element has the lower number; the pairs are in the order of the first.
    pub fn internal_sides(&self) -> Vec<[u32; 4]> {
        let mut out = self.side_pairs();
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

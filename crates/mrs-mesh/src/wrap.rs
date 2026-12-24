// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Boundaries that are images of each other (`PeriodicBoundaryBase`).

use crate::{Mesh, Point};
use mrs_core::{Error, Result};
use std::collections::HashMap;
use std::sync::Arc;

type Image = Arc<dyn Fn(&Point) -> Point + Send + Sync>;

/// Two boundaries on which variables have the same values.
#[derive(Clone)]
pub struct Wrap {
    pub from: i32,
    pub to: i32,
    /// Position on `to` of a point on `from`, and the reverse.
    pub image: Image,
    pub back: Image,
    /// Numbers of the variables.
    pub vars: Arc<[usize]>,
}
impl std::fmt::Debug for Wrap {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        write!(f, "Wrap({} to {})", self.from, self.to)
    }
}

/// A side of a fine element whose image lies on the side of a coarser one.
#[derive(Clone, Debug, PartialEq)]
pub struct Wrapped {
    /// Fine element, its side, coarse element, its side.
    pub at: [u32; 4],
    /// Images of the nodes of the fine side.
    pub places: Vec<Point>,
    pub vars: Arc<[usize]>,
}

fn extent(mesh: &Mesh) -> f64 {
    (0..3).fold(0.0f64, |m, k| {
        let all = mesh.nodes.iter().map(|x| x[k]);
        let (lo, hi) = all.fold((f64::INFINITY, -f64::INFINITY), |(a, b), x| {
            (a.min(x), b.max(x))
        });
        m.max(hi - lo)
    })
}

impl Wrap {
    /// Pairs each node of the first boundary with the node of the second at its image. Nodes
    /// without a counterpart are an error unless `loose`.
    pub fn pairs(&self, mesh: &Mesh, loose: bool) -> Result<Vec<(u32, u32)>> {
        let tol = 1e-6 * extent(mesh);
        let nodes = |id: i32| mesh.node_sets.get(&id).map_or(&[][..], |v| &v[..]);
        let mut target: Vec<(f64, u32)> = (nodes(self.to).iter())
            .map(|&n| {
                let x = mesh.nodes[n as usize];
                (x[0] + x[1] + x[2], n)
            })
            .collect();
        target.sort_by(|x, y| x.0.total_cmp(&y.0));
        let mut out = Vec::new();
        for &n in nodes(self.from) {
            let y = (self.image)(&mesh.nodes[n as usize]);
            let key = y[0] + y[1] + y[2];
            let first = target.partition_point(|t| t.0 < key - 3.0 * tol);
            let found = (target[first..].iter())
                .take_while(|t| t.0 <= key + 3.0 * tol)
                .find(|t| (0..3).all(|k| (mesh.nodes[t.1 as usize][k] - y[k]).abs() <= tol));
            match found {
                Some(&(_, m)) => out.push((n, m)),
                None if loose => {}
                None => {
                    let name = |id: i32| match mesh.boundary_names.get(&id) {
                        Some(n) => format!("'{n}' ({id})"),
                        None => format!("'{id}'"),
                    };
                    return Err(Error::input(format!(
                        "Could not find a match between boundary {} and {} for the node at {:?}",
                        name(self.from),
                        name(self.to),
                        mesh.nodes[n as usize]
                    )));
                }
            }
        }
        Ok(out)
    }
}

/// Counterparts of nodes in one direction.
pub(crate) struct Counterparts<'a> {
    pub image: &'a Image,
    pub vars: &'a Arc<[usize]>,
    nodes: HashMap<u32, u32>,
}
impl Counterparts<'_> {
    /// The sorted counterparts of all `nodes`, if each has one.
    pub fn of(&self, nodes: &[u32]) -> Option<Vec<u32>> {
        let mut out: Vec<u32> = (nodes.iter())
            .map(|n| self.nodes.get(n).copied())
            .collect::<Option<_>>()?;
        out.sort_unstable();
        Some(out)
    }
}

pub(crate) fn counterparts<'a>(all: &'a [Wrap], mesh: &Mesh) -> Result<Vec<Counterparts<'a>>> {
    let mut out = Vec::new();
    for w in all {
        let pairs = w.pairs(mesh, true)?;
        out.push(Counterparts {
            image: &w.image,
            vars: &w.vars,
            nodes: pairs.iter().copied().collect(),
        });
        out.push(Counterparts {
            image: &w.back,
            vars: &w.vars,
            nodes: pairs.iter().map(|p| (p.1, p.0)).collect(),
        });
    }
    Ok(out)
}

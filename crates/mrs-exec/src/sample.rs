// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Exodus files on another mesh than that of the problem (`SampledOutput`): a finer one, one
//! from a file, or a part of the blocks.

use mrs_dof::DofMap;
use mrs_fe::ElemLocator;
use mrs_mesh::Mesh;

/// An element of the problem that contains a point, and the reference coordinates in it.
type Place = (u32, [f64; 3]);

/// Where the values of an output are taken.
pub struct Sample {
    pub(crate) mesh: Mesh,
    /// Whether the variables exist on the same blocks as in the problem.
    pub(crate) same_blocks: bool,
    /// Elements of the problem at the nodes and in the middle of the elements of the mesh.
    nodes: Vec<Vec<Place>>,
    middles: Vec<Vec<Place>>,
}

impl Sample {
    /// Finds the points of `mesh` in the mesh of the problem. A foreign mesh restricts variables
    /// to blocks only if it has the same blocks.
    pub fn new(mesh: Mesh, of: &Mesh, foreign: bool) -> Self {
        let grid = ElemLocator::new(of);
        let places = |x| {
            (grid.find(of, x, 1e-6))
                .map(|(e, _, r)| (e as u32, r))
                .collect()
        };
        let names = |m: &Mesh| -> Vec<(i32, String)> {
            let name = |b: &i32| m.block_names.get(b).cloned().unwrap_or_default();
            m.blocks().iter().map(|b| (*b, name(b))).collect()
        };
        Self {
            same_blocks: !foreign || names(&mesh) == names(of),
            nodes: mesh.nodes.iter().map(|&x| places(x)).collect(),
            middles: (0..mesh.n_elems())
                .map(|e| places(mesh.centroid(e)))
                .collect(),
            mesh,
        }
    }

    /// Whether every point lies in the mesh of the problem.
    pub fn is_inside(&self) -> bool {
        !self.nodes.iter().chain(&self.middles).any(Vec::is_empty)
    }

    /// Value of a variable at one of these places, zero where it does not exist.
    fn value(at: &[Place], (map, x): (&DofMap, &[f64]), v: usize, of: &Mesh) -> f64 {
        let mut d = Vec::new();
        for &(e, r) in at {
            map.elem_dofs(of, v, e as usize, &mut d);
            if !d.is_empty() {
                let (t, fe) = (of.types[e as usize], map.vars[v].fe);
                let part = |(k, &d): (usize, &u32)| x[d as usize] * mrs_fe::shape(fe, t, k, r).0;
                return d.iter().enumerate().map(part).sum();
            }
        }
        0.0
    }
    pub(crate) fn at_nodes(&self, x: (&DofMap, &[f64]), v: usize, of: &Mesh) -> Vec<f64> {
        let places = self.nodes.iter();
        places.map(|at| Self::value(at, x, v, of)).collect()
    }
    pub(crate) fn in_elem(&self, x: (&DofMap, &[f64]), v: usize, of: &Mesh, e: u32) -> f64 {
        Self::value(&self.middles[e as usize], x, v, of)
    }
}

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Degree-of-freedom numbering, sparsity pattern and element colouring.
#![forbid(unsafe_code)]

use mrs_fe::FeType;
use mrs_mesh::Mesh;

/// Marks "no degree of freedom here" (block-restricted variables).
pub const NONE: u32 = u32::MAX;

/// A field variable: its finite element and the blocks it lives on (`None` = everywhere).
#[derive(Clone, Debug)]
pub struct VarSpec {
    pub name: String,
    pub fe: FeType,
    pub blocks: Option<Vec<i32>>,
}

impl VarSpec {
    pub fn on_block(&self, b: i32) -> bool {
        self.blocks.as_ref().is_none_or(|v| v.contains(&b))
    }
}

/// Global numbering of the unknowns of one system.
#[derive(Clone, Debug, Default)]
pub struct DofMap {
    pub vars: Vec<VarSpec>,
    /// Per variable: dof of each node (nodal families) or first dof of each element.
    start: Vec<Vec<u32>>,
    pub n_dofs: usize,
}

impl DofMap {
    pub fn new(mesh: &Mesh, vars: Vec<VarSpec>) -> mrs_core::Result<Self> {
        let mut start: Vec<Vec<u32>> = vars
            .iter()
            .map(|v| {
                vec![
                    NONE;
                    if v.fe.is_nodal() {
                        mesh.n_nodes()
                    } else {
                        mesh.n_elems()
                    }
                ]
            })
            .collect();
        // mark the carriers, then number node by node so that coupled unknowns stay adjacent
        for (v, s) in vars.iter().zip(&mut start) {
            for e in 0..mesh.n_elems() {
                if !v.on_block(mesh.subdomain[e]) {
                    continue;
                }
                let t = mesh.types[e];
                if v.fe.support(t).is_none() {
                    return Err(mrs_core::Error::input(format!(
                        "variable '{}': {:?} order {} is not supported on {t:?} elements",
                        v.name, v.fe.family, v.fe.order
                    )));
                }
                if v.fe.is_nodal() {
                    mesh.elem(e)[..v.fe.n_dofs(t)]
                        .iter()
                        .for_each(|&n| s[n as usize] = 0);
                } else {
                    s[e] = 0;
                }
            }
        }
        let mut n = 0u32;
        for i in 0..mesh.n_nodes() {
            for (v, s) in vars.iter().zip(&mut start) {
                if v.fe.is_nodal() && s[i] != NONE {
                    s[i] = n;
                    n += 1;
                }
            }
        }
        for e in 0..mesh.n_elems() {
            for (v, s) in vars.iter().zip(&mut start) {
                if !v.fe.is_nodal() && s[e] != NONE {
                    s[e] = n;
                    n += v.fe.n_dofs(mesh.types[e]) as u32;
                }
            }
        }
        Ok(Self {
            vars,
            start,
            n_dofs: n as usize,
        })
    }

    pub fn var(&self, name: &str) -> Option<usize> {
        self.vars.iter().position(|v| v.name == name)
    }

    /// Dof of a nodal variable at a node.
    pub fn node_dof(&self, var: usize, node: u32) -> Option<usize> {
        match self.start[var][node as usize] {
            NONE => None,
            d => Some(d as usize),
        }
    }

    /// Appends the dofs of `var` on element `e`; nothing when it does not live there.
    pub fn elem_dofs(&self, mesh: &Mesh, var: usize, e: usize, out: &mut Vec<u32>) {
        let v = &self.vars[var];
        if !v.on_block(mesh.subdomain[e]) {
            return;
        }
        let (n, s) = (v.fe.n_dofs(mesh.types[e]), &self.start[var]);
        if v.fe.is_nodal() {
            out.extend(mesh.elem(e)[..n].iter().map(|&i| s[i as usize]));
        } else {
            out.extend(s[e]..s[e] + n as u32);
        }
    }

    /// All dofs of one variable, ascending.
    pub fn var_dofs(&self, mesh: &Mesh, var: usize) -> Vec<u32> {
        let mut out = Vec::new();
        (0..mesh.n_elems()).for_each(|e| self.elem_dofs(mesh, var, e, &mut out));
        out.sort_unstable();
        out.dedup();
        out
    }

    /// All dofs of an element, variable by variable.
    pub fn all_elem_dofs(&self, mesh: &Mesh, e: usize) -> Vec<u32> {
        let mut out = Vec::new();
        (0..self.vars.len()).for_each(|v| self.elem_dofs(mesh, v, e, &mut out));
        out
    }

    /// Compressed row pattern (row pointers, sorted columns) of the fully coupled system.
    pub fn sparsity(&self, mesh: &Mesh) -> (Vec<usize>, Vec<u32>) {
        let mut rows: Vec<Vec<u32>> = (0..self.n_dofs as u32).map(|i| vec![i]).collect();
        for e in 0..mesh.n_elems() {
            let d = self.all_elem_dofs(mesh, e);
            for &i in &d {
                rows[i as usize].extend_from_slice(&d);
            }
        }
        let mut ptr = vec![0];
        let mut cols = Vec::new();
        for mut r in rows {
            r.sort_unstable();
            r.dedup();
            cols.extend(r);
            ptr.push(cols.len());
        }
        (ptr, cols)
    }

    /// Partition of the elements into classes that share no degree of freedom.
    ///
    /// Greedy in element order, hence deterministic. [`is_valid_coloring`] states the property
    /// that lock-free assembly relies on.
    pub fn color(&self, mesh: &Mesh) -> Vec<Vec<u32>> {
        let mut used: Vec<u128> = vec![0; self.n_dofs];
        let mut colors: Vec<Vec<u32>> = Vec::new();
        let mut rest: Vec<u32> = (0..mesh.n_elems() as u32).collect();
        // passes of 128 colours each; one pass is enough for any reasonable mesh
        while !rest.is_empty() {
            used.fill(0);
            let base = colors.len();
            rest.retain(|&e| {
                let d = self.all_elem_dofs(mesh, e as usize);
                let taken = d.iter().fold(0, |m, &i| m | used[i as usize]);
                let c = (!taken).trailing_zeros() as usize;
                if c == 128 {
                    return true;
                }
                d.iter().for_each(|&i| used[i as usize] |= 1 << c);
                while colors.len() <= base + c {
                    colors.push(Vec::new());
                }
                colors[base + c].push(e);
                false
            });
        }
        colors
    }
}

/// True when every element occurs exactly once and no two elements of a colour share a dof.
pub fn is_valid_coloring(dofs: &DofMap, mesh: &Mesh, colors: &[Vec<u32>]) -> bool {
    let mut seen = vec![false; mesh.n_elems()];
    let mut owner = vec![usize::MAX; dofs.n_dofs];
    for (c, elems) in colors.iter().enumerate() {
        for &e in elems {
            if std::mem::replace(&mut seen[e as usize], true) {
                return false;
            }
            for d in dofs.all_elem_dofs(mesh, e as usize) {
                if std::mem::replace(&mut owner[d as usize], c) == c {
                    return false;
                }
            }
        }
    }
    seen.into_iter().all(|s| s)
}

#[cfg(test)]
mod tests {
    use super::*;
    use mrs_fe::Family;
    use mrs_mesh::{Box3, ElemType, generate, subdomain_box};

    #[test]
    fn numbering_and_coloring() {
        let b = Box3 {
            dim: 2,
            n: [4; 3],
            min: [0.0; 3],
            max: [1.0; 3],
            bias: [1.0; 3],
        };
        let mut m = generate(&b, ElemType::Quad9).unwrap();
        subdomain_box(&mut m, [0.0; 3], [0.5, 1.0, 0.0], 1, None, true);
        let var = |name: &str, fe, blocks| VarSpec {
            name: name.into(),
            fe,
            blocks,
        };
        let p2 = FeType {
            family: Family::Lagrange,
            order: 2,
        };
        let d = DofMap::new(
            &m,
            vec![
                var("u", p2, None),
                var("v", FeType::P1, Some(vec![1])),
                var(
                    "w",
                    FeType {
                        family: Family::Monomial,
                        order: 1,
                    },
                    None,
                ),
            ],
        )
        .unwrap();
        assert_eq!(d.n_dofs, 81 + 15 + 48);
        let mut all: Vec<u32> = (0..m.n_elems())
            .flat_map(|e| d.all_elem_dofs(&m, e))
            .collect();
        all.sort_unstable();
        all.dedup();
        assert_eq!(all, (0..d.n_dofs as u32).collect::<Vec<_>>());
        let c = d.color(&m);
        assert_eq!(c.len(), 4);
        assert!(is_valid_coloring(&d, &m, &c));
        let merged = vec![c.concat()];
        assert!(!is_valid_coloring(&d, &m, &merged));
        assert!(!is_valid_coloring(&d, &m, &c[1..]));
    }
}

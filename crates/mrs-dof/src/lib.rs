// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Degree-of-freedom numbering, sparsity pattern and element colouring.
#![forbid(unsafe_code)]

use mrs_fe::{FeType, inverse_map, shape};
use mrs_mesh::{Mesh, Point};
use std::collections::BTreeMap;

/// Unknowns that others determine, in ascending order: the unknown, the others and their weights.
pub type Hanging = Vec<(u32, Vec<(u32, f64)>)>;

/// Marks "no degree of freedom here" (block-restricted variables).
pub const NONE: u32 = u32::MAX;

/// A field variable: its finite element and the blocks it lives on (`None` = everywhere).
#[derive(Clone, Debug)]
pub struct VarSpec {
    pub name: String,
    pub fe: FeType,
    pub blocks: Option<Vec<i32>>,
    /// Component of a vector variable, which libMesh numbers apart from other variables.
    pub vector: bool,
    /// Factor of the rows of the variable, except those of nodal conditions.
    pub scaling: f64,
    /// Its functions on a mortar surface are biorthogonal to the usual ones (`use_dual`).
    pub dual: bool,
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
    /// Number of unknowns that belong to nodes and elements. Those of scalar variables follow.
    pub n_local: usize,
}

impl DofMap {
    pub fn new(mesh: &Mesh, vars: Vec<VarSpec>) -> mrs_core::Result<Self> {
        Self::tied(mesh, vars, &[])
    }

    /// A numbering in which the node pairs `ties[v]` share the unknown of variable `v`, as
    /// periodic boundary conditions require.
    pub fn tied(
        mesh: &Mesh,
        vars: Vec<VarSpec>,
        ties: &[Vec<(u32, u32)>],
    ) -> mrs_core::Result<Self> {
        // the lowest node of each group of tied nodes, by variable
        let lead: Vec<Vec<u32>> = (ties.iter())
            .map(|t| {
                if t.is_empty() {
                    return Vec::new();
                }
                let mut p: Vec<u32> = (0..mesh.n_nodes() as u32).collect();
                let root = |p: &[u32], mut i: u32| {
                    while p[i as usize] != i {
                        i = p[i as usize];
                    }
                    i
                };
                for &(a, b) in t {
                    let (a, b) = (root(&p, a), root(&p, b));
                    p[a.max(b) as usize] = a.min(b);
                }
                (0..p.len() as u32).map(|i| root(&p, i)).collect()
            })
            .collect();
        let mut start: Vec<Vec<u32>> = vars
            .iter()
            .map(|v| {
                vec![
                    NONE;
                    if v.fe.is_scalar() {
                        1
                    } else if v.fe.is_nodal() {
                        mesh.n_nodes()
                    } else {
                        mesh.n_elems()
                    }
                ]
            })
            .collect();
        // mark the carriers, then number node by node so that coupled unknowns stay adjacent
        for (v, s) in vars.iter().zip(&mut start) {
            if v.fe.is_scalar() {
                continue;
            }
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
            for (k, (v, s)) in vars.iter().zip(&mut start).enumerate() {
                if v.fe.is_nodal() && s[i] != NONE {
                    let first = lead
                        .get(k)
                        .and_then(|l| l.get(i))
                        .map_or(i, |&l| l as usize);
                    if first < i && s[first] != NONE {
                        s[i] = s[first];
                        continue;
                    }
                    s[i] = n;
                    n += 1;
                }
            }
        }
        for e in 0..mesh.n_elems() {
            for (v, s) in vars.iter().zip(&mut start) {
                if !v.fe.is_nodal() && !v.fe.is_scalar() && s[e] != NONE {
                    s[e] = n;
                    n += v.fe.n_dofs(mesh.types[e]) as u32;
                }
            }
        }
        // scalar unknowns come last, so that they can be kept out of the colouring
        let n_local = n as usize;
        for (_, s) in (vars.iter().zip(&mut start)).filter(|(v, _)| v.fe.is_scalar()) {
            s[0] = n;
            n += 1;
        }
        Ok(Self {
            vars,
            start,
            n_local,
            n_dofs: n as usize,
        })
    }

    pub fn var(&self, name: &str) -> Option<usize> {
        self.vars.iter().position(|v| v.name == name)
    }

    /// Dof of a nodal variable at a node; a scalar variable has the same one everywhere.
    pub fn node_dof(&self, var: usize, node: u32) -> Option<usize> {
        let at = if self.vars[var].fe.is_scalar() {
            0
        } else {
            node as usize
        };
        match self.start[var][at] {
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
        if v.fe.is_scalar() {
            out.push(s[0]);
        } else if v.fe.is_nodal() {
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

    /// Position of every dof in the numbering that libMesh gives a serial mesh: consecutive
    /// variables of one kind form a group, and each group is numbered element by element.
    /// Used to compare matrices with MOOSE.
    pub fn upstream_order(&self, mesh: &Mesh) -> Vec<u32> {
        let mut to = vec![NONE; self.n_dofs];
        let mut next = 0;
        let same =
            |a: &VarSpec, b: &VarSpec| a.fe == b.fe && a.blocks == b.blocks && a.vector == b.vector;
        let mut from = 0;
        while from < self.vars.len() {
            if self.vars[from].fe.is_scalar() {
                from += 1;
                continue;
            }
            let n = (self.vars[from..].iter())
                .take_while(|v| same(&self.vars[from], v))
                .count();
            for e in 0..mesh.n_elems() {
                let lists: Vec<Vec<u32>> = (from..from + n)
                    .map(|v| {
                        let mut d = Vec::new();
                        self.elem_dofs(mesh, v, e, &mut d);
                        d
                    })
                    .collect();
                let nodal = self.vars[from].fe.is_nodal();
                let count = lists[0].len();
                // nodal: all variables of a node together; else all dofs of a variable together
                let (outer, inner) = if nodal { (count, n) } else { (n, count) };
                for a in 0..outer {
                    for b in 0..inner {
                        let (i, v) = if nodal { (a, b) } else { (b, a) };
                        let d = lists[v][i] as usize;
                        if to[d] == NONE {
                            to[d] = next;
                            next += 1;
                        }
                    }
                }
            }
            from += n;
        }
        for d in &mut to[self.n_local..] {
            *d = next;
            next += 1;
        }
        to
    }

    /// Compressed row pattern (row pointers, sorted columns) of the fully coupled system.
    /// The unknowns of the two elements of each pair in `faces` couple as well.
    pub fn sparsity(&self, mesh: &Mesh, faces: &[[u32; 2]]) -> (Vec<usize>, Vec<u32>) {
        let mut rows: Vec<Vec<u32>> = (0..self.n_dofs as u32).map(|i| vec![i]).collect();
        for e in 0..mesh.n_elems() {
            let d = self.all_elem_dofs(mesh, e);
            for &i in &d {
                rows[i as usize].extend_from_slice(&d);
            }
        }
        for f in faces {
            let d = self.face_dofs(mesh, *f);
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

    /// The unknowns at the nodes that hang on the sides of coarser elements. None of those that
    /// determine them hangs itself (`compute_constraints`, `process_constraints`).
    /// Also across periodic boundaries if this numbering is that of the `periodic` variables.
    pub fn hanging(&self, mesh: &Mesh, periodic: bool) -> mrs_core::Result<Hanging> {
        let mut direct: BTreeMap<u32, Vec<(u32, f64)>> = BTreeMap::new();
        for (v, var) in self.vars.iter().enumerate() {
            if !var.fe.is_nodal() {
                continue;
            }
            let own = mesh.hanging.iter().map(|h| (*h, None));
            let wrapped = (mesh.wrapped.iter())
                .filter(|w| periodic && w.vars.contains(&v))
                .map(|w| (w.at, Some(&w.places)));
            for ([e, s, big, _], places) in own.chain(wrapped) {
                let (e, big) = (e as usize, big as usize);
                let (mut fine, mut coarse) = (Vec::new(), Vec::new());
                self.elem_dofs(mesh, v, e, &mut fine);
                self.elem_dofs(mesh, v, big, &mut coarse);
                if fine.is_empty() || coarse.is_empty() {
                    continue;
                }
                let t = mesh.types[big];
                let at = |n: &u32| mesh.nodes[*n as usize];
                let corners: Vec<Point> = mesh.elem(big).iter().map(at).collect();
                for (k, &i) in mesh.types[e].side_nodes(s as usize).iter().enumerate() {
                    let Some(&d) = fine.get(i as usize) else {
                        continue;
                    };
                    if coarse.contains(&d) || direct.contains_key(&d) {
                        continue;
                    }
                    let x = places.map_or_else(|| at(&mesh.elem(e)[i as usize]), |p| p[k]);
                    let r = inverse_map(t, &corners, x, 1e-6).ok_or_else(|| {
                        mrs_core::Error::solve(format!(
                            "a node of element {e} does not lie on the side of the coarser element {big}"
                        ))
                    })?;
                    let of = |(k, &c): (usize, &u32)| {
                        // on straight sides the weights are multiples of 1/64
                        let w = shape(var.fe, t, k, r).0;
                        let near = (w * 64.0).round() / 64.0;
                        let w = if (w - near).abs() < 1e-12 { near } else { w };
                        (w != 0.0).then_some((c, w))
                    };
                    direct.insert(d, coarse.iter().enumerate().filter_map(of).collect());
                }
            }
        }
        // a coarse node may hang on a still coarser side; levels bound the number of passes
        let mut out = Vec::with_capacity(direct.len());
        for (&d, row) in &direct {
            let mut row = row.clone();
            for _ in 0..=u8::MAX {
                if !row.iter().any(|(c, _)| direct.contains_key(c)) {
                    break;
                }
                let mut sum: BTreeMap<u32, f64> = BTreeMap::new();
                for (c, w) in row {
                    match direct.get(&c) {
                        Some(on) => on
                            .iter()
                            .for_each(|(b, x)| *sum.entry(*b).or_default() += w * x),
                        None => *sum.entry(c).or_default() += w,
                    }
                }
                row = sum.into_iter().collect();
            }
            if row.iter().any(|(c, _)| direct.contains_key(c)) {
                return Err(mrs_core::Error::solve(
                    "internal error: nodes that hang on each other",
                ));
            }
            row.sort_unstable_by_key(|x| x.0);
            out.push((d, row));
        }
        Ok(out)
    }

    /// Partition of the elements into classes that share no degree of freedom below `n_local`.
    ///
    /// Greedy in element order, hence deterministic. [`is_valid_coloring`] states the property
    /// that lock-free assembly relies on.
    pub fn color(&self, mesh: &Mesh) -> Vec<Vec<u32>> {
        self.color_by(mesh.n_elems(), |e| self.all_elem_dofs(mesh, e))
    }

    /// Unknowns of two elements, those of the first before those of the second. An unknown that
    /// both have occurs twice.
    pub fn face_dofs(&self, mesh: &Mesh, [a, b]: [u32; 2]) -> Vec<u32> {
        let mut d = self.all_elem_dofs(mesh, a as usize);
        d.extend(self.all_elem_dofs(mesh, b as usize));
        d
    }

    /// The same partition for pairs of elements.
    pub fn color_faces(&self, mesh: &Mesh, faces: &[[u32; 2]]) -> Vec<Vec<u32>> {
        self.color_by(faces.len(), |f| self.face_dofs(mesh, faces[f]))
    }

    fn color_by(&self, n: usize, of: impl Fn(usize) -> Vec<u32>) -> Vec<Vec<u32>> {
        let mut used: Vec<u128> = vec![0; self.n_dofs];
        let mut colors: Vec<Vec<u32>> = Vec::new();
        let mut rest: Vec<u32> = (0..n as u32).collect();
        // passes of 128 colours each; one pass is enough for any reasonable mesh
        while !rest.is_empty() {
            used.fill(0);
            let base = colors.len();
            rest.retain(|&e| {
                let mut d = of(e as usize);
                d.retain(|&i| (i as usize) < self.n_local);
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

/// True when every element occurs exactly once and no two elements of a colour share a dof
/// other than scalar unknowns, which the scatter must treat apart.
pub fn is_valid_coloring(dofs: &DofMap, mesh: &Mesh, colors: &[Vec<u32>]) -> bool {
    valid_by(
        dofs,
        mesh.n_elems(),
        |e| dofs.all_elem_dofs(mesh, e),
        colors,
    )
}

/// The same property for pairs of elements.
pub fn is_valid_face_coloring(
    dofs: &DofMap,
    mesh: &Mesh,
    faces: &[[u32; 2]],
    colors: &[Vec<u32>],
) -> bool {
    valid_by(
        dofs,
        faces.len(),
        |f| dofs.face_dofs(mesh, faces[f]),
        colors,
    )
}

fn valid_by(dofs: &DofMap, n: usize, of: impl Fn(usize) -> Vec<u32>, colors: &[Vec<u32>]) -> bool {
    let mut seen = vec![false; n];
    let mut owner = vec![usize::MAX; dofs.n_dofs];
    for (c, elems) in colors.iter().enumerate() {
        for &e in elems {
            if std::mem::replace(&mut seen[e as usize], true) {
                return false;
            }
            let mut d = of(e as usize);
            d.sort_unstable();
            d.dedup();
            for d in d.into_iter().filter(|&d| (d as usize) < dofs.n_local) {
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
            vector: false,
            dual: false,
            scaling: 1.0,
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
        let sides = m.internal_sides();
        assert_eq!(sides.len(), 24);
        let pairs: Vec<_> = sides.iter().map(|f| [f[0], f[2]]).collect();
        let c = d.color_faces(&m, &pairs);
        assert!(is_valid_face_coloring(&d, &m, &pairs, &c));
        assert!(!is_valid_face_coloring(&d, &m, &pairs, &[c.concat()]));
    }
}

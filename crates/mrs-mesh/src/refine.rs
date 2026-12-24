// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Uniform refinement.

use crate::{ElemType, Mesh, Point};
use mrs_core::{Error, Result};
use std::collections::HashMap;

/// Splits every element once in each direction. Side and node sets, blocks and names carry
/// over. Children of second-order elements lie on the geometry of the parent.
/// `geometric(t, i, r)` is the shape function of node `i` at `r`.
pub fn refine(m: &Mesh, geometric: impl Fn(ElemType, usize, [f64; 3]) -> f64) -> Result<Mesh> {
    let mut out = Mesh::new(m.dim);
    out.block_names.clone_from(&m.block_names);
    out.boundary_names.clone_from(&m.boundary_names);
    out.joined.clone_from(&m.joined);
    let mut sides_of: HashMap<(u32, u8), Vec<i32>> = HashMap::new();
    for (&id, set) in &m.side_sets {
        out.side_sets.insert(id, Vec::new());
        for &s in set {
            sides_of.entry(s).or_default().push(id);
        }
    }
    let mut parents = Vec::new();
    // A new node is identified by the parent nodes that define its position, with weights.
    // This needs no distance tolerance and keeps coincident nodes of separate parts apart.
    let mut known: HashMap<Vec<(u32, i64)>, u32> = HashMap::new();
    for e in 0..m.n_elems() {
        let t = m.types[e];
        let parent = m.elem(e);
        let corners: Vec<Point> = (parent[..t.n_vertices()].iter())
            .map(|&n| m.nodes[n as usize])
            .collect();
        for child in children(t, &corners)? {
            let mut nodes = Vec::with_capacity(t.n_nodes());
            let refs: Vec<[f64; 3]> = (0..t.n_nodes()).map(|i| child.map(t.node_ref(i))).collect();
            for r in &refs {
                let mut key: Vec<(u32, i64)> = Vec::new();
                let mut p: Point = [0.0; 3];
                for (i, &n) in parent.iter().enumerate() {
                    let w = geometric(t, i, *r);
                    if w.abs() > 1e-12 {
                        key.push((n, (w * 1e9).round() as i64));
                        (0..3).for_each(|k| p[k] += w * m.nodes[n as usize][k]);
                    }
                }
                key.sort_unstable();
                let next = out.nodes.len() as u32;
                let id = *known.entry(key).or_insert(next);
                if id == next {
                    out.nodes.push(p);
                }
                nodes.push(id);
            }
            let new = out.n_elems() as u32;
            out.add_elem(t, &nodes, m.subdomain[e]);
            parents.push(e);
            // sides of the child inside sides of the parent
            for s in 0..t.n_sides() {
                for big in 0..t.n_sides() {
                    let Some(ids) = sides_of.get(&(e as u32, big as u8)) else {
                        continue;
                    };
                    if t.side_vertices(s)
                        .iter()
                        .all(|&v| on_side(t, big, refs[v as usize]))
                    {
                        for id in ids {
                            if let Some(set) = out.side_sets.get_mut(id) {
                                set.push((new, s as u8));
                            }
                        }
                    }
                }
            }
        }
    }
    out.inherit(m, 0, parents.into_iter());
    // node sets: the old nodes, and those of refined sides
    for (&id, set) in &m.node_sets {
        let new = set
            .iter()
            .filter_map(|&n| known.get(&vec![(n, 1_000_000_000)]).copied());
        out.node_sets.insert(id, new.collect());
    }
    out.node_sets_from_side_sets();
    for set in out.node_sets.values_mut() {
        set.sort_unstable();
        set.dedup();
    }
    Ok(out)
}

/// Affine map from the reference element to a child: `x -> offset + sum_k x_k axes_k`.
#[derive(Clone, Debug)]
pub struct Child {
    offset: [f64; 3],
    axes: [[f64; 3]; 3],
}
impl Child {
    fn scaled(offset: [f64; 3]) -> Self {
        Self {
            offset,
            axes: [[0.5, 0.0, 0.0], [0.0, 0.5, 0.0], [0.0, 0.0, 0.5]],
        }
    }
    /// The place in the parent of a point of the child.
    pub fn map(&self, r: [f64; 3]) -> [f64; 3] {
        let a = &self.axes;
        std::array::from_fn(|k| self.offset[k] + a[0][k] * r[0] + a[1][k] * r[1] + a[2][k] * r[2])
    }
}

impl Child {
    /// The place in the child of a point of the parent, in `dim` dimensions; the inverse of
    /// [`Self::map`]. It lies outside the reference element if the point is not in the child.
    pub fn inverse(&self, r: [f64; 3], dim: usize) -> [f64; 3] {
        let mut m = [[0.0; 3]; 3];
        for (i, row) in m.iter_mut().enumerate() {
            for (k, v) in row.iter_mut().enumerate() {
                *v = match i < dim && k < dim {
                    true => self.axes[k][i],
                    false => f64::from(i == k),
                };
            }
        }
        let b: [f64; 3] =
            std::array::from_fn(|k| if k < dim { r[k] - self.offset[k] } else { 0.0 });
        let cross = |a: [f64; 3], b: [f64; 3]| {
            [
                a[1] * b[2] - a[2] * b[1],
                a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0],
            ]
        };
        let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        // the rows of the inverse of m, from its columns
        let c: [[f64; 3]; 3] = std::array::from_fn(|k| [m[0][k], m[1][k], m[2][k]]);
        let det = dot(c[0], cross(c[1], c[2]));
        [
            dot(b, cross(c[1], c[2])) / det,
            dot(b, cross(c[2], c[0])) / det,
            dot(b, cross(c[0], c[1])) / det,
        ]
    }
}

/// Corners of the children of a tetrahedron as middles of two of its corners (`_embedding_matrix`).
const TETS: [[[usize; 2]; 4]; 8] = [
    [[0, 0], [0, 1], [0, 2], [0, 3]],
    [[0, 1], [1, 1], [1, 2], [1, 3]],
    [[0, 2], [1, 2], [2, 2], [2, 3]],
    [[0, 3], [1, 3], [2, 3], [3, 3]],
    [[0, 1], [1, 3], [0, 2], [0, 3]],
    [[0, 1], [1, 2], [0, 2], [1, 3]],
    [[0, 2], [1, 2], [2, 3], [1, 3]],
    [[0, 2], [1, 3], [2, 3], [0, 3]],
];

/// The four corner tetrahedra, and the four around the shortest diagonal of the rest.
fn tetrahedra(x: &[Point]) -> Vec<Child> {
    let length = |a: usize, b: usize, c: usize, d: usize| -> f64 {
        (0..3)
            .map(|k| (x[a][k] + x[b][k] - x[c][k] - x[d][k]).powi(2))
            .sum()
    };
    let diagonals = [length(0, 2, 1, 3), length(0, 3, 1, 2), length(0, 1, 2, 3)];
    let mut turn = 0;
    for k in 1..3 {
        if diagonals[k] < diagonals[turn] {
            turn = k;
        }
    }
    (TETS.iter().enumerate())
        .map(|(i, rows)| {
            let turn = if i > 3 { turn } else { 0 };
            let corner = |j: usize| -> Point {
                let row = rows[if j < 3 { (j + turn) % 3 } else { 3 }];
                let mut p = [0.0; 3];
                for v in row {
                    let v = if v < 3 { (v + 3 - turn) % 3 } else { 3 };
                    if v > 0 {
                        p[v - 1] += 0.5;
                    }
                }
                p
            };
            let offset = corner(0);
            let axes = std::array::from_fn(|k| {
                let p = corner(k + 1);
                std::array::from_fn(|c| p[c] - offset[c])
            });
            Child { offset, axes }
        })
        .collect()
}

pub(crate) fn children(t: ElemType, corners: &[Point]) -> Result<Vec<Child>> {
    match t.linear() {
        ElemType::Edge2 | ElemType::Quad4 | ElemType::Hex8 => {
            let d = t.dim();
            Ok((0..1usize << d)
                .map(|c| {
                    let offset = std::array::from_fn(|k| {
                        if k >= d {
                            0.0
                        } else if c >> k & 1 == 1 {
                            0.5
                        } else {
                            -0.5
                        }
                    });
                    Child::scaled(offset)
                })
                .collect())
        }
        // three corner triangles, and the middle one with the vertices in libMesh's order
        ElemType::Tri3 => Ok(vec![
            Child::scaled([0.0; 3]),
            Child::scaled([0.5, 0.0, 0.0]),
            Child::scaled([0.0, 0.5, 0.0]),
            Child {
                offset: [0.5, 0.0, 0.0],
                axes: [[0.0, 0.5, 0.0], [-0.5, 0.5, 0.0], [0.0; 3]],
            },
        ]),
        ElemType::Tet4 => Ok(tetrahedra(corners)),
        // the children of the triangle below and above
        ElemType::Prism6 => {
            let flat = children(ElemType::Tri3, corners)?;
            Ok([-0.5, 0.5]
                .iter()
                .flat_map(|&z| {
                    flat.iter().map(move |c| Child {
                        offset: [c.offset[0], c.offset[1], z],
                        axes: [c.axes[0], c.axes[1], [0.0, 0.0, 0.5]],
                    })
                })
                .collect())
        }
        _ => Err(Error::not_ported(format!(
            "refinement of {t:?} elements is not ported yet"
        ))),
    }
}

/// Whether a reference point lies on a side.
/// Whether a point of the reference element lies on a side.
pub fn on_side(t: ElemType, s: usize, r: [f64; 3]) -> bool {
    let v: Vec<[f64; 3]> = t
        .side_vertices(s)
        .iter()
        .map(|&i| t.node_ref(i as usize))
        .collect();
    if t.linear() == ElemType::Tri3 {
        // the side joins v0 and v1
        let cross = (v[1][0] - v[0][0]) * (r[1] - v[0][1]) - (v[1][1] - v[0][1]) * (r[0] - v[0][0]);
        return cross.abs() < 1e-12;
    }
    if matches!(t.linear(), ElemType::Tet4 | ElemType::Prism6) {
        // the plane through the first three vertices
        let d = |p: [f64; 3]| -> [f64; 3] { std::array::from_fn(|k| p[k] - v[0][k]) };
        let (a, b, c) = (d(v[1]), d(v[2]), d(r));
        let volume = a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]);
        return volume.abs() < 1e-12;
    }
    // sides of edges, quadrilaterals and hexahedra have one constant coordinate
    (0..t.dim()).any(|k| v.iter().all(|p| p[k] == v[0][k]) && (r[k] - v[0][k]).abs() < 1e-12)
}

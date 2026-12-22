// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Structured meshes, equivalent to libMesh's `build_line`, `build_square` and `build_cube`.

use crate::{ElemType, Mesh};
use mrs_core::{Error, Result};
use std::collections::HashMap;

/// Extents and element counts of a structured mesh.
#[derive(Clone, Copy, Debug)]
pub struct Box3 {
    pub dim: usize,
    pub n: [usize; 3],
    pub min: [f64; 3],
    pub max: [f64; 3],
    /// Ratio of consecutive element sizes per direction.
    pub bias: [f64; 3],
}

/// Upper bound on generated elements (hostile-input guard; indices are 32-bit).
const MAX_ELEMS: usize = 100_000_000;

/// Boundary ids of the -x, +x, -y, +y, -z, +z faces by dimension.
const IDS: [[i32; 6]; 3] = [[0, 1, 0, 0, 0, 0], [3, 1, 0, 2, 0, 0], [4, 2, 1, 3, 0, 5]];

pub fn generate(b: &Box3, t: ElemType) -> Result<Mesh> {
    let mut ticks: [Vec<f64>; 3] = [vec![0.0], vec![0.0], vec![0.0]];
    for d in 0..b.dim {
        let (n, r) = (b.n[d], b.bias[d]);
        if n == 0 {
            return Err(Error::input("the number of elements must be positive"));
        }
        let total = 1.0 - r.powi(n as i32);
        ticks[d] = (0..=n)
            .map(|i| {
                let f = if r == 1.0 {
                    i as f64 / n as f64
                } else {
                    (1.0 - r.powi(i as i32)) / total
                };
                b.min[d] + (b.max[d] - b.min[d]) * f
            })
            .collect();
    }
    rectilinear(b.dim, &ticks, t)
}

/// Splits every 27-node cell into elements that meet in its centre: four tetrahedra on each face,
/// or one pyramid.
fn around_centres(hexes: &Mesh, pyramids: bool) -> Mesh {
    let mut m = Mesh::new(3);
    let mut of: HashMap<(u32, u8), i32> = HashMap::new();
    for (&id, sides) in &hexes.side_sets {
        of.extend(sides.iter().map(|&s| (s, id)));
    }
    let mut new = vec![u32::MAX; hexes.nodes.len()];
    for e in 0..hexes.n_elems() {
        let apex = hexes.elem(e)[26];
        for s in 0..6u8 {
            let face = hexes.side_nodes(e, s as usize);
            for k in 0..if pyramids { 1 } else { 4 } {
                let old = if pyramids {
                    vec![face[0], face[3], face[2], face[1], apex]
                } else {
                    vec![face[k], face[8], face[(k + 1) % 4], apex]
                };
                let nodes = old.into_iter().map(|n| {
                    let to = &mut new[n as usize];
                    if *to == u32::MAX {
                        *to = m.nodes.len() as u32;
                        m.nodes.push(hexes.nodes[n as usize]);
                    }
                    *to
                });
                let nodes: Vec<u32> = nodes.collect();
                if let Some(&id) = of.get(&(e as u32, s)) {
                    let at = (m.n_elems() as u32, if pyramids { 4 } else { 0 });
                    m.side_sets.entry(id).or_default().push(at);
                }
                let t = if pyramids {
                    ElemType::Pyramid5
                } else {
                    ElemType::Tet4
                };
                m.add_elem(t, &nodes, 0);
            }
        }
    }
    m.boundary_names.clone_from(&hexes.boundary_names);
    m.node_sets_from_side_sets();
    m
}

/// Mesh on the tensor product of `ticks`; the entries beyond `dim` are ignored.
pub fn rectilinear(dim: usize, ticks: &[Vec<f64>; 3], t: ElemType) -> Result<Mesh> {
    if t.dim() != dim {
        return Err(Error::input(format!(
            "element type {t:?} cannot be used in a {dim}D mesh"
        )));
    }
    let around = t.linear();
    if matches!(around, ElemType::Tet4 | ElemType::Pyramid5) {
        let hexes = rectilinear(dim, ticks, ElemType::Hex27)?;
        let m = around_centres(&hexes, around == ElemType::Pyramid5);
        return Ok(match t {
            ElemType::Tet10 | ElemType::Pyramid14 => crate::second_order(&m),
            ElemType::Pyramid13 => {
                crate::modify::reduce(&crate::second_order(&m), |_| ElemType::Pyramid13)
            }
            _ => m,
        });
    }
    let n: [usize; 3] = std::array::from_fn(|d| if d < dim { ticks[d].len() - 1 } else { 0 });
    let total = n[..dim].iter().try_fold(1usize, |a, &b| a.checked_mul(b));
    if total.is_none_or(|t| t > MAX_ELEMS) {
        return Err(Error::input("the generated mesh is too large"));
    }
    let p = if t.is_linear() { 1 } else { 2 };
    let np: [usize; 3] = std::array::from_fn(|d| p * n[d] + 1);
    let coord = |d: usize, i: usize| {
        if d >= dim {
            0.0
        } else if i.is_multiple_of(p) {
            ticks[d][i / p]
        } else {
            0.5 * (ticks[d][i / 2] + ticks[d][i / 2 + 1])
        }
    };
    let mut m = Mesh::new(dim);
    let mut id = vec![u32::MAX; np[0] * np[1] * np[2]];
    for k in 0..np[2] {
        for j in 0..np[1] {
            for i in 0..np[0] {
                let odd = i % p + j % p + k % p;
                // serendipity elements have no nodes inside faces and cells
                if matches!(t, ElemType::Quad8 | ElemType::Hex20) && odd > 1
                    || t == ElemType::Prism15 && k % p == 1 && odd > 1
                {
                    continue;
                }
                id[i + np[0] * (j + np[1] * k)] = m.nodes.len() as u32;
                m.nodes.push([coord(0, i), coord(1, j), coord(2, k)]);
            }
        }
    }
    // Corners of the two triangles of a cell in the cell's reference square.
    const TRIS: [[[f64; 2]; 3]; 2] = [
        [[-1., -1.], [1., -1.], [1., 1.]],
        [[-1., -1.], [1., 1.], [-1., 1.]],
    ];
    // The prisms of libMesh divide the cell along the other diagonal.
    const PRISMS: [[[f64; 2]; 3]; 2] = [
        [[-1., -1.], [1., -1.], [-1., 1.]],
        [[1., -1.], [1., 1.], [-1., 1.]],
    ];
    let is_tri = matches!(t.linear(), ElemType::Tri3 | ElemType::Prism6);
    let ids = IDS[dim - 1];
    for c in 0..n[..dim].iter().product() {
        let cell = [c % n[0], c / n[0] % n[1].max(1), c / (n[0] * n[1].max(1))];
        let at = |r: [f64; 3]| {
            let g: [usize; 3] = std::array::from_fn(|d| {
                if d < dim {
                    p * cell[d] + ((r[d] + 1.0) * 0.5 * p as f64).round() as usize
                } else {
                    0
                }
            });
            id[g[0] + np[0] * (g[1] + np[1] * g[2])]
        };
        let on = |d: usize, up: bool| {
            if up {
                cell[d] + 1 == n[d]
            } else {
                cell[d] == 0
            }
        };
        let side = |m: &Mesh, s: u8, d: usize, up: bool, sets: &mut Vec<(i32, (u32, u8))>| {
            if on(d, up) {
                sets.push((ids[2 * d + usize::from(up)], (m.n_elems() as u32, s)));
            }
        };
        let mut sets = Vec::new();
        if is_tri {
            for (k, corners) in if dim == 3 { PRISMS } else { TRIS }.iter().enumerate() {
                let nodes: Vec<u32> = (0..t.n_nodes())
                    .map(|i| {
                        let r = t.node_ref(i);
                        let l = [1.0 - r[0] - r[1], r[0], r[1]];
                        at(std::array::from_fn(|d| {
                            if d < 2 {
                                (0..3).map(|v| l[v] * corners[v][d]).sum()
                            } else {
                                r[2]
                            }
                        }))
                    })
                    .collect();
                if dim == 3 {
                    let walls = [[(3, 0, false), (1, 1, false)], [(1, 0, true), (2, 1, true)]][k];
                    for (s, d, up) in walls.into_iter().chain([(0, 2, false), (4, 2, true)]) {
                        side(&m, s, d, up, &mut sets);
                    }
                } else if k == 0 {
                    side(&m, 0, 1, false, &mut sets);
                    side(&m, 1, 0, true, &mut sets);
                } else {
                    side(&m, 1, 1, true, &mut sets);
                    side(&m, 2, 0, false, &mut sets);
                }
                m.add_elem(t, &nodes, 0);
            }
        } else {
            let nodes: Vec<u32> = (0..t.n_nodes()).map(|i| at(t.node_ref(i))).collect();
            // (side, direction, upper face)
            let faces: &[(u8, usize, bool)] = match dim {
                1 => &[(0, 0, false), (1, 0, true)],
                2 => &[(0, 1, false), (1, 0, true), (2, 1, true), (3, 0, false)],
                _ => &[
                    (0, 2, false),
                    (1, 1, false),
                    (2, 0, true),
                    (3, 1, true),
                    (4, 0, false),
                    (5, 2, true),
                ],
            };
            for &(s, d, up) in faces {
                side(&m, s, d, up, &mut sets);
            }
            m.add_elem(t, &nodes, 0);
        }
        for (id, s) in sets {
            m.side_sets.entry(id).or_default().push(s);
        }
    }
    let names: &[&str] = match dim {
        1 => &["left", "right"],
        2 => &["bottom", "right", "top", "left"],
        _ => &["back", "bottom", "right", "top", "left", "front"],
    };
    m.boundary_names = names
        .iter()
        .enumerate()
        .map(|(i, n)| (i as i32, n.to_string()))
        .collect();
    m.node_sets_from_side_sets();
    Ok(m)
}

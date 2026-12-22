// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Extrusion of lines, triangles and quadrilaterals, after libMesh's
//! `MeshTools::Generation::build_extrusion` and MOOSE's `AdvancedExtruderGenerator`.

use crate::ElemType::{self, *};
use crate::{Mesh, Point, delete_elements};

/// The layers above a mesh.
pub struct Layers<'a> {
    /// Positions of the nodes of the section in every layer of nodes, the lowest first. Sections
    /// of second order have a layer of nodes inside each layer of elements.
    pub nodes: Vec<Vec<Point>>,
    /// Block of an element in a layer, from its layer and its block in the section.
    pub block: &'a dyn Fn(usize, i32) -> i32,
    /// Boundary of a side in a layer, from its layer and its number in the section.
    pub boundary: &'a dyn Fn(usize, i32) -> i32,
    /// Turn over elements of negative volume.
    pub flip: bool,
}

/// An extruded mesh with its sides across the direction of extrusion.
pub struct Extruded {
    pub mesh: Mesh,
    /// Sides at the lower and the upper end of every element.
    ends: Vec<[u8; 2]>,
    /// Elements in a layer.
    pub section: usize,
}

impl Extruded {
    /// The lower or upper sides of a layer.
    pub fn ends(&self, layer: usize, upper: bool) -> impl Iterator<Item = (u32, u8)> + '_ {
        let first = layer * self.section;
        (first..first + self.section).map(move |e| (e as u32, self.ends[e][usize::from(upper)]))
    }
}

/// Order of the elements that the sections of a mesh need: two layers of nodes per element with
/// second-order sections.
pub fn section_order(m: &Mesh) -> usize {
    1 + usize::from(m.types.iter().any(|t| !t.is_linear()))
}

/// Side of an extruded element above side `s` of its section.
pub fn wall(section: ElemType, s: usize) -> u8 {
    match section.dim() {
        1 => [3, 1][s],
        _ => s as u8 + 1,
    }
}

/// Element type and nodes, each as local node of the section and layer of nodes (0, 1, 2).
fn column(t: ElemType) -> Option<(ElemType, Vec<(u8, usize)>)> {
    let row = |from: u8, to: u8, k: usize| (from..to).map(move |n| (n, k));
    Some(match t {
        Edge2 => (Quad4, vec![(0, 0), (1, 0), (1, 2), (0, 2)]),
        Edge3 => (
            Quad9,
            vec![
                (0, 0),
                (1, 0),
                (1, 2),
                (0, 2),
                (2, 0),
                (1, 1),
                (2, 2),
                (0, 1),
                (2, 1),
            ],
        ),
        Tri3 => (Prism6, row(0, 3, 0).chain(row(0, 3, 2)).collect()),
        Tri6 => {
            let corners = row(0, 3, 0).chain(row(0, 3, 2));
            let edges = row(3, 6, 0).chain(row(0, 3, 1)).chain(row(3, 6, 2));
            let all = corners.chain(edges).chain(row(3, 6, 1));
            (Prism18, all.collect())
        }
        Quad4 => (Hex8, row(0, 4, 0).chain(row(0, 4, 2)).collect()),
        Quad8 | Quad9 => {
            let corners = row(0, 4, 0).chain(row(0, 4, 2));
            let edges = row(4, 8, 0).chain(row(0, 4, 1)).chain(row(4, 8, 2));
            let mut all: Vec<_> = corners.chain(edges).collect();
            if t == Quad8 {
                return Some((Hex20, all));
            }
            all.push((8, 0));
            all.extend(row(4, 8, 1));
            all.extend([(8, 2), (8, 1)]);
            (Hex27, all)
        }
        _ => return None,
    })
}

/// Extrudes a mesh; the error is an element type that cannot be extruded.
pub fn extrude(m: &Mesh, layers: &Layers) -> Result<Extruded, ElemType> {
    let order = section_order(m);
    let count = m.n_nodes() as u32;
    let mut out = Mesh::new(m.dim + 1);
    out.block_names.clone_from(&m.block_names);
    out.boundary_names.clone_from(&m.boundary_names);
    out.nodes = layers.nodes.concat();
    let n_layers = (layers.nodes.len().max(1) - 1) / order;
    let mut ends = Vec::new();
    for layer in 0..n_layers {
        for e in 0..m.n_elems() {
            let t = m.types[e];
            let (new, nodes) = column(t).ok_or(t)?;
            let on = m.elem(e);
            let at = |(n, k): (u8, usize), turned: bool| {
                let k = if turned { 2 - k } else { k };
                on[n as usize] + (layer * order + k * order / 2) as u32 * count
            };
            let mut conn: Vec<u32> = nodes.iter().map(|&n| at(n, false)).collect();
            let turned =
                layers.flip && new.dim() == 3 && inverted(&out.nodes, &conn, t.n_vertices());
            if turned {
                conn = nodes.iter().map(|&n| at(n, true)).collect();
            }
            out.add_elem(new, &conn, (layers.block)(layer, m.subdomain[e]));
            let top = match new.dim() {
                3 => t.n_vertices() as u8 + 1,
                _ => 2,
            };
            ends.push(if turned { [top, 0] } else { [0, top] });
        }
    }
    let sections = (0..n_layers).flat_map(|_| 0..m.n_elems());
    out.inherit(m, 0, sections);
    for layer in 0..n_layers {
        for (&id, set) in &m.side_sets {
            let to = out
                .side_sets
                .entry((layers.boundary)(layer, id))
                .or_default();
            to.extend(set.iter().map(|&(e, s)| {
                let above = e + (layer * m.n_elems()) as u32;
                (above, wall(m.types[e as usize], s as usize))
            }));
        }
    }
    for k in 0..layers.nodes.len() {
        // a layer of nodes belongs to the layer of elements below it
        let layer = k.div_ceil(order).max(1) - 1;
        for (&id, set) in &m.node_sets {
            let to = out
                .node_sets
                .entry((layers.boundary)(layer, id))
                .or_default();
            to.extend(set.iter().map(|n| n + k as u32 * count));
        }
    }
    let sets = out.node_sets.values_mut();
    sets.for_each(|s| {
        s.sort_unstable();
        s.dedup();
    });
    if m.types.contains(&Quad8) {
        // nodes between the layers that no element has
        let gone = vec![false; out.n_elems()];
        let names = (out.block_names.clone(), out.boundary_names.clone());
        out = delete_elements(&out, &gone, None);
        (out.block_names, out.boundary_names) = names;
    }
    Ok(Extruded {
        mesh: out,
        ends,
        section: m.n_elems(),
    })
}

/// Whether the upper face of a hexahedron or prism, with this number of corners, lies below the lower one.
fn inverted(x: &[Point], conn: &[u32], corners: usize) -> bool {
    let at = |i: usize| x[conn[i] as usize];
    let sub = |a: Point, b: Point| -> Point { std::array::from_fn(|k| a[k] - b[k]) };
    let (a, b) = if corners == 4 {
        (sub(at(2), at(0)), sub(at(3), at(1)))
    } else {
        (sub(at(1), at(0)), sub(at(2), at(0)))
    };
    let n = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ];
    let up: Point =
        std::array::from_fn(|k| (0..corners).map(|i| at(i + corners)[k] - at(i)[k]).sum());
    (0..3).map(|k| n[k] * up[k]).sum::<f64>() < 0.0
}

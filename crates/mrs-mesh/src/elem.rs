// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Element types and their topology in libMesh numbering.

/// Supported element types.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum ElemType {
    /// 0-dimensional side of a line element.
    Point,
    Edge2,
    Edge3,
    Tri3,
    Tri6,
    Quad4,
    Quad8,
    Quad9,
    Tet4,
    Tet10,
    Hex8,
    Hex20,
    Hex27,
}

use ElemType::*;

const EDGE: &[&[u8]] = &[&[0], &[1]];
const TRI: &[&[u8]] = &[&[0, 1, 3], &[1, 2, 4], &[2, 0, 5]];
const QUAD: &[&[u8]] = &[&[0, 1, 4], &[1, 2, 5], &[2, 3, 6], &[3, 0, 7]];
const TET: &[&[u8]] = &[
    &[0, 2, 1, 6, 5, 4],
    &[0, 1, 3, 4, 8, 7],
    &[1, 2, 3, 5, 9, 8],
    &[2, 0, 3, 6, 7, 9],
];
const HEX: &[&[u8]] = &[
    &[0, 3, 2, 1, 11, 10, 9, 8, 20],
    &[0, 1, 5, 4, 8, 13, 16, 12, 21],
    &[1, 2, 6, 5, 9, 14, 17, 13, 22],
    &[2, 3, 7, 6, 10, 15, 18, 14, 23],
    &[3, 0, 4, 7, 11, 12, 19, 15, 24],
    &[4, 5, 6, 7, 16, 17, 18, 19, 25],
];

impl ElemType {
    pub fn parse(s: &str) -> Option<Self> {
        Some(match s.to_ascii_uppercase().as_str() {
            "EDGE" | "EDGE2" => Edge2,
            "EDGE3" => Edge3,
            "TRI3" => Tri3,
            "TRI6" => Tri6,
            "QUAD4" => Quad4,
            "QUAD8" => Quad8,
            "QUAD9" => Quad9,
            "TET4" => Tet4,
            "TET10" => Tet10,
            "HEX8" => Hex8,
            "HEX20" => Hex20,
            "HEX27" => Hex27,
            _ => return None,
        })
    }
    pub fn dim(self) -> usize {
        match self {
            Point => 0,
            Edge2 | Edge3 => 1,
            Tri3 | Tri6 | Quad4 | Quad8 | Quad9 => 2,
            Tet4 | Tet10 | Hex8 | Hex20 | Hex27 => 3,
        }
    }
    pub fn n_nodes(self) -> usize {
        match self {
            Point => 1,
            Edge2 => 2,
            Edge3 | Tri3 => 3,
            Tri6 => 6,
            Quad4 | Tet4 => 4,
            Quad8 | Hex8 => 8,
            Quad9 => 9,
            Tet10 => 10,
            Hex20 => 20,
            Hex27 => 27,
        }
    }
    /// The type with vertices only.
    pub fn linear(self) -> Self {
        match self {
            Point => Point,
            Edge2 | Edge3 => Edge2,
            Tri3 | Tri6 => Tri3,
            Quad4 | Quad8 | Quad9 => Quad4,
            Tet4 | Tet10 => Tet4,
            Hex8 | Hex20 | Hex27 => Hex8,
        }
    }
    pub fn n_vertices(self) -> usize {
        self.linear().n_nodes()
    }
    pub fn is_linear(self) -> bool {
        self == self.linear()
    }
    fn table(self) -> &'static [&'static [u8]] {
        match self.linear() {
            Point => &[],
            Edge2 => EDGE,
            Tri3 => TRI,
            Quad4 => QUAD,
            Tet4 => TET,
            _ => HEX,
        }
    }
    pub fn n_sides(self) -> usize {
        self.table().len()
    }
    /// Element type of the sides.
    pub fn side_type(self) -> Self {
        match self {
            Point | Edge2 | Edge3 => Point,
            Tri3 | Quad4 => Edge2,
            Tri6 | Quad8 | Quad9 => Edge3,
            Tet4 => Tri3,
            Tet10 => Tri6,
            Hex8 => Quad4,
            Hex20 => Quad8,
            Hex27 => Quad9,
        }
    }
    /// Local nodes of side `s`, vertices first.
    pub fn side_nodes(self, s: usize) -> &'static [u8] {
        &self.table()[s][..self.side_type().n_nodes()]
    }
    pub fn side_vertices(self, s: usize) -> &'static [u8] {
        &self.table()[s][..self.side_type().n_vertices()]
    }
    /// The vertices whose mean is a node of a second-order element.
    pub fn vertices_around(self, i: usize) -> impl Iterator<Item = usize> {
        let r = self.node_ref(i);
        let simplex = matches!(self.linear(), Tri3 | Tet4);
        (0..self.n_vertices()).filter(move |&v| {
            let p = self.node_ref(v);
            if simplex {
                // the vertices are the origin and the unit vectors
                let weight = match v {
                    0 => 1.0 - r.iter().sum::<f64>(),
                    _ => (0..3).map(|k| p[k] * r[k]).sum(),
                };
                return weight > 1e-12;
            }
            (0..self.dim()).all(|k| r[k] == 0.0 || r[k] == p[k])
        })
    }
    /// Reference coordinates of the nodes.
    pub fn node_ref(self, i: usize) -> [f64; 3] {
        const Q: [[f64; 3]; 9] = [
            [-1., -1., 0.],
            [1., -1., 0.],
            [1., 1., 0.],
            [-1., 1., 0.],
            [0., -1., 0.],
            [1., 0., 0.],
            [0., 1., 0.],
            [-1., 0., 0.],
            [0., 0., 0.],
        ];
        const H: [[f64; 3]; 27] = [
            [-1., -1., -1.],
            [1., -1., -1.],
            [1., 1., -1.],
            [-1., 1., -1.],
            [-1., -1., 1.],
            [1., -1., 1.],
            [1., 1., 1.],
            [-1., 1., 1.],
            [0., -1., -1.],
            [1., 0., -1.],
            [0., 1., -1.],
            [-1., 0., -1.],
            [-1., -1., 0.],
            [1., -1., 0.],
            [1., 1., 0.],
            [-1., 1., 0.],
            [0., -1., 1.],
            [1., 0., 1.],
            [0., 1., 1.],
            [-1., 0., 1.],
            [0., 0., -1.],
            [0., -1., 0.],
            [1., 0., 0.],
            [0., 1., 0.],
            [-1., 0., 0.],
            [0., 0., 1.],
            [0., 0., 0.],
        ];
        const T: [[f64; 3]; 6] = [
            [0., 0., 0.],
            [1., 0., 0.],
            [0., 1., 0.],
            [0.5, 0., 0.],
            [0.5, 0.5, 0.],
            [0., 0.5, 0.],
        ];
        const TT: [[f64; 3]; 10] = [
            [0., 0., 0.],
            [1., 0., 0.],
            [0., 1., 0.],
            [0., 0., 1.],
            [0.5, 0., 0.],
            [0.5, 0.5, 0.],
            [0., 0.5, 0.],
            [0., 0., 0.5],
            [0.5, 0., 0.5],
            [0., 0.5, 0.5],
        ];
        match self.linear() {
            Point => [0.0; 3],
            Edge2 => [[-1.0, 0., 0.], [1.0, 0., 0.], [0.0, 0., 0.]][i],
            Tri3 => T[i],
            Quad4 => Q[i],
            Tet4 => TT[i],
            _ => H[i],
        }
    }
}

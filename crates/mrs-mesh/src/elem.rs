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
    Prism6,
    Prism15,
    Prism18,
    Pyramid5,
    Pyramid13,
    Pyramid14,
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

const PRISM: &[&[u8]] = &[
    &[0, 2, 1, 8, 7, 6],
    &[0, 1, 4, 3, 6, 10, 12, 9, 15],
    &[1, 2, 5, 4, 7, 11, 13, 10, 16],
    &[2, 0, 3, 5, 8, 9, 14, 11, 17],
    &[3, 4, 5, 12, 13, 14],
];
const PYRAMID: &[&[u8]] = &[
    &[0, 1, 4, 5, 10, 9],
    &[1, 2, 4, 6, 11, 10],
    &[2, 3, 4, 7, 12, 11],
    &[3, 0, 4, 8, 9, 12],
    &[0, 3, 2, 1, 8, 7, 6, 5, 13],
];

/// Node of the triangle and height of each node of a prism.
pub const PRISM_NODES: [(usize, f64); 18] = [
    (0, -1.),
    (1, -1.),
    (2, -1.),
    (0, 1.),
    (1, 1.),
    (2, 1.),
    (3, -1.),
    (4, -1.),
    (5, -1.),
    (0, 0.),
    (1, 0.),
    (2, 0.),
    (3, 1.),
    (4, 1.),
    (5, 1.),
    (3, 0.),
    (4, 0.),
    (5, 0.),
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
            "PRISM6" => Prism6,
            "PRISM15" => Prism15,
            "PRISM18" => Prism18,
            "PYRAMID5" => Pyramid5,
            "PYRAMID13" => Pyramid13,
            "PYRAMID14" => Pyramid14,
            _ => return None,
        })
    }
    pub fn dim(self) -> usize {
        match self {
            Point => 0,
            Edge2 | Edge3 => 1,
            Tri3 | Tri6 | Quad4 | Quad8 | Quad9 => 2,
            Tet4 | Tet10 | Hex8 | Hex20 | Hex27 | Prism6 | Prism15 | Prism18 | Pyramid5
            | Pyramid13 | Pyramid14 => 3,
        }
    }
    pub fn n_nodes(self) -> usize {
        match self {
            Point => 1,
            Edge2 => 2,
            Edge3 | Tri3 => 3,
            Tri6 | Prism6 => 6,
            Quad4 | Tet4 => 4,
            Pyramid5 => 5,
            Pyramid13 => 13,
            Pyramid14 => 14,
            Prism15 => 15,
            Prism18 => 18,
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
            Prism6 | Prism15 | Prism18 => Prism6,
            Pyramid5 | Pyramid13 | Pyramid14 => Pyramid5,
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
            Prism6 => PRISM,
            Pyramid5 => PYRAMID,
            _ => HEX,
        }
    }
    pub fn n_sides(self) -> usize {
        self.table().len()
    }
    /// Element type of side `s`.
    pub fn side_type(self, s: usize) -> Self {
        let triangle = match self.linear() {
            Prism6 => s == 0 || s == 4,
            Pyramid5 => s < 4,
            _ => false,
        };
        match self {
            Prism6 | Pyramid5 if triangle => Tri3,
            Prism15 | Prism18 | Pyramid13 | Pyramid14 if triangle => Tri6,
            Prism6 | Pyramid5 => Quad4,
            Prism15 | Pyramid13 => Quad8,
            Prism18 | Pyramid14 => Quad9,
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
        &self.table()[s][..self.side_type(s).n_nodes()]
    }
    pub fn side_vertices(self, s: usize) -> &'static [u8] {
        &self.table()[s][..self.side_type(s).n_vertices()]
    }
    /// The vertices whose mean is a node of a second-order element.
    pub fn vertices_around(self, i: usize) -> impl Iterator<Item = usize> {
        let r = self.node_ref(i);
        let linear = self.linear();
        (0..self.n_vertices()).filter(move |&v| {
            let p = self.node_ref(v);
            if linear == Pyramid5 {
                return match i {
                    0..5 => v == i,
                    5..9 => v == i - 5 || v == (i - 4) % 4,
                    9..13 => v == i - 9 || v == 4,
                    _ => v < 4,
                };
            }
            if linear == Prism6 {
                let weight = [1.0 - r[0] - r[1], r[0], r[1]][v % 3];
                return weight > 1e-12 && (r[2] == 0.0 || r[2] == p[2]);
            }
            if matches!(linear, Tri3 | Tet4) {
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
        const PY: [[f64; 3]; 14] = [
            [-1., -1., 0.],
            [1., -1., 0.],
            [1., 1., 0.],
            [-1., 1., 0.],
            [0., 0., 1.],
            [0., -1., 0.],
            [1., 0., 0.],
            [0., 1., 0.],
            [-1., 0., 0.],
            [-0.5, -0.5, 0.5],
            [0.5, -0.5, 0.5],
            [0.5, 0.5, 0.5],
            [-0.5, 0.5, 0.5],
            [0., 0., 0.],
        ];
        match self.linear() {
            Point => [0.0; 3],
            Pyramid5 => PY[i],
            Prism6 => {
                let (triangle, z) = PRISM_NODES[i];
                [T[triangle][0], T[triangle][1], z]
            }
            Edge2 => [[-1.0, 0., 0.], [1.0, 0., 0.], [0.0, 0., 0.]][i],
            Tri3 => T[i],
            Quad4 => Q[i],
            Tet4 => TT[i],
            _ => H[i],
        }
    }
}

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Finite-element shape functions, quadrature and element maps.
//!
//! Shape functions are written once, generically over [`Scalar`]; reference gradients come from
//! automatic differentiation when a table is built, so value and gradient cannot disagree.
#![forbid(unsafe_code)]

mod contact;
mod locate;
mod map;
mod mortar;
mod quadrature;

pub use contact::{Contact, Locator};
pub use locate::{ElemLocator, hmax, hmin, locate, locate_within, loose_box, middle, volume};
pub use map::{QpGeom, Table, eval_at, inverse_map, map_point};
pub use mortar::{faces_at, mortar_surfaces};
pub use quadrature::{Rule, positive_rule, rule};

use mrs_ad::{Dual, Scalar};
use mrs_mesh::ElemType;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Family {
    Lagrange,
    /// Discontinuous complete polynomials in reference coordinates.
    Monomial,
    /// The Lagrange functions of each element, not continuous between elements.
    L2Lagrange,
    /// One unknown for the whole domain: the constant function one.
    Scalar,
}

/// Finite-element family and order.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct FeType {
    pub family: Family,
    pub order: u8,
}

impl FeType {
    pub const P1: Self = Self {
        family: Family::Lagrange,
        order: 1,
    };
    pub const P0: Self = Self {
        family: Family::Monomial,
        order: 0,
    };

    pub const SCALAR: Self = Self {
        family: Family::Scalar,
        order: 0,
    };

    pub fn is_scalar(self) -> bool {
        self.family == Family::Scalar
    }
    pub fn is_nodal(self) -> bool {
        self.family == Family::Lagrange
    }
    /// libMesh's default quadrature order for this type.
    pub fn default_quadrature_order(self) -> usize {
        2 * self.order as usize + 1
    }
    /// The element whose nodes carry the basis, or `None` if the element cannot carry it.
    pub fn support(self, t: ElemType) -> Option<ElemType> {
        match (self.family, self.order) {
            (Family::Lagrange | Family::L2Lagrange, 1) => Some(t.linear()),
            (Family::Lagrange | Family::L2Lagrange, 2)
                if !t.is_linear() || t == ElemType::Point =>
            {
                Some(t)
            }
            (Family::Monomial, 0..=4) | (Family::Scalar, _) => Some(t),
            _ => None,
        }
    }
    pub fn n_dofs(self, t: ElemType) -> usize {
        let p = self.order as usize;
        match self.family {
            Family::Lagrange | Family::L2Lagrange => self.support(t).map_or(0, ElemType::n_nodes),
            Family::Scalar => 1,
            Family::Monomial => match t.dim() {
                0 => 1,
                1 => p + 1,
                2 => (p + 1) * (p + 2) / 2,
                _ => (p + 1) * (p + 2) * (p + 3) / 6,
            },
        }
    }
}

/// Value and reference gradient of basis function `i` at reference point `r`.
pub fn shape(fe: FeType, t: ElemType, i: usize, r: [f64; 3]) -> (f64, [f64; 3]) {
    let x: [Dual<3>; 3] = std::array::from_fn(|k| Dual::seed(r[k], k, 1.0));
    let v = match fe.family {
        Family::Lagrange | Family::L2Lagrange => lagrange(fe.support(t).unwrap_or(t), i, x),
        Family::Monomial | Family::Scalar => monomial(t.dim(), i, x),
    };
    let mut d = v.d;
    d[t.dim()..].fill(0.0);
    (v.v, d)
}

/// Shape functions of the geometric map (isoparametric Lagrange on all nodes).
pub fn geometric(t: ElemType, i: usize, r: [f64; 3]) -> (f64, [f64; 3]) {
    let order = if t.is_linear() { 1 } else { 2 };
    shape(
        FeType {
            family: Family::Lagrange,
            order,
        },
        t,
        i,
        r,
    )
}

/// Complete monomials in libMesh's order: by degree, then by falling powers of `x`, those with
/// `z` after those without.
fn monomial<T: Scalar>(dim: usize, i: usize, x: [T; 3]) -> T {
    // the numbers of monomials of one degree, and of those with the same power of z
    let count = |degree: usize| match dim {
        0 => usize::from(degree == 0),
        1 => 1,
        2 => degree + 1,
        _ => (degree + 1) * (degree + 2) / 2,
    };
    let (mut left, mut degree) = (i, 0);
    while dim > 0 && left >= count(degree) {
        left -= count(degree);
        degree += 1;
    }
    let mut powers = [degree, 0, 0];
    if dim > 1 {
        while left > powers[0] {
            left -= powers[0] + 1;
            powers[0] -= 1;
            powers[2] += 1;
        }
        powers[0] -= left;
        powers[1] = left;
    }
    let mut v = T::cst(1.0);
    for (x, n) in x.into_iter().zip(powers) {
        for _ in 0..n {
            v = v * x;
        }
    }
    v
}

fn lagrange<T: Scalar>(t: ElemType, i: usize, x: [T; 3]) -> T {
    use ElemType::*;
    let n = t.node_ref(i);
    // 1D factors on [-1, 1]
    let lin = |k: usize| (x[k] * n[k] + 1.0) * 0.5;
    let quad = |k: usize| {
        if n[k] == 0.0 {
            -(x[k] * x[k]) + 1.0
        } else {
            x[k] * (x[k] + n[k]) * 0.5
        }
    };
    let bubble = |k: usize| -(x[k] * x[k]) + 1.0;
    // barycentric coordinates
    let simplex = |dim: usize| {
        let mut l = [T::cst(0.0); 4];
        let mut l0 = T::cst(1.0);
        for k in 0..dim {
            l0 = l0 - x[k];
            l[k + 1] = x[k];
        }
        l[0] = l0;
        l
    };
    match t {
        Point => T::cst(1.0),
        Edge2 => lin(0),
        Edge3 => quad(0),
        Quad4 => lin(0) * lin(1),
        Hex8 => lin(0) * lin(1) * lin(2),
        Quad9 => quad(0) * quad(1),
        Hex27 => quad(0) * quad(1) * quad(2),
        Quad8 | Hex20 => {
            let d = t.dim();
            let mut p = T::cst(1.0);
            let mut s = T::cst(1.0 - d as f64);
            let corner = i < t.n_vertices();
            for k in 0..d {
                if n[k] == 0.0 {
                    p = p * bubble(k);
                } else {
                    p = p * lin(k);
                    s += x[k] * n[k];
                }
            }
            if corner { p * s } else { p }
        }
        Tri3 => simplex(2)[i],
        Prism6 => simplex(2)[i % 3] * lin(2),
        Prism18 => lagrange(Tri6, mrs_mesh::PRISM_NODES[i].0, x) * quad(2),
        Prism15 => {
            let l = simplex(2);
            match i {
                0..6 => {
                    let l = l[i % 3];
                    l * lin(2) * (l * 2.0 + x[2] * n[2] - 2.0)
                }
                9..12 => l[i - 9] * bubble(2),
                _ => {
                    let k = i % 3;
                    l[k] * l[(k + 1) % 3] * lin(2) * 4.0
                }
            }
        }
        Pyramid5 | Pyramid13 | Pyramid14 => pyramid(t, i, x),
        Tet4 => simplex(3)[i],
        Tri6 | Tet10 => {
            const E: [[usize; 2]; 6] = [[0, 1], [1, 2], [2, 0], [0, 3], [1, 3], [2, 3]];
            let nv = t.n_vertices();
            let l = simplex(t.dim());
            if i < nv {
                l[i] * (l[i] * 2.0 - 1.0)
            } else {
                let [a, b] = E[i - nv];
                l[a] * l[b] * 4.0
            }
        }
    }
}

/// Rational functions of the pyramids (Bedrosian 1992 for 5 and 13 nodes, Graglia 1999 for 14).
fn pyramid<T: Scalar>(t: ElemType, i: usize, [x, y, z]: [T; 3]) -> T {
    // keeps the quotients finite at the apex
    let den = -z + 1.0 + 1e-35;
    // half the distances from the planes of the sides: behind, left, in front, right
    let p = [-y - z + 1.0, x - z + 1.0, y - z + 1.0, -x - z + 1.0].map(|p| p * 0.5);
    // the planes that do not contain the corners 0 to 3
    let away = |c: usize| p[(c + 3) % 4] * p[c];
    let sign = |c: usize| [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]][c];
    match (t, i) {
        (ElemType::Pyramid5, 4) => z,
        (ElemType::Pyramid5, _) => away(i) / den,
        (_, 4) => z * (z * 2.0 - 1.0),
        (ElemType::Pyramid13, 0..4) => {
            let [a, b] = sign(i);
            let (u, v) = (x * a, y * b);
            (u + v - 1.0) * ((u + 1.0) * (v + 1.0) - z + u * v * z / den) * 0.25
        }
        (_, 0..4) => {
            let [a, b] = sign(i);
            away(i) * (x * y * (a * b) - z + z * z) / (den * den)
        }
        (_, 9..13) => away(i - 9) * z * 4.0 / den,
        (ElemType::Pyramid13, _) => {
            // the two planes across the edge, and the opposite one
            let e = i - 5;
            p[(e + 1) % 4] * p[(e + 3) % 4] * p[e] * 4.0 / den
        }
        (_, 13) => p[0] * p[1] * p[2] * p[3] * 16.0 / (den * den),
        (_, _) => {
            let e = i - 5;
            let across = [-y, x, y, -x][e];
            p[(e + 1) % 4] * p[(e + 3) % 4] * p[e] * across * 4.0 / (den * den)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ElemType::*;

    pub const ALL: [ElemType; 18] = [
        Edge2, Edge3, Tri3, Tri6, Quad4, Quad8, Quad9, Tet4, Tet10, Hex8, Hex20, Hex27, Prism6,
        Prism15, Prism18, Pyramid5, Pyramid13, Pyramid14,
    ];

    #[test]
    fn lagrange_is_nodal_and_sums_to_one() {
        for t in ALL {
            for j in 0..t.n_nodes() {
                let r = t.node_ref(j);
                for i in 0..t.n_nodes() {
                    let v = geometric(t, i, r).0;
                    let e = f64::from(u8::from(i == j));
                    assert!((v - e).abs() < 1e-14, "{t:?} phi_{i} at node {j}: {v}");
                }
            }
            let p = [0.21, 0.17, 0.33];
            let mut p = p;
            p[t.dim()..].fill(0.0);
            let (mut s, mut g) = (0.0, [0.0; 3]);
            for i in 0..t.n_nodes() {
                let (v, d) = geometric(t, i, p);
                s += v;
                (0..3).for_each(|k| g[k] += d[k]);
            }
            assert!(
                (s - 1.0).abs() < 1e-14 && g.iter().all(|g| g.abs() < 1e-14),
                "{t:?}"
            );
        }
    }

    /// The order of libMesh, for a few functions of every degree.
    #[test]
    fn monomials_in_order() {
        let x: [Dual<3>; 3] = [2.0, 3.0, 5.0].map(Dual::cst);
        let m = |dim: usize| -> Vec<f64> { (0..35).map(|i| monomial(dim, i, x).v).collect() };
        assert_eq!(m(1)[..5], [1.0, 2.0, 4.0, 8.0, 16.0]);
        assert_eq!(m(2)[3..10], [4.0, 6.0, 9.0, 8.0, 12.0, 18.0, 27.0]);
        assert_eq!(m(3)[..7], [1.0, 2.0, 3.0, 5.0, 4.0, 6.0, 9.0]);
        assert_eq!(m(3)[7..10], [10.0, 15.0, 25.0]);
        assert_eq!(m(3)[14..17], [20.0, 30.0, 45.0]);
        assert_eq!(m(3)[17..20], [50.0, 75.0, 125.0]);
        assert_eq!(m(3)[34], 625.0);
    }

    #[test]
    fn side_nodes_lie_on_one_plane_with_outward_normal() {
        for t in ALL {
            for s in 0..t.n_sides() {
                let tab = Table::side(t, s, 1);
                let n = tab.ref_normal;
                let c0 = t.node_ref(t.side_nodes(s)[0] as usize);
                for v in 0..t.n_vertices() {
                    let x = t.node_ref(v);
                    let d: f64 = (0..3).map(|k| (x[k] - c0[k]) * n[k]).sum();
                    let on = t.side_vertices(s).contains(&(v as u8));
                    assert!(
                        if on { d.abs() < 1e-14 } else { d < -1e-3 },
                        "{t:?} side {s}"
                    );
                }
            }
        }
    }
}

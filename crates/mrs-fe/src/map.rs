// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Tabulated shape functions and the element map.

use crate::Rule;
use crate::{FeType, geometric, rule, shape};
use mrs_mesh::{ElemType, Point};

/// Quadrature on an element or on one of its sides, with the geometric basis tabulated.
#[derive(Clone, Debug)]
pub struct Table {
    pub elem: ElemType,
    /// Quadrature points in the reference coordinates of the element.
    pub points: Vec<[f64; 3]>,
    pub weights: Vec<f64>,
    /// Geometric shape functions, `[qp * n_nodes + i]`.
    geo: Vec<(f64, [f64; 3])>,
    /// Zero for volume tables; otherwise the outward normal of the side in reference space,
    /// scaled by the ratio of the side's area to its reference area.
    pub ref_normal: [f64; 3],
}

/// Geometry of an element at its quadrature points.
#[derive(Clone, Debug, Default)]
pub struct QpGeom {
    pub xyz: Vec<Point>,
    pub jxw: Vec<f64>,
    /// `d(reference k)/d(physical j)` as `inv[q][k][j]`.
    pub inv: Vec<[[f64; 3]; 3]>,
    /// Outward unit normals (side tables only).
    pub normals: Vec<Point>,
}

impl Table {
    pub fn volume(t: ElemType, order: usize) -> Self {
        Self::volume_by(t, rule(t, order))
    }
    pub fn volume_by(t: ElemType, r: Rule) -> Self {
        Self::build(t, r.points, r.weights, [0.0; 3])
    }

    /// Given points of the reference element, with unit weights.
    pub fn points(t: ElemType, points: Vec<[f64; 3]>) -> Self {
        let weights = vec![1.0; points.len()];
        Self::build(t, points, weights, [0.0; 3])
    }

    pub fn side(t: ElemType, s: usize, order: usize) -> Self {
        let st = t.side_type(s).linear();
        let v: Vec<Point> = t
            .side_vertices(s)
            .iter()
            .map(|&i| t.node_ref(i as usize))
            .collect();
        let r = rule(st, order);
        let at = |p: [f64; 3]| {
            let mut x = [0.0; 3];
            for (i, v) in v.iter().enumerate() {
                let n = geometric(st, i, p).0;
                (0..3).for_each(|k| x[k] += n * v[k]);
            }
            x
        };
        let points: Vec<_> = r.points.iter().map(|&p| at(p)).collect();
        Self::side_at(t, s, points, r.weights)
    }

    /// Given points of a side, in reference coordinates of the element, with weights that belong
    /// to the reference element of the side.
    pub fn side_at(t: ElemType, s: usize, points: Vec<[f64; 3]>, weights: Vec<f64>) -> Self {
        let st = t.side_type(s).linear();
        let v: Vec<Point> = (t.side_vertices(s).iter())
            .map(|&i| t.node_ref(i as usize))
            .collect();
        // Tangents of the (affine) map from the side's reference element.
        let mut tan = [[0.0; 3]; 2];
        for (i, v) in v.iter().enumerate() {
            let d = geometric(st, i, [0.0; 3]).1;
            for k in 0..3 {
                tan[0][k] += d[0] * v[k];
                tan[1][k] += d[1] * v[k];
            }
        }
        let normal = match t.dim() {
            1 => [v[0][0].signum(), 0.0, 0.0],
            2 => [tan[0][1], -tan[0][0], 0.0],
            _ => cross(tan[0], tan[1]),
        };
        Self::build(t, points, weights, normal)
    }

    fn build(elem: ElemType, points: Vec<[f64; 3]>, weights: Vec<f64>, ref_normal: Point) -> Self {
        let n = elem.n_nodes();
        let geo = points
            .iter()
            .flat_map(|&p| (0..n).map(move |i| geometric(elem, i, p)))
            .collect();
        Self {
            elem,
            points,
            weights,
            geo,
            ref_normal,
        }
    }

    pub fn n_qp(&self) -> usize {
        self.weights.len()
    }

    /// Basis `fe` at the quadrature points, `[qp * n_dofs + i]` = (value, reference gradient).
    pub fn basis(&self, fe: FeType) -> Vec<(f64, [f64; 3])> {
        let n = fe.n_dofs(self.elem);
        self.points
            .iter()
            .flat_map(|&p| (0..n).map(move |i| shape(fe, self.elem, i, p)))
            .collect()
    }

    /// Evaluates the element map. Returns `false` when the element is degenerate or inverted.
    pub fn reinit(&self, coords: &[Point], g: &mut QpGeom) -> bool {
        let (d, n, nq) = (self.elem.dim(), self.elem.n_nodes(), self.n_qp());
        let is_side = self.ref_normal != [0.0; 3];
        g.xyz.clear();
        g.jxw.clear();
        g.inv.clear();
        g.normals.clear();
        for q in 0..nq {
            let geo = &self.geo[q * n..(q + 1) * n];
            let (x, jac) = jacobian(geo, coords);
            let (det, inv) = inverse(&jac, d);
            if det.is_nan() || det <= 0.0 {
                return false;
            }
            g.xyz.push(x);
            if is_side {
                // Nanson's formula: n dA = det(J) J^-T N dA_ref
                let v: Point = std::array::from_fn(|j| {
                    det * (0..d).map(|k| inv[k][j] * self.ref_normal[k]).sum::<f64>()
                });
                let len = v.iter().map(|x| x * x).sum::<f64>().sqrt();
                g.jxw.push(self.weights[q] * len);
                g.normals.push(v.map(|x| x / len));
            } else {
                g.jxw.push(self.weights[q] * det);
            }
            g.inv.push(inv);
        }
        true
    }
}

fn jacobian(geo: &[(f64, [f64; 3])], coords: &[Point]) -> (Point, [[f64; 3]; 3]) {
    let mut x = [0.0; 3];
    let mut jac = [[0.0; 3]; 3];
    for ((v, dv), c) in geo.iter().zip(coords) {
        for j in 0..3 {
            x[j] += v * c[j];
            for k in 0..3 {
                jac[j][k] += c[j] * dv[k];
            }
        }
    }
    (x, jac)
}

fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// Measure and inverse of the map of an element of dimension `d`. An element that does not lie in
/// the leading coordinates, such as a line in a plane, has the pseudo-inverse and the square root
/// of the metric determinant. As in libMesh, the measure of lines and surfaces is positive for
/// either orientation.
fn inverse(m: &[[f64; 3]; 3], d: usize) -> (f64, [[f64; 3]; 3]) {
    let outside = (d..3).any(|j| m[j][..d].iter().any(|&x| x != 0.0));
    if d == 3 || !outside {
        let (det, inv) = invert(m, d);
        return (if d == 3 { det } else { det.abs() }, inv);
    }
    let mut metric = [[0.0; 3]; 3];
    for a in 0..d {
        for b in 0..d {
            metric[a][b] = (0..3).map(|j| m[j][a] * m[j][b]).sum();
        }
    }
    let (g, up) = invert(&metric, d);
    let mut inv = [[0.0; 3]; 3];
    for k in 0..d {
        for j in 0..3 {
            inv[k][j] = (0..d).map(|b| up[k][b] * m[j][b]).sum();
        }
    }
    (g.sqrt(), inv)
}

/// Determinant and inverse of the leading `d x d` block.
fn invert(m: &[[f64; 3]; 3], d: usize) -> (f64, [[f64; 3]; 3]) {
    let mut inv = [[0.0; 3]; 3];
    let det;
    match d {
        1 => {
            det = m[0][0];
            inv[0][0] = 1.0 / det;
        }
        2 => {
            det = m[0][0] * m[1][1] - m[0][1] * m[1][0];
            inv[0][0] = m[1][1] / det;
            inv[0][1] = -m[0][1] / det;
            inv[1][0] = -m[1][0] / det;
            inv[1][1] = m[0][0] / det;
        }
        _ => {
            // rows of the inverse are the cross products of the columns of m
            let col = |k: usize| [m[0][k], m[1][k], m[2][k]];
            let r = [
                cross(col(1), col(2)),
                cross(col(2), col(0)),
                cross(col(0), col(1)),
            ];
            det = (0..3).map(|k| m[k][0] * r[0][k]).sum();
            for k in 0..3 {
                inv[k] = r[k].map(|x| x / det);
            }
        }
    }
    (det, inv)
}

/// Physical position of a reference point.
pub fn map_point(t: ElemType, coords: &[Point], r: [f64; 3]) -> Point {
    let geo: Vec<_> = (0..t.n_nodes()).map(|i| geometric(t, i, r)).collect();
    jacobian(&geo, coords).0
}

/// Values and physical gradients of the basis `fe` at a reference point.
pub fn eval_at(fe: FeType, t: ElemType, coords: &[Point], r: [f64; 3]) -> Vec<(f64, Point)> {
    let geo: Vec<_> = (0..t.n_nodes()).map(|i| geometric(t, i, r)).collect();
    let inv = inverse(&jacobian(&geo, coords).1, t.dim()).1;
    (0..fe.n_dofs(t))
        .map(|i| {
            let (v, d) = shape(fe, t, i, r);
            (
                v,
                std::array::from_fn(|j| (0..t.dim()).map(|k| inv[k][j] * d[k]).sum()),
            )
        })
        .collect()
}

/// Reference coordinates of `p` if the element contains it (within `tol` in reference space).
pub fn inverse_map(t: ElemType, coords: &[Point], p: Point, tol: f64) -> Option<[f64; 3]> {
    let d = t.dim();
    let mut r = match t.linear() {
        ElemType::Tri3 | ElemType::Tet4 => [0.25; 3],
        ElemType::Prism6 => [0.25, 0.25, 0.0],
        ElemType::Pyramid5 => [0.0, 0.0, 0.25],
        _ => [0.0; 3],
    };
    r[d..].fill(0.0);
    let mut done = false;
    for _ in 0..30 {
        let geo: Vec<_> = (0..t.n_nodes()).map(|i| geometric(t, i, r)).collect();
        let (x, jac) = jacobian(&geo, coords);
        let (det, inv) = inverse(&jac, d);
        if det == 0.0 || !det.is_finite() {
            return None;
        }
        let mut step: f64 = 0.0;
        for k in 0..d {
            let s: f64 = (0..3).map(|j| inv[k][j] * (p[j] - x[j])).sum();
            r[k] += s;
            step = step.max(s.abs());
        }
        if step < 1e-12 {
            // a line or surface in space must also pass through the point
            let outside = (d..3).any(|j| jac[j][..d].iter().any(|&v| v != 0.0));
            let gap = (0..3).map(|j| (p[j] - x[j]).powi(2)).sum::<f64>().sqrt();
            if outside && gap > tol * det.powf(1.0 / d as f64) {
                return None;
            }
            done = true;
            break;
        }
        if step > 1e6 {
            return None;
        }
    }
    let simplex = |r: &[f64]| r.iter().all(|&x| x >= -tol) && r.iter().sum::<f64>() <= 1.0 + tol;
    let inside = match t.linear() {
        ElemType::Tri3 | ElemType::Tet4 => simplex(&r[..d]),
        ElemType::Prism6 => simplex(&r[..2]) && r[2].abs() <= 1.0 + tol,
        ElemType::Pyramid5 => r[2] >= -tol && r[..2].iter().all(|x| x.abs() + r[2] <= 1.0 + tol),
        _ => r[..d].iter().all(|x| x.abs() <= 1.0 + tol),
    };
    (done && inside).then_some(r)
}

#[cfg(test)]
mod tests {
    use super::*;
    use mrs_mesh::{Box3, generate};

    /// Volumes, boundary areas and the divergence theorem on a distorted mesh.
    #[test]
    fn divergence_theorem() {
        use ElemType::*;
        for t in [
            Edge2, Edge3, Tri3, Tri6, Quad4, Quad8, Quad9, Hex8, Hex20, Hex27, Tet4, Tet10, Prism6,
            Prism15, Prism18, Pyramid5, Pyramid13, Pyramid14,
        ] {
            let d = t.dim();
            let b = Box3 {
                dim: d,
                n: [3; 3],
                min: [0.0; 3],
                max: [1.0, 2.0, 0.5],
                bias: [1.2; 3],
            };
            let mut m = generate(&b, t).unwrap();
            // straight-sided distortion keeps the maps polynomial
            for p in &mut m.nodes {
                let q = *p;
                p[0] += 0.1 * q[0] * if d > 1 { q[1] } else { 0.0 };
            }
            let (mut vol, mut flux) = (0.0, 0.0);
            let nb = m.neighbors();
            let mut g = QpGeom::default();
            for e in 0..m.n_elems() {
                let c: Vec<_> = m.elem(e).iter().map(|&n| m.nodes[n as usize]).collect();
                assert!(Table::volume(t, 6).reinit(&c, &mut g));
                vol += g.jxw.iter().sum::<f64>();
                for s in 0..t.n_sides() {
                    if nb[e][s].is_none() {
                        assert!(Table::side(t, s, 6).reinit(&c, &mut g));
                        for q in 0..g.jxw.len() {
                            let xn: f64 = (0..d).map(|k| g.xyz[q][k] * g.normals[q][k]).sum();
                            flux += g.jxw[q] * xn / d as f64;
                        }
                    }
                }
            }
            let exact = if d == 1 {
                1.0
            } else {
                1.0 * 2.0 * 1.1 * if d == 3 { 0.5 } else { 1.0 }
            };
            assert!((vol - exact).abs() < 1e-12, "{t:?} {vol} {exact}");
            assert!((flux - vol).abs() < 1e-12, "{t:?} flux {flux} volume {vol}");
        }
    }

    #[test]
    fn inverse_map_round_trip() {
        let c = [[0., 0., 0.], [2., 0.1, 0.], [2.2, 1.5, 0.], [-0.1, 1., 0.]];
        let r = [0.3, -0.7, 0.0];
        let x = map_point(ElemType::Quad4, &c, r);
        let s = inverse_map(ElemType::Quad4, &c, x, 1e-9).unwrap();
        assert!((0..2).all(|k| (r[k] - s[k]).abs() < 1e-12));
        assert!(inverse_map(ElemType::Quad4, &c, [5., 5., 0.], 1e-9).is_none());
    }
}

#[cfg(test)]
mod embedded {
    use super::*;

    #[test]
    fn a_line_in_space_has_its_length_and_the_gradient_along_it() {
        let x = [[1.0, 0.0, 2.0], [0.0, 2.0, 4.0]]; // length 3
        let mut g = QpGeom::default();
        assert!(Table::volume(ElemType::Edge2, 2).reinit(&x, &mut g));
        assert!((g.jxw.iter().sum::<f64>() - 3.0).abs() < 1e-14);
        // d/ds of the second shape function is 1/3 along the unit tangent (-1, 2, 2) / 3
        let fe = FeType::P1;
        let d = eval_at(fe, ElemType::Edge2, &x, [0.3, 0.0, 0.0])[1].1;
        for (a, b) in d.iter().zip([-1.0, 2.0, 2.0]) {
            assert!((a - b / 9.0).abs() < 1e-14);
        }
        let middle = [0.5, 1.0, 3.0];
        assert!(inverse_map(ElemType::Edge2, &x, middle, 1e-8).is_some());
        assert!(inverse_map(ElemType::Edge2, &x, [0.5, 1.0, 3.1], 1e-8).is_none());
    }
}

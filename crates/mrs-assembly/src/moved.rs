// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Terms on a mesh displaced by the solution (`DisplacedProblem`).
//!
//! No second mesh is integrated over. With `F = I + grad d` at a quadrature point of the mesh as
//! given, gradients on the displaced mesh are `F^-T grad`, and a term with the source `s` and the
//! flux `q` there is one with `det F s` and `det F F^-1 q` here. `F` carries the derivatives with
//! respect to the displacements, and so do the places and normals that objects read by
//! [`mrs_objects::Qp::func`] and [`mrs_objects::Qp::outward`]. The Jacobian is exact also where
//! MOOSE leaves derivatives out.

use crate::{Physics, Scratch};
use mrs_ad::Scalar;
use mrs_core::{Error, ErrorKind, Result};
use mrs_mesh::Point;
use mrs_objects::{Coupled, Flux, Qp, QpBatch, VarQp};

type M<T> = [[T; 3]; 3];

/// Takes a term from the displaced mesh to the mesh as given.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Back<T> {
    /// Ratio of the measures over its own value, which the weights of the points contain.
    ratio: T,
    /// Inverse of the deformation gradient.
    inverse: M<T>,
}
impl<T: Scalar> Back<T> {
    /// This measure with the gradients of the other side of a face.
    pub fn with(self, there: &Self) -> Self {
        Self {
            inverse: there.inverse,
            ..self
        }
    }
    pub fn apply(&self, f: &Flux<T>) -> Flux<T> {
        let row = |r: &[T; 3]| r[0] * f.flux[0] + r[1] * f.flux[1] + r[2] * f.flux[2];
        Flux {
            source: f.source * self.ratio,
            flux: std::array::from_fn(|k| row(&self.inverse[k]) * self.ratio),
        }
    }
    /// The flux alone, for a measure that is known already.
    pub fn flux(&self, f: [T; 3]) -> [T; 3] {
        let i = &self.inverse;
        std::array::from_fn(|k| i[k][0] * f[0] + i[k][1] * f[1] + i[k][2] * f[2])
    }
    /// Gradient on the displaced mesh of one on the mesh as given.
    fn turn(&self, g: [T; 3]) -> [T; 3] {
        let i = &self.inverse;
        std::array::from_fn(|j| i[0][j] * g[0] + i[1][j] * g[1] + i[2][j] * g[2])
    }
}

/// Place of a node of the displaced mesh with its derivatives, if it is there, and as numbers.
pub(crate) struct NodePlace<T>(pub Option<[[T; 3]; 2]>, pub Point);
impl<T> NodePlace<T> {
    pub fn qp<'a>(&'a self, vars: &'a [VarQp<T>], aux: &'a [VarQp<f64>]) -> Qp<'a, T> {
        let mut q = Qp::at_node(self.1, vars, aux);
        q.moved = self.0.as_ref();
        q
    }
}

/// Inverse and determinant.
fn invert<T: Scalar>(m: &M<T>) -> (M<T>, T) {
    let minor = |i: usize, j: usize| {
        let (a, b, c, d) = ((i + 1) % 3, (i + 2) % 3, (j + 1) % 3, (j + 2) % 3);
        m[a][c] * m[b][d] - m[a][d] * m[b][c]
    };
    let det = m[0][0] * minor(0, 0) + m[0][1] * minor(0, 1) + m[0][2] * minor(0, 2);
    let inverse = std::array::from_fn(|i| std::array::from_fn(|j| minor(j, i) / det));
    (inverse, det)
}

/// A number with six digits, as streams print it.
fn short(x: f64) -> f64 {
    if x.abs() < 1e-13 {
        return 0.0;
    }
    format!("{x:.5e}").parse().unwrap_or(x)
}

/// Inverse of `F` and ratio of the measures on a line or surface in space, to whose tangents the
/// rows of `tangents` belong. The inverse is that of the directions in the surface alone.
fn invert_within<T: Scalar>(f: &M<T>, tangents: &[Point]) -> (M<T>, T) {
    // the projection onto the tangents
    let mut basis: Vec<Point> = Vec::new();
    for t in tangents {
        let mut t = *t;
        for b in &basis {
            let c: f64 = (0..3).map(|k| t[k] * b[k]).sum();
            (0..3).for_each(|k| t[k] -= c * b[k]);
        }
        let l = t.iter().map(|x| x * x).sum::<f64>().sqrt();
        if l > 0.0 {
            basis.push(t.map(|x| x / l));
        }
    }
    let p: M<f64> =
        std::array::from_fn(|i| std::array::from_fn(|j| basis.iter().map(|b| b[i] * b[j]).sum()));
    let sum = |t: &dyn Fn(usize) -> T| t(0) + t(1) + t(2);
    let g: M<T> = std::array::from_fn(|i| std::array::from_fn(|j| sum(&|k| f[i][k] * p[k][j])));
    // the metric, and one along the normals
    let metric: M<T> = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            sum(&|k| g[k][i] * g[k][j]) + (f64::from(u8::from(i == j)) - p[i][j])
        })
    });
    let (m, det) = invert(&metric);
    let inverse = std::array::from_fn(|i| std::array::from_fn(|j| sum(&|k| m[i][k] * g[j][k])));
    (inverse, det.sqrt())
}

/// Takes the gradients that were just read on the mesh as given to the displaced one.
pub(crate) fn turn<T: Scalar>(s: &mut Scratch<T>) {
    let b = &mut s.batch;
    let (nv, na) = (b.n_vars, b.n_aux);
    for (q, back) in s.back.iter().enumerate() {
        for v in &mut b.vars[q * nv..(q + 1) * nv] {
            v.grad = back.turn(v.grad);
        }
        for v in &mut b.aux[q * na..(q + 1) * na] {
            v.grad = back.turn(v.grad.map(T::cst)).map(T::val);
        }
        if !b.grad_dots.is_empty() {
            for g in &mut b.grad_dots[q * nv..(q + 1) * nv] {
                *g = back.turn(*g);
            }
        }
    }
}

/// Moves the points of a batch whose variables are known, before the materials are evaluated.
pub(crate) fn displace<T: Scalar>(
    ph: &Physics,
    (dim, e): (usize, usize),
    weights: &[f64],
    // concentrated sources, which stay in their places and are not integrated
    fixed: bool,
    s: &mut Scratch<T>,
) -> Result<()> {
    let b = &mut s.batch;
    // the rows span the tangents of the element
    let out_of_plane = |t: &Point| t[dim..].iter().any(|x| *x != 0.0);
    let within = dim < ph.displacements.len()
        || s.geom.inv.iter().any(|i| i[..dim].iter().any(out_of_plane));
    let (nq, nv, na) = (b.p.len(), b.n_vars, b.n_aux);
    let side = b.normals.iter().any(|n| n.iter().any(|x| *x != 0.0));
    for q in 0..nq {
        let mut f: M<T> =
            std::array::from_fn(|i| std::array::from_fn(|j| T::cst(f64::from(u8::from(i == j)))));
        let mut x: [T; 3] = b.p[q].map(T::cst);
        for (i, &d) in ph.displacements.iter().enumerate() {
            match d {
                Coupled::Sol(v) => {
                    let d = &b.vars[q * nv + v];
                    x[i] += d.v;
                    (0..3).for_each(|j| f[i][j] += d.grad[j]);
                }
                Coupled::Aux(v) => {
                    let d = &b.aux[q * na + v];
                    x[i] = x[i] + d.v;
                    (0..3).for_each(|j| f[i][j] = f[i][j] + d.grad[j]);
                }
                Coupled::Const(_) => {}
            }
        }
        let (inverse, det) = match within {
            true => invert_within(&f, &s.geom.inv[q][..dim]),
            false => invert(&f),
        };
        // libMesh measures lines and surfaces by their metric, which has no sign
        let mut ratio = match dim < 3 && det.val() < 0.0 {
            true => -det,
            false => det,
        };
        if ratio.val() < 1e-14 || ratio.val().is_nan() {
            let given = s.geom.jxw[q] / (weights[q] * ph.coord.factor(&b.p[q]));
            let [x, y, z] = x.map(|x| short(x.val()));
            return Err(Error::new(
                ErrorKind::Step,
                format!(
                    "negative Jacobian {} at point (x,y,z)=({x}, {y}, {z}) in element {e} of the displaced mesh",
                    short(given * det.val())
                ),
            ));
        }
        let mut normal = [T::default(); 3];
        if side {
            // Nanson's formula
            let n = b.normals[q];
            let m: [T; 3] = std::array::from_fn(|j| {
                inverse[0][j] * n[0] + inverse[1][j] * n[1] + inverse[2][j] * n[2]
            });
            let length = (m[0] * m[0] + m[1] * m[1] + m[2] * m[2]).sqrt();
            ratio = ratio * length;
            normal = m.map(|m| m / length);
            b.normals[q] = normal.map(T::val);
        }
        if fixed {
            (ratio, x) = (T::cst(1.0), x.map(|x| T::cst(x.val())));
        }
        b.moved.push([x, normal]);
        if !fixed {
            ratio = ratio * ph.coord.factor_of(&x) / ph.coord.factor(&b.p[q]);
        }
        s.geom.jxw[q] *= ratio.val();
        b.p[q] = x.map(T::val);
        s.back.push(Back {
            ratio: ratio / ratio.val(),
            inverse,
        });
    }
    turn(s);
    Ok(())
}

/// Exchanges what a material reads of the two meshes, and leaves the properties.
pub(crate) fn swap_values<T>(a: &mut QpBatch<T>, b: &mut QpBatch<T>) {
    std::mem::swap(&mut a.p, &mut b.p);
    std::mem::swap(&mut a.normals, &mut b.normals);
    std::mem::swap(&mut a.vars, &mut b.vars);
    std::mem::swap(&mut a.aux, &mut b.aux);
    std::mem::swap(&mut a.grad_dots, &mut b.grad_dots);
    std::mem::swap(&mut a.moved, &mut b.moved);
}

#[cfg(test)]
mod tests {
    use super::{invert, invert_within};

    #[test]
    fn inverse_of_a_matrix() {
        let m = [[2.0, 1.0, 0.0], [0.5, 3.0, 1.0], [0.0, -1.0, 1.5]];
        let (i, det) = invert(&m);
        assert!((det - 10.25f64).abs() < 1e-14);
        for (r, row) in m.iter().enumerate() {
            for c in 0..3 {
                let x: f64 = (0..3).map(|k| row[k] * i[k][c]).sum();
                assert!((x - f64::from(u8::from(r == c))).abs() < 1e-15);
            }
        }
    }

    #[test]
    fn a_line_turned_and_stretched() {
        // the x axis goes to the diagonal of the plane x, z, with twice its length
        let c = 2.0f64.sqrt();
        let f = [[c, 0.0, 0.0], [0.0, 1.0, 0.0], [c, 0.0, 1.0]];
        let (i, ratio) = invert_within(&f, &[[3.0, 0.0, 0.0]]);
        assert!((ratio - 2.0f64).abs() < 1e-14);
        // a slope of 1 becomes one of 1/2 along the diagonal
        let g: [f64; 3] = std::array::from_fn(|j| i[0][j]);
        for (g, x) in g.iter().zip([0.25 * c, 0.0, 0.25 * c]) {
            assert!((g - x).abs() < 1e-14);
        }
    }

    #[test]
    fn all_directions_are_within_space() {
        let f = [[2.0, 1.0, 0.0], [0.5, 3.0, 1.0], [0.0, -1.0, 1.5]];
        let all = [[1.0, 0.0, 0.0], [1.0, 1.0, 0.0], [0.0, 2.0, 1.0]];
        let ((a, p), (b, q)) = (invert(&f), invert_within(&f, &all));
        assert!((p - q).abs() < 1e-13);
        assert!((0..9).all(|k| (a[k / 3][k % 3] - b[k / 3][k % 3]).abs() < 1e-14));
    }
}

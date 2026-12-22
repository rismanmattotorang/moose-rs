// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Quadrature rules. Points and weights up to the orders used by first- and second-order
//! elements follow libMesh `QGauss`, so that integrals of non-polynomial data agree with MOOSE.

use mrs_mesh::ElemType;

/// Points in reference coordinates with their weights.
#[derive(Clone, Debug, Default)]
pub struct Rule {
    pub points: Vec<[f64; 3]>,
    pub weights: Vec<f64>,
}

impl Rule {
    fn push(&mut self, p: [f64; 3], w: f64) {
        self.points.push(p);
        self.weights.push(w);
    }
}

/// Gauss-Legendre points and weights on [-1, 1], ascending.
fn gauss(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut x = -((std::f64::consts::PI * (i as f64 + 0.75)) / (n as f64 + 0.5)).cos();
            let mut dp = 1.0;
            for _ in 0..50 {
                let (mut p0, mut p1) = (1.0, x);
                for k in 2..=n {
                    let k = k as f64;
                    (p0, p1) = (p1, ((2.0 * k - 1.0) * x * p1 - (k - 1.0) * p0) / k);
                }
                dp = n as f64 * (x * p1 - p0) / (x * x - 1.0);
                let dx = p1 / dp;
                x -= dx;
                if dx.abs() < 1e-16 {
                    break;
                }
            }
            if 2 * i + 1 == n {
                x = 0.0;
            }
            (x, 2.0 / ((1.0 - x * x) * dp * dp))
        })
        .collect()
}

/// Rule that integrates polynomials of degree `order` exactly.
pub fn rule(t: ElemType, order: usize) -> Rule {
    use ElemType::*;
    let mut r = Rule::default();
    let g = gauss(order / 2 + 1);
    match t.linear() {
        Point => r.push([0.0; 3], 1.0),
        Edge2 => g.iter().for_each(|&(x, w)| r.push([x, 0.0, 0.0], w)),
        Quad4 => {
            for &(y, wy) in &g {
                for &(x, wx) in &g {
                    r.push([x, y, 0.0], wx * wy);
                }
            }
        }
        Hex8 => {
            for &(z, wz) in &g {
                for &(y, wy) in &g {
                    for &(x, wx) in &g {
                        r.push([x, y, z], wx * wy * wz);
                    }
                }
            }
        }
        Tri3 => triangle(&mut r, order),
        _ => tetrahedron(&mut r, order),
    }
    r
}

/// Symmetric orbit of a point with two equal barycentric coordinates.
fn orbit3(r: &mut Rule, a: f64, w: f64) {
    let b = 1.0 - 2.0 * a;
    for p in [[a, a, 0.0], [a, b, 0.0], [b, a, 0.0]] {
        r.push(p, w);
    }
}

#[allow(clippy::excessive_precision)]
fn triangle(r: &mut Rule, order: usize) {
    const T: f64 = 1.0 / 3.0;
    match order {
        0 | 1 => r.push([T, T, 0.0], 0.5),
        2 => {
            const S: f64 = 1.0 / 6.0;
            for p in [[2.0 * T, S, 0.0], [S, 2.0 * T, 0.0], [S, S, 0.0]] {
                r.push(p, S);
            }
        }
        3 => {
            let (a, b) = (
                1.5505102572168219018027159252941e-01,
                6.4494897427831780981972840747059e-01,
            );
            let (wa, wb) = (
                1.5902069087198858469718450103758e-01,
                9.0979309128011415302815498962418e-02,
            );
            r.push([a, 1.7855872826361642311703513337422e-01, 0.0], wa);
            r.push([b, 7.5031110222608118177475598324603e-02, 0.0], wb);
            r.push([a, 6.6639024601470138670269327409637e-01, 0.0], wa);
            r.push([b, 2.8001991549907407200279599420481e-01, 0.0], wb);
        }
        4 => {
            orbit3(
                r,
                4.4594849091596488631832925388305199e-01,
                1.1169079483900573284750350421656140e-01,
            );
            orbit3(
                r,
                9.1576213509770743459571463402201508e-02,
                5.4975871827660933819163162450105264e-02,
            );
        }
        5 => {
            let s = 15f64.sqrt();
            r.push([T, T, 0.0], 9.0 / 80.0);
            orbit3(r, 2.0 / 7.0 + s / 21.0, 31.0 / 480.0 + s / 2400.0);
            orbit3(r, 2.0 / 7.0 - s / 21.0, 31.0 / 480.0 - s / 2400.0);
        }
        _ => {
            // collapsed tensor rule; one extra degree for the Jacobian (1 - v)
            let g = gauss(order.div_ceil(2) + 1);
            for &(v, wv) in &g {
                for &(u, wu) in &g {
                    let (u, v) = (0.5 * (u + 1.0), 0.5 * (v + 1.0));
                    r.push([u * (1.0 - v), v, 0.0], 0.25 * wu * wv * (1.0 - v));
                }
            }
        }
    }
}

fn tetrahedron(r: &mut Rule, order: usize) {
    let corner = |r: &mut Rule, a: f64, b: f64, w: f64| {
        for p in [[a, b, b], [b, a, b], [b, b, a], [b, b, b]] {
            r.push(p, w);
        }
    };
    match order {
        0 | 1 => r.push([0.25; 3], 1.0 / 6.0),
        2 => {
            let b = 0.25 * (1.0 - 5f64.sqrt() / 5.0);
            corner(r, 1.0 - 3.0 * b, b, 1.0 / 24.0);
        }
        3 => {
            r.push([0.25; 3], -2.0 / 15.0);
            corner(r, 0.5, 1.0 / 6.0, 0.075);
        }
        _ => {
            // collapsed tensor rule; two extra degrees for the Jacobian (1 - v)(1 - w)^2
            let g = gauss(order.div_ceil(2) + 2);
            for &(w, ww) in &g {
                for &(v, wv) in &g {
                    for &(u, wu) in &g {
                        let [u, v, w] = [u, v, w].map(|x| 0.5 * (x + 1.0));
                        let jac = (1.0 - v) * (1.0 - w) * (1.0 - w);
                        r.push(
                            [u * (1.0 - v) * (1.0 - w), v * (1.0 - w), w],
                            0.125 * wu * wv * ww * jac,
                        );
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fact(n: usize) -> f64 {
        (1..=n).map(|k| k as f64).product()
    }
    /// Exact integral of x^a y^b z^c over the reference element.
    fn exact(t: ElemType, e: [usize; 3]) -> f64 {
        let d = t.dim();
        match t {
            ElemType::Tri3 | ElemType::Tet4 => {
                e[..d].iter().map(|&k| fact(k)).product::<f64>()
                    / fact(e[..d].iter().sum::<usize>() + d)
            }
            _ => e[..d]
                .iter()
                .map(|&k| {
                    if k % 2 == 1 {
                        0.0
                    } else {
                        2.0 / (k + 1) as f64
                    }
                })
                .product(),
        }
    }

    #[test]
    fn rules_are_exact_to_their_order() {
        use ElemType::*;
        for t in [Edge2, Tri3, Quad4, Tet4, Hex8] {
            for order in 0..=9 {
                let r = rule(t, order);
                for a in 0..=order {
                    for b in 0..=(if t.dim() > 1 { order - a } else { 0 }) {
                        for c in 0..=(if t.dim() > 2 { order - a - b } else { 0 }) {
                            let q: f64 = r
                                .points
                                .iter()
                                .zip(&r.weights)
                                .map(|(p, w)| {
                                    w * p[0].powi(a as i32)
                                        * p[1].powi(b as i32)
                                        * p[2].powi(c as i32)
                                })
                                .sum();
                            let x = exact(t, [a, b, c]);
                            assert!(
                                (q - x).abs() < 1e-13,
                                "{t:?} order {order} x^{a}y^{b}z^{c}: {q} {x}"
                            );
                        }
                    }
                }
            }
        }
    }
}

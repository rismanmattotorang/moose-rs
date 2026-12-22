// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Quadrature rules. Points and weights follow libMesh `QGauss`, so that integrals of
//! non-polynomial data agree with MOOSE, but triangles above order 9 and tetrahedra above order 8
//! use products of one-dimensional rules.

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

/// Gauss-Jacobi points and weights on [0, 1] for the weight `(1 - x)^alpha`, ascending.
fn jacobi(n: usize, alpha: u8) -> Vec<(f64, f64)> {
    let al = f64::from(alpha);
    // the polynomial on [-1, 1] and its derivative
    let eval = |x: f64| {
        let (mut p0, mut p1) = (0.0, 1.0);
        for k in 1..=n {
            let k = k as f64;
            let m = 2.0 * k + al;
            let next = (m - 1.0) * (m * (m - 2.0) * x + al * al) * p1
                - 2.0 * (k + al - 1.0) * (k - 1.0) * m * p0;
            (p0, p1) = (p1, next / (2.0 * k * (k + al) * (m - 2.0)));
        }
        let (n, m) = (n as f64, 2.0 * n as f64 + al);
        let d = n * (al - m * x) * p1 + 2.0 * (n + al) * n * p0;
        (p1, d / (m * (1.0 - x * x)))
    };
    let mut roots: Vec<f64> = Vec::new();
    for (guess, _) in gauss(n) {
        let mut x = guess;
        for _ in 0..100 {
            let (p, d) = eval(x);
            // divides out the roots found before
            let found: f64 = roots.iter().map(|r| 1.0 / (x - r)).sum();
            let dx = p / (d - p * found);
            x -= dx;
            if dx.abs() < 1e-15 {
                break;
            }
        }
        roots.push(x);
    }
    roots.sort_by(f64::total_cmp);
    (roots.into_iter())
        .map(|x| (0.5 * (x + 1.0), 1.0 / ((1.0 - x * x) * eval(x).1.powi(2))))
        .collect()
}

/// Rule without negative weights that integrates polynomials of degree `order` exactly.
pub fn positive_rule(t: ElemType, order: usize) -> Rule {
    let mut r = Rule::default();
    match (t.linear(), order) {
        // the rule of order 5 is positive and has fewer points
        (ElemType::Tet4, 4) => tetrahedron(&mut r, 5),
        (ElemType::Tet4, 3 | 7..) => conical_tetrahedron(&mut r, order),
        _ => return rule(t, order),
    }
    r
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
        Prism6 => {
            let mut flat = Rule::default();
            triangle(&mut flat, order);
            for &(z, wz) in &g {
                for (p, w) in flat.points.iter().zip(&flat.weights) {
                    r.push([p[0], p[1], z], w * wz);
                }
            }
        }
        Pyramid5 => {
            let up = jacobi(order / 2 + 1, 2);
            for &(x, wx) in &g {
                for &(y, wy) in &g {
                    for &(z, wz) in &up {
                        r.push([(1.0 - z) * x, (1.0 - z) * y, z], wx * wy * wz);
                    }
                }
            }
        }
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

fn orbit6(r: &mut Rule, a: f64, b: f64, w: f64) {
    let c = 1.0 - a - b;
    for (x, y) in [(a, b), (b, a), (a, c), (c, a), (b, c), (c, b)] {
        r.push([x, y, 0.0], w);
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
        6 => {
            orbit3(
                r,
                2.4928674517091042129163855310701908e-01,
                5.8393137863189683012644805692789721e-02,
            );
            orbit3(
                r,
                6.3089014491502228340331602870819157e-02,
                2.5422453185103408460468404553434492e-02,
            );
            orbit6(
                r,
                3.1035245103378440541660773395655215e-01,
                6.3650249912139864723014259441204970e-01,
                4.1425537809186787596776728210221227e-02,
            );
        }
        7 => {
            for [a, b, w] in [
                [
                    6.2382265094402118173683000996350e-02,
                    6.7517867073916085442557131050869e-02,
                    2.6517028157436251428754180460739e-02,
                ],
                [
                    5.5225456656926611737479190275645e-02,
                    3.2150249385198182266630784919920e-01,
                    4.3881408714446055036769903139288e-02,
                ],
                [
                    3.4324302945097146469630642483938e-02,
                    6.6094919618673565761198031019780e-01,
                    2.8775042784981585738445496900219e-02,
                ],
                [
                    5.1584233435359177925746338682643e-01,
                    2.7771616697639178256958187139372e-01,
                    6.7493187009802774462697086166421e-02,
                ],
            ] {
                let c = 1.0 - a - b;
                for (x, y) in [(a, b), (c, a), (b, c)] {
                    r.push([x, y, 0.0], w);
                }
            }
        }
        8 => {
            r.push([T, T, 0.0], 7.2157803838893584125545555244532310e-02);
            orbit3(
                r,
                4.5929258829272315602881551449416932e-01,
                4.7545817133642312396948052194292159e-02,
            );
            orbit3(
                r,
                1.7056930775176020662229350149146450e-01,
                5.1608685267359125140895775146064515e-02,
            );
            orbit3(
                r,
                5.0547228317030975458423550596598947e-02,
                1.6229248811599040155462964170890299e-02,
            );
            orbit6(
                r,
                2.6311282963463811342178578628464359e-01,
                7.2849239295540428124100037917606196e-01,
                1.3615157087217497132422345036954462e-02,
            );
        }
        9 => {
            r.push([T, T, 0.0], 4.8567898141399416909620991253644315e-02);
            orbit3(
                r,
                4.8968251919873762778370692483619280e-01,
                1.5667350113569535268427415643604658e-02,
            );
            orbit3(
                r,
                4.4729513394452709865106589966276365e-02,
                1.2788837829349015630839399279499912e-02,
            );
            orbit3(
                r,
                4.3708959149293663726993036443535497e-01,
                3.8913770502387139658369678149701978e-02,
            );
            orbit3(
                r,
                1.8820353561903273024096128046733557e-01,
                3.9823869463605126516445887132022637e-02,
            );
            orbit6(
                r,
                2.2196298916076569567510252769319107e-01,
                7.4119859878449802069007987352342383e-01,
                2.1641769688644688644688644688644689e-02,
            );
        }
        _ => {
            let n = order / 2 + 1;
            for (u, wu) in unit(n) {
                for (s, ws) in jacobi(n, 1) {
                    r.push([s, u * (1.0 - s), 0.0], wu * ws);
                }
            }
        }
    }
}

/// Gauss-Legendre rule on [0, 1].
fn unit(n: usize) -> Vec<(f64, f64)> {
    (gauss(n).iter())
        .map(|&(x, w)| (0.5 * (x + 1.0), 0.5 * w))
        .collect()
}

/// `QConical` for tetrahedra.
fn conical_tetrahedron(r: &mut Rule, order: usize) {
    let n = order / 2 + 1;
    let (along, first, second) = (unit(n), jacobi(n, 1), jacobi(n, 2));
    for &(u, wu) in &along {
        for &(s, ws) in &first {
            for &(t, wt) in &second {
                let rest = 1.0 - t;
                r.push([t, s * rest, u * (1.0 - s) * rest], wu * ws * wt);
            }
        }
    }
}

/// `QGauss::keast_rule`: rows of coordinates and a weight, permuted by the pattern of zeros.
fn keast(r: &mut Rule, rows: &[[f64; 4]]) {
    for &[a, b, c, w] in rows {
        let points: &[[f64; 3]] = match (b != 0.0, c != 0.0) {
            (false, false) => &[[a, a, a]],
            (true, false) => &[[a, b, b], [b, a, b], [b, b, a], [b, b, b]],
            (false, true) => &[
                [a, a, c],
                [a, c, c],
                [c, c, a],
                [c, a, c],
                [c, a, a],
                [a, c, a],
            ],
            (true, true) => &[
                [a, a, b],
                [a, a, c],
                [b, a, a],
                [c, a, a],
                [a, b, a],
                [a, c, a],
                [a, b, c],
                [a, c, b],
                [b, a, c],
                [b, c, a],
                [c, a, b],
                [c, b, a],
            ],
        };
        points.iter().for_each(|&p| r.push(p, w));
    }
}

#[allow(clippy::excessive_precision)]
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
        4 => keast(
            r,
            &[
                [
                    0.250000000000000000e+00,
                    0.0,
                    0.0,
                    -0.131555555555555556e-01,
                ],
                [
                    0.785714285714285714e+00,
                    0.714285714285714285e-01,
                    0.0,
                    0.762222222222222222e-02,
                ],
                [
                    0.399403576166799219e+00,
                    0.0,
                    0.100596423833200785e+00,
                    0.248888888888888889e-01,
                ],
            ],
        ),
        5 => {
            for (a, w) in [
                (0.31088591926330060980, 0.018781320953002641800),
                (0.092735250310891226402, 0.012248840519393658257),
            ] {
                let b = 1.0 - 3.0 * a;
                for p in [[a, a, a], [a, b, a], [b, a, a], [a, a, b]] {
                    r.push(p, w);
                }
            }
            let (a, w) = (0.045503704125649649492, 0.0070910034628469110730);
            let b = 0.5 * (1.0 - 2.0 * a);
            for p in [
                [b, b, a],
                [b, a, a],
                [a, a, b],
                [a, b, a],
                [b, a, b],
                [a, b, b],
            ] {
                r.push(p, w);
            }
        }
        6 => keast(
            r,
            &[
                [
                    0.356191386222544953e+00,
                    0.214602871259151684e+00,
                    0.0,
                    0.00665379170969464506e+00,
                ],
                [
                    0.877978124396165982e+00,
                    0.0406739585346113397e+00,
                    0.0,
                    0.00167953517588677620e+00,
                ],
                [
                    0.0329863295731730594e+00,
                    0.322337890142275646e+00,
                    0.0,
                    0.00922619692394239843e+00,
                ],
                [
                    0.0636610018750175299e+00,
                    0.269672331458315867e+00,
                    0.603005664791649076e+00,
                    0.00803571428571428248e+00,
                ],
            ],
        ),
        7 | 8 => keast(
            r,
            &[
                [
                    0.250000000000000000e+00,
                    0.0,
                    0.0,
                    -0.393270066412926145e-01,
                ],
                [
                    0.617587190300082967e+00,
                    0.127470936566639015e+00,
                    0.0,
                    0.408131605934270525e-02,
                ],
                [
                    0.903763508822103123e+00,
                    0.320788303926322960e-01,
                    0.0,
                    0.658086773304341943e-03,
                ],
                [
                    0.497770956432810185e-01,
                    0.0,
                    0.450222904356718978e+00,
                    0.438425882512284693e-02,
                ],
                [
                    0.183730447398549945e+00,
                    0.0,
                    0.316269552601450060e+00,
                    0.138300638425098166e-01,
                ],
                [
                    0.231901089397150906e+00,
                    0.229177878448171174e-01,
                    0.513280033360881072e+00,
                    0.424043742468372453e-02,
                ],
                [
                    0.379700484718286102e-01,
                    0.730313427807538396e+00,
                    0.193746475248804382e+00,
                    0.223873973961420164e-02,
                ],
            ],
        ),
        // Grundmann-Moller rules in libMesh
        _ => conical_tetrahedron(r, order),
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
            ElemType::Prism6 => exact(ElemType::Tri3, e) * exact(ElemType::Edge2, [e[2], 0, 0]),
            ElemType::Pyramid5 => {
                let base = exact(ElemType::Quad4, e);
                let n = e[0] + e[1] + 2;
                base * fact(e[2]) * fact(n) / fact(e[2] + n + 1)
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
        for t in [Edge2, Tri3, Quad4, Tet4, Hex8, Prism6, Pyramid5] {
            for order in 0..=12 {
                let (r, plus) = (rule(t, order), positive_rule(t, order));
                assert!(plus.weights.iter().all(|&w| w > 0.0));
                for a in 0..=order {
                    for b in 0..=(if t.dim() > 1 { order - a } else { 0 }) {
                        for c in 0..=(if t.dim() > 2 { order - a - b } else { 0 }) {
                            for r in [&r, &plus] {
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
}

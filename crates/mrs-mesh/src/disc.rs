// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Quarter of concentric circles, with or without an enclosing square, after MOOSE's
//! `ConcentricCircleMeshGenerator`.

use crate::ElemType::Quad4;
use crate::{Mesh, Point};
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

pub struct Disc {
    /// Sectors in the quarter; even and positive.
    pub sectors: usize,
    /// Radii of the circles from the inside.
    pub radii: Vec<f64>,
    /// Rings of elements in each circle, and in the square if there is one.
    pub rings: Vec<usize>,
    /// Width of the enclosing square.
    pub pitch: Option<f64>,
    /// Choose the radii such that the polygons have the areas of the circles.
    pub keep_volumes: bool,
}

impl Disc {
    /// Radii of all rings.
    fn all_radii(&self) -> Vec<f64> {
        let half = self.sectors / 2;
        let mut all = Vec::new();
        for (j, &r) in self.radii.iter().enumerate() {
            let n = self.rings[j];
            for i in 0..n {
                all.push(if j == 0 {
                    r / (half + n) as f64 * (i + half + 1) as f64
                } else {
                    let below = self.radii[j - 1];
                    below + (r - below) / n as f64 * (i + 1) as f64
                });
            }
        }
        if self.keep_volumes {
            let sine = (FRAC_PI_2 / self.sectors as f64).sin();
            let (mut circle, mut polygon) = (0.0, 0.0_f64);
            for r in &mut all {
                let area = PI * (*r * *r - circle * circle);
                circle = *r;
                polygon = (area / sine / self.sectors as f64 / 2.0 + polygon * polygon).sqrt();
                *r = polygon;
            }
        }
        all
    }
}

/// The first quadrant. Boundaries are 1 at x = 0, 2 at y = 0 and 3 at the outer circle, or 3 at
/// the right and 4 at the top of the square. Blocks count from 1 at the centre.
pub fn quarter_disc(d: &Disc) -> Mesh {
    let n = d.sectors;
    let half = n / 2;
    let radii = d.all_radii();
    let circles = radii.len();
    let step = FRAC_PI_2 / n as f64;
    let mut m = Mesh::new(2);

    // the square at the centre
    let xx = radii[0] / (half + 1) as f64 * n as f64 / 2.0;
    let corner = xx * 2.0_f64.sqrt() / 2.0;
    for i in 0..=half {
        let fx = i as f64 / (n as f64 / 2.0);
        for j in 0..=half {
            let fy = j as f64 / (n as f64 / 2.0);
            m.nodes.push([
                xx * fx * (1.0 - fy) + corner * fx * fy,
                xx * fy * (1.0 - fx) + corner * fx * fy,
                0.0,
            ]);
        }
    }
    for &r in &radii {
        for k in 0..=n {
            let a = k as f64 * step;
            m.nodes.push([r * a.cos(), r * a.sin(), 0.0]);
        }
    }

    let mut sides: [Vec<(u32, u8)>; 4] = Default::default();
    // adds an element with its sides, each with the number of its boundary
    let mut add = |m: &mut Mesh, conn: [usize; 4], block: usize, on: &[(u8, usize)]| {
        let e = m.n_elems() as u32;
        for &(s, id) in on {
            sides[id - 1].push((e, s));
        }
        m.add_elem(Quad4, &conn.map(|n| n as u32), block as i32);
    };
    let only = |c: bool, x: (u8, usize)| c.then_some(x);

    // elements of the square, then those between it and the first circle
    let row = half + 1;
    for i in 0..half {
        for j in 0..half {
            let k = i * row + j;
            let on: Vec<_> = [only(i == 0, (3, 1)), only(j == 0, (0, 2))]
                .into_iter()
                .flatten()
                .collect();
            add(&mut m, [k, k + row, k + row + 1, k + 1], 1, &on);
        }
    }
    let circle = row * row;
    let outermost = d.pitch.is_none() && circles == 1;
    for j in 0..half {
        let k = half * row + j;
        let on: Vec<_> = [only(j == 0, (0, 2)), only(outermost, (1, 3))]
            .into_iter()
            .flatten()
            .collect();
        add(&mut m, [k, circle + j, circle + j + 1, k + 1], 1, &on);
    }
    for i in (1..=half).rev() {
        let k = i * row + half;
        let a = circle + half + (half - i);
        let on: Vec<_> = [only(i == 1, (2, 1)), only(outermost, (1, 3))]
            .into_iter()
            .flatten()
            .collect();
        add(&mut m, [k, a, a + 1, k - row], 1, &on);
    }

    // the other rings
    let mut block_of = Vec::new();
    for (j, &count) in d.rings[..d.radii.len()].iter().enumerate() {
        block_of.extend(std::iter::repeat_n(j + 1, count));
    }
    for ring in 1..circles {
        for j in 0..n {
            let k = circle + (ring - 1) * (n + 1) + j;
            let outer = d.pitch.is_none() && ring + 1 == circles;
            let on: Vec<_> = [
                only(j == 0, (0, 2)),
                only(j + 1 == n, (2, 1)),
                only(outer, (1, 3)),
            ]
            .into_iter()
            .flatten()
            .collect();
            add(
                &mut m,
                [k, k + n + 1, k + n + 2, k + 1],
                block_of[ring],
                &on,
            );
        }
    }
    if let Some(pitch) = d.pitch {
        square(
            &mut m,
            d,
            pitch / 2.0,
            circles,
            radii[circles - 1],
            step,
            &mut add,
        );
    }
    for (id, set) in (1..).zip(sides) {
        if !set.is_empty() {
            m.side_sets.insert(id, set);
        }
    }
    m
}

type Add<'a> = dyn FnMut(&mut Mesh, [usize; 4], usize, &[(u8, usize)]) + 'a;

/// The part between the outer circle and the square.
fn square(m: &mut Mesh, d: &Disc, w: f64, circles: usize, r: f64, step: f64, add: &mut Add) {
    let (n, half) = (d.sectors, d.sectors / 2);
    let rings = d.rings[d.rings.len() - 1];
    let block = d.rings.len();
    let all = (half + rings + 1) as f64;
    let mix = |a: Point, b: Point, j: usize| -> Point {
        let (j, n) = (j as f64, (rings + 1) as f64);
        std::array::from_fn(|k| ((n - j) * a[k] + j * b[k]) / n)
    };
    let on_circle = |a: f64| [r * a.cos(), r * a.sin(), 0.0];
    let first = m.nodes.len();
    for i in 0..=half {
        let a = [w * i as f64 / all, w, 0.0];
        let b = on_circle(FRAC_PI_2 - i as f64 * step);
        for j in 0..=rings {
            m.nodes.push(mix(a, b, j));
        }
    }
    for i in 1..=rings + 1 {
        let a = [w * (i + half) as f64 / all, w, 0.0];
        let b = mix(on_circle(FRAC_PI_4), [w, w * half as f64 / all, 0.0], i);
        for j in 0..=rings + 1 {
            m.nodes.push(mix(a, b, j));
        }
    }
    for i in 1..=half {
        let a = [w, w * (half - i) as f64 / all, 0.0];
        let b = on_circle(FRAC_PI_4 - i as f64 * step);
        for j in 0..=rings {
            m.nodes.push(mix(a, b, j));
        }
    }
    if rings == 0 {
        return;
    }
    // first nodes of the last circle, of the part at the corner and of the part below it; the
    // elements are in MOOSE's order
    let ring = (half + 1) * (half + 1) + (circles - 1) * (n + 1);
    let corner = first + (half + 1) * (rings + 1);
    let below = corner + (rings + 1) * (rings + 2);
    let (short, long) = (rings + 1, rings + 2);
    let bottom = |c: bool| -> &'static [(u8, usize)] { if c { &[(1, 2)] } else { &[] } };
    for i in 0..=half {
        for j in 0..rings {
            let k = first + i * short + j;
            let on = [(3, 4), (0, 1)];
            let on = &on[usize::from(j > 0)..1 + usize::from(i == 0)];
            add(m, [k, k + 1, k + short + 1, k + short], block, on);
        }
    }
    for i in 0..rings {
        for j in 0..short {
            let k = corner + i * long + j;
            let on = [(2, 4), (1, 3)];
            let on = &on[usize::from(j > 0)..1 + usize::from(i + 1 == rings)];
            add(m, [k + 1, k + long + 1, k + long, k], block, on);
        }
    }
    let k = first + half * short + rings;
    add(m, [k + long, k + short, k, ring + half], block, &[]);
    for i in 0..half {
        let k = k - i * short;
        let on: &[_] = if i + 1 == half { &[(1, 1)] } else { &[] };
        let c = ring + half + i;
        add(m, [k, k - short, c + 1, c], block, on);
    }
    let k = below + rings;
    let c = ring + half;
    add(m, [c, c - 1, k, corner + short], block, bottom(n == 2));
    for i in 1..half {
        let k = k + i * short;
        let on: &[_] = if i + 1 == half { &[(0, 2)] } else { &[] };
        add(m, [c - 1 - i, k, k - short, c - i], block, on);
    }
    let k = below - 1;
    let on = [(2, 3), (1, 2)];
    let on = &on[..1 + usize::from(n == 2)];
    add(m, [k - long, k + 2, k + 1, k], block, on);
    for i in 1..rings {
        let k = below - 1 - i * long;
        let c = below + i;
        add(m, [k - long, c + 1, c, k], block, bottom(n == 2));
    }
    for i in 0..half - 1 {
        for j in 0..rings {
            let k = below + i * short + j;
            let on = [(3, 3), (2, 2)];
            let on = &on[usize::from(j > 0)..1 + usize::from(i + 2 == half)];
            add(m, [k, k + 1, k + short + 1, k + short], block, on);
        }
    }
}

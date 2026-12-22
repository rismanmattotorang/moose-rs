// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Closed surfaces of triangles and what lies inside of them (`TriangleManifold`).

use crate::{ElemType, Mesh, Point};
use mrs_core::{Error, Result};

fn sub(a: Point, b: Point) -> Point {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn dot(a: Point, b: Point) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn norm(a: Point) -> f64 {
    dot(a, a).sqrt()
}

/// Distance of a point from the segment between `a` and `b`.
fn to_segment(x: Point, a: Point, b: Point) -> f64 {
    let (along, d) = (sub(b, a), sub(x, a));
    let length = dot(along, along);
    let t = match length > 0.0 {
        true => (dot(d, along) / length).clamp(0.0, 1.0),
        false => 0.0,
    };
    norm([0, 1, 2].map(|k| d[k] - t * along[k]))
}

/// Distance of a point from a triangle.
fn to_triangle(x: Point, [a, b, c]: [Point; 3]) -> f64 {
    let n = cross(sub(b, a), sub(c, a));
    let over = [(a, b), (b, c), (c, a)]
        .iter()
        .all(|&(a, b)| dot(cross(sub(b, a), sub(x, a)), n) >= 0.0);
    if over && norm(n) > 0.0 {
        return (dot(sub(x, a), n) / norm(n)).abs();
    }
    let edges = [(a, b), (b, c), (c, a)].map(|(a, b)| to_segment(x, a, b));
    edges.into_iter().fold(f64::INFINITY, f64::min)
}

/// What a ray does to a triangle.
enum Ray {
    Misses,
    Hits,
    /// Too close to an edge or to the start to tell.
    Grazes,
}

/// A closed surface.
pub struct ClosedSurface {
    triangles: Vec<[Point; 3]>,
    tolerance: f64,
    lo: Point,
    hi: Point,
    /// Triangles over the cells of a grid in the last two coordinates.
    grid: Vec<Vec<u32>>,
    cells: [usize; 2],
}

impl ClosedSurface {
    /// Takes a mesh of triangles, each of which must have a neighbour at every side.
    pub fn new(m: &Mesh, tolerance: f64) -> Result<Self> {
        let mut wrong = Vec::new();
        if m.n_elems() == 0 {
            wrong.push("- The surface mesh was empty\n\n");
        }
        if m.types.iter().any(|t| *t != ElemType::Tri3) {
            wrong.push("- At least one non-Tri3 element was found.\n\n");
        }
        let near = m.neighbors();
        if near.iter().flatten().any(Option::is_none) {
            wrong.push("- At least one triangle without three neighbors was found.\n\n");
        }
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for x in m.conn.iter().map(|&n| m.nodes[n as usize]) {
            for k in 0..3 {
                lo[k] = lo[k].min(x[k]);
                hi[k] = hi[k].max(x[k]);
            }
        }
        if wrong.is_empty() {
            let d = sub(hi, lo);
            let small = (d[0] * d[1] + d[0] * d[2] + d[1] * d[2]) * 1e-12;
            let triangles = (0..m.n_elems()).map(|e| Self::triangle(m, e));
            let area = |[a, b, c]: [Point; 3]| 0.5 * norm(cross(sub(b, a), sub(c, a)));
            if triangles.map(area).any(|a| a < small) {
                wrong.push("- At least one input triangle is degenerate, with near-zero area relative to the manifold.\n");
            }
            if d.contains(&0.0) {
                wrong
                    .push("- Mesh is degenerate, with zero thickness in at least one direction.\n");
            }
            if !orientable(m, &near) {
                wrong.push("- At least one triangle neighbor with an inconsistent orientation was found.\n");
            }
        }
        if !wrong.is_empty() {
            return Err(Error::input(format!(
                "The inputted surface mesh cannot be treated as manifold for the following reasons:\n{}",
                wrong.concat()
            )));
        }
        let triangles: Vec<_> = (0..m.n_elems()).map(|e| Self::triangle(m, e)).collect();
        let side = (triangles.len() as f64).sqrt().ceil() as usize;
        let mut s = Self {
            cells: [side.min(512); 2],
            grid: vec![Vec::new(); side.min(512).pow(2)],
            triangles,
            tolerance,
            lo,
            hi,
        };
        for (t, x) in s.triangles.iter().enumerate() {
            let range = |k: usize| {
                let of = |x: &Point| s.cell(k, x[k + 1]);
                let c = [of(&x[0]), of(&x[1]), of(&x[2])];
                c[0].min(c[1]).min(c[2])..=c[0].max(c[1]).max(c[2])
            };
            let (rows, columns) = (range(0), range(1));
            for i in rows {
                for j in columns.clone() {
                    s.grid[i * s.cells[1] + j].push(t as u32);
                }
            }
        }
        Ok(s)
    }

    fn triangle(m: &Mesh, e: usize) -> [Point; 3] {
        let v = m.elem(e);
        [v[0], v[1], v[2]].map(|n| m.nodes[n as usize])
    }
    /// Cell of the grid along coordinate `k + 1`.
    fn cell(&self, k: usize, x: f64) -> usize {
        let part = (x - self.lo[k + 1]) / (self.hi[k + 1] - self.lo[k + 1]);
        ((part * self.cells[k] as f64).max(0.0) as usize).min(self.cells[k] - 1)
    }

    /// Whether a point is inside of the surface or on it.
    pub fn contains(&self, x: Point) -> bool {
        let tol = self.tolerance;
        if (0..3).any(|k| x[k] < self.lo[k] - tol || x[k] > self.hi[k] + tol) {
            return false;
        }
        // the cells around the point hold every triangle that is close enough
        let range = |k: usize| self.cell(k, x[k + 1] - tol)..=self.cell(k, x[k + 1] + tol);
        for i in range(0) {
            for j in range(1) {
                let mut near = self.grid[i * self.cells[1] + j].iter();
                if near.any(|&t| to_triangle(x, self.triangles[t as usize]) <= tol) {
                    return true;
                }
            }
        }
        let cell = self.cell(0, x[1]) * self.cells[1] + self.cell(1, x[2]);
        let along = self.grid[cell].iter().map(|&t| t as usize);
        if let Some(inside) = self.parity(x, [1.0, 0.0, 0.0], along) {
            return inside;
        }
        // MOOSE adds up solid angles where the ray meets an edge; another ray tells the same
        let mut turned = (1..64).map(|k| {
            let a = f64::from(k);
            let ray = [(1.3 * a).cos(), (2.1 * a).sin(), (0.7 * a).cos()];
            let length = norm(ray);
            ray.map(|r| r / length)
        });
        turned
            .find_map(|ray| self.parity(x, ray, 0..self.triangles.len()))
            .unwrap_or(false)
    }

    /// Whether a ray crosses the surface an odd number of times; nothing if it grazes it.
    fn parity(&self, x: Point, ray: Point, of: impl Iterator<Item = usize>) -> Option<bool> {
        let mut odd = false;
        for t in of {
            match self.meets(x, ray, self.triangles[t]) {
                Ray::Misses => {}
                Ray::Hits => odd = !odd,
                Ray::Grazes => return None,
            }
        }
        Some(odd)
    }

    fn meets(&self, x: Point, ray: Point, [a, b, c]: [Point; 3]) -> Ray {
        let (ab, ac) = (sub(b, a), sub(c, a));
        let h = cross(ray, ac);
        let det = dot(ab, h);
        let size = norm(ab).max(norm(ac));
        let s = sub(x, a);
        let q = cross(s, ab);
        // a ray in the plane of the triangle may run along it
        if det.abs() <= self.tolerance * size {
            let n = cross(ab, ac);
            let off = dot(s, n).abs() / norm(n);
            return if off <= self.tolerance {
                Ray::Grazes
            } else {
                Ray::Misses
            };
        }
        let [u, v, t] = [dot(s, h), dot(ray, q), dot(ac, q)].map(|x| x / det);
        let at = [0, 1, 2].map(|k| x[k] + t * ray[k]);
        let edges = [(a, b), (b, c), (c, a)].map(|(a, b)| to_segment(at, a, b));
        if t > -self.tolerance && edges.iter().any(|&d| d <= self.tolerance) {
            return Ray::Grazes;
        }
        match u >= 0.0 && v >= 0.0 && u + v <= 1.0 && t >= 0.0 {
            true => Ray::Hits,
            false => Ray::Misses,
        }
    }
}

/// Whether the triangles can be turned so that neighbours agree.
fn orientable(m: &Mesh, near: &[Vec<Option<u32>>]) -> bool {
    let mut turned: Vec<Option<bool>> = vec![None; m.n_elems()];
    for first in 0..m.n_elems() {
        if turned[first].is_some() {
            continue;
        }
        turned[first] = Some(false);
        let mut stack = vec![first];
        while let Some(e) = stack.pop() {
            let v = m.elem(e);
            for (s, o) in near[e].iter().enumerate() {
                let Some(o) = o.map(|o| o as usize) else {
                    continue;
                };
                // neighbours that agree have the common edge the other way round
                let (a, b) = (v[s], v[(s + 1) % 3]);
                let w = m.elem(o);
                let same = (0..3).any(|k| w[k] == a && w[(k + 1) % 3] == b);
                let wanted = turned[e].map(|t| t ^ same);
                match turned[o] {
                    None => {
                        turned[o] = wanted;
                        stack.push(o);
                    }
                    t if t != wanted => return false,
                    _ => {}
                }
            }
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The surface of a cube of side 2 around the origin, with some triangles the wrong way.
    fn cube() -> Mesh {
        let mut m = Mesh::new(2);
        m.nodes = (0..8)
            .map(|i| [i & 1, i >> 1 & 1, i >> 2].map(|b| f64::from(b) * 2.0 - 1.0))
            .collect();
        for [a, b, c, d] in [
            [0, 1, 3, 2],
            [4, 5, 7, 6],
            [0, 1, 5, 4],
            [2, 3, 7, 6],
            [0, 2, 6, 4],
            [1, 3, 7, 5],
        ] {
            m.add_elem(ElemType::Tri3, &[a, b, c], 0);
            m.add_elem(ElemType::Tri3, &[a, c, d], 0);
        }
        m
    }

    #[test]
    fn inside_of_a_cube() {
        let s = ClosedSurface::new(&cube(), 1e-10).unwrap();
        // the first ray meets a diagonal for some of these, and a corner or an edge for others
        for i in -6..=6 {
            for j in -6..=6 {
                for k in -6..=6 {
                    let x = [i, j, k].map(|i| f64::from(i) * 0.25);
                    let inside = x.iter().all(|x| x.abs() <= 1.0);
                    assert_eq!(s.contains(x), inside, "{x:?}");
                }
            }
        }
        assert!(s.contains([1.0 + 1e-11, 0.3, 0.2]));
        assert!(!s.contains([1.0 + 1e-9, 0.3, 0.2]));
    }

    #[test]
    fn open_surfaces_are_refused() {
        let mut m = cube();
        m.types.pop();
        m.offsets.pop();
        m.subdomain.pop();
        m.conn.truncate(33);
        let e = ClosedSurface::new(&m, 1e-10).err().unwrap().to_string();
        assert!(e.contains("without three neighbors"), "{e}");
    }
}

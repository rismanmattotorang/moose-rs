// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Search for the elements that contain a point.

use crate::inverse_map;
use mrs_mesh::{ElemType, Mesh, Point};

/// Nodes of element `e` and the reference coordinates of a point in it, if it is there.
pub fn locate(mesh: &Mesh, e: usize, at: Point) -> Option<(Vec<Point>, [f64; 3])> {
    locate_within(mesh, e, at, 1e-8)
}

/// The same with a tolerance in reference coordinates.
pub fn locate_within(mesh: &Mesh, e: usize, at: Point, tol: f64) -> Option<(Vec<Point>, [f64; 3])> {
    let [lo, hi] = bounds(mesh, e);
    if !(0..3).all(|k| at[k] >= lo[k] && at[k] <= hi[k]) {
        return None;
    }
    let c: Vec<Point> = (mesh.elem(e).iter())
        .map(|&n| mesh.nodes[n as usize])
        .collect();
    inverse_map(mesh.types[e], &c, at, tol).map(|r| (c, r))
}

/// `Elem::loose_bounding_box`. Its rounding decides to which layer of a user object an element
/// on a border belongs.
pub fn loose_box(mesh: &Mesh, e: usize) -> [Point; 2] {
    let t = mesh.types[e];
    let at = |i: u8| mesh.nodes[mesh.elem(e)[i as usize] as usize];
    let around = |all: &mut dyn Iterator<Item = [Point; 2]>| {
        all.fold([[f64::MAX; 3], [f64::MIN; 3]], |b, c| {
            [
                std::array::from_fn(|k| b[0][k].min(c[0][k])),
                std::array::from_fn(|k| b[1][k].max(c[1][k])),
            ]
        })
    };
    let flat = |t: ElemType, x: &[Point]| -> [Point; 2] {
        // the centre: a node, or the mean of the nodes on the border
        let (mean, middle) = match t {
            ElemType::Edge3 => (2, Some(2)),
            ElemType::Quad9 => (8, Some(8)),
            ElemType::Quad8 => (8, None),
            ElemType::Tri6 => (6, None),
            _ => return around(&mut x.iter().map(|&x| [x, x])),
        };
        let c: Point = match middle {
            Some(i) => x[i],
            None => {
                std::array::from_fn(|k| x[..mean].iter().map(|x| x[k]).sum::<f64>() / mean as f64)
            }
        };
        let h: Point = std::array::from_fn(|k| {
            (x[..mean].iter()).fold(0.0, |h: f64, x| h.max((c[k] - x[k]).abs()))
        });
        [
            std::array::from_fn(|k| c[k] - h[k]),
            std::array::from_fn(|k| c[k] + h[k]),
        ]
    };
    if t.dim() < 3 || t.is_linear() {
        let x: Vec<Point> = (0..t.n_nodes() as u8).map(at).collect();
        return flat(t, &x);
    }
    around(&mut (0..t.n_sides()).map(|s| {
        let x: Vec<Point> = t.side_nodes(s).iter().map(|&i| at(i)).collect();
        flat(t.side_type(s), &x)
    }))
}

/// Box around an element, widened for curved elements.
fn bounds(mesh: &Mesh, e: usize) -> [Point; 2] {
    let h = 0.1 * hmax(mesh, e);
    let mut b = [[f64::MAX; 3], [f64::MIN; 3]];
    for &n in mesh.elem(e) {
        let p = mesh.nodes[n as usize];
        for k in 0..3 {
            b[0][k] = b[0][k].min(p[k] - h);
            b[1][k] = b[1][k].max(p[k] + h);
        }
    }
    b
}

/// Largest distance between two vertices of an element.
pub fn hmax(mesh: &Mesh, e: usize) -> f64 {
    let v = &mesh.elem(e)[..mesh.types[e].n_vertices()];
    let mut h = 0.0f64;
    for (i, &a) in v.iter().enumerate() {
        for &b in &v[..i] {
            let (p, q) = (mesh.nodes[a as usize], mesh.nodes[b as usize]);
            h = h.max((0..3).map(|k| (p[k] - q[k]).powi(2)).sum());
        }
    }
    h.sqrt()
}

/// Smallest distance between two vertices of an element.
pub fn hmin(mesh: &Mesh, e: usize) -> f64 {
    let v = &mesh.elem(e)[..mesh.types[e].n_vertices()];
    let mut h = f64::MAX;
    for (i, &a) in v.iter().enumerate() {
        for &b in &v[..i] {
            let (p, q) = (mesh.nodes[a as usize], mesh.nodes[b as usize]);
            h = h.min((0..3).map(|k| (p[k] - q[k]).powi(2)).sum());
        }
    }
    h.sqrt()
}

/// Centre of mass of an element (`Elem::true_centroid`).
pub fn middle(mesh: &Mesh, e: usize) -> Point {
    let x: Vec<Point> = (mesh.elem(e).iter())
        .map(|&n| mesh.nodes[n as usize])
        .collect();
    let t = mesh.types[e];
    let mut g = crate::QpGeom::default();
    crate::Table::volume(t, if t.is_linear() { 3 } else { 7 }).reinit(&x, &mut g);
    let all: f64 = g.jxw.iter().sum();
    std::array::from_fn(|k| g.xyz.iter().zip(&g.jxw).map(|(x, w)| x[k] * w).sum::<f64>() / all)
}

/// Volume, area or length of an element.
pub fn volume(mesh: &Mesh, e: usize) -> f64 {
    let x: Vec<Point> = (mesh.elem(e).iter())
        .map(|&n| mesh.nodes[n as usize])
        .collect();
    let t = mesh.types[e];
    let mut g = crate::QpGeom::default();
    // enough for the determinant of a map of second order
    crate::Table::volume(t, if t.is_linear() { 3 } else { 7 }).reinit(&x, &mut g);
    g.jxw.iter().sum()
}

/// Elements sorted into the cells of a regular grid, for many searches in one mesh.
#[derive(Clone, Debug)]
pub struct ElemLocator {
    lo: Point,
    size: Point,
    n: [usize; 3],
    /// The elements that touch cell `i` are `elems[start[i]..start[i + 1]]`, ascending.
    start: Vec<usize>,
    elems: Vec<u32>,
}

impl ElemLocator {
    /// The grid has about as many cells as the mesh has elements.
    pub fn new(mesh: &Mesh) -> Self {
        let boxes: Vec<[Point; 2]> = (0..mesh.n_elems()).map(|e| bounds(mesh, e)).collect();
        let (mut lo, mut hi) = ([f64::MAX; 3], [f64::MIN; 3]);
        for [a, b] in &boxes {
            for k in 0..3 {
                lo[k] = lo[k].min(a[k]);
                hi[k] = hi[k].max(b[k]);
            }
        }
        let per_axis = (boxes.len() as f64).powf(1.0 / mesh.dim.max(1) as f64);
        let longest = (0..3).map(|k| hi[k] - lo[k]).fold(0.0, f64::max);
        let n: [usize; 3] = std::array::from_fn(|k| {
            let cells = per_axis * (hi[k] - lo[k]) / longest;
            // a box of zero extent or without elements gives no number
            if cells.is_finite() {
                (cells.ceil() as usize).clamp(1, 1024)
            } else {
                1
            }
        });
        let mut grid = Self {
            lo,
            size: std::array::from_fn(|k| (hi[k] - lo[k]) / n[k] as f64),
            n,
            start: vec![0; n.iter().product::<usize>() + 1],
            elems: Vec::new(),
        };
        let mut pairs: Vec<(usize, u32)> = Vec::new();
        for (e, [a, b]) in boxes.iter().enumerate() {
            let (a, b) = (grid.cell(a), grid.cell(b));
            for i in a[0]..=b[0] {
                for j in a[1]..=b[1] {
                    pairs.extend((a[2]..=b[2]).map(|k| (grid.index([i, j, k]), e as u32)));
                }
            }
        }
        pairs.sort_unstable();
        for &(c, _) in &pairs {
            grid.start[c + 1] += 1;
        }
        for c in 1..grid.start.len() {
            grid.start[c] += grid.start[c - 1];
        }
        grid.elems = pairs.into_iter().map(|p| p.1).collect();
        grid
    }
    fn cell(&self, p: &Point) -> [usize; 3] {
        std::array::from_fn(|k| {
            let i = ((p[k] - self.lo[k]) / self.size[k]).floor();
            // the conversion saturates, and takes NaN of an empty axis to zero
            (i as usize).min(self.n[k] - 1)
        })
    }
    fn index(&self, [i, j, k]: [usize; 3]) -> usize {
        (i * self.n[1] + j) * self.n[2] + k
    }
    /// Elements of `mesh` that contain a point, ascending, with their nodes and the reference
    /// coordinates.
    pub fn find<'a>(
        &'a self,
        mesh: &'a Mesh,
        p: Point,
        tol: f64,
    ) -> impl Iterator<Item = (usize, Vec<Point>, [f64; 3])> + 'a {
        let c = self.index(self.cell(&p));
        self.elems[self.start[c]..self.start[c + 1]]
            .iter()
            .filter_map(move |&e| {
                let (c, r) = locate_within(mesh, e as usize, p, tol)?;
                Some((e as usize, c, r))
            })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use mrs_mesh::{Box3, ElemType, generate};

    /// The grid finds what a search through all elements finds.
    #[test]
    fn grid_agrees_with_full_search() {
        for t in [ElemType::Edge2, ElemType::Tri6, ElemType::Hex8] {
            let b = Box3 {
                dim: t.dim(),
                n: [5, 3, 2],
                min: [0.0; 3],
                max: [1.0, 2.0, 0.5],
                bias: [1.0; 3],
            };
            let m = generate(&b, t).expect("mesh");
            let grid = ElemLocator::new(&m);
            for i in 0..60 {
                let f = |k: usize| f64::from((i * [7, 13, 29][k]) % 31) / 30.0 * 1.1 * b.max[k];
                let p = std::array::from_fn(|k| if k < t.dim() { f(k) } else { 0.0 });
                let here: Vec<usize> = grid.find(&m, p, 1e-8).map(|f| f.0).collect();
                let all: Vec<usize> = (0..m.n_elems())
                    .filter(|&e| locate(&m, e, p).is_some())
                    .collect();
                assert_eq!(here, all);
            }
        }
    }
}

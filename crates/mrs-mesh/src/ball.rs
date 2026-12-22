// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Discs and balls, as `MeshTools::Generation::build_sphere` of libMesh makes them: a square in
//! a square or a cube in a cube, refined, with the outer nodes moved to the surface each time.

use crate::ElemType::{Hex8, Quad4};
use crate::{ElemType, Mesh, Point, refine, second_order, smooth};
use mrs_core::Result;

/// The ball of a radius around the origin with first-order elements, `None` for shapes that
/// are not ported. `levels` counts the refinements, `geometric` is as for [`refine`]; boundary 0
/// is the whole surface.
pub fn ball(
    radius: f64,
    levels: usize,
    t: ElemType,
    smoothing: usize,
    geometric: impl Fn(ElemType, usize, Point) -> f64,
) -> Result<Option<Mesh>> {
    let mut m = match t {
        Quad4 | ElemType::Quad9 => {
            let corner = [
                [-1.0, -1.0, 0.0],
                [1.0, -1.0, 0.0],
                [1.0, 1.0, 0.0],
                [-1.0, 1.0, 0.0],
            ];
            let elems = [
                [0, 1, 2, 3],
                [4, 0, 3, 7],
                [4, 5, 1, 0],
                [1, 5, 6, 2],
                [3, 2, 6, 7],
            ];
            let mut m = nested(2, &corner, 0.25 * radius, radius / 2f64.sqrt());
            elems.iter().for_each(|e| m.add_elem(Quad4, e, 0));
            m
        }
        Hex8 | ElemType::Hex27 => {
            let s = [-1.0, 1.0];
            let corner = [[0, 0], [1, 0], [1, 1], [0, 1]];
            let corner: Vec<Point> = (s.iter())
                .flat_map(|&z| corner.map(|[x, y]| [s[x], s[y], z]))
                .collect();
            let elems = [
                [0, 1, 2, 3, 4, 5, 6, 7],
                [8, 9, 10, 11, 0, 1, 2, 3],
                [8, 9, 1, 0, 12, 13, 5, 4],
                [1, 9, 10, 2, 5, 13, 14, 6],
                [3, 2, 10, 11, 7, 6, 14, 15],
                [8, 0, 3, 11, 12, 4, 7, 15],
                [4, 5, 6, 7, 12, 13, 14, 15],
            ];
            let outer = (0.125 * 2f64.sqrt() + 0.5) * radius;
            let mut m = nested(3, &corner, 0.25 * radius, outer);
            elems.iter().for_each(|e| m.add_elem(Hex8, e, 0));
            m
        }
        _ => return Ok(None),
    };
    for _ in 0..levels {
        m = refine(&m, &geometric)?;
        to_surface(&mut m, radius);
    }
    if !t.is_linear() {
        m = second_order(&m);
        to_surface(&mut m, radius);
    }
    smooth(&mut m, smoothing);
    let surface = outside(&m);
    m.side_sets.insert(0, surface);
    Ok(Some(m))
}

/// The corners at two distances from the axes, the inner ones first.
fn nested(dim: usize, corner: &[Point], inner: f64, outer: f64) -> Mesh {
    let mut m = Mesh::new(dim);
    for r in [inner, outer] {
        m.nodes.extend(corner.iter().map(|x| x.map(|v| v * r)));
    }
    m
}

/// The sides without a neighbour.
fn outside(m: &Mesh) -> Vec<(u32, u8)> {
    let mut on = Vec::new();
    for (e, others) in m.neighbors().iter().enumerate() {
        let free = others.iter().enumerate().filter(|o| o.1.is_none());
        on.extend(free.map(|(s, _)| (e as u32, s as u8)));
    }
    on
}

fn to_surface(m: &mut Mesh, radius: f64) {
    let on = outside(m).into_iter();
    let mut nodes: Vec<u32> = on
        .flat_map(|(e, s)| m.side_nodes(e as usize, s.into()))
        .collect();
    nodes.sort_unstable();
    nodes.dedup();
    for n in nodes {
        let x = &mut m.nodes[n as usize];
        let far = x.iter().map(|v| v * v).sum::<f64>().sqrt();
        *x = x.map(|v| radius * (v / far));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nodes_of_the_surface_are_on_it() {
        let bilinear = |_, i: usize, x: Point| {
            let c = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]][i];
            0.25 * (1.0 + c[0] * x[0]) * (1.0 + c[1] * x[1])
        };
        let m = ball(2.0, 2, ElemType::Quad9, 1, bilinear).unwrap().unwrap();
        assert_eq!((m.n_elems(), m.side_sets[&0].len()), (80, 16));
        for &(e, s) in &m.side_sets[&0] {
            for n in m.side_nodes(e as usize, s.into()) {
                let x = m.nodes[n as usize];
                assert!((x[0].hypot(x[1]) - 2.0).abs() < 1e-14);
            }
        }
        assert!(ball(1.0, 0, ElemType::Tet4, 0, bilinear).unwrap().is_none());
    }
}

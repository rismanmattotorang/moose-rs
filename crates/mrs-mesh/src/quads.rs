// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Quadrilaterals from triangles in the plane (`TriToQuadConverter`).

use crate::{ElemType, Mesh, Point};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::f64::consts::{FRAC_PI_2, PI};

fn edge(a: u32, b: u32) -> (u32, u32) {
    (a.min(b), a.max(b))
}

/// Twice the area of a triangle, negative if its corners run clockwise.
fn area(a: Point, b: Point, c: Point) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

/// Boundaries of the sides of every element.
fn boundaries(m: &Mesh) -> HashMap<(u32, u8), Vec<i32>> {
    let mut of: HashMap<(u32, u8), Vec<i32>> = HashMap::new();
    for (&id, sides) in &m.side_sets {
        for &s in sides {
            of.entry(s).or_default().push(id);
        }
    }
    of
}

/// A mesh with the nodes and names of `m`, without elements.
fn empty(m: &Mesh) -> Mesh {
    let mut out = Mesh::new(m.dim);
    out.nodes.clone_from(&m.nodes);
    out.node_sets.clone_from(&m.node_sets);
    out.block_names.clone_from(&m.block_names);
    out.boundary_names.clone_from(&m.boundary_names);
    out.keeps_numbers = m.keeps_numbers;
    out
}

/// Splits triangles into three quadrilaterals each, and quadrilaterals into four, at the middles
/// of their sides and their own.
pub fn subdivide(m: &Mesh) -> Mesh {
    let mut out = empty(m);
    let of = boundaries(m);
    let mut middles: HashMap<(u32, u32), u32> = HashMap::new();
    let mut parents = Vec::new();
    for e in 0..m.n_elems() {
        let v = m.elem(e);
        let n = v.len();
        let x = |i: usize| m.nodes[v[i] as usize];
        let clockwise = area(x(0), x(1), x(2)) < 0.0;
        // corners and sides counter-clockwise
        let corner = |k: usize| if clockwise { (n - k) % n } else { k };
        let side = |k: usize| {
            if clockwise { (2 * n - k - 1) % n } else { k }
        };
        let corners: Vec<u32> = (0..n).map(|k| v[corner(k)]).collect();
        let mut middle = Vec::new();
        for k in 0..n {
            let (a, b) = (corners[k], corners[(k + 1) % n]);
            let next = out.nodes.len() as u32;
            let id = *middles.entry(edge(a, b)).or_insert(next);
            if id == next {
                let (a, b) = (m.nodes[a as usize], m.nodes[b as usize]);
                out.nodes.push([0, 1, 2].map(|k| (a[k] + b[k]) / 2.0));
            }
            middle.push(id);
        }
        let centre = out.nodes.len() as u32;
        out.nodes.push(m.centroid(e));
        let first = out.n_elems();
        for k in 0..n {
            let quad = [corners[k], middle[k], centre, middle[(k + n - 1) % n]];
            out.add_elem(ElemType::Quad4, &quad, m.subdomain[e]);
            parents.push(e);
        }
        for k in 0..n {
            for id in of.get(&(e as u32, side(k) as u8)).into_iter().flatten() {
                let set = out.side_sets.entry(*id).or_default();
                set.push(((first + k) as u32, 0));
                set.push(((first + (k + 1) % n) as u32, 3));
            }
        }
    }
    out.inherit(m, 0, parents.into_iter());
    out.node_sets_from_side_sets();
    out
}

/// 1 for a rectangle, 0 for a quadrilateral that is not convex.
fn quality(x: [Point; 4]) -> f64 {
    let mut worst: f64 = 0.0;
    for k in 0..4 {
        let step = |a: usize, b: usize| [x[b][0] - x[a][0], x[b][1] - x[a][1]];
        let (a, b) = (step((k + 3) % 4, k), step(k, (k + 1) % 4));
        let turn = (a[0] * b[1] - a[1] * b[0]).atan2(a[0] * b[0] + a[1] * b[1]);
        let angle = PI - turn;
        if angle >= PI {
            return 0.0;
        }
        worst = worst.max((FRAC_PI_2 - angle).abs());
    }
    (1.0 - 2.0 / PI * worst).max(0.0)
}

/// Two triangles that may become one quadrilateral.
struct Pair {
    quality: f64,
    of: [usize; 2],
    corners: [u32; 4],
}

/// Merges pairs of triangles of the same block, the best ones first, unless a boundary runs
/// between them or the quality is less than `least`. The triangles that remain come first.
pub fn merge(m: &Mesh, least: f64) -> Mesh {
    let of = boundaries(m);
    let on: HashSet<(u32, u32)> = (of.keys())
        .map(|&(e, s)| {
            let v = m.elem(e as usize);
            edge(v[s as usize], v[(s as usize + 1) % 3])
        })
        .collect();
    let near = m.neighbors();
    let mut pairs = Vec::new();
    for (e, sides) in near.iter().enumerate() {
        let v = m.elem(e);
        for (s, o) in sides.iter().enumerate() {
            let Some(o) = o.map(|o| o as usize) else {
                continue;
            };
            if o < e || m.subdomain[o] != m.subdomain[e] || on.contains(&edge(v[s], v[(s + 1) % 3]))
            {
                continue;
            }
            let back = near[o].iter().position(|n| *n == Some(e as u32));
            let back = back.unwrap_or(0);
            let mut c = [
                v[(s + 2) % 3],
                v[s],
                m.elem(o)[(back + 2) % 3],
                v[(s + 1) % 3],
            ];
            let x = |i: usize| m.nodes[c[i] as usize];
            if area(x(0), x(1), x(2)) + area(x(0), x(2), x(3)) < 0.0 {
                c.reverse();
            }
            pairs.push(Pair {
                quality: quality(c.map(|n| m.nodes[n as usize])),
                of: [e, o],
                corners: c,
            });
        }
    }
    pairs.sort_by(|a, b| b.quality.total_cmp(&a.quality).then(a.of.cmp(&b.of)));
    let mut used = vec![false; m.n_elems()];
    pairs.retain(|p| {
        let fits = p.quality >= least && !p.of.iter().any(|&e| used[e]);
        if fits {
            p.of.iter().for_each(|&e| used[e] = true);
        }
        fits
    });
    let mut out = empty(m);
    let mut parents = Vec::new();
    let mut sides = |new: usize, corners: &[u32], old: usize| {
        let v = m.elem(old);
        let mut found = Vec::new();
        for s in 0..3 {
            let wanted = edge(v[s], v[(s + 1) % 3]);
            let n = corners.len();
            let to = (0..n).find(|&k| edge(corners[k], corners[(k + 1) % n]) == wanted);
            for id in of.get(&(old as u32, s as u8)).into_iter().flatten() {
                found.extend(to.map(|k| (*id, (new as u32, k as u8))));
            }
        }
        parents.push((new, old));
        found
    };
    let mut set = Vec::new();
    for e in (0..m.n_elems()).filter(|&e| !used[e]) {
        set.extend(sides(out.n_elems(), m.elem(e), e));
        out.add_elem(ElemType::Tri3, m.elem(e), m.subdomain[e]);
    }
    for p in &pairs {
        for old in p.of {
            set.extend(sides(out.n_elems(), &p.corners, old));
        }
        out.add_elem(ElemType::Quad4, &p.corners, m.subdomain[p.of[0]]);
    }
    for (id, side) in set {
        out.side_sets.entry(id).or_default().push(side);
    }
    // a quadrilateral takes the further numbers of its first triangle
    let mut first: BTreeMap<usize, usize> = BTreeMap::new();
    for (new, old) in parents {
        first.entry(new).or_insert(old);
    }
    out.inherit(m, 0, first.into_values());
    out.node_sets_from_side_sets();
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Box3, generate};

    fn whole(m: &Mesh) -> f64 {
        let x = |n: u32| m.nodes[n as usize];
        (0..m.n_elems())
            .map(|e| {
                let v = m.elem(e);
                let fan = (1..v.len() - 1).map(|k| area(x(v[0]), x(v[k]), x(v[k + 1])));
                fan.map(|a| {
                    assert!(a > 0.0);
                    a / 2.0
                })
                .sum::<f64>()
            })
            .sum()
    }

    /// The area and the length of the boundaries stay, whatever the orientation of a triangle.
    #[test]
    fn conversions_keep_the_square() {
        let b = Box3 {
            dim: 2,
            n: [3, 4, 0],
            min: [0.0; 3],
            max: [1.0; 3],
            bias: [1.0; 3],
        };
        let mut m = generate(&b, ElemType::Tri3).unwrap();
        crate::flip(&mut m, 4);
        let both = merge(&m, 0.3);
        assert_eq!(both.n_elems(), 12);
        assert_eq!((whole(&both) * 1e12).round(), 1e12);
        for (mesh, count) in [(subdivide(&m), 72), (subdivide(&both), 48)] {
            assert_eq!(mesh.n_elems(), count);
            assert_eq!((whole(&mesh) * 1e12).round(), 1e12);
            for (id, sides) in &m.side_sets {
                assert_eq!(mesh.side_sets[id].len(), 2 * sides.len());
                let line = |m: &Mesh, (e, s): (u32, u8)| {
                    let x = m.side_centroid(e as usize, s as usize);
                    (0..2)
                        .map(|k| {
                            if x[k] == 0.0 {
                                k
                            } else if x[k] == 1.0 {
                                k + 2
                            } else {
                                9
                            }
                        })
                        .min()
                };
                let at = line(&m, sides[0]);
                assert!(mesh.side_sets[id].iter().all(|&s| line(&mesh, s) == at));
            }
        }
        // nothing is good enough
        assert_eq!(merge(&m, 1.1).n_elems(), 24);
    }
}

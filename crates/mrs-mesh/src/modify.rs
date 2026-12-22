// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Mesh modifiers used by the core mesh generators.

use crate::{Mesh, Point};

/// Assigns `id` to the elements whose centroid is inside (or outside) a box.
pub fn subdomain_box(
    m: &mut Mesh,
    lo: Point,
    hi: Point,
    id: i32,
    name: Option<&str>,
    inside: bool,
) {
    for e in 0..m.n_elems() {
        let c = m.centroid(e);
        if in_box(&c, &lo, &hi) == inside {
            m.subdomain[e] = id;
        }
    }
    if let Some(n) = name {
        m.block_names.insert(id, n.to_string());
    }
}

/// libMesh's bounding-box test: only the directions with a finite extent of the mesh count.
fn in_box(p: &Point, lo: &Point, hi: &Point) -> bool {
    (0..3).all(|k| p[k] >= lo[k] && p[k] <= hi[k])
}

/// Adds the sides of `primary` elements that touch a `paired` element to side set `id`.
pub fn sides_between(m: &mut Mesh, primary: &[i32], paired: &[i32], id: i32, name: &str) {
    let nb = m.neighbors();
    let mut sides = Vec::new();
    for e in 0..m.n_elems() {
        if !primary.contains(&m.subdomain[e]) {
            continue;
        }
        for (s, other) in nb[e].iter().enumerate() {
            if other.is_some_and(|o| paired.contains(&m.subdomain[o as usize])) {
                sides.push((e as u32, s as u8));
            }
        }
    }
    add_sides(m, sides, id, name);
}

/// Copies the sides of each boundary into one side set per block, named after both.
pub fn break_boundaries(m: &mut Mesh, ids: &[i32]) {
    let mut parts: std::collections::BTreeMap<String, Vec<(u32, u8)>> =
        std::collections::BTreeMap::new();
    for id in ids {
        let boundary = m.boundary_names.get(id).cloned().unwrap_or_default();
        for &(e, s) in m.side_sets.get(id).into_iter().flatten() {
            let b = m.subdomain[e as usize];
            let block = match m.block_names.get(&b) {
                Some(n) if !n.is_empty() => n.clone(),
                _ => b.to_string(),
            };
            let name = format!("{boundary}_to_{block}");
            parts.entry(name).or_default().push((e, s));
        }
    }
    for (name, sides) in parts {
        let id = m.boundary_id(&name).unwrap_or_else(|| next_boundary_id(m));
        add_sides(m, sides, id, &name);
    }
}

/// Adds the outer sides of `blocks` (sides without a neighbour in `blocks`) to side set `id`.
/// With `normal`, only sides with that outward normal are added.
pub fn sides_around(m: &mut Mesh, blocks: &[i32], id: i32, name: &str, normal: Option<Point>) {
    let nb = m.neighbors();
    let mut sides = Vec::new();
    for e in 0..m.n_elems() {
        if !blocks.contains(&m.subdomain[e]) {
            continue;
        }
        for (s, other) in nb[e].iter().enumerate() {
            let outer = other.is_none_or(|o| !blocks.contains(&m.subdomain[o as usize]));
            if outer && normal.is_none_or(|n| has_normal(m, e, s, n)) {
                sides.push((e as u32, s as u8));
            }
        }
    }
    add_sides(m, sides, id, name);
}

/// Whether the outward normal of a side, taken from its vertices, is `n`.
fn has_normal(m: &Mesh, e: usize, s: usize, n: Point) -> bool {
    let at = |i: u8| m.nodes[m.elem(e)[i as usize] as usize];
    let sub = |a: Point, b: Point| -> Point { std::array::from_fn(|k| a[k] - b[k]) };
    let dot = |a: Point, b: Point| -> f64 { (0..3).map(|k| a[k] * b[k]).sum() };
    let cross = |a: Point, b: Point| -> Point {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let v = m.types[e].side_vertices(s);
    let out = sub(at(v[0]), m.centroid(e));
    let mut w = match m.types[e].dim() {
        1 => out,
        2 => {
            let t = sub(at(v[1]), at(v[0]));
            [t[1], -t[0], 0.0]
        }
        _ => cross(sub(at(v[1]), at(v[0])), sub(at(v[2]), at(v[0]))),
    };
    if dot(w, out) < 0.0 {
        w = w.map(|x| -x);
    }
    dot(w, n) / (dot(w, w) * dot(n, n)).sqrt() > 1.0 - 1e-8
}

fn add_sides(m: &mut Mesh, sides: Vec<(u32, u8)>, id: i32, name: &str) {
    let set = m.side_sets.entry(id).or_default();
    set.extend(sides);
    set.sort_unstable();
    set.dedup();
    m.boundary_names.insert(id, name.to_string());
    m.node_sets_from_side_sets();
}

/// Adds nodes to node set `id`.
/// Makes a side set of every node set: the sides all of whose nodes are in it. A side set of the
/// same number keeps its sides.
pub fn side_sets_from_node_sets(m: &mut Mesh) {
    let mut found: Vec<(i32, (u32, u8))> = Vec::new();
    for (&id, set) in &m.node_sets {
        let mut inside = vec![false; m.n_nodes()];
        set.iter().for_each(|&n| inside[n as usize] = true);
        for e in 0..m.n_elems() {
            for s in 0..m.types[e].n_sides() {
                if m.side_nodes(e, s).iter().all(|&n| inside[n as usize]) {
                    found.push((id, (e as u32, s as u8)));
                }
            }
        }
    }
    let known = m.side_sets.clone();
    for (id, side) in found {
        if known.get(&id).is_none_or(|k| !k.contains(&side)) {
            m.side_sets.entry(id).or_default().push(side);
        }
    }
}

/// Replaces every element by the full second-order one with straight edges. Node sets keep the
/// nodes they have.
pub fn second_order(m: &Mesh) -> Mesh {
    use crate::ElemType::*;
    let mut out = m.clone();
    out.types.clear();
    let mut lists: Vec<Vec<u32>> = Vec::new();
    let mut known = std::collections::HashMap::<Vec<u32>, u32>::new();
    for e in 0..m.n_elems() {
        let old = m.types[e];
        let t = match old.linear() {
            Edge2 => Edge3,
            Tri3 => Tri6,
            Quad4 => Quad9,
            Tet4 => Tet10,
            Hex8 => Hex27,
            t => t,
        };
        let mut nodes = m.elem(e).to_vec();
        let n = t.n_vertices();
        for i in nodes.len()..t.n_nodes() {
            // the vertices whose mean is the new node
            let r = t.node_ref(i);
            let simplex = matches!(t, Tri6 | Tet10);
            let on: Vec<usize> = if simplex {
                (0..n * n)
                    .map(|k| [k / n, k % n])
                    .find(|[a, b]| {
                        let (p, q) = (t.node_ref(*a), t.node_ref(*b));
                        a < b && (0..3).all(|k| (p[k] + q[k] - 2.0 * r[k]).abs() < 1e-12)
                    })
                    .map_or(Vec::new(), |v| v.to_vec())
            } else {
                (0..n)
                    .filter(|&v| {
                        let p = t.node_ref(v);
                        (0..t.dim()).all(|k| r[k] == 0.0 || r[k] == p[k])
                    })
                    .collect()
            };
            let mut key: Vec<u32> = on.iter().map(|&v| nodes[v]).collect();
            key.sort_unstable();
            let next = out.nodes.len() as u32;
            let id = *known.entry(key.clone()).or_insert(next);
            if id == next {
                let mean = |k: usize| {
                    let sum: f64 = key.iter().map(|&v| m.nodes[v as usize][k]).sum();
                    sum / key.len() as f64
                };
                out.nodes.push([mean(0), mean(1), mean(2)]);
            }
            nodes.push(id);
        }
        out.types.push(t);
        lists.push(nodes);
    }
    let mut fresh = Mesh::new(m.dim);
    fresh.nodes = out.nodes;
    fresh.block_names = out.block_names;
    fresh.boundary_names = out.boundary_names;
    fresh.side_sets = out.side_sets;
    fresh.node_sets = out.node_sets;
    for (e, nodes) in lists.iter().enumerate() {
        fresh.add_elem(out.types[e], nodes, m.subdomain[e]);
    }
    fresh
}

pub fn add_node_set(m: &mut Mesh, nodes: Vec<u32>, id: i32, name: &str) {
    let set = m.node_sets.entry(id).or_default();
    set.extend(nodes);
    set.sort_unstable();
    set.dedup();
    m.boundary_names.insert(id, name.to_string());
}

/// Nodes inside a box.
pub fn nodes_in_box(m: &Mesh, lo: Point, hi: Point) -> Vec<u32> {
    (0..m.n_nodes() as u32)
        .filter(|&n| in_box(&m.nodes[n as usize], &lo, &hi))
        .collect()
}

/// Node closest to `p`.
pub fn nearest_node(m: &Mesh, p: Point) -> Option<u32> {
    let dist = |n: u32| -> f64 {
        (0..3)
            .map(|k| (m.nodes[n as usize][k] - p[k]).powi(2))
            .sum()
    };
    (0..m.n_nodes() as u32).min_by(|&a, &b| dist(a).total_cmp(&dist(b)))
}

/// Next unused boundary id.
pub fn next_boundary_id(m: &Mesh) -> i32 {
    m.side_sets
        .keys()
        .chain(m.node_sets.keys())
        .max()
        .map_or(0, |m| m + 1)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Box3, ElemType, generate};

    fn unit(dim: usize, n: usize, t: ElemType) -> Mesh {
        let b = Box3 {
            dim,
            n: [n; 3],
            min: [0.0; 3],
            max: [1.0; 3],
            bias: [1.0; 3],
        };
        generate(&b, t).unwrap()
    }

    #[test]
    fn node_and_side_counts() {
        use crate::ElemType::*;
        for (d, t, nodes, elems, sides) in [
            (1, Edge2, 4, 3, 1),
            (1, Edge3, 7, 3, 1),
            (2, Quad4, 16, 9, 3),
            (2, Quad8, 40, 9, 3),
            (2, Quad9, 49, 9, 3),
            (2, Tri3, 16, 18, 3),
            (2, Tri6, 49, 18, 3),
            (3, Hex8, 64, 27, 9),
            (3, Hex20, 208, 27, 9),
            (3, Hex27, 343, 27, 9),
            (3, Tet4, 199, 648, 36),
            (3, Tet10, 1153, 648, 36),
        ] {
            let m = unit(d, 3, t);
            assert_eq!((m.n_nodes(), m.n_elems()), (nodes, elems), "{t:?}");
            assert_eq!(m.side_sets.len(), 2 * d);
            for (id, s) in &m.side_sets {
                assert_eq!(s.len(), sides, "{t:?} side set {id}");
            }
            // every boundary side is geometrically where its name says
            let left = m.boundary_id("left").unwrap();
            for &(e, s) in &m.side_sets[&left] {
                for n in m.side_nodes(e as usize, s as usize) {
                    assert_eq!(m.nodes[n as usize][0], 0.0, "{t:?}");
                }
            }
            let outer: usize = m
                .neighbors()
                .iter()
                .flatten()
                .filter(|n| n.is_none())
                .count();
            assert_eq!(outer, 2 * d * sides, "{t:?}");
        }
    }

    #[test]
    fn interface_sides() {
        let mut m = unit(2, 4, ElemType::Quad4);
        subdomain_box(&mut m, [0.5, 0.0, 0.0], [1.0, 1.0, 0.0], 1, Some("b"), true);
        sides_between(&mut m, &[0], &[1], 9, "mid");
        assert_eq!(m.side_sets[&9].len(), 4);
        assert_eq!(m.node_sets[&9].len(), 5);
        assert_eq!(m.resolve_blocks(&["b".into()]).unwrap(), [1]);
        assert!(m.resolve_blocks(&["7".into()]).is_err());
    }
}

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Mesh modifiers used by the core mesh generators.

use crate::{ElemType, Mesh, Point};

/// Turns the orientation of an element over (libMesh's `Elem::flip`) and returns the new numbers
/// of its sides.
pub fn flip(m: &mut Mesh, e: usize) -> Vec<usize> {
    use ElemType::*;
    let t = m.types[e];
    let (nodes, sides): (&[[usize; 2]], Option<[usize; 2]>) = match t {
        Point => (&[], None),
        Edge2 | Edge3 => (&[[0, 1]], Some([0, 1])),
        Tri3 | Tri6 => (&[[0, 1], [4, 5]], Some([1, 2])),
        Quad4 | Quad8 | Quad9 => (&[[0, 1], [2, 3], [5, 7]], Some([1, 3])),
        Tet4 | Tet10 => (&[[0, 2], [4, 5], [7, 9]], Some([1, 2])),
        Hex8 | Hex20 | Hex27 => (
            &[
                [0, 1],
                [2, 3],
                [4, 5],
                [6, 7],
                [9, 11],
                [12, 13],
                [14, 15],
                [17, 19],
                [22, 24],
            ],
            Some([2, 4]),
        ),
        Prism6 | Prism15 | Prism18 => (
            &[[0, 1], [3, 4], [7, 8], [9, 10], [13, 14], [16, 17]],
            Some([2, 3]),
        ),
        Pyramid5 | Pyramid13 | Pyramid14 => {
            (&[[0, 1], [2, 3], [6, 8], [9, 10], [11, 12]], Some([1, 3]))
        }
    };
    let conn = &mut m.conn[m.offsets[e] as usize..m.offsets[e + 1] as usize];
    // elements of low order have the first pairs only
    let n = conn.len();
    for &[a, b] in nodes.iter().filter(|p| p[1] < n) {
        conn.swap(a, b);
    }
    let mut to: Vec<usize> = (0..t.n_sides()).collect();
    if let Some([a, b]) = sides {
        to.swap(a, b);
        for set in m.side_sets.values_mut() {
            for (_, s) in set.iter_mut().filter(|(of, _)| *of as usize == e) {
                *s = to[*s as usize] as u8;
            }
        }
    }
    to
}

/// Gives the elements whose centroid lies inside (or outside) a box the block `id`.
pub fn subdomain_box(
    m: &mut Mesh,
    lo: Point,
    hi: Point,
    id: i32,
    name: Option<&str>,
    inside: bool,
) {
    let all = vec![true; m.n_elems()];
    subdomain_box_among(m, [&lo, &hi], id, name, inside, &all);
}
/// Assigns `id` to the elements whose centroid is inside (or outside) a box.
pub fn subdomain_box_among(
    m: &mut Mesh,
    [lo, hi]: [&Point; 2],
    id: i32,
    name: Option<&str>,
    inside: bool,
    part: &[bool],
) {
    for e in (0..m.n_elems()).filter(|&e| part[e]) {
        let c = m.centroid(e);
        if in_box(&c, lo, hi) == inside {
            m.subdomain[e] = id;
        }
    }
    if let Some(n) = name {
        m.block_names.insert(id, n.to_string());
    }
}

/// libMesh's bounding-box test: only the directions with a finite extent of the mesh count.
pub fn in_box(p: &Point, lo: &Point, hi: &Point) -> bool {
    (0..3).all(|k| p[k] >= lo[k] && p[k] <= hi[k])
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

/// Adds sides to side set `id`.
pub fn add_sides(m: &mut Mesh, sides: Vec<(u32, u8)>, id: i32, name: &str) {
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
            Prism6 => Prism18,
            Pyramid5 => Pyramid14,
            t => t,
        };
        let mut nodes = m.elem(e).to_vec();
        for i in nodes.len()..t.n_nodes() {
            let on: Vec<usize> = t.vertices_around(i).collect();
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
    fresh.joined = out.joined;
    fresh.parents = out.parents;
    for (e, nodes) in lists.iter().enumerate() {
        fresh.add_elem(out.types[e], nodes, m.subdomain[e]);
    }
    fresh.integers = out.integers;
    fresh
}

/// Replaces every element by one with fewer nodes of the same shape. Nodes that no element has
/// afterwards are dropped.
pub fn reduce(m: &Mesh, to: impl Fn(crate::ElemType) -> crate::ElemType) -> Mesh {
    let mut out = Mesh::new(m.dim);
    out.nodes.clone_from(&m.nodes);
    for e in 0..m.n_elems() {
        let t = to(m.types[e]);
        out.add_elem(t, &m.elem(e)[..t.n_nodes()], m.subdomain[e]);
    }
    out.integers.clone_from(&m.integers);
    out.side_sets.clone_from(&m.side_sets);
    out.node_sets.clone_from(&m.node_sets);
    out.joined.clone_from(&m.joined);
    out.parents.clone_from(&m.parents);
    let mut out = crate::delete_elements(&out, &vec![false; m.n_elems()], None);
    out.block_names.clone_from(&m.block_names);
    out.boundary_names.clone_from(&m.boundary_names);
    out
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
        let between = crate::SideFilter {
            blocks: Some(vec![0]),
            neighbors: Some(vec![1]),
            ..Default::default()
        };
        let sides = between.sides(&m, &m.neighbors());
        add_sides(&mut m, sides, 9, "mid");
        assert_eq!(m.side_sets[&9].len(), 4);
        assert_eq!(m.node_sets[&9].len(), 5);
        assert_eq!(m.resolve_blocks(&["b".into()]).unwrap(), [1]);
        assert!(m.resolve_blocks(&["7".into()]).is_err());
    }
}

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Joining, cutting and separating meshes, and meshes of curves.

use crate::{ElemType, Mesh, Point, next_boundary_id};
use std::collections::{BTreeMap, BTreeSet, HashMap};

/// Adds a copy of `other` with its blocks and boundaries renumbered by an offset. Names that a
/// number has already are kept.
pub fn append(m: &mut Mesh, other: &Mesh, blocks: i32, boundaries: i32) {
    let (nodes, elems) = (m.n_nodes() as u32, m.n_elems() as u32);
    m.dim = m.dim.max(other.dim);
    m.keeps_numbers &= other.keeps_numbers;
    m.nodes.extend(&other.nodes);
    for e in 0..other.n_elems() {
        let conn: Vec<u32> = other.elem(e).iter().map(|n| n + nodes).collect();
        m.add_elem(other.types[e], &conn, other.subdomain[e] + blocks);
    }
    m.inherit(other, elems as usize, 0..other.n_elems());
    for (id, set) in &other.side_sets {
        let to = m.side_sets.entry(id + boundaries).or_default();
        to.extend(set.iter().map(|(e, s)| (e + elems, *s)));
    }
    for (id, set) in &other.node_sets {
        let to = m.node_sets.entry(id + boundaries).or_default();
        to.extend(set.iter().map(|n| n + nodes));
    }
    for (id, name) in &other.block_names {
        m.block_names
            .entry(id + blocks)
            .or_insert_with(|| name.clone());
    }
    for (id, name) in &other.boundary_names {
        m.boundary_names
            .entry(id + boundaries)
            .or_insert_with(|| name.clone());
    }
    let pairs = other.joined.iter();
    m.joined
        .extend(pairs.map(|(a, b)| (a + boundaries, b + boundaries)));
    let parents = other.parents.iter();
    m.parents
        .extend(parents.map(|(e, of)| (e + elems, of + elems)));
}

/// Removes elements and the nodes that only they have. The sides of the remaining elements at
/// the cut join the boundary `cut`.
pub fn delete_elements(m: &Mesh, gone: &[bool], cut: Option<(i32, &str)>) -> Mesh {
    let mut out = Mesh::new(0);
    let mut elem = vec![u32::MAX; m.n_elems()];
    let mut used = vec![false; m.n_nodes()];
    for e in (0..m.n_elems()).filter(|&e| !gone[e]) {
        m.elem(e).iter().for_each(|&n| used[n as usize] = true);
    }
    let mut node = vec![u32::MAX; m.n_nodes()];
    for n in (0..m.n_nodes()).filter(|&n| used[n]) {
        node[n] = out.nodes.len() as u32;
        out.nodes.push(m.nodes[n]);
    }
    for e in (0..m.n_elems()).filter(|&e| !gone[e]) {
        elem[e] = out.n_elems() as u32;
        let conn: Vec<u32> = m.elem(e).iter().map(|&n| node[n as usize]).collect();
        out.add_elem(m.types[e], &conn, m.subdomain[e]);
        out.dim = out.dim.max(m.types[e].dim());
    }
    out.inherit(m, 0, (0..m.n_elems()).filter(|&e| !gone[e]));
    for (&id, set) in &m.side_sets {
        let left: Vec<_> = (set.iter().map(|&(e, s)| (elem[e as usize], s)))
            .filter(|(e, _)| *e != u32::MAX)
            .collect();
        if !left.is_empty() {
            out.side_sets.insert(id, left);
        }
    }
    for (&id, set) in &m.node_sets {
        let left: Vec<u32> = (set.iter().map(|&n| node[n as usize]))
            .filter(|&n| n != u32::MAX)
            .collect();
        if !left.is_empty() {
            out.node_sets.insert(id, left);
        }
    }
    if let Some((id, name)) = cut {
        let set = out.side_sets.entry(id).or_default();
        for (e, sides) in m.neighbors().iter().enumerate().filter(|(e, _)| !gone[*e]) {
            for (s, n) in sides.iter().enumerate() {
                if n.is_some_and(|n| gone[n as usize]) {
                    set.push((elem[e], s as u8));
                }
            }
        }
        set.sort_unstable();
        set.dedup();
        out.boundary_names.insert(id, name.to_string());
    }
    let present = |id: &i32| out.side_sets.contains_key(id) || out.node_sets.contains_key(id);
    let names = m.boundary_names.iter().filter(|(id, _)| present(id));
    let names: Vec<_> = names.map(|(id, n)| (*id, n.clone())).collect();
    for (id, name) in names {
        out.boundary_names.entry(id).or_insert(name);
    }
    let blocks = out.blocks();
    out.block_names = (m.block_names.iter())
        .filter(|(b, _)| blocks.contains(b))
        .map(|(b, n)| (*b, n.clone()))
        .collect();
    out.joined = m.joined.clone();
    let parents = (m.parents.iter()).map(|(&e, &of)| (elem[e as usize], elem[of as usize]));
    out.parents = parents
        .filter(|(e, of)| *e != u32::MAX && *of != u32::MAX)
        .collect();
    out
}

/// Where `break_by_block` separates the blocks.
pub enum Break {
    Everywhere,
    /// Around these blocks; the others count as one block.
    Around(Vec<i32>),
    /// Between these pairs, each with the lower number first.
    Between(Vec<(i32, i32)>),
}

/// Gives every block its own nodes at the interfaces. The two sides of an interface become the
/// boundaries `A_B` and `B_A`, which stay neighbours.
pub fn break_by_block(m: &mut Mesh, at: &Break) {
    // the number under which an element's block counts; `OTHER` is above all
    const OTHER: i32 = i32::MAX;
    let member = |b: i32| match at {
        Break::Everywhere => true,
        Break::Around(l) => l.contains(&b),
        Break::Between(l) => l.iter().any(|p| p.0 == b || p.1 == b),
    };
    let count: Vec<i32> = (m.subdomain.iter())
        .map(|&b| if member(b) { b } else { OTHER })
        .collect();
    let split = |a: i32, b: i32| match at {
        Break::Between(l) => l.contains(&(a.min(b), a.max(b))),
        _ => true,
    };
    // sides before the nodes change
    let mut sides: BTreeMap<(i32, i32), Vec<(u32, u8)>> = BTreeMap::new();
    for [e, s, f, t] in m.internal_sides() {
        let (a, b) = (count[e as usize], count[f as usize]);
        if a != b && split(a, b) {
            let (a, b) = (m.subdomain[e as usize], m.subdomain[f as usize]);
            sides.entry((a, b)).or_default().push((e, s as u8));
            sides.entry((b, a)).or_default().push((f, t as u8));
        }
    }
    let mut around: Vec<Vec<(u32, u32)>> = vec![Vec::new(); m.n_nodes()];
    for e in 0..m.n_elems() {
        for (k, &n) in m.elem(e).iter().enumerate() {
            around[n as usize].push((e as u32, m.offsets[e] + k as u32));
        }
    }
    let mut copies: Vec<(u32, u32)> = Vec::new();
    for (n, elems) in around.iter().enumerate() {
        let blocks: BTreeSet<i32> = elems.iter().map(|x| count[x.0 as usize]).collect();
        if blocks.len() < 2 {
            continue;
        }
        if let Break::Between(_) = at {
            // a point where more than two blocks meet stays whole
            let mut b = blocks.iter();
            let (Some(&a), Some(&b), None) = (b.next(), b.next(), b.next()) else {
                continue;
            };
            if !split(a, b) {
                continue;
            }
        }
        // the block that keeps the node
        let keeps = if blocks.contains(&OTHER) {
            OTHER
        } else {
            blocks.first().copied().unwrap_or(OTHER)
        };
        let mut own: HashMap<i32, u32> = HashMap::new();
        for &(e, place) in elems {
            let b = count[e as usize];
            if b == keeps {
                continue;
            }
            let new = *own.entry(b).or_insert_with(|| {
                m.nodes.push(m.nodes[n]);
                copies.push((n as u32, m.nodes.len() as u32 - 1));
                m.nodes.len() as u32 - 1
            });
            m.conn[place as usize] = new;
        }
    }
    let copied: HashMap<u32, Vec<u32>> = copies.iter().fold(HashMap::new(), |mut h, &(n, c)| {
        h.entry(n).or_insert_with(Vec::new).push(c);
        h
    });
    for set in m.node_sets.values_mut() {
        let more: Vec<u32> = (set.iter().filter_map(|n| copied.get(n)))
            .flatten()
            .copied()
            .collect();
        set.extend(more);
        set.sort_unstable();
    }
    let name = |b: i32| match m.block_names.get(&b) {
        Some(n) if !n.is_empty() => n.clone(),
        _ => format!("Block{b}"),
    };
    let first = next_boundary_id(m);
    let ids: BTreeMap<(i32, i32), i32> = sides.keys().copied().zip(first..).collect();
    for (&(a, b), &id) in &ids {
        m.boundary_names
            .insert(id, format!("{}_{}", name(a), name(b)));
        if a < b {
            m.joined.push((id, ids[&(b, a)]));
        }
    }
    for (pair, mut list) in sides {
        list.sort_unstable();
        m.side_sets.insert(ids[&pair], list);
    }
}

/// A line of edge elements through points in order. With more than two nodes per element the
/// inner nodes of an element follow its first one in `points`.
pub fn line(points: &[Point], order: usize, closed: bool, block: i32) -> Mesh {
    let mut m = Mesh::new(1);
    m.nodes = points.to_vec();
    let n = points.len();
    let count = (n - usize::from(!closed)) / order;
    let t = if order == 1 {
        ElemType::Edge2
    } else {
        ElemType::Edge3
    };
    for e in 0..count {
        let at = |k: usize| ((e * order + k) % n) as u32;
        let mut conn = vec![at(0), at(order)];
        conn.extend((1..order).map(at));
        m.add_elem(t, &conn, block);
    }
    m
}

/// Rings of quadrilaterals between two radii, or a disc with triangles at its centre.
pub struct Annulus {
    /// Radii from the outer one to the inner one.
    pub radii: Vec<f64>,
    pub sectors: usize,
    /// First and last angle in degrees.
    pub angles: [f64; 2],
    pub quads: i32,
    pub triangles: i32,
}

pub fn annulus(a: &Annulus) -> Mesh {
    let mut m = Mesh::new(2);
    let full = a.angles == [0.0, 360.0];
    let around = a.sectors + usize::from(!full);
    let step = (a.angles[1] - a.angles[0]) / a.sectors as f64;
    let disc = a.radii.last() == Some(&0.0);
    let rings = &a.radii[..a.radii.len() - usize::from(disc)];
    for &r in rings {
        for k in 0..around {
            let angle = (a.angles[0] + k as f64 * step) * std::f64::consts::PI / 180.0;
            m.nodes.push([r * angle.cos(), r * angle.sin(), 0.0]);
        }
    }
    let mut sides: [Vec<(u32, u8)>; 4] = Default::default();
    for i in 1..rings.len() {
        for k in 1..=a.sectors {
            let node = |ring: usize, k: usize| (ring * around + k % around) as u32;
            let e = m.n_elems() as u32;
            let conn = [
                node(i, k),
                node(i, k - 1),
                node(i - 1, k - 1),
                node(i - 1, k),
            ];
            m.add_elem(ElemType::Quad4, &conn, a.quads);
            if i == 1 {
                sides[1].push((e, 2));
            }
            if i + 1 == rings.len() && !disc {
                sides[0].push((e, 0));
            }
            if !full && k == 1 {
                sides[2].push((e, 1));
            }
            if !full && k == a.sectors {
                sides[3].push((e, 3));
            }
        }
    }
    if disc {
        let centre = m.nodes.len() as u32;
        m.nodes.push([0.0; 3]);
        m.node_sets.insert(0, vec![centre]);
        let last = centre - around as u32;
        for k in 1..=a.sectors {
            let node = |k: usize| last + (k % around) as u32;
            m.add_elem(ElemType::Tri3, &[centre, node(k - 1), node(k)], a.triangles);
        }
    }
    for (id, set) in (0..).zip(sides) {
        if !set.is_empty() {
            m.side_sets.insert(id, set);
        }
    }
    m
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use crate::{Box3, generate, subdomain_box};

    fn square(n: usize) -> Mesh {
        let b = Box3 {
            dim: 2,
            n: [n, n, 0],
            min: [0.0; 3],
            max: [1.0, 1.0, 0.0],
            bias: [1.0; 3],
        };
        let mut m = generate(&b, ElemType::Quad4).unwrap();
        subdomain_box(&mut m, [0.5, 0.0, 0.0], [1.0, 1.0, 0.0], 1, None, true);
        m
    }

    /// Area of the elements, from their corners.
    fn area(m: &Mesh) -> f64 {
        let part = |e| {
            let x: Vec<Point> = (m.elem(e).iter()).map(|&n| m.nodes[n as usize]).collect();
            let cross = |i: usize| {
                let (a, b) = (x[i], x[(i + 1) % x.len()]);
                a[0] * b[1] - a[1] * b[0]
            };
            (0..x.len()).map(cross).sum::<f64>() / 2.0
        };
        (0..m.n_elems()).map(part).sum()
    }

    #[test]
    fn join_and_delete_are_inverse() {
        let m = square(4);
        let mut both = m.clone();
        append(&mut both, &m, 10, 100);
        assert_eq!(
            (both.n_nodes(), both.n_elems()),
            (2 * m.n_nodes(), 2 * m.n_elems())
        );
        assert_eq!(both.blocks(), [0, 1, 10, 11]);
        let gone: Vec<bool> = both.subdomain.iter().map(|&b| b >= 10).collect();
        let back = delete_elements(&both, &gone, None);
        assert_eq!((&back.nodes, &back.conn), (&m.nodes, &m.conn));
        assert_eq!(back.side_sets, m.side_sets);
    }

    #[test]
    fn cut_surface() {
        let m = square(4);
        let gone: Vec<bool> = m.subdomain.iter().map(|&b| b == 1).collect();
        let half = delete_elements(&m, &gone, Some((9, "cut")));
        assert!((area(&half) - 0.5).abs() < 1e-14);
        assert_eq!(half.side_sets[&9].len(), 4);
        for &(e, s) in &half.side_sets[&9] {
            assert_eq!(half.side_centroid(e as usize, s as usize)[0], 0.5);
        }
    }

    #[test]
    fn broken_blocks_share_no_node() {
        let mut m = square(4);
        let nodes = m.n_nodes();
        break_by_block(&mut m, &Break::Everywhere);
        // five nodes on the interface
        assert_eq!(m.n_nodes(), nodes + 5);
        assert!((area(&m) - 1.0).abs() < 1e-14);
        let of = |b: i32| -> BTreeSet<u32> {
            (0..m.n_elems())
                .filter(|&e| m.subdomain[e] == b)
                .flat_map(|e| m.elem(e).to_vec())
                .collect()
        };
        assert!(of(0).is_disjoint(&of(1)));
        assert_eq!(m.joined.len(), 1);
        let (a, b) = m.joined[0];
        assert_eq!((m.side_sets[&a].len(), m.side_sets[&b].len()), (4, 4));
    }

    #[test]
    fn rings_and_discs() {
        for (inner, angles) in [
            (0.5, [0.0, 360.0]),
            (0.0, [0.0, 360.0]),
            (0.5, [30.0, 120.0]),
        ] {
            let sectors = 90;
            let m = annulus(&Annulus {
                radii: vec![2.0, 1.0, inner],
                sectors,
                angles,
                quads: 0,
                triangles: 1,
            });
            // the elements have straight sides
            let step = (angles[1] - angles[0]).to_radians() / sectors as f64;
            let exact = (4.0 - inner * inner) * step.sin() * sectors as f64 / 2.0;
            assert!((area(&m) - exact).abs() < 1e-12, "{inner} {angles:?}");
        }
    }
}

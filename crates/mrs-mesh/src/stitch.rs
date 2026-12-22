// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Joining meshes at common boundaries, after libMesh's `UnstructuredMesh::stitch_meshes`.

use crate::{Mesh, Point, append, delete_elements};
use mrs_core::{Error, Result};
use std::collections::{BTreeMap, BTreeSet};

/// libMesh's `TOLERANCE`.
const TOLERANCE: f64 = 1e-6;

/// How nodes are matched and what happens to the common boundary.
#[derive(Clone, Copy, Debug)]
pub struct Stitch {
    /// Largest distance of matching nodes relative to the shortest edge of the two boundaries;
    /// without it the absolute distance 1e-6 counts.
    pub relative: Option<f64>,
    /// Remove the common sides from the two boundaries.
    pub clear: bool,
    /// Every node of the boundaries must have a partner.
    pub all: bool,
    /// Join nothing unless every node has a partner.
    pub all_or_nothing: bool,
}

impl Default for Stitch {
    fn default() -> Self {
        Self {
            relative: None,
            clear: true,
            all: false,
            all_or_nothing: false,
        }
    }
}

/// Nodes on the free sides of a boundary or in its node set, and the shortest distance between
/// two vertices of such a side.
fn boundary_nodes(m: &Mesh, id: i32) -> (Vec<u32>, f64) {
    let mut nodes: BTreeSet<u32> = m
        .node_sets
        .get(&id)
        .into_iter()
        .flatten()
        .copied()
        .collect();
    let nb = m.neighbors();
    let mut shortest = f64::INFINITY;
    for &(e, s) in m.side_sets.get(&id).into_iter().flatten() {
        if nb[e as usize][s as usize].is_some() {
            continue;
        }
        let on = m.side_nodes(e as usize, s as usize);
        let corners = m.types[e as usize].side_vertices(s as usize).len();
        for (i, &a) in on[..corners].iter().enumerate() {
            for &b in &on[..i] {
                shortest = shortest.min(distance(&m.nodes[a as usize], &m.nodes[b as usize]));
            }
        }
        nodes.extend(on);
    }
    (nodes.into_iter().collect(), shortest)
}

fn distance(a: &Point, b: &Point) -> f64 {
    (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt()
}

/// Adds `other` to the mesh and joins boundary `here` of the mesh with boundary `there` of the
/// other one. Block names of the other mesh are not taken over. Returns the number of nodes
/// that were joined.
pub fn stitch(m: &mut Mesh, other: &Mesh, here: i32, there: i32, how: Stitch) -> Result<usize> {
    let (mut mine, h1) = boundary_nodes(m, here);
    let (theirs, h2) = boundary_nodes(other, there);
    let shortest = h1.min(h2);
    if shortest < f64::EPSILON {
        return Err(Error::input(
            "Coincident nodes detected on source and/or target surface, stitching meshes is not possible.",
        ));
    }
    let tol = how.relative.map_or(TOLERANCE, |f| {
        f * if shortest.is_finite() { shortest } else { 1.0 }
    });
    let mut partner = partners(&m.nodes, &mut mine, &other.nodes, &theirs, tol)?;
    if partner.len() != mine.len() || partner.len() != theirs.len() {
        if how.all {
            return Err(Error::input(
                "Error: We expected the number of nodes to match.",
            ));
        }
        if how.all_or_nothing {
            partner.clear();
        }
    }
    let (nodes, elems) = (m.n_nodes() as u32, m.n_elems());
    let blocks = m.block_names.clone();
    append(m, other, 0, 0);
    m.block_names = blocks;
    // join the nodes and close the gaps in their numbers
    let mut to: Vec<u32> = (0..nodes).collect();
    let mut next = nodes;
    for n in 0..other.n_nodes() as u32 {
        to.push(match partner.get(&n) {
            Some(&k) => k,
            None => {
                m.nodes[next as usize] = other.nodes[n as usize];
                next += 1;
                next - 1
            }
        });
    }
    m.nodes.truncate(next as usize);
    let first = m.offsets[elems] as usize;
    for n in &mut m.conn[first..] {
        *n = to[*n as usize];
    }
    for set in m.node_sets.values_mut() {
        set.iter_mut().for_each(|n| *n = to[*n as usize]);
        set.sort_unstable();
        set.dedup();
    }
    if how.clear {
        clear(m, here, there);
    }
    Ok(partner.len())
}

/// For nodes of `theirs` the node of `mine` within a tolerance.
fn partners(
    here: &[Point],
    mine: &mut [u32],
    there: &[Point],
    theirs: &[u32],
    tol: f64,
) -> Result<BTreeMap<u32, u32>> {
    // nodes by their first coordinate, to look at near ones only
    let x = |n: &u32| here[*n as usize][0];
    mine.sort_by(|a, b| x(a).total_cmp(&x(b)));
    let mut partner: BTreeMap<u32, u32> = BTreeMap::new();
    for &n in theirs {
        let at = there[n as usize];
        let first = mine.partition_point(|k| x(k) < at[0] - tol);
        let near = mine[first..].iter().take_while(|k| x(k) <= at[0] + tol);
        let best = near
            .map(|&k| (distance(&here[k as usize], &at), k))
            .min_by(|a, b| a.0.total_cmp(&b.0));
        if let Some((_, k)) = best.filter(|b| b.0 < tol) {
            partner.insert(n, k);
        }
    }
    let used: BTreeSet<u32> = partner.values().copied().collect();
    if used.len() != partner.len() {
        return Err(Error::input(
            "Error: Found multiple matching nodes in stitch_meshes",
        ));
    }
    Ok(partner)
}

/// Joins boundary `there` of a mesh with its boundary `here` (`stitch_surfaces`). Returns the
/// number of nodes that were joined.
pub fn stitch_surfaces(m: &mut Mesh, here: i32, there: i32, how: Stitch) -> Result<usize> {
    let ((mut mine, h1), (mut theirs, h2)) = (boundary_nodes(m, here), boundary_nodes(m, there));
    let shared: BTreeSet<u32> = mine
        .iter()
        .filter(|n| theirs.contains(n))
        .copied()
        .collect();
    mine.retain(|n| !shared.contains(n));
    theirs.retain(|n| !shared.contains(n));
    let shortest = h1.min(h2);
    let tol = how.relative.map_or(TOLERANCE, |f| {
        f * if shortest.is_finite() { shortest } else { 1.0 }
    });
    let partner = partners(&m.nodes, &mut mine, &m.nodes, &theirs, tol)?;
    let to = |n: &mut u32| *n = partner.get(n).copied().unwrap_or(*n);
    m.conn.iter_mut().for_each(to);
    for set in m.node_sets.values_mut() {
        set.iter_mut().for_each(to);
        set.sort_unstable();
        set.dedup();
    }
    // the joined nodes go
    *m = delete_elements(m, &vec![false; m.n_elems()], None);
    if how.clear {
        clear(m, here, there);
    }
    Ok(partner.len())
}

/// Takes the sides between two boundaries, and their nodes, out of the boundaries.
fn clear(m: &mut Mesh, a: i32, b: i32) {
    let on = |id: i32| -> BTreeSet<(u32, u8)> {
        m.side_sets
            .get(&id)
            .into_iter()
            .flatten()
            .copied()
            .collect()
    };
    let (sides_a, sides_b) = (on(a), on(b));
    let mut gone = [BTreeSet::new(), BTreeSet::new()];
    for [e, s, f, t] in m.internal_sides() {
        let (x, y) = ((e, s as u8), (f, t as u8));
        for (x, y) in [(x, y), (y, x)] {
            if sides_a.contains(&x) && sides_b.contains(&y) {
                gone[0].insert(x);
                gone[1].insert(y);
            }
        }
    }
    for (id, gone) in [a, b].into_iter().zip(&gone) {
        let nodes: BTreeSet<u32> = (gone.iter())
            .flat_map(|&(e, s)| m.side_nodes(e as usize, s as usize))
            .collect();
        if let Some(set) = m.side_sets.get_mut(&id) {
            set.retain(|s| !gone.contains(s));
        }
        if let Some(set) = m.node_sets.get_mut(&id) {
            set.retain(|n| !nodes.contains(n));
        }
    }
    m.side_sets.retain(|_, s| !s.is_empty());
    m.node_sets.retain(|_, s| !s.is_empty());
    let (sides, nodes) = (&m.side_sets, &m.node_sets);
    (m.boundary_names).retain(|id, _| sides.contains_key(id) || nodes.contains_key(id));
}

/// Joins a row of meshes, each to the next, two at a time as MOOSE does.
pub fn stitch_row(mut row: Vec<Mesh>, here: i32, there: i32) -> Result<Mesh> {
    while row.len() > 1 {
        let mut half = Vec::with_capacity(row.len().div_ceil(2));
        let mut all = row.into_iter();
        while let Some(mut left) = all.next() {
            if let Some(right) = all.next() {
                stitch(&mut left, &right, here, there, Stitch::default())?;
            }
            half.push(left);
        }
        row = half;
    }
    row.pop()
        .ok_or_else(|| Error::input("there are no meshes to stitch"))
}

/// Gives a boundary another number; an existing boundary of that number takes its sides.
pub fn renumber_boundary(m: &mut Mesh, from: i32, to: i32) {
    if from == to {
        return;
    }
    if let Some(set) = m.side_sets.remove(&from) {
        let all = m.side_sets.entry(to).or_default();
        all.extend(set);
        all.sort_unstable();
        all.dedup();
    }
    if let Some(set) = m.node_sets.remove(&from) {
        let all = m.node_sets.entry(to).or_default();
        all.extend(set);
        all.sort_unstable();
        all.dedup();
    }
    if let Some(name) = m.boundary_names.remove(&from) {
        m.boundary_names.insert(to, name);
    }
}

/// Moves every vertex inside a block to the mean of its neighbours along the edges, as
/// libMesh's `LaplaceMeshSmoother`; all nodes at once. The other nodes inside go to the mean
/// of the vertices around them.
pub fn smooth(m: &mut Mesh, iterations: usize) {
    let nb = m.neighbors();
    let mut fixed = vec![false; m.n_nodes()];
    let mut edges: Vec<Vec<u32>> = vec![Vec::new(); m.n_nodes()];
    for (e, others) in nb.iter().enumerate() {
        for (s, other) in others.iter().enumerate() {
            let on = m.side_nodes(e, s);
            if other.is_none_or(|o| m.subdomain[o as usize] != m.subdomain[e]) {
                on.iter().for_each(|&n| fixed[n as usize] = true);
            }
            if other.is_none_or(|o| e as u32 > o) {
                let n = m.types[e].side_type(s).n_vertices();
                for k in 0..if n > 2 { n } else { 1 } {
                    let (a, b) = (on[k], on[(k + 1) % n]);
                    edges[a as usize].push(b);
                    edges[b as usize].push(a);
                }
            }
        }
    }
    for near in &mut edges {
        near.sort_unstable();
        near.dedup();
    }
    for _ in 0..iterations {
        let old = m.nodes.clone();
        for (n, near) in edges.iter().enumerate() {
            if fixed[n] || near.is_empty() {
                continue;
            }
            m.nodes[n] = std::array::from_fn(|k| {
                near.iter().map(|&i| old[i as usize][k]).sum::<f64>() / near.len() as f64
            });
        }
    }
    for e in 0..m.n_elems() {
        let t = m.types[e];
        for i in t.n_vertices()..t.n_nodes() {
            let n = m.elem(e)[i] as usize;
            if !fixed[n] {
                let near: Vec<u32> = t.vertices_around(i).map(|v| m.elem(e)[v]).collect();
                m.nodes[n] = std::array::from_fn(|k| {
                    let sum: f64 = near.iter().map(|&v| m.nodes[v as usize][k]).sum();
                    sum / near.len() as f64
                });
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ElemType::{Quad4, Quad9, Tri3};
    use crate::{Box3, Disc, ElemType, Layers, extrude, generate, quarter_disc, section_order};

    fn square(n: usize, x: f64, t: ElemType) -> Mesh {
        let b = Box3 {
            dim: 2,
            n: [n, n, 0],
            min: [x, 0.0, 0.0],
            max: [x + 1.0, 1.0, 0.0],
            bias: [1.0; 3],
        };
        generate(&b, t).unwrap()
    }

    fn area(m: &Mesh) -> f64 {
        let one = |e: usize| {
            let on = &m.elem(e)[..m.types[e].n_vertices()];
            let x = |i: usize| m.nodes[on[i % on.len()] as usize];
            let sum: f64 = (0..on.len())
                .map(|i| x(i)[0] * x(i + 1)[1] - x(i + 1)[0] * x(i)[1])
                .sum();
            assert!(sum > 0.0, "element {e} is turned over");
            sum / 2.0
        };
        (0..m.n_elems()).map(one).sum()
    }

    #[test]
    fn stitching_joins_nodes_and_clears_the_boundary() {
        for t in [Quad4, Quad9, Tri3] {
            let mut m = square(3, 0.0, t);
            let other = square(3, 1.0, t);
            // the right boundary has the number 1, the left one 3
            let both = m.n_nodes() + other.n_nodes();
            let joined = stitch(&mut m, &other, 1, 3, Stitch::default()).unwrap();
            assert_eq!(joined, if t == Quad9 { 7 } else { 4 });
            assert_eq!(m.n_nodes(), both - joined);
            assert!((area(&m) - 2.0).abs() < 1e-14);
            // the outer ends remain
            assert_eq!((m.side_sets[&1].len(), m.side_sets[&3].len()), (3, 3));
            assert_eq!(m.side_sets[&0].len(), 6);
        }
    }

    #[test]
    fn boundaries_that_do_not_match_are_errors_on_request() {
        let (m, other) = (square(2, 0.0, Quad4), square(4, 1.0, Quad4));
        let mut how = Stitch::default();
        assert_eq!(stitch(&mut m.clone(), &other, 1, 3, how).unwrap(), 3);
        how.all_or_nothing = true;
        assert_eq!(stitch(&mut m.clone(), &other, 1, 3, how).unwrap(), 0);
        how.all = true;
        assert!(stitch(&mut m.clone(), &other, 1, 3, how).is_err());
    }

    #[test]
    fn quarter_discs_have_the_area_of_the_circle_or_the_square() {
        for (sectors, rings) in [(2, vec![1, 1]), (2, vec![2, 3]), (6, vec![2, 3])] {
            for (radii, rings) in [
                (vec![0.4, 0.7], rings.clone()),
                (vec![0.5], rings.clone()),
                (vec![0.3, 0.5], [rings.clone(), vec![2]].concat()),
            ] {
                let pitch = (rings.len() > radii.len()).then_some(2.0);
                let r = radii[radii.len() - 1];
                let want = match pitch {
                    Some(_) => 1.0,
                    None => std::f64::consts::PI * r * r / 4.0,
                };
                let d = Disc {
                    sectors,
                    radii,
                    rings,
                    pitch,
                    keep_volumes: true,
                };
                let mut m = quarter_disc(&d);
                assert!((area(&m) - want).abs() < 1e-12, "{} {want}", area(&m));
                // every free side lies on exactly one boundary
                let free: usize = (m.neighbors().iter())
                    .map(|n| n.iter().filter(|o| o.is_none()).count())
                    .sum();
                assert_eq!(free, m.side_sets.values().map(Vec::len).sum::<usize>());
                smooth(&mut m, 2);
                assert!((area(&m) - want).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn extrusion_makes_right_handed_layers() {
        for t in [Quad4, Quad9, ElemType::Quad8] {
            for up in [1.0, -1.0] {
                let mut m = square(2, 0.0, if t == Quad4 { Quad4 } else { Quad9 });
                if t == ElemType::Quad8 {
                    m = crate::reduce(&m, |_| t);
                }
                let order = section_order(&m);
                let at = |k: usize| {
                    let z = up * k as f64 / order as f64;
                    m.nodes.iter().map(|x| [x[0], x[1], z]).collect()
                };
                let layers = Layers {
                    nodes: (0..=3 * order).map(at).collect(),
                    block: &|l, b| b + l as i32,
                    boundary: &|_, b| b,
                    flip: true,
                };
                let x = extrude(&m, &layers).unwrap();
                assert_eq!(x.mesh.n_elems(), 12);
                assert_eq!(x.mesh.blocks(), [0, 1, 2]);
                for (e, s) in x.ends(2, true) {
                    let n = crate::outward_normal(&x.mesh, e as usize, s as usize);
                    assert!((n[2] - up).abs() < 1e-12);
                }
                let walls: usize = x.mesh.side_sets.values().map(Vec::len).sum();
                assert_eq!(walls, 3 * 8);
                let nb = x.mesh.neighbors();
                for &(e, s) in x.mesh.side_sets.values().flatten() {
                    assert!(nb[e as usize][s as usize].is_none());
                    let n = crate::outward_normal(&x.mesh, e as usize, s as usize);
                    assert!(n[2].abs() < 1e-12);
                }
                // turned elements still fit: 2 sides between layers for each element
                let free = nb.iter().flatten().filter(|o| o.is_none()).count();
                assert_eq!(free, walls + 8);
            }
        }
    }
}

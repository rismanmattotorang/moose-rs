// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Local refinement and coarsening (`MeshRefinement`).
//!
//! A [`Forest`] keeps all elements that were ever split, with their children. The elements
//! without children are the active ones; they make the mesh that is solved on. Elements that
//! touch along a side differ by at most one level.

use crate::refine::{Child, children, on_side};
use crate::wrap::{Counterparts, Wrap, Wrapped, counterparts};
use crate::{ElemType, Mesh, Point};
use mrs_core::{Error, Result};
use std::collections::HashMap;

/// What to do with an active element.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Mark {
    Coarsen,
    #[default]
    Keep,
    Refine,
}

/// Where an active element comes from, in numbers of the active elements before the change.
#[derive(Clone, Debug)]
pub enum Origin {
    Same(u32),
    /// A child, with its place in the reference element of the old one.
    Part(u32, Child),
    /// The old children, with their places in the new element.
    Union(Vec<(u32, Child)>),
}

/// The change of a mesh.
pub struct Change {
    pub mesh: Mesh,
    /// For every element of the new mesh.
    pub origins: Vec<Origin>,
    /// New number of every old node.
    pub nodes: Vec<Option<u32>>,
}

/// Parent nodes that define the position of a node, with their weights.
type Key = Vec<(u32, i64)>;
type Shape<'a> = &'a dyn Fn(ElemType, usize, [f64; 3]) -> f64;

#[derive(Clone, Debug)]
pub struct Forest {
    /// Elements of all levels; the sets have the sides of all levels too.
    all: Mesh,
    level: Vec<u8>,
    parent: Vec<Option<u32>>,
    children: Vec<Vec<u32>>,
    made: HashMap<Key, u32>,
    /// Periodic boundaries: levels differ by at most one across them too.
    pub wraps: Vec<Wrap>,
    /// Levels of neighbours differ by at most one.
    pub graded: bool,
}

/// State of an element while the marks are made compatible.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Flag {
    Mark(Mark),
    /// Has children that stay, or that all vanish.
    Inactive,
    CoarsenInactive,
}
const COARSEN: Flag = Flag::Mark(Mark::Coarsen);
const KEEP: Flag = Flag::Mark(Mark::Keep);
const REFINE: Flag = Flag::Mark(Mark::Refine);

impl Forest {
    pub fn new(mesh: &Mesh) -> Result<Self> {
        if !mesh.parents.is_empty() || !mesh.joined.is_empty() {
            let text = "adaptivity with elements of lower dimension or joined boundaries is not ported yet";
            return Err(Error::not_ported(text));
        }
        let n = mesh.n_elems();
        Ok(Self {
            all: mesh.clone(),
            level: vec![0; n],
            parent: vec![None; n],
            children: vec![Vec::new(); n],
            made: HashMap::new(),
            wraps: Vec::new(),
            graded: true,
        })
    }

    /// The nodes of all levels.
    pub fn nodes_mut(&mut self) -> &mut Vec<Point> {
        &mut self.all.nodes
    }

    /// Whether `mesh` is the finest level as it was made.
    pub fn describes(&self, mesh: &Mesh) -> bool {
        self.mesh().is_ok_and(|m| {
            m.nodes == mesh.nodes
                && m.conn == mesh.conn
                && m.subdomain == mesh.subdomain
                && m.side_sets == mesh.side_sets
        })
    }

    /// Elements of the present mesh that can be merged: the children of parents without
    /// grandchildren.
    pub fn families(&self) -> Vec<Vec<usize>> {
        let mut number = vec![None; self.children.len()];
        for (i, e) in self.active().enumerate() {
            number[e] = Some(i);
        }
        let of = |c: &Vec<u32>| c.iter().map(|&c| number[c as usize]).collect();
        let parents = self.children.iter().filter(|c| !c.is_empty());
        parents.filter_map(of).collect()
    }

    fn active(&self) -> impl Iterator<Item = usize> + '_ {
        (0..self.children.len()).filter(|&e| self.children[e].is_empty())
    }

    /// The elements beside every side: of the same level, or active and coarser
    /// (`find_neighbors`).
    fn neighbors(&self, across: &[Counterparts]) -> Vec<Vec<Option<u32>>> {
        let mut out: Vec<Vec<Option<u32>>> = (self.all.types.iter())
            .map(|t| vec![None; t.n_sides()])
            .collect();
        let mut owner: HashMap<(u8, Vec<u32>), (usize, usize)> = HashMap::new();
        for e in 0..self.all.n_elems() {
            let t = self.all.types[e];
            for s in 0..t.n_sides() {
                let at = |&i: &u8| self.all.elem(e)[i as usize];
                let mut key: Vec<u32> = t.side_vertices(s).iter().map(at).collect();
                key.sort_unstable();
                if let Some((f, r)) = owner.insert((self.level[e], key), (e, s)) {
                    out[f][r] = Some(e as u32);
                    out[e][s] = Some(f as u32);
                }
            }
        }
        if !across.is_empty() {
            for (&(level, ref key), &(e, s)) in &owner {
                if out[e][s].is_some() {
                    continue;
                }
                let mut keys = across.iter().filter_map(|c| c.of(key));
                let there = keys.find_map(|k| owner.get(&(level, k)));
                out[e][s] = there.map(|&(f, _)| f as u32);
            }
        }
        // parents come before their children, so theirs are known
        for e in 0..self.all.n_elems() {
            let Some(p) = self.parent[e].map(|p| p as usize) else {
                continue;
            };
            for s in 0..out[e].len() {
                if out[e][s].is_none()
                    && let Some(big) = self.outer_side(e, s)
                {
                    out[e][s] = out[p][big];
                }
            }
        }
        out
    }

    /// The side of the parent on which a side of a child lies.
    fn outer_side(&self, e: usize, s: usize) -> Option<usize> {
        let p = self.parent[e]? as usize;
        let t = self.all.types[e];
        let child = self.place(p, e).ok()?;
        let on = |big: &usize| {
            let mut v = t.side_vertices(s).iter();
            v.all(|&v| on_side(t, *big, child.map(t.node_ref(v as usize))))
        };
        (0..t.n_sides()).find(on)
    }

    /// Place of a child in its parent.
    fn place(&self, p: usize, e: usize) -> Result<Child> {
        let k = self.children[p].iter().position(|&c| c as usize == e);
        let all = children(self.all.types[p], &self.corners(p))?;
        k.and_then(|k| all.into_iter().nth(k))
            .ok_or_else(|| Error::input("an element is not a child of its parent"))
    }

    fn corners(&self, e: usize) -> Vec<Point> {
        let n = self.all.types[e].n_vertices();
        (self.all.elem(e)[..n].iter())
            .map(|&n| self.all.nodes[n as usize])
            .collect()
    }

    /// Changes marks until the mesh stays graded (`_smooth_flags`).
    fn smooth(&self, flags: &mut [Flag], beside: &[Vec<Option<u32>>]) {
        loop {
            let mut done = self.settle_coarsening(flags, beside);
            done &= self.settle_refinement(flags, beside);
            done &= !self.fill_islands(flags, beside);
            if done {
                return;
            }
        }
    }

    /// `make_coarsening_compatible`; true if no mark for refinement can be concerned.
    fn settle_coarsening(&self, flags: &mut [Flag], beside: &[Vec<Option<u32>>]) -> bool {
        for e in self.active() {
            if self.level[e] == 0 && flags[e] == COARSEN {
                flags[e] = KEEP;
            }
        }
        loop {
            loop {
                let mut settled = true;
                for e in self.active() {
                    let stays = |n: &u32| {
                        let n = *n as usize;
                        !self.children[n].is_empty()
                            || self.level[n] == self.level[e] && flags[n] == REFINE
                    };
                    if flags[e] == COARSEN && beside[e].iter().flatten().any(stays) {
                        flags[e] = KEEP;
                        settled = false;
                    }
                }
                if settled {
                    break;
                }
            }
            // children vanish together or not at all
            let mut settled = true;
            for p in (0..self.children.len()).filter(|&p| !self.children[p].is_empty()) {
                let kids = &self.children[p];
                let all = kids.iter().all(|&c| flags[c as usize] == COARSEN);
                flags[p] = if all {
                    Flag::CoarsenInactive
                } else {
                    Flag::Inactive
                };
                for &c in kids {
                    if !all && flags[c as usize] == COARSEN {
                        flags[c as usize] = KEEP;
                        settled = false;
                    }
                }
            }
            if settled {
                return true;
            }
        }
    }

    /// `make_refinement_compatible`
    fn settle_refinement(&self, flags: &mut [Flag], beside: &[Vec<Option<u32>>]) -> bool {
        let mut compatible = true;
        loop {
            let mut settled = true;
            for e in self.active() {
                if flags[e] != REFINE {
                    continue;
                }
                for n in beside[e].iter().flatten().map(|&n| n as usize) {
                    if !self.children[n].is_empty() {
                        continue;
                    }
                    let new = match self.level[n] == self.level[e] {
                        true if flags[n] == COARSEN => KEEP,
                        false if self.level[n] < self.level[e] && flags[n] != REFINE => REFINE,
                        _ => continue,
                    };
                    flags[n] = new;
                    if let Some(p) = self.parent[n] {
                        flags[p as usize] = Flag::Inactive;
                    }
                    (settled, compatible) = (false, false);
                }
            }
            if settled {
                return compatible;
            }
        }
    }

    /// Refines what would lie alone among finer elements (`eliminate_unrefined_patches`).
    fn fill_islands(&self, flags: &mut [Flag], beside: &[Vec<Option<u32>>]) -> bool {
        let mut changed = false;
        for e in 0..self.children.len() {
            if !self.children[e].is_empty() || flags[e] == REFINE {
                continue;
            }
            let mut at = e;
            if flags[e] == COARSEN {
                match self.parent[e] {
                    Some(p) if flags[p as usize] == Flag::CoarsenInactive => at = p as usize,
                    _ => continue,
                }
            }
            // the element must have neighbours, all of which end up finer
            let finer = |n: &Option<u32>| {
                n.is_some_and(|n| {
                    let n = n as usize;
                    let active = self.children[n].is_empty();
                    !(self.level[n] < self.level[at]
                        || active && flags[n] != REFINE
                        || flags[n] == Flag::CoarsenInactive)
                })
            };
            if beside[e].iter().all(Option::is_none) || !beside[at].iter().all(finer) {
                continue;
            }
            if flags[at] == Flag::CoarsenInactive {
                for &c in &self.children[at] {
                    flags[c as usize] = KEEP;
                }
                flags[at] = Flag::Inactive;
            } else {
                flags[at] = REFINE;
            }
            changed = true;
        }
        changed
    }

    /// Refines and coarsens as marked, by number of the active elements. `None` if nothing
    /// changes (`refine_and_coarsen_elements`).
    pub fn adapt(&mut self, marks: &[Mark], shape: Shape) -> Result<Option<Change>> {
        if marks.iter().all(|m| *m == Mark::Keep) {
            return Ok(None);
        }
        let old: Vec<usize> = self.active().collect();
        let mut number = vec![u32::MAX; self.children.len()];
        let mut flags = vec![Flag::Inactive; self.children.len()];
        for (i, (&e, &m)) in old.iter().zip(marks).enumerate() {
            number[e] = i as u32;
            flags[e] = Flag::Mark(m);
        }
        if self.graded {
            let across = counterparts(&self.wraps, &self.all)?;
            self.smooth(&mut flags, &self.neighbors(&across));
        }
        let mut from: Vec<Option<Origin>> = Vec::with_capacity(flags.len());
        let mut gone = vec![false; flags.len()];
        for e in 0..flags.len() {
            from.push(match flags[e] {
                Flag::CoarsenInactive => {
                    let places = children(self.all.types[e], &self.corners(e))?;
                    let kids = self.children[e].iter().map(|&c| number[c as usize]);
                    Some(Origin::Union(kids.zip(places).collect()))
                }
                Flag::Inactive => None,
                Flag::Mark(_) => Some(Origin::Same(number[e])),
            });
        }
        let split: Vec<usize> = old
            .iter()
            .copied()
            .filter(|&e| flags[e] == REFINE)
            .collect();
        let mut merged = false;
        for e in 0..flags.len() {
            if flags[e] == Flag::CoarsenInactive {
                merged = true;
                for c in std::mem::take(&mut self.children[e]) {
                    gone[c as usize] = true;
                }
            }
        }
        if split.is_empty() && !merged {
            return Ok(None);
        }
        let mut sides_of: HashMap<(u32, u8), Vec<i32>> = HashMap::new();
        for (&id, set) in &self.all.side_sets {
            for &s in set {
                sides_of.entry(s).or_default().push(id);
            }
        }
        for e in split {
            for (c, origin) in self.split(e, shape, &sides_of)? {
                debug_assert_eq!(c, from.len());
                from.push(Some(Origin::Part(number[e], origin)));
                gone.push(false);
            }
            from[e] = None;
        }
        let nodes = self.compact(&gone);
        let mut kept = gone.iter();
        from.retain(|_| kept.next() == Some(&false));
        Ok(Some(Change {
            mesh: self.mesh()?,
            origins: from.into_iter().flatten().collect(),
            nodes,
        }))
    }

    /// Splits an element (`Elem::refine`).
    fn split(
        &mut self,
        e: usize,
        shape: Shape,
        sides_of: &HashMap<(u32, u8), Vec<i32>>,
    ) -> Result<Vec<(usize, Child)>> {
        let t = self.all.types[e];
        let parent = self.all.elem(e).to_vec();
        let mut out = Vec::new();
        for child in children(t, &self.corners(e))? {
            let refs: Vec<[f64; 3]> = (0..t.n_nodes()).map(|i| child.map(t.node_ref(i))).collect();
            let mut nodes = Vec::with_capacity(refs.len());
            for r in &refs {
                let (mut key, mut x): (Key, Point) = (Vec::new(), [0.0; 3]);
                for (i, &n) in parent.iter().enumerate() {
                    let w = shape(t, i, *r);
                    if w.abs() > 1e-12 {
                        key.push((n, (w * 1e9).round() as i64));
                        (0..3).for_each(|k| x[k] += w * self.all.nodes[n as usize][k]);
                    }
                }
                key.sort_unstable();
                if let [(n, _)] = key[..] {
                    nodes.push(n);
                    continue;
                }
                let next = self.all.nodes.len() as u32;
                let id = *self.made.entry(key).or_insert(next);
                if id == next {
                    self.all.nodes.push(x);
                }
                nodes.push(id);
            }
            let new = self.all.n_elems();
            self.all.add_elem(t, &nodes, self.all.subdomain[e]);
            for s in 0..t.n_sides() {
                for big in 0..t.n_sides() {
                    let Some(ids) = sides_of.get(&(e as u32, big as u8)) else {
                        continue;
                    };
                    let mut v = t.side_vertices(s).iter();
                    if v.all(|&v| on_side(t, big, refs[v as usize])) {
                        for id in ids {
                            let set = self.all.side_sets.entry(*id).or_default();
                            set.push((new as u32, s as u8));
                        }
                    }
                }
            }
            for (_, ids) in &mut self.all.integers {
                ids.resize(new + 1, crate::NO_ID);
                ids[new] = ids[e];
            }
            self.level.push(self.level[e] + 1);
            self.parent.push(Some(e as u32));
            self.children.push(Vec::new());
            self.children[e].push(new as u32);
            out.push((new, child));
        }
        Ok(out)
    }

    /// Removes elements and unused nodes, and numbers the rest anew. Returns the new numbers of
    /// the nodes.
    fn compact(&mut self, gone: &[bool]) -> Vec<Option<u32>> {
        let mut to = vec![u32::MAX; gone.len()];
        let kept: Vec<usize> = (0..gone.len()).filter(|&e| !gone[e]).collect();
        kept.iter().enumerate().for_each(|(i, &e)| to[e] = i as u32);
        let old = &self.all;
        let mut used = vec![false; old.nodes.len()];
        let mut order: Vec<u32> = Vec::new();
        for &n in kept.iter().flat_map(|&e| old.elem(e)) {
            if !std::mem::replace(&mut used[n as usize], true) {
                order.push(n);
            }
        }
        if old.keeps_numbers {
            order.sort_unstable();
        }
        let mut node = vec![None; used.len()];
        for (i, &n) in order.iter().enumerate() {
            node[n as usize] = Some(i as u32);
        }
        let mut new = Mesh {
            nodes: order.iter().map(|&n| old.nodes[n as usize]).collect(),
            types: Vec::new(),
            offsets: vec![0],
            conn: Vec::new(),
            subdomain: Vec::new(),
            ..old.clone()
        };
        for &e in &kept {
            let nodes: Vec<u32> = (old.elem(e).iter())
                .filter_map(|&n| node[n as usize])
                .collect();
            new.add_elem(old.types[e], &nodes, old.subdomain[e]);
        }
        for ((_, ids), (_, was)) in new.integers.iter_mut().zip(&old.integers) {
            *ids = kept.iter().map(|&e| was[e]).collect();
        }
        for set in new.side_sets.values_mut() {
            set.retain(|s| !gone[s.0 as usize]);
            set.iter_mut().for_each(|s| s.0 = to[s.0 as usize]);
        }
        for set in new.node_sets.values_mut() {
            *set = set.iter().filter_map(|&n| node[n as usize]).collect();
        }
        new.node_sets_from_side_sets();
        self.all = new;
        self.level = kept.iter().map(|&e| self.level[e]).collect();
        self.parent = (kept.iter())
            .map(|&e| self.parent[e].map(|p| to[p as usize]))
            .collect();
        self.children = (kept.iter())
            .map(|&e| self.children[e].iter().map(|&c| to[c as usize]).collect())
            .collect();
        let made = std::mem::take(&mut self.made);
        for (key, n) in made {
            let key: Option<Key> = (key.iter())
                .map(|&(n, w)| node[n as usize].map(|n| (n, w)))
                .collect();
            if let (Some(mut key), Some(n)) = (key, node[n as usize]) {
                key.sort_unstable();
                self.made.insert(key, n);
            }
        }
        node
    }

    /// The active elements, with their levels and the sides where levels meet.
    fn mesh(&self) -> Result<Mesh> {
        let active: Vec<usize> = self.active().collect();
        let mut to = vec![u32::MAX; self.children.len()];
        active
            .iter()
            .enumerate()
            .for_each(|(i, &e)| to[e] = i as u32);
        let all = &self.all;
        let mut out = Mesh {
            types: Vec::new(),
            offsets: vec![0],
            conn: Vec::new(),
            subdomain: Vec::new(),
            ..all.clone()
        };
        for &e in &active {
            out.add_elem(all.types[e], all.elem(e), all.subdomain[e]);
        }
        for ((_, ids), (_, was)) in out.integers.iter_mut().zip(&all.integers) {
            *ids = active.iter().map(|&e| was[e]).collect();
        }
        for set in out.side_sets.values_mut() {
            set.retain(|s| to[s.0 as usize] != u32::MAX);
            set.iter_mut().for_each(|s| s.0 = to[s.0 as usize]);
            set.sort_unstable();
        }
        out.levels = active.iter().map(|&e| self.level[e]).collect();
        let across = counterparts(&self.wraps, all)?;
        let beside = self.neighbors(&across);
        for &e in &active {
            for (s, n) in beside[e].iter().enumerate() {
                let Some(n) = n.map(|n| n as usize) else {
                    continue;
                };
                if self.level[n] >= self.level[e] || !self.children[n].is_empty() {
                    continue;
                }
                // the side of the coarse one that faces the parent
                let big = self.outer_side(e, s).zip(self.parent[e]);
                let nodes = big.map(|(b, p)| self.side_key(p as usize, b));
                let back = (0..beside[n].len()).find(|&r| Some(self.side_key(n, r)) == nodes);
                // elements in a row share the node itself
                if let Some(back) = back.filter(|_| all.types[e].dim() > 1) {
                    out.hanging.push([to[e], s as u32, to[n], back as u32]);
                    continue;
                }
                let Some(nodes) = nodes else { continue };
                for c in &across {
                    let key = c.of(&nodes);
                    let found = (0..beside[n].len())
                        .find(|&r| key.is_some() && Some(self.side_key(n, r)) == key);
                    if let Some(r) = found {
                        let t = all.types[e];
                        let at = |&i: &u8| (c.image)(&all.nodes[all.elem(e)[i as usize] as usize]);
                        out.wrapped.push(Wrapped {
                            at: [to[e], s as u32, to[n], r as u32],
                            places: t.side_nodes(s).iter().map(at).collect(),
                            vars: c.vars.clone(),
                        });
                        break;
                    }
                }
            }
        }
        Ok(out)
    }

    fn side_key(&self, e: usize, s: usize) -> Vec<u32> {
        let v = self.all.types[e].side_vertices(s).iter();
        let mut key: Vec<u32> = v.map(|&i| self.all.elem(e)[i as usize]).collect();
        key.sort_unstable();
        key
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn bilinear(_: ElemType, i: usize, r: [f64; 3]) -> f64 {
        let s = [[-1.0, -1.0], [1.0, -1.0], [1.0, 1.0], [-1.0, 1.0]][i];
        (1.0 + s[0] * r[0]) * (1.0 + s[1] * r[1]) / 4.0
    }

    fn squares(n: usize) -> Mesh {
        let mut m = Mesh::new(2);
        let at = |i: usize, j: usize| (j * (n + 1) + i) as u32;
        for j in 0..=n {
            for i in 0..=n {
                m.nodes.push([i as f64, j as f64, 0.0]);
            }
        }
        for j in 0..n {
            for i in 0..n {
                let nodes = [at(i, j), at(i + 1, j), at(i + 1, j + 1), at(i, j + 1)];
                m.add_elem(ElemType::Quad4, &nodes, 0);
            }
        }
        m
    }

    fn area(m: &Mesh) -> f64 {
        let of = |e: usize| {
            let x: Vec<Point> = m.elem(e).iter().map(|&n| m.nodes[n as usize]).collect();
            (x[2][0] - x[0][0]) * (x[2][1] - x[0][1])
        };
        (0..m.n_elems()).map(of).sum()
    }

    fn marked(n: usize, at: &[usize], m: Mark) -> Vec<Mark> {
        (0..n)
            .map(|e| if at.contains(&e) { m } else { Mark::Keep })
            .collect()
    }

    #[test]
    fn a_split_element_hangs_on_its_neighbours() {
        let mut f = Forest::new(&squares(3)).expect("plain mesh");
        let c = f.adapt(&marked(9, &[4], Mark::Refine), &bilinear);
        let c = c.expect("squares").expect("a change");
        assert_eq!(c.mesh.n_elems(), 12);
        assert_eq!(c.mesh.n_nodes(), 16 + 5);
        assert_eq!(c.mesh.hanging.len(), 8);
        assert!((area(&c.mesh) - 9.0).abs() < 1e-14);
        // and back
        let c = f.adapt(&marked(12, &[8, 9, 10, 11], Mark::Coarsen), &bilinear);
        let c = c.expect("squares").expect("a change");
        assert_eq!((c.mesh.n_elems(), c.mesh.n_nodes()), (9, 16));
        assert!(c.mesh.hanging.is_empty());
        assert_eq!(
            c.origins
                .iter()
                .filter(|o| matches!(o, Origin::Union(_)))
                .count(),
            1
        );
    }

    #[test]
    fn levels_differ_by_one_across_sides() {
        let mut f = Forest::new(&squares(4)).expect("plain mesh");
        let mut m = squares(4);
        for _ in 0..4 {
            // always the element at the same corner of the middle
            let hit = (0..m.n_elems()).find(|&e| {
                let c = m.centroid(e);
                let h =
                    0.5 * (m.nodes[m.elem(e)[2] as usize][0] - m.nodes[m.elem(e)[0] as usize][0]);
                (c[0] - h - 2.0).abs() < 1e-12 && (c[1] - h - 2.0).abs() < 1e-12
            });
            let marks = marked(m.n_elems(), &[hit.expect("an element")], Mark::Refine);
            m = f
                .adapt(&marks, &bilinear)
                .expect("squares")
                .expect("a change")
                .mesh;
            assert!((area(&m) - 16.0).abs() < 1e-12);
            for [a, _, b, _] in &m.hanging {
                assert_eq!(m.levels[*a as usize], m.levels[*b as usize] + 1);
            }
        }
        assert_eq!(m.levels.iter().max(), Some(&4));
    }

    #[test]
    fn an_island_is_refined_too() {
        let mut f = Forest::new(&squares(3)).expect("plain mesh");
        let around = [1, 3, 5, 7];
        let c = f.adapt(&marked(9, &around, Mark::Refine), &bilinear);
        let c = c.expect("squares").expect("a change");
        assert_eq!(c.mesh.n_elems(), 4 + 5 * 4);
    }
}

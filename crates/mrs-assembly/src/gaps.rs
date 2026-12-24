// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Values across gaps, and sources on the other side (`GapHeatPointSourceMaster`).
//!
//! Searches on the mesh as given are done once, at set-up; those on the displaced mesh are
//! repeated when it has moved ([`Assembler::follow`]). The sources are summed serially after the
//! coloured sweeps, so that the result does not depend on the threads.

use crate::{Assembler, Parts, Physics, Pick, Scratch, State, Term};
use mrs_core::{Error, Result};
use mrs_dof::DofMap;
use mrs_fe::{Contact, Family, FeType, Locator, QpGeom};
use mrs_mesh::{Mesh, Point};
use mrs_objects::Smoothing;
use mrs_objects::{Across, Coupled};
use std::collections::{BTreeMap, BTreeSet};

/// A search from boundary `here` for the closest points on boundary `paired`, and the
/// variable whose value there is wanted.
#[derive(Clone, Copy, Debug)]
pub struct GapSpec {
    pub here: i32,
    pub paired: i32,
    pub order: u8,
    pub of: Coupled,
    pub tolerance: f64,
    /// On the displaced mesh.
    pub moved: bool,
    pub smoothing: Option<Smoothing>,
    /// Search only among this many nodes, those closest on the mesh as given
    /// (`patch_update_strategy = never`).
    pub patch: Option<usize>,
}

impl GapSpec {
    /// Whether the search depends on the solution.
    fn follows(&self) -> bool {
        self.moved || matches!(self.smoothing, Some(Smoothing::Nodes(_)))
    }
}

/// Puts the flux that leaves each node of a gap's near side into the rows of `var` at the
/// closest point of its far side.
#[derive(Clone, Copy, Debug)]
pub struct GapSource {
    pub gap: usize,
    pub var: usize,
}

/// A closest point, and the weights of the unknowns in the value there.
#[derive(Clone, Debug)]
struct Held {
    at: Across,
    contact: Contact,
    weights: Vec<(usize, f64)>,
}

/// The searches that follow the solution.
#[derive(Clone, Debug)]
pub struct Moving {
    mesh: Mesh,
    /// Normals at the nodes with which the last search was done.
    normals: Vec<f64>,
    gaps: Vec<Option<Gap>>,
    /// The segments between surfaces, or why there are none.
    pub(crate) mortars: Vec<Option<Result<crate::mortar::Interface>>>,
}

#[derive(Clone, Debug)]
pub(crate) struct Gap {
    spec: GapSpec,
    /// Per side of the near boundary, one entry for each quadrature point.
    sides: BTreeMap<(u32, u8), Vec<Option<Held>>>,
    nodes: BTreeMap<u32, Option<Held>>,
    /// Nodes among which each point searches, by their place in the locator; all if absent.
    patches: Vec<Option<Vec<u32>>>,
}

impl Assembler {
    /// Does the searches; objects refer to them by their position in `specs`.
    pub fn with_gaps(mut self, specs: &[GapSpec]) -> Result<Self> {
        let mesh = self.mesh.clone();
        let mut out = Vec::new();
        for &spec in specs {
            let far = mesh.side_sets.get(&spec.paired).into_iter().flatten();
            let fe = FeType {
                family: Family::Lagrange,
                order: spec.order,
            };
            for &(e, s) in far {
                if fe
                    .support(mesh.types[e as usize].side_type(s as usize))
                    .is_none()
                {
                    return Err(Error::input(format!(
                        "The sides of boundary {} have no shape functions of order {}",
                        spec.paired, spec.order
                    )));
                }
            }
            out.push(self.search(&mesh, spec, None, None));
        }
        self.gaps = out;
        Ok(self)
    }

    /// One search. `given` is that on the mesh as given, unless this is it.
    fn search(&self, mesh: &Mesh, spec: GapSpec, before: Option<&Gap>, given: Option<&Gap>) -> Gap {
        let fe = FeType {
            family: Family::Lagrange,
            order: spec.order,
        };
        let mut locator = Locator::new(mesh, spec.paired, spec.tolerance);
        locator.smoothing = spec.smoothing.map(|s| match s {
            Smoothing::Edges(w) => w,
            Smoothing::Nodes(_) => 0.0,
        });
        let patches = std::cell::RefCell::new(Vec::new());
        let hold = |p: Point, before: Option<&Held>| {
            let own;
            let patch = match given {
                // the points come in the same order
                Some(g) => g
                    .patches
                    .get(patches.borrow().len())
                    .and_then(|x| x.as_deref()),
                None => {
                    own = (spec.patch.filter(|_| spec.moved)).and_then(|n| locator.patch(p, n));
                    own.as_deref()
                }
            };
            let found = locator.find_among(p, before.map(|h| &h.contact), patch);
            (patches.borrow_mut()).push(patch.filter(|_| given.is_none()).map(<[u32]>::to_vec));
            found.map(|c| Held {
                at: across(&c, spec.tolerance),
                weights: self.weights(&c, fe, spec.of),
                contact: c,
            })
        };
        let mut sides = BTreeMap::new();
        let mut geom = QpGeom::default();
        for &(e, s) in mesh.side_sets.get(&spec.here).into_iter().flatten() {
            let coords: Vec<Point> = (mesh.elem(e as usize).iter())
                .map(|&n| mesh.nodes[n as usize])
                .collect();
            let table = &self.tables[&mesh.types[e as usize]].geo[s as usize + 1];
            // an inverted element is reported by the assembly
            if table.reinit(&coords, &mut geom) {
                let old = before.and_then(|g| g.sides.get(&(e, s)));
                let old = |q: usize| old?.get(q)?.as_ref();
                let all = geom.xyz.iter().enumerate();
                sides.insert((e, s), all.map(|(q, &p)| hold(p, old(q))).collect());
            } else {
                // the other points keep their numbers
                let mut p = patches.borrow_mut();
                p.extend(table.weights.iter().map(|_| None));
            }
        }
        let nodes = (mesh.node_sets.get(&spec.here).into_iter().flatten())
            .map(|&n| {
                let old = before.and_then(|g| g.nodes.get(&n)?.as_ref());
                (n, hold(mesh.nodes[n as usize], old))
            })
            .collect();
        Gap {
            spec,
            sides,
            nodes,
            patches: patches.into_inner(),
        }
    }

    /// Repeats the searches that depend on the solution, if that has changed.
    pub fn follow(&self, ph: &Physics, st: &State, state: &mut Option<Moving>) {
        let mortars = self.mortars.iter().any(|m| m.moved()) && !ph.interfaces.is_empty();
        if !mortars && !self.gaps.iter().any(|g| g.spec.follows()) {
            return;
        }
        let moved =
            !ph.displacements.is_empty() && (mortars || self.gaps.iter().any(|g| g.spec.moved));
        let mut normals = Vec::new();
        for g in &self.gaps {
            if let Some(Smoothing::Nodes(v)) = g.spec.smoothing {
                for &n in g.nodes.keys().chain(
                    self.mesh
                        .node_sets
                        .get(&g.spec.paired)
                        .into_iter()
                        .flatten(),
                ) {
                    normals.extend(v.map(|v| self.aux.node_dof(v, n).map_or(0.0, |d| st.aux[d])));
                }
            }
        }
        let first = state.is_none();
        let old = state.get_or_insert_with(|| Moving {
            mesh: (*self.mesh).clone(),
            normals: Vec::new(),
            gaps: vec![None; self.gaps.len()],
            mortars: vec![None; self.mortars.len()],
        });
        let mut same = !first && normals == old.normals;
        if moved {
            for n in 0..old.mesh.nodes.len() {
                let p = self.node_at(ph, st, n as u32, true);
                same &= p == old.mesh.nodes[n];
                old.mesh.nodes[n] = p;
            }
        }
        if same {
            return;
        }
        old.normals = normals;
        for (m, new) in self.mortars.iter().zip(&mut old.mortars) {
            if m.moved() {
                *new = Some(self.interface(&old.mesh, m.spec()));
            }
        }
        for (g, new) in self.gaps.iter().zip(&mut old.gaps) {
            if !g.spec.follows() {
                continue;
            }
            let mesh = if g.spec.moved { &old.mesh } else { &*self.mesh };
            let mut found = self.search(mesh, g.spec, new.as_ref(), Some(g));
            if let Some(Smoothing::Nodes(v)) = g.spec.smoothing {
                let fe = FeType {
                    family: Family::Lagrange,
                    order: g.spec.order,
                };
                let all = (found.sides.values_mut().flatten()).chain(found.nodes.values_mut());
                for h in all.flatten() {
                    let mut n = [0.0; 3];
                    for (node, w) in h.contact.weights(mesh, fe) {
                        for k in 0..3 {
                            n[k] += (self.aux.node_dof(v[k], node)).map_or(0.0, |d| w * st.aux[d]);
                        }
                    }
                    let size = n.iter().map(|x| x * x).sum::<f64>().sqrt();
                    h.at.normal = n.map(|x| if size > 0.0 { x / size } else { x });
                }
            }
            *new = Some(found);
        }
    }

    /// A search as it stands in this state.
    fn gap<'a>(&'a self, st: &'a State, i: usize) -> &'a Gap {
        (st.moving.and_then(|m| m.gaps[i].as_ref())).unwrap_or(&self.gaps[i])
    }

    /// Mean normal of the elements at each node of some boundaries, by the integral of the
    /// gradients of the functions of the auxiliary variable `var`; at the nodes of `corner` the
    /// sum of the normals of the sides (`NodalNormalsPreprocessor`, `NodalNormalsCorner`,
    /// `NodalNormalsEvaluator`).
    pub fn nodal_normals(&self, var: usize, on: &[i32], corner: Option<i32>) -> Result<Vec<Point>> {
        let mesh = &*self.mesh;
        let mut out = vec![[0.0; 3]; mesh.n_nodes()];
        let of = |ids: &[i32]| -> BTreeSet<u32> {
            let sets = ids.iter().filter_map(|id| mesh.node_sets.get(id));
            sets.flatten().copied().collect()
        };
        let (on_any, corners) = (of(on), of(corner.as_slice()));
        let (mut g, fe) = (QpGeom::default(), self.fe_of[self.dofs.vars.len() + var]);
        let mut coords = Vec::new();
        for e in 0..mesh.n_elems() {
            let nodes = mesh.elem(e);
            let inner = |n: &u32| on_any.contains(n) && !corners.contains(n);
            if !nodes.iter().any(inner) {
                continue;
            }
            coords.clear();
            coords.extend(nodes.iter().map(|&n| mesh.nodes[n as usize]));
            let t = &self.tables[&mesh.types[e]];
            if !t.geo[0].reinit(&coords, &mut g) {
                return Err(Error::solve(format!("element {e} has a negative Jacobian")));
            }
            let n = t.basis[fe][0].len() / g.jxw.len();
            for (i, node) in nodes.iter().enumerate().take(n).filter(|x| inner(x.1)) {
                for (q, w) in g.jxw.iter().enumerate() {
                    let d = t.basis[fe][0][q * n + i].1;
                    for k in 0..3 {
                        out[*node as usize][k] +=
                            w * (0..3).map(|a| g.inv[q][a][k] * d[a]).sum::<f64>();
                    }
                }
            }
        }
        for id in on {
            for &(e, s) in mesh.side_sets.get(id).into_iter().flatten() {
                let nodes = mesh.side_nodes(e as usize, s as usize);
                if !nodes.iter().any(|n| corners.contains(n)) {
                    continue;
                }
                coords.clear();
                coords.extend((mesh.elem(e as usize).iter()).map(|&n| mesh.nodes[n as usize]));
                let t = &self.tables[&mesh.types[e as usize]].geo[s as usize + 1];
                if t.reinit(&coords, &mut g) {
                    for n in nodes.iter().filter(|n| corners.contains(n)) {
                        (0..3).for_each(|k| out[*n as usize][k] += g.normals[0][k]);
                    }
                }
            }
        }
        for &n in &on_any {
            let v = &mut out[n as usize];
            let size = v.iter().map(|x| x * x).sum::<f64>().sqrt();
            if size >= 1e-13 {
                *v = v.map(|x| x / size);
            }
        }
        Ok(out)
    }

    fn weights(&self, c: &Contact, fe: FeType, of: Coupled) -> Vec<(usize, f64)> {
        let (map, v): (&DofMap, usize) = match of {
            Coupled::Sol(v) => (&self.dofs, v),
            Coupled::Aux(v) => (&self.aux, v),
            Coupled::Const(_) => return Vec::new(),
        };
        if !map.vars[v].fe.is_nodal() {
            let mut d = Vec::new();
            map.elem_dofs(&self.mesh, v, c.elem, &mut d);
            return d.first().map(|&d| (d as usize, 1.0)).into_iter().collect();
        }
        (c.weights(&self.mesh, fe).into_iter())
            .filter_map(|(n, w)| Some((map.node_dof(v, n)?, w)))
            .collect()
    }

    fn held(&self, st: &State, g: &Gap, h: &Held) -> Across {
        let from = match g.spec.of {
            Coupled::Aux(_) => st.aux,
            _ => st.beyond,
        };
        Across {
            value: h.weights.iter().map(|&(d, w)| w * from[d]).sum(),
            ..h.at
        }
    }

    /// Fills `out` with the values of all gaps at the points of a side; leaves it empty where no
    /// gap starts.
    pub(crate) fn across(
        &self,
        st: &State,
        e: usize,
        side: usize,
        nq: usize,
        out: &mut Vec<Option<Across>>,
    ) {
        let at = (e as u32, side as u8);
        if !self.gaps.iter().any(|g| g.sides.contains_key(&at)) {
            return;
        }
        let n = self.gaps.len();
        out.resize(nq * n, None);
        for i in 0..n {
            let g = self.gap(st, i);
            for (q, h) in g.sides.get(&at).into_iter().flatten().take(nq).enumerate() {
                out[q * n + i] = h.as_ref().map(|h| self.held(st, g, h));
            }
        }
    }

    /// Values of all gaps at a node.
    pub fn gaps_at_node(&self, st: &State, node: u32) -> Vec<Option<Across>> {
        let at = |i| {
            let g = self.gap(st, i);
            Some(self.held(st, g, g.nodes.get(&node)?.as_ref()?))
        };
        (0..self.gaps.len()).map(at).collect()
    }

    /// Whether equations depend on values across a gap, which the matrix does not contain.
    pub fn couples_across(&self, ph: &Physics) -> bool {
        let reads = |b: &Term| self.gaps.iter().any(|g| b.ids.contains(&g.spec.here));
        !ph.sources.is_empty() || ph.side_bcs.iter().any(reads)
    }

    /// Adds the conditions on the near sides of all gaps at the state `near`, and the sources on
    /// their far sides at the state `far`.
    pub fn gap_terms(&self, ph: &Physics, near: &State, far: &State, r: &mut [f64]) -> Result<()> {
        let sides: BTreeSet<(u32, u8)> = (self.gaps.iter())
            .flat_map(|g| g.sides.keys().copied())
            .collect();
        let mut s = Scratch::<f64>::default();
        for (e, k) in sides {
            for &(_, id) in self.sides[e as usize].iter().filter(|x| x.0 == k) {
                let bcs: Vec<&Term> = ph.side_bcs.iter().filter(|b| b.ids.contains(&id)).collect();
                self.side_vector::<false>(ph, near, (e as usize, k as usize), &bcs, &mut s, r)?;
            }
        }
        self.gap_sources::<false>(ph, far, Parts::STATIC, r)
    }

    /// Adds the element vector of some conditions on one side.
    fn side_vector<const ABS: bool>(
        &self,
        ph: &Physics,
        st: &State,
        (e, side): (usize, usize),
        terms: &[&Term],
        s: &mut Scratch<f64>,
        r: &mut [f64],
    ) -> Result<()> {
        let start = self.starts(e);
        let nv = self.dofs.vars.len();
        s.re.clear();
        s.re.resize(start[nv], 0.0);
        s.ke.clear();
        self.terms::<f64, ABS>(
            ph,
            st,
            Parts::STATIC,
            self.place(e, Some(side)),
            &start,
            s,
            terms,
        )?;
        s.dofs.clear();
        for v in 0..nv {
            self.dofs.elem_dofs(&self.mesh, v, e, &mut s.dofs);
        }
        (s.dofs.iter().zip(&s.re)).for_each(|(&d, v)| r[d as usize] += v);
        Ok(())
    }

    /// Adds the sources on the far sides.
    pub(crate) fn gap_sources<const ABS: bool>(
        &self,
        ph: &Physics,
        st: &State,
        parts: Parts,
        r: &mut [f64],
    ) -> Result<()> {
        if ph.sources.is_empty() || !parts.other || parts.pick != Pick::System {
            return Ok(());
        }
        // flux that leaves through the functions of each unknown, of all gaps together
        let mut flux = vec![0.0; r.len()];
        let mut s = Scratch::<f64>::default();
        for t in ph.side_bcs.iter().filter(|t| t.flux) {
            for id in &t.ids {
                for &(e, k) in self.mesh.side_sets.get(id).into_iter().flatten() {
                    let at = (e as usize, k as usize);
                    self.side_vector::<ABS>(ph, st, at, &[t], &mut s, &mut flux)?;
                }
            }
        }
        for source in &ph.sources {
            let gap = self.gap(st, source.gap);
            // upstream keeps one node for each place: the last one, where several share it
            let place = |a: &Across| a.closest.map(f64::to_bits);
            let mut last = BTreeMap::new();
            let mut points = BTreeMap::new();
            for (&n, h) in &gap.nodes {
                let (Some(h), Some(d)) = (h, self.dofs.node_dof(source.var, n)) else {
                    continue;
                };
                last.insert(place(&h.at), d);
                points.insert((h.at.elem, place(&h.at)), h);
            }
            for ((_, p), h) in points {
                let f = flux[last[&p]];
                for &(d, w) in &h.weights {
                    r[d] += if ABS { (w * f).abs() } else { -w * f };
                }
            }
        }
        Ok(())
    }
}

fn across(c: &Contact, tolerance: f64) -> Across {
    Across {
        distance: c.distance,
        tangential: c.tangential,
        edge: if tolerance == 0.0 {
            1.0
        } else {
            (1.0 - c.tangential / tolerance).max(0.0)
        },
        normal: c.normal,
        closest: c.closest,
        elem: c.elem,
        side: c.side,
        value: 0.0,
    }
}

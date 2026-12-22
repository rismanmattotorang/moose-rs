// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Values across gaps, and sources on the other side (`GapHeatPointSourceMaster`).
//!
//! The mesh does not move, so every search is done once, at set-up. The sources are summed
//! serially after the coloured sweeps, so that the result does not depend on the threads.

use crate::{Assembler, Parts, Physics, Pick, Scratch, State, Term};
use mrs_core::{Error, Result};
use mrs_dof::DofMap;
use mrs_fe::{Contact, Family, FeType, Locator, QpGeom};
use mrs_mesh::Point;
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
}

/// Puts the flux that leaves each node of a gap's near side into the rows of `var` at the
/// closest point of its far side.
#[derive(Clone, Copy, Debug)]
pub struct GapSource {
    pub gap: usize,
    pub var: usize,
}

/// A closest point, and the weights of the unknowns in the value there.
struct Held {
    at: Across,
    weights: Vec<(usize, f64)>,
}

pub(crate) struct Gap {
    spec: GapSpec,
    /// Per side of the near boundary, one entry for each quadrature point.
    sides: BTreeMap<(u32, u8), Vec<Option<Held>>>,
    nodes: BTreeMap<u32, Option<Held>>,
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
            let locator = Locator::new(&mesh, spec.paired, spec.tolerance);
            let hold = |p: Point| {
                locator.find(p).map(|c| Held {
                    at: across(&c, spec.tolerance),
                    weights: self.weights(&c, fe, spec.of),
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
                    sides.insert((e, s), geom.xyz.iter().map(|&p| hold(p)).collect());
                }
            }
            let nodes = (mesh.node_sets.get(&spec.here).into_iter().flatten())
                .map(|&n| (n, hold(mesh.nodes[n as usize])))
                .collect();
            out.push(Gap { spec, sides, nodes });
        }
        self.gaps = out;
        Ok(self)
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
        for (i, g) in self.gaps.iter().enumerate() {
            for (q, h) in g.sides.get(&at).into_iter().flatten().enumerate() {
                out[q * n + i] = h.as_ref().map(|h| self.held(st, g, h));
            }
        }
    }

    /// Values of all gaps at a node.
    pub fn gaps_at_node(&self, st: &State, node: u32) -> Vec<Option<Across>> {
        let at = |g: &Gap| Some(self.held(st, g, g.nodes.get(&node)?.as_ref()?));
        self.gaps.iter().map(at).collect()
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
            let gap = &self.gaps[source.gap];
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

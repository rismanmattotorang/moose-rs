// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Adaptive meshes: indicators and markers are evaluated, elements are split or merged, and the
//! solution is carried over to the new mesh (`Adaptivity`, `System::project_vector`).

use crate::{
    AuxTerm, DamperTerm, Exec, IcTerm, PpTerm, Problem, Save, TieTerm, initial::spd_solve,
};
use mrs_assembly::{Assembler, Physics, Scratch, State};
use mrs_core::{Error, Result};
use mrs_dof::DofMap;
use mrs_fe::{Rule, Table, hmax, rule, shape};
use mrs_mesh::{Change, Forest, Mark, Mesh, Origin};
use mrs_objects::{Coupled, DO_NOTHING, DONT_MARK, Indicator, Marker, REFINE, middle};
use std::collections::BTreeMap;
use std::sync::Arc;

/// An indicator and the auxiliary variable with its values.
pub struct IndicatorTerm {
    pub name: String,
    pub obj: Indicator,
    pub var: usize,
    pub blocks: Vec<i32>,
    pub moved: bool,
}

/// The same for a marker.
pub struct MarkerTerm {
    pub name: String,
    pub obj: Marker,
    pub var: usize,
    pub blocks: Vec<i32>,
}

/// The error estimate of Kelly et al. from the jumps of the gradients (`KellyErrorEstimator`),
/// and what is made of it.
pub struct Estimate {
    /// For every nonlinear variable.
    pub weights: Vec<f64>,
    /// Fractions of the error to split and to merge.
    pub refine: f64,
    pub coarsen: f64,
    /// Prints the sizes of each new mesh.
    pub print: bool,
}

/// When and how the mesh changes.
pub struct Adaptivity {
    /// Changes of a steady run, and changes that follow the initial conditions.
    pub steps: usize,
    pub initial_steps: usize,
    /// Steps between changes, and changes at a time.
    pub interval: usize,
    pub cycles: usize,
    /// Markers are evaluated for each of these.
    pub recompute: bool,
    /// Times between which the mesh may change.
    pub times: [f64; 2],
    pub enable: bool,
    /// How often an element may be split; zero for any number.
    pub max_level: usize,
    /// Names of the markers, also of that for the initial conditions.
    pub marker: Option<String>,
    pub initial_marker: Option<String>,
    pub forest: Forest,
    /// Elements are chosen by an estimate of the error instead of by a marker.
    pub estimate: Option<Estimate>,
    /// Least and largest error of the whole run, for the markers that want them.
    extremes: BTreeMap<String, [f64; 2]>,
}
impl Adaptivity {
    pub fn new(forest: Forest) -> Self {
        Self {
            steps: 0,
            initial_steps: 0,
            interval: 1,
            cycles: 1,
            recompute: false,
            times: [-f64::MAX, f64::MAX],
            enable: true,
            max_level: 0,
            marker: None,
            initial_marker: None,
            forest,
            estimate: None,
            extremes: BTreeMap::new(),
        }
    }
}

/// All that depends on the mesh.
pub struct Rebuilt {
    pub asm: Assembler,
    pub physics: Physics,
    pub aux: Vec<AuxTerm>,
    pub pps: Vec<PpTerm>,
    pub pp_order: Vec<usize>,
    pub ics: Vec<IcTerm>,
    pub dampers: Vec<DamperTerm>,
    pub ties: Vec<TieTerm>,
    pub saves: Vec<Save>,
    pub divisions: BTreeMap<String, Arc<dyn mrs_objects::Division>>,
    pub functors: BTreeMap<String, mrs_objects::Functor>,
    pub indicators: Vec<IndicatorTerm>,
    pub markers: Vec<MarkerTerm>,
}

impl Problem {
    /// Number of the only unknown that a constant field has on an element.
    fn constant_dof(&self, var: usize, e: usize) -> Option<usize> {
        let mut d = Vec::new();
        self.asm.aux().elem_dofs(self.asm.mesh(), var, e, &mut d);
        d.first().map(|&d| d as usize)
    }

    /// `FEProblemBase::computeIndicators`
    pub(crate) fn compute_indicators(&mut self) -> Result<()> {
        let mut aux = std::mem::take(&mut self.fields.aux);
        let mut s = Default::default();
        let mut done = Ok(());
        for i in &self.indicators {
            done = done.and_then(|()| self.indicator(i, &mut aux, &mut s));
        }
        self.fields.aux = aux;
        done
    }

    fn indicator(
        &self,
        i: &IndicatorTerm,
        aux: &mut [f64],
        s: &mut [Scratch<f64>; 2],
    ) -> Result<()> {
        let mesh = self.asm.mesh();
        let on = |e: usize| i.blocks.contains(&mesh.subdomain[e]);
        let mut sum = vec![0.0; mesh.n_elems()];
        let before = aux.to_vec();
        let st = State {
            aux: &before,
            ..self.fields.state()
        };
        let ctx = self.ctx_with(&before);
        match &i.obj {
            Indicator::Integral(f) | Indicator::Least(f) => {
                let least = matches!(i.obj, Indicator::Least(_));
                let s = &mut s[0];
                for e in (0..mesh.n_elems()).filter(|&e| on(e)) {
                    (self.asm).reinit_on(&self.physics, &st, (e, None, i.moved), s)?;
                    let values = (0..s.batch.len()).map(|q| f(&ctx, &s.batch.at(q)));
                    sum[e] = match least {
                        true => values.fold(f64::INFINITY, f64::min),
                        false => values.zip(&s.geom.jxw).map(|(v, w)| v * w).sum(),
                    };
                }
            }
            Indicator::Sides { of, scale, within } => {
                let hanging: std::collections::HashSet<_> = mesh.hanging.iter().collect();
                let mut count = vec![0.0; mesh.n_elems()];
                let mut seen = std::collections::HashSet::new();
                for at in mesh.internal_sides() {
                    let [a, b] = [at[0] as usize, at[2] as usize];
                    // a coarse side counts once
                    let sides = [(a, at[1]), (b, at[3])];
                    sides
                        .iter()
                        .filter(|s| seen.insert(**s))
                        .for_each(|s| count[s.0] += 1.0);
                    if !on(a) || *within && !on(b) {
                        continue;
                    }
                    let hangs = hanging.contains(&at);
                    let order = self.asm.facing((at, hangs), &st, self.physics.coord, s)?;
                    let [here, there] = &*s;
                    let v: f64 = (order.iter().enumerate())
                        .map(|(q, &r)| here.geom.jxw[q] * of(&here.batch.at(q), &there.batch.at(r)))
                        .sum();
                    sum[a] += hmax(mesh, a) * v;
                    sum[b] += hmax(mesh, b) * v;
                }
                for (e, v) in sum.iter_mut().enumerate() {
                    *v = v.sqrt();
                    if *scale && count[e] > 0.0 {
                        *v /= count[e];
                    }
                }
            }
        }
        for (e, v) in sum.into_iter().enumerate() {
            if let Some(d) = self.constant_dof(i.var, e) {
                aux[d] = v;
            }
        }
        Ok(())
    }

    /// `FEProblemBase::computeMarkers`
    pub(crate) fn compute_markers(&mut self) -> Result<()> {
        let mut extremes = self
            .adaptivity
            .as_mut()
            .map(|a| std::mem::take(&mut a.extremes));
        let mut aux = std::mem::take(&mut self.fields.aux);
        let mut done = Ok(());
        let mut none = BTreeMap::new();
        let mut s = Scratch::default();
        for m in &self.markers {
            let known = extremes.as_mut().unwrap_or(&mut none);
            done = done.and_then(|()| self.marker(m, &mut aux, known, &mut s));
        }
        self.fields.aux = aux;
        if let (Some(a), Some(e)) = (&mut self.adaptivity, extremes) {
            a.extremes = e;
        }
        done
    }

    fn marker(
        &self,
        m: &MarkerTerm,
        aux: &mut [f64],
        extremes: &mut BTreeMap<String, [f64; 2]>,
        s: &mut Scratch<f64>,
    ) -> Result<()> {
        let mesh = self.asm.mesh();
        let before = aux.to_vec();
        let ctx = self.ctx_with(&before);
        let st = State {
            aux: &before,
            ..self.fields.state()
        };
        let read = |v: &Coupled, e: usize| match *v {
            Coupled::Aux(v) => self.constant_dof(v, e).map(|d| before[d]),
            _ => None,
        };
        // errors are kept in single precision upstream
        let error = |v: &Coupled, e: usize| read(v, e).map_or(0.0, |x| f64::from(x as f32));
        let mut bounds = [0.0; 2];
        match &m.obj {
            Marker::Tolerance { bounds: b, .. } => bounds = *b,
            Marker::Fraction {
                error: v,
                parts,
                clear,
            } => {
                let mut range = match extremes.get(&m.name) {
                    Some(r) if !clear => *r,
                    _ => [f64::MAX, 0.0],
                };
                // elements that were split have no error
                if mesh.levels.iter().any(|&l| l > 0) {
                    range[0] = range[0].min(0.0);
                }
                for e in 0..mesh.n_elems() {
                    let x = error(v, e);
                    range = [range[0].min(x), range[1].max(x)];
                }
                extremes.insert(m.name.clone(), range);
                let [lo, hi] = range;
                bounds = [parts[0] * (hi - lo) + lo, (1.0 - parts[1]) * hi];
            }
            _ => {}
        }
        let mut hit = std::collections::HashSet::new();
        let points = m.obj.points(&ctx)?;
        if !points.is_empty() {
            let grid = mrs_fe::ElemLocator::new(mesh);
            hit.extend(
                points
                    .iter()
                    .filter_map(|&x| Some(grid.find(mesh, x, 1e-10).next()?.0)),
            );
        }
        for e in (0..mesh.n_elems()).filter(|&e| m.blocks.contains(&mesh.subdomain[e])) {
            let value = match &m.obj {
                Marker::Element(f) => f(&ctx, e, &middle(mesh, e)),
                Marker::Points(f) => {
                    self.asm.reinit(&self.physics, &st, e, None, s)?;
                    (0..s.batch.len())
                        .map(|q| f(&ctx, &s.batch.at(q)))
                        .fold(DONT_MARK, f64::max)
                }
                Marker::Tolerance { error: v, .. } | Marker::Fraction { error: v, .. } => {
                    match error(v, e) {
                        x if x > bounds[1] => REFINE,
                        x if x < bounds[0] => mrs_objects::COARSEN,
                        _ => DO_NOTHING,
                    }
                }
                Marker::Largest(of) => of
                    .iter()
                    .filter_map(|v| read(v, e))
                    .fold(DONT_MARK, f64::max),
                Marker::Preserve { of, elements } => match read(of, e).unwrap_or(DONT_MARK) {
                    mrs_objects::COARSEN if elements[e] => DO_NOTHING,
                    x => x,
                },
                Marker::Around(_, [inside, empty]) => match hit.contains(&e) {
                    true => *inside,
                    false => *empty,
                },
            };
            if let Some(d) = self.constant_dof(m.var, e) {
                aux[d] = value;
            }
        }
        Ok(())
    }

    /// Changes the mesh if this is due after the present step (`FEProblemBase::adaptMesh`).
    pub fn adapt_mesh(&mut self) -> Result<()> {
        let (t, step) = (self.fields.t, self.fields.step);
        let Some(a) = &self.adaptivity else {
            return Ok(());
        };
        let due = a.enable && a.times[0] <= t && t < a.times[1] && step.is_multiple_of(a.interval);
        if !due {
            return Ok(());
        }
        let (cycles, recompute) = (a.cycles, a.recompute);
        for i in 0..cycles {
            if recompute && i > 0 {
                self.compute_markers()?;
            }
            if !self.adapt(false)? {
                self.say("Mesh unchanged, skipping remaining steps...");
                break;
            }
        }
        self.run_apps(Exec::POST_ADAPTIVITY)?;
        Ok(())
    }

    /// Changes the mesh for the initial conditions (`FEProblemBase::initialAdaptMesh`).
    pub(crate) fn adapt_initially(&mut self) -> Result<()> {
        let n = self.adaptivity.as_ref().map_or(0, |a| a.initial_steps);
        for _ in 0..n {
            self.compute_indicators()?;
            self.compute_markers()?;
            if !self.adapt(true)? {
                self.say("Mesh unchanged, skipping remaining steps...");
                break;
            }
            self.apply_ics()?;
        }
        Ok(())
    }

    /// `JumpErrorEstimator::estimate_error`: for every element, in single precision as upstream.
    fn kelly(&self, weights: &[f64]) -> Result<Vec<f32>> {
        let mesh = self.asm.mesh();
        let mut error = vec![0.0f32; mesh.n_elems()];
        let hanging: std::collections::HashSet<_> = mesh.hanging.iter().collect();
        let st = self.fields.state();
        let mut s: [Scratch<f64>; 2] = Default::default();
        for at in mesh.internal_sides() {
            let hangs = hanging.contains(&at);
            let order = self
                .asm
                .facing((at, hangs), &st, self.physics.coord, &mut s)?;
            let [here, there] = &s;
            for (v, w) in weights.iter().enumerate().filter(|w| *w.1 != 0.0) {
                let mut sum = 1e-30;
                for (q, &r) in order.iter().enumerate() {
                    let (a, b) = (here.batch.at(q), there.batch.at(r));
                    let of = Coupled::Sol(v);
                    let (ga, gb) = (a.grad(of), b.grad(of));
                    let jump: f64 = (0..3).map(|k| (ga[k] - gb[k]) * a.normal[k]).sum();
                    sum += here.geom.jxw[q] * jump * jump;
                }
                for e in [at[0] as usize, at[2] as usize] {
                    error[e] += (sum * hmax(mesh, e) * w) as f32;
                }
            }
        }
        error.iter_mut().for_each(|e| *e = e.sqrt());
        Ok(error)
    }

    /// `MeshRefinement::flag_elements_by_error_fraction`
    fn flag_by_error(&self, a: &Adaptivity, x: &Estimate) -> Result<Vec<Mark>> {
        let mesh = self.asm.mesh();
        let error = self.kelly(&x.weights)?;
        let [lo, hi] = error.iter().fold([f64::MAX, 0.0f64], |[lo, hi], &e| {
            [lo.min(e.into()), hi.max(e.into())]
        });
        // libMesh builds `MeshRefinement` with `_coarsen_by_parents` off, so that every element
        // is compared by itself; a family is merged later only if all its members are marked.
        let split = (1.0 - x.refine) * hi;
        let merge = x.coarsen * (hi - lo) + lo;
        let mut marks = vec![Mark::Keep; mesh.n_elems()];
        for (e, m) in marks.iter_mut().enumerate() {
            let level = mesh.levels.get(e).map_or(0, |&l| usize::from(l));
            if f64::from(error[e]) <= merge {
                *m = Mark::Coarsen;
            }
            if f64::from(error[e]) >= split && level < a.max_level {
                *m = Mark::Refine;
            }
        }
        Ok(marks)
    }

    /// Splits and merges elements as the marker or the estimate says. True if the mesh changed.
    fn adapt(&mut self, initial: bool) -> Result<bool> {
        let Some(a) = &self.adaptivity else {
            return Ok(false);
        };
        if let Some(x) = &a.estimate {
            let print = x.print;
            let marks = self.flag_by_error(a, x)?;
            let changed = self.adapt_by(&marks)?;
            if changed && print {
                let all = self.summary();
                let mesh = all.split("\n\n").nth(1).unwrap_or_default();
                self.say(format_args!("\nMesh Changed:\n{mesh}"));
            }
            return Ok(changed);
        }
        let name = (a.initial_marker.as_ref().filter(|_| initial)).or(a.marker.as_ref());
        let Some(m) = self.markers.iter().find(|m| Some(&m.name) == name) else {
            return Ok(false);
        };
        let mesh = self.asm.mesh();
        let mark = |e: usize| {
            let level = mesh.levels.get(e).map_or(0, |&l| usize::from(l));
            let x = self
                .constant_dof(m.var, e)
                .map_or(DO_NOTHING, |d| self.fields.aux[d]);
            match x {
                x if x == REFINE && (a.max_level == 0 || level < a.max_level) => Mark::Refine,
                x if x == mrs_objects::COARSEN => Mark::Coarsen,
                _ => Mark::Keep,
            }
        };
        let marks: Vec<Mark> = (0..mesh.n_elems()).map(mark).collect();
        self.adapt_by(&marks)
    }

    fn adapt_by(&mut self, marks: &[Mark]) -> Result<bool> {
        let Some(a) = &mut self.adaptivity else {
            return Ok(false);
        };
        let shape = |t, i, r| mrs_fe::geometric(t, i, r).0;
        let Some(change) = a.forest.adapt(marks, &shape)? else {
            return Ok(false);
        };
        self.remesh(change)?;
        self.tell_sizes();
        Ok(true)
    }

    /// Goes on with another mesh.
    fn remesh(&mut self, change: Change) -> Result<()> {
        if self.options.petsc.is_some() {
            // measured: 20 upstream tests differ from their references with this combination
            let text = "mesh adaptivity together with --petsc is not ported yet; the built-in solver adapts meshes";
            return Err(Error::not_ported(text));
        }
        let was = [self.asm.dofs().clone(), self.asm.aux().clone()];
        let mesh = self.asm.shared_mesh();
        let Some(mut s) = self.steer.take() else {
            return Err(Error::solve("internal error: nothing rebuilds the problem"));
        };
        let built = s.rebuild(Arc::new(change.mesh), self);
        self.steer = Some(s);
        let Rebuilt {
            asm,
            physics,
            aux,
            pps,
            pp_order,
            ics,
            dampers,
            ties,
            saves,
            divisions,
            functors,
            indicators,
            markers,
        } = built?;
        let to = asm.shared_mesh();
        let old = std::mem::replace(&mut self.asm, asm);
        let maps = [self.asm.dofs().clone(), self.asm.aux().clone()];
        self.set_hangs()?;
        let hangs = std::mem::take(&mut self.hangs);
        let f = &mut self.fields;
        let carry = |k: usize, x: &mut Vec<f64>| -> Result<()> {
            *x = project([&mesh, &to], [&was[k], &maps[k]], &change.origins, x)?;
            hangs[k].enforce(x);
            Ok(())
        };
        for x in [&mut f.u, &mut f.u_old, &mut f.u_older, &mut f.u_dot] {
            carry(0, x)?;
        }
        for x in [&mut f.aux, &mut f.aux_old, &mut f.aux_older, &mut f.aux_dot] {
            carry(1, x)?;
        }
        self.hangs = hangs;
        f.scalars = [maps[0].n_local, maps[1].n_local];
        f.moving = None;
        if let Some(h) = &mut f.history {
            let from = self.asm.heirs(&physics, &old, &change.origins)?;
            let mut new = self.asm.history(&physics).unwrap_or_default();
            for (to, was) in new.past.iter_mut().zip(&h.past) {
                *to = from.iter().map(|&i| was[i]).collect();
            }
            if !f.remembered.is_empty() {
                f.remembered = from.iter().map(|&i| f.remembered[i]).collect();
            }
            *h = new;
        }
        self.row_scale = Self::row_factors(&self.asm, &self.factors);
        self.lumped = crate::lumped(&self.asm, &physics);
        (self.physics, self.aux, self.pps, self.pp_order) = (physics, aux, pps, pp_order);
        (self.ics, self.dampers, self.ties) = (ics, dampers, ties);
        (self.divisions, self.functors) = (divisions, functors);
        (self.indicators, self.markers) = (indicators, markers);
        self.keep(saves);
        self.residual.clear();
        #[cfg(feature = "petsc")]
        self.update.clear();
        self.mesh_changed()?;
        if self.walk.old.is_some() {
            // upstream keeps this vector without projecting it, so that libMesh clears it
            // (`addVector("residual_old", false, GHOSTED)` of `CrankNicolson`)
            self.walk.old = Some(vec![0.0; self.fields.u.len()]);
        }
        Ok(())
    }
}

/// Carries a vector over to another mesh.
fn project(
    [from, to]: [&Mesh; 2],
    [old, new]: [&DofMap; 2],
    origins: &[Origin],
    x: &[f64],
) -> Result<Vec<f64>> {
    let mut y = vec![0.0; new.n_dofs];
    y[new.n_local..].copy_from_slice(&x[old.n_local..]);
    let (mut d, mut o) = (Vec::new(), Vec::new());
    // elements that stay come last, since their values are exact
    let stays = |o: &Origin| matches!(o, Origin::Same(_));
    let some = |keep: bool| (origins.iter().enumerate()).filter(move |o| stays(o.1) == keep);
    for (v, var) in new.vars.iter().enumerate().filter(|v| !v.1.fe.is_scalar()) {
        let fe = var.fe;
        for (e, origin) in some(false).chain(some(true)) {
            d.clear();
            new.elem_dofs(to, v, e, &mut d);
            if d.is_empty() {
                continue;
            }
            let t = to.types[e];
            let mut value = |p: u32, r: [f64; 3]| -> f64 {
                o.clear();
                old.elem_dofs(from, v, p as usize, &mut o);
                (o.iter().enumerate())
                    .map(|(k, &o)| shape(fe, t, k, r).0 * x[o as usize])
                    .sum()
            };
            if let Origin::Same(p) = origin {
                o.clear();
                old.elem_dofs(from, v, *p as usize, &mut o);
                d.iter()
                    .zip(&o)
                    .for_each(|(&d, &o)| y[d as usize] = x[o as usize]);
                continue;
            }
            if fe.is_nodal() {
                for (i, &d) in d.iter().enumerate() {
                    let r = t.node_ref(i);
                    y[d as usize] = match origin {
                        Origin::Part(p, child) => value(*p, child.map(r)),
                        Origin::Union(kids) => {
                            // the child that has a node there
                            let near = kids.iter().find_map(|(p, child)| {
                                let c = child.inverse(r, t.dim());
                                let close = |i: &usize| {
                                    let n = t.node_ref(*i);
                                    (0..3).all(|k| (n[k] - c[k]).abs() < 1e-9)
                                };
                                (0..t.n_nodes()).find(close).map(|_| (*p, c))
                            });
                            let Some((p, c)) = near else {
                                return Err(Error::solve(
                                    "internal error: a node of a merged element is lost",
                                ));
                            };
                            value(p, c)
                        }
                        Origin::Same(_) => continue,
                    };
                }
                continue;
            }
            // least squares over the element, exact for what its shape functions can represent
            let quadrature = rule(t, 2 * usize::from(fe.order) + 1);
            let mut points = Rule {
                points: Vec::new(),
                weights: Vec::new(),
            };
            let mut values = Vec::new();
            match origin {
                Origin::Part(p, child) => {
                    values.extend(quadrature.points.iter().map(|&r| value(*p, child.map(r))));
                    points = quadrature;
                }
                Origin::Union(kids) => {
                    for (p, child) in kids {
                        values.extend(quadrature.points.iter().map(|&r| value(*p, r)));
                        let places = quadrature.points.iter().map(|&r| child.map(r));
                        points.points.extend(places);
                        points.weights.extend(&quadrature.weights);
                    }
                }
                Origin::Same(_) => {}
            }
            let table = Table::volume_by(t, points);
            let coords: Vec<_> = (to.elem(e).iter()).map(|&n| to.nodes[n as usize]).collect();
            let mut g = mrs_fe::QpGeom::default();
            if !table.reinit(&coords, &mut g) {
                return Err(Error::solve(format!(
                    "element {e} has a negative or zero Jacobian determinant"
                )));
            }
            let n = d.len();
            let (mut mass, mut load) = (vec![0.0; n * n], vec![0.0; n]);
            for ((phi, w), v) in table.basis(fe).chunks_exact(n).zip(&g.jxw).zip(&values) {
                for i in 0..n {
                    load[i] += w * phi[i].0 * v;
                    for j in 0..n {
                        mass[i * n + j] += w * phi[i].0 * phi[j].0;
                    }
                }
            }
            spd_solve(&mut mass, &mut load);
            d.iter().zip(&load).for_each(|(&d, &v)| y[d as usize] = v);
        }
    }
    Ok(y)
}

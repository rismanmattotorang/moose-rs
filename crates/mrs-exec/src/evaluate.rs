// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Auxiliary variables and postprocessors.

use crate::{Exec, Problem};
use mrs_assembly::{Scratch, hmax, locate};
use mrs_core::{Error, Result};
use mrs_fe::eval_at;
use mrs_mesh::Point;
use mrs_objects::{Coupled, General, OnLine, Postprocessor, ProjectionOf, Qp, Reduce, Sampler};

/// Accumulates samples according to a [`Reduce`].
struct Acc {
    how: Reduce,
    sum: f64,
    measure: f64,
    /// Key and value.
    extreme: Option<(f64, f64)>,
}
impl Acc {
    fn new(how: Reduce) -> Self {
        Self {
            how,
            sum: 0.0,
            measure: 0.0,
            extreme: None,
        }
    }
    fn add(&mut self, v: f64, w: f64) {
        self.add_keyed(v, v, w);
    }
    /// For extremes: the value `v` where `key` is largest or smallest.
    fn add_keyed(&mut self, key: f64, v: f64, w: f64) {
        self.sum += v * w;
        self.measure += w;
        self.extreme = Some(match (self.how, self.extreme) {
            (Reduce::Max, Some(m)) if m >= (key, v) => m,
            (Reduce::Min, Some(m)) if m <= (key, v) => m,
            _ => (key, v),
        });
    }
    fn finish(self) -> f64 {
        match self.how {
            Reduce::Sum => self.sum,
            Reduce::Average => self.sum / self.measure,
            Reduce::Root => self.sum.sqrt(),
            // the start values of MOOSE's extreme-value postprocessors
            Reduce::Max => self.extreme.map_or(-f64::MAX, |e| e.1),
            Reduce::Min => self.extreme.map_or(f64::MAX, |e| e.1),
        }
    }
}

/// The solution of `a x = b` for a symmetric matrix without negative eigenvalues, the shortest
/// one when there are several, from the eigenvectors by Jacobi's method.
fn shortest(mut a: Vec<f64>, b: &[f64]) -> Vec<f64> {
    let n = b.len();
    let mut v: Vec<f64> = (0..n * n)
        .map(|k| f64::from(u8::from(k % (n + 1) == 0)))
        .collect();
    let size = (0..n).map(|i| a[i * n + i].abs()).fold(0.0, f64::max);
    for _ in 0..50 {
        let mut rest: f64 = 0.0;
        for p in 0..n {
            for q in p + 1..n {
                let off = a[p * n + q];
                rest = rest.max(off.abs());
                if off == 0.0 {
                    continue;
                }
                let theta = (a[q * n + q] - a[p * n + p]) / (2.0 * off);
                let t = theta.signum() / (theta.abs() + theta.hypot(1.0));
                let c = 1.0 / t.hypot(1.0);
                let s = t * c;
                for k in 0..n {
                    let (x, y) = (a[k * n + p], a[k * n + q]);
                    (a[k * n + p], a[k * n + q]) = (c * x - s * y, s * x + c * y);
                }
                for k in 0..n {
                    let (x, y) = (a[p * n + k], a[q * n + k]);
                    (a[p * n + k], a[q * n + k]) = (c * x - s * y, s * x + c * y);
                    let (x, y) = (v[k * n + p], v[k * n + q]);
                    (v[k * n + p], v[k * n + q]) = (c * x - s * y, s * x + c * y);
                }
            }
        }
        if rest <= 1e-17 * size {
            break;
        }
    }
    let mut x = vec![0.0; n];
    for k in (0..n).filter(|k| a[k * n + k] > 1e-13 * size) {
        let along: f64 = (0..n).map(|i| v[i * n + k] * b[i]).sum();
        (0..n).for_each(|i| x[i] += v[i * n + k] * along / a[k * n + k]);
    }
    x
}

impl Problem {
    /// Runs the controls and then all other objects scheduled on `flag`; the controls of
    /// `INITIAL` run after the initial set-up instead.
    pub fn execute(&mut self, flag: Exec) -> Result<()> {
        let within = [
            Exec::INITIAL,
            Exec::LINEAR,
            Exec::NONLINEAR,
            Exec::NONLINEAR_CONVERGENCE,
        ];
        if !within.contains(&flag) {
            self.steered(|s, p| s.steer(flag, p))?;
        }
        self.run_objects(flag)
    }

    /// Runs the auxiliary kernels and postprocessors scheduled on `flag`. Postprocessors that
    /// an auxiliary kernel reads run before the auxiliary system, all others after it.
    fn run_objects(&mut self, flag: Exec) -> Result<()> {
        let mut early = vec![false; self.pps.len()];
        let mut stack: Vec<usize> = self
            .aux
            .iter()
            .filter(|a| a.on.has(flag))
            .flat_map(|a| a.pps.clone())
            .collect();
        while let Some(i) = stack.pop() {
            if !std::mem::replace(&mut early[i], true) {
                stack.extend(&self.pps[i].pps);
            }
        }
        for (e, p) in early.iter_mut().zip(&self.pps) {
            *e = p.before_aux.unwrap_or(*e);
        }
        let mut order = self.pp_order.clone();
        order.sort_by_key(|&i| self.pps[i].group);
        for before in [true, false] {
            for &i in &order {
                if early[i] == before && self.pps[i].on.has(flag) {
                    self.run_object(i, flag)?;
                }
            }
            if before {
                self.compute_aux(flag)?;
            }
        }
        if self.check_aux_state {
            self.check_state(flag)?;
        }
        self.check_functions()
    }

    /// Runs one object if it is scheduled on `flag`.
    pub fn execute_named(&mut self, flag: Exec, name: &str) -> Result<()> {
        let runs = |p: &crate::PpTerm| p.name == name && p.on.has(flag);
        match self.pps.iter().position(runs) {
            Some(i) => self.run_object(i, flag),
            None => Ok(()),
        }
    }

    pub fn division(&self, name: &str) -> Result<&dyn mrs_objects::Division> {
        (self.divisions.get(name)).map(|d| &**d).ok_or_else(|| {
            Error::input(format!(
                "The MeshDivision object '{name}' does not exist in the application '{}'",
                self.name
            ))
        })
    }

    /// Points of a `Positions` object (`getPositionsObject`); those for the start of the run if
    /// they are wanted and there are any.
    pub fn positions(&self, name: &str, initial: bool) -> Result<Vec<Point>> {
        let all = self.pps.iter().position(|p| p.name == name);
        let held = all.and_then(|i| self.fields.held.get(i));
        let points = held.and_then(|h| h.places.as_ref()).ok_or_else(|| {
            Error::input(format!(
                "The Positions object '{name}' does not exist or has no positions yet"
            ))
        })?;
        let wrong = |text| Err(Error::input(format!("Positions '{name}': {text}")));
        match (&points.first, initial) {
            (Some(p), true) => Ok(p.clone()),
            (Some(p), false) if p.len() != points.all.len() => {
                wrong("Initial positions and current positions array length do not match")
            }
            _ if points.all.is_empty() => wrong("Positions vector has not been initialized."),
            _ => Ok(points.all.clone()),
        }
    }

    /// A value of a reporter, a column of a vector postprocessor or a postprocessor.
    pub fn reporter(&self, object: &str, value: &str) -> Option<serde_json::Value> {
        let i = self.pps.iter().position(|p| p.name == object)?;
        if !matches!(self.pps[i].obj, Postprocessor::User(_)) {
            return (value == "value").then(|| self.fields.pps[i].into());
        }
        let held = &self.fields.held[i];
        if let Some(c) = held.column(value) {
            return Some(c.into());
        }
        let r = held.reported.iter().find(|r| r.name == value)?;
        Some(r.value.clone())
    }

    /// The same with its C++ type.
    pub fn reported_value(&self, object: &str, value: &str) -> Option<mrs_objects::Reported> {
        let i = self.pps.iter().position(|p| p.name == object)?;
        let own = self.fields.held[i].reported.iter();
        if let Some(r) = own.clone().find(|r| r.name == value) {
            return Some(r.clone());
        }
        let x = self.reporter(object, value)?;
        Some(mrs_objects::Reported {
            name: value.to_string(),
            kind: if x.is_array() {
                "std::vector<double>"
            } else {
                "double"
            }
            .to_string(),
            value: x,
        })
    }

    /// Adds a value to a reporter.
    pub fn declare_reporter(&mut self, object: &str, value: mrs_objects::Reported) -> Result<()> {
        let i = (self.pps.iter().position(|p| p.name == object))
            .ok_or_else(|| Error::input(format!("The reporter '{object}' does not exist")))?;
        let own = &mut self.fields.held[i].reported;
        match own.iter_mut().find(|r| r.name == value.name) {
            Some(r) => *r = value,
            None => own.push(value),
        }
        Ok(())
    }

    /// Gives such a value; false if it does not exist.
    pub fn set_reporter(
        &mut self,
        object: &str,
        value: &str,
        x: serde_json::Value,
    ) -> Result<bool> {
        let wrong = || {
            Error::input(format!(
                "The reporter value \"{object}/{value}\" has another type than the value that is transferred to it"
            ))
        };
        let Some(i) = self.pps.iter().position(|p| p.name == object) else {
            return Ok(false);
        };
        if !matches!(self.pps[i].obj, Postprocessor::User(_)) {
            if value != "value" {
                return Ok(false);
            }
            self.fields.pps[i] = x.as_f64().ok_or_else(wrong)?;
            return Ok(true);
        }
        let held = &mut self.fields.held[i];
        if let Some(c) = held.columns.iter_mut().find(|c| c.0 == value) {
            let all = x.as_array().ok_or_else(wrong)?;
            let all: Option<Vec<f64>> = all.iter().map(serde_json::Value::as_f64).collect();
            c.1 = all.ok_or_else(wrong)?;
            return Ok(true);
        }
        let Some(r) = held.reported.iter_mut().find(|r| r.name == value) else {
            return Ok(false);
        };
        let same = std::mem::discriminant(&r.value) == std::mem::discriminant(&x);
        if !same && !r.value.is_null() {
            return Err(wrong());
        }
        r.value = x;
        Ok(true)
    }

    /// Runs the objects of `flag` a second time and refuses results that change.
    fn check_state(&mut self, flag: Exec) -> Result<()> {
        let kept = self.fields.clone();
        self.check_aux_state = false;
        let again = self.run_objects(flag);
        self.check_aux_state = true;
        let new = std::mem::replace(&mut self.fields, kept);
        again?;
        for (what, a, b) in [
            ("aux variables", &self.fields.aux, &new.aux),
            ("real reporter values", &self.fields.pps, &new.pps),
        ] {
            let d: Vec<f64> = a.iter().zip(b).map(|(a, b)| a - b).collect();
            if mrs_linalg::norm(&d) > 1e-8 * mrs_linalg::norm(a) {
                return Err(Error::solve(format!(
                    "Aux kernels, user objects appear to have states for {what} on {}.",
                    flag.first_name()
                )));
            }
        }
        Ok(())
    }

    /// Runs a postprocessor or user object and keeps its result.
    pub(crate) fn run_object(&mut self, i: usize, flag: Exec) -> Result<()> {
        if !matches!(self.pps[i].obj, Postprocessor::User(_)) {
            self.remember(i);
            self.fields.pps[i] = self.postprocessor(i)?;
            return Ok(());
        }
        let mut held = std::mem::take(&mut self.fields.held[i]);
        let result = self.user_object(i, flag, &mut held);
        let stop = held.stop.take();
        self.fields.held[i] = held;
        result?;
        if let Some(s) = stop {
            if !s.text.is_empty() {
                self.say(&s.text);
            }
            self.end_run |= s.hard == Some(true);
            self.fail_step |= s.hard == Some(false);
        }
        Ok(())
    }

    /// Updates the memory of a postprocessor that keeps some.
    fn remember(&mut self, i: usize) {
        let Postprocessor::General(g) = &self.pps[i].obj else {
            return;
        };
        let ctx = self.fields.ctx();
        let [a, b] = self.fields.memory[i];
        self.fields.memory[i] = match g {
            General::TimeExtreme { of, how, .. } => {
                let v = how.of(of.get(&ctx));
                let best = how.better(a, v);
                [best, if best == v { ctx.t } else { b }]
            }
            // failures counted before the current step, and that step
            General::Failures { .. } if b != ctx.step as f64 => {
                [self.fields.failures as f64, ctx.step as f64]
            }
            _ => return,
        };
    }

    /// Evaluates the auxiliary kernels scheduled on `flag`.
    pub(crate) fn compute_aux(&mut self, flag: Exec) -> Result<()> {
        let mut moving = self.fields.moving.take();
        (self.asm).follow(&self.physics, &self.fields.state(), &mut moving);
        self.fields.moving = moving;
        let mut aux = std::mem::take(&mut self.fields.aux);
        let mut s = Scratch::<f64>::default();
        let mut result = Ok(());
        for k in 0..self.aux.len() {
            if self.aux[k].on.has(flag) && result.is_ok() {
                result = self.aux_kernel(k, &mut aux, &mut s);
            }
        }
        self.fields.aux = aux;
        result
    }

    /// The context while the auxiliary solution is being computed in `aux`.
    pub(crate) fn ctx_with<'a>(&'a self, aux: &'a [f64]) -> mrs_objects::Ctx<'a> {
        let mut c = self.fields.ctx();
        c.scalars[1] = aux.get(self.fields.scalars[1]..).unwrap_or(&[]);
        c
    }

    fn aux_kernel(&self, k: usize, aux: &mut [f64], s: &mut Scratch<f64>) -> Result<()> {
        let a = &self.aux[k];
        if let Some(c) = a.obj.copies() {
            self.copy_tag(k, &c, aux);
            return Ok(());
        }
        let mesh = self.asm.mesh();
        let map = self.asm.aux();
        let fe = map.vars[a.var].fe;
        if let (Some(p), true) = (a.obj.projects(), fe.is_nodal()) {
            return self.project(k, p, aux);
        }
        if fe.is_nodal() || fe.is_scalar() {
            let nodes: Vec<u32> = match &a.boundaries {
                _ if fe.is_scalar() => vec![0],
                Some(b) => b
                    .iter()
                    .filter_map(|b| mesh.node_sets.get(b))
                    .flatten()
                    .copied()
                    .collect(),
                None => self.block_nodes(&a.blocks),
            };
            if let Some((on, incremental)) = a.mortar {
                let gaps = (self.asm).weighted_gaps(&self.physics, &self.fields.state(), on, a.var);
                let gaps: std::collections::BTreeMap<u32, f64> = gaps.into_iter().collect();
                for n in nodes {
                    if let Some(d) = map.node_dof(a.var, n) {
                        let old = if incremental {
                            self.fields.aux_old[d]
                        } else {
                            0.0
                        };
                        aux[d] = old + gaps.get(&n).copied().unwrap_or(0.0);
                    }
                }
                return Ok(());
            }
            let (mut v, mut w) = (Vec::new(), Vec::new());
            for n in nodes {
                let Some(d) = map.node_dof(a.var, n) else {
                    continue;
                };
                // later kernels see the values of earlier ones
                let st = mrs_assembly::State {
                    aux,
                    ..self.fields.state()
                };
                self.asm.at_node::<f64>(&st, n, &mut v, &mut w);
                let gaps = self.asm.gaps_at_node(&st, n);
                let p = if fe.is_scalar() {
                    [0.0; 3]
                } else {
                    self.asm.node_at(&self.physics, &st, n, a.moved)
                };
                let q = Qp {
                    gaps: &gaps,
                    ..Qp::at_node(p, &v, &w)
                };
                let value = a.obj.value(
                    &mrs_objects::Ctx {
                        place: q.p,
                        ..self.ctx_with(aux)
                    },
                    &q,
                );
                aux[d] = value;
            }
            return Ok(());
        }
        // constant monomial: average over the element or over its sides on the boundaries
        // the last side of an element stays, so their order matters
        let places: Vec<(u32, Option<usize>, i32)> = match &a.boundaries {
            Some(b) => {
                let set = |&b: &i32| {
                    let sides = mesh.side_sets.get(&b).into_iter().flatten();
                    sides.map(move |&(e, s)| (e, Some(s.into()), b))
                };
                let mut sides: Vec<_> = b.iter().flat_map(set).collect();
                sides.sort_unstable();
                sides
            }
            None => (0..mesh.n_elems() as u32).map(|e| (e, None, 0)).collect(),
        };
        let mut dof = Vec::new();
        for (e, side, boundary) in places {
            let e = e as usize;
            if side.is_none() && !a.blocks.contains(&mesh.subdomain[e]) {
                continue;
            }
            dof.clear();
            map.elem_dofs(mesh, a.var, e, &mut dof);
            let mut shapes = (e, side);
            if dof.is_empty() {
                // the variable may live on the element made from this side
                let Some(i) = side else { continue };
                const RULE: &str = "Make sure that the lower-d variable lives on a lower-d block that is a superset of the boundary";
                let Some(low) = self.element_of_side(e, i) else {
                    return Err(Error::input(format!(
                        "No lower-dimensional element. {RULE}"
                    )));
                };
                map.elem_dofs(mesh, a.var, low, &mut dof);
                if dof.is_empty() {
                    return Err(Error::input(format!("No degrees of freedom. {RULE}")));
                }
                shapes = (low, None);
            }
            let st = mrs_assembly::State {
                aux,
                ..self.fields.state()
            };
            self.asm
                .reinit_on(&self.physics, &st, (e, side, a.moved), s)?;
            s.batch.site.boundary = boundary;
            let ctx = mrs_objects::Ctx {
                place: self.asm.centroid_at(&self.physics, &st, e, a.moved),
                ..self.ctx_with(aux)
            };
            let at = |q| a.obj.value_at(&ctx, &s.batch, q);
            if let [d] = dof[..] {
                let mut acc = Acc::new(Reduce::Average);
                for q in 0..s.batch.len() {
                    acc.add(at(q), s.geom.jxw[q]);
                }
                aux[d as usize] = acc.finish();
                continue;
            }
            // least squares; on a side the mass matrix lacks rank, and the shortest solution
            // is taken as upstream
            let (n, phi) = (
                dof.len(),
                self.asm
                    .shapes(self.asm.dofs().vars.len() + a.var, shapes.0, shapes.1),
            );
            let (mut mass, mut load) = (vec![0.0; n * n], vec![0.0; n]);
            for (q, phi) in phi.chunks_exact(n).enumerate() {
                let (w, v) = (s.geom.jxw[q], at(q));
                for i in 0..n {
                    load[i] += w * phi[i].0 * v;
                    for j in 0..n {
                        mass[i * n + j] += w * phi[i].0 * phi[j].0;
                    }
                }
            }
            for (&d, x) in dof.iter().zip(shortest(mass, &load)) {
                aux[d as usize] = x;
            }
        }
        Ok(())
    }

    /// Values of a variable at the nodes of the auxiliary kernel `k` (`ProjectionAux`). What is
    /// not continuous there is averaged over the elements around the node.
    fn project(&self, k: usize, p: ProjectionOf, aux: &mut [f64]) -> Result<()> {
        let a = &self.aux[k];
        let (mesh, map) = (self.asm.mesh(), self.asm.aux());
        let nodes: Vec<u32> = match &a.boundaries {
            Some(b) => {
                let sets = b.iter().filter_map(|b| mesh.node_sets.get(b));
                sets.flatten().copied().collect()
            }
            None => self.block_nodes(&a.blocks),
        };
        let mut around = vec![Vec::new(); mesh.n_nodes()];
        for e in 0..mesh.n_elems() {
            if !p.own_blocks || a.blocks.contains(&mesh.subdomain[e]) {
                for (i, &n) in mesh.elem(e).iter().enumerate() {
                    around[n as usize].push((e, i));
                }
            }
        }
        let mut volumes = std::collections::HashMap::new();
        let mut d = Vec::new();
        for n in nodes {
            let Some(own) = map.node_dof(a.var, n) else {
                continue;
            };
            let (mut sum, mut weights, mut dims) = (0.0, 0.0, Vec::new());
            for &(e, i) in &around[n as usize] {
                let (of, v, x) = match p.v {
                    Coupled::Sol(v) => (self.asm.dofs(), v, &self.fields.u[..]),
                    Coupled::Aux(v) => (map, v, &aux[..]),
                    Coupled::Const(c) => {
                        (sum, weights) = (c, 1.0);
                        break;
                    }
                };
                d.clear();
                of.elem_dofs(mesh, v, e, &mut d);
                if d.is_empty() {
                    continue;
                }
                let (t, fe) = (mesh.types[e], of.vars[v].fe);
                let phi = |j| mrs_fe::shape(fe, t, j, t.node_ref(i)).0;
                let value: f64 = (d.iter().enumerate())
                    .map(|(j, &d)| x[d as usize] * phi(j))
                    .sum();
                if fe.is_nodal() {
                    (sum, weights) = (value, 1.0);
                    break;
                }
                let mut weight = 1.0;
                if p.by_volume {
                    weight = *volumes.entry(e).or_insert_with(|| mrs_fe::volume(mesh, e));
                    dims.push(t.dim());
                }
                sum += value * weight;
                weights += weight;
            }
            if weights == 0.0 {
                return Err(Error::solve(format!(
                    "{}: Did not find a valid source variable value for node: {:?}",
                    a.name, mesh.nodes[n as usize]
                )));
            }
            if dims.iter().any(|d| *d != dims[0]) {
                return Err(Error::solve(format!(
                    "{}: We should not use multiple element dimensions when computing the volume weighted projection as the units do not make sense",
                    a.name
                )));
            }
            aux[own] = sum / weights;
        }
        Ok(())
    }

    /// The element of lower dimension that a generator made from a side.
    fn element_of_side(&self, e: usize, side: usize) -> Option<usize> {
        let mesh = self.asm.mesh();
        let on = mesh.side_nodes(e, side);
        let mut of = mesh.parents.iter().filter(|p| *p.1 as usize == e);
        let same = |low: usize| mesh.elem(low).iter().all(|n| on.contains(n));
        of.find(|p| same(*p.0 as usize)).map(|p| *p.0 as usize)
    }

    /// Nodes of the elements of some blocks, ascending.
    pub(crate) fn block_nodes(&self, blocks: &[i32]) -> Vec<u32> {
        let mesh = self.asm.mesh();
        let mut n: Vec<u32> = (0..mesh.n_elems())
            .filter(|&e| blocks.contains(&mesh.subdomain[e]))
            .flat_map(|e| mesh.elem(e).iter().copied())
            .collect();
        n.sort_unstable();
        n.dedup();
        n
    }

    /// Nodes of the boundaries or blocks an object is restricted to, ascending.
    pub(crate) fn term_nodes(&self, p: &crate::PpTerm) -> Vec<u32> {
        if p.boundaries.is_empty() {
            return self.block_nodes(&p.blocks);
        }
        let sets = &self.asm.mesh().node_sets;
        let of = p.boundaries.iter().filter_map(|b| sets.get(b)).flatten();
        let mut n: Vec<u32> = of.copied().collect();
        n.sort_unstable();
        n.dedup();
        n
    }

    fn integrate(
        &self,
        f: &dyn Sampler,
        how: Reduce,
        moved: bool,
        places: impl Iterator<Item = (usize, Option<usize>)>,
    ) -> Result<Acc> {
        let (ctx, st) = (self.fields.ctx(), self.fields.state());
        let mut s = Scratch::<f64>::default();
        let mut acc = Acc::new(how);
        for (e, side) in places {
            self.asm
                .reinit_on(&self.physics, &st, (e, side, moved), &mut s)?;
            for q in 0..s.batch.len() {
                if !f.counts(&ctx, s.batch.site, q) {
                    continue;
                }
                let at = s.batch.at(q);
                acc.add_keyed(f.key(&ctx, &at), f.at(&ctx, &at), s.geom.jxw[q]);
            }
        }
        Ok(acc)
    }

    /// Current value of a postprocessor.
    pub fn postprocessor(&self, i: usize) -> Result<f64> {
        let p = &self.pps[i];
        let mesh = self.asm.mesh();
        let ctx = self.fields.ctx();
        match &p.obj {
            Postprocessor::Volume(f, how) => {
                let elems = (0..mesh.n_elems()).filter(|&e| p.blocks.contains(&mesh.subdomain[e]));
                Ok(self
                    .integrate(&**f, *how, p.moved, elems.map(|e| (e, None)))?
                    .finish())
            }
            Postprocessor::Side(f, how) => {
                let sides = p
                    .boundaries
                    .iter()
                    .filter_map(|b| mesh.side_sets.get(b))
                    .flatten();
                let acc = self.integrate(
                    &**f,
                    *how,
                    p.moved,
                    sides.map(|&(e, s)| (e as usize, Some(s as usize))),
                )?;
                if *how == Reduce::Average && acc.measure.abs() <= 1e-12 {
                    let mut text = "The total area of the boundary is zero.".to_string();
                    if matches!(self.physics.coord, mrs_assembly::Coord::Rz(_)) {
                        text += " This could be due to using a boundary on the centerline of an axisymmetric model.";
                    }
                    return Err(Error::solve(text));
                }
                Ok(acc.finish())
            }
            Postprocessor::Nodal(f, how, var) => {
                let nodes = self.term_nodes(p);
                let st = self.fields.state();
                let (mut v, mut w) = (Vec::new(), Vec::new());
                let mut acc = Acc::new(*how);
                for n in nodes {
                    if self.nodal_dof(*var, n).is_none() {
                        continue;
                    }
                    self.asm.at_node::<f64>(&st, n, &mut v, &mut w);
                    let x = self.asm.node_at(&self.physics, &st, n, p.moved);
                    let q = Qp::at_node(x, &v, &w);
                    acc.add_keyed(f.key(&ctx, &q), f.at(&ctx, &q), 1.0);
                }
                Ok(acc.finish())
            }
            Postprocessor::General(g) => self.general(g, i),
            Postprocessor::User(_) => Ok(0.0),
        }
    }

    pub(crate) fn nodal_dof(&self, v: Coupled, node: u32) -> Option<usize> {
        let (m, i) = match v {
            Coupled::Sol(i) => (self.asm.dofs(), i),
            Coupled::Aux(i) => (self.asm.aux(), i),
            Coupled::Const(_) => return None,
        };
        if m.vars[i].fe.is_nodal() {
            m.node_dof(i, node)
        } else {
            None
        }
    }

    fn general(&self, g: &General, i: usize) -> Result<f64> {
        let (name, blocks) = (&self.pps[i].name, &self.pps[i].blocks);
        let mesh = self.asm.mesh();
        let ctx = self.fields.ctx();
        let value = |v: Coupled, d: usize| match v {
            Coupled::Aux(_) => self.fields.aux[d],
            _ => self.fields.u[d],
        };
        Ok(match g {
            General::Function {
                f,
                point,
                time,
                scale,
            } => {
                let t = time.map_or(ctx.t, |t| t.get(&ctx));
                scale * f.value(&mrs_objects::Ctx { t, ..ctx }, &point.map(|p| p.get(&ctx)))
            }
            General::PointValue { v, at } => {
                let moved = self.pps[i].moved && !self.physics.displacements.is_empty();
                let moved =
                    moved.then(|| (self.asm).displaced(&self.physics, &self.fields.state()));
                let of = moved.as_ref().unwrap_or(self.asm.mesh());
                self.sample_in(of, *v, *at)?.ok_or_else(|| {
                    Error::solve(format!(
                        "No element located at {at:?} in PointValue Postprocessor named: {name}"
                    ))
                })?
            }
            General::Scalar(v, exact) => {
                let (m, i) = match *v {
                    Coupled::Sol(i) => (self.asm.dofs(), i),
                    Coupled::Aux(i) => (self.asm.aux(), i),
                    Coupled::Const(c) => return Ok(c),
                };
                let u = m.node_dof(i, 0).map_or(0.0, |d| value(*v, d));
                match exact {
                    Some(f) => (u - f.value(&ctx, &[0.0; 3])).abs(),
                    None => u,
                }
            }
            General::NodeValue { v, node, scale } => {
                if *node >= mesh.n_nodes() {
                    return Err(Error::input(format!(
                        "Node #{node} specified in '{name}' not found in the mesh!"
                    )));
                }
                self.nodal_dof(*v, *node as u32)
                    .map_or(0.0, |d| scale * value(*v, d))
            }
            General::ElementValue { v, elem } => {
                if *elem >= mesh.n_elems() {
                    return Err(Error::input(format!(
                        "Element #{elem} specified in '{name}' not found in the mesh!"
                    )));
                }
                let st = self.fields.state();
                let mut s = Scratch::<f64>::default();
                self.asm.reinit(&self.physics, &st, *elem, None, &mut s)?;
                let mut acc = Acc::new(Reduce::Average);
                for q in 0..s.batch.len() {
                    // upstream takes the plain mean over the quadrature points
                    acc.add(s.batch.at(q).val(*v), 1.0);
                }
                acc.finish()
            }
            General::NumDofs { nl, aux } => {
                let mut n = 0;
                if *nl {
                    n += self.asm.dofs().n_dofs;
                }
                if *aux {
                    n += self.asm.aux().n_dofs;
                }
                n as f64
            }
            General::Count {
                v,
                block,
                value: limit,
                greater,
            } => {
                let (map, i) = match *v {
                    Coupled::Sol(i) => (self.asm.dofs(), i),
                    Coupled::Aux(i) => (self.asm.aux(), i),
                    Coupled::Const(_) => return Ok(0.0),
                };
                let mut dofs = Vec::new();
                for e in 0..mesh.n_elems() {
                    if block.is_none_or(|b| b == mesh.subdomain[e]) {
                        map.elem_dofs(mesh, i, e, &mut dofs);
                    }
                }
                dofs.sort_unstable();
                dofs.dedup();
                let hit = |d: &&u32| {
                    let x = value(*v, **d as usize);
                    if *greater { x > *limit } else { x < *limit }
                };
                dofs.iter().filter(hit).count() as f64
            }
            General::MostDofs => {
                let vars = &self.asm.dofs().vars;
                let of = |t: &mrs_mesh::ElemType| vars.iter().map(|v| v.fe.n_dofs(*t)).max();
                mesh.types.iter().filter_map(of).max().unwrap_or(0) as f64
            }
            General::Points => {
                let (st, mut s, mut n) = (self.fields.state(), Scratch::<f64>::default(), 0);
                for e in (0..mesh.n_elems()).filter(|&e| blocks.contains(&mesh.subdomain[e])) {
                    self.asm.reinit(&self.physics, &st, e, None, &mut s)?;
                    n += s.batch.len();
                }
                n as f64
            }
            General::Receiver { .. } => ctx.pps[i],
            General::Constant(v) => *v,
            General::Of(f) => f(&ctx)?,
            General::TimeExtreme { time, .. } => self.fields.memory[i][usize::from(*time)],
            General::Failures { current } => {
                let before = if *current {
                    self.fields.memory[i][0]
                } else {
                    0.0
                };
                self.fields.failures as f64 - before
            }
            General::Change { of, .. } => g.change(*of, &ctx),
            General::OnLine(l) => self.on_line(l, name)?,
            General::NumElements => mesh.n_elems() as f64,
            General::NumNodes => mesh.n_nodes() as f64,
            General::TimestepSize => ctx.dt,
            General::Time => ctx.t,
            General::NonlinearIterations => self.nonlinear_its as f64,
            General::LinearIterations => self.linear_its as f64,
            General::FixedPointIterations(shift) => self.fixed.iterations() as f64 + shift,
            General::AverageElementSize => {
                let of = |e: &usize| blocks.contains(&mesh.subdomain[*e]);
                let h: f64 = (0..mesh.n_elems()).filter(of).map(|e| hmax(mesh, e)).sum();
                h / (0..mesh.n_elems()).filter(of).count() as f64
            }
            General::Parsed { expr, args, time } => {
                let mut a: Vec<f64> = args.iter().map(|p| p.get(&ctx)).collect();
                if *time {
                    a.push(ctx.t);
                }
                expr.eval(&a)
            }
        })
    }

    /// Distance from the start of a line at which a variable takes a value, by bisection.
    fn on_line(&self, l: &OnLine, name: &str) -> Result<f64> {
        let fail = |text: String| {
            if l.required {
                Err(Error::solve(format!(
                    "The following error occurred in the Postprocessor '{name}' of type FindValueOnLine.\n\n{text}"
                )))
            } else {
                Ok(l.default)
            }
        };
        let at = |s: f64| -> Result<f64> {
            let p = std::array::from_fn(|k| s * (l.end[k] - l.start[k]) + l.start[k]);
            self.sample(l.v, p)?.ok_or_else(|| {
                Error::solve("No element found at the current search point. Please make sure the sampling line stays inside the mesh completely.")
            })
        };
        let (left, right) = (at(0.0)?, at(1.0)?);
        let (low, high) = (left.min(right), left.max(right));
        let target = l.target;
        if target < low {
            return fail(format!(
                "Target value {target:.4e} is less than the minimum sampled value {low:.4e}"
            ));
        }
        if target > high {
            return fail(format!(
                "Target value {target:.4e} is greater than the maximum sampled value {high:.4e}"
            ));
        }
        let (mut a, mut b, mut value) = (0.0, 1.0, 0.0);
        for _ in 0..l.depth {
            let s = (a + b) / 2.0;
            value = at(s)?;
            if (value - target).abs() <= l.tol {
                let length: f64 = (0..3).map(|k| (l.end[k] - l.start[k]).powi(2)).sum();
                return Ok(s * length.sqrt());
            }
            let to_the_left = if left < right {
                target < value
            } else {
                target > value
            };
            if to_the_left { b = s } else { a = s }
        }
        fail(format!(
            "Target value {target:.4e} not found on line within tolerance.\nLast sample: {value:.4e}, difference from target: {:.4e}",
            (target - value).abs()
        ))
    }

    /// Value of a variable at a point; `None` outside the mesh.
    pub fn sample(&self, v: Coupled, at: Point) -> Result<Option<f64>> {
        self.sample_in(self.asm.mesh(), v, at)
    }

    /// The same where the elements have the places of `mesh`, for example the displaced one.
    pub(crate) fn sample_in(
        &self,
        mesh: &mrs_mesh::Mesh,
        v: Coupled,
        at: Point,
    ) -> Result<Option<f64>> {
        let (map, i, x) = match v {
            Coupled::Sol(i) => (self.asm.dofs(), i, &self.fields.u),
            Coupled::Aux(i) => (self.asm.aux(), i, &self.fields.aux),
            Coupled::Const(c) => return Ok(Some(c)),
        };
        for e in 0..mesh.n_elems() {
            let Some((c, r)) = locate(mesh, e, at) else {
                continue;
            };
            let mut d = Vec::new();
            map.elem_dofs(mesh, i, e, &mut d);
            if d.is_empty() {
                continue;
            }
            let phi = eval_at(map.vars[i].fe, mesh.types[e], &c, r);
            return Ok(Some(
                d.iter().zip(&phi).map(|(&d, p)| x[d as usize] * p.0).sum(),
            ));
        }
        Ok(None)
    }
}

#[cfg(test)]
mod tests {
    use super::shortest;

    #[test]
    fn least_squares() {
        let near = |a: Vec<f64>, b: [f64; 3]| a.iter().zip(b).all(|(x, y)| (x - y).abs() < 1e-14);
        let a = vec![4.0, 1.0, 0.5, 1.0, 3.0, 0.0, 0.5, 0.0, 2.0];
        assert!(near(shortest(a, &[7.5, 7.0, 6.5]), [1.0, 2.0, 3.0]));
        // of all solutions of x + y = 2, z = 0
        let a = vec![1.0, 1.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1.0];
        assert!(near(shortest(a, &[2.0, 2.0, 0.0]), [1.0, 1.0, 0.0]));
    }
}

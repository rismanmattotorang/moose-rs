// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Auxiliary variables and postprocessors.

use crate::{Exec, Problem};
use mrs_assembly::Scratch;
use mrs_core::{Error, Result};
use mrs_fe::{eval_at, inverse_map};
use mrs_mesh::Point;
use mrs_objects::{Coupled, General, Postprocessor, Qp, Reduce, Sampler};

/// Accumulates samples according to a [`Reduce`].
struct Acc {
    how: Reduce,
    sum: f64,
    measure: f64,
    extreme: Option<f64>,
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
        self.sum += v * w;
        self.measure += w;
        self.extreme = Some(match (self.how, self.extreme) {
            (Reduce::Max, Some(m)) => m.max(v),
            (Reduce::Min, Some(m)) => m.min(v),
            _ => v,
        });
    }
    fn finish(self) -> f64 {
        match self.how {
            Reduce::Sum => self.sum,
            Reduce::Average => self.sum / self.measure,
            Reduce::Root => self.sum.sqrt(),
            // the start values of MOOSE's extreme-value postprocessors
            Reduce::Max => self.extreme.unwrap_or(-f64::MAX),
            Reduce::Min => self.extreme.unwrap_or(f64::MAX),
        }
    }
}

impl Problem {
    /// Runs the auxiliary kernels and postprocessors scheduled on `flag`. Postprocessors that
    /// an auxiliary kernel reads run before the auxiliary system, all others after it.
    pub fn execute(&mut self, flag: Exec) -> Result<()> {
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
        for before in [true, false] {
            for i in self.pp_order.clone() {
                if early[i] == before && self.pps[i].on.has(flag) {
                    self.fields.pps[i] = self.postprocessor(i)?;
                }
            }
            if before {
                self.compute_aux(flag)?;
            }
        }
        Ok(())
    }

    /// Evaluates the auxiliary kernels scheduled on `flag`.
    pub(crate) fn compute_aux(&mut self, flag: Exec) -> Result<()> {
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

    fn aux_kernel(&self, k: usize, aux: &mut [f64], s: &mut Scratch<f64>) -> Result<()> {
        let a = &self.aux[k];
        let mesh = self.asm.mesh();
        let map = self.asm.aux();
        let ctx = self.fields.ctx();
        if map.vars[a.var].fe.is_nodal() {
            let nodes: Vec<u32> = match &a.boundaries {
                Some(b) => b
                    .iter()
                    .filter_map(|b| mesh.node_sets.get(b))
                    .flatten()
                    .copied()
                    .collect(),
                None => self.block_nodes(&a.blocks),
            };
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
                let q = Qp {
                    p: mesh.nodes[n as usize],
                    normal: [0.0; 3],
                    vars: &v,
                    aux: &w,
                    props: &[],
                };
                aux[d] = a.obj.value(&ctx, &q);
            }
            return Ok(());
        }
        // constant monomial: average over the element or over its sides on the boundaries
        let places: Vec<(u32, Option<usize>)> = match &a.boundaries {
            Some(b) => b
                .iter()
                .filter_map(|b| mesh.side_sets.get(b))
                .flatten()
                .map(|&(e, s)| (e, Some(s as usize)))
                .collect(),
            None => (0..mesh.n_elems() as u32).map(|e| (e, None)).collect(),
        };
        let mut dof = Vec::new();
        for (e, side) in places {
            let e = e as usize;
            if side.is_none() && !a.blocks.contains(&mesh.subdomain[e]) {
                continue;
            }
            dof.clear();
            map.elem_dofs(mesh, a.var, e, &mut dof);
            let Some(&d) = dof.first() else { continue };
            let st = mrs_assembly::State {
                aux,
                ..self.fields.state()
            };
            self.asm.reinit(&self.physics, &st, e, side, s)?;
            let mut acc = Acc::new(Reduce::Average);
            for q in 0..s.batch.len() {
                acc.add(a.obj.value(&ctx, &s.batch.at(q)), s.geom.jxw[q]);
            }
            aux[d as usize] = acc.finish();
        }
        Ok(())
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

    fn integrate(
        &self,
        f: &dyn Sampler,
        how: Reduce,
        places: impl Iterator<Item = (usize, Option<usize>)>,
    ) -> Result<f64> {
        let (ctx, st) = (self.fields.ctx(), self.fields.state());
        let mut s = Scratch::<f64>::default();
        let mut acc = Acc::new(how);
        for (e, side) in places {
            self.asm.reinit(&self.physics, &st, e, side, &mut s)?;
            for q in 0..s.batch.len() {
                acc.add(f.at(&ctx, &s.batch.at(q)), s.geom.jxw[q]);
            }
        }
        Ok(acc.finish())
    }

    /// Current value of a postprocessor.
    pub fn postprocessor(&self, i: usize) -> Result<f64> {
        let p = &self.pps[i];
        let mesh = self.asm.mesh();
        let ctx = self.fields.ctx();
        match &p.obj {
            Postprocessor::Volume(f, how) => {
                let elems = (0..mesh.n_elems()).filter(|&e| p.blocks.contains(&mesh.subdomain[e]));
                self.integrate(&**f, *how, elems.map(|e| (e, None)))
            }
            Postprocessor::Side(f, how) => {
                let sides = p
                    .boundaries
                    .iter()
                    .filter_map(|b| mesh.side_sets.get(b))
                    .flatten();
                self.integrate(
                    &**f,
                    *how,
                    sides.map(|&(e, s)| (e as usize, Some(s as usize))),
                )
            }
            Postprocessor::Nodal(f, how, var) => {
                let nodes: Vec<u32> = if p.boundaries.is_empty() {
                    self.block_nodes(&p.blocks)
                } else {
                    let mut n: Vec<u32> = p
                        .boundaries
                        .iter()
                        .filter_map(|b| mesh.node_sets.get(b))
                        .flatten()
                        .copied()
                        .collect();
                    n.sort_unstable();
                    n.dedup();
                    n
                };
                let st = self.fields.state();
                let (mut v, mut w) = (Vec::new(), Vec::new());
                let mut acc = Acc::new(*how);
                for n in nodes {
                    if self.nodal_dof(*var, n).is_none() {
                        continue;
                    }
                    self.asm.at_node::<f64>(&st, n, &mut v, &mut w);
                    let q = Qp {
                        p: mesh.nodes[n as usize],
                        normal: [0.0; 3],
                        vars: &v,
                        aux: &w,
                        props: &[],
                    };
                    acc.add(f.at(&ctx, &q), 1.0);
                }
                Ok(acc.finish())
            }
            Postprocessor::General(g) => self.general(g, &p.name, &p.blocks),
        }
    }

    fn nodal_dof(&self, v: Coupled, node: u32) -> Option<usize> {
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

    fn general(&self, g: &General, name: &str, blocks: &[i32]) -> Result<f64> {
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
            General::PointValue { v, at } => self.sample(*v, *at)?.ok_or_else(|| {
                Error::solve(format!(
                    "No element located at {at:?} in PointValue Postprocessor named: {name}"
                ))
            })?,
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
            General::NumElements => mesh.n_elems() as f64,
            General::NumNodes => mesh.n_nodes() as f64,
            General::TimestepSize => ctx.dt,
            General::NonlinearIterations => self.nonlinear_its as f64,
            General::LinearIterations => self.linear_its as f64,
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

    /// Value of a variable at a point; `None` outside the mesh.
    pub fn sample(&self, v: Coupled, at: Point) -> Result<Option<f64>> {
        let (map, i, x) = match v {
            Coupled::Sol(i) => (self.asm.dofs(), i, &self.fields.u),
            Coupled::Aux(i) => (self.asm.aux(), i, &self.fields.aux),
            Coupled::Const(c) => return Ok(Some(c)),
        };
        let mesh = self.asm.mesh();
        for e in 0..mesh.n_elems() {
            let c: Vec<Point> = mesh
                .elem(e)
                .iter()
                .map(|&n| mesh.nodes[n as usize])
                .collect();
            // cheap rejection by the bounding box, widened for curved elements
            let h = hmax(mesh, e);
            let near = (0..3).all(|k| {
                let (lo, hi) = c
                    .iter()
                    .fold((f64::MAX, f64::MIN), |(l, h), p| (l.min(p[k]), h.max(p[k])));
                at[k] >= lo - 0.1 * h && at[k] <= hi + 0.1 * h
            });
            if !near {
                continue;
            }
            let Some(r) = inverse_map(mesh.types[e], &c, at, 1e-8) else {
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

/// Largest distance between two vertices of an element.
fn hmax(mesh: &mrs_mesh::Mesh, e: usize) -> f64 {
    let v = &mesh.elem(e)[..mesh.types[e].n_vertices()];
    let mut h = 0.0f64;
    for (i, &a) in v.iter().enumerate() {
        for &b in &v[..i] {
            let (p, q) = (mesh.nodes[a as usize], mesh.nodes[b as usize]);
            h = h.max((0..3).map(|k| (p[k] - q[k]).powi(2)).sum());
        }
    }
    h.sqrt()
}

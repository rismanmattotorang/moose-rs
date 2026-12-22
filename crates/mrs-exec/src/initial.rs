// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Projection of initial conditions.
//!
//! As in MOOSE, vertices are interpolated; the remaining degrees of freedom are obtained by
//! projection, first on the sides and then in the interior, with the values found so far held
//! fixed. On three-dimensional second-order elements the edge nodes are interpolated.

use crate::{IcTerm, Problem};
use mrs_core::{Error, Result};
use mrs_fe::{QpGeom, Table};
use mrs_mesh::Point;
use mrs_objects::{At, Coupled};

impl Problem {
    /// Sets the fields from the initial conditions, boundary-restricted ones last.
    pub fn apply_ics(&mut self) -> Result<()> {
        let divisors = (self.ics.iter()).filter(|i| i.obj.divides());
        let mut first: Vec<usize> = divisors.flat_map(|i| i.pps.clone()).collect();
        let early = |p: &crate::PpTerm| p.before_ics && p.on.has(crate::Exec::INITIAL);
        first.extend((0..self.pps.len()).filter(|&i| early(&self.pps[i])));
        let mut k = 0;
        while k < first.len() {
            first.extend(self.pps[first[k]].pps.clone());
            k += 1;
        }
        for i in self.pp_order.clone() {
            if first.contains(&i) {
                self.run_object(i, crate::Exec::INITIAL)?;
            }
        }
        for &i in (self.ics.iter())
            .filter(|i| i.obj.divides())
            .flat_map(|i| &i.pps)
        {
            let user = matches!(self.pps[i].obj, mrs_objects::Postprocessor::User(_));
            if !user && self.fields.pps[i].abs() < 1e-6 {
                let name = &self.pps[i].name;
                return Err(Error::input(format!(
                    "The integral of '{name}' cannot be zero!"
                )));
            }
        }
        let mut u = std::mem::take(&mut self.fields.u);
        let mut aux = std::mem::take(&mut self.fields.aux);
        let mut result = Ok(());
        for on_boundary in [false, true] {
            for ic in self
                .ics
                .iter()
                .filter(|i| i.boundaries.is_some() == on_boundary)
            {
                let x = if matches!(ic.var, Coupled::Aux(_)) {
                    &mut aux
                } else {
                    &mut u
                };
                result = result.and_then(|()| self.apply(ic, x));
            }
        }
        self.fields.u = u;
        self.fields.aux = aux;
        self.fields.u_old.clone_from(&self.fields.u);
        self.fields.u_older.clone_from(&self.fields.u);
        self.fields.aux_old.clone_from(&self.fields.aux);
        self.fields.aux_older.clone_from(&self.fields.aux);
        result.and_then(|()| self.check_functions())
    }

    fn apply(&self, ic: &IcTerm, x: &mut [f64]) -> Result<()> {
        let (map, v) = match ic.var {
            Coupled::Sol(i) => (self.asm.dofs(), i),
            Coupled::Aux(i) => (self.asm.aux(), i),
            Coupled::Const(_) => {
                return Err(Error::input(format!("'{}' has no variable", ic.name)));
            }
        };
        let mesh = self.asm.mesh();
        let ctx = self.fields.ctx();
        let fe = map.vars[v].fe;
        if fe.is_scalar() {
            if let Some(d) = map.node_dof(v, 0) {
                x[d] = ic.obj.value(&ctx, &[0.0; 3]);
            }
            return Ok(());
        }
        if let Some(b) = &ic.boundaries {
            if !fe.is_nodal() {
                return Err(Error::input(format!(
                    "'{}': You are trying to set a boundary restricted variable on non-nodal variable. That is not allowed.",
                    ic.name
                )));
            }
            for &n in b.iter().filter_map(|b| mesh.node_sets.get(b)).flatten() {
                if let Some(d) = map.node_dof(v, n) {
                    x[d] = ic.obj.value_at(&ctx, &mesh.nodes[n as usize], At::Node(n));
                }
            }
            return Ok(());
        }
        // a node shared by several blocks belongs to the lowest one that carries the variable
        let mut owner = vec![i32::MAX; mesh.n_nodes()];
        for e in 0..mesh.n_elems() {
            let b = mesh.subdomain[e];
            if map.vars[v].on_block(b) {
                mesh.elem(e)
                    .iter()
                    .for_each(|&n| owner[n as usize] = owner[n as usize].min(b));
            }
        }
        let mut g = QpGeom::default();
        let mut tables = std::collections::BTreeMap::new();
        for e in 0..mesh.n_elems() {
            if !ic.blocks.contains(&mesh.subdomain[e]) {
                continue;
            }
            let t = mesh.types[e];
            let mut d = Vec::new();
            map.elem_dofs(mesh, v, e, &mut d);
            if d.is_empty() {
                continue;
            }
            let coords: Vec<Point> = mesh
                .elem(e)
                .iter()
                .map(|&n| mesh.nodes[n as usize])
                .collect();
            // values computed on this element, and which of them are fixed
            let mut val = vec![0.0; d.len()];
            let mut fixed = vec![false; d.len()];
            if fe.is_nodal() {
                let edges = if t.dim() == 3 {
                    t.side_type().n_nodes().min(d.len())
                } else {
                    0
                };
                for i in 0..d.len() {
                    // vertices, and edge nodes of three-dimensional elements
                    let mid = t.node_ref(i).iter().take(3).filter(|c| **c == 0.0).count();
                    let edge = edges > 0
                        && d.len() > t.n_vertices()
                        && (t.linear() == mrs_mesh::ElemType::Tet4 || mid == 1);
                    if i < t.n_vertices() || edge {
                        val[i] = ic.obj.value_at(&ctx, &coords[i], At::Node(mesh.elem(e)[i]));
                        fixed[i] = true;
                    }
                }
            }
            let order = fe.default_quadrature_order();
            let (tabs, basis) = tables.entry(t).or_insert_with(|| {
                let mut tabs: Vec<Table> =
                    (0..t.n_sides()).map(|s| Table::side(t, s, order)).collect();
                tabs.push(Table::volume(t, order));
                let basis: Vec<_> = tabs.iter().map(|t| t.basis(fe)).collect();
                (tabs, basis)
            });
            for (k, (tab, phi)) in tabs.iter().zip(basis.iter()).enumerate() {
                let interior = k == t.n_sides();
                if fixed.iter().all(|&f| f) {
                    break;
                }
                if !interior && (!fe.is_nodal() || t.dim() == 1) {
                    continue;
                }
                let free: Vec<usize> = (0..d.len())
                    .filter(|&i| !fixed[i] && (interior || t.side_nodes(k).contains(&(i as u8))))
                    .collect();
                if free.is_empty() {
                    continue;
                }
                if !tab.reinit(&coords, &mut g) {
                    return Err(Error::solve(format!("element {e} is inverted")));
                }
                // mass matrix of the free functions against the defect of the fixed ones
                let (n, m) = (d.len(), free.len());
                let (mut a, mut b) = (vec![0.0; m * m], vec![0.0; m]);
                for q in 0..tab.n_qp() {
                    let p = &phi[q * n..(q + 1) * n];
                    let known: f64 = (0..n).filter(|&i| fixed[i]).map(|i| val[i] * p[i].0).sum();
                    let r = ic.obj.value_at(&ctx, &g.xyz[q], At::Elem(e as u32)) - known;
                    for (i, &fi) in free.iter().enumerate() {
                        b[i] += g.jxw[q] * r * p[fi].0;
                        for (j, &fj) in free.iter().enumerate() {
                            a[i * m + j] += g.jxw[q] * p[fi].0 * p[fj].0;
                        }
                    }
                }
                spd_solve(&mut a, &mut b);
                for (&i, v) in free.iter().zip(b) {
                    val[i] = v;
                    fixed[i] = true;
                }
            }
            for (i, (&d, &val)) in d.iter().zip(&val).enumerate() {
                if !fe.is_nodal()
                    || owner[mesh.elem(e)[i] as usize] == mesh.subdomain[e]
                    || ic.blocks.contains(&owner[mesh.elem(e)[i] as usize])
                {
                    x[d as usize] = val;
                }
            }
        }
        Ok(())
    }
}

/// Solves a small symmetric positive definite system in place by elimination.
fn spd_solve(a: &mut [f64], b: &mut [f64]) {
    let n = b.len();
    for k in 0..n {
        for i in k + 1..n {
            let f = a[i * n + k] / a[k * n + k];
            for j in k..n {
                a[i * n + j] -= f * a[k * n + j];
            }
            b[i] -= f * b[k];
        }
    }
    for k in (0..n).rev() {
        for j in k + 1..n {
            b[k] -= a[k * n + j] * b[j];
        }
        b[k] /= a[k * n + k];
    }
}

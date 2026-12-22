// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Automatic scaling of the variables (`NonlinearSystemBase::computeScaling`): the largest
//! entry that the kernels give to the rows of a variable becomes one.

use crate::solve::System;
use crate::{Exec, Problem};
use mrs_assembly::Volumes;
use mrs_core::{Result, short};
use std::ops::Range;

/// What `[Executioner]` asks of the scaling, with positions of variables.
#[derive(Clone, Debug, Default)]
pub struct Scaling {
    /// Variables that share a factor. Variables in no group keep theirs.
    pub groups: Vec<Vec<usize>>,
    /// Weight of the residual against the Jacobian, from 0 to 1.
    pub residual: f64,
    /// Sums the rows of the Jacobian instead of taking its diagonal.
    pub rows: bool,
    /// Computes the factors for the first solve only.
    pub once: bool,
    /// Names and components of the variables whose factors are printed.
    pub shown: Vec<(String, Range<usize>)>,
    pub done: bool,
}

impl Problem {
    /// The factor of every row for the present factors of the variables; empty if all are one.
    pub(crate) fn row_factors(asm: &mrs_assembly::Assembler, factors: &[f64]) -> Vec<f64> {
        if factors.iter().all(|&f| f == 1.0) {
            return Vec::new();
        }
        let dofs = asm.dofs();
        let mut rows = vec![1.0; dofs.n_dofs];
        for (i, (v, &f)) in dofs.vars.iter().zip(factors).enumerate() {
            if v.fe.is_scalar()
                && let Some(d) = dofs.node_dof(i, 0)
            {
                rows[d] = f;
            }
            for d in dofs.var_dofs(asm.mesh(), i) {
                rows[d as usize] = f;
            }
        }
        rows
    }

    /// Computes the factors for the present solution.
    pub(crate) fn scale_automatically(&mut self, sys: &System) -> Result<()> {
        let Some(mut s) = self.scaling.take() else {
            return Ok(());
        };
        if !(s.once && s.done) {
            self.say("\nPerforming automatic scaling calculation\n");
            let done = self.factors_for(sys, &s);
            s.done = true;
            if done.is_ok() && !s.shown.is_empty() {
                let mut text = "Automatic scaling factors:\n".to_string();
                for (name, of) in &s.shown {
                    let of: String = (self.factors[of.clone()].iter())
                        .map(|&f| format!(" {}", short(f)))
                        .collect();
                    text += &format!("  {name}:{of}\n");
                }
                self.say(text + "\n");
            }
            self.scaling = Some(s);
            return done;
        }
        self.scaling = Some(s);
        Ok(())
    }

    fn factors_for(&mut self, sys: &System, s: &Scaling) -> Result<()> {
        const TOLERANCE: f64 = 1e-6;
        let (by_matrix, by_residual) = (s.residual < 1.0 - TOLERANCE, s.residual > TOLERANCE);
        self.update_dot(sys);
        self.execute(Exec::LINEAR)?;
        if by_matrix {
            self.execute(Exec::NONLINEAR)?;
        }
        self.move_points()?;
        self.update_aux_dot(sys);
        let weights = [sys.weight, sys.matrix_weight.unwrap_or(sys.weight)];
        let Volumes { mut r, mut j } =
            (self.asm).volumes(&self.physics, &self.fields.state(), weights, s.rows)?;
        for &(d, m) in &self.lumped {
            r[d] += m * self.fields.u_dot[d];
            j[d] += m * self.fields.dudot;
        }
        if let Some(old) = &sys.fixed {
            r.iter_mut().zip(old).for_each(|(r, o)| *r += o);
        }
        self.scale_rows(&mut r, None);
        self.scale_rows(&mut j, None);
        for group in &s.groups {
            let largest = |of: &[f64]| {
                let dofs = self.asm.dofs();
                let rows = group.iter().flat_map(|&v| {
                    let scalar = dofs.vars[v].fe.is_scalar();
                    let one = scalar.then(|| dofs.node_dof(v, 0)).flatten();
                    let all = dofs.var_dofs(self.asm.mesh(), v);
                    all.into_iter().map(|d| d as usize).chain(one)
                });
                rows.fold(0.0f64, |m, d| m.max(of[d].abs()))
            };
            let a = if by_matrix { largest(&j) } else { 0.0 };
            let b = if by_residual { largest(&r) } else { 0.0 };
            let by = match (a == 0.0, b == 0.0) {
                (true, true) => 1.0,
                (false, true) => a,
                (true, false) => b,
                _ => (s.residual * b.ln() + (1.0 - s.residual) * a.ln()).exp(),
            };
            group.iter().for_each(|&v| self.factors[v] /= by);
        }
        self.row_scale = Self::row_factors(&self.asm, &self.factors);
        Ok(())
    }
}

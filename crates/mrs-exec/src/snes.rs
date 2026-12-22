// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! The nonlinear solve by PETSc, with the options, tolerances, numbering and coupling of MOOSE,
//! so that iteration counts can be compared.

use crate::solve::{Coupling, PetscOptions, System};
use crate::{Exec, MassSolve, Problem};
use mrs_core::{Error, Result};
use mrs_io::csv::scientific;
use mrs_linalg::Csr;
use mrs_linalg::petsc::{Iterate, Nonlinear, Settings, Verdict, solve, solve_linear};

/// The system in the numbering of libMesh.
struct Ordered<'a> {
    problem: &'a mut Problem,
    sys: &'a System,
    /// Our number of each unknown, and the residual in our numbering.
    from: Vec<u32>,
    r: Vec<f64>,
    /// Our matrix, and the position in it of each entry of the matrix for PETSc.
    jac: Csr,
    entries: Vec<usize>,
    /// Objects run before each Jacobian.
    before_jacobian: bool,
    first: f64,
}

impl Ordered<'_> {
    fn set(&mut self, x: &[f64]) {
        for (&d, &x) in self.from.iter().zip(x) {
            self.problem.fields.u[d as usize] = x;
        }
    }
}

impl Nonlinear for Ordered<'_> {
    fn residual(&mut self, x: &[f64], r: &mut [f64]) -> Result<()> {
        self.set(x);
        self.problem.evaluate(self.sys, &mut self.r, None)?;
        (r.iter_mut().zip(&self.from)).for_each(|(r, &d)| *r = self.r[d as usize]);
        Ok(())
    }

    fn jacobian(&mut self, x: &[f64], j: &mut Csr) -> Result<()> {
        self.set(x);
        if self.before_jacobian {
            self.problem.execute(Exec::NONLINEAR)?;
        }
        let mut sys = System::new(self.sys.dot);
        sys.weight = self.sys.matrix_weight.unwrap_or(self.sys.weight);
        (self.problem).evaluate(&sys, &mut self.r, Some(&mut self.jac))?;
        (j.val.iter_mut().zip(&self.entries)).for_each(|(v, &k)| *v = self.jac.val[k]);
        Ok(())
    }

    /// The test of `DefaultNonlinearConvergence`.
    fn judge(&mut self, i: Iterate) -> Result<Verdict> {
        let p = &*self.problem;
        let o = &p.options;
        if i.iteration == 0 {
            self.first = i.residual;
        }
        let r = i.residual;
        if p.fail_step {
            return Ok(Verdict::Diverged);
        }
        if i.iteration == 0 && o.force_iteration {
            return Ok(Verdict::Iterating);
        }
        if r.is_nan() {
            p.say("Failed to converge, residual norm is NaN");
            return Ok(Verdict::Diverged);
        }
        if r < o.nl_abs_tol || r <= self.first * o.nl_rel_tol {
            return Ok(Verdict::Converged);
        }
        if i.evaluations >= o.nl_max_funcs {
            p.say("Exceeded maximum number of residual evaluations");
            return Ok(Verdict::Diverged);
        }
        if i.step < o.nl_rel_step_tol * i.x {
            p.say("Converged due to small update length");
            return Ok(Verdict::Converged);
        }
        if o.nl_div_tol > 0.0 && r > self.first * o.nl_div_tol
            || o.nl_abs_div_tol > 0.0 && r > o.nl_abs_div_tol
        {
            p.say("Diverged: the residual exceeds the divergence tolerance");
            return Ok(Verdict::Diverged);
        }
        Ok(Verdict::Iterating)
    }

    fn updated(&mut self, x: &[f64], step: &[f64], new: &mut [f64]) -> bool {
        if self.problem.dampers.is_empty() {
            return false;
        }
        let ours = |v: &[f64]| {
            let mut to = vec![0.0; v.len()];
            (self.from.iter().zip(v)).for_each(|(&d, &v)| to[d as usize] = v);
            to
        };
        let (full, taken) = (ours(new), ours(step));
        let part = self.problem.damping(&full, &taken);
        if part < 1.0 {
            let to = new.iter_mut().zip(x).zip(step);
            to.for_each(|((n, x), s)| *n = x - part * s);
        }
        part < 1.0
    }

    fn nonlinear(&mut self, iteration: usize, norm: f64) {
        let p = &mut *self.problem;
        p.nonlinear_its = iteration;
        p.history.push(norm);
        p.residual.clone_from(&self.r);
        if !p.options.linear_problem && p.shows(Exec::NONLINEAR) {
            p.say(format_args!(
                "{iteration:2} Nonlinear |R| = {}",
                scientific(norm)
            ));
        }
    }

    fn linear(&mut self, iteration: usize, norm: f64) {
        let p = &*self.problem;
        if p.shows(Exec::LINEAR) {
            p.say(format_args!(
                "{iteration:7} Linear |R| = {}",
                scientific(norm)
            ));
        }
    }
}

impl Problem {
    fn settings<'a>(&self, o: &'a PetscOptions) -> Settings<'a> {
        Settings {
            options: &o.options,
            linear_tolerance: self.options.l_tol,
            linear_absolute_tolerance: self.options.l_abs_tol,
            linear_iterations: self.options.l_max_its,
            iterations: self.options.nl_max_its,
            evaluations: self.options.nl_max_funcs,
            side: o.side,
            norm: o.norm,
        }
    }

    /// Solves for the update of an explicit method, starting from the one before.
    pub(crate) fn mass_solve_petsc(
        &mut self,
        a: &Csr,
        o: &PetscOptions,
        how: MassSolve,
        b: &mut [f64],
    ) -> Result<()> {
        let n = b.len();
        let to = self.asm.dofs().upstream_order(self.asm.mesh());
        let mut from = vec![0; n];
        (to.iter().enumerate()).for_each(|(d, &k)| from[k as usize] = d as u32);
        let (mut m, entries) = self.ordered(a, &from, &to, &o.coupling);
        (m.val.iter_mut().zip(&entries)).for_each(|(v, &k)| *v = a.val[k]);
        let lumped = (how == MassSolve::LumpPreconditioned).then(|| {
            let mut sums = vec![0.0; n];
            m.mul(&vec![1.0; n], &mut sums);
            sums
        });
        let right: Vec<f64> = from.iter().map(|&d| b[d as usize]).collect();
        self.update.resize(n, 0.0);
        let mut x: Vec<f64> = from.iter().map(|&d| self.update[d as usize]).collect();
        let done = solve_linear(&m, lumped.as_deref(), &right, &mut x, &self.settings(o))?;
        self.linear_its += done.0;
        if !done.1 {
            return Err(Error::solve("the linear solver of PETSc did not converge"));
        }
        for (&d, &x) in from.iter().zip(&x) {
            b[d as usize] = x;
        }
        self.update.copy_from_slice(b);
        Ok(())
    }

    /// [`Problem::newton`] by PETSc.
    pub(crate) fn newton_petsc(&mut self, sys: &System, o: &PetscOptions) -> Result<bool> {
        self.preset();
        self.scale_automatically(sys)?;
        let jac = self.matrix()?;
        let to = self.asm.dofs().upstream_order(self.asm.mesh());
        let n = to.len();
        let mut from = vec![0; n];
        for (d, &k) in to.iter().enumerate() {
            from[k as usize] = d as u32;
        }
        let (pattern, entries) = self.ordered(&jac, &from, &to, &o.coupling);
        let mut x: Vec<f64> = from.iter().map(|&d| self.fields.u[d as usize]).collect();
        let settings = self.settings(o);
        let before_jacobian = self.aux.iter().any(|a| a.on.has(Exec::NONLINEAR))
            || self.pps.iter().any(|p| p.on.has(Exec::NONLINEAR));
        let mut problem = Ordered {
            problem: self,
            sys,
            from,
            r: vec![0.0; n],
            jac,
            entries,
            before_jacobian,
            first: 0.0,
        };
        let done = solve(&mut problem, pattern, &mut x, &settings)?;
        problem.set(&x);
        self.update_dot(sys);
        self.nonlinear_its = done.iterations;
        self.linear_its = done.linear_iterations;
        Ok(done.converged)
    }

    /// The pattern of `a` in another numbering without the entries that MOOSE does not
    /// assemble, and the position in `a` of each of its entries.
    fn ordered(&self, a: &Csr, from: &[u32], to: &[u32], coupling: &Coupling) -> (Csr, Vec<usize>) {
        let dofs = self.asm.dofs();
        let mut var = vec![0; to.len()];
        for v in 0..dofs.vars.len() {
            for d in dofs.var_dofs(self.asm.mesh(), v) {
                var[d as usize] = v;
            }
        }
        let count = dofs.vars.len();
        let mut couples = vec![*coupling == Coupling::Full; count * count];
        (0..count).for_each(|v| couples[v * count + v] = true);
        if let Coupling::Pairs(pairs) = coupling {
            for (row, col) in pairs {
                if let (Some(r), Some(c)) = (dofs.var(row), dofs.var(col)) {
                    couples[r * count + c] = true;
                }
            }
        }
        let (mut ptr, mut col, mut entries) = (vec![0], Vec::new(), Vec::new());
        for &d in from {
            let d = d as usize;
            let mut row: Vec<(u32, usize)> = (a.ptr[d]..a.ptr[d + 1])
                .filter(|&k| couples[var[d] * count + var[a.col[k] as usize]])
                .map(|k| (to[a.col[k] as usize], k))
                .collect();
            row.sort_unstable();
            for (c, k) in row {
                col.push(c);
                entries.push(k);
            }
            ptr.push(col.len());
        }
        (Csr::from_pattern(ptr, col), entries)
    }
}

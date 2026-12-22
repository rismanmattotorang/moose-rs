// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Newton's method with an exact Jacobian and a backtracking line search.

use crate::{Exec, Problem};
use mrs_assembly::Parts;
use mrs_core::{Error, Result};
use mrs_linalg::{Csr, Ilu0, Lu, gmres, norm};

/// Linear solver selection.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Linear {
    /// Direct for small systems, else GMRES with ILU(0), with a factorisation as the fallback.
    #[default]
    Auto,
    Direct,
    Gmres,
}

/// Comparison of the Jacobian with finite differences.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum JacobianTest {
    #[default]
    Off,
    /// At every nonlinear iteration of a normal solve.
    Solve,
    /// Once per solve, without solving.
    Only,
}

/// Tolerances, named after the executioner parameters of MOOSE.
#[derive(Clone, Debug)]
pub struct SolverOptions {
    pub nl_rel_tol: f64,
    pub nl_abs_tol: f64,
    pub nl_max_its: usize,
    pub nl_max_funcs: usize,
    /// Converged when the update is shorter than this fraction of the solution.
    pub nl_rel_step_tol: f64,
    /// Diverged when the residual exceeds this multiple of the first one, or this value.
    pub nl_div_tol: f64,
    pub nl_abs_div_tol: f64,
    pub l_tol: f64,
    pub l_max_its: usize,
    pub line_search: bool,
    pub linear: Linear,
    /// `solve_type = LINEAR`: one linear solve without convergence check.
    pub linear_problem: bool,
    pub jacobian_test: JacobianTest,
    /// Takes at least one iteration (`-snes_force_iteration`).
    pub force_iteration: bool,
    /// False for `Problem/solve = false`.
    pub solve: bool,
}
impl Default for SolverOptions {
    fn default() -> Self {
        Self {
            nl_rel_tol: 1e-8,
            nl_abs_tol: 1e-50,
            nl_max_its: 50,
            nl_max_funcs: 10000,
            nl_rel_step_tol: 0.0,
            nl_div_tol: 1e10,
            nl_abs_div_tol: 1e50,
            l_tol: 1e-5,
            l_max_its: 10000,
            line_search: true,
            linear: Linear::Auto,
            linear_problem: false,
            jacobian_test: JacobianTest::Off,
            force_iteration: false,
            solve: true,
        }
    }
}

/// Estimated operations below which a factorisation is at least as quick as GMRES.
const DIRECT_BELOW: f64 = 2e7;
/// Estimated operations above which a factorisation is not attempted.
const DIRECT_LIMIT: f64 = 3e10;
/// Relative accuracy asked of GMRES. Tighter than MOOSE's default so that the linear solver
/// does not show in comparisons with reference results.
const KRYLOV_TOL: f64 = 1e-9;

/// The implicit system of one time step.
pub(crate) struct System {
    /// Weights of `u`, `u_old` and `u_older` in the time derivative.
    pub dot: [f64; 3],
    /// Static residual of the previous step (Crank-Nicolson).
    pub old_residual: Option<Vec<f64>>,
}

impl Problem {
    /// Updates the time derivative for the current solution.
    pub(crate) fn update_dot(&mut self, sys: &System) {
        let f = &mut self.fields;
        let [a, b, c] = sys.dot;
        f.dudot = a;
        for i in 0..f.u.len() {
            f.u_dot[i] = a * f.u[i] + b * f.u_old[i] + c * f.u_older[i];
        }
    }

    /// Updates the time derivative of the auxiliary variables.
    pub(crate) fn update_aux_dot(&mut self, sys: &System) {
        let f = &mut self.fields;
        let [a, b, c] = sys.dot;
        for i in 0..f.aux.len() {
            f.aux_dot[i] = a * f.aux[i] + b * f.aux_old[i] + c * f.aux_older[i];
        }
    }

    /// Residual at the current solution, and the Jacobian when `j` is given.
    pub(crate) fn evaluate(
        &mut self,
        sys: &System,
        r: &mut [f64],
        j: Option<&mut Csr>,
    ) -> Result<()> {
        self.update_dot(sys);
        self.execute(Exec::LINEAR)?;
        self.update_aux_dot(sys);
        let st = self.fields.state();
        let old = |r: &mut [f64]| {
            if let Some(o) = &sys.old_residual {
                r.iter_mut().zip(o).for_each(|(r, o)| *r += o);
            }
        };
        match j {
            Some(j) => {
                self.asm.jacobian(&self.physics, &st, Parts::ALL, r, j)?;
                old(r);
                self.asm.nodal_bcs(&self.physics, &st, r, Some(j));
            }
            None => {
                self.asm.residual(&self.physics, &st, Parts::ALL, r)?;
                old(r);
                self.asm.nodal_bcs(&self.physics, &st, r, None);
            }
        }
        Ok(())
    }

    /// Solves for the current time. `Ok(false)` means that the iteration did not converge.
    pub(crate) fn newton(&mut self, sys: &System) -> Result<bool> {
        let n = self.fields.u.len();
        self.nonlinear_its = 0;
        self.linear_its = 0;
        self.history.clear();
        if !self.options.solve || n == 0 {
            return Ok(true);
        }
        let opt = self.options.clone();
        let mut u = std::mem::take(&mut self.fields.u);
        self.asm.preset(&self.physics, &self.fields.ctx(), &mut u);
        self.fields.u = u;
        let mut jac = self.asm.matrix();
        let (mut r, mut trial) = (vec![0.0; n], vec![0.0; n]);
        self.evaluate(sys, &mut r, Some(&mut jac))?;
        let r0 = norm(&r);
        let mut rnorm = r0;
        let perm = jac.rcm();
        let nonlinear = self.aux.iter().any(|a| a.on.has(Exec::NONLINEAR))
            || self.pps.iter().any(|p| p.on.has(Exec::NONLINEAR));
        // residual evaluations, and the length of the last update
        let (mut evaluations, mut step) = (1, f64::INFINITY);
        loop {
            let it = self.nonlinear_its;
            self.history.push(rnorm);
            if !opt.linear_problem {
                self.say(format_args!("{it:2} Nonlinear |R| = {rnorm:.6e}"));
            }
            if opt.jacobian_test != JacobianTest::Off {
                self.test_jacobian(sys, &jac)?;
                if opt.jacobian_test == JacobianTest::Only {
                    return Ok(true);
                }
            }
            if !rnorm.is_finite() {
                self.say("Failed to converge, residual norm is NaN");
                return Ok(false);
            }
            let forced = opt.force_iteration && it == 0;
            if (rnorm <= opt.nl_abs_tol || rnorm <= opt.nl_rel_tol * r0) && !forced || rnorm == 0.0
            {
                return Ok(true);
            }
            if evaluations >= opt.nl_max_funcs {
                self.say("Exceeded maximum number of residual evaluations");
                return Ok(false);
            }
            if step < opt.nl_rel_step_tol * norm(&self.fields.u) {
                self.say("Converged due to small update length");
                return Ok(true);
            }
            if opt.nl_div_tol > 0.0 && rnorm > r0 * opt.nl_div_tol
                || opt.nl_abs_div_tol > 0.0 && rnorm > opt.nl_abs_div_tol
            {
                self.say("Diverged: the residual exceeds the divergence tolerance");
                return Ok(false);
            }
            if it >= opt.nl_max_its {
                return Ok(false);
            }
            if nonlinear {
                // upstream runs these objects before each Jacobian, after its residual
                self.execute(Exec::NONLINEAR)?;
                self.evaluate(sys, &mut trial, Some(&mut jac))?;
            }
            let mut dx = r.clone();
            if let Err(e) = self.linear_solve(&jac, &perm, &mut dx) {
                self.say(format_args!("Linear solve failed: {e}"));
                return Ok(false);
            }
            let start = self.fields.u.clone();
            let mut lambda = 1.0;
            let mut trial_norm;
            loop {
                for i in 0..n {
                    self.fields.u[i] = start[i] - lambda * dx[i];
                }
                self.evaluate(sys, &mut trial, None)?;
                evaluations += 1;
                trial_norm = norm(&trial);
                let enough = trial_norm <= (1.0 - 1e-4 * lambda) * rnorm;
                if enough || !opt.line_search || opt.linear_problem || lambda < 1e-3 {
                    break;
                }
                lambda *= 0.5;
            }
            if opt.line_search && !opt.linear_problem && !(trial_norm < rnorm) {
                // No descent: the full step is accepted when the update is at round-off level,
                // because then the residual cannot be reduced further in this arithmetic.
                let umax = start.iter().fold(0.0f64, |m, x| m.max(x.abs()));
                let dmax = dx.iter().fold(0.0f64, |m, x| m.max(x.abs()));
                self.fields.u.copy_from_slice(&start);
                if dmax <= 1e-12 * umax {
                    self.update_dot(sys);
                    self.say("Converged: the update is at round-off level");
                    return Ok(true);
                }
                (0..n).for_each(|i| self.fields.u[i] -= dx[i]);
            }
            step = (self.fields.u.iter().zip(&start))
                .map(|(a, b)| (a - b).powi(2))
                .sum::<f64>()
                .sqrt();
            self.nonlinear_its += 1;
            self.evaluate(sys, &mut r, Some(&mut jac))?;
            rnorm = norm(&r);
            if opt.linear_problem {
                self.history.push(rnorm);
                return Ok(rnorm.is_finite());
            }
        }
    }

    /// Replaces `b` by the solution of `a x = b`.
    fn linear_solve(&mut self, a: &Csr, perm: &[u32], b: &mut [f64]) -> Result<()> {
        let cost = a.profile_cost(perm);
        let (iterate, direct) = match self.options.linear {
            Linear::Direct => (false, true),
            Linear::Gmres => (true, false),
            Linear::Auto => (cost > DIRECT_BELOW, cost <= DIRECT_LIMIT),
        };
        let mut failure = Error::solve("no linear solver was tried");
        if iterate {
            // where a factorisation can take over, GMRES has to be quick
            let most = self
                .options
                .l_max_its
                .min(if direct { 200 } else { usize::MAX });
            match self.krylov(a, b, most) {
                Ok(()) => return Ok(()),
                Err(e) => failure = e,
            }
            if direct {
                self.say(format_args!("{}; factorising instead", failure.message));
            }
        }
        if !direct {
            return Err(failure);
        }
        Lu::new(a, perm)?.solve(b);
        self.linear_its += 1;
        if b.iter().all(|x| x.is_finite()) {
            Ok(())
        } else {
            Err(Error::solve("the linear solution is not finite"))
        }
    }

    /// GMRES with ILU(0). `b` is replaced only on success.
    fn krylov(&mut self, a: &Csr, b: &mut [f64], most: usize) -> Result<()> {
        let ilu = Ilu0::new(a)?;
        let mut x = vec![0.0; b.len()];
        let tol = KRYLOV_TOL.min(self.options.l_tol);
        let s = gmres(a, b, &mut x, tol, 0.0, most, 100, |r, z| ilu.apply(r, z));
        self.linear_its += s.iterations;
        if !s.converged {
            return Err(Error::solve(format!(
                "GMRES stopped after {} iterations with residual {:e}",
                s.iterations, s.residual
            )));
        }
        b.copy_from_slice(&x);
        Ok(())
    }

    /// Prints the difference between the assembled Jacobian and central differences, in the
    /// form PETSc uses for `-snes_test_jacobian`.
    fn test_jacobian(&mut self, sys: &System, jac: &Csr) -> Result<()> {
        let n = self.fields.u.len();
        if n > 5000 {
            return Err(Error::input(format!(
                "-snes_test_jacobian needs a small problem; this one has {n} unknowns"
            )));
        }
        let (mut a, mut b) = (vec![0.0; n], vec![0.0; n]);
        let mut diff2 = 0.0;
        for c in 0..n {
            let x = self.fields.u[c];
            let h = 1e-6 * x.abs().max(1.0);
            self.fields.u[c] = x + h;
            let up = self.fields.u[c];
            self.evaluate(sys, &mut a, None)?;
            self.fields.u[c] = x - h;
            let down = self.fields.u[c];
            self.evaluate(sys, &mut b, None)?;
            self.fields.u[c] = x;
            for i in 0..n {
                let fd = (a[i] - b[i]) / (up - down);
                diff2 += (jac.get(i, c) - fd).powi(2);
            }
        }
        self.evaluate(sys, &mut a, None)?;
        let (d, j) = (diff2.sqrt(), jac.frobenius());
        println!("  ---------- Testing Jacobian -------------");
        println!(
            "  ||J - Jfd||_F/||J||_F = {:e}, ||J - Jfd||_F = {d:e}",
            d / j
        );
        Ok(())
    }
}

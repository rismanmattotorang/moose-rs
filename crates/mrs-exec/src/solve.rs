// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Newton's method with an exact Jacobian and a backtracking line search.

use crate::convergence::{Iterate, Tolerances, Verdict};
use crate::{Exec, Problem};
use mrs_assembly::{Parts, Pick, State};
use mrs_core::{Error, ErrorKind, Result};
use mrs_io::csv::scientific;
use mrs_linalg::{Csr, Ilu0, Lu, gmres, gmres_with, norm};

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

/// Which variables have derivatives with respect to which others in the matrix.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Coupling {
    Full,
    /// Each variable with itself, and these pairs of row and column.
    Pairs(Vec<(String, String)>),
}

/// What only a solve by PETSc uses.
#[derive(Clone, Debug)]
pub struct PetscOptions {
    /// Names with their dash, and values. Later ones replace earlier ones.
    pub options: Vec<(String, Option<String>)>,
    pub coupling: Coupling,
    /// `PCSide`, if not left to PETSc.
    pub side: Option<i32>,
    /// `KSPNormType`
    pub norm: i32,
}

/// Tolerances, named after the executioner parameters of MOOSE.
#[derive(Clone, Debug)]
pub struct SolverOptions {
    pub nl: Tolerances,
    /// The first residual is the one before boundary conditions and constraints change the
    /// solution (`use_pre_SMO_residual`).
    pub before: bool,
    /// Tolerances set by options of PETSc, which the default criterion does not use.
    pub snes: Vec<(String, f64)>,
    pub l_tol: f64,
    pub l_max_its: usize,
    pub l_abs_tol: f64,
    pub line_search: bool,
    pub linear: Linear,
    /// Solves by PETSc, if the program was built with it.
    pub petsc: Option<PetscOptions>,
    /// `solve_type = LINEAR`: one linear solve without convergence check.
    pub linear_problem: bool,
    pub jacobian_test: JacobianTest,
    /// Says why a linear solve ended (`-ksp_converged_reason`).
    pub linear_reason: bool,
    /// The same for the nonlinear solve (`-snes_converged_reason`).
    pub nonlinear_reason: bool,
    /// Writes the first assembled system to this file, for comparison with MOOSE.
    pub dump_system: Option<std::path::PathBuf>,
    /// The Jacobian lumps the mass terms that ask for it. False where MOOSE applies the exact
    /// Jacobian without a matrix.
    pub lump: bool,
    /// For measurements: assembles residual and Jacobian this many times instead of solving.
    pub repeat_assembly: usize,
    /// False for `Problem/solve = false`.
    pub solve: bool,
    /// Tag of the matrix that takes the place of the Jacobian; 0 for itself.
    pub matrix: u8,
    /// Leaves the residual zero, as a `TagTestProblem` may do.
    pub no_residual: bool,
    /// Element matrices after which a residual is infinite (`NanAtCountKernel`).
    pub infinite_after: Option<usize>,
    /// Time steps whose next solve counts as failed (`FailingProblem`), the last one first.
    pub fail_steps: Vec<usize>,
}
impl Default for SolverOptions {
    fn default() -> Self {
        Self {
            nl: Tolerances::default(),
            before: false,
            snes: Vec::new(),
            l_tol: 1e-5,
            l_max_its: 10000,
            l_abs_tol: 1e-50,
            line_search: true,
            linear: Linear::Auto,
            petsc: None,
            linear_problem: false,
            jacobian_test: JacobianTest::Off,
            linear_reason: false,
            nonlinear_reason: false,
            dump_system: None,
            lump: false,
            repeat_assembly: 0,
            solve: true,
            matrix: 0,
            no_residual: false,
            infinite_after: None,
            fail_steps: Vec::new(),
        }
    }
}

/// Estimated operations below which a factorisation is at least as quick as GMRES.
const DIRECT_BELOW: f64 = 2e7;
/// Estimated operations above which a factorisation is not attempted.
const DIRECT_LIMIT: f64 = 3e10;
/// Relative accuracy asked of GMRES. Tighter than MOOSE's default so that the linear solver
/// does not show in comparisons with reference results.
const KRYLOV_TOL: f64 = 1e-12;

/// Most unknowns for which the derivatives across gaps are written out.
const ACROSS_DUMPED: usize = 5000;
/// The same where part of the matrix acts through differences.
const ACROSS_TOL: f64 = 1e-9;

/// The implicit system of one time step.
pub(crate) struct System {
    /// Weights of `u`, `u_old` and `u_older` in the time derivative.
    pub dot: [f64; 3],
    /// Contribution that does not depend on the present solution: residuals of earlier steps
    /// or stages.
    pub fixed: Option<Vec<f64>>,
    /// Factor of the terms without a time derivative.
    pub weight: f64,
    /// The same in the matrix that MOOSE assembles, which the solver of PETSc gets.
    #[cfg_attr(not(feature = "petsc"), allow(dead_code))]
    pub matrix_weight: Option<f64>,
}
impl System {
    pub fn new(dot: [f64; 3]) -> Self {
        Self {
            dot,
            fixed: None,
            weight: 1.0,
            matrix_weight: None,
        }
    }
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
        self.hangs[0].enforce(&mut self.fields.u);
        self.update_dot(sys);
        self.execute(Exec::LINEAR)?;
        self.move_points()?;
        self.update_aux_dot(sys);
        let st = self.fields.state();
        let lump = self.options.lump;
        let whole = sys.weight == 1.0 && !(self.moves_residuals() && st.dudot != 0.0);
        let old = |r: &mut [f64]| {
            if let Some(o) = &sys.fixed {
                r.iter_mut().zip(o).for_each(|(r, o)| *r += o);
            }
        };
        match j {
            Some(j) => {
                if whole {
                    let all = Parts { lump, ..Parts::ALL };
                    self.assemble(&st, all, r, j)?;
                    self.tie(r, Some(j), false)?;
                } else {
                    let (mut p, mut k) = (vec![0.0; r.len()], self.matrix()?);
                    self.assemble(&st, Parts::STATIC, &mut p, &mut k)?;
                    self.tie(&mut p, Some(&mut k), false)?;
                    let time = Parts {
                        lump,
                        ..Parts::TIME
                    };
                    self.assemble(&st, time, r, j)?;
                    let w = sys.weight;
                    r.iter_mut().zip(&p).for_each(|(r, p)| *r += w * p);
                    j.val.iter_mut().zip(&k.val).for_each(|(a, b)| *a += w * b);
                }
                old(r);
                self.add_lumped(r, Some(j), false);
                self.scale_rows(r, Some(j));
                self.hangs[0].residual(r, false);
                self.hangs[0].matrix(j, false)?;
                if self.separate() {
                    self.asm.nodal_bcs(&self.physics, &st, r, None);
                    let (ph, pick) = (&self.physics, Pick::Matrix(self.options.matrix));
                    let mut rows = vec![0.0; r.len()];
                    (self.asm).tagged_nodal_bcs(ph, &st, pick, &mut rows, Some(j));
                } else {
                    self.asm.nodal_bcs(&self.physics, &st, r, Some(j));
                }
            }
            None => {
                if whole {
                    self.asm.residual(&self.physics, &st, Parts::ALL, r)?;
                    self.tie(r, None, false)?;
                } else {
                    let mut p = vec![0.0; r.len()];
                    (self.asm).residual(&self.physics, &st, Parts::STATIC, &mut p)?;
                    self.tie(&mut p, None, false)?;
                    self.asm.residual(&self.physics, &st, Parts::TIME, r)?;
                    r.iter_mut().zip(&p).for_each(|(r, p)| *r += sys.weight * p);
                }
                old(r);
                self.add_lumped(r, None, false);
                self.scale_rows(r, None);
                self.hangs[0].residual(r, false);
                self.asm.nodal_bcs(&self.physics, &st, r, None);
            }
        }
        if self.options.no_residual {
            r.fill(0.0);
        }
        if self.options.infinite_after == Some(0) {
            self.options.infinite_after = None;
            r.fill(f64::INFINITY);
        }
        self.check_functions()
    }

    /// Counts the element matrices of one more Jacobian that a linear solve uses
    /// (`NanAtCountKernel`). True if the next residual is infinite.
    pub(crate) fn count_matrices(&mut self) -> bool {
        let n = self.asm.mesh().n_elems();
        let left = self.options.infinite_after.map(|l| l.checked_sub(n));
        self.options.infinite_after = left.flatten();
        self.options.infinite_after == Some(0)
    }

    /// The residual and the Jacobian do not consist of the same terms.
    fn separate(&self) -> bool {
        self.options.matrix != 0 || self.physics.uneven()
    }

    /// Residual and Jacobian of some terms.
    fn assemble(&self, st: &State, parts: Parts, r: &mut [f64], j: &mut Csr) -> Result<()> {
        if !self.separate() {
            return self.asm.jacobian(&self.physics, st, parts, r, j);
        }
        let pick = Pick::Matrix(self.options.matrix);
        let of = Parts { pick, ..parts };
        self.asm.jacobian(&self.physics, st, of, r, j)?;
        self.asm.residual(&self.physics, st, parts, r)
    }

    /// Adds the lumped time derivatives, or the absolute values of the summands.
    pub(crate) fn add_lumped(&self, r: &mut [f64], j: Option<&mut Csr>, abs: bool) {
        for &(d, m) in &self.lumped {
            let v = m * self.fields.u_dot[d];
            r[d] += if abs { v.abs() } else { v };
        }
        if let Some(j) = j {
            for &(d, m) in &self.lumped {
                if let Some(k) = j.find(d, d) {
                    let v = m * self.fields.dudot;
                    j.val[k] += if abs { v.abs() } else { v };
                }
            }
        }
    }

    /// Applies the scaling factors of the variables.
    pub(crate) fn scale_rows(&self, r: &mut [f64], j: Option<&mut Csr>) {
        if self.row_scale.is_empty() {
            return;
        }
        r.iter_mut().zip(&self.row_scale).for_each(|(r, s)| *r *= s);
        if let Some(j) = j {
            for (i, s) in self.row_scale.iter().enumerate() {
                j.val[j.ptr[i]..j.ptr[i + 1]]
                    .iter_mut()
                    .for_each(|v| *v *= s);
            }
        }
    }

    /// Sets the values that boundary conditions prescribe.
    pub(crate) fn preset(&mut self) {
        let mut u = self.fields.u.clone();
        (self.asm).preset(&self.physics, &self.fields.state(), &mut u);
        self.fields.u = u;
    }

    /// Solves for the current time. `Ok(false)` means that the iteration did not converge.
    pub(crate) fn newton(&mut self, sys: &System) -> Result<bool> {
        let done = match self.iterate(sys) {
            Err(e) if e.kind == ErrorKind::Step => {
                self.say(&e);
                false
            }
            done => done?,
        };
        if self.notes_tags() {
            self.note_vectors()?;
        }
        // PETSc writes this itself
        if self.options.nonlinear_reason && self.options.petsc.is_none() {
            let n = self.nonlinear_its;
            self.say(match done {
                true => format!("Nonlinear solve converged due to CONVERGED_USER iterations {n}"),
                false if n >= self.options.nl.max_its => {
                    format!(
                        "Nonlinear solve did not converge due to DIVERGED_MAX_IT iterations {n}"
                    )
                }
                false => {
                    format!("Nonlinear solve did not converge due to DIVERGED_USER iterations {n}")
                }
            });
        }
        Ok(done)
    }

    fn iterate(&mut self, sys: &System) -> Result<bool> {
        let n = self.fields.u.len();
        self.nonlinear_its = 0;
        self.linear_its = 0;
        self.history.clear();
        if !self.options.solve || n == 0 {
            return Ok(true);
        }
        let opt = self.options.clone();
        self.before = None;
        if opt.before && !opt.linear_problem {
            let mut r = vec![0.0; n];
            self.evaluate(sys, &mut r, None)?;
            let size = norm(&r);
            self.say(format_args!(
                " * Nonlinear |R| = {} (Before preset BCs, predictors, correctors, and constraints)",
                scientific(size)
            ));
            self.before = Some(size);
        }
        if let Some(o) = &opt.petsc {
            #[cfg(feature = "petsc")]
            return self.newton_petsc(sys, o);
            #[cfg(not(feature = "petsc"))]
            {
                let _ = o;
                return Err(Error::input("this program was built without PETSc"));
            }
        }
        self.preset();
        self.scale_automatically(sys)?;
        let mut jac = self.matrix()?;
        let (mut r, mut trial) = (vec![0.0; n], vec![0.0; n]);
        if opt.repeat_assembly > 0 {
            for _ in 0..opt.repeat_assembly {
                self.evaluate(sys, &mut trial, None)?;
                self.evaluate(sys, &mut r, Some(&mut jac))?;
            }
            return Ok(true);
        }
        self.evaluate(sys, &mut r, Some(&mut jac))?;
        if let Some(f) = self.options.dump_system.take() {
            self.dump(&f, &r, &jac)?;
        }
        let mut rnorm = norm(&r);
        let dofs = self.asm.dofs();
        let perm = jac.rcm(dofs.n_dofs - dofs.n_local);
        let nonlinear = self.scheduled(Exec::NONLINEAR);
        let across = self.physics.nonlocal || self.asm.couples_across(&self.physics);
        // residual evaluations, and the length of the last update
        let (mut evaluations, mut step) = (1, f64::INFINITY);
        loop {
            let it = self.nonlinear_its;
            self.history.push(rnorm);
            self.residual.clone_from(&r);
            if !opt.linear_problem && self.shows(Exec::NONLINEAR) {
                self.say(format_args!("{it:2} Nonlinear |R| = {}", scientific(rnorm)));
            }
            self.tell_watch(|| crate::Event::Nonlinear {
                iteration: it,
                norm: rnorm,
            });
            if opt.jacobian_test != JacobianTest::Off {
                self.test_jacobian(sys, &jac)?;
                if opt.jacobian_test == JacobianTest::Only {
                    return Ok(true);
                }
            }
            let verdict = match opt.linear_problem {
                true if self.fail_step => Verdict::Diverged,
                true if rnorm == 0.0 => Verdict::Converged,
                true => Verdict::Iterating,
                false => self.judge(&Iterate {
                    iteration: it,
                    x: norm(&self.fields.u),
                    step,
                    residual: rnorm,
                    evaluations,
                })?,
            };
            match verdict {
                Verdict::Converged => return Ok(true),
                Verdict::Diverged => return Ok(false),
                Verdict::Iterating if it >= opt.nl.max_its || !rnorm.is_finite() => {
                    return Ok(false);
                }
                Verdict::Iterating => {}
            }
            // this many iterations are done whatever the residual is
            let forced = self.nonlinear_criterion.is_some() || it < opt.nl.forced_its;
            if nonlinear {
                // upstream runs these objects before each Jacobian, after its residual
                self.execute(Exec::NONLINEAR)?;
                self.evaluate(sys, &mut trial, Some(&mut jac))?;
            }
            self.note_diagonals()?;
            if self.count_matrices() {
                self.options.infinite_after = None;
                self.say("Linear solve failed: the residual is infinite");
                return Ok(false);
            }
            let mut dx = r.clone();
            let solved = if across {
                self.solve_across(sys, &jac, &perm, &mut dx)
            } else {
                self.linear_solve(&jac, &perm, &mut dx)
            };
            if let Err(e) = solved {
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
                if dmax <= 1e-12 * umax && !forced {
                    self.update_dot(sys);
                    self.say("Converged: the update is at round-off level");
                    return Ok(true);
                }
                (0..n).for_each(|i| self.fields.u[i] -= dx[i]);
            }
            if !self.dampers.is_empty() {
                let full = std::mem::take(&mut self.fields.u);
                let taken: Vec<f64> = start.iter().zip(&full).map(|(a, b)| a - b).collect();
                let part = self.damping(&full, &taken);
                self.fields.u = full;
                if part < 1.0 {
                    let to = self.fields.u.iter_mut().zip(&start).zip(&taken);
                    to.for_each(|((u, a), d)| *u = a - part * d);
                }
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
                self.residual.clone_from(&r);
                return Ok(rnorm.is_finite());
            }
        }
    }

    /// The part of an update that the dampers leave, where the full one leads from `u + step`
    /// to `u`.
    pub(crate) fn damping(&mut self, u: &[f64], step: &[f64]) -> f64 {
        use mrs_objects::Damper;
        let (mesh, dofs) = (self.asm.mesh(), self.asm.dofs());
        let (mut least, mut failed) = (1.0f64, None);
        let mut dof = Vec::new();
        for d in &self.dampers {
            let mut check = |part: f64| {
                if part < d.least && failed.is_none() {
                    let part = mrs_io::csv::number(part, 6);
                    failed = Some(format!(
                        "From damper: '{}' damping below min_damping: {part} Cutting timestep.",
                        d.name
                    ));
                }
                least = least.min(part);
            };
            match d.obj {
                Damper::Constant(part) => check(part),
                Damper::Local { nodal: true, rule } => {
                    if dofs.vars[d.var].fe.is_nodal() {
                        for k in dofs.var_dofs(mesh, d.var) {
                            check(rule.at(u[k as usize], step[k as usize]));
                        }
                    }
                }
                Damper::Local { nodal: false, rule } => {
                    for e in 0..mesh.n_elems() {
                        dof.clear();
                        dofs.elem_dofs(mesh, d.var, e, &mut dof);
                        if dof.is_empty() {
                            continue;
                        }
                        let of = |x: &[f64], phi: &[(f64, [f64; 3])]| -> f64 {
                            dof.iter().zip(phi).map(|(&k, p)| x[k as usize] * p.0).sum()
                        };
                        let points = self.asm.shapes(d.var, e, None).chunks_exact(dof.len());
                        let parts = points.map(|phi| rule.at(of(u, phi), of(step, phi)));
                        check(parts.fold(1.0, f64::min));
                    }
                }
            }
        }
        if let Some(text) = failed {
            self.say(text);
            self.fail_step = true;
        }
        if least < 1.0 {
            let part = mrs_io::csv::number(least, 6);
            self.say(format_args!(" Damping factor: {part}"));
        }
        least
    }

    /// Writes residual and Jacobian in libMesh's numbering, one entry per line with the sum of
    /// the absolute values of its summands: `r row value scale` and `j row column value scale`.
    fn dump(&mut self, file: &std::path::Path, r: &[f64], jac: &Csr) -> Result<()> {
        use std::fmt::Write;
        let st = self.fields.state();
        let (mut sr, mut sj) = (vec![0.0; r.len()], self.matrix()?);
        self.asm.scales(&self.physics, &st, &mut sr, &mut sj)?;
        self.tie(&mut sr, Some(&mut sj), true)?;
        self.add_lumped(&mut sr, Some(&mut sj), true);
        self.scale_rows(&mut sr, Some(&mut sj));
        self.hangs[0].residual(&mut sr, true);
        self.hangs[0].matrix(&mut sj, true)?;
        // rows of nodal conditions hold a difference of field values
        let mut rows = vec![0.0; r.len()];
        let mut one = jac.clone();
        one.val.fill(f64::NAN);
        self.asm
            .nodal_bcs(&self.physics, &st, &mut rows, Some(&mut one));
        let to = self.asm.dofs().upstream_order(self.asm.mesh());
        let mut s = String::new();
        for i in 0..r.len() {
            let nodal = jac.ptr[i] < jac.ptr[i + 1] && !one.val[jac.ptr[i]].is_nan();
            let size = if nodal {
                self.fields.u[i].abs().max(1.0)
            } else {
                // the fields are themselves sums over the unknowns, so the products of matrix
                // and unknowns count as summands too
                let k = jac.ptr[i]..jac.ptr[i + 1];
                let products = k.map(|k| sj.val[k] * self.fields.u[jac.col[k] as usize].abs());
                sr[i] + products.sum::<f64>()
            };
            let _ = writeln!(s, "r {} {:e} {size:e}", to[i], r[i]);
            for k in jac.ptr[i]..jac.ptr[i + 1] {
                let size = if nodal { 1.0 } else { sj.val[k] };
                let c = to[jac.col[k] as usize];
                let _ = writeln!(s, "j {} {c} {:e} {size:e}", to[i], jac.val[k]);
            }
        }
        if self.asm.couples_across(&self.physics) && r.len() <= ACROSS_DUMPED {
            self.dump_across(&to, &mut s)?;
        }
        std::fs::write(file, s)
            .map_err(|e| Error::io(format!("cannot write '{}': {e}", file.display())))
    }

    /// Writes the derivatives across gaps, which the matrix lacks, as `c row column value`. They
    /// come from central differences, so they are less exact than the other entries.
    fn dump_across(&mut self, to: &[u32], s: &mut String) -> Result<()> {
        use std::fmt::Write;
        let n = to.len();
        let (base, aux) = (self.fields.u.clone(), self.fields.aux.clone());
        let mut mark = vec![f64::NAN; n];
        self.asm
            .nodal_bcs(&self.physics, &self.fields.state(), &mut mark, None);
        let mut factor = vec![1.0; n];
        self.scale_rows(&mut factor, None);
        let (mut up, mut down) = (vec![0.0; n], vec![0.0; n]);
        for c in 0..n {
            let h = 1e-4 * base[c].abs().max(1.0);
            self.fields.u[c] = base[c] + h;
            self.across(&base, &mut up)?;
            self.fields.u[c] = base[c] - h;
            self.across(&base, &mut down)?;
            self.fields.u[c] = base[c];
            for i in (0..n).filter(|&i| mark[i].is_nan() && up[i] != down[i]) {
                let v = factor[i] * (up[i] - down[i]) / (2.0 * h);
                let _ = writeln!(s, "c {} {} {v:e}", to[i], to[c]);
            }
        }
        self.fields.aux = aux;
        Ok(())
    }

    /// Replaces `b` by the solution of `a x = b` for the mass matrix `a` of an explicit method.
    pub(crate) fn mass_solve(
        &mut self,
        a: &Csr,
        perm: &[u32],
        how: crate::MassSolve,
        b: &mut [f64],
    ) -> Result<()> {
        #[cfg(feature = "petsc")]
        if let Some(o) = self.options.petsc.clone() {
            return self.mass_solve_petsc(a, &o, how, b);
        }
        let _ = how;
        self.linear_solve(a, perm, b)
    }

    /// Replaces `b` by the solution of `a x = b`.
    pub(crate) fn linear_solve(&mut self, a: &Csr, perm: &[u32], b: &mut [f64]) -> Result<()> {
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
        let right = self.shows(Exec::LINEAR).then(|| b.to_vec());
        match Lu::new(a, perm) {
            Ok(lu) => lu.solve_refined(a, b),
            // where MOOSE iterates, a singular system with a solution is no obstacle
            Err(e) if self.options.linear == Linear::Auto => {
                let (size, given) = (norm(b), b.to_vec());
                Lu::deficient(a, perm)?.solve_refined(a, b);
                let mut left = vec![0.0; b.len()];
                a.mul(b, &mut left);
                (left.iter_mut().zip(&given)).for_each(|(l, r)| *l -= r);
                if !(norm(&left) <= 1e-9 * size) {
                    return Err(e);
                }
            }
            Err(e) => return Err(e),
        }
        self.linear_its += 1;
        if let Some(right) = right {
            let mut left = vec![0.0; b.len()];
            a.mul(b, &mut left);
            (left.iter_mut().zip(&right)).for_each(|(l, r)| *l -= r);
            self.say_linear(&[norm(&right), norm(&left)]);
        }
        if b.iter().all(|x| x.is_finite()) {
            if self.options.linear_reason {
                self.say("  Linear solve converged due to CONVERGED_ITS iterations 1");
            }
            Ok(())
        } else {
            Err(Error::solve("the linear solution is not finite"))
        }
    }

    /// Replaces `b` by the solution of `(a + c) x = b`, where `c` are the derivatives of the
    /// residual with respect to what `a` lacks: values across gaps, and user objects that depend
    /// on all unknowns. Only the action of `c` is computed, by differences of the terms that `a`
    /// lacks or, with such user objects, of the whole residual as upstream. `a` is the
    /// preconditioner.
    fn solve_across(&mut self, sys: &System, a: &Csr, perm: &[u32], b: &mut [f64]) -> Result<()> {
        let direct = self.options.linear != Linear::Gmres && a.profile_cost(perm) <= DIRECT_LIMIT;
        let (lu, ilu) = if direct {
            (Some(Lu::new(a, perm)?), None)
        } else {
            (None, Some(Ilu0::new(a)?))
        };
        let n = b.len();
        let (base, aux) = (self.fields.u.clone(), self.fields.aux.clone());
        let mut from = vec![0.0; n];
        let whole = self.physics.nonlocal;
        if whole {
            self.evaluate(sys, &mut from, None)?;
        } else {
            self.across(&base, &mut from)?;
        }
        // rows of nodal conditions do not contain the terms
        let mut free = vec![1.0; n];
        let st = self.fields.state();
        let mut mark = vec![f64::NAN; n];
        self.asm.nodal_bcs(&self.physics, &st, &mut mark, None);
        (free.iter_mut().zip(&mark)).for_each(|(f, m)| *f = f64::from(u8::from(m.is_nan())));
        self.scale_rows(&mut free, None);
        let size = base.iter().fold(1.0f64, |m, x| m.max(x.abs()));
        let (mut to, mut failure) = (vec![0.0; n], None);
        let limit = self.options.l_max_its;
        let tol = ACROSS_TOL.min(self.options.l_tol);
        let mut x = vec![0.0; n];
        let action = |v: &[f64], y: &mut [f64]| {
            if !whole {
                a.mul(v, y);
            }
            let longest = v.iter().fold(0.0f64, |m, x| m.max(x.abs()));
            if longest == 0.0 || failure.is_some() {
                y.fill(0.0);
                return;
            }
            let h = 1e-6 * size / longest;
            for i in 0..n {
                self.fields.u[i] = base[i] + h * v[i];
            }
            let done = match whole {
                true => self.evaluate(sys, &mut to, None),
                false => self.across(&base, &mut to),
            };
            failure = done.err();
            if whole {
                (0..n).for_each(|i| y[i] = (to[i] - from[i]) / h);
                return;
            }
            for i in 0..n {
                y[i] += sys.weight * free[i] * (to[i] - from[i]) / h;
            }
        };
        let s = gmres_with(action, b, &mut x, tol, 0.0, limit, 100, |r, z| {
            if let Some(lu) = &lu {
                z.copy_from_slice(r);
                lu.solve(z);
            } else if let Some(ilu) = &ilu {
                ilu.apply(r, z);
            }
        });
        self.fields.u = base;
        self.fields.aux = aux;
        self.linear_its += s.iterations;
        self.say_linear(&s.history);
        if let Some(e) = failure {
            return Err(e);
        }
        // differences have an error; Newton's method corrects what is left
        if !s.converged && !(s.residual <= 1e-3 * norm(b)) {
            return Err(Error::solve(format!(
                "GMRES stopped after {} iterations with residual {:e}",
                s.iterations, s.residual
            )));
        }
        b.copy_from_slice(&x);
        Ok(())
    }

    /// The terms at gaps: conditions with the unknowns `base` on their own side and the present
    /// solution beyond, and the sources of the present solution.
    fn across(&mut self, base: &[f64], out: &mut [f64]) -> Result<()> {
        self.compute_aux(Exec::LINEAR)?;
        out.fill(0.0);
        let far = self.fields.state();
        let near = mrs_assembly::State { u: base, ..far };
        self.asm.gap_terms(&self.physics, &near, &far, out)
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
        self.say_linear(&s.history);
        b.copy_from_slice(&x);
        Ok(())
    }

    /// Prints the residual norms of the linear solver.
    fn say_linear(&self, history: &[f64]) {
        for (iteration, &norm) in history.iter().enumerate() {
            self.tell_watch(|| crate::Event::Linear { iteration, norm });
        }
        if !self.shows(Exec::LINEAR) {
            return;
        }
        for (i, r) in history.iter().enumerate() {
            self.say(format_args!("{i:7} Linear |R| = {}", scientific(*r)));
        }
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

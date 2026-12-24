// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Fixed-point iteration between a problem and its sub-applications, following
//! `FixedPointSolve.C`, `PicardSolve.C`, `SecantSolve.C`, `SteffensenSolve.C` and
//! `DefaultMultiAppFixedPointConvergence.C`.

use crate::convergence::Verdict;
use crate::solve::System;
use crate::{Exec, Problem};
use mrs_core::{Error, Result};
use mrs_io::csv::scientific;
use mrs_linalg::norm;
use mrs_objects::{Coupled, PpRef};

/// The sub-applications of a problem with the transfers to and from them.
pub trait Family {
    /// Starts the sub-applications, after the parent has its initial conditions.
    fn setup(&mut self, parent: &mut Problem) -> Result<()>;
    /// Wall time of the solves of every sub-application, by name.
    fn times(&self) -> Vec<(String, f64)>;
    /// Some sub-application runs on `flag`.
    fn runs_on(&self, flag: Exec) -> bool;
    /// Transfers to the sub-applications of `flag`, solves them and transfers back. `advance`
    /// tells them to end their step now. False if one of them failed.
    fn execute(&mut self, flag: Exec, advance: bool, parent: &mut Problem) -> Result<bool>;
    fn backup(&mut self, flag: Exec) -> Result<()>;
    /// Takes the last backup back, unless nothing has to be repeated; `force` after a failure.
    fn restore(&mut self, flag: Exec, force: bool, parent: &Problem) -> Result<()>;
    /// Begins the next step of the sub-applications.
    fn increment(&mut self, flag: Exec, time: f64) -> Result<()>;
    /// Ends their step, and that of their own sub-applications if `deep`.
    fn finish(&mut self, flag: Exec, deep: bool) -> Result<()>;
    /// The largest step they accept.
    fn largest_step(&mut self, flag: Exec) -> Result<f64>;
    /// Runs and writes what is scheduled at the end of the run.
    fn finalize(&mut self) -> Result<()>;
    /// The place of the parent in its files changed.
    fn parent_moved(&mut self, parent: &Problem);
    /// Goes on with the names of the files of the sub-applications of a replaced parent.
    fn follow(&mut self, before: &dyn Family);
    fn as_any(&self) -> &dyn std::any::Any;
    /// State of all levels below, and the way back to it.
    fn snapshot(&self) -> Box<dyn std::any::Any>;
    fn revert(&mut self, to: &dyn std::any::Any);
    /// Puts the state of all levels below into a checkpoint.
    fn store(&self, to: &mut mrs_io::Store) -> Result<()>;
    /// Hands the state in a checkpoint to the sub-applications, which take it in
    /// [`Self::setup`].
    fn load(&mut self, from: &mrs_io::Store, recover: bool) -> Result<()>;
    /// The mesh of an application below changes during the run.
    fn remeshes(&self) -> bool;
}

/// The flags on which sub-applications take part in a time step.
pub const STEP_FLAGS: [Exec; 4] = [
    Exec::FIXED_POINT_BEGIN,
    Exec::TIMESTEP_BEGIN,
    Exec::TIMESTEP_END,
    Exec::FIXED_POINT_END,
];

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Algorithm {
    #[default]
    Picard,
    Secant,
    Steffensen,
}

/// The parameters of `DefaultMultiAppFixedPointConvergence`.
#[derive(Clone, Debug)]
pub struct FixedTolerances {
    /// Least and largest number of iterations.
    pub its: (usize, usize),
    /// The user gave the least number, which Steffensen's method then doubles.
    pub min_given: bool,
    /// Compares norms of the residual, also of flags without sub-applications if `force`.
    pub norms: bool,
    pub force: bool,
    pub accept_last: bool,
    pub rel_tol: f64,
    pub abs_tol: f64,
    /// Postprocessor whose change, or value if `direct`, is compared too.
    pub custom: Option<PpRef>,
    pub custom_name: String,
    pub direct: bool,
    pub custom_rel_tol: f64,
    pub custom_abs_tol: f64,
}
impl Default for FixedTolerances {
    fn default() -> Self {
        Self {
            its: (1, 1),
            min_given: false,
            norms: true,
            force: false,
            accept_last: false,
            rel_tol: 1e-8,
            abs_tol: 1e-50,
            custom: None,
            custom_name: String::new(),
            direct: false,
            custom_rel_tol: 1e-8,
            custom_abs_tol: 1e-50,
        }
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum Status {
    #[default]
    Unsolved,
    Nonlinear,
    Absolute,
    Relative,
    Postprocessor,
    LastIteration,
    Object,
    TooMany,
    FailedNonlinear,
    FailedApp,
    FailedObject,
    FailedStep,
}
impl Status {
    fn text(self) -> &'static str {
        match self {
            Self::Unsolved => "UNSOLVED",
            Self::Nonlinear => "CONVERGED_NONLINEAR",
            Self::Absolute => "CONVERGED_ABS",
            Self::Relative => "CONVERGED_RELATIVE",
            Self::Postprocessor => "CONVERGED_PP",
            Self::LastIteration => "REACH_MAX_ITS",
            Self::Object => "CONVERGED_OBJECT (see Convergence object)",
            Self::TooMany => "DIVERGED_MAX_ITS",
            Self::FailedNonlinear => "DIVERGED_NONLINEAR",
            Self::FailedApp => "DIVERGED_FAILED_MULTIAPP",
            Self::FailedObject => "DIVERGED_OBJECT (see Convergence object)",
            Self::FailedStep => "Fixed point iteration marked as failed",
        }
    }
}

/// Unknowns and postprocessors that a fixed-point algorithm changes between iterations.
#[derive(Clone, Debug)]
pub struct Transform {
    /// Fraction of the new value that is kept.
    pub factor: f64,
    pub vars: Vec<Coupled>,
    pub pps: Vec<usize>,
    /// The last two iterates and what the coupled problem made of them.
    x: [Vec<f64>; 2],
    fx: [Vec<f64>; 2],
    /// The same for the postprocessors: `[f(x1), x1, f(x2), x2]`.
    values: Vec<[f64; 4]>,
}
impl Default for Transform {
    fn default() -> Self {
        Self::new(1.0, Vec::new(), Vec::new())
    }
}
impl Transform {
    pub fn new(factor: f64, vars: Vec<Coupled>, pps: Vec<usize>) -> Self {
        Self {
            factor,
            vars,
            pps,
            x: Default::default(),
            fx: Default::default(),
            values: Vec::new(),
        }
    }
}

fn nearly(a: f64) -> bool {
    a.abs() <= 1e-12
}

impl Algorithm {
    /// Whether iteration `it` ends with an update other than the plain one.
    fn updates(self, factor: f64, it: usize) -> bool {
        match self {
            Self::Picard => !nearly(factor - 1.0) && it > 0,
            Self::Secant => it > 0,
            Self::Steffensen => it > 1 && it.is_multiple_of(2),
        }
    }
    /// The next iterate from the new value and `[f(x1), x1, f(x2), x2]`.
    fn next(self, factor: f64, new: f64, [f1, x1, f2, x2]: [f64; 4]) -> f64 {
        let (value, old) = match self {
            Self::Picard => (new, x1),
            Self::Secant => {
                let slope = new - x1 - f2 + x2;
                let value = match nearly(slope) {
                    true => new,
                    false => x1 - (new - x1) * (x1 - x2) / slope,
                };
                (value, x1)
            }
            Self::Steffensen => {
                let slope = new + x1 - 2.0 * f1;
                let value = match nearly(slope) {
                    true => new,
                    false => x1 - (f1 - x1) * (f1 - x1) / slope,
                };
                (value, f1)
            }
        };
        factor * value + (1.0 - factor) * old
    }
}

/// `FixedPointSolve`: parameters, and what it remembers between solves.
#[derive(Clone, Debug, Default)]
pub struct FixedPoint {
    /// The input asks for more than one iteration.
    pub iterates: bool,
    pub algorithm: Algorithm,
    /// Whether sub-applications end their step without waiting for the parent, if given.
    pub auto_advance: Option<bool>,
    pub tolerances: FixedTolerances,
    /// Criterion that replaces the tolerances.
    pub criterion: Option<usize>,
    /// What this problem changes between its own iterations, and between those of its parent.
    pub own: Transform,
    pub under_parent: Transform,
    /// Present iteration, and that of the parent.
    it: usize,
    parent_it: usize,
    status: Status,
    /// Time of the last converged solve.
    entered: Option<f64>,
    initial_norm: f64,
    begin_norms: Vec<f64>,
    end_norms: Vec<f64>,
    custom: [f64; 3],
    custom_history: String,
}
impl FixedPoint {
    /// Iterations of the last solve.
    pub fn iterations(&self) -> usize {
        self.it + 1
    }
    /// The parent gave up its step, so that the next solve is a new one.
    pub fn forget(&mut self) {
        self.status = Status::Unsolved;
    }
    /// Largest residual norm of every iteration, after the initial one.
    fn norms(&self) -> Vec<f64> {
        let all = self.begin_norms.iter().zip(&self.end_norms);
        std::iter::once(self.initial_norm)
            .chain(all.map(|(a, b)| a.max(*b)))
            .collect()
    }
    /// Observed factor between the last two residual norms (report, Theorem 3).
    pub fn contraction(&self) -> Option<f64> {
        match self.norms()[..] {
            [.., a, b] if self.begin_norms.len() > 1 && a > 0.0 => Some(b / a),
            _ => None,
        }
    }
}

impl Problem {
    /// Lets the sub-applications do something, if there are any.
    pub(crate) fn family<R: Default>(
        &mut self,
        with: impl FnOnce(&mut dyn Family, &mut Self) -> Result<R>,
    ) -> Result<R> {
        let Some(mut f) = self.apps.take() else {
            return Ok(R::default());
        };
        let done = with(&mut *f, self);
        self.apps = Some(f);
        done
    }

    /// `FEProblemBase::execMultiApps`
    pub(crate) fn run_apps(&mut self, flag: Exec) -> Result<bool> {
        let advance = flag == Exec::INITIAL || flag == Exec::FINAL || self.advances_apps();
        let failed = self.family(|f, p| Ok(!f.execute(flag, advance, p)?))?;
        Ok(!failed)
    }

    /// `FixedPointSolve::autoAdvance`
    pub(crate) fn advances_apps(&self) -> bool {
        let f = &self.fixed;
        (f.auto_advance).unwrap_or(!(f.iterates && self.walk.transient))
    }

    /// Runs objects on a flag that most problems do not use.
    fn execute_rare(&mut self, flag: Exec) -> Result<()> {
        match self.scheduled(flag) || self.steer.is_some() {
            true => self.execute(flag),
            false => Ok(()),
        }
    }

    fn residual_norm(&mut self, sys: &System) -> Result<f64> {
        let mut r = vec![0.0; self.fields.u.len()];
        if !r.is_empty() {
            self.evaluate(sys, &mut r, None)?;
        }
        Ok(norm(&r))
    }

    /// Solves one step together with the sub-applications (`FixedPointSolve::solve`). `system`
    /// gives the system whose residual measures the iteration, and `shown` the time of outputs
    /// if it is not the present one.
    pub(crate) fn coupled(
        &mut self,
        system: &dyn Fn(&Self) -> System,
        solve: &mut dyn FnMut(&mut Self) -> Result<bool>,
        shown: Option<f64>,
    ) -> Result<bool> {
        for flag in STEP_FLAGS {
            self.family(|f, _| f.backup(flag))?;
        }
        let dt = self.fields.dt;
        let time = self.fields.t;
        let f = &mut self.fixed;
        if f.entered == Some(time) && f.status != Status::Unsolved {
            f.parent_it += 1;
            self.save_variables(false);
        } else {
            f.parent_it = 0;
        }
        let iterates = self.fixed.iterates;
        if iterates {
            self.begin_iteration(system)?;
        }
        self.fixed.it = 0;
        let mut converged = true;
        loop {
            if iterates {
                if self.fixed.it != 0 {
                    for flag in [Exec::TIMESTEP_BEGIN, Exec::TIMESTEP_END] {
                        self.family(|f, p| f.restore(flag, false, p))?;
                    }
                }
                self.say(format_args!(
                    "Beginning fixed point iteration {}\n",
                    self.fixed.it
                ));
            }
            if !self.one_iteration(system, solve, shown)? {
                converged = false;
                break;
            }
            if iterates {
                self.output_at(Exec::FIXED_POINT_ITERATION_END, shown)?;
                self.execute_rare(Exec::FIXED_POINT_CONVERGENCE)?;
                let verdict = match self.fixed.criterion {
                    Some(k) => self.check(k, self.fixed.it + 1, None)?,
                    None => self.judge_fixed(system)?,
                };
                if verdict != Verdict::Iterating {
                    converged = verdict == Verdict::Converged;
                    let s = &mut self.fixed.status;
                    if *s == Status::Nonlinear {
                        *s = match converged {
                            true => Status::Object,
                            false => Status::FailedObject,
                        };
                    }
                    break;
                }
            }
            self.fields.dt = dt;
            self.fixed.it += 1;
            if !iterates {
                break;
            }
        }
        if converged {
            self.execute_rare(Exec::FIXED_POINT_END)?;
            if !self.run_apps(Exec::FIXED_POINT_END)? {
                self.fixed.status = Status::FailedApp;
                return Ok(false);
            }
            self.output_at(Exec::FIXED_POINT_END, shown)?;
        }
        self.save_postprocessors(false);
        let f = &self.fixed;
        if converged {
            if f.algorithm.updates(f.under_parent.factor, f.parent_it) && f.entered == Some(time) {
                self.transform_variables(false);
            }
            self.fixed.entered = Some(time);
        }
        if iterates {
            let f = &self.fixed;
            self.say(format_args!(
                "Fixed point convergence reason: {}",
                f.status.text()
            ));
            // the iteration converges when this factor stays below one (report, Theorem 3)
            if let Some(q) = f.contraction() {
                let note = match q < 1.0 {
                    true => "",
                    false => ": the iteration does not contract",
                };
                self.say(format_args!("Observed contraction factor: {q:.3e}{note}"));
                self.tell_watch(|| crate::Event::Contraction { factor: q });
            }
        }
        Ok(converged)
    }

    fn output_at(&mut self, flag: Exec, shown: Option<f64>) -> Result<()> {
        let t = self.fields.t;
        self.fields.t = shown.unwrap_or(t);
        let done = self.output(flag);
        self.fields.t = t;
        done
    }

    /// `FixedPointSolve::solveStep`
    fn one_iteration(
        &mut self,
        system: &dyn Fn(&Self) -> System,
        solve: &mut dyn FnMut(&mut Self) -> Result<bool>,
        shown: Option<f64>,
    ) -> Result<bool> {
        if self.fixed.it == 0 {
            self.execute_rare(Exec::FIXED_POINT_BEGIN)?;
            if !self.run_apps(Exec::FIXED_POINT_BEGIN)? {
                self.fixed.status = Status::FailedApp;
                return Ok(false);
            }
            self.output_at(Exec::FIXED_POINT_BEGIN, shown)?;
        }
        if !self.run_apps(Exec::TIMESTEP_BEGIN)? {
            self.fixed.status = Status::FailedApp;
            return Ok(false);
        }
        self.execute(Exec::TIMESTEP_BEGIN)?;
        let f = &self.fixed;
        if f.algorithm.updates(f.own.factor, f.it) {
            self.transform_postprocessors(true);
        }
        let f = &self.fixed;
        if f.algorithm.updates(f.under_parent.factor, f.parent_it)
            && f.entered == Some(self.fields.t)
        {
            self.transform_postprocessors(false);
        }
        if self.fixed.iterates {
            self.norm_after_begin(system)?;
        }
        self.output_at(Exec::TIMESTEP_BEGIN, shown)?;
        self.steered(|s, p| s.activate(p))?;
        self.save_variables(true);
        self.save_postprocessors(true);
        if self.fixed.iterates {
            self.say("\nMain app solve:");
        }
        let mut failed = self.fail_step || !solve(self)?;
        if self.options.fail_steps.last() == Some(&self.fields.step) {
            self.options.fail_steps.pop();
            failed = true;
        }
        if failed {
            self.fixed.status = Status::FailedNonlinear;
            self.execute_rare(Exec::FAILED)?;
            self.output_at(Exec::FAILED, shown)?;
            return Ok(false);
        }
        self.say(" Solve Converged!");
        self.fixed.status = Status::Nonlinear;
        let f = &self.fixed;
        if f.algorithm.updates(f.own.factor, f.it) {
            self.transform_variables(true);
        }
        self.execute(Exec::TIMESTEP_END)?;
        if !self.run_apps(Exec::TIMESTEP_END)? {
            self.fixed.status = Status::FailedApp;
            return Ok(false);
        }
        if self.fail_step {
            self.fixed.status = Status::FailedStep;
            return Ok(false);
        }
        Ok(true)
    }

    /// `DefaultMultiAppFixedPointConvergence::preLoop`
    fn begin_iteration(&mut self, system: &dyn Fn(&Self) -> System) -> Result<()> {
        let f = &mut self.fixed;
        f.begin_norms.clear();
        f.end_norms.clear();
        f.custom_history.clear();
        f.custom = [0.0, f64::MAX, 1.0];
        if f.criterion.is_none() && f.tolerances.norms {
            let r = self.residual_norm(&system(self))?;
            self.fixed.initial_norm = r;
            self.say(format_args!(
                "Initial fixed point residual norm: {}\n",
                scientific(r)
            ));
        }
        Ok(())
    }

    /// The norm after the sub-applications of `flag`; zero when there are none.
    fn norm_after(
        &mut self,
        flag: Exec,
        name: &str,
        system: &dyn Fn(&Self) -> System,
    ) -> Result<f64> {
        let f = &self.fixed;
        let runs = self.apps.as_ref().is_some_and(|a| a.runs_on(flag));
        if f.criterion.is_some() || !f.tolerances.norms || !(runs || f.tolerances.force) {
            return Ok(0.0);
        }
        let r = self.residual_norm(&system(self))?;
        self.say(format_args!(
            "Fixed point residual norm after {name} MultiApps: {}",
            scientific(r)
        ));
        Ok(r)
    }

    fn norm_after_begin(&mut self, system: &dyn Fn(&Self) -> System) -> Result<()> {
        let r = self.norm_after(Exec::TIMESTEP_BEGIN, "TIMESTEP_BEGIN", system)?;
        self.fixed.begin_norms.push(r);
        self.fixed.end_norms.push(0.0);
        Ok(())
    }

    /// `DefaultMultiAppFixedPointConvergence::checkConvergence`
    fn judge_fixed(&mut self, system: &dyn Fn(&Self) -> System) -> Result<Verdict> {
        let it = self.fixed.it;
        let tol = self.fixed.tolerances.clone();
        if let Some(pp) = &tol.custom {
            let ctx = self.fields.ctx();
            let (value, old) = (pp.get(&ctx), pp.of(&self.fields.pps_old));
            let f = &mut self.fixed;
            let [previous, current, scale] = &mut f.custom;
            if !tol.direct {
                *previous = if it > 0 { *current } else { old };
            }
            if it == 0 || !tol.direct {
                *scale = value;
            }
            *current = value;
            f.custom_history += &format!(
                "{:2} fixed point {} = {}\n",
                it + 1,
                tol.custom_name,
                mrs_io::csv::number(value, 8)
            );
            self.say(self.fixed.custom_history.trim_end());
        }
        let r = self.norm_after(Exec::TIMESTEP_END, "TIMESTEP_END", system)?;
        self.fixed.end_norms[it] = r;
        if tol.norms {
            self.say_norms();
        }
        let f = &mut self.fixed;
        let largest = f.begin_norms[it].max(f.end_norms[it]);
        let [previous, current, scale] = f.custom;
        let change = (current - previous).abs();
        // Steffensen's method uses two evaluations for one step
        let twice = f.algorithm == Algorithm::Steffensen && self.apps.is_some();
        let (mut min, mut max) = tol.its;
        if twice {
            max *= 2;
            min *= 1 + usize::from(tol.min_given);
        }
        let status = if it + 1 >= min && tol.norms && largest < tol.abs_tol {
            Status::Absolute
        } else if it + 1 >= min && tol.norms && largest / f.initial_norm < tol.rel_tol {
            Status::Relative
        } else if it + 1 >= min
            && (change < tol.custom_abs_tol || (change / scale).abs() < tol.custom_rel_tol)
        {
            Status::Postprocessor
        } else if it + 1 == max && tol.accept_last {
            Status::LastIteration
        } else if it + 1 == max {
            Status::TooMany
        } else {
            return Ok(Verdict::Iterating);
        };
        f.status = status;
        Ok(match status {
            Status::TooMany => Verdict::Diverged,
            _ => Verdict::Converged,
        })
    }

    fn say_norms(&self) {
        let f = &self.fixed;
        let mut text = String::new();
        for (i, r) in f.norms().iter().enumerate() {
            let step = match (f.algorithm, i) {
                (Algorithm::Picard, _) => " Picard |R| = ",
                (Algorithm::Secant, 0 | 1) => " Secant initialization |R| = ",
                (Algorithm::Secant, _) => " Secant step           |R| = ",
                (Algorithm::Steffensen, 0 | 1) => " Steffensen initialization |R| = ",
                (Algorithm::Steffensen, i) if i % 2 == 1 => " Steffensen half-step      |R| = ",
                (Algorithm::Steffensen, _) => " Steffensen step           |R| = ",
            };
            text += &format!("\n{i:2}{step}{}", scientific(*r));
        }
        self.say(text + "\n");
    }

    fn parts(&mut self, own: bool) -> (&mut Transform, usize) {
        let f = &mut self.fixed;
        match own {
            true => (&mut f.own, f.it),
            false => (&mut f.under_parent, f.parent_it),
        }
    }

    fn vector(&self, own: bool) -> Option<Vec<f64>> {
        let t = [&self.fixed.under_parent, &self.fixed.own][usize::from(own)];
        t.vars.first().map(|v| match v {
            Coupled::Aux(_) => self.fields.aux.clone(),
            _ => self.fields.u.clone(),
        })
    }

    /// Remembers the iterate before a solve.
    fn save_variables(&mut self, own: bool) {
        let algorithm = self.fixed.algorithm;
        let Some(now) = self.vector(own) else {
            return;
        };
        let (t, it) = self.parts(own);
        match algorithm {
            Algorithm::Picard => t.x[0] = now,
            Algorithm::Secant => {
                t.fx[1] = match it {
                    1 => now.clone(),
                    _ => std::mem::take(&mut t.fx[0]),
                };
                t.x[1] = std::mem::replace(&mut t.x[0], now);
            }
            Algorithm::Steffensen if it % 2 == 1 => t.x[0] = now,
            Algorithm::Steffensen => t.fx[0] = now,
        }
    }

    fn transform_variables(&mut self, own: bool) {
        let algorithm = self.fixed.algorithm;
        let Some(now) = self.vector(own) else {
            return;
        };
        let (t, _) = self.parts(own);
        if algorithm == Algorithm::Secant {
            t.fx[0].clone_from(&now);
        }
        let t = t.clone();
        let of = |v: &[f64], i: usize| v.get(i).copied().unwrap_or_default();
        for var in &t.vars {
            let (map, v, x) = match *var {
                Coupled::Sol(v) => (self.asm.dofs(), v, &mut self.fields.u),
                Coupled::Aux(v) => (self.asm.aux(), v, &mut self.fields.aux),
                Coupled::Const(_) => continue,
            };
            for i in map.var_dofs(self.asm.mesh(), v) {
                let i = i as usize;
                let past = [
                    of(&t.fx[0], i),
                    of(&t.x[0], i),
                    of(&t.fx[1], i),
                    of(&t.x[1], i),
                ];
                x[i] = algorithm.next(t.factor, now[i], past);
            }
        }
    }

    fn save_postprocessors(&mut self, own: bool) {
        let algorithm = self.fixed.algorithm;
        let now = self.fields.pps.clone();
        let (t, it) = self.parts(own);
        t.values.resize(t.pps.len(), [0.0; 4]);
        for (v, &slot) in t.values.iter_mut().zip(&t.pps) {
            match algorithm {
                Algorithm::Picard => v[1] = now[slot],
                Algorithm::Secant => {
                    v[3] = v[1];
                    v[1] = now[slot];
                    v[2] = if it == 2 { v[1] } else { v[0] };
                }
                Algorithm::Steffensen if it.is_multiple_of(2) => v[1] = now[slot],
                Algorithm::Steffensen => v[0] = now[slot],
            }
        }
    }

    fn transform_postprocessors(&mut self, own: bool) {
        let algorithm = self.fixed.algorithm;
        let now = self.fields.pps.clone();
        let (t, it) = self.parts(own);
        if algorithm == Algorithm::Secant && it < 2 {
            return;
        }
        let mut set = Vec::new();
        for (v, &slot) in t.values.iter_mut().zip(&t.pps) {
            if algorithm == Algorithm::Secant {
                v[0] = now[slot];
            }
            set.push((slot, algorithm.next(t.factor, now[slot], *v)));
        }
        for (slot, value) in set {
            self.set_postprocessor(slot, value);
        }
    }

    /// Gives a postprocessor another value until it runs again.
    pub fn set_postprocessor(&mut self, slot: usize, value: f64) {
        self.fields.pps[slot] = value;
    }
}

/// Checks the parameters that act together (`FixedPointSolve::FixedPointSolve`).
impl FixedPoint {
    pub fn check_parent(&self) -> Result<()> {
        let t = &self.under_parent;
        if t.factor != 1.0 && t.vars.is_empty() && t.pps.is_empty() {
            return Err(Error::input(
                "Secondary relaxation factor, specified in the MultiApps block, must act on at least one 'secondary_transformed_variables' or one 'secondary_transformed_postprocessors'. See parent application MultiApp parameters",
            ));
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// x = cos x, by the updates of the three algorithms.
    #[test]
    fn faster_algorithms_need_fewer_evaluations() {
        let root = 0.739_085_133_215_160_6_f64;
        let mut x = 1.0f64;
        let mut past = [0.0; 4];
        let mut secant = 0;
        for it in 0..20 {
            let new = x.cos();
            let next = match it > 0 {
                true => Algorithm::Secant.next(1.0, new, [0.0, x, past[2], past[3]]),
                false => new,
            };
            (past[2], past[3]) = (new, x);
            x = next;
            secant += 1;
            if (x - root).abs() < 1e-9 {
                break;
            }
        }
        assert!(secant < 8, "{secant} evaluations");
        // one Steffensen step from three values in sequence
        let (a, b) = (1.0f64.cos(), 1.0f64.cos().cos());
        let s = Algorithm::Steffensen.next(1.0, b, [a, 1.0, 0.0, 0.0]);
        assert!((s - root).abs() < 0.1 * (b - root).abs());
        // half of the new and half of the old value
        assert_eq!(Algorithm::Picard.next(0.5, 3.0, [0.0, 1.0, 0.0, 0.0]), 2.0);
    }
}

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Steady and transient executioners, following `Steady.C`, `TransientBase.C` and
//! `TimeStepper.C`.

use crate::checkpoint::{Clock, Saved};
use crate::solve::System;
use crate::stepping::Now;
use crate::{Exec, Explicit, Problem, Stepper, Tableau};
use mrs_assembly::Parts;
use mrs_core::{Error, Result};
use mrs_objects::{General, Held, Postprocessor};

pub enum Executioner {
    Steady(Steady),
    Transient(Box<Transient>),
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Steady {
    /// Time at which functions are evaluated.
    pub time: f64,
}

/// Implicit time integration schemes.
#[derive(Clone, Debug, PartialEq, Default)]
pub enum Scheme {
    #[default]
    ImplicitEuler,
    Bdf2,
    CrankNicolson,
    Stages(Tableau),
    Explicit(Explicit),
}

#[derive(Clone)]
pub struct Transient {
    pub scheme: Scheme,
    pub stepper: Stepper,
    pub start: f64,
    /// The start holds even if the solution comes from a checkpoint with another time.
    pub start_given: bool,
    /// Stops half way and leaves out what follows the last step, for tests of checkpoints.
    pub interrupted: bool,
    pub end: f64,
    pub num_steps: usize,
    pub dtmin: f64,
    pub dtmax: f64,
    pub abort_on_solve_fail: bool,
    pub error_on_dtmin: bool,
    pub tolerance: f64,
    /// Times that must be hit exactly, ascending.
    pub sync_times: Vec<f64>,
    /// Criterion that detects a steady state, and the time after which it is asked.
    pub steady_state: Option<(usize, f64)>,
    /// The criterion itself, which a parent problem may ask.
    pub steady_criterion: Option<usize>,
    /// The steps are as large as the sub-applications accept.
    pub by_apps: bool,
}

/// State of the time loop, which a parent problem may drive step by step.
#[derive(Clone, Default)]
pub(crate) struct Walk {
    pub transient: bool,
    recovering: bool,
    restarting: bool,
    stepper: Option<Stepper>,
    end: f64,
    /// Residual without time derivatives at the end of the last step (Crank-Nicolson).
    pub(crate) old: Option<Vec<f64>>,
    sync: Vec<f64>,
    /// Present time, and the time at the beginning of the step.
    pub time: f64,
    time_old: f64,
    pub dt: f64,
    dt_old: f64,
    /// Size the rule asked for.
    pub asked: f64,
    at_sync: bool,
    pub converged: bool,
    /// What the rule for the step size knows of it, which a restored state does not change.
    accepted: bool,
    steady: bool,
    /// Time that a step must not pass, for sub-applications with smaller steps.
    pub target: Option<f64>,
}

/// State of a problem between two steps, for repeating them.
pub struct Backup {
    fields: crate::Fields,
    walk: Walk,
    clock: Clock,
    its: (usize, usize),
    end_run: bool,
    outputs: Vec<crate::output::Written>,
    #[cfg(feature = "petsc")]
    update: Vec<f64>,
    apps: Option<Box<dyn std::any::Any>>,
}

impl Problem {
    pub fn backup(&self) -> Backup {
        Backup {
            fields: self.fields.clone(),
            walk: self.walk.clone(),
            clock: self.clock.clone(),
            its: (self.nonlinear_its, self.linear_its),
            end_run: self.end_run,
            outputs: self.outputs.iter().map(crate::Output::written).collect(),
            #[cfg(feature = "petsc")]
            update: self.update.clone(),
            apps: self.apps.as_ref().map(|a| a.snapshot()),
        }
    }

    pub fn restore(&mut self, b: &Backup) {
        self.fields.clone_from(&b.fields);
        let accepted = self.walk.accepted;
        self.walk.clone_from(&b.walk);
        self.walk.accepted = accepted;
        self.clock.clone_from(&b.clock);
        (self.nonlinear_its, self.linear_its) = b.its;
        self.end_run = b.end_run;
        for (o, w) in self.outputs.iter_mut().zip(&b.outputs) {
            o.take_back(w);
        }
        #[cfg(feature = "petsc")]
        self.update.clone_from(&b.update);
        if let (Some(a), Some(b)) = (&mut self.apps, &b.apps) {
            a.revert(&**b);
        }
    }

    /// State of the time loop for a checkpoint. A parent may ask in the middle of a step.
    pub(crate) fn present(&self) -> Clock {
        let w = &self.walk;
        if self.name.is_empty() || !w.transient {
            return self.clock.clone();
        }
        let mut stepper = Vec::new();
        if let Some(s) = &w.stepper {
            s.memory(&mut stepper);
        }
        Clock {
            start: self.clock.start,
            time: w.time,
            time_old: w.time_old,
            dt: w.dt,
            dt_old: w.dt_old,
            asked: w.asked,
            at_sync: w.at_sync,
            steady: w.steady,
            stepper,
        }
    }

    /// Time that the steps have reached, and the one where they end.
    pub fn time(&self) -> f64 {
        self.walk.time
    }
    pub fn end_time(&self) -> f64 {
        self.walk.end
    }
    pub fn step_size(&self) -> f64 {
        self.walk.dt
    }
    /// The last solve converged.
    pub fn converged(&self) -> bool {
        self.walk.converged
    }
    /// No step goes beyond this time.
    pub fn set_target(&mut self, time: f64) {
        self.walk.target = Some(time);
    }
    /// The criterion of the time loop says that the solution stopped changing.
    pub fn rests(&mut self, x: &Transient) -> Result<bool> {
        match x.steady_criterion {
            Some(k) => self.is_steady(k),
            None => Ok(false),
        }
    }
    /// Takes back the applications below this one.
    pub fn restore_family(&mut self) -> Result<()> {
        for flag in crate::STEP_FLAGS {
            self.family(|f, p| f.restore(flag, false, p))?;
        }
        Ok(())
    }
    /// Ends the step of the applications below this one.
    pub fn finish_family(&mut self) -> Result<()> {
        for flag in [Exec::TIMESTEP_BEGIN, Exec::TIMESTEP_END] {
            self.family(|f, _| f.finish(flag, true))?;
        }
        Ok(())
    }
    /// `MultiApp::finalize`
    pub fn finalize(&mut self) -> Result<()> {
        self.execute(Exec::FINAL)?;
        self.output(Exec::FINAL)
    }

    pub fn run(&mut self, ex: &Executioner) -> Result<()> {
        self.init(ex)?;
        match self.solve_all(ex)? {
            true => Ok(()),
            false => Err(Error::solve("Aborting as solve did not converge")),
        }
    }

    /// Initial conditions and all that has to happen once (`Executioner::init`).
    pub fn init(&mut self, ex: &Executioner) -> Result<()> {
        self.announce()?;
        // the value a postprocessor has before it first runs
        let start: Vec<f64> = (self.pps.iter())
            .map(|p| match p.obj {
                Postprocessor::General(
                    General::Receiver { value, .. } | General::Constant(value),
                ) => value,
                _ => 0.0,
            })
            .collect();
        let old = (self.pps.iter().zip(&start))
            .map(|(p, &v)| match p.obj {
                Postprocessor::General(General::Receiver { old: false, .. }) => 0.0,
                _ => v,
            })
            .collect();
        self.fields.pps = start;
        self.fields.pps_old = old;
        self.fields.pps_older = self.fields.pps_old.clone();
        self.fields.memory = (self.pps.iter())
            .map(|p| match p.obj {
                Postprocessor::General(General::TimeExtreme { how, .. }) => [how.start(), 0.0],
                _ => [0.0, -1.0],
            })
            .collect();
        self.fields.held = (self.pps.iter())
            .map(|p| match &p.obj {
                Postprocessor::User(u) => u.start(),
                _ => Held::default(),
            })
            .collect();
        (self.end_run, self.fail_step) = (false, false);
        self.fields.failures = 0;
        self.walk = Walk {
            converged: true,
            accepted: true,
            ..Walk::default()
        };
        match ex {
            Executioner::Steady(s) => self.init_steady(s),
            Executioner::Transient(t) => self.init_transient(t),
        }
    }

    /// `Executioner::execute`; false if a solve did not converge.
    pub fn solve_all(&mut self, ex: &Executioner) -> Result<bool> {
        match ex {
            Executioner::Steady(s) => self.steady(s),
            Executioner::Transient(t) => self.transient(t),
        }
    }

    /// Initial conditions and the objects that run on `INITIAL`. A run that recovers takes
    /// its state from the checkpoint instead.
    fn start(&mut self, saved: Option<&Saved>) -> Result<()> {
        self.fields.history = self.asm.history(&self.physics);
        if let Some(s) = saved {
            self.family(|f, _| f.load(&s.state, s.recover))?;
            self.load_variables(s)?;
            if s.recover {
                self.load_time(s)?;
                self.load_properties(s)?;
            } else {
                self.load_steps(s)?;
            }
            self.load_objects(s)?;
            for o in self.outputs.iter_mut().filter(|o| !s.recover && o.append) {
                o.load_tables(&s.state)?;
            }
            if s.recover {
                return self.family(|f, p| f.setup(p));
            }
        } else {
            self.load_given();
        }
        self.set_hangs()?;
        self.apply_ics()?;
        self.adapt_initially()?;
        if self.fields.history.is_some() {
            let set = |f: &mut crate::Fields, on| {
                if let Some(h) = &mut f.history {
                    h.starting = on;
                }
            };
            set(&mut self.fields, true);
            self.remember_materials()?;
            set(&mut self.fields, false);
            self.fields.keep_past_properties();
            self.fields.keep_past_properties();
            if let Some(s) = saved {
                self.load_properties(s)?;
            }
        }
        self.family(|f, p| f.setup(p))?;
        if !self.run_apps(Exec::INITIAL)? {
            return Err(Error::solve("failed to converge initial MultiApp"));
        }
        self.family(|f, _| f.backup(Exec::INITIAL))?;
        self.execute(Exec::INITIAL)?;
        self.fields.pps_initial = self.fields.pps.clone();
        self.steered(|s, p| s.steer(Exec::INITIAL, p))?;
        Ok(())
    }

    /// Notes the present values of the remembered properties.
    fn remember_materials(&mut self) -> Result<()> {
        if self.fields.history.is_some() {
            self.fields.remembered = (self.asm).remembered(&self.physics, &self.fields.state())?;
        }
        Ok(())
    }

    /// What follows the last step.
    fn finish(&mut self) -> Result<()> {
        if !self.run_apps(Exec::FINAL)? {
            self.say("A sub-application failed at the end of the run");
        }
        self.family(|f, _| f.finalize())
    }

    fn init_steady(&mut self, s: &Steady) -> Result<()> {
        if let Some(k) = self.physics.kernels.iter().find(|k| k.time) {
            return Err(Error::input(format!(
                "Vector tag 'TIME' does not exist: '{}' is a time kernel in a steady state simulation",
                k.name
            )));
        }
        if let Some((n, _, _)) = self.physics.lumped.first() {
            return Err(Error::input(format!(
                "Vector tag 'TIME' does not exist: '{n}' is a time kernel in a steady state simulation"
            )));
        }
        for p in &self.pps {
            if let Postprocessor::General(General::Failures { .. }) = p.obj {
                return Err(Error::input(format!(
                    "The following error occurred in the Postprocessor '{}' of type NumFailedTimeSteps.\n\nProblem is not transient, and will not calculate timesteps.",
                    p.name
                )));
            }
        }
        let saved = self.saved()?;
        if saved.as_ref().is_some_and(|s| s.recover) {
            self.walk.recovering = true;
            return Ok(());
        }
        self.fields.t = s.time;
        self.start(saved.as_ref())
    }

    fn steady(&mut self, s: &Steady) -> Result<bool> {
        if self.walk.recovering {
            self.say("\nCannot recover steady-state solves of type: Steady!\nExiting...\n");
            return Ok(true);
        }
        self.fields.step = 0;
        self.fields.t = 0.0;
        self.output(Exec::INITIAL)?;
        self.fields.t = s.time;
        self.advance();
        self.fields.keep_past();
        // one more solve after every change of the mesh
        let steps = self.adaptivity.as_ref().map_or(0, |a| a.steps);
        for k in 1..=steps + 1 {
            self.fields.step = k;
            self.fail_step = false;
            let system = |_: &Self| System::new([0.0; 3]);
            let mut solve = |p: &mut Self| p.newton(&System::new([0.0; 3]));
            self.walk.converged = self.coupled(&system, &mut solve, Some(k as f64))?;
            let converged = self.walk.converged;
            self.tell_watch(|| crate::Event::Solved { converged });
            if !self.walk.converged {
                self.say(" Solve Did NOT Converge!\nAborting as solve did not converge");
                break;
            }
            self.compute_indicators()?;
            self.compute_markers()?;
            self.fields.t = k as f64;
            self.output(Exec::TIMESTEP_END)?;
            self.fields.t = s.time;
            if k <= steps {
                self.adapt_mesh()?;
            }
            // upstream has advanced its counter past the last step by now
            self.fields.step = k + 1;
        }
        self.finish()?;
        self.execute(Exec::FINAL)?;
        self.fields.t = (steps + 2) as f64;
        self.output(Exec::FINAL)?;
        self.fields.t = s.time;
        Ok(self.walk.converged)
    }

    /// Weights of the time derivative for a step of size `dt` after one of size `dt_old`.
    fn system(&self, scheme: &Scheme, dt: f64, dt_old: f64, old: &Option<Vec<f64>>) -> System {
        let dot = match scheme {
            Scheme::Bdf2 if self.fields.step > 1 => {
                let sum = dt + dt_old;
                [(1.0 + dt / sum) / dt, -sum / dt_old / dt, dt / dt_old / sum]
            }
            Scheme::CrankNicolson => [2.0 / dt, -2.0 / dt, 0.0],
            _ => [1.0 / dt, -1.0 / dt, 0.0],
        };
        System {
            fixed: old.clone(),
            ..System::new(dot)
        }
    }

    pub(crate) fn static_residual(&self) -> Result<Vec<f64>> {
        let mut r = vec![0.0; self.fields.u.len()];
        self.asm
            .residual(&self.physics, &self.fields.state(), Parts::STATIC, &mut r)?;
        self.tie(&mut r, None, false)?;
        Ok(r)
    }

    /// Prepares the time loop (`TransientBase::init`).
    fn init_transient(&mut self, x: &Transient) -> Result<()> {
        let saved = self.saved()?;
        let recover = saved.as_ref().is_some_and(|s| s.recover);
        let start = match &saved {
            Some(s) if s.recover => s.start()?,
            Some(s) if !x.start_given => s.time()?,
            _ => x.start,
        };
        self.fields.t = start;
        let (mut stepper, mut end) = (x.stepper.clone(), x.end);
        stepper.init(x.start, start, &mut end, x.tolerance)?;
        if x.interrupted {
            end = stepper.half(start, end);
        }
        self.walk.transient = true;
        self.walk.recovering = recover;
        self.walk.restarting = saved.is_some() && !recover;
        self.walk.time = start;
        self.start(saved.as_ref())?;
        if let Some(s) = &saved {
            let from = (!s.recover).then(|| s.time()).transpose()?;
            stepper.recall(s.state.reals("stepper")?, from, x.tolerance)?;
        }
        self.walk.stepper = Some(stepper);
        self.walk.end = end;
        self.walk.sync.clone_from(&x.sync_times);
        Ok(())
    }

    /// `TransientBase::preExecute`
    pub fn begin_steps(&mut self, x: &Transient) -> Result<()> {
        if !self.walk.recovering {
            if !self.walk.restarting {
                self.walk.time = x.start;
            }
            let start = self.walk.time;
            self.walk.time_old = start;
            self.fields.step = 0;
            self.fields.t = start;
            self.clock = Clock {
                start,
                time: start,
                time_old: start,
                ..Clock::default()
            };
            self.output(Exec::INITIAL)?;
        }
        if x.scheme == Scheme::CrankNicolson {
            self.walk.old = Some(self.static_residual()?);
        }
        let (c, w) = (&self.clock, &mut self.walk);
        w.sync.retain(|&s| s > c.time + x.tolerance);
        (w.time, w.time_old) = (c.time, c.time_old);
        (w.dt, w.dt_old) = (c.dt, c.dt_old);
        (w.asked, w.at_sync, w.steady) = (c.asked, c.at_sync, c.steady);
        Ok(())
    }

    /// `TransientBase::keepGoing`
    fn keep_going(&mut self, x: &Transient) -> bool {
        let w = &self.walk;
        if w.converged {
            let done = self.fields.step >= x.num_steps
                || w.time >= w.end
                || (w.time - w.end).abs() <= x.tolerance;
            return !(done || w.steady || self.end_run);
        }
        if x.abort_on_solve_fail {
            self.say("Aborting as solve did not converge and input selected to abort");
            return false;
        }
        if !x.error_on_dtmin && w.dt <= x.dtmin {
            self.say("Aborting as timestep already at or below dtmin");
            return false;
        }
        !self.end_run
    }

    /// Begins the next step, or goes back to the start of the failed one
    /// (`TransientBase::incrementStepOrReject`).
    pub fn next_step(&mut self) -> Result<()> {
        if !self.walk.converged {
            for flag in crate::STEP_FLAGS {
                self.family(|f, p| f.restore(flag, true, p))?;
            }
            let f = &mut self.fields;
            f.u.clone_from(&f.u_old);
            f.aux.clone_from(&f.aux_old);
            f.pps.clone_from(&f.pps_old);
            self.walk.time = self.walk.time_old;
            return self.steered(|s, p| s.retry(p));
        }
        if self.fields.step != 0 {
            self.adapt_mesh()?;
        }
        self.walk.time_old = self.walk.time;
        self.fields.step += 1;
        self.advance_state();
        if self.fields.step == 1 {
            return Ok(());
        }
        if !self.advances_apps() {
            for flag in crate::STEP_FLAGS {
                self.family(|f, _| f.finish(flag, false))?;
            }
        }
        let time = self.walk.time;
        for flag in crate::STEP_FLAGS {
            self.family(|f, _| f.increment(flag, time))?;
        }
        Ok(())
    }

    /// Moves all values one step back (`FEProblemBase::advanceState`).
    pub fn advance_state(&mut self) {
        self.advance();
        self.fields.keep_past();
    }

    fn now(&self, x: &Transient) -> Now<'_> {
        let w = &self.walk;
        Now {
            ctx: self.fields.ctx(),
            time: w.time,
            dt: w.dt,
            dt_old: w.dt_old,
            asked: w.asked,
            at_sync: w.at_sync,
            its: (self.nonlinear_its, self.linear_its),
            min: x.dtmin,
            end: w.end,
            tolerance: x.tolerance,
        }
    }

    /// Asks the rule for the size of the next step.
    pub fn choose_step(&mut self, x: &Transient) -> Result<f64> {
        self.fields.t = self.walk.time;
        let Some(mut stepper) = self.walk.stepper.take() else {
            return Err(Error::solve("the time loop has not begun"));
        };
        let asked = stepper.compute(&self.now(x), self.walk.accepted);
        self.walk.stepper = Some(stepper);
        let asked = asked?;
        if asked == 0.0 && self.fields.step <= 1 {
            return Err(Error::solve(
                "Time stepper computed zero time step size on initial which is not allowed.",
            ));
        }
        self.walk.asked = asked;
        Ok(asked)
    }

    /// `TransientBase::computeConstrainedDT`
    fn limit_step(&mut self, x: &Transient) -> Result<f64> {
        let w = &mut self.walk;
        let mut dt = w.asked.min(x.dtmax).max(x.dtmin);
        if w.time + dt > w.end && !x.interrupted {
            dt = w.end - w.time;
        }
        w.at_sync = false;
        if let Some(&s) = w.sync.first()
            && w.time + dt + x.tolerance >= s
        {
            dt = s - w.time;
            w.at_sync = true;
        }
        if let Some(mut stepper) = self.walk.stepper.take() {
            let limited = stepper.constrain(&self.now(x), dt);
            self.walk.stepper = Some(stepper);
            dt = limited?;
        }
        let w = &mut self.walk;
        if let Some(t) = w.target
            && w.time + dt + x.tolerance >= t
        {
            dt = t - w.time;
            w.at_sync = true;
        }
        let mut least = f64::MAX;
        for flag in crate::STEP_FLAGS {
            if let Some(mut f) = self.apps.take() {
                let largest = f.largest_step(flag);
                self.apps = Some(f);
                least = least.min(largest?);
            }
        }
        if x.by_apps || least < dt {
            dt = least;
            self.walk.at_sync = false;
        }
        Ok(dt)
    }

    /// Solves one step, of the given size or as the rules say (`TransientBase::takeStep`).
    pub fn take_step(&mut self, x: &Transient, size: Option<f64>) -> Result<bool> {
        // the size of the last step, which the limits may still look at
        let last = self.walk.dt;
        let dt = match size {
            Some(dt) => dt,
            None => self.limit_step(x)?,
        };
        if self.walk.converged {
            self.walk.dt_old = last;
        }
        if !(dt > 0.0) {
            return Err(Error::solve(format!(
                "the time step size {dt} is not positive"
            )));
        }
        let time = self.walk.time;
        self.walk.time_old = time;
        self.walk.dt = dt;
        self.fields.dt = dt;
        self.fields.t_old = time;
        self.fields.t = time + dt;
        let console = self
            .outputs
            .iter()
            .find(|o| o.format == crate::Format::Console);
        let clock = console.map_or_else(crate::TimeStyle::default, |o| o.clock);
        self.say(format_args!(
            "\nTime Step {}, time = {}, dt = {}",
            self.fields.step,
            clock.show(self.fields.t),
            clock.show(dt)
        ));
        self.tell_watch(|| crate::Event::Step {
            step: self.fields.step,
            time: self.fields.t,
            dt,
        });
        self.fail_step = false;
        let dt_old = self.walk.dt_old;
        let system = |p: &Self| p.system(&x.scheme, dt, dt_old, &p.walk.old);
        let mut solve = |p: &mut Self| {
            let (sys, ok) = match &x.scheme {
                Scheme::Stages(s) => p.stages(s, dt)?,
                Scheme::Explicit(s) => p.explicit(s, dt)?,
                _ => {
                    let sys = system(p);
                    let ok = p.newton(&sys)?;
                    (sys, ok)
                }
            };
            if ok {
                p.update_dot(&sys);
                p.update_aux_dot(&sys);
            }
            Ok(ok)
        };
        let ok = self.coupled(&system, &mut solve, None)?;
        self.tell_watch(|| crate::Event::Solved { converged: ok });
        self.walk.converged = ok;
        self.walk.accepted = ok;
        if !ok {
            self.fields.failures += 1;
            self.say(" Solve Did NOT Converge!\nAborting as solve did not converge");
            self.fields.t = time;
            return Ok(false);
        }
        if let Some(mut stepper) = self.walk.stepper.take() {
            let mut now = self.now(x);
            let rejects = stepper.rejects(&now);
            if let Ok(false) = rejects {
                now.time = time + dt;
                stepper.accept(&now);
            }
            self.walk.stepper = Some(stepper);
            if rejects? {
                self.walk.converged = false;
                self.walk.accepted = false;
                self.fields.t = time;
                return Ok(false);
            }
        }
        self.remember_materials()?;
        (self.walk.sync).retain(|&s| s > time + dt + x.tolerance);
        self.fields.t = time;
        Ok(true)
    }

    /// Ends a step at the time it reached, or at the one given (`TransientBase::endStep`).
    pub fn end_step(&mut self, x: &Transient, time: Option<f64>) -> Result<()> {
        let end = time.unwrap_or(self.walk.time_old + self.walk.dt);
        self.walk.time = end;
        self.fields.t = end;
        if !self.walk.converged {
            return Ok(());
        }
        if self.walk.old.is_some() {
            self.walk.old = Some(self.static_residual()?);
        }
        if let Some((k, after)) = x.steady_state
            && end > after
            && self.is_steady(k)?
        {
            self.say(format_args!(
                "Steady-State Solution Achieved at time: {end}"
            ));
            self.walk.steady = true;
        }
        let mut memory = Vec::new();
        if let Some(s) = &self.walk.stepper {
            s.memory(&mut memory);
        }
        self.compute_indicators()?;
        self.compute_markers()?;
        let w = &self.walk;
        self.clock = Clock {
            start: self.clock.start,
            time: end,
            time_old: w.time_old,
            dt: w.dt,
            dt_old: w.dt_old,
            asked: w.asked,
            at_sync: w.at_sync,
            steady: w.steady,
            stepper: memory,
        };
        self.output(Exec::TIMESTEP_END)
    }

    fn transient(&mut self, x: &Transient) -> Result<bool> {
        self.begin_steps(x)?;
        while self.keep_going(x) {
            self.next_step()?;
            self.choose_step(x)?;
            self.take_step(x, None)?;
            self.end_step(x, None)?;
        }
        let converged = self.walk.converged;
        if converged {
            // upstream advances its counter once more
            self.fields.step += 1;
            if !self.advances_apps() {
                for flag in crate::STEP_FLAGS {
                    self.family(|f, _| f.finish(flag, true))?;
                }
            }
        }
        if !x.interrupted {
            self.finish()?;
            self.finalize()?;
        }
        Ok(converged)
    }
}

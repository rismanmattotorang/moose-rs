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
    pub steady_state: Option<SteadyState>,
}

/// Detection of a steady state.
pub struct SteadyState {
    pub tolerance: f64,
    pub start: f64,
    /// Compare the auxiliary variables instead of the solution.
    pub aux: bool,
    pub per_time: bool,
}

fn relative_change(new: &[f64], old: &[f64]) -> f64 {
    let d: f64 = new.iter().zip(old).map(|(a, b)| (a - b).powi(2)).sum();
    d.sqrt() / mrs_linalg::norm(new)
}

impl Problem {
    pub fn run(&mut self, ex: &Executioner) -> Result<()> {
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
            self.load_variables(s)?;
            if s.recover {
                self.load_time(s)?;
                self.load_properties(s)?;
            }
            self.load_objects(s)?;
            for o in self.outputs.iter_mut().filter(|o| !s.recover && o.append) {
                o.load_tables(&s.state)?;
            }
            if s.recover {
                return Ok(());
            }
        } else {
            self.load_given();
        }
        self.apply_ics()?;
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

    fn finish(&mut self) -> Result<()> {
        self.execute(Exec::FINAL)?;
        self.output(Exec::FINAL)
    }

    fn steady(&mut self, s: &Steady) -> Result<()> {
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
            self.say("\nCannot recover steady-state solves of type: Steady!\nExiting...\n");
            return Ok(());
        }
        self.fields.t = s.time;
        self.start(saved.as_ref())?;
        self.fields.t = 0.0;
        self.output(Exec::INITIAL)?;
        self.fields.t = s.time;
        self.fields.step = 1;
        self.fields.keep_past();
        self.execute(Exec::TIMESTEP_BEGIN)?;
        self.fields.t = 1.0;
        self.output(Exec::TIMESTEP_BEGIN)?;
        self.steered(|s, p| s.activate(p))?;
        self.fields.t = s.time;
        let sys = System::new([0.0; 3]);
        if !self.newton(&sys)? {
            self.say(" Solve Did NOT Converge!");
            return Err(Error::solve("Aborting as solve did not converge"));
        }
        self.say(" Solve Converged!");
        self.execute(Exec::TIMESTEP_END)?;
        if self.fail_step {
            return Err(Error::solve("Aborting as solve did not converge"));
        }
        self.fields.t = 1.0;
        self.output(Exec::TIMESTEP_END)?;
        self.fields.t = s.time;
        // upstream has advanced its counter past the only step by now
        self.fields.step = 2;
        self.execute(Exec::FINAL)?;
        self.fields.t = 2.0;
        self.output(Exec::FINAL)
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

    fn transient(&mut self, x: &Transient) -> Result<()> {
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
        self.start(saved.as_ref())?;
        if let Some(s) = &saved {
            let from = (!s.recover).then(|| s.time()).transpose()?;
            stepper.recall(s.state.reals("stepper")?, from, x.tolerance)?;
        }
        if !recover {
            self.clock = Clock {
                start,
                time: start,
                ..Clock::default()
            };
            self.output(Exec::INITIAL)?;
        }
        drop(saved);
        let mut old = match x.scheme {
            Scheme::CrankNicolson => Some(self.static_residual()?),
            _ => None,
        };
        let mut sync: Vec<f64> = x
            .sync_times
            .iter()
            .copied()
            .filter(|&s| s > self.clock.time + x.tolerance)
            .collect();
        let c = &self.clock;
        let (mut time, mut dt, mut dt_old) = (c.time, c.dt, c.dt_old);
        let (mut current, mut at_sync) = (c.asked, c.at_sync);
        let mut converged = true;
        let mut steady = c.steady;
        loop {
            // keepGoing
            if converged {
                let done = self.fields.step >= x.num_steps
                    || time >= end
                    || (time - end).abs() <= x.tolerance;
                if done || steady || self.end_run {
                    break;
                }
                self.fields.step += 1;
                self.advance();
                self.fields.keep_past();
            } else {
                if x.abort_on_solve_fail {
                    self.say("Aborting as solve did not converge and input selected to abort");
                    break;
                }
                if !x.error_on_dtmin && dt <= x.dtmin {
                    self.say("Aborting as timestep already at or below dtmin");
                    break;
                }
                let f = &mut self.fields;
                f.u.clone_from(&f.u_old);
                f.aux.clone_from(&f.aux_old);
                self.steered(|s, p| s.retry(p))?;
            }
            // step size
            self.fields.t = time;
            let mut now = Now {
                ctx: self.fields.ctx(),
                time,
                dt,
                dt_old,
                asked: current,
                at_sync,
                its: (self.nonlinear_its, self.linear_its),
                min: x.dtmin,
                end,
                tolerance: x.tolerance,
            };
            current = stepper.compute(&now, converged)?;
            if current == 0.0 && self.fields.step == 1 {
                return Err(Error::solve(
                    "Time stepper computed zero time step size on initial which is not allowed.",
                ));
            }
            now.asked = current;
            if converged {
                dt_old = dt;
            }
            dt = current.min(x.dtmax).max(x.dtmin);
            if time + dt > end && !x.interrupted {
                dt = end - time;
            }
            at_sync = false;
            if let Some(&s) = sync.first()
                && time + dt + x.tolerance >= s
            {
                dt = s - time;
                at_sync = true;
            }
            dt = stepper.constrain(&now, dt)?;
            if !(dt > 0.0) {
                return Err(Error::solve(format!(
                    "the time step size {dt} is not positive"
                )));
            }
            self.fields.dt = dt;
            self.fields.t_old = time;
            self.fields.t = time + dt;
            let step = self.fields.step;
            self.say(format_args!(
                "\nTime Step {step}, time = {}, dt = {dt}",
                self.fields.t
            ));
            self.fail_step = false;
            self.execute(Exec::TIMESTEP_BEGIN)?;
            self.output(Exec::TIMESTEP_BEGIN)?;
            self.steered(|s, p| s.activate(p))?;
            let (sys, ok) = match &x.scheme {
                _ if self.fail_step => (System::new([0.0; 3]), false),
                Scheme::Stages(s) => self.stages(s, dt)?,
                Scheme::Explicit(s) => self.explicit(s, dt)?,
                s => {
                    let sys = self.system(s, dt, dt_old, &old);
                    let ok = self.newton(&sys)?;
                    (sys, ok)
                }
            };
            converged = ok;
            if !converged {
                self.fields.failures += 1;
                self.say(" Solve Did NOT Converge!\nAborting as solve did not converge");
                continue;
            }
            self.say(" Solve Converged!");
            self.update_dot(&sys);
            self.update_aux_dot(&sys);
            self.execute(Exec::TIMESTEP_END)?;
            if self.fail_step {
                converged = false;
                self.fields.failures += 1;
                continue;
            }
            let mut now = Now {
                ctx: self.fields.ctx(),
                time,
                dt,
                dt_old,
                asked: current,
                at_sync,
                its: (self.nonlinear_its, self.linear_its),
                min: x.dtmin,
                end,
                tolerance: x.tolerance,
            };
            if stepper.rejects(&now)? {
                converged = false;
                continue;
            }
            now.time = time + dt;
            stepper.accept(&now);
            self.remember_materials()?;
            time += dt;
            sync.retain(|&s| s > time + x.tolerance);
            if old.is_some() {
                old = Some(self.static_residual()?);
            }
            if let Some(s) = &x.steady_state
                && time > s.start
            {
                let f = &self.fields;
                let change = if s.aux {
                    let m = self.asm.aux();
                    (0..m.vars.len())
                        .map(|v| {
                            let of = |x: &[f64]| -> Vec<f64> {
                                let dofs = m.var_dofs(self.asm.mesh(), v);
                                dofs.iter().map(|&i| x[i as usize]).collect()
                            };
                            relative_change(&of(&f.aux), &of(&f.aux_old))
                        })
                        .fold(0.0, f64::max)
                } else {
                    relative_change(&f.u, &f.u_old)
                };
                if change / if s.per_time { dt } else { 1.0 } < s.tolerance {
                    self.say(format_args!(
                        "Steady-State Solution Achieved at time: {time}"
                    ));
                    steady = true;
                }
            }
            let mut memory = Vec::new();
            stepper.memory(&mut memory);
            self.clock = Clock {
                start,
                time,
                dt,
                dt_old,
                asked: current,
                at_sync,
                steady,
                stepper: memory,
            };
            self.output(Exec::TIMESTEP_END)?;
        }
        // upstream advances its counter once more
        self.fields.step += usize::from(converged);
        if !x.interrupted {
            self.finish()?;
        }
        if converged {
            Ok(())
        } else {
            Err(Error::solve("Aborting as solve did not converge"))
        }
    }
}

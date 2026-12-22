// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Steady and transient executioners, following `Steady.C`, `TransientBase.C` and
//! `TimeStepper.C`.

use crate::solve::System;
use crate::{Exec, Problem};
use mrs_assembly::Parts;
use mrs_core::{Error, Result};
use mrs_objects::{FunctionRef, General, Held, Postprocessor};

pub enum Executioner {
    Steady(Steady),
    Transient(Transient),
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Steady {
    /// Time at which functions are evaluated.
    pub time: f64,
}

/// Implicit time integration schemes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Scheme {
    #[default]
    ImplicitEuler,
    Bdf2,
    CrankNicolson,
}

/// Choice of the time step size.
pub enum Stepper {
    Constant { dt: f64, growth: f64 },
    Function { f: FunctionRef, min: f64 },
}

pub struct Transient {
    pub scheme: Scheme,
    pub stepper: Stepper,
    pub start: f64,
    pub end: f64,
    pub num_steps: usize,
    pub dtmin: f64,
    pub dtmax: f64,
    pub cutback: f64,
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
        // the value a postprocessor has before it first runs
        let start: Vec<f64> = (self.pps.iter())
            .map(|p| match p.obj {
                Postprocessor::General(General::Receiver { value, .. }) => value,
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

    fn initial(&mut self) -> Result<()> {
        self.start()?;
        self.output(Exec::INITIAL)
    }

    /// Initial conditions and the objects that run on `INITIAL`.
    fn start(&mut self) -> Result<()> {
        self.fields.history = self.asm.history(&self.physics);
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
        }
        self.execute(Exec::INITIAL)?;
        self.fields.pps_initial = self.fields.pps.clone();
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
        self.fields.t = s.time;
        self.start()?;
        self.fields.t = 0.0;
        self.output(Exec::INITIAL)?;
        self.fields.t = s.time;
        self.fields.step = 1;
        self.fields.keep_past();
        self.execute(Exec::TIMESTEP_BEGIN)?;
        let sys = System {
            dot: [0.0; 3],
            old_residual: None,
        };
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
    fn system(&self, scheme: Scheme, dt: f64, dt_old: f64, old: &Option<Vec<f64>>) -> System {
        let dot = match scheme {
            Scheme::Bdf2 if self.fields.step > 1 => {
                let sum = dt + dt_old;
                [(1.0 + dt / sum) / dt, -sum / dt_old / dt, dt / dt_old / sum]
            }
            Scheme::CrankNicolson => [2.0 / dt, -2.0 / dt, 0.0],
            _ => [1.0 / dt, -1.0 / dt, 0.0],
        };
        System {
            dot,
            old_residual: old.clone(),
        }
    }

    fn static_residual(&self) -> Result<Vec<f64>> {
        let mut r = vec![0.0; self.fields.u.len()];
        self.asm
            .residual(&self.physics, &self.fields.state(), Parts::STATIC, &mut r)?;
        Ok(r)
    }

    fn transient(&mut self, x: &Transient) -> Result<()> {
        self.fields.t = x.start;
        self.initial()?;
        let mut old = match x.scheme {
            Scheme::CrankNicolson => Some(self.static_residual()?),
            _ => None,
        };
        let mut sync: Vec<f64> = x
            .sync_times
            .iter()
            .copied()
            .filter(|&s| s > x.start + x.tolerance)
            .collect();
        let (mut time, mut dt, mut dt_old) = (x.start, 0.0, 0.0);
        let mut current = 0.0;
        let mut converged = true;
        let mut steady = false;
        loop {
            // keepGoing
            if converged {
                let done = self.fields.step >= x.num_steps
                    || time >= x.end
                    || (time - x.end).abs() <= x.tolerance;
                if done || steady || self.end_run {
                    break;
                }
                self.fields.step += 1;
                let f = &mut self.fields;
                f.u_older.clone_from(&f.u_old);
                f.u_old.clone_from(&f.u);
                f.aux_older.clone_from(&f.aux_old);
                f.aux_old.clone_from(&f.aux);
                f.keep_past();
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
            }
            // step size
            self.fields.t = time;
            current = if !converged {
                if dt <= x.dtmin {
                    return Err(Error::solve(
                        "Solve failed and timestep already at or below dtmin, cannot continue!",
                    ));
                }
                (x.cutback * dt).max(x.dtmin)
            } else {
                match &x.stepper {
                    Stepper::Constant { dt, .. } if self.fields.step < 2 => *dt,
                    Stepper::Constant { dt, growth } => dt.min(growth * current),
                    Stepper::Function { f, min } => {
                        let v = f.value(&self.fields.ctx(), &[0.0; 3]);
                        let knot = f
                            .knots()
                            .iter()
                            .copied()
                            .find(|&k| k > time && k - time >= 1e-10);
                        knot.map_or(v, |k| if time + v >= k { k - time } else { v })
                            .max(*min)
                    }
                }
            };
            if converged {
                dt_old = dt;
            }
            dt = current.min(x.dtmax).max(x.dtmin);
            if time + dt > x.end {
                dt = x.end - time;
            }
            if let Some(&s) = sync.first()
                && time + dt + x.tolerance >= s
            {
                dt = s - time;
            }
            if !(dt > 0.0) {
                return Err(Error::solve(format!(
                    "the time step size {dt} is not positive"
                )));
            }
            self.fields.dt = dt;
            self.fields.t = time + dt;
            let step = self.fields.step;
            self.say(format_args!(
                "\nTime Step {step}, time = {}, dt = {dt}",
                self.fields.t
            ));
            self.fail_step = false;
            self.execute(Exec::TIMESTEP_BEGIN)?;
            let sys = self.system(x.scheme, dt, dt_old, &old);
            converged = !self.fail_step && self.newton(&sys)?;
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
            self.output(Exec::TIMESTEP_END)?;
        }
        // upstream advances its counter once more
        self.fields.step += usize::from(converged);
        self.finish()?;
        if converged {
            Ok(())
        } else {
            Err(Error::solve("Aborting as solve did not converge"))
        }
    }
}

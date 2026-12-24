// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! `TransientMultiApp::solveStep` and `FullSolveMultiApp::solveStep`.

use crate::{App, Kind, MultiApp, Together, Whole};
use mrs_core::{Error, Result};
use mrs_exec::{Executioner, Problem, Transient};

/// Why sub-applications did not reach the time of their parent (`MultiAppSolveFailure`).
type Outcome = Result<std::result::Result<(), String>>;

use std::time::Instant;

impl MultiApp {
    /// Solves the applications up to the time of the parent; false if one of them failed.
    pub(crate) fn solve(&mut self, advance: bool, parent: &Problem) -> Result<bool> {
        match self.kind.clone() {
            Kind::Whole(w) => self.solve_whole(&w, advance, parent),
            Kind::Together(t) => {
                let done = self.solve_together(&t, advance, parent)?;
                if let Err(text) = done {
                    parent.warn(&text)?;
                    parent.say(format_args!(
                        "Failed to Solve MultiApp {}, attempting to recover.",
                        self.set.name
                    ));
                    return Ok(false);
                }
                self.first = false;
                Ok(true)
            }
        }
    }

    fn solve_whole(&mut self, w: &Whole, advance: bool, parent: &Problem) -> Result<bool> {
        if !advance {
            return Err(Error::input(
                "FullSolveMultiApp is not compatible with auto_advance=false",
            ));
        }
        let mut all = true;
        let total = self.apps.len();
        for (i, a) in self.apps.iter_mut().enumerate() {
            if !w.keep_history {
                a.problem.clear_outputs();
            }
            a.problem.hold_old = !w.update_old;
            let begin = Instant::now();
            let converged = a.problem.solve_all(&a.ex)?;
            a.seconds += begin.elapsed().as_secs_f64();
            all &= converged;
            let name = Self::name_of(&self.set.name, i, total);
            if parent.verbose_apps || !a.problem.outputs.iter().any(|o| o.screen) {
                parent.say(match converged {
                    true => format!("Subapp {name} solve converged!"),
                    false => format!("Subapp {name} solve Did NOT Converge!"),
                });
            }
        }
        Ok(all || w.ignore_failure)
    }

    fn solve_together(&mut self, t: &Together, advance: bool, parent: &Problem) -> Outcome {
        let dt = parent.fields.dt;
        let target = parent.fields.t + parent.time_offset;
        for i in 0..self.apps.len() {
            let app = &self.apps[i];
            let Executioner::Transient(x) = &app.ex else {
                continue;
            };
            let x = &x.clone();
            let p = &app.problem;
            let to = target - p.time_offset;
            if p.time() + x.tolerance >= to || p.time() >= p.end_time() {
                continue;
            }
            let apart = parent.fields.t - p.time() - dt;
            if !t.sub_cycling
                && self.set.reset.0.is_empty()
                && apart.abs() > x.tolerance
                && !std::mem::replace(&mut self.warned, true)
            {
                parent.warn(&format!("The target time (time a multiapp must reach at the end of the time step) is desynchronized between this app and subapp {i}.\n If this is desired: use the 'global_time_offset' multiapp parameter to declare a constant offset\nIf the apps should (eventually) be synchronized in time, please either: \n  - match the 'start_time' in the main app and the multiapp, in the Executioner block\n  - set 'sub_cycling' to true in the multiapp parameters\nThis message will only print once for all apps and all time steps."))?;
            }
            let begin = Instant::now();
            let done = if t.sub_cycling {
                self.sub_cycle(i, t, x, to, parent)?
            } else if t.tolerate_failure {
                let p = &mut self.apps[i].problem;
                p.take_step(x, Some(dt))?;
                p.end_step(x, Some(to))?;
                Ok(())
            } else {
                self.one_step(i, t, x, (dt, to), advance, parent)?
            };
            self.apps[i].problem.quiet = [false; 2];
            self.apps[i].seconds += begin.elapsed().as_secs_f64();
            if done.is_err() {
                return Ok(done);
            }
        }
        Ok(Ok(()))
    }

    /// Steps of the size that the application chooses, up to the time `to`.
    fn sub_cycle(
        &mut self,
        i: usize,
        t: &Together,
        x: &Transient,
        to: f64,
        parent: &Problem,
    ) -> Outcome {
        let mut first = self.first;
        let name = self.set.name.clone();
        let App {
            problem: p, coming, ..
        } = &mut self.apps[i];
        let begin = p.time();
        let past = p.fields.aux.clone();
        p.quiet = [!t.output, !t.print];
        p.set_target(to);
        if first && self.going.is_none() {
            p.advance_state();
        }
        let mut steady = false;
        while !steady && p.time() + x.tolerance < to || !p.converged() {
            if !std::mem::take(&mut first) {
                p.next_step()?;
            }
            let size = p.choose_step(x)?;
            if let Some((next, vars)) = coming.as_ref().filter(|_| t.interpolate) {
                let part = (p.time() + size - begin) / (to - begin);
                for &v in vars {
                    for d in p.asm.aux().var_dofs(p.asm.mesh(), v) {
                        let d = d as usize;
                        p.fields.aux[d] = past[d] * (1.0 - part) + next[d] * part;
                    }
                }
            }
            let converged = p.take_step(x, None)?;
            if !converged {
                parent.warn(&format!(
                    "While sub_cycling {name}{i} failed to converge!\n"
                ))?;
                self.failures += 1;
                if self.failures > t.max_failures {
                    return Ok(Err(format!("While sub_cycling {name}0{i} REALLY failed!")));
                }
            }
            if t.detect_steady {
                steady = p.rests(x)?;
            }
            let ends = converged && steady;
            p.force_output = ends;
            p.end_step(x, ends.then_some(to))?;
        }
        if !steady && t.detect_steady || !t.output {
            p.output_now()?;
        }
        if let Some((_, vars)) = coming {
            vars.clear();
        }
        Ok(Ok(()))
    }

    /// A step of the size of the parent, or several smaller ones if it fails.
    fn one_step(
        &mut self,
        i: usize,
        t: &Together,
        x: &Transient,
        (dt, to): (f64, f64),
        advance: bool,
        parent: &Problem,
    ) -> Outcome {
        let name = &self.set.name;
        let p = &mut self.apps[i].problem;
        if self.first && self.going.is_none() {
            p.advance_state();
        }
        let converged = p.take_step(x, Some(dt))?;
        if advance {
            p.end_step(x, None)?;
            if !converged {
                parent.warn(&format!("{name}{i} failed to converge!\n"))?;
            }
        }
        if converged {
            return Ok(Ok(()));
        }
        let Some(most) = t.catch_up else {
            return Ok(match advance {
                true => Ok(()),
                false => Err(format!("{name} failed to converge")),
            });
        };
        let (mut size, mut done) = (dt / 2.0, 0.0);
        let mut steps = 0;
        while f64::from(steps) < most {
            p.next_step()?;
            if advance && done + size > dt {
                size = dt - done;
            }
            p.choose_step(x)?;
            let converged = p.take_step(x, Some(size))?;
            if converged {
                done += size;
            } else {
                size /= 2.0;
            }
            let now = p.time() + p.step_size();
            if !advance && converged && now + x.tolerance * now.abs() >= to {
                // the parent ends this step
                return Ok(Ok(()));
            }
            p.end_step(x, None)?;
            if advance && converged && (done - dt).abs() < (1.0 + p.time().abs()) * x.tolerance {
                p.output_now()?;
                return Ok(Ok(()));
            }
            steps += 1;
        }
        Ok(Err(format!("{name} Failed to catch up!\n")))
    }

    /// `incrementTStep`
    pub(crate) fn increment(&mut self, time: f64) -> Result<()> {
        if let Kind::Together(Together {
            sub_cycling: false, ..
        }) = self.kind
        {
            for App { problem, ex, .. } in &mut self.apps {
                if let Executioner::Transient(x) = ex
                    && x.start + problem.time_offset < time
                {
                    problem.next_step()?;
                }
            }
        }
        Ok(())
    }

    /// `finishStep`
    pub(crate) fn finish(&mut self, deep: bool) -> Result<()> {
        if let Kind::Together(Together {
            sub_cycling: false, ..
        }) = self.kind
        {
            for App { problem, ex, .. } in &mut self.apps {
                if let Executioner::Transient(x) = ex {
                    problem.end_step(x, None)?;
                    if deep {
                        problem.finish_family()?;
                    }
                }
            }
        }
        Ok(())
    }

    /// `computeDT`
    pub(crate) fn largest_step(&mut self) -> Result<f64> {
        let Kind::Together(t) = &self.kind else {
            return Ok(f64::MAX);
        };
        if t.sub_cycling {
            return Ok(f64::MAX);
        }
        let mut least = f64::MAX;
        for App { problem, ex, .. } in &mut self.apps {
            if let Executioner::Transient(x) = ex {
                least = least.min(problem.choose_step(x)?);
            }
        }
        Ok(match t.tolerate_failure {
            true => f64::MAX,
            false => least,
        })
    }
}

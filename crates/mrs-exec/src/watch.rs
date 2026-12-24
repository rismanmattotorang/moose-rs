// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! What a run tells while it runs, and what may be asked of it (`SPECS.md` §19.1).

use crate::{Exec, Postprocessor, Problem};
use std::sync::atomic::{AtomicBool, Ordering};

/// Something that happened in a run.
#[derive(Clone, Debug, PartialEq)]
pub enum Event {
    /// A time step begins; `time` is the time it will reach.
    Step {
        step: usize,
        time: f64,
        dt: f64,
    },
    Nonlinear {
        iteration: usize,
        norm: f64,
    },
    Linear {
        iteration: usize,
        norm: f64,
    },
    /// The solve of a step ended.
    Solved {
        converged: bool,
    },
    /// The postprocessors at the end of a step.
    Values {
        time: f64,
        names: Vec<String>,
        values: Vec<f64>,
    },
    /// Observed contraction factor of a fixed-point iteration between applications.
    Contraction {
        factor: f64,
    },
    /// The run ended.
    Finished {
        ok: bool,
    },
}

/// Receives the events of a problem. Calls come from the thread that solves, in order.
pub trait Watch: Send + Sync {
    fn event(&self, e: Event);
}

/// What was asked of a run from outside. A problem looks at it when a time step has ended,
/// never within a solve, so nothing here touches the assembly.
#[derive(Debug, Default)]
pub struct Requests {
    stop: AtomicBool,
    checkpoint: AtomicBool,
}

impl Requests {
    /// End the run after the present step.
    pub fn ask_stop(&self) {
        self.stop.store(true, Ordering::Relaxed);
    }
    /// Write a checkpoint after the present step.
    pub fn ask_checkpoint(&self) {
        self.checkpoint.store(true, Ordering::Relaxed);
    }
    pub(crate) fn take_stop(&self) -> bool {
        self.stop.swap(false, Ordering::Relaxed)
    }
    pub(crate) fn take_checkpoint(&self) -> bool {
        self.checkpoint.swap(false, Ordering::Relaxed)
    }
}

impl Problem {
    /// Tells the watcher, if there is one.
    pub(crate) fn tell_watch(&self, e: impl FnOnce() -> Event) {
        if let Some(w) = &self.watch {
            w.event(e());
        }
    }

    /// The postprocessor values of this step, by name.
    pub(crate) fn tell_values(&self, flag: Exec) {
        if flag != Exec::TIMESTEP_END || self.watch.is_none() {
            return;
        }
        let mut slots: Vec<usize> = (0..self.pps.len())
            .filter(|&i| !matches!(self.pps[i].obj, Postprocessor::User(_)))
            .collect();
        if slots.is_empty() {
            return;
        }
        slots.sort_by(|&a, &b| self.pps[a].name.cmp(&self.pps[b].name));
        self.tell_watch(|| Event::Values {
            time: self.fields.t,
            names: slots.iter().map(|&i| self.pps[i].name.clone()).collect(),
            values: slots.iter().map(|&i| self.fields.pps[i]).collect(),
        });
    }

    /// Follows what was asked from outside; call it when a step has ended. True if a checkpoint
    /// is wanted now.
    pub(crate) fn follow_requests(&mut self) -> bool {
        let Some(r) = self.requests.clone() else {
            return false;
        };
        if r.take_stop() {
            self.terminate("The run ends after this step, as asked from outside.");
        }
        r.take_checkpoint()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_request_is_taken_once() {
        let r = Requests::default();
        assert!(!r.take_stop() && !r.take_checkpoint());
        r.ask_stop();
        r.ask_checkpoint();
        assert!(r.take_stop() && !r.take_stop());
        assert!(r.take_checkpoint() && !r.take_checkpoint());
    }
}

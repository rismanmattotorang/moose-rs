// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! What is known of a run from its messages.

use crate::run::Message;
use mrs_exec::Event;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum State {
    Running,
    /// The solver said that it finished, well or not.
    Finished {
        ok: bool,
    },
    /// The process ended; its exit code, if it has one.
    Exited(Option<i32>),
}

/// The lines that a panel keeps of the console.
const LOG_LINES: usize = 5000;

/// Series, latest values and console of one run.
#[derive(Clone, Debug)]
pub struct History {
    pub state: State,
    pub step: usize,
    pub time: f64,
    pub dt: f64,
    /// Nonlinear residual norms against the count of all nonlinear iterations so far.
    pub nonlinear: Vec<(f64, f64)>,
    /// Number of linear iterations of the present step.
    pub linear: usize,
    /// Step sizes against time.
    pub steps: Vec<(f64, f64)>,
    /// Steps that did not converge.
    pub failures: usize,
    /// Names of the postprocessors, and their values against time.
    pub names: Vec<String>,
    pub values: Vec<Vec<(f64, f64)>>,
    /// Last observed contraction factor of a fixed-point iteration.
    pub contraction: Option<f64>,
    pub log: Vec<String>,
    /// Records that were not events, counted and otherwise left alone.
    pub refused: usize,
}

impl Default for History {
    fn default() -> Self {
        Self {
            state: State::Running,
            step: 0,
            time: 0.0,
            dt: 0.0,
            nonlinear: Vec::new(),
            linear: 0,
            steps: Vec::new(),
            failures: 0,
            names: Vec::new(),
            values: Vec::new(),
            contraction: None,
            log: Vec::new(),
            refused: 0,
        }
    }
}

impl History {
    pub fn apply(&mut self, m: Message) {
        match m {
            Message::Event(e) => self.event(e),
            Message::Log(line) => {
                if self.log.len() >= LOG_LINES {
                    self.log.drain(..LOG_LINES / 10);
                }
                self.log.push(line);
            }
            Message::Refused(_) => self.refused += 1,
            Message::Exited(code) => {
                // a solver that finished well keeps that state
                if !matches!(self.state, State::Finished { ok: true }) || code != Some(0) {
                    self.state = State::Exited(code);
                }
            }
        }
    }

    fn event(&mut self, e: Event) {
        match e {
            Event::Step { step, time, dt } => {
                (self.step, self.time, self.dt) = (step, time, dt);
                self.linear = 0;
                self.steps.push((time, dt));
            }
            Event::Nonlinear { norm, .. } => {
                let k = self.nonlinear.len() as f64;
                self.nonlinear.push((k, norm));
            }
            Event::Linear { iteration, .. } => self.linear = self.linear.max(iteration),
            Event::Solved { converged } => self.failures += usize::from(!converged),
            Event::Values {
                time,
                names,
                values,
            } => {
                if names != self.names {
                    // another table: the series start again
                    self.values = vec![Vec::new(); names.len()];
                    self.names = names;
                }
                for (series, v) in self.values.iter_mut().zip(values) {
                    series.push((time, v));
                }
            }
            Event::Contraction { factor } => self.contraction = Some(factor),
            Event::Finished { ok } => self.state = State::Finished { ok },
        }
    }

    /// Latest value of every postprocessor.
    pub fn latest(&self) -> impl Iterator<Item = (&str, f64)> {
        let last = |s: &Vec<(f64, f64)>| s.last().map_or(f64::NAN, |p| p.1);
        (self.names.iter().map(String::as_str)).zip(self.values.iter().map(last))
    }

    /// Lines of the console that contain `filter`, newest last.
    pub fn lines<'a>(&'a self, filter: &'a str) -> impl DoubleEndedIterator<Item = &'a str> {
        (self.log.iter().map(String::as_str)).filter(move |l| l.contains(filter))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_run_is_followed() {
        let mut h = History::default();
        let events = [
            Event::Step {
                step: 1,
                time: 0.1,
                dt: 0.1,
            },
            Event::Nonlinear {
                iteration: 0,
                norm: 1.0,
            },
            Event::Linear {
                iteration: 4,
                norm: 1e-6,
            },
            Event::Nonlinear {
                iteration: 1,
                norm: 1e-9,
            },
            Event::Solved { converged: true },
            Event::Values {
                time: 0.1,
                names: vec!["avg".into()],
                values: vec![2.0],
            },
            Event::Step {
                step: 2,
                time: 0.2,
                dt: 0.1,
            },
            Event::Solved { converged: false },
            Event::Values {
                time: 0.2,
                names: vec!["avg".into()],
                values: vec![3.0],
            },
            Event::Contraction { factor: 0.5 },
        ];
        for e in events {
            h.apply(Message::Event(e));
        }
        h.apply(Message::Log("Time Step 1".into()));
        h.apply(Message::Log("other".into()));
        assert_eq!((h.step, h.failures, h.linear), (2, 1, 0));
        assert_eq!(h.nonlinear, vec![(0.0, 1.0), (1.0, 1e-9)]);
        assert_eq!(h.latest().collect::<Vec<_>>(), vec![("avg", 3.0)]);
        assert_eq!(h.values[0].len(), 2);
        assert_eq!(h.contraction, Some(0.5));
        assert_eq!(h.lines("Step").collect::<Vec<_>>(), vec!["Time Step 1"]);
        assert_eq!(h.state, State::Running);
        h.apply(Message::Event(Event::Finished { ok: true }));
        h.apply(Message::Exited(Some(0)));
        assert_eq!(h.state, State::Finished { ok: true });
        h.apply(Message::Exited(Some(1)));
        assert_eq!(h.state, State::Exited(Some(1)));
    }

    #[test]
    fn the_console_is_bounded() {
        let mut h = History::default();
        for i in 0..2 * LOG_LINES {
            h.apply(Message::Log(i.to_string()));
        }
        assert!(h.log.len() <= LOG_LINES);
        assert_eq!(h.log.last().map(String::as_str), Some("9999"));
    }
}

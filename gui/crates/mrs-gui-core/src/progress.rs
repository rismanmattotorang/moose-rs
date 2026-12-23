// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE (python/peacock) at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! What a solver prints: time steps, residuals and mistakes, read line by line.
//!
//! Corresponds to `Execute/JobRunner.py` of Peacock, which finds the time steps, and
//! `Input/TimeStepEstimate.py`. The histories of the residuals are new.

use crate::document::Document;
use serde::{Deserialize, Serialize};

/// A solve of the nonlinear system.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Solve {
    pub step: usize,
    pub time: f64,
    pub dt: f64,
    pub nonlinear: Vec<f64>,
    /// Linear iterations of each nonlinear one.
    pub linear: Vec<usize>,
    /// `None` while it runs.
    pub converged: Option<bool>,
}

/// State of a run as far as its output tells.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Progress {
    pub solves: Vec<Solve>,
    /// Text after `*** ERROR ***` or `*** NOT PORTED ***`.
    pub error: Option<String>,
    pub warnings: usize,
    /// Steps in all, if the input tells.
    pub expected: Option<usize>,
    #[serde(skip)]
    in_error: bool,
}

/// The text without the escape sequences of a terminal.
pub fn plain(line: &str) -> String {
    let mut out = String::with_capacity(line.len());
    let mut it = line.chars();
    while let Some(c) = it.next() {
        if c != '\u{1b}' {
            if c != '\r' {
                out.push(c);
            }
            continue;
        }
        if it.next() == Some('[') {
            // up to the letter that ends it
            it.by_ref().find(|c| ('@'..='~').contains(c));
        }
    }
    out
}

fn after<'a>(line: &'a str, key: &str) -> Option<&'a str> {
    line.split_once(key).map(|(_, r)| r.trim_start())
}
fn number(s: &str) -> Option<f64> {
    let end = s.find(|c: char| c == ',' || c.is_whitespace());
    s[..end.unwrap_or(s.len())].parse().ok()
}

impl Progress {
    pub fn new(expected: Option<usize>) -> Self {
        Self {
            expected,
            ..Self::default()
        }
    }

    /// Reads a further line.
    pub fn read(&mut self, line: &str) {
        let line = plain(line);
        let t = line.trim();
        if t.starts_with("*** ERROR") || t.starts_with("*** NOT PORTED") {
            self.in_error = true;
            self.error.get_or_insert_default();
            return;
        }
        if self.in_error {
            let e = self.error.get_or_insert_default();
            if t.is_empty() && !e.is_empty() {
                self.in_error = false;
            } else if e.len() < 4000 {
                if !e.is_empty() {
                    e.push('\n');
                }
                e.push_str(t);
            }
            return;
        }
        if t.starts_with("*** Warning") || t.starts_with("*** WARNING") {
            self.warnings += 1;
        }
        if let Some(rest) = t.strip_prefix("Time Step ") {
            self.solves.push(Solve {
                step: number(rest).unwrap_or(0.0) as usize,
                time: after(t, "time =").and_then(number).unwrap_or(0.0),
                dt: after(t, " dt =").and_then(number).unwrap_or(0.0),
                ..Solve::default()
            });
        } else if let Some(r) = after(t, "Nonlinear |R| =").and_then(number) {
            let first = t.starts_with("0 ");
            // a steady solve, or a further solve of the same step
            let last = self.solves.last();
            let new = match last {
                None => true,
                Some(s) => first && !s.nonlinear.is_empty(),
            };
            if new {
                let base = last.cloned().unwrap_or_default();
                self.solves.push(Solve {
                    nonlinear: Vec::new(),
                    linear: Vec::new(),
                    converged: None,
                    ..base
                });
            }
            if let Some(s) = self.solves.last_mut() {
                s.nonlinear.push(r);
                s.linear.push(0);
            }
        } else if t.contains(" Linear |R| =") {
            let n = number(t).unwrap_or(0.0) as usize;
            if let Some(l) = self.solves.last_mut().and_then(|s| s.linear.last_mut()) {
                *l = n;
            }
        } else if t.contains("Solve Converged!") {
            self.finish(true);
        } else if t.contains("Solve Did NOT Converge") {
            self.finish(false);
        }
    }
    fn finish(&mut self, ok: bool) {
        if let Some(s) = self.solves.last_mut() {
            s.converged = Some(ok);
        }
    }

    pub fn step(&self) -> usize {
        self.solves.last().map_or(0, |s| s.step)
    }
    /// Part that is done, between 0 and 1.
    pub fn fraction(&self) -> Option<f64> {
        let n = self.expected.filter(|&n| n > 0)?;
        Some((self.step() as f64 / n as f64).min(1.0))
    }
    /// All nonlinear residuals in a row, for a chart.
    pub fn residuals(&self) -> Vec<[f64; 2]> {
        let all = self.solves.iter().flat_map(|s| &s.nonlinear);
        all.enumerate().map(|(i, &r)| [i as f64, r]).collect()
    }
}

/// Time steps that an input asks for (`TimeStepEstimate.estimateTimeSteps`).
pub fn expected_steps(doc: &Document) -> Option<usize> {
    let real = |p: &str| doc.value(&format!("Executioner/{p}"))?.parse::<f64>().ok();
    if doc.class("Executioner")? != "Transient" {
        return Some(1);
    }
    let count = real("num_steps");
    let dt = real("dt").or_else(|| real("TimeStepper/dt"));
    let by_time = match (real("end_time"), dt) {
        (Some(end), Some(dt)) if dt > 0.0 => {
            let start = real("start_time").unwrap_or(0.0);
            Some(((end - start) / dt - 1e-9).ceil().max(0.0))
        }
        _ => None,
    };
    let n = match (count, by_time) {
        (Some(a), Some(b)) => a.min(b),
        (a, b) => a.or(b)?,
    };
    (0.0..1e9).contains(&n).then_some(n as usize)
}

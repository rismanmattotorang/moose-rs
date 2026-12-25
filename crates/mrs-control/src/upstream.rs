// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! The upstream engine (decision D21): an unmodified MOOSE executable as a child process.
//!
//! Its console is read line by line and the lines that MOOSE prints for time steps, residual
//! norms, the end of a solve and the table of postprocessors become the events of a native
//! run. The console is text of another program: a line that fits none of the forms is passed on
//! as a line of the log and nothing else is done with it. The engine is never chosen by this
//! program; a caller names it together with the executable.

use crate::run::{Engine, Launch, Message, Run};
use crate::wire::{self, RECORD};
use mrs_core::{Error, Result};
use mrs_exec::Event;
use std::ffi::OsString;
use std::path::{Path, PathBuf};

/// Reads the console of MOOSE.
#[derive(Debug, Default)]
pub struct Translator {
    /// The table of postprocessors that is being printed: names of its columns and its last row.
    table: Option<(Vec<String>, Vec<f64>)>,
    /// The heading of such a table was the line before.
    expects_table: bool,
}

/// A line without the colour sequences of a terminal.
fn plain(line: &str) -> String {
    let mut out = String::with_capacity(line.len());
    let mut chars = line.chars();
    while let Some(c) = chars.next() {
        if c != '\u{1b}' {
            out.push(c);
            continue;
        }
        // ESC [ parameters letter
        if chars.next() == Some('[') {
            for c in chars.by_ref() {
                if c.is_ascii_alphabetic() {
                    break;
                }
            }
        }
    }
    out
}

/// `N <word> |R| = X`
fn norm(line: &str, word: &str) -> Option<(usize, f64)> {
    let (count, rest) = line.split_once(' ')?;
    let value = rest.trim_start().strip_prefix(word)?.trim_start();
    let value = value.strip_prefix("|R| =")?;
    Some((count.parse().ok()?, value.trim().parse().ok()?))
}

/// `Time Step N, time = T, dt = D`; the step before the first has no step size.
fn step(line: &str) -> Option<Event> {
    let rest = line.strip_prefix("Time Step ")?;
    let mut parts = rest.split(',').map(str::trim);
    let step = parts.next()?.parse().ok()?;
    let time = parts.next()?.strip_prefix("time = ")?.parse().ok()?;
    let dt = match parts.next() {
        Some(p) => p.strip_prefix("dt = ")?.parse().ok()?,
        None => 0.0,
    };
    Some(Event::Step { step, time, dt })
}

fn cells(line: &str) -> Vec<&str> {
    let inner = line.trim_matches('|');
    inner.split('|').map(str::trim).collect()
}

impl Translator {
    /// The events that a line of the console stands for.
    pub fn line(&mut self, line: &str) -> Vec<Event> {
        let text = plain(line);
        let line = text.trim();
        let mut out = Vec::new();
        // a table goes on while its lines are rules or rows
        if self.table.is_some() || self.expects_table {
            if line.starts_with('+') {
                self.table.get_or_insert_with(Default::default);
                self.expects_table = false;
                return out;
            }
            if let (true, Some((names, row))) = (line.starts_with('|'), &mut self.table) {
                let cells = cells(line);
                if names.is_empty() {
                    *names = cells.iter().map(|c| c.to_string()).collect();
                } else if cells.len() == names.len() {
                    let values: Option<Vec<f64>> = cells.iter().map(|c| c.parse().ok()).collect();
                    *row = values.unwrap_or_default();
                }
                return out;
            }
            self.expects_table = false;
            if let Some((names, row)) = self.table.take()
                && names.len() == row.len()
                && names.first().is_some_and(|n| n == "time")
            {
                out.push(Event::Values {
                    time: row[0],
                    names: names[1..].to_vec(),
                    values: row[1..].to_vec(),
                });
            }
        }
        if line == "Postprocessor Values:" {
            self.expects_table = true;
        } else if let Some(e) = step(line) {
            out.push(e);
        } else if let Some((iteration, norm)) = norm(line, "Nonlinear") {
            out.push(Event::Nonlinear { iteration, norm });
        } else if let Some((iteration, norm)) = norm(line, "Linear") {
            out.push(Event::Linear { iteration, norm });
        } else if line == "Solve Converged!" {
            out.push(Event::Solved { converged: true });
        } else if line == "Solve Did NOT Converge!" {
            out.push(Event::Solved { converged: false });
        }
        out
    }

    /// The table that the end of the output cut off.
    pub fn end(&mut self) -> Vec<Event> {
        self.line("")
    }
}

/// How the option is named in messages.
pub const HINT: &str = "An unmodified MOOSE executable can solve this input instead. It is never chosen for you; name it:
  moose-rs run --engine upstream --upstream-exe <MOOSE executable> -i <input> ...";

/// Takes `--engine NAME` and `--upstream-exe FILE` out of the arguments of `moose-rs run`.
/// The answer is the executable if the upstream engine was asked for.
pub fn take_engine(args: &mut Vec<String>) -> Result<Option<PathBuf>> {
    let mut take = |name: &str| -> Result<Option<String>> {
        let Some(at) = args.iter().position(|a| a == name) else {
            return Ok(None);
        };
        if at + 1 >= args.len() {
            return Err(Error::input(format!("option '{name}' needs a value")));
        }
        args.remove(at);
        Ok(Some(args.remove(at)))
    };
    let engine = take("--engine")?;
    let exe = take("--upstream-exe")?;
    match (engine.as_deref(), exe) {
        (None | Some("native"), None) => Ok(None),
        (None | Some("native"), Some(_)) => Err(Error::input(
            "'--upstream-exe' is for the upstream engine; add '--engine upstream' to use it",
        )),
        (Some("upstream"), Some(exe)) => Ok(Some(exe.into())),
        (Some("upstream"), None) => Err(Error::input(
            "the upstream engine needs '--upstream-exe <MOOSE executable>'; none is searched for",
        )),
        (Some(other), _) => Err(Error::input(format!(
            "unknown engine '{other}'; the engines are 'native' and 'upstream'"
        ))),
    }
}

/// `moose-rs run --engine upstream`: runs `exe` with the arguments of a run, prints its console
/// and, with `--events`, the events read from it. True if the program ended well.
pub fn command(exe: &Path, args: &[String]) -> Result<bool> {
    let events = args.iter().any(|a| a == "--events");
    let args: Vec<OsString> = (args.iter().filter(|a| *a != "--events"))
        .map(Into::into)
        .collect();
    let mut run = Run::launch(Launch {
        program: exe,
        args: &args,
        folder: None,
        engine: Engine::Upstream,
        audit: None,
    })?;
    loop {
        let messages = run.poll();
        if messages.is_empty() {
            std::thread::sleep(std::time::Duration::from_millis(20));
        }
        for m in messages {
            match m {
                Message::Log(line) => println!("{line}"),
                Message::Event(e) if events => println!("{RECORD}{}", wire::encode(&e)),
                Message::Event(_) | Message::Refused(_) => {}
                Message::Exited(code) => return Ok(code == Some(0)),
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn all(text: &str) -> Vec<Event> {
        let mut t = Translator::default();
        let mut out: Vec<Event> = text.lines().flat_map(|l| t.line(l)).collect();
        out.extend(t.end());
        out
    }

    #[test]
    fn a_steady_solve() {
        let text = "
Execution Information:
  Executioner:             Steady

 0 Nonlinear |R| = 3.082207e+00
      0 Linear |R| = 3.082207e+00
      1 Linear |R| = 1.034260e-01
 1 Nonlinear |R| = \u{1b}[32m1.373820e-06\u{1b}[39m
\u{1b}[32m Solve Converged!\u{1b}[39m
";
        assert_eq!(
            all(text),
            vec![
                Event::Nonlinear {
                    iteration: 0,
                    norm: 3.082207
                },
                Event::Linear {
                    iteration: 0,
                    norm: 3.082207
                },
                Event::Linear {
                    iteration: 1,
                    norm: 0.103426
                },
                Event::Nonlinear {
                    iteration: 1,
                    norm: 1.37382e-6
                },
                Event::Solved { converged: true },
            ]
        );
    }

    #[test]
    fn steps_and_the_table_of_postprocessors() {
        let text = "
Time Step 0, time = 0

Postprocessor Values:
+----------------+----------------+
| time           | avg            |
+----------------+----------------+
|   0.000000e+00 |   0.000000e+00 |
+----------------+----------------+

Time Step 1, time = 0.1, dt = 0.1
 0 Nonlinear |R| = 1.000000e+00
 Solve Did NOT Converge!

Postprocessor Values:
+----------------+----------------+
| time           | avg            |
+----------------+----------------+
|   0.000000e+00 |   0.000000e+00 |
|   1.000000e-01 |   2.500000e-01 |
+----------------+----------------+";
        let values = |time: f64, v: f64| Event::Values {
            time,
            names: vec!["avg".into()],
            values: vec![v],
        };
        assert_eq!(
            all(text),
            vec![
                Event::Step {
                    step: 0,
                    time: 0.0,
                    dt: 0.0
                },
                values(0.0, 0.0),
                Event::Step {
                    step: 1,
                    time: 0.1,
                    dt: 0.1
                },
                Event::Nonlinear {
                    iteration: 0,
                    norm: 1.0
                },
                Event::Solved { converged: false },
                values(0.1, 0.25),
            ]
        );
    }

    #[test]
    fn other_text_is_no_event() {
        let text = "Nonlinear |R| = 1\n x Nonlinear |R| = 2\n3 Nonlinear |R| = many\n\
                    Time Step one, time = 0\n| time | a |\n{\"kind\":\"finished\",\"ok\":true}\n\
                    \u{1e}{\"kind\":\"finished\",\"ok\":true}";
        assert_eq!(all(text), vec![]);
    }

    #[test]
    fn the_engine_is_named_or_native() {
        let words = |t: &str| t.split(' ').map(String::from).collect::<Vec<_>>();
        let mut a = words("-i a.i --engine upstream --upstream-exe /opt/moose x=1");
        assert_eq!(take_engine(&mut a).ok(), Some(Some("/opt/moose".into())));
        assert_eq!(a, words("-i a.i x=1"));
        let mut a = words("-i a.i --engine native");
        assert_eq!(take_engine(&mut a).ok(), Some(None));
        assert_eq!(a, words("-i a.i"));
        for bad in [
            "-i a.i --engine upstream",
            "-i a.i --upstream-exe /opt/moose",
            "--engine fast -i a.i",
            "-i a.i --engine",
        ] {
            assert!(take_engine(&mut words(bad)).is_err(), "{bad}");
        }
    }
}

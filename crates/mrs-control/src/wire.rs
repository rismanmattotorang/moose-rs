// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Events and commands as text.
//!
//! A solver started with `--events` writes each event to its standard output as one record of
//! a JSON text sequence (RFC 7464): the record separator, a JSON object, a line feed. Lines
//! without the separator are its console. Commands are lines on its standard input.

use mrs_core::{Error, Result};
use mrs_exec::{Event, Requests, Watch};
use serde_json::{Value, json};
use std::io::{BufRead, Write};
use std::sync::Arc;

/// Starts a record of a JSON text sequence.
pub const RECORD: char = '\u{1e}';

/// What a panel may ask of a run. It is done when the present time step has ended.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Command {
    /// End the run after this step, with its final output.
    Stop,
    /// Write a checkpoint after this step.
    Checkpoint,
}

impl Command {
    pub fn word(self) -> &'static str {
        match self {
            Self::Stop => "stop",
            Self::Checkpoint => "checkpoint",
        }
    }
    pub fn parse(line: &str) -> Option<Self> {
        [Self::Stop, Self::Checkpoint]
            .into_iter()
            .find(|c| c.word() == line.trim())
    }
}

/// A number that JSON cannot hold becomes `null`.
fn real(v: &Value) -> f64 {
    v.as_f64().unwrap_or(f64::NAN)
}

/// One line, without separator and line feed.
pub fn encode(e: &Event) -> String {
    let v = match e {
        Event::Step { step, time, dt } => {
            json!({"kind": "step", "step": step, "time": time, "dt": dt})
        }
        Event::Nonlinear { iteration, norm } => {
            json!({"kind": "nonlinear", "iteration": iteration, "norm": norm})
        }
        Event::Linear { iteration, norm } => {
            json!({"kind": "linear", "iteration": iteration, "norm": norm})
        }
        Event::Solved { converged } => json!({"kind": "solved", "converged": converged}),
        Event::Values {
            time,
            names,
            values,
        } => json!({"kind": "values", "time": time, "names": names, "values": values}),
        Event::Contraction { factor } => json!({"kind": "contraction", "factor": factor}),
        Event::Finished { ok } => json!({"kind": "finished", "ok": ok}),
    };
    v.to_string()
}

/// Reads what [`encode`] wrote. The text comes from another process: anything that is not an
/// event is an error and is never acted on.
pub fn decode(line: &str) -> Result<Event> {
    let bad = |what: &str| Error::input(format!("event stream: {what}"));
    let v: Value = serde_json::from_str(line).map_err(|e| bad(&e.to_string()))?;
    let field = |name: &str| {
        v.get(name)
            .ok_or_else(|| bad(&format!("'{name}' is missing")))
    };
    let count = |name: &str| -> Result<usize> {
        let n = field(name)?.as_u64();
        n.and_then(|n| usize::try_from(n).ok())
            .ok_or_else(|| bad(&format!("'{name}' is not a count")))
    };
    let flag = |name: &str| -> Result<bool> {
        field(name)?
            .as_bool()
            .ok_or_else(|| bad(&format!("'{name}' is not a truth value")))
    };
    let kind = field("kind")?.as_str().unwrap_or_default().to_string();
    Ok(match kind.as_str() {
        "step" => Event::Step {
            step: count("step")?,
            time: real(field("time")?),
            dt: real(field("dt")?),
        },
        "nonlinear" => Event::Nonlinear {
            iteration: count("iteration")?,
            norm: real(field("norm")?),
        },
        "linear" => Event::Linear {
            iteration: count("iteration")?,
            norm: real(field("norm")?),
        },
        "solved" => Event::Solved {
            converged: flag("converged")?,
        },
        "values" => {
            let list = |name: &str| -> Result<&Vec<Value>> {
                field(name)?
                    .as_array()
                    .ok_or_else(|| bad(&format!("'{name}' is not a list")))
            };
            let names: Vec<String> = (list("names")?.iter())
                .map(|n| n.as_str().unwrap_or_default().to_string())
                .collect();
            let values: Vec<f64> = list("values")?.iter().map(real).collect();
            if names.len() != values.len() {
                return Err(bad("names and values differ in number"));
            }
            Event::Values {
                time: real(field("time")?),
                names,
                values,
            }
        }
        "contraction" => Event::Contraction {
            factor: real(field("factor")?),
        },
        "finished" => Event::Finished { ok: flag("ok")? },
        other => return Err(bad(&format!("unknown kind '{other}'"))),
    })
}

/// Writes the events of a problem to the standard output.
#[derive(Debug, Default)]
pub struct Printer;

impl Watch for Printer {
    fn event(&self, e: Event) {
        // one write, so that a record is not torn by the console of another thread
        let line = format!("{RECORD}{}\n", encode(&e));
        let mut out = std::io::stdout().lock();
        let _ = out.write_all(line.as_bytes());
        let _ = out.flush();
    }
}

/// Reads commands from the standard input until it ends, on a thread of its own.
pub fn listen(requests: Arc<Requests>) {
    std::thread::spawn(move || {
        for line in std::io::stdin().lock().lines() {
            let Ok(line) = line else { break };
            match Command::parse(&line) {
                Some(Command::Stop) => requests.ask_stop(),
                Some(Command::Checkpoint) => requests.ask_checkpoint(),
                // input of this process is data: what is not a command is left alone
                None => {}
            }
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn events_survive_the_wire() {
        let all = [
            Event::Step {
                step: 3,
                time: 0.3,
                dt: 0.1,
            },
            Event::Nonlinear {
                iteration: 2,
                norm: 1.5e-7,
            },
            Event::Linear {
                iteration: 11,
                norm: 0.0,
            },
            Event::Solved { converged: false },
            Event::Values {
                time: 1.0,
                names: vec!["avg".into(), "a \"b\"\n".into()],
                values: vec![1.0 / 3.0, -2.0],
            },
            Event::Contraction { factor: 0.25 },
            Event::Finished { ok: true },
        ];
        for e in all {
            let line = encode(&e);
            assert!(!line.contains('\n'), "{line}");
            assert_eq!(decode(&line).expect("decodes"), e);
        }
    }

    #[test]
    fn a_norm_that_is_not_a_number_stays_one() {
        let e = Event::Nonlinear {
            iteration: 0,
            norm: f64::NAN,
        };
        match decode(&encode(&e)).expect("decodes") {
            Event::Nonlinear { norm, .. } => assert!(norm.is_nan()),
            other => panic!("{other:?}"),
        }
    }

    #[test]
    fn what_is_not_an_event_is_refused() {
        for text in [
            "",
            "stop",
            "{}",
            "{\"kind\":\"shell\",\"run\":\"rm\"}",
            "{\"kind\":\"step\",\"step\":-1,\"time\":0,\"dt\":1}",
            "{\"kind\":\"values\",\"time\":0,\"names\":[\"a\"],\"values\":[]}",
        ] {
            assert!(decode(text).is_err(), "{text}");
        }
    }

    #[test]
    fn commands_are_single_words() {
        assert_eq!(Command::parse(" stop \n"), Some(Command::Stop));
        assert_eq!(Command::parse("checkpoint"), Some(Command::Checkpoint));
        assert_eq!(Command::parse("stop now"), None);
    }
}

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! A solver as a child process.

use crate::wire::{self, Command, RECORD};
use mrs_core::{Error, Result};
use mrs_exec::Event;
use std::ffi::OsString;
use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::process::{Child, ChildStdin, Stdio};
use std::sync::mpsc::{Receiver, channel};

/// What a run tells.
#[derive(Clone, Debug, PartialEq)]
pub enum Message {
    Event(Event),
    /// A line of the console.
    Log(String),
    /// A record that is not an event, with the reason.
    Refused(String),
    /// The process ended; nothing follows.
    Exited(Option<i32>),
}

/// A running solver.
pub struct Run {
    child: Child,
    stdin: Option<ChildStdin>,
    messages: Receiver<Message>,
    audit: Option<PathBuf>,
    ended: bool,
    readers: Vec<std::thread::JoinHandle<()>>,
}

impl Run {
    /// Starts `program` with `args` and `--events`. Commands sent later are appended to the
    /// file `audit`, if one is given.
    pub fn start(program: &Path, args: &[OsString], audit: Option<PathBuf>) -> Result<Self> {
        let failed =
            |e: std::io::Error| Error::input(format!("cannot start '{}': {e}", program.display()));
        let mut child = std::process::Command::new(program)
            .args(args)
            .arg("--events")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .map_err(failed)?;
        let (tx, messages) = channel();
        let out = child.stdout.take();
        let err = child.stderr.take();
        let errors = tx.clone();
        let mut readers = Vec::new();
        if let Some(err) = err {
            readers.push(std::thread::spawn(move || {
                for line in BufReader::new(err).lines().map_while(|l| l.ok()) {
                    if errors.send(Message::Log(line)).is_err() {
                        break;
                    }
                }
            }));
        }
        if let Some(out) = out {
            readers.push(std::thread::spawn(move || {
                let mut out = BufReader::new(out);
                let mut bytes = Vec::new();
                // the console may hold bytes that are not text
                while out.read_until(b'\n', &mut bytes).is_ok_and(|n| n > 0) {
                    let line = String::from_utf8_lossy(&bytes);
                    let line = line.trim_end_matches(['\n', '\r']);
                    if tx.send(read_line(line)).is_err() {
                        break;
                    }
                    bytes.clear();
                }
            }));
        }
        Ok(Self {
            stdin: child.stdin.take(),
            child,
            messages,
            audit,
            ended: false,
            readers,
        })
    }

    /// Messages that arrived since the last call. After the process has ended and all its
    /// output is read, the last one is [`Message::Exited`].
    pub fn poll(&mut self) -> Vec<Message> {
        let mut out: Vec<Message> = self.messages.try_iter().collect();
        if self.ended {
            return out;
        }
        if let Ok(Some(status)) = self.child.try_wait() {
            // what the readers still hold comes first; a grandchild may keep a pipe open
            for _ in 0..100 {
                if self.readers.iter().all(|r| r.is_finished()) {
                    break;
                }
                std::thread::sleep(std::time::Duration::from_millis(20));
            }
            out.extend(self.messages.try_iter());
            self.stdin = None;
            if !std::mem::replace(&mut self.ended, true) {
                out.push(Message::Exited(status.code()));
            }
        }
        out
    }

    /// Asks the solver for something at the end of its present step.
    pub fn send(&mut self, c: Command) -> Result<()> {
        let failed = |e: std::io::Error| Error::input(format!("cannot reach the solver: {e}"));
        let Some(stdin) = &mut self.stdin else {
            return Err(Error::input("the solver has ended"));
        };
        if let Some(file) = &self.audit {
            let now = std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map_or(0, |d| d.as_secs());
            let mut f = std::fs::OpenOptions::new()
                .create(true)
                .append(true)
                .open(file)
                .map_err(failed)?;
            writeln!(f, "{now} process {} {}", self.child.id(), c.word()).map_err(failed)?;
        }
        writeln!(stdin, "{}", c.word()).map_err(failed)?;
        stdin.flush().map_err(failed)
    }

    /// Ends the process now and waits for it.
    pub fn kill(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}

impl Drop for Run {
    fn drop(&mut self) {
        // a solver without its panel would run on unseen
        if matches!(self.child.try_wait(), Ok(None)) {
            self.kill();
        }
    }
}

/// A line of a solver's standard output: an event, or a line of its console.
fn read_line(line: &str) -> Message {
    match line.strip_prefix(RECORD) {
        Some(record) => match wire::decode(record) {
            Ok(e) => Message::Event(e),
            Err(e) => Message::Refused(e.to_string()),
        },
        None => Message::Log(line.to_string()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn records_and_console_are_told_apart() {
        let e = Event::Solved { converged: true };
        let record = format!("{RECORD}{}", wire::encode(&e));
        assert_eq!(read_line(&record), Message::Event(e));
        assert_eq!(
            read_line(" Solve Converged!"),
            Message::Log(" Solve Converged!".into())
        );
        assert!(matches!(
            read_line("\u{1e}{\"kind\":1}"),
            Message::Refused(_)
        ));
    }

    /// A shell stands in for the solver: it writes an event and its console, and repeats what
    /// it is told.
    #[test]
    fn a_child_is_heard_and_told() {
        let dir = std::env::temp_dir().join(format!("mrs-control-{}", std::process::id()));
        std::fs::create_dir_all(&dir).expect("a directory");
        let audit = dir.join("audit.log");
        let script = "printf '\\036{\"kind\":\"finished\",\"ok\":true}\\n'; echo hello; read word; echo got $word";
        let args = ["-c".into(), script.into(), "sh".into()];
        let mut run = Run::start(Path::new("/bin/sh"), &args, Some(audit.clone())).expect("starts");
        run.send(Command::Stop).expect("sent");
        let mut all = Vec::new();
        for _ in 0..200 {
            all.extend(run.poll());
            if matches!(all.last(), Some(Message::Exited(_))) {
                break;
            }
            std::thread::sleep(std::time::Duration::from_millis(20));
        }
        assert_eq!(
            all,
            vec![
                Message::Event(Event::Finished { ok: true }),
                Message::Log("hello".into()),
                Message::Log("got stop".into()),
                Message::Exited(Some(0)),
            ]
        );
        let written = std::fs::read_to_string(&audit).expect("an audit log");
        assert!(written.trim_end().ends_with(" stop"), "{written}");
        assert!(run.send(Command::Stop).is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }
}

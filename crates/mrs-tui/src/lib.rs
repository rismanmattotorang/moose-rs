// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Terminal panel of one run (`SPECS.md` §19.3).
//!
//! The panel starts the solver as a child ([`mrs_control::Run`]) and redraws on a fixed tick
//! from its events: residual history, step sizes, latest postprocessor values, the console
//! with a filter, and the observed contraction factor of a coupled iteration. Series are
//! reduced to the width of the chart by [`mrs_control::decimate`]. Keys send the commands of
//! the control plane, which the solver follows at the end of its present step.
//!
//! Not here yet: a list of several runs, and changes of controllable parameters.
//! The mouse is not used: every function is on a key, and `?` lists them.
#![forbid(unsafe_code)]

mod view;

use mrs_control::{Command, History, Run, State};
use mrs_core::{Error, Result};
use ratatui::crossterm::event::{self, Event, KeyCode, KeyEvent, KeyEventKind, KeyModifiers};
use std::ffi::OsString;
use std::path::{Path, PathBuf};
use std::time::Duration;

pub use view::draw;

/// Time between two drawings.
const TICK: Duration = Duration::from_millis(100);

/// What a key asks for beyond the panel itself.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Action {
    Send(Command),
    Quit,
}

/// State of the panel.
#[derive(Debug, Default)]
pub struct Panel {
    pub history: History,
    /// Title: the input of the run.
    pub title: String,
    /// Only lines of the console that contain this are shown.
    pub filter: String,
    /// The filter is being typed.
    pub typing: bool,
    /// Lines scrolled back from the newest.
    pub back: usize,
    /// Last thing the panel did, for the status line.
    pub notice: String,
    /// The window with the keys is open.
    pub help: bool,
}

impl Panel {
    /// Changes the panel for a key. Returns what is to be done outside of it.
    pub fn key(&mut self, k: KeyEvent) -> Option<Action> {
        if k.kind == KeyEventKind::Release {
            return None;
        }
        if k.modifiers.contains(KeyModifiers::CONTROL) && k.code == KeyCode::Char('c') {
            return Some(Action::Quit);
        }
        if self.help {
            // any key closes the window and does nothing else
            self.help = false;
            return None;
        }
        if self.typing {
            match k.code {
                KeyCode::Enter | KeyCode::Esc => self.typing = false,
                KeyCode::Backspace => {
                    self.filter.pop();
                }
                KeyCode::Char(c) => self.filter.push(c),
                _ => {}
            }
            self.back = 0;
            return None;
        }
        let running = self.history.state == State::Running;
        match k.code {
            KeyCode::Char('q') => return Some(Action::Quit),
            KeyCode::Char('s') if running => return Some(Action::Send(Command::Stop)),
            KeyCode::Char('c') if running => return Some(Action::Send(Command::Checkpoint)),
            KeyCode::Char('/') => self.typing = true,
            KeyCode::Char('?') => self.help = true,
            KeyCode::Up => self.back += 1,
            KeyCode::Down => self.back = self.back.saturating_sub(1),
            KeyCode::PageUp => self.back += 10,
            KeyCode::PageDown => self.back = self.back.saturating_sub(10),
            KeyCode::End => self.back = 0,
            _ => {}
        }
        None
    }
}

/// Runs `program` with `args` under the panel until the user leaves. True if the solver
/// finished well.
pub fn run(
    program: &Path,
    args: &[OsString],
    title: String,
    audit: Option<PathBuf>,
) -> Result<bool> {
    let io = |e: std::io::Error| Error::input(format!("terminal: {e}"));
    let mut solver = Run::start(program, args, audit)?;
    let mut panel = Panel {
        title,
        ..Panel::default()
    };
    let mut terminal = ratatui::try_init().map_err(io)?;
    let done = (|| -> Result<()> {
        loop {
            for m in solver.poll() {
                panel.history.apply(m);
            }
            terminal.draw(|f| draw(f, &panel)).map_err(io)?;
            if !event::poll(TICK).map_err(io)? {
                continue;
            }
            let Event::Key(k) = event::read().map_err(io)? else {
                continue;
            };
            match panel.key(k) {
                Some(Action::Quit) => return Ok(()),
                Some(Action::Send(c)) => {
                    panel.notice = match solver.send(c) {
                        Ok(()) => format!("asked: {} after this step", c.word()),
                        Err(e) => e.to_string(),
                    };
                }
                None => {}
            }
        }
    })();
    ratatui::restore();
    done?;
    Ok(panel.history.state == State::Finished { ok: true })
}

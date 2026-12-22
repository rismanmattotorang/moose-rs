// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Shared foundation types: source locations and the workspace error type.
#![forbid(unsafe_code)]

mod random;
pub use random::Random;

use std::fmt;
use std::sync::Arc;

/// The floating-point type of the authoritative solver state (`SPECS.md` §16).
pub type Real = f64;

/// Position in an input text (1-based line and column).
#[derive(Clone, Debug, PartialEq, Eq, Default)]
pub struct Loc {
    pub file: Arc<str>,
    pub line: u32,
    pub col: u32,
}

impl Loc {
    pub fn new(file: &Arc<str>, line: u32, col: u32) -> Self {
        Self {
            file: file.clone(),
            line,
            col,
        }
    }
    pub fn is_known(&self) -> bool {
        self.line > 0
    }
}

impl fmt::Display for Loc {
    /// MOOSE's `file:line.column` form.
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        // command line parameters have no place in a file
        if &*self.file == "CLI_ARGS" {
            return f.write_str("CLI_ARGS");
        }
        write!(f, "{}:{}.{}", self.file, self.line, self.col)
    }
}

/// What went wrong, so that callers (test runner, agents) can react without parsing text.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ErrorKind {
    /// The input text or its parameters are invalid.
    Input,
    /// The object, parameter or option exists upstream but is not ported yet (requirement N-10).
    NotPorted,
    /// The run itself failed: divergence, singular matrix, invalid state.
    Solve,
    /// The solution at hand cannot be used; a smaller step may avoid this.
    Step,
    /// File-system or format failure.
    Io,
}

/// An error with an optional input location.
#[derive(Clone, Debug)]
pub struct Error {
    pub kind: ErrorKind,
    pub message: String,
    pub loc: Option<Loc>,
}

pub type Result<T> = std::result::Result<T, Error>;

impl Error {
    pub fn new(kind: ErrorKind, message: impl Into<String>) -> Self {
        Self {
            kind,
            message: message.into(),
            loc: None,
        }
    }
    pub fn input(message: impl Into<String>) -> Self {
        Self::new(ErrorKind::Input, message)
    }
    pub fn not_ported(message: impl Into<String>) -> Self {
        Self::new(ErrorKind::NotPorted, message)
    }
    pub fn solve(message: impl Into<String>) -> Self {
        Self::new(ErrorKind::Solve, message)
    }
    pub fn io(message: impl Into<String>) -> Self {
        Self::new(ErrorKind::Io, message)
    }
    /// Attaches a location unless a more precise one is already present.
    pub fn at(mut self, loc: &Loc) -> Self {
        if self.loc.is_none() && loc.is_known() {
            self.loc = Some(loc.clone());
        }
        self
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if let Some(loc) = &self.loc {
            write!(f, "{loc}: ")?;
        }
        f.write_str(&self.message)
    }
}

impl std::error::Error for Error {}

impl From<std::io::Error> for Error {
    fn from(e: std::io::Error) -> Self {
        Self::io(e.to_string())
    }
}

/// A number as the C++ streams print it: six significant digits.
pub fn short(v: f64) -> String {
    let e = format!("{v:.5e}");
    match e
        .split_once('e')
        .and_then(|(m, x)| Some((m, x.parse::<i32>().ok()?)))
    {
        Some((_, x)) if (-4..6).contains(&x) => {
            let s = format!("{v:.*}", (5 - x) as usize);
            match s.contains('.') {
                true => s.trim_end_matches('0').trim_end_matches('.').to_string(),
                false => s,
            }
        }
        Some((m, x)) => {
            let m = m.trim_end_matches('0').trim_end_matches('.');
            let sign = if x < 0 { '-' } else { '+' };
            format!("{m}e{sign}{:02}", x.abs())
        }
        None => e,
    }
}

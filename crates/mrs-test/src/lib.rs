// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Runs MOOSE `tests` files unchanged against an executable and judges the results with the
//! rules of MOOSE's TestHarness, `exodiff` and `csvdiff.py`.
//!
//! The upstream tree is read-only: every spec directory is copied to a work directory first.
#![forbid(unsafe_code)]

pub mod compare;
mod run;
mod spec;

pub use run::{Config, Outcome, Record, run};
pub use spec::{Case, cases, shell_words};

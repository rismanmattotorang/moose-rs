// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Classes of one's own.
//!
//! The classes of moose-rs are entries of constant tables named `CLASSES`, one per source file
//! of `mrs-objects` and of each module. An application adds a table in the same form:
//!
//! 1. **The term.** A kernel is a type that implements [`Weak`]: at a quadrature point it
//!    gives what multiplies the test function (`Flux::source`) and what multiplies its
//!    gradient (`Flux::flux`). The body is written once for any [`Scalar`]; with dual numbers
//!    it gives the exact Jacobian, so none is coded by hand (invariant 3 of `CLAUDE.md`). It is
//!    straight arithmetic: no allocation, no trait objects, no recursion.
//! 2. **The parameters.** A function that returns the [`InputParameters`] of the class, with
//!    type, default and documentation of each; `variable`, `block` and the other parameters
//!    of the base are added by the framework.
//! 3. **The builder.** A function that reads the parameters from a [`Build`] at set-up and
//!    returns the term. Couplings and material properties are resolved here, once, and
//!    errors name the place in the input.
//! 4. **The entry.** `Class::new(name, Base::Kernel, parameters, Builder::Weak(builder))` in a
//!    `static` table, handed to [`register`] before an input is solved.
//!
//! Then [`solve`] runs an input in this process, or the application offers its own command
//! line. A class that is added this way is listed by [`classes`] and described by
//! [`parameters`] like any other.
//!
//! The service `moose-rs serve` starts the program `moose-rs`; to use classes of one's own
//! behind the service, build a program that registers them and then does what `moose-rs` does,
//! and name it with `--solver`.

pub use mrs_actions::Options;
pub use mrs_ad::Scalar;
pub use mrs_core::{Error, Result};
pub use mrs_exec::{Event, Watch};
pub use mrs_objects::{Base, Build, Builder, Class, Coupled, Ctx, Flux, Prop, Qp, Weak, WeakObj};
pub use mrs_params::{InputParameters, Ty};

use std::path::Path;
use std::sync::Arc;

/// Adds classes to those of the framework and its modules. A name that exists already is an
/// error: a class of MOOSE is never replaced.
pub fn register(classes: &'static [Class]) -> Result<()> {
    mrs_actions::register(classes)
}

/// The names of all classes, those that were added included.
pub fn classes() -> Vec<&'static str> {
    mrs_actions::ported_classes()
}

/// The declared parameters of a class.
pub fn parameters(class: &str) -> Option<InputParameters> {
    mrs_actions::schema(class)
}

/// Solves an input file in this process, with `Block/parameter=value` overrides. `watch`, if
/// given, is told the events of the run, as a panel would be.
pub fn solve(input: &Path, overrides: &[String], watch: Option<Arc<dyn Watch>>) -> Result<()> {
    let options = Options {
        overrides: overrides.to_vec(),
        ..Options::default()
    };
    let (root, used) = mrs_actions::load(&[input.to_path_buf()], &options.overrides)?;
    let (mut problem, executioner) = mrs_actions::build(&root, input, &options, &used)?;
    problem.watch = watch;
    let done = problem.run(&executioner);
    if let Some(w) = &problem.watch {
        w.event(Event::Finished { ok: done.is_ok() });
    }
    done
}

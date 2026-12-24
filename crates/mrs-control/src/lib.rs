// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Control plane (`SPECS.md` §19.1), first part: a run is a child process that reports typed
//! events and takes commands at safe points.
//!
//! * [`wire`]: the events of `mrs_exec` as lines of text, and the commands.
//! * [`Run`]: starts a solver, reads its events and its console, sends commands and records
//!   them in an audit log.
//! * [`History`]: what a panel shows of a run.
//! * [`decimate`]: series reduced for a display of given width without hiding an extreme.
//!
//! Not here yet: the registry of runs, the queue, the schema and field resources, and the
//! network interfaces (gRPC, WebSocket) of the specification.
#![forbid(unsafe_code)]

mod decimate;
mod history;
mod run;
pub mod wire;

pub use decimate::decimate;
pub use history::{History, State};
pub use run::{Message, Run};
pub use wire::Command;

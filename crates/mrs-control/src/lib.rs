// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Control plane (`SPECS.md` §19.1): runs are child processes that report typed events and take
//! commands at safe points; a registry queues them and a service offers them over HTTP.
//!
//! * [`wire`]: the events of `mrs_exec` as lines of text, and the commands.
//! * [`Run`]: starts a solver, reads its events and its console, sends commands and records
//!   them in an audit log.
//! * [`upstream`]: an unmodified MOOSE executable as the solver, its console read as events
//!   (decision D21).
//! * [`Registry`]: runs with identifier, state, folder and provenance, and their queue.
//! * [`service`]: the registry over HTTP on the loopback address (`moose-rs serve`).
//! * [`History`]: what a panel shows of a run.
//! * [`decimate`]: series reduced for a display of given width without hiding an extreme.
//!
//! Not here yet: the definition in gRPC with generated HTTP and MCP surfaces, the resources
//! for controls, fields and models, launchers for MPI and schedulers, budgets, and forks of a
//! run (`docs/SERVICE.md`).
#![forbid(unsafe_code)]

mod decimate;
mod history;
pub mod http;
pub mod registry;
mod run;
pub mod service;
pub mod sha256;
pub mod upstream;
pub mod wire;

pub use decimate::decimate;
pub use history::{History, State};
pub use registry::{Config, Info, Record, Registry, Request, Source, Status};
pub use run::{Engine, Launch, Message, Run};
pub use wire::Command;

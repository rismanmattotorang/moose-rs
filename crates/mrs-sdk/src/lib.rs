// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! For developers who build on moose-rs.
//!
//! * [`Client`]: a blocking client of the service `moose-rs serve` (`docs/SERVICE.md`). It makes
//!   runs, follows their events, waits for them, fetches their result files and reads the
//!   schema. It needs no asynchronous runtime.
//! * [`extend`]: how an application adds classes of its own to those of the framework and
//!   solves inputs that use them; `examples/own_kernel.rs` is a complete one.
//!
//! ```no_run
//! use mrs_sdk::{Client, Request};
//! let service = Client::start(".".as_ref(), &Default::default())?;
//! let run = service.create(&Request::file("examples/heat_block.i"))?;
//! for record in service.events(&run.id, 0)? {
//!     println!("{}", record?.data());
//! }
//! let table = service.csv(&run.id, "heat_block_out.csv")?;
//! println!("{:?}", table.column("T_max"));
//! # Ok::<(), mrs_sdk::Error>(())
//! ```
#![forbid(unsafe_code)]

mod client;
pub mod extend;

pub use client::{Client, Error, Events, Result, Start, Table};
pub use mrs_control::registry::{Body, FileEntry, Request, Source};
pub use mrs_control::{Engine, Info, Record, Status};
pub use mrs_exec::Event;

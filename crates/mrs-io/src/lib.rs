// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! File formats: Exodus II on the classic NetCDF container, CSV tables, surfaces
//! in STL files, and checkpoints.
//!
//! The container is implemented here, without the NetCDF C library: the classic format is a
//! small documented layout, and all but two of the 6,694 reference files of MOOSE use it.
#![forbid(unsafe_code)]

pub mod csv;
mod exodus;
pub mod netcdf;
pub mod stl;
mod store;

pub use exodus::{Block, Exodus, Results, Set, SideSet, Writer};
pub use store::{Store, mesh_of, sealed, store_mesh};

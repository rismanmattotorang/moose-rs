// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Everything the graphical front end knows, without a toolkit, a network or a process, so that
//! the desktop program and the browser behave alike and all of it is tested without a window.
#![forbid(unsafe_code)]

pub mod camera;
pub mod chart;
pub mod check;
pub mod colour;
pub mod compare;
pub mod document;
pub mod field;
pub mod form;
pub mod png;
pub mod progress;
pub mod protocol;
pub mod render;
pub mod study;
pub mod syntax;

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Objects of the heat transfer module, ported from `modules/heat_transfer`: conduction, storage,
//! convection, radiation to a body and in enclosures, gaps, Joule heating, and
//! interfaces.
//!
//! Not ported: gaps on moving meshes and with mortar elements, view factors by ray tracing, finite volumes,
//! the physics syntax, and the functor materials for gaps and for the P1 approximation.
#![forbid(unsafe_code)]

mod bcs;
mod cavity;
mod functors;
mod gaps;
mod interfaces;
mod kernels;
mod materials;
mod postprocessors;
mod shadow;

pub use gaps::p_gap_action;
use mrs_ad::Scalar;
use mrs_objects::{Class, Ctx, FunctionRef};
use mrs_params::InputParameters;

/// Every ported class of the module, in a fixed order.
pub const CLASSES: &[&[Class]] = &[
    kernels::CLASSES,
    bcs::CLASSES,
    gaps::CLASSES,
    interfaces::CLASSES,
    materials::CLASSES,
    postprocessors::CLASSES,
    cavity::CLASSES,
    shadow::CLASSES,
    functors::CLASSES,
];

fn none() -> InputParameters {
    InputParameters::new()
}

fn scale<T: Scalar>(g: [T; 3], s: T) -> [T; 3] {
    g.map(|x| x * s)
}

/// A function that takes the temperature in the place of the time.
fn of_temperature<T: Scalar>(f: &FunctionRef, c: &Ctx, t: T, p: &[f64; 3]) -> T {
    let at = Ctx { t: t.val(), ..*c };
    t.chain(f.value(&at, p), f.time_derivative(&at, p))
}
/// Derivative of such a function.
fn slope(f: &FunctionRef, c: &Ctx, t: f64, p: &[f64; 3]) -> f64 {
    f.time_derivative(&Ctx { t, ..*c }, p)
}

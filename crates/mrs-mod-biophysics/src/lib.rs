// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// It has no counterpart in MOOSE. Written by the Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Heat transfer in living tissue (`SPECS.md` section 17, requirement F-11): the bioheat
//! equation of Pennes, the damage integral of Arrhenius kinetics, the thermal dose CEM43, heat
//! deposited by light and by electromagnetic fields, and a table of tissue properties.
//!
//! The classes have no counterpart in MOOSE; names and parameters follow its conventions.
//! Temperatures are in kelvin, all other quantities in SI units. The equations, the sources of
//! every tabulated number and the verification cases are in `docs/BIOPHYSICS.md`.
//!
//! moose-rs is a simulation platform, not a medical device; what these objects compute is not
//! clinical evidence (`SPECS.md` 17.5).
//!
//! Not written: `OpticalDiffusion`, `AcousticHeatSource`, `BoneRemodeling`,
//! `HolzapfelGasserOgdenStress`, and properties that depend on temperature.
#![forbid(unsafe_code)]

mod kernels;
mod materials;
mod postprocessors;
mod tissue;

pub use tissue::{BLOOD, Measured, SOURCE, TISSUES, Tissue, perfusion_coefficient, tissue};

use mrs_objects::Class;
use mrs_params::InputParameters;

/// Every class of the module, in a fixed order.
pub const CLASSES: &[&[Class]] = &[
    kernels::CLASSES,
    materials::CLASSES,
    postprocessors::CLASSES,
];

/// Molar gas constant in J/(mol K); exact since the SI of 2019.
pub const GAS_CONSTANT: f64 = 8.314_462_618_153_24;
/// 37 degrees Celsius in kelvin: the arterial temperature by default.
pub const BODY_TEMPERATURE: f64 = 310.15;
/// 43 degrees Celsius in kelvin: the breakpoint of the thermal dose.
pub const BREAKPOINT: f64 = 316.15;

fn none() -> InputParameters {
    InputParameters::new()
}

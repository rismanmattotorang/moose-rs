// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// It has no counterpart in MOOSE. Written by the Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Transport of an active ingredient through layered skin (`SPECS.md` section 17, requirement
//! F-12): diffusion with partition between the layers, a finite dose in a vehicle film that
//! may dry, clearance in the dermis, and the read-outs of a permeation experiment.
//!
//! The unknown is the scaled concentration `u = c / K` of decision D17, with `K` the partition
//! coefficient of a layer against one reference phase, which is the vehicle. `u` is continuous
//! across the layers, so the jump of the concentration `c = K u` and the continuity of the
//! flux need no interface term. Concentrations are amounts per volume in any one unit of
//! amount (kg or mol); lengths in m, times in s.
//!
//! The classes have no counterpart in MOOSE; names and parameters follow its conventions. The
//! equations, sources and verification cases are in `docs/COSMETICS.md`.
//!
//! moose-rs is a simulation platform, not a medical device; what these objects compute is
//! neither clinical evidence nor a safety assessment (`SPECS.md` 17.5).
//!
//! Not written: `SkinLayerProperties` from a molecular model, `SkinLayerMechanics`, the
//! rheology laws, the `DryingFilm` action with a solvent that diffuses, `HairFiberMeshGenerator`.
#![forbid(unsafe_code)]

mod film;
mod kernels;
mod materials;
mod postprocessors;
mod potts_guy;

pub use potts_guy::{Estimate, Interval, PottsGuyError, Provenance, potts_guy_permeability};

use mrs_objects::Class;
use mrs_params::InputParameters;

/// Every class of the module, in a fixed order.
pub const CLASSES: &[&[Class]] = &[
    kernels::CLASSES,
    film::CLASSES,
    materials::CLASSES,
    postprocessors::CLASSES,
];

const D: &str = "diffusivity";
const K: &str = "partition_coefficient";
const K_DOC: &str =
    "Material property or number: partition coefficient of the layer against the reference phase.";

fn none() -> InputParameters {
    InputParameters::new()
}

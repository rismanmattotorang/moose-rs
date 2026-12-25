// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// It has no counterpart in MOOSE. Written by the Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Kernels of layered diffusion in the scaled concentration `u = c / K`:
//! `K du/dt - div(K D grad u) + K k u = 0`.
//!
//! Written once over a [`Scalar`]; the Jacobians are exact by forward-mode differentiation.

use crate::{D, K, K_DOC, none};
use mrs_ad::Scalar;
use mrs_core::Result;
use mrs_objects::{Aux, Base, Build, Builder, Class, Coupled, Ctx, Flux, Prop, Qp, Weak, WeakObj};
use mrs_params::{InputParameters, Ty};

type Obj = Result<Box<dyn WeakObj>>;

fn partition() -> InputParameters {
    none().def(K, Ty::Str, K, K_DOC)
}

/// `PartitionedDiffusion`: `(grad test, K D grad u)`.
///
/// `D` is the diffusivity of the layer in m^2/s, `K` its partition coefficient (no unit). The
/// flux of the amount is `-D grad c = -K D grad u`; it is continuous across layers because `u`
/// is one continuous variable.
///
/// Verification: two layers between `u = u_0` and `u = 0` carry the flux
/// `u_0 / (a/(K_1 D_1) + b/(K_2 D_2))` (`two_layers_with_a_partition_jump`).
struct Diffusion {
    u: Coupled,
    d: Prop,
    k: Prop,
}
impl Weak for Diffusion {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let kd = q.prop(self.k) * q.prop(self.d);
        Flux::flux(q.grad(self.u).map(|g| g * kd))
    }
}
fn p_diffusion() -> InputParameters {
    partition().def(
        D,
        Ty::Str,
        D,
        "Material property or number: diffusivity of the layer in m^2/s.",
    )
}
fn diffusion(b: &mut Build) -> Obj {
    Ok(Box::new(Diffusion {
        u: b.variable()?,
        d: b.prop(D)?,
        k: b.prop(K)?,
    }))
}

/// `PartitionedTimeDerivative`: `(test, K du/dt)`, the rate of change of `c = K u`.
///
/// Verification: the lag time `L^2 / (6 D)` of a membrane (`lag_time_of_a_membrane`).
struct Storage {
    u: Coupled,
    k: Prop,
}
impl Weak for Storage {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(q.prop(self.k) * q.dot(self.u))
    }
}
fn storage(b: &mut Build) -> Obj {
    Ok(Box::new(Storage {
        u: b.variable()?,
        k: b.prop(K)?,
    }))
}

/// `ClearanceSink`: `(test, K k u)`, removal of the active at the rate `k c`, as by the blood
/// vessels of the dermis. `k` is the clearance rate in 1/s.
///
/// Verification: the amount that leaves the vehicle is found in the skin or was cleared
/// (`finite_dose_conserves_the_amount`).
struct Sink {
    u: Coupled,
    k: Prop,
    rate: Prop,
}
impl Weak for Sink {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(q.prop(self.k) * q.prop(self.rate) * q.val(self.u))
    }
}
pub(crate) const RATE: &str = "clearance_rate";
pub(crate) fn p_sink() -> InputParameters {
    partition().def(
        RATE,
        Ty::Str,
        RATE,
        "Material property or number: clearance rate in 1/s.",
    )
}
fn sink(b: &mut Build) -> Obj {
    Ok(Box::new(Sink {
        u: b.variable()?,
        k: b.prop(K)?,
        rate: b.prop(RATE)?,
    }))
}

/// `ConcentrationAux`: the concentration `c = K u` for output. It jumps between layers, so the
/// auxiliary variable should be constant on each element.
///
/// Verification: `two_layers_with_a_partition_jump`.
struct Concentration(Coupled, Prop);
impl Aux for Concentration {
    fn value(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        q.prop(self.1) * q.val(self.0)
    }
}
fn p_concentration() -> InputParameters {
    partition().req("scaled", Ty::Str, "The scaled concentration u = c / K.")
}
fn concentration(b: &mut Build) -> Result<Box<dyn Aux>> {
    Ok(Box::new(Concentration(b.coupled("scaled")?, b.prop(K)?)))
}

const fn k(
    name: &'static str,
    params: fn() -> InputParameters,
    build: fn(&mut Build) -> Obj,
) -> Class {
    Class::new(name, Base::Kernel, params, Builder::Weak(build))
}
pub(crate) const CLASSES: &[Class] = &[
    k("PartitionedDiffusion", p_diffusion, diffusion),
    k("PartitionedTimeDerivative", partition, storage).timed(),
    k("ClearanceSink", p_sink, sink),
    Class::new(
        "ConcentrationAux",
        Base::AuxKernel,
        p_concentration,
        Builder::Aux(concentration),
    ),
];

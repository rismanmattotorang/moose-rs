// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// It has no counterpart in MOOSE. Written by the Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Read-outs of a permeation experiment: amounts, fluxes, and the lag time.

use crate::film::{own_slot, runs_every_step};
use crate::kernels::{RATE, p_sink};
use crate::{D, K, K_DOC, none};
use mrs_core::{Error, Result};
use mrs_objects::{
    Base, Build, Builder, Class, Coupled, Ctx, General, Postprocessor, Prop, Qp, Reduce, Sampler,
};
use mrs_params::{InputParameters, Ty};

type R = Result<Postprocessor>;

fn p_var() -> InputParameters {
    none()
        .req("variable", Ty::Str, "The scaled concentration u = c / K.")
        .def(K, Ty::Str, K, K_DOC)
}

/// `LayerMass`: the amount `int K u dV` in the blocks of the object.
///
/// Verification: `finite_dose_conserves_the_amount`.
struct Mass(Coupled, Prop);
impl Sampler for Mass {
    fn at(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        q.prop(self.1) * q.val(self.0)
    }
}
fn mass(b: &mut Build) -> R {
    let s = Mass(b.variable()?, b.prop(K)?);
    Ok(Postprocessor::Volume(Box::new(s), Reduce::Sum))
}

/// `ClearanceRate`: the amount per time `int K k u dV` that `ClearanceSink` removes.
struct Cleared(Coupled, Prop, Prop);
impl Sampler for Cleared {
    fn at(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        q.prop(self.1) * q.prop(self.2) * q.val(self.0)
    }
}
fn p_cleared() -> InputParameters {
    p_sink().req("variable", Ty::Str, "The scaled concentration u = c / K.")
}
fn cleared(b: &mut Build) -> R {
    let s = Cleared(b.variable()?, b.prop(K)?, b.prop(RATE)?);
    Ok(Postprocessor::Volume(Box::new(s), Reduce::Sum))
}

/// `PermeationFlux`: the amount per time `int -K D grad u . n dS` that leaves through a
/// boundary. On a boundary of unit measure (a point in one dimension) it is the flux density.
///
/// Verification: `two_layers_with_a_partition_jump`.
struct Outflow(Coupled, Prop, Prop);
impl Sampler for Outflow {
    fn at(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        let g = q.grad(self.0);
        -q.prop(self.1) * q.prop(self.2) * (0..3).map(|k| g[k] * q.normal[k]).sum::<f64>()
    }
}
fn p_outflow() -> InputParameters {
    p_var().def(
        D,
        Ty::Str,
        D,
        "Material property or number: diffusivity of the layer in m^2/s.",
    )
}
fn outflow(b: &mut Build) -> R {
    let s = Outflow(b.variable()?, b.prop(K)?, b.prop(D)?);
    Ok(Postprocessor::Side(Box::new(s), Reduce::Sum))
}

/// `CumulativePermeation`: the amount `Q(t) = int_0^t F dtau` that has passed, where `F` is
/// another postprocessor: a `PermeationFlux` or a `ClearanceRate`. It advances by `dt F` with
/// the rate at the end of the step, as implicit Euler does, so that amounts balance exactly
/// with that integrator.
///
/// Verification: `finite_dose_conserves_the_amount`, `lag_time_of_a_membrane`.
fn p_cumulative() -> InputParameters {
    none()
        .req(
            "flux",
            Ty::Str,
            "Postprocessor that gives the amount per time.",
        )
        .set_default("execute_on", "INITIAL TIMESTEP_END")
}
fn cumulative(b: &mut Build) -> R {
    runs_every_step(b)?;
    let (rate, slot) = (b.pp("flux")?, own_slot(b)?);
    let f = move |c: &Ctx| {
        let old = c.pps_old.get(slot).copied().unwrap_or(0.0);
        Ok(match c.step {
            0 => 0.0,
            _ => old + c.dt * rate.get(c),
        })
    };
    Ok(Postprocessor::General(General::Of(Box::new(f))))
}

/// `PermeationLagTime`: `t - Q(t) / F(t)`, the time at which the tangent to the cumulative
/// amount crosses zero. Once the flux is steady this is the lag time, `L^2 / (6 D)` for a
/// membrane of thickness `L` that starts empty. It is zero while nothing has passed.
///
/// The lag time exists only for a flux that rises to a steady value. When the flux is falling,
/// as it does for a finite dose that drains, `Q / F` exceeds `t` and the expression is negative
/// and meaningless; the same holds for a flux that is zero or negative after something has
/// passed. In those cases the postprocessor stops the run with an error instead of reporting a
/// number.
///
/// Verification: `lag_time_of_a_membrane`.
fn p_lag() -> InputParameters {
    none()
        .req("flux", Ty::Str, "Postprocessor: amount per time, F.")
        .req(
            "cumulative",
            Ty::Str,
            "Postprocessor: cumulative amount, Q.",
        )
}
fn lag(b: &mut Build) -> R {
    let (rate, total) = (b.pp("flux")?, b.pp("cumulative")?);
    let f = move |c: &Ctx| {
        let (f, q) = (rate.get(c), total.get(c));
        if q == 0.0 {
            return Ok(0.0);
        }
        let refuse = |why: &str| {
            Error::input(format!(
                "PermeationLagTime: {why} (flux {f:.6e}, cumulative amount {q:.6e}, t = {}). \
                 A lag time exists only for a flux that rises to a steady value, not for a finite dose that drains.",
                c.t
            ))
        };
        if !(f > 0.0) || !f.is_finite() || !q.is_finite() {
            return Err(refuse(
                "the flux is not positive although an amount has passed",
            ));
        }
        let lag = c.t - q / f;
        // a falling flux makes Q/F larger than t; rounding alone is allowed a few ulps
        if lag < -1e-9 * c.t.abs().max(f64::MIN_POSITIVE) {
            return Err(refuse("the flux is falling"));
        }
        Ok(lag.max(0.0))
    };
    Ok(Postprocessor::General(General::Of(Box::new(f))))
}

const fn p(
    name: &'static str,
    params: fn() -> InputParameters,
    build: fn(&mut Build) -> R,
) -> Class {
    Class::new(
        name,
        Base::Postprocessor,
        params,
        Builder::Postprocessor(build),
    )
}
pub(crate) const CLASSES: &[Class] = &[
    p("LayerMass", p_var, mass),
    p("ClearanceRate", p_cleared, cleared),
    p("PermeationFlux", p_outflow, outflow),
    p("CumulativePermeation", p_cumulative, cumulative),
    p("PermeationLagTime", p_lag, lag),
];

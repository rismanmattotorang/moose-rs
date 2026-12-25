// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// It has no counterpart in MOOSE. Written by the Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! A finite dose: a well-mixed film of vehicle on the surface that loses the active to the
//! skin and its solvent to the air.
//!
//! The film holds the amount `M` per area and has the thickness `h(t)`, so its concentration is
//! `C_v = M / h`, or the solubility `S` if that is smaller (the excess has precipitated and
//! dissolves again as the film is depleted). The flux into the skin is `J = k_m (C_v - u)`
//! with the mass transfer coefficient `k_m` in m/s and the scaled concentration `u` at the
//! surface; the reference phase of the scaling is the vehicle. The amount obeys `dM/dt = -J`.
//!
//! One step of implicit Euler for the film is solved in closed form: with `a = dt k_m / h`,
//! `J = k_m (M_old / h - u) / (1 + a)` while the film that is left, `(M_old - dt J) / h`, stays
//! below the solubility and `J = k_m (S - u)` when it would not, and `M = M_old - dt J`; the
//! two meet where the film that is left is just saturated. The boundary condition and the postprocessor that keeps `M`
//! evaluate this one function, so what leaves the film enters the skin exactly.

use crate::none;
use mrs_ad::Scalar;
use mrs_core::Result;
use mrs_objects::{
    Base, Build, Builder, Class, Coupled, Ctx, Flux, Function, FunctionRef, Postprocessor, PpRef,
    Qp, Reduce, Sampler, Weak, WeakObj,
};
use mrs_params::{InputParameters, Ty};
use std::sync::Arc;

/// What the boundary condition and the postprocessor share.
struct Film {
    thickness: FunctionRef,
    transfer: f64,
    solubility: Option<f64>,
}
impl Film {
    /// Flux into the skin during the step that ends at the time of `c`.
    ///
    /// The film is saturated at the end of the step if the amount that is left after an
    /// unsaturated step still exceeds the solubility. Judging by the concentration at the start
    /// of the step is wrong when `a = dt k_m / h` is large: the unsaturated flux is damped by
    /// `1 + a`, the saturated one is not, so the flux would jump at the threshold and the film
    /// would lose more than the solubility allows it to hold back.
    fn flux<T: Scalar>(&self, c: &Ctx, p: &[f64; 3], old: f64, u: T) -> T {
        let h = self.thickness.value(c, p);
        // a thickness that is not positive has no flux; NaN stops the solve (diverged) where a
        // finite number of the wrong sign would be taken for a result
        if !(h > 0.0) {
            return T::cst(f64::NAN);
        }
        let unsaturated =
            (T::cst(old / h) - u) * (self.transfer / (1.0 + c.dt * self.transfer / h));
        match self.solubility {
            Some(s) if (old - c.dt * unsaturated.val()) / h > s => (T::cst(s) - u) * self.transfer,
            _ => unsaturated,
        }
    }
}
fn p_film() -> InputParameters {
    none()
        .req(
            "film_thickness",
            Ty::Str,
            "Function or number: thickness of the vehicle film in m. It must stay positive.",
        )
        .req(
            "mass_transfer_coefficient",
            Ty::Real,
            "Mass transfer coefficient between film and skin surface in m/s.",
        )
        .opt(
            "solubility",
            Ty::Real,
            "Solubility of the active in the vehicle, in amount per m^3; the film is never saturated if it is not given.",
        )
}
fn film(b: &Build) -> Result<Film> {
    let transfer = b.p.real("mass_transfer_coefficient")?;
    if !(transfer > 0.0) {
        let text = "The value must be positive.";
        return Err(b.p.err("mass_transfer_coefficient", text));
    }
    let solubility = b.p.opt_real("solubility")?;
    if solubility.is_some_and(|s| !(s > 0.0)) {
        return Err(b.p.err("solubility", "The value must be positive."));
    }
    Ok(Film {
        thickness: b.function("film_thickness")?,
        transfer,
        solubility,
    })
}

/// `FiniteDoseBC`: the flux `J` of the module documentation into the skin, `(test, -J)`.
///
/// `vehicle_amount` names the `VehicleFilmAmount` postprocessor that keeps the amount in the
/// film; both objects must have the same film parameters (`[GlobalParams]` serves well).
///
/// Verification: `finite_dose_conserves_the_amount`.
struct Dose {
    u: Coupled,
    film: Film,
    amount: PpRef,
}
impl Weak for Dose {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        let old = self.amount.of(c.pps_old);
        Flux::source(-self.film.flux(c, &q.p, old, q.val(self.u)))
    }
}
fn p_dose() -> InputParameters {
    p_film().req(
        "vehicle_amount",
        Ty::Str,
        "The VehicleFilmAmount postprocessor of the same film.",
    )
}
fn dose(b: &mut Build) -> Result<Box<dyn WeakObj>> {
    Ok(Box::new(Dose {
        u: b.variable()?,
        film: film(b)?,
        amount: b.pp("vehicle_amount")?,
    }))
}

/// `VehicleFilmAmount`: the amount `M` of active per area that is left in the film, on the
/// boundary that carries the `FiniteDoseBC`. Its value at the start is `initial_amount`, the
/// applied dose. Where the surface concentration varies, the flux is averaged over the boundary.
///
/// It must run at the start and at the end of every step, which is its default.
///
/// Verification: `finite_dose_conserves_the_amount`.
struct Amount {
    u: Coupled,
    film: Film,
    initial: f64,
    slot: usize,
}
impl Sampler for Amount {
    fn at(&self, c: &Ctx, q: &Qp<f64>) -> f64 {
        if c.step == 0 {
            return self.initial;
        }
        let old = c.pps_old.get(self.slot).copied().unwrap_or(self.initial);
        old - c.dt * self.film.flux(c, &q.p, old, q.val(self.u))
    }
}
const RUNS: &str = "INITIAL TIMESTEP_END";
fn p_amount() -> InputParameters {
    p_film()
        .req(
            "variable",
            Ty::Str,
            "The scaled concentration that the film is in contact with.",
        )
        .req(
            "initial_amount",
            Ty::Real,
            "Applied dose: amount of active per area of skin, in amount per m^2.",
        )
        .set_default("execute_on", RUNS)
}
/// Slot of the value of the postprocessor that is being built.
pub(crate) fn own_slot(b: &Build) -> Result<usize> {
    let all = &b.env.postprocessors;
    all.iter().position(|n| *n == b.p.name).ok_or_else(|| {
        b.p.obj_err("The postprocessor reads its own earlier value, which has no place.")
    })
}
/// An object that keeps a history has to see the start and the end of every step.
pub(crate) fn runs_every_step(b: &Build) -> Result<()> {
    let on = b.p.strs("execute_on");
    let has = |w: &str| on.iter().any(|o| o.eq_ignore_ascii_case(w));
    match has("INITIAL") && has("TIMESTEP_END") {
        true => Ok(()),
        false => Err(b.p.err(
            "execute_on",
            "The object keeps a history and must run on INITIAL and TIMESTEP_END.",
        )),
    }
}
fn amount(b: &mut Build) -> Result<Postprocessor> {
    runs_every_step(b)?;
    let initial = b.p.real("initial_amount")?;
    if !(initial >= 0.0) {
        return Err(b.p.err("initial_amount", "The value must not be negative."));
    }
    let s = Amount {
        u: b.coupled("variable")?,
        film: film(b)?,
        initial,
        slot: own_slot(b)?,
    };
    Ok(Postprocessor::Side(Box::new(s), Reduce::Average))
}

/// `DryingFilmThickness`: thickness of a film whose solvent evaporates at a constant rate,
/// `h(t) = max(h_0 - (E / rho) t, phi h_0)`.
///
/// `h_0` is the thickness at `t = 0` in m, `E` the evaporation flux of the solvent in
/// kg/(m^2 s), `rho` its density in kg/m^3 and `phi` the volume fraction of the film that does
/// not evaporate, which is what remains. The model has no resistance in the film and no
/// dependence of `E` on its composition.
///
/// Verification: `drying_film_concentrates_and_conserves`.
struct Drying {
    start: f64,
    speed: f64,
    least: f64,
}
impl Function for Drying {
    fn value(&self, c: &Ctx, _: &[f64; 3]) -> f64 {
        (self.start - self.speed * c.t.max(0.0)).max(self.least)
    }
    fn time_derivative(&self, c: &Ctx, _: &[f64; 3]) -> f64 {
        match c.t >= 0.0 && self.start - self.speed * c.t > self.least {
            true => -self.speed,
            false => 0.0,
        }
    }
}
fn p_drying() -> InputParameters {
    none()
        .req(
            "initial_thickness",
            Ty::Real,
            "Thickness of the film at time zero, in m.",
        )
        .req(
            "evaporation_flux",
            Ty::Real,
            "Mass of solvent that evaporates per area and time, in kg/(m^2 s).",
        )
        .req(
            "solvent_density",
            Ty::Real,
            "Density of the solvent in kg/m^3.",
        )
        .req(
            "nonvolatile_fraction",
            Ty::Real,
            "Volume fraction of the film that does not evaporate, in (0, 1].",
        )
}
fn drying(b: &mut Build) -> Result<FunctionRef> {
    let positive = |name: &str| match b.p.real(name)? {
        v if v > 0.0 => Ok(v),
        _ => Err(b.p.err(name, "The value must be positive.")),
    };
    let start = positive("initial_thickness")?;
    let rho = positive("solvent_density")?;
    let flux = b.p.real("evaporation_flux")?;
    if !(flux >= 0.0) {
        return Err(b
            .p
            .err("evaporation_flux", "The value must not be negative."));
    }
    let rest = b.p.real("nonvolatile_fraction")?;
    if !(rest > 0.0 && rest <= 1.0) {
        let text = "The value must be in (0, 1].";
        return Err(b.p.err("nonvolatile_fraction", text));
    }
    Ok(Arc::new(Drying {
        start,
        speed: flux / rho,
        least: rest * start,
    }))
}

pub(crate) const CLASSES: &[Class] = &[
    Class::new(
        "FiniteDoseBC",
        Base::IntegratedBc,
        p_dose,
        Builder::Weak(dose),
    ),
    Class::new(
        "VehicleFilmAmount",
        Base::Postprocessor,
        p_amount,
        Builder::Postprocessor(amount),
    ),
    Class::new(
        "DryingFilmThickness",
        Base::Function,
        p_drying,
        Builder::Function(drying),
    ),
];

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// It has no counterpart in MOOSE. Written by the Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Materials: tissue properties from the table, and the states that record what heat has done
//! to the tissue.

use crate::tissue::{BLOOD, perfusion_coefficient, tissue};
use crate::{BREAKPOINT, GAS_CONSTANT, none};
use mrs_ad::Scalar;
use mrs_core::Result;
use mrs_objects::{Base, Build, Builder, Class, Coupled, Ctx, Material, MaterialObj, Prop, Qp};
use mrs_params::{InputParameters, Ty};

type R = Result<Box<dyn MaterialObj>>;

/// `TissueProperties`: constant properties of a tissue from the table in [`crate::TISSUES`].
///
/// Declares `thermal_conductivity` in W/(m K), `density` in kg/m^3, `specific_heat` in
/// J/(kg K), the perfusion coefficient `beta = rho_b c_b w` in W/(m^3 K) and `metabolic_heat`
/// in W/m^3. The last two follow from the heat transfer rate `w` in ml/(min kg) and the heat
/// generation rate `g` in W/kg of the source: `beta = rho_b c_b w rho 1e-6/60` and
/// `Q_m = g rho`. The averages of the source are used; its standard deviations are in the
/// table and in `docs/BIOPHYSICS.md`. The properties do not depend on temperature.
///
/// Verification: the unit test of the conversion, and `tissue_table_reaches_the_solver`.
struct Constants(Vec<f64>);
impl Material for Constants {
    fn eval<T: Scalar>(&self, _: &Ctx, _: &Qp<T>, out: &mut [T]) {
        for (o, v) in out.iter_mut().zip(&self.0) {
            *o = T::cst(*v);
        }
    }
}
fn p_tissue() -> InputParameters {
    none()
        .req(
            "tissue",
            Ty::Enum("MUSCLE LIVER FAT SKIN"),
            "Tissue of the IT'IS database, version 5.0, whose average properties are used.",
        )
        .def(
            "blood_density",
            Ty::Real,
            BLOOD.density.mean,
            "Density of blood in kg/m^3; the default is the average of the same database.",
        )
        .def(
            "blood_specific_heat",
            Ty::Real,
            BLOOD.specific_heat.mean,
            "Specific heat of blood in J/(kg K); the default is the average of the same database.",
        )
        .def(
            "perfusion_name",
            Ty::Str,
            "perfusion",
            "Name of the property that holds the perfusion coefficient, so that another material can change it.",
        )
}
fn tissue_properties(b: &mut Build) -> R {
    let name = b.p.option("tissue")?;
    let Some(t) = tissue(&name) else {
        return Err(b.p.err("tissue", "The tissue is not in the table."));
    };
    let blood = b.p.real("blood_density")? * b.p.real("blood_specific_heat")?;
    let rho = t.density.mean;
    b.declare("thermal_conductivity", 1)?;
    b.declare("density", 1)?;
    b.declare("specific_heat", 1)?;
    b.declare(&b.p.str("perfusion_name")?, 1)?;
    b.declare("metabolic_heat", 1)?;
    Ok(Box::new(Constants(vec![
        t.thermal_conductivity.mean,
        rho,
        t.specific_heat.mean,
        perfusion_coefficient(t.heat_transfer_rate.mean, rho, blood),
        t.heat_generation_rate.mean * rho,
    ])))
}

/// `ArrheniusDamage`: the damage integral
/// `Omega(t) = int_0^t A exp(-E_a / (R T)) dtau`.
///
/// `A` is the frequency factor in 1/s, `E_a` the activation energy in J/mol, `R` the molar gas
/// constant and `T` the temperature in K. Declares the stateful `damage_integral` (no unit),
/// `damage_fraction = 1 - exp(-Omega)` and `survival_fraction = exp(-Omega)`. The integral
/// advances by `dt A exp(-E_a / (R T))` with the temperature at the end of the step, which is
/// exact for a constant temperature and of first order in `dt` otherwise.
///
/// Verification: `Omega = A exp(-E_a/(R T)) t` at constant temperature
/// (`arrhenius_at_constant_temperature`).
struct Arrhenius {
    t: Coupled,
    /// Logarithm of the frequency factor.
    ln_a: f64,
    /// Activation energy over the gas constant, in K.
    theta: f64,
    old: Prop,
}
impl Material for Arrhenius {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>, out: &mut [T]) {
        let t = q.val(self.t);
        let mut omega = q.prop(self.old);
        if t.val() > 0.0 {
            omega += (T::cst(self.ln_a) - T::cst(self.theta) / t).exp() * c.dt;
        }
        let survival = (-omega).exp();
        out[0] = omega;
        out[1] = T::cst(1.0) - survival;
        out[2] = survival;
    }
    fn init(&self, _: &Ctx, _: &Qp<f64>, out: &mut [f64]) {
        out.copy_from_slice(&[0.0, 0.0, 1.0]);
    }
}
fn p_arrhenius() -> InputParameters {
    none()
        .req("temperature", Ty::Str, "Temperature in K.")
        .req("frequency_factor", Ty::Real, "Frequency factor A in 1/s.")
        .req(
            "activation_energy",
            Ty::Real,
            "Activation energy E_a in J/mol.",
        )
}
fn arrhenius(b: &mut Build) -> R {
    let a = b.p.real("frequency_factor")?;
    if !(a > 0.0) {
        return Err(b.p.err("frequency_factor", "The value must be positive."));
    }
    let e = b.p.real("activation_energy")?;
    if !(e >= 0.0) {
        return Err(b
            .p
            .err("activation_energy", "The value must not be negative."));
    }
    b.declare("damage_integral", 1)?;
    b.declare("damage_fraction", 1)?;
    b.declare("survival_fraction", 1)?;
    Ok(Box::new(Arrhenius {
        t: b.coupled("temperature")?,
        ln_a: a.ln(),
        theta: e / GAS_CONSTANT,
        old: b.prop_past("damage_integral", 0)?,
    }))
}

/// `ThermalDoseCEM43`: cumulative equivalent minutes at 43 degrees Celsius,
/// `CEM43(t) = int_0^t R^(T_b - T) dtau / 60 s` with `R = R_above` for `T >= T_b` and
/// `R = R_below` otherwise.
///
/// `T` is the temperature and `T_b` the breakpoint, both in K (a difference in K equals one in
/// degrees Celsius). Declares the stateful `cem43` in minutes. The dose advances with the
/// temperature at the end of the step.
///
/// Verification: `CEM43 = (t / 60 s) R^(T_b - T)` at constant temperature
/// (`cem43_at_constant_temperature`).
struct Dose {
    t: Coupled,
    breakpoint: f64,
    /// Logarithms of R above and below the breakpoint.
    ln_r: [f64; 2],
    old: Prop,
}
impl Material for Dose {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>, out: &mut [T]) {
        let t = q.val(self.t);
        let ln_r = self.ln_r[usize::from(t.val() < self.breakpoint)];
        let rate = ((T::cst(self.breakpoint) - t) * ln_r).exp();
        out[0] = q.prop(self.old) + rate * (c.dt / 60.0);
    }
    fn init(&self, _: &Ctx, _: &Qp<f64>, out: &mut [f64]) {
        out[0] = 0.0;
    }
}
fn p_dose() -> InputParameters {
    none()
        .req("temperature", Ty::Str, "Temperature in K.")
        .def(
            "breakpoint",
            Ty::Real,
            BREAKPOINT,
            "Breakpoint temperature in K; 43 degrees Celsius.",
        )
        .def(
            "r_above",
            Ty::Real,
            0.5,
            "Base R at and above the breakpoint (Sapareto and Dewey 1984).",
        )
        .def(
            "r_below",
            Ty::Real,
            0.25,
            "Base R below the breakpoint (Sapareto and Dewey 1984).",
        )
}
fn dose(b: &mut Build) -> R {
    let mut ln_r = [0.0; 2];
    for (k, name) in ["r_above", "r_below"].into_iter().enumerate() {
        let r = b.p.real(name)?;
        if !(r > 0.0 && r <= 1.0) {
            return Err(b.p.err(name, "The value must be in (0, 1]."));
        }
        ln_r[k] = r.ln();
    }
    b.declare("cem43", 1)?;
    Ok(Box::new(Dose {
        t: b.coupled("temperature")?,
        breakpoint: b.p.real("breakpoint")?,
        ln_r,
        old: b.prop_past("cem43", 0)?,
    }))
}

/// `PerfusionShutdown`: perfusion that stops where the tissue is damaged,
/// `beta = beta_0` where `damage_fraction < threshold` and `beta = 0` elsewhere.
///
/// Declares `perfusion` in W/(m^3 K). The damage fraction of the current step is used, so the
/// coupling of damage and temperature is implicit.
///
/// Verification: `perfusion_stops_where_tissue_is_damaged`.
struct Shutdown {
    baseline: Prop,
    damage: Prop,
    threshold: f64,
}
impl Material for Shutdown {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>, out: &mut [T]) {
        out[0] = match q.prop(self.damage).val() < self.threshold {
            true => q.prop(self.baseline),
            false => T::cst(0.0),
        };
    }
}
fn p_shutdown() -> InputParameters {
    none()
        .req(
            "baseline_perfusion",
            Ty::Str,
            "Material property or number: perfusion coefficient of undamaged tissue in W/(m^3 K).",
        )
        .def(
            "damage_fraction",
            Ty::Str,
            "damage_fraction",
            "Material property: fraction of damaged tissue.",
        )
        .req(
            "threshold",
            Ty::Real,
            "Damage fraction at and above which perfusion has stopped.",
        )
}
fn shutdown(b: &mut Build) -> R {
    b.declare("perfusion", 1)?;
    Ok(Box::new(Shutdown {
        baseline: b.prop("baseline_perfusion")?,
        damage: b.prop("damage_fraction")?,
        threshold: b.p.real("threshold")?,
    }))
}

const fn m(
    name: &'static str,
    params: fn() -> InputParameters,
    build: fn(&mut Build) -> R,
) -> Class {
    Class::new(name, Base::Material, params, Builder::Material(build))
}
pub(crate) const CLASSES: &[Class] = &[
    m("TissueProperties", p_tissue, tissue_properties),
    m("ArrheniusDamage", p_arrhenius, arrhenius),
    m("ThermalDoseCEM43", p_dose, dose),
    m("PerfusionShutdown", p_shutdown, shutdown),
];

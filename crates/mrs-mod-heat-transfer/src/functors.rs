// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Functor materials of the module (`src/functormaterials`), each a formula of other functors.

use mrs_core::Result;
use mrs_objects::{Base, Build, Builder, Class, Functor, combine};
use mrs_params::{InputParameters, Ty};

type Made = Result<Vec<(String, Functor)>>;

fn none() -> InputParameters {
    InputParameters::new()
}

/// `ChurchillChuHTCFunctorMaterial`: correlation for natural convection around a cylinder.
fn p_churchill() -> InputParameters {
    none()
        .req("Pr", Ty::Str, "Fluid Prandtl number functor")
        .req("Gr", Ty::Str, "Grashof number functor")
        .req(
            "k_fluid",
            Ty::Str,
            "Fluid thermal conductivity functor [W/(m-K)]",
        )
        .req("diameter", Ty::Real, "Cylinder diameter [m]")
        .req(
            "htc_name",
            Ty::Str,
            "Name to give the heat transfer coefficient functor material property",
        )
}
fn churchill(b: &mut Build) -> Made {
    let text = "(0.6 + 0.387*(a*b)^(1/6) / (1 + (0.559/a)^(9/16))^(8/27))^2 * c/d";
    let f = combine(b, text, &["Pr", "Gr", "k_fluid", "diameter"])?;
    Ok(vec![(b.p.str("htc_name")?, f)])
}

/// `ConvectionHeatFluxFunctorMaterial`.
fn p_flux() -> InputParameters {
    none()
        .req("htc", Ty::Str, "Heat transfer coefficient functor")
        .req("T_solid", Ty::Str, "Solid temperature functor")
        .req("T_fluid", Ty::Str, "Fluid temperature functor")
        .req(
            "heat_flux_name",
            Ty::Str,
            "Name to give the heat flux functor material property",
        )
}
fn flux(b: &mut Build) -> Made {
    let f = combine(b, "a*(b - c)", &["htc", "T_solid", "T_fluid"])?;
    Ok(vec![(b.p.str("heat_flux_name")?, f)])
}

/// `FinEfficiencyFunctorMaterial`.
fn p_fin() -> InputParameters {
    none()
        .req(
            "heat_transfer_coefficient",
            Ty::Str,
            "Heat transfer coefficient functor [W/(m^2-K)]",
        )
        .req(
            "thermal_conductivity",
            Ty::Str,
            "Thermal conductivity functor [W/(m-K)]",
        )
        .req("fin_height", Ty::Str, "Fin height functor [m]")
        .req(
            "fin_perimeter_area_ratio",
            Ty::Str,
            "Functor for the ratio of the fin perimeter to its cross-sectional area [1/m]",
        )
        .def(
            "fin_efficiency_name",
            Ty::Str,
            "fin_efficiency",
            "Name to give the fin efficiency functor material property",
        )
}
fn fin(b: &mut Build) -> Made {
    let params = [
        "heat_transfer_coefficient",
        "thermal_conductivity",
        "fin_height",
        "fin_perimeter_area_ratio",
    ];
    let f = combine(b, "m := sqrt(a*d/b)*c; tanh(m)/m", &params)?;
    Ok(vec![(b.p.str("fin_efficiency_name")?, f)])
}

/// `FinEnhancementFactorFunctorMaterial`.
fn p_factor() -> InputParameters {
    none()
        .req("fin_efficiency", Ty::Str, "Fin efficiency functor")
        .req(
            "fin_area_fraction",
            Ty::Str,
            "Functor for the fraction of the total surface area corresponding to fins",
        )
        .req(
            "area_increase_factor",
            Ty::Str,
            "Functor for the ratio of the total surface area with fins to the base surface area",
        )
        .def(
            "fin_enhancement_factor_name",
            Ty::Str,
            "fin_enhancement_factor",
            "Name to give the fin enhancement factor functor material property",
        )
}
fn factor(b: &mut Build) -> Made {
    let params = [
        "fin_efficiency",
        "fin_area_fraction",
        "area_increase_factor",
    ];
    let f = combine(b, "(1 - (1 - a)*b)*c", &params)?;
    Ok(vec![(b.p.str("fin_enhancement_factor_name")?, f)])
}

const fn f(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> Made) -> Class {
    Class::new(name, Base::FunctorMaterial, p, Builder::Functors(b))
}
pub(crate) const CLASSES: &[Class] = &[
    f("ChurchillChuHTCFunctorMaterial", p_churchill, churchill),
    f("ADChurchillChuHTCFunctorMaterial", p_churchill, churchill),
    f("ConvectionHeatFluxFunctorMaterial", p_flux, flux),
    f("ADConvectionHeatFluxFunctorMaterial", p_flux, flux),
    f("FinEfficiencyFunctorMaterial", p_fin, fin),
    f("ADFinEfficiencyFunctorMaterial", p_fin, fin),
    f("FinEnhancementFactorFunctorMaterial", p_factor, factor),
    f("ADFinEnhancementFactorFunctorMaterial", p_factor, factor),
];

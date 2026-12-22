// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Kernels, ported from `modules/heat_transfer/src/kernels`.

use crate::{none, scale};
use mrs_ad::Scalar;
use mrs_core::Result;
use mrs_objects::{Base, Build, Builder, Class, Coupled, Ctx, Flux, Prop, Qp, Weak, WeakObj};
use mrs_params::{InputParameters, Ty};

type Obj = Result<Box<dyn WeakObj>>;

const K: &str = "thermal_conductivity";
const JACOBIAN: &str =
    "Upstream derivative of the property; the Jacobian here is exact without it.";
const ARGS: &str = "Variables the property depends on; the Jacobian here is exact without them.";

/// `HeatConduction`, `ADHeatConduction`, `TrussHeatConduction`: (grad test, a k grad T).
struct Conduction {
    u: Coupled,
    k: Prop,
    area: Coupled,
}
impl Weak for Conduction {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::flux(scale(q.grad(self.u), q.prop(self.k) * q.val(self.area)))
    }
}
/// These kernels ask for the displaced mesh by default.
fn displaced() -> InputParameters {
    let doc = "Whether this object uses the displaced mesh, if there is one.";
    none().def("use_displaced_mesh", Ty::Bool, true, doc)
}
fn p_ad_conduction() -> InputParameters {
    let doc = "the name of the thermal conductivity material property";
    displaced().def(K, Ty::Str, K, doc)
}
fn p_conduction() -> InputParameters {
    let doc = "Property name of the thermal conductivity";
    displaced()
        .def(K, Ty::Str, K, doc)
        .def(
            "thermal_conductivity_dT",
            Ty::Str,
            "thermal_conductivity_dT",
            JACOBIAN,
        )
        .renamed("diffusion_coefficient", K)
        .renamed("diffusion_coefficient_dT", "thermal_conductivity_dT")
}
fn area(b: &Build) -> Result<Coupled> {
    if !b.p.declares("area") {
        return Ok(Coupled::Const(1.0));
    }
    if !b.p.is_set("area") {
        return Ok(Coupled::Const(0.0));
    }
    b.coupled("area")
}
fn conduction(b: &mut Build) -> Obj {
    Ok(Box::new(Conduction {
        u: b.variable()?,
        k: b.prop(K)?,
        area: area(b)?,
    }))
}
fn with_area(p: InputParameters) -> InputParameters {
    p.opt("area", Ty::Str, "Cross-sectional area of truss element")
}
fn p_truss() -> InputParameters {
    with_area(p_conduction())
}

/// `AnisoHeatConduction`: (grad test, K grad T) with a tensor K.
struct Anisotropic {
    u: Coupled,
    k: usize,
}
impl Weak for Anisotropic {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let (g, k) = (q.grad(self.u), &q.props[self.k..self.k + 9]);
        Flux::flux([0, 3, 6].map(|r| k[r] * g[0] + k[r + 1] * g[1] + k[r + 2] * g[2]))
    }
}
fn p_anisotropic() -> InputParameters {
    let doc = "Material property providing thermal conductivity of the material.";
    none().def(K, Ty::Str, K, doc)
}
fn anisotropic(b: &mut Build) -> Obj {
    let k = b.prop_slot(&b.p.str(K)?, 9)?;
    Ok(Box::new(Anisotropic {
        u: b.variable()?,
        k,
    }))
}

/// `HomogenizedHeatConduction`, `AnisoHomogenizedHeatConduction`: (grad test, column j of K).
struct Homogenized([Prop; 3]);
impl Weak for Homogenized {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::flux(self.0.map(|k| q.prop(k)))
    }
}
fn p_homogenized() -> InputParameters {
    none()
        .def(
            "diffusion_coefficient",
            Ty::Str,
            K,
            "The diffusion coefficient for the temperature gradient",
        )
        .req("component", Ty::Uint, "An integer corresponding to the direction the variable this kernel acts in. (0 for x, 1 for y, 2 for z)")
}
fn p_homogenized_isotropic() -> InputParameters {
    p_homogenized().range("component", "component < 3")
}
fn homogenized(b: &mut Build) -> Obj {
    let j = b.p.uint("component")?;
    let k = b.prop("diffusion_coefficient")?;
    let zero = Prop::Const(0.0);
    Ok(Box::new(Homogenized(
        [0, 1, 2].map(|i| if i == j { k } else { zero }),
    )))
}
fn aniso_homogenized(b: &mut Build) -> Obj {
    let j = b.p.uint("component")?;
    if j >= b.env.dim {
        return Err(b.p.err(
            "component",
            "Value is too large for the mesh dimension: 0, 1, 2 for 1D, 2D, 3D.",
        ));
    }
    let k = b.prop_slot(&b.p.str("diffusion_coefficient")?, 9)?;
    let dim = b.env.dim;
    let at = |i: usize| match i < dim {
        true => Prop::At(k + 3 * i + j),
        false => Prop::Const(0.0),
    };
    Ok(Box::new(Homogenized([0, 1, 2].map(at))))
}

/// Time derivative of the temperature times two properties and an area.
struct Storage {
    u: Coupled,
    c: Prop,
    rho: Prop,
    area: Coupled,
}
impl Weak for Storage {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(q.prop(self.c) * q.prop(self.rho) * q.dot(self.u) * q.val(self.area))
    }
}
fn storage(b: &mut Build, c: &str, rho: Option<&str>) -> Obj {
    Ok(Box::new(Storage {
        u: b.variable()?,
        c: b.prop(c)?,
        rho: rho.map_or(Ok(Prop::Const(1.0)), |r| b.prop(r))?,
        area: area(b)?,
    }))
}
fn lumping() -> InputParameters {
    displaced().only(&[("lumping", "false")])
}
fn p_ad_storage() -> InputParameters {
    displaced()
        .def(
            "specific_heat",
            Ty::Str,
            "specific_heat",
            "Property name of the specific heat material property",
        )
        .def(
            "density_name",
            Ty::Str,
            "density",
            "Property name of the density material property",
        )
}
fn p_storage() -> InputParameters {
    lumping()
        .plus(p_ad_storage())
        .opt("specific_heat_dT", Ty::Str, JACOBIAN)
        .opt("density_name_dT", Ty::Str, JACOBIAN)
}
fn p_truss_storage() -> InputParameters {
    with_area(p_storage())
}
fn heat_storage(b: &mut Build) -> Obj {
    storage(b, "specific_heat", Some("density_name"))
}
fn p_specific() -> InputParameters {
    lumping()
        .def(
            "specific_heat",
            Ty::Str,
            "specific_heat",
            "Property name of the specific heat material property",
        )
        .def(
            "density",
            Ty::Str,
            "density",
            "Property name of the density material property",
        )
        .opt("args", Ty::Strs, ARGS)
        .opt("coupled_variables", Ty::Strs, ARGS)
}
fn specific(b: &mut Build) -> Obj {
    storage(b, "specific_heat", Some("density"))
}
fn p_capacity() -> InputParameters {
    lumping()
        .def(
            "heat_capacity",
            Ty::Str,
            "heat_capacity",
            "Property name of the heat capacity material property",
        )
        .opt("args", Ty::Strs, ARGS)
        .opt("coupled_variables", Ty::Strs, ARGS)
}
fn capacity(b: &mut Build) -> Obj {
    storage(b, "heat_capacity", None)
}

/// `ADMatHeatSource`: (test, -s q).
struct Source(f64, Prop);
impl Weak for Source {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(q.prop(self.1) * -self.0)
    }
}
fn p_mat_source() -> InputParameters {
    none()
        .def(
            "scalar",
            Ty::Real,
            1.0,
            "Scalar multiplied by the body force term",
        )
        .def(
            "material_property",
            Ty::Str,
            1.0,
            "Material property describing the body force",
        )
}
fn mat_source(b: &mut Build) -> Obj {
    let s = b.p.real("scalar")?;
    Ok(Box::new(Source(s, b.prop("material_property")?)))
}

/// Joule heating from a potential: (test, -sigma |grad phi|^2).
struct Joule {
    potential: Coupled,
    sigma: Prop,
}
impl Weak for Joule {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let g = q.grad(self.potential);
        Flux::source(-(q.prop(self.sigma) * (g[0] * g[0] + g[1] * g[1] + g[2] * g[2])))
    }
}
pub(crate) const SIGMA: &str = "electrical_conductivity";
fn p_joule() -> InputParameters {
    mrs_objects::p_body_force()
        .opt("elec", Ty::Str, "Electric potential for joule heating.")
        .def(
            SIGMA,
            Ty::Str,
            SIGMA,
            "Material property providing electrical conductivity of the material.",
        )
        .opt("args", Ty::Strs, ARGS)
        .opt("coupled_variables", Ty::Strs, ARGS)
}
fn joule(b: &mut Build) -> Obj {
    b.deprecated("The non-AD version of JouleHeatingSource will be deprecated in the near future (10/01/2025) in favor of exclusively using the AD version of JouleHeatingSource, since the ADJouleHeatingSource can calculate both electrostatic and electromagnetic Joule heating.".into());
    Ok(Box::new(Joule {
        potential: match b.p.is_set("elec") {
            true => b.coupled("elec")?,
            false => Coupled::Const(0.0),
        },
        sigma: b.prop(SIGMA)?,
    }))
}
pub(crate) fn p_ad_joule() -> InputParameters {
    none()
        .opt(
            "elec",
            Ty::Str,
            "Electrostatic potential for joule heating.",
        )
        .def(
            "heating_term",
            Ty::Str,
            "electric_field_heating",
            "Material property providing the Joule heating.",
        )
        .def(
            SIGMA,
            Ty::Str,
            SIGMA,
            "Material property providing electrical conductivity of the material.",
        )
}
fn ad_joule(b: &mut Build) -> Obj {
    if !b.p.is_set("elec") {
        return Ok(Box::new(Source(1.0, b.prop("heating_term")?)));
    }
    b.deprecated("Directly coupling an electrostatic potential will be deprecated in the near future (10/01/2025). Please use the material object 'ElectromagneticHeatingMaterial' to couple either the electrostatic or electromagnetic field for Joule heating.".into());
    Ok(Box::new(Joule {
        potential: b.coupled("elec")?,
        sigma: b.prop(SIGMA)?,
    }))
}
fn p_heat_source() -> InputParameters {
    mrs_objects::p_body_force()
        .def(
            "value",
            Ty::Str,
            1.0,
            "Value of heat source. Multiplied by function if present.",
        )
        .def(
            "function",
            Ty::Str,
            1,
            "Function describing the volumetric heat source",
        )
}

const fn k(
    name: &'static str,
    params: fn() -> InputParameters,
    build: fn(&mut Build) -> Obj,
) -> Class {
    Class::new(name, Base::Kernel, params, Builder::Weak(build))
}
pub(crate) const CLASSES: &[Class] = &[
    k("HeatConduction", p_conduction, conduction),
    k("ADHeatConduction", p_ad_conduction, conduction),
    k("TrussHeatConduction", p_truss, conduction),
    k("AnisoHeatConduction", p_anisotropic, anisotropic),
    k(
        "HomogenizedHeatConduction",
        p_homogenized_isotropic,
        homogenized,
    ),
    k(
        "AnisoHomogenizedHeatConduction",
        p_homogenized,
        aniso_homogenized,
    ),
    k("HeatConductionTimeDerivative", p_storage, heat_storage).timed(),
    k("ADHeatConductionTimeDerivative", p_ad_storage, heat_storage).timed(),
    k(
        "TrussHeatConductionTimeDerivative",
        p_truss_storage,
        heat_storage,
    )
    .timed(),
    k("SpecificHeatConductionTimeDerivative", p_specific, specific).timed(),
    k("HeatCapacityConductionTimeDerivative", p_capacity, capacity).timed(),
    k("HeatSource", p_heat_source, mrs_objects::body_force),
    k("ADMatHeatSource", p_mat_source, mat_source),
    k("JouleHeatingSource", p_joule, joule),
    k("ADJouleHeatingSource", p_ad_joule, ad_joule),
];

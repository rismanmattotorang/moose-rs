// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Boundary conditions, ported from `modules/heat_transfer/src/bcs`.

use crate::{none, scale};
use mrs_ad::Scalar;
use mrs_core::Result;
use mrs_objects::{
    Base, Build, Builder, Class, Coupled, Ctx, Flux, FunctionRef, Functor, Prop, Qp, Weak, WeakObj,
};
use mrs_params::{InputParameters, Ty};

type Obj = Result<Box<dyn WeakObj>>;

/// `ConvectiveHeatFluxBC`, `ADConvectiveHeatFluxBC`: (test, h (T - T_inf)).
struct Convection {
    u: Coupled,
    far: Functor,
    h: Functor,
}
impl Weak for Convection {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(self.h.value(c, q) * (q.val(self.u) - self.far.value(c, q)))
    }
}
fn p_convection() -> InputParameters {
    none()
        .req(
            "T_infinity",
            Ty::Str,
            "Material property for far-field temperature",
        )
        .req(
            "heat_transfer_coefficient",
            Ty::Str,
            "Material property for heat transfer coefficient",
        )
        .def(
            "heat_transfer_coefficient_dT",
            Ty::Str,
            0,
            "Upstream derivative of the coefficient; the Jacobian here is exact without it.",
        )
}
fn convection(b: &mut Build) -> Obj {
    Ok(Box::new(Convection {
        u: b.variable()?,
        far: Functor::Prop(b.prop("T_infinity")?),
        h: Functor::Prop(b.prop("heat_transfer_coefficient")?),
    }))
}
fn p_ad_convection() -> InputParameters {
    none()
        .opt(
            "T_infinity",
            Ty::Str,
            "Material property for far-field temperature",
        )
        .opt(
            "heat_transfer_coefficient",
            Ty::Str,
            "Material property for heat transfer coefficient",
        )
        .opt(
            "T_infinity_functor",
            Ty::Str,
            "Functor for far-field temperature",
        )
        .opt(
            "heat_transfer_coefficient_functor",
            Ty::Str,
            "Functor for heat transfer coefficient",
        )
}
fn ad_convection(b: &mut Build) -> Obj {
    let [t, h] = ["T_infinity", "heat_transfer_coefficient"];
    let [tf, hf] = ["T_infinity_functor", "heat_transfer_coefficient_functor"];
    let given = |n: &str| b.p.is_set(n);
    let both = "Either material properties or functors should be specified for both T_infinity and the heat transfer coefficient";
    if given(t) || given(h) {
        for (n, wrong, text) in [
            (tf, given(tf), both),
            (hf, given(hf), both),
            (
                h,
                !given(h),
                "Heat transfer coefficient material property must be specified",
            ),
            (
                t,
                !given(t),
                "Far field temperature material property must be specified",
            ),
        ] {
            if wrong {
                return Err(b.p.err(n, text));
            }
        }
        return convection(b);
    }
    if !given(tf) && !given(hf) {
        let text = "Far field temperature and heat transfer coefficients must be specified";
        return Err(b.p.err(t, text));
    }
    if !given(hf) {
        return Err(b
            .p
            .err(hf, "Heat transfer coefficient functor must be specified"));
    }
    if !given(tf) {
        return Err(b
            .p
            .err(tf, "Far field temperature functor must be specified"));
    }
    Ok(Box::new(Convection {
        u: b.variable()?,
        far: b.functor(tf)?,
        h: b.functor(hf)?,
    }))
}

/// `ConvectiveFluxFunction`: (test, h (T - T_inf)) with functions; h may depend on T.
struct FunctionConvection {
    u: Coupled,
    far: FunctionRef,
    h: FunctionRef,
    of_temperature: bool,
}
impl Weak for FunctionConvection {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        let u = q.val(self.u);
        let h = match self.of_temperature {
            true => crate::of_temperature(&self.h, c, u, &[0.0; 3]),
            false => T::cst(self.h.value(c, &q.p)),
        };
        Flux::source(h * (u - self.far.value(c, &q.p)))
    }
}
fn p_function_convection() -> InputParameters {
    none()
        .req(
            "T_infinity",
            Ty::Str,
            "Function describing far-field temperature",
        )
        .req(
            "coefficient",
            Ty::Str,
            "Function describing heat transfer coefficient",
        )
        .def(
            "coefficient_function_type",
            Ty::Enum("TIME_AND_POSITION TEMPERATURE"),
            "TIME_AND_POSITION",
            "Type of function for heat transfer coefficient provided in 'coefficient' parameter",
        )
}
fn function_convection(b: &mut Build) -> Obj {
    Ok(Box::new(FunctionConvection {
        u: b.variable()?,
        far: b.function("T_infinity")?,
        h: b.function("coefficient")?,
        of_temperature: b.p.option("coefficient_function_type")? == "TEMPERATURE",
    }))
}

/// `CoupledConvectiveHeatFluxBC`, `CoupledConvectiveFlux`: (test, s sum_c a_c h_c (T - T_c)).
struct CoupledConvection {
    u: Coupled,
    scale: Coupled,
    parts: Vec<[Coupled; 3]>,
}
impl Weak for CoupledConvection {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let mut s = T::default();
        for &[a, h, t] in &self.parts {
            s += q.val(a) * q.val(h) * (q.val(self.u) - q.val(t));
        }
        Flux::source(s * q.val(self.scale))
    }
}
fn p_coupled_flux() -> InputParameters {
    none()
        .req("T_infinity", Ty::Str, "Field holding far-field temperature")
        .req("coefficient", Ty::Real, "Heat transfer coefficient")
}
fn coupled_flux(b: &mut Build) -> Obj {
    b.deprecated("CoupledConvectiveFlux boundary condition is deprecated, use CoupledConvectiveHeatFluxBC instead. To update your input file:\n  1. change type from `CoupledConvectiveFlux` to `CoupledConvectiveHeatFluxBC`\n  2. change `coefficient` parameter to `htc`.".into());
    let one = Coupled::Const(1.0);
    let h = Coupled::Const(b.p.real("coefficient")?);
    Ok(Box::new(CoupledConvection {
        u: b.variable()?,
        scale: one,
        parts: vec![[one, h, b.coupled("T_infinity")?]],
    }))
}
fn p_coupled_convection() -> InputParameters {
    none()
        .def(
            "scale_factor",
            Ty::Str,
            1,
            "Scale factor to multiply the heat flux with",
        )
        .def("alpha", Ty::Strs, 1, "Volume fraction of components")
        .req(
            "T_infinity",
            Ty::Strs,
            "Field holding far-field temperature",
        )
        .req("htc", Ty::Strs, "Heat transfer coefficient")
}
fn coupled_convection(b: &mut Build) -> Obj {
    let far = b.coupled_list("T_infinity")?;
    let of = |n: &str| -> Result<Vec<Coupled>> {
        let v = b.coupled_list(n)?;
        if v.len() != far.len() {
            return Err(b.p.err(n, "The number of coupled components does not match the number of `T_infinity` components."));
        }
        Ok(v)
    };
    let (alpha, htc) = (of("alpha")?, of("htc")?);
    Ok(Box::new(CoupledConvection {
        u: b.variable()?,
        scale: b.coupled("scale_factor")?,
        parts: (0..far.len()).map(|i| [alpha[i], htc[i], far[i]]).collect(),
    }))
}

/// Radiation to a body: (test, sigma e (T^4 - T_inf^4)).
struct Radiation {
    u: Coupled,
    /// Constant of Stefan and Boltzmann times the constant part of the coefficient.
    factor: f64,
    emissivity: Option<FunctionRef>,
    far: FunctionRef,
}
impl Weak for Radiation {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        let e = self.emissivity.as_ref().map_or(1.0, |f| f.value(c, &q.p));
        let u = q.val(self.u);
        let u2 = u * u;
        Flux::source((u2 * u2 - self.far.value(c, &q.p).powi(4)) * (self.factor * e))
    }
}
fn p_radiation() -> InputParameters {
    none()
        .def(
            "stefan_boltzmann_constant",
            Ty::Real,
            5.670367e-8,
            "The Stefan-Boltzmann constant.",
        )
        .req(
            "Tinfinity",
            Ty::Str,
            "Temperature of the body in radiative heat transfer.",
        )
}
fn p_function_radiation() -> InputParameters {
    p_radiation().req(
        "emissivity_function",
        Ty::Str,
        "Function describing emissivity for radiative boundary condition",
    )
}
fn function_radiation(b: &mut Build) -> Obj {
    Ok(Box::new(Radiation {
        u: b.variable()?,
        factor: b.p.real("stefan_boltzmann_constant")?,
        emissivity: Some(b.function("emissivity_function")?),
        far: b.function("Tinfinity")?,
    }))
}
fn p_cylinder() -> InputParameters {
    p_radiation()
        .req(
            "boundary_emissivity",
            Ty::Real,
            "Emissivity of the boundary.",
        )
        .def(
            "cylinder_emissivity",
            Ty::Real,
            1,
            "Emissivity of the cylinder in radiative heat transfer with the boundary.",
        )
        .req(
            "boundary_radius",
            Ty::Real,
            "Radius of the boundary approximated as cylinder.",
        )
        .req(
            "cylinder_radius",
            Ty::Real,
            "Radius of the cylinder on the outside of the boundary.",
        )
}
fn cylinder(b: &mut Build) -> Obj {
    let (eb, ec) = (
        b.p.real("boundary_emissivity")?,
        b.p.real("cylinder_emissivity")?,
    );
    let (rb, rc) = (b.p.real("boundary_radius")?, b.p.real("cylinder_radius")?);
    let e = eb * ec * rc / (ec * rc + eb * rb * (1.0 - ec));
    Ok(Box::new(Radiation {
        u: b.variable()?,
        factor: b.p.real("stefan_boltzmann_constant")? * e,
        emissivity: None,
        far: b.function("Tinfinity")?,
    }))
}

/// `DirectionalFluxBC`: a flux along a direction, on sides that face it.
struct Directional {
    direction: [f64; 3],
    f: FunctionRef,
}
impl Weak for Directional {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        let along: f64 = (0..3).map(|k| -self.direction[k] * q.normal[k]).sum();
        Flux::source(T::cst(-self.f.value(c, &q.p) * along.max(0.0)))
    }
}
fn p_directional() -> InputParameters {
    none()
        .def("function", Ty::Str, 1, "The function.")
        .req(
            "illumination_flux",
            Ty::Point,
            "Radiation direction and magnitude vector",
        )
        .unported(&["self_shadow_uo"])
}
fn directional(b: &mut Build) -> Obj {
    Ok(Box::new(Directional {
        direction: b.p.point("illumination_flux")?,
        f: b.function("function")?,
    }))
}

/// `GaussianEnergyFluxBC`: heat of a beam, (test, -2 P / (pi R^2) exp(-2 r^2 / R^2)).
struct Beam {
    power: f64,
    radius: f64,
    centre: [FunctionRef; 3],
}
impl Weak for Beam {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        let r2: f64 = (0..3)
            .map(|k| (q.p[k] - self.centre[k].value(c, &[0.0; 3])).powi(2))
            .sum();
        let s = self.radius * self.radius;
        let peak = 2.0 * self.power / (std::f64::consts::PI * s);
        Flux::source(T::cst(-peak * (-2.0 * r2 / s).exp()))
    }
}
fn p_beam() -> InputParameters {
    none()
        .req("P0", Ty::Real, "The total power of the beam.")
        .req("R", Ty::Real, "The radius at which the beam intensity falls to $1/e^2$ of its axis value.")
        .def("x_beam_coord", Ty::Str, 0, "The x coordinate of the center of the beam as a function of time. Note that we will pass the origin as the spatial argument to the function; any spatial dependence in the passed-in function will be ignored")
        .def("y_beam_coord", Ty::Str, 0, "The y coordinate of the center of the beam as a function of time.")
        .def("z_beam_coord", Ty::Str, 0, "The z coordinate of the center of the beam as a function of time.")
}
fn beam(b: &mut Build) -> Obj {
    Ok(Box::new(Beam {
        power: b.p.real("P0")?,
        radius: b.p.real("R")?,
        centre: [
            b.function("x_beam_coord")?,
            b.function("y_beam_coord")?,
            b.function("z_beam_coord")?,
        ],
    }))
}

/// `HeatConductionBC`: the diffusive flux through the boundary, (test, k grad T . n).
struct Through {
    u: Coupled,
    k: Prop,
}
impl Weak for Through {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let g = scale(q.grad(self.u), q.prop(self.k));
        Flux::source(g[0] * q.normal[0] + g[1] * q.normal[1] + g[2] * q.normal[2])
    }
}
fn through(b: &mut Build) -> Obj {
    Ok(Box::new(Through {
        u: b.variable()?,
        k: b.prop_named("thermal_conductivity")?,
    }))
}

const fn c(
    name: &'static str,
    params: fn() -> InputParameters,
    build: fn(&mut Build) -> Obj,
) -> Class {
    Class::new(name, Base::IntegratedBc, params, Builder::Weak(build))
}
pub(crate) const CLASSES: &[Class] = &[
    c("ConvectiveHeatFluxBC", p_convection, convection),
    c("ADConvectiveHeatFluxBC", p_ad_convection, ad_convection),
    c(
        "ConvectiveFluxFunction",
        p_function_convection,
        function_convection,
    ),
    c("CoupledConvectiveFlux", p_coupled_flux, coupled_flux),
    c(
        "CoupledConvectiveHeatFluxBC",
        p_coupled_convection,
        coupled_convection,
    ),
    c(
        "FunctionRadiativeBC",
        p_function_radiation,
        function_radiation,
    ),
    c(
        "ADFunctionRadiativeBC",
        p_function_radiation,
        function_radiation,
    ),
    c("InfiniteCylinderRadiativeBC", p_cylinder, cylinder),
    c("ADInfiniteCylinderRadiativeBC", p_cylinder, cylinder),
    c("DirectionalFluxBC", p_directional, directional),
    c("GaussianEnergyFluxBC", p_beam, beam),
    c("HeatConductionBC", none, through),
];

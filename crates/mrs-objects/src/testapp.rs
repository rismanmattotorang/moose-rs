// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Objects of MOOSE's own test application (`test/src`), which many upstream specs use, and
//! small framework objects of the same kind.

use crate::build::{Base, Build, Builder, Class};
use crate::functions::{Function, FunctionRef};
use crate::{Coupled, Ctx, Flux, Ic, Nodal, NodalObj, PpRef, Qp, Weak, WeakObj};
use mrs_ad::Scalar;
use mrs_core::Result;
use mrs_mesh::Point;
use mrs_params::{InputParameters, Ty};
use std::sync::Arc;

type Obj = Result<Box<dyn WeakObj>>;

fn none() -> InputParameters {
    InputParameters::new()
}
fn dot<T: Scalar>(a: [T; 3], b: [T; 3]) -> T {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// `InflowBC`: (test, c v . n).
struct Inflow(f64, Point);
impl Weak for Inflow {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(T::cst(self.0 * dot(self.1, q.normal)))
    }
}
fn p_inflow() -> InputParameters {
    none()
        .req("velocity", Ty::Point, "The velocity vector")
        .req("inlet_conc", Ty::Real, "The inlet concentration")
}
fn inflow(b: &mut Build) -> Obj {
    Ok(Box::new(Inflow(
        b.p.real("inlet_conc")?,
        b.p.point("velocity")?,
    )))
}

/// `GaussContForcing`: a Gaussian source cut off at three spreads.
struct Gauss {
    amplitude: f64,
    center: Point,
    spread: Point,
}
impl Weak for Gauss {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let d: Point = std::array::from_fn(|k| q.p[k] - self.center[k]);
        if (0..3).any(|k| d[k].abs() > 3.0 * self.spread[k]) {
            return Flux::default();
        }
        let e: f64 = (0..3)
            .map(|k| d[k] * d[k] / (2.0 * self.spread[k] * self.spread[k]))
            .sum();
        Flux::source(T::cst(-self.amplitude * (-e).exp()))
    }
}
fn p_gauss() -> InputParameters {
    let mut p = none().def("amplitude", Ty::Real, 1.0, "Aplitude of the bell curve");
    for (n, v) in [("x_center", 4.0), ("y_center", 6.0), ("z_center", 0.0)] {
        p = p.def(n, Ty::Real, v, "Center of the hump in this direction");
    }
    for n in ["x_spread", "y_spread", "z_spread"] {
        p = p.def(n, Ty::Real, 1.0, "Spread of the curve in this direction");
    }
    p
}
fn gauss(b: &mut Build) -> Obj {
    let p = b.p;
    Ok(Box::new(Gauss {
        amplitude: p.real("amplitude")?,
        center: [
            p.real("x_center")?,
            p.real("y_center")?,
            p.real("z_center")?,
        ],
        spread: [
            p.real("x_spread")?,
            p.real("y_spread")?,
            p.real("z_spread")?,
        ],
    }))
}

/// `ADCoupledValueTest`: (test, -v).
struct CoupledValue(Coupled);
impl Weak for CoupledValue {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(-q.val(self.0))
    }
}
fn p_coupled_value() -> InputParameters {
    none().def("v", Ty::Str, 2.0, "The coupled variable.")
}
fn coupled_value(b: &mut Build) -> Obj {
    Ok(Box::new(CoupledValue(b.coupled("v")?)))
}

/// `ADFluxDivergence`: (-grad test, flux).
struct FluxDivergence(usize);
impl Weak for FluxDivergence {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::flux([-q.props[self.0], -q.props[self.0 + 1], -q.props[self.0 + 2]])
    }
}
fn p_flux_divergence() -> InputParameters {
    none().def(
        "flux",
        Ty::Str,
        "flux",
        "Name of the flux vector material property",
    )
}
fn flux_divergence(b: &mut Build) -> Obj {
    let name = b.p.str("flux")?;
    Ok(Box::new(FluxDivergence(b.prop_slot(&name, 3)?)))
}

/// `WeakGradientBC`: (test, grad u . n).
struct WeakGradient(Coupled);
impl Weak for WeakGradient {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(dot(q.grad(self.0), q.normal.map(T::cst)))
    }
}
fn weak_gradient(b: &mut Build) -> Obj {
    Ok(Box::new(WeakGradient(b.variable()?)))
}

/// `PostprocessorNeumannBC`: (test, -pp).
struct PpNeumann(PpRef);
impl Weak for PpNeumann {
    fn eval<T: Scalar>(&self, c: &Ctx, _: &Qp<T>) -> Flux<T> {
        Flux::source(T::cst(-self.0.get(c)))
    }
}
fn p_pp_neumann() -> InputParameters {
    none().def(
        "postprocessor",
        Ty::Str,
        0.0,
        "The postprocessor to use for value of the gradient on the boundary.",
    )
}
fn pp_neumann(b: &mut Build) -> Obj {
    Ok(Box::new(PpNeumann(b.pp("postprocessor")?)))
}

/// Value that rises along a quarter sine from `from` to `to`.
struct Ramp {
    from: f64,
    to: f64,
    duration: f64,
}
impl Ramp {
    fn at(&self, t: f64) -> f64 {
        if t < self.duration {
            self.from
                + (self.to - self.from) * (0.5 / self.duration * std::f64::consts::PI * t).sin()
        } else {
            self.to
        }
    }
    fn read(p: &InputParameters) -> Result<Self> {
        Ok(Self {
            from: p.real("initial")?,
            to: p.real("final")?,
            duration: p.real("duration")?,
        })
    }
}
fn p_ramp() -> InputParameters {
    none()
        .def(
            "initial",
            Ty::Real,
            0.0,
            "The initial value of the gradient on the boundary",
        )
        .def(
            "final",
            Ty::Real,
            0.0,
            "The final value of the gradient on the boundary",
        )
        .def("duration", Ty::Real, 0.0, "The duration of the ramp")
}

/// `SinNeumannBC`: (test, -g(t)).
struct SinNeumann(Ramp);
impl Weak for SinNeumann {
    fn eval<T: Scalar>(&self, c: &Ctx, _: &Qp<T>) -> Flux<T> {
        Flux::source(T::cst(-self.0.at(c.t)))
    }
}
fn sin_neumann(b: &mut Build) -> Obj {
    Ok(Box::new(SinNeumann(Ramp::read(b.p)?)))
}

/// `ConvectiveFluxBC`: (test, r (u - g(t))).
struct ConvectiveFlux(Ramp, f64, Coupled);
impl Weak for ConvectiveFlux {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source((q.val(self.2) - self.0.at(c.t)) * self.1)
    }
}
fn p_convective() -> InputParameters {
    p_ramp()
        .set_default("initial", 500)
        .set_default("final", 500)
        .def("rate", Ty::Real, 7500, "Heat transfer rate")
}
fn convective(b: &mut Build) -> Obj {
    Ok(Box::new(ConvectiveFlux(
        Ramp::read(b.p)?,
        b.p.real("rate")?,
        b.variable()?,
    )))
}

/// `ADCoupledConvection`: (test, s grad v . grad u).
struct Convection(f64, Coupled, Coupled);
impl Weak for Convection {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(dot(q.grad(self.1), q.grad(self.2)) * self.0)
    }
}
fn p_convection() -> InputParameters {
    none().def("scale", Ty::Real, 1, "Scaling coefficient").req(
        "velocity_vector",
        Ty::Str,
        "Velocity Vector for the Convection ADKernel",
    )
}
fn convection(b: &mut Build) -> Obj {
    Ok(Box::new(Convection(
        b.p.real("scale")?,
        b.coupled("velocity_vector")?,
        b.variable()?,
    )))
}

/// `FuncCoefDiffusion`: (grad test, k grad u).
struct FuncCoef(FunctionRef, Coupled);
impl Weak for FuncCoef {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        let k = self.0.value(c, &q.p);
        Flux::flux(q.grad(self.1).map(|g| g * k))
    }
}
fn p_func_coef() -> InputParameters {
    none().def(
        "coef",
        Ty::Str,
        "0.5*x+0.5*y",
        "The function for conductivity",
    )
}
fn func_coef(b: &mut Build) -> Obj {
    Ok(Box::new(FuncCoef(b.function("coef")?, b.variable()?)))
}

/// `CoupledDirichletBC`: u + u^2 + v^2 - value.
struct CoupledDirichlet(Coupled, Coupled, f64);
impl Nodal for CoupledDirichlet {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> T {
        let (u, v) = (q.val(self.0), q.val(self.1));
        u + u * u + v * v - self.2
    }
    fn preset(&self, _: &Ctx, _: &Point) -> Option<f64> {
        Some(self.2)
    }
}
fn p_coupled_dirichlet() -> InputParameters {
    none()
        .req("value", Ty::Real, "Value of the BC")
        .req("v", Ty::Str, "The coupled variable")
        .ignored(&["preset"])
}
fn coupled_dirichlet(b: &mut Build) -> Result<Box<dyn NodalObj>> {
    Ok(Box::new(CoupledDirichlet(
        b.variable()?,
        b.coupled("v")?,
        b.p.real("value")?,
    )))
}

/// `PostprocessorFunction`.
struct PpFunction(PpRef);
impl Function for PpFunction {
    fn value(&self, c: &Ctx, _: &Point) -> f64 {
        self.0.get(c)
    }
}
fn p_pp_function() -> InputParameters {
    none().req(
        "pp",
        Ty::Str,
        "The name of the postprocessor you are trying to get.",
    )
}
fn pp_function(b: &mut Build) -> Result<FunctionRef> {
    Ok(Arc::new(PpFunction(b.pp("pp")?)))
}

/// `ZeroIC`.
struct Zero;
impl Ic for Zero {
    fn value(&self, _: &Ctx, _: &Point) -> f64 {
        0.0
    }
}
fn zero(_: &mut Build) -> Result<Box<dyn Ic>> {
    Ok(Box::new(Zero))
}

const fn kernel(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> Obj) -> Class {
    Class::new(name, Base::Kernel, p, Builder::Weak(b))
}
const fn side(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> Obj) -> Class {
    Class::new(name, Base::IntegratedBc, p, Builder::Weak(b))
}

pub(crate) const CLASSES: &[Class] = &[
    kernel("GaussContForcing", p_gauss, gauss),
    kernel("ADCoupledValueTest", p_coupled_value, coupled_value),
    kernel("ADFluxDivergence", p_flux_divergence, flux_divergence),
    kernel("ADCoupledConvection", p_convection, convection),
    kernel("FuncCoefDiffusion", p_func_coef, func_coef),
    side("InflowBC", p_inflow, inflow),
    side("WeakGradientBC", none, weak_gradient),
    side("PostprocessorNeumannBC", p_pp_neumann, pp_neumann),
    side("SinNeumannBC", p_ramp, sin_neumann),
    side("ConvectiveFluxBC", p_convective, convective),
    Class::new(
        "CoupledDirichletBC",
        Base::NodalBc,
        p_coupled_dirichlet,
        Builder::Nodal(coupled_dirichlet),
    ),
    Class::new(
        "PostprocessorFunction",
        Base::Function,
        p_pp_function,
        Builder::Function(pp_function),
    ),
    Class::new("ZeroIC", Base::Ic, none, Builder::Ic(zero)),
];

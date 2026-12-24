// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Objects of MOOSE's own test application (`test/src`), which many upstream specs use, and
//! small framework objects of the same kind.

use crate::build::{Base, Build, Builder, Class, Kind};
use crate::functions::{Function, FunctionRef};
use crate::{
    Coupled, Ctx, Flux, General, Ic, Material, MaterialObj, Nodal, NodalObj, Postprocessor, PpRef,
    Prop, Qp, Weak, WeakObj,
};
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
        Flux::source(dot(self.1.map(T::cst), q.outward()) * self.0)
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

/// `PReaction`: (test, c u^p).
struct PowerReaction(Coupled, f64, f64);
impl Weak for PowerReaction {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(q.val(self.0).pow(T::cst(self.2)) * self.1)
    }
}
fn p_power_reaction() -> InputParameters {
    none()
        .def("coefficient", Ty::Real, 1.0, "Coefficient of the term")
        .def("power", Ty::Real, 1.0, "Variable power")
}
fn power_reaction(b: &mut Build) -> Obj {
    let (c, p) = (b.p.real("coefficient")?, b.p.real("power")?);
    Ok(Box::new(PowerReaction(b.variable()?, c, p)))
}

/// `MassMatrix`: (test, rho u), which only counts in a matrix.
struct Mass(Coupled, Prop);
impl Weak for Mass {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(q.val(self.0) * q.prop(self.1).val())
    }
}
fn p_mass() -> InputParameters {
    none()
        .def(
            "density",
            Ty::Str,
            1,
            "The material property defining the density",
        )
        .set_default("matrix_only", "true")
}
fn mass(b: &mut Build) -> Obj {
    if !b.p.is_set("matrix_tags") && !b.p.is_set("extra_matrix_tags") {
        return Err(b
            .p
            .obj_err("One of 'matrix_tags' or 'extra_matrix_tags' must be provided"));
    }
    Ok(Box::new(Mass(b.variable()?, b.prop("density")?)))
}

/// `NanKernel`: diffusion that breaks at a given step.
struct Breaking(Coupled, usize);
impl Weak for Breaking {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        let k = if c.step >= self.1 { f64::INFINITY } else { 1.0 };
        Flux {
            flux: q.grad(self.0).map(|g| g * T::cst(k)),
            ..Flux::default()
        }
    }
}
fn p_breaking() -> InputParameters {
    none()
        .def(
            "timestep_to_nan",
            Ty::Uint,
            1,
            "The timestep at which the kernel will output a NaN",
        )
        .ignored(&["deprecated_default", "deprecated_no_default"])
}
fn breaking(b: &mut Build) -> Obj {
    Ok(Box::new(Breaking(
        b.variable()?,
        b.p.uint("timestep_to_nan")?,
    )))
}

/// `RestartDiffusion`: diffusion whose coefficient grows by one in every step, over all runs.
struct Growing(Coupled);
impl Weak for Growing {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        let k = T::cst(1.0 + (c.before + c.step) as f64);
        Flux {
            flux: q.grad(self.0).map(|g| g * k),
            ..Flux::default()
        }
    }
}
fn p_growing() -> InputParameters {
    // upstream reads it and does not use it
    none().ignored(&["coef"])
}
fn growing(b: &mut Build) -> Obj {
    Ok(Box::new(Growing(b.variable()?)))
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
        Flux::source(dot(q.grad(self.0), q.outward()))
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
        let k = q.func(c, &self.0);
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

/// `MatCoefDiffusion`: diffusion with a property that must exist wherever the kernel is.
struct MatCoef(Coupled, Prop);
impl Weak for MatCoef {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let k = q.prop(self.1);
        Flux::flux(q.grad(self.0).map(|g| g * k))
    }
}
fn p_mat_coef() -> InputParameters {
    none()
        .opt(
            "conductivity",
            Ty::Str,
            "the name of the material property for conductivity",
        )
        .def(
            "test",
            Ty::Enum("none=0 hasMaterialProperty=1"),
            "none",
            "Select the desired test",
        )
}
fn mat_coef(b: &mut Build) -> Obj {
    let name = b.p.str("conductivity")?;
    let by = b
        .env
        .materials
        .values()
        .filter(|m| m.properties.contains(&name));
    let blocks: Vec<i32> = by
        .filter(|m| !m.boundary)
        .flat_map(|m| m.blocks.clone())
        .collect();
    if b.p.option("test")?.starts_with("HASMATERIALPROPERTY") {
        let result = if blocks.is_empty() {
            "failed"
        } else {
            "passed"
        };
        return Err(b
            .p
            .obj_err(format_args!("hasMaterialProperty test {result}")));
    }
    let on = match &b.env.mesh {
        Some(m) => m.resolve_blocks(&b.p.strs("block"))?,
        None => Vec::new(),
    };
    if !on.iter().all(|i| blocks.contains(i)) {
        return Err(b.p.obj_err(format_args!(
            "The material property {name} is not defined on all blocks of the kernel"
        )));
    }
    Ok(Box::new(MatCoef(b.variable()?, b.prop("conductivity")?)))
}

/// `MMSDiffusion`: diffusion with the coefficient of a manufactured solution.
struct MmsDiffusion(Coupled, bool);
impl Weak for MmsDiffusion {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        let z = if self.1 { q.p[2] } else { 1.0 };
        let u = (std::f64::consts::PI * q.p[0] * q.p[1] * z * c.t).sin();
        Flux::flux(q.grad(self.0).map(|g| g * (u * u - 2.0 * u + 2.0)))
    }
}
fn mms_diffusion(b: &mut Build) -> Obj {
    Ok(Box::new(MmsDiffusion(b.variable()?, b.env.dim == 3)))
}

/// `EFieldAdvection`: -(grad test, s m E u).
struct EField(Coupled, [Coupled; 3], f64);
impl Weak for EField {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let u = q.val(self.0);
        Flux::flux(self.1.map(|e| -(q.val(e) * u * self.2)))
    }
}
fn p_efield() -> InputParameters {
    none()
        .def(
            "efield",
            Ty::Strs,
            "1 1 1",
            "The electric field responsible for charge advection",
        )
        .def(
            "charge",
            Ty::Enum("positive negative"),
            "positive",
            "Whether our primary variable is positive or negatively charged.",
        )
        .def("mobility", Ty::Real, 1, "The mobility of the charge")
}
fn efield(b: &mut Build) -> Obj {
    let given = b.components("efield")?;
    if given.len() < 3 {
        b.warn("You supplied less than 3 arguments for the default vector value for variable efield. Did you accidently leave something off? We are going to assign 0s, assuming this was intentional.".into());
    }
    let mut e = [Coupled::Const(0.0); 3];
    e.iter_mut().zip(given).for_each(|(e, c)| *e = c);
    let sign = if b.p.option("charge")? == "POSITIVE" {
        1.0
    } else {
        -1.0
    };
    Ok(Box::new(EField(
        b.variable()?,
        e,
        sign * b.p.real("mobility")?,
    )))
}

/// `DefaultPostprocessorDiffusion`: diffusion with a postprocessor as coefficient.
struct PpDiffusion(Coupled, PpRef);
impl Weak for PpDiffusion {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        let k = self.1.get(c);
        Flux::flux(q.grad(self.0).map(|g| g * k))
    }
}
fn p_pp_diffusion() -> InputParameters {
    none().def(
        "pps_name",
        Ty::Str,
        0.1,
        "The name of the postprocessor we are going to use",
    )
}
fn pp_diffusion(b: &mut Build) -> Obj {
    let k = b.pp("pps_name")?;
    Ok(Box::new(PpDiffusion(b.variable()?, k)))
}

/// `Advection0`: -(test, v . grad u) with a velocity linear in x and y.
struct Advection0(Coupled, [f64; 6]);
impl Weak for Advection0 {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let ([x, y, _], g) = (q.p, q.grad(self.0));
        let [a, b, c, d, e, f] = self.1;
        Flux::source(-(g[0] * (a + b * x + c * y) + g[1] * (d + e * x + f * y)))
    }
}
const VELOCITY: [&str; 6] = ["Au", "Bu", "Cu", "Av", "Bv", "Cv"];
fn p_advection0() -> InputParameters {
    (VELOCITY.into_iter()).fold(none(), |p, n| {
        p.def(n, Ty::Real, 1, "Coefficient of the velocity")
    })
}
fn advection0(b: &mut Build) -> Obj {
    let mut v = [0.0; 6];
    for (v, n) in v.iter_mut().zip(VELOCITY) {
        *v = b.p.real(n)?;
    }
    Ok(Box::new(Advection0(b.variable()?, v)))
}

/// `ValueTest`, `GenericValueTest`: (test, -u).
fn value_test(b: &mut Build) -> Obj {
    Ok(Box::new(CoupledValue(b.variable()?)))
}

/// `TypesMaterial`: constants of every tensor order.
struct Types(Vec<f64>);
impl Material for Types {
    fn eval<T: Scalar>(&self, _: &Ctx, _: &Qp<T>, out: &mut [T]) {
        out.iter_mut()
            .zip(&self.0)
            .for_each(|(o, &v)| *o = T::cst(v));
    }
}
/// `ADCoupledMaterial`: four times a variable, in two properties. MOOSE leaves the derivative of
/// the second one out.
struct FourTimes(Coupled);
impl Material for FourTimes {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>, out: &mut [T]) {
        out.fill(q.val(self.0) * 4.0);
    }
}
fn p_four_times() -> InputParameters {
    none()
        .req("coupled_var", Ty::Str, "A coupledvariable")
        .req(
            "ad_mat_prop",
            Ty::Str,
            "Name of the ad property this material defines",
        )
        .req(
            "regular_mat_prop",
            Ty::Str,
            "Name of the regular property this material defines",
        )
}
fn four_times(b: &mut Build) -> Result<Box<dyn MaterialObj>> {
    for n in ["ad_mat_prop", "regular_mat_prop"] {
        b.declare(&b.p.str(n)?, 1)?;
    }
    Ok(Box::new(FourTimes(b.coupled("coupled_var")?)))
}

fn p_types() -> InputParameters {
    none().def(
        "std_vec_prop_entry1",
        Ty::Real,
        8,
        "Select a custom entry for _std_vec_prop[_qp](1)",
    )
}
fn types(b: &mut Build) -> Result<Box<dyn MaterialObj>> {
    let entry = b.p.real("std_vec_prop_entry1")?;
    // digits of the index in base three, the last one with weight 0.1
    let tensor = |order: u32| -> Vec<f64> {
        (0..3usize.pow(order))
            .map(|n| {
                (0..order).fold(0.0, |s, k| {
                    let digit = (n / 3usize.pow(order - 1 - k) % 3) as f64;
                    if k + 1 == order {
                        s + 0.1 * digit
                    } else {
                        s + digit * 10f64.powi((order - 2 - k) as i32)
                    }
                })
            })
            .collect()
    };
    let mut all = Vec::new();
    for (name, v) in [
        ("real_prop", vec![1.0]),
        ("stdvec_prop", vec![9.0, entry]),
        ("realvec_prop", vec![6.0, 5.0, 4.0]),
        ("real_gradient_prop", vec![0.0, 1.0, 2.0]),
        (
            "tensor_prop",
            vec![11.0, 0.0, 0.0, 0.0, 22.0, 0.0, 0.0, 0.0, 33.0],
        ),
        ("rank_two_tensor_prop", tensor(2)),
        ("rank_three_tensor_prop", tensor(3)),
        ("rank_four_tensor_prop", tensor(4)),
    ] {
        b.declare(name, v.len())?;
        all.extend(v);
    }
    Ok(Box::new(Types(all)))
}

/// `TestPostprocessor`: values that depend on its own earlier values.
fn p_test_pp() -> InputParameters {
    none()
        .req(
            "test_type",
            Ty::Enum("grow use_older_value report_old custom_execute_on"),
            "The type of test to perform",
        )
        .def(
            "report_name",
            Ty::Str,
            0,
            "The name of the postprocessor value to report",
        )
}
fn test_pp(b: &mut Build) -> Result<Postprocessor> {
    let own = b.env.postprocessors.iter().position(|n| *n == b.p.name);
    let own = own.map_or(PpRef::Const(0.0), PpRef::Slot);
    let of: Box<dyn Fn(&Ctx) -> Result<f64> + Send + Sync> = match b.p.option("test_type")?.as_str()
    {
        "GROW" => Box::new(move |c| {
            Ok(match c.step {
                0 => 1.0,
                _ => own.of(c.pps_old) + 1.0,
            })
        }),
        "USE_OLDER_VALUE" => Box::new(move |c| {
            Ok(match c.step {
                0 => 1.0,
                _ => own.of(c.pps_old) + own.of(c.pps_older),
            })
        }),
        "REPORT_OLD" => {
            let p = b.pp("report_name")?;
            Box::new(move |c| Ok(p.of(c.pps_old)))
        }
        _ => {
            return Err(mrs_core::Error::not_ported(
                "test_type = custom_execute_on is not ported yet",
            )
            .at(b.p.loc_of("test_type")));
        }
    };
    Ok(Postprocessor::General(General::Of(of)))
}

const fn kernel(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> Obj) -> Class {
    Class::new(name, Base::Kernel, p, Builder::Weak(b))
}
const fn side(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> Obj) -> Class {
    Class::new(name, Base::IntegratedBc, p, Builder::Weak(b))
}

/// `VecRangeCheckMaterial`: only checks its parameters.
struct Nothing;
impl Material for Nothing {
    fn eval<T: Scalar>(&self, _: &Ctx, _: &Qp<T>, _: &mut [T]) {}
}
fn p_ranges() -> InputParameters {
    [
        ("rv3", Ty::Reals, "rv3_size = 3", "Real vector of length 3"),
        ("iv3", Ty::Ints, "iv3_size = 3", "Int vector of length 3"),
        (
            "rvp",
            Ty::Reals,
            "rvp > 0",
            "Real vector of all positive values",
        ),
        (
            "uvg",
            Ty::Ints,
            "uvg_0 > uvg_1",
            "Unsigned int vector where component 0 is bigger than component 1",
        ),
        (
            "lvg",
            Ty::Ints,
            "lvg_0 > lvg_1",
            "Long vector where component 0 is bigger than component 1",
        ),
        (
            "ivg",
            Ty::Ints,
            "ivg_0 > ivg_1",
            "Int vector where component 0 is bigger than component 1",
        ),
        (
            "rvg",
            Ty::Reals,
            "rvg_0 > rvg_1",
            "Real vector where component 0 is bigger than component 1",
        ),
        (
            "rvl",
            Ty::Reals,
            "rvl_10 > 0",
            "Testing if component 10 is positive (usually we should have a size check here as well)",
        ),
        (
            "rve",
            Ty::Reals,
            "rve_size = 0 | rve_size = 3",
            "Vector with either 0 or 3 components",
        ),
    ]
    .into_iter()
    .fold(none(), |p, (n, ty, range, doc)| p.req(n, ty, doc).range(n, range))
}
fn ranges(_: &mut Build) -> Result<Box<dyn MaterialObj>> {
    Ok(Box::new(Nothing))
}

/// `RestartStatefulMaterial`: constants, or the values of the last step if none are given.
struct Stateful(Vec<std::result::Result<f64, Prop>>);
impl Material for Stateful {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>, out: &mut [T]) {
        for (o, v) in out.iter_mut().zip(&self.0) {
            *o = match v {
                Ok(x) => T::cst(*x),
                Err(p) => q.prop(*p),
            };
        }
    }
    fn init(&self, _: &Ctx, _: &Qp<f64>, out: &mut [f64]) {
        for (o, v) in out.iter_mut().zip(&self.0) {
            *o = v.as_ref().copied().unwrap_or(0.0);
        }
    }
}
fn p_stateful() -> InputParameters {
    InputParameters::new()
        .def(
            "real_names",
            Ty::Strs,
            "",
            "The name of the real properties to declare",
        )
        .def(
            "real_values",
            Ty::Reals,
            "",
            "The values to set for the real properties",
        )
        .def(
            "real_stateful_names",
            Ty::Strs,
            "",
            "The name of the real properties to request as old",
        )
        .def(
            "real_older_stateful_names",
            Ty::Strs,
            "",
            "The name of the real properties to request as older",
        )
        .def(
            "int_names",
            Ty::Strs,
            "",
            "The name of the int properties to declare",
        )
}
fn stateful(b: &mut Build) -> Result<Box<dyn MaterialObj>> {
    let names = b.p.strs("real_names");
    let values = b.p.reals("real_values")?;
    if !values.is_empty() && values.len() != names.len() {
        return Err(b.p.err("real_names", "Size mismatch"));
    }
    for n in &names {
        b.declare(n, 1)?;
    }
    for (list, age) in [("real_stateful_names", 0), ("real_older_stateful_names", 1)] {
        for n in b.p.strs(list) {
            b.prop_past(&n, age)?;
        }
    }
    let mut all = Vec::new();
    for (i, n) in names.iter().enumerate() {
        all.push(match values.get(i) {
            Some(&v) => Ok(v),
            None => Err(b.prop_past(n, 0)?),
        });
    }
    for n in b.p.strs("int_names") {
        b.declare_as(&n, Kind::Other, 1)?;
        all.push(Err(b.prop_past(&n, 0)?));
    }
    Ok(Box::new(Stateful(all)))
}

pub(crate) const CLASSES: &[Class] = &[
    Class::new(
        "VecRangeCheckMaterial",
        Base::Material,
        p_ranges,
        Builder::Material(ranges),
    ),
    kernel("GaussContForcing", p_gauss, gauss),
    kernel("PReaction", p_power_reaction, power_reaction),
    kernel("MassMatrix", p_mass, mass),
    kernel("ADCoupledValueTest", p_coupled_value, coupled_value),
    kernel("ADFluxDivergence", p_flux_divergence, flux_divergence),
    kernel("ADCoupledConvection", p_convection, convection),
    kernel("FuncCoefDiffusion", p_func_coef, func_coef),
    kernel("MMSDiffusion", none, mms_diffusion),
    kernel("MatCoefDiffusion", p_mat_coef, mat_coef),
    kernel("EFieldAdvection", p_efield, efield),
    kernel(
        "DefaultPostprocessorDiffusion",
        p_pp_diffusion,
        pp_diffusion,
    ),
    kernel("Advection0", p_advection0, advection0),
    kernel("NanKernel", p_breaking, breaking),
    kernel("RestartDiffusion", p_growing, growing),
    kernel("ValueTest", none, value_test),
    kernel("GenericValueTest", none, value_test),
    kernel("ADGenericValueTest", none, value_test),
    Class::new(
        "RestartStatefulMaterial",
        Base::Material,
        p_stateful,
        Builder::Material(stateful),
    ),
    Class::new(
        "TypesMaterial",
        Base::Material,
        p_types,
        Builder::Material(types),
    ),
    Class::new(
        "TestPostprocessor",
        Base::Postprocessor,
        p_test_pp,
        Builder::Postprocessor(test_pp),
    ),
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
    Class::new(
        "ADCoupledMaterial",
        Base::Material,
        p_four_times,
        Builder::Material(four_times),
    ),
];

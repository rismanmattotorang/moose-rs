// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Kernels at nodes (`framework/src/nodalkernels`): terms of ordinary differential equations
//! that hold at every node, added to the residual without integration.

use crate::Functor;
use crate::build::{Base, Build, Builder, Class};
use crate::functions::FunctionRef;
use crate::{Coupled, Ctx, Field, Nodal, NodalObj, Qp};
use mrs_ad::Scalar;
use mrs_core::Result;
use mrs_params::{InputParameters, Ty};

type Obj = Result<Box<dyn NodalObj>>;

fn none() -> InputParameters {
    InputParameters::new()
}

/// `ConstantRate`: -r.
struct Rate(f64);
impl Nodal for Rate {
    fn eval<T: Scalar>(&self, _: &Ctx, _: &Qp<T>) -> T {
        T::cst(-self.0)
    }
}
fn p_rate() -> InputParameters {
    none().req("rate", Ty::Real, "The constant rate in 'du/dt = rate'")
}
fn rate(b: &mut Build) -> Obj {
    Ok(Box::new(Rate(b.p.real("rate")?)))
}

/// `ReactionNodalKernel`, `CoupledForceNodalKernel` and others: c v.
struct Multiple(Coupled, f64);
impl Nodal for Multiple {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> T {
        q.val(self.0) * self.1
    }
}
fn p_reaction() -> InputParameters {
    none().def(
        "coeff",
        Ty::Real,
        1.0,
        "A coefficient for multiplying the reaction term",
    )
}
fn reaction(b: &mut Build) -> Obj {
    Ok(Box::new(Multiple(b.variable()?, b.p.real("coeff")?)))
}
/// `JacobianCheck` of the test application.
fn check(b: &mut Build) -> Obj {
    Ok(Box::new(Multiple(b.variable()?, -5.0)))
}
fn p_array_reaction() -> InputParameters {
    none().req(
        "coeff",
        Ty::Reals,
        "Coefficients for multiplying the reaction term",
    )
}
fn array_reaction(b: &mut Build) -> Obj {
    let c = b.p.reals("coeff")?;
    if c.len() != b.components("variable")?.len() {
        let text = "The size of the coefficient vector must match the size of the array variable";
        return Err(b.p.err("coeff", text));
    }
    Ok(Box::new(Multiple(b.variable()?, c[b.comp])))
}
fn p_force() -> InputParameters {
    none()
        .req(
            "v",
            Ty::Str,
            "The coupled variable which provides the force",
        )
        .def(
            "coef",
            Ty::Real,
            1.0,
            "Coefficient multiplier for the coupled force term.",
        )
}
fn force(b: &mut Build) -> Obj {
    let (v, c) = (b.coupled("v")?, b.p.real("coef")?);
    if !b.p.class.starts_with("AD") && v == b.variable()? {
        return Err(b.p.obj_err("Coupled variable 'v' needs to be different from 'variable' with CoupledForceNodalKernel, consider using Reaction or somethig similar"));
    }
    Ok(Box::new(Multiple(v, -c)))
}

/// `TimeDerivativeNodalKernel`, `ArrayTimeDerivativeNodalKernel`: c du/dt.
struct Rise(Coupled, f64);
impl Nodal for Rise {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> T {
        q.dot(self.0) * self.1
    }
}
fn rise(b: &mut Build) -> Obj {
    let c = match b.p.declares("coeff") {
        true => b.p.real("coeff")?,
        false => 1.0,
    };
    Ok(Box::new(Rise(b.variable()?, c)))
}
fn p_coef_rise() -> InputParameters {
    none().def("coeff", Ty::Real, 1, "The coefficient")
}

/// `LowerBoundNodalKernel`, `UpperBoundNodalKernel`: min(u, s (v - bound)), the condition of a
/// Lagrange multiplier. Where the two are equal, the derivative is that of u.
struct Bound {
    u: Coupled,
    v: Coupled,
    sign: f64,
    bound: f64,
}
impl Nodal for Bound {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> T {
        let u = q.val(self.u);
        let gap = (q.val(self.v) - T::cst(self.bound)) * self.sign;
        if u.val() <= gap.val() { u } else { gap }
    }
}
const EXCLUDE: &str = "Boundaries on which not to execute the NodalKernel. This can be useful for avoiding singuarility in the matrix in case a constraint is active in the same place that a DirichletBC is set";
fn p_lower() -> InputParameters {
    none()
        .req(
            "v",
            Ty::Str,
            "The coupled variable we require to be greater than the lower bound",
        )
        .def(
            "lower_bound",
            Ty::Real,
            0,
            "The lower bound on the coupled variable",
        )
        .opt("exclude_boundaries", Ty::Strs, EXCLUDE)
}
fn p_upper() -> InputParameters {
    none()
        .req(
            "v",
            Ty::Str,
            "The coupled variable we require to be greater than the upper bound",
        )
        .def(
            "upper_bound",
            Ty::Real,
            0,
            "The upper bound on the coupled variable",
        )
        .opt("exclude_boundaries", Ty::Strs, EXCLUDE)
}
fn p_ad_lower() -> InputParameters {
    p_lower().req(
        "lower_bound",
        Ty::Real,
        "The lower bound on the coupled variable",
    )
}
fn p_ad_upper() -> InputParameters {
    p_upper().req(
        "upper_bound",
        Ty::Real,
        "The upper bound on the coupled variable",
    )
}
fn bound(b: &mut Build) -> Obj {
    let (param, sign) = match b.p.declares("lower_bound") {
        true => ("lower_bound", 1.0),
        false => ("upper_bound", -1.0),
    };
    let (u, v) = (b.variable()?, b.coupled("v")?);
    if u == v {
        return Err(b.p.obj_err(format_args!(
            "Coupled variable 'v' needs to be different from 'variable' with {}",
            b.p.class
        )));
    }
    let bound = b.p.real(param)?;
    Ok(Box::new(Bound { u, v, sign, bound }))
}
/// What a bound becomes at the boundaries it excludes: u = 0.
pub fn unbound(u: Coupled) -> Box<dyn NodalObj> {
    Box::new(Multiple(u, 1.0))
}

/// `PenaltyDirichletNodalKernel`: p (u - v).
struct Penalty(Coupled, f64, f64);
impl Nodal for Penalty {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> T {
        (q.val(self.0) - T::cst(self.2)) * self.1
    }
}
fn p_penalty() -> InputParameters {
    none().req("penalty", Ty::Real, "Penalty scalar").def(
        "value",
        Ty::Real,
        0.0,
        "Boundary value of the variable",
    )
}
fn penalty(b: &mut Build) -> Obj {
    let (p, v) = (b.p.real("penalty")?, b.p.real("value")?);
    Ok(Box::new(Penalty(b.variable()?, p, v)))
}

/// `UserForcingFunctionNodalKernel`: -f(t, x).
struct Forcing(FunctionRef);
impl Nodal for Forcing {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> T {
        T::cst(-self.0.value(c, &q.p))
    }
}
fn p_forcing() -> InputParameters {
    none().req("function", Ty::Str, "The forcing function")
}
fn forcing(b: &mut Build) -> Obj {
    Ok(Box::new(Forcing(b.function("function")?)))
}

/// `UserForcingFunctorNodalKernel`: the negative of a functor.
struct Force(Functor);
impl Nodal for Force {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> T {
        self.0.value(c, q) * -1.0
    }
}
fn p_functor() -> InputParameters {
    none().req("functor", Ty::Str, "The forcing functor")
}
fn functor(b: &mut Build) -> Obj {
    Ok(Box::new(Force(b.functor_at_nodes("functor")?)))
}

const fn n(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> Obj) -> Class {
    Class::new(name, Base::NodalKernel, p, Builder::Nodal(b))
}

pub(crate) const CLASSES: &[Class] = &[
    n("ConstantRate", p_rate, rate),
    n("ReactionNodalKernel", p_reaction, reaction),
    n("CoupledForceNodalKernel", p_force, force),
    n("TimeDerivativeNodalKernel", none, rise).timed(),
    n("LowerBoundNodalKernel", p_lower, bound),
    n("UpperBoundNodalKernel", p_upper, bound),
    n("PenaltyDirichletNodalKernel", p_penalty, penalty),
    n("UserForcingFunctionNodalKernel", p_forcing, forcing),
    n("UserForcingFunctorNodalKernel", p_functor, functor),
    n("ArrayReactionNodalKernel", p_array_reaction, array_reaction).on(Field::Array),
    n(
        "ADArrayReactionNodalKernel",
        p_array_reaction,
        array_reaction,
    )
    .on(Field::Array),
    n("ArrayTimeDerivativeNodalKernel", none, rise)
        .timed()
        .on(Field::Array),
    // the test application
    n("CoefTimeDerivativeNodalKernel", p_coef_rise, rise).timed(),
    n("JacobianCheck", none, check),
    n("ADCoupledForceNodalKernel", p_force, force),
    n("ADLowerBoundNodalKernel", p_ad_lower, bound),
    n("ADUpperBoundNodalKernel", p_ad_upper, bound),
];

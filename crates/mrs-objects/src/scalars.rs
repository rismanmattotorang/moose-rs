// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Objects for scalar variables: unknowns that belong to the whole domain and not to a point.
//!
//! A scalar variable of order `n` is stored as `n` unknowns, and builders run once per
//! component. A scalar kernel is a [`Weak`] object of which only the source counts; it is
//! evaluated once, without integration. An object on a field variable that also contributes to
//! the row of a scalar variable adds a second term with [`Build::also`]; that term is
//! integrated over the same elements or sides, with one as its test function.

use crate::aux::none;
use crate::build::{Base, Build, Builder, Class, Field};
use crate::functions::FunctionRef;
use crate::kernels::diffusion;
use crate::postprocessors::General;
use crate::{
    Aux, Coupled, Ctx, Flux, Ic, Nodal, NodalObj, Postprocessor, PpRef, Qp, Reduce, Sampler, Weak,
    WeakObj,
};
use mrs_ad::Scalar;
use mrs_core::Result;
use mrs_expr::Expr;
use mrs_mesh::Point;
use mrs_params::{InputParameters, Ty};

type Obj = Result<Box<dyn WeakObj>>;

/// Components of the coupled scalar variable `param`.
fn scalar(b: &Build, param: &str) -> Result<Vec<Coupled>> {
    let name = b.p.str(param)?;
    if b.scalar_field(&name) == Some(false) {
        return Err(b.p.err(param, format_args!("{}: Trying to couple a field variable where scalar variable is expected, '{param} = {name}'", b.p.name)));
    }
    b.components(param)
}
/// Component `b.comp` of the coupled scalar variable `param`.
fn same(b: &Build, param: &str) -> Result<Coupled> {
    let v = scalar(b, param)?;
    v.get(b.comp).copied().ok_or_else(|| {
        b.p.err(
            param,
            "the coupled scalar variable has fewer components than the variable of the object",
        )
    })
}
/// First component of the coupled scalar variable `param`.
pub(crate) fn first(b: &Build, param: &str) -> Result<Coupled> {
    let v = scalar(b, param)?;
    v.first()
        .copied()
        .ok_or_else(|| b.p.err(param, "a scalar variable is needed here"))
}

// ---- scalar kernels ----------------------------------------------------------------------------

/// Sum of coefficients times values or time derivatives, minus a constant.
struct Linear {
    values: Vec<(Coupled, f64)>,
    rates: Vec<Coupled>,
    minus: f64,
}
impl Weak for Linear {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let mut s = T::cst(-self.minus);
        for &(v, c) in &self.values {
            s += q.val(v) * c;
        }
        for &v in &self.rates {
            s += q.dot(v);
        }
        Flux::source(s)
    }
}
fn linear(values: Vec<(Coupled, f64)>, rates: Vec<Coupled>, minus: f64) -> Obj {
    Ok(Box::new(Linear {
        values,
        rates,
        minus,
    }))
}
fn ode_time(b: &mut Build) -> Obj {
    linear(vec![], vec![b.variable()?], 0.0)
}
fn p_v() -> InputParameters {
    none().req("v", Ty::Strs, "Coupled variable.")
}
fn coupled_ode_time(b: &mut Build) -> Obj {
    linear(vec![], vec![same(b, "v")?], 0.0)
}
fn p_y() -> InputParameters {
    none().req("y", Ty::Strs, "Y")
}
fn ode_x(b: &mut Build) -> Obj {
    linear(
        vec![(b.variable()?, -3.0), (same(b, "y")?, -2.0)],
        vec![],
        0.0,
    )
}
fn p_x() -> InputParameters {
    none().req("x", Ty::Strs, "X")
}
fn ode_y(b: &mut Build) -> Obj {
    linear(
        vec![(same(b, "x")?, -4.0), (b.variable()?, -1.0)],
        vec![],
        0.0,
    )
}
fn p_value() -> InputParameters {
    none().req("value", Ty::Real, "The value we are enforcing")
}
fn alpha(b: &mut Build) -> Obj {
    linear(vec![(b.variable()?, 1.0)], vec![], b.p.real("value")?)
}

/// `NullScalarKernel`: no residual, a chosen diagonal entry of the Jacobian.
struct Null(Coupled, f64);
impl Weak for Null {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let u = q.val(self.0);
        Flux::source((u - u.val()) * self.1)
    }
}
fn p_null() -> InputParameters {
    none().def(
        "jacobian_fill",
        Ty::Real,
        0.0,
        "On diagonal Jacobian fill term, potentially needed for preconditioner",
    )
}
fn null(b: &mut Build) -> Obj {
    Ok(Box::new(Null(b.variable()?, b.p.real("jacobian_fill")?)))
}

/// Value of a postprocessor minus a constant.
struct PpMinus(PpRef, f64);
impl Weak for PpMinus {
    fn eval<T: Scalar>(&self, c: &Ctx, _: &Qp<T>) -> Flux<T> {
        Flux::source(T::cst(self.0.get(c) - self.1))
    }
}
fn p_average() -> InputParameters {
    none()
        .req(
            "pp_name",
            Ty::Str,
            "Name of the Postprocessor value we are trying to equate with 'value'.",
        )
        .req(
            "value",
            Ty::Real,
            "Given (constant) which we want the integral of the solution variable to match.",
        )
}
fn average(b: &mut Build) -> Obj {
    Ok(Box::new(PpMinus(b.pp("pp_name")?, b.p.real("value")?)))
}
fn p_sink() -> InputParameters {
    none().req(
        "postprocessor",
        Ty::Str,
        "Name of the Postprocessor whose value will be the sink",
    )
}
fn sink(b: &mut Build) -> Obj {
    Ok(Box::new(PpMinus(b.pp("postprocessor")?, 0.0)))
}

/// `ParsedODEKernel`.
struct Parsed {
    expr: Expr,
    vars: Vec<Coupled>,
    pps: Vec<PpRef>,
}
impl Weak for Parsed {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        let mut a: Vec<T> = self.vars.iter().map(|&v| q.val(v)).collect();
        a.extend(self.pps.iter().map(|p| T::cst(p.get(c))));
        Flux::source(self.expr.eval(&a))
    }
}
fn p_parsed() -> InputParameters {
    none()
        .req("expression", Ty::Str, "function expression")
        .opt(
            "coupled_variables",
            Ty::Strs,
            "Scalar variables coupled in the parsed expression.",
        )
        .opt(
            "constant_names",
            Ty::Strs,
            "Vector of constants used in the parsed expression",
        )
        .opt(
            "constant_expressions",
            Ty::Strs,
            "Vector of values for the constants in constant_names (can be an FParser expression)",
        )
        .opt(
            "postprocessors",
            Ty::Strs,
            "Vector of postprocessor names used in the function expression",
        )
        .ignored(&[
            "enable_jit",
            "enable_ad_cache",
            "enable_auto_optimize",
            "disable_fpoptimizer",
        ])
        .only(&[("epsilon", "0"), ("evalerror_behavior", "nan")])
}
fn parsed(b: &mut Build) -> Obj {
    let mut names = vec![b.p.str("variable")?];
    let mut vars = vec![b.variable()?];
    for n in b.p.strs("coupled_variables") {
        let v = b.components_of("coupled_variables", &n)?;
        vars.push(v.get(b.comp).copied().ok_or_else(|| {
            b.p.err(
                "coupled_variables",
                format_args!("the scalar variable '{n}' has too few components"),
            )
        })?);
        names.push(n);
    }
    let mut pps = Vec::new();
    for n in b.p.strs("postprocessors") {
        pps.push(b.pp_named("postprocessors", &n)?);
        names.push(n);
    }
    let expr = crate::materials::expression(b, "expression", &names)?;
    Ok(Box::new(Parsed { expr, vars, pps }))
}

// ---- constraints of field variables ------------------------------------------------------------

/// (test, c lambda).
struct Force(Coupled, f64);
impl Weak for Force {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(q.val(self.0) * self.1)
    }
}
/// `u` without its value: only the derivative enters the Jacobian.
struct Tangent(Coupled);
impl Weak for Tangent {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let u = q.val(self.0);
        Flux::source(u - u.val())
    }
}
/// `u - value / volume`, or `u - value`.
struct Excess(Coupled, f64, Option<PpRef>, PpRef);
impl Weak for Excess {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        let goal = self.2.map_or(self.3.get(c), |v| self.1 / v.get(c));
        Flux::source(q.val(self.0) - goal)
    }
}
struct Nothing;
impl Weak for Nothing {
    fn eval<T: Scalar>(&self, _: &Ctx, _: &Qp<T>) -> Flux<T> {
        Flux::default()
    }
}

fn p_lambda() -> InputParameters {
    none().req("lambda", Ty::Strs, "Lagrange multiplier variable")
}
/// `ScalarLagrangeMultiplier`. As upstream, it also adds the Jacobian of the constraint, whose
/// residual comes from `AverageValueConstraint`.
fn multiplier(b: &mut Build) -> Obj {
    let l = first(b, "lambda")?;
    let u = b.variable()?;
    b.also(l, Box::new(Tangent(u)));
    Ok(Box::new(Force(l, 1.0)))
}

fn p_scalar() -> InputParameters {
    none()
        .def(
            "compute_scalar_residuals",
            Ty::Bool,
            true,
            "Whether to compute scalar residuals",
        )
        .def(
            "compute_field_residuals",
            Ty::Bool,
            true,
            "Whether to compute residuals for the field variable.",
        )
}
fn p_scalar_lm() -> InputParameters {
    p_scalar()
        .opt("kappa", Ty::Strs, "Primary coupled scalar variable")
        .req(
            "pp_name",
            Ty::Str,
            "Name of the Postprocessor containing the volume of the domain.",
        )
        .req(
            "value",
            Ty::Real,
            "Given (constant) which we want the integral of the solution variable to match.",
        )
}
fn scalar_lm(b: &mut Build) -> Obj {
    let volume = b.pp("pp_name")?;
    if !b.p.is_set("kappa") {
        return Ok(Box::new(Nothing));
    }
    let l = first(b, "kappa")?;
    if b.p.bool("compute_scalar_residuals")? {
        let e = Excess(
            b.variable()?,
            b.p.real("value")?,
            Some(volume),
            PpRef::Const(0.0),
        );
        b.also(l, Box::new(e));
    }
    if b.p.bool("compute_field_residuals")? {
        Ok(Box::new(Force(l, 1.0)))
    } else {
        Ok(Box::new(Nothing))
    }
}
fn p_no_scalar() -> InputParameters {
    p_scalar().opt(
        "scalar_variable",
        Ty::Strs,
        "Primary coupled scalar variable",
    )
}
fn no_scalar(b: &mut Build) -> Obj {
    if b.p.is_set("scalar_variable") && b.p.bool("compute_scalar_residuals")? {
        return Err(b.p.obj_err("A scalar_variable has been set and compute_scalar_residuals=true, but the computeScalarQpResidual method was not overridden. Accidental call of base class?"));
    }
    if b.p.bool("compute_field_residuals")? {
        diffusion(b)
    } else {
        Ok(Box::new(Nothing))
    }
}

fn p_boundary_integral() -> InputParameters {
    none()
        .def(
            "phi0",
            Ty::Str,
            "0",
            "The value that the constraint will enforce.",
        )
        .req("lambda", Ty::Strs, "Lagrange multiplier scalar variable")
}
fn boundary_integral(b: &mut Build) -> Obj {
    let l = b.components("lambda")?;
    if l.len() != 1 {
        return Err(b.p.err(
            "lambda",
            "The lambda variable must be a first-order scalar variable.",
        ));
    }
    let goal = b.pp("phi0")?;
    let u = b.variable()?;
    b.also(l[0], Box::new(Excess(u, 0.0, None, goal)));
    Ok(Box::new(Force(l[0], 1.0)))
}
fn p_alpha() -> InputParameters {
    none().req("alpha", Ty::Strs, "The scalar variable coupled in")
}
fn scalar_bc(b: &mut Build) -> Obj {
    Ok(Box::new(Force(first(b, "alpha")?, -1.0)))
}

/// `ADMatchedScalarValueBC`: u = v.
struct Matched(Coupled, Coupled);
impl Nodal for Matched {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> T {
        q.val(self.0) - q.val(self.1)
    }
}
fn p_match() -> InputParameters {
    none().req("v", Ty::Strs, "The scalar variable to match")
}
fn matched(b: &mut Build) -> Result<Box<dyn NodalObj>> {
    Ok(Box::new(Matched(b.variable()?, first(b, "v")?)))
}

// ---- initial conditions ------------------------------------------------------------------------

struct At(FunctionRef);
impl Ic for At {
    fn value(&self, c: &Ctx, p: &Point) -> f64 {
        self.0.value(c, p)
    }
}
impl Aux for At {
    fn value(&self, c: &Ctx, q: &Qp<f64>) -> f64 {
        self.0.value(c, &q.p)
    }
}
fn p_constant_ic() -> InputParameters {
    none().req("value", Ty::Real, "Initial value of the scalar variable")
}
fn constant_ic(b: &mut Build) -> Result<Box<dyn Ic>> {
    Ok(Box::new(At(b.function("value")?)))
}
fn p_component_ic() -> InputParameters {
    none().req(
        "values",
        Ty::Reals,
        "Initial values to initialize the scalar variable.",
    )
}
fn component_ic(b: &mut Build) -> Result<Box<dyn Ic>> {
    let v = b.p.strs("values");
    if v.len() < b.count()? {
        return Err(b.p.obj_err(format_args!(
            "The initial vector values size given to the scalar variable '{}' has wrong size.",
            b.p.name
        )));
    }
    Ok(Box::new(At(b.function_named("values", &v[b.comp])?)))
}
fn p_functions() -> InputParameters {
    none().req("function", Ty::Strs, "One function per component.")
}
fn component_function(b: &Build, message: &str) -> Result<At> {
    let f = b.p.strs("function");
    if f.len() != b.count()? {
        return Err(b.p.obj_err(message));
    }
    b.function_named("function", &f[b.comp]).map(At)
}
fn function_ic(b: &mut Build) -> Result<Box<dyn Ic>> {
    let m = "number of functions must be equal to the scalar variable order";
    Ok(Box::new(component_function(b, m)?))
}

// ---- auxiliary kernels -------------------------------------------------------------------------

fn p_constant_aux() -> InputParameters {
    none().req(
        "value",
        Ty::Real,
        "The value to be set to the scalar variable.",
    )
}
fn constant_aux(b: &mut Build) -> Result<Box<dyn Aux>> {
    Ok(Box::new(At(b.function("value")?)))
}
fn function_aux(b: &mut Build) -> Result<Box<dyn Aux>> {
    let m = "number of functions is not equal to the number of scalar variable components";
    Ok(Box::new(component_function(b, m)?))
}
struct Quotient(Coupled, Coupled);
impl Aux for Quotient {
    fn value(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        q.val(self.0) / q.val(self.1)
    }
}
fn p_quotient() -> InputParameters {
    none()
        .opt(
            "numerator",
            Ty::Strs,
            "The upstairs of the quotient variable",
        )
        .opt(
            "denominator",
            Ty::Strs,
            "The downstairs of the quotient variable",
        )
}
fn quotient(b: &mut Build) -> Result<Box<dyn Aux>> {
    Ok(Box::new(Quotient(
        first(b, "numerator")?,
        first(b, "denominator")?,
    )))
}
struct Value(Coupled, bool);
impl Aux for Value {
    fn value(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        if self.1 { q.dot(self.0) } else { q.val(self.0) }
    }
}
fn p_coupled_aux() -> InputParameters {
    none()
        .def(
            "coupled",
            Ty::Strs,
            "2.71828",
            "Coupled Scalar Value for Calculation",
        )
        .def(
            "component",
            Ty::Uint,
            0,
            "The individual component of the scalar variable to output",
        )
        .only(&[("lag", "CURRENT")])
}
fn coupled_aux(b: &mut Build) -> Result<Box<dyn Aux>> {
    let v = b.components("coupled")?;
    match v.get(b.p.uint("component")?) {
        Some(&v) => Ok(Box::new(Value(v, false))),
        // a constant has as many components as the largest scalar variable
        None if matches!(v[..], [Coupled::Const(_)])
            && b.p.uint("component")? < b.max_scalar_order() =>
        {
            Ok(Box::new(Value(v[0], false)))
        }
        None => Err(b
            .p
            .obj_err("component is higher than or equal to the scalar variable order")),
    }
}

// ---- postprocessors ----------------------------------------------------------------------------

fn p_scalar_variable() -> InputParameters {
    none().req("variable", Ty::Str, "Name of the variable").def(
        "component",
        Ty::Uint,
        0,
        "Component to output for this variable",
    )
}
fn scalar_variable(b: &mut Build) -> Result<Postprocessor> {
    b.check_field(Field::Scalar)?;
    match b.components("variable")?.get(b.p.uint("component")?) {
        Some(&v) => Ok(Postprocessor::General(General::Scalar(v, None))),
        None => Err(b
            .p
            .err("component", "the scalar variable has fewer components")),
    }
}
fn p_error() -> InputParameters {
    none()
        .req("variable", Ty::Str, "The name of the scalar variable")
        .req(
            "function",
            Ty::Str,
            "The analytic solution to compare against",
        )
}
fn error(b: &mut Build) -> Result<Postprocessor> {
    b.check_field(Field::Scalar)?;
    let f = b.function("function")?;
    Ok(Postprocessor::General(General::Scalar(
        first(b, "variable")?,
        Some(f),
    )))
}
struct Difference(Coupled, Coupled);
impl Sampler for Difference {
    fn at(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        q.val(self.0) - q.val(self.1)
    }
}
fn p_coupled_pp() -> InputParameters {
    none().req("variable", Ty::Str, "Name of variable").req(
        "coupled_scalar",
        Ty::Strs,
        "The name of the scalar coupled variable",
    )
}
fn coupled_pp(b: &mut Build) -> Result<Postprocessor> {
    let d = Difference(first(b, "coupled_scalar")?, b.coupled("variable")?);
    Ok(Postprocessor::Side(Box::new(d), Reduce::Sum))
}

// ---- classes -----------------------------------------------------------------------------------

type P = fn() -> InputParameters;
const fn sk(name: &'static str, p: P, b: fn(&mut Build) -> Obj) -> Class {
    Class::new(name, Base::ScalarKernel, p, Builder::Weak(b)).on(Field::Scalar)
}
const fn k(name: &'static str, p: P, b: fn(&mut Build) -> Obj) -> Class {
    Class::new(name, Base::Kernel, p, Builder::Weak(b))
}
const fn bc(name: &'static str, p: P, b: fn(&mut Build) -> Obj) -> Class {
    Class::new(name, Base::IntegratedBc, p, Builder::Weak(b))
}
const fn ic(name: &'static str, p: P, b: fn(&mut Build) -> Result<Box<dyn Ic>>) -> Class {
    Class::new(name, Base::ScalarIc, p, Builder::Ic(b)).on(Field::Scalar)
}
const fn aux(name: &'static str, p: P, b: fn(&mut Build) -> Result<Box<dyn Aux>>) -> Class {
    Class::new(name, Base::AuxScalarKernel, p, Builder::Aux(b)).on(Field::Scalar)
}
const fn pp(name: &'static str, p: P, b: fn(&mut Build) -> Result<Postprocessor>) -> Class {
    Class::new(name, Base::Postprocessor, p, Builder::Postprocessor(b))
}

pub(crate) const CLASSES: &[Class] = &[
    sk("ODETimeDerivative", none, ode_time).timed(),
    sk("ADScalarTimeDerivative", none, ode_time).timed(),
    sk("CoupledODETimeDerivative", p_v, coupled_ode_time).timed(),
    sk("ADCoupledScalarDot", p_v, coupled_ode_time).timed(),
    sk("ParsedODEKernel", p_parsed, parsed),
    sk("NullScalarKernel", p_null, null),
    sk("AverageValueConstraint", p_average, average),
    sk("PostprocessorSinkScalarKernel", p_sink, sink),
    sk("ImplicitODEx", p_y, ode_x),
    sk("ImplicitODEy", p_x, ode_y),
    sk("AlphaCED", p_value, alpha),
    k("ScalarLagrangeMultiplier", p_lambda, multiplier),
    k("ScalarLMKernel", p_scalar_lm, scalar_lm),
    k("ADScalarLMKernel", p_scalar_lm, scalar_lm),
    k("DiffusionNoScalar", p_no_scalar, no_scalar),
    k("ADDiffusionNoScalar", p_no_scalar, no_scalar),
    bc(
        "BoundaryIntegralValueConstraint",
        p_boundary_integral,
        boundary_integral,
    ),
    bc("ScalarVarBC", p_alpha, scalar_bc),
    Class::new(
        "ADMatchedScalarValueBC",
        Base::NodalBc,
        p_match,
        Builder::Nodal(matched),
    ),
    ic("ScalarConstantIC", p_constant_ic, constant_ic),
    ic("ScalarComponentIC", p_component_ic, component_ic),
    ic("FunctionScalarIC", p_functions, function_ic),
    aux("ConstantScalarAux", p_constant_aux, constant_aux),
    aux("FunctionScalarAux", p_functions, function_aux),
    aux("QuotientScalarAux", p_quotient, quotient),
    Class::new(
        "CoupledScalarAux",
        Base::AuxKernel,
        p_coupled_aux,
        Builder::Aux(coupled_aux),
    ),
    pp("ScalarVariable", p_scalar_variable, scalar_variable),
    pp("ScalarL2Error", p_error, error),
    pp("ScalarCoupledPostprocessor", p_coupled_pp, coupled_pp),
];

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Objects for array variables and Lagrange vector variables.
//!
//! Such a variable is stored as one scalar unknown per component, and the builder of an object
//! runs once per component ([`Build::comp`]). The Jacobian therefore couples the components
//! through the same dual numbers that couple different variables.

use crate::Functor;
use crate::aux::none;
use crate::build::{Base, Build, Builder, Class, Field};
use crate::functions::FunctionRef;
use crate::{
    Aux, Coupled, Ctx, Flux, Ic, Material, MaterialObj, Nodal, NodalObj, Postprocessor, PpRef,
    Prop, Qp, Reduce, Sampler, Weak, WeakObj,
};
use mrs_ad::Scalar;
use mrs_core::{Error, Result};
use mrs_expr::Expr;
use mrs_mesh::Point;
use mrs_params::{InputParameters, Ty};

type Obj = Result<Box<dyn WeakObj>>;
type NodalR = Result<Box<dyn NodalObj>>;

const XYZ: [&str; 3] = ["x", "y", "z"];

// ---- parameters --------------------------------------------------------------------------------

/// One entry per component of the array variable, or `default` if the parameter is absent.
fn entry(b: &Build, param: &str, default: f64, message: &str) -> Result<f64> {
    if !b.p.is_set(param) {
        return Ok(default);
    }
    let v = b.p.reals(param)?;
    if v.len() != b.count()? {
        return Err(b.p.err(param, message));
    }
    Ok(v[b.comp])
}

/// The function of this component from `{prefix}x`, `{prefix}y` and `{prefix}z`.
fn by_axis(b: &Build, prefix: &str, suffix: &str) -> Result<FunctionRef> {
    b.function(&format!("{prefix}{}{suffix}", XYZ[b.comp]))
}

/// A component of a vector function, or a function of its own.
enum Component {
    Of(FunctionRef, usize),
    Own(FunctionRef),
}
impl Component {
    fn value(&self, c: &Ctx, p: &Point) -> f64 {
        match self {
            Self::Of(f, k) => f.vector_value(c, p)[*k],
            Self::Own(f) => f.value(c, p),
        }
    }
    /// `function` or `function_x`, `function_y`, `function_z`; both together are an error.
    fn read(b: &Build) -> Result<Self> {
        if !b.p.is_set("function") {
            return by_axis(b, "function_", "").map(Self::Own);
        }
        for a in XYZ {
            let n = format!("function_{a}");
            if b.p.is_set(&n) {
                return Err(b.p.err(
                    &n,
                    format_args!("The 'function' and '{n}' parameters cannot both be set."),
                ));
            }
        }
        Ok(Self::Of(b.function("function")?, b.comp))
    }
}
fn p_component(first: &str) -> InputParameters {
    none()
        .opt(
            "function",
            Ty::Str,
            "A function that defines a vectorValue method. This cannot be supplied with the component parameters.",
        )
        .def("function_x", Ty::Str, first, "The function for the x component")
        .def("function_y", Ty::Str, "0", "The function for the y component")
        .def("function_z", Ty::Str, "0", "The function for the z component")
}

// ---- kernels -----------------------------------------------------------------------------------

/// What a linear term takes from its variables.
#[derive(Clone, Copy)]
enum Of {
    Value,
    Gradient,
    Rate,
}

/// `CoefVectorTimeDerivative`: (test, c dv/dt).
struct FunctorRate(Coupled, Functor);
impl Weak for FunctorRate {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(q.dot(self.0) * self.1.value(c, q))
    }
}
fn p_functor_rate() -> InputParameters {
    p_lumping().req(
        "coef",
        Ty::Str,
        "Scalar coefficient multiplying the vector time derivative.",
    )
}
fn functor_rate(b: &mut Build) -> Obj {
    let c = b.functor("coef")?;
    Ok(Box::new(FunctorRate(b.variable()?, c)))
}

/// Row of a coefficient times the components: (test, sum_j c_j v_j), or with gradients.
struct Row(Of, Vec<(Coupled, Prop, f64)>);
impl Weak for Row {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let mut f = Flux::default();
        for &(v, p, c) in &self.1 {
            let k = q.prop(p) * c;
            match self.0 {
                Of::Value => f.source += k * q.val(v),
                Of::Rate => f.source += k * q.dot(v),
                Of::Gradient => {
                    let g = q.grad(v);
                    for (o, g) in f.flux.iter_mut().zip(g) {
                        *o += k * g;
                    }
                }
            }
        }
        f
    }
}
fn one(of: Of, v: Coupled, c: f64) -> Obj {
    Ok(Box::new(Row(of, vec![(v, Prop::Const(1.0), c)])))
}

/// Row of the scalar, vector or matrix material property named by `param`.
fn row(b: &mut Build, of: Of, param: &str) -> Obj {
    let name = b.p.str(param)?;
    let own = b.own()?;
    let n = own.len();
    if let Some((rows, cols, by)) = b.env.arrays.get(&name).cloned() {
        let (size, fits) = match cols {
            None => (rows.to_string(), rows == n),
            Some(c) => (format!("{rows}x{c}"), rows == n && c == n),
        };
        if !fits {
            return Err(b.p.err(
                param,
                format_args!(
                    "The size ({size}) of material property '{name}' declared by material '{by}' is inconsistent with the number of components of the array variable ({n})"
                ),
            ));
        }
        let at = b.prop_slot(&name, rows * cols.unwrap_or(1))?;
        let terms = match cols {
            None => vec![(own[b.comp], Prop::At(at + b.comp), 1.0)],
            Some(_) => (0..n)
                .map(|j| (own[j], Prop::At(at + n * b.comp + j), 1.0))
                .collect(),
        };
        return Ok(Box::new(Row(of, terms)));
    }
    if b.env.props.slots.get(&name).is_none_or(|s| s.1 != 1) {
        return Err(b.p.obj_err(format_args!(
            "Property {name} is of unsupported type for {}",
            b.p.class
        )));
    }
    let p = Prop::At(b.prop_slot(&name, 1)?);
    Ok(Box::new(Row(of, vec![(own[b.comp], p, 1.0)])))
}

fn diffusion(b: &mut Build) -> Obj {
    one(Of::Gradient, b.variable()?, 1.0)
}
fn time(b: &mut Build) -> Obj {
    one(Of::Rate, b.variable()?, 1.0)
}
fn p_lumping() -> InputParameters {
    none().def(
        "lumping",
        Ty::Bool,
        false,
        "True for mass matrix lumping, false otherwise",
    )
}

fn p_array_diffusion() -> InputParameters {
    none().req(
        "diffusion_coefficient",
        Ty::Str,
        "The name of the diffusivity, can be scalar, vector, or matrix material property.",
    )
}
fn array_diffusion(b: &mut Build) -> Obj {
    row(b, Of::Gradient, "diffusion_coefficient")
}
fn p_array_reaction() -> InputParameters {
    none().req(
        "reaction_coefficient",
        Ty::Str,
        "The name of the reactivity, can be scalar, vector, or matrix material property.",
    )
}
fn array_reaction(b: &mut Build) -> Obj {
    row(b, Of::Value, "reaction_coefficient")
}
fn p_array_time() -> InputParameters {
    none().opt(
        "time_derivative_coefficient",
        Ty::Str,
        "The name of the time derivative coefficient. Can be scalar, vector, or matrix material property.",
    )
}
fn array_time(b: &mut Build) -> Obj {
    if b.p.is_set("time_derivative_coefficient") {
        row(b, Of::Rate, "time_derivative_coefficient")
    } else {
        time(b)
    }
}

fn p_v() -> InputParameters {
    none().req("v", Ty::Strs, "Coupled variable")
}
/// The component of `v` that belongs to this component of the variable.
fn partner(b: &Build, message: &str) -> Result<Coupled> {
    let v = b.components("v")?;
    if v.len() != b.count()? {
        return Err(b.p.err("v", message));
    }
    Ok(v[b.comp])
}
fn coupled_time(b: &mut Build) -> Obj {
    one(
        Of::Rate,
        partner(b, "The variable and coupled variable have unequal sizes")?,
        1.0,
    )
}

/// (test, -value f_k(t, x) pp).
struct Force {
    value: f64,
    f: Component,
    pp: PpRef,
}
impl Weak for Force {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(q.func_of(|p| self.f.value(c, p)) * (-self.value * self.pp.get(c)))
    }
}
fn p_functions(name: &'static str) -> InputParameters {
    none().req(name, Ty::Strs, "One function per component.")
}
/// The function of this component in a list with one entry per component.
fn listed(b: &Build, param: &str, message: &str) -> Result<Component> {
    let names = b.p.strs(param);
    if names.len() != b.count()? {
        return Err(b.p.err(param, message));
    }
    b.function_named(param, &names[b.comp]).map(Component::Own)
}
fn array_force(b: &mut Build) -> Obj {
    Ok(Box::new(Force {
        value: 1.0,
        f: listed(
            b,
            "function",
            "Number of functions must agree with the number of array variable components",
        )?,
        pp: PpRef::Const(1.0),
    }))
}
fn p_vector_force() -> InputParameters {
    p_component("1")
        .def(
            "value",
            Ty::Real,
            1.0,
            "Coefficient to multiply by the body force term",
        )
        .def(
            "postprocessor",
            Ty::Str,
            1,
            "A postprocessor whose value is multiplied by the body force",
        )
}
fn vector_force(b: &mut Build) -> Obj {
    let f = Component::read(b)?;
    Ok(Box::new(Force {
        value: b.p.real("value")?,
        f,
        pp: b.pp("postprocessor")?,
    }))
}

fn p_array_coupled_force() -> InputParameters {
    p_v()
        .def(
            "is_v_array",
            Ty::Bool,
            false,
            "Whether v is an array variable or not",
        )
        .req(
            "coef",
            Ty::Reals,
            "Coefficient multiplier for the coupled force term.",
        )
}
fn array_coupled_force(b: &mut Build) -> Obj {
    let coef = entry(b, "coef", 0.0, "Must have one entry per component")?;
    let v = b.components("v")?;
    if v[0] == b.own()?[0] {
        return Err(b.p.err("v", "Coupled variable 'v' needs to be different from 'variable' with ArrayCoupledForce, consider using ArrayReaction or something similar"));
    }
    let v = if b.p.bool("is_v_array")? {
        partner(
            b,
            "Needs to be either a standard variable or an array variable with the same number of components as 'variable'",
        )?
    } else {
        b.coupled("v")?
    };
    one(Of::Value, v, -coef)
}

fn p_coupled_array_force() -> InputParameters {
    p_v().req(
        "coef",
        Ty::Reals,
        "Coefficent multiplier for the coupled force term.",
    )
}
/// `CoupledArrayForce` of the test application, on a standard variable.
fn coupled_array_force(b: &mut Build) -> Obj {
    let (v, coef) = (b.components("v")?, b.p.reals("coef")?);
    if v.len() != coef.len() {
        return Err(b.p.obj_err("'coef' size in CoupledArrayForce is inconsistent with the number of components of the coupled array variable"));
    }
    let terms = v
        .into_iter()
        .zip(coef)
        .map(|(v, c)| (v, Prop::Const(1.0), -c))
        .collect();
    Ok(Box::new(Row(Of::Value, terms)))
}

/// `ADArrayCoupledValueGradient`: (test, -c (v + d . grad v)).
struct ValueGradient(Coupled, f64, Point);
impl Weak for ValueGradient {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let (g, d) = (q.grad(self.0), self.2);
        let s = q.val(self.0) + g[0] * d[0] + g[1] * d[1] + g[2] * d[2];
        Flux::source(s * (-self.1))
    }
}
fn p_value_gradient() -> InputParameters {
    none()
        .opt(
            "v",
            Ty::Strs,
            "The coupled array variable, or its constant component values",
        )
        .req("coef", Ty::Reals, "Component-wise coefficient")
        .def(
            "direction",
            Ty::Point,
            "1 0 0",
            "Direction the gradient of v is projected on",
        )
}
fn value_gradient(b: &mut Build) -> Obj {
    let coef = entry(
        b,
        "coef",
        0.0,
        "Must have as many entries as 'variable' has components",
    )?;
    let v = if b.p.is_set("v") {
        partner(b, "Must have the same number of components as 'variable'")?
    } else {
        Coupled::Const(0.0)
    };
    Ok(Box::new(ValueGradient(v, coef, b.p.point("direction")?)))
}

fn p_time_derivatives() -> InputParameters {
    none()
        .opt(
            "v",
            Ty::Strs,
            "The coupled array variable; the kernel variable if not given",
        )
        .def(
            "a",
            Ty::Real,
            1.0,
            "Coefficient of the first time derivative",
        )
        .def(
            "b",
            Ty::Real,
            0.0,
            "Coefficient of the second time derivative",
        )
}
fn time_derivatives(b: &mut Build) -> Obj {
    if b.p.real("b")? != 0.0 {
        return Err(
            Error::not_ported("second time derivatives are not ported yet").at(b.p.loc_of("b")),
        );
    }
    let v = if b.p.is_set("v") {
        partner(b, "Must have the same number of components as 'variable'")?
    } else {
        b.variable()?
    };
    one(Of::Rate, v, b.p.real("a")?)
}

fn p_vector_coef() -> InputParameters {
    none().def("coef", Ty::Real, 0.0, "The coefficient of diffusion")
}
fn vector_coef(b: &mut Build) -> Obj {
    one(Of::Gradient, b.variable()?, b.p.real("coef")?)
}
fn p_vector_coeff_reaction() -> InputParameters {
    none().req(
        "coefficient",
        Ty::Real,
        "The rate coefficient. Positive = sink. Negative = source.",
    )
}
fn vector_coeff_reaction(b: &mut Build) -> Obj {
    one(Of::Value, b.variable()?, b.p.real("coefficient")?)
}
fn p_coupled_diffusion() -> InputParameters {
    p_v().def(
        "state",
        Ty::Enum("current old older"),
        "current",
        "The 'age' of the gradient you want to use for coupled diffusion.",
    )
}
fn coupled_diffusion(b: &mut Build) -> Obj {
    if b.p.option("state")? != "CURRENT" {
        return Err(
            Error::not_ported("gradients of earlier time steps are not ported yet")
                .at(b.p.loc_of("state")),
        );
    }
    let v = partner(b, "The variable and coupled variable have unequal sizes")?;
    one(Of::Gradient, v, -1.0)
}

/// `VectorFunctionReaction`: (test, sign f u).
struct FunctionReaction(Coupled, f64, FunctionRef);
impl Weak for FunctionReaction {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(q.val(self.0) * q.func(c, &self.2) * self.1)
    }
}
fn p_function_reaction() -> InputParameters {
    none()
        .def(
            "sign",
            Ty::Enum("positive=1 negative=-1"),
            "positive",
            "Sign of boundary term in weak form.",
        )
        .def(
            "function",
            Ty::Str,
            "1.0",
            "Function coefficient multiplier for field.",
        )
}
fn function_reaction(b: &mut Build) -> Obj {
    let sign = if b.p.option("sign")? == "NEGATIVE" {
        -1.0
    } else {
        1.0
    };
    Ok(Box::new(FunctionReaction(
        b.variable()?,
        sign,
        b.function("function")?,
    )))
}

/// `VectorCoupledGradientTimeDerivative`: (test, d grad v / dt).
struct GradientRate(Coupled, usize);
impl Weak for GradientRate {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(q.grad_dot(self.0)[self.1])
    }
}
fn gradient_rate(b: &mut Build) -> Obj {
    Ok(Box::new(GradientRate(b.grad_dot("v")?, b.comp)))
}

/// `ADCoupledVectorConvection`: (test, w . grad u), with w a vector variable or the x row of
/// its gradient.
struct Convection {
    u: Coupled,
    w: Vec<Coupled>,
    row: bool,
}
impl Weak for Convection {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let g = q.grad(self.u);
        let mut s = T::default();
        if self.row {
            let r = q.grad(self.w[0]);
            for k in 0..3 {
                s += r[k] * g[k];
            }
        } else {
            for (&w, g) in self.w.iter().zip(g) {
                s += q.val(w) * g;
            }
        }
        Flux::source(s)
    }
}
fn p_vector_convection() -> InputParameters {
    none()
        .def(
            "use_grad_row",
            Ty::Bool,
            false,
            "Use first row of gradient.",
        )
        .req(
            "velocity_vector",
            Ty::Strs,
            "Velocity Vector for the Convection ADKernel",
        )
}
fn vector_convection(b: &mut Build) -> Obj {
    Ok(Box::new(Convection {
        u: b.variable()?,
        w: b.components("velocity_vector")?,
        row: b.p.bool("use_grad_row")?,
    }))
}

// ---- boundary conditions -----------------------------------------------------------------------

/// (test, a (u - f(t, x))).
struct Robin(Coupled, f64, Component);
impl Weak for Robin {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source((q.val(self.0) - q.func_of(|p| self.2.value(c, p))) * self.1)
    }
}
/// (test, a u - f(t, x)).
struct Flow(Coupled, f64, Component);
impl Weak for Flow {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(q.val(self.0) * self.1 - q.func_of(|p| self.2.value(c, p)))
    }
}
fn number(v: f64) -> Component {
    Component::Own(std::sync::Arc::new(crate::Constant(v)))
}

fn p_array_vacuum() -> InputParameters {
    none().opt(
        "alpha",
        Ty::Reals,
        "Ratio between directional gradient and solution",
    )
}
fn wrong_size(b: &Build, what: &str) -> Result<String> {
    Ok(format!(
        "Number of {what} must equal number of variable components ({}).",
        b.count()?
    ))
}
fn array_vacuum(b: &mut Build) -> Obj {
    let alpha = entry(b, "alpha", 1.0, &wrong_size(b, "values")?)?;
    Ok(Box::new(Flow(b.variable()?, alpha / 2.0, number(0.0))))
}
fn p_array_neumann() -> InputParameters {
    none().opt(
        "value",
        Ty::Reals,
        "The value of the gradient on the boundary.",
    )
}
fn array_neumann(b: &mut Build) -> Obj {
    let v = entry(b, "value", 0.0, &wrong_size(b, "values")?)?;
    Ok(Box::new(Flow(b.variable()?, 0.0, number(v))))
}
fn p_array_robin() -> InputParameters {
    p_array_neumann().opt(
        "alpha",
        Ty::Reals,
        "The Robin coefficient of each component",
    )
}
fn array_robin(b: &mut Build) -> Obj {
    const SIZE: &str = "Must have as many entries as the variable has components";
    let (h, a) = (entry(b, "value", 0.0, SIZE)?, entry(b, "alpha", 0.0, SIZE)?);
    Ok(Box::new(Flow(b.variable()?, a, number(h))))
}
fn p_array_penalty() -> InputParameters {
    none().def("penalty", Ty::Real, 4, "Penalty scalar").req(
        "value",
        Ty::Reals,
        "Boundary value of the array variable",
    )
}
fn array_penalty(b: &mut Build) -> Obj {
    let v = entry(b, "value", 0.0, &wrong_size(b, "'values'")?)?;
    Ok(Box::new(Robin(
        b.variable()?,
        b.p.real("penalty")?,
        number(v),
    )))
}
fn p_vector_penalty() -> InputParameters {
    let mut p = none().req("penalty", Ty::Real, "The penalty coefficient");
    for n in ["x_exact_sln", "y_exact_sln", "z_exact_sln"] {
        p = p.def(n, Ty::Str, 0, "The exact solution for this component");
    }
    p
}
fn vector_penalty(b: &mut Build) -> Obj {
    Ok(Box::new(Robin(
        b.variable()?,
        b.p.real("penalty")?,
        Component::Own(by_axis(b, "", "_exact_sln")?),
    )))
}
fn p_vector_neumann() -> InputParameters {
    let mut p = none();
    for n in ["function_x", "function_y", "function_z"] {
        p = p.def(n, Ty::Str, 0, "The function for this component");
    }
    p
}
fn vector_neumann(b: &mut Build) -> Obj {
    let f = Component::Own(by_axis(b, "function_", "")?);
    Ok(Box::new(Flow(b.variable()?, 0.0, f)))
}
fn p_vector_robin() -> InputParameters {
    none()
        .def(
            "value",
            Ty::Point,
            "0 0 0",
            "Inhomogeneous value subtracted from the variable for Robin boundary condition.",
        )
        .def(
            "coefficient",
            Ty::Real,
            1.0,
            "Coefficient multiplier for the Robin boundary condition term.",
        )
}
fn vector_robin(b: &mut Build) -> Obj {
    let v = b.p.point("value")?[b.comp];
    Ok(Box::new(Robin(
        b.variable()?,
        b.p.real("coefficient")?,
        number(v),
    )))
}

/// u - f(t, x) at nodes.
struct Dirichlet {
    u: Coupled,
    f: Component,
    preset: bool,
}
impl Nodal for Dirichlet {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> T {
        q.val(self.u) - q.func_of(|p| self.f.value(c, p))
    }
    fn preset(&self, c: &Ctx, p: &Point) -> Option<f64> {
        self.preset.then(|| self.f.value(c, p))
    }
}
fn p_values(ty: Ty) -> InputParameters {
    none().req(
        "values",
        ty,
        "The values the components must take on the boundary",
    )
}
fn p_array_dirichlet() -> InputParameters {
    p_values(Ty::Reals)
}
fn array_dirichlet(b: &mut Build) -> NodalR {
    let v = entry(b, "values", 0.0, &wrong_size(b, "'values'")?)?;
    Ok(Box::new(Dirichlet {
        u: b.variable()?,
        f: number(v),
        preset: false,
    }))
}
fn p_vector_dirichlet() -> InputParameters {
    p_values(Ty::Point)
}
fn vector_dirichlet(b: &mut Build) -> NodalR {
    Ok(Box::new(Dirichlet {
        u: b.variable()?,
        f: number(b.p.point("values")?[b.comp]),
        preset: false,
    }))
}
fn p_function_dirichlet() -> InputParameters {
    let mut p = p_component("0");
    for n in ["x_exact_soln", "y_exact_soln", "z_exact_soln"] {
        p = p.opt(
            n,
            Ty::Str,
            "Deprecated name of the function of this component.",
        );
    }
    p
}
fn function_dirichlet(b: &mut Build) -> NodalR {
    let old = format!("{}_exact_soln", XYZ[b.comp]);
    let f = if b.p.is_set(&old) && !b.p.is_set("function") {
        Component::Own(b.function(&old)?)
    } else {
        Component::read(b)?
    };
    Ok(Box::new(Dirichlet {
        u: b.variable()?,
        f,
        preset: false,
    }))
}
fn p_ad_function_dirichlet() -> InputParameters {
    p_component("0")
        .def(
            "preset",
            Ty::Bool,
            true,
            "Whether or not to preset the BC (apply the value before the solve begins).",
        )
        .only(&[
            ("set_x_comp", "true"),
            ("set_y_comp", "true"),
            ("set_z_comp", "true"),
        ])
}
fn ad_function_dirichlet(b: &mut Build) -> NodalR {
    Ok(Box::new(Dirichlet {
        u: b.variable()?,
        f: Component::read(b)?,
        preset: b.p.bool("preset")?,
    }))
}

// ---- materials ---------------------------------------------------------------------------------

struct Values(Vec<f64>);
impl Material for Values {
    fn eval<T: Scalar>(&self, _: &Ctx, _: &Qp<T>, out: &mut [T]) {
        for (o, &v) in out.iter_mut().zip(&self.0) {
            *o = T::cst(v);
        }
    }
}
fn p_array(ty: Ty) -> InputParameters {
    none()
        .req(
            "prop_name",
            Ty::Str,
            "The name of the property this material will have",
        )
        .req(
            "prop_value",
            ty,
            "The values associated with the named property",
        )
        .only(&[("constant_on", "SUBDOMAIN")])
}
fn p_constant_array() -> InputParameters {
    p_array(Ty::Reals)
}
fn constant_array(b: &mut Build) -> Result<Box<dyn MaterialObj>> {
    let (name, v) = (b.p.str("prop_name")?, b.p.reals("prop_value")?);
    b.declare(&name, v.len())?;
    b.env.arrays.insert(name, (v.len(), None, b.p.name.clone()));
    Ok(Box::new(Values(v)))
}
fn p_constant_2d() -> InputParameters {
    p_array(Ty::Str)
}
fn constant_2d(b: &mut Build) -> Result<Box<dyn MaterialObj>> {
    let (name, text) = (b.p.str("prop_name")?, b.p.str("prop_value")?);
    let rows: Vec<Vec<f64>> = text
        .split(';')
        .map(|r| r.split_whitespace().map(str::parse).collect())
        .collect::<std::result::Result<_, _>>()
        .map_err(|_| b.p.err("prop_value", "invalid matrix"))?;
    let cols = rows[0].len();
    if rows.iter().any(|r| r.len() != cols) {
        return Err(b
            .p
            .err("prop_value", "the rows of the matrix have different sizes"));
    }
    b.declare(&name, rows.len() * cols)?;
    b.env
        .arrays
        .insert(name, (rows.len(), Some(cols), b.p.name.clone()));
    Ok(Box::new(Values(rows.concat())))
}

// ---- initial conditions ------------------------------------------------------------------------

struct Initial(Component);
impl Ic for Initial {
    fn value(&self, c: &Ctx, p: &Point) -> f64 {
        self.0.value(c, p)
    }
}
type IcR = Result<Box<dyn Ic>>;
fn p_array_constant_ic() -> InputParameters {
    none().req("value", Ty::Reals, "The values to be set in IC")
}
fn array_constant_ic(b: &mut Build) -> IcR {
    let v = entry(
        b,
        "value",
        0.0,
        "'value' size is inconsistent to the number of components of the array variable",
    )?;
    Ok(Box::new(Initial(number(v))))
}
fn p_array_function_ic() -> InputParameters {
    p_functions("function")
}
fn array_function_ic(b: &mut Build) -> IcR {
    Ok(Box::new(Initial(listed(
        b,
        "function",
        "Number of functions does not agree with the number of array variable components",
    )?)))
}
fn p_vector_constant_ic() -> InputParameters {
    none()
        .req("x_value", Ty::Real, "The x value to be set in IC")
        .def("y_value", Ty::Real, 0, "The y value to be set in IC")
        .def("z_value", Ty::Real, 0, "The z value to be set in IC")
}
fn vector_constant_ic(b: &mut Build) -> IcR {
    let v = b.p.real(&format!("{}_value", XYZ[b.comp]))?;
    Ok(Box::new(Initial(number(v))))
}
fn p_vector_function_ic() -> InputParameters {
    p_component("0")
}
fn vector_function_ic(b: &mut Build) -> IcR {
    Ok(Box::new(Initial(Component::read(b)?)))
}

// ---- auxiliary kernels -------------------------------------------------------------------------

type AuxR = Result<Box<dyn Aux>>;
struct Copy(Coupled);
impl Aux for Copy {
    fn value(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        q.val(self.0)
    }
}
struct FunctionAux(Component);
impl Aux for FunctionAux {
    fn value(&self, c: &Ctx, q: &Qp<f64>) -> f64 {
        self.0.value(c, &q.p)
    }
}
fn p_array_variable() -> InputParameters {
    none().req("array_variable", Ty::Strs, "The name of the array variable")
}
fn p_array_component() -> InputParameters {
    p_array_variable().def(
        "component",
        Ty::Uint,
        0,
        "Component of the array variable to be extracted",
    )
}
/// Component `component` of the variable named by `param`.
fn pick(b: &Build, param: &str) -> Result<Coupled> {
    let k = b.p.uint("component")?;
    b.components(param)?.get(k).copied().ok_or_else(|| {
        b.p.err(
            "component",
            format_args!("Exceeds the number of components of '{param}'"),
        )
    })
}
fn array_component(b: &mut Build) -> AuxR {
    Ok(Box::new(Copy(pick(b, "array_variable")?)))
}
fn p_vector_variable() -> InputParameters {
    none().req(
        "vector_variable",
        Ty::Strs,
        "The variable from which to compute the component",
    )
}
fn p_vector_component() -> InputParameters {
    p_vector_variable().req(
        "component",
        Ty::Enum("x=0 y=1 z=2"),
        "The component to compute",
    )
}
fn vector_component(b: &mut Build) -> AuxR {
    let c = b.p.option("component")?.to_lowercase();
    let v = b.components("vector_variable")?;
    let k = XYZ.iter().position(|a| *a == c).unwrap_or(0);
    // a vector variable has no component beyond the dimension of the mesh
    Ok(Box::new(Copy(
        v.get(k).copied().unwrap_or(Coupled::Const(0.0)),
    )))
}

/// `VectorVariableMagnitudeAux`.
struct Magnitude(Vec<Coupled>);
impl Aux for Magnitude {
    fn value(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        self.0.iter().map(|&v| q.val(v).powi(2)).sum::<f64>().sqrt()
    }
}
fn magnitude(b: &mut Build) -> AuxR {
    Ok(Box::new(Magnitude(b.components("vector_variable")?)))
}

/// `ArrayVarReductionAux`.
struct Reduction(Vec<(Coupled, f64)>, String);
impl Aux for Reduction {
    fn value(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        let v = self.0.iter().map(|&(v, w)| (q.val(v), w));
        let sum = || v.clone().map(|(v, w)| v * w).sum::<f64>();
        match self.1.as_str() {
            "MAX" => v.fold(f64::NEG_INFINITY, |a, (v, _)| a.max(v)),
            "MIN" => v.fold(f64::INFINITY, |a, (v, _)| a.min(v)),
            "SUM" => sum(),
            _ => sum() / self.0.iter().map(|t| t.1).sum::<f64>(),
        }
    }
}
fn p_reduction() -> InputParameters {
    p_array_variable()
        .def(
            "value_type",
            Ty::Enum("max=0 min=1 sum=2 average=3"),
            "sum",
            "Type of reduction operation. Options are max, min, sum, and average.",
        )
        .opt(
            "weights",
            Ty::Reals,
            "Relevant when 'value_type' is sum or average.",
        )
}
fn reduction(b: &mut Build) -> AuxR {
    let (v, kind) = (b.components("array_variable")?, b.p.option("value_type")?);
    let w = if b.p.is_set("weights") {
        b.p.reals("weights")?
    } else {
        vec![1.0; v.len()]
    };
    if w.len() != v.len() {
        return Err(b.p.err("weights", format_args!("The number of values provided is {} but the number of components for the variable provided by 'array_variable' is {}", w.len(), v.len())));
    }
    if b.p.is_set("weights") && kind != "AVERAGE" && kind != "SUM" {
        return Err(b.p.err(
            "weights",
            "Is only meant to be be used when 'value_type' is average or sum",
        ));
    }
    Ok(Box::new(Reduction(v.into_iter().zip(w).collect(), kind)))
}

fn p_vector_function_aux() -> InputParameters {
    none().req("function", Ty::Str, "The function to use as the value.")
}
fn vector_function_aux(b: &mut Build) -> AuxR {
    Ok(Box::new(FunctionAux(Component::Of(
        b.function("function")?,
        b.comp,
    ))))
}
fn p_function_array() -> InputParameters {
    p_functions("functions")
}
fn function_array(b: &mut Build) -> AuxR {
    let text = format!(
        "Number of functions must be equal to the number of components of array variable {}",
        b.p.str("variable")?
    );
    Ok(Box::new(FunctionAux(listed(b, "functions", &text)?)))
}

/// `ParsedVectorAux`: a component of a vector variable from its own expression.
struct ParsedVector {
    expr: Expr,
    args: Vec<Coupled>,
    xyzt: bool,
}
impl Aux for ParsedVector {
    fn value(&self, c: &Ctx, q: &Qp<f64>) -> f64 {
        let mut a: Vec<f64> = self.args.iter().map(|&v| q.val(v)).collect();
        if self.xyzt {
            a.extend([q.p[0], q.p[1], q.p[2], c.t]);
        }
        self.expr.eval(&a)
    }
}
fn p_parsed_vector() -> InputParameters {
    none()
        .req(
            "expression_x",
            Ty::Str,
            "Parsed function expression to compute the x component",
        )
        .def(
            "expression_y",
            Ty::Str,
            "0",
            "Parsed function expression to compute the y component",
        )
        .def(
            "expression_z",
            Ty::Str,
            "0",
            "Parsed function expression to compute the z component",
        )
        .opt(
            "coupled_variables",
            Ty::Strs,
            "Vector of coupled variable names",
        )
        .opt(
            "coupled_vector_variables",
            Ty::Strs,
            "Vector of coupled variable names",
        )
        .def(
            "use_xyzt",
            Ty::Bool,
            false,
            "Make coordinate (x,y,z) and time (t) variables available in the function expression.",
        )
        .ignored(&[
            "enable_jit",
            "enable_ad_cache",
            "enable_auto_optimize",
            "disable_fpoptimizer",
        ])
        .unported(&["evalerror_behavior", "epsilon"])
        .unported(&["constant_names", "constant_expressions"])
}
fn parsed_vector(b: &mut Build) -> AuxR {
    let mut names = b.p.strs("coupled_variables");
    let mut args = b.coupled_list("coupled_variables")?;
    for n in b.p.strs("coupled_vector_variables") {
        let v = b.components_of("coupled_vector_variables", &n)?;
        args.push(v.get(b.comp).copied().unwrap_or(Coupled::Const(0.0)));
        names.push(n);
    }
    let xyzt = b.p.bool("use_xyzt")?;
    if xyzt {
        names.extend(["x", "y", "z", "t"].map(String::from));
    }
    let names: Vec<&str> = names.iter().map(String::as_str).collect();
    let param = format!("expression_{}", XYZ[b.comp]);
    let text = b.p.str(&param)?;
    let expr = Expr::parse(&text, &names).map_err(|e| {
        b.p.err(&param, format_args!("Invalid function\n{text}\n{e}"))
    })?;
    Ok(Box::new(ParsedVector { expr, args, xyzt }))
}

// ---- postprocessors ----------------------------------------------------------------------------

type PpR = Result<Postprocessor>;
struct Value(Coupled);
impl Sampler for Value {
    fn at(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        q.val(self.0)
    }
}
fn p_integral() -> InputParameters {
    none()
        .req(
            "variable",
            Ty::Strs,
            "The name of the array variable that this object operates on",
        )
        .def(
            "component",
            Ty::Uint,
            0,
            "Component of the array variable to be integrated",
        )
}
fn integral(b: &mut Build) -> PpR {
    Ok(Postprocessor::Volume(
        Box::new(Value(pick(b, "variable")?)),
        Reduce::Sum,
    ))
}

/// Squared difference of a vector field and a vector function.
struct VectorError(Vec<(Coupled, Component)>);
impl Sampler for VectorError {
    fn at(&self, c: &Ctx, q: &Qp<f64>) -> f64 {
        self.0
            .iter()
            .map(|(v, f)| (q.val(*v) - f.value(c, &q.p)).powi(2))
            .sum()
    }
}
fn p_vector_error() -> InputParameters {
    let mut p = none()
        .def(
            "function",
            Ty::Str,
            0,
            "The vector analytical solution to compare against",
        )
        .opt("variable", Ty::Strs, "The vector FE solution");
    for n in ["function_x", "function_y", "function_z"] {
        p = p.def(n, Ty::Str, 0, "The analytical solution for this component");
    }
    for n in ["var_x", "var_y", "var_z"] {
        p = p.def(n, Ty::Strs, "0.0", "The FE solution in this direction");
    }
    p
}
fn vector_error(b: &mut Build) -> PpR {
    let any = |p: &str| XYZ.iter().any(|a| b.p.is_set(&format!("{p}_{a}")));
    let (vf, sf) = (b.p.is_set("function"), any("function"));
    let (vv, sv) = (b.p.is_set("variable"), any("var"));
    for (a, c, param, text) in [
        (vf, sf, "function", "'function' and 'function_{x,y,z}'"),
        (vv, sv, "variable", "'variable' and 'var_{x,y,z}'"),
    ] {
        if a == c {
            let state = if a { "set" } else { "unset" };
            return Err(b.p.err(
                param,
                format_args!("The {text} parameters cannot both be {state}."),
            ));
        }
    }
    let own = if vv {
        b.components("variable")?
    } else {
        vec![]
    };
    let mut terms = Vec::new();
    for (k, a) in XYZ.iter().enumerate() {
        let v = if vv {
            own.get(k).copied().unwrap_or(Coupled::Const(0.0))
        } else {
            b.coupled(&format!("var_{a}"))?
        };
        let f = if vf {
            Component::Of(b.function("function")?, k)
        } else {
            Component::Own(b.function(&format!("function_{a}"))?)
        };
        terms.push((v, f));
    }
    Ok(Postprocessor::Volume(
        Box::new(VectorError(terms)),
        Reduce::Root,
    ))
}

/// `ADArraySideFluxIntegral` of the test application.
struct NormalGradient(Coupled);
impl Sampler for NormalGradient {
    fn at(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        let g = q.grad(self.0);
        (0..3).map(|k| g[k] * q.normal[k]).sum()
    }
}
fn p_side_flux() -> InputParameters {
    p_v().req("component", Ty::Uint, "The array component to integrate")
}
fn side_flux(b: &mut Build) -> PpR {
    Ok(Postprocessor::Side(
        Box::new(NormalGradient(pick(b, "v")?)),
        Reduce::Sum,
    ))
}

// ---- registry ----------------------------------------------------------------------------------

type P = fn() -> InputParameters;
const fn k(name: &'static str, p: P, b: fn(&mut Build) -> Obj) -> Class {
    Class::new(name, Base::Kernel, p, Builder::Weak(b)).on(Field::Array)
}
const fn kv(name: &'static str, p: P, b: fn(&mut Build) -> Obj) -> Class {
    k(name, p, b).on(Field::Vector)
}
const fn i(name: &'static str, p: P, b: fn(&mut Build) -> Obj) -> Class {
    Class::new(name, Base::IntegratedBc, p, Builder::Weak(b)).on(Field::Array)
}
const fn n(name: &'static str, p: P, b: fn(&mut Build) -> NodalR) -> Class {
    Class::new(name, Base::NodalBc, p, Builder::Nodal(b)).on(Field::Array)
}
const fn ic(name: &'static str, p: P, b: fn(&mut Build) -> IcR) -> Class {
    Class::new(name, Base::Ic, p, Builder::Ic(b)).on(Field::Array)
}
const fn a(name: &'static str, p: P, b: fn(&mut Build) -> AuxR) -> Class {
    Class::new(name, Base::AuxKernel, p, Builder::Aux(b))
}
const fn m(name: &'static str, p: P, b: fn(&mut Build) -> Result<Box<dyn MaterialObj>>) -> Class {
    Class::new(name, Base::Material, p, Builder::Material(b))
}
const fn pp(name: &'static str, p: P, b: fn(&mut Build) -> PpR) -> Class {
    Class::new(name, Base::Postprocessor, p, Builder::Postprocessor(b))
}

pub(crate) const CLASSES: &[Class] = &[
    k("ArrayDiffusion", p_array_diffusion, array_diffusion),
    k("ADArrayDiffusion", none, diffusion),
    k("ArrayReaction", p_array_reaction, array_reaction),
    k("ADArrayReaction", p_array_reaction, array_reaction),
    k("ArrayTimeDerivative", p_array_time, array_time).timed(),
    k("ArrayBodyForce", || p_functions("function"), array_force),
    k(
        "ArrayCoupledForce",
        p_array_coupled_force,
        array_coupled_force,
    ),
    k("ArrayCoupledTimeDerivative", p_v, coupled_time),
    k(
        "ADArrayCoupledValueGradient",
        p_value_gradient,
        value_gradient,
    ),
    k(
        "ADArrayCoupledTimeDerivatives",
        p_time_derivatives,
        time_derivatives,
    ),
    k(
        "CoupledArrayForce",
        p_coupled_array_force,
        coupled_array_force,
    )
    .on(Field::Standard),
    kv("VectorDiffusion", none, diffusion),
    kv("ADVectorDiffusion", none, diffusion),
    kv("VectorBodyForce", p_vector_force, vector_force),
    kv(
        "VectorFunctionReaction",
        p_function_reaction,
        function_reaction,
    ),
    kv("VectorTimeDerivative", p_lumping, time).timed(),
    kv("CoefVectorTimeDerivative", p_functor_rate, functor_rate).timed(),
    kv("ADVectorTimeDerivative", none, time).timed(),
    kv("VectorCoupledTimeDerivative", p_v, coupled_time),
    kv("VectorCoefDiffusion", p_vector_coef, vector_coef),
    kv(
        "VectorCoeffReaction",
        p_vector_coeff_reaction,
        vector_coeff_reaction,
    ),
    kv(
        "CoupledVectorDiffusion",
        p_coupled_diffusion,
        coupled_diffusion,
    ),
    kv("VectorCoupledGradientTimeDerivative", p_v, gradient_rate),
    kv(
        "ADCoupledVectorConvection",
        p_vector_convection,
        vector_convection,
    )
    .on(Field::Standard),
    i("ArrayVacuumBC", p_array_vacuum, array_vacuum),
    i("ArrayNeumannBC", p_array_neumann, array_neumann),
    i("ADArrayRobinBC", p_array_robin, array_robin),
    i("ArrayPenaltyDirichletBC", p_array_penalty, array_penalty),
    i("VectorPenaltyDirichletBC", p_vector_penalty, vector_penalty).on(Field::Vector),
    i(
        "ADVectorFunctionNeumannBC",
        p_vector_neumann,
        vector_neumann,
    )
    .on(Field::Vector),
    i("ADVectorRobinBC", p_vector_robin, vector_robin).on(Field::Vector),
    n("ArrayDirichletBC", p_array_dirichlet, array_dirichlet),
    n("ADArrayDirichletBC", p_array_dirichlet, array_dirichlet),
    n("VectorDirichletBC", p_vector_dirichlet, vector_dirichlet).on(Field::Vector),
    n(
        "VectorFunctionDirichletBC",
        p_function_dirichlet,
        function_dirichlet,
    )
    .on(Field::Vector),
    n(
        "ADVectorFunctionDirichletBC",
        p_ad_function_dirichlet,
        ad_function_dirichlet,
    )
    .on(Field::Vector),
    m("GenericConstantArray", p_constant_array, constant_array),
    m("GenericConstant2DArray", p_constant_2d, constant_2d),
    m("ADGenericConstant2DArray", p_constant_2d, constant_2d),
    ic("ArrayConstantIC", p_array_constant_ic, array_constant_ic),
    ic("ArrayFunctionIC", p_array_function_ic, array_function_ic),
    ic("VectorConstantIC", p_vector_constant_ic, vector_constant_ic).on(Field::Vector),
    ic("VectorFunctionIC", p_vector_function_ic, vector_function_ic).on(Field::Vector),
    a("ArrayVariableComponent", p_array_component, array_component),
    a("ArrayVarReductionAux", p_reduction, reduction),
    a(
        "VectorVariableComponentAux",
        p_vector_component,
        vector_component,
    ),
    a("VectorVariableMagnitudeAux", p_vector_variable, magnitude),
    a(
        "VectorFunctionAux",
        p_vector_function_aux,
        vector_function_aux,
    )
    .on(Field::Vector),
    a("ParsedVectorAux", p_parsed_vector, parsed_vector).on(Field::Vector),
    a("FunctionArrayAux", p_function_array, function_array).on(Field::Array),
    pp(
        "ElementIntegralArrayVariablePostprocessor",
        p_integral,
        integral,
    ),
    pp("ElementVectorL2Error", p_vector_error, vector_error),
    pp("ADArraySideFluxIntegral", p_side_flux, side_flux),
];

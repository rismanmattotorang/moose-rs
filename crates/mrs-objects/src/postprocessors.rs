// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Postprocessors, ported from `framework/src/postprocessors`.

use crate::build::{Base, Build, Builder, Class};
use crate::functions::FunctionRef;
use crate::{Coupled, Ctx, Field, Prop, Qp};
use mrs_core::Result;
use mrs_expr::Expr;
use mrs_mesh::Point;
use mrs_params::{InputParameters, Ty};

/// A postprocessor value or a constant given in its place.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PpRef {
    Slot(usize),
    Const(f64),
}
impl PpRef {
    #[inline]
    pub fn get(self, c: &Ctx) -> f64 {
        match self {
            Self::Slot(_) => self.of(c.pps),
            Self::Const(v) => v,
        }
    }
    /// The value in another set of values, such as the old ones.
    #[inline]
    pub fn of(self, values: &[f64]) -> f64 {
        match self {
            Self::Slot(i) => values.get(i).copied().unwrap_or(0.0),
            Self::Const(v) => v,
        }
    }
}

/// How the values of a [`Sampler`] combine to one number.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Reduce {
    /// Integral (sum over nodes for nodal samplers).
    Sum,
    /// Integral divided by the measure (or number of nodes).
    Average,
    /// Square root of the integral.
    Root,
    Max,
    Min,
}

/// A quantity evaluated at quadrature points or nodes.
pub trait Sampler: Send + Sync {
    fn at(&self, c: &Ctx, q: &Qp<f64>) -> f64;
    /// For extremes: the quantity whose extreme decides where the value is taken.
    fn key(&self, c: &Ctx, q: &Qp<f64>) -> f64 {
        self.at(c, q)
    }
    /// Whether point `q` of an element or side belongs to the integral and to the measure.
    fn counts(&self, _c: &Ctx, _site: crate::Site, _q: usize) -> bool {
        true
    }
}

/// Extreme over time.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Extreme {
    Max,
    Min,
    AbsMax,
    AbsMin,
}
impl Extreme {
    /// The value before the first one is seen.
    pub fn start(self) -> f64 {
        match self {
            Self::Max => -f64::MAX,
            Self::AbsMax => 0.0,
            Self::Min | Self::AbsMin => f64::MAX,
        }
    }
    pub fn of(self, v: f64) -> f64 {
        match self {
            Self::Max | Self::Min => v,
            Self::AbsMax | Self::AbsMin => v.abs(),
        }
    }
    pub fn better(self, a: f64, b: f64) -> f64 {
        match self {
            Self::Max | Self::AbsMax => a.max(b),
            Self::Min | Self::AbsMin => a.min(b),
        }
    }
}

/// Search for a value along a line (`FindValueOnLine`).
pub struct OnLine {
    pub v: Coupled,
    pub start: Point,
    pub end: Point,
    pub target: f64,
    pub required: bool,
    pub default: f64,
    pub depth: usize,
    pub tol: f64,
}

/// Quantities that are not integrals; evaluated by the problem.
pub enum General {
    /// `scale * f(t, point)`; coordinates and time may come from postprocessors.
    Function {
        f: FunctionRef,
        point: [PpRef; 3],
        time: Option<PpRef>,
        scale: f64,
    },
    PointValue {
        v: Coupled,
        at: Point,
    },
    NodeValue {
        v: Coupled,
        node: usize,
        scale: f64,
    },
    ElementValue {
        v: Coupled,
        elem: usize,
    },
    /// Unknowns counted by system: `(nonlinear, auxiliary)`.
    NumDofs {
        nl: bool,
        aux: bool,
    },
    /// Has its value from the start.
    Constant(f64),
    /// Keeps the value that other objects store in it.
    Receiver {
        value: f64,
        /// The old values start with `value` too.
        old: bool,
    },
    /// A formula of time and postprocessor values.
    Of(Box<dyn Fn(&Ctx) -> Result<f64> + Send + Sync>),
    TimeExtreme {
        of: PpRef,
        how: Extreme,
        /// Report the time instead of the value.
        time: bool,
    },
    /// Failed solves, of the current step only or of all steps.
    Failures {
        current: bool,
    },
    /// Change of a postprocessor since the previous step or the start.
    Change {
        of: PpRef,
        initial: bool,
        relative: bool,
        absolute: bool,
        rate: bool,
    },
    OnLine(OnLine),
    NumElements,
    /// Unknowns of a variable, perhaps on one block, above or below a value.
    Count {
        v: Coupled,
        block: Option<i32>,
        value: f64,
        greater: bool,
    },
    /// The largest number of unknowns that one variable has on one element.
    MostDofs,
    /// Quadrature points of all elements.
    Points,
    /// A scalar variable, or its distance from a function of time.
    Scalar(Coupled, Option<FunctionRef>),
    NumNodes,
    TimestepSize,
    Time,
    NonlinearIterations,
    LinearIterations,
    /// Fixed-point iterations of the last solve, with a shift.
    FixedPointIterations(f64),
    AverageElementSize,
    Parsed {
        expr: Expr,
        args: Vec<PpRef>,
        time: bool,
    },
}

impl General {
    /// Value of [`General::Change`]; zero for the other kinds.
    pub fn change(&self, of: PpRef, c: &Ctx) -> f64 {
        let Self::Change {
            initial,
            relative,
            absolute,
            rate,
            ..
        } = *self
        else {
            return 0.0;
        };
        let now = of.get(c);
        let base = match (c.step, initial) {
            (0, _) => now,
            (_, true) => of.of(c.pps_initial),
            (_, false) => of.of(c.pps_old),
        };
        let mut v = now - base;
        if relative {
            v /= base;
        }
        if absolute {
            v = v.abs();
        }
        if rate && c.dt.abs() > 1e-12 {
            v /= c.dt;
        }
        v
    }
}

/// A postprocessor as built from its parameters.
pub enum Postprocessor {
    Volume(Box<dyn Sampler>, Reduce),
    Side(Box<dyn Sampler>, Reduce),
    /// Over the nodes that carry the variable.
    Nodal(Box<dyn Sampler>, Reduce, Coupled),
    General(General),
    /// A user object or vector postprocessor.
    User(Box<dyn crate::user::UserObject>),
}
type R = Result<Postprocessor>;

fn none() -> InputParameters {
    InputParameters::new()
}
fn p_var() -> InputParameters {
    none().req(
        "variable",
        Ty::Str,
        "The name of the variable that this object operates on",
    )
}

/// Integrand of the variable: value, absolute value, or square.
pub(crate) struct Value(pub Coupled, pub fn(f64) -> f64);
impl Sampler for Value {
    fn at(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        (self.1)(q.val(self.0))
    }
}
/// Squared error against a function: value and/or gradient part.
struct Error2 {
    v: Coupled,
    f: FunctionRef,
    value: bool,
    grad: bool,
}
impl Sampler for Error2 {
    fn at(&self, c: &Ctx, q: &Qp<f64>) -> f64 {
        let mut e = 0.0;
        if self.value {
            e += (q.val(self.v) - self.f.value(c, &q.p)).powi(2);
        }
        if self.grad {
            let (g, h) = (q.grad(self.v), self.f.gradient(c, &q.p));
            e += (0..3).map(|k| (g[k] - h[k]).powi(2)).sum::<f64>();
        }
        e
    }
}
/// Absolute error against a function.
struct Error1(Coupled, FunctionRef);
impl Sampler for Error1 {
    fn at(&self, c: &Ctx, q: &Qp<f64>) -> f64 {
        (q.val(self.0) - self.1.value(c, &q.p)).abs()
    }
}
/// Time derivative of a variable.
struct Rate(Coupled);
impl Sampler for Rate {
    fn at(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        q.dot(self.0)
    }
}
/// The first variable where the second one, or its absolute value, is extreme.
struct ByProxy(Coupled, Coupled, bool);
impl Sampler for ByProxy {
    fn at(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        q.val(self.0)
    }
    fn key(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        let v = q.val(self.1);
        if self.2 { v.abs() } else { v }
    }
}
pub(crate) struct FunctionValue(pub FunctionRef);
impl Sampler for FunctionValue {
    fn at(&self, c: &Ctx, q: &Qp<f64>) -> f64 {
        self.0.value(c, &q.p)
    }
}
pub(crate) struct MaterialValue(pub Prop);
impl Sampler for MaterialValue {
    fn at(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        q.prop(self.0)
    }
}
struct One;
impl Sampler for One {
    fn at(&self, _: &Ctx, _: &Qp<f64>) -> f64 {
        1.0
    }
}
/// -D grad u . n
pub(crate) struct NormalFlux(pub Coupled, pub Prop);
impl Sampler for NormalFlux {
    fn at(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        let g = q.grad(self.0);
        -q.prop(self.1) * (0..3).map(|k| g[k] * q.normal[k]).sum::<f64>()
    }
}

const ID: fn(f64) -> f64 = |x| x;
const SQ: fn(f64) -> f64 = |x| x * x;

fn p_integral() -> InputParameters {
    p_var().def(
        "use_absolute_value",
        Ty::Bool,
        false,
        "Whether to use absolute value of the variable or not",
    )
}
fn value(b: &Build) -> Result<Box<dyn Sampler>> {
    let abs = b.p.declares("use_absolute_value") && b.p.bool("use_absolute_value")?;
    Ok(Box::new(Value(
        b.variable()?,
        if abs { f64::abs } else { ID },
    )))
}
fn integral(b: &mut Build) -> R {
    Ok(Postprocessor::Volume(value(b)?, Reduce::Sum))
}
fn average(b: &mut Build) -> R {
    Ok(Postprocessor::Volume(value(b)?, Reduce::Average))
}
fn l2_norm(b: &mut Build) -> R {
    Ok(Postprocessor::Volume(
        Box::new(Value(b.variable()?, SQ)),
        Reduce::Root,
    ))
}
/// `ElementL2Difference`
struct Gap2([Coupled; 2]);
impl Sampler for Gap2 {
    fn at(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        SQ(q.val(self.0[0]) - q.val(self.0[1]))
    }
}
fn l2_difference(b: &mut Build) -> R {
    let gap = Gap2([b.variable()?, b.coupled("other_variable")?]);
    Ok(Postprocessor::Volume(Box::new(gap), Reduce::Root))
}
fn p_l2_difference() -> InputParameters {
    p_var().req("other_variable", Ty::Str, "The variable to compare to")
}
fn side_integral(b: &mut Build) -> R {
    Ok(Postprocessor::Side(value(b)?, Reduce::Sum))
}
fn side_average(b: &mut Build) -> R {
    Ok(Postprocessor::Side(value(b)?, Reduce::Average))
}

fn p_error() -> InputParameters {
    p_var().req(
        "function",
        Ty::Str,
        "The analytic solution to compare against",
    )
}
fn error(b: &mut Build, value: bool, grad: bool) -> Result<Box<dyn Sampler>> {
    Ok(Box::new(Error2 {
        v: b.variable()?,
        f: b.function("function")?,
        value,
        grad,
    }))
}
fn l2_error(b: &mut Build) -> R {
    Ok(Postprocessor::Volume(error(b, true, false)?, Reduce::Root))
}
fn h1_semi_error(b: &mut Build) -> R {
    Ok(Postprocessor::Volume(error(b, false, true)?, Reduce::Root))
}
fn h1_error(b: &mut Build) -> R {
    Ok(Postprocessor::Volume(error(b, true, true)?, Reduce::Root))
}
fn nodal_l2_error(b: &mut Build) -> R {
    Ok(Postprocessor::Nodal(
        error(b, true, false)?,
        Reduce::Root,
        b.variable()?,
    ))
}
fn nodal_l2_norm(b: &mut Build) -> R {
    let v = b.variable()?;
    Ok(Postprocessor::Nodal(
        Box::new(Value(v, SQ)),
        Reduce::Root,
        v,
    ))
}
fn nodal_average(b: &mut Build) -> R {
    let v = b.variable()?;
    Ok(Postprocessor::Nodal(
        Box::new(Value(v, ID)),
        Reduce::Average,
        v,
    ))
}
fn p_nodal_sum() -> InputParameters {
    p_var().unported(&["unique_node_execute"])
}
fn nodal_sum(b: &mut Build) -> R {
    let v = b.variable()?;
    Ok(Postprocessor::Nodal(Box::new(Value(v, ID)), Reduce::Sum, v))
}

fn p_extreme() -> InputParameters {
    p_var()
        .def(
            "value_type",
            Ty::Enum("max min max_abs"),
            "max",
            "Type of extreme value to return.",
        )
        .opt(
            "proxy_variable",
            Ty::Str,
            "The name of the variable to use to identify the location at which the variable value should be taken; if not provided, this defaults to the 'variable'.",
        )
}
fn extreme(b: &Build) -> Result<(Box<dyn Sampler>, Reduce)> {
    let t = b.p.option("value_type")?;
    let v = b.variable()?;
    let proxy = if b.p.is_set("proxy_variable") {
        b.coupled("proxy_variable")?
    } else {
        v
    };
    Ok((
        Box::new(ByProxy(v, proxy, t == "MAX_ABS")),
        if t == "MIN" { Reduce::Min } else { Reduce::Max },
    ))
}
fn element_extreme(b: &mut Build) -> R {
    let (s, r) = extreme(b)?;
    Ok(Postprocessor::Volume(s, r))
}
fn side_extreme(b: &mut Build) -> R {
    let (s, r) = extreme(b)?;
    Ok(Postprocessor::Side(s, r))
}
fn nodal_extreme(b: &mut Build) -> R {
    let (s, r) = extreme(b)?;
    Ok(Postprocessor::Nodal(s, r, b.variable()?))
}

fn p_function() -> InputParameters {
    none().def(
        "function",
        Ty::Str,
        1,
        "The name of the function to integrate",
    )
}
fn p_volume_function() -> InputParameters {
    none().req("function", Ty::Str, "The name of the function to integrate")
}
fn function_integral(b: &mut Build) -> R {
    Ok(Postprocessor::Volume(
        Box::new(FunctionValue(b.function("function")?)),
        Reduce::Sum,
    ))
}
fn function_side_integral(b: &mut Build) -> R {
    Ok(Postprocessor::Side(
        Box::new(FunctionValue(b.function("function")?)),
        Reduce::Sum,
    ))
}
fn p_material() -> InputParameters {
    none().req("mat_prop", Ty::Str, "The name of the material property")
}
fn material_integral(b: &mut Build) -> R {
    Ok(Postprocessor::Volume(
        Box::new(MaterialValue(b.prop("mat_prop")?)),
        Reduce::Sum,
    ))
}
fn material_average(b: &mut Build) -> R {
    Ok(Postprocessor::Volume(
        Box::new(MaterialValue(b.prop("mat_prop")?)),
        Reduce::Average,
    ))
}
fn volume(_: &mut Build) -> R {
    Ok(Postprocessor::Volume(Box::new(One), Reduce::Sum))
}
fn area(_: &mut Build) -> R {
    Ok(Postprocessor::Side(Box::new(One), Reduce::Sum))
}

fn p_flux() -> InputParameters {
    p_var()
        .req("diffusivity", Ty::Str, "The name of the diffusivity material property that will be used in the flux computation.")
        .unported(&["functor_diffusivity"])
}
fn flux(b: &mut Build) -> Result<Box<dyn Sampler>> {
    Ok(Box::new(NormalFlux(b.variable()?, b.prop("diffusivity")?)))
}
fn flux_integral(b: &mut Build) -> R {
    Ok(Postprocessor::Side(flux(b)?, Reduce::Sum))
}
fn flux_average(b: &mut Build) -> R {
    Ok(Postprocessor::Side(flux(b)?, Reduce::Average))
}

fn p_function_value() -> InputParameters {
    none()
        .req(
            "function",
            Ty::Str,
            "The function which supplies the postprocessor value.",
        )
        .def(
            "point",
            Ty::Strs,
            "0 0 0",
            "A point in space to be given to the function",
        )
        .def(
            "scale_factor",
            Ty::Real,
            1,
            "A scale factor to be applied to the function",
        )
        .opt(
            "time",
            Ty::Str,
            "The time at which to evaluate the function",
        )
        .opt(
            "indirect_dependencies",
            Ty::Strs,
            "Postprocessors the function reads, which are computed first",
        )
}
fn function_value(b: &mut Build) -> R {
    for n in b.p.strs("indirect_dependencies") {
        b.pp_named("indirect_dependencies", &n)?;
    }
    let names = b.p.strs("point");
    let mut point = [PpRef::Const(0.0); 3];
    if names.len() > 3 {
        return Err(b.p.err("point", "a point has at most three coordinates"));
    }
    for (p, n) in point.iter_mut().zip(&names) {
        *p = b.pp_named("point", n)?;
    }
    let time = b.p.is_set("time").then(|| b.pp("time")).transpose()?;
    let f = b.function("function")?;
    Ok(Postprocessor::General(General::Function {
        f,
        point,
        time,
        scale: b.p.real("scale_factor")?,
    }))
}

fn p_control_point() -> InputParameters {
    none()
        .req(
            "function",
            Ty::Str,
            "The function which supplies the postprocessor value.",
        )
        .def(
            "point",
            Ty::Point,
            "0 0 0",
            "A point in space to be given to the function Default: (0, 0, 0)",
        )
        .def(
            "scale_factor",
            Ty::Real,
            1,
            "A scale factor to be applied to the function",
        )
}
fn control_point(b: &mut Build) -> R {
    Ok(Postprocessor::General(General::Function {
        f: b.function("function")?,
        point: b.p.point("point")?.map(PpRef::Const),
        time: None,
        scale: b.p.real("scale_factor")?,
    }))
}

fn p_control_parameter() -> InputParameters {
    none().req("parameter", Ty::Str, "The input parameter to control, the name must be complete (e.g. Kernels/object/param_name).")
}
/// The value changes only with the parameter, and then all objects are built again.
fn control_parameter(b: &mut Build) -> R {
    let name = b.p.str("parameter")?;
    let Some(&v) = b.env.numbers.get(&name) else {
        let object = name.rsplit_once('/').map_or("", |n| n.0);
        let known = |k: &String| k.rsplit_once('/').is_some_and(|k| k.0 == object);
        return Err(match b.env.numbers.keys().any(known) {
            true => (b.p).obj_err(format_args!("Unable to locate the parameter: {name}")),
            false => (b.p).obj_err(format_args!("Unknown InputParameters object {object}")),
        });
    };
    Ok(Postprocessor::General(General::Of(Box::new(move |_| {
        Ok(v)
    }))))
}

fn p_point() -> InputParameters {
    p_var().req(
        "point",
        Ty::Point,
        "The physical point where the solution will be evaluated.",
    )
}
fn point(b: &mut Build) -> R {
    Ok(Postprocessor::General(General::PointValue {
        v: b.variable()?,
        at: b.p.point("point")?,
    }))
}
fn p_node() -> InputParameters {
    p_var()
        .req("nodeid", Ty::Uint, "The ID of the node where we monitor")
        .def(
            "scale_factor",
            Ty::Real,
            1,
            "A scale factor to be applied to the variable",
        )
}
fn node(b: &mut Build) -> R {
    Ok(Postprocessor::General(General::NodeValue {
        v: b.variable()?,
        node: b.p.uint("nodeid")?,
        scale: b.p.real("scale_factor")?,
    }))
}
fn p_elem() -> InputParameters {
    p_var().req(
        "elementid",
        Ty::Uint,
        "The ID of the element where we monitor",
    )
}
fn elem(b: &mut Build) -> R {
    Ok(Postprocessor::General(General::ElementValue {
        v: b.variable()?,
        elem: b.p.uint("elementid")?,
    }))
}

fn p_dofs() -> InputParameters {
    none().def("system", Ty::Enum("NL AUX ALL"), "ALL", "The system(s) for which you want to retrieve the number of DOFs (NL, AUX, ALL). Default == ALL")
}
fn dofs(b: &mut Build) -> R {
    let s = b.p.option("system")?;
    Ok(Postprocessor::General(General::NumDofs {
        nl: s != "AUX",
        aux: s != "NL",
    }))
}
fn p_elems() -> InputParameters {
    none().only(&[("elem_filter", "ACTIVE")])
}
fn elems(_: &mut Build) -> R {
    Ok(Postprocessor::General(General::NumElements))
}
fn nodes(_: &mut Build) -> R {
    Ok(Postprocessor::General(General::NumNodes))
}
fn dt(_: &mut Build) -> R {
    Ok(Postprocessor::General(General::TimestepSize))
}
fn p_its() -> InputParameters {
    none().only(&[("accumulate_over_step", "false")])
}
fn nl_its(_: &mut Build) -> R {
    Ok(Postprocessor::General(General::NonlinearIterations))
}
fn l_its(_: &mut Build) -> R {
    Ok(Postprocessor::General(General::LinearIterations))
}
fn p_fixed_its() -> InputParameters {
    none().def("get_index_instead_of_count", Ty::Bool, false, "If true, get the current fixed point iteration index instead of the number of fixed point iterations taken, shifting by -1")
}
fn fixed_its(b: &mut Build) -> R {
    let shift = match b.p.bool("get_index_instead_of_count")? {
        true => -1.0,
        false => 0.0,
    };
    Ok(Postprocessor::General(General::FixedPointIterations(shift)))
}
fn relative_difference(b: &mut Build) -> R {
    let args = vec![b.pp("value1")?, b.pp("value2")?];
    formula(
        "if(abs(b)<=1e-12, abs(a - b), abs((a - b)/b))",
        &["a", "b"],
        args,
    )
}
fn elem_size(_: &mut Build) -> R {
    Ok(Postprocessor::General(General::AverageElementSize))
}

fn p_parsed() -> InputParameters {
    none()
        .req("expression", Ty::Str, "function expression")
        .opt("pp_names", Ty::Strs, "Post-processors arguments")
        .opt(
            "pp_symbols",
            Ty::Strs,
            "Symbol associated with each post-processor argument",
        )
        .opt(
            "constant_names",
            Ty::Strs,
            "Vector of constants used in the parsed function (use this for kB etc.)",
        )
        .opt(
            "constant_expressions",
            Ty::Strs,
            "Vector of values for the constants in constant_names (can be an FParser expression)",
        )
        .def(
            "use_t",
            Ty::Bool,
            false,
            "Make time (t) variable available in the function expression.",
        )
        .unported(&["function"])
}
fn parsed(b: &mut Build) -> R {
    let names = b.p.strs("pp_names");
    let args = names
        .iter()
        .map(|n| b.pp_named("pp_names", n))
        .collect::<Result<_>>()?;
    let mut symbols = if b.p.is_set("pp_symbols") {
        b.p.strs("pp_symbols")
    } else {
        names.clone()
    };
    if symbols.len() != names.len() {
        return Err(b.p.err(
            "pp_symbols",
            "pp_symbols must be the same length as pp_names.",
        ));
    }
    let time = b.p.bool("use_t")?;
    if time {
        symbols.push("t".into());
    }
    let expr = crate::materials::expression(b, "expression", &symbols)?;
    Ok(Postprocessor::General(General::Parsed { expr, args, time }))
}
/// Builds a parsed postprocessor from a fixed formula.
fn formula(text: &str, vars: &[&str], args: Vec<PpRef>) -> R {
    let expr = Expr::parse(text, vars).map_err(|e| mrs_core::Error::input(e.to_string()))?;
    Ok(Postprocessor::General(General::Parsed {
        expr,
        args,
        time: false,
    }))
}
fn p_scale() -> InputParameters {
    none()
        .req("value", Ty::Str, "The postprocessor to be scaled")
        .def("scaling_factor", Ty::Real, 1.0, "The scaling factor")
}
fn scale(b: &mut Build) -> R {
    let args = vec![b.pp("value")?, PpRef::Const(b.p.real("scaling_factor")?)];
    formula("a * b", &["a", "b"], args)
}
fn p_difference() -> InputParameters {
    none()
        .req("value1", Ty::Str, "First value")
        .req("value2", Ty::Str, "Second value")
}
fn difference(b: &mut Build) -> R {
    let args = vec![b.pp("value1")?, b.pp("value2")?];
    formula("a - b", &["a", "b"], args)
}

fn l1_error(b: &mut Build) -> R {
    let e = Error1(b.variable()?, b.function("function")?);
    Ok(Postprocessor::Volume(Box::new(e), Reduce::Sum))
}
fn average_rate(b: &mut Build) -> R {
    let v = Rate(b.variable()?);
    Ok(Postprocessor::Volume(Box::new(v), Reduce::Average))
}
fn p_indexed() -> InputParameters {
    none()
        .req("property", Ty::Str, "The name of the material property")
        .opt("component", Ty::Ints, "Index vector of the scalar component to extract from the material property (empty for scalar properties)")
}
/// A component of a property of any tensor order.
fn indexed(b: &mut Build) -> Result<Box<dyn Sampler>> {
    let name = b.p.str("property")?;
    let Some(size) = b.env.props.slots.get(&name).map(|s| s.1) else {
        return Err(b.p.obj_err(format_args!(
            "The non-AD material property '{name}' does not exist"
        )));
    };
    let (order, dim) = match size {
        1 => (0, 1),
        2 | 3 => (1, size),
        9 => (2, 3),
        27 => (3, 3),
        _ => (4, 3),
    };
    let index = b.p.ints("component")?;
    if index.len() != order {
        return Err(b.p.obj_err(format_args!(
            "Material property '{name}' is {order}-dimensional, but an index vector of size {} was supplied to select a component. It looks like you were expecting the material property to have a different type.",
            index.len()
        )));
    }
    if index.iter().any(|&i| i < 0 || i as usize >= dim) {
        return Err(b.p.err("component", "the index is out of range"));
    }
    let at = index.iter().fold(0, |a, &i| a * dim + i as usize);
    let slot = b.prop_slot(&name, size)?;
    Ok(Box::new(MaterialValue(Prop::At(slot + at))))
}
fn side_material_integral(b: &mut Build) -> R {
    Ok(Postprocessor::Side(indexed(b)?, Reduce::Sum))
}
fn side_material_average(b: &mut Build) -> R {
    Ok(Postprocessor::Side(indexed(b)?, Reduce::Average))
}

fn general(g: General) -> R {
    Ok(Postprocessor::General(g))
}
fn p_receiver() -> InputParameters {
    none().def("default", Ty::Real, 0, "The default value").def(
        "initialize_old",
        Ty::Bool,
        true,
        "Initialize the old postprocessor value with the default value",
    )
}
fn receiver(b: &mut Build) -> R {
    general(General::Receiver {
        value: b.p.real("default")?,
        old: b.p.bool("initialize_old")?,
    })
}
fn p_constant() -> InputParameters {
    none().def("value", Ty::Real, 0, "The value")
}
fn constant(b: &mut Build) -> R {
    general(General::Constant(b.p.real("value")?))
}
fn p_vars() -> InputParameters {
    none().def("system", Ty::Enum("NL AUX ALL"), "ALL", "The system(s) for which you want to retrieve the number of variables (NL, AUX, ALL). Default == ALL")
}
/// Counts as libMesh: a vector or scalar variable is one, an array variable one per component.
fn vars(b: &mut Build) -> R {
    let s = b.p.option("system")?;
    let mut n = 0;
    if s != "AUX" {
        n += b.env.solution.len();
    }
    if s != "NL" {
        n += b.env.aux.len();
    }
    let whole = [Field::Vector, Field::Scalar];
    for (_, of) in b.env.fields.values().filter(|f| whole.contains(&f.0)) {
        let counted = match of.first() {
            Some(Coupled::Sol(_)) => s != "AUX",
            Some(Coupled::Aux(_)) => s != "NL",
            _ => false,
        };
        if counted {
            n -= of.len() - 1;
        }
    }
    general(General::Constant(n as f64))
}
fn empty(_: &mut Build) -> R {
    general(General::Of(Box::new(|_| Ok(0.0))))
}
fn p_chain() -> InputParameters {
    none().req(
        "chain_control_data_name",
        Ty::Str,
        "Chain control data name",
    )
}
fn chain(b: &mut Build) -> R {
    let name = b.p.str("chain_control_data_name")?;
    let Some(i) = b.env.chain.iter().position(|c| c.0 == name) else {
        return Err(b.p.obj_err(format_args!(
            "The chain control data '{name}' does not exist."
        )));
    };
    general(General::Of(Box::new(move |c| Ok(c.chain[i]))))
}
fn p_linear() -> InputParameters {
    none()
        .req("pp_names", Ty::Strs, "List of post-processors")
        .req(
            "pp_coefs",
            Ty::Reals,
            "List of linear combination coefficients for each post-processor",
        )
        .def("b", Ty::Real, 0, "Additional value to add to sum")
}
fn linear(b: &mut Build) -> R {
    let (names, coefs) = (b.p.strs("pp_names"), b.p.reals("pp_coefs")?);
    if names.len() != coefs.len() {
        return Err(b
            .p
            .obj_err("The list parameters 'pp_names' and 'pp_coefs' must have the same length"));
    }
    let mut terms = Vec::new();
    for (n, c) in names.iter().zip(coefs) {
        terms.push((c, b.pp_named("pp_names", n)?));
    }
    let start = b.p.real("b")?;
    general(General::Of(Box::new(move |c| {
        Ok(terms.iter().fold(start, |s, (k, p)| s + k * p.get(c)))
    })))
}
fn p_change() -> InputParameters {
    let p = none().req("postprocessor", Ty::Str, "The name of the postprocessor");
    [
        ("change_with_respect_to_initial", "Compute change with respect to initial value instead of previous value"),
        ("compute_relative_change", "Compute magnitude of relative change instead of change"),
        ("take_absolute_value", "Option to take absolute value of change"),
        ("divide_by_dt", "If true, divide by the time step size. This may only be enabled if 'change_with_respect_to_initial' is 'false'."),
    ]
    .into_iter()
    .fold(p, |p, (n, d)| p.def(n, Ty::Bool, false, d))
}
fn change(b: &mut Build) -> R {
    let (initial, rate) = (
        b.p.bool("change_with_respect_to_initial")?,
        b.p.bool("divide_by_dt")?,
    );
    if initial && rate {
        return Err(b.p.obj_err("The parameter 'divide_by_dt' may only be set to 'true' if 'change_with_respect_to_initial' is 'false', since this is assumed to be unintended."));
    }
    general(General::Change {
        of: b.pp("postprocessor")?,
        initial,
        relative: b.p.bool("compute_relative_change")?,
        absolute: b.p.bool("take_absolute_value")?,
        rate,
    })
}
fn p_time_extreme() -> InputParameters {
    none()
        .req(
            "postprocessor",
            Ty::Str,
            "The name of the postprocessor used for reporting time extreme values",
        )
        .def(
            "value_type",
            Ty::Enum("max min abs_max abs_min"),
            "max",
            "Type of extreme value to return.",
        )
        .def(
            "output_type",
            Ty::Enum("extreme_value time"),
            "extreme_value",
            "The extreme value, or the time at which it occurred.",
        )
}
fn time_extreme(b: &mut Build) -> R {
    general(General::TimeExtreme {
        of: b.pp("postprocessor")?,
        how: match b.p.option("value_type")?.as_str() {
            "MIN" => Extreme::Min,
            "ABS_MAX" => Extreme::AbsMax,
            "ABS_MIN" => Extreme::AbsMin,
            _ => Extreme::Max,
        },
        time: b.p.option("output_type")? == "TIME",
    })
}
fn p_failures() -> InputParameters {
    none().def(
        "current_time_step_only",
        Ty::Bool,
        false,
        "Count only the failed solves of the current time step, which is reset to zero when a time step converges.",
    )
}
fn failures(b: &mut Build) -> R {
    general(General::Failures {
        current: b.p.bool("current_time_step_only")?,
    })
}
fn p_on_line() -> InputParameters {
    none()
        .opt("start_point", Ty::Point, "Start point of the sampling line.")
        .opt("end_point", Ty::Point, "End point of the sampling line.")
        .opt("target", Ty::Real, "Target value to locate.")
        .def("error_if_not_found", Ty::Bool, true, "If true, stop with error if target value is not found on the line. If false, return default_value.")
        .def("default_value", Ty::Real, -1, "Value to return if target value is not found on line and error_if_not_found is false.")
        .def("depth", Ty::Uint, 36, "Maximum number of bisections to perform.")
        .def("tol", Ty::Real, 1e-10, "Stop search if a value is found that is equal to the target with this tolerance applied.")
        .opt("v", Ty::Strs, "Variable to inspect")
}
fn on_line(b: &mut Build) -> R {
    general(General::OnLine(OnLine {
        v: b.coupled("v")?,
        start: b.p.point("start_point")?,
        end: b.p.point("end_point")?,
        target: b.p.real("target")?,
        required: b.p.bool("error_if_not_found")?,
        default: b.p.real("default_value")?,
        depth: b.p.uint("depth")?,
        tol: b.p.real("tol")?,
    }))
}

const fn p(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> R) -> Class {
    Class::new(name, Base::Postprocessor, p, Builder::Postprocessor(b))
}
pub(crate) const CLASSES: &[Class] = &[
    p("ElementIntegralVariablePostprocessor", p_integral, integral),
    p("ElementAverageValue", p_integral, average),
    p("ElementL2Norm", p_integral, l2_norm),
    p("ElementL2Error", p_error, l2_error),
    p("ElementL2Difference", p_l2_difference, l2_difference),
    p("ElementH1SemiError", p_error, h1_semi_error),
    p("ElementH1Error", p_error, h1_error),
    p("ElementExtremeValue", p_extreme, element_extreme),
    p("SideExtremeValue", p_extreme, side_extreme),
    p("ElementL1Error", p_error, l1_error),
    p("ElementAverageTimeDerivative", p_integral, average_rate),
    p(
        "SideIntegralMaterialProperty",
        p_indexed,
        side_material_integral,
    ),
    p(
        "ADSideIntegralMaterialProperty",
        p_indexed,
        side_material_integral,
    ),
    p(
        "SideAverageMaterialProperty",
        p_indexed,
        side_material_average,
    ),
    p(
        "ADSideAverageMaterialProperty",
        p_indexed,
        side_material_average,
    ),
    p("ChainControlDataPostprocessor", p_chain, chain),
    p("Receiver", p_receiver, receiver),
    p("EmptyPostprocessor", none, empty),
    p("ConstantPostprocessor", p_constant, constant),
    p("NumVars", p_vars, vars),
    p("LinearCombinationPostprocessor", p_linear, linear),
    p("ChangeOverTimePostprocessor", p_change, change),
    p("TimeExtremeValue", p_time_extreme, time_extreme),
    p("NumFailedTimeSteps", p_failures, failures),
    p("FindValueOnLine", p_on_line, on_line),
    p("NodalL2Error", p_error, nodal_l2_error),
    p("NodalL2Norm", p_var, nodal_l2_norm),
    p("NodalSum", p_nodal_sum, nodal_sum),
    p("AverageNodalVariableValue", p_var, nodal_average),
    p("NodalExtremeValue", p_extreme, nodal_extreme),
    p("SideIntegralVariablePostprocessor", p_var, side_integral),
    p("SideAverageValue", p_var, side_average),
    p("SideDiffusiveFluxIntegral", p_flux, flux_integral),
    p("SideDiffusiveFluxAverage", p_flux, flux_average),
    p("ADSideDiffusiveFluxIntegral", p_flux, flux_integral),
    p("ADSideDiffusiveFluxAverage", p_flux, flux_average),
    p(
        "FunctionElementIntegral",
        p_volume_function,
        function_integral,
    ),
    p("FunctionSideIntegral", p_function, function_side_integral),
    p(
        "ElementIntegralMaterialProperty",
        p_material,
        material_integral,
    ),
    p(
        "ElementAverageMaterialProperty",
        p_material,
        material_average,
    ),
    p(
        "ADElementIntegralMaterialProperty",
        p_material,
        material_integral,
    ),
    p(
        "ADElementAverageMaterialProperty",
        p_material,
        material_average,
    ),
    p("VolumePostprocessor", none, volume),
    p("AreaPostprocessor", none, area),
    p(
        "FunctionValuePostprocessor",
        p_function_value,
        function_value,
    ),
    p("TestControlPointPP", p_control_point, control_point),
    p(
        "RealControlParameterReporter",
        p_control_parameter,
        control_parameter,
    ),
    p("PointValue", p_point, point),
    p("NodalVariableValue", p_node, node),
    p("ElementalVariableValue", p_elem, elem),
    p("NumDOFs", p_dofs, dofs),
    p("NumElements", p_elems, elems),
    p("NumNodes", none, nodes),
    p("TimestepSize", none, dt),
    p("TimePostprocessor", none, |_| {
        Ok(Postprocessor::General(General::Time))
    }),
    p("NumNonlinearIterations", p_its, nl_its),
    p("NumLinearIterations", none, l_its),
    p("NumFixedPointIterations", p_fixed_its, fixed_its),
    p("AverageElementSize", none, elem_size),
    p("ParsedPostprocessor", p_parsed, parsed),
    p("ScalePostprocessor", p_scale, scale),
    p("DifferencePostprocessor", p_difference, difference),
    p(
        "RelativeDifferencePostprocessor",
        p_difference,
        relative_difference,
    ),
];

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Postprocessors, ported from `framework/src/postprocessors`.

use crate::build::{Base, Build, Builder, Class};
use crate::functions::FunctionRef;
use crate::{Coupled, Ctx, Prop, Qp};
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
            Self::Slot(i) => c.pps.get(i).copied().unwrap_or(0.0),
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
    NumElements,
    NumNodes,
    TimestepSize,
    NonlinearIterations,
    LinearIterations,
    AverageElementSize,
    Parsed {
        expr: Expr,
        args: Vec<PpRef>,
        time: bool,
    },
}

/// A postprocessor as built from its parameters.
pub enum Postprocessor {
    Volume(Box<dyn Sampler>, Reduce),
    Side(Box<dyn Sampler>, Reduce),
    /// Over the nodes that carry the variable.
    Nodal(Box<dyn Sampler>, Reduce, Coupled),
    General(General),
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
struct Value(Coupled, fn(f64) -> f64);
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
struct FunctionValue(FunctionRef);
impl Sampler for FunctionValue {
    fn at(&self, c: &Ctx, q: &Qp<f64>) -> f64 {
        self.0.value(c, &q.p)
    }
}
struct MaterialValue(Prop);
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
struct NormalFlux(Coupled, Prop);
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
        .unported(&["proxy_variable"])
}
fn extreme(b: &Build) -> Result<(Box<dyn Sampler>, Reduce)> {
    let t = b.p.option("value_type")?;
    let f = if t == "MAX_ABS" { f64::abs } else { ID };
    Ok((
        Box::new(Value(b.variable()?, f)),
        if t == "MIN" { Reduce::Min } else { Reduce::Max },
    ))
}
fn element_extreme(b: &mut Build) -> R {
    let (s, r) = extreme(b)?;
    Ok(Postprocessor::Volume(s, r))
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
        .ignored(&["indirect_dependencies"])
}
fn function_value(b: &mut Build) -> R {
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

const fn p(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> R) -> Class {
    Class::new(name, Base::Postprocessor, p, Builder::Postprocessor(b))
}
pub(crate) const CLASSES: &[Class] = &[
    p("ElementIntegralVariablePostprocessor", p_integral, integral),
    p("ElementAverageValue", p_integral, average),
    p("ElementL2Norm", p_integral, l2_norm),
    p("ElementL2Error", p_error, l2_error),
    p("ElementH1SemiError", p_error, h1_semi_error),
    p("ElementH1Error", p_error, h1_error),
    p("ElementExtremeValue", p_extreme, element_extreme),
    p("NodalL2Error", p_error, nodal_l2_error),
    p("NodalL2Norm", p_var, nodal_l2_norm),
    p("NodalSum", p_nodal_sum, nodal_sum),
    p("AverageNodalVariableValue", p_var, nodal_average),
    p("NodalExtremeValue", p_extreme, nodal_extreme),
    p("SideIntegralVariablePostprocessor", p_var, side_integral),
    p("SideAverageValue", p_var, side_average),
    p("SideDiffusiveFluxIntegral", p_flux, flux_integral),
    p("SideDiffusiveFluxAverage", p_flux, flux_average),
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
    p("VolumePostprocessor", none, volume),
    p("AreaPostprocessor", none, area),
    p(
        "FunctionValuePostprocessor",
        p_function_value,
        function_value,
    ),
    p("PointValue", p_point, point),
    p("NodalVariableValue", p_node, node),
    p("ElementalVariableValue", p_elem, elem),
    p("NumDOFs", p_dofs, dofs),
    p("NumElements", p_elems, elems),
    p("NumNodes", none, nodes),
    p("TimestepSize", none, dt),
    p("NumNonlinearIterations", p_its, nl_its),
    p("NumLinearIterations", none, l_its),
    p("AverageElementSize", none, elem_size),
    p("ParsedPostprocessor", p_parsed, parsed),
    p("ScalePostprocessor", p_scale, scale),
    p("DifferencePostprocessor", p_difference, difference),
];

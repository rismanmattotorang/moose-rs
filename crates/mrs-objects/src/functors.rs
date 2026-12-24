// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Functors: quantities that are evaluated where they are asked for, whatever they are made of
//! (`Moose::Functor`), the materials that define them (`framework/src/functormaterials`), and
//! small objects that read one.

use crate::build::{Base, Build, Builder, Class};
use crate::functions::FunctionRef;
use crate::ics::{At, Ic};
use crate::postprocessors::{Postprocessor, PpRef, Reduce, Sampler};
use crate::{
    Aux, Coupled, Ctx, Flux, Material, MaterialObj, Nodal, NodalObj, Prop, Qp, Weak, WeakObj,
};
use mrs_ad::Scalar;
use mrs_core::{Error, Result};
use mrs_expr::Expr;
use mrs_mesh::Point;
use mrs_params::{InputParameters, Ty};
use std::sync::Arc;

/// A quantity over space and time.
#[derive(Clone)]
pub enum Functor {
    Function(FunctionRef),
    Field(Coupled),
    Prop(Prop),
    Pp(PpRef),
    /// The time derivative of another.
    Rate(Arc<Functor>),
    Formula(Arc<Formula>),
    /// One for each set of blocks.
    Blocks(Arc<Vec<(Vec<i32>, Functor)>>),
}

/// An expression of other functors, of x, y, z and of the time, in this order.
pub struct Formula {
    expr: Expr,
    args: Vec<Functor>,
}
/// Most arguments of a formula, coordinates and time included.
const ARGS: usize = 20;

impl Functor {
    pub fn value<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> T {
        match self {
            Self::Function(f) => q.func(c, f),
            Self::Field(v) => q.val(*v),
            Self::Prop(p) => q.prop(*p),
            Self::Pp(p) => T::cst(p.get(c)),
            Self::Rate(f) => f.rate(c, q),
            Self::Formula(f) => {
                let mut a = [T::cst(0.0); ARGS];
                let n = f.args.len();
                for (a, f) in a.iter_mut().zip(&f.args) {
                    *a = f.value(c, q);
                }
                for (a, x) in a[n..].iter_mut().zip([q.p[0], q.p[1], q.p[2], c.t]) {
                    *a = T::cst(x);
                }
                f.expr.eval(&a[..n + 4])
            }
            // the blocks are complete where a functor is used, see `covered`
            Self::Blocks(all) => match all.iter().find(|(b, _)| b.contains(&q.block)) {
                Some((_, f)) => f.value(c, q),
                None => T::cst(f64::NAN),
            },
        }
    }
    /// Value at a point outside of an element loop, with the values of variables from `field`;
    /// `None` if that is not known there.
    pub fn lone(&self, c: &Ctx, x: &Point, field: &dyn Fn(Coupled) -> Option<f64>) -> Option<f64> {
        Some(match self {
            Self::Function(f) => f.value(c, x),
            Self::Field(Coupled::Const(v)) => *v,
            Self::Field(v) => field(*v)?,
            Self::Pp(p) => p.get(c),
            Self::Formula(f) => {
                let mut a = Vec::with_capacity(f.args.len() + 4);
                for f in &f.args {
                    a.push(f.lone(c, x, field)?);
                }
                a.extend([x[0], x[1], x[2], c.t]);
                f.expr.eval(&a)
            }
            Self::Prop(_) | Self::Rate(_) | Self::Blocks(_) => return None,
        })
    }
    fn rate<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> T {
        match self {
            Self::Function(f) => T::cst(f.time_derivative(c, &q.p)),
            Self::Field(v) => q.dot(*v),
            _ => T::cst(f64::NAN),
        }
    }
    /// Its time derivative is known.
    fn has_rate(&self) -> bool {
        matches!(self, Self::Function(_) | Self::Field(_))
    }
    /// Whether some part of it fulfils `is`.
    fn any(&self, is: &dyn Fn(&Self) -> bool) -> bool {
        is(self)
            || match self {
                Self::Rate(f) => f.any(is),
                Self::Formula(f) => f.args.iter().any(|a| a.any(is)),
                Self::Blocks(all) => all.iter().any(|(_, f)| f.any(is)),
                _ => false,
            }
    }
    /// It is the same everywhere.
    fn is_uniform(&self) -> bool {
        let varies = |f: &Self| match f {
            Self::Field(v) => !matches!(v, Coupled::Const(_)),
            Self::Formula(f) => {
                let n = f.args.len();
                (n..n + 3).any(|k| f.expr.uses(k))
            }
            Self::Pp(_) | Self::Rate(_) => false,
            Self::Function(_) | Self::Prop(_) | Self::Blocks(_) => true,
        };
        !self.any(&varies)
    }
    /// It depends on variables.
    fn reads_fields(&self) -> bool {
        let field = |f: &Self| match f {
            Self::Field(v) => !matches!(v, Coupled::Const(_)),
            Self::Rate(_) | Self::Prop(_) => true,
            _ => false,
        };
        self.any(&field)
    }
    /// It can be evaluated at a node, where neither a block nor a property is known.
    fn at_nodes(&self) -> bool {
        !self.any(&|f| matches!(f, Self::Prop(_) | Self::Blocks(_)))
    }
}

/// A functor by the name of its material.
#[derive(Clone)]
pub struct Defined {
    pub functor: Functor,
    /// Postprocessors that it reads.
    pub pps: Vec<usize>,
}

impl Build<'_> {
    pub fn functor(&mut self, param: &str) -> Result<Functor> {
        self.functor_named(param, &self.p.str(param)?)
    }
    pub fn functor_named(&mut self, param: &str, name: &str) -> Result<Functor> {
        if let Some(f) = self.env.functors.get(name) {
            let f = f.clone();
            self.pps.extend(&f.pps);
            self.covered(param, name, &f.functor)?;
            return Ok(f.functor);
        }
        if let Some(f) = self.env.functions.get(name) {
            return Ok(Functor::Function(f.clone()));
        }
        if let Some(v) = self.lookup_var(name) {
            return Ok(Functor::Field(v));
        }
        if let Ok(v) = name.parse() {
            return Ok(Functor::Field(Coupled::Const(v)));
        }
        if self.env.props.slots.contains_key(name) {
            return Ok(Functor::Prop(self.prop_named(name)?));
        }
        if self.env.postprocessors.iter().any(|n| n == name) {
            return Ok(Functor::Pp(self.pp_named(param, name)?));
        }
        if self.user_slot(name).is_some() {
            let text = format!("the user object '{name}' as a functor is not ported yet");
            return Err(Error::not_ported(text).at(self.p.loc_of(param)));
        }
        self.function_named(param, name).map(Functor::Function)
    }
    /// The functor must be defined on all blocks of this object.
    fn covered(&self, param: &str, name: &str, f: &Functor) -> Result<()> {
        let Functor::Blocks(all) = f else {
            return Ok(());
        };
        let own = match self.p.declares("block") {
            true => self.p.strs("block"),
            false => Vec::new(),
        };
        let here = |(id, n): &&(i32, String)| {
            own.is_empty() || own.contains(n) || own.contains(&id.to_string())
        };
        let lacks = (self.env.blocks.iter().filter(here))
            .find(|(id, _)| !all.iter().any(|(b, _)| b.contains(id)));
        match lacks {
            Some(lacks) => {
                let text = |(id, n): &(i32, String)| match n.is_empty() {
                    true => id.to_string(),
                    false => format!("'{n}' ({id})"),
                };
                let known: Vec<String> = (self.env.blocks.iter())
                    .filter(|(id, _)| all.iter().any(|(b, _)| b.contains(id)))
                    .map(text)
                    .collect();
                Err(self.p.err(param, format_args!("The provided subdomain {} doesn't exist in the map for lambda functor '{name}'! This is likely because you did not provide a functor material definition on that subdomain.\nSubdomains in the map: {}", text(lacks), known.join(", "))))
            }
            None => Ok(()),
        }
    }
    /// The same for an object that acts at nodes.
    pub fn functor_at_nodes(&mut self, param: &str) -> Result<Functor> {
        let f = self.functor(param)?;
        self.for_nodes(param, &f)?;
        Ok(f)
    }
    pub(crate) fn for_nodes(&self, param: &str, f: &Functor) -> Result<()> {
        if f.at_nodes() {
            return Ok(());
        }
        let text = "at nodes, functors that differ from block to block and material properties are not ported yet";
        Err(Error::not_ported(text).at(self.p.loc_of(param)))
    }
}

fn none() -> InputParameters {
    InputParameters::new()
}

// ---- functor materials --------------------------------------------------------------------

type Made = Result<Vec<(String, Functor)>>;

/// Name of the time derivative (`MathUtils::timeDerivName`).
fn rate_name(name: &str) -> String {
    format!("d{name}_dt")
}

/// `GenericFunctorMaterial`.
fn p_generic() -> InputParameters {
    none()
        .opt(
            "prop_names",
            Ty::Strs,
            "The names of the properties this material will have",
        )
        .opt("prop_values", Ty::Strs, "The corresponding names of the functors that are going to provide the values for the variables")
        .def("define_dot_functors", Ty::Bool, true, "Whether to define additional functors for the time derivative and the time derivative of the gradient")
}
fn generic(b: &mut Build) -> Made {
    let (names, values) = (b.p.strs("prop_names"), b.p.strs("prop_values"));
    if names.len() != values.len() {
        return Err(b.p.obj_err("Number of prop_names must match the number of prop_values for a GenericFunctorMaterial!"));
    }
    if names.iter().any(|n| values.contains(n)) {
        return Err(b.p.err("prop_names", "prop_names should not be the same as any of the prop_values. They can both be functors, and functors may not have the same name."));
    }
    let mut all = Vec::new();
    for (n, v) in names.iter().zip(&values) {
        let f = b.functor_named("prop_values", v)?;
        if b.p.bool("define_dot_functors")? && f.has_rate() {
            all.push((rate_name(n), Functor::Rate(Arc::new(f.clone()))));
        }
        all.push((n.clone(), f));
    }
    Ok(all)
}

/// `ParsedFunctorMaterial`.
fn p_parsed() -> InputParameters {
    none()
        .req("expression", Ty::Str, "Expression to parse for the new functor material")
        .opt("functor_names", Ty::Strs, "Functors to use in the parsed expression")
        .opt("functor_symbols", Ty::Strs, "Symbolic name to use for each functor in 'functor_names' in the parsed expression. If not provided, then the actual functor names must be used in the parsed expression.")
        .req("property_name", Ty::Str, "Name to give the new functor material property")
        // how the expression is compiled
        .ignored(&["enable_jit", "enable_ad_cache", "enable_auto_optimize", "disable_fpoptimizer", "evalerror_behavior"])
        .only(&[("epsilon", "0")])
}
fn parsed(b: &mut Build) -> Made {
    let names = b.p.strs("functor_names");
    let mut symbols = b.p.strs("functor_symbols");
    if symbols.is_empty() {
        symbols.clone_from(&names);
    }
    if symbols.len() != names.len() {
        return Err(b.p.err("functor_symbols", "The number of entries must be equal to either zero or the number of entries in 'functor_names'."));
    }
    let args = (names.iter())
        .map(|n| b.functor_named("functor_names", n))
        .collect::<Result<_>>()?;
    symbols.extend(["x", "y", "z", "t"].map(String::from));
    let text = format!(
        "pi := {:?}; e := {:?}; {}",
        std::f64::consts::PI,
        std::f64::consts::E,
        b.p.str("expression")?
    );
    let symbols: Vec<&str> = symbols.iter().map(String::as_str).collect();
    let expr = Expr::parse(&text, &symbols)
        .map_err(|e| b.p.err("expression", format_args!("Invalid function\n{e}")))?;
    Ok(vec![(b.p.str("property_name")?, formula(b, expr, args)?)])
}
fn formula(b: &Build, expr: Expr, args: Vec<Functor>) -> Result<Functor> {
    if args.len() + 4 > ARGS {
        let text = "a parsed functor of more than 16 others is not ported yet";
        return Err(Error::not_ported(text).at(&b.p.loc));
    }
    Ok(Functor::Formula(Arc::new(Formula { expr, args })))
}
/// The functor that a fixed `text` makes of the functors named by some parameters, in which
/// these stand for a, b, c and so on.
pub fn combine(b: &mut Build, text: &str, params: &[&str]) -> Result<Functor> {
    let args = (params.iter())
        .map(|p| b.functor(p))
        .collect::<Result<_>>()?;
    let symbols = ["a", "b", "c", "d", "f", "g"];
    let mut symbols = symbols[..params.len()].to_vec();
    symbols.extend(["x", "y", "z", "t"]);
    let expr = Expr::parse(text, &symbols).map_err(|e| b.p.obj_err(e))?;
    formula(b, expr, args)
}

const fn fm(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> Made) -> Class {
    Class::new(name, Base::FunctorMaterial, p, Builder::Functors(b))
}

/// `PiecewiseByBlockFunctorMaterial`.
fn p_by_block() -> InputParameters {
    none()
        .req("prop_name", Ty::Str, "The name of the property to declare")
        .req("subdomain_to_prop_value", Ty::Strs, "Map from subdomain to property value. The value may be a constant or any kind of functor (functions, variables, functor material properties)")
}
fn by_block(b: &mut Build) -> Made {
    let param = "subdomain_to_prop_value";
    let mut parts = Vec::new();
    for pair in b.p.strs(param).chunks(2) {
        let [on, name] = pair else {
            return Err(b.p.err(param, "a block has no value"));
        };
        let id = (b.env.blocks.iter()).find(|(id, n)| n == on || id.to_string() == *on);
        let id = id.map(|x| x.0).ok_or_else(|| {
            b.p.err(
                param,
                format_args!("The following subdomain does not exist: {on}"),
            )
        })?;
        parts.push((vec![id], b.functor_named(param, name)?));
    }
    Ok(vec![(
        b.p.str("prop_name")?,
        Functor::Blocks(Arc::new(parts)),
    )])
}

/// `VectorMagnitudeFunctorMaterial`.
fn p_magnitude() -> InputParameters {
    none()
        .opt(
            "x_functor",
            Ty::Str,
            "The functor corresponding to the x component.",
        )
        .def(
            "y_functor",
            Ty::Str,
            0,
            "The functor corresponding to the y component.",
        )
        .def(
            "z_functor",
            Ty::Str,
            0,
            "The functor corresponding to the z component.",
        )
        .req(
            "vector_magnitude_name",
            Ty::Str,
            "The name of the vector magnitude functor that we are creating.",
        )
        .opt(
            "vector_functor",
            Ty::Str,
            "The name of a vector functor that we will take the magnitude of.",
        )
}
fn magnitude(b: &mut Build) -> Made {
    let vector = b.p.is_set("vector_functor");
    for param in ["x_functor", "y_functor", "z_functor"] {
        let set = b.p.is_set(param);
        if (set && vector) || (param == "x_functor" && !set && !vector) {
            return Err(b.p.obj_err(format_args!(
                "Either a '{param}' or 'vector_functor' parameter must be provided to '{}'",
                b.p.name
            )));
        }
    }
    let f = if vector {
        let name = b.p.str("vector_functor")?;
        let parts = match b.env.fields.get(&name) {
            Some((crate::Field::Vector, v)) => v.clone(),
            _ => {
                let text = "vector functors other than vector variables are not ported yet";
                return Err(Error::not_ported(text).at(b.p.loc_of("vector_functor")));
            }
        };
        let args: Vec<Functor> = parts.into_iter().map(Functor::Field).collect();
        let symbols = ["a", "b", "c"];
        let mut symbols = symbols[..args.len()].to_vec();
        let squares: Vec<String> = symbols.iter().map(|s| format!("{s}*{s}")).collect();
        symbols.extend(["x", "y", "z", "t"]);
        let text = format!("sqrt({})", squares.join("+"));
        let expr = Expr::parse(&text, &symbols).map_err(|e| b.p.obj_err(e))?;
        formula(b, expr, args)?
    } else {
        combine(
            b,
            "sqrt(a*a + b*b + c*c)",
            &["x_functor", "y_functor", "z_functor"],
        )?
    };
    Ok(vec![(b.p.str("vector_magnitude_name")?, f)])
}

// ---- objects that read functors -----------------------------------------------------------

/// `FunctorKernel`: (test, s f) or (test, s (f - u)).
struct Source(Functor, f64, Option<Coupled>);
impl Weak for Source {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        let f = self.0.value(c, q);
        Flux::source(match self.2 {
            Some(u) => (f - q.val(u)) * self.1,
            None => f * self.1,
        })
    }
}
fn p_kernel() -> InputParameters {
    none()
        .req("functor", Ty::Str, "Functor to add")
        .req("functor_on_rhs", Ty::Bool, "If true, the functor to add is on the right hand side of the equation. By convention, all terms are moved to the left hand side, so if true, a factor of -1 is applied.")
        .def("mode", Ty::Enum("add=0 target=1"), "add", "The operation mode, 'add' just returns the value of the functor and therefore adds the functor value to the residual; 'target' sets the residual term in such a way that the residual of the variable u vanishes if its value matches the given functor.")
}
fn kernel(b: &mut Build) -> Result<Box<dyn WeakObj>> {
    let sign = if b.p.bool("functor_on_rhs")? {
        -1.0
    } else {
        1.0
    };
    let u = match b.p.option("mode")? == "TARGET" {
        true => Some(b.variable()?),
        false => None,
    };
    Ok(Box::new(Source(b.functor("functor")?, sign, u)))
}

/// `FunctorMatDiffusion` of the test application: (grad test, k grad u).
struct Diffusion(Coupled, Functor);
impl Weak for Diffusion {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        let k = self.1.value(c, q);
        Flux::flux(q.grad(self.0).map(|g| g * k))
    }
}
fn p_diffusion() -> InputParameters {
    none().def("diffusivity", Ty::Str, "D", "The diffusivity value")
}
fn diffusion(b: &mut Build) -> Result<Box<dyn WeakObj>> {
    Ok(Box::new(Diffusion(
        b.variable()?,
        b.functor("diffusivity")?,
    )))
}

/// `FunctorDirichletBC`: u - c f.
struct Fixed {
    u: Coupled,
    f: Functor,
    factor: Functor,
    preset: bool,
}
impl Nodal for Fixed {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> T {
        q.val(self.u) - self.factor.value(c, q) * self.f.value(c, q)
    }
    fn preset(&self, c: &Ctx, p: &Point) -> Option<f64> {
        let q = Qp::<f64>::at_node(*p, &[], &[]);
        (self.preset).then(|| self.factor.value(c, &q) * self.f.value(c, &q))
    }
}
fn p_dirichlet() -> InputParameters {
    none()
        .def(
            "preset",
            Ty::Bool,
            true,
            "Whether or not to preset the BC (apply the value before the solve begins).",
        )
        .req("functor", Ty::Str, "The functor to impose")
        .def(
            "coefficient",
            Ty::Str,
            1.0,
            "An optional functor coefficient to multiply the imposed functor",
        )
}
fn dirichlet(b: &mut Build) -> Result<Box<dyn NodalObj>> {
    let f = b.functor_at_nodes("functor")?;
    let factor = b.functor_at_nodes("coefficient")?;
    // where the value depends on a field, the first iteration imposes it
    let fixed = !f.reads_fields() && !factor.reads_fields();
    Ok(Box::new(Fixed {
        u: b.variable()?,
        f,
        factor,
        preset: b.p.bool("preset")? && fixed,
    }))
}

/// `FunctorNeumannBC`: (test, s c f).
struct Inflow(Functor, Functor, f64);
impl Weak for Inflow {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(self.0.value(c, q) * self.1.value(c, q) * self.2)
    }
}
fn p_neumann() -> InputParameters {
    none()
        .req("functor", Ty::Str, "The functor to impose")
        .def("coefficient", Ty::Str, 1.0, "An optional functor coefficient to multiply the imposed functor")
        .def("flux_is_inward", Ty::Bool, true, "Set to true if a positive evaluation of the provided functor corresponds to a flux in the inward direction; else the outward direction")
}
fn neumann(b: &mut Build) -> Result<Box<dyn WeakObj>> {
    let sign = if b.p.bool("flux_is_inward")? {
        -1.0
    } else {
        1.0
    };
    let (f, c) = (b.functor("functor")?, b.functor("coefficient")?);
    Ok(Box::new(Inflow(f, c, sign)))
}

/// `ADFunctorScalarTestKernel` of the test application: -f at a point.
struct AtPoint(Functor, Point);
impl Weak for AtPoint {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        let q = Qp { p: self.1, ..*q };
        Flux::source(self.0.value(c, &q) * -1.0)
    }
}
fn p_at_point() -> InputParameters {
    none()
        .req("functor", Ty::Str, "The functor to subtract")
        .def(
            "point",
            Ty::Point,
            "0 0 0",
            "The point at which to evaluate the functor",
        )
}
fn at_point(b: &mut Build) -> Result<Box<dyn WeakObj>> {
    let f = b.functor_at_nodes("functor")?;
    if let Functor::Field(Coupled::Sol(_) | Coupled::Aux(_)) = &f {
        let name = b.p.str("functor")?;
        if !matches!(b.env.fields.get(&name), Some((crate::Field::Scalar, _))) {
            return Err(b.p.err(
                "functor",
                format_args!("Evaluation at a point is not supported for functor {name}"),
            ));
        }
    }
    Ok(Box::new(AtPoint(f, b.p.point("point")?)))
}

/// `FunctorIC`.
struct Start(Functor, f64);
impl Ic for Start {
    fn value(&self, c: &Ctx, p: &Point) -> f64 {
        let q = Qp::<f64>::at_node(*p, &[], &[]);
        self.1 * self.0.value(c, &q)
    }
    fn value_at(&self, c: &Ctx, p: &Point, _: At) -> f64 {
        self.value(c, p)
    }
}
fn p_ic() -> InputParameters {
    none()
        .req("functor", Ty::Str, "The initial condition functor.")
        .def(
            "scaling_factor",
            Ty::Real,
            1,
            "Scaling factor to apply on the function",
        )
}
fn ic(b: &mut Build) -> Result<Box<dyn Ic>> {
    let name = b.p.str("functor")?;
    let f = b.functor_at_nodes("functor")?;
    let known = b.env.functions.contains_key(&name) || name.parse::<f64>().is_ok();
    match &f {
        Functor::Field(Coupled::Sol(_) | Coupled::Aux(_))
            if !b.env.functors.contains_key(&name) =>
        {
            return Err(b.p.err(
                "functor",
                "Initializing a variable with another variable is not supported at this time",
            ));
        }
        // upstream reads values of variables here that are not set yet
        f if f.reads_fields() => {
            return Err(b.p.err(
                "functor",
                "the functor depends on a variable, which has no value yet",
            ));
        }
        Functor::Pp(_) if !b.env.preic.contains(&name) => {
            return Err(b.p.err(
                "functor",
                "Functor is a postprocessor and does not have 'force_preic' set to true",
            ));
        }
        _ if known => {}
        _ => {
            let text = "Functor materials or postprocessors should not depend on variables if used in a FunctorIC";
            b.env.remarks.push(format!("{}: {text}", b.p.path));
        }
    }
    Ok(Box::new(Start(f, b.p.real("scaling_factor")?)))
}

/// `TimeDerivativeAux`: c df/dt.
struct Change(Functor, Functor);
impl Aux for Change {
    fn value(&self, c: &Ctx, q: &Qp<f64>) -> f64 {
        self.0.rate(c, q) * self.1.value(c, q)
    }
}
fn p_change() -> InputParameters {
    none()
        .opt("functor", Ty::Str, "Functor to take the time derivative of")
        .def(
            "factor",
            Ty::Str,
            1,
            "Factor to multiply the time derivative by",
        )
}
fn change(b: &mut Build) -> Result<Box<dyn Aux>> {
    if b.is_nodal(b.variable()?) {
        return Err(b
            .p
            .err("variable", "This AuxKernel only supports Elemental fields"));
    }
    let name = b.p.str("functor")?;
    let f = b.functor("functor")?;
    if !f.has_rate() || b.env.functors.contains_key(&name) {
        return Err(b.p.obj_err(format_args!(
            "Element quadrature point time derivative not implemented for functor {name}"
        )));
    }
    Ok(Box::new(Change(f, b.functor("factor")?)))
}

/// `FunctorAux`: c f.
struct Value(Functor, Functor);
impl Aux for Value {
    fn value(&self, c: &Ctx, q: &Qp<f64>) -> f64 {
        self.0.value(c, q) * self.1.value(c, q)
    }
}
fn p_value() -> InputParameters {
    none()
        .req("functor", Ty::Str, "The functor to evaluate")
        .def("factor", Ty::Str, 1, "A factor to apply on the functor")
}
fn value(b: &mut Build) -> Result<Box<dyn Aux>> {
    let (f, factor) = (b.functor("functor")?, b.functor("factor")?);
    if b.is_nodal(b.variable()?) {
        b.for_nodes("functor", &f)?;
        b.for_nodes("factor", &factor)?;
    }
    Ok(Box::new(Value(f, factor)))
}

/// `MaterialFunctorConverter`: ordinary properties with the values of functors.
struct Converter(Vec<Functor>);
impl Material for Converter {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>, out: &mut [T]) {
        for (o, f) in out.iter_mut().zip(&self.0) {
            *o = f.value(c, q);
        }
    }
}
fn p_converter() -> InputParameters {
    none()
        .opt(
            "functors_in",
            Ty::Strs,
            "The names of the functors to convert to regular material properties",
        )
        .opt(
            "ad_props_out",
            Ty::Strs,
            "The names of the output AD properties",
        )
        .opt(
            "reg_props_out",
            Ty::Strs,
            "The names of the output regular properties",
        )
}
fn converter(b: &mut Build) -> Result<Box<dyn MaterialObj>> {
    let names = b.p.strs("functors_in");
    let (plain, ad) = (b.p.strs("reg_props_out"), b.p.strs("ad_props_out"));
    if !plain.is_empty() && !ad.is_empty() {
        return Err(b.p.err("reg_props_out", "We dont support converting functors to both regular and AD material properties in a single instance of 'MaterialFunctorConverter'. Please create two instances, one for regular and one for AD."));
    }
    let out = if ad.is_empty() { plain } else { ad };
    if !out.is_empty() && out.len() != names.len() {
        return Err(b.p.err("functors_in", format_args!("The number of output properties must match the number of input functors, which is {}", names.len())));
    }
    let mut all = Vec::new();
    for (name, to) in names.iter().zip(&out) {
        all.push(b.functor_named("functors_in", name)?);
        b.declare(to, 1)?;
    }
    Ok(Box::new(Converter(all)))
}

/// `ElementExtremeFunctorValue`.
struct Sample(Functor, f64);
impl Sampler for Sample {
    fn at(&self, c: &Ctx, q: &Qp<f64>) -> f64 {
        self.0.value(c, q) * self.1
    }
}
fn p_integral() -> InputParameters {
    none()
        .req(
            "functor",
            Ty::Str,
            "The name of the functor that this object operates on",
        )
        .def(
            "prefactor",
            Ty::Str,
            1,
            "The name of a pre-factor inside the integrand",
        )
        .only(&[("evaluation_type", "QUADRATURE_POINT")])
}
struct Weighted(Functor, Functor);
impl Sampler for Weighted {
    fn at(&self, c: &Ctx, q: &Qp<f64>) -> f64 {
        self.0.value(c, q) * self.1.value(c, q)
    }
}
fn integral(b: &mut Build) -> Result<Postprocessor> {
    let s = Weighted(b.functor("functor")?, b.functor("prefactor")?);
    Ok(Postprocessor::Volume(Box::new(s), Reduce::Sum))
}
fn average(b: &mut Build) -> Result<Postprocessor> {
    let s = Weighted(b.functor("functor")?, b.functor("prefactor")?);
    Ok(Postprocessor::Volume(Box::new(s), Reduce::Average))
}
fn p_extreme() -> InputParameters {
    none()
        .req("functor", Ty::Str, "The name of the functor for which to find the extrema")
        .unported(&["proxy_functor"])
        .def("scale", Ty::Real, 1.0, "Scaling factor to apply to functor value")
        .def("value_type", Ty::Enum("max=0 min=1 max_abs=2"), "max", "Type of extreme value to return. 'max' returns the maximum value. 'min' returns the minimum value. 'max_abs' returns the maximum of the absolute value.")
}
fn extreme(b: &mut Build) -> Result<Postprocessor> {
    let f = b.functor("functor")?;
    if !f.is_uniform() || b.p.option("value_type")? == "MAX_ABS" {
        // upstream evaluates it at the centre of each element
        let text = "the extreme values of functors that vary over space are not ported yet";
        return Err(Error::not_ported(text).at(&b.p.loc));
    }
    let how = match &*b.p.option("value_type")? {
        "MIN" => Reduce::Min,
        _ => Reduce::Max,
    };
    let s = Sample(f, b.p.real("scale")?);
    Ok(Postprocessor::Volume(Box::new(s), how))
}

const fn k(
    name: &'static str,
    p: fn() -> InputParameters,
    b: fn(&mut Build) -> Result<Box<dyn WeakObj>>,
) -> Class {
    Class::new(name, Base::Kernel, p, Builder::Weak(b))
}
const fn pp(
    name: &'static str,
    p: fn() -> InputParameters,
    b: fn(&mut Build) -> Result<Postprocessor>,
) -> Class {
    Class::new(name, Base::Postprocessor, p, Builder::Postprocessor(b))
}
pub(crate) const CLASSES: &[Class] = &[
    fm("GenericFunctorMaterial", p_generic, generic),
    fm("ADGenericFunctorMaterial", p_generic, generic),
    fm("ParsedFunctorMaterial", p_parsed, parsed),
    fm("ADParsedFunctorMaterial", p_parsed, parsed),
    fm("PiecewiseByBlockFunctorMaterial", p_by_block, by_block),
    fm("ADPiecewiseByBlockFunctorMaterial", p_by_block, by_block),
    fm("VectorMagnitudeFunctorMaterial", p_magnitude, magnitude),
    fm("ADVectorMagnitudeFunctorMaterial", p_magnitude, magnitude),
    k("FunctorMatDiffusion", p_diffusion, diffusion),
    k("ADFunctorMatDiffusion", p_diffusion, diffusion),
    Class::new(
        "FunctorDirichletBC",
        Base::NodalBc,
        p_dirichlet,
        Builder::Nodal(dirichlet),
    ),
    Class::new("FunctorAux", Base::AuxKernel, p_value, Builder::Aux(value)),
    pp("ElementIntegralFunctorPostprocessor", p_integral, integral),
    pp(
        "ADElementIntegralFunctorPostprocessor",
        p_integral,
        integral,
    ),
    pp("ElementAverageFunctorPostprocessor", p_integral, average),
    Class::new(
        "FunctorKernel",
        Base::Kernel,
        p_kernel,
        Builder::Weak(kernel),
    ),
    Class::new(
        "FunctorNeumannBC",
        Base::IntegratedBc,
        p_neumann,
        Builder::Weak(neumann),
    ),
    Class::new(
        "ADFunctorScalarTestKernel",
        Base::ScalarKernel,
        p_at_point,
        Builder::Weak(at_point),
    )
    .on(crate::Field::Scalar),
    Class::new("FunctorIC", Base::Ic, p_ic, Builder::Ic(ic)),
    Class::new(
        "TimeDerivativeAux",
        Base::AuxKernel,
        p_change,
        Builder::Aux(change),
    ),
    Class::new(
        "MaterialFunctorConverter",
        Base::Material,
        p_converter,
        Builder::Material(converter),
    ),
    Class::new(
        "ElementExtremeFunctorValue",
        Base::Postprocessor,
        p_extreme,
        Builder::Postprocessor(extreme),
    ),
    Class::new(
        "ADElementExtremeFunctorValue",
        Base::Postprocessor,
        p_extreme,
        Builder::Postprocessor(extreme),
    ),
];

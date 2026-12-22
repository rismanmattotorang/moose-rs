// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Materials, ported from `framework/src/materials`.

use crate::build::{Base, Build, Builder, Class, Functor};
use crate::functions::FunctionRef;
use crate::{Coupled, Ctx, Material, MaterialObj, PpRef, Prop, Qp};
use mrs_ad::Scalar;
use mrs_core::Result;
use mrs_expr::Expr;
use mrs_params::{InputParameters, Ty};

type R = Result<Box<dyn MaterialObj>>;

/// `GenericConstantMaterial`, `GenericConstantVectorMaterial` and AD versions.
struct Constants(Vec<f64>);
impl Material for Constants {
    fn eval<T: Scalar>(&self, _: &Ctx, _: &Qp<T>, out: &mut [T]) {
        out.iter_mut()
            .zip(&self.0)
            .for_each(|(o, &v)| *o = T::cst(v));
    }
}
fn p_constant() -> InputParameters {
    // constants do not depend on the point, so the upstream default has no effect
    p_generic().only(&[("constant_on", "SUBDOMAIN")])
}
fn p_generic() -> InputParameters {
    InputParameters::new()
        .req(
            "prop_names",
            Ty::Strs,
            "The names of the properties this material will have",
        )
        .req(
            "prop_values",
            Ty::Strs,
            "The values associated with the named properties",
        )
}
fn constants(b: &mut Build, size: usize) -> R {
    let names = b.p.strs("prop_names");
    let v =
        b.p.strs("prop_values")
            .iter()
            .map(|s| {
                s.parse()
                    .map_err(|_| b.p.err("prop_values", format_args!("cannot convert '{s}'")))
            })
            .collect::<Result<Vec<f64>>>()?;
    if names.len() * size != v.len() {
        return Err(b.p.obj_err(
            "Number of prop_names must match the number of prop_values for a GenericConstantMaterial!",
        ));
    }
    for n in &names {
        b.declare(n, size)?;
    }
    Ok(Box::new(Constants(v)))
}
fn constant(b: &mut Build) -> R {
    constants(b, 1)
}
fn constant_vector(b: &mut Build) -> R {
    constants(b, 3)
}

/// `GenericFunctionMaterial`, `ADGenericFunctionMaterial`.
struct Functions(Vec<FunctionRef>);
impl Material for Functions {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>, out: &mut [T]) {
        out.iter_mut()
            .zip(&self.0)
            .for_each(|(o, f)| *o = T::cst(f.value(c, &q.p)));
    }
}
fn functions(b: &mut Build) -> R {
    let (names, values) = (b.p.strs("prop_names"), b.p.strs("prop_values"));
    if names.len() != values.len() {
        return Err(b.p.obj_err(
            "Number of prop_names must match the number of prop_values for a GenericFunctionMaterial!",
        ));
    }
    let f = values
        .iter()
        .map(|v| b.function_named("prop_values", v))
        .collect::<Result<_>>()?;
    for n in &names {
        b.declare(n, 1)?;
    }
    Ok(Box::new(Functions(f)))
}

/// `ParsedMaterial`, `DerivativeParsedMaterial` and AD versions: an expression of variables,
/// properties, constants, postprocessors and functors, and its derivatives.
struct ParsedMaterial {
    /// The value and the derivatives, in declaration order.
    exprs: Vec<Expr>,
    /// Variables, and the distance they keep from 0 and 1.
    vars: Vec<(Coupled, Option<f64>)>,
    props: Vec<Prop>,
    pps: Vec<PpRef>,
    extra: Vec<Extra>,
    functors: Vec<Functor>,
    /// Derivatives of `props`.
    slopes: Vec<Prop>,
}
#[derive(Clone, Copy)]
enum Extra {
    Coordinate(usize),
    Time,
    StepSize,
}
impl Material for ParsedMaterial {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>, out: &mut [T]) {
        let mut args: Vec<T> = Vec::with_capacity(16);
        args.extend(self.vars.iter().map(|&(v, tol)| {
            let x = q.val(v);
            match tol {
                Some(t) if x.val() < t => T::cst(t),
                Some(t) if x.val() > 1.0 - t => T::cst(1.0 - t),
                _ => x,
            }
        }));
        args.extend(self.props.iter().map(|&p| q.prop(p)));
        args.extend(self.pps.iter().map(|p| T::cst(p.get(c))));
        args.extend(self.extra.iter().map(|e| {
            T::cst(match *e {
                Extra::Coordinate(k) => q.p[k],
                Extra::Time => c.t,
                Extra::StepSize => c.dt,
            })
        }));
        args.extend(self.functors.iter().map(|f| f.value(c, q)));
        args.extend(self.slopes.iter().map(|&p| q.prop(p)));
        for (o, e) in out.iter_mut().zip(&self.exprs) {
            *o = e.eval(&args);
        }
    }
}
/// `DerivativeMaterialPropertyNameInterface::derivativePropertyName`.
pub(crate) fn derivative_name(base: &str, by: &[String]) -> String {
    let mut by = by.to_vec();
    by.sort();
    let power = |n: usize| {
        if n > 1 {
            format!("^{n}")
        } else {
            String::new()
        }
    };
    let mut name = format!("d{}{base}/", power(by.len()));
    for group in by.chunk_by(|a, b| a == b) {
        name += &format!("d{}{}", group[0], power(group.len()));
    }
    name
}

/// A property named in `material_property_names`: `F`, `a:=F(c,d)`, `D[F(c),c]`, `Old[F]`.
#[derive(Clone)]
struct Described {
    symbol: String,
    base: String,
    depends: Vec<String>,
    by: Vec<String>,
    age: Option<usize>,
}
impl Described {
    fn parse(text: &str) -> Option<Self> {
        let list = |s: &str| -> Vec<String> {
            let parts = s.split(',').map(str::trim).filter(|s| !s.is_empty());
            parts.map(String::from).collect()
        };
        let (symbol, rest) = match text.rsplit_once(":=") {
            Some((n, r)) => (Some(n.to_string()), r),
            None => (None, text),
        };
        let function = |s: &str| -> Option<(String, Vec<String>)> {
            match (s.find('('), s.rfind(')')) {
                (None, None) => Some((s.to_string(), Vec::new())),
                (Some(a), Some(b)) if a < b => Some((s[..a].to_string(), list(&s[a + 1..b]))),
                _ => None,
            }
        };
        let (mut by, mut age) = (Vec::new(), None);
        let (base, depends) = match (rest.find('['), rest.rfind(']')) {
            (None, None) => function(rest)?,
            (Some(a), Some(b)) if a < b => {
                let inner = &rest[a + 1..b];
                match &rest[..a] {
                    "Old" => {
                        age = Some(0);
                        (inner.to_string(), Vec::new())
                    }
                    "Older" => {
                        age = Some(1);
                        (inner.to_string(), Vec::new())
                    }
                    "D" => {
                        let end = inner.rfind(')').map(|k| k + 1);
                        let end = end.or(inner.find(',')).unwrap_or(inner.len());
                        by = list(&inner[end..]);
                        function(inner[..end].trim())?
                    }
                    _ => return None,
                }
            }
            _ => return None,
        };
        Some(Self {
            symbol: symbol.unwrap_or_else(|| base.clone()),
            base,
            depends,
            by,
            age,
        })
    }
    fn depends_on(&self, v: &String) -> bool {
        self.depends.contains(v) || self.by.contains(v)
    }
    fn property(&self) -> String {
        if self.by.is_empty() {
            self.base.clone()
        } else {
            derivative_name(&self.base, &self.by)
        }
    }
}
fn p_parsed() -> InputParameters {
    InputParameters::new()
        .def(
            "property_name",
            Ty::Str,
            "F",
            "Name of the parsed material property",
        )
        .req(
            "expression",
            Ty::Str,
            "Parsed function (see FParser) expression for the parsed material",
        )
        .opt(
            "coupled_variables",
            Ty::Strs,
            "Vector of variables used in the parsed function",
        )
        .opt(
            "material_property_names",
            Ty::Strs,
            "Vector of material properties used in the parsed function",
        )
        .opt(
            "postprocessor_names",
            Ty::Strs,
            "Vector of postprocessor names used in the parsed function",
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
        .ignored(&[
            "enable_jit",
            "enable_ad_cache",
            "enable_auto_optimize",
            "disable_fpoptimizer",
            "epsilon",
        ])
        .only(&[("evalerror_behavior", "nan")])
        .opt("tol_names", Ty::Strs, "Vector of variable names to be protected from being 0 or 1 within a tolerance (needed for log(c) and log(1-c) terms)")
        .opt("tol_values", Ty::Reals, "Vector of tolerance values for the variables in tol_names")
        .opt("functor_names", Ty::Strs, "Functors to use in the parsed expression")
        .opt("functor_symbols", Ty::Strs, "Symbolic name to use for each functor in 'functor_names' in the parsed expression.")
        .opt("extra_symbols", Ty::Multi("x y z t dt"), "Special symbols, like point coordinates, time, and timestep size.")
        .def("error_on_missing_material_properties", Ty::Bool, true, "Throw an error if any explicitly requested non-derivative material property does not exist.")
        .unported(&["f_name", "args", "function"])
}
fn p_derivative() -> InputParameters {
    p_parsed()
        .def(
            "derivative_order",
            Ty::Uint,
            3,
            "Maximum order of derivatives taken",
        )
        .opt(
            "additional_derivative_symbols",
            Ty::Strs,
            "A list of additional (non-variable) symbols (such as material property or postprocessor names) to take derivatives w.r.t.",
        )
}
fn parsed(b: &mut Build) -> R {
    parsed_with(b, 0, false)
}
fn derivative(b: &mut Build) -> R {
    let order = b.p.uint("derivative_order")?;
    parsed_with(b, order, false)
}
fn ad_derivative(b: &mut Build) -> R {
    let order = b.p.uint("derivative_order")?;
    parsed_with(b, order, true)
}
/// `ad` declares derivatives that vanish too, as upstream.
fn parsed_with(b: &mut Build, order: usize, ad: bool) -> R {
    let mut names = b.p.strs("coupled_variables");
    let n_vars = names.len();
    if (1..n_vars).any(|i| names[..i].contains(&names[i])) {
        return Err(b
            .p
            .obj_err("A nonlinear variable can only be coupled in once."));
    }
    let (tn, tv) = (b.p.strs("tol_names"), b.p.reals("tol_values")?);
    if tn.len() != tv.len() {
        return Err(b
            .p
            .obj_err("The parameter vectors tol_names and tol_values must have equal length."));
    }
    let tol = |n: &String| tn.iter().position(|t| t == n).map(|k| tv[k]);
    let vars = b.coupled_list("coupled_variables")?;
    let vars = vars.into_iter().zip(names.iter().map(tol)).collect();
    let error = b.p.bool("error_on_missing_material_properties")?;
    let mut described = Vec::new();
    for text in b.p.strs("material_property_names") {
        let d = Described::parse(&text).ok_or_else(|| {
            let t = format_args!("Malformed material_properties expression '{text}'");
            b.p.err("material_property_names", t)
        })?;
        described.push(d);
    }
    let mut props = Vec::new();
    for d in &described {
        props.push(match d.age {
            Some(age) => b.prop_past(&d.base, age)?,
            None if d.by.is_empty() && error => b.prop_named(&d.property())?,
            None => b.prop_or_zero(&d.property())?,
        });
        names.push(d.symbol.clone());
    }
    let pp_names = b.p.strs("postprocessor_names");
    let pps = pp_names
        .iter()
        .map(|n| b.pp_named("postprocessor_names", n))
        .collect::<Result<_>>()?;
    names.extend(pp_names);
    let mut extra = Vec::new();
    for e in b.p.strs("extra_symbols") {
        let e = e.to_ascii_lowercase();
        extra.push(match e.as_str() {
            "x" => Extra::Coordinate(0),
            "y" => Extra::Coordinate(1),
            "z" => Extra::Coordinate(2),
            "t" => Extra::Time,
            _ => Extra::StepSize,
        });
        names.push(e);
    }
    let functor_names = b.p.strs("functor_names");
    let symbols = b.p.strs("functor_symbols");
    if !symbols.is_empty() && symbols.len() != functor_names.len() {
        return Err(b.p.obj_err("The parameter vector functor_symbols must be of same length as functor_names, if not empty."));
    }
    let functors = (functor_names.iter())
        .map(|n| b.functor_named("functor_names", n))
        .collect::<Result<_>>()?;
    names.extend(if symbols.is_empty() {
        functor_names
    } else {
        symbols
    });

    // what derivatives are taken by: the variables, and symbols the user adds
    let mut by: Vec<usize> = (0..n_vars).collect();
    if order > 0 {
        let more = b.p.strs("additional_derivative_symbols");
        for (i, n) in more.iter().enumerate() {
            let fail = |t: String| Err(b.p.err("additional_derivative_symbols", t));
            match names.iter().position(|m| m == n) {
                None => return fail(format!("Invalid symbol name '{n}'.")),
                Some(k) if k < n_vars => {
                    return fail(format!(
                        "Symbol name '{n}' is a coupled variable. Derivatives w.r.t. coupled variables are always taken and they must not be specified again."
                    ));
                }
                Some(_) if more[..i].contains(n) => {
                    return fail(format!("Symbol name '{n}' was given more than once."));
                }
                Some(k) => by.push(k),
            }
        }
    }
    // the derivatives of the properties, which other materials may give: a symbol for each
    let mut slopes = Vec::new();
    // (symbol, variable) -> symbol of the derivative
    let mut rules: Vec<(usize, usize, usize)> = Vec::new();
    let mut level: Vec<(usize, usize, Described)> = Vec::new();
    for (k, d) in described.iter().enumerate() {
        level.push((n_vars + k, 0, d.clone()));
    }
    for _ in 0..order {
        let mut next = Vec::new();
        for (symbol, from, d) in &level {
            for (at, &v) in by.iter().enumerate().skip(*from) {
                if d.age.is_some() || !d.depends_on(&names[v]) {
                    continue;
                }
                let mut d = d.clone();
                d.by.push(names[v].clone());
                slopes.push(b.prop_or_zero(&d.property())?);
                rules.push((*symbol, v, names.len()));
                next.push((names.len(), at, d));
                let n = rules.len();
                names.push(format!("matpropautoderiv{}", n - 1));
            }
        }
        level = next;
    }

    let text = b.p.str("expression")?;
    let expr = expression(b, "expression", &names).map_err(|e| {
        let text = format!("Invalid parsed material function \"{text}\"; {}", e.message);
        mrs_core::Error { message: text, ..e }
    })?;
    let name = b.p.str("property_name")?;
    b.declare(&name, 1)?;
    let mut exprs = vec![expr.clone()];
    let mut todo: Vec<(Expr, usize, Vec<String>)> = vec![(expr, 0, Vec::new())];
    while let Some((e, from, path)) = todo.pop() {
        if path.len() == order {
            continue;
        }
        for (at, &v) in by.iter().enumerate().skip(from) {
            let rule = |s: usize| {
                let r = rules.iter().find(|r| r.0 == s && r.1 == v);
                r.map(|r| r.2)
            };
            let d = e.derivative(v, &rule).ok_or_else(|| {
                b.p.obj_err("the derivatives of this expression are too long")
            })?;
            if d.constant() == Some(0.0) && !ad {
                continue;
            }
            let mut path = path.clone();
            path.push(names[v].clone());
            b.declare(&derivative_name(&name, &path), 1)?;
            exprs.push(d.clone());
            todo.push((d, at, path));
        }
    }
    Ok(Box::new(ParsedMaterial {
        exprs,
        vars,
        props,
        pps,
        extra,
        functors,
        slopes,
    }))
}

/// Parses an expression, replacing the names of `constant_names` by their values. A constant
/// may refer to the constants before it.
pub(crate) fn expression(b: &Build, param: &str, args: &[String]) -> Result<Expr> {
    let (cn, ce) = (b.p.strs("constant_names"), b.p.strs("constant_expressions"));
    if cn.len() != ce.len() {
        return Err(b.p.err(
            "constant_names",
            "The parameter vectors constant_names and constant_values must have equal length.",
        ));
    }
    let mut prefix = String::new();
    for (n, e) in cn.iter().zip(&ce) {
        prefix.push_str(&format!("{n} := {e}; "));
    }
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    let text = b.p.str(param)?;
    Expr::parse(&(prefix + &text), &args).map_err(|e| {
        b.p.err(param, format_args!("Invalid function\n{text}\n{e}"))
    })
}

const fn m(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> R) -> Class {
    Class::new(name, Base::Material, p, Builder::Material(b))
}

/// `ADFluxFromGradientMaterial`: -D grad u.
struct GradientFlux(Coupled, Prop);
impl Material for GradientFlux {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>, out: &mut [T]) {
        let (g, d) = (q.grad(self.0), q.prop(self.1));
        out.iter_mut().zip(g).for_each(|(o, g)| *o = -(d * g));
    }
}
fn p_gradient_flux() -> InputParameters {
    InputParameters::new()
        .req("flux", Ty::Str, "Name of the flux material property")
        .req("u", Ty::Strs, "Variable used to compute the flux")
        .def(
            "diffusivity",
            Ty::Str,
            "diffusivity",
            "The diffusivity material property name",
        )
}
fn gradient_flux(b: &mut Build) -> R {
    let m = GradientFlux(b.coupled("u")?, b.prop("diffusivity")?);
    b.declare(&b.p.str("flux")?, 3)?;
    Ok(Box::new(m))
}

pub(crate) const CLASSES: &[Class] = &[
    m("ADFluxFromGradientMaterial", p_gradient_flux, gradient_flux),
    m("GenericConstantMaterial", p_constant, constant),
    m("ADGenericConstantMaterial", p_constant, constant),
    m("GenericConstantVectorMaterial", p_constant, constant_vector),
    m(
        "ADGenericConstantVectorMaterial",
        p_constant,
        constant_vector,
    ),
    m("GenericFunctionMaterial", p_generic, functions),
    m("ADGenericFunctionMaterial", p_generic, functions),
    m("ParsedMaterial", p_parsed, parsed),
    m("ADParsedMaterial", p_parsed, parsed),
    m("DerivativeParsedMaterial", p_derivative, derivative),
    m("ADDerivativeParsedMaterial", p_derivative, ad_derivative),
];

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Materials, ported from `framework/src/materials`.

use crate::build::{Base, Build, Builder, Class};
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

/// `ParsedMaterial`, `ADParsedMaterial`: an expression of variables, properties, constants and
/// postprocessors.
struct ParsedMaterial {
    expr: Expr,
    vars: Vec<Coupled>,
    props: Vec<Prop>,
    pps: Vec<PpRef>,
}
impl Material for ParsedMaterial {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>, out: &mut [T]) {
        let args: Vec<T> = self
            .vars
            .iter()
            .map(|&v| q.val(v))
            .chain(self.props.iter().map(|&p| q.prop(p)))
            .chain(self.pps.iter().map(|p| T::cst(p.get(c))))
            .collect();
        out[0] = self.expr.eval(&args);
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
            "evalerror_behavior",
            "epsilon",
        ])
        .unported(&[
            "tol_names",
            "tol_values",
            "functor_names",
            "functor_symbols",
            "extra_symbols",
            "f_name",
            "args",
            "function",
            "output_properties",
        ])
}
fn parsed(b: &mut Build) -> R {
    let mut names = b.p.strs("coupled_variables");
    let vars = b.coupled_list("coupled_variables")?;
    let prop_names = b.p.strs("material_property_names");
    if let Some(n) = prop_names.iter().find(|n| n.contains(['(', ':', '['])) {
        return Err(mrs_core::Error::not_ported(format!(
            "'{n}': derivative and aliased property names are not ported yet"
        ))
        .at(b.p.loc_of("material_property_names")));
    }
    let props = prop_names
        .iter()
        .map(|n| b.prop_named(n))
        .collect::<Result<_>>()?;
    let pp_names = b.p.strs("postprocessor_names");
    let pps = pp_names
        .iter()
        .map(|n| b.pp_named("postprocessor_names", n))
        .collect::<Result<_>>()?;
    names.extend(prop_names);
    names.extend(pp_names);
    let expr = expression(b, "expression", &names)?;
    let name = b.p.str("property_name")?;
    b.declare(&name, 1)?;
    Ok(Box::new(ParsedMaterial {
        expr,
        vars,
        props,
        pps,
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
];

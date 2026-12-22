// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Auxiliary kernels, ported from `framework/src/auxkernels`.

use crate::Functor;
use crate::build::{Base, Build, Builder, Class};
use crate::functions::FunctionRef;
use crate::{Aux, Coupled, Ctx, PpRef, Prop, Qp};
use mrs_core::Result;
use mrs_expr::Expr;
use mrs_params::{InputParameters, Ty};

type R = Result<Box<dyn Aux>>;
pub(crate) fn none() -> InputParameters {
    InputParameters::new()
}

/// `FunctionAux`, `ConstantAux`.
struct FunctionAux(FunctionRef);
impl Aux for FunctionAux {
    fn value(&self, c: &Ctx, q: &Qp<f64>) -> f64 {
        self.0.value(c, &q.p)
    }
}
fn p_function() -> InputParameters {
    none().req("function", Ty::Str, "The function to use as the value")
}
fn function(b: &mut Build) -> R {
    Ok(Box::new(FunctionAux(b.function("function")?)))
}
fn p_constant() -> InputParameters {
    none().def(
        "value",
        Ty::Real,
        0.0,
        "Some constant value that can be read from the input file",
    )
}
fn constant(b: &mut Build) -> R {
    Ok(Box::new(FunctionAux(b.function("value")?)))
}

/// `ParsedAux`.
struct ParsedAux {
    expr: Expr,
    vars: Vec<Coupled>,
    functors: Vec<Functor>,
    props: Vec<Prop>,
    xyzt: bool,
}
impl Aux for ParsedAux {
    fn value(&self, c: &Ctx, q: &Qp<f64>) -> f64 {
        let mut a: Vec<f64> = self.vars.iter().map(|&v| q.val(v)).collect();
        a.extend(self.functors.iter().map(|f| f.value(c, q)));
        a.extend(self.props.iter().map(|&p| q.prop(p)));
        if self.xyzt {
            a.extend([q.p[0], q.p[1], q.p[2], c.t]);
        }
        self.expr.eval(&a)
    }
}
fn p_parsed() -> InputParameters {
    none()
        .req(
            "expression",
            Ty::Str,
            "Parsed function expression to compute",
        )
        .opt(
            "coupled_variables",
            Ty::Strs,
            "Vector of coupled variable names",
        )
        .opt(
            "material_properties",
            Ty::Strs,
            "Material properties (Real-valued) in the expression",
        )
        .opt(
            "ad_material_properties",
            Ty::Strs,
            "AD material properties (ADReal-valued) in the expression",
        )
        .def(
            "use_xyzt",
            Ty::Bool,
            false,
            "Make coordinate (x,y,z) and time (t) variables available in the function expression.",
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
        .opt("functor_names", Ty::Strs, "Functors to use in the parsed expression")
        .opt("functor_symbols", Ty::Strs, "Symbolic name to use for each functor in 'functor_names' in the parsed expression. If not provided, then the actual functor names will be used in the parsed expression.")
        .only(&[("evaluate_functors_on_qp", "true")])
        .unported(&["function", "args"])
}
fn parsed(b: &mut Build) -> R {
    let mut names = b.p.strs("coupled_variables");
    let vars = b.coupled_list("coupled_variables")?;
    let xyzt = b.p.bool("use_xyzt")?;
    let (functors, symbols) = (b.p.strs("functor_names"), b.p.strs("functor_symbols"));
    if !symbols.is_empty() && symbols.len() != functors.len() {
        return Err(b.p.err(
            "functor_symbols",
            "functor_symbols must be the same length as functor_names.",
        ));
    }
    for (param, list, more) in [
        ("functor_symbols", &symbols, ""),
        (
            "functor_names",
            &functors,
            " Use 'functor_symbols' to disambiguate.",
        ),
    ] {
        if param == "functor_names" && !symbols.is_empty() {
            continue;
        }
        if list.iter().any(|s| names.contains(s)) {
            return Err(b.p.err(
                param,
                format_args!(
                    "Values in '{param}' cannot overlap with coupled variable names.{more}"
                ),
            ));
        }
        if xyzt && list.iter().any(|s| ["x", "y", "z", "t"].contains(&&**s)) {
            return Err(b.p.err(
                param,
                format_args!(
                    "x, y, z, and t cannot be used in '{param}' when use_xyzt=true.{more}"
                ),
            ));
        }
    }
    let nodal = b.is_nodal(b.variable()?);
    let mut read = Vec::new();
    for n in &functors {
        let f = b.functor_named("functor_names", n)?;
        if nodal {
            b.for_nodes("functor_names", &f)?;
        }
        read.push(f);
    }
    names.extend(if symbols.is_empty() {
        functors
    } else {
        symbols
    });
    let mut pn = b.p.strs("material_properties");
    pn.extend(b.p.strs("ad_material_properties"));
    let props = pn.iter().map(|n| b.prop_named(n)).collect::<Result<_>>()?;
    names.extend(pn);
    if xyzt {
        names.extend(["x", "y", "z", "t"].map(String::from));
    }
    let expr = crate::materials::expression(b, "expression", &names)?;
    Ok(Box::new(ParsedAux {
        expr,
        vars,
        functors: read,
        props,
        xyzt,
    }))
}

/// `QuotientAux`.
struct Quotient(Coupled, Coupled);
impl Aux for Quotient {
    fn value(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        q.val(self.0) / q.val(self.1)
    }
}
fn p_quotient() -> InputParameters {
    none()
        .def(
            "numerator",
            Ty::Str,
            0,
            "The upstairs of the quotient variable",
        )
        .def(
            "denominator",
            Ty::Str,
            0,
            "The downstairs of the quotient variable",
        )
}
fn quotient(b: &mut Build) -> R {
    Ok(Box::new(Quotient(
        b.coupled("numerator")?,
        b.coupled("denominator")?,
    )))
}

/// `VariableGradientComponent`.
struct GradComponent(Coupled, Option<usize>);
impl Aux for GradComponent {
    fn value(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        let g = q.grad(self.0);
        match self.1 {
            Some(k) => g[k],
            None => (0..3).map(|k| g[k] * q.normal[k]).sum(),
        }
    }
}
fn p_grad() -> InputParameters {
    none()
        .req(
            "gradient_variable",
            Ty::Str,
            "The variable from which to compute the gradient component",
        )
        .def(
            "component",
            Ty::Enum("x=0 y=1 z=2 normal=3"),
            "x",
            "The gradient component to compute",
        )
}
fn component(b: &Build) -> Result<Option<usize>> {
    let c = b.p.option("component")?;
    if c == "NORMAL" && b.p.strs("boundary").is_empty() {
        return Err(b.p.err(
            "component",
            "Trying to compute the normal component of a gradient without a boundary",
        ));
    }
    Ok(["X", "Y", "Z"].iter().position(|a| *a == c))
}
fn grad(b: &mut Build) -> R {
    Ok(Box::new(GradComponent(
        b.coupled("gradient_variable")?,
        component(b)?,
    )))
}

/// `DiffusionFluxAux`: a component of -D grad u.
struct DiffusionFlux(GradComponent, Prop);
impl Aux for DiffusionFlux {
    fn value(&self, c: &Ctx, q: &Qp<f64>) -> f64 {
        -q.prop(self.1) * self.0.value(c, q)
    }
}
fn p_flux() -> InputParameters {
    none()
        .req("diffusion_variable", Ty::Str, "The name of the variable")
        .req("component", Ty::Enum("x=0 y=1 z=2 normal=3"), "The desired component of flux.")
        .req("diffusivity", Ty::Str, "The name of the diffusivity material property that will be used in the flux computation.")
}
fn flux(b: &mut Build) -> R {
    let g = GradComponent(b.coupled("diffusion_variable")?, component(b)?);
    Ok(Box::new(DiffusionFlux(g, b.prop("diffusivity")?)))
}

/// `NormalizationAux`: factor (u / norm) - shift.
struct Normalization {
    v: Coupled,
    norm: PpRef,
    shift: PpRef,
    factor: f64,
}
impl Aux for Normalization {
    fn value(&self, c: &Ctx, q: &Qp<f64>) -> f64 {
        q.val(self.v) * self.factor / self.norm.get(c) - self.shift.get(c)
    }
}
fn p_norm() -> InputParameters {
    none()
        .req("source_variable", Ty::Str, "The variable to be normalized")
        .def(
            "normalization",
            Ty::Str,
            1,
            "The postprocessor on the source",
        )
        .def("shift", Ty::Str, 0, "The postprocessor to shift the source")
        .def("normal_factor", Ty::Real, 1.0, "The normalization factor")
}
fn norm(b: &mut Build) -> R {
    Ok(Box::new(Normalization {
        v: b.coupled("source_variable")?,
        norm: b.pp("normalization")?,
        shift: b.pp("shift")?,
        factor: b.p.real("normal_factor")?,
    }))
}

/// `MaterialRealAux`, `ADMaterialRealAux`: factor p + offset.
struct MaterialReal(Prop, f64, f64);
impl Aux for MaterialReal {
    fn value(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        self.1 * q.prop(self.0) + self.2
    }
}
/// Writes one component of a material property.
pub fn property_aux(offset: usize) -> Box<dyn Aux> {
    Box::new(MaterialReal(Prop::At(offset), 1.0, 0.0))
}
fn p_material() -> InputParameters {
    none()
        .req("property", Ty::Str, "The material property name.")
        .def(
            "factor",
            Ty::Real,
            1,
            "The factor by which to multiply your material property for visualization",
        )
        .def(
            "offset",
            Ty::Real,
            0,
            "The offset to add to your material property for visualization",
        )
        .unported(&["selected_qp"])
}
fn material(b: &mut Build) -> R {
    Ok(Box::new(MaterialReal(
        b.prop("property")?,
        b.p.real("factor")?,
        b.p.real("offset")?,
    )))
}

const fn a(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> R) -> Class {
    Class::new(name, Base::AuxKernel, p, Builder::Aux(b))
}
pub(crate) const CLASSES: &[Class] = &[
    a("FunctionAux", p_function, function),
    a("ConstantAux", p_constant, constant),
    a("ParsedAux", p_parsed, parsed),
    a("QuotientAux", p_quotient, quotient),
    a("VariableGradientComponent", p_grad, grad),
    a("DiffusionFluxAux", p_flux, flux),
    a("NormalizationAux", p_norm, norm),
    a("MaterialRealAux", p_material, material),
    a("ADMaterialRealAux", p_material, material),
];

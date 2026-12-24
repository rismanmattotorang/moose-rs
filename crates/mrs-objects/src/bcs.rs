// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Boundary conditions, ported from `framework/src/bcs`.

use crate::build::{Base, Build, Builder, Class, Field};
use crate::functions::FunctionRef;
use crate::{Coupled, Ctx, Flux, Nodal, NodalObj, PpRef, Prop, Qp, Weak, WeakObj};
use mrs_ad::Scalar;
use mrs_core::Result;
use mrs_mesh::Point;
use mrs_params::{InputParameters, Ty};

type Obj = Result<Box<dyn WeakObj>>;
type NodalR = Result<Box<dyn NodalObj>>;

fn none() -> InputParameters {
    InputParameters::new()
}

// ---- integrated --------------------------------------------------------------------------------

/// `NeumannBC`, `FunctionNeumannBC`, `MatNeumannBC` and AD versions: (test, -value f p).
struct Neumann {
    value: f64,
    f: Option<FunctionRef>,
    p: Prop,
}
impl Weak for Neumann {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        let v = q.prop(self.p) * (-self.value);
        Flux::source(self.f.as_ref().map_or(v, |f| v * q.func(c, f)))
    }
}
fn p_neumann() -> InputParameters {
    none().def("value", Ty::Real, 0.0, "For a Laplacian problem, the value of the gradient dotted with the normals on the boundary.")
}
fn neumann(b: &mut Build) -> Obj {
    Ok(Box::new(Neumann {
        value: b.p.real("value")?,
        f: None,
        p: Prop::Const(1.0),
    }))
}

/// `FunctionGradientNeumannBC`: the flux of a known solution.
struct FluxOf {
    exact: FunctionRef,
    coeff: f64,
}
impl Weak for FluxOf {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        let g = self.exact.gradient(c, &q.p);
        let along: f64 = (0..3).map(|k| g[k] * q.normal[k]).sum();
        Flux::source(T::cst(-self.coeff * along))
    }
}
fn p_flux_of() -> InputParameters {
    none()
        .req("exact_solution", Ty::Str, "The exact solution.")
        .def(
            "coeff",
            Ty::Real,
            1,
            "The diffusion, thermal conductivity, etc. coefficient",
        )
}
fn flux_of(b: &mut Build) -> Obj {
    Ok(Box::new(FluxOf {
        exact: b.function("exact_solution")?,
        coeff: b.p.real("coeff")?,
    }))
}
fn p_function() -> InputParameters {
    none().req("function", Ty::Str, "The function.")
}
fn function_neumann(b: &mut Build) -> Obj {
    Ok(Box::new(Neumann {
        value: 1.0,
        f: Some(b.function("function")?),
        p: Prop::Const(1.0),
    }))
}
fn p_mat_neumann() -> InputParameters {
    p_neumann().set_default("value", 0.0).req(
        "boundary_material",
        Ty::Str,
        "Material property multiplying the constant that will be enforced by the BC.",
    )
}
fn mat_neumann(b: &mut Build) -> Obj {
    Ok(Box::new(Neumann {
        value: b.p.real("value")?,
        f: None,
        p: b.prop("boundary_material")?,
    }))
}

/// `PenaltyDirichletBC`, `FunctionPenaltyDirichletBC` and AD versions: (test, p (u - f)).
struct Penalty {
    u: Coupled,
    penalty: f64,
    f: FunctionRef,
}
impl Weak for Penalty {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source((q.val(self.u) - q.func(c, &self.f)) * self.penalty)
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
    Ok(Box::new(Penalty {
        u: b.variable()?,
        penalty: b.p.real("penalty")?,
        f: b.function("value")?,
    }))
}
fn p_function_penalty() -> InputParameters {
    none()
        .req("penalty", Ty::Real, "Penalty scalar")
        .req("function", Ty::Str, "Forcing function")
}
fn function_penalty(b: &mut Build) -> Obj {
    Ok(Box::new(Penalty {
        u: b.variable()?,
        penalty: b.p.real("penalty")?,
        f: b.function("function")?,
    }))
}

/// `VacuumBC`: (test, alpha u / 2).
struct Vacuum {
    u: Coupled,
    alpha: f64,
}
impl Weak for Vacuum {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(q.val(self.u) * (0.5 * self.alpha))
    }
}
fn p_vacuum() -> InputParameters {
    none().def("alpha", Ty::Real, 1, "Diffusion coefficient.")
}
fn vacuum(b: &mut Build) -> Obj {
    Ok(Box::new(Vacuum {
        u: b.variable()?,
        alpha: b.p.real("alpha")?,
    }))
}

/// `CoupledVarNeumannBC`, `ADCoupledVarNeumannBC`: (test, -scale coef v).
struct CoupledVarNeumann {
    v: Coupled,
    scale: Coupled,
    coef: f64,
}
impl Weak for CoupledVarNeumann {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(q.val(self.v) * q.val(self.scale) * (-self.coef))
    }
}
fn p_coupled_var() -> InputParameters {
    none()
        .req(
            "v",
            Ty::Str,
            "Coupled variable setting the gradient on the boundary.",
        )
        .def(
            "scale_factor",
            Ty::Str,
            1,
            "Scale factor to multiply the heat flux with",
        )
        .def(
            "coef",
            Ty::Real,
            1.0,
            "Coefficent (sigma) multiplier for the coupled force term.",
        )
}
fn coupled_var(b: &mut Build) -> Obj {
    Ok(Box::new(CoupledVarNeumann {
        v: b.coupled("v")?,
        scale: b.coupled("scale_factor")?,
        coef: b.p.real("coef")?,
    }))
}

/// `RobinBC`, `ADRobinBC`: (test, c (u - value)).
fn p_robin() -> InputParameters {
    none()
        .def(
            "value",
            Ty::Real,
            0,
            "Inhomogeneous value subtracted from the variable for Robin boundary condition.",
        )
        .def(
            "coefficient",
            Ty::Real,
            1,
            "Coefficient multiplier for the Robin boundary condition term.",
        )
}
fn robin(b: &mut Build) -> Obj {
    let value: FunctionRef = std::sync::Arc::new(crate::Constant(b.p.real("value")?));
    Ok(Box::new(Penalty {
        u: b.variable()?,
        f: value,
        penalty: b.p.real("coefficient")?,
    }))
}

/// `DiffusionFluxBC`: (test, -n . grad u).
struct DiffusionFlux(Coupled);
impl Weak for DiffusionFlux {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let (g, n) = (q.grad(self.0), q.outward());
        Flux::source(-(g[0] * n[0] + g[1] * n[1] + g[2] * n[2]))
    }
}
fn diffusion_flux(b: &mut Build) -> Obj {
    Ok(Box::new(DiffusionFlux(b.variable()?)))
}

// ---- nodal -------------------------------------------------------------------------------------

/// `DirichletBC`, `FunctionDirichletBC` and AD versions: u - f(t, x).
struct Dirichlet {
    u: Coupled,
    f: FunctionRef,
    preset: bool,
}
impl Nodal for Dirichlet {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> T {
        q.val(self.u) - q.func(c, &self.f)
    }
    fn preset(&self, c: &Ctx, p: &Point) -> Option<f64> {
        self.preset.then(|| self.f.value(c, p))
    }
}
fn p_preset() -> InputParameters {
    none().def(
        "preset",
        Ty::Bool,
        true,
        "Whether or not to preset the BC (apply the value before the solve begins).",
    )
}
fn p_dirichlet() -> InputParameters {
    p_preset().req("value", Ty::Real, "Value of the BC")
}
fn dirichlet(b: &mut Build) -> NodalR {
    Ok(Box::new(Dirichlet {
        u: b.variable()?,
        f: b.function("value")?,
        preset: b.p.bool("preset")?,
    }))
}
fn p_function_dirichlet() -> InputParameters {
    p_preset().req("function", Ty::Str, "The forcing function.")
}
fn function_dirichlet(b: &mut Build) -> NodalR {
    Ok(Box::new(Dirichlet {
        u: b.variable()?,
        f: b.function("function")?,
        preset: b.p.bool("preset")?,
    }))
}

/// `SinDirichletBC`: ramps from `initial` to `final` along a quarter sine.
struct SinDirichlet {
    u: Coupled,
    from: f64,
    to: f64,
    duration: f64,
}
impl Nodal for SinDirichlet {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> T {
        let v = if c.t < self.duration {
            self.from
                + (self.to - self.from) * (0.5 / self.duration * std::f64::consts::PI * c.t).sin()
        } else {
            self.to
        };
        q.val(self.u) - v
    }
}
fn p_sin() -> InputParameters {
    none()
        .def("initial", Ty::Real, 0.0, "Initial value")
        .def("final", Ty::Real, 0.0, "Final value")
        .def("duration", Ty::Real, 0.0, "Duration of the ramp")
}
fn sin(b: &mut Build) -> NodalR {
    let p = b.p;
    Ok(Box::new(SinDirichlet {
        u: b.variable()?,
        from: p.real("initial")?,
        to: p.real("final")?,
        duration: p.real("duration")?,
    }))
}

/// `PostprocessorDirichletBC`: u - pp.
struct PpDirichlet(Coupled, PpRef);
impl Nodal for PpDirichlet {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> T {
        q.val(self.0) - self.1.get(c)
    }
}
fn p_pp_dirichlet() -> InputParameters {
    none().req(
        "postprocessor",
        Ty::Str,
        "The postprocessor to set the value to on the boundary.",
    )
}
fn pp_dirichlet(b: &mut Build) -> NodalR {
    Ok(Box::new(PpDirichlet(b.variable()?, b.pp("postprocessor")?)))
}

/// `MatchedValueBC`, `ADMatchedValueBC`: a u - b v.
struct Matched {
    u: Coupled,
    v: Coupled,
    a: f64,
    b: f64,
}
impl Nodal for Matched {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> T {
        q.val(self.u) * self.a - q.val(self.v) * self.b
    }
}
fn p_matched() -> InputParameters {
    none()
        .req("v", Ty::Str, "The variable whose value we are to match.")
        .def(
            "u_coeff",
            Ty::Real,
            1.0,
            "A coefficient for primary variable u",
        )
        .def(
            "v_coeff",
            Ty::Real,
            1.0,
            "A coefficient for coupled variable v",
        )
}
fn matched(b: &mut Build) -> NodalR {
    Ok(Box::new(Matched {
        u: b.variable()?,
        v: b.coupled("v")?,
        a: b.p.real("u_coeff")?,
        b: b.p.real("v_coeff")?,
    }))
}

/// `ADVectorMatchedValueBC`
fn p_vector_matched() -> InputParameters {
    none().req("v", Ty::Str, "The variable whose value we are to match.")
}
fn vector_matched(b: &mut Build) -> NodalR {
    Ok(Box::new(Matched {
        u: b.variable()?,
        v: b.coupled_component("v")?,
        a: 1.0,
        b: 1.0,
    }))
}

const fn i(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> Obj) -> Class {
    Class::new(name, Base::IntegratedBc, p, Builder::Weak(b))
}
const fn n(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> NodalR) -> Class {
    Class::new(name, Base::NodalBc, p, Builder::Nodal(b))
}

pub(crate) const CLASSES: &[Class] = &[
    n("DirichletBC", p_dirichlet, dirichlet),
    n("ADDirichletBC", p_dirichlet, dirichlet),
    n(
        "FunctionDirichletBC",
        p_function_dirichlet,
        function_dirichlet,
    ),
    n(
        "ADFunctionDirichletBC",
        p_function_dirichlet,
        function_dirichlet,
    ),
    n("SinDirichletBC", p_sin, sin),
    n("PostprocessorDirichletBC", p_pp_dirichlet, pp_dirichlet),
    n("MatchedValueBC", p_matched, matched),
    n("ADMatchedValueBC", p_matched, matched),
    n("ADVectorMatchedValueBC", p_vector_matched, vector_matched).on(Field::Vector),
    i("NeumannBC", p_neumann, neumann),
    i("ADNeumannBC", p_neumann, neumann),
    i("FunctionNeumannBC", p_function, function_neumann),
    i("ADFunctionNeumannBC", p_function, function_neumann),
    i("FunctionGradientNeumannBC", p_flux_of, flux_of),
    i("MatNeumannBC", p_mat_neumann, mat_neumann),
    i("ADMatNeumannBC", p_mat_neumann, mat_neumann),
    i("PenaltyDirichletBC", p_penalty, penalty),
    i("ADPenaltyDirichletBC", p_penalty, penalty),
    i(
        "FunctionPenaltyDirichletBC",
        p_function_penalty,
        function_penalty,
    ),
    i(
        "ADFunctionPenaltyDirichletBC",
        p_function_penalty,
        function_penalty,
    ),
    i("VacuumBC", p_vacuum, vacuum),
    i("CoupledVarNeumannBC", p_coupled_var, coupled_var),
    i("ADCoupledVarNeumannBC", p_coupled_var, coupled_var),
    i("DiffusionFluxBC", none, diffusion_flux),
    i("RobinBC", p_robin, robin),
    i("ADRobinBC", p_robin, robin),
];

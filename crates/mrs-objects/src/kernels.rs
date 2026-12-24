// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Volume kernels, ported from `framework/src/kernels`.

use crate::build::{Base, Build, Builder, Class};
use crate::functions::FunctionRef;
use crate::{Coupled, Ctx, Flux, PpRef, Prop, Qp, Weak, WeakObj};
use mrs_ad::Scalar;
use mrs_core::{Error, Result};
use mrs_params::{InputParameters, Ty};

type Obj = Result<Box<dyn WeakObj>>;

fn scale<T: Scalar>(g: [T; 3], s: T) -> [T; 3] {
    g.map(|x| x * s)
}

/// `Diffusion`, `ADDiffusion`: (grad test, grad u).
struct Diffusion(Coupled);
impl Weak for Diffusion {
    #[inline(always)]
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::flux(q.grad(self.0))
    }
}

/// `CoefDiffusion` of the MOOSE test application: (grad test, coef grad u).
struct CoefDiffusion {
    u: Coupled,
    coef: f64,
}
impl Weak for CoefDiffusion {
    #[inline(always)]
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::flux(q.grad(self.u).map(|g| g * self.coef))
    }
}

/// `FunctionDiffusion`: (grad test, f(t, x) grad v).
struct FunctionDiffusion {
    v: Coupled,
    f: FunctionRef,
}
impl Weak for FunctionDiffusion {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        let k = q.func(c, &self.f);
        Flux::flux(q.grad(self.v).map(|g| g * k))
    }
}

/// `MatDiffusion`, `ADMatDiffusion`: (grad test, D grad v).
struct MatDiffusion {
    v: Coupled,
    d: Prop,
}
impl Weak for MatDiffusion {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::flux(scale(q.grad(self.v), q.prop(self.d)))
    }
}

/// `AnisotropicDiffusion`: (grad test, K grad u).
struct AnisotropicDiffusion {
    u: Coupled,
    k: [f64; 9],
}
impl Weak for AnisotropicDiffusion {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let g = q.grad(self.u);
        Flux::flux(std::array::from_fn(|i| {
            g[0] * self.k[3 * i] + g[1] * self.k[3 * i + 1] + g[2] * self.k[3 * i + 2]
        }))
    }
}

/// `Reaction`, `CoefReaction` and their AD versions: (test, rate u).
struct Reaction {
    u: Coupled,
    rate: f64,
}
impl Weak for Reaction {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(q.val(self.u) * self.rate)
    }
}

/// `MatReaction`, `ADMatReaction`: (test, -L v).
struct MatReaction {
    v: Coupled,
    rate: Prop,
}
impl Weak for MatReaction {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(-(q.prop(self.rate) * q.val(self.v)))
    }
}

/// `BodyForce`, `ADBodyForce`: (test, -value f(t, x) pp).
struct BodyForce {
    value: f64,
    f: FunctionRef,
    pp: PpRef,
}
impl Weak for BodyForce {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(q.func(c, &self.f) * (-self.value * self.pp.get(c)))
    }
}

/// `MatBodyForce`, `ADMatBodyForce`: a body force times a material property.
struct MatBodyForce(BodyForce, Prop);
impl Weak for MatBodyForce {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(self.0.eval(c, q).source * q.prop(self.1))
    }
}

/// `CoupledForce`, `MatCoupledForce` and AD versions: (test, -sum c_j p_j v_j).
struct CoupledForce(Vec<(Coupled, f64, Prop)>);
impl Weak for CoupledForce {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let mut s = T::default();
        for &(v, c, p) in &self.0 {
            s += q.val(v) * q.prop(p) * (-c);
        }
        Flux::source(s)
    }
}

/// `TimeDerivative`, `CoefTimeDerivative`, `CoupledTimeDerivative` and AD versions.
struct TimeDerivative {
    v: Coupled,
    coef: f64,
}
impl Weak for TimeDerivative {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(q.dot(self.v) * self.coef)
    }
}

/// `ConservativeAdvection` without upwinding: (-grad test, v q).
struct ConservativeAdvection {
    quantity: Quantity,
    velocity: Velocity,
    scale: Prop,
}
enum Quantity {
    Var(Coupled),
    Prop(Prop),
}
enum Velocity {
    Gradient(Coupled),
    Vars([Coupled; 3]),
    Prop(usize),
}
impl Weak for ConservativeAdvection {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let v = match self.velocity {
            Velocity::Gradient(c) => q.grad(c),
            Velocity::Vars(v) => v.map(|c| q.val(c)),
            Velocity::Prop(o) => [q.props[o], q.props[o + 1], q.props[o + 2]],
        };
        let u = match self.quantity {
            Quantity::Var(c) => q.val(c),
            Quantity::Prop(p) => q.prop(p),
        };
        Flux::flux(scale(v, -(u * q.prop(self.scale))))
    }
}

struct NullKernel;
impl Weak for NullKernel {
    fn eval<T: Scalar>(&self, _: &Ctx, _: &Qp<T>) -> Flux<T> {
        Flux::default()
    }
}

// ---- parameters and builders -------------------------------------------------------------------

fn none() -> InputParameters {
    InputParameters::new()
}
pub(crate) fn diffusion(b: &mut Build) -> Obj {
    Ok(Box::new(Diffusion(b.variable()?)))
}

fn p_coef_diffusion() -> InputParameters {
    none()
        .def("coef", Ty::Real, 0.0, "The coefficient of diffusion")
        .ignored(&["non_controllable"])
}
fn coef_diffusion(b: &mut Build) -> Obj {
    Ok(Box::new(CoefDiffusion {
        u: b.variable()?,
        coef: b.p.real("coef")?,
    }))
}

fn p_param_diffusion() -> InputParameters {
    none().req("D", Ty::Real, "The diffusivity coefficient.")
}
fn param_diffusion(b: &mut Build) -> Obj {
    Ok(Box::new(CoefDiffusion {
        u: b.variable()?,
        coef: b.p.real("D")?,
    }))
}

fn p_function_diffusion() -> InputParameters {
    none()
        .def(
            "function",
            Ty::Str,
            1,
            "Function multiplier for diffusion term.",
        )
        .opt(
            "v",
            Ty::Str,
            "Coupled concentration variable for kernel to operate on",
        )
}
fn function_diffusion(b: &mut Build) -> Obj {
    let v = if b.p.is_set("v") {
        b.coupled("v")?
    } else {
        b.variable()?
    };
    Ok(Box::new(FunctionDiffusion {
        v,
        f: b.function("function")?,
    }))
}

fn p_mat_diffusion() -> InputParameters {
    none()
        .def(
            "diffusivity",
            Ty::Str,
            "D",
            "The diffusivity value or material property",
        )
        .opt(
            "v",
            Ty::Str,
            "Coupled concentration variable for kernel to operate on",
        )
        .ignored(&["args"])
}
fn mat_diffusion(b: &mut Build) -> Obj {
    let v = if b.p.is_set("v") {
        b.coupled("v")?
    } else {
        b.variable()?
    };
    Ok(Box::new(MatDiffusion {
        v,
        d: b.prop("diffusivity")?,
    }))
}

fn p_anisotropic() -> InputParameters {
    none().req(
        "tensor_coeff",
        Ty::Reals,
        "The Tensor to multiply the Diffusion operator by",
    )
}
fn anisotropic(b: &mut Build) -> Obj {
    let k: [f64; 9] =
        b.p.reals("tensor_coeff")?
            .try_into()
            .map_err(|_| b.p.err("tensor_coeff", "a tensor needs 9 values"))?;
    Ok(Box::new(AnisotropicDiffusion {
        u: b.variable()?,
        k,
    }))
}

fn p_reaction() -> InputParameters {
    none().def(
        "rate",
        Ty::Real,
        1.0,
        "The relative amount consumed per unit time.",
    )
}
fn reaction(b: &mut Build) -> Obj {
    Ok(Box::new(Reaction {
        u: b.variable()?,
        rate: b.p.real("rate")?,
    }))
}
fn p_coef_reaction() -> InputParameters {
    p_reaction().def("coefficient", Ty::Real, 1.0, "Coefficient of the term")
}
fn coef_reaction(b: &mut Build) -> Obj {
    let rate = b.p.real("rate")? * b.p.real("coefficient")?;
    Ok(Box::new(Reaction {
        u: b.variable()?,
        rate,
    }))
}

fn p_mat_reaction() -> InputParameters {
    none()
        .opt(
            "v",
            Ty::Str,
            "Set this to make v a coupled variable, otherwise it will use the kernel's variable",
        )
        .req(
            "reaction_rate",
            Ty::Str,
            "The reaction_rate used with the kernel",
        )
        .ignored(&["args"])
}
fn mat_reaction(b: &mut Build) -> Obj {
    Ok(Box::new(MatReaction {
        v: b.coupled_or_own("v")?,
        rate: b.prop("reaction_rate")?,
    }))
}

/// Parameters of `BodyForce`.
pub fn p_body_force() -> InputParameters {
    none()
        .def(
            "value",
            Ty::Real,
            1.0,
            "Coefficient to multiply by the body force term",
        )
        .def(
            "function",
            Ty::Str,
            "1",
            "A function that describes the body force",
        )
        .def(
            "postprocessor",
            Ty::Str,
            1,
            "A postprocessor whose value is multiplied by the body force",
        )
}
fn force(b: &mut Build) -> Result<BodyForce> {
    let pp = b.pp("postprocessor")?;
    Ok(BodyForce {
        value: b.p.real("value")?,
        f: b.function("function")?,
        pp,
    })
}
/// Builder of `BodyForce`.
pub fn body_force(b: &mut Build) -> Obj {
    Ok(Box::new(force(b)?))
}
fn p_mat_body_force() -> InputParameters {
    p_body_force().req(
        "material_property",
        Ty::Str,
        "Material property defining the body force",
    )
    .opt(
        "coupled_variables",
        Ty::Strs,
        "Vector of variables that the property depends on; the Jacobian here is exact without it",
    )
}
fn mat_body_force(b: &mut Build) -> Obj {
    let p = b.prop("material_property")?;
    Ok(Box::new(MatBodyForce(force(b)?, p)))
}

fn p_coupled_force() -> InputParameters {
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
            "Coefficent multiplier for the coupled force term.",
        )
}
fn own_v_error(b: &Build) -> mrs_core::Error {
    b.p.err("v", "Coupled variable 'v' needs to be different from 'variable' with CoupledForce / ADCoupledForce, consider using Reaction or somethig similar")
}
fn coupled_force(b: &mut Build) -> Obj {
    let v = b.coupled("v")?;
    if v == b.variable()? {
        return Err(own_v_error(b));
    }
    Ok(Box::new(CoupledForce(vec![(
        v,
        b.p.real("coef")?,
        Prop::Const(1.0),
    )])))
}
fn p_ad_mat_coupled_force() -> InputParameters {
    p_coupled_force().def(
        "mat_prop_coef",
        Ty::Str,
        1.0,
        "Material property to multiply the coupled force by",
    )
}
fn ad_mat_coupled_force(b: &mut Build) -> Obj {
    let v = b.coupled("v")?;
    if v == b.variable()? {
        return Err(own_v_error(b));
    }
    Ok(Box::new(CoupledForce(vec![(
        v,
        b.p.real("coef")?,
        b.prop("mat_prop_coef")?,
    )])))
}
fn p_mat_coupled_force() -> InputParameters {
    none()
        .req(
            "v",
            Ty::Strs,
            "The coupled variables which provide the force",
        )
        .opt(
            "coef",
            Ty::Reals,
            "Coefficent multiplier for the coupled force term.",
        )
        .opt(
            "material_properties",
            Ty::Strs,
            "The coupled material properties which provide the force",
        )
}
fn mat_coupled_force(b: &mut Build) -> Obj {
    let v = b.coupled_list("v")?;
    if v.contains(&b.variable()?) {
        return Err(own_v_error(b));
    }
    let coef = if b.p.is_set("coef") {
        b.p.reals("coef")?
    } else {
        vec![1.0; v.len()]
    };
    if coef.len() != v.len() {
        return Err(b.p.err("coef", "Size of coef must be equal to size of v"));
    }
    let names = b.p.strs("material_properties");
    if !names.is_empty() && names.len() != v.len() {
        return Err(b.p.err(
            "material_properties",
            "Size must be equal to number of coupled variables",
        ));
    }
    let terms = v
        .into_iter()
        .zip(coef)
        .enumerate()
        .map(|(j, (v, c))| {
            Ok((
                v,
                c,
                names
                    .get(j)
                    .map_or(Ok(Prop::Const(1.0)), |n| b.prop_named(n))?,
            ))
        })
        .collect::<Result<_>>()?;
    Ok(Box::new(CoupledForce(terms)))
}

fn p_time() -> InputParameters {
    none().def(
        "lumping",
        Ty::Bool,
        false,
        "True for mass matrix lumping, false otherwise",
    )
}
fn time_derivative(b: &mut Build) -> Obj {
    Ok(Box::new(TimeDerivative {
        v: b.variable()?,
        coef: 1.0,
    }))
}
fn p_coef_time() -> InputParameters {
    p_time().def(
        "Coefficient",
        Ty::Real,
        1,
        "The coefficient for the time derivative kernel",
    )
}
fn coef_time(b: &mut Build) -> Obj {
    Ok(Box::new(TimeDerivative {
        v: b.variable()?,
        coef: b.p.real("Coefficient")?,
    }))
}
fn p_coupled_time() -> InputParameters {
    none().req("v", Ty::Str, "Coupled variable")
}
fn coupled_time(b: &mut Build) -> Obj {
    Ok(Box::new(TimeDerivative {
        v: b.coupled("v")?,
        coef: 1.0,
    }))
}

fn p_advection() -> InputParameters {
    none()
        .def(
            "velocity_scalar_coef",
            Ty::Str,
            1.0,
            "Scalar material property that scales the velocity",
        )
        .def(
            "upwinding_type",
            Ty::Enum("none full"),
            "none",
            "Type of upwinding used.",
        )
        .opt(
            "advected_quantity",
            Ty::Str,
            "A material property to be advected",
        )
        .opt(
            "velocity_as_variable_gradient",
            Ty::Str,
            "Velocity given as the gradient of a variable",
        )
        .opt(
            "velocity_material",
            Ty::Str,
            "Velocity vector given as a material",
        )
        .opt(
            "velocity_variable",
            Ty::Strs,
            "Velocity vector given as a variable",
        )
        .opt(
            "velocity",
            Ty::Strs,
            "Deprecated name of 'velocity_variable'; of 'velocity_material' in the AD version.",
        )
}
fn ad_advection(b: &mut Build) -> Obj {
    advect(b, true)
}
fn advection(b: &mut Build) -> Obj {
    advect(b, false)
}
fn advect(b: &mut Build, ad: bool) -> Obj {
    if b.p.option("upwinding_type")? != "NONE" {
        return Err(
            Error::not_ported("full upwinding is not ported yet").at(b.p.loc_of("upwinding_type"))
        );
    }
    let old = b.p.is_set("velocity");
    if old {
        let new = if ad {
            "velocity_material"
        } else {
            "velocity_variable"
        };
        b.deprecated(format!("'velocity' has been deprecated and will be removed on 12/31/2025. Please use '{new}' instead."));
    }
    let g = b.p.is_set("velocity_as_variable_gradient");
    let m = b.p.is_set("velocity_material") || ad && old;
    let v = b.p.is_set("velocity_variable") || !ad && old;
    if usize::from(g) + usize::from(m) + usize::from(v) != 1 {
        return Err(b.p.err(
            "velocity_material",
            "One and only one of the following input variables must be specified: velocity_variable, \
             velocity_material, or velocity_as_variable_gradient.",
        ));
    }
    let velocity = if g {
        let v = b.coupled("velocity_as_variable_gradient")?;
        if v == b.variable()? {
            return Err(b.p.err(
                "velocity_as_variable_gradient",
                "if the gradient used as the velocity is the same as the member variable, the kernel is not linear",
            ));
        }
        Velocity::Gradient(v)
    } else if v {
        let name = if old { "velocity" } else { "velocity_variable" };
        let mut v = [Coupled::Const(0.0); 3];
        v.iter_mut()
            .zip(b.components(name)?)
            .for_each(|(v, c)| *v = c);
        Velocity::Vars(v)
    } else {
        let name =
            b.p.str(if old { "velocity" } else { "velocity_material" })?;
        Velocity::Prop(b.prop_slot(&name, 3)?)
    };
    let quantity = if b.p.is_set("advected_quantity") {
        Quantity::Prop(b.prop("advected_quantity")?)
    } else {
        Quantity::Var(b.variable()?)
    };
    let scale = b.prop("velocity_scalar_coef")?;
    Ok(Box::new(ConservativeAdvection {
        quantity,
        velocity,
        scale,
    }))
}

fn p_null() -> InputParameters {
    none().ignored(&["jacobian_fill"])
}
fn null(_: &mut Build) -> Obj {
    Ok(Box::new(NullKernel))
}

fn p_nan() -> InputParameters {
    none()
        .req(
            "count",
            Ty::Uint,
            "Will return a Nan during this residual count",
        )
        .only(&[("print_count", "false")])
}
/// The solver counts, since a term cannot.
fn nan(b: &mut Build) -> Obj {
    if b.p.is_set("block") {
        return Err(b
            .p
            .err("block", "a restriction to blocks is not ported yet"));
    }
    b.env.infinite_after = Some(b.p.uint("count")?);
    Ok(Box::new(NullKernel))
}

const fn k(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> Obj) -> Class {
    Class::new(name, Base::Kernel, p, Builder::Weak(b))
}

pub(crate) const CLASSES: &[Class] = &[
    k("Diffusion", none, diffusion),
    k("ADDiffusion", none, diffusion),
    k("CoefDiffusion", p_coef_diffusion, coef_diffusion),
    k("CoeffParamDiffusion", p_param_diffusion, param_diffusion),
    k(
        "FunctionDiffusion",
        p_function_diffusion,
        function_diffusion,
    ),
    k("MatDiffusion", p_mat_diffusion, mat_diffusion),
    k("ADMatDiffusion", p_mat_diffusion, mat_diffusion),
    k("AnisotropicDiffusion", p_anisotropic, anisotropic),
    k("Reaction", p_reaction, reaction),
    k("ADReaction", p_reaction, reaction),
    k("CoefReaction", p_coef_reaction, coef_reaction),
    k("ADCoefReaction", p_coef_reaction, coef_reaction),
    k("MatReaction", p_mat_reaction, mat_reaction),
    k("ADMatReaction", p_mat_reaction, mat_reaction),
    k("BodyForce", p_body_force, body_force),
    k("ADBodyForce", p_body_force, body_force),
    k("CoupledForce", p_coupled_force, coupled_force),
    k("ADCoupledForce", p_coupled_force, coupled_force),
    k("MatCoupledForce", p_mat_coupled_force, mat_coupled_force),
    k(
        "ADMatCoupledForce",
        p_ad_mat_coupled_force,
        ad_mat_coupled_force,
    ),
    k("TimeDerivative", p_time, time_derivative).timed(),
    k("ADTimeDerivative", none, time_derivative).timed(),
    k("CoefTimeDerivative", p_coef_time, coef_time).timed(),
    k("CoupledTimeDerivative", p_coupled_time, coupled_time),
    k("ADCoupledTimeDerivative", p_coupled_time, coupled_time),
    k("ConservativeAdvection", p_advection, advection),
    k("ADConservativeAdvection", p_advection, ad_advection),
    k("MatBodyForce", p_mat_body_force, mat_body_force),
    k("ADMatBodyForce", p_mat_body_force, mat_body_force),
    Class::new(
        "MassLumpedTimeDerivative",
        Base::Kernel,
        none,
        Builder::Lumped,
    )
    .timed(),
    k("NullKernel", p_null, null),
    k("NanAtCountKernel", p_nan, nan),
];

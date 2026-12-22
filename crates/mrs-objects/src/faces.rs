// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Terms on faces between elements: discontinuous Galerkin kernels (`dgkernels`), interface
//! kernels (`interfacekernels`), the boundary conditions that belong to them, and interface
//! materials. MOOSE writes them for the element and for its neighbour; here `here` and `there`.

use crate::build::{Base, Build, Builder, Class, Field};
use crate::{
    Coupled, Ctx, Face, FaceMaterial, FaceMaterialObj, FaceObj, FaceWeak, Flux, FunctionRef, PpRef,
    Prop, Qp, Weak, WeakObj,
};
use mrs_ad::Scalar;
use mrs_core::Result;
use mrs_mesh::Point;
use mrs_params::{InputParameters, Ty};

type Obj = Result<Box<dyn FaceObj>>;

fn none() -> InputParameters {
    InputParameters::new()
}
fn along<T: Scalar>(g: [T; 3], n: &[T; 3]) -> T {
    g[0] * n[0] + g[1] * n[1] + g[2] * n[2]
}
fn normal<T: Scalar>(s: T, n: &[T; 3]) -> [T; 3] {
    n.map(|n| s * n)
}
/// What leaves one side enters the other.
fn exchange<T: Scalar>(s: T) -> [Flux<T>; 2] {
    [Flux::source(s), Flux::source(-s)]
}

/// The object's variable here, and the one named by `neighbor_var` there.
#[derive(Clone, Copy)]
struct Pair {
    u: Coupled,
    v: Coupled,
}
fn pair(b: &Build) -> Result<Pair> {
    Ok(Pair {
        u: b.variable()?,
        v: b.coupled_component("neighbor_var")?,
    })
}

/// `DGDiffusion`: interior penalty for -div(D grad u).
struct DgDiffusion {
    u: Coupled,
    d: Prop,
    epsilon: f64,
    sigma: f64,
    /// Square of the order of the variable, at least 1.
    order2: f64,
}
impl FaceWeak for DgDiffusion {
    fn eval<T: Scalar>(&self, _: &Ctx, f: &Face<T>) -> [Flux<T>; 2] {
        let n = &f.here.outward();
        let (d, e) = (f.here.prop(self.d), f.there.prop(self.d));
        let mean = (d * along(f.here.grad(self.u), n) + e * along(f.there.grad(self.u), n)) * 0.5;
        let jump = f.here.val(self.u) - f.there.val(self.u);
        let s = jump * (self.sigma * self.order2 / f.here.size) - mean;
        let g = jump * (self.epsilon * 0.5);
        [(s, d), (-s, e)].map(|(source, d)| Flux {
            source,
            flux: normal(g * d, n),
        })
    }
}
fn p_sigma() -> InputParameters {
    none()
        .req("sigma", Ty::Real, "sigma")
        .req("epsilon", Ty::Real, "epsilon")
        .def(
            "diff",
            Ty::Str,
            1.0,
            "The diffusion (or thermal conductivity or viscosity) coefficient.",
        )
}
fn dg_diffusion(b: &mut Build) -> Obj {
    let d = b.prop("diff")?;
    Ok(Box::new(DgDiffusion {
        u: b.variable()?,
        d,
        epsilon: b.p.real("epsilon")?,
        sigma: b.p.real("sigma")?,
        order2: b.order_squared()?,
    }))
}

/// `DGFunctionDiffusionDirichletBC`: the boundary term that goes with it.
struct DgDirichlet {
    u: Coupled,
    f: FunctionRef,
    d: Prop,
    epsilon: f64,
    sigma: f64,
    order2: f64,
}
impl Weak for DgDirichlet {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        let d = q.prop(self.d);
        let jump = q.val(self.u) - q.func(c, &self.f);
        Flux {
            source: jump * (self.sigma * self.order2 / q.size)
                - d * along(q.grad(self.u), &q.outward()),
            flux: normal(jump * d * self.epsilon, &q.outward()),
        }
    }
}
fn p_dirichlet() -> InputParameters {
    p_sigma()
        .def(
            "value",
            Ty::Real,
            0.0,
            "The value the variable should have on the boundary",
        )
        .req("function", Ty::Str, "The forcing function.")
        .ignored(&["value"])
}
fn dg_dirichlet(b: &mut Build) -> Result<Box<dyn WeakObj>> {
    Ok(Box::new(DgDirichlet {
        u: b.variable()?,
        f: b.function("function")?,
        d: b.prop("diff")?,
        epsilon: b.p.real("epsilon")?,
        sigma: b.p.real("sigma")?,
        order2: b.order_squared()?,
    }))
}

/// `DGFunctionConvectionDirichletBC`: a penalty on the difference, as strong as the flux.
struct ConvectionDirichlet {
    u: Coupled,
    f: FunctionRef,
    velocity: Point,
}
impl Weak for ConvectionDirichlet {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        let vn = along(self.velocity.map(T::cst), &q.outward());
        let vn = if vn.val() < 0.0 { -vn } else { vn };
        Flux::source((q.val(self.u) - q.func(c, &self.f)) * vn)
    }
}
fn p_convection_dirichlet() -> InputParameters {
    none()
        .def(
            "value",
            Ty::Real,
            0.0,
            "The value the variable should have on the boundary",
        )
        .req("function", Ty::Str, "The forcing function.")
        .req(
            "x",
            Ty::Real,
            "Component of the velocity in the x direction",
        )
        .req(
            "y",
            Ty::Real,
            "Component of the velocity in the y direction",
        )
        .def(
            "z",
            Ty::Real,
            0.0,
            "Component of the velocity in the z direction",
        )
        .ignored(&["value"])
}
fn convection_dirichlet(b: &mut Build) -> Result<Box<dyn WeakObj>> {
    Ok(Box::new(ConvectionDirichlet {
        u: b.variable()?,
        f: b.function("function")?,
        velocity: [b.p.real("x")?, b.p.real("y")?, b.p.real("z")?],
    }))
}

/// `ConservativeAdvectionBC`: the flux v q through the boundary.
struct AdvectionBc {
    velocity: Velocity,
    quantity: Quantity,
}
enum Velocity {
    /// Offset of the first component.
    Prop(usize),
    Function(FunctionRef),
}
enum Quantity {
    Var(Coupled),
    Prop(Prop),
    Given(FunctionRef, Prop),
}
impl Weak for AdvectionBc {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        let v = match &self.velocity {
            Velocity::Prop(o) => std::array::from_fn(|k| q.props[o + k]),
            Velocity::Function(f) => f.vector_value(c, &q.p).map(T::cst),
        };
        let u = match &self.quantity {
            Quantity::Var(u) => q.val(*u),
            Quantity::Prop(p) => q.prop(*p),
            Quantity::Given(f, p) => q.prop(*p) * q.func(c, f),
        };
        Flux::source(along(v, &q.outward()) * u)
    }
}
fn p_advection_bc() -> InputParameters {
    none()
        .opt("velocity_mat_prop", Ty::Str, "Velocity vector as a material property. Should be provided when we want the velocity value to be determined implicitly (e.g. we don't have a Dirichlet condition)")
        .opt("velocity_function", Ty::Str, "Function describing the values of velocity on the boundary.")
        .opt("advected_quantity", Ty::Str, "An optional material property to be advected. If not supplied, then the variable will be used.")
        .opt("primal_dirichlet_value", Ty::Str, "The value of the primal variable on the boundary.")
        .def("primal_coefficient", Ty::Str, 1.0, "If a primal Dirichlet value is supplied, then a coefficient may be optionally multiplied that multiples the Dirichlet value")
}
fn advection_bc(b: &mut Build) -> Result<Box<dyn WeakObj>> {
    let set = |n: &str| b.p.is_set(n);
    let given = set("primal_dirichlet_value");
    if set("primal_coefficient") && !given {
        return Err(b.p.err(
            "primal_coefficient",
            "This parameter should only be provided when 'primal_dirichlet_value' is provided",
        ));
    }
    if given && set("advected_quantity") {
        return Err(b.p.obj_err(
            "Only one of 'primal_dirichlet_value' or 'advected_quantity' should be provided",
        ));
    }
    if set("velocity_mat_prop") == set("velocity_function") {
        return Err(b.p.obj_err(
            "Exactly one of 'velocity_mat_prop' or 'velocity_function' should be provided",
        ));
    }
    let velocity = if set("velocity_function") {
        Velocity::Function(b.function("velocity_function")?)
    } else {
        Velocity::Prop(b.prop_slot(&b.p.str("velocity_mat_prop")?, 3)?)
    };
    let quantity = if given {
        Quantity::Given(
            b.function("primal_dirichlet_value")?,
            b.prop("primal_coefficient")?,
        )
    } else if b.p.is_set("advected_quantity") {
        Quantity::Prop(b.prop("advected_quantity")?)
    } else {
        Quantity::Var(b.variable()?)
    };
    Ok(Box::new(AdvectionBc { velocity, quantity }))
}

/// `DGConvection`: upwind flux of a constant velocity.
struct Upwind {
    u: Coupled,
    velocity: Point,
}
impl FaceWeak for Upwind {
    fn eval<T: Scalar>(&self, _: &Ctx, f: &Face<T>) -> [Flux<T>; 2] {
        let n = &f.here.outward();
        let vn = along(self.velocity.map(T::cst), n);
        let from = if vn.val() >= 0.0 { &f.here } else { &f.there };
        exchange(from.val(self.u) * vn)
    }
}
fn p_upwind() -> InputParameters {
    none().req("velocity", Ty::Point, "Velocity vector")
}
fn upwind(b: &mut Build) -> Obj {
    Ok(Box::new(Upwind {
        u: b.variable()?,
        velocity: b.p.point("velocity")?,
    }))
}

/// `ADDGAdvection`: upwind flux of a velocity property.
struct MatUpwind {
    u: Coupled,
    /// Offset of the first component.
    velocity: usize,
    quantity: Option<Prop>,
}
impl FaceWeak for MatUpwind {
    fn eval<T: Scalar>(&self, _: &Ctx, f: &Face<T>) -> [Flux<T>; 2] {
        let v = |q: &Qp<T>| {
            let v: [T; 3] = std::array::from_fn(|k| q.props[self.velocity + k]);
            along(v, &f.here.outward())
        };
        let vn = (v(&f.here) + v(&f.there)) * 0.5;
        let from = if vn.val() >= 0.0 { &f.here } else { &f.there };
        let u = match self.quantity {
            Some(p) => from.prop(p),
            None => from.val(self.u),
        };
        exchange(vn * u)
    }
}
fn p_mat_upwind() -> InputParameters {
    none().req("velocity", Ty::Str, "Velocity vector").opt(
        "advected_quantity",
        Ty::Str,
        "An optional material property to be advected. If not supplied, then the variable will be used.",
    )
}
fn mat_upwind(b: &mut Build) -> Obj {
    let velocity = b.prop_slot(&b.p.str("velocity")?, 3)?;
    let quantity = match b.p.is_set("advected_quantity") {
        true => Some(b.prop("advected_quantity")?),
        false => None,
    };
    Ok(Box::new(MatUpwind {
        u: b.variable()?,
        velocity,
        quantity,
    }))
}

/// `ADDGCoupledTest`
struct DgCoupled(Coupled, Coupled);
impl FaceWeak for DgCoupled {
    fn eval<T: Scalar>(&self, _: &Ctx, f: &Face<T>) -> [Flux<T>; 2] {
        let Self(u, v) = *self;
        exchange(
            f.here.val(u) * 5.0 - f.there.val(u) * 4.0 + f.here.val(v) * 3.0 - f.there.val(v) * 2.0,
        )
    }
}
fn p_dg_coupled() -> InputParameters {
    none().req("v", Ty::Str, "The coupling variable")
}
fn dg_coupled(b: &mut Build) -> Obj {
    Ok(Box::new(DgCoupled(b.variable()?, b.coupled("v")?)))
}

/// `MatDGKernel`: reads a property and contributes nothing.
struct Nothing;
impl FaceWeak for Nothing {
    fn eval<T: Scalar>(&self, _: &Ctx, _: &Face<T>) -> [Flux<T>; 2] {
        [Flux::default(); 2]
    }
}
fn p_mat_dg() -> InputParameters {
    none().req("mat_prop", Ty::Str, "This is being tested.")
}
fn mat_dg(b: &mut Build) -> Obj {
    b.prop("mat_prop")?;
    Ok(Box::new(Nothing))
}

/// `InterfaceDiffusion`: each side takes the flux of the other.
struct InterfaceDiffusion {
    p: Pair,
    d: [Prop; 2],
    /// A variable whose value is a source here, or whose gradient jump is.
    source: Option<(Coupled, bool)>,
}
impl FaceWeak for InterfaceDiffusion {
    fn eval<T: Scalar>(&self, _: &Ctx, f: &Face<T>) -> [Flux<T>; 2] {
        let n = &f.here.outward();
        let here = f.here.prop(self.d[0]) * along(f.here.grad(self.p.u), n);
        let there = f.there.prop(self.d[1]) * along(f.there.grad(self.p.v), n);
        let [a, b] = match self.source {
            None => [T::default(); 2],
            Some((s, false)) => [f.there.val(s), f.here.val(s)],
            Some((s, true)) => [along(f.here.grad(s), n) - along(f.there.grad(s), n); 2],
        };
        [Flux::source(-(there + a)), Flux::source(here - b)]
    }
}
fn p_interface_diffusion() -> InputParameters {
    none()
        .def("D", Ty::Str, "D", "The diffusion coefficient.")
        .def(
            "D_neighbor",
            Ty::Str,
            "D_neighbor",
            "The neighboring diffusion coefficient.",
        )
}
fn p_coupled_source() -> InputParameters {
    p_interface_diffusion().req(
        "var_source",
        Ty::Str,
        "A variable which provides a source term at the interface",
    )
}
fn interface_diffusion(b: &mut Build) -> Obj {
    let source = match b.p.class.as_str() {
        "InterfaceDiffusion" => None,
        c => Some((b.coupled_component("var_source")?, c.ends_with("Gradient"))),
    };
    Ok(Box::new(InterfaceDiffusion {
        p: pair(b)?,
        d: [b.prop("D")?, b.neighbor_prop("D_neighbor")?],
        source,
    }))
}

/// `PenaltyInterfaceDiffusion`: a penalty on the jump of the values, or of their rates.
struct Penalty {
    p: Pair,
    factor: f64,
    jump: Option<Prop>,
    rates: bool,
}
impl FaceWeak for Penalty {
    fn eval<T: Scalar>(&self, _: &Ctx, f: &Face<T>) -> [Flux<T>; 2] {
        let jump = match self.jump {
            Some(p) => f.here.prop(p),
            None if self.rates => f.here.dot(self.p.u) - f.there.dot(self.p.v),
            None => f.here.val(self.p.u) - f.there.val(self.p.v),
        };
        exchange(jump * self.factor)
    }
}
fn p_penalty_rate() -> InputParameters {
    none().req(
        "penalty",
        Ty::Real,
        "The penalty that penalizes jump between primary and neighbor variables.",
    )
}
fn p_penalty() -> InputParameters {
    p_penalty_rate().opt(
        "jump_prop_name",
        Ty::Str,
        "the name of the material property that calculates the jump.",
    )
}
fn p_vector_penalty() -> InputParameters {
    p_penalty_rate().unported(&["jump_prop_name"])
}
fn penalty(b: &mut Build) -> Obj {
    let rates = b.p.class.ends_with("Dot");
    let jump = match !rates && b.p.is_set("jump_prop_name") {
        true => Some(b.prop("jump_prop_name")?),
        false => None,
    };
    Ok(Box::new(Penalty {
        p: pair(b)?,
        factor: b.p.real("penalty")?,
        jump,
        rates,
    }))
}

/// `InterfaceReaction` and `ADMatInterfaceReaction`: the rate kf u - kb v.
struct Reaction {
    p: Pair,
    k: [Prop; 2],
}
impl FaceWeak for Reaction {
    fn eval<T: Scalar>(&self, _: &Ctx, f: &Face<T>) -> [Flux<T>; 2] {
        let (kf, kb) = (f.here.prop(self.k[0]), f.there.prop(self.k[1]));
        exchange(kf * f.here.val(self.p.u) - kb * f.there.val(self.p.v))
    }
}
fn p_reaction() -> InputParameters {
    none()
        .req("kf", Ty::Real, "Forward reaction rate coefficient.")
        .req("kb", Ty::Real, "Backward reaction rate coefficient.")
}
fn reaction(b: &mut Build) -> Obj {
    Ok(Box::new(Reaction {
        p: pair(b)?,
        k: [b.p.real("kf")?, b.p.real("kb")?].map(Prop::Const),
    }))
}
fn p_mat_reaction() -> InputParameters {
    none()
        .def(
            "forward_rate",
            Ty::Str,
            "kf",
            "Forward reaction rate coefficient.",
        )
        .def(
            "backward_rate",
            Ty::Str,
            "kb",
            "Backward reaction rate coefficient.",
        )
}
fn mat_reaction(b: &mut Build) -> Obj {
    Ok(Box::new(Reaction {
        p: pair(b)?,
        k: [b.prop("forward_rate")?, b.neighbor_prop("backward_rate")?],
    }))
}

/// `ADMaterialPropertySource`: a property of this side is the flux.
struct PropertySource(Prop);
impl FaceWeak for PropertySource {
    fn eval<T: Scalar>(&self, _: &Ctx, f: &Face<T>) -> [Flux<T>; 2] {
        exchange(f.here.prop(self.0))
    }
}
fn p_property_source() -> InputParameters {
    none().req(
        "source",
        Ty::Str,
        "The material property that is the flux source.",
    )
}
fn property_source(b: &mut Build) -> Obj {
    Ok(Box::new(PropertySource(b.prop("source")?)))
}

/// `OneSideDiffusion`: the other side takes the flux of this one.
struct OneSide(Coupled, f64);
impl FaceWeak for OneSide {
    fn eval<T: Scalar>(&self, _: &Ctx, f: &Face<T>) -> [Flux<T>; 2] {
        let g = along(f.here.grad(self.0), &f.here.outward()) * self.1;
        [Flux::default(), Flux::source(g)]
    }
}
fn p_one_side() -> InputParameters {
    none().def("D", Ty::Real, 1.0, "The diffusion coefficient.")
}
fn one_side(b: &mut Build) -> Obj {
    if !b.p.is_set("boundary") {
        return Err(b.p.obj_err("In order to use the OneSideDiffusion dgkernel, you must specify a boundary where it will live."));
    }
    Ok(Box::new(OneSide(b.variable()?, b.p.real("D")?)))
}

/// `InterfacialSource`: the same source on both sides.
struct Source {
    scale: f64,
    f: FunctionRef,
    pp: PpRef,
}
impl FaceWeak for Source {
    fn eval<T: Scalar>(&self, c: &Ctx, f: &Face<T>) -> [Flux<T>; 2] {
        let s = -self.scale * self.pp.get(c) * self.f.value(c, &f.here.p);
        [Flux::source(T::cst(s)); 2]
    }
}
fn p_source() -> InputParameters {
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
            1,
            "A function that describes the body force",
        )
        .def(
            "postprocessor",
            Ty::Str,
            1,
            "A postprocessor whose value is multiplied by the body force",
        )
}
fn source(b: &mut Build) -> Obj {
    Ok(Box::new(Source {
        scale: b.p.real("value")?,
        f: b.function("function")?,
        pp: b.pp("postprocessor")?,
    }))
}

/// `ConsumerInterfaceMaterial`: a copy of a property of this side.
struct PropertyCopy(Prop);
impl FaceMaterial for PropertyCopy {
    fn eval<T: Scalar>(&self, _: &Ctx, f: &Face<T>, out: &mut [T]) {
        out[0] = f.here.prop(self.0);
    }
}
fn p_copy() -> InputParameters {
    none()
        .req(
            "prop_consumed",
            Ty::Str,
            "the material property that will be used to compute the property provided by this",
        )
        .req(
            "prop_produced",
            Ty::Str,
            "The name of the material property that this material produces",
        )
}
fn copy(b: &mut Build) -> Result<Box<dyn FaceMaterialObj>> {
    let from = b.prop("prop_consumed")?;
    b.declare(&b.p.str("prop_produced")?, 1)?;
    Ok(Box::new(PropertyCopy(from)))
}

/// `JumpInterfaceMaterial`: the jump of a variable, twice.
struct Jump(Pair);
impl FaceMaterial for Jump {
    fn eval<T: Scalar>(&self, _: &Ctx, f: &Face<T>, out: &mut [T]) {
        out.fill(f.here.val(self.0.u) - f.there.val(self.0.v));
    }
}
fn p_jump() -> InputParameters {
    none().req("var", Ty::Str, "Name of the variable").req(
        "neighbor_var",
        Ty::Str,
        "Name of the neighbor variable",
    )
}
fn jump(b: &mut Build) -> Result<Box<dyn FaceMaterialObj>> {
    b.declare("jump", 1)?;
    b.declare("ad_jump", 1)?;
    Ok(Box::new(Jump(Pair {
        u: b.coupled("var")?,
        v: b.coupled("neighbor_var")?,
    })))
}

const fn d(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> Obj) -> Class {
    Class::new(name, Base::DgKernel, p, Builder::Face(b))
}
const fn i(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> Obj) -> Class {
    Class::new(name, Base::InterfaceKernel, p, Builder::Face(b))
}

pub(crate) const CLASSES: &[Class] = &[
    d("DGDiffusion", p_sigma, dg_diffusion),
    d("ADDGDiffusion", p_sigma, dg_diffusion),
    d("DGConvection", p_upwind, upwind),
    d("ADDGAdvection", p_mat_upwind, mat_upwind),
    d("ADDGCoupledTest", p_dg_coupled, dg_coupled),
    d("MatDGKernel", p_mat_dg, mat_dg),
    Class::new(
        "DGFunctionDiffusionDirichletBC",
        Base::IntegratedBc,
        p_dirichlet,
        Builder::Weak(dg_dirichlet),
    ),
    i(
        "InterfaceDiffusion",
        p_interface_diffusion,
        interface_diffusion,
    ),
    i(
        "ADCoupledInterfacialSource",
        p_coupled_source,
        interface_diffusion,
    ),
    i(
        "ADCoupledInterfacialSourceGradient",
        p_coupled_source,
        interface_diffusion,
    ),
    i("PenaltyInterfaceDiffusion", p_penalty, penalty),
    i("ADPenaltyInterfaceDiffusion", p_penalty, penalty),
    i("PenaltyInterfaceDiffusionDot", p_penalty_rate, penalty).timed(),
    i("InterfaceReaction", p_reaction, reaction),
    i("ADMatInterfaceReaction", p_mat_reaction, mat_reaction),
    i(
        "ADMaterialPropertySource",
        p_property_source,
        property_source,
    ),
    i("OneSideDiffusion", p_one_side, one_side),
    i("InterfacialSource", p_source, source),
    Class::new(
        "JumpInterfaceMaterial",
        Base::InterfaceMaterial,
        p_jump,
        Builder::FaceMaterial(jump),
    ),
    Class::new(
        "DGFunctionConvectionDirichletBC",
        Base::IntegratedBc,
        p_convection_dirichlet,
        Builder::Weak(convection_dirichlet),
    ),
    Class::new(
        "ConservativeAdvectionBC",
        Base::IntegratedBc,
        p_advection_bc,
        Builder::Weak(advection_bc),
    ),
    Class::new(
        "ADConservativeAdvectionBC",
        Base::IntegratedBc,
        p_advection_bc,
        Builder::Weak(advection_bc),
    ),
    i("VectorPenaltyInterfaceDiffusion", p_vector_penalty, penalty).on(Field::Vector),
    i(
        "ADVectorCoupledInterfacialSource",
        p_coupled_source,
        interface_diffusion,
    )
    .on(Field::Vector),
    Class::new(
        "ConsumerInterfaceMaterial",
        Base::InterfaceMaterial,
        p_copy,
        Builder::FaceMaterial(copy),
    ),
];

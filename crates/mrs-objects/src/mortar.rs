// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Mortar constraints: equations on the segments between two surfaces, with or without a
//! Lagrange multiplier on the secondary one.

use crate::build::{Base, Build, Builder, Class};
use crate::functions::FunctionRef;
use crate::{Coupled, Ctx, Flux, Meeting, Mortar, MortarObj, Prop, Qp};
use mrs_ad::Scalar;
use mrs_core::{Error, Result};
use mrs_params::{InputParameters, Ty};

type Obj = Result<Box<dyn MortarObj>>;

/// Parameters of the objects that work on mortar segments (`MortarConsumerInterface`).
pub fn consumer() -> InputParameters {
    InputParameters::new()
        .req("primary_boundary", Ty::Str, "The name of the primary boundary sideset.")
        .req("secondary_boundary", Ty::Str, "The name of the secondary boundary sideset.")
        .req("primary_subdomain", Ty::Str, "The name of the primary subdomain.")
        .req("secondary_subdomain", Ty::Str, "The name of the secondary subdomain.")
        .def("periodic", Ty::Bool, false, "Whether this constraint is going to be used to enforce a periodic condition. This has the effect of changing the normals vector for projection from outward to inward facing")
        .def("debug_mesh", Ty::Bool, false, "Whether this constraint is going to enable mortar segment mesh debug information. An exodusfile will be generated if the user sets this flag to true")
        .def("correct_edge_dropping", Ty::Bool, false, "Whether to enable correct edge dropping treatment for mortar constraints. When disabled any Lagrange Multiplier degree of freedom on a secondary element without full primary contributions will be set (strongly) to 0.")
        .def("interpolate_normals", Ty::Bool, true, "Whether to interpolate the nodal normals (e.g. classic idea of evaluating field at quadrature points). If this is set to false, then non-interpolated nodal normals will be used, and then the _normals member should be indexed with _i instead of _qp")
        .def("minimum_projection_angle", Ty::Real, 40, "Parameter to control which angle (in degrees) is admissible for the creation of mortar segments.  If set to a value close to zero, very oblique projections are allowed, which can result in mortar segments solving physics not meaningfully, and overprojection of primary nodes onto the mortar segment mesh in extreme cases. In 3D with mortar_3d_subpatch_plane = GEOMETRIC_NORMAL, this parameter also controls which primary and secondary subpatch normal pairings are admissible before polygon clipping.")
        .def("mortar_3d_subpatch_plane", Ty::Enum("GEOMETRIC_NORMAL AVERAGED_NODAL_NORMAL"), "GEOMETRIC_NORMAL", "Method used to construct the local 3D mortar subpatch planes used for projection and clipping. GEOMETRIC_NORMAL uses the geometric normal of each linear or bilinear secondary subpatch. AVERAGED_NODAL_NORMAL uses the averaged nodal normal on each secondary subpatch.")
        .def("mortar_3d_qp_mapping", Ty::Enum("normal_projection reference_interpolation"), "normal_projection", "Method used to map quadrature points on 3D mortar segments to primary and secondary parent-face reference coordinates. This parameter has no effect for 2D mortar.")
        .def("triangulation", Ty::Enum("vertex centroid ear_clipping delaunay"), "centroid", "Strategy used to triangulate clipped 3D mortar polygons into mortar segments. The default is 'centroid' to preserve the legacy 3D mortar segmentation behavior.")
        .def("triangulate_triangles", Ty::Bool, false, "Whether a clipped 3D mortar polygon that is already a triangle should still be subdivided during triangulation. When enabled, already-triangular polygons are subdivided with the centroid-based path because the vertex-fan, ear-clipping, and Delaunay backends cannot refine a triangle any further on their own.")
        // which elements other processes must know
        .ignored(&["ghost_point_neighbors", "ghost_higher_d_neighbors"])
}

/// Parameters of `MortarConstraintBase` beside those of the base class.
pub(crate) fn constraint() -> InputParameters {
    consumer()
        .only(&[("debug_mesh", "false"), ("interpolate_normals", "true")])
        .opt("variable", Ty::Str, "The name of the lagrange multiplier variable that this constraint is applied to. This parameter may not be supplied in the case of using penalty methods for example")
        .opt("secondary_variable", Ty::Str, "Primal variable on secondary surface.")
        .opt("primary_variable", Ty::Str, "Primal variable on primary surface. If this parameter is not provided then the primary variable will be initialized to the secondary variable")
        .def("compute_primal_residuals", Ty::Bool, true, "Whether to compute residuals for the primal variable.")
        .def("compute_lm_residuals", Ty::Bool, true, "Whether to compute Lagrange Multiplier residuals")
        .def("quadrature", Ty::Enum("DEFAULT FIRST SECOND THIRD FOURTH"), "DEFAULT", "Polynomial basis order (think Variable order) to assume when building quadrature rules to use on mortar segments.")
        .def("segment_quadrature", Ty::Enum("DEFAULT FIRST SECOND THIRD FOURTH FIFTH SIXTH SEVENTH EIGHTH NINTH"), "DEFAULT", "Mortar segment quadrature order.")
        .def("use_petrov_galerkin", Ty::Bool, false, "Whether to use the Petrov-Galerkin approach for the mortar-based constraints. If set to true, we use the standard basis as the test function and dual basis as the shape function for the interpolation of the Lagrange multiplier variable.")
        .opt("aux_lm", Ty::Str, "Auxiliary Lagrange multiplier variable that is utilized together with the Petrov-Galerkin approach.")
}

/// The unknowns on both sides: the secondary, then the primary one.
pub fn sides(b: &Build) -> Result<[Coupled; 2]> {
    let given = |n: &str| b.p.is_set(n);
    let [first, second] = ["secondary_variable", "primary_variable"];
    let of = |param: &'static str| match b.elsewhere(param)? {
        v @ Coupled::Sol(_) => Ok(v),
        _ => Err(b.p.err(param, "a solver variable is needed here")),
    };
    match (given(first), given(second)) {
        (true, true) => Ok([of(first)?, of(second)?]),
        (true, false) => Ok([of(first)?; 2]),
        (false, true) => Ok([of(second)?; 2]),
        _ => Err(b
            .p
            .err(first, "a variable on the secondary surface is needed")),
    }
}
fn multiplier(b: &Build) -> Result<Coupled> {
    if !b.p.is_set("variable") {
        return Err(b
            .p
            .err("variable", "this constraint needs a Lagrange multiplier"));
    }
    b.elsewhere("variable")
}

fn dot<T: Scalar>(a: [T; 3], b: [f64; 3]) -> T {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn none<T: Scalar>() -> Flux<T> {
    Flux::source(T::default())
}

/// `EqualValueConstraint`
struct EqualValue {
    lm: Coupled,
    u: [Coupled; 2],
    delta: f64,
    /// Both belong to the secondary side, as upstream.
    diffusivity: [Prop; 2],
}
impl Mortar for EqualValue {
    fn eval<T: Scalar>(&self, _: &Ctx, m: &Meeting<T>) -> [Flux<T>; 3] {
        let l = m.lower.val(self.lm);
        let (a, b) = (m.secondary.val(self.u[0]), m.primary.val(self.u[1]));
        let mut out = [Flux::source(-l), Flux::source(l), Flux::source(b - a)];
        if self.delta > 1e-12 {
            let n = m.normal;
            let of = |k: usize| {
                let q = [&m.secondary, &m.primary][k];
                let d = m.secondary.prop(self.diffusivity[k]);
                let missing = l - d * dot(q.grad(self.u[k]), n);
                (d, missing * (self.delta * m.sizes[k]))
            };
            for (k, row) in out.iter_mut().take(2).enumerate() {
                let (d, f) = of(k);
                row.flux = n.map(|n| d * f * n);
            }
            out[2].source = out[2].source - of(0).1 - of(1).1;
        }
        out
    }
}
fn equal_value(b: &mut Build) -> Obj {
    Ok(Box::new(EqualValue {
        lm: multiplier(b)?,
        u: sides(b)?,
        delta: b.p.real("delta")?,
        diffusivity: [b.prop("diff_secondary")?, b.prop("diff_primary")?],
    }))
}
fn p_equal_value() -> InputParameters {
    InputParameters::new()
        .def(
            "delta",
            Ty::Real,
            0,
            "The coefficient for stabilizing terms",
        )
        .range("delta", "0<=delta<=1")
        .def(
            "diff_secondary",
            Ty::Str,
            1,
            "The diffusivity on the secondary side",
        )
        .def(
            "diff_primary",
            Ty::Str,
            1,
            "The diffusivity on the primary side",
        )
}

/// `EqualGradientConstraint`
struct EqualGradient {
    lm: Coupled,
    u: [Coupled; 2],
    component: usize,
}
impl Mortar for EqualGradient {
    fn eval<T: Scalar>(&self, _: &Ctx, m: &Meeting<T>) -> [Flux<T>; 3] {
        let (l, k) = (m.lower.val(self.lm), self.component);
        let along = |v: T| {
            let mut f = [T::default(); 3];
            f[k] = v;
            Flux::flux(f)
        };
        let jump = m.primary.grad(self.u[1])[k] - m.secondary.grad(self.u[0])[k];
        [along(-l), along(l), Flux::source(jump)]
    }
}
fn equal_gradient(b: &mut Build) -> Obj {
    let component = b.p.uint("component")?;
    if component > 2 {
        return Err(b.p.err("component", "a component is 0, 1 or 2"));
    }
    Ok(Box::new(EqualGradient {
        lm: multiplier(b)?,
        u: sides(b)?,
        component,
    }))
}

/// `PenaltyEqualValueConstraint`
struct Penalty {
    u: [Coupled; 2],
    penalty: f64,
}
impl Mortar for Penalty {
    fn eval<T: Scalar>(&self, _: &Ctx, m: &Meeting<T>) -> [Flux<T>; 3] {
        let jump = (m.primary.val(self.u[1]) - m.secondary.val(self.u[0])) * self.penalty;
        [Flux::source(-jump), Flux::source(jump), none()]
    }
}
fn penalty(b: &mut Build) -> Obj {
    Ok(Box::new(Penalty {
        u: sides(b)?,
        penalty: b.p.real("penalty_value")?,
    }))
}
fn p_penalty() -> InputParameters {
    InputParameters::new()
        .req("penalty_value", Ty::Real, "Penalty value used to impose a generalized force capturing the mortar constraint equation")
        .range("penalty_value", "penalty_value>0")
}

/// Periodic conditions with a mean gradient `kappa`, which are scalar unknowns
/// (`PeriodicSegmentalConstraint`, `PenaltyPeriodicSegmentalConstraint`, `TestPeriodicSole`).
struct Segmental {
    lm: Option<Coupled>,
    u: [Coupled; 2],
    /// Without a multiplier.
    penalty: f64,
    /// The gradient, and those of its components that this object adds to the field.
    kappa: [[Coupled; 3]; 2],
    sigma: [Coupled; 3],
    /// Direction of each row.
    rows: Vec<usize>,
}
impl Segmental {
    fn across<T>(m: &Meeting<T>) -> [f64; 3] {
        std::array::from_fn(|k| m.primary.p[k] - m.secondary.p[k])
    }
}
impl Mortar for Segmental {
    fn eval<T: Scalar>(&self, _: &Ctx, m: &Meeting<T>) -> [Flux<T>; 3] {
        let mean = dot(self.kappa[1].map(|c| m.secondary.val(c)), Self::across(m));
        if self.lm.is_some() {
            [none(), none(), Flux::source(-mean)]
        } else {
            let f = mean * self.penalty;
            [Flux::source(f), Flux::source(-f), none()]
        }
    }
    fn rows(&self) -> usize {
        self.rows.len()
    }
    fn row<T: Scalar>(&self, _: &Ctx, m: &Meeting<T>, h: usize) -> T {
        let (d, at) = (Self::across(m), &m.secondary);
        let sigma = dot(self.sigma.map(|c| at.val(c)), m.normal);
        let inner = match self.lm {
            Some(l) => -m.lower.val(l),
            None => {
                let jump = m.primary.val(self.u[1]) - at.val(self.u[0]);
                (dot(self.kappa[0].map(|c| at.val(c)), d) - jump) * self.penalty
            }
        };
        (inner - sigma) * d[self.rows[h]]
    }
}
/// Up to three components, with zeros for those that do not exist.
fn padded(v: &[Coupled], n: usize) -> [Coupled; 3] {
    std::array::from_fn(|k| match v.get(k) {
        Some(c) if k < n => *c,
        _ => Coupled::Const(0.0),
    })
}
fn controlled(b: &Build, param: &str) -> Result<Vec<Coupled>> {
    let v = b.components(param)?;
    if v.iter().any(|c| matches!(c, Coupled::Sol(_))) {
        return Err(b.p.err(
            param,
            format_args!(
                "Must assign auxiliary scalar variable to {param}, rather than nonlinear variable"
            ),
        ));
    }
    Ok(v)
}
fn segmental(b: &mut Build, with_penalty: bool) -> Obj {
    let kappa = b.components("epsilon")?;
    let sigma = controlled(b, "sigma")?;
    if sigma.len() < kappa.len() {
        return Err(b.p.err("sigma", "it has fewer components than 'epsilon'"));
    }
    if kappa.len() > 3 {
        return Err(b.p.err("epsilon", "it has more than three components"));
    }
    let (n, all) = (kappa.len(), padded(&kappa, 3));
    Ok(Box::new(Segmental {
        lm: match with_penalty {
            true => None,
            false => Some(multiplier(b)?),
        },
        u: sides(b)?,
        penalty: match with_penalty {
            true => b.p.real("penalty_value")?,
            false => 0.0,
        },
        kappa: [all; 2],
        sigma: padded(&sigma, n),
        rows: (0..n).collect(),
    }))
}
fn scalar() -> InputParameters {
    InputParameters::new().def(
        "compute_scalar_residuals",
        Ty::Bool,
        true,
        "Whether to compute scalar residuals",
    )
}
fn p_segmental() -> InputParameters {
    scalar()
        .opt("epsilon", Ty::Strs, "Primary coupled scalar variable")
        .req("sigma", Ty::Strs, "Controlled scalar averaging variable")
}
fn p_penalty_segmental() -> InputParameters {
    p_segmental().def(
        "penalty_value",
        Ty::Real,
        1,
        "Penalty value used to impose a generalized force capturing the mortar constraint equation",
    )
}
fn p_sole() -> InputParameters {
    scalar()
        .opt("kappa", Ty::Strs, "Primary coupled scalar variable")
        .req(
            "kappa_aux",
            Ty::Strs,
            "Controlled scalar averaging variable",
        )
        .req(
            "kappa_other",
            Ty::Strs,
            "Other component of coupled scalar variable",
        )
        .req("component", Ty::Uint, "Which direction this kernel acts in")
}
fn sole(b: &mut Build, penalty: &str) -> Obj {
    let one = |param: &str| b.components(param).map(|v| v[0]);
    let (own, other) = (one("kappa")?, one("kappa_other")?);
    let k = b.p.uint("component")?.min(1);
    let zero = Coupled::Const(0.0);
    let mut kappa = [[zero; 3]; 2];
    (kappa[0][k], kappa[0][1 - k], kappa[1][k]) = (own, other, own);
    Ok(Box::new(Segmental {
        lm: None,
        u: sides(b)?,
        penalty: b.p.real(penalty)?,
        kappa,
        sigma: padded(&b.components("kappa_aux")?, 2),
        rows: vec![k],
    }))
}

/// Heat through a gap, whose width divides the conductance (`GapHeatConductanceTest`,
/// `GapHeatConductanceMaterial`).
struct GapHeat {
    lm: Coupled,
    u: [Coupled; 2],
    conductance: [Prop; 2],
    /// Sources of a manufactured solution.
    sources: Option<[FunctionRef; 2]>,
    layer: Option<Prop>,
}
impl Mortar for GapHeat {
    fn eval<T: Scalar>(&self, c: &Ctx, m: &Meeting<T>) -> [Flux<T>; 3] {
        let l = m.lower.val(self.lm);
        let place = |q: &Qp<T>| q.moved.map_or(q.p.map(T::cst), |m| m[0]);
        let (x, y) = (place(&m.secondary), place(&m.primary));
        let gap = (0..3).fold(T::default(), |s, k| s + (x[k] - y[k]) * (x[k] - y[k]));
        let sum = m.secondary.prop(self.conductance[0]) + m.primary.prop(self.conductance[1]);
        let mut h = sum * 0.5 / gap.sqrt();
        if let Some(layer) = self.layer {
            h = h * m.secondary.prop(layer) * 0.5;
        }
        let (mut a, mut b) = (l, -l);
        if let Some([f, g]) = &self.sources {
            a += m.secondary.func(c, f);
            b += m.primary.func(c, g);
        }
        let jump = m.secondary.val(self.u[0]) - m.primary.val(self.u[1]);
        [Flux::source(a), Flux::source(b), Flux::source(l - h * jump)]
    }
}
fn conductances(p: InputParameters) -> InputParameters {
    p.def(
        "secondary_gap_conductance",
        Ty::Str,
        "gap_conductance",
        "The material property name providing the gap conductance on the secondary side",
    )
    .def(
        "primary_gap_conductance",
        Ty::Str,
        "gap_conductance",
        "The material property name providing the gap conductance on the primary side",
    )
}
fn p_gap_heat() -> InputParameters {
    conductances(InputParameters::new())
        .def(
            "secondary_mms_function",
            Ty::Str,
            0,
            "An mms function to apply to the secondary side",
        )
        .def(
            "primary_mms_function",
            Ty::Str,
            0,
            "An mms function to apply to the primary side",
        )
        // two ways to the same values
        .ignored(&["functor_evals_for_primal"])
}
fn gap_heat(b: &mut Build, tested: bool) -> Obj {
    Ok(Box::new(GapHeat {
        lm: multiplier(b)?,
        u: sides(b)?,
        conductance: [
            b.prop("secondary_gap_conductance")?,
            b.neighbor_prop("primary_gap_conductance")?,
        ],
        sources: match tested {
            true => Some([
                b.function("secondary_mms_function")?,
                b.function("primary_mms_function")?,
            ]),
            false => None,
        },
        // upstream asks for this name, whatever 'material_property' says
        layer: match tested {
            true => None,
            false => Some(b.prop_named("layer_modifier")?),
        },
    }))
}
fn p_gap_material() -> InputParameters {
    conductances(InputParameters::new()).ignored(&["gap_conductance_constant", "material_property"])
}

/// The unknowns whose rows [`Mortar::row`] fills, if any.
pub fn scalar_rows(b: &Build) -> Result<Vec<usize>> {
    if !b.p.declares("compute_scalar_residuals") || !b.p.bool("compute_scalar_residuals")? {
        return Ok(Vec::new());
    }
    let param = ["epsilon", "kappa"][usize::from(b.p.declares("kappa"))];
    let mut out = Vec::new();
    for c in b.components(param)? {
        match c {
            Coupled::Sol(v) => out.push(v),
            _ => return Err(Error::input("a solver variable is needed here").at(b.p.loc_of(param))),
        }
    }
    Ok(out)
}

const fn c(
    name: &'static str,
    params: fn() -> InputParameters,
    make: fn(&mut Build) -> Obj,
) -> Class {
    Class::new(name, Base::Mortar, params, Builder::Mortar(make))
}

pub(crate) const CLASSES: &[Class] = &[
    c("EqualValueConstraint", p_equal_value, equal_value),
    c(
        "EqualGradientConstraint",
        || InputParameters::new().req("component", Ty::Uint, "Gradient component to constrain"),
        equal_gradient,
    ),
    c("PenaltyEqualValueConstraint", p_penalty, penalty),
    c("ADPenaltyEqualValueConstraint", p_penalty, penalty),
    c("PeriodicSegmentalConstraint", p_segmental, |b| {
        segmental(b, false)
    }),
    c("ADPeriodicSegmentalConstraint", p_segmental, |b| {
        segmental(b, false)
    }),
    c(
        "PenaltyPeriodicSegmentalConstraint",
        p_penalty_segmental,
        |b| segmental(b, true),
    ),
    c(
        "ADPenaltyPeriodicSegmentalConstraint",
        p_penalty_segmental,
        |b| segmental(b, true),
    ),
    c(
        "TestPeriodicSole",
        || {
            p_sole().def("penalty_value", Ty::Real, 1, "Penalty value used to impose a generalized force capturing the mortar constraint equation")
        },
        |b| sole(b, "penalty_value"),
    ),
    c(
        "ADTestPeriodicSole",
        || p_sole().def("pen_scale", Ty::Real, 1, "Increase or decrease the penalty"),
        |b| sole(b, "pen_scale"),
    ),
    c("GapHeatConductanceTest", p_gap_heat, |b| gap_heat(b, true)),
    c("GapHeatConductanceMaterial", p_gap_material, |b| {
        gap_heat(b, false)
    }),
];

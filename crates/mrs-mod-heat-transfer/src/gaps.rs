// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Heat transfer across gaps: `GapHeatTransfer`, `GapPerfectConductance`, `GapConductance`
//! and `GapHeatPointSourceMaster`.

use crate::none;
use mrs_ad::Scalar;
use mrs_core::{Error, Result};
use mrs_objects::{
    Base, Build, Builder, Class, Coord, Coupled, Ctx, Flux, FunctionRef, Material, MaterialObj,
    Prop, Qp, Weak, WeakObj, p_search,
};
use mrs_params::{InputParameters, Ty};

/// Orders of variables (`AddVariableAction::getNonlinearVariableOrders`).
const ORDERS: &str = "CONSTANT FIRST SECOND THIRD FOURTH FIFTH SIXTH SEVENTH EIGHTH NINTH";

type Vector = [f64; 3];
fn dot(a: Vector, b: Vector) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn sub(a: Vector, b: Vector) -> Vector {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// Shape of the two surfaces.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Geometry {
    Plate,
    /// Two points of the axis.
    Cylinder(Vector, Vector),
    Sphere(Vector),
}

/// `GapConductance::setGapGeometryParameters`.
fn geometry(b: &Build) -> Result<Geometry> {
    let coord = b.env.coord;
    let given = |n: &str| b.p.is_set(n);
    let wrong = |text: &str| Err(b.p.obj_err(text));
    let kind = if given("gap_geometry_type") {
        b.p.option("gap_geometry_type")?
    } else {
        match coord {
            Coord::Xyz => "PLATE",
            Coord::Rz(_) => "CYLINDER",
            Coord::Spherical => "SPHERE",
        }
        .to_string()
    };
    let axis = ["cylinder_axis_point_1", "cylinder_axis_point_2"];
    match (kind.as_str(), coord) {
        ("PLATE", Coord::Spherical) => wrong(
            "'gap_geometry_type = PLATE' cannot be used with models having a spherical coordinate system.",
        ),
        ("PLATE", _) => Ok(Geometry::Plate),
        ("CYLINDER", Coord::Xyz) => {
            if !axis.iter().all(|n| given(n)) {
                return wrong(
                    "For 'gap_geometry_type = CYLINDER' to be used with a Cartesian model, 'cylinder_axis_point_1' and 'cylinder_axis_point_2' must be specified.",
                );
            }
            Ok(Geometry::Cylinder(b.p.point(axis[0])?, b.p.point(axis[1])?))
        }
        ("CYLINDER", Coord::Rz(radial)) => {
            if axis.iter().any(|n| given(n)) {
                return wrong(
                    "The 'cylinder_axis_point_1' and 'cylinder_axis_point_2' cannot be specified with axisymmetric models.  The y-axis is used as the cylindrical axis of symmetry.",
                );
            }
            let mut along = [0.0; 3];
            along[1 - radial] = 1.0;
            Ok(Geometry::Cylinder([0.0; 3], along))
        }
        ("CYLINDER", Coord::Spherical) => wrong(
            "'gap_geometry_type = CYLINDER' cannot be used with models having a spherical coordinate system.",
        ),
        (_, Coord::Spherical) => {
            if given("sphere_origin") {
                return wrong(
                    "The 'sphere_origin' cannot be specified with spherical models.  x=0 is used as the spherical origin.",
                );
            }
            Ok(Geometry::Sphere([0.0; 3]))
        }
        _ => {
            if !given("sphere_origin") {
                return wrong(
                    "For 'gap_geometry_type = SPHERE' to be used with a Cartesian or axisymmetric model, 'sphere_origin' must be specified.",
                );
            }
            Ok(Geometry::Sphere(b.p.point("sphere_origin")?))
        }
    }
}

/// Radii of the inner and the outer surface, and of the one the point is on.
struct Radii {
    inner: f64,
    outer: f64,
    own: f64,
}

impl Geometry {
    /// `GapConductance::computeGapRadii`. A normal at right angles to the radius, which
    /// upstream refuses, gives NaN and so ends the solve.
    fn radii(self, p: Vector, normal: Vector, distance: f64) -> Radii {
        let from = match self {
            Self::Plate => {
                return Radii {
                    inner: 0.0,
                    outer: -distance,
                    own: 0.0,
                };
            }
            Self::Cylinder(a, b) => {
                let along = sub(b, a);
                let t = -dot(sub(a, p), along) / dot(along, along);
                std::array::from_fn(|k| a[k] + t * along[k])
            }
            Self::Sphere(origin) => origin,
        };
        let out = sub(p, from);
        let (own, side) = (dot(out, out).sqrt(), dot(out, normal));
        // the distance is negative
        let (inner, outer) = if side > 0.0 {
            (own, own - distance)
        } else if side < 0.0 {
            (own + distance, own)
        } else {
            (f64::NAN, f64::NAN)
        };
        Radii { inner, outer, own }
    }

    /// `GapConductance::gapLength`.
    fn length(self, r: &Radii, max: f64) -> f64 {
        let l = match self {
            Self::Plate => r.outer - r.inner,
            Self::Cylinder(..) => r.own * (r.outer / r.inner).ln(),
            Self::Sphere(_) => r.own * r.own * (1.0 / r.inner - 1.0 / r.outer),
        };
        // as `std::min(l, max)`, which keeps a NaN
        if max < l { max } else { l }
    }
}

/// Distance to the other side and a value there: from two variables, or from a search at each
/// quadrature point.
enum Beyond {
    Variables(Coupled, Coupled),
    Points(usize),
}
/// Distance, value and edge factor.
struct Seen(f64, f64, f64);
impl Beyond {
    fn at<T: Scalar>(&self, q: &Qp<T>) -> Option<Seen> {
        match self {
            Self::Variables(d, t) => Some(Seen(q.val(*d).val(), q.val(*t).val(), 1.0)),
            Self::Points(g) => q.across(*g).map(|a| Seen(a.distance, a.value, a.edge)),
        }
    }
}

/// `GapConductance`: conduction through the gap and radiation between its sides.
struct Conductance {
    t: Coupled,
    beyond: Beyond,
    shape: Geometry,
    k: f64,
    law: Option<(FunctionRef, Option<Coupled>)>,
    sigma: f64,
    /// Emissivities of the primary and the secondary surface.
    emissivity: [f64; 2],
    min: f64,
    linear_below: bool,
    max: f64,
}
impl Material for Conductance {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>, out: &mut [T]) {
        out.iter_mut().for_each(|o| *o = T::cst(0.0));
        let Some(Seen(distance, other, _)) = self.beyond.at(q) else {
            return;
        };
        let mut k = self.k;
        if let Some((f, of)) = &self.law {
            let t = of.map_or(c.t, |v| q.val(v).val());
            k *= f.value(&Ctx { t, ..*c }, &q.p);
        }
        let r = self.shape.radii(q.p, q.normal, distance);
        let length = self.shape.length(&r, self.max);
        // `gapAttenuation`
        let inverse = if length > self.min {
            1.0 / length
        } else if self.linear_below {
            1.0 / self.min - (length - self.min) / (self.min * self.min)
        } else {
            1.0 / self.min
        };
        let (radiation, slope) = self.radiation(q.val(self.t), other, &r);
        out[0] = radiation + k * inverse;
        out[1] = T::cst(slope);
        out[2] = T::cst(k);
    }
}
impl Conductance {
    /// Radiative conductance in the diffusion approximation, and its derivative.
    fn radiation<T: Scalar>(&self, t: T, other: f64, r: &Radii) -> (T, f64) {
        let [a, b] = self.emissivity;
        if a == 0.0 || b == 0.0 || 1.0 / a + 1.0 / b - 1.0 == 0.0 {
            return (T::cst(0.0), 0.0);
        }
        let ratio = match self.shape {
            Geometry::Plate => 1.0,
            Geometry::Cylinder(..) => r.inner / r.outer,
            Geometry::Sphere(_) => r.inner * r.inner / (r.outer * r.outer),
        };
        // the flux through the outer surface is spread over a larger area
        let spread = if self.shape != Geometry::Plate && r.outer == r.own {
            ratio
        } else {
            1.0
        };
        let factor = self.sigma / (1.0 / a + (1.0 / b - 1.0) * ratio) * spread;
        let v = t.val();
        (
            (t * t + other * other) * (t + other) * factor,
            (3.0 * v * v + other * (2.0 * v + other)) * factor,
        )
    }
}

fn p_surface() -> InputParameters {
    none()
        .def(
            "appended_property_name",
            Ty::Str,
            "",
            "Name appended to material properties to make them unique",
        )
        .opt(
            "gap_geometry_type",
            Ty::Enum("PLATE CYLINDER SPHERE"),
            "Gap calculation type.",
        )
        .opt(
            "cylinder_axis_point_1",
            Ty::Point,
            "Start point for line defining cylindrical axis",
        )
        .opt(
            "cylinder_axis_point_2",
            Ty::Point,
            "End point for line defining cylindrical axis",
        )
        .opt("sphere_origin", Ty::Point, "Origin for sphere geometry")
}
/// Parameters of `GapConductance` that `[ThermalContact]` has as well.
pub fn p_gap_action() -> InputParameters {
    p_surface()
        .def(
            "emissivity_primary",
            Ty::Real,
            1,
            "The emissivity of the primary surface",
        )
        .range(
            "emissivity_primary",
            "emissivity_primary>=0 & emissivity_primary<=1",
        )
        .def(
            "emissivity_secondary",
            Ty::Real,
            1,
            "The emissivity of the secondary surface",
        )
        .range(
            "emissivity_secondary",
            "emissivity_secondary>=0 & emissivity_secondary<=1",
        )
        .def(
            "min_gap",
            Ty::Real,
            1e-6,
            "A minimum gap (denominator) size",
        )
        .range("min_gap", "min_gap>0")
        .def("max_gap", Ty::Real, 1e6, "A maximum gap (denominator) size")
        .range("max_gap", "max_gap>=0")
        .def(
            "min_gap_order",
            Ty::Uint,
            0,
            "Order of the Taylor expansion below min_gap",
        )
        .range("min_gap_order", "min_gap_order<=1")
}
/// The parameters that say where the values beyond the gap come from.
fn p_beyond() -> InputParameters {
    p_search(ORDERS)
        .opt("gap_distance", Ty::Str, "Distance across the gap")
        .opt("gap_temp", Ty::Str, "Temperature on the other side of the gap")
        .def("quadrature", Ty::Bool, false, "Whether to search across the gap from every quadrature point. If true, gap_distance and gap_temp are ignored, and paired_boundary is required.")
        .opt("paired_boundary", Ty::Str, "The boundary to be penetrated")
}
fn p_conductance() -> InputParameters {
    p_gap_action()
        .plus(p_beyond())
        .req("variable", Ty::Str, "Temperature variable")
        .def("gap_conductivity", Ty::Real, 1, "The thermal conductivity of the gap material")
        .opt("gap_conductivity_function", Ty::Str, "Thermal conductivity of the gap material as a function.  Multiplied by gap_conductivity.")
        .opt("gap_conductivity_function_variable", Ty::Str, "Variable to be used in the gap_conductivity_function in place of time")
        .def("stefan_boltzmann", Ty::Real, 5.670374e-8, "The Stefan-Boltzmann constant")
}
fn beyond(b: &mut Build, t: Coupled) -> Result<Beyond> {
    if b.p.bool("quadrature")? {
        if !b.p.is_set("paired_boundary") {
            let text = format!("No 'paired_boundary' provided for {}", b.p.name);
            return Err(b.p.obj_err(text));
        }
        return Ok(Beyond::Points(b.gap("paired_boundary", t)?));
    }
    Ok(Beyond::Variables(
        b.coupled("gap_distance")?,
        b.coupled("gap_temp")?,
    ))
}
fn conductance(b: &mut Build) -> Result<Box<dyn MaterialObj>> {
    let name = format!("gap_conductance{}", b.p.str("appended_property_name")?);
    b.declare(&name, 1)?;
    b.declare(&(name + "_dT"), 1)?;
    b.declare("gap_conductivity", 1)?;
    if !b.p.bool("quadrature")? {
        for n in ["gap_distance", "gap_temp"] {
            if !b.p.is_set(n) {
                let text = "needed if not using quadrature point based gap heat";
                return Err(b.p.err(n, text));
            }
        }
    }
    let t = b.coupled("variable")?;
    let beyond = beyond(b, t)?;
    if b.env.refined {
        let text = "GapConductance does not work with uniform mesh refinement.";
        return Err(b.p.obj_err(text));
    }
    let law = if b.p.is_set("gap_conductivity_function") {
        let of = match b.p.is_set("gap_conductivity_function_variable") {
            true => Some(b.coupled("gap_conductivity_function_variable")?),
            false => None,
        };
        Some((b.function("gap_conductivity_function")?, of))
    } else {
        None
    };
    Ok(Box::new(Conductance {
        t,
        beyond,
        shape: geometry(b)?,
        k: b.p.real("gap_conductivity")?,
        law,
        sigma: b.p.real("stefan_boltzmann")?,
        emissivity: [
            b.p.real("emissivity_primary")?,
            b.p.real("emissivity_secondary")?,
        ],
        min: b.p.real("min_gap")?,
        linear_below: b.p.uint("min_gap_order")? == 1,
        max: b.p.real("max_gap")?,
    }))
}

/// `GapHeatTransfer`: (test, h (T - T_beyond)).
struct Transfer {
    u: Coupled,
    beyond: Beyond,
    h: Prop,
}
impl Weak for Transfer {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let Some(Seen(_, other, edge)) = self.beyond.at(q) else {
            return Flux::default();
        };
        Flux::source((q.val(self.u) - other) * q.prop(self.h) * edge)
    }
}
fn p_transfer() -> InputParameters {
    p_surface()
        .plus(p_beyond())
        // only the derivatives with respect to displacements use these
        .ignored(&["min_gap", "max_gap", "min_gap_order", "coord_type"])
        .unported(&["displacements"])
        .set_default("use_displaced_mesh", false)
}
fn transfer(b: &mut Build) -> Result<Box<dyn WeakObj>> {
    let u = b.variable()?;
    let quadrature = b.p.bool("quadrature")?;
    if !quadrature {
        for n in ["gap_distance", "gap_temp"] {
            if !b.p.is_set(n) {
                let text = format!("No '{n}' provided for {}", b.p.name);
                return Err(b.p.obj_err(text));
            }
        }
        b.gives_flux = true;
    }
    geometry(b)?;
    let name = format!("gap_conductance{}", b.p.str("appended_property_name")?);
    b.prop_named(&(name.clone() + "_dT"))?;
    Ok(Box::new(Transfer {
        u,
        beyond: beyond(b, u)?,
        h: b.prop_named(&name)?,
    }))
}

/// `GapPerfectConductance`: a penalty on the jump, (test, p (T - T_beyond)).
/// Upstream leaves out the test function, so that its penalty also acts on nodes away from the gap.
struct Perfect(Coupled, Coupled, f64);
impl Weak for Perfect {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source((q.val(self.0) - q.val(self.1)) * self.2)
    }
}
fn p_perfect() -> InputParameters {
    none()
        .req("gap_distance", Ty::Str, "Distance across the gap.")
        .req(
            "gap_temp",
            Ty::Str,
            "Temperature on the other side of the gap.",
        )
        .def(
            "penalty",
            Ty::Real,
            1e3,
            "Penalty value to be applied to the constraint.",
        )
}
fn perfect(b: &mut Build) -> Result<Box<dyn WeakObj>> {
    b.coupled("gap_distance")?;
    Ok(Box::new(Perfect(
        b.variable()?,
        b.coupled("gap_temp")?,
        b.p.real("penalty")?,
    )))
}

fn p_source() -> InputParameters {
    p_search("CONSTANT FIRST SECOND THIRD FOURTH")
        .opt("boundary", Ty::Str, "The primary boundary")
        .opt("secondary", Ty::Str, "The secondary boundary")
        .opt(
            "tangential_tolerance",
            Ty::Real,
            "Tangential distance to extend edges of contact surfaces",
        )
        .only(&[("drop_duplicate_points", "true")])
        // its points are quadrature points of the other surface, which exist
        .ignored(&["point_not_found_behavior"])
        .unported(&["normal_smoothing_distance", "normal_smoothing_method"])
}
fn source(b: &mut Build) -> Result<usize> {
    let of = b.variable()?;
    if !matches!(of, Coupled::Sol(_)) {
        return Err(Error::input("the source needs a solver variable").at(b.p.loc_of("variable")));
    }
    b.gap_from("secondary", "boundary", of)
}

pub(crate) const CLASSES: &[Class] = &[
    Class::new(
        "GapConductance",
        Base::Material,
        p_conductance,
        Builder::Material(conductance),
    ),
    Class::new(
        "GapHeatTransfer",
        Base::IntegratedBc,
        p_transfer,
        Builder::Weak(transfer),
    ),
    Class::new(
        "GapPerfectConductance",
        Base::IntegratedBc,
        p_perfect,
        Builder::Weak(perfect),
    ),
    Class::new(
        "GapHeatPointSourceMaster",
        Base::DiracKernel,
        p_source,
        Builder::GapSource(source),
    ),
];

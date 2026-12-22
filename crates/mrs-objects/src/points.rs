// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Sources concentrated at points, ported from `framework/src/dirackernels` and
//! `test/src/dirackernels`. The source term of each is minus the strength times the value of
//! the test function at the point.

use crate::build::{Base, Build, Builder, Class, Field};
use crate::functions::FunctionRef;
use crate::reporters::Input;
use crate::{Coupled, Ctx, Flux, Prop, Qp, Weak, WeakObj};
use mrs_ad::Scalar;
use mrs_core::Result;
use mrs_params::{InputParameters, Ty};

type Point = [f64; 3];

/// An object and the points at which it acts.
pub struct Points {
    pub obj: Box<dyn WeakObj>,
    pub at: Vec<Point>,
    pub moving: Option<Moving>,
}
/// Points and factors that are read again before each residual.
pub type Moving = Box<dyn Fn(&Ctx) -> Result<Vec<(Point, f64)>> + Send + Sync>;

/// Strength of a source.
enum Strength {
    Const(f64),
    /// A function of time, taken at the point as the input gives it.
    Function(FunctionRef, Point),
    Prop(Prop),
    Var(Coupled, f64),
}
impl Weak for Strength {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(-match self {
            Self::Const(v) => T::cst(*v),
            Self::Function(f, p) => T::cst(f.value(c, p)),
            Self::Prop(p) => q.prop(*p),
            Self::Var(v, f) => q.val(*v) * *f,
        })
    }
}

fn source(s: Strength, at: Vec<Point>) -> Result<Points> {
    let obj = Box::new(s);
    Ok(Points {
        obj,
        at,
        moving: None,
    })
}

/// A point given by one to three coordinates.
fn coordinates(b: &Build, param: &str) -> Result<Point> {
    let v = b.p.reals(param)?;
    if v.is_empty() {
        return Err(b.p.err(param, "a point needs at least one coordinate"));
    }
    Ok(std::array::from_fn(|k| v.get(k).copied().unwrap_or(0.0)))
}

const AT: &str = "The x,y,z coordinates of the point";

fn p_constant() -> InputParameters {
    InputParameters::new()
        .req("value", Ty::Real, "The value of the point source")
        .req("point", Ty::Reals, AT)
}
fn constant(b: &mut Build) -> Result<Points> {
    let at = vec![coordinates(b, "point")?];
    source(Strength::Const(b.p.real("value")?), at)
}

fn p_vector() -> InputParameters {
    InputParameters::new()
        .req("values", Ty::Point, "The value of the point source")
        .req("point", Ty::Reals, AT)
}
fn vector(b: &mut Build) -> Result<Points> {
    let at = vec![coordinates(b, "point")?];
    let v = b.p.point("values")?;
    source(Strength::Const(v.get(b.comp).copied().unwrap_or(0.0)), at)
}

fn p_function() -> InputParameters {
    InputParameters::new()
        .req(
            "function",
            Ty::Str,
            "The function to use for controlling the specified dirac source.",
        )
        .req("point", Ty::Point, AT)
}
fn function(b: &mut Build) -> Result<Points> {
    let p = b.p.point("point")?;
    source(Strength::Function(b.function("function")?, p), vec![p])
}

fn p_material() -> InputParameters {
    InputParameters::new()
        .req("point", Ty::Point, AT)
        .def(
            "material_prop",
            Ty::Str,
            "matp",
            "the name of the material property for the coefficient",
        )
        .def(
            "prop_state",
            Ty::Enum("current old older"),
            "current",
            "Declares which property state we should retrieve",
        )
}
fn material(b: &mut Build) -> Result<Points> {
    let state = match &*b.p.option("prop_state")? {
        "OLD" => 1,
        "OLDER" => 2,
        _ => 0,
    };
    if state > 0 {
        return Err(b.p.obj_err(format_args!(
            "Stateful material properties not allowed for this object. State {state} property for \"{}\" was requested.",
            b.p.str("material_prop")?
        )));
    }
    let at = vec![b.p.point("point")?];
    source(Strength::Prop(b.prop("material_prop")?), at)
}

fn p_material_points() -> InputParameters {
    InputParameters::new().req("points", Ty::Reals, "The x,y,z coordinates of the points")
}
fn material_points(b: &mut Build) -> Result<Points> {
    let v = b.p.reals("points")?;
    let (at, rest) = v.as_chunks::<3>();
    if !rest.is_empty() {
        return Err(b.p.err("points", "three coordinates are needed per point"));
    }
    source(Strength::Prop(b.prop_named("matp")?), at.to_vec())
}

fn p_nonlinear() -> InputParameters {
    InputParameters::new()
        .req(
            "coupled_var",
            Ty::Str,
            "The variable whose value is coupled into the source term.",
        )
        .req("scale_factor", Ty::Real, "Strength of the source term")
        .req("point", Ty::Point, AT)
}
fn nonlinear(b: &mut Build) -> Result<Points> {
    let s = Strength::Var(b.coupled("coupled_var")?, b.p.real("scale_factor")?);
    source(s, vec![b.p.point("point")?])
}

fn p_reporting() -> InputParameters {
    InputParameters::new()
        .req("point", Ty::Reals, AT)
        .req(
            "shared",
            Ty::Strs,
            "Constant auxilary variable for storing the total flux",
        )
        .def(
            "factor",
            Ty::Real,
            1,
            "The multiplier for the shared source value",
        )
}
fn reporting(b: &mut Build) -> Result<Points> {
    let at = vec![coordinates(b, "point")?];
    let s = crate::scalars::first(b, "shared")?;
    source(Strength::Var(s, b.p.real("factor")?), at)
}

/// Four points of the unit square, whose strengths are their numbers.
struct Numbered([Point; 4]);
impl Weak for Numbered {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let near = |p: &Point| (0..3).map(|k| (p[k] - q.p[k]).abs()).sum::<f64>();
        let mut best = 0;
        for k in 1..4 {
            if near(&self.0[k]) < near(&self.0[best]) {
                best = k;
            }
        }
        Flux::source(T::cst(-(best as f64)))
    }
}
fn numbered(_: &mut Build) -> Result<Points> {
    let (a, b) = (0.25 + 1e-3, 0.75 + 1e-3);
    let at = [[a, a, 0.0], [b, a, 0.0], [b, b, 0.0], [a, b, 0.0]];
    Ok(Points {
        obj: Box::new(Numbered(at)),
        at: at.to_vec(),
        moving: None,
    })
}

fn p_reporter() -> InputParameters {
    InputParameters::new()
        .req("value_name", Ty::Str, "reporter value name.  This uses the reporter syntax <reporter>/<name>.")
        .opt("x_coord_name", Ty::Str, "reporter x-coordinate name.  This uses the reporter syntax <reporter>/<name>.")
        .opt("y_coord_name", Ty::Str, "reporter y-coordinate name.  This uses the reporter syntax <reporter>/<name>.")
        .opt("z_coord_name", Ty::Str, "reporter z-coordinate name.  This uses the reporter syntax <reporter>/<name>.")
        .opt("point_name", Ty::Str, "reporter point name.  This uses the reporter syntax <reporter>/<name>.")
        .opt("weight_name", Ty::Str, "Name of vector-postprocessor or reporter vector containing weights to scale value, default is assumed to be all 1s.")
}
/// `ReporterPointSource`.
fn reporter(b: &mut Build) -> Result<Points> {
    const AXES: [&str; 3] = ["x_coord_name", "y_coord_name", "z_coord_name"];
    if b.p.is_set("point_name") == AXES.iter().all(|a| b.p.is_set(a)) {
        return Err(b
            .p
            .obj_err("Either supply x,y, and z reporters or a point reporter."));
    }
    let mut given = |name| match b.p.is_set(name) {
        true => Input::new(b, name, &b.p.str(name)?).map(Some),
        false => Ok(None),
    };
    let axes = [given(AXES[0])?, given(AXES[1])?, given(AXES[2])?];
    let (points, weights) = (given("point_name")?, given("weight_name")?);
    let values = Input::new(b, "value_name", &b.p.str("value_name")?)?;
    let p = b.p.clone();
    let moving = move |c: &Ctx| {
        let v = values.vector(c)?;
        let n = v.len();
        if n == 0 {
            return Err(p.err("value_name", "Value vector must not be empty."));
        }
        let same = |name: &str, m: usize| {
            (m == n).then_some(()).ok_or_else(|| p.err(name, format_args!("Number of {name} entries ({m}) does not match number of entries read for value_name ({n}).")))
        };
        let read = |of: &Option<Input>, name: &str, or: f64| {
            let v = match of {
                Some(r) => r.vector(c)?,
                None => vec![or; n],
            };
            same(name, v.len()).map(|()| v)
        };
        let x = [
            read(&axes[0], AXES[0], 0.0)?,
            read(&axes[1], AXES[1], 0.0)?,
            read(&axes[2], AXES[2], 0.0)?,
        ];
        let w = read(&weights, "weight_name", 1.0)?;
        let at = match &points {
            Some(r) => r.points(c)?,
            None => (0..n).map(|i| [x[0][i], x[1][i], x[2][i]]).collect(),
        };
        same("point_name", at.len())?;
        Ok((at.into_iter().zip(v.iter().zip(&w)))
            .map(|(x, (v, w))| (x, v * w))
            .collect())
    };
    Ok(Points {
        obj: Box::new(Strength::Const(1.0)),
        at: Vec::new(),
        moving: Some(Box::new(moving)),
    })
}

const fn dirac(
    name: &'static str,
    params: fn() -> InputParameters,
    make: fn(&mut Build) -> Result<Points>,
) -> Class {
    Class::new(name, Base::DiracKernel, params, Builder::Points(make))
}

pub(crate) const CLASSES: &[Class] = &[
    dirac("ConstantPointSource", p_constant, constant),
    dirac("VectorConstantPointSource", p_vector, vector).on(Field::Vector),
    dirac("FunctionDiracSource", p_function, function),
    dirac("MaterialPointSource", p_material, material),
    dirac(
        "MaterialMultiPointSource",
        p_material_points,
        material_points,
    ),
    dirac("NonlinearSource", p_nonlinear, nonlinear),
    dirac("ReportingConstantSource", p_reporting, reporting),
    dirac("ReporterPointSource", p_reporter, reporter),
    dirac("CachingPointSource", InputParameters::new, numbered),
];

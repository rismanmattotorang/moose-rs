// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Indicators estimate the error of every element, and markers decide from it or from other
//! things which elements are split or merged. Both are constant on every element and are stored
//! as auxiliary variables with their names.

use crate::build::{Base, Build, Builder, Class};
use crate::reporters::Input;
use crate::{Coupled, Ctx, Qp};
use mrs_core::Result;
use mrs_mesh::Point;
use mrs_params::{InputParameters, Ty};

/// `Marker::MarkerValue`
pub const DONT_MARK: f64 = -1.0;
pub const COARSEN: f64 = 0.0;
pub const DO_NOTHING: f64 = 1.0;
pub const REFINE: f64 = 2.0;

type Points = Box<dyn Fn(&Ctx) -> Result<Vec<Point>> + Send + Sync>;
type AtPoint = Box<dyn Fn(&Ctx, &Qp<f64>) -> f64 + Send + Sync>;

pub enum Indicator {
    /// Integral over the sides between elements, of a quantity of the two points there.
    Sides {
        of: Box<dyn Fn(&Qp<f64>, &Qp<f64>) -> f64 + Send + Sync>,
        /// Divide by the number of neighbours.
        scale: bool,
        /// Only between elements that both belong to the blocks of the indicator.
        within: bool,
    },
    /// Integral over the element.
    Integral(AtPoint),
    /// Least value at the points of the element.
    Least(AtPoint),
}

pub enum Marker {
    /// By number and mean of the vertices of an element.
    Element(Box<dyn Fn(&Ctx, usize, &Point) -> f64 + Send + Sync>),
    /// The largest value at the points of the element.
    Points(AtPoint),
    /// Bounds for the error: below the first it is coarsened, above the second refined.
    Tolerance { error: Coupled, bounds: [f64; 2] },
    /// The same as parts of the range of the errors, which may be that of the whole run.
    Fraction {
        error: Coupled,
        parts: [f64; 2],
        clear: bool,
    },
    /// The largest of others.
    Largest(Vec<Coupled>),
    /// Another one, which may not coarsen these elements.
    Preserve { of: Coupled, elements: Vec<bool> },
    /// Whether the element contains some of these points: value inside, value elsewhere.
    Around(Points, [f64; 2]),
}

impl Marker {
    /// The auxiliary variables of the markers and indicators that it reads.
    pub fn reads(&self) -> Vec<Coupled> {
        match self {
            Self::Tolerance { error, .. } | Self::Fraction { error, .. } => vec![*error],
            Self::Largest(of) => of.clone(),
            Self::Preserve { of, .. } => vec![*of],
            Self::Element(_) | Self::Points(_) | Self::Around(..) => Vec::new(),
        }
    }
    /// Points given by reporters (`ReporterPointMarker::markerSetup`).
    pub fn points(&self, c: &Ctx) -> Result<Vec<Point>> {
        match self {
            Self::Around(points, _) => points(c),
            _ => Ok(Vec::new()),
        }
    }
}

const STATES: Ty = Ty::Enum("DONT_MARK COARSEN DO_NOTHING REFINE");
fn state(b: &Build, name: &str) -> Result<f64> {
    Ok(match &*b.p.option(name)? {
        "COARSEN" => COARSEN,
        "DO_NOTHING" => DO_NOTHING,
        "REFINE" => REFINE,
        _ => DONT_MARK,
    })
}

// ---- indicators ----------------------------------------------------------------------------------

fn sides() -> InputParameters {
    InputParameters::new()
        .req("variable", Ty::Str, "The name of the variable that this side indicator applies to")
        .def("scale_by_flux_faces", Ty::Bool, false, "Whether or not to scale the error values by the number of flux faces.  This attempts to not penalize elements on boundaries for having less neighbors.")
}
fn jump(
    b: &mut Build,
    of: impl Fn(&Qp<f64>, &Qp<f64>) -> f64 + Send + Sync + 'static,
) -> Result<Indicator> {
    if b.p.bool("use_displaced_mesh")? {
        return Err(b.p.err("use_displaced_mesh", "Internal side indicators do not support using the displaced mesh at this time. They can be used on the undisplaced mesh in a Problem with displaced mesh"));
    }
    Ok(Indicator::Sides {
        within: b.p.class == "GradientJumpIndicator",
        of: Box::new(of),
        scale: b.p.bool("scale_by_flux_faces")?,
    })
}
/// `GradientJumpIndicator`
fn gradient_jump(b: &mut Build) -> Result<Indicator> {
    let u = b.coupled("variable")?;
    jump(b, move |q, r| {
        let (a, b) = (q.grad(u), r.grad(u));
        let jump: f64 = (0..3).map(|k| (a[k] - b[k]) * q.normal[k]).sum();
        jump * jump
    })
}
/// `ValueJumpIndicator`, `VectorValueJumpIndicator`
fn value_jump(b: &mut Build) -> Result<Indicator> {
    let u = b.coupled("variable")?;
    jump(b, move |q, r| (q.val(u) - r.val(u)).powi(2))
}
fn vector_jump(b: &mut Build) -> Result<Indicator> {
    let u = b.components("variable")?;
    jump(b, move |q, r| {
        let across = u
            .iter()
            .zip(&q.normal)
            .map(|(u, n)| n * (q.val(*u) - r.val(*u)));
        across.sum::<f64>().powi(2)
    })
}
/// `AnalyticalIndicator`
fn analytical(b: &mut Build) -> Result<Indicator> {
    let (u, f) = (b.coupled("variable")?, b.function("function")?);
    Ok(Indicator::Integral(Box::new(move |c, q| {
        (q.val(u) - f.value(c, &q.p)).powi(2)
    })))
}
/// `MaterialTestIndicator`
fn property(b: &mut Build) -> Result<Indicator> {
    let p = b.prop("property")?;
    Ok(Indicator::Least(Box::new(move |_, q| q.prop(p))))
}

// ---- markers -------------------------------------------------------------------------------------

/// The indicator or marker of this name.
fn field(b: &Build, param: &str, name: &str) -> Result<Coupled> {
    let at = b.env.aux.iter().position(|a| a == name);
    at.map(Coupled::Aux).ok_or_else(|| {
        b.p.err(
            param,
            format_args!("Unknown variable: Unable to locate '{name}'"),
        )
    })
}
fn mark(mut p: InputParameters, names: &[(&'static str, &'static str)]) -> InputParameters {
    for (n, doc) in names {
        p = p.req(n, STATES, doc);
    }
    p
}
fn place(of: impl Fn(&Ctx, usize, &Point) -> f64 + Send + Sync + 'static) -> Result<Marker> {
    Ok(Marker::Element(Box::new(of)))
}
fn far(a: &Point, b: &Point) -> f64 {
    let s: f64 = (0..3).map(|k| (a[k] - b[k]).powi(2)).sum();
    s.sqrt()
}
fn uniform(b: &mut Build) -> Result<Marker> {
    let mark = state(b, "mark")?;
    place(move |_, _, _| mark)
}
fn boxed(b: &mut Build) -> Result<Marker> {
    let [lo, hi] = [b.p.point("bottom_left")?, b.p.point("top_right")?];
    let [inside, outside] = [state(b, "inside")?, state(b, "outside")?];
    if (0..3).any(|k| lo[k] > hi[k]) {
        return Err(b.p.obj_err(format_args!(
            "min > max: bounding box corners are not ordered: ({}, {}, {}) and ({}, {}, {})",
            lo[0], lo[1], lo[2], hi[0], hi[1], hi[2]
        )));
    }
    place(
        move |_, _, x| match (0..3).all(|k| x[k] >= lo[k] && x[k] <= hi[k]) {
            true => inside,
            false => outside,
        },
    )
}
/// `OrientedBoxMarker`
fn oriented(b: &mut Build) -> Result<Marker> {
    let center = b.p.point("center")?;
    let half = [b.p.real("width")?, b.p.real("length")?, b.p.real("height")?].map(|x| 0.5 * x);
    let unit = |name: &str| -> Result<Point> {
        let v = b.p.point(name)?;
        let len = far(&v, &[0.0; 3]);
        if len == 0.0 {
            let text = format!("Length of {name} vector is zero in {}", b.p.name);
            return Err(b.p.obj_err(text));
        }
        Ok(v.map(|x| x / len))
    };
    let (w, l) = (unit("width_direction")?, unit("length_direction")?);
    if (0..3).map(|k| w[k] * l[k]).sum::<f64>() > 1e-10 {
        return Err(b.p.obj_err(format_args!(
            "width_direction and length_direction are not perpendicular in {}",
            b.p.name
        )));
    }
    let h = [
        w[1] * l[2] - w[2] * l[1],
        w[2] * l[0] - w[0] * l[2],
        w[0] * l[1] - w[1] * l[0],
    ];
    let [inside, outside] = [state(b, "inside")?, state(b, "outside")?];
    place(move |_, _, x| {
        let along = |d: &Point| (0..3).map(|k| d[k] * (x[k] - center[k])).sum::<f64>();
        let within = [w, l, h].iter().zip(half).all(|(d, h)| along(d).abs() <= h);
        if within { inside } else { outside }
    })
}
/// `CircleMarker`, `TwoCircleMarker`
fn circles(b: &mut Build) -> Result<Marker> {
    let [inside, outside] = [state(b, "inside")?, state(b, "outside")?];
    let (first, second) = match b.p.declares("point1") {
        true => (
            (b.p.point("point1")?, b.p.real("radius1")?),
            Some((
                b.p.point("point2")?,
                b.p.real("radius2")?,
                b.p.real("shut_off_time")?,
            )),
        ),
        false => ((b.p.point("point")?, b.p.real("radius")?), None),
    };
    place(move |c, _, x| {
        let two = second.is_some_and(|(p, r, end)| far(x, &p) < r && c.t < end);
        if far(x, &first.0) < first.1 || two {
            inside
        } else {
            outside
        }
    })
}
/// The elements with sides on some boundaries.
fn elements(b: &Build, param: &str, names: &[String]) -> Result<Vec<usize>> {
    let Some(mesh) = &b.env.mesh else {
        return Err(b.p.obj_err("there is no mesh"));
    };
    let mut out = Vec::new();
    for n in names {
        let id = mesh.boundary_id(n).ok_or_else(|| {
            b.p.err(
                param,
                format_args!("The boundary '{n}' does not exist in the mesh"),
            )
        })?;
        let set = mesh.side_sets.get(&id).into_iter().flatten();
        out.extend(set.map(|s| s.0 as usize));
    }
    Ok(out)
}
fn beside(b: &mut Build) -> Result<Marker> {
    let (mark, distance) = (state(b, "mark")?, b.p.real("distance")?);
    let near = elements(b, "next_to", &b.p.strs("next_to"))?;
    let middles: Vec<Point> = match &b.env.mesh {
        Some(m) if distance != 0.0 => near.iter().map(|&e| middle(m, e)).collect(),
        _ => Vec::new(),
    };
    let on: std::collections::HashSet<usize> = near.into_iter().collect();
    place(move |_, e, x| {
        let hit = on.contains(&e) || middles.iter().any(|m| far(x, m) < distance);
        if hit { mark } else { DONT_MARK }
    })
}
/// Mean of the vertices of an element.
pub fn middle(mesh: &mrs_mesh::Mesh, e: usize) -> Point {
    let n = mesh.types[e].n_vertices();
    let sum = (mesh.elem(e)[..n].iter()).fold([0.0; 3], |s: Point, &i| {
        std::array::from_fn(|k| s[k] + mesh.nodes[i as usize][k])
    });
    sum.map(|x| x / n as f64)
}
fn preserve(b: &mut Build) -> Result<Marker> {
    let of = field(b, "marker", &b.p.str("marker")?)?;
    let name = b.p.str("preserved_boundary")?;
    let mut keep = vec![false; b.env.mesh.as_ref().map_or(0, |m| m.n_elems())];
    for e in elements(b, "preserved_boundary", &[name])? {
        keep[e] = true;
    }
    Ok(Marker::Preserve { of, elements: keep })
}
fn combo(b: &mut Build) -> Result<Marker> {
    let names = b.p.strs("markers");
    let of = names.iter().map(|n| field(b, "markers", n));
    Ok(Marker::Largest(of.collect::<Result<_>>()?))
}
fn indicator() -> InputParameters {
    InputParameters::new().req(
        "indicator",
        Ty::Str,
        "The name of the Indicator that this Marker uses.",
    )
}
fn fraction(b: &mut Build) -> Result<Marker> {
    Ok(Marker::Fraction {
        error: field(b, "indicator", &b.p.str("indicator")?)?,
        parts: [b.p.real("coarsen")?, b.p.real("refine")?],
        clear: b.p.bool("clear_extremes")?,
    })
}
fn tolerance(b: &mut Build) -> Result<Marker> {
    Ok(Marker::Tolerance {
        error: field(b, "indicator", &b.p.str("indicator")?)?,
        bounds: [b.p.real("coarsen")?, b.p.real("refine")?],
    })
}
fn at_points() -> InputParameters {
    InputParameters::new()
        .def("third_state", STATES, "DONT_MARK", "The Marker state to apply to values falling in-between the coarsen and refine thresholds.")
        .def("invert", Ty::Bool, false, "If this is true then values _below_ 'refine' will be refined and _above_ 'coarsen' will be coarsened.")
        .req("variable", Ty::Str, "The values of this variable will be compared to 'refine' and 'coarsen' to see what should be done with the element")
        .ignored(&["prop_getter_suffix", "use_interpolated_state"])
}
fn range(b: &mut Build) -> Result<Marker> {
    let u = b.coupled("variable")?;
    let [lo, hi, buffer] = [
        b.p.real("lower_bound")?,
        b.p.real("upper_bound")?,
        b.p.real("buffer_size")?,
    ];
    if hi < lo {
        return Err(b
            .p
            .obj_err("Invalid bounds specified (upper_bound < lower_bound)"));
    }
    if buffer < 0.0 {
        return Err(b
            .p
            .obj_err(format_args!("Buffer size must be non-negative: {buffer}")));
    }
    let third = state(b, "third_state")?;
    let [inside, outside] = match b.p.bool("invert")? {
        true => [COARSEN, REFINE],
        false => [REFINE, COARSEN],
    };
    Ok(Marker::Points(Box::new(move |_, q| {
        let u = q.val(u);
        if u >= lo && u <= hi {
            inside
        } else if u >= lo - buffer && u <= hi + buffer {
            third
        } else {
            outside
        }
    })))
}
fn threshold(b: &mut Build) -> Result<Marker> {
    let u = b.coupled("variable")?;
    let given = |n: &str| match b.p.is_set(n) {
        true => b.p.real(n).map(Some),
        false => Ok(None),
    };
    let (coarsen, refine) = (given("coarsen")?, given("refine")?);
    let (invert, third) = (b.p.bool("invert")?, state(b, "third_state")?);
    if let (Some(c), Some(r)) = (coarsen, refine)
        && ((r > c && invert) || (r < c && !invert))
    {
        return Err(b
            .p
            .obj_err("Invalid combination of refine, coarsen, and invert values specified"));
    }
    let sign = if invert { -1.0 } else { 1.0 };
    Ok(Marker::Points(Box::new(move |_, q| {
        let u = sign * q.val(u);
        if refine.is_some_and(|r| u > sign * r) {
            REFINE
        } else if coarsen.is_some_and(|c| u < sign * c) {
            COARSEN
        } else {
            third
        }
    })))
}
fn around(b: &mut Build) -> Result<Marker> {
    let mut axis = |n: &str| Input::new(b, n, &b.p.str(n)?);
    let axes = [
        axis("x_coord_name")?,
        axis("y_coord_name")?,
        axis("z_coord_name")?,
    ];
    let points = move |c: &Ctx| {
        let [x, y, z] = [axes[0].vector(c)?, axes[1].vector(c)?, axes[2].vector(c)?];
        if x.len() != y.len() || x.len() != z.len() {
            return Err(mrs_core::Error::input(format!(
                "The coordinate vectors are a different size.  \n   x_coord size = {};  y_coord size = {};  z_coord size = {}",
                x.len(),
                y.len(),
                z.len()
            )));
        }
        Ok((0..x.len()).map(|i| [x[i], y[i], z[i]]).collect())
    };
    Ok(Marker::Around(
        Box::new(points),
        [state(b, "inside")?, state(b, "empty")?],
    ))
}

const fn m(
    name: &'static str,
    params: fn() -> InputParameters,
    make: fn(&mut Build) -> Result<Marker>,
) -> Class {
    Class::new(name, Base::Marker, params, Builder::Marker(make))
}
const fn i(
    name: &'static str,
    params: fn() -> InputParameters,
    make: fn(&mut Build) -> Result<Indicator>,
) -> Class {
    Class::new(name, Base::Indicator, params, Builder::Indicator(make))
}

const INSIDE: (&str, &str) = ("inside", "How to mark elements inside the box.");
const OUTSIDE: (&str, &str) = ("outside", "How to mark elements outside the box.");

pub const CLASSES: &[Class] = &[
    i(
        "GradientJumpIndicator",
        || sides().only(&[("variable_is_FV", "false")]),
        gradient_jump,
    ),
    i("ValueJumpIndicator", sides, value_jump),
    i("VectorValueJumpIndicator", sides, vector_jump),
    i(
        "AnalyticalIndicator",
        || {
            InputParameters::new()
                .req(
                    "variable",
                    Ty::Str,
                    "The name of the variable that this side indicator applies to",
                )
                .req(
                    "function",
                    Ty::Str,
                    "The analytic solution to compare against",
                )
        },
        analytical,
    ),
    i(
        "MaterialTestIndicator",
        || {
            InputParameters::new().opt(
                "property",
                Ty::Str,
                "The name of the material property to use for an indicator.",
            )
        },
        property,
    ),
    m(
        "UniformMarker",
        || mark(InputParameters::new(), &[("mark", "How to mark elements.")]),
        uniform,
    ),
    m(
        "BoxMarker",
        || {
            let p = InputParameters::new()
                .req(
                    "bottom_left",
                    Ty::Point,
                    "The bottom left point (in x,y,z with spaces in-between).",
                )
                .req(
                    "top_right",
                    Ty::Point,
                    "The bottom left point (in x,y,z with spaces in-between).",
                );
            mark(p, &[INSIDE, OUTSIDE])
        },
        boxed,
    ),
    m(
        "OrientedBoxMarker",
        || {
            let p = InputParameters::new()
                .req("center", Ty::Point, "The center (many people spell this 'center') of the box.")
                .req("width", Ty::Real, "The width of the box")
                .req("length", Ty::Real, "The length of the box")
                .req("height", Ty::Real, "The height of the box")
                .req("width_direction", Ty::Point, "The direction along which the width is oriented.")
                .req("length_direction", Ty::Point, "The direction along which the length is oriented (must be perpendicular to width_direction).");
            mark(p, &[INSIDE, OUTSIDE])
        },
        oriented,
    ),
    m(
        "CircleMarker",
        || {
            let p = InputParameters::new()
                .req("point", Ty::Point, "The center of the circle.")
                .req(
                    "radius",
                    Ty::Real,
                    "Distance from the center of the circle to mark elements",
                );
            mark(p, &[INSIDE, OUTSIDE])
        },
        circles,
    ),
    m(
        "TwoCircleMarker",
        || {
            let p = InputParameters::new()
                .req("point1", Ty::Point, "The center of the first circle.")
                .req(
                    "radius1",
                    Ty::Real,
                    "Distance from the center of the first circle to mark elements.",
                )
                .req("point2", Ty::Point, "The center of the second circle.")
                .req(
                    "radius2",
                    Ty::Real,
                    "Distance from the center of the second circle to mark elements.",
                )
                .def(
                    "shut_off_time",
                    Ty::Real,
                    f64::MAX,
                    "Time at which the second circle becomes inactive.",
                );
            mark(p, &[INSIDE, OUTSIDE])
        },
        circles,
    ),
    m(
        "BoundaryMarker",
        || {
            let p = InputParameters::new()
                .req("next_to", Ty::Strs, "Boundaries to refine elements along")
                .def(
                    "distance",
                    Ty::Real,
                    0.0,
                    "Distance from the boundary to refine within",
                );
            mark(
                p,
                &[("mark", "How to mark elements adjacent to the boundary.")],
            )
        },
        beside,
    ),
    m(
        "BoundaryPreservedMarker",
        || {
            InputParameters::new()
                .req("preserved_boundary", Ty::Str, "The name of the boundary to be preserved. Will try to preserve the boundary during AMR")
                .req("marker", Ty::Str, "The marker name to decide whether to carsen or refine elements.")
        },
        preserve,
    ),
    m(
        "ComboMarker",
        || {
            InputParameters::new().req(
                "markers",
                Ty::Strs,
                "A list of marker names to combine into a single marker.",
            )
        },
        combo,
    ),
    m(
        "ErrorFractionMarker",
        || {
            indicator()
                .def("coarsen", Ty::Real, 0.0, "Elements within this percentage of the min error will be coarsened.  Must be between 0 and 1!")
                .range("coarsen", "coarsen>=0 & coarsen<=1")
                .def("refine", Ty::Real, 0.0, "Elements within this percentage of the max error will be refined.  Must be between 0 and 1!")
                .range("refine", "refine>=0 & refine<=1")
                .def("clear_extremes", Ty::Bool, true, "Whether or not to clear the extremes during each error calculation.  Changing this to `false` will result in the global extremes ever encountered during the run to be used as the min and max error.")
        },
        fraction,
    ),
    m(
        "ErrorToleranceMarker",
        || {
            indicator()
                .def(
                    "coarsen",
                    Ty::Real,
                    0.0,
                    "Elements with error less than this will be coarsened.",
                )
                .def(
                    "refine",
                    Ty::Real,
                    f64::MAX,
                    "Elements with error more than this will be refined.",
                )
        },
        tolerance,
    ),
    m(
        "ValueRangeMarker",
        || {
            at_points()
                .req("lower_bound", Ty::Real, "The lower bound value for the range.")
                .req("upper_bound", Ty::Real, "The upper bound value for the range.")
                .def("buffer_size", Ty::Real, 0.0, "A buffer zone value added to both ends of the range where a third_state marker can be returned.")
        },
        range,
    ),
    m(
        "ValueThresholdMarker",
        || {
            at_points()
                .opt("coarsen", Ty::Real, "The threshold value for coarsening.  Elements with variable values beyond this will be marked for coarsening.")
                .opt("refine", Ty::Real, "The threshold value for refinement.  Elements with variable values beyond this will be marked for refinement.")
        },
        threshold,
    ),
    m("QPointMarker", at_points, |_| {
        Ok(Marker::Points(Box::new(|_, q| {
            if q.p[0] > 0.5 { REFINE } else { DONT_MARK }
        })))
    }),
    m(
        "ReporterPointMarker",
        || {
            let p = InputParameters::new()
                .req("x_coord_name", Ty::Str, "reporter x-coordinate name")
                .req("y_coord_name", Ty::Str, "reporter y-coordinate name")
                .req("z_coord_name", Ty::Str, "reporter z-coordinate name");
            mark(
                p,
                &[
                    ("inside", "How to mark elements containing a point"),
                    ("empty", "How to mark elements not containing a point"),
                ],
            )
        },
        around,
    ),
];

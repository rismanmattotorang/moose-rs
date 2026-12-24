// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.
//! User objects that sum over layers and around points, ported from `framework/src/userobjects`
//! (`LayeredBase`, `LayeredIntegralBase`, `LayeredAverageBase`, `NearestPointBase`), and
//! `Terminator`.

use crate::build::{Base, Build, Builder, Class};
use crate::postprocessors::{MaterialValue, NormalFlux, Postprocessor, Sampler, Value};
use crate::user::{Held, Spatial, Stop, World, user};
use crate::{PpRef, Qp};
use mrs_core::{Error, Result};
use mrs_expr::Expr;
use mrs_mesh::Point;
use mrs_params::{InputParameters, Ty};
use std::sync::Arc;

type R = Result<Postprocessor>;

pub(crate) fn none() -> InputParameters {
    InputParameters::new()
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Sample {
    Direct,
    Interpolate,
    Average(usize),
}

/// Position of the layers and what they hold.
#[derive(Clone, Debug)]
struct Layers {
    axis: usize,
    /// Bounds, one more than layers.
    bounds: Vec<f64>,
    /// The layers have equal width.
    uniform: bool,
    sample: Sample,
    value: Vec<Option<f64>>,
}
impl Layers {
    fn n(&self) -> usize {
        self.value.len()
    }
    fn of(&self, p: &Point) -> usize {
        let x = p[self.axis];
        let (lo, hi) = (self.bounds[0], self.bounds[self.n()]);
        if x < lo {
            return 0;
        }
        let k = if self.uniform {
            (((x - lo) / (hi - lo)) * self.n() as f64).floor() as usize
        } else {
            self.bounds.partition_point(|&b| b <= x).saturating_sub(1)
        };
        k.min(self.n() - 1)
    }
    fn centers(&self) -> Vec<Point> {
        let width = (self.bounds[self.n()] - self.bounds[0]) / self.n() as f64;
        (0..self.n())
            .map(|i| {
                let mut p = [0.0; 3];
                p[self.axis] = if self.uniform {
                    // measured from the lower bound, as upstream
                    (i as f64 + 0.5) * width
                } else {
                    0.5 * (self.bounds[i + 1] + self.bounds[i])
                };
                p
            })
            .collect()
    }
    /// Running sums, or another combination, from one end.
    fn accumulate(&mut self, positive: bool, start: f64, f: impl Fn(f64, f64) -> f64) {
        let mut v = start;
        let n = self.n();
        for k in 0..n {
            let i = if positive { k } else { n - 1 - k };
            v = f(v, self.value[i].unwrap_or(0.0));
            self.value[i] = Some(v);
        }
    }
}
impl Spatial for Layers {
    fn at(&self, p: &Point) -> f64 {
        let k = self.of(p);
        let above = (k..self.n()).find(|&i| self.value[i].is_some());
        let below = (0..k).rev().find(|&i| self.value[i].is_some());
        let v = |i: usize| self.value[i].unwrap_or(0.0);
        match (self.sample, above, below) {
            (_, None, None) => 0.0,
            (Sample::Direct | Sample::Interpolate, None, Some(b)) => v(b),
            (Sample::Direct, Some(a), Some(b)) if a != k => (v(a) + v(b)) / 2.0,
            (Sample::Direct, Some(a), _) => v(a),
            (Sample::Interpolate, Some(a), b) => {
                let width = (self.bounds[self.n()] - self.bounds[0]) / self.n() as f64;
                let (x, low) = match b {
                    Some(b) => (self.bounds[0] + (b + 1) as f64 * width, v(b)),
                    None => (self.bounds[0], 0.0),
                };
                low + (v(a) - low) * (p[self.axis] - x) / width
            }
            (Sample::Average(r), a, b) => {
                let up = a.map_or(0..0, |a| a..(a + r).min(self.n()));
                let down = b.map_or(0..0, |b| (b + 1).saturating_sub(r)..b + 1);
                let all: Vec<f64> = up.chain(down).filter_map(|i| self.value[i]).collect();
                all.iter().sum::<f64>() / all.len() as f64
            }
        }
    }
    fn points(&self) -> Vec<Point> {
        self.centers()
    }
}

/// The layers as declared; the bounds may depend on the mesh.
struct Plan {
    axis: usize,
    n: usize,
    bounds: Option<Vec<f64>>,
    range: Option<(f64, f64)>,
    /// Blocks whose extent bounds the layers.
    blocks: Vec<String>,
    sample: Sample,
    /// Sums from the lower or the upper end.
    cumulative: Option<bool>,
}
impl Plan {
    fn layers(&self, w: &dyn World) -> Result<Layers> {
        let (uniform, bounds) = match (&self.bounds, self.range) {
            (Some(b), None) => (false, b.clone()),
            (given, range) => {
                let (lo, hi) = match range {
                    Some(r) => r,
                    None => extent(w, &self.blocks, self.axis)?,
                };
                match given {
                    // `direction_min` and `_max` only move the outer bounds
                    Some(b) => (false, b.clone()),
                    None => {
                        let h = (hi - lo) / self.n as f64;
                        let mut b: Vec<f64> = (0..self.n).map(|i| lo + i as f64 * h).collect();
                        b.push(hi);
                        (true, b)
                    }
                }
            }
        };
        Ok(Layers {
            axis: self.axis,
            value: vec![None; bounds.len() - 1],
            bounds,
            uniform,
            sample: self.sample,
        })
    }
}

fn extent(w: &dyn World, blocks: &[String], axis: usize) -> Result<(f64, f64)> {
    let mesh = w.mesh();
    let ids = mesh.resolve_blocks(blocks)?;
    let mut r = (f64::INFINITY, f64::NEG_INFINITY);
    if blocks.is_empty() {
        for e in 0..mesh.n_elems() {
            let [a, b] = mrs_fe::loose_box(mesh, e);
            r = (r.0.min(a[axis]), r.1.max(b[axis]));
        }
        return Ok(r);
    }
    for e in (0..mesh.n_elems()).filter(|&e| ids.contains(&mesh.subdomain[e])) {
        for &n in mesh.elem(e) {
            let x = mesh.nodes[n as usize][axis];
            r = (r.0.min(x), r.1.max(x));
        }
    }
    Ok(r)
}

pub(crate) fn p_layers() -> InputParameters {
    none()
        .req("direction", Ty::Enum("x y z"), "The direction of the layers.")
        .opt("num_layers", Ty::Uint, "The number of layers.")
        .opt("bounds", Ty::Reals, "The 'bounding' positions of the layers i.e.: '0, 1.2, 3.7, 4.2' will mean 3 layers between those positions.")
        .opt("bound_uniform_splits", Ty::Uint, "The number of times the bins specified in 'bounds' should be split uniformly.")
        .range("bound_uniform_splits", "bound_uniform_splits > 0")
        .opt("bound_splits", Ty::Ints, "Number of uniform splits of all layers in 'bounds' (default to all ones)")
        .def("sample_type", Ty::Enum("direct interpolate average"), "direct", "How to sample the layers.")
        .def("average_radius", Ty::Uint, 1, "When using 'average' sampling this is how the number of values both above and below the layer that will be averaged.")
        .def("cumulative", Ty::Bool, false, "When true the value in each layer is the sum of the values up to and including that layer")
        .def("positive_cumulative_direction", Ty::Bool, true, "When 'cumulative' is true, whether the direction for summing the cumulative value is the positive direction or negative direction")
        .opt("layer_bounding_block", Ty::Strs, "List of block ids (SubdomainID) that are used to determine the upper and lower geometric bounds for all layers.")
        .opt("direction_min", Ty::Real, "Minimum coordinate along 'direction' that bounds the layers")
        .opt("direction_max", Ty::Real, "Maximum coordinate along 'direction' that bounds the layers")
}

/// Reads the parameters of `LayeredBase`, with its checks.
fn plan(b: &mut Build) -> Result<Plan> {
    let p = b.p;
    let fail = |text: &str| Err(p.obj_err(text));
    let given = |n: &str| p.is_set(n);
    if given("num_layers") && given("bounds") {
        return fail("'bounds' and 'num_layers' cannot both be set");
    }
    let cumulative = p.bool("cumulative")?;
    if !cumulative && given("positive_cumulative_direction") {
        b.warn(
            "The 'positive_cumulative_direction' parameter is unused when 'cumulative' is false"
                .into(),
        );
    }
    let mut bounds = None;
    if given("bounds") {
        let mut x = p.reals("bounds")?;
        if x.len() < 2 {
            return fail("At least two boundaries must be provided in 'bounds' to form layers!");
        }
        x.sort_by(f64::total_cmp);
        if given("bound_splits") && given("bound_uniform_splits") {
            return fail(
                "Parameters 'bound_splits' and 'bound_uniform_splits' cannot be both supplied",
            );
        }
        if given("bound_uniform_splits") {
            for _ in 0..p.uint("bound_uniform_splits")? {
                let mut y = Vec::with_capacity(2 * x.len());
                for w in x.windows(2) {
                    y.extend([w[0], 0.5 * (w[0] + w[1])]);
                }
                y.extend(x.last());
                x = y;
            }
        }
        if given("bound_splits") {
            let n = p.ints("bound_splits")?;
            if n.len() != x.len() - 1 {
                return fail("'bound_splits' size must be equal to the size of 'bounds' minus one");
            }
            let mut y = vec![x[0]];
            for (w, &n) in x.windows(2).zip(&n) {
                let h = (w[1] - w[0]) / n as f64;
                for _ in 0..n {
                    y.push(y[y.len() - 1] + h);
                }
            }
            x = y;
        }
        bounds = Some(x);
    } else if !given("num_layers") {
        return fail("One of 'bounds' or 'num_layers' must be specified");
    }
    let sample = match p.option("sample_type")?.as_str() {
        "INTERPOLATE" if bounds.is_some() => {
            return fail("'sample_type = interpolate' not supported with 'bounds'");
        }
        "INTERPOLATE" => Sample::Interpolate,
        "AVERAGE" => Sample::Average(p.uint("average_radius")?),
        _ => Sample::Direct,
    };
    let (lo, hi) = (given("direction_min"), given("direction_max"));
    for (set, name) in [(lo, "direction_min"), (hi, "direction_max")] {
        if set && bounds.is_some() {
            b.warn(format!("'{name}' is unused when providing 'bounds'"));
        }
    }
    if given("layer_bounding_block") && (lo || hi) {
        return fail(
            "Only one of 'layer_bounding_block' and the pair 'direction_max' and 'direction_min' can be provided",
        );
    }
    if lo != hi {
        return fail(
            "If providing the layer max/min directions, both 'direction_max' and 'direction_min' must be specified.",
        );
    }
    let mut range = None;
    if lo {
        let r = (p.real("direction_min")?, p.real("direction_max")?);
        if r.1 <= r.0 {
            return fail("'direction_max' must be larger than 'direction_min'");
        }
        range = Some(r);
    }
    let n = match &bounds {
        Some(x) => x.len() - 1,
        None => p.uint("num_layers")?,
    };
    if n == 0 {
        return fail("at least one layer is needed");
    }
    let from = if given("layer_bounding_block") {
        "layer_bounding_block"
    } else {
        "block"
    };
    Ok(Plan {
        axis: axis_of(p, "direction")?,
        n,
        range: range.filter(|_| bounds.is_none()),
        bounds,
        blocks: if p.declares(from) {
            p.strs(from)
        } else {
            vec![]
        },
        sample,
        cumulative: cumulative
            .then(|| p.bool("positive_cumulative_direction"))
            .transpose()?,
    })
}

fn axis_of(p: &InputParameters, name: &str) -> Result<usize> {
    Ok(match p.option(name)?.as_str() {
        "X" => 0,
        "Y" => 1,
        _ => 2,
    })
}

/// How the points of a layer combine.
#[derive(Clone, Copy, PartialEq)]
enum How {
    Sum,
    Mean,
    Max,
    Min,
}

/// Fills layers around one or more points.
struct Layered {
    what: Box<dyn Sampler>,
    side: bool,
    how: How,
    plan: Plan,
    near: Option<Near>,
}

/// The nearest of some points, by distance or by distance from an axis.
#[derive(Clone)]
struct Near {
    points: Vec<Point>,
    /// The axis for distances between radii.
    radius: Option<usize>,
}
impl Near {
    fn of(&self, p: &Point) -> usize {
        let r = |p: &Point, axis: usize| {
            let (i, j) = [(2, 1), (0, 2), (0, 1)][axis];
            (p[i] * p[i] + p[j] * p[j]).sqrt()
        };
        let d = |q: &Point| match self.radius {
            None => (0..3).map(|k| (p[k] - q[k]).powi(2)).sum::<f64>().sqrt(),
            Some(a) => (r(p, a) - r(q, a)).abs(),
        };
        let mut best = (0, f64::MAX);
        for (i, q) in self.points.iter().enumerate() {
            if d(q) < best.1 {
                best = (i, d(q));
            }
        }
        best.0
    }
}

struct Nearest {
    near: Near,
    layers: Vec<Layers>,
}
impl Spatial for Nearest {
    fn at(&self, p: &Point) -> f64 {
        self.layers[self.near.of(p)].at(p)
    }
    fn points(&self) -> Vec<Point> {
        let mut out = Vec::new();
        for (q, l) in self.near.points.iter().zip(&self.layers) {
            for c in l.centers() {
                let mut p = *q;
                p[l.axis] = c[l.axis];
                out.push(p);
            }
        }
        out
    }
}

impl Layered {
    fn run(&self, w: &dyn World, held: &mut Held) -> Result<()> {
        let one = self.plan.layers(w)?;
        let n = self.near.as_ref().map_or(1, |n| n.points.len());
        let mut layers = vec![one; n];
        let mut measure = vec![vec![0.0; layers[0].n()]; n];
        let start = match self.how {
            How::Max => Some(-f64::MAX),
            How::Min => Some(f64::MAX),
            _ => None,
        };
        if start.is_some() {
            layers[0].value.fill(start);
        }
        let ctx = w.ctx();
        // element and running values; upstream adds element by element
        let mut now: Option<(crate::user::Place, f64, f64)> = None;
        let mut add = |at: &crate::user::Place, v: f64, m: f64| {
            let i = self.near.as_ref().map_or(0, |n| n.of(&at.centroid));
            let k = layers[i].of(&at.centroid);
            let old = layers[i].value[k];
            layers[i].value[k] = Some(match self.how {
                How::Max => old.unwrap_or(-f64::MAX).max(v),
                How::Min => old.unwrap_or(f64::MAX).min(v),
                _ => old.unwrap_or(0.0) + v,
            });
            measure[i][k] += m;
        };
        let mut visit = |at: &crate::user::Place, q: &Qp<f64>, jxw: f64| {
            let v = self.what.at(&ctx, q);
            if at.qp == 0
                && let Some((p, v, m)) = now.take()
            {
                add(&p, v, m);
            }
            let (_, sum, m) = now.get_or_insert((*at, start.unwrap_or(0.0), 0.0));
            *sum = match self.how {
                How::Max => sum.max(v),
                How::Min => sum.min(v),
                _ => *sum + v * jxw,
            };
            *m += jxw;
        };
        if self.side {
            w.sides(&mut visit)?;
        } else {
            w.volumes(&mut visit)?;
        }
        if let Some((p, v, m)) = now {
            add(&p, v, m);
        }
        for (l, m) in layers.iter_mut().zip(&measure) {
            if let Some(up) = self.plan.cumulative {
                match self.how {
                    How::Max => l.accumulate(up, -f64::MAX, f64::max),
                    How::Min => l.accumulate(up, f64::MAX, f64::min),
                    _ => l.accumulate(up, 0.0, |a, b| a + b),
                }
            }
            if self.how == How::Mean {
                for (v, m) in l.value.iter_mut().zip(m) {
                    *v = v.map(|v| v / m);
                }
            }
        }
        held.spatial = Some(match &self.near {
            None => Arc::new(layers.swap_remove(0)),
            Some(near) => Arc::new(Nearest {
                near: near.clone(),
                layers,
            }),
        });
        Ok(())
    }
}

fn p_variable() -> InputParameters {
    none().req(
        "variable",
        Ty::Str,
        "The name of the variable that this object operates on",
    )
}
fn p_layered() -> InputParameters {
    p_variable().plus(p_layers())
}
fn p_layered_flux() -> InputParameters {
    p_layered().req(
        "diffusivity",
        Ty::Str,
        "The name of the diffusivity material property that will be used in the flux computation.",
    )
}
fn p_function_layered() -> InputParameters {
    none()
        .req(
            "function",
            Ty::Str,
            "This postprocessor will return the integral of this function.",
        )
        .plus(p_layers())
}
fn p_extremum() -> InputParameters {
    none()
        .req("mat_prop", Ty::Str, "Material property for which to find the extreme")
        .req("value_type", Ty::Enum("max min"), "Type of extreme value to return: 'max' returns the maximum value and 'min' returns the minimum value.")
        .plus(p_layers())
}
fn p_near() -> InputParameters {
    none()
        .opt("points", Ty::Reals, "Computations will be lumped into values at these points.")
        .opt("points_file", Ty::Str, "A filename that should be looked in for points. Each set of 3 values in that file will represent a Point. This and 'points' cannot be both supplied.")
        .unported(&["positions_object"])
}
fn p_dist() -> InputParameters {
    none()
        .def(
            "dist_norm",
            Ty::Enum("point radius"),
            "point",
            "To specify whether the distance is defined based on point or radius",
        )
        .def(
            "axis",
            Ty::Enum("x y z"),
            "z",
            "The axis around which the radius is determined",
        )
}
fn p_near_layered() -> InputParameters {
    p_near().plus(p_dist()).plus(p_layered())
}
fn p_near_flux() -> InputParameters {
    p_near().plus(p_dist()).plus(p_layered_flux())
}
fn p_near_radius() -> InputParameters {
    p_near().plus(p_layered())
}
fn p_near_plain() -> InputParameters {
    let abs = none().def(
        "use_absolute_value",
        Ty::Bool,
        false,
        "Whether to use absolute value of the variable or not",
    );
    p_near().plus(p_dist()).plus(p_variable()).plus(abs)
}

/// Groups of three numbers.
pub(crate) fn points(p: &InputParameters, name: &str) -> Result<Vec<Point>> {
    let x = p.reals(name)?;
    if !x.len().is_multiple_of(3) {
        return Err(p.err(
            name,
            "Number of vector entries is not divisible by 3, needed for points",
        ));
    }
    Ok(x.chunks(3).map(|c| [c[0], c[1], c[2]]).collect())
}

/// Points of a text file, one per row.
pub(crate) fn points_file(b: &Build, name: &str) -> Result<Vec<Point>> {
    let file = b.p.file(name, &b.env.dir, &b.p.str(name)?);
    let shown = file.display();
    let text = std::fs::read_to_string(&file)
        .map_err(|e| b.p.err(name, format_args!("cannot read '{shown}': {e}")))?;
    let mut out = Vec::new();
    for line in text
        .lines()
        .map(|l| l.split('#').next().unwrap_or("").trim())
    {
        if line.is_empty() {
            continue;
        }
        let x: Option<Vec<f64>> = (line.split([',', ' ', '\t']))
            .filter(|w| !w.is_empty())
            .map(|w| w.parse().ok())
            .collect();
        match x.as_deref() {
            Some([x, y, z]) => out.push([*x, *y, *z]),
            Some(_) => {
                return Err(b.p.obj_err(format_args!(
                    "Each point in file {shown} must have 3 entries"
                )));
            }
            None => {
                return Err(b
                    .p
                    .err(name, format_args!("'{line}' in {shown} is not numeric")));
            }
        }
    }
    Ok(out)
}

fn near(b: &mut Build) -> Result<Near> {
    let p = b.p;
    let by_radius = !p.declares("dist_norm") || p.option("dist_norm")? == "RADIUS";
    if p.declares("axis") && !by_radius && p.is_set("axis") {
        return Err(p.err(
            "axis",
            "'axis' should only be set if 'dist_norm' is set to 'radius'",
        ));
    }
    let points = if p.is_set("points") {
        if p.is_set("points_file") {
            return Err(p.err("points_file", "Cannot be specified together with 'points'"));
        }
        points(p, "points")?
    } else if p.is_set("points_file") {
        points_file(b, "points_file")?
    } else {
        return Err(p.obj_err(format_args!("{}: You need to supply either 'points', 'points_file' or 'positions_object' parameter.", p.name)));
    };
    if points.is_empty() {
        return Err(p.err("points", "at least one point is needed"));
    }
    // the radius objects without `axis` use the direction of their layers
    let axis = if p.declares("axis") {
        "axis"
    } else {
        "direction"
    };
    Ok(Near {
        points,
        radius: by_radius.then(|| axis_of(p, axis)).transpose()?,
    })
}

/// The integrand of the object: a flux, a function, an extreme or the variable.
fn what(b: &mut Build) -> Result<(Box<dyn Sampler>, Option<How>)> {
    let p = b.p;
    if p.declares("diffusivity") {
        let d = b.prop("diffusivity")?;
        return Ok((Box::new(NormalFlux(b.variable()?, d)), None));
    }
    if p.declares("mat_prop") {
        let how = match p.option("value_type")?.as_str() {
            "MAX" => How::Max,
            _ => How::Min,
        };
        return Ok((Box::new(MaterialValue(b.prop("mat_prop")?)), Some(how)));
    }
    if p.declares("function") {
        let f = b.function("function")?;
        return Ok((Box::new(crate::postprocessors::FunctionValue(f)), None));
    }
    Ok((Box::new(Value(b.variable()?, |x| x)), None))
}

fn layered(b: &mut Build, side: bool, how: How) -> R {
    if side && b.p.is_set("block") {
        return Err(b.p.obj_err("Both block and boundary cannot be specified for a layered integral user object. If you want to define the geometric bounds of the layers from a specified block set layer_bounding_block instead."));
    }
    b.gives_spatial = true;
    let near = b.p.declares("points").then(|| near(b)).transpose()?;
    let (what, own) = what(b)?;
    let l = Layered {
        what,
        side,
        how: own.unwrap_or(how),
        plan: plan(b)?,
        near,
    };
    user(move |w, h| l.run(w, h))
}
fn sum(b: &mut Build) -> R {
    layered(b, false, How::Sum)
}
fn mean(b: &mut Build) -> R {
    layered(b, false, How::Mean)
}
fn side_sum(b: &mut Build) -> R {
    layered(b, true, How::Sum)
}
fn side_mean(b: &mut Build) -> R {
    layered(b, true, How::Mean)
}

/// One value per point, for the elements nearest to it.
struct Cells(Near, Vec<f64>);
impl Spatial for Cells {
    fn at(&self, p: &Point) -> f64 {
        self.1[self.0.of(p)]
    }
    fn points(&self) -> Vec<Point> {
        self.0.points.clone()
    }
}
fn nearest(b: &mut Build, average: bool) -> R {
    let near = near(b)?;
    let v = b.variable()?;
    b.gives_spatial = true;
    let abs = b.p.bool("use_absolute_value")?;
    user(move |w, held| {
        let mut sum = vec![[0.0; 2]; near.points.len()];
        let mut i = 0;
        w.volumes(&mut |at, q, jxw| {
            if at.qp == 0 {
                i = near.of(&at.centroid);
            }
            let x = q.val(v);
            sum[i][0] += if abs { x.abs() } else { x } * jxw;
            sum[i][1] += jxw;
        })?;
        let values: Vec<f64> = (sum.iter())
            .map(|s| if average { s[0] / s[1] } else { s[0] })
            .collect();
        held.set(vec![("np_post_processor_values", values.clone())]);
        // lookups use the plain distance, whatever the elements were assigned by
        let near = Near {
            points: near.points.clone(),
            radius: None,
        };
        held.spatial = Some(Arc::new(Cells(near, values)));
        Ok(())
    })
}
fn nearest_average(b: &mut Build) -> R {
    nearest(b, true)
}
fn nearest_integral(b: &mut Build) -> R {
    nearest(b, false)
}

fn p_terminator() -> InputParameters {
    none()
        .req("expression", Ty::Str, "FParser expression to process Postprocessor values into a boolean value. Termination of the simulation occurs when this returns true.")
        .def("fail_mode", Ty::Enum("HARD SOFT NONE"), "HARD", "Abort entire simulation (HARD), just the current time step (SOFT), or not at all (NONE).")
        .opt("message", Ty::Str, "An optional message to be output instead of the default message when the termination condition is triggered")
        .def("error_level", Ty::Enum("INFO WARNING ERROR NONE"), "INFO", "The error level for the message. A level of ERROR will always lead to a hard termination of the entire simulation.")
}
fn terminator(b: &mut Build) -> R {
    let p = b.p;
    let (mode, level) = (p.option("fail_mode")?, p.option("error_level")?);
    if level == "ERROR" && mode != "HARD" {
        return Err(p.err("error_level", "Setting the error level to ERROR always causes a hard failure, which is incompatible with `fail_mode=SOFT or NONE`."));
    }
    if level == "NONE" && p.is_set("message") {
        return Err(p.err(
            "error_level",
            "Cannot specify `error_level=NONE` together with the `message` parameter.",
        ));
    }
    if level == "NONE" && mode == "NONE" {
        b.warn("With the current error level and fail mode settings, the terminator will not error or output.".into());
    }
    let text = p.str("expression")?;
    let expr = Expr::parse_deduce(&text, &[]).map_err(|e| {
        p.obj_err(format_args!(
            "Invalid function\n{text}\nin Terminator.\n{e}"
        ))
    })?;
    let args: Vec<PpRef> = (expr.vars().to_vec().iter())
        .map(|n| b.pp_named("expression", n))
        .collect::<Result<_>>()?;
    let hard = match mode.as_str() {
        "HARD" => Some(true),
        "SOFT" => Some(false),
        _ => None,
    };
    if hard != Some(true) {
        b.also_on = Some("expression");
    }
    let mut message = match (p.get("message"), hard) {
        (Some(m), _) => m.to_string(),
        (None, Some(true)) => format!(
            "Terminator '{}' is causing the execution to terminate.",
            p.name
        ),
        (None, Some(false)) => format!(
            "Terminator '{}' is causing a time step cutback by marking the current step as failed.",
            p.name
        ),
        (None, None) => format!(
            "Terminator '{}' is outputting a message due to the criterion being met",
            p.name
        ),
    };
    match level.as_str() {
        "WARNING" => message = format!("*** Warning ***\n{message}"),
        "NONE" => message.clear(),
        _ => {}
    }
    let error = level == "ERROR";
    user(move |w, held| {
        let c = w.ctx();
        let x: Vec<f64> = args.iter().map(|a| a.get(&c)).collect();
        if expr.eval(&x) == 0.0 {
            return Ok(());
        }
        if error {
            return Err(Error::solve(message.clone()));
        }
        held.stop = Some(Stop {
            hard,
            text: message.clone(),
        });
        Ok(())
    })
}

/// `RadialAverage` is a functor material in MOOSE and is not here.
const fn u(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> R) -> Class {
    Class::new(name, Base::UserObject, p, Builder::Postprocessor(b))
}
pub(crate) const CLASSES: &[Class] = &[
    u("LayeredAverage", p_layered, mean),
    u("LayeredIntegral", p_layered, sum),
    u("LayeredSideAverage", p_layered, side_mean),
    u("LayeredSideIntegral", p_layered, side_sum),
    u("LayeredSideDiffusiveFluxAverage", p_layered_flux, side_mean),
    u("LayeredExtremumMaterialProperty", p_extremum, sum),
    u("FunctionLayeredIntegral", p_function_layered, sum),
    u("NearestPointLayeredAverage", p_near_layered, mean),
    u("NearestPointLayeredIntegral", p_near_layered, sum),
    u("NearestPointLayeredSideAverage", p_near_layered, side_mean),
    u("NearestPointLayeredSideIntegral", p_near_layered, side_sum),
    u(
        "NearestPointLayeredSideDiffusiveFluxAverage",
        p_near_flux,
        side_mean,
    ),
    u("NearestRadiusLayeredAverage", p_near_radius, mean),
    u("NearestPointAverage", p_near_plain, nearest_average),
    Class::new(
        "NearestPointIntegralVariablePostprocessor",
        Base::VectorPostprocessor,
        p_near_plain,
        Builder::Postprocessor(nearest_integral),
    ),
    u("Terminator", p_terminator, terminator),
];

#[cfg(test)]
mod tests {
    use super::*;

    fn layers(sample: Sample, value: Vec<Option<f64>>) -> Layers {
        let n = value.len();
        Layers {
            axis: 1,
            bounds: (0..=n).map(|i| i as f64).collect(),
            uniform: true,
            sample,
            value,
        }
    }

    #[test]
    fn sampling_skips_empty_layers() {
        let v = vec![Some(1.0), None, Some(3.0)];
        let l = layers(Sample::Direct, v.clone());
        assert_eq!(l.at(&[0.0, 0.5, 0.0]), 1.0);
        assert_eq!(l.at(&[0.0, 1.5, 0.0]), 2.0);
        assert_eq!(l.at(&[0.0, 9.0, 0.0]), 3.0);
        assert_eq!(l.at(&[0.0, -9.0, 0.0]), 1.0);
        let l = layers(Sample::Interpolate, vec![Some(1.0), Some(3.0)]);
        assert_eq!(l.at(&[0.0, 1.5, 0.0]), 2.0);
        let l = layers(Sample::Average(2), v);
        assert_eq!(l.at(&[0.0, 2.5, 0.0]), 2.0);
    }

    #[test]
    fn sums_from_both_ends() {
        let v = vec![Some(1.0), Some(2.0), Some(4.0)];
        let mut l = layers(Sample::Direct, v.clone());
        l.accumulate(true, 0.0, |a, b| a + b);
        assert_eq!(l.value, [Some(1.0), Some(3.0), Some(7.0)]);
        let mut l = layers(Sample::Direct, v);
        l.accumulate(false, 0.0, |a, b| a + b);
        assert_eq!(l.value, [Some(7.0), Some(6.0), Some(4.0)]);
    }

    #[test]
    fn nearest_by_radius_ignores_the_axis() {
        let points = vec![[1.0, 0.0, 0.0], [3.0, 0.0, 0.0]];
        let mut n = Near {
            points,
            radius: Some(2),
        };
        assert_eq!(n.of(&[0.0, -2.9, 7.0]), 1);
        n.radius = None;
        assert_eq!(n.of(&[0.0, -2.9, 7.0]), 0);
    }
}

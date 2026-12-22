// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! `BSplineCurveGenerator`: a line mesh along an open uniform B-spline that leaves one point and
//! reaches another in given directions.

use crate::extruding::{add, cross, dot, norm, sub, times, unit};
use crate::generators::source;
use mrs_core::{Error, Result};
use mrs_mesh::{self as modify, Mesh, Point};
use mrs_params::{InputParameters, Ty};
use std::f64::consts::PI;

pub(crate) const CLASS: &str = "BSplineCurveGenerator";
const TOLERANCE: f64 = 1e-6;

pub(crate) fn schema() -> InputParameters {
    source()
        .def("new_subdomain_id", Ty::Int, 1, "Subdomain ID to assign to the curve elements")
        .opt("new_subdomain_name", Ty::Str, "Subdomain name to assign to the curve elements")
        .opt("start_point", Ty::Point, "Starting (x,y,z) point for curve.")
        .opt("end_point", Ty::Point, "Ending (x,y,z) point for curve.")
        .opt("start_direction", Ty::Point, "Direction vector of curve at start point.")
        .opt("end_direction", Ty::Point, "Direction vector of curve at end point.")
        .opt("start_mesh", Ty::Str, "Meshgenerator providing the mesh to start spline from.")
        .opt("boundary_providing_start_point", Ty::Str, "Boundary at whose centroid the spline should start. If the start_direction is not set, the starting direction is computed from a side-volume average of the side-vertex-average normals of the boundary sides")
        .opt("end_mesh", Ty::Str, "Meshgenerator providing the mesh to end splne on.")
        .opt("boundary_providing_end_point", Ty::Str, "Boundary at whose centroid the spline should end. If the end_direction is not set, the ending direction is computed from a side-volume average of the side-vertex-average normals of the boundary sides")
        .def("degree", Ty::Uint, 3, "Degree of interpolating polynomial.")
        .def("sharpness", Ty::Real, 0.6, "Sharpness of curve bend.")
        .range("sharpness", "sharpness>0 & sharpness<=1")
        .def("num_cps", Ty::Uint, 6, "Number of control points used to draw the curve. Minimum of degree+1 points are required.")
        .def("edge_element_type", Ty::Enum("EDGE2 EDGE3 EDGE4"), "EDGE2", "Type of the EDGE elements to be generated.")
        .req("num_elements", Ty::Uint, "Numer of elements to be drawn. Must be at least 1.")
        .range("num_elements", "num_elements>=1")
        .def("edge_nodesets", Ty::Strs, "", "Nodeset name to give each edge of the spline curve")
}

/// One end of the curve: its point and its direction. `mesh` is the mesh that may provide them.
fn end(
    p: &InputParameters,
    which: &str,
    mesh: &mut dyn Iterator<Item = Mesh>,
) -> Result<[Point; 2]> {
    let (point, direction) = (format!("{which}_point"), format!("{which}_direction"));
    let (boundary, source) = (
        format!("boundary_providing_{which}_point"),
        format!("{which}_mesh"),
    );
    if p.is_set(&point) {
        if p.is_set(&boundary) || p.is_set(&source) {
            return Err(p.err(
                &point,
                format_args!(
                    "{point} and {boundary} or {source} cannot be simultaneously specified!"
                ),
            ));
        }
        if !p.is_set(&direction) {
            let name = if which == "start" {
                "Starting"
            } else {
                "Ending"
            };
            return Err(p.err(
                &direction,
                format_args!("{name} direction must be specified if the '{point}' is specified"),
            ));
        }
        return Ok([p.point(&point)?, p.point(&direction)?]);
    }
    if !p.is_set(&boundary) {
        return Err(p.err(
            &boundary,
            format_args!("{boundary} must be specified if start_point is not"),
        ));
    }
    let Some(m) = mesh.next().filter(|_| p.is_set(&source)) else {
        return Err(p.err(
            &source,
            format_args!("{source} must be specified if start_point is not."),
        ));
    };
    let name = p.str(&boundary)?;
    let sides = m.boundary_id(&name).and_then(|i| m.side_sets.get(&i));
    let Some(sides) = sides.filter(|s| !s.is_empty()) else {
        // MOOSE goes on with the origin and a direction that is not a number
        return Err(p.err(
            &boundary,
            format_args!("the boundary '{name}' has no sides"),
        ));
    };
    let (mut centre, mut normal, mut all) = ([0.0; 3], [0.0; 3], 0.0);
    for &(e, s) in sides {
        let (e, s) = (e as usize, s as usize);
        let v = m.types[e].side_vertices(s);
        let x: Vec<Point> = (v.iter())
            .map(|&i| m.nodes[m.elem(e)[i as usize] as usize])
            .collect();
        let mut size = 0.0;
        let mut part = |w: f64, mean: Point| {
            centre = add(centre, times(w, mean));
            size += w;
        };
        match x.len() {
            1 => part(1.0, x[0]),
            2 => part(norm(sub(x[1], x[0])), times(0.5, add(x[0], x[1]))),
            _ => (2..x.len()).for_each(|i| {
                let w = norm(cross(sub(x[i - 1], x[0]), sub(x[i], x[0]))) / 2.0;
                part(w, times(1.0 / 3.0, add(x[0], add(x[i - 1], x[i]))));
            }),
        }
        normal = add(normal, times(size, modify::outward_normal(&m, e, s)));
        all += size;
    }
    let direction = match p.is_set(&direction) {
        true => p.point(&direction)?,
        false => times(1.0 / all, normal),
    };
    Ok([times(1.0 / all, centre), direction])
}

/// Control points on a half circle, for ends whose directions are parallel.
fn circle(p: &InputParameters, [a, da]: [Point; 2], b: Point, n: usize) -> Result<Vec<Point>> {
    let across = sub(a, b);
    if dot(unit(da), unit(across)).abs() > 1e-12 {
        let text = |x: Point| format!("(x,y,z)=({:>8}, {:>8}, {:>8})", x[0], x[1], x[2]);
        return Err(p.obj_err(format_args!("Parallel lines cannot be interpolated using points along a circle! Direction vectors are incompatible with point locations.\nStart point: {}\nEnd point: {}\nDirection: {}", text(a), text(b), text(da))));
    }
    let radius = norm(across) / 2.0;
    let centre = add(b, times(radius, unit(across)));
    let at = |i: usize| {
        let t = i as f64 / (n - 1) as f64 * PI;
        let to = add(times(t.cos(), unit(across)), times(t.sin(), unit(da)));
        add(centre, times(radius, to))
    };
    Ok((0..n).map(at).collect())
}

/// `n` points from `from` along a direction, over a part of the way to `to`.
fn along(from: Point, to: Point, direction: Point, sharpness: f64, n: usize) -> Vec<Point> {
    let far = norm(sub(to, from));
    let at = |i: usize| {
        let s = match n {
            1 => 0.0,
            _ => i as f64 / (n - 1) as f64 * sharpness,
        };
        let step = times(s * far, unit(direction));
        let there = add(from, step);
        let left = sub(to, there);
        // against the direction if that is the way
        match dot(left, left) > far * far {
            true => sub(from, step),
            false => there,
        }
    };
    (0..n).map(at).collect()
}

fn control_points(
    p: &InputParameters,
    start: [Point; 2],
    stop: [Point; 2],
    half: usize,
) -> Result<Vec<Point>> {
    let ([a, da], [b, db]) = (start, stop);
    let way = sub(b, a);
    if norm(way) < TOLERANCE {
        return Err(p.obj_err("Start and end points must be different."));
    }
    if norm(da) < TOLERANCE || norm(db) < TOLERANCE {
        return Err(p.obj_err("Direction vectors must have a nonzero magnitude."));
    }
    let n = cross(da, db);
    let aligned = norm(cross(da, way)) < TOLERANCE;
    let parallel = norm(n) < TOLERANCE;
    if parallel && !aligned {
        if norm(add(unit(da), unit(db))) <= 1e-12 {
            return Err(p.obj_err(
                "Start and end directions are opposite, this is not currently supported",
            ));
        }
        println!(
            "*** Warning ***\n{}: directions are parallel; using control points on a circle.",
            p.path
        );
        if 2 * half + 1 < 30 {
            println!(
                "*** Warning ***\n{}: {} control points are few for a circle.",
                p.path,
                2 * half + 1
            );
        }
        return circle(p, start, b, 2 * half + 1);
    }
    // the points of the two lines that are closest to each other
    let (near_a, near_b) = if parallel {
        let middle = times(0.5, add(a, b));
        (middle, middle)
    } else {
        let (na, nb) = (cross(da, n), cross(db, n));
        let ta = (dot(way, nb) / dot(da, nb)).abs();
        let tb = (dot(way, na) / dot(db, na)).abs();
        (add(a, times(ta, da)), add(b, times(tb, db)))
    };
    let sharpness = p.real("sharpness")?;
    let mut all = along(a, near_a, da, sharpness, half);
    all.extend(along(b, near_b, db, sharpness, half).into_iter().rev());
    Ok(all)
}

/// The B-spline basis function `i` of degree `j`.
fn basis(knots: &[f64], t: f64, i: usize, j: usize) -> f64 {
    if j == 0 {
        return f64::from(knots[i] <= t && t < knots[i + 1]);
    }
    let part = |up: f64, down: f64| if down == 0.0 { 0.0 } else { up / down };
    part(t - knots[i], knots[i + j] - knots[i]) * basis(knots, t, i, j - 1)
        + part(knots[i + j + 1] - t, knots[i + j + 1] - knots[i + 1])
            * basis(knots, t, i + 1, j - 1)
}

pub(crate) fn run(p: &InputParameters, inputs: Vec<Mesh>) -> Result<Mesh> {
    let (degree, wanted) = (p.uint("degree")?, p.uint("num_cps")?);
    if wanted < degree + 1 {
        return Err(p.err(
            "num_cps",
            "Number of control points must be at least degree+1.",
        ));
    }
    if degree > 20 || wanted > 10_000 {
        return Err(p.err(
            "num_cps",
            "more than 10000 control points or a degree above 20",
        ));
    }
    let mut inputs = inputs.into_iter();
    let start = end(p, "start", &mut inputs)?;
    let stop = end(p, "end", &mut inputs)?;
    let ends = p.strs("edge_nodesets");
    if !ends.is_empty() && ends.len() != 2 {
        return Err(p.err(
            "edge_nodesets",
            "If specified, edge_nodesets must have exactly 2 entries.",
        ));
    }
    let order = match p.option("edge_element_type")?.as_str() {
        "EDGE2" => 1,
        "EDGE3" => 2,
        _ => {
            return Err(Error::not_ported("EDGE4 elements are not ported yet")
                .at(p.loc_of("edge_element_type")));
        }
    };
    if wanted % 2 == 1 {
        println!(
            "*** Warning ***\n{}: Need an even number of control points. `num_cps` has been decreased by 1.",
            p.path
        );
    }
    let points = control_points(p, start, stop, wanted / 2)?;
    if points.len() < degree + 1 {
        return Err(
            p.obj_err("Number of control points must be greater than or equal to degree + 1!")
        );
    }
    let spans = points.len() - degree;
    let knots: Vec<f64> = (0..points.len() + degree + 1)
        .map(|i| i.saturating_sub(degree).min(spans) as f64 / spans as f64)
        .collect();
    let n = p.uint("num_elements")? * order;
    let at = |k: usize| {
        if k == n {
            return points[points.len() - 1];
        }
        let t = k as f64 / n as f64;
        let all = points.iter().enumerate();
        all.fold([0.0; 3], |x, (i, &c)| {
            add(x, times(basis(&knots, t, i, degree), c))
        })
    };
    let nodes: Vec<Point> = (0..=n).map(at).collect();
    let block = p.int("new_subdomain_id")? as i32;
    let mut m = modify::line(&nodes, order, false, block);
    if let Some(name) = p.get("new_subdomain_name") {
        m.block_names.insert(block, name.to_string());
    }
    for (i, name) in ends.iter().enumerate() {
        modify::add_node_set(&mut m, vec![(i * n) as u32], i as i32, name);
    }
    Ok(m)
}

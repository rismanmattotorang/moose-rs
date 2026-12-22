// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Mesh generators that extrude lines and surfaces.

use crate::batch::rows;
use crate::generators::source;
use crate::mesh::{boundary_id, input};
use mrs_core::{Error, Result};
use mrs_mesh::{self as modify, ElemType, Layers, Mesh, Point};
use mrs_params::{InputParameters, Ty};
use std::collections::BTreeMap;
use std::f64::consts::PI;

pub(crate) const CLASSES: [&str; 2] = ["MeshExtruderGenerator", "AdvancedExtruderGenerator"];

pub(crate) fn schema(class: &str) -> Option<InputParameters> {
    Some(match class {
        "MeshExtruderGenerator" => input()
            .req("extrusion_vector", Ty::Point, "The direction and length of the extrusion")
            .def("num_layers", Ty::Uint, 1, "The number of layers in the extruded mesh")
            .opt("bottom_sideset", Ty::Strs, "The boundary that will be applied to the bottom of the extruded mesh")
            .opt("top_sideset", Ty::Strs, "The boundary that will be to the top of the extruded mesh")
            .opt("existing_subdomains", Ty::Ints, "The subdomains that will be remapped for specific layers")
            .opt("layers", Ty::Ints, "The layers where the \"existing_subdomain\" will be remapped to new ids")
            .opt("new_ids", Ty::Ints, "The list of new ids, This list should be either length \"existing_subdomains\" or \"existing_subdomains\" * layers"),
        "AdvancedExtruderGenerator" => source()
            .req("input", Ty::Str, "The mesh to extrude")
            .opt("heights", Ty::Reals, "The height of each elevation")
            .opt("biases", Ty::Reals, "The axial growth factor used for mesh biasing for each elevation.")
            .range("biases", "biases>0.0")
            .opt("num_layers", Ty::Ints, "The number of layers for each elevation - must be num_elevations in length!")
            .opt("subdomain_swaps", Ty::Str, "For each row, every two entries are interpreted as a pair of 'from' and 'to' to remap the subdomains for that elevation. Subdomains may be specified by name or ID. A 'to' name absent from the input mesh creates a new subdomain")
            .opt("boundary_swaps", Ty::Str, "For each row, every two entries are interpreted as a pair of 'from' and 'to' to remap the boundaries for that elevation")
            .opt("elem_integer_names_to_swap", Ty::Strs, "Array of element extra integer names that need to be swapped during extrusion.")
            .opt("elem_integers_swaps", Ty::Str, "For each row, every two entries are interpreted as a pair of 'from' and 'to' to remap the element extra integer for that elevation. If multiple element extra integers need to be swapped, the enties are stacked based on the order provided in 'elem_integer_names_to_swap' to form the third dimension.")
            .opt("direction", Ty::Point, "A vector that points in the direction to extrude (note, this will be normalized internally - so don't worry about it here)")
            .opt("extrusion_curve", Ty::Str, "Name of the mesh generator providing the line mesh curve to be extruded along. The extrusion path follows the node order in the line mesh")
            .opt("start_extrusion_direction", Ty::Point, "A vector that points in the starting direction for extruding along a curve.")
            .opt("end_extrusion_direction", Ty::Point, "A vector that points in the ending direction for extruding along a curve.")
            .def("extrude_along_node_normals", Ty::Bool, false, "If true, each node is extruded along the averaged normal of the elements it is connected to, instead of along a fixed 'direction'.")
            .opt("top_boundary", Ty::Str, "The boundary name to set on the top boundary. If omitted an ID will be generated.")
            .opt("bottom_boundary", Ty::Str, "The boundary name to set on the bottom boundary. If omitted an ID will be generated.")
            .opt("side_boundary", Ty::Str, "The boundary name to add the extruded exterior sides of the input mesh, and their nodes, to. If omitted, no side boundary is added.")
            .opt("upward_boundary_source_blocks", Ty::Str, "Block ids used to generate upward interface boundaries.")
            .opt("upward_boundary_ids", Ty::Str, "Upward interface boundary ids.")
            .opt("downward_boundary_source_blocks", Ty::Str, "Block ids used to generate downward interface boundaries.")
            .opt("downward_boundary_ids", Ty::Str, "Downward interface boundary ids.")
            .def("twist_pitch", Ty::Real, 0, "Pitch for helicoidal extrusion around an axis going through the origin following the direction vector")
            .opt("start_radial_extent", Ty::Real, "Radial extent at the beginning of the extrusion process.")
            .range("start_radial_extent", "start_radial_extent > 0")
            .def("end_radial_extent", Ty::Real, 0, "If modifying the radial extent of the extruded geometry, final radial extent to reach at the end of the extrusion process")
            .def("radial_growth_method", Ty::Enum("linear cubic"), "linear", "Functional form to change radius while extruding along curve.")
            .def("start_radial_growth_rate", Ty::Real, 1.0, "Starting rate of radial expansion.")
            .def("end_radial_growth_rate", Ty::Real, 1.0, "Ending rate of radial expansion."),
        _ => return None,
    })
}

pub(crate) fn run(p: &InputParameters, m: Mesh, mut others: Vec<Mesh>) -> Result<Mesh> {
    match p.class.as_str() {
        "MeshExtruderGenerator" => straight(p, &m),
        _ => advanced(p, &m, others.pop()),
    }
}

fn unfit(p: &InputParameters, t: ElemType) -> Error {
    match t.dim() {
        3 => p.obj_err("You cannot extrude a 3D mesh !"),
        _ => Error::not_ported(format!("the extrusion of {t:?} elements is not ported yet"))
            .at(&p.loc),
    }
}

fn straight(p: &InputParameters, m: &Mesh) -> Result<Mesh> {
    let old = p.ints("existing_subdomains")?;
    let mut layers = p.ints("layers")?;
    let new = p.ints("new_ids")?;
    if old.len() != new.len() && old.len() * layers.len() != new.len() {
        return Err(p.obj_err(
            "The length of the \"existing_subdomains\", \"layers\", and \"new_ids\" are not valid",
        ));
    }
    let known = m.blocks();
    if let Some(id) = old.iter().find(|&&b| !known.contains(&(b as i32))) {
        let text = format_args!("The block ID '{id}' was not found in the mesh");
        return Err(p.err("existing_subdomains", text));
    }
    let count = p.uint("num_layers")?;
    if layers.is_empty() {
        layers = (0..count as i64).collect();
    }
    let stride = if old.len() == new.len() { 0 } else { old.len() };
    let mut map = BTreeMap::new();
    for (i, &l) in layers.iter().enumerate() {
        for (j, &b) in old.iter().enumerate() {
            map.insert((l as usize, b as i32), new[i * stride + j] as i32);
        }
    }
    let order = modify::section_order(m);
    let v = p.point("extrusion_vector")?;
    let nodes = (0..=order * count).map(|k| {
        let up = v.map(|x| x * k as f64 / count as f64 / order as f64);
        let moved = |x: &Point| -> Point { std::array::from_fn(|i| x[i] + up[i]) };
        m.nodes.iter().map(moved).collect()
    });
    let layers = Layers {
        nodes: nodes.collect(),
        block: &|l, b| map.get(&(l, b)).copied().unwrap_or(b),
        boundary: &|_, b| b,
        flip: false,
    };
    let x = modify::extrude(m, &layers).map_err(|t| unfit(p, t))?;
    let first = m.side_sets.keys().last().map_or(0, |b| b + 1);
    let ends = [
        (
            "bottom_sideset",
            first,
            x.ends(0, false).collect::<Vec<_>>(),
        ),
        ("top_sideset", first + 1, x.ends(count - 1, true).collect()),
    ];
    let mut out = x.mesh;
    for (_, id, sides) in &ends {
        out.side_sets.insert(*id, sides.clone());
    }
    for (param, id, _) in ends {
        let names = p.strs(param);
        // new names get numbers above all others
        let mut next = modify::next_boundary_id(&out);
        let mut ids = Vec::new();
        for n in &names {
            ids.push(out.boundary_id(n).unwrap_or_else(|| {
                next += 1;
                next - 1
            }));
        }
        if !ids.is_empty() && !ids.contains(&id) {
            modify::renumber_boundary(&mut out, id, ids[0]);
        }
        out.boundary_names.extend(ids.into_iter().zip(names));
    }
    Ok(out)
}

pub(crate) fn add(a: Point, b: Point) -> Point {
    std::array::from_fn(|k| a[k] + b[k])
}
pub(crate) fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|k| a[k] - b[k])
}
pub(crate) fn times(s: f64, a: Point) -> Point {
    a.map(|x| s * x)
}
pub(crate) fn dot(a: Point, b: Point) -> f64 {
    (0..3).map(|k| a[k] * b[k]).sum()
}
pub(crate) fn norm(a: Point) -> f64 {
    dot(a, a).sqrt()
}
pub(crate) fn unit(a: Point) -> Point {
    times(1.0 / norm(a), a)
}
pub(crate) fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// The path of the nodes.
enum Path {
    Straight(Point),
    Normals(Vec<Point>),
    /// Nodes of the curve, with the directions at its ends where they are given.
    Curve(Vec<Point>, Point, Option<Point>),
}

struct Shape {
    path: Path,
    heights: Vec<f64>,
    biases: Vec<f64>,
    layers: Vec<usize>,
    order: usize,
    pitch: f64,
    /// Radial extents at the start and at the end, and the function between them.
    radial: Option<(f64, f64, Box<dyn Fn(f64) -> f64>)>,
    centre: Point,
    /// Length of the axis.
    length: f64,
}

const TOLERANCE: f64 = 1e-6;
fn is_zero(x: f64) -> bool {
    x.abs() < 1e-12
}

impl Shape {
    /// Positions of a node in all layers. `direction` is the last direction of the axis, which
    /// nodes on the curve set.
    fn trace(&self, n: usize, node: Point, direction: &mut Point) -> Result<Vec<Point>> {
        let mut out = vec![node];
        let (mut before, mut so_far, mut on_axis) = ([0.0; 3], 0.0, 0.0);
        let radius = norm(sub(node, self.centre));
        let mut layer = 0;
        for (e, &layers) in self.layers.iter().enumerate() {
            let mut plane = match self.path {
                Path::Curve(_, start, _) => start,
                _ => [0.0; 3],
            };
            for i in 0..self.order * layers {
                layer += 1;
                let step;
                let mut axis_step = None;
                let mut now;
                match &self.path {
                    Path::Curve(curve, start, end) => {
                        let k = i + 1;
                        let (here, last) = (curve[k], curve[k - 1]);
                        let old = add(before, node);
                        let away = sub(old, last);
                        if norm(away) > TOLERANCE {
                            let normal = if k == 1 {
                                times(0.5, add(*start, unit(sub(curve[k + 1], here))))
                            } else if k + 1 < self.order * layers {
                                sub(curve[k + 1], last)
                            } else {
                                end.unwrap_or(sub(here, last))
                            };
                            let normal = unit(normal);
                            let v = cross(plane, normal);
                            let new = if is_zero(dot(v, v)) {
                                sub(add(old, here), last)
                            } else {
                                // rotation from the last plane to this one
                                let c = dot(plane, normal);
                                if c <= -1.0 + 1e-10 {
                                    return Err(Error::input("the extrusion curve turns back"));
                                }
                                let along = times(dot(v, away) / (1.0 + c), v);
                                add(here, add(add(times(c, away), cross(v, away)), along))
                            };
                            now = sub(new, node);
                            step = norm(sub(now, before));
                            axis_step = Some(norm(sub(here, last)));
                            plane = normal;
                        } else {
                            *direction = unit(sub(here, last));
                            step = dot(sub(here, old), *direction);
                            now = add(before, times(step, *direction));
                        }
                    }
                    path => {
                        let (h, b) = (self.heights[e], self.biases[e]);
                        step = if is_zero(b - 1.0) {
                            h / layers as f64 / self.order as f64
                        } else {
                            let at = (i / self.order) as i32;
                            h * b.powi(at) * (1.0 - b)
                                / (1.0 - b.powi(layers as i32))
                                / self.order as f64
                        };
                        let to = match path {
                            Path::Normals(all) => all[n],
                            _ => *direction,
                        };
                        now = add(before, times(step, to));
                    }
                }
                let axis_step = axis_step.unwrap_or(step);
                so_far += step;
                on_axis += axis_step;
                let k = i + 1;
                if let Some((from, to, ratio)) = &self.radial
                    && radius > TOLERANCE
                {
                    let was = ratio((on_axis - axis_step) / self.length);
                    let is = ratio(on_axis / self.length);
                    let out = match &self.path {
                        Path::Curve(curve, ..) => sub(add(node, now), curve[k]),
                        _ if !is_zero(self.pitch) => {
                            let axis = add(self.centre, times(so_far, *direction));
                            sub(add(node, now), axis)
                        }
                        _ => sub(node, self.centre),
                    };
                    let by = (from * (was - is) + (is - was) * to) * (radius / from);
                    now = add(now, times(by, unit(out)));
                }
                if !is_zero(self.pitch) {
                    let mut t1 = cross(*direction, node);
                    if !is_zero(norm(t1)) {
                        t1 = unit(t1);
                        let t2 = cross(t1, *direction);
                        let angle = |l: usize| 2.0 * PI * l as f64 * step / self.pitch;
                        let (a, b) = (angle(layer), angle(layer - 1));
                        let turn = add(times(a.cos() - b.cos(), t2), times(a.sin() - b.sin(), t1));
                        let axis = match &self.path {
                            Path::Curve(curve, ..) => curve[k],
                            _ => add(self.centre, times(so_far, *direction)),
                        };
                        now = add(now, times(norm(sub(add(node, now), axis)), turn));
                    }
                }
                out.push(add(node, now));
                before = now;
            }
        }
        Ok(out)
    }
}

/// Mean normals at the nodes of a line or surface, weighted as in MOOSE by a nodal quadrature.
fn normals(p: &InputParameters, m: &Mesh) -> Result<Vec<Point>> {
    use ElemType::{Edge2, Edge3, Quad4, Quad9, Tri3};
    let mut out = vec![[0.0; 3]; m.n_nodes()];
    for e in 0..m.n_elems() {
        let t = m.types[e];
        if ![Edge2, Edge3, Quad4, Quad9, Tri3].contains(&t) {
            let text = "node normals of this type of element are not ported yet";
            return Err(Error::not_ported(text).at(&p.loc));
        }
        let on = m.elem(e);
        for (i, &n) in on.iter().enumerate() {
            let r = t.node_ref(i);
            let mut d = [[0.0; 3]; 2];
            for (j, &k) in on.iter().enumerate() {
                let g = mrs_fe::geometric(t, j, r).1;
                for (d, g) in d.iter_mut().zip(g) {
                    *d = add(*d, times(g, m.nodes[k as usize]));
                }
            }
            let weight: f64 = match t.is_linear() {
                true => 1.0,
                false => (r[..t.dim()].iter())
                    .map(|x| if x.abs() == 1.0 { 1.0 / 3.0 } else { 4.0 / 3.0 })
                    .product(),
            };
            let normal = if t.dim() == 2 {
                cross(d[0], d[1])
            } else {
                if d[0][2].abs() > TOLERANCE * norm(d[0]) {
                    return Err(p.err("extrude_along_node_normals", format_args!("Extruding a 1D mesh along node normals requires the mesh to lie in a plane of constant z, but element {e} is not.")));
                }
                cross([0.0, 0.0, 1.0], d[0])
            };
            out[n as usize] = add(out[n as usize], times(weight, normal));
        }
    }
    for (n, x) in out.iter_mut().enumerate() {
        if dot(*x, *x) == 0.0 {
            return Err(p.obj_err(format_args!("The averaged normal at node {n} is zero; an extrusion direction cannot be determined. This can happen if the connected elements do not have consistent orientations.")));
        }
        *x = unit(*x);
    }
    Ok(out)
}

/// Centroid of a line or surface with straight edges.
pub(crate) fn centroid(m: &Mesh) -> Point {
    let (mut sum, mut all) = ([0.0; 3], 0.0);
    for e in 0..m.n_elems() {
        let corners = &m.elem(e)[..m.types[e].n_vertices()];
        let x: Vec<Point> = corners.iter().map(|&n| m.nodes[n as usize]).collect();
        if x.len() == 2 {
            let w = norm(sub(x[1], x[0]));
            sum = add(sum, times(w / 2.0, add(x[0], x[1])));
            all += w;
        }
        for i in 2..x.len() {
            let w = norm(cross(sub(x[i - 1], x[0]), sub(x[i], x[0]))) / 2.0;
            sum = add(sum, times(w / 3.0, add(x[0], add(x[i - 1], x[i]))));
            all += w;
        }
    }
    times(1.0 / all, sum)
}

/// The rows of a parameter as numbers.
fn numbers(p: &InputParameters, param: &str) -> Result<Vec<Vec<i32>>> {
    let read = |w: &String| {
        w.parse()
            .map_err(|_| p.err(param, format_args!("'{w}' is not a whole number")))
    };
    rows(p.get(param).unwrap_or_default(), ';')
        .iter()
        .map(|r| r.iter().map(read).collect())
        .collect()
}

/// Numbers of the elements to replace: their place, and a map for every elevation.
type Swaps = Vec<(usize, Vec<BTreeMap<u64, u64>>)>;
fn integer_swaps(p: &InputParameters, m: &Mesh, count: usize) -> Result<Swaps> {
    let (names, param) = (p.strs("elem_integer_names_to_swap"), "elem_integers_swaps");
    let text = p.get(param).unwrap_or_default();
    let tables: Vec<&str> = text.split('|').filter(|t| !t.trim().is_empty()).collect();
    let mut out = Vec::new();
    if !tables.is_empty() && tables.len() != names.len() {
        return Err(p.err(param, "If specified, 'elem_integers_swaps' must have the same length as the length of 'elem_integer_names_to_swap'."));
    }
    for (i, name) in names.iter().enumerate() {
        let k = m.integer(name).ok_or_else(|| {
            let text = format_args!("Element {} of 'elem_integer_names_to_swap' in is not a valid extra element integer of the input mesh.", i + 1);
            p.err("elem_integer_names_to_swap", text)
        })?;
        let Some(table) = tables.get(i) else {
            continue;
        };
        let rows = rows(table, ';');
        if rows.len() != count {
            return Err(p.err(param, "If specified, each element of 'elem_integers_swaps' must have the same length as the length of 'heights'."));
        }
        let mut maps = Vec::new();
        for (j, r) in rows.iter().enumerate() {
            if r.len() % 2 != 0 {
                return Err(p.err(param, format_args!("Row {} of {param} in {} does not contain an even number of entries! Num entries: {}", i * count + j + 1, p.name, r.len())));
            }
            let ids = r.iter().map(|w| w.parse::<u64>());
            let ids: Vec<u64> = (ids.collect::<std::result::Result<_, _>>())
                .map_err(|_| p.err(param, "expected whole numbers"))?;
            maps.push(ids.chunks(2).map(|c| (c[0], c[1])).collect());
        }
        out.push((k, maps));
    }
    Ok(out)
}

/// Rows of pairs as maps.
fn pairs(p: &InputParameters, param: &str, rows: &[Vec<i32>]) -> Result<Vec<BTreeMap<i32, i32>>> {
    let map = |(i, r): (usize, &Vec<i32>)| {
        if r.len() % 2 != 0 {
            return Err(p.err(param, format_args!("Row {} of {param} in {} does not contain an even number of entries! Num entries: {}", i + 1, p.name, r.len())));
        }
        Ok(r.chunks(2).map(|c| (c[0], c[1])).collect())
    };
    rows.iter().enumerate().map(map).collect()
}

fn shape(p: &InputParameters, m: &Mesh, curve: Option<Mesh>) -> Result<Shape> {
    let given = |n: &str| p.is_set(n);
    let heights = p.reals("heights")?;
    let mut layers: Vec<usize> = Vec::new();
    for n in p.ints("num_layers")? {
        layers.push(usize::try_from(n).map_err(|_| p.err("num_layers", "must not be negative"))?);
    }
    let along_normals = p.bool("extrude_along_node_normals")?;
    let pitch = p.real("twist_pitch")?;
    let end = p.real("end_radial_extent")?;
    if curve.is_some() {
        for n in ["heights", "biases", "num_layers", "direction"] {
            if given(n) {
                let text = format_args!("{n} cannot be set if extruding along curve!");
                return Err(p.err(n, text));
            }
        }
        if along_normals {
            let n = "extrude_along_node_normals";
            let text = format_args!("{n} cannot be set if extruding along curve!");
            return Err(p.err(n, text));
        }
    } else if along_normals {
        if given("direction") {
            return Err(p.err("direction", "direction cannot be set if 'extrude_along_node_normals' is set, as the extrusion direction is computed from the element normals!"));
        }
        for (n, x) in [("twist_pitch", pitch), ("end_radial_extent", end)] {
            if x != 0.0 {
                let text =
                    format_args!("{n} cannot be set if 'extrude_along_node_normals' is set!");
                return Err(p.err(n, text));
            }
        }
    }
    let mut direction = [0.0; 3];
    if curve.is_none() && !along_normals {
        if given("direction") {
            direction = p.point("direction")?;
        }
        if norm(direction) == 0.0 {
            return Err(p.err("direction", "Must have some length!"));
        }
        direction = unit(direction);
    }
    if curve.is_none() && layers.len() != heights.len() {
        let text = format_args!(
            "The length of 'heights' and 'num_layers' must be the same in {}",
            p.name
        );
        return Err(p.err("heights", text));
    }
    let up = heights.iter().filter(|&&h| h > 0.0).count();
    if up > 0 && up < heights.len() {
        return Err(p.err("heights", "Cannot have both positive and negative heights!"));
    }
    let biases = match given("biases") {
        true => p.reals("biases")?,
        false => vec![1.0; heights.len()],
    };
    if biases.len() != heights.len() {
        return Err(p.err(
            "biases",
            "Size of this parameter, if provided, must be the same as heights.",
        ));
    }
    let order = modify::section_order(m);
    let mut length = heights.iter().sum();
    let mut centre = [0.0; 3];
    let mut axis = direction;
    let toward = |n: &str| -> Result<Option<Point>> {
        match given(n) {
            true => Ok(Some(unit(p.point(n)?))),
            false => Ok(None),
        }
    };
    let path = if let Some(c) = curve {
        let param = "extrusion_curve";
        if c.types.iter().any(|t| t.dim() != 1) {
            return Err(p.err(param, "the curve must consist of line elements"));
        }
        layers = vec![c.n_elems()];
        if c.n_nodes() < order * layers[0] + 1 || c.n_nodes() < 3 {
            return Err(p.err(param, "the curve has too few nodes for this mesh"));
        }
        if end != 0.0 && c.types.iter().any(|t| !t.is_linear()) {
            let text = "radial expansion along second-order curves is not ported yet";
            return Err(Error::not_ported(text).at(p.loc_of(param)));
        }
        length = c.nodes.windows(2).map(|w| norm(sub(w[1], w[0]))).sum();
        centre = c.nodes[0];
        let start = toward("start_extrusion_direction")?;
        axis = start.unwrap_or(unit(sub(c.nodes[1], c.nodes[0])));
        let end = toward("end_extrusion_direction")?;
        Path::Curve(c.nodes, start.unwrap_or_default(), end)
    } else {
        if is_zero(pitch) {
            centre = centroid(m);
        }
        match along_normals {
            true => Path::Normals(normals(p, m)?),
            false => Path::Straight(direction),
        }
    };
    let radial = if end == 0.0 {
        None
    } else {
        let start = match given("start_radial_extent") {
            true => p.real("start_radial_extent")?,
            false => (m.nodes.iter())
                .map(|&x| norm(cross(sub(x, centre), axis)))
                .fold(0.0, f64::max),
        };
        let cubic = p.option("radial_growth_method")? == "CUBIC";
        let (a, b) = (
            p.real("start_radial_growth_rate")?,
            p.real("end_radial_growth_rate")?,
        );
        let ratio = move |t: f64| match cubic {
            false => t,
            true => (-2.0 + a + b) * t.powi(3) + (3.0 - (2.0 * a + b)) * t.powi(2) + a * t,
        };
        Some((start, end, Box::new(ratio) as Box<dyn Fn(f64) -> f64>))
    };
    Ok(Shape {
        path,
        heights,
        biases,
        layers,
        order,
        pitch,
        radial,
        centre,
        length,
    })
}

fn advanced(p: &InputParameters, m: &Mesh, curve: Option<Mesh>) -> Result<Mesh> {
    let along_curve = curve.is_some();
    let shape = shape(p, m, curve)?;
    let count = shape.layers.len();
    let fits = |param: &str, n: usize| {
        if n == 0 || n == count {
            return Ok(());
        }
        Err(p.err(param, if along_curve {
            format!("If specified, '{param}' ({n}) must be equal to 1 when extruding along a curve.")
        } else {
            format!("If specified, '{param}' ({n}) must be the same length as 'heights' ({count}) in {}", p.name)
        }))
    };
    let names = rows(p.get("subdomain_swaps").unwrap_or_default(), ';');
    fits("subdomain_swaps", names.len())?;
    let swaps = numbers(p, "boundary_swaps")?;
    fits("boundary_swaps", swaps.len())?;
    let boundary_swaps = pairs(p, "boundary_swaps", &swaps)?;
    let mut faces = Vec::new();
    for (upper, way) in [(true, "upward"), (false, "downward")] {
        let (from, ids) = (
            format!("{way}_boundary_source_blocks"),
            format!("{way}_boundary_ids"),
        );
        let (blocks, sets) = (numbers(p, &from)?, numbers(p, &ids)?);
        if (blocks.len(), sets.len()) != (0, 0)
            && (blocks.len() != sets.len() || sets.len() != count)
        {
            return Err(p.err(&ids, format_args!("This parameter must have the same length ({}) as {from} ({}) and heights ({count})", sets.len(), blocks.len())));
        }
        if blocks.iter().zip(&sets).any(|(a, b)| a.len() != b.len()) {
            return Err(p.err(&ids, format_args!("Every element of this parameter must have the same length as the corresponding element of {from}.")));
        }
        faces.push((upper, from, blocks, sets));
    }

    // blocks by name; new names get free numbers
    let known = m.blocks();
    let number = |n: &str| n.parse::<i32>().ok();
    let mut next = known.last().map_or(0, |b| b + 1);
    for to in names.iter().flat_map(|r| r.iter().skip(1).step_by(2)) {
        next = next.max(number(to).map_or(0, |n| n + 1));
    }
    let mut fresh: BTreeMap<String, i32> = BTreeMap::new();
    let mut ids = Vec::new();
    for row in &names {
        let mut out = Vec::new();
        for (i, n) in row.iter().enumerate() {
            let old = m.block_id(n).filter(|b| known.contains(b));
            if i % 2 == 0 && old.is_none() {
                let all: Vec<String> = (known.iter())
                    .map(|b| {
                        let name = m.block_names.get(b).map_or("", String::as_str);
                        format!("{name} ({b})")
                    })
                    .collect();
                return Err(p.err("subdomain_swaps", format_args!("The block '{n}' was not found within the mesh.\nBlock names (ID) in the mesh: {}", all.join(", "))));
            }
            out.push(old.or(number(n)).unwrap_or_else(|| {
                *fresh.entry(n.clone()).or_insert_with(|| {
                    next += 1;
                    next - 1
                })
            }));
        }
        ids.push(out);
    }
    let block_swaps = pairs(p, "subdomain_swaps", &ids)?;
    for from in boundary_swaps.iter().flat_map(BTreeMap::keys) {
        if !m.side_sets.contains_key(from) && !m.node_sets.contains_key(from) {
            let text = format_args!("The boundary '{from}' was not found within the mesh.");
            return Err(p.err("boundary_swaps", text));
        }
    }
    for (_, from, blocks, _) in &faces {
        if let Some(b) = blocks.iter().flatten().find(|b| !known.contains(b)) {
            let text = format_args!("The block '{b}' was not found within the mesh");
            return Err(p.err(from, text));
        }
    }

    let mut direction = match shape.path {
        Path::Straight(d) => d,
        _ => [0.0; 3],
    };
    let mut paths = Vec::new();
    for (n, &x) in m.nodes.iter().enumerate() {
        let path = shape.trace(n, x, &mut direction);
        paths.push(path.map_err(|e| e.at(&p.loc))?);
    }
    let total: usize = shape.layers.iter().sum();
    let nodes = (0..=shape.order * total)
        .map(|k| paths.iter().map(|p| p[k]).collect())
        .collect();
    let elevation: Vec<usize> = (shape.layers.iter().enumerate())
        .flat_map(|(e, &n)| std::iter::repeat_n(e, n))
        .collect();
    let swap = |maps: &[BTreeMap<i32, i32>], layer: usize, id: i32| {
        let map = elevation.get(layer).and_then(|&e| maps.get(e));
        map.and_then(|m| m.get(&id)).copied().unwrap_or(id)
    };
    let layers = Layers {
        nodes,
        block: &|l, b| swap(&block_swaps, l, b),
        boundary: &|l, b| swap(&boundary_swaps, l, b),
        flip: true,
    };
    let mut x = modify::extrude(m, &layers).map_err(|t| unfit(p, t))?;
    for (k, swaps) in integer_swaps(p, m, count)? {
        for e in 0..x.mesh.n_elems() {
            let swaps = &swaps[elevation[e / x.section]];
            if let Some(&to) = swaps.get(&m.integers[k].1[e % x.section]) {
                x.mesh.integers[k].1[e] = to;
            }
        }
    }

    // numbers of the new boundaries
    let mut named: Vec<(&str, i32)> = Vec::new();
    let mut next = boundary_id(m, "");
    for param in ["bottom_boundary", "top_boundary", "side_boundary"] {
        if let Some(n) = p.get(param) {
            let same = named.iter().find(|(other, _)| *other == n);
            let id = same.map(|s| s.1).or_else(|| m.boundary_id(n));
            named.push((n, id.unwrap_or(next)));
            next += i32::from(id.is_none());
        }
    }
    let of = |param: &str| {
        let n = p.get(param)?;
        named.iter().find(|x| x.0 == n).map(|x| x.1)
    };
    let mut free = m.side_sets.keys().last().map_or(0, |b| b + 1);
    let side = of("side_boundary");
    while side.is_some_and(|s| s == free || s == free + 1) {
        free += 1;
    }
    let mut new: Vec<(i32, Vec<(u32, u8)>)> = vec![
        (
            of("bottom_boundary").unwrap_or(free),
            x.ends(0, false).collect(),
        ),
        (
            of("top_boundary").unwrap_or(free + 1),
            x.ends(total.max(1) - 1, true).collect(),
        ),
    ];
    let mut above = 0;
    for (e, n) in shape.layers.iter().enumerate() {
        for (upper, _, blocks, sets) in &faces {
            let layer = if *upper { above + n - 1 } else { above };
            let Some((blocks, sets)) = blocks.get(e).zip(sets.get(e)) else {
                continue;
            };
            for (&b, &id) in blocks.iter().zip(sets) {
                let on = x.ends(layer, *upper).enumerate();
                let on = on.filter(|(i, _)| m.subdomain[*i] == b);
                new.push((id, on.map(|(_, s)| s).collect()));
            }
        }
        above += n;
    }
    if let Some(id) = side {
        let mut walls = Vec::new();
        for (e, others) in m.neighbors().iter().enumerate() {
            for s in (0..others.len()).filter(|&s| others[s].is_none()) {
                let to = modify::wall(m.types[e], s);
                walls.extend((0..total).map(|l| ((e + l * m.n_elems()) as u32, to)));
            }
        }
        new.push((id, walls));
    }
    let mut out = x.mesh;
    if let Some(id) = side {
        let walls = &new[new.len() - 1].1;
        let on = walls
            .iter()
            .flat_map(|&(e, s)| out.side_nodes(e as usize, s as usize));
        let on: Vec<u32> = on.collect();
        modify::add_node_set(&mut out, on, id, p.get("side_boundary").unwrap_or_default());
    }
    for (id, sides) in new {
        let set = out.side_sets.entry(id).or_default();
        set.extend(sides);
        set.sort_unstable();
        set.dedup();
    }
    let named = named.into_iter().map(|(n, id)| (id, n.to_string()));
    out.boundary_names.extend(named);
    out.block_names
        .extend(fresh.into_iter().map(|(n, id)| (id, n)));
    Ok(out)
}

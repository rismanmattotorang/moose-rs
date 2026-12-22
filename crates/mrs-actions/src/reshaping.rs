// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Mesh generators that fill the space between two curves, move nodes, separate or delete
//! elements, and extrude a boundary.

use crate::extruding::{add, centroid, cross, dot, norm, sub, times};
use crate::generators::{parsed, parsing, points, source};
use crate::mesh::{boundary_id, input};
use crate::{Reader, extruding, joining};
use mrs_core::{Error, Loc, Result};
use mrs_mesh::{self as modify, ElemType, Mesh, Point, Stitch, renumber_boundary, stitch};
use mrs_params::{InputParameters, Ty};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

pub(crate) const CLASSES: [&str; 6] = [
    "MoveNodeGenerator",
    "FillBetweenPointVectorsGenerator",
    "FillBetweenSidesetsGenerator",
    "ParsedElementDeletionGenerator",
    "BreakMeshByElementGenerator",
    "SideSetExtruderGenerator",
];

/// What the two generators that fill a gap have in common.
fn layer(p: InputParameters) -> InputParameters {
    p.def("block_id", Ty::Int, 1, "ID to be assigned to the block.")
        .def("input_boundary_1_id", Ty::Int, 10000, "Boundary ID to be assigned to the boundary defined by positions_vector_1.")
        .def("input_boundary_2_id", Ty::Int, 10000, "Boundary ID to be assigned to the boundary defined by positions_vector_2.")
        .def("begin_side_boundary_id", Ty::Int, 10000, "Boundary ID to be assigned to the boundary connecting starting points of the positions_vectors.")
        .def("end_side_boundary_id", Ty::Int, 10000, "Boundary ID to be assigned to the boundary connecting ending points of the positions_vectors.")
        .def("use_quad_elements", Ty::Bool, false, "Whether QUAD4 instead of TRI3 elements are used to construct the transition layer.")
        .def("bias_parameter", Ty::Real, 1.0, "Parameter used to set up biasing of the layers: bias_parameter > 0.0 is used as the biasing factor; bias_parameter = 0.0 activates automatic biasing based on local node density on both input boundaries.")
        .range("bias_parameter", "bias_parameter>=0")
        .def("gaussian_sigma", Ty::Real, 3.0, "Gaussian parameter used to smoothen local node density for automatic biasing; this parameter is not used if other biasing option is selected.")
        .range("gaussian_sigma", "gaussian_sigma>0.0")
}

pub(crate) fn schema(class: &str) -> Option<InputParameters> {
    Some(match class {
        "MoveNodeGenerator" => input()
            .req("node_id", Ty::Ints, "Id of modified node")
            .opt("new_position", Ty::Reals, "New position in vector space")
            .opt("shift_position", Ty::Reals, "Shifts to apply to the position in vector space"),
        "FillBetweenPointVectorsGenerator" => layer(source())
            .req("positions_vector_1", Ty::Reals, "Array of the node positions of the first boundary.")
            .req("positions_vector_2", Ty::Reals, "Array of the node positions of the second boundary.")
            .req("num_layers", Ty::Uint, "Layers of elements for transition.")
            .range("num_layers", "num_layers>0"),
        "FillBetweenSidesetsGenerator" => layer(source())
            .req("input_mesh_1", Ty::Str, "The input mesh that contains boundary_1")
            .req("input_mesh_2", Ty::Str, "The input mesh that contains boundary_2")
            .req("boundary_1", Ty::Strs, "the first boundary that needs to be connected.")
            .req("boundary_2", Ty::Strs, "the second boundary that needs to be connected.")
            .def("mesh_1_shift", Ty::Point, "0 0 0", "Translation vector to be applied to input_mesh_1")
            .def("mesh_2_shift", Ty::Point, "0 0 0", "Translation vector to be applied to input_mesh_2")
            .req("num_layers", Ty::Uint, "Number of layers of elements created between the boundaries.")
            .range("num_layers", "num_layers>0")
            .def("keep_inputs", Ty::Bool, true, "Whether to output the input meshes stitched with the transition layer connector."),
        "ParsedElementDeletionGenerator" => parsing(input())
            .req("expression", Ty::Str, "Expression to evaluate to decide whether an element should be deleted")
            .opt("new_boundary", Ty::Str, "optional boundary name to assign to the cut surface")
            .def("delete_exteriors", Ty::Bool, true, "Whether to delete lower-d elements whose interior parents are deleted"),
        "BreakMeshByElementGenerator" => input()
            .def("subdomains", Ty::Ints, "", "The list of subdomain IDs to explode.  Leave unset to explode all subdomains.")
            .def("interface_name", Ty::Str, "element_boundaries", "The boundary name containing all broken element-element interfaces.")
            .def("interface_sides", Ty::Uint, 1, "Whether to add no interface boundary, a 1-sided boundary (facing from lower to higher element id), or a 2-sided boundary")
            .range("interface_sides", "interface_sides<3"),
        "SideSetExtruderGenerator" => input()
            .req("extrusion_vector", Ty::Point, "The direction and length of the extrusion as a vector")
            .def("num_layers", Ty::Uint, 1, "The number of layers in the extruded mesh")
            .req("sideset", Ty::Str, "The sideset (boundary) that will be extruded"),
        _ => return None,
    })
}

pub(crate) fn run(r: &Reader, p: &InputParameters, inputs: Vec<Mesh>) -> Result<Mesh> {
    let mut inputs = inputs.into_iter();
    let mut m = inputs.next().unwrap_or_default();
    match p.class.as_str() {
        "MoveNodeGenerator" => move_nodes(p, &mut m)?,
        "FillBetweenPointVectorsGenerator" => {
            // MOOSE exchanges the two as well
            let ends = [
                points(p, "positions_vector_2")?,
                points(p, "positions_vector_1")?,
            ];
            let id = |n: &str| Ok::<_, Error>(p.int(n)? as i32);
            m = fill(
                p,
                ends,
                [id("input_boundary_2_id")?, id("input_boundary_1_id")?],
            )?;
        }
        "FillBetweenSidesetsGenerator" => m = between(p, m, inputs.next().unwrap_or_default())?,
        "ParsedElementDeletionGenerator" => {
            let f = parsed(p, "expression", &["x", "y", "z", "volume", "id"])?;
            let gone = (0..m.n_elems())
                .map(|e| {
                    let c = m.centroid(e);
                    f(&[c[0], c[1], c[2], volume(&m, e), e as f64]) > 0.0
                })
                .collect();
            m = delete(p, &m, gone)?;
        }
        "BreakMeshByElementGenerator" => explode(p, &mut m)?,
        _ => m = extrude_side(r, p, m)?,
    }
    Ok(m)
}

/// Size of an element, whatever its orientation.
fn volume(m: &Mesh, e: usize) -> f64 {
    let t = m.types[e];
    if t.dim() == 0 {
        return 1.0;
    }
    let x: Vec<Point> = m.elem(e).iter().map(|&n| m.nodes[n as usize]).collect();
    let rule = mrs_fe::rule(t, 4);
    let at = |(&q, &w): (&Point, &f64)| {
        let mut d = [[0.0; 3]; 3];
        for (i, x) in x.iter().enumerate() {
            let g = mrs_fe::geometric(t, i, q).1;
            for (d, g) in d.iter_mut().zip(g) {
                *d = add(*d, times(g, *x));
            }
        }
        w * match t.dim() {
            1 => norm(d[0]),
            2 => norm(cross(d[0], d[1])),
            _ => dot(cross(d[0], d[1]), d[2]).abs(),
        }
    };
    rule.points.iter().zip(&rule.weights).map(at).sum()
}

/// Deletes elements, and those of lower dimension that belong to them.
pub(crate) fn delete(p: &InputParameters, m: &Mesh, mut gone: Vec<bool>) -> Result<Mesh> {
    if p.bool("delete_exteriors")? {
        for (&e, &of) in &m.parents {
            gone[e as usize] |= gone[of as usize];
        }
    }
    if gone.iter().all(|&g| g) {
        return Err(p.obj_err("no elements are left"));
    }
    let name = p.get("new_boundary").map(str::to_string);
    let cut = name.as_deref().map(|n| (boundary_id(m, n), n));
    let out = modify::delete_elements(m, &gone, cut);
    // sides that touch each other have to go together
    let sides = |id: &i32| out.side_sets.get(id).map_or(0, Vec::len);
    if out.joined.iter().any(|(a, b)| sides(a) != sides(b)) {
        return Err(p.obj_err("Periodic boundary neighbor not found: only one side of an interface between separated blocks was deleted"));
    }
    Ok(out)
}

fn move_nodes(p: &InputParameters, m: &mut Mesh) -> Result<()> {
    if p.is_set("shift_position") == p.is_set("new_position") {
        return Err(p.obj_err("You must specify either 'shift_position' or 'new_position'! You have specified either both or none"));
    }
    let shifts = p.is_set("shift_position");
    let param = if shifts {
        "shift_position"
    } else {
        "new_position"
    };
    let (ids, to) = (p.ints("node_id")?, points(p, param)?);
    if ids.len() != to.len() {
        return Err(p.err(
            "node_id",
            format_args!("Must be the same length as '{param}'."),
        ));
    }
    for (id, x) in ids.into_iter().zip(to) {
        let node = usize::try_from(id).ok().and_then(|i| m.nodes.get_mut(i));
        let Some(node) = node else {
            return Err(p.obj_err(format_args!("A node with the ID {id} was not found.")));
        };
        *node = if shifts { add(*node, x) } else { x };
    }
    Ok(())
}

/// Piecewise linear interpolation, constant outside of the abscissae.
fn linear(x: &[f64], y: &[f64], at: f64) -> f64 {
    let last = x.len() - 1;
    if at <= x[0] {
        return y[0];
    }
    if at >= x[last] {
        return y[last];
    }
    let i = x.partition_point(|x| *x <= at).clamp(1, last) - 1;
    y[i] + (y[i + 1] - y[i]) / (x[i + 1] - x[i]) * (at - x[i])
}

/// Second derivatives of the natural cubic spline through points.
fn bend(x: &[f64], y: &[f64]) -> Vec<f64> {
    let n = x.len();
    let (mut y2, mut u) = (vec![0.0; n], vec![0.0; n]);
    for i in 1..n - 1 {
        let s = (x[i] - x[i - 1]) / (x[i + 1] - x[i - 1]);
        let q = s * y2[i - 1] + 2.0;
        y2[i] = (s - 1.0) / q;
        let d = (y[i + 1] - y[i]) / (x[i + 1] - x[i]) - (y[i] - y[i - 1]) / (x[i] - x[i - 1]);
        u[i] = (6.0 * d / (x[i + 1] - x[i - 1]) - s * u[i - 1]) / q;
    }
    y2[n - 1] = 0.0;
    for i in (0..n - 1).rev() {
        y2[i] = y2[i] * y2[i + 1] + u[i];
    }
    y2
}

fn spline(x: &[f64], y: &[f64], y2: &[f64], at: f64) -> f64 {
    let i = x.partition_point(|x| *x <= at).clamp(1, x.len() - 1) - 1;
    let h = x[i + 1] - x[i];
    let (a, b) = ((x[i + 1] - at) / h, (at - x[i]) / h);
    a * y[i] + b * y[i + 1] + ((a * a * a - a) * y2[i] + (b * b * b - b) * y2[i + 1]) * h * h / 6.0
}

/// One of the two curves of a gap, as functions of the length along it.
struct Side {
    x: [Vec<f64>; 2],
    /// Relative length at the points, and the weights of the sections between them.
    length: Vec<f64>,
    weight: Vec<f64>,
    /// Smoothed distance between points, and its second derivatives.
    spacing: Vec<f64>,
    bend: Vec<f64>,
}

impl Side {
    fn new(points: &[Point], sigma: f64) -> Self {
        let far: Vec<f64> = points.windows(2).map(|w| norm(sub(w[1], w[0]))).collect();
        let mut length = vec![0.0];
        for d in &far {
            length.push(length[length.len() - 1] + d);
        }
        let all = length[length.len() - 1];
        length.iter_mut().for_each(|l| *l /= all);
        let mean = all / far.len() as f64;
        // MOOSE subtracts unsigned numbers here, so that only sections before a point count
        let smooth = |i: usize| {
            let (mut sum, mut factors) = (0.0, 0.0);
            for (j, d) in far.iter().enumerate().take(i + 1) {
                let f = (-((i - j) as f64 - 0.5).powi(2) / 2.0 / sigma / sigma).exp();
                sum += f * d;
                factors += f;
            }
            sum / factors
        };
        let spacing: Vec<f64> = (0..points.len()).map(smooth).collect();
        Self {
            x: [0, 1].map(|k| points.iter().map(|p| p[k]).collect()),
            weight: far.iter().map(|d| d / mean).collect(),
            bend: bend(&length, &spacing),
            length,
            spacing,
        }
    }

    /// Relative lengths of `n` points that are spread as the points of the curve are.
    fn spread(&self, n: usize) -> Vec<f64> {
        let steps = self.weight.len() as f64;
        let index: Vec<f64> = (0..self.length.len()).map(|i| i as f64 / steps).collect();
        let mut out = vec![0.0];
        for j in 1..n {
            let at = |j: usize| j as f64 / (n as f64 - 1.0);
            let (from, to) = (at(j - 1), at(j));
            let first = index.partition_point(|x| *x <= from);
            let end = index.partition_point(|x| *x < to);
            let w = &self.weight;
            let step = if first == end {
                w[first - 1] / (n as f64 - 1.0)
            } else {
                let ends =
                    (index[first] - from) * w[first - 1] + (to - index[end - 1]) * w[end - 1];
                (first..end - 1).fold(ends, |s, k| s + w[k] / steps)
            };
            out.push(out[j - 1] + step);
        }
        out
    }

    fn at(&self, s: f64) -> Point {
        let [x, y] = [0, 1].map(|k| linear(&self.length, &self.x[k], s));
        [x, y, 0.0]
    }
    fn spacing(&self, s: f64) -> f64 {
        spline(&self.length, &self.spacing, &self.bend, s)
    }
}

/// Whether the quadrilateral between the ends of two curves has a sum of angles other than 360
/// degrees, so that one of them has to be turned around.
fn crossed(a: &[Point], b: &[Point]) -> bool {
    let (a0, a1, b0, b1) = (a[0], a[a.len() - 1], b[0], b[b.len() - 1]);
    let angle = |x: Point, y: Point| (dot(x, y) / norm(x) / norm(y)).acos();
    let sum = angle(sub(a1, a0), sub(b0, a0))
        + angle(sub(b1, a1), sub(a0, a1))
        + angle(sub(b0, b1), sub(a1, b1))
        + angle(sub(a0, b0), sub(b1, b0));
    // not a number if ends coincide
    !((sum - 2.0 * PI).abs() <= 1e-12)
}

/// Layers of elements between two curves in the plane z = 0, whose sides on the curves get the
/// numbers `ids`.
fn fill(p: &InputParameters, [a, mut b]: [Vec<Point>; 2], ids: [i32; 2]) -> Result<Mesh> {
    let what = format!("In {} {}, ", p.class, p.name);
    if a.iter().chain(&b).any(|x| x[2].abs() > 1e-12) {
        return Err(p.obj_err(format_args!("{what}the input vectors of points for FillBetweenPointVectorsTools::fillBetweenPointVectorsGenerator must be in XY plane.")));
    }
    if a.len() < 2 || b.len() < 2 {
        return Err(p.obj_err(format_args!("{what}the two input vectors of points for FillBetweenPointVectorsTools::fillBetweenPointVectorsGenerator must respectively contain at least two elements.")));
    }
    let quads = p.bool("use_quad_elements")?;
    if quads && a.len() != b.len() {
        return Err(p.obj_err(format_args!("{what}QUAD4 elements option can only be selected when the two input vectors of Points have the same length. In the current instance, the first vector has {} points and the second {} points", a.len(), b.len())));
    }
    if crossed(&a, &b) {
        b.reverse();
    }
    let layers = p.uint("num_layers")?;
    if layers.saturating_mul(a.len().max(b.len())) > 50_000_000 {
        return Err(p.err("num_layers", "the mesh would have more than 1e8 elements"));
    }
    let (bias, sigma) = (p.real("bias_parameter")?, p.real("gaussian_sigma")?);
    let sides = [Side::new(&a, sigma), Side::new(&b, sigma)];
    let more = (b.len() as f64 - a.len() as f64) / layers as f64;
    let mut m = Mesh::new(2);
    // the nodes of each layer
    let mut rows: Vec<std::ops::Range<u32>> = Vec::new();
    for i in 0..=layers {
        let half = if more < 0.0 { -0.5 } else { 0.5 };
        let n = (a.len() as i64 + (more * i as f64 + half) as i64) as usize;
        let first = m.nodes.len() as u32;
        for (s, t) in sides[0].spread(n).into_iter().zip(sides[1].spread(n)) {
            let (near, far) = (sides[0].at(s), sides[1].at(t));
            let ratio = if bias > 0.0 || layers == 1 {
                bias
            } else {
                (sides[1].spacing(t) / sides[0].spacing(s)).powf(1.0 / (layers as f64 - 1.0))
            };
            let part = if (ratio - 1.0).abs() <= 1e-12 || layers == 1 {
                i as f64 / layers as f64
            } else {
                (1.0 - ratio.powf(i as f64)) / (1.0 - ratio.powf(layers as f64))
            };
            m.nodes.push(add(times(part, far), times(1.0 - part, near)));
        }
        rows.push(first..m.nodes.len() as u32);
    }
    let block = p.int("block_id")? as i32;
    let begin = p.int("begin_side_boundary_id")? as i32;
    let end = p.int("end_side_boundary_id")? as i32;
    // elements by their nodes, and the sides of them that lie on a boundary
    let mut elems: Vec<(Vec<u32>, Vec<(u8, i32)>)> = Vec::new();
    let mut put = |nodes: &[u32], on: &[(u8, i32, bool)]| {
        let on = on.iter().filter(|s| s.2).map(|s| (s.0, s.1)).collect();
        elems.push((nodes.to_vec(), on));
    };
    for i in 0..layers {
        let (low, high) = (rows[i].start, rows[i + 1].start);
        let (nd, nu) = (rows[i].len() as u32 - 1, rows[i + 1].len() as u32 - 1);
        let (first, last) = (i == 0, i == layers - 1);
        if quads {
            for j in 0..nd {
                put(
                    &[low + j, high + j, high + j + 1, low + j + 1],
                    &[
                        (3, ids[0], first),
                        (1, ids[1], last),
                        (0, begin, j == 0),
                        (2, end, j == nd - 1),
                    ],
                );
            }
            continue;
        }
        let x = |n: u32| m.nodes[n as usize];
        let (mut k, mut l) = (0, 0);
        while k < nu || l < nd {
            // the shorter diagonal while there is a choice; the last triangle closes the layer
            let choice = k < nu && l < nd && k + l < nu + nd - 1;
            let up = match choice {
                true => {
                    let one = norm(sub(x(high + k), x(low + l + 1)));
                    one > norm(sub(x(high + k + 1), x(low + l))) + 1e-12
                }
                false => k < nu,
            };
            let starts = choice && k == 0 && l == 0;
            let ends = !choice && k + l == nu + nd - 1;
            if up {
                put(
                    &[high + k, low + l, high + k + 1],
                    &[(2, ids[1], last), (0, begin, starts), (1, end, ends)],
                );
                k += 1;
            } else {
                put(
                    &[high + k, low + l, low + l + 1],
                    &[(1, ids[0], first), (0, begin, starts), (2, end, ends)],
                );
                l += 1;
            }
        }
    }
    for (mut nodes, on) in elems {
        let x = |i: usize| m.nodes[nodes[i] as usize];
        let up = cross(sub(x(1), x(0)), sub(x(2), x(0)))[2] > 0.0;
        let n = nodes.len() as u8;
        if !up {
            nodes[1..].reverse();
        }
        for (s, id) in on {
            let side = (m.n_elems() as u32, if up { s } else { n - 1 - s });
            m.side_sets.entry(id).or_default().push(side);
        }
        let t = if n == 3 {
            ElemType::Tri3
        } else {
            ElemType::Quad4
        };
        m.add_elem(t, &nodes, block);
    }
    for set in m.side_sets.values_mut() {
        set.sort_unstable();
        set.dedup();
    }
    Ok(m)
}

/// The nodes of a boundary that is one open curve, in order.
fn open_curve(m: &Mesh, id: i32) -> std::result::Result<Vec<u32>, &'static str> {
    let mut left: Vec<Vec<u32>> = (m.side_sets.get(&id).into_iter().flatten())
        .map(|&(e, s)| {
            let n = m.side_nodes(e as usize, s as usize);
            // with the middle node, if there is one, between the ends
            [&n[..1], &n[2..], &n[1..2]].concat()
        })
        .collect();
    if left.is_empty() {
        return Err("The provided boundary has no sides.");
    }
    let mut chain = left.remove(0);
    let mut turned = false;
    while !left.is_empty() {
        let last = chain[chain.len() - 1];
        let from = |n: &Vec<u32>| n[0] == last;
        let to = |n: &Vec<u32>| n[n.len() - 1] == last;
        if let Some(i) = left.iter().position(from) {
            chain.extend(&left.remove(i)[1..]);
        } else if let Some(i) = left.iter().position(to) {
            chain.extend(left.remove(i).iter().rev().skip(1));
        } else if turned {
            return Err("The provided boundary is not an open single-segment boundary.");
        } else {
            turned = true;
            chain.reverse();
        }
    }
    if chain[0] != chain[chain.len() - 1] {
        return Ok(chain);
    }
    // MOOSE tells a loop that goes around the centre of the mesh from other ones
    let centre = centroid(m);
    let around = |w: &[u32]| {
        let [a, b] = [w[0], w[1]].map(|n| sub(m.nodes[n as usize], centre));
        cross(a, b)[2]
    };
    let turns: Vec<f64> = chain.windows(2).map(around).collect();
    let bounds = |f: fn(f64, f64) -> f64| turns.iter().copied().fold(turns[0], f);
    Err(match bounds(f64::min) * bounds(f64::max) < 0.0 {
        true => "The provided boundary is not an open single-segment boundary.",
        false => "The provided boundary is closed loop, which is not supported.",
    })
}

/// What MOOSE checks before any generator runs.
pub(crate) fn check(p: &InputParameters) -> Result<()> {
    if p.declares("input_mesh_1") && p.get("input_mesh_1") == p.get("input_mesh_2") {
        return Err(p.err(
            "input_mesh_2",
            "This parameter must be different from input_mesh_1.",
        ));
    }
    Ok(())
}

fn between(p: &InputParameters, one: Mesh, two: Mesh) -> Result<Mesh> {
    let mut curves = Vec::new();
    let mut meshes = [one, two];
    for (i, m) in meshes.iter_mut().enumerate() {
        if m.types.iter().any(|t| t.dim() != 2) {
            let param = format!("input_mesh_{}", i + 1);
            return Err(p.err(&param, "Only 2D meshes are supported."));
        }
        let by = p.point(&format!("mesh_{}_shift", i + 1))?;
        m.nodes.iter_mut().for_each(|x| *x = add(*x, by));
        let param = format!("boundary_{}", i + 1);
        let ids = m
            .resolve_boundaries(&p.strs(&param))
            .map_err(|e| e.at(p.loc_of(&param)))?;
        let Some((&id, others)) = ids.split_first() else {
            return Err(p.err(&param, "a boundary is needed"));
        };
        for &o in others {
            renumber_boundary(m, o, id);
        }
        let nb = m.neighbors();
        let inside = |&(e, s): &(u32, u8)| nb[e as usize][s as usize].is_some();
        if m.side_sets.get(&id).into_iter().flatten().any(inside) {
            return Err(p.err(&param, "The boundary provided is not an external boundary."));
        }
        let nodes = open_curve(m, id).map_err(|text| p.err(&param, text))?;
        let x: Vec<Point> = nodes.iter().map(|&n| m.nodes[n as usize]).collect();
        curves.push((id, x));
    }
    let keep = p.bool("keep_inputs")?;
    let mut given = Vec::new();
    for n in [
        "input_boundary_1_id",
        "input_boundary_2_id",
        "begin_side_boundary_id",
        "end_side_boundary_id",
    ] {
        given.push(p.int(n)? as i32);
    }
    let top = given.iter().max().copied().unwrap_or(0);
    let ids = if keep {
        [top + 1, top + 2]
    } else {
        [given[0], given[1]]
    };
    let mut m = fill(p, [curves[0].1.clone(), curves[1].1.clone()], ids)?;
    if keep {
        for ((other, (id, _)), here) in meshes.iter().zip(&curves).zip(ids) {
            let how = Stitch {
                relative: None,
                clear: true,
                all: true,
                all_or_nothing: false,
            };
            stitch(&mut m, other, here, *id, how).map_err(|e| e.at(&p.loc))?;
        }
    }
    Ok(m)
}

/// Gives every element its own nodes.
fn explode(p: &InputParameters, m: &mut Mesh) -> Result<()> {
    let blocks: Vec<i32> = p.ints("subdomains")?.iter().map(|&b| b as i32).collect();
    let known = m.blocks();
    if let Some(b) = blocks.iter().find(|b| !known.contains(b)) {
        return Err(p.err(
            "subdomains",
            format_args!("The block ID '{b}' was not found in the mesh"),
        ));
    }
    let (name, sides) = (p.str("interface_name")?, p.uint("interface_sides")?);
    if sides > 0 && m.boundary_id(&name).is_some() {
        return Err(p.err(
            "interface_name",
            "The specified interface name already exists in the mesh.",
        ));
    }
    let within = |e: usize| blocks.is_empty() || blocks.contains(&m.subdomain[e]);
    let mut around: BTreeMap<u32, Vec<(usize, usize)>> = BTreeMap::new();
    let mut whole = BTreeSet::new();
    for e in 0..m.n_elems() {
        for (k, &n) in m.elem(e).iter().enumerate() {
            around
                .entry(n)
                .or_default()
                .push((e, m.offsets[e] as usize + k));
            if !within(e) {
                whole.insert(n);
            }
        }
    }
    around.retain(|n, _| !whole.contains(n));
    let mut broken = Vec::new();
    for [e, s, f, t] in m.internal_sides() {
        // a common node that is divided separates the elements
        let nodes = m.side_nodes(e as usize, s as usize);
        if nodes.iter().any(|n| around.contains_key(n)) {
            broken.extend([((e, s as u8), f), ((f, t as u8), e)]);
        }
    }
    let mut copies: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    for (n, places) in &around {
        for &(_, place) in &places[1..] {
            let new = m.nodes.len() as u32;
            m.nodes.push(m.nodes[*n as usize]);
            m.conn[place] = new;
            copies.entry(*n).or_default().push(new);
        }
    }
    for set in m.node_sets.values_mut() {
        let more: Vec<u32> = set
            .iter()
            .filter_map(|n| copies.get(n))
            .flatten()
            .copied()
            .collect();
        set.extend(more);
        set.sort_unstable();
    }
    if sides > 0 {
        // the documentation of MOOSE says that one side faces the higher number; its code does
        // the opposite
        let mut list: Vec<(u32, u8)> = (broken.into_iter())
            .filter(|((e, _), f)| sides > 1 || e > f)
            .map(|(side, _)| side)
            .collect();
        list.sort_unstable();
        let id = modify::next_boundary_id(m);
        modify::add_sides(m, list, id, &name);
    }
    Ok(())
}

/// Extrudes a boundary and joins the result with the mesh, by the generators for each step.
fn extrude_side(r: &Reader, p: &InputParameters, m: Mesh) -> Result<Mesh> {
    let loc: Loc = p.loc.clone();
    let part = |class: &str, set: &[(&str, &str)]| -> Result<InputParameters> {
        let known = joining::schema(class).or_else(|| extruding::schema(class));
        let mut q = known.ok_or_else(|| Error::input(format!("no class {class}")))?;
        q.class = class.to_string();
        q.name.clone_from(&p.name);
        q.path.clone_from(&p.path);
        q.loc = loc.clone();
        for (n, v) in set {
            q.set(n, v, &loc)?;
        }
        Ok(q)
    };
    let side = p.str("sideset")?;
    let block = format!("extruded_block_{}", p.name);
    let bottom = format!("to_be_stitched_{}", p.name);
    let text = |n: &str| p.get(n).unwrap_or_default().to_string();
    let q = part(
        "LowerDBlockFromSidesetGenerator",
        &[
            ("input", "_"),
            ("new_block_name", &block),
            ("sidesets", &side),
        ],
    )?;
    let lower = joining::run(r, &q, vec![m.clone()])?;
    let q = part(
        "BlockToMeshConverterGenerator",
        &[("input", "_"), ("target_blocks", &block)],
    )?;
    let alone = joining::run(r, &q, vec![lower])?;
    let q = part(
        "MeshExtruderGenerator",
        &[
            ("input", "_"),
            ("extrusion_vector", &text("extrusion_vector")),
            ("num_layers", &text("num_layers")),
            ("bottom_sideset", &bottom),
        ],
    )?;
    let extruded = extruding::run(&q, alone, Vec::new())?;
    let q = part(
        "StitchMeshGenerator",
        &[
            (
                "inputs",
                &format!("{} {}_extruder", p.str("input")?, p.name),
            ),
            ("stitch_boundaries_pairs", &format!("{side} {bottom}")),
        ],
    )?;
    joining::run(r, &q, vec![m, extruded])
}

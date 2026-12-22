// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Meshes between the streamlines of Ringleb's flow and of rings of triangles, and the
//! conversion of triangles to quadrilaterals.

use crate::generators::source;
use crate::mesh::input;
use mrs_core::Result;
use mrs_mesh::{self as modify, ElemType, Mesh};
use mrs_params::{InputParameters, Ty};
use std::f64::consts::{FRAC_PI_2, PI};

pub(crate) const CLASSES: [&str; 3] = [
    "RinglebMeshGenerator",
    "SpiralAnnularMeshGenerator",
    "TriToQuadConverter",
];

pub(crate) fn schema(class: &str) -> Option<InputParameters> {
    Some(match class {
        "RinglebMeshGenerator" => source()
            .req("gamma", Ty::Real, "Gamma parameter")
            .req("kmax", Ty::Real, "Value of k on the inner wall.")
            .req("kmin", Ty::Real, "Value of k on the outer wall.")
            .req("num_q_pts", Ty::Int, "How many points to discretize the range q = (0.5, k) into.")
            .req("n_extra_q_pts", Ty::Int, "How many 'extra' points should be inserted in the final element *in addition to* the equispaced q points.")
            .req("num_k_pts", Ty::Int, "How many points in the range k=(kmin, kmax).")
            .def("inflow_bid", Ty::Int, 1, "The boundary id to use for the inflow")
            .def("inner_wall_bid", Ty::Int, 2, "The boundary id to use for the inner wall")
            .def("outflow_bid", Ty::Int, 3, "The boundary id to use for the outflow")
            .def("outer_wall_bid", Ty::Int, 4, "The boundary id to use for the outer wall")
            .def("triangles", Ty::Bool, false, "If true, all the quadrilateral elements will be split into triangles"),
        "SpiralAnnularMeshGenerator" => source()
            .req("inner_radius", Ty::Real, "The size of the inner circle.")
            .range("inner_radius", "inner_radius>0.")
            .req("outer_radius", Ty::Real, "The size of the outer circle. Logically, it has to be greater than inner_radius")
            .range("outer_radius", "outer_radius>0.")
            .req("nodes_per_ring", Ty::Uint, "Number of nodes on each ring.")
            .range("nodes_per_ring", "nodes_per_ring>5")
            .def("use_tri6", Ty::Bool, false, "Generate mesh of TRI6 elements instead of TRI3 elements.")
            .req("num_rings", Ty::Uint, "The number of rings.")
            .range("num_rings", "num_rings>1")
            .def("cylinder_bid", Ty::Int, 1, "The boundary id to use for the cylinder (inner circle)")
            .def("exterior_bid", Ty::Int, 2, "The boundary id to use for the exterior (outer circle)")
            // not used upstream either
            .ignored(&["initial_delta_r"]),
        "TriToQuadConverter" => input()
            .def("algorithm", Ty::Enum("SUBDIVISION RECOMBINE"), "RECOMBINE", "The algorithm used to build the quadrilaterals. 'SUBDIVISION' splits every triangle into three quadrilaterals. 'RECOMBINE' merges pairs of adjacent triangles into quadrilaterals.")
            .def("eta_min", Ty::Real, 0.3, "'RECOMBINE' algorithm only: the quality score eta = 1 - (2 / pi) max_k |pi / 2 - alpha_k| of the quadrilateral, in which alpha_k are its four internal angles, that a pair of adjacent triangles must reach to be merged.")
            .range("eta_min", "eta_min > 0 & eta_min <= 1")
            .def("tri_subdomain_name_suffix", Ty::Str, "tri", "'RECOMBINE' algorithm only: the triangles which could not be merged are moved out of each subdomain into a new subdomain named after it, with an underscore and this suffix appended.")
            .def("all_quad", Ty::Bool, false, "'RECOMBINE' algorithm only: whether the triangles that could not be merged are eliminated so that the converted mesh consists exclusively of quadrilaterals."),
        _ => return None,
    })
}

pub(crate) fn run(p: &InputParameters, inputs: Vec<Mesh>) -> Result<Mesh> {
    match p.class.as_str() {
        "RinglebMeshGenerator" => ringleb(p),
        "SpiralAnnularMeshGenerator" => rings(p),
        _ => to_quads(p, inputs.into_iter().next().unwrap_or_default()),
    }
}

fn count(p: &InputParameters, name: &str, least: usize) -> Result<usize> {
    usize::try_from(p.int(name)?)
        .ok()
        .filter(|n| *n >= least)
        .ok_or_else(|| p.err(name, format_args!("must be at least {least}")))
}

/// Adds boundaries with their names.
fn name(p: &InputParameters, m: &mut Mesh, sides: [(&str, &str, Vec<(u32, u8)>); 4]) -> Result<()> {
    for (param, name, sides) in sides {
        if !param.is_empty() {
            let id = p.int(param)? as i32;
            m.side_sets.entry(id).or_default().extend(sides);
            m.boundary_names.insert(id, name.into());
        }
    }
    Ok(())
}

fn ringleb(p: &InputParameters) -> Result<Mesh> {
    let (gamma, max, min) = (p.real("gamma")?, p.real("kmax")?, p.real("kmin")?);
    if max <= min {
        return Err(p.obj_err("RinglebMesh: kmax must be greater than kmin"));
    }
    let (even, extra) = (count(p, "num_q_pts", 2)?, count(p, "n_extra_q_pts", 0)?);
    let lines = count(p, "num_k_pts", 2)?;
    let half = even + extra;
    let mut m = Mesh::new(2);
    for i in 0..lines {
        let k = min + i as f64 * ((max - min) / (lines - 1) as f64);
        let mut q: Vec<f64> = (0..even)
            .map(|j| 0.5 + j as f64 * ((k - 0.5) / (even - 1) as f64))
            .collect();
        for j in even..half {
            q.insert(j - 1, 0.3 * q[j - 2] + 0.7 * q[j - 1]);
        }
        let at = |q: f64| {
            let a = (1.0 - ((gamma - 1.0) / 2.0) * q.powi(2)).sqrt();
            let rho = a.powf(2.0 / (gamma - 1.0));
            let j = 1.0 / a + 1.0 / (3.0 * a.powi(3)) + 1.0 / (5.0 * a.powi(5))
                - 0.5 * ((1.0 + a) / (1.0 - a)).ln();
            let x = 0.5 / rho * (2.0 / k / k - 1.0 / q / q) - 0.5 * j;
            [
                x,
                1.0 / (k * rho * q) * (1.0 - q * q / k / k).max(0.0).sqrt(),
            ]
        };
        // the tip of a streamline belongs to both halves and is one node
        for &q in &q[..half - 1] {
            let [x, y] = at(q);
            m.nodes.push([x, y, 0.0]);
        }
        for &q in q.iter().rev() {
            let [x, y] = at(q);
            m.nodes.push([x, -y, 0.0]);
        }
    }
    let row = 2 * half - 1;
    let [mut inner, mut outer, mut inflow, mut outflow] = [const { Vec::new() }; 4];
    for i in 0..lines - 1 {
        for j in 0..row - 1 {
            let e = m.n_elems() as u32;
            let n = |i: usize, j: usize| (i * row + j) as u32;
            let quad = [n(i, j), n(i, j + 1), n(i + 1, j + 1), n(i + 1, j)];
            m.add_elem(ElemType::Quad4, &quad, 0);
            if i == 0 {
                outer.push((e, 0));
            }
            if i == lines - 2 {
                inner.push((e, 2));
            }
            if j == 0 {
                inflow.push((e, 3));
            }
            if j == row - 2 {
                outflow.push((e, 1));
            }
        }
    }
    let sides = [
        ("inflow_bid", "inflow", inflow),
        ("outflow_bid", "outflow", outflow),
        ("inner_wall_bid", "inner_wall", inner),
        ("outer_wall_bid", "outer_wall", outer),
    ];
    name(p, &mut m, sides)?;
    if p.bool("triangles")? {
        m = modify::simplices(&m)?;
    }
    Ok(m)
}

fn rings(p: &InputParameters) -> Result<Mesh> {
    let (inner, outer) = (p.real("inner_radius")?, p.real("outer_radius")?);
    if outer <= inner {
        return Err(p.obj_err("SpiralAnnularMesh: outer_radius must be greater than inner_radius"));
    }
    let (around, layers) = (p.uint("nodes_per_ring")?, p.uint("num_rings")?);
    let mut width = 2.0 * PI * inner / around as f64;
    // the ratio of the widths of successive rings
    let mut bias: f64 = 1.1;
    let n = layers as f64;
    let newton = |a: f64| {
        let f = (1.0 - a.powf(n)) / (1.0 - a) - (outer - inner) / width;
        let df = (-n * (1.0 - a) * a.powf(n - 1.0) + (1.0 - a.powf(n))) / (1.0 - a).powi(2);
        (f, df)
    };
    let (mut f, mut df) = newton(bias);
    let mut steps = 1;
    while f.abs() > 1e-9 && steps <= 25 {
        bias -= f / df;
        (f, df) = newton(bias);
        steps += 1;
    }
    if steps > 25 || !f.is_finite() {
        return Err(p.obj_err("Newton iteration failed to converge (more than 25 iterations)."));
    }
    let mut m = Mesh::new(2);
    let mut radius = inner;
    for r in 0..=layers {
        let mut angle = if r % 2 == 0 { 0.0 } else { PI / around as f64 };
        for _ in 0..around {
            m.nodes
                .push([radius * angle.cos(), radius * angle.sin(), 0.0]);
            angle += 2.0 * PI / around as f64;
        }
        radius += width;
        width *= bias;
    }
    let (mut inside, mut outside) = (Vec::new(), Vec::new());
    for r in 0..layers {
        let node = |up: usize, n: usize| ((r + up) * around + n % around) as u32;
        // the triangles with a side on the inner ring, then those with one on the outer ring
        let [odd, even] = [r % 2, 1 - r % 2];
        for n in 0..around {
            if r == 0 {
                inside.push((m.n_elems() as u32, 2));
            }
            let nodes = [node(0, n), node(1, n + odd), node(0, n + 1)];
            m.add_elem(ElemType::Tri3, &nodes, 0);
        }
        for n in 0..around {
            if r == layers - 1 {
                outside.push((m.n_elems() as u32, 0));
            }
            let nodes = [node(1, n), node(1, n + 1), node(0, n + even)];
            m.add_elem(ElemType::Tri3, &nodes, 0);
        }
    }
    let none = || ("", "", Vec::new());
    let sides = [
        ("cylinder_bid", "cylinder", inside),
        ("exterior_bid", "exterior", outside),
        none(),
        none(),
    ];
    name(p, &mut m, sides)?;
    if !p.bool("use_tri6")? {
        return Ok(m);
    }
    m = modify::second_order(&m);
    // the middle of the side along a ring moves onto the ring
    for e in 0..m.n_elems() {
        let v = m.elem(e).to_vec();
        let x = |i: usize| m.nodes[v[i] as usize];
        let size = |i: usize| x(i)[0].hypot(x(i)[1]);
        let apart = |s: usize| (size(s) - size((s + 1) % 3)).abs();
        let s = (0..3).min_by(|a, b| apart(*a).total_cmp(&apart(*b)));
        let s = s.unwrap_or(0);
        let [a, b] = [s, (s + 1) % 3].map(|i| x(i)[1].atan2(x(i)[0]));
        let mut angle = 0.5 * (a + b);
        if a * b < 0.0 && a.abs() > FRAC_PI_2 && b.abs() > FRAC_PI_2 {
            angle += PI;
        }
        let r = size(s);
        m.nodes[v[3 + s] as usize] = [r * angle.cos(), r * angle.sin(), 0.0];
    }
    Ok(m)
}

fn to_quads(p: &InputParameters, m: Mesh) -> Result<Mesh> {
    let (all, param) = (p.bool("all_quad")?, "tri_subdomain_name_suffix");
    let divides = p.option("algorithm")? == "SUBDIVISION";
    if all && divides {
        return Err(p.err(
            "all_quad",
            "The 'all_quad' option is only available with the 'RECOMBINE' algorithm.",
        ));
    }
    if all && p.is_set(param) {
        return Err(p.err(
            "all_quad",
            "The 'all_quad' option leaves no triangle for 'tri_subdomain_name_suffix' to name.",
        ));
    }
    if let Some(e) = m.types.iter().position(|t| *t != ElemType::Tri3) {
        let kind = format!("{:?}", m.types[e]).to_uppercase();
        return Err(p.err("input", format_args!("Element {e} is a {kind} element. Only meshes consisting exclusively of TRI3 elements are supported.")));
    }
    if let Some(n) = m.nodes.iter().position(|x| x[2].abs() > 1e-12) {
        return Err(p.err(
            "input",
            format_args!(
                "Node {n} is at z = {}. Only meshes in the XY plane are supported.",
                m.nodes[n][2]
            ),
        ));
    }
    if divides {
        return Ok(modify::subdivide(&m));
    }
    let mut out = modify::merge(&m, p.real("eta_min")?);
    if all {
        return Ok(modify::subdivide(&out));
    }
    // each block of remaining triangles gets a number of its own; upstream one number less is
    // in use for a while
    let mut next = m.subdomain.iter().max().map_or(0, |b| b + 2);
    for b in m.blocks() {
        let left = (0..out.n_elems()).filter(|&e| out.types[e] == ElemType::Tri3);
        let left: Vec<usize> = left.filter(|&e| out.subdomain[e] == b).collect();
        if left.is_empty() {
            continue;
        }
        let old = m.block_names.get(&b).filter(|n| !n.is_empty());
        let old = old.cloned().unwrap_or_else(|| b.to_string());
        let name = format!("{old}_{}", p.str(param)?);
        if out.block_id(&name).is_some() {
            return Err(p.err(param, format_args!("The subdomain name '{name}' that this suffix gives the unmerged triangles of subdomain {b} already exists in the mesh.")));
        }
        left.into_iter().for_each(|e| out.subdomain[e] = next);
        out.block_names.insert(next, name);
        next += 1;
    }
    Ok(out)
}

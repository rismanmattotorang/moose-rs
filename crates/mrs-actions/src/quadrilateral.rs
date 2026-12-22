// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Mesh generators for a single quadrilateral: with curved edges, or divided into the patches of
//! MacNeal and Harder; and such patches of a box.

use crate::extruding::{add, dot, norm, sub, times};
use crate::generators::{points, source};
use mrs_core::Result;
use mrs_expr::Expr;
use mrs_mesh::{ElemType, Mesh, Point};
use mrs_params::{InputParameters, Ty};
use std::f64::consts::PI;

pub(crate) const CLASSES: [&str; 2] = ["TransfiniteMeshGenerator", "ExamplePatchMeshGenerator"];
const EDGES: Ty = Ty::Enum("LINE=1 CIRCARC=2 DISCRETE=3 PARSED=4");

pub(crate) fn schema(class: &str) -> Option<InputParameters> {
    Some(match class {
        "TransfiniteMeshGenerator" => source()
            .req("corners", Ty::Reals, "The x,y,z positions of the nodes")
            .req("bottom_type", EDGES, "type of the bottom (y) boundary")
            .req("top_type", EDGES, "type of the top (y) boundary")
            .req("left_type", EDGES, "type of the left (x) boundary")
            .req("right_type", EDGES, "type of the right (x) boundary")
            .req("nx", Ty::Uint, "Number of nodes on horizontal edges, including corners")
            .req("ny", Ty::Uint, "Number of Nodes on vertical edges, including corners")
            .def("bottom_parameter", Ty::Str, "", "Bottom side support parameter")
            .def("top_parameter", Ty::Str, "", "Top side support parameter")
            .def("left_parameter", Ty::Str, "", "Left side support parameter")
            .def("right_parameter", Ty::Str, "", "Right side support parameter")
            .def("bias_x", Ty::Real, 1.0, "The amount by which to grow (or shrink) the cells in the x-direction.")
            .range("bias_x", "bias_x>=1.0 & bias_x<=2")
            .def("bias_y", Ty::Real, 1.0, "The amount by which to grow (or shrink) the cells in the y-direction.")
            .range("bias_y", "bias_y>=1.0 & bias_y<=2")
            .ignored(&["enable_jit", "enable_ad_cache", "enable_auto_optimize", "disable_fpoptimizer"])
            .only(&[("epsilon", "0"), ("evalerror_behavior", "nan")]),
        "ExamplePatchMeshGenerator" => source()
            .def("dim", Ty::Enum("2=2 3=3"), 2, "The dimension of the mesh to be generated. Patch meshes are only valid in 2 or 3 dimensions.")
            .def("elem_type", Ty::Enum("QUAD4 QUAD8 HEX8 HEX20"), "QUAD4", "The type of element from libMesh to generate (default: linear element for requested dimension)")
            .def("x_length", Ty::Real, 0.24, "Length of the domain in the x direction.")
            .def("y_length", Ty::Real, 0.12, "Length of the domain in the y direction.")
            .def("z_length", Ty::Real, 0.0, "Length of the domain in the z direction.")
            .def("x_offset", Ty::Real, 0.0, "Offset of the Cartesian origin in the x direction.")
            .def("y_offset", Ty::Real, 0.0, "Offset of the Cartesian origin in the y direction.")
            .def("z_offset", Ty::Real, 0.0, "Offset of the Cartesian origin in the z direction."),
        _ => return None,
    })
}

pub(crate) fn run(p: &InputParameters) -> Result<Mesh> {
    match p.class.as_str() {
        "TransfiniteMeshGenerator" => transfinite(p),
        _ => patches(p),
    }
}

/// Relative positions of `n` points whose distances grow by a factor.
fn spread(n: usize, bias: f64) -> Vec<f64> {
    if bias == 1.0 {
        return (0..n).map(|i| i as f64 * (1.0 / (n - 1) as f64)).collect();
    }
    let first = (1.0 - bias) / (1.0 - bias.powi(n as i32 - 1));
    let mut out = vec![0.0];
    for i in 1..n {
        out.push(out[i - 1] + first * bias.powi(i as i32 - 1));
    }
    out
}

/// Points at relative positions `at` of the edge from `a` to `b`.
fn edge(
    p: &InputParameters,
    name: &str,
    [a, b]: [Point; 2],
    outward: Point,
    at: &[f64],
) -> Result<Vec<Point>> {
    let param = format!("{name}_parameter");
    let text = p.str(&param)?;
    let numbers = |t: &str, by: char| -> Result<Vec<f64>> {
        t.split(by)
            .map(str::trim)
            .filter(|w| !w.is_empty())
            .map(|w| {
                w.parse()
                    .map_err(|_| p.err(&param, format_args!("'{w}' is not a number")))
            })
            .collect()
    };
    let out: Vec<Point> = match p.option(&format!("{name}_type"))?.as_str() {
        "LINE" => at
            .iter()
            .map(|&r| add(times(1.0 - r, a), times(r, b)))
            .collect(),
        "CIRCARC" => {
            let given = numbers(&text, ';')?;
            let third = match given[..] {
                [height] => middle(a, b, height, outward),
                [x, y, z] => [x, y, z],
                _ => {
                    return Err(p.err(
                        &param,
                        "an arc needs a height or the three coordinates of a point",
                    ));
                }
            };
            arc(a, b, third, at).ok_or_else(|| {
                p.err(
                    &param,
                    "The point provided cannot generate an arc circle on the edge specified",
                )
            })?
        }
        "DISCRETE" => {
            let rows: Vec<&str> = text.lines().filter(|l| !l.trim().is_empty()).collect();
            if rows.len() != at.len() {
                return Err(p.err(&param, "DISCRETE: the number of discrete points does not match the number of points on theopposite edge."));
            }
            let mut out = Vec::new();
            for r in rows {
                match numbers(r, ' ')?[..] {
                    [x, y, z] => out.push([x, y, z]),
                    _ => return Err(p.err(&param, "a point has three coordinates")),
                }
            }
            out
        }
        _ => {
            let Some((x, y)) = text.split_once(';') else {
                return Err(p.err(
                    &param,
                    "a curve needs two expressions of 'r', separated by ';'",
                ));
            };
            let read = |t: &str| Expr::parse(t, &["r"]).map_err(|e| p.err(&param, e));
            let (x, y) = (read(x)?, read(y.split(';').next().unwrap_or_default())?);
            at.iter()
                .map(|&r| [x.eval(&[r][..]), y.eval(&[r][..]), 0.0])
                .collect()
        }
    };
    // MOOSE checks this in builds for debugging only
    for (x, corner) in [(out[0], a), (out[at.len() - 1], b)] {
        let far = norm(sub(x, corner));
        if far.is_nan() || far > 1e-6 * norm(sub(b, a)) {
            return Err(p.err(
                &param,
                format_args!("the {name} edge does not end at the corners"),
            ));
        }
    }
    Ok(out)
}

/// The point above the middle of an edge at a given height, which is negative inwards.
fn middle(a: Point, b: Point, height: f64, outward: Point) -> Point {
    let half = [(a[0] + b[0]) / 2.0, (a[1] + b[1]) / 2.0, 0.0];
    let d = sub(b, a);
    if d[0].abs() < 1e-15 || d[1].abs() < 1e-15 {
        return add(half, times(height, outward));
    }
    // along the line through the middle that is orthogonal to the edge
    let m = -d[0] / d[1];
    let x = height.abs() * (m * m + 1.0).sqrt() / (m * m + 1.0);
    let sign = if height >= 0.0 { 1.0 } else { -1.0 };
    let x = if sign * (outward[0] + m * outward[1]) >= 0.0 {
        x
    } else {
        -x
    };
    add(half, [x, x * m, 0.0])
}

/// Points of the arc from `a` to `b` through `c`, which lies above the middle.
fn arc(a: Point, b: Point, c: Point, at: &[f64]) -> Option<Vec<Point>> {
    let (chord, side) = (sub(a, b), sub(c, a));
    let rise = (dot(side, side) - dot(chord, chord) / 4.0).sqrt();
    let radius = dot(chord, chord) / 8.0 / rise + rise / 2.0;
    let plane = |x: Point| x[0] * x[0] + x[1] * x[1];
    let (a1, a2) = (2.0 * (c[0] - a[0]), 2.0 * (c[1] - a[1]));
    let (b1, b2) = (2.0 * (c[0] - b[0]), 2.0 * (c[1] - b[1]));
    let (va, vb) = (plane(c) - plane(a), plane(c) - plane(b));
    let y = (a1 * vb - va * b1) / (a1 * b2 - a2 * b1);
    let centre = [(va - y * a2) / a1, y, 0.0];
    let (from, to) = (sub(a, centre), sub(b, centre));
    let mut start = from[1].atan2(from[0]);
    let mut end = to[1].atan2(to[0]);
    if start < 0.0 {
        start += 2.0 * PI;
    }
    if (end - start).abs() > PI {
        end = start + (dot(from, to) / norm(from) / norm(to)).acos();
    }
    let on = |&r: &f64| {
        let t = start + (end - start) * r;
        [
            centre[0] + radius * t.cos(),
            centre[1] + radius * t.sin(),
            0.0,
        ]
    };
    let all: Vec<Point> = at.iter().map(on).collect();
    all.iter().flatten().all(|x| x.is_finite()).then_some(all)
}

fn transfinite(p: &InputParameters) -> Result<Mesh> {
    let corners = points(p, "corners")?;
    let [v00, v10, v11, v01] = corners[..] else {
        return Err(p.err("corners", "four corners are needed"));
    };
    let (nx, ny) = (p.uint("nx")?, p.uint("ny")?);
    for (n, v) in [("nx", nx), ("ny", ny)] {
        if v < 2 {
            return Err(p.err(n, "A minimum of 2 points is needed on each edge, i.e. the user needs to consider edge vertices as well."));
        }
    }
    if nx.saturating_mul(ny) > 100_000_000 {
        return Err(p.obj_err("the mesh would have more than 1e8 nodes"));
    }
    let xs = spread(nx, p.real("bias_x")?);
    let ys = spread(ny, p.real("bias_y")?);
    let bottom = edge(p, "bottom", [v00, v10], [0.0, -1.0, 0.0], &xs)?;
    let top = edge(p, "top", [v01, v11], [0.0, 1.0, 0.0], &xs)?;
    let left = edge(p, "left", [v00, v01], [-1.0, 0.0, 0.0], &ys)?;
    let right = edge(p, "right", [v10, v11], [1.0, 0.0, 0.0], &ys)?;
    let mut m = Mesh::new(2);
    for (i, &r) in xs.iter().enumerate() {
        for (j, &s) in ys.iter().enumerate() {
            let (q, t) = (1.0 - r, 1.0 - s);
            m.nodes.push(std::array::from_fn(|k| {
                r * right[j][k] + q * left[j][k] + t * bottom[i][k] + s * top[i][k]
                    - q * t * v00[k]
                    - q * s * v01[k]
                    - r * t * v10[k]
                    - r * s * v11[k]
            }));
        }
    }
    let node = |i: usize, j: usize| (j + i * ny) as u32;
    for i in 0..nx - 1 {
        for j in 0..ny - 1 {
            let e = m.n_elems() as u32;
            let conn = [
                node(i, j),
                node(i + 1, j),
                node(i + 1, j + 1),
                node(i, j + 1),
            ];
            m.add_elem(ElemType::Quad4, &conn, 0);
            for (side, on) in [j == 0, i == nx - 2, j == ny - 2, i == 0]
                .into_iter()
                .enumerate()
            {
                if on {
                    m.side_sets
                        .entry(side as i32)
                        .or_default()
                        .push((e, side as u8));
                }
            }
        }
    }
    for (i, n) in ["bottom", "right", "top", "left"].into_iter().enumerate() {
        m.boundary_names.insert(i as i32, n.into());
    }
    m.node_sets_from_side_sets();
    Ok(m)
}

/// A quadrilateral or a box, divided into one element for each side and one in the middle.
fn patches(p: &InputParameters) -> Result<Mesh> {
    let solid = p.option("dim")? == "3";
    let kind = match solid && !p.is_set("elem_type") {
        true => "HEX8".to_string(),
        false => p.option("elem_type")?,
    };
    let mut length = [0.0; 3];
    for (l, n) in length.iter_mut().zip(["x_length", "y_length", "z_length"]) {
        *l = p.real(n)?;
        if *l <= 0.0 && n != "z_length" {
            return Err(p.err(n, "Must be greater than zero"));
        }
        if solid && !p.is_set(n) {
            // the unit cube
            *l = 1.0;
        }
    }
    if solid != kind.starts_with("HEX") {
        return Err(p.err(
            "elem_type",
            match solid {
                true => "Must be HEX8 or HEX20 for 3-dimensional meshes.",
                false => "Must be QUAD4 or QUAD8 for 2-dimensional meshes.",
            },
        ));
    }
    if !solid && length[2] != 0.0 {
        return Err(p.err("z_length", "Must be zero for 2-dimensional meshes"));
    }
    if solid && length[2] <= 0.0 {
        return Err(p.err(
            "z_length",
            "Must be greater than zero for 3-dimensional meshes",
        ));
    }
    let origin = [
        p.real("x_offset")?,
        p.real("y_offset")?,
        p.real("z_offset")?,
    ];
    const FLAT: [[f64; 2]; 4] = [
        [1.0 / 6.0, 1.0 / 6.0],
        [3.0 / 4.0, 1.0 / 4.0],
        [2.0 / 3.0, 2.0 / 3.0],
        [1.0 / 3.0, 2.0 / 3.0],
    ];
    const INNER: [Point; 8] = [
        [0.249, 0.342, 0.192],
        [0.826, 0.288, 0.288],
        [0.850, 0.649, 0.263],
        [0.273, 0.750, 0.230],
        [0.320, 0.186, 0.643],
        [0.677, 0.305, 0.683],
        [0.788, 0.693, 0.644],
        [0.165, 0.745, 0.702],
    ];
    let n = if solid { 8 } else { 4 };
    let corner = |i: usize| {
        [
            f64::from([1, 2].contains(&(i % 4))),
            f64::from(i % 4 > 1),
            (i / 4) as f64,
        ]
    };
    let inner = |i: usize| {
        if solid {
            INNER[i]
        } else {
            [FLAT[i][0], FLAT[i][1], 0.0]
        }
    };
    let place = |x: Point| std::array::from_fn(|k| origin[k] + x[k] * length[k]);
    let mut m = Mesh::new(if solid { 3 } else { 2 });
    m.nodes.extend((0..n).map(|i| place(corner(i))));
    m.nodes.extend((0..n).map(|i| place(inner(i))));
    // edges in the order in which MOOSE numbers their middle nodes
    let ring = |from: u32| (0..4).map(move |i| (from + i, from + (i + 1) % 4));
    let mut edges: Vec<(u32, u32)> = Vec::new();
    if solid {
        for from in [0, 8] {
            edges.extend(ring(from));
            edges.extend(ring(from + 4));
            edges.extend((0..4).map(|i| (from + i, from + i + 4)));
        }
        edges.extend((0..8).map(|i| (i, i + 8)));
    } else {
        edges.extend(ring(0));
        edges.extend((0..4).map(|i| (i, i + 4)));
        edges.extend(ring(4));
    }
    let (t, cells, names): (_, &[&[u32]], &[&str]) = if solid {
        let cells: &[&[u32]] = &[
            &[12, 13, 14, 15, 4, 5, 6, 7],
            &[8, 9, 13, 12, 0, 1, 5, 4],
            &[8, 12, 15, 11, 0, 4, 7, 3],
            &[9, 10, 14, 13, 1, 2, 6, 5],
            &[10, 11, 15, 14, 2, 3, 7, 6],
            &[8, 11, 10, 9, 0, 3, 2, 1],
            &[8, 9, 10, 11, 12, 13, 14, 15],
        ];
        let t = if kind == "HEX8" {
            ElemType::Hex8
        } else {
            ElemType::Hex20
        };
        (
            t,
            cells,
            &["front", "bottom", "left", "right", "top", "back"],
        )
    } else {
        let cells: &[&[u32]] = &[
            &[0, 1, 5, 4],
            &[1, 2, 6, 5],
            &[2, 3, 7, 6],
            &[3, 0, 4, 7],
            &[4, 5, 6, 7],
        ];
        let t = if kind == "QUAD4" {
            ElemType::Quad4
        } else {
            ElemType::Quad8
        };
        (t, cells, &["bottom", "right", "top", "left"])
    };
    // the edges of an element by its corners
    let own: &[(usize, usize)] = match solid {
        true => &[
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 0),
            (0, 4),
            (1, 5),
            (2, 6),
            (3, 7),
            (4, 5),
            (5, 6),
            (6, 7),
            (7, 4),
        ],
        false => &[(0, 1), (1, 2), (2, 3), (3, 0)],
    };
    let first = m.nodes.len() as u32;
    if !t.is_linear() {
        for &(a, b) in &edges {
            let mean = times(0.5, add(m.nodes[a as usize], m.nodes[b as usize]));
            m.nodes.push(mean);
        }
    }
    for (e, c) in cells.iter().enumerate() {
        let mut conn = c.to_vec();
        if !t.is_linear() {
            conn.extend(own.iter().map(|&(i, j)| {
                let is = |x: &(u32, u32)| *x == (c[i], c[j]) || *x == (c[j], c[i]);
                first + edges.iter().position(is).unwrap_or(0) as u32
            }));
        }
        m.add_elem(t, &conn, e as i32 + 1);
        if let Some(name) = names.get(e) {
            let side = if solid { 5 } else { 0 };
            m.side_sets.insert(e as i32 + 1, vec![(e as u32, side)]);
            m.boundary_names.insert(e as i32 + 1, name.to_string());
        }
    }
    let corners: &[&str] = match solid {
        true => &[
            "bottom_back_left",
            "bottom_back_right",
            "top_back_right",
            "top_back_left",
            "bottom_front_left",
            "bottom_front_right",
            "top_front_right",
            "top_front_left",
        ],
        false => &["bottom_left", "bottom_right", "top_right", "top_left"],
    };
    m.node_sets_from_side_sets();
    for (i, name) in corners.iter().enumerate() {
        mrs_mesh::add_node_set(&mut m, vec![i as u32], i as i32 + 100, name);
    }
    Ok(m)
}

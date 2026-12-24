// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.
//! Vector postprocessors, ported from `framework/src/vectorpostprocessors`, and the
//! postprocessors, function and auxiliary kernel that read their columns.

use crate::build::{Base, Build, Builder, Class};
use crate::functions::{Function, FunctionRef};
use crate::layered::{none, points, points_file};
use crate::postprocessors::{General, Postprocessor};
use crate::user::{Column, Held, Spatial, SpatialRef, UserObject, World, user};
use crate::{Aux, Coupled, Ctx, PpRef, Prop, Qp};
use mrs_core::{Error, Result};
use mrs_mesh::Point;
use mrs_params::{InputParameters, Ty};
use std::sync::Arc;

type R = Result<Postprocessor>;

/// Columns that are known from the input.
struct Fixed(Vec<(String, Vec<f64>)>);
impl UserObject for Fixed {
    fn run(&self, _: &dyn World, _: &mut Held) -> Result<()> {
        Ok(())
    }
    fn start(&self) -> Held {
        Held {
            columns: self.0.clone(),
            ..Held::default()
        }
    }
}

fn p_constant() -> InputParameters {
    none()
        .def("vector_names", Ty::Strs, "value", "Names of the column vectors in this object")
        .req("value", Ty::Str, "Vector values this object will have. Leading dimension must be equal to leading dimension of vector_names parameter.")
}
fn constant(b: &mut Build) -> R {
    let names = b.p.strs("vector_names");
    let text = b.p.str("value")?;
    let rows: Vec<&str> = text.split(';').collect();
    if rows.len() != names.len() {
        return Err(b.p.err(
            "value",
            "Leading dimension must be equal to leading dimension of vector_names parameter.",
        ));
    }
    let number = |w: &str| {
        w.parse()
            .map_err(|_| b.p.err("value", format_args!("cannot convert '{w}'")))
    };
    let columns = (names.into_iter().zip(rows))
        .map(|(n, r)| Ok((n, r.split_whitespace().map(number).collect::<Result<_>>()?)))
        .collect::<Result<_>>()?;
    Ok(Postprocessor::User(Box::new(Fixed(columns))))
}
fn empty(_: &mut Build) -> R {
    Ok(Postprocessor::User(Box::new(Fixed(vec![]))))
}
fn p_late() -> InputParameters {
    none().req(
        "value",
        Ty::Reals,
        "The vector value this object will have.",
    )
}
fn late(b: &mut Build) -> R {
    let v = b.p.reals("value")?;
    user(move |w, held| {
        if w.ctx().step == 1 {
            held.set(vec![("value", v.clone())]);
        }
        Ok(())
    })
}

fn p_csv() -> InputParameters {
    none()
        .req("csv_file", Ty::Str, "The name of the CSV file to read. Currently, with the exception of the header row, only numeric values are supported.")
        .opt("header", Ty::Bool, "When true it is assumed that the first row contains column headers, these headers are used as the VectorPostprocessor vector names.")
        .opt("delimiter", Ty::Str, "The column delimiter.")
        .def("ignore_empty_lines", Ty::Bool, true, "When true new empty lines in the file are ignored.")
        .def("contains_complete_history", Ty::Bool, true, "The values are a time history")
        .def("execute_on", Ty::Multi(crate::EXEC), "NONE", "When this object is executed.")
}
fn csv(b: &mut Build) -> R {
    let file = b.p.file("csv_file", &b.env.dir, &b.p.str("csv_file")?);
    let fail = |m: String| b.p.err("csv_file", format_args!("{}: {m}", file.display()));
    let text = std::fs::read_to_string(&file).map_err(|e| fail(e.to_string()))?;
    let skip = b.p.bool("ignore_empty_lines")?;
    let lines: Vec<&str> = text
        .lines()
        .map(str::trim)
        .filter(|l| !skip || !l.is_empty())
        .collect();
    // a comma, or white space where the first line has no comma
    let comma = match b.p.get("delimiter") {
        Some(d) => Some(d.to_string()),
        None => lines
            .first()
            .is_some_and(|l| l.contains(','))
            .then(|| ",".to_string()),
    };
    let split = |l: &str| -> Vec<String> {
        match &comma {
            Some(c) if !c.trim().is_empty() => {
                l.split(&c[..]).map(|w| w.trim().to_string()).collect()
            }
            _ => l.split_whitespace().map(str::to_string).collect(),
        }
    };
    let rows: Vec<Vec<String>> = lines.iter().map(|l| split(l)).collect();
    let Some(first) = rows.first() else {
        return Err(fail("the file is empty".into()));
    };
    let header = if b.p.is_set("header") {
        b.p.bool("header")?
    } else {
        first.iter().any(|w| w.parse::<f64>().is_err())
    };
    let mut columns: Vec<(String, Vec<f64>)> = (0..first.len())
        .map(|i| {
            let name = if header {
                first[i].trim_matches('"').to_string()
            } else {
                format!("column_{i:04}")
            };
            (name, vec![])
        })
        .collect();
    for (n, r) in rows.iter().enumerate().skip(usize::from(header)) {
        if r.len() != columns.len() {
            return Err(fail(format!(
                "The number of columns read ({}) does not match the number of columns expected ({}) based on the first row of the file when reading row {}",
                r.len(),
                columns.len(),
                n + 1
            )));
        }
        for (c, w) in columns.iter_mut().zip(r) {
            let v = w.parse().map_err(|_| {
                fail(format!(
                    "Failed to convert '{w}' to a number in row {}",
                    n + 1
                ))
            })?;
            c.1.push(v);
        }
    }
    Ok(Postprocessor::User(Box::new(Fixed(columns))))
}

fn p_sort() -> InputParameters {
    none().req("sort_by", Ty::Str, "What to sort the samples by. Options include 'x', 'y', 'z', 'id', and the name of any of the sampled quantities (which each create a vector of the same name).")
}
fn p_vars() -> InputParameters {
    p_sort().req(
        "variable",
        Ty::Strs,
        "The names of the variables that this VectorPostprocessor operates on",
    )
}

/// Receives samples: position, identifier, values.
type Sink<'a> = &'a mut dyn FnMut(Point, f64, &[f64]);

/// `SamplerBase`: sorted samples of named quantities, of this run or of all runs.
fn samples(
    b: &mut Build,
    names: Vec<String>,
    gather: impl Fn(&dyn World, Sink) -> Result<()> + Send + Sync + 'static,
) -> R {
    let by = b.p.str("sort_by")?;
    if !["x", "y", "z", "id"].contains(&&by[..]) && !names.contains(&by) {
        return Err(b.p.obj_err(format_args!("The 'sort_by' parameter must be one of x/y/z/id or one of the sampled variable names: {}", names.join(", "))));
    }
    let history = b.p.bool("contains_complete_history")?;
    let all: Vec<String> = (["x", "y", "z", "id"].iter().map(|s| s.to_string()))
        .chain(names)
        .collect();
    let key = all.iter().position(|n| *n == by).unwrap_or(0);
    user(move |w, held| {
        let now = (w.ctx().step, w.flag());
        if !history || held.columns.is_empty() {
            held.columns = all.iter().map(|n| (n.clone(), vec![])).collect();
        } else if held.last == Some(now) {
            // the step is repeated: its first samples go
            let gone = &held.added;
            for (_, c) in &mut held.columns {
                let mut i = 0;
                c.retain(|_| {
                    i += 1;
                    !gone.contains(&(i - 1))
                });
            }
        }
        let before = held.columns[0].1.len();
        let columns = &mut held.columns;
        gather(w, &mut |p, id, v| {
            let row = p.iter().chain([&id]).chain(v);
            columns.iter_mut().zip(row).for_each(|(c, &x)| c.1.push(x));
        })?;
        let mut order: Vec<usize> = (0..columns[key].1.len()).collect();
        order.sort_by(|&i, &j| columns[key].1[i].total_cmp(&columns[key].1[j]));
        for (_, c) in columns.iter_mut() {
            *c = order.iter().map(|&i| c[i]).collect();
        }
        held.added = (0..order.len()).filter(|&i| order[i] >= before).collect();
        held.last = Some(now);
        Ok(())
    })
}

/// The sampled variables with their names; vector and array variables are refused as upstream.
fn fields(b: &Build) -> Result<(Vec<String>, Vec<Coupled>)> {
    let names = b.p.strs("variable");
    for n in &names {
        if let Some((kind, _)) = b.env.fields.get(n) {
            let (what, aux) = match kind {
                crate::Field::Vector => ("a vector", "VectorVariableComponentAux"),
                crate::Field::Array => ("an array", "ArrayVariableComponent"),
                _ => {
                    return Err(b.p.err(
                        "variable",
                        format_args!("Scalar variable '{n}' cannot be sampled."),
                    ));
                }
            };
            return Err(b.p.err("variable", format_args!("The variable '{n}' is {what} variable. Sampling those is not currently supported in the framework. It may be supported using a dedicated object in your application. Use '{aux}' auxkernel to copy those values into a regular field variable")));
        }
    }
    let v = b.coupled_list("variable")?;
    Ok((names, v))
}

fn p_point_sampler() -> InputParameters {
    p_vars()
        .def(
            "scaling",
            Ty::Str,
            1.0,
            "The postprocessor that the variables are multiplied with",
        )
        .def(
            "warn_discontinuous_face_values",
            Ty::Bool,
            true,
            "Whether to return a warning if a discontinuous variable is sampled on a face",
        )
}
/// Samples variables at points given with their identifiers.
fn at_points(b: &mut Build, at: Vec<(Point, f64)>) -> R {
    let (names, vars) = fields(b)?;
    let scale = b.pp("scaling")?;
    let warn = b.p.bool("warn_discontinuous_face_values")?;
    let jumps = vars.iter().any(|&v| !b.is_nodal(v));
    samples(b, names, move |w, sink| {
        let k = scale.get(&w.ctx());
        for &(p, id) in &at {
            let mut values = Vec::with_capacity(vars.len());
            for &v in &vars {
                let x = w.sample(v, p)?.ok_or_else(|| {
                    Error::solve(format!(
                        "In {}, sample point not found: (x,y,z)=({}, {}, {})",
                        w.name(),
                        p[0],
                        p[1],
                        p[2]
                    ))
                })?;
                values.push(x * k);
            }
            if jumps && warn && w.elements_at(p).len() > 1 {
                w.warn(&format!(
                    "A discontinuous variable is sampled on a face, at (x,y,z)=({}, {}, {})",
                    p[0], p[1], p[2]
                ))?;
            }
            sink(p, id, &values);
        }
        Ok(())
    })
}
fn p_points() -> InputParameters {
    p_point_sampler().req(
        "points",
        Ty::Reals,
        "The points where you want to evaluate the variables",
    )
}
fn point_values(b: &mut Build) -> R {
    let p = points(b.p, "points")?;
    at_points(b, p.into_iter().zip((0..).map(f64::from)).collect())
}
fn p_line() -> InputParameters {
    none()
        .req("start_point", Ty::Point, "The beginning of the line")
        .req("end_point", Ty::Point, "The ending of the line")
        .req(
            "num_points",
            Ty::Uint,
            "The number of points to sample along the line",
        )
}
fn p_line_values() -> InputParameters {
    p_point_sampler().plus(p_line())
}
fn length(a: &Point) -> f64 {
    a.iter().map(|x| x * x).sum::<f64>().sqrt()
}
fn minus(a: &Point, b: &Point) -> Point {
    std::array::from_fn(|k| a[k] - b[k])
}
/// Equidistant points with their distance from the start.
fn line(b: &Build) -> Result<Vec<(Point, f64)>> {
    let (from, to) = (b.p.point("start_point")?, b.p.point("end_point")?);
    let n = b.p.uint("num_points")?;
    if n < 2 {
        return Err(b.p.err("num_points", "at least two points are needed"));
    }
    let d = minus(&to, &from);
    Ok((0..n)
        .map(|i| {
            let p = if i + 1 == n {
                to
            } else {
                std::array::from_fn(|k| from[k] + i as f64 * (d[k] / (n - 1) as f64))
            };
            (p, length(&minus(&p, &from)))
        })
        .collect())
}
/// `LineValueSampler::getValue`: the sampled value next to the projection on the line.
struct AlongLine {
    from: Point,
    to: Point,
    id: Vec<f64>,
    v: Vec<f64>,
}
impl Spatial for AlongLine {
    fn at(&self, p: &Point) -> f64 {
        let d = minus(&self.to, &self.from);
        let l = length(&d);
        let q = minus(p, &self.from);
        let s = (0..3).map(|k| q[k] * d[k]).sum::<f64>() / (l * l);
        if !(0.0..=1.0).contains(&s) {
            return f64::INFINITY;
        }
        let x = s * l;
        let i = self.id.partition_point(|&t| t < x).min(self.id.len() - 1);
        if i == 0 || (self.id[i] - x).abs() <= 1e-12 {
            self.v[i]
        } else {
            0.5 * (self.v[i - 1] + self.v[i])
        }
    }
}
fn line_values(b: &mut Build) -> R {
    let at = line(b)?;
    let (from, to) = (at[0].0, at[at.len() - 1].0);
    if length(&minus(&to, &from)) <= 1e-12 {
        return Err(b
            .p
            .obj_err("LineValueSampler: `start_point` and `end_point` must be different."));
    }
    let names = b.p.strs("variable");
    let Postprocessor::User(inner) = at_points(b, at)? else {
        return Err(b.p.obj_err("not a sampler"));
    };
    let single = names.len() == 1 && b.p.str("sort_by")? == "id";
    b.gives_spatial = single;
    user(move |w, held| {
        inner.run(w, held)?;
        if single {
            let column = |n: &str| held.column(n).unwrap_or(&[]).to_vec();
            let (id, v) = (column("id"), column(&names[0]));
            held.spatial = Some(Arc::new(AlongLine { from, to, id, v }));
        }
        Ok(())
    })
}
fn p_line_functions() -> InputParameters {
    p_sort().plus(p_line()).req(
        "functions",
        Ty::Strs,
        "The Functions to sample along the line",
    )
}
fn line_functions(b: &mut Build) -> R {
    let at = line(b)?;
    let names = b.p.strs("functions");
    let f: Vec<FunctionRef> = (names.iter())
        .map(|n| b.function_named("functions", n))
        .collect::<Result<_>>()?;
    samples(b, names, move |w, sink| {
        let c = w.ctx();
        for (p, id) in &at {
            let v: Vec<f64> = f.iter().map(|f| f.value(&c, p)).collect();
            sink(*p, *id, &v);
        }
        Ok(())
    })
}
fn nodal_values(b: &mut Build) -> R {
    let (names, vars) = fields(b)?;
    for (n, &v) in names.iter().zip(&vars) {
        if !b.is_nodal(v) {
            return Err(b
                .p
                .err("variable", format_args!("The variable '{n}' is not nodal.")));
        }
    }
    samples(b, names, move |w, sink| {
        let mut result = Ok(());
        w.nodes(&mut |n, q| {
            let has = vars.iter().filter(|&&v| w.at_node(v, n)).count();
            if has == vars.len() {
                let v: Vec<f64> = vars.iter().map(|&v| q.val(v)).collect();
                sink(q.p, f64::from(w.node_id(n)), &v);
            } else if has > 0 {
                result = Err(Error::input("You must use separate NodalValueSampler objects for variables with different discretizations."));
            }
        });
        result
    })
}
fn element_values(b: &mut Build) -> R {
    let (names, vars) = fields(b)?;
    for (n, &v) in names.iter().zip(&vars) {
        if b.is_nodal(v) {
            return Err(b.p.err("variable", format_args!("The variable '{n}' is a nodal variable. Nodal variables can be sampled using a 'NodalValueSampler'.")));
        }
    }
    samples(b, names, move |w, sink| {
        w.volumes(&mut |at, q, _| {
            if at.qp == 0 {
                let v: Vec<f64> = vars.iter().map(|&v| q.val(v)).collect();
                sink(at.centroid, at.elem as f64, &v);
            }
        })
    })
}
fn side_values(b: &mut Build) -> R {
    let (names, vars) = fields(b)?;
    samples(b, names, move |w, sink| {
        w.sides(&mut |at, q, _| {
            let v: Vec<f64> = vars.iter().map(|&v| q.val(v)).collect();
            sink(q.p, at.elem as f64, &v);
        })
    })
}

fn p_spatial() -> InputParameters {
    none()
        .req("userobject", Ty::Str, "The userobject whose values are to be reported")
        .opt("points", Ty::Reals, "Computations will be lumped into values at these points.")
        .opt("points_file", Ty::Str, "A filename that should be looked in for points. Each set of 3 values in that file will represent a Point.  This and 'points' cannot be both supplied.")
}
fn spatial(b: &mut Build) -> R {
    let of = b.spatial("userobject")?;
    let at = match (b.p.is_set("points"), b.p.is_set("points_file")) {
        (true, true) => {
            return Err(b.p.err(
                "points",
                "Both 'points' and 'points_file' cannot be specified simultaneously.",
            ));
        }
        (true, _) => Some(points(b.p, "points")?),
        (_, true) => Some(points_file(b, "points_file")?),
        _ => None,
    };
    let name = b.p.name.clone();
    user(move |w, held| {
        let s = of.get(&w.ctx());
        let at = match (&at, &s) {
            (Some(p), _) => p.clone(),
            (None, Some(s)) => s.points(),
            _ => vec![],
        };
        let v = (at.iter())
            .map(|p| s.as_ref().map_or(0.0, |s| s.at(p)))
            .collect();
        held.set(vec![(&name, v)]);
        Ok(())
    })
}
fn p_of_pps() -> InputParameters {
    none().req(
        "postprocessors",
        Ty::Strs,
        "The postprocessors whose values are to be reported",
    )
}
fn of_pps(b: &mut Build) -> R {
    let pps: Vec<PpRef> = (b.p.strs("postprocessors").iter())
        .map(|n| b.pp_named("postprocessors", n))
        .collect::<Result<_>>()?;
    let name = b.p.name.clone();
    user(move |w, held| {
        let c = w.ctx();
        held.set(vec![(&name, pps.iter().map(|p| p.get(&c)).collect())]);
        Ok(())
    })
}

fn p_element_material() -> InputParameters {
    none()
        .opt(
            "property",
            Ty::Strs,
            "Material property names that will be recorded.",
        )
        .opt(
            "elem_ids",
            Ty::Ints,
            "Subset of element IDs to print data for. If omitted, all elements will be printed.",
        )
        .opt(
            "material",
            Ty::Str,
            "Material for which all properties will be recorded.",
        )
}
fn element_material(b: &mut Build) -> R {
    let (m, p) = (b.p.is_set("material"), b.p.is_set("property"));
    if m && p {
        return Err(b.p.obj_err(
            "Setting both 'material' and 'property' is not allowed. Use one or the other.",
        ));
    }
    if !m && !p {
        return Err(b
            .p
            .obj_err("Either 'material' and 'property' needs to be set."));
    }
    let only: Option<Vec<usize>> = (b.p.is_set("elem_ids"))
        .then(|| b.p.ints("elem_ids"))
        .transpose()?
        .map(|v| v.iter().map(|&i| i as usize).collect());
    let mut on = None;
    let names = if m {
        let name = b.p.str("material")?;
        let Some(m) = b.env.materials.get(&name).cloned() else {
            return Err(b
                .p
                .obj_err(format_args!("Unable to locate active object: {name}")));
        };
        if m.boundary {
            return Err(b.p.obj_err(format_args!(
                "{}: boundary materials (i.e. {name}) cannot be used",
                b.p.name
            )));
        }
        on = Some((name, m.blocks));
        m.properties
    } else {
        b.p.strs("property")
    };
    let props: Vec<Prop> = names
        .iter()
        .map(|n| b.prop_named(n))
        .collect::<Result<_>>()?;
    let history = b.p.bool("contains_complete_history")?;
    let heads = ["elem_id", "qp_id", "x", "y", "z"].map(String::from);
    let all: Vec<String> = heads.into_iter().chain(names).collect();
    user(move |w, held| {
        if let (Some((name, blocks)), Some(ids)) = (&on, &only) {
            let mesh = w.mesh();
            let there = |e: usize| mesh.subdomain.get(e).is_some_and(|b| blocks.contains(b));
            if let Some(e) = ids.iter().find(|&&e| !there(e)) {
                return Err(Error::input(format!(
                    "{}: material {name} is not defined on element {e}",
                    w.name()
                )));
            }
        }
        if !history || held.columns.is_empty() {
            held.columns = all.iter().map(|n| (n.clone(), vec![])).collect();
        }
        w.volumes(&mut |at, q, _| {
            if only.as_ref().is_some_and(|o| !o.contains(&at.elem)) {
                return;
            }
            let head = [at.elem as f64, at.qp as f64, q.p[0], q.p[1], q.p[2]];
            let row = head.into_iter().chain(props.iter().map(|&p| q.prop(p)));
            held.columns
                .iter_mut()
                .zip(row)
                .for_each(|(c, x)| c.1.push(x));
        })?;
        if history {
            // sorted by element and point over all runs, as upstream
            let c = &mut held.columns;
            let mut order: Vec<usize> = (0..c[0].1.len()).collect();
            order.sort_by(|&i, &j| {
                (c[0].1[i].total_cmp(&c[0].1[j])).then(c[1].1[i].total_cmp(&c[1].1[j]))
            });
            for (_, c) in c.iter_mut() {
                *c = order.iter().map(|&i| c[i]).collect();
            }
        }
        Ok(())
    })
}

fn p_volume_histogram() -> InputParameters {
    none()
        .def("bin_number", Ty::Uint, 50, "Number of histogram bins")
        .opt("variable", Ty::Strs, "Variable to bin the volume of")
        .req("min_value", Ty::Str, "Minimum variable value")
        .req("max_value", Ty::Str, "Maximum variable value")
}
fn volume_histogram(b: &mut Build) -> R {
    let array = b.p.class.starts_with("Array");
    let name = b.p.str("variable")?;
    let vars = if array {
        b.components("variable")?
    } else {
        vec![b.coupled("variable")?]
    };
    let mut names = vec![if array { "value".into() } else { name.clone() }];
    if array {
        names.extend((0..vars.len()).map(|i| format!("{name}_{i}")));
    } else {
        names.push("n".into());
    }
    let n = b.p.uint("bin_number")?;
    let (lo, hi) = (b.pp("min_value")?, b.pp("max_value")?);
    user(move |w, held| {
        let (lo, hi) = (lo.get(&w.ctx()), hi.get(&w.ctx()));
        if hi <= lo {
            return Err(Error::input(
                "max_value is less than or equal to min_value! Please ensure the post-processors supplied to this object yield valid bounds for a histogram.",
            ));
        }
        let h = (hi - lo) / n as f64;
        let mut c = vec![vec![0.0; n]; vars.len() + 1];
        c[0] = (0..n).map(|i| (i as f64 + 0.5) * h + lo).collect();
        w.volumes(&mut |_, q, jxw| {
            for (c, &v) in c[1..].iter_mut().zip(&vars) {
                // truncation towards zero, as in C++
                let bin = ((q.val(v) - lo) / h).trunc();
                if bin >= 0.0 && bin < n as f64 {
                    c[bin as usize] += jxw;
                }
            }
        })?;
        held.columns = names.iter().cloned().zip(c).collect();
        Ok(())
    })
}

fn p_average() -> InputParameters {
    none()
        .def("bin_number", Ty::Uint, 50, "Number of histogram bins")
        .opt("variable", Ty::Strs, "Variables to average radially")
        .req("radius", Ty::Real, "Radius to average out to")
        .def("origin", Ty::Point, "0 0 0", "Origin of the cylinder")
        .def(
            "empty_bin_value",
            Ty::Real,
            0.0,
            "Value to assign to bins into which no datapoints fall",
        )
}
fn p_cylinder() -> InputParameters {
    p_average().req(
        "cylinder_axis",
        Ty::Point,
        "Vector along cylinder coordinate axis",
    )
}
fn radial_average(b: &mut Build) -> R {
    let name = b.p.str("variable")?;
    let v = b.coupled("variable")?;
    let n = b.p.uint("bin_number")?;
    let (origin, radius) = (b.p.point("origin")?, b.p.real("radius")?);
    let other = b.p.real("empty_bin_value")?;
    let axis = (b.p.declares("cylinder_axis"))
        .then(|| b.p.point("cylinder_axis"))
        .transpose()?;
    let h = radius / n as f64;
    user(move |w, held| {
        let (mut sum, mut count) = (vec![0.0; n], vec![0usize; n]);
        w.volumes(&mut |_, q, _| {
            let d = minus(&q.p, &origin);
            let r = length(&d);
            let r = match &axis {
                None => r,
                Some(a) => {
                    let c = (0..3).map(|k| d[k] * a[k]).sum::<f64>() / r / length(a);
                    r * (1.0 - c * c).sqrt()
                }
            };
            let bin = r / h;
            if bin >= 0.0 && bin < n as f64 {
                sum[bin as usize] += q.val(v);
                count[bin as usize] += 1;
            }
        })?;
        for (s, &c) in sum.iter_mut().zip(&count) {
            *s = if c > 0 { *s / c as f64 } else { other };
        }
        let centers = (0..n).map(|i| (i as f64 + 0.5) * h).collect();
        held.set(vec![("radius", centers), (&name, sum)]);
        Ok(())
    })
}

fn p_difference_max() -> InputParameters {
    none()
        .req("compare_a", Ty::Str, "The first variable to evaluate the difference with, performed as \"compare_a - compare_b\"")
        .req("compare_b", Ty::Str, "The second variable to evaluate the difference with, performed as \"compare_a - compare_b\"")
        .def("furthest_from_zero", Ty::Bool, false, "Find the difference with the highest absolute value")
}
fn difference_max(b: &mut Build) -> R {
    let (x, y) = (b.coupled("compare_a")?, b.coupled("compare_b")?);
    let names = (b.p.str("compare_a")?, b.p.str("compare_b")?);
    let abs = b.p.bool("furthest_from_zero")?;
    user(move |w, held| {
        let mut best = [0.0; 6];
        w.volumes(&mut |_, q, _| {
            let (u, v) = (q.val(x), q.val(y));
            let d = if abs { (u - v).abs() } else { u - v };
            if d > best[0] {
                best = [d, u, v, q.p[0], q.p[1], q.p[2]];
            }
        })?;
        let heads = ["Difference", &names.0, &names.1, "X", "Y", "Z"];
        held.set(heads.into_iter().zip(best.map(|v| vec![v])).collect());
        Ok(())
    })
}

fn p_segment() -> InputParameters {
    none()
        .req("start", Ty::Point, "The beginning of the line")
        .req("end", Ty::Point, "The end of the line")
}
fn elements_along_line(b: &mut Build) -> R {
    let (from, to) = (b.p.point("start")?, b.p.point("end")?);
    user(move |w, held| {
        let path = crate::trace::along(w, from, to);
        if path.is_empty() {
            return Err(Error::input("the line starts outside the mesh"));
        }
        let ids = path.iter().map(|s| s.0 as f64).collect();
        held.set(vec![("elem_ids", ids)]);
        Ok(())
    })
}
fn intersections(b: &mut Build) -> R {
    let (from, to) = (b.p.point("start")?, b.p.point("end")?);
    user(move |w, held| {
        let path = crate::trace::along(w, from, to);
        let mut p: Vec<Point> = path.iter().map(|s| s.1).collect();
        if !p.is_empty() {
            p.insert(0, from);
        }
        let c = |k: usize| p.iter().map(|p| p[k]).collect();
        held.set(vec![("x", c(0)), ("y", c(1)), ("z", c(2))]);
        Ok(())
    })
}
fn p_plane() -> InputParameters {
    none().req("point", Ty::Point, "Point in the plane").req(
        "normal",
        Ty::Point,
        "Normal vector to the plane",
    )
}
fn elements_along_plane(b: &mut Build) -> R {
    let (p, n) = (b.p.point("point")?, b.p.point("normal")?);
    user(move |w, held| {
        let mesh = w.mesh();
        let above = |&i: &u32| {
            let d = minus(&mesh.nodes[i as usize], &p);
            (0..3).map(|k| d[k] * n[k]).sum::<f64>() > 0.0
        };
        let cut = |&e: &usize| {
            let side: Vec<bool> = mesh.elem(e).iter().map(above).collect();
            side.iter().any(|&s| s != side[0])
        };
        let ids = (0..mesh.n_elems()).filter(cut).map(|e| e as f64).collect();
        held.set(vec![("elem_ids", ids)]);
        Ok(())
    })
}

/// Coefficients of the polynomial that fits best, by Householder reflections.
pub(crate) fn fit(x: &[f64], y: &[f64], order: usize) -> Vec<f64> {
    let (m, n) = (x.len(), order + 1);
    let mut a: Vec<Vec<f64>> = (0..n)
        .map(|j| x.iter().map(|x| x.powi(j as i32)).collect())
        .collect();
    a.push(y.to_vec());
    let mut diag = vec![0.0; n];
    for j in 0..n {
        let norm = a[j][j..].iter().map(|v| v * v).sum::<f64>().sqrt();
        let s = if a[j][j] > 0.0 { -norm } else { norm };
        diag[j] = s;
        if s == 0.0 {
            continue;
        }
        let mut v = a[j][j..].to_vec();
        v[0] -= s;
        let vv: f64 = v.iter().map(|v| v * v).sum();
        for c in &mut a[j + 1..] {
            let t = 2.0 * c[j..].iter().zip(&v).map(|(a, b)| a * b).sum::<f64>() / vv;
            c[j..].iter_mut().zip(&v).for_each(|(c, v)| *c -= t * v);
        }
    }
    let mut c = vec![0.0; n];
    for i in (0..n.min(m)).rev() {
        let s: f64 = (i + 1..n).map(|j| a[j][i] * c[j]).sum();
        c[i] = if diag[i] == 0.0 {
            0.0
        } else {
            (a[n][i] - s) / diag[i]
        };
    }
    c
}

struct Fit {
    x: Column,
    y: Column,
    order: usize,
    truncate: bool,
    /// Shift and scale of x and y.
    x_to: (f64, f64),
    y_to: (f64, f64),
}
impl Fit {
    fn of(b: &mut Build) -> Result<Self> {
        let (x, y) = (b.p.str("x_name")?, b.p.str("y_name")?);
        Ok(Self {
            x: b.column_named("vectorpostprocessor", &x)?,
            y: b.column_named("vectorpostprocessor", &y)?,
            order: b.p.uint("order")?,
            truncate: b.p.bool("truncate_order")?,
            x_to: (b.p.real("x_shift")?, b.p.real("x_scale")?),
            y_to: (b.p.real("y_shift")?, b.p.real("y_scale")?),
        })
    }
    /// Scaled abscissae, and the coefficients.
    fn run(&self, c: &Ctx) -> Result<(Vec<f64>, Vec<f64>)> {
        let map =
            |v: &[f64], t: (f64, f64)| -> Vec<f64> { v.iter().map(|x| (x + t.0) * t.1).collect() };
        let x = map(self.x.get(c)?, self.x_to);
        let y = map(self.y.get(c)?, self.y_to);
        let fail = |m: &str| Err(Error::input(m));
        if x.len() != y.len() {
            return fail("Size of data in x_values and y_values must be equal");
        }
        if x.is_empty() {
            return fail("Size of data in x_values and y_values must be > 0");
        }
        let mut order = self.order;
        if x.len() <= order {
            if !self.truncate {
                return fail(
                    "PolynomialFit requires an order less than the size of the input vector",
                );
            }
            order = x.len() - 1;
        }
        let c = fit(&x, &y, order);
        Ok((x, c))
    }
}
fn p_fit() -> InputParameters {
    none()
        .req("vectorpostprocessor", Ty::Str, "The vectorpostprocessor on whose values we perform a least squares fit")
        .req("x_name", Ty::Str, "The name of the independent variable")
        .req("y_name", Ty::Str, "The name of the dependent variable")
        .req("order", Ty::Uint, "The order of the polynomial fit")
        .def("truncate_order", Ty::Bool, true, "Truncate the order of the fitted polynomial if an insufficient number of data points are provided. If this is set to false, an error will be generated in that case.")
        .def("x_scale", Ty::Real, 1.0, "Value used to scale x values (scaling is done after shifting)")
        .def("x_shift", Ty::Real, 0.0, "Value used to shift x values (shifting is done before scaling)")
        .def("y_scale", Ty::Real, 1.0, "Value used to scale y values (scaling is done after shifting)")
        .def("y_shift", Ty::Real, 0.0, "Value used to shift y values (shifting is done before scaling)")
}
fn p_least_squares() -> InputParameters {
    p_fit()
        .opt(
            "num_samples",
            Ty::Uint,
            "The number of samples to be output",
        )
        .opt(
            "sample_x_min",
            Ty::Real,
            "The minimum x value of the of samples to be output",
        )
        .opt(
            "sample_x_max",
            Ty::Real,
            "The maximum x value of the of samples to be output",
        )
        .def(
            "output",
            Ty::Enum("Coefficients Samples"),
            "Coefficients",
            "The quantity to output.",
        )
}
fn least_squares(b: &mut Build) -> R {
    let f = Fit::of(b)?;
    if b.p.option("output")? != "SAMPLES" {
        if b.p.is_set("num_samples") {
            b.warn(
                "In LeastSquaresFit num_samples parameter is unused with output=Coefficients"
                    .into(),
            );
        }
        return user(move |w, held| {
            let (_, c) = f.run(&w.ctx())?;
            held.set(vec![("coefficients", c)]);
            Ok(())
        });
    }
    if !b.p.is_set("num_samples") {
        return Err(b.p.obj_err(
            "In LeastSquaresFit num_samples parameter must be provided with output=Samples",
        ));
    }
    let n = b.p.uint("num_samples")?;
    let (lo, hi) = (b.p.opt_real("sample_x_min")?, b.p.opt_real("sample_x_max")?);
    user(move |w, held| {
        let (x, c) = f.run(&w.ctx())?;
        let lo = lo.unwrap_or_else(|| x.iter().copied().fold(f64::INFINITY, f64::min));
        let hi = hi.unwrap_or_else(|| x.iter().copied().fold(f64::NEG_INFINITY, f64::max));
        let at: Vec<f64> = (0..n)
            .map(|i| lo + i as f64 / n as f64 * (hi - lo))
            .collect();
        let y = at
            .iter()
            .map(|x| c.iter().rev().fold(0.0, |s, c| s * x + c))
            .collect();
        held.set(vec![(&f.x.name, at), (&f.y.name, y)]);
        Ok(())
    })
}
fn p_fit_history() -> InputParameters {
    p_fit().def(
        "contains_complete_history",
        Ty::Bool,
        true,
        "The values are a time history",
    )
}
fn fit_history(b: &mut Build) -> R {
    let f = Fit::of(b)?;
    let names: Vec<String> = (0..=f.order)
        .map(|i| format!("coef_{i}"))
        .chain(["time".to_string()])
        .collect();
    user(move |w, held| {
        let ctx = w.ctx();
        let (_, mut c) = f.run(&ctx)?;
        c.resize(f.order + 1, 0.0);
        c.push(ctx.t);
        if held.columns.is_empty() {
            held.columns = names.iter().map(|n| (n.clone(), vec![])).collect();
        }
        let again = held.last.is_some_and(|l| l.0 == ctx.step);
        for ((_, col), v) in held.columns.iter_mut().zip(c) {
            if again {
                col.pop();
            }
            col.push(v);
        }
        held.last = Some((ctx.step, 0));
        Ok(())
    })
}

fn p_histogram() -> InputParameters {
    none()
        .req(
            "vpp",
            Ty::Str,
            "The VectorPostprocessor to compute histogram of",
        )
        .req(
            "num_bins",
            Ty::Uint,
            "The number of bins for the histograms",
        )
}
fn histogram(b: &mut Build) -> R {
    let slot = b.vpp("vpp")?;
    let n = b.p.uint("num_bins")?;
    let none = b.p.err(
        "vpp",
        "The specified VectorPostprocessor does not have any declared vectors",
    );
    user(move |w, held| {
        let from = &w.ctx().held[slot].columns;
        if from.is_empty() {
            return Err(none.clone());
        }
        held.columns.clear();
        for (name, v) in from {
            if v.is_empty() {
                return Err(Error::input("Cannot compute histogram without data!"));
            }
            let mut v = v.clone();
            v.sort_by(f64::total_cmp);
            let (lo, hi) = (v[0], v[v.len() - 1]);
            let h = (hi - lo) / n as f64;
            let low = (0..n).map(|i| i as f64 * h + lo).collect();
            let up: Vec<f64> = (0..n).map(|i| (i + 1) as f64 * h + lo).collect();
            let mut at = 0;
            let count = (up.iter())
                .map(|&u| {
                    let from = at;
                    while at < v.len() && v[at] <= u {
                        at += 1;
                    }
                    (at - from) as f64
                })
                .collect();
            held.columns.push((format!("{name}_lower"), low));
            held.columns.push((format!("{name}_upper"), up));
            held.columns.push((name.clone(), count));
        }
        Ok(())
    })
}
fn p_combined() -> InputParameters {
    none()
        .req("vectorpostprocessors", Ty::Strs, "The vectorpostprocessors whose vector values are to be combined")
        .opt("vectors", Ty::Str, "Vectors to combine from each vectorpostprocessor")
        .def("vector_filler_value", Ty::Real, 0, "Which value to use to fill the smaller vectors (any smaller than the largest vector) if the vectors are not the same size")
}
fn combined(b: &mut Build) -> R {
    let names = b.p.strs("vectorpostprocessors");
    let slots: Vec<usize> = (names.iter())
        .map(|n| b.vpp_named("vectorpostprocessors", n))
        .collect::<Result<_>>()?;
    let chosen: Option<Vec<Vec<String>>> = b.p.get("vectors").map(|t| {
        let row = |r: &str| r.split_whitespace().map(String::from).collect();
        t.split(';').map(row).collect()
    });
    if chosen.as_ref().is_some_and(|c| c.len() != names.len()) {
        return Err(b.p.err(
            "vectors",
            "Outer vector size should be the same size as the 'vectorpostprocessors' parameter",
        ));
    }
    let fill = b.p.real("vector_filler_value")?;
    user(move |w, held| {
        let c = w.ctx();
        held.columns.clear();
        for (i, &s) in slots.iter().enumerate() {
            let from = &c.held[s];
            let every = || from.columns.iter().map(|c| c.0.clone()).collect();
            for name in chosen.as_ref().map_or_else(every, |c| c[i].clone()) {
                let column = Column {
                    slot: s,
                    object: names[i].clone(),
                    name,
                };
                let v = column.get(&c)?.to_vec();
                held.columns
                    .push((format!("{}_{}", names[i], column.name), v));
            }
        }
        let n = held.columns.iter().map(|c| c.1.len()).max().unwrap_or(0);
        held.columns.iter_mut().for_each(|c| c.1.resize(n, fill));
        Ok(())
    })
}

fn p_info() -> InputParameters {
    none().opt(
        "meta_data_types",
        Ty::Multi("centroid min max area"),
        "Data types that are obtained and written to file.",
    )
}
fn sideset_info(b: &mut Build) -> R {
    let kinds: Vec<String> = (b.p.strs("meta_data_types").iter())
        .map(|k| k.to_ascii_lowercase())
        .collect();
    user(move |w, held| {
        let mesh = w.mesh();
        let mut ids = w.boundaries().to_vec();
        ids.sort_unstable();
        let mut table: Vec<(String, Vec<f64>)> = vec![];
        table.push((
            "Boundary IDs".into(),
            ids.iter().map(|&i| f64::from(i)).collect(),
        ));
        for k in &kinds {
            if k == "area" {
                table.push((k.clone(), vec![]));
            } else {
                table.extend(
                    ["x", "y", "z"][..mesh.dim]
                        .iter()
                        .map(|c| (format!("{k}_{c}"), vec![])),
                );
            }
        }
        for id in ids {
            let (mut area, mut center) = (0.0, [0.0; 3]);
            let (mut lo, mut hi) = ([f64::MAX; 3], [-f64::MAX; 3]);
            w.sides_of(id, &mut |at, _, _| {
                let Some(s) = at.side.filter(|_| at.qp == 0) else {
                    return;
                };
                let nodes = mesh.side_nodes(at.elem, s);
                let corners = mesh.types[at.elem].side_type(s).n_vertices();
                area += at.measure;
                for (i, &n) in nodes.iter().enumerate() {
                    let p = mesh.nodes[n as usize];
                    for k in 0..3 {
                        if i < corners {
                            center[k] += p[k] / corners as f64 * at.measure;
                        }
                        lo[k] = lo[k].min(p[k]);
                        hi[k] = hi[k].max(p[k]);
                    }
                }
            })?;
            let mut at = 1;
            for k in &kinds {
                let values = match &k[..] {
                    "area" => vec![area],
                    "centroid" => center[..mesh.dim].iter().map(|c| c / area).collect(),
                    "min" => lo[..mesh.dim].to_vec(),
                    _ => hi[..mesh.dim].to_vec(),
                };
                for v in values {
                    table[at].1.push(v);
                    at += 1;
                }
            }
        }
        held.columns = table;
        Ok(())
    })
}

// ---- readers of columns -------------------------------------------------------------------

fn general(f: impl Fn(&Ctx) -> Result<f64> + Send + Sync + 'static) -> R {
    Ok(Postprocessor::General(General::Of(Box::new(f))))
}
fn p_column() -> InputParameters {
    none()
        .req(
            "vectorpostprocessor",
            Ty::Str,
            "The vectorpostprocessor from which a value is extracted",
        )
        .req(
            "vector_name",
            Ty::Str,
            "Name of the vector for which to report a value",
        )
}
fn p_component() -> InputParameters {
    p_column().req(
        "index",
        Ty::Uint,
        "Index of the vectorpostprocessor for which to report a value",
    )
}
fn component(b: &mut Build) -> R {
    let c = b.column("vectorpostprocessor", "vector_name")?;
    let i = b.p.uint("index")?;
    general(move |x| {
        c.get(x)?.get(i).copied().ok_or_else(|| {
            Error::input("In VectorPostprocessorComponent index greater than size of vector")
        })
    })
}
fn p_reduction() -> InputParameters {
    p_column().def(
        "value_type",
        Ty::Enum("max min sum average"),
        "sum",
        "Type of reduction operation. Options are max, min, sum, and average.",
    )
}
fn reduction(b: &mut Build) -> R {
    let c = b.column("vectorpostprocessor", "vector_name")?;
    let how = b.p.option("value_type")?;
    general(move |x| {
        let v = c.get(x)?;
        let n = v.len() as f64;
        Ok(match &how[..] {
            "MAX" => v.iter().copied().fold(-f64::MAX, f64::max),
            "MIN" => v.iter().copied().fold(f64::MAX, f64::min),
            "AVERAGE" => v.iter().map(|e| e / n).sum(),
            _ => v.iter().sum(),
        })
    })
}
fn p_comparison() -> InputParameters {
    let req = |p: InputParameters, n, d| p.req(n, Ty::Str, d);
    let p = none()
        .req(
            "comparison_type",
            Ty::Enum("equals greater_than_equals less_than_equals greater_than less_than"),
            "The type of comparison to perform.",
        )
        .def(
            "absolute_tolerance",
            Ty::Real,
            1e-12,
            "Absolute tolerance used in comparisons",
        );
    let p = req(
        p,
        "vectorpostprocessor_a",
        "The first vector post-processor in the comparison",
    );
    let p = req(
        p,
        "vectorpostprocessor_b",
        "The second vector post-processor in the comparison",
    );
    let p = req(
        p,
        "vector_name_a",
        "The name of the vector in the first vector post-processor to compare",
    );
    req(
        p,
        "vector_name_b",
        "The name of the vector in the second vector post-processor to compare",
    )
}
/// MOOSE's comparison of numbers with an absolute tolerance.
pub(crate) fn compare(how: &str, a: f64, b: f64, tol: f64) -> bool {
    match how {
        "EQUALS" => (a - b).abs() <= tol,
        "GREATER_THAN_EQUALS" => a >= b - tol,
        "LESS_THAN_EQUALS" => a <= b + tol,
        "GREATER_THAN" => a > b + tol,
        _ => a < b - tol,
    }
}
fn comparison(b: &mut Build) -> R {
    let x = b.column("vectorpostprocessor_a", "vector_name_a")?;
    let y = b.column("vectorpostprocessor_b", "vector_name_b")?;
    let how = b.p.option("comparison_type")?;
    let tol = b.p.real("absolute_tolerance")?;
    general(move |c| {
        let (x, y) = (x.get(c)?, y.get(c)?);
        if x.len() != y.len() {
            return Err(Error::input(
                "The compared vector post-processors must have the same size",
            ));
        }
        let all = x.iter().zip(y).all(|(&a, &b)| compare(&how, a, b, tol));
        Ok(f64::from(u8::from(all)))
    })
}

/// `PiecewiseLinearFromVectorPostprocessor`.
struct Table {
    x: Column,
    y: Column,
    /// Coordinate, or 3 for time.
    of: usize,
}
impl Table {
    fn at(&self, c: &Ctx, p: &Point) -> (f64, f64) {
        let (Ok(x), Ok(y)) = (self.x.get(c), self.y.get(c)) else {
            return (f64::NAN, f64::NAN);
        };
        let s = if self.of == 3 { c.t } else { p[self.of] };
        let n = x.len().min(y.len());
        if n == 0 {
            return (0.0, 0.0);
        }
        if s < x[0] {
            return (y[0], 0.0);
        }
        if s >= x[n - 1] {
            return (y[n - 1], 0.0);
        }
        let i = x[..n].partition_point(|&v| v <= s) - 1;
        let slope = (y[i + 1] - y[i]) / (x[i + 1] - x[i]);
        (y[i] + slope * (s - x[i]), slope)
    }
}
impl Function for Table {
    fn value(&self, c: &Ctx, p: &Point) -> f64 {
        self.at(c, p).0
    }
    fn gradient(&self, c: &Ctx, p: &Point) -> Point {
        let mut g = [0.0; 3];
        if self.of < 3 {
            g[self.of] = self.at(c, p).1;
        }
        g
    }
}
fn p_table() -> InputParameters {
    none()
        .req("vectorpostprocessor_name", Ty::Str, "The name of the VectorPostprocessor that you want to use")
        .req("argument_column", Ty::Str, "VectorPostprocessor column tabulating the abscissa of the sampled function")
        .req("value_column", Ty::Str, "VectorPostprocessor column tabulating the ordinate (function values) of the sampled function")
        .def("component", Ty::Enum("x y z time"), "time", "Component of the function evaluation point used to sample the VectorPostprocessor")
        .ignored(&["parallel_sync"])
}
fn table(b: &mut Build) -> Result<FunctionRef> {
    let (x, y) = (b.p.str("argument_column")?, b.p.str("value_column")?);
    let of = match b.p.option("component")?.as_str() {
        "X" => 0,
        "Y" => 1,
        "Z" => 2,
        _ => 3,
    };
    Ok(Arc::new(Table {
        x: b.column_named("vectorpostprocessor_name", &x)?,
        y: b.column_named("vectorpostprocessor_name", &y)?,
        of,
    }))
}

struct FromUserObject(SpatialRef);
impl Aux for FromUserObject {
    fn value(&self, c: &Ctx, _: &Qp<f64>) -> f64 {
        self.0.at(c, &c.place)
    }
}
fn p_from_user() -> InputParameters {
    none().req("user_object", Ty::Str, "The UserObject UserObject to get values from.  Note that the UserObject _must_ implement the spatialValue() virtual function!")
}
fn from_user(b: &mut Build) -> Result<Box<dyn Aux>> {
    Ok(Box::new(FromUserObject(b.spatial("user_object")?)))
}

const fn v(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> R) -> Class {
    Class::new(
        name,
        Base::VectorPostprocessor,
        p,
        Builder::Postprocessor(b),
    )
}
const fn pp(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> R) -> Class {
    Class::new(name, Base::Postprocessor, p, Builder::Postprocessor(b))
}
pub(crate) const CLASSES: &[Class] = &[
    v("ConstantVectorPostprocessor", p_constant, constant),
    v("CSVReaderVectorPostprocessor", p_csv, csv),
    v("CSVReader", p_csv, csv),
    v("PointValueSampler", p_points, point_values),
    v("LineValueSampler", p_line_values, line_values),
    v("LineFunctionSampler", p_line_functions, line_functions),
    v("NodalValueSampler", p_vars, nodal_values),
    v("ElementValueSampler", p_vars, element_values),
    v("SideValueSampler", p_vars, side_values),
    v("SpatialUserObjectVectorPostprocessor", p_spatial, spatial),
    v("VectorOfPostprocessors", p_of_pps, of_pps),
    v(
        "ElementMaterialSampler",
        p_element_material,
        element_material,
    ),
    v(
        "VariableValueVolumeHistogram",
        p_volume_histogram,
        volume_histogram,
    ),
    v("VolumeHistogram", p_volume_histogram, volume_histogram),
    v(
        "ArrayVariableValueVolumeHistogram",
        p_volume_histogram,
        volume_histogram,
    ),
    v("SphericalAverage", p_average, radial_average),
    v("CylindricalAverage", p_cylinder, radial_average),
    v(
        "ElementVariablesDifferenceMax",
        p_difference_max,
        difference_max,
    ),
    v("ElementsAlongLine", p_segment, elements_along_line),
    v("ElementsAlongPlane", p_plane, elements_along_plane),
    v("IntersectionPointsAlongLine", p_segment, intersections),
    v("LeastSquaresFit", p_least_squares, least_squares),
    v("LeastSquaresFitHistory", p_fit_history, fit_history),
    v("HistogramVectorPostprocessor", p_histogram, histogram),
    v("CombinedVectorPostprocessor", p_combined, combined),
    v("SidesetInfoVectorPostprocessor", p_info, sideset_info),
    v("EmptyVectorPostprocessor", none, empty),
    v("LateDeclarationVectorPostprocessor", p_late, late),
    pp("VectorPostprocessorComponent", p_component, component),
    pp("VectorPostprocessorReductionValue", p_reduction, reduction),
    pp("VectorPostprocessorComparison", p_comparison, comparison),
    Class::new(
        "PiecewiseLinearFromVectorPostprocessor",
        Base::Function,
        p_table,
        Builder::Function(table),
    ),
    Class::new(
        "VectorPostprocessorFunction",
        Base::Function,
        p_table,
        Builder::Function(table),
    ),
    Class::new(
        "SpatialUserObjectAux",
        Base::AuxKernel,
        p_from_user,
        Builder::Aux(from_user),
    ),
];

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fits_a_parabola_exactly() {
        let x: Vec<f64> = (0..7).map(|i| f64::from(i) - 2.0).collect();
        let y: Vec<f64> = x.iter().map(|x| 3.0 - x + 0.5 * x * x).collect();
        for (a, b) in fit(&x, &y, 2).iter().zip([3.0, -1.0, 0.5]) {
            assert!((a - b).abs() < 1e-12);
        }
        // the mean is the best constant
        let mean = y.iter().sum::<f64>() / 7.0;
        assert!((fit(&x, &y, 0)[0] - mean).abs() < 1e-12);
    }
}

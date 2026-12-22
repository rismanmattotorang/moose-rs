// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! `[BCs/Periodic]`, ported from `AddPeriodicBCAction` and `PeriodicBCHelper`.
//!
//! On matching boundaries the constraint of libMesh sets each unknown of one side equal to one
//! unknown of the other. The same discrete problem results from giving both nodes one degree
//! of freedom, which is done here. Boundaries whose nodes do not match are refused.

use crate::{InputParameters, Reader, schema};
use mrs_core::{Error, Result};
use mrs_dof::VarSpec;
use mrs_mesh::{Mesh, Point};
use mrs_objects::{Constant, Coupled, Ctx, Env, FunctionRef};
use std::sync::Arc;

/// Pairs of nodes that share the unknowns of a variable, per variable.
pub(crate) type Ties = Vec<Vec<(u32, u32)>>;

pub(crate) fn read(r: &Reader, mesh: &Mesh, vars: &[VarSpec], env: &Env) -> Result<Ties> {
    let mut ties = vec![Vec::new(); vars.len()];
    for bcs in r.root.sections().filter(|s| s.name() == "BCs") {
        for block in r.active(bcs)? {
            if block.name() != "Periodic" {
                continue;
            }
            for b in r.active(block)? {
                let path = format!("BCs/Periodic/{}", b.name());
                let p = r.block(schema::periodic(), b, &path)?;
                let on = variables(&p, vars, env)?;
                for pair in pairs(&p, mesh, env)? {
                    for &v in &on {
                        ties[v].extend(&pair);
                    }
                }
            }
        }
    }
    Ok(ties)
}

fn variables(p: &InputParameters, vars: &[VarSpec], env: &Env) -> Result<Vec<usize>> {
    if p.get("variable").is_none() {
        let all: Vec<usize> = (0..vars.len())
            .filter(|&v| !vars[v].fe.is_scalar())
            .collect();
        return match all.is_empty() {
            true => Err(p.obj_err("There are no variables to apply periodic boundaries to")),
            false => Ok(all),
        };
    }
    if p.strs("variable").is_empty() {
        let text = "No variables are set to apply periodic boundaries to";
        return Err(p.err("variable", text));
    }
    let mut out = Vec::new();
    for n in p.strs("variable") {
        let c = match env.fields.get(&n) {
            Some((_, c)) => c.clone(),
            None => (vars.iter().position(|v| v.name == n))
                .map(|i| vec![Coupled::Sol(i)])
                .ok_or_else(|| p.err("variable", format_args!("Variable '{n}' not found")))?,
        };
        for c in c {
            let Coupled::Sol(i) = c else {
                return Err(p.err(
                    "variable",
                    format_args!("Variable '{n}' is not a nonlinear variable"),
                ));
            };
            if vars[i].fe.is_scalar() {
                return Err(p.err("variable", format_args!("Variable '{n}' is a scalar variable and does not support a periodic boundary condition")));
            }
            out.push(i);
        }
    }
    Ok(out)
}

/// Node pairs of each pair of boundaries that the block names.
fn pairs(p: &InputParameters, mesh: &Mesh, env: &Env) -> Result<Vec<Vec<(u32, u32)>>> {
    if p.is_set("auto_direction") {
        for n in [
            "primary",
            "secondary",
            "translation",
            "transform_func",
            "inv_transform_func",
        ] {
            if p.is_set(n) {
                return Err(p.err(n, "Should not be specified along with 'auto_direction'"));
            }
        }
        return (p.strs("auto_direction").iter())
            .map(|d| {
                let d = d.to_lowercase();
                let k = ["x", "y", "z"].iter().position(|n| *n == d).unwrap_or(3);
                if k >= mesh.dim {
                    return Err(p.err(
                        "auto_direction",
                        format_args!("{d}-dimension component not valid for {}D mesh", mesh.dim),
                    ));
                }
                let (a, b, width) = opposite(mesh, k).ok_or_else(|| {
                    p.err(
                        "auto_direction",
                        format_args!("Couldn't auto-detect a paired boundary in the {d}-direction"),
                    )
                })?;
                let mut t = [0.0; 3];
                t[k] = width;
                matching(mesh, a, b, |x| std::array::from_fn(|i| x[i] + t[i]))
                    .map_err(|e| e.at(p.loc_of("auto_direction")))
            })
            .collect();
    }
    if !p.is_set("primary") || !p.is_set("secondary") {
        return Err(p.obj_err(
            "Either 'auto_direction' or both 'primary' and 'secondary' must be specified",
        ));
    }
    let boundary = |n: &str| -> Result<i32> {
        let name = p.str(n)?;
        (mesh.resolve_boundaries(std::slice::from_ref(&name)).ok())
            .and_then(|v| v.first().copied())
            .ok_or_else(|| {
                p.err(
                    n,
                    format_args!("Boundary '{name}' does not exist in the mesh"),
                )
            })
    };
    let (a, b) = (boundary("primary")?, boundary("secondary")?);
    let found = if p.is_set("translation") {
        let t = p.point("translation")?;
        matching(mesh, a, b, |x| std::array::from_fn(|i| x[i] + t[i]))
    } else if p.is_set("transform_func") {
        let names = p.strs("transform_func");
        if !p.is_set("inv_transform_func") {
            return Err(p.err("transform_func", "Must also specify 'inv_transform_func'"));
        }
        for n in ["transform_func", "inv_transform_func"] {
            if p.strs(n).len() != mesh.dim {
                return Err(p.err(
                    n,
                    format_args!("Must be the size of the mesh dimension {}", mesh.dim),
                ));
            }
        }
        let f: Vec<FunctionRef> = (names.iter())
            .map(|n| {
                (env.functions.get(n).cloned())
                    .or_else(|| {
                        let v = n.parse().ok()?;
                        Some(Arc::new(Constant(v)) as FunctionRef)
                    })
                    .or_else(|| mrs_objects::inline_function(n))
                    .ok_or_else(|| {
                        p.err(
                            "transform_func",
                            format_args!("Function '{n}' was not found"),
                        )
                    })
            })
            .collect::<Result<_>>()?;
        let ctx = Ctx {
            t: 0.0,
            dt: 0.0,
            step: 0,
            pps: &[],
            held: &[],
            chain: &[],
            place: [0.0; 3],
            pps_old: &[],
            pps_older: &[],
            pps_initial: &[],
            scalars: [&[]; 2],
        };
        matching(mesh, a, b, |x| {
            std::array::from_fn(|i| f.get(i).map_or(0.0, |f| f.value(&ctx, x)))
        })
    } else {
        return Err(p.obj_err(
            "You need to specify either 'auto_direction', 'translation', or 'transform_func'",
        ));
    };
    Ok(vec![found.map_err(|e| e.at(&p.loc))?])
}

fn extent(mesh: &Mesh, k: usize) -> (f64, f64) {
    (mesh.nodes.iter()).fold((f64::INFINITY, -f64::INFINITY), |(a, b), x| {
        (a.min(x[k]), b.max(x[k]))
    })
}

/// The boundaries on the lower and upper end of the mesh in direction `k`, and their distance.
fn opposite(mesh: &Mesh, k: usize) -> Option<(i32, i32, f64)> {
    let (lo, hi) = extent(mesh, k);
    let tol = 1e-10 * (hi - lo);
    let at = |x: f64| {
        mesh.side_sets
            .iter()
            .find(|(_, set)| {
                !set.is_empty()
                    && set.iter().all(|&(e, s)| {
                        let t = mesh.types[e as usize];
                        let nodes = mesh.elem(e as usize);
                        (t.side_vertices(s as usize).iter())
                            .all(|&v| (mesh.nodes[nodes[v as usize] as usize][k] - x).abs() <= tol)
                    })
            })
            .map(|(&id, _)| id)
    };
    let (a, b) = (at(lo)?, at(hi)?);
    // the boundaries must lie opposite each other
    let middle = |id: i32| -> Option<Point> {
        let nodes = mesh.node_sets.get(&id)?;
        let mean = |i: usize| {
            nodes
                .iter()
                .map(|&n| mesh.nodes[n as usize][i])
                .sum::<f64>()
        };
        Some(std::array::from_fn(|i| mean(i) / nodes.len() as f64))
    };
    let (x, y) = (middle(a)?, middle(b)?);
    let apart = |i: usize| i != k && (x[i] - y[i]).abs() > 1e-6 * (hi - lo);
    (!(0..3).any(apart)).then_some((a, b, hi - lo))
}

/// Pairs each node of boundary `a` with the node of `b` at its image.
fn matching(
    mesh: &Mesh,
    a: i32,
    b: i32,
    image: impl Fn(&Point) -> Point,
) -> Result<Vec<(u32, u32)>> {
    let size = (0..3).fold(0.0f64, |m, k| {
        let (lo, hi) = extent(mesh, k);
        m.max(hi - lo)
    });
    let tol = 1e-6 * size;
    let nodes = |id: i32| mesh.node_sets.get(&id).map_or(&[][..], |v| &v[..]);
    let mut target: Vec<(f64, u32)> = (nodes(b).iter())
        .map(|&n| {
            let x = mesh.nodes[n as usize];
            (x[0] + x[1] + x[2], n)
        })
        .collect();
    target.sort_by(|x, y| x.0.total_cmp(&y.0));
    let mut out = Vec::new();
    for &n in nodes(a) {
        let y = image(&mesh.nodes[n as usize]);
        let key = y[0] + y[1] + y[2];
        let from = target.partition_point(|t| t.0 < key - 3.0 * tol);
        let found = (target[from..].iter())
            .take_while(|t| t.0 <= key + 3.0 * tol)
            .find(|t| (0..3).all(|k| (mesh.nodes[t.1 as usize][k] - y[k]).abs() <= tol));
        let Some(&(_, m)) = found else {
            let name = |id: i32| match mesh.boundary_names.get(&id) {
                Some(n) => format!("'{n}' ({id})"),
                None => format!("'{id}'"),
            };
            return Err(Error::input(format!(
                "Could not find a match between boundary {} and {} for the node at {:?}",
                name(a),
                name(b),
                mesh.nodes[n as usize]
            )));
        };
        out.push((n, m));
    }
    Ok(out)
}

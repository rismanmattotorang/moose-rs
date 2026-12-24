// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Variables that start from a file, following `CopyNodalVarsAction.C` and
//! `SystemBase::copyVars`, and the check of initial conditions beside them.

use crate::{Item, Reader};
use mrs_core::{Error, Result};
use mrs_dof::VarSpec;
use mrs_hit::Node;
use mrs_io::Exodus;
use mrs_mesh::{Mesh, Point};
use mrs_objects::{Coupled, Env, Field};
use std::path::PathBuf;

/// Values of one variable from a file, by node or by element.
pub(crate) struct Given {
    pub var: Coupled,
    pub values: Vec<f64>,
}

/// The Exodus file of the mesh, if it may give values to variables.
fn source(r: &Reader) -> Result<Option<PathBuf>> {
    let Some(mesh) = r.root.find("Mesh") else {
        return Ok(None);
    };
    let file = |b: &Node| b.str("file").map(|f| r.dir.join(f));
    if let Some(f) = file(mesh) {
        return Ok(Some(f));
    }
    let yes = |s: String| mrs_hit::to_bool(&s) == Some(true);
    let own = r.active(mesh)?.into_iter().find(|b| {
        b.str("type").as_deref() == Some("FileMeshGenerator")
            && b.str("use_for_exodus_restart").is_some_and(yes)
    });
    Ok(own.and_then(file))
}

/// Values of the variables that name a variable of the mesh file.
pub(crate) fn from_file(
    r: &Reader,
    mesh: &Mesh,
    env: &Env,
    specs: [&[VarSpec]; 2],
) -> Result<Vec<Given>> {
    let mut asked = Vec::new();
    for block in ["Variables", "AuxVariables"] {
        for v in r.root.find(block).map_or(Ok(Vec::new()), |b| r.active(b))? {
            let Some(from) = v.str("initial_from_file_var") else {
                continue;
            };
            if v.str("initial_condition").is_some() {
                return Err(Error::input(format!(
                    "Two initial conditions have been provided for the variable {} using the 'initial_condition' and 'initial_from_file_var' parameters. Please remove one of them.",
                    v.name()
                ))
                .at(&v.loc));
            }
            let step = v.str("initial_from_file_timestep");
            asked.push((v, from, step.unwrap_or_else(|| "LATEST".into())));
        }
    }
    if asked.is_empty() {
        return Ok(Vec::new());
    }
    let file = source(r)?.ok_or_else(|| {
        Error::input("Need Exodus reader to restart variables but the reader is not available\nUse either FileMesh with an Exodus mesh file or FileMeshGenerator with an Exodus mesh file and with use_for_exodus_restart equal to true")
    })?;
    let x = Exodus::read(&file)?;
    let then = x.to_mesh()?;
    let fine = Fine::new(&then, mesh)?;
    let mut out = Vec::new();
    for (v, from, step) in asked {
        let n = x.results.times.len();
        let at = match &*step {
            "LATEST" => Some(n),
            s => s.trim().parse().ok(),
        };
        let at = at.filter(|&k| (1..=n).contains(&k)).ok_or_else(|| {
            Error::input(format!(
                "Invalid value passed as \"initial_from_file_timestep\". Expected \"LATEST\" or a valid integer between 1 and {n} inclusive, received {step}"
            ))
            .at(&v.loc)
        })? - 1;
        let one = |c: Coupled| {
            let spec = match c {
                Coupled::Sol(i) => specs[0].get(i),
                Coupled::Aux(i) => specs[1].get(i),
                Coupled::Const(_) => None,
            };
            spec.map(|s| (c, s))
        };
        let of = |c: Coupled, s: &VarSpec, name: &str| -> Result<Given> {
            let values = values(&x, s, name, at).ok_or_else(|| {
                Error::input(format!(
                    "The variable '{name}' does not exist in the file '{}'",
                    file.display()
                ))
                .at(&v.loc)
            })?;
            let values = match &fine {
                Some(f) if s.fe.is_nodal() && !s.fe.is_scalar() => f.nodal(&values),
                Some(f) if !s.fe.is_scalar() => f.parents.iter().map(|&e| values[e]).collect(),
                _ => values,
            };
            Ok(Given { var: c, values })
        };
        let not_yet = |what: &str| {
            let text = format!("{what} that start from a file are not ported yet");
            Error::not_ported(text).at(&v.loc)
        };
        match env.fields.get(v.name()) {
            Some((Field::Array, all)) => {
                // the components are looked up by their own names
                for (c, s) in all.iter().filter_map(|&c| one(c)) {
                    out.push(of(c, s, &s.name)?);
                }
            }
            Some((Field::Scalar, all)) if all.len() == 1 => {
                if let Some((c, s)) = one(all[0]) {
                    out.push(of(c, s, &from)?);
                }
            }
            Some((Field::Scalar, _)) => {
                return Err(not_yet("scalar variables with several components"));
            }
            Some(_) => return Err(not_yet("vector variables")),
            None => {
                let place = |v: &[VarSpec], n: &str| v.iter().position(|s| s.name == n);
                let c = (place(specs[0], v.name()).map(Coupled::Sol))
                    .or_else(|| place(specs[1], v.name()).map(Coupled::Aux));
                if let Some((c, s)) = c.and_then(one) {
                    if !s.fe.is_nodal() && s.fe.order > 0 {
                        return Err(not_yet("elemental variables of higher order"));
                    }
                    out.push(of(c, s, &from)?);
                }
            }
        }
    }
    Ok(out)
}

/// How the mesh follows from that of the file by uniform refinement
/// (`Adaptivity::uniformRefineWithProjection`).
struct Fine {
    /// Nodes of the file with their weights, for every node.
    weights: Vec<Vec<(u32, f64)>>,
    /// Element of the file that contains each element.
    parents: Vec<usize>,
}
impl Fine {
    /// `None` if both meshes are the same.
    fn new(then: &Mesh, now: &Mesh) -> Result<Option<Self>> {
        let same = |m: &Mesh| (&m.nodes, &m.conn, &m.types) == (&now.nodes, &now.conn, &now.types);
        if same(then) {
            return Ok(None);
        }
        let mut m = then.clone();
        while m.n_elems() < now.n_elems() {
            let next = mrs_mesh::refine(&m, |t, i, r| mrs_fe::geometric(t, i, r).0)?;
            if next.n_elems() <= m.n_elems() {
                break;
            }
            m = next;
        }
        if !same(&m) {
            return Err(Error::not_ported(
                "variables that start from an Exodus file whose mesh is changed are not ported yet",
            ));
        }
        let grid = mrs_fe::ElemLocator::new(then);
        let find = |x: Point| {
            grid.find(then, x, 1e-8).next().ok_or_else(|| {
                Error::input(format!(
                    "The point {x:?} is not in the mesh of the Exodus file"
                ))
            })
        };
        let of = |&x: &Point| {
            let (e, _, r) = find(x)?;
            let own = then.elem(e).iter().enumerate();
            Ok(own
                .map(|(i, &n)| (n, mrs_fe::geometric(then.types[e], i, r).0))
                .collect())
        };
        Ok(Some(Self {
            weights: now.nodes.iter().map(of).collect::<Result<_>>()?,
            parents: (0..now.n_elems())
                .map(|e| Ok(find(now.centroid(e))?.0))
                .collect::<Result<_>>()?,
        }))
    }
    fn nodal(&self, old: &[f64]) -> Vec<f64> {
        let at = |w: &Vec<(u32, f64)>| w.iter().map(|&(n, y)| y * old[n as usize]).sum();
        self.weights.iter().map(at).collect()
    }
}

fn values(x: &Exodus, spec: &VarSpec, name: &str, at: usize) -> Option<Vec<f64>> {
    let r = &x.results;
    let place = |names: &[String]| names.iter().position(|n| n == name);
    if spec.fe.is_scalar() {
        return Some(vec![*r.global.get(place(&r.global_names)?)?.get(at)?]);
    }
    if spec.fe.is_nodal() {
        return r.nodal.get(place(&r.nodal_names)?)?.get(at).cloned();
    }
    let mut out = Vec::new();
    for (b, steps) in x.blocks.iter().zip(r.elem.get(place(&r.elem_names)?)?) {
        match steps.get(at) {
            Some(v) => out.extend(v),
            // the variable does not exist there
            None => out.resize(out.len() + b.n_elems(), 0.0),
        }
    }
    Some(x.elem_order().iter().map(|&e| out[e as usize]).collect())
}

/// Refuses initial conditions that would replace what comes from a file, unless allowed
/// (`FEProblemBase::checkICRestartError`).
pub(crate) fn check(r: &Reader, ics: &[Item], restart: bool, given: &[Given]) -> Result<()> {
    let allowed = (r.root.str("Problem/allow_initial_conditions_with_restart"))
        .is_some_and(|v| mrs_hit::to_bool(&v) == Some(true));
    if allowed || !restart && given.is_empty() {
        return Ok(());
    }
    let mut known = Vec::new();
    if let Some(f) = source(r)?.filter(|_| !restart) {
        let x = Exodus::read(&f)?.results;
        known = [x.nodal_names, x.elem_names, x.global_names].concat();
    }
    for i in ics {
        let var = i.p.str("variable")?;
        let how = match restart {
            true => "a checkpoint restart",
            false if known.contains(&var) => "an Exodus restart",
            false => continue,
        };
        let also = if restart {
            ""
        } else {
            " that is also being restarted"
        };
        return Err(i.p.obj_err(format!(
            "Initial conditions have been specified during {how}, by IC object '{}' for variable '{var}'{also}.\nThis is only allowed if you specify 'allow_initial_conditions_with_restart' to the [Problem], as initial conditions can override restarted fields",
            i.p.name
        )));
    }
    Ok(())
}

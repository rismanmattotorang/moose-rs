// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! `MultiAppConservativeTransfer`: scales what was transferred so that a postprocessor of the
//! target gets the value of one of the source.

use super::{Direction, Place, distance};
use crate::Point;
use mrs_core::{Error, Result};
use mrs_exec::{Exec, Problem};
use mrs_objects::{Coupled, Postprocessor};

/// Nothing is scaled if there are no names.
#[derive(Clone, Debug, Default)]
pub struct Conserve {
    pub from: Vec<String>,
    pub to: Vec<String>,
    pub skip: bool,
    /// One object has a value for the surroundings of each application.
    by_point: bool,
}

/// Points of a `NearestPointIntegralVariablePostprocessor`, and its values at them.
fn near(p: &Problem, slot: usize) -> Option<(Vec<Point>, Vec<f64>)> {
    if !matches!(p.pps[slot].obj, Postprocessor::User(_)) {
        return None;
    }
    let s = p.fields.held.get(slot)?.spatial.as_ref()?;
    let points = s.points();
    let values = points.iter().map(|x| s.at(x)).collect();
    Some((points, values))
}

fn number(p: &Place, name: &str) -> Result<f64> {
    Ok(p.problem.fields.pps[p.value(name)?])
}

impl Conserve {
    pub fn new(from: Vec<String>, to: Vec<String>, skip: bool) -> Self {
        Self {
            from,
            to,
            skip,
            by_point: false,
        }
    }

    pub fn setup(&mut self, way: Direction, from: &[Place], to: &[Place]) -> Result<()> {
        if self.from.is_empty() {
            return Ok(());
        }
        let (one, many, apps, which) = match way {
            Direction::To => (from.first(), &self.from, to.len(), "from"),
            Direction::From => (to.first(), &self.to, from.len(), "to"),
            Direction::Between => return Ok(()),
        };
        let Some(p) = one else { return Ok(()) };
        if many.len() == 1 {
            let slot = p.value(&many[0])?;
            self.by_point = matches!(p.problem.pps[slot].obj, Postprocessor::User(_));
            if !self.by_point && apps > 1 {
                return Err(Error::input(format!(
                    " You have to specify {apps} regular {which}-postprocessors, or use NearestPointIntegralVariablePostprocessor "
                )));
            }
        }
        for (all, names) in [(from, &self.from), (to, &self.to)] {
            for p in all {
                names.iter().try_for_each(|n| p.value(n).map(|_| ()))?;
            }
        }
        let on = |p: &Place, n: &str| -> Result<bool> {
            Ok(p.problem.pps[p.value(n)?].on.has(Exec::TRANSFER))
        };
        let end = "Please add execute_on='transfer' to this postprocessor in the input file.\nFor a custom postprocessor, make sure that execute_on options are not hardcoded.";
        for p in to {
            for n in &self.to {
                if !on(p, n)? {
                    let place = match way {
                        Direction::From => "computed in the parent application.".to_string(),
                        _ => format!("in child application '{}'. ", p.problem.name),
                    };
                    return Err(Error::input(format!(
                        "execute_on='transfer' is required in the conservative transfer for postprocessor '{n}' {place}\n{end}"
                    )));
                }
            }
        }
        Ok(())
    }

    /// `performAdjustment`
    fn fits(&self, from: f64, to: f64) -> Result<bool> {
        if from * to > 0.0 {
            return Ok(true);
        }
        match self.skip {
            true => Ok(false),
            false => Err(Error::solve(format!(
                "Adjustment postprocessors from: {from} to: {to} must both have the same sign and be different from 0"
            ))),
        }
    }

    pub fn run(
        &mut self,
        way: Direction,
        from: &mut [Place],
        to: &mut [Place],
        vars: &[String],
    ) -> Result<()> {
        if self.from.is_empty() || way == Direction::Between {
            return Ok(());
        }
        let var = &vars[0];
        if way == Direction::To {
            if self.by_point {
                from[0]
                    .problem
                    .execute_named(Exec::TRANSFER, &self.from[0])?;
            }
            for (i, p) in to.iter_mut().enumerate() {
                let value = if self.by_point {
                    let slot = from[0].value(&self.from[0])?;
                    let all = near(from[0].problem, slot);
                    (all.and_then(|(_, v)| v.get(i).copied())).unwrap_or(0.0)
                } else {
                    number(
                        &from[0],
                        &self.from[if self.from.len() == 1 { 0 } else { i }],
                    )?
                };
                self.adjust(p, var, value, &self.to[0])?;
            }
            return Ok(());
        }
        if !self.by_point {
            for (i, p) in from.iter().enumerate() {
                let value = number(p, &self.from[0])?;
                self.adjust(
                    &mut to[0],
                    var,
                    value,
                    &self.to[if self.to.len() == 1 { 0 } else { i }],
                )?;
            }
            return Ok(());
        }
        to[0].problem.execute_named(Exec::TRANSFER, &self.to[0])?;
        let slot = to[0].value(&self.to[0])?;
        let (points, values) = near(to[0].problem, slot).unwrap_or_default();
        for (i, p) in from.iter().enumerate() {
            let Some(&now) = values.get(i) else { continue };
            let value = number(p, &self.from[0])?;
            let mine = |x: Point| {
                let r = points.iter().map(|&q| distance(q, x));
                let best = r
                    .enumerate()
                    .fold((0, f64::MAX), |b, (k, r)| if r < b.1 { (k, r) } else { b });
                best.0 == i
            };
            let dofs = dofs(&to[0], var, &|x, _| mine(x))?;
            if !dofs.1.is_empty() && self.fits(value, now)? {
                let y = to[0].target(dofs.0, false);
                dofs.1.into_iter().for_each(|d| y[d] *= value / now);
            }
        }
        to[0].problem.execute_named(Exec::TRANSFER, &self.to[0])
    }

    /// `adjustTransferredSolution`
    fn adjust(&self, p: &mut Place, var: &str, value: f64, by: &str) -> Result<()> {
        p.problem.execute_named(Exec::TRANSFER, by)?;
        let now = number(p, by)?;
        if !self.fits(value, now)? {
            return Ok(());
        }
        let slot = p.value(by)?;
        let on = if self.by_point {
            Vec::new()
        } else {
            p.problem.pps[slot].blocks.clone()
        };
        let (v, all) = dofs(p, var, &|_, b| on.is_empty() || on.contains(&b))?;
        let y = p.target(v, false);
        all.into_iter().for_each(|d| y[d] *= value / now);
        p.problem.execute_named(Exec::TRANSFER, by)
    }
}

/// Unknowns of a variable at places that are chosen by their point and block.
fn dofs(p: &Place, var: &str, takes: &dyn Fn(Point, i32) -> bool) -> Result<(Coupled, Vec<usize>)> {
    let v = p.var(var)?;
    let (map, _, k) = p.field(v);
    let mesh = p.problem.asm.mesh();
    let nodal = map.vars[k].fe.is_nodal();
    let mut out = Vec::new();
    let mut d = Vec::new();
    for e in 0..mesh.n_elems() {
        if nodal {
            for &n in mesh.elem(e) {
                if takes(mesh.nodes[n as usize], mesh.subdomain[e]) {
                    out.extend(map.node_dof(k, n));
                }
            }
        } else if takes(mesh.centroid(e), mesh.subdomain[e]) {
            d.clear();
            map.elem_dofs(mesh, k, e, &mut d);
            out.extend(d.iter().map(|&d| d as usize));
        }
    }
    out.sort_unstable();
    out.dedup();
    Ok((v, out))
}

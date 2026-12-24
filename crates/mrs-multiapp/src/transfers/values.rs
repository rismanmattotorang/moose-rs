// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Transfers of numbers: postprocessors, scalar variables, reporters, and samples of fields.

use super::{Direction, Exchange, Place, distance, pairs};
use crate::Point;
use mrs_core::{Error, Result};
use mrs_exec::Exec;
use mrs_fe::ElemLocator;
use mrs_objects::Coupled;
use serde_json::Value;

/// Runs the source where it is scheduled on transfers (`computeUserObjectByName`), or refuses
/// that schedule in a sub-application.
pub(super) fn source(name: &str, way: Direction, from: &mut [Place]) -> Result<()> {
    if way == Direction::To {
        return from[0].problem.execute_named(Exec::TRANSFER, name);
    }
    let Some(p) = from.first() else {
        return Ok(());
    };
    if (p.problem.pps.iter()).any(|x| x.name == name && x.on.has(Exec::TRANSFER)) {
        return Err(Error::input(format!(
            "Object '{name}' should not be executed on EXEC_TRANSFER, because this transfer has indicated it does not support it.\nExecuting this object on TIMESTEP_END should be sufficient to get updated values."
        )));
    }
    Ok(())
}

fn get(p: &Place, name: &str) -> Result<f64> {
    Ok(p.problem.fields.pps[p.value(name)?])
}
fn put(p: &mut Place, name: &str, x: f64) -> Result<()> {
    let slot = p.value(name)?;
    p.problem.set_postprocessor(slot, x);
    Ok(())
}

#[derive(Clone, Copy, Debug)]
pub enum Reduction {
    Average,
    Sum,
    Maximum,
    Minimum,
}

/// `MultiAppCloneReporterTransfer`
pub struct Cloned {
    pub from: Vec<(String, String)>,
    /// Reporter of the parent that gets the values.
    pub object: String,
    pub prefix: String,
}
impl Exchange for Cloned {
    fn setup(&mut self, way: Direction, from: &mut [Place], to: &mut [Place]) -> Result<()> {
        self.run(way, from, to)
    }
    fn run(&mut self, _: Direction, from: &mut [Place], to: &mut [Place]) -> Result<()> {
        for (object, value) in &self.from {
            let all = from.iter().map(|p| {
                p.problem.reported_value(object, value).ok_or_else(|| {
                    Error::input(format!(
                        "Reporter with the name \"{object}/{value}\" within app \"{}\" was not found.",
                        p.problem.name
                    ))
                })
            });
            let mut all = all.collect::<Result<Vec<_>>>()?;
            let Some(mut r) = all.first().cloned() else {
                continue;
            };
            r.name = format!("{}:{object}:{value}", self.prefix);
            if all.len() > 1 {
                r.kind = format!("std::vector<{}>", r.kind);
                r.value = Value::Array(all.iter_mut().map(|r| r.value.take()).collect());
            }
            to[0].problem.declare_reporter(&self.object, r)?;
        }
        Ok(())
    }
}

/// `MultiAppPostprocessorTransfer`
pub struct ValueToValue {
    pub from: String,
    pub to: String,
    pub reduction: Reduction,
}
impl Exchange for ValueToValue {
    fn run(&mut self, way: Direction, from: &mut [Place], to: &mut [Place]) -> Result<()> {
        source(&self.from, way, from)?;
        let x: Vec<f64> = (from.iter())
            .map(|p| get(p, &self.from))
            .collect::<Result<_>>()?;
        if way == Direction::From {
            let sum = || x.iter().sum::<f64>();
            let x = match self.reduction {
                Reduction::Sum => sum(),
                Reduction::Average => sum() / x.len() as f64,
                Reduction::Maximum => x.iter().copied().fold(-f64::MAX, f64::max),
                Reduction::Minimum => x.iter().copied().fold(f64::MAX, f64::min),
            };
            return put(&mut to[0], &self.to, x);
        }
        if x.len() != 1 && x.len() != to.len() {
            return Err(Error::input(
                "Number of source and target child apps must either match or only a single source app may be used",
            ));
        }
        for (i, p) in to.iter_mut().enumerate() {
            put(p, &self.to, x[if x.len() == 1 { 0 } else { i }])?;
        }
        Ok(())
    }
}

/// `MultiAppPostprocessorToAuxScalarTransfer`
pub struct ValueToScalar {
    pub from: String,
    pub to: String,
}
impl Exchange for ValueToScalar {
    fn run(&mut self, way: Direction, from: &mut [Place], to: &mut [Place]) -> Result<()> {
        if way != Direction::Between {
            source(&self.from, way, from)?;
        }
        let x: Vec<f64> = (from.iter())
            .map(|p| get(p, &self.from))
            .collect::<Result<_>>()?;
        if way == Direction::Between {
            pairs(from.len(), to.len())?;
        }
        for (i, p) in to.iter_mut().enumerate() {
            let dofs = p.scalar(&self.to)?;
            if way == Direction::From && x.len() != dofs.len() {
                return Err(Error::input(format!(
                    "The number of sub apps ({}) must be equal to the order of the scalar AuxVariable ({})",
                    x.len(),
                    dofs.len()
                )));
            }
            for (k, (v, d)) in dofs.into_iter().enumerate() {
                p.target(v, false)[d] = match way {
                    Direction::From => x[k],
                    Direction::To => x[0],
                    Direction::Between => x[i],
                };
            }
        }
        Ok(())
    }
}

/// `MultiAppScalarToAuxScalarTransfer`
pub struct ScalarToScalar {
    pub from: String,
    pub to: String,
}
impl Exchange for ScalarToScalar {
    fn run(&mut self, way: Direction, from: &mut [Place], to: &mut [Place]) -> Result<()> {
        if way == Direction::Between {
            pairs(from.len(), to.len())?;
        }
        for k in 0..from.len().max(to.len()) {
            let a = &from[k.min(from.len() - 1)];
            let of = a.scalar(&self.from)?;
            let x: Vec<f64> = of.into_iter().map(|(v, d)| a.field(v).1[d]).collect();
            let last = to.len() - 1;
            let b = &mut to[k.min(last)];
            let dofs = b.scalar(&self.to)?;
            if x.len() != dofs.len() {
                return Err(Error::input(
                    "Order of SCALAR variables do not match for sending and receiving data for the MultiAppScalarToAuxScalarTransfer!",
                ));
            }
            for ((v, d), x) in dofs.into_iter().zip(x) {
                b.target(v, false)[d] = x;
            }
        }
        Ok(())
    }
}

/// `MultiAppVectorPostprocessorTransfer`
pub struct VectorOfValues {
    pub value: String,
    pub vector: String,
    pub column: String,
}
impl Exchange for VectorOfValues {
    fn run(&mut self, way: Direction, from: &mut [Place], to: &mut [Place]) -> Result<()> {
        let fits = |n: usize, apps: usize| match n == apps {
            true => Ok(()),
            false => Err(Error::input(format!(
                "VectorPostprocessor {} and number of sub-apps do not match: {n}/{apps}",
                self.vector
            ))),
        };
        if way == Direction::From {
            source(&self.value, way, from)?;
            let x: Vec<f64> = (from.iter())
                .map(|p| get(p, &self.value))
                .collect::<Result<_>>()?;
            let slot = to[0].value(&self.vector)?;
            let held = &mut to[0].problem.fields.held[slot];
            let n = held.column(&self.column).map_or(0, <[f64]>::len);
            fits(n, x.len())?;
            if let Some(c) = held.columns.iter_mut().find(|c| c.0 == self.column) {
                c.1 = x;
            }
            return Ok(());
        }
        source(&self.vector, way, from)?;
        let slot = from[0].value(&self.vector)?;
        let held = &from[0].problem.fields.held[slot];
        let x = held.column(&self.column).unwrap_or_default();
        fits(x.len(), to.len())?;
        (to.iter_mut().zip(x)).try_for_each(|(p, &x)| put(p, &self.value, x))
    }
}

/// Value of a variable at a point of the parent; `None` outside its mesh.
fn sample(p: &Place, v: Coupled, grid: &ElemLocator, at: Point) -> Option<f64> {
    let (map, x, k) = p.field(v);
    let mesh = p.problem.asm.mesh();
    let mut d = Vec::new();
    for (e, _, r) in grid.find(mesh, at, 1e-10) {
        d.clear();
        map.elem_dofs(mesh, k, e, &mut d);
        if !d.is_empty() {
            let part = |(i, &d): (usize, &u32)| {
                x[d as usize] * mrs_fe::shape(map.vars[k].fe, mesh.types[e], i, r).0
            };
            return Some(d.iter().enumerate().map(part).sum());
        }
    }
    None
}

/// `MultiAppVariableValueSampleTransfer`: the value where the application lies, everywhere in
/// its variable.
pub struct SampledField {
    pub from: String,
    pub to: String,
}
impl Exchange for SampledField {
    fn run(&mut self, _: Direction, from: &mut [Place], to: &mut [Place]) -> Result<()> {
        let v = from[0].var(&self.from)?;
        let grid = ElemLocator::new(from[0].problem.asm.mesh());
        for p in to {
            let at = p.at;
            let x = sample(&from[0], v, &grid, at).ok_or_else(|| {
                Error::solve(format!(
                    "Transfer failed to sample point value at point: (x,y,z)=({:8}, {:8}, {:8})",
                    at[0], at[1], at[2]
                ))
            })?;
            let v = p.var(&self.to)?;
            let (map, _, k) = p.field(v);
            let nodes = 0..p.problem.asm.mesh().nodes.len() as u32;
            let dofs: Vec<usize> = nodes.filter_map(|n| map.node_dof(k, n)).collect();
            let y = p.target(v, true);
            dofs.into_iter().for_each(|d| y[d] = x);
        }
        Ok(())
    }
}

/// `MultiAppVariableValueSamplePostprocessorTransfer`
pub struct SampledValue {
    pub name: String,
    pub variable: String,
    pub value: String,
    pub component: usize,
    /// Each component belongs to a group of applications.
    pub groups: bool,
}
impl SampledValue {
    /// The components, and the number of applications for each.
    fn parts(&self, p: &Place, apps: usize) -> Result<(Vec<Coupled>, usize)> {
        let all = p.vars(&self.variable)?;
        let n = all.len();
        if !self.groups {
            let v = all.get(self.component).copied().ok_or_else(|| {
                let text =
                    "Component must be smaller than the number of components of array variable!";
                Error::input(text)
            })?;
            return Ok((vec![v], apps));
        }
        if !apps.is_multiple_of(n) {
            return Err(Error::input(format!(
                "'{}/map_array_variable_components_to_child_apps': The number of sub-applications ({apps}) is not divisible by the number of components in '{}' ({n}).",
                self.name, self.variable
            )));
        }
        Ok((all, apps / n))
    }
}
impl Exchange for SampledValue {
    fn setup(&mut self, way: Direction, from: &mut [Place], to: &mut [Place]) -> Result<()> {
        let (p, n) = match way {
            Direction::To => (from.first(), to.len()),
            _ => (to.first(), from.len()),
        };
        p.map_or(Ok(()), |p| self.parts(p, n).map(drop))
    }

    fn run(&mut self, way: Direction, from: &mut [Place], to: &mut [Place]) -> Result<()> {
        if way == Direction::To {
            let (vars, each) = self.parts(&from[0], to.len())?;
            let grid = ElemLocator::new(from[0].problem.asm.mesh());
            for (i, p) in to.iter_mut().enumerate() {
                let v = vars[i / each];
                // a point outside the mesh gives the value that MOOSE begins its search with
                let x = sample(&from[0], v, &grid, p.at).unwrap_or(-f64::MAX);
                put(p, &self.value, x)?;
            }
            return Ok(());
        }
        let (vars, each) = self.parts(&to[0], from.len())?;
        let mut all = Vec::new();
        let mut tie = false;
        for (g, &v) in vars.iter().enumerate() {
            let (map, _, k) = to[0].field(v);
            let mesh = to[0].problem.asm.mesh();
            let mut d = Vec::new();
            for e in 0..mesh.n_elems() {
                d.clear();
                map.elem_dofs(mesh, k, e, &mut d);
                let [d] = d[..] else { continue };
                let c = mrs_fe::middle(mesh, e);
                let (mut best, mut least, mut same) = (0, f64::MAX, false);
                for (i, a) in from.iter().enumerate().skip(g * each).take(each) {
                    let r = distance(a.at, c);
                    if r < least - 1e-12 {
                        (best, least, same) = (i, r, false);
                    } else {
                        same |= (r - least).abs() <= 1e-12;
                    }
                }
                tie |= same;
                all.push((d as usize, best));
            }
        }
        if tie {
            to[0].problem.warn(&format!("The distances of an element to more than one sub-applications are too close  in transfer '{}'. The code chooses the sub-application with the smallest ID to set the variable on the element, which may created undesired variable solutions.\nHaving different positions for sub-applications, a centroid-based MultiApp or adding block restriction to the variable can be used to resolve this warning.", self.name))?;
        }
        let x: Vec<f64> = (from.iter())
            .map(|p| get(p, &self.value))
            .collect::<Result<_>>()?;
        for (d, i) in all {
            to[0].target(vars[i / each], false)[d] = x[i];
        }
        Ok(())
    }
}

/// `MultiAppPostprocessorInterpolationTransfer`, by inverse distances.
pub struct Interpolated {
    pub value: String,
    pub variable: String,
    pub points: usize,
    pub power: f64,
}
impl Interpolated {
    /// `InverseDistanceInterpolation::interpolate`
    pub(crate) fn at(&self, sources: &[(Point, f64)], x: Point) -> f64 {
        let mut near: Vec<(f64, f64)> = (sources.iter())
            .map(|(p, v)| (distance(*p, x).powi(2), *v))
            .collect();
        near.sort_by(|a, b| a.0.total_cmp(&b.0));
        near.truncate(self.points.max(1));
        // a point that is a source has its value
        if let Some(&(r, v)) = near.first()
            && r < 1e-20
        {
            return v;
        }
        let w = |r: f64| 1.0 / r.powf(self.power / 2.0);
        let sum: f64 = near.iter().map(|(r, _)| w(*r)).sum();
        near.iter().map(|(r, v)| w(*r) * v).sum::<f64>() / sum
    }
}
impl Exchange for Interpolated {
    fn run(&mut self, way: Direction, from: &mut [Place], to: &mut [Place]) -> Result<()> {
        source(&self.value, way, from)?;
        let sources: Vec<(Point, f64)> = (from.iter())
            .map(|p| Ok((p.at, get(p, &self.value)?)))
            .collect::<Result<_>>()?;
        let v = to[0].var(&self.variable)?;
        let mut all: Vec<(usize, f64)> = Vec::new();
        {
            let (map, _, k) = to[0].field(v);
            let mesh = to[0].problem.asm.mesh();
            if map.vars[k].fe.is_nodal() {
                for (n, &x) in mesh.nodes.iter().enumerate() {
                    if let Some(d) = map.node_dof(k, n as u32) {
                        all.push((d, self.at(&sources, x)));
                    }
                }
            } else {
                let mut d = Vec::new();
                for e in 0..mesh.n_elems() {
                    d.clear();
                    map.elem_dofs(mesh, k, e, &mut d);
                    if let Some(&d) = d.first() {
                        all.push((d as usize, self.at(&sources, mesh.centroid(e))));
                    }
                }
            }
        }
        let y = to[0].target(v, false);
        all.into_iter().for_each(|(d, x)| y[d] = x);
        Ok(())
    }
}

/// `MultiAppReporterTransfer`
pub struct Reporters {
    /// Pairs of object and value.
    pub from: Vec<(String, String)>,
    pub to: Vec<(String, String)>,
    pub app: Option<usize>,
    /// One entry of a vector for every application.
    pub distribute: bool,
}
impl Reporters {
    fn read(p: &Place, (object, value): &(String, String)) -> Result<Value> {
        p.problem.reporter(object, value).ok_or_else(|| {
            Error::input(format!(
                "Reporter with the name \"{object}/{value}\" within app \"{}\" was not found.",
                p.problem.name
            ))
        })
    }
    fn write(p: &mut Place, (object, value): &(String, String), x: Value) -> Result<()> {
        match p.problem.set_reporter(object, value, x)? {
            true => Ok(()),
            false => Err(Error::input(format!(
                "Reporter with the name \"{object}/{value}\" within app \"{}\" was not found.",
                p.problem.name
            ))),
        }
    }
}
impl Exchange for Reporters {
    fn run(&mut self, way: Direction, from: &mut [Place], to: &mut [Place]) -> Result<()> {
        if way == Direction::Between {
            pairs(from.len(), to.len())?;
        }
        for (a, b) in self.from.iter().zip(&self.to) {
            match (way, self.distribute) {
                (Direction::From, true) => {
                    let all = from.iter().map(|p| Self::read(p, a));
                    let all = all.collect::<Result<Vec<_>>>()?;
                    Self::write(&mut to[0], b, Value::Array(all))?;
                }
                (Direction::From, false) => {
                    let x = Self::read(&from[self.app.unwrap_or(0)], a)?;
                    Self::write(&mut to[0], b, x)?;
                }
                (Direction::To, spread) => {
                    let x = Self::read(&from[0], a)?;
                    if spread && x.as_array().map_or(0, Vec::len) != to.len() {
                        return Err(Error::input(
                            "The number of child applications must match the size of the vector reporter",
                        ));
                    }
                    for (i, p) in to.iter_mut().enumerate() {
                        if self.app.is_none_or(|k| k == i) {
                            let x = if spread { x[i].clone() } else { x.clone() };
                            Self::write(p, b, x)?;
                        }
                    }
                }
                (Direction::Between, _) => {
                    for (f, t) in from.iter().zip(to.iter_mut()) {
                        Self::write(t, b, Self::read(f, a)?)?;
                    }
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inverse_distances_reproduce_sources_and_constants() {
        let t = Interpolated {
            value: String::new(),
            variable: String::new(),
            points: 3,
            power: 2.0,
        };
        let s = [([0.0; 3], 1.0), ([1.0, 0.0, 0.0], 3.0)];
        assert_eq!(t.at(&s, [0.0; 3]), 1.0);
        assert!((t.at(&s, [0.5, 0.0, 0.0]) - 2.0).abs() < 1e-14);
        let c = s.map(|(p, _)| (p, 7.0));
        assert!((t.at(&c, [0.3, 0.2, 0.0]) - 7.0).abs() < 1e-14);
    }
}

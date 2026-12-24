// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! `MultiAppTransfer`: moving data between a parent and its sub-applications.

mod conserve;
mod copy;
mod general;
mod maps;
mod older;
mod values;

pub use conserve::Conserve;
pub use copy::Copy;
pub use general::{Beyond, Closest, General, Source, Usage, Where};
pub(crate) use maps::distance;
pub use older::{Interpolation, Method, Plain};
pub use values::{
    Cloned, Interpolated, Reduction, Reporters, SampledField, SampledValue, ScalarToScalar,
    ValueToScalar, ValueToValue, VectorOfValues,
};

use crate::Point;
use mrs_core::{Error, Result};
use mrs_dof::DofMap;
use mrs_exec::{Exec, Problem};
use mrs_mesh::Mesh;
use mrs_objects::Coupled;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Direction {
    To,
    From,
    Between,
}

/// One application as a transfer sees it; the parent is the only place of its side.
pub struct Place<'a> {
    pub problem: &'a mut Problem,
    /// Position of its origin in the parent.
    pub at: Point,
    pub inflation: f64,
    pub padding: Point,
    /// Where fields go if the application approaches them while it sub-cycles.
    pub(crate) coming: Option<&'a mut (Vec<f64>, Vec<usize>)>,
}

/// What a transfer does; `from` and `to` are the parent alone or all applications.
pub trait Exchange {
    /// Takes what is needed of the parent, also if the transfer is between applications.
    fn look(&mut self, parent: &Problem, flag: Exec) -> Result<()> {
        let _ = (parent, flag);
        Ok(())
    }
    /// Checks made once, before the first run.
    fn setup(&mut self, way: Direction, from: &mut [Place], to: &mut [Place]) -> Result<()> {
        let _ = (way, from, to);
        Ok(())
    }
    fn run(&mut self, way: Direction, from: &mut [Place], to: &mut [Place]) -> Result<()>;
    /// What was found once and is used for the whole run, for a checkpoint.
    fn found(&self) -> Vec<i64> {
        Vec::new()
    }
    /// Takes back what [`Self::found`] gave.
    fn recall(&mut self, _: &[i64]) {}
}

pub struct Transfer {
    pub name: String,
    pub on: Exec,
    /// Numbers of the applications.
    pub from: Option<usize>,
    pub to: Option<usize>,
    /// Between applications: runs after those that it reads from.
    pub after_source: bool,
    /// Class of a transfer that knows only translations, and whether it was told not to collapse
    /// coordinates.
    pub plain: Option<(String, bool)>,
    pub exchange: Box<dyn Exchange>,
}

impl Transfer {
    /// Warns about frames that the transfer ignores.
    pub(crate) fn check(&self, from: &[Place], to: &[Place]) -> Result<()> {
        let Some((class, skip)) = &self.plain else {
            return Ok(());
        };
        let maps = maps::Map::of(from, to, *skip);
        match (maps.iter().flatten().any(|m| m.deforms()), from.first().or(to.first())) {
            (true, Some(p)) => p.problem.warn(&format!("Transfer '{}' of type '{class}' has non-translation transformations but it does not implement coordinate transformations using the 'MooseAppCoordTransform' class. Your data transfers will not be performed in the expected transformed frame", self.name)),
            _ => Ok(()),
        }
    }
    pub fn ways(&self) -> Vec<Direction> {
        match (self.from, self.to) {
            (Some(a), Some(b)) if a == b => vec![Direction::To, Direction::From],
            (Some(_), Some(_)) => vec![Direction::Between],
            (Some(_), None) => vec![Direction::From],
            (None, Some(_)) => vec![Direction::To],
            (None, None) => Vec::new(),
        }
    }
}

impl Place<'_> {
    /// The components of a variable.
    pub(crate) fn vars(&self, name: &str) -> Result<Vec<Coupled>> {
        let p = &self.problem;
        if let Some((_, v)) = p.variables.iter().find(|v| v.0 == name) {
            return Ok(v.clone());
        }
        (p.asm.dofs().var(name).map(Coupled::Sol))
            .or_else(|| p.asm.aux().var(name).map(Coupled::Aux))
            .map(|v| vec![v])
            .ok_or_else(|| {
                Error::input(format!(
                    "The variable '{name}' does not exist in the application '{}'",
                    p.name
                ))
            })
    }
    /// A variable with one component.
    pub(crate) fn var(&self, name: &str) -> Result<Coupled> {
        match self.vars(name)?[..] {
            [v] => Ok(v),
            _ => Err(Error::not_ported(format!(
                "the transfer of the variable '{name}' with several components is not ported yet"
            ))),
        }
    }
    pub(crate) fn field(&self, v: Coupled) -> (&DofMap, &[f64], usize) {
        let (asm, f) = (&self.problem.asm, &self.problem.fields);
        match v {
            Coupled::Aux(v) => (asm.aux(), &f.aux, v),
            Coupled::Sol(v) => (asm.dofs(), &f.u, v),
            Coupled::Const(_) => (asm.dofs(), &[], 0),
        }
    }
    /// Where the values of a variable are written; `soft` if the application may approach them.
    pub(crate) fn target(&mut self, v: Coupled, soft: bool) -> &mut [f64] {
        match (v, self.coming.as_deref_mut()) {
            (Coupled::Aux(v), Some((x, vars))) if soft => {
                if !vars.contains(&v) {
                    vars.push(v);
                    // values that are not transferred stay as they are
                    let asm = &self.problem.asm;
                    for d in asm.aux().var_dofs(asm.mesh(), v) {
                        x[d as usize] = self.problem.fields.aux[d as usize];
                    }
                }
                x
            }
            (Coupled::Aux(_), _) => &mut self.problem.fields.aux,
            _ => &mut self.problem.fields.u,
        }
    }
    /// Slot of a postprocessor.
    pub(crate) fn value(&self, name: &str) -> Result<usize> {
        let p = &self.problem;
        (p.pps.iter().position(|x| x.name == name)).ok_or_else(|| {
            Error::input(format!(
                "The postprocessor '{name}' does not exist in the application '{}'",
                p.name
            ))
        })
    }
    /// Unknowns of a scalar variable, each with the component it belongs to.
    pub(crate) fn scalar(&self, name: &str) -> Result<Vec<(Coupled, usize)>> {
        let of = |v: Coupled| {
            let (map, _, k) = self.field(v);
            (map.vars[k].fe.is_scalar())
                .then(|| map.node_dof(k, 0).map(|d| (v, d)))
                .flatten()
                .ok_or_else(|| Error::input(format!("'{name}' is not a scalar variable")))
        };
        self.vars(name)?.into_iter().map(of).collect()
    }
}

/// `MooseMeshUtils::meshCentroidCalculator`
pub(crate) fn middle(mesh: &Mesh) -> Point {
    let (mut x, mut all) = ([0.0; 3], 0.0);
    for e in 0..mesh.n_elems() {
        let (v, c) = (mrs_fe::volume(mesh, e), mrs_fe::middle(mesh, e));
        (0..3).for_each(|k| x[k] += v * c[k]);
        all += v;
    }
    x.map(|c| c / all)
}

/// Applications of two families work in pairs.
pub(crate) fn pairs(from: usize, to: usize) -> Result<()> {
    match from == to {
        true => Ok(()),
        false => Err(Error::input(
            "Number of source and target child apps must match for siblings transfer",
        )),
    }
}

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.
//! User objects: what they may ask of the running problem, and what they keep between runs.
//!
//! Postprocessors, vector postprocessors and user objects share one execution order, so that any
//! of them can read any other. A user object is a function of the problem that fills a [`Held`]:
//! named columns of numbers, a value defined over space, or both.

use crate::postprocessors::Postprocessor;
use crate::{Coupled, Ctx, Qp};
use mrs_core::{Error, Result};
use mrs_mesh::{Mesh, Point};
use std::sync::Arc;

/// A quantity defined at every point of space.
pub trait Spatial: Send + Sync {
    fn at(&self, p: &Point) -> f64;
    /// Points at which the quantity is naturally reported.
    fn points(&self) -> Vec<Point> {
        Vec::new()
    }
}

/// Request to end the run or the step.
#[derive(Clone, Debug)]
pub struct Stop {
    /// Ends the run; otherwise the step fails. `None` only prints.
    pub hard: Option<bool>,
    pub text: String,
}

/// What a `Positions` object found.
#[derive(Clone, Debug, Default)]
pub struct Places {
    pub all: Vec<Point>,
    /// Those given for the start of the run.
    pub first: Option<Vec<Point>>,
    /// Sub-applications whose positions these are, and whether the centres of their meshes are
    /// added.
    pub apps: Option<(Vec<String>, bool)>,
}

/// Results of a user object.
#[derive(Clone, Default)]
pub struct Held {
    pub columns: Vec<(String, Vec<f64>)>,
    pub spatial: Option<Arc<dyn Spatial>>,
    pub stop: Option<Stop>,
    /// Step and flag of the last run, and what it added to a history.
    pub last: Option<(usize, u16)>,
    pub added: Vec<usize>,
    /// Values of a reporter.
    pub reported: Vec<crate::Reported>,
    pub places: Option<Places>,
}
impl std::fmt::Debug for Held {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Held")
            .field("columns", &self.columns)
            .finish_non_exhaustive()
    }
}
impl Held {
    pub fn column(&self, name: &str) -> Option<&[f64]> {
        let c = self.columns.iter().find(|c| c.0 == name);
        c.map(|c| &c.1[..])
    }
    /// Replaces the columns.
    pub fn set(&mut self, columns: Vec<(&str, Vec<f64>)>) {
        self.columns = (columns.into_iter())
            .map(|(n, v)| (n.to_string(), v))
            .collect();
    }
}

/// Element or side that is being visited.
#[derive(Clone, Copy, Debug)]
pub struct Place {
    pub elem: usize,
    pub side: Option<usize>,
    /// Mean of the vertices of the element.
    pub centroid: Point,
    /// Measure of the element or side.
    pub measure: f64,
    /// Position of the quadrature point, from zero.
    pub qp: usize,
}

/// Visitor of quadrature points: place, state and weight.
pub type Visit<'a> = &'a mut dyn FnMut(&Place, &Qp<f64>, f64);

/// The running problem as a user object sees it, restricted to the blocks and boundaries of
/// that object.
pub trait World {
    fn ctx(&self) -> Ctx<'_>;
    fn mesh(&self) -> &Mesh;
    /// Name of the object that runs, for messages.
    fn name(&self) -> &str;
    fn blocks(&self) -> &[i32];
    fn boundaries(&self) -> &[i32];
    /// The execution flag of this run.
    fn flag(&self) -> u16;
    /// Unknowns of the nonlinear and of the auxiliary system, and the nonlinear and linear
    /// iterations of the last solve.
    fn counts(&self) -> [usize; 4];
    /// Quadrature points of the elements, in element order.
    fn volumes(&self, visit: Visit) -> Result<()>;
    /// Quadrature points of the sides on the boundaries.
    fn sides(&self, visit: Visit) -> Result<()>;
    /// Nodes of the blocks or boundaries, ascending.
    fn nodes(&self, visit: &mut dyn FnMut(u32, &Qp<f64>));
    /// Number of a node in upstream's numbering.
    fn node_id(&self, node: u32) -> u32;
    /// Whether a nodal variable has an unknown at a node.
    fn at_node(&self, v: Coupled, node: u32) -> bool;
    /// Value of a variable at a point; `None` outside the mesh.
    fn sample(&self, v: Coupled, p: Point) -> Result<Option<f64>>;
    /// Elements that contain a point, ascending.
    fn elements_at(&self, p: Point) -> Vec<usize>;
    /// Quadrature points of the sides on one boundary.
    fn sides_of(&self, boundary: i32, visit: Visit) -> Result<()>;
    /// Whether a side of an element contains a point.
    fn on_side(&self, e: usize, side: usize, p: Point) -> bool;
    /// Prints a warning, or returns it as an error if the user asked for that.
    fn warn(&self, text: &str) -> Result<()>;
}

pub trait UserObject: Send + Sync {
    /// Runs the object. `held` has the results of its previous run.
    fn run(&self, w: &dyn World, held: &mut Held) -> Result<()>;
    /// What the object holds before it first runs.
    fn start(&self) -> Held {
        Held::default()
    }
    /// Takes over from what all objects hold before the run.
    fn settle(&mut self, _: &[Held]) {}
}
impl<F: Fn(&dyn World, &mut Held) -> Result<()> + Send + Sync> UserObject for F {
    fn run(&self, w: &dyn World, held: &mut Held) -> Result<()> {
        self(w, held)
    }
}

/// Wraps the function of a user object.
pub(crate) fn user(
    f: impl Fn(&dyn World, &mut Held) -> Result<()> + Send + Sync + 'static,
) -> Result<Postprocessor> {
    Ok(Postprocessor::User(Box::new(f)))
}

/// Reference to a user object that defines a quantity over space.
#[derive(Clone, Copy, Debug)]
pub struct SpatialRef(pub usize);
impl SpatialRef {
    /// Zero until the object has run for the first time, as upstream.
    pub fn at(self, c: &Ctx, p: &Point) -> f64 {
        self.get(c).map_or(0.0, |s| s.at(p))
    }
    pub fn get(self, c: &Ctx) -> Option<Arc<dyn Spatial>> {
        c.held.get(self.0)?.spatial.clone()
    }
}

/// Reference to a column of a vector postprocessor.
#[derive(Clone, Debug)]
pub struct Column {
    pub slot: usize,
    pub object: String,
    pub name: String,
}
impl Column {
    /// The values; an error if the object has run and has no such column.
    pub fn get<'a>(&self, c: &Ctx<'a>) -> Result<&'a [f64]> {
        let held = c.held.get(self.slot);
        match held {
            Some(h) if !h.columns.is_empty() => h.column(&self.name).ok_or_else(|| {
                Error::input(format!(
                    "The VectorPostprocessor \"{}\" does not have a vector named \"{}\".",
                    self.object, self.name
                ))
            }),
            _ => Ok(&[]),
        }
    }
}

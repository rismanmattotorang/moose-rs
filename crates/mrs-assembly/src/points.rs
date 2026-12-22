// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Sources concentrated at points, the Dirac kernels of MOOSE (`DiracKernelBase.C`,
//! `DiracKernelInfo.C`): the search for their elements and their tables.

use super::{Assembler, Place, Term, TypeTables};
use mrs_core::{Error, Result};
use mrs_fe::{Table, locate};
use mrs_mesh::{Mesh, Point};
use std::collections::BTreeMap;

/// What to do about a point outside the blocks of its source.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Missing {
    #[default]
    Ignore,
    Warn,
    Error,
}

/// A source at some points, each with a factor.
pub struct PointTerm {
    pub term: Term,
    pub at: Vec<(Point, f64)>,
    pub missing: Missing,
    /// Gives the points anew before each residual.
    pub moving: Option<mrs_objects::Moving>,
}

/// The points of one source in one element.
pub(crate) struct Spot {
    pub term: usize,
    tables: TypeTables,
    weights: Vec<f64>,
}
impl Spot {
    pub fn place(&self, e: usize) -> Place<'_> {
        Place {
            e,
            side: None,
            tables: &self.tables,
            k: 0,
            weights: Some(&self.weights),
            boundary: 0,
            moved: false,
        }
    }
}

impl Assembler {
    /// Finds the elements of the point sources, which must be done again when these change.
    /// Returns warnings. A point between elements belongs to the first of them. Sources on the
    /// displaced mesh are found in `moved`, if it is known.
    pub fn locate_points(
        &mut self,
        sources: &[PointTerm],
        moved: Option<&Mesh>,
    ) -> Result<Vec<String>> {
        self.spots.clear();
        let mut warnings = Vec::new();
        for (term, p) in sources.iter().enumerate() {
            let mesh = moved.filter(|_| p.term.moved).unwrap_or(&self.mesh);
            let mut found: BTreeMap<u32, (Vec<[f64; 3]>, Vec<f64>)> = BTreeMap::new();
            for &(x, w) in &p.at {
                let here = (0..self.mesh.n_elems())
                    .filter(|&e| p.term.ids.contains(&self.mesh.subdomain[e]))
                    .find_map(|e| Some((e, locate(mesh, e, x)?.1)));
                if let Some((e, r)) = here {
                    let list = found.entry(e as u32).or_default();
                    list.0.push(r);
                    list.1.push(w);
                    continue;
                }
                let blocks: Vec<String> = p.term.ids.iter().map(i32::to_string).collect();
                let text = format!(
                    "Point (x,y,z)=({}, {}, {}) not found in block(s) {}.",
                    x[0],
                    x[1],
                    x[2],
                    blocks.join(", ")
                );
                match p.missing {
                    Missing::Ignore => {}
                    Missing::Warn => warnings.push(text),
                    Missing::Error => return Err(Error::input(text)),
                }
            }
            for (e, (points, weights)) in found {
                let t = self.mesh.types[e as usize];
                let table = Table::points(t, points);
                let live = |f: &mrs_fe::FeType| f.support(t).is_some();
                let basis = (self.fes.iter())
                    .map(|&f| vec![if live(&f) { table.basis(f) } else { Vec::new() }])
                    .collect();
                let geo = vec![table];
                self.spots.entry(e).or_default().push(Spot {
                    term,
                    tables: TypeTables { geo, basis },
                    weights,
                });
            }
        }
        Ok(warnings)
    }
}

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

use super::{Direction, Exchange, Place, pairs};
use mrs_core::{Error, Result};

/// `MultiAppCopyTransfer`: the same unknowns on the same mesh.
pub struct Copy {
    pub name: String,
    pub from: Vec<String>,
    pub to: Vec<String>,
    /// Blocks to copy from and to; all if there are none.
    pub blocks: [Vec<String>; 2],
}

/// Numbers of the blocks with these names; an empty list stays empty.
fn numbers(p: &Place, names: &[String], param: &str) -> Result<Vec<i32>> {
    let mesh = p.problem.asm.mesh();
    let of = |n: &String| {
        (mesh.blocks().into_iter())
            .find(|b| mesh.block_names.get(b) == Some(n) || b.to_string() == *n)
            .ok_or_else(|| {
                Error::input(format!(
                    "{param}: The block '{n}' was not found in the mesh"
                ))
            })
    };
    names.iter().map(of).collect()
}

impl Copy {
    fn copy(&self, from: &Place, to: &mut Place) -> Result<()> {
        if self.from.len() != self.to.len() {
            return Err(Error::input(
                "Number of variables transferred must be same in both systems.",
            ));
        }
        let mut all = Vec::new();
        for (a, b) in self.from.iter().zip(&self.to) {
            let (va, vb) = (from.vars(a)?, to.vars(b)?);
            if va.len() != vb.len() {
                return Err(Error::input(format!(
                    "The variables '{a}' and '{b}' do not have the same number of components"
                )));
            }
            all.extend(va.into_iter().zip(vb).map(|(x, y)| (a, b, x, y)));
        }
        for (a, b, va, vb) in all {
            let pairs = {
                let (ma, _, ka) = from.field(va);
                let (mb, _, kb) = to.field(vb);
                let (sa, sb) = (&ma.vars[ka], &mb.vars[kb]);
                if sa.fe != sb.fe || sa.vector != sb.vector {
                    return Err(Error::input(format!(
                        "MultiAppFieldTransfer '{}'requires that the target variable '{b}' and the source variable'{a}' must be the same type (order and family)",
                        self.name
                    )));
                }
                let (na, nb) = (from.problem.asm.mesh(), to.problem.asm.mesh());
                if na.nodes.len() != nb.nodes.len() || na.n_elems() != nb.n_elems() {
                    return Err(Error::input(
                        "The meshes must be identical to utilize MultiAppDofCopyTransfer::transfer.",
                    ));
                }
                let fb = numbers(from, &self.blocks[0], "from_blocks")?;
                let tb = numbers(to, &self.blocks[1], "to_blocks")?;
                if fb.is_empty() && tb.is_empty() {
                    let (da, db) = (ma.var_dofs(na, ka), mb.var_dofs(nb, kb));
                    if da.len() != db.len() {
                        return Err(Error::input(format!(
                            "The variables '{a}' and '{b}' do not have the same number of degrees of freedom"
                        )));
                    }
                    da.into_iter().zip(db).collect::<Vec<_>>()
                } else {
                    let (mut da, mut db, mut all) = (Vec::new(), Vec::new(), Vec::new());
                    for e in 0..na.n_elems() {
                        let within = |list: &[i32], b: i32| list.is_empty() || list.contains(&b);
                        if within(&fb, na.subdomain[e]) && within(&tb, nb.subdomain[e]) {
                            da.clear();
                            db.clear();
                            ma.elem_dofs(na, ka, e, &mut da);
                            mb.elem_dofs(nb, kb, e, &mut db);
                            all.extend(da.iter().copied().zip(db.iter().copied()));
                        }
                    }
                    all
                }
            };
            let x = from.field(va).1;
            let y = to.target(vb, false);
            for (i, j) in pairs {
                y[j as usize] = x[i as usize];
            }
        }
        Ok(())
    }
}

impl Exchange for Copy {
    /// `MultiAppTransfer::checkVariable`, for the variables of the sub-applications.
    fn setup(&mut self, way: Direction, from: &mut [Place], to: &mut [Place]) -> Result<()> {
        let side = |of: &[Place], names: &[String]| -> Result<()> {
            for n in names {
                if !of.is_empty() && of.iter().all(|p| p.vars(n).is_err()) {
                    return Err(Error::input(format!(
                        "Cannot find variable {n} for {} Transfer",
                        self.name
                    )));
                }
            }
            Ok(())
        };
        if way != Direction::To {
            side(from, &self.from)?;
        }
        if way != Direction::From {
            side(to, &self.to)?;
        }
        let (Some(a), Some(b)) = (from.first(), to.first()) else {
            return Ok(());
        };
        for (k, (p, names, param)) in [(a, &self.from, "from_blocks"), (b, &self.to, "to_blocks")]
            .into_iter()
            .enumerate()
        {
            numbers(p, &self.blocks[k], param)?;
            if self.blocks.iter().all(Vec::is_empty) {
                continue;
            }
            for n in names {
                let nodal = |v: &mrs_objects::Coupled| {
                    let (map, _, v) = p.field(*v);
                    map.vars[v].fe.is_nodal()
                };
                if p.vars(n)?.iter().any(nodal) {
                    return Err(Error::input(format!(
                        "{param}: Block restriction is not implemented for nodal variables"
                    )));
                }
            }
        }
        Ok(())
    }

    fn run(&mut self, way: Direction, from: &mut [Place], to: &mut [Place]) -> Result<()> {
        match way {
            Direction::To => to.iter_mut().try_for_each(|t| self.copy(&from[0], t)),
            Direction::From => from.iter().try_for_each(|f| self.copy(f, &mut to[0])),
            Direction::Between => {
                pairs(from.len(), to.len())?;
                (from.iter().zip(to)).try_for_each(|(f, t)| self.copy(f, t))
            }
        }
    }
}

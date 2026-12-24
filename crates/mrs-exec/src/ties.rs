// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Constraints between nodes. They act on the static residual before the scaling of the
//! variables and before the nodal boundary conditions (`NodalConstraint`).

use crate::Problem;
use mrs_core::{Error, Result};
use mrs_linalg::Csr;
use mrs_objects::{Law, Tie};

/// A constraint with the variables of its primary and secondary nodes.
pub struct TieTerm {
    pub name: String,
    pub ties: Vec<Tie>,
    pub primary: usize,
    pub secondary: usize,
}

/// Ties with their unknowns.
struct Tied<'a> {
    of: &'a Tie,
    primary: Vec<usize>,
    secondary: Vec<usize>,
}

impl Problem {
    fn tied(&self) -> Result<Vec<Tied<'_>>> {
        let dofs = self.asm.dofs();
        let of = |v: usize, nodes: &[u32]| -> Vec<usize> {
            match dofs.vars[v].fe.is_nodal() {
                true => nodes.iter().filter_map(|&n| dofs.node_dof(v, n)).collect(),
                false => Vec::new(),
            }
        };
        let mut out = Vec::new();
        for (t, tie) in self
            .ties
            .iter()
            .flat_map(|t| t.ties.iter().map(move |x| (t, x)))
        {
            let primary = of(t.primary, &tie.primary);
            if primary.len() != tie.primary.len() {
                return Err(Error::input(format!(
                    "Found {} primary degrees of freedom for {} primary nodes. Nodal constraints index per-primary data by position in the primary node list, so variable '{}' must be defined on every primary node.",
                    primary.len(),
                    tie.primary.len(),
                    dofs.vars[t.primary].name
                )));
            }
            out.push(Tied {
                of: tie,
                primary,
                secondary: of(t.secondary, &tie.secondary),
            });
        }
        Ok(out)
    }

    /// A constraint moves residuals, so the static ones must be known by themselves.
    pub(crate) fn moves_residuals(&self) -> bool {
        (self.ties.iter().flat_map(|t| &t.ties)).any(|t| t.law == Law::Kinematic)
    }

    /// The matrix with the couplings of elements, faces and constraints.
    pub(crate) fn matrix(&self) -> Result<Csr> {
        let a = self.asm.matrix();
        if self.ties.is_empty() {
            return Ok(self.hangs[0].pattern(a));
        }
        let mut rows: Vec<Vec<u32>> = (0..a.n()).map(|i| a.row(i).0.to_vec()).collect();
        for d in self.tied()? {
            let all: Vec<u32> = (d.primary.iter()).map(|&p| p as u32).collect();
            for &s in &d.secondary {
                rows[s].extend_from_slice(&all);
                for &p in &d.primary {
                    rows[p].push(s as u32);
                    match d.of.law {
                        Law::Kinematic => rows[p].extend_from_slice(a.row(s).0),
                        Law::Penalty => rows[p].extend_from_slice(&all),
                        Law::Split => {}
                    }
                }
            }
        }
        let (mut ptr, mut col) = (vec![0], Vec::new());
        for mut r in rows {
            r.sort_unstable();
            r.dedup();
            col.extend(r);
            ptr.push(col.len());
        }
        Ok(self.hangs[0].pattern(Csr::from_pattern(ptr, col)))
    }

    /// Adds the constraints to the static residual `r` and its Jacobian. All of them see both
    /// as they were before the first. With `abs`, sums of absolute values are changed instead.
    pub(crate) fn tie(&self, r: &mut [f64], j: Option<&mut Csr>, abs: bool) -> Result<()> {
        if self.ties.is_empty() {
            return Ok(());
        }
        let size = |v: f64| if abs { v.abs() } else { v };
        let u = &self.fields.u;
        let (mut add, mut entries) = (Vec::new(), Vec::new());
        for d in self.tied()? {
            let c = d.of.penalty;
            let of = || d.primary.iter().copied().zip(d.of.weights.iter().copied());
            for &s in &d.secondary {
                add.push((s, c * u[s]));
                entries.push((s, s, c));
                for (p, w) in of() {
                    add.push((s, -c * w * u[p]));
                    entries.push((s, p, -c * w));
                }
                match d.of.law {
                    Law::Split => {
                        let share = 1.0 / d.primary.len() as f64;
                        for (p, w) in of() {
                            add.extend([(p, c * w * u[p]), (p, -c * share * u[s])]);
                            entries.extend([(p, p, c * w), (p, s, -c * share)]);
                        }
                    }
                    Law::Penalty => {
                        for (p, w) in of() {
                            add.push((p, -c * w * u[s]));
                            entries.push((p, s, -c * w));
                            for (q, x) in of() {
                                add.push((p, c * w * x * u[q]));
                                entries.push((p, q, c * w * x));
                            }
                        }
                    }
                    Law::Kinematic => {
                        add.push((s, -r[s]));
                        add.extend(of().map(|(p, w)| (p, r[s] * w)));
                        let Some(j) = &j else { continue };
                        let (cols, vals) = j.row(s);
                        for (&c, &v) in cols.iter().zip(vals).filter(|e| *e.1 != 0.0) {
                            entries.push((s, c as usize, -v));
                            entries.extend(of().map(|(p, w)| (p, c as usize, v * w)));
                        }
                    }
                }
            }
        }
        add.into_iter().for_each(|(i, v)| r[i] += size(v));
        if let Some(j) = j {
            for (row, col, v) in entries {
                let k = j.find(row, col).ok_or_else(|| {
                    Error::solve("internal error: a constraint outside the matrix pattern")
                })?;
                j.val[k] += size(v);
            }
        }
        Ok(())
    }
}

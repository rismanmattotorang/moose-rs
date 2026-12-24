// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Unknowns at hanging nodes. They follow from the unknowns of the coarser element beside them.
//! With `u = C v` the system becomes `C^T r(C v) = 0`; the rows of the hanging unknowns hold the
//! identity (`DofMap::constrain_element_matrix`, `DofMap::enforce_constraints_exactly`).

use crate::Problem;
use mrs_core::{Error, Result};
use mrs_dof::Hanging;
use mrs_linalg::Csr;

/// Constraints of one system, by unknown.
#[derive(Clone, Debug, Default)]
pub struct Hangs {
    rows: Hanging,
    /// The row of every unknown that hangs.
    of: Vec<u32>,
}

const FREE: u32 = u32::MAX;

impl Hangs {
    pub fn new(rows: Hanging, n: usize) -> Self {
        if rows.is_empty() {
            return Self::default();
        }
        let mut of = vec![FREE; n];
        for (k, r) in rows.iter().enumerate() {
            of[r.0 as usize] = k as u32;
        }
        Self { rows, of }
    }
    pub fn is_empty(&self) -> bool {
        self.rows.is_empty()
    }
    fn parents(&self, d: u32) -> Option<&[(u32, f64)]> {
        match self.of[d as usize] {
            FREE => None,
            k => Some(&self.rows[k as usize].1),
        }
    }
    /// Gives the hanging unknowns the values that the others imply.
    pub fn enforce(&self, u: &mut [f64]) {
        for (d, on) in &self.rows {
            u[*d as usize] = on.iter().map(|&(c, w)| w * u[c as usize]).sum();
        }
    }
    /// Moves the residuals of hanging unknowns to the others.
    pub fn residual(&self, r: &mut [f64], abs: bool) {
        for (d, on) in &self.rows {
            let v = std::mem::take(&mut r[*d as usize]);
            for &(c, w) in on {
                r[c as usize] += if abs { w.abs() } else { w } * v;
            }
        }
    }
    /// The pattern with room for the moved entries.
    pub(crate) fn pattern(&self, a: Csr) -> Csr {
        if self.is_empty() {
            return a;
        }
        let mut rows: Vec<Vec<u32>> = (0..a.n()).map(|i| a.row(i).0.to_vec()).collect();
        for r in &mut rows {
            let more = |&c: &u32| self.parents(c).into_iter().flatten().map(|p| p.0);
            let more: Vec<u32> = r.iter().flat_map(more).collect();
            r.extend(more);
        }
        for (d, on) in &self.rows {
            let from = rows[*d as usize].clone();
            for (c, _) in on {
                rows[*c as usize].extend_from_slice(&from);
            }
        }
        let (mut ptr, mut col) = (vec![0], Vec::new());
        for mut r in rows {
            r.sort_unstable();
            r.dedup();
            col.extend(r);
            ptr.push(col.len());
        }
        Csr::from_pattern(ptr, col)
    }
    /// Replaces the matrix `J` by `C^T J C`, with ones on the diagonal of hanging unknowns.
    pub fn matrix(&self, j: &mut Csr, abs: bool) -> Result<()> {
        if self.is_empty() {
            return Ok(());
        }
        let size = |w: f64| if abs { w.abs() } else { w };
        let outside = || Error::solve("internal error: a hanging node outside the matrix pattern");
        for i in 0..j.n() {
            for k in j.ptr[i]..j.ptr[i + 1] {
                if self.of[j.col[k] as usize] == FREE || j.val[k] == 0.0 {
                    continue;
                }
                let v = std::mem::take(&mut j.val[k]);
                for &(c, w) in self.parents(j.col[k]).unwrap_or_default() {
                    let to = j.find(i, c as usize).ok_or_else(outside)?;
                    j.val[to] += size(w) * v;
                }
            }
        }
        for (d, on) in &self.rows {
            let d = *d as usize;
            let range = j.ptr[d]..j.ptr[d + 1];
            let row: Vec<(u32, f64)> = (range.clone().map(|k| (j.col[k], j.val[k])))
                .filter(|e| e.1 != 0.0)
                .collect();
            j.val[range].fill(0.0);
            for &(c, w) in on {
                for &(col, v) in &row {
                    let to = j.find(c as usize, col as usize).ok_or_else(outside)?;
                    j.val[to] += size(w) * v;
                }
            }
            let own = j.find(d, d).ok_or_else(outside)?;
            j.val[own] = 1.0;
        }
        Ok(())
    }
}

impl Problem {
    /// Takes the constraints of the present mesh.
    pub(crate) fn set_hangs(&mut self) -> Result<()> {
        let of = |d: &mrs_dof::DofMap, periodic| -> Result<Hangs> {
            Ok(Hangs::new(d.hanging(self.asm.mesh(), periodic)?, d.n_dofs))
        };
        self.hangs = [of(self.asm.dofs(), true)?, of(self.asm.aux(), false)?];
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Unknown 1 is the mean of 0 and 2.
    #[test]
    fn the_reduced_system_is_that_of_the_free_unknowns() {
        let h = Hangs::new(vec![(1, vec![(0, 0.5), (2, 0.5)])], 3);
        let a = Csr::from_pattern(vec![0, 2, 5, 7], vec![0, 1, 0, 1, 2, 1, 2]);
        let mut j = h.pattern(a);
        let dense = [[2.0, -1.0, 0.0], [-1.0, 4.0, -3.0], [0.0, -3.0, 5.0]];
        for (i, row) in dense.iter().enumerate() {
            for (c, v) in row.iter().enumerate().filter(|e| *e.1 != 0.0) {
                let k = j.find(i, c).expect("an entry");
                j.val[k] = *v;
            }
        }
        h.matrix(&mut j, false).expect("room for all entries");
        let at = |i: usize, c: usize| j.find(i, c).map_or(0.0, |k| j.val[k]);
        // C^T J C with C = [1 0; 1/2 1/2; 0 1]
        assert_eq!(
            [at(0, 0), at(0, 2), at(2, 0), at(2, 2)],
            [2.0, -1.5 + 0.5 - 0.0, -1.0, 3.0]
        );
        assert_eq!([at(1, 0), at(1, 1), at(1, 2)], [0.0, 1.0, 0.0]);
        let mut r = vec![1.0, 2.0, 3.0];
        h.residual(&mut r, false);
        assert_eq!(r, [2.0, 0.0, 4.0]);
        h.enforce(&mut r);
        assert_eq!(r[1], 3.0);
    }
}

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Tagged vectors and matrices during a solve, and residuals saved in auxiliary variables.
//! Ported from `framework/src/problems/FEProblemBase.C` and `NonlinearSystemBase.C`.

use crate::Problem;
use mrs_assembly::{Parts, Pick};
use mrs_core::Result;
use mrs_objects::{TagCopy, Tagged};

/// An auxiliary variable that keeps what some terms contribute (`save_in`, `diag_save_in`).
#[derive(Clone, Copy, Debug)]
pub struct Save {
    /// The hidden tag of these terms.
    pub bit: u8,
    pub var: usize,
    /// The unknown on which the terms act.
    pub of: usize,
    /// Diagonal of the matrix instead of the residual.
    pub diagonal: bool,
}

/// Vectors, and diagonals of matrices, that something reads after the solve.
#[derive(Debug, Default)]
pub(crate) struct Notes {
    pub saves: Vec<Save>,
    read: Vec<(Tagged, Vec<f64>)>,
    kept: Vec<(u8, Vec<f64>)>,
}

impl Problem {
    /// Tells which auxiliary variables keep contributions. Call after `aux` is set.
    pub fn keep(&mut self, saves: Vec<Save>) {
        let n = self.fields.u.len();
        let mut notes = Notes::default();
        for c in self.aux.iter().filter_map(|a| a.obj.copies()) {
            if !notes.read.iter().any(|r| r.0 == c.from) {
                notes.read.push((c.from, vec![0.0; n]));
            }
        }
        for s in saves.iter().filter(|s| s.diagonal) {
            if !notes.kept.iter().any(|k| k.0 == s.bit) {
                notes.kept.push((s.bit, vec![0.0; n]));
            }
        }
        notes.saves = saves;
        self.notes = notes;
    }

    /// Some object reads a tag or keeps contributions.
    pub(crate) fn notes_tags(&self) -> bool {
        !self.notes.read.is_empty() || !self.notes.saves.is_empty()
    }

    /// Scaling factor of a variable.
    pub(crate) fn factor(&self, var: usize) -> f64 {
        self.factors[var]
    }

    /// The tagged vector `t` at the present state.
    pub(crate) fn tagged(&self, t: Tagged) -> Result<Vec<f64>> {
        let st = self.fields.state();
        let mut r = vec![0.0; self.fields.u.len()];
        let own = |parts, r: &mut [f64]| self.asm.residual(&self.physics, &st, parts, r);
        match t {
            Tagged::Solution => r.clone_from(&self.fields.u),
            Tagged::Residual => {
                if self.residual.len() == r.len() {
                    r.clone_from(&self.residual);
                }
            }
            Tagged::Time => {
                own(Parts::TIME, &mut r)?;
                self.add_lumped(&mut r, None, false);
                self.scale_rows(&mut r, None);
                self.hangs[0].residual(&mut r, false);
            }
            Tagged::Static => {
                own(Parts::STATIC, &mut r)?;
                self.tie(&mut r, None, false)?;
                self.scale_rows(&mut r, None);
                self.hangs[0].residual(&mut r, false);
            }
            Tagged::Vector(k) => {
                self.gather(k, &mut r)?;
                self.scale_rows(&mut r, None);
                self.hangs[0].residual(&mut r, false);
                self.replace_rows(k, &mut r);
            }
            Tagged::Matrix(_) => {}
        }
        Ok(r)
    }

    /// Contributions of the terms with tag `k`, without nodal conditions.
    fn gather(&self, k: u8, r: &mut [f64]) -> Result<()> {
        let st = self.fields.state();
        let mut one = vec![0.0; r.len()];
        for pick in [Pick::Vector(k), Pick::Abs(k)] {
            let parts = Parts { pick, ..Parts::ALL };
            self.asm.residual(&self.physics, &st, parts, &mut one)?;
            r.iter_mut().zip(&one).for_each(|(a, b)| *a += b);
        }
        Ok(())
    }
    fn replace_rows(&self, k: u8, r: &mut [f64]) {
        let st = self.fields.state();
        // upstream gives no absolute values of these
        (self.asm).tagged_nodal_bcs(&self.physics, &st, Pick::Vector(k), r, None);
    }

    /// Diagonal of the matrix with tag `k` at the present state.
    fn diagonal(&self, k: u8, scaled: bool) -> Result<Vec<f64>> {
        let st = self.fields.state();
        let (mut r, mut j) = (vec![0.0; self.fields.u.len()], self.matrix()?);
        let pick = Pick::Matrix(k);
        let parts = Parts {
            pick,
            lump: self.options.lump,
            ..Parts::ALL
        };
        (self.asm).jacobian(&self.physics, &st, parts, &mut r, &mut j)?;
        if k == 0 {
            self.tie(&mut r, Some(&mut j), false)?;
            self.add_lumped(&mut r, Some(&mut j), false);
        }
        if scaled {
            self.scale_rows(&mut r, Some(&mut j));
        }
        self.hangs[0].matrix(&mut j, false)?;
        (self.asm).tagged_nodal_bcs(&self.physics, &st, pick, &mut r, Some(&mut j));
        Ok((0..r.len())
            .map(|i| j.find(i, i).map_or(0.0, |e| j.val[e]))
            .collect())
    }

    /// Keeps the diagonals that something reads. Runs where a Jacobian is used.
    pub(crate) fn note_diagonals(&mut self) -> Result<()> {
        for i in 0..self.notes.read.len() {
            if let Tagged::Matrix(k) = self.notes.read[i].0 {
                self.notes.read[i].1 = self.diagonal(k, true)?;
            }
        }
        for i in 0..self.notes.kept.len() {
            self.notes.kept[i].1 = self.diagonal(self.notes.kept[i].0, false)?;
        }
        Ok(())
    }

    /// Keeps the vectors that something reads, at the end of a solve, and fills the auxiliary
    /// variables that save contributions.
    pub(crate) fn note_vectors(&mut self) -> Result<()> {
        for i in 0..self.notes.read.len() {
            let t = self.notes.read[i].0;
            if !matches!(t, Tagged::Matrix(_)) {
                self.notes.read[i].1 = self.tagged(t)?;
            }
        }
        let mut from = Vec::new();
        for s in &self.notes.saves {
            from.push(match s.diagonal {
                true => {
                    let kept = self.notes.kept.iter().find(|k| k.0 == s.bit);
                    kept.map(|k| k.1.clone()).unwrap_or_default()
                }
                false => {
                    let mut r = vec![0.0; self.fields.u.len()];
                    self.gather(s.bit, &mut r)?;
                    self.replace_rows(s.bit, &mut r);
                    r
                }
            });
        }
        let mut aux = std::mem::take(&mut self.fields.aux);
        for s in &self.notes.saves {
            for d in self.asm.aux().var_dofs(self.asm.mesh(), s.var) {
                aux[d as usize] = 0.0;
            }
        }
        for (s, from) in self.notes.saves.iter().zip(&from) {
            self.copy_entries(from, s.of, s.var, None, &mut aux);
        }
        self.fields.aux = aux;
        Ok(())
    }

    /// Copies the entries of the unknown `of` to the same places of the auxiliary variable
    /// `var`, on some blocks.
    fn copy_entries(
        &self,
        from: &[f64],
        of: usize,
        var: usize,
        blocks: Option<&[i32]>,
        aux: &mut [f64],
    ) {
        let (mesh, dofs, map) = (self.asm.mesh(), self.asm.dofs(), self.asm.aux());
        if map.vars[var].fe.is_scalar() {
            if let (Some(i), Some(k)) = (dofs.node_dof(of, 0), map.node_dof(var, 0)) {
                aux[k] = from[i];
            }
            return;
        }
        let (mut a, mut b) = (Vec::new(), Vec::new());
        for e in 0..mesh.n_elems() {
            if blocks.is_some_and(|b| !b.contains(&mesh.subdomain[e])) {
                continue;
            }
            a.clear();
            b.clear();
            dofs.elem_dofs(mesh, of, e, &mut a);
            map.elem_dofs(mesh, var, e, &mut b);
            for (&i, &k) in a.iter().zip(&b) {
                aux[k as usize] = from[i as usize];
            }
        }
    }

    /// Runs the auxiliary kernel `k`, which copies `c`.
    pub(crate) fn copy_tag(&self, k: usize, c: &TagCopy, aux: &mut [f64]) {
        let a = &self.aux[k];
        let Some((_, from)) = self.notes.read.iter().find(|r| r.0 == c.from) else {
            return;
        };
        let mut from = std::borrow::Cow::Borrowed(from);
        if c.unscaled {
            let f = self.factor(c.of);
            from.to_mut().iter_mut().for_each(|v| *v /= f);
        }
        let Some(boundaries) = &a.boundaries else {
            self.copy_entries(&from, c.of, a.var, Some(&a.blocks), aux);
            return;
        };
        let (mesh, dofs, map) = (self.asm.mesh(), self.asm.dofs(), self.asm.aux());
        if !map.vars[a.var].fe.is_nodal() {
            let sides = boundaries.iter().filter_map(|b| mesh.side_sets.get(b));
            let (mut x, mut y) = (Vec::new(), Vec::new());
            for &(e, _) in sides.flatten() {
                dofs.elem_dofs(mesh, c.of, e as usize, &mut x);
                map.elem_dofs(mesh, a.var, e as usize, &mut y);
            }
            (y.iter().zip(&x)).for_each(|(&k, &i)| aux[k as usize] = from[i as usize]);
            return;
        }
        for &n in (boundaries.iter().filter_map(|b| mesh.node_sets.get(b))).flatten() {
            if let (Some(i), Some(k)) = (dofs.node_dof(c.of, n), map.node_dof(a.var, n)) {
                aux[k] = from[i];
            }
        }
    }
}

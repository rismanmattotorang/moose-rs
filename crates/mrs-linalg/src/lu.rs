// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Left-looking sparse LU (Gilbert and Peierls) with threshold partial pivoting.

use crate::Csr;
use mrs_core::{Error, Result};

/// A row is preferred as pivot if its entry is at least this fraction of the column maximum.
const DIAG_PREFERENCE: f64 = 0.1;

/// Factors of `P A Q = L U`, stored by columns.
#[derive(Debug)]
pub struct Lu {
    n: usize,
    /// Column order: `q[k]` is the original column eliminated at step `k`.
    q: Vec<u32>,
    /// `pinv[original row] = step at which it was the pivot`.
    pinv: Vec<u32>,
    lp: Vec<usize>,
    li: Vec<u32>,
    lx: Vec<f64>,
    up: Vec<usize>,
    ui: Vec<u32>,
    ux: Vec<f64>,
    diag: Vec<f64>,
}

const FREE: u32 = u32::MAX;

impl Lu {
    /// Factors `a`; `perm[new] = old` is a fill-reducing order of the columns.
    pub fn new(a: &Csr, perm: &[u32]) -> Result<Self> {
        let n = a.n();
        // column storage of A
        let mut cp = vec![0usize; n + 1];
        a.col.iter().for_each(|&j| cp[j as usize + 1] += 1);
        (0..n).for_each(|j| cp[j + 1] += cp[j]);
        let mut next = cp.clone();
        let mut ci = vec![0u32; a.col.len()];
        let mut cx = vec![0.0; a.col.len()];
        for i in 0..n {
            let (c, v) = a.row(i);
            for (&j, &v) in c.iter().zip(v) {
                let k = &mut next[j as usize];
                ci[*k] = i as u32;
                cx[*k] = v;
                *k += 1;
            }
        }
        let mut f = Self {
            n,
            q: perm.to_vec(),
            pinv: vec![FREE; n],
            lp: vec![0],
            li: Vec::new(),
            lx: Vec::new(),
            up: vec![0],
            ui: Vec::new(),
            ux: Vec::new(),
            diag: Vec::with_capacity(n),
        };
        let mut x = vec![0.0; n];
        let mut mark = vec![usize::MAX; n];
        let mut topo: Vec<u32> = Vec::new();
        let mut stack: Vec<(u32, usize)> = Vec::new();
        for k in 0..n {
            let j = f.q[k] as usize;
            // symbolic: rows reachable from the column through L, in reverse topological order
            topo.clear();
            for &r in &ci[cp[j]..cp[j + 1]] {
                if mark[r as usize] == k {
                    continue;
                }
                mark[r as usize] = k;
                stack.push((r, 0));
                while let Some(&mut (r, ref mut pos)) = stack.last_mut() {
                    let s = f.pinv[r as usize];
                    let children: &[u32] = if s == FREE {
                        &[]
                    } else {
                        &f.li[f.lp[s as usize]..f.lp[s as usize + 1]]
                    };
                    if let Some(&c) = children.get(*pos) {
                        *pos += 1;
                        if mark[c as usize] != k {
                            mark[c as usize] = k;
                            stack.push((c, 0));
                        }
                    } else {
                        topo.push(r);
                        stack.pop();
                    }
                }
            }
            for p in cp[j]..cp[j + 1] {
                x[ci[p] as usize] = cx[p];
            }
            // numeric: sparse triangular solve
            let mut max = 0.0f64;
            for &r in topo.iter().rev() {
                let s = f.pinv[r as usize];
                let v = x[r as usize];
                if s == FREE {
                    max = max.max(v.abs());
                    continue;
                }
                f.ui.push(s);
                f.ux.push(v);
                if v != 0.0 {
                    let s = s as usize;
                    for p in f.lp[s]..f.lp[s + 1] {
                        x[f.li[p] as usize] -= f.lx[p] * v;
                    }
                }
            }
            if max == 0.0 || !max.is_finite() {
                return Err(Error::solve(format!(
                    "the matrix is singular: no pivot in column {j} (step {k} of {n})"
                )));
            }
            // keep the diagonal when it is large enough: less fill on nearly symmetric matrices
            let mut piv = j;
            if f.pinv[j] != FREE || mark[j] != k || x[j].abs() < DIAG_PREFERENCE * max {
                piv = topo
                    .iter()
                    .map(|&r| r as usize)
                    .find(|&r| f.pinv[r] == FREE && x[r].abs() == max)
                    .unwrap_or(j);
            }
            let d = x[piv];
            f.pinv[piv] = k as u32;
            f.diag.push(d);
            for &r in &topo {
                let r = r as usize;
                if f.pinv[r] == FREE && x[r] != 0.0 {
                    f.li.push(r as u32);
                    f.lx.push(x[r] / d);
                }
                x[r] = 0.0;
            }
            f.lp.push(f.li.len());
            f.up.push(f.ui.len());
        }
        // L in pivot order, for the solves
        for r in &mut f.li {
            *r = f.pinv[*r as usize];
        }
        Ok(f)
    }

    /// Number of stored entries of both factors.
    pub fn nnz(&self) -> usize {
        self.li.len() + self.ui.len() + self.n
    }

    /// Replaces the right-hand side `b` by the solution.
    pub fn solve(&self, b: &mut [f64]) {
        let mut y = vec![0.0; self.n];
        for (r, &s) in self.pinv.iter().enumerate() {
            y[s as usize] = b[r];
        }
        for k in 0..self.n {
            let v = y[k];
            if v != 0.0 {
                for p in self.lp[k]..self.lp[k + 1] {
                    y[self.li[p] as usize] -= self.lx[p] * v;
                }
            }
        }
        for k in (0..self.n).rev() {
            y[k] /= self.diag[k];
            let v = y[k];
            if v != 0.0 {
                for p in self.up[k]..self.up[k + 1] {
                    y[self.ui[p] as usize] -= self.ux[p] * v;
                }
            }
        }
        for (k, &c) in self.q.iter().enumerate() {
            b[c as usize] = y[k];
        }
    }
}

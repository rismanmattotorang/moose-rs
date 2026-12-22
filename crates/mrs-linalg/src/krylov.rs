// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Restarted flexible GMRES and incomplete LU without fill.

use crate::{Csr, dot, norm};
use mrs_core::{Error, Result};

/// Outcome of a Krylov solve.
#[derive(Clone, Debug, Default)]
pub struct KrylovStats {
    pub iterations: usize,
    pub residual: f64,
    pub converged: bool,
    /// Residual norm at the start and after each iteration.
    pub history: Vec<f64>,
}

/// ILU(0) factors on the pattern of the matrix.
#[derive(Debug)]
pub struct Ilu0 {
    f: Csr,
    diag: Vec<usize>,
}

impl Ilu0 {
    pub fn new(a: &Csr) -> Result<Self> {
        let n = a.n();
        let mut f = a.clone();
        let diag = (0..n)
            .map(|i| {
                f.find(i, i)
                    .ok_or_else(|| Error::solve(format!("row {i} has no diagonal entry")))
            })
            .collect::<Result<Vec<_>>>()?;
        let mut pos = vec![usize::MAX; n];
        for i in 0..n {
            let row = f.ptr[i]..f.ptr[i + 1];
            row.clone().for_each(|p| pos[f.col[p] as usize] = p);
            for p in f.ptr[i]..diag[i] {
                let k = f.col[p] as usize;
                let m = f.val[p] / f.val[diag[k]];
                f.val[p] = m;
                for q in diag[k] + 1..f.ptr[k + 1] {
                    let t = pos[f.col[q] as usize];
                    if t != usize::MAX {
                        f.val[t] -= m * f.val[q];
                    }
                }
            }
            row.for_each(|p| pos[f.col[p] as usize] = usize::MAX);
            let d = f.val[diag[i]];
            if d == 0.0 || !d.is_finite() {
                return Err(Error::solve(format!("ILU(0): zero pivot in row {i}")));
            }
        }
        Ok(Self { f, diag })
    }

    /// `z = (LU)^-1 r`.
    pub fn apply(&self, r: &[f64], z: &mut [f64]) {
        let f = &self.f;
        for i in 0..r.len() {
            let s: f64 = (f.ptr[i]..self.diag[i])
                .map(|p| f.val[p] * z[f.col[p] as usize])
                .sum();
            z[i] = r[i] - s;
        }
        for i in (0..r.len()).rev() {
            let s: f64 = (self.diag[i] + 1..f.ptr[i + 1])
                .map(|p| f.val[p] * z[f.col[p] as usize])
                .sum();
            z[i] = (z[i] - s) / f.val[self.diag[i]];
        }
    }
}

/// Solves `A x = b` from the initial guess `x` with right preconditioning, so that the reported
/// residual is the true one. The preconditioner may change between iterations.
pub fn gmres(
    a: &Csr,
    b: &[f64],
    x: &mut [f64],
    rtol: f64,
    atol: f64,
    max_it: usize,
    restart: usize,
    prec: impl FnMut(&[f64], &mut [f64]),
) -> KrylovStats {
    let action = |x: &[f64], y: &mut [f64]| a.mul(x, y);
    gmres_with(action, b, x, rtol, atol, max_it, restart, prec)
}

/// [`gmres`] for an operator given by its action on a vector.
pub fn gmres_with(
    mut a: impl FnMut(&[f64], &mut [f64]),
    b: &[f64],
    x: &mut [f64],
    rtol: f64,
    atol: f64,
    max_it: usize,
    restart: usize,
    mut prec: impl FnMut(&[f64], &mut [f64]),
) -> KrylovStats {
    let n = b.len();
    let tol = (rtol * norm(b)).max(atol);
    let mut st = KrylovStats::default();
    let mut w = vec![0.0; n];
    loop {
        a(x, &mut w);
        w.iter_mut().zip(b).for_each(|(w, b)| *w = b - *w);
        let beta = norm(&w);
        st.residual = beta;
        if st.history.is_empty() {
            st.history.push(beta);
        }
        if beta <= tol || !beta.is_finite() || st.iterations >= max_it {
            st.converged = beta <= tol;
            return st;
        }
        let start = beta;
        let mut v = vec![w.iter().map(|w| w / beta).collect::<Vec<f64>>()];
        let mut z: Vec<Vec<f64>> = Vec::new();
        let mut h: Vec<Vec<f64>> = Vec::new();
        let mut rot: Vec<(f64, f64)> = Vec::new();
        let mut g = vec![beta];
        while h.len() < restart && st.iterations < max_it {
            let k = h.len();
            let mut zk = vec![0.0; n];
            prec(&v[k], &mut zk);
            a(&zk, &mut w);
            z.push(zk);
            let mut hk = vec![0.0; k + 2];
            // modified Gram-Schmidt, twice for orthogonality to round-off
            for _ in 0..2 {
                for (i, vi) in v.iter().enumerate() {
                    let c = dot(&w, vi);
                    hk[i] += c;
                    w.iter_mut().zip(vi).for_each(|(w, v)| *w -= c * v);
                }
            }
            hk[k + 1] = norm(&w);
            let breakdown = hk[k + 1] <= 1e-300;
            if !breakdown {
                v.push(w.iter().map(|x| x / hk[k + 1]).collect());
            }
            for (i, &(c, s)) in rot.iter().enumerate() {
                (hk[i], hk[i + 1]) = (c * hk[i] + s * hk[i + 1], -s * hk[i] + c * hk[i + 1]);
            }
            let r = hk[k].hypot(hk[k + 1]);
            let (c, s) = if r > 0.0 {
                (hk[k] / r, hk[k + 1] / r)
            } else {
                (1.0, 0.0)
            };
            hk[k] = r;
            rot.push((c, s));
            g.push(-s * g[k]);
            g[k] *= c;
            h.push(hk);
            st.iterations += 1;
            st.history.push(g[k + 1].abs());
            if g[k + 1].abs() <= tol || breakdown {
                break;
            }
        }
        // back substitution
        let m = h.len();
        for i in (0..m).rev() {
            for j in i + 1..m {
                g[i] -= h[j][i] * g[j];
            }
            g[i] = if h[i][i] == 0.0 { 0.0 } else { g[i] / h[i][i] };
        }
        for (z, g) in z.iter().zip(&g) {
            x.iter_mut().zip(z).for_each(|(x, z)| *x += g * z);
        }
        // stagnation: a full cycle without progress will not improve
        a(x, &mut w);
        w.iter_mut().zip(b).for_each(|(w, b)| *w = b - *w);
        let end = norm(&w);
        if end > tol && end >= start * (1.0 - 1e-12) {
            st.residual = end;
            return st;
        }
    }
}

// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Sparse linear algebra for the native back end: CSR matrices, a direct solver with partial
//! pivoting and restarted flexible GMRES with ILU(0).
#![cfg_attr(not(feature = "petsc"), forbid(unsafe_code))]

mod krylov;
mod lu;
#[cfg(feature = "petsc")]
pub mod petsc;

pub use krylov::{Ilu0, KrylovStats, gmres, gmres_with};
pub use lu::Lu;

/// Square sparse matrix in compressed row storage with sorted columns.
#[derive(Clone, Debug, Default)]
pub struct Csr {
    pub ptr: Vec<usize>,
    pub col: Vec<u32>,
    pub val: Vec<f64>,
}

impl Csr {
    pub fn from_pattern(ptr: Vec<usize>, col: Vec<u32>) -> Self {
        let val = vec![0.0; col.len()];
        Self { ptr, col, val }
    }
    pub fn n(&self) -> usize {
        self.ptr.len().saturating_sub(1)
    }
    pub fn row(&self, i: usize) -> (&[u32], &[f64]) {
        let r = self.ptr[i]..self.ptr[i + 1];
        (&self.col[r.clone()], &self.val[r])
    }
    /// Position of entry `(i, j)` in the value array.
    pub fn find(&self, i: usize, j: usize) -> Option<usize> {
        let s = self.ptr[i];
        self.col[s..self.ptr[i + 1]]
            .binary_search(&(j as u32))
            .ok()
            .map(|k| s + k)
    }
    pub fn get(&self, i: usize, j: usize) -> f64 {
        self.find(i, j).map_or(0.0, |k| self.val[k])
    }
    /// `y = A x`.
    pub fn mul(&self, x: &[f64], y: &mut [f64]) {
        for (i, y) in y.iter_mut().enumerate() {
            let (c, v) = self.row(i);
            *y = c.iter().zip(v).map(|(&c, v)| v * x[c as usize]).sum();
        }
    }
    pub fn frobenius(&self) -> f64 {
        norm(&self.val)
    }
    /// Reverse Cuthill-McKee ordering of the symmetrised pattern: `perm[new] = old`. The last
    /// `dense` unknowns, which couple to all others, are left out of it and stay at the end.
    pub fn rcm(&self, dense: usize) -> Vec<u32> {
        let n = self.n() - dense;
        let mut adj: Vec<Vec<u32>> = vec![Vec::new(); n];
        for i in 0..n {
            for &j in self.row(i).0 {
                if j as usize != i && (j as usize) < n {
                    adj[i].push(j);
                    adj[j as usize].push(i as u32);
                }
            }
        }
        for a in &mut adj {
            a.sort_unstable();
            a.dedup();
        }
        let bfs = |root: u32, seen: &mut Vec<bool>| {
            let mut order = vec![root];
            seen[root as usize] = true;
            let (mut head, mut level) = (0, 0);
            while head < order.len() {
                level = head;
                let end = order.len();
                while head < end {
                    let s = order.len();
                    for &w in &adj[order[head] as usize] {
                        if !std::mem::replace(&mut seen[w as usize], true) {
                            order.push(w);
                        }
                    }
                    order[s..].sort_by_key(|&w| (adj[w as usize].len(), w));
                    head += 1;
                }
            }
            (order, level)
        };
        let mut seen = vec![false; n];
        let mut perm = Vec::with_capacity(n);
        for s in 0..n {
            if seen[s] {
                continue;
            }
            // two sweeps towards a pseudo-peripheral start
            let mut root = s as u32;
            for _ in 0..2 {
                let (o, l) = bfs(root, &mut seen);
                root = o[l..]
                    .iter()
                    .copied()
                    .min_by_key(|&w| (adj[w as usize].len(), w))
                    .unwrap_or(root);
                o.iter().for_each(|&w| seen[w as usize] = false);
            }
            perm.extend(bfs(root, &mut seen).0);
        }
        perm.reverse();
        perm.extend(n as u32..self.n() as u32);
        perm
    }
    /// Sum over rows of the squared profile under `perm`: a cost estimate for [`Lu`].
    pub fn profile_cost(&self, perm: &[u32]) -> f64 {
        let mut inv = vec![0usize; perm.len()];
        perm.iter()
            .enumerate()
            .for_each(|(k, &o)| inv[o as usize] = k);
        (0..self.n())
            .map(|i| {
                let m = self
                    .row(i)
                    .0
                    .iter()
                    .map(|&j| inv[j as usize])
                    .min()
                    .unwrap_or(0);
                (inv[i].saturating_sub(m) as f64).powi(2)
            })
            .sum()
    }
}

pub fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}
pub fn norm(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Deterministic pseudo-random numbers in [0, 1).
    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> f64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            (self.0 >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    fn from_dense(a: &[Vec<f64>]) -> Csr {
        let mut m = Csr {
            ptr: vec![0],
            ..Csr::default()
        };
        for r in a {
            for (j, &v) in r.iter().enumerate() {
                if v != 0.0 {
                    m.col.push(j as u32);
                    m.val.push(v);
                }
            }
            m.ptr.push(m.col.len());
        }
        m
    }

    fn residual(a: &Csr, x: &[f64], b: &[f64]) -> f64 {
        let mut r = vec![0.0; b.len()];
        a.mul(x, &mut r);
        r.iter_mut().zip(b).for_each(|(r, b)| *r -= b);
        norm(&r) / norm(b)
    }

    #[test]
    fn lu_solves_unsymmetric_systems_that_need_pivoting() {
        let mut rng = Rng(88172645463325252);
        for n in [1, 2, 5, 20, 60] {
            for _ in 0..10 {
                let mut a = vec![vec![0.0; n]; n];
                for i in 0..n {
                    // a permuted diagonal guarantees structural rank; the diagonal is mostly zero
                    a[i][(i + n / 2) % n] = 1.0 + rng.next();
                    for _ in 0..3 {
                        let j = (rng.next() * n as f64) as usize;
                        a[i][j] += rng.next() - 0.5;
                    }
                }
                let m = from_dense(&a);
                let b: Vec<f64> = (0..n).map(|_| rng.next() + 0.1).collect();
                let mut x = b.clone();
                Lu::new(&m, &m.rcm(0)).unwrap().solve(&mut x);
                assert!(residual(&m, &x, &b) < 1e-9, "n = {n}");
            }
        }
    }

    #[test]
    fn singular_matrix_is_an_error() {
        let m = from_dense(&[vec![1.0, 2.0], vec![2.0, 4.0]]);
        assert!(Lu::new(&m, &m.rcm(0)).is_err());
    }

    #[test]
    fn singular_matrix_with_a_solution() {
        // the third row is the sum of the others, and the last unknown is anything
        let m = from_dense(&[
            vec![0.0, 2.0, 1.0, 0.0],
            vec![3.0, 0.0, 1.0, 0.0],
            vec![3.0, 2.0, 2.0, 0.0],
            vec![0.0, 0.0, 0.0, 0.0],
        ]);
        let b = [3.0, 4.0, 7.0, 0.0];
        for perm in [[0, 1, 2, 3], [3, 2, 1, 0], [2, 3, 0, 1]] {
            let mut x = b;
            assert!(Lu::new(&m, &perm).is_err());
            Lu::deficient(&m, &perm).unwrap().solve(&mut x);
            assert!(residual(&m, &x, &b) < 1e-14);
        }
    }

    #[test]
    fn gmres_matches_lu_on_convection_diffusion() {
        let n = 20;
        let mut a = vec![vec![0.0; n * n]; n * n];
        for i in 0..n * n {
            a[i][i] = 4.2;
            if i % n > 0 {
                a[i][i - 1] = -1.4;
            }
            if i % n + 1 < n {
                a[i][i + 1] = -0.6;
            }
            if i >= n {
                a[i][i - n] = -1.0;
            }
            if i + n < n * n {
                a[i][i + n] = -1.0;
            }
        }
        let m = from_dense(&a);
        let b = vec![1.0; n * n];
        let mut x = vec![0.0; n * n];
        let ilu = Ilu0::new(&m).unwrap();
        let s = gmres(&m, &b, &mut x, 1e-12, 1e-50, 500, 30, |r, z| {
            ilu.apply(r, z)
        });
        assert!(s.converged && residual(&m, &x, &b) < 1e-11);
        let mut y = b.clone();
        Lu::new(&m, &m.rcm(0)).unwrap().solve(&mut y);
        assert!(x.iter().zip(&y).all(|(x, y)| (x - y).abs() < 1e-9));
    }
}

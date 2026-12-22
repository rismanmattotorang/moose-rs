// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! The coloured scatter: unsynchronised addition of element contributions.

use std::cell::UnsafeCell;

/// A mutable slice that several threads may write at disjoint positions.
pub(crate) struct Shared<'a>(&'a [UnsafeCell<f64>]);

// SAFETY: `Shared` is private to this crate and all access goes through `add`, whose callers run
// it concurrently only for elements of one colour. `Assembler::new` verifies with
// `is_valid_coloring` that such elements have no degree of freedom below `n_local` in common,
// `add` leaves out all rows from `n_local` on, and `Assembler` never changes its mesh, numbering
// or colours afterwards, so no position is accessed by two threads at a time. `Wide::add` runs
// after the threads of a colour have finished.
unsafe impl Sync for Shared<'_> {}

impl<'a> Shared<'a> {
    pub fn new(s: &'a mut [f64]) -> Self {
        // SAFETY: the exclusive borrow is held for 'a, and `UnsafeCell<f64>` has the layout of `f64`.
        Self(unsafe { &*(std::ptr::from_mut(s) as *const [UnsafeCell<f64>]) })
    }
    fn add(&self, i: usize, v: f64) {
        // SAFETY: indexing is bounds-checked; exclusive access to position `i` is the
        // invariant stated at the `Sync` implementation.
        unsafe { *self.0[i].get() += v }
    }
}

/// Adds an element vector and, when `ke` is not empty, an element matrix (row-major) to the
/// global arrays. Rows and matrix positions touched are those of `dofs` only; a matrix entry
/// belongs to its row, so elements without common dofs touch disjoint entries. The rows from
/// `n_local` on, which all elements share, are left out; see [`Wide`].
pub(crate) fn add(
    n_local: usize,
    dofs: &[u32],
    re: &[f64],
    ke: &[f64],
    (ptr, col): (&[usize], &[u32]),
    r: &Shared,
    values: &Shared,
) {
    let n = dofs.len();
    let local = |d: u32| (d as usize) < n_local;
    for (&d, &v) in dofs.iter().zip(re).filter(|(d, _)| local(**d)) {
        r.add(d as usize, v);
    }
    if ke.is_empty() {
        return;
    }
    for (i, &d) in dofs.iter().enumerate().filter(|(_, d)| local(**d)) {
        add_row(d, dofs, &ke[i * n..(i + 1) * n], (ptr, col), values);
    }
}

fn add_row(d: u32, dofs: &[u32], ke: &[f64], (ptr, col): (&[usize], &[u32]), values: &Shared) {
    if ke.is_empty() {
        return;
    }
    let start = ptr[d as usize];
    let row = &col[start..ptr[d as usize + 1]];
    for (&c, &v) in dofs.iter().zip(ke) {
        // every pair of dofs of an element is in the pattern (`DofMap::sparsity`)
        match row.binary_search(&c) {
            Ok(k) => values.add(start + k, v),
            Err(_) => unreachable!("matrix entry ({d}, {c}) is not in the sparsity pattern"),
        }
    }
}

/// Contributions of one element to the rows of scalar unknowns. They are kept per element and
/// added in element order by one thread, so their sum does not depend on the number of threads.
#[derive(Default)]
pub(crate) struct Wide {
    dofs: Vec<u32>,
    /// Row, residual entry and matrix row over `dofs`.
    rows: Vec<(u32, f64, Vec<f64>)>,
}
impl Wide {
    pub fn new(n_local: usize, dofs: &[u32], re: &[f64], ke: &[f64]) -> Self {
        let n = dofs.len();
        let rows = (0..n)
            .filter(|&i| dofs[i] as usize >= n_local)
            .map(|i| {
                let k = ke.get(i * n..(i + 1) * n).unwrap_or_default();
                (dofs[i], re[i], k.to_vec())
            })
            .collect();
        Self {
            dofs: dofs.to_vec(),
            rows,
        }
    }
    pub fn add(&self, pattern: (&[usize], &[u32]), r: &Shared, values: &Shared) {
        for (d, re, ke) in &self.rows {
            r.add(*d as usize, *re);
            add_row(*d, &self.dofs, ke, pattern, values);
        }
    }
}

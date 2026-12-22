// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! The coloured scatter: unsynchronised addition of element contributions.

use std::cell::UnsafeCell;

/// A mutable slice that several threads may write at disjoint positions.
pub(crate) struct Shared<'a>(&'a [UnsafeCell<f64>]);

// SAFETY: `Shared` is private to this crate and all access goes through `add`, whose callers run
// it concurrently only for elements of one colour. `Assembler::new` verifies with
// `is_valid_coloring` that such elements have no degree of freedom in common, and `Assembler`
// never changes its mesh, numbering or colours afterwards, so no position is accessed by two
// threads at a time.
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
/// belongs to its row, so elements without common dofs touch disjoint entries.
pub(crate) fn add(
    dofs: &[u32],
    re: &[f64],
    ke: &[f64],
    (ptr, col): (&[usize], &[u32]),
    r: &Shared,
    values: &Shared,
) {
    let n = dofs.len();
    for (&d, &v) in dofs.iter().zip(re) {
        r.add(d as usize, v);
    }
    if ke.is_empty() {
        return;
    }
    for (i, &d) in dofs.iter().enumerate() {
        let start = ptr[d as usize];
        let row = &col[start..ptr[d as usize + 1]];
        for (&c, &v) in dofs.iter().zip(&ke[i * n..(i + 1) * n]) {
            // every pair of dofs of an element is in the pattern (`DofMap::sparsity`)
            match row.binary_search(&c) {
                Ok(k) => values.add(start + k, v),
                Err(_) => unreachable!("matrix entry ({d}, {c}) is not in the sparsity pattern"),
            }
        }
    }
}

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Sharing of the assembly among processes.
//!
//! Every process holds the whole problem and takes the same steps. Of each colour a process
//! computes its part of the elements only, and all processes exchange the contributions before
//! any of them is added. They are then added by every process in the order in which one process
//! alone adds them, so that the result has the same bits for any number of processes.

use mrs_core::Result;
use std::sync::{Arc, OnceLock};

/// A group of processes that run the same problem.
pub trait Share: Send + Sync {
    /// Number of this process, from zero.
    fn rank(&self) -> usize;
    /// Number of processes.
    fn size(&self) -> usize;
    /// Gives the numbers of this process to all others and returns those of all processes, in
    /// the order of their ranks.
    fn exchange(&self, mine: &[f64]) -> Result<Vec<f64>>;
}

static SHARE: OnceLock<Arc<dyn Share>> = OnceLock::new();

/// Lets all assemblers made from now on share their work. False if this was set before.
pub fn share_among(group: Arc<dyn Share>) -> bool {
    SHARE.set(group).is_ok()
}

/// The group, if there is more than one process.
pub(crate) fn group() -> Option<Arc<dyn Share>> {
    SHARE.get().filter(|g| g.size() > 1).cloned()
}

/// The part of `n` items that process `rank` of `size` computes.
pub(crate) fn part(n: usize, rank: usize, size: usize) -> std::ops::Range<usize> {
    n * rank / size..n * (rank + 1) / size
}

/// Mark of a process that could not compute its part.
const FAILED: f64 = -1.0;

/// Appends the contribution of one element.
pub(crate) fn pack(dofs: &[u32], re: &[f64], ke: &[f64], to: &mut Vec<f64>) {
    to.push(dofs.len() as f64);
    to.push(ke.len() as f64);
    to.extend(dofs.iter().map(|&d| f64::from(d)));
    to.extend_from_slice(re);
    to.extend_from_slice(ke);
}

/// What a process sends in place of its contributions when it failed.
pub(crate) fn failure() -> Vec<f64> {
    vec![FAILED]
}

/// Calls `each` with the unknowns, the vector and the matrix of every element in `all`. `None`
/// if a process failed or the numbers are not what `pack` wrote.
pub(crate) fn unpack(all: &[f64], mut each: impl FnMut(&[u32], &[f64], &[f64])) -> Option<()> {
    // first pass: nothing is added unless everything is sound
    let mut at = 0;
    while at < all.len() {
        let (n, k) = (*all.get(at)?, *all.get(at + 1)?);
        if !(n >= 0.0 && k >= 0.0) {
            return None;
        }
        at += 2 + 2 * n as usize + k as usize;
    }
    if at != all.len() {
        return None;
    }
    let mut dofs = Vec::new();
    at = 0;
    while at < all.len() {
        let (n, k) = (all[at] as usize, all[at + 1] as usize);
        let body = &all[at + 2..at + 2 + 2 * n + k];
        dofs.clear();
        dofs.extend(body[..n].iter().map(|&d| d as u32));
        each(&dofs, &body[n..2 * n], &body[2 * n..]);
        at += 2 + 2 * n + k;
    }
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parts_cover_all_items_once() {
        for n in [0, 1, 7, 64] {
            for size in 1..6 {
                let all: Vec<usize> = (0..size).flat_map(|r| part(n, r, size)).collect();
                assert_eq!(all, (0..n).collect::<Vec<_>>());
            }
        }
    }

    #[test]
    fn what_is_packed_comes_back() {
        let mut all = Vec::new();
        pack(&[3, 1], &[0.5, -2.0], &[1.0, 2.0, 3.0, 4.0], &mut all);
        pack(&[7], &[9.0], &[], &mut all);
        let mut seen = Vec::new();
        let done = unpack(&all, |d, r, k| {
            seen.push((d.to_vec(), r.to_vec(), k.to_vec()))
        });
        assert!(done.is_some());
        assert_eq!(
            seen[0],
            (vec![3, 1], vec![0.5, -2.0], vec![1.0, 2.0, 3.0, 4.0])
        );
        assert_eq!(seen[1], (vec![7], vec![9.0], vec![]));
    }

    #[test]
    fn a_failed_process_is_noticed() {
        let mut all = Vec::new();
        pack(&[3], &[0.5], &[], &mut all);
        all.extend(failure());
        assert!(unpack(&all, |_, _, _| panic!("nothing may be added")).is_none());
        assert!(unpack(&all[..2], |_, _, _| panic!("nothing may be added")).is_none());
    }
}

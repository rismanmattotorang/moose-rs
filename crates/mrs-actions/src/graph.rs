// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Ordering of objects by their dependencies (Proposition 7: resolved once, as a DAG).

use mrs_core::{Error, Loc, Result};

/// A valid execution order of `n` nodes, stable in the input order. `deps[i]` lists the nodes
/// that must precede `i`. A cycle is an error that names its members.
pub fn order(kind: &str, names: &[(String, Loc)], deps: &[Vec<usize>]) -> Result<Vec<usize>> {
    visit(0..deps.len(), deps).map_err(|cycle| {
        let list: Vec<&str> = cycle.iter().map(|&i| names[i].0.as_str()).collect();
        let text = list.join(" <- ");
        Error::input(format!(
            "Cyclic dependency detected in object ordering:\n {kind}:  {text}"
        ))
        .at(&names[cycle[0]].1)
    })
}

/// A cycle as MOOSE names it for mesh generators: entered from a node that no other needs, and
/// listed against the direction of the needs. Empty without a cycle.
pub fn cycle(deps: &[Vec<usize>]) -> Vec<usize> {
    let free = |i: &usize| !deps.iter().any(|d| d.contains(i));
    let roots = (0..deps.len()).filter(free).chain(0..deps.len());
    let mut found = visit(roots, deps).err().unwrap_or_default();
    found.reverse();
    found
}

/// The nodes with those that they need first, or a cycle, whose first node is also its last.
fn visit(
    roots: impl Iterator<Item = usize>,
    deps: &[Vec<usize>],
) -> std::result::Result<Vec<usize>, Vec<usize>> {
    // 0 = new, 1 = on the current path, 2 = done; iterative, so that long chains are safe
    let mut state = vec![0u8; deps.len()];
    let mut out = Vec::with_capacity(deps.len());
    for root in roots {
        let mut path = vec![(root, 0)];
        while let Some((i, k)) = path.pop() {
            if k == 0 {
                if state[i] == 2 {
                    continue;
                }
                state[i] = 1;
            }
            match deps[i].get(k) {
                None => {
                    state[i] = 2;
                    out.push(i);
                }
                Some(&d) => {
                    path.push((i, k + 1));
                    if state[d] == 1 {
                        let at = path.iter().position(|&(p, _)| p == d).unwrap_or(0);
                        let mut cycle: Vec<usize> = path[at..].iter().map(|p| p.0).collect();
                        cycle.push(d);
                        return Err(cycle);
                    }
                    if state[d] == 0 {
                        path.push((d, 0));
                    }
                }
            }
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    fn names(n: usize) -> Vec<(String, Loc)> {
        (0..n).map(|i| (format!("n{i}"), Loc::default())).collect()
    }
    #[test]
    fn orders_and_detects_cycles() {
        assert_eq!(
            order("x", &names(4), &[vec![2], vec![], vec![1], vec![2, 0]]).unwrap(),
            [1, 2, 0, 3]
        );
        let e = order("Materials", &names(3), &[vec![], vec![2], vec![1]]).unwrap_err();
        assert!(e.message.contains("n1 <- n2 <- n1"), "{}", e.message);
        assert!(order("x", &names(1), &[vec![0]]).is_err());
        assert_eq!(cycle(&[vec![2], vec![0], vec![0], vec![2]]), [0, 2, 0]);
        // a chain far deeper than the call stack would allow recursively
        let n = 200_000;
        let deps: Vec<_> = (0..n)
            .map(|i| if i + 1 < n { vec![i + 1] } else { vec![] })
            .collect();
        assert_eq!(order("x", &names(n), &deps).unwrap()[0], n - 1);
    }
}

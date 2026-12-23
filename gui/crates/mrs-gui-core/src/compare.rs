// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Differences between two inputs by meaning: blocks and parameters, not lines of text.

use crate::document::{Document, parent};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Change {
    Added,
    Removed,
    Changed,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Difference {
    pub path: String,
    pub change: Change,
    pub is_block: bool,
    pub before: String,
    pub after: String,
}

/// Differences of `new` from `old`, in the order of the text. A block that is there only once
/// is one difference; its content is not listed.
pub fn compare(old: &Document, new: &Document) -> Vec<Difference> {
    let blocks = |d: &Document| -> Vec<String> {
        let mut out: Vec<String> = Vec::new();
        for s in &d.outline().sections {
            if !out.contains(&s.path) {
                out.push(s.path.clone());
            }
        }
        out
    };
    let fields = |d: &Document| -> BTreeMap<String, String> {
        // spacing inside a value has no meaning
        let tidy = |v: String| v.split_whitespace().collect::<Vec<_>>().join(" ");
        let all = d.outline().fields.iter();
        all.filter_map(|f| Some((f.path.clone(), tidy(d.value(&f.path)?))))
            .collect()
    };
    let (a, b) = (blocks(old), blocks(new));
    let (x, y) = (fields(old), fields(new));
    let mut out = Vec::new();
    let mut only = |here: &[String], there: &[String], change| {
        for p in here.iter().filter(|p| !there.contains(p)) {
            if parent(p).is_empty() || there.iter().any(|q| q == parent(p)) {
                out.push(Difference {
                    path: p.clone(),
                    change,
                    is_block: true,
                    before: String::new(),
                    after: String::new(),
                });
            }
        }
    };
    only(&a, &b, Change::Removed);
    only(&b, &a, Change::Added);
    let in_both = |p: &str| {
        let around = parent(p);
        around.is_empty() || (a.iter().any(|q| q == around) && b.iter().any(|q| q == around))
    };
    let mut keys: Vec<&String> = x.keys().chain(y.keys()).collect();
    keys.sort();
    keys.dedup();
    for p in keys.into_iter().filter(|p| in_both(p)) {
        let (before, after) = (x.get(p), y.get(p));
        if before != after {
            out.push(Difference {
                path: p.clone(),
                change: match (before, after) {
                    (None, _) => Change::Added,
                    (_, None) => Change::Removed,
                    _ => Change::Changed,
                },
                is_block: false,
                before: before.cloned().unwrap_or_default(),
                after: after.cloned().unwrap_or_default(),
            });
        }
    }
    let place = |d: &Difference| {
        let of = |doc: &Document| {
            let o = doc.outline();
            let s = o.section(&d.path).map(|s| s.line);
            s.or_else(|| o.field(&d.path).map(|f| f.line))
        };
        of(new).or_else(|| of(old)).unwrap_or(0)
    };
    out.sort_by_key(place);
    out
}

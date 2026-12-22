//! Bundle planner (oracle component O3).
//!
//! A bundle is the set of missing objects of one test directory. Bundles are ranked by missing
//! objects per unlocked case; no optimality is claimed (`SPECS.md` §10.2, Prop. 9).

use crate::{Res, corpus, moose, root};
use std::collections::{BTreeMap, BTreeSet, HashSet};

fn ported() -> Res<HashSet<String>> {
    let list = std::fs::read_to_string(root().join("tests/ported-objects.txt"))?;
    Ok(list
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty())
        .map(str::to_string)
        .collect())
}

struct Bundle {
    missing: BTreeSet<String>,
    cases: usize,
}

pub fn plan(args: &[&str]) -> Res<()> {
    let top = match args {
        ["--top", n] => n.parse()?,
        _ => 25,
    };
    let ported = ported()?;
    let mut bundles: BTreeMap<String, Bundle> = BTreeMap::new();
    let (mut total, mut ready) = (0, 0);
    let mut demand: BTreeMap<String, usize> = BTreeMap::new();
    for spec in corpus::specs() {
        let dir = spec.parent().ok_or("spec without directory")?;
        let Ok(node) = mrs_hit::parse("tests", &std::fs::read_to_string(&spec)?) else {
            continue;
        };
        for case in corpus::cases(&node) {
            let Some(input) = case.input else { continue };
            let Ok(text) = std::fs::read(dir.join(&input)) else {
                continue;
            };
            let Ok(mut n) = mrs_hit::parse("input", &String::from_utf8_lossy(&text)) else {
                continue;
            };
            // Overrides may select other object types; a malformed override leaves the input as is.
            let hit_args: Vec<String> = case
                .cli_args
                .iter()
                .filter(|a| !a.starts_with('-') && a.contains('='))
                .cloned()
                .collect();
            let _ = mrs_hit::parse_with_overrides(&mut n, &hit_args);
            total += 1;
            let missing: BTreeSet<String> = corpus::objects(&n)
                .into_iter()
                .map(|(_, t)| t)
                .filter(|t| !ported.contains(t) && !t.contains("${"))
                .collect();
            if missing.is_empty() {
                ready += 1;
                continue;
            }
            for m in &missing {
                *demand.entry(m.clone()).or_default() += 1;
            }
            let key = dir
                .strip_prefix(moose())
                .unwrap_or(dir)
                .to_string_lossy()
                .into_owned();
            let b = bundles.entry(key).or_insert(Bundle {
                missing: BTreeSet::new(),
                cases: 0,
            });
            b.missing.extend(missing);
            b.cases += 1;
        }
    }
    println!("{ready} of {total} cases with an input use only ported objects\n");
    let mut ranked: Vec<_> = bundles.into_iter().collect();
    ranked.sort_by(|a, b| {
        let cost = |x: &Bundle| x.missing.len() as f64 / x.cases as f64;
        cost(&a.1)
            .total_cmp(&cost(&b.1))
            .then(b.1.cases.cmp(&a.1.cases))
            .then(a.0.cmp(&b.0))
    });
    println!("next bundles (missing objects per unlocked case):");
    for (dir, b) in ranked.iter().take(top) {
        let names: Vec<_> = b.missing.iter().take(6).cloned().collect();
        println!(
            "{:>4} cases {:>3} objects  {dir}  [{}]",
            b.cases,
            b.missing.len(),
            names.join(" ")
        );
    }
    let mut d: Vec<_> = demand.into_iter().collect();
    d.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    println!("\nmost demanded missing objects:");
    for (name, n) in d.iter().take(top) {
        println!("{n:>5}  {name}");
    }
    Ok(())
}

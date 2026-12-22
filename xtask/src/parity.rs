//! Parity tracker: turns runner reports into a table, checks failures against the list of
//! known exceptions, and compares the parameters of ported classes with those of MOOSE.

use crate::{Res, root};
use serde_json::Value;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fmt::Write as _;

/// `tests/exceptions.txt`: one `name | reason` per line.
fn exceptions() -> Res<BTreeMap<String, String>> {
    let text = std::fs::read_to_string(root().join("tests/exceptions.txt"))?;
    let mut out = BTreeMap::new();
    for l in text
        .lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with('#'))
    {
        let (name, why) = l
            .split_once('|')
            .ok_or_else(|| format!("exceptions.txt: no reason in '{l}'"))?;
        out.insert(name.trim().to_string(), why.trim().to_string());
    }
    Ok(out)
}

/// Merges reports into `docs/PARITY.md` and fails on failures that are not listed.
pub fn track(reports: &[&str]) -> Res<()> {
    if reports.is_empty() {
        return Err("give the reports written by `moose-rs test --report`".into());
    }
    let mut results: BTreeMap<String, (String, String)> = BTreeMap::new();
    for f in reports {
        let v: Value = serde_json::from_str(&std::fs::read_to_string(f)?)?;
        for r in v.as_array().ok_or("a report is a list")? {
            let s = |k: &str| r[k].as_str().unwrap_or_default().to_string();
            results.insert(s("name"), (s("status"), s("reason")));
        }
    }
    let known = exceptions()?;
    let mut table: BTreeMap<&str, [usize; 4]> = BTreeMap::new();
    let mut new = Vec::new();
    let mut listed = Vec::new();
    for (name, (status, reason)) in &results {
        let group = name.split(['/', '.']).next().unwrap_or(name);
        let k = match status.as_str() {
            "passed" => 0,
            "failed" => 1,
            "not_ported" => 2,
            _ => 3,
        };
        table.entry(group).or_default()[k] += 1;
        match (k, known.get(name)) {
            (1, Some(why)) => listed.push((name, why)),
            (1, None) => new.push((name, reason)),
            (0, Some(_)) => {
                println!("note: {name} passes now; remove it from tests/exceptions.txt")
            }
            _ => {}
        }
    }
    let mut md = String::from(
        "# Parity with the MOOSE test corpus\n\n\
         Written by `cargo xtask parity`; do not edit. The specs, inputs, gold files and tolerances are\n\
         those of the pinned MOOSE tree and are used unchanged. *Not ported* means that moose-rs\n\
         stopped with a `NOT PORTED` error that names the missing feature. *Skipped* tests need\n\
         MPI, optional libraries, or a test that did not pass.\n\n\
         | Directory of `test/tests` | Passed | Failed | Not ported | Skipped | Total |\n\
         |---|---:|---:|---:|---:|---:|\n",
    );
    let mut sum = [0; 4];
    for (g, n) in &table {
        (0..4).for_each(|k| sum[k] += n[k]);
        writeln!(
            md,
            "| {g} | {} | {} | {} | {} | {} |",
            n[0],
            n[1],
            n[2],
            n[3],
            n.iter().sum::<usize>()
        )?;
    }
    let total: usize = sum.iter().sum();
    writeln!(
        md,
        "| **Total** | **{}** | **{}** | **{}** | **{}** | **{total}** |",
        sum[0], sum[1], sum[2], sum[3]
    )?;
    if !listed.is_empty() {
        md.push_str("\n## Known failures\n\n");
        for (name, why) in &listed {
            writeln!(md, "* `{name}`: {why}")?;
        }
    }
    std::fs::write(root().join("docs/PARITY.md"), md)?;
    println!(
        "{} passed, {} failed, {} not ported, {} skipped, {total} in total",
        sum[0], sum[1], sum[2], sum[3]
    );
    if new.is_empty() {
        return Ok(());
    }
    for (name, reason) in &new {
        println!("NEW FAILURE {name}: {}", reason.replace('\n', " "));
    }
    Err(format!(
        "{} failures are not listed in tests/exceptions.txt",
        new.len()
    )
    .into())
}

/// Parameters of every class in the syntax dump of MOOSE (`moose_test-opt --json`).
fn upstream_classes(v: &Value, out: &mut HashMap<String, Value>) {
    if let Value::Object(m) = v {
        for (k, x) in m {
            if (k == "subblock_types" || k == "types") && x.is_object() {
                for (class, c) in x.as_object().into_iter().flatten() {
                    if c["parameters"].is_object() {
                        out.entry(class.clone())
                            .or_insert_with(|| c["parameters"].clone());
                    }
                }
            }
            upstream_classes(x, out);
        }
    }
}

/// Compares names, required flags and defaults of parameters.
pub fn schema(upstream: &str, ours: &str) -> Res<()> {
    let text = std::fs::read_to_string(upstream)?;
    // the dump is framed by marker lines
    let body = text
        .split_once("**START JSON DATA**")
        .map_or(&text[..], |(_, b)| b);
    let body = body
        .split_once("**END JSON DATA**")
        .map_or(body, |(b, _)| b);
    let mut theirs = HashMap::new();
    upstream_classes(&serde_json::from_str(body.trim())?, &mut theirs);
    let ours: Value = serde_json::from_str(&std::fs::read_to_string(ours)?)?;
    let same = |a: &str, b: &str| {
        let norm = |s: &str| {
            s.split_whitespace()
                .map(str::to_lowercase)
                .collect::<Vec<_>>()
        };
        let (a, b) = (norm(a), norm(b));
        a.len() == b.len()
            && a.iter().zip(&b).all(|(x, y)| {
                x == y || matches!((x.parse::<f64>(), y.parse::<f64>()), (Ok(p), Ok(q)) if p == q)
            })
    };
    let (mut classes, mut params, mut problems) = (0, 0, BTreeSet::new());
    for (class, decls) in ours.as_object().ok_or("our schema is an object")? {
        let Some(up) = theirs.get(class).and_then(Value::as_object) else {
            problems.insert(format!("{class}: not in the dump of MOOSE"));
            continue;
        };
        classes += 1;
        for (name, d) in decls.as_object().into_iter().flatten() {
            if name == "type" {
                continue;
            }
            let Some(u) = up.get(name) else {
                problems.insert(format!("{class}/{name}: does not exist in MOOSE"));
                continue;
            };
            params += 1;
            let need = u["required"].as_bool().unwrap_or(false);
            if need != d["required"].as_bool().unwrap_or(false) {
                problems.insert(format!("{class}/{name}: required is {need} in MOOSE"));
            }
            if d["ported"] == true {
                let (a, b) = (
                    u["default"].as_str().unwrap_or(""),
                    d["default"].as_str().unwrap_or(""),
                );
                if !need && !same(a, b) {
                    problems.insert(format!(
                        "{class}/{name}: default is '{a}' in MOOSE, '{b}' here"
                    ));
                }
            }
        }
        for name in up.keys() {
            if decls.get(name).is_none() {
                problems.insert(format!("{class}/{name}: unknown here"));
            }
        }
    }
    for p in &problems {
        println!("{p}");
    }
    println!(
        "{classes} classes, {params} parameters compared, {} differences",
        problems.len()
    );
    if problems.is_empty() {
        Ok(())
    } else {
        Err("the schemas differ".into())
    }
}

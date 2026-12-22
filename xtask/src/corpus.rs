//! Static index of the upstream test corpus (oracle component O2).

use crate::{Res, moose, root};
use mrs_hit::Node;
use rayon::prelude::*;
use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

/// Files below `dir` accepted by `keep`, sorted. Build output and `.git` are skipped.
pub fn files(dir: &Path, keep: &(dyn Fn(&Path) -> bool + Sync)) -> Vec<PathBuf> {
    let mut out = Vec::new();
    let mut stack = vec![dir.to_path_buf()];
    while let Some(d) = stack.pop() {
        let Ok(rd) = std::fs::read_dir(&d) else {
            continue;
        };
        for e in rd.flatten() {
            let p = e.path();
            match e.file_type() {
                Ok(t) if t.is_dir() => {
                    if e.file_name() != ".git" {
                        stack.push(p);
                    }
                }
                // symbolic links would count the linked file twice
                Ok(t) if t.is_file() && keep(&p) => out.push(p),
                _ => {}
            }
        }
    }
    out.sort();
    out
}

pub fn inputs() -> Vec<PathBuf> {
    files(&moose(), &|p| p.extension().is_some_and(|e| e == "i"))
}

pub fn specs() -> Vec<PathBuf> {
    files(&moose(), &|p| p.file_name().is_some_and(|n| n == "tests"))
}

fn rel(p: &Path) -> String {
    p.strip_prefix(moose())
        .unwrap_or(p)
        .to_string_lossy()
        .into_owned()
}

/// One test case of a spec file.
pub struct Case {
    pub name: String,
    pub tester: String,
    pub input: Option<String>,
    pub cli_args: Vec<String>,
}

/// Test cases of a spec, including those nested in requirement groups.
pub fn cases(spec: &Node) -> Vec<Case> {
    fn go(n: &Node, path: &str, out: &mut Vec<Case>) {
        for c in n.sections() {
            let p = if path.is_empty() {
                c.name().into()
            } else {
                format!("{path}/{}", c.name())
            };
            if let Some(tester) = c.str("type") {
                out.push(Case {
                    name: p.clone(),
                    tester,
                    input: c.str("input"),
                    cli_args: c
                        .str("cli_args")
                        .map(|s| s.split_whitespace().map(str::to_string).collect())
                        .unwrap_or_default(),
                });
            }
            go(c, &p, out);
        }
    }
    let mut out = Vec::new();
    for tests in spec.sections() {
        go(tests, "", &mut out);
    }
    out
}

/// `type = X` values of an input, with their top-level syntax block.
pub fn objects(input: &Node) -> Vec<(String, String)> {
    let mut out = Vec::new();
    input.walk(&mut |path, n| {
        if n.name() == "type"
            && let Some(t) = n.text()
        {
            out.push((path.split('/').next().unwrap_or("").to_string(), t));
        }
    });
    out.sort();
    out.dedup();
    out
}

pub fn index() -> Res<()> {
    let inputs = inputs();
    let specs = specs();
    let parsed: Vec<_> = inputs
        .par_iter()
        .map(|p| {
            let text = std::fs::read(p).unwrap_or_default();
            (
                rel(p),
                mrs_hit::parse(&rel(p), &String::from_utf8_lossy(&text)),
            )
        })
        .collect();
    let mut by_input = serde_json::Map::new();
    let mut usage: BTreeMap<String, usize> = BTreeMap::new();
    let mut failed = Vec::new();
    for (path, r) in &parsed {
        match r {
            Ok(n) => {
                let objs = objects(n);
                for (_, t) in &objs {
                    *usage.entry(t.clone()).or_default() += 1;
                }
                by_input.insert(path.clone(), json!(objs));
            }
            Err(e) => failed.push(format!("{e}")),
        }
    }
    let mut testers: BTreeMap<String, usize> = BTreeMap::new();
    let mut spec_index = serde_json::Map::new();
    let mut n_cases = 0;
    for p in &specs {
        let text = std::fs::read_to_string(p)?;
        match mrs_hit::parse(&rel(p), &text) {
            Ok(n) => {
                let cs = cases(&n);
                n_cases += cs.len();
                let list: Vec<Value> = cs
                    .iter()
                    .map(|c| {
                        *testers.entry(c.tester.clone()).or_default() += 1;
                        json!({"name": c.name, "tester": c.tester, "input": c.input,
                               "cli_args": c.cli_args})
                    })
                    .collect();
                spec_index.insert(rel(p), Value::Array(list));
            }
            Err(e) => failed.push(format!("{e}")),
        }
    }
    let dir = root().join("target/corpus");
    std::fs::create_dir_all(&dir)?;
    std::fs::write(
        dir.join("index.json"),
        serde_json::to_vec(&json!({"specs": spec_index, "inputs": by_input}))?,
    )?;
    let summary = json!({
        "moose_commit": "84fc6272",
        "inputs": inputs.len(), "specs": specs.len(), "cases": n_cases,
        "testers": testers, "distinct_object_types": usage.len(), "parse_failures": failed,
    });
    let out = root().join("tests/upstream-specs");
    std::fs::create_dir_all(&out)?;
    std::fs::write(
        out.join("summary.json"),
        serde_json::to_string_pretty(&summary)? + "\n",
    )?;
    println!("{}", serde_json::to_string_pretty(&summary)?);
    Ok(())
}

pub fn roundtrip() -> Res<()> {
    let inputs = inputs();
    let bad: Vec<String> = inputs
        .par_iter()
        .filter_map(|p| {
            let bytes = std::fs::read(p).ok()?;
            let text = String::from_utf8_lossy(&bytes);
            let a = match mrs_hit::parse(&rel(p), &text) {
                Ok(a) => a,
                Err(e) => return Some(format!("PARSE {e}")),
            };
            let once = mrs_hit::format(&a);
            let b = match mrs_hit::parse(&rel(p), &once) {
                Ok(b) => b,
                Err(e) => return Some(format!("REPARSE {e}")),
            };
            if !a.same_content(&b) {
                return Some(format!("CONTENT {}", rel(p)));
            }
            (mrs_hit::format(&b) != once).then(|| format!("UNSTABLE {}", rel(p)))
        })
        .collect();
    for b in &bad {
        println!("{b}");
    }
    println!(
        "{} of {} inputs parse and round-trip",
        inputs.len() - bad.len(),
        inputs.len()
    );
    let unexpected = bad
        .iter()
        .filter(|b| !INVALID.iter().any(|i| b.contains(i)))
        .count();
    println!(
        "{unexpected} unexpected failures ({} files are invalid HIT on purpose)",
        INVALID.len()
    );
    if unexpected == 0 && bad.len() == INVALID.len() {
        Ok(())
    } else {
        Err("the set of rejected files changed".into())
    }
}

/// Files that upstream's own parser must reject: three syntax-error tests and a template.
const INVALID: [&str; 4] = [
    "python/TestHarness/pbs_template.i",
    "test/tests/misc/check_error/checked_pointer_param_test.i",
    "test/tests/parser/hit_error/hit_error.i",
    "test/tests/usability/bad.i",
];

/// Byte-for-byte comparison of our canonical form with `hit format` built from upstream.
pub fn compare_with_upstream(hit: &str) -> Res<()> {
    let inputs = inputs();
    let bad: Vec<String> = inputs
        .par_iter()
        .filter_map(|p| {
            let up = std::process::Command::new(hit)
                .arg("format")
                .arg(p)
                .output()
                .ok()?;
            let bytes = std::fs::read(p).ok()?;
            let ours = mrs_hit::parse(&rel(p), &String::from_utf8_lossy(&bytes));
            match (up.status.success(), ours) {
                (true, Ok(n)) => {
                    let theirs = String::from_utf8_lossy(&up.stdout);
                    (theirs.trim_end() != mrs_hit::format(&n).trim_end())
                        .then(|| format!("DIFF {}", rel(p)))
                }
                (true, Err(e)) => Some(format!("ONLY-UPSTREAM-PARSES {e}")),
                (false, Ok(_)) => Some(format!("ONLY-WE-PARSE {}", rel(p))),
                (false, Err(_)) => None,
            }
        })
        .collect();
    for b in &bad {
        println!("{b}");
    }
    println!(
        "{} of {} inputs render identically",
        inputs.len() - bad.len(),
        inputs.len()
    );
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("{} differences", bad.len()).into())
    }
}

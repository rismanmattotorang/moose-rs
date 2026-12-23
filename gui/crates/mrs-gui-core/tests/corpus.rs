// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! The input model on the inputs of MOOSE. Runs if `MOOSE_DIR` names a checkout.

use mrs_gui_core::check::{Level, check};
use mrs_gui_core::document::{Document, Outline, unquote};
use mrs_gui_core::syntax::Syntax;
use std::path::{Path, PathBuf};

fn inputs(dir: &Path, out: &mut Vec<PathBuf>) {
    for e in std::fs::read_dir(dir).into_iter().flatten().flatten() {
        let p = e.path();
        let kind = e.file_type().unwrap();
        if kind.is_dir() {
            inputs(&p, out);
        } else if kind.is_file() && p.extension().is_some_and(|x| x == "i") {
            out.push(p);
        }
    }
}

fn corpus(below: &[&str]) -> Vec<PathBuf> {
    let Some(root) = std::env::var_os("MOOSE_DIR").map(PathBuf::from) else {
        eprintln!("skipped: MOOSE_DIR is not set");
        return Vec::new();
    };
    let mut all = Vec::new();
    below.iter().for_each(|b| inputs(&root.join(b), &mut all));
    all.sort();
    assert!(!all.is_empty());
    all
}

fn read(p: &Path) -> String {
    String::from_utf8_lossy(&std::fs::read(p).unwrap()).into_owned()
}

/// The outline finds the fields that the parser finds, and setting each to what it is changes
/// no character.
#[test]
fn outline_agrees_with_the_parser() {
    let all = corpus(&["test/tests", "modules", "tutorials", "examples"]);
    let (mut agreed, mut refused, mut fields) = (0, 0, 0);
    for p in &all {
        let text = read(p);
        let name = p.display();
        let theirs = mrs_hit::parse("input", &text);
        let ours = Outline::new(&text);
        match (theirs, ours) {
            (Ok(root), Ok(o)) => {
                let mut want = Vec::new();
                root.walk(&mut |path, n| {
                    if n.is_field() {
                        want.push((path.to_string(), n.text().unwrap()));
                    }
                });
                let mut got: Vec<(String, String)> = (o.fields.iter())
                    .map(|f| (f.path.clone(), unquote(&text[f.value.clone()])))
                    .collect();
                // an override replaces what it overrides in the tree of the parser
                if !text.contains(":=") && !text.contains(":override") {
                    want.sort();
                    got.sort();
                    assert_eq!(got, want, "{name}");
                }
                fields += got.len();
                agreed += 1;
            }
            (Err(_), Err(_)) => refused += 1,
            (t, o) => panic!("{name}: parser {:?}, outline {:?}", t.err(), o.err()),
        }
    }
    println!("{agreed} inputs with {fields} parameters agree, {refused} are refused by both");
}

/// One changed value changes that value only, in every input.
#[test]
fn edits_hit_their_parameter() {
    let all = corpus(&[
        "test/tests/kernels",
        "test/tests/bcs",
        "modules/heat_transfer/test",
    ]);
    let mut n = 0;
    for p in &all {
        let text = read(p);
        let d = Document::new(text.as_str());
        if d.error().is_some() || text.contains(":=") {
            continue;
        }
        let fields = &d.outline().fields;
        for k in (0..fields.len()).step_by(3) {
            let path = &fields[k].path;
            if fields.iter().position(|f| f.path == *path) != Some(k) {
                continue;
            }
            let mut e = d.clone();
            e.set(path, Some("new value")).unwrap();
            assert_eq!(e.error(), None, "{} {path}", p.display());
            assert_eq!(e.value(path).as_deref(), Some("new value"));
            for (f, g) in fields.iter().zip(&e.outline().fields) {
                assert_eq!(f.path, g.path);
                if f.path != *path {
                    let (a, b) = (&d.text()[f.value.clone()], &e.text()[g.value.clone()]);
                    assert_eq!(a, b);
                }
            }
            n += 1;
        }
    }
    println!("{n} edits");
}

/// Inputs that MOOSE accepts have no errors here. The built-in syntax is that of the framework
/// with the heat transfer module and without the classes of the test programs, so inputs with
/// other classes are left out.
#[test]
fn right_inputs_have_no_errors() {
    let all = corpus(&[
        "test/tests/kernels",
        "test/tests/bcs",
        "test/tests/materials",
        "test/tests/functions",
        "test/tests/postprocessors",
        "test/tests/mesh",
        "test/tests/executioners",
        "test/tests/outputs",
        "modules/heat_transfer/test",
    ]);
    let s = Syntax::built_in();
    let (mut n, mut wrong) = (0, Vec::new());
    for p in &all {
        let text = read(p);
        let d = Document::new(text.as_str());
        let known = |f: &mrs_gui_core::document::Field| {
            !f.path.ends_with("/type")
                || (d.value(&f.path)).is_some_and(|c| s.classes.contains_key(&c))
        };
        // no test of MOOSE runs this one, and its `sidesets` are called `boundary` by now
        if p.ends_with("radiation_transfer_action/cavity_with_pillar_vf.i") {
            assert!(check(&d, &s).iter().any(|f| f.path.ends_with("/boundary")));
            continue;
        }
        if d.error().is_some() || !d.outline().fields.iter().all(known) {
            continue;
        }
        n += 1;
        for f in check(&d, &s) {
            if f.level == Level::Error {
                wrong.push(format!("{}:{}: {}", p.display(), f.line, f.message));
            }
        }
    }
    println!("{n} inputs, {} errors", wrong.len());
    wrong.iter().take(60).for_each(|w| println!("{w}"));
    let most: usize = std::env::var("MOST_WRONG")
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(0);
    assert!(
        wrong.len() <= most,
        "{} errors in right inputs",
        wrong.len()
    );
}

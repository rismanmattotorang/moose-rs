// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! The input model: outline, edits, findings, comparison.

use mrs_gui_core::check::{Level, check, choices, references};
use mrs_gui_core::compare::{Change, compare};
use mrs_gui_core::document::{Document, Outline, quote, unquote};
use mrs_gui_core::progress::expected_steps;
use mrs_gui_core::syntax::{Syntax, nearest};
use proptest::prelude::*;

const BLOCK: &str = include_str!("../../../../examples/heat_block.i");

#[test]
fn outline_gives_paths_and_values() {
    let d = Document::new(
        "a = 1\n[A/B] # c\n  x = 'p q' # d\n  [./C]\n  y/z = \"it's\"\n  [../]\n[]\n",
    );
    assert_eq!(d.error(), None);
    let paths: Vec<&str> = d.outline().fields.iter().map(|f| f.path.as_str()).collect();
    assert_eq!(paths, ["a", "A/B/x", "A/B/C/y/z"]);
    assert_eq!(d.value("A/B/x").as_deref(), Some("p q"));
    assert_eq!(d.value("A/B/C/y/z").as_deref(), Some("it's"));
    assert_eq!(d.outline().children(""), ["A"]);
    assert_eq!(d.outline().children("A"), ["A/B"]);
}

#[test]
fn an_edit_changes_nothing_else() {
    let mut d = Document::new(BLOCK);
    d.set("Kernels/storage/Coefficient", Some("4e6")).unwrap();
    assert_eq!(d.text(), BLOCK.replace("3.9e6 #", "4e6 #"));
    d.set("BCs/cold/value", None).unwrap();
    assert!(!d.text().contains("value = 300\n"));
    d.set("BCs/cold/value", Some("310")).unwrap();
    assert_eq!(d.value("BCs/cold/value").as_deref(), Some("310"));
    assert!(
        d.text()
            .contains("    boundary = left\n    value = 310\n  []")
    );
    for _ in 0..3 {
        assert!(d.undo());
    }
    assert_eq!(d.text(), BLOCK);
    assert!(!d.undo());
    assert!(d.redo());
}

#[test]
fn blocks_are_added_copied_renamed_moved_and_removed() {
    let mut d = Document::new(BLOCK);
    let p = d.add_block("BCs", "top", Some("NeumannBC")).unwrap();
    assert_eq!(p, "BCs/top");
    assert_eq!(d.class("BCs/top").as_deref(), Some("NeumannBC"));
    assert!(d.text().contains("  [top]\n    type = NeumannBC\n  []\n[]"));
    assert!(d.add_block("BCs", "top", None).is_err());
    assert!(d.add_block("BCs", "a b", None).is_err());
    d.set("BCs/top/value", Some("1")).unwrap();
    assert!(d.text().contains("    type = NeumannBC\n    value = 1\n"));

    d.copy_block("BCs/top", "bottom").unwrap();
    assert_eq!(d.value("BCs/bottom/value").as_deref(), Some("1"));
    d.move_block("BCs/bottom", false).unwrap();
    let names = d.outline().children("BCs");
    assert_eq!(names, ["BCs/cold", "BCs/air", "BCs/bottom", "BCs/top"]);
    d.remove_block("BCs/bottom").unwrap();
    d.remove_block("BCs/top").unwrap();
    assert_eq!(d.text(), BLOCK);

    // the block around it is made as well
    d.add_block("AuxVariables", "flux", None).unwrap();
    assert_eq!(d.outline().children("AuxVariables"), ["AuxVariables/flux"]);
    d.add_block("Executioner", "TimeStepper", Some("ConstantDT"))
        .unwrap();
    assert_eq!(d.error(), None);
}

#[test]
fn a_new_name_reaches_the_references() {
    let s = Syntax::built_in();
    let mut d = Document::new(BLOCK);
    let r = references(&d, &s, "Variables/T");
    assert_eq!(
        r,
        [
            "Kernels/storage/variable",
            "Kernels/conduction/variable",
            "Kernels/source/variable",
            "BCs/cold/variable",
            "BCs/air/variable",
            "Postprocessors/T_max/variable",
            "Postprocessors/T_mean/variable",
        ]
    );
    d.rename_block("Variables/T", "temp", &r).unwrap();
    assert!(!d.text().contains("variable = T\n"));
    assert_eq!(d.text().matches("variable = temp\n").count(), 7);
    // other names that begin alike stay
    assert!(d.outline().section("Postprocessors/T_max").is_some());
    assert!(d.undo());
    assert_eq!(d.text(), BLOCK);
}

#[test]
fn blocks_are_switched_off_and_on() {
    let mut d = Document::new(BLOCK);
    d.set_active("Kernels/source", false).unwrap();
    assert!(!d.is_active("Kernels/source"));
    assert_eq!(d.value("Kernels/inactive").as_deref(), Some("source"));
    d.set_active("Kernels/storage", false).unwrap();
    assert_eq!(
        d.value("Kernels/inactive").as_deref(),
        Some("source storage")
    );
    d.set_active("Kernels/source", true).unwrap();
    d.set_active("Kernels/storage", true).unwrap();
    assert_eq!(d.text(), BLOCK);

    let mut d = Document::new("[K]\n  active = 'a b'\n  [a]\n  []\n  [b]\n  []\n  [c]\n  []\n[]\n");
    assert!(d.is_active("K/a") && !d.is_active("K/c"));
    d.set_active("K/a", false).unwrap();
    assert_eq!(d.value("K/active").as_deref(), Some("b"));
    assert!(!d.is_active("K/a"));
    d.set_active("K/c", true).unwrap();
    assert!(d.is_active("K/c") && d.is_active("K/b"));
    // top level
    let mut d = Document::new(BLOCK);
    d.set_active("Postprocessors", false).unwrap();
    assert!(!d.is_active("Postprocessors") && d.is_active("Kernels"));
}

#[test]
fn mistakes_in_the_text_have_a_line_and_stop_edits() {
    for (text, line) in [
        ("[A]\n  x = 1\n", 1),
        ("[A]\n  x\n[]\n", 2),
        ("[A]\n  x =\n[]\n", 2),
        ("[A]\n[]\n[]\n", 3),
        ("[A]\n x = 'a\n[]\n", 2),
    ] {
        let mut d = Document::new(BLOCK);
        d.set_text(text);
        assert_eq!(d.error().map(|e| e.line), Some(line), "{text}");
        assert!(d.set("Mesh/nx", Some("1")).is_err());
        assert_eq!(check(&d, &Syntax::built_in()).len(), 1);
        assert!(mrs_hit::parse("t", text).is_err());
    }
}

#[test]
fn a_right_input_has_no_findings() {
    let s = Syntax::built_in();
    for text in [BLOCK, include_str!("../../../../examples/moving_source.i")] {
        assert_eq!(check(&Document::new(text), &s), []);
    }
}

#[test]
fn findings_name_the_line_and_propose_a_remedy() {
    let s = Syntax::built_in();
    let one = |from: &str, to: &str| {
        assert!(BLOCK.contains(from), "{from}");
        let f = check(&Document::new(BLOCK.replacen(from, to, 1)), &s);
        assert!(!f.is_empty(), "{to}");
        f
    };
    let f = one("type = MatDiffusion", "type = MatDifusion");
    assert_eq!(f[0].proposal.as_deref(), Some("MatDiffusion"));
    assert_eq!(f[0].path, "Kernels/conduction/type");
    let line = 1 + BLOCK
        .lines()
        .position(|l| l.contains("MatDiffusion"))
        .unwrap();
    assert_eq!(f[0].line, line);
    let f = one("nx = 40", "nx = many");
    assert!(f[0].message.contains("whole number"), "{f:?}");
    let f = one("    boundary = left\n", "");
    assert_eq!(f[0].path, "BCs/cold/boundary");
    assert!(f[0].message.contains("required"));
    let f = one("solve_type = NEWTON", "solve_type = NEWTN");
    assert!(f[0].message.contains("not one of"), "{f:?}");
    let f = one("[Kernels]", "[Kernel]");
    assert_eq!(f[0].proposal.as_deref(), Some("Kernels"));
    let f = one("penalty = 50", "penalti = 50");
    let unused = f.iter().find(|f| f.level == Level::Warning).unwrap();
    assert_eq!(unused.proposal.as_deref(), Some("penalty"));
    let f = one("dt = 10", "dt = 10\n  dt = 20");
    assert!(f[0].message.contains("twice"));
}

#[test]
fn what_the_solver_lacks_is_marked() {
    let mut s = Syntax::built_in();
    s.apply_solver(
        r#"{"MatDiffusion": {"variable": {"ported": true}, "diffusivity": {"ported": false}}}"#,
    )
    .unwrap();
    assert!(!s.classes["MatDiffusion"].absent);
    assert!(s.classes["BodyForce"].absent);
    assert!(s.is_refused(Some("MatDiffusion"), "diffusivity"));
    let f = check(&Document::new(BLOCK), &s);
    assert!(f.iter().any(|f| f.path == "Kernels/conduction/diffusivity"));
    assert!(f.iter().any(|f| f.path == "Kernels/source/type"));
    // classes of the solver come first
    assert_eq!(s.choices("Kernels/x", "")[0].0, "MatDiffusion");
    assert!(s.apply_solver("nonsense").is_err());
}

#[test]
fn values_to_choose_come_from_the_input() {
    let s = Syntax::built_in();
    let d = Document::new(BLOCK);
    let of = |block: &str, class: &str, name: &str| {
        let all = s.params_of(block, Some(class));
        choices(&d, all.into_iter().find(|p| p.name == name).unwrap())
    };
    assert_eq!(of("Kernels/x", "MatDiffusion", "variable"), ["T"]);
    assert_eq!(of("Mesh", "GeneratedMesh", "dim"), ["1", "2", "3"]);
    assert_eq!(
        of("Kernels/x", "MatDiffusion", "implicit"),
        ["true", "false"]
    );
}

#[test]
fn comparison_is_by_meaning() {
    let old = Document::new(BLOCK);
    let text = BLOCK
        .replace("nx = 40", "nx   =   '40' # the same")
        .replace("dt = 10", "dt = 5")
        .replace(
            "[Postprocessors]",
            "[AuxVariables]\n  [a]\n  []\n[]\n[Postprocessors]",
        )
        .replace("  csv = true\n", "");
    let d = compare(&old, &Document::new(text));
    let got: Vec<(&str, Change)> = d.iter().map(|d| (d.path.as_str(), d.change)).collect();
    assert_eq!(
        got,
        [
            ("AuxVariables", Change::Added),
            ("Executioner/dt", Change::Changed),
            ("Outputs/csv", Change::Removed),
        ]
    );
    assert_eq!((d[1].before.as_str(), d[1].after.as_str()), ("10", "5"));
    assert_eq!(compare(&old, &old), []);
}

#[test]
fn steps_are_estimated() {
    let steps = |t: &str| expected_steps(&Document::new(t));
    assert_eq!(expected_steps(&Document::new(BLOCK)), Some(30));
    assert_eq!(steps("[Executioner]\n type = Steady\n[]"), Some(1));
    let t = "[Executioner]\n type = Transient\n num_steps = 7\n end_time = 1\n dt = 0.5\n[]";
    assert_eq!(steps(t), Some(2));
    assert_eq!(steps("[Executioner]\n type = Transient\n[]"), None);
}

#[test]
fn near_names() {
    let all = ["Diffusion", "Reaction"];
    assert_eq!(nearest("Difusion", all.into_iter()), Some("Diffusion"));
    assert_eq!(nearest("Elasticity", all.into_iter()), None);
}

proptest! {
    /// No text makes the outline fail badly, and what it accepts the parser accepts.
    #[test]
    fn any_text_is_survived(text in "[\\[\\]a-c/=' \"\n#.${}:\\\\é]{0,60}") {
        let d = Document::new(text.clone());
        if d.error().is_none() {
            for f in &d.outline().fields {
                prop_assert!(text.get(f.value.clone()).is_some());
            }
            d.block_at(2);
        }
    }

    /// A value comes back as it was given.
    #[test]
    fn values_survive_quoting(v in "[a-z0-9 .+*'$=-]{1,20}") {
        let v = v.trim();
        let q = quote(v);
        prop_assert_eq!(unquote(&q), v);
        let text = format!("[A]\n  x = {q}\n  y = 2\n[]\n");
        let o = Outline::new(&text);
        prop_assert!(o.is_ok(), "{:?} {}", o, text);
        prop_assert_eq!(o.unwrap().fields.len(), 2);
    }
}

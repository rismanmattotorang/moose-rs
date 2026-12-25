// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! The command line of `moose-rs` where it names an engine (decision D21).

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

fn repository() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn moose_rs(args: &[&str], folder: &Path) -> (Output, String, String) {
    let out = Command::new(env!("CARGO_BIN_EXE_moose-rs"))
        .args(args)
        .current_dir(folder)
        .output()
        .expect("moose-rs starts");
    let text = |b: &[u8]| String::from_utf8_lossy(b).into_owned();
    let (o, e) = (text(&out.stdout), text(&out.stderr));
    (out, o, e)
}

fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("mrs-cli-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a directory");
    dir
}

#[test]
fn the_engine_is_named_never_chosen() {
    let dir = scratch("engine");
    let input = repository().join("examples/heat_block.i");
    let input = input.to_str().expect("a path");
    // `run` alone, and with the native engine, is this program
    for args in [
        vec!["run", "-i", input, "--check-input"],
        vec!["run", "--engine", "native", "-i", input, "--check-input"],
        vec!["-i", input, "--check-input"],
    ] {
        let (out, console, errors) = moose_rs(&args, &dir);
        assert!(out.status.success(), "{args:?}: {errors}");
        assert!(console.contains("Syntax OK"), "{args:?}: {console}");
    }
    // the upstream engine needs its executable; nothing is searched for
    let (out, _, errors) = moose_rs(&["run", "--engine", "upstream", "-i", input], &dir);
    assert!(!out.status.success());
    assert!(errors.contains("--upstream-exe"), "{errors}");
    let (out, _, errors) = moose_rs(&["run", "--upstream-exe", "/bin/sh", "-i", input], &dir);
    assert!(
        !out.status.success() && errors.contains("--engine upstream"),
        "{errors}"
    );
    let (out, _, errors) = moose_rs(&["run", "--engine", "fast", "-i", input], &dir);
    assert!(
        !out.status.success() && errors.contains("unknown engine 'fast'"),
        "{errors}"
    );
    let exe = "/no/such/moose-opt";
    let (out, _, errors) = moose_rs(
        &[
            "run",
            "--engine",
            "upstream",
            "--upstream-exe",
            exe,
            "-i",
            input,
        ],
        &dir,
    );
    assert!(!out.status.success() && errors.contains(exe), "{errors}");

    // what is not ported is an error that names the other engine, and is not solved by it
    let (out, console, errors) = moose_rs(&["-i", input, "--no-such-option"], &dir);
    assert!(!out.status.success());
    assert!(errors.contains("*** NOT PORTED ***"), "{errors}");
    assert!(
        errors.contains("moose-rs run --engine upstream --upstream-exe"),
        "{errors}"
    );
    assert!(!console.contains("Solve Converged"), "{console}");
    // another error does not
    let (out, _, errors) = moose_rs(&["-i", "missing.i"], &dir);
    assert!(
        !out.status.success() && !errors.contains("--engine upstream"),
        "{errors}"
    );

    let (out, console, _) = moose_rs(&["serve", "--help"], &dir);
    assert!(
        out.status.success() && console.contains("--upstream-exe"),
        "{console}"
    );
    let (out, _, errors) = moose_rs(&["serve", "--address", "0.0.0.0:80"], &dir);
    assert!(
        !out.status.success() && errors.contains("unknown option"),
        "{errors}"
    );
    let _ = std::fs::remove_dir_all(&dir);
}

/// Needs the reference build (`scripts/oracle-build.sh`); without it the test says so and does
/// nothing.
#[test]
fn an_unmodified_moose_solves_with_the_events_of_a_native_run() {
    let root = std::fs::canonicalize(repository()).expect("the repository");
    let exe = root.join("oracle/moose/test/moose_test-opt");
    let input = root.join("vendors/moose/test/tests/kernels/simple_diffusion/simple_diffusion.i");
    if !exe.is_file() || !input.is_file() {
        eprintln!(
            "skipped: no reference build at {} or no upstream sources",
            exe.display()
        );
        return;
    }
    // in a folder of its own, where MOOSE leaves its files
    let dir = scratch("upstream");
    std::fs::copy(&input, dir.join("simple_diffusion.i")).expect("copied");
    let out = Command::new(env!("CARGO_BIN_EXE_moose-rs"))
        .args(["run", "--engine", "upstream", "--upstream-exe"])
        .arg(&exe)
        .args(["-i", "simple_diffusion.i", "--events", "Mesh/nx=5"])
        .env(
            "DYLD_LIBRARY_PATH",
            root.join("oracle/moose/petsc/arch-full/lib"),
        )
        .current_dir(&dir)
        .output()
        .expect("moose-rs starts");
    let console = String::from_utf8_lossy(&out.stdout);
    assert!(
        out.status.success(),
        "{console}\n{}",
        String::from_utf8_lossy(&out.stderr)
    );
    // the console of MOOSE, with the override, and the records beside it
    assert!(console.contains("Framework Information:"), "{console}");
    assert!(console.contains("Nodes:                   66"), "{console}");
    let records: Vec<&str> = console
        .lines()
        .filter_map(|l| l.strip_prefix('\u{1e}'))
        .collect();
    let events: Vec<mrs_control::Message> = (records.iter())
        .map(|r| mrs_control::Message::Event(mrs_control::wire::decode(r).expect("an event")))
        .collect();
    let mut history = mrs_control::History::default();
    events.into_iter().for_each(|m| history.apply(m));
    assert_eq!(history.state, mrs_control::State::Finished { ok: true });
    assert!(
        history.nonlinear.len() >= 2 && history.failures == 0,
        "{history:?}"
    );
    let first = history.nonlinear[0].1;
    let printed = (console.lines()).find_map(|l| l.trim().strip_prefix("0 Nonlinear |R| = "));
    assert_eq!(printed.and_then(|v| v.parse().ok()), Some(first));
    assert!(dir.join("simple_diffusion_out.e").is_file());
    let _ = std::fs::remove_dir_all(&dir);
}

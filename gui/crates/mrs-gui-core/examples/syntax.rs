// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Makes `assets/syntax.json` from the output of `--json` of the reference build:
//! `cargo run --example syntax -- DUMP assets/syntax.json`.

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().collect();
    let [_, from, to] = args.as_slice() else {
        return Err("usage: syntax DUMP FILE".into());
    };
    let s = mrs_gui_core::syntax::Syntax::from_moose(&std::fs::read_to_string(from)?)?;
    std::fs::write(to, serde_json::to_string(&s)? + "\n")?;
    println!(
        "{} blocks, {} classes, {} different parameters",
        s.blocks.len(),
        s.classes.len(),
        s.params.len()
    );
    Ok(())
}

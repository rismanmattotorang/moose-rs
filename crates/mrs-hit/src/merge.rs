// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Combination of several inputs and command-line overrides.

use crate::{Data, Node, check_duplicates, parse};
use mrs_core::{Error, Result};

/// Merges `from` into `into`: existing fields are overwritten, new nodes are appended.
pub fn merge(from: &Node, into: &mut Node) {
    for c in &from.children {
        match &c.data {
            Data::Section { name } => match into.children.iter_mut().find(|x| x.name() == name) {
                Some(dst) if dst.is_section() => merge(c, dst),
                Some(_) => {}
                None => into.children.push(c.clone()),
            },
            Data::Field {
                name, value, kind, ..
            } => match into.children.iter_mut().find(|x| x.name() == name) {
                Some(dst) => {
                    if let Data::Field {
                        value: v, kind: k, ..
                    } = &mut dst.data
                    {
                        v.clone_from(value);
                        *k = *kind;
                        dst.loc = c.loc.clone();
                    }
                }
                None => into.children.push(c.clone()),
            },
            _ => {}
        }
    }
}

/// Messages on the fields of `into` that [`merge`] will replace.
pub fn replaced(from: &Node, into: &Node) -> Vec<String> {
    fn walk(from: &Node, into: &Node, path: &str, out: &mut Vec<String>) {
        for c in &from.children {
            let Some(old) = into.children.iter().find(|x| x.name() == c.name()) else {
                continue;
            };
            let path = match path {
                "" => c.name().to_string(),
                p => format!("{p}/{}", c.name()),
            };
            if c.is_section() && old.is_section() {
                walk(c, old, &path, out);
            } else if c.is_field() && old.is_field() {
                out.push(format!(
                    "{}:  Parameter '{path}' overrides the same parameter in {}:{}",
                    c.loc, old.loc.file, old.loc.line
                ));
            }
        }
    }
    let mut out = Vec::new();
    walk(from, into, "", &mut out);
    out
}

/// Applies the parameters `active` and `inactive` of the whole input to its sections.
pub fn keep_active(root: &mut Node) -> Result<()> {
    let list = |name: &str| {
        let text = root.fields().find(|f| f.name() == name)?.text()?;
        Some(
            text.split_whitespace()
                .map(str::to_string)
                .collect::<Vec<_>>(),
        )
    };
    let (on, off) = (list("active"), list("inactive"));
    if on.is_some() && off.is_some() {
        return Err(Error::input(
            "'active' and 'inactive' parameters both provided in section ''",
        ));
    }
    for n in on.iter().chain(&off).flatten() {
        if n != "__all__" && !root.sections().any(|s| s.name() == n) {
            return Err(Error::input(format!(
                "variables listed as active (or inactive) in section '' not found in input: {n}"
            )));
        }
    }
    let all = |l: &Vec<String>| l.iter().any(|n| n == "__all__");
    root.children.retain(|c| {
        let has = |l: &Vec<String>| all(l) || l.iter().any(|n| n == c.name());
        if c.is_field() {
            return !["active", "inactive"].contains(&c.name());
        }
        !c.is_section() || on.as_ref().is_none_or(has) && !off.as_ref().is_some_and(has)
    });
    Ok(())
}

/// Applies `path/to/param=value` command-line arguments to a parsed input.
pub fn parse_with_overrides(root: &mut Node, args: &[String]) -> Result<()> {
    check_duplicates(root)?;
    for arg in args {
        let Some((key, value)) = arg.split_once('=') else {
            return Err(Error::input(format!(
                "'{arg}' is not of the form parameter=value"
            )));
        };
        // The shell removed the quotes, so a value with spaces is one quoted HIT value.
        let quoted = value.starts_with(['\'', '"']);
        let text = if !quoted && (value.is_empty() || value.contains([' ', '\t', '\n', '[', '#'])) {
            format!("{key}='{value}'")
        } else {
            format!("{key}={value}")
        };
        merge(&parse("CLI_ARGS", &text)?, root);
    }
    Ok(())
}

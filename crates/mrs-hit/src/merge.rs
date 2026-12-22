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

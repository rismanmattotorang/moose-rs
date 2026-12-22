// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! The report of the material properties, ported from `MaterialPropertyDebugOutput`.

use crate::{Declared, Item, Reader, Request};
use mrs_hit::Node;
use mrs_mesh::Mesh;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;

pub(crate) const OUTPUT: &str = "MaterialPropertyDebugOutput";

/// `Debug/show_material_props`, or an output object.
pub(crate) fn wanted(r: &Reader) -> bool {
    let yes = |s: String| mrs_hit::to_bool(&s) == Some(true);
    let own = |s: &Node| s.str("type").as_deref() == Some(OUTPUT);
    let of = |n: &str| r.root.find(n);
    of("Debug")
        .and_then(|d| d.str("show_material_props"))
        .is_some_and(yes)
        || of("Outputs").is_some_and(|o| o.sections().any(own))
}

/// Which materials give which properties where, and which objects read them.
pub(crate) fn report(
    items: &[Item],
    declared: &[Declared],
    requests: &[Request],
    mesh: &Mesh,
) -> String {
    let list = |boundary: bool, what: &str| {
        let mut on: BTreeMap<i32, String> = BTreeMap::new();
        for (item, d) in items.iter().zip(declared) {
            let mut text = format!("{:<40}{}\n", "      Material Name: ", item.p.name);
            let mut line = format!("{:<40}", "      Property Names: ");
            for prop in d.0.iter().collect::<BTreeSet<_>>() {
                let _ = write!(line, "\"{prop}\" ");
                if line.len() > 100 {
                    text += &std::mem::take(&mut line);
                    line = format!("\n{:42}", "");
                }
            }
            text = text + &line + "\n";
            for &id in if boundary { &d.2 } else { &d.1 } {
                *on.entry(id).or_default() += &text;
            }
        }
        let names = if boundary {
            &mesh.boundary_names
        } else {
            &mesh.block_names
        };
        let named = |(id, text): (&i32, &String)| {
            let name = names.get(id).map_or("", String::as_str);
            format!("    {what}: {name} ({id})\n{text}")
        };
        on.iter().map(named).collect::<String>()
    };
    let mut readers: BTreeMap<String, BTreeSet<&str>> = BTreeMap::new();
    for r in requests {
        let props = r.props.iter().map(String::as_str);
        if !r.props.is_empty() {
            readers.entry(object(&r.path)).or_default().extend(props);
        }
    }
    let mut out = format!(
        "\n\nActive Materials:\n{}\nActive Boundary Materials:\n{}\n\n\nConsumed Material Properties:\n",
        list(false, "Subdomain"),
        list(true, "Boundary")
    );
    for (name, props) in readers {
        let props = Vec::from_iter(props).join(", ");
        let _ = writeln!(out, "      Object: {name}\n  Properties: {props}\n");
    }
    out
}

/// `Kernel::diff` for `Kernels/diff`.
fn object(path: &str) -> String {
    let (block, name) = path.split_once('/').unwrap_or(("", path));
    let base = match block {
        "BCs" => "BoundaryCondition",
        b => b.strip_suffix('s').unwrap_or(b),
    };
    format!("{base}::{name}")
}

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Output of material properties, following `MaterialOutputAction.C`: every component becomes
//! an auxiliary variable that is constant in each element.

use crate::{Item, boundaries};
use mrs_core::{Error, Result};
use mrs_dof::VarSpec;
use mrs_exec::{AuxTerm, Exec, Format};
use mrs_fe::FeType;
use mrs_mesh::Mesh;
use mrs_objects::{Env, property_aux};
use std::collections::{BTreeMap, BTreeSet};

/// What the outputs add to the problem.
#[derive(Default)]
pub(crate) struct Added {
    pub terms: Vec<AuxTerm>,
    /// Variables that an output does not show.
    pub hidden: BTreeMap<String, Vec<String>>,
}

/// `everything`: some output asks for the properties of all materials, and names those it
/// wants. `print`: names the new variables, and the properties that cannot be written.
pub(crate) fn add(
    items: &[Item],
    outputs: &[(String, Format)],
    everything: Option<&[String]>,
    print: [bool; 2],
    mesh: &Mesh,
    env: &mut Env,
    aux: &mut Vec<VarSpec>,
) -> Result<Added> {
    let mut added = Added::default();
    let mut shown: BTreeMap<&str, BTreeSet<String>> = BTreeMap::new();
    let mut all: BTreeSet<String> = BTreeSet::new();
    let mut unsupported: BTreeSet<&str> = BTreeSet::new();
    let able: Vec<&str> = (outputs.iter())
        .filter(|o| [Format::Exodus, Format::Checkpoint].contains(&o.1))
        .map(|o| &*o.0)
        .collect();
    let mut parts = Vec::new();
    for i in items {
        let to: Vec<String> =
            i.p.strs("outputs")
                .into_iter()
                .filter(|o| !o.is_empty())
                .collect();
        for o in &to {
            if ["none", "all"].contains(&&**o) {
                if to.len() > 1 {
                    return Err(Error::input(format!("When setting output name to reserved name '{o}', only one entry is allowed in outputs parameter.")).at(i.p.loc_of("outputs")));
                }
            } else if !able.contains(&&**o) {
                return Err(Error::input(if outputs.iter().any(|x| x.0 == *o) {
                    format!("The output object '{o}' does not support material output.")
                } else {
                    format!("The output object '{o}' is not a defined output object.")
                })
                .at(i.p.loc_of("outputs")));
            }
        }
        let own = !(to.is_empty() || to == ["none"]);
        let mut only = i.p.strs("output_properties");
        if !own && everything.is_none() {
            if !only.is_empty() {
                env.warnings.push("Material properties output specified is not created because 'outputs' is not set in the Material, and neither is output_material_properties in any of the outputs in the [Outputs] block".into());
            }
            continue;
        }
        only.extend(everything.into_iter().flatten().cloned());
        let Some(info) = env.materials.get(&i.p.name) else {
            continue;
        };
        let mut names: BTreeSet<String> = BTreeSet::new();
        let mut props = info.properties.clone();
        props.sort();
        for p in props.iter().filter(|p| only.is_empty() || only.contains(p)) {
            let Some((&(offset, size), kind)) = env.props.slots.get(p).zip(env.props.kinds.get(p))
            else {
                continue;
            };
            let Some(suffixes) = kind.suffixes(size) else {
                if let Some((n, _)) = env.props.slots.get_key_value(p) {
                    unsupported.insert(n);
                }
                continue;
            };
            for (k, s) in suffixes.iter().enumerate() {
                let name = format!("{p}{s}");
                names.insert(name.clone());
                parts.push((i, name, offset + k));
            }
        }
        all.extend(names.iter().cloned());
        if own {
            for o in &able {
                let set = shown.entry(o).or_default();
                if to == ["all"] || to.iter().any(|t| t == o) {
                    set.extend(names.iter().cloned());
                }
            }
        }
    }
    let lines =
        |v: &mut dyn Iterator<Item = &str>| v.map(|n| format!("\n  {n}")).collect::<String>();
    if !unsupported.is_empty() && print[1] {
        env.warnings.push(format!(
            "The types for total {} material properties:{}\nare not supported for automatic output by MaterialOutputAction.",
            unsupported.len(),
            lines(&mut unsupported.iter().copied())
        ));
    }
    if all.is_empty() {
        return Ok(added);
    }
    for n in &all {
        if env.solution.contains(n) || env.aux.contains(n) || env.fields.contains_key(n) {
            return Err(Error::input(format!(
                "The material property output {n} has the same name as an existing variable, either use the material declare_suffix parameter to disambiguate or the output_properties parameter to restrict the material properties to output"
            )));
        }
    }
    if print[0] {
        println!(
            "The following total {} aux variables:{}\nare added for automatic output by MaterialOutputAction.",
            all.len(),
            lines(&mut all.iter().map(|s| &**s))
        );
    }
    let first = aux.len();
    for n in &all {
        env.aux.push(n.clone());
        env.nodal[1].push(false);
        aux.push(VarSpec {
            name: n.clone(),
            fe: FeType::P0,
            blocks: None,
            vector: false,
            dual: false,
            scaling: 1.0,
        });
    }
    let place = |n: &String| first + all.iter().position(|a| a == n).unwrap_or(0);
    for (i, name, offset) in &parts {
        added.terms.push(AuxTerm {
            moved: false,
            name: format!("{}_{name}", i.p.name),
            obj: property_aux(*offset),
            var: place(name),
            blocks: mesh.resolve_blocks(&i.p.strs("block"))?,
            boundaries: boundaries(&i.p, mesh)?,
            on: Exec(Exec::INITIAL.0 | Exec::TIMESTEP_END.0),
            pps: Vec::new(),
            mortar: None,
        });
    }
    for (o, set) in shown {
        let hide = all.difference(&set).cloned().collect();
        added.hidden.insert(o.to_string(), hide);
    }
    Ok(added)
}

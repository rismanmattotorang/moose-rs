// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! `[ThermalContact]`, ported from `ThermalContactAction`: each block becomes the input blocks
//! of its auxiliary variables and kernels, boundary conditions, materials and sources.

use crate::batch::field;
use crate::{Reader, find_class, schema};
use mrs_core::{Error, Loc, Result};
use mrs_hit::{Data, Node};
use mrs_mod_heat_transfer::p_gap_action;
use mrs_params::{InputParameters, Ty, unknown_object};
use std::collections::BTreeSet;

fn declared() -> InputParameters {
    InputParameters::new()
        .def("gap_aux_type", Ty::Str, "GapValueAux", "The object that computes the value on the other side of the gap")
        .req("variable", Ty::Str, "The variable for thermal contact")
        .opt("primary", Ty::Strs, "The list of boundary IDs referring to primary sidesets")
        .req("secondary", Ty::Strs, "The list of boundary IDs referring to secondary sidesets")
        .opt("tangential_tolerance", Ty::Real, "Tangential distance to extend edges of contact surfaces")
        .range("tangential_tolerance", "tangential_tolerance>=0")
        .unported(&["normal_smoothing_distance", "normal_smoothing_method", "displacements", "save_in"])
        .def("order", Ty::Enum(schema::ORDERS), "FIRST", "The finite element order")
        .only(&[("warnings", "false"), ("search_method", "nearest_node_connected_sides")])
        .def("quadrature", Ty::Bool, false, "Whether or not to use quadrature point based gap heat transfer")
        .def("penalty", Ty::Real, 1e3, "The penalty used when using the GapPerfectConductance model")
        .range("penalty", "penalty>0")
        .def("gap_conductivity", Ty::Real, 1, "The thermal conductivity of the gap material")
        .range("gap_conductivity", "gap_conductivity>0")
        .opt("gap_conductivity_function", Ty::Str, "Thermal conductivity of the gap material as a function.  Multiplied by gap_conductivity.")
        .opt("gap_conductivity_function_variable", Ty::Str, "Variable to be used in gap_conductivity_function in place of time")
        .opt("secondary_gap_offset", Ty::Str, "Offset to gap distance from secondary side")
        .opt("mapped_primary_gap_offset", Ty::Str, "Offset to gap distance mapped from primary side")
        .def("check_boundary_restricted", Ty::Bool, true, "Whether to check for multiple element sides on the boundary for the element auxiliary variables of the contact.")
        .plus(p_gap_action())
        .def("gap_conductance", Ty::Real, 0, "Gap conductance")
}

/// The input with every `[ThermalContact]` block replaced; `None` if there is none.
pub(crate) fn expand(r: &Reader) -> Result<Option<Node>> {
    let name = "ThermalContact";
    if r.root.find(name).is_none() {
        return Ok(None);
    }
    let mut root = r.root.clone();
    root.children.retain(|c| c.is_field() || c.name() != name);
    let mut made = Made::default();
    for block in r.root.sections().filter(|s| s.name() == name) {
        for b in r.active(block)? {
            contact(r, b, &mut made)?;
        }
    }
    let known = |n: &str| {
        let blocks = r.root.sections().filter(|s| s.name() == "AuxVariables");
        blocks.flat_map(Node::sections).any(|v| v.name() == n)
    };
    // all pairs and blocks share the variables of the same name
    let mut seen = BTreeSet::new();
    made.0.retain(|(system, n)| {
        system != "AuxVariables" || !known(n.name()) && seen.insert(n.name().to_string())
    });
    // sections of their own, so that `active` in the user's does not hide them
    for system in [
        "AuxVariables",
        "AuxKernels",
        "BCs",
        "DiracKernels",
        "Materials",
    ] {
        let of = made.0.iter().filter(|m| m.0 == system);
        let children: Vec<Node> = of.map(|m| m.1.clone()).collect();
        if let Some(first) = children.first() {
            let loc = first.loc.clone();
            root.children.push(section(system, &loc, children));
        }
    }
    Ok(Some(root))
}

/// System and block of each object made so far, and the number of contact pairs.
#[derive(Default)]
struct Made(Vec<(String, Node)>, usize);
impl Made {
    fn add(&mut self, from: &Node, system: &str, name: String, fields: Vec<(&str, String)>) {
        let of = |(n, v): &(&str, String)| field(n, v, &from.loc);
        let block = section(&name, &from.loc, fields.iter().map(of).collect());
        self.0.push((system.to_string(), block));
    }
}

pub(crate) fn section(name: &str, loc: &Loc, children: Vec<Node>) -> Node {
    Node {
        data: Data::Section {
            name: name.to_string(),
        },
        loc: loc.clone(),
        children,
    }
}

fn contact(r: &Reader, b: &Node, made: &mut Made) -> Result<()> {
    let path = format!("ThermalContact/{}", b.name());
    let mut p = declared();
    p.class = "ThermalContactAction".into();
    r.read(&mut p, b, &path)?;
    let class = b.str("type").ok_or_else(|| {
        Error::input(format!("missing required parameter '{path}/type'")).at(&b.loc)
    })?;
    let quadrature = p.bool("quadrature")?;
    if !p.bool("check_boundary_restricted")? && !quadrature {
        return Err(p.err(
            "check_boundary_restricted",
            "This parameter cannot be 'false' when 'quadrature=false'",
        ));
    }
    if !p.bool("check_boundary_restricted")? {
        println!(
            "{path}/check_boundary_restricted: This parameter is set to 'false'. Although thermal contact will be correctly enforced, the contact-related output may have issues in cases where where more than one face of an element belongs to a contact surface because the values from only one of the faces will be reported."
        );
    }
    if p.is_set("penalty") && class != "GapPerfectConductance" {
        return Err(p.err(
            "penalty",
            "This parameter should only be set by the user when 'type=GapPerfectConductance'.",
        ));
    }
    let (primary, secondary) = (p.strs("primary"), p.strs("secondary"));
    if primary.len() != secondary.len() {
        return Err(p.err(
            "primary",
            format_args!(
                "Vector parameters 'primary' (size {}) and 'secondary' (size {}) must be the same size",
                primary.len(),
                secondary.len()
            ),
        ));
    }
    let constant = p.is_set("gap_conductance");
    if class == "GapHeatTransfer"
        && constant
        && (p.is_set("gap_conductivity") || p.is_set("gap_conductivity_function"))
    {
        return Err(p.obj_err(
            "Cannot specify both gap_conductance and gap_conductivity or gap_conductivity_function",
        ));
    }
    let name = b.name();
    let variable = p.str("variable")?;
    let value = format!("paired_{variable}");
    let distance = if quadrature {
        "qpoint_penetration"
    } else {
        "penetration"
    };

    // the parameters of the action that the class has too
    let object = |class: &str, only: &[&str]| -> Result<Vec<(&'static str, String)>> {
        let target = find_class(class)
            .ok_or_else(|| unknown_object(class, "ThermalContact", &b.loc))?
            .params();
        let mut out = vec![("type", class.to_string())];
        for d in p.decls() {
            if d.name != "variable"
                && p.is_set(d.name)
                && target.declares(d.name)
                && (only.is_empty() || only.contains(&d.name))
            {
                out.push((d.name, p.get(d.name).unwrap_or_default().to_string()));
            }
        }
        Ok(out)
    };
    for v in [distance, value.as_str()] {
        let (order, family) = match quadrature {
            true => ("CONSTANT".to_string(), "MONOMIAL"),
            false => (p.str("order")?, "LAGRANGE"),
        };
        made.add(
            b,
            "AuxVariables",
            v.to_string(),
            vec![("order", order), ("family", family.into())],
        );
    }
    const SEARCH: [&str; 3] = ["tangential_tolerance", "order", "check_boundary_restricted"];
    let beyond = |f: &mut Vec<(&str, String)>, paired: &String| {
        if quadrature {
            f.push(("paired_boundary", paired.clone()));
            f.push(("use_displaced_mesh", "true".into()));
        } else {
            f.push(("gap_distance", "penetration".into()));
            f.push(("gap_temp", value.clone()));
        }
    };
    for (far, near) in primary.iter().zip(&secondary) {
        let k = made.1;
        made.1 += 1;
        // the near side, and with quadrature also the far side
        let sides = [("", near, far), ("_primary", far, near)];
        let sides = &sides[..if quadrature { 2 } else { 1 }];
        for (end, on, paired) in sides {
            let aux = p.str("gap_aux_type")?;
            let mut f = object(&aux, &SEARCH)?;
            f.extend([
                ("variable", value.clone()),
                ("execute_on", "INITIAL LINEAR".into()),
                ("boundary", on.to_string()),
                ("paired_boundary", paired.to_string()),
                ("paired_variable", variable.clone()),
            ]);
            made.add(b, "AuxKernels", format!("gap_value{end}_{name}_{k}"), f);

            let mut f = object(&class, &[])?;
            f.extend([("variable", variable.clone()), ("boundary", on.to_string())]);
            if class == "GapPerfectConductance" {
                if !end.is_empty() {
                    continue;
                }
                f.push(("gap_distance", "penetration".into()));
                f.push(("gap_temp", value.clone()));
            } else {
                beyond(&mut f, paired);
            }
            made.add(b, "BCs", format!("gap_bc{end}_{name}_{k}"), f);

            if class != "GapHeatTransfer" {
                continue;
            }
            let kind = if constant {
                "GapConductanceConstant"
            } else {
                "GapConductance"
            };
            let mut f = object(kind, &[])?;
            f.push(("boundary", on.to_string()));
            if !constant {
                f.push(("variable", variable.clone()));
                beyond(&mut f, paired);
            }
            made.add(b, "Materials", format!("{name}_gap_value{end}_{k}"), f);
        }
        let mut f = object("PenetrationAux", &SEARCH)?;
        for n in ["secondary_gap_offset", "mapped_primary_gap_offset"] {
            if p.is_set(n) {
                f.push((n, p.str(n)?));
            }
        }
        f.extend([
            ("variable", distance.to_string()),
            ("execute_on", "INITIAL LINEAR".into()),
            ("boundary", near.clone()),
            ("paired_boundary", far.clone()),
        ]);
        made.add(b, "AuxKernels", format!("penetration_{name}_{k}"), f);
        if !quadrature {
            let source = "GapHeatPointSourceMaster";
            let mut f = object(source, &SEARCH)?;
            f.extend([
                ("variable", variable.clone()),
                ("boundary", far.clone()),
                ("secondary", near.clone()),
            ]);
            made.add(b, "DiracKernels", format!("{source}_{name}_{k}"), f);
        }
    }
    Ok(())
}

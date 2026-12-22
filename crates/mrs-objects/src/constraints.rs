// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Constraints that tie the value at a node to a weighted sum of the values at other nodes:
//! given ones, those of the element around it, or those of the closest side.

use crate::Coupled;
use crate::build::{Base, Build, Builder, Class};
use mrs_core::{Error, Result};

use mrs_fe::{ElemLocator, Family, FeType, Locator, shape};
use mrs_params::{InputParameters, Ty};

/// `u_secondary = sum of weights * u_primary` for every secondary node.
#[derive(Clone, Debug, PartialEq)]
pub struct Tie {
    pub primary: Vec<u32>,
    pub weights: Vec<f64>,
    pub secondary: Vec<u32>,
    pub penalty: f64,
    pub law: Law,
}

/// What a constraint adds to the residual, `gap` being the difference between the secondary
/// value and the weighted sum.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Law {
    /// The penalty times the gap replaces the residual of the secondary node, which goes to the
    /// primary nodes by their weights.
    Kinematic,
    /// The penalty times the gap, with opposite signs on both sides.
    Penalty,
    /// The penalty of `LinearNodalConstraint`: primary node `j` of `n` feels
    /// `w_j u_j - u_secondary / n`.
    Split,
}

fn node_ids(b: &Build, param: &str) -> Result<Vec<u32>> {
    let mesh = b.env.mesh.as_ref();
    let count = mesh.map_or(0, |m| m.nodes.len());
    let id = |n: i64| {
        u32::try_from(n)
            .ok()
            .filter(|n| (*n as usize) < count)
            .ok_or_else(|| {
                b.p.err(param, format_args!("the mesh has no node with the ID {n}"))
            })
    };
    b.p.ints(param)?.into_iter().map(id).collect()
}
fn node_set(b: &Build, param: &str) -> Result<Vec<u32>> {
    let Some(mesh) = &b.env.mesh else {
        return Err(Error::solve("internal error: a constraint without a mesh"));
    };
    let ids = (mesh.resolve_boundaries(&[b.p.str(param)?])).map_err(|e| e.at(b.p.loc_of(param)))?;
    let nodes = ids.iter().filter_map(|i| mesh.node_sets.get(i)).flatten();
    Ok(nodes.copied().collect())
}
type Ties = Result<Vec<Tie>>;

fn tie(b: &Build, primary: Vec<u32>, weights: Vec<f64>, secondary: Vec<u32>) -> Ties {
    Ok(vec![Tie {
        primary,
        weights,
        secondary,
        penalty: b.p.real("penalty")?,
        law: match b.p.option("formulation")?.as_str() {
            "KINEMATIC" => Law::Kinematic,
            _ => Law::Split,
        },
    }])
}

fn penalty() -> InputParameters {
    InputParameters::new().req(
        "penalty",
        Ty::Real,
        "The penalty used for the boundary term",
    )
    .def("formulation", Ty::Enum("penalty kinematic"), "penalty", "Formulation used to calculate constraint - penalty or kinematic.")
    .opt("variable_secondary", Ty::Str, "The name of the variable for the secondary nodes, if it is different from the primary nodes' variable")
}

fn p_equal() -> InputParameters {
    penalty()
        .opt("primary", Ty::Uint, "The ID of the primary node. If no ID is provided, first node of secondary set is chosen.")
        .opt("primary_node_coord", Ty::Point, "Coordinates of the primary node to locate.")
        .opt("secondary_node_ids", Ty::Ints, "The IDs of the secondary node")
        .opt("secondary", Ty::Str, "The boundary ID associated with the secondary side")
}
fn equal(b: &mut Build) -> Ties {
    let p = b.p;
    let mut secondary = match (p.is_set("secondary_node_ids"), p.is_set("secondary")) {
        (false, false) => {
            return Err(p.err(
                "secondary",
                "Either secondary or secondary_node_ids must be provided.",
            ));
        }
        (true, true) => {
            return Err(p.err("secondary", "Both 'secondary' and 'secondary_node_ids' parameters are set. They are mutually exclusive."));
        }
        (true, false) => node_ids(b, "secondary_node_ids")?,
        (false, true) => node_set(b, "secondary")?,
    };
    let primary = match (p.is_set("primary"), p.is_set("primary_node_coord")) {
        (true, true) => {
            return Err(p.obj_err("Both 'primary' and 'primary_node_coord' parameters are set. They are mutually exclusive."));
        }
        (true, false) => node_ids(b, "primary")?.first().copied(),
        (false, true) => {
            let at = p.point("primary_node_coord")?;
            let nodes = b.env.mesh.as_ref().map_or(&[][..], |m| &m.nodes);
            let near = |n: &u32| {
                let x = nodes[*n as usize];
                (0..3).map(|k| (x[k] - at[k]).powi(2)).sum::<f64>().sqrt() < 1e-6
            };
            let mut found: Vec<u32> = secondary.iter().copied().filter(near).collect();
            found.sort_unstable();
            found.dedup();
            match found[..] {
                [] => {
                    return Err(
                        p.obj_err("Couldn't find a node ID for the specified primary_node_coord.")
                    );
                }
                [n] => Some(n),
                _ => {
                    return Err(
                        p.obj_err("Multiple nodes found for the specified primary_node_coord.")
                    );
                }
            }
        }
        (false, false) if p.is_set("secondary_node_ids") => secondary.first().copied(),
        (false, false) => secondary.iter().min().copied(),
    };
    secondary.retain(|n| Some(*n) != primary);
    let weights = vec![1.0; primary.iter().len()];
    tie(b, primary.into_iter().collect(), weights, secondary)
}

fn p_linear() -> InputParameters {
    penalty()
        .req("primary", Ty::Ints, "The primary node IDs.")
        .def(
            "secondary_node_ids",
            Ty::Ints,
            "",
            "The list of secondary node ids",
        )
        .def(
            "secondary_node_set",
            Ty::Str,
            "NaN",
            "The boundary ID associated with the secondary side",
        )
        .req("weights", Ty::Reals, "The weights associated with the primary node ids. Must be of the same size as primary nodes")
}
fn linear(b: &mut Build) -> Ties {
    let p = b.p;
    let (primary, weights) = (node_ids(b, "primary")?, p.reals("weights")?);
    if primary.len() != weights.len() {
        return Err(p.obj_err("primary and weights should be of equal size."));
    }
    let ids = node_ids(b, "secondary_node_ids")?;
    let secondary = match (ids.is_empty(), p.str("secondary_node_set")? == "NaN") {
        (true, true) => {
            return Err(p.obj_err("Please specify secondary_node_ids or secondary_node_set."));
        }
        (false, false) => {
            return Err(p.err("secondary_node_set", "Both 'secondary_node_ids' and 'secondary_node_set' parameters are set. They are mutually exclusive."));
        }
        (false, true) => ids,
        (true, false) => node_set(b, "secondary_node_set")?,
    };
    tie(b, primary, weights, secondary)
}

/// Shape functions of the primary variable: Lagrange functions of its order.
fn shapes_of(b: &Build) -> Result<FeType> {
    let v = b.elsewhere("primary_variable")?;
    match v {
        Coupled::Sol(v) if b.env.nodal[0][v] => Ok(FeType {
            family: Family::Lagrange,
            order: b.env.orders[v],
        }),
        _ => Err(b.p.err(
            "primary_variable",
            "a solver variable with values at nodes is needed here",
        )),
    }
}

fn p_embedded() -> InputParameters {
    InputParameters::new()
        .req("primary", Ty::Str, "primary block id")
        .req("secondary", Ty::Str, "secondary block id")
        .req("primary_variable", Ty::Str, "The variable on the primary side of the domain")
        .def("formulation", Ty::Enum("KINEMATIC PENALTY"), "KINEMATIC", "Formulation used to enforce the constraint")
        .req("penalty", Ty::Real, "Penalty parameter used in constraint enforcement for kinematic and penalty formulations.")
}
/// Every node of the secondary block that lies in an element of the primary block.
fn embedded(b: &mut Build, ad: bool) -> Ties {
    let kinematic = b.p.option("formulation")? == "KINEMATIC";
    if ad && kinematic {
        return Err(b.p.err(
            "formulation",
            "AD constraints cannot be used with KINEMATIC formulation.",
        ));
    }
    let (fe, penalty) = (shapes_of(b)?, b.p.real("penalty")?);
    let Some(mesh) = b.env.mesh.clone() else {
        return Err(Error::solve("internal error: a constraint without a mesh"));
    };
    let block = |param: &str| -> Result<Vec<i32>> {
        (mesh.resolve_blocks(&[b.p.str(param)?])).map_err(|e| e.at(b.p.loc_of(param)))
    };
    let (primary, secondary) = (block("primary")?, block("secondary")?);
    let mut seen = vec![false; mesh.nodes.len()];
    let grid = ElemLocator::new(&mesh);
    let mut out = Vec::new();
    for e in (0..mesh.n_elems()).filter(|&e| secondary.contains(&mesh.subdomain[e])) {
        for &n in mesh.elem(e) {
            if std::mem::replace(&mut seen[n as usize], true) {
                continue;
            }
            let mut around = grid.find(&mesh, mesh.nodes[n as usize], 1e-6);
            let Some((e, _, r)) = around.find(|a| primary.contains(&mesh.subdomain[a.0])) else {
                continue;
            };
            let t = mesh.types[e];
            let of = (0..fe.n_dofs(t)).map(|i| (mesh.elem(e)[i], shape(fe, t, i, r).0));
            let (nodes, weights) = of.unzip();
            out.push(Tie {
                primary: nodes,
                weights,
                secondary: vec![n],
                penalty,
                law: if kinematic {
                    Law::Kinematic
                } else {
                    Law::Penalty
                },
            });
        }
    }
    Ok(out)
}

fn p_tied() -> InputParameters {
    InputParameters::new()
        .def("use_displaced_mesh", Ty::Bool, true, "Whether or not this object should use the displaced mesh for computation. Displaced meshes are not ported.")
        .req("primary", Ty::Str, "The boundary ID associated with the primary side")
        .req("secondary", Ty::Str, "The boundary ID associated with the secondary side")
        .opt("primary_variable", Ty::Str, "The variable on the primary side of the domain")
        .opt("tangential_tolerance", Ty::Real, "Tangential distance to extend edges of contact surfaces")
        .def("scaling", Ty::Real, 1, "scaling factor to be applied to constraint equations")
        // the first is for several processes; the order counts only for quantities on the sides
        // that these constraints do not use
        .ignored(&["ghost_whole_interface", "order"])
        .unported(&["normal_smoothing_distance", "normal_smoothing_method"])
}
/// Every node of the secondary boundary that lies opposite to the primary boundary.
fn tied(b: &mut Build) -> Ties {
    let (fe, penalty) = (shapes_of(b)?, b.p.real("scaling")?);
    let tolerance = b.p.opt_real("tangential_tolerance")?.unwrap_or(0.0);
    let secondary = node_set(b, "secondary")?;
    let Some(mesh) = &b.env.mesh else {
        return Err(Error::solve("internal error: a constraint without a mesh"));
    };
    let primary = (mesh.resolve_boundaries(&[b.p.str("primary")?]))
        .map_err(|e| e.at(b.p.loc_of("primary")))?;
    let Some(&primary) = primary.first() else {
        return Ok(Vec::new());
    };
    let locator = Locator::new(mesh, primary, tolerance);
    let one = |n: u32| {
        let at = locator.find(mesh.nodes[n as usize], None)?;
        let (nodes, weights) = at.weights(mesh, fe).into_iter().unzip();
        Some(Tie {
            primary: nodes,
            weights,
            secondary: vec![n],
            penalty,
            law: Law::Kinematic,
        })
    };
    Ok(secondary.into_iter().filter_map(one).collect())
}

pub const CLASSES: &[Class] = &[
    Class::new(
        "EqualValueBoundaryConstraint",
        Base::Constraint,
        p_equal,
        Builder::Tie(equal),
    ),
    Class::new(
        "LinearNodalConstraint",
        Base::Constraint,
        p_linear,
        Builder::Tie(linear),
    ),
    // of the test application
    Class::new(
        "EqualValueNodalConstraint",
        Base::Constraint,
        || {
            penalty()
                .req("primary", Ty::Uint, "The ID of the primary node")
                .req("secondary", Ty::Uint, "The ID of the secondary node")
        },
        Builder::Tie(|b| {
            let (primary, secondary) = (node_ids(b, "primary")?, node_ids(b, "secondary")?);
            tie(b, primary, vec![1.0], secondary)
        }),
    ),
    Class::new(
        "EqualValueEmbeddedConstraint",
        Base::Constraint,
        p_embedded,
        Builder::Tie(|b| embedded(b, false)),
    ),
    Class::new(
        "ADEqualValueEmbeddedConstraint",
        Base::Constraint,
        p_embedded,
        Builder::Tie(|b| embedded(b, true)),
    ),
    Class::new(
        "TiedValueConstraint",
        Base::Constraint,
        p_tied,
        Builder::Tie(tied),
    ),
    Class::new(
        "CoupledTiedValueConstraint",
        Base::Constraint,
        p_tied,
        Builder::Tie(tied),
    ),
];

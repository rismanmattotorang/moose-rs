// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Mortar constraints and the pairs of surfaces that they name (`MortarInterfaceWarehouse`).

use crate::{Item, Request, moves, own_variable, side_blocks};
use mrs_assembly::{MortarSpec, MortarTerm, Physics};
use mrs_core::{Error, Result};
use mrs_dof::VarSpec;
use mrs_fe::Family;
use mrs_mesh::{ElemType, Mesh, Mortar, Triangulation};
use mrs_objects::{Build, Coupled, Env, MortarObj};
use mrs_params::InputParameters;

/// Position of the surfaces that `p` names in the list of all of them.
pub(crate) fn surfaces(
    p: &InputParameters,
    mesh: &Mesh,
    order: Option<usize>,
    all: &mut Vec<MortarSpec>,
) -> Result<usize> {
    match mesh.dim {
        1 => {
            return Err(Error::input(
                "Mortar constraints are not currently supported for 1D meshes",
            ));
        }
        3 => {
            let angle = p.real("minimum_projection_angle")?;
            if p.option("mortar_3d_subpatch_plane")? == "GEOMETRIC_NORMAL"
                && !(0.0..=90.0).contains(&angle)
            {
                return Err(p.err("minimum_projection_angle", "Must be between 0 and 90 degrees when mortar_3d_subpatch_plane = GEOMETRIC_NORMAL."));
            }
        }
        _ => {}
    }
    let boundary = |param: &str| -> Result<i32> {
        let ids = mesh.resolve_boundaries(&[p.str(param)?]);
        let ids = ids.map_err(|e| e.at(p.loc_of(param)))?;
        ids.first()
            .copied()
            .ok_or_else(|| p.err(param, "it names no boundary"))
    };
    let block = |param: &str| -> Result<i32> {
        let ids = mesh.resolve_blocks(&[p.str(param)?]);
        let ids = ids.map_err(|e| e.at(p.loc_of(param)))?;
        ids.first()
            .copied()
            .ok_or_else(|| p.err(param, "it names no block"))
    };
    let new = MortarSpec {
        how: Mortar {
            primary: block("primary_subdomain")?,
            secondary: block("secondary_subdomain")?,
            inward: p.bool("periodic")?,
            partial: p.bool("correct_edge_dropping")?,
            angle: p.real("minimum_projection_angle")?,
            averaged: p.option("mortar_3d_subpatch_plane")? == "AVERAGED_NODAL_NORMAL",
            by_corners: p.option("mortar_3d_qp_mapping")? == "REFERENCE_INTERPOLATION",
            triangulation: match p.option("triangulation")?.as_str() {
                "VERTEX" => Triangulation::Vertex,
                "CENTROID" => Triangulation::Centroid,
                "EAR_CLIPPING" | "DELAUNAY" => Triangulation::Delaunay,
                other => {
                    return Err(p.err("triangulation", format!("unknown value '{other}'")));
                }
            },
            again: p.bool("triangulate_triangles")?,
        },
        moved: moves(p)?,
        order,
        boundaries: [
            boundary("secondary_boundary")?,
            boundary("primary_boundary")?,
        ],
    };
    let same = |s: &MortarSpec| s.boundaries == new.boundaries && s.moved == new.moved;
    let Some(k) = all.iter().position(same) else {
        all.push(new);
        return Ok(all.len() - 1);
    };
    if all[k].how.inward != new.how.inward {
        return Err(Error::input(
            "We do not currently support enforcing both periodic and non-periodic constraints on the same boundary primary-secondary pair",
        ));
    }
    if (all[k].how.angle - new.how.angle).abs() > 1e-12 {
        return Err(Error::input(
            "We do not currently support multiple values of 'minimum_projection_angle' on the same boundary primary-secondary surface pair.",
        ));
    }
    let (old, now) = (all[k].how, new.how);
    if old.averaged != now.averaged {
        return Err(Error::input(
            "Mortar constraints sharing the same primary/secondary mortar interface must use the same 'mortar_3d_subpatch_plane' value.",
        ));
    }
    for (same, param) in [
        (old.triangulation == now.triangulation, "triangulation"),
        (old.again == now.again, "triangulate_triangles"),
        (old.by_corners == now.by_corners, "mortar_3d_qp_mapping"),
    ] {
        if !same {
            return Err(Error::input(format!(
                "We do not currently support multiple values of '{param}' on the same boundary primary-secondary surface pair."
            )));
        }
    }
    Ok(k)
}

/// Order of the quadrature that a constraint asks for.
fn order(p: &InputParameters) -> Result<Option<usize>> {
    const ORDERS: [&str; 9] = [
        "FIRST", "SECOND", "THIRD", "FOURTH", "FIFTH", "SIXTH", "SEVENTH", "EIGHTH", "NINTH",
    ];
    if p.is_set("quadrature") && p.is_set("segment_quadrature") {
        return Err(p.err(
            "quadrature",
            "Only one of 'quadrature' and 'segment_quadrature' should be set.",
        ));
    }
    let of = |param: &str| -> Result<Option<usize>> {
        let name = p.option(param)?;
        Ok(ORDERS.iter().position(|o| *o == name).map(|k| k + 1))
    };
    Ok(of("segment_quadrature")?.or(of("quadrature")?.map(|k| 2 * k + 1)))
}

type Make = fn(&mut Build) -> Result<Box<dyn MortarObj>>;

/// Adds one constraint.
pub(crate) fn add(
    (i, make): (&Item, Make),
    mesh: &Mesh,
    (solution, aux): (&[VarSpec], &[VarSpec]),
    env: &mut Env,
    physics: &mut Physics,
    requests: &mut Vec<Request>,
) -> Result<()> {
    let p = &i.p;
    let mut b = Build::new(p, env);
    let multiplier = match p.is_set("variable") {
        true => Some(own_variable(&b, true)?),
        false => None,
    };
    let [first, second] = mrs_objects::mortar::sides(&b)?.map(|c| match c {
        Coupled::Sol(v) => Some(v),
        _ => None,
    });
    let dual = multiplier.is_some_and(|v| solution[v].dual);
    let mut test = None;
    if p.bool("use_petrov_galerkin")? {
        let param = "use_petrov_galerkin";
        if !dual {
            return Err(p.err(
                param,
                "We need to set `use_dual = true` while using the Petrov-Galerkin approach",
            ));
        }
        if !p.is_set("aux_lm") {
            return Err(p.err(param, "We need to specify an auxiliary variable `aux_lm` while using the Petrov-Galerkin approach"));
        }
        let (at, spec) = match b.elsewhere("aux_lm")? {
            Coupled::Sol(v) => (v, &solution[v]),
            Coupled::Aux(v) => (solution.len() + v, &aux[v]),
            Coupled::Const(_) => return Err(p.err("aux_lm", "a variable is needed here")),
        };
        if spec.dual {
            return Err(p.err("aux_lm", "Auxiliary LM variable needs to use standard shape function, i.e., set `use_dual = false`."));
        }
        let own = multiplier.map(|v| solution[v].fe);
        let quadratic = |t: ElemType| matches!(t, ElemType::Quad8 | ElemType::Tri6);
        if own.is_some_and(|f| f.family == Family::Lagrange && f.order == 2)
            && mesh
                .resolve_blocks(&[p.str("secondary_subdomain")?])?
                .first()
                .is_some_and(|s| {
                    (mesh.subdomain.iter().zip(&mesh.types)).any(|(b, t)| b == s && quadratic(*t))
                })
        {
            return Err(p.err(param, "The Petrov-Galerkin approach is not supported for a SECOND order dual Lagrange multiplier on QUAD8 or TRI6 secondary faces. Use a FIRST order multiplier or disable `use_petrov_galerkin`."));
        }
        if own.is_some_and(|f| f != spec.fe) {
            let text = "an auxiliary multiplier with other functions than the multiplier is not ported yet";
            return Err(Error::not_ported(text).at(p.loc_of("aux_lm")));
        }
        test = Some(at);
    }
    let order = order(p)?;
    let on = surfaces(p, mesh, order, &mut physics.interfaces)?;
    // one rule serves all constraints
    if let Some(k) = order
        && let Some(o) = (physics.interfaces.iter())
            .filter_map(|s| s.order)
            .find(|&o| o != k)
    {
        return Err(Error::input(format!(
            "Mortar quadrature_order: {k} does not match previously specified quadrature_order: {o}. Quadrature_order (when specified) must match for all mortar constraints."
        )));
    }
    if let Some(o) = physics.interfaces.iter().find_map(|s| s.order).or(order) {
        (physics.interfaces.iter_mut()).for_each(|s| s.order = Some(o));
    }
    let obj = make(&mut b)?;
    let sides = physics.interfaces[on].boundaries;
    let (here, there) = (
        side_blocks(mesh, &sides[..1]),
        side_blocks(mesh, &sides[1..]),
    );
    requests.push(Request::new(&b, &here, Some(&sides[..1])));
    requests.push(Request {
        props: b.used_there.clone(),
        past: Vec::new(),
        by: p.name.clone(),
        path: p.path.clone(),
        blocks: there,
        boundaries: Some(sides[1..].to_vec()),
    });
    let bodies = p.bool("compute_primal_residuals")?;
    let term = MortarTerm {
        name: p.name.clone(),
        obj,
        on,
        vars: [
            first.filter(|_| bodies),
            second.filter(|_| bodies),
            multiplier.filter(|_| p.bool("compute_lm_residuals").unwrap_or(true)),
        ],
        test,
        multiplier,
        scalars: mrs_objects::mortar::scalar_rows(&b)?,
        tags: i.tags,
    };
    physics.mortars.push(term);
    Ok(())
}

/// Blocks of the surfaces, which need neither kernels nor materials.
pub(crate) fn blocks(ph: &Physics) -> Vec<i32> {
    (ph.interfaces.iter())
        .flat_map(|s| [s.how.primary, s.how.secondary])
        .collect()
}

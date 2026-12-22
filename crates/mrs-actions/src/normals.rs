// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! The `[NodalNormals]` block (`AddNodalNormalsAction`): auxiliary variables with the outward
//! normals at the nodes of some boundaries.
//!
//! Upstream recomputes them at the start of every step from the mesh as given, always with the
//! same result; here they are computed once.

use crate::Reader;
use crate::batch::field;
use crate::contact::section;
use mrs_assembly::Assembler;
use mrs_core::{Error, Result};
use mrs_hit::Node;
use mrs_mesh::Mesh;
use mrs_objects::Coupled;
use mrs_params::{InputParameters, Ty};

pub(crate) const NAMES: [&str; 3] = ["nodal_normal_x", "nodal_normal_y", "nodal_normal_z"];

/// The block, and the input with the variables that it adds.
pub(crate) fn expand(r: &Reader) -> Result<Option<(InputParameters, Node)>> {
    let Some(b) = r.root.find("NodalNormals") else {
        return Ok(None);
    };
    let p = InputParameters::new()
        .def("boundary", Ty::Strs, "ANY_BOUNDARY_ID", "The boundary ID or name where the normals will be computed")
        .opt("corner_boundary", Ty::Str, "boundary ID or name with nodes at 'corners'")
        .def("order", Ty::Enum("FIRST SECOND"), "FIRST", "Specifies the order of variables that hold the nodal normals. Needs to match the order of the mesh");
    let p = r.block(p, b, "NodalNormals")?;
    let order = p.option("order")?;
    let one = |n: &&str| section(n, &b.loc, vec![field("order", &order, &b.loc)]);
    let mut root = r.root.clone();
    let all = NAMES.iter().map(one).collect();
    (root.children).push(section("AuxVariables", &b.loc, all));
    Ok(Some((p, root)))
}

/// Values of the three variables at all nodes.
pub(crate) fn values(
    p: &InputParameters,
    asm: &Assembler,
    mesh: &Mesh,
    aux: &[String],
) -> Result<Vec<(Coupled, Vec<f64>)>> {
    let at = |n: &str| aux.iter().position(|a| a == n);
    let [Some(x), Some(y), Some(z)] = NAMES.map(at) else {
        return Err(Error::input("the variables of [NodalNormals] are missing"));
    };
    let on =
        (mesh.resolve_boundaries(&p.strs("boundary"))).map_err(|e| e.at(p.loc_of("boundary")))?;
    let corner = match p.is_set("corner_boundary") {
        true => {
            let id = mesh.boundary_id(&p.str("corner_boundary")?);
            let unknown = "The corner boundary does not exist in the mesh";
            Some(id.ok_or_else(|| p.err("corner_boundary", unknown))?)
        }
        false => None,
    };
    let v = asm.nodal_normals(x, &on, corner)?;
    Ok([x, y, z]
        .into_iter()
        .enumerate()
        .map(|(k, i)| (Coupled::Aux(i), v.iter().map(|n| n[k]).collect()))
        .collect())
}

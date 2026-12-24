// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! The `[Mesh]` block: mesh types and mesh generators.

use crate::generators::{self, assign, by_normal, choosing, external, filter, on_boundaries};
use crate::{
    Reader, curved, diagnostics, extruding, graph, joining, metadata, numbering, quadrilateral,
    radiation, refining, reshaping, spline, splitting, surfaces,
};
use mrs_assembly::Coord;
use mrs_core::{Error, Result};
use mrs_exec::Frame;
use mrs_hit::Node;
use mrs_mesh::{self as modify, Box3, ElemType, Mesh};
use mrs_params::{InputParameters, Ty, unknown_object};
use std::collections::BTreeMap;

pub(crate) const ELEMS: &str = "EDGE EDGE2 EDGE3 EDGE4 QUAD QUAD4 QUAD8 QUAD9 TRI TRI3 TRI6 TRI7 HEX HEX8 HEX20 \
     HEX27 TET TET4 TET10 TET14 PRISM PRISM6 PRISM15 PRISM18 PRISM20 PRISM21 PYRAMID PYRAMID5 \
     PYRAMID13 PYRAMID14 PYRAMID18 QUADSHELL4 QUADSHELL8 QUADSHELL9 TRISHELL3 HEX32 C0POLYGON";

/// Parameters accepted by every mesh type.
fn common() -> InputParameters {
    InputParameters::new()
        .opt("block_id", Ty::Ints, "IDs of the block id/name pairs")
        .opt("block_name", Ty::Strs, "Names of the block id/name pairs")
        .opt("boundary_id", Ty::Ints, "IDs of the boundary id/name pairs")
        .opt(
            "boundary_name",
            Ty::Strs,
            "Names of the boundary id/name pairs",
        )
        .def(
            "coord_type",
            Ty::Multi("XYZ RZ RSPHERICAL"),
            "XYZ",
            "Type of the coordinate system for each block",
        )
        .def(
            "rz_coord_axis",
            Ty::Enum("X=0 Y=1"),
            "Y",
            "The rotation axis (X | Y) for axisymmetric coordinates",
        )
        .def(
            "uniform_refine",
            Ty::Uint,
            0,
            "Level of uniform refinement applied to the initial mesh",
        )
        .def(
            "second_order",
            Ty::Bool,
            false,
            "Converts a first order mesh to a second order mesh",
        )
        .def(
            "construct_side_list_from_node_list",
            Ty::Bool,
            false,
            "Construct side lists from the nodesets",
        )
        .opt("displacements", Ty::Strs, "The variables corresponding to the x y z displacements of the mesh.  If this is provided then the displacements will be taken into account during the computation. Creation of the displaced mesh can be suppressed even if this is set by setting 'use_displaced_mesh = false'.")
        .def("use_displaced_mesh", Ty::Bool, true, "Create the displaced mesh if the 'displacements' parameter is set. If this is 'false', a displaced mesh will not be created, regardless of whether 'displacements' is set.")
        .def(
            "build_all_side_lowerd_mesh",
            Ty::Bool,
            false,
            "Build the lower-dimensional mesh of all sides",
        )
        .def(
            "allow_renumbering",
            Ty::Bool,
            true,
            "If allow_renumbering=false, node and element numbers are kept fixed until deletion",
        )
        .opt("length_unit", Ty::Str, "How much distance one mesh length unit represents, e.g. 1 cm, 1 nm, 1 ft, 5inches")
        .opt("alpha_rotation", Ty::Real, "The number of degrees that the domain should be alpha-rotated using the Euler angle ZXZ convention from https://en.wikipedia.org/wiki/Euler_angles#Rotation_matrix in order to align with a canonical physical space of your choosing.")
        .range("alpha_rotation", "-180<alpha_rotation<=180")
        .opt("beta_rotation", Ty::Real, "The number of degrees that the domain should be beta-rotated using the Euler angle ZXZ convention from https://en.wikipedia.org/wiki/Euler_angles#Rotation_matrix in order to align with a canonical physical space of your choosing.")
        .range("beta_rotation", "-180<beta_rotation<=180")
        .opt("gamma_rotation", Ty::Real, "The number of degrees that the domain should be gamma-rotated using the Euler angle ZXZ convention from https://en.wikipedia.org/wiki/Euler_angles#Rotation_matrix in order to align with a canonical physical space of your choosing.")
        .range("gamma_rotation", "-180<gamma_rotation<=180")
        .opt("up_direction", Ty::Enum("X=0 Y=1 Z=2"), "Specify what axis corresponds to the up direction in physical space (the opposite of the gravity vector if you will). If this parameter is provided, we will perform a single 90 degree rotation of the domain--if the provided axis is 'x' or 'z', we will not rotate if the axis is 'y'--such that a point which was on the provided axis will now lie on the y-axis, e.g. the y-axis is our canonical up direction. If you want finer grained control than this, please use the 'alpha_rotation', 'beta_rotation', and 'gamma_rotation' parameters.")
        .def("patch_size", Ty::Uint, 40, "The number of nodes to consider in the NearestNode neighborhood.")
        .def(
            "patch_update_strategy",
            Ty::Enum("never always auto iteration"),
            "never",
            "How often to update the geometric search 'patch'. Here the patches of all but 'never' contain every node.",
        )
        .ignored(&[
            "dim",
            "parallel_type",
            "partitioner",
            "centroid_partitioner_direction",
            "nemesis",
            "skip_partitioning",
            "max_leaf_size",
            "construct_node_list_from_side_list",
            "include_local_in_ghosting",
            "ghosting_patch_size",
            "ghosted_boundaries",
            "ghosted_boundaries_inflation",
            "skip_deletion_repartition_after_refine",
        ])
        .unported(&[
            "coord_block",
            "rz_coord_blocks",
            "add_subdomain_ids",
            "add_subdomain_names",
            "add_sideset_ids",
            "add_nodeset_ids",
            "use_split",
            "split_file",
            "add_sideset_names",
            "add_nodeset_names",
        ])
}

fn generated() -> InputParameters {
    let mut p = InputParameters::new()
        .req(
            "dim",
            Ty::Enum("1 2 3"),
            "The dimension of the mesh to be generated",
        )
        .opt(
            "elem_type",
            Ty::Enum(ELEMS),
            "The type of element from libMesh to generate",
        );
    for n in ["nx", "ny", "nz"] {
        p = p.def(n, Ty::Uint, 1, "Number of elements in this direction");
    }
    for (lo, hi, bias, range) in [
        ("xmin", "xmax", "bias_x", "bias_x>=0.5 & bias_x<=2"),
        ("ymin", "ymax", "bias_y", "bias_y>=0.5 & bias_y<=2"),
        ("zmin", "zmax", "bias_z", "bias_z>=0.5 & bias_z<=2"),
    ] {
        p = p
            .def(lo, Ty::Real, 0.0, "Lower coordinate of the generated mesh")
            .def(hi, Ty::Real, 1.0, "Upper coordinate of the generated mesh")
            .def(bias, Ty::Real, 1.0, "Growth of consecutive elements")
            .range(bias, range);
    }
    p.def(
        "gauss_lobatto_grid",
        Ty::Bool,
        false,
        "Grade the mesh to a Gauss-Lobatto grid",
    )
}

fn file() -> InputParameters {
    InputParameters::new()
        .req("file", Ty::Str, "The name of the mesh file to read")
        .ignored(&["skip_partitioning", "clear_spline_nodes"])
        .opt(
            "exodus_extra_element_integers",
            Ty::Strs,
            "The variable names in the mesh file for loading extra element integers",
        )
}

pub(crate) fn input() -> InputParameters {
    InputParameters::new()
        .def("show_info", Ty::Bool, false, "Whether or not to show mesh info after generating the mesh (bounding box, element types, sidesets, nodesets, subdomains, etc)").ignored(&["save_with_name"])
        .unported(&["output", "nemesis"])
        .req("input", Ty::Str, "The mesh we want to modify")
}
fn corners() -> InputParameters {
    input()
        .req(
            "bottom_left",
            Ty::Point,
            "The bottom left point (in x,y,z) of the box",
        )
        .req(
            "top_right",
            Ty::Point,
            "The top right point (in x,y,z) of the box",
        )
        .def(
            "location",
            Ty::Enum("INSIDE OUTSIDE"),
            "INSIDE",
            "Control of where the box applies",
        )
}
/// Declared parameters of the ported mesh types and generators.
pub(crate) fn schema(class: &str) -> Option<InputParameters> {
    let mut p = match class {
        "GeneratedMesh" => common().plus(generated()),
        "FileMesh" => common().plus(file()),
        "AnnularMesh" => common().plus(generators::ring()).range("growth_r", "growth_r>0.0"),
        "MeshGeneratorMesh" => common()
            .opt("final_generator", Ty::Str, "The final generator to use")
            .unported(&["data_driven_generator"]),
        "GeneratedMeshGenerator" => generated()
            .opt("subdomain_ids", Ty::Ints, "Subdomain IDs for each element")
            .opt(
                "subdomain_name",
                Ty::Str,
                "Subdomain name of the whole mesh",
            )
            .opt(
                "boundary_name_prefix",
                Ty::Str,
                "If provided, prefix the built in boundary names",
            )
            .def(
                "boundary_id_offset",
                Ty::Int,
                0,
                "This offset is added to the generated boundary IDs",
            )
            .def("show_info", Ty::Bool, false, "Whether or not to show mesh info after generating the mesh (bounding box, element types, sidesets, nodesets, subdomains, etc)").ignored(&["save_with_name"])
            .opt("extra_element_integers", Ty::Strs, "Names of extra element integers")
            .unported(&["output", "boundary_names"]),
        "FileMeshGenerator" => file()
            .def(
                "use_for_exodus_restart",
                Ty::Bool,
                false,
                "True to indicate that the mesh file this generator is reading can be used for restarting variables",
            )
            .def("show_info", Ty::Bool, false, "Whether or not to show mesh info after generating the mesh (bounding box, element types, sidesets, nodesets, subdomains, etc)").unported(&[
            "output",
            "discontinuous_spline_extraction",
            "constraint_matrix",
        ]),
        "CartesianMeshGenerator" => InputParameters::new()
            .req(
                "dim",
                Ty::Enum("1 2 3"),
                "The dimension of the mesh to be generated",
            )
            .req("dx", Ty::Reals, "Intervals in the X direction")
            .opt(
                "ix",
                Ty::Ints,
                "Number of grids in all intervals in the X direction (default to all one)",
            )
            .opt("dy", Ty::Reals, "Intervals in the Y direction")
            .opt(
                "iy",
                Ty::Ints,
                "Number of grids in all intervals in the Y direction (default to all one)",
            )
            .opt("dz", Ty::Reals, "Intervals in the Z direction")
            .opt(
                "iz",
                Ty::Ints,
                "Number of grids in all intervals in the Z direction (default to all one)",
            )
            .opt("subdomain_id", Ty::Ints, "Block IDs (default to all zero)")
            .def("show_info", Ty::Bool, false, "Whether or not to show mesh info after generating the mesh (bounding box, element types, sidesets, nodesets, subdomains, etc)")
            .unported(&[
                "max_sizes_in_x",
                "max_sizes_in_y",
                "max_sizes_in_z",
                "output",
            ]),
        "SubdomainBoundingBoxGenerator" => corners()
            .req(
                "block_id",
                Ty::Int,
                "Subdomain id to set for inside/outside the bounding box",
            )
            .opt(
                "block_name",
                Ty::Str,
                "Subdomain name to set for inside/outside the bounding box",
            )
            .opt("restricted_subdomains", Ty::Strs, "Only reset subdomain ID for given subdomains within the bounding box")
            .opt("integer_name", Ty::Str, "Element integer to be assigned (default to subdomain ID)"),
        "ParsedSubdomainMeshGenerator" => numbering::with_ids(input())
            .req(
                "combinatorial_geometry",
                Ty::Str,
                "Function expression encoding a combinatorial geometry",
            )
            .req(
                "block_id",
                Ty::Int,
                "Subdomain id to set for inside of the combinatorial",
            )
            .opt(
                "block_name",
                Ty::Str,
                "Subdomain name to set for inside of the combinatorial",
            )
            .opt(
                "constant_names",
                Ty::Strs,
                "Names of constants used in the expression",
            )
            .opt(
                "constant_expressions",
                Ty::Strs,
                "Values for the constants in constant_names",
            )
            .opt(
                "excluded_subdomains",
                Ty::Strs,
                "Subdomains that will not change subdomain/block",
            )
            .opt(
                "included_subdomains",
                Ty::Strs,
                "Subdomains that may change subdomain/block",
            )
            .unported(&["excluded_subdomain_ids"]),
        "SideSetsBetweenSubdomainsGenerator" => by_normal(on_boundaries(choosing(input())))
            .req(
                "primary_block",
                Ty::Strs,
                "The primary set of blocks for which to draw a sideset between",
            )
            .req(
                "paired_block",
                Ty::Strs,
                "The paired set of blocks for which to draw a sideset between",
            )
            .req(
                "new_boundary",
                Ty::Strs,
                "The list of boundary names to create on the supplied subdomain",
            ),
        "BreakBoundaryOnSubdomainGenerator" => input().opt(
            "boundaries",
            Ty::Strs,
            "Boundaries to be broken. Default means to break all boundaries",
        ),
        "SideSetsAroundSubdomainGenerator" => by_normal(external(choosing(input())))
            // declared by MOOSE for all side set generators; this one does not follow sides
            .ignored(&["fixed_normal"])
            .req(
                "block",
                Ty::Strs,
                "The set of blocks around which to create sidesets",
            )
            .req(
                "new_boundary",
                Ty::Strs,
                "The list of boundary names to create on the supplied subdomain",
            ),
        "ExtraNodesetGenerator" => input()
            .req(
                "new_boundary",
                Ty::Strs,
                "The names of the boundaries to create",
            )
            .opt("nodes", Ty::Ints, "The nodes you want to be in the nodeset")
            .opt(
                "coord",
                Ty::Str,
                "The nodes with coordinates you want to be in the nodeset",
            )
            .def(
                "tolerance",
                Ty::Real,
                1e-6,
                "The tolerance in which two nodes are considered identical",
            )
            .def(
                "use_closest_node",
                Ty::Bool,
                false,
                "Whether to use the closest node",
            ),
        "BoundingBoxNodeSetGenerator" => corners().req(
            "new_boundary",
            Ty::Strs,
            "The names of the boundaries to create",
        ),
        "RenameBlockGenerator" => input()
            .opt(
                "old_block",
                Ty::Strs,
                "The names/IDs of the blocks to rename",
            )
            .opt("new_block", Ty::Strs, "The new names/IDs of the blocks")
            .opt("old_block_id", Ty::Ints, "Deprecated: use 'old_block'.")
            .opt("old_block_name", Ty::Strs, "Deprecated: use 'old_block'.")
            .opt("new_block_id", Ty::Ints, "Deprecated: use 'new_block'.")
            .opt("new_block_name", Ty::Strs, "Deprecated: use 'new_block'."),
        "RenameBoundaryGenerator" => input()
            .req(
                "old_boundary",
                Ty::Strs,
                "The names/IDs of the boundaries to rename",
            )
            .req(
                "new_boundary",
                Ty::Strs,
                "The new names/IDs of the boundaries",
            ),
        _ => generators::schema(class)
            .or_else(|| joining::schema(class))
            .or_else(|| extruding::schema(class))
            .or_else(|| radiation::schema(class))
            .or_else(|| reshaping::schema(class))
            .or_else(|| quadrilateral::schema(class))
            .or_else(|| numbering::schema(class))
            .or_else(|| splitting::schema(class))
            .or_else(|| refining::schema(class))
            .or_else(|| surfaces::schema(class))
            .or_else(|| curved::schema(class))
            .or_else(|| (class == diagnostics::CLASS).then(diagnostics::schema))
            .or_else(|| (class == spline::CLASS).then(spline::schema))
            .or_else(|| metadata::schema(class))?,
    };
    p.class = class.to_string();
    Some(p)
}

pub(crate) const CLASSES: [&str; 16] = [
    "GeneratedMesh",
    "AnnularMesh",
    "FileMesh",
    "MeshGeneratorMesh",
    "GeneratedMeshGenerator",
    "FileMeshGenerator",
    "CartesianMeshGenerator",
    "SubdomainBoundingBoxGenerator",
    "ParsedSubdomainMeshGenerator",
    "SideSetsBetweenSubdomainsGenerator",
    "SideSetsAroundSubdomainGenerator",
    "BreakBoundaryOnSubdomainGenerator",
    "ExtraNodesetGenerator",
    "BoundingBoxNodeSetGenerator",
    "RenameBlockGenerator",
    "RenameBoundaryGenerator",
];

fn read(r: &Reader, node: &Node, class: &str, path: &str) -> Result<InputParameters> {
    let mut p = schema(class).ok_or_else(|| unknown_object(class, "Mesh", &node.loc))?;
    r.read(&mut p, node, path)?;
    Ok(p)
}

/// Builds the mesh and its coordinate system.
pub(crate) fn build(r: &Reader) -> Result<(Mesh, Frame)> {
    let Some(block) = r.root.find("Mesh") else {
        return Err(Error::input(
            "No mesh file was supplied and no generation block was provided",
        ));
    };
    let mut generators = r.active(block)?;
    // it divides the mesh among processes; there is one here
    if let Some(i) = generators.iter().position(|b| b.name() == "Partitioner") {
        generators.remove(i);
        println!("Note: [Mesh/Partitioner] has no effect; the program runs as one process.");
    }
    let given = block.str("type");
    let class = match (&given, generators.is_empty()) {
        (Some(t), _) => t.clone(),
        (None, true) => "FileMesh".into(),
        (None, false) => "MeshGeneratorMesh".into(),
    };
    if !generators.is_empty()
        && ["GeneratedMesh", "FileMesh", "AnnularMesh"].contains(&class.as_str())
    {
        return Err(Error::input(format!("Mesh Generators present but the [Mesh] block is set to construct a \"{class}\" mesh, which does not use Mesh Generators in constructing the mesh.")).at(&block.loc));
    }
    let is_batch = |b: &&&Node| b.name() == "BatchMeshGeneratorAction";
    let mut batches = Vec::new();
    for b in generators.iter().filter(is_batch) {
        batches.extend(crate::batch::expand(r, b)?);
    }
    generators.retain(|b| !is_batch(&b));
    generators.extend(&batches);
    let p = read(r, block, &class, "Mesh")?;
    let levels = p.uint("uniform_refine")? + r.refinements;
    if levels > 10 {
        return Err(p.err("uniform_refine", "more than 10 levels of refinement"));
    }
    for n in ["build_all_side_lowerd_mesh"] {
        if p.bool(n)? {
            return Err(Error::not_ported(format!("'Mesh/{n}' is not ported yet")).at(p.loc_of(n)));
        }
    }
    let mut m = match class.as_str() {
        "GeneratedMesh" => box_mesh(&p)?,
        "AnnularMesh" => generators::annulus(&p)?,
        "FileMesh" => read_file(r, &p)?,
        _ => chain(r, &generators, p.get("final_generator"))?,
    };
    let pairs = |ids: &str, names: &str, of: &str| -> Result<Vec<(i32, String)>> {
        let (i, n) = (p.ints(ids)?, p.strs(names));
        if i.len() != n.len() {
            return Err(p.err(
                ids,
                format_args!("You must supply the same number of {of} ids and names parameters"),
            ));
        }
        if let Some(k) = (1..n.len()).find(|&k| n[..k].contains(&n[k])) {
            let text = format_args!("The following dynamic {of} name is not unique: {}", n[k]);
            return Err(p.err(names, text));
        }
        Ok(i.into_iter().map(|i| i as i32).zip(n).collect())
    };
    m.block_names
        .extend(pairs("block_id", "block_name", "block")?);
    m.boundary_names
        .extend(pairs("boundary_id", "boundary_name", "boundary")?);
    if p.bool("construct_side_list_from_node_list")? {
        modify::side_sets_from_node_sets(&mut m);
    }
    m.node_sets_from_side_sets();
    if p.bool("second_order")? {
        m = modify::second_order(&m);
        m.node_sets_from_side_sets();
    }
    m.keeps_numbers = !p.bool("allow_renumbering")?;
    let adaptive = ["Adaptivity", "Executioner/Adaptivity"];
    let mixed = levels > 0 && !m.hanging.is_empty();
    if mixed || adaptive.iter().any(|b| r.root.find(b).is_some()) {
        // the elements can also be merged back to those before the refinement
        let mut forest = refining::levels_of(r, &m)?;
        for _ in 0..levels {
            let marks = vec![mrs_mesh::Mark::Refine; m.n_elems()];
            let shape = |t, i, x| mrs_fe::geometric(t, i, x).0;
            let new = forest.adapt(&marks, &shape);
            if let Some(c) = new.map_err(|e| e.at(p.loc_of("uniform_refine")))? {
                m = c.mesh;
            }
        }
        *r.forest.borrow_mut() = Some(forest);
    } else {
        r.forest.take();
    }
    let left = if r.forest.borrow().is_some() {
        0
    } else {
        levels
    };
    for _ in 0..left {
        m = modify::refine(&m, |t, i, x| mrs_fe::geometric(t, i, x).0)
            .map_err(|e| e.at(p.loc_of("uniform_refine")))?;
    }
    let mut named = std::collections::BTreeMap::new();
    for (id, n) in m.block_names.iter().filter(|(_, n)| !n.is_empty()) {
        if let Some(other) = named.insert(n, id) {
            return Err(Error::input(format!(
                "The subdomain name {n} is used for both subdomain with ID={other} and ID={id}, Please rename one of them!"
            )));
        }
    }
    let frame = frame_of(&p, &m)?;
    Ok((m, frame))
}

/// The mesh of an application, which may be that of its parent.
pub(crate) fn for_app(
    r: &Reader,
    child: Option<&crate::multiapps::Child>,
) -> Result<(Mesh, Frame)> {
    if let Some(c) = child
        && let Some(m) = &c.mesh
    {
        let mut shared = Mesh::clone(m);
        let mut frame = match r.root.find("Mesh") {
            // the mesh brings its coordinate system, unless the input names another one
            Some(b) if b.str("coord_type").is_none() => c.frame,
            Some(b) => {
                let class = b.str("type").unwrap_or_else(|| "MeshGeneratorMesh".into());
                frame_of(&read(r, b, &class, "Mesh")?, &shared)?
            }
            None => c.frame,
        };
        shift(&mut shared, &mut frame, c.shift)?;
        return Ok((shared, frame));
    }
    let (mut mesh, mut frame) = build(r)?;
    if let Some(f) = r.forest.borrow_mut().as_mut()
        && let Some(by) = child.and_then(|c| c.shift)
    {
        frame.clone().place(f.nodes_mut(), by)?;
    }
    shift(&mut mesh, &mut frame, child.and_then(|c| c.shift))?;
    Ok((mesh, frame))
}

fn shift(m: &mut Mesh, frame: &mut Frame, by: Option<[f64; 3]>) -> Result<()> {
    by.map_or(Ok(()), |by| frame.place(&mut m.nodes, by))
}

/// `MooseAppCoordTransform`
fn frame_of(p: &InputParameters, m: &Mesh) -> Result<Frame> {
    let mut f = Frame::new(coordinates(p, m)?);
    let angles = ["alpha_rotation", "beta_rotation", "gamma_rotation"];
    if angles.iter().any(|a| p.is_set(a)) {
        if p.is_set("up_direction") {
            return Err(Error::input(
                "Cannot simultaneously set rotation angles as well as an up direction",
            ));
        }
        let mut of = [0.0; 3];
        for (x, a) in of.iter_mut().zip(angles) {
            *x = p.opt_real(a)?.unwrap_or(0.0);
        }
        f.rotate(of)?;
    } else if p.is_set("up_direction") {
        f.set_up(match &*p.option("up_direction")? {
            "X" => 0,
            "Y" => 1,
            _ => 2,
        })?;
    }
    if p.is_set("length_unit") {
        let scale = mrs_hit::length(&p.str("length_unit")?);
        f.set_scale(scale.map_err(|e| p.err("length_unit", e))?);
    }
    Ok(f)
}

fn coordinates(p: &InputParameters, m: &Mesh) -> Result<Coord> {
    let types = p.option("coord_type")?;
    let mut types: Vec<&str> = types.split_whitespace().collect();
    types.dedup();
    let coord = match types[..] {
        ["XYZ"] => Coord::Xyz,
        ["RZ"] => Coord::Rz(usize::from(p.option("rz_coord_axis")? == "X")),
        ["RSPHERICAL"] => Coord::Spherical,
        _ => {
            return Err(Error::not_ported(
                "different coordinate systems per block are not ported yet",
            )
            .at(p.loc_of("coord_type")));
        }
    };
    if let (Coord::Rz(_), Some(e)) = (&coord, m.types.iter().position(|t| t.dim() == 3)) {
        return Err(Error::input(format!(
            "An RZ coordinate system was requested for subdomain {} which contains 3D elements",
            m.subdomain[e]
        ))
        .at(p.loc_of("coord_type")));
    }
    Ok(coord)
}

fn elem_type(p: &InputParameters, dim: usize) -> Result<ElemType> {
    let Some(name) = p.get("elem_type") else {
        return Ok([ElemType::Edge2, ElemType::Quad4, ElemType::Hex8][dim - 1]);
    };
    ElemType::parse(name).ok_or_else(|| {
        Error::not_ported(format!("element type '{name}' is not ported yet"))
            .at(p.loc_of("elem_type"))
    })
}

fn box_mesh(p: &InputParameters) -> Result<Mesh> {
    if p.bool("gauss_lobatto_grid")? {
        return Err(Error::not_ported("'gauss_lobatto_grid' is not ported yet")
            .at(p.loc_of("gauss_lobatto_grid")));
    }
    let dim = p.uint("dim")?;
    let b = Box3 {
        dim,
        n: [p.uint("nx")?, p.uint("ny")?, p.uint("nz")?],
        min: [p.real("xmin")?, p.real("ymin")?, p.real("zmin")?],
        max: [p.real("xmax")?, p.real("ymax")?, p.real("zmax")?],
        bias: [p.real("bias_x")?, p.real("bias_y")?, p.real("bias_z")?],
    };
    let t = elem_type(p, dim)?;
    for k in 0..dim {
        if !(b.max[k] > b.min[k]) {
            let n = ["xmax", "ymax", "zmax"][k];
            return Err(p.err(
                n,
                format_args!("{n} must be larger than {}", ["xmin", "ymin", "zmin"][k]),
            ));
        }
        if b.n[k] == 0 {
            return Err(p.err(
                ["nx", "ny", "nz"][k],
                "the number of elements must be positive",
            ));
        }
    }
    let cells = b.n[..dim].iter().try_fold(1usize, |a, &n| a.checked_mul(n));
    if cells.is_none_or(|c| c > 100_000_000) {
        return Err(p.obj_err("the mesh would have more than 1e8 elements"));
    }
    mrs_mesh::generate(&b, t).map_err(|e| e.at(&p.loc))
}

pub(crate) fn read_file(r: &Reader, p: &InputParameters) -> Result<Mesh> {
    let name = p.str("file")?;
    let path = p.file("file", &r.dir, &name);
    if name.ends_with("-mesh.cpa.gz") || path.file_name().is_some_and(|n| n == "LATEST") {
        let base = name.strip_suffix("-mesh.cpa.gz").unwrap_or(&name);
        return mrs_exec::resolve(&p.file("file", &r.dir, base), "mesh")
            .and_then(|b| mrs_exec::read_mesh(&b))
            .map_err(|e| e.at(p.loc_of("file")));
    }
    if name.ends_with(".stl") {
        return std::fs::read(&path)
            .map_err(|e| Error::io(format!("cannot read '{}': {e}", path.display())))
            .and_then(|b| mrs_io::stl::read(&b))
            .map_err(|e| e.at(p.loc_of("file")));
    }
    if !name.ends_with(".e") && !name.ends_with(".exo") && !name.contains(".e-s") {
        return Err(Error::not_ported(format!(
            "mesh files other than Exodus and STL ('{name}') are not ported yet"
        ))
        .at(p.loc_of("file")));
    }
    let (x, mut m) = mrs_io::Exodus::read(&path)
        .and_then(|x| x.to_mesh().map(|m| (x, m)))
        .map_err(|e| e.at(p.loc_of("file")))?;
    let param = "exodus_extra_element_integers";
    if p.declares(param) {
        (x.add_integers(&mut m, &p.strs(param))).map_err(|e| e.at(p.loc_of(param)))?;
    }
    Ok(m)
}

/// Runs the generators in dependency order and returns the mesh of the final one.
fn chain(r: &Reader, blocks: &[&Node], last: Option<&str>) -> Result<Mesh> {
    let mut ps = Vec::new();
    for b in blocks {
        let path = format!("Mesh/{}", b.name());
        let class = b.str("type").ok_or_else(|| {
            Error::input(format!("missing required parameter '{path}/type'")).at(&b.loc)
        })?;
        let p = read(r, b, &class, &path)?;
        reshaping::check(&p)?;
        ps.push(p);
    }
    let names: Vec<_> = ps.iter().map(|p| (p.name.clone(), p.loc.clone())).collect();
    let find = |p: &InputParameters, param: &str, n: &str| {
        names.iter().position(|(m, _)| m == n).ok_or_else(|| {
            p.err(
                param,
                format_args!("The mesh generator '{n}' does not exist"),
            )
        })
    };
    let mut deps = Vec::new();
    for p in &ps {
        let mut on = Vec::new();
        for param in [
            "input",
            "inputs",
            "extrusion_curve",
            "start_mesh",
            "end_mesh",
            "input_mesh_1",
            "input_mesh_2",
            "proximity_mesh",
            "manifold",
        ]
        .into_iter()
        .filter(|n| p.declares(n))
        {
            for i in p.strs(param) {
                on.push(find(p, param, &i)?);
            }
        }
        deps.push(on);
    }
    let order = graph::order("MeshGenerator system", &names, &deps).map_err(|e| {
        let cycle = graph::cycle(&deps);
        let list: Vec<&str> = cycle.iter().map(|&i| names[i].0.as_str()).collect();
        let text = format!(
            "Cyclic dependencies detected in mesh generation: {}",
            list.join(" <- ")
        );
        match e.loc {
            Some(loc) => Error::input(text).at(&loc),
            None => Error::input(text),
        }
    })?;
    let is_used = |i: usize| deps.iter().any(|d| d.contains(&i));
    let finals: Vec<usize> = (0..ps.len()).filter(|&i| !is_used(i)).collect();
    let end = match last {
        Some(n) => names.iter().position(|(m, _)| m == n).ok_or_else(|| {
            Error::input(format!("The forced final generator '{n}' does not exist"))
        })?,
        None if finals.len() == 1 => finals[0],
        None => {
            let l: Vec<&str> = finals.iter().map(|&i| names[i].0.as_str()).collect();
            let (last, rest) = l.split_last().unwrap_or((&"", &[]));
            return Err(Error::input(format!(
                "Your MeshGenerator tree contains multiple possible generator outputs :\n\"{last}\" and one or more of the following from an independent set: \"{}\"\n\nThis may be due to a missing dependency or may be intentional. Please select the final MeshGenerator in\nthe [Mesh] block with the \"final_generator\" parameter or add additional dependencies to remove the ambiguity.",
                rest.join(", ")
            )));
        }
    };
    let mut done: Vec<Option<Mesh>> = vec![None; ps.len()];
    for i in order {
        let inputs = deps[i].iter().filter_map(|&d| done[d].clone()).collect();
        let made = run(r, &ps[i], inputs)?;
        if ps[i].declares("show_info") && ps[i].bool("show_info")? {
            describe(&names[i].0, &made);
        }
        done[i] = Some(made);
    }
    done[end]
        .take()
        .ok_or_else(|| Error::input("the [Mesh] block has no generators"))
}

/// Id of a boundary given by name or number; a new name gets the next free id.
pub(crate) fn boundary_id(m: &Mesh, name: &str) -> i32 {
    m.boundary_id(name)
        .unwrap_or_else(|| modify::next_boundary_id(m).max(1))
}

/// Prints what a mesh generator made, in the words of libMesh.
fn describe(name: &str, m: &Mesh) {
    let kinds = |of: &mut dyn Iterator<Item = ElemType>| {
        let all: std::collections::BTreeSet<ElemType> = of.collect();
        let names: Vec<String> = (all.iter().map(|t| format!("{t:?}").to_uppercase())).collect();
        names.join(", ")
    };
    let called = |names: &BTreeMap<i32, String>, id: i32| match names.get(&id) {
        Some(n) if !n.is_empty() => format!("{id} ({n})"),
        _ => id.to_string(),
    };
    println!("Mesh Generator '{name}'\n Mesh Information:");
    println!("  n_nodes()={}\n  n_elem()={}", m.n_nodes(), m.n_elems());
    println!("  n_subdomains()={}", m.blocks().len());
    let over = |start: f64, with: fn(f64, f64) -> f64| {
        [0, 1, 2].map(|k| m.nodes.iter().map(|x| x[k]).fold(start, with))
    };
    let (lo, hi) = (
        over(f64::INFINITY, f64::min),
        over(f64::NEG_INFINITY, f64::max),
    );
    println!("\n Mesh Bounding Box:\n  Minimum: {lo:?}\n  Maximum: {hi:?}");
    println!(
        "\n Mesh Element Type(s):\n  {}",
        kinds(&mut m.types.iter().copied())
    );
    println!("\n Mesh Nodesets:");
    for (&id, nodes) in &m.node_sets {
        println!(
            "  Nodeset {}, {} nodes",
            called(&m.boundary_names, id),
            nodes.len()
        );
    }
    println!("\n Mesh Sidesets:");
    for (&id, sides) in &m.side_sets {
        let of = kinds(
            &mut sides
                .iter()
                .map(|&(e, s)| m.types[e as usize].side_type(s as usize)),
        );
        println!(
            "  Sideset {}, {} sides ({of})",
            called(&m.boundary_names, id),
            sides.len()
        );
    }
    println!("\n Mesh Subdomains:");
    for b in m.blocks() {
        let of = || (0..m.n_elems()).filter(|&e| m.subdomain[e] == b);
        let kinds = kinds(&mut of().map(|e| m.types[e]));
        println!(
            "  Subdomain {}: {} elems ({kinds})",
            called(&m.block_names, b),
            of().count()
        );
    }
}

/// The parameter that holds the old or the new blocks of `RenameBlockGenerator`, which has
/// deprecated names for them.
fn names_of(r: &Reader, p: &InputParameters, which: &str) -> Result<&'static str> {
    let [block, id, name] = match which {
        "old" => ["old_block", "old_block_id", "old_block_name"],
        _ => ["new_block", "new_block_id", "new_block_name"],
    };
    if p.is_set(id) && p.is_set(name) {
        return Err(p.err(id, format_args!("Cannot use in combination with '{name}'. Please use '{block}' instead; '{id}' and '{name}' are deprecated.")));
    }
    let Some(old) = [id, name].into_iter().find(|n| p.is_set(n)) else {
        return Ok(block);
    };
    if p.is_set(block) {
        return Err(p.err(
            old,
            format_args!("Cannot use with '{block}'. Use only '{block}'; '{old}' is deprecated."),
        ));
    }
    let text = format!("The parameter '{old}' is deprecated.\nUse '{block}' instead of '{old}'.");
    r.deprecated.borrow_mut().push(text);
    Ok(old)
}

/// The numbers that blocks or boundaries get from `RenameBlockGenerator` or
/// `RenameBoundaryGenerator`, and the names of these numbers. `ids` are the present numbers of
/// `old`, `known` the present names.
fn renamed(
    old: &[String],
    new: &[String],
    ids: &[i32],
    known: &BTreeMap<i32, String>,
    boundary: bool,
) -> (Vec<i32>, BTreeMap<i32, String>) {
    let number = |n: &String| n.parse::<i32>().ok();
    let mut names = BTreeMap::new();
    let mut targets = Vec::new();
    for ((old, new), &id) in old.iter().zip(new).zip(ids) {
        if let Some(target) = number(new) {
            // the old name moves along
            let name = match number(old) {
                Some(_) => known.get(&id).filter(|n| !n.is_empty()),
                None => Some(old),
            };
            if let Some(name) = name {
                // a name that repeats the number follows the number
                let follows = boundary && *name == id.to_string();
                names.insert(
                    target,
                    if follows {
                        target.to_string()
                    } else {
                        name.clone()
                    },
                );
            }
            targets.push(target);
            continue;
        }
        // a name that is there already means its number
        let mut there = known.iter().chain(&names);
        let target = there.find(|(_, n)| *n == new).map_or(id, |(&i, _)| i);
        names.insert(target, new.clone());
        targets.push(target);
    }
    (targets, names)
}

fn run(r: &Reader, p: &InputParameters, inputs: Vec<Mesh>) -> Result<Mesh> {
    refining::check(p, &inputs)?;
    if generators::CLASSES.contains(&p.class.as_str()) {
        return generators::run(r, p, inputs);
    }
    if joining::CLASSES.contains(&p.class.as_str()) {
        return joining::run(r, p, inputs);
    }
    if reshaping::CLASSES.contains(&p.class.as_str()) {
        return reshaping::run(r, p, inputs);
    }
    if surfaces::CLASSES.contains(&p.class.as_str()) {
        return surfaces::run(r, p, inputs);
    }
    if curved::CLASSES.contains(&p.class.as_str()) {
        return curved::run(p, inputs);
    }
    if quadrilateral::CLASSES.contains(&p.class.as_str()) {
        return quadrilateral::run(p);
    }
    if p.class == spline::CLASS {
        return spline::run(p, inputs);
    }
    let mut inputs = inputs.into_iter();
    let mut m = inputs.next().unwrap_or_default();
    if extruding::CLASSES.contains(&p.class.as_str()) {
        return extruding::run(p, m, inputs.collect());
    }
    if p.class == diagnostics::CLASS {
        diagnostics::run(r, p, &m)?;
        return Ok(m);
    }
    if refining::CLASSES.contains(&p.class.as_str()) {
        return refining::run(r, p, m);
    }
    if splitting::CLASSES.contains(&p.class.as_str()) {
        return splitting::run(r, p, &m);
    }
    if numbering::CLASSES.contains(&p.class.as_str()) {
        numbering::run(p, &mut m)?;
        return Ok(m);
    }
    let single = |param: &str| -> Result<String> {
        match &p.strs(param)[..] {
            [one] => Ok(one.clone()),
            _ => Err(Error::not_ported(format!(
                "several names in '{}/{param}' are not ported yet",
                p.path
            ))
            .at(p.loc_of(param))),
        }
    };
    match p.class.as_str() {
        "GeneratedMeshGenerator" => {
            m = box_mesh(p)?;
            let ids = p.ints("subdomain_ids")?;
            if !ids.is_empty() {
                match ids[..] {
                    [id] => m.subdomain.fill(id as i32),
                    _ if ids.len() == m.n_elems() => {
                        m.subdomain = ids.iter().map(|&i| i as i32).collect();
                    }
                    _ => {
                        let text = "Size must equal the number of elements";
                        return Err(p.err("subdomain_ids", text));
                    }
                }
            }
            if let Some(n) = p.get("subdomain_name") {
                if ids.len() > 1 {
                    return Err(p.err("subdomain_ids", "Specifying a subdomain_name is only supported for a single entry in subdomain_ids"));
                }
                let id = ids.first().map_or(0, |&i| i as i32);
                m.block_names.insert(id, n.to_string());
            }
            let offset = p.int("boundary_id_offset")? as i32;
            let prefix = p
                .get("boundary_name_prefix")
                .map(|s| format!("{s}_"))
                .unwrap_or_default();
            for n in m.boundary_names.values_mut() {
                n.insert_str(0, &prefix);
            }
            m.shift_boundaries(offset);
            for n in p.strs("extra_element_integers") {
                m.add_integer(&n);
            }
        }
        "FileMeshGenerator" => m = read_file(r, p)?,
        "CartesianMeshGenerator" => m = cartesian(p)?,
        "SubdomainBoundingBoxGenerator" => {
            let ends = [&p.point("bottom_left")?, &p.point("top_right")?];
            let inside = p.option("location")? == "INSIDE";
            let part = numbering::admitted(p, &m)?;
            let id = p.int("block_id")? as i32;
            if let Some(name) = p.get("integer_name") {
                let k = numbering::existing(p, &m, "integer_name", name)?;
                for e in (0..m.n_elems()).filter(|&e| part[e]) {
                    if modify::in_box(&m.centroid(e), ends[0], ends[1]) == inside {
                        m.integers[k].1[e] = id as u64;
                    }
                }
            } else {
                modify::subdomain_box_among(&mut m, ends, id, p.get("block_name"), inside, &part);
            }
        }
        "ParsedSubdomainMeshGenerator" => {
            let value = numbering::by_element(p, &m, "combinatorial_geometry", Mesh::centroid)?;
            let id = p.int("block_id")? as i32;
            for k in joining::changeable(p, &m)? {
                if value(&m, k) != 0.0 {
                    m.subdomain[k] = id;
                }
            }
            if let Some(n) = p.get("block_name") {
                m.block_names.insert(id, n.to_string());
            }
        }
        "SideSetsBetweenSubdomainsGenerator" => {
            let names = p.strs("new_boundary");
            let f = filter(p, &m, ("primary_block", "paired_block"), &names)?;
            let sides = f.sides(&m, &m.neighbors());
            assign(p, &mut m, sides, &names)?;
        }
        c if metadata::CLASSES.contains(&c) => metadata::run(p, &mut m)?,
        radiation::PATCHES => radiation::divide(p, &mut m)?,
        "BreakBoundaryOnSubdomainGenerator" => {
            let mut ids = Vec::new();
            for n in p.strs("boundaries") {
                ids.push(m.boundary_id(&n).ok_or_else(|| {
                    let text = format_args!("The boundary '{n}' was not found in the mesh");
                    p.err("boundaries", text)
                })?);
            }
            if !p.is_set("boundaries") {
                ids.extend(m.side_sets.keys());
            }
            modify::break_boundaries(&mut m, &ids);
        }
        "SideSetsAroundSubdomainGenerator" => {
            let names = p.strs("new_boundary");
            let f = filter(p, &m, ("block", ""), &names)?;
            let nb = m.neighbors();
            let mut sides = f.sides(&m, &nb);
            let inside = f.blocks.unwrap_or_default();
            sides.retain(|&(e, s)| {
                nb[e as usize][s as usize]
                    .is_none_or(|o| !inside.contains(&m.subdomain[o as usize]))
            });
            assign(p, &mut m, sides, &names)?;
        }
        "ExtraNodesetGenerator" => {
            let mut nodes = Vec::new();
            for n in p.ints("nodes")? {
                if n < 0 || n as usize >= m.n_nodes() {
                    return Err(p.err("nodes", format_args!("node {n} does not exist")));
                }
                nodes.push(n as u32);
            }
            for c in p
                .get("coord")
                .unwrap_or_default()
                .split(';')
                .filter(|c| !c.trim().is_empty())
            {
                let v: Option<Vec<f64>> = c.split_whitespace().map(|w| w.parse().ok()).collect();
                let v = v
                    .filter(|v| v.len() <= 3)
                    .ok_or_else(|| p.err("coord", "cannot read the coordinates"))?;
                let at = std::array::from_fn(|k| v.get(k).copied().unwrap_or(0.0));
                let near = modify::nearest_node(&m, at);
                let d = near.map_or(f64::MAX, |n| {
                    (0..3)
                        .map(|k| (m.nodes[n as usize][k] - at[k]).powi(2))
                        .sum::<f64>()
                        .sqrt()
                });
                match near {
                    Some(n) if p.bool("use_closest_node")? || d <= p.real("tolerance")? => {
                        nodes.push(n)
                    }
                    _ => {
                        let outside = (0..3).any(|k| {
                            let x = || m.nodes.iter().map(|x| x[k]);
                            at[k] < x().fold(f64::MAX, f64::min)
                                || at[k] > x().fold(f64::MIN, f64::max)
                        });
                        let text = if outside {
                            "Unable to locate the following point within the domain, please check its coordinates:"
                        } else {
                            "No node found at point:"
                        };
                        return Err(p.err("coord", format_args!("{text}\n{at:?}")));
                    }
                }
            }
            if nodes.is_empty() {
                return Err(p.obj_err("must have at least one of 'nodes' and 'coord'"));
            }
            let n = single("new_boundary")?;
            let id = boundary_id(&m, &n);
            modify::add_node_set(&mut m, nodes, id, &n);
        }
        "BoundingBoxNodeSetGenerator" => {
            let mut nodes =
                modify::nodes_in_box(&m, p.point("bottom_left")?, p.point("top_right")?);
            if p.option("location")? == "OUTSIDE" {
                nodes = (0..m.n_nodes() as u32)
                    .filter(|n| !nodes.contains(n))
                    .collect();
            }
            if nodes.is_empty() {
                return Err(p.obj_err("No nodes found within the bounding box"));
            }
            let n = single("new_boundary")?;
            let id = boundary_id(&m, &n);
            modify::add_node_set(&mut m, nodes, id, &n);
        }
        "RenameBlockGenerator" => {
            let [from, to] = [names_of(r, p, "old")?, names_of(r, p, "new")?];
            let (old, new) = (p.strs(from), p.strs(to));
            if old.len() != new.len() {
                let text = format_args!(
                    "Length ({}) must be the same length as '{from}' ({})",
                    new.len(),
                    old.len()
                );
                return Err(p.err(to, text));
            }
            let known = m.blocks();
            let missing: Vec<&str> = (old.iter().map(String::as_str))
                .filter(|n| m.block_id(n).is_none_or(|b| !known.contains(&b)))
                .collect();
            if !missing.is_empty() {
                return Err(p.err(
                    from,
                    format_args!(
                        "The following blocks were requested to be renamed, but do not exist: {}",
                        missing.join(" ")
                    ),
                ));
            }
            let ids = m.resolve_blocks(&old).map_err(|e| e.at(p.loc_of(from)))?;
            let (targets, names) = renamed(&old, &new, &ids, &m.block_names, false);
            let mut to = BTreeMap::new();
            for (&i, target) in ids.iter().zip(targets) {
                m.block_names.remove(&i);
                to.entry(i).or_insert(target);
            }
            m.block_names.extend(names);
            m.subdomain
                .iter_mut()
                .for_each(|s| *s = *to.get(s).unwrap_or(s));
        }
        "RenameBoundaryGenerator" => {
            let (old, new) = (p.strs("old_boundary"), p.strs("new_boundary"));
            if old.len() != new.len() {
                return Err(p.err("new_boundary", "Must be the same length as 'old_boundary'"));
            }
            for n in old.iter().chain(&new) {
                if n.parse::<i64>().is_ok_and(|i| i16::try_from(i).is_err()) {
                    return Err(p.obj_err(format_args!("BoundaryName {n} is not within the numeric limits of the expected ID type short.")));
                }
            }
            let has = |b: i32| m.side_sets.contains_key(&b) || m.node_sets.contains_key(&b);
            let missing: Vec<&str> = (old.iter().map(String::as_str))
                .filter(|n| m.boundary_id(n).is_none_or(|b| !has(b)))
                .collect();
            if !missing.is_empty() {
                return Err(p.err("old_boundary", format_args!("The following boundaries were requested to be renamed, but do not exist: {}", missing.join(" "))));
            }
            let ids = m
                .resolve_boundaries(&old)
                .map_err(|e| e.at(p.loc_of("old_boundary")))?;
            let (targets, names) = renamed(&old, &new, &ids, &m.boundary_names, true);
            let mut moved = Vec::new();
            for (&i, target) in ids.iter().zip(targets) {
                m.boundary_names.remove(&i);
                moved.push((target, m.side_sets.remove(&i), m.node_sets.remove(&i)));
            }
            m.boundary_names.extend(names);
            for (target, s, n) in moved {
                if let Some(s) = s {
                    m.side_sets.entry(target).or_default().extend(s);
                }
                if let Some(n) = n {
                    let set = m.node_sets.entry(target).or_default();
                    set.extend(n);
                    set.sort_unstable();
                    set.dedup();
                }
            }
        }
        c => {
            return Err(
                Error::input(format!("'{c}' is a mesh type, not a mesh generator")).at(&p.loc),
            );
        }
    }
    Ok(m)
}

fn cartesian(p: &InputParameters) -> Result<Mesh> {
    let dim = p.uint("dim")?;
    let mut ticks = [vec![0.0], vec![0.0], vec![0.0]];
    // interval of every cell, per direction
    let mut interval: [Vec<usize>; 3] = [vec![0], vec![0], vec![0]];
    let mut count = [1usize; 3];
    for (k, (d, i)) in [("dx", "ix"), ("dy", "iy"), ("dz", "iz")]
        .into_iter()
        .enumerate()
    {
        let len = p.reals(d)?;
        if k >= dim {
            if !len.is_empty() {
                return Err(p.err(d, format_args!("{d} provided for {dim}D")));
            }
            continue;
        }
        if len.is_empty() {
            return Err(p.obj_err(format_args!("{d} is not provided")));
        }
        let mut n = p.ints(i)?;
        if n.is_empty() {
            n = vec![1; len.len()];
        }
        if n.len() != len.len() {
            return Err(p.err(i, format_args!("{i} must be in the same size of {d}")));
        }
        if n.iter().any(|&n| !(1..=1_000_000).contains(&n)) || len.iter().any(|&l| !(l > 0.0)) {
            return Err(p.err(d, "intervals and their divisions must be positive"));
        }
        count[k] = len.len();
        interval[k].clear();
        let mut start = 0.0;
        for (j, (&l, &n)) in len.iter().zip(&n).enumerate() {
            for q in 1..=n {
                ticks[k].push(start + l / n as f64 * q as f64);
                interval[k].push(j);
            }
            start += l;
        }
    }
    let ids = p.ints("subdomain_id")?;
    let total: usize = count.iter().product();
    if !ids.is_empty() && ids.len() != total {
        return Err(p.err(
            "subdomain_id",
            "subdomain_id must be in the size of product of sizes of dx, dy and dz",
        ));
    }
    let t = [ElemType::Edge2, ElemType::Quad4, ElemType::Hex8][dim - 1];
    let mut m = mrs_mesh::rectilinear(dim, &ticks, t).map_err(|e| e.at(&p.loc))?;
    if !ids.is_empty() {
        let mut e = 0;
        for &z in &interval[2] {
            for &y in &interval[1] {
                for &x in &interval[0] {
                    m.subdomain[e] = ids[x + count[0] * (y + count[1] * z)] as i32;
                    e += 1;
                }
            }
        }
    }
    Ok(m)
}

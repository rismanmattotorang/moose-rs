// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! The `[Mesh]` block: mesh types and mesh generators.

use crate::{Reader, graph};
use mrs_assembly::Coord;
use mrs_core::{Error, Result};
use mrs_expr::Expr;
use mrs_hit::Node;
use mrs_mesh::{self as modify, Box3, ElemType, Mesh};
use mrs_params::{InputParameters, Ty, unknown_object};

const ELEMS: &str = "EDGE EDGE2 EDGE3 EDGE4 QUAD QUAD4 QUAD8 QUAD9 TRI TRI3 TRI6 TRI7 HEX HEX8 HEX20 \
     HEX27 TET TET4 TET10 TET14 PRISM PRISM6 PRISM15 PRISM18 PRISM20 PRISM21 PYRAMID PYRAMID5 \
     PYRAMID13 PYRAMID14 PYRAMID18 QUADSHELL4 QUADSHELL8 QUADSHELL9 TRISHELL3 HEX32";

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
        .def(
            "build_all_side_lowerd_mesh",
            Ty::Bool,
            false,
            "Build the lower-dimensional mesh of all sides",
        )
        .ignored(&[
            "dim",
            "parallel_type",
            "allow_renumbering",
            "partitioner",
            "centroid_partitioner_direction",
            "patch_size",
            "patch_update_strategy",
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
            "displacements",
            "use_displaced_mesh",
            "coord_block",
            "rz_coord_blocks",
            "add_subdomain_ids",
            "add_subdomain_names",
            "add_sideset_ids",
            "add_nodeset_ids",
            "length_unit",
            "alpha_rotation",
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
        .ignored(&[
            "skip_partitioning",
            "allow_renumbering",
            "clear_spline_nodes",
        ])
        .unported(&["use_for_exodus_restart", "exodus_extra_element_integers"])
}

fn input() -> InputParameters {
    InputParameters::new()
        .ignored(&["show_info", "save_with_name"])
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
const SIDES_UNPORTED: [&str; 7] = [
    "included_boundaries",
    "included_neighbors",
    "include_only_external_sides",
    "replace",
    "normal_tol",
    "excluded_boundaries",
    "variance",
];

/// Declared parameters of the ported mesh types and generators.
pub(crate) fn schema(class: &str) -> Option<InputParameters> {
    let mut p = match class {
        "GeneratedMesh" => common().plus(generated()),
        "FileMesh" => common().plus(file()),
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
            .ignored(&["show_info", "save_with_name"])
            .unported(&["extra_element_integers", "output", "boundary_names"]),
        "FileMeshGenerator" => file().ignored(&["show_info"]).unported(&[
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
            .ignored(&["show_info"])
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
            .unported(&["integer_name", "restricted_subdomains"]),
        "ParsedSubdomainMeshGenerator" => input()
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
            .unported(&["excluded_subdomain_ids", "extra_element_integer_names"]),
        "SideSetsBetweenSubdomainsGenerator" => input()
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
            )
            .unported(&["normal"])
            .unported(&SIDES_UNPORTED),
        "BreakBoundaryOnSubdomainGenerator" => input().opt(
            "boundaries",
            Ty::Strs,
            "Boundaries to be broken. Default means to break all boundaries",
        ),
        "SideSetsAroundSubdomainGenerator" => input()
            .req(
                "block",
                Ty::Strs,
                "The set of blocks around which to create sidesets",
            )
            .req(
                "new_boundary",
                Ty::Strs,
                "The list of boundary names to create on the supplied subdomain",
            )
            .opt("normal", Ty::Point, "Only sides with this normal are added")
            .unported(&SIDES_UNPORTED),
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
            .req(
                "old_block",
                Ty::Strs,
                "The names/IDs of the blocks to rename",
            )
            .req("new_block", Ty::Strs, "The new names/IDs of the blocks"),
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
        _ => return None,
    };
    p.class = class.to_string();
    Some(p)
}

pub(crate) const CLASSES: [&str; 15] = [
    "GeneratedMesh",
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
pub(crate) fn build(r: &Reader) -> Result<(Mesh, Coord)> {
    let Some(block) = r.root.find("Mesh") else {
        return Err(Error::input(
            "No mesh file was supplied and no generation block was provided",
        ));
    };
    let generators = r.active(block)?;
    let given = block.str("type");
    let class = match (&given, generators.is_empty()) {
        (Some(t), _) => t.clone(),
        (None, true) => "FileMesh".into(),
        (None, false) => "MeshGeneratorMesh".into(),
    };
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
        "GeneratedMesh" | "FileMesh" if !generators.is_empty() => {
            return Err(Error::not_ported(
                "combining a mesh type with mesh generators is not ported yet",
            )
            .at(&block.loc));
        }
        "GeneratedMesh" => box_mesh(&p)?,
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
    for _ in 0..levels {
        m = modify::refine(&m, |t, i, x| mrs_fe::geometric(t, i, x).0)
            .map_err(|e| e.at(p.loc_of("uniform_refine")))?;
    }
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
    Ok((m, coord))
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

fn read_file(r: &Reader, p: &InputParameters) -> Result<Mesh> {
    let name = p.str("file")?;
    if !name.ends_with(".e") && !name.ends_with(".exo") && !name.contains(".e-s") {
        return Err(Error::not_ported(format!(
            "mesh files other than Exodus ('{name}') are not ported yet"
        ))
        .at(p.loc_of("file")));
    }
    mrs_io::Exodus::read(&r.dir.join(&name))
        .and_then(|x| x.to_mesh())
        .map_err(|e| e.at(p.loc_of("file")))
}

/// Runs the generators in dependency order and returns the mesh of the final one.
fn chain(r: &Reader, blocks: &[&Node], last: Option<&str>) -> Result<Mesh> {
    let mut ps = Vec::new();
    for b in blocks {
        let path = format!("Mesh/{}", b.name());
        let class = b.str("type").ok_or_else(|| {
            Error::input(format!("missing required parameter '{path}/type'")).at(&b.loc)
        })?;
        ps.push(read(r, b, &class, &path)?);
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
        deps.push(match p.get("input") {
            Some(i) => vec![find(p, "input", i)?],
            None => vec![],
        });
    }
    let order = graph::order("MeshGenerator system", &names, &deps)?;
    let is_used = |i: usize| deps.iter().any(|d| d.contains(&i));
    let finals: Vec<usize> = (0..ps.len()).filter(|&i| !is_used(i)).collect();
    let end = match last {
        Some(n) => names.iter().position(|(m, _)| m == n).ok_or_else(|| {
            Error::input(format!("The forced final generator '{n}' does not exist"))
        })?,
        None if finals.len() == 1 => finals[0],
        None => {
            let l: Vec<&str> = finals.iter().map(|&i| names[i].0.as_str()).collect();
            return Err(Error::input(format!(
                "Ambiguity in final generator(s) detected. More than one candidate final generator \
                 was found: {}",
                l.join(", ")
            )));
        }
    };
    let mut done: Vec<Option<Mesh>> = vec![None; ps.len()];
    for i in order {
        let base = match deps[i].first() {
            Some(&d) => done[d].clone(),
            None => None,
        };
        done[i] = Some(run(r, &ps[i], base)?);
    }
    done[end]
        .take()
        .ok_or_else(|| Error::input("the [Mesh] block has no generators"))
}

/// Id of a boundary given by name or number; a new name gets the next free id.
fn boundary_id(m: &Mesh, name: &str) -> i32 {
    m.boundary_id(name)
        .unwrap_or_else(|| modify::next_boundary_id(m))
}

fn run(r: &Reader, p: &InputParameters, base: Option<Mesh>) -> Result<Mesh> {
    let mut m = base.unwrap_or_default();
    let blocks = |m: &Mesh, param: &str| {
        m.resolve_blocks(&p.strs(param))
            .map_err(|e| e.at(p.loc_of(param)))
    };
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
                if ids.len() != m.n_elems() {
                    return Err(p.err("subdomain_ids", "Size must equal the number of elements"));
                }
                m.subdomain = ids.iter().map(|&i| i as i32).collect();
            }
            if let Some(n) = p.get("subdomain_name") {
                m.block_names.insert(0, n.to_string());
            }
            let offset = p.int("boundary_id_offset")? as i32;
            let prefix = p
                .get("boundary_name_prefix")
                .map(|s| format!("{s}_"))
                .unwrap_or_default();
            if offset != 0 || !prefix.is_empty() {
                let move_ids = |k: i32| k + offset;
                m.side_sets = std::mem::take(&mut m.side_sets)
                    .into_iter()
                    .map(|(k, v)| (move_ids(k), v))
                    .collect();
                m.node_sets = std::mem::take(&mut m.node_sets)
                    .into_iter()
                    .map(|(k, v)| (move_ids(k), v))
                    .collect();
                m.boundary_names = std::mem::take(&mut m.boundary_names)
                    .into_iter()
                    .map(|(k, v)| (move_ids(k), format!("{prefix}{v}")))
                    .collect();
            }
        }
        "FileMeshGenerator" => m = read_file(r, p)?,
        "CartesianMeshGenerator" => m = cartesian(p)?,
        "SubdomainBoundingBoxGenerator" => modify::subdomain_box(
            &mut m,
            p.point("bottom_left")?,
            p.point("top_right")?,
            p.int("block_id")? as i32,
            p.get("block_name"),
            p.option("location")? == "INSIDE",
        ),
        "ParsedSubdomainMeshGenerator" => {
            let mut vars = vec!["x".to_string(), "y".into(), "z".into()];
            vars.extend(p.strs("constant_names"));
            let mut args = vec![0.0; 3];
            let exprs = p.strs("constant_expressions");
            if exprs.len() + 3 != vars.len() {
                return Err(p.err(
                    "constant_expressions",
                    "Must have the same size as 'constant_names'",
                ));
            }
            for e in exprs {
                let names: Vec<&str> = vars[3..args.len()].iter().map(String::as_str).collect();
                let e = Expr::parse(&e, &names).map_err(|e| p.err("constant_expressions", e))?;
                args.push(e.eval(&args[3..]));
            }
            let names: Vec<&str> = vars.iter().map(String::as_str).collect();
            let e = Expr::parse(&p.str("combinatorial_geometry")?, &names)
                .map_err(|e| p.err("combinatorial_geometry", e))?;
            let skip = if p.is_set("excluded_subdomains") {
                blocks(&m, "excluded_subdomains")?
            } else {
                vec![]
            };
            let id = p.int("block_id")? as i32;
            for k in 0..m.n_elems() {
                args[..3].copy_from_slice(&m.centroid(k));
                if !skip.contains(&m.subdomain[k]) && e.eval(&args) != 0.0 {
                    m.subdomain[k] = id;
                }
            }
            if let Some(n) = p.get("block_name") {
                m.block_names.insert(id, n.to_string());
            }
        }
        "SideSetsBetweenSubdomainsGenerator" => {
            let (a, b) = (blocks(&m, "primary_block")?, blocks(&m, "paired_block")?);
            let n = single("new_boundary")?;
            let id = boundary_id(&m, &n);
            modify::sides_between(&mut m, &a, &b, id, &n);
        }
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
            let b = blocks(&m, "block")?;
            let n = single("new_boundary")?;
            let id = boundary_id(&m, &n);
            let normal = if p.is_set("normal") {
                Some(p.point("normal")?)
            } else {
                None
            };
            modify::sides_around(&mut m, &b, id, &n, normal);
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
                        return Err(p.err("coord", format_args!("No nodes found at point: {at:?}")));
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
            let (old, new) = (p.strs("old_block"), p.strs("new_block"));
            if old.len() != new.len() {
                return Err(p.err("new_block", "Must be the same length as 'old_block'"));
            }
            let ids = m
                .resolve_blocks(&old)
                .map_err(|e| e.at(p.loc_of("old_block")))?;
            let mut to = std::collections::BTreeMap::new();
            for (&i, n) in ids.iter().zip(&new) {
                let target = n.parse().ok().or_else(|| m.block_id(n)).unwrap_or(i);
                to.insert(i, target);
                let name = m.block_names.remove(&i);
                if n.parse::<i32>().is_err() {
                    m.block_names.insert(target, n.clone());
                } else if let Some(name) = name {
                    m.block_names.entry(target).or_insert(name);
                }
            }
            m.subdomain
                .iter_mut()
                .for_each(|s| *s = *to.get(s).unwrap_or(s));
        }
        "RenameBoundaryGenerator" => {
            let (old, new) = (p.strs("old_boundary"), p.strs("new_boundary"));
            if old.len() != new.len() {
                return Err(p.err("new_boundary", "Must be the same length as 'old_boundary'"));
            }
            let ids = m
                .resolve_boundaries(&old)
                .map_err(|e| e.at(p.loc_of("old_boundary")))?;
            let mut moved = Vec::new();
            for (&i, n) in ids.iter().zip(&new) {
                let target: i32 = n.parse().ok().or_else(|| m.boundary_id(n)).unwrap_or(i);
                let name = m.boundary_names.remove(&i);
                let name = if n.parse::<i32>().is_err() {
                    Some(n.clone())
                } else {
                    name
                };
                moved.push((target, m.side_sets.remove(&i), m.node_sets.remove(&i), name));
            }
            for (target, s, n, name) in moved {
                if let Some(s) = s {
                    m.side_sets.entry(target).or_default().extend(s);
                }
                if let Some(n) = n {
                    let set = m.node_sets.entry(target).or_default();
                    set.extend(n);
                    set.sort_unstable();
                    set.dedup();
                }
                if let Some(n) = name {
                    m.boundary_names.insert(target, n);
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
                ticks[k].push(start + l * q as f64 / n as f64);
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

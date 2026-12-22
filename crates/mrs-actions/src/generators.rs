// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Mesh generators that join, cut and separate meshes, choose sides or nodes, and make curves
//! and discs.

use crate::Reader;
use crate::mesh::{boundary_id, input};
use mrs_core::{Error, Result};
use mrs_expr::Expr;
use mrs_mesh::{self as modify, Annulus, Break, ElemType, Mesh, Point, SideFilter};
use mrs_params::{InputParameters, Ty};

/// Parameters of every generator, except its inputs.
pub(crate) fn source() -> InputParameters {
    InputParameters::new()
        .ignored(&["show_info", "save_with_name"])
        .unported(&["output", "nemesis"])
}

/// Parameters of generators with an expression.
pub(crate) fn parsing(p: InputParameters) -> InputParameters {
    p.opt(
        "constant_names",
        Ty::Strs,
        "Vector of constants used in the parsed function",
    )
    .opt(
        "constant_expressions",
        Ty::Strs,
        "Vector of values for the constants in constant_names (can be an FParser expression)",
    )
    .ignored(&[
        "enable_jit",
        "enable_ad_cache",
        "enable_auto_optimize",
        "disable_fpoptimizer",
    ])
    .only(&[("epsilon", "0"), ("evalerror_behavior", "nan")])
}

/// Parameters of MOOSE's `SideSetsGeneratorBase` that every class has.
pub(crate) fn choosing(p: InputParameters) -> InputParameters {
    p.def(
        "replace",
        Ty::Bool,
        false,
        "If true, replace the old sidesets. If false, the current sidesets (if any) will be preserved.",
    )
}
pub(crate) fn by_normal(p: InputParameters) -> InputParameters {
    p.def("normal", Ty::Point, "0 0 0", "If supplied, only faces with normal equal to this, up to normal_tol, will be added to the sidesets specified")
        .def("normal_tol", Ty::Real, 0.1, "If normal is supplied then faces are only added if face_normal.normal_hat >= 1 - normal_tol, where normal_hat = normal/|normal|")
        .range("normal_tol", "normal_tol>=0 & normal_tol<=2")
}
pub(crate) fn external(p: InputParameters) -> InputParameters {
    p.def(
        "include_only_external_sides",
        Ty::Bool,
        false,
        "Whether to only include external sides when considering sides to add to the sideset",
    )
}
pub(crate) fn on_boundaries(p: InputParameters) -> InputParameters {
    p.opt(
        "included_boundaries",
        Ty::Strs,
        "A set of boundary names or ids whose sides will be included in the new sidesets",
    )
    .opt(
        "excluded_boundaries",
        Ty::Strs,
        "A set of boundary names or ids whose sides will be excluded from the new sidesets",
    )
}
pub(crate) fn on_blocks(p: InputParameters) -> InputParameters {
    p.opt("included_subdomains", Ty::Strs, "A set of subdomain names or ids whose sides will be included in the new sidesets")
        .opt("included_neighbors", Ty::Strs, "A set of neighboring subdomain names or ids. A face is only added if the subdomain id of the neighbor is in this set")
}
fn fixed(p: InputParameters) -> InputParameters {
    p.def("fixed_normal", Ty::Bool, false, "This Boolean determines whether we fix our normal or allow it to vary to \"paint\" around curves")
}
fn new_boundary(p: InputParameters) -> InputParameters {
    let doc = "The list of boundary names to create on the supplied subdomain";
    p.req("new_boundary", Ty::Strs, doc)
}

pub(crate) const CLASSES: [&str; 18] = [
    "SubdomainIDGenerator",
    "BlockDeletionGenerator",
    "BoundaryDeletionGenerator",
    "MeshCollectionGenerator",
    "CombinerGenerator",
    "ParsedCurveGenerator",
    "PolyLineMeshGenerator",
    "ParsedGenerateSideset",
    "ParsedGenerateNodeset",
    "SideSetsFromBoundingBoxGenerator",
    "SideSetsFromNormalsGenerator",
    "SideSetsFromPointsGenerator",
    "AnnularMeshGenerator",
    "SphereMeshGenerator",
    "SmoothMeshGenerator",
    "TransformGenerator",
    "SubdomainPerElementGenerator",
    "BreakMeshByBlockGenerator",
];

pub(crate) fn schema(class: &str) -> Option<InputParameters> {
    Some(match class {
        "SubdomainIDGenerator" => {
            input().req("subdomain_id", Ty::Int, "New subdomain ID of all elements")
        }
        "BlockDeletionGenerator" => input()
            .opt("block", Ty::Strs, "The list of blocks to be processed (deleted or kept)")
            .opt("block_id", Ty::Int, "The block to be deleted.")
            .def("operation", Ty::Enum("remove keep"), "remove", "Whether to remove or keep the listed blocks")
            .opt("new_boundary", Ty::Str, "optional boundary name to assign to the cut surface")
            .def("delete_exteriors", Ty::Bool, true, "Whether to delete lower-d elements whose interior parents are deleted"),
        "BoundaryDeletionGenerator" => input()
            .req("boundary_names", Ty::Strs, "The boundaries to be deleted / kept")
            .def("operation", Ty::Enum("keep remove"), "remove", "Whether to remove or keep the listed boundaries"),
        "MeshCollectionGenerator" => source().req("inputs", Ty::Strs, "The input MeshGenerators."),
        "CombinerGenerator" => source()
            .req("inputs", Ty::Strs, "The input MeshGenerators.  This can either be N generators or 1 generator.  If only 1 is given then 'positions' must also be given.")
            .opt("positions", Ty::Reals, "The (optional) position of each given mesh.")
            .opt("positions_file", Ty::Strs, "Alternative way to provide the position of each given mesh.")
            .def("avoid_merging_subdomains", Ty::Bool, false, "Whether to prevent merging subdomains by offsetting ids.")
            .def("avoid_merging_boundaries", Ty::Bool, false, "Whether to prevent merging sidesets by offsetting ids."),
        "ParsedCurveGenerator" => parsing(source())
            .req("x_formula", Ty::Str, "Function expression of x(t)")
            .req("y_formula", Ty::Str, "Function expression of y(t)")
            .def("z_formula", Ty::Str, "0", "Function expression of z(t)")
            .req("nums_segments", Ty::Ints, "Numbers of segments (EDGE elements) of each section of the curve to be generated.")
            .range("nums_segments", "nums_segments>=1")
            .req("section_bounding_t_values", Ty::Reals, "The 't' values that bound the sections of the curve. Start and end points must be included.")
            .def("is_closed_loop", Ty::Bool, false, "Whether the curve is closed or not.")
            .def("point_overlapping_tolerance", Ty::Real, 1e-6, "The point-to-point distance tolerance that is used to determine whether the two points are overlapped.")
            .range("point_overlapping_tolerance", "point_overlapping_tolerance>0.0")
            .opt("forced_closing_num_segments", Ty::Uint, "Number of segments (EDGE elements) of the curve section that is generated to forcefully close the loop.")
            .range("forced_closing_num_segments", "forced_closing_num_segments>1")
            .def("oversample_factor", Ty::Real, 10.0, "Oversample factor to help make node distance nearly uniform.")
            .range("oversample_factor", "oversample_factor>2.0")
            .def("max_oversample_number_factor", Ty::Uint, 1000, "The maximum number of oversampling points is the product of this factor and the number of nodes on the curve.")
            .range("max_oversample_number_factor", "max_oversample_number_factor>100")
            .opt("edge_nodesets", Ty::Strs, "Nodesets on both edges of the parsed curves")
            .def("edge_element_type", Ty::Enum("EDGE2 EDGE3 EDGE4"), "EDGE2", "Type of the EDGE elements to be generated."),
        "PolyLineMeshGenerator" => source()
            .opt("points", Ty::Reals, "The points defining the polyline, in order")
            .def("loop", Ty::Bool, false, "Whether edges should form a closed loop")
            .def("start_boundary", Ty::Str, "start", "Boundary to assign to (non-looped) polyline start")
            .def("end_boundary", Ty::Str, "end", "Boundary to assign to (non-looped) polyline end")
            .def("nums_edges_between_points", Ty::Ints, "1", "How many Edge elements to build between each point pair.")
            .def("num_edges_between_points", Ty::Uint, 1, "How many Edge elements to build between each point pair"),
        "ParsedGenerateSideset" => {
            let p = by_normal(external(on_blocks(on_boundaries(choosing(parsing(input()))))));
            p.req("combinatorial_geometry", Ty::Str, "Function expression encoding a combinatorial geometry")
                .req("new_sideset_name", Ty::Str, "The name of the new sideset")
                // MOOSE declares it for all side set generators; this one does not follow sides
                .ignored(&["fixed_normal"])
        }
        "ParsedGenerateNodeset" => parsing(input())
            .req("expression", Ty::Str, "Function expression describing the geometric constraints that the node must meet to be included in the nodeset")
            .req("new_nodeset_name", Ty::Str, "The name of the new nodeset")
            .def("replace", Ty::Bool, false, "If true, replace the old nodesets. If false, the current nodesets (if any) will be preserved.")
            .opt("included_nodesets", Ty::Strs, "A set of nodeset names or ids whose nodes will be included in the new nodesets")
            .opt("excluded_nodesets", Ty::Strs, "A set of nodeset names or ids whose nodes will be excluded from the new nodesets")
            .opt("included_subdomains", Ty::Strs, "A set of subdomain names or ids whose nodes will be included in the new nodesets")
            .opt("excluded_subdomains", Ty::Strs, "A set of subdomain names or ids whose nodes will not be included in the new nodesets")
            .def("include_only_external_nodes", Ty::Bool, false, "Whether to only include external nodes when considering nodes to add to the nodeset")
            .ignored(&["allow_distributed_meshes"]),
        "SideSetsFromBoundingBoxGenerator" => {
            let p = by_normal(external(on_blocks(on_boundaries(choosing(input())))));
            p.req("bottom_left", Ty::Point, "The bottom left point (in x,y,z with spaces in-between).")
                .req("top_right", Ty::Point, "The bottom left point (in x,y,z with spaces in-between).")
                .req("boundary_new", Ty::Str, "Boundary on specified block within the bounding box to assign")
                .def("boundary_id_overlap", Ty::Bool, false, "Set to true if boundaries need to overlap on sideset to be detected.")
                .def("location", Ty::Enum("INSIDE OUTSIDE"), "INSIDE", "Control of where the subdomain id is to be set")
        }
        "SideSetsFromNormalsGenerator" => {
            fixed(new_boundary(on_blocks(on_boundaries(choosing(input())))))
                .req("normals", Ty::Reals, "A list of normals for which to start painting sidesets")
                .def("normal_tol", Ty::Real, 1e-5, "Tolerance on the normal of the faces")
                .range("normal_tol", "normal_tol>=0 & normal_tol<=2")
        }
        "SideSetsFromPointsGenerator" => {
            fixed(new_boundary(on_blocks(on_boundaries(choosing(input())))))
                .req("points", Ty::Reals, "A list of points from which to start painting sidesets")
        }
        "AnnularMeshGenerator" => source()
            .plus(ring())
            .opt("radial_positions", Ty::Reals, "Directly prescribed positions of intermediate radial nodes")
            .def("equal_area", Ty::Bool, false, "Whether to select the radial discretization to achieve equal areas of each ring")
            .range("growth_r", "growth_r!=0.0")
            .opt("boundary_name_prefix", Ty::Str, "If provided, prefix the built in boundary names with this string")
            .def("boundary_id_offset", Ty::Int, 0, "This offset is added to the generated boundary IDs"),
        "SphereMeshGenerator" => source()
            .req("radius", Ty::Real, "Sphere (ball) radius")
            .range("radius", "radius>0.0")
            .req("nr", Ty::Uint, "Number of refinements")
            .range("nr", "nr>=0")
            .opt("elem_type", Ty::Enum(crate::mesh::ELEMS), "The type of element to generate")
            .def("n_smooth", Ty::Uint, 0, "Number of smoothing operations"),
        "SmoothMeshGenerator" => input()
            .def("algorithm", Ty::Enum("variational laplace"), "variational", "The smoothing algorithm to use.")
            .def("iterations", Ty::Uint, 1, "Laplace algorithm only: the number of smoothing iterations to do.")
            .def("dilation_weight", Ty::Real, 0.5, "Variational algorithm only: the weight of the dilation metric. The distortion metric is given weight 1 - dilation_weight.")
            .range("dilation_weight", "dilation_weight>=0.0 & dilation_weight<=1.0")
            .def("preserve_subdomain_boundaries", Ty::Bool, true, "Variational algorithm only: whether the input mesh's subdomain boundaries should be preserved during the smoothing process.")
            .def("relative_residual_tolerance", Ty::Real, 1e-12, "Variational algorithm only: solver relative residual tolerance.")
            .def("absolute_residual_tolerance", Ty::Real, 1e-12, "Variational algorithm only: solver absolute residual tolerance.")
            .def("verbosity", Ty::Uint, 1, "Variational algorithm only: verbosity level between 0 and 100.")
            .range("verbosity", "0<=verbosity & verbosity<=100"),
        "TransformGenerator" => input()
            .req("transform", Ty::Enum("TRANSLATE=1 TRANSLATE_CENTER_ORIGIN=2 TRANSLATE_MIN_ORIGIN=3 ROTATE=4 SCALE=5 ROTATE_WITH_MATRIX=6 ROTATE_EXT=7"), "The type of transformation to perform")
            .opt("vector_value", Ty::Point, "The value to use for the transformation.")
            .opt("rotation_matrix", Ty::Reals, "Precomputed extrinsic rotation matrix to be applied to mesh (ROTATE_WITH_MATRIX option)."),
        "SubdomainPerElementGenerator" => input()
            .req("subdomain_ids", Ty::Ints, "New subdomain IDs of all elements")
            .opt("element_ids", Ty::Ints, "New element IDs of all elements"),
        "BreakMeshByBlockGenerator" => input()
            .opt("surrounding_blocks", Ty::Strs, "The list of subdomain names surrounding which interfaces will be generated.")
            .opt("block_pairs", Ty::Str, "The list of subdomain pairs between which interfaces will be generated.")
            .opt("split_interface", Ty::Bool, "Obsolete; only true is allowed")
            .opt("add_interface_on_two_sides", Ty::Bool, "Obsolete; only true is allowed")
            .opt("split_transition_interface", Ty::Bool, "Obsolete; only true is allowed"),
        _ => return None,
    })
}

/// What `AnnularMesh` and `AnnularMeshGenerator` have in common.
pub(crate) fn ring() -> InputParameters {
    InputParameters::new()
        .def(
            "nr",
            Ty::Uint,
            1,
            "Number of elements in the radial direction",
        )
        .range("nr", "nr>0")
        .req(
            "nt",
            Ty::Uint,
            "Number of elements in the angular direction",
        )
        .range("nt", "nt>0")
        .req(
            "rmin",
            Ty::Real,
            "Inner radius.  If rmin=0 then a disc mesh (with no central hole) will be created.",
        )
        .range("rmin", "rmin>=0.0")
        .req("rmax", Ty::Real, "Outer radius")
        .def(
            "tmin",
            Ty::Real,
            0.0,
            "Minimum angle, measured in radians anticlockwise from x axis",
        )
        .def(
            "tmax",
            Ty::Real,
            std::f64::consts::TAU,
            "Maximum angle, measured in radians anticlockwise from x axis.",
        )
        .def(
            "dmin",
            Ty::Real,
            0.0,
            "Minimum degree, measured in degrees anticlockwise from x axis",
        )
        .def(
            "dmax",
            Ty::Real,
            360.0,
            "Maximum angle, measured in degrees anticlockwise from x axis.",
        )
        .def(
            "growth_r",
            Ty::Real,
            1.0,
            "The ratio of radial sizes of successive rings of elements",
        )
        .def(
            "quad_subdomain_id",
            Ty::Int,
            0,
            "The subdomain ID given to the QUAD4 elements",
        )
        .def(
            "tri_subdomain_id",
            Ty::Int,
            1,
            "The subdomain ID given to the TRI3 elements",
        )
}

/// An expression with the constants of the input; the slice holds the variables, then the
/// constants.
pub(crate) fn parsed(
    p: &InputParameters,
    param: &str,
    vars: &[&str],
) -> Result<impl Fn(&[f64]) -> f64 + use<>> {
    let mut names: Vec<String> = vars.iter().map(|v| v.to_string()).collect();
    names.extend(p.strs("constant_names"));
    let exprs = p.strs("constant_expressions");
    if exprs.len() + vars.len() != names.len() {
        return Err(p.err(
            "constant_expressions",
            "Must have the same size as 'constant_names'",
        ));
    }
    let mut constants = Vec::new();
    for e in exprs {
        let known = &names[vars.len()..vars.len() + constants.len()];
        let known: Vec<&str> = known.iter().map(String::as_str).collect();
        let e = Expr::parse(&e, &known).map_err(|e| p.err("constant_expressions", e))?;
        constants.push(e.eval(&constants[..]));
    }
    let names: Vec<&str> = names.iter().map(String::as_str).collect();
    let text = p.str(param)?;
    let e = Expr::parse(&text, &names)
        .map_err(|e| p.err(param, format_args!("Invalid function\n{text}\nError:\n{e}")))?;
    Ok(move |x: &[f64]| {
        let mut all = x.to_vec();
        all.extend(&constants);
        e.eval(&all)
    })
}

/// Points of a list of coordinates.
pub(crate) fn points(p: &InputParameters, param: &str) -> Result<Vec<Point>> {
    let v = p.reals(param)?;
    if v.len() % 3 != 0 {
        let text =
            format_args!("Number of vector entries is not divisible by 3, needed for {param}");
        return Err(p.err(param, text));
    }
    Ok(v.chunks(3).map(|c| [c[0], c[1], c[2]]).collect())
}

pub(crate) fn blocks(p: &InputParameters, m: &Mesh, param: &str) -> Result<Option<Vec<i32>>> {
    if !p.declares(param) || !p.is_set(param) {
        return Ok(None);
    }
    let known = m.blocks();
    let mut ids = Vec::new();
    for n in p.strs(param) {
        match m.block_id(&n).filter(|b| known.contains(b)) {
            Some(b) => ids.push(b),
            None => {
                let text = format_args!("The block '{n}' was not found in the mesh");
                return Err(p.err(param, text));
            }
        }
    }
    Ok(Some(ids))
}

/// Ids of existing boundaries, of which `new` may be none.
fn existing(
    p: &InputParameters,
    m: &Mesh,
    param: &str,
    what: &str,
    new: &[String],
) -> Result<Option<Vec<i32>>> {
    if !p.declares(param) || !p.is_set(param) {
        return Ok(None);
    }
    let names = p.strs(param);
    if let Some(n) = names.iter().find(|n| new.contains(n)) {
        let (word, verb) = if param.starts_with("incl") {
            ("included", "be included")
        } else {
            ("excluded", "be excluded")
        };
        let text = format_args!(
            "A {what} cannot be both the new {what} and {verb} in the list of {word} {what}s ('{n}')"
        );
        let text = text.to_string().replace("boundarys", "boundaries");
        return Err(p.err(
            if what == "boundary" {
                "new_boundary"
            } else {
                "new_nodeset"
            },
            text,
        ));
    }
    let present = |b: &i32| m.side_sets.contains_key(b) || m.node_sets.contains_key(b);
    let mut ids = Vec::new();
    for n in names {
        match m.boundary_id(&n).filter(present) {
            Some(b) => ids.push(b),
            None => {
                let text = format_args!("The {what} '{n}' was not found within the mesh");
                return Err(p.err(param, text));
            }
        }
    }
    Ok(Some(ids))
}

/// The conditions on sides that a generator declares; `own` and `other` name its parameters for
/// the blocks of an element and of its neighbour.
pub(crate) fn filter(
    p: &InputParameters,
    m: &Mesh,
    (own, other): (&str, &str),
    new: &[String],
) -> Result<SideFilter> {
    let flag = |n: &str| -> Result<bool> { Ok(p.declares(n) && p.bool(n)?) };
    let f = SideFilter {
        boundaries: existing(p, m, "included_boundaries", "boundary", new)?,
        not_boundaries: existing(p, m, "excluded_boundaries", "boundary", new)?,
        blocks: blocks(p, m, own)?,
        neighbors: blocks(p, m, other)?,
        only_external: flag("include_only_external_sides")?,
        normal: match p.declares("normal") && p.is_set("normal") {
            true => Some((unit(p.point("normal")?), p.real("normal_tol")?)),
            false => None,
        },
    };
    if f.only_external && f.neighbors.is_some() {
        return Err(p.err(
            "include_only_external_sides",
            "External sides dont have neighbors",
        ));
    }
    if let (Some(a), Some(b)) = (&f.boundaries, &f.not_boundaries)
        && a.iter().any(|x| b.contains(x))
    {
        return Err(p.err(
            "excluded_boundaries",
            "'included_boundaries' and 'excluded_boundaries' lists should not overlap",
        ));
    }
    Ok(f)
}

fn unit(n: Point) -> Point {
    let l = n.iter().map(|x| x * x).sum::<f64>().sqrt();
    n.map(|x| x / l)
}

/// Puts sides into the named boundaries, which are created where they do not exist.
pub(crate) fn assign(
    p: &InputParameters,
    m: &mut Mesh,
    sides: Vec<(u32, u8)>,
    names: &[String],
) -> Result<()> {
    if p.declares("replace") && p.bool("replace")? {
        let gone: std::collections::BTreeSet<_> = sides.iter().copied().collect();
        for set in m.side_sets.values_mut() {
            set.retain(|s| !gone.contains(s));
        }
    }
    for n in names {
        let id = boundary_id(m, n);
        modify::add_sides(m, sides.clone(), id, n);
    }
    Ok(())
}

pub(crate) fn run(r: &Reader, p: &InputParameters, inputs: Vec<Mesh>) -> Result<Mesh> {
    let mut all = inputs.into_iter();
    let mut m = all.next().unwrap_or_default();
    match p.class.as_str() {
        "SubdomainIDGenerator" => {
            let id = p.int("subdomain_id")? as i32;
            m.subdomain.fill(id);
        }
        "BlockDeletionGenerator" => {
            let ids = match (p.is_set("block"), p.is_set("block_id")) {
                (false, false) => {
                    return Err(p.obj_err(
                        "Must provide the blocks to be processed in the 'block' parameter",
                    ));
                }
                (true, true) => {
                    return Err(p.err(
                        "block_id",
                        "Cannot use with the parameter 'block'. Please use just 'block'.",
                    ));
                }
                (b, _) => {
                    let param = if b { "block" } else { "block_id" };
                    let known = m.blocks();
                    let mut ids = Vec::new();
                    for n in p.strs(param) {
                        ids.push(m.block_id(&n).filter(|b| known.contains(b)).ok_or_else(
                            || {
                                p.err(
                                    param,
                                    format_args!("The block '{n}' was not found within the mesh"),
                                )
                            },
                        )?);
                    }
                    ids
                }
            };
            let remove = p.option("operation")? == "REMOVE";
            let mut gone: Vec<bool> = (m.subdomain.iter())
                .map(|b| ids.contains(b) == remove)
                .collect();
            if p.bool("delete_exteriors")? {
                for (&e, &of) in &m.parents {
                    gone[e as usize] |= gone[of as usize];
                }
            }
            if gone.iter().all(|&g| g) {
                return Err(p.obj_err("no elements are left"));
            }
            let name = p.get("new_boundary").map(str::to_string);
            let cut = name.as_deref().map(|n| (boundary_id(&m, n), n));
            m = modify::delete_elements(&m, &gone, cut);
        }
        "BoundaryDeletionGenerator" => {
            let mut ids = Vec::new();
            for n in p.strs("boundary_names") {
                ids.push(m.boundary_id(&n).ok_or_else(|| {
                    let text = format_args!("The boundary '{n}' was not found in the mesh");
                    p.err("boundary_names", text)
                })?);
            }
            let keep = p.option("operation")? == "KEEP";
            m.side_sets.retain(|i, _| ids.contains(i) == keep);
            m.node_sets.retain(|i, _| ids.contains(i) == keep);
            m.boundary_names.retain(|i, _| ids.contains(i) == keep);
        }
        "MeshCollectionGenerator" => {
            for other in all {
                for (id, name) in &other.boundary_names {
                    let old = m.boundary_names.get(id).filter(|n| !n.is_empty());
                    if let Some(old) = old.filter(|n| *n != name) {
                        return Err(p.obj_err(format_args!("A sideset with id {id} exists but has different names in the merged meshes ('{old}' vs.'{name}').")));
                    }
                }
                modify::append(&mut m, &other, 0, 0);
            }
        }
        "CombinerGenerator" => m = combine(r, p, m, all.collect())?,
        "ParsedCurveGenerator" => m = curve(p)?,
        "PolyLineMeshGenerator" => m = polyline(p)?,
        "ParsedGenerateSideset" => {
            let name = [p.str("new_sideset_name")?];
            let f = filter(p, &m, ("included_subdomains", "included_neighbors"), &name)?;
            let inside = parsed(p, "combinatorial_geometry", &["x", "y", "z"])?;
            let mut sides = f.sides(&m, &m.neighbors());
            sides.retain(|&(e, s)| inside(&m.side_centroid(e as usize, s as usize)) != 0.0);
            assign(p, &mut m, sides, &name)?;
        }
        "ParsedGenerateNodeset" => nodeset(p, &mut m)?,
        "SideSetsFromBoundingBoxGenerator" => boxed_sides(p, &mut m)?,
        "SideSetsFromNormalsGenerator" => {
            let names = p.strs("new_boundary");
            let normals = points(p, "normals")?;
            if normals.len() != names.len() {
                return Err(p.obj_err("normal list and boundary list are not the same length"));
            }
            if normals
                .iter()
                .any(|n| n.iter().map(|x| x * x).sum::<f64>().sqrt() < 1e-5)
            {
                return Err(p.obj_err("Normal is zero"));
            }
            let normals: Vec<Point> = normals.into_iter().map(unit).collect();
            let mut f = filter(p, &m, ("included_subdomains", "included_neighbors"), &names)?;
            // always, as in MOOSE
            f.only_external = true;
            if f.neighbors.is_some() {
                return Err(p.err("included_neighbors", "External sides dont have neighbors"));
            }
            let tol = p.real("normal_tol")?;
            let nb = m.neighbors();
            let mut seen = vec![Default::default(); names.len()];
            let mut sides = vec![Vec::new(); names.len()];
            for (e, others) in nb.iter().enumerate() {
                for s in (0..others.len()).filter(|&s| others[s].is_none()) {
                    let n = modify::outward_normal(&m, e, s);
                    for (i, want) in normals.iter().enumerate() {
                        if 1.0 - (0..3).map(|k| n[k] * want[k]).sum::<f64>() <= tol {
                            let start = (*want, tol);
                            let fixed = p.bool("fixed_normal")?;
                            sides[i].extend(f.flood(&m, &nb, e as u32, start, fixed, &mut seen[i]));
                        }
                    }
                }
            }
            for (n, sides) in names.into_iter().zip(sides) {
                assign(p, &mut m, sides, &[n])?;
            }
        }
        "SideSetsFromPointsGenerator" => {
            let names = p.strs("new_boundary");
            let at = points(p, "points")?;
            if at.len() != names.len() {
                return Err(p.obj_err("point list and boundary list are not the same length"));
            }
            let mut f = filter(p, &m, ("included_subdomains", "included_neighbors"), &names)?;
            // always, as in MOOSE
            f.only_external = true;
            if f.neighbors.is_some() {
                return Err(p.err("included_neighbors", "External sides dont have neighbors"));
            }
            let nb = m.neighbors();
            for (n, x) in names.into_iter().zip(at) {
                let mut start: Option<(u32, Point)> = None;
                for (e, others) in nb.iter().enumerate() {
                    for s in (0..others.len()).filter(|&s| others[s].is_none()) {
                        if !m.side_contains(e, s, x) {
                            continue;
                        }
                        let normal = modify::outward_normal(&m, e, s);
                        if let Some((f, old)) = start {
                            let along: f64 = (0..3).map(|k| old[k] * normal[k]).sum();
                            if 1.0 - along > 0.1 || !nb[e].contains(&Some(f)) {
                                return Err(p.obj_err(format_args!("Two ambiguous potential sideset sources found for boundary `{n}' at {x:?}: elements {f} and {e}")));
                            }
                        }
                        start = Some((e as u32, normal));
                    }
                }
                if let Some((e, normal)) = start {
                    let fixed = p.bool("fixed_normal")?;
                    let sides = f.flood(&m, &nb, e, (normal, 0.1), fixed, &mut Default::default());
                    assign(p, &mut m, sides, &[n])?;
                }
            }
        }
        "AnnularMeshGenerator" => m = annulus(p)?,
        "SphereMeshGenerator" => m = sphere(p)?,
        "SmoothMeshGenerator" => {
            let laplace = p.option("algorithm")? == "LAPLACE";
            let (now, other) = match laplace {
                true => ("laplace", "variational"),
                false => ("variational", "laplace"),
            };
            let foreign: &[&str] = match laplace {
                true => &[
                    "dilation_weight",
                    "preserve_subdomain_boundaries",
                    "relative_residual_tolerance",
                    "absolute_residual_tolerance",
                    "verbosity",
                ],
                false => &["iterations"],
            };
            let set = foreign.iter().find(|n| p.is_set(n));
            if let Some(n) = set.filter(|_| p.is_set("algorithm")) {
                return Err(p.obj_err(format_args!(" param '{n}' applies to algorithm='{other}' only and has no effect on the currently selected algorithm='{now}'.")));
            }
            if !laplace {
                let text = format!("'{}/algorithm = variational' is not ported yet", p.path);
                return Err(Error::not_ported(text).at(p.loc_of("algorithm")));
            }
            modify::smooth(&mut m, p.uint("iterations")?);
        }
        "TransformGenerator" => transform(p, &mut m)?,
        "SubdomainPerElementGenerator" => {
            let ids = p.ints("subdomain_ids")?;
            let elems = if p.is_set("element_ids") {
                p.ints("element_ids")?
            } else {
                (0..m.n_elems() as i64).collect()
            };
            if elems.iter().any(|&e| e < 0 || e as usize >= m.n_elems()) {
                return Err(p.obj_err("invalid element ID is in element_ids"));
            }
            if ids.len() != elems.len() {
                return Err(p.obj_err(
                    "Size of subdomain_ids is not consistent with the number of elements",
                ));
            }
            let mut of = std::collections::BTreeMap::new();
            for (&e, &id) in elems.iter().zip(&ids) {
                let t = m.types[e as usize];
                if *of.entry(id).or_insert(t) != t {
                    return Err(p.obj_err(
                        "trying to assign elements with different types with the same subdomain ID",
                    ));
                }
                m.subdomain[e as usize] = id as i32;
            }
        }
        "BreakMeshByBlockGenerator" => {
            for n in [
                "split_interface",
                "add_interface_on_two_sides",
                "split_transition_interface",
            ] {
                if p.is_set(n) && !p.bool(n)? {
                    return Err(p.err(n, format_args!("Setting {n}=false is no longer supported. Interfaces must be created on both sides with separate block-pair boundary names and IDs")));
                }
            }
            let at = match (p.get("block_pairs"), blocks(p, &m, "surrounding_blocks")?) {
                (Some(_), Some(_)) => {
                    return Err(p.obj_err("BreakMeshByBlockGenerator: 'surrounding_blocks' and 'block_pairs' can not be used at the same time."));
                }
                (None, Some(b)) => Break::Around(b),
                (None, None) => Break::Everywhere,
                (Some(text), None) => {
                    let known = m.blocks();
                    let mut pairs = Vec::new();
                    for row in text.split(';').filter(|r| !r.trim().is_empty()) {
                        let mut ids = Vec::new();
                        for n in row.split_whitespace() {
                            ids.push(m.block_id(n).filter(|b| known.contains(b)).ok_or_else(
                                || {
                                    p.err(
                                        "block_pairs",
                                        format_args!("The block '{n}' was not found in the mesh"),
                                    )
                                },
                            )?);
                        }
                        let [a, b] = ids[..] else {
                            return Err(p.err(
                                "block_pairs",
                                "Each row of 'block_pairs' must have a size of two (block names).",
                            ));
                        };
                        pairs.push((a.min(b), a.max(b)));
                    }
                    Break::Between(pairs)
                }
            };
            modify::break_by_block(&mut m, &at);
        }
        c => {
            return Err(
                Error::input(format!("'{c}' is a mesh type, not a mesh generator")).at(&p.loc),
            );
        }
    }
    Ok(m)
}

fn combine(r: &Reader, p: &InputParameters, first: Mesh, others: Vec<Mesh>) -> Result<Mesh> {
    let single = others.is_empty();
    let mut at = points(p, "positions")?;
    let mut param = "positions";
    match (p.is_set("positions"), p.is_set("positions_file")) {
        (true, true) => {
            return Err(p.obj_err(format_args!("Both 'positions' and 'positions_file' cannot be specified simultaneously in CombinerGenerator {}", p.name)));
        }
        (false, false) if single => {
            return Err(p.err("positions", "If only one input mesh is given, then 'positions' or 'positions_file' must also be supplied"));
        }
        (_, true) => {
            param = "positions_file";
            for f in p.strs(param) {
                let text = std::fs::read_to_string(r.dir.join(&f))
                    .map_err(|e| p.err(param, format_args!("cannot read '{f}': {e}")))?;
                for line in text.lines().filter(|l| !l.trim().is_empty()) {
                    let v: Option<Vec<f64>> = line
                        .split(|c: char| c == ',' || c.is_whitespace())
                        .filter(|w| !w.is_empty())
                        .map(|w| w.parse().ok())
                        .collect();
                    let Some([x, y, z]) = v.as_deref() else {
                        return Err(p.err(
                            param,
                            format_args!("'{f}' does not hold three numbers per line"),
                        ));
                    };
                    at.push([*x, *y, *z]);
                }
            }
        }
        _ => {}
    }
    if single && at.is_empty() {
        return Err(p.err(
            param,
            format_args!("If only one input mesh is given, then '{param}' cannot be empty."),
        ));
    }
    if !single && !at.is_empty() && at.len() != others.len() + 1 {
        return Err(p.err(param, "If more than one input mesh is provided then the number of positions provided must exactly match the number of input meshes."));
    }
    let shifted = |m: &Mesh, i: usize| {
        let mut m = m.clone();
        if let Some(d) = at.get(i) {
            for x in &mut m.nodes {
                (0..3).for_each(|k| x[k] += d[k]);
            }
        }
        m
    };
    let mut out = shifted(&first, 0);
    let count = if single { at.len() } else { others.len() + 1 };
    for i in 1..count {
        let other = shifted(if single { &first } else { &others[i - 1] }, i);
        let ids = |m: &Mesh| -> Vec<i32> {
            let mut v: Vec<i32> = m
                .side_sets
                .keys()
                .chain(m.node_sets.keys())
                .copied()
                .collect();
            v.sort_unstable();
            v
        };
        let gap = |a: Vec<i32>, b: Vec<i32>| {
            1 + a.last().copied().unwrap_or(0) - b.first().copied().unwrap_or(0)
        };
        let blocks = match p.bool("avoid_merging_subdomains")? {
            true => gap(out.blocks(), other.blocks()),
            false => 0,
        };
        let sets = match p.bool("avoid_merging_boundaries")? {
            true => gap(ids(&out), ids(&other)),
            false => 0,
        };
        modify::append(&mut out, &other, blocks, sets);
    }
    Ok(out)
}

fn polyline(p: &InputParameters) -> Result<Mesh> {
    let at = points(p, "points")?;
    let closed = p.bool("loop")?;
    if at.len() < 2 {
        return Err(p.err(
            "points",
            "At least 2 points are needed to define a polyline",
        ));
    }
    if closed && at.len() < 3 {
        return Err(p.err("points", "At least 3 points are needed to define a polygon"));
    }
    let count = if p.is_set("num_edges_between_points") {
        vec![p.int("num_edges_between_points")?]
    } else {
        p.ints("nums_edges_between_points")?
    };
    let segments = at.len() - usize::from(!closed);
    if count.len() != 1 && count.len() != segments {
        return Err(p.err(
            "nums_edges_between_points",
            "This size of this vector input parameter must be 1 or match the number of segments",
        ));
    }
    if count.iter().any(|n| !(1..=10_000_000).contains(n)) {
        return Err(p.err(
            "nums_edges_between_points",
            "the numbers of edges must be positive",
        ));
    }
    let mut nodes = Vec::new();
    for i in 0..segments {
        let (a, b) = (at[i], at[(i + 1) % at.len()]);
        let n = count[if count.len() == 1 { 0 } else { i }];
        let step: Point = std::array::from_fn(|k| (b[k] - a[k]) / n as f64);
        let mut x = a;
        nodes.push(x);
        for _ in 1..n {
            (0..3).for_each(|k| x[k] += step[k]);
            nodes.push(x);
        }
    }
    if !closed {
        nodes.extend(at.last());
    }
    let mut m = modify::line(&nodes, 1, closed, 0);
    if !closed {
        let last = m.n_elems() as u32 - 1;
        for (param, side) in [("start_boundary", (0, 0)), ("end_boundary", (last, 1))] {
            let name = p.str(param)?;
            let id = boundary_id(&m, &name);
            modify::add_sides(&mut m, vec![side], id, &name);
        }
    }
    Ok(m)
}

/// A curve given by formulas, divided into elements of nearly the same length.
fn curve(p: &InputParameters) -> Result<Mesh> {
    let order = match p.option("edge_element_type")?.as_str() {
        "EDGE2" => 1,
        "EDGE3" => 2,
        _ => {
            return Err(Error::not_ported("EDGE4 elements are not ported yet")
                .at(p.loc_of("edge_element_type")));
        }
    };
    let bounds = p.reals("section_bounding_t_values")?;
    let param = "section_bounding_t_values";
    if bounds.windows(2).any(|w| w[0] == w[1]) {
        return Err(p.err(param, "elements must be unique."));
    }
    if !bounds.is_sorted() && !bounds.iter().rev().is_sorted() {
        return Err(p.err(param, "elements must change monotonically."));
    }
    let counts = p.ints("nums_segments")?;
    if counts.len() + 1 != bounds.len() {
        return Err(p.err(
            "nums_segments",
            "The size of this parameter must be one less than size of section_bounding_t_values.",
        ));
    }
    let closed = p.bool("is_closed_loop")?;
    let forced = match p.is_set("forced_closing_num_segments") {
        true => p.uint("forced_closing_num_segments")?,
        false => 0,
    };
    if !closed && forced > 0 {
        return Err(p.err(
            "forced_closing_num_segments",
            "this parameter is not needed if the curve to be generated is not a closed loop.",
        ));
    }
    let ends = p.strs("edge_nodesets");
    if closed && ends.len() > 1 {
        return Err(p.err(
            "edge_nodesets",
            "Cannot add more than one edge nodeset on a closed loop",
        ));
    }
    if !closed && !ends.is_empty() && ends.len() != 2 {
        return Err(p.err("edge_nodesets", "Exactly two edges in an open loop"));
    }
    let f = [
        parsed(p, "x_formula", &["t"])?,
        parsed(p, "y_formula", &["t"])?,
        parsed(p, "z_formula", &["t"])?,
    ];
    let at = |t: f64| -> Point { std::array::from_fn(|k| f[k](&[t])) };
    let far = |a: &Point, b: &Point| (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>().sqrt();
    // parameter and distance along the curve, in elements, at closely spaced points
    let (mut ts, mut ds): (Vec<f64>, Vec<f64>) = (Vec::new(), Vec::new());
    for (i, &n) in counts.iter().enumerate() {
        let n = n as usize * order;
        let whole = closed && counts.len() == 1;
        let (t, mut d) = section(p, (bounds[i], bounds[i + 1]), n, whole, &at, &far)?;
        if i > 0 {
            ts.pop();
            let before = ds.pop().unwrap_or(0.0);
            d.iter_mut().for_each(|d| *d += before);
        }
        ts.extend(t);
        ds.extend(d);
    }
    let total = counts.iter().sum::<i64>() as usize * order;
    let sample = |x: f64| {
        let last = ds.len() - 1;
        if x < ds[0] {
            return ts[0];
        }
        if x >= ds[last] {
            return ts[last];
        }
        let i = ds.partition_point(|d| *d <= x).clamp(1, last) - 1;
        ts[i] + (ts[i + 1] - ts[i]) * (x - ds[i]) / (ds[i + 1] - ds[i])
    };
    let mut nodes: Vec<Point> = (0..=total).map(|i| at(sample(i as f64))).collect();
    if closed {
        let (first, last) = (nodes[0], nodes[total]);
        if far(&first, &last) <= p.real("point_overlapping_tolerance")? {
            nodes.pop();
            if forced > 0 {
                return Err(p.err("forced_closing_num_segments", "this parameter is not needed if the first and last points of the curve to be generated are overlapped."));
            }
        } else {
            let n = forced * order;
            for i in 1..n {
                nodes.push(std::array::from_fn(|k| {
                    last[k] + (first[k] - last[k]) * i as f64 / n as f64
                }));
            }
        }
    }
    let mut m = modify::line(&nodes, order, closed, 1);
    let ids = [0, nodes.len() as u32 - 1];
    for (i, n) in ends.iter().enumerate() {
        modify::add_node_set(&mut m, vec![ids[i]], i as i32, n);
    }
    Ok(m)
}

type Section = (Vec<f64>, Vec<f64>);

/// Halves the interval until neighbouring points are close, and measures the length.
fn section(
    p: &InputParameters,
    (from, to): (f64, f64),
    n: usize,
    whole: bool,
    at: &dyn Fn(f64) -> Point,
    far: &dyn Fn(&Point, &Point) -> f64,
) -> Result<Section> {
    let half = at((from + to) / 2.0);
    let start = at(from);
    let across = if whole {
        far(&start, &half)
    } else {
        far(&start, &at(to))
    };
    // not above the tolerance, or not a number
    if !(across > 1e-12) {
        return Err(p.err(
            "section_bounding_t_values",
            "The curve has at least one cross, which is not supported.",
        ));
    }
    let target = across / n as f64 / p.real("oversample_factor")?;
    let most = p.uint("max_oversample_number_factor")? * (n + 1);
    let (mut ts, mut ds) = (vec![from], vec![0.0]);
    let mut here = start;
    // the ends of the intervals still to visit, the next one last
    let mut ahead = vec![(to, at(to))];
    let mut steps = 0;
    while let Some((t, x)) = ahead.last().copied() {
        steps += 1;
        if steps > most {
            return Err(p.err("max_oversample_number_factor", "Maximum oversampling points number has been exceeded. Please consider adding more t values into 'section_bounding_t_values' or increase 'max_oversample_number_factor'."));
        }
        let now = ts[ts.len() - 1];
        let d = far(&here, &x);
        if d > target {
            let mid = (now + t) / 2.0;
            ahead.push((mid, at(mid)));
            continue;
        }
        let d = match d > 0.0 {
            true => d,
            false if whole => far(&start, &half),
            false => {
                return Err(p.obj_err(format_args!("Error in distance calculation when spacing nodes in section from t={from} to t={to}")));
            }
        };
        ds.push(ds[ds.len() - 1] + d);
        ts.push(t);
        here = x;
        ahead.pop();
    }
    let length = ds[ds.len() - 1];
    ds.iter_mut().for_each(|d| *d = *d / length * n as f64);
    Ok((ts, ds))
}

fn nodeset(p: &InputParameters, m: &mut Mesh) -> Result<()> {
    let name = p.str("new_nodeset_name")?;
    let new = [name.clone()];
    let within = existing(p, m, "included_nodesets", "nodeset", &new)?;
    let without = existing(p, m, "excluded_nodesets", "nodeset", &new)?;
    let inside = blocks(p, m, "included_subdomains")?;
    let outside = blocks(p, m, "excluded_subdomains")?;
    let overlap = |a: &Option<Vec<i32>>, b: &Option<Vec<i32>>| match (a, b) {
        (Some(a), Some(b)) => a.iter().any(|x| b.contains(x)),
        _ => false,
    };
    if overlap(&within, &without) {
        return Err(p.err(
            "excluded_nodesets",
            "'included_nodesets' and 'excluded_nodesets' lists should not overlap",
        ));
    }
    if overlap(&inside, &outside) {
        return Err(p.err(
            "excluded_subdomains",
            "'included_subdomains' and 'excluded_subdomains' lists should not overlap",
        ));
    }
    let count = m.n_nodes();
    let marked = |sets: &[i32]| {
        let mut on = vec![false; count];
        for &n in sets.iter().filter_map(|i| m.node_sets.get(i)).flatten() {
            on[n as usize] = true;
        }
        on
    };
    let touched = |ids: &[i32]| {
        let mut on = vec![false; count];
        for e in (0..m.n_elems()).filter(|&e| ids.contains(&m.subdomain[e])) {
            m.elem(e).iter().for_each(|&n| on[n as usize] = true);
        }
        on
    };
    let mut outer = vec![true; count];
    if p.bool("include_only_external_nodes")? {
        outer.fill(false);
        for (e, others) in m.neighbors().iter().enumerate() {
            for s in (0..others.len()).filter(|&s| others[s].is_none()) {
                m.side_nodes(e, s)
                    .iter()
                    .for_each(|&n| outer[n as usize] = true);
            }
        }
    }
    let (yes, no) = (within.map(|s| marked(&s)), without.map(|s| marked(&s)));
    let (near, away) = (inside.map(|b| touched(&b)), outside.map(|b| touched(&b)));
    let f = parsed(p, "expression", &["x", "y", "z"])?;
    let has = |v: &Option<Vec<bool>>, n: usize, default: bool| v.as_ref().map_or(default, |v| v[n]);
    let nodes: Vec<u32> = (0..count)
        .filter(|&n| outer[n] && has(&yes, n, true) && !has(&no, n, false))
        .filter(|&n| has(&near, n, true) && !has(&away, n, false))
        .filter(|&n| f(&m.nodes[n]) != 0.0)
        .map(|n| n as u32)
        .collect();
    if p.bool("replace")? {
        for set in m.node_sets.values_mut() {
            set.retain(|n| nodes.binary_search(n).is_err());
        }
    }
    let id = boundary_id(m, &name);
    modify::add_node_set(m, nodes, id, &name);
    Ok(())
}

fn boxed_sides(p: &InputParameters, m: &mut Mesh) -> Result<()> {
    let name = p.str("boundary_new")?;
    if name.is_empty() {
        return Err(p.err("boundary_new", "Boundary name must not be empty."));
    }
    let overlap = p.bool("boundary_id_overlap")?;
    if overlap {
        for n in [
            "normal",
            "replace",
            "include_only_external_sides",
            "included_subdomains",
            "included_neighbors",
        ] {
            if p.is_set(n) {
                return Err(p.err(
                    n,
                    "Parameter should not be used with boundary_id_overlap = true.",
                ));
            }
        }
    }
    let new = [name.clone()];
    let f = filter(p, m, ("included_subdomains", "included_neighbors"), &new)?;
    let (lo, hi) = (p.point("bottom_left")?, p.point("top_right")?);
    let inside = p.option("location")? == "INSIDE";
    let holds = |x: &Point| (0..3).all(|k| x[k] >= lo[k] && x[k] <= hi[k]) == inside;
    m.node_sets_from_side_sets();
    if overlap {
        let ids = f.boundaries.unwrap_or_default();
        if ids.len() < 2 {
            return Err(p.obj_err(format_args!(
                "boundary_id_old out of bounds: {} Must be 2 boundary inputs or more.",
                ids.len()
            )));
        }
        let nodes: Vec<u32> = (0..m.n_nodes() as u32)
            .filter(|&n| holds(&m.nodes[n as usize]))
            .filter(|n| (ids.iter()).all(|i| m.node_sets.get(i).is_some_and(|s| s.contains(n))))
            .collect();
        if nodes.is_empty() {
            return Err(p.obj_err("No nodes found within the bounding box"));
        }
        let id = boundary_id(m, &name);
        modify::add_node_set(m, nodes, id, &name);
        return Ok(());
    }
    if !(0..m.n_elems()).any(|e| holds(&m.centroid(e))) {
        let place = if inside { "within" } else { "outside" };
        return Err(p.obj_err(format_args!("No elements found {place} the bounding box")));
    }
    let mut sides = f.sides(m, &m.neighbors());
    sides.retain(|&(e, _)| holds(&m.centroid(e as usize)));
    if sides.is_empty() {
        return Err(p.obj_err("No side sets found on active elements within the bounding box"));
    }
    assign(p, m, sides, &new)
}

pub(crate) fn annulus(p: &InputParameters) -> Result<Mesh> {
    let radians = p.is_set("tmin") || p.is_set("tmax");
    if radians && (p.is_set("dmin") || p.is_set("dmax")) {
        return Err(p.err(
            "tmin",
            "You specified the angles using both degrees and radians. Please use degrees.",
        ));
    }
    let generator = p.declares("radial_positions");
    let given = match generator {
        true => p.reals("radial_positions")?,
        false => Vec::new(),
    };
    let (rmin, rmax) = (p.real("rmin")?, p.real("rmax")?);
    let equal = generator && p.bool("equal_area")?;
    if !given.is_empty() {
        for n in ["nr", "equal_area", "growth_r"] {
            if p.is_set(n) {
                return Err(p.err(
                    n,
                    format_args!(
                        "The '{n}' parameter cannot be specified together with 'radial_positions'"
                    ),
                ));
            }
        }
        if let Some(r) = given.iter().find(|&&r| r <= rmin || r >= rmax) {
            return Err(p.err("radial_positions", format_args!("The following provided value is not within the bounds between 'rmin' and 'rmax': {r}")));
        }
    }
    if equal && p.is_set("growth_r") {
        return Err(p.err(
            "growth_r",
            "The 'growth_r' parameter cannot be combined with 'equal_area'",
        ));
    }
    if rmax <= rmin {
        return Err(p.err("rmax", "rmax must be greater than rmin"));
    }
    let angle = |t: &str, d: &str| -> Result<f64> {
        match p.is_set(t) {
            true => Ok(p.real(t)? / std::f64::consts::PI * 180.0),
            false => p.real(d),
        }
    };
    let angles = [angle("tmin", "dmin")?, angle("tmax", "dmax")?];
    let span = angles[1] - angles[0];
    if span <= 0.0 {
        return Err(p.err("dmax", "dmax must be greater than dmin"));
    }
    if span > 360.0 {
        return Err(p.err("dmax", "dmax - dmin must be <= 360"));
    }
    let sectors = p.uint("nt")?;
    if sectors as f64 <= span / 180.0 {
        return Err(p.err(
            "nt",
            "nt must be greater than (dmax - dmin) / 180 in order to avoid inverted elements",
        ));
    }
    let (quads, triangles) = (
        p.int("quad_subdomain_id")? as i32,
        p.int("tri_subdomain_id")? as i32,
    );
    if quads == triangles {
        return Err(p.err(
            "quad_subdomain_id",
            "quad_subdomain_id must not equal tri_subdomain_id",
        ));
    }
    let rings = if given.is_empty() {
        p.uint("nr")?
    } else {
        given.len() + 1
    };
    let growth = p.real("growth_r")?;
    let g = growth.abs();
    let length = if growth == 1.0 {
        (rmax - rmin) / rings as f64
    } else {
        (rmax - rmin) * (1.0 - g) / (1.0 - g.powi(rings as i32))
    };
    let mut radii = vec![rmax];
    let mut r = rmax;
    for layer in (2..=rings).rev() {
        r = if !given.is_empty() {
            given[layer - 2]
        } else if equal {
            (r * r - (rmax * rmax - rmin * rmin) / rings as f64).sqrt()
        } else if growth > 0.0 {
            r - length * growth.powi(layer as i32 - 1)
        } else {
            r - length * g.powi((rings - layer) as i32)
        };
        radii.push(r);
    }
    radii.push(rmin);
    let mut m = modify::annulus(&Annulus {
        radii,
        sectors,
        angles,
        quads,
        triangles,
    });
    let ends = if radians {
        ["tmin", "tmax"]
    } else {
        ["dmin", "dmax"]
    };
    let names = ["rmin", "rmax", ends[0], ends[1]];
    let prefix = p.get("boundary_name_prefix").map(|s| format!("{s}_"));
    let prefix = prefix.unwrap_or_default();
    let count = if angles == [0.0, 360.0] { 2 } else { 4 };
    m.boundary_names = (0..)
        .zip(&names[..count])
        .map(|(i, n)| (i, format!("{prefix}{n}")))
        .collect();
    if generator {
        m.shift_boundaries(p.int("boundary_id_offset")? as i32);
    }
    Ok(m)
}

fn sphere(p: &InputParameters) -> Result<Mesh> {
    let name = p.get("elem_type").unwrap_or("HEX8").to_uppercase();
    let level = p.uint("nr")?;
    if level > 8 {
        return Err(p.err("nr", "more than 8 levels of refinement"));
    }
    let shape = |t, i, x| mrs_fe::geometric(t, i, x).0;
    let of = |t| modify::ball(p.real("radius")?, level, t, p.uint("n_smooth")?, shape);
    let made = ElemType::parse(&name).map(of).transpose()?.flatten();
    made.ok_or_else(|| {
        let text = format!("spheres of {name} elements are not ported yet");
        Error::not_ported(text).at(p.loc_of("elem_type"))
    })
}

fn transform(p: &InputParameters, m: &mut Mesh) -> Result<()> {
    let kind = p.option("transform")?;
    let kind = kind.split('=').next().unwrap_or_default().to_string();
    let free = [
        "TRANSLATE_CENTER_ORIGIN",
        "TRANSLATE_MIN_ORIGIN",
        "ROTATE_WITH_MATRIX",
    ];
    if !free.contains(&kind.as_str()) && !p.is_set("vector_value") {
        return Err(p.err(
            "transform",
            format_args!("The parameter 'vector_value' must be supplied with 'transform' = {kind}"),
        ));
    }
    let v = match p.is_set("vector_value") {
        true => p.point("vector_value")?,
        false => [0.0; 3],
    };
    let bound = |pick: fn(f64, f64) -> f64, start: f64| -> Point {
        std::array::from_fn(|k| m.nodes.iter().fold(start, |b, x| pick(b, x[k])))
    };
    let lo = bound(f64::min, f64::INFINITY);
    let hi = bound(f64::max, f64::NEG_INFINITY);
    let turn = |v: Point| {
        let [a, b, c] = v.map(|d| d / 180.0 * std::f64::consts::PI);
        let ((s1, c1), (s2, c2), (s3, c3)) = (a.sin_cos(), b.sin_cos(), c.sin_cos());
        [
            [c1 * c3 - c2 * s1 * s3, -c1 * s3 - c2 * c3 * s1, s1 * s2],
            [c3 * s1 + c1 * c2 * s3, c1 * c2 * c3 - s1 * s3, -c1 * s2],
            [s2 * s3, c3 * s2, c2],
        ]
    };
    let matrix: [Point; 3];
    let mut shift = [0.0; 3];
    let unit = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    match kind.as_str() {
        "TRANSLATE" => (matrix, shift) = (unit, v),
        "TRANSLATE_CENTER_ORIGIN" => {
            (matrix, shift) = (unit, std::array::from_fn(|k| -0.5 * (hi[k] + lo[k])));
        }
        "TRANSLATE_MIN_ORIGIN" => (matrix, shift) = (unit, lo.map(|x| -x)),
        "SCALE" => {
            // as libMesh: a zero for y repeats the first factor
            let s = if v[1] == 0.0 { [v[0]; 3] } else { v };
            matrix =
                std::array::from_fn(|i| std::array::from_fn(|k| if i == k { s[i] } else { 0.0 }));
        }
        "ROTATE" => {
            // libMesh's intrinsic angles: rotation by the angles in the opposite order
            let [a, b, c] = v.map(|d| -d / 180.0 * std::f64::consts::PI);
            let ((sp, cp), (st, ct), (ss, cs)) = (a.sin_cos(), b.sin_cos(), c.sin_cos());
            matrix = [
                [cp * cs - sp * ct * ss, sp * cs + cp * ct * ss, st * ss],
                [-cp * ss - sp * ct * cs, -sp * ss + cp * ct * cs, st * cs],
                [sp * st, -cp * st, ct],
            ];
        }
        "ROTATE_EXT" => matrix = turn(v),
        _ => {
            let r = p.reals("rotation_matrix")?;
            matrix = match r[..] {
                [a, b, c, d, e, f, g, h, i] => [[a, b, c], [d, e, f], [g, h, i]],
                _ => return Err(p.err("rotation_matrix", "nine numbers are needed")),
            };
        }
    }
    for x in &mut m.nodes {
        let old = *x;
        *x = std::array::from_fn(|i| {
            if matrix == unit {
                old[i] + shift[i]
            } else {
                (0..3).map(|k| matrix[i][k] * old[k]).sum()
            }
        });
    }
    Ok(())
}

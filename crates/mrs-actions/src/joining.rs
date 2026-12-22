// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Mesh generators that stitch meshes together or add, convert and rename their parts, and the
//! mesh of concentric circles.

use crate::Reader;
use crate::batch::rows;
use crate::generators::{assign, blocks, choosing, filter, parsed, parsing, points, source};
use crate::mesh::{ELEMS, boundary_id, input};
use mrs_core::{Error, Result};
use mrs_mesh::{self as modify, Disc, ElemType, Mesh, Point, Stitch, renumber_boundary, stitch};
use mrs_params::{InputParameters, Ty};
use std::collections::{BTreeMap, BTreeSet};

pub(crate) const CLASSES: [&str; 12] = [
    "StitchMeshGenerator",
    "StackGenerator",
    "PatternedMeshGenerator",
    "ConcentricCircleMeshGenerator",
    "ElementGenerator",
    "LowerDBlockFromSidesetGenerator",
    "BlockToMeshConverterGenerator",
    "ParsedNodeTransformGenerator",
    "ParsedSubdomainIDsGenerator",
    "FlipSidesetGenerator",
    "SideSetsFromAllNormalsGenerator",
    "ElementOrderConversionGenerator",
];

pub(crate) fn schema(class: &str) -> Option<InputParameters> {
    let several = |doc| source().req("inputs", Ty::Strs, doc);
    Some(match class {
        "StitchMeshGenerator" => several("The input MeshGenerators.")
            .def("stitching_hmin_tolerance_factor", Ty::Real, 1e-6, "Factor multiplied by the elements hmin to form a tolerance to use when stitching nodes")
            .def("clear_stitched_boundary_ids", Ty::Bool, true, "Whether or not to clear the stitched boundary IDs")
            .req("stitch_boundaries_pairs", Ty::Str, "Pairs of boundaries to be stitched together between the 1st mesh in inputs and each consecutive mesh")
            .def("algorithm", Ty::Enum("BINARY EXHAUSTIVE"), "BINARY", "Control the use of binary search for the nodes of the stitched surfaces.")
            .ignored(&["verbose_stitching", "verbose_remapping"])
            .def("prevent_boundary_ids_overlap", Ty::Bool, true, "Whether to re-number boundaries in stitched meshes to prevent merging of unrelated boundaries")
            .def("merge_boundaries_with_same_name", Ty::Bool, true, "If the input meshes have boundaries with the same name (but different IDs), merge them")
            .def("subdomain_remapping", Ty::Bool, true, "Treat input subdomain names as primary, preserving them and remapping IDs as needed")
            .def("enforce_all_nodes_match_on_boundaries", Ty::Bool, false, "Whether to have the stitcher be very picky about the nodes being stitched.")
            .def("merge_boundary_nodes_all_or_nothing", Ty::Bool, false, "Whether the stitcher is set to merge all nodes or none."),
        "StackGenerator" => several("The meshes we want to stitch together")
            .req("dim", Ty::Enum("2=2 3=3"), "The dimension of the mesh to be generated")
            .def("bottom_height", Ty::Real, 0, "The height of the bottom of the final mesh")
            .def("top_boundary", Ty::Str, "top", "name of the top (y) boundary")
            .def("bottom_boundary", Ty::Str, "bottom", "name of the bottom (y) boundary")
            .def("front_boundary", Ty::Str, "front", "name of the front (z) boundary")
            .def("back_boundary", Ty::Str, "back", "name of the back (z) boundary")
            .opt("interface_boundaries", Ty::Strs, "Names of the boundaries to create on the interfaces between consecutive inputs, one for each pair (the number of inputs minus one). The interface faces are tagged on the side of the lower input.")
            .opt("new_top_boundary", Ty::Str, "New name of the boundary at the top of the stack")
            .opt("new_bottom_boundary", Ty::Str, "New name of the boundary at the bottom of the stack"),
        "PatternedMeshGenerator" => several("The input MeshGenerators.")
            .def("x_width", Ty::Real, 0, "The tile width in the x direction")
            .range("x_width", "x_width>=0")
            .def("y_width", Ty::Real, 0, "The tile width in the y direction")
            .range("y_width", "y_width>=0")
            // computed upstream as well, and not used
            .ignored(&["z_width"])
            .def("left_boundary", Ty::Str, "left", "name of the left (x) boundary")
            .def("right_boundary", Ty::Str, "right", "name of the right (x) boundary")
            .def("top_boundary", Ty::Str, "top", "name of the top (y) boundary")
            .def("bottom_boundary", Ty::Str, "bottom", "name of the bottom (y) boundary")
            .req("pattern", Ty::Str, "A double-indexed array starting with the upper-left corner"),
        "ConcentricCircleMeshGenerator" => source()
            .opt("subdomain_name", Ty::Strs, "Name(s) of the subdomain(s) assigned to elements in each ring (and outer square)")
            .req("num_sectors", Ty::Uint, "num_sectors % 2 = 0, num_sectors > 0. Number of azimuthal sectors in each quadrant; must be an even number.")
            .req("radii", Ty::Reals, "Radii of major concentric circles")
            .req("rings", Ty::Ints, "Number of rings in each circle or in the enclosing square")
            .req("has_outer_square", Ty::Bool, "It determines if meshes for a outer square are added to concentric circle meshes.")
            .def("pitch", Ty::Real, 0, "The enclosing square can be added to the completed concentric circle mesh. Elements are quad meshes.")
            .range("pitch", "pitch>=0.0")
            .def("portion", Ty::Enum("full top_right top_left bottom_left bottom_right right_half left_half top_half bottom_half"), "full", "Control of which part of mesh is created")
            .req("preserve_volumes", Ty::Bool, "Volume of concentric circles can be preserved using this function.")
            .def("boundary_name_prefix", Ty::Str, "", "Prefix to prepend to boundary names")
            .def("smoothing_max_it", Ty::Uint, 1, "Number of Laplacian smoothing iterations"),
        "ElementGenerator" => source()
            .opt("input", Ty::Str, "Optional input mesh to add the elements to")
            .req("nodal_positions", Ty::Reals, "The x,y,z positions of the nodes")
            .opt("element_connectivity", Ty::Ints, "List of nodes to use for each element.")
            .unported(&["polygon_faces_connectivity"])
            .req("elem_type", Ty::Enum(ELEMS), "The type of element from libMesh to generate")
            .opt("subdomain_name", Ty::Str, "Subdomain name")
            .def("subdomain_id", Ty::Int, 0, "Subdomain id")
            .def("create_sidesets", Ty::Bool, false, "Create separate sidesets for each side. The side index is used as the boundary ID for each sideset."),
        "LowerDBlockFromSidesetGenerator" => input()
            .opt("new_block_id", Ty::Int, "The lower dimensional block id to create")
            .opt("new_block_name", Ty::Str, "The lower dimensional block name to create (optional)")
            .req("sidesets", Ty::Strs, "The sidesets from which to create the new block"),
        "BlockToMeshConverterGenerator" => input()
            .req("target_blocks", Ty::Strs, "The (list of) blocks (or 'subdomains') we wish to have moved to a new mesh (by name, not ID)"),
        "ParsedNodeTransformGenerator" => parsing(input())
            .def("x_function", Ty::Str, "x", "Function for the updated x component of the node")
            .def("y_function", Ty::Str, "y", "Function for the updated y component of the node")
            .def("z_function", Ty::Str, "z", "Function for the updated z component of the node"),
        "ParsedSubdomainIDsGenerator" => crate::numbering::with_ids(parsing(input()))
            .req("expression", Ty::Str, "Parsed expression to determine the subdomain id of each involved element")
            .opt("excluded_subdomains", Ty::Strs, "A set of subdomain names that will be immune to change if set. This cannot be used together with included_subdomains.")
            .opt("included_subdomains", Ty::Strs, "A set of subdomain names that will only be subjected to change if set. This cannot be used together with excluded_subdomains.")
            .unported(&["excluded_subdomain_ids"]),
        "FlipSidesetGenerator" => {
            input().req("boundary", Ty::Str, "The sideset (boundary) that will be flipped")
        }
        "SideSetsFromAllNormalsGenerator" => {
            crate::generators::on_boundaries(crate::generators::on_blocks(choosing(input())))
        }
        "ElementOrderConversionGenerator" => input().def(
            "conversion_type",
            Ty::Enum("FIRST_ORDER SECOND_ORDER SECOND_ORDER_NONFULL COMPLETE_ORDER"),
            "FIRST_ORDER",
            "The type of element order conversion to perform",
        ),
        _ => return None,
    })
}

pub(crate) fn run(r: &Reader, p: &InputParameters, inputs: Vec<Mesh>) -> Result<Mesh> {
    match p.class.as_str() {
        "StitchMeshGenerator" => return stitched(r, p, inputs),
        "StackGenerator" => return stacked(p, inputs),
        "PatternedMeshGenerator" => return patterned(p, inputs),
        "ConcentricCircleMeshGenerator" => return circles(p),
        _ => {}
    }
    let mut m = inputs.into_iter().next().unwrap_or_else(|| Mesh::new(0));
    match p.class.as_str() {
        "ElementGenerator" => element(p, &mut m)?,
        "LowerDBlockFromSidesetGenerator" => lower(p, &mut m)?,
        "BlockToMeshConverterGenerator" => m = blocks_only(p, &m)?,
        "ParsedNodeTransformGenerator" => {
            let vars = ["x", "y", "z"];
            let x = parsed(p, "x_function", &vars)?;
            let y = parsed(p, "y_function", &vars)?;
            let z = parsed(p, "z_function", &vars)?;
            for n in &mut m.nodes {
                *n = [x(&n[..]), y(&n[..]), z(&n[..])];
            }
        }
        "ParsedSubdomainIDsGenerator" => {
            let value = crate::numbering::by_element(p, &m, "expression", Mesh::centroid)?;
            for e in changeable(p, &m)? {
                let v = value(&m, e);
                if v < 0.0 {
                    return Err(p.err("expression", format_args!("the value of the function is negative at the element with ID {e}. The function must be non-negative. Consider using the absolute value of the function.")));
                }
                m.subdomain[e] = v.round() as i32;
            }
        }
        "FlipSidesetGenerator" => {
            let name = p.str("boundary")?;
            let id = m.boundary_id(&name).filter(|b| m.side_sets.contains_key(b));
            let set = id.and_then(|b| m.side_sets.get(&b)).cloned();
            let (Some(id), Some(set)) = (id, set) else {
                let text = format_args!("The boundary '{name}' was not found");
                return Err(p.err("boundary", text));
            };
            let nb = m.neighbors();
            let mut flipped = Vec::new();
            for (e, s) in set {
                let Some(o) = nb[e as usize][s as usize] else {
                    return Err(p.obj_err(format_args!("elem {e} does not have a neighbor through side {s} therefore it cannot be flipped")));
                };
                let mut on = m.side_nodes(e as usize, s as usize);
                on.sort_unstable();
                let same = |t: &usize| {
                    let mut other = m.side_nodes(o as usize, *t);
                    other.sort_unstable();
                    on == other
                };
                let t = (0..nb[o as usize].len()).find(same);
                let t = t.ok_or_else(|| p.obj_err("the sides of two neighbours differ"))?;
                flipped.push((o, t as u8));
            }
            flipped.sort_unstable();
            m.side_sets.insert(id, flipped);
        }
        "SideSetsFromAllNormalsGenerator" => all_normals(p, &mut m)?,
        _ => m = convert(p, &m)?,
    }
    Ok(m)
}

/// Elements that `included_subdomains` and `excluded_subdomains` allow to change.
pub(crate) fn changeable(p: &InputParameters, m: &Mesh) -> Result<Vec<usize>> {
    if p.is_set("included_subdomains") && p.is_set("excluded_subdomains") {
        return Err(p.err(
            "included_subdomains",
            "You cannot use both excluded_subdomains and included_subdomains at the same time.",
        ));
    }
    let skip = blocks(p, m, "excluded_subdomains")?.unwrap_or_default();
    let only = blocks(p, m, "included_subdomains")?;
    let may = |b: &i32| !skip.contains(b) && only.as_ref().is_none_or(|o| o.contains(b));
    Ok((0..m.n_elems()).filter(|&e| may(&m.subdomain[e])).collect())
}

/// Ids of all boundaries that have sides or nodes.
fn used(m: &Mesh) -> BTreeSet<i32> {
    m.side_sets
        .keys()
        .chain(m.node_sets.keys())
        .copied()
        .collect()
}

fn next_block(m: &Mesh) -> i32 {
    m.blocks().last().map_or(0, |b| b + 1)
}

/// Gives the blocks of `other` the numbers they have by name in `m`, and new numbers to blocks
/// whose number means another block there.
fn match_blocks(m: &mut Mesh, other: &mut Mesh) {
    let name = |m: &Mesh, b: i32| m.block_names.get(&b).cloned().unwrap_or_default();
    let mut all: Vec<(String, i32)> = Vec::new();
    all.extend(other.blocks().into_iter().map(|b| (name(other, b), b)));
    all.sort();
    let known = m.blocks();
    let mut next = next_block(m).max(next_block(other));
    let mut to = BTreeMap::new();
    for (n, b) in all {
        let same = known.iter().find(|&&k| !n.is_empty() && name(m, k) == n);
        if let Some(&k) = same {
            to.insert(b, k);
        } else if known.contains(&b) && name(m, b) != n {
            to.insert(b, next);
            if !n.is_empty() {
                m.block_names.insert(next, n);
            }
            next += 1;
        }
    }
    to.retain(|from, to| from != to);
    let new = other.subdomain.iter_mut();
    new.for_each(|b| *b = *to.get(b).unwrap_or(b));
    other.block_names.retain(|b, _| !to.contains_key(b));
}

fn add_block_names(m: &mut Mesh, names: &BTreeMap<i32, String>) {
    for (b, n) in names {
        m.block_names.entry(*b).or_insert_with(|| n.clone());
    }
}

/// Gives all boundaries of the same name the first of their numbers.
pub(crate) fn merge_names(m: &mut Mesh) {
    let mut first: BTreeMap<String, i32> = BTreeMap::new();
    for (id, n) in m.boundary_names.clone() {
        if n.is_empty() {
            continue;
        }
        match first.get(&n) {
            Some(&to) => renumber_boundary(m, id, to),
            None => {
                first.insert(n, id);
            }
        }
    }
}

fn stitched(r: &Reader, p: &InputParameters, inputs: Vec<Mesh>) -> Result<Mesh> {
    let param = "stitch_boundaries_pairs";
    let names = p.strs("inputs");
    let pairs = rows(p.get(param).unwrap_or_default(), ';');
    if names.len() != pairs.len() + 1 {
        return Err(p.err(param, format_args!("Can only stitch one pair of boundary per pair of mesh. We have '{}' meshes specified (={} pairs) and {} pairs of boundaries specified", names.len(), names.len().max(1) - 1, pairs.len())));
    }
    if let Some(l) = pairs.iter().find(|l| l.len() != 2) {
        return Err(p.err(
            param,
            format_args!(
                "Stitched boundary pair '{}' is not of length 2, but of length: {}",
                l.join(", "),
                l.len()
            ),
        ));
    }
    let find = |m: &Mesh, of: &str, n: &str| -> Result<i32> {
        if let Some(id) = n.parse().ok().or_else(|| m.boundary_id(n)) {
            return Ok(id);
        }
        let list: Vec<String> = (m.boundary_names.iter())
            .map(|(id, n)| format!(" {id} : {n}\n"))
            .collect();
        Err(p.err(param, format_args!("Boundary {n} doesn't exist on mesh '{of}'\nBoundary names that do exist: \n ID : Name\n{}", list.concat())))
    };
    let how = Stitch {
        relative: match p.option("algorithm")?.as_str() {
            "BINARY" => None,
            _ => Some(p.real("stitching_hmin_tolerance_factor")?),
        },
        clear: p.bool("clear_stitched_boundary_ids")?,
        all: p.bool("enforce_all_nodes_match_on_boundaries")?,
        all_or_nothing: p.bool("merge_boundary_nodes_all_or_nothing")?,
    };
    let remap = p.bool("subdomain_remapping")?;
    let mut inputs = inputs.into_iter();
    let mut m = inputs.next().unwrap_or_default();
    for (i, (mut other, pair)) in inputs.zip(&pairs).enumerate() {
        let of = match i {
            0 => names[0].clone(),
            _ => format!("{} (stitched with {i} previous meshes)", names[0]),
        };
        let first = find(&m, &of, &pair[0])?;
        let mut second = find(&other, &names[i + 1], &pair[1])?;
        let (mine, theirs) = (used(&m), used(&other));
        if p.bool("prevent_boundary_ids_overlap")? {
            if !mine.is_disjoint(&theirs) {
                let top = mine.last().max(theirs.last()).copied().unwrap_or(0);
                for (id, new) in theirs.into_iter().zip(top + 1..) {
                    renumber_boundary(&mut other, id, new);
                    if id == second {
                        second = new;
                    }
                }
            }
        } else {
            let name = |m: &Mesh, b: &i32| m.boundary_names.get(b).cloned().unwrap_or_default();
            for id in mine.intersection(&theirs) {
                let (a, b) = (name(&m, id), name(&other, id));
                if a != b {
                    r.warnings.borrow_mut().push(format!("Boundary ID {id} corresponds to different boundary names on the input meshes! On the first mesh it corresponds to `{a}` while on the second mesh it corresponds to `{b}`. The final mesh will replace boundary `{b}` with `{a}`. To avoid this situation, use the `prevent_boundary_ids_overlap` parameter!"));
                }
            }
        }
        if remap {
            match_blocks(&mut m, &mut other);
        }
        stitch(&mut m, &other, first, second, how).map_err(|e| e.at(p.loc_of(param)))?;
        if remap {
            add_block_names(&mut m, &other.block_names);
        }
        if p.bool("merge_boundaries_with_same_name")? {
            merge_names(&mut m);
        }
    }
    Ok(m)
}

/// Extent of a mesh along an axis.
fn width(m: &Mesh, axis: usize) -> f64 {
    let x = || m.nodes.iter().map(|n| n[axis]);
    x().fold(f64::NEG_INFINITY, f64::max) - x().fold(f64::INFINITY, f64::min)
}

fn shift(m: &mut Mesh, by: Point) {
    for n in &mut m.nodes {
        *n = std::array::from_fn(|k| n[k] + by[k]);
    }
}

fn stacked(p: &InputParameters, inputs: Vec<Mesh>) -> Result<Mesh> {
    let dim = if p.option("dim")?.starts_with('3') {
        3
    } else {
        2
    };
    let names = p.strs("inputs");
    let mut inputs = inputs.into_iter();
    let mut m = inputs.next().unwrap_or_default();
    if m.dim != dim {
        let text = format_args!(
            "incompatible mesh dimensions: dim={dim} and first mesh dimension is {}",
            m.dim
        );
        return Err(p.err("dim", text));
    }
    let mut others: Vec<Mesh> = inputs.collect();
    for (o, n) in others.iter().zip(&names[1..]) {
        if o.dim != dim {
            let text = format_args!("Mesh from MeshGenerator : {n} is not in {dim}D.");
            return Err(p.obj_err(text));
        }
    }
    let Some(next) = others.first() else {
        return Err(p.err("inputs", "at least two meshes are needed"));
    };
    let (up, down) = match dim {
        3 => ("front_boundary", "back_boundary"),
        _ => ("top_boundary", "bottom_boundary"),
    };
    let (up, down) = (p.str(up)?, p.str(down)?);
    let first = boundary_id(next, &up);
    let second = match next.boundary_id(&down) {
        Some(id) => id,
        None => boundary_id(next, &down) + i32::from(next.boundary_id(&up).is_none()),
    };
    let between = p.strs("interface_boundaries");
    if p.is_set("interface_boundaries") && between.len() != others.len() {
        return Err(p.err(
            "interface_boundaries",
            format_args!(
                "Must have one entry per pair of consecutive inputs ({})",
                others.len()
            ),
        ));
    }
    let mut height = p.real("bottom_height")?;
    let at = |h: f64| -> Point { std::array::from_fn(|k| if k + 1 == dim { h } else { 0.0 }) };
    let start = height;
    height += width(&m, dim - 1);
    shift(&mut m, at(start));
    for (i, o) in others.iter_mut().enumerate() {
        let own = width(o, dim - 1);
        shift(o, at(height));
        height += own;
        let sides = m.side_sets.get(&first).cloned().unwrap_or_default();
        stitch(&mut m, o, first, second, Stitch::default()).map_err(|e| e.at(&p.loc))?;
        if let Some(n) = between.get(i) {
            let id = boundary_id(&m, n);
            modify::add_sides(&mut m, sides, id, n);
        }
        add_block_names(&mut m, &o.block_names);
    }
    for (param, id) in [("new_top_boundary", first), ("new_bottom_boundary", second)] {
        if let Some(n) = p.get(param) {
            m.boundary_names.insert(id, n.to_string());
        }
    }
    Ok(m)
}

fn patterned(p: &InputParameters, mut inputs: Vec<Mesh>) -> Result<Mesh> {
    let names = p.strs("inputs");
    let mut pattern = Vec::new();
    for row in rows(p.get("pattern").unwrap_or_default(), ';') {
        let mut cells = Vec::new();
        for w in &row {
            let i: usize = (w.parse()).map_err(|_| {
                p.err(
                    "pattern",
                    format_args!("'{w}' is not a non-negative integer"),
                )
            })?;
            if i >= names.len() {
                return Err(p.err("pattern", format_args!("Index {i} is larger than the the maximum possible index, which is determined by the number of MeshGenerators provided in inputs")));
            }
            cells.push(i);
        }
        pattern.push(cells);
    }
    if pattern.iter().any(Vec::is_empty) || pattern.is_empty() {
        return Err(p.err("pattern", "must not have empty rows"));
    }
    let sides = [
        "left_boundary",
        "right_boundary",
        "top_boundary",
        "bottom_boundary",
    ];
    let mut ids: Vec<[i32; 4]> = Vec::new();
    for (m, of) in inputs.iter().zip(&names) {
        let mut own = [0; 4];
        for (id, param) in own.iter_mut().zip(sides) {
            let n = p.str(param)?;
            *id = m.boundary_id(&n).ok_or_else(|| {
                p.err("inputs", format_args!("The '{param}' parameter with value '{n}' does not exist in input mesh '{of}'"))
            })?;
        }
        ids.push(own);
    }
    let own = ids[0];
    let mut common = own;
    let changed = ids.iter().any(|i| *i != own);
    if changed {
        if (ids.iter()).any(|i| (0..4).any(|a| (0..a).any(|b| i[a] == i[b]))) {
            return Err(p.obj_err("Input meshes have incompatible boundary ids. This can occur when input meshes have the same boundary id for multiple boundaries, but in a way that is different between the meshes. Try assigning each left/right/top/bottom to its own boundary id."));
        }
        let taken: BTreeSet<i32> = inputs.iter().flat_map(used).collect();
        let mut free = (0..).filter(|i| !taken.contains(i));
        common = std::array::from_fn(|_| free.next().unwrap_or(i32::MAX));
        for (m, own) in inputs.iter_mut().zip(&ids) {
            for (&from, to) in own.iter().zip(common) {
                renumber_boundary(m, from, to);
            }
        }
    }
    let size = |param: &str, axis: usize| -> Result<f64> {
        match p.real(param)? {
            0.0 => Ok(width(&inputs[0], axis)),
            x => Ok(x),
        }
    };
    let (dx, dy) = (size("x_width", 0)?, size("y_width", 1)?);
    let [left, right, top, bottom] = common;
    let mut block_names: BTreeMap<i32, String> = BTreeMap::new();
    let mut lines = Vec::new();
    for (i, row) in pattern.iter().enumerate() {
        let mut cells = Vec::new();
        for (j, &k) in row.iter().enumerate() {
            let mut m = inputs[k].clone();
            shift(&mut m, [j as f64 * dx, -(i as f64 * dy), 0.0]);
            for (b, n) in &m.block_names {
                let n = block_names.entry(*b).or_insert_with(|| n.clone()).clone();
                if block_names.iter().any(|(c, o)| c != b && *o == n) {
                    return Err(p.err("inputs", format_args!("Two of the input meshes contain a subdomain with the name '{n}' which corresponds to two conflicting subdomain ids.")));
                }
            }
            cells.push(m);
        }
        lines.push(modify::stitch_row(cells, right, left).map_err(|e| e.at(&p.loc))?);
    }
    let mut out = modify::stitch_row(lines, bottom, top).map_err(|e| e.at(&p.loc))?;
    out.block_names = block_names;
    if changed {
        for (from, to) in common.into_iter().zip(own) {
            renumber_boundary(&mut out, from, to);
        }
    }
    Ok(out)
}

/// Turns a mesh by quarters about the z axis. The rounding is that of
/// `MeshTools::Modification::rotate`, because a cut may depend on it where two choices are equal.
fn turn(m: &Mesh, quarters: usize) -> Mesh {
    let mut out = m.clone();
    if quarters.is_multiple_of(4) {
        return out;
    }
    let angle = -90.0 * (quarters % 4) as f64 / 180.0 * std::f64::consts::PI;
    let (s, c) = (angle.sin(), angle.cos());
    for n in &mut out.nodes {
        let [x, y, z] = *n;
        *n = [c * x + s * y, -s * x + c * y, z];
    }
    out
}

fn circles(p: &InputParameters) -> Result<Mesh> {
    let sectors = p.uint("num_sectors")?;
    if sectors % 2 != 0 || sectors == 0 {
        return Err(p.err("num_sectors", "must be an even number."));
    }
    let radii = p.reals("radii")?;
    if radii.first().is_none_or(|&r| r <= 0.0) {
        return Err(p.err("radii", "must be positive numbers."));
    }
    if radii.windows(2).any(|w| w[0] > w[1]) {
        return Err(p.err("radii", "must be provided in order by starting with the smallest radius providing the following gradual radii."));
    }
    let square = p.bool("has_outer_square")?;
    let rings: Vec<usize> = (p.ints("rings")?.iter())
        .map(|&n| usize::try_from(n).unwrap_or(0))
        .collect();
    if rings.len() != radii.len() + usize::from(square) {
        let more = if square { " plus 1" } else { "" };
        return Err(p.err(
            "rings",
            format_args!("The size of 'rings' must be equal to the size of 'radii'{more}."),
        ));
    }
    if rings.contains(&0) {
        return Err(p.err("rings", "must be positive numbers."));
    }
    let pitch = p.real("pitch")?;
    if square && radii.iter().any(|&r| pitch / 2.0 < r) {
        return Err(p.err("pitch", "The pitch / 2 must be larger than any radii."));
    }
    let count = rings.len();
    let quarter = modify::quarter_disc(&Disc {
        sectors,
        radii,
        rings,
        pitch: square.then_some(pitch),
        keep_volumes: p.bool("preserve_volumes")?,
    });
    let portion = p.option("portion")?;
    let rename = |m: &mut Mesh, to: &[(i32, i32)]| {
        let old = std::mem::take(&mut m.side_sets);
        for (id, set) in old {
            let new = to.iter().find(|t| t.0 == id).map_or(id, |t| t.1);
            m.side_sets.insert(new, set);
        }
    };
    let join = |a: &mut Mesh, b: &Mesh, here, there| {
        stitch(a, b, here, there, Stitch::default()).map_err(|e| e.at(&p.loc))
    };
    // boundary numbers follow the sides of the square: left, bottom, right, top
    let names: [&str; 4] = ["left", "bottom", "right", "top"];
    let turned = |m: &Mesh, k: usize| {
        let mut out = turn(m, k);
        let to: Vec<_> = (1..=4).map(|i| (i, (i - 1 + k as i32) % 4 + 1)).collect();
        rename(&mut out, &to);
        out
    };
    let swapped = |m: &Mesh, k: usize| {
        let mut out = turn(m, k);
        rename(&mut out, &[(1, 2), (2, 1)]);
        out
    };
    let mut m;
    let named: Vec<&str>;
    let single = ["TOP_RIGHT", "TOP_LEFT", "BOTTOM_LEFT", "BOTTOM_RIGHT"];
    if let Some(k) = single.iter().position(|s| *s == portion) {
        m = turn(&quarter, k);
        let mut own: Vec<&str> = (0..4).map(|i| names[(i + k) % 4]).collect();
        if !square {
            own.truncate(2);
            own.push("outer");
        }
        named = own;
    } else if square {
        let (a, b, here, there) = match portion.as_str() {
            "RIGHT_HALF" => (0, 3, 2, 4),
            "LEFT_HALF" => (2, 1, 4, 2),
            "BOTTOM_HALF" => (3, 2, 1, 3),
            _ => (0, 1, 1, 3),
        };
        m = turned(&quarter, a);
        join(&mut m, &turned(&quarter, b), here, there)?;
        if portion == "FULL" {
            let below = turned(&m, 2);
            join(&mut m, &below, 2, 4)?;
        }
        named = names.to_vec();
    } else {
        (m, named) = match portion.as_str() {
            "RIGHT_HALF" => {
                let mut m = quarter.clone();
                join(&mut m, &swapped(&quarter, 3), 2, 2)?;
                rename(&mut m, &[(3, 2)]);
                (m, vec!["left", "outer"])
            }
            "LEFT_HALF" | "BOTTOM_HALF" => {
                let left = portion == "LEFT_HALF";
                let (a, b) = if left { (2, 1) } else { (3, 2) };
                let mut m = swapped(&quarter, a);
                join(&mut m, &turn(&quarter, b), 1, 1)?;
                rename(&mut m, &[(2, 1), (3, 2)]);
                (m, vec![if left { "right" } else { "top" }, "outer"])
            }
            _ => {
                let mut m = quarter.clone();
                join(&mut m, &swapped(&quarter, 1), 1, 1)?;
                if portion == "FULL" {
                    let below = turn(&m, 2);
                    join(&mut m, &below, 2, 2)?;
                    rename(&mut m, &[(3, 1)]);
                    (m, vec!["outer"])
                } else {
                    rename(&mut m, &[(2, 1), (3, 2)]);
                    (m, vec!["bottom", "outer"])
                }
            }
        };
    }
    let prefix = p.str("boundary_name_prefix")?;
    m.boundary_names = (1..)
        .zip(named.iter().map(|n| format!("{prefix}{n}")))
        .collect();
    modify::smooth(&mut m, p.uint("smoothing_max_it")?);
    let blocks = p.strs("subdomain_name");
    if p.is_set("subdomain_name") {
        if blocks.len() != count {
            return Err(p.err("subdomain_name", format_args!("Parameter (size: {}) must be the same size as the number of rings (= {}) +1 if the outer square is created", blocks.len(), count - usize::from(square))));
        }
        m.block_names = (1..).zip(blocks).collect();
    }
    Ok(m)
}

fn element(p: &InputParameters, m: &mut Mesh) -> Result<()> {
    let name = p.option("elem_type")?;
    let name = name.split('=').next().unwrap_or_default();
    let t = ElemType::parse(name).ok_or_else(|| {
        let text = format!("elements of type {name} are not ported yet");
        Error::not_ported(text).at(p.loc_of("elem_type"))
    })?;
    let first = m.n_nodes() as u32;
    let new = points(p, "nodal_positions")?;
    let mut conn = Vec::new();
    for i in p.ints("element_connectivity")? {
        if i < 0 || i as usize >= new.len() {
            let text = format_args!("there is no node {i} in 'nodal_positions'");
            return Err(p.err("element_connectivity", text));
        }
        conn.push(first + i as u32);
    }
    if conn.len() < t.n_nodes() {
        let text = format_args!("an element of type {name} has {} nodes", t.n_nodes());
        return Err(p.err("element_connectivity", text));
    }
    m.nodes.extend(new);
    m.keeps_numbers = true;
    let block = p.int("subdomain_id")? as i32;
    let e = m.n_elems() as u32;
    m.add_elem(t, &conn[..t.n_nodes()], block);
    m.dim = m.dim.max(t.dim());
    if let Some(n) = p.get("subdomain_name") {
        m.block_names.insert(block, n.to_string());
    }
    if p.bool("create_sidesets")? {
        for s in 0..t.n_sides() {
            m.side_sets.entry(s as i32).or_default().push((e, s as u8));
        }
    }
    Ok(())
}

fn lower(p: &InputParameters, m: &mut Mesh) -> Result<()> {
    let block = match p.is_set("new_block_id") {
        true => p.int("new_block_id")? as i32,
        false => next_block(m),
    };
    let present = used(m);
    let mut sides = BTreeSet::new();
    for n in p.strs("sidesets") {
        let Some(id) = m.boundary_id(&n).filter(|b| present.contains(b)) else {
            let list: Vec<String> = (present.iter())
                .map(|b| {
                    let name = m.boundary_names.get(b).map_or("", String::as_str);
                    format!("{name} ({b})")
                })
                .collect();
            return Err(p.err(
                "sidesets",
                format_args!(
                    "The sideset '{n}' was not found within the mesh\nBoundaries in the mesh: {}",
                    list.join(", ")
                ),
            ));
        };
        sides.extend(m.side_sets.get(&id).into_iter().flatten().copied());
    }
    for (e, s) in sides {
        let nodes = m.side_nodes(e as usize, s as usize);
        m.parents.insert(m.n_elems() as u32, e);
        m.add_elem(m.types[e as usize].side_type(s as usize), &nodes, block);
    }
    if let Some(n) = p.get("new_block_name") {
        m.block_names.insert(block, n.to_string());
    }
    Ok(())
}

fn blocks_only(p: &InputParameters, m: &Mesh) -> Result<Mesh> {
    let param = "target_blocks";
    let known = m.blocks();
    let mut ids = Vec::new();
    for n in p.strs(param) {
        let Some(b) = m.block_id(&n).filter(|b| known.contains(b)) else {
            let text = format_args!("The target_block '{n}' was not found within the mesh.");
            return Err(p.err(param, text));
        };
        if ids.contains(&b) {
            let text = format_args!("The block '{n}' is listed more than once.");
            return Err(p.err(param, text));
        }
        ids.push(b);
    }
    let mut out = Mesh::new(0);
    let mut to: BTreeMap<u32, u32> = BTreeMap::new();
    let mut from = Vec::new();
    for b in ids {
        for e in (0..m.n_elems()).filter(|&e| m.subdomain[e] == b) {
            let mut conn = Vec::new();
            for &n in m.elem(e) {
                conn.push(*to.entry(n).or_insert_with(|| {
                    out.nodes.push(m.nodes[n as usize]);
                    out.nodes.len() as u32 - 1
                }));
            }
            out.add_elem(m.types[e], &conn, b);
            from.push(e);
            out.dim = out.dim.max(m.types[e].dim());
        }
        if let Some(n) = m.block_names.get(&b) {
            out.block_names.insert(b, n.clone());
        }
    }
    out.inherit(m, 0, from.into_iter());
    Ok(out)
}

fn all_normals(p: &InputParameters, m: &mut Mesh) -> Result<()> {
    let mut f = filter(p, m, ("included_subdomains", "included_neighbors"), &[])?;
    if f.neighbors.is_some() {
        return Err(p.err("included_neighbors", "External sides dont have neighbors"));
    }
    f.only_external = true;
    let nb = m.neighbors();
    let taken = used(m);
    let mut free = (1..).filter(|i| !taken.contains(i));
    let mut known: Vec<(i32, Point, BTreeSet<u32>, Vec<(u32, u8)>)> = Vec::new();
    for (e, others) in nb.iter().enumerate() {
        for s in 0..others.len() {
            let n = modify::outward_normal(m, e, s);
            let close = |k: &Point| 1.0 - (0..3).map(|i| n[i] * k[i]).sum::<f64>() <= 1e-5;
            let i = known.iter().position(|k| close(&k.1)).unwrap_or_else(|| {
                let id = free.next().unwrap_or(i32::MAX);
                known.push((id, n, BTreeSet::new(), Vec::new()));
                known.len() - 1
            });
            let (_, _, seen, sides) = &mut known[i];
            sides.extend(f.flood(m, &nb, e as u32, (n, 0.1), true, seen));
        }
    }
    for (id, _, _, sides) in known {
        if !sides.is_empty() {
            assign(p, m, sides, &[id.to_string()])?;
            m.boundary_names.remove(&id);
        }
    }
    Ok(())
}

fn convert(p: &InputParameters, m: &Mesh) -> Result<Mesh> {
    use ElemType::*;
    let kind = p.option("conversion_type")?;
    Ok(match kind.as_str() {
        "FIRST_ORDER" => modify::reduce(m, ElemType::linear),
        "SECOND_ORDER_NONFULL" => modify::reduce(&modify::second_order(m), |t| match t {
            Quad9 => Quad8,
            Hex27 => Hex20,
            Prism18 => Prism15,
            Pyramid14 => Pyramid13,
            t => t,
        }),
        "COMPLETE_ORDER"
            if m.types
                .iter()
                .any(|t| t.n_vertices() == 3 || t.linear() == Tet4) =>
        {
            let text = "elements of type TRI7 and TET14 are not ported yet";
            return Err(Error::not_ported(text).at(p.loc_of("conversion_type")));
        }
        _ => modify::second_order(m),
    })
}

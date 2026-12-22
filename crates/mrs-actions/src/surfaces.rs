// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Mesh generators that divide and orient surfaces, repair meshes, join a mesh with itself and
//! choose elements by their distance to something else.

use crate::Reader;
use crate::extruding::{cross, dot, norm, sub, times, unit};
use crate::generators::source;
use crate::joining::merge_names;
use crate::mesh::input;
use crate::reshaping::delete;
use mrs_core::{Error, Result};
use mrs_fe::{ElemLocator, QpGeom, Table};
use mrs_mesh::{self as modify, ClosedSurface, ElemType, Mesh, Point, Stitch};
use mrs_params::{InputParameters, Ty};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

pub(crate) const CLASSES: [&str; 11] = [
    "PlaneDeletionGenerator",
    "DeleteElementsNearMeshGenerator",
    "NodeSetsFromSideSetsGenerator",
    "SideSetsFromNodeSetsGenerator",
    "OrientedSubdomainBoundingBoxGenerator",
    "BoundaryLayerSubdomainGenerator",
    "StitchBoundaryMeshGenerator",
    "SurfaceSubdomainsFromAllNormalsGenerator",
    "OrientSurfaceMeshGenerator",
    "MeshRepairGenerator",
    "ManifoldSubdomainGenerator",
];
const ORDERS: &str = "AUTO CONSTANT FIRST SECOND THIRD FOURTH FIFTH SIXTH SEVENTH EIGHTH NINTH TENTH ELEVENTH TWELFTH THIRTEENTH FOURTEENTH FIFTEENTH SIXTEENTH SEVENTEENTH EIGHTTEENTH NINTEENTH TWENTIETH";

pub(crate) fn schema(class: &str) -> Option<InputParameters> {
    let deletion = || {
        input()
            .opt(
                "new_boundary",
                Ty::Str,
                "optional boundary name to assign to the cut surface",
            )
            .def(
                "delete_exteriors",
                Ty::Bool,
                true,
                "Whether to delete lower-d elements whose interior parents are deleted",
            )
    };
    // `SurfaceMeshGeneratorBase`
    let surface = |normal: &'static str, size: &'static str| {
        input()
            .opt("included_subdomains", Ty::Strs, "A set of subdomain names or ids an element has to be previously a part of to be considered for modification.")
            .def(normal, Ty::Point, "0 0 0", "If supplied, only surface (2D) elements with normal equal to this, up to normal_tol, will be considered for modification")
            .def("normal_tol", Ty::Real, 0.1, "Surface elements are only added if face_normal.normal_hat >= 1 - normal_tol, where normal_hat = normal/|normal|.")
            .range("normal_tol", "normal_tol>=0 & normal_tol<=2")
            .def("fixed_normal", Ty::Bool, false, "Whether to move the normal vector as we paint/flood the geometry, or keep it fixed from the first element we started painting with")
            .def("check_painted_neighbor_normals", Ty::Bool, false, "When examining the normal of a 2D element and comparing to the 'painting' normal, also check if the element neighbors in the 'painted' subdomain have a closer normal and accept the element into the new subdomain if so")
            .def("flipped_normal_tol", Ty::Real, 0.1, "If 'consider_flipped_normals' is true, surface elements are also added if -1 * face_normal.normal_hat >= 1 - normal_tol, where normal_hat = normal/|normal|")
            .range("flipped_normal_tol", "flipped_normal_tol>=0 & flipped_normal_tol<=2")
            .def("consider_flipped_normals", Ty::Bool, normal != "normal", "Whether to allow for surface elements to be considered when their normal is flipped with regard to the neighbor element we are painting from. A specific tolerance may be specified for these flipped normals using the 'flipped_normal_tol'.")
            .opt(size, Ty::Reals, "Maximum distance between element centroids (using a vertex average approximation) when painting/flooding the geometry. 0 means not applying a distance constraint, a single value in the vector is applied to all elements, multiple values can be specified for each 'included_subdomains'")
            .def("flood_elements_once", Ty::Bool, false, "Whether to consider elements only once when painting/flooding the geometry")
            .def("flood_max_recursion", Ty::Uint, 100000, "Max number of recursions when flooding. Once this number is reached, the propagation is stopped until enough calls have returned")
    };
    Some(match class {
        "PlaneDeletionGenerator" => deletion()
            .req("point", Ty::Point, "The point that defines the plane")
            .req("normal", Ty::Point, "The normal that defines the plane"),
        "DeleteElementsNearMeshGenerator" => deletion()
            .def("blocks_included", Ty::Strs, "", "Subdomains from the input mesh that may have their elements deleted if they are close to the proximity mesh")
            .req("proximity_mesh", Ty::Str, "Mesh providing the deletion criterion")
            .req("distance", Ty::Real, "The distance from the centroid of elements in the 'input' mesh to elements in the 'proximity_mesh' under which they are marked for deletion")
            .range("distance", "distance>0")
            .def("side_order", Ty::Enum(ORDERS), "CONSTANT", "Order of the face quadrature used to find the nearest face in the 'proximity_mesh'. Default is CONSTANT"),
        "NodeSetsFromSideSetsGenerator" => input(),
        "SideSetsFromNodeSetsGenerator" => input().opt("nodesets_to_convert", Ty::Strs, "If specified, list of nodesets to convert. If not specified, all nodesets are converted"),
        "OrientedSubdomainBoundingBoxGenerator" => input()
            .req("center", Ty::Point, "The center (many people spell this 'center') of the box.")
            .req("width", Ty::Real, "The width of the box")
            .req("length", Ty::Real, "The length of the box")
            .req("height", Ty::Real, "The height of the box")
            .req("width_direction", Ty::Point, "The direction along which the width is oriented.")
            .req("length_direction", Ty::Point, "The direction along which the length is oriented (must be perpendicular to width_direction).")
            .req("block_id", Ty::Int, "Subdomain id to set for inside/outside the bounding box")
            .def("location", Ty::Enum("INSIDE OUTSIDE"), "INSIDE", "Control of where the subdomain id is to be set"),
        "BoundaryLayerSubdomainGenerator" => input()
            .req("block_name", Ty::Str, "Subdomain name to set for inside/outside the bounding box (optional)")
            // not used upstream either
            .ignored(&["block_id"])
            .def("include_nodesets", Ty::Bool, false, "Whether to include nodesets in the boundaries. Nodesets are not sided so elements on both sides of the nodesets will be included")
            .req("boundaries", Ty::Strs, "Boundaries to add the layer next to"),
        "StitchBoundaryMeshGenerator" => input()
            .def("stitching_hmin_tolerance_factor", Ty::Real, 1e-6, "Factor multiplied by the elements hmin to form a tolerance to use when stitching nodes")
            .def("clear_stitched_boundary_ids", Ty::Bool, true, "Whether or not to clear the stitched boundary IDs")
            .req("stitch_boundaries_pair", Ty::Str, "Pair of boundaries to be stitched together.")
            .def("algorithm", Ty::Enum("BINARY EXHAUSTIVE"), "BINARY", "Control the use of binary search for the nodes of the stitched surfaces.")
            .ignored(&["verbose_stitching"]),
        "SurfaceSubdomainsFromAllNormalsGenerator" => surface("normal", "max_subdomain_size_centroids")
            .def("flip_inverted_normals", Ty::Bool, false, "Whether to flip the elements with inverted normals")
            .def("contiguous_assignments_only", Ty::Bool, false, "Whether to only group elements in a subdomain using the 'flooding' algorithm. Note: this also sets 'flood_elements_once' to true if the user did not explicitly pass false.")
            .def("select_max_neighbor_element_subdomains", Ty::Bool, false, "Whether to perform a final subdomain assignment phase where each element is assigned to the subdomain that holds the most neighbors of the element with a similar normal.")
            .def("separate_elements_connected_by_a_single_node", Ty::Bool, false, "Whether to perform a final subdomain assignment phase where any element that is not connected to other elements from the same subdomain is re-assigned to either the subdomain that all side neighbor elements belong to, or a new subdomain if there is no such subdomain including all its side neighbors."),
        "OrientSurfaceMeshGenerator" => surface("normal_to_align_with", "max_paint_size_centroids")
            .opt("element_ids_to_flood_from", Ty::Ints, "IDs of elements to start flooding and changing the subdomains from"),
        "ManifoldSubdomainGenerator" => input()
            .req("manifold", Ty::Str, "The mesh defining a closed manifold.")
            .req("block_id", Ty::Int, "Subdomain id to assign.")
            .opt("block_name", Ty::Str, "Optional subdomain name to assign.")
            .def("location", Ty::Enum("INSIDE OUTSIDE"), "INSIDE", "Control whether the manifold interior or exterior is tagged.")
            .opt("restricted_subdomains", Ty::Strs, "Only reset subdomain ID for given subdomains.")
            .def("surface_tolerance", Ty::Real, 1e-10, "Absolute geometric tolerance used for manifold validation and near-surface classification. Choose this relative to the STL length scale and expected coordinate noise.")
            .range("surface_tolerance", "surface_tolerance>0"),
        "MeshRepairGenerator" => source()
            .req("input", Ty::Str, "Name of the mesh generator providing the mesh")
            .def("fix_node_overlap", Ty::Bool, false, "Whether to merge overlapping nodes")
            .def("node_overlap_tol", Ty::Real, 1e-8, "Absolute tolerance for merging overlapping nodes")
            .def("fix_elements_orientation", Ty::Bool, false, "Whether to flip elements with negative volumes")
            .def("separate_blocks_by_element_types", Ty::Bool, false, "Create new blocks if multiple element types are present in a block")
            .def("merge_boundary_ids_with_same_name", Ty::Bool, false, "Merge boundaries if they have the same name but different boundary IDs")
            .def("renumber_contiguously", Ty::Bool, false, "Whether to renumber the elements of the mesh so the numbering is contiguous")
            .def("split_nonconvex_polygons", Ty::Bool, false, "Split non-convex polygons to form convex ones"),
        _ => return None,
    })
}

pub(crate) fn run(r: &Reader, p: &InputParameters, inputs: Vec<Mesh>) -> Result<Mesh> {
    let mut inputs = inputs.into_iter();
    let mut m = inputs.next().unwrap_or_default();
    match p.class.as_str() {
        "PlaneDeletionGenerator" => {
            let (at, n) = (p.point("point")?, p.point("normal")?);
            if norm(n) == 0.0 {
                return Err(p.err("normal", "Normal vector must have a size!"));
            }
            let gone = (0..m.n_elems())
                .map(|e| {
                    let d = sub(m.centroid(e), at);
                    norm(d) == 0.0 || dot(d, n) > 0.0
                })
                .collect();
            return delete(p, &m, gone);
        }
        "DeleteElementsNearMeshGenerator" => {
            let gone = near_mesh(p, &m, &inputs.next().unwrap_or_default())?;
            return delete(p, &m, gone);
        }
        "NodeSetsFromSideSetsGenerator" => m.node_sets_from_side_sets(),
        "SideSetsFromNodeSetsGenerator" => {
            if !p.is_set("nodesets_to_convert") {
                modify::side_sets_from_node_sets(&mut m);
                return Ok(m);
            }
            let mut wanted = BTreeSet::new();
            for n in p.strs("nodesets_to_convert") {
                let id = m.boundary_id(&n);
                let text = format_args!("Nodeset '{n}' does not exist in the input mesh");
                wanted.insert(id.ok_or_else(|| p.err("nodesets_to_convert", text))?);
            }
            let (chosen, rest): (BTreeMap<_, _>, BTreeMap<_, _>) = std::mem::take(&mut m.node_sets)
                .into_iter()
                .partition(|(id, _)| wanted.contains(id));
            m.node_sets = chosen;
            modify::side_sets_from_node_sets(&mut m);
            m.node_sets.extend(rest);
        }
        "OrientedSubdomainBoundingBoxGenerator" => {
            let inside = turned_box(p)?;
            let (block, wanted) = (p.int("block_id")? as i32, p.option("location")? == "INSIDE");
            for e in 0..m.n_elems() {
                if inside(m.centroid(e)) == wanted {
                    m.subdomain[e] = block;
                }
            }
        }
        "BoundaryLayerSubdomainGenerator" => {
            let block = next_block(&m);
            let ids = m
                .resolve_boundaries(&p.strs("boundaries"))
                .map_err(|e| e.at(p.loc_of("boundaries")))?;
            let mut layer = BTreeSet::new();
            for id in &ids {
                let sides = m.side_sets.get(id).into_iter().flatten();
                layer.extend(sides.map(|&(e, _)| e as usize));
                if p.bool("include_nodesets")? {
                    let set: HashSet<u32> =
                        (m.node_sets.get(id).into_iter().flatten().copied()).collect();
                    let touches = |e: &usize| m.elem(*e).iter().any(|n| set.contains(n));
                    layer.extend((0..m.n_elems()).filter(touches));
                }
            }
            layer.into_iter().for_each(|e| m.subdomain[e] = block);
            m.block_names.insert(block, p.str("block_name")?);
        }
        "StitchBoundaryMeshGenerator" => stitch_itself(p, &mut m)?,
        "SurfaceSubdomainsFromAllNormalsGenerator" => {
            let mut f = Flood::new(r, p, &mut m, "normal", "max_subdomain_size_centroids")?;
            by_normals(&mut f)?;
        }
        "OrientSurfaceMeshGenerator" => {
            let mut f = Flood::new(
                r,
                p,
                &mut m,
                "normal_to_align_with",
                "max_paint_size_centroids",
            )?;
            align(&mut f)?;
        }
        "ManifoldSubdomainGenerator" => inside(p, &mut m, &inputs.next().unwrap_or_default())?,
        _ => repair(r, p, &mut m)?,
    }
    Ok(m)
}

/// Number of the block above all blocks (`MooseMeshUtils::getNextFreeSubdomainID`).
fn next_block(m: &Mesh) -> i32 {
    m.subdomain.iter().max().map_or(0, |b| b + 1)
}

/// `OrientedBoxInterface`.
fn turned_box(p: &InputParameters) -> Result<impl Fn(Point) -> bool + use<>> {
    let at = p.point("center")?;
    let half = [p.real("width")?, p.real("length")?, p.real("height")?].map(|x| 0.5 * x);
    let direction = |param: &str| -> Result<Point> {
        let v = p.point(param)?;
        if norm(v) == 0.0 {
            let text = format_args!("Length of {param} vector is zero in {}", p.name);
            return Err(p.obj_err(text));
        }
        Ok(times(1.0 / norm(v), v))
    };
    let (w, l) = (
        direction("width_direction")?,
        direction("length_direction")?,
    );
    if dot(w, l) > 1e-10 {
        return Err(p.obj_err(format_args!(
            "width_direction and length_direction are not perpendicular in {}",
            p.name
        )));
    }
    let axes = [w, l, cross(w, l)];
    Ok(move |x| (0..3).all(|k| dot(axes[k], sub(x, at)).abs() <= half[k]))
}

/// Elements with their middle or a node in the other mesh or closer to its surface than a
/// distance.
fn near_mesh(p: &InputParameters, m: &Mesh, other: &Mesh) -> Result<Vec<bool>> {
    let blocks = m
        .resolve_blocks(&p.strs("blocks_included"))
        .map_err(|e| e.at(p.loc_of("blocks_included")))?;
    let distance = p.real("distance")?;
    let order = p.option("side_order")?;
    let order = ORDERS.split(' ').position(|o| *o == order).unwrap_or(1);
    if order == 0 {
        return Err(
            Error::not_ported("the order AUTO is not ported yet").at(p.loc_of("side_order"))
        );
    }
    let mut surface: Vec<Point> = Vec::new();
    let mut g = QpGeom::default();
    for (e, sides) in other.neighbors().iter().enumerate() {
        let x: Vec<Point> = (other.elem(e).iter())
            .map(|&n| other.nodes[n as usize])
            .collect();
        for s in (0..sides.len()).filter(|&s| sides[s].is_none()) {
            Table::side(other.types[e], s, order - 1).reinit(&x, &mut g);
            surface.append(&mut g.xyz);
        }
    }
    surface.sort_by(|a, b| a[0].total_cmp(&b[0]));
    let grid = ElemLocator::new(other);
    let near = |x: Point| -> bool {
        let first = surface.partition_point(|q| q[0] < x[0] - distance);
        let mut row = surface[first..]
            .iter()
            .take_while(|q| q[0] <= x[0] + distance);
        row.any(|q| norm(sub(*q, x)) < distance) || grid.find(other, x, 1e-8).next().is_some()
    };
    let nodes: Vec<bool> = m.nodes.iter().map(|&x| near(x)).collect();
    Ok((0..m.n_elems())
        .map(|e| {
            (blocks.is_empty() || blocks.contains(&m.subdomain[e]))
                && (m.elem(e).iter().any(|&n| nodes[n as usize]) || near(m.centroid(e)))
        })
        .collect())
}

/// Gives the elements inside or outside of a closed surface a block.
fn inside(p: &InputParameters, m: &mut Mesh, surface: &Mesh) -> Result<()> {
    if m.dim != 3 {
        return Err(p.err("input", "Only 3D meshes are supported."));
    }
    if surface.types.iter().any(|t| t.dim() != 2) {
        return Err(p.err("manifold", "Only 2D meshes are supported."));
    }
    let param = "restricted_subdomains";
    let only = blocks_of(p, m, param)?;
    let surface = ClosedSurface::new(surface, p.real("surface_tolerance")?)
        .map_err(|e| e.at(p.loc_of("manifold")))?;
    let (block, wanted) = (p.int("block_id")? as i32, p.option("location")? == "INSIDE");
    for e in 0..m.n_elems() {
        if only.as_ref().is_none_or(|v| v.contains(&m.subdomain[e]))
            && surface.contains(m.centroid(e)) == wanted
        {
            m.subdomain[e] = block;
        }
    }
    if p.is_set("block_name") {
        m.block_names.insert(block, p.str("block_name")?);
    }
    Ok(())
}

/// Blocks that a parameter names, all of which must exist, if it is there.
fn blocks_of(p: &InputParameters, m: &Mesh, param: &str) -> Result<Option<Vec<i32>>> {
    if !p.is_set(param) {
        return Ok(None);
    }
    let present = m.blocks();
    let find = |n: &String| {
        let id = m.block_id(n).filter(|b| present.contains(b));
        let text = format_args!("The block '{n}' was not found in the mesh");
        id.ok_or_else(|| p.err(param, text))
    };
    p.strs(param)
        .iter()
        .map(find)
        .collect::<Result<_>>()
        .map(Some)
}

fn stitch_itself(p: &InputParameters, m: &mut Mesh) -> Result<()> {
    let param = "stitch_boundaries_pair";
    let pair = p.strs(param);
    let [a, b] = &pair[..] else {
        return Err(p.err(param, "Can only stitch two boundaries together."));
    };
    m.node_sets_from_side_sets();
    let find = |n: &String| {
        let text = format_args!("Boundary {n} doesn't exist on mesh '{}'", p.name);
        m.boundary_id(n).ok_or_else(|| p.err(param, text))
    };
    let (a, b) = (find(a)?, find(b)?);
    let how = Stitch {
        relative: match p.option("algorithm")?.as_str() {
            "BINARY" => None,
            _ => Some(p.real("stitching_hmin_tolerance_factor")?),
        },
        clear: p.bool("clear_stitched_boundary_ids")?,
        ..Default::default()
    };
    modify::stitch_surfaces(m, a, b, how).map_err(|e| e.at(p.loc_of(param)))?;
    Ok(())
}

/// `SurfaceMeshGeneratorBase`: spreads over neighbours while they satisfy the requirements.
struct Flood<'a> {
    p: &'a InputParameters,
    r: &'a Reader<'a>,
    m: &'a mut Mesh,
    near: Vec<Vec<Option<u32>>>,
    included: Option<Vec<i32>>,
    /// Given direction, of unit length.
    normal: Option<Point>,
    tol: f64,
    /// Tolerance for normals that point the other way, if these are allowed.
    flipped: Option<f64>,
    flip: bool,
    fixed: bool,
    painted: bool,
    once: bool,
    deepest: usize,
    /// Greatest distance to the first element, for the elements of each included block.
    reach: Option<Vec<f64>>,
    /// Blocks change only for `SurfaceSubdomainsFromAllNormalsGenerator`.
    assigns: bool,
    visited: HashMap<i32, HashSet<usize>>,
    done: HashSet<usize>,
    /// Normals of the elements as they are now.
    normals: Vec<Point>,
    centres: Vec<Point>,
}

impl<'a> Flood<'a> {
    fn new(
        r: &'a Reader,
        p: &'a InputParameters,
        m: &'a mut Mesh,
        normal: &str,
        size: &str,
    ) -> Result<Self> {
        let given = p.is_set(normal).then(|| p.point(normal)).transpose()?;
        let included = blocks_of(p, m, "included_subdomains")?;
        let mut reach = None;
        if p.is_set(size) {
            let mut v = p.reals(size)?;
            let count = included.as_ref().map_or(0, Vec::len);
            if v.len() != count && v.len() != 1 {
                return Err(p.err(size, "Maximum distance should be specified uniformly for all subdomains (1 value) or a value for each 'included_subdomains'"));
            }
            if v.len() == 1 {
                v = vec![v[0]; count.max(1)];
            } else {
                // zero stands for no limit
                v.iter_mut()
                    .filter(|x| **x <= 0.0)
                    .for_each(|x| *x = f64::MAX.powf(0.3));
            }
            reach = Some(v);
        }
        let orients = p.class == "OrientSurfaceMeshGenerator";
        let mut normals = vec![[0.0; 3]; m.n_elems()];
        for (e, n) in normals.iter_mut().enumerate() {
            if m.types[e].dim() != 2 {
                continue;
            }
            let v = [0, 1, 2].map(|k| m.nodes[m.elem(e)[k] as usize]);
            let c = cross(sub(v[0], v[1]), sub(v[0], v[2]));
            if norm(c) == 0.0 {
                let text = format!("Colinear nodes on element {e}, using 0 normal");
                r.warnings.borrow_mut().push(text);
            } else {
                *n = unit(c);
            }
        }
        Ok(Self {
            p,
            r,
            near: m.neighbors(),
            included,
            normal: given.map(unit),
            tol: p.real("normal_tol")?,
            flipped: match p.bool("consider_flipped_normals")? {
                true => Some(p.real("flipped_normal_tol")?),
                false => None,
            },
            flip: orients || p.bool("flip_inverted_normals")?,
            fixed: p.bool("fixed_normal")?,
            painted: p.bool("check_painted_neighbor_normals")?,
            once: p.bool("flood_elements_once")?,
            deepest: p.uint("flood_max_recursion")?,
            reach,
            assigns: !orients,
            visited: HashMap::new(),
            done: HashSet::new(),
            normals,
            centres: (0..m.n_elems()).map(|e| m.centroid(e)).collect(),
            m,
        })
    }

    fn is_included(&self, e: usize) -> bool {
        let block = self.m.subdomain[e];
        self.included.as_ref().is_none_or(|v| v.contains(&block))
    }

    /// `elementSatisfiesRequirements`: compares with a direction and with the first element.
    fn fits(&self, e: usize, direction: Point, first: usize) -> bool {
        if !self.is_included(e) {
            return false;
        }
        let cos = dot(direction, self.normals[e]);
        if 1.0 - cos > self.tol && self.flipped.is_none_or(|t| 1.0 + cos > t) {
            return false;
        }
        let Some(reach) = &self.reach else {
            return true;
        };
        let block = self.m.subdomain[e];
        let place = self.included.as_ref();
        let place = place.and_then(|v| v.iter().position(|b| *b == block));
        norm(sub(self.centres[e], self.centres[first])) <= reach[place.unwrap_or(0)]
    }

    fn neighbours(&self, e: usize) -> impl Iterator<Item = usize> + use<> {
        let v: Vec<usize> = self.near[e].iter().flatten().map(|&n| n as usize).collect();
        v.into_iter()
    }

    fn turn(&mut self, e: usize) {
        let sides = modify::flip(self.m, e);
        let old = self.near[e].clone();
        for (s, to) in sides.into_iter().enumerate() {
            self.near[e][to] = old[s];
        }
        self.normals[e] = times(-1.0, self.normals[e]);
    }

    /// Takes one element if it fits, and returns the direction to go on with.
    fn enter(&mut self, e: usize, base: Point, first: usize, block: i32) -> Option<Point> {
        if self.visited.get(&block).is_some_and(|v| v.contains(&e))
            || self.once && self.done.contains(&e)
            || !self.is_included(e)
        {
            return None;
        }
        self.visited.entry(block).or_default().insert(e);
        let painted = |f: &Self| {
            f.neighbours(e)
                .any(|o| f.m.subdomain[o] == block && f.fits(e, f.normals[o], first))
        };
        if !(self.fits(e, base, first) || self.painted && painted(self)) {
            return None;
        }
        if self.assigns {
            self.m.subdomain[e] = block;
        }
        self.done.insert(e);
        let mut own = self.normals[e];
        if self.flipped.is_some() && dot(base, own) < 0.0 {
            own = times(-1.0, own);
            if self.flip {
                self.turn(e);
            }
        }
        Some(if self.fixed { base } else { own })
    }

    /// Depth first, in the order of the sides, without recursion.
    fn flood(&mut self, e: usize, base: Point, first: usize, block: i32) {
        let Some(on) = self.enter(e, base, first, block) else {
            return;
        };
        let mut stack = vec![(e, 0, on)];
        while let Some((e, s, on)) = stack.last_mut() {
            let (e, side, on) = (*e, *s, *on);
            if side == self.near[e].len() {
                stack.pop();
                continue;
            }
            *s += 1;
            if stack.len() < self.deepest
                && let Some(o) = self.near[e][side]
                && let Some(next) = self.enter(o as usize, on, first, block)
            {
                stack.push((o as usize, 0, next));
            }
        }
    }
}

/// Key with the most votes, the last one of equals.
fn majority(votes: &BTreeMap<i32, usize>) -> Option<i32> {
    votes.iter().max_by_key(|(_, n)| **n).map(|(b, _)| *b)
}

fn by_normals(f: &mut Flood) -> Result<()> {
    let p = f.p;
    let contiguous = p.bool("contiguous_assignments_only")?;
    if contiguous && !p.is_set("flood_elements_once") {
        f.once = true;
    }
    // direction and first element of every new block
    let mut directions: BTreeMap<i32, Point> = BTreeMap::new();
    let mut firsts: HashMap<i32, usize> = HashMap::new();
    let mut lonely = 0;
    let flat: Vec<usize> = (0..f.m.n_elems())
        .filter(|&e| f.m.types[e].dim() == 2)
        .collect();
    for &e in &flat {
        if contiguous && f.neighbours(e).next().is_none() {
            lonely += 1;
            let text = format!("Element '{e}' has no neighbors");
            f.r.warnings.borrow_mut().push(text);
        }
        if !f.is_included(e) {
            continue;
        }
        let own = f.normals[e];
        let mut found = directions
            .iter()
            .find(|(b, n)| !contiguous && f.fits(e, **n, firsts[*b]))
            .map(|(b, n)| (*b, *n));
        if f.painted {
            let mut votes: BTreeMap<i32, usize> = BTreeMap::new();
            for o in f.neighbours(e) {
                if f.done.contains(&o) && f.fits(e, f.normals[o], o) {
                    *votes.entry(f.m.subdomain[o]).or_default() += 1;
                }
            }
            if found.is_none() {
                found = majority(&votes).map(|b| (b, own));
            }
        }
        if let Some(n) = f.normal
            && !f.fits(e, n, e)
        {
            continue;
        }
        let (block, mut direction) = found.unwrap_or_else(|| (next_block(f.m), own));
        if found.is_none() {
            directions.insert(block, own);
            firsts.insert(block, e);
        }
        if let Some(n) = f.normal {
            direction = n;
            directions.insert(block, n);
        }
        let first = firsts.get(&block).copied().unwrap_or(e);
        f.flood(e, direction, first, block);
    }
    if p.bool("select_max_neighbor_element_subdomains")? {
        for &e in &flat {
            let mut votes: BTreeMap<i32, usize> = BTreeMap::new();
            for o in f.neighbours(e) {
                let block = f.m.subdomain[o];
                let first = firsts.get(&block).copied().unwrap_or(e);
                if f.fits(e, f.normals[o], first) {
                    *votes.entry(block).or_default() += 1;
                }
            }
            if let Some(b) = majority(&votes) {
                f.m.subdomain[e] = b;
            }
        }
    }
    if p.bool("separate_elements_connected_by_a_single_node")? {
        for &e in &flat {
            let around: BTreeSet<i32> = f.neighbours(e).map(|o| f.m.subdomain[o]).collect();
            if !around.contains(&f.m.subdomain[e]) {
                f.m.subdomain[e] = match around.first() {
                    Some(&b) if around.len() == 1 => b,
                    _ => next_block(f.m),
                };
            }
        }
    }
    if contiguous && lonely > 0 {
        let text = format!("Several subdomains were created for neighborless elements: {lonely}");
        f.r.warnings.borrow_mut().push(text);
    }
    Ok(())
}

fn align(f: &mut Flood) -> Result<()> {
    let p = f.p;
    let from = "element_ids_to_flood_from";
    if p.is_set(from) {
        for id in p.ints(from)? {
            let e = usize::try_from(id).ok().filter(|&e| e < f.m.n_elems());
            let text = format_args!("there is no element {id}");
            let e = e.ok_or_else(|| p.err(from, text))?;
            if f.m.types[e].dim() == 2 {
                let direction = f.normal.unwrap_or(f.normals[e]);
                f.flood(e, direction, e, f.m.subdomain[e]);
            }
        }
        return Ok(());
    }
    let Some(n) = f.normal else {
        return Err(p.err("normal_to_align_with", "Either a 'normal_to_align_with' or 'element_ids_to_flood_from' must be specified to select the behavior of this mesh generator."));
    };
    let mut count = 0;
    for e in 0..f.m.n_elems() {
        if f.m.types[e].dim() == 2 && f.is_included(e) && dot(f.normals[e], n) < 0.0 {
            f.turn(e);
            count += 1;
        }
    }
    if count > 0 {
        println!("Flipped the orientation of {count} surface elements.");
    }
    Ok(())
}

fn repair(r: &Reader, p: &InputParameters, m: &mut Mesh) -> Result<()> {
    let on = |n: &str| p.bool(n);
    let polygons = on("split_nonconvex_polygons")?;
    let work = [
        on("fix_node_overlap")?,
        on("fix_elements_orientation")?,
        on("separate_blocks_by_element_types")?,
        on("merge_boundary_ids_with_same_name")?,
    ];
    if !work.contains(&true) && !polygons && !on("renumber_contiguously")? {
        return Err(p.obj_err("No specific item to fix. Are any of the parameters misspelled?"));
    }
    let [overlap, orientation, types, names] = work;
    if overlap {
        merge_nodes(m, p.real("node_overlap_tol")?);
    }
    if orientation {
        for e in 0..m.n_elems() {
            if inverted(m, e) {
                modify::flip(m, e);
            }
        }
    }
    if types {
        for b in m.blocks() {
            let mut of: BTreeMap<ElemType, Vec<usize>> = BTreeMap::new();
            for e in (0..m.n_elems()).filter(|&e| m.subdomain[e] == b) {
                of.entry(m.types[e]).or_default().push(e);
            }
            if of.len() < 2 {
                continue;
            }
            let old = m.block_names.get(&b).cloned().unwrap_or_default();
            for (new, (t, elems)) in (next_block(m)..).zip(of) {
                let kind = format!("{t:?}").to_uppercase();
                m.block_names.insert(new, format!("{old}_{kind}"));
                elems.into_iter().for_each(|e| m.subdomain[e] = new);
            }
        }
    }
    if names {
        merge_names(m);
    }
    if polygons {
        let text = "No C0 polygons in mesh: the polyon convexity fix did nothing";
        r.warnings.borrow_mut().push(text.into());
    }
    Ok(())
}

/// An element whose sides are numbered against its orientation. Surfaces in space have none.
fn inverted(m: &Mesh, e: usize) -> bool {
    let t = m.types[e];
    let c = m.centroid(e);
    let flat = m.elem(e).iter().all(|&n| m.nodes[n as usize][2] == 0.0);
    let mut size = 0.0;
    for s in 0..t.n_sides() {
        let v = t.side_vertices(s).iter();
        let v: Vec<Point> = v
            .map(|&i| sub(m.nodes[m.elem(e)[i as usize] as usize], c))
            .collect();
        size += match t.dim() {
            3 => (1..v.len() - 1)
                .map(|k| dot(v[0], cross(v[k], v[k + 1])))
                .sum(),
            2 if flat => cross(v[0], v[1])[2],
            _ => 0.0,
        };
    }
    size < 0.0
}

/// `MeshRepairGenerator::fixOverlappingNodes`.
fn merge_nodes(m: &mut Mesh, tol: f64) {
    let grid = ElemLocator::new(m);
    let mut to: Vec<u32> = (0..m.n_nodes() as u32).collect();
    let mut count = 0;
    let old = m.clone();
    for n in 0..m.n_nodes() {
        if to[n] != n as u32 {
            continue;
        }
        let x = m.nodes[n];
        for (e, ..) in grid.find(&old, x, 1e-6) {
            let range = m.offsets[e] as usize..m.offsets[e + 1] as usize;
            if m.conn[range.clone()].contains(&(n as u32)) {
                continue;
            }
            for i in range {
                let k = m.conn[i] as usize;
                let y = m.nodes[k];
                if (0..3).all(|j| (x[j] - y[j]).abs() <= tol) {
                    m.conn[i] = n as u32;
                    to[k] = n as u32;
                    count += 1;
                    match count {
                        1..10 => println!("Stitching nodes {x:?} and {y:?}"),
                        10 => println!("Node stitching will now proceed silently."),
                        _ => {}
                    }
                    break;
                }
            }
        }
    }
    println!("Number of overlapping nodes which got merged: {count}");
    // drops the nodes without elements
    *m = modify::delete_elements(m, &vec![false; m.n_elems()], None);
}

#[cfg(test)]
mod tests {
    use super::*;
    use mrs_mesh::{Box3, generate};

    /// Turning an element over keeps its points and sides and changes its orientation.
    #[test]
    fn a_flipped_element_is_inverted() {
        use ElemType::*;
        for t in [
            Tri3, Tri6, Quad4, Quad8, Quad9, Tet4, Tet10, Hex8, Hex20, Hex27, Prism6, Prism18,
            Pyramid5, Pyramid14,
        ] {
            let b = Box3 {
                dim: t.dim(),
                n: [2; 3],
                min: [0.0; 3],
                max: [1.0; 3],
                bias: [1.0; 3],
            };
            let old = generate(&b, t).unwrap();
            let mut m = old.clone();
            for e in 0..m.n_elems() {
                assert!(!inverted(&m, e), "{t:?}");
                modify::flip(&mut m, e);
                assert!(inverted(&m, e), "{t:?}");
            }
            for (id, set) in &old.side_sets {
                let at = |m: &Mesh, set: &[(u32, u8)]| -> Vec<[f64; 3]> {
                    let mut v: Vec<[f64; 3]> = (set.iter())
                        .map(|&(e, s)| m.side_centroid(e as usize, s as usize))
                        .map(|x| x.map(|x| (x * 1e9).round()))
                        .collect();
                    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
                    v
                };
                assert_eq!(at(&old, set), at(&m, &m.side_sets[id]), "{t:?}");
            }
            // middle nodes are still in the middle of their edges
            let mut g = QpGeom::default();
            for e in 0..m.n_elems() {
                modify::flip(&mut m, e);
                let x: Vec<[f64; 3]> = m.elem(e).iter().map(|&n| m.nodes[n as usize]).collect();
                assert!(Table::volume(t, 4).reinit(&x, &mut g), "{t:?}");
                assert_eq!(m.elem(e), old.elem(e));
            }
        }
    }
}

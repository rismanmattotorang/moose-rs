// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! `MeshDiagnosticsGenerator`: checks of a mesh that leave it as it is.

use crate::Reader;
use crate::extruding::{cross, dot, norm, sub};
use crate::generators::source;
use mrs_core::{Error, Result};
use mrs_fe::{ElemLocator, QpGeom, Table, geometric, inverse_map};
use mrs_mesh::{self as modify, ElemType, ElemType::*, Mesh, Point};
use mrs_params::{InputParameters, Ty};
use std::collections::{BTreeMap, BTreeSet, HashSet};
use std::ops::Bound::{Excluded, Unbounded};

pub(crate) const CLASS: &str = "MeshDiagnosticsGenerator";
const LEVELS: Ty = Ty::Enum("NO_CHECK INFO WARNING ERROR");
/// `libMesh::TOLERANCE`.
const TOLERANCE: f64 = 1e-6;
/// Tolerance of `MooseUtils::absoluteFuzzyEqual`.
const FUZZY: f64 = 1e-12;
const CHECKS: [(&str, &str); 13] = [
    (
        "examine_sidesets_orientation",
        "whether to check that sidesets are consistently oriented using neighbor subdomains. If a sideset is inconsistently oriented within a subdomain, this will not be detected",
    ),
    (
        "check_for_watertight_sidesets",
        "whether to check for external sides that are not assigned to any sidesets",
    ),
    (
        "check_for_watertight_nodesets",
        "whether to check for external nodes that are not assigned to any nodeset",
    ),
    (
        "examine_element_volumes",
        "whether to examine volume of the elements",
    ),
    (
        "examine_element_types",
        "whether to look for multiple element types in the same sub-domain",
    ),
    (
        "examine_element_overlap",
        "whether to find overlapping elements",
    ),
    (
        "examine_nonplanar_sides",
        "whether to check element sides are planar",
    ),
    (
        "examine_non_conformality",
        "whether to examine the conformality of elements in the mesh. Automatically turns on 'examine_nonconforming_faces' as well, unless specified otherwise.",
    ),
    (
        "examine_nonconforming_faces",
        "whether to check for element faces that border another element but do not match a neighbor face (for example a quad face abutting two triangle faces). Unlike 'examine_non_conformality', this does not require a hanging node.",
    ),
    (
        "search_for_adaptivity_nonconformality",
        "whether to check for non-conformality arising from adaptive mesh refinement",
    ),
    (
        "check_local_jacobian",
        "whether to check the local Jacobian for bad (non-positive) values",
    ),
    (
        "examine_non_matching_edges",
        "Whether to check if there are any intersecting edges",
    ),
    (
        "check_polygons",
        "Whether to check that all C0 polygons are convex",
    ),
];

pub(crate) fn schema() -> InputParameters {
    let p = source()
        .req("input", Ty::Str, "The mesh we want to diagnose")
        .def("boundaries_to_check", Ty::Strs, "", "Names boundaries that should form a watertight envelope around the mesh. Defaults to all the boundaries combined.")
        .def("watertight_check_blocks", Ty::Strs, "", "Blocks whose combined volume should form a watertight region for the sideset/nodeset checks. When set, only the envelope of these blocks is examined: the mesh-exterior sides and the internal sides bordering blocks outside this list are expected to be covered by sidesets/nodesets. Defaults to the whole mesh.")
        .def("minimum_element_volumes", Ty::Real, 1e-16, "minimum size for element volume")
        .def("maximum_element_volumes", Ty::Real, 1e16, "Maximum size for element volume")
        .def("intersection_tol", Ty::Real, TOLERANCE, "tolerence for intersecting edges")
        .def("nonconformal_tol", Ty::Real, TOLERANCE, "tolerance for element non-conformality")
        .def("log_length_limit", Ty::Uint, 10, "How many problematic element/nodes/sides/etc are explicitly reported on by each check");
    CHECKS
        .iter()
        .fold(p, |p, &(name, doc)| p.def(name, LEVELS, "NO_CHECK", doc))
}

/// Prints the first findings of one check and counts all.
struct Log {
    count: usize,
    limit: usize,
}

impl Log {
    fn add(&mut self, text: impl FnOnce() -> String) {
        if self.count < self.limit {
            println!("{}", text());
        } else if self.count == self.limit {
            println!("Maximum output reached, log is silenced");
        }
        self.count += 1;
    }
}

struct Checks<'a> {
    r: &'a Reader<'a>,
    p: &'a InputParameters,
    m: &'a Mesh,
    near: Vec<Vec<Option<u32>>>,
    /// Boundaries of every side that has one.
    on: BTreeMap<(u32, u8), Vec<i32>>,
    limit: usize,
}

pub(crate) fn run(r: &Reader, p: &InputParameters, m: &Mesh) -> Result<()> {
    let level = |name: &str| p.option(name);
    let off = |name: &str| Ok::<bool, Error>(level(name)? == "NO_CHECK");
    let sizes = p.is_set("minimum_element_volumes") || p.is_set("maximum_element_volumes");
    if sizes && off("examine_element_volumes")? {
        let text = "You must set this parameter to true to trigger element size checks";
        return Err(p.err("examine_element_volumes", text));
    }
    if p.is_set("nonconformal_tol") && off("examine_non_conformality")? {
        let text = "You must set this parameter to true to trigger mesh conformality check";
        return Err(p.err("examine_non_conformality", text));
    }
    let tight = !off("check_for_watertight_sidesets")? || !off("check_for_watertight_nodesets")?;
    if p.is_set("watertight_check_blocks") && !tight {
        return Err(p.err("watertight_check_blocks", "This parameter only applies to the watertight checks. You must turn on 'check_for_watertight_sidesets' or 'check_for_watertight_nodesets' to use it"));
    }
    let mut active = Vec::new();
    for (name, _) in CHECKS {
        if !off(name)? {
            active.push(name);
        }
    }
    if active.is_empty() {
        return Err(p.obj_err(
            "You need to turn on at least one diagnostic. Did you misspell a parameter?",
        ));
    }
    if active.contains(&"examine_non_conformality") && !p.is_set("examine_nonconforming_faces") {
        active.push("examine_nonconforming_faces");
    }
    let mut on: BTreeMap<_, Vec<i32>> = BTreeMap::new();
    for (&id, set) in &m.side_sets {
        set.iter().for_each(|s| on.entry(*s).or_default().push(id));
    }
    let c = Checks {
        r,
        p,
        m,
        near: m.neighbors(),
        on,
        limit: p.uint("log_length_limit")?,
    };
    let envelope = c.envelope()?;
    for (name, _) in CHECKS.iter().filter(|(n, _)| active.contains(n)) {
        match *name {
            "examine_sidesets_orientation" => c.orientation()?,
            "check_for_watertight_sidesets" => c.sides_covered(&envelope)?,
            "check_for_watertight_nodesets" => c.nodes_covered(&envelope)?,
            "examine_element_volumes" => c.volumes()?,
            "examine_element_types" => c.types()?,
            "examine_element_overlap" => c.overlap()?,
            "examine_nonplanar_sides" => c.planar()?,
            "examine_non_conformality" => c.conformal()?,
            "examine_nonconforming_faces" => c.faces()?,
            "search_for_adaptivity_nonconformality" => c.refined()?,
            "check_local_jacobian" => c.jacobians()?,
            "examine_non_matching_edges" => c.edges()?,
            _ => c.warn("No C0 polygons in geometry: polyon check did nothing"),
        }
    }
    Ok(())
}

/// What has to be covered by side sets or node sets.
struct Envelope {
    boundaries: Vec<i32>,
    blocks: Vec<i32>,
}

fn name_of(t: ElemType) -> String {
    format!("{t:?}").to_uppercase()
}

fn place(x: Point) -> String {
    format!("(x,y,z)=({:8}, {:8}, {:8})", x[0], x[1], x[2])
}

/// Applies `more` to every element of a growing set, in the order of their numbers. Additions
/// above the current element are visited too, as in a loop over a `std::set`.
fn grow(set: &mut BTreeSet<usize>, more: impl Fn(usize, &BTreeSet<usize>) -> Vec<usize>) {
    let mut at = set.first().copied();
    while let Some(e) = at {
        let new = more(e, set);
        set.extend(new);
        at = set.range((Excluded(e), Unbounded)).next().copied();
    }
}

impl Checks<'_> {
    fn log(&self) -> Log {
        Log {
            count: 0,
            limit: self.limit,
        }
    }
    fn warn(&self, text: &str) {
        self.r.warnings.borrow_mut().push(text.to_string());
    }

    /// Reports the outcome of a check at its level (`diagnosticsLog`).
    fn report(&self, check: &str, text: String, problem: bool) -> Result<()> {
        let mut level = self.p.option(check)?;
        if level == "NO_CHECK" {
            // the check of faces comes with the one of nodes
            level = self.p.option("examine_non_conformality")?;
        }
        match &level[..] {
            "WARNING" if problem => self.warn(&text),
            "ERROR" if problem => return Err(self.p.obj_err(text)),
            _ => println!("*** Info ***\n{text}\n"),
        }
        Ok(())
    }

    fn points(&self, e: usize) -> Vec<Point> {
        let at = |&n: &u32| self.m.nodes[n as usize];
        self.m.elem(e).iter().map(at).collect()
    }
    fn vertices(&self, e: usize) -> &[u32] {
        &self.m.elem(e)[..self.m.types[e].n_vertices()]
    }
    fn block(&self, b: i32) -> String {
        let name = self.m.block_names.get(&b).map_or("", |n| n);
        format!("{name} ({b})")
    }

    fn envelope(&self) -> Result<Envelope> {
        let mut boundaries = Vec::new();
        for n in self.p.strs("boundaries_to_check") {
            let id = self
                .m
                .boundary_id(&n)
                .filter(|b| self.m.side_sets.contains_key(b) || self.m.node_sets.contains_key(b));
            boundaries.push(id.ok_or_else(|| {
                let text = format_args!("User specified boundary_to_check '{n}' does not exist");
                self.p.obj_err(text)
            })?);
        }
        let present = self.m.blocks();
        let mut blocks = Vec::new();
        for n in self.p.strs("watertight_check_blocks") {
            let id = self.m.block_id(&n).filter(|b| present.contains(b));
            blocks.push(id.ok_or_else(|| {
                let text =
                    format_args!("User specified watertight_check_blocks '{n}' does not exist");
                self.p.obj_err(text)
            })?);
        }
        Ok(Envelope { boundaries, blocks })
    }

    /// Sides on the envelope, with whether each is on the outside of the mesh.
    fn outer(&self, by: &Envelope) -> Vec<(usize, usize, bool)> {
        let inside = |e: usize| by.blocks.is_empty() || by.blocks.contains(&self.m.subdomain[e]);
        let mut out = Vec::new();
        for e in (0..self.m.n_elems()).filter(|&e| inside(e)) {
            for (s, n) in self.near[e].iter().enumerate() {
                if n.is_none_or(|n| !inside(n as usize)) {
                    out.push((e, s, n.is_none()));
                }
            }
        }
        out
    }

    fn normal(&self, e: usize, s: usize) -> Point {
        let mut g = QpGeom::default();
        Table::side(self.m.types[e], s, 0).reinit(&self.points(e), &mut g);
        g.normals.first().copied().unwrap_or([0.0; 3])
    }

    fn orientation(&self) -> Result<()> {
        let check = "examine_sidesets_orientation";
        let none = [0u8; 0];
        for (&id, set) in &self.m.side_sets {
            let name = self.m.boundary_names.get(&id).map_or("", |n| n);
            let name = format!("{name} ({id})");
            let pairs: BTreeSet<(i32, i32)> = set
                .iter()
                .filter_map(|&(e, s)| {
                    let o = self.near[e as usize][s as usize]?;
                    let block = |e: u32| self.m.subdomain[e as usize];
                    Some((block(e), block(o)))
                })
                .collect();
            let flipped: Vec<String> = pairs
                .iter()
                .filter(|(a, b)| a != b && pairs.contains(&(*b, *a)))
                .map(|&(a, b)| format!(" [{}, {}]", self.block(a), self.block(b)))
                .collect();
            let text = match flipped.is_empty() {
                true => format!(
                    "Sideset {name} is consistently oriented with regards to the blocks it neighbors"
                ),
                false => format!(
                    "Inconsistent orientation of sideset {name} with regards to subdomain pairs{}",
                    flipped.concat()
                ),
            };
            self.report(check, text, !flipped.is_empty())?;
            let mut sides: BTreeMap<u32, Vec<u8>> = BTreeMap::new();
            set.iter()
                .for_each(|&(e, s)| sides.entry(e).or_default().push(s));
            let (mut log, mut steepest) = (self.log(), 0.0f64);
            for &(e, s) in set {
                let n = self.normal(e as usize, s as usize);
                for o in self.near[e as usize].iter().flatten() {
                    for &k in sides.get(o).map_or(&none[..], |v| v) {
                        let cos = dot(n, self.normal(*o as usize, k as usize));
                        if cos <= 0.0 {
                            steepest = steepest.max(cos.max(-1.0).acos());
                            log.add(|| format!("Side normals changed by more than pi/2 for sideset {name} between side {s} of element {e} and side {k} of neighbor element {o}"));
                        }
                    }
                }
            }
            let text = match log.count {
                0 => format!(
                    "Sideset {name} does not appear to have side-to-neighbor-side orientation flips. All neighbor sides normal differ by less than pi/2"
                ),
                _ => format!(
                    "Sideset {name} has two neighboring sides with a very large angle. Largest angle detected: {steepest:.6} rad ({:.6} degrees).",
                    steepest.to_degrees()
                ),
            };
            self.report(check, text, log.count > 0)?;
        }
        Ok(())
    }

    fn solid(&self, what: &str) -> Result<()> {
        if self.m.dim < 2 {
            let text = format_args!("The {what} check only works for 2D and 3D meshes");
            return Err(self.p.obj_err(text));
        }
        Ok(())
    }

    fn sides_covered(&self, by: &Envelope) -> Result<()> {
        self.solid("sideset")?;
        let (word, a) = if self.m.dim == 3 {
            ("face", "a")
        } else {
            ("edge", "an")
        };
        let mut log = self.log();
        for (e, s, outside) in self.outer(by) {
            let ids = self.on.get(&(e as u32, s as u8));
            let found = |ids: &Vec<i32>| {
                by.boundaries.is_empty() || ids.iter().any(|b| by.boundaries.contains(b))
            };
            if ids.is_some_and(found) {
                continue;
            }
            log.add(|| {
                let side = match outside {
                    true => format!("an external {word}"),
                    false => {
                        format!("{a} {word} bordering a block outside 'watertight_check_blocks'")
                    }
                };
                let set = ids.map_or("a sideset", |_| "one of the specified sidesets");
                format!("Element {e} contains {side} which has not been assigned to {set}")
            });
        }
        let text = match by.blocks.is_empty() {
            true => format!(
                "Number of external element {word}s that have not been assigned to a sideset: {}",
                log.count
            ),
            false => format!(
                "Number of element {word}s on the boundary of the checked blocks that have not been assigned to a sideset: {}",
                log.count
            ),
        };
        self.report("check_for_watertight_sidesets", text, log.count > 0)
    }

    fn nodes_covered(&self, by: &Envelope) -> Result<()> {
        self.solid("nodeset")?;
        let sets = |wanted: &dyn Fn(&i32) -> bool| -> HashSet<u32> {
            let sets = self.m.node_sets.iter().filter(|(id, _)| wanted(id));
            sets.flat_map(|(_, v)| v.iter().copied()).collect()
        };
        let any = sets(&|_| true);
        let given = sets(&|id| by.boundaries.is_empty() || by.boundaries.contains(id));
        let mut seen = HashSet::new();
        let mut log = self.log();
        for (e, s, _) in self.outer(by) {
            for n in self.m.side_nodes(e, s) {
                if given.contains(&n) || !seen.insert(n) {
                    continue;
                }
                log.add(|| {
                    let at = match by.blocks.is_empty() {
                        true => "is on an external boundary of the mesh",
                        false => "is on the boundary of the checked blocks",
                    };
                    let set = match any.contains(&n) {
                        true => "one of the specified nodesets",
                        false => "a nodeset",
                    };
                    format!("Node {n} {at}, but has not been assigned to {set}")
                });
            }
        }
        let place = match by.blocks.is_empty() {
            true => "external nodes",
            false => "nodes on the boundary of the checked blocks",
        };
        let text = format!(
            "Number of {place} that have not been assigned to a nodeset: {}",
            log.count
        );
        self.report("check_for_watertight_nodesets", text, log.count > 0)
    }

    fn volumes(&self) -> Result<()> {
        let check = "examine_element_volumes";
        let (min, max) = (
            self.p.real("minimum_element_volumes")?,
            self.p.real("maximum_element_volumes")?,
        );
        let (mut small, mut large) = (self.log(), self.log());
        for e in 0..self.m.n_elems() {
            let v = self.volume(e);
            let at = || format!("id {e} near point {}", place(self.m.centroid(e)));
            if v <= min {
                small.add(|| format!("Element with volume below threshold detected : \n{}", at()));
            }
            if v >= max {
                large.add(|| format!("Element with volume above threshold detected : \n{}", at()));
            }
        }
        let text = format!(
            "Number of elements below prescribed minimum volume : {}",
            small.count
        );
        self.report(check, text, small.count > 0)?;
        // volumes are sizes and have no sign
        self.report(
            check,
            "Number of elements with negative volume : 0".into(),
            false,
        )?;
        let text = format!(
            "Number of elements above prescribed maximum volume : {}",
            large.count
        );
        self.report(check, text, large.count > 0)
    }

    /// Size of an element. A flat or inverted element counts through its tetrahedra.
    fn volume(&self, e: usize) -> f64 {
        let t = self.m.types[e];
        let x = self.points(e);
        let mut g = QpGeom::default();
        if t.dim() == 0 {
            return 1.0;
        }
        if Table::volume(t, if t.is_linear() { 3 } else { 5 }).reinit(&x, &mut g) {
            return g.jxw.iter().sum();
        }
        let c = self.m.centroid(e);
        let mut total = [0.0; 3];
        let mut signed = 0.0;
        for s in 0..t.n_sides() {
            let v: Vec<Point> = (t.side_vertices(s).iter())
                .map(|&i| sub(x[i as usize], c))
                .collect();
            match t.dim() {
                3 => (1..v.len().saturating_sub(1))
                    .for_each(|k| signed += dot(v[0], cross(v[k], v[k + 1])) / 6.0),
                2 => {
                    let a = cross(v[0], v[1]);
                    (0..3).for_each(|k| total[k] += a[k] / 2.0);
                }
                _ => {}
            }
        }
        signed.abs() + norm(total)
    }

    fn types(&self) -> Result<()> {
        let mut of: BTreeMap<i32, BTreeSet<ElemType>> = BTreeMap::new();
        for (t, b) in self.m.types.iter().zip(&self.m.subdomain) {
            of.entry(*b).or_default().insert(*t);
        }
        for (b, types) in of {
            let names: Vec<String> = types.iter().map(|t| format!(" {}", name_of(*t))).collect();
            println!(
                "Element type in subdomain {} :{}",
                self.block(b),
                names.concat()
            );
            if types.len() > 1 {
                let text = format!("Two different element types in subdomain {b}");
                self.report("examine_element_types", text, true)?;
            }
        }
        Ok(())
    }

    fn overlap(&self) -> Result<()> {
        let check = "examine_element_overlap";
        let grid = ElemLocator::new(self.m);
        let tol = self.p.real("nonconformal_tol")?;
        let mut log = self.log();
        for &x in &self.m.nodes {
            for (e, c, _) in grid.find(self.m, x, 1e-8) {
                if inverse_map(self.m.types[e], &c, x, -tol).is_some() {
                    log.add(|| format!("Element overlap detected at : {}", place(x)));
                }
            }
        }
        let text = format!(
            "Number of elements overlapping (node-based heuristics): {}",
            log.count
        );
        self.report(check, text, log.count > 0)?;
        let mut log = self.log();
        for e in 0..self.m.n_elems() {
            let x = self.m.centroid(e);
            if grid.find(self.m, x, 1e-8).count() > 1 {
                log.add(|| {
                    format!(
                        "Element overlap detected with element : {e} near point {}",
                        place(x)
                    )
                });
            }
        }
        let text = format!(
            "Number of elements overlapping (centroid-based heuristics): {}",
            log.count
        );
        self.report(check, text, log.count > 0)
    }

    fn planar(&self) -> Result<()> {
        let mut log = self.log();
        for e in 0..self.m.n_elems() {
            for s in 0..self.m.types[e].n_sides() {
                let v = self.m.side_nodes(e, s);
                let x: Vec<Point> = v.iter().map(|&n| self.m.nodes[n as usize]).collect();
                if x.len() <= 3 {
                    continue;
                }
                let v1 = sub(x[0], x[1]);
                let straight = |v: &Point| (dot(v1, *v) - norm(v1) * norm(*v)).abs() <= FUZZY;
                let Some(v2) = x[2..].iter().map(|p| sub(x[0], *p)).find(|v| !straight(v)) else {
                    continue;
                };
                let n = cross(v2, v1);
                if x[3..].iter().any(|p| dot(n, sub(x[0], *p)).abs() > FUZZY) {
                    log.add(|| format!("Nonplanar side detected for side {s} of element :{e}"));
                }
            }
        }
        let text = format!("Number of non-planar element sides detected: {}", log.count);
        self.report("examine_nonplanar_sides", text, log.count > 0)
    }

    fn conformal(&self) -> Result<()> {
        let grid = ElemLocator::new(self.m);
        let tol = self.p.real("nonconformal_tol")?;
        let mut log = self.log();
        for &x in &self.m.nodes {
            for (_, c, _) in grid.find(self.m, x, tol) {
                if !c.iter().any(|p| norm(sub(*p, x)) <= TOLERANCE) {
                    log.add(|| format!("Non-conformality detected at  : {}", place(x)));
                }
            }
        }
        let text = format!("Number of non-conformal nodes: {}", log.count);
        self.report("examine_non_conformality", text, log.count > 0)
    }

    fn faces(&self) -> Result<()> {
        let grid = ElemLocator::new(self.m);
        let mut log = self.log();
        for e in 0..self.m.n_elems() {
            let c = self.m.centroid(e);
            for s in (0..self.near[e].len()).filter(|&s| self.near[e][s].is_none()) {
                let x = self.m.side_centroid(e, s);
                let probe = std::array::from_fn(|k| x[k] + 0.01 * (x[k] - c[k]));
                if grid.find(self.m, probe, 1e-8).any(|(o, ..)| o != e) {
                    log.add(|| format!("Non-conforming element face (borders another cell but matches no neighbor element across the face) on element {e} side {s} near {}", place(x)));
                }
            }
        }
        let text = format!(
            "Number of non-conforming element faces (border another cell but match no neighbor element across the face): {}",
            log.count
        );
        self.report("examine_nonconforming_faces", text, log.count > 0)
    }

    fn jacobians(&self) -> Result<()> {
        let check = "check_local_jacobian";
        let mut g = QpGeom::default();
        let mut log = self.log();
        let solid = |e: &usize| self.m.types[*e].dim() > 0;
        for e in (0..self.m.n_elems()).filter(solid) {
            if !Table::volume(self.m.types[e], 5).reinit(&self.points(e), &mut g) {
                log.add(|| {
                    let at = place(self.m.centroid(e));
                    format!("Bad Jacobian found in element {e} near point {at}")
                });
            }
        }
        let text = format!("Number of elements with a bad Jacobian: {}", log.count);
        self.report(check, text, log.count > 0)?;
        let mut log = self.log();
        for e in (0..self.m.n_elems()).filter(solid) {
            let x = self.points(e);
            for s in 0..self.m.types[e].n_sides() {
                if !Table::side(self.m.types[e], s, 5).reinit(&x, &mut g) {
                    log.add(|| {
                        let at = place(self.m.centroid(e));
                        format!("Bad Jacobian found in side {s} of element{e} near point {at}")
                    });
                }
            }
        }
        let text = format!("Number of element sides with bad Jacobians: {}", log.count);
        self.report(check, text, log.count > 0)
    }

    fn edges(&self) -> Result<()> {
        if self.m.dim != 3 {
            self.warn("The edge intersection algorithm only works with 3D meshes. 'examine_non_matching_edges' is skipped");
            return Ok(());
        }
        let tol = self.p.real("intersection_tol")?;
        let edges_of = |e: usize| -> BTreeSet<(u32, u32)> {
            let t = self.m.types[e];
            let mut out = BTreeSet::new();
            for s in 0..t.n_sides() {
                let v = t.side_vertices(s);
                for (k, &a) in v.iter().enumerate() {
                    let b = v[(k + 1) % v.len()];
                    let (a, b) = (self.m.elem(e)[a as usize], self.m.elem(e)[b as usize]);
                    out.insert((a.min(b), a.max(b)));
                }
            }
            out
        };
        let grid = ElemLocator::new(self.m);
        let mut found: HashSet<[u32; 4]> = HashSet::new();
        let mut log = self.log();
        let mut curved = false;
        for e in 0..self.m.n_elems() {
            if !self.m.types[e].is_linear() {
                if !curved {
                    println!(
                        "Element {e} is a {}.\nThe edge intersection check only works for EDGE2 elements.\nThis message will not be output again",
                        name_of(self.m.types[e])
                    );
                }
                curved = true;
                continue;
            }
            let mut others: BTreeSet<usize> = BTreeSet::new();
            for x in self.points(e) {
                others.extend(grid.find(self.m, x, 1e-8).map(|f| f.0));
            }
            let own = edges_of(e);
            for o in others.range((Excluded(e), Unbounded)) {
                if !self.m.types[*o].is_linear() {
                    continue;
                }
                for (&(a, b), (c, d)) in own
                    .iter()
                    .flat_map(|x| edges_of(*o).into_iter().map(move |y| (x, y)))
                {
                    let mut key = [a, b, c, d];
                    key.sort_unstable();
                    let x = [a, b, c, d].map(|n| self.m.nodes[n as usize]);
                    if found.contains(&key) {
                        continue;
                    }
                    if let Some(at) = crossing(x, tol) {
                        found.insert(key);
                        // both edges count
                        log.count += 1;
                        log.add(|| format!("Intersecting edges found between elements {e} and {o} near point ({:.6}, {:.6}, {:.6})", at[0], at[1], at[2]));
                    }
                }
            }
        }
        let text = format!("Number of intersecting element edges: {}", log.count);
        self.report("examine_non_matching_edges", text, log.count > 0)
    }

    /// Hanging nodes whose fine elements could be the children of a coarser element
    /// (`checkNonConformalMeshFromAdaptivity`).
    fn refined(&self) -> Result<()> {
        let grid = ElemLocator::new(self.m);
        let tol = self.p.real("nonconformal_tol")?;
        let mut around: Vec<Vec<usize>> = vec![Vec::new(); self.m.n_nodes()];
        for e in 0..self.m.n_elems() {
            for &n in self.vertices(e) {
                around[n as usize].push(e);
            }
        }
        let mut log = self.log();
        for (n, fine) in around.iter().enumerate() {
            let x = self.m.nodes[n];
            let all: Vec<usize> = grid.find(self.m, x, tol).map(|f| f.0).collect();
            let has = |e: &usize| self.m.elem(*e).contains(&(n as u32));
            let coarse: Vec<usize> = all.iter().copied().filter(|e| !has(e)).collect();
            let Some(&first) = fine.first() else {
                continue;
            };
            // a node in the middle of an edge of another element does not count
            if fine.len() == all.len() || coarse.is_empty() {
                continue;
            }
            let kind = self.m.types[first].linear();
            let right = match kind {
                Quad4 => fine.len() == 2,
                Hex8 => fine.len() == 4,
                Tri3 => fine.len() == 3,
                Tet4 => fine.len().is_multiple_of(2),
                _ => {
                    println!(
                        "*** Info ***\nUnsupported element type {}. Skipping detection for this node and all future nodes near only this element type\n",
                        name_of(self.m.types[first])
                    );
                    continue;
                }
            };
            if !right || kind != Tet4 && coarse.len() > 1 {
                continue;
            }
            let merged = match kind {
                Tri3 => self.triangle(n as u32, fine, tol),
                Tet4 => self.tetrahedron(n as u32, fine, &coarse, tol)?,
                _ => self.block_of_elements(n as u32, fine, &around, tol),
            };
            if let Some(parts) = merged {
                log.add(|| {
                    let ids: Vec<String> = parts.iter().map(|e| e.to_string()).collect();
                    format!("Detected non-conformality likely created by AMR near{}{} elements that could be merged into a coarse element:\n{}", place(x), name_of(self.m.types[first]), ids.join(" "))
                });
            }
        }
        let text = format!(
            "Number of non-conformal nodes likely due to mesh refinement detected by heuristic: {}",
            log.count
        );
        self.report("search_for_adaptivity_nonconformality", text, log.count > 0)
    }

    fn at(&self, e: usize, x: Point, tol: f64) -> bool {
        let c = self.m.centroid(e);
        (0..3).all(|k| (c[k] - x[k]).abs() <= tol)
    }

    /// The four quadrilaterals or eight hexahedra around the node opposite a hanging node, if
    /// they are the children of one element.
    fn block_of_elements(
        &self,
        n: u32,
        fine: &[usize],
        around: &[Vec<usize>],
        tol: f64,
    ) -> Option<Vec<usize>> {
        let hex = self.m.types[fine[0]].linear() == Hex8;
        let shared = |a: usize, b: usize| {
            let v = self.vertices(b);
            self.vertices(a).iter().filter(|n| v.contains(n)).count()
        };
        let inner = *self
            .vertices(fine[0])
            .iter()
            .find(|&&k| k != n && fine[1..].iter().all(|&e| self.vertices(e).contains(&k)))?;
        let parts = &around[inner as usize];
        if parts.len() != if hex { 8 } else { 4 } {
            return None;
        }
        // the corner of the coarse element that each part has
        let mut corners = Vec::new();
        for &e in parts {
            let i = self.vertices(e).iter().position(|&k| k == inner)?;
            let i = match hex {
                true => [6, 7, 4, 5, 2, 3, 0, 1][i],
                false => (i + 2) % 4,
            };
            corners.push(self.m.nodes[*self.vertices(e).get(i)? as usize]);
        }
        let count = parts.len() as f64;
        let middle: Point =
            std::array::from_fn(|k| corners.iter().map(|c| c[k]).sum::<f64>() / count);
        for (&e, c) in parts.iter().zip(&corners) {
            let sum = |same: usize| -> (usize, Point) {
                let v = parts.iter().zip(&corners);
                let v: Vec<Point> = v
                    .filter(|(o, _)| **o != e && shared(e, **o) == same)
                    .map(|(_, c)| *c)
                    .collect();
                let total = std::array::from_fn(|k| v.iter().map(|c| c[k]).sum());
                (v.len(), total)
            };
            // vertices of the child: the corner, the middles of its edges and faces, the centre
            let (beside, a) = sum(if hex { 4 } else { 2 });
            let (across, d) = if hex { sum(2) } else { (0, [0.0; 3]) };
            if (beside, across) != if hex { (3, 3) } else { (2, 0) } {
                return None;
            }
            let x = std::array::from_fn(|k| match hex {
                true => {
                    let edges = (3.0 * c[k] + a[k]) / 2.0;
                    let faces = (3.0 * c[k] + 2.0 * a[k] + d[k]) / 4.0;
                    (c[k] + edges + faces + middle[k]) / 8.0
                }
                false => (c[k] + (2.0 * c[k] + a[k]) / 2.0 + middle[k]) / 4.0,
            });
            if !self.at(e, x, tol) {
                return None;
            }
        }
        Some(parts.clone())
    }

    fn beside(&self, a: usize, b: usize) -> bool {
        self.near[a].contains(&Some(b as u32))
    }

    /// Whether a side of `a` without a neighbour lies in the element `b`: the side of a child
    /// whose parent is beside `b`. libMesh gives such a child the neighbour of its parent; a
    /// mesh that was refined as a whole and then stitched has no parents here.
    fn within(&self, a: usize, b: usize, tol: f64) -> bool {
        let (kind, corners) = (self.m.types[b], self.points(b));
        let inside = |&i: &u8| {
            let x = self.m.nodes[self.m.elem(a)[usize::from(i)] as usize];
            inverse_map(kind, &corners, x, 10.0 * tol).is_some()
        };
        (0..self.m.types[a].n_sides())
            .filter(|&s| self.near[a][s].is_none())
            .any(|s| self.m.types[a].side_vertices(s).iter().all(inside))
    }

    /// The three triangles at a hanging node and a fourth one that they share a parent with.
    fn triangle(&self, n: u32, fine: &[usize], tol: f64) -> Option<Vec<usize>> {
        let count = |e: usize| {
            fine.iter()
                .filter(|&&o| o != e && self.beside(e, o))
                .count()
        };
        let centre = *fine.iter().rev().find(|&&e| count(e) >= 2)?;
        let side = (0..3).find(|&s| !self.m.side_nodes(centre, s).contains(&n))?;
        let last = self.near[centre][side]? as usize;
        let mut parts: Vec<usize> = fine.iter().copied().filter(|e| *e != centre).collect();
        parts.push(last);
        let mut corners = Vec::new();
        for &e in &parts {
            let v = self.vertices(e).iter();
            let mut v = v.filter(|k| !self.vertices(centre).contains(k));
            corners.push(self.m.nodes[*v.next()? as usize]);
        }
        let middle: Point =
            std::array::from_fn(|k| corners.iter().map(|c| c[k]).sum::<f64>() / 3.0);
        for (&e, c) in parts.iter().zip(&corners) {
            if !self.at(e, std::array::from_fn(|k| (c[k] + middle[k]) / 2.0), tol) {
                return None;
            }
        }
        parts.push(centre);
        self.at(centre, middle, tol).then_some(parts)
    }

    fn tetrahedron(
        &self,
        n: u32,
        around: &[usize],
        coarse: &[usize],
        tol: f64,
    ) -> Result<Option<Vec<usize>>> {
        let near = |e: usize| self.near[e].iter().flatten().map(|&o| o as usize);
        let has = |e: usize, k: u32| self.vertices(e).contains(&k);
        // the coarse element beside fine ones
        let beside = |c: usize| -> BTreeSet<usize> {
            let v = around.iter().copied();
            v.filter(|&e| self.beside(e, c) || self.within(e, c, tol))
                .collect()
        };
        let Some((big, mut fine)) = coarse
            .iter()
            .map(|&c| (c, beside(c)))
            .find(|(_, f)| !f.is_empty())
        else {
            return Ok(None);
        };
        let between = around.iter().copied().find(|&e| {
            let touching = fine.iter().filter(|&&t| self.beside(t, e));
            touching.count() == 2
        });
        fine.extend(between);
        // the other hanging nodes of the coarse element
        let big_nodes = self.points(big);
        let mut others = BTreeSet::new();
        for &a in &fine {
            for &k in self.vertices(a).iter().filter(|&&k| k != n) {
                let shared = fine.iter().any(|&b| b != a && has(b, k));
                let x = self.m.nodes[k as usize];
                if shared && inverse_map(self.m.types[big], &big_nodes, x, 10.0 * tol).is_some() {
                    others.insert(k);
                }
            }
        }
        let (Some(&a), Some(&b)) = (others.first(), others.last()) else {
            return Ok(None);
        };
        for _ in 0..2 {
            grow(&mut fine, |e, _| {
                near(e).filter(|&o| has(o, a) && has(o, b)).collect()
            });
        }
        grow(&mut fine, |e, set| {
            let inside = |o: &usize| *o != big && set.iter().any(|&t| t != e && self.beside(t, *o));
            near(e).filter(inside).collect()
        });
        let (mut tips, mut inside) = (BTreeSet::new(), BTreeSet::new());
        let alone = |e: usize, fine: &BTreeSet<usize>| -> usize {
            let single = |k: &&u32| !fine.iter().any(|&o| o != e && has(o, **k));
            self.vertices(e).iter().filter(single).count()
        };
        for &e in &fine {
            match alone(e, &fine) {
                0 => inside.insert(e),
                1 => tips.insert(e),
                _ => {
                    return Err(self
                        .p
                        .obj_err("Did not expect a tet to have two unshared vertex nodes here"));
                }
            };
        }
        for &e in &inside {
            for o in near(e) {
                if fine.iter().any(|&t| t != e && self.beside(t, o)) {
                    continue;
                }
                let shared: usize = self
                    .vertices(o)
                    .iter()
                    .map(|&k| tips.iter().filter(|&&t| t != o && has(t, k)).count())
                    .sum();
                if shared == 3 && alone(o, &fine) == 1 {
                    tips.insert(o);
                }
            }
        }
        let mut corners: BTreeSet<u32> = BTreeSet::new();
        for &e in &tips {
            let mut v = self.vertices(e).iter();
            corners.extend(v.find(|&&k| !inside.iter().any(|&t| has(t, k))));
        }
        if corners.len() != 4 {
            return Ok(None);
        }
        let mut parent = Mesh::new(3);
        parent.nodes = corners.iter().map(|&k| self.m.nodes[k as usize]).collect();
        parent.add_elem(Tet4, &[0, 1, 2, 3], 0);
        let children = modify::refine(&parent, |t, i, r| geometric(t, i, r).0)?;
        let parts: Vec<usize> = tips.iter().chain(&inside).copied().collect();
        let matches = (0..children.n_elems())
            .filter(|&k| parts.iter().any(|&e| self.at(e, children.centroid(k), tol)))
            .count();
        Ok((matches == 8 || matches == 4).then_some(parts))
    }
}

/// Where two edges without a common point meet (`checkFirstOrderEdgeOverlap`).
fn crossing([p1, p2, p3, p4]: [Point; 4], tol: f64) -> Option<Point> {
    let same = |a: Point, b: Point| norm(sub(a, b)) <= TOLERANCE;
    if same(p1, p3) || same(p1, p4) || same(p2, p3) || same(p2, p4) {
        return None;
    }
    let (u, v, w) = (sub(p2, p1), sub(p4, p3), sub(p1, p3));
    let (d1343, d4321, d1321) = (dot(w, v), dot(v, u), dot(w, u));
    let (d4343, d2121) = (dot(v, v), dot(u, u));
    let below = d2121 * d4343 - d4321 * d4321;
    if below.abs() < tol {
        return None;
    }
    let a = (d1343 * d4321 - d1321 * d4343) / below;
    let b = (d1343 + a * d4321) / d4343;
    if !(0.0..=1.0).contains(&a) || !(0.0..=1.0).contains(&b) {
        return None;
    }
    let pa: Point = std::array::from_fn(|k| p1[k] + a * u[k]);
    let pb: Point = std::array::from_fn(|k| p3[k] + b * v[k]);
    (norm(sub(pa, pb)) < tol).then_some(pa)
}

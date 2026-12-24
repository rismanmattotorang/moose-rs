// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! `MultiAppGeneralFieldTransfer`: fields between meshes that need not match.
//!
//! Every point that defines the target is moved to a common space, in which each source
//! application may offer a value with a distance. The closest one is taken.

use super::conserve::Conserve;
use super::maps::{Box3, Map, around, contains, distance, same};
use super::{Direction, Exchange, Place};
use crate::Point;
use mrs_core::{Error, Result};
use mrs_exec::{Exec, Problem};
use mrs_fe::{ElemLocator, QpGeom, Table};
use mrs_mesh::Mesh;
use mrs_mesh::Tree;
use mrs_objects::{Coord, Coupled, Functor, Ground, Spatial};
use std::cell::RefCell;
use std::collections::BTreeMap;
use std::sync::Arc;

/// `GeneralFieldTransfer::OutOfMeshValue`
const NONE: f64 = f64::INFINITY;
/// Tolerance of libMesh for a point of an element.
const IN: f64 = 1e-6;

/// What a mesh division does to a transfer (`MeshDivisionTransferUse`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Usage {
    #[default]
    Unused,
    Restriction,
    MatchDivision,
    MatchApp,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Where {
    Nodes,
    Centroids,
    /// Nodes for nodal variables.
    Default,
}

/// Values at many places, of which the closest are averaged.
#[derive(Clone, Debug)]
pub struct Closest {
    pub types: Vec<Where>,
    pub count: usize,
    /// The places of all applications are searched together.
    pub group: bool,
}

#[derive(Clone, Debug)]
pub enum Source {
    /// `MultiAppGeneralFieldShapeEvaluationTransfer`
    Shapes,
    /// `MultiAppGeneralFieldUserObjectTransfer`
    Object(String),
    /// `MultiAppGeneralFieldNearestLocationTransfer`
    Closest(Closest),
    /// `MultiAppGeneralFieldFunctorTransfer`
    Functors(Beyond, Closest),
}
impl Source {
    fn search(&self) -> Option<&Closest> {
        match self {
            Self::Closest(c) | Self::Functors(_, c) => Some(c),
            _ => None,
        }
    }
}

/// Value of a functor for a point outside of its domain (`extrapolation_behavior`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Beyond {
    Nothing,
    Itself,
    /// That at the closest node or element on the border of the domain.
    Node,
    Elem,
}

/// A functor of one application.
enum Known {
    Object(Arc<dyn Spatial>),
    /// Before its first run.
    Zero,
    Functor(Functor),
}

pub struct General {
    pub name: String,
    pub from: Vec<String>,
    pub to: Vec<String>,
    /// Components of variables that have several.
    pub components: [Vec<usize>; 2],
    pub factor: f64,
    /// Widths of the boxes around the sources, where not zero.
    pub fixed: Point,
    pub constant: f64,
    /// Targets without a value take that of the closest target that has one.
    pub spread: bool,
    pub blocks: [Vec<String>; 2],
    pub boundaries: [Vec<String>; 2],
    /// Elements are on a boundary by their sides, not by their nodes.
    pub by_sides: bool,
    pub divisions: [Option<String>; 2],
    pub usage: [Usage; 2],
    pub greedy: bool,
    pub error_on_miss: bool,
    pub boxes: bool,
    pub nearest_app: bool,
    pub positions: Option<String>,
    pub contain: bool,
    pub conflicts: bool,
    pub most: usize,
    pub skip: bool,
    pub moved: [bool; 2],
    pub source: Source,
    pub conserve: Conserve,
    /// Points of the positions object, or of the applications.
    pub points: Vec<Point>,
    /// The search for conflicts was made.
    pub searched: bool,
}

/// One application, with what the transfer needs to know of its mesh.
struct Side {
    moved: Option<Mesh>,
    map: Map,
    blocks: Vec<i32>,
    /// Nodes that belong to a listed block, and nodes and elements on a listed boundary.
    node_in: Vec<bool>,
    node_on: Vec<bool>,
    elem_on: Vec<bool>,
}
impl Side {
    fn mesh<'a>(&'a self, p: &'a Place) -> &'a Mesh {
        self.moved.as_ref().unwrap_or_else(|| p.problem.asm.mesh())
    }
    fn takes_node(&self, n: usize) -> bool {
        (self.node_in.is_empty() || self.node_in[n]) && (self.node_on.is_empty() || self.node_on[n])
    }
    fn takes_elem(&self, mesh: &Mesh, e: usize) -> bool {
        (self.blocks.is_empty() || self.blocks.contains(&mesh.subdomain[e]))
            && (self.elem_on.is_empty() || self.elem_on[e])
    }
}

/// Places of one search with their values.
struct Nest {
    app: usize,
    tree: Tree,
    values: Vec<f64>,
}

#[derive(Clone, Copy)]
struct Hit {
    value: f64,
    distance: f64,
}
const MISS: Hit = Hit {
    value: NONE,
    distance: NONE,
};

/// Two sources give different values for one point.
struct Conflict {
    app: usize,
    at: Point,
    distance: f64,
}

/// Everything about the sources during one run.
struct Run<'r, 'p> {
    t: &'r General,
    from: &'r [Place<'p>],
    sides: Vec<Side>,
    grids: Vec<ElemLocator>,
    boxes: Vec<Box3>,
    /// Many positions are compared by a tree.
    near: Tree,
    nests: Vec<Nest>,
    var: Vec<Coupled>,
    known: Vec<Known>,
    found: RefCell<Vec<Conflict>>,
    notes: RefCell<Vec<String>>,
}

/// A functor by its name, as `getFunctor` finds it.
fn known(p: &Place, name: &str) -> Result<Known> {
    let q = &p.problem;
    if let Some(i) = q.pps.iter().position(|x| x.name == name) {
        let Some(h) = q
            .fields
            .held
            .get(i)
            .filter(|_| matches!(q.pps[i].obj, mrs_objects::Postprocessor::User(_)))
        else {
            return Ok(Known::Functor(Functor::Pp(mrs_objects::PpRef::Slot(i))));
        };
        return Ok(h.spatial.clone().map_or(Known::Zero, Known::Object));
    }
    if let Some(f) = q.functors.get(name) {
        return Ok(Known::Functor(f.clone()));
    }
    if let Ok(x) = name.parse() {
        return Ok(Known::Functor(Functor::Field(Coupled::Const(x))));
    }
    match &p.vars(name)?[..] {
        [v] => Ok(Known::Functor(Functor::Field(*v))),
        _ => Err(Error::not_ported(format!(
            "a transfer of the variable '{name}' with several components as a functor is not ported yet"
        ))),
    }
}

fn side(t: &General, k: usize, p: &Place, map: Map) -> Result<Side> {
    let asm = &p.problem.asm;
    let moved = (t.moved[k] && !p.problem.physics.displacements.is_empty())
        .then(|| asm.displaced(&p.problem.physics, &p.problem.fields.state()));
    let mesh = asm.mesh();
    let which = ["from", "to"][k];
    let mut blocks = Vec::new();
    for b in &t.blocks[k] {
        let known = mesh.blocks();
        let id = (mesh.block_id(b).filter(|i| known.contains(i))).ok_or_else(|| {
            Error::input(format!(
                "'{}/{which}_blocks': The block '{b}' was not found in the mesh",
                t.name
            ))
        })?;
        blocks.push(id);
    }
    let mut node_in = Vec::new();
    if !blocks.is_empty() {
        node_in = vec![false; mesh.n_nodes()];
        for e in (0..mesh.n_elems()).filter(|&e| blocks.contains(&mesh.subdomain[e])) {
            mesh.elem(e)
                .iter()
                .for_each(|&n| node_in[n as usize] = true);
        }
    }
    let (mut node_on, mut elem_on) = (Vec::new(), Vec::new());
    if !t.boundaries[k].is_empty() {
        node_on = vec![false; mesh.n_nodes()];
        elem_on = vec![false; mesh.n_elems()];
        for b in &t.boundaries[k] {
            let id = mesh
                .resolve_boundaries(std::slice::from_ref(b))
                .map_err(|_| {
                    Error::input(format!(
                        "'{}/{which}_boundaries': The boundary '{b}' was not found in the mesh",
                        t.name
                    ))
                })?;
            for i in id {
                for &n in mesh.node_sets.get(&i).into_iter().flatten() {
                    node_on[n as usize] = true;
                }
                for &(e, _) in mesh.side_sets.get(&i).into_iter().flatten() {
                    elem_on[e as usize] |= t.by_sides;
                }
            }
        }
        if !t.by_sides {
            for (e, on) in elem_on.iter_mut().enumerate() {
                *on = mesh.elem(e).iter().any(|&n| node_on[n as usize]);
            }
        }
    }
    Ok(Side {
        moved,
        map,
        blocks,
        node_in,
        node_on,
        elem_on,
    })
}

impl General {
    /// Part of the mesh of an application in which a point or an element lies.
    fn part(
        &self,
        k: usize,
        p: &Place,
        at: std::result::Result<Point, usize>,
    ) -> Result<Option<usize>> {
        let Some(name) = &self.divisions[k] else {
            return Ok(None);
        };
        let d = p.problem.division(name)?;
        let c = p.problem.fields.state().ctx;
        let g = Ground::silent(&c);
        Ok(match at {
            Ok(x) => d.at(&g, x),
            Err(e) => d.of(&g, e),
        })
    }
    fn parts(&self, k: usize, p: &Place) -> Result<usize> {
        let Some(name) = &self.divisions[k] else {
            return Ok(1);
        };
        let c = p.problem.fields.state().ctx;
        Ok(p.problem.division(name)?.count(&Ground::silent(&c)))
    }

    /// The component of a variable that is meant.
    fn component(&self, k: usize, p: &Place, i: usize) -> Result<Coupled> {
        let name = [&self.from, &self.to][k][i].as_str();
        let all = p.vars(name)?;
        let param = ["source", "target"][k];
        match (all.len(), self.components[k].get(i)) {
            (1, None) => Ok(all[0]),
            (_, None) => Err(Error::input(format!(
                "'{}/{param}_variable_components': Component must be passed for an array variable",
                self.name
            ))),
            (n, Some(&c)) if c < n => Ok(all[c]),
            _ => Err(Error::input(format!(
                "'{}/{param}_variable_components': Component passed is larger than size of variable",
                self.name
            ))),
        }
    }

    /// `getRestrictedFromBoundingBoxes` and `extendBoundingBoxes`
    fn box_of(&self, p: &Place, s: &Side) -> Box3 {
        let mesh = s.mesh(p);
        let points = (0..mesh.n_nodes())
            .filter(|&n| s.takes_node(n))
            .map(|n| mesh.nodes[n]);
        let Some(mut b) = around(points) else {
            return [[f64::MAX; 3], [-f64::MAX; 3]];
        };
        if let Coord::Rz(_) = p.problem.frame.coord {
            let r = b[1][0];
            b = [[-r, b[0][1], -r], [r, b[1][1], r]];
        }
        let mut b = s.map.boxed(b);
        for k in 0..3 {
            if !same(self.fixed[k], 0.0) {
                let more = (self.fixed[k] - (b[1][k] - b[0][k])) / 2.0;
                b[0][k] -= more;
                b[1][k] += more;
            }
            let more = (b[1][k] - b[0][k]) * (self.factor - 1.0);
            b[0][k] -= more;
            b[1][k] += more;
        }
        b
    }

    fn check_divisions(&self, way: Direction, from: &[Place], to: &[Place]) -> Result<()> {
        let bad =
            |param: &str, text: &str| Err(Error::input(format!("'{}/{param}': {text}", self.name)));
        let say = |p: &Place, text: String| p.problem.warn(&text);
        for p in from {
            match (&self.divisions[0], self.usage[0]) {
                (None, Usage::Unused) => {}
                (None, _) => {
                    return bad(
                        "from_mesh_division",
                        "'from_mesh_division' must be specified if the usage method is specified",
                    );
                }
                (_, Usage::Unused) => {
                    return bad(
                        "from_mesh_division_usage",
                        "User must specify a 'from_mesh_division_usage'",
                    );
                }
                (_, Usage::Restriction) => {}
                (_, Usage::MatchDivision) if self.divisions[1].is_none() => {
                    return bad(
                        "to_mesh_division_usage",
                        "Source mesh division cannot match target mesh division if no target mesh division is specified",
                    );
                }
                (_, Usage::MatchDivision) => {}
                (_, Usage::MatchApp) => {
                    if way == Direction::From {
                        return bad(
                            "from_mesh_division_usage",
                            "Cannot match source mesh division index to target subapp index if there is only one target: the parent app (not a subapp)",
                        );
                    }
                    let n = self.parts(0, p)?;
                    if n != to.len() {
                        say(
                            p,
                            format!(
                                "Attempting to match target subapp index with the number of source mesh divisions, which is {n} while there are {} target subapps",
                                to.len()
                            ),
                        )?;
                    }
                    if self.usage[1] == Usage::MatchDivision {
                        return bad(
                            "from_mesh_division_usage",
                            "We do not support using target subapp index for source division behavior and matching the division index for the target mesh division behavior.",
                        );
                    }
                }
            }
            self.parts(0, p)?;
        }
        for p in to {
            match (&self.divisions[1], self.usage[1]) {
                (None, Usage::Unused) => {}
                (None, u) => {
                    let u = match u {
                        Usage::Restriction => "spatial_restriction",
                        Usage::MatchDivision => "matching_division",
                        _ => "matching_subapp_index",
                    };
                    return bad(
                        "to_mesh_division",
                        &format!(
                            "'to_mesh_division' must be specified if usage method '{u}' is specified"
                        ),
                    );
                }
                (_, Usage::Unused) => {
                    return bad(
                        "to_mesh_division_usage",
                        "User must specify a 'to_mesh_division_usage'",
                    );
                }
                (_, Usage::Restriction) => {}
                (_, Usage::MatchDivision) => {
                    if self.divisions[0].is_none() {
                        return bad(
                            "to_mesh_division_usage",
                            "Target mesh division cannot match source mesh division if no source mesh division is specified",
                        );
                    }
                    if let Some(a) = from.first()
                        && self.parts(0, a)? != self.parts(1, p)?
                    {
                        say(p, "Source and target mesh divisions do not have the same number of bins. If this is what you expect, please reach out to a MOOSE or app developer to ensure appropriate use".into())?;
                    }
                }
                (_, Usage::MatchApp) => {
                    if way == Direction::To {
                        return bad(
                            "to_mesh_division_usage",
                            "Cannot match target mesh division index to source subapp index if there is only one source: the parent app (not a subapp)",
                        );
                    }
                    let n = self.parts(1, p)?;
                    if n != from.len() {
                        say(
                            p,
                            format!(
                                "Attempting to match source subapp index with the number of target mesh divisions, which is {n} while there are {} source subapps",
                                from.len()
                            ),
                        )?;
                    }
                    if self.usage[0] == Usage::MatchDivision {
                        return bad(
                            "from_mesh_division_usage",
                            "We do not support using source subapp index for the target division behavior and matching the division index for the source mesh division behavior.",
                        );
                    }
                }
            }
            self.parts(1, p)?;
        }
        if let (Source::Closest(_), Some(a)) = (&self.source, from.first()) {
            let n = self.parts(0, a)?;
            for p in from {
                if self.parts(0, p)? != n {
                    return bad(
                        "from_mesh_division",
                        "This transfer has only been implemented with a uniform number of source mesh divisions across all source applications",
                    );
                }
            }
        }
        Ok(())
    }

    /// `MultiAppGeneralFieldNearestLocationTransfer::initialSetup`
    fn check_types(&self, c: &Closest, from: &[Place], to: &[Place]) -> Result<()> {
        if c.types.len() != self.from.len() {
            return Err(Error::input(
                "Not enough source types specified for this number of variables. Source types must be specified for transfers with multiple variables",
            ));
        }
        let (Some(a), Some(b)) = (from.first(), to.first()) else {
            return Ok(());
        };
        for (i, &t) in c.types.iter().enumerate() {
            let fe = |p: &Place, v: Coupled| {
                let (map, _, k) = p.field(v);
                map.vars[k].fe
            };
            let (x, y) = (
                fe(a, self.component(0, a, i)?),
                fe(b, self.component(1, b, i)?),
            );
            if at_nodes(t, x.is_nodal()) {
                if !x.is_nodal() {
                    return Err(Error::input(
                        "Source variable cannot be sampled at nodes as it is discontinuous",
                    ));
                }
                if y.order == 0 {
                    a.problem.warn("Transfer is projecting from nearest-nodes to centroids. This is likely causing floating point indetermination in the results because multiple nodes are 'nearest' to a centroid. Please consider using a ProjectionAux to build an elemental source variable (for example constant monomial) before transferring")?;
                }
            } else if y.is_nodal() {
                a.problem.warn("Transfer is projecting from nearest-centroids to nodes. This is likely causing floating point indetermination in the results because multiple centroids are 'nearest' to a node. Please consider using a ProjectionAux to build a nodal source variable (for example linear Lagrange) before transferring")?;
            }
        }
        Ok(())
    }
}

fn at_nodes(t: Where, nodal: bool) -> bool {
    match t {
        Where::Nodes => true,
        Where::Centroids => false,
        Where::Default => nodal,
    }
}

impl<'r, 'p> Run<'r, 'p> {
    fn new(t: &'r General, from: &'r [Place<'p>], maps: Vec<Map>) -> Result<Self> {
        let sides: Vec<Side> = (from.iter().zip(maps))
            .map(|(p, m)| side(t, 0, p, m))
            .collect::<Result<_>>()?;
        let pairs = || from.iter().zip(&sides);
        Ok(Self {
            t,
            from,
            grids: pairs().map(|(p, s)| ElemLocator::new(s.mesh(p))).collect(),
            boxes: pairs().map(|(p, s)| t.box_of(p, s)).collect(),
            near: Tree::new(t.points.clone(), 1),
            nests: Vec::new(),
            var: Vec::new(),
            known: Vec::new(),
            sides,
            found: RefCell::default(),
            notes: RefCell::default(),
        })
    }

    fn positions(&self) -> bool {
        self.t.nearest_app || self.t.positions.is_some()
    }
    fn nearest(&self, x: Point) -> usize {
        self.near.nearest(x, 1).first().map_or(0, |f| f.1)
    }
    fn conflict(&self, app: usize, at: Point, distance: f64) {
        self.found.borrow_mut().push(Conflict { app, at, distance });
    }

    /// `prepareEvaluationOfInterpValues`
    fn prepare(&mut self, i: usize) -> Result<()> {
        self.var.clear();
        self.nests.clear();
        if let Source::Object(_) = self.t.source {
            return Ok(());
        }
        if let Source::Functors(_, c) = &self.t.source {
            let of = self.from.iter().map(|p| known(p, &self.t.from[i]));
            self.known = of.collect::<Result<_>>()?;
            self.nests = self.nests_of(c, i)?;
            return Ok(());
        }
        let vars = self.from.iter().map(|p| self.t.component(0, p, i));
        self.var = vars.collect::<Result<_>>()?;
        if let Source::Closest(c) = &self.t.source {
            self.nests = self.nests_of(c, i)?;
        }
        Ok(())
    }

    /// `getNumDivisions`
    fn divisions(&self, c: &Closest) -> Result<usize> {
        Ok(if self.t.nearest_app {
            self.from.len()
        } else if self.t.positions.is_some() && !c.group {
            self.t.points.len()
        } else if let Some(p) = self.from.first() {
            self.t.parts(0, p)?
        } else {
            1
        })
    }

    /// `buildKDTrees`
    fn nests_of(&self, c: &Closest, i: usize) -> Result<Vec<Nest>> {
        let t = self.t;
        let (apps, parts) = (self.from.len(), self.divisions(c)?);
        let by_position = !t.nearest_app && t.positions.is_some();
        let n = if t.divisions[0].is_some() || (by_position && !c.group) {
            apps * parts
        } else if self.positions() && c.group {
            t.points.len()
        } else {
            apps
        };
        let matching = [t.usage[0], t.usage[1]];
        let mut out = Vec::new();
        for k in 0..n {
            let of: Vec<usize> = if t.nearest_app {
                vec![k]
            } else if c.group {
                (0..apps).collect()
            } else {
                vec![k / parts]
            };
            let position = if c.group { k } else { k % parts };
            let (mut points, mut values) = (Vec::new(), Vec::new());
            for &a in &of {
                let Some(p) = self.from.get(a) else { continue };
                let s = &self.sides[a];
                let mesh = s.mesh(p);
                let fe = |v: Coupled| {
                    let (map, _, v) = p.field(v);
                    map.vars[v].fe
                };
                let nodes = match &t.source {
                    Source::Functors(b, _) => *b == Beyond::Node,
                    _ => at_nodes(c.types[i], fe(self.var[a]).is_nodal()),
                };
                let fits = |part: Option<usize>| match (t.divisions[0].is_some(), part) {
                    (false, _) => true,
                    (true, None) => false,
                    (true, Some(d)) => {
                        let one = matches!(matching[0], Usage::MatchDivision | Usage::MatchApp)
                            || ((nodes || !self.known.is_empty())
                                && matching[1] == Usage::MatchDivision);
                        !one || k % parts == d
                    }
                };
                let mut add = |at: Point, value: f64| -> Result<()> {
                    let y = s.map.there(at);
                    if !by_position || self.closest_to(position, y)? {
                        points.push(y);
                        values.push(value);
                    }
                    Ok(())
                };
                if let Source::Functors(beyond, _) = t.source {
                    let on = self.border(a);
                    if beyond == Beyond::Node {
                        let ids = p.problem.asm.mesh().renumbered_nodes();
                        let mut order: Vec<usize> =
                            (0..mesh.n_nodes()).filter(|&n| on.0[n]).collect();
                        order.sort_by_key(|&n| ids[n]);
                        for n in order {
                            let at = mesh.nodes[n];
                            if s.takes_node(n) && fits(t.part(0, p, Ok(at))?) {
                                add(at, self.at_node(a, n)?)?;
                            }
                        }
                        continue;
                    }
                    for e in (0..mesh.n_elems()).filter(|&e| on.1[e]) {
                        // here an element belongs to a block if one of its nodes does
                        let on_block = s.node_in.is_empty()
                            || mesh.elem(e).iter().any(|&n| s.node_in[n as usize]);
                        let on_side = s.elem_on.is_empty() || s.elem_on[e];
                        let at = mesh.centroid(e);
                        if on_block && on_side && fits(t.part(0, p, Ok(at))?) {
                            add(at, self.functor(a, Some(e), at)?)?;
                        }
                    }
                    continue;
                }
                let (map, x, v) = p.field(self.var[a]);
                let fe = map.vars[v].fe;
                if nodes {
                    let ids = p.problem.asm.mesh().renumbered_nodes();
                    let mut order: Vec<usize> = (0..mesh.n_nodes()).collect();
                    order.sort_by_key(|&n| ids[n]);
                    for n in order {
                        let Some(d) = map.node_dof(v, n as u32) else {
                            continue;
                        };
                        if s.takes_node(n) && fits(t.part(0, p, Ok(mesh.nodes[n]))?) {
                            add(mesh.nodes[n], x[d])?;
                        }
                    }
                    continue;
                }
                let mut d = Vec::new();
                for e in 0..mesh.n_elems() {
                    d.clear();
                    map.elem_dofs(mesh, v, e, &mut d);
                    if d.is_empty() || !s.takes_elem(mesh, e) || !fits(t.part(0, p, Err(e))?) {
                        continue;
                    }
                    let at = mesh.centroid(e);
                    let value = match (fe.order, mrs_fe::locate_within(mesh, e, at, 1e-3)) {
                        (0, _) | (_, None) => x[d[0] as usize],
                        (_, Some((_, r))) => (d.iter().enumerate())
                            .map(|(i, &d)| x[d as usize] * mrs_fe::shape(fe, mesh.types[e], i, r).0)
                            .sum(),
                    };
                    add(at, value)?;
                }
            }
            out.push(Nest {
                app: of.first().copied().unwrap_or(0),
                tree: Tree::new(points, 10),
                values,
            });
        }
        Ok(out)
    }

    /// Whether the functor of an application is defined on a block.
    fn defined(&self, a: usize, block: i32) -> bool {
        match &self.known[a] {
            Known::Functor(Functor::Field(v @ (Coupled::Sol(_) | Coupled::Aux(_)))) => {
                let (map, _, v) = self.from[a].field(*v);
                map.vars[v].on_block(block)
            }
            Known::Functor(Functor::Blocks(all)) => all.iter().any(|b| b.0.contains(&block)),
            _ => true,
        }
    }

    /// Nodes and elements on the border of the domain of the functor.
    fn border(&self, a: usize) -> (Vec<bool>, Vec<bool>) {
        let mesh = self.sides[a].mesh(&self.from[a]);
        let near = mesh.neighbors();
        let inside: Vec<bool> = (mesh.subdomain.iter())
            .map(|&b| self.defined(a, b))
            .collect();
        let (mut some, mut edge) = (vec![false; mesh.n_nodes()], vec![false; mesh.n_nodes()]);
        let mut elems = vec![false; mesh.n_elems()];
        for e in 0..mesh.n_elems() {
            let on = if inside[e] { &mut some } else { &mut edge };
            mesh.elem(e).iter().for_each(|&n| on[n as usize] = true);
            for s in 0..mesh.types[e].n_sides() {
                match near[e][s] {
                    None => {
                        elems[e] |= inside[e];
                        mesh.side_nodes(e, s)
                            .iter()
                            .for_each(|&n| edge[n as usize] = true);
                    }
                    Some(o) => elems[e] |= inside[e] && !inside[o as usize],
                }
            }
        }
        let nodes = some.iter().zip(edge).map(|(a, b)| *a && b).collect();
        (nodes, elems)
    }

    /// Value of the functor at a point, in an element if one is given.
    fn functor(&self, a: usize, e: Option<usize>, x: Point) -> Result<f64> {
        let p = &self.from[a];
        let f = match &self.known[a] {
            Known::Object(s) => return Ok(s.at(&x)),
            Known::Zero => return Ok(0.0),
            Known::Functor(f) => f,
        };
        let mesh = self.sides[a].mesh(p);
        let field = |v: Coupled| {
            let (map, u, v) = p.field(v);
            let (_, r) = mrs_fe::locate_within(mesh, e?, x, 1e-3)?;
            let mut d = Vec::new();
            map.elem_dofs(mesh, v, e?, &mut d);
            let shape = |i| mrs_fe::shape(map.vars[v].fe, mesh.types[e.unwrap_or(0)], i, r).0;
            Some(
                d.iter()
                    .enumerate()
                    .map(|(i, &d)| u[d as usize] * shape(i))
                    .sum(),
            )
        };
        let f = match (f, e) {
            (Functor::Blocks(all), Some(e)) => {
                let of = all.iter().find(|b| b.0.contains(&mesh.subdomain[e]));
                of.map_or(f, |b| &b.1)
            }
            _ => f,
        };
        f.lone(&p.problem.fields.state().ctx, &x, &field)
            .ok_or_else(|| {
                let text = "a transfer of this functor at this place is not ported yet";
                Error::not_ported(text)
            })
    }

    /// That at a node: the mean over its elements where it differs between them.
    fn at_node(&self, a: usize, n: usize) -> Result<f64> {
        let p = &self.from[a];
        if let Known::Functor(Functor::Field(v @ (Coupled::Sol(_) | Coupled::Aux(_)))) =
            self.known[a]
        {
            let (map, u, v) = p.field(v);
            if let Some(d) = map.node_dof(v, n as u32) {
                return Ok(u[d]);
            }
        }
        let s = &self.sides[a];
        let mesh = s.mesh(p);
        let Known::Functor(_) = &self.known[a] else {
            return self.functor(a, None, mesh.nodes[n]);
        };
        let (mut sum, mut count) = (0.0, 0);
        for e in 0..mesh.n_elems() {
            let b = mesh.subdomain[e];
            let on = s.blocks.is_empty() || s.blocks.contains(&b);
            if on && self.defined(a, b) && mesh.elem(e).contains(&(n as u32)) {
                sum += self.functor(a, Some(e), mesh.nodes[n])?;
                count += 1;
            }
        }
        Ok(sum / f64::from(count))
    }

    /// `MultiAppGeneralFieldFunctorTransfer::evaluateValues`
    fn within(&self, beyond: Beyond, c: &Closest, x: Point, part: Option<usize>) -> Result<Hit> {
        let parts = self.divisions(c)?;
        let look = self.t.conflicts && !self.t.searched;
        let mut found = None;
        let mut open = Vec::new();
        for k in 0..self.nests.len() {
            if !self.admits(k, parts, x, part)? {
                continue;
            }
            open.push(k);
            let apps = match c.group {
                true => 0..self.from.len(),
                false => self.nests[k].app..self.nests[k].app + 1,
            };
            for a in apps {
                let s = &self.sides[a];
                let mesh = s.mesh(&self.from[a]);
                let here = s.map.back(x);
                let (mut sum, mut n) = (0.0, 0);
                for (e, ..) in self.grids[a].find(mesh, here, 1e-12) {
                    let b = mesh.subdomain[e];
                    if (s.blocks.is_empty() || s.blocks.contains(&b)) && self.defined(a, b) {
                        sum += self.functor(a, Some(e), here)?;
                        n += 1;
                    }
                }
                if n == 0 {
                    continue;
                }
                if look && found.is_some() {
                    self.conflict(a, if self.t.positions.is_some() { x } else { here }, 0.0);
                }
                found = Some(sum / f64::from(n));
            }
        }
        if let Some(value) = found {
            return Ok(Hit {
                value,
                distance: 0.0,
            });
        }
        match beyond {
            Beyond::Nothing => Ok(MISS),
            Beyond::Node | Beyond::Elem => self.closest(c, x, part),
            Beyond::Itself => {
                let mut best = MISS;
                for k in open {
                    let n = &self.nests[k];
                    let near = n.tree.nearest(x, c.count);
                    if near.is_empty() {
                        continue;
                    }
                    let far = |i: usize| distance(n.tree.point(i), x);
                    let r = near.iter().map(|f| far(f.1)).sum::<f64>() / near.len() as f64;
                    if r < best.distance {
                        let here = self.sides[n.app].map.back(x);
                        best = Hit {
                            value: self.functor(n.app, None, here)?,
                            distance: r,
                        };
                    }
                }
                Ok(best)
            }
        }
    }

    /// `closestToPosition`
    fn closest_to(&self, i: usize, x: Point) -> Result<bool> {
        if !self.t.skip {
            return Err(Error::input(format!(
                "'{}/skip_coordinate_collapsing': Coordinate collapsing not implemented",
                self.t.name
            )));
        }
        let n = self.nearest(x);
        if !self.t.conflicts || self.t.searched {
            return Ok(n == i);
        }
        let (a, b) = (self.t.points[n], self.t.points[i]);
        if !same(distance(x, a), distance(x, b)) {
            return Ok(false);
        }
        if a != b {
            let text = |p: Point| format!("(x,y,z)=({:8}, {:8}, {:8})", p[0], p[1], p[2]);
            self.notes.borrow_mut().push(format!(
                "Two equidistant positions {} and {} detected near point {}",
                text(a),
                text(b),
                text(x)
            ));
        }
        Ok(true)
    }

    fn inside(&self, a: usize, x: Point, blocks: bool) -> Option<usize> {
        let mesh = self.sides[a].mesh(&self.from[a]);
        let on = &self.sides[a].blocks;
        (self.grids[a].find(mesh, x, IN))
            .map(|f| f.0)
            .find(|&e| !blocks || on.is_empty() || on.contains(&mesh.subdomain[e]))
    }

    /// `acceptPointInOriginMesh`; the distance is changed if positions are compared.
    fn accepts(&self, a: usize, x: Point, part: Option<usize>, far: &mut f64) -> Result<bool> {
        let (t, s, p) = (self.t, &self.sides[a], &self.from[a]);
        if t.boxes && !contains(&self.boxes[a], x) {
            return Ok(false);
        }
        let here = s.map.back(x);
        if !s.blocks.is_empty() && self.inside(a, here, true).is_none() {
            return Ok(false);
        }
        if !s.elem_on.is_empty() && !self.inside(a, here, true).is_some_and(|e| s.elem_on[e]) {
            return Ok(false);
        }
        if t.divisions[0].is_some() {
            let own = t.part(0, p, Ok(here))?;
            let matching = t.usage[0] == Usage::MatchDivision
                || t.usage[1] == Usage::MatchDivision
                || t.usage[0] == Usage::MatchApp;
            if own.is_none() || (matching && own != part) {
                return Ok(false);
            }
        }
        if t.divisions[1].is_some() && t.usage[1] == Usage::MatchApp && part != Some(a) {
            return Ok(false);
        }
        if self.positions() && !t.points.is_empty() {
            let own = t.points[self.nearest(s.map.there([0.0; 3]))];
            if !t.skip && s.map.deforms() {
                return Err(Error::input(
                    "Rotation and scaling currently unsupported with nearest positions transfer.",
                ));
            }
            *far = distance(x, own);
            if !same(*far, distance(x, t.points[self.nearest(x)])) {
                return Ok(false);
            }
        }
        let free = t.blocks[0].is_empty() && t.boundaries[0].is_empty();
        Ok(!(free && t.contain) || self.inside(a, here, false).is_some())
    }

    /// Value of the source `a` at a point of its mesh.
    fn sample(&self, a: usize, at: Point) -> f64 {
        let p = &self.from[a];
        if let Source::Object(name) = &self.t.source {
            let slot = p.problem.pps.iter().position(|x| x.name == *name);
            let held = slot.and_then(|i| p.problem.fields.held.get(i));
            return (held.and_then(|h| h.spatial.as_ref())).map_or(0.0, |s| s.at(&at));
        }
        let (map, x, v) = p.field(self.var[a]);
        let mesh = self.sides[a].mesh(p);
        let Some((e, _, r)) = self.grids[a].find(mesh, at, IN).next() else {
            return NONE;
        };
        let mut d = Vec::new();
        map.elem_dofs(mesh, v, e, &mut d);
        (d.iter().enumerate())
            .map(|(i, &d)| x[d as usize] * mrs_fe::shape(map.vars[v].fe, mesh.types[e], i, r).0)
            .sum()
    }

    fn value(&self, x: Point, part: Option<usize>) -> Result<Hit> {
        if let Source::Closest(c) = &self.t.source {
            return self.closest(c, x, part);
        }
        if let Source::Functors(b, c) = &self.t.source {
            return self.within(*b, c, x, part);
        }
        let start = match self.t.source {
            Source::Object(_) => 1.0,
            _ => 0.0,
        };
        let look = self.t.conflicts && !self.t.searched;
        let mut best = MISS;
        for a in 0..self.from.len() {
            if best.value != NONE && !look && !self.positions() {
                break;
            }
            let mut far = start;
            if !self.accepts(a, x, part, &mut far)? {
                continue;
            }
            let here = self.sides[a].map.back(x);
            let value = self.sample(a, here);
            if value == NONE {
                continue;
            }
            if look && best.value != NONE && !same(value, best.value) && same(far, best.distance) {
                self.conflict(a, if self.positions() { x } else { here }, far);
            }
            if far < best.distance {
                best = Hit {
                    value,
                    distance: far,
                };
            }
        }
        Ok(best)
    }

    /// `checkRestrictionsForSource`
    fn admits(&self, k: usize, parts: usize, x: Point, part: Option<usize>) -> Result<bool> {
        let (t, app) = (self.t, self.nests[k].app);
        let grouped = t.source.search().is_some_and(|c| c.group);
        if self.positions() {
            let i = if t.nearest_app || grouped {
                k
            } else {
                k % parts
            };
            if !self.closest_to(i, x)? {
                return Ok(false);
            }
        }
        if t.contain
            && self
                .inside(app, self.sides[app].map.back(x), false)
                .is_none()
        {
            return Ok(false);
        }
        let matching = matches!(t.usage[0], Usage::MatchApp | Usage::MatchDivision)
            || t.usage[1] == Usage::MatchDivision;
        if t.divisions[0].is_some() && matching && part != Some(k % parts) {
            return Ok(false);
        }
        Ok(t.usage[1] != Usage::MatchApp || part == Some(app))
    }

    /// `evaluateNearestNodeFromKDTrees`
    fn closest(&self, c: &Closest, x: Point, part: Option<usize>) -> Result<Hit> {
        let parts = self.divisions(c)?;
        let mut best = Hit {
            value: NONE,
            distance: f64::MAX,
        };
        let mut open = Vec::new();
        for k in 0..self.nests.len() {
            if !self.nests[k].tree.is_empty() && self.admits(k, parts, x, part)? {
                open.push(k);
            }
        }
        let far = |n: &Nest, i: usize| distance(n.tree.point(i), x);
        for &k in &open {
            let n = &self.nests[k];
            let near = n.tree.nearest(x, c.count);
            let count = near.len() as f64;
            let r = near.iter().map(|f| far(n, f.1)).sum::<f64>() / count;
            if r < best.distance {
                best = Hit {
                    value: near.iter().map(|f| n.values[f.1]).sum::<f64>() / count,
                    distance: r,
                };
            }
        }
        if open.is_empty() {
            return Ok(MISS);
        }
        if !self.t.conflicts || self.t.searched {
            return Ok(best);
        }
        let mut equal = 0;
        for &k in &open {
            let n = &self.nests[k];
            let near = n.tree.nearest(x, c.count + 1);
            let at = match self.positions() {
                true => x,
                false => self.sides[n.app].map.back(x),
            };
            let m = near.len();
            if m == c.count + 1 && same(near[m - 1].0, near[m - 2].0) {
                self.conflict(n.app, at, best.distance);
            }
            let r: f64 = near.iter().take(c.count).map(|f| far(n, f.1)).sum();
            if same(r / m as f64, best.distance) {
                equal += 1;
                if equal > 1 {
                    self.conflict(n.app, at, best.distance);
                }
            }
        }
        Ok(best)
    }

    /// `locatePointReceivers`
    fn reach(&self, x: Point, part: Option<usize>) -> Result<()> {
        let t = self.t;
        let found = if t.nearest_app || t.boxes || t.greedy {
            !self.from.is_empty()
        } else if t.divisions[1].is_some() && t.usage[1] == Usage::MatchApp {
            part.is_some_and(|k| k < self.from.len())
        } else {
            return Err(Error::input(
                "No algorithm were selected to find which processes may send value data for a each target point. Please either specify using bounding boxes, greedy search, or to_mesh_division-based parameters",
            ));
        };
        if !found && t.error_on_miss {
            return Err(Error::solve(format!(
                "Cannot find a source application to provide a value at point: (x,y,z)=({:8}, {:8}, {:8}) \n It must be that mismatched meshes, between the source and target application, are being used.\nIf you are using the bounding boxes or nearest-app heuristics, or mesh-divisions, please consider using the greedy_search to confirm. Then consider choosing a different transfer type.\nThis check can be turned off by setting 'error_on_miss' to false. The 'extrapolation_constant' parameter will be used to set the local value at missed points.",
                x[0], x[1], x[2]
            )));
        }
        Ok(())
    }

    /// Value for a point `x` of the target `i`. `None` if the target does not ask for one.
    fn ask(&self, i: usize, p: &Place, s: &Side, x: Point) -> Result<Option<Hit>> {
        let t = self.t;
        let there = s.map.there(x);
        let mut part = None;
        if t.usage[0] == Usage::MatchApp {
            part = Some(i);
        } else if t.usage[0] == Usage::MatchDivision
            || matches!(t.usage[1], Usage::MatchDivision | Usage::MatchApp)
        {
            part = t.part(1, p, Ok(s.map.exact(there)?))?;
            if part.is_none() {
                return Ok(None);
            }
        }
        self.reach(there, part)?;
        let first = self.found.borrow().len();
        let hit = self.value(there, part)?;
        // a conflict matters if no other source is closer
        let mut all = self.found.borrow_mut();
        let fresh = all.split_off(first);
        all.extend(fresh.into_iter().filter(|c| same(c.distance, hit.distance)));
        Ok(Some(hit))
    }

    /// `outputValueConflicts`
    fn tell(&self, way: Direction, i: usize) -> Option<String> {
        let all = self.found.take();
        if all.is_empty() {
            return None;
        }
        let source = match &self.t.source {
            Source::Object(n) => format!("user object '{n}'"),
            Source::Functors(..) => format!("functor '{}'", self.t.from[i]),
            _ => match self.t.components[0].get(i) {
                Some(c) => format!("variable '{}_{c}'", self.t.from[i]),
                None => format!("variable '{}'", self.t.from[i]),
            },
        };
        let mut text = format!(
            "On rank 0, multiple valid values from equidistant points were found in the origin mesh for source {source} for {} target points.\nAre some points in target mesh equidistant from the sources (nodes/centroids/apps/positions, depending on transfer) in origin mesh(es)?\n",
            all.len()
        );
        if way != Direction::To && self.from.len() > 1 {
            text += "Are multiple subapps overlapping?\n";
        }
        text += "Conflicts detected at :\n";
        for (k, c) in all.iter().enumerate().take(self.t.most) {
            if k + 1 == self.t.most {
                text += "Maximum output of the search for value conflicts has been reached. Further conflicts will not be output.\nIncrease 'search_value_conflicts_max_log' to output more.";
                break;
            }
            let of = match (way, self.positions()) {
                (Direction::To, _) => "In source parent app mesh,".to_string(),
                (_, true) => "In target app mesh,".to_string(),
                _ => format!("In source child app {} mesh,", c.app),
            };
            text += &format!(
                "{of} point: ({:.6}, {:.6}, {:.6}), equi-distance: {:.6}\n",
                c.at[0], c.at[1], c.at[2], c.distance
            );
        }
        Some(text)
    }
}

/// Values for the unknowns of a target, and those that found none.
type Set = Vec<(usize, f64)>;

impl General {
    fn missed(&self, kind: &str, id: u32, at: Point, way: Direction, i: usize) -> Error {
        let on = match way {
            Direction::From => " on parent app".to_string(),
            _ => format!(" on target app {i}"),
        };
        let (a, b) = if kind == "node" {
            ("node", "Node")
        } else {
            ("element", "Element")
        };
        Error::solve(format!(
            "No source value for {a} {id}{on} could be located. {b} details:\n  {b} id()={id}, Point=(x,y,z)=({:8}, {:8}, {:8})\n\nThis check can be turned off by setting 'error_on_miss' to false. The 'extrapolation_constant' parameter will be used to set the local value at missed points.",
            at[0], at[1], at[2]
        ))
    }

    /// Values of a variable of the target `i`.
    fn values(
        &self,
        run: &Run,
        way: Direction,
        i: usize,
        p: &Place,
        s: &Side,
        v: Coupled,
    ) -> Result<Set> {
        let (map, y, k) = p.field(v);
        let fe = map.vars[k].fe;
        let mesh = s.mesh(p);
        if fe.order > 0 && !fe.is_nodal() {
            return self.projected(run, i, p, s, v);
        }
        let nodal = fe.is_nodal();
        // place, unknown and value of everything that asks
        let mut all: BTreeMap<usize, (usize, f64)> = BTreeMap::new();
        let mut d = Vec::new();
        let n = if nodal {
            mesh.n_nodes()
        } else {
            mesh.n_elems()
        };
        let restricted = self.divisions[1].is_some();
        for j in 0..n {
            let (dof, x, id) = if nodal {
                let Some(dof) = map.node_dof(k, j as u32) else {
                    continue;
                };
                if !s.takes_node(j) {
                    continue;
                }
                (dof, mesh.nodes[j], Ok(mesh.nodes[j]))
            } else {
                d.clear();
                map.elem_dofs(mesh, k, j, &mut d);
                if d.is_empty() || !s.takes_elem(mesh, j) {
                    continue;
                }
                (d[0] as usize, mesh.centroid(j), Err(j))
            };
            if restricted && self.part(1, p, id)?.is_none() {
                continue;
            }
            let Some(hit) = run.ask(i, p, s, x)? else {
                continue;
            };
            if hit.value == NONE && self.error_on_miss {
                let id = if nodal {
                    p.problem.asm.mesh().renumbered_nodes()[j]
                } else {
                    j as u32
                };
                return Err(self.missed(if nodal { "node" } else { "element" }, id, x, way, i));
            }
            all.insert(j, (dof, hit.value));
        }
        let mut out: Set = Vec::new();
        let missing = |v: f64| v == NONE;
        if !self.spread {
            for (dof, v) in all.into_values() {
                if !missing(v) {
                    out.push((dof, v));
                } else if self.constant != NONE {
                    out.push((dof, self.constant));
                }
            }
            return Ok(out);
        }
        // neighbours by nodes or by sides
        let mut around: Vec<Vec<u32>> = vec![Vec::new(); mesh.n_nodes()];
        let beside = if nodal {
            for e in 0..mesh.n_elems() {
                mesh.elem(e)
                    .iter()
                    .for_each(|&n| around[n as usize].push(e as u32));
            }
            Vec::new()
        } else {
            mesh.neighbors()
        };
        let place = |j: usize| {
            if nodal {
                mesh.nodes[j]
            } else {
                mesh.centroid(j)
            }
        };
        // a target that was asked for and missed has no value of its own
        let known = |j: usize| -> Option<f64> {
            match all.get(&j) {
                Some(&(_, v)) if !missing(v) => Some(v),
                Some(_) if self.constant != NONE => None,
                _ if nodal => map.node_dof(k, j as u32).map(|d| y[d]),
                _ => {
                    let mut d = Vec::new();
                    map.elem_dofs(mesh, k, j, &mut d);
                    d.first().map(|&d| y[d as usize])
                }
            }
        };
        let mut said = false;
        for (&j, &(dof, v)) in &all {
            if !missing(v) {
                out.push((dof, v));
                continue;
            }
            let near: Vec<usize> = if nodal {
                (around[j].iter())
                    .flat_map(|&e| mesh.elem(e as usize))
                    .map(|&n| n as usize)
                    .filter(|&n| n != j)
                    .collect()
            } else {
                beside[j].iter().flatten().map(|&e| e as usize).collect()
            };
            let (mut least, mut value) = (f64::MAX, None);
            for o in near {
                let (a, b) = (place(o), place(j));
                let r = (0..3).map(|k| (a[k] - b[k]) * (a[k] - b[k])).sum::<f64>();
                if r < least
                    && let Some(x) = known(o)
                {
                    (least, value) = (r, Some(x));
                }
            }
            if value.is_none() && !std::mem::replace(&mut said, true) {
                run.notes.borrow_mut().push("Search for the valid target nearest from a target point for which no values were found (and thus extrapolation is required) failed. This warning will not be repeated on the console for further failures.".into());
            }
            out.push((dof, value.unwrap_or(self.constant)));
        }
        Ok(out)
    }

    /// Elemental variables that are not constant are projected element by element.
    fn projected(&self, run: &Run, i: usize, p: &Place, s: &Side, v: Coupled) -> Result<Set> {
        if self.spread {
            return Err(Error::input(format!(
                "'{}/post_transfer_extrapolation': Nearest-valid-target is not implemented for higher order elemental variables",
                self.name
            )));
        }
        if !self.boundaries[1].is_empty() {
            return Err(Error::input(
                "Higher order discontinuous elemental variables are not supported for target-boundary restricted transfers",
            ));
        }
        if let Some(d) = &self.divisions[1]
            && !p.problem.division(d)?.covers()
        {
            return Err(Error::input(
                "Higher order variable support not implemented for target mesh division unless the mesh is fully covered / indexed in the mesh division. This must be set programmatically in the MeshDivision object used.",
            ));
        }
        let (map, y, k) = p.field(v);
        let fe = map.vars[k].fe;
        let mesh = s.mesh(p);
        let mut tables = BTreeMap::new();
        let mut g = QpGeom::default();
        let (mut d, mut out) = (Vec::new(), Vec::new());
        for e in 0..mesh.n_elems() {
            d.clear();
            map.elem_dofs(mesh, k, e, &mut d);
            if d.is_empty() || !s.takes_elem(mesh, e) {
                continue;
            }
            let (tab, phi) = tables.entry(mesh.types[e]).or_insert_with(|| {
                let t = Table::volume(mesh.types[e], fe.default_quadrature_order());
                let phi = t.basis(fe);
                (t, phi)
            });
            let coords: Vec<Point> = (mesh.elem(e).iter())
                .map(|&n| mesh.nodes[n as usize])
                .collect();
            if !tab.reinit(&coords, &mut g) {
                return Err(Error::solve(format!("element {e} is inverted")));
            }
            let n = d.len();
            let (mut a, mut b) = (vec![0.0; n * n], vec![0.0; n]);
            for q in 0..tab.n_qp() {
                let f = &phi[q * n..(q + 1) * n];
                let hit = run.ask(i, p, s, g.xyz[q])?.unwrap_or(MISS);
                let value = if hit.value != NONE {
                    hit.value
                } else if self.constant != NONE {
                    self.constant
                } else {
                    d.iter().zip(f).map(|(&d, f)| y[d as usize] * f.0).sum()
                };
                for r in 0..n {
                    b[r] += g.jxw[q] * f[r].0 * value;
                    for c in 0..n {
                        a[r * n + c] += g.jxw[q] * f[r].0 * f[c].0;
                    }
                }
            }
            mrs_exec::spd_solve(&mut a, &mut b);
            out.extend(d.iter().map(|&d| d as usize).zip(b));
        }
        Ok(out)
    }
}

impl Exchange for General {
    fn look(&mut self, parent: &Problem, flag: Exec) -> Result<()> {
        if let Some(name) = &self.positions {
            let initial = flag == Exec::INITIAL;
            self.points = parent.positions(name, initial)?;
        }
        Ok(())
    }

    fn setup(&mut self, way: Direction, from: &mut [Place], to: &mut [Place]) -> Result<()> {
        let object = matches!(self.source, Source::Object(_));
        if let (Source::Object(name), Some(p)) = (&self.source, from.first()) {
            p.value(name)?;
        }
        self.check_divisions(way, from, to)?;
        for i in 0..self.to.len() {
            for p in from.iter().filter(|_| !object) {
                match self.source {
                    Source::Functors(..) => drop(known(p, &self.from[i])?),
                    _ => drop(self.component(0, p, i)?),
                }
            }
            for p in to.iter() {
                self.component(1, p, i)?;
            }
        }
        if let Source::Closest(c) = &self.source {
            self.check_types(c, from, to)?;
        }
        if matches!(self.source, Source::Closest(_) | Source::Functors(..)) {
            let n = (from.iter().map(|p| self.parts(0, p))).collect::<Result<Vec<_>>>()?;
            if n.iter().any(|&k| k != n[0]) {
                return Err(Error::input(
                    "'from_mesh_division': This transfer has only been implemented with a uniform number of source mesh divisions across all source applications",
                ));
            }
        }
        self.conserve.setup(way, from, to)
    }

    fn run(&mut self, way: Direction, from: &mut [Place], to: &mut [Place]) -> Result<()> {
        if let Source::Object(name) = &self.source {
            super::values::source(name, way, from)?;
        }
        if let Source::Functors(..) = &self.source {
            let is = |n: &&String| {
                from.first()
                    .is_some_and(|p| p.problem.pps.iter().any(|x| x.name == **n))
            };
            let objects: Vec<&String> = self.from.iter().filter(is).collect();
            for name in objects {
                super::values::source(name, way, from)?;
            }
        }
        if self.nearest_app {
            self.points = from.iter().map(|p| p.at).collect();
        }
        let [a, b] = Map::of(from, to, self.skip);
        let sides: Vec<Side> = (to.iter().zip(b))
            .map(|(p, m)| side(self, 1, p, m))
            .collect::<Result<_>>()?;
        let mut notes = Vec::new();
        {
            let mut run = Run::new(self, from, a)?;
            for i in 0..self.to.len() {
                run.prepare(i)?;
                for (k, (p, s)) in to.iter_mut().zip(&sides).enumerate() {
                    let v = self.component(1, p, i)?;
                    let set = self.values(&run, way, k, p, s, v)?;
                    let y = p.target(v, false);
                    set.into_iter().for_each(|(d, x)| y[d] = x);
                }
                notes.extend(run.notes.take());
                notes.extend(run.tell(way, i));
            }
        }
        if let Some(p) = to.first().or(from.first()) {
            notes.iter().try_for_each(|n| p.problem.warn(n))?;
        }
        self.searched |= !self.moved.iter().any(|&m| m);
        self.conserve.run(way, from, to, &self.to)
    }
}

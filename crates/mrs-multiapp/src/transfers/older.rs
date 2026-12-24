// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! The transfers of fields that MOOSE had before `MultiAppGeneralFieldTransfer`.

use super::conserve::Conserve;
use super::maps::{Box3, Map, around, contains, distance, norm};
use super::{Direction, Exchange, Place};
use crate::Point;
use mrs_core::{Error, Result};
use mrs_fe::{ElemLocator, QpGeom, Table};
use mrs_mesh::Mesh;
use mrs_mesh::Tree;
use mrs_objects::{Coord, Coupled};
use std::borrow::Cow;
use std::collections::BTreeMap;

/// What the transfers of this file have in common.
pub struct Plain {
    pub name: String,
    pub from: Vec<String>,
    pub to: Vec<String>,
    pub skip: bool,
    pub moved: [bool; 2],
    pub factor: f64,
    pub conserve: Conserve,
    pub method: Method,
}

pub enum Method {
    /// `MultiAppNearestNodeTransfer`
    Nearest {
        source: Option<String>,
        targets: Vec<String>,
        /// The pairs that were found once are used again.
        fixed: bool,
        pairs: Vec<Vec<Option<(usize, usize)>>>,
    },
    /// `MultiAppUserObjectTransfer`
    Object {
        object: String,
        contained: bool,
        skip_boxes: bool,
        nearest: bool,
        blocks: Vec<String>,
        boundaries: Vec<String>,
    },
    /// `MultiAppShapeEvaluationTransfer`
    Shapes { error_on_miss: bool },
    /// `MultiAppProjectionTransfer`
    Projection,
    /// `MultiAppGeometricInterpolationTransfer`
    Interpolation(Interpolation),
}

pub struct Interpolation {
    pub points: usize,
    pub power: f64,
    /// Radius of the basis functions; those at distances otherwise.
    pub radial: Option<f64>,
    pub gap: f64,
    /// Blocks of the target move, not those of the source.
    pub shrink_target: bool,
    pub exclude: Vec<String>,
    pub tolerance: f64,
}

/// A place that defines an unknown of a variable.
#[derive(Clone, Copy)]
struct Spot {
    dof: usize,
    at: Point,
    /// A node, or an element.
    node: Option<u32>,
    elem: Option<u32>,
}

/// Mesh of an application, displaced if wanted.
fn mesh_of<'a>(p: &'a Place, moved: bool) -> Cow<'a, Mesh> {
    let (asm, ph) = (&p.problem.asm, &p.problem.physics);
    match moved && !ph.displacements.is_empty() {
        true => Cow::Owned(asm.displaced(ph, &p.problem.fields.state())),
        false => Cow::Borrowed(asm.mesh()),
    }
}

/// Nodes, centres or nodes of elements that carry a variable, in upstream's order.
fn spots(p: &Place, mesh: &Mesh, v: Coupled) -> Result<Vec<Spot>> {
    let (map, _, k) = p.field(v);
    let fe = map.vars[k].fe;
    if fe.is_nodal() {
        let ids = p.problem.asm.mesh().renumbered_nodes();
        let mut all: Vec<Spot> = (0..mesh.n_nodes() as u32)
            .filter_map(|n| {
                Some(Spot {
                    dof: map.node_dof(k, n)?,
                    at: mesh.nodes[n as usize],
                    node: Some(n),
                    elem: None,
                })
            })
            .collect();
        all.sort_by_key(|s| s.node.map(|n| ids[n as usize]));
        return Ok(all);
    }
    if fe.order > 1 {
        return Err(Error::input(
            "We don't currently support second order or higher elemental variable ",
        ));
    }
    let (mut all, mut d) = (Vec::new(), Vec::new());
    for e in 0..mesh.n_elems() {
        d.clear();
        map.elem_dofs(mesh, k, e, &mut d);
        if d.is_empty() {
            continue;
        }
        let points: Vec<Point> = match fe.order {
            0 => vec![mesh.centroid(e)],
            _ => (mesh.elem(e).iter())
                .map(|&n| mesh.nodes[n as usize])
                .collect(),
        };
        if points.len() != d.len() {
            return Err(Error::input(format!(
                " Number of points {} does not equal to number of variable components {}",
                points.len(),
                d.len()
            )));
        }
        all.extend(points.into_iter().zip(&d).map(|(at, &d)| Spot {
            dof: d as usize,
            at,
            node: None,
            elem: Some(e as u32),
        }));
    }
    Ok(all)
}

/// Whether spots belong to one of the blocks or boundaries.
struct Within {
    nodes: Vec<bool>,
    elems: Vec<bool>,
}
impl Within {
    fn new(
        p: &Place,
        blocks: &[String],
        boundaries: &[String],
        params: [&str; 2],
    ) -> Result<Option<Self>> {
        if blocks.is_empty() && boundaries.is_empty() {
            return Ok(None);
        }
        let mesh = p.problem.asm.mesh();
        let (mut nodes, mut elems) = (vec![false; mesh.n_nodes()], vec![false; mesh.n_elems()]);
        for b in blocks {
            let id = (mesh.block_id(b).filter(|i| mesh.blocks().contains(i))).ok_or_else(|| {
                Error::input(format!(
                    "'{}': The block '{b}' was not found in the mesh",
                    params[0]
                ))
            })?;
            for e in (0..mesh.n_elems()).filter(|&e| mesh.subdomain[e] == id) {
                elems[e] = true;
                mesh.elem(e).iter().for_each(|&n| nodes[n as usize] = true);
            }
        }
        for b in boundaries {
            let id = mesh
                .resolve_boundaries(std::slice::from_ref(b))
                .map_err(|_| {
                    Error::input(format!(
                        "'{}': The boundary '{b}' was not found in the mesh",
                        params[1]
                    ))
                })?;
            for i in id {
                let on = mesh.node_sets.get(&i).into_iter().flatten();
                on.for_each(|&n| nodes[n as usize] = true);
                let on = mesh.side_sets.get(&i).into_iter().flatten();
                on.for_each(|&(e, _)| elems[e as usize] = true);
            }
        }
        Ok(Some(Self { nodes, elems }))
    }
    fn has(&self, s: &Spot) -> bool {
        match (s.node, s.elem) {
            (Some(n), _) => self.nodes[n as usize],
            (_, Some(e)) => self.elems[e as usize],
            _ => false,
        }
    }
}

fn text(x: Point) -> String {
    format!("(x,y,z)=({:8}, {:8}, {:8})", x[0], x[1], x[2])
}

/// `getFromBoundingBoxes`
fn box_of(mesh: &Mesh, map: &Map, factor: f64) -> Box3 {
    let Some(b) = around(mesh.nodes.iter().copied()) else {
        return [[f64::MAX; 3], [-f64::MAX; 3]];
    };
    let b = map.boxed(b);
    let more: Point = std::array::from_fn(|k| (b[1][k] - b[0][k]) * (factor - 1.0));
    [
        std::array::from_fn(|k| b[0][k] - more[k]),
        std::array::from_fn(|k| b[1][k] + more[k]),
    ]
}

/// `MultiApp::getBoundingBox`
fn app_box(p: &Place, mesh: &Mesh, map: &Map, skip: bool) -> Box3 {
    let Some(b) = around(mesh.nodes.iter().copied()) else {
        return [[f64::MAX; 3], [-f64::MAX; 3]];
    };
    let mut b = [
        std::array::from_fn(|k| b[0][k] - p.padding[k]),
        std::array::from_fn(|k| b[1][k] + p.padding[k]),
    ];
    let more: Point = std::array::from_fn(|k| (b[1][k] - b[0][k]) * p.inflation);
    for k in 0..3 {
        b[0][k] -= more[k];
        b[1][k] += more[k];
    }
    if let (Coord::Rz(_), true) = (p.problem.frame.coord, skip) {
        let r = b[1][0];
        b = [[-r, b[0][1], -r], [r, b[1][1], r]];
    }
    map.boxed(b)
}

/// Shape functions of a source at a point of its mesh; `None` outside.
fn sample(p: &Place, mesh: &Mesh, grid: &ElemLocator, v: Coupled, at: Point) -> Option<f64> {
    let (map, x, k) = p.field(v);
    let (e, _, r) = grid.find(mesh, at, 1e-6).next()?;
    let mut d = Vec::new();
    map.elem_dofs(mesh, k, e, &mut d);
    let part = |(i, &d): (usize, &u32)| {
        x[d as usize] * mrs_fe::shape(map.vars[k].fe, mesh.types[e], i, r).0
    };
    Some(d.iter().enumerate().map(part).sum())
}

/// `InverseDistanceInterpolation::interpolate`
pub(super) fn by_distance(tree: &Tree, values: &[f64], x: Point, n: usize, power: f64) -> f64 {
    let (mut sum, mut all) = (0.0, 0.0);
    for (r, i) in tree.nearest(x, n) {
        let w = 1.0 / r.max(f64::EPSILON).powf(power / 2.0);
        sum += values[i] * w;
        all += w;
    }
    sum / all
}

/// `WendlandRBF<3, 2>`
fn wendland(r: f64, cut: f64) -> f64 {
    let r = r / cut;
    if r > 1.0 {
        return 0.0;
    }
    (1.0 - r).powi(4) * (4.0 * r + 1.0)
}

impl Interpolation {
    /// How far each block moves to the middle (`computeTransformation`); `None` for those that
    /// are left out.
    fn moves(&self, mesh: &Mesh) -> BTreeMap<i32, Option<Point>> {
        let mut sums: BTreeMap<i32, (Point, f64)> = BTreeMap::new();
        let mut whole = ([0.0; 3], 0.0);
        for e in 0..mesh.n_elems() {
            let c = mesh.centroid(e);
            for s in [&mut whole, sums.entry(mesh.subdomain[e]).or_default()] {
                (0..3).for_each(|k| s.0[k] += c[k]);
                s.1 += 1.0;
            }
        }
        let out = mesh.resolve_blocks(&self.exclude).unwrap_or_default();
        let one = |(b, (x, n)): (i32, (Point, f64))| {
            let to: Point = std::array::from_fn(|k| whole.0[k] / whole.1 - x[k] / n);
            let r = norm(to);
            let f = if r > self.tolerance {
                self.gap / r
            } else {
                self.gap
            };
            let kept = self.exclude.is_empty() || !out.contains(&b);
            (b, kept.then(|| to.map(|c| c * f)))
        };
        sums.into_iter().map(one).collect()
    }

    /// Spots in the common space, without those of blocks that are left out.
    fn placed(
        &self,
        p: &Place,
        mesh: &Mesh,
        map: &Map,
        v: Coupled,
        shrink: bool,
    ) -> Result<Vec<Spot>> {
        let mut all = spots(p, mesh, v)?;
        if !shrink || self.gap <= 0.0 {
            all.iter_mut().for_each(|s| s.at = map.there(s.at));
            return Ok(all);
        }
        let moves = self.moves(mesh);
        // a node moves with the first of its blocks that is not left out
        let mut first: Vec<Option<i32>> = vec![None; mesh.n_nodes()];
        for e in 0..mesh.n_elems() {
            let b = mesh.subdomain[e];
            if moves[&b].is_some() {
                for &n in mesh.elem(e) {
                    let f = &mut first[n as usize];
                    *f = Some(f.map_or(b, |a| a.min(b)));
                }
            }
        }
        Ok(all
            .into_iter()
            .filter_map(|mut s| {
                let b = match (s.node, s.elem) {
                    (Some(n), _) => first[n as usize]?,
                    (_, Some(e)) => mesh.subdomain[e as usize],
                    _ => return None,
                };
                s.at = crate::plus(map.there(s.at), moves[&b]?);
                Some(s)
            })
            .collect())
    }

    /// The function that has the values of the sources.
    fn fit(&self, points: Vec<Point>, mut values: Vec<f64>) -> Box<dyn Fn(Point) -> f64> {
        let Some(radius) = self.radial else {
            let tree = Tree::new(points, 10);
            let (n, power) = (self.points, self.power);
            return Box::new(move |x| by_distance(&tree, &values, x, n, power));
        };
        let cut = match radius < 0.0 {
            true => around(points.iter().copied()).map_or(1.0, |b| distance(b[0], b[1])),
            false => radius,
        };
        let n = points.len();
        let mut a = vec![0.0; n * n];
        for i in 0..n {
            for j in 0..n {
                a[i * n + j] = wendland(distance(points[i], points[j]), cut);
            }
        }
        mrs_exec::spd_solve(&mut a, &mut values);
        Box::new(move |x| {
            let part = |(p, w): (&Point, &f64)| w * wendland(distance(*p, x), cut);
            points.iter().zip(&values).map(part).sum()
        })
    }
}

/// Values of one target application.
type Set = Vec<(usize, f64)>;

/// The sources of one run.
struct Sources<'a, 'p> {
    places: &'a [Place<'p>],
    meshes: Vec<Cow<'a, Mesh>>,
    maps: &'a [Map],
    vars: Vec<Coupled>,
}

fn write(p: &mut Place, v: Coupled, soft: bool, set: Set) {
    let y = p.target(v, soft);
    set.into_iter().for_each(|(d, x)| y[d] = x);
}

/// `MultiAppProjectionTransfer`: the least squares fit to the source.
fn project(
    p: &Place,
    mesh: &Mesh,
    map: &Map,
    v: Coupled,
    at: &dyn Fn(Point) -> (bool, f64),
) -> Result<Set> {
    let (dofs, _, k) = p.field(v);
    let fe = dofs.vars[k].fe;
    let (mut tables, mut g) = (BTreeMap::new(), QpGeom::default());
    let mut parts: Vec<(Vec<u32>, Vec<f64>)> = Vec::new();
    let (mut b, mut diagonal) = (vec![0.0; dofs.n_dofs], vec![0.0; dofs.n_dofs]);
    for e in 0..mesh.n_elems() {
        let mut d = Vec::new();
        dofs.elem_dofs(mesh, k, e, &mut d);
        if d.is_empty() {
            continue;
        }
        let (tab, phi) = tables.entry(mesh.types[e]).or_insert_with(|| {
            let t = Table::volume(mesh.types[e], fe.default_quadrature_order());
            let phi = t.basis(fe);
            (t, phi)
        });
        let x: Vec<Point> = (mesh.elem(e).iter())
            .map(|&n| mesh.nodes[n as usize])
            .collect();
        if !tab.reinit(&x, &mut g) {
            return Err(Error::solve(format!("element {e} is inverted")));
        }
        let (n, m) = (d.len(), tab.n_qp());
        let values: Vec<(bool, f64)> = g.xyz.iter().map(|&x| at(map.there(x))).collect();
        let hit = values.iter().any(|v| v.0);
        let mut a = vec![0.0; n * n];
        for q in 0..m {
            // MOOSE adds the growing element matrix once for every quadrature point
            let w = g.jxw[q] * (m - q) as f64;
            let f = &phi[q * n..(q + 1) * n];
            for i in 0..n {
                if hit {
                    b[d[i] as usize] += w * f[i].0 * values[q].1;
                }
                for j in 0..n {
                    a[i * n + j] += w * f[i].0 * f[j].0;
                }
            }
        }
        (0..n).for_each(|i| diagonal[d[i] as usize] += a[i * n + i]);
        parts.push((d, a));
    }
    // conjugate gradients with the diagonal
    let mut own: Vec<usize> = parts
        .iter()
        .flat_map(|p| &p.0)
        .map(|&d| d as usize)
        .collect();
    own.sort_unstable();
    own.dedup();
    let dot = |a: &[f64], b: &[f64]| own.iter().map(|&i| a[i] * b[i]).sum::<f64>();
    let scaled = |r: &[f64]| -> Vec<f64> {
        let mut z = vec![0.0; r.len()];
        own.iter().for_each(|&i| z[i] = r[i] / diagonal[i]);
        z
    };
    let mut x = vec![0.0; b.len()];
    let mut r = b;
    let mut z = scaled(&r);
    let mut s = z.clone();
    let mut rz = dot(&r, &z);
    let end = rz * 1e-28;
    for _ in 0..10 * own.len() {
        if rz <= end || rz == 0.0 {
            break;
        }
        let mut y = vec![0.0; r.len()];
        for (d, a) in &parts {
            for (i, &di) in d.iter().enumerate() {
                let row = &a[i * d.len()..(i + 1) * d.len()];
                let part = row.iter().zip(d).map(|(a, &dj)| a * s[dj as usize]);
                y[di as usize] += part.sum::<f64>();
            }
        }
        let t = rz / dot(&s, &y);
        for &i in &own {
            x[i] += t * s[i];
            r[i] -= t * y[i];
        }
        z = scaled(&r);
        let next = dot(&r, &z);
        for &i in &own {
            s[i] = z[i] + next / rz * s[i];
        }
        rz = next;
    }
    Ok(own.into_iter().map(|i| (i, x[i])).collect())
}

/// `findSubAppToTransferFrom`; without boxes to look into, the last application is taken.
fn app_at(x: Point, from: &Sources, boxes: &[Box3], nearest: bool, skip: bool) -> Option<usize> {
    if nearest {
        let place = |i: usize| match from.places[i].problem.frame.done {
            true => from.places[i].at,
            false => from.maps[i].there([0.0; 3]),
        };
        let r = (0..from.places.len()).map(|i| distance(x, place(i)));
        let best = r
            .enumerate()
            .fold((0, f64::MAX), |b, (i, r)| if r < b.1 { (i, r) } else { b });
        return Some(best.0);
    }
    (0..from.places.len())
        .rev()
        .find(|&i| skip || contains(&boxes[i], x))
}

/// Value of a user object of an application (`spatialValue`).
fn spatial(p: &Place, name: &str, at: Point) -> f64 {
    let slot = p.problem.pps.iter().position(|x| x.name == name);
    let held = slot.and_then(|i| p.problem.fields.held.get(i));
    (held.and_then(|h| h.spatial.as_ref())).map_or(0.0, |s| s.at(&at))
}

impl Plain {
    /// Sets of values for all targets, for the variable `i`.
    fn values(
        &mut self,
        way: Direction,
        from: &Sources,
        to: &[Place],
        maps: &[Map],
        i: usize,
    ) -> Result<Vec<Set>> {
        let (moved, factor, skip, name) = (self.moved, self.factor, self.skip, &self.name);
        let n = from.places.len();
        let boxes = || -> Vec<Box3> {
            (0..n)
                .map(|a| box_of(&from.meshes[a], &from.maps[a], factor))
                .collect()
        };
        let grids =
            || -> Vec<ElemLocator> { from.meshes.iter().map(|m| ElemLocator::new(m)).collect() };
        let var = |p: &Place| p.var(&self.to[i]);
        let mut out = Vec::new();
        match &mut self.method {
            Method::Nearest {
                source,
                targets,
                fixed,
                pairs,
            } => {
                if *fixed && pairs.len() == to.len() && !to.is_empty() {
                    for (p, near) in to.iter().zip(pairs.iter()) {
                        let all = spots(p, &mesh_of(p, moved[1]), var(p)?)?;
                        let value = |f: Option<(usize, usize)>| {
                            f.map_or(0.0, |(a, d)| from.places[a].field(from.vars[a]).1[d])
                        };
                        let kept = target(p, targets, &all)?;
                        out.push(
                            kept.iter()
                                .zip(near)
                                .map(|(s, &f)| (s.dof, value(f)))
                                .collect(),
                        );
                    }
                    return Ok(out);
                }
                // all places of all applications; the first of equal ones counts
                let (mut points, mut which) = (Vec::new(), Vec::new());
                for (a, p) in from.places.iter().enumerate() {
                    let on: Vec<String> = source.iter().cloned().collect();
                    let within = Within::new(p, &[], &on, ["", "source_boundary"])?;
                    for s in spots(p, &from.meshes[a], from.vars[a])? {
                        if within.as_ref().is_none_or(|w| w.has(&s)) {
                            points.push(from.maps[a].there(s.at));
                            which.push((a, s.dof));
                        }
                    }
                }
                let tree = Tree::new(points, 10);
                pairs.clear();
                for (p, map) in to.iter().zip(maps) {
                    let mesh = mesh_of(p, moved[1]);
                    let all = spots(p, &mesh, var(p)?)?;
                    if !targets.is_empty() && all.first().is_some_and(|s| s.elem.is_some()) {
                        p.problem.warn(&format!("'{name}/target_boundary': Setting a target boundary is only valid for receiving variables of the LAGRANGE basis"))?;
                    }
                    let (mut set, mut near) = (Vec::new(), Vec::new());
                    for s in target(p, targets, &all)? {
                        let x = map.there(s.at);
                        // as many as are equally close
                        let mut k = 8;
                        let best = loop {
                            let f = tree.nearest(x, k);
                            let least = f.first().map_or(0.0, |f| f.0.sqrt());
                            let equal = f.iter().take_while(|f| f.0.sqrt() == least).count();
                            if equal < k || k >= tree.len() {
                                break f.into_iter().take(equal).map(|f| f.1).min();
                            }
                            k *= 4;
                        };
                        let f = best.map(|b| which[b]);
                        set.push((
                            s.dof,
                            f.map_or(0.0, |(a, d)| from.places[a].field(from.vars[a]).1[d]),
                        ));
                        near.push(f);
                    }
                    out.push(set);
                    if *fixed {
                        pairs.push(near);
                    }
                }
            }
            Method::Object {
                object,
                contained,
                skip_boxes,
                nearest,
                blocks,
                boundaries,
            } => {
                let boxes: Vec<Box3> = (0..n)
                    .map(|a| app_box(&from.places[a], &from.meshes[a], &from.maps[a], skip))
                    .collect();
                for (p, map) in to.iter().zip(maps) {
                    let within = Within::new(p, blocks, boundaries, ["block", "boundary"])?;
                    let mut all = spots(p, &mesh_of(p, moved[1]), var(p)?)?;
                    all.retain(|s| within.as_ref().is_none_or(|w| w.has(s)));
                    let back = way == Direction::From;
                    for s in all.iter().filter(|_| *contained && back) {
                        let x = map.there(s.at);
                        let what = match (s.node, p.field(var(p)?)) {
                            (Some(_), _) => format!("node {}", text(x)),
                            (_, (m, _, k)) if m.vars[k].fe.order == 0 => {
                                format!("element with centroid at {}", text(x))
                            }
                            _ => format!("element with node at {}", text(x)),
                        };
                        match boxes.iter().filter(|b| contains(b, x)).count() {
                            0 => {
                                return Err(Error::solve(format!(
                                    "MultiAppUserObjectTransfer: Parent app {what} not found within the bounding box of any of the sub applications."
                                )));
                            }
                            1 => {}
                            _ => {
                                return Err(Error::solve(format!(
                                    "MultiAppUserObjectTransfer: Parent app {what} found within the bounding box of two or more sub applications."
                                )));
                            }
                        }
                    }
                    let mut set = Vec::new();
                    for s in all {
                        let x = map.there(s.at);
                        let a = match back {
                            true => app_at(x, from, &boxes, *nearest, *skip_boxes),
                            false => Some(0),
                        };
                        let Some(a) = a else { continue };
                        let value = spatial(&from.places[a], object, from.maps[a].exact(x)?);
                        if back && value == f64::INFINITY {
                            return Err(Error::solve(match s.node {
                                Some(_) => format!(
                                    "MultiAppUserObjectTransfer: Point corresponding to parent app node at ({}) not found in the sub application.",
                                    text(x)
                                ),
                                None => format!(
                                    "MultiAppUserObjectTransfer: Point corresponding to element's centroid ({}) not found in sub application.",
                                    text(x)
                                ),
                            }));
                        }
                        set.push((s.dof, value));
                    }
                    out.push(set);
                }
            }
            Method::Shapes { error_on_miss } => {
                let (boxes, grids) = (boxes(), grids());
                for (p, map) in to.iter().zip(maps) {
                    let mut set = Vec::new();
                    for s in spots(p, &mesh_of(p, moved[1]), var(p)?)? {
                        let x = map.there(s.at);
                        let value = (0..n).filter(|&a| contains(&boxes[a], x)).find_map(|a| {
                            let at = from.maps[a].back(x);
                            sample(
                                &from.places[a],
                                &from.meshes[a],
                                &grids[a],
                                from.vars[a],
                                at,
                            )
                        });
                        if value.is_none() && *error_on_miss {
                            return Err(Error::solve(format!(
                                "Point not found in the reference space! {}",
                                text(x)
                            )));
                        }
                        set.push((s.dof, value.unwrap_or(0.0)));
                    }
                    out.push(set);
                }
            }
            Method::Projection => {
                let (boxes, grids) = (boxes(), grids());
                let at = |x: Point| {
                    let last = (0..n).rev().find(|&a| contains(&boxes[a], x));
                    let value = last.and_then(|a| {
                        let at = from.maps[a].back(x);
                        sample(
                            &from.places[a],
                            &from.meshes[a],
                            &grids[a],
                            from.vars[a],
                            at,
                        )
                    });
                    (value.is_some(), value.unwrap_or(0.0))
                };
                for (p, map) in to.iter().zip(maps) {
                    out.push(project(p, &mesh_of(p, moved[1]), map, var(p)?, &at)?);
                }
            }
            Method::Interpolation(f) => {
                let (mut points, mut values) = (Vec::new(), Vec::new());
                for (a, p) in from.places.iter().enumerate() {
                    let y = p.field(from.vars[a]).1;
                    for s in f.placed(
                        p,
                        &from.meshes[a],
                        &from.maps[a],
                        from.vars[a],
                        !f.shrink_target,
                    )? {
                        points.push(s.at);
                        values.push(y[s.dof]);
                    }
                }
                let field = f.fit(points, values);
                for (p, map) in to.iter().zip(maps) {
                    let all = f.placed(p, &mesh_of(p, moved[1]), map, var(p)?, f.shrink_target)?;
                    out.push(all.into_iter().map(|s| (s.dof, field(s.at))).collect());
                }
            }
        }
        Ok(out)
    }
}

/// Spots on the target boundaries. These do not restrict elements.
fn target(p: &Place, boundaries: &[String], all: &[Spot]) -> Result<Vec<Spot>> {
    let nodal = all.first().is_some_and(|s| s.node.is_some());
    let within = match nodal {
        true => Within::new(p, &[], boundaries, ["", "target_boundary"])?,
        false => None,
    };
    let has = |s: &&Spot| within.as_ref().is_none_or(|w| w.has(s));
    Ok(all.iter().filter(has).copied().collect())
}

impl Exchange for Plain {
    // for every target the number of its places, and for these the source or -1
    fn found(&self) -> Vec<i64> {
        let mut out = Vec::new();
        if let Method::Nearest {
            fixed: true, pairs, ..
        } = &self.method
        {
            for near in pairs {
                out.push(near.len() as i64);
                for f in near {
                    out.extend(f.map_or([-1; 2], |(a, d)| [a as i64, d as i64]));
                }
            }
        }
        out
    }

    fn recall(&mut self, from: &[i64]) {
        if let Method::Nearest {
            fixed: true, pairs, ..
        } = &mut self.method
        {
            pairs.clear();
            let mut from = from.iter();
            while let Some(&n) = from.next() {
                let mut near = Vec::new();
                for _ in 0..n {
                    let (Some(&a), Some(&d)) = (from.next(), from.next()) else {
                        // not what was written: they are searched again
                        return pairs.clear();
                    };
                    near.push(usize::try_from(a).ok().zip(usize::try_from(d).ok()));
                }
                pairs.push(near);
            }
        }
    }

    fn setup(&mut self, way: Direction, from: &mut [Place], to: &mut [Place]) -> Result<()> {
        if let (Method::Object { object, .. }, Some(p)) = (&self.method, from.first()) {
            p.value(object)?;
        }
        for (all, names) in [(&*from, &self.from), (&*to, &self.to)] {
            for p in all {
                names.iter().try_for_each(|n| p.var(n).map(|_| ()))?;
            }
        }
        self.conserve.setup(way, from, to)
    }

    fn run(&mut self, way: Direction, from: &mut [Place], to: &mut [Place]) -> Result<()> {
        if let Method::Object { object, .. } = &self.method {
            super::values::source(object, way, from)?;
        }
        let [a, b] = Map::of(from, to, self.skip);
        // only some of these transfers let applications approach the values
        let soft = !matches!(self.method, Method::Projection);
        for i in 0..self.to.len() {
            let vars = match self.from.get(i) {
                Some(n) => from.iter().map(|p| p.var(n)).collect::<Result<_>>()?,
                None => Vec::new(),
            };
            let sources = Sources {
                meshes: from.iter().map(|p| mesh_of(p, self.moved[0])).collect(),
                places: from,
                maps: &a,
                vars,
            };
            let sets = self.values(way, &sources, to, &b, i)?;
            for (p, set) in to.iter_mut().zip(sets) {
                let v = p.var(&self.to[i])?;
                write(p, v, soft, set);
            }
        }
        if let Method::Interpolation(_) = self.method {
            return Ok(());
        }
        self.conserve.run(way, from, to, &self.to)
    }
}

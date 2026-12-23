// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE (python/peacock) at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Results in Exodus files, and what of them is shown: surfaces, cuts, lines of equal value.
//!
//! Corresponds to the plugins of Peacock's `ExodusViewer` (blocks, contours, clipping, mesh and
//! output of values), which leave the geometry to VTK. Here the solid is reduced to triangles
//! and lines once per request, so that a browser gets the surface only and not the volume.

use crate::camera::V3;
use mrs_core::Result;
use mrs_io::Exodus;
use mrs_mesh::{ElemType, Mesh};
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};
use std::path::Path;

/// A result file.
#[derive(Clone, Debug)]
pub struct Results {
    mesh: Mesh,
    /// Block of the file and place in it, for each element of the mesh.
    place: Vec<(u32, u32)>,
    file: Exodus,
}

/// Where the values of a variable are.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum On {
    Nodes,
    Elements,
}

/// Something that can be coloured: a variable, or the length of a vector.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Variable {
    pub name: String,
    pub on: On,
    /// Variables of the file that make it up.
    pub parts: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Named {
    pub id: i64,
    pub name: String,
    pub size: usize,
}

/// What a file holds.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Contents {
    pub dim: usize,
    pub nodes: usize,
    pub elements: usize,
    pub times: Vec<f64>,
    pub variables: Vec<Variable>,
    pub blocks: Vec<Named>,
    pub side_sets: Vec<Named>,
    pub node_sets: Vec<Named>,
    pub bounds: [V3; 2],
}

/// Keeps the side of a plane where `coordinate < at` (or `>` when flipped).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Clip {
    /// 0, 1 or 2.
    pub axis: usize,
    /// Place of the plane between the ends of the mesh, from 0 to 1.
    pub at: f64,
    pub flip: bool,
}

/// What to show.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Request {
    pub variable: Option<String>,
    pub step: usize,
    pub clip: Option<Clip>,
    /// Number of values with lines on the surface and on the cut.
    #[serde(default)]
    pub contours: u32,
    /// Number of surfaces of equal value inside of solids, which are then shown without their skin.
    #[serde(default)]
    pub surfaces: u32,
    /// Blocks left out.
    pub hidden_blocks: Vec<i64>,
    /// Side and node sets drawn on top.
    pub side_sets: Vec<i64>,
    pub node_sets: Vec<i64>,
    /// Factor of the displacements, if the file has some.
    pub deform: f64,
}

/// Triangles and lines ready to be drawn.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Scene {
    pub points: Vec<V3>,
    /// Value at each point; NaN without one.
    pub values: Vec<f32>,
    pub triangles: Vec<[u32; 3]>,
    /// Element of the file and block of each triangle.
    pub owners: Vec<[u32; 2]>,
    /// Edges of the elements.
    pub edges: Vec<[u32; 2]>,
    /// Lines of equal value.
    pub contours: Vec<[u32; 2]>,
    /// Sides of the chosen sets, with the index of the set.
    pub marked: Vec<([u32; 2], u32)>,
    /// Nodes of the chosen sets, with the index of the set.
    pub dots: Vec<(u32, u32)>,
    /// Smallest and largest value in the whole mesh at this time.
    pub range: [f64; 2],
    /// The same over all times.
    pub range_all: [f64; 2],
    pub bounds: [V3; 2],
}

fn suffixes(name: &str) -> Option<(&str, usize)> {
    let parts = [
        ("_x", 0),
        ("_y", 1),
        ("_z", 2),
        ("_X", 0),
        ("_Y", 1),
        ("_Z", 2),
    ];
    (parts.iter()).find_map(|&(s, k)| Some((name.strip_suffix(s)?, k)))
}

impl Results {
    pub fn read(path: &Path) -> Result<Self> {
        Self::new(Exodus::read(path)?)
    }

    pub fn new(file: Exodus) -> Result<Self> {
        let mesh = file.to_mesh()?;
        let mut starts = vec![0u32];
        for b in &file.blocks {
            starts.push(starts[starts.len() - 1] + b.n_elems() as u32);
        }
        let order = file.elem_order();
        let place = (order.iter())
            .map(|&e| {
                let k = starts.partition_point(|&s| s <= e) - 1;
                (k as u32, e - starts[k])
            })
            .collect();
        Ok(Self { mesh, place, file })
    }

    pub fn contents(&self) -> Contents {
        let r = &self.file.results;
        let mut variables = Vec::new();
        for (names, on) in [(&r.nodal_names, On::Nodes), (&r.elem_names, On::Elements)] {
            let mut vectors: Vec<(&str, Vec<String>)> = Vec::new();
            for n in names {
                if let Some((base, k)) = suffixes(n) {
                    match vectors.iter_mut().find(|v| v.0 == base) {
                        Some(v) if v.1.len() == k => v.1.push(n.clone()),
                        None if k == 0 => vectors.push((base, vec![n.clone()])),
                        _ => {}
                    }
                }
            }
            for (base, parts) in vectors.into_iter().filter(|v| v.1.len() > 1) {
                variables.push(Variable {
                    name: format!("|{base}|"),
                    on,
                    parts,
                });
            }
            for n in names {
                variables.push(Variable {
                    name: n.clone(),
                    on,
                    parts: vec![n.clone()],
                });
            }
        }
        let label = |name: &str, kind: &str, id: i64| match name.is_empty() {
            true => format!("{kind} {id}"),
            false => name.to_string(),
        };
        Contents {
            dim: self.mesh.dim,
            nodes: self.mesh.n_nodes(),
            elements: self.mesh.n_elems(),
            times: r.times.clone(),
            variables,
            blocks: (self.file.blocks.iter())
                .map(|b| Named {
                    id: b.id,
                    name: label(&b.name, "block", b.id),
                    size: b.n_elems(),
                })
                .collect(),
            side_sets: (self.file.side_sets.iter())
                .map(|b| Named {
                    id: b.id,
                    name: label(&b.name, "side set", b.id),
                    size: b.sides.len(),
                })
                .collect(),
            node_sets: (self.file.node_sets.iter())
                .map(|b| Named {
                    id: b.id,
                    name: label(&b.name, "node set", b.id),
                    size: b.nodes.len(),
                })
                .collect(),
            bounds: self.bounds(),
        }
    }

    fn bounds(&self) -> [V3; 2] {
        let mut b = [[f32::INFINITY; 3], [f32::NEG_INFINITY; 3]];
        for p in &self.mesh.nodes {
            for k in 0..3 {
                b[0][k] = b[0][k].min(p[k] as f32);
                b[1][k] = b[1][k].max(p[k] as f32);
            }
        }
        if self.mesh.nodes.is_empty() {
            [[0.0; 3]; 2]
        } else {
            b
        }
    }

    /// Values of a variable at a step: at the nodes or by element of the mesh, NaN without one.
    fn values(&self, v: &Variable, step: usize) -> Vec<f64> {
        let r = &self.file.results;
        let n = match v.on {
            On::Nodes => self.mesh.n_nodes(),
            On::Elements => self.mesh.n_elems(),
        };
        let part = |name: &String| -> Vec<f64> {
            match v.on {
                On::Nodes => {
                    let k = r.nodal_names.iter().position(|m| m == name);
                    let of = k.and_then(|k| r.nodal.get(k)?.get(step));
                    let mut out = of.cloned().unwrap_or_default();
                    out.resize(n, f64::NAN);
                    out
                }
                On::Elements => {
                    let k = r.elem_names.iter().position(|m| m == name);
                    let of = k.and_then(|k| r.elem.get(k));
                    let at = |&(b, i): &(u32, u32)| {
                        Some(*of?.get(b as usize)?.get(step)?.get(i as usize)?)
                    };
                    self.place
                        .iter()
                        .map(|p| at(p).unwrap_or(f64::NAN))
                        .collect()
                }
            }
        };
        if v.parts.len() == 1 {
            return part(&v.parts[0]);
        }
        let mut sum = vec![0.0; n];
        for p in &v.parts {
            sum.iter_mut().zip(part(p)).for_each(|(s, x)| *s += x * x);
        }
        sum.iter().map(|s| s.sqrt()).collect()
    }

    /// Displacements at a step, if the file has some.
    fn displacements(&self, step: usize) -> Option<Vec<Vec<f64>>> {
        let r = &self.file.results;
        let find = |name: &str| r.nodal_names.iter().position(|n| n == name);
        let parts: Vec<Vec<f64>> = ["disp_x", "disp_y", "disp_z"]
            .iter()
            .map_while(|n| r.nodal.get(find(n)?)?.get(step).cloned())
            .collect();
        (!parts.is_empty()).then_some(parts)
    }

    /// Builds what is shown.
    pub fn scene(&self, q: &Request) -> Scene {
        let m = &self.mesh;
        let contents = self.contents();
        let variable =
            (q.variable.as_ref()).and_then(|n| contents.variables.iter().find(|v| v.name == *n));
        let values = variable.map(|v| self.values(v, q.step));
        let range_of = |v: &[f64]| {
            let finite = v.iter().copied().filter(|x| x.is_finite());
            finite.fold([f64::INFINITY, f64::NEG_INFINITY], |r, x| {
                [r[0].min(x), r[1].max(x)]
            })
        };
        let mut b = Builder {
            on_nodes: variable.is_none_or(|v| v.on == On::Nodes),
            ..Builder::default()
        };
        let all_steps = (variable.into_iter())
            .flat_map(|v| (0..contents.times.len()).map(move |s| (v, s)))
            .map(|(v, s)| range_of(&self.values(v, s)))
            .fold([f64::INFINITY, f64::NEG_INFINITY], |r, x| {
                [r[0].min(x[0]), r[1].max(x[1])]
            });
        let tidy = |r: [f64; 2]| if r[0] <= r[1] { r } else { [0.0, 0.0] };
        b.scene.range = tidy(values.as_ref().map_or([0.0; 2], |v| range_of(v)));
        b.scene.range_all = tidy(all_steps);

        let moved = self.displacements(q.step).filter(|_| q.deform != 0.0);
        let points: Vec<[f64; 3]> = (0..m.n_nodes())
            .map(|i| {
                std::array::from_fn(|k| {
                    let d = moved.as_ref().and_then(|d| d.get(k)?.get(i));
                    m.nodes[i][k] + q.deform * d.copied().unwrap_or(0.0)
                })
            })
            .collect();
        b.points = points;
        b.values = values;
        b.scene.bounds = contents.bounds;

        let shown: Vec<bool> = (self.place.iter())
            .map(|p| !q.hidden_blocks.contains(&self.file.blocks[p.0 as usize].id))
            .collect();
        let plane = q.clip.map(|c| {
            let k = c.axis.min(2);
            let (lo, hi) = (
                f64::from(contents.bounds[0][k]),
                f64::from(contents.bounds[1][k]),
            );
            (
                k,
                lo + c.at.clamp(0.0, 1.0) * (hi - lo),
                if c.flip { -1.0 } else { 1.0 },
            )
        });
        // positive where the solid stays
        let inside = |p: [f64; 3]| plane.map_or(1.0, |(k, at, s)| s * (at - p[k]));
        // values that divide the range evenly
        let r = b.scene.range;
        let divide = |n: u32| -> Vec<f64> {
            let part = |i| f64::from(i) / f64::from(n + 1);
            (1..=n).map(|i| r[0] + (r[1] - r[0]) * part(i)).collect()
        };
        let (levels, surfaces) = (divide(q.contours), divide(q.surfaces));
        let skin = surfaces.is_empty();

        let mut faces: HashSet<Vec<u32>> = HashSet::new();
        if m.dim == 3 {
            // a side that two shown elements share is inside
            for e in (0..m.n_elems()).filter(|&e| shown[e] && m.types[e].dim() == 3) {
                for s in 0..m.types[e].n_sides() {
                    let key = side_key(m, e, s);
                    if !faces.remove(&key) {
                        faces.insert(key);
                    }
                }
            }
        }
        let mut drawn_edges = HashSet::new();
        for e in (0..m.n_elems()).filter(|&e| shown[e]) {
            let t = m.types[e];
            let owner = [e as u32, self.place[e].0];
            let nodes = m.elem(e);
            match t.dim() {
                0 | 1 => {
                    let nodes: Vec<Corner> = nodes.iter().map(|&n| b.corner(n, e)).collect();
                    let order: &[usize] = if nodes.len() == 3 {
                        &[0, 2, 1]
                    } else {
                        &[0, 1]
                    };
                    for w in order.windows(2).filter(|w| w[1] < nodes.len()) {
                        b.line(&nodes[w[0]], &nodes[w[1]], &inside);
                    }
                }
                2 => {
                    let nodes = nodes.to_vec();
                    b.face(t, &nodes, e, owner, &inside, &levels, &mut drawn_edges);
                }
                _ => {
                    for s in 0..t.n_sides() {
                        if skin && faces.contains(&side_key(m, e, s)) {
                            let side = m.side_nodes(e, s);
                            let ty = t.side_type(s);
                            b.face(ty, &side, e, owner, &inside, &levels, &mut drawn_edges);
                        }
                    }
                    b.solid(
                        t,
                        nodes,
                        e,
                        owner,
                        plane.is_some().then_some(&inside),
                        &levels,
                        &surfaces,
                    );
                }
            }
        }
        if !skin && m.dim == 3 {
            // the box around the solid tells where the surfaces are
            let corner = |i: usize| Corner {
                x: std::array::from_fn(|k| f64::from(contents.bounds[(i >> k) & 1][k])),
                value: f64::NAN,
                key: None,
            };
            for i in 0..8usize {
                for k in (0..3).filter(|k| (i >> k) & 1 == 0) {
                    b.line(&corner(i), &corner(i | (1 << k)), &|_| 1.0);
                }
            }
        }

        for (i, id) in q.side_sets.iter().enumerate() {
            for &(e, s) in m.side_sets.get(&(*id as i32)).into_iter().flatten() {
                let (e, s) = (e as usize, s as usize);
                if !shown[e] {
                    continue;
                }
                let ty = m.types[e].side_type(s);
                let ring = outline(ty, &m.side_nodes(e, s));
                let open = ty.dim() < 2;
                let n = if open {
                    ring.len().saturating_sub(1)
                } else {
                    ring.len()
                };
                for k in 0..n {
                    let (a, c) = (ring[k], ring[(k + 1) % ring.len()]);
                    if inside(b.points[a as usize]) >= 0.0 && inside(b.points[c as usize]) >= 0.0 {
                        let (a, c) = (b.corner(a, e), b.corner(c, e));
                        let l = [b.push(&a), b.push(&c)];
                        b.scene.marked.push((l, i as u32));
                    }
                }
            }
        }
        for (i, id) in q.node_sets.iter().enumerate() {
            for &n in m.node_sets.get(&(*id as i32)).into_iter().flatten() {
                if inside(b.points[n as usize]) >= 0.0 {
                    let c = b.corner(n, usize::MAX);
                    let p = b.push(&c);
                    b.scene.dots.push((p, i as u32));
                }
            }
        }
        b.scene
    }

    /// Value of a variable at a node or element over time.
    pub fn history(&self, variable: &str, on: On, index: usize) -> Vec<[f64; 2]> {
        let contents = self.contents();
        let Some(v) = contents
            .variables
            .iter()
            .find(|v| v.name == variable && v.on == on)
        else {
            return Vec::new();
        };
        (contents.times.iter().enumerate())
            .map(|(s, &t)| [t, self.values(v, s).get(index).copied().unwrap_or(f64::NAN)])
            .collect()
    }

    /// Largest difference of each variable from another file with the same mesh, over all times
    /// (`ExodusViewer/plugins/GoldDiffPlugin.py`).
    pub fn difference(&self, other: &Self) -> std::result::Result<Vec<(String, f64)>, String> {
        let (a, b) = (self.contents(), other.contents());
        if (a.nodes, a.elements) != (b.nodes, b.elements) {
            return Err("the meshes differ".into());
        }
        if a.times.len() != b.times.len() {
            return Err(format!(
                "one file has {} times, the other {}",
                a.times.len(),
                b.times.len()
            ));
        }
        let mut out = Vec::new();
        for v in a.variables.iter().filter(|v| v.parts.len() == 1) {
            if !b.variables.contains(v) {
                continue;
            }
            let largest = (0..a.times.len())
                .flat_map(|s| self.values(v, s).into_iter().zip(other.values(v, s)))
                .map(|(x, y)| (x - y).abs())
                .filter(|d| !d.is_nan())
                .fold(0.0, f64::max);
            out.push((v.name.clone(), largest));
        }
        Ok(out)
    }
}

fn side_key(m: &Mesh, e: usize, s: usize) -> Vec<u32> {
    let nodes = m.elem(e);
    let mut key: Vec<u32> = (m.types[e].side_vertices(s).iter())
        .map(|&i| nodes[i as usize])
        .collect();
    key.sort_unstable();
    key
}

/// Nodes around a side, with the middle nodes in between.
fn outline(t: ElemType, nodes: &[u32]) -> Vec<u32> {
    let v = t.n_vertices();
    let has_middles = nodes.len() >= 2 * v && t.dim() == 2;
    match t.dim() {
        2 if has_middles => (0..v).flat_map(|i| [nodes[i], nodes[v + i]]).collect(),
        2 => nodes[..v].to_vec(),
        1 if nodes.len() == 3 => vec![nodes[0], nodes[2], nodes[1]],
        _ => nodes.to_vec(),
    }
}

/// A point with its value, named by the nodes it lies between, so that neighbours share it.
#[derive(Clone, Copy, Debug)]
struct Corner {
    x: [f64; 3],
    value: f64,
    /// Nodes and, for values by element, the element.
    key: Option<(u32, u32)>,
}

#[derive(Default)]
struct Builder {
    points: Vec<[f64; 3]>,
    values: Option<Vec<f64>>,
    on_nodes: bool,
    scene: Scene,
    made: HashMap<(u32, u32), u32>,
}

type Inside<'a> = &'a dyn Fn([f64; 3]) -> f64;

impl Builder {
    fn corner(&self, node: u32, elem: usize) -> Corner {
        let i = if self.on_nodes { node as usize } else { elem };
        let value = self.values.as_ref().and_then(|v| v.get(i));
        Corner {
            x: self.points[node as usize],
            value: value.copied().unwrap_or(f64::NAN),
            key: Some((node, if self.on_nodes { u32::MAX } else { elem as u32 })),
        }
    }
    fn mean(corners: &[Corner]) -> Corner {
        let n = corners.len() as f64;
        Corner {
            x: std::array::from_fn(|k| corners.iter().map(|c| c.x[k]).sum::<f64>() / n),
            value: corners.iter().map(|c| c.value).sum::<f64>() / n,
            key: None,
        }
    }
    fn between(a: &Corner, b: &Corner, t: f64) -> Corner {
        Corner {
            x: std::array::from_fn(|k| a.x[k] + t * (b.x[k] - a.x[k])),
            value: match a.value == b.value {
                true => a.value,
                false => a.value + t * (b.value - a.value),
            },
            key: None,
        }
    }
    fn push(&mut self, c: &Corner) -> u32 {
        if let Some(&i) = c.key.as_ref().and_then(|k| self.made.get(k)) {
            return i;
        }
        let i = self.scene.points.len() as u32;
        self.scene.points.push(c.x.map(|v| v as f32));
        self.scene.values.push(c.value as f32);
        if let Some(k) = c.key {
            self.made.insert(k, i);
        }
        i
    }
    /// The part of a convex polygon where `f` is positive.
    fn cut(polygon: &[Corner], f: &dyn Fn(&Corner) -> f64) -> Vec<Corner> {
        let mut out = Vec::with_capacity(polygon.len() + 1);
        for (i, a) in polygon.iter().enumerate() {
            let b = &polygon[(i + 1) % polygon.len()];
            let (fa, fb) = (f(a), f(b));
            if fa >= 0.0 {
                out.push(*a);
            }
            if (fa > 0.0 && fb < 0.0) || (fa < 0.0 && fb > 0.0) {
                out.push(Self::between(a, b, fa / (fa - fb)));
            }
        }
        out
    }
    fn line(&mut self, a: &Corner, b: &Corner, inside: Inside) {
        let (fa, fb) = (inside(a.x), inside(b.x));
        let (a, b) = match (fa >= 0.0, fb >= 0.0) {
            (true, true) => (*a, *b),
            (false, false) => return,
            (true, false) => (*a, Self::between(a, b, fa / (fa - fb))),
            (false, true) => (Self::between(a, b, fa / (fa - fb)), *b),
        };
        let l = [self.push(&a), self.push(&b)];
        self.scene.edges.push(l);
    }
    fn polygon(&mut self, p: &[Corner], owner: [u32; 2]) {
        if p.len() < 3 {
            return;
        }
        let i: Vec<u32> = p.iter().map(|c| self.push(c)).collect();
        for k in 1..i.len() - 1 {
            self.scene.triangles.push([i[0], i[k], i[k + 1]]);
            self.scene.owners.push(owner);
        }
    }

    fn face(
        &mut self,
        t: ElemType,
        nodes: &[u32],
        e: usize,
        owner: [u32; 2],
        inside: Inside,
        levels: &[f64],
        drawn: &mut HashSet<(u32, u32)>,
    ) {
        let ring: Vec<u32> = outline(t, nodes);
        let corners: Vec<Corner> = ring.iter().map(|&n| self.corner(n, e)).collect();
        let mut triangles: Vec<[Corner; 3]> = Vec::new();
        let c = |i: usize| self.corner(nodes[i], e);
        match t {
            ElemType::Tri3 => triangles.push([c(0), c(1), c(2)]),
            ElemType::Tri6 => {
                let six = [[0, 3, 5], [3, 1, 4], [5, 4, 2], [3, 4, 5]];
                triangles.extend(six.map(|t| t.map(c)));
            }
            _ => {
                // fans about the middle; the middle of a quadrilateral with 8 nodes has the
                // value of its shape functions there
                let middle = match t {
                    ElemType::Quad9 => c(8),
                    ElemType::Quad8 => {
                        let w = |i: usize| if i < 4 { -0.25 } else { 0.5 };
                        let all: Vec<Corner> = (0..8).map(c).collect();
                        let sum = |f: &dyn Fn(&Corner) -> f64| -> f64 {
                            (0..8).map(|i| w(i) * f(&all[i])).sum()
                        };
                        Corner {
                            x: std::array::from_fn(|k| sum(&|c| c.x[k])),
                            value: sum(&|c| c.value),
                            key: None,
                        }
                    }
                    _ => Self::mean(&corners),
                };
                for i in 0..corners.len() {
                    triangles.push([middle, corners[i], corners[(i + 1) % corners.len()]]);
                }
            }
        }
        for t in &triangles {
            let p = match t.iter().all(|c| inside(c.x) >= 0.0) {
                true => t.to_vec(),
                false => Self::cut(t, &|c| inside(c.x)),
            };
            self.polygon(&p, owner);
            self.level_lines(&p, levels);
        }
        for i in 0..ring.len() {
            let j = (i + 1) % ring.len();
            if drawn.insert((ring[i].min(ring[j]), ring[i].max(ring[j]))) {
                self.line(&corners[i], &corners[j], inside);
            }
        }
    }

    /// Lines of equal value across a polygon.
    fn level_lines(&mut self, p: &[Corner], levels: &[f64]) {
        for &l in levels {
            if let Some([a, b]) = level_line(p, l) {
                let l = [self.push(&a), self.push(&b)];
                self.scene.contours.push(l);
            }
        }
    }

    /// Cuts an element with the plane and with the surfaces of equal value.
    #[allow(clippy::too_many_arguments)]
    fn solid(
        &mut self,
        t: ElemType,
        nodes: &[u32],
        e: usize,
        owner: [u32; 2],
        inside: Option<Inside>,
        levels: &[f64],
        surfaces: &[f64],
    ) {
        let v = t.n_vertices();
        let corners: Vec<Corner> = nodes[..v].iter().map(|&n| self.corner(n, e)).collect();
        let crossed = |f: &dyn Fn(&Corner) -> f64| {
            let (mut above, mut below) = (false, false);
            corners.iter().for_each(|c| {
                above |= f(c) > 0.0;
                below |= f(c) < 0.0;
            });
            above && below
        };
        // with surfaces of equal value the cut only ends them
        let plane = inside.filter(|f| surfaces.is_empty() && crossed(&|c| f(c.x)));
        let surfaces: Vec<f64> = (surfaces.iter().copied())
            .filter(|l| crossed(&|c| c.value - l))
            .collect();
        if plane.is_none() && surfaces.is_empty() {
            return;
        }
        for tet in tetrahedra(t) {
            let tet = tet.map(|i| corners[i as usize]);
            if let Some(f) = plane {
                let p = level_face(&tet, &|c| f(c.x));
                self.polygon(&p, owner);
                self.level_lines(&p, levels);
            }
            for l in &surfaces {
                let mut p = level_face(&tet, &|c| c.value - l);
                if let Some(f) = inside {
                    p = Self::cut(&p, &|c| f(c.x));
                }
                self.polygon(&p, owner);
            }
        }
    }
}

/// Where a value crosses a convex polygon.
fn level_line(p: &[Corner], level: f64) -> Option<[Corner; 2]> {
    let mut out = Vec::new();
    for (i, a) in p.iter().enumerate() {
        let b = &p[(i + 1) % p.len()];
        // half-open, so that a corner on the level counts once
        if (a.value < level) != (b.value < level) && a.value.is_finite() && b.value.is_finite() {
            let t = (level - a.value) / (b.value - a.value);
            out.push(Builder::between(a, b, t));
        }
    }
    (out.len() == 2).then(|| [out[0], out[1]])
}

/// The triangle or quadrilateral where `f` is zero in a tetrahedron.
fn level_face(tet: &[Corner; 4], f: &dyn Fn(&Corner) -> f64) -> Vec<Corner> {
    let v = tet.each_ref().map(f);
    if v.iter().any(|x| !x.is_finite()) {
        return Vec::new();
    }
    let up: Vec<usize> = (0..4).filter(|&i| v[i] >= 0.0).collect();
    let down: Vec<usize> = (0..4).filter(|&i| v[i] < 0.0).collect();
    let at = |a: usize, b: usize| Builder::between(&tet[a], &tet[b], v[a] / (v[a] - v[b]));
    match (up.as_slice(), down.as_slice()) {
        (&[a], &[b, c, d]) | (&[b, c, d], &[a]) => vec![at(a, b), at(a, c), at(a, d)],
        (&[a, b], &[c, d]) => vec![at(a, c), at(a, d), at(b, d), at(b, c)],
        _ => Vec::new(),
    }
}

/// Tetrahedra that make up the element with straight sides.
fn tetrahedra(t: ElemType) -> &'static [[u8; 4]] {
    match t.linear() {
        ElemType::Tet4 => &[[0, 1, 2, 3]],
        ElemType::Pyramid5 => &[[0, 1, 2, 4], [0, 2, 3, 4]],
        ElemType::Prism6 => &[[0, 1, 2, 3], [1, 2, 3, 4], [2, 3, 4, 5]],
        ElemType::Hex8 => &[
            [0, 1, 2, 6],
            [0, 2, 3, 6],
            [0, 3, 7, 6],
            [0, 7, 4, 6],
            [0, 4, 5, 6],
            [0, 5, 1, 6],
        ],
        _ => &[],
    }
}

// ---- transport ----

/// First bytes of a scene that is sent, with the version of the format.
const MAGIC: &[u8; 8] = b"MRSCENE1";

impl Scene {
    /// Little-endian bytes: the counts, then the arrays.
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut out = MAGIC.to_vec();
        let counts = [
            self.points.len(),
            self.triangles.len(),
            self.edges.len(),
            self.contours.len(),
            self.marked.len(),
            self.dots.len(),
        ];
        counts
            .iter()
            .for_each(|&n| out.extend((n as u32).to_le_bytes()));
        for v in self.range.iter().chain(&self.range_all) {
            out.extend(v.to_le_bytes());
        }
        let mut reals = |v: &[f32]| v.iter().for_each(|x| out.extend(x.to_le_bytes()));
        reals(self.bounds.as_flattened());
        reals(self.points.as_flattened());
        reals(&self.values);
        let mut ints = |v: &[u32]| v.iter().for_each(|x| out.extend(x.to_le_bytes()));
        ints(self.triangles.as_flattened());
        ints(self.owners.as_flattened());
        ints(self.edges.as_flattened());
        ints(self.contours.as_flattened());
        self.marked
            .iter()
            .for_each(|(l, s)| ints(&[l[0], l[1], *s]));
        self.dots.iter().for_each(|(p, s)| ints(&[*p, *s]));
        out
    }

    /// Reads what [`Self::to_bytes`] writes; every index is checked.
    pub fn from_bytes(bytes: &[u8]) -> Option<Self> {
        let rest = bytes.strip_prefix(MAGIC.as_slice())?;
        let word = |i: usize| -> Option<[u8; 4]> { rest.get(4 * i..4 * i + 4)?.try_into().ok() };
        let mut n = [0usize; 6];
        for (i, n) in n.iter_mut().enumerate() {
            *n = u32::from_le_bytes(word(i)?) as usize;
        }
        let [np, nt, ne, nc, nm, nd] = n;
        let words = [6, 8, 6, 4 * np, 5 * nt, 2 * ne, 2 * nc, 3 * nm, 2 * nd];
        let total = words.iter().try_fold(0usize, |a, &b| a.checked_add(b))?;
        if rest.len() != total.checked_mul(4)? {
            return None;
        }
        let mut at = 6;
        let mut take = |k: usize| {
            let r = &rest[4 * at..4 * (at + k)];
            at += k;
            r
        };
        let reals = |b: &[u8]| -> Vec<f32> {
            let w = b.as_chunks::<4>().0.iter();
            w.map(|w| f32::from_le_bytes(*w)).collect()
        };
        let ints = |b: &[u8]| -> Vec<u32> {
            let w = b.as_chunks::<4>().0.iter();
            w.map(|w| u32::from_le_bytes(*w)).collect()
        };
        let ranges: Vec<f64> = (take(8).as_chunks::<8>().0.iter())
            .map(|w| f64::from_le_bytes(*w))
            .collect();
        let threes = |v: Vec<f32>| v.as_chunks::<3>().0.to_vec();
        let pairs = |v: Vec<u32>| v.as_chunks::<2>().0.to_vec();
        let bounds = threes(reals(take(6)));
        let s = Self {
            range: [ranges[0], ranges[1]],
            range_all: [ranges[2], ranges[3]],
            bounds: [bounds[0], bounds[1]],
            points: threes(reals(take(3 * np))),
            values: reals(take(np)),
            triangles: ints(take(3 * nt)).as_chunks::<3>().0.to_vec(),
            owners: pairs(ints(take(2 * nt))),
            edges: pairs(ints(take(2 * ne))),
            contours: pairs(ints(take(2 * nc))),
            marked: (ints(take(3 * nm)).as_chunks::<3>().0.iter())
                .map(|w| ([w[0], w[1]], w[2]))
                .collect(),
            dots: pairs(ints(take(2 * nd)))
                .iter()
                .map(|w| (w[0], w[1]))
                .collect(),
        };
        let ok = |i: u32| (i as usize) < np;
        let fine = s.triangles.as_flattened().iter().all(|&i| ok(i))
            && s.edges.as_flattened().iter().all(|&i| ok(i))
            && s.contours.as_flattened().iter().all(|&i| ok(i))
            && s.marked.iter().all(|(l, _)| ok(l[0]) && ok(l[1]))
            && s.dots.iter().all(|d| ok(d.0));
        fine.then_some(s)
    }
}

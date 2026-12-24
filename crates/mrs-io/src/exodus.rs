// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Exodus II model: mesh, sets and results, with conversion from and to [`Mesh`].

use crate::netcdf::{Data, File, Layout};
use mrs_core::{Error, Result};
use mrs_mesh::{ElemType, Mesh};
use std::io::{Read, Seek, SeekFrom, Write};
use std::path::Path;

/// Longest name stored.
const LEN_NAME: usize = 33;

#[derive(Clone, Debug, Default)]
pub struct Block {
    pub id: i64,
    pub name: String,
    pub elem_type: String,
    pub nodes_per_elem: usize,
    /// Zero-based nodes in Exodus order.
    pub conn: Vec<u32>,
}
impl Block {
    pub fn n_elems(&self) -> usize {
        self.conn
            .len()
            .checked_div(self.nodes_per_elem)
            .unwrap_or(0)
    }
}

/// A node set.
#[derive(Clone, Debug, Default)]
pub struct Set {
    pub id: i64,
    pub name: String,
    pub nodes: Vec<u32>,
}
/// A side set: zero-based element and Exodus side.
#[derive(Clone, Debug, Default)]
pub struct SideSet {
    pub id: i64,
    pub name: String,
    pub sides: Vec<(u32, u32)>,
}

/// Results at the stored times.
#[derive(Clone, Debug, Default)]
pub struct Results {
    pub times: Vec<f64>,
    pub nodal_names: Vec<String>,
    /// `nodal[var][step]`
    pub nodal: Vec<Vec<Vec<f64>>>,
    pub elem_names: Vec<String>,
    /// `elem[var][block][step]`; no steps where the variable is not defined on the block.
    pub elem: Vec<Vec<Vec<Vec<f64>>>>,
    pub global_names: Vec<String>,
    /// `global[var][step]`
    pub global: Vec<Vec<f64>>,
}

#[derive(Clone, Debug, Default)]
pub struct Exodus {
    pub dim: usize,
    /// `coords[axis][node]`
    pub coords: [Vec<f64>; 3],
    /// Numbers given to the nodes; empty if they are counted.
    pub node_numbers: Vec<u32>,
    /// Numbers given to the elements, in the order of the blocks; empty if they are counted.
    pub elem_numbers: Vec<u32>,
    pub blocks: Vec<Block>,
    pub node_sets: Vec<Set>,
    pub side_sets: Vec<SideSet>,
    pub results: Results,
}

/// A side that a file does not name.
const NO_SIDE: u32 = u32::MAX;

/// Element name in Exodus, and the position in Exodus order of each libMesh node.
fn element(t: ElemType) -> (&'static str, Vec<usize>) {
    let same = (0..t.n_nodes()).collect();
    use ElemType::*;
    match t {
        Point => ("SPHERE", same),
        Edge2 => ("EDGE2", same),
        Edge3 => ("EDGE3", same),
        Tri3 => ("TRI3", same),
        Tri6 => ("TRI6", same),
        Quad4 => ("QUAD4", same),
        Quad8 => ("QUAD8", same),
        Quad9 => ("QUAD9", same),
        Tet4 => ("TETRA4", same),
        Tet10 => ("TETRA10", same),
        Hex8 => ("HEX8", same),
        Hex20 => ("HEX20", same),
        Prism6 => ("WEDGE", same),
        Prism15 => ("WEDGE15", same),
        Prism18 => ("WEDGE18", same),
        Pyramid5 => ("PYRAMID5", same),
        Pyramid13 => ("PYRAMID13", same),
        Pyramid14 => ("PYRAMID14", same),
        Hex27 => (
            "HEX27",
            (0..20).chain([21, 25, 24, 26, 23, 22, 20]).collect(),
        ),
    }
}

fn element_type(name: &str, n: usize) -> Option<ElemType> {
    use ElemType::*;
    let n_ = name.to_ascii_uppercase();
    let is = |p: &[&str]| p.iter().any(|p| n_.starts_with(p));
    let all: &[ElemType] = if is(&["EDGE", "TRUSS", "BEAM", "BAR"]) {
        &[Edge2, Edge3]
    } else if is(&["TRI"]) {
        &[Tri3, Tri6]
    } else if is(&["QUAD", "SHELL"]) {
        &[Quad4, Quad8, Quad9]
    } else if is(&["TET"]) {
        &[Tet4, Tet10]
    } else if is(&["HEX"]) {
        &[Hex8, Hex20, Hex27]
    } else if is(&["WEDGE", "BEX_WEDGE"]) {
        &[Prism6, Prism15, Prism18]
    } else if is(&["PYRAMID"]) {
        &[Pyramid5, Pyramid13, Pyramid14]
    } else {
        &[]
    };
    all.iter().copied().find(|t| t.n_nodes() == n)
}

/// Exodus side (zero-based) -> libMesh side.
fn side_map(t: ElemType) -> &'static [u8] {
    match t.linear() {
        ElemType::Hex8 => &[1, 2, 3, 4, 0, 5],
        ElemType::Tet4 => &[1, 2, 3, 0],
        ElemType::Prism6 => &[1, 2, 3, 0, 4],
        ElemType::Pyramid5 => &[0, 1, 2, 3, 4],
        _ => &[0, 1, 2, 3],
    }
}

impl Exodus {
    pub fn read(path: &Path) -> Result<Self> {
        Self::from_file(&File::read(path)?)
            .map_err(|e| Error::new(e.kind, format!("{}: {}", path.display(), e.message)))
    }

    pub fn from_file(f: &File) -> Result<Self> {
        let bad = |m: String| Error::io(format!("not a valid Exodus file: {m}"));
        let dim = |n: &str| f.dims.get(n).copied().unwrap_or(0);
        let ints = |n: &str| f.vars.get(n).map(|v| v.data.ints()).unwrap_or_default();
        let reals = |n: &str| f.vars.get(n).map(|v| v.data.reals()).unwrap_or_default();
        let names = |n: &str| -> Vec<String> {
            let Some(v) = f.vars.get(n) else {
                return Vec::new();
            };
            let (Data::Text(b), Some(&w)) = (&v.data, v.shape.last()) else {
                return Vec::new();
            };
            b.chunks(w.max(1))
                .map(|c| {
                    let c = c.split(|&x| x == 0).next().unwrap_or(c);
                    String::from_utf8_lossy(c).trim_end().to_string()
                })
                .collect()
        };
        for n in ["num_el_blk", "num_node_sets", "num_side_sets"] {
            if dim(n) > f.vars.len() {
                return Err(bad(format!("{n} = {} without the data", dim(n))));
            }
        }
        let n_nodes = dim("num_nodes");
        let mut out = Self {
            dim: dim("num_dim"),
            ..Self::default()
        };
        if !(1..=3).contains(&out.dim) {
            return Err(bad(format!("{} dimensions", out.dim)));
        }
        if let Some(v) = f.vars.get("node_num_map") {
            let number = |&n: &i64| u32::try_from(n).unwrap_or(u32::MAX);
            out.node_numbers = v.data.ints().iter().map(number).collect();
        }
        if let Some(v) = f.vars.get("elem_num_map") {
            let number = |&n: &i64| u32::try_from(n).unwrap_or(u32::MAX);
            out.elem_numbers = v.data.ints().iter().map(number).collect();
        }
        let packed = reals("coord");
        for (k, axis) in ["coordx", "coordy", "coordz"]
            .iter()
            .enumerate()
            .take(out.dim)
        {
            out.coords[k] = if f.vars.contains_key(*axis) {
                reals(axis)
            } else {
                packed
                    .get(k * n_nodes..(k + 1) * n_nodes)
                    .unwrap_or_default()
                    .to_vec()
            };
            if out.coords[k].len() != n_nodes {
                return Err(bad(format!(
                    "{axis} has {} values for {n_nodes} nodes",
                    out.coords[k].len()
                )));
            }
        }
        let node = |i: i64| -> Result<u32> {
            let ok = i >= 1 && (i as usize) <= n_nodes;
            if ok {
                Ok((i - 1) as u32)
            } else {
                Err(bad(format!("node {i} does not exist")))
            }
        };
        let name_of = |list: &[String], i: usize| list.get(i).cloned().unwrap_or_default();
        let (ids, nm) = (ints("eb_prop1"), names("eb_names"));
        for b in 0..dim("num_el_blk") {
            let v = f.vars.get(&format!("connect{}", b + 1));
            let conn = v.map(|v| v.data.ints()).unwrap_or_default();
            out.blocks.push(Block {
                id: ids.get(b).copied().unwrap_or(b as i64 + 1),
                name: name_of(&nm, b),
                elem_type: v
                    .and_then(|v| v.atts.get("elem_type"))
                    .map(Data::text)
                    .unwrap_or_default(),
                nodes_per_elem: v.and_then(|v| v.shape.get(1)).copied().unwrap_or(0),
                conn: conn.into_iter().map(node).collect::<Result<_>>()?,
            });
        }
        let n_elems: usize = out.blocks.iter().map(Block::n_elems).sum();
        let (ids, nm) = (ints("ns_prop1"), names("ns_names"));
        for i in 0..dim("num_node_sets") {
            let nodes = ints(&format!("node_ns{}", i + 1));
            out.node_sets.push(Set {
                id: ids.get(i).copied().unwrap_or(i as i64 + 1),
                name: name_of(&nm, i),
                nodes: nodes.into_iter().map(node).collect::<Result<_>>()?,
            });
        }
        let (ids, nm) = (ints("ss_prop1"), names("ss_names"));
        for i in 0..dim("num_side_sets") {
            let (e, s) = (
                ints(&format!("elem_ss{}", i + 1)),
                ints(&format!("side_ss{}", i + 1)),
            );
            let sides = e
                .iter()
                .zip(&s)
                .map(|(&e, &s)| {
                    let ok = e >= 1 && (e as usize) <= n_elems && (s == -1 || (1..=6).contains(&s));
                    if ok {
                        // older versions of libMesh wrote -1 for all sides of pyramids; such a
                        // side is refused when the file becomes a mesh
                        Ok(((e - 1) as u32, (s - 1).try_into().unwrap_or(NO_SIDE)))
                    } else {
                        Err(bad(format!("side {e}/{s}")))
                    }
                })
                .collect::<Result<_>>()?;
            out.side_sets.push(SideSet {
                id: ids.get(i).copied().unwrap_or(i as i64 + 1),
                name: name_of(&nm, i),
                sides,
            });
        }
        let r = &mut out.results;
        r.times = reals("time_whole");
        let steps = |v: Vec<f64>, n: usize| -> Vec<Vec<f64>> {
            if n == 0 {
                Vec::new()
            } else {
                v.chunks(n).map(<[f64]>::to_vec).collect()
            }
        };
        r.nodal_names = names("name_nod_var");
        let all = reals("vals_nod_var"); // old layout: [step][var][node]
        for i in 0..r.nodal_names.len() {
            let name = format!("vals_nod_var{}", i + 1);
            r.nodal.push(if f.vars.contains_key(&name) {
                steps(reals(&name), n_nodes)
            } else {
                steps(all.clone(), n_nodes)
                    .into_iter()
                    .skip(i)
                    .step_by(r.nodal_names.len())
                    .collect()
            });
        }
        r.elem_names = names("name_elem_var");
        for i in 0..r.elem_names.len() {
            r.elem.push(
                out.blocks
                    .iter()
                    .enumerate()
                    .map(|(b, bl)| {
                        steps(
                            reals(&format!("vals_elem_var{}eb{}", i + 1, b + 1)),
                            bl.n_elems(),
                        )
                    })
                    .collect(),
            );
        }
        r.global_names = names("name_glo_var");
        let n = r.global_names.len();
        let g = reals("vals_glo_var");
        r.global = (0..n)
            .map(|i| g.iter().skip(i).step_by(n).copied().collect())
            .collect();
        Ok(out)
    }

    /// Elements of the file in the order in which `to_mesh` stores them: by their numbers.
    pub fn elem_order(&self) -> Vec<u32> {
        let n: usize = self.blocks.iter().map(Block::n_elems).sum();
        let mut order: Vec<u32> = (0..n as u32).collect();
        if self.elem_numbers.len() == n {
            order.sort_by_key(|&e| self.elem_numbers[e as usize]);
        }
        order
    }

    /// Adds the last values of variables of the elements to `m`, which [`Self::to_mesh`] made, as
    /// further numbers.
    pub fn add_integers(&self, m: &mut Mesh, names: &[String]) -> Result<()> {
        let order = self.elem_order();
        for name in names {
            let i = self.results.elem_names.iter().position(|n| n == name);
            let i =
                i.ok_or_else(|| Error::input(format!("Unable to locate variable named: {name}")))?;
            let blocks = &self.results.elem[i];
            let mut all: Vec<f64> = Vec::new();
            for (values, b) in blocks.iter().zip(&self.blocks) {
                // libMesh takes 0 where a block has no values
                let none = vec![0.0; b.n_elems()];
                all.extend(
                    values
                        .last()
                        .filter(|v| v.len() == none.len())
                        .unwrap_or(&none),
                );
            }
            let k = m.add_integer(name);
            for (to, &e) in m.integers[k].1.iter_mut().zip(&order) {
                let v = all[e as usize];
                if !(-1.0..=(1u64 << 53) as f64).contains(&v) {
                    return Err(Error::input(format!(
                        "{v} in the variable '{name}' is not a number of an element"
                    )));
                }
                *to = match v.round() {
                    -1.0 => mrs_mesh::NO_ID,
                    v => v as u64,
                };
            }
        }
        Ok(())
    }

    /// Mesh in libMesh numbering.
    pub fn to_mesh(&self) -> Result<Mesh> {
        // the dimension of the mesh is that of its elements, not of the coordinates
        let mut types = Vec::new();
        for b in &self.blocks {
            types.push(element_type(&b.elem_type, b.nodes_per_elem).ok_or_else(|| {
                Error::not_ported(format!(
                    "Exodus elements '{}' with {} nodes are not ported yet",
                    b.elem_type, b.nodes_per_elem
                ))
            })?);
        }
        let dim = types.iter().map(|t| t.dim()).max().unwrap_or(self.dim);
        let mut m = Mesh::new(dim);
        m.nodes = (0..self.coords[0].len())
            .map(|i| std::array::from_fn(|k| self.coords[k].get(i).copied().unwrap_or(0.0)))
            .collect();
        m.file_numbers.clone_from(&self.node_numbers);
        let order = self.elem_order();
        let mut place = vec![0; order.len()];
        for (k, &e) in order.iter().enumerate() {
            place[e as usize] = k as u32;
        }
        let maps: Vec<_> = types.iter().map(|&t| element(t).1).collect();
        let mut starts = vec![0];
        for b in &self.blocks {
            starts.push(starts[starts.len() - 1] + b.n_elems());
        }
        for &e in &order {
            let k = starts.partition_point(|&s| s <= e as usize) - 1;
            let b = &self.blocks[k];
            let c = &b.conn[(e as usize - starts[k]) * b.nodes_per_elem..];
            let nodes: Vec<u32> = maps[k].iter().map(|&k| c[k]).collect();
            m.add_elem(types[k], &nodes, b.id as i32);
        }
        for b in &self.blocks {
            if !b.name.is_empty() {
                m.block_names.insert(b.id as i32, b.name.clone());
            }
        }
        for s in &self.node_sets {
            m.node_sets.insert(s.id as i32, s.nodes.clone());
            if !s.name.is_empty() {
                m.boundary_names.insert(s.id as i32, s.name.clone());
            }
        }
        // sides 1 and 2 of a shell are its faces, its edges follow
        let faces: Vec<u32> = (self.blocks.iter())
            .flat_map(|b| {
                let shell = b.elem_type.to_ascii_uppercase().starts_with("SHELL");
                std::iter::repeat_n(if shell { 2 } else { 0 }, b.n_elems())
            })
            .collect();
        for s in &self.side_sets {
            let sides = s
                .sides
                .iter()
                .map(|&(e, k)| {
                    let t = m.types[place[e as usize] as usize];
                    let edge = k.checked_sub(faces[e as usize]);
                    match edge.and_then(|k| side_map(t).get(k as usize)) {
                        Some(&l) if (l as usize) < t.n_sides() => Ok((place[e as usize], l)),
                        _ => Err(Error::io(format!(
                            "side set {}: element {} has no side {}",
                            s.id,
                            e + 1,
                            i64::from(k) + 1
                        ))),
                    }
                })
                .collect::<Result<_>>()?;
            m.side_sets.insert(s.id as i32, sides);
            if !s.name.is_empty() {
                m.boundary_names.insert(s.id as i32, s.name.clone());
            }
        }
        Ok(m)
    }

    /// Mesh part of an Exodus file, with the original element of every Exodus element.
    pub fn from_mesh(m: &Mesh) -> (Self, Vec<u32>) {
        // like MOOSE, one-dimensional meshes are written in space for the sake of ParaView, others
        // up to the last direction in which they extend
        let extends = |d: &usize| {
            let x = || m.nodes.iter().map(|p| p[*d]);
            x().fold(f64::MIN, f64::max) - x().fold(f64::MAX, f64::min) >= 1e-12
        };
        let mut out = Self {
            dim: match m.dim {
                1 => 3,
                _ => (0..3).rev().find(extends).map_or(1, |d| d + 1),
            },
            ..Self::default()
        };
        for d in 0..out.dim {
            out.coords[d] = m.nodes.iter().map(|p| p[d]).collect();
        }
        let mut order = Vec::new();
        for id in m.blocks() {
            let mut elems: Vec<usize> =
                (0..m.n_elems()).filter(|&e| m.subdomain[e] == id).collect();
            elems.sort_by_key(|&e| m.types[e]);
            let Some(&first) = elems.first() else {
                continue;
            };
            let t = m.types[first];
            let (name, map) = element(t);
            let mut inv = vec![0; map.len()];
            map.iter().enumerate().for_each(|(l, &x)| inv[x] = l);
            out.blocks.push(Block {
                id: i64::from(id),
                name: m.block_names.get(&id).cloned().unwrap_or_default(),
                elem_type: name.into(),
                nodes_per_elem: t.n_nodes(),
                conn: elems
                    .iter()
                    .filter(|&&e| m.types[e] == t)
                    .flat_map(|&e| inv.iter().map(move |&l| m.elem(e)[l]))
                    .collect(),
            });
            order.extend(
                elems
                    .iter()
                    .filter(|&&e| m.types[e] == t)
                    .map(|&e| e as u32),
            );
        }
        let mut pos = vec![0u32; m.n_elems()];
        order
            .iter()
            .enumerate()
            .for_each(|(k, &e)| pos[e as usize] = k as u32);
        let name = |id: &i32| m.boundary_names.get(id).cloned().unwrap_or_default();
        out.node_sets = m
            .node_sets
            .iter()
            .map(|(id, n)| Set {
                id: i64::from(*id),
                name: name(id),
                nodes: n.clone(),
            })
            .collect();
        out.side_sets = m
            .side_sets
            .iter()
            .map(|(id, s)| SideSet {
                id: i64::from(*id),
                name: name(id),
                sides: s
                    .iter()
                    .map(|&(e, k)| {
                        let map = side_map(m.types[e as usize]);
                        let x = map.iter().position(|&l| l == k).unwrap_or(k as usize);
                        (pos[e as usize], x as u32)
                    })
                    .collect(),
            })
            .collect();
        (out, order)
    }
}

/// Writes a file step by step.
pub struct Writer {
    file: std::fs::File,
    /// Steps in the file, and the place of the next one among them.
    steps: u32,
    next: u32,
    /// Where the first step begins, once there is one.
    first: Option<u64>,
}

impl Writer {
    /// Creates the file with the mesh of `x` and the names of its results. `truth[v][b]` tells
    /// whether element variable `v` exists on block `b`.
    pub fn create(path: &Path, x: &Exodus, truth: &[Vec<bool>]) -> Result<Self> {
        let r = &x.results;
        let mut l = Layout::default();
        let pack = |names: &[String]| {
            let mut b = Vec::new();
            for (k, n) in names.iter().enumerate() {
                let mut cut = n.len().min(LEN_NAME - 1);
                while !n.is_char_boundary(cut) {
                    cut -= 1;
                }
                b.extend(&n.as_bytes()[..cut]);
                b.resize((k + 1) * LEN_NAME, 0);
            }
            Some(Data::Text(b))
        };
        let ints = |v: Vec<i64>| Some(Data::Int(v));
        l.dim("len_name", LEN_NAME);
        l.dim("time_step", 0);
        l.dim("num_dim", x.dim);
        l.dim("num_nodes", x.coords[0].len());
        l.dim("num_elem", x.blocks.iter().map(Block::n_elems).sum());
        l.dim("num_el_blk", x.blocks.len());
        l.att("api_version", Data::Real(vec![8.03]));
        l.att("version", Data::Real(vec![8.03]));
        l.att("floating_point_word_size", Data::Int(vec![8]));
        l.att("file_size", Data::Int(vec![1]));
        l.att("maximum_name_length", Data::Int(vec![LEN_NAME as i64 - 1]));
        l.att("int64_status", Data::Int(vec![0]));
        l.att("title", Data::Text(b"moose-rs".to_vec()));
        // the Exodus library takes the first variable of a file for a missing one, so that this
        // one, which it asks for by another way, must come before the coordinates
        l.var("time_whole", &["time_step"], None);
        for (k, c) in x.coords.iter().enumerate().take(x.dim) {
            l.var(
                ["coordx", "coordy", "coordz"][k],
                &["num_nodes"],
                Some(Data::Real(c.clone())),
            );
        }
        let axes: Vec<String> = ["x", "y", "z"][..x.dim]
            .iter()
            .map(|s| s.to_string())
            .collect();
        l.var("coor_names", &["num_dim", "len_name"], pack(&axes));
        let n = x.blocks.len();
        l.var("eb_status", &["num_el_blk"], ints(vec![1; n]));
        l.var(
            "eb_prop1",
            &["num_el_blk"],
            ints(x.blocks.iter().map(|b| b.id).collect()),
        );
        l.var_att("name", "ID");
        let names: Vec<String> = x.blocks.iter().map(|b| b.name.clone()).collect();
        l.var("eb_names", &["num_el_blk", "len_name"], pack(&names));
        for (i, b) in x.blocks.iter().enumerate() {
            let (e, p) = (
                format!("num_el_in_blk{}", i + 1),
                format!("num_nod_per_el{}", i + 1),
            );
            l.dim(&e, b.n_elems());
            l.dim(&p, b.nodes_per_elem);
            let conn = b.conn.iter().map(|&n| i64::from(n) + 1).collect();
            l.var(&format!("connect{}", i + 1), &[&e, &p], ints(conn));
            l.var_att("elem_type", &b.elem_type);
        }
        // a dimension of length zero would be the record dimension
        let node_sets: Vec<&Set> = x.node_sets.iter().filter(|s| !s.nodes.is_empty()).collect();
        if !node_sets.is_empty() {
            l.dim("num_node_sets", node_sets.len());
            l.var(
                "ns_status",
                &["num_node_sets"],
                ints(vec![1; node_sets.len()]),
            );
            l.var(
                "ns_prop1",
                &["num_node_sets"],
                ints(node_sets.iter().map(|s| s.id).collect()),
            );
            l.var_att("name", "ID");
            let names: Vec<String> = node_sets.iter().map(|s| s.name.clone()).collect();
            l.var("ns_names", &["num_node_sets", "len_name"], pack(&names));
            for (i, s) in node_sets.iter().enumerate() {
                let d = format!("num_nod_ns{}", i + 1);
                l.dim(&d, s.nodes.len());
                let v = s.nodes.iter().map(|&n| i64::from(n) + 1).collect();
                l.var(&format!("node_ns{}", i + 1), &[&d], ints(v));
            }
        }
        let side_sets: Vec<&SideSet> = x.side_sets.iter().filter(|s| !s.sides.is_empty()).collect();
        if !side_sets.is_empty() {
            l.dim("num_side_sets", side_sets.len());
            l.var(
                "ss_status",
                &["num_side_sets"],
                ints(vec![1; side_sets.len()]),
            );
            l.var(
                "ss_prop1",
                &["num_side_sets"],
                ints(side_sets.iter().map(|s| s.id).collect()),
            );
            l.var_att("name", "ID");
            let names: Vec<String> = side_sets.iter().map(|s| s.name.clone()).collect();
            l.var("ss_names", &["num_side_sets", "len_name"], pack(&names));
            for (i, s) in side_sets.iter().enumerate() {
                let d = format!("num_side_ss{}", i + 1);
                l.dim(&d, s.sides.len());
                let e = s.sides.iter().map(|&(e, _)| i64::from(e) + 1).collect();
                l.var(&format!("elem_ss{}", i + 1), &[&d], ints(e));
                let k = s.sides.iter().map(|&(_, k)| i64::from(k) + 1).collect();
                l.var(&format!("side_ss{}", i + 1), &[&d], ints(k));
            }
        }
        if !r.nodal_names.is_empty() {
            l.dim("num_nod_var", r.nodal_names.len());
            l.var(
                "name_nod_var",
                &["num_nod_var", "len_name"],
                pack(&r.nodal_names),
            );
            for i in 0..r.nodal_names.len() {
                l.var(
                    &format!("vals_nod_var{}", i + 1),
                    &["time_step", "num_nodes"],
                    None,
                );
            }
        }
        if !r.elem_names.is_empty() {
            l.dim("num_elem_var", r.elem_names.len());
            l.var(
                "name_elem_var",
                &["num_elem_var", "len_name"],
                pack(&r.elem_names),
            );
            let t = (0..n)
                .flat_map(|b| truth.iter().map(move |t| i64::from(t[b])))
                .collect();
            l.var("elem_var_tab", &["num_el_blk", "num_elem_var"], ints(t));
            for (v, t) in truth.iter().enumerate() {
                for b in (0..n).filter(|&b| t[b]) {
                    let d = format!("num_el_in_blk{}", b + 1);
                    l.var(
                        &format!("vals_elem_var{}eb{}", v + 1, b + 1),
                        &["time_step", &d],
                        None,
                    );
                }
            }
        }
        if !r.global_names.is_empty() {
            l.dim("num_glo_var", r.global_names.len());
            l.var(
                "name_glo_var",
                &["num_glo_var", "len_name"],
                pack(&r.global_names),
            );
            l.var("vals_glo_var", &["time_step", "num_glo_var"], None);
        }
        let io = |e: std::io::Error| Error::io(format!("cannot write '{}': {e}", path.display()));
        let mut file = std::fs::File::create(path).map_err(io)?;
        file.write_all(&l.encode()).map_err(io)?;
        Ok(Self {
            file,
            steps: 0,
            next: 0,
            first: None,
        })
    }

    /// Steps written so far, and the length of the file.
    pub fn extent(&self) -> Result<(u32, u64)> {
        let length = self.file.metadata()?.len();
        Ok(match self.first {
            // steps that were taken back do not count
            Some(first) if self.next < self.steps => {
                let size = length.saturating_sub(first) / u64::from(self.steps);
                (self.next, first + u64::from(self.next) * size)
            }
            _ => (self.steps, length),
        })
    }

    /// Goes on with a file as it was when it had this extent. `None` if it is not there any
    /// more, or shorter.
    pub fn reopen(path: &Path, (steps, length): (u32, u64)) -> Result<Option<Self>> {
        let io = |e: std::io::Error| Error::io(format!("cannot write '{}': {e}", path.display()));
        if !path.is_file() {
            return Ok(None);
        }
        let mut open = std::fs::OpenOptions::new();
        let mut file = open.read(true).write(true).open(path).map_err(io)?;
        let mut magic = [0; 3];
        if file.metadata()?.len() < length || file.read_exact(&mut magic).is_err() {
            return Ok(None);
        }
        if magic != *b"CDF" {
            return Ok(None);
        }
        file.set_len(length).map_err(io)?;
        file.seek(SeekFrom::Start(4))?;
        file.write_all(&steps.to_be_bytes()).map_err(io)?;
        Ok(Some(Self {
            file,
            steps,
            next: steps,
            first: None,
        }))
    }

    /// Steps written so far, without those that were taken back.
    pub fn next(&self) -> u32 {
        self.next
    }

    /// The next step replaces the one at this place. Later ones stay in the file until they
    /// are replaced too, as in the files that MOOSE writes.
    pub fn rewind(&mut self, next: u32) {
        self.next = next.min(self.steps);
    }

    /// Appends one time step: nodal values by variable, element values by variable and block
    /// (only where the variable exists), global values.
    pub fn append<'a>(
        &mut self,
        time: f64,
        nodal: impl Iterator<Item = &'a [f64]>,
        elem: impl Iterator<Item = &'a [f64]>,
        global: &'a [f64],
    ) -> Result<()> {
        let mut b: Vec<u8> = time.to_be_bytes().to_vec();
        for v in nodal.chain(elem).chain(std::iter::once(global)) {
            b.extend(v.iter().flat_map(|x| x.to_be_bytes()));
        }
        let size = b.len() as u64;
        let end = self.file.seek(SeekFrom::End(0))?;
        let first = end.saturating_sub(u64::from(self.steps) * size);
        let first = *self.first.get_or_insert(first);
        let at = first + u64::from(self.next) * size;
        self.file.seek(SeekFrom::Start(at))?;
        self.file.write_all(&b)?;
        self.next += 1;
        self.steps = self.steps.max(self.next);
        self.file.seek(SeekFrom::Start(4))?;
        self.file.write_all(&self.steps.to_be_bytes())?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use mrs_mesh::{Box3, generate, subdomain_box};

    #[test]
    fn mesh_and_results_round_trip() {
        let dir = std::env::temp_dir().join(format!("mrs-io-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        for t in [
            ElemType::Edge3,
            ElemType::Tri6,
            ElemType::Quad9,
            ElemType::Hex27,
        ] {
            let b = Box3 {
                dim: t.dim(),
                n: [3; 3],
                min: [0.0; 3],
                max: [1.0; 3],
                bias: [1.0; 3],
            };
            let mut m = generate(&b, t).unwrap();
            subdomain_box(&mut m, [0.0; 3], [0.4, 1.0, 1.0], 7, Some("inner"), true);
            let (mut x, order) = Exodus::from_mesh(&m);
            x.results.nodal_names = vec!["u".into()];
            x.results.elem_names = vec!["c".into()];
            x.results.global_names = vec!["p".into(), "a_name_of_exactly_thirty_two_char".into()];
            let path = dir.join(format!("{t:?}.e"));
            let mut w = Writer::create(&path, &x, &[vec![false, true]]).unwrap();
            let u: Vec<f64> = (0..m.n_nodes()).map(|i| i as f64).collect();
            let c: Vec<f64> = vec![2.5; x.blocks[1].n_elems()];
            for s in 0..3 {
                w.append(
                    f64::from(s),
                    [&u[..]].into_iter(),
                    [&c[..]].into_iter(),
                    &[1.0, 2.0],
                )
                .unwrap();
            }
            // the Exodus library cannot read coordinates that are the first variable
            let raw = std::fs::read(&path).unwrap();
            let at = |n: &[u8]| raw.windows(n.len()).position(|w| w == n).unwrap();
            assert!(at(b"time_whole") < at(b"coordx"));
            let y = Exodus::read(&path).unwrap();
            assert_eq!(y.results.times, [0.0, 1.0, 2.0]);
            assert_eq!(y.results.nodal[0][2], u);
            assert_eq!(y.results.elem[0][0], Vec::<Vec<f64>>::new());
            assert_eq!(y.results.elem[0][1][1], c);
            assert_eq!(y.results.global[1], [2.0; 3]);
            let mut back = y.to_mesh().unwrap();
            back.node_sets_from_side_sets();
            assert_eq!(back.nodes, m.nodes);
            for (k, &e) in order.iter().enumerate() {
                assert_eq!(back.elem(k), m.elem(e as usize), "{t:?}");
                assert_eq!(back.subdomain[k], m.subdomain[e as usize]);
            }
            assert_eq!(back.block_id("inner"), Some(7));
            assert_eq!(back.node_sets, m.node_sets);
            let left = m.boundary_id("left").unwrap();
            let mut a: Vec<_> = back.side_sets[&left]
                .iter()
                .map(|&(k, s)| (order[k as usize], s))
                .collect();
            a.sort_unstable();
            assert_eq!(a, m.side_sets[&left]);
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }
}

#[cfg(test)]
mod hostile {
    use super::*;

    #[test]
    fn counts_without_data_are_errors() {
        let f = File {
            dims: [("num_dim", 1), ("num_nodes", 0), ("num_el_blk", 1 << 32)]
                .map(|(n, v)| (n.to_string(), v))
                .into(),
            ..File::default()
        };
        assert!(Exodus::from_file(&f).is_err());
    }
}

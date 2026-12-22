// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE and libMesh at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Splitting of elements into tetrahedra, triangles and pyramids, and cuts along surfaces, after
//! `MooseMeshElementConversionUtils`, `CutMeshByLevelSetGeneratorBase` and libMesh's
//! `MeshTools::Modification::all_tri`.
//!
//! The diagonal of a quadrilateral face depends only on the numbers of its nodes, so that the
//! elements on its two sides fit.

use crate::ElemType::{self, *};
use crate::{Mesh, Point, delete_elements};
use mrs_core::{Error, Result};
use std::collections::{BTreeSet, HashMap};

mod line;
pub use line::{LineCut, cut_by_line, move_to_line};

/// Corners, each as its place in the split element, and for each side the side of that element it
/// lies on; `IN` marks a side inside.
type Part = ([usize; 4], [usize; 4]);
const IN: usize = 9;

/// Rotations of a hexahedron: the lowest node first, then its lowest neighbour as second.
const HEX_NODES: [[[usize; 8]; 3]; 8] = [
    [
        [0, 1, 2, 3, 4, 5, 6, 7],
        [0, 3, 7, 4, 1, 2, 6, 5],
        [0, 4, 5, 1, 3, 7, 6, 2],
    ],
    [
        [1, 0, 4, 5, 2, 3, 7, 6],
        [1, 2, 3, 0, 5, 6, 7, 4],
        [1, 5, 6, 2, 0, 4, 7, 3],
    ],
    [
        [2, 3, 0, 1, 6, 7, 4, 5],
        [2, 1, 5, 6, 3, 0, 4, 7],
        [2, 6, 7, 3, 1, 5, 4, 0],
    ],
    [
        [3, 2, 6, 7, 0, 1, 5, 4],
        [3, 0, 1, 2, 7, 4, 5, 6],
        [3, 7, 4, 0, 2, 6, 5, 1],
    ],
    [
        [4, 5, 1, 0, 7, 6, 2, 3],
        [4, 7, 6, 5, 0, 3, 2, 1],
        [4, 0, 3, 7, 5, 1, 2, 6],
    ],
    [
        [5, 4, 7, 6, 1, 0, 3, 2],
        [5, 6, 2, 1, 4, 7, 3, 0],
        [5, 1, 0, 4, 6, 2, 3, 7],
    ],
    [
        [6, 7, 3, 2, 5, 4, 0, 1],
        [6, 5, 4, 7, 2, 1, 0, 3],
        [6, 2, 1, 5, 7, 3, 0, 4],
    ],
    [
        [7, 6, 5, 4, 3, 2, 1, 0],
        [7, 4, 0, 3, 6, 5, 1, 2],
        [7, 3, 2, 6, 4, 0, 1, 5],
    ],
];

/// The tetrahedra of a rotated hexahedron, by the diagonals of its faces.
fn hex_parts(diagonals: [bool; 6]) -> Option<Vec<Part>> {
    const T: bool = true;
    const F: bool = false;
    const I: usize = IN;
    Some(match diagonals {
        [T, T, T, T, T, F] => vec![
            ([0, 1, 2, 6], [0, I, 2, I]),
            ([0, 5, 1, 6], [1, I, 2, I]),
            ([0, 4, 5, 6], [1, I, 5, I]),
            ([0, 2, 3, 7], [0, I, 3, 4]),
            ([0, 6, 2, 7], [I, I, 3, I]),
            ([0, 4, 6, 7], [I, 4, 5, I]),
        ],
        [T, T, T, T, F, F] => vec![
            ([0, 1, 2, 5], [0, 1, 2, I]),
            ([0, 2, 6, 5], [I, I, 2, I]),
            ([0, 6, 4, 5], [I, I, 5, 1]),
            ([0, 2, 3, 7], [0, I, 3, 4]),
            ([0, 6, 2, 7], [I, I, 3, I]),
            ([0, 4, 6, 7], [I, 4, 5, I]),
        ],
        [T, T, T, F, T, F] => vec![
            ([0, 1, 2, 6], [0, I, 2, I]),
            ([0, 5, 1, 6], [1, I, 2, I]),
            ([0, 4, 5, 6], [1, I, 5, I]),
            ([0, 7, 4, 6], [4, I, 5, I]),
            ([0, 3, 7, 6], [4, I, 3, I]),
            ([0, 2, 3, 6], [0, I, 3, I]),
        ],
        [T, F, T, T, T, F] => vec![
            ([0, 7, 4, 5], [4, I, 5, 1]),
            ([0, 6, 7, 5], [I, I, 5, I]),
            ([0, 1, 6, 5], [I, 1, 2, I]),
            ([0, 3, 7, 2], [4, 0, 3, I]),
            ([0, 7, 6, 2], [I, I, 3, I]),
            ([0, 6, 1, 2], [I, I, 2, 0]),
        ],
        [T, F, T, T, F, F] => vec![
            ([0, 1, 2, 5], [0, 1, 2, I]),
            ([0, 2, 3, 7], [0, I, 3, 4]),
            ([4, 7, 5, 0], [5, 4, I, 1]),
            ([5, 7, 6, 2], [5, I, 3, 2]),
            ([0, 2, 7, 5], [I, I, I, I]),
        ],
        [T, F, T, F, T, F] => vec![
            ([0, 7, 4, 5], [4, I, 5, 1]),
            ([0, 6, 7, 5], [I, I, 5, I]),
            ([0, 1, 6, 5], [I, 1, 2, I]),
            ([1, 6, 2, 0], [2, I, I, 0]),
            ([2, 6, 3, 0], [3, I, I, 0]),
            ([3, 6, 7, 0], [3, I, I, 4]),
        ],
        [T, F, T, F, F, F] => vec![
            ([0, 4, 5, 7], [1, 4, 5, I]),
            ([0, 5, 6, 7], [I, I, 5, I]),
            ([0, 6, 3, 7], [I, I, 3, 4]),
            ([0, 5, 1, 2], [1, I, 2, 0]),
            ([0, 6, 5, 2], [I, I, 2, I]),
            ([0, 3, 6, 2], [I, 0, 3, I]),
        ],
        _ => return None,
    })
}

/// Place of the least number.
fn least(ids: impl Iterator<Item = u32>) -> usize {
    let first = ids.enumerate().min_by_key(|&(i, id)| (id, i));
    first.map_or(0, |(i, _)| i)
}

/// The tetrahedra of a hexahedron, prism or pyramid whose nodes have these numbers; the corners
/// are places in the element.
fn tetrahedra(t: ElemType, ids: &[u32]) -> Option<Vec<Part>> {
    // whether a face is divided from its first corner
    let diagonal =
        |at: &[usize], q: [usize; 4]| least(q.iter().map(|&k| ids[at[k]])).is_multiple_of(2);
    let turned = |parts: Vec<Part>, nodes: &[usize], sides: &[usize]| {
        let side = |s: usize| sides.get(s).copied().unwrap_or(IN);
        (parts.into_iter())
            .map(|(n, s)| (n.map(|n| nodes[n]), s.map(side)))
            .collect()
    };
    let low = |n: usize| least(ids[..n].iter().copied());
    Some(match t {
        Hex8 => {
            const NEAR: [[usize; 3]; 8] = [
                [1, 3, 4],
                [0, 2, 5],
                [3, 1, 6],
                [2, 0, 7],
                [5, 7, 0],
                [4, 6, 1],
                [7, 5, 2],
                [6, 4, 3],
            ];
            let first = low(8);
            let second = least(NEAR[first].iter().map(|&n| ids[n]));
            let nodes = HEX_NODES[first][second];
            const FACES: [[usize; 4]; 6] = [
                [0, 1, 2, 3],
                [4, 5, 6, 7],
                [0, 1, 5, 4],
                [2, 3, 7, 6],
                [1, 2, 6, 5],
                [3, 0, 4, 7],
            ];
            let parts = hex_parts(FACES.map(|q| diagonal(&nodes, q)))?;
            // a side keeps its corners when the element turns
            let old = |s: usize| {
                let of = |t: usize, turn: &dyn Fn(usize) -> usize| -> BTreeSet<usize> {
                    let v = Hex8.side_vertices(t).iter();
                    v.map(|&n| turn(n as usize)).collect()
                };
                let here = of(s, &|n| nodes[n]);
                (0..6).find(|&t| of(t, &|n| n) == here).unwrap_or(IN)
            };
            let sides: [usize; 6] = std::array::from_fn(old);
            turned(parts, &nodes, &sides)
        }
        Prism6 => {
            const NODES: [[usize; 6]; 6] = [
                [0, 1, 2, 3, 4, 5],
                [1, 2, 0, 4, 5, 3],
                [2, 0, 1, 5, 3, 4],
                [3, 5, 4, 0, 2, 1],
                [4, 3, 5, 1, 0, 2],
                [5, 4, 3, 2, 1, 0],
            ];
            const SIDES: [[usize; 5]; 6] = [
                [0, 1, 2, 3, 4],
                [0, 2, 3, 1, 4],
                [0, 3, 1, 2, 4],
                [4, 3, 2, 1, 0],
                [4, 1, 3, 2, 0],
                [4, 2, 1, 3, 0],
            ];
            let first = low(6);
            let parts = if diagonal(&NODES[first], [1, 2, 5, 4]) {
                vec![
                    ([3, 5, 4, 0], [4, 3, IN, 1]),
                    ([1, 4, 5, 0], [2, 1, IN, IN]),
                    ([1, 5, 2, 0], [2, IN, 3, 0]),
                ]
            } else {
                vec![
                    ([3, 5, 4, 0], [4, 3, IN, 1]),
                    ([1, 4, 2, 0], [2, 1, IN, 0]),
                    ([2, 4, 5, 0], [2, IN, IN, 3]),
                ]
            };
            turned(parts, &NODES[first], &SIDES[first])
        }
        Pyramid5 => {
            let first = low(4);
            let turn: [usize; 5] = std::array::from_fn(|k| if k < 4 { (k + first) % 4 } else { 4 });
            let parts = vec![([0, 1, 2, 4], [4, 0, 1, IN]), ([0, 2, 3, 4], [4, IN, 2, 3])];
            turned(parts, &turn, &turn)
        }
        _ => return None,
    })
}

fn sub(a: Point, b: Point) -> Point {
    std::array::from_fn(|k| a[k] - b[k])
}
fn cross(a: Point, b: Point) -> Point {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn dot(a: Point, b: Point) -> f64 {
    (0..3).map(|k| a[k] * b[k]).sum()
}
fn unit(a: Point) -> Point {
    let l = dot(a, a).sqrt();
    a.map(|x| x / l)
}

/// Tolerance of `MooseUtils::absoluteFuzzyEqual`.
const TOLERANCE: f64 = 1e-12;

/// A mesh whose elements are being replaced. New elements come after the old ones.
struct Splitter<'a> {
    old: &'a Mesh,
    mesh: Mesh,
    gone: Vec<bool>,
    /// The original element of every new one.
    parents: Vec<usize>,
    /// Numbers of the nodes, which decide between the diagonals of a face.
    ids: Vec<u32>,
    /// Boundaries of every side that has one.
    on: HashMap<(u32, u8), Vec<i32>>,
    /// Middle of an element.
    centre: &'a dyn Fn(&Mesh, usize) -> Point,
}

impl<'a> Splitter<'a> {
    fn new(old: &'a Mesh, centre: &'a dyn Fn(&Mesh, usize) -> Point) -> Self {
        let mut on: HashMap<_, Vec<i32>> = HashMap::new();
        for (&id, set) in &old.side_sets {
            for &s in set {
                on.entry(s).or_default().push(id);
            }
        }
        Self {
            old,
            mesh: old.clone(),
            gone: vec![false; old.n_elems()],
            parents: Vec::new(),
            ids: old.renumbered_nodes(),
            on,
            centre,
        }
    }

    fn node(&mut self, p: Point) -> u32 {
        let n = self.mesh.nodes.len() as u32;
        self.mesh.nodes.push(p);
        self.ids.push(n);
        n
    }

    /// Adds an element in place of a part of `e`.
    fn add(&mut self, t: ElemType, nodes: &[u32], e: usize, block: i32) -> usize {
        let new = self.mesh.n_elems();
        self.mesh.add_elem(t, nodes, block);
        self.gone.push(false);
        let parent = match e.checked_sub(self.old.n_elems()) {
            Some(k) => self.parents[k],
            None => e,
        };
        self.parents.push(parent);
        new
    }

    /// Puts a side on the boundaries of a side of another element.
    fn copy_sides(&mut self, e: usize, s: usize, from: usize, of: usize) {
        if let Some(ids) = self.on.get(&(from as u32, of as u8)).cloned() {
            for id in ids {
                self.bound(e, s, id);
            }
        }
    }

    fn bound(&mut self, e: usize, s: usize, id: i32) {
        let at = (e as u32, s as u8);
        let ids = self.on.entry(at).or_default();
        if !ids.contains(&id) {
            ids.push(id);
            self.mesh.side_sets.entry(id).or_default().push(at);
        }
    }

    /// Splits an element into tetrahedra (`convert3DMeshToAllTet4`).
    fn divide(&mut self, e: usize) -> Result<Vec<usize>> {
        let t = self.mesh.types[e];
        if t == Tet4 {
            return Ok(vec![e]);
        }
        let nodes = self.mesh.elem(e).to_vec();
        let ids: Vec<u32> = nodes.iter().map(|&n| self.ids[n as usize]).collect();
        let parts = tetrahedra(t, &ids)
            .ok_or_else(|| Error::input(format!("Unexpected element type: {t:?}")))?;
        let block = self.mesh.subdomain[e];
        let mut out = Vec::new();
        for (corners, sides) in parts {
            let new = self.add(Tet4, &corners.map(|c| nodes[c]), e, block);
            for (s, of) in sides.into_iter().enumerate().filter(|(_, of)| *of != IN) {
                self.copy_sides(new, s, e, of);
            }
            out.push(new);
        }
        self.gone[e] = true;
        Ok(out)
    }

    /// Splits an element around its middle so that the listed sides become triangles and the
    /// others stay (`convertElem`). Tetrahedra go to the block `shift` above, pyramids to the
    /// one two times `shift` above.
    fn around(&mut self, e: usize, sides: &[usize], shift: i32) {
        let t = self.mesh.types[e];
        let block = self.mesh.subdomain[e];
        // the halves of a quadrilateral, seen from the other side
        let halves = |this: &Self, q: &[u32]| {
            let odd = least(q.iter().map(|&n| this.ids[n as usize])) % 2;
            let at = |k: usize| q[(k + 4 - odd) % 4];
            (odd, [[at(2), at(1), at(0)], [at(3), at(2), at(0)]])
        };
        match t {
            Hex8 | Prism6 => {
                let centre = (self.centre)(&self.mesh, e);
                let tip = self.node(centre);
                for s in 0..t.n_sides() {
                    let q = self.mesh.side_nodes(e, s);
                    if q.len() == 3 {
                        let new = self.add(Tet4, &[q[2], q[1], q[0], tip], e, block + shift);
                        self.copy_sides(new, 0, e, s);
                    } else if sides.contains(&s) {
                        for [a, b, c] in halves(self, &q).1 {
                            let new = self.add(Tet4, &[a, b, c, tip], e, block + shift);
                            self.copy_sides(new, 0, e, s);
                        }
                    } else {
                        let base = [q[3], q[2], q[1], q[0], tip];
                        let new = self.add(Pyramid5, &base, e, block + 2 * shift);
                        self.copy_sides(new, 4, e, s);
                    }
                }
            }
            Pyramid5 => {
                let q = self.mesh.side_nodes(e, 4);
                let tip = self.mesh.elem(e)[4];
                let (odd, two) = halves(self, &q);
                let new = two.map(|[a, b, c]| self.add(Tet4, &[a, b, c, tip], e, block + shift));
                self.copy_sides(new[0], 2 - odd, e, 0);
                let (part, s) = if odd == 1 { (1, 2) } else { (0, 1) };
                self.copy_sides(new[part], s, e, 1);
                self.copy_sides(new[1], 2 + odd, e, 2);
                let (part, s) = if odd == 1 { (0, 1) } else { (1, 3) };
                self.copy_sides(new[part], s, e, 3);
                self.copy_sides(new[0], 0, e, 4);
                self.copy_sides(new[1], 0, e, 4);
            }
            // tetrahedra have no other sides than triangles
            _ => return,
        }
        self.gone[e] = true;
    }

    fn finish(mut self) -> Mesh {
        let first = self.old.n_elems();
        self.mesh
            .inherit(self.old, first, self.parents.iter().copied());
        let mut out = delete_elements(&self.mesh, &self.gone, None);
        for (id, name) in &self.mesh.boundary_names {
            out.boundary_names.entry(*id).or_insert(name.clone());
        }
        out
    }

    /// Names the blocks of new elements (`assignConvertedElementsSubdomainNameSuffix`).
    fn name(&mut self, blocks: &[i32], shift: i32, names: &Suffixes) -> Result<()> {
        let left = (0..self.mesh.n_elems()).filter(|&e| !self.gone[e]);
        let present: BTreeSet<i32> = left.map(|e| self.mesh.subdomain[e]).collect();
        for &b in blocks {
            for (k, (suffix, kind)) in [(names.tets, "TET4"), (names.pyramids, "PYRAMID5")]
                .into_iter()
                .enumerate()
            {
                let id = b + (k as i32 + 1) * shift;
                if !present.contains(&id) {
                    continue;
                }
                let old = self.mesh.block_names.get(&b).cloned();
                let new = format!("{}_{suffix}", old.unwrap_or_else(|| b.to_string()));
                if self.mesh.block_names.values().any(|n| *n == new) {
                    return Err(Error::input(format!(
                        "This suffix for converted {kind} elements results in a subdomain name, {new}, that already exists in the mesh. Please choose a different suffix."
                    )));
                }
                self.mesh.block_names.insert(id, new);
            }
        }
        Ok(())
    }
}

/// What the names of the blocks of converted elements end with.
#[derive(Clone, Copy, Debug)]
pub struct Suffixes<'a> {
    pub tets: &'a str,
    pub pyramids: &'a str,
}

fn linear(m: &Mesh, e: usize) -> Result<()> {
    if m.types[e].is_linear() {
        return Ok(());
    }
    Err(Error::input(
        "Only first order elements are supported for cutting.",
    ))
}

/// Splits every element of a three-dimensional mesh into tetrahedra.
pub fn all_tets(m: &Mesh) -> Result<Mesh> {
    let centre = |m: &Mesh, e: usize| m.centroid(e);
    let mut x = Splitter::new(m, &centre);
    for e in 0..m.n_elems() {
        linear(m, e)?;
        x.divide(e)?;
    }
    Ok(x.finish())
}

/// Number of the block above all blocks.
fn next_block(m: &Mesh) -> i32 {
    m.subdomain.iter().max().map_or(0, |b| b + 1)
}

/// The largest shift of block numbers fits into libMesh's 16-bit block numbers.
pub fn blocks_fit(m: &Mesh) -> bool {
    next_block(m) <= i32::from(u16::MAX) / 3
}

/// Converts layers of elements at boundaries so that the boundaries consist of triangles. The
/// layers become tetrahedra; the last one also pyramids, which fit the other elements.
pub fn transition(
    m: &Mesh,
    boundaries: &[i32],
    layers: usize,
    external: bool,
    names: &Suffixes,
    centre: &dyn Fn(&Mesh, usize) -> Point,
) -> Result<Mesh> {
    let shift = next_block(m);
    let near = m.neighbors();
    let back = |e: usize, o: u32| {
        let of = near[o as usize].iter().position(|n| *n == Some(e as u32));
        of.unwrap_or(0)
    };
    let sides: BTreeSet<(u32, u8)> = (boundaries.iter())
        .filter_map(|b| m.side_sets.get(b))
        .flatten()
        .copied()
        .collect();
    let mut last: Vec<(usize, Vec<usize>)> = Vec::new();
    let mut place: HashMap<usize, usize> = HashMap::new();
    let mut convert = |e: usize, s: usize| {
        let k = *place.entry(e).or_insert(last.len());
        if k == last.len() {
            last.push((e, Vec::new()));
        }
        last[k].1.push(s);
    };
    let mut first = BTreeSet::new();
    for (e, s) in sides {
        let (e, s) = (e as usize, s as usize);
        if !m.types[e].is_linear() {
            return Err(Error::input(
                "The provided boundary set contains non-linear side elements, which is not supported.",
            ));
        }
        first.insert(e);
        let other = near[e][s];
        if let Some(o) = other {
            if external {
                return Err(Error::input(
                    "The provided boundary contains non-external sides, which is required when external_boundaries_checking is enabled.",
                ));
            }
            first.insert(o as usize);
        }
        if layers == 1 && m.types[e].side_type(s) == Quad4 {
            convert(e, s);
            if let Some(o) = other {
                convert(o as usize, back(e, o));
            }
        }
    }
    let mut seen = first.clone();
    let mut all = vec![first];
    while all.len() < layers && all.last().is_some_and(|l| !l.is_empty()) {
        let mut next = BTreeSet::new();
        for &e in all.iter().next_back().into_iter().flatten() {
            for o in near[e].iter().flatten() {
                if seen.insert(*o as usize) {
                    next.insert(*o as usize);
                }
            }
        }
        all.push(next);
    }
    if all.last().is_some_and(BTreeSet::is_empty) {
        all.pop();
    }
    if layers > all.len() {
        return Err(Error::input(
            "There is fewer layers of elements in the input mesh than the requested number of layers to convert.",
        ));
    }
    let inner = all.len().saturating_sub(1);
    let mut x = Splitter::new(m, centre);
    for &e in all[..inner].iter().flatten() {
        if m.types[e] != Tet4 {
            x.mesh.subdomain[e] += shift;
            x.divide(e)?;
        }
    }
    if inner > 0 {
        for &e in &all[inner] {
            for (s, o) in near[e].iter().enumerate() {
                if o.is_some_and(|o| all[inner - 1].contains(&(o as usize))) {
                    convert(e, s);
                }
            }
        }
    }
    for (e, sides) in &last {
        x.around(*e, sides, shift);
    }
    x.name(&m.blocks(), shift, names)?;
    Ok(x.finish())
}

/// A cut along the surface where a function vanishes; the part where it is negative stays.
pub struct Cut<'a> {
    pub surface: &'a dyn Fn(Point) -> f64,
    /// Boundary of the new sides.
    pub face: i32,
    /// Convert only the elements at the cut, with names for their blocks.
    pub transition: Option<Suffixes<'a>>,
}

impl Cut<'_> {
    /// Sign of the function, zero within the tolerance.
    fn place(&self, p: Point) -> i8 {
        let v = (self.surface)(p);
        i8::from(v > TOLERANCE) - i8::from(v < -TOLERANCE)
    }
    /// The point of the surface between two points on its two sides, by bisection.
    fn between(&self, mut a: Point, mut b: Point) -> Result<Point> {
        let (mut u, mut v) = ((self.surface)(a), (self.surface)(b));
        let mut mid = a;
        while u.abs() + v.abs() > TOLERANCE {
            let next = std::array::from_fn(|k| 0.5 * (a[k] + b[k]));
            if next == mid {
                // no number lies between the two points
                break;
            }
            mid = next;
            let w = (self.surface)(mid);
            if w == 0.0 {
                break;
            } else if w.is_nan() {
                return Err(Error::input(format!(
                    "the level set has no value at {mid:?}"
                )));
            } else if w * u < 0.0 {
                (b, v) = (mid, w);
            } else {
                (a, u) = (mid, w);
            }
        }
        Ok(mid)
    }
}

/// Nodes on the surface, found again by their place.
#[derive(Default)]
struct OnSurface(HashMap<[i64; 3], Vec<u32>>);

impl OnSurface {
    fn get(&mut self, x: &mut Splitter, p: Point) -> u32 {
        const H: f64 = 1e-6;
        let cell = |p: Point| p.map(|c| (c / H).floor() as i64);
        for i in 0..8 {
            let near = std::array::from_fn(|k| p[k] + [-TOLERANCE, TOLERANCE][i >> k & 1]);
            for &n in self.0.get(&cell(near)).into_iter().flatten() {
                let d = sub(x.mesh.nodes[n as usize], p);
                if dot(d, d).sqrt() <= TOLERANCE {
                    return n;
                }
            }
        }
        let n = x.node(p);
        self.0.entry(cell(p)).or_default().push(n);
        n
    }
}

/// Cuts a three-dimensional mesh of linear elements.
pub fn cut(m: &Mesh, by: &Cut, centre: &dyn Fn(&Mesh, usize) -> Point) -> Result<Mesh> {
    let shift = next_block(m);
    let mut x = Splitter::new(m, centre);
    let place: Vec<i8> = m.nodes.iter().map(|&p| by.place(p)).collect();
    // elements to convert, with whether the surface touches them
    let mut convert = Vec::new();
    let mut touched = vec![false; m.n_elems()];
    for e in 0..m.n_elems() {
        let v = &m.elem(e)[..m.types[e].n_vertices()];
        let out = v.iter().filter(|&&n| place[n as usize] >= 0).count();
        if out == v.len() {
            x.gone[e] = true;
            continue;
        }
        linear(m, e)?;
        touched[e] = out > 0;
        if by.transition.is_none() || out > 0 {
            convert.push(e);
            if by.transition.is_some() && m.types[e] != Tet4 {
                x.mesh.subdomain[e] += shift;
            }
        }
    }
    let mut last: Vec<(usize, Vec<usize>)> = Vec::new();
    if by.transition.is_some() {
        let near = m.neighbors();
        let mut found: HashMap<usize, usize> = HashMap::new();
        for &e in &convert {
            for (s, o) in near[e].iter().enumerate() {
                let Some(o) = o.map(|o| o as usize) else {
                    continue;
                };
                if m.types[e].side_type(s) != Quad4 || x.gone[o] || touched[o] {
                    continue;
                }
                let back = near[o].iter().position(|n| *n == Some(e as u32));
                let k = *found.entry(o).or_insert(last.len());
                if k == last.len() {
                    last.push((o, Vec::new()));
                }
                last[k].1.extend(back);
            }
        }
    }
    let mut tets = Vec::new();
    for e in convert {
        let new = x.divide(e)?;
        if touched[e] {
            tets.extend(new);
        }
    }
    for (e, sides) in &last {
        x.around(*e, sides, shift);
    }
    let mut nodes = OnSurface::default();
    for e in tets {
        cut_tet(&mut x, e, by, &mut nodes)?;
    }
    if let Some(names) = &by.transition {
        x.name(&m.blocks(), shift, names)?;
    }
    Ok(x.finish())
}

/// Cuts one tetrahedron (`tet4ElemCutter`).
fn cut_tet(x: &mut Splitter, e: usize, by: &Cut, nodes: &mut OnSurface) -> Result<()> {
    let normal = |x: &Splitter, e: usize, s: usize| {
        let v = x.mesh.side_nodes(e, s);
        let [a, b, c] = [0, 1, 2].map(|k| x.mesh.nodes[v[k] as usize]);
        unit(cross(sub(b, a), sub(c, b)))
    };
    let old: [Point; 4] = std::array::from_fn(|s| normal(x, e, s));
    let all = x.mesh.elem(e).to_vec();
    let place = |x: &Splitter, n: u32| by.place(x.mesh.nodes[n as usize]);
    let at = |x: &Splitter, sign: i8| -> Vec<u32> {
        let v = all.iter().copied();
        v.filter(|&n| place(x, n) == sign).collect()
    };
    let (inside, on, outside) = (at(x, -1), at(x, 0), at(x, 1));
    let face = |x: &mut Splitter, e: usize| {
        for s in 0..4 {
            let v = x.mesh.side_nodes(e, s);
            if v.iter().all(|&n| place(x, n) == 0) {
                x.bound(e, s, by.face);
            }
        }
    };
    if outside.is_empty() {
        if on.len() == 3 {
            face(x, e);
        }
        return Ok(());
    }
    x.gone[e] = true;
    if inside.is_empty() {
        return Ok(());
    }
    let mut new = |x: &mut Splitter, a: u32, b: u32| -> Result<u32> {
        let p = by.between(x.mesh.nodes[a as usize], x.mesh.nodes[b as usize])?;
        Ok(nodes.get(x, p))
    };
    let split = |x: &Splitter, t: ElemType, v: Vec<u32>| -> Vec<[u32; 4]> {
        let ids: Vec<u32> = v.iter().map(|&n| x.ids[n as usize]).collect();
        let parts = tetrahedra(t, &ids).unwrap_or_default();
        parts.into_iter().map(|(c, _)| c.map(|c| v[c])).collect()
    };
    let parts: Vec<[u32; 4]> = match (&inside[..], &outside[..]) {
        (&[i], &[a, b, c]) => {
            vec![[i, new(x, a, i)?, new(x, b, i)?, new(x, c, i)?]]
        }
        (&[i, j], &[a, b]) => {
            let [ai, aj] = [new(x, a, i)?, new(x, a, j)?];
            let [bi, bj] = [new(x, b, i)?, new(x, b, j)?];
            split(x, Prism6, vec![j, bj, aj, i, bi, ai])
        }
        (&[i, j, k], &[a]) => {
            let v = vec![i, j, k, new(x, i, a)?, new(x, j, a)?, new(x, k, a)?];
            split(x, Prism6, v)
        }
        (&[i], &[a]) => vec![[new(x, i, a)?, on[0], on[1], i]],
        (&[i], &[a, b]) => vec![[new(x, a, i)?, new(x, b, i)?, on[0], i]],
        (&[i, j], &[a]) => {
            let (ia, ja) = (new(x, i, a)?, new(x, j, a)?);
            split(x, Pyramid5, vec![i, j, ja, ia, on[0]])
        }
        _ => return Err(Error::solve("unexpected cut of a tetrahedron")),
    };
    let block = x.mesh.subdomain[e];
    for mut part in parts {
        let [a, b, c, d] = part.map(|n| x.mesh.nodes[n as usize]);
        if dot(cross(sub(b, a), sub(c, a)), sub(d, a)) < 0.0 {
            part.swap(0, 1);
        }
        let new = x.add(Tet4, &part, e, block);
        for s in 0..4 {
            let n = normal(x, new, s);
            for (of, o) in old.iter().enumerate() {
                if (dot(n, *o) - 1.0).abs() <= TOLERANCE {
                    x.copy_sides(new, s, e, of);
                }
            }
        }
        face(x, new);
    }
    Ok(())
}

/// Splits quadrilaterals into triangles, and hexahedra and prisms into tetrahedra
/// (`MeshTools::Modification::all_tri`). Simplices stay as they are.
pub fn simplices(m: &Mesh) -> Result<Mesh> {
    let centre = |m: &Mesh, e: usize| m.centroid(e);
    let mut x = Splitter::new(m, &centre);
    for e in 0..m.n_elems() {
        let t = m.types[e];
        let mut v = m.elem(e).to_vec();
        let ids: Vec<u32> = v.iter().map(|&n| x.ids[n as usize]).collect();
        let far = |a: usize, b: usize| {
            let d = sub(m.nodes[v[a] as usize], m.nodes[v[b] as usize]);
            dot(d, d).sqrt()
        };
        let (kind, parts): (ElemType, Vec<Vec<usize>>) = match t {
            Edge2 | Edge3 | Tri3 | Tri6 | Tet4 | Tet10 | Point => continue,
            Quad4 if far(0, 2) < far(1, 3) => (Tri3, vec![vec![0, 1, 2], vec![0, 2, 3]]),
            Quad4 => (Tri3, vec![vec![0, 1, 3], vec![1, 2, 3]]),
            Quad8 | Quad9 => {
                let short = far(0, 2) < far(1, 3);
                if t == Quad8 {
                    let c = m.centroid(e);
                    v.push(x.node(c));
                }
                let parts = match (short, t) {
                    (true, _) => vec![vec![0, 1, 2, 4, 5, 8], vec![0, 2, 3, 8, 6, 7]],
                    (_, Quad8) => vec![vec![3, 0, 1, 7, 4, 8], vec![1, 2, 3, 5, 6, 8]],
                    _ => vec![vec![0, 1, 3, 4, 8, 7], vec![1, 2, 3, 5, 6, 8]],
                };
                (Tri6, parts)
            }
            Hex8 => {
                let mut parts = hex_from_highest(&ids);
                for p in &mut parts {
                    let at = |k: usize| m.nodes[v[p[k]] as usize];
                    let (a, b, c, d) = (at(0), at(1), at(2), at(3));
                    if dot(cross(sub(b, a), sub(c, a)), sub(d, a)) < 0.0 {
                        p.swap(0, 2);
                    }
                }
                (Tet4, parts.into_iter().map(|p| p.to_vec()).collect())
            }
            Prism6 => (Tet4, prism_from_highest(&ids)),
            Prism18 => {
                // the nodes of second order lie between the corners
                let middle = |a: usize, b: usize| {
                    (6..18).find(|&n| {
                        let of = if n < 15 {
                            Prism18.vertices_around(n).collect::<Vec<_>>()
                        } else {
                            Vec::new()
                        };
                        if n < 15 {
                            return of == [a.min(b), a.max(b)];
                        }
                        let face = Prism18.side_nodes(n - 14);
                        let [i, j] = [a, b].map(|c| face.iter().position(|&f| f as usize == c));
                        i.zip(j)
                            .is_some_and(|(i, j)| i < 4 && j < 4 && i.abs_diff(j) == 2)
                    })
                };
                let parts = prism_from_highest(&ids).into_iter().map(|c| {
                    let ends = [(0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3)];
                    let mids = ends.iter().filter_map(|&(a, b)| middle(c[a], c[b]));
                    c.iter().copied().chain(mids).collect()
                });
                (Tet10, parts.collect())
            }
            _ => {
                return Err(Error::input(format!(
                    "Error, encountered unimplemented element {} in MeshTools::Modification::all_tri()...",
                    format!("{t:?}").to_uppercase()
                )));
            }
        };
        for part in parts {
            let nodes: Vec<u32> = part.iter().map(|&k| v[k]).collect();
            let new = x.add(kind, &nodes, e, m.subdomain[e]);
            for s in 0..kind.n_sides() {
                let side = kind.side_vertices(s);
                for of in 0..t.n_sides() {
                    let big = t.side_nodes(of);
                    if side
                        .iter()
                        .all(|&k| big.contains(&(part[k as usize] as u8)))
                    {
                        x.copy_sides(new, s, e, of);
                    }
                }
            }
        }
        x.gone[e] = true;
    }
    Ok(x.finish())
}

/// Corners of the tetrahedra of a prism; each side is divided from its highest node.
fn prism_from_highest(ids: &[u32]) -> Vec<Vec<usize>> {
    let first = |a: usize, b: usize, c: usize, d: usize| ids[a].max(ids[b]) > ids[c].max(ids[d]);
    let up = first(1, 5, 2, 4);
    let parts = match (first(0, 4, 1, 3), first(0, 5, 2, 3), up) {
        (true, true, true) => [[0, 4, 5, 3], [0, 4, 1, 5], [0, 1, 2, 5]],
        (true, true, false) => [[0, 4, 5, 3], [0, 4, 2, 5], [0, 1, 2, 4]],
        (true, false, _) => [[0, 4, 2, 3], [3, 4, 2, 5], [0, 1, 2, 4]],
        (false, true, _) => [[1, 3, 4, 5], [1, 0, 3, 5], [0, 1, 2, 5]],
        (false, false, true) => [[0, 1, 2, 3], [3, 1, 2, 5], [1, 3, 4, 5]],
        (false, false, false) => [[0, 1, 2, 3], [2, 3, 4, 5], [3, 1, 2, 4]],
    };
    parts.map(|p| p.to_vec()).to_vec()
}

/// Corners of the five or six tetrahedra of a hexahedron; each side is divided from its highest
/// node.
fn hex_from_highest(ids: &[u32]) -> Vec<[usize; 4]> {
    const OPPOSITE: [usize; 8] = [6, 7, 4, 5, 2, 3, 0, 1];
    const NEAR: [[usize; 3]; 8] = [
        [1, 3, 4],
        [0, 2, 5],
        [1, 3, 6],
        [0, 2, 7],
        [0, 5, 7],
        [1, 4, 6],
        [2, 5, 7],
        [3, 4, 6],
    ];
    let highest = |at: &[usize]| at.iter().copied().max_by_key(|&n| ids[n]).unwrap_or(0);
    let top = highest(&[0, 1, 2, 3, 4, 5, 6, 7]);
    let near = &NEAR[top];
    let sides = (0..6).map(|s| -> Vec<usize> {
        let v = Hex8.side_vertices(s).iter();
        v.map(|&n| n as usize).collect()
    });
    let mut out = Vec::new();
    let mut gaps = Vec::new();
    for side in sides.filter(|s| !s.contains(&top)) {
        let a = highest(&side);
        let k = side.iter().position(|&n| n == a).unwrap_or(0);
        let b = side[(k + 2) % 4];
        let rest = [side[(k + 1) % 4], side[(k + 3) % 4]];
        if near.contains(&a) || near.contains(&b) {
            // in the order of the side
            let turned =
                side.iter().position(|n| *n == rest[0]) > side.iter().position(|n| *n == rest[1]);
            let [c, d] = if turned { [rest[1], rest[0]] } else { rest };
            out.extend([[top, a, b, c], [top, a, b, d]]);
        } else {
            let corner = side.iter().copied().find(|n| near.contains(n));
            out.push([top, a, b, corner.unwrap_or(rest[0])]);
            gaps.push([top, a, b, OPPOSITE[top]]);
        }
    }
    if out.len() == 3 {
        let [a, b, c] = NEAR[OPPOSITE[top]];
        out.extend([[a, b, c, OPPOSITE[top]], [a, b, c, top]]);
    } else {
        out.extend(gaps);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Box3, generate};

    fn volume(m: &Mesh, e: usize) -> f64 {
        let v = m.elem(e);
        let [a, b, c, d] = [0, 1, 2, 3].map(|k| m.nodes[v[k] as usize]);
        dot(cross(sub(b, a), sub(c, a)), sub(d, a)) / 6.0
    }

    /// The parts fill the element, fit each other and keep the boundary for every order of the
    /// node numbers.
    #[test]
    fn parts_fill_elements_and_fit() {
        for t in [Hex8, Prism6, Pyramid5] {
            let b = Box3 {
                dim: 3,
                n: [3, 2, 2],
                min: [0.0; 3],
                max: [1.0; 3],
                bias: [1.0; 3],
            };
            let mut m = generate(&b, t).unwrap();
            // a mesh with other numbers
            let n = m.n_nodes() as u32;
            for step in [1, 7, 23] {
                let to = |k: u32| k * step % n;
                assert!((0..n).map(to).collect::<BTreeSet<_>>().len() == n as usize);
                let mut order: Vec<u32> = (0..n).collect();
                order.sort_by_key(|&k| to(k));
                m.file_numbers = (0..n).map(to).collect();
                m.keeps_numbers = true;
                let split = [all_tets(&m).unwrap()];
                let more = (t != Pyramid5).then(|| simplices(&m).unwrap());
                for x in split.iter().chain(&more) {
                    let v: Vec<f64> = (0..x.n_elems()).map(|e| volume(x, e)).collect();
                    let all: f64 = v.iter().sum();
                    assert!(v.iter().all(|v| *v > 1e-9), "{t:?} {step} {v:?}");
                    assert!((all - 1.0).abs() < 1e-12, "{t:?} {all}");
                    // sides without a neighbour are those of the boundary
                    let free = x
                        .neighbors()
                        .iter()
                        .flatten()
                        .filter(|n| n.is_none())
                        .count();
                    let bound: usize = x.side_sets.values().map(Vec::len).sum();
                    assert_eq!(free, bound, "{t:?} {step}");
                }
            }
        }
    }

    #[test]
    fn a_cut_leaves_one_part_with_a_new_boundary() {
        for (t, transition) in [
            (Hex8, false),
            (Hex8, true),
            (Prism6, true),
            (Pyramid5, true),
            (Tet4, true),
        ] {
            let b = Box3 {
                dim: 3,
                n: [4; 3],
                min: [0.0; 3],
                max: [1.0; 3],
                bias: [1.0; 3],
            };
            let m = generate(&b, t).unwrap();
            let by = Cut {
                surface: &|p| p[0] + p[1] + p[2] - 1.1,
                face: 77,
                transition: transition.then_some(Suffixes {
                    tets: "t",
                    pyramids: "p",
                }),
            };
            let x = cut(&m, &by, &|m, e| m.centroid(e)).unwrap();
            let free = x
                .neighbors()
                .iter()
                .flatten()
                .filter(|n| n.is_none())
                .count();
            let bound: usize = x.side_sets.values().map(Vec::len).sum();
            assert_eq!(free, bound, "{t:?}");
            // the area of the cut, a triangle without its corners
            let area: f64 = x.side_sets[&77]
                .iter()
                .map(|&(e, s)| {
                    let v = x.side_nodes(e as usize, s as usize);
                    let [a, b, c] = [0, 1, 2].map(|k| x.nodes[v[k] as usize]);
                    let n = cross(sub(b, a), sub(c, a));
                    0.5 * dot(n, n).sqrt()
                })
                .sum();
            let exact = 3f64.sqrt() / 2.0 * (1.1f64.powi(2) - 3.0 * 0.1f64.powi(2));
            assert!((area - exact).abs() < 1e-9, "{t:?} {area} {exact}");
        }
    }
}

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Evaluation of the discrete problem: element states, residual, exact Jacobian.
//!
//! Elements are processed colour by colour. Two elements of one colour share no degree of
//! freedom, so threads write to disjoint entries without locks, and every entry receives its
//! contributions in colour order whatever the number of threads: results are bitwise
//! reproducible (Theorem 4 of the report). The only `unsafe` code is in [`scatter`].
#![deny(unsafe_code)]

#[allow(unsafe_code)]
mod scatter;

use mrs_ad::Dual;
use mrs_core::{Error, Result};
use mrs_dof::{DofMap, is_valid_coloring};
use mrs_fe::{FeType, QpGeom, Table};
use mrs_linalg::Csr;
use mrs_mesh::{ElemType, Mesh, Point};
use mrs_objects::{Ctx, Datum, Flux, MaterialObj, NodalObj, QpBatch, VarQp, WeakObj};
use rayon::prelude::*;
use scatter::{Shared, Wide};
use std::collections::BTreeMap;
use std::sync::Arc;

/// A kernel or integrated boundary condition with its place in the problem.
pub struct Term {
    pub name: String,
    pub obj: Box<dyn WeakObj>,
    /// Row variable.
    pub var: usize,
    /// Blocks (kernels) or boundaries (integrated conditions).
    pub ids: Vec<i32>,
    /// Contributes to the time residual.
    pub time: bool,
    /// Taken at the old solution and the old time (`implicit = false`).
    pub old: bool,
    /// The mass matrix of an explicit method has the sums of the rows on its diagonal.
    pub lump: bool,
}

pub struct NodalTerm {
    pub name: String,
    pub obj: Box<dyn NodalObj>,
    pub var: usize,
    pub boundaries: Vec<i32>,
}

pub struct MaterialTerm {
    pub name: String,
    pub obj: Box<dyn MaterialObj>,
    pub offsets: Vec<usize>,
    pub blocks: Vec<i32>,
    /// Boundaries, for a material that only exists there; `blocks` is empty then.
    pub boundaries: Vec<i32>,
}

/// Values that properties had at earlier steps, at every quadrature point.
#[derive(Clone, Debug, Default)]
pub struct History {
    /// First entry of an element's volume points, followed by those of its sides on boundaries.
    start: Vec<usize>,
    /// Values one step ago, and two steps ago.
    pub past: [Vec<f64>; 2],
    /// Materials give their starting values.
    pub starting: bool,
}

/// Coordinate system: factor applied to the volume element.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Coord {
    #[default]
    Xyz,
    /// Axisymmetric; the field is the index of the radial coordinate.
    Rz(usize),
    Spherical,
}

/// All objects that contribute to the equations. Materials are in dependency order.
#[derive(Default)]
pub struct Physics {
    pub kernels: Vec<Term>,
    pub side_bcs: Vec<Term>,
    pub nodal_bcs: Vec<NodalTerm>,
    /// Scalar kernels: evaluated once, of which only the source counts.
    pub scalars: Vec<Term>,
    /// Mass-lumped time derivatives: name, variable and blocks.
    pub lumped: Vec<(String, usize, Vec<i32>)>,
    pub materials: Vec<MaterialTerm>,
    pub n_props: usize,
    /// Offsets of the properties that are remembered over the steps.
    pub remembered: Vec<usize>,
    pub coord: Coord,
    /// Some object reads the time derivative of a gradient.
    pub grad_dot: bool,
}

/// Solution vectors at which the problem is evaluated.
#[derive(Clone, Copy, Debug)]
pub struct State<'a> {
    pub ctx: Ctx<'a>,
    pub u: &'a [f64],
    pub u_dot: &'a [f64],
    /// d(u_dot)/du of the time integrator.
    pub dudot: f64,
    pub aux: &'a [f64],
    pub aux_dot: &'a [f64],
    /// Present when some property is remembered.
    pub history: Option<&'a History>,
    /// Old solution, auxiliary variables and time, for the terms that are taken there.
    pub old: (&'a [f64], &'a [f64], f64),
}

/// Which terms to assemble.
#[derive(Clone, Copy, Debug)]
pub struct Parts {
    pub time: bool,
    pub other: bool,
    /// Lumps the terms that ask for it.
    pub lump: bool,
}
impl Parts {
    pub const ALL: Self = Self {
        time: true,
        other: true,
        lump: false,
    };
    pub const STATIC: Self = Self {
        time: false,
        other: true,
        lump: false,
    };
    pub const TIME: Self = Self {
        time: true,
        other: false,
        lump: false,
    };
}

/// Tables of one element type: volume first, then every side.
struct TypeTables {
    geo: Vec<Table>,
    /// `basis[fe][table]` as `[qp * n + i]` = (value, reference gradient).
    basis: Vec<Vec<Vec<(f64, [f64; 3])>>>,
}

/// Mesh, numbering and precomputed tables.
pub struct Assembler {
    // private: the colouring, and with it the safety of `scatter`, holds only for these values
    mesh: Arc<Mesh>,
    dofs: DofMap,
    aux: DofMap,
    colors: Vec<Vec<u32>>,
    tables: BTreeMap<ElemType, TypeTables>,
    /// Distinct finite elements, and the index of each variable's (solution, then auxiliary).
    fes: Vec<FeType>,
    fe_of: Vec<usize>,
    /// Sides of each element that carry an integrated condition: element -> (side, boundary).
    sides: Vec<Vec<(u8, i32)>>,
}

impl Coord {
    /// Factor of the volume element at a point.
    fn factor(self, x: &Point) -> f64 {
        match self {
            Self::Xyz => 1.0,
            Self::Rz(r) => 2.0 * std::f64::consts::PI * x[r],
            Self::Spherical => 4.0 * std::f64::consts::PI * x[0] * x[0],
        }
    }
}

/// Work space of one thread.
#[derive(Default)]
pub struct Scratch<T> {
    pub batch: QpBatch<T>,
    pub geom: QpGeom,
    coords: Vec<Point>,
    /// Physical shape gradients per finite element, `[qp * n + i]`.
    dphi: Vec<Vec<Point>>,
    dofs: Vec<u32>,
    flux: Vec<Flux<T>>,
    re: Vec<f64>,
    ke: Vec<f64>,
}

impl Assembler {
    pub fn mesh(&self) -> &Mesh {
        &self.mesh
    }
    /// Numbering of the solution.
    pub fn dofs(&self) -> &DofMap {
        &self.dofs
    }
    /// Numbering of the auxiliary variables.
    pub fn aux(&self) -> &DofMap {
        &self.aux
    }
    pub fn new(
        mesh: Arc<Mesh>,
        dofs: DofMap,
        aux: DofMap,
        order: usize,
        side_order: usize,
    ) -> Result<Self> {
        let mut fes: Vec<FeType> = Vec::new();
        let fe_of = dofs
            .vars
            .iter()
            .chain(&aux.vars)
            .map(|v| {
                fes.iter().position(|f| *f == v.fe).unwrap_or_else(|| {
                    fes.push(v.fe);
                    fes.len() - 1
                })
            })
            .collect();
        let mut types = mesh.types.clone();
        types.sort_unstable();
        types.dedup();
        let tables = types
            .into_iter()
            .map(|t| {
                let mut geo = vec![Table::volume(t, order)];
                geo.extend((0..t.n_sides()).map(|s| Table::side(t, s, side_order)));
                let basis = fes
                    .iter()
                    .map(|&f| {
                        geo.iter()
                            .map(|g| {
                                if f.support(t).is_some() {
                                    g.basis(f)
                                } else {
                                    Vec::new()
                                }
                            })
                            .collect()
                    })
                    .collect();
                (t, TypeTables { geo, basis })
            })
            .collect();
        let colors = dofs.color(&mesh);
        // The scatter relies on this property, so it is checked rather than assumed.
        if !is_valid_coloring(&dofs, &mesh, &colors) {
            return Err(Error::solve("internal error: invalid element colouring"));
        }
        let mut sides = vec![Vec::new(); mesh.n_elems()];
        for (&id, set) in &mesh.side_sets {
            for &(e, s) in set {
                sides[e as usize].push((s, id));
            }
        }
        Ok(Self {
            mesh,
            dofs,
            aux,
            colors,
            tables,
            fes,
            fe_of,
            sides,
        })
    }

    pub fn n_colors(&self) -> usize {
        self.colors.len()
    }
    pub fn matrix(&self) -> Csr {
        let (p, c) = self.dofs.sparsity(&self.mesh);
        Csr::from_pattern(p, c)
    }

    /// Computes the state of element `e` at the quadrature points of its volume (`side` =
    /// `None`) or of one side: geometry, variables, then materials.
    pub fn reinit<T: Datum>(
        &self,
        ph: &Physics,
        st: &State,
        e: usize,
        side: Option<usize>,
        s: &mut Scratch<T>,
    ) -> Result<()> {
        let mesh = &*self.mesh;
        let t = mesh.types[e];
        let tt = &self.tables[&t];
        let k = side.map_or(0, |s| s + 1);
        let table = &tt.geo[k];
        s.coords.clear();
        s.coords
            .extend(mesh.elem(e).iter().map(|&n| mesh.nodes[n as usize]));
        if !table.reinit(&s.coords, &mut s.geom) {
            return Err(Error::solve(format!(
                "element {e} has a negative or zero Jacobian determinant"
            )));
        }
        let nq = table.n_qp();
        for (x, j) in s.geom.xyz.iter().zip(&mut s.geom.jxw) {
            *j *= ph.coord.factor(x);
        }
        s.batch
            .resize(nq, self.dofs.vars.len(), self.aux.vars.len(), ph.n_props);
        s.batch.p.copy_from_slice(&s.geom.xyz);
        s.batch.grad_dots.clear();
        if ph.grad_dot {
            (s.batch.grad_dots).resize(nq * self.dofs.vars.len(), [T::default(); 3]);
        }
        if side.is_some() {
            s.batch.normals.copy_from_slice(&s.geom.normals);
        }
        // physical shape gradients
        s.dphi.resize_with(self.fes.len(), Vec::new);
        let dim = t.dim();
        for (f, out) in s.dphi.iter_mut().enumerate() {
            let basis = &tt.basis[f][k];
            let n = basis.len() / nq;
            out.clear();
            for q in 0..nq {
                let inv = &s.geom.inv[q];
                out.extend(basis[q * n..(q + 1) * n].iter().map(|(_, d)| {
                    let mut g = [0.0; 3];
                    for r in 0..dim {
                        for j in 0..3 {
                            g[j] += inv[r][j] * d[r];
                        }
                    }
                    g
                }));
            }
        }
        self.values(ph, st, e, k, s);
        s.batch.n_past = 0;
        s.batch.past.iter_mut().for_each(Vec::clear);
        let mut starting = false;
        if let Some(h) = st.history {
            let n = ph.remembered.len();
            let at = self.place(h, e, side, n)?;
            s.batch.n_past = n;
            for (to, from) in s.batch.past.iter_mut().zip(&h.past) {
                to.extend_from_slice(&from[at..at + nq * n]);
            }
            starting = h.starting;
        }
        let on_side = |m: &MaterialTerm| {
            side.is_some_and(|k| {
                let mut ids = self.sides[e].iter().filter(|x| x.0 as usize == k);
                ids.any(|x| m.boundaries.contains(&x.1))
            })
        };
        for m in
            (ph.materials.iter()).filter(|m| m.blocks.contains(&mesh.subdomain[e]) || on_side(m))
        {
            // starting values are plain numbers
            let plain = (&mut s.batch as &mut dyn std::any::Any).downcast_mut::<QpBatch<f64>>();
            if let (true, Some(b)) = (starting, plain) {
                m.obj.start(&st.ctx, b, &m.offsets);
            } else {
                T::material(&*m.obj, &st.ctx, &mut s.batch, &m.offsets);
            }
        }
        Ok(())
    }

    /// Values of the variables at the quadrature points of table `k` of element `e`.
    fn values<T: Datum>(&self, ph: &Physics, st: &State, e: usize, k: usize, s: &mut Scratch<T>) {
        let mesh = &*self.mesh;
        let tt = &self.tables[&mesh.types[e]];
        let (nq, nv, na) = (s.batch.len(), self.dofs.vars.len(), self.aux.vars.len());
        for v in 0..nv + na {
            let is_sol = v < nv;
            let (map, i) = if is_sol {
                (&self.dofs, v)
            } else {
                (&self.aux, v - nv)
            };
            s.dofs.clear();
            map.elem_dofs(mesh, i, e, &mut s.dofs);
            let n = s.dofs.len();
            if n == 0 {
                continue;
            }
            let f = self.fe_of[v];
            let (basis, dphi) = (&tt.basis[f][k], &s.dphi[f]);
            let (u, u_dot) = if is_sol {
                (st.u, st.u_dot)
            } else {
                (st.aux, st.aux_dot)
            };
            for q in 0..nq {
                let (mut val, mut dot, mut g) = (0.0, 0.0, [0.0; 3]);
                for (l, &d) in s.dofs.iter().enumerate() {
                    let (x, p) = (u[d as usize], basis[q * n + l].0);
                    val += p * x;
                    dot += p * u_dot[d as usize];
                    for r in 0..3 {
                        g[r] += dphi[q * n + l][r] * x;
                    }
                }
                if is_sol {
                    s.batch.vars[q * nv + v] = seeded(v, val, g, dot, st.dudot);
                    if ph.grad_dot {
                        let mut g = [0.0; 3];
                        for (l, &d) in s.dofs.iter().enumerate() {
                            for r in 0..3 {
                                g[r] += dphi[q * n + l][r] * u_dot[d as usize];
                            }
                        }
                        s.batch.grad_dots[q * nv + v] =
                            std::array::from_fn(|k| T::seed(g[k], 4 * v + 1 + k, st.dudot));
                    }
                } else {
                    s.batch.aux[q * na + i] = VarQp {
                        v: val,
                        grad: g,
                        dot,
                    };
                }
            }
        }
    }

    /// First remembered value of the volume or of one side of element `e`.
    fn place(&self, h: &History, e: usize, side: Option<usize>, n: usize) -> Result<usize> {
        let geo = &self.tables[&self.mesh.types[e]].geo;
        let mut at = h.start[e];
        let Some(side) = side else { return Ok(at) };
        at += geo[0].n_qp() * n;
        for (i, &(k, _)) in self.sides[e].iter().enumerate() {
            // a side of several boundaries is stored once
            if self.sides[e][..i].iter().any(|x| x.0 == k) {
                continue;
            }
            if k as usize == side {
                return Ok(at);
            }
            at += geo[k as usize + 1].n_qp() * n;
        }
        Err(Error::not_ported(
            "materials with memory on sides that belong to no boundary are not ported yet",
        ))
    }

    /// Values of the remembered properties at the state `st`, element by element.
    pub fn remembered(&self, ph: &Physics, st: &State) -> Result<Vec<f64>> {
        let of: Vec<Vec<f64>> = (0..self.mesh.n_elems())
            .into_par_iter()
            .with_min_len(16)
            .map_init(Scratch::<f64>::default, |s, e| {
                let mut out = Vec::new();
                let mut sides: Vec<u8> = Vec::new();
                for &(k, _) in &self.sides[e] {
                    if !sides.contains(&k) {
                        sides.push(k);
                    }
                }
                let sides = sides.into_iter().map(|k| Some(k as usize));
                for side in std::iter::once(None).chain(sides) {
                    self.reinit(ph, st, e, side, s)?;
                    for q in 0..s.batch.len() {
                        let p = &s.batch.props[q * ph.n_props..];
                        out.extend(ph.remembered.iter().map(|&o| p[o]));
                    }
                }
                Ok(out)
            })
            .collect::<Result<_>>()?;
        Ok(of.concat())
    }

    /// An empty memory for the remembered properties; `None` if there are none.
    pub fn history(&self, ph: &Physics) -> Option<History> {
        let n = ph.remembered.len();
        if n == 0 {
            return None;
        }
        let (mut start, mut at) = (Vec::with_capacity(self.mesh.n_elems()), 0);
        for (t, sides) in self.mesh.types.iter().zip(&self.sides) {
            let geo = &self.tables[t].geo;
            start.push(at);
            at += geo[0].n_qp() * n;
            for (i, &(k, _)) in sides.iter().enumerate() {
                if !sides[..i].iter().any(|x| x.0 == k) {
                    at += geo[k as usize + 1].n_qp() * n;
                }
            }
        }
        Some(History {
            start,
            past: [vec![0.0; at], vec![0.0; at]],
            starting: false,
        })
    }

    /// Element vector and matrix of all terms on element `e`, in `s.dofs`, `s.re` and `s.ke`.
    /// With `ABS`, absolute values of all summands are added instead: the scale of the rounding
    /// error of each entry (Proposition 6 of the report).
    fn element<T: Datum, const ABS: bool>(
        &self,
        ph: &Physics,
        st: &State,
        parts: Parts,
        e: usize,
        s: &mut Scratch<T>,
    ) -> Result<()> {
        let mesh = &*self.mesh;
        let block = mesh.subdomain[e];
        let nv = self.dofs.vars.len();
        // offsets of the variables in the element vector
        let mut start = vec![0; nv + 1];
        for v in 0..nv {
            let live = self.dofs.vars[v].on_block(block);
            start[v + 1] = start[v]
                + if live {
                    self.dofs.vars[v].fe.n_dofs(mesh.types[e])
                } else {
                    0
                };
        }
        let n = start[nv];
        s.re.clear();
        s.re.resize(n, 0.0);
        s.ke.clear();
        s.ke.resize(if T::CAP > 0 { n * n } else { 0 }, 0.0);
        let kernels: Vec<&Term> = ph
            .kernels
            .iter()
            .filter(|k| k.ids.contains(&block))
            .collect();
        self.terms::<T, ABS>(ph, st, parts, e, None, &start, s, &kernels)?;
        for &(side, id) in &self.sides[e] {
            let bcs: Vec<&Term> = ph.side_bcs.iter().filter(|b| b.ids.contains(&id)).collect();
            self.terms::<T, ABS>(ph, st, parts, e, Some(side as usize), &start, s, &bcs)?;
        }
        s.dofs.clear();
        for v in 0..nv {
            self.dofs.elem_dofs(mesh, v, e, &mut s.dofs);
        }
        Ok(())
    }

    fn terms<T: Datum, const ABS: bool>(
        &self,
        ph: &Physics,
        st: &State,
        parts: Parts,
        e: usize,
        side: Option<usize>,
        start: &[usize],
        s: &mut Scratch<T>,
        terms: &[&Term],
    ) -> Result<()> {
        if terms.is_empty() {
            return Ok(());
        }
        self.reinit(ph, st, e, side, s)?;
        let n = start[self.dofs.vars.len()];
        let (old, now): (Vec<&Term>, Vec<&Term>) = terms.iter().partition(|t| t.old);
        let lumped = |t: &&Term| parts.lump && t.lump;
        let (lump, now): (Vec<&Term>, Vec<&Term>) = now.into_iter().partition(lumped);
        self.add_terms::<T, ABS>(&st.ctx, parts, e, side, start, s, (&now, true));
        if !lump.is_empty() && T::CAP > 0 {
            let full = std::mem::replace(&mut s.ke, vec![0.0; n * n]);
            self.add_terms::<T, ABS>(&st.ctx, parts, e, side, start, s, (&lump, true));
            let own = std::mem::replace(&mut s.ke, full);
            for a in start.windows(2) {
                for i in a[0]..a[1] {
                    s.ke[i * n + i] += own[i * n + a[0]..i * n + a[1]].iter().sum::<f64>();
                }
            }
        }
        if !old.is_empty() {
            // the properties stay those of the present state, as in MOOSE
            let (u, aux, t) = st.old;
            let ctx = Ctx { t, ..st.ctx };
            let at = State { ctx, u, aux, ..*st };
            self.values(ph, &at, e, side.map_or(0, |s| s + 1), s);
            self.add_terms::<T, ABS>(&ctx, parts, e, side, start, s, (&old, false));
        }
        Ok(())
    }

    /// Adds some terms at the reinitialised points; the derivatives only if asked for.
    fn add_terms<T: Datum, const ABS: bool>(
        &self,
        ctx: &Ctx,
        parts: Parts,
        e: usize,
        side: Option<usize>,
        start: &[usize],
        s: &mut Scratch<T>,
        (terms, derivatives): (&[&Term], bool),
    ) {
        let nv = self.dofs.vars.len();
        let nq = s.batch.len();
        let n = start[nv];
        let tt = &self.tables[&self.mesh.types[e]];
        let table = side.map_or(0, |s| s + 1);
        for a in 0..nv {
            let na = start[a + 1] - start[a];
            // sum of all terms of the row variable, so that the products with the shape
            // functions are formed once
            s.flux.clear();
            s.flux.resize(nq, Flux::default());
            let mut any = false;
            for t in terms
                .iter()
                .filter(|t| t.var == a && if t.time { parts.time } else { parts.other })
            {
                T::weak(&*t.obj, ctx, &s.batch, &mut s.flux);
                any = true;
            }
            if !any || na == 0 {
                continue;
            }
            let (ba, da) = (&tt.basis[self.fe_of[a]][table], &s.dphi[self.fe_of[a]]);
            for q in 0..nq {
                let (w, f) = (s.geom.jxw[q], &s.flux[q]);
                let (src, flx) = (f.source.val(), f.flux.map(|x| x.val()));
                for i in 0..na {
                    let g = &da[q * na + i];
                    let t = [
                        ba[q * na + i].0 * src,
                        g[0] * flx[0],
                        g[1] * flx[1],
                        g[2] * flx[2],
                    ];
                    s.re[start[a] + i] += if ABS {
                        w * (t[0].abs() + t[1].abs() + t[2].abs() + t[3].abs())
                    } else {
                        w * (t[0] + t[1] + t[2] + t[3])
                    };
                }
                if T::CAP == 0 || !derivatives {
                    continue;
                }
                for b in 0..nv {
                    let nb = start[b + 1] - start[b];
                    // derivatives with respect to (value, gradient) of variable b
                    let c: [[f64; 4]; 4] = std::array::from_fn(|r| {
                        std::array::from_fn(|k| {
                            w * if r == 0 {
                                f.source.d(4 * b + k)
                            } else {
                                f.flux[r - 1].d(4 * b + k)
                            }
                        })
                    });
                    if nb == 0 || c.iter().flatten().all(|&x| x == 0.0) {
                        continue;
                    }
                    let (bb, db) = (&tt.basis[self.fe_of[b]][table], &s.dphi[self.fe_of[b]]);
                    for i in 0..na {
                        let (p, g) = (ba[q * na + i].0, &da[q * na + i]);
                        let l: [f64; 4] = std::array::from_fn(|k| {
                            let t = [p * c[0][k], g[0] * c[1][k], g[1] * c[2][k], g[2] * c[3][k]];
                            if ABS {
                                t[0].abs() + t[1].abs() + t[2].abs() + t[3].abs()
                            } else {
                                t[0] + t[1] + t[2] + t[3]
                            }
                        });
                        let row = (start[a] + i) * n + start[b];
                        for (j, ke) in s.ke[row..row + nb].iter_mut().enumerate() {
                            let (p, g) = (bb[q * nb + j].0, &db[q * nb + j]);
                            let t = [l[0] * p, l[1] * g[0], l[2] * g[1], l[3] * g[2]];
                            *ke += if ABS {
                                t[0].abs() + t[1].abs() + t[2].abs() + t[3].abs()
                            } else {
                                t[0] + t[1] + t[2] + t[3]
                            };
                        }
                    }
                }
            }
        }
    }

    fn sweep<T: Datum, const ABS: bool>(
        &self,
        ph: &Physics,
        st: &State,
        parts: Parts,
        r: &mut [f64],
        pattern: (&[usize], &[u32]),
        values: &mut [f64],
    ) -> Result<()> {
        let (r, values) = (Shared::new(r), Shared::new(values));
        let n = self.dofs.n_local;
        for color in &self.colors {
            if n < self.dofs.n_dofs {
                let wide = (color.par_iter().with_min_len(16))
                    .map_init(Scratch::<T>::default, |s, &e| {
                        self.element::<T, ABS>(ph, st, parts, e as usize, s)?;
                        scatter::add(n, &s.dofs, &s.re, &s.ke, pattern, &r, &values);
                        Ok(Wide::new(n, &s.dofs, &s.re, &s.ke))
                    })
                    .collect::<Result<Vec<Wide>>>()?;
                wide.iter().for_each(|w| w.add(pattern, &r, &values));
                continue;
            }
            color.par_iter().with_min_len(16).try_for_each_init(
                Scratch::<T>::default,
                |s, &e| {
                    self.element::<T, ABS>(ph, st, parts, e as usize, s)?;
                    scatter::add(n, &s.dofs, &s.re, &s.ke, pattern, &r, &values);
                    Ok::<(), Error>(())
                },
            )?;
        }
        Ok(())
    }

    /// Adds the scalar kernels to `r` and, for a type with derivatives, to `j`.
    fn scalar_kernels<T: Datum, const ABS: bool>(
        &self,
        ph: &Physics,
        st: &State,
        parts: Parts,
        r: &mut [f64],
        mut j: Option<&mut Csr>,
    ) {
        if ph.scalars.is_empty() {
            return;
        }
        let nv = self.dofs.vars.len();
        let mut b = QpBatch::<T>::default();
        b.resize(1, nv, self.aux.vars.len(), 0);
        let scalar = |m: &DofMap, v: usize| {
            let is = m.vars[v].fe.is_scalar();
            if is { m.node_dof(v, 0) } else { None }
        };
        for v in 0..nv {
            if let Some(d) = scalar(&self.dofs, v) {
                b.vars[v] = seeded(v, st.u[d], [0.0; 3], st.u_dot[d], st.dudot);
            }
        }
        for v in 0..self.aux.vars.len() {
            if let Some(d) = scalar(&self.aux, v) {
                b.aux[v] = VarQp {
                    v: st.aux[d],
                    grad: [0.0; 3],
                    dot: st.aux_dot[d],
                };
            }
        }
        for t in (ph.scalars.iter()).filter(|t| if t.time { parts.time } else { parts.other }) {
            let Some(row) = scalar(&self.dofs, t.var) else {
                continue;
            };
            let mut f = [Flux::default()];
            T::weak(&*t.obj, &st.ctx, &b, &mut f);
            let sized = |x: f64| if ABS { x.abs() } else { x };
            r[row] += sized(f[0].source.val());
            let Some(j) = j.as_deref_mut() else { continue };
            for w in 0..nv {
                if let Some(k) = scalar(&self.dofs, w).and_then(|c| j.find(row, c)) {
                    j.val[k] += sized(f[0].source.d(4 * w));
                }
            }
        }
    }

    /// Residual without nodal conditions.
    pub fn residual(&self, ph: &Physics, st: &State, parts: Parts, r: &mut [f64]) -> Result<()> {
        r.fill(0.0);
        self.sweep::<f64, false>(ph, st, parts, r, (&[], &[]), &mut [])?;
        self.scalar_kernels::<f64, false>(ph, st, parts, r, None);
        Ok(())
    }

    /// Integrals of the test functions of a variable over some blocks, element by element.
    pub fn lumped_mass(&self, ph: &Physics, var: usize, blocks: &[i32]) -> Vec<(usize, f64)> {
        let (mut geom, mut coords, mut d) = (QpGeom::default(), Vec::new(), Vec::new());
        let mut out = Vec::new();
        for e in 0..self.mesh.n_elems() {
            if !blocks.contains(&self.mesh.subdomain[e]) {
                continue;
            }
            d.clear();
            self.dofs.elem_dofs(&self.mesh, var, e, &mut d);
            let tables = &self.tables[&self.mesh.types[e]];
            let basis = &tables.basis[self.fe_of[var]][0];
            coords.clear();
            coords.extend((self.mesh.elem(e).iter()).map(|&n| self.mesh.nodes[n as usize]));
            // an inverted element is reported by the assembly
            if d.is_empty() || !tables.geo[0].reinit(&coords, &mut geom) {
                continue;
            }
            for (i, &row) in d.iter().enumerate() {
                let m = (geom.jxw.iter().zip(&geom.xyz).enumerate())
                    .map(|(q, (w, x))| w * ph.coord.factor(x) * basis[q * d.len() + i].0)
                    .sum();
                out.push((row as usize, m));
            }
        }
        out
    }

    /// Residual and exact Jacobian without nodal conditions.
    pub fn jacobian(
        &self,
        ph: &Physics,
        st: &State,
        parts: Parts,
        r: &mut [f64],
        j: &mut Csr,
    ) -> Result<()> {
        self.jacobian_as::<false>(ph, st, parts, r, j)
    }

    /// Sums of the absolute values of all summands of the residual and the Jacobian. Two
    /// implementations may differ by a small multiple of the rounding unit times these.
    pub fn scales(&self, ph: &Physics, st: &State, r: &mut [f64], j: &mut Csr) -> Result<()> {
        self.jacobian_as::<true>(ph, st, Parts::ALL, r, j)
    }

    fn jacobian_as<const ABS: bool>(
        &self,
        ph: &Physics,
        st: &State,
        parts: Parts,
        r: &mut [f64],
        j: &mut Csr,
    ) -> Result<()> {
        r.fill(0.0);
        j.val.fill(0.0);
        match self.dofs.vars.len() {
            0..=1 => self.jacobian_with::<Dual<4>, ABS>(ph, st, parts, r, j),
            2 => self.jacobian_with::<Dual<8>, ABS>(ph, st, parts, r, j),
            3..=4 => self.jacobian_with::<Dual<16>, ABS>(ph, st, parts, r, j),
            5..=8 => self.jacobian_with::<Dual<32>, ABS>(ph, st, parts, r, j),
            9..=16 => self.jacobian_with::<Dual<64>, ABS>(ph, st, parts, r, j),
            n => Err(Error::not_ported(format!(
                "problems with {n} coupled variables need a derivative capacity above 64"
            ))),
        }
    }

    fn jacobian_with<T: Datum, const ABS: bool>(
        &self,
        ph: &Physics,
        st: &State,
        parts: Parts,
        r: &mut [f64],
        j: &mut Csr,
    ) -> Result<()> {
        let Csr { ptr, col, val } = j;
        self.sweep::<T, ABS>(ph, st, parts, r, (ptr, col), val)?;
        self.scalar_kernels::<T, ABS>(ph, st, parts, r, Some(j));
        Ok(())
    }

    /// Values of all variables at a node; zero where a variable has no degree of freedom.
    pub fn at_node<T: Datum>(
        &self,
        st: &State,
        node: u32,
        vars: &mut Vec<VarQp<T>>,
        aux: &mut Vec<VarQp<f64>>,
    ) {
        vars.clear();
        aux.clear();
        let nodal = |m: &DofMap, v: usize| {
            if m.vars[v].fe.is_nodal() || m.vars[v].fe.is_scalar() {
                m.node_dof(v, node)
            } else {
                None
            }
        };
        vars.extend((0..self.dofs.vars.len()).map(|v| {
            nodal(&self.dofs, v).map_or(VarQp::default(), |d| VarQp {
                v: T::seed(st.u[d], 4 * v, 1.0),
                grad: [T::default(); 3],
                dot: T::seed(st.u_dot[d], 4 * v, st.dudot),
            })
        }));
        aux.extend((0..self.aux.vars.len()).map(|v| {
            nodal(&self.aux, v).map_or(VarQp::default(), |d| VarQp {
                v: st.aux[d],
                grad: [0.0; 3],
                dot: st.aux_dot[d],
            })
        }));
    }

    /// Replaces the rows of nodal boundary conditions in the residual and the Jacobian. At a
    /// node of several boundaries the one with the largest number wins, as in MOOSE.
    pub fn nodal_bcs(&self, ph: &Physics, st: &State, r: &mut [f64], j: Option<&mut Csr>) {
        match (&j, self.dofs.vars.len()) {
            (None, _) => self.nodal_with::<f64>(ph, st, r, j),
            (_, 0..=4) => self.nodal_with::<Dual<16>>(ph, st, r, j),
            _ => self.nodal_with::<Dual<64>>(ph, st, r, j),
        }
    }
    fn nodal_with<T: Datum>(
        &self,
        ph: &Physics,
        st: &State,
        r: &mut [f64],
        mut j: Option<&mut Csr>,
    ) {
        let (mut vars, mut aux) = (Vec::<VarQp<T>>::new(), Vec::new());
        for (b, nodes) in &self.mesh.node_sets {
            for bc in ph.nodal_bcs.iter().filter(|bc| bc.boundaries.contains(b)) {
                for &n in nodes {
                    let Some(row) = self.dofs.node_dof(bc.var, n) else {
                        continue;
                    };
                    self.at_node(st, n, &mut vars, &mut aux);
                    let q = mrs_objects::Qp {
                        p: self.mesh.nodes[n as usize],
                        normal: [0.0; 3],
                        vars: &vars,
                        aux: &aux,
                        props: &[],
                        grad_dots: &[],
                        past: [&[]; 2],
                    };
                    let v = Datum::nodal(&*bc.obj, &st.ctx, &q);
                    r[row] = v.val();
                    let Some(j) = j.as_deref_mut() else { continue };
                    j.val[j.ptr[row]..j.ptr[row + 1]].fill(0.0);
                    for w in 0..self.dofs.vars.len() {
                        let fe = self.dofs.vars[w].fe;
                        if !fe.is_nodal() && !fe.is_scalar() {
                            continue;
                        }
                        if let Some(k) = self.dofs.node_dof(w, n).and_then(|c| j.find(row, c)) {
                            j.val[k] = v.d(4 * w);
                        }
                    }
                }
            }
        }
    }

    /// Writes the values of preset conditions into `u`, in the order of `nodal_bcs`.
    pub fn preset(&self, ph: &Physics, ctx: &Ctx, u: &mut [f64]) {
        for (b, nodes) in &self.mesh.node_sets {
            for bc in ph.nodal_bcs.iter().filter(|bc| bc.boundaries.contains(b)) {
                for &n in nodes {
                    let value = bc.obj.preset_value(ctx, &self.mesh.nodes[n as usize]);
                    if let (Some(d), Some(v)) = (self.dofs.node_dof(bc.var, n), value) {
                        u[d] = v;
                    }
                }
            }
        }
    }
}

/// Variable state with derivative slots `4 v` (value) and `4 v + 1 + k` (gradient).
#[inline(always)]
fn seeded<T: Datum>(v: usize, val: f64, g: [f64; 3], dot: f64, dudot: f64) -> VarQp<T> {
    VarQp {
        v: T::seed(val, 4 * v, 1.0),
        grad: std::array::from_fn(|k| T::seed(g[k], 4 * v + 1 + k, 1.0)),
        dot: T::seed(dot, 4 * v, dudot),
    }
}

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Terms on the segments between two surfaces that face each other (`ComputeMortarFunctor`,
//! `MortarConstraint`).
//!
//! The segments are few, so they are summed serially after the coloured sweeps, in the order of
//! the elements of the secondary surface: the result does not depend on the threads. The places
//! and gradients on a displaced mesh carry derivatives with respect to the displacements; the
//! lengths of the segments do not.

use crate::{Assembler, Parts, Physics, Place, Scratch, State, Tags, TypeTables};
use crate::{add_block, add_row};
use mrs_core::{Error, Result};
use mrs_fe::{Family, Table, faces_at, geometric, mortar_surfaces, rule};
use mrs_linalg::Csr;
use mrs_mesh::{ElemType, Mesh, Mortar, Point, mortar};
use mrs_objects::{Datum, Flux, MortarObj};
use std::collections::{BTreeMap, BTreeSet};

/// Two surfaces between which mortar terms act.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MortarSpec {
    pub how: Mortar,
    /// On the displaced mesh.
    pub moved: bool,
    /// Order of the quadrature on each segment; that of the sides if there is none.
    pub order: Option<usize>,
    /// The boundaries, whose materials count.
    pub boundaries: [i32; 2],
}

/// A mortar constraint with its place in the problem.
pub struct MortarTerm {
    pub name: String,
    pub obj: Box<dyn MortarObj>,
    /// Position of its surfaces in the list given to [`Assembler::with_mortar`].
    pub on: usize,
    /// Row variables on the secondary side, the primary side and the secondary surface.
    pub vars: [Option<usize>; 3],
    /// The variable (solution, then auxiliary) whose functions test the row on the surface, if
    /// not its own (`use_petrov_galerkin`).
    pub test: Option<usize>,
    /// The multiplier, which is zero where the secondary surface faces nothing.
    pub multiplier: Option<usize>,
    /// Scalar variables whose rows it fills.
    pub scalars: Vec<usize>,
    pub tags: Tags,
}

/// One segment with everything that depends on the mesh alone.
#[derive(Clone)]
struct Meet {
    /// The elements behind the two surfaces with their sides, and that on the secondary surface.
    elems: [u32; 3],
    sides: [u8; 2],
    tables: [TypeTables; 3],
    /// Weights of the points, without the factor of the coordinate system, and the points.
    weights: Vec<f64>,
    points: Vec<Point>,
    /// The points on the primary surface that face them.
    beyond: Vec<Point>,
    normals: Vec<Point>,
    sizes: [f64; 2],
}

/// The segments between two surfaces.
#[derive(Clone)]
pub(crate) struct Interface {
    spec: MortarSpec,
    meets: Vec<Meet>,
    idle_nodes: BTreeSet<u32>,
    idle_elems: BTreeSet<u32>,
    /// At the nodes of the secondary surface.
    normals: BTreeMap<u32, Point>,
    /// Some face of the secondary surface has no partner.
    alone: bool,
}
impl std::fmt::Debug for Interface {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{} segments of {:?}", self.meets.len(), self.spec)
    }
}
impl Interface {
    pub fn moved(&self) -> bool {
        self.spec.moved
    }
    pub fn spec(&self) -> MortarSpec {
        self.spec
    }
}

/// Coefficients of the functions that are biorthogonal to `phi`, by columns
/// (`compute_dual_shape_coefficients`). `None` if the points do not determine them.
///
/// The integral of the functions of the corners is negative on an 8-node quadrilateral and zero
/// on a 6-node triangle. There (`corners` > 0) each corner takes a fifth of the functions in the
/// middle of its edges, which makes all integrals positive (Popp, Wohlmuth, Gee and Wall, SIAM
/// J. Sci. Comput. 34(4), 2012, Sec. 4.4.1).
fn dual(phi: &[f64], w: &[f64], n: usize, corners: usize) -> Option<Vec<f64>> {
    let mut m = vec![0.0; n * n];
    let mut d = vec![0.0; n];
    for (row, w) in phi.chunks(n).zip(w) {
        for i in 0..n {
            d[i] += w * row[i];
            (0..n).for_each(|j| m[i * n + j] += w * row[i] * row[j]);
        }
    }
    let mut out = vec![0.0; n * n];
    (0..n).for_each(|i| out[i * n + i] = d[i]);
    for k in 0..corners {
        let middle = corners + k;
        for corner in [k, (k + 1) % corners] {
            out[corner * n + corner] += 0.2 * d[middle];
            out[corner * n + middle] -= 0.2 * d[middle];
        }
    }
    let size = m.iter().fold(0.0f64, |a, x| a.max(x.abs()));
    // Gauss-Jordan with pivots
    for k in 0..n {
        let p = (k..n).max_by(|&a, &b| m[a * n + k].abs().total_cmp(&m[b * n + k].abs()))?;
        if m[p * n + k].abs() <= 1e-14 * size {
            return None;
        }
        for j in 0..n {
            m.swap(k * n + j, p * n + j);
            out.swap(k * n + j, p * n + j);
        }
        let pivot = m[k * n + k];
        for j in 0..n {
            m[k * n + j] /= pivot;
            out[k * n + j] /= pivot;
        }
        for i in (0..n).filter(|&i| i != k) {
            let f = m[i * n + k];
            for j in 0..n {
                m[i * n + j] -= f * m[k * n + j];
                out[i * n + j] -= f * out[k * n + j];
            }
        }
    }
    Some(out)
}

impl Assembler {
    /// Finds the segments between some surfaces; terms refer to them by their position in
    /// `specs`. The variables marked in `duals` have biorthogonal functions on the surfaces
    /// (`use_dual`). Call it before [`Self::matrix`].
    pub fn with_mortar(mut self, specs: &[MortarSpec], duals: &[bool]) -> Result<Self> {
        if specs.is_empty() {
            return Ok(self);
        }
        for v in (0..duals.len()).filter(|&v| duals[v]) {
            // functions of its own, so that others with the same element keep theirs
            let old = self.fe_of[v];
            self.fes.push(self.fes[old]);
            for t in self.tables.values_mut() {
                let same = t.basis[old].clone();
                t.basis.push(same);
            }
            self.fe_of[v] = self.fes.len() - 1;
            self.duals.push(self.fes.len() - 1);
        }
        let mesh = self.mesh.clone();
        self.mortars = (specs.iter())
            .map(|s| self.interface(&mesh, *s))
            .collect::<Result<_>>()?;
        Ok(self)
    }

    /// What to tell the user about the segments between surfaces.
    pub fn mortar_warning(&self) -> Option<&'static str> {
        let alone = self.mortars.iter().any(|m| m.alone);
        alone.then_some("Some secondary elements on mortar interface were unable to identify a corresponding primary element; this may be expected depending on problem geometry but may indicate a failure of the element search or projection")
    }

    /// Tables of an element at some points.
    fn tables_at(&self, geo: Vec<Table>, t: ElemType) -> TypeTables {
        let basis = (self.fes.iter())
            .map(|f| match f.support(t) {
                Some(_) => geo.iter().map(|g| g.basis(*f)).collect(),
                None => vec![Vec::new(); geo.len()],
            })
            .collect();
        TypeTables { geo, basis }
    }

    pub(crate) fn interface(&self, mesh: &Mesh, spec: MortarSpec) -> Result<Interface> {
        let (found, shape) = match mesh.dim {
            3 => (mortar_surfaces(mesh, spec.how)?, ElemType::Tri3),
            _ => (mortar(mesh, spec.how)?, ElemType::Edge2),
        };
        let r = rule(shape, spec.order.unwrap_or(self.side_order));
        let mut meets = Vec::with_capacity(found.all.len());
        for s in &found.all {
            let behind = |e: u32| {
                mesh.side_of_parent(e).ok_or_else(|| {
                    Error::input(format!("No interior parent exists for element {e}. There may be a problem with your sideset set-up."))
                })
            };
            let (a, b) = (behind(s.secondary)?, behind(s.primary)?);
            // from a face to its place in the element behind it
            let place = |face: u32, parent: u32, r: Point| {
                let (t, p) = (mesh.types[face as usize], mesh.types[parent as usize]);
                let own = mesh.elem(parent as usize);
                let mut x = [0.0; 3];
                for (i, n) in mesh.elem(face as usize).iter().enumerate() {
                    let k = own.iter().position(|m| m == n).unwrap_or(0);
                    let (w, r) = (geometric(t, i, r).0, p.node_ref(k));
                    (0..3).for_each(|d| x[d] += w * r[d]);
                }
                x
            };
            let piece = match (&s.flat, s.points.len()) {
                (Some(_), _) => ElemType::Tri3,
                (None, 3) => ElemType::Edge3,
                _ => ElemType::Edge2,
            };
            let (mut weights, mut points) = (Vec::new(), Vec::new());
            // the places in the reference elements of the two faces
            let mut refs = [Vec::new(), Vec::new()];
            for (&at, w) in r.points.iter().zip(&r.weights) {
                let (mut x, mut d) = ([0.0; 3], [[0.0; 3]; 2]);
                for (i, p) in s.points.iter().enumerate() {
                    let (n, g) = geometric(piece, i, at);
                    for k in 0..3 {
                        x[k] += n * p[k];
                        d[0][k] += g[0] * p[k];
                        d[1][k] += g[1] * p[k];
                    }
                }
                let size = |v: Point| v.iter().map(|x| x * x).sum::<f64>().sqrt();
                let [u, v] = d;
                let places = match &s.flat {
                    Some(flat) => faces_at(mesh, s, flat, [at[0], at[1]])?,
                    None => s.xi.map(|[from, to]| {
                        let xi = 0.5 * ((1.0 - at[0]) * from + (1.0 + at[0]) * to);
                        [xi, 0.0, 0.0]
                    }),
                };
                let measure = match s.flat {
                    Some(_) => size([
                        u[1] * v[2] - u[2] * v[1],
                        u[2] * v[0] - u[0] * v[2],
                        u[0] * v[1] - u[1] * v[0],
                    ]),
                    None => size(u),
                };
                weights.push(w * measure);
                points.push(x);
                (refs.iter_mut().zip(places)).for_each(|(all, p)| all.push(p));
            }
            let line = mesh.types[s.secondary as usize];
            let nodes = mesh.elem(s.secondary as usize);
            let sign = if spec.how.inward { -1.0 } else { 1.0 };
            let normals = refs[0].iter().map(|&at| {
                let mut out = [0.0; 3];
                for (i, n) in nodes.iter().enumerate() {
                    let w = sign * geometric(line, i, at).0;
                    let v = found.normals.get(n).copied().unwrap_or_default();
                    (0..3).for_each(|k| out[k] += w * v[k]);
                }
                out
            });
            let side = |k: usize, face: u32, (parent, side): (u32, u8)| {
                let t = mesh.types[parent as usize];
                let points = refs[k].iter().map(|&x| place(face, parent, x)).collect();
                let own = self.tables[&t].geo[0].clone();
                let table = Table::side_at(t, side as usize, points, r.weights.clone());
                self.tables_at(vec![own, table], t)
            };
            let beyond = refs[1].iter().map(|&at| {
                let mut out = [0.0; 3];
                let t = mesh.types[s.primary as usize];
                for (i, &n) in mesh.elem(s.primary as usize).iter().enumerate() {
                    let w = geometric(t, i, at).0;
                    (0..3).for_each(|k| out[k] += w * mesh.nodes[n as usize][k]);
                }
                out
            });
            let size = |e: u32| mrs_fe::volume(mesh, e as usize);
            meets.push(Meet {
                elems: [a.0, b.0, s.secondary],
                sides: [a.1, b.1],
                tables: [
                    side(0, s.secondary, a),
                    side(1, s.primary, b),
                    self.tables_at(vec![Table::points(line, refs[0].clone())], line),
                ],
                normals: normals.collect(),
                beyond: beyond.collect(),
                sizes: [size(s.secondary), size(s.primary)],
                weights,
                points,
            });
        }
        let mut out = Interface {
            spec,
            meets,
            idle_nodes: found.idle_nodes,
            idle_elems: found.idle_elems,
            normals: found.normals,
            alone: found.alone,
        };
        self.make_dual(mesh, &mut out)?;
        Ok(out)
    }

    /// The mean distance to the primary surface along the normals at the nodes of the secondary
    /// one, over all segments of the elements at a node (`WeightedGapAux`). The functions of the
    /// auxiliary variable `var` interpolate the normals.
    pub fn weighted_gaps(&self, ph: &Physics, st: &State, k: usize, var: usize) -> Vec<(u32, f64)> {
        let on = match st.moving.and_then(|m| m.mortars.get(k)) {
            Some(Some(Ok(m))) => m,
            _ => &self.mortars[k],
        };
        let sign = if on.spec.how.inward { -1.0 } else { 1.0 };
        let fe = self.fe_of[self.dofs.vars.len() + var];
        let mut sums: BTreeMap<u32, (f64, f64)> = BTreeMap::new();
        for m in &on.meets {
            let nodes = self.mesh.elem(m.elems[2] as usize);
            let shapes = &m.tables[2].basis[fe][0];
            let per = shapes.len() / m.weights.len();
            let weights: Vec<f64> = (m.weights.iter().zip(&m.points))
                .map(|(w, p)| w * ph.coord.factor(p))
                .collect();
            let (mut gap, mut size) = (0.0, 0.0);
            for (i, n) in nodes.iter().enumerate() {
                let normal = on.normals.get(n).copied().unwrap_or_default();
                for (q, w) in weights.iter().enumerate().filter(|_| i < per) {
                    let along: f64 = (0..3)
                        .map(|d| (m.beyond[q][d] - m.points[q][d]) * normal[d])
                        .sum();
                    gap += sign * along * shapes[q * per + i].0 * w;
                }
            }
            weights.iter().for_each(|w| size += w);
            for &n in nodes {
                let sum = sums.entry(n).or_default();
                sum.0 += gap;
                sum.1 += size;
            }
        }
        (sums.into_iter())
            .map(|(n, (gap, size))| (n, if size > 0.0 { gap / size } else { 0.0 }))
            .collect()
    }

    /// Turns the functions of the dual variables (`Assembly::reinitDual`).
    fn make_dual(&self, mesh: &Mesh, on: &mut Interface) -> Result<()> {
        let idle = on.idle_elems.clone();
        for group in on.meets.chunk_by_mut(|a, b| a.elems[2] == b.elems[2]) {
            let line = group[0].elems[2];
            let t = mesh.types[line as usize];
            for &f in &self.duals {
                let n = self.fes[f].n_dofs(t);
                let corners = match (self.fes[f].family, t, n) {
                    (Family::Lagrange, ElemType::Tri6, 6) => 3,
                    (Family::Lagrange, ElemType::Quad8, 8) => 4,
                    _ => 0,
                };
                let phi: Vec<f64> = (group.iter())
                    .flat_map(|m| m.tables[2].basis[f][0].iter().map(|b| b.0))
                    .collect();
                // the weights hold the factor of the coordinates, as upstream
                let w: Vec<f64> = (group.iter())
                    .flat_map(|m| m.weights.iter().copied())
                    .collect();
                let few = w.len() < n;
                if few && !idle.contains(&line) {
                    return Err(Error::input(format!(
                        "The dual basis on secondary element {line} cannot be computed: {} mortar quadrature points cover it, fewer than its {n} shape functions. Increase 'segment_quadrature'.",
                        w.len()
                    )));
                }
                let c = if few {
                    let whole = Table::volume(t, 2 * self.fes[f].order as usize + 1);
                    let phi: Vec<f64> = whole.basis(self.fes[f]).iter().map(|b| b.0).collect();
                    dual(&phi, &whole.weights, n, corners)
                } else {
                    dual(&phi, &w, n, corners)
                };
                let c = c.ok_or_else(|| {
                    Error::solve(format!(
                        "the dual basis on secondary element {line} is singular"
                    ))
                })?;
                for m in group.iter_mut() {
                    for row in m.tables[2].basis[f][0].chunks_mut(n) {
                        let old = row.to_vec();
                        for (j, to) in row.iter_mut().enumerate() {
                            *to = (0.0, [0.0; 3]);
                            for (i, (v, g)) in old.iter().enumerate() {
                                to.0 += c[i * n + j] * v;
                                (0..3).for_each(|k| to.1[k] += c[i * n + j] * g[k]);
                            }
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// Pairs of elements whose unknowns a mortar term connects. On a displaced mesh any two
    /// elements of the surfaces may meet later.
    pub(crate) fn mortar_pairs(&self) -> Vec<[u32; 2]> {
        let mut out = BTreeSet::new();
        for i in &self.mortars {
            if !i.spec.moved {
                for m in &i.meets {
                    let [a, b, l] = m.elems;
                    out.extend([[a, b], [a, l], [l, b]]);
                }
                continue;
            }
            let behind = |block: i32| {
                let all = 0..self.mesh.n_elems() as u32;
                let on = all.filter(move |&e| self.mesh.subdomain[e as usize] == block);
                on.filter_map(|e| Some((e, self.mesh.side_of_parent(e)?.0)))
            };
            for (l, a) in behind(i.spec.how.secondary) {
                out.insert([a, l]);
                out.extend(behind(i.spec.how.primary).flat_map(|(_, b)| [[a, b], [l, b]]));
            }
        }
        out.into_iter().collect()
    }

    /// Adds the mortar terms.
    pub(crate) fn mortar_sweep<T: Datum, const ABS: bool>(
        &self,
        ph: &Physics,
        st: &State,
        parts: Parts,
        r: &mut [f64],
        mut j: Option<&mut Csr>,
    ) -> Result<()> {
        if ph.mortars.is_empty() || !parts.other || parts.volumes {
            return Ok(());
        }
        if !ph.remembered.is_empty() {
            return Err(Error::not_ported(
                "mortar constraints in problems with stateful material properties are not ported yet",
            ));
        }
        let mut s = <[Scratch<T>; 3]>::default();
        for (k, given) in self.mortars.iter().enumerate() {
            let terms: Vec<&MortarTerm> = (ph.mortars.iter())
                .filter(|t| t.on == k && parts.pick.takes(&t.tags))
                .collect();
            if terms.is_empty() {
                continue;
            }
            let on = match st.moving.and_then(|m| m.mortars.get(k)?.as_ref()) {
                Some(Ok(now)) => now,
                Some(Err(e)) => return Err(e.clone()),
                None => given,
            };
            for m in &on.meets {
                self.meet::<T, ABS>(ph, st, &on.spec, (m, &terms), &mut s)?;
                let s = &s[0];
                let n = s.dofs.len();
                for (i, &a) in s.dofs.iter().enumerate() {
                    r[a as usize] += if parts.pick.is_abs() {
                        s.re[i].abs()
                    } else {
                        s.re[i]
                    };
                    let Some(j) = j.as_deref_mut().filter(|_| T::CAP > 0) else {
                        continue;
                    };
                    for (v, &b) in s.ke[i * n..(i + 1) * n].iter().zip(&s.dofs) {
                        if *v != 0.0 {
                            let at = j.find(a as usize, b as usize).ok_or_else(|| {
                                Error::solve("internal error: a mortar term outside the pattern of the matrix")
                            })?;
                            j.val[at] += v;
                        }
                    }
                }
            }
            // multipliers without a partner are zero (`zeroInactiveLMDofs`)
            for t in &terms {
                let Some(v) = t.multiplier else { continue };
                let mut idle = Vec::new();
                if self.dofs.vars[v].fe.is_nodal() {
                    idle.extend(
                        on.idle_nodes
                            .iter()
                            .filter_map(|&n| self.dofs.node_dof(v, n)),
                    );
                } else {
                    let mut d = Vec::new();
                    for &e in &on.idle_elems {
                        self.dofs.elem_dofs(&self.mesh, v, e as usize, &mut d);
                    }
                    idle.extend(d.into_iter().map(|d| d as usize));
                }
                for d in idle {
                    r[d] += if ABS { st.u[d].abs() } else { st.u[d] };
                    if let Some(j) = j.as_deref_mut().filter(|_| T::CAP > 0)
                        && let Some(at) = j.find(d, d)
                    {
                        j.val[at] += 1.0;
                    }
                }
            }
        }
        Ok(())
    }

    /// Vector and matrix of the terms of one segment, left in the first work space.
    fn meet<T: Datum, const ABS: bool>(
        &self,
        ph: &Physics,
        st: &State,
        on: &MortarSpec,
        (m, terms): (&Meet, &[&MortarTerm]),
        [a, b, l]: &mut [Scratch<T>; 3],
    ) -> Result<()> {
        let mesh = &*self.mesh;
        let nv = self.dofs.vars.len();
        let at = |k: usize| Place {
            e: m.elems[k] as usize,
            side: m.sides.get(k).map(|&s| s as usize),
            tables: &m.tables[k],
            k: usize::from(k < 2),
            weights: None,
            boundary: on.boundaries.get(k).copied().unwrap_or(0),
            moved: on.moved && k < 2 && !ph.displacements.is_empty(),
        };
        let st = &State {
            history: None,
            ..*st
        };
        b.shift = nv;
        // the multipliers live on the surface alone, so they use the slots of the secondary side
        let plain = Physics {
            coord: ph.coord,
            n_props: ph.n_props,
            grad_dot: ph.grad_dot,
            ..Physics::default()
        };
        self.reinit_at(&plain, st, at(2), l)?;
        self.reinit_at(ph, st, at(0), a)?;
        self.reinit_at(ph, st, at(1), b)?;
        let mut places = Vec::with_capacity(2 * nv);
        let mut start = vec![0];
        a.dofs.clear();
        for r in 0..2 * nv {
            let v = r % nv;
            let on = |k: usize| self.dofs.vars[v].on_block(mesh.subdomain[m.elems[k] as usize]);
            let k = if r >= nv {
                1
            } else if on(0) {
                0
            } else {
                2
            };
            self.dofs
                .elem_dofs(mesh, v, m.elems[k] as usize, &mut a.dofs);
            places.push(k);
            start.push(a.dofs.len());
        }
        let n = a.dofs.len();
        a.re.clear();
        a.re.resize(n, 0.0);
        a.ke.clear();
        a.ke.resize(if T::CAP > 0 { n * n } else { 0 }, 0.0);
        let mut fluxes: Vec<[Flux<T>; 3]> = Vec::new();
        let mut single: Vec<T> = Vec::new();
        for t in terms {
            let batches = [&a.batch, &b.batch, &l.batch];
            T::mortar(
                &*t.obj,
                &st.ctx,
                (batches, &m.normals, m.sizes),
                &mut fluxes,
                &mut single,
            );
            let dphi = [&a.dphi, &b.dphi, &l.dphi];
            let shapes = |k: usize, fe: usize| {
                let table = usize::from(k < 2);
                (&m.tables[k].basis[fe][table][..], &dphi[k][fe][..])
            };
            let per = single.len() / m.weights.len().max(1);
            // the rows of the fields, then those of the scalar variables
            let fields = (t.vars.iter().enumerate()).filter_map(|(k, v)| Some((k, (*v)?, None)));
            let scalars = (t.scalars.iter().enumerate().take(per)).map(|(h, &v)| (0, v, Some(h)));
            for (k, var, single_row) in fields.chain(scalars) {
                let row = if k == 1 { nv + var } else { var };
                let na = start[row + 1] - start[row];
                if na == 0 {
                    continue;
                }
                if places[row] != k {
                    return Err(Error::not_ported(format!(
                        "'{}': a Lagrange multiplier that also exists in the bodies is not ported yet",
                        t.name
                    )));
                }
                let test = shapes(k, self.fe_of[t.test.filter(|_| k == 2).unwrap_or(var)]);
                for (q, flux) in fluxes.iter().enumerate() {
                    let w = m.weights[q] * ph.coord.factor(&m.points[q]);
                    let mut f = match single_row {
                        Some(h) => Flux::source(single[q * per + h]),
                        None => flux[k],
                    };
                    if k < 2 && single_row.is_none() && at(k).moved {
                        let back = if k == 0 { &a.back[q] } else { &b.back[q] };
                        f.flux = back.flux(f.flux);
                    }
                    add_row::<T, ABS>(&f, w, test, q, &mut a.re[start[row]..start[row + 1]]);
                    if T::CAP == 0 {
                        continue;
                    }
                    for c in 0..2 * nv {
                        let nc = start[c + 1] - start[c];
                        if nc > 0 {
                            let trial = shapes(places[c], self.fe_of[c % nv]);
                            let to = (&mut a.ke[..], n, start[row], start[c]);
                            add_block::<T, ABS>(&f, w, c, (test, q, na), (trial, q, nc), to);
                        }
                    }
                }
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::dual;
    use mrs_fe::geometric;
    use mrs_mesh::ElemType;

    #[test]
    fn dual_functions_of_quadratic_faces_have_positive_weights() {
        for (t, corners, at_corner, at_edge) in [
            (ElemType::Quad8, 4, 0.2, 0.8),
            (ElemType::Tri6, 3, 1.0 / 15.0, 0.1),
        ] {
            let r = mrs_fe::rule(t.linear(), 5);
            let n = 2 * corners;
            let phi: Vec<f64> = (r.points.iter())
                .flat_map(|&p| (0..n).map(move |i| geometric(t, i, p).0))
                .collect();
            let c = dual(&phi, &r.weights, n, corners).unwrap();
            let mut all = 0.0;
            for j in 0..n {
                let of = |row: &[f64]| (0..n).map(|i| c[i * n + j] * row[i]).sum::<f64>();
                let x: f64 = (phi.chunks(n).zip(&r.weights))
                    .map(|(p, w)| w * of(p))
                    .sum();
                assert!(
                    (x - if j < corners { at_corner } else { at_edge }).abs() < 1e-12,
                    "{t:?} {j}: {x}"
                );
                all += of(&phi[..n]);
            }
            assert!((all - 1.0).abs() < 1e-12);
        }
    }

    #[test]
    fn dual_functions_of_a_line() {
        // Gauss's two points; the dual functions of a line are (1 - 3 xi) / 2 and (1 + 3 xi) / 2
        let g = 1.0 / 3.0f64.sqrt();
        let phi: Vec<f64> = [-g, g]
            .iter()
            .flat_map(|x| [0.5 * (1.0 - x), 0.5 * (1.0 + x)])
            .collect();
        let c = dual(&phi, &[1.0, 1.0], 2, 0).unwrap();
        for (x, want) in c.iter().zip([2.0, -1.0, -1.0, 2.0]) {
            assert!((x - want).abs() < 1e-14);
        }
        assert!(dual(&phi[..2], &[1.0], 2, 0).is_none());
    }
}

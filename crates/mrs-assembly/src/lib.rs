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

mod gaps;
mod mortar;
mod moved;
mod points;
#[allow(unsafe_code)]
mod scatter;
mod share;
mod tags;

pub use gaps::{GapSource, GapSpec, Moving};
pub use mortar::{MortarSpec, MortarTerm};
use mrs_ad::Dual;
use mrs_core::{Error, Result};
use mrs_dof::{DofMap, is_valid_coloring, is_valid_face_coloring};
use mrs_fe::{FeType, QpGeom, Table, positive_rule, rule};
pub use mrs_fe::{hmax, locate};
use mrs_linalg::Csr;
use mrs_mesh::{ElemType, Mesh, Point};
pub use mrs_objects::Coord;
use mrs_objects::Coupled;
use mrs_objects::{
    Ctx, Datum, FaceMaterialObj, FaceObj, Flux, MaterialObj, NodalObj, QpBatch, VarQp, WeakObj,
};
pub use points::{Missing, PointTerm};
use rayon::prelude::*;
use scatter::{Shared, Wide};
pub use share::{Share, share_among};
use std::collections::BTreeMap;
use std::sync::Arc;
pub use tags::{Pick, Tags};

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
    /// Acts on the mesh displaced by the solution (`use_displaced_mesh`).
    pub moved: bool,
    /// Its integrals over the test functions are the flux that [`Physics::sources`] put on the
    /// other side of a gap.
    pub flux: bool,
    pub tags: Tags,
}

/// A discontinuous Galerkin kernel or an interface kernel.
pub struct FaceTerm {
    pub name: String,
    pub obj: Box<dyn FaceObj>,
    /// Row variables on the two sides.
    pub vars: [Option<usize>; 2],
    /// Sides (element, side) of either element at which the term does not act, sorted.
    pub except: Vec<(u32, u8)>,
    pub on: Faces,
    pub time: bool,
    /// Acts on the displaced mesh, as in [`Term`].
    pub moved: bool,
    /// For the rows on either side.
    pub tags: [Tags; 2],
}

/// The faces at which a term acts.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Faces {
    /// All faces between elements of these blocks.
    Inside(Vec<i32>),
    /// The sides of these boundaries that have an element behind them.
    Of(Vec<i32>),
}

/// A material that exists at the interfaces given by boundaries.
pub struct FaceMaterialTerm {
    pub obj: Box<dyn FaceMaterialObj>,
    pub offsets: Vec<usize>,
    pub boundaries: Vec<i32>,
}

/// A side between two elements at which some term acts.
struct Face {
    /// Element, its side, the other element, its side.
    at: [u32; 4],
    /// Boundary that lists the side; `None` when it is visited as a side between elements.
    boundary: Option<i32>,
    /// Position on the other side of each quadrature point.
    order: Vec<usize>,
    /// Tables of the volume and of the points on the side of the other element, if that is
    /// coarser and its own points lie elsewhere.
    there: Option<Box<TypeTables>>,
}

pub struct NodalTerm {
    pub name: String,
    pub obj: Box<dyn NodalObj>,
    pub var: usize,
    pub boundaries: Vec<i32>,
    /// Reads the places of the displaced mesh.
    pub moved: bool,
    pub tags: Tags,
}

/// A nodal kernel.
pub struct NodeTerm {
    pub name: String,
    pub obj: Box<dyn NodalObj>,
    pub var: usize,
    /// The nodes where it acts; twice where it counts twice.
    pub nodes: Vec<u32>,
    /// Blocks it covers.
    pub blocks: Vec<i32>,
    pub time: bool,
    /// Reads the places of the displaced mesh.
    pub moved: bool,
    pub tags: Tags,
}

pub struct MaterialTerm {
    pub name: String,
    pub obj: Box<dyn MaterialObj>,
    pub offsets: Vec<usize>,
    pub blocks: Vec<i32>,
    /// Boundaries, for a material that only exists there; `blocks` is empty then.
    pub boundaries: Vec<i32>,
    /// Computed on the displaced mesh, whichever mesh reads the properties.
    pub moved: bool,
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

/// All objects that contribute to the equations. Materials are in dependency order.
#[derive(Default)]
pub struct Physics {
    pub kernels: Vec<Term>,
    pub side_bcs: Vec<Term>,
    pub nodal_bcs: Vec<NodalTerm>,
    /// Terms added at nodes, without integration.
    pub nodes: Vec<NodeTerm>,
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
    pub faces: Vec<FaceTerm>,
    pub face_materials: Vec<FaceMaterialTerm>,
    /// Constraints between two surfaces.
    pub mortars: Vec<MortarTerm>,
    /// The pairs of surfaces that they name.
    pub interfaces: Vec<MortarSpec>,
    /// Class of each kernel.
    pub classes: BTreeMap<String, &'static str>,
    /// The variables that displace the mesh along the axes; empty if it is fixed.
    pub displacements: Vec<Coupled>,
    /// Some object reads the size of the element behind a side.
    pub sizes: bool,
    /// Some term reads a user object that depends on all unknowns, which the matrix lacks.
    pub nonlocal: bool,
    pub sources: Vec<GapSource>,
    /// Sources concentrated at points; [`Assembler::locate_points`] finds their elements.
    pub points: Vec<PointTerm>,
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
    /// Solution from which the values across gaps are taken: `u`, unless their effect alone is
    /// asked for.
    pub beyond: &'a [f64],
    /// Searches across gaps that follow the solution.
    pub moving: Option<&'a Moving>,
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
    /// Leaves out the sides of the elements and concentrated sources.
    pub volumes: bool,
    pub pick: Pick,
}
impl Parts {
    pub const ALL: Self = Self {
        time: true,
        other: true,
        lump: false,
        volumes: false,
        pick: Pick::System,
    };
    pub const STATIC: Self = Self {
        time: false,
        other: true,
        lump: false,
        volumes: false,
        pick: Pick::System,
    };
    pub const TIME: Self = Self {
        time: true,
        other: false,
        lump: false,
        volumes: false,
        pick: Pick::System,
    };
    #[inline]
    fn take(&self, time: bool, tags: &Tags) -> bool {
        (if time { self.time } else { self.other }) && self.pick.takes(tags)
    }
}

/// Contributions of the kernels, by row; see [`Assembler::volumes`].
pub struct Volumes {
    pub r: Vec<f64>,
    pub j: Vec<f64>,
}

/// Tables of one element type: volume first, then every side.
#[derive(Clone)]
struct TypeTables {
    geo: Vec<Table>,
    /// `basis[fe][table]` as `[qp * n + i]` = (value, reference gradient).
    basis: Vec<Vec<Vec<(f64, [f64; 3])>>>,
}

/// Quadrature points of a volume, of a side, or the points of concentrated sources, in one
/// element.
#[derive(Clone, Copy)]
struct Place<'a> {
    e: usize,
    side: Option<usize>,
    tables: &'a TypeTables,
    /// The table of `tables` that holds the points.
    k: usize,
    /// Weights of concentrated sources, which are not integrated.
    weights: Option<&'a [f64]>,
    /// The boundary whose conditions are evaluated on a side.
    boundary: i32,
    /// On the displaced mesh.
    moved: bool,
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
    faces: Vec<Face>,
    face_colors: Vec<Vec<u32>>,
    gaps: Vec<gaps::Gap>,
    /// Concentrated sources by element.
    spots: BTreeMap<u32, Vec<points::Spot>>,
    mortars: Vec<mortar::Interface>,
    /// Those of `fes` whose functions on a mortar surface are biorthogonal.
    duals: Vec<usize>,
    side_order: usize,
    /// The processes that share the assembly, if there are several.
    group: Option<Arc<dyn Share>>,
}

/// Mark of a side in `Assembler::sides` that only face terms visit; no mesh uses this number.
const FACE: i32 = i32::MIN;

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
    pairs: Vec<[Flux<T>; 2]>,
    /// On the displaced mesh, how the terms are taken back to the mesh as given.
    back: Vec<moved::Back<T>>,
    /// Added to the index of a variable to get its derivative slots: on the second side of a
    /// face the unknowns are others.
    shift: usize,
}

/// Values and gradients of the shape functions at the points of a side or volume.
type Shapes<'a> = (&'a [(f64, [f64; 3])], &'a [Point]);

/// Adds the products of a flux with the test functions at point `q` to the element vector.
#[inline(always)]
fn add_row<T: Datum, const ABS: bool>(
    f: &Flux<T>,
    w: f64,
    (ba, da): Shapes,
    q: usize,
    re: &mut [f64],
) {
    let na = re.len();
    let (src, flx) = (f.source.val(), f.flux.map(|x| x.val()));
    for (i, re) in re.iter_mut().enumerate() {
        let g = &da[q * na + i];
        let t = [
            ba[q * na + i].0 * src,
            g[0] * flx[0],
            g[1] * flx[1],
            g[2] * flx[2],
        ];
        *re += if ABS {
            w * (t[0].abs() + t[1].abs() + t[2].abs() + t[3].abs())
        } else {
            w * (t[0] + t[1] + t[2] + t[3])
        };
    }
}

/// Adds the products of the derivatives of a flux with test and trial functions. `b` is the
/// slot of the variable; `p` the point among those of the trial functions.
#[inline(always)]
fn add_block<T: Datum, const ABS: bool>(
    f: &Flux<T>,
    w: f64,
    b: usize,
    ((ba, da), q, na): (Shapes, usize, usize),
    ((bb, db), p, nb): (Shapes, usize, usize),
    // matrix, its row length, first row and column
    (ke, n, row, col): (&mut [f64], usize, usize, usize),
) {
    // derivatives with respect to (value, gradient) of the variable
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
        return;
    }
    for i in 0..na {
        let (v, g) = (ba[q * na + i].0, &da[q * na + i]);
        let l: [f64; 4] = std::array::from_fn(|k| {
            let t = [v * c[0][k], g[0] * c[1][k], g[1] * c[2][k], g[2] * c[3][k]];
            if ABS {
                t[0].abs() + t[1].abs() + t[2].abs() + t[3].abs()
            } else {
                t[0] + t[1] + t[2] + t[3]
            }
        });
        let at = (row + i) * n + col;
        for (j, ke) in ke[at..at + nb].iter_mut().enumerate() {
            let (v, g) = (bb[p * nb + j].0, &db[p * nb + j]);
            let t = [l[0] * v, l[1] * g[0], l[2] * g[1], l[3] * g[2]];
            *ke += if ABS {
                t[0].abs() + t[1].abs() + t[2].abs() + t[3].abs()
            } else {
                t[0] + t[1] + t[2] + t[3]
            };
        }
    }
}

impl Assembler {
    pub fn mesh(&self) -> &Mesh {
        &self.mesh
    }
    pub fn shared_mesh(&self) -> Arc<Mesh> {
        self.mesh.clone()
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
        negative_weights: bool,
    ) -> Result<Self> {
        let volume_rule = if negative_weights {
            rule
        } else {
            positive_rule
        };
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
                let mut geo = vec![Table::volume_by(t, volume_rule(t, order))];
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
            faces: Vec::new(),
            face_colors: Vec::new(),
            gaps: Vec::new(),
            spots: BTreeMap::new(),
            mortars: Vec::new(),
            duals: Vec::new(),
            side_order,
            group: share::group(),
        })
    }

    /// Prepares the faces that the face terms of `ph` visit. Call it before [`Self::matrix`].
    pub fn with_faces(mut self, ph: &Physics) -> Result<Self> {
        let (mut inside, mut of) = (false, Vec::new());
        for t in &ph.faces {
            match &t.on {
                Faces::Inside(_) => inside = true,
                Faces::Of(b) => of.extend(b.iter().copied()),
            }
        }
        if !inside && of.is_empty() {
            return Ok(self);
        }
        of.sort_unstable();
        of.dedup();
        let mesh = self.mesh.clone();
        let internal = mesh.internal_sides();
        let hanging: std::collections::HashSet<[u32; 4]> = mesh.hanging.iter().copied().collect();
        let mut behind = BTreeMap::new();
        for &[a, s, b, t] in &internal {
            behind.insert((a, s), (b, t));
            behind.insert((b, t), (a, s));
        }
        let mut at: Vec<([u32; 4], Option<i32>)> = Vec::new();
        if inside {
            at.extend(internal.iter().map(|&f| (f, None)));
        }
        for id in of {
            for &(e, s) in mesh.side_sets.get(&id).into_iter().flatten() {
                if let Some(&(b, t)) = behind.get(&(e, u32::from(s))) {
                    at.push(([e, u32::from(s), b, t], Some(id)));
                }
            }
        }
        let (mut here, mut there) = (QpGeom::default(), QpGeom::default());
        for (at, boundary) in at {
            let coarse = hanging.contains(&at);
            let (order, tables) = match coarse {
                true => {
                    let tables = self.inside(at, &mut here)?;
                    ((0..here.xyz.len()).collect(), Some(Box::new(tables)))
                }
                false => (self.matching(at, &mut here, &mut there)?, None),
            };
            for k in [0, 2] {
                let (list, s) = (&mut self.sides[at[k] as usize], at[k + 1] as u8);
                if !list.iter().any(|x| x.0 == s) {
                    list.push((s, FACE));
                }
            }
            self.faces.push(Face {
                at,
                boundary,
                order,
                there: tables,
            });
        }
        let pairs = self.face_pairs();
        self.face_colors = self.dofs.color_faces(&mesh, &pairs);
        // as for the elements: the scatter relies on this property
        if !is_valid_face_coloring(&self.dofs, &mesh, &pairs, &self.face_colors) {
            return Err(Error::solve("internal error: invalid face colouring"));
        }
        Ok(self)
    }

    fn face_pairs(&self) -> Vec<[u32; 2]> {
        self.faces.iter().map(|f| [f.at[0], f.at[2]]).collect()
    }

    /// The states of the two elements at a side between them, without materials: the finer one
    /// at its quadrature points, and the other at the same places. Returns the position of each
    /// point on the second side.
    pub fn facing(
        &self,
        (at, hangs): ([u32; 4], bool),
        st: &State,
        coord: mrs_objects::Coord,
        [a, b]: &mut [Scratch<f64>; 2],
    ) -> Result<Vec<usize>> {
        let ph = Physics {
            coord,
            ..Physics::default()
        };
        let st = State {
            history: None,
            ..*st
        };
        let (order, tables) = match hangs {
            true => {
                let tables = self.inside(at, &mut a.geom)?;
                ((0..a.geom.xyz.len()).collect(), Some(tables))
            }
            false => (self.matching(at, &mut a.geom, &mut b.geom)?, None),
        };
        let mut far = self.place(at[2] as usize, Some(at[3] as usize));
        if let Some(t) = &tables {
            (far.tables, far.k) = (t, 1);
        }
        self.reinit(&ph, &st, at[0] as usize, Some(at[1] as usize), a)?;
        self.reinit_at(&ph, &st, far, b)?;
        Ok(order)
    }

    /// Tables of a coarser element at the quadrature points of the side of a finer one.
    fn inside(&self, [e, s, big, back]: [u32; 4], here: &mut QpGeom) -> Result<TypeTables> {
        let coords = |e: u32| -> Vec<Point> {
            let nodes = self.mesh.elem(e as usize).iter();
            nodes.map(|&n| self.mesh.nodes[n as usize]).collect()
        };
        let fine = &self.tables[&self.mesh.types[e as usize]].geo[s as usize + 1];
        let (t, corners) = (self.mesh.types[big as usize], coords(big));
        let points = (fine.reinit(&coords(e), here))
            .then(|| {
                let of = |x: &Point| mrs_fe::inverse_map(t, &corners, *x, 1e-6);
                here.xyz.iter().map(of).collect::<Option<Vec<_>>>()
            })
            .flatten()
            .ok_or_else(|| {
                Error::solve(format!(
                    "the side of element {e} does not lie on that of the coarser element {big}"
                ))
            })?;
        // the finer side is a half or a quarter of the coarser one
        let part = 0.5f64.powi(t.dim() as i32 - 1);
        let weights = fine.weights.iter().map(|w| w * part).collect();
        let geo = vec![
            self.tables[&t].geo[0].clone(),
            Table::side_at(t, back as usize, points, weights),
        ];
        let live = |f: &FeType| f.support(t).is_some();
        let basis = (self.fes.iter())
            .map(|f| match live(f) {
                true => geo.iter().map(|g| g.basis(*f)).collect(),
                false => vec![Vec::new(); 2],
            })
            .collect();
        Ok(TypeTables { geo, basis })
    }

    /// Finds each quadrature point of a side among those of the same side of the other element.
    fn matching(&self, f: [u32; 4], here: &mut QpGeom, there: &mut QpGeom) -> Result<Vec<usize>> {
        for (k, g) in [(0, &mut *here), (2, &mut *there)] {
            let e = f[k] as usize;
            let coords: Vec<Point> = (self.mesh.elem(e).iter())
                .map(|&n| self.mesh.nodes[n as usize])
                .collect();
            let table = &self.tables[&self.mesh.types[e]].geo[f[k + 1] as usize + 1];
            if !table.reinit(&coords, g) {
                return Err(Error::solve(format!(
                    "element {e} has a negative or zero Jacobian determinant"
                )));
            }
        }
        let far = |a: &Point, b: &Point| (0..3).map(|k| (a[k] - b[k]).powi(2)).sum::<f64>();
        let first = here.xyz[0];
        let size = here.xyz.iter().map(|p| far(p, &first)).fold(0.0, f64::max);
        let mut out = Vec::with_capacity(here.xyz.len());
        for p in &here.xyz {
            let near = (0..there.xyz.len())
                .min_by(|&a, &b| far(p, &there.xyz[a]).total_cmp(&far(p, &there.xyz[b])));
            match near.filter(|&n| here.xyz.len() == 1 || far(p, &there.xyz[n]) <= 1e-10 * size) {
                Some(n) if !out.contains(&n) => out.push(n),
                _ => {
                    return Err(Error::not_ported(format!(
                        "the sides of the elements {} and {} do not match; terms on such faces are not ported yet",
                        f[0], f[2]
                    )));
                }
            }
        }
        Ok(out)
    }

    /// Number of faces at which face terms act.
    pub fn n_faces(&self) -> usize {
        self.faces.len()
    }
    pub fn n_colors(&self) -> usize {
        self.colors.len()
    }
    pub fn matrix(&self) -> Csr {
        let (p, c) = self.dofs.sparsity(&self.mesh, &{
            let mut pairs = self.face_pairs();
            pairs.extend(self.mortar_pairs());
            pairs
        });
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
        self.reinit_at(ph, st, self.place(e, side), s)
    }

    /// As [`Self::reinit`], if asked for on the mesh displaced by the solution.
    pub fn reinit_on<T: Datum>(
        &self,
        ph: &Physics,
        st: &State,
        (e, side, moved): (usize, Option<usize>, bool),
        s: &mut Scratch<T>,
    ) -> Result<()> {
        let mut at = self.place(e, side);
        at.moved = moved && !ph.displacements.is_empty();
        self.reinit_at(ph, st, at, s)
    }

    /// Place of a node, if asked for on the displaced mesh.
    pub fn node_at(&self, ph: &Physics, st: &State, node: u32, moved: bool) -> Point {
        let mut p = self.mesh.nodes[node as usize];
        for (x, v) in p.iter_mut().zip(&ph.displacements).filter(|_| moved) {
            let (map, u, v) = match v {
                Coupled::Sol(v) => (&self.dofs, st.u, *v),
                Coupled::Aux(v) => (&self.aux, st.aux, *v),
                Coupled::Const(_) => continue,
            };
            *x += map.node_dof(v, node).map_or(0.0, |d| u[d]);
        }
        p
    }

    /// The mesh displaced by the solution.
    pub fn displaced(&self, ph: &Physics, st: &State) -> Mesh {
        let mut mesh = (*self.mesh).clone();
        for (n, x) in mesh.nodes.iter_mut().enumerate() {
            *x = self.node_at(ph, st, n as u32, true);
        }
        mesh
    }

    /// Mean of the nodes of an element, if asked for on the displaced mesh.
    pub fn centroid_at(&self, ph: &Physics, st: &State, e: usize, moved: bool) -> Point {
        if !moved || ph.displacements.is_empty() {
            return self.mesh.centroid(e);
        }
        let nodes = self.mesh.elem(e);
        let mut c = [0.0; 3];
        for &n in nodes {
            let p = self.node_at(ph, st, n, true);
            (0..3).for_each(|k| c[k] += p[k] / nodes.len() as f64);
        }
        c
    }

    /// Shape functions of a variable at the points of [`Self::reinit`], `[q * n + i]`. The
    /// auxiliary variables follow the others.
    pub fn shapes(&self, var: usize, e: usize, side: Option<usize>) -> &[(f64, [f64; 3])] {
        let at = self.place(e, side);
        &at.tables.basis[self.fe_of[var]][at.k]
    }

    /// The quadrature points of the volume or of one side of element `e`.
    fn place(&self, e: usize, side: Option<usize>) -> Place<'_> {
        Place {
            e,
            side,
            tables: &self.tables[&self.mesh.types[e]],
            k: side.map_or(0, |s| s + 1),
            weights: None,
            boundary: 0,
            moved: false,
        }
    }

    fn reinit_at<T: Datum>(
        &self,
        ph: &Physics,
        st: &State,
        at: Place,
        s: &mut Scratch<T>,
    ) -> Result<()> {
        let mesh = &*self.mesh;
        let Place {
            e, side, tables, k, ..
        } = at;
        let (t, tt) = (mesh.types[e], tables);
        let table = &tt.geo[k];
        s.coords.clear();
        s.coords
            .extend(mesh.elem(e).iter().map(|&n| mesh.nodes[n as usize]));
        let mut volume = 0.0;
        if ph.sizes && side.is_some() && tt.geo[0].reinit(&s.coords, &mut s.geom) {
            let points = s.geom.xyz.iter().zip(&s.geom.jxw);
            volume = points.map(|(x, j)| j * ph.coord.factor(x)).sum();
        }
        if !table.reinit(&s.coords, &mut s.geom) {
            return Err(Error::solve(format!(
                "element {e} has a negative or zero Jacobian determinant"
            )));
        }
        let nq = table.n_qp();
        if let Some(w) = at.weights {
            s.geom.jxw.copy_from_slice(w);
        } else {
            for (x, j) in s.geom.xyz.iter().zip(&mut s.geom.jxw) {
                *j *= ph.coord.factor(x);
            }
        }
        s.batch
            .resize(nq, self.dofs.vars.len(), self.aux.vars.len(), ph.n_props);
        s.batch.p.copy_from_slice(&s.geom.xyz);
        s.batch.site = mrs_objects::Site {
            elem: e as u32,
            side: side.unwrap_or(0) as u8,
            boundary: at.boundary,
            block: self.mesh.subdomain[e],
        };
        s.batch.size = volume / s.geom.jxw.iter().sum::<f64>();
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
        self.values(ph, st, at, s);
        s.back.clear();
        // materials are computed on the mesh they ask for
        let mut other = None;
        if !ph.displacements.is_empty()
            && (at.moved || ph.materials.iter().any(|m| m.moved && self.at(m, e, side)))
        {
            let given = (s.batch.clone(), s.geom.jxw.clone());
            moved::displace(ph, (t.dim(), e), &table.weights, at.weights.is_some(), s)?;
            let mut there = given.0;
            if !at.moved {
                std::mem::swap(&mut there, &mut s.batch);
                s.geom.jxw = given.1;
                s.back.clear();
            }
            other = Some(there);
            if at.moved && ph.sizes && side.is_some() {
                let nodes = mesh.elem(e).iter();
                let coords: Vec<Point> = nodes.map(|&n| self.node_at(ph, st, n, true)).collect();
                let mut g = QpGeom::default();
                if tt.geo[0].reinit(&coords, &mut g) {
                    let points = g.xyz.iter().zip(&g.jxw);
                    let volume: f64 = points.map(|(x, j)| j * ph.coord.factor(x)).sum();
                    s.batch.size = volume / s.geom.jxw.iter().sum::<f64>();
                }
            }
        }
        s.batch.gaps.clear();
        if let (Some(k), false) = (side, self.gaps.is_empty()) {
            self.across(st, e, k, nq, &mut s.batch.gaps);
        }
        s.batch.n_past = 0;
        s.batch.past.iter_mut().for_each(Vec::clear);
        let mut starting = false;
        if let Some(h) = st.history {
            if at.weights.is_some() {
                return Err(Error::not_ported(
                    "point sources in problems with stateful material properties are not ported yet",
                ));
            }
            let n = ph.remembered.len();
            let at = self.remembered_at(h, e, side, n)?;
            s.batch.n_past = n;
            for (to, from) in s.batch.past.iter_mut().zip(&h.past) {
                to.extend_from_slice(&from[at..at + nq * n]);
            }
            starting = h.starting;
        }
        for m in ph.materials.iter().filter(|m| self.at(m, e, side)) {
            let swap = other.as_mut().filter(|_| m.moved != at.moved);
            let swapped = swap
                .map(|there| moved::swap_values(&mut s.batch, there))
                .is_some();
            // starting values are plain numbers
            let plain = (&mut s.batch as &mut dyn std::any::Any).downcast_mut::<QpBatch<f64>>();
            if let (true, Some(b)) = (starting, plain) {
                m.obj.start(&st.ctx, b, &m.offsets);
            } else {
                T::material(&*m.obj, &st.ctx, &mut s.batch, &m.offsets);
            }
            if let (true, Some(there)) = (swapped, &mut other) {
                moved::swap_values(&mut s.batch, there);
            }
        }
        Ok(())
    }

    /// Whether a material exists on an element or one of its sides.
    fn at(&self, m: &MaterialTerm, e: usize, side: Option<usize>) -> bool {
        let on_side = |k: usize| {
            let mut ids = self.sides[e].iter().filter(|x| x.0 as usize == k);
            ids.any(|x| m.boundaries.contains(&x.1))
        };
        m.blocks.contains(&self.mesh.subdomain[e]) || side.is_some_and(on_side)
    }

    /// Values of the variables at the points of a place.
    fn values<T: Datum>(&self, ph: &Physics, st: &State, at: Place, s: &mut Scratch<T>) {
        let mesh = &*self.mesh;
        let Place {
            e, tables: tt, k, ..
        } = at;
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
                    s.batch.vars[q * nv + v] = seeded(v + s.shift, val, g, dot, st.dudot);
                    if ph.grad_dot {
                        let mut g = [0.0; 3];
                        for (l, &d) in s.dofs.iter().enumerate() {
                            for r in 0..3 {
                                g[r] += dphi[q * n + l][r] * u_dot[d as usize];
                            }
                        }
                        s.batch.grad_dots[q * nv + v] = std::array::from_fn(|k| {
                            T::seed(g[k], 4 * (v + s.shift) + 1 + k, st.dudot)
                        });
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
    fn remembered_at(&self, h: &History, e: usize, side: Option<usize>, n: usize) -> Result<usize> {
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

    /// For every remembered value of this mesh, the place of the one it continues in the memory
    /// of the mesh `was`: that of the nearest quadrature point (`ProjectMaterialProperties`).
    pub fn heirs(
        &self,
        ph: &Physics,
        was: &Self,
        origins: &[mrs_mesh::Origin],
    ) -> Result<Vec<usize>> {
        use mrs_mesh::Origin;
        let n = ph.remembered.len();
        let (Some(new), Some(old)) = (self.history(ph), was.history(ph)) else {
            return Ok(Vec::new());
        };
        let mut out = Vec::with_capacity(new.past[0].len());
        // points of a volume or side of an old element, with the places of their values
        let points = |e: u32, side: Option<usize>| -> Option<(&[[f64; 3]], usize)> {
            let at = was.remembered_at(&old, e as usize, side, n).ok()?;
            let geo = &was.tables[&was.mesh.types[e as usize]].geo;
            Some((&geo[side.map_or(0, |s| s + 1)].points, at))
        };
        for (e, origin) in origins.iter().enumerate() {
            let t = self.mesh.types[e];
            let mut sides: Vec<Option<usize>> = vec![None];
            for &(k, _) in &self.sides[e] {
                if !sides.contains(&Some(k as usize)) {
                    sides.push(Some(k as usize));
                }
            }
            for side in sides {
                let own = &self.tables[&t].geo[side.map_or(0, |s| s + 1)].points;
                let corners = |s: usize| t.side_vertices(s).iter().map(|&v| t.node_ref(v as usize));
                // old points in the coordinates in which the new ones are given
                let mut from: Vec<([f64; 3], usize)> = Vec::new();
                let mut add = |e: u32, s: Option<usize>, map: &dyn Fn([f64; 3]) -> [f64; 3]| {
                    let Some((x, at)) = points(e, s) else {
                        return false;
                    };
                    from.extend(x.iter().enumerate().map(|(q, x)| (map(*x), at + q * n)));
                    true
                };
                let mut place: Box<dyn Fn([f64; 3]) -> [f64; 3]> = Box::new(|r| r);
                match origin {
                    Origin::Same(p) => {
                        if !add(*p, side, &|r| r) {
                            add(*p, None, &|r| r);
                        }
                    }
                    Origin::Part(p, child) => {
                        let on = |s: usize| {
                            let mut big = 0..t.n_sides();
                            big.find(|&b| corners(s).all(|x| mrs_mesh::on_side(t, b, child.map(x))))
                        };
                        let outer = side.and_then(on);
                        if outer.is_none() || !add(*p, outer, &|r| r) {
                            add(*p, None, &|r| r);
                        }
                        let child = child.clone();
                        place = Box::new(move |r| child.map(r));
                    }
                    Origin::Union(kids) => {
                        let mut found = false;
                        for (p, child) in kids {
                            let Some(big) = side else { break };
                            let on = |s: &usize| {
                                corners(*s).all(|x| mrs_mesh::on_side(t, big, child.map(x)))
                            };
                            if let Some(s) = (0..t.n_sides()).find(on) {
                                found |= add(*p, Some(s), &|r| child.map(r));
                            }
                        }
                        if !found {
                            for (p, child) in kids {
                                add(*p, None, &|r| child.map(r));
                            }
                        }
                    }
                }
                for r in own {
                    let r = place(*r);
                    let far = |x: &[f64; 3]| (0..3).map(|k| (x[k] - r[k]).powi(2)).sum::<f64>();
                    let near = from.iter().fold((f64::INFINITY, 0), |best, (x, at)| {
                        let d = far(x);
                        // the first of equally near ones
                        if d < best.0 - 1e-14 { (d, *at) } else { best }
                    });
                    out.extend(near.1..near.1 + n);
                }
            }
        }
        Ok(out)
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

    /// Offsets of the variables in the vector of element `e`.
    fn starts(&self, e: usize) -> Vec<usize> {
        let mut start = vec![0; self.dofs.vars.len() + 1];
        for (v, var) in self.dofs.vars.iter().enumerate() {
            let live = var.on_block(self.mesh.subdomain[e]);
            start[v + 1] = start[v]
                + if live {
                    var.fe.n_dofs(self.mesh.types[e])
                } else {
                    0
                };
        }
        start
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
        let start = self.starts(e);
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
        self.terms::<T, ABS>(ph, st, parts, self.place(e, None), &start, s, &kernels)?;
        let sides = if parts.volumes {
            &[]
        } else {
            &self.sides[e][..]
        };
        for &(side, id) in sides {
            let bcs: Vec<&Term> = ph.side_bcs.iter().filter(|b| b.ids.contains(&id)).collect();
            let mut at = self.place(e, Some(side as usize));
            at.boundary = id;
            self.terms::<T, ABS>(ph, st, parts, at, &start, s, &bcs)?;
        }
        if !self.spots.is_empty() && !parts.volumes {
            for spot in self.spots.get(&(e as u32)).into_iter().flatten() {
                let term = [&ph.points[spot.term].term];
                self.terms::<T, ABS>(ph, st, parts, spot.place(e), &start, s, &term)?;
            }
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
        at: Place,
        start: &[usize],
        s: &mut Scratch<T>,
        terms: &[&Term],
    ) -> Result<()> {
        if terms.is_empty() {
            return Ok(());
        }
        let moved = |t: &&Term| t.moved && !ph.displacements.is_empty();
        if !at.moved && terms.iter().any(moved) {
            let (there, here): (Vec<&Term>, Vec<&Term>) = terms.iter().partition(|t| moved(t));
            self.terms::<T, ABS>(ph, st, parts, at, start, s, &here)?;
            let at = Place { moved: true, ..at };
            return self.terms::<T, ABS>(ph, st, parts, at, start, s, &there);
        }
        self.reinit_at(ph, st, at, s)?;
        let n = start[self.dofs.vars.len()];
        let (old, now): (Vec<&Term>, Vec<&Term>) = terms.iter().partition(|t| t.old);
        let lumped = |t: &&Term| parts.lump && t.lump;
        let (lump, now): (Vec<&Term>, Vec<&Term>) = now.into_iter().partition(lumped);
        self.add_terms::<T, ABS>(&st.ctx, parts, at, start, s, (&now, true));
        if !lump.is_empty() && T::CAP > 0 {
            let full = std::mem::replace(&mut s.ke, vec![0.0; n * n]);
            self.add_terms::<T, ABS>(&st.ctx, parts, at, start, s, (&lump, true));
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
            let before = State { ctx, u, aux, ..*st };
            self.values(ph, &before, at, s);
            if at.moved {
                moved::turn(s);
            }
            self.add_terms::<T, ABS>(&ctx, parts, at, start, s, (&old, false));
        }
        Ok(())
    }

    /// Adds some terms at the reinitialised points; the derivatives only if asked for.
    fn add_terms<T: Datum, const ABS: bool>(
        &self,
        ctx: &Ctx,
        parts: Parts,
        at: Place,
        start: &[usize],
        s: &mut Scratch<T>,
        (terms, derivatives): (&[&Term], bool),
    ) {
        if let Pick::Abs(k) = parts.pick {
            // the filter below lets the term pass whatever its tags are
            let parts = Parts {
                pick: Pick::Alone,
                ..parts
            };
            for t in terms.iter().filter(|t| t.tags.abs >> k & 1 != 0) {
                // of this term alone
                let zero = vec![0.0; s.re.len()];
                let mut sum = std::mem::replace(&mut s.re, zero);
                self.add_terms::<T, ABS>(ctx, parts, at, start, s, (&[t], false));
                sum.iter_mut().zip(&s.re).for_each(|(a, r)| *a += r.abs());
                s.re = sum;
            }
            return;
        }
        let nv = self.dofs.vars.len();
        let nq = s.batch.len();
        let n = start[nv];
        let (tt, table) = (at.tables, at.k);
        for a in 0..nv {
            let na = start[a + 1] - start[a];
            // sum of all terms of the row variable, so that the products with the shape
            // functions are formed once
            s.flux.clear();
            s.flux.resize(nq, Flux::default());
            let mut any = false;
            for t in terms
                .iter()
                .filter(|t| t.var == a && parts.take(t.time, &t.tags))
            {
                T::weak(&*t.obj, ctx, &s.batch, &mut s.flux);
                any = true;
            }
            if !any || na == 0 {
                continue;
            }
            (s.flux.iter_mut().zip(&s.back)).for_each(|(f, b)| *f = b.apply(f));
            let test = (
                &tt.basis[self.fe_of[a]][table][..],
                &s.dphi[self.fe_of[a]][..],
            );
            for q in 0..nq {
                let (w, f) = (s.geom.jxw[q], &s.flux[q]);
                add_row::<T, ABS>(f, w, test, q, &mut s.re[start[a]..start[a + 1]]);
                if T::CAP == 0 || !derivatives {
                    continue;
                }
                for b in 0..nv {
                    let trial = (
                        &tt.basis[self.fe_of[b]][table][..],
                        &s.dphi[self.fe_of[b]][..],
                    );
                    let nb = start[b + 1] - start[b];
                    let to = (&mut s.ke[..], n, start[a], start[b]);
                    add_block::<T, ABS>(f, w, b, (test, q, na), (trial, q, nb), to);
                }
            }
        }
    }

    /// Vector and matrix of the terms of one face, over the unknowns of both elements. The
    /// results are in the first work space.
    fn face<T: Datum, const ABS: bool>(
        &self,
        ph: &Physics,
        st: &State,
        parts: Parts,
        f: &Face,
        [a, b]: &mut [Scratch<T>; 2],
    ) -> Result<()> {
        let mesh = &*self.mesh;
        let elems = [f.at[0] as usize, f.at[2] as usize];
        let blocks = elems.map(|e| mesh.subdomain[e]);
        a.dofs.clear();
        a.re.clear();
        a.ke.clear();
        let acts = |t: &&FaceTerm| {
            let acts_on = |k: usize| {
                let side = (f.at[k], f.at[k + 1] as u8);
                t.except.binary_search(&side).is_err()
            };
            (t.tags.iter().any(|g| parts.take(t.time, g)))
                && (t.except.is_empty() || acts_on(0) && acts_on(2))
                && match (&t.on, f.boundary) {
                    (Faces::Inside(ids), None) => blocks.iter().all(|b| ids.contains(b)),
                    (Faces::Of(ids), Some(id)) => ids.contains(&id),
                    _ => false,
                }
        };
        let terms: Vec<&FaceTerm> = ph.faces.iter().filter(acts).collect();
        if terms.is_empty() {
            return Ok(());
        }
        let moved = |t: &&FaceTerm| t.moved && !ph.displacements.is_empty();
        let (there, here): (Vec<&FaceTerm>, Vec<&FaceTerm>) = terms.into_iter().partition(moved);
        let nv = self.dofs.vars.len();
        let mut start = vec![0; 2 * nv + 1];
        for r in 0..2 * nv {
            let (k, var) = (r / nv, &self.dofs.vars[r % nv]);
            let live = var.on_block(blocks[k]);
            start[r + 1] = start[r]
                + if live {
                    var.fe.n_dofs(mesh.types[elems[k]])
                } else {
                    0
                };
        }
        let n = start[2 * nv];
        a.re.resize(n, 0.0);
        a.ke.resize(if T::CAP > 0 { n * n } else { 0 }, 0.0);
        b.shift = nv;
        for (moved, terms) in [(false, here), (true, there)] {
            if !terms.is_empty() {
                self.face_terms::<T, ABS>(ph, st, parts, f, [a, b], &start, (moved, &terms))?;
            }
        }
        a.dofs.clear(); // those of the first element, from `reinit`
        for e in elems {
            for v in 0..nv {
                self.dofs.elem_dofs(mesh, v, e, &mut a.dofs);
            }
        }
        Ok(())
    }

    /// Adds the terms of one face that act on the same mesh.
    #[allow(clippy::too_many_arguments)]
    fn face_terms<T: Datum, const ABS: bool>(
        &self,
        ph: &Physics,
        st: &State,
        parts: Parts,
        f: &Face,
        [a, b]: [&mut Scratch<T>; 2],
        start: &[usize],
        (moved, terms): (bool, &[&FaceTerm]),
    ) -> Result<()> {
        let nv = self.dofs.vars.len();
        let n = start[2 * nv];
        let elems = [f.at[0] as usize, f.at[2] as usize];
        self.reinit_on(ph, st, (elems[0], Some(f.at[1] as usize), moved), a)?;
        match &f.there {
            Some(tables) => {
                let mut at = self.place(elems[1], Some(f.at[3] as usize));
                (at.tables, at.k) = (tables, 1);
                at.moved = moved && !ph.displacements.is_empty();
                self.reinit_at(ph, st, at, b)?;
            }
            None => self.reinit_on(ph, st, (elems[1], Some(f.at[3] as usize), moved), b)?,
        }
        for m in &ph.face_materials {
            if f.boundary.is_none_or(|id| !m.boundaries.contains(&id)) {
                continue;
            }
            let (count, mut out) = (m.offsets.len(), Vec::new());
            T::face_material(
                &*m.obj,
                &st.ctx,
                ([&a.batch, &b.batch], &f.order),
                count,
                &mut out,
            );
            for (q, v) in out.chunks(count.max(1)).enumerate() {
                for (&o, &v) in m.offsets.iter().zip(v) {
                    a.batch.props[q * ph.n_props + o] = v;
                }
            }
        }
        let nq = a.batch.len();
        a.pairs.resize(nq, [Flux::default(); 2]);
        let tables = [0, 1].map(|k| match (&f.there, k) {
            (Some(own), 1) => (&**own, 1),
            _ => {
                let tt = &self.tables[&self.mesh.types[elems[k]]];
                (tt, f.at[2 * k + 1] as usize + 1)
            }
        });
        let dphi = [&a.dphi, &b.dphi];
        let shapes = |r: usize| {
            let (k, fe) = (r / nv, self.fe_of[r % nv]);
            (&tables[k].0.basis[fe][tables[k].1][..], &dphi[k][fe][..])
        };
        for t in terms {
            // as in MOOSE, both variables must exist on their side
            let live =
                |k: usize| t.vars[k].is_none_or(|v| start[k * nv + v] < start[k * nv + v + 1]);
            if !live(0) || !live(1) {
                continue;
            }
            T::face(
                &*t.obj,
                &st.ctx,
                ([&a.batch, &b.batch], &f.order),
                &mut a.pairs,
            );
            if moved {
                for (q, pair) in a.pairs.iter_mut().enumerate() {
                    // the measure is that of the first side
                    let (here, there) = (a.back[q], b.back[f.order[q]]);
                    pair[0] = here.apply(&pair[0]);
                    pair[1] = here.with(&there).apply(&pair[1]);
                }
            }
            // absolute values are those of each term
            let before = match parts.pick.is_abs() {
                true => std::mem::replace(&mut a.re, vec![0.0; n]),
                false => Vec::new(),
            };
            for (k, var) in t.vars.iter().enumerate() {
                let Some(var) = var.filter(|_| parts.pick.takes(&t.tags[k])) else {
                    continue;
                };
                let r = k * nv + var;
                let na = start[r + 1] - start[r];
                for q in 0..nq {
                    let at = [q, f.order[q]];
                    let (w, flux) = (a.geom.jxw[q], &a.pairs[q][k]);
                    let re = &mut a.re[start[r]..start[r + 1]];
                    add_row::<T, ABS>(flux, w, shapes(r), at[k], re);
                    if T::CAP == 0 {
                        continue;
                    }
                    for c in 0..2 * nv {
                        let nc = start[c + 1] - start[c];
                        if nc > 0 {
                            let trial = (shapes(c), at[c / nv], nc);
                            let to = (&mut a.ke[..], n, start[r], start[c]);
                            add_block::<T, ABS>(flux, w, c, (shapes(r), at[k], na), trial, to);
                        }
                    }
                }
            }
            (a.re.iter_mut().zip(before)).for_each(|(r, b)| *r = b + r.abs());
        }
        Ok(())
    }

    /// Adds the face terms. The Jacobian needs derivatives with respect to both sides, hence a
    /// type of twice the capacity.
    fn face_sweep<T: Datum, const ABS: bool>(
        &self,
        ph: &Physics,
        st: &State,
        parts: Parts,
        r: &mut [f64],
        pattern: (&[usize], &[u32]),
        values: &mut [f64],
    ) -> Result<()> {
        if ph.faces.is_empty() {
            return Ok(());
        }
        self.colored(
            &self.face_colors,
            r,
            pattern,
            values,
            |s: &mut [Scratch<T>; 2], i| self.face::<T, ABS>(ph, st, parts, &self.faces[i], s),
        )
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
        self.colored(
            &self.colors,
            r,
            pattern,
            values,
            |s: &mut [Scratch<T>; 2], e| self.element::<T, ABS>(ph, st, parts, e, &mut s[0]),
        )
    }

    /// Computes the contributions of the items of each colour in parallel, which `work` leaves in
    /// the first work space, and scatters them.
    fn colored<T: Datum>(
        &self,
        colors: &[Vec<u32>],
        r: &mut [f64],
        pattern: (&[usize], &[u32]),
        values: &mut [f64],
        work: impl Fn(&mut [Scratch<T>; 2], usize) -> Result<()> + Sync,
    ) -> Result<()> {
        let (r, values) = (Shared::new(r), Shared::new(values));
        let n = self.dofs.n_local;
        for color in colors {
            if let Some(g) = &self.group
                && self.shared(&**g, color, pattern, (&r, &values), &work)?
            {
                continue;
            }
            if n < self.dofs.n_dofs {
                let wide = (color.par_iter().with_min_len(16))
                    .map_init(<[Scratch<T>; 2]>::default, |s, &i| {
                        work(s, i as usize)?;
                        let s = &s[0];
                        scatter::add(n, &s.dofs, &s.re, &s.ke, pattern, &r, &values);
                        Ok(Wide::new(n, &s.dofs, &s.re, &s.ke))
                    })
                    .collect::<Result<Vec<Wide>>>()?;
                wide.iter().for_each(|w| w.add(pattern, &r, &values));
                continue;
            }
            color.par_iter().with_min_len(16).try_for_each_init(
                <[Scratch<T>; 2]>::default,
                |s, &i| {
                    work(s, i as usize)?;
                    let s = &s[0];
                    scatter::add(n, &s.dofs, &s.re, &s.ke, pattern, &r, &values);
                    Ok::<(), Error>(())
                },
            )?;
        }
        Ok(())
    }

    /// Computes this process's part of a colour, exchanges the contributions with the other
    /// processes and adds those of all. False if a process failed: nothing is added then, and
    /// the caller computes the whole colour, which reports the error as one process alone does.
    fn shared<T: Datum>(
        &self,
        group: &dyn Share,
        color: &[u32],
        pattern: (&[usize], &[u32]),
        (r, values): (&Shared, &Shared),
        work: &(impl Fn(&mut [Scratch<T>; 2], usize) -> Result<()> + Sync),
    ) -> Result<bool> {
        let mine = &color[share::part(color.len(), group.rank(), group.size())];
        let packed = (mine.par_iter().with_min_len(16))
            .map_init(<[Scratch<T>; 2]>::default, |s, &i| {
                work(s, i as usize)?;
                let mut out = Vec::new();
                share::pack(&s[0].dofs, &s[0].re, &s[0].ke, &mut out);
                Ok(out)
            })
            .collect::<Result<Vec<Vec<f64>>>>();
        let all = group.exchange(&packed.map_or_else(|_| share::failure(), |p| p.concat()))?;
        let n = self.dofs.n_local;
        let wide = n < self.dofs.n_dofs;
        // by one thread and in the order of the colour: the order of a single process
        let done = share::unpack(&all, |dofs, re, ke| {
            scatter::add(n, dofs, re, ke, pattern, r, values);
            if wide {
                Wide::new(n, dofs, re, ke).add(pattern, r, values);
            }
        });
        Ok(done.is_some())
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
        for t in (ph.scalars.iter()).filter(|t| parts.take(t.time, &t.tags)) {
            let Some(row) = scalar(&self.dofs, t.var) else {
                continue;
            };
            let mut f = [Flux::default()];
            T::weak(&*t.obj, &st.ctx, &b, &mut f);
            let abs = ABS || parts.pick.is_abs();
            let sized = |x: f64| if abs { x.abs() } else { x };
            r[row] += sized(f[0].source.val());
            let Some(j) = j.as_deref_mut() else { continue };
            for w in 0..nv {
                if let Some(k) = scalar(&self.dofs, w).and_then(|c| j.find(row, c)) {
                    j.val[k] += sized(f[0].source.d(4 * w));
                }
            }
        }
    }

    /// Adds the nodal kernels to `r` and, for a type with derivatives, to `j`.
    fn nodal_kernels<T: Datum, const ABS: bool>(
        &self,
        ph: &Physics,
        st: &State,
        parts: Parts,
        r: &mut [f64],
        mut j: Option<&mut Csr>,
    ) {
        let (mut vars, mut aux) = (Vec::<VarQp<T>>::new(), Vec::new());
        let abs = ABS || parts.pick.is_abs();
        let sized = |x: f64| if abs { x.abs() } else { x };
        for t in (ph.nodes.iter()).filter(|t| parts.take(t.time, &t.tags)) {
            for &n in &t.nodes {
                let Some(row) = self.dofs.node_dof(t.var, n) else {
                    continue;
                };
                self.at_node(st, n, &mut vars, &mut aux);
                let place = self.node_place(ph, n, t.moved, (&vars, &aux));
                let v = Datum::nodal(&*t.obj, &st.ctx, &place.qp(&vars, &aux));
                r[row] += sized(v.val());
                let Some(j) = j.as_deref_mut() else { continue };
                for w in 0..self.dofs.vars.len() {
                    let fe = self.dofs.vars[w].fe;
                    if !fe.is_nodal() && !fe.is_scalar() {
                        continue;
                    }
                    if let Some(k) = self.dofs.node_dof(w, n).and_then(|c| j.find(row, c)) {
                        j.val[k] += sized(v.d(4 * w));
                    }
                }
            }
        }
    }

    /// Residual without nodal conditions.
    pub fn residual(&self, ph: &Physics, st: &State, parts: Parts, r: &mut [f64]) -> Result<()> {
        r.fill(0.0);
        self.sweep::<f64, false>(ph, st, parts, r, (&[], &[]), &mut [])?;
        self.face_sweep::<f64, false>(ph, st, parts, r, (&[], &[]), &mut [])?;
        self.mortar_sweep::<f64, false>(ph, st, parts, r, None)?;
        self.scalar_kernels::<f64, false>(ph, st, parts, r, None);
        self.nodal_kernels::<f64, false>(ph, st, parts, r, None);
        self.gap_sources::<false>(ph, st, parts, r)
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

    /// What the kernels alone, and those of scalar variables, give to the rows of the residual
    /// and to the diagonal of the Jacobian. With `rows`, the absolute values of the entries of
    /// each element matrix are summed along the rows instead. `weights` are those of the terms
    /// without a time derivative in the residual and in the matrix.
    pub fn volumes(
        &self,
        ph: &Physics,
        st: &State,
        weights: [f64; 2],
        rows: bool,
    ) -> Result<Volumes> {
        match self.dofs.vars.len() {
            0..=1 => self.volumes_with::<Dual<4>>(ph, st, weights, rows),
            2 => self.volumes_with::<Dual<8>>(ph, st, weights, rows),
            3..=4 => self.volumes_with::<Dual<16>>(ph, st, weights, rows),
            5..=8 => self.volumes_with::<Dual<32>>(ph, st, weights, rows),
            9..=16 => self.volumes_with::<Dual<64>>(ph, st, weights, rows),
            n => Err(Error::not_ported(format!(
                "problems with {n} coupled variables need a derivative capacity above 64"
            ))),
        }
    }

    fn volumes_with<T: Datum>(
        &self,
        ph: &Physics,
        st: &State,
        weights: [f64; 2],
        rows: bool,
    ) -> Result<Volumes> {
        let zero = || vec![0.0; self.dofs.n_dofs];
        let mut out = Volumes {
            r: zero(),
            j: zero(),
        };
        let passes = match weights {
            [1.0, 1.0] => vec![(Parts::ALL, [1.0; 2])],
            w => vec![(Parts::TIME, [1.0; 2]), (Parts::STATIC, w)],
        };
        let mut s = Scratch::<T>::default();
        for e in 0..self.mesh.n_elems() {
            let mut ke: Vec<f64> = Vec::new();
            for (parts, w) in &passes {
                let parts = Parts {
                    volumes: true,
                    ..*parts
                };
                self.element::<T, false>(ph, st, parts, e, &mut s)?;
                (s.dofs.iter().zip(&s.re)).for_each(|(&d, r)| out.r[d as usize] += w[0] * r);
                ke.resize(s.ke.len(), 0.0);
                (ke.iter_mut().zip(&s.ke)).for_each(|(a, b)| *a += w[1] * b);
            }
            let n = s.dofs.len();
            for (i, &d) in s.dofs.iter().enumerate() {
                let row = &ke[i * n..(i + 1) * n];
                out.j[d as usize] += match rows {
                    true => row.iter().map(|v| v.abs()).sum(),
                    false => row[i],
                };
            }
        }
        if !ph.scalars.is_empty() || !ph.nodes.is_empty() {
            let mut a = self.matrix();
            for (parts, w) in passes {
                let mut r = zero();
                a.val.fill(0.0);
                self.scalar_kernels::<T, false>(ph, st, parts, &mut r, Some(&mut a));
                self.nodal_kernels::<T, false>(ph, st, parts, &mut r, Some(&mut a));
                for d in 0..r.len() {
                    out.r[d] += w[0] * r[d];
                    let (col, val) = a.row(d);
                    let own = |(c, v): (&u32, &f64)| match rows {
                        true => v.abs(),
                        false if *c as usize == d => *v,
                        false => 0.0,
                    };
                    out.j[d] += w[1] * col.iter().zip(val).map(own).sum::<f64>();
                }
            }
        }
        Ok(out)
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
        let to = (&ptr[..], &col[..]);
        match self.dofs.vars.len() {
            _ if ph.faces.is_empty() => {}
            0..=1 => self.face_sweep::<Dual<8>, ABS>(ph, st, parts, r, to, val)?,
            2 => self.face_sweep::<Dual<16>, ABS>(ph, st, parts, r, to, val)?,
            3..=4 => self.face_sweep::<Dual<32>, ABS>(ph, st, parts, r, to, val)?,
            5..=8 => self.face_sweep::<Dual<64>, ABS>(ph, st, parts, r, to, val)?,
            n => {
                return Err(Error::not_ported(format!(
                    "face terms with {n} coupled variables need a derivative capacity above 64"
                )));
            }
        }
        match self.dofs.vars.len() {
            _ if ph.mortars.is_empty() => {}
            0..=1 => self.mortar_sweep::<Dual<8>, ABS>(ph, st, parts, r, Some(j))?,
            2 => self.mortar_sweep::<Dual<16>, ABS>(ph, st, parts, r, Some(j))?,
            3..=4 => self.mortar_sweep::<Dual<32>, ABS>(ph, st, parts, r, Some(j))?,
            5..=8 => self.mortar_sweep::<Dual<64>, ABS>(ph, st, parts, r, Some(j))?,
            n => {
                return Err(Error::not_ported(format!(
                    "mortar constraints with {n} coupled variables need a derivative capacity above 64"
                )));
            }
        }
        self.scalar_kernels::<T, ABS>(ph, st, parts, r, Some(j));
        self.nodal_kernels::<T, ABS>(ph, st, parts, r, Some(j));
        self.gap_sources::<ABS>(ph, st, parts, r)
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

    /// Place of a node with the derivatives that it has on the displaced mesh.
    fn node_place<T: Datum>(
        &self,
        ph: &Physics,
        node: u32,
        moved: bool,
        (vars, aux): (&[VarQp<T>], &[VarQp<f64>]),
    ) -> moved::NodePlace<T> {
        let given = self.mesh.nodes[node as usize];
        let mut x = given.map(T::cst);
        for (x, d) in x.iter_mut().zip(&ph.displacements).filter(|_| moved) {
            match *d {
                Coupled::Sol(v) => *x += vars[v].v,
                Coupled::Aux(v) => *x = *x + aux[v].v,
                Coupled::Const(_) => {}
            }
        }
        moved::NodePlace(moved.then_some([x, [T::default(); 3]]), x.map(|x| x.val()))
    }

    /// Replaces the rows of nodal boundary conditions in the residual and the Jacobian. At a
    /// node of several boundaries the one with the largest number wins, as in MOOSE.
    pub fn nodal_bcs(&self, ph: &Physics, st: &State, r: &mut [f64], j: Option<&mut Csr>) {
        self.tagged_nodal_bcs(ph, st, Pick::System, r, j);
    }
    /// The same in another vector or matrix, of the conditions that are in it.
    pub fn tagged_nodal_bcs(
        &self,
        ph: &Physics,
        st: &State,
        pick: Pick,
        r: &mut [f64],
        j: Option<&mut Csr>,
    ) {
        match (&j, self.dofs.vars.len()) {
            (None, _) => self.nodal_with::<f64>(ph, st, pick, r, j),
            (_, 0..=4) => self.nodal_with::<Dual<16>>(ph, st, pick, r, j),
            _ => self.nodal_with::<Dual<64>>(ph, st, pick, r, j),
        }
    }
    fn nodal_with<T: Datum>(
        &self,
        ph: &Physics,
        st: &State,
        pick: Pick,
        r: &mut [f64],
        mut j: Option<&mut Csr>,
    ) {
        let (mut vars, mut aux) = (Vec::<VarQp<T>>::new(), Vec::new());
        for (b, nodes) in &self.mesh.node_sets {
            let acts = |bc: &&NodalTerm| bc.boundaries.contains(b) && pick.takes(&bc.tags);
            for bc in ph.nodal_bcs.iter().filter(acts) {
                for &n in nodes {
                    let Some(row) = self.dofs.node_dof(bc.var, n) else {
                        continue;
                    };
                    self.at_node(st, n, &mut vars, &mut aux);
                    let place = self.node_place(ph, n, bc.moved, (&vars, &aux));
                    let v = Datum::nodal(&*bc.obj, &st.ctx, &place.qp(&vars, &aux));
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
    pub fn preset(&self, ph: &Physics, st: &State, u: &mut [f64]) {
        let ctx = &st.ctx;
        for (b, nodes) in &self.mesh.node_sets {
            for bc in ph.nodal_bcs.iter().filter(|bc| bc.boundaries.contains(b)) {
                for &n in nodes {
                    let value = (bc.obj).preset_value(ctx, &self.node_at(ph, st, n, bc.moved));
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

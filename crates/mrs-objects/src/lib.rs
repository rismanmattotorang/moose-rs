// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Physics objects: kernels, boundary conditions, functions, materials, initial conditions,
//! auxiliary kernels and postprocessors, with the registry that builds them from parameters.
//!
//! Weak forms are written once as `source * test + flux . grad(test)` at a quadrature point,
//! generically over [`Scalar`]. The residual uses `f64`; the Jacobian uses dual numbers seeded
//! on the quadrature-point state, so it is exact for every object (Theorem 2 of the report).
#![forbid(unsafe_code)]

mod adapt;
mod aux;
mod bcs;
mod build;
mod constraints;
mod csv;
mod dampers;
mod divisions;
mod faces;
mod fields;
mod functions;
mod functors;
mod further;
mod gap;
mod ics;
mod ids;
mod kernels;
mod layered;
mod materials;
mod matlib;
pub mod mortar;
mod nodal;
mod points;
mod positions;
mod postprocessors;
mod reporters;
mod scalars;
mod solution;
mod tags;
mod testapp;
mod trace;
mod user;
mod vectors;

pub use adapt::{COARSEN, DO_NOTHING, DONT_MARK, Indicator, Marker, REFINE, middle};
pub use aux::property_aux;
pub use build::{
    Base, Build, Builder, Class, EXEC, Env, Field, Files, GapRequest, Kind, MaterialInfo, Props,
    Smoothing, common_params, prepare, registry,
};
pub use constraints::{Law, Tie};
pub use dampers::{Damper, Rule};
pub use divisions::{Division, Ground};
pub use functions::{Constant, Function, FunctionRef, chain_function, inline_function};
pub use functors::{Defined, Functor, combine};
pub use further::ProjectionOf;
pub use gap::p_search;
pub use ics::{At, Ic};
pub use kernels::{body_force, p_body_force};
pub use materials::derivative_name;
pub use matlib::tensor_entries;
pub use nodal::unbound;
pub use points::{Moving, Points};
pub use postprocessors::{Extreme, General, OnLine, Postprocessor, PpRef, Reduce, Sampler};
pub use reporters::{Reported, ReporterRef};
pub use tags::{TagCopy, TagNames, Tagged};
pub use user::{Held, Place, Places, Spatial, Stop, UserObject, Visit, World};

use mrs_ad::{Dual, Scalar};
use mrs_mesh::Point;

/// Coordinate system: factor applied to the volume element.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum Coord {
    #[default]
    Xyz,
    /// Axisymmetric; the field is the index of the radial coordinate.
    Rz(usize),
    Spherical,
}
impl Coord {
    /// Factor of the volume element at a point.
    pub fn factor(self, x: &Point) -> f64 {
        match self {
            Self::Xyz => 1.0,
            Self::Rz(r) => 2.0 * std::f64::consts::PI * x[r],
            Self::Spherical => 4.0 * std::f64::consts::PI * x[0] * x[0],
        }
    }
    /// The same at a point that depends on the unknowns.
    pub fn factor_of<T: Scalar>(self, x: &[T; 3]) -> T {
        match self {
            Self::Xyz => T::cst(1.0),
            Self::Rz(r) => x[r] * (2.0 * std::f64::consts::PI),
            Self::Spherical => x[0] * x[0] * (4.0 * std::f64::consts::PI),
        }
    }
}

/// Time and postprocessor values visible to every object.
#[derive(Clone, Copy, Debug)]
pub struct Ctx<'a> {
    pub t: f64,
    pub dt: f64,
    pub step: usize,
    /// Steps of the runs from which this one was restarted.
    pub before: usize,
    /// Latest postprocessor values, indexed by [`PpRef::Slot`].
    pub pps: &'a [f64],
    /// Postprocessor values at the end of the previous step, of the one before, and at the start.
    pub pps_old: &'a [f64],
    pub pps_older: &'a [f64],
    pub pps_initial: &'a [f64],
    /// Values of the scalar unknowns and of the scalar auxiliary variables.
    pub scalars: [&'a [f64]; 2],
    /// Values that chained controls pass on.
    pub chain: &'a [f64],
    /// Results of the user objects, by slot; empty for postprocessors.
    pub held: &'a [Held],
    /// Node or centre of the element at which an auxiliary kernel is evaluated.
    pub place: Point,
}
impl Ctx<'_> {
    /// Before the run, when nothing has a value.
    pub fn start() -> Self {
        Self {
            t: 0.0,
            dt: 0.0,
            step: 0,
            before: 0,
            pps: &[],
            pps_old: &[],
            pps_older: &[],
            pps_initial: &[],
            scalars: [&[]; 2],
            chain: &[],
            held: &[],
            place: [0.0; 3],
        }
    }
}

/// A field variable at a point.
#[derive(Clone, Copy, Debug, Default)]
pub struct VarQp<T> {
    pub v: T,
    pub grad: [T; 3],
    /// Time derivative.
    pub dot: T,
}

/// Reference to a field: an unknown, an auxiliary variable, or a constant given in its place.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Coupled {
    Sol(usize),
    Aux(usize),
    Const(f64),
}

/// What lies on the other side of a gap, seen from a point of a boundary.
#[derive(Clone, Copy, Debug, Default)]
pub struct Across {
    /// Negative while the two sides do not touch.
    pub distance: f64,
    /// How far the point lies beside the face opposite to it.
    pub tangential: f64,
    /// Falls from 1 to 0 over the tangential tolerance beside the face.
    pub edge: f64,
    /// Outward normal of the other side, and the closest point there.
    pub normal: Point,
    pub closest: Point,
    pub elem: usize,
    pub side: usize,
    /// The variable there. Derivatives with respect to it are not in the matrix; the solver
    /// adds their effect.
    pub value: f64,
}

/// State at one quadrature point (or node).
#[derive(Debug)]
pub struct Qp<'a, T> {
    pub p: Point,
    /// Outward normal on boundaries, zero elsewhere.
    pub normal: Point,
    pub vars: &'a [VarQp<T>],
    pub aux: &'a [VarQp<f64>],
    pub props: &'a [T],
    /// Time derivatives of the gradients of the unknowns; empty unless an object asked for them.
    pub grad_dots: &'a [[T; 3]],
    /// Properties at the end of the previous step and of the one before, for [`Prop::Past`].
    pub past: [&'a [f64]; 2],
    /// On a side: volume of the element over the area of the side, if an object asked for it.
    pub size: f64,
    /// Results of the searches across gaps, see [`Build::gap`]; empty where none starts.
    pub gaps: &'a [Option<Across>],
    /// The element and its block; at nodes there is neither.
    pub elem: u32,
    pub block: i32,
    /// On the displaced mesh: place and normal with their derivatives.
    pub moved: Option<&'a [[T; 3]; 2]>,
}
impl<'a, T> Qp<'a, T> {
    /// Values at a point that belongs to no element.
    pub fn at_node(p: Point, vars: &'a [VarQp<T>], aux: &'a [VarQp<f64>]) -> Self {
        Self {
            p,
            normal: [0.0; 3],
            vars,
            aux,
            props: &[],
            grad_dots: &[],
            past: [&[]; 2],
            size: 0.0,
            gaps: &[],
            elem: u32::MAX,
            block: i32::MIN,
            moved: None,
        }
    }
}

impl<T: Scalar> Qp<'_, T> {
    /// A function at the point, with its derivatives where the point moves with the solution.
    #[inline]
    pub fn func(&self, c: &Ctx, f: &functions::FunctionRef) -> T {
        self.on_place(f.value(c, &self.p), || f.gradient(c, &self.p))
    }
    /// A function known by its values only: where the point moves, its derivatives are
    /// differences.
    #[inline]
    pub fn func_of(&self, f: impl Fn(&Point) -> f64) -> T {
        self.on_place(f(&self.p), || {
            let largest = self.p.iter().fold(1.0f64, |m, x| m.max(x.abs()));
            std::array::from_fn(|k| {
                let (mut a, mut b) = (self.p, self.p);
                a[k] += 1e-5 * largest;
                b[k] -= 1e-5 * largest;
                (f(&a) - f(&b)) / (a[k] - b[k])
            })
        })
    }
    fn on_place(&self, v: f64, gradient: impl FnOnce() -> Point) -> T {
        let Some([x, _]) = self.moved.filter(|_| T::CAP > 0) else {
            return T::cst(v);
        };
        let g = gradient();
        (0..3).fold(T::cst(v), |s, k| s + (x[k] - self.p[k]) * g[k])
    }
    /// The normal, with its derivatives where the side turns with the solution.
    #[inline]
    pub fn outward(&self) -> [T; 3] {
        self.moved.map_or(self.normal.map(T::cst), |m| m[1])
    }
}

/// The two sides of a point on a face between elements. The normal points from `here` to
/// `there`.
#[derive(Debug)]
pub struct Face<'a, T> {
    pub here: Qp<'a, T>,
    pub there: Qp<'a, T>,
}

impl<T: Scalar> Qp<'_, T> {
    #[inline(always)]
    pub fn across(&self, gap: usize) -> Option<&Across> {
        self.gaps.get(gap)?.as_ref()
    }
    #[inline(always)]
    pub fn val(&self, c: Coupled) -> T {
        match c {
            Coupled::Sol(i) => self.vars[i].v,
            Coupled::Aux(i) => T::cst(self.aux[i].v),
            Coupled::Const(v) => T::cst(v),
        }
    }
    #[inline(always)]
    pub fn grad(&self, c: Coupled) -> [T; 3] {
        match c {
            Coupled::Sol(i) => self.vars[i].grad,
            Coupled::Aux(i) => self.aux[i].grad.map(T::cst),
            Coupled::Const(_) => [T::default(); 3],
        }
    }
    #[inline(always)]
    pub fn dot(&self, c: Coupled) -> T {
        match c {
            Coupled::Sol(i) => self.vars[i].dot,
            Coupled::Aux(i) => T::cst(self.aux[i].dot),
            Coupled::Const(_) => T::default(),
        }
    }
    /// Time derivative of the gradient; the object must have been built with
    /// [`Build::grad_dot`].
    #[inline(always)]
    pub fn grad_dot(&self, c: Coupled) -> [T; 3] {
        match c {
            Coupled::Sol(i) => self.grad_dots[i],
            _ => [T::default(); 3],
        }
    }
    #[inline(always)]
    pub fn prop(&self, p: Prop) -> T {
        match p {
            Prop::At(i) => self.props[i],
            Prop::Past(age, i) => T::cst(self.past[age][i]),
            Prop::Const(v) => T::cst(v),
        }
    }
}

/// Reference to a scalar material property or a constant given in its place.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Prop {
    /// Offset into the property array of a point.
    At(usize),
    /// Value one (0) or two (1) steps ago, and its place among the remembered properties.
    Past(usize, usize),
    Const(f64),
}

/// Weak-form contribution at a point: `source * test + flux . grad(test)`.
#[derive(Clone, Copy, Debug, Default)]
pub struct Flux<T> {
    pub source: T,
    pub flux: [T; 3],
}

impl<T: Scalar> Flux<T> {
    #[inline(always)]
    pub fn source(source: T) -> Self {
        Self {
            source,
            flux: [T::default(); 3],
        }
    }
    #[inline(always)]
    #[allow(clippy::self_named_constructors)]
    pub fn flux(flux: [T; 3]) -> Self {
        Self {
            source: T::default(),
            flux,
        }
    }
    #[inline(always)]
    pub fn add(&mut self, o: Self) {
        self.source += o.source;
        for k in 0..3 {
            self.flux[k] += o.flux[k];
        }
    }
}

/// A kernel or integrated boundary condition, written generically.
pub trait Weak: Send + Sync {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T>;
    /// The term at point `q` of a batch, for objects that depend on the element or side.
    #[inline(always)]
    fn eval_at<T: Scalar>(&self, c: &Ctx, b: &QpBatch<T>, q: usize) -> Flux<T> {
        self.eval(c, &b.at(q))
    }
}

/// Where a batch of quadrature points lies.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Site {
    pub elem: u32,
    /// Meaningful on sides only.
    pub side: u8,
    /// The boundary for which a condition on a side is evaluated.
    pub boundary: i32,
    pub block: i32,
}

/// A term on a face between two elements: its contributions to the rows of the two sides.
pub trait FaceWeak: Send + Sync {
    fn eval<T: Scalar>(&self, c: &Ctx, f: &Face<T>) -> [Flux<T>; 2];
}

/// The state at one point of a segment between two surfaces that face each other.
pub struct Meeting<'a, T> {
    /// In the elements behind the two surfaces.
    pub secondary: Qp<'a, T>,
    pub primary: Qp<'a, T>,
    /// On the secondary surface itself, where Lagrange multipliers live.
    pub lower: Qp<'a, T>,
    /// Interpolated between the nodes of the secondary surface, pointing out of its body.
    pub normal: Point,
    /// Sizes of the elements on the secondary and the primary surface.
    pub sizes: [f64; 2],
}

/// A mortar constraint (`ADMortarConstraint`): its terms in the rows of the variables on the
/// secondary side, the primary side and the secondary surface.
pub trait Mortar: Send + Sync {
    fn eval<T: Scalar>(&self, c: &Ctx, m: &Meeting<T>) -> [Flux<T>; 3];
    /// Number of rows of scalar variables that it fills (`MortarScalarBase`).
    fn rows(&self) -> usize {
        0
    }
    /// What it adds to one of them.
    fn row<T: Scalar>(&self, _: &Ctx, _: &Meeting<T>, _: usize) -> T {
        T::default()
    }
}

/// Points of a segment for [`Meeting`]: the three states, the normals and the sizes.
pub type Meetings<'a, T> = ([&'a QpBatch<T>; 3], &'a [Point], [f64; 2]);

/// A material on faces between elements, whose properties belong to the first side.
pub trait FaceMaterial: Send + Sync {
    fn eval<T: Scalar>(&self, c: &Ctx, f: &Face<T>, out: &mut [T]);
}

/// A material, written generically. `out` holds its properties in declaration order.
pub trait Material: Send + Sync {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>, out: &mut [T]);
    /// `initQpStatefulProperties`: the values from which remembered properties start.
    fn init(&self, c: &Ctx, q: &Qp<f64>, out: &mut [f64]) {
        self.eval(c, q, out);
    }
}

/// A nodal boundary condition: the residual row that replaces the assembled one.
pub trait Nodal: Send + Sync {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> T;
    /// The value to impose before the solve, for conditions with `preset = true`.
    fn preset(&self, _c: &Ctx, _p: &Point) -> Option<f64> {
        None
    }
}

/// An auxiliary kernel.
pub trait Aux: Send + Sync {
    fn value(&self, c: &Ctx, q: &Qp<f64>) -> f64;
    /// The value at point `q` of an element or side, see [`Weak::eval_at`].
    fn value_at(&self, c: &Ctx, b: &QpBatch<f64>, q: usize) -> f64 {
        self.value(c, &b.at(q))
    }
    /// The kernel copies entries of a tagged vector instead of computing values.
    fn copies(&self) -> Option<TagCopy> {
        None
    }
    /// The kernel projects a variable, which at nodes needs the elements around them.
    fn projects(&self) -> Option<ProjectionOf> {
        None
    }
}

/// All quadrature points of an element for one scalar type, stored contiguously.
#[derive(Clone, Debug, Default)]
pub struct QpBatch<T> {
    pub n_vars: usize,
    pub n_aux: usize,
    pub n_props: usize,
    pub p: Vec<Point>,
    pub normals: Vec<Point>,
    pub vars: Vec<VarQp<T>>,
    pub aux: Vec<VarQp<f64>>,
    pub props: Vec<T>,
    pub grad_dots: Vec<[T; 3]>,
    pub n_past: usize,
    pub past: [Vec<f64>; 2],
    pub size: f64,
    pub site: Site,
    /// See [`Qp::moved`]; empty on the mesh as given.
    pub moved: Vec<[[T; 3]; 2]>,
    /// Results of the searches across gaps, point by point; empty away from gaps.
    pub gaps: Vec<Option<Across>>,
}

/// Points of the two sides of a face; the second list gives the position there of each point here.
pub type Sides<'a, T> = ([&'a QpBatch<T>; 2], &'a [usize]);

impl<T: Scalar> QpBatch<T> {
    /// Sets the size and clears all values.
    pub fn resize(&mut self, nq: usize, n_vars: usize, n_aux: usize, n_props: usize) {
        (self.n_vars, self.n_aux, self.n_props) = (n_vars, n_aux, n_props);
        self.moved.clear();
        fn reset<T: Clone + Default>(v: &mut Vec<T>, n: usize) {
            v.clear();
            v.resize(n, T::default());
        }
        reset(&mut self.p, nq);
        reset(&mut self.normals, nq);
        reset(&mut self.vars, nq * n_vars);
        reset(&mut self.aux, nq * n_aux);
        reset(&mut self.props, nq * n_props);
    }
    pub fn len(&self) -> usize {
        self.p.len()
    }
    pub fn is_empty(&self) -> bool {
        self.p.is_empty()
    }
    #[inline(always)]
    pub fn at(&self, q: usize) -> Qp<'_, T> {
        Qp {
            p: self.p[q],
            normal: self.normals[q],
            vars: &self.vars[q * self.n_vars..(q + 1) * self.n_vars],
            aux: &self.aux[q * self.n_aux..(q + 1) * self.n_aux],
            props: &self.props[q * self.n_props..(q + 1) * self.n_props],
            grad_dots: if self.grad_dots.is_empty() {
                &[]
            } else {
                &self.grad_dots[q * self.n_vars..(q + 1) * self.n_vars]
            },
            past: [0, 1].map(|k| &self.past[k][q * self.n_past..(q + 1) * self.n_past]),
            size: self.size,
            elem: self.site.elem,
            block: self.site.block,
            moved: self.moved.get(q),
            gaps: {
                let n = self.gaps.len() / self.p.len().max(1);
                &self.gaps[q * n..(q + 1) * n]
            },
        }
    }
}

macro_rules! object_safe {
    ($($m:ident: $t:ty),*) => {
        /// Object-safe face of [`Weak`]: one virtual call per element, static inner loops.
        pub trait WeakObj: Send + Sync {
            $(fn $m(&self, c: &Ctx, b: &QpBatch<$t>, out: &mut [Flux<$t>]);)*
        }
        impl<K: Weak> WeakObj for K {
            $(fn $m(&self, c: &Ctx, b: &QpBatch<$t>, out: &mut [Flux<$t>]) {
                for (q, o) in out.iter_mut().enumerate() {
                    o.add(self.eval_at(c, b, q));
                }
            })*
        }
        /// Object-safe face of [`FaceWeak`].
        pub trait FaceObj: Send + Sync {
            $(fn $m(&self, c: &Ctx, s: Sides<$t>, out: &mut [[Flux<$t>; 2]]);)*
        }
        impl<K: FaceWeak> FaceObj for K {
            $(fn $m(&self, c: &Ctx, ([a, b], order): Sides<$t>, out: &mut [[Flux<$t>; 2]]) {
                for (q, o) in out.iter_mut().enumerate() {
                    let f = Face { here: a.at(q), there: b.at(order[q]) };
                    *o = self.eval(c, &f);
                }
            })*
        }
        /// Object-safe face of [`Mortar`].
        pub trait MortarObj: Send + Sync {
            $(fn $m(&self, c: &Ctx, s: Meetings<$t>, out: &mut Vec<[Flux<$t>; 3]>, rows: &mut Vec<$t>);)*
        }
        impl<K: Mortar> MortarObj for K {
            $(fn $m(&self, c: &Ctx, ([a, b, l], normals, sizes): Meetings<$t>, out: &mut Vec<[Flux<$t>; 3]>, rows: &mut Vec<$t>) {
                out.clear();
                rows.clear();
                for (q, &normal) in normals.iter().enumerate() {
                    let (secondary, primary, lower) = (a.at(q), b.at(q), l.at(q));
                    let m = Meeting { secondary, primary, lower, normal, sizes };
                    out.push(self.eval(c, &m));
                    rows.extend((0..self.rows()).map(|h| self.row(c, &m, h)));
                }
            })*
        }
        /// Object-safe face of [`FaceMaterial`]; the values are appended to `out`.
        pub trait FaceMaterialObj: Send + Sync {
            $(fn $m(&self, c: &Ctx, s: Sides<$t>, n: usize, out: &mut Vec<$t>);)*
        }
        impl<M: FaceMaterial> FaceMaterialObj for M {
            $(fn $m(&self, c: &Ctx, ([a, b], order): Sides<$t>, n: usize, out: &mut Vec<$t>) {
                let mut v = vec![<$t>::default(); n];
                for (q, &p) in order.iter().enumerate() {
                    self.eval(c, &Face { here: a.at(q), there: b.at(p) }, &mut v);
                    out.extend_from_slice(&v);
                }
            })*
        }
        /// Object-safe face of [`Material`].
        pub trait MaterialObj: Send + Sync {
            $(fn $m(&self, c: &Ctx, b: &mut QpBatch<$t>, offsets: &[usize]);)*
            fn start(&self, c: &Ctx, b: &mut QpBatch<f64>, offsets: &[usize]);
        }
        impl<M: Material> MaterialObj for M {
            $(fn $m(&self, c: &Ctx, b: &mut QpBatch<$t>, offsets: &[usize]) {
                let mut out = vec![<$t>::default(); offsets.len()];
                for q in 0..b.len() {
                    self.eval(c, &b.at(q), &mut out);
                    for (&o, &v) in offsets.iter().zip(&out) {
                        b.props[q * b.n_props + o] = v;
                    }
                }
            })*
            fn start(&self, c: &Ctx, b: &mut QpBatch<f64>, offsets: &[usize]) {
                let mut out = vec![0.0; offsets.len()];
                for q in 0..b.len() {
                    self.init(c, &b.at(q), &mut out);
                    for (&o, &v) in offsets.iter().zip(&out) {
                        b.props[q * b.n_props + o] = v;
                    }
                }
            }
        }
        /// Object-safe face of [`Nodal`].
        pub trait NodalObj: Send + Sync {
            $(fn $m(&self, c: &Ctx, q: &Qp<$t>) -> $t;)*
            fn preset_value(&self, c: &Ctx, p: &Point) -> Option<f64>;
        }
        impl<N: Nodal> NodalObj for N {
            $(fn $m(&self, c: &Ctx, q: &Qp<$t>) -> $t {
                self.eval(c, q)
            })*
            fn preset_value(&self, c: &Ctx, p: &Point) -> Option<f64> {
                self.preset(c, p)
            }
        }
        /// Scalar types the objects are instantiated for.
        pub trait Datum: Scalar + 'static {
            fn weak(k: &dyn WeakObj, c: &Ctx, b: &QpBatch<Self>, out: &mut [Flux<Self>]);
            fn face(k: &dyn FaceObj, c: &Ctx, s: Sides<Self>, out: &mut [[Flux<Self>; 2]]);
            fn mortar(k: &dyn MortarObj, c: &Ctx, s: Meetings<Self>, out: &mut Vec<[Flux<Self>; 3]>, rows: &mut Vec<Self>);
            fn face_material(m: &dyn FaceMaterialObj, c: &Ctx, s: Sides<Self>, n: usize, out: &mut Vec<Self>);
            fn material(m: &dyn MaterialObj, c: &Ctx, b: &mut QpBatch<Self>, offsets: &[usize]);
            fn nodal(n: &dyn NodalObj, c: &Ctx, q: &Qp<Self>) -> Self;
        }
        $(impl Datum for $t {
            fn weak(k: &dyn WeakObj, c: &Ctx, b: &QpBatch<Self>, out: &mut [Flux<Self>]) {
                k.$m(c, b, out)
            }
            fn face(k: &dyn FaceObj, c: &Ctx, s: Sides<Self>, out: &mut [[Flux<Self>; 2]]) {
                k.$m(c, s, out)
            }
            fn mortar(k: &dyn MortarObj, c: &Ctx, s: Meetings<Self>, out: &mut Vec<[Flux<Self>; 3]>, rows: &mut Vec<Self>) {
                k.$m(c, s, out, rows)
            }
            fn face_material(m: &dyn FaceMaterialObj, c: &Ctx, s: Sides<Self>, n: usize, out: &mut Vec<Self>) {
                m.$m(c, s, n, out)
            }
            fn material(m: &dyn MaterialObj, c: &Ctx, b: &mut QpBatch<Self>, offsets: &[usize]) {
                m.$m(c, b, offsets)
            }
            fn nodal(n: &dyn NodalObj, c: &Ctx, q: &Qp<Self>) -> Self {
                n.$m(c, q)
            }
        })*
    };
}
object_safe!(real: f64, d4: Dual<4>, d8: Dual<8>, d16: Dual<16>, d32: Dual<32>, d64: Dual<64>);

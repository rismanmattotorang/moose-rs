// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Initial conditions, ported from `framework/src/ics`.

use crate::build::{Base, Build, Builder, Class};
use crate::functions::FunctionRef;
use crate::{Ctx, PpRef};
use mrs_core::{Random, Result};
use mrs_mesh::Point;
use mrs_params::{InputParameters, Ty};

/// Initial value of a variable at a point.
pub trait Ic: Send + Sync {
    fn value(&self, c: &Ctx, p: &Point) -> f64;
    /// The same at a node, or inside or on an element.
    fn value_at(&self, c: &Ctx, p: &Point, _: At) -> f64 {
        self.value(c, p)
    }
    /// Whether it divides by the postprocessors it reads.
    fn divides(&self) -> bool {
        false
    }
}
/// The node or the element for which an initial value is asked.
#[derive(Clone, Copy, Debug)]
pub enum At {
    Node(u32),
    Elem(u32),
}
type R = Result<Box<dyn Ic>>;

/// `ConstantIC` and `FunctionIC`.
struct FunctionIc(FunctionRef, f64);
impl Ic for FunctionIc {
    fn value(&self, c: &Ctx, p: &Point) -> f64 {
        self.1 * self.0.value(c, p)
    }
}
fn p_constant() -> InputParameters {
    InputParameters::new().req("value", Ty::Real, "The value to be set in IC")
}
fn constant(b: &mut Build) -> R {
    Ok(Box::new(FunctionIc(b.function("value")?, 1.0)))
}
fn p_function() -> InputParameters {
    InputParameters::new()
        .req("function", Ty::Str, "The initial condition function.")
        .def(
            "scaling_factor",
            Ty::Real,
            1,
            "Scaling factor to apply on the function",
        )
}
fn function(b: &mut Build) -> R {
    Ok(Box::new(FunctionIc(
        b.function("function")?,
        b.p.real("scaling_factor")?,
    )))
}

/// `IntegralPreservingFunctionIC`: a function scaled to a given integral.
struct Normalized(FunctionRef, f64, PpRef);
impl Ic for Normalized {
    fn value(&self, c: &Ctx, p: &Point) -> f64 {
        self.1 * self.0.value(c, p) / self.2.get(c)
    }
    fn divides(&self) -> bool {
        true
    }
}
fn p_normalized() -> InputParameters {
    p_function()
        .req(
            "integral",
            Ty::Str,
            "Postprocessor providing the integral of the function, for normalization",
        )
        .req(
            "magnitude",
            Ty::Real,
            "Desired magnitude of the initial condition upon integration",
        )
}
fn normalized(b: &mut Build) -> R {
    Ok(Box::new(Normalized(
        b.function("function")?,
        b.p.real("magnitude")?,
        b.pp("integral")?,
    )))
}

/// `BoundingBoxIC`.
struct BoxIc {
    lo: Point,
    hi: Point,
    inside: f64,
    outside: f64,
    width: f64,
}
impl Ic for BoxIc {
    fn value(&self, _: &Ctx, p: &Point) -> f64 {
        if self.width == 0.0 {
            let out = (0..3).any(|k| p[k] < self.lo[k] || p[k] > self.hi[k]);
            return if out { self.outside } else { self.inside };
        }
        let f: f64 = (0..3)
            .filter(|&k| self.lo[k] != self.hi[k])
            .map(|k| {
                let s = |e: f64| (2.0 * (p[k] - e) / self.width).tanh();
                0.5 * (s(self.lo[k]) - s(self.hi[k]))
            })
            .product();
        self.outside + (self.inside - self.outside) * f
    }
}
fn p_box() -> InputParameters {
    InputParameters::new()
        .req(
            "x1",
            Ty::Real,
            "The x coordinate of the lower left-hand corner of the box",
        )
        .req(
            "y1",
            Ty::Real,
            "The y coordinate of the lower left-hand corner of the box",
        )
        .def(
            "z1",
            Ty::Real,
            0.0,
            "The z coordinate of the lower left-hand corner of the box",
        )
        .req(
            "x2",
            Ty::Real,
            "The x coordinate of the upper right-hand corner of the box",
        )
        .req(
            "y2",
            Ty::Real,
            "The y coordinate of the upper right-hand corner of the box",
        )
        .def(
            "z2",
            Ty::Real,
            0.0,
            "The z coordinate of the upper right-hand corner of the box",
        )
        .def(
            "inside",
            Ty::Real,
            0.0,
            "The value of the variable inside the box",
        )
        .def(
            "outside",
            Ty::Real,
            0.0,
            "The value of the variable outside the box",
        )
        .def(
            "int_width",
            Ty::Real,
            0.0,
            "The width of the diffuse interface. Set to 0 for sharp interface.",
        )
}
fn bounding_box(b: &mut Build) -> R {
    let r = |n| b.p.real(n);
    let width = r("int_width")?;
    if width < 0.0 {
        return Err(b.p.err("int_width", "'int_width' should be non-negative"));
    }
    Ok(Box::new(BoxIc {
        lo: [r("x1")?, r("y1")?, r("z1")?],
        hi: [r("x2")?, r("y2")?, r("z2")?],
        inside: r("inside")?,
        outside: r("outside")?,
        width,
    }))
}

/// `RandomIC`: numbers between two limits, one for each node and one for each element.
struct RandomIc {
    nodes: Vec<f64>,
    elems: Vec<f64>,
}
impl Ic for RandomIc {
    fn value(&self, _: &Ctx, _: &Point) -> f64 {
        f64::NAN
    }
    fn value_at(&self, _: &Ctx, _: &Point, at: At) -> f64 {
        match at {
            At::Node(n) => self.nodes[n as usize],
            At::Elem(e) => self.elems[e as usize],
        }
    }
}
fn p_random() -> InputParameters {
    InputParameters::new()
        .def(
            "seed",
            Ty::Uint,
            0,
            "Seed value for the random number generator",
        )
        .def(
            "legacy_generator",
            Ty::Bool,
            false,
            "Determines whether or not the legacy generator (deprecated) should be used.",
        )
        .only(&[("legacy_generator", "false")])
        .def(
            "min",
            Ty::Real,
            0.0,
            "Lower bound of uniformly distributed randomly generated values",
        )
        .def(
            "max",
            Ty::Real,
            1.0,
            "Upper bound of uniformly distributed randomly generated values",
        )
        .unported(&["distribution"])
}
fn random(b: &mut Build) -> R {
    let (min, max) = (b.p.real("min")?, b.p.real("max")?);
    if min >= max {
        return Err(b.p.err("min", "Min >= Max for RandomIC!"));
    }
    let v = b.variable()?;
    if b.scalar_field(&b.p.str("variable")?) == Some(true) {
        return Err(b.p.obj_err("We can't generate parallel consistent random numbers for this kind of variable yet. Please contact the MOOSE team for assistance"));
    }
    let Some(mesh) = b.env.mesh.clone() else {
        return Err(b.p.obj_err("there is no mesh"));
    };
    let mut first = Random::new(b.p.uint("seed")? as u32);
    let (elems, nodes) = (first.bits(), first.bits());
    // every node and every element has a generator of its own, seeded in the order of numbers
    let numbers = |seed: u32, n: usize| -> Vec<f64> {
        let mut seeds = Random::new(seed);
        let one = |_| Random::new(seeds.bits()).real() * (max - min) + min;
        (0..n).map(one).collect()
    };
    let nodes = match b.is_nodal(v) {
        true => numbers(nodes, mesh.n_nodes()),
        false => Vec::new(),
    };
    Ok(Box::new(RandomIc {
        nodes: (mesh.renumbered_nodes().iter().take(nodes.len()))
            .map(|&n| nodes[n as usize])
            .collect(),
        elems: numbers(elems, mesh.n_elems()),
    }))
}

const fn i(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> R) -> Class {
    Class::new(name, Base::Ic, p, Builder::Ic(b))
}
pub(crate) const CLASSES: &[Class] = &[
    i("ConstantIC", p_constant, constant),
    i("FunctionIC", p_function, function),
    i("IntegralPreservingFunctionIC", p_normalized, normalized),
    i("BoundingBoxIC", p_box, bounding_box),
    i("RandomIC", p_random, random),
];

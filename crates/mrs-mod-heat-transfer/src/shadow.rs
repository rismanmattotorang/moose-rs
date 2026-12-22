// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Surfaces that shade each other from a parallel flux: `SelfShadowSideUserObject`,
//! `DirectionalFluxBC` and `ExposedSideAverageValue`.

use crate::none;
use mrs_ad::Scalar;
use mrs_core::Result;
use mrs_mesh::Point;
use mrs_objects::{
    Base, Build, Builder, Class, Coupled, Ctx, Flux, FunctionRef, Held, Postprocessor, PpRef, Qp,
    QpBatch, Reduce, Sampler, Site, UserObject, Weak, WeakObj, World,
};
use mrs_params::{InputParameters, Ty};
use std::sync::{Arc, OnceLock};

/// Number that stands for a side in the column `sides`.
fn code(elem: usize, side: usize) -> f64 {
    (elem * 8 + side) as f64
}

/// Holds, for each side, a number whose bit `q` says whether quadrature point `q` is lit.
struct Shadow {
    ids: Vec<i32>,
    direction: Vec<PpRef>,
}

/// Rotation that takes the direction to the x axis in the plane, or to the z axis in space
/// (`RotationMatrix.h`).
fn rotation(dim: usize, mut v: Point) -> [Point; 3] {
    if dim == 2 {
        let (s, c) = v[1].atan2(v[0]).sin_cos();
        return [[c, s, 0.0], [-s, c, 0.0], [0.0, 0.0, 1.0]];
    }
    let unit = |v: Point| {
        let r = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        v.map(|x| x / r)
    };
    v = unit(v);
    let w = v.map(f64::abs);
    let k = if (w[2] >= w[1] && w[1] >= w[0]) || (w[1] >= w[2] && w[2] >= w[0]) {
        0
    } else if (w[2] >= w[0] && w[0] >= w[1]) || (w[0] >= w[2] && w[2] >= w[1]) {
        1
    } else {
        2
    };
    let b: Point = std::array::from_fn(|i| f64::from(u8::from(i == k)) - v[k] * v[i]);
    let b = unit(b);
    let a = [
        b[1] * v[2] - b[2] * v[1],
        b[2] * v[0] - b[0] * v[2],
        b[0] * v[1] - b[1] * v[0],
    ];
    [a, b, v]
}

/// Pieces of a side by its number of nodes: lines in the plane, triangles in space.
fn pieces(dim: usize, nodes: usize) -> &'static [&'static [usize]] {
    match (dim, nodes) {
        (2, 2) => &[&[0, 1]],
        (2, _) => &[&[0, 2], &[2, 1]],
        (_, 3) => &[&[0, 1, 2]],
        (_, 6) => &[&[0, 3, 5], &[3, 1, 4], &[4, 2, 5], &[3, 4, 5]],
        (_, 4) => &[&[0, 1, 2], &[2, 3, 0]],
        (_, 8) => &[
            &[0, 4, 7],
            &[4, 1, 5],
            &[5, 2, 6],
            &[6, 3, 7],
            &[6, 7, 4],
            &[4, 5, 6],
        ],
        _ => &[
            &[0, 4, 7],
            &[4, 1, 5],
            &[5, 2, 6],
            &[6, 3, 7],
            &[8, 6, 7],
            &[8, 5, 6],
            &[8, 4, 5],
            &[8, 7, 4],
        ],
    }
}

/// Whether a line shades a point, with the flux along x.
fn line_shades(x: &Point, l: &[Point]) -> bool {
    let (a, b) = if l[0][1] <= l[1][1] {
        (l[0], l[1])
    } else {
        (l[1], l[0])
    };
    if x[1] < a[1] || x[1] > b[1] {
        return false;
    }
    // a line along the flux shades all points of its height, as upstream
    b[1] - a[1] < 1e-6 || x[0] > (b[0] - a[0]) * (x[1] - a[1]) / (b[1] - a[1]) + a[0]
}

/// Whether a triangle shades a point, with the flux along z.
fn triangle_shades(x: &Point, t: &[Point]) -> bool {
    let [p, q, r] = [t[0], t[1], t[2]];
    let terms = [(q[1] - r[1]) * (p[0] - r[0]), (r[0] - q[0]) * (p[1] - r[1])];
    let d = terms[0] + terms[1];
    if d.abs() <= 1e-6 * (terms[0].abs() + terms[1].abs()) {
        return false;
    }
    let a = ((q[1] - r[1]) * (x[0] - r[0]) + (r[0] - q[0]) * (x[1] - r[1])) / d;
    let b = ((r[1] - p[1]) * (x[0] - r[0]) + (p[0] - r[0]) * (x[1] - r[1])) / d;
    let c = 1.0 - a - b;
    let inside = [a, b, c].iter().all(|v| (-1e-6..=1.0 + 1e-6).contains(v));
    inside && x[2] > a * p[2] + b * q[2] + c * r[2] + 1e-12
}

impl UserObject for Shadow {
    fn run(&self, w: &dyn World, held: &mut Held) -> Result<()> {
        let (c, mesh) = (w.ctx(), w.mesh());
        let mut to = [0.0; 3];
        for (t, p) in to.iter_mut().zip(&self.direction) {
            *t = p.get(&c);
        }
        let dim = mesh.dim;
        let m = rotation(dim, to);
        let turn = |x: &Point| m.map(|r| (0..3).map(|k| r[k] * x[k]).sum::<f64>());
        let mut shades: Vec<(f64, Vec<Point>)> = Vec::new();
        let mut points: Vec<(f64, Vec<Point>)> = Vec::new();
        for &id in &self.ids {
            for &(e, s) in mesh.side_sets.get(&id).into_iter().flatten() {
                let at = code(e as usize, s.into());
                let nodes = mesh.side_nodes(e as usize, s.into());
                let x: Vec<Point> = nodes
                    .iter()
                    .map(|&n| turn(&mesh.nodes[n as usize]))
                    .collect();
                for piece in pieces(dim, x.len()) {
                    shades.push((at, piece.iter().map(|&i| x[i]).collect()));
                }
            }
            w.sides_of(id, &mut |p, q, _| {
                if p.qp == 0 {
                    points.push((code(p.elem, p.side.unwrap_or(0)), Vec::new()));
                }
                if let Some(last) = points.last_mut() {
                    last.1.push(turn(&q.p));
                }
            })?;
        }
        let shaded = if dim == 2 {
            line_shades
        } else {
            triangle_shades
        };
        let lit = |at: f64, x: &Point| !shades.iter().any(|(s, l)| *s != at && shaded(x, l));
        points.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mask = |(at, x): &(f64, Vec<Point>)| {
            let bits = x.iter().enumerate().filter(|(_, x)| lit(*at, x));
            f64::from(bits.fold(0u32, |m, (q, _)| m | 1u32.wrapping_shl(q as u32)))
        };
        let masks = points.iter().map(mask).collect();
        held.set(vec![
            ("sides", points.iter().map(|p| p.0).collect()),
            ("lit", masks),
        ]);
        Ok(())
    }
}
fn p_shadow() -> InputParameters {
    none()
        .req("illumination_flux", Ty::Strs, "Radiation direction vector. Each component of the vector can be a constant number or a postprocessor name (the latter enables time varying radiation directions - spatial variation is not supported)")
        .range("illumination_flux", "illumination_flux_size>0 && illumination_flux_size<=3")
}
fn shadow(b: &mut Build) -> Result<Postprocessor> {
    const F: &str = "illumination_flux";
    if ![2, 3].contains(&b.env.dim) {
        let text = "SelfShadowSideUserObject works only for 2 and 3 dimensional problems.";
        return Err(b.p.obj_err(text));
    }
    let names = b.p.strs(F);
    let direction = names
        .iter()
        .map(|n| b.pp_named(F, n))
        .collect::<Result<_>>()?;
    let mesh = b.env.mesh.as_ref();
    let id = |n: &String| {
        mesh.and_then(|m| m.boundary_id(n)).ok_or_else(|| {
            let text = format_args!("The boundary '{n}' does not exist in the mesh");
            b.p.err("boundary", text)
        })
    };
    Ok(Postprocessor::User(Box::new(Shadow {
        ids: b.p.strs("boundary").iter().map(id).collect::<Result<_>>()?,
        direction,
    })))
}

/// The points of a side that a [`Shadow`] leaves lit; all of them without one.
struct Lit {
    slot: Option<usize>,
    failure: Arc<OnceLock<String>>,
}
impl Lit {
    fn new(b: &mut Build) -> Result<Self> {
        const UO: &str = "self_shadow_uo";
        let slot = match b.p.is_set(UO) {
            true => {
                let name = b.p.str(UO)?;
                let slot = b.user_slot(&name).ok_or_else(|| {
                    let text = format_args!("Unable to find user object with name '{name}'");
                    b.p.err(UO, text)
                })?;
                Some(slot.0)
            }
            false => None,
        };
        Ok(Self {
            slot,
            failure: b.env.failure.clone(),
        })
    }
    fn at(&self, c: &Ctx, site: Site, q: usize) -> bool {
        let Some(slot) = self.slot else { return true };
        let at = code(site.elem as usize, site.side.into());
        let mask = c.held.get(slot).and_then(|h| {
            let i = h.column("sides")?.binary_search_by(|s| s.total_cmp(&at));
            h.column("lit")?.get(i.ok()?).copied()
        });
        let mask = mask.unwrap_or_else(|| {
            let text = "Illumination status was not calculated for current side.";
            self.failure.get_or_init(|| text.into());
            0.0
        });
        mask as u32 & 1u32.wrapping_shl(q as u32) != 0
    }
}

/// `DirectionalFluxBC`: -(test, f max(-d . n, 0)) at the lit points.
struct Directional {
    direction: Point,
    f: FunctionRef,
    lit: Lit,
}
impl Weak for Directional {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>) -> Flux<T> {
        let n = q.outward();
        let along = n[0] * self.direction[0] + n[1] * self.direction[1] + n[2] * self.direction[2];
        if along.val() >= 0.0 {
            return Flux::default();
        }
        Flux::source(q.func(c, &self.f) * along)
    }
    fn eval_at<T: Scalar>(&self, c: &Ctx, b: &QpBatch<T>, q: usize) -> Flux<T> {
        match self.lit.at(c, b.site, q) {
            true => self.eval(c, &b.at(q)),
            false => Flux::source(T::cst(0.0)),
        }
    }
}
fn p_directional() -> InputParameters {
    none()
        .def("function", Ty::Str, 1, "The function.")
        .req(
            "illumination_flux",
            Ty::Point,
            "Radiation direction and magnitude vector",
        )
        .opt(
            "self_shadow_uo",
            Ty::Str,
            "SelfShadowSideUserObject that calculates the illumination state of a side set",
        )
}
fn directional(b: &mut Build) -> Result<Box<dyn WeakObj>> {
    Ok(Box::new(Directional {
        direction: b.p.point("illumination_flux")?,
        f: b.function("function")?,
        lit: Lit::new(b)?,
    }))
}

/// `ExposedSideAverageValue`: mean over the lit points.
struct Exposed(Coupled, Lit);
impl Sampler for Exposed {
    fn at(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        q.val(self.0)
    }
    fn counts(&self, c: &Ctx, site: Site, q: usize) -> bool {
        self.1.at(c, site, q)
    }
}
fn p_exposed() -> InputParameters {
    none()
        .req("variable", Ty::Str, "The name of the variable that this object operates on")
        .req("self_shadow_uo", Ty::Str, "SelfShadowSideUserObject that calculates the illumination state of element sides in a side set")
}
fn exposed(b: &mut Build) -> Result<Postprocessor> {
    let of = Exposed(b.coupled("variable")?, Lit::new(b)?);
    Ok(Postprocessor::Side(Box::new(of), Reduce::Average))
}

pub(crate) const CLASSES: &[Class] = &[
    Class::new(
        "SelfShadowSideUserObject",
        Base::UserObject,
        p_shadow,
        Builder::Postprocessor(shadow),
    ),
    Class::new(
        "DirectionalFluxBC",
        Base::IntegratedBc,
        p_directional,
        Builder::Weak(directional),
    ),
    Class::new(
        "ExposedSideAverageValue",
        Base::Postprocessor,
        p_exposed,
        Builder::Postprocessor(exposed),
    ),
];

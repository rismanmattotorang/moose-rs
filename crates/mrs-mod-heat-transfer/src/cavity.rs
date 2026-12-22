// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Radiation between the grey and diffuse surfaces of a cavity (`GrayLambertSurfaceRadiationBase`,
//! `ViewFactorBase` and what reads them).
//!
//! The user objects hold one row for each surface; the column `ids` has the boundary numbers.
//! View factors by ray tracing are not ported.

use crate::none;
use mrs_ad::Scalar;
use mrs_core::{Error, Result};
use mrs_fe::{QpGeom, Table};
use mrs_mesh::{Mesh, Point};
use mrs_objects::{
    Aux, Base, Build, Builder, Class, Coord, Coupled, Ctx, Flux, FunctionRef, General, Held,
    Postprocessor, Qp, QpBatch, Stop, UserObject, Weak, WeakObj, World,
};
use mrs_params::{InputParameters, Ty};
use std::fmt::Write;
use std::sync::{Arc, OnceLock};

type Pp = Result<Postprocessor>;

fn user(f: impl Fn(&dyn World, &mut Held) -> Result<()> + Send + Sync + 'static) -> Pp {
    Ok(Postprocessor::User(Box::new(f)))
}

/// Names and numbers of the surfaces, in the order of the input.
fn surfaces(b: &Build, param: &str) -> Result<(Vec<String>, Vec<i32>)> {
    let names = b.p.strs(param);
    let ids = names.iter().map(|n| surface(b, param, n));
    Ok((names.clone(), ids.collect::<Result<_>>()?))
}
fn surface(b: &Build, param: &str, name: &str) -> Result<i32> {
    let mesh = b.env.mesh.as_ref();
    mesh.and_then(|m| m.boundary_id(name)).ok_or_else(|| {
        let text = format_args!("The boundary '{name}' does not exist in the mesh");
        b.p.err(param, text)
    })
}

/// A square table: rows end with semicolons.
fn square(p: &InputParameters, n: usize) -> Result<Vec<f64>> {
    const F: &str = "view_factors";
    let row = |r: &str| -> Result<Vec<f64>> {
        let word = |w: &str| {
            w.parse()
                .map_err(|_| p.err(F, format_args!("'{w}' is not a number")))
        };
        r.split_whitespace().map(word).collect()
    };
    let text = p.str(F)?;
    let rows = text.split(';').map(row).collect::<Result<Vec<_>>>()?;
    if rows.len() != n {
        let text = "Leading dimension of view_factors must be equal to number of side sets.";
        return Err(p.err(F, text));
    }
    if let Some((i, r)) = rows.iter().enumerate().find(|(_, r)| r.len() != n) {
        let m = r.len();
        let text =
            format_args!("view_factors must be provided as square array. Row {i} has {m} entries.");
        return Err(p.err(F, text));
    }
    Ok(rows.concat())
}

/// Solves a dense system by elimination with row exchanges.
fn solve(mut a: Vec<f64>, mut b: Vec<f64>) -> Result<Vec<f64>> {
    let n = b.len();
    for k in 0..n {
        let size = |i: &usize| a[i * n + k].abs();
        let p = (k..n).max_by(|i, j| size(i).total_cmp(&size(j)));
        let p = p.unwrap_or(k);
        if a[p * n + k] == 0.0 || !a[p * n + k].is_finite() {
            return Err(Error::solve(
                "the system of the radiative exchange is singular",
            ));
        }
        for j in 0..n {
            a.swap(k * n + j, p * n + j);
        }
        b.swap(k, p);
        for i in k + 1..n {
            let f = a[i * n + k] / a[k * n + k];
            for j in k..n {
                a[i * n + j] -= f * a[k * n + j];
            }
            b[i] -= f * b[k];
        }
    }
    for k in (0..n).rev() {
        let s: f64 = (k + 1..n).map(|j| a[k * n + j] * b[j]).sum();
        b[k] = (b[k] - s) / a[k * n + k];
    }
    Ok(b)
}

/// What a user object of this file holds for a surface.
fn held(c: &Ctx, slot: usize, boundary: i32, column: &str) -> std::result::Result<f64, String> {
    let Some(ids) = c.held.get(slot).and_then(|h| h.column("ids")) else {
        // it has not run yet
        return Ok(0.0);
    };
    let i = ids.iter().position(|&i| i == f64::from(boundary));
    let i = i.ok_or_else(|| format!("Sideset ID {boundary} not found in map."))?;
    let of = c.held[slot].column(column);
    Ok(of.map_or(0.0, |v| v[i]))
}

/// Factor from one surface to another.
fn factor(c: &Ctx, slot: usize, from: i32, to: i32) -> std::result::Result<f64, String> {
    let Some(ids) = c.held.get(slot).and_then(|h| h.column("ids")) else {
        return Ok(0.0);
    };
    let at = |id: i32| {
        let i = ids.iter().position(|&i| i == f64::from(id));
        i.ok_or_else(|| format!("Boundary id {id} not listed in boundary parameter."))
    };
    let k = at(from)? * ids.len() + at(to)?;
    Ok(c.held[slot].column("factors").map_or(0.0, |v| v[k]))
}

/// Slot of the user object that the parameter names.
fn slot(b: &mut Build, param: &str) -> Result<usize> {
    let name = b.p.str(param)?;
    b.user_slot(&name).map(|s| s.0).ok_or_else(|| {
        let text = format_args!("Unable to find user object with name '{name}'");
        b.p.err(param, text)
    })
}

/// How the factors are found.
enum Method {
    /// Products of the cosines over the distance, at all pairs of quadrature points.
    Planar {
        dim: usize,
        coord: Coord,
    },
    Given(Vec<f64>),
}

/// `ViewFactorBase`.
struct Factors {
    names: Vec<String>,
    ids: Vec<i32>,
    method: Method,
    tolerance: f64,
    /// By dividing each row by its sum; otherwise with Lagrange multipliers.
    normalize: Option<bool>,
    print: bool,
}

/// Quadrature points, normals and weights of a boundary, with upstream's default rule.
fn points(mesh: &Mesh, id: i32, coord: Coord) -> Result<Vec<(Point, Point, f64)>> {
    let mut out = Vec::new();
    let mut g = QpGeom::default();
    for &(e, s) in mesh.side_sets.get(&id).into_iter().flatten() {
        let t = mesh.types[e as usize];
        let order = if t == t.linear() { 1 } else { 2 };
        let nodes = mesh.elem(e as usize).iter();
        let coords: Vec<Point> = nodes.map(|&n| mesh.nodes[n as usize]).collect();
        if !Table::side(t, s.into(), 2 * order + 1).reinit(&coords, &mut g) {
            return Err(Error::solve(format!("element {e} is inverted")));
        }
        for ((x, n), w) in g.xyz.iter().zip(&g.normals).zip(&g.jxw) {
            out.push((*x, *n, w * coord.factor(x)));
        }
    }
    Ok(out)
}

impl Factors {
    fn sum(&self, f: &[f64], i: usize) -> f64 {
        let n = self.ids.len();
        f[i * n..(i + 1) * n].iter().sum()
    }
    /// Largest deviation of a sum from one, and of a pair from reciprocity.
    fn deviations(&self, f: &[f64], areas: &[f64]) -> [f64; 2] {
        let n = self.ids.len();
        let sums = (0..n).map(|i| (1.0 - self.sum(f, i)).abs());
        let pairs = (0..n).flat_map(|i| (i + 1..n).map(move |j| (i, j)));
        [
            sums.fold(0.0, f64::max),
            pairs
                .map(|(i, j)| lack(f, areas, i, j).abs())
                .fold(0.0, f64::max),
        ]
    }
    fn planar(&self, w: &dyn World, dim: usize, coord: Coord) -> Result<Vec<f64>> {
        let n = self.ids.len();
        let mut f = vec![0.0; n * n];
        let far: Vec<_> = (self.ids.iter())
            .map(|&id| points(w.mesh(), id, coord))
            .collect::<Result<_>>()?;
        for (i, &id) in self.ids.iter().enumerate() {
            w.sides_of(id, &mut |_, q, jxw| {
                for (j, far) in far.iter().enumerate().filter(|(j, _)| self.ids[*j] != id) {
                    let mut s = 0.0;
                    for (x, m, v) in far {
                        let d: Point = std::array::from_fn(|k| q.p[k] - x[k]);
                        let r = dot(&d, &d).sqrt();
                        let cos = (dot(&d, &q.normal) / r).abs() * (dot(&d, m) / r).abs();
                        s += v * cos / if dim == 2 { r } else { r * r };
                    }
                    f[i * n + j] += jxw * s;
                }
            })?;
        }
        Ok(f)
    }
}

/// Deviation of the pair `i`, `j` from reciprocity.
fn lack(f: &[f64], areas: &[f64], i: usize, j: usize) -> f64 {
    let n = areas.len();
    f[i * n + j] - areas[j] / areas[i] * f[j * n + i]
}
fn dot(a: &Point, b: &Point) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// The closest factors whose rows sum to one and that are reciprocal
/// (`normalizeUsingLagrangeMultiplier`).
fn constrained(f: &[f64], areas: &[f64]) -> Result<Vec<f64>> {
    let n = areas.len();
    let (mut a, mut b) = (vec![0.0; n * n], vec![0.0; n]);
    for i in 0..n {
        b[i] = 1.0 - f[i * n..(i + 1) * n].iter().sum::<f64>();
        a[i * n + i] = -0.5;
        for j in (0..n).filter(|&j| j != i) {
            let (lo, hi) = (i.min(j), i.max(j));
            let ar = areas[lo] / areas[hi];
            let s = 1.0 + ar * ar;
            a[i * n + j] -= ar / (2.0 * s);
            if i < j {
                a[i * n + i] -= 1.0 / (2.0 * s);
                b[i] += ar * ar / s * lack(f, areas, i, j);
            } else {
                a[i * n + i] -= ar * ar / (2.0 * s);
                b[i] -= ar * lack(f, areas, j, i) * (1.0 - ar * ar / s);
            }
        }
    }
    let l = solve(a, b)?;
    let mut out = f.to_vec();
    for i in 0..n {
        for j in 0..n {
            out[i * n + j] -= if i == j {
                0.5 * l[i]
            } else {
                let ar = areas[i] / areas[j];
                (l[i] + l[j] * ar + 2.0 * ar * ar * lack(f, areas, i, j)) / (2.0 * (1.0 + ar * ar))
            };
        }
    }
    Ok(out)
}

/// A number as the C++ streams print it: six significant digits.
fn six(v: f64) -> String {
    let e = format!("{v:.5e}");
    match e
        .split_once('e')
        .and_then(|(m, x)| Some((m, x.parse::<i32>().ok()?)))
    {
        Some((_, x)) if (-4..6).contains(&x) => {
            let s = format!("{v:.*}", (5 - x) as usize);
            match s.contains('.') {
                true => s.trim_end_matches('0').trim_end_matches('.').to_string(),
                false => s,
            }
        }
        Some((m, x)) => {
            let m = m.trim_end_matches('0').trim_end_matches('.');
            let sign = if x < 0 { '-' } else { '+' };
            format!("{m}e{sign}{:02}", x.abs())
        }
        None => e,
    }
}

impl UserObject for Factors {
    fn run(&self, w: &dyn World, held: &mut Held) -> Result<()> {
        let n = self.ids.len();
        let mut areas = vec![0.0; n];
        for (a, &id) in areas.iter_mut().zip(&self.ids) {
            w.sides_of(id, &mut |_, _, jxw| *a += jxw)?;
        }
        let mut f = match &self.method {
            Method::Given(f) => f.clone(),
            Method::Planar { dim, coord } => {
                let mut f = self.planar(w, *dim, *coord)?;
                let divisor = if *dim == 2 { 2.0 } else { std::f64::consts::PI };
                for (row, a) in f.chunks_mut(n).zip(&areas) {
                    row.iter_mut().for_each(|v| *v /= a * divisor);
                }
                f
            }
        };
        let mut text = String::new();
        let mut say = |s: String| {
            // writing to a string cannot fail
            let _ = writeln!(text, "{s}");
        };
        let before = self.deviations(&f, &areas);
        if self.print {
            say(
                "\nSum of all view factors from side i to all other faces before normalization.\n"
                    .into(),
            );
            for (i, name) in self.names.iter().enumerate() {
                let sum = six(self.sum(&f, i));
                say(format!("View factors from sideset {name} sum to {sum}"));
            }
        }
        if before[0] > self.tolerance {
            return Err(Error::solve(format!(
                "Maximum deviation of view factor row sum is {} exceeding the set tolerance of {}",
                six(before[0]),
                six(self.tolerance)
            )));
        }
        let given = f.clone();
        match self.normalize {
            Some(false) => f = constrained(&f, &areas)?,
            Some(true) => {
                for (i, row) in f.chunks_mut(n).enumerate() {
                    let sum = self.sum(&given, i);
                    row.iter_mut().for_each(|v| *v /= sum);
                }
            }
            None => {}
        }
        if self.print {
            say("\nFinal view factors.\n".into());
            for (k, v) in f.iter().enumerate() {
                let end = |i: usize| format!("{} ({})", self.names[i], self.ids[i]);
                say(format!("{} -> {} = {}", end(k / n), end(k % n), six(*v)));
            }
        }
        let after = self.deviations(&f, &areas);
        let done = self.normalize.is_some();
        say("\nSummary of the view factor computation\n".into());
        let word = if done { "performed" } else { "skipped" };
        say(format!("Normalization is {word}."));
        let mut line = |t: &str, v: f64| say(format!("{t:<60}{}", six(v)));
        line("Number of patches: ", n as f64);
        line("Max deviation sum = 1 before normalization: ", before[0]);
        line(
            "Max deviation from reciprocity before normalization: ",
            before[1],
        );
        if done {
            let by = || f.iter().zip(&given).map(|(a, b)| a - b);
            line("Maximum correction: ", by().fold(f64::MIN, f64::max));
            line("Minimum correction: ", by().fold(f64::MAX, f64::min));
            line("Max deviation sum = 1 after normalization: ", after[0]);
            line(
                "Max deviation from reciprocity after normalization: ",
                after[1],
            );
        }
        held.stop = Some(Stop { hard: None, text });
        held.set(vec![
            ("ids", self.ids.iter().map(|&i| i.into()).collect()),
            ("factors", f),
        ]);
        Ok(())
    }
}
fn p_factors() -> InputParameters {
    none()
        .def("view_factor_tol", Ty::Real, f64::MAX, "Tolerance for checking view factors. Default is to allow everything.")
        .def("print_view_factor_info", Ty::Bool, false, "Flag to print information about computed view factors.")
        .def("normalize_view_factor", Ty::Bool, true, "Determines if view factors are normalized to sum to one (consistent with their definition).")
        .def("normalization_method", Ty::Enum("lagrange_multiplier inverse_row_sum"), "lagrange_multiplier", "Normalization method to use if 'normalize_view_factor' is 'true'.")
}
fn factors(b: &mut Build, method: impl FnOnce(&mut Build, usize) -> Result<Method>) -> Pp {
    let (names, ids) = surfaces(b, "boundary")?;
    let by_sum = b.p.option("normalization_method")? == "INVERSE_ROW_SUM";
    Ok(Postprocessor::User(Box::new(Factors {
        method: method(b, ids.len())?,
        tolerance: b.p.real("view_factor_tol")?,
        normalize: b.p.bool("normalize_view_factor")?.then_some(by_sum),
        print: b.p.bool("print_view_factor_info")?,
        names,
        ids,
    })))
}
fn planar(b: &mut Build) -> Pp {
    factors(b, |b, _| match b.env.dim {
        1 => Err(b
            .p
            .obj_err("View factor calculations for 1D geometry makes no sense")),
        dim => Ok(Method::Planar {
            dim,
            coord: b.env.coord,
        }),
    })
}
fn p_specified() -> InputParameters {
    p_factors().req(
        "view_factors",
        Ty::Str,
        "The view factors from sideset i to sideset j.",
    )
}
fn specified(b: &mut Build) -> Pp {
    factors(b, |b, n| square(b.p, n).map(Method::Given))
}

/// What sets the temperature of a surface.
enum Kind {
    Variable,
    Fixed(FunctionRef),
    Adiabatic,
}
/// Factors that the radiating object uses.
enum Source {
    Given(Vec<f64>),
    Object(usize),
}

/// `GrayLambertSurfaceRadiationBase`: the balance of emitted, reflected and absorbed heat.
struct Exchange {
    ids: Vec<i32>,
    kinds: Vec<Kind>,
    emissivity: Vec<FunctionRef>,
    temperature: Coupled,
    sigma: f64,
    factors: Source,
}
impl Exchange {
    /// Emissivities are functions of the temperature, in the place of the time.
    fn emissivity(&self, c: &Ctx, i: usize, t: f64) -> f64 {
        self.emissivity[i].value(&Ctx { t, ..*c }, &[0.0; 3])
    }
}
impl UserObject for Exchange {
    fn run(&self, w: &dyn World, out: &mut Held) -> Result<()> {
        let c = w.ctx();
        let n = self.ids.len();
        let f = match &self.factors {
            Source::Given(f) => f.clone(),
            Source::Object(slot) => (self.ids.iter())
                .flat_map(|&i| self.ids.iter().map(move |&j| (i, j)))
                .map(|(i, j)| factor(&c, *slot, i, j).map_err(Error::input))
                .collect::<Result<_>>()?,
        };
        let (mut b, mut a, mut temperature) = (vec![0.0; n], vec![0.0; n * n], vec![0.0; n]);
        for i in 0..n {
            let mut area = 0.0;
            w.sides_of(self.ids[i], &mut |_, q, jxw| {
                area += jxw;
                let t = match &self.kinds[i] {
                    Kind::Adiabatic => return,
                    Kind::Variable => q.val(self.temperature),
                    Kind::Fixed(f) => f.value(&c, &q.p),
                };
                b[i] += jxw * self.sigma * self.emissivity(&c, i, t) * t.powi(4);
                temperature[i] += jxw * t;
            })?;
            b[i] /= area;
            temperature[i] /= area;
            let reflected = match self.kinds[i] {
                Kind::Adiabatic => 1.0,
                _ => 1.0 - self.emissivity(&c, i, temperature[i]),
            };
            for j in 0..n {
                a[i * n + j] = -reflected * f[i * n + j];
            }
            a[i * n + i] += 1.0;
        }
        let radiosity = solve(a, b)?;
        let received = |i: usize| (0..n).map(|j| f[i * n + j] * radiosity[j]).sum::<f64>();
        let irradiation: Vec<f64> = (0..n).map(received).collect();
        let flux: Vec<f64> = (0..n).map(|i| radiosity[i] - irradiation[i]).collect();
        for i in 0..n {
            if let Kind::Adiabatic = self.kinds[i] {
                let e = self.emissivity(&c, i, temperature[i]);
                let emitted = radiosity[i] + (1.0 - e) / e * flux[i];
                temperature[i] = (emitted / self.sigma).powf(0.25);
            }
        }
        let e = |i: usize| self.emissivity(&c, i, temperature[i]);
        out.set(vec![
            ("ids", self.ids.iter().map(|&i| i.into()).collect()),
            ("emissivity", (0..n).map(e).collect()),
            ("temperature", temperature),
            ("heat_flux_density", flux),
            ("radiosity", radiosity),
            ("irradiation", irradiation),
            ("factors", f),
        ]);
        Ok(())
    }
}
fn p_exchange() -> InputParameters {
    none()
        .def(
            "stefan_boltzmann_constant",
            Ty::Real,
            SIGMA,
            "The Stefan-Boltzmann constant. Default value is in units of [W / m^2 K^4].",
        )
        .req("temperature", Ty::Strs, "The coupled temperature variable.")
        .req("emissivity", Ty::Strs, "Emissivities for each boundary.")
        .def(
            "fixed_temperature_boundary",
            Ty::Strs,
            "",
            "The list of boundary IDs from the mesh with fixed temperatures.",
        )
        .def(
            "fixed_boundary_temperatures",
            Ty::Strs,
            "",
            "The temperatures of the fixed boundary.",
        )
        .def(
            "adiabatic_boundary",
            Ty::Strs,
            "",
            "The list of boundary IDs from the mesh that are adiabatic.",
        )
}
fn exchange(b: &mut Build, factors: impl FnOnce(&mut Build, usize) -> Result<Source>) -> Pp {
    let (names, ids) = surfaces(b, "boundary")?;
    let of = |b: &Build, param: &str| -> Result<Vec<FunctionRef>> {
        let names = b.p.strs(param);
        names.iter().map(|n| b.function_named(param, n)).collect()
    };
    let emissivity = of(b, "emissivity")?;
    if names.iter().any(|n| n == "ANY_BOUNDARY_ID") {
        return Err(b.p.err("boundary", "boundary must be explicitly provided."));
    }
    if emissivity.len() != ids.len() {
        let text = "The number of entries must match the number of boundary entries.";
        return Err(b.p.err("emissivity", text));
    }
    let mut kinds: Vec<Kind> = ids.iter().map(|_| Kind::Variable).collect();
    let position = |b: &Build, param: &str, id: i32| {
        ids.iter().position(|&i| i == id).ok_or_else(|| {
            b.p.err(param, format_args!("{param} must be a subset of boundary."))
        })
    };
    const FIXED: &str = "fixed_temperature_boundary";
    const TO: &str = "fixed_boundary_temperatures";
    let (fixed, to) = (surfaces(b, FIXED)?.1, of(b, TO)?);
    if fixed.len() != to.len() {
        let text =
            "fixed_boundary_temperatures and fixed_temperature_boundary must have the same length.";
        return Err(b.p.err(TO, text));
    }
    for (id, f) in fixed.into_iter().zip(to) {
        kinds[position(b, FIXED, id)?] = Kind::Fixed(f);
    }
    const ADIABATIC: &str = "adiabatic_boundary";
    for id in surfaces(b, ADIABATIC)?.1 {
        let i = position(b, ADIABATIC, id)?;
        if let Kind::Fixed(_) = kinds[i] {
            let text = "Isothermal boundary cannot also be adiabatic boundary.";
            return Err(b.p.err(ADIABATIC, text));
        }
        kinds[i] = Kind::Adiabatic;
    }
    Ok(Postprocessor::User(Box::new(Exchange {
        factors: factors(b, ids.len())?,
        temperature: b.coupled("temperature")?,
        sigma: b.p.real("stefan_boltzmann_constant")?,
        ids,
        kinds,
        emissivity,
    })))
}
fn p_constant() -> InputParameters {
    p_exchange().req(
        "view_factors",
        Ty::Str,
        "The view factors from sideset i to sideset j.",
    )
}
fn constant(b: &mut Build) -> Pp {
    b.deprecated("ConstantViewFactorSurfaceRadiation is deprecated. Please use ViewFactorObjectSurfaceRadiation in conjunction with SpecifiedViewFactor to achieve the same effect as this object.".into());
    exchange(b, |b, n| {
        let mut f = square(b.p, n)?;
        for (i, row) in f.chunks_mut(n).enumerate() {
            let sum: f64 = row.iter().sum();
            if (sum - 1.0).abs() > 0.05 {
                let text = format_args!("view_factors row {i} sums to {}", six(sum));
                return Err(b.p.obj_err(text));
            }
            row.iter_mut().for_each(|v| *v /= sum);
        }
        Ok(Source::Given(f))
    })
}
fn p_from_object() -> InputParameters {
    p_exchange().req(
        "view_factor_object_name",
        Ty::Str,
        "Name of the ViewFactor userobjects.",
    )
}
fn from_object(b: &mut Build) -> Pp {
    exchange(b, |b, _| {
        slot(b, "view_factor_object_name").map(Source::Object)
    })
}

/// Default of upstream's objects of this family.
const SIGMA: f64 = 5.670367e-8;
const RADIATION: &str = "surface_radiation_object_name";

/// `GrayLambertNeumannBC`: (test, q) with the mean heat flux of the surface, or
/// (test, e (sigma T^4 - irradiation)).
struct Radiating {
    u: Coupled,
    slot: usize,
    local: bool,
    failure: Arc<OnceLock<String>>,
}
impl Radiating {
    fn get(&self, c: &Ctx, boundary: i32, column: &str) -> f64 {
        held(c, self.slot, boundary, column).unwrap_or_else(|e| {
            self.failure.get_or_init(|| e);
            f64::NAN
        })
    }
}
impl Weak for Radiating {
    fn eval<T: Scalar>(&self, _: &Ctx, _: &Qp<T>) -> Flux<T> {
        Flux::source(T::cst(f64::NAN))
    }
    fn eval_at<T: Scalar>(&self, c: &Ctx, b: &QpBatch<T>, q: usize) -> Flux<T> {
        let id = b.site.boundary;
        let u = b.at(q).val(self.u);
        let emitted = u * u * u * u * (SIGMA * self.get(c, id, "emissivity"));
        // as upstream, the derivative is that of the emission of this point in both cases; the
        // mean flux and the irradiation depend on all surfaces
        Flux::source(if self.local {
            emitted - self.get(c, id, "emissivity") * self.get(c, id, "irradiation")
        } else {
            emitted - emitted.val() + self.get(c, id, "heat_flux_density")
        })
    }
}
fn p_radiating() -> InputParameters {
    none()
        .req(
            RADIATION,
            Ty::Str,
            "Name of the GrayLambertSurfaceRadiationBase UO",
        )
        .def(
            "reconstruct_emission",
            Ty::Bool,
            true,
            "Flag to apply constant heat flux on sideset or reconstruct emission by T^4 law.",
        )
}
fn radiating(b: &mut Build) -> Result<Box<dyn WeakObj>> {
    b.env.nonlocal = true;
    Ok(Box::new(Radiating {
        u: b.variable()?,
        slot: slot(b, RADIATION)?,
        local: b.p.bool("reconstruct_emission")?,
        failure: b.env.failure.clone(),
    }))
}

/// `GrayLambertRadiationHeatFluxAux`.
impl Aux for Radiating {
    fn value(&self, _: &Ctx, _: &Qp<f64>) -> f64 {
        f64::NAN
    }
    fn value_at(&self, c: &Ctx, b: &QpBatch<f64>, _: usize) -> f64 {
        -self.get(c, b.site.boundary, "heat_flux_density")
    }
}
fn p_flux_aux() -> InputParameters {
    let doc = "GrayLambertSurfaceRadiationBase UO name";
    none().req("surface_radiation_object", Ty::Str, doc)
}
fn flux_aux(b: &mut Build) -> Result<Box<dyn Aux>> {
    let u = b.variable()?;
    if b.is_nodal(u) {
        return Err(b.p.obj_err("The variable may not be nodal because the heat fluxes are looked up by the current boundary ID, which is ambiguous for a given node."));
    }
    Ok(Box::new(Radiating {
        u,
        slot: slot(b, "surface_radiation_object")?,
        local: false,
        failure: b.env.failure.clone(),
    }))
}

fn p_surface_value() -> InputParameters {
    none()
        .def(
            "return_type",
            Ty::Enum("RADIOSITY HEAT_FLUX_DENSITY TEMPERATURE"),
            "HEAT_FLUX_DENSITY",
            "Requested return type: RADIOSITY | HEAT_FLUX_DENSITY | TEMPERATURE",
        )
        .req(
            RADIATION,
            Ty::Str,
            "Name of the GrayLambertSurfaceRadiationBase UO",
        )
}
fn surface_value(b: &mut Build) -> Pp {
    let column = b.p.option("return_type")?.to_lowercase();
    let id = surface(b, "boundary", &b.p.str("boundary")?)?;
    let slot = slot(b, RADIATION)?;
    let get = move |c: &Ctx| held(c, slot, id, &column).map_err(Error::input);
    Ok(Postprocessor::General(General::Of(Box::new(get))))
}

fn p_factor() -> InputParameters {
    none()
        .req(
            "view_factor_object_name",
            Ty::Str,
            "Name of the ViewFactor userobjects.",
        )
        .req(
            "from_boundary",
            Ty::Str,
            "The boundary from which to compute the view factor.",
        )
        .req(
            "to_boundary",
            Ty::Str,
            "The boundary from which to compute the view factor.",
        )
}
fn one_factor(b: &mut Build) -> Pp {
    let slot = slot(b, "view_factor_object_name")?;
    let end = |b: &Build, param: &str| surface(b, param, &b.p.str(param)?);
    let (from, to) = (end(b, "from_boundary")?, end(b, "to_boundary")?);
    let get = move |c: &Ctx| factor(c, slot, from, to).map_err(Error::input);
    Ok(Postprocessor::General(General::Of(Box::new(get))))
}

/// Boundary numbers that a user object holds, ascending.
fn ids_of(c: &Ctx, slot: usize) -> Vec<i32> {
    let ids = c.held.get(slot).and_then(|h| h.column("ids"));
    let mut ids: Vec<i32> = ids.unwrap_or(&[]).iter().map(|&i| i as i32).collect();
    ids.sort_unstable();
    ids
}
fn p_surface_values() -> InputParameters {
    none()
        .req(
            RADIATION,
            Ty::Str,
            "Name of the GrayLambertSurfaceRadiationBase UO",
        )
        .def(
            "information",
            Ty::Multi("temperature heat_flux_density radiosity emissivity"),
            "temperature",
            "The type of information to obtain from surface radiation user object",
        )
}
fn surface_values(b: &mut Build) -> Pp {
    let slot = slot(b, RADIATION)?;
    let words = b.p.strs("information");
    user(move |w, out| {
        let c = w.ctx();
        let ids = ids_of(&c, slot);
        let mut columns = vec![("subdomain_id", ids.iter().map(|&i| i.into()).collect())];
        for word in &words {
            let of = |&i: &i32| held(&c, slot, i, &word.to_lowercase()).map_err(Error::input);
            columns.push((word, ids.iter().map(of).collect::<Result<_>>()?));
        }
        out.set(columns);
        Ok(())
    })
}
fn p_factor_values() -> InputParameters {
    none()
        .opt(
            "view_factor_object_name",
            Ty::Str,
            "Name of the ViewFactorBase UO",
        )
        .opt(
            RADIATION,
            Ty::Str,
            "Name of the GrayLambertSurfaceRadiationBase UO",
        )
}
fn factor_values(b: &mut Build) -> Pp {
    let slot = match (b.p.is_set("view_factor_object_name"), b.p.is_set(RADIATION)) {
        (false, false) => {
            return Err(b
                .p
                .obj_err("The parameter 'view_factor_object_name' must be provided."));
        }
        (true, true) => {
            return Err(b.p.obj_err("The parameters 'surface_radiation_object_name' and 'view_factor_object_name' cannot both be provided. Please delete 'surface_radiation_object_name'."));
        }
        (true, false) => slot(b, "view_factor_object_name")?,
        (false, true) => {
            b.deprecated(format!(
                "'{RADIATION}' is deprecated. Please use 'view_factor_object_name' instead."
            ));
            slot(b, RADIATION)?
        }
    };
    user(move |w, out| {
        let c = w.ctx();
        let ids = ids_of(&c, slot);
        let names: Vec<String> = ids.iter().map(|i| format!("vf_to_{i}")).collect();
        let mut columns = vec![("subdomain_id", ids.iter().map(|&i| i.into()).collect())];
        for (name, &to) in names.iter().zip(&ids) {
            let of = |&from: &i32| factor(&c, slot, from, to).map_err(Error::input);
            columns.push((name, ids.iter().map(of).collect::<Result<_>>()?));
        }
        out.set(columns);
        Ok(())
    })
}

const fn u(
    name: &'static str,
    base: Base,
    params: fn() -> InputParameters,
    build: fn(&mut Build) -> Pp,
) -> Class {
    Class::new(name, base, params, Builder::Postprocessor(build))
}
pub(crate) const CLASSES: &[Class] = &[
    u(
        "UnobstructedPlanarViewFactor",
        Base::UserObject,
        p_factors,
        planar,
    ),
    u(
        "SpecifiedViewFactor",
        Base::UserObject,
        p_specified,
        specified,
    ),
    u(
        "ConstantViewFactorSurfaceRadiation",
        Base::UserObject,
        p_constant,
        constant,
    ),
    u(
        "ViewFactorObjectSurfaceRadiation",
        Base::UserObject,
        p_from_object,
        from_object,
    ),
    u(
        "GrayLambertSurfaceRadiationPP",
        Base::Postprocessor,
        p_surface_value,
        surface_value,
    ),
    u("ViewFactorPP", Base::Postprocessor, p_factor, one_factor),
    u(
        "SurfaceRadiationVectorPostprocessor",
        Base::VectorPostprocessor,
        p_surface_values,
        surface_values,
    ),
    u(
        "ViewFactorVectorPostprocessor",
        Base::VectorPostprocessor,
        p_factor_values,
        factor_values,
    ),
    Class::new(
        "GrayLambertNeumannBC",
        Base::IntegratedBc,
        p_radiating,
        Builder::Weak(radiating),
    ),
    Class::new(
        "GrayLambertRadiationHeatFluxAux",
        Base::AuxKernel,
        p_flux_aux,
        Builder::Aux(flux_aux),
    ),
];

#[cfg(test)]
mod tests {
    use super::*;

    /// The corrected factors sum to one and are reciprocal, and good ones stay as they are.
    #[test]
    fn corrected_factors_meet_the_constraints() {
        let areas = [1.0, 2.0, 0.5];
        let f = [0.05, 0.7, 0.2, 0.4, 0.4, 0.15, 0.5, 0.45, 0.1];
        let g = constrained(&f, &areas).unwrap();
        for i in 0..3 {
            assert!((g[3 * i..3 * i + 3].iter().sum::<f64>() - 1.0).abs() < 1e-14);
            for j in 0..3 {
                assert!(lack(&g, &areas, i, j).abs() < 1e-14);
            }
        }
        let h = constrained(&g, &areas).unwrap();
        assert!(g.iter().zip(&h).all(|(a, b)| (a - b).abs() < 1e-14));
    }

    #[test]
    fn numbers_print_as_in_cpp() {
        for (v, s) in [
            (0.05 + 1e-15, "0.05"),
            (1.0, "1"),
            (123456.7, "123457"),
            (1.5e-7, "1.5e-07"),
            (0.0, "0"),
            (1234567.0, "1.23457e+06"),
        ] {
            assert_eq!(six(v), s);
        }
    }
}

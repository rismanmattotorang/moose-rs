// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! `[MeshDivisions]`: numbered parts of a mesh, ported from `framework/src/meshdivisions`.

use crate::aux::none;
use crate::build::{Base, Build, Builder, Class};
use crate::postprocessors::{General, Postprocessor};
use crate::user::{Held, user};
use crate::{Aux, Ctx, Functor, Qp};
use mrs_core::Result;
use mrs_fe::ElemLocator;
use mrs_mesh::{Mesh, Point, Tree};
use mrs_params::{InputParameters, Ty};
use std::collections::BTreeMap;
use std::sync::{Arc, OnceLock};

/// What a division looks at.
pub struct Ground<'a> {
    pub ctx: &'a Ctx<'a>,
    /// Results of the user objects, by slot.
    pub held: &'a [Held],
    /// The run starts.
    pub initial: bool,
    /// Takes what is odd about a point.
    pub warn: &'a dyn Fn(String),
}
impl<'a> Ground<'a> {
    /// That of an object which does not report odd points.
    pub fn silent(c: &'a Ctx<'a>) -> Self {
        Self {
            ctx: c,
            held: c.held,
            initial: c.step == 0,
            warn: &|_| {},
        }
    }
}

/// `MeshDivision`
pub trait Division: Send + Sync {
    /// Number of parts.
    fn count(&self, g: &Ground) -> usize;
    /// The part in which a point lies.
    fn at(&self, g: &Ground, x: Point) -> Option<usize>;
    /// That of an element.
    fn of(&self, g: &Ground, e: usize) -> Option<usize>;
    /// Every point of the mesh has a part.
    fn covers(&self) -> bool {
        false
    }
    /// Grids around several points may overlap.
    fn overlap(&self, held: &[Held]) -> Option<String> {
        let _ = held;
        None
    }
}

type D = Result<Arc<dyn Division>>;

const CLOSE: f64 = 1e-12;
fn same(a: f64, b: f64) -> bool {
    (a - b).abs() <= CLOSE
}

impl Build<'_> {
    /// The division that a parameter names.
    pub fn division(&self, param: &str) -> Result<Arc<dyn Division>> {
        self.division_named(param, &self.p.str(param)?)
    }
    fn division_named(&self, param: &str, name: &str) -> Result<Arc<dyn Division>> {
        self.env.divisions.get(name).cloned().ok_or_else(|| {
            let text = format_args!("The requested MeshDivision object '{name}' was not found.");
            self.p.err(param, text)
        })
    }
    fn ground(&self) -> Result<Arc<Mesh>> {
        (self.env.mesh.clone()).ok_or_else(|| self.p.obj_err("there is no mesh"))
    }
}

/// A point, or the slot of a list of them.
#[derive(Clone, Copy)]
enum Centers {
    One(Point),
    Many(usize),
}
impl Centers {
    fn read(b: &mut Build) -> Result<Option<Self>> {
        let many = "center_positions";
        if b.p.is_set("center") {
            return Ok(Some(Self::One(b.p.point("center")?)));
        }
        if !b.p.is_set(many) {
            return Ok(None);
        }
        slot(b, many).map(|s| Some(Self::Many(s)))
    }
    fn count(self, held: &[Held]) -> usize {
        match self {
            Self::One(_) => 1,
            Self::Many(s) => points(held, s, false).len(),
        }
    }
    /// The closest centre and its number.
    fn near(self, g: &Ground, x: Point) -> Option<(usize, Point)> {
        match self {
            Self::One(c) => Some((0, c)),
            Self::Many(s) => {
                let all = points(g.held, s, g.initial);
                let i = nearest(all, x)?;
                Some((i, all[i]))
            }
        }
    }
    /// The smallest distance between two centres is less than `r`.
    fn closer(self, held: &[Held], r: f64) -> Option<f64> {
        let Self::Many(s) = self else { return None };
        let all = points(held, s, false);
        let mut least = f64::MAX;
        for (i, a) in all.iter().enumerate() {
            for b in &all[..i] {
                least = least.min(length(minus(*a, *b)));
            }
        }
        (r > least + CLOSE).then_some(least)
    }
}
fn slot(b: &mut Build, param: &str) -> Result<usize> {
    let name = b.p.str(param)?;
    let slot = b.user_slot(&name).map(|s| s.0);
    slot.ok_or_else(|| {
        b.p.err(
            param,
            format_args!("The requested Positions object '{name}' was not found."),
        )
    })
}
fn points(held: &[Held], slot: usize, initial: bool) -> &[Point] {
    let places = held.get(slot).and_then(|h| h.places.as_ref());
    places.map_or(&[], |p| p.get(initial))
}
/// As the tree of MOOSE finds it if several are equally close.
fn nearest(all: &[Point], x: Point) -> Option<usize> {
    let r = |p: &Point| dot(minus(*p, x), minus(*p, x));
    let (i, least) = (all.iter().map(r).enumerate()).min_by(|a, b| a.1.total_cmp(&b.1))?;
    match all.iter().filter(|p| r(p) == least).count() {
        1 => Some(i),
        _ => Tree::new(all.to_vec(), 1)
            .nearest(x, 1)
            .first()
            .map(|f| f.1),
    }
}

fn dot(a: Point, b: Point) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn minus(a: Point, b: Point) -> Point {
    std::array::from_fn(|k| a[k] - b[k])
}
fn length(a: Point) -> f64 {
    dot(a, a).sqrt()
}

/// Bin of a coordinate between two bounds; the bins are closed above. Coordinates outside belong
/// to the outer bins.
fn bin(g: &Ground, x: f64, [low, high]: [f64; 2], n: usize, what: &str, at: Point) -> usize {
    let width = high - low;
    let mut found = None;
    for j in 0..=n {
        let border = low + width * j as f64 / n as f64;
        if j > 0 && j < n && same(border, x) {
            (g.warn)(format!(
                "Querying the division index for a point of a boundary between two regions {what}: (x,y,z)=({:8}, {:8}, {:8})",
                at[0], at[1], at[2]
            ));
        }
        if border >= x {
            found = Some(j.saturating_sub(1));
            break;
        }
    }
    match x >= high - CLOSE {
        true => n - 1,
        false => found.unwrap_or(0),
    }
}
fn inside(x: f64, [low, high]: [f64; 2]) -> bool {
    x >= low - CLOSE && x <= high + CLOSE
}

/// What a grid is: the number of its bins and the bin of a point relative to its centre.
trait Grid: Send + Sync {
    fn bins(&self) -> usize;
    fn local(&self, g: &Ground, x: Point, at: Point) -> Option<usize>;
    /// Extent, and how its kind and its extent are called.
    fn extent(&self) -> (f64, &'static str, &'static str);
}
/// Grids around one or more centres.
struct Around<T> {
    mesh: Arc<Mesh>,
    centers: Centers,
    grid: T,
    whole: bool,
}
impl<T: Grid> Division for Around<T> {
    fn count(&self, g: &Ground) -> usize {
        self.centers.count(g.held) * self.grid.bins()
    }
    fn at(&self, g: &Ground, x: Point) -> Option<usize> {
        let (i, c) = self.centers.near(g, x)?;
        Some(i * self.grid.bins() + self.grid.local(g, minus(x, c), x)?)
    }
    fn of(&self, g: &Ground, e: usize) -> Option<usize> {
        self.at(g, self.mesh.centroid(e))
    }
    fn covers(&self) -> bool {
        self.whole
    }
    fn overlap(&self, held: &[Held]) -> Option<String> {
        let (r, kind, extent) = self.grid.extent();
        let least = self.centers.closer(held, r)?;
        Some(format!(
            "{kind} grids centered on the positions are too close to each other (min distance: {least}), closer than the {extent} of each grid. Mesh division is ill-defined"
        ))
    }
}

const BORDER: &str = "assign_domain_outside_grid_to_border";

/// `CartesianGridDivision`
struct Cartesian {
    low: Point,
    high: Point,
    n: [usize; 3],
    border: bool,
}
impl Grid for Cartesian {
    fn bins(&self) -> usize {
        self.n.iter().product()
    }
    fn local(&self, g: &Ground, x: Point, at: Point) -> Option<usize> {
        let on = |k: usize| [self.low[k], self.high[k]];
        if !self.border && (0..3).any(|k| !inside(x[k], on(k))) {
            return None;
        }
        let [i, j, k] = std::array::from_fn(|k| {
            bin(g, x[k], on(k), self.n[k], ["in X", "in Y", "in Z"][k], at)
        });
        Some(i + self.n[0] * (j + self.n[1] * k))
    }
    fn extent(&self) -> (f64, &'static str, &'static str) {
        (length(minus(self.high, self.low)), "Cartesian", "extent")
    }
}
fn p_cartesian() -> InputParameters {
    none()
        .opt(
            "bottom_left",
            Ty::Point,
            "Bottom-back-left corner of the grid",
        )
        .opt("top_right", Ty::Point, "Top-front-right corner of the grid")
        .opt("center", Ty::Point, "Center of the Cartesian grid")
        .opt(
            "center_positions",
            Ty::Str,
            "Positions of the centers of divided Cartesian grids",
        )
        .opt("widths", Ty::Point, "Widths in the X, Y and Z directions")
        .req("nx", Ty::Uint, "Number of divisions in X")
        .range("nx", "nx>0")
        .req("ny", Ty::Uint, "Number of divisions in Y")
        .range("ny", "ny>0")
        .req("nz", Ty::Uint, "Number of divisions in Z")
        .range("nz", "nz>0")
        .def(
            BORDER,
            Ty::Bool,
            false,
            "Whether to map the domain outside the grid back to the border of the grid",
        )
}
fn cartesian(b: &mut Build) -> D {
    let centers = Centers::read(b)?;
    let p = b.p;
    let given = |n: &str| match p.is_set(n) {
        true => p.point(n),
        false => Ok([0.0; 3]),
    };
    let (low, high) = (given("bottom_left")?, given("top_right")?);
    let sets = [p.is_set("bottom_left"), p.is_set("top_right")];
    let widths = match p.is_set("widths") {
        true => p.point("widths")?,
        false => minus(high, low),
    };
    if centers.is_some() && (sets[0] || sets[1]) {
        return Err(p.obj_err("Either the center or the edges of the grids must be specified"));
    }
    if sets[0] != sets[1] && !p.is_set("widths") {
        return Err(p.err(
            "bottom_left",
            "Both bottom_left and top_right must be passed to be able to determine the width",
        ));
    }
    for (k, side) in ["right (X axis)", "in front (Y axis)", "on top (Z axis)"]
        .iter()
        .enumerate()
    {
        if widths[k] < 0.0 {
            return Err(p.err(
                "top_right",
                format_args!("Top-front-right corner must be {side} of bottom-left-back corner"),
            ));
        }
    }
    let n = [p.uint("nx")?, p.uint("ny")?, p.uint("nz")?];
    for (k, param) in ["nx", "ny", "nz"].iter().enumerate() {
        if n[k] > 1 && same(widths[k], 0.0) {
            let axis = ["X", "Y", "Z"][k];
            return Err(p.err(
                param,
                format_args!("Subdivision number must be 1 if width is 0 in {axis} direction"),
            ));
        }
    }
    let mesh = b.ground()?;
    let border = p.bool(BORDER)?;
    let half = widths.map(|w| w / 2.0);
    let (low, high) = match centers {
        Some(_) => (half.map(|h| -h), half),
        None => (low, high),
    };
    let shift = match centers {
        Some(Centers::One(c)) => c,
        _ => [0.0; 3],
    };
    let fits = |x: &Point| (0..3).all(|k| x[k] >= low[k] + shift[k] && x[k] <= high[k] + shift[k]);
    let many = matches!(centers, Some(Centers::Many(_)));
    Ok(Arc::new(Around {
        whole: border || !many && mesh.nodes.iter().all(fits),
        mesh,
        centers: centers.unwrap_or(Centers::One([0.0; 3])),
        grid: Cartesian {
            low,
            high,
            n,
            border,
        },
    }))
}

/// `CylindricalGridDivision`
struct Cylindrical {
    axis: Point,
    start: Point,
    r: [f64; 2],
    z: [f64; 2],
    n: [usize; 3],
    border: bool,
}
impl Grid for Cylindrical {
    fn bins(&self) -> usize {
        self.n.iter().product()
    }
    fn local(&self, g: &Ground, x: Point, at: Point) -> Option<usize> {
        let (z, [a, s]) = (dot(x, self.axis), [self.axis, self.start]);
        let flat: Point = std::array::from_fn(|k| x[k] - z * a[k]);
        let r = length(flat);
        let across = [
            s[1] * a[2] - s[2] * a[1],
            s[2] * a[0] - s[0] * a[2],
            s[0] * a[1] - s[1] * a[0],
        ];
        let angle = dot(flat, across).atan2(dot(flat, s)) + std::f64::consts::PI;
        if !self.border && (!inside(r, self.r) || !inside(z, self.z)) {
            return None;
        }
        let turn = [0.0, 2.0 * std::f64::consts::PI];
        let i = bin(g, r, self.r, self.n[0], "radially", at);
        let j = bin(g, angle, turn, self.n[1], "azimuthally ", at);
        // a cylinder without ends has one bin along its axis
        let k = match self.n[2] {
            1 => 0,
            n => bin(g, z, self.z, n, "along the cylinder axis", at),
        };
        Some(i + self.n[0] * (j + self.n[1] * k))
    }
    fn extent(&self) -> (f64, &'static str, &'static str) {
        (2.0 * self.r[1], "Cylindrical", "radial extent")
    }
}
fn radial(p: InputParameters, what: &str) -> InputParameters {
    let hollow = match what {
        "sphere" => "Minimum radial coordinate (for a hollow sphere)",
        _ => "Minimum radial coordinate (for a hollow cylinder)",
    };
    p.def("r_min", Ty::Real, 0.0, hollow)
        .range("r_min", "r_min>=0")
        .req("r_max", Ty::Real, "Maximum radial coordinate")
        .range("r_max", "r_max>0")
        .req("n_radial", Ty::Uint, match what {
            "sphere" => "Number of divisions in the sphere radial direction",
            _ => "Number of divisions in the cylinder radial direction",
        })
        .range("n_radial", "n_radial>0")
        .def(BORDER, Ty::Bool, false, "Whether to map the domain outside the grid back to the border of the grid (radially or axially)")
}
fn p_cylindrical() -> InputParameters {
    radial(none(), "cylinder")
        .req("axis_direction", Ty::Point, "Direction of the cylinder's axis")
        .req("azimuthal_start", Ty::Point, "Direction of the 0-azimuthal-angle vector, normal to the cylinder's axis")
        .opt("center", Ty::Point, "Point on the cylinder's axis, acting as the center of this local R-theta-Z coordinate based division")
        .opt("center_positions", Ty::Str, "Positions of the points on the cylinders' respective axis, acting as the center of the local R-theta-Z coordinate based divisions")
        .def("cylinder_axial_min", Ty::Real, f64::MIN, "Minimum axial coordinate")
        .def("cylinder_axial_max", Ty::Real, f64::MAX, "Maximum axial coordinate")
        .def("n_azimuthal", Ty::Uint, 1, "Number of divisions in the azimuthal direction")
        .range("n_azimuthal", "n_azimuthal>0")
        .def("n_axial", Ty::Uint, 1, "Number of divisions in the cylinder axial direction")
        .range("n_axial", "n_axial>0")
}
fn radii(b: &Build) -> Result<([f64; 2], usize)> {
    let p = b.p;
    let (r, n) = ([p.real("r_min")?, p.real("r_max")?], p.uint("n_radial")?);
    if r[1] < r[0] {
        return Err(p.err("r_min", "Maximum radius must be larger than minimum radius"));
    }
    if n > 1 && same(r[0], r[1]) {
        let what = match p.class == "SphericalGridDivision" {
            true => "sphere",
            false => "cylinder",
        };
        return Err(p.err(
            "n_radial",
            format_args!("Zero-thickness {what} cannot be subdivided radially"),
        ));
    }
    Ok((r, n))
}
fn cylindrical(b: &mut Build) -> D {
    let centers = Centers::read(b)?.ok_or_else(|| {
        let text = "You must pass a parameter for the center of the cylindrical frame";
        b.p.err("center", text)
    })?;
    let mut unit = |param: &str, what: &str| -> Result<Point> {
        let v = b.p.point(param)?;
        if same(dot(v, v), 1.0) {
            return Ok(v);
        }
        b.warn(format!(
            "'{}/{param}': {what} must have a norm of 1. Renormalizing.",
            b.p.path
        ));
        Ok(v.map(|c| c / length(v)))
    };
    let axis = unit("axis_direction", "Axis")?;
    let start = unit("azimuthal_start", "Azimuthal axis")?;
    let p = b.p;
    let (r, n) = radii(b)?;
    let z = [p.real("cylinder_axial_min")?, p.real("cylinder_axial_max")?];
    if z[1] < z[0] {
        let text = "Maximum axial extent must be larger than minimum";
        return Err(p.err("cylinder_axial_min", text));
    }
    let axial = p.uint("n_axial")?;
    if axial > 1 && same(z[0], z[1]) {
        let text = "Zero-height cylinder cannot be subdivided axially";
        return Err(p.err("n_axial", text));
    }
    if axial > 1 && (z[0] == f64::MIN || z[1] == f64::MAX) {
        return Err(p.err("n_axial", "Infinite-height cylinder cannot be subdivided axially. Please specify both a cylinder axial minimum and maximum extent"));
    }
    let border = p.bool(BORDER)?;
    Ok(Arc::new(Around {
        whole: border && matches!(centers, Centers::One(_)),
        mesh: b.ground()?,
        centers,
        grid: Cylindrical {
            axis,
            start,
            r,
            z,
            n: [n, p.uint("n_azimuthal")?, axial],
            border,
        },
    }))
}

/// `SphericalGridDivision`
struct Spherical {
    r: [f64; 2],
    n: usize,
    border: bool,
}
impl Grid for Spherical {
    fn bins(&self) -> usize {
        self.n
    }
    fn local(&self, g: &Ground, x: Point, at: Point) -> Option<usize> {
        let r = length(x);
        (self.border || inside(r, self.r)).then(|| bin(g, r, self.r, self.n, "radially", at))
    }
    fn extent(&self) -> (f64, &'static str, &'static str) {
        (2.0 * self.r[1], "Spherical", "radial extent")
    }
}
fn p_spherical() -> InputParameters {
    radial(none(), "sphere")
        .opt("center", Ty::Point, "Center of the sphere")
        .opt(
            "center_positions",
            Ty::Str,
            "Positions of the centers of the spheres",
        )
}
fn spherical(b: &mut Build) -> D {
    let centers = Centers::read(b)?.ok_or_else(|| {
        let text = "You must pass a parameter for the center of the spherical frame";
        b.p.err("center", text)
    })?;
    let (r, n) = radii(b)?;
    let border = b.p.bool(BORDER)?;
    Ok(Arc::new(Around {
        whole: border && matches!(centers, Centers::One(_)),
        mesh: b.ground()?,
        centers,
        grid: Spherical { r, n, border },
    }))
}

/// Elements by a number that they have: `ExtraElementIntegerDivision`, `SubdomainsDivision`.
struct Numbered {
    mesh: Arc<Mesh>,
    ids: Vec<i64>,
    parts: BTreeMap<i64, usize>,
    grid: OnceLock<ElemLocator>,
    whole: bool,
}
impl Division for Numbered {
    fn count(&self, _: &Ground) -> usize {
        self.parts.len()
    }
    fn at(&self, _: &Ground, x: Point) -> Option<usize> {
        let grid = self.grid.get_or_init(|| ElemLocator::new(&self.mesh));
        let least = grid
            .find(&self.mesh, x, 1e-6)
            .map(|f| self.ids[f.0])
            .min()?;
        self.parts.get(&least).copied()
    }
    fn of(&self, _: &Ground, e: usize) -> Option<usize> {
        self.parts.get(&self.ids[e]).copied()
    }
    fn covers(&self) -> bool {
        self.whole
    }
}
/// Parts in the order in which their numbers are given.
fn numbered(mesh: Arc<Mesh>, ids: Vec<i64>, order: impl IntoIterator<Item = i64>) -> D {
    let mut parts = BTreeMap::new();
    for i in order {
        let next = parts.len();
        parts.entry(i).or_insert(next);
    }
    Ok(Arc::new(Numbered {
        whole: ids.iter().all(|i| parts.contains_key(i)),
        mesh,
        ids,
        parts,
        grid: OnceLock::new(),
    }))
}
fn p_integer() -> InputParameters {
    none().req(
        "extra_id_name",
        Ty::Str,
        "The name of the extra element ID in the mesh",
    )
}
fn integer(b: &mut Build) -> D {
    let ids = b
        .env
        .ids
        .get(&b.p.str("extra_id_name")?)
        .cloned()
        .ok_or_else(|| {
            let text = "The source element ID does not exist on the input mesh";
            b.p.err("extra_id_name", text)
        })?;
    let ids: Vec<i64> = ids.iter().map(|&i| i as i64).collect();
    let mut order = ids.clone();
    order.sort_unstable_by_key(|&i| i as u64);
    numbered(b.ground()?, ids, order)
}
fn p_subdomains() -> InputParameters {
    none().opt(
        "block",
        Ty::Strs,
        "The list of blocks (ids or names) that this object will be applied",
    )
}
fn subdomains(b: &mut Build) -> D {
    let mesh = b.ground()?;
    let ids: Vec<i64> = mesh.subdomain.iter().map(|&i| i.into()).collect();
    let mut order = Vec::new();
    for name in b.p.strs("block") {
        let one = mesh.resolve_blocks(std::slice::from_ref(&name));
        order.extend(one.map_err(|e| e.at(b.p.loc_of("block")))?);
    }
    if order.is_empty() {
        order = mesh.subdomain.clone();
        order.sort_unstable();
    }
    numbered(mesh, ids, order.into_iter().map(i64::from))
}

/// `NestedDivision`: the last one counts fastest.
struct Nested(Vec<Arc<dyn Division>>);
impl Nested {
    fn join(&self, g: &Ground, of: impl Fn(&dyn Division) -> Option<usize>) -> Option<usize> {
        (self.0.iter()).try_fold(0, |i, d| Some(i * d.count(g) + of(&**d)?))
    }
}
impl Division for Nested {
    fn count(&self, g: &Ground) -> usize {
        self.0.iter().map(|d| d.count(g)).product()
    }
    fn at(&self, g: &Ground, x: Point) -> Option<usize> {
        self.join(g, |d| d.at(g, x))
    }
    fn of(&self, g: &Ground, e: usize) -> Option<usize> {
        self.join(g, |d| d.of(g, e))
    }
    fn covers(&self) -> bool {
        self.0.iter().all(|d| d.covers())
    }
}
fn p_nested() -> InputParameters {
    none().req("divisions", Ty::Strs, "Nested divisions")
}
fn nested(b: &mut Build) -> D {
    let all = (b.p.strs("divisions").iter())
        .map(|n| b.division_named("divisions", n))
        .collect::<Result<Vec<_>>>()?;
    if all.is_empty() {
        let text = "You cannot pass an empty vector of divisions";
        return Err(b.p.err("divisions", text));
    }
    Ok(Arc::new(Nested(all)))
}

/// `NearestPositionsDivision`
struct Nearest(Arc<Mesh>, usize);
impl Division for Nearest {
    fn count(&self, g: &Ground) -> usize {
        points(g.held, self.1, false).len()
    }
    fn at(&self, g: &Ground, x: Point) -> Option<usize> {
        nearest(points(g.held, self.1, g.initial), x)
    }
    fn of(&self, g: &Ground, e: usize) -> Option<usize> {
        self.at(g, self.0.centroid(e))
    }
    fn covers(&self) -> bool {
        true
    }
}
fn p_nearest() -> InputParameters {
    none().req(
        "positions",
        Ty::Str,
        "The name of the Positions object to form the nearest-neighbor division with",
    )
}
fn closest(b: &mut Build) -> D {
    let slot = slot(b, "positions")?;
    Ok(Arc::new(Nearest(b.ground()?, slot)))
}

/// `FunctorBinnedValuesDivision`
struct Binned {
    mesh: Arc<Mesh>,
    range: [f64; 2],
    bins: usize,
    functor: Functor,
    extremes: bool,
}
impl Division for Binned {
    fn count(&self, _: &Ground) -> usize {
        self.bins
    }
    fn at(&self, g: &Ground, x: Point) -> Option<usize> {
        let v = self.functor.lone(g.ctx, &x, &|_| None)?;
        let [lo, hi] = self.range;
        if v < lo {
            return self.extremes.then_some(0);
        }
        if v > hi {
            return self.extremes.then_some(self.bins - 1);
        }
        for i in 0..=self.bins {
            // upstream divides integers: all borders but the last are the least value
            let border = lo + (i / self.bins) as f64 * (hi - lo);
            if same(v, border) {
                (g.warn)(format!(
                    "Functor value {v:.6} is on a bin edge for evaluation near (x,y,z)=({:8}, {:8}, {:8})",
                    x[0], x[1], x[2]
                ));
            }
            if v < border {
                return Some(i.saturating_sub(1));
            }
        }
        Some(self.bins)
    }
    fn of(&self, g: &Ground, e: usize) -> Option<usize> {
        self.at(g, mrs_fe::middle(&self.mesh, e))
    }
    fn covers(&self) -> bool {
        self.extremes
    }
}
fn p_binned() -> InputParameters {
    none()
        .req("min_value", Ty::Real, "Minimum value of the functor for the binning")
        .req("max_value", Ty::Real, "Maximum value of the functor for the binning")
        .req("num_bins", Ty::Uint, "Number of uniform bins in functor values")
        .range("num_bins", "num_bins>0")
        .req("functor", Ty::Str, "Functor to evaluate to assign points/elements to the bins")
        .def("assign_out_of_bounds_to_extreme_bins", Ty::Bool, false, "Whether to map functor values outside of the [min,max] range to the lowest and highest bins, or to use the invalid division index")
}
fn binned(b: &mut Build) -> D {
    let range = [b.p.real("min_value")?, b.p.real("max_value")?];
    if range[1] <= range[0] + CLOSE {
        return Err(b
            .p
            .err("max_value", "Maximum value should be above minimum value."));
    }
    let functor = b.functor("functor")?;
    if functor.lone(&Ctx::start(), &[0.0; 3], &|_| None).is_none() {
        let text = "'functor' of a FunctorBinnedValuesDivision that reads variables or properties is not ported yet";
        return Err(mrs_core::Error::not_ported(text).at(b.p.loc_of("functor")));
    }
    Ok(Arc::new(Binned {
        mesh: b.ground()?,
        range,
        bins: b.p.uint("num_bins")?,
        functor,
        extremes: b.p.bool("assign_out_of_bounds_to_extreme_bins")?,
    }))
}

// ---- objects that show divisions ---------------------------------------------------------------

/// `MeshDivisionAux`
struct Part {
    of: Arc<dyn Division>,
    nodal: bool,
    none: f64,
}
impl Aux for Part {
    fn value(&self, c: &Ctx, q: &Qp<f64>) -> f64 {
        let g = Ground::silent(c);
        let part = match self.nodal {
            true => self.of.at(&g, q.p),
            false => self.of.of(&g, q.elem as usize),
        };
        part.map_or(self.none, |i| i as f64)
    }
}
fn p_part() -> InputParameters {
    none()
        .req(
            "mesh_division",
            Ty::Str,
            "The mesh division providing the value",
        )
        .def(
            "output_invalid_value_as",
            Ty::Int,
            -1,
            "Convert the invalid value index for output purposes",
        )
}
fn part(b: &mut Build) -> Result<Box<dyn Aux>> {
    let of = b.division("mesh_division")?;
    Ok(Box::new(Part {
        of,
        nodal: b.is_nodal(b.variable()?),
        none: b.p.int("output_invalid_value_as")? as f64,
    }))
}

fn p_count() -> InputParameters {
    none().req(
        "mesh_division",
        Ty::Str,
        "MeshDivision object to count the number of divisions/regions from",
    )
}
fn count(b: &mut Build) -> Result<Postprocessor> {
    let of = b.division("mesh_division")?;
    let f = move |c: &Ctx| Ok(of.count(&Ground::silent(c)) as f64);
    Ok(Postprocessor::General(General::Of(Box::new(f))))
}

fn p_reduction() -> InputParameters {
    crate::layered::none()
        .req(
            "reduction",
            Ty::Enum("integral average min max"),
            "Reduction operation to apply",
        )
        .req("functors", Ty::Strs, "Functors to apply the reduction on")
        .req(
            "mesh_division",
            Ty::Str,
            "Mesh division object which dictates the elements to perform the reduction with",
        )
}
/// `MeshDivisionFunctorReductionVectorPostprocessor`
fn reduction(b: &mut Build) -> Result<Postprocessor> {
    let of = b.division("mesh_division")?;
    let names = b.p.strs("functors");
    let functors: Vec<Functor> = (names.iter())
        .map(|n| b.functor_named("functors", n))
        .collect::<Result<_>>()?;
    let how = b.p.option("reduction")?;
    user(move |w, held| {
        let c = w.ctx();
        let odd = std::cell::RefCell::new(Vec::new());
        let warn = |t| odd.borrow_mut().push(t);
        let g = Ground {
            ctx: &c,
            held: c.held,
            initial: w.flag() == crate::positions::INITIAL,
            warn: &warn,
        };
        let n = of.count(&g);
        let start = match &*how {
            "MIN" => f64::MAX,
            // as upstream, the smallest positive number
            "MAX" => f64::MIN_POSITIVE,
            _ => 0.0,
        };
        let mut all = vec![vec![start; n]; functors.len()];
        let mut volumes = vec![0.0; n];
        let mut last: Option<(usize, Option<usize>)> = None;
        w.volumes(&mut |at, q, jxw| {
            let e = at.elem;
            let part = match last {
                Some((l, p)) if l == e => p,
                _ => {
                    let p = of.of(&g, e);
                    if p.is_none() {
                        let x = mrs_fe::middle(w.mesh(), e);
                        warn(format!("Spatial value sampled outside of the mesh_division specified in element: {e} of centroid (x,y,z)=({:8}, {:8}, {:8})", x[0], x[1], x[2]));
                    }
                    last = Some((e, p));
                    p
                }
            };
            let Some(i) = part else { return };
            for (all, f) in all.iter_mut().zip(&functors) {
                let v = f.value(&c, q);
                match &*how {
                    "MIN" => all[i] = all[i].min(v),
                    "MAX" => all[i] = all[i].max(v),
                    _ => all[i] += jxw * v,
                }
            }
            volumes[i] += jxw;
        })?;
        if how == "AVERAGE" {
            for all in &mut all {
                for (x, v) in all.iter_mut().zip(&volumes) {
                    *x = if v.abs() > CLOSE { *x / v } else { 0.0 };
                }
            }
        }
        for text in odd.take() {
            w.warn(&text)?;
        }
        held.columns = names.iter().cloned().zip(all).collect();
        Ok(())
    })
}

const fn d(name: &'static str, p: fn() -> InputParameters, f: fn(&mut Build) -> D) -> Class {
    Class::new(name, Base::MeshDivision, p, Builder::Division(f))
}
pub(crate) const CLASSES: &[Class] = &[
    d("CartesianGridDivision", p_cartesian, cartesian),
    d("CylindricalGridDivision", p_cylindrical, cylindrical),
    d("SphericalGridDivision", p_spherical, spherical),
    d("ExtraElementIntegerDivision", p_integer, integer),
    d("SubdomainsDivision", p_subdomains, subdomains),
    d("NestedDivision", p_nested, nested),
    d("FunctorBinnedValuesDivision", p_binned, binned),
    d("NearestPositionsDivision", p_nearest, closest),
    Class::new(
        "MeshDivisionAux",
        Base::AuxKernel,
        p_part,
        Builder::Aux(part),
    ),
    Class::new(
        "NumMeshDivisions",
        Base::Postprocessor,
        p_count,
        Builder::Postprocessor(count),
    ),
    Class::new(
        "MeshDivisionFunctorReductionVectorPostprocessor",
        Base::VectorPostprocessor,
        p_reduction,
        Builder::Postprocessor(reduction),
    ),
];

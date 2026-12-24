// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! `[Positions]`: lists of points that place sub-applications and guide transfers, ported from
//! `framework/src/positions`.

use crate::Ctx;
use crate::build::{Base, Build, Builder, Class};
use crate::functors::Functor;
use crate::layered::none;
use crate::postprocessors::{General, Postprocessor};
use crate::reporters::point;
use crate::user::{Held, Places, UserObject, World};
use mrs_core::{Error, Result};
use mrs_expr::Expr;
use mrs_mesh::{Mesh, NO_ID, Point};
use mrs_params::{InputParameters, Ty};
use serde_json::Value;
use std::sync::Arc;

type R = Result<Postprocessor>;

const VALUE: &str = "positions_1d";
const KIND: &str = "std::vector<libMesh::Point>";
/// Flag of the start of the run.
pub(crate) const INITIAL: u16 = 1;
/// Order that MOOSE uses for objects that may change.
const OFTEN: &str = "LINEAR TIMESTEP_BEGIN";

/// `Positions`
fn base(sorts: Option<bool>) -> InputParameters {
    let p = none()
        .opt(
            "initial_positions",
            Ty::Str,
            "Positions at the beginning of the simulation",
        )
        .set_default("execute_on", "NONE");
    match sorts {
        Some(s) => p.def(
            "auto_sort",
            Ty::Bool,
            s,
            "Whether Positions should be sorted by coordinates",
        ),
        None => p,
    }
}
fn shared(p: InputParameters) -> InputParameters {
    p.ignored(&["auto_broadcast"])
}

impl Places {
    /// Those for the start of the run if they are wanted and there are any.
    pub fn get(&self, initial: bool) -> &[Point] {
        match &self.first {
            Some(p) if initial => p,
            _ => &self.all,
        }
    }
}

/// Another list of points.
#[derive(Clone)]
struct Other {
    slot: usize,
    name: String,
}
impl Other {
    fn get(&self, held: &[Held], initial: bool) -> Result<Vec<Point>> {
        let places = held.get(self.slot).and_then(|h| h.places.as_ref());
        let of = places.filter(|p| p.apps.is_none() || !p.all.is_empty());
        of.map(|p| p.get(initial).to_vec())
            .ok_or_else(|| Error::input(format!("Positions '{}' is not initialized.", self.name)))
    }
}

/// What finds the points: the mesh, the results of the other objects, and the running problem
/// unless the object is just being made.
struct Now<'a> {
    mesh: &'a Mesh,
    held: &'a [Held],
    initial: bool,
    world: Option<&'a dyn World>,
}
type Find = Box<dyn Fn(&Now) -> Result<Vec<Point>> + Send + Sync>;

struct Lister {
    find: Find,
    first: Option<Other>,
    sort: bool,
    unique: bool,
    start: Held,
}
impl Lister {
    fn fill(&self, now: &Now, held: &mut Held) -> Result<()> {
        let mut all = (self.find)(now)?;
        if self.sort {
            all.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        }
        if self.unique {
            all.dedup();
        }
        // while the objects are made, the other list may be missing
        let first = self.first.as_ref().map(|o| o.get(now.held, false));
        let first = match now.world {
            Some(_) => first.transpose()?,
            None => first.and_then(Result::ok),
        };
        put(held, all, first);
        Ok(())
    }
}
impl UserObject for Lister {
    fn run(&self, w: &dyn World, held: &mut Held) -> Result<()> {
        let c = w.ctx();
        let now = Now {
            mesh: w.mesh(),
            held: c.held,
            initial: w.flag() == INITIAL,
            world: Some(w),
        };
        self.fill(&now, held)
    }
    fn start(&self) -> Held {
        self.start.clone()
    }
    fn settle(&mut self, held: &[Held]) {
        if let (Some(o), Some(p)) = (&self.first, &mut self.start.places) {
            p.first = o.get(held, false).ok();
        }
    }
}

/// Stores a list of points as the values of the object.
fn put(held: &mut Held, all: Vec<Point>, first: Option<Vec<Point>>) {
    let values: Vec<Value> = all.iter().map(|x| point(x)).collect();
    held.report(VALUE, KIND, values);
    let old = held.places.take().unwrap_or_default();
    held.places = Some(Places {
        all,
        first: first.or(old.first),
        apps: old.apps,
    });
}
impl Held {
    /// Takes over the positions of applications.
    pub fn place(&mut self, all: Vec<Point>) {
        put(self, all, None);
    }
}

/// Makes the object; `early` if its points are known before the run.
fn lister(b: &mut Build, early: bool, find: Find) -> R {
    let p = b.p;
    let first = match p.is_set("initial_positions") {
        true => Some(other(b, "initial_positions", &p.str("initial_positions")?)?),
        false => None,
    };
    let sorts = p.declares("auto_sort");
    let mut made = Lister {
        find,
        first,
        sort: !sorts && early || sorts && p.bool("auto_sort")?,
        unique: !sorts && early,
        start: Held::default(),
    };
    let mut start = Held::default();
    put(&mut start, Vec::new(), None);
    if let (true, Some(mesh)) = (early, b.env.mesh.clone()) {
        let now = Now {
            mesh: &mesh,
            held: &b.env.started,
            initial: false,
            world: None,
        };
        made.fill(&now, &mut start)?;
    }
    made.start = start;
    Ok(Postprocessor::User(Box::new(made)))
}

/// Another list that is already there, as MOOSE needs it.
fn other(b: &mut Build, param: &str, name: &str) -> Result<Other> {
    let slot = b.user_slot(name).map(|s| s.0);
    let slot = slot.ok_or_else(|| {
        b.p.err(
            param,
            format_args!("The requested Positions object '{name}' was not found."),
        )
    })?;
    Ok(Other {
        slot,
        name: name.to_string(),
    })
}
fn earlier(b: &mut Build, param: &str, name: &str, else_: &str) -> Result<Other> {
    match b.user_slot(name) {
        Some((slot, _)) if slot < b.env.started.len() => other(b, param, name),
        _ => Err(b.p.obj_err(else_)),
    }
}

// ---- given points ------------------------------------------------------------------------------

fn p_input() -> InputParameters {
    shared(base(Some(false))).req("positions", Ty::Reals, "Positions")
}
fn input(b: &mut Build) -> R {
    let x = b.p.reals("positions")?;
    if !x.len().is_multiple_of(3) {
        return Err(b.p.err("positions", "a point has three coordinates"));
    }
    let all: Vec<Point> = x.chunks(3).map(|c| [c[0], c[1], c[2]]).collect();
    lister(b, true, Box::new(move |_| Ok(all.clone())))
}

fn p_file() -> InputParameters {
    shared(base(Some(false))).req(
        "files",
        Ty::Strs,
        "Text file(s) with the positions, one per line",
    )
}
fn file(b: &mut Build) -> R {
    let mut all = Vec::new();
    for name in b.p.strs("files") {
        let text = std::fs::read_to_string(b.p.file("files", &b.env.dir, &name)).map_err(|_| {
            b.p.err("files", format_args!("Failed to open file: {name}"))
        })?;
        for line in text
            .lines()
            .map(|l| l.split('#').next().unwrap_or_default())
        {
            let words = line.split([' ', ',', '\t']).filter(|w| !w.is_empty());
            let x: Option<Vec<f64>> = words.map(|w| w.parse().ok()).collect();
            match x.as_deref() {
                Some([]) => {}
                Some(&[x, y, z]) => all.push([x, y, z]),
                _ => {
                    let text = format_args!(
                        "The positions in the file '{name}' must have 3 entries per line"
                    );
                    return Err(b.p.err("files", text));
                }
            }
        }
    }
    lister(b, true, Box::new(move |_| Ok(all.clone())))
}

// ---- the mesh ----------------------------------------------------------------------------------

/// Elements of the blocks, block by block, or all in the order of the mesh.
fn elements(mesh: &Mesh, blocks: &[i32]) -> Vec<usize> {
    if blocks.is_empty() {
        return (0..mesh.n_elems()).collect();
    }
    let of = |&b: &i32| (0..mesh.n_elems()).filter(move |&e| mesh.subdomain[e] == b);
    blocks.iter().flat_map(of).collect()
}
/// Numbers of the blocks to which the object is restricted, ascending.
fn blocks(b: &Build) -> Result<Vec<i32>> {
    let names = b.p.strs("block");
    let Some(mesh) = b.env.mesh.as_ref().filter(|_| !names.is_empty()) else {
        return Ok(Vec::new());
    };
    let mut ids = (mesh.resolve_blocks(&names)).map_err(|e| e.at(b.p.loc_of("block")))?;
    ids.sort_unstable();
    ids.dedup();
    Ok(ids)
}

fn p_centroids() -> InputParameters {
    shared(base(Some(false)))
}
fn centroids(b: &mut Build) -> R {
    let on = blocks(b)?;
    let find = move |n: &Now| {
        let of = |e| mrs_fe::middle(n.mesh, e);
        Ok(elements(n.mesh, &on).into_iter().map(of).collect())
    };
    lister(b, true, Box::new(find))
}

fn p_nodes() -> InputParameters {
    shared(base(None))
}
fn nodes(b: &mut Build) -> R {
    let on = blocks(b)?;
    let names = match b.p.is_set("boundary") {
        true => b.p.strs("boundary"),
        false => Vec::new(),
    };
    let find = move |n: &Now| {
        let mesh = n.mesh;
        let mut is = vec![false; mesh.n_nodes()];
        for e in elements(mesh, &on) {
            mesh.elem(e).iter().for_each(|&n| is[n as usize] = true);
        }
        if !names.is_empty() {
            let mut at = vec![false; mesh.n_nodes()];
            for id in mesh.resolve_boundaries(&names)? {
                let set = mesh.node_sets.get(&id).into_iter().flatten();
                set.for_each(|&n| at[n as usize] = true);
            }
            is.iter_mut().zip(at).for_each(|(i, a)| *i &= a);
        }
        Ok((0..is.len())
            .filter(|&i| is[i])
            .map(|i| mesh.nodes[i])
            .collect())
    };
    lister(b, true, Box::new(find))
}

fn p_quadrature() -> InputParameters {
    shared(base(Some(false))).only(&[("quadrature_type", "GAUSS"), ("quadrature_order", "AUTO")])
}
fn quadrature(b: &mut Build) -> R {
    let on = blocks(b)?;
    let find = move |n: &Now| {
        let mesh = n.mesh;
        // without blocks, MOOSE first makes one point at the origin for every element
        let mut all = match on.is_empty() {
            true => vec![[0.0; 3]; mesh.n_elems()],
            false => Vec::new(),
        };
        let mut g = mrs_fe::QpGeom::default();
        for e in elements(mesh, &on) {
            let t = mesh.types[e];
            let x: Vec<Point> = mesh
                .elem(e)
                .iter()
                .map(|&n| mesh.nodes[n as usize])
                .collect();
            let order = if t.is_linear() { 3 } else { 5 };
            mrs_fe::Table::volume(t, order).reinit(&x, &mut g);
            all.extend(&g.xyz);
        }
        Ok(all)
    };
    lister(b, true, Box::new(find))
}

fn p_groups() -> InputParameters {
    shared(base(Some(false)))
        .def("grouping_type", Ty::Enum("block extra_id block_and_extra_id"), "block", "Type of group of elements")
        .opt("extra_id_name", Ty::Strs, "Name(s) of the extra element ID(s) to use")
        .opt("extra_id", Ty::Str, "Specific ID(s), for each extra id name, for grouping elements. If empty, all *valid* ids will be used to bin")
}
fn groups(b: &mut Build) -> R {
    let p = b.p;
    let how = p.option("grouping_type")?;
    let restricted = blocks(b)?;
    let known: Vec<i32> = b.env.blocks.iter().map(|b| b.0).collect();
    // names of the numbers, `None` for the block, and the values that make groups
    let mut axes: Vec<(Option<String>, Vec<u64>)> = Vec::new();
    if how != "BLOCK" {
        let names = p.strs("extra_id_name");
        let mut ids = vec![Vec::new(); names.len()];
        if p.is_set("extra_id") {
            let text = p.str("extra_id")?;
            let row = |r: &str| r.split_whitespace().map(str::parse).collect();
            let rows: std::result::Result<_, _> = text.split(';').map(row).collect();
            ids = rows.map_err(|_| p.err("extra_id", format_args!("invalid numbers '{text}'")))?;
        }
        if ids.len() != names.len() {
            return Err(p.err("extra_id", "Number of extra id names and the indices to select must match. If you want all indices for an extra id, use an empty vector entry"));
        }
        for n in &names {
            if !b.env.ids.contains_key(n) {
                let text = format_args!("The mesh has no extra element integer '{n}'");
                return Err(p.err("extra_id_name", text));
            }
        }
        if names.len() > 3 + usize::from(!restricted.is_empty()) {
            return Err(p.obj_err("Positions currently supports only up to 4D storage"));
        }
        axes.extend(names.into_iter().map(Some).zip(ids));
    } else if p.is_set("extra_id_name") {
        return Err(p.err(
            "extra_id_name",
            "An extra id name was specified but elements are not grouped by extra ids",
        ));
    }
    if !restricted.is_empty() || !p.is_set("extra_id_name") {
        let on = if restricted.is_empty() {
            known
        } else {
            restricted
        };
        axes.insert(0, (None, on.into_iter().map(|b| b as u64).collect()));
    }
    let ids: Vec<Option<Arc<Vec<u64>>>> = (axes.iter())
        .map(|(n, _)| n.as_ref().and_then(|n| b.env.ids.get(n).cloned()))
        .collect();
    let mut bins: Vec<Vec<u64>> = axes.into_iter().map(|a| a.1).collect();
    for (bin, ids) in bins.iter_mut().zip(&ids) {
        if let (true, Some(ids)) = (bin.is_empty(), ids) {
            *bin = ids.iter().copied().filter(|&i| i != NO_ID).collect();
            bin.sort_unstable();
            bin.dedup();
        }
    }
    let group = move |mesh: &Mesh| {
        let n: usize = bins.iter().map(Vec::len).product();
        let mut sums = vec![([0.0; 3], 0.0); n];
        for e in 0..mesh.n_elems() {
            let mut at = Some(0);
            for (bin, ids) in bins.iter().zip(&ids) {
                let id = ids.as_ref().map_or(mesh.subdomain[e] as u64, |i| i[e]);
                // the last of equal numbers counts
                let k = bin.iter().rposition(|&b| b == id);
                at = at.zip(k).map(|(a, k): (usize, usize)| a * bin.len() + k);
            }
            if let Some(at) = at {
                let (x, v) = (mrs_fe::middle(mesh, e), mrs_fe::volume(mesh, e));
                (0..3).for_each(|k| sums[at].0[k] += v * x[k]);
                sums[at].1 += v;
            }
        }
        sums
    };
    if let Some(mesh) = b.env.mesh.clone() {
        let none = group(&mesh).iter().filter(|s| s.1.abs() < 1e-12).count();
        if none > 0 {
            b.warn(format!("{none} zero volume bins detected during group centroid position calculation. The corresponding positions will be removed from consideration."));
        }
    }
    let find = move |n: &Now| {
        let sums = group(n.mesh).into_iter().filter(|s| s.1 != 0.0);
        Ok(sums.map(|(x, v)| x.map(|x| x / v)).collect())
    };
    lister(b, true, Box::new(find))
}

// ---- other lists -------------------------------------------------------------------------------

fn p_transformed() -> InputParameters {
    shared(base(Some(false)))
        .set_default("execute_on", OFTEN)
        .req("base_positions", Ty::Str, "Positions object providing the positions to transform")
        .req("transform", Ty::Enum("TRANSLATE ROTATE_XYZ SCALE"), "The type of transformation to perform (TRANSLATE, ROTATE_XYZ, SCALE)")
        .opt("vector_value", Ty::Point, "The value to use for the transformation. When using TRANSLATE or SCALE, the xyz coordinates are applied in each direction respectively. When using ROTATE_XYZ, the values are interpreted as rotations in degrees around the X, Y and Z axis, in that order.")
}
fn transformed(b: &mut Build) -> R {
    let name = b.p.str("base_positions")?;
    let of = earlier(
        b,
        "base_positions",
        &name,
        "Base positions has not been created yet. If it exists, re-order Positions objects in the input file or implement automated construction ordering for Positions",
    )?;
    let how = b.p.option("transform")?;
    let v = b.p.point("vector_value")?;
    let change = move |x: Point| -> Point {
        match &*how {
            "ROTATE_XYZ" => (0..3).fold(x, |x, k| {
                let (s, c) = (v[k] / 90.0 * std::f64::consts::FRAC_PI_2).sin_cos();
                let (i, j) = ((k + 1) % 3, (k + 2) % 3);
                let mut y = x;
                y[i] = c * x[i] - s * x[j];
                y[j] = s * x[i] + c * x[j];
                y
            }),
            "SCALE" => std::array::from_fn(|k| x[k] * v[k]),
            _ => std::array::from_fn(|k| x[k] + v[k]),
        }
    };
    let find = move |n: &Now| {
        let all = of.get(n.held, n.initial)?;
        Ok(all.into_iter().map(&change).collect())
    };
    lister(b, true, Box::new(find))
}

fn p_distributed() -> InputParameters {
    shared(base(Some(false)))
        .set_default("execute_on", OFTEN)
        .req("positions", Ty::Strs, "Positions object. The last Positions is distributed over all the Positions prior in the vector parameter.")
}
fn distributed(b: &mut Build) -> R {
    let names = b.p.strs("positions");
    let of = (names.iter())
        .map(|n| earlier(b, "positions", n, &format!("Positions {n} has not been created yet. If it exists, re-order Positions in the input file or implement automated construction ordering")))
        .collect::<Result<Vec<_>>>()?;
    let lack = b.p.err("positions", "Positions");
    let find = move |n: &Now| {
        let mut all = vec![[0.0; 3]];
        for o in of.iter().rev() {
            let by = o.get(n.held, n.initial)?;
            if by.is_empty() {
                return Err(Error::input(format!("{lack} {} has 0 positions.", o.name)));
            }
            let n = all.len();
            all.resize(n * by.len(), [0.0; 3]);
            // upstream adds the later translations to the origin, not to the points so far
            for i in 0..n {
                for (j, t) in by.iter().enumerate() {
                    let x = &mut all[i + j * n];
                    *x = std::array::from_fn(|k| x[k] + t[k]);
                }
            }
        }
        Ok(all)
    };
    lister(b, true, Box::new(find))
}

fn p_reporter() -> InputParameters {
    shared(base(Some(false))).req(
        "reporters",
        Ty::Strs,
        "Reporter(s) containing the positions",
    )
}
fn reporter(b: &mut Build) -> R {
    let mut of = Vec::new();
    for n in b.p.strs("reporters") {
        let (object, value) = (n.rsplit_once('/')).ok_or_else(|| {
            b.p.err("reporters", format_args!("Reporter {n} does not exist."))
        })?;
        let slot = b.user_slot(object).map(|s| s.0);
        let slot = slot.ok_or_else(|| {
            b.p.err("reporters", format_args!("Reporter {n} does not exist."))
        })?;
        of.push((slot, value.to_string(), n.clone()));
    }
    let find = move |n: &Now| {
        let mut all = Vec::new();
        for (slot, value, name) in &of {
            let held = n.held.get(*slot);
            let r = held.and_then(|h| h.reported.iter().find(|r| r.name == *value));
            let bad = || Error::input(format!("Reporter {name} has no list of points."));
            let Some(r) = r else {
                // other reporters are made later
                match n.world {
                    None => continue,
                    Some(_) => return Err(bad()),
                }
            };
            for x in r.value.as_array().ok_or_else(bad)? {
                let c = |k: &str| x.get(k).and_then(Value::as_f64).ok_or_else(bad);
                all.push([c("x")?, c("y")?, c("z")?]);
            }
        }
        Ok(all)
    };
    lister(b, true, Box::new(find))
}

fn p_apps() -> InputParameters {
    shared(base(Some(false)))
        .set_default("execute_on", "INITIAL")
        .only(&[("auto_sort", "false")])
        .req("multiapps", Ty::Strs, "Name(s) of the multiapps providing the positions")
        .def("use_apps_centroid", Ty::Bool, false, "Whether to use the mesh centroid offset by the app position rather than just the position of each child app")
}
/// The points come from the applications, see `Held::place`.
struct OfApps(Held);
impl UserObject for OfApps {
    fn run(&self, _: &dyn World, _: &mut Held) -> Result<()> {
        Ok(())
    }
    fn start(&self) -> Held {
        self.0.clone()
    }
}
fn apps(b: &mut Build) -> R {
    let mut held = Held {
        places: Some(Places {
            apps: Some((b.p.strs("multiapps"), b.p.bool("use_apps_centroid")?)),
            ..Places::default()
        }),
        ..Held::default()
    };
    held.place(Vec::new());
    Ok(Postprocessor::User(Box::new(OfApps(held))))
}

// ---- functors ----------------------------------------------------------------------------------

/// Value of a functor at a point, for objects that run outside of an element loop.
fn sample(f: &Functor, w: &dyn World, x: Point) -> Result<f64> {
    let failed = std::cell::RefCell::new(None);
    let field = |v| match w.sample(v, x) {
        Ok(Some(u)) => Some(u),
        Ok(None) => {
            let text = "a functor was evaluated outside of the mesh";
            *failed.borrow_mut() = Some(Error::solve(text));
            None
        }
        Err(e) => {
            *failed.borrow_mut() = Some(e);
            None
        }
    };
    f.lone(&w.ctx(), &x, &field).ok_or_else(|| {
        let text = "this functor at single points is not ported yet";
        failed.take().unwrap_or_else(|| Error::not_ported(text))
    })
}

fn p_functor() -> InputParameters {
    shared(base(Some(false)))
        .set_default("execute_on", OFTEN)
        .req(
            "positions_functors",
            Ty::Strs,
            "Functors providing the XYZ coordinates of the positions",
        )
}
fn functor(b: &mut Build) -> R {
    let names = b.p.strs("positions_functors");
    if !names.len().is_multiple_of(3) {
        let text = "The list of functors must be divisible by three, the number of coordinates";
        return Err(b.p.err("position_functors", text));
    }
    let of = (names.iter())
        .map(|n| b.functor_named("positions_functors", n))
        .collect::<Result<Vec<_>>>()?;
    let find = move |n: &Now| {
        let x = [0.0; 3];
        let value = |f: &Functor| match n.world {
            Some(w) => sample(f, w, x),
            // variables are zero while the objects are made
            None => Ok(f.lone(&Ctx::start(), &x, &|_| Some(0.0)).unwrap_or(0.0)),
        };
        let all = of.iter().map(value).collect::<Result<Vec<_>>>()?;
        Ok(all.chunks(3).map(|c| [c[0], c[1], c[2]]).collect())
    };
    lister(b, true, Box::new(find))
}

fn never_none(b: &Build) -> Result<()> {
    match b.p.strs("execute_on").iter().any(|f| f.eq_ignore_ascii_case("NONE")) {
        true => Err(b.p.err("execute_on", "NONE execution flag not supported. Most functors (functions, variables, spatial user objects for example) are not initialized at construction.")),
        false => Ok(()),
    }
}

fn p_selection() -> InputParameters {
    shared(base(Some(false)))
        .set_default("execute_on", OFTEN)
        .req("input_positions", Ty::Strs, "Positions object(s) that will be down-selected by this object. The order of the down-selected positions is kept the same")
        .req("expression", Ty::Str, "Parsed function expression to compute the selection criterion. Note that x,y,z and t can be used in the expression without being declared as functors.")
        .def("functor_names", Ty::Strs, "", "Functors to use in the parsed expression")
        .def("functor_symbols", Ty::Strs, "", "Symbolic name to use for each functor in 'functor_names' in the parsed expression. If not provided, then the actual functor names will be used in the parsed expression.")
        .ignored(&["enable_jit", "enable_ad_cache", "enable_auto_optimize", "disable_fpoptimizer", "evalerror_behavior", "epsilon"])
}
fn selection(b: &mut Build) -> R {
    never_none(b)?;
    let p = b.p;
    let (names, symbols) = (p.strs("functor_names"), p.strs("functor_symbols"));
    if !symbols.is_empty() && symbols.len() != names.len() {
        return Err(p.err(
            "functor_symbols",
            "functor_symbols must be the same length as functor_names.",
        ));
    }
    let taken = |all: &[String]| {
        all.iter()
            .any(|n| ["x", "y", "z", "t"].contains(&n.as_str()))
    };
    if taken(&symbols) {
        return Err(p.err(
            "functor_symbols",
            "x, y, z, and t cannot be used in 'functor_symbols'.",
        ));
    }
    if taken(&names) {
        return Err(p.err("functor_names", "x, y, z, and t cannot be used in 'functor_names'. Use functor_symbols to disambiguate by using a different symbol in the expression."));
    }
    let functors = (names.iter())
        .map(|n| b.functor_named("functor_names", n))
        .collect::<Result<Vec<_>>>()?;
    let mut vars = if symbols.is_empty() { names } else { symbols };
    vars.extend(["x", "y", "z", "t"].map(String::from));
    let vars: Vec<&str> = vars.iter().map(String::as_str).collect();
    let expr = Expr::parse(&p.str("expression")?, &vars).map_err(|e| p.err("expression", e))?;
    let of = (p.strs("input_positions").iter())
        .map(|n| other(b, "input_positions", n))
        .collect::<Result<Vec<_>>>()?;
    let on = blocks(b)?;
    let find = move |n: &Now| {
        let Some(w) = n.world else {
            return Ok(Vec::new());
        };
        let mut kept = Vec::new();
        for o in &of {
            for x in o.get(n.held, n.initial)? {
                let near = w.elements_at(x);
                if near.is_empty() {
                    return Err(Error::solve(format!(
                        "No process has made a decision on whether position '(x,y,z)=({:8}, {:8}, {:8})' from Positions object '{}' should be discarded or kept during down-selection. This usually means this position is outside the mesh!",
                        x[0], x[1], x[2], o.name
                    )));
                }
                if !near
                    .iter()
                    .any(|&e| on.is_empty() || on.contains(&n.mesh.subdomain[e]))
                {
                    continue;
                }
                let mut a = functors
                    .iter()
                    .map(|f| sample(f, w, x))
                    .collect::<Result<Vec<_>>>()?;
                a.extend([x[0], x[1], x[2], w.ctx().t]);
                if expr.eval::<f64>(&a) > 0.0 {
                    kept.push(x);
                }
            }
        }
        Ok(kept)
    };
    lister(b, false, Box::new(find))
}

fn p_extrema() -> InputParameters {
    base(None)
        .set_default("execute_on", OFTEN)
        .req("functor", Ty::Str, "Functor of which the extremas are going to form the list of positions")
        .def("extrema_type", Ty::Enum("max=0 min=1 max_abs=2"), "max", "Type of extreme value to return. 'max' returns the location(s) of the maximum value(s). 'min' returns the location(s) of the minimum value(s). 'max_abs' returns the locations of the maximum(a) of the absolute value.")
        .def("num_extrema", Ty::Uint, 1, "Number of extrema to look for")
}
/// `FunctorExtremaPositions`, which also reports the values.
struct Extrema {
    of: Functor,
    /// Sign with which the largest is wanted; the absolute value if zero.
    sign: f64,
    n: usize,
    blocks: Vec<i32>,
}
impl UserObject for Extrema {
    fn run(&self, w: &dyn World, held: &mut Held) -> Result<()> {
        let mesh = w.mesh();
        let mut best: Vec<(f64, Point)> = vec![(-f64::MAX, [0.0; 3]); self.n];
        for e in elements(mesh, &self.blocks) {
            let v = sample(&self.of, w, mesh.centroid(e))?;
            let v = if self.sign == 0.0 {
                v.abs()
            } else {
                self.sign * v
            };
            if let Some(i) = best.iter().position(|b| v > b.0) {
                best.insert(i, (v, mrs_fe::middle(mesh, e)));
                best.pop();
            }
        }
        let sign = if self.sign < 0.0 { -1.0 } else { 1.0 };
        let values: Vec<f64> = best.iter().map(|b| sign * b.0).collect();
        put(held, best.into_iter().map(|b| b.1).collect(), None);
        held.report("functor_extrema", "std::vector<double>", values);
        Ok(())
    }
    fn start(&self) -> Held {
        let mut held = Held::default();
        put(&mut held, Vec::new(), None);
        held.report("functor_extrema", "std::vector<double>", Vec::<f64>::new());
        held
    }
}
fn extrema(b: &mut Build) -> R {
    let name = b.p.str("functor")?;
    if b.env.postprocessors.contains(&name) || name.parse::<f64>().is_ok() {
        return Err(b.p.err(
            "functor",
            "Postprocessors and constants do not have extrema, they are constant over the domain.",
        ));
    }
    never_none(b)?;
    let sign = match &*b.p.option("extrema_type")? {
        "MIN" | "1" => -1.0,
        "MAX_ABS" | "2" => 0.0,
        _ => 1.0,
    };
    Ok(Postprocessor::User(Box::new(Extrema {
        of: b.functor("functor")?,
        sign,
        n: b.p.uint("num_extrema")?,
        blocks: blocks(b)?,
    })))
}

fn p_count() -> InputParameters {
    none().req("positions", Ty::Str, "Positions to count the number of")
}
fn count(b: &mut Build) -> R {
    let name = b.p.str("positions")?;
    let of = other(b, "positions", &name)?;
    let f = move |c: &Ctx| Ok(of.get(c.held, c.step == 0)?.len() as f64);
    Ok(Postprocessor::General(General::Of(Box::new(f))))
}

const fn list(name: &'static str, p: fn() -> InputParameters, f: fn(&mut Build) -> R) -> Class {
    Class::new(name, Base::Positions, p, Builder::Postprocessor(f))
}
pub(crate) const CLASSES: &[Class] = &[
    list("InputPositions", p_input, input),
    list("FilePositions", p_file, file),
    list("ElementCentroidPositions", p_centroids, centroids),
    list("NodePositions", p_nodes, nodes),
    list("QuadraturePointsPositions", p_quadrature, quadrature),
    list("ElementGroupCentroidPositions", p_groups, groups),
    list("TransformedPositions", p_transformed, transformed),
    list("DistributedPositions", p_distributed, distributed),
    list("ReporterPositions", p_reporter, reporter),
    list("MultiAppPositions", p_apps, apps),
    list("FunctorPositions", p_functor, functor),
    list("ParsedDownSelectionPositions", p_selection, selection),
    list("FunctorExtremaPositions", p_extrema, extrema),
    Class::new(
        "NumPositions",
        Base::Postprocessor,
        p_count,
        Builder::Postprocessor(count),
    ),
];

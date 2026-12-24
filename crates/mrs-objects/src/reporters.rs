// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! `[Reporters]`: objects that hold named values of any type, ported from
//! `framework/src/reporters` and `test/src/reporters`.

use crate::build::{Base, Build, Builder, Class};
use crate::layered::none;
use crate::postprocessors::Postprocessor;
use crate::user::{Held, UserObject, World, user};
use crate::{Coord, Coupled, Ctx};
use mrs_core::{Error, Result};
use mrs_expr::Expr;
use mrs_params::{InputParameters, Ty};
use serde_json::{Map, Value, json};
use std::collections::{BTreeMap, BTreeSet};

type R = Result<Postprocessor>;

/// A value of a reporter: its name, its C++ type and what it is now.
#[derive(Clone, Debug)]
pub struct Reported {
    pub name: String,
    pub kind: String,
    pub value: Value,
}
impl Reported {
    fn new(name: impl Into<String>, kind: impl Into<String>, value: impl Into<Value>) -> Self {
        Self {
            name: name.into(),
            kind: kind.into(),
            value: value.into(),
        }
    }
}

impl Held {
    /// Gives a value of a reporter, which is added if the object does not have it yet.
    pub fn report(&mut self, name: &str, kind: &str, value: impl Into<Value>) {
        let value = value.into();
        match self.reported.iter_mut().find(|r| r.name == name) {
            Some(r) => r.value = value,
            None => self.reported.push(Reported::new(name, kind, value)),
        }
    }
    fn declared(reported: Vec<Reported>) -> Self {
        Self {
            reported,
            ..Self::default()
        }
    }
}

/// Reference to a value of a reporter, or to a postprocessor or a column in its place.
#[derive(Clone, Debug)]
pub struct ReporterRef {
    slot: usize,
    /// The slot is that of a postprocessor.
    single: bool,
    object: String,
    value: String,
}
impl ReporterRef {
    /// C++ type and value; `None` if the object has no such value.
    pub fn get(&self, c: &Ctx) -> Option<(String, Value)> {
        if self.single {
            return Some(("double".into(), c.pps[self.slot].into()));
        }
        let held = c.held.get(self.slot)?;
        if let Some(column) = held.column(&self.value) {
            return Some((vector("double"), column.into()));
        }
        let r = held.reported.iter().find(|r| r.name == self.value)?;
        Some((r.kind.clone(), r.value.clone()))
    }
    pub fn name(&self) -> String {
        format!("{}/{}", self.object, self.value)
    }
}

impl Build<'_> {
    /// The reporter value `object/value` that an entry of `param` names.
    pub fn reporter_named(&mut self, param: &str, name: &str) -> Result<ReporterRef> {
        let lacks =
            |p: &InputParameters| p.err(param, format_args!("Reporter {name} does not exist."));
        let Some((object, value)) = name.rsplit_once('/') else {
            return Err(lacks(self.p));
        };
        let single = value == "value" && self.env.postprocessors.iter().any(|p| p == object);
        let slot = if single {
            match self.pp_named(param, object)? {
                crate::PpRef::Slot(i) => i,
                crate::PpRef::Const(_) => return Err(lacks(self.p)),
            }
        } else {
            self.user_slot(object).ok_or_else(|| lacks(self.p))?.0
        };
        Ok(ReporterRef {
            slot,
            single,
            object: object.into(),
            value: value.into(),
        })
    }
}

/// Name of a `std::vector` of a C++ type.
fn vector(kind: &str) -> String {
    format!("std::vector<{kind}>")
}

/// A point as MOOSE writes it.
pub(crate) fn point(x: &[f64]) -> Value {
    json!({"x": x[0], "y": x[1], "z": x[2]})
}

/// Values that never change.
struct Constant(Vec<Reported>);
impl UserObject for Constant {
    fn run(&self, _: &dyn World, _: &mut Held) -> Result<()> {
        Ok(())
    }
    fn start(&self) -> Held {
        Held::declared(self.0.clone())
    }
}

/// An object that has its values from the start and changes them when it runs.
struct Starting<F>(Vec<Reported>, F);
impl<F: Fn(&dyn World, &mut Held) -> Result<()> + Send + Sync> UserObject for Starting<F> {
    fn run(&self, w: &dyn World, held: &mut Held) -> Result<()> {
        self.1(w, held)
    }
    fn start(&self) -> Held {
        Held::declared(self.0.clone())
    }
}
fn starting(
    values: Vec<Reported>,
    run: impl Fn(&dyn World, &mut Held) -> Result<()> + Send + Sync + 'static,
) -> R {
    Ok(Postprocessor::User(Box::new(Starting(values, run))))
}

// ---- constant values ---------------------------------------------------------------------------

/// Names of the parameters of a type: single values, vectors, and vectors of vectors.
struct Params {
    kind: &'static str,
    names: [&'static str; 3],
    values: [&'static str; 3],
}
macro_rules! params {
    ($prefix:literal, $kind:literal) => {
        Params {
            kind: $kind,
            names: [
                concat!($prefix, "_names"),
                concat!($prefix, "_vector_names"),
                concat!($prefix, "_vector_vector_names"),
            ],
            values: [
                concat!($prefix, "_values"),
                concat!($prefix, "_vector_values"),
                concat!($prefix, "_vector_vector_values"),
            ],
        }
    };
}
const TYPES: [Params; 5] = [
    params!("integer", "int"),
    params!("real", "double"),
    params!("string", "std::string"),
    params!("dof_id_type", "unsigned long long"),
    params!("point", "libMesh::Point"),
];

fn p_constant() -> InputParameters {
    let mut p = none();
    for t in &TYPES {
        for k in 0..3 {
            p = p.opt(t.names[k], Ty::Strs, "Names of the values.").opt(
                t.values[k],
                Ty::Str,
                "The values.",
            );
        }
    }
    p.opt("eigen_vector_name", Ty::Str, "Name of eigen_vector value.")
        .opt("eigen_vector_value", Ty::Reals, "Value of eigen_vector.")
        .opt("eigen_matrix_name", Ty::Str, "Name of eigen_matrix value.")
        .opt("eigen_matrix_value", Ty::Str, "Value of eigen_matrix.")
}

fn constant(b: &mut Build) -> R {
    let p = b.p;
    let mut out: Vec<Reported> = Vec::new();
    let one = |param: &str, kind: &str, w: &str| -> Result<Value> {
        let bad = || p.err(param, format_args!("cannot convert '{w}' to '{kind}'"));
        Ok(match kind {
            "std::string" => w.into(),
            "int" => w.parse::<i32>().map_err(|_| bad())?.into(),
            "double" => w.parse::<f64>().map_err(|_| bad())?.into(),
            _ => w.parse::<u64>().map_err(|_| bad())?.into(),
        })
    };
    let list = |param: &str, kind: &str, text: &str| -> Result<Vec<Value>> {
        if kind != "libMesh::Point" {
            let words = text.split_whitespace();
            return words.map(|w| one(param, kind, w)).collect();
        }
        let x = list_of_reals(p, param, text)?;
        if !x.len().is_multiple_of(3) {
            return Err(p.err(param, "a point has three coordinates"));
        }
        Ok(x.chunks(3).map(point).collect())
    };
    for t in &TYPES {
        for k in 0..3 {
            let (names, values) = (t.names[k], t.values[k]);
            match (p.is_set(names), p.is_set(values)) {
                (false, false) => continue,
                (true, false) => {
                    let m = format_args!("Must specify values using {values}");
                    return Err(p.err(names, m));
                }
                (false, true) => {
                    let m = format_args!("Use {names} to specify reporter names.");
                    return Err(p.err(values, m));
                }
                _ => {}
            }
            let text = p.str(values)?;
            let row = |s: &str| Ok(Value::from(list(values, t.kind, s)?));
            let all: Vec<Value> = match k {
                0 => list(values, t.kind, &text)?,
                1 => text.split(';').map(row).collect::<Result<_>>()?,
                _ => (text.split('|'))
                    .map(|s| Ok(s.split(';').map(row).collect::<Result<Vec<_>>>()?.into()))
                    .collect::<Result<_>>()?,
            };
            let given = p.strs(names);
            if given.len() != all.len() {
                return Err(p.err(values, format_args!("Number of names specified in {names} must match number of values specified in {values}")));
            }
            let kind = (0..k).fold(t.kind.to_string(), |s, _| vector(&s));
            out.extend(
                given
                    .into_iter()
                    .zip(all)
                    .map(|(n, v)| Reported::new(n, &kind, v)),
            );
        }
    }
    for (name, value, kind) in [
        (
            "eigen_vector_name",
            "eigen_vector_value",
            "Eigen::Matrix<double, -1, 1, 0, -1, 1>",
        ),
        (
            "eigen_matrix_name",
            "eigen_matrix_value",
            "Eigen::Matrix<double, -1, -1, 0, -1, -1>",
        ),
    ] {
        if p.is_set(name) != p.is_set(value) {
            let set = if p.is_set(name) { name } else { value };
            let m = format_args!("'{name}' and '{value}' must be set together.");
            return Err(p.err(set, m));
        }
        if !p.is_set(name) {
            continue;
        }
        let text = p.str(value)?;
        let rows = (text.split(';'))
            .map(|r| list_of_reals(p, value, r))
            .collect::<Result<Vec<_>>>()?;
        if rows.iter().any(|r| r.len() != rows[0].len()) {
            return Err(p.err(value, "the rows of the matrix differ in length"));
        }
        let v = match value {
            "eigen_vector_value" => rows[0].clone().into(),
            _ => json!(rows),
        };
        out.push(Reported::new(p.str(name)?, kind, v));
    }
    for (k, r) in out.iter().enumerate() {
        if out[..k].iter().any(|q| q.name == r.name) {
            return Err(p.obj_err(format_args!(
                "While declaring a Reporter value with the name \"{}\" and type \"{}\", a Reporter with the same name has already been declared.",
                r.name, r.kind
            )));
        }
    }
    Ok(Postprocessor::User(Box::new(Constant(out))))
}

fn list_of_reals(p: &InputParameters, param: &str, text: &str) -> Result<Vec<f64>> {
    let read = |w: &str| {
        w.parse()
            .map_err(|_| p.err(param, format_args!("cannot convert '{w}' to 'double'")))
    };
    text.split_whitespace().map(read).collect()
}

// ---- history -----------------------------------------------------------------------------------

fn p_accumulate() -> InputParameters {
    none()
        .req("reporters", Ty::Strs, "The reporters to accumulate.")
        .only(&[("execute_on", "INITIAL TIMESTEP_END")])
}
fn accumulate(b: &mut Build) -> R {
    let names = b.p.strs("reporters");
    let of = (names.iter())
        .map(|n| b.reporter_named("reporters", n))
        .collect::<Result<Vec<_>>>()?;
    let lack = b.p.err("reporters", "Reporter");
    user(move |w, held| {
        let c = w.ctx();
        for r in &of {
            let Some((kind, value)) = r.get(&c) else {
                let text = format!("{lack} {} does not exist.", r.name());
                return Err(Error::input(text));
            };
            let name = format!("{}:{}", r.object, r.value);
            let old = held.reported.iter().find(|r| r.name == name);
            let mut all = old.and_then(|r| r.value.as_array().cloned());
            let all = all.get_or_insert_default();
            // steps that were left out get the present value
            if all.len() <= c.step {
                all.resize(c.step + 1, value);
            } else {
                all[c.step] = value;
            }
            held.report(&name, &vector(&kind), std::mem::take(all));
        }
        Ok(())
    })
}

// ---- the run and the mesh ----------------------------------------------------------------------

const ITERATIONS: &str =
    "time timestep num_linear_iterations num_nonlinear_iterations num_fixed_point_iterations";

fn p_iterations() -> InputParameters {
    none()
        .opt("items", Ty::Multi(ITERATIONS), "The iteration information to output, if nothing is provided everything will be output.")
        .only(&[("nl_sys", "nl0")])
}
/// Words given for a parameter, in lower case; `None` if it is not set.
fn chosen(p: &InputParameters, param: &str) -> Option<Vec<String>> {
    let lower = |s: String| s.to_lowercase();
    p.is_set(param)
        .then(|| p.strs(param).into_iter().map(lower).collect())
}
fn iterations(b: &mut Build) -> R {
    let items = chosen(b.p, "items");
    let wants = move |n: &str| items.as_ref().is_none_or(|i| i.iter().any(|i| i == n));
    let kind = |n: &str| {
        if n == "time" {
            "double"
        } else {
            "unsigned int"
        }
    };
    let start = (ITERATIONS.split(' ').filter(|n| wants(n)))
        .map(|n| {
            let zero: Value = if n == "time" { 0.0.into() } else { 0.into() };
            Reported::new(n, kind(n), zero)
        })
        .collect();
    starting(start, move |w, held| {
        let c = w.ctx();
        let [.., nonlinear, linear] = w.counts();
        for r in &mut held.reported {
            r.value = match &*r.name {
                "time" => c.t.into(),
                "timestep" => c.step.into(),
                "num_linear_iterations" => linear.into(),
                "num_nonlinear_iterations" => nonlinear.into(),
                // without fixed point iterations there is always one
                _ => 1.into(),
            };
        }
        Ok(())
    })
}

const MESH_ITEMS: &str = "elems num_dofs num_dofs_nonlinear num_dofs_auxiliary num_dofs_constrained num_elements num_nodes num_local_dofs num_local_dofs_nonlinear num_local_dofs_auxiliary num_local_elements num_local_nodes local_elems local_sidesets local_subdomains sidesets subdomains";
const DOMAIN_ITEMS: &str =
    "all bounding_box elems elem_types min_volume max_volume num_elems processor_ids volume";

fn p_mesh_info() -> InputParameters {
    none()
        .opt(
            "items",
            Ty::Multi(MESH_ITEMS),
            "The iteration information to output; if not provided, everything will be output.",
        )
        .opt(
            "sideset_items",
            Ty::Multi(DOMAIN_ITEMS),
            "Items to include when outputting sideset information",
        )
        .opt(
            "subdomain_items",
            Ty::Multi(DOMAIN_ITEMS),
            "Items to include when outputting subdomain information",
        )
        .unported(&[
            "elem_items",
            "elem_qualities",
            "sideset_elem_qualities",
            "subdomain_elem_qualities",
        ])
}

fn mesh_info(b: &mut Build) -> R {
    let p = b.p;
    let Some(items) = chosen(p, "items") else {
        return Err(Error::not_ported(
            "'MeshInfo' without 'items' reports data of every element, which is not ported yet",
        )
        .at(&p.loc));
    };
    if items.iter().any(|i| i.ends_with("elems")) {
        return Err(Error::not_ported(
            "the data of every element from 'MeshInfo' is not ported yet",
        )
        .at(p.loc_of("items")));
    }
    let mut domains = Vec::new();
    for (param, word) in [
        ("sideset_items", "sidesets"),
        ("subdomain_items", "subdomains"),
    ] {
        let of = chosen(p, param).unwrap_or_default();
        if !of.is_empty() && !items.iter().any(|i| i.ends_with(word)) {
            let m = format_args!("Should not be provided without a {word} item enabled");
            return Err(p.err(param, m));
        }
        let volumes = |i: &String| i == "all" || i.ends_with("volume");
        if of.iter().any(volumes) && b.env.coord != Coord::Xyz {
            return Err(Error::not_ported(
                "volumes from 'MeshInfo' in other than Cartesian coordinates are not ported yet",
            )
            .at(p.loc_of(param)));
        }
        domains.push(of);
    }
    let kind = |i: &str| match i.trim_start_matches("local_") {
        "sidesets" => {
            "MeshInfo::InfoMap<MeshInfo::DomainInfo<short, std::pair<unsigned long long, unsigned int>>, MeshInfo::DomainInfoItems>"
        }
        "subdomains" => {
            "MeshInfo::InfoMap<MeshInfo::DomainInfo<unsigned short, unsigned long long>, MeshInfo::DomainInfoItems>"
        }
        _ => "unsigned int",
    };
    let start = (items.iter())
        .map(|i| {
            let none = if i.starts_with("num") {
                0.into()
            } else {
                Value::Null
            };
            Reported::new(i, kind(i), none)
        })
        .collect();
    starting(start, move |w, held| {
        let [nonlinear, auxiliary, ..] = w.counts();
        for r in &mut held.reported {
            // one process has everything
            r.value = match &*r.name.replace("local_", "") {
                "num_dofs" => (nonlinear + auxiliary).into(),
                "num_dofs_nonlinear" => nonlinear.into(),
                "num_dofs_auxiliary" => auxiliary.into(),
                "num_dofs_constrained" => 0.into(),
                "num_elements" => w.mesh().n_elems().into(),
                "num_nodes" => w.mesh().n_nodes().into(),
                "sidesets" => domains_of(w, true, &domains[0])?,
                _ => domains_of(w, false, &domains[1])?,
            };
        }
        Ok(())
    })
}

/// Data of all side sets or of all blocks.
fn domains_of(w: &dyn World, sides: bool, items: &[String]) -> Result<Value> {
    let mesh = w.mesh();
    let mut list: BTreeMap<i32, Vec<(u32, u8)>> = BTreeMap::new();
    if sides {
        list.clone_from(&mesh.side_sets);
    } else {
        for (e, &s) in mesh.subdomain.iter().enumerate() {
            list.entry(s).or_default().push((e as u32, 0));
        }
    }
    let wants = |n: &str| items.iter().any(|i| i == n || i == "all");
    let names = match sides {
        true => &mesh.boundary_names,
        false => &mesh.block_names,
    };
    let mut all = Vec::new();
    for (id, mut of) in list {
        of.sort_unstable();
        let mut o = Map::new();
        o.insert("id".into(), id.into());
        if let Some(n) = names.get(&id).filter(|n| !n.is_empty()) {
            o.insert("name".into(), n.as_str().into());
        }
        let nodes = |&(e, s): &(u32, u8)| -> Vec<usize> {
            let conn = mesh.elem(e as usize);
            let here = mesh.types[e as usize];
            match sides {
                true => (here.side_nodes(s as usize).iter())
                    .map(|&n| conn[n as usize] as usize)
                    .collect(),
                false => conn.iter().map(|&n| n as usize).collect(),
            }
        };
        if wants("bounding_box") {
            let (mut low, mut high) = ([f64::MAX; 3], [-f64::MAX; 3]);
            for n in of.iter().flat_map(nodes) {
                for k in 0..3 {
                    low[k] = low[k].min(mesh.nodes[n][k]);
                    high[k] = high[k].max(mesh.nodes[n][k]);
                }
            }
            o.insert(
                "bounding_box".into(),
                json!({"min": point(&low), "max": point(&high)}),
            );
        }
        if wants("elems") {
            let one = |&(e, s): &(u32, u8)| match sides {
                true => json!({"elem_id": e, "side": s}),
                false => e.into(),
            };
            o.insert("elems".into(), of.iter().map(one).collect());
        }
        if wants("elem_types") {
            let name = |&(e, s): &(u32, u8)| {
                let t = mesh.types[e as usize];
                let t = if sides { t.side_type(s as usize) } else { t };
                format!("{t:?}").to_uppercase()
            };
            let types: BTreeSet<String> = of.iter().map(name).collect();
            o.insert("elem_types".into(), types.into_iter().collect());
        }
        if wants("num_elems") {
            o.insert("num_elems".into(), of.len().into());
        }
        if wants("processor_ids") {
            o.insert("processor_ids".into(), vec![0].into());
        }
        if ["volume", "min_volume", "max_volume"]
            .iter()
            .any(|n| wants(n))
        {
            let (mut sum, mut least, mut most) = (0.0, f64::MAX, 0.0_f64);
            let mut visit = |at: &crate::Place, _: &crate::Qp<f64>, _: f64| {
                if at.qp == 0 && (sides || mesh.subdomain[at.elem] == id) {
                    sum += at.measure;
                    least = least.min(at.measure);
                    most = most.max(at.measure);
                }
            };
            match sides {
                true => w.sides_of(id, &mut visit)?,
                false => w.volumes(&mut visit)?,
            }
            for (n, v) in [("volume", sum), ("min_volume", least), ("max_volume", most)] {
                if wants(n) {
                    o.insert(n.into(), v.into());
                }
            }
        }
        all.push(Value::from(o));
    }
    Ok(all.into())
}

// ---- statistics --------------------------------------------------------------------------------

fn p_statistics() -> InputParameters {
    none()
        .req(
            "coupled_var",
            Ty::Str,
            "Coupled variable whose value is used.",
        )
        .opt("base_name", Ty::Str, "Name to append to reporters.")
}

/// Greatest, least and mean value, the integral and the count of the elements or nodes.
#[derive(Clone, Copy)]
struct Statistics {
    max: f64,
    min: f64,
    sum: f64,
    integral: f64,
    n: usize,
}
impl Statistics {
    fn new() -> Self {
        Self {
            // upstream starts from the least positive number, not from the lowest one
            max: f64::MIN_POSITIVE,
            min: f64::MAX,
            sum: 0.0,
            integral: 0.0,
            n: 0,
        }
    }
    fn add(&mut self, value: f64, volume: f64) {
        self.max = self.max.max(value);
        self.min = self.min.min(value);
        self.sum += value;
        self.integral += value * volume;
        self.n += 1;
    }
    fn report(&self, base: &str, nodal: bool, held: &mut Held) {
        for (n, v) in [
            ("max", self.max),
            ("min", self.min),
            ("average", self.sum / self.n as f64),
            ("integral", self.integral),
        ] {
            if n != "integral" || !nodal {
                held.report(&format!("{base}{n}"), "double", v);
            }
        }
        let n = if nodal { "nodes" } else { "elements" };
        held.report(&format!("{base}number_{n}"), "int", self.n);
    }
}

/// `ElementVariableStatistics` and `NodalVariableStatistics`
fn statistics(b: &mut Build, nodal: bool) -> R {
    let v: Coupled = b.coupled("coupled_var")?;
    let base = (b.p.get("base_name")).map_or(String::new(), |n| format!("{n}_"));
    let mut start = Held::default();
    let zero = Statistics {
        max: 0.0,
        min: 0.0,
        ..Statistics::new()
    };
    zero.report(&base, nodal, &mut start);
    let mean = format!("{base}average");
    for r in start.reported.iter_mut().filter(|r| r.name == mean) {
        r.value = 0.0.into();
    }
    starting(start.reported, move |w, held| {
        let mut s = Statistics::new();
        if nodal {
            w.nodes(&mut |n, q| {
                if w.at_node(v, n) {
                    s.add(q.val(v), 0.0);
                }
            });
        } else {
            let mut now: Option<(usize, f64, f64)> = None;
            w.volumes(&mut |at, q, jxw| match &mut now {
                Some((e, sum, _)) if *e == at.elem => *sum += q.val(v) * jxw,
                _ => {
                    if let Some((_, sum, volume)) = now {
                        s.add(sum / volume, volume);
                    }
                    now = Some((at.elem, q.val(v) * jxw, at.measure));
                }
            })?;
            if let Some((_, sum, volume)) = now {
                s.add(sum / volume, volume);
            }
        }
        s.report(&base, nodal, held);
        Ok(())
    })
}

fn p_extreme() -> InputParameters {
    none()
        .req("material_property", Ty::Str, "Material property for which to find the extreme. The value of this property is always reported.")
        .req("value_type", Ty::Enum("max min"), "Type of extreme value to report: 'max' reports the maximum value and 'min' reports the minimum value.")
        .opt("additional_reported_properties", Ty::Strs, "Additional material properties reported at the location of the extreme value")
}
/// `ElementExtremeMaterialPropertyReporter`
fn extreme(b: &mut Build) -> R {
    let of = b.prop("material_property")?;
    let sign = if b.p.option("value_type")? == "MAX" {
        1.0
    } else {
        -1.0
    };
    let names = b.p.strs("additional_reported_properties");
    let more = (names.iter())
        .map(|n| b.prop_named(n))
        .collect::<Result<Vec<_>>>()?;
    let values = move |v: f64, at: [f64; 3], others: &[f64]| {
        let mut all = vec![
            Reported::new("extreme_value", "double", v),
            Reported::new("coordinates", "libMesh::Point", point(&at)),
        ];
        let others = names.iter().zip(others);
        all.extend(others.map(|(n, &v)| Reported::new(n, "double", v)));
        all
    };
    let zeros = vec![0.0; more.len()];
    starting(values(0.0, [0.0; 3], &zeros), move |w, held| {
        let mut best = (-sign * f64::MAX, [0.0; 3], zeros.clone());
        w.volumes(&mut |_, q, _| {
            let v = q.prop(of);
            // the first of equal values counts
            if sign * v > sign * best.0 {
                best = (v, q.p, more.iter().map(|&p| q.prop(p)).collect());
            }
        })?;
        held.reported = values(best.0, best.1, &best.2);
        Ok(())
    })
}

// ---- parsed expressions ------------------------------------------------------------------------

fn p_expression() -> InputParameters {
    none()
        .req("expression", Ty::Str, "function expression")
        .def("name", Ty::Str, "result", "Name of output reporter.")
        .opt(
            "scalar_reporter_names",
            Ty::Strs,
            "Scalar reporter names to apply function to.",
        )
        .opt(
            "constant_names",
            Ty::Strs,
            "Vector of constants used in the parsed function (use this for kB etc.)",
        )
        .opt(
            "constant_expressions",
            Ty::Strs,
            "Vector of values for the constants in constant_names (can be an FParser expression)",
        )
        .def(
            "use_t",
            Ty::Bool,
            false,
            "Make time (t) variables available in the function expression.",
        )
}
fn p_symbols() -> InputParameters {
    p_expression().opt(
        "scalar_reporter_symbols",
        Ty::Strs,
        "Expression symbol for each scalar reporter, i.e. postprocessors",
    )
}
fn p_vector_expression() -> InputParameters {
    p_symbols()
        .opt(
            "vector_reporter_symbols",
            Ty::Strs,
            "Expression symbol for each reporter",
        )
        .req(
            "vector_reporter_names",
            Ty::Strs,
            "Reporter names to apply function to.",
        )
}
fn p_reduction() -> InputParameters {
    p_expression()
        .req(
            "vector_reporter_name",
            Ty::Str,
            "Reporter name with vector to reduce.",
        )
        .req(
            "initial_reduction_value",
            Ty::Real,
            "Value to intialize the reduction with.",
        )
}
fn p_reductions() -> InputParameters {
    p_expression()
        .req(
            "vector_of_vector_reporter_name",
            Ty::Str,
            "Reporter name with vector of vectors to reduce.",
        )
        .req(
            "initial_reduction_value",
            Ty::Real,
            "Value to intialize the reduction with.",
        )
}

/// An expression of vectors, single values and, last, the time.
struct Formula {
    expr: Expr,
    vectors: Vec<Input>,
    scalars: Vec<Input>,
    time: bool,
}
/// A reporter value that an expression uses, and the error that names it.
pub(crate) struct Input(ReporterRef, Error);
impl Input {
    pub(crate) fn new(b: &mut Build, param: &str, name: &str) -> Result<Self> {
        let of = b.reporter_named(param, name)?;
        let lack =
            format_args!("Reporter {name} does not exist or is not of the type that is needed.");
        Ok(Self(of, b.p.err(param, lack)))
    }
    fn read<T>(&self, c: &Ctx, as_type: impl Fn(&Value) -> Option<T>) -> Result<T> {
        let v = self.0.get(c).and_then(|(_, v)| as_type(&v));
        v.ok_or_else(|| self.1.clone())
    }
    pub(crate) fn vector(&self, c: &Ctx) -> Result<Vec<f64>> {
        self.read(c, reals)
    }
    pub(crate) fn points(&self, c: &Ctx) -> Result<Vec<[f64; 3]>> {
        let at = |v: &Value| Some([v["x"].as_f64()?, v["y"].as_f64()?, v["z"].as_f64()?]);
        self.read(c, |v| v.as_array()?.iter().map(at).collect())
    }
}
fn reals(v: &Value) -> Option<Vec<f64>> {
    v.as_array()?.iter().map(Value::as_f64).collect()
}

impl Formula {
    /// `vectors` is the parameter with the names of the vectors, if the class has one.
    fn new(b: &mut Build, vectors: Option<&str>, fixed: &[&str]) -> Result<Self> {
        let mut symbols: Vec<String> = fixed.iter().map(|s| s.to_string()).collect();
        let mut lists = [Vec::new(), Vec::new()];
        let scalar = b.p.declares("scalar_reporter_symbols");
        for (list, names, of) in [
            (0, vectors, "vector_reporter_symbols"),
            (1, Some("scalar_reporter_names"), "scalar_reporter_symbols"),
        ] {
            let Some(names) = names else { continue };
            let given = b.p.strs(names);
            let words = if list == 0 || scalar {
                b.p.strs(of)
            } else {
                Vec::new()
            };
            if given.len() != words.len() && b.p.is_set(names) {
                return Err(b.p.err(names, format_args!("{names} and {of} must be the same size:  Number of {names}={};  Number of {of}={}", given.len(), words.len())));
            }
            symbols.extend(words);
            for n in &given {
                lists[list].push(Input::new(b, names, n)?);
            }
        }
        let time = b.p.bool("use_t")?;
        symbols.extend(time.then(|| "t".to_string()));
        let expr = crate::materials::expression(b, "expression", &symbols)?;
        let [vectors, scalars] = lists;
        Ok(Self {
            expr,
            vectors,
            scalars,
            time,
        })
    }
    /// Arguments after the vectors.
    fn rest(&self, c: &Ctx) -> Result<Vec<f64>> {
        let mut x = (self.scalars.iter())
            .map(|s| s.read(c, Value::as_f64))
            .collect::<Result<Vec<_>>>()?;
        x.extend(self.time.then_some(c.t));
        Ok(x)
    }
}

fn parsed_scalar(b: &mut Build) -> R {
    if !b.p.is_set("scalar_reporter_names") {
        return Err(b.p.err(
            "scalar_reporter_names",
            "Required parameter when using ParsedScalarReporter.",
        ));
    }
    let f = Formula::new(b, None, &[])?;
    let name = b.p.str("name")?;
    starting(vec![Reported::new(&name, "double", 0.0)], move |w, held| {
        held.report(&name, "double", f.expr.eval(&f.rest(&w.ctx())?));
        Ok(())
    })
}

fn parsed_vector(b: &mut Build) -> R {
    let f = Formula::new(b, Some("vector_reporter_names"), &[])?;
    let names = b.p.strs("vector_reporter_names");
    let (name, kind) = (b.p.str("name")?, vector("double"));
    let differ =
        b.p.obj_err("All vectors being operated on must be the same size.");
    let start = vec![Reported::new(&name, &kind, Vec::<f64>::new())];
    starting(start, move |w, held| {
        let c = w.ctx();
        let of = (f.vectors.iter())
            .map(|v| v.vector(&c))
            .collect::<Result<Vec<_>>>()?;
        let n = of.first().map_or(0, Vec::len);
        if let Some(k) = of.iter().position(|v| v.len() != n) {
            let sizes = format!(
                "size of {} = {n}\nsize of {} = {}",
                names[0],
                names[k],
                of[k].len()
            );
            return Err(Error::input(format!("{differ}\n{sizes}")));
        }
        let rest = f.rest(&c)?;
        let at = |i: usize| {
            let x: Vec<f64> = of
                .iter()
                .map(|v| v[i])
                .chain(rest.iter().copied())
                .collect();
            f.expr.eval(&x)
        };
        held.report(&name, &kind, (0..n).map(at).collect::<Vec<f64>>());
        Ok(())
    })
}

/// `ParsedVectorRealReductionReporter`, and `ParsedVectorVectorRealReductionReporter` which
/// reduces every row over the vectors.
fn reduction(b: &mut Build, nested: bool) -> R {
    let param = if nested {
        "vector_of_vector_reporter_name"
    } else {
        "vector_reporter_name"
    };
    let symbols = ["reduction_value", "indexed_value"];
    let f = Formula::new(b, None, &symbols)?;
    let text = b.p.str("expression")?;
    if symbols.iter().any(|s| !text.contains(s)) {
        return Err(b.p.err(
            "expression",
            "Parsed function must contain the two symbols 'reduction_value' and 'indexed_value'.",
        ));
    }
    let of_name = b.p.str(param)?;
    let of = Input::new(b, param, &of_name)?;
    let first = b.p.real("initial_reduction_value")?;
    let name = b.p.str("name")?;
    let object = b.p.name.clone();
    let start = match nested {
        true => Reported::new(&name, vector("double"), Vec::<f64>::new()),
        false => Reported::new(&name, "double", 0.0),
    };
    starting(vec![start], move |w, held| {
        let c = w.ctx();
        let rest = f.rest(&c)?;
        let reduce = |v: &mut dyn Iterator<Item = f64>| {
            v.fold(first, |sum, x| {
                let mut all = vec![sum, x];
                all.extend(&rest);
                f.expr.eval(&all)
            })
        };
        if !nested {
            let v = reduce(&mut of.vector(&c)?.into_iter());
            held.report(&name, "double", v);
            return Ok(());
        }
        let all: Vec<Vec<f64>> = of.read(&c, |v| v.as_array()?.iter().map(reals).collect())?;
        let n = all.first().map_or(0, Vec::len);
        if let Some(v) = all.iter().find(|v| v.len() != n) {
            return Err(Error::input(format!(
                "{object}: Every vector in 'vector_of_vector_reporter_name={of_name}' must be the same size.\nFirst Vector size = {n}\nCurrent Vector size = {}",
                v.len()
            )));
        }
        let rows = (0..n).map(|i| reduce(&mut all.iter().map(|v| v[i])));
        held.report(&name, "", rows.collect::<Vec<f64>>());
        Ok(())
    })
}

// ---- test application --------------------------------------------------------------------------

fn p_declare() -> InputParameters {
    none()
        .def("int_name", Ty::Str, "int", "The name of the integer data")
        .unported(&["distributed_vector_name"])
}
fn declare(b: &mut Build) -> R {
    let int = b.p.str("int_name")?;
    let ids = vector("unsigned long long");
    let start = vec![
        Reported::new(&int, "int", 1980),
        Reported::new("real", "double", 0.0),
        Reported::new("vector", vector("double"), Vec::<f64>::new()),
        Reported::new("string", "std::string", ""),
        Reported::new("broadcast", "double", 0.0),
        Reported::new("scatter", "unsigned long long", 0),
        Reported::new("gather", ids, Vec::<u64>::new()),
    ];
    starting(start, move |_, held| {
        for r in &mut held.reported {
            r.value = match &*r.name {
                "real" => 1.2345.into(),
                "vector" => vec![1.0, 1.1, 1.2].into(),
                "string" => "string".into(),
                "broadcast" => 42.0.into(),
                "scatter" => 0.into(),
                "gather" => vec![0].into(),
                _ => (r.value.as_i64().unwrap_or(0) + 1).into(),
            };
        }
        Ok(())
    })
}

fn p_late() -> InputParameters {
    none().req("value", Ty::Real, "The value to report.")
}
fn late(b: &mut Build) -> R {
    let v = Reported::new("value", "double", b.p.real("value")?);
    Ok(Postprocessor::User(Box::new(Constant(vec![v]))))
}
fn p_vectors() -> InputParameters {
    none().req("name", Ty::Str, "Reporter name to create.").req(
        "vector_of_vectors",
        Ty::Str,
        "Data to put into vector of vector reporter.",
    )
}
fn vectors(b: &mut Build) -> R {
    let p = b.p;
    let rows = (p.str("vector_of_vectors")?.split(';'))
        .map(|r| list_of_reals(p, "vector_of_vectors", r))
        .collect::<Result<Vec<_>>>()?;
    let kind = vector(&vector("double"));
    let v = vec![Reported::new(p.str("name")?, kind, json!(rows))];
    Ok(Postprocessor::User(Box::new(Constant(v))))
}
fn p_get_late() -> InputParameters {
    none().req(
        "other_reporter",
        Ty::Str,
        "The reporter name that was declared in initialSetup",
    )
}
fn get_late(b: &mut Build) -> R {
    let of = b.reporter_named("other_reporter", &b.p.str("other_reporter")?)?;
    let start = vec![Reported::new("other_value", "double", 0.0)];
    starting(start, move |w, held| {
        let v = of.get(&w.ctx()).map_or(Value::Null, |v| v.1);
        held.report("other_value", "double", v);
        Ok(())
    })
}

const fn r(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> R) -> Class {
    Class::new(name, Base::Reporter, p, Builder::Postprocessor(b))
}
pub(crate) const CLASSES: &[Class] = &[
    r("ConstantReporter", p_constant, constant),
    r("AccumulateReporter", p_accumulate, accumulate),
    r("IterationInfo", p_iterations, iterations),
    r("MeshInfo", p_mesh_info, mesh_info),
    r("ElementVariableStatistics", p_statistics, |b| {
        statistics(b, false)
    }),
    r("NodalVariableStatistics", p_statistics, |b| {
        statistics(b, true)
    }),
    r("ElementExtremeMaterialPropertyReporter", p_extreme, extreme),
    r(
        "ADElementExtremeMaterialPropertyReporter",
        p_extreme,
        extreme,
    ),
    r("ParsedScalarReporter", p_symbols, parsed_scalar),
    r("ParsedVectorReporter", p_vector_expression, parsed_vector),
    r("ParsedVectorRealReductionReporter", p_reduction, |b| {
        reduction(b, false)
    }),
    r(
        "ParsedVectorVectorRealReductionReporter",
        p_reductions,
        |b| reduction(b, true),
    ),
    r("VectorOfVectorTestReporter", p_vectors, vectors),
    r("TestDeclareReporter", p_declare, declare),
    r("TestDeclareInitialSetupReporter", p_late, late),
    r(
        "TestGetReporterDeclaredInInitialSetupReporter",
        p_get_late,
        get_late,
    ),
];

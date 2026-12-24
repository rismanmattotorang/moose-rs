// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Comparison of result files with reference files, following `exodiff -m` and `csvdiff.py`.

use mrs_core::{Error, Result};
use mrs_io::Exodus;
use mrs_io::csv::Table;
use serde_json::Value;
use std::collections::HashMap;
use std::path::Path;

/// Tolerance of exodiff for one kind of variable.
#[derive(Clone, Copy, Debug)]
pub struct Tol {
    pub limit: f64,
    /// The limit applies to the difference itself and not to the relative difference.
    pub absolute: bool,
    /// Values below it are not compared.
    pub floor: f64,
    /// `use_old_floor`: the floor applies to the difference and not to the values.
    pub old_floor: bool,
}
impl Tol {
    pub const fn relative(limit: f64, floor: f64) -> Self {
        Self {
            limit,
            absolute: false,
            floor,
            old_floor: false,
        }
    }
    fn differs(&self, a: f64, b: f64) -> bool {
        if a == b {
            return false;
        }
        // stricter than exodiff, whose formula lets an infinite value match any other
        if a.is_infinite() || b.is_infinite() {
            return true;
        }
        let d = (a - b).abs();
        let small = if self.old_floor {
            d < self.floor
        } else {
            a.abs() <= self.floor && b.abs() <= self.floor
        };
        let scale = if self.absolute {
            1.0
        } else {
            a.abs().max(b.abs())
        };
        // written so that NaN counts as a difference
        !small && (d.is_nan() || d > self.limit * scale)
    }
}

/// One section of a command file: which variables are compared, and how.
#[derive(Clone, Debug)]
struct Section {
    default: Tol,
    all: bool,
    only: Vec<(String, Tol)>,
    not: Vec<String>,
}
impl Section {
    /// Tolerance of a variable, or `None` when it is left out.
    fn of(&self, name: &str) -> Option<Tol> {
        if self.not.iter().any(|n| n.eq_ignore_ascii_case(name)) {
            return None;
        }
        let named = self.only.iter().find(|(n, _)| n.eq_ignore_ascii_case(name));
        match named {
            Some((_, t)) => Some(*t),
            None if self.all || self.only.is_empty() => Some(self.default),
            None => None,
        }
    }
}

/// An exodiff command file (`custom_cmp`). A kind of variable without a section is not compared.
#[derive(Clone, Debug)]
pub struct Commands {
    time: Tol,
    global: Option<Section>,
    nodal: Option<Section>,
    element: Option<Section>,
}

/// Tolerance of the step times.
const TIME: Tol = Tol::relative(1e-6, 1e-15);

impl Commands {
    /// Reads a command file. Commands that this runner does not know are errors.
    pub fn read(path: &Path, base: Tol) -> Result<Self> {
        let text = std::fs::read_to_string(path)
            .map_err(|e| Error::io(format!("{}: {e}", path.display())))?;
        Self::parse(&text, base)
    }
    /// Sections start from the tolerances `base` of the command line, as those of exodiff do.
    fn parse(text: &str, base: Tol) -> Result<Self> {
        let mut c = Self {
            time: TIME,
            global: None,
            nodal: None,
            element: None,
        };
        let mut kind = None;
        for line in text.lines() {
            let indented = line.starts_with([' ', '\t']);
            let code = line.split('#').next().unwrap_or("").trim();
            if code.is_empty() {
                continue;
            }
            let words: Vec<&str> = code.split_whitespace().collect();
            let bad = || Error::input(format!("exodiff command '{code}' is not supported"));
            if indented {
                let k: usize = kind.ok_or_else(bad)?;
                let s = [&mut c.global, &mut c.nodal, &mut c.element][k]
                    .as_mut()
                    .ok_or_else(bad)?;
                match words[0].strip_prefix('!') {
                    Some(n) => s.not.push(n.into()),
                    None => {
                        let t = tolerance(&words[1..], s.default).ok_or_else(bad)?;
                        s.only.push((words[0].into(), t));
                    }
                }
                continue;
            }
            let upper = code.to_ascii_uppercase();
            let rest = |n: usize| words.get(n..).unwrap_or(&[]);
            kind = None;
            if upper.starts_with("COORDINATES") {
                // elements are matched by position with a tolerance of our own
                tolerance(rest(1), base).ok_or_else(bad)?;
            } else if upper.starts_with("TIME STEPS") {
                c.time = tolerance(rest(2), TIME).ok_or_else(bad)?;
            } else if let Some(k) = ["GLOBAL", "NODAL", "ELEMENT"]
                .iter()
                .position(|k| upper.starts_with(&format!("{k} VARIABLES")))
            {
                let all = rest(2)
                    .first()
                    .is_some_and(|w| w.eq_ignore_ascii_case("(all)"));
                let default = tolerance(rest(2 + usize::from(all)), base).ok_or_else(bad)?;
                let s = Section {
                    default,
                    all,
                    only: vec![],
                    not: vec![],
                };
                *[&mut c.global, &mut c.nodal, &mut c.element][k] = Some(s);
                kind = Some(k);
            } else {
                return Err(bad());
            }
        }
        Ok(c)
    }
}

/// Reads `relative 1e-6 floor 0`, keeping the values of `base` where nothing is given.
fn tolerance(words: &[&str], base: Tol) -> Option<Tol> {
    // both kinds in one line form a combined test, which no ported spec needs so far
    if words.contains(&"absolute") && words.contains(&"relative") {
        return None;
    }
    let mut t = base;
    for w in words.chunks(2) {
        let v: f64 = w.get(1)?.parse().ok()?;
        match w[0] {
            "absolute" => (t.limit, t.absolute) = (v, true),
            "relative" => (t.limit, t.absolute) = (v, false),
            "floor" => t.floor = v,
            _ => return None,
        }
    }
    Some(t)
}

/// What the exodiff tester compares.
#[derive(Clone, Debug)]
pub struct ExoOptions {
    pub tol: Tol,
    /// Match nodes and elements by position.
    pub map: bool,
    /// Only what is at the same place in both files is compared.
    pub partial: bool,
    /// Compare the last step only.
    pub last: bool,
    /// Tolerances from a command file, which replace `tol`.
    pub commands: Option<Commands>,
}

/// Result of a comparison: the differences found, empty when the files agree, and the largest
/// relative difference seen above the floor.
#[derive(Clone, Debug, Default)]
pub struct Report {
    pub messages: Vec<String>,
    pub max_rel: f64,
}
impl Report {
    fn add(&mut self, m: String) {
        // the first few tell enough
        if self.messages.len() < 8 {
            self.messages.push(m);
        }
    }
    fn check(&mut self, a: f64, b: f64, o: &Tol, what: impl Fn() -> String) {
        if !(a.abs() <= o.floor && b.abs() <= o.floor) && a != b {
            self.max_rel = self.max_rel.max((a - b).abs() / a.abs().max(b.abs()));
        }
        if o.differs(a, b) {
            self.add(format!(
                "{}: {a:.10e} ~ {b:.10e} (relative difference {:.3e})",
                what(),
                (a - b).abs() / a.abs().max(b.abs())
            ));
        }
    }
}

pub fn exodiff(gold: &Path, new: &Path, o: &ExoOptions) -> Result<Report> {
    let (a, b) = (Exodus::read(gold)?, Exodus::read(new)?);
    let mut r = Report::default();
    let n_elems = |x: &Exodus| x.blocks.iter().map(|b| b.n_elems()).sum::<usize>();
    for (what, x, y) in [
        ("dimension", a.dim, b.dim),
        ("number of nodes", a.coords[0].len(), b.coords[0].len()),
        ("number of elements", n_elems(&a), n_elems(&b)),
        ("number of blocks", a.blocks.len(), b.blocks.len()),
    ] {
        if x != y && (!o.partial || what == "dimension") {
            r.add(format!("{what}: {x} != {y}"));
        }
    }
    // without the map, blocks are matched by id; with it, exodiff does not look at blocks
    let mut block = Vec::new();
    for x in a.blocks.iter().filter(|_| !o.map && !o.partial) {
        match b.blocks.iter().position(|y| y.id == x.id) {
            Some(k) => {
                let y = &b.blocks[k];
                let same_type = {
                    let (p, q) = (x.elem_type.to_uppercase(), y.elem_type.to_uppercase());
                    p.starts_with(&q) || q.starts_with(&p)
                };
                if x.n_elems() != y.n_elems() || x.nodes_per_elem != y.nodes_per_elem || !same_type
                {
                    r.add(format!(
                        "block {}: {} {} != {} {}",
                        x.id,
                        x.n_elems(),
                        x.elem_type,
                        y.n_elems(),
                        y.elem_type
                    ));
                }
                block.push(k);
            }
            None => r.add(format!("block {} is missing", x.id)),
        }
    }
    if !r.messages.is_empty() {
        return Ok(r);
    }
    let (nodes, elems) = if o.map || o.partial {
        maps(&a, &b, o.partial)?
    } else {
        (
            (0..a.coords[0].len()).collect(),
            (0..n_elems(&a)).collect::<Vec<usize>>(),
        )
    };
    let (x, y) = (&a.results, &b.results);
    // the last steps belong together, whatever comes before them
    if x.times.len() != y.times.len() && !(o.last && !x.times.is_empty() && !y.times.is_empty()) {
        r.add(format!(
            "number of time steps: {} != {}",
            x.times.len(),
            y.times.len()
        ));
    }
    let steps: Vec<(usize, usize)> = if o.last {
        let last = |l: &[f64]| l.len().checked_sub(1);
        last(&x.times).zip(last(&y.times)).into_iter().collect()
    } else {
        (0..x.times.len().min(y.times.len()))
            .map(|s| (s, s))
            .collect()
    };
    let time = o.commands.as_ref().map_or(TIME, |c| c.time);
    for &(k, l) in &steps {
        r.check(x.times[k], y.times[l], &time, || {
            format!("time of step {}", k + 1)
        });
    }
    type Of = fn(&Commands) -> &Option<Section>;
    // tolerance of a variable; `None` leaves it out
    let tol = |of: Of, name: &str| match &o.commands {
        None => Some(o.tol),
        Some(c) => of(c).as_ref().and_then(|s| s.of(name)),
    };
    let pairs = |kind: &str, of: Of, p: &[String], q: &[String], r: &mut Report| {
        let find = |l: &[String], n: &str| l.iter().position(|m| m.eq_ignore_ascii_case(n));
        for n in q
            .iter()
            .filter(|n| find(p, n).is_none() && tol(of, n).is_some())
        {
            r.add(format!(
                "{kind} variable '{n}' is in the new file but not in the reference"
            ));
        }
        let mut out = Vec::new();
        for (i, n) in p.iter().enumerate() {
            let Some(t) = tol(of, n) else { continue };
            match find(q, n) {
                Some(j) => out.push((i, j, t)),
                None => r.add(format!("{kind} variable '{n}' is missing")),
            }
        }
        out
    };
    for (i, j, t) in pairs(
        "global",
        |c| &c.global,
        &x.global_names,
        &y.global_names,
        &mut r,
    ) {
        for &(s, z) in &steps {
            r.check(x.global[i][s], y.global[j][z], &t, || {
                format!("global {} step {}", x.global_names[i], s + 1)
            });
        }
    }
    for (i, j, t) in pairs(
        "nodal",
        |c| &c.nodal,
        &x.nodal_names,
        &y.nodal_names,
        &mut r,
    ) {
        for &(s, z) in &steps {
            let (Some(p), Some(q)) = (x.nodal[i].get(s), y.nodal[j].get(z)) else {
                r.add(format!(
                    "nodal {}: step {} is missing",
                    x.nodal_names[i],
                    s + 1
                ));
                break;
            };
            for (n, &m) in nodes.iter().enumerate().filter(|x| *x.1 != usize::MAX) {
                r.check(p[n], q[m], &t, || {
                    format!("nodal {} step {} node {}", x.nodal_names[i], s + 1, n + 1)
                });
            }
        }
    }
    for (i, j, t) in pairs(
        "element",
        |c| &c.element,
        &x.elem_names,
        &y.elem_names,
        &mut r,
    ) {
        // values by position in the file; undefined where a block does not carry the variable
        let flat = |x: &Exodus, v: usize, s: usize| -> Vec<Option<f64>> {
            let values = |b: usize| x.results.elem[v][b].get(s);
            (0..x.blocks.len())
                .flat_map(|b| (0..x.blocks[b].n_elems()).map(move |e| values(b).map(|l| l[e])))
                .collect()
        };
        for &(s, z) in &steps {
            let (p, q) = (flat(&a, i, s), flat(&b, j, z));
            for (e, &m) in elems.iter().enumerate().filter(|x| *x.1 != usize::MAX) {
                let what = || {
                    format!(
                        "element {} step {} element {}",
                        x.elem_names[i],
                        s + 1,
                        e + 1
                    )
                };
                // as exodiff, which only notes a variable that a block of one file lacks
                if let (Some(v), Some(w)) = (p[e], q[m]) {
                    r.check(v, w, &t, what);
                }
            }
        }
    }
    Ok(r)
}

/// Node and element of `b` at the position of every node and element of `a`. Elements are
/// matched by centroid, nodes inside matched elements, so that coincident nodes of
/// disconnected meshes stay apart. With `partial`, what has no counterpart gets `usize::MAX`.
fn maps(a: &Exodus, b: &Exodus, partial: bool) -> Result<(Vec<usize>, Vec<usize>)> {
    let size = (0..3)
        .flat_map(|k| a.coords[k].iter().map(|x| x.abs()))
        .fold(0.0f64, f64::max)
        .max(1e-300);
    let tol = 1e-6 * size;
    type P = [f64; 3];
    let at = |x: &Exodus, n: u32| -> P {
        std::array::from_fn(|k| x.coords[k].get(n as usize).copied().unwrap_or(0.0))
    };
    let elements = |x: &Exodus| -> Vec<(P, Vec<u32>)> {
        x.blocks
            .iter()
            .flat_map(|bl| bl.conn.chunks(bl.nodes_per_elem.max(1)))
            .map(|c| {
                let mut s = [0.0; 3];
                for &n in c {
                    let p = at(x, n);
                    (0..3).for_each(|k| s[k] += p[k] / c.len() as f64);
                }
                (s, c.to_vec())
            })
            .collect()
    };
    let near = |p: &P, q: &P| (0..3).all(|k| (p[k] - q[k]).abs() <= tol);
    let cell = |p: &P| -> [i64; 3] { std::array::from_fn(|k| (p[k] / (4.0 * tol)).floor() as i64) };
    let (ea, eb) = (elements(a), elements(b));
    let mut grid: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
    for (i, (c, _)) in eb.iter().enumerate() {
        grid.entry(cell(c)).or_default().push(i);
    }
    let missing =
        |what: &str, i: usize| Error::io(format!("no {what} at the position of {what} {}", i + 1));
    let mut elems = Vec::with_capacity(ea.len());
    let mut nodes = vec![usize::MAX; a.coords[0].len()];
    for (i, (c, conn)) in ea.iter().enumerate() {
        let k = cell(c);
        let mut found = None;
        let mut several = false;
        'search: for d in 0..27 {
            let key = [k[0] + d % 3 - 1, k[1] + d / 3 % 3 - 1, k[2] + d / 9 - 1];
            for &j in grid.get(&key).into_iter().flatten() {
                if near(c, &eb[j].0) {
                    several |= found.is_some();
                    found = Some(j);
                    if !partial {
                        break 'search;
                    }
                }
            }
        }
        // as exodiff, which takes none of several elements at one place
        if partial && (found.is_none() || several) {
            elems.push(usize::MAX);
            continue;
        }
        let j = found.ok_or_else(|| missing("element", i))?;
        elems.push(j);
        for &n in conn {
            if nodes[n as usize] == usize::MAX {
                let p = at(a, n);
                let m = eb[j].1.iter().find(|&&m| near(&p, &at(b, m)));
                if partial && m.is_none() {
                    continue;
                }
                nodes[n as usize] = *m.ok_or_else(|| missing("node", n as usize))? as usize;
            }
        }
    }
    if partial {
        return match elems.iter().all(|&j| j == usize::MAX) {
            true => Err(Error::io("the files have no element in common")),
            false => Ok((nodes, elems)),
        };
    }
    // nodes without elements
    for (n, m) in nodes
        .iter_mut()
        .enumerate()
        .filter(|(_, m)| **m == usize::MAX)
    {
        let p = at(a, n as u32);
        *m = (0..b.coords[0].len())
            .find(|&j| near(&p, &at(b, j as u32)))
            .ok_or_else(|| missing("node", n))?;
    }
    Ok((nodes, elems))
}

/// Settings of the JSONDiff tester.
#[derive(Clone, Debug)]
pub struct JsonOptions {
    pub abs_zero: f64,
    pub rel: f64,
    /// Entries whose key or text contains one of these are left out.
    pub ignore: Vec<String>,
    /// Entries whose path, as `root['key'][0]`, matches one of these are left out.
    pub ignore_paths: Vec<regex::Regex>,
}

/// Compares two JSON files as `JSONDiff.py` does with `deepdiff`.
pub fn jsondiff(gold: &Path, new: &Path, o: &JsonOptions) -> Result<Report> {
    let read = |p: &Path| -> Result<Value> {
        let fail = |e: String| Error::io(format!("{}: {e}", p.display()));
        let text = std::fs::read_to_string(p).map_err(|e| fail(e.to_string()))?;
        serde_json::from_str(&text).map_err(|e| fail(e.to_string()))
    };
    let mut r = Report::default();
    json_values(Some(&read(gold)?), Some(&read(new)?), "root", o, &mut r);
    Ok(r)
}

fn json_values(a: Option<&Value>, b: Option<&Value>, path: &str, o: &JsonOptions, r: &mut Report) {
    let named = |v: Option<&Value>| {
        (v.and_then(Value::as_str)).is_some_and(|s| o.ignore.iter().any(|i| s.contains(&**i)))
    };
    if named(a) || named(b) || o.ignore_paths.iter().any(|p| p.is_match(path)) {
        return;
    }
    let (a, b) = match (a, b) {
        (Some(a), Some(b)) => (a, b),
        (Some(_), None) => return r.messages.push(format!("{path} is missing")),
        (None, Some(_)) => return r.messages.push(format!("{path} is not in the gold file")),
        (None, None) => return,
    };
    match (a, b) {
        (Value::Object(x), Value::Object(y)) => {
            for k in x.keys().chain(y.keys().filter(|k| !x.contains_key(*k))) {
                if !o.ignore.iter().any(|i| k.contains(&**i)) {
                    json_values(x.get(k), y.get(k), &format!("{path}['{k}']"), o, r);
                }
            }
        }
        (Value::Array(x), Value::Array(y)) => {
            for i in 0..x.len().max(y.len()) {
                json_values(x.get(i), y.get(i), &format!("{path}[{i}]"), o, r);
            }
        }
        // an integer in the place of a real number is a difference
        (Value::Number(x), Value::Number(y)) if x.is_f64() && y.is_f64() => {
            let (x, y) = (
                x.as_f64().unwrap_or(f64::NAN),
                y.as_f64().unwrap_or(f64::NAN),
            );
            if x == y || x.abs() < o.abs_zero && y.abs() < o.abs_zero {
                return;
            }
            let d = (x - y).abs() / if y == 0.0 { 1.0 } else { y.abs() };
            r.max_rel = r.max_rel.max(d);
            if d.is_nan() || d > o.rel {
                r.messages.push(format!("{path}: {x} != {y}"));
            }
        }
        _ if a != b => r.messages.push(format!("{path}: {a} != {b}")),
        _ => {}
    }
}

/// Tolerances of the csvdiff tester.
#[derive(Clone, Debug, Default)]
pub struct CsvOptions {
    pub abs_zero: f64,
    pub abs: f64,
    pub rel: f64,
    pub ignore: Vec<String>,
    /// column -> (abs_zero, abs, rel)
    pub custom: HashMap<String, (f64, f64, f64)>,
}

pub fn csvdiff(gold: &Path, new: &Path, o: &CsvOptions) -> Result<Report> {
    Ok(tables(&Table::read(gold)?, &Table::read(new)?, o))
}

fn tables(a: &Table, b: &Table, o: &CsvOptions) -> Report {
    let mut r = Report::default();
    let skip = |n: &String| o.ignore.contains(n);
    for (x, y, which) in [(a, b, "new"), (b, a, "reference")] {
        for h in x
            .header
            .iter()
            .filter(|h| !y.header.contains(h) && !skip(h))
        {
            r.add(format!("column '{h}' is missing in the {which} file"));
        }
    }
    if !r.messages.is_empty() {
        return r;
    }
    for (h, u) in a.header.iter().zip(&a.columns).filter(|(h, _)| !skip(h)) {
        let Some(k) = b.header.iter().position(|g| g == h) else {
            continue;
        };
        let v = &b.columns[k];
        if u.len() != v.len() {
            r.add(format!(
                "column '{h}' has {} rows, expected {}",
                v.len(),
                u.len()
            ));
            break;
        }
        let (zero, abs, rel) = o
            .custom
            .get(h)
            .copied()
            .unwrap_or((o.abs_zero, o.abs, o.rel));
        for (row, (&p, &q)) in u.iter().zip(v).enumerate() {
            if !p.is_finite() || !q.is_finite() {
                r.add(format!("column '{h}' has NaN/Inf value(s)"));
                break;
            }
            if p.abs() <= zero && q.abs() <= zero || p == q {
                continue;
            }
            let d = (p - q).abs();
            let rd = d / p.abs().max(q.abs());
            r.max_rel = r.max_rel.max(rd);
            if rd > rel && d > abs {
                r.add(format!(
                    "column '{h}' row {row}: {p:.10e} vs. {q:.10e} (relative difference {rd:.3e})"
                ));
                break;
            }
        }
    }
    r
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tolerance_rules() {
        let o = Tol::relative(5.5e-6, 1e-10);
        assert!(!o.differs(1.0, 1.000005) && o.differs(1.0, 1.00001));
        assert!(!o.differs(9e-11, -9e-11) && o.differs(1.1e-10, 0.0));
        assert!(o.differs(f64::NAN, 1.0) && o.differs(1.0, f64::NAN));
        let old = Tol {
            old_floor: true,
            ..Tol::relative(1e-9, 1e-10)
        };
        assert!(!old.differs(1e-5, 1.00001e-5));
        assert!(o.differs(f64::INFINITY, 1.0) && o.differs(0.0, f64::NEG_INFINITY));
        assert!(!o.differs(f64::INFINITY, f64::INFINITY));
    }

    #[test]
    fn command_files() {
        let c = Commands::parse(
            "TIME STEPS relative 1e-3 floor 0\n# note\nNODAL VARIABLES relative 1e-6 floor 0.0\n\tu # min\n\tv relative 1e-2 floor 1e-8\nELEMENT VARIABLES (all) absolute 0.5\n\t!side\n",
            Tol::relative(1e-6, 1e-10),
        )
        .unwrap();
        let n = c.nodal.as_ref().unwrap();
        assert!(n.of("U").unwrap().differs(1.0, 1.001) && n.of("w").is_none());
        assert!(!n.of("v").unwrap().differs(1.0, 1.001));
        let e = c.element.as_ref().unwrap();
        assert!(e.of("side").is_none() && !e.of("p").unwrap().differs(1.0, 1.4));
        assert!(!e.of("p").unwrap().differs(1e-11, -1e-11));
        assert!(n.of("u").unwrap().differs(1e-11, -1e-11));
        assert!(c.global.is_none());
        assert!(Commands::parse("EXCLUDE TIMES 2", Tol::relative(1e-6, 0.0)).is_err());
    }

    #[test]
    fn json_rules() {
        let o = JsonOptions {
            abs_zero: 1e-10,
            rel: 1e-3,
            ignore: vec!["app_name".into()],
            ignore_paths: vec![regex::Regex::new(r"root\['r'\]\['.*'\]\['type'\]").unwrap()],
        };
        let differ = |a: &str, b: &str| {
            let read = |s: &str| serde_json::from_str::<Value>(s).unwrap();
            let mut r = Report::default();
            json_values(Some(&read(a)), Some(&read(b)), "root", &o, &mut r);
            r.messages.len()
        };
        let gold = r#"{"app_name": "x", "r": {"a": {"type": "T"}}, "t": [1.0, "s", null, 3]}"#;
        assert_eq!(differ(gold, gold), 0);
        // left out: the name of the program, also when it is missing, and the types
        let same = r#"{"r": {"a": {"type": "U"}}, "t": [1.0005, "s", null, 3]}"#;
        assert_eq!(differ(gold, same), 0);
        for (bad, n) in [
            (r#"{"r": {"a": {}}, "t": [1.01, "s", null, 3]}"#, 1),
            (r#"{"r": {"a": {}}, "t": [1.0, "q", 0, 3]}"#, 2),
            (r#"{"r": {"a": {}}, "t": [1, "s", null, 3.0]}"#, 2),
            (r#"{"r": {"a": {}}, "t": [1.0, "s", null]}"#, 1),
            (
                r#"{"r": {"a": {}, "b": 1}, "t": [1.0, "s", null, 3, 4]}"#,
                2,
            ),
        ] {
            assert_eq!(differ(gold, bad), n, "{bad}");
        }
        assert_eq!(differ("[1e-11, 0.0]", "[-1e-11, 1e-9]"), 1);
    }

    #[test]
    fn csv_rules() {
        let t = |s: &str| Table::parse(s).unwrap();
        let o = CsvOptions {
            abs_zero: 1e-10,
            abs: 0.0,
            rel: 1e-3,
            ..CsvOptions::default()
        };
        let a = t("time,u\n0,1\n1,2\n");
        assert!(
            tables(&a, &t("time,u\n0,1\n1,2.001\n"), &o)
                .messages
                .is_empty()
        );
        assert_eq!(tables(&a, &t("time,u\n0,1\n1,2.1\n"), &o).messages.len(), 1);
        assert_eq!(tables(&a, &t("time,v\n0,1\n1,2\n"), &o).messages.len(), 2);
        assert_eq!(tables(&a, &t("time,u\n0,1\n"), &o).messages.len(), 1);
        let ign = CsvOptions {
            ignore: vec!["u".into()],
            ..o.clone()
        };
        assert!(
            tables(&a, &t("time,u\n0,1\n1,9\n"), &ign)
                .messages
                .is_empty()
        );
        let custom = CsvOptions {
            custom: [("u".to_string(), (0.0, 0.0, 0.5))].into(),
            ..o
        };
        assert!(
            tables(&a, &t("time,u\n0,1\n1,3\n"), &custom)
                .messages
                .is_empty()
        );
        assert!(
            !tables(&a, &t("time,u\n0,1\n1,nan\n"), &custom)
                .messages
                .is_empty()
        );
    }
}

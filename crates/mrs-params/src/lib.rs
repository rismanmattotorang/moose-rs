// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Declared parameters of MOOSE objects: the schema, the values read from an input file, and the
//! table of upstream object names used to tell "unknown" from "not ported yet".
//!
//! Values are kept as text together with the place they were written. Each parameter is checked
//! against its declared type when the block is read, so typed getters only fail on programming
//! errors, and every error message can point at the input line.
#![forbid(unsafe_code)]

use mrs_core::{Error, Loc, Result};
use mrs_hit::Node;
use std::collections::BTreeMap;

/// Type of a parameter value.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Ty {
    Real,
    Int,
    /// Non-negative integer.
    Uint,
    Bool,
    Str,
    /// One of the listed words, case-insensitive.
    Enum(&'static str),
    /// Any number of the listed words.
    Multi(&'static str),
    Reals,
    Ints,
    Bools,
    Strs,
    /// Three numbers.
    Point,
}

/// Declaration of one parameter.
#[derive(Clone, Debug)]
pub struct Param {
    pub name: &'static str,
    pub ty: Ty,
    pub default: Option<String>,
    pub required: bool,
    pub doc: &'static str,
    /// Upstream has the parameter, moose-rs rejects any value but the default.
    pub unported: bool,
    /// Upstream uses the parameter, moose-rs accepts only its default.
    pub fixed: bool,
    /// Accepted without any effect.
    pub inert: bool,
    /// Condition on the value, such as `period_x>0`.
    pub range: Option<&'static str>,
}

/// The parameters of one object: declarations and values.
#[derive(Clone, Debug, Default)]
pub struct InputParameters {
    /// Registered class name, such as `CoefDiffusion`.
    pub class: String,
    /// Name of the block in the input file.
    pub name: String,
    /// Path of the block, such as `Kernels/diff`.
    pub path: String,
    pub loc: Loc,
    decls: Vec<Param>,
    /// Old names of parameters, and their present names.
    renamed: Vec<(&'static str, &'static str)>,
    private: Vec<&'static str>,
    /// Defaults for parameters of the base class, which [`Self::plus`] applies.
    defaults: Vec<(String, String)>,
    values: BTreeMap<String, (String, Loc)>,
}

impl InputParameters {
    pub fn new() -> Self {
        Self::default()
    }

    // ---- declaration ----------------------------------------------------------------------

    fn push(mut self, p: Param) -> Self {
        match self.decls.iter_mut().find(|d| d.name == p.name) {
            Some(d) => *d = p,
            None => self.decls.push(p),
        }
        self
    }
    fn make(name: &'static str, ty: Ty, default: Option<String>, doc: &'static str) -> Param {
        Param {
            name,
            ty,
            default,
            required: false,
            doc,
            unported: false,
            fixed: false,
            inert: false,
            range: None,
        }
    }
    /// A parameter that must be given.
    pub fn req(self, name: &'static str, ty: Ty, doc: &'static str) -> Self {
        self.push(Param {
            required: true,
            ..Self::make(name, ty, None, doc)
        })
    }
    /// A parameter without a default.
    pub fn opt(self, name: &'static str, ty: Ty, doc: &'static str) -> Self {
        self.push(Self::make(name, ty, None, doc))
    }
    /// A parameter with a default.
    pub fn def(
        self,
        name: &'static str,
        ty: Ty,
        default: impl ToString,
        doc: &'static str,
    ) -> Self {
        self.push(Self::make(name, ty, Some(default.to_string()), doc))
    }
    /// Parameters that exist upstream but have no effect here; using one is an error (N-10).
    pub fn unported(mut self, names: &[&'static str]) -> Self {
        for n in names {
            self = self.push(Param {
                unported: true,
                ..Self::make(n, Ty::Str, None, "Not ported yet.")
            });
        }
        self
    }
    /// Parameters that are accepted and deliberately have no effect.
    pub fn ignored(mut self, names: &[&'static str]) -> Self {
        for n in names {
            self = self.push(Param {
                inert: true,
                ..Self::make(n, Ty::Str, None, "Accepted, no effect in moose-rs.")
            });
        }
        self
    }
    /// Parameters that change results upstream and of which only the default is ported.
    pub fn only(mut self, params: &[(&'static str, &'static str)]) -> Self {
        for (n, v) in params {
            self = self.push(Param {
                fixed: true,
                ..Self::make(
                    n,
                    Ty::Str,
                    Some(v.to_string()),
                    "Only the default is ported.",
                )
            });
        }
        self
    }
    /// A parameter that upstream sets itself and refuses in the input (`suppressParameter`).
    pub fn private(mut self, name: &'static str) -> Self {
        self.private.push(name);
        self
    }
    pub fn is_private(&self, name: &str) -> bool {
        self.private.contains(&name)
    }
    /// An old name under which a parameter is still accepted.
    pub fn renamed(mut self, old: &'static str, new: &'static str) -> Self {
        self.renamed.push((old, new));
        self
    }
    fn present_name<'b>(&self, name: &'b str) -> &'b str {
        let found = self.renamed.iter().find(|r| r.0 == name);
        found.map_or(name, |r| r.1)
    }
    /// Restricts the value of a parameter declared before.
    pub fn range(mut self, name: &str, condition: &'static str) -> Self {
        if let Some(d) = self.decls.iter_mut().find(|d| d.name == name) {
            d.range = Some(condition);
        }
        self
    }
    /// Changes the default of a parameter declared before.
    pub fn set_default(mut self, name: &str, v: impl ToString) -> Self {
        if let Some(d) = self.decls.iter_mut().find(|d| d.name == name) {
            d.default = Some(v.to_string());
            d.required = false;
        } else {
            self.defaults.push((name.to_string(), v.to_string()));
        }
        self
    }
    /// Adds the declarations of `other`.
    pub fn plus(mut self, other: Self) -> Self {
        for d in other.decls {
            self = self.push(d);
        }
        self.renamed.extend(other.renamed);
        for (name, v) in other.defaults {
            self = self.set_default(&name, v);
        }
        self
    }
    /// Adapts the parameters that a base class declares for all its classes to what MOOSE has
    /// for this one: some do not exist, and `boundary` is required for some.
    pub fn as_upstream(mut self) -> Self {
        const SHARED: [&str; 6] = [
            "block",
            "boundary",
            "drop_duplicate_points",
            "implicit",
            "seed",
            "use_displaced_mesh",
        ];
        if let Some(up) = upstream_params(&self.class) {
            let has = |n: &str| up.iter().any(|u| u.trim_end_matches(MARKS) == n);
            self.decls
                .retain(|d| !SHARED.contains(&d.name) || has(d.name));
            if up.contains(&"boundary!") {
                let b = self.decls.iter_mut().filter(|d| d.name == "boundary");
                b.for_each(|d| d.required = true);
            }
        }
        self
    }
    /// Names of the parameters through which the object may be steered during the run.
    pub fn controllables(&self) -> Vec<&'static str> {
        let up = upstream_params(&self.class).unwrap_or_default();
        let up = up.into_iter().filter(|u| u.ends_with('~'));
        up.map(|u| u.trim_end_matches(MARKS))
            .filter(|n| self.declares(n))
            .collect()
    }
    pub fn decls(&self) -> &[Param] {
        &self.decls
    }
    pub fn declares(&self, name: &str) -> bool {
        let name = self.present_name(name);
        self.decls.iter().any(|d| d.name == name)
    }

    // ---- reading ---------------------------------------------------------------------------

    /// Assigns and checks one value.
    pub fn set(&mut self, name: &str, value: &str, loc: &Loc) -> Result<()> {
        let name = self.present_name(name);
        let Some(d) = self.decls.iter().find(|d| d.name == name) else {
            return Err(self.unused(name, loc));
        };
        if d.unported {
            return Err(Error::not_ported(format!(
                "parameter '{}/{name}' of '{}' is not ported yet",
                self.path, self.class
            ))
            .at(loc));
        }
        if let Some(v) = d.default.as_deref().filter(|v| d.fixed && !same(v, value)) {
            return Err(Error::not_ported(format!(
                "'{}/{name} = {}' of '{}' is not ported yet, only '{v}' is",
                self.path,
                value.trim(),
                self.class
            ))
            .at(loc));
        }
        check(d, value).map_err(|m| {
            let text = match m.contains(PATH) {
                true => m.replacen(PATH, &format!("parameter {}/{name}", self.path), 1),
                false => format!("invalid value for '{}/{name}': {m}", self.path),
            };
            Error::input(text).at(loc)
        })?;
        self.values
            .insert(name.to_string(), (value.to_string(), loc.clone()));
        Ok(())
    }

    /// Error about a parameter that is not declared.
    pub fn unused(&self, name: &str, loc: &Loc) -> Error {
        if self.is_private(name) {
            let text = format!(
                "parameter '{}/{name}' is private and cannot be set",
                self.path
            );
            return Error::input(text).at(loc);
        }
        let known = upstream_params(&self.class).unwrap_or_default();
        if known.iter().any(|u| u.trim_end_matches(MARKS) == name) {
            return Error::not_ported(format!(
                "parameter '{}/{name}' of '{}' is not ported yet",
                self.path, self.class
            ))
            .at(loc);
        }
        let near = self
            .decls
            .iter()
            .map(|d| (distance(d.name, name), d.name))
            .min()
            .filter(|&(d, _)| d <= 2)
            .map(|(_, n)| format!("; did you mean '{n}'?"))
            .unwrap_or_default();
        Error::input(format!("unused parameter '{}/{name}'{near}", self.path)).at(loc)
    }

    /// Reads the fields of a block, then fills parameters that were not given from
    /// `[GlobalParams]`, and finally checks that nothing required is missing.
    pub fn read(&mut self, block: &Node, path: &str, globals: Option<&Node>) -> Result<()> {
        self.path = path.to_string();
        self.name = block.name().to_string();
        self.loc = block.loc.clone();
        for f in block.fields() {
            let n = f.name();
            if matches!(n, "type" | "active" | "inactive") && !self.declares(n) {
                continue;
            }
            self.set(n, &f.text().unwrap_or_default(), &f.loc)?;
        }
        for f in globals.iter().flat_map(|g| g.fields()) {
            let n = self.present_name(f.name());
            if self.declares(n) && !self.values.contains_key(n) {
                self.set(f.name(), &f.text().unwrap_or_default(), &f.loc)?;
            }
        }
        let missing: Vec<String> = self
            .decls
            .iter()
            .filter(|d| d.required && !self.values.contains_key(d.name))
            .map(|d| {
                let hint = if d.name == "variable" {
                    "\nDid you forget to set 'variable'?"
                } else {
                    ""
                };
                format!(
                    "missing required parameter '{path}/{}'\n\tDoc String: \"{}\"{hint}",
                    d.name, d.doc
                )
            })
            .collect();
        if missing.is_empty() {
            Ok(())
        } else {
            Err(Error::input(missing.join("\n")).at(&self.loc))
        }
    }

    // ---- access ----------------------------------------------------------------------------

    /// True when the value comes from the user rather than from the default.
    pub fn is_set(&self, name: &str) -> bool {
        self.values.contains_key(name)
    }
    /// Text of the value or default, if either exists.
    pub fn get(&self, name: &str) -> Option<&str> {
        if let Some((v, _)) = self.values.get(name) {
            return Some(v);
        }
        self.decls
            .iter()
            .find(|d| d.name == name)
            .and_then(|d| d.default.as_deref())
    }
    pub fn loc_of(&self, name: &str) -> &Loc {
        self.values.get(name).map_or(&self.loc, |(_, l)| l)
    }
    /// The file `name` that a parameter gives: relative to the input file with the parameter, which
    /// may be an included one, or to `dir` if the command line gives it.
    pub fn file(&self, param: &str, dir: &std::path::Path, name: &str) -> std::path::PathBuf {
        let input = std::path::Path::new(&*self.loc_of(param).file);
        let own = input.parent().filter(|d| !d.as_os_str().is_empty());
        own.unwrap_or(dir).join(name)
    }
    /// Error about a parameter, located where the user wrote it.
    pub fn err(&self, name: &str, msg: impl std::fmt::Display) -> Error {
        let loc = self.loc_of(name);
        let path = &self.path;
        // upstream names no place for what the command line gives
        let text = if &*loc.file == "CLI_ARGS" {
            format!("{path}/{name}: {msg}")
        } else {
            format!("({path}/{name}): {msg}")
        };
        Error::input(text).at(loc)
    }
    /// Error about the object as a whole.
    pub fn obj_err(&self, msg: impl std::fmt::Display) -> Error {
        Error::input(format!(
            "The following error occurred in the object \"{}\", of type \"{}\".\n{msg}",
            self.name, self.class
        ))
        .at(&self.loc)
    }
    fn need(&self, name: &str) -> Result<&str> {
        self.get(name)
            .ok_or_else(|| self.err(name, "parameter has no value"))
    }
    fn parse<T>(&self, name: &str, f: impl Fn(&str) -> Option<T>) -> Result<T> {
        let v = self.need(name)?;
        f(v).ok_or_else(|| self.err(name, format_args!("cannot convert '{v}'")))
    }
    pub fn str(&self, name: &str) -> Result<String> {
        self.need(name).map(|s| s.trim().to_string())
    }
    pub fn real(&self, name: &str) -> Result<f64> {
        self.parse(name, to_real)
    }
    pub fn opt_real(&self, name: &str) -> Result<Option<f64>> {
        self.get(name).map(|_| self.real(name)).transpose()
    }
    pub fn int(&self, name: &str) -> Result<i64> {
        self.parse(name, |s| s.trim().parse().ok())
    }
    pub fn uint(&self, name: &str) -> Result<usize> {
        self.parse(name, |s| to_uint(s).map(|v| v as usize))
    }
    pub fn bool(&self, name: &str) -> Result<bool> {
        self.parse(name, |s| mrs_hit::to_bool(s.trim()))
    }
    /// Upper-case option of an enumeration.
    pub fn option(&self, name: &str) -> Result<String> {
        self.str(name).map(|s| s.to_ascii_uppercase())
    }
    /// White-space separated words; empty when the parameter has no value.
    pub fn strs(&self, name: &str) -> Vec<String> {
        self.get(name).map(words).unwrap_or_default()
    }
    pub fn reals(&self, name: &str) -> Result<Vec<f64>> {
        if self.get(name).is_none() {
            return Ok(Vec::new());
        }
        self.parse(name, |s| words(s).iter().map(|w| to_real(w)).collect())
    }
    pub fn ints(&self, name: &str) -> Result<Vec<i64>> {
        if self.get(name).is_none() {
            return Ok(Vec::new());
        }
        self.parse(name, |s| words(s).iter().map(|w| w.parse().ok()).collect())
    }
    pub fn point(&self, name: &str) -> Result<[f64; 3]> {
        self.parse(name, to_point)
    }
}

/// White-space separated words of a value.
pub fn words(s: &str) -> Vec<String> {
    s.split_whitespace().map(str::to_string).collect()
}

fn to_real(s: &str) -> Option<f64> {
    let s = s.trim();
    // Rust accepts "inf", "nan" and "infinity"; so does MOOSE
    s.parse().ok()
}

/// A count; MOOSE also takes a real number with a whole value.
fn to_uint(s: &str) -> Option<u32> {
    let s = s.trim();
    let whole = |v: &f64| v.fract() == 0.0 && (0.0..=f64::from(u32::MAX)).contains(v);
    s.parse()
        .ok()
        .or_else(|| to_real(s).filter(whole).map(|v| v as u32))
}

fn to_point(s: &str) -> Option<[f64; 3]> {
    let v: Vec<f64> = s.split_whitespace().map(to_real).collect::<Option<_>>()?;
    v.try_into().ok()
}

/// Stands for the parameter in the messages of [`in_range`].
const PATH: &str = "{path}";

/// Checks the condition on a value or on every component of a vector `v`, whose components and
/// size the condition may name as `v_0` and `v_size`.
fn in_range(d: &Param, cond: &str, v: &str) -> std::result::Result<(), String> {
    // upstream checks numbers only, not lists of names, which may be numbers too
    if matches!(d.ty, Ty::Str | Ty::Strs) {
        return Ok(());
    }
    let numbers: Option<Vec<f64>> = v.split_whitespace().map(to_real).collect();
    let Some(x) = numbers else { return Ok(()) };
    let bad = |e: mrs_expr::ExprError| e.to_string();
    if !matches!(d.ty, Ty::Reals | Ty::Ints) {
        let e = mrs_expr::Expr::parse(cond, &[d.name]).map_err(bad)?;
        return match x[..] {
            [x] if e.exact().eval(&[x]) == 0.0 => Err(format!(
                "Range check failed for {PATH}; expression = '{cond}', value = {x}"
            )),
            _ => Ok(()),
        };
    }
    let e = mrs_expr::Expr::parse_deduce(cond, &[])
        .map_err(bad)?
        .exact();
    let each = e.vars().iter().any(|n| n == d.name);
    if each && x.is_empty() {
        return Err(format!(
            "Range checking empty vector {PATH}; expression = '{cond}'"
        ));
    }
    for i in 0..if each { x.len() } else { 1 } {
        let mut at = Vec::new();
        for n in e.vars() {
            let part = n.strip_prefix(d.name).unwrap_or_default();
            at.push(match part.strip_prefix('_') {
                None => x[i],
                Some("size") => x.len() as f64,
                Some(k) => {
                    let known = k.parse().ok().and_then(|k: usize| x.get(k));
                    *known.ok_or_else(|| {
                        format!(
                            "Error parsing expression '{cond}' for {PATH}; out of range variable '{n}'"
                        )
                    })?
                }
            });
        }
        if e.eval(&at) == 0.0 {
            let which = match each {
                true => format!(", component {i}"),
                false => String::new(),
            };
            return Err(format!(
                "Range check failed for {PATH}; expression = '{cond}'{which}"
            ));
        }
    }
    Ok(())
}

fn check(d: &Param, v: &str) -> std::result::Result<(), String> {
    let all = |f: &dyn Fn(&str) -> bool| v.split_whitespace().all(f);
    let in_list = |list: &str, w: &str| {
        list.split_whitespace()
            .any(|o| o.split('=').next().unwrap_or(o).eq_ignore_ascii_case(w))
    };
    let bad_enum = |list: &str, w: &str| {
        format!(
            "Invalid option \"{w}\" in MooseEnum. Valid options (not case-sensitive) are \"{}\".",
            (list.split_whitespace())
                .map(|o| o.split('=').next().unwrap_or(o))
                .collect::<Vec<_>>()
                .join(" ")
        )
    };
    let ok = match d.ty {
        Ty::Real => to_real(v).is_some(),
        Ty::Int => v.trim().parse::<i64>().is_ok(),
        Ty::Uint => to_uint(v).is_some(),
        Ty::Bool => mrs_hit::to_bool(v.trim()).is_some(),
        Ty::Str | Ty::Strs => true,
        Ty::Reals => all(&|w| to_real(w).is_some()),
        Ty::Ints => all(&|w| w.parse::<i64>().is_ok()),
        Ty::Bools => all(&|w| mrs_hit::to_bool(w).is_some()),
        Ty::Point => to_point(v).is_some(),
        Ty::Enum(list) => {
            if !in_list(list, v.trim()) {
                return Err(bad_enum(list, v.trim()));
            }
            true
        }
        Ty::Multi(list) => {
            if let Some(w) = v.split_whitespace().find(|w| !in_list(list, w)) {
                return Err(bad_enum(list, w));
            }
            true
        }
    };
    if !ok {
        return Err(format!("'{v}' is not a valid {:?}", d.ty));
    }
    d.range.map_or(Ok(()), |cond| in_range(d, cond, v))
}

/// Equal as words, booleans or numbers.
fn same(a: &str, b: &str) -> bool {
    let (a, b) = (a.trim(), b.trim());
    let bools = mrs_hit::to_bool(a).zip(mrs_hit::to_bool(b));
    a.eq_ignore_ascii_case(b)
        || bools.is_some_and(|(a, b)| a == b)
        || to_real(a).zip(to_real(b)).is_some_and(|(a, b)| a == b)
}

/// Edit distance, for suggestions.
fn distance(a: &str, b: &str) -> usize {
    let b: Vec<char> = b.chars().collect();
    let mut row: Vec<usize> = (0..=b.len()).collect();
    for (i, ca) in a.chars().enumerate() {
        let mut prev = row[0];
        row[0] = i + 1;
        for j in 0..b.len() {
            let sub = prev + usize::from(ca != b[j]);
            prev = row[j + 1];
            row[j + 1] = sub.min(prev + 1).min(row[j] + 1);
        }
    }
    row[b.len()]
}

/// Marks after the names in the table of upstream parameters.
const MARKS: [char; 2] = ['!', '~'];

/// Parameters that MOOSE declares for a ported class; a `!` marks the required ones and a `~`
/// those that a control may change.
fn upstream_params(class: &str) -> Option<Vec<&'static str>> {
    include_str!("upstream_params.tsv")
        .lines()
        .filter_map(|l| l.split_once('\t'))
        .find(|(c, _)| *c == class)
        .map(|(_, p)| p.split(' ').collect())
}

/// Module of MOOSE that registers an object, if upstream has one of that name.
pub fn upstream_owner(object: &str) -> Option<&'static str> {
    include_str!("upstream_objects.tsv")
        .lines()
        .filter(|l| !l.starts_with('#'))
        .filter_map(|l| l.split_once('\t'))
        .find(|(n, _)| *n == object)
        .map(|(_, m)| m)
}

/// The error for a type that is not in the registry: a gap in the port is told apart from a
/// name that MOOSE does not know either (N-10).
pub fn unknown_object(object: &str, block: &str, loc: &Loc) -> Error {
    match upstream_owner(object) {
        Some(module) => Error::not_ported(format!(
            "'{object}' ([{block}]) is a MOOSE object of '{module}' that is not ported yet; \
             `cargo xtask plan` shows its place in the porting order"
        )),
        None => Error::input(format!("A '{object}' is not a registered object.")),
    }
    .at(loc)
}

#[cfg(test)]
mod tests {
    use super::*;
    use mrs_core::ErrorKind;

    fn decl() -> InputParameters {
        InputParameters::new()
            .req("variable", Ty::Str, "The variable")
            .def("coef", Ty::Real, 1.0, "Coefficient")
            .def("kind", Ty::Enum("LEFT RIGHT"), "LEFT", "Side")
            .opt("period", Ty::Real, "Period")
            .range("period", "period>0")
            .unported(&["save_in"])
    }

    fn read(text: &str) -> Result<InputParameters> {
        let root = mrs_hit::parse("in.i", text)?;
        let mut p = decl();
        p.read(root.find("K").unwrap(), "K", root.find("GlobalParams"))?;
        Ok(p)
    }

    #[test]
    fn values_defaults_and_globals() {
        let p =
            read("[GlobalParams]\ncoef = 3\nother = 1\n[]\n[K]\nvariable = u\nkind = right\n[]")
                .unwrap();
        assert_eq!(p.real("coef").unwrap(), 3.0);
        assert_eq!(p.option("kind").unwrap(), "RIGHT");
        assert!(p.is_set("coef") && !p.is_set("period"));
        assert_eq!(p.opt_real("period").unwrap(), None);
    }

    #[test]
    fn errors_name_the_line() {
        let e = |t: &str| read(t).unwrap_err();
        assert_eq!(
            e("[K]\nvariable = u\ncoeff = 2\n[]").to_string(),
            "in.i:3.1: unused parameter 'K/coeff'; did you mean 'coef'?"
        );
        assert!(
            e("[K]\n[]")
                .to_string()
                .contains("missing required parameter 'K/variable'")
        );
        assert!(
            e("[K]\nvariable = u\ncoef = x\n[]")
                .to_string()
                .starts_with("in.i:3.1: invalid")
        );
        assert!(
            e("[K]\nvariable = u\nperiod = -1\n[]")
                .to_string()
                .contains("Range check")
        );
        assert!(
            e("[K]\nvariable = u\nkind = up\n[]")
                .to_string()
                .contains("Invalid option \"up\"")
        );
        assert_eq!(
            e("[K]\nvariable = u\nsave_in = r\n[]").kind,
            ErrorKind::NotPorted
        );
    }

    #[test]
    fn ranges_of_vectors() {
        let names = InputParameters::new()
            .opt("v", Ty::Strs, "")
            .range("v", "v_size>0 && v_size<=3");
        assert!(super::check(&names.decls[0], "1 1 0").is_ok());
        let check = |cond, v: &str| {
            let p = InputParameters::new()
                .opt("v", Ty::Reals, "")
                .range("v", cond);
            super::check(&p.decls[0], v)
        };
        assert!(check("v > 0", "1 2").is_ok());
        assert!(check("v > 0", "1 -2").unwrap_err().ends_with("component 1"));
        assert!(check("v > 0", "").unwrap_err().contains("empty vector"));
        assert!(check("v_0 > v_1 & v_size = 2", "2 1").is_ok());
        assert!(check("v_0 > v_1", "1 2").is_err());
        assert!(check("v_size = 0 | v_size = 3", "").is_ok());
        assert!(check("v_9 > 0", "1").unwrap_err().contains("out of range"));
    }

    #[test]
    fn upstream_names() {
        let l = Loc::default();
        assert_eq!(
            unknown_object("ACGBPoly", "Kernels", &l).kind,
            ErrorKind::NotPorted
        );
        let e = unknown_object("NoSuchThing", "Kernels", &l);
        assert_eq!(e.to_string(), "A 'NoSuchThing' is not a registered object.");
    }
}

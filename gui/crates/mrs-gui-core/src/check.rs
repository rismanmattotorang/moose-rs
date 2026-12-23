// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE (python/peacock) at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Mistakes in an input that show without running it, and what a name can refer to.
//!
//! Peacock runs `--check-input` (`Input/CheckInputWidget.py`); so does this program, and it
//! reports what follows while the user types.

use crate::document::{Document, leaf, parent};
use crate::syntax::{Kind, Param, Syntax, nearest};
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum Level {
    Error,
    Warning,
}

/// Something to mend.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct Finding {
    pub level: Level,
    pub line: usize,
    /// Block or parameter; empty for the whole file.
    pub path: String,
    pub message: String,
    /// A value that would mend it.
    pub proposal: Option<String>,
}

/// Block whose members a type of C++ names.
pub fn referred_block(cpp: &str) -> Option<&'static [&'static str]> {
    let name = cpp
        .trim_start_matches("std::vector<")
        .trim_end_matches('>')
        .trim();
    Some(match name {
        "NonlinearVariableName" => &["Variables"],
        "AuxVariableName" => &["AuxVariables"],
        "VariableName" | "CoupledName" => &["Variables", "AuxVariables"],
        "FunctionName" => &["Functions"],
        "PostprocessorName" => &["Postprocessors"],
        "VectorPostprocessorName" => &["VectorPostprocessors"],
        "UserObjectName" => &["UserObjects"],
        "MeshGeneratorName" => &["Mesh"],
        "MultiAppName" => &["MultiApps"],
        "TransferName" => &["Transfers"],
        "MaterialName" => &["Materials"],
        "IndicatorName" => &["Adaptivity/Indicators"],
        "MarkerName" => &["Adaptivity/Markers"],
        _ => return None,
    })
}

/// Names that a parameter can take: its options, or the blocks it refers to.
pub fn choices(doc: &Document, p: &Param) -> Vec<String> {
    if p.kind == Kind::Bool && !p.array {
        return vec!["true".into(), "false".into()];
    }
    if !p.options.is_empty() {
        return p.options.clone();
    }
    let blocks = referred_block(&p.cpp).unwrap_or(&[]);
    (blocks.iter())
        .flat_map(|b| doc.outline().children(b))
        .map(|p| leaf(&p).to_string())
        .collect()
}

/// Parameters elsewhere that refer to a block by its name, as paths.
pub fn references(doc: &Document, syntax: &Syntax, path: &str) -> Vec<String> {
    let (around, name) = (parent(path), leaf(path));
    let mut out = Vec::new();
    for f in &doc.outline().fields {
        let block = parent(&f.path);
        let class = doc.class(block);
        let refers = syntax
            .params_of(block, class.as_deref())
            .into_iter()
            .find(|p| p.name == leaf(&f.path))
            .and_then(|p| referred_block(&p.cpp))
            .is_some_and(|b| b.contains(&around));
        let value = || doc.value(&f.path).unwrap_or_default();
        if refers && value().split_whitespace().any(|w| w == name) {
            out.push(f.path.clone());
        }
    }
    out
}

/// Whether a value has to be taken as it is, because it is known only when the input is read.
fn is_open(v: &str) -> bool {
    v.contains("${")
}

/// What is wrong with the value of a parameter, by its declaration.
pub fn check_value(p: &Param, value: &str) -> Option<String> {
    if is_open(value) {
        return None;
    }
    // points and tables have further separators
    let lists = p.array || p.cpp.contains("vector") || p.cpp.contains("Eigen");
    let words: Vec<&str> = match lists {
        true => value.split([' ', '\n', '\t', '\r', ';', ',']).collect(),
        false => vec![value.trim()],
    };
    for w in words.into_iter().filter(|w| !w.is_empty()) {
        let wrong = match p.kind {
            Kind::Bool => mrs_hit::to_bool(w).is_none() && w != "1" && w != "0",
            // written as `1e3` in many inputs
            Kind::Int => !w.parse::<f64>().is_ok_and(|v| v.fract() == 0.0),
            Kind::Real => w.parse::<f64>().is_err() && !is_simple_expression(w),
            Kind::Text => false,
        };
        if wrong {
            let kind = match p.kind {
                Kind::Bool => "true or false",
                Kind::Int => "a whole number",
                _ => "a number",
            };
            return Some(format!("'{w}' is not {kind}"));
        }
        let known = |o: &String| o.eq_ignore_ascii_case(w);
        let is_enum = p.cpp.contains("MooseEnum");
        if is_enum && !p.open && !p.options.is_empty() && !p.options.iter().any(known) {
            let all = p.options.join(", ");
            return Some(format!("'{w}' is not one of: {all}"));
        }
    }
    None
}

/// A value of a real parameter may be a short formula, such as `1/3`.
fn is_simple_expression(w: &str) -> bool {
    w.chars()
        .all(|c| c.is_ascii_alphanumeric() || "+-*/^().".contains(c))
        && w.contains(|c: char| c.is_ascii_digit())
}

/// All findings of an input, in order of the lines.
pub fn check(doc: &Document, syntax: &Syntax) -> Vec<Finding> {
    if let Some(e) = doc.error() {
        return vec![Finding {
            level: Level::Error,
            line: e.line,
            path: String::new(),
            message: e.message.clone(),
            proposal: None,
        }];
    }
    let mut out = Vec::new();
    let o = doc.outline();
    let has_includes = !o.includes.is_empty();
    let mut find = |level, line, path: &str, message: String, proposal: Option<String>| {
        out.push(Finding {
            level,
            line,
            path: path.to_string(),
            message,
            proposal,
        });
    };

    let mut seen = std::collections::HashMap::new();
    for f in &o.fields {
        if let Some(first) = seen.insert(f.path.as_str(), f.line) {
            let m = format!("'{}' is given twice; first in line {first}", leaf(&f.path));
            find(Level::Error, f.line, &f.path, m, None);
        }
    }

    let mut done = std::collections::HashSet::new();
    for s in &o.sections {
        if !done.insert(&s.path) {
            continue;
        }
        let path = s.path.as_str();
        let mut above = path;
        let mut active = true;
        while !above.is_empty() {
            active &= doc.is_active(above);
            above = parent(above);
        }
        if !active {
            continue;
        }
        if syntax.block(path).is_none() {
            // report the outermost unknown block only
            if parent(path).is_empty() || syntax.block(parent(path)).is_some() {
                let near = nearest(leaf(path), syntax.fixed_children(parent(path)).into_iter());
                let m = match near {
                    Some(n) => format!("there is no block [{}]; did you mean [{n}]?", leaf(path)),
                    None => format!("there is no block [{}] here", leaf(path)),
                };
                find(Level::Error, s.line, path, m, near.map(str::to_string));
            }
            continue;
        }
        let type_path = format!("{path}/type");
        let class = doc.class(path).filter(|c| !is_open(c));
        let class = class.as_deref();
        let known = class.and_then(|c| syntax.classes.get(c));
        let types = syntax.block(path).map_or(&[][..], |(_, b)| &b.types);
        if let Some(c) = class {
            let line = o.field(&type_path).map_or(s.line, |f| f.line);
            match known {
                None => {
                    let near = nearest(c, types.iter().map(String::as_str));
                    let m = match near {
                        Some(n) => format!("there is no class '{c}'; did you mean '{n}'?"),
                        None => format!("there is no class '{c}'"),
                    };
                    let p = near.map(str::to_string);
                    find(Level::Error, line, &type_path, m, p);
                    continue;
                }
                Some(k) if k.absent => {
                    let m = format!("'{c}' is a class of MOOSE that this solver does not have yet");
                    find(Level::Error, line, &type_path, m, None);
                }
                Some(_) => {}
            }
        }
        let params = syntax.params_of(path, class);
        // the variable is the block around it
        let inner = ["InitialCondition", "FVInitialCondition", "AuxKernel"].contains(&leaf(path));
        let implied = |p: &Param| inner && p.name == "variable";
        for p in params.iter().filter(|p| !implied(p)) {
            let f = o.field(&format!("{path}/{}", p.name));
            if p.required && f.is_none() && p.default.is_none() && !has_includes {
                let global = format!("GlobalParams/{}", p.name);
                if o.field(&global).is_none() && (class.is_some() || p.name != "type") {
                    let m = format!("'{}' is required", p.name);
                    find(Level::Error, s.line, &format!("{path}/{}", p.name), m, None);
                }
            }
        }
        for f in o.params(path) {
            let name = leaf(&f.path);
            let Some(p) = params.iter().find(|p| p.name == name) else {
                if ["type", "active", "inactive"].contains(&name) || path == "GlobalParams" {
                    continue;
                }
                // names are known only with the class
                if class.is_none() && !types.is_empty() {
                    continue;
                }
                let near = nearest(name, params.iter().map(|p| p.name.as_str()));
                let m = match near {
                    Some(n) => format!("'{name}' is not used here; did you mean '{n}'?"),
                    None => format!("'{name}' is not used here"),
                };
                let near = near.map(str::to_string);
                find(Level::Warning, f.line, &f.path, m, near);
                continue;
            };
            if syntax.is_refused(class, name) {
                let m = format!("this solver does not have '{name}' yet");
                find(Level::Error, f.line, &f.path, m, None);
            }
            let value = doc.value(&f.path).unwrap_or_default();
            if let Some(m) = check_value(p, &value) {
                find(Level::Error, f.line, &f.path, m, None);
                continue;
            }
            if p.deprecated {
                let m = format!("'{name}' is out of date");
                find(Level::Warning, f.line, &f.path, m, None);
            }
        }
    }
    out.sort_by_key(|f| (f.line, f.level));
    out
}

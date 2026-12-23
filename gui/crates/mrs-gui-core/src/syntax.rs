// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE (python/peacock) at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! The input syntax: which blocks exist, which classes they take and with which parameters.
//!
//! Corresponds to `Input/ExecutableInfo.py`, `BlockInfo.py`, `ParameterInfo.py` and `JsonData.py`
//! of Peacock. The table comes from `--json` of a MOOSE executable. A copy made with the
//! reference build is built in, because the dump of moose-rs lists classes without their blocks;
//! [`Syntax::apply_solver`] then marks what the solver at hand really has.

use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::collections::{BTreeMap, BTreeSet, HashMap};

/// What a value must look like.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Kind {
    Bool,
    Int,
    Real,
    Text,
}

/// A declared parameter.
#[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct Param {
    pub name: String,
    pub kind: Kind,
    /// A list of values.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub array: bool,
    /// The type in C++, which tells what a name refers to.
    pub cpp: String,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub required: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub default: Option<String>,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub doc: String,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub group: String,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub options: Vec<String>,
    /// Values besides the options are accepted.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub open: bool,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub controllable: bool,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub deprecated: bool,
}

/// A place in the input. The path of a block with a free name ends in `*`.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct Block {
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub types: Vec<String>,
    /// Parameters that the block has without regard to its type.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub params: Vec<u32>,
}

/// A class that a block can have as `type`.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct Class {
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub doc: String,
    pub params: Vec<u32>,
    /// The solver at hand lacks this class.
    #[serde(skip)]
    pub absent: bool,
    /// Parameters that the solver at hand refuses.
    #[serde(skip)]
    pub refused: BTreeSet<String>,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct Syntax {
    pub params: Vec<Param>,
    pub blocks: BTreeMap<String, Block>,
    pub classes: BTreeMap<String, Class>,
    /// True once the classes of a solver are known.
    #[serde(skip)]
    pub from_solver: bool,
}

const BUILT_IN: &str = include_str!("../assets/syntax.json");

/// Collects equal parameters once.
#[derive(Default)]
struct Interner(HashMap<Param, u32>);
impl Interner {
    fn add(&mut self, all: &mut Vec<Param>, p: Param) -> u32 {
        *self.0.entry(p).or_insert_with_key(|p| {
            all.push(p.clone());
            all.len() as u32 - 1
        })
    }
}

fn text(v: &Value, key: &str) -> String {
    v.get(key).and_then(Value::as_str).unwrap_or("").to_string()
}
fn flag(v: &Value, key: &str) -> bool {
    v.get(key).and_then(Value::as_bool).unwrap_or(false)
}

fn param(name: &str, v: &Value) -> Param {
    let basic = text(v, "basic_type");
    let cpp = text(v, "cpp_type");
    let kind = match basic.rsplit(':').next().unwrap_or("") {
        "Boolean" => Kind::Bool,
        "Integer" => Kind::Int,
        "Real" => Kind::Real,
        _ => Kind::Text,
    };
    let default = v.get("default").and_then(|d| match d {
        Value::String(s) => Some(s.clone()),
        Value::Null => None,
        d => Some(d.to_string()),
    });
    // upstream prints booleans as numbers (`ParameterInfo.setFromData`)
    let default = default.map(|d| match (kind, d.as_str()) {
        (Kind::Bool, "1") => "true".to_string(),
        (Kind::Bool, "0") => "false".to_string(),
        _ => d,
    });
    let options = text(v, "options");
    Param {
        name: name.to_string(),
        kind,
        array: basic.starts_with("Array") || cpp.starts_with("MultiMooseEnum"),
        cpp,
        required: flag(v, "required"),
        default: default.filter(|d| !d.is_empty()),
        doc: text(v, "description").trim().to_string(),
        group: text(v, "group_name"),
        options: options.split_whitespace().map(str::to_string).collect(),
        open: flag(v, "out_of_range_allowed"),
        controllable: flag(v, "controllable"),
        deprecated: flag(v, "deprecated"),
    }
}

/// The part of the output of a program between the lines that enclose the JSON text.
fn json_text(output: &str) -> &str {
    let from = output.find("**START JSON DATA**").map_or(0, |i| i + 19);
    let to = output.rfind("**END JSON DATA**").unwrap_or(output.len());
    output.get(from..to).unwrap_or("").trim()
}

impl Syntax {
    /// The table that comes with this program.
    pub fn built_in() -> Self {
        serde_json::from_str(BUILT_IN).unwrap_or_default()
    }

    /// Reads what `--json` of a MOOSE executable prints.
    pub fn from_moose(output: &str) -> Result<Self, String> {
        let v: Value = serde_json::from_str(json_text(output)).map_err(|e| e.to_string())?;
        let blocks = v
            .get("blocks")
            .and_then(Value::as_object)
            .ok_or("no blocks in the description of the syntax")?;
        let mut s = Self::default();
        let mut seen = Interner::default();
        for (name, b) in blocks {
            s.add_block(&mut seen, name, b);
        }
        Ok(s)
    }

    fn add_params(&mut self, seen: &mut Interner, v: Option<&Value>, to: &mut Vec<u32>) {
        for (name, p) in v.and_then(Value::as_object).into_iter().flatten() {
            let i = seen.add(&mut self.params, param(name, p));
            if !to.iter().any(|&k| self.params[k as usize].name == *name) {
                to.push(i);
            }
        }
    }

    fn add_block(&mut self, seen: &mut Interner, path: &str, v: &Value) {
        let mut block = Block::default();
        let map = |key: &str| v.get(key).and_then(Value::as_object).into_iter().flatten();
        for key in ["types", "subblock_types"] {
            for (name, c) in map(key) {
                let mut params = Vec::new();
                self.add_params(seen, c.get("parameters"), &mut params);
                if !block.types.contains(name) {
                    block.types.push(name.clone());
                }
                self.classes.entry(name.clone()).or_insert_with(|| Class {
                    doc: text(c, "description").trim().to_string(),
                    params,
                    ..Class::default()
                });
            }
        }
        for (_, action) in map("actions") {
            self.add_params(seen, action.get("parameters"), &mut block.params);
        }
        self.add_params(seen, v.get("parameters"), &mut block.params);
        block.types.sort();
        self.blocks.insert(path.to_string(), block);
        for (name, b) in map("subblocks") {
            self.add_block(seen, &format!("{path}/{name}"), b);
        }
        if let Some(star) = v.get("star") {
            self.add_block(seen, &format!("{path}/*"), star);
        }
    }

    /// Marks the classes and parameters that the solver has, from the text its `--json` prints.
    /// A MOOSE executable describes its syntax completely and replaces this one.
    pub fn apply_solver(&mut self, output: &str) -> Result<(), String> {
        let v: Value = serde_json::from_str(json_text(output)).map_err(|e| e.to_string())?;
        if v.get("blocks").is_some() {
            *self = Self::from_moose(output)?;
            self.from_solver = true;
            return Ok(());
        }
        let classes = v.as_object().ok_or("the solver lists no classes")?;
        for (name, c) in &mut self.classes {
            let ours = classes.get(name).and_then(Value::as_object);
            c.absent = ours.is_none();
            c.refused.clear();
            for &i in &c.params {
                let p = &self.params[i as usize].name;
                let known = ours.and_then(|o| o.get(p));
                if ours.is_some() && known.is_some_and(|k| !flag(k, "ported")) {
                    c.refused.insert(p.clone());
                }
            }
        }
        self.from_solver = true;
        Ok(())
    }

    /// The description of a block, by its path in an input.
    pub fn block(&self, path: &str) -> Option<(&str, &Block)> {
        let mut at = String::new();
        for name in path.split('/').filter(|s| !s.is_empty()) {
            let join = |n: &str| match at.is_empty() {
                true => n.to_string(),
                false => format!("{at}/{n}"),
            };
            let exact = join(name);
            at = match self.blocks.contains_key(&exact) {
                true => exact,
                false => Some(join("*")).filter(|s| self.blocks.contains_key(s))?,
            };
        }
        self.blocks.get_key_value(&at).map(|(k, b)| (k.as_str(), b))
    }

    /// Whether blocks with free names go into this one.
    pub fn takes_named(&self, path: &str) -> bool {
        self.block(path)
            .is_some_and(|(k, _)| self.blocks.contains_key(&format!("{k}/*")))
    }

    /// Blocks with a fixed name inside this one; the top ones for an empty path.
    pub fn fixed_children(&self, path: &str) -> Vec<&str> {
        let prefix = match path.is_empty() {
            true => String::new(),
            false => match self.block(path) {
                Some((k, _)) => format!("{k}/"),
                None => return Vec::new(),
            },
        };
        (self.blocks.keys())
            .filter_map(|k| k.strip_prefix(&prefix))
            .filter(|k| !k.is_empty() && !k.contains('/') && *k != "*")
            .collect()
    }

    /// The parameters of a block of this type: those of the class first, then those of the block.
    pub fn params_of(&self, path: &str, class: Option<&str>) -> Vec<&Param> {
        let mut out: Vec<&Param> = Vec::new();
        let block = self.block(path).map(|(_, b)| b);
        // a block without classes takes the name of one without its parameters, like the kind of
        // the gap in [ThermalContact]
        let has_classes = block.is_none_or(|b| !b.types.is_empty());
        let of_class = (class.filter(|_| has_classes))
            .and_then(|c| self.classes.get(c))
            .map(|c| &c.params);
        let of_block = block.map(|b| &b.params);
        for &i in of_class.into_iter().chain(of_block).flatten() {
            let p = &self.params[i as usize];
            if !out.iter().any(|q| q.name == p.name) {
                out.push(p);
            }
        }
        out
    }

    /// Whether the solver refuses this parameter of a class.
    pub fn is_refused(&self, class: Option<&str>, param: &str) -> bool {
        class
            .and_then(|c| self.classes.get(c))
            .is_some_and(|c| c.refused.contains(param))
    }

    /// Classes for a block, those of the solver first; `filter` matches names and descriptions.
    pub fn choices(&self, path: &str, filter: &str) -> Vec<(&str, &Class)> {
        let Some((_, block)) = self.block(path) else {
            return Vec::new();
        };
        let words: Vec<String> = filter.split_whitespace().map(str::to_lowercase).collect();
        let mut out: Vec<(&str, &Class)> = (block.types.iter())
            .filter_map(|t| Some((t.as_str(), self.classes.get(t)?)))
            .filter(|(name, c)| {
                let (n, d) = (name.to_lowercase(), c.doc.to_lowercase());
                words.iter().all(|w| n.contains(w) || d.contains(w))
            })
            .collect();
        let first = filter.trim().to_lowercase();
        out.sort_by_key(|(n, c)| {
            let n = n.to_lowercase();
            (c.absent, !n.starts_with(&first), !n.contains(&first), n)
        });
        out
    }
}

/// The name in `all` closest to `name`, if it is close enough to be a typing mistake.
pub fn nearest<'a>(name: &str, all: impl Iterator<Item = &'a str>) -> Option<&'a str> {
    let limit = (name.len() / 3).clamp(1, 4);
    all.map(|c| (distance(name, c), c))
        .filter(|(d, _)| *d <= limit)
        .min()
        .map(|(_, c)| c)
}

fn distance(a: &str, b: &str) -> usize {
    let (a, b) = (a.to_lowercase(), b.to_lowercase());
    let b: Vec<char> = b.chars().collect();
    let mut row: Vec<usize> = (0..=b.len()).collect();
    for (i, x) in a.chars().enumerate() {
        let mut diagonal = row[0];
        row[0] = i + 1;
        for (j, y) in b.iter().enumerate() {
            let cost = diagonal + usize::from(x != *y);
            diagonal = row[j + 1];
            row[j + 1] = cost.min(diagonal + 1).min(row[j] + 1);
        }
    }
    row[b.len()]
}

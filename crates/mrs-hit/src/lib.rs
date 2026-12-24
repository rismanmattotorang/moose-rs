// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! HIT, the MOOSE input language.
//!
//! The grammar is the one implemented upstream by the WASP lexer and parser
//! (`framework/contrib/wasp/wasphit/HIT.lex`, `HIT.bison`), and the tree, rendering, merge and
//! brace-expansion semantics follow `framework/contrib/hit` and `framework/src/parser/Parser.C`
//! at MOOSE `84fc6272` (LGPL-2.1). Ported to Rust by the Gaussian R&D Team.
#![forbid(unsafe_code)]

mod expand;
mod merge;
mod parse;
mod render;
mod units;

pub use expand::{Expansion, expand};
pub use merge::{keep_active, merge, parse_with_overrides, replaced};
pub use parse::{ParseOptions, parse, parse_file, parse_with};
pub use render::format;
pub use units::length;

use mrs_core::{Error, Loc, Result};

/// Type of a field value as written in the input.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Int,
    Float,
    Bool,
    Str,
}

/// Payload of a [`Node`].
#[derive(Clone, Debug, PartialEq)]
pub enum Data {
    Section {
        name: String,
    },
    /// `value` keeps its quotes; adjacent quoted strings are already concatenated.
    Field {
        name: String,
        value: String,
        kind: Kind,
        /// Written with `:=` or `:override=`.
        overrides: bool,
        /// Column at which the value starts (used to re-indent multi-line strings).
        value_col: u32,
    },
    Comment {
        text: String,
        inline: bool,
    },
    Blank,
    /// An unexpanded `!include` (only when [`ParseOptions::expand_includes`] is off).
    Include {
        text: String,
    },
}

/// A node of the input tree.
#[derive(Clone, Debug, PartialEq)]
pub struct Node {
    pub data: Data,
    pub loc: Loc,
    pub children: Vec<Node>,
}

impl Node {
    pub(crate) fn new(data: Data, loc: Loc) -> Self {
        Self {
            data,
            loc,
            children: Vec::new(),
        }
    }

    /// Name of a section or field, empty otherwise.
    pub fn name(&self) -> &str {
        match &self.data {
            Data::Section { name } | Data::Field { name, .. } => name,
            _ => "",
        }
    }
    pub fn is_section(&self) -> bool {
        matches!(self.data, Data::Section { .. })
    }
    pub fn is_field(&self) -> bool {
        matches!(self.data, Data::Field { .. })
    }
    pub fn sections(&self) -> impl Iterator<Item = &Node> {
        self.children.iter().filter(|c| c.is_section())
    }
    pub fn fields(&self) -> impl Iterator<Item = &Node> {
        self.children.iter().filter(|c| c.is_field())
    }

    /// First node at a `/`-separated path below this one.
    pub fn find(&self, path: &str) -> Option<&Node> {
        let mut level: Vec<&Node> = vec![self];
        for name in path.split('/').filter(|s| !s.is_empty()) {
            level = level
                .iter()
                .flat_map(|n| &n.children)
                .filter(|c| c.name() == name)
                .collect();
        }
        level.first().copied()
    }

    /// Value text without quotes; `None` for nodes that are not fields.
    pub fn text(&self) -> Option<String> {
        let Data::Field { value, .. } = &self.data else {
            return None;
        };
        Some(match quote_char(value) {
            Some(q) => {
                let inner = value.get(1..value.len().saturating_sub(1)).unwrap_or("");
                inner.replace(&format!("\\{q}"), &q.to_string())
            }
            None => value.clone(),
        })
    }

    /// Text of the field at `path`.
    pub fn str(&self, path: &str) -> Option<String> {
        self.find(path)?.text()
    }

    /// Calls `f(full_path, node)` for every node below this one in document order.
    pub fn walk<'a>(&'a self, f: &mut impl FnMut(&str, &'a Node)) {
        fn go<'a>(n: &'a Node, path: &str, f: &mut impl FnMut(&str, &'a Node)) {
            for c in &n.children {
                let p = if path.is_empty() {
                    c.name().to_string()
                } else {
                    format!("{path}/{}", c.name())
                };
                f(&p, c);
                go(c, &p, f);
            }
        }
        go(self, "", f);
    }

    /// Equality of the section/field tree and of the sequence of comments, ignoring positions,
    /// blank lines and the line layout inside quoted values. Comments are compared as a sequence
    /// because the canonical form moves a comment behind `[]` onto the last member of the block.
    pub fn same_content(&self, other: &Node) -> bool {
        fn tree(a: &Node, b: &Node) -> bool {
            let keep = |n: &&Node| !matches!(n.data, Data::Blank | Data::Comment { .. });
            let same = match (&a.data, &b.data) {
                (
                    Data::Field {
                        name: a, value: v, ..
                    },
                    Data::Field {
                        name: b, value: w, ..
                    },
                ) => {
                    // `a b` is rendered as `'a b'`, and an empty value as `''`
                    a == b
                        && quote_free(v)
                            .split_whitespace()
                            .eq(quote_free(w).split_whitespace())
                }
                (a, b) => a == b,
            };
            let mut x = a.children.iter().filter(keep);
            let mut y = b.children.iter().filter(keep);
            same && loop {
                match (x.next(), y.next()) {
                    (None, None) => break true,
                    (Some(p), Some(q)) if tree(p, q) => {}
                    _ => break false,
                }
            }
        }
        fn comments(n: &Node) -> Vec<&str> {
            let mut out = Vec::new();
            n.walk(&mut |_, c| {
                if let Data::Comment { text, .. } = &c.data {
                    out.push(text.as_str());
                }
            });
            out
        }
        tree(self, other) && comments(self) == comments(other)
    }
}

fn quote_free(v: &str) -> &str {
    match quote_char(v) {
        Some(_) => v.get(1..v.len().saturating_sub(1)).unwrap_or(""),
        None => v,
    }
}

pub(crate) fn quote_char(s: &str) -> Option<char> {
    s.chars().next().filter(|c| matches!(c, '\'' | '"'))
}

/// Parses MOOSE's spellings of booleans.
pub fn to_bool(s: &str) -> Option<bool> {
    match s.trim().to_ascii_lowercase().as_str() {
        "true" | "on" | "yes" => Some(true),
        "false" | "off" | "no" => Some(false),
        _ => None,
    }
}

/// Reports parameters given more than once, as `Parser::DupParamWalker` does.
pub fn check_duplicates(root: &Node) -> Result<()> {
    let mut seen: std::collections::HashMap<String, &Node> = std::collections::HashMap::new();
    let mut errors: Vec<String> = Vec::new();
    root.walk(&mut |path, n| {
        if n.is_field()
            && let Some(first) = seen.insert(path.to_string(), n)
        {
            for loc in [&first.loc, &n.loc] {
                let e = format!("{loc}: parameter '{path}' supplied multiple times");
                if !errors.contains(&e) {
                    errors.push(e);
                }
            }
        }
    });
    if errors.is_empty() {
        Ok(())
    } else {
        Err(Error::input(errors.join("\n")))
    }
}

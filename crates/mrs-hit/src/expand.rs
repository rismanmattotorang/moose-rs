// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! `${...}` expansion: `raw`, `env`, `replace`, `fparse`, `units`, `enumerate`, `range`, `repeat`.

use crate::{Data, Kind, Node, parse::MAX_DEPTH, parse::classify, quote_char, units};
use mrs_core::{Error, Result};
use mrs_expr::Expr;
use std::collections::HashSet;

/// Limit on the text that all expressions of one input may produce together.
const MAX_TEXT: usize = 32 << 20;

/// Outcome of [`expand`].
#[derive(Clone, Debug, Default)]
pub struct Expansion {
    /// Full paths of the parameters consumed by substitutions; they count as "used".
    pub used: HashSet<String>,
}

/// Expands every field of `root` in document order.
pub fn expand(root: &mut Node) -> Result<Expansion> {
    let mut paths = Vec::new();
    collect(root, &mut Vec::new(), &mut paths);
    let mut out = Expansion::default();
    let mut errors = Vec::new();
    let mut left = MAX_TEXT;
    for path in &paths {
        let new = Expander {
            root,
            path,
            used: &mut out.used,
            left: &mut left,
        }
        .field();
        match new {
            Ok(None) => {}
            Ok(Some((v, k))) => {
                let n = path.iter().fold(&mut *root, |n, &i| &mut n.children[i]);
                if let Data::Field { value, kind, .. } = &mut n.data {
                    *value = v;
                    *kind = k;
                }
            }
            Err(e) => errors.push(e),
        }
    }
    match errors.len() {
        0 => Ok(out),
        1 => Err(errors.remove(0)),
        _ => Err(Error::input(
            errors
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join("\n"),
        )),
    }
}

fn collect(n: &Node, at: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
    for (i, c) in n.children.iter().enumerate() {
        at.push(i);
        if matches!(&c.data, Data::Field { value, .. } if value.contains("${")) {
            out.push(at.clone());
        }
        collect(c, at, out);
        at.pop();
    }
}

struct Expander<'a> {
    root: &'a Node,
    path: &'a [usize],
    used: &'a mut HashSet<String>,
    /// Bytes of expanded text that may still be produced.
    left: &'a mut usize,
}

impl Expander<'_> {
    fn node(&self) -> &Node {
        self.path.iter().fold(self.root, |n, &i| &n.children[i])
    }
    fn full_path(&self) -> String {
        let mut n = self.root;
        let mut names = Vec::new();
        for &i in self.path {
            n = &n.children[i];
            names.push(n.name());
        }
        names.join("/")
    }
    fn err<T>(&self, m: impl Into<String>) -> Result<T> {
        Err(Error::input(m).at(&self.node().loc))
    }

    /// Accounts for text before it is produced; a short input could otherwise fill the memory.
    fn charge(&mut self, n: usize) -> Result<()> {
        match self.left.checked_sub(n) {
            Some(left) => {
                *self.left = left;
                Ok(())
            }
            None => self.err("brace expressions produce too much text"),
        }
    }

    fn field(&mut self) -> Result<Option<(String, Kind)>> {
        let Data::Field { value, .. } = &self.node().data else {
            return Ok(None);
        };
        let value = value.clone();
        let quote = quote_char(&value);
        let text = match quote {
            Some(_) => &value[1..value.len() - 1],
            None => &value,
        };
        let s = self.text(text, 0)?;
        Ok(Some(match quote {
            Some(q) => (format!("{q}{s}{q}"), Kind::Str),
            None => {
                let kind = classify(&s);
                (s, kind)
            }
        }))
    }

    fn text(&mut self, input: &str, depth: usize) -> Result<String> {
        let mut out = String::new();
        let mut rest = input;
        while let Some(i) = rest.find("${") {
            out.push_str(&rest[..i]);
            let (value, len) = self.brace(&rest[i..], depth)?;
            self.charge(value.len())?;
            out.push_str(&value);
            rest = &rest[i + len..];
        }
        out.push_str(rest);
        Ok(out)
    }

    /// Evaluates the expression at the start of `s`; returns its value and source length.
    fn brace(&mut self, s: &str, depth: usize) -> Result<(String, usize)> {
        if depth > MAX_DEPTH {
            return self.err("brace expressions are nested too deeply");
        }
        let b = s.as_bytes();
        let mut args: Vec<String> = Vec::new();
        let mut i = 2;
        loop {
            while b.get(i).is_some_and(u8::is_ascii_whitespace) {
                i += 1;
            }
            match b.get(i) {
                None => return self.err("missing closing '}' in brace expression"),
                Some(b'}') => break,
                Some(_) if s[i..].starts_with("${") => {
                    let (v, n) = self.brace(&s[i..], depth + 1)?;
                    args.push(v);
                    i += n;
                }
                Some(_) => {
                    let end = s[i..]
                        .find(|c: char| c.is_ascii_whitespace() || c == '}')
                        .map_or(s.len(), |n| i + n);
                    args.push(s[i..end].to_string());
                    i = end;
                }
            }
        }
        let value = self.eval(args)?;
        self.charge(value.len())?;
        Ok((value, i + 1))
    }

    fn eval(&mut self, args: Vec<String>) -> Result<String> {
        let path = self.full_path();
        let Some((cmd, rest)) = args.split_first() else {
            return self.err("empty brace expression");
        };
        if rest.is_empty() {
            return self.replace(cmd);
        }
        match cmd.as_str() {
            "raw" => Ok(rest.concat()),
            "env" => Ok(std::env::var(&rest[0]).unwrap_or_default()),
            "replace" => self.replace(&rest[0]),
            "fparse" => self.fparse(&rest.concat(), &path),
            "units" => match rest {
                [v, _] => Ok(v.clone()),
                [v, from, arrow, to] if arrow == "->" => {
                    let Ok(x) = v.parse::<f64>() else {
                        return self.err(format!("units error: '{v}' is not a number in '{path}'"));
                    };
                    match units::convert(x, from, to) {
                        Ok(y) => Ok(number(y)),
                        Err(e) => self.err(format!("units error: {e} in '{path}'")),
                    }
                }
                _ => self.err(format!(
                    "units error: Expected 4 arguments ${{units number from_unit -> to_unit}} or \
                     2 arguments ${{units number unit}} in '{path}'"
                )),
            },
            "enumerate" => self.enumerate(rest, &path),
            "range" => self.range(rest, &path),
            "repeat" => {
                let [name, count] = rest else {
                    return self.err(format!(
                        "repeat error: Expected 2 arguments ${{repeat name count}} in '{path}'"
                    ));
                };
                match count.parse::<u32>() {
                    Ok(n)
                        if n <= 1_000_000 && name.len().saturating_mul(n as usize) <= MAX_TEXT =>
                    {
                        Ok(vec![name.as_str(); n as usize].join(" "))
                    }
                    _ => self.err(format!(
                        "repeat error: count '{count}' is not a non-negative integer in '{path}'"
                    )),
                }
            }
            _ => self.err(format!("invalid brace-expression command '{cmd}'")),
        }
    }

    /// Finds `var` in the enclosing scopes, innermost first.
    fn lookup(&mut self, var: &str) -> Option<String> {
        for up in (0..self.path.len()).rev() {
            let scope = self.path[..up]
                .iter()
                .fold(self.root, |n, &i| &n.children[i]);
            if let Some(src) = scope.find(var)
                && src.is_field()
                && !std::ptr::eq(src, self.node())
            {
                let mut names: Vec<&str> = Vec::new();
                let mut n = self.root;
                for &i in &self.path[..up] {
                    n = &n.children[i];
                    names.push(n.name());
                }
                names.push(var);
                self.used.insert(names.join("/"));
                return src.text();
            }
        }
        None
    }

    fn replace(&mut self, var: &str) -> Result<String> {
        match self.lookup(var) {
            Some(v) => Ok(v),
            None => self.err(format!(
                "no variable '{var}' found for substitution expression"
            )),
        }
    }

    fn fparse(&mut self, text: &str, path: &str) -> Result<String> {
        let e = match Expr::parse_deduce(text, &[]) {
            Ok(e) => e,
            Err(e) => return self.err(format!("fparse error: {} in '{path}'", e.message)),
        };
        let mut x = Vec::new();
        for var in e.vars() {
            match self.lookup(var).map(|v| v.trim().parse::<f64>()) {
                Some(Ok(v)) => x.push(v),
                Some(Err(_)) => {
                    return self.err(format!("cannot convert '{var}' to float in '{path}'"));
                }
                None => {
                    return self.err(format!(
                        "no variable '{var}' found for use in function parser expression in '{path}'"
                    ));
                }
            }
        }
        Ok(number(e.eval(&x)))
    }

    fn enumerate(&mut self, a: &[String], path: &str) -> Result<String> {
        let [prefix, first, last] = a else {
            return self.err(format!(
                "enumerate error: Expected 3 arguments ${{enumerate prefix first_index \
                 last_index}} in '{path}'"
            ));
        };
        let mut index = [0u32; 2];
        for (i, v) in [first, last].into_iter().enumerate() {
            match v.parse() {
                Ok(n) if n <= 1_000_000 => index[i] = n,
                _ => {
                    return self.err(format!(
                        "enumerate error: index '{v}' is not a non-negative integer in '{path}'"
                    ));
                }
            }
        }
        if index[1] < index[0] {
            return self.err(format!(
                "enumerate error: last index {last} is smaller than first index {first} in '{path}'"
            ));
        }
        if prefix.len().saturating_mul((index[1] - index[0]) as usize) > MAX_TEXT {
            return self.err("brace expressions produce too much text");
        }
        let names: Vec<_> = (index[0]..=index[1])
            .map(|i| format!("{prefix}{i}"))
            .collect();
        Ok(names.join(" "))
    }

    fn range(&mut self, a: &[String], path: &str) -> Result<String> {
        if a.len() < 2 || a.len() > 3 {
            return self.err(format!(
                "range error: Expected either 2 arguments '${{range start stop}}' or 3 arguments \
                 '${{range start stop step}}' in '{path}'"
            ));
        }
        let mut v = [0i64, 0, 1];
        for (i, s) in a.iter().enumerate() {
            match s.parse::<i32>() {
                Ok(n) => v[i] = i64::from(n),
                Err(_) => {
                    return self.err(format!(
                        "range error: parameter '{s}' is not an integer in '{path}'"
                    ));
                }
            }
        }
        let [start, stop, step] = v;
        if step == 0 {
            return self.err(format!("range error: step is zero in '{path}'"));
        }
        if (step > 0 && stop < start) || (step < 0 && start < stop) {
            let (rel, sign) = if step > 0 {
                ("start", "positive")
            } else {
                ("end", "negative")
            };
            let (p, q) = if step > 0 {
                (stop, start)
            } else {
                (start, stop)
            };
            let first = if step > 0 { "end" } else { "start" };
            return self.err(format!(
                "range error: {first} point '{p}' is smaller than the {rel} point '{q}' when the \
                 step is {sign} in '{path}'"
            ));
        }
        if (stop - start) / step > 1_000_000 {
            return self.err(format!("range error: too many entries in '{path}'"));
        }
        let mut out = Vec::new();
        let mut i = start;
        while (step > 0 && i < stop) || (step < 0 && i > stop) {
            out.push(i.to_string());
            i += step;
        }
        Ok(out.join(" "))
    }
}

/// Shortest text that reads back to the same number.
fn number(v: f64) -> String {
    let a = v.abs();
    if a != 0.0 && !(1e-5..1e17).contains(&a) {
        format!("{v:e}")
    } else {
        format!("{v}")
    }
}

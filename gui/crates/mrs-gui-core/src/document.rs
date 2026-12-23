// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE (python/peacock) at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! The input file as text with a tree of positions, and edits that leave the rest untouched.
//!
//! Corresponds to `Input/InputTree.py` and `InputTreeWriter.py` of Peacock, which write the
//! whole file anew. Here an edit replaces only the characters it concerns, so that comments,
//! order and layout survive.

use serde::{Deserialize, Serialize};
use std::ops::Range;

/// `name = value`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Field {
    /// Path from the top, with the name.
    pub path: String,
    /// From the first character of the name to the end of the value.
    pub span: Range<usize>,
    pub value: Range<usize>,
    pub line: usize,
}

/// `[name] ... []`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Section {
    pub path: String,
    /// `[name]`.
    pub header: Range<usize>,
    /// The name inside the header.
    pub name: Range<usize>,
    /// `[]` or `[../]`.
    pub end: Range<usize>,
    pub line: usize,
}

#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct SyntaxError {
    /// From 1.
    pub line: usize,
    pub message: String,
}

/// Positions of the sections and fields of a text, in order.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Outline {
    pub sections: Vec<Section>,
    pub fields: Vec<Field>,
    /// Files named by `!include`.
    pub includes: Vec<Range<usize>>,
}

fn join(parent: &str, name: &str) -> String {
    let name: Vec<&str> = name.split('/').filter(|s| !s.is_empty()).collect();
    match parent.is_empty() {
        true => name.join("/"),
        false => format!("{parent}/{}", name.join("/")),
    }
}
/// Path of the block around a path; empty at the top.
pub fn parent(path: &str) -> &str {
    path.rsplit_once('/').map_or("", |(p, _)| p)
}
/// Last name of a path.
pub fn leaf(path: &str) -> &str {
    path.rsplit('/').next().unwrap_or(path)
}

struct Scanner<'a> {
    s: &'a [u8],
    text: &'a str,
    pos: usize,
    line: usize,
}

impl Scanner<'_> {
    fn peek(&self) -> Option<u8> {
        self.s.get(self.pos).copied()
    }
    fn bump(&mut self) {
        self.line += usize::from(self.peek() == Some(b'\n'));
        self.pos += 1;
    }
    fn skip(&mut self, set: &[u8]) {
        while self.peek().is_some_and(|c| set.contains(&c)) {
            self.bump();
        }
    }
    fn until(&mut self, set: &[u8]) {
        while self.peek().is_some_and(|c| !set.contains(&c)) {
            self.bump();
        }
    }
    fn starts(&self, t: &str) -> bool {
        self.s[self.pos..].starts_with(t.as_bytes())
    }
    fn error<T>(&self, line: usize, message: &str) -> Result<T, SyntaxError> {
        Err(SyntaxError {
            line,
            message: message.to_string(),
        })
    }

    fn quoted(&mut self, q: u8) -> Result<(), SyntaxError> {
        let line = self.line;
        self.bump();
        while let Some(c) = self.peek() {
            if c == b'\\' && self.pos + 1 < self.s.len() {
                self.bump();
                self.bump();
            } else if c == q {
                self.bump();
                return Ok(());
            } else if q == b'\'' && c == b'"' {
                // a double-quoted element of a list may hold single quotes
                self.bump();
                self.until(b"\"");
                if self.peek().is_none() {
                    break;
                }
                self.bump();
            } else {
                self.bump();
            }
        }
        self.error(line, "this quoted value has no end")
    }

    fn brace(&mut self) -> Result<(), SyntaxError> {
        let line = self.line;
        let mut depth = 0usize;
        while let Some(c) = self.peek() {
            if self.starts("${") {
                depth += 1;
                self.bump();
            } else if c == b'}' {
                depth -= 1;
                if depth == 0 {
                    self.bump();
                    return Ok(());
                }
            }
            self.bump();
        }
        self.error(line, "this brace expression has no end")
    }

    fn value(&mut self) -> Result<Range<usize>, SyntaxError> {
        self.skip(b" \t\r");
        if self.peek() == Some(b'\n') {
            // a quoted value may start on the next line
            let next = self.s[self.pos + 1..]
                .iter()
                .find(|c| !matches!(c, b' ' | b'\t'));
            if matches!(next, Some(b'\'' | b'"')) {
                self.skip(b" \t\r\n");
            }
        }
        let start = self.pos;
        match self.peek() {
            Some(q @ (b'\'' | b'"')) => loop {
                self.quoted(q)?;
                let save = (self.pos, self.line);
                self.skip(b" \t\r\n");
                if self.peek() != Some(q) {
                    (self.pos, self.line) = save;
                    return Ok(start..self.pos);
                }
            },
            None | Some(b'\n' | b'[' | b']' | b'#') => {
                self.error(self.line, "a value is missing after '='")
            }
            Some(_) => {
                while let Some(c) = self.peek() {
                    if self.starts("${") {
                        self.brace()?;
                    } else if b" \n\t\r[]#".contains(&c) {
                        break;
                    } else {
                        self.bump();
                    }
                }
                Ok(start..self.pos)
            }
        }
    }
}

impl Outline {
    /// Finds the sections and fields. The first mistake ends the search.
    pub fn new(text: &str) -> Result<Self, SyntaxError> {
        let mut s = Scanner {
            s: text.as_bytes(),
            text,
            pos: 0,
            line: 1,
        };
        let mut out = Self::default();
        let mut open: Vec<usize> = Vec::new();
        loop {
            s.skip(b" \t\r\n");
            let (start, line) = (s.pos, s.line);
            let around = open.last().map(|&i| out.sections[i].path.clone());
            let around = around.unwrap_or_default();
            match s.peek() {
                None => break,
                Some(b'#') => s.until(b"\n"),
                Some(b'[') => {
                    s.bump();
                    s.until(b"]\n");
                    if s.peek() != Some(b']') {
                        return s.error(line, "']' is missing");
                    }
                    s.bump();
                    let inner = &s.text[start + 1..s.pos - 1];
                    let name = inner.trim();
                    let lead = inner.len() - inner.trim_start().len();
                    if name.is_empty() || name == "../" {
                        let Some(i) = open.pop() else {
                            return s.error(line, "this ends a block that was not opened");
                        };
                        out.sections[i].end = start..s.pos;
                        continue;
                    }
                    let skip = if name.starts_with("./") { 2 } else { 0 };
                    let name = &name[skip..];
                    if name.is_empty() || name.contains([' ', '[', '=', '#', '&', '\t']) {
                        return s.error(line, "this is not a name for a block");
                    }
                    let at = start + 1 + lead + skip;
                    open.push(out.sections.len());
                    out.sections.push(Section {
                        path: join(&around, name),
                        header: start..s.pos,
                        name: at..at + name.len(),
                        end: 0..0,
                        line,
                    });
                }
                Some(_) if s.starts("!include") => {
                    s.pos += "!include".len();
                    let from = s.pos;
                    s.until(b"\n#[");
                    let name = s.text[from..s.pos].trim();
                    let at = from + s.text[from..s.pos].find(name).unwrap_or(0);
                    out.includes.push(at..at + name.len());
                }
                Some(_) => {
                    s.until(b" '\"=\n\t\r[]#&;");
                    let mut name = &s.text[start..s.pos];
                    for op in [":override", ":"] {
                        if s.peek() == Some(b'=')
                            && let Some(n) = name.strip_suffix(op)
                        {
                            name = n;
                            break;
                        }
                    }
                    if name.is_empty() {
                        return s.error(line, "a parameter or a block was expected here");
                    }
                    s.skip(b" \t\r");
                    for op in [":override=", ":=", "="] {
                        if s.starts(op) {
                            s.pos += op.len() - 1;
                            break;
                        }
                    }
                    if s.peek() != Some(b'=') {
                        return s.error(line, &format!("'=' is missing after '{name}'"));
                    }
                    s.bump();
                    let value = s.value()?;
                    out.fields.push(Field {
                        path: join(&around, name),
                        span: start..value.end,
                        value,
                        line,
                    });
                }
            }
        }
        match open.last() {
            None => Ok(out),
            Some(&i) => {
                let b = &out.sections[i];
                s.error(b.line, &format!("the block '{}' has no end '[]'", b.path))
            }
        }
    }

    pub fn section(&self, path: &str) -> Option<&Section> {
        self.sections.iter().find(|s| s.path == path)
    }
    pub fn field(&self, path: &str) -> Option<&Field> {
        self.fields.iter().find(|f| f.path == path)
    }
    /// Paths of the blocks directly inside this one, once each; the top ones for an empty path.
    /// Blocks written only as `[A/B]` have an `A` as well.
    pub fn children(&self, path: &str) -> Vec<String> {
        let mut out: Vec<String> = Vec::new();
        for s in &self.sections {
            let rest = match path.is_empty() {
                true => Some(s.path.as_str()),
                false => s.path.strip_prefix(path).and_then(|r| r.strip_prefix('/')),
            };
            if let Some(name) = rest.and_then(|r| r.split('/').next()) {
                let p = join(path, name);
                if !out.contains(&p) {
                    out.push(p);
                }
            }
        }
        out
    }
    /// Parameters directly inside a block.
    pub fn params<'a>(&'a self, path: &'a str) -> impl Iterator<Item = &'a Field> + 'a {
        self.fields.iter().filter(move |f| parent(&f.path) == path)
    }
}

/// Text of a value without its quotes.
pub fn unquote(v: &str) -> String {
    let Some(q) = v.chars().next().filter(|c| matches!(c, '\'' | '"')) else {
        return v.to_string();
    };
    // neighbouring strings are one value
    let mut out = String::new();
    let mut rest = v;
    while let Some(r) = rest.trim_start().strip_prefix(q) {
        let mut end = None;
        let mut escaped = false;
        let mut inner = false;
        for (i, c) in r.char_indices() {
            match c {
                _ if escaped => escaped = false,
                '\\' => escaped = true,
                '"' if q == '\'' => inner = !inner,
                c if c == q && !inner => {
                    end = Some(i);
                    break;
                }
                _ => {}
            }
        }
        let Some(end) = end else {
            out.push_str(r);
            break;
        };
        out.push_str(&r[..end].replace(&format!("\\{q}"), &q.to_string()));
        rest = &r[end + 1..];
    }
    out
}

/// A value as it is written: with quotes if it needs them.
pub fn quote(v: &str) -> String {
    let v = v.trim();
    let whole = v.starts_with("${") && v.ends_with('}') && !v[2..].contains("${");
    if !v.is_empty() && (whole || !v.contains([' ', '\n', '\t', '[', ']', '#', '\'', '"', '='])) {
        return v.to_string();
    }
    match (v.contains('\''), v.contains('"')) {
        (true, false) => format!("\"{v}\""),
        (true, true) => format!("'{}'", v.replace('\'', "\\'")),
        _ => format!("'{v}'"),
    }
}

/// Whether a block may have this name.
pub fn is_name(name: &str) -> bool {
    let bad = |c: char| c.is_whitespace() || "[]=#&/'\";".contains(c);
    !name.is_empty() && !name.contains(bad)
}

/// An input text with its outline and the earlier texts.
#[derive(Clone, Debug, Default)]
pub struct Document {
    text: String,
    outline: Outline,
    error: Option<SyntaxError>,
    past: Vec<String>,
    future: Vec<String>,
    /// The text as last saved.
    saved: String,
}

/// Earlier texts kept.
const HISTORY: usize = 200;

impl Document {
    pub fn new(text: impl Into<String>) -> Self {
        let mut d = Self::default();
        d.put(text.into());
        d.saved.clone_from(&d.text);
        d
    }
    /// The outline of the last text without mistakes stays when the new one has some.
    fn put(&mut self, text: String) {
        match Outline::new(&text) {
            Ok(o) => (self.outline, self.error) = (o, None),
            Err(e) => self.error = Some(e),
        }
        self.text = text;
    }
    pub fn text(&self) -> &str {
        &self.text
    }
    pub fn outline(&self) -> &Outline {
        &self.outline
    }
    /// The mistake that keeps the text from being read. Edits by path are refused until it is
    /// mended, because positions are those of an older text.
    pub fn error(&self) -> Option<&SyntaxError> {
        self.error.as_ref()
    }
    pub fn is_changed(&self) -> bool {
        self.text != self.saved
    }
    pub fn mark_saved(&mut self) {
        self.saved.clone_from(&self.text);
    }

    /// Replaces the text, which can be undone.
    pub fn set_text(&mut self, text: impl Into<String>) {
        let text = text.into();
        if text == self.text {
            return;
        }
        self.past.push(std::mem::take(&mut self.text));
        if self.past.len() > HISTORY {
            self.past.remove(0);
        }
        self.future.clear();
        self.put(text);
    }
    pub fn can_undo(&self) -> bool {
        !self.past.is_empty()
    }
    pub fn can_redo(&self) -> bool {
        !self.future.is_empty()
    }
    pub fn undo(&mut self) -> bool {
        let Some(t) = self.past.pop() else {
            return false;
        };
        self.future.push(std::mem::take(&mut self.text));
        self.put(t);
        true
    }
    pub fn redo(&mut self) -> bool {
        let Some(t) = self.future.pop() else {
            return false;
        };
        self.past.push(std::mem::take(&mut self.text));
        self.put(t);
        true
    }

    /// Value of a parameter without quotes.
    pub fn value(&self, path: &str) -> Option<String> {
        if self.error.is_some() {
            return None;
        }
        let f = self.outline.field(path)?;
        Some(unquote(&self.text[f.value.clone()]))
    }
    /// `type` of a block.
    pub fn class(&self, path: &str) -> Option<String> {
        self.value(&format!("{path}/type"))
    }

    fn ready(&self) -> Result<(), String> {
        match &self.error {
            Some(e) => Err(format!("line {}: {}", e.line, e.message)),
            None => Ok(()),
        }
    }
    fn section(&self, path: &str) -> Result<&Section, String> {
        self.ready()?;
        (self.outline.section(path)).ok_or_else(|| format!("there is no block '{path}'"))
    }
    fn replace(&mut self, at: Range<usize>, with: &str) {
        let mut t = self.text.clone();
        t.replace_range(at, with);
        self.set_text(t);
    }
    fn line_start(&self, at: usize) -> usize {
        self.text[..at].rfind('\n').map_or(0, |i| i + 1)
    }
    /// The lines that a range covers, with the last line end.
    fn lines(&self, r: &Range<usize>) -> Range<usize> {
        let start = self.line_start(r.start);
        // something else on the line stays
        let start = match self.text[start..r.start].trim().is_empty() {
            true => start,
            false => r.start,
        };
        let rest = &self.text[r.end..];
        let line = rest.find('\n').map_or(rest.len(), |i| i + 1);
        let tail = rest[..line].trim();
        match tail.is_empty() || tail.starts_with('#') {
            true => start..r.end + line,
            false => start..r.end,
        }
    }
    fn indent(&self, at: usize) -> String {
        let line = &self.text[self.line_start(at)..at];
        line.chars().take_while(|c| c.is_whitespace()).collect()
    }

    /// Sets a parameter, or removes it with `None`.
    pub fn set(&mut self, path: &str, value: Option<&str>) -> Result<(), String> {
        self.ready()?;
        let found = self.outline.field(path).cloned();
        match (found, value) {
            (Some(f), Some(v)) => {
                if unquote(&self.text[f.value.clone()]) != v {
                    self.replace(f.value, &quote(v));
                }
            }
            (Some(f), None) => {
                let lines = self.lines(&f.span);
                self.replace(lines, "");
            }
            (None, None) => {}
            (None, Some(v)) => {
                let line = format!("{} = {}", leaf(path), quote(v));
                self.insert(parent(path), &line, leaf(path) == "type")?;
            }
        }
        Ok(())
    }

    /// Adds a line to a block: at its start, or after its last parameter.
    fn insert(&mut self, block: &str, line: &str, first: bool) -> Result<(), String> {
        if block.is_empty() {
            let line = format!("{line}\n");
            self.replace(0..0, &line);
            return Ok(());
        }
        let s = self.section(block)?.clone();
        let indent = self.indent(s.header.start) + "  ";
        let last = self.outline.fields.iter().rfind(|f| {
            parent(&f.path) == block && f.span.start > s.header.end && f.span.end < s.end.start
        });
        let after = match last {
            Some(f) if !first => f.span.end,
            _ => s.header.end,
        };
        let rest = &self.text[after..s.end.start];
        let to_line_end = rest.find('\n');
        match to_line_end {
            Some(n) => self.replace(after + n + 1..after + n + 1, &format!("{indent}{line}\n")),
            // `[a] x = 1 []` on one line
            None => self.replace(s.end.start..s.end.start, &format!("{line} ")),
        }
        Ok(())
    }

    /// Adds a block, and the one around it if that is missing. Returns its path.
    pub fn add_block(
        &mut self,
        around: &str,
        name: &str,
        class: Option<&str>,
    ) -> Result<String, String> {
        self.ready()?;
        if !is_name(name) {
            return Err(format!("'{name}' is not a name for a block"));
        }
        let path = join(around, name);
        if self.outline.section(&path).is_some() {
            return Err(format!("there is a block '{path}' already"));
        }
        let mut d = self.clone();
        if !around.is_empty() && d.outline.section(around).is_none() {
            d.add_block(parent(around), leaf(around), None)?;
        }
        let kind = |i: &str| class.map_or(String::new(), |c| format!("{i}  type = {c}\n"));
        let new = if around.is_empty() {
            let mut t = d.text.trim_end().to_string();
            if !t.is_empty() {
                t.push_str("\n\n");
            }
            format!("{t}[{name}]\n{}[]\n", kind(""))
        } else {
            let s = d.section(around)?.clone();
            let i = d.indent(s.header.start) + "  ";
            let mut t = d.text.clone();
            let start = d.line_start(s.end.start);
            let own_line = d.text[start..s.end.start].trim().is_empty();
            let block = format!("{i}[{name}]\n{}{i}[]\n", kind(&i));
            match own_line {
                true => t.insert_str(start, &block),
                false => t.insert_str(
                    s.end.start,
                    &format!("\n{block}{}", d.indent(s.header.start)),
                ),
            }
            t
        };
        self.set_text(new);
        self.ready().map(|()| path)
    }

    /// Removes a block with all it holds.
    pub fn remove_block(&mut self, path: &str) -> Result<(), String> {
        let s = self.section(path)?;
        let all = self.lines(&(s.header.start..s.end.end));
        self.replace(all, "");
        // a block written in several parts
        while self.error.is_none() && self.outline.section(path).is_some() {
            let s = self.section(path)?;
            let all = self.lines(&(s.header.start..s.end.end));
            self.replace(all, "");
        }
        self.ready()
    }

    /// Copies a block behind itself under a new name.
    pub fn copy_block(&mut self, path: &str, name: &str) -> Result<String, String> {
        if !is_name(name) {
            return Err(format!("'{name}' is not a name for a block"));
        }
        let new = join(parent(path), name);
        if self.outline.section(&new).is_some() {
            return Err(format!("there is a block '{new}' already"));
        }
        let s = self.section(path)?;
        let lines = self.lines(&(s.header.start..s.end.end));
        let mut copy = self.text[lines.clone()].to_string();
        copy.replace_range(s.name.start - lines.start..s.name.end - lines.start, name);
        if !copy.ends_with('\n') {
            copy.insert(0, '\n');
        }
        self.replace(lines.end..lines.end, &copy);
        self.ready().map(|()| new)
    }

    /// Gives a block another name. With `references`, the given parameters (paths) that name it
    /// follow. All of it is one step to undo.
    pub fn rename_block(
        &mut self,
        path: &str,
        name: &str,
        references: &[String],
    ) -> Result<String, String> {
        if !is_name(name) {
            return Err(format!("'{name}' is not a name for a block"));
        }
        let new = join(parent(path), name);
        if self.outline.section(&new).is_some() {
            return Err(format!("there is a block '{new}' already"));
        }
        let old = leaf(path).to_string();
        let s = self.section(path)?;
        let mut edits = vec![(s.name.clone(), name.to_string())];
        if self.text[s.name.clone()].contains('/') {
            return Err("a block that is written with its path cannot be renamed here".into());
        }
        for f in &self.outline.fields {
            if references.contains(&f.path) {
                let v = &self.text[f.value.clone()];
                edits.push((f.value.clone(), replace_word(v, &old, name)));
            }
        }
        edits.sort_by_key(|(r, _)| std::cmp::Reverse(r.start));
        let mut t = self.text.clone();
        for (r, with) in edits {
            t.replace_range(r, &with);
        }
        self.set_text(t);
        self.ready().map(|()| new)
    }

    /// Moves a block before or behind its neighbour.
    pub fn move_block(&mut self, path: &str, down: bool) -> Result<(), String> {
        let all = self.outline.children(parent(path));
        let i = all.iter().position(|p| p == path);
        let i = i.ok_or_else(|| format!("there is no block '{path}'"))?;
        let other = match down {
            true => all.get(i + 1),
            false => i.checked_sub(1).and_then(|k| all.get(k)),
        };
        let Some(other) = other.cloned() else {
            return Ok(());
        };
        let (a, b) = (self.section(path)?, self.section(&other)?);
        let range = |s: &Section| self.lines(&(s.header.start..s.end.end));
        let (mut a, mut b) = (range(a), range(b));
        if a.start > b.start {
            std::mem::swap(&mut a, &mut b);
        }
        if a.end > b.start {
            return Err("these blocks are on one line".into());
        }
        let end = |s: &str| if s.ends_with('\n') { "" } else { "\n" };
        let (x, y) = (&self.text[a.clone()], &self.text[b.clone()]);
        let t = format!(
            "{}{y}{}{}{x}{}",
            &self.text[..a.start],
            end(y),
            &self.text[a.end..b.start],
            &self.text[b.end..]
        );
        self.set_text(t);
        self.ready()
    }

    /// Whether a block takes part: `active` and `inactive` of the block around it.
    pub fn is_active(&self, path: &str) -> bool {
        let around = parent(path);
        let list = |key: &str| {
            let p = if around.is_empty() {
                key.to_string()
            } else {
                format!("{around}/{key}")
            };
            self.value(&p)
        };
        let has = |l: &str| l.split_whitespace().any(|n| n == leaf(path));
        let on = list("active").is_none_or(|l| l.trim() == "__all__" || has(&l));
        on && !list("inactive").is_some_and(|l| has(&l))
    }

    /// Switches a block on or off.
    pub fn set_active(&mut self, path: &str, on: bool) -> Result<(), String> {
        self.section(path)?;
        if self.is_active(path) == on {
            return Ok(());
        }
        let around = parent(path);
        let name = leaf(path);
        let mut d = self.clone();
        for (key, wanted) in [("active", on), ("inactive", !on)] {
            let p = if around.is_empty() {
                key.to_string()
            } else {
                format!("{around}/{key}")
            };
            let list = d.value(&p);
            let exists = list.is_some();
            let mut names: Vec<String> = list
                .unwrap_or_default()
                .split_whitespace()
                .map(str::to_string)
                .collect();
            let all = names.iter().any(|n| n == "__all__");
            if key == "active" && (!exists || all) {
                continue;
            }
            names.retain(|n| n != name);
            // `active` alone decides where it is given
            let listed = key == "inactive" && d.is_active(path) == on;
            if wanted && !listed {
                names.push(name.to_string());
            }
            match names.is_empty() && key == "inactive" {
                true => d.set(&p, None)?,
                false => d.set(&p, Some(&names.join(" ")))?,
            }
        }
        self.set_text(d.text);
        self.ready()
    }

    /// A name that no block in `around` has.
    pub fn free_name(&self, around: &str, base: &str) -> String {
        let used = self.outline.children(around);
        let free = |n: &str| !used.iter().any(|u| leaf(u) == n);
        if free(base) {
            return base.to_string();
        }
        (2..)
            .map(|i| format!("{base}_{i}"))
            .find(|n| free(n))
            .unwrap_or_else(|| base.to_string())
    }

    /// Path of the block at a line (from 1), for the cursor of the editor.
    pub fn block_at(&self, line: usize) -> Option<&str> {
        if self.error.is_some() {
            return None;
        }
        let at: usize = (self.text.split_inclusive('\n').take(line - line.min(1)))
            .map(str::len)
            .sum();
        let end = self.text[at..]
            .find('\n')
            .map_or(self.text.len(), |n| at + n);
        (self.outline.sections.iter())
            .rfind(|s| s.header.start <= end && at <= s.end.end)
            .map(|s| s.path.as_str())
    }
}

/// Replaces a name where it stands alone in a value.
pub fn replace_word(value: &str, old: &str, new: &str) -> String {
    let part = |c: char| c.is_alphanumeric() || "_-./:".contains(c);
    let mut out = String::new();
    let mut rest = value;
    while let Some(i) = rest.find(old) {
        let before = rest[..i].chars().next_back().or(out.chars().next_back());
        let after = rest[i + old.len()..].chars().next();
        let alone = !before.is_some_and(part) && !after.is_some_and(part);
        out.push_str(&rest[..i]);
        out.push_str(if alone { new } else { old });
        rest = &rest[i + old.len()..];
    }
    out + rest
}

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Lexing and tree construction.

use crate::{Data, Kind, Node};
use mrs_core::{Error, Loc, Result};
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// Nesting limit for sections, include files and brace expressions (hostile-input guard).
pub(crate) const MAX_DEPTH: usize = 256;

/// Parser behaviour.
#[derive(Clone, Debug)]
pub struct ParseOptions {
    /// Replace `!include file` by the content of the file.
    pub expand_includes: bool,
    /// Directory against which include paths are resolved.
    pub base_dir: PathBuf,
}

impl Default for ParseOptions {
    fn default() -> Self {
        Self {
            expand_includes: false,
            base_dir: PathBuf::from("."),
        }
    }
}

/// Parses `text` without expanding `!include` directives. `name` is used in error messages.
pub fn parse(name: &str, text: &str) -> Result<Node> {
    parse_with(name, text, &ParseOptions::default())
}

/// Reads and parses a file, expanding includes relative to its directory.
pub fn parse_file(path: &Path) -> Result<Node> {
    let bytes = std::fs::read(path)
        .map_err(|e| {
            let full = std::path::absolute(path).unwrap_or_else(|_| path.to_path_buf());
            Error::io(format!("Unable to open file \"{}\". Check to make sure that it exists and that you have read permission. ({e})", full.display()))
        })?;
    let base_dir = path.parent().map(Path::to_path_buf).unwrap_or_default();
    parse_with(
        &path.to_string_lossy(),
        &String::from_utf8_lossy(&bytes),
        &ParseOptions {
            expand_includes: true,
            base_dir,
        },
    )
}

/// Parses `text` with explicit options.
pub fn parse_with(name: &str, text: &str, opts: &ParseOptions) -> Result<Node> {
    let file: Arc<str> = name.into();
    let mut root = Node::new(
        Data::Section {
            name: String::new(),
        },
        Loc {
            file: file.clone(),
            line: 0,
            col: 0,
        },
    );
    // no blank line and no inline comment before the first node
    let mut last = Last {
        file: "".into(),
        line: 0,
    };
    Parser::new(file, text, opts, 0).members(&mut root, false, 0, &mut last)?;
    Ok(root)
}

/// End position of the previously added node; decides on blank lines and inline comments.
struct Last {
    file: Arc<str>,
    line: u32,
}

struct Parser<'a> {
    file: Arc<str>,
    s: &'a [u8],
    text: &'a str,
    pos: usize,
    line: u32,
    line_start: usize,
    opts: &'a ParseOptions,
    include_depth: usize,
}

fn is_blank(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\r')
}

impl<'a> Parser<'a> {
    fn new(file: Arc<str>, text: &'a str, opts: &'a ParseOptions, include_depth: usize) -> Self {
        Self {
            file,
            s: text.as_bytes(),
            text,
            pos: 0,
            line: 1,
            line_start: 0,
            opts,
            include_depth,
        }
    }
    fn loc(&self) -> Loc {
        Loc::new(
            &self.file,
            self.line,
            (self.pos - self.line_start + 1) as u32,
        )
    }
    fn peek(&self) -> Option<u8> {
        self.s.get(self.pos).copied()
    }
    fn bump(&mut self) {
        if self.peek() == Some(b'\n') {
            self.line += 1;
            self.line_start = self.pos + 1;
        }
        self.pos += 1;
    }
    fn blanks(&mut self) {
        while self.peek().is_some_and(is_blank) {
            self.pos += 1;
        }
    }
    fn space(&mut self) {
        while self.peek().is_some_and(|c| is_blank(c) || c == b'\n') {
            self.bump();
        }
    }
    fn starts(&self, t: &str) -> bool {
        self.s[self.pos..].starts_with(t.as_bytes())
    }
    fn unexpected(&self, expecting: &str) -> Error {
        let what = match self.peek() {
            None => "end of file".to_string(),
            Some(b'\n') => "end of line".to_string(),
            Some(b'[') => "[".to_string(),
            Some(b'#') => "comment".to_string(),
            Some(_) => "invalid token".to_string(),
        };
        let tail = if expecting.is_empty() {
            String::new()
        } else {
            format!(", expecting {expecting}")
        };
        Error::input(format!("syntax error, unexpected {what}{tail}")).at(&self.loc())
    }

    /// Parses members of `parent` until its terminator (or the end of input at top level).
    fn members(
        &mut self,
        parent: &mut Node,
        in_section: bool,
        depth: usize,
        last: &mut Last,
    ) -> Result<()> {
        self.check_depth(depth)?;
        loop {
            self.space();
            let loc = self.loc();
            match self.peek() {
                None if in_section => {
                    let m = "syntax error, unexpected end of file, expecting block terminator";
                    return Err(Error::input(m).at(&parent.loc));
                }
                None => return Ok(()),
                Some(b'#') => self.comment(parent, loc, last),
                Some(b'[') => {
                    if self.terminator() {
                        if in_section {
                            last.line = self.line;
                            last.file = self.file.clone();
                            return Ok(());
                        }
                        return Err(
                            Error::input("syntax error, unexpected block terminator").at(&loc)
                        );
                    }
                    self.section(parent, loc, depth, last)?;
                }
                Some(_) if self.starts("!include") => self.include(parent, loc, depth, last)?,
                Some(_) => self.field(parent, loc, depth, last)?,
            }
        }
    }

    fn check_depth(&self, depth: usize) -> Result<()> {
        if depth > MAX_DEPTH {
            return Err(Error::input("sections are nested too deeply").at(&self.loc()));
        }
        Ok(())
    }

    fn comment(&mut self, parent: &mut Node, loc: Loc, last: &mut Last) {
        let start = self.pos;
        while self.peek().is_some_and(|c| c != b'\n') {
            self.pos += 1;
        }
        let text = self.text[start..self.pos]
            .trim_end_matches('\r')
            .to_string();
        let same_file = last.file == loc.file;
        let inline = same_file && loc.line == last.line && !parent.children.is_empty();
        if !inline {
            blank_if_gap(parent, &loc, last);
        }
        let line = loc.line;
        let node = Node::new(Data::Comment { text, inline }, loc);
        match parent.children.last_mut() {
            Some(prev) if inline => prev.children.push(node),
            _ => parent.children.push(node),
        }
        *last = Last {
            file: self.file.clone(),
            line,
        };
    }

    /// Consumes `[]`, `[ ]` or `[../]` if present.
    fn terminator(&mut self) -> bool {
        let mut i = self.pos + 1;
        let skip = |i: &mut usize| {
            while self.s.get(*i) == Some(&b' ') {
                *i += 1;
            }
        };
        skip(&mut i);
        if self.s[i.min(self.s.len())..].starts_with(b"../") {
            i += 3;
            skip(&mut i);
        }
        if self.s.get(i) == Some(&b']') {
            self.pos = i + 1;
            return true;
        }
        false
    }

    fn section(
        &mut self,
        parent: &mut Node,
        loc: Loc,
        depth: usize,
        last: &mut Last,
    ) -> Result<()> {
        self.pos += 1;
        self.blanks();
        if self.starts("./") {
            self.pos += 2;
            self.blanks();
        }
        let start = self.pos;
        while self.peek().is_some_and(|c| !b" \n[]=#&\t\r".contains(&c)) {
            self.pos += 1;
        }
        let name = self.text[start..self.pos].to_string();
        if name.is_empty() {
            return Err(self.unexpected("object name"));
        }
        self.blanks();
        if self.peek() != Some(b']') {
            return Err(self.unexpected("]"));
        }
        self.pos += 1;

        let mut names: Vec<&str> = name.split('/').filter(|s| !s.is_empty()).collect();
        if names.is_empty() {
            names.push(&name);
        }
        self.check_depth(depth + names.len())?;
        let parent_loc = parent.loc.clone();
        let mut target = parent;
        for n in &names {
            target = subsection(target, n, &loc, last);
        }
        let result = self.members(target, true, depth + names.len(), last);
        // Upstream reports an unterminated block together with every block that encloses it.
        result.map_err(|e| {
            if depth == 0 || !e.message.ends_with("expecting block terminator") {
                return e;
            }
            let outer = Error::input(e.message.clone()).at(&parent_loc);
            Error::input(format!("{e}\n{outer}"))
        })
    }

    fn include(
        &mut self,
        parent: &mut Node,
        loc: Loc,
        depth: usize,
        last: &mut Last,
    ) -> Result<()> {
        let start = self.pos;
        self.pos += "!include".len();
        self.blanks();
        let path_start = self.pos;
        while self.peek().is_some_and(|c| !b"\n#[".contains(&c)) {
            self.pos += 1;
        }
        let path = self.text[path_start..self.pos].trim();
        if path.is_empty() {
            return Err(self.unexpected("file name"));
        }
        if !self.opts.expand_includes {
            blank_if_gap(parent, &loc, last);
            let text = self.text[start..self.pos].trim_end().to_string();
            *last = Last {
                file: self.file.clone(),
                line: loc.line,
            };
            parent.children.push(Node::new(Data::Include { text }, loc));
            return Ok(());
        }
        if self.include_depth >= 32 {
            return Err(Error::input(format!("file '{path}' creates circular include")).at(&loc));
        }
        let full = self.opts.base_dir.join(path);
        let bytes = std::fs::read(&full)
            .map_err(|_| Error::input(format!("could not find '{path}'")).at(&loc))?;
        let text = String::from_utf8_lossy(&bytes);
        let opts = ParseOptions {
            expand_includes: true,
            base_dir: full.parent().map(Path::to_path_buf).unwrap_or_default(),
        };
        let file: Arc<str> = full.to_string_lossy().into_owned().into();
        Parser::new(file, &text, &opts, self.include_depth + 1).members(parent, false, depth, last)
    }

    fn field(&mut self, parent: &mut Node, loc: Loc, depth: usize, last: &mut Last) -> Result<()> {
        let start = self.pos;
        while self
            .peek()
            .is_some_and(|c| !b" '\"=\n\t\r[]#&;".contains(&c))
        {
            self.pos += 1;
        }
        // `key:=value` and `key:override=value`: the operator is not part of the key
        let mut key = &self.text[start..self.pos];
        for op in [":override", ":"] {
            if let Some(k) = key.strip_suffix(op).filter(|_| self.peek() == Some(b'=')) {
                self.pos -= op.len();
                key = k;
                break;
            }
        }
        if key.is_empty() {
            return Err(self.unexpected(""));
        }
        self.blanks();
        let overrides = if self.starts(":override=") {
            self.pos += ":override=".len();
            true
        } else if self.starts(":=") {
            self.pos += 2;
            true
        } else if self.peek() == Some(b'=') {
            self.pos += 1;
            false
        } else {
            return Err(self.unexpected("="));
        };
        self.blanks();
        if self.peek() == Some(b'\n') {
            // a quoted value may start on the next line
            let next = self.s[self.pos + 1..]
                .iter()
                .find(|c| !matches!(c, b' ' | b'\t'));
            if matches!(next, Some(b'\'' | b'"')) {
                self.space();
            }
        }
        let value_col = (self.pos - self.line_start + 1) as u32;
        let (value, kind) = self.value()?;
        let line = loc.line;
        let last_line = self.line;

        let mut names: Vec<&str> = key.split('/').filter(|s| !s.is_empty()).collect();
        let name = names.pop().unwrap_or(key).to_string();
        self.check_depth(depth + names.len())?;
        let mut target = parent;
        for n in names {
            target = subsection(target, n, &loc, last);
        }
        let new = Node::new(
            Data::Field {
                name: name.clone(),
                value,
                kind,
                overrides,
                value_col,
            },
            loc,
        );
        let found = target.children.iter().position(|c| c.name() == name);
        match found.map(|i| (i, &target.children[i].data)) {
            Some((i, Data::Field { overrides: old, .. })) => match (*old, overrides) {
                (false, true) => target.children[i] = new,
                (true, true) => {
                    return Err(Error::input(format!(
                        "'{name}' specified more than once with override syntax"
                    ))
                    .at(&target.children[i].loc));
                }
                (true, false) => {}
                (false, false) => {
                    target.children.push(new);
                    *last = Last {
                        file: self.file.clone(),
                        line: last_line,
                    };
                }
            },
            _ => {
                let at = Loc::new(&self.file, line, 0);
                blank_if_gap(target, &at, last);
                target.children.push(new);
                *last = Last {
                    file: self.file.clone(),
                    line: last_line,
                };
            }
        }
        Ok(())
    }

    fn value(&mut self) -> Result<(String, Kind)> {
        match self.peek() {
            Some(q @ (b'\'' | b'"')) => {
                let quote = q as char;
                let mut chain = String::from(quote);
                loop {
                    self.quoted(q, &mut chain)?;
                    // adjacent literals, possibly on following lines, are concatenated
                    let save = (self.pos, self.line, self.line_start);
                    self.space();
                    if self.peek() != Some(q) {
                        (self.pos, self.line, self.line_start) = save;
                        break;
                    }
                }
                chain.push(quote);
                Ok((chain, Kind::Str))
            }
            None | Some(b'\n' | b'[' | b']' | b'#') => Err(self.unexpected("value")),
            Some(_) => {
                let start = self.pos;
                while let Some(c) = self.peek() {
                    if self.starts("${") {
                        self.brace(0)?;
                    } else if b" \n\t\r[]#".contains(&c) {
                        break;
                    } else {
                        self.pos += 1;
                    }
                }
                let v = &self.text[start..self.pos];
                Ok((v.to_string(), classify(v)))
            }
        }
    }

    fn quoted(&mut self, q: u8, out: &mut String) -> Result<()> {
        let open = self.loc();
        self.pos += 1;
        let start = self.pos;
        while let Some(c) = self.peek() {
            if c == b'\\' && self.pos + 1 < self.s.len() {
                self.bump();
                self.bump();
            } else if c == q {
                out.push_str(&self.text[start..self.pos]);
                self.pos += 1;
                return Ok(());
            } else if q == b'\'' && c == b'"' {
                // a double-quoted element of an array may contain single quotes
                match self.s[self.pos + 1..].iter().position(|&c| c == b'"') {
                    Some(n) => {
                        let end = self.pos + n + 2;
                        while self.pos < end {
                            self.bump();
                        }
                    }
                    None => break,
                }
            } else {
                self.bump();
            }
        }
        Err(Error::input("syntax error, unexpected end of file, unterminated string").at(&open))
    }

    fn brace(&mut self, depth: usize) -> Result<()> {
        let open = self.loc();
        if depth > MAX_DEPTH {
            return Err(Error::input("brace expressions are nested too deeply").at(&open));
        }
        self.pos += 2;
        while let Some(c) = self.peek() {
            if self.starts("${") {
                self.brace(depth + 1)?;
            } else if c == b'}' {
                self.pos += 1;
                return Ok(());
            } else {
                self.bump();
            }
        }
        Err(Error::input("missing closing '}' in brace expression").at(&open))
    }
}

fn blank_if_gap(parent: &mut Node, loc: &Loc, last: &Last) {
    if last.file == loc.file && loc.line > last.line + 1 {
        parent.children.push(Node::new(Data::Blank, loc.clone()));
    }
}

/// Finds or creates the child section `name`.
fn subsection<'n>(parent: &'n mut Node, name: &str, loc: &Loc, last: &mut Last) -> &'n mut Node {
    let found = parent
        .children
        .iter()
        .position(|c| c.is_section() && c.name() == name);
    let i = found.unwrap_or_else(|| {
        blank_if_gap(parent, loc, last);
        *last = Last {
            file: loc.file.clone(),
            line: loc.line,
        };
        parent.children.push(Node::new(
            Data::Section {
                name: name.to_string(),
            },
            loc.clone(),
        ));
        parent.children.len() - 1
    });
    &mut parent.children[i]
}

/// Token class of an unquoted value.
pub(crate) fn classify(v: &str) -> Kind {
    let digits = v.strip_prefix(['-', '+']).unwrap_or(v);
    if !digits.is_empty() && digits.bytes().all(|c| c.is_ascii_digit()) {
        Kind::Int
    } else if digits.starts_with(|c: char| c.is_ascii_digit() || c == '.')
        && v.parse::<f64>().is_ok()
    {
        Kind::Float
    } else if crate::to_bool(v).is_some() {
        Kind::Bool
    } else {
        Kind::Str
    }
}

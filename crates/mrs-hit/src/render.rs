// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Canonical text form, equivalent to `hit format` with the default style except that comments
//! behind a block terminator or an `!include` stay there and `:=` is preserved.

use crate::{Data, Node, quote_char};

const LINE_LENGTH: i64 = 100;

/// Renders a tree with two-space indentation and `[]` terminators.
pub fn format(root: &Node) -> String {
    let mut s = String::new();
    render(root, 0, &mut s);
    s.strip_prefix('\n').map(str::to_string).unwrap_or(s)
}

fn render(n: &Node, indent: usize, out: &mut String) {
    let pad = |out: &mut String| {
        out.push('\n');
        out.push_str(&"  ".repeat(indent));
    };
    match &n.data {
        Data::Section { name } => {
            let root = name.is_empty();
            if !root {
                pad(out);
                out.push_str(&format!("[{name}]"));
            }
            // An inline comment directly below a section followed its `[]`. Upstream's formatter
            // prints it before the terminator, which moves it one level deeper on every pass.
            let trailing = |c: &&Node| matches!(c.data, Data::Comment { inline: true, .. });
            for c in n.children.iter().filter(|c| !trailing(c)) {
                render(c, indent + usize::from(!root), out);
            }
            if !root {
                pad(out);
                out.push_str("[]");
            }
            for c in n.children.iter().filter(trailing) {
                render(c, indent, out);
            }
        }
        Data::Field {
            name,
            value,
            value_col,
            overrides,
            ..
        } => {
            pad(out);
            out.push_str(name);
            let op = if *overrides { " := " } else { " = " };
            out.push_str(op);
            let prefix = indent * 2 + name.len() + op.len();
            value_text(value, i64::from(*value_col), prefix, out);
            for c in &n.children {
                render(c, indent + 1, out);
            }
        }
        Data::Comment { text, inline: true } => {
            out.push(' ');
            out.push_str(text);
        }
        Data::Comment { text, .. } | Data::Include { text } => {
            pad(out);
            out.push_str(text);
            for c in &n.children {
                render(c, indent, out);
            }
        }
        Data::Blank => out.push('\n'),
    }
}

/// Port of `hit::formatValue`: long double-quoted strings are split at spaces, multi-line ones
/// are re-indented, and values that need quotes get them.
fn value_text(v: &str, value_col: i64, prefix: usize, s: &mut String) {
    let max = LINE_LENGTH - prefix as i64 - 1;
    if quote_char(v) == Some('"') && max > 0 && v.len() > 2 {
        if !v.contains('\n') {
            split_long(&v[1..v.len() - 1], max as usize, prefix, s);
        } else {
            reindent(v, prefix as i64 - value_col, s);
        }
    } else if v.is_empty() {
        s.push_str("''");
    } else if quote_char(v).is_none()
        && v.contains(['\n', '\r', ' ', '\t'])
        // quotes and escapes inside a brace expression would change the meaning of the added
        // quotes; the expression can stand as it is
        && !v.contains(['\'', '"', '\\'])
    {
        s.push_str(&format!("'{v}'"));
    } else {
        s.push_str(v);
    }
}

fn split_long(text: &str, max: usize, prefix: usize, s: &mut String) {
    let b = text.as_bytes();
    let mut pos = 0;
    let chunk = |from: usize, to: usize, s: &mut String| {
        if from > 0 {
            s.push('\n');
            s.push_str(&" ".repeat(prefix));
        }
        s.push_str(&format!("\"{}\"", String::from_utf8_lossy(&b[from..to])));
    };
    while pos + max < b.len() {
        let mut end = pos + max;
        while end > pos && !matches!(b[end], b' ' | b'\t') {
            end -= 1;
        }
        if end == pos {
            end = pos + max;
        }
        end = (end + 1).min(b.len());
        // an escape sequence and a character stay in one piece
        let escaped = |end: usize| {
            let slashes = b[pos..end]
                .iter()
                .rev()
                .take_while(|&&c| c == b'\\')
                .count();
            slashes % 2 == 1
        };
        while end < b.len() && (!text.is_char_boundary(end) || escaped(end)) {
            end += 1;
        }
        chunk(pos, end, s);
        pos = end;
    }
    if pos < b.len() {
        chunk(pos, b.len(), s);
    }
}

fn reindent(v: &str, delta: i64, s: &mut String) {
    for (i, line) in v.split_inclusive('\n').enumerate() {
        if i == 0 {
            s.push_str(line);
        } else if delta < 0 {
            let lead = line
                .bytes()
                .take_while(|c| matches!(c, b' ' | b'\t'))
                .count();
            let cut = lead.min((-delta - 1).max(0) as usize);
            s.push_str(&line[cut..]);
        } else {
            s.push_str(&" ".repeat(delta as usize + 1));
            s.push_str(line);
        }
    }
}

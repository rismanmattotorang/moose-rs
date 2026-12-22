// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Test cases of a `tests` file.

use mrs_hit::Node;
use std::collections::BTreeMap;

/// One test with the parameters written in the spec, as text.
#[derive(Clone, Debug)]
pub struct Case {
    /// Name inside the file, groups included: `group/test`.
    pub name: String,
    pub params: BTreeMap<String, String>,
}

impl Case {
    pub fn get(&self, k: &str) -> Option<&str> {
        self.params.get(k).map(String::as_str)
    }
    pub fn list(&self, k: &str) -> Vec<String> {
        self.get(k)
            .map(|v| v.split_whitespace().map(str::to_string).collect())
            .unwrap_or_default()
    }
    pub fn flag(&self, k: &str, default: bool) -> bool {
        self.get(k)
            .map_or(default, |v| mrs_hit::to_bool(v).unwrap_or(true))
    }
    pub fn num(&self, k: &str, default: f64) -> f64 {
        self.get(k)
            .and_then(|v| v.trim().parse().ok())
            .unwrap_or(default)
    }
    pub fn tester(&self) -> &str {
        self.get("type").unwrap_or("")
    }
}

/// Test cases of a parsed spec file, including those nested in requirement groups.
pub fn cases(spec: &Node) -> Vec<Case> {
    fn go(n: &Node, path: &str, out: &mut Vec<Case>) {
        for c in n.sections() {
            let name = if path.is_empty() {
                c.name().into()
            } else {
                format!("{path}/{}", c.name())
            };
            if c.str("type").is_some() {
                let params = c
                    .fields()
                    .filter_map(|f| Some((f.name().to_string(), f.text()?)))
                    .collect();
                out.push(Case {
                    name: name.clone(),
                    params,
                });
            }
            go(c, &name, out);
        }
    }
    let mut out = Vec::new();
    for t in spec.sections() {
        go(t, "", &mut out);
    }
    out
}

/// Splits command line arguments as a POSIX shell does, without expansions.
pub fn shell_words(s: &str) -> Vec<String> {
    let (mut out, mut cur, mut open, mut quote) = (Vec::new(), String::new(), false, None);
    let mut it = s.chars();
    while let Some(c) = it.next() {
        match (quote, c) {
            (None, '\'' | '"') => (quote, open) = (Some(c), true),
            (Some(q), c) if q == c => quote = None,
            (None | Some('"'), '\\') => {
                let n = it.next().unwrap_or('\\');
                // inside double quotes a backslash only escapes special characters
                if quote.is_some() && !"\"\\$`".contains(n) {
                    cur.push('\\');
                }
                cur.push(n);
                open = true;
            }
            (None, c) if c.is_whitespace() => {
                if open {
                    out.push(std::mem::take(&mut cur));
                }
                open = false;
            }
            (_, c) => {
                cur.push(c);
                open = true;
            }
        }
    }
    if open {
        out.push(cur);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nested_cases() {
        let t = "[Tests]\n design = a\n [g]\n requirement = r\n [a]\n type = Exodiff\n input = 'a.i'\n[]\n[]\n[b]\ntype = RunApp\nskip = 'why'\n[]\n[]";
        let c = cases(&mrs_hit::parse("tests", t).unwrap());
        assert_eq!(
            c.iter().map(|c| c.name.as_str()).collect::<Vec<_>>(),
            ["g/a", "b"]
        );
        assert_eq!(c[1].get("skip"), Some("why"));
        assert!(c[1].flag("map", true));
    }
    #[test]
    fn words() {
        assert_eq!(
            shell_words(r#"a=1 b='x y' c="p \"q\"" ''"#),
            ["a=1", "b=x y", "c=p \"q\"", ""]
        );
        assert!(shell_words("  ").is_empty());
    }
}

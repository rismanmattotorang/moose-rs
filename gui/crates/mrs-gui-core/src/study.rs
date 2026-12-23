// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Parameter studies: one input, solved for several values.

use serde::{Deserialize, Serialize};

/// A parameter and the values it takes.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Sweep {
    pub path: String,
    pub values: Vec<String>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Study {
    pub sweeps: Vec<Sweep>,
    /// Values are taken side by side instead of in all combinations.
    pub together: bool,
}

/// Runs in one study.
pub const MOST_RUNS: usize = 500;

/// Values from text: a list (`1 2 5`), or `from:to:number`, or `from:to:number log`.
pub fn values(text: &str) -> Result<Vec<String>, String> {
    let text = text.trim();
    let (body, log) = match text.strip_suffix("log") {
        Some(t) => (t.trim(), true),
        None => (text, false),
    };
    let parts: Vec<&str> = body.split(':').map(str::trim).collect();
    let [from, to, n] = parts.as_slice() else {
        let list: Vec<String> = text.split([' ', ',', ';']).map(str::to_string).collect();
        let list: Vec<String> = list.into_iter().filter(|s| !s.is_empty()).collect();
        return match list.is_empty() {
            true => Err("give at least one value".into()),
            false => Ok(list),
        };
    };
    let real = |s: &str| {
        let v = s.parse::<f64>().ok().filter(|v| v.is_finite());
        v.ok_or_else(|| format!("'{s}' is not a number"))
    };
    let (a, b) = (real(from)?, real(to)?);
    let n: usize = n
        .parse()
        .map_err(|_| format!("'{n}' is not a number of values"))?;
    if n == 0 || n > MOST_RUNS {
        return Err(format!("the number of values is from 1 to {MOST_RUNS}"));
    }
    if log && !(a > 0.0 && b > 0.0) {
        return Err("a logarithmic range needs positive ends".into());
    }
    Ok((0..n)
        .map(|i| {
            let t = if n > 1 {
                i as f64 / (n - 1) as f64
            } else {
                0.0
            };
            let v = match log {
                _ if i == 0 => a,
                _ if i == n - 1 => b,
                true => (a.ln() + t * (b.ln() - a.ln())).exp(),
                false => a + t * (b - a),
            };
            mrs_core::short(v)
        })
        .collect())
}

impl Study {
    /// The values of each run, in the order of the sweeps. The last sweep changes fastest.
    pub fn cases(&self) -> Result<Vec<Vec<String>>, String> {
        if self.sweeps.is_empty() {
            return Err("choose a parameter first".into());
        }
        if let Some(s) = self.sweeps.iter().find(|s| s.values.is_empty()) {
            return Err(format!("'{}' has no values", s.path));
        }
        let cases = if self.together {
            let n = self.sweeps[0].values.len();
            if self.sweeps.iter().any(|s| s.values.len() != n) {
                return Err("parameters that change together need equally many values".into());
            }
            (0..n)
                .map(|i| self.sweeps.iter().map(|s| s.values[i].clone()).collect())
                .collect()
        } else {
            let n = (self.sweeps.iter()).try_fold(1usize, |n, s| n.checked_mul(s.values.len()));
            if n.is_none_or(|n| n > MOST_RUNS) {
                return Err(format!("a study has at most {MOST_RUNS} runs"));
            }
            let mut all: Vec<Vec<String>> = vec![Vec::new()];
            for s in &self.sweeps {
                let longer = |c: &Vec<String>| {
                    let c = c.clone();
                    let add = move |v: &String| [c.as_slice(), std::slice::from_ref(v)].concat();
                    s.values.iter().map(add).collect::<Vec<_>>()
                };
                all = all.iter().flat_map(longer).collect();
            }
            all
        };
        Ok(cases)
    }
}

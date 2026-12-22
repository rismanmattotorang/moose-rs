// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! CSV tables with one header line.

use mrs_core::{Error, Result};
use std::path::Path;

/// Named columns of numbers.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Table {
    pub header: Vec<String>,
    /// `columns[c][row]`
    pub columns: Vec<Vec<f64>>,
}

impl Table {
    pub fn read(path: &Path) -> Result<Self> {
        let text = std::fs::read_to_string(path)
            .map_err(|e| Error::io(format!("cannot read '{}': {e}", path.display())))?;
        Self::parse(&text).map_err(|e| Error::io(format!("{}: {}", path.display(), e.message)))
    }

    pub fn parse(text: &str) -> Result<Self> {
        let mut lines = text.lines().map(str::trim).filter(|l| !l.is_empty());
        let split =
            |l: &str| -> Vec<String> { l.split(',').map(|c| c.trim().to_string()).collect() };
        let header = split(
            lines
                .next()
                .ok_or_else(|| Error::io("the CSV file is empty"))?,
        );
        let mut columns = vec![Vec::new(); header.len()];
        for (n, l) in lines.enumerate() {
            let cells = split(l);
            if cells.len() != header.len() {
                return Err(Error::io(format!(
                    "row {} has {} cells, expected {}",
                    n + 1,
                    cells.len(),
                    header.len()
                )));
            }
            for (c, v) in columns.iter_mut().zip(&cells) {
                // text counts as zero, as in csvdiff of MOOSE
                c.push(v.parse().unwrap_or(0.0));
            }
        }
        Ok(Self { header, columns })
    }
}

/// `%e` of C, with six decimals.
pub fn scientific(x: f64) -> String {
    exponential(x, 6)
}

/// `%e` of C with `decimals` digits after the point.
pub fn exponential(x: f64, decimals: usize) -> String {
    let s = format!("{x:.decimals$e}");
    match s.split_once('e') {
        Some((m, e)) => {
            let n: i32 = e.parse().unwrap_or(0);
            format!("{m}e{}{:02}", if n < 0 { '-' } else { '+' }, n.abs())
        }
        None => s,
    }
}

/// Formats a number the way C++ streams do with `precision` significant digits.
pub fn number(x: f64, precision: usize) -> String {
    if !x.is_finite() {
        return if x.is_nan() {
            "nan".into()
        } else if x > 0.0 {
            "inf".into()
        } else {
            "-inf".into()
        };
    }
    if x == 0.0 {
        return "0".into();
    }
    let p = precision.max(1);
    let s = format!("{:.*e}", p - 1, x);
    let (m, e) = s.split_once('e').unwrap_or((&s, "0"));
    let e: i32 = e.parse().unwrap_or(0);
    let trim = |s: &str| {
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            s.to_string()
        }
    };
    if e < -4 || e >= p as i32 {
        let sign = if e < 0 { '-' } else { '+' };
        format!("{}e{sign}{:02}", trim(m), e.abs())
    } else {
        trim(&format!("{:.*}", (p as i32 - 1 - e).max(0) as usize, x))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_follow_general_format() {
        for (x, s) in [
            (0.1, "0.1"),
            (1.0, "1"),
            (1e-5, "1e-05"),
            (123456.789, "123456.789"),
            (1.0 / 3.0, "0.33333333333333"),
            (1.5e20, "1.5e+20"),
            (-2.5, "-2.5"),
            (100.0, "100"),
        ] {
            assert_eq!(number(x, 14), s);
        }
    }

    #[test]
    fn tables() {
        let t = Table::parse("time,a\n0,1\n0.5,2e-3\n").unwrap();
        assert_eq!(t.columns, [vec![0.0, 0.5], vec![1.0, 2e-3]]);
        let t = Table::parse("time,a\n1,word\n").unwrap();
        assert_eq!(t.columns, [[1.0], [0.0]]);
        assert!(Table::parse("time,a\n0\n").is_err());
        assert!(Table::parse("").is_err());
    }
}

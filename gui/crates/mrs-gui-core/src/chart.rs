// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE (python/peacock) at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Tables from CSV files, and curves of them.
//!
//! Corresponds to `PostprocessorViewer` of Peacock. A curve with very many points is reduced
//! per column of pixels to its first, smallest, largest and last value, so that no spike is
//! lost (`SPECS.md` §19.2, decision D16).

use crate::colour::{DISTINCT, Rgb};
use serde::{Deserialize, Serialize};
use std::fmt::Write as _;

/// Columns of numbers with names.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Table {
    pub names: Vec<String>,
    pub columns: Vec<Vec<f64>>,
}

impl Table {
    /// Reads comma-separated text. Lines that are cut short, as at the end of a file that is
    /// being written, are left out.
    pub fn parse(text: &str) -> Self {
        let mut lines = text.lines();
        let names: Vec<String> = match lines.next() {
            Some(l) => l.split(',').map(|n| n.trim().to_string()).collect(),
            None => return Self::default(),
        };
        let mut columns = vec![Vec::new(); names.len()];
        for l in lines {
            let row: Vec<&str> = l.split(',').collect();
            if row.len() == names.len() {
                for (c, v) in columns.iter_mut().zip(row) {
                    c.push(v.trim().parse().unwrap_or(f64::NAN));
                }
            }
        }
        Self { names, columns }
    }
    pub fn column(&self, name: &str) -> Option<&[f64]> {
        let i = self.names.iter().position(|n| n == name)?;
        self.columns.get(i).map(Vec::as_slice)
    }
    pub fn rows(&self) -> usize {
        self.columns.first().map_or(0, Vec::len)
    }
    pub fn to_csv(&self) -> String {
        let mut out = self.names.join(",") + "\n";
        for i in 0..self.rows() {
            let row: Vec<String> = self.columns.iter().map(|c| c[i].to_string()).collect();
            out += &(row.join(",") + "\n");
        }
        out
    }
    /// The column that others are drawn over: `time`, or a coordinate, or the first.
    pub fn default_x(&self) -> usize {
        let find = |n: &str| self.names.iter().position(|m| m == n);
        (find("time").or_else(|| find("arc_length")))
            .or_else(|| find("x").filter(|&i| spread(&self.columns[i]) > 0.0))
            .unwrap_or(0)
    }
}

fn spread(v: &[f64]) -> f64 {
    let (lo, hi) = limits(v.iter().copied());
    hi - lo
}
fn limits(v: impl Iterator<Item = f64>) -> (f64, f64) {
    v.filter(|x| x.is_finite())
        .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), x| {
            (a.min(x), b.max(x))
        })
}

/// At most four points for each of `width` columns: the first, smallest, largest and last.
pub fn reduce(points: &[[f64; 2]], x: (f64, f64), width: usize) -> Vec<[f64; 2]> {
    if points.len() <= 4 * width || !(x.1 > x.0) {
        return points.to_vec();
    }
    let column = |p: &[f64; 2]| ((p[0] - x.0) / (x.1 - x.0) * width as f64).floor();
    let mut out = Vec::new();
    for group in points.chunk_by(|a, b| column(a) == column(b)) {
        let by = |i: &usize, j: &usize| group[*i][1].total_cmp(&group[*j][1]);
        let finite = || (0..group.len()).filter(|&i| group[i][1].is_finite());
        let mut keep = vec![0, group.len() - 1];
        keep.extend(finite().min_by(by));
        keep.extend(finite().max_by(by));
        keep.sort_unstable();
        keep.dedup();
        out.extend(keep.into_iter().map(|i| group[i]));
    }
    out
}

/// A curve.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Series {
    pub name: String,
    pub points: Vec<[f64; 2]>,
}

#[derive(Clone, Debug, Default, PartialEq)]
pub struct Chart {
    pub title: String,
    pub x_label: String,
    pub series: Vec<Series>,
    pub log_y: bool,
    /// Draws a dot at each point.
    pub dots: bool,
}

/// A mark on an axis.
#[derive(Clone, Debug, PartialEq)]
pub struct Tick {
    pub at: f32,
    pub label: String,
}

/// A chart laid out in a box; positions are in pixels from its upper left corner.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Plot {
    pub width: f32,
    pub height: f32,
    /// Left, top, right and bottom of the area with the curves.
    pub area: [f32; 4],
    pub x_ticks: Vec<Tick>,
    pub y_ticks: Vec<Tick>,
    /// Curves as connected pieces, by series.
    pub lines: Vec<(usize, Vec<[f32; 2]>)>,
    pub x_range: (f64, f64),
    pub y_range: (f64, f64),
    pub log_y: bool,
}

/// Colour of a series.
pub fn colour(i: usize) -> Rgb {
    DISTINCT[i % DISTINCT.len()]
}

/// Round values in a range, about `n` of them.
pub fn ticks(lo: f64, hi: f64, n: usize) -> Vec<f64> {
    if !(hi > lo) || !(hi - lo).is_finite() || n == 0 {
        return vec![lo];
    }
    let rough = (hi - lo) / n as f64;
    let power = 10f64.powf(rough.log10().floor());
    let step = [1.0, 2.0, 5.0, 10.0]
        .into_iter()
        .map(|m| m * power)
        .find(|s| *s >= rough * 0.999)
        .unwrap_or(10.0 * power);
    let first = (lo / step - 1e-9).ceil() as i64;
    let last = (hi / step + 1e-9).floor() as i64;
    if last - first > 1000 {
        return vec![lo];
    }
    (first..=last).map(|i| i as f64 * step).collect()
}

/// A number short enough for an axis.
pub fn label(v: f64) -> String {
    if v == 0.0 {
        return "0".into();
    }
    mrs_core::short(v)
}

impl Chart {
    /// Limits of the data; a logarithmic axis has positive values only.
    fn ranges(&self) -> Option<((f64, f64), (f64, f64))> {
        let usable =
            |p: &&[f64; 2]| p[0].is_finite() && p[1].is_finite() && (!self.log_y || p[1] > 0.0);
        let all = || self.series.iter().flat_map(|s| &s.points).filter(usable);
        let x = limits(all().map(|p| p[0]));
        let y = limits(all().map(|p| p[1]));
        if x.0 > x.1 {
            return None;
        }
        let wide = |(a, b): (f64, f64)| match a == b {
            true => (a - a.abs().max(1.0) * 0.5, b + b.abs().max(1.0) * 0.5),
            false => (a, b),
        };
        let y = match self.log_y {
            true => {
                let (a, b) = (y.0.log10().floor(), y.1.log10().ceil());
                (10f64.powf(a), 10f64.powf(if a == b { b + 1.0 } else { b }))
            }
            false => {
                let (a, b) = wide(y);
                (a - 0.04 * (b - a), b + 0.04 * (b - a))
            }
        };
        Some((wide(x), y))
    }

    pub fn layout(&self, width: f32, height: f32) -> Plot {
        let mut p = Plot {
            width,
            height,
            area: [
                64.0,
                10.0,
                (width - 22.0).max(65.0),
                (height - 38.0).max(11.0),
            ],
            log_y: self.log_y,
            ..Plot::default()
        };
        let Some((x, y)) = self.ranges() else {
            return p;
        };
        (p.x_range, p.y_range) = (x, y);
        let across = (p.area[2] - p.area[0]) as usize;
        let down = p.area[3] - p.area[1];
        // numbers that count something get no fractions
        let whole = (self.series.iter().flat_map(|s| &s.points)).all(|q| q[0].fract() == 0.0);
        p.x_ticks = (ticks(x.0, x.1, (across / 90).max(2)).into_iter())
            .filter(|v| !whole || v.fract() == 0.0)
            .map(|v| Tick {
                at: p.x(v),
                label: label(v),
            })
            .collect();
        let values = match self.log_y {
            true => {
                let (a, b) = (y.0.log10().round() as i32, y.1.log10().round() as i32);
                let every = ((b - a) as f32 / (down / 22.0).max(1.0)).ceil().max(1.0);
                (a..=b)
                    .step_by(every as usize)
                    .map(|e| 10f64.powi(e))
                    .collect()
            }
            false => ticks(y.0, y.1, (down / 36.0).max(2.0) as usize),
        };
        p.y_ticks = (values.into_iter())
            .map(|v| Tick {
                at: p.y(v),
                label: label(v),
            })
            .collect();
        for (i, s) in self.series.iter().enumerate() {
            let points = reduce(&s.points, x, across.max(1));
            let fine = |q: &[f64; 2]| q[1].is_finite() && (!self.log_y || q[1] > 0.0);
            for piece in points.split(|q| !fine(q)).filter(|q| !q.is_empty()) {
                let piece = piece.iter().map(|q| [p.x(q[0]), p.y(q[1])]).collect();
                p.lines.push((i, piece));
            }
        }
        p
    }

    /// The point of each series nearest to a horizontal position of a plot.
    pub fn nearest(&self, plot: &Plot, x: f32) -> Vec<(usize, [f64; 2])> {
        let t = f64::from((x - plot.area[0]) / (plot.area[2] - plot.area[0]));
        let v = plot.x_range.0 + t * (plot.x_range.1 - plot.x_range.0);
        (self.series.iter().enumerate())
            .filter_map(|(i, s)| {
                let d = |p: &&[f64; 2]| (p[0] - v).abs();
                let known = s.points.iter().filter(|p| p[1].is_finite());
                let best = known.min_by(|a, b| d(a).total_cmp(&d(b)))?;
                Some((i, *best))
            })
            .collect()
    }

    /// The chart as a drawing that can be scaled, for papers.
    pub fn to_svg(&self, width: f32, height: f32) -> String {
        let legend = 20.0;
        let p = self.layout(width, height - legend);
        let safe = |s: &str| {
            s.replace('&', "&amp;")
                .replace('<', "&lt;")
                .replace('>', "&gt;")
        };
        let mut o = format!(
            "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {width} {height}\" \
             font-family=\"sans-serif\" font-size=\"11\">\n\
             <rect width=\"{width}\" height=\"{height}\" fill=\"white\"/>\n\
             <g transform=\"translate(0 {legend})\">\n"
        );
        let [l, t, r, b] = p.area;
        for k in &p.y_ticks {
            let y = k.at;
            let _ = writeln!(
                o,
                "<path d=\"M{l} {y}H{r}\" stroke=\"#dddddd\"/><text x=\"{}\" y=\"{}\" \
                 text-anchor=\"end\">{}</text>",
                l - 6.0,
                y + 4.0,
                k.label
            );
        }
        for k in &p.x_ticks {
            let _ = writeln!(
                o,
                "<text x=\"{}\" y=\"{}\" text-anchor=\"middle\">{}</text>",
                k.at,
                b + 16.0,
                k.label
            );
        }
        let _ = writeln!(
            o,
            "<path d=\"M{l} {t}V{b}H{r}\" fill=\"none\" stroke=\"#444444\"/>\
             <text x=\"{r}\" y=\"{}\" text-anchor=\"end\">{}</text>",
            b - 5.0,
            safe(&self.x_label)
        );
        for (i, line) in &p.lines {
            let d: Vec<String> = line
                .iter()
                .map(|q| format!("{:.2} {:.2}", q[0], q[1]))
                .collect();
            let [cr, cg, cb] = colour(*i);
            let _ = writeln!(
                o,
                "<path d=\"M{}\" fill=\"none\" stroke=\"rgb({cr},{cg},{cb})\" stroke-width=\"1.6\"/>",
                d.join("L")
            );
        }
        o += "</g>\n";
        let mut x = l;
        for (i, s) in self.series.iter().enumerate() {
            let [cr, cg, cb] = colour(i);
            let _ = writeln!(
                o,
                "<path d=\"M{x} 12h16\" stroke=\"rgb({cr},{cg},{cb})\" stroke-width=\"2\"/>\
                 <text x=\"{}\" y=\"16\">{}</text>",
                x + 20.0,
                safe(&s.name)
            );
            x += 34.0 + 6.5 * s.name.chars().count() as f32;
        }
        o + "</svg>\n"
    }
}

impl Plot {
    pub fn x(&self, v: f64) -> f32 {
        let t = (v - self.x_range.0) / (self.x_range.1 - self.x_range.0);
        self.area[0] + t as f32 * (self.area[2] - self.area[0])
    }
    pub fn y(&self, v: f64) -> f32 {
        let f = |v: f64| if self.log_y { v.log10() } else { v };
        let (a, b) = (f(self.y_range.0), f(self.y_range.1));
        self.area[3] - ((f(v) - a) / (b - a)) as f32 * (self.area[3] - self.area[1])
    }
}

// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Colour maps. The anchors of viridis, plasma and cividis are samples of the published maps
//! (matplotlib, CC0); the others are defined here.

use serde::{Deserialize, Serialize};

pub type Rgb = [u8; 3];

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum ColourMap {
    #[default]
    Viridis,
    Plasma,
    /// Readable with colour blindness.
    Cividis,
    CoolWarm,
    Rainbow,
    Grey,
}

const VIRIDIS: &[Rgb] = &[
    [68, 1, 84],
    [72, 40, 120],
    [62, 74, 137],
    [49, 104, 142],
    [38, 130, 142],
    [31, 158, 137],
    [53, 183, 121],
    [109, 205, 89],
    [180, 222, 44],
    [253, 231, 37],
];
const PLASMA: &[Rgb] = &[
    [13, 8, 135],
    [71, 3, 159],
    [115, 1, 168],
    [156, 23, 158],
    [189, 55, 134],
    [216, 87, 107],
    [237, 121, 83],
    [251, 159, 58],
    [253, 202, 38],
    [240, 249, 33],
];
const CIVIDIS: &[Rgb] = &[
    [0, 32, 76],
    [0, 42, 102],
    [43, 58, 107],
    [78, 75, 108],
    [107, 93, 110],
    [130, 113, 116],
    [155, 135, 119],
    [182, 157, 113],
    [212, 183, 97],
    [255, 233, 69],
];
const COOL_WARM: &[Rgb] = &[
    [59, 76, 192],
    [123, 158, 248],
    [192, 212, 245],
    [221, 221, 221],
    [245, 196, 173],
    [233, 121, 95],
    [180, 4, 38],
];
const RAINBOW: &[Rgb] = &[
    [0, 0, 200],
    [0, 130, 255],
    [0, 215, 215],
    [60, 200, 80],
    [235, 225, 30],
    [255, 130, 0],
    [205, 0, 0],
];
const GREY: &[Rgb] = &[[25, 25, 25], [240, 240, 240]];

impl ColourMap {
    pub const ALL: [Self; 6] = [
        Self::Viridis,
        Self::Plasma,
        Self::Cividis,
        Self::CoolWarm,
        Self::Rainbow,
        Self::Grey,
    ];
    pub fn name(self) -> &'static str {
        match self {
            Self::Viridis => "Viridis",
            Self::Plasma => "Plasma",
            Self::Cividis => "Cividis",
            Self::CoolWarm => "Cool to warm",
            Self::Rainbow => "Rainbow",
            Self::Grey => "Grey",
        }
    }
    fn anchors(self) -> &'static [Rgb] {
        match self {
            Self::Viridis => VIRIDIS,
            Self::Plasma => PLASMA,
            Self::Cividis => CIVIDIS,
            Self::CoolWarm => COOL_WARM,
            Self::Rainbow => RAINBOW,
            Self::Grey => GREY,
        }
    }
    /// Colour at a place between 0 and 1.
    pub fn at(self, t: f32) -> Rgb {
        let a = self.anchors();
        let t = if t.is_nan() { 0.0 } else { t.clamp(0.0, 1.0) } * (a.len() - 1) as f32;
        let i = (t as usize).min(a.len() - 2);
        let w = t - i as f32;
        std::array::from_fn(|k| {
            (f32::from(a[i][k]) * (1.0 - w) + f32::from(a[i + 1][k]) * w).round() as u8
        })
    }
}

/// Colours of values: the map, its range and the number of bands (0 for a smooth change).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Scale {
    pub map: ColourMap,
    pub min: f64,
    pub max: f64,
    pub bands: u32,
    pub reverse: bool,
    pub log: bool,
}
impl Default for Scale {
    fn default() -> Self {
        Self {
            map: ColourMap::default(),
            min: 0.0,
            max: 1.0,
            bands: 0,
            reverse: false,
            log: false,
        }
    }
}
impl Scale {
    /// Logarithmic colours need a positive range.
    pub fn is_log(&self) -> bool {
        self.log && self.min > 0.0 && self.max > self.min
    }
    /// Place of a value between 0 and 1.
    pub fn place(&self, v: f64) -> f32 {
        let (a, b, v) = match self.is_log() {
            true => (self.min.ln(), self.max.ln(), v.max(f64::MIN_POSITIVE).ln()),
            false => (self.min, self.max, v),
        };
        let t = if b > a { (v - a) / (b - a) } else { 0.5 };
        t.clamp(0.0, 1.0) as f32
    }
    pub fn value(&self, t: f64) -> f64 {
        match self.is_log() {
            true => (self.min.ln() + t * (self.max.ln() - self.min.ln())).exp(),
            false => self.min + t * (self.max - self.min),
        }
    }
    pub fn colour_at(&self, t: f32) -> Rgb {
        let mut t = t.clamp(0.0, 1.0);
        if self.bands > 0 {
            let n = self.bands as f32;
            t = ((t * n).floor().min(n - 1.0) + 0.5) / n;
        }
        self.map.at(if self.reverse { 1.0 - t } else { t })
    }
}

/// Colours that tell blocks and lines apart, also with the common kinds of colour blindness
/// (Okabe and Ito 2008).
pub const DISTINCT: [Rgb; 8] = [
    [0, 114, 178],
    [230, 159, 0],
    [0, 158, 115],
    [204, 121, 167],
    [86, 180, 233],
    [213, 94, 0],
    [148, 148, 60],
    [110, 110, 110],
];

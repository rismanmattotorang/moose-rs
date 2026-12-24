// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! From the space of one application to that in which transfers compare places
//! (`MultiAppCoordTransform`).

use super::Place;
use crate::Point;
use mrs_core::{Error, Result};
use mrs_exec::Frame;
use mrs_objects::Coord;

pub(crate) type Box3 = [Point; 2];

pub(crate) struct Map {
    own: Frame,
    other: Frame,
    by: Point,
    /// Coordinates keep their number even if the systems differ.
    skip: bool,
}

pub(crate) fn norm(x: Point) -> f64 {
    x.iter().map(|c| c * c).sum::<f64>().sqrt()
}
pub(crate) fn distance(a: Point, b: Point) -> f64 {
    norm(std::array::from_fn(|k| a[k] - b[k]))
}
/// `absoluteFuzzyEqual`
pub(crate) fn same(a: f64, b: f64) -> bool {
    a == b || (a - b).abs() <= 1e-12
}

pub(crate) fn contains(b: &Box3, x: Point) -> bool {
    (0..3).all(|k| b[0][k] <= x[k] && x[k] <= b[1][k])
}

/// Smallest box around some points; `None` if there are none.
pub(crate) fn around(points: impl Iterator<Item = Point>) -> Option<Box3> {
    points.fold(None, |b, x| {
        let [mut a, mut c] = b.unwrap_or([x, x]);
        for k in 0..3 {
            a[k] = a[k].min(x[k]);
            c[k] = c[k].max(x[k]);
        }
        Some([a, c])
    })
}

impl Map {
    /// Maps of the sources and of the targets. All applications use the frame of the first.
    pub fn of(from: &[Place], to: &[Place], skip: bool) -> [Vec<Map>; 2] {
        let frame = |all: &[Place]| (all.first()).map(|p| p.problem.frame);
        let (Some(a), Some(b)) = (frame(from), frame(to)) else {
            return [Vec::new(), Vec::new()];
        };
        let all = |of: &[Place], own: Frame, other: Frame| {
            let one = |p: &Place| Map {
                own,
                other,
                by: p.at,
                skip,
            };
            of.iter().map(one).collect()
        };
        [all(from, a, b), all(to, b, a)]
    }

    /// Several points here belong to one there.
    pub fn collapses(&self) -> bool {
        !self.skip
            && matches!(
                (self.own.coord, self.other.coord),
                (Coord::Xyz, Coord::Rz(_) | Coord::Spherical) | (Coord::Rz(_), Coord::Spherical)
            )
    }
    /// More than a translation (`hasNonTranslationTransformation`).
    pub fn deforms(&self) -> bool {
        self.own.changes_shape() || self.collapses()
    }

    pub fn there(&self, x: Point) -> Point {
        if self.own.done {
            return x;
        }
        let x = crate::plus(self.own.apply(x), self.by);
        if !self.collapses() {
            return x;
        }
        let [r, z] = self.other.axes;
        let mut y = [0.0; 3];
        if let Coord::Rz(_) = self.other.coord {
            let out = (0..3).filter(|&k| k != z).map(|k| x[k] * x[k]);
            y[r] = out.sum::<f64>().sqrt();
            y[z] = x[z];
        } else {
            y[r] = norm(x);
        }
        y
    }
    /// The inverse, without that of a collapse (`mapBackWithoutCollapsing`).
    pub fn back(&self, x: Point) -> Point {
        if self.own.done {
            return x;
        }
        self.own.back(std::array::from_fn(|k| x[k] - self.by[k]))
    }
    /// `mapBack`
    pub fn exact(&self, x: Point) -> Result<Point> {
        match self.collapses() && !self.own.done {
            true => Err(Error::input(
                "Coordinate collapsing occurred in going to the reference space. There is no unique return mapping",
            )),
            false => Ok(self.back(x)),
        }
    }

    /// `transformBoundingBox`
    pub fn boxed(&self, b: Box3) -> Box3 {
        let corner = |i: usize| self.there(std::array::from_fn(|k| b[i >> k & 1][k]));
        around((0..8).map(corner)).unwrap_or(b)
    }
}

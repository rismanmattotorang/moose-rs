// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! How the mesh of an application lies in the space it shares with others
//! (`MooseAppCoordTransform`).

use mrs_core::{Error, Result};
use mrs_objects::Coord;

type Point = [f64; 3];
type Matrix = [Point; 3];

/// Length unit and rotation of a mesh, and its coordinate system.
#[derive(Clone, Copy, Debug)]
pub struct Frame {
    pub coord: Coord,
    /// Radial axis, and that of symmetry.
    pub axes: [usize; 2],
    scale: Option<f64>,
    /// Euler angles in degrees.
    angles: Option<Point>,
    /// Scale and rotation together, and their inverse.
    map: Option<[Matrix; 2]>,
    /// The mesh itself was moved, so that nothing is left to do for transfers.
    pub done: bool,
}

const UNIT: Matrix = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];

pub fn times(a: &Matrix, x: Point) -> Point {
    std::array::from_fn(|i| (0..3).map(|k| a[i][k] * x[k]).sum())
}

fn transposed(a: &Matrix) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|k| a[k][i]))
}

/// `extrinsic_rotation_matrix`
fn rotation(angles: Point) -> Matrix {
    let [a, b, c] = angles.map(|x| x / 180.0 * std::f64::consts::PI);
    let (s1, c1) = a.sin_cos();
    let (s2, c2) = b.sin_cos();
    let (s3, c3) = c.sin_cos();
    [
        [c1 * c3 - c2 * s1 * s3, -c1 * s3 - c2 * c3 * s1, s1 * s2],
        [c3 * s1 + c1 * c2 * s3, c1 * c2 * c3 - s1 * s3, -c1 * s2],
        [s2 * s3, c3 * s2, c2],
    ]
}

/// `intrinsic_rotation_matrix`, with which libMesh turns a mesh.
fn turning(angles: Point) -> Matrix {
    let [p, t, s] = angles.map(|x| -x / 180.0 * std::f64::consts::PI);
    let (sp, cp) = p.sin_cos();
    let (st, ct) = t.sin_cos();
    let (ss, cs) = s.sin_cos();
    [
        [cp * cs - sp * ct * ss, sp * cs + cp * ct * ss, st * ss],
        [-cp * ss - sp * ct * cs, -sp * ss + cp * ct * cs, st * cs],
        [sp * st, -cp * st, ct],
    ]
}

impl Default for Frame {
    fn default() -> Self {
        Self::new(Coord::Xyz)
    }
}

impl Frame {
    pub fn new(coord: Coord) -> Self {
        Self {
            coord,
            axes: match coord {
                Coord::Rz(r) => [r, 1 - r],
                _ => [0, 1],
            },
            scale: None,
            angles: None,
            map: None,
            done: false,
        }
    }

    fn update(&mut self) {
        let s = self.scale.unwrap_or(1.0);
        let r = self.angles.map_or(UNIT, rotation);
        let by = |a: &Matrix, f: f64| a.map(|row| row.map(|x| x * f));
        self.map = (self.scale.is_some() || self.angles.is_some())
            .then(|| [by(&r, s), by(&transposed(&r), 1.0 / s)]);
    }

    /// Metres in one unit of length of the mesh.
    pub fn set_scale(&mut self, scale: f64) {
        self.scale = Some(scale);
        self.update();
    }

    /// `setRotation`
    pub fn rotate(&mut self, angles: Point) -> Result<()> {
        if self.coord != Coord::Xyz {
            if angles != [0.0, 90.0, 0.0] {
                return Err(Error::input(
                    "Unsupported manual angle prescription in 'MooseAppCoordTransform::setRotation'. For non-Cartesian coordinate systems, the only currently supported rotation is (alpha, beta, gamma) = (0, 90, 0)",
                ));
            }
            self.axes = if self.axes[0] == 0 { [0, 2] } else { [2, 0] };
        }
        self.angles = Some(angles);
        self.update();
        Ok(())
    }

    /// `setUpDirection`; `up` is the axis that points upwards.
    pub fn set_up(&mut self, up: usize) -> Result<()> {
        let mut negative = false;
        if self.coord != Coord::Xyz {
            (self.axes, negative) = match (up, self.axes[0]) {
                (0, 0) => ([1, 0], false),
                (0, _) => ([0, 1], true),
                (2, 0) => ([0, 2], false),
                (2, _) => ([2, 0], true),
                _ => (self.axes, false),
            };
        }
        if negative {
            return Err(Error::input("Rotation yields negative radial values"));
        }
        self.angles = Some([[90.0, 0.0, 0.0], [0.0; 3], [0.0, -90.0, 0.0]][up]);
        self.update();
        Ok(())
    }

    /// The mesh is scaled or turned (`hasScalingOrRotationTransformation`).
    pub fn changes_shape(&self) -> bool {
        self.map.is_some_and(|[m, _]| {
            (0..3).any(|i| (0..3).any(|k| (m[i][k] - UNIT[i][k]).abs() > 1e-12))
        })
    }

    pub fn apply(&self, x: Point) -> Point {
        self.map.as_ref().map_or(x, |m| times(&m[0], x))
    }
    pub fn back(&self, x: Point) -> Point {
        self.map.as_ref().map_or(x, |m| times(&m[1], x))
    }

    /// `transformMesh`
    pub fn place(&mut self, nodes: &mut [Point], by: Point) -> Result<()> {
        if self.coord != Coord::Xyz {
            return Err(Error::input(
                "Running MultiApps 'in position' is only supported for XYZ coordinate systems",
            ));
        }
        let turn = self.angles.map(turning);
        for x in nodes {
            if let Some(s) = self.scale {
                *x = x.map(|c| c * s);
            }
            if let Some(r) = &turn {
                *x = times(r, *x);
            }
            *x = std::array::from_fn(|k| x[k] + by[k]);
        }
        self.done = true;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn maps_and_their_inverses() {
        let mut f = Frame::new(Coord::Xyz);
        f.set_scale(0.2);
        f.rotate([-90.0, 30.0, 10.0]).unwrap();
        let x = [1.0, -2.0, 0.5];
        let y = f.back(f.apply(x));
        assert!((0..3).all(|k| (x[k] - y[k]).abs() < 1e-14));
        // what pointed along x points along y afterwards, as does a turned mesh
        let mut g = Frame::new(Coord::Xyz);
        g.set_up(0).unwrap();
        let y = g.apply([1.0, 0.0, 0.0]);
        assert!((y[1] - 1.0).abs() < 1e-15 && y[0].abs() < 1e-15);
        let mut nodes = [[1.0, 0.0, 0.0]];
        g.place(&mut nodes, [0.0, 1.0, 0.0]).unwrap();
        assert!((nodes[0][1] - 2.0).abs() < 1e-15);
        assert!(g.changes_shape() && !Frame::new(Coord::Xyz).changes_shape());
        assert!(Frame::new(Coord::Rz(1)).set_up(0).is_err());
    }
}

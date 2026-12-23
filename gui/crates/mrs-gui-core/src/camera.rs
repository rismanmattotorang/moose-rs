// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! The viewpoint: rotation about a centre, distance and shift.

use serde::{Deserialize, Serialize};

pub type V3 = [f32; 3];

pub fn dot(a: V3, b: V3) -> f32 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
pub fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
pub fn sub(a: V3, b: V3) -> V3 {
    std::array::from_fn(|k| a[k] - b[k])
}
pub fn unit(a: V3) -> V3 {
    let n = dot(a, a).sqrt();
    if n > 0.0 { a.map(|x| x / n) } else { [0.0; 3] }
}

/// Views along the axes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum View {
    Xy,
    Xz,
    Yz,
    /// The same planes from behind.
    XyBack,
    XzBack,
    YzBack,
    Corner,
}

/// A parallel projection: lengths stay comparable, which matters more here than depth.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Camera {
    /// Rows: right, up, towards the viewer.
    pub axes: [V3; 3],
    pub centre: V3,
    /// Half of the height seen.
    pub half_height: f32,
}

impl Default for Camera {
    fn default() -> Self {
        Self {
            axes: [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
            centre: [0.0; 3],
            half_height: 1.0,
        }
    }
}

impl Camera {
    /// Shows a box in a window of the given width over height.
    pub fn fit(bounds: [V3; 2], view: View, aspect: f32) -> Self {
        let axes = match view {
            View::Xy => [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]],
            View::Xz => [[1., 0., 0.], [0., 0., 1.], [0., -1., 0.]],
            View::Yz => [[0., 1., 0.], [0., 0., 1.], [1., 0., 0.]],
            View::XyBack => [[-1., 0., 0.], [0., 1., 0.], [0., 0., -1.]],
            View::XzBack => [[-1., 0., 0.], [0., 0., 1.], [0., 1., 0.]],
            View::YzBack => [[0., -1., 0.], [0., 0., 1.], [-1., 0., 0.]],
            View::Corner => {
                let back = unit([1.0, -1.3, 0.9]);
                let right = unit(cross([0., 0., 1.], back));
                [right, cross(back, right), back]
            }
        };
        let mut c = Self {
            axes,
            ..Self::default()
        };
        c.refit(bounds, aspect);
        c
    }

    /// Keeps the direction and shows all of a box.
    pub fn refit(&mut self, [lo, hi]: [V3; 2], aspect: f32) {
        self.centre = std::array::from_fn(|k| 0.5 * (lo[k] + hi[k]));
        let half: V3 = std::array::from_fn(|k| 0.5 * (hi[k] - lo[k]));
        let extent = |axis: V3| -> f32 { (0..3).map(|k| (axis[k] * half[k]).abs()).sum() };
        let h = extent(self.axes[1]).max(extent(self.axes[0]) / aspect.max(1e-3));
        self.half_height = if h > 0.0 { h * 1.12 } else { 1.0 };
    }

    /// Turns by a drag, given as parts of the window height.
    pub fn turn(&mut self, dx: f32, dy: f32) {
        let turn = |a: V3, about: V3, angle: f32| -> V3 {
            let (s, c) = angle.sin_cos();
            let x = cross(about, a);
            let d = dot(about, a) * (1.0 - c);
            std::array::from_fn(|k| a[k] * c + x[k] * s + about[k] * d)
        };
        let up = self.axes[1];
        let mut a = self.axes.map(|v| turn(v, up, -dx * 3.0));
        let right = a[0];
        a = a.map(|v| turn(v, right, -dy * 3.0));
        // keep them perpendicular over many small turns
        let back = unit(a[2]);
        let right = unit(cross(a[1], back));
        self.axes = [right, cross(back, right), back];
    }
    /// Shifts by a drag, given as parts of the window height.
    pub fn shift(&mut self, dx: f32, dy: f32) {
        let s = 2.0 * self.half_height;
        for k in 0..3 {
            self.centre[k] += s * (dy * self.axes[1][k] - dx * self.axes[0][k]);
        }
    }
    /// Zooms; the point at `(x, y)`, in parts of the height from the middle, stays in place.
    pub fn zoom(&mut self, factor: f32, x: f32, y: f32) {
        let f = factor.clamp(0.1, 10.0);
        let s = 2.0 * self.half_height * (1.0 - f);
        for k in 0..3 {
            self.centre[k] += s * (x * self.axes[0][k] - y * self.axes[1][k]);
        }
        self.half_height = (self.half_height * f).clamp(1e-20, 1e20);
    }
    /// Horizontal and vertical position in pixels, and the distance towards the viewer.
    pub fn project(&self, p: V3, width: f32, height: f32) -> V3 {
        let d = sub(p, self.centre);
        let s = 0.5 * height / self.half_height;
        [
            0.5 * width + s * dot(d, self.axes[0]),
            0.5 * height - s * dot(d, self.axes[1]),
            dot(d, self.axes[2]),
        ]
    }
}

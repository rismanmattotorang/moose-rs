// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Draws a scene into an image with the processor.
//!
//! The same code runs in the desktop program and in the browser and gives the same pixels, it
//! needs no graphics driver in tests, and the point under the pointer is known without a second
//! pass. A machine with a graphics card draws larger scenes faster; see `docs/gui/SPECS.md`.

use crate::camera::{Camera, V3, cross, sub, unit};
use crate::colour::{DISTINCT, Rgb, Scale};
use crate::field::Scene;
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Style {
    pub scale: Scale,
    pub edges: bool,
    pub surface: bool,
    /// Colours of blocks instead of values.
    pub by_block: bool,
    pub background: Rgb,
    pub line: Rgb,
}
impl Default for Style {
    fn default() -> Self {
        Self {
            scale: Scale::default(),
            edges: true,
            surface: true,
            by_block: false,
            background: [250, 251, 253],
            line: [40, 48, 60],
        }
    }
}

/// Pixels in rows from the top, and what is seen at each.
#[derive(Clone, Debug, Default)]
pub struct Image {
    pub width: usize,
    pub height: usize,
    /// Red, green, blue and opacity.
    pub pixels: Vec<u8>,
    depth: Vec<f32>,
    /// Triangle at each pixel, from 1; 0 for none.
    seen: Vec<u32>,
}

/// What is under the pointer.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Picked {
    pub element: u32,
    pub block: u32,
    pub point: V3,
    pub value: Option<f64>,
}

/// Largest image side; protects against absurd window sizes.
const LIMIT: usize = 8192;

impl Image {
    fn new(width: usize, height: usize, background: Rgb) -> Self {
        let (width, height) = (width.clamp(1, LIMIT), height.clamp(1, LIMIT));
        let n = width * height;
        let [r, g, b] = background;
        Self {
            width,
            height,
            pixels: [r, g, b, 255].repeat(n),
            depth: vec![f32::NEG_INFINITY; n],
            seen: vec![0; n],
        }
    }
    fn put(&mut self, i: usize, c: Rgb) {
        self.pixels[4 * i..4 * i + 3].copy_from_slice(&c);
    }
    /// Mixes a colour in.
    fn blend(&mut self, i: usize, c: Rgb, weight: f32) {
        for k in 0..3 {
            let old = f32::from(self.pixels[4 * i + k]);
            self.pixels[4 * i + k] = (old + weight * (f32::from(c[k]) - old)).round() as u8;
        }
    }

    fn triangle(&mut self, p: [V3; 3], id: u32, colour: impl Fn([f32; 3]) -> Rgb) {
        let area =
            (p[1][0] - p[0][0]) * (p[2][1] - p[0][1]) - (p[2][0] - p[0][0]) * (p[1][1] - p[0][1]);
        if area == 0.0 || !area.is_finite() {
            return;
        }
        let limits = |k: usize, size: usize| {
            let lo = p[0][k].min(p[1][k]).min(p[2][k]);
            let hi = p[0][k].max(p[1][k]).max(p[2][k]);
            // conversion saturates outside of the image
            let from = (lo - 0.5).ceil().max(0.0) as usize;
            let to = ((hi - 0.5).floor() + 1.0).max(0.0) as usize;
            from..to.min(size)
        };
        let xs = limits(0, self.width);
        for y in limits(1, self.height) {
            let py = y as f32 + 0.5;
            // the weights change by a constant from pixel to pixel
            let weight = |a: usize, b: usize, px: f32| {
                ((p[a][0] - px) * (p[b][1] - py) - (p[b][0] - px) * (p[a][1] - py)) / area
            };
            for x in xs.clone() {
                let px = x as f32 + 0.5;
                let w1 = weight(2, 0, px);
                let w2 = weight(0, 1, px);
                let w0 = 1.0 - w1 - w2;
                if w0 < -1e-5 || w1 < -1e-5 || w2 < -1e-5 {
                    continue;
                }
                let z = w0 * p[0][2] + w1 * p[1][2] + w2 * p[2][2];
                let i = y * self.width + x;
                if z > self.depth[i] {
                    self.depth[i] = z;
                    self.seen[i] = id;
                    let c = colour([w0, w1, w2]);
                    self.put(i, c);
                }
            }
        }
    }

    /// A line of a given half width, hidden behind surfaces nearer than `lift`.
    fn line(&mut self, a: V3, b: V3, colour: Rgb, half: f32, lift: f32) {
        let d = sub(b, a);
        let steep = d[1].abs() > d[0].abs();
        let (k, j) = if steep { (1, 0) } else { (0, 1) };
        let (a, b) = if a[k] <= b[k] { (a, b) } else { (b, a) };
        let d = sub(b, a);
        let size = [self.width, self.height];
        let long = if d[k] > 0.0 { d[k] } else { 1.0 };
        if !(d[k].is_finite() && d[j].is_finite()) {
            return;
        }
        let from = (a[k] - 0.5).round().max(0.0) as usize;
        let to = ((b[k] - 0.5).round() + 1.0).max(0.0) as usize;
        // wider across the axis for slanted lines
        let half = half * (1.0 + (d[j] / long).powi(2)).sqrt();
        for s in from..to.min(size[k]) {
            let t = ((s as f32 + 0.5 - a[k]) / long).clamp(0.0, 1.0);
            let middle = a[j] + t * d[j];
            let z = a[2] + t * d[2] + lift;
            let first = (middle - half - 0.5).floor().max(0.0) as usize;
            let last = ((middle + half + 0.5).ceil().max(0.0) as usize).min(size[j]);
            for q in first..last {
                let cover = (half + 0.5 - (q as f32 + 0.5 - middle).abs()).clamp(0.0, 1.0);
                let i = if steep {
                    s * size[0] + q
                } else {
                    q * size[0] + s
                };
                if cover > 0.0 && z >= self.depth[i] {
                    self.blend(i, colour, cover);
                }
            }
        }
    }

    /// The image as a PNG file.
    pub fn to_png(&self) -> Vec<u8> {
        crate::png::encode(self.width as u32, self.height as u32, &self.pixels)
    }

    /// What is seen at a pixel.
    pub fn pick(&self, scene: &Scene, camera: &Camera, x: f32, y: f32) -> Option<Picked> {
        if !(x >= 0.0 && y >= 0.0 && x < self.width as f32 && y < self.height as f32) {
            return None;
        }
        let i = y as usize * self.width + x as usize;
        let t = (*self.seen.get(i)? as usize).checked_sub(1)?;
        let tri = scene.triangles.get(t)?;
        let project = |k: usize| {
            let p = scene.points[tri[k] as usize];
            camera.project(p, self.width as f32, self.height as f32)
        };
        let p = [project(0), project(1), project(2)];
        let area =
            (p[1][0] - p[0][0]) * (p[2][1] - p[0][1]) - (p[2][0] - p[0][0]) * (p[1][1] - p[0][1]);
        let weight = |a: usize, b: usize| {
            ((p[a][0] - x) * (p[b][1] - y) - (p[b][0] - x) * (p[a][1] - y)) / area
        };
        let (w1, w2) = (weight(2, 0).clamp(0.0, 1.0), weight(0, 1).clamp(0.0, 1.0));
        let w = [(1.0 - w1 - w2).clamp(0.0, 1.0), w1, w2];
        let mix = |f: &dyn Fn(usize) -> f32| -> f32 { (0..3).map(|k| w[k] * f(k)).sum() };
        let v = mix(&|k| scene.values[tri[k] as usize]);
        Some(Picked {
            element: scene.owners[t][0],
            block: scene.owners[t][1],
            point: std::array::from_fn(|c| mix(&|k| scene.points[tri[k] as usize][c])),
            value: v.is_finite().then_some(f64::from(v)),
        })
    }
}

impl Image {
    /// Values along the line between two pixels, as they are seen: on the surface, or on the cut
    /// if the body is cut. Distances are lengths in the plane of the picture; a value is not a
    /// number where the line leaves the body.
    pub fn along(
        &self,
        scene: &Scene,
        camera: &Camera,
        from: [f32; 2],
        to: [f32; 2],
    ) -> Vec<[f64; 2]> {
        let d = [to[0] - from[0], to[1] - from[1]];
        let pixels = d[0].hypot(d[1]);
        if !pixels.is_finite() {
            return Vec::new();
        }
        let n = (pixels.ceil() as usize).clamp(1, LIMIT);
        let length = f64::from(pixels) * 2.0 * f64::from(camera.half_height) / self.height as f64;
        let point = |i: usize| {
            let t = i as f32 / n as f32;
            let p = self.pick(scene, camera, from[0] + t * d[0], from[1] + t * d[1]);
            let v = p.and_then(|p| p.value).unwrap_or(f64::NAN);
            [length * i as f64 / n as f64, v]
        };
        (0..=n).map(point).collect()
    }
}

/// Draws a scene.
pub fn render(scene: &Scene, camera: &Camera, style: &Style, width: usize, height: usize) -> Image {
    let mut img = Image::new(width, height, style.background);
    let (w, h) = (img.width as f32, img.height as f32);
    let p: Vec<V3> = scene
        .points
        .iter()
        .map(|&p| camera.project(p, w, h))
        .collect();
    let places: Vec<f32> = (scene.values.iter())
        .map(|&v| {
            if v.is_finite() {
                style.scale.place(f64::from(v))
            } else {
                f32::NAN
            }
        })
        .collect();
    // colours are looked up, not mixed, for each pixel
    let table: Vec<Rgb> = (0..=255)
        .map(|i| style.scale.colour_at(i as f32 / 255.0))
        .collect();
    let light = unit([
        0.35 * camera.axes[0][0] + 0.45 * camera.axes[1][0] + 0.82 * camera.axes[2][0],
        0.35 * camera.axes[0][1] + 0.45 * camera.axes[1][1] + 0.82 * camera.axes[2][1],
        0.35 * camera.axes[0][2] + 0.45 * camera.axes[1][2] + 0.82 * camera.axes[2][2],
    ]);
    let flat = (0..3).any(|k| scene.bounds[0][k] == scene.bounds[1][k]);
    if style.surface {
        for (i, t) in scene.triangles.iter().enumerate() {
            let q = t.map(|k| p[k as usize]);
            let x = t.map(|k| scene.points[k as usize]);
            let n = unit(cross(sub(x[1], x[0]), sub(x[2], x[0])));
            let shade = match flat {
                true => 1.0,
                false => 0.55 + 0.45 * crate::camera::dot(n, light).abs(),
            };
            let shaded = |c: Rgb| c.map(|v| (f32::from(v) * shade) as u8);
            let v = t.map(|k| places[k as usize]);
            if style.by_block || v.iter().any(|v| v.is_nan()) {
                let c = DISTINCT[scene.owners[i][1] as usize % DISTINCT.len()];
                let c = shaded(c.map(|v| 120 + (u16::from(v) * 135 / 255) as u8));
                img.triangle(q, i as u32 + 1, |_| c);
            } else {
                img.triangle(q, i as u32 + 1, |w| {
                    let s = w[0] * v[0] + w[1] * v[1] + w[2] * v[2];
                    shaded(table[(s.clamp(0.0, 1.0) * 255.0) as usize])
                });
            }
        }
    }
    let lift = camera.half_height * 4e-3;
    let at = |i: u32| p[i as usize];
    if style.edges || !style.surface {
        for e in &scene.edges {
            let c = match style.surface || style.by_block {
                true => style.line,
                false => {
                    let v = 0.5 * (places[e[0] as usize] + places[e[1] as usize]);
                    if v.is_nan() {
                        style.line
                    } else {
                        style.scale.colour_at(v)
                    }
                }
            };
            img.line(at(e[0]), at(e[1]), c, 0.25, lift);
        }
    }
    for e in &scene.contours {
        img.line(at(e[0]), at(e[1]), style.line, 0.7, lift);
    }
    for (e, set) in &scene.marked {
        let c = DISTINCT[(*set as usize + 5) % DISTINCT.len()];
        img.line(at(e[0]), at(e[1]), c, 1.6, 2.0 * lift);
    }
    for (d, set) in &scene.dots {
        let c = DISTINCT[(*set as usize + 3) % DISTINCT.len()];
        let q = at(*d);
        img.line(
            [q[0] - 2.5, q[1], q[2]],
            [q[0] + 2.5, q[1], q[2]],
            c,
            2.5,
            2.0 * lift,
        );
    }
    img
}

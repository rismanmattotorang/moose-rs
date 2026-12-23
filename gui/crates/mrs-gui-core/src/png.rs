// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Images as files.

/// A PNG file of pixels with red, green, blue and opacity; empty if the sizes do not match.
pub fn encode(width: u32, height: u32, pixels: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    let mut e = png::Encoder::new(&mut out, width, height);
    e.set_color(png::ColorType::Rgba);
    e.set_depth(png::BitDepth::Eight);
    let written = e
        .write_header()
        .and_then(|mut w| w.write_image_data(pixels));
    match written {
        Ok(()) => out,
        Err(_) => Vec::new(),
    }
}

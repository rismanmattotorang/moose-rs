# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Gaussian R&D Team
"""Colour maps and legend ticks.

The maps are piecewise-linear through a few anchor colours (sRGB) that were chosen here to
run from dark to light with rising value, so that the order survives a greyscale print;
they are not copies of the tables of another library.
"""

from __future__ import annotations

import math

import numpy as np

_MAPS = {
    # dark blue - teal - green - yellow
    "thermal": [(0.19, 0.07, 0.38), (0.16, 0.30, 0.62), (0.10, 0.53, 0.60), (0.25, 0.72, 0.42),
                (0.72, 0.84, 0.22), (0.99, 0.91, 0.30)],
    # black - red - orange - pale yellow
    "heat": [(0.05, 0.03, 0.10), (0.38, 0.06, 0.30), (0.72, 0.16, 0.25), (0.93, 0.42, 0.14),
             (0.98, 0.72, 0.25), (0.99, 0.97, 0.72)],
    # blue - white - red, for signed quantities
    "diverging": [(0.13, 0.27, 0.65), (0.50, 0.66, 0.88), (0.96, 0.96, 0.96), (0.92, 0.58, 0.47),
                  (0.70, 0.09, 0.17)],
}


def names() -> list[str]:
    return list(_MAPS)


def colours(values: np.ndarray, vmin: float, vmax: float, name: str = "thermal") -> np.ndarray:
    """RGBA (sRGB, 0..1) of each value; values outside the range take the end colours."""
    anchors = np.array(_MAPS[name])
    span = vmax - vmin
    t = np.zeros(len(values)) if span <= 0 else np.clip((np.asarray(values, float) - vmin) / span, 0, 1)
    x = t * (len(anchors) - 1)
    i = np.minimum(x.astype(int), len(anchors) - 2)
    f = (x - i)[:, None]
    rgb = anchors[i] * (1 - f) + anchors[i + 1] * f
    return np.column_stack([rgb, np.ones(len(rgb))])


def srgb_to_linear(c: np.ndarray) -> np.ndarray:
    c = np.asarray(c, float)
    out = c.copy()
    rgb = c[..., :3]
    out[..., :3] = np.where(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055) ** 2.4)
    return out


def ticks(vmin: float, vmax: float, n: int = 5) -> list[float]:
    """About `n` round values that cover the range."""
    if not (math.isfinite(vmin) and math.isfinite(vmax)) or vmax <= vmin:
        return [vmin]
    raw = (vmax - vmin) / max(1, n - 1)
    mag = 10 ** math.floor(math.log10(raw))
    step = min((1, 2, 2.5, 5, 10), key=lambda s: abs(s * mag - raw)) * mag
    first = math.ceil(vmin / step - 1e-9) * step
    out = []
    x = first
    while x <= vmax + 1e-9 * step:
        out.append(round(x, 12))
        x += step
    return out


def label(x: float, unit: str = "") -> str:
    s = f"{x:.6g}"
    return f"{s} {unit}".strip()

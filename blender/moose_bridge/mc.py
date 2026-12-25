# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (c) 2026 Gaussian R&D Team
"""Loads `moosecase` (MIT): the copy bundled into the package by `scripts/build_extension.py`,
or, when the extension runs from a source checkout, the package next to this folder."""

try:
    from .lib import moosecase  # noqa: F401
    from .lib.moosecase import case, colormap, exodus, mesher, runner, scene, surface, tools, units, writer
except ImportError:
    import sys
    from pathlib import Path

    _src = str(Path(__file__).resolve().parent.parent)
    if _src not in sys.path:
        sys.path.append(_src)
    import moosecase  # noqa: F401
    from moosecase import case, colormap, exodus, mesher, runner, scene, surface, tools, units, writer

__all__ = ["case", "colormap", "exodus", "mesher", "runner", "scene", "surface", "tools", "units", "writer"]

# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (c) 2026 Gaussian R&D Team
"""MOOSE Bridge: tag regions and boundaries in Blender, solve with moose-rs, colour the result.

This package is the only part of the integration that imports `bpy`, and the only part under
the GPL. It holds no code of the moose-rs crates (LGPL-2.1) and they hold none of it: the two
exchange files in a run folder and start each other as processes. The library `moosecase`
(MIT) is bundled under `lib/` when the package is built.
"""

from . import ui


def register():
    ui.register()


def unregister():
    ui.unregister()

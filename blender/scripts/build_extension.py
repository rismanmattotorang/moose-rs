#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Gaussian R&D Team
"""Builds the installable extension: dist/moose_bridge-<version>.zip.

The zip holds `moose_bridge` (GPL-3.0-or-later) and, under `lib/moosecase`, a copy of the
library (MIT) with its licence file. Nothing else is bundled: Gmsh and moose-rs stay
separate programs.

    python3 scripts/build_extension.py [--out DIR]
"""

import argparse
import re
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, default=ROOT / "dist")
    out = ap.parse_args().out
    manifest = (ROOT / "moose_bridge" / "blender_manifest.toml").read_text()
    version = re.search(r'^version = "([^"]+)"', manifest, re.M).group(1)
    out.mkdir(parents=True, exist_ok=True)
    target = out / f"moose_bridge-{version}.zip"
    with zipfile.ZipFile(target, "w", zipfile.ZIP_DEFLATED) as z:
        for f in sorted((ROOT / "moose_bridge").rglob("*")):
            rel = f.relative_to(ROOT / "moose_bridge")
            if f.is_file() and "__pycache__" not in f.parts and rel.parts[0] != "lib":
                z.write(f, rel.as_posix())
        z.writestr("lib/__init__.py", "")
        for f in sorted((ROOT / "moosecase").rglob("*")):
            if f.is_file() and "__pycache__" not in f.parts:
                z.write(f, (Path("lib/moosecase") / f.relative_to(ROOT / "moosecase")).as_posix())
    print(target)


if __name__ == "__main__":
    main()

# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Gaussian R&D Team
"""Starts moose-rs as a separate process on a run folder and reads what it wrote.

A run folder holds everything of one run: `case.json`, `patches.npz`, `mesh.e`, `input.i`,
the logs, the results and `run.json` with the hashes, the solver version and the times.
"""

from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
import subprocess
import time
from pathlib import Path

from . import case as case_mod
from . import exodus, mesher, writer
from .surface import Complex


class RunError(RuntimeError):
    def __init__(self, message: str, log: str = ""):
        super().__init__(message)
        self.log = log


def find_solver() -> str:
    """$MOOSE_RS, else `target/release/moose-rs` of the repository this package lies in,
    else `moose-rs` on the PATH."""
    env = os.environ.get("MOOSE_RS")
    if env:
        return env
    here = Path(__file__).resolve()
    for up in here.parents:
        p = up / "target" / "release" / "moose-rs"
        if p.exists():
            return str(p)
    found = shutil.which("moose-rs")
    if found:
        return found
    raise RunError("moose-rs was not found; set MOOSE_RS to the executable (see blender/README.md)")


def _call(cmd: list[str], cwd: Path, timeout: float) -> subprocess.CompletedProcess:
    try:
        return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=timeout,
                              errors="replace")
    except subprocess.TimeoutExpired:
        raise RunError(f"{Path(cmd[0]).name} did not finish within {timeout:.0f} s") from None
    except OSError as e:
        raise RunError(f"cannot start {cmd[0]}: {e}") from None


def solver_version(solver: str | None = None) -> str:
    p = _call([solver or find_solver(), "--version"], Path.cwd(), 60)
    return p.stdout.strip() or p.stderr.strip()


_classes_cache: dict[str, set[str]] = {}


def registered_classes(solver: str | None = None) -> set[str]:
    """Names of the classes the solver has registered, from `moose-rs --json`."""
    solver = solver or find_solver()
    key = f"{solver}:{os.path.getmtime(solver) if os.path.exists(solver) else 0}"
    if key not in _classes_cache:
        p = _call([solver, "--json"], Path.cwd(), 120)
        if p.returncode != 0:
            raise RunError("moose-rs --json failed", p.stderr)
        _classes_cache[key] = _class_names(json.loads(p.stdout))
    return _classes_cache[key]


def _class_names(dump) -> set[str]:
    """Class names in a `--json` dump of moose-rs: an object with one key per class, whose
    value holds the parameters."""
    if not isinstance(dump, dict):
        raise RunError("moose-rs --json did not print an object of classes")
    return {k for k, v in dump.items() if isinstance(v, dict)}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_csv(path: str | Path) -> dict[str, list[float]]:
    """Columns of a postprocessor table."""
    with open(path, newline="", encoding="utf-8") as f:
        rows = list(csv.reader(f))
    if not rows:
        return {}
    cols = {h: [] for h in rows[0]}
    for r in rows[1:]:
        for h, x in zip(rows[0], r):
            try:
                cols[h].append(float(x))
            except ValueError:
                cols[h].append(float("nan"))
    return cols


def prepare(folder: Path, complex_: Complex, case: dict, solver: str | None = None,
            python: str | None = None, overwrite_input: bool = True) -> dict:
    """Writes patch file, case, mesh and input into `folder`. Returns the mesh report."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    ext = float((complex_.points.max(axis=0) - complex_.points.min(axis=0)).max())
    norm, _ = case_mod.normalise(case, complex_.regions, complex_.boundaries, ext)
    case_mod.save(case, folder / "case.json")
    complex_.save(folder / "patches.npz")
    report = mesher.run(folder / "patches.npz", folder / "mesh.e", norm["mesh"]["size"],
                        norm["mesh"].get("order", 1),
                        norm["mesh"].get("max_elements", mesher.DEFAULT_MAX_ELEMENTS), python=python)
    text = writer.write_input(norm, "mesh.e", [s["name"] for s in report["side_sets"]],
                              [b["name"] for b in report["blocks"]], registered_classes(solver))
    target = folder / "input.i"
    if target.exists() and not overwrite_input and target.read_text() != text:
        raise RunError("input.i was edited by hand; it is not overwritten without approval")
    target.write_text(text)
    (folder / "input.generated.sha256").write_text(hashlib.sha256(text.encode()).hexdigest())
    return report


def input_was_edited(folder: Path) -> bool:
    """Whether `input.i` differs from what the writer produced."""
    folder = Path(folder)
    mark, target = folder / "input.generated.sha256", folder / "input.i"
    if not target.exists() or not mark.exists():
        return False
    return hashlib.sha256(target.read_bytes()).hexdigest() != mark.read_text().strip()


def check_input(folder: Path, solver: str | None = None, timeout: float = 600.0) -> tuple[bool, str]:
    """`moose-rs --check-input` on the run folder. Returns (passed, log)."""
    solver = solver or find_solver()
    p = _call([solver, "-i", "input.i", "--check-input"], Path(folder), timeout)
    log = p.stdout + p.stderr
    (Path(folder) / "check.log").write_text(log)
    return p.returncode == 0, log


def solve(folder: Path, solver: str | None = None, timeout: float = 3600.0, threads: int | None = None) -> dict:
    """Checks and solves `input.i` of the run folder. Returns the record written to run.json."""
    folder = Path(folder)
    solver = solver or find_solver()
    ok, log = check_input(folder, solver)
    if not ok:
        raise RunError("the input check failed: " + _last_error(log), log)
    for old in ("input_out.e", "input_out.csv"):
        (folder / old).unlink(missing_ok=True)
    cmd = [solver, "-i", "input.i"]
    if threads:
        cmd.append(f"--n-threads={int(threads)}")
    t0 = time.time()
    p = _call(cmd, folder, timeout)
    seconds = time.time() - t0
    log = p.stdout + p.stderr
    (folder / "solve.log").write_text(log)
    if p.returncode != 0:
        raise RunError("the solve failed: " + _last_error(log), log)
    if not (folder / "input_out.e").exists():
        raise RunError("the solve ended without a result file", log)
    record = {
        "solver": solver_version(solver),
        "command": [Path(cmd[0]).name] + cmd[1:],
        "seconds": round(seconds, 3),
        "mesh_sha256": sha256(folder / "mesh.e"),
        "input_sha256": sha256(folder / "input.i"),
        "input_edited": input_was_edited(folder),
        "finished": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
        "status": "unvalidated",
    }
    (folder / "run.json").write_text(json.dumps(record, indent=1) + "\n")
    return record


def _last_error(log: str) -> str:
    lines = [ln.strip() for ln in log.splitlines() if ln.strip()]
    for k, ln in enumerate(lines):
        if "*** ERROR ***" in ln and k + 1 < len(lines):
            return " ".join(lines[k + 1 : k + 4])[:600]
    return (lines[-1] if lines else "no output")[:600]


def results(folder: Path) -> tuple[exodus.Results, dict[str, list[float]]]:
    """Fields and postprocessor table of a solved run folder."""
    folder = Path(folder)
    res = exodus.read(folder / "input_out.e")
    table = read_csv(folder / "input_out.csv") if (folder / "input_out.csv").exists() else {}
    return res, table

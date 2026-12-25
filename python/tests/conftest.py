# This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
# Licensed under LGPL 2.1, see LICENSE.
"""The tests run against the real service and the real solver."""

import os
import shutil
import sys
from pathlib import Path

import pytest

REPOSITORY = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPOSITORY / "python"))

import moose_rs  # noqa: E402


@pytest.fixture(scope="session")
def solver() -> str:
    """The program moose-rs: MOOSE_RS_SOLVER, or the one that cargo built in this checkout."""
    named = os.environ.get("MOOSE_RS_SOLVER")
    built = [REPOSITORY / "target" / kind / "moose-rs" for kind in ("release", "debug")]
    for candidate in ([Path(named)] if named else []) + built:
        if candidate.is_file():
            return str(candidate)
    pytest.fail("no moose-rs: run 'cargo build --release -p mrs-cli' or set MOOSE_RS_SOLVER")


@pytest.fixture()
def folder(tmp_path: Path) -> Path:
    """A folder of a service with the example input."""
    shutil.copy(REPOSITORY / "examples" / "heat_block.i", tmp_path / "heat_block.i")
    return tmp_path


@pytest.fixture()
def service(folder: Path, solver: str):
    with moose_rs.Service.start(folder, solver=solver) as started:
        yield started

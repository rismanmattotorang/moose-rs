# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Gaussian R&D Team
"""The assistant's typed tools (implementation: `moosecase/tools.py`).

    python tools.py                       # the tool table as JSON: name, schema, confirmation
    python tools.py PROJECT NAME '{...}'  # one call on a project folder; approval is asked on the terminal

There is no option that approves in advance: a tool that needs approval asks on the terminal
and is refused when the terminal is not interactive.
"""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from moosecase.tools import ALWAYS, NEVER, ON_CHANGE, TOOLS, Refused, Tool, ToolHost, validate  # noqa: E402,F401


def _ask(request: dict) -> bool:
    if not sys.stdin.isatty():
        return False
    print(f"\n{request['tool']}: {request['summary']}", file=sys.stderr)
    for line in request["details"]:
        print(f"  {line}", file=sys.stderr)
    return input("approve? [y/N] ").strip().lower() == "y"


def main(argv: list[str]) -> int:
    if len(argv) == 1:
        print(json.dumps(ToolHost.list_tools(None), indent=1))
        return 0
    if len(argv) not in (3, 4):
        print(__doc__, file=sys.stderr)
        return 2
    host = ToolHost(argv[1], approver=_ask)
    out = host.call(argv[2], json.loads(argv[3]) if len(argv) == 4 else {})
    print(json.dumps(out, indent=1))
    return 0 if out["status"] == "ok" else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))

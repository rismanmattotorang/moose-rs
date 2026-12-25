#!/bin/sh
# Acceptance tests inside Blender without a window. The extension is built and installed
# into a temporary user directory; the Blender installation and the user's settings are not
# touched.   usage: scripts/test_blender.sh [script.py [args]]   (default: tests/blender_acceptance.py)
set -eu
here=$(cd "$(dirname "$0")/.." && pwd)
BLENDER=${BLENDER:-/Applications/Blender.app/Contents/MacOS/Blender}
export MOOSE_RS=${MOOSE_RS:-$here/../target/release/moose-rs}
export MOOSECASE_MESHER_PYTHON=${MOOSECASE_MESHER_PYTHON:-$here/.venv/bin/python}
[ -x "$MOOSE_RS" ] || { echo "moose-rs not found at $MOOSE_RS (cargo build --release -p mrs-cli)"; exit 2; }
[ -x "$MOOSECASE_MESHER_PYTHON" ] || { echo "no interpreter at $MOOSECASE_MESHER_PYTHON (see README.md)"; exit 2; }
tmp=$(mktemp -d "${TMPDIR:-/tmp}/moose_bridge.XXXXXX")
[ -n "${KEEP:-}" ] || trap 'rm -rf "$tmp"' EXIT
export BLENDER_USER_RESOURCES="$tmp/user"
mkdir -p "$BLENDER_USER_RESOURCES" "$tmp/work"
python3 "$here/scripts/build_extension.py" --out "$tmp/dist" >/dev/null
"$BLENDER" --command extension install-file -r user_default -e "$tmp"/dist/moose_bridge-*.zip >"$tmp/install.log" 2>&1 \
  || { cat "$tmp/install.log"; exit 2; }
script=${1:-$here/tests/blender_acceptance.py}
[ $# -gt 0 ] && shift
"$BLENDER" -b --python-exit-code 1 --python "$script" -- "$tmp/work" "$@" 2>&1 \
  | grep -v -e '^Blender [0-9]' -e '^$' -e 'Read prefs' -e '^Info: ' || true
# the exit code of Blender is lost in the pipe; the script prints its verdict

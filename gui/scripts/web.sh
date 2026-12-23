#!/usr/bin/env bash
# Builds the page of the browser into gui/dist. Needs the target wasm32-unknown-unknown and
# wasm-bindgen of the version in Cargo.lock:
#   rustup target add wasm32-unknown-unknown
#   cargo install wasm-bindgen-cli --version <version>
set -euo pipefail
cd "$(dirname "$0")/.."
version=$(grep -A1 '^name = "wasm-bindgen"$' Cargo.lock | sed -n 's/^version = "\(.*\)"/\1/p')
bindgen=${WASM_BINDGEN:-wasm-bindgen}
if [ "$("$bindgen" --version 2>/dev/null)" != "wasm-bindgen $version" ]; then
  echo "wasm-bindgen $version is needed: cargo install wasm-bindgen-cli --version $version" >&2
  exit 1
fi
profile=${PROFILE:-web}
cargo build -p mrs-gui --lib --target wasm32-unknown-unknown --profile "$profile" "$@"
target=${CARGO_TARGET_DIR:-target}
mkdir -p dist
[ "$profile" = dev ] && folder=debug || folder=$profile
"$bindgen" --target web --no-typescript --out-dir dist \
  "$target/wasm32-unknown-unknown/$folder/mrs_gui.wasm"
if command -v wasm-opt >/dev/null; then
  wasm-opt -Os --all-features -o dist/small.wasm dist/mrs_gui_bg.wasm
  mv dist/small.wasm dist/mrs_gui_bg.wasm
fi
cp web/index.html web/style.css web/start.js web/icon.svg dist/
ls -l dist

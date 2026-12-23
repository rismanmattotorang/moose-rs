#!/usr/bin/env bash
# Makes gui/dist/MOOSE-RS.app for macOS: the workbench, the solver, the examples and the icon.
#   SOLVER   a moose-rs that is built already; without it the solver is built here
# Copy the app to the folder Applications and keep its icon in the Dock.
# It is signed for this machine only. To give it to others, sign and notarise it with an account
# of Apple.
set -euo pipefail
cd "$(dirname "$0")/.."
target=${CARGO_TARGET_DIR:-target}
cargo build --release -p mrs-gui --bin moose-rs-gui "$@"
solver=${SOLVER:-}
if [ -z "$solver" ]; then
  (cd .. && env -u CARGO_TARGET_DIR cargo build --release -p mrs-cli)
  solver=../target/release/moose-rs
fi
version=$(sed -n '/^\[workspace.package\]/,/^\[/s/^version = "\(.*\)"/\1/p' Cargo.toml)
app=dist/MOOSE-RS.app
rm -rf "$app"
mkdir -p "$app/Contents/MacOS" "$app/Contents/Resources/examples"
cp "$target/release/moose-rs-gui" "$app/Contents/MacOS/"
cp "$solver" "$app/Contents/MacOS/moose-rs"
cp assets/moose-rs.icns ../LICENSE "$app/Contents/Resources/"
cp ../examples/*.i "$app/Contents/Resources/examples/"
cat > "$app/Contents/Info.plist" <<PLIST
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0"><dict>
<key>CFBundleName</key><string>MOOSE-RS</string>
<key>CFBundleDisplayName</key><string>MOOSE-RS</string>
<key>CFBundleIdentifier</key><string>id.gaussian.moose-rs</string>
<key>CFBundleExecutable</key><string>moose-rs-gui</string>
<key>CFBundleIconFile</key><string>moose-rs</string>
<key>CFBundlePackageType</key><string>APPL</string>
<key>CFBundleShortVersionString</key><string>$version</string>
<key>CFBundleVersion</key><string>$version</string>
<key>LSApplicationCategoryType</key><string>public.app-category.developer-tools</string>
<key>NSHighResolutionCapable</key><true/>
</dict></plist>
PLIST
plutil -lint "$app/Contents/Info.plist"
codesign --force --deep --sign - "$app"
du -sh "$app"

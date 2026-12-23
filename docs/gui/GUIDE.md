# Using the workbench

## Start

Build the solver first (`cargo build --release -p mrs-cli`). The workbench finds `moose-rs` beside
itself or on the `PATH`; `--solver FILE` names another one, also an original MOOSE program.

```bash
cd gui
cargo run --release -p mrs-gui -- ../examples/heat_block.i     # desktop
```

As an app for the Dock of macOS, with the solver and the examples inside:

```bash
scripts/app.sh                                                 # makes gui/dist/MOOSE-RS.app
cp -R dist/MOOSE-RS.app /Applications/
```

Started from the Dock or the Finder, it works in the folder `MOOSE-RS` of your home, which it makes
with the examples at the first start. For another folder: `open -a MOOSE-RS --args FOLDER`. The app
is signed for the machine that made it only. On Linux, install `assets/moose-rs.desktop` and
`assets/moose-rs.png` where your desktop looks for them.

In the browser:

```bash
rustup target add wasm32-unknown-unknown
cargo install wasm-bindgen-cli --version 0.2.130               # the version in gui/Cargo.lock
scripts/web.sh                                                 # makes gui/dist
cargo run --release -p mrs-gui-server -- ../examples --pages dist
```

Open the address that it prints. The part behind `#` is the token; without it the server refuses.
The server is for one user on this machine. From another one, use `ssh -L 8765:127.0.0.1:8765`.

## The window

| Place | What it is for |
|---|---|
| Left: **Model** | The blocks of the input with their types. A dot marks a finding, grey a block that is switched off. The right mouse button opens a menu |
| Left: **Files**, **Runs** | Inputs, results and tables of the folder; all runs, with threads for the next one |
| Middle: **Settings** | The parameters of the selected block: those that are set and those that are required; *All* shows the others. The star puts a parameter into the form, the flask into a study, the arrow back to its default |
| Middle: **Text** | The input as it is in the file. Settings and text always agree |
| Middle: **Form** | The parameters with a star, for people who only use the model. *App view* hides the rest |
| Right: **Graphics** | Mesh and fields. Left button turns (in the plane it shifts), right button or shift shifts, the wheel zooms, a click shows the value; in an element variable it also adds its history to the curves. The ruler draws a line across the picture and plots the values along it, on the surface or on the cut. In solids, lines of equal value lie on the surface and on the cut; surfaces of equal value replace the skin |
| Right: **Curves** | Postprocessors and vector postprocessors of all files opened |
| Right: **Study** | Values such as `1 2 5`, `0:1:11` (eleven values from 0 to 1) or `1:1000:4 log` for each parameter; it starts with the present value and a fifth to both sides |
| Right: **Versions** | States of the input that were kept, and what changed since |
| Below | Messages with proposals, the log of the solver, residuals while it solves |

## Keys

`⌘` stands for the control key outside of macOS.

| Key | | Key | |
|---|---|---|---|
| ⌘K | Search commands, blocks, object types | ⌘S | Save |
| ⌘↩ | Run | ⌘. | Stop |
| ⌘B | Check with the solver | ⌘M | Mesh |
| ⇧⌘A | Add to the selected block | F2 | Rename with all references |
| ⌘D | Duplicate | ⌘⌫ | Remove |
| ⌘/ | Switch a block on or off | ⌘Z, ⇧⌘Z | Undo, redo |
| ⌘1, ⌘2 | Settings, text | ⌘N | New input |

## Files it writes

Beside your input: the results of the solver, and `name.form.json` if you made a form. In
`.moose-rs` of the folder: versions, the runs of studies, and the log of what was changed.

## Driving the window from a script

For tests and pictures, the feature `driver` lets a program send clicks and keys to the real window
in the background. It is not in normal builds.

```bash
printf 'wait 1000\nclick id:run\nwait 5000\nscreenshot result.png\n' |
  GPUI_KIT_DRIVER=stdin GPUI_KIT_DRIVER_SIZE=1440x900 \
  cargo run -p mrs-gui --features driver -- ../examples/heat_block.i
```

## The logo

`gui/assets/logo.svg` is the icon, `logo-small.svg` the drawing for 32 pixels and less, `mark.svg` the
head alone. `gui/scripts/logo.py` draws them and all pictures made from them; change it there.

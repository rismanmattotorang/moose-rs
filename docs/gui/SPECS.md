# Specification of the graphical front end

The front end of moose-rs is one workbench in Rust that runs as a desktop program and as a page in
the browser. This document says what it does, how it is built and how it is tested. The plan and
the measured state are in [ROADMAP.md](ROADMAP.md), the use in [GUIDE.md](GUIDE.md). It belongs to
section 19 of [SPECS.md](../../SPECS.md).

## 1. Purpose and measure

* **Peacock** is the graphical interface of MOOSE: Python, Qt and VTK. Its functions are ported,
  and its knowledge about MOOSE inputs is reused. MOOSE has the current version in
  `python/peacock` (LGPL-2.1), from which code is derived with its notices. The older repository
  `Kitware/peacock` (Apache-2.0) was read for behaviour only.
* **COMSOL Multiphysics** is the commercial measure for how a modelling environment is organised:
  a model builder with settings and graphics side by side, studies with parameter sweeps,
  simplified applications made from models, and a model manager with versions and comparisons.
  Only ideas are taken; no text, icon or design.

What the workbench does differently from both, on purpose:

| Observation | Decision here |
|---|---|
| Peacock writes the whole input anew after an edit and loses layout and some comments | An edit changes the characters of its parameter only; everything else stays byte for byte |
| Peacock needs a compiled application to know the syntax | The syntax of MOOSE is built in; a solver refines it. The solver may also be an original MOOSE program |
| Problems appear when the solver starts | Every keystroke is checked: names, types, references, required parameters, with a proposal and the line |
| COMSOL finds functions through ribbons with many tabs | One search field for commands, blocks and every object type; keys for all main commands |
| COMSOL stores models in a binary file | The model is the text input of MOOSE. It works with version control, and the text can be edited beside the settings at any time |
| COMSOL compares versions inside of its own database | Versions are plain files in the folder; the comparison is by meaning: parameters and blocks, not lines |
| COMSOL offers applications through a separate builder and server | A star beside a parameter puts it into a form; the *App view* shows only the form and the results |
| Renaming an object breaks references | Renaming a block changes every parameter that refers to it, in one step that can be undone |

COMSOL remains ahead in geometry modelling, physics interfaces with guided set-up, and the number
of plot types. Section 7 lists what is missing.

## 2. Technology

| Choice | Reason | Alternative considered |
|---|---|---|
| **GPUI 0.3** with **gpui-kit 1.1** (Apache-2.0) for the desktop *and* the browser | The same code compiles to macOS, Linux, Windows and, through WebGPU or WebGL 2, WebAssembly on stable Rust. gpui-kit has the editor, menus, panels and test support | Leptos 0.8 for the browser: accessible DOM, but a second user interface to write and test |
| **axum 0.8** and **tokio** (MIT) for the server | Maintained by the tokio project, listed in SPECS.md section 20 already | `actix-web`; `tiny_http` without streaming |
| Drawing of fields in Rust on the processor | The same picture and the same picking on both front ends, testable without a graphics card, exact values at the pointer. Only the surface is drawn | wgpu inside of GPUI: GPUI has no public hook for foreign render passes on all platforms |
| Result files by `mrs-io` | Exists, with a fuzz target | VTK by a C++ binding |
| `png`, `getrandom` (MIT/Apache-2.0) | Pictures; random token | writing a PNG encoder |

This replaces React, Tauri, Nivo, vtk.js and egui of the first plan. The price is known: a page
drawn on a canvas is less accessible than HTML (GPUI exposes roles and names to the systems on the
desktop; in the browser this is not verified), and its text cannot be selected or found by the
browser itself.

The front end is a Cargo workspace of its own in `gui/`, because a user interface brings several
hundred packages. The solver builds and is checked without them.

```
gui/crates/mrs-gui-core     what the front ends know: no window, no network, no process
gui/crates/mrs-gui-server   files, runs, studies, versions; program moose-rs-web
gui/crates/mrs-gui          the workbench; program moose-rs-gui, and the page
gui/web                     HTML, start script and fonts of the page
gui/scripts                 check.sh, web.sh
```

```
 desktop                           browser
 workbench ─ Backend ┐             workbench (WebAssembly) ─ Backend ┐
                     │ direct call                                    │ HTTP: JSON, scenes binary
                     └──────────► Service ◄── axum, token ◄───────────┘
                                     │ child processes
                                     └► moose-rs, or a MOOSE program
```

## 3. Functions

Peacock's parts and what became of them:

| Peacock | Here | State |
|---|---|---|
| `InputTree`, `BlockTree`, `BlockInfo`, `ParameterInfo` | `document`, `syntax`: outline with byte ranges, table of classes and parameters | ported |
| `ExecutableInfo`, `JsonData` | `Syntax::from_moose`, `Syntax::apply_solver` | ported |
| `BlockEditor`, `ParamsTable`, `ParamsByGroup` | page *Settings*: required ones first, groups, filter, choices from the input | ported |
| `CommentEditor` | page *Text*; comments stay where they are | replaced |
| `CheckInputWidget` | *Check*, and findings while typing | ported, extended |
| `InputFileEditorWithMesh`, `BlockHighlighterPlugin`, `BCHighlighter` | *Mesh*; blocks and sets in the graphics | ported, marking by menu |
| `TimeStepEstimate` | `expected_steps` | ported |
| `ExecuteOptionsPlugin`, `ExecuteRunnerPlugin`, `JobRunner` | *Run*, *Stop*, threads; list of runs | ported |
| `ConsoleOutputViewerPlugin` | page *Log* | ported |
| `ExodusViewer` with its plugins | page *Graphics*: variables, range, colour maps, blocks, sets, contours, clip, times, camera, picture | ported |
| `PostprocessorViewer`, `VectorPostprocessorViewer` | page *Curves*: several files, choice of the abscissa, logarithmic axis, export | ported |
| `PythonConsoleWidget`, export of Python scripts | — | not ported: no Python here |
| `Preferences` | — | open |

Beyond Peacock, after the measure of COMSOL: studies over one or more parameters with a table and a
chart of the results; versions with notes, comparison by meaning and return to a version; comparison
of the results of two runs; line plots along a line drawn across the picture; forms and the App view; residual histories while solving.

## 4. Rules

* **G1 Lossless.** `set` changes the bytes of one value, `set` to nothing removes one line, and
  undo brings back the same bytes.
* **G2 One syntax.** The outline accepts what the parser of the solver (`mrs-hit`) accepts, and
  finds the same parameters with the same values.
* **G3 No false alarms.** An input that MOOSE accepts gives no error. Doubt is a warning.
* **G4 Nothing is hidden.** What exists in MOOSE but not in the solver is shown and marked. A
  curve reduced to the width of the window keeps the extremes of every pixel column (report,
  Prop. 11).
* **G5 The window does not wait.** Files, solver and scenes are handled outside of the thread that
  draws. While a scene is on its way, only the last further request is kept.

## 5. Security

Whoever reaches the service can write files and start the solver, so:

* The server listens on `127.0.0.1` unless told otherwise. Every request needs a token of 192
  random bits that it prints at its start. The token stands behind the `#` of the address, which
  browsers do not send, and is compared in constant time.
* Requests with a foreign `Host` are refused (DNS rebinding). The page has a content security
  policy without foreign sources; fonts and icons come with it.
* All paths are relative to one folder. `..`, absolute paths and symbolic links that lead out of it
  are refused.
* Only the solver named at the start of the program is started, without a shell. Arguments have
  the form of parameters.
* Everything that changes files or starts something is written to `.moose-rs/log.txt`.
* There is no encryption: over a network, use a tunnel (`ssh -L`) or a proxy with TLS.
* The three crates contain no `unsafe`.

## 6. Tests

| Test | Where |
|---|---|
| Rules G1 to G3 on the inputs of MOOSE (`MOOSE_DIR` names a checkout) | `mrs-gui-core/tests/corpus.rs` |
| Edits, names, switching, findings, comparison; arbitrary texts | `mrs-gui-core/tests/document.rs` |
| Areas of surfaces, cuts and level surfaces against exact values; picking; reduction of curves; log; studies; forms | `mrs-gui-core/tests/views.rs` |
| Runs with the real solver, stopping, studies, versions, paths, token | `mrs-gui-server/tests` |
| The workbench in a window without a screen: open, edit, run, results | `mrs-gui/tests` |
| The page in a real browser, the program on a real screen | by hand, see the roadmap |

`gui/scripts/check.sh` runs all but the last.

## 7. Not done

Geometry and mesh editing with the mouse; guided set-up of physics; streamlines, arrows and
several views at once; runs on other machines or queues; several
users; preferences that are kept; drawing on the graphics card for very large meshes; curved sides
of higher-order elements (their corners are joined by flat sides).

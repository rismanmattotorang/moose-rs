# Plan of the graphical front end

A phase is closed when its tests pass on real inputs. What is written here as measured was
measured with the state that it is committed with.

| Phase | Content | Closed by |
|---|---|---|
| F0 | Study of Peacock and COMSOL, technology, specification, workspace | [SPECS.md](SPECS.md) |
| F1 | Outline with places, table of classes and parameters, checks, edits without loss | Rules G1 to G3 on the inputs of MOOSE |
| F2 | Service: files, runs, stopping, log, residuals, check, mesh | Runs of the real solver |
| F3 | Result files, surfaces, cuts, level sets, colours, camera, picking, pictures | Areas and values against exact ones |
| F4 | Tables, curves, histories, export | Reduction keeps extremes |
| F5 | Server for the browser: token, `Host`, policy, binary scenes | Requests that must be refused |
| F6 | Workbench on GPUI, desktop and browser | Keys and clicks in a window; both started for real |
| F7 | Studies, versions, comparison, forms, App view | Study with the real solver; form in the window |
| F8 | Checks as one script and in CI, licences, fuzz target, guide | `gui/scripts/check.sh` |

## State on 23 December 2026

All phases are closed. Measured on macOS 15 (Intel Core i3-8100, 4 cores), with builds of other
programs running at the same time:

| What | Result |
|---|---|
| Core | 35 tests pass, 3 of them on the inputs of MOOSE |
| Service and server | 10 tests pass, with the real solver |
| Workbench | 6 tests in a window of GPUI pass: editing, mistakes, blocks, search, every page, a solved model with a line plot |
| Desktop | The window was started and driven through three models: fields in the plane and in space, contours, surfaces of equal value, curves, a study, versions, a form, light and dark |
| Browser | Chromium with WebGPU: an input opened, solved with live residuals, its field and text shown. The program has 20.2 MB, 6.5 MB compressed; the server does not compress yet |
| Fuzz target `gui` | 20,340 inputs in one minute without a failure |

Not tried: Linux and Windows desktops, other browsers, the fallback without WebGPU, meshes of
industrial size, screen readers. Times of drawing were not measured.

## Compared with COMSOL Multiphysics

The choices that differ from COMSOL, with their reasons, are in section 1 of [SPECS.md](SPECS.md).
Nobody has compared the two with users yet, so there is no claim here that work goes faster.

What COMSOL has and this workbench does not: building and importing geometry, meshing controls, a
material library, guided set-up of a physics, plot groups with arrows and streamlines, reports,
applications that are compiled to a file. The first three wait for the solver and its mesh
generators; the others are listed below.

## Next

1. Several views, arrows and streamlines.
2. Preferences that are kept; choice of panels.
3. Guided set-up: from a physics and a mesh to a complete input.
4. The control plane of section 19.1 of [SPECS.md](../../SPECS.md) instead of processes started by
   the service, with queues and other machines.
5. Compressed transfer of the program, a smaller one with `wasm-opt`.
6. Drawing on the graphics card for meshes with more than some hundred thousand visible sides.

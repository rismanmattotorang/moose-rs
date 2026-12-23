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

STATE

## Next

1. Line plots through the body, several views, arrows and streamlines.
2. Preferences that are kept; choice of panels.
3. Guided set-up: from a physics and a mesh to a complete input.
4. The control plane of section 19.1 of [SPECS.md](../../SPECS.md) instead of processes started by
   the service, with queues and other machines.
5. Drawing on the graphics card for meshes with more than some hundred thousand visible sides.

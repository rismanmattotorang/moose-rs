# vendors/ — pinned upstream sources

Reference clones used to validate `SPECS.md` and to serve as oracles and reading material during the port.

**Rules**

1. **Read-only.** Never edit a file under `vendors/`. A change needed upstream is proposed upstream.
2. **Never built into a release.** Oracles (MOOSE, DOLFINx, openCFS) are built by `xtask oracle` into a separate prefix; moose-rs links only what `SPECS.md` §5 and §20.3 list.
3. **Shallow clones** (`--depth 1`), about 5.5 GB in total. Fetch history only if a task needs it.
4. **Licences differ.** Reading is always allowed; copying or translating code is governed by the licence column. Translating LGPL-2.1 sources (MOOSE, libMesh) into Rust creates a derived work under LGPL-2.1, which is the licence of moose-rs. Do **not** copy from GPL sources (`ruhit` is not vendored for that reason) and do not copy LGPL-3.0 code (FEniCSx, preCICE) into moose-rs crates.
5. To re-pin: update the commit here, in the header of `SPECS.md` and in Table III of the report, then re-run the measurements of `SPECS.md` Appendix A.

Cloned on 20 December 2026.

## Anchor, substrate and lanes

| Directory | Upstream | Commit | Commit date | Licence | Role |
|---|---|---|---|---|---|
| `moose` | https://github.com/idaholab/moose | `84fc6272` | 2026-12-18 | LGPL-2.1 | **Anchor**: source of truth for behaviour, tests and input syntax; port source; oracle |
| `libmesh` | https://github.com/libMesh/libmesh | `7c585c5f` | 2026-12-18 | LGPL-2.1 | Mesh, FE, DofMap, adaptivity — kept in C++ behind `mrs-libmesh-sys` (stage M1) |
| `petsc` | https://gitlab.com/petsc/petsc | `c02fb0c3` (3.26.2) | 2026-12-19 | BSD-2-Clause | Linear and nonlinear solvers, device matrix types — kept |
| `mfem` | https://github.com/mfem/mfem | `d7092697` | 2026-12-18 | BSD-3-Clause | Reference for MOOSE's MFEM back end and for high-order device assembly (context benchmark P8) |
| `neml2` | https://github.com/applied-material-modeling/neml2 | `2363e563` | 2026-12-18 | MIT | Constitutive-model library used by MOOSE; reference for `mrs-ml` |
| `dolfinx` | https://github.com/FEniCS/dolfinx | `db75786e` | 2026-12-19 | LGPL-3.0-or-later | **Lane F** oracle (three-way comparison C11) |
| `basix` | https://github.com/FEniCS/basix | `57b050a9` | 2026-12-16 | MIT | Element tabulation reference for `mrs-fe` |
| `ffcx` | https://github.com/FEniCS/ffcx | `a468eec5` | 2026-12-15 | LGPL-3.0-or-later | Form compiler; defines the UFCx ABI (0.12) loaded by `mrs-forms` |
| `ufl` | https://github.com/FEniCS/ufl | `0adb58dd` | 2026-12-18 | LGPL-3.0-or-later | Form language of Lane F |
| `opencfs` | https://gitlab.com/openCFS/cfs | `6ef10b68` | 2026-12-18 | MIT | **Lane C** solver (acoustics, edge-element magnetics, piezoelectrics); has native preCICE support |
| `opencfs-testsuite` | https://gitlab.com/openCFS/Testsuite | `33371220` | 2025-04-02 | MIT | Reference cases for C12 |
| `precice` | https://github.com/precice/precice | `11b447d0` (3.5.0) | 2026-12-09 | LGPL-3.0 | Coupling library for Lane C stage C2 (linked dynamically) |
| `libceed` | https://github.com/CEED/libCEED | `1e0fe0c6` | 2026-12-16 | BSD-2-Clause | Reference for matrix-free operator decomposition |
| `vtk-js` | https://github.com/Kitware/vtk-js | `bd33ef42` | 2026-12-18 | BSD-3-Clause | Browser field rendering used by `web/` |
| `smiley` | private repository | not published | 2026-12-18 | Apache-2.0 | Inference engine (Smiley Core) behind `mrs-fm` and the agent layer. **Private repository**: anonymous HTTPS is refused; clone over SSH with an authorised key. Do not redistribute |

## Rust projects (`vendors/rust/`)

| Directory | Upstream | Commit | Commit date | Licence | Decision |
|---|---|---|---|---|---|
| `rsmpi` | https://github.com/rsmpi/rsmpi | `0c71d349` | 2026-07-08 | MIT / Apache-2.0 | **Adopt** — MPI binding |
| `faer` | https://codeberg.org/sarah-quinones/faer | `0ecd846d` | 2026-10-22 | MIT | **Adopt** — element-level dense algebra, test solves |
| `cubecl` | https://github.com/tracel-ai/cubecl | `dc5195f5` | 2026-12-19 | MIT / Apache-2.0 | **Adopt** — device kernels (hypothesis H2) |
| `ort` | https://github.com/pykeio/ort | `bcf76e38` | 2026-12-19 | MIT / Apache-2.0 | **Adopt** — ONNX Runtime binding for `mrs-fm`, `mrs-ml` |
| `precice-rust-bindings` | https://github.com/precice/rust-bindings | `1f41f8c4` | 2026-11-11 | LGPL-3.0-or-later | **Adopt** as an optional feature — preCICE participant (licence under legal review) |
| `rmcp` | https://github.com/modelcontextprotocol/rust-sdk | `eff3ff9a` | 2026-12-19 | Apache-2.0 | **Adopt** — MCP server in `mrs-agent` |
| `ratatui` | https://github.com/ratatui/ratatui | `87dd4e3b` | 2026-12-16 | MIT | **Adopt** — terminal panel |
| `wgpu` | https://github.com/gfx-rs/wgpu | `cf742e1d` | 2026-12-18 | MIT / Apache-2.0 | **Adopt** — native viewer |
| `egui` | https://github.com/emilk/egui | `74e4dac7` | 2026-12-17 | MIT / Apache-2.0 | **Adopt** — native viewer UI |
| `num-dual` | https://github.com/itt-ustutt/num-dual | `e3e7eb78` | 2026-11-17 | MIT / Apache-2.0 | Reference — dual-number design for `mrs-ad` |
| `petsc-rs` | https://gitlab.com/petsc/petsc-rs | `b5530cb1` | 2025-06-03 | BSD-2-Clause | Reference — binding patterns (experimental, unpublished) |
| `fenris` | https://github.com/InteractiveComputerGraphics/fenris | `7181b156` | 2023-09-25 | MIT / Apache-2.0 | Reference — assembly API (dormant) |
| `russell` | https://github.com/cpmech/russell | `c05a3040` | 2026-12-14 | MIT | Reference — sparse-solver wrappers |
| `kryst` | https://github.com/tmathis720/kryst | `cf965f4a` | 2026-07-22 | MIT | Reference — PETSc-shaped Krylov API (single author; benchmark before any use) |
| `nd` | https://codeberg.org/nd-project/nd | `68fec6ab` | 2026-10-30 | BSD-3-Clause | Reference — elements and grids in Rust |
| `cuda-rust` | https://github.com/NVIDIA/cuda-rust | `42786cc8` | 2026-12-18 | Apache-2.0 | Reference — rustc-to-PTX (early-stage research) |

## Not vendored

* **Tauri, Nivo, uPlot, React** — consumed as released packages (`Cargo.toml`, `package.json`); nothing to read at source level for the design.
* **hypre, MUMPS, SuperLU_DIST, SLEPc, Kokkos** — obtained through the PETSc build (`--download-*`).
* **ParaView / Catalyst / VTK** — installed binaries; the Catalyst 2 API is a stable C interface.
* **`ruhit`** (GPL-2.0) — rejected; not cloned to avoid accidental reuse.

Licences in the tables were read from each repository's licence file or manifest at the pinned commit; confirm against the file before any redistribution decision.

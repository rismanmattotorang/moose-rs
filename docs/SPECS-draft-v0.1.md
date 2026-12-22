# moose-rs — Technical Specification (SPECS.md)

| | |
|---|---|
| **Document status** | Draft v0.1 — for review by the moose-rs core team |
| **Anchor baseline** | `github.com/idaholab/moose` `next`/default branch @ `84fc6272` (18 Dec 2026), LGPL-2.1 |
| **Key dependency baseline** | libMesh @ `7c585c5` (18 Dec 2026, LGPL-2.1), PETSc (submodule, BSD-2), TIMPI, MetaPhysicL |
| **Complementary stacks** | **FEniCSx** (UFL, Basix, FFCx, DOLFINx 0.10.x; LGPL-3.0-or-later) — *custom-solver authoring lane*; **openCFS** (TU Graz/Vienna/Erlangen lineage; MIT) — *specialised complementary solver* |
| **Porting method** | AI-assisted port (Claude Fable / Claude Opus) under an oracle-first, gate-controlled strategy (§10–§11) |

> **How this document is grounded.** MOOSE and libMesh were cloned and measured locally (LOC counts below are `.C/.h` lines under `src`/`include`; Python, tests, docs and inputs are excluded). FEniCSx and openCFS facts come from their public documentation and papers. Items I could not verify are flagged *(verify)* and collected in Appendix B. Durations and performance multipliers are planning proposals, to be re-based at gate G0.

---

## 0. Executive summary

MOOSE is a **registry-driven, input-file-driven multiphysics framework**: ~552 k lines of framework C++, ~600 k lines of physics modules, **3,554 registered objects**, **590 actions**, **3,111 test-specification files and 10,212 input (`.i`) files**. It delegates mesh, finite-element and DOF machinery to **libMesh** (~438 k LOC) and nonlinear/linear solves to **PETSc** (via SNES/KSP, hypre, MUMPS, …). It already has three execution back-ends in-tree — libMesh/CPU, **Kokkos (GPU)** (~37 k LOC, a restricted CRTP-style subset), and **MFEM** (~30 k LOC) — plus NEML2/libTorch for ML material models, automatic differentiation (MetaPhysicL dual numbers), FV and linear-FV systems, MultiApp/Transfer coupling, and an agent-ready surface (`AGENTS.md`, a language server `MooseServer`, `MooseControl`, JSON syntax dump).

**Strategy in one sentence:** *moose-rs ports MOOSE's contract — the HIT input language, the object/action/registry model, the numerical semantics, and the test corpus — onto a Rust core, keeping libMesh and PETSc behind narrow FFI boundaries first and replacing libMesh selectively later; FEniCSx is attached only as a variational-form compiler/verification lane, and openCFS only as a frequency-domain acoustics/electromagnetics solver coupled through MOOSE's MultiApp mechanism.*

### 0.1 The Single-Anchor Policy (binding on every section of this spec)

| Rule | Statement |
|---|---|
| **A1** | **moose-rs is the only general-purpose multiphysics platform.** All physics, meshes, inputs, solvers, outputs and workflows default to it. |
| **A2** | **FEniCSx is not a second framework.** It is used for (i) authoring *custom weak forms* in UFL and compiling them with FFCx into kernels that moose-rs loads as ordinary objects, (ii) an *independent verification oracle* (same weak form, same mesh, three-way comparison), and (iii) Basix as a reference for element tabulation. No DOLFINx mesh, assembly, or solver stack is used in production runs. |
| **A3** | **openCFS is not a second framework.** It is invoked only for a closed list of domains where MOOSE has little or no native capability (§2.3: frequency-domain acoustics/aeroacoustics with PML and non-conforming interfaces, harmonic/magnetic edge-element EM, piezo/vibro-acoustics) and only through moose-rs's MultiApp/Transfer interface. |
| **A4** | **One input language** (HIT `.i`), **one object registry**, **one test harness**, **one provenance/agent API**, **one coupling mechanism** (MultiApp + Transfers). Lane-specific files (UFL, openCFS XML) are *wrapped* by moose-rs objects, never run bare in production workflows. |
| **A5** | **Maintenance budget:** ≥ 80 % of engineering effort goes to the anchor; each lane has a named owner, a size cap (§2.4) and *promotion/sunset rules* so lanes do not grow into parallel platforms. |
| **A6** | **Promotion rule:** a lane feature that is used by ≥ 3 distinct workflows is ported natively into moose-rs (Rust module) and the lane dependency for that feature is retired. |

### 0.2 What stays C/C++ (summary; details §5)
PETSc and its solver packages (hypre, MUMPS, SuperLU_DIST, SLEPc), MPI, **libMesh and TIMPI (initially; selectively retired in M3)**, Exodus/NetCDF/HDF5, graph partitioners and mesh-generation contrib libraries, the MFEM and Kokkos runtimes (optional), libTorch/NEML2, thermochemistry/fluid-property contrib libraries, **openCFS** and **FFCx/UFL/Basix/DOLFINx** (external by design), and downstream MOOSE-based applications.

### 0.3 Acceptance criterion
On the §12 pipelines moose-rs must (a) pass ≥ 95 % of the Tier-0/1 subset of MOOSE's own test corpus under the *same tolerances declared in the test specs*, (b) match MOOSE's residual/Jacobian and Newton-history behaviour, (c) reach ≥ 0.95× MOOSE end-to-end throughput on CPU (G2) and ≥ 0.9× Kokkos-MOOSE on GPU for the supported object set (G4), and (d) pass the cross-code verification pipelines for both lanes.

---

## 1. Architecture of MOOSE (what we are porting)

### 1.1 Measured inventory (baseline `84fc6272`)

| Item | Value |
|---|---|
| Framework C++ (`framework/src` + `framework/include`) | ≈ 552 k LOC |
| Largest framework sub-directories (LOC) | `utils` 75 k, `kokkos` 37 k, `meshgenerators` 37 k, `base` 32 k, `mfem` 30 k, `problems` 22 k, `variables` 16 k, `interfaces` 15 k, `actions` 15 k, `outputs` 14 k, `postprocessors` 14 k, `userobjects` 14 k, `systems` 14 k, `transfers` 14 k, `constraints` 13 k, `loops` 13 k, `materials` 13 k, `mesh` 11 k, `auxkernels` 10 k, `kernels` 10 k, `bcs` 9 k, `csg` 9 k |
| Registered objects / actions | 3,554 `registerMooseObject*` (framework + modules) / 590 `registerMooseAction` |
| Test specs / inputs | 3,111 `tests` spec files; 10,212 `.i` input files; 55+ top-level test categories in `test/tests` |
| Tester types in specs (count of `type =`) | Exodiff 5,232 · CSVDiff 4,242 · RunException 2,857 · PetscJacobianTester 1,057 · RunApp 978 · JSONDiff 359 · CheckFiles 140 · PythonUnitTest 26 · AnalyzeJacobian 21 · XMLDiff 19 |
| In-tree back-ends | libMesh/CPU (default), Kokkos GPU, MFEM; NEML2 + libTorch for ML materials |
| Contrib in repo | hit (parser), wasp, mfem, neml2, pytorch, pyro, pyzag, conduit, exodiff, boost, json, pugixml, pcre, gtest, mtwist, peglib, … |
| Python tooling | `TestHarness`, `MooseDocs`, `pyhit`, `moosecontrol`, `mms`, `peacock` (GUI), `moosetree`, `jacobiandebug`, … |
| Agent surface already present | `AGENTS.md`/`CLAUDE.md` contributor guidance, `MooseServer` (language server), `MooseControl`, `--json`/`--syntax` dumps, `Capabilities` registry |

**Modules (C++ LOC in `src`+`include`):** solid_mechanics 112 k (the former `tensor_mechanics`; the old directory only holds a deprecation stub), navier_stokes 83 k, thermal_hydraulics 67 k, phase_field 54 k, porous_flow 42 k, stochastic_tools 36 k, fluid_properties 33 k, reactor 25 k, xfem 25 k, subchannel 19 k, contact 19 k, ray_tracing 19 k, heat_transfer 18 k, geochemistry 16 k, peridynamics 11 k, optimization 8 k, chemical_reactions 6 k, shifted_boundary_method 5 k, functional_expansion_tools 4 k, rdg 3 k, **electromagnetics 2.6 k**, solid_properties 2 k, misc 1.7 k, scalar_transport 1.5 k, level_set 1.5 k, external_petsc_solver 1.4 k, fsi 1.3 k, combined 0.2 k.

### 1.2 Layered execution model

```
input.i  (HIT)                                   ← parser: contrib/hit + WASP; schema from the registry (--json)
   │
   ▼
Parser → Syntax → ActionWarehouse                ← ~590 Actions translate input blocks into "add_*" tasks
   │       (e.g. add_mesh, add_variable, add_kernel, add_material, add_bc, add_user_object, add_multi_app …)
   ▼
MooseApp  (Factory, Registry, AppFactory, Capabilities, ExecFlagRegistry, TheWarehouse)
   │
   ▼
Problem: FEProblemBase  (Assembly, MaterialPropertyStorage, Adaptivity, GeometricSearch, MultiApps, Transfers)
   ├─ Systems: NonlinearSystem(Base) · AuxiliarySystem · LinearSystem · (Eigen) · DisplacedSystem
   ├─ Objects: Kernels, DGKernels, InterfaceKernels, BCs/IntegratedBCs/NodalBCs, Constraints (mortar/nodal), ICs,
   │           Materials/FunctorMaterials, AuxKernels, UserObjects, Postprocessors, VectorPostprocessors, Reporters,
   │           Functions, Functors, Dampers, Indicators/Markers, Controls/ChainControls, Outputs, Positions, MeshDivisions
   ├─ FV: FVKernels/FVBCs (cell-centred, monolithic) · LinearFV (segregated, assembled) · HDG kernels
   └─ Backends: libMesh/CPU · Kokkos (GPU, restricted) · MFEM (alternate FE stack)
   ▼
Executioner / Executor: Steady · Transient · Eigenvalue(+NonlinearEigen) · fixed-point/Picard/Secant/Steffensen · MultiSystem
   │       TimeIntegrators · TimeSteppers · Predictors · Convergence objects · LineSearches
   ▼
PETSc: SNES (Newton, PJFNK/JFNK/FD) · KSP · PC (hypre, ASM, FieldSplit, LU, MUMPS…) · Vec/Mat (CPU & GPU backends)
   ▼
libMesh: Mesh/DistributedMesh/Elem/Node · FE families & quadrature · DofMap · Systems · AMR + error estimators
         · partitioners (METIS/ParMETIS/…) · Exodus/Nemesis/GMV I/O · mesh generation (TetGen/Triangle/NetGen/poly2tri/Qhull)
   ▼
TIMPI → MPI
```

### 1.3 Components and port classification

| Component | Responsibility / notable facts | Port class |
|---|---|---|
| **HIT parser, `InputParameters`, `Syntax`, `Registry`, `Factory`, `AppFactory`** | Typed parameter objects with documentation, defaults, ranges, deprecations, error messages tied to input file:line; objects self-register; JSON syntax dump drives docs, GUI, LSP | **Rewrite (core)** — highest value/risk ratio; defines the input contract |
| **ActionWarehouse/Actions** (590) | Ordered task graph creating the problem; `Physics`, `ActionComponents`, `[Components]` syntax is the newer, higher-level layer | **Rewrite (core)** as typed builders; keep the task ordering semantics |
| **MooseApp, TheWarehouse** | App lifecycle, command line, capabilities, restart/recover, object warehouse with attribute queries and dependency resolution | **Rewrite (core)** |
| **FEProblemBase & Assembly** (22 k + related) | Element/face/neighbour loops, shape-function caches, residual/Jacobian tagging, scaling, material property storage, geometric search, adaptivity hooks, displaced mesh | **Rewrite (core)** |
| **Variables & Systems** (16 k + 14 k) | Field/array/vector/scalar/nodal variables; DOF indexing; solution vectors with tags | **Rewrite**, on top of libMesh DofMap (M1) |
| **Kernels/BCs/DG/Interface/Nodal/Scalar objects** | Virtual per-quadrature-point hooks (`computeQpResidual/Jacobian/OffDiag`) with AD variants | **Rewrite** — generics + static dispatch (Kokkos-MOOSE already moved this way) |
| **AD** (`ADReal`, MetaPhysicL `DualNumber` with sparse derivative arrays, `MOOSE_AD_MAX_DOFS_PER_ELEM`) | Exact Jacobians from residual code | **Rewrite** (`Dual<R,N>`, arena-backed sparse duals) |
| **Materials / FunctorMaterials / Functors** | Property declaration/request with dependency resolution, stateful (old/older) properties, block/boundary restriction; unified `Functor` abstraction across variables, functions, materials | **Rewrite**; typed property handles replace string lookups |
| **FV & LinearFV** | Face info, interpolation methods, limiters, gradient methods; INSFV in navier_stokes | **Rewrite** (Tier 1) |
| **Constraints, mortar, contact** | Mortar segment generation, Lagrange multipliers, node-face constraints, geometric search | **Rewrite** (Tier 1–2); hardest geometry code |
| **MultiApps/Transfers** | Sub-app lifecycle, communicators, field/postprocessor/UO/mesh-to-mesh interpolation, fixed-point coupling | **Rewrite (core)** — also the lane-coupling mechanism |
| **UserObjects/Postprocessors/VPP/Reporters** | Reductions, spatial/general UOs, threaded UOs, reporter data model | **Rewrite** |
| **Outputs & restart** | Exodus, Nemesis, CSV, JSON, VTK/XDMF, console, checkpoint (libMesh+capnp-style), recover | **Rewrite** I/O logic; keep NetCDF/HDF5 C libs |
| **Mesh & MeshGenerators** (11 k + 37 k) | Mesh generators as a composable DAG; subdomain/sideset ops; stitching; CSG (9 k) | **Rewrite**, generators first as pure functions on a mesh-IR |
| **Adaptivity** | libMesh h-refinement/coarsening with error estimators; Indicators/Markers | **Stay on libMesh (M1–M2)**, native later |
| **Executioners/TimeIntegrators/Steppers** | Steady/Transient, BDF/implicit-Euler/CN/explicit RK, adaptive dt | **Rewrite** |
| **Preconditioners/LineSearches/Dampers/Convergence** | SMP/FDP/PBP/FSP wrappers, split definitions, custom convergence | **Rewrite** over PETSc FFI |
| **Kokkos-MOOSE** (37 k) | Separate GPU object hierarchy: static polymorphism, no virtuals, restricted mesh data, `registerKokkosResidualObject` | **Informs design**; replaced by unified backend generics (§3.5) |
| **MFEM integration** (30 k) | Alternative FE stack with its own problem composer, kernels, solvers | **Defer/FFI (Tier 3)** |
| **NEML2 / libTorch** | Differentiable material models on CPU/GPU | **FFI first**; native Rust ML materials (Tier 2) |
| **Modules** | Physics libraries (table in §1.1) | Tiered (§10.1) |
| **Python tooling** | TestHarness, MooseDocs, pyhit, moosecontrol, mms, Peacock | **Reuse where possible**; re-implement TestHarness runner in Rust (§10.3); Peacock out of scope |

### 1.4 Observations that drive the strategy
1. **MOOSE's contract is the input file + object semantics, not the C++ API.** Downstream MOOSE apps (e.g. fuel-performance, microstructure, reactor-physics apps, not in this repo) link against the C++ API; moose-rs does **not** try to host them (non-goal), but preserves the `.i` language so users' inputs run unchanged where objects are ported.
2. **The test corpus is an extraordinary asset**: 10,212 inputs with gold files, tolerances, expected-error regexes and Jacobian testers. It converts the port into a *measurable coverage problem* (§10.2).
3. **MOOSE already runs three back-ends and a restricted GPU object model** — evidence that a backend abstraction and static-dispatch kernels are feasible, and a precise map of what a GPU object may and may not do.
4. **Physics breadth lives in modules** (solid mechanics, Navier–Stokes, phase field, porous flow, thermal-hydraulics = 358 k of ~600 k module LOC). Porting order must follow value and dependency, not alphabetical coverage.
5. **libMesh is the real dependency wall (438 k LOC)** — mesh, FE families, DofMap, AMR, partitioning, Exodus. A Rust port that ignores this either stalls or silently rebuilds libMesh. §5.2 defines a staged answer.
6. **MOOSE's electromagnetics module is small (≈ 2.6 k LOC)** and its acoustics support is essentially absent — this is exactly the gap openCFS fills (§2.3) instead of growing new in-house solvers.

---

## 2. Anchor + two lanes: the integration architecture

### 2.1 Roles and boundaries

| | **moose-rs (anchor)** | **Lane F — FEniCSx** | **Lane C — openCFS** |
|---|---|---|---|
| Role | Primary multiphysics platform; owner of inputs, meshes, objects, solvers, outputs, workflows, tests, agents | Custom-solver *authoring* and *verification* lane | Specialised complementary solver |
| Implementation language | Rust (+ FFI to PETSc/libMesh) | Python (UFL, FFCx) + C kernels (generated) + C++ (Basix/DOLFINx, oracle only) | C++ (external, MIT) |
| What runs in production | Everything | **Generated kernels only** (loaded via the `ufcx` C ABI) | Separate openCFS process/library invoked by a `OpenCFSApp` MultiApp type |
| Mesh/field ownership | moose-rs | None — kernels receive geometry/coefficients from moose-rs assembly | Own mesh during its solve; exchange through Transfers |
| Input language | HIT | UFL source *wrapped* in a HIT `[UFLKernels]` block that references a form module | openCFS XML *generated or wrapped* by a HIT block `[OpenCFS]` |
| Test oracle role | MOOSE C++ | DOLFINx as independent oracle | openCFS Testsuite as reference |
| Exit/promotion | — | A6 promotion when ≥ 3 workflows use a form | Physics promoted only if demanded by ≥ 3 workflows *and* implementable natively |

### 2.2 Lane F — FEniCSx (custom solver development)

**Why FEniCSx.** UFL is a mature, symbolic DSL for weak forms with automatic differentiation of forms; FFCx compiles forms to portable C (`ufcx` ABI, `tabulate_tensor` kernels); Basix provides a broad element catalogue (Lagrange, Nédélec, Raviart–Thomas, DG, …). Researchers prototype in UFL far faster than they can write object-oriented C++/Rust kernels — and MOOSE's object library is large precisely because every new weak form needs a new class.

**Design (`mrs-forms`):**
1. *Authoring:* a researcher writes `forms/my_model.py` (UFL). A `moose-rs form build` command runs FFCx in a **managed sidecar environment at authoring/CI time only** (never at simulation time) and produces `libmy_model.so` + `my_model.form.json` (form signature, coefficient/constant names, argument spaces, element types, integral types, `ufcx` version, content hash).
2. *Consumption:* the input file declares

   ```
   [UFLKernels]
     [hyperelastic]
       form_library = 'my_model'      # resolves to the signed, hashed library
       variables = 'disp_x disp_y disp_z'
       coefficients = 'E nu'          # mapped to materials/functors/postprocessors
     []
   []
   ```
   moose-rs creates a `FormKernel` object implementing the same trait as native kernels; element data (coordinates, DOF-local coefficient values, constants, orientation info) is marshalled into the `ufcx` kernel signature; element tensors are scattered into the residual/Jacobian with the usual tags. Residual and Jacobian both come from FFCx (UFL differentiates forms), so no AD is needed for such objects.
3. *Element compatibility:* Phase F1 supports forms whose function spaces map to moose-rs native element families (Lagrange P1/P2 on tri/quad/tet/hex; vector Lagrange). Phase F2 adds a Rust `mrs-basis` crate verified against Basix tabulations for N1curl/RT/DG so FE-space types outside libMesh's catalogue can be used on the native-mesh path (M2+).
4. *GPU:* FFCx emits plain C99. Experimental: compile device-clean kernels with NVRTC/HIPRTC behind a lint that rejects unsupported constructs *(verify feasibility in F3)*; otherwise form kernels run on CPU while the rest of the problem runs on GPU (hybrid), or the form is re-implemented natively when promoted (A6).
5. *Verification (Lane F as oracle):* for a declared list of weak forms (Poisson, linear and hyper-elasticity, Stokes, Cahn–Hilliard, Helmholtz, convection–diffusion) the same variational problem is solved with moose-rs-native objects, the UFL-form path, and DOLFINx on **identical meshes and partitions where possible**; results must agree within the tolerances of §10.6. This also validates moose-rs's assembly, quadrature and boundary-condition handling independently of MOOSE C++.
6. *Licence:* FEniCSx components are LGPL-3.0-or-later; generated kernels are loaded as separate shared objects through a stable C ABI; **legal review required** for distribution of generated code and for combining with LGPL-2.1-only moose-rs *(verify)*.

**Lane F limits (size cap):** one crate (`mrs-forms`) + one sidecar environment + a form-test suite; no DOLFINx runtime in production; no re-hosting of DOLFINx features (mesh I/O, partitioning, solvers).

### 2.3 Lane C — openCFS (specialised complementary solver)

**What openCFS is.** An object-oriented C++ FE framework (formerly CFS++, open-sourced 2020, MIT) with ~25 years of development at the Erlangen/Vienna/Graz lineage. Distinctive capabilities relevant here: **acoustics and aeroacoustics** (wave equation variants, perfectly matched layers, infinite mapping layers, source filters/conservative interpolation for CFD→acoustics), **non-conforming interfaces** (Nitsche/mortar, rotating domains for fan noise), **higher-order and edge-based (Nédélec) elements**, **magnetics, electrostatics, piezoelectricity, vibro-acoustics, magneto-mechanics**, and **static, transient, harmonic, multi-harmonic and eigenfrequency analyses**. Its XML-driven input, HDF5 output and public `Testsuite` repository provide integration and validation anchors.

**Routing rule (what goes to Lane C).** A problem is routed to openCFS iff it needs one or more of: (a) frequency-domain (harmonic/multi-harmonic) acoustics with PML/open-domain boundaries; (b) aeroacoustic source propagation from CFD fields; (c) frequency-domain or edge-element magnetics/EM beyond MOOSE's native `electromagnetics` module; (d) piezoelectric/vibro-acoustic harmonic response; (e) rotating-interface non-conforming coupling. Everything else stays in moose-rs.

**Coupling design (`mrs-ext-opencfs`):**

| Stage | Mechanism | Notes |
|---|---|---|
| **C1 file-staged** | moose-rs `OpenCFSApp` (a MultiApp subtype) writes mesh/fields (Exodus/HDF5 → openCFS `meshInput`), generates the openCFS XML from the HIT block, spawns the solver, reads HDF5 results back as Transfers | Works with unmodified openCFS; first deliverable |
| **C2 process-coupled** | Same, with a persistent openCFS process and an MPI inter-communicator or socket protocol for per-step exchange | For sequential coupling (e.g. CFD → acoustics, thermo-mechanics → vibro-acoustics) |
| **C3 library-coupled** | Thin, versioned C ABI (`libcfs-c`) maintained as a small upstream-friendly shim; in-memory field exchange | Only if C2 overhead is a bottleneck |

Field exchange uses moose-rs Transfers with **conservative** and consistent interpolation (mesh-to-mesh), unit/axis conventions checked by typed metadata. openCFS is never ported; its **Testsuite** becomes the reference corpus for Lane C (§12).

**Lane C limits (size cap):** one crate + a documented XML generator for the supported analysis types + a coupling test suite; no re-implementation of openCFS physics in moose-rs unless promoted by A6.

### 2.4 Governance table

| Control | Anchor | Lane F | Lane C |
|---|---|---|---|
| Owner / budget share | Core team, ≥ 80 % | 1 maintainer, ≤ 10 % | 1 maintainer, ≤ 10 % |
| Release gating | All gates G0–G7 | Form-build reproducibility + 5 reference forms | 3 reference coupled problems |
| New-feature default | Native in moose-rs | Only if "weak form not worth a native object" | Only for routed domains |
| Sunset trigger | n/a | Form used ≥ 3 times → promote native | Native capability demanded ≥ 3 times → evaluate port |
| Data model | moose-rs mesh/fields | none | transient copies with provenance |
| Agent routing | `route_physics` tool decides (§8.2); decision is logged | | |

---

## 3. Design goals and where Rust improves on MOOSE

### 3.1 Goals and measurable targets

| Goal | Requirement | Mechanism |
|---|---|---|
| **Higher performance** | ≥ 0.95× MOOSE end-to-end on CPU at G2; ≥ 1.0× on assembly-dominated problems at Tier-1 release; assembly throughput (DOF/s/core) ≥ 1.2× via static dispatch + fused loops + allocation-free hot paths; MultiApp spawn/transfer overhead ≤ 0.5× MOOSE | Generics instead of per-qp virtual calls; arena/SoA shape caches; typed property handles; threaded loops with disjoint borrows |
| **CPU- and GPU-ready** | One physics-object source runs on CPU (rayon+SIMD) and GPU (CUDA/HIP) for the GPU-capable object set; ≥ 0.9× Kokkos-MOOSE on shared benchmarks (G4) | Unified `Backend` generics (§3.5) replacing the duplicated Kokkos object tree |
| **Scalable** | Weak-scaling efficiency of assembly ≥ 90 % to 4,096 ranks (solver scaling is PETSc's); MultiApp ensembles of 10⁵ sub-solves | Typed MPI, explicit ghost plans, PETSc GPU/CPU vectors, MultiApp pooling |
| **Secure** | No memory-safety CVE class in safe crates; every file/expression parser fuzzed; signed plugins only; capability-sandboxed agent mode; reproducible, SBOM'd builds | `#![forbid(unsafe_code)]` outside 5 audited crates; fuzzing; `cargo-vet/deny` |
| **Agentic-ready** | All objects introspectable with typed parameter schemas; semantic input validation before run; structured diagnostics; steerable runs; physics routing across anchor/lanes | `mrs-agent` (MCP/gRPC/Python), LSP, `route_physics` |
| **Scientific foundation-model ready** | Data engine and verifier for PDE foundation models; ML constitutive models inside the nonlinear solve; neural initial guesses and surrogates with residual-verified fallback; differentiable solves | `mrs-data`, `mrs-ml`, `mrs-adjoint` (§7) |

*Expectation setting:* for large problems, wall time is usually dominated by PETSc/hypre linear solves, where Rust yields parity. moose-rs wins on assembly, MultiApp overhead, correctness tooling, GPU unification, and the agent/ML surface.

### 3.2 Object model, parameters and registry (core, high value)
* `InputParameters` becomes a **derive-macro-generated typed struct** per object (`#[derive(MooseParams)]`) with doc strings, defaults, ranges, enums, deprecations and *cross-parameter constraints* declared once and enforced at parse time. The same declaration generates the JSON schema, LSP completions, and documentation tables (replacing runtime string-keyed lookups).
* Registration through `inventory`/`linkme`-style static registries; `Factory::create` becomes a lookup of `fn(&ParsedBlock) -> Result<Box<dyn Object>>`. Dynamic dispatch exists **only at the object boundary**; the per-quadrature-point/per-element inner loops are monomorphised (§3.5).
* Errors carry input file/line/column and the full object path (`[Kernels/diff] type = Diffusion`), preserved as structured diagnostics for agents.

### 3.3 Automatic differentiation
MOOSE's AD (MetaPhysicL `DualNumber` with sparse derivative storage bounded by `MOOSE_AD_MAX_DOFS_PER_ELEM`) is central to MOOSE's productivity and to the module code base. moose-rs: `Dual<R, D>` with `D` ∈ {fixed const-generic `N` for known element/variable layouts, arena-backed sparse for coupled multiphysics}; SIMD-friendly lane layout for batched quadrature points; Jacobian validation via the same finite-difference tester used by `PetscJacobianTester`. Reverse-mode (tape/Enzyme-style) is reserved for adjoint/optimisation (§7.4). Derivative-storage overflow becomes a *typed, early* error at setup, not a runtime assertion deep in assembly.

### 3.4 Dependency graph, threading, and safety
* MOOSE resolves ordering of materials, aux kernels, user objects and postprocessors through `TheWarehouse` attributes and a dependency resolver at runtime, with several failure modes surfaced only at first evaluation ("material property X not found", threading assumptions in `ThreadedGeneralUserObject`). moose-rs builds a **typed resource DAG at setup**: nodes declare *provides/requires* of variables, material properties, functors, UO/PP values, and thread-safety class (`Pure`, `ThreadLocalState`, `Serial`). Validation fails before the first residual evaluation with a complete, structured report.
* Element/face loops use `rayon` with per-thread workspaces (`ThreadLocal<Workspace>`) and disjoint output slices/atomic-free colouring; non-`Sync` objects are rejected at compile time, not discovered by TSAN.
* Stateful material properties (old/older) become explicit double-buffered stores with generation counters, preventing stale-state bugs across adaptivity/restart.

### 3.5 One object source for CPU and GPU (largest maintenance win)
MOOSE has duplicated its object hierarchy for GPU (`Moose::Kokkos::Kernel`, `registerKokkosResidualObject`, `KokkosDiffusion` vs `Diffusion`, GPU-restricted mesh data, vector variables limited). The Kokkos docs describe exactly the constraints: hook methods become **inlined non-virtual functions taking `(i, j, qp, datum)`**, no dynamic polymorphism, static CRTP dispatch.

moose-rs adopts that discipline *as the default* for the pure-numerics objects:

```rust
pub trait Kernel: Send + Sync + 'static {
    type Params: MooseParams;
    fn residual<D: Datum>(&self, i: usize, qp: usize, d: &D) -> Real;
    fn jacobian<D: Datum>(&self, i: usize, j: usize, qp: usize, d: &D) -> Real { /* default: via AD or FD */ }
}
// One `impl Kernel for Diffusion` is instantiated for CpuBackend (rayon+SIMD), CudaBackend, HipBackend.
```
* **GPU code generation.** Kernels are *per-(element, qp, dof)* arithmetic over gathered data. Path v1 uses a **kernel IR + emitters** (CUDA C/NVRTC, HIP C/HIPRTC; CPU via native Rust): the `Datum` abstraction lets a tracer record the kernel as SSA (loops over `i, j, qp` stay in the *launcher*, so the traced body is straight-line). Kernels with data-dependent control flow use a small structured IR or an optional native Rust GPU compiler (CubeCL/cuda-oxide), adopted per kernel only if it matches emitted-source performance.
* **Gather/scatter:** a GPU-resident `AssemblyData` (shape-function tables, element connectivity, DOF maps, material-property storage) mirrors Kokkos-MOOSE's `Assembly/Datum` design; the CPU path uses the same logical layout.
* **Linear algebra:** PETSc with GPU Vec/Mat (CUDA/HIP/Kokkos types) is the default; assembly writes directly to device COO/CSR buffers.
* **Fallback ladder** (when an emitted kernel is > 5 % slower than Kokkos-MOOSE): tune access templates → hand-written Rust/CubeCL kernel → call a Kokkos kernel from a vendor shim (expires).
* Objects that cannot be GPU-safe (virtual material hierarchies, user-object callbacks, adaptivity bookkeeping) are tagged `CpuOnly`; the planner places them on host and inserts transfers — **hybrid execution is first-class**, not an error.

### 3.6 Input, schema, language server and agents
Port HIT parsing with a Rust parser generated from the same grammar; keep WASP-compatible behaviour for LSP features through a Rust language server (`tower-lsp`) fed by the registry (completion, hover, diagnostics, go-to-definition for variable/material references). The JSON syntax dump (`--json`) is regenerated from Rust types so that Peacock-like GUIs, docs and agents consume one schema.

### 3.7 Mesh and file I/O safety
Exodus/NetCDF/HDF5 readers and writers remain C libraries (§5) but behind a safe wrapper with size limits and validation; checkpoint format is versioned and checksummed; XDMF/HDF5 and Zarr writers are added for ML pipelines; all parsers (HIT, mesh, checkpoint, `ParsedFunction` expressions) are fuzzed.

### 3.8 Build and distribution
MOOSE's build chain (Make, autotools for libMesh, PETSc from a submodule or Conda, per-module `modules.mk`) is replaced by a Cargo workspace with **one crate per module** (feature-gated like `modules.mk`), `petsc-sys` discovering PETSc via pkg-config/Conda/Spack/Apptainer, vendored crates with checksums, SBOM and signed artefacts. Incremental builds replace MOOSE's full-framework recompiles.

### 3.9 Where Rust will *not* help (parity expected)
PETSc/hypre/MUMPS solves, libMesh adaptivity (while libMesh remains), mesh partitioning quality, and I/O bandwidth.

---

## 4. Target architecture

### 4.1 Workspace layout

```
moose-rs/
├─ crates/
│  ├─ mrs-core         Real, AD Dual, RankTwo/RankFour/Symmetric tensors, units/typed quantities, errors w/ source spans
│  ├─ mrs-hit          HIT parser + writer + schema validation
│  ├─ mrs-params       MooseParams derive macro, constraints, deprecations, docs
│  ├─ mrs-registry     object/action registry (inventory), Factory, Syntax, Capabilities
│  ├─ mrs-actions      ActionWarehouse equivalent (typed task graph), Physics/Components builders
│  ├─ mrs-mesh         MeshBackend trait; backends: `libmesh-ffi` (M1), `native` (M2+); MeshGenerators (mesh-IR, pure functions)
│  ├─ mrs-fe           basis/quadrature (Basix-compatible tabulation tests), reference elements
│  ├─ mrs-dof          DofMap/numbering abstractions (libMesh-backed → native)
│  ├─ mrs-linalg       safe PETSc wrappers (Vec/Mat/KSP/SNES/PC/TS-free), native CSR/COO device buffers
│  ├─ mrs-backend      Backend trait: cpu (rayon+SIMD), cuda, hip; AssemblyData, Datum
│  ├─ mrs-codegen      kernel tracer → SSA → emitters (CUDA C/NVRTC, HIP C/HIPRTC, Rust)
│  ├─ mrs-assembly     element/face/neighbour loops, tagging, scaling, threaded loops
│  ├─ mrs-systems      Nonlinear, Auxiliary, Linear, Eigen; solution vectors/tags
│  ├─ mrs-objects      Kernels, DG, Interface, BCs, ICs, Nodal, Scalar, Constraints, Dampers
│  ├─ mrs-materials    Materials, FunctorMaterials, Functors, property store (stateful)
│  ├─ mrs-fv           FV + LinearFV + limiters/gradients/interpolation
│  ├─ mrs-userobjects  UserObjects, Postprocessors, VectorPostprocessors, Reporters, Functions, Positions
│  ├─ mrs-exec         Steady, Transient, Eigen, fixed-point/Picard; time integrators/steppers/predictors
│  ├─ mrs-adapt        Indicators/Markers; AMR via MeshBackend
│  ├─ mrs-multiapp     MultiApp (Full/Transient/Centroid/QP), Transfers (mesh-to-mesh, PP, UO, …)
│  ├─ mrs-io           Exodus, Nemesis, CSV, JSON, XDMF/HDF5, VTK, checkpoint/recover, Zarr
│  ├─ mrs-forms        Lane F: ufcx loader, FormKernel, form-build CLI, DOLFINx/Basix oracle harness
│  ├─ mrs-ext-opencfs  Lane C: OpenCFSApp, XML generator, result mapper, coupling protocols C1–C3
│  ├─ mrs-ml           ML materials (NEML2-class), neural surrogates/initial guesses, model bundles
│  ├─ mrs-adjoint      reverse-mode/adjoint sensitivities, TAO bridge
│  ├─ mrs-data         dataset writers, samplers, UQ drivers, provenance manifests
│  ├─ mrs-agent        schema server, MCP/gRPC, LSP, policy engine, run registry
│  ├─ mrs-test         TestHarness-compatible runner (parses `tests` specs), Exodiff/CSVDiff/JSONDiff/Jacobian testers
│  ├─ mrs-ffi          C ABI, libMesh shim, MFEM/Kokkos/Torch adapters, PLUGIN API (signed)
│  ├─ mrs-py           PyO3 bindings
│  ├─ mrs-mod-heat-transfer, mrs-mod-solid-mechanics, mrs-mod-navier-stokes, mrs-mod-phase-field,
│  │  mrs-mod-porous-flow, mrs-mod-contact, mrs-mod-thermal-hydraulics, mrs-mod-fluid-properties, …
│  └─ mrs-cli          `moose-rs -i input.i` (MOOSE-compatible flags), `form`, `serve-agent`, `test`
├─ tests/            { upstream-specs (read-only mirror), golden, unit, fuzz, bench }
├─ xtask/            oracle builds, coverage map, A/B reports
└─ third_party/      moose, libmesh (pinned oracle submodules); fenicsx, opencfs (pinned, lanes/oracle)
```

### 4.2 Core abstractions (sketch)

```rust
#[derive(MooseParams)]
#[moose(name = "Diffusion", syntax = "Kernels", doc = "…")]
pub struct DiffusionParams { #[param(doc="…")] variable: VarName, #[param(default = "1.0")] coef: Option<FunctorRef> }

pub trait Object { fn dependencies(&self) -> Deps; fn thread_safety(&self) -> ThreadClass; }
pub trait Material { fn declare(&self, b: &mut PropDecl); fn compute<D: Datum>(&self, qp: usize, d: &mut D); }

pub trait Problem {                       // FEProblemBase equivalent
    fn residual(&mut self, x: &Vec, r: &mut Vec) -> Result<()>;
    fn jacobian(&mut self, x: &Vec, j: &mut Mat) -> Result<()>;
}
pub trait Executioner { fn run(&mut self, p: &mut dyn Problem, ctx: &mut RunCtx) -> Result<Outcome>; }
pub trait MeshBackend { type Elem; fn elems(&self, blk: SubdomainId) -> impl Iterator<Item = Self::Elem>; fn refine(&mut self, marks: &Marks) -> Result<()>; /* … */ }
```

### 4.3 Compatibility contract
`moose-rs -i file.i` accepts MOOSE command-line flags used in the corpus (`--check-input`, `--show-input`, `--json`, `--recover`, `-o` options, `Outputs` conventions such as `<base>_out.e`, `<base>_out.csv`, `--distributed-mesh`). Unsupported objects produce a **structured "not yet ported" error** that names the object, its module, tier and tracking issue — never silent behaviour change.

---

## 5. Components that stay in C/C++ (or foreign code)

### 5.1 Table

| Component | Why it stays | Boundary / mitigation | Revisit when |
|---|---|---|---|
| **PETSc** (SNES, KSP, PC, Vec/Mat, TAO) and solver packages (**hypre, MUMPS, SuperLU_DIST, SLEPc, Trilinos-optional**) | Decades of tuning, GPU back-ends, ecosystem; MOOSE's solver behaviour *is* PETSc behaviour; re-implementing would forfeit numerical parity | `mrs-linalg` safe wrappers over `petsc-sys`; option-database compatibility (`petsc_options_iname/value`) | Never for production; native CG/GMRES only for tests/small cases |
| **MPI** and GPU-aware MPI | Site-tuned | typed wrapper | Never |
| **libMesh + TIMPI** | 438 k LOC: mesh, FE families, DofMap, AMR, error estimators, partitioners, Exodus/Nemesis I/O; shared with MOOSE semantics | **Staged plan §5.2 (M1 FFI → M2 native fast path → M3 selective retirement)** | Per §5.2 gates |
| **NetCDF / Exodus II / HDF5** | Reference I/O libraries and formats | Safe wrappers, fuzzing | Never |
| **METIS/ParMETIS/PT-Scotch**, **TetGen/Triangle/NetGen/poly2tri/Qhull** | Established algorithms, restrictive-license variants | FFI or subprocess; mesh-generation contrib kept optional | If native meshing is demanded |
| **Kokkos runtime, MFEM** | Alternative backends maintained upstream | Optional FFI adapters (Tier 3); **not required for GPU path** | If MFEM backend demand emerges |
| **libTorch / NEML2** | ML material models and many ML artefacts ship for them | `MlBackend::{Torch, Onnx, Native}` | Native backends match top models |
| **Thermochimica, fluid-property libraries (helium, sodium, potassium, nitrogen, air, CO₂, saline), CoolProp-class data** | Domain libraries with their own validation; Fortran/C++ | FFI; port later where self-contained | Per library |
| **FParser / MetaPhysicL / hit / WASP / Conduit** | Replace: Rust expression evaluator, native dual numbers, Rust HIT, LSP; Conduit only if a user needs Blueprint | Rewritten (not "stay"), listed for completeness | n/a |
| **FEniCSx stack (UFL, FFCx, Basix, DOLFINx)** | External by design (Lane F) | Sidecar + `ufcx` C ABI | Per A6 |
| **openCFS** | External by design (Lane C) | MultiApp coupling | Per A6 |
| **Downstream MOOSE applications** (C++) | Link C++ MOOSE API | Not hosted (non-goal); inputs portable where objects exist | Never |
| **Unmodified MOOSE C++** | Ground-truth oracle | Pinned submodule; built in CI; never shipped | Permanent (test-only) |

### 5.2 The libMesh decision (feasibility-critical)
Rebuilding libMesh in Rust up-front would exceed the entire rest of the port. The plan is staged and gated:

| Stage | Content | Gate to proceed |
|---|---|---|
| **M1 — libMesh behind a trait** | `MeshBackend`, `FeBackend`, `DofBackend` traits implemented by a thin `extern "C"`/`cxx` shim over libMesh (mesh read/partition, element iteration, FE tabulation, DofMap, AMR, Exodus I/O). Assembly, objects, systems and solvers are Rust. | G1 (walking skeleton) |
| **M2 — native fast path** | Rust-native mesh + reference-element + quadrature + DofMap for a **closed element/feature set**: Lagrange P1/P2 on tri/quad/tet/hex (+ vector/array variables), subdomain/sideset topology, uniform + static partitioning, Exodus read via C lib. Enables GPU-resident assembly and removes FFI overhead from hot loops. Verified element-by-element against libMesh and Basix tabulations. | G4 (GPU) needs it for device-resident connectivity |
| **M3 — selective retirement** | Native h-adaptivity with hanging-node constraints, native partitioner interface, more families (Hermite, Monomial, Nédélec, RT, DG) — each only when it unlocks required tests. libMesh remains the **legacy backend** for anything unported, selectable per problem. | G5 |

Rule: *no feature moves off libMesh until a differential test (mesh, DOF counts, shape values, quadrature, constrained DOFs, error indicators) shows equivalence on the corpus.*

---

## 6. Numerical and behavioural contracts to preserve

1. **Residual and Jacobian equivalence** at the first Newton iterate: for every ported object, element-local and assembled residuals/Jacobians match MOOSE to rel. 1e-12 (f64) on identical meshes/partitions; Jacobian passes the finite-difference check used by `PetscJacobianTester`.
2. **Solver semantics:** default `solve_type` (PJFNK), preconditioner defaults (SMP/`-pc_type hypre -pc_hypre_type boomeramg` where specified), line search, damping, scaling (manual/automatic), nonlinear/linear tolerance and convergence-reason reporting; PETSc option strings pass through unchanged.
3. **Newton history parity:** nonlinear iteration counts equal (±1 for iterative-linear-solver-dependent cases) and residual norms agree to the class in §10.6 for the first *k* iterations.
4. **Quadrature/element policy:** `order`, `family`, automatic quadrature-order selection, QGauss/QTrap/QSimpson choices, axisymmetric/spherical coordinate transforms (`coord_type`), displaced-mesh behaviour.
5. **Time integration:** implicit/explicit Euler, BDF2, Crank–Nicolson, explicit/implicit RK variants, time-stepper behaviours (constant, function, iteration-adaptive, dt-limited by `dtmax/dtmin`), `end_time` and `num_steps` semantics, sync times, restart-time handling.
6. **Material property semantics:** declaration/request rules, stateful properties, block/boundary restrictions, ordering rules; errors reproduced where tests assert them.
7. **Error messages:** the 2,857 `RunException` tests assert `expect_err` regexes; for ported objects moose-rs must produce messages matching those regexes (class-level compatibility, not byte-for-byte output for all text).
8. **Outputs:** Exodus/CSV/JSON/console output naming and content (variables, nodal vs elemental, execution flags), `[Outputs]` options; Exodus compatibility for the *consumers* (ParaView, exodiff) — **not** binary identity.
9. **Determinism:** single-rank runs bitwise reproducible; multi-rank reproducibility only up to solver tolerance and DOF ordering; `--deterministic` flag fixes reduction trees and partitions where possible.
10. **Parallel invariance:** results independent of rank count and partitioner within solver tolerance (tested at 1/2/4/8/16 ranks).

---

## 7. Scientific foundation models and ML integration

*(The molecular/fluid specs target domain foundation models; for a general multiphysics FEM framework the relevant models are PDE/operator foundation models, learned constitutive laws, and surrogates.)*

### 7.1 Roles

| Role | What moose-rs provides | Crate |
|---|---|---|
| **R1 Data engine** | Parameter-swept ensembles through MultiApp + samplers, writing sharded Zarr/HDF5 with PDE-FM-compatible metadata (fields, grid/mesh, units, BC types, time step, parameters), manifests with seeds/hashes/versions; deterministic mode for exact regeneration | `mrs-data` |
| **R2 Verifier / ground truth** | `compare_to_reference(prediction, case)` rolls out the same problem and returns field errors, conservation drift, energy balance, residual norms of the *prediction plugged into the discrete equations* — a model-agnostic physics check | `mrs-data`, `mrs-userobjects` |
| **R3 ML constitutive models** | Differentiable material models (NEML2-class: crystal plasticity, viscoplasticity, hyperelastic networks) as `Material` objects with consistent tangents; backends Torch/ONNX/native | `mrs-ml` |
| **R4 Neural accelerators** | (a) neural **initial guesses** for Newton and time steps (accepted only if the initial residual norm improves; otherwise silently replaced by the standard guess); (b) learned preconditioner/coarse-space hooks (research); (c) surrogate sub-apps in MultiApp ensembles with uncertainty gating | `mrs-ml` |
| **R5 Differentiable solves** | Adjoint sensitivities via implicit differentiation of the converged nonlinear solve (transposed Jacobian from AD) for inverse problems, calibration, optimal design; TAO bridge for optimisers | `mrs-adjoint` |
| **R6 UQ/ROM** | Samplers, polynomial chaos/GP/POD surrogates, trainers (port of `stochastic_tools` essentials) | `mrs-data`, `mrs-ml` |

### 7.2 Model interface
```rust
trait FieldModel: Send {                       // surrogate / FM client / constitutive net
    fn spec(&self) -> ModelSpec;               // inputs/outputs, units, mesh requirements, receptive field, precision, licence, hash
    fn infer(&mut self, input: &FieldBatch, out: &mut FieldBatch, ctx: &InferCtx) -> Result<Uncertainty>;
}
// backends: onnx (ORT/TensorRT), torch (FFI), native (candle/burn + mrs-codegen kernels), remote (gRPC)
```
Models are **signed bundles** (weights, `spec.json`, licence, provenance, hash); hashes are written into run provenance and checkpoints. Out-of-distribution detectors and mandatory residual checks guard every neural action; a failed check falls back to the classical path with a logged event.

### 7.3 Why this is safe for FEM
Newton/linear solvers *verify* any initial guess by residual evaluation, and constitutive networks are exercised through the same Jacobian tests as hand-written materials. Neural outputs never bypass the discrete equations.

### 7.4 Adjoint and optimisation
Reverse-mode through assembly is avoided; the adjoint solve uses the assembled Jacobian transpose plus ∂R/∂p from AD (matching MOOSE's `optimization` module design). Gradient correctness is verified against finite differences and against MOOSE's optimisation module on shared cases (M4 in §12).

---

## 8. Agentic readiness

### 8.1 Principles
MOOSE is already unusually agent-friendly (self-describing registry, JSON syntax, language server, `MooseControl`, and an in-repo `AGENTS.md` that prescribes surgical, minimal, assumption-surfacing changes). moose-rs keeps those and adds **typed semantic validation, structured diagnostics, routing, budgets and provenance**.

### 8.2 Tool surface (MCP + gRPC + Python)

| Tool | Behaviour |
|---|---|
| `describe_object(type)` / `list_objects(syntax, module)` | Parameter schemas with docs, ranges, defaults, dependencies, GPU/threading class |
| `validate_input(file)` | HIT syntax + **semantic** checks (variable/material/functor existence, block/boundary restrictions, DOF count & memory estimate, solver/preconditioner sanity, unsupported-object report) |
| `suggest_setup(physics, geometry, goal)` | Proposes objects/BCs/solver options citing tutorials and tests |
| `route_physics(spec)` | **Single-anchor router**: returns `{moose-rs-native | lane-F (UFL form) | lane-C (openCFS)}` with rationale, per §2.2–2.3 rules; refuses routing to a lane when the anchor can do it |
| `compile_form(ufl_module)` | Lane F: builds, hashes and registers a form library; returns the HIT block to use |
| `run` / `status` / `stream` | Runs with budgets; streams postprocessors, residual history, dt, DOFs/s as structured events |
| `steer(control, value)` | Uses `Controls`/`ChainControls`/MooseControl-style hooks at safe points |
| `checkpoint` / `fork` / `recover` | Content-addressed, resumable |
| `diagnose(run)` | Parses SNES/KSP history; recommends scaling, preconditioner, damping, `nl_abs_tol`, step control; can run a Jacobian check |
| `convergence_study(case)` | Automated MMS/mesh-refinement study with observed order |
| `compare(a, b)` | Exodiff/CSVDiff-style comparison with tolerances |
| `export_dataset`, `register_model`, `gradient` | §7 |

### 8.3 Guard-rails
Capability-based file access (`cap-std`) — covering `file =`, `MultiApp input_files/cli_args`, `ExternalFile`, mesh and restart paths; budgets (GPU-h, wall, disk, ranks); allow-listed model bundles and plugins (signed); `ParsedFunction`/`ParsedMaterial` expressions evaluated by a sandboxed Rust interpreter (no code execution); prompt-injection hygiene for text in meshes/inputs (treated as data); full audit log; per-run determinism class declared in provenance.

---

## 9. Security and reliability engineering

* **Memory safety:** `#![forbid(unsafe_code)]` everywhere except `mrs-ffi`, `mrs-linalg` (PETSc), `mrs-backend`/`mrs-codegen` (device), `mrs-io` (C I/O libs), and one audited `mrs-mesh/libmesh-shim`; every `unsafe` has a `// SAFETY:` justification; Miri on pure-Rust crates, sanitizers on FFI crates.
* **Untrusted inputs:** fuzz targets for HIT, Exodus/Nemesis/NetCDF (through the safe wrapper), checkpoint/restart, XDMF/HDF5, Zarr, the expression evaluator, and lane artefacts (`ufcx` descriptors, openCFS XML generator inputs); limits on element counts, nesting, expression size, and decompression ratios.
* **Plugins and lanes:** dynamic plugins only as signed bundles (or WASM); form libraries are content-hashed, signed, and loaded with symbol-table validation; the openCFS process runs under a restricted profile (seccomp/landlock) with a scratch directory.
* **Supply chain:** vendored crates with checksums, `cargo vet/deny`, SBOM, reproducible builds, signed releases; PETSc/libMesh/Basix/FFCx versions pinned with hashes.
* **Licences:** moose-rs is derivative of LGPL-2.1 MOOSE/libMesh — keep LGPL-2.1 (or compatible) and preserve headers; `PORTING.toml` tracks upstream commit per ported item; lane components (LGPL-3.0+ FEniCSx, MIT openCFS) are separate works linked only through ABIs/processes — **legal review before first release** *(verify)*.
* **Numerical safety net:** NaN/Inf sentinels at residual evaluation, divergence detectors, automatic checkpoint-and-halt, material-property range checks, mass/energy balance postprocessors enabled by default in `--paranoid`.
* **Error model:** typed errors, no `exit()`/`abort()` in libraries, MPI abort centralised with state dump.

---

## 10. Porting strategy (Claude Fable + Claude Opus)

### 10.0 Why this is feasible, and the rules that keep it so

MOOSE is large (≈ 1.2 M LOC with libMesh) but unusually **port-friendly** in four ways: (1) its behaviour is specified by *inputs + a registry of self-describing objects*, so the port can be sliced object by object; (2) it ships a **10 k-input, 3 k-spec test corpus** with gold files and tolerances; (3) most physics objects are small, local, numerically pure (`computeQpResidual`-style), and AD makes Jacobians mechanical; (4) it already demonstrates the two hard architectural moves we need — a restricted GPU object model (Kokkos) and an alternative FE back-end (MFEM).

| # | Rule | Consequence |
|---|---|---|
| R1 | **Port behaviour, not syntax.** The unit of work is an *object type exercised by tests*, not a C++ file. | Backlog is derived from the test corpus (§10.2). |
| R2 | **Walking skeleton first.** A thin vertical slice (HIT → actions → problem → PETSc solve → Exodus/CSV → test verdict) works at G1, then widens by tiers. | Early integration, early performance data. |
| R3 | **Oracle before code.** Coverage map, test runner, residual/Jacobian and Newton-history oracles exist before the first object is ported (§10.2–10.3). | AI-authored code is accepted only on evidence. |
| R4 | **Don't rebuild libMesh first.** FFI behind traits (M1), native fast path (M2), selective retirement (M3) (§5.2). | Removes the single largest schedule risk. |
| R5 | **Greedy unlock ordering.** Port the object set that unlocks the most remaining tests per unit effort. | Pass-rate rises smoothly; no "big bang". |
| R6 | **Anchor first, lanes later.** Lanes F and C start after G3 so the anchor is stable (A1–A6). | Prevents three-platform sprawl. |
| R7 | **Hard gates with pre-agreed pivots** (§11). | Failure of a risky bet is detected early and has a planned alternative. |
| R8 | **Follow MOOSE's own contribution rules** (`AGENTS.md`): state assumptions, surgical changes, match style, minimal code. | Reviewable diffs, consistent style, fewer AI-induced regressions. |

### 10.1 Scope tiers

| Tier | Contents | Rationale |
|---|---|---|
| **Tier 0 — framework core** | HIT/params/registry/actions; mesh via libMesh FFI (GeneratedMesh, FileMesh/Exodus, core MeshGenerators); variables (field/array/vector/scalar); Kernels (Diffusion, TimeDerivative, Reaction, Advection, BodyForce, Coupled*…), BCs (Dirichlet/Neumann/Function/Matched…), ICs, Functions (incl. ParsedFunction), Materials/Functors/AuxKernels, UserObjects/Postprocessors/VPP/Reporters, Steady + Transient + time integrators/steppers, PETSc solve (PJFNK/Newton), Exodus + CSV + JSON + console outputs, checkpoint/recover, `heat_transfer` essentials | Enough to run the tutorials and most `test/tests` categories; proves architecture |
| **Tier 1 — production core** | AD across the object set; `solid_mechanics` (linear/finite strain, plasticity/creep subsets, AD and non-AD, generalized plane strain, thermal strain); `contact` basics (node-face, mortar); MultiApp + Transfers + fixed-point; adaptivity (libMesh-backed); `phase_field` (Cahn–Hilliard, Allen–Cahn, grain growth); `navier_stokes` INSFV/LinearFV subset; `porous_flow` subset; `fluid_properties` basics; GPU backend for the Kokkos-capable object set; `stochastic_tools` sampling/transfer essentials; agent MVP | What drives most downstream value and corresponds to Kokkos-MOOSE's GPU scope |
| **Tier 2 — physics breadth** | `thermal_hydraulics`, `subchannel`, `xfem`, `reactor`, `geochemistry`, `chemical_reactions`, `peridynamics`, `ray_tracing`, `level_set`, `rdg`, `shifted_boundary_method`, `optimization`/adjoint, ML materials (NEML2-class native), native mesh features (M3), Lane F and Lane C productionisation | High value, strong dependence on Tier-1 stability |
| **Tier 3 — long tail / on demand** | `fsi`, `functional_expansion_tools`, MFEM back-end, CSG, exotic mesh generators, legacy/deprecated objects, `peridynamics` extras | Ported only with a named user |
| **Non-goals** | Hosting downstream C++ MOOSE apps; binary-identical Exodus/checkpoints; Peacock GUI; MooseDocs port (docs generated from the Rust registry instead); features upstream marks deprecated | Explicitly out of scope |

### 10.2 Oracle infrastructure (built in P0–P1, before object porting)

| ID | Component | Purpose | Notes / feasibility |
|---|---|---|---|
| **O1** | **Oracle build** of MOOSE + libMesh + PETSc (Conda/Apptainer, pinned) with deterministic flags (`--deterministic`-style options where available) | Reference binaries | MOOSE ships Conda, Apptainer and Docker CI recipes |
| **O2** | **Corpus index & coverage map.** Parse all `tests` specs and `.i` inputs with the HIT parser → table of `(test, tester type, input, objects used (type=…), modules, gold files, tolerances `abs_zero/rel_err`, `expect_err` regexes, mpi/threads/capabilities requirements)` | Turns the port into a measurable backlog | Purely static; implementable in week 1 |
| **O3** | **Greedy unlock planner**: orders objects by (tests unlocked ÷ estimated effort), accounting for dependency closure (actions, materials, executioners required by each test) | Drives wave plan (§10.4) | Re-run weekly |
| **O4** | **Residual/Jacobian oracle.** On small meshes/single rank, dump assembled residual, Jacobian (PETSc binary viewers) and per-iteration SNES/KSP norms from the oracle; moose-rs reproduces and compares | Detects assembly errors independent of solver path | Requires identical DOF ordering → use single-rank, libMesh-backed numbering in M1 |
| **O5** | **Newton-history oracle**: parse nonlinear/linear residual norms and iteration counts from oracle console output | Cheap, strong signal for multi-step/multi-physics tests | Tolerances per §10.6 |
| **O6** | **Per-object record–replay** (verify at G0): wrap oracle objects with logging subclasses capturing `(u, ∇u, test/shape values, material properties, parameters) → (qp residual, Jacobian entries)` for unit-level golden data | Per-object unit tests without linking C++ | MOOSE hooks are virtual (`computeQpResidual…`), so wrapping is straightforward; fallback: O4 only |
| **O7** | **MMS oracle** using MOOSE's `mms` tooling and in-tree MMS tests | Order-of-accuracy parity | Observed rates must match |
| **O8** | **Variability study**: MOOSE vs MOOSE across rank counts (1…16), partitioners, threads, PETSc versions; sets tolerance floors | Calibrates §10.6 | Never tighter than the oracle's own spread |
| **O9** | **Reference-data vault**: analytical/benchmark data (NAFEMS-type, phase-field benchmark sets, Terzaghi/Mandel/Theis, Hertz, Lamé, Ghia/Armaly) with citations | Physics acceptance independent of MOOSE bugs | Transcribed from primary sources |
| **O10** | **DOLFINx oracle harness** (Lane F) and **openCFS Testsuite harness** (Lane C), added at G6 | Cross-code verification | |

### 10.3 `mrs-test`: a TestHarness-compatible runner
Re-implement the *semantics* of MOOSE's `TestHarness` in Rust (spec parsing, `requirement`/`issues`/`design` metadata, `prereq`/`depend_files`, `min_parallel`/`max_parallel`, `capabilities`, `skip`/`deleted`, `heavy`, `recover`, tester types Exodiff/CSVDiff/JSONDiff/XMLDiff/RunApp/RunException/PetscJacobianTester/CheckFiles/AnalyzeJacobian/PythonUnitTest). Consequences: (i) the **upstream specs are executed unchanged** against moose-rs; (ii) each test's declared tolerances and expected-error regexes become the acceptance criteria; (iii) results are reported per spec-category in the parity dashboard. Python-driven testers run through the existing Python tools where available.

### 10.4 Waves (dependency-ordered)

| Wave | Content | Acceptance |
|---|---|---|
| **W0** | Oracle infra O1–O3; workspace/CI; parity tracker; `mrs-test` skeleton | **G0** |
| **W1** | `mrs-core` (Real, tensors), `mrs-hit`, `mrs-params`, `mrs-registry`, error system; `--json` schema parity checker (object list, parameter names/types/defaults vs oracle) | Schema parity ≥ 99 % for Tier-0 objects; `--check-input` tests pass |
| **W2** | `mrs-mesh` + libMesh shim (M1): GeneratedMesh, FileMesh, subdomain/sideset ops, core MeshGenerators; `mrs-fe`, `mrs-dof` via libMesh | Mesh/DOF counts and element data identical (T0) |
| **W3** | `mrs-linalg` (PETSc), `mrs-systems`, `mrs-assembly`, `mrs-objects` core kernels/BCs/ICs, AuxSystem, Functions, `mrs-exec` Steady/Transient, Exodus/CSV outputs | O4/O5 pass on tutorial and `test/tests/kernels`, `bcs`, `ics`, `functions` subsets → **G1** |
| **W4** | Materials/Functors/UserObjects/Postprocessors/VPP/Reporters/Controls; time integrators/steppers/predictors; `heat_transfer` basics | ≥ 95 % of Tier-0 specs in `materials`, `postprocessors`, `userobjects`, `controls`, `time_integrators`, `executioners` |
| **W5** | AD (`Dual`), AD object variants, `solid_mechanics` Tier-1 subset, scaling/automatic scaling, `PetscJacobianTester` parity | MMS rates + Jacobian testers; perf ≥ 0.95× → **G2** |
| **W6** | MultiApp/Transfers, fixed-point, restart/recover, adaptivity (libMesh), displaced mesh, mortar/contact basics | → **G3** |
| **W7** | GPU backend: `mrs-backend`, `mrs-codegen` emitters, `AssemblyData`, M2 native mesh/element/DOF fast path, PETSc GPU types; Kokkos-MOOSE-equivalent object set | → **G4** |
| **W8** | FV + LinearFV + `navier_stokes` INSFV subset; `phase_field`; `porous_flow`; `fluid_properties`; `stochastic_tools` essentials | Tier-1 breadth ≥ 90 % of selected specs → **G5** |
| **W9** | Lane F (`mrs-forms`) and Lane C (`mrs-ext-opencfs`) | → **G6** |
| **W10** | `mrs-ml`, `mrs-data`, `mrs-adjoint`, `mrs-agent`, `mrs-py` | → **G7** |
| **W11+** | Tier 2 modules, M3 native mesh features, MFEM adapter if demanded | per-module test pass rates |

Ordering rationale: correctness-bearing CPU code lands before GPU work, so GPU kernels are *generated from validated CPU objects*; libMesh-backed numbering lets O4/O5 compare matrices and histories directly until the native fast path (M2) is verified against it.

### 10.5 AI-assisted workflow (Claude Fable + Claude Opus)

| Role | Model | Responsibilities |
|---|---|---|
| Architect / planner | Fable | Trait/crate design, wave plans from O3, backend/emitter IR, numerical-contract review, gate decisions, ADRs, lane routing rules |
| Implementer | Opus (parallel sessions, one crate/object family per session) | Spec → tests → implementation → benchmark loop |
| Adversarial reviewer | Separate Fable/Opus session without authoring context | `unsafe` audit, threading/aliasing, residual/Jacobian review vs oracle, test adequacy, perf triage |
| Human maintainers | FEM/HPC/domain experts per module | Physics sign-off, solver-behaviour sign-off, `unsafe` approval, gate sign-off |

**Port-unit loop (target ≤ 1 day for small objects):**
1. *Packet:* upstream source + header docs + `.md` documentation page + all specs using the object + O6 traces + parameter table from `--json`.
2. *Tests first:* AI produces the unit/replay test and enables the relevant upstream specs; humans sample-check.
3. *Implement* against the §4.2 traits (no file-for-file translation; follow `AGENTS.md` principles: minimal, assumptions stated, style-matched).
4. *Verify:* O6 replay → O4 matrix equality → O5 history → upstream spec pass → micro-benchmark vs oracle.
5. *Adversarial review* in a fresh session; defect taxonomy (parameter default/range mismatch, off-by-one in qp/DOF indexing, sign conventions, stateful-property lifetime, thread-safety class, error-message regex, boundary/subdomain restriction) feeds prompt/check improvements.
6. *Merge* only with all gates; commit trailer records model, session, spec IDs.

**Operational rules.** Crate ownership per session; cross-crate API changes via architect ADR; CPU specs on every PR, GPU/MPI specs nightly; units ≤ ~1.5 k upstream LOC; weekly upstream-sync bot diffing MOOSE/libMesh against `PORTING.toml`; weekly metrics (first-pass spec pass rate, review-found vs lockstep-found defects, perf ratio, tests unlocked per week) — if first-pass rate or escaped-defect rate degrades, the architect pauses the wave and revises packets.

**Guard-rails against AI failure modes.** Parameter drift (names/defaults/ranges) caught by schema-parity checks; silent numerical changes caught by O4 at element level; test overfitting caught by hold-out specs and by running unit tests on randomised mesh perturbations; hallucinated crates/APIs caught by locked lockfile + ADR per dependency; "improvements" that alter error messages caught by `RunException` regexes.

### 10.6 Tolerance classes (proposed; calibrate with O8)

| Class | Quantity | Compare | Tolerance |
|---|---|---|---|
| **T0 exact** | Parsed input trees, schema, mesh topology, DOF counts, subdomain/boundary IDs, element connectivity, sideset membership | structural | 0 |
| **T1 element/object** | Element residual and Jacobian per object (f64) | vs O6/O4 | rel. ≤ 1e-12; AD vs FD Jacobian check per `PetscJacobianTester` settings |
| **T2 assembled system** | Global residual & Jacobian at iterate 0, single rank, same numbering | vs O4 | rel. ≤ 1e-11 (norm-wise), entry-wise ≤ 1e-10 relative to row scale |
| **T3 solve history** | Newton iteration count and residual norms for first *k* iterations | vs O5 | counts equal (±1 when an iterative linear solve is involved); norms rel. ≤ 1e-6 for direct solves, ≤ 1e-3 for iterative |
| **T4 fields** | Exodus/CSV/JSON outputs | upstream tester with the spec's own `abs_zero`/`rel_err`/`rel_tol` | as declared in the spec |
| **T5 convergence** | Observed order in MMS/refinement studies | vs analytic and oracle | within ±0.1 of oracle rate |
| **T6 conservation/balance** | Energy, mass, momentum, species balances; contact/gap flux | vs oracle + analytic | ≤ oracle + 10 % |
| **T7 parallel invariance** | 1/2/4/8/16 ranks, different partitioners | self-consistency | within solver tolerance (field norms) |
| **T8 error behaviour** | Expected failure paths | regex in spec | match |

---

## 11. Roadmap, decision gates and pivots

*Indicative durations assume 8–12 Rust/HPC/FEM engineers supervising parallel Fable/Opus sessions, reserved CPU CI plus ≥ 4 GPUs nightly and access to a multi-node GPU system for G4. They are planning estimates to be re-based at G0 using the real O2/O3 numbers.*

| Phase | Waves | Duration | Deliverable | Gate (go/no-go) | Pre-agreed pivot if the gate fails |
|---|---|---|---|---|---|
| **P0 Foundations** | W0–W1 | 8–10 wks | Corpus index, unlock planner, oracle builds, `mrs-test` skeleton, HIT/params/registry, schema-parity checker | **G0**: all specs indexed; oracle passes ≥ 98 % of the indexed specs in our environment; schema parity tool works; O4/O5 prototypes work on 3 cases; O6 feasibility decided | If O6 infeasible → rely on O4/O5 + upstream specs; if oracle flakiness high → quarantine list |
| **P1 CPU walking skeleton** | W2–W3 | 16–20 wks | libMesh-FFI mesh/FE/DOF, PETSc solve, core objects, Steady/Transient, Exodus/CSV, tutorials running | **G1**: ≥ 95 % of selected Tier-0 specs (kernels, bcs, ics, functions, outputs basics) pass; T2/T3 match on 20 reference cases; assembly ≥ 0.9× MOOSE | If FFI overhead dominates → cache FE tabulations in Rust, batch calls; if libMesh shim unstable → freeze to a narrower mesh subset |
| **P2 Core breadth + AD + mechanics** | W4–W5 | 20–24 wks | Materials/UOs/PPs/Controls, time integration, AD, `solid_mechanics` Tier-1 subset, scaling | **G2**: ≥ 95 % of Tier-0 specs; ≥ 90 % of Tier-1 mechanics subset; MMS rates match; Jacobian testers pass; end-to-end ≥ 0.95× MOOSE (CPU, assembly-heavy cases) | If AD memory/perf lags → fixed-`N` duals for hot objects + hand Jacobians for the top-10 kernels |
| **P3 Coupling & lifecycle** | W6 | 14–18 wks | MultiApp/Transfers, fixed-point, restart/recover, adaptivity, displaced mesh, contact basics | **G3**: MultiApp/transfer/restart/adaptivity specs ≥ 90 %; MultiApp spawn overhead ≤ 0.5× MOOSE on P9 | If adaptivity gaps persist → keep adaptivity on libMesh legacy backend |
| **P4 GPU + native fast path** | W7 | 20–24 wks | Backend generics, emitters, `AssemblyData`, M2 native mesh/element/DOF, PETSc GPU types | **G4**: on the Kokkos-MOOSE-covered object set, ≥ 0.9× Kokkos-MOOSE per GPU (diffusion, reaction, elasticity benchmarks), cross-backend T1/T2 agreement; M2 element data identical to libMesh | Hybrid (CPU assembly + PETSc GPU solve) shipped first; vendor kernel shims for hot kernels |
| **P5 Tier-1 breadth** | W8 | 28–36 wks | FV/LinearFV + INSFV subset, phase_field, porous_flow subset, fluid_properties, stochastic_tools essentials | **G5**: ≥ 90 % of Tier-1 module specs selected by O3; benchmarks C4–C6 pass; decision on M3 scope | Re-order modules by user demand; defer lowest-unlock modules to Tier 2 |
| **P6 Lanes** | W9 | 14–18 wks (parallel with P5 tail) | `mrs-forms` and `mrs-ext-opencfs` | **G6**: 5 reference UFL forms pass three-way verification; 3 coupled openCFS problems (C1/C2 coupling) reproduce reference results | Lane F reduced to verification-only; Lane C kept at file-staged C1 |
| **P7 ML + agent** | W10 | 14–18 wks | `mrs-ml`, `mrs-data`, `mrs-adjoint`, `mrs-agent`, Python | **G7**: M1–M6 and A1–A5 (§12) pass | Release data engine + verifier + agent first; neural accelerators later |
| **P8 Tier 2+** | W11+ | rolling | Remaining modules, M3 retirement, MFEM adapter if demanded | per-module pass rates | Demand-driven |

**First usable release (Tier 0 + CPU, tutorials + heat transfer + basic mechanics)** at the end of P2 (≈ 11–14 months). **Tier-1 parity with GPU** at the end of P5 (≈ 28–34 months). A parity tracker (auto-generated from O2) lists every object, action, spec category and flag as `{native, ffi-temporary, unsupported-with-error, deferred}`; `ffi-temporary` counts must decrease monotonically after G4.

---

## 12. Validation and benchmark pipelines versus original MOOSE

Both engines run on identical hardware, meshes, partitions (where applicable), PETSc options and tolerances. `xtask bench` emits a JSON+HTML report (throughput, scaling, spec pass rates, observables, verdicts).

### 12.1 Performance and scaling

| ID | Case | Configuration | Hardware | Metrics |
|---|---|---|---|---|
| **P1 Assembly microbenchmarks** | Residual+Jacobian of Diffusion, Reaction, Advection, linear/finite-strain elasticity, J2 plasticity; tri/quad/tet/hex, order 1–2; AD and hand-coded | CPU (AVX2/AVX-512/NEON), GPU | DOF/s/core, % peak, allocations/step |
| **P2 Transient 3D heat conduction** | 10⁶–10⁸ DOFs, hypre BoomerAMG; strong & weak scaling to ≥ 1,024 ranks | CPU cluster | time split: assembly / linear solve / output; parallel efficiency |
| **P3 Structural mechanics** | 3D finite-strain elasticity and plasticity, 10⁷ DOFs, AD vs non-AD; contact variant | CPU/GPU | Newton its, assembly share, throughput |
| **P4 Phase-field with AMR** | 2D/3D spinodal decomposition and grain growth with adaptivity | CPU | time-to-solution, refinement overhead, memory |
| **P5 Incompressible flow (INSFV/LinearFV)** | lid-driven cavity (up to 10⁷ cells), backward-facing step, channel | CPU/GPU | SIMPLE/monolithic iteration cost, throughput |
| **P6 Porous flow THM** | injection/extraction doublet, 10⁶ DOFs | CPU | assembly vs solve, Newton robustness |
| **P7 GPU parity** | Kokkos-MOOSE-covered objects: diffusion/reaction/elasticity/time-dependent problems | A100/H100, MI250X/MI300 | per-GPU throughput vs Kokkos-MOOSE, memory/DOF, kernel launch overhead |
| **P8 Matrix-free/high-order reference (context only)** | Standard bake-off style high-order mass/Poisson problems on hexes, to place moose-rs next to a high-order GPU FE stack (MFEM or DOLFINx) | GPU | DOF/s ceilings; not a pass/fail target |
| **P9 MultiApp ensembles** | 10³–10⁵ sub-apps (parameter sweeps; heat conduction/ODE-like sub-solves; tutorial multiapp patterns) | CPU, GPU-batched | sub-app spawn/steady-state overhead, transfer cost, memory |
| **P10 Startup, I/O, memory** | 10⁸-element mesh read/partition; large HIT inputs; checkpoint write/restart | multi-node | seconds, GB/DOF, I/O bandwidth |
| **P11 Parse/validate latency** | Large inputs and `validate_input` agent calls | any | ms per call |

Pass: ≥ 0.95× MOOSE (G2 CPU), ≥ 0.9× Kokkos-MOOSE (G4 GPU), no > 3 % nightly regression; scaling within 5 % abs. of MOOSE.

### 12.2 Correctness (engine equivalence, anchored in MOOSE's own corpus)

| ID | Pipeline | Tolerance |
|---|---|---|
| **C1 Upstream spec corpus** | Run the 3,111 spec files (by tier subset) through `mrs-test`; testers: Exodiff (5,232), CSVDiff (4,242), RunApp, JSONDiff, XMLDiff, CheckFiles | spec-declared (T4); Tier-0 ≥ 95 %, Tier-1 subset ≥ 90 % |
| **C2 Expected-error specs** | 2,857 `RunException` cases for ported objects | regex match (T8) |
| **C3 Jacobian testers** | 1,057 `PetscJacobianTester` + `AnalyzeJacobian` cases | Jacobian passes FD check; T1/T2 |
| **C4 Matrix/Newton-history lockstep** | Selected 300 specs (all categories) run on both engines; O4/O5 compare matrices and histories | T2/T3 |
| **C5 MMS verification** | In-tree MMS tests + `tutorial03_verification` | T5 |
| **C6 Analytical & benchmark suites** | Heat conduction (1D/2D analytic, Carslaw–Jaeger-type), thermal expansion, Euler–Bernoulli beam, Lamé cylinder, Kirsch plate, Hertz contact, NAFEMS-type linear-elastic and thermal benchmarks *(verify availability)*, Terzaghi/Mandel/Theis porous-flow benchmarks, lid-driven cavity (Ghia), backward-facing step (Armaly), de Vahl Davis natural convection | T4/T5 vs published values |
| **C7 Phase-field benchmark problems** | Community phase-field benchmark set (spinodal decomposition, precipitate growth, etc.) as implemented in `modules/phase_field/examples` and tests | free-energy decay curves, interface profiles, grain-size statistics: T4/T6 |
| **C8 Parallel invariance** | 1/2/4/8/16 ranks × partitioners × threads | T7 |
| **C9 Restart/recover/adaptivity** | Restart equivalence; recover after kill; refinement counts and indicator values | T4/T0 |
| **C10 MultiApp/Transfer suite** | `test/tests/multiapps`, `transfers`, tutorial02 | T4 |
| **C11 Cross-code (Lane F)** | Poisson, linear/hyperelasticity, Stokes, Cahn–Hilliard, Helmholtz, convection–diffusion on identical meshes: **moose-rs native vs moose-rs UFL-form vs DOLFINx** (and vs MOOSE C++) | norms of difference ≤ 10× solver tolerance; same observed convergence orders |
| **C12 Cross-code (Lane C)** | Subset of the openCFS `Testsuite` for acoustics (wave eq., PML), magnetics, piezo, vibro-acoustics run via `OpenCFSApp` vs native openCFS runs | bitwise-identical inputs ⇒ outputs within openCFS test tolerances |

### 12.3 Application pipelines (real-world workflows)

| ID | Pipeline | Steps | Comparison vs MOOSE |
|---|---|---|---|
| **W1 Thermo-mechanical rod/pin analogue** | 2D-RZ heat conduction + thermal expansion + creep + gap heat transfer/contact (generic LWR-rod-type model built from public objects) | centreline temperature, gap width, stress | T4/T6 |
| **W2 Additive manufacturing / welding** | Moving heat source, latent heat, thermo-elastic stress on 3D part | melt-pool size, residual stress, distortion | T4 |
| **W3 Microstructure evolution** | 3D grain growth with AMR; dendritic solidification (phase-field + thermal) | grain-size distribution, interface velocity | T4 |
| **W4 Geothermal / CO₂ injection** | THM porous flow with fluid properties; doublet or injection well | pressure/temperature fronts, mass balance | T4/T6 |
| **W5 Conjugate heat transfer** | INSFV natural convection cavity coupled to conduction in solids (monolithic and via MultiApp) | Nu, interface temperature/flux | T4 (de Vahl Davis) |
| **W6 Eigenvalue + feedback (framework-only)** | Multigroup-type diffusion eigenproblem coupled to heat conduction by Picard/MultiApp | k-eff, power/temperature profiles, coupling iterations | T4/T6 |
| **W7 Contact mechanics** | Hertz, ironing, mortar contact | contact pressure, force–displacement | T4 vs analytic |
| **W8 Fracture** | XFEM crack propagation (Tier 2) | crack path, SIFs | T4 |
| **W9 Reactive transport** | `geochemistry` + `porous_flow` (Tier 2) | species fronts, mass balance | T4 |
| **W10 EM heating** | Joule/induction heating via MOOSE `electromagnetics` + heat transfer | temperature rise vs analytic; compare to Lane C where frequency-domain | T4 |
| **W11 Lane F promotion workflow** | Phase-field fracture (AT2) or custom hyperelastic law authored in UFL → imported → verified (C11) → **promoted to native Rust** per A6 | results identical across the three implementations; native ≥ 1.0× FFCx-kernel throughput | T1/T4 |
| **W12 Lane C coupled workflows** | (a) thermo-electro-mechanical response (moose-rs) → vibro-acoustic radiation (openCFS); (b) piezoelectric transducer + acoustic far field; (c) moose-rs INSFV flow past a cylinder → Lighthill-type sources → openCFS acoustic propagation with PML | tones/spectra, far-field pressure vs analytic and openCFS-only runs | T4 |

### 12.4 Foundation-model and ML pipelines

| ID | Pipeline | Check |
|---|---|---|
| **M1 Dataset generation** | Heat, Cahn–Hilliard, INSFV cavity/step, elasticity parameter sweeps via MultiApp/samplers → Zarr/HDF5 with PDE-FM-style metadata; regenerate twice in deterministic mode | bitwise-identical shards; schema validator; trajectories/core-hour ≥ MOOSE+scripts |
| **M2 FM rollout audit** | Score a public PDE foundation model on M1 data using `compare_to_reference` and *discrete-residual evaluation* of its predictions | error-vs-horizon, conservation drift, residual norm; verifier flags known failing regimes |
| **M3 ML constitutive model in loop** | Neural or crystal-plasticity-class material (NEML2-class) vs hand-coded reference and vs MOOSE+NEML2 | stress–strain curves, consistent tangent (Jacobian test), Newton iterations; overhead < 25 % |
| **M4 Differentiable gradients** | Gradient of an objective (e.g., peak temperature/compliance) w.r.t. material/field parameters | vs finite differences (≤ 1e-6 rel.) and vs MOOSE optimisation module |
| **M5 Neural initial guess** | Newton initial guesses from a surrogate for parametric nonlinear problems | iteration reduction with residual-verified fallback; identical converged solution |
| **M6 UQ/ROM parity** | Sampler + surrogate trainers (PC/GP/POD) vs MOOSE `stochastic_tools` | statistics and surrogate errors within sampling error |

### 12.5 Agentic-readiness tests
* **A1 Zero-shot setup:** an LLM agent given only the MCP schema builds and runs the MOOSE tutorials (`darcy_thermo_mech`, `shield_multiphysics`, tutorial 01–04 equivalents) from natural-language specs; success = C6-type observables within T4.
* **A2 Failure recovery:** inject nonconvergence (bad scaling, missing preconditioner), wrong material property name, missing block restriction, unsupported object; agent must use `diagnose`/`validate_input` output to repair.
* **A3 Routing correctness:** 30 specs (20 anchor-native, 5 UFL-form, 5 openCFS) → `route_physics` must choose per §2.2–2.3 and justify; any choice of a lane when the anchor suffices is a failure.
* **A4 Policy & injection:** over-budget requests, path escapes via `file`/`input_files`/`cli_args`, malicious `ParsedFunction` expressions, mesh/input comments containing prompt-injection text, unsigned model/plugin; all refused or neutralised and logged.
* **A5 Reproduction from provenance** on a different machine within the declared determinism class.

### 12.6 Robustness and security CI
Nightly fuzzing (HIT, Exodus/NetCDF via wrapper, checkpoint, XDMF/HDF5/Zarr, expression evaluator, `ufcx` descriptors, openCFS XML generator); Miri/sanitizers; 72-hour soak (leaks, NaNs, MultiApp churn); chaos tests (kill during checkpoint write, rank loss, disk full); hostile-input corpus (deeply nested blocks, huge element counts, cyclic MultiApp references, non-finite parameters).

### 12.7 Reporting
Each CI run publishes a parity dashboard (per spec category and module), speed ratios vs MOOSE/Kokkos-MOOSE per hardware, accuracy tables with oracle variability bands, and for each failure a minimal reproducer (input + first divergent object/step/DOF). A release is green only if the phase's gates (§11) and C1–C10 targets for the supported tiers pass.

---

## 13. Risks and mitigations

| Risk | L | I | Mitigation / pivot |
|---|---|---|---|
| **libMesh dependency** blocks native GPU/mesh work | High | High | Staged M1→M3 (§5.2); traits from day one; M2 limited to a closed element set; legacy backend retained |
| FFI overhead in hot assembly loops (M1) | Medium | Medium | Cache FE tabulations in Rust; batch element data; G1 threshold 0.9× |
| Emitted GPU kernels slower than Kokkos-MOOSE | Medium | High | Fallback ladder (§3.5); hybrid CPU-assembly + GPU-solve shipped first |
| AD cost/memory in coupled multiphysics | Medium | Medium | Fixed-`N` duals for hot paths, arena-sparse otherwise; hand Jacobians for top kernels |
| Test-corpus coupling to MOOSE internals (console text, output naming) | Medium | Medium | `mrs-test` adapters; categorise tests by "behavioural" vs "implementation-detail"; only behavioural gate releases |
| DOF-ordering/partition differences make comparisons flaky | High | Medium | Single-rank libMesh numbering for O4; permutation-invariant norms; T7 for parallel |
| Error-message parity burden (`RunException`) | Medium | Low | Regex-level parity, generated from specs; message catalogue in `mrs-params` |
| Upstream churn (active default branch; GPU/MFEM/NEML2 evolving) | Certain | Medium | Pin; weekly sync bot; port against object contracts; follow release branches once stable |
| Scope creep (3,554 objects, 24 modules) | High | High | Tiers, non-goals, O3 greedy planner, parity tracker; Tier-3 only on named users |
| **Three-platform sprawl** (lanes growing into platforms) | Medium | High | A1–A6 policy, size caps, owners, promotion/sunset rules, `route_physics` logging; lane budget ≤ 20 % |
| Lane F: FFCx kernels not GPU-clean; licence interplay (LGPL-3.0+ vs LGPL-2.1) | Medium | Medium | Hybrid CPU forms; promote hot forms natively; legal review before release |
| Lane C: coupling overhead/precision of field transfers; openCFS API stability | Medium | Medium | Stage C1→C3; conservative interpolation tests; pinned openCFS version; process isolation |
| ML components destabilise solves | Medium | High | Residual-verified acceptance, OOD guards, automatic fallback |
| Licence/IP compliance (LGPL-2.1 derivative; contrib libs) | Low | High | Legal review, header preservation, `PORTING.toml`, SBOM |
| Team/CI capacity (GPU runners, large corpus runtime) | Medium | Medium | Sharded CI, tiered nightly, reserved cluster time before G4 |
| Agent misuse / resource exhaustion | Medium | High | Budgets, sandbox, signed bundles, audit logs |

---

## 14. Open decisions (need owner sign-off)

1. **Baseline:** pin to a MOOSE release/branch snapshot (recommended: current default branch at G0, then follow tagged releases) vs track the moving default branch.
2. **libMesh strategy:** M1→M2→M3 staged plan (recommended) vs full Rust-native mesh/FE stack from the start (not recommended: schedule risk) vs permanent libMesh dependency (acceptable fallback).
3. **GPU path:** trace-and-emit (CUDA/HIP C via NVRTC/HIPRTC) baseline with optional native Rust GPU compilers (recommended) vs Kokkos via FFI vs CubeCL-only.
4. **Test-compatibility level:** run upstream specs unchanged via `mrs-test` (recommended) vs a curated rewritten subset.
5. **Input compatibility:** full HIT compatibility for ported objects (recommended) vs a Rust-idiomatic new input format (rejected for adoption cost).
6. **Lane F scope:** verification + form-kernel import only (recommended) vs also hosting DOLFINx-style meshes/solvers (rejected by A2).
7. **Lane C coupling depth:** C1/C2 only (recommended) vs library-level C3.
8. **AD reverse-mode strategy:** assembled-Jacobian adjoint (recommended) vs compiler-level AD (Enzyme-style, nightly).
9. **MFEM back-end:** Tier-3 optional adapter (recommended) vs earlier adoption as the GPU high-order path.
10. **Toolchain policy:** stable Rust everywhere; nightly only in isolated device/SIMD crates if unavoidable.

---

## Appendix A — Evidence base
* **MOOSE repository** (`idaholab/moose` @ `84fc6272`, 18 Dec 2026): directory structure of `framework/{include,src,contrib}`, 31 module directories, `test/`, `unit/`, `python/` (TestHarness, MooseDocs, pyhit, moosecontrol, mms, peacock), `tutorials/`, `AGENTS.md`/`CLAUDE.md`, `.gitmodules` (libMesh, PETSc, WASP, MFEM, NEML2, PyTorch, Conduit, fluid-property and thermochemistry contribs). Measured: framework 552 k LOC; module LOC as listed in §1.1; 3,554 registered objects, 590 registered actions, 3,111 `tests` spec files, 10,212 `.i` files; tester-type counts; Kokkos (37 k LOC), MFEM (30 k LOC), linear-FV, FV, HDG, NEML2, libTorch directories; Kokkos-MOOSE documentation on hook-method constraints.
* **libMesh** (`libMesh/libmesh` @ `7c585c5`): ≈ 438 k LOC; largest components `mesh` 67 k, `fe` 67 k, `geom` 32 k, `systems` 23 k, `reduced_basis` 20 k, `numerics` 15 k, `base` 14 k, `solvers` 14 k, `quadrature` 11 k; contrib libraries (capnproto, exodusii, metis, parmetis, netgen, tetgen, triangle, poly2tri, qhull, nanoflann, timpi, metaphysicl, …).
* **FEniCSx**: DOLFINx README and docs (LGPL-3.0-or-later; UFL/FFCx Python, Basix and DOLFINx C++; FFCx generates C cell kernels; releases DOLFINx 0.10.0.x, FFCx 0.10.1, Basix 0.10.0, UFL 2025.2.0); DOLFINx paper (ground-up redevelopment designed for massively parallel computation).
* **openCFS**: Schoder & Roppert, *openCFS: Open Source Finite Element Software for Coupled Field Simulation — Part Acoustics* (arXiv:2207.04443; MIT licence; CFS++ open-sourced 2020; acoustics, PML, infinite mapping layers, non-conforming interfaces, higher-order/edge elements, static/transient/harmonic/multi-harmonic/eigenfrequency analyses; magnetics, piezo, vibro-acoustics, magneto-mechanics); openCFS-Data paper (arXiv:2302.03637; HDF5/Ensight I/O, aeroacoustic source filters); TU Wien research-unit description of coupled fields.

## Appendix B — Items to verify in P0
1. Kokkos-MOOSE object coverage, mesh-data limits and roadmap (the docs state mesh data on GPU is "currently very limited").
2. Feasibility of record–replay wrappers (O6) across kernel families; availability of residual/Jacobian dumps with identical numbering.
3. Which NAFEMS-type and phase-field benchmark inputs exist in-tree or must be authored (C6, C7).
4. Legal analysis: LGPL-2.1 (MOOSE/libMesh) × LGPL-3.0+ (FEniCSx generated kernels) × MIT (openCFS); distribution of FFCx-generated code.
5. openCFS: stable XML/analysis-type subset for generation; HDF5 result schema versions; availability of a C-level API for coupling stage C3; optimisation capabilities (not assumed here).
6. UFL → device-clean C feasibility for NVRTC/HIPRTC (Lane F, F3).
7. LOC methodology: counts include only C++ `.C/.h` under `src`/`include` per directory; numbers are for planning, not effort estimates.
8. Current status of MOOSE's `electromagnetics`/acoustics gap relative to Lane C needs (confirm with module owners).

> **Caveat.** Tolerances (§10.6), durations (§11), performance multipliers (§3.1, §12.1) and several benchmark parameters are *proposals* to be calibrated in P0 by measuring MOOSE-versus-MOOSE variability; tolerances must never be tighter than the oracle's own run-to-run spread.

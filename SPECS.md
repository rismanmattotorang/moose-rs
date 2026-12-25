# moose-rs — Technical Specification (SPECS.md)

| | |
|---|---|
| **Document status** | **v1.1 — reviewed against a working implementation of Phases 0 and 1** (v1.0 was validated against sources only; changes in Appendix E). The dated plan and the gate results are in `docs/ROADMAP.md` |
| **Date** | 22 December 2026 |
| **Owner** | Gaussian R&D Team (Gaussian.id) |
| **Anchor baseline** | `idaholab/moose` @ `84fc6272` (18 Dec 2026), LGPL-2.1 — cloned at `vendors/moose` |
| **Substrate baseline** | libMesh @ `7c585c5` (LGPL-2.1), PETSc 3.26.2 @ `c02fb0c` (BSD-2) for reading; the oracle is built with the commits MOOSE itself pins, libMesh `6c9c3f93` and PETSc `4320f2ab`, MFEM @ `d709269`, NEML2 @ `2363e56` |
| **Lanes** | **FEniCSx** (DOLFINx 0.13.0.dev0 @ `db75786`, Basix `57b050a`, FFCx `a468eec`, UFL `0adb58d`; UFCx ABI 0.12) — *custom-solver authoring and verification*; **openCFS** @ `6ef10b6` (MIT) — *specialised complementary solver*, coupled through **preCICE 3.5.0** @ `11b447d` |
| **Inference engine** | Smiley (Apache-2.0; private repository) |
| **Companion documents** | technical report with proofs (`paper/moose-rs.pdf`; sources local, PDF published at `site/paper/moose-rs.pdf`), `CLAUDE.md` (development guide), `vendors/README.md` (source manifest), `PROMPT.md` (the brief this specification answers) |

> **How to read this document.** Statements are of three kinds. **Measured** facts were reproduced by a command on the pinned clones (methods in Appendix A). **Proved** statements refer to the theorems and propositions of the technical report (register in Appendix D). **Hypotheses** are claims only measurement can settle; each has a test, a gate and a pivot (§11). Normative requirements use the identifiers F-nn and N-nn (§15). Where this document and the report differ, this document is normative.

> **What changed from draft v0.1.** Twelve figures or assumptions were corrected and three premises were removed after validation against the sources; six sections were added (§15–§20). The full audit trail is Appendix C.

---

## 0. Executive summary

MOOSE is a **registry-driven, input-file-driven multiphysics framework**: ~552 k lines of framework C++, ~600 k lines of physics modules, **3,582 host object registrations plus 56 Kokkos device-object registrations**, **583 action registrations (558 distinct action classes)**, **3,111 test-specification files and 10,106 input (`.i`) files**. It delegates mesh, finite-element and DOF machinery to **libMesh** (~438 k LOC) and nonlinear/linear solves to **PETSc** (via SNES/KSP, hypre, MUMPS, …). It already has three execution back-ends in-tree — libMesh/CPU, **Kokkos (GPU)** (37.9 k LOC including its `.K` sources, a restricted static-polymorphism subset), and **MFEM** (~30 k LOC) — plus NEML2/libTorch for ML material models, automatic differentiation (MetaPhysicL dual numbers), FV and linear-FV systems, MultiApp/Transfer coupling, and an agent-ready surface (`AGENTS.md`, a language server `MooseServer`, `MooseControl`, JSON syntax dump).

**Strategy in one sentence:** *moose-rs ports MOOSE's contract — the HIT input language, the object/action/registry model, the numerical semantics, and the test corpus — onto a Rust core with native Lagrange elements on the CPU, and adds PETSc and libMesh behind narrow FFI boundaries where scale and breadth need them; FEniCSx is attached only as a variational-form compiler/verification lane, and openCFS only as an acoustics/electromagnetics solver coupled through a MultiApp-type object that drives preCICE (two-way, transient) or staged files (one-way, harmonic); the platform is operated through one control plane that serves web, desktop, terminal and agent clients; and its first application domains are healthcare and cosmetic science.*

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
| Largest framework sub-directories (LOC) | `utils` 75 k, `kokkos` 24 k (`.C/.h`; 37.9 k with `.K`), `meshgenerators` 37 k, `base` 32 k, `mfem` 30 k, `problems` 22 k, `variables` 16 k, `interfaces` 15 k, `actions` 15 k, `outputs` 14 k, `postprocessors` 14 k, `userobjects` 14 k, `systems` 14 k, `transfers` 14 k, `constraints` 13 k, `loops` 13 k, `materials` 13 k, `mesh` 11 k, `auxkernels` 10 k, `kernels` 10 k, `bcs` 9 k, `csg` 9 k |
| Registered objects / actions | 3,352 `registerMooseObject` + 230 renamed/aliased/replaced/deprecated/AD variants = **3,582**; 56 `registerKokkos*`; 150 registrations under `framework/src/mfem`; **583** `registerMooseAction` calls for **558** distinct action classes |
| Test specs / inputs | 3,111 `tests` spec files; 10,106 `.i` input files (modules 5,794; test 4,069; tutorials 152; other 91); 91 top-level categories in `test/tests` |
| Tester types in specs (count of `type =`; 15 types) | Exodiff 5,261 · CSVDiff 4,245 · RunException 2,861 · RunApp 1,075 · PetscJacobianTester 1,057 · JSONDiff 359 · PythonUnitTest 295 · **MMSTest 215** · CheckFiles 148 · **ImageDiff 117** · **RunCommand 55** · AnalyzeJacobian 21 · XMLDiff 19 · **TaoGradientTester 7** · SignalTester 3 |
| In-tree back-ends | libMesh/CPU (default), Kokkos GPU, MFEM; NEML2 + libTorch for ML materials |
| Contrib in repo | hit (parser), wasp, mfem, neml2, pytorch, pyro, pyzag, conduit, exodiff, boost, json, pugixml, pcre, gtest, mtwist, peglib, … |
| Python tooling | `TestHarness`, `MooseDocs`, `pyhit`, `moosecontrol`, **`moosefmu` (FMI 2 co-simulation export)**, `mms`, `peacock` and `gui/` (Qt GUI), `chigger`, `moosetree`, `jacobiandebug`, … |
| Other measured constants | AD derivative capacity `MOOSE_AD_MAX_DOFS_PER_ELEM` = 64 (default); 20 FE families selectable in inputs; 18 time-integrator classes; 4 MultiApp types; 23 transfer classes; first `solve_type` value PJFNK; HIT parser 3.4 k lines |
| Agent surface already present | `AGENTS.md`/`CLAUDE.md` contributor guidance, `MooseServer` (language server), `MooseControl`, `--json`/`--syntax` dumps, `Capabilities` registry |

**Modules (C++ LOC in `src`+`include`):** solid_mechanics 112 k (the former `tensor_mechanics`; the old directory only holds a deprecation stub), navier_stokes 83 k, thermal_hydraulics 67 k, phase_field 54 k, porous_flow 42 k, stochastic_tools 36 k, fluid_properties 33 k, reactor 25 k, xfem 25 k, subchannel 19 k, contact 19 k, ray_tracing 19 k, heat_transfer 18 k, geochemistry 16 k, peridynamics 11 k, optimization 8 k, chemical_reactions 6 k, shifted_boundary_method 5 k, functional_expansion_tools 4 k, rdg 3 k, **electromagnetics 2.6 k**, solid_properties 2 k, misc 1.7 k, scalar_transport 1.5 k, level_set 1.5 k, external_petsc_solver 1.4 k, fsi 1.3 k, combined 0.2 k.

### 1.2 Layered execution model

```
input.i  (HIT)                                   ← parser: contrib/hit + WASP; schema from the registry (--json)
   │
   ▼
Parser → Syntax → ActionWarehouse                ← 558 Action classes translate input blocks into "add_*" tasks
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
| **ActionWarehouse/Actions** (558 classes) | Ordered task graph creating the problem; `Physics`, `ActionComponents`, `[Components]` syntax is the newer, higher-level layer | **Rewrite (core)** as typed builders; keep the task ordering semantics |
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
| **Kokkos-MOOSE** (37.9 k incl. `.K`; 56 device objects) | Separate GPU object hierarchy: static polymorphism, no virtuals, restricted mesh data, `registerKokkosResidualObject` | **Informs design**; replaced by unified backend generics (§3.5) |
| **MFEM integration** (30 k) | Alternative FE stack with its own problem composer, kernels, solvers | **Defer/FFI (Tier 3)** |
| **NEML2 / libTorch** | Differentiable material models on CPU/GPU | **FFI first**; native Rust ML materials (Tier 2) |
| **Modules** | Physics libraries (table in §1.1) | Tiered (§10.1) |
| **Python tooling** | TestHarness, MooseDocs, pyhit, moosecontrol, mms, Peacock | **Reuse where possible**; re-implement TestHarness runner in Rust (§10.3); Peacock ported in function to `gui/` (§19.2) |

### 1.4 Observations that drive the strategy
1. **MOOSE's contract is the input file + object semantics, not the C++ API.** Downstream MOOSE apps (e.g. fuel-performance, microstructure, reactor-physics apps, not in this repo) link against the C++ API; moose-rs does **not** try to host them (non-goal), but preserves the `.i` language so users' inputs run unchanged where objects are ported.
2. **The test corpus is an extraordinary asset**: 10,106 inputs with gold files, tolerances, expected-error regexes and Jacobian testers. It converts the port into a *measurable coverage problem* (§10.2).
3. **MOOSE already runs three back-ends and a restricted GPU object model** — evidence that a backend abstraction and static-dispatch kernels are feasible, and a precise map of what a GPU object may and may not do.
4. **Physics breadth lives in modules** (solid mechanics, Navier–Stokes, phase field, porous flow, thermal-hydraulics = 358 k of ~600 k module LOC). Porting order must follow value and dependency, not alphabetical coverage.
5. **libMesh is the real dependency wall (438 k LOC)** — mesh, FE families, DofMap, AMR, partitioning, Exodus. A Rust port that ignores this either stalls or silently rebuilds libMesh. §5.2 defines a staged answer.
6. **MOOSE's electromagnetics module is small (2,559 LOC, 21 source files)** and its acoustics support is essentially absent — this is exactly the gap openCFS fills (§2.3) instead of growing new in-house solvers.
7. **MOOSE has no tissue physics.** A search of the tree finds no perfusion (bioheat) term and, among hyperelastic laws in the Lagrangian kernel system, only St. Venant–Kirchhoff and neo-Hookean models. The target domains (§17) therefore need new objects; they are not a configuration exercise.
8. **No Rust-based MOOSE extension exists** (§20). There is no Rust binding to MOOSE or libMesh, no adoptable HIT parser, and the official `petsc-rs` is experimental and unpublished. This layer is built, not adopted.

---

## 2. Anchor + two lanes: the integration architecture

### 2.1 Roles and boundaries

| | **moose-rs (anchor)** | **Lane F — FEniCSx** | **Lane C — openCFS** |
|---|---|---|---|
| Role | Primary multiphysics platform; owner of inputs, meshes, objects, solvers, outputs, workflows, tests, agents | Custom-solver *authoring* and *verification* lane | Specialised complementary solver |
| Implementation language | Rust (+ FFI to PETSc/libMesh) | Python (UFL, FFCx) + C kernels (generated) + C++ (Basix/DOLFINx, oracle only) | C++ (external, MIT) |
| What runs in production | Everything | **Generated kernels only** (loaded via the `ufcx` C ABI) | Separate openCFS process invoked by a `CoupledApp` MultiApp type; preCICE participant for two-way coupling |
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

**What openCFS is.** An object-oriented C++ FE framework (formerly CFS++, open-sourced 2020, MIT; 486 k LOC under `source/` at the pinned commit; 1,815 XML cases in its Testsuite) with ~25 years of development at the Erlangen/Vienna/Graz lineage. Measured in `source/PDE`: acoustic PDEs in three formulations, eight edge-element magnetic formulations, electrostatic/quasi-static/current-flow PDEs, mechanics, heat, linearised and perturbed flow; in `source/CoupledPDE`: piezo, magnetostrictive, acoustic–mechanic, flow–acoustic couplings; in `source/Driver`: static, transient, harmonic, multi-harmonic, eigenfrequency, eigenvalue and buckling drivers. Distinctive capabilities relevant here: **acoustics and aeroacoustics** (wave equation variants, perfectly matched layers, infinite mapping layers, source filters/conservative interpolation for CFD→acoustics), **non-conforming interfaces** (Nitsche/mortar, rotating domains for fan noise), **higher-order and edge-based (Nédélec) elements**, **magnetics, electrostatics, piezoelectricity, vibro-acoustics, magneto-mechanics**, and **static, transient, harmonic, multi-harmonic and eigenfrequency analyses**. Its XML-driven input, HDF5 output and public `Testsuite` repository provide integration and validation anchors.

**Routing rule (what goes to Lane C).** A problem is routed to openCFS iff it needs one or more of: (a) frequency-domain (harmonic/multi-harmonic) acoustics with PML/open-domain boundaries; (b) aeroacoustic source propagation from CFD fields; (c) frequency-domain or edge-element magnetics/EM beyond MOOSE's native `electromagnetics` module; (d) piezoelectric/vibro-acoustic harmonic response; (e) rotating-interface non-conforming coupling. Everything else stays in moose-rs.

**Coupling design (`mrs-couple`):** one-way chains are exact in a single pass and two-way iterations converge at the rate $q = L_A L_B$ with the a posteriori bound $\lVert x_k-x^\star\rVert \le \frac{q}{1-q}\lVert x_k-x_{k-1}\rVert$ (report Theorem 3, Corollary 1); the coupling monitor reports the observed $q_k$.

| Stage | Mechanism | Notes |
|---|---|---|
| **C1 file-staged** | moose-rs `CoupledApp` with `solver = opencfs` (a MultiApp subtype) writes mesh/fields (Exodus/HDF5 → openCFS `meshInput`), generates the openCFS XML from the HIT block, spawns the solver, reads HDF5 results back as Transfers | Works with unmodified openCFS; first deliverable |
| **C2 preCICE-coupled** | moose-rs and openCFS are both preCICE participants. openCFS already participates in its transient driver (`TransientDriverPrecice`, CMake option `USE_PRECICE`, XML element `preciceCoupling`); moose-rs implements its side in `mrs-couple` on the official `precice` Rust binding. preCICE provides mapping, time interpolation and quasi-Newton acceleration | Two-way transient coupling. Replaces the draft's bespoke socket/MPI protocol. Also opens every solver that has a preCICE adapter (FEniCSx, OpenFOAM, CalculiX, …) |
| **C3 library-coupled** | Thin, versioned C ABI (`libcfs-c`) maintained as a small upstream-friendly shim; in-memory field exchange | Only if C2 overhead is a bottleneck |

Field exchange uses moose-rs Transfers with **conservative** and consistent interpolation (mesh-to-mesh), unit/axis conventions checked by typed metadata. openCFS is never ported; its **Testsuite** becomes the reference corpus for Lane C (§12).

**Lane C limits (size cap):** one crate + a documented XML generator for the supported analysis types + a coupling test suite; no re-implementation of openCFS physics in moose-rs unless promoted by A6.

### 2.4 Governance table

| Control | Anchor | Lane F | Lane C |
|---|---|---|---|
| Owner / budget share | Core team, ≥ 80 % | 1 maintainer, ≤ 10 % | 1 maintainer, ≤ 10 % |
| Release gating | All gates G0–G7 | Form-build reproducibility + 7 reference forms | 3 reference coupled problems |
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
| **Hardware accelerators** | One physics-object source for every device class that can hold solver state (CPU, double-precision GPU); single-precision and tensor accelerators restricted to preconditioning, inference and rendering (§16); ≥ 0.9× Kokkos-MOOSE on shared benchmarks (G4, hypothesis H2) | Unified `Backend` generics (§3.5) replacing the duplicated Kokkos object tree; device classes of §16 |
| **Scalable** | Weak-scaling efficiency of assembly ≥ 90 % to 4,096 ranks (solver scaling is PETSc's); MultiApp ensembles of 10⁵ sub-solves | Typed MPI, explicit ghost plans, PETSc GPU/CPU vectors, MultiApp pooling |
| **Secure** | No memory-safety CVE class in safe crates; every file/expression parser fuzzed; signed plugins only; capability-sandboxed agent mode; reproducible, SBOM'd builds | `#![forbid(unsafe_code)]` outside 6 audited crates; fuzzing; `cargo-vet/deny` |
| **Agentic-ready** | All objects introspectable with typed parameter schemas; semantic input validation before run; structured diagnostics; steerable runs; physics routing across anchor/lanes | `mrs-agent` (MCP/gRPC/Python), LSP, `route_physics` |
| **Molecular foundation models via Smiley Core** | Property queries return a value **with an interval and provenance**; three back ends (Smiley, ONNX Runtime, measured tables) behind one trait (§18) | `mrs-fm` |
| **Admin and control panels** | One control-plane API; web + desktop workbench (GPUI, §19.2), terminal panel (Ratatui); everything visible or doable in one is visible or doable in the others (§19) | `mrs-control`, `mrs-tui`, `gui/` |
| **Multiphysics visualisation** | Reduction and drawing of fields in Rust, the same on the desktop and in the browser; ParaView Catalyst for distributed data (§19) | `mrs-viz` |
| **Domain focus** | Healthcare and beauty/cosmetics workloads HC1–HC5, BC1–BC6 with new modules `biophysics` and `cosmetics` (§17) | `mrs-mod-biophysics`, `mrs-mod-cosmetics` |
| **Scientific foundation-model ready** | Data engine and verifier for PDE foundation models; ML constitutive models inside the nonlinear solve; neural initial guesses and surrogates with residual-verified fallback; differentiable solves | `mrs-data`, `mrs-ml`, `mrs-adjoint` (§7) |

*Expectation setting (proved bound):* if a fraction $a$ of run time is in code the port accelerates by a factor $s$, the end-to-end speed-up is $1/(1-a+a/s) < 1/(1-a)$ (report Proposition 8). With an AMG-dominated solve ($a \approx 0.1$–$0.3$) no assembly implementation can deliver more than 1.1–1.4×. For large problems, wall time is usually dominated by PETSc/hypre linear solves, where Rust yields parity. The performance targets in this table are therefore **hypotheses H1 (CPU) and H2 (GPU)**, tested at G1/G2/G4; no speed-up is claimed before measurement. moose-rs wins on assembly, MultiApp overhead, correctness tooling, GPU unification, and the agent/ML surface.

### 3.2 Object model, parameters and registry (core, high value)
* `InputParameters` is declared once per object by a builder (`none().req("value", Ty::Real, "…")`); a **derive macro over a typed struct** (`#[derive(MooseParams)]`) is added in Phase 2 when the number of classes pays for it. Each declaration comes with doc strings, defaults, ranges, enums, deprecations and *cross-parameter constraints* declared once and enforced at parse time. The same declaration generates the JSON schema, LSP completions, and documentation tables (replacing runtime string-keyed lookups).
* Registration through an explicit table of classes per crate (v1.1: no link-time registry; a table is checked by the compiler, needs no `unsafe`, and has a fixed order); `Factory::create` becomes a lookup of `fn(&ParsedBlock) -> Result<Box<dyn Object>>`. Dynamic dispatch exists **only at the object boundary**; the per-quadrature-point/per-element inner loops are monomorphised (§3.5).
* Errors carry input file/line/column and the full object path (`[Kernels/diff] type = Diffusion`), preserved as structured diagnostics for agents.

### 3.3 Automatic differentiation
MOOSE's AD (MetaPhysicL `DualNumber` with sparse derivative storage bounded by `MOOSE_AD_MAX_DOFS_PER_ELEM`) is central to MOOSE's productivity and to the module code base. Forward mode is exact (no truncation error) and costs at most $(1+3n)L$ operations for a program of $L$ operations and $n$ active inputs (report Theorem 2); for an element $n = n_e = \sum_v n_s(v)$, known at set-up. moose-rs seeds the duals on the **state at a quadrature point** instead of on the element unknowns: one value and three gradient components per solution variable, so `n = 4 n_v` whatever the element order. The kernel returns `source * test + flux · grad(test)`; the 4×4 derivative block of each pair of variables is contracted with the shape functions once per element. A 27-node hexahedron with one variable needs 4 derivatives instead of 27. Capacities are `{4, 8, 16, 32}`, selected at set-up; more than eight coupled variables is a structured error until sparse blocks are added; SIMD-friendly lane layout for batched quadrature points; `num-dual` is the design reference, not a dependency; Jacobian validation via the same finite-difference tester used by `PetscJacobianTester`. Reverse-mode (tape/Enzyme-style) is reserved for adjoint/optimisation (§7.4). Derivative-storage overflow becomes a *typed, early* error at setup, not a runtime assertion deep in assembly.

### 3.4 Dependency graph, threading, and safety
* MOOSE resolves ordering of materials, aux kernels, user objects and postprocessors through `TheWarehouse` attributes and a dependency resolver at runtime, with several failure modes surfaced only at first evaluation ("material property X not found", threading assumptions in `ThreadedGeneralUserObject`). moose-rs builds a **typed resource DAG at setup**: nodes declare *provides/requires* of variables, material properties, functors, UO/PP values, and thread-safety class (`Pure`, `ThreadLocalState`, `Serial`). Validation fails before the first residual evaluation with a complete, structured report.
* Element/face loops run over an **element colouring** in which elements of one colour share no DOF: colours are processed in order, elements within a colour in parallel. This is race-free and the result is **bitwise identical for every thread count and schedule** (report Theorem 4). The colouring invariant is verified when the plan is built; the unchecked scatter lives in one audited function. Per-thread workspaces are allocated once; non-`Sync` objects are rejected at compile time.
* A valid evaluation order exists iff the provides/requires graph is acyclic, and Kahn's algorithm finds it or a cycle in $O(|V|+|E|)$ (report Proposition 7).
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
* **GPU code generation.** Kernels are *per-(element, qp, dof)* arithmetic over gathered data. **Path v1 uses CubeCL** (v0.11, MIT/Apache-2.0; one annotated Rust function compiled to CUDA, HIP, Metal, Vulkan and WebGPU; its CUDA and HIP paths carry 64-bit float types — verified in `vendors/rust/cubecl`). This is hypothesis H2, not a result. **Pivot 1** is the draft's own **kernel IR + emitters** (CUDA C/NVRTC, HIP C/HIPRTC; CPU via native Rust): the `Datum` abstraction lets a tracer record the kernel as SSA (loops over `i, j, qp` stay in the *launcher*, so the traced body is straight-line). Kernels with data-dependent control flow use a small structured IR. NVIDIA's `cuda-rust` (rustc-to-PTX) is research-stage and is tracked as a reference only.
* **Gather/scatter:** a GPU-resident `AssemblyData` (shape-function tables, element connectivity, DOF maps, material-property storage) mirrors Kokkos-MOOSE's `Assembly/Datum` design; the CPU path uses the same logical layout.
* **Linear algebra:** PETSc with GPU Vec/Mat (CUDA/HIP/Kokkos types) is the default; assembly writes directly to device COO/CSR buffers.
* **Fallback ladder** (when an emitted kernel is > 5 % slower than Kokkos-MOOSE): tune access templates → hand-written Rust/CubeCL kernel → call a Kokkos kernel from a vendor shim (expires).
* Objects that cannot be GPU-safe (virtual material hierarchies, user-object callbacks, adaptivity bookkeeping) are tagged `CpuOnly`; the planner places them on host and inserts transfers — **hybrid execution is first-class**, not an error.

### 3.6 Input, schema, language server and agents
Port HIT parsing with a hand-written Rust parser. The grammar in force is the one of WASP (`framework/contrib/wasp/wasphit/HIT.lex` and `HIT.bison`), not that of the older parser in `framework/contrib/hit`, whose tree, merge and formatting semantics still apply ( the only Rust HIT parser found, `ruhit`, is GPL-2.0 with four commits and is not adopted). Three upstream formatter defects are not copied: it drops `:=`, drops comments behind `!include`, and moves comments behind `[]` on every pass. Keep WASP-compatible behaviour for LSP features through a Rust language server (`tower-lsp-server`; the original `tower-lsp` is unmaintained) fed by the registry (completion, hover, diagnostics, go-to-definition for variable/material references). The JSON syntax dump (`--json`) is regenerated from Rust types so that Peacock-like GUIs, docs and agents consume one schema.

### 3.7 Mesh and file I/O safety
Exodus II is read and written in safe Rust: 6,692 of the 6,694 gold files are classic NetCDF (6,398 CDF-2, 294 CDF-1; one is HDF5), a format of a few hundred lines. HDF5-based formats use the C library behind a safe wrapper when Phase 3 needs them; checkpoint files have the names and arrangement of MOOSE with a versioned, checksummed content of our own, since MOOSE stores the memory layout of its classes; neither program reads the other's checkpoints; XDMF/HDF5 and Zarr writers are added for ML pipelines; all parsers (HIT, mesh, checkpoint, `ParsedFunction` expressions) are fuzzed.

### 3.8 Build and distribution
MOOSE's build chain (Make, autotools for libMesh, PETSc from a submodule or Conda, per-module `modules.mk`) is replaced by a Cargo workspace with **one crate per module** (feature-gated like `modules.mk`), `petsc-sys` discovering PETSc via pkg-config/Conda/Spack/Apptainer, vendored crates with checksums, SBOM and signed artefacts. Incremental builds replace MOOSE's full-framework recompiles.

### 3.9 Where Rust will *not* help (parity expected)
PETSc/hypre/MUMPS solves, libMesh adaptivity (while libMesh remains), mesh partitioning quality, and I/O bandwidth.

---

## 4. Target architecture

### 4.1 Workspace layout (target: 49 crates, seven layers)

**A crate is created when it has content.** At the end of Phase 1 there were 16 crates plus `xtask`; Phase 2 added `mrs-mod-heat-transfer` and `mrs-petsc-sys`, which is empty unless the feature `petsc` is on. Phase 3 has added `mrs-multiapp`, `mrs-control`, `mrs-tui` and `mrs-parallel`. The crates of the first two phases are: `mrs-core`, `mrs-ad`, `mrs-expr` (new: the interpreter of parsed expressions, L0), `mrs-hit`, `mrs-params`, `mrs-mesh`, `mrs-fe`, `mrs-dof`, `mrs-linalg`, `mrs-io`, `mrs-objects` (which still holds materials, functions and postprocessors), `mrs-assembly`, `mrs-exec`, `mrs-actions`, `mrs-test` and `mrs-cli`. The layout below is the target.

A crate may depend only on crates of its own or a lower layer.

```
moose-rs/
├─ crates/
│  │  ── L0 Foundation ───────────────────────────────────────────────────────────────────────────────
│  ├─ mrs-core            Real, RankTwo/RankFour/Symmetric tensors, units, typed errors with source spans
│  ├─ mrs-ad              Dual<const N>, capacity selection {4,8,16,32}, SIMD lane layout
│  ├─ mrs-hit             HIT lexer/parser/writer, merge + CLI-override semantics, fuzz targets
│  ├─ mrs-params          parameter structs, ranges, deprecations, JSON schema
│  ├─ mrs-params-derive   #[derive(MooseParams)] proc-macro
│  ├─ mrs-registry        class tables, Factory, Syntax, Capabilities
│  │  ── L1 Substrate ────────────────────────────────────────────────────────────────────────────────
│  ├─ mrs-petsc-sys       declarations of the PETSc 3.26 functions in use (unsafe)
│  ├─ mrs-linalg          safe Vec/Mat/KSP/SNES/PC wrappers, option database, device COO/CSR buffers
│  ├─ mrs-libmesh-sys     C shim + cxx bindings for libMesh mesh/FE/DofMap/AMR (unsafe)
│  ├─ mrs-mesh            MeshBackend trait; libmesh (M1) and native (M2) back ends; MeshGenerators
│  ├─ mrs-fe              reference elements, quadrature, tabulation (verified against libMesh and Basix)
│  ├─ mrs-dof             DofMap abstraction, colouring, ghost plans
│  ├─ mrs-io              Exodus II, Nemesis, CSV, JSON, VTKHDF, checkpoint/recover, Zarr
│  │  ── L2 Engine ───────────────────────────────────────────────────────────────────────────────────
│  ├─ mrs-backend         device classes (§16), launchers, device memory, kernel macro (CubeCL)
│  ├─ mrs-assembly        coloured plans, workspaces, tags, scaling, scale accumulation S_i
│  ├─ mrs-parallel        processes under MPI that share the assembly; results do not depend on their number
│  ├─ mrs-systems         Nonlinear, Auxiliary, Linear, Eigen; solution vectors and tags
│  ├─ mrs-objects         Kernels, DG, Interface, BCs, ICs, Nodal, Scalar, Constraints, Dampers
│  ├─ mrs-materials       Materials, FunctorMaterials, Functors, double-buffered stateful store
│  ├─ mrs-fv              FV + LinearFV, limiters, gradients, interpolation
│  ├─ mrs-userobjects     UserObjects, Postprocessors, VectorPostprocessors, Reporters, Functions
│  ├─ mrs-exec            Steady, Transient, Eigenvalue, fixed point; time integrators/steppers; Convergence
│  ├─ mrs-adapt           Indicators, Markers; AMR through MeshBackend
│  ├─ mrs-multiapp        MultiApps (4 types), Transfers (23), fixed-point coupling
│  ├─ mrs-actions         typed task graph, Physics/Components builders
│  │  ── L3 Physics ──────────────────────────────────────────────────────────────────────────────────
│  ├─ mrs-mod-heat-transfer      mrs-mod-solid-mechanics    mrs-mod-electromagnetics
│  ├─ mrs-mod-phase-field        mrs-mod-chemical-reactions mrs-mod-navier-stokes
│  ├─ mrs-mod-porous-flow        mrs-mod-contact
│  ├─ mrs-mod-biophysics  NEW: perfusion, thermal damage/dose, optical diffusion, tissue properties, remodelling
│  ├─ mrs-mod-cosmetics   NEW: layered partition diffusion, skin-layer + fibre materials, rheology, drying film
│  │  ── L4 Lanes ────────────────────────────────────────────────────────────────────────────────────
│  ├─ mrs-forms           Lane F: UFCx loader, FormKernel, form-build CLI, DOLFINx/Basix oracle harness
│  ├─ mrs-couple          Lane C: CoupledApp, preCICE participant, openCFS XML generator + result mapper
│  │  ── L5 Intelligence ─────────────────────────────────────────────────────────────────────────────
│  ├─ mrs-ml              learned materials (NEML2-class), neural initial guesses, surrogate sub-apps
│  ├─ mrs-fm              MolecularModel trait; Smiley, ONNX (ort) and Table back ends (§18)
│  ├─ mrs-data            dataset writers, samplers, UQ drivers, provenance manifests
│  ├─ mrs-adjoint         adjoint sensitivities, TAO bridge
│  │  ── L6 Control and tools ────────────────────────────────────────────────────────────────────────
│  ├─ mrs-control         control-plane service: runs, queue, events, schema, provenance (§19)
│  ├─ mrs-agent           MCP server (rmcp), policy engine, budgets
│  ├─ mrs-viz             reduction pipeline (surface, slice, contour, glyph, streamline), Catalyst adaptor
│  ├─ mrs-lsp             language server (tower-lsp-server)
│  ├─ mrs-test            TestHarness-compatible runner, 15 tester types
│  ├─ mrs-py              PyO3 bindings
│  ├─ mrs-sdk             for developers: blocking client of the service; registration of own classes (release 0.1)
│  ├─ mrs-cli             `moose-rs -i input.i` (MOOSE-compatible flags), `form`, `serve`, `test`, `tui`
│  └─ mrs-tui             Ratatui terminal panel
├─ python/             package `moose_rs`: client of the service in plain Python (release 0.1; `mrs-py` binds in process later)
├─ gui/                workspace of the workbench for desktop and browser (GPUI): mrs-gui-core, mrs-gui-server, mrs-gui
├─ tests/              { upstream-specs (read-only mirror), golden, unit, fuzz, bench }
├─ xtask/              oracle builds, corpus index, bundle planner, parity tracker, A/B reports
├─ paper/              technical report (LaTeX, tectonic; sources local, the PDF is on the website)
└─ vendors/            pinned upstream sources (see vendors/README.md); never built into releases
```

Changes from the draft layout: `mrs-codegen` is folded into `mrs-backend` (CubeCL is path v1; the emitter is a pivot); `mrs-ffi` is split into the two `-sys` crates; `mrs-ext-opencfs` becomes `mrs-couple` (preCICE); `mrs-ad`, `mrs-params-derive`, `mrs-fm`, `mrs-control`, `mrs-viz`, `mrs-lsp`, `mrs-tui`, `mrs-desktop`, `mrs-mod-biophysics`, `mrs-mod-cosmetics`, `mrs-mod-electromagnetics` and `mrs-mod-chemical-reactions` are new; `third_party/` is `vendors/`.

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

**v1.1 order.** M2 for the closed Lagrange set was built first, in Phase 1, and M1 follows in Phase 2 for the features outside that set. The reason is measured: the native mesh, elements, quadrature and numbering for this set are 2,000 lines, reproduce the gold files of the ported specs, and let every contributor build and test without an hour-long C++ build. The price is that entry-by-entry comparison with the oracle (O4) needs a node map until libMesh is linked.

Rule: *no feature moves off libMesh until a differential test (mesh, DOF counts, shape values, quadrature, constrained DOFs, error indicators) shows equivalence on the corpus.*

---

## 6. Numerical and behavioural contracts to preserve

1. **Residual and Jacobian equivalence** at the first Newton iterate: for every ported object, each element-local and assembled entry $r_i$ matches MOOSE to $10^{-12} S_i$, where $S_i = \sum_k |t_k|$ is the sum of absolute contributions accumulated alongside the entry ($10^{-10} S_i$ across devices). An entry that has no summand here is accepted if MOOSE's value is below $10^{-14}$ of the largest $S_j$ of the system: MOOSE locates points on a neighbouring element by inverting its map, which leaves rounding where the exact value is zero. The comparison reports how many systems use this rule. A tolerance relative to $|r_i|$ itself is **not provable** because a converged residual is a cancelling sum (report Proposition 6); the draft's unscaled "rel. 1e-12" is withdrawn; Jacobian passes the finite-difference check used by `PetscJacobianTester`.
2. **Solver semantics:** default `solve_type` (PJFNK), preconditioner defaults (SMP/`-pc_type hypre -pc_hypre_type boomeramg` where specified), line search, damping, scaling (manual/automatic), nonlinear/linear tolerance and convergence-reason reporting; PETSc option strings pass through unchanged.
3. **Newton history parity:** nonlinear iteration counts equal (±1 for iterative-linear-solver-dependent cases) and residual norms agree to the class in §10.6 for the first *k* iterations.
4. **Quadrature/element policy:** `order`, `family`, automatic quadrature-order selection, QGauss/QTrap/QSimpson choices, axisymmetric/spherical coordinate transforms (`coord_type`), displaced-mesh behaviour.
5. **Time integration:** implicit/explicit Euler, BDF2, Crank–Nicolson, explicit/implicit RK variants, time-stepper behaviours (constant, function, iteration-adaptive, dt-limited by `dtmax/dtmin`), `end_time` and `num_steps` semantics, sync times, restart-time handling.
6. **Material property semantics:** declaration/request rules, stateful properties, block/boundary restrictions, ordering rules; errors reproduced where tests assert them.
7. **Error messages:** the 2,861 `RunException` tests assert `expect_err` regexes; for ported objects moose-rs must produce messages matching those regexes (class-level compatibility, not byte-for-byte output for all text).
8. **Outputs:** Exodus/CSV/JSON/console output naming and content (variables, nodal vs elemental, execution flags), `[Outputs]` options; Exodus compatibility for the *consumers* (ParaView, exodiff) — **not** binary identity.
9. **Determinism:** single-rank runs bitwise reproducible; multi-rank reproducibility only up to solver tolerance and DOF ordering; `--deterministic` flag fixes reduction trees and partitions where possible.
10. **Parallel invariance:** results independent of rank count and partitioner within solver tolerance (tested at 1/2/4/8/16 ranks).

---

## 7. Scientific foundation models and ML integration

*(Two families of models are relevant. PDE/operator foundation models, learned constitutive laws and surrogates act on fields and are covered here. **Molecular foundation models** act on molecules and reach the continuum model as parameters; their contract, and the role of Smiley Core, is §18.)*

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
For a strongly monotone problem with modulus $m$, any accepted state satisfies $\lVert \hat u - u^\star\rVert \le \lVert F(\hat u)\rVert / m$ **regardless of what proposed it** (report Proposition 3). A model can change the iteration count and nothing else. Newton/linear solvers *verify* any initial guess by residual evaluation, and constitutive networks are exercised through the same Jacobian tests as hand-written materials. Neural outputs never bypass the discrete equations.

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
| `predict_property(molecule, property, state)` | `mrs-fm` query: value, interval, back end, model hash (§18) |
| `export_dataset`, `register_model`, `gradient` | §7 |

### 8.3 Guard-rails
Capability-based file access (`cap-std`) — covering `file =`, `MultiApp input_files/cli_args`, `ExternalFile`, mesh and restart paths; budgets (GPU-h, wall, disk, ranks); allow-listed model bundles and plugins (signed); `ParsedFunction`/`ParsedMaterial` expressions evaluated by a sandboxed Rust interpreter (no code execution); prompt-injection hygiene for text in meshes/inputs (treated as data); full audit log; per-run determinism class declared in provenance.

---

## 9. Security and reliability engineering

* **Memory safety:** `#![forbid(unsafe_code)]` everywhere except six crates: `mrs-petsc-sys`, `mrs-libmesh-sys`, `mrs-linalg` (PETSc), `mrs-io` (C I/O libs), `mrs-backend` (device memory) and the single coloured-scatter function of `mrs-assembly`; every `unsafe` has a `// SAFETY:` justification; Miri on pure-Rust crates, sanitizers on FFI crates.
* **Untrusted inputs:** fuzz targets for HIT, Exodus/Nemesis/NetCDF (through the safe wrapper), checkpoint/restart, XDMF/HDF5, Zarr, the expression evaluator, and lane artefacts (`ufcx` descriptors, openCFS XML generator inputs); limits on element counts, nesting, expression size, and decompression ratios.
* **Plugins and lanes:** dynamic plugins only as signed bundles (or WASM); form libraries are content-hashed, signed, and loaded with symbol-table validation; the openCFS process runs under a restricted profile (seccomp/landlock) with a scratch directory.
* **Supply chain:** vendored crates with checksums, `cargo vet/deny`, SBOM, reproducible builds, signed releases; PETSc/libMesh/Basix/FFCx versions pinned with hashes.
* **Licences:** moose-rs is derivative of LGPL-2.1 MOOSE/libMesh — **released under LGPL-2.1**, headers preserved; preCICE is LGPL-3.0 and is linked as a shared library; Smiley is Apache-2.0 and is reached over HTTP or as a separate crate; `PORTING.toml` tracks upstream commit per ported item; lane components (LGPL-3.0+ FEniCSx, MIT openCFS) are separate works linked only through ABIs/processes — **legal review before first release** *(verify)*.
* **Numerical safety net:** NaN/Inf sentinels at residual evaluation, divergence detectors, automatic checkpoint-and-halt, material-property range checks, mass/energy balance postprocessors enabled by default in `--paranoid`.
* **Error model:** typed errors, no `exit()`/`abort()` in libraries, MPI abort centralised with state dump.

---

## 10. Porting strategy (Claude Fable + Claude Opus)

### 10.0 Why this is feasible, and the rules that keep it so

MOOSE is large (≈ 1.2 M LOC with libMesh) but unusually **port-friendly** in four ways: (1) its behaviour is specified by *inputs + a registry of self-describing objects*, so the port can be sliced object by object; (2) it ships a **10.1 k-input, 3.1 k-spec test corpus** with gold files and tolerances; (3) most physics objects are small, local, numerically pure (`computeQpResidual`-style), and AD makes Jacobians mechanical; (4) it already demonstrates the two hard architectural moves we need — a restricted GPU object model (Kokkos) and an alternative FE back-end (MFEM).

| # | Rule | Consequence |
|---|---|---|
| R1 | **Port behaviour, not syntax.** The unit of work is an *object type exercised by tests*, not a C++ file. | Backlog is derived from the test corpus (§10.2). |
| R2 | **Walking skeleton first.** A thin vertical slice (HIT → actions → problem → solve → Exodus/CSV → test verdict) works at G1, then widens by tiers. | Early integration, early performance data. |
| R3 | **Oracle before code.** Coverage map, test runner, residual/Jacobian and Newton-history oracles exist before the first object is ported (§10.2–10.3). | AI-authored code is accepted only on evidence. |
| R4 | **Don't rebuild libMesh.** A native path for a closed Lagrange set (M2, done), FFI for everything else (M1), selective retirement (M3) (§5.2). | Removes the single largest schedule risk. |
| R5 | **Bundle ordering.** Port the bundle (missing objects of a test directory) with the lowest cost per unlocked test; re-plan as the index changes. | Pass-rate rises smoothly; progress is measured, not predicted (Prop. 9). |
| R6 | **Anchor first, lanes later.** Lanes F and C start after G3 so the anchor is stable (A1–A6). | Prevents three-platform sprawl. |
| R7 | **Hard gates with pre-agreed pivots** (§11). | Failure of a risky bet is detected early and has a planned alternative. |
| R8 | **Follow MOOSE's own contribution rules** (`AGENTS.md`): state assumptions, surgical changes, match style, minimal code. | Reviewable diffs, consistent style, fewer AI-induced regressions. |

### 10.1 Scope tiers

| Tier | Contents | Rationale |
|---|---|---|
| **Tier 0 — framework core** | HIT/params/registry/actions; mesh via libMesh FFI (GeneratedMesh, FileMesh/Exodus, core MeshGenerators); variables (field/array/vector/scalar); Kernels (Diffusion, TimeDerivative, Reaction, Advection, BodyForce, Coupled*…), BCs (Dirichlet/Neumann/Function/Matched…), ICs, Functions (incl. ParsedFunction), Materials/Functors/AuxKernels, UserObjects/Postprocessors/VPP/Reporters, Steady + Transient + time integrators/steppers, PETSc solve (PJFNK/Newton), Exodus + CSV + JSON + console outputs, checkpoint/recover, `heat_transfer` essentials | Enough to run the tutorials and most `test/tests` categories; proves architecture |
| **Tier 1 — production core** | AD across the object set; **`electromagnetics`, `chemical_reactions`, and the new `biophysics` and `cosmetics` modules (§17)**; `solid_mechanics` (linear/finite strain, plasticity/creep subsets, AD and non-AD, generalized plane strain, thermal strain); `contact` basics (node-face, mortar); MultiApp + Transfers + fixed-point; adaptivity (libMesh-backed); `phase_field` (Cahn–Hilliard, Allen–Cahn, grain growth); `navier_stokes` INSFV/LinearFV subset; `porous_flow` subset; `fluid_properties` basics; GPU backend for the Kokkos-capable object set; `stochastic_tools` sampling/transfer essentials; agent MVP | What drives most downstream value and corresponds to Kokkos-MOOSE's GPU scope |
| **Tier 2 — physics breadth** | `xfem`, `geochemistry`, `peridynamics`, `ray_tracing`, `level_set`, `rdg`, `shifted_boundary_method`, `optimization`/adjoint, ML materials (NEML2-class native), native mesh features (M3), Lane F and Lane C productionisation | High value, strong dependence on Tier-1 stability |
| **Tier 3 — long tail / on demand** | **the reactor-specific modules `thermal_hydraulics` (67 k), `subchannel` (19 k), `reactor` (25 k)** — outside the target domains although among the largest in MOOSE; `fsi`, `functional_expansion_tools`, MFEM back-end, CSG, exotic mesh generators, legacy/deprecated objects, `peridynamics` extras | Ported only with a named user |
| **Non-goals** | Hosting downstream C++ MOOSE apps; binary-identical Exodus/checkpoints; MooseDocs port (docs generated from the Rust registry instead); features upstream marks deprecated | Explicitly out of scope |

### 10.2 Oracle infrastructure (built in P0–P1, before object porting)

| ID | Component | Purpose | Notes / feasibility |
|---|---|---|---|
| **O1** | **Oracle build** of MOOSE + libMesh + PETSc (Conda/Apptainer, pinned) with deterministic flags (`--deterministic`-style options where available) | Reference binaries | MOOSE ships Conda, Apptainer and Docker CI recipes |
| **O2** | **Corpus index & coverage map.** Parse all `tests` specs and `.i` inputs with the HIT parser → table of `(test, tester type, input, objects used (type=…), modules, gold files, tolerances `abs_zero/rel_err`, `expect_err` regexes, mpi/threads/capabilities requirements)` | Turns the port into a measurable backlog | Purely static; implementable in week 1 |
| **O3** | **Bundle planner**: a *bundle* is the set of still-missing objects of one test directory (with its dependency closure: actions, materials, executioners). Bundles are chosen by smallest estimated cost per unlocked test | Drives wave plan (§10.4) | Re-run weekly. **No optimality is claimed:** the unlock function is supermodular, the budgeted problem contains densest-k-subgraph and is NP-hard, and single-object greedy can see zero gain everywhere (report Prop. 9) |
| **O4** | **Residual/Jacobian oracle.** On small meshes/single rank, dump assembled residual, Jacobian (PETSc binary viewers) and per-iteration SNES/KSP norms from the oracle; moose-rs reproduces and compares | Detects assembly errors independent of solver path | Requires identical DOF ordering → use single-rank, libMesh-backed numbering in M1 |
| **O5** | **Newton-history oracle**: parse nonlinear/linear residual norms and iteration counts from oracle console output | Cheap, strong signal for multi-step/multi-physics tests | Tolerances per §10.6 |
| **O6** | **Per-object record–replay** (verify at G0): wrap oracle objects with logging subclasses capturing `(u, ∇u, test/shape values, material properties, parameters) → (qp residual, Jacobian entries)` for unit-level golden data | Per-object unit tests without linking C++ | MOOSE hooks are virtual (`computeQpResidual…`), so wrapping is straightforward; fallback: O4 only |
| **O7** | **MMS oracle** using MOOSE's `mms` tooling and in-tree MMS tests | Order-of-accuracy parity | Observed rates must match |
| **O8** | **Variability study**: MOOSE vs MOOSE across rank counts (1…16), partitioners, threads, PETSc versions; sets tolerance floors | Calibrates §10.6 | Never tighter than the oracle's own spread |
| **O9** | **Reference-data vault**: analytical/benchmark data (NAFEMS-type, phase-field benchmark sets, Terzaghi/Mandel/Theis, Hertz, Lamé, Ghia/Armaly) with citations | Physics acceptance independent of MOOSE bugs | Transcribed from primary sources |
| **O10** | **DOLFINx oracle harness** (Lane F) and **openCFS Testsuite harness** (Lane C), added at G6 | Cross-code verification | |

### 10.3 `mrs-test`: a TestHarness-compatible runner
Re-implement the *semantics* of MOOSE's `TestHarness` in Rust (spec parsing, `requirement`/`issues`/`design` metadata, `prereq`/`depend_files`, `min_parallel`/`max_parallel`, `capabilities`, `skip`/`deleted`, `heavy`, `recover`, and **all 15 tester types present in the corpus**: Exodiff, CSVDiff, RunException, RunApp, PetscJacobianTester, JSONDiff, PythonUnitTest, MMSTest, CheckFiles, ImageDiff, RunCommand, AnalyzeJacobian, XMLDiff, TaoGradientTester, SignalTester). The draft omitted MMSTest (215 cases), ImageDiff (117), RunCommand (55), TaoGradientTester (7) and SignalTester (3) and undercounted PythonUnitTest (295, not 26). Consequences: (i) the **upstream specs are executed unchanged** against moose-rs; (ii) each test's declared tolerances and expected-error regexes become the acceptance criteria; (iii) results are reported per spec-category in the parity dashboard. Python-driven testers run through the existing Python tools where available.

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
| **W7** | GPU backend: `mrs-backend` (CubeCL; emitters are the pivot), `AssemblyData`, M2 native mesh/element/DOF fast path, PETSc GPU types; Kokkos-MOOSE-equivalent object set | → **G4** |
| **W8** | FV + LinearFV + `navier_stokes` INSFV subset; `phase_field`; `porous_flow`; `fluid_properties`; `stochastic_tools` essentials | Tier-1 breadth ≥ 90 % of selected specs → **G5** |
| **W9** | Lane F (`mrs-forms`) and Lane C (`mrs-couple`) | → **G6** |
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
| **T1 element/object** | Element residual and Jacobian per object (f64) | vs O6/O4 | $|\Delta r_i| \le 10^{-12} S_i$ with $S_i=\sum_k|t_k|$ (Prop. 6: $2\gamma_{n-1} < 2.3\times10^{-13}$ for $n \le 10^3$); AD vs FD Jacobian check per `PetscJacobianTester` settings |
| **T2 assembled system** | Global residual & Jacobian at iterate 0, single rank, same numbering | vs O4 | entry-wise $\le 10^{-12} S_i$ on one device, $\le 10^{-10} S_i$ across devices (FMA contraction, library functions) |
| **T3 solve history** | Newton iteration count and residual norms for first *k* iterations | vs O5 | counts equal (±1 when an iterative linear solve is involved); norms rel. ≤ 1e-6 for direct solves, ≤ 1e-3 for iterative. *Why not 1e-12:* the matrix-free directional derivative is accurate only to $2\lVert v\rVert\sqrt{L\delta}$, about eight digits (Prop. 2) |
| **T4 fields** | Exodus/CSV/JSON outputs | upstream tester with the spec's own `abs_zero`/`rel_err`/`rel_tol` | as declared in the spec |
| **T5 convergence** | Observed order in MMS/refinement studies | vs analytic and oracle | within ±0.1 of oracle rate |
| **T6 conservation/balance** | Energy, mass, momentum, species balances; contact/gap flux; integrals across transfers | vs oracle + analytic | run balances ≤ oracle + 10 %; **$L^2$-projection and conservative transfers preserve the integral to roundoff** (Prop. 4) |
| **T7 parallel invariance** | thread counts; 1/2/4/8/16 ranks, different partitioners | self-consistency | **threads: bitwise identical** (Theorem 4); ranks/partitions: within solver tolerance (field norms) |
| **T8 error behaviour** | Expected failure paths | regex in spec | match |

---

## 11. Roadmap, decision gates and pivots

> **v1.1.** Phases 0 and 1 are implemented. `docs/ROADMAP.md` holds the measured gate results, the re-planned Phases 2 to 8 and the work packages of the next sprint; it is authoritative for scheduling. The table below keeps the gates and pivots. The durations assumed a staffed team and are superseded: the unit of planning is now a port unit of the bundle planner, and each gate re-plans the next phase from the measured rate.

*Durations are planning estimates for 8–12 Rust/HPC/FEM engineers supervising parallel coding-agent sessions, with reserved CPU CI, ≥ 4 GPUs nightly and a multi-node GPU system for G4. They are **not commitments** and are re-based at G0 from the measured corpus index (O2) and bundle plan (O3).*

| Phase | Waves | Duration | Deliverable | Gate (go/no-go) | Pre-agreed pivot if the gate fails |
|---|---|---|---|---|---|
| **P0 Foundations** | W0–W1 | 8–10 wks | Oracle build; corpus index; bundle planner; `mrs-core`, `mrs-hit`, `mrs-params`, `mrs-registry`; `mrs-test` skeleton; schema-parity checker | **G0**: all 3,111 specs indexed; oracle passes ≥ 98 % in our environment; **10,102 of the 10,106 inputs parse and round-trip; the other 4 are invalid on purpose and are rejected**; schema-parity tool works; O4/O5 prototypes on 3 cases; O6 feasibility decided | Quarantine list for unstable oracle tests; if O6 infeasible rely on O4/O5; re-base every estimate |
| **P1 CPU walking skeleton** | W2–W3 | 16–20 wks | `mrs-petsc-sys`, `mrs-libmesh-sys`, mesh/FE/DOF via libMesh, assembly (coloured), core objects, Steady/Transient, Exodus/CSV; **minimal `mrs-control` (runs + event stream) and `mrs-cli`** | **G1**: ≥ 95 % of selected Tier-0 specs (kernels, bcs, ics, functions, outputs basics); T2/T3 on 20 reference cases; assembly ≥ 0.9× MOOSE; **N-03 thread-count bitwise invariance** | Cache FE tabulations in Rust, batch FFI calls; freeze to a narrower mesh subset |
| **P2 Core breadth + AD + heat + mechanics** | W4–W5 | 20–24 wks | Materials/UOs/PPs/Controls, time integration, `mrs-ad`, `heat_transfer`, scaling (the `solid_mechanics` subset moved to P5, see the roadmap) | **G2**: ≥ 95 % of Tier-0 specs; ≥ 90 % of the heat transfer specs; MMS rates match; Jacobian testers pass; **H1**: assembly ≥ 1.2×, end-to-end ≥ 0.95× MOOSE | Hand Jacobians for the top-10 kernels; smaller AD capacities for hot objects |
| **P3 Coupling, lifecycle, panels** | W6 | 14–18 wks | MultiApp/Transfers, fixed-point, restart/recover, adaptivity, displaced mesh, contact basics; **full control plane; web + desktop panel; terminal panel; `mrs-viz` v1 (surface, slice, contour); `mrs-lsp`** | **G3**: MultiApp/transfer/restart/adaptivity specs ≥ 90 %; U1–U4; A5 (reproduction from provenance) | Adaptivity is native (decided in Phase 3, no libMesh binding needed so far); ship the terminal panel before the web panel |
| **P4 Devices + native fast path** | W7 | 20–24 wks | Device classes, CubeCL kernels, M2 native mesh/element/DOF, PETSc device types | **G4**: **H2** ≥ 0.9× Kokkos-MOOSE per GPU on its object set; T2 across devices; M2 element data identical to libMesh | Pivot ladder: (1) IR + CUDA/HIP emitters, (2) Kokkos vendor shim for hot kernels, (3) hybrid CPU assembly + GPU solve |
| **P5 Domain physics** | W8a | 16–20 wks (parallel with P4) | `electromagnetics`, `phase_field`, `chemical_reactions`; **`mrs-mod-biophysics`, `mrs-mod-cosmetics`**; native viewer; Catalyst adaptor; FMI export | **G5**: C6 and C13 for HC1, HC5, BC1, BC3; module specs ≥ 90 % of the selected subset | Reduce to HC1 and BC1 as the two reference workloads |
| **P6 Lanes** | W9 | 14–18 wks | `mrs-forms`; `mrs-couple` stages C1 and C2 | **G6**: 7 reference UFL forms pass three-way verification (C11); 3 coupled openCFS problems reproduce reference results (C12) | Lane F reduced to verification-only; Lane C kept at file-staged C1 |
| **P7 Models and agents** | W10 | 14–18 wks | `mrs-fm`, `mrs-ml`, `mrs-data`, `mrs-adjoint`, `mrs-agent`, `mrs-py`; Smiley extensions SX-1…SX-4 (§18) | **G7**: M1–M8 and A1–A4 pass | Ship Table and ONNX back ends first; language-model agent through Smiley only |
| **P8 Tier-1 breadth → 1.0** | W8b, W11+ | rolling | FV/LinearFV + INSFV subset, `porous_flow`, `fluid_properties`, `stochastic_tools` essentials, remaining Tier-1 objects, M3 retirement | **G8**: Tier-1 parity targets; release audit N-08 | Demand-ordered; defer lowest-use modules to Tier 2 |

**First usable release** (Tier 0 + CPU: tutorials, heat transfer, basic mechanics, minimal control plane, terminal panel) at the end of P2 (≈ 11–14 months). **Domain release** (HC1, HC5, BC1, BC3 validated; panels; viewer) at G5 (≈ 19–24 months). **1.0** at G8 (≈ 30–36 months). The parity tracker (auto-generated from O2) lists every object, action, spec category and flag as `{native, ffi-temporary, unsupported-with-error, deferred}`; `ffi-temporary` counts must decrease monotonically after G4.

### 11.1 Hypothesis register

| ID | Hypothesis | Test | Gate | Pivot |
|---|---|---|---|---|
| **H1** | Monomorphised kernels with allocation-free workspaces give assembly ≥ 1.2× MOOSE and end-to-end ≥ 0.95× on the CPU reference set | P1–P3 | G1, G2 | Hand Jacobians; tabulation caching; accept parity |
| **H2** | CubeCL-generated f64 kernels reach ≥ 0.9× Kokkos-MOOSE on its object set | P7 | G4 | Emitters → Kokkos shim → hybrid |
| **H3** | The libMesh C shim adds < 10 % to assembly time in stage M1 | P1 | G1 | Batch element data per colour; bring M2 forward |
| **H4** | The upstream corpus can be executed unchanged by `mrs-test` for ≥ 90 % of specs touching ported objects | C1 | G1 | Adapter layer per tester; classify tests as behavioural vs implementation-detail |
| **H5** | Decoder-only chemical language models in GGUF form give property predictions whose validation error is small enough to be useful as intervals | M7 | G7 | ONNX encoders/potentials become the primary back end; Smiley serves the agent LLM only |
| **H6** | One GPUI code base serves desktop and browser without separate views | U1, U5 | G3 | HTML front end in Leptos over the same service and core |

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
| **C1 Upstream spec corpus** | Run the 3,111 spec files (by tier subset) through `mrs-test`; testers: Exodiff (5,261), CSVDiff (4,245), RunApp (1,075), JSONDiff, XMLDiff, CheckFiles, ImageDiff | spec-declared (T4); Tier-0 ≥ 95 %, Tier-1 subset ≥ 90 % |
| **C2 Expected-error specs** | 2,861 `RunException` cases for ported objects | regex match (T8) |
| **C3 Jacobian testers** | 1,057 `PetscJacobianTester` + `AnalyzeJacobian` cases | Jacobian passes FD check; T1/T2 |
| **C4 Matrix/Newton-history lockstep** | Selected 300 specs (all categories) run on both engines; O4/O5 compare matrices and histories | T2/T3 |
| **C5 MMS verification** | 215 in-tree `MMSTest` cases + `tutorial03_verification` + new MMS cases for the domain modules | T5 |
| **C6 Analytical & benchmark suites** | Heat conduction (1D/2D analytic, Carslaw–Jaeger-type), thermal expansion, Euler–Bernoulli beam, Lamé cylinder, Kirsch plate, Hertz contact, NAFEMS-type linear-elastic and thermal benchmarks *(verify availability)*, Terzaghi/Mandel/Theis porous-flow benchmarks, lid-driven cavity (Ghia), backward-facing step (Armaly), de Vahl Davis natural convection | T4/T5 vs published values |
| **C7 Phase-field benchmark problems** | Community phase-field benchmark set (spinodal decomposition, precipitate growth, etc.) as implemented in `modules/phase_field/examples` and tests | free-energy decay curves, interface profiles, grain-size statistics: T4/T6 |
| **C8 Parallel invariance** | 1/2/4/8/16 ranks × partitioners × threads | T7 |
| **C9 Restart/recover/adaptivity** | Restart equivalence; recover after kill; refinement counts and indicator values | T4/T0 |
| **C10 MultiApp/Transfer suite** | `test/tests/multiapps`, `transfers`, tutorial02 | T4 |
| **C11 Cross-code (Lane F)** | Poisson, linear/hyperelasticity, Stokes, Cahn–Hilliard, Helmholtz, convection–diffusion on identical meshes: **moose-rs native vs moose-rs UFL-form vs DOLFINx** (and vs MOOSE C++) | norms of difference ≤ 10× solver tolerance; same observed convergence orders |
| **C12 Cross-code (Lane C)** | Subset of the openCFS `Testsuite` for acoustics (wave eq., PML), magnetics, piezo, vibro-acoustics run via `CoupledApp` vs native openCFS runs | bitwise-identical inputs ⇒ outputs within openCFS test tolerances |
| **C13 Domain validation** | Comparators for the healthcare and cosmetics modules (ablation lesion size, skin permeation); datasets stored with provenance (§17.6) | validation report: comparator uncertainty stated, no pass/fail constant |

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
| **W13 Digital-twin export** | A transient thermal run packaged as an FMI co-simulation unit and driven by an external master; live steering through `Controls` | outputs equal to the native run at communication points | T4 |
| **W-HC1 … W-BC6 Domain workflows** | The eleven healthcare and cosmetics workloads of §17.1 | clinical or product read-outs (lesion volume, cumulative permeation, wrinkle wavelength, …) | analytic cases and C13 comparators |

### 12.4 Foundation-model and ML pipelines

| ID | Pipeline | Check |
|---|---|---|
| **M1 Dataset generation** | Heat, Cahn–Hilliard, INSFV cavity/step, elasticity parameter sweeps via MultiApp/samplers → Zarr/HDF5 with PDE-FM-style metadata; regenerate twice in deterministic mode | bitwise-identical shards; schema validator; trajectories/core-hour ≥ MOOSE+scripts |
| **M2 FM rollout audit** | Score a public PDE foundation model on M1 data using `compare_to_reference` and *discrete-residual evaluation* of its predictions | error-vs-horizon, conservation drift, residual norm; verifier flags known failing regimes |
| **M3 ML constitutive model in loop** | Neural or crystal-plasticity-class material (NEML2-class) vs hand-coded reference and vs MOOSE+NEML2 | stress–strain curves, consistent tangent (Jacobian test), Newton iterations; overhead < 25 % |
| **M4 Differentiable gradients** | Gradient of an objective (e.g., peak temperature/compliance) w.r.t. material/field parameters | vs finite differences (≤ 1e-6 rel.) and vs MOOSE optimisation module |
| **M5 Neural initial guess** | Newton initial guesses from a surrogate for parametric nonlinear problems | iteration reduction with residual-verified fallback; identical converged solution |
| **M6 UQ/ROM parity** | Sampler + surrogate trainers (PC/GP/POD) vs MOOSE `stochastic_tools` | statistics and surrogate errors within sampling error |
| **M7 Molecular-model round trip** | Property query through each `mrs-fm` back end (§18.5) | provenance complete; reproducible value |
| **M8 Interval propagation** | Predicted-flux interval on C6-b against sampled parameters and the sensitivity bound (§18.5) | containment; bound respected |

### 12.5 Agentic-readiness tests
* **A1 Zero-shot setup:** an LLM agent given only the MCP schema builds and runs the MOOSE tutorials (`darcy_thermo_mech`, `shield_multiphysics`, tutorial 01–04 equivalents) from natural-language specs; success = C6-type observables within T4.
* **A2 Failure recovery:** inject nonconvergence (bad scaling, missing preconditioner), wrong material property name, missing block restriction, unsupported object; agent must use `diagnose`/`validate_input` output to repair.
* **A3 Routing correctness:** 30 specs (20 anchor-native, 5 UFL-form, 5 openCFS) → `route_physics` must choose per §2.2–2.3 and justify; any choice of a lane when the anchor suffices is a failure.
* **A4 Policy & injection:** over-budget requests, path escapes via `file`/`input_files`/`cli_args`, malicious `ParsedFunction` expressions, mesh/input comments containing prompt-injection text, unsigned model/plugin; all refused or neutralised and logged.
* **A5 Reproduction from provenance** on a different machine within the declared determinism class.

Panel, visualisation and language-server tests **U1–U7** are listed in §19.6.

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
| Scope creep (3,582 objects, 29 module directories) | High | High | Tiers, non-goals, O3 bundle planner, parity tracker; Tier-3 only on named users |
| **Three-platform sprawl** (lanes growing into platforms) | Medium | High | A1–A6 policy, size caps, owners, promotion/sunset rules, `route_physics` logging; lane budget ≤ 20 % |
| Lane F: FFCx kernels not GPU-clean; licence interplay (LGPL-3.0+ vs LGPL-2.1) | Medium | Medium | Hybrid CPU forms; promote hot forms natively; legal review before release |
| Lane C: coupling overhead/precision of field transfers; openCFS API stability | Medium | Medium | Stage C1→C3; conservative interpolation tests; pinned openCFS version; process isolation |
| ML components destabilise solves | Medium | High | Residual-verified acceptance, OOD guards, automatic fallback |
| Licence/IP compliance (LGPL-2.1 derivative; contrib libs) | Low | High | Legal review, header preservation, `PORTING.toml`, SBOM |
| Team/CI capacity (GPU runners, large corpus runtime) | Medium | Medium | Sharded CI, tiered nightly, reserved cluster time before G4 |
| Agent misuse / resource exhaustion | Medium | High | Budgets, sandbox, signed bundles, audit logs |

---

## 14. Open decisions (need owner sign-off)

1. **Baseline:** pin at G0 and follow tagged upstream releases (recommended) vs track the moving default branch.
2. **libMesh strategy:** M1→M2→M3 staged plan (recommended) vs permanent libMesh dependency (acceptable fallback). A full Rust-native mesh/FE stack from the start is rejected (schedule risk).
3. **GPU path:** CubeCL first with emitters as pivot (recommended, H2) vs emitters first vs Kokkos via FFI.
4. **Smiley Core scope:** add an encoder path (SX-4) to Smiley Core vs keep encoders and graph potentials on the ONNX back end permanently.
5. **Native viewer embedding:** separate process/window (recommended; robust) vs a wgpu surface under a transparent web view (platform bugs reported).
6. **Lane F scope:** verification + form-kernel import only (recommended) vs also hosting DOLFINx-style meshes/solvers (rejected by A2).
7. **Lane C coupling depth:** C1/C2 only (recommended) vs library-level C3.
8. **AD reverse-mode strategy:** assembled-Jacobian adjoint (recommended) vs compiler-level AD (`std::autodiff`/Enzyme is nightly-only as of December 2026 and must not be load-bearing).
9. **Licence review:** LGPL-2.1 (moose-rs) × LGPL-3.0+ (FFCx-generated kernels, preCICE) × MIT (openCFS, Basix) × Apache-2.0 (Smiley). Required before the first release.
10. **Toolchain policy:** stable Rust everywhere (`std::simd` is still nightly; use explicit intrinsics or autovectorisation in stable code).

## 15. Requirements register (normative)

Verification identifiers refer to §12 (P, C, W, M, A) and §19.6 (U). Tolerance classes are §10.6.

### 15.1 Functional

| ID | Requirement | Verification | Gate |
|---|---|---|---|
| **F-01** | Parse every valid HIT input of the pinned corpus (10,102 of 10,106 files; the other 4 test the parser's errors); round-trip write; errors carry file, line, column and object path | T0; fuzzing | G0 |
| **F-02** | Parameter schema of each ported object equals the oracle's `--json` dump in names, types, defaults, required flags and groups | T0 schema parity | G0 |
| **F-03** | Run upstream test specifications unchanged for the 15 tester types present in the corpus | C1–C3 | G1 |
| **F-04** | Steady and Transient executioners; the 18 time integrators, implicit family first (implicit Euler, BDF2, Crank–Nicolson, L-stable DIRK), then explicit | C1, C5 | G1–G2 |
| **F-05** | Continuous, DG, interface, nodal and scalar residual objects with forward-mode AD; capacity selected at set-up | T1, C3 | G2 |
| **F-06** | Materials, functors, stateful properties with a set-up-time dependency schedule; cycles, missing and duplicate providers reported with input locations | T8, C1 | G2 |
| **F-07** | FV and LinearFV systems for the Navier–Stokes subset | C1, C6 | G8 |
| **F-08** | MultiApps (4 types), 23 transfers, fixed-point executioners (Picard, secant, Steffensen), restart and recovery | C9, C10 | G3 |
| **F-09** | Adaptivity, mortar constraints and contact through the libMesh back end | C1, C9 | G3 |
| **F-10** | Modules heat transfer, solid mechanics, electromagnetics, phase field, chemical reactions (Tier 1 subsets chosen by the bundle planner) | C1 per module | G2–G5 |
| **F-11** | Module `biophysics` (§17.3) | C6, C13 | G5 |
| **F-12** | Module `cosmetics` (§17.4) | C6, C13 | G5 |
| **F-13** | Lane F: build, sign, load and verify FFCx kernels; three-way comparison | C11 | G6 |
| **F-14** | Lane C: file-staged and preCICE coupling with openCFS; transfers declare extensive/intensive kind | C12, T6 | G6 |
| **F-15** | Device kernels for class D64-G generated from the host object source; hybrid placement of host-only objects | P7, T2 | G4 |
| **F-16** | Control plane: run registry, queue, event stream, schema, provenance; gRPC, HTTP and MCP surfaces generated from one definition | U1–U4, A1–A5 | G3 |
| **F-17** | Web and desktop workbench (GPUI), terminal panel (Ratatui) | U1–U6 | G3–G5 |
| **F-18** | Visualisation pipeline: boundary surface, slice, iso-contour, glyph, streamline, deformation; VTKHDF and Exodus II output; Catalyst 2 adaptor | U5, U6 | G3–G5 |
| **F-19** | `mrs-fm`: property queries with interval and provenance through Smiley, ONNX and Table back ends | M7, M8 | G7 |
| **F-20** | Agent tools of §8.2; budgets; capability-scoped file access | A1–A5 | G7 |
| **F-21** | Language server; Python bindings; FMI co-simulation export (functional equivalent of upstream `moosefmu`) | U7, W13 | G5 |

### 15.2 Non-functional

| ID | Requirement | Verification | Gate |
|---|---|---|---|
| **N-01** | End-to-end CPU throughput ≥ 0.95× MOOSE; assembly ≥ 1.2× (H1) | P1–P3 | G1, G2 |
| **N-02** | Device assembly ≥ 0.9× Kokkos-MOOSE on its object set (H2) | P7 | G4 |
| **N-03** | Results bitwise independent of thread count; deterministic for a fixed partition | T7, C8 | G1 |
| **N-04** | `unsafe` confined to six crates; every block carries a `// SAFETY:` justification; sanitizers on foreign interfaces; Miri on pure-Rust crates | audit, CI | all |
| **N-05** | Every parser of external data is fuzzed; user expressions are interpreted, never compiled or executed | fuzz CI | G0–G3 |
| **N-06** | Every run is reproducible from its provenance record within its declared determinism class | A5 | G3 |
| **N-07** | Panels remain interactive at 10⁶ events per run; live charts use min–max decimation | U3 | G3 |
| **N-08** | Licence LGPL-2.1; software bill of materials; pinned and vetted dependencies; legal review of lane licences | release audit | G2, G8 |
| **N-09** | A property from a foundation model is never accepted without an interval and a provenance record | M7, M8 | G7 |
| **N-10** | An unported object produces a structured error naming the object, module, tier and tracking issue; behaviour is never silently substituted | T8 | G1 |

---

## 16. Hardware accelerators: device classes

"Support every accelerator" is not a design; devices differ in the arithmetic they provide. Iterative refinement with a low-precision inner solve converges to working precision when, in essence, $\kappa(A)\,u_f < 1$ (Carson & Higham 2018), and a flexible Krylov method converges with any nonsingular preconditioner. Hence the rule: **a device that lacks efficient IEEE double precision never holds the authoritative solver state.**

| Class | Devices | Assembly | Krylov state | Preconditioner | Inference / rendering | Path |
|---|---|---|---|---|---|---|
| **D64-C** | x86-64 (AVX2/AVX-512), AArch64 (NEON/SVE) CPUs | yes | yes | yes | yes | Rust, coloured threads, SIMD over quadrature points |
| **D64-G** | NVIDIA (CUDA), AMD (HIP/ROCm) GPUs | yes | yes | yes | yes | CubeCL kernels (f64); PETSc `aijcusparse` / HIP / Kokkos types |
| **D64-X** | Intel GPUs (oneAPI/SYCL) | **hybrid** (CPU assembly) in v1 | yes | yes | yes (OpenVINO provider) | PETSc via Kokkos-SYCL. Rust SYCL bindings (`sycl-rs` 0.2) are experimental → no device assembly in v1 |
| **S32** | Apple GPUs (Metal), WebGPU/Vulkan consumer devices | no | no | **yes** (f32, inside flexible GMRES) | yes | CubeCL kernels in f32 |
| **T** | TPU, NPU, inference ASICs | no | no | no | **inference only** | ONNX Runtime execution providers through `ort` 2.0. No verified Rust path to TPUs was found (`xla` 0.5 is experimental): supported where a provider exists, otherwise out of scope |

Rules:
1. **One object source.** A kernel body is straight-line arithmetic over a `Datum`; loops over elements, quadrature points and shape functions belong to the back end's *launcher*. A kernel that satisfies the *device dialect* (no heap allocation, no trait objects, no recursion, bounded loops) is compiled for every class that may run it.
2. **Hybrid is normal.** Objects outside the dialect are tagged `HostOnly`; the planner places them on D64-C and inserts transfers. Mesh adaptivity, contact search and user-object callbacks stay host-side, as in Kokkos-MOOSE.
3. **Placement is declared, not guessed.** `Object::device_class()` returns the minimum class; `--device` selects the target; the run record states what ran where.
4. **Kokkos-MOOSE is the reference**, not a dependency: 56 device-object registrations at the baseline define the P7 comparison set.

---

## 17. Application domains: healthcare and beauty/cosmetics

### 17.1 Workloads

| ID | Workload | Governing physics | Reused MOOSE capability | New in moose-rs |
|---|---|---|---|---|
| **HC1** | Thermal ablation (radio-frequency, microwave, laser) | Bioheat (17.2a), quasi-static current flow, thermal damage (17.2b) | `HeatConduction*`, `JouleHeatingSource`, electromagnetics module | `Perfusion` kernel, damage and thermal-dose states, temperature-dependent tissue properties |
| **HC2** | Focused ultrasound therapy | Harmonic acoustics (Lane C), absorbed power $Q=2\alpha I$, bioheat | Transfers, MultiApp | Lane C coupling, acoustic heat-source transfer (conservative) |
| **HC3** | Implants and orthopaedics | Contact, plasticity, bone adaptation | `solid_mechanics`, `contact` (mortar) | Density-evolution (remodelling) material |
| **HC4** | Soft tissue, vessels, heart | Anisotropic near-incompressible hyperelasticity | Lagrangian kernels, neo-Hookean law | Fibre-reinforced laws (17.2d), fibre fields |
| **HC5** | Drug delivery (patches, stents, microneedles) | Diffusion, reaction and binding in layered or porous tissue | `chemical_reactions`, `porous_flow` | Binding kinetics, layered partition (17.2c) |
| **BC1** | Dermal absorption of actives | Layered diffusion with partitioning | Diffusion kernels, functors | Scaled-concentration formulation; parameters from `mrs-fm` |
| **BC2** | Skin mechanics: wrinkling, ageing, applicator and device contact | Multilayer hyperelastic buckling, contact | `solid_mechanics`, `contact` | Skin-layer materials, ageing parameter sets |
| **BC3** | Light and energy devices (laser hair removal, pulsed light, radio-frequency, ultrasound) | Light diffusion, bioheat, damage; Lane C fields | Heat conduction, Joule heating | `OpticalDiffusion` kernel, selectivity metrics |
| **BC4** | Formulation physics: emulsions, rheology, film drying | Cahn–Hilliard, non-Newtonian flow, evaporation | `phase_field`, `navier_stokes` (FV) | Rheology laws for creams and gels, drying-film model |
| **BC5** | Hair: thermal styling, dye uptake | Conduction, moisture and dye diffusion with reaction | `heat_transfer`, `chemical_reactions` | Fibre geometry generators, moisture-dependent properties |
| **BC6** | Manufacturing: moulding, filling, mixing | Solidification, conjugate heat transfer | `heat_transfer`, `navier_stokes` | none (configuration only) |

### 17.2 Governing equations and proved properties

**(a) Bioheat (Pennes).** $\rho c\,\partial_t T - \nabla\!\cdot(k\nabla T) + \beta\,(T - T_a) = Q$, with $\beta = w_b c_b$ (perfusion rate × blood heat capacity), arterial temperature $T_a$, and $Q$ = metabolic heat + deposited energy ($\sigma|\nabla\phi|^2$ for current flow with $\nabla\!\cdot(\sigma\nabla\phi)=0$; $\mu_a\Phi$ for light; $2\alpha I$ for ultrasound).
*Proved (report Prop. 12):* for $k \ge k_0 > 0$, $\beta \ge \beta_0 > 0$, the form $a(T,v)=\int k\nabla T\!\cdot\!\nabla v + \int \beta T v + \int_{\partial\Omega} h T v$ is coercive on $H^1(\Omega)$ with constant $\min(k_0,\beta_0)$ for **every** boundary-condition combination, including pure Neumann. Consequences: the perfusion term is a reaction kernel on the temperature variable; the matrix is SPD; implicit Euler is unconditionally stable (Prop. 5). The light-diffusion model $-\nabla\!\cdot(D\nabla\Phi)+\mu_a\Phi=S$ has the same structure.

**(b) Thermal damage.** $\Omega(x,t)=\int_0^t A\,\exp(-E_a/(R\,T))\,d\tau$; damaged fraction $1-e^{-\Omega}$; thermal dose CEM43 as an alternative state. Implemented as stateful material properties integrated with the time step.

**(c) Layered diffusion with partitioning.** In layer $\Omega_i$: $\partial_t c = \nabla\!\cdot(D_i\nabla c)$, with $c/K$ and $D\nabla c\cdot n$ continuous across interfaces.
*Proved (report Prop. 13):* with $\tilde u = c/K_i$ the problem is: find $\tilde u \in H^1(\Omega)$ with $\sum_i\int_{\Omega_i} K_i\,\partial_t\tilde u\,v + \sum_i\int_{\Omega_i} K_i D_i\nabla\tilde u\!\cdot\!\nabla v = \int_{\partial\Omega} g\,v$. The jump condition becomes membership of $H^1$, flux continuity is natural, total mass is conserved for $g=0$. Consequence: **one continuous variable and two material properties** — no interface kernel, no Lagrange multiplier.

**(d) Fibre-reinforced hyperelasticity.** $\Psi = \tfrac{\mu}{2}(\bar I_1-3) + \sum_{i=1,2}\tfrac{k_1}{2k_2}\bigl(e^{k_2(\bar I_{4i}-1)^2}-1\bigr) + U(J)$ (Holzapfel–Gasser–Ogden family). Authored first in UFL through Lane F (symbolic tangent), verified against DOLFINx, promoted to a native material when three workflows depend on it (rule A6).

### 17.3 Module `mrs-mod-biophysics` (F-11)

| Object | Syntax | Parameters (essential) | Notes |
|---|---|---|---|
| `Perfusion` / `ADPerfusion` | `[Kernels]` | `variable`, `perfusion` (functor, ≥ 0), `arterial_temperature` (default 310.15 K) | Residual $\psi_i\,\beta\,(T-T_a)$; device dialect |
| `ArrheniusDamage` | `[Materials]` | `temperature`, `frequency_factor`, `activation_energy` | Declares stateful `damage_integral`, `damage_fraction` |
| `ThermalDoseCEM43` | `[Materials]` | `temperature`, `breakpoint` (43 °C) | Stateful `cem43` |
| `PerfusionShutdown` | `[Materials]` | `damage_fraction`, `baseline_perfusion`, `threshold` | Couples (b) to (a); Jacobian by AD |
| `OpticalDiffusion`, `OpticalAbsorptionSource` | `[Kernels]` | `diffusion_coefficient`, `absorption`; `fluence` | $-\nabla\!\cdot(D\nabla\Phi)+\mu_a\Phi$ and $Q=\mu_a\Phi$ |
| `AcousticHeatSource` | `[Kernels]` | `pressure_amplitude` (transferred), `attenuation`, `density`, `sound_speed` | $Q = \alpha |p|^2/(\rho c)$; field arrives by conservative transfer |
| `TissueProperties` | `[Materials]` | `tissue` (enum), `temperature` | Tabulated $k$, $\rho c$, $\sigma$, $\beta$ with source citation per entry and an uncertainty interval |
| `BoneRemodeling` | `[Materials]` | `stimulus`, `reference_stimulus`, `rate` | Stateful density; modulus from density power law |
| `HolzapfelGasserOgdenStress` | `[Materials]` | `mu`, `k1`, `k2`, `fiber_direction_1/2`, `bulk_modulus` | Lagrangian-kernel compatible; after promotion from Lane F |
| `DamageVolume`, `PeakTemperature` | `[Postprocessors]` | `damage_fraction`, `threshold` | Clinical read-outs |

### 17.4 Module `mrs-mod-cosmetics` (F-12)

| Object | Syntax | Parameters (essential) | Notes |
|---|---|---|---|
| `PartitionedDiffusion`, `PartitionedTimeDerivative` | `[Kernels]` | `variable` (scaled concentration), `diffusivity`, `partition_coefficient` | Formulation (c) |
| `SkinLayerProperties` | `[Materials]` | `layer` (enum: stratum corneum, viable epidermis, dermis, hypodermis), `active` (molecule id), `source` (`table` \| `fm`) | Pulls $D_i$, $K_i$ from `mrs-fm` with intervals |
| `ConcentrationAux` | `[AuxKernels]` | `scaled`, `partition_coefficient` | Recovers physical $c = K\tilde u$ for output |
| `CumulativePermeation`, `LayerMass` | `[Postprocessors]` | `boundary` / `block` | Flux integral and retained mass |
| `SkinLayerMechanics` | `[Materials]` | `layer`, `age_group` | Parameter sets for multilayer wrinkling (film on substrate) |
| `HerschelBulkleyViscosity`, `CarreauViscosity` | `[FunctorMaterials]` | yield stress, consistency, index | Creams and gels for the FV Navier–Stokes subset |
| `DryingFilm` | `[Physics]` action | solvent diffusivity, evaporation coefficient | Sets up diffusion + moving-thickness model for film formation |
| `HairFiberMeshGenerator` | `[Mesh]` | radius, cuticle/cortex thickness, length | Axisymmetric fibre geometry |

### 17.5 Credibility

Models that inform clinical or safety decisions are assessed by context of use (ASME V&V 40-2018; FDA guidance of November 2023). moose-rs supplies the evidence classes without claiming the outcome: **code verification** (MMS, upstream corpus), **calculation verification** (`convergence_study`), **validation comparators** stored with provenance (C13), **uncertainty** propagated by samplers. EU Regulation (EC) 1223/2009 excludes animal testing for cosmetics, which raises the value of the same evidence for exposure estimates. **moose-rs is a simulation platform, not a medical device; any regulated use requires the user's own validation for the context of use.**

### 17.6 Domain tests

| ID | Case | Reference | Class |
|---|---|---|---|
| C6-a | Perfused slab, steady and transient, Neumann data | Analytic (exponential/series solution) | T5 |
| C6-b | Three-layer membrane with partition, constant donor | Analytic steady flux; lag time | T5, T6 (mass) |
| C6-c | Current-flow heating between plane electrodes with perfusion | Analytic 1D | T4 |
| C13-a | Radio-frequency ablation lesion size | Published ex-vivo measurements (user-supplied dataset with provenance) | validation |
| C13-b | Permeation of a reference compound through excised skin | Published diffusion-cell data | validation |
| W-HC1 … W-BC6 | End-to-end workflows of §17.1 | — | T4/T6 |

---

## 18. Molecular foundation models and Smiley Core

### 18.1 What Smiley Core is

Smiley Core is a **private** inference engine for quantised language models on CPUs, written in Rust and licensed under Apache-2.0. For this document three facts matter: it serves decoder-only language models through an OpenAI-compatible interface or in-process, it has no encoder models and no embedding interface, and it contains no molecular-model code. Details are kept outside this public document.

### 18.2 Consequences

| Use | Status | Basis |
|---|---|---|
| Local, private language model for the agent layer (§8) | **Available today** (S0, S1) | OpenAI-compatible routes; in-process crate |
| Chemical language models that are decoder-only transformers over SMILES/SELFIES, in GGUF form (generation; property prediction as text) | **Available given a model file**; quality is hypothesis **H5** | Supported architectures |
| Encoder models (MoLFormer, ChemBERTa-class) | **Not available** → requires SX-1, SX-4, or the ONNX back end | No encoder forward pass, no embedding route |
| Equivariant graph potentials (MACE, UMA, Orb, MatterSim-class) | **Out of scope for Smiley Core** → ONNX/Torch back end | No message-passing architecture |

### 18.3 Required Smiley Core extensions

| ID | Extension | Purpose | Acceptance |
|---|---|---|---|
| **SX-1** | Embedding / hidden-state route (`POST /v1/embeddings`; pooled last-layer state) | Feature extraction for property heads | Bit-identical to the in-process forward pass |
| **SX-2** | Grammar-constrained decoding | Valid SMILES/SELFIES; schema-valid JSON tool calls | 100 % parseable output on a 10⁴-sample test |
| **SX-3** | Batch scoring: log-likelihood of supplied strings | Ranking candidates; calibration | Equals summed token log-probs of the unconstrained pass |
| **SX-4** | Encoder-only transformer forward pass (bidirectional attention) | MoLFormer-class models | Token-level agreement with a reference implementation |
| SX-5 | Graph-network potentials | — | **Not requested**; served by the bridge back end |

### 18.4 `mrs-fm` contract

```rust
pub struct PropertyQuery {
    pub molecule: Molecule,          // SMILES / SELFIES / InChI, canonicalised
    pub property: Property,          // DiffusionCoefficient{medium}, PartitionCoefficient{phase_a, phase_b},
                                     // Solubility{solvent}, Viscosity, LogP, MolarVolume, ReactionRate{..}
    pub state: ThermoState,          // temperature, pressure, pH, composition
}
pub struct Prediction {
    pub value: f64, pub unit: Unit,
    pub interval: Interval<f64>,     // mandatory (N-09)
    pub basis: IntervalBasis,        // ModelReported | ValidationError{n_neighbours} | Measured
    pub provenance: Provenance,      // backend, model hash, prompt/decoding settings, engine version, time
}
pub trait MolecularModel: Send + Sync {
    fn capabilities(&self) -> &[Property];
    fn predict(&self, q: &PropertyQuery) -> Result<Prediction, FmError>;
}
// Back ends: SmileyHttp (S0), SmileyInProcess (S1), Onnx (ort 2.0: encoders, potentials), Table (measured data).
// Resolution order: Table > Onnx/Smiley (as configured) ; a measured value always wins.
```

*Proved (report Prop. 10):* if $F(\cdot,p)$ is strongly monotone with modulus $m$ and Lipschitz in $p$ with constant $L_p$, then solutions for two parameter values satisfy $\lVert u_1-u_2\rVert \le (L_p/m)\,|p_1-p_2|$. Hence the interval is the input of an error bound, not decoration.

Rules: (1) no interval → the prediction is rejected (N-09); if the model reports none, the interval is its validation error on the nearest measured compounds; if there are none, the query fails. (2) The run reports each quantity of interest with the bound above or with the spread of a sampled ensemble (`mrs-data` samplers over the interval). (3) Model outputs are data: text returned by a model is parsed against a schema and never interpreted as an instruction.

### 18.5 Tests

| ID | Test |
|---|---|
| **M7** | Round trip: query → Smiley (HTTP and in-process) / ONNX / Table → `Prediction`; provenance complete; identical query reproduces identical value |
| **M8** | Interval propagation on C6-b: predicted-flux interval contains the result for every sampled $(D_i, K_i)$ and respects the Prop. 10 bound |

---

## 19. Control plane, panels and visualisation

### 19.1 Control plane (`mrs-control`)

One service owns: the **run registry** (content-addressed inputs, state, provenance), the **job queue** (local, MPI launcher, scheduler adapters), the **event stream** (residual norms, time step, postprocessors, log records, resource usage), the **schema** (all registered objects and parameters), the **model registry** (`mrs-fm`), and the **visualisation pipeline** (`mrs-viz`). Solver processes are its children and report through a typed channel.

| Resource | Operations |
|---|---|
| `/schema` | list objects, describe object, syntax tree, capabilities |
| `/runs` | create (input + overrides + budget), cancel, fork, checkpoint, recover |
| `/runs/{id}/events` | server stream; filters by kind; decimated or raw |
| `/runs/{id}/controls` | list controllable parameters; set at next safe point |
| `/runs/{id}/fields` | reduced geometry and arrays (binary), time index |
| `/models` | list back ends and models; `predict_property` |

**State in release 0.1 (decision D22, `docs/SERVICE.md`).** `moose-rs serve` offers `/schema`, `/runs` (create, list, get, cancel, checkpoint), `/runs/{id}/events` as server-sent events and `/runs/{id}/files` as bytes, over HTTP/1.1 on the loopback address, written on the standard library; controls, fields, models, fork, recover and budgets are open. A run may name the upstream engine (decision D21).

gRPC (`tonic`) is the canonical definition; HTTP (`axum`) and MCP tools (`rmcp`) are generated from it. Field payloads are binary with a fixed header (array name, components, element type, byte order, length); tabular streams are Arrow record batches. Access is capability-scoped; every mutating call is written to the audit log.

### 19.2 Web and desktop workbench (`gui/`)

Specification: [docs/gui/SPECS.md](docs/gui/SPECS.md). Decision D19 (December 2026) replaces the React, Tauri and Nivo panel of the first plan by one workbench in Rust.

* **One GPUI code base** (`gpui` 0.3, `gpui-kit` 1.1, Apache-2.0) runs as a native program and, compiled to WebAssembly, in the browser through WebGPU or WebGL 2. The functions of MOOSE's Peacock are ported to it.
* **A workspace of its own.** The solver is built and checked without the packages of the user interface, which also needs a newer toolchain.
* **Transport.** The desktop program calls the service directly; the page uses HTTP with JSON for requests and binary bodies for geometry and fields. Until the control plane (section 19.1) exists, the service starts solver processes itself and reads their output.
* **Security.** Loopback address, random token, `Host` check, content security policy without foreign sources, one folder, no shell.
* **Views.** Model tree, settings and text of the input, checks while typing, fields, curves, convergence, studies, versions, forms. Coupling, parity, models and provenance follow with the parts of the solver that they show.
* **Decimation (proved, report Prop. 11).** Each series is reduced per pixel column to its first, minimum, maximum and last sample: at most $4W$ points and the same vertical extent per column as the raw polyline. A spike in a residual history is never hidden.

### 19.3 Terminal panel (`mrs-tui`)

Ratatui 0.30 + crossterm, for clusters reached over SSH (threads read the pipes of the run; tokio comes with the network service, decision D20). Screens: run list; live residual and time-step charts (`Chart`, `Sparkline`); postprocessor table; log stream with filter (`tui-logger`); controls; coupling monitor. Immediate-mode redraw from the same event stream on a fixed tick; identical decimation.

### 19.4 Visualisation

| Role | Selected | Reason | Runner-up |
|---|---|---|---|
| Fields, desktop and browser | Reduction and drawing in Rust (`mrs-gui-core`), on the processor | Same picture and picking everywhere, exact values, tests without a graphics card; no usable Rust VTK binding exists (`vtk-rs` declares itself unusable) | vtk.js 38 (BSD-3); `wgpu` once GPUI lets other render passes in |
| Charts | Drawn with GPUI, reduced as in section 19.2 | One implementation for both front ends | `gpui-kit` charts, which have no logarithmic axis |
| Large or distributed data | **ParaView 6.2 + Catalyst 2** (BSD-3), **trame 4** for the web | MPI-parallel filtering and headless rendering; nothing in Rust/JS matches | VisIt/libsim |
| Files | **VTKHDF** (spec 2.8) and **Exodus II** | Unstructured, partitioned, time series | XDMF |

Two findings shape the pipeline. (1) Only the boundary of a body is visible, so the service reduces meshes in Rust (boundary surface, cuts, level sets; streamlines and deformation are open) and sends triangles with values: the size of a transfer grows with the surface, not the volume. (2) **No library for the browser filters MPI-distributed data**; for those cases the solver feeds Catalyst in situ and the workbench shows the remotely rendered view.

MOOSE's Qt interface Peacock (`python/peacock`) is ported in function; the table in docs/gui/SPECS.md says what of it is missing. Editors outside of the workbench are served by `mrs-lsp`, which the existing "MOOSE Language Support" editor extension can launch.

### 19.5 Digital-twin interfaces

* **FMI co-simulation export** (functional equivalent of upstream `python/moosefmu`): a run packaged as a functional mock-up unit with declared inputs (controllable parameters) and outputs (postprocessors).
* **Streaming service:** the event stream and reduced fields as a subscription for external dashboards that fuse simulation with sensor data.
* **Steering:** `Controls`-compatible parameter changes at safe points, as upstream `WebServerControl`/`MooseControl`.

### 19.6 Tests

| ID | Test |
|---|---|
| U1 | Panel parity: every control-plane operation is reachable from web, desktop and terminal panels |
| U2 | Latency: event to pixel ≤ 250 ms at 100 events/s (local) |
| U3 | Decimation: injected single-sample spike is visible at every zoom level; 10⁶-point history stays interactive |
| U4 | Steering: parameter change applied at the next safe point and recorded in provenance |
| U5 | Field rendering: surface, slice, contour and deformed shape of a 10⁶-element mesh in the browser |
| U6 | Remote rendering: Catalyst pipeline on ≥ 64 ranks embedded in the panel |
| U7 | Language server: completion, hover and diagnostics on the tutorial inputs |

---

## 20. Rust and C/C++ component selection

Each project was checked on its registry or repository on 20 December 2026. Clones of the selected references are under `vendors/` (manifest in `vendors/README.md`).

### 20.1 Search for a Rust-based MOOSE extension — negative result

No Rust MOOSE extension, no Rust binding to MOOSE or libMesh, no Exodus II crate and no Kokkos binding exist. The only Rust HIT parser found (`makeclean/ruhit`) has four commits and is GPL-2.0. The official `petsc-rs` (gitlab.com/petsc/petsc-rs) describes itself as experimental, was last committed in June 2025 and is not published. Public code search for Rust "finite element"/"multiphysics" projects is polluted by spam repositories named after commercial CAE products; none were considered.

### 20.2 Selection

| Project (version) | Licence | Role | Use or reason |
|---|---|---|---|
| `mpi` (rsmpi 0.8.2) | MIT/Apache-2.0 | **Adopt** | MPI binding, behind the feature `mpi`. Its build uses `bindgen` (BSD-3-Clause) and `libloading` (ISC), which are not linked into moose-rs; both licences are permissive and are allowed in `deny.toml` |
| `hdf5-metno` 0.15 | MIT/Apache-2.0 | **Adopt** in Phase 3 | VTKHDF, checkpoints, HDF5-based Exodus. `netcdf` is not needed: classic NetCDF is read natively (§3.7) |
| `faer` 0.24 | MIT | **Deferred** (v1.1) | The profile LU, ILU(0) and GMRES of `mrs-linalg` (about 600 lines) cover Phase 1; PETSc takes over in Phase 2 |
| CubeCL 0.11 | MIT/Apache-2.0 | **Adopt** (H2) | One kernel source for CUDA, HIP, Metal, Vulkan, WebGPU |
| `ort` 2.0-rc (ONNX Runtime 1.31) | MIT/Apache-2.0 | **Adopt** | Inference with accelerator execution providers |
| `precice` 3.5 (official binding) | LGPL-3.0-or-later | **Adopt**, behind the optional feature `precice` of `mrs-couple` | preCICE participant; the binding's licence is part of the legal review (Appendix B, item 5) |
| `rmcp` 3.16 | Apache-2.0 | **Adopt** | Model Context Protocol server |
| `inventory`, `linkme` | MIT/Apache-2.0 | **Not used** (v1.1) | An explicit class table does the same without link-time tricks |
| `rayon` 1.10 | MIT/Apache-2.0 | **Adopt** (v1.1) | Threads inside a colour of the assembly. Alternative: `std::thread::scope`, which starts threads for every colour |
| `regex` 1.11 | MIT/Apache-2.0 | **Adopt** (v1.1) | `expect_err`, `expect_out` patterns of the specs; linear-time, so hostile patterns cannot hang. |
| `fancy-regex` 0.17 | MIT | **Adopt** (v1.2) | Fallback for the few spec patterns with back-references or look-around, which `regex` refuses by design. It is built on `regex`, maintained, and limits its backtracking steps. Used by the test runner only |
| `serde_json` 1 | MIT/Apache-2.0 | **Adopt** (v1.1) | Schema dump and reports |
| `bindgen`, `cxx` | BSD-3 / MIT/Apache-2.0 | `cxx` **adopt** with libMesh; `bindgen` not needed so far | The PETSc interface has some fifty functions. They are declared by hand, so that a build needs neither libclang nor another dependency |
| `tower-lsp-server` | MIT/Apache-2.0 | **Adopt** | Language server (`tower-lsp` is unmaintained) |
| `zarrs`, Arrow, `tonic`, `axum`, PyO3, `cap-std`, `proptest`, `cargo-fuzz`, `criterion` | permissive | **Adopt** | Data, transport, bindings, safety, testing |
| Ratatui 0.30 | MIT | **Adopt** | Terminal panel |
| `gpui` 0.3, `gpui-kit` 1.1 | Apache-2.0 | **Adopt**, in `gui/` only | Workbench for desktop and browser from one source. Alternatives: Leptos 0.8 (HTML, browser only), egui, Tauri with React (first plan) |
| `axum` 0.8, `tokio` 1, `getrandom` 0.4 | MIT, MIT/Apache-2.0 | **Adopt**, in `gui/` only | Server of the page and its random token |
| `wasm-bindgen`, `web-sys`, `js-sys`, `image` 0.25 (no decoders) | MIT/Apache-2.0 | **Adopt**, in `gui/` only | Requests and downloads in the browser; pixel buffer that GPUI expects |
| Fonts Inter, JetBrains Mono, IBM Plex Sans | OFL-1.1 | **Adopt**, in `gui/web/fonts` | A canvas has no fonts of the system |
| `num-dual` 0.16 | MIT/Apache-2.0 | Reference | Dual-number design; `mrs-ad` adds fixed capacity and SIMD layout |
| `petsc-rs` | BSD-2 | Reference | Binding patterns; we write `mrs-petsc-sys` |
| `fenris` (dormant since 2023), `russell` 6.1 | MIT/Apache-2.0, MIT | Reference | Assembly API; solver wrappers (MUMPS/UMFPACK) |
| `kryst` 4.3 | MIT | Reference | PETSc-shaped Krylov API; single author — benchmark before any use |
| `nd` (ndelement/ndgrid 0.4) | BSD-3 | Reference | Element definitions and grids in Rust |
| NVIDIA `cuda-rust` 0.5 | Apache-2.0 | Reference | rustc-to-PTX; self-described early-stage research |
| libCEED 1.1 | BSD-2 | Reference | Matrix-free operator decomposition |
| `ruhit` | GPL-2.0 | **Rejected** | Licence; four commits |
| `autocxx`, `tower-lsp`, `arrayfire-rust`, `krnl` | — | **Rejected** | Archived, unmaintained or stalled |
| `std::autodiff` (Enzyme), `std::simd` | — | **Rejected as dependencies** | Nightly-only |

### 20.3 C/C++ components kept (versions checked 20 Dec 2026)

PETSc 3.26.2 (BSD-2) · SLEPc 3.26 (BSD-2) · hypre 3.2 (MIT/Apache-2.0) · MUMPS 5.9 (CeCILL-C) · SuperLU_DIST 9.4 (BSD-3) · libMesh 1.8 (LGPL-2.1) · MFEM 4.10 (BSD-3; optional) · Kokkos 5.3 (Apache-2.0 with LLVM exception; only inside PETSc) · preCICE 3.5 (LGPL-3.0) · NEML2 (MIT) · ONNX Runtime 1.31 (MIT) · ParaView 6.2 / Catalyst 2 / VTK 9.7 (BSD-3) · Gmsh 5 (GPL; **external process only**) · OpenCASCADE 8 (LGPL-2.1; optional geometry).

---

## Appendix A — Evidence base and method

All figures marked *measured* were produced on shallow clones under `vendors/` on 20 December 2026 (manifest with commits and licences: `vendors/README.md`). Line counts are raw lines (`wc -l`) of `.C`/`.h` files under `src`/`include` (plus `.K` where stated); they are planning figures, not effort estimates.

| Subject | Pin | Measured facts used in this document |
|---|---|---|
| **MOOSE** | `84fc6272` (18 Dec 2026) | Framework 552,022 lines; modules 617,638 lines in 29 directories (solid_mechanics 112,035 · navier_stokes 83,062 · thermal_hydraulics 67,273 · phase_field 54,186 · heat_transfer 17,982 · chemical_reactions 6,081 · electromagnetics 2,559 in 21 files); Kokkos 24.0 k (`.C/.h`), 37.9 k with `.K`; 3,352 `registerMooseObject` + 230 variant registrations = 3,582; 56 Kokkos and 150 MFEM registrations; 583 action registrations (558 classes); 3,111 test specifications in 91 categories; 10,106 `.i` inputs; 15 tester types (Exodiff 5,261 · CSVDiff 4,245 · RunException 2,861 · RunApp 1,075 · PetscJacobianTester 1,057 · JSONDiff 359 · PythonUnitTest 295 · MMSTest 215 · CheckFiles 148 · ImageDiff 117 · RunCommand 55 · AnalyzeJacobian 21 · XMLDiff 19 · TaoGradientTester 7 · SignalTester 3); AD capacity 64 by default; 20 FE families; 18 time integrators; 4 MultiApp types; 23 transfers; HIT parser 3.4 k lines; no bioheat or perfusion object; hyperelastic laws in the Lagrangian kernels limited to St Venant–Kirchhoff and neo-Hookean |
| **libMesh** | `7c585c5` | 437,971 lines; LGPL-2.1 |
| **PETSc** | `c02fb0c` (3.26.2) | Device matrix/vector types (CUDA, HIP, Kokkos); BSD-2 |
| **FEniCSx** | DOLFINx `db75786`, Basix `57b050a`, FFCx `a468eec`, UFL `0adb58d` | UFCx ABI 0.12 (`ufcx.h`); development heads 0.13.0.dev0; LGPL-3.0-or-later (FFCx-generated code: see open decision on licence) |
| **openCFS** | `6ef10b6`; test suite `3337122` | 486,020 lines; MIT; 1,815 test-suite XML files; 8 edge-element magnetic formulations; **native preCICE support** (`TransientDriverPrecice`, build option `USE_PRECICE`, XML element `preciceCoupling`) |
| **preCICE** | `11b447d` (3.5.0) | LGPL-3.0; official Rust binding at the same version |
| **Smiley** | private | §18.1 |
| **Rust ecosystem** | registry and repository state, 20 Dec 2026 | §20 |
| **Literature** | 183 verified bibliography entries (`paper/refs.bib`), 103 cited in the report | DOI or publisher record checked per entry |

**Proof method.** Each architecture decision is stated as a mathematical problem, answered by a theorem or proposition with a proof in the report, and mapped to a design rule and a test (Appendix D). Claims that only measurement can settle are hypotheses with a gate and a pivot (§11.1). Nothing in this document relies on a benchmark that has not been run. The performance numbers of moose-rs that exist are in `docs/BENCHMARK.md`.

## Appendix B — Items to verify in P0

1. MOOSE-versus-MOOSE run-to-run variability per tolerance class (§10.6); no tolerance may be tighter than the oracle's own spread.
2. Feasibility of record–replay wrappers across kernel families; residual and Jacobian dumps with identical numbering.
3. Kokkos-MOOSE coverage and limits at the pinned commit for the P7 comparison set (56 registrations).
4. CubeCL: f64 code generation quality on CUDA and HIP for the element kernels of P1 (hypothesis H2); kernel-launch overhead.
5. Legal review: LGPL-2.1 (MOOSE, libMesh) × LGPL-3.0-or-later (FEniCSx; distribution of FFCx-generated kernels) × LGPL-3.0 (preCICE; its Rust binding is LGPL-3.0-or-later and is linked statically unless isolated in an optional feature or a separate process) × MIT (openCFS) × Apache-2.0 (Smiley); translation of LGPL-2.1 source into Rust as a derived work.
6. openCFS: stable XML subset for input generation; HDF5 result schema; preCICE adapter coverage per analysis type (transient confirmed in source; harmonic to be checked).
7. Which benchmark inputs (NAFEMS-type, phase-field community set) exist in-tree and which must be authored.
8. Validation datasets for C13 (ablation lesion sizes, skin permeation) — sources, licences, uncertainty.
9. Smiley Core extension plan SX-1…SX-4 with its maintainers; availability and licence of GGUF chemical language models (H5).
10. Accessibility and text selection of the workbench in the browser, where it is drawn on a canvas.
11. The UFCx loader of Lane F calls foreign function pointers and therefore needs `unsafe`: decide whether it lives behind `mrs-backend` or `mrs-forms` becomes a seventh audited crate.
12. Durations in §11 are estimates for a staffed team with model assistance; they are re-planned at each gate.

## Appendix C — Audit trail: draft v0.1 → v1.0

### C.1 Corrections

| # | Item | Draft v0.1 | Finding at the pinned sources | Action |
|---|---|---|---|---|
| 1 | Kokkos code size | 37 k lines by `.C/.h` | 24.0 k by that method; 37.9 k with `.K` files | Both stated (§1.1) |
| 2 | Object registrations | 3,554 | 3,582 host (3,352 + 230 variants); 56 Kokkos | Replaced |
| 3 | Action registrations | 590 | 583 (558 classes) | Replaced |
| 4 | Input files | 10,212 | 10,106 | Replaced |
| 5 | Module directories | 31 | 29 (617,638 lines) | Replaced |
| 6 | RunApp tests | 978 | 1,075 | Replaced |
| 7 | PythonUnitTest | 26 | 295 | Replaced; test-runner effort re-planned |
| 8 | Tester types | 10 listed | 15 occur; MMSTest (215), ImageDiff (117), RunCommand (55), TaoGradientTester (7) were missing | F-03 and `mrs-test` scope widened |
| 9 | FEniCSx baseline | 0.10.x | Head is 0.13.0.dev0; UFCx ABI 0.12 | Pin by ABI version |
| 10 | openCFS coupling stage C2 | Custom socket or MPI protocol | openCFS builds with preCICE (`USE_PRECICE`) | Stage C2 = preCICE; `mrs-couple` is a participant |
| 11 | Port ordering | Greedy by tests unlocked | No guarantee: the objective is supermodular and the ordering problem NP-hard (Prop. 9) | Bundle planner on the dependency graph |
| 12 | Tolerance T1 | Relative 10⁻¹² | Not provable without a scale; reordering error ≤ $2\gamma_{n-1}\sum|t_k|$ (Prop. 6) | Tolerances scaled by the absolute row sum $S_i$ |

Also added, because the draft did not mention it: MOOSE ships an FMI 2 export (`python/moosefmu`) and an HTTP control server, which fix the digital-twin interfaces of §19.5. The draft was silent on four stated goals — front ends, visualisation, the Smiley integration and the application domains — now §16–§19.

### C.2 Premises removed

| Premise in the brief or draft | Finding | Consequence |
|---|---|---|
| Rust-based MOOSE extensions exist to build on | None found (§20.1) | Negative result recorded; moose-rs defines its own extension interface |
| Smiley Core serves molecular foundation models | It is a CPU engine for decoder-only language models in GGUF form with no molecular code (§18.1) | `mrs-fm` abstraction with three back ends; extensions SX-1…SX-4 requested; hypothesis H5 |
| MOOSE already contains tissue physics | No bioheat, perfusion, thermal-damage or fibre-reinforced tissue law | New modules `biophysics` and `cosmetics` (§17) |

## Appendix D — Decision register

Every architecture decision rests on a proved statement of the technical report (`paper/moose-rs.pdf`, Section III) or is flagged as a hypothesis.

| # | Decision | Basis | Design rule | Test |
|---|---|---|---|---|
| D1 | Keep the weak-form, residual-object abstraction of MOOSE; conforming discretisations converge quasi-optimally | Thm 1 (Lax–Milgram, Céa) | DR1 | C5 |
| D2 | Element kernels are interchangeable across lanes if they span the same space | Prop. 1 (basis invariance) | DR1 | C11 |
| D3 | Forward-mode AD with fixed capacity for Jacobians; cost $(1+3n)L$ | Thm 2 | DR2 | C3, P1 |
| D4 | Matrix-free Newton–Krylov with a prescribed differencing parameter | Prop. 2 | DR2 | C4 |
| D5 | Acceptance by discrete residual, also for learned predictions | Prop. 3 (residual certificate) | DR3 | M2, M5 |
| D6 | Partitioned coupling only where the contraction factor is observed < 1; one-way coupling is exact | Thm 3, Cor. 1 | DR4 | C10, C12 |
| D7 | Transfers declare extensive or intensive kind; conservative projection for the former | Prop. 4 | DR5 | T6 |
| D8 | Implicit integrators first | Prop. 5 | DR6 | C5 |
| D9 | Coloured threaded assembly without locks; results independent of thread count | Thm 4 | DR7 | C8 |
| D10 | Tolerances for cross-engine comparison scaled by $S_i$ | Prop. 6 | DR8 | T2 |
| D11 | Dependency resolution as a DAG schedule at set-up | Prop. 7 | DR10 | T8 |
| D12 | Keep PETSc, hypre and libMesh; port the assembly path first | Prop. 8 (Amdahl bound) | — | P1–P3 |
| D13 | Port in bundles chosen on the dependency graph | Prop. 9 | DR11 | tracker |
| D14 | Foundation-model parameters carry intervals that are propagated | Prop. 10 | DR12 | M8 |
| D15 | Devices without efficient f64 never hold authoritative solver state (device classes, §16) | Iterative-refinement and flexible-Krylov theory (cited) | DR9 | P7 |
| D16 | Min–max decimation for live charts | Prop. 11 | — | U3 |
| D19 | First parallel runs keep the whole problem in every process and share only the assembly loops: the contributions of a colour are exchanged and added by every process in the order of one process, so that results have the same bits for any number of processes. Distributed memory and solves come with PETSc and a distributed mesh | Thm 4, applied to processes | DR7 | `docs/PARALLEL.md` |
| D20 | A run reports to its panel as a child process over a JSON text sequence (RFC 7464) on its output and takes commands on its input at the end of a step; the terminal panel uses threads instead of an asynchronous runtime, since one run has two pipes. gRPC stays the definition for the service with several runs | — | — | `docs/PANEL.md` |
| D17 | Perfusion as a reaction kernel; scaled concentration for layered diffusion | Props 12, 13 | — | C6-a, C6-b |
| D18 | Derivatives across gaps act through differences: the matrix holds the exact derivatives of each side, and Newton–Krylov adds the action of the far side as a difference of the gap terms alone, preconditioned by that matrix. The closest points are found once, since meshes do not move yet | Prop. 2 applied to a part of the residual; differences of the whole residual lose the digits of stiff bodies | DR2 | T6 (flux balance), series resistance |
| D19 | One workbench in Rust and GPUI for desktop and browser, with the functions of Peacock, replaces React, Tauri, Nivo and vtk.js | One source for both front ends; docs/gui/SPECS.md, section 2 | — | docs/gui/ROADMAP.md |
| D21 | An **upstream engine**: a run may be solved by an unmodified MOOSE executable that the user built, started as a child process on the same input. Its console (time steps, residual norms, end of a solve, table of postprocessors) is translated into the events of a native run, and its result files are left in the folder of the run. The engine is named by the caller with the executable (`moose-rs run --engine upstream --upstream-exe`, or the field `engine` of a run of a service that was started with that executable); nothing chooses it silently, and the structured error of an unported object names it as an option. MOOSE and libMesh are not linked into the solver | The boundary between Rust and C++ is a process: no memory is shared, and a fault of one side cannot corrupt the other. Linking MOOSE would bring its build of hours to every user (section 5.2). Invariant 12 holds: an unported object is still an error, not a substitution | — | `crates/mrs-sdk/tests/service.rs` (`simple_diffusion.i` by `moose_test-opt`), `docs/SERVICE.md` |
| D22 | The first service (`moose-rs serve`) speaks HTTP/1.1 on the loopback address with server-sent events for the stream of a run, written on the standard library with threads; the content address of an input is a SHA-256 written in `mrs-control`. The token is read from the random device of the system and handed over in a file that only the user can read. The Python package is a client of this service in plain Python | One run has two pipes and a stream has one reader: threads suffice (as D20), and the solver's workspace stays free of an asynchronous runtime and of new dependencies. Alternatives: `axum` 0.8 with `tokio` (selected in section 20.2 for the generated interfaces and kept for them; WebSocket would add `tokio-tungstenite`), PyO3 (selected for `mrs-py`, which binds in process and needs a build per Python version) | — | `crates/mrs-control` (unit tests), `crates/mrs-sdk/tests/service.rs`, `python/tests` |
| H1–H6 | CPU throughput, device throughput, cost of the libMesh shim, corpus runs unchanged, chemical language models, one GPUI code base | **Hypotheses** (§11.1) | — | gates G1–G7 |

## Appendix E — Review of v1.0 against the implementation (v1.0 → v1.1)

Every item was found by building Phases 0 and 1 and running them on the pinned corpus.

| # | Statement in v1.0 | Finding | Change |
|---|---|---|---|
| 1 | All 10,106 inputs parse (F-01, G0) | Impossible: 4 inputs are invalid on purpose. 10,102 are accepted, 4 rejected | Gate and F-01 restated |
| 2 | Input counts | Confirmed: 10,106 files; 106 further names are symbolic links, which explains the 10,212 of draft v0.1 | None |
| 3 | The parser mirrors `framework/contrib/hit` | The grammar in force is WASP's; the older parser accepts other texts | §3.6 |
| 4 | Oracle on the vendored libMesh and PETSc | MOOSE pins other commits of both; the oracle must use those | Header, `scripts/oracle-build.sh` |
| 5 | Exodus through the C library | Gold files are classic NetCDF; a safe Rust reader handles 3,169 of 3,175 gold files of the framework and heat-transfer tests (the others hold polygons, pyramids or damaged sets) | §3.7, §20.2 |
| 6 | Dual capacity by element unknowns, {32…256} | Seeding on the quadrature-point state needs 4 derivatives per variable for any element | §3.3 |
| 7 | Link-time registry | An explicit table is simpler, ordered and free of `unsafe` | §3.2, §20.2 |
| 8 | 49 crates | Empty crates cost build time and attention | Crates are created with content (§4.1) |
| 9 | libMesh FFI before native elements (R4, M1 before M2) | The closed Lagrange set is small and was built natively | R4, §5.2; G1 split (see `docs/ROADMAP.md`) |
| 10 | H1–H6 in Appendix D | Labels did not match §11.1 | Aligned with §11.1 |
| 11 | `mrs-codegen` in wave W7 | The crate was folded into `mrs-backend` in v1.0 | Corrected |
| 12 | Durations for 8–12 engineers | Not the team that does the work | Superseded by measured port units |
| 13 | Reference forms of Lane F: 5 in §2.4, 7 in G6 | Contradiction | 7 applies |
| 14 | Acceptance by upstream specs only | Some specs test PETSc itself (iteration counts, failure on badly scaled systems). They are listed with reasons in `tests/exceptions.txt`; any other failure breaks the build | §12, `cargo xtask parity` |

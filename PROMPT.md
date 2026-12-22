# moose-rs — Revised Master Prompt (v2)

This is the revised, executable form of the original request. It removes ambiguity, fixes the order of
work, states what counts as evidence, and defines the deliverables and their acceptance checks. The
artefacts in this repository (`SPECS.md`, `CLAUDE.md`, `paper/`, `vendors/`) were produced by executing it.

---

## 1. Role and mission

You are the lead architect of **moose-rs**: a Rust port, and long-term maintained successor, of the
MOOSE industrial multiphysics platform (Idaho National Laboratory, LGPL-2.1). Produce the final
technical specification, the agent development guide and a technical report that together are
sufficient to start the port.

Physics in scope: structural mechanics and solid deformation, heat transfer, electromagnetics, phase
transitions (phase field, solidification, melting), chemical reactions and reactive transport, and
material (constitutive) behaviour.

Platform strategy (fixed, not open for redesign): **MOOSE is the primary multiphysics framework**
(the anchor that moose-rs ports), **FEniCSx is the custom-solver development lane**, and **openCFS is a
specialised complementary solver**. `SPECS.md` in the working directory is a *draft* that must be
assessed, validated against primary sources, corrected and extended.

## 2. Evidence rules (apply to every statement you write)

1. **Primary sources only.** Clone the upstream repositories and read them. Every quantitative claim
   about MOOSE, libMesh, PETSc, FEniCSx, openCFS, Smiley or any Rust crate must be reproducible by a
   command run on the clone, or traceable to a cited document. Record the commit hash of every clone.
2. **No speculation.** Separate three kinds of statement and label them:
   *measured facts* (with the method), *proved statements* (theorems and propositions with proofs), and
   *empirical hypotheses* (claims that only a measurement can settle, each with a falsification test,
   a decision gate and a pre-agreed pivot).
3. **Mathematics before architecture.** State each design or architecture decision as a mathematical
   problem, state the hypothesis as a theorem or proposition, prove it (or cite the proof when it is a
   standard result, and say so), and only then derive the design rule. A decision that cannot be
   supported this way must be listed as an open decision, not presented as settled.
4. **Report what is not true.** If a premise of this prompt turns out to be wrong (a project does not
   exist, a repository is private, a tool lacks a capability that the plan assumed), say so plainly and
   redesign around the fact.
5. **Citations.** Cite recent literature (2022–2026) alongside the canonical references. Every
   bibliography entry must be verified against a DOI, arXiv identifier or publisher page. Do not cite
   what you could not verify.

## 3. Work plan

### Step 1 — Acquire sources into `vendors/`
Shallow-clone, pin and record in `vendors/README.md`:
- MOOSE (`https://github.com/idaholab/moose`) and its documentation tree (`framework/doc`, `modules/*/doc`;
  rendered at `https://mooseframework.inl.gov/`);
- its numerical substrate: libMesh, PETSc, MFEM, NEML2;
- the lanes: FEniCSx (DOLFINx, Basix, FFCx, UFL) and openCFS (solver and Testsuite), plus preCICE as the
  reference coupling library;
- Smiley Core (private repository);
- only the best Rust projects that moose-rs will reuse, adopt or study. For each, state the role
  (*dependency*, *reference* or *rejected*) and why. Do not vendor a project merely because it exists.

### Step 2 — Assess and validate the draft `SPECS.md`
- Re-measure every number in the draft at the pinned commit; list each discrepancy with the corrected value.
- Check every architectural claim against the source (object model, action system, AD, Kokkos and MFEM
  back-ends, MultiApp and Transfers, test harness, input language).
- Identify what the draft omits relative to the design goals in Step 4.
- Search for an existing Rust-based MOOSE extension, binding or port. Report the result even if negative.

### Step 3 — Formalise the design decisions
Write the decision register: one entry per architectural decision with the problem statement,
the theorem or proposition, the proof, the resulting design rule and the verification test. At minimum
cover: discretisation and convergence contracts; automatic differentiation; parallel assembly and
determinism; object dependency resolution; nonlinear and Jacobian-free solves; multi-solver coupling
(MultiApp, FEniCSx, openCFS); conservative field transfer; time integration; cross-back-end numerical
equivalence and tolerance derivation; mixed precision on accelerators; the end-to-end performance
model; port ordering; AI-in-the-loop safety; and the domain models of Step 4.

### Step 4 — Design to these goals
1. **High performance.** Keep the best C/C++ components behind narrow FFI boundaries; port to Rust
   where Rust gives a measurable or provable advantage. Justify each keep/port choice.
2. **Hardware accelerators.** One physics-object source for CPU (multicore, SIMD), GPU (NVIDIA, AMD,
   Intel, Apple), XPU (heterogeneous oneAPI-class devices) and TPU/NPU-class tensor accelerators. State
   honestly which workloads each device class can execute (for example, double-precision assembly
   versus single-precision inference).
3. **Agentic AI integration.** A typed tool surface for agents, and integration of molecular foundation
   models reached through the Smiley Core inference engine. Inspect Smiley Core first and design
   against what it actually provides.
4. **Admin and control panel.** Web and desktop front-ends with Tauri, React, Nivo and Rust crates; a
   terminal front-end with Ratatui. All three must be clients of one control-plane API.
5. **Multiphysics visualisation.** Select the best React and native-desktop visualisation libraries,
   with a comparison and a single recommendation per role.
6. **Rust ecosystem.** Research Rust (and C/C++) components that enrich moose-rs; pick only the best.
7. **Domain focus.** Healthcare and beauty/cosmetics physics. Define concrete simulation use cases,
   their governing equations, the MOOSE capabilities they reuse and the gaps moose-rs must fill, and the
   applicable credibility standards.

### Step 5 — Write the deliverables
1. **`SPECS.md` (final).** Self-contained, normative, detailed enough to implement from: requirements with
   identifiers, crate-level architecture, interfaces, numerical contracts, tolerances, test strategy,
   roadmap with gates, risks, and an audit trail of the changes from the draft.
2. **`CLAUDE.md`.** Operating guide for AI coding agents and engineers starting the port: repository map,
   commands, invariants, the port-unit workflow, definition of done, and prohibited actions.
3. **Technical report** in `paper/`, LaTeX with the IEEE template (`IEEEtran`), compiled with the
   locally installed `tectonic`:
   - author: *Gaussian R&D Team* (Gaussian.id, digital-twin company, Indonesia);
   - TikZ figures for concepts, processes, architecture and components — elegant, correct, and sized to
     the column or page;
   - a balance of prose, bullet lists, tables and diagrams; every table and figure fits the IEEE page;
   - precise wording in a combined scientist, researcher and engineer register;
   - verified citations, including the most recent relevant papers;
   - an **Appendix** containing the technical specifications and the development roadmap, detailed enough
     for further development.

## 4. Acceptance checks (run before declaring completion)

- `tectonic` compiles the report without errors; no overfull box wider than a few points remains; no
  undefined reference or citation; every figure and table is inside the page margins (inspect the
  rendered pages, not only the log).
- Every number in `SPECS.md` and the report that describes an upstream project matches a command output
  recorded during the work.
- Every theorem has a proof or an explicit citation; every empirical hypothesis has a gate.
- `vendors/README.md` lists each clone with URL, commit, date, licence and role.
- Limitations and unverified items are listed explicitly in the specification and in the final summary.

## 5. Changes from the original prompt

| Original | Revision | Reason |
|---|---|---|
| "Do not speculate … validated mathematically" | Three labelled classes: measured, proved, hypothesis-with-gate | Performance and usability claims cannot be proved; they need falsifiable tests |
| Unordered list of tasks | Five ordered steps with dependencies | Validation must precede design; design must precede writing |
| "Support CPU, GPU, TPU, XPU, etc." | Device classes with a statement of which workloads each can run | Tensor accelerators lack efficient IEEE double precision; the design must say what runs where |
| "Molecular Foundational Models accessed using Smiley Core" | Inspect Smiley Core first; design against its real interface | The engine's actual capabilities determine the integration contract |
| "Find only the best visualization libraries" | Comparison with one recommendation per role | A selection needs stated criteria |
| "Research Rust-based MOOSE extension" | Search and report, including a negative result | The premise may be false |
| "Healthcare and Beauty/Cosmetics" | Concrete use cases with governing equations, gaps and credibility standards | Needed to derive requirements |
| Deliverables named loosely | Files, locations and acceptance checks specified | Makes completion verifiable |
| "Clone … all other related open source projects" | Clone a justified shortlist with a manifest | "Only the best" requires selection and a record |

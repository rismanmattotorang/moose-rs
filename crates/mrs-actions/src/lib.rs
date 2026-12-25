// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Turns an input file into a [`Problem`] and an [`Executioner`].
//!
//! Every block, class and parameter of the input is either honoured or reported: an unknown
//! name is an input error, a known MOOSE feature without implementation is a `NotPorted` error.
#![forbid(unsafe_code)]

mod adapt;
mod batch;
mod chain;
mod contact;
mod control;
mod convergence;
mod curved;
mod diagnostics;
mod extruding;
mod generators;
pub mod graph;
mod initial;
mod joining;
mod matout;
mod mesh;
mod metadata;
mod mortars;
mod multiapps;
mod normals;
mod numbering;
mod objects;
mod periodic;
mod properties;
mod quadrilateral;
mod radiation;
mod refining;
mod renamed;
mod reshaping;
mod run;
mod schema;
mod spline;
mod splitting;
mod steppers;
mod surfaces;
mod tags;
mod transfers;

pub use multiapps::{Child, load};
pub use schema::{ported_classes, schema};

use control::Start;
use mrs_assembly::{
    Assembler, FaceMaterialTerm, FaceTerm, Faces, GapSource, GapSpec, MaterialTerm, Missing,
    NodalTerm, Physics, PointTerm, Term,
};
use mrs_core::{Error, ErrorKind, Result};
use mrs_dof::{DofMap, VarSpec};
use mrs_exec::{AuxTerm, DamperTerm, Exec, Executioner, IcTerm, PpTerm, Problem, TieTerm};
use mrs_fe::{Family, FeType};
use mrs_hit::Node;
use mrs_mesh::Mesh;
use mrs_objects::WeakObj;
use mrs_objects::{Base, Build, Builder, Coupled, Defined, Env, Field, Functor};
use mrs_params::{InputParameters, Ty, unknown_object};
use objects::{Made, Objects, Setting};
use std::cell::RefCell;
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

/// Command line options that change the problem.
#[derive(Clone, Debug, Default)]
pub struct Options {
    /// PETSc options given on the command line, as name and value.
    pub petsc: Vec<(String, Option<String>)>,
    pub refinements: usize,
    /// Accept unused parameters.
    pub allow_unused: bool,
    /// Solve by PETSc.
    pub by_petsc: bool,
    /// Treat warnings, or uses of deprecated input, as errors.
    pub error_on_warning: bool,
    pub error_on_deprecated: bool,
    /// Lists what can be controlled, and what the controls change.
    pub show_controls: bool,
    /// Continue from a checkpoint; the newest one of this input if none is named.
    pub recover: Option<Option<PathBuf>>,
    /// Stop half way and leave a checkpoint, to test recovery.
    pub half_transient: bool,
    /// Seconds between checkpoints.
    pub wall_interval: Option<f64>,
    /// Parameters of the command line, some of which are for sub-applications.
    pub overrides: Vec<String>,
    /// Present if this is a sub-application.
    pub child: Option<multiapps::Child>,
}

/// Access to the input tree with the context that parameters need.
pub(crate) struct Reader<'a> {
    pub root: &'a Node,
    pub dir: PathBuf,
    pub refinements: usize,
    pub allow_unused: bool,
    /// Something may enable or change objects during the run.
    pub steered: bool,
    /// Unused parameters. They are reported last, so that other errors come first, as in MOOSE.
    pub unused: RefCell<Vec<Error>>,
    /// Warnings of the mesh generators.
    pub warnings: RefCell<Vec<String>>,
    /// Uses of deprecated parameters of the mesh generators.
    pub deprecated: RefCell<Vec<String>>,
    pub tags: mrs_objects::TagNames,
    /// All levels of the mesh, if it may change.
    pub forest: RefCell<Option<mrs_mesh::Forest>>,
}

/// Classes that an application added by [`register`].
static EXTENSIONS: std::sync::RwLock<Vec<&'static mrs_objects::Class>> =
    std::sync::RwLock::new(Vec::new());

/// Adds classes of an application to those of the framework and its modules, before an input
/// is built (`mrs-sdk`, `extend`). A name that exists already is an error: a class is never
/// replaced by another one.
pub fn register(classes: &'static [mrs_objects::Class]) -> Result<()> {
    let mut known = EXTENSIONS.write().unwrap_or_else(|e| e.into_inner());
    for (i, c) in classes.iter().enumerate() {
        let taken = |o: &mrs_objects::Class| o.name == c.name;
        if registry_of(&known).any(taken) || classes[..i].iter().any(taken) {
            return Err(Error::input(format!(
                "a class named '{}' is registered already",
                c.name
            )));
        }
    }
    known.extend(classes);
    Ok(())
}

fn registry_of<'a>(
    added: &'a [&'static mrs_objects::Class],
) -> impl Iterator<Item = &'static mrs_objects::Class> + 'a {
    let modules = [
        mrs_mod_heat_transfer::CLASSES,
        mrs_mod_biophysics::CLASSES,
        mrs_mod_cosmetics::CLASSES,
    ];
    let modules = modules.into_iter().flatten().copied().flatten();
    (mrs_objects::registry().chain(modules)).chain(added.iter().copied())
}

/// Every ported class of the framework and of the modules, and those that were added.
pub(crate) fn registry() -> impl Iterator<Item = &'static mrs_objects::Class> {
    let added = EXTENSIONS.read().unwrap_or_else(|e| e.into_inner()).clone();
    let modules = [
        mrs_mod_heat_transfer::CLASSES,
        mrs_mod_biophysics::CLASSES,
        mrs_mod_cosmetics::CLASSES,
    ];
    let modules = modules.into_iter().flatten().copied().flatten();
    (mrs_objects::registry().chain(modules)).chain(added)
}
pub(crate) fn find_class(name: &str) -> Option<&'static mrs_objects::Class> {
    registry().find(|c| c.name == name)
}

impl<'a> Reader<'a> {
    fn new(root: &'a Node, file: &Path, options: &Options) -> Self {
        Self {
            root,
            dir: file.parent().map(Path::to_path_buf).unwrap_or_default(),
            refinements: options.refinements,
            allow_unused: options.allow_unused,
            steered: ["Controls", "ChainControls"]
                .iter()
                .any(|s| root.find(s).is_some())
                || run::reports_controls(root, options),
            unused: RefCell::default(),
            warnings: RefCell::default(),
            deprecated: RefCell::default(),
            tags: Default::default(),
            forest: RefCell::default(),
        }
    }
}

impl<'a> Reader<'a> {
    /// Sub-blocks selected by `active` and `inactive`.
    pub fn active(&self, block: &'a Node) -> Result<Vec<&'a Node>> {
        let list = |n: &str| block.str(n).map(|v| mrs_params::words(&v));
        let all: Vec<&Node> = block.sections().collect();
        let (on, off) = (
            list("active").filter(|v| v[..] != ["__all__"]),
            list("inactive"),
        );
        if on.is_some() && off.as_ref().is_some_and(|o| !o.is_empty()) {
            return Err(Error::input(format!(
                "'active' and 'inactive' parameters both provided in section '{}'",
                block.name()
            ))
            .at(&block.loc));
        }
        for (what, names) in [("active", &on), ("inactive", &off)] {
            let missing: Vec<&str> = names
                .iter()
                .flatten()
                .map(String::as_str)
                .filter(|n| !all.iter().any(|b| b.name() == *n))
                .collect();
            if !missing.is_empty() {
                return Err(Error::input(format!(
                    "variables listed as {what} ({}) in section '{}' not found in input",
                    missing.join(", "),
                    block.name()
                ))
                .at(&block.loc));
            }
        }
        Ok(all
            .into_iter()
            .filter(|b| {
                let has = |l: &Vec<String>| l.iter().any(|n| n == b.name());
                on.as_ref().is_none_or(has) && !off.as_ref().is_some_and(has)
            })
            .collect())
    }

    pub fn read(&self, p: &mut InputParameters, block: &Node, path: &str) -> Result<()> {
        if self.allow_unused {
            let mut b = block.clone();
            for f in b.fields().filter(|f| !p.declares(f.name())) {
                if !matches!(f.name(), "type" | "active" | "inactive") {
                    println!("*** Warning ***\nunused parameter '{path}/{}'\n", f.name());
                }
            }
            b.children.retain(|c| !c.is_field() || p.declares(c.name()));
            return p.read(&b, path, self.root.find("GlobalParams"));
        }
        p.path = path.to_string();
        let known = |n: &str| p.declares(n) || matches!(n, "type" | "active" | "inactive");
        let mut stray = Vec::new();
        // a parameter of the action: the name that MOOSE gives the problem, which nothing uses here
        let named = path == "Problem" && block.fields().any(|f| f.name() == "name");
        let unknown = |n: &str| !(known(n) || named && n == "name");
        for f in block.fields().filter(|f| unknown(f.name())) {
            let e = p.unused(f.name(), &f.loc);
            if e.kind == ErrorKind::NotPorted || p.is_private(f.name()) {
                return Err(e);
            }
            stray.push(e);
        }
        if stray.is_empty() && !named {
            return p.read(block, path, self.root.find("GlobalParams"));
        }
        let mut b = block.clone();
        b.children.retain(|c| !c.is_field() || known(c.name()));
        self.unused.borrow_mut().append(&mut stray);
        p.read(&b, path, self.root.find("GlobalParams"))
    }

    /// Reads a block that has no class.
    pub fn block(&self, p: InputParameters, block: &Node, path: &str) -> Result<InputParameters> {
        self.block_of(path, p, block, path)
    }
    /// The same for a block that stands for an object of a class.
    fn block_of(
        &self,
        class: &str,
        p: InputParameters,
        block: &Node,
        path: &str,
    ) -> Result<InputParameters> {
        let mut p = p;
        p.class = class.to_string();
        self.read(&mut p, block, path)?;
        Ok(p)
    }

    /// Active objects of a top-level block with their class parameters.
    fn objects(&self, name: &str, bases: &[Base]) -> Result<Vec<Item>> {
        let mut out = Vec::new();
        for block in self.root.sections().filter(|s| s.name() == name) {
            for b in self.active(block)? {
                let path = format!("{name}/{}", b.name());
                if name == "BCs" && b.name() == "Periodic" {
                    // read by `periodic::read`
                    continue;
                }
                let class = b.str("type").ok_or_else(|| {
                    Error::input(format!("missing required parameter '{path}/type'")).at(&b.loc)
                })?;
                out.push(self.item(b, &path, &class, name, bases)?);
            }
        }
        for (i, a) in out.iter().enumerate() {
            if out[..i].iter().any(|b| b.p.name == a.p.name) {
                return Err(a.p.obj_err("an object with this name already exists"));
            }
        }
        out.retain(|i| self.steered || i.p.bool("enable").unwrap_or(true));
        Ok(out)
    }

    /// Names of the variables that displace the mesh; empty if it stays as given.
    fn displacements(&self) -> Result<Vec<String>> {
        let given = |block: &str, name: &str| -> Option<String> {
            let blocks = self.root.sections().filter(|s| s.name() == block);
            blocks.filter_map(|b| b.str(name)).last()
        };
        let of = |name: &str| given("Mesh", name).or_else(|| given("GlobalParams", name));
        if of("use_displaced_mesh").is_some_and(|v| ["false", "0", "off", "no"].contains(&&*v)) {
            return Ok(Vec::new());
        }
        let names = of("displacements").unwrap_or_default();
        Ok(names.split_whitespace().map(str::to_string).collect())
    }

    /// Number of nodes among which searches on a moving mesh are done; all if absent.
    fn patch(&self) -> Result<Option<usize>> {
        let of = |name: &str| {
            let blocks = self.root.sections().filter(|s| s.name() == "Mesh");
            blocks.filter_map(|b| b.str(name)).last()
        };
        let never = |s: &String| s.eq_ignore_ascii_case("never");
        if of("patch_update_strategy").is_some_and(|s| !never(&s)) {
            return Ok(None);
        }
        Ok(Some(
            of("patch_size").and_then(|n| n.parse().ok()).unwrap_or(40),
        ))
    }

    fn item(&self, b: &Node, path: &str, class: &str, block: &str, bases: &[Base]) -> Result<Item> {
        let c = find_class(class).ok_or_else(|| unknown_object(class, block, &b.loc))?;
        if !bases.contains(&c.base) {
            return Err(
                Error::input(format!("Task {block} is not registered to build {} derived objects: '{class}' cannot be used in the [{block}] block", c.base.name())).at(&b.loc),
            );
        }
        let mut p = c.params();
        self.read(&mut p, b, path)?;
        if p.declares("use_displaced_mesh")
            && p.bool("use_displaced_mesh")?
            && !MOVED.contains(&c.base)
            // ties unknowns, wherever their nodes are
            && class != "EqualValueNodalConstraint"
            && !self.displacements()?.is_empty()
        {
            let text = format!("'{class}' on the displaced mesh is not ported yet");
            return Err(Error::not_ported(text).at(p.loc_of("use_displaced_mesh")));
        }
        let tags = tags::of_object(&self.tags, c, &p)?;
        Ok(Item { class: c, p, tags })
    }
}

/// Systems whose objects can act on the displaced mesh.
const MOVED: [Base; 15] = [
    Base::Mortar,
    Base::NodalBc,
    Base::NodalKernel,
    Base::DgKernel,
    Base::InterfaceKernel,
    Base::DiracKernel,
    Base::UserObject,
    Base::Reporter,
    Base::Positions,
    Base::Kernel,
    Base::IntegratedBc,
    Base::Material,
    Base::AuxKernel,
    Base::Postprocessor,
    Base::VectorPostprocessor,
];

/// An object of the input with its parameters.
pub(crate) struct Item {
    class: &'static mrs_objects::Class,
    p: InputParameters,
    tags: mrs_assembly::Tags,
}

/// Top-level blocks handled here.
const BLOCKS: [&str; 40] = [
    "Adaptivity",
    "Positions",
    "MeshDivisions",
    "MultiApps",
    "Transfers",
    "Convergence",
    "ChainControls",
    "GrayDiffuseRadiation",
    "NodalNormals",
    "ThermalContact",
    "Controls",
    "Reporters",
    "DiracKernels",
    "Dampers",
    "Constraints",
    "UserObjects",
    "VectorPostprocessors",
    "ScalarKernels",
    "NodalKernels",
    "FunctorMaterials",
    "DGKernels",
    "InterfaceKernels",
    "AuxScalarKernels",
    "GlobalParams",
    "Mesh",
    "Variables",
    "AuxVariables",
    "ICs",
    "Kernels",
    "AuxKernels",
    "BCs",
    "Functions",
    "Materials",
    "Postprocessors",
    "Executioner",
    "Outputs",
    "Problem",
    "Preconditioning",
    "Debug",
    "Application",
];

/// Refuses top-level blocks that are unknown or not ported.
fn sections(root: &Node) -> Result<()> {
    for s in root.sections() {
        let empty = s.sections().next().is_none() && s.fields().next().is_none();
        if s.name() == "DeprecatedBlock" {
            // syntax of the test application that only exists to be refused
            return Err(Error::input(format!(
                "Input file block '{}' has been deprecated.",
                s.name()
            ))
            .at(&s.loc));
        }
        if s.name() == "Debug" {
            for f in s.fields() {
                let value = f.text().unwrap_or_default();
                let done = [
                    "show_controllable",
                    "show_chain_control_data",
                    "show_material_props",
                ]
                .contains(&f.name());
                if done || ["", "false", "0"].contains(&value.trim()) {
                    continue;
                }
                let text = format!("parameter 'Debug/{}' is not ported yet", f.name());
                // very common, and it only prints
                if f.name() == "show_var_residual_norms" {
                    println!("Note: {text}; the norms of the variables are not printed.");
                } else {
                    return Err(Error::not_ported(text).at(&f.loc));
                }
            }
        }
        if !BLOCKS.contains(&s.name()) && (!empty || s.name() == "MetaNodalNormals") {
            let known = matches!(
                s.name(),
                "ActionComponents"
                    | "ApplyInputParametersTest"
                    | "MetaNodalNormals"
                    | "TestProblem"
                    | "Bounds"
                    | "Contact"
                    | "Correctors"
                    | "Covariance"
                    | "FVGradientMethods"
                    | "Testing"
                    | "DGDiffusionAction"
                    | "Distributions"
                    | "Executors"
                    | "FVBCs"
                    | "FVICs"
                    | "FVInterfaceKernels"
                    | "FVKernels"
                    | "Factory"
                    | "FluidProperties"
                    | "FunctorMaterials"
                    | "FVInterpolationMethods"
                    | "GeochemicalModelInterrogator"
                    | "GeometricSearch"
                    | "HDGKernels"
                    | "HybridizedKernels"
                    | "LinearFVBCs"
                    | "LinearFVKernels"
                    | "MeshModifiers"
                    | "ModifyMesh"
                    | "Modules"
                    | "NodalKernels"
                    | "ParameterStudy"
                    | "Physics"
                    | "PhysicsSystems"
                    | "Samplers"
                    | "Times"
                    | "DeprecatedBlock"
                    | "MoreAuxVariables"
                    | "BadKernels"
                    | "CheckMeshMetaData"
                    | "ConvectionDiffusion"
                    | "ProjectedStatefulMaterialStorage"
                    | "TimeSteppers"
                    | "FlowChannels"
                    | "GrayDiffuseRadiation"
                    | "MortarGapHeatTransfer"
                    | "RayBCs"
                    | "LotsOfAuxVariables"
                    | "RayKernels"
            );
            let e = if known {
                Error::not_ported(format!("the [{}] system is not ported yet", s.name()))
            } else {
                Error::input(format!(
                    "section '[{}]' does not have an associated Action; you likely misspelled the Action/section name or the app you are running does not support this Action/syntax",
                    s.name()
                ))
            };
            return Err(e.at(&s.loc));
        }
    }
    Ok(())
}

/// Builds only the mesh and writes it: to `to`, or to the name of the input file with `_in.e`.
/// Returns a description.
pub fn mesh_only(root: &Node, file: &Path, options: &Options, to: Option<&str>) -> Result<String> {
    let current = renamed::replace(root);
    let root = current.as_ref().map_or(root, |c| &c.0);
    sections(root)?;
    let r = Reader::new(root, file, options);
    let (mesh, _) = mesh::build(&r)?;
    if let Some(e) = r.unused.borrow().first() {
        return Err(e.clone());
    }
    warn(&r.warnings.borrow(), options.error_on_warning)?;
    let old_names = current.as_ref().map(|c| &c.1[..]).unwrap_or_default();
    warn(old_names, options.error_on_deprecated)?;
    warn(&r.deprecated.borrow(), options.error_on_deprecated)?;
    let path = match to {
        Some(t) => r.dir.join(t),
        None => {
            let stem = file.file_stem().unwrap_or_default().to_string_lossy();
            r.dir.join(format!("{stem}_in.e"))
        }
    };
    if !path.to_string_lossy().ends_with(".e") {
        let text = format!("writing the mesh to '{}' is not ported yet", path.display());
        return Err(Error::not_ported(text));
    }
    let (mut x, order) = mrs_io::Exodus::from_mesh(&mesh);
    if order.len() != mesh.n_elems() {
        let text = "Exodus output of blocks with mixed element types is not ported yet";
        return Err(Error::not_ported(text));
    }
    let ids = numbering::written(&r, &mesh, options.error_on_warning)?;
    x.results.elem_names = (ids.iter().map(|&k| mesh.integers[k].0.clone())).collect();
    let mut writer = mrs_io::Writer::create(&path, &x, &[])?;
    if !ids.is_empty() {
        numbering::write(&mut writer, &x, &order, &mesh, &ids)?;
    }
    Ok(format!(
        " Mesh Information:\n  elem_dimensions()={{{}}}\n  n_nodes()={}\n  n_elem()={}\n  n_subdomains()={}\n",
        mesh.dim,
        mesh.n_nodes(),
        mesh.n_elems(),
        mesh.blocks().len()
    ))
}

/// Choices for the assembly that hold for every mesh.
#[derive(Clone, Copy, Default)]
pub(crate) struct Numerics {
    /// Orders for volumes and sides, and whether weights may be negative.
    quadrature: (Option<usize>, Option<usize>, bool),
    /// Number of nodes among which searches on a moving mesh are done.
    patch: Option<usize>,
}

/// Prepares the assembly on a mesh.
pub(crate) fn assembler(
    mesh: &Arc<Mesh>,
    solution: &[VarSpec],
    aux: Vec<VarSpec>,
    ties: &periodic::Ties,
    env: &Env,
    physics: &Physics,
    numerics: Numerics,
) -> Result<Assembler> {
    // MOOSE's default quadrature is exact to twice the highest order used, plus one; nodal
    // auxiliary variables do not count
    let order = solution
        .iter()
        .chain(aux.iter().filter(|v| !v.fe.is_nodal()))
        .filter(|v| !v.fe.is_scalar())
        .map(|v| v.fe.default_quadrature_order())
        .max()
        .unwrap_or(0);
    let mut gaps = Vec::new();
    for g in &env.gaps {
        let id = |n: &String| {
            let text = format!("The boundary '{n}' of a gap does not exist in the mesh");
            mesh.boundary_id(n).ok_or_else(|| Error::input(text))
        };
        gaps.push(GapSpec {
            here: id(&g.here)?,
            paired: id(&g.paired)?,
            order: g.order,
            of: g.of,
            tolerance: g.tolerance,
            moved: g.moved,
            smoothing: g.smoothing,
            patch: numerics.patch,
        });
    }
    let (qo, qs, negative) = numerics.quadrature;
    let duals: Vec<bool> = solution.iter().chain(&aux).map(|v| v.dual).collect();
    Assembler::new(
        mesh.clone(),
        DofMap::tied(mesh, solution.to_vec(), ties)?,
        DofMap::new(mesh, aux)?,
        qo.unwrap_or(order),
        qs.unwrap_or(order),
        negative,
    )?
    .with_faces(physics)?
    .with_gaps(&gaps)?
    .with_mortar(&physics.interfaces, &duals)
}

/// Functions and functor materials by name.
pub(crate) fn functors_of(env: &Env) -> std::collections::BTreeMap<String, mrs_objects::Functor> {
    let of = |(n, f): (&String, &mrs_objects::FunctionRef)| {
        (n.clone(), mrs_objects::Functor::Function(f.clone()))
    };
    let made = (env.functors.iter()).map(|(n, d)| (n.clone(), d.functor.clone()));
    env.functions.iter().map(of).chain(made).collect()
}

/// Numbers and names of the elements and blocks of a mesh.
pub(crate) fn describe_mesh(env: &mut Env, mesh: &Arc<Mesh>) {
    let blocks = mesh.subdomain.iter().map(|&b| b as u64).collect();
    env.ids = (mesh.integers.iter().cloned())
        .chain([("subdomain_id".to_string(), blocks)])
        .map(|(n, ids)| (n, Arc::new(ids)))
        .collect();
    env.blocks = (mesh.subdomain.iter())
        .collect::<std::collections::BTreeSet<_>>()
        .into_iter()
        .map(|b| (*b, mesh.block_names.get(b).cloned().unwrap_or_default()))
        .collect();
    env.mesh = Some(mesh.clone());
}

/// Builds the problem described by `root`, which must be merged and expanded. `file` is the
/// path of the input file, `used` the parameters consumed by `${...}` expressions.
pub fn build(
    root: &Node,
    file: &Path,
    options: &Options,
    used: &std::collections::HashSet<String>,
) -> Result<(Problem, Executioner)> {
    let current = renamed::replace(root);
    let root = current.as_ref().map_or(root, |c| &c.0);
    let old_names = current.as_ref().map(|c| &c.1[..]).unwrap_or_default();
    sections(root)?;
    let given = Reader::new(root, file, options);
    let radiation = radiation::read(&given)?;
    let expanded = contact::expand(&given)?;
    let root = expanded.as_ref().unwrap_or(root);
    let mut r = Reader {
        unused: given.unused,
        warnings: given.warnings,
        deprecated: given.deprecated,
        ..Reader::new(root, file, options)
    };
    let normals = normals::expand(&r)?;
    r.root = normals.as_ref().map_or(root, |n| &n.1);
    let root = r.root;
    let divided = match radiation.is_empty() {
        true => None,
        false => Some(radiation::patches(&r, &radiation)?),
    };
    r.root = divided.as_ref().unwrap_or(root);
    let root = r.root;
    if let Some(b) = root.find("Application").or(root
        .find("Problem")
        .filter(|b| b.sections().next().is_some()))
    {
        return Err(
            Error::not_ported(format!("[{}] objects are not ported yet", b.name())).at(&b.loc),
        );
    }
    let child = options.child.as_ref();
    let (mesh, frame) = mesh::for_app(&r, child)?;
    let coord = frame.coord;
    warn(&r.warnings.take(), options.error_on_warning)?;
    let radiating = match radiation.is_empty() {
        true => None,
        false => Some(radiation::objects(root, &mesh, &radiation)?),
    };
    r.root = radiating.as_ref().unwrap_or(root);
    let root = r.root;
    r.tags = tags::names(root)?;
    tags::check_kernels(root, &r.tags)?;
    let mesh = Arc::new(mesh);
    let adaptive = adapt::read(&r)?;

    // variables, and the objects written inside their blocks
    let mut inline = Vec::new();
    let (solution, fields) = variables(&r, &mesh, "Variables", &mut inline)?;
    let (mut aux, aux_fields) = variables(&r, &mesh, "AuxVariables", &mut inline)?;
    numbering::show(&r, &mesh, &solution, &mut aux, &mut inline)?;
    if let Some(a) = &adaptive {
        for v in adapt::variables(a, &mesh)? {
            if aux.iter().any(|a| a.name == v.name) {
                let text = format!("Variable '{}' already exists", v.name);
                return Err(Error::input(text));
            }
            aux.push(v);
        }
    }
    if let Some(v) = aux
        .iter()
        .find(|v| solution.iter().any(|s| s.name == v.name))
    {
        return Err(Error::input(format!(
            "Cannot have an auxiliary variable and a solver variable with the same name: {}",
            v.name
        )));
    }

    // the parameters of the objects may depend on the class
    if let Some(e) = root.find("Executioner")
        && let Some(t) = e.str("type")
        && run::schema(&t).is_none()
    {
        return Err(unknown_object(&t, "Executioner", &e.loc));
    }
    let functions = r.objects("Functions", &[Base::Function])?;
    let kernels = r.objects("Kernels", &[Base::Kernel])?;
    let scalar_kernels = r.objects("ScalarKernels", &[Base::ScalarKernel])?;
    let nodal_kernels = r.objects("NodalKernels", &[Base::NodalKernel])?;
    scalars_overlap(&kernels, &scalar_kernels, &solution, &mesh)?;
    let mut aux_scalars = r.objects("AuxScalarKernels", &[Base::AuxScalarKernel])?;
    let bcs = r.objects("BCs", &[Base::IntegratedBc, Base::NodalBc])?;
    let dg_kernels = r.objects("DGKernels", &[Base::DgKernel])?;
    let sources = r.objects("DiracKernels", &[Base::DiracKernel])?;
    let interface_kernels = r.objects("InterfaceKernels", &[Base::InterfaceKernel])?;
    let mut functor_materials = r.objects("FunctorMaterials", &[Base::FunctorMaterial])?;
    let mut materials = r.objects(
        "Materials",
        &[
            Base::Material,
            Base::InterfaceMaterial,
            Base::FunctorMaterial,
        ],
    )?;
    functor_materials.extend(materials.extract_if(.., |m| m.class.base == Base::FunctorMaterial));
    let interface_materials: Vec<Item> = materials
        .extract_if(.., |m| m.class.base == Base::InterfaceMaterial)
        .collect();
    let mut aux_kernels = r.objects("AuxKernels", &[Base::AuxKernel])?;
    let mut postprocessors = r.objects("Postprocessors", &[Base::Postprocessor])?;
    let mut users = r.objects(
        "UserObjects",
        &[
            Base::UserObject,
            Base::Postprocessor,
            Base::VectorPostprocessor,
        ],
    )?;
    let divisions = r.objects("MeshDivisions", &[Base::MeshDivision])?;
    let mut lists = r.objects("Positions", &[Base::Positions])?;
    // a postprocessor may also be written in [UserObjects]
    postprocessors.extend(users.extract_if(.., |u| u.class.base == Base::Postprocessor));
    users.extend(r.objects("VectorPostprocessors", &[Base::VectorPostprocessor])?);
    users.extend(r.objects("Reporters", &[Base::Reporter])?);
    let constraints = r.objects("Constraints", &[Base::Constraint, Base::Mortar])?;
    let dampers = r.objects("Dampers", &[Base::Damper])?;
    let mut ics = r.objects("ICs", &[Base::Ic, Base::ScalarIc])?;
    for i in (inline.into_iter()).filter(|i| r.steered || i.p.bool("enable").unwrap_or(true)) {
        match i.class.base {
            Base::AuxKernel => aux_kernels.push(i),
            Base::AuxScalarKernel => aux_scalars.push(i),
            _ => ics.push(i),
        }
    }

    let is_vector = |u: &Item| u.class.base == Base::VectorPostprocessor;
    lists.append(&mut users);
    let users = lists;
    let slots = [&postprocessors, &users].map(|v| {
        (v.iter())
            .map(|i| (i.p.name.clone(), is_vector(i)))
            .collect::<Vec<_>>()
    });
    postprocessors.extend(users);
    let objects = Objects {
        functions,
        kernels,
        scalar_kernels,
        nodal_kernels,
        functor_materials,
        aux_scalars,
        bcs,
        dg_kernels,
        sources,
        interface_kernels,
        materials,
        interface_materials,
        aux_kernels,
        postprocessors,
        ics,
        dampers,
        constraints,
        divisions,
        indicators: Vec::new(),
        markers: Vec::new(),
        active: None,
    };
    let mut objects = objects;
    let mut limited: Vec<(String, Vec<String>)> = Vec::new();
    let mut adaptivity = None;
    let mut tags = None;
    if let Some(mut a) = adaptive {
        tags = Some(adapt::tags(&a)?);
        limited.extend(adapt::outputs(&a));
        let forest = r.forest.take();
        let forest = forest.map_or_else(|| mrs_mesh::Forest::new(&mesh), Ok)?;
        adaptivity = Some(adapt::schedule(&a, forest, &solution)?);
        objects.indicators.append(&mut a.indicators);
        objects.markers.append(&mut a.markers);
    }
    let objects = objects;
    if root
        .str("Executioner/residual_and_jacobian_together")
        .as_deref()
        == Some("true")
    {
        let nodal = |i: &&Item| !i.p.declares("primary_variable");
        let without = if !objects.scalar_kernels.is_empty() {
            Some("ScalarKernels")
        } else if !objects.nodal_kernels.is_empty() {
            Some("NodalKernels")
        } else if objects.constraints.iter().any(|i| nodal(&i)) {
            Some("nodal constraints")
        } else {
            None
        };
        if let Some(kind) = without {
            return Err(Error::input(format!(
                "residual_and_jacobian_together does not yet support {kind}. Their contributions would be silently dropped. Please use residual_and_jacobian_together = false"
            )));
        }
    }
    let names = |v: &[VarSpec]| v.iter().map(|v| v.name.clone()).collect::<Vec<_>>();
    let mut env = Env {
        solution: names(&solution),
        aux: names(&aux),
        fields: fields
            .iter()
            .cloned()
            .map(|(n, k, v)| (n, (k, v.map(Coupled::Sol).collect())))
            .chain(
                aux_fields
                    .into_iter()
                    .map(|(n, k, v)| (n, (k, v.map(Coupled::Aux).collect()))),
            )
            .collect(),
        nodal: [&solution, &aux].map(|v| v.iter().map(|v| v.fe.is_nodal()).collect()),
        orders: solution.iter().map(|v| v.fe.order).collect(),
        aux_orders: aux.iter().map(|v| v.fe.order).collect(),
        coord,
        refined: r.refinements > 0
            || (root.str("Mesh/uniform_refine")).is_some_and(|n| n.trim() != "0"),
        postprocessors: slots[0].iter().map(|s| s.0.clone()).collect(),
        preic: (objects.postprocessors.iter())
            .filter(|i| i.p.bool("force_preic").unwrap_or(false))
            .map(|i| i.p.name.clone())
            .collect(),
        users: slots[1].clone(),
        dir: r.dir.clone(),
        dim: mesh.dim,
        tags: r.tags.clone(),
        strict: options.error_on_warning,
        ..Env::default()
    };
    let flat = |i: &usize| !env.nodal[0][*i] && env.orders[*i] == 0;
    let flat: Vec<String> = (0..env.solution.len())
        .filter(flat)
        .map(|i| env.solution[i].clone())
        .collect();
    transfers::check_targets(&r, &flat)?;
    describe_mesh(&mut env, &mesh);
    env.displacements = r.displacements()?;
    if let Some(b) = r.root.find("Problem") {
        run::problem_type(b)?;
    }
    env.deprecated.extend_from_slice(old_names);
    env.deprecated.append(&mut r.deprecated.borrow_mut());
    for i in &objects.postprocessors {
        mrs_objects::prepare(i.class, &i.p, &mut env)?;
    }
    let outputs = run::outputs(&r, file, options, env.mesh.as_deref())?;
    env.warnings.append(&mut r.warnings.borrow_mut());
    let origin = run::origin(&r, file, options, &outputs)?;
    let going = (options.child.as_ref().and_then(|c| c.going))
        .or_else(|| origin.as_ref().map(|o| o.recover));
    let recover = going == Some(true);
    let base = run::file_base(&r, file, options);
    let given = match recover {
        true => Vec::new(),
        false => initial::from_file(&r, &mesh, &env, [&solution, &aux])?,
    };
    if going.is_some() && !given.is_empty() {
        return Err(Error::input(
            "Checkpoint recovery and restart and exodus restart are all mutually exclusive.",
        ));
    }
    if recover && r.steered {
        return Err(Error::not_ported(
            "recovering a run with controls is not ported yet",
        ));
    }
    if !recover {
        initial::check(&r, &objects.ics, going.is_some(), &given)?;
    }
    let (everything, print) = run::material_output(&r)?;
    let kinds: Vec<_> = (outputs.iter())
        .map(|o| (o.name.clone(), o.format))
        .collect();
    let set = Setting {
        mesh: &mesh,
        solution: &solution,
        outputs: &kinds,
        everything: everything.as_deref(),
        print,
    };
    let controls = control::inputs(&r)?;
    let chain = chain::declare(&controls, &mut env)?;
    let show_chain = (root.str("Debug/show_chain_control_data"))
        .is_some_and(|v| mrs_hit::to_bool(&v) == Some(true));
    // where a control starts from when it repeats the construction
    let start = (r.steered || adaptivity.is_some()).then(|| Start {
        env: env.clone(),
        aux: aux.clone(),
        solution: solution.clone(),
        mesh: mesh.clone(),
        outputs: kinds.clone(),
        everything: everything.clone(),
        controls,
        show_chain,
        numerics: Numerics::default(),
        transfers: Vec::new(),
        wraps: Vec::new(),
        adaptive: tags,
    });
    let Made {
        mut physics,
        aux: mut aux_terms,
        pps: mut pp_terms,
        pp_order,
        ics: ic_terms,
        dampers,
        ties: tie_terms,
        hidden,
        requests,
        readers,
        declared,
        side_users,
        facing,
        interface_properties,
        saves,
        indicators,
        markers,
    } = objects.make(&set, None, &mut env, &mut aux)?;
    if properties::wanted(&r) {
        let text = properties::report(&objects.materials, &declared, &requests, &mesh);
        println!("{text}");
    }
    let run = run::read(&r, options, &mut env)?;
    material_coverage(&physics, &mesh, &run.material_coverage.blocks(&mesh)?)?;
    check_properties(&declared, &requests, &mesh)?;

    let wraps = periodic::read(&r, &mesh, &solution, &env)?;
    let ties = periodic::ties(&wraps, &mesh, solution.len())?;
    if let Some(a) = &mut adaptivity {
        a.forest.wraps.clone_from(&wraps);
        let what = if normals.is_some() {
            Some("[NodalNormals]")
        } else if going.is_some() {
            Some("a restarted or recovered run")
        } else if outputs
            .iter()
            .any(|o| o.format == mrs_exec::Format::Checkpoint && o.interval != usize::MAX)
        {
            Some("checkpoints")
        } else {
            None
        };
        if !(env.remembered.is_empty()
            || objects.interface_kernels.is_empty() && objects.dg_kernels.is_empty())
        {
            return Err(Error::input(
                "Stateful neighbor material properties do not work with mesh adaptivity",
            ));
        }
        if let Some(what) = what {
            let text = format!("a mesh that changes together with {what} is not ported yet");
            return Err(Error::not_ported(text));
        }
    }
    for (on, check) in [On::Nodes, On::Sides].iter().zip(run.boundary_variables) {
        for r in readers.iter().filter(|r| check && r.on == *on) {
            r.check(&mesh, (&solution, &aux))?;
        }
    }
    if run.side_properties {
        for (i, props) in &side_users {
            let on = boundaries(&i.p, &mesh)?.unwrap_or_default();
            for (m, declares, at) in &interface_properties {
                if let Some(p) = declares.iter().find(|p| props.contains(p))
                    && on.iter().any(|b| at.contains(b))
                {
                    return Err(i.p.err("boundary", format_args!("Side user object '{}' consumes material property '{p}', which is declared by interface material '{m}'. Side user objects do not execute in an interface material context.", i.p.name)));
                }
            }
        }
    }
    if run.interfaces {
        for (k, on, v, there) in &facing {
            orientation(k, &mesh, on, (&solution[*v], *there), (&solution, &aux))?;
        }
    }

    let numerics = Numerics {
        quadrature: run.quadrature,
        patch: r.patch()?,
    };
    let mut start = start;
    if let Some(s) = &mut start {
        s.numerics = numerics;
        s.wraps = wraps;
        s.transfers = transfers::switches(&r)?;
    }
    let mut asm = assembler(&mesh, &solution, aux, &ties, &env, &physics, numerics)?;
    if let Some(text) = asm.mortar_warning() {
        env.warnings.push(text.into());
    }
    env.warnings
        .extend(asm.locate_points(&physics.points, None)?);
    objects.drop_disabled(&mut physics, &mut aux_terms, &mut pp_terms)?;
    let covered = run.kernel_coverage.blocks(&mesh)?;
    if run.solver.solve && run.kernel_check && !covered.is_empty() {
        coverage(&physics, &solution, asm.mesh(), &covered)?;
    }
    let mut problem = Problem::new(asm, physics);
    problem.frame = frame;
    problem.aux = aux_terms;
    problem.divisions = env.divisions.clone();
    problem.functors = functors_of(&env);
    problem.pps = pp_terms;
    problem.pp_order = pp_order;
    problem.ics = ic_terms;
    problem.dampers = dampers;
    problem.ties = tie_terms;
    problem.keep(saves);
    problem.adaptivity = adaptivity;
    (problem.indicators, problem.markers) = (indicators, markers);
    problem.options = run.solver;
    problem.criteria = run.criteria.all;
    problem.nonlinear_criterion = run.criteria.nonlinear;
    problem.fixed = run.criteria.fixed;
    problem.verbose = run.verbose;
    match &run.scaling {
        Some(s) if s.without_matrix => env.warnings.push("Executioner/automatic_scaling: Automatic scaling isn't implemented for the case where you do not have a preconditioning matrix. No scaling will be applied".into()),
        Some(s) => problem.scaling = Some(s.resolve(&solution, &fields)?),
        None => {}
    }
    problem.check_aux_state = run.check_aux_state;
    problem.options.infinite_after = env.infinite_after;
    problem.verbose_apps = run.verbose_apps;
    problem.variables = (env.fields.iter())
        .map(|(n, (_, v))| (n.clone(), v.clone()))
        .collect();
    problem.error_on_warning = options.error_on_warning;
    problem.outputs = outputs;
    problem.origin = origin;
    problem.failure = env.failure.clone();
    problem.execution = env.execution.clone();
    problem.given = given.into_iter().map(|g| (g.var, g.values)).collect();
    if let Some((p, _)) = normals.as_ref().filter(|_| going.is_none()) {
        let values = normals::values(p, &problem.asm, &mesh, &env.aux)?;
        problem.given.extend(values);
    }
    problem.remembered = (env.remembered.iter().zip(&env.ages))
        .map(|(&o, &states)| {
            let slot = env.props.slots.iter().find(|s| s.1.0 == o);
            let name = slot.map_or_else(|| o.to_string(), |s| s.0.clone());
            let by = objects.materials.iter().zip(&declared);
            let by = by.filter(|(_, d)| d.0.contains(&name));
            mrs_exec::Remembered {
                states,
                kind: match env.props.kinds.get(&name) {
                    Some(mrs_objects::Kind::Other) => "int".into(),
                    _ => "Real".into(),
                },
                by: by
                    .map(|(i, _)| format!("{} \"{}\"", i.class.name, i.p.name))
                    .collect(),
                name,
            }
        })
        .collect();
    // a vector or array variable is shown or hidden with all its components
    let names = |list: &mut Vec<String>| {
        for (n, (_, v)) in &env.fields {
            if list.contains(n) {
                list.extend(v.iter().filter_map(|c| match *c {
                    Coupled::Sol(i) => env.solution.get(i).cloned(),
                    Coupled::Aux(i) => env.aux.get(i).cloned(),
                    Coupled::Const(_) => None,
                }));
            }
        }
    };
    let exists = |n: &String| {
        n.contains(['*', '?', '/'])
            || env.fields.contains_key(n)
            || env.solution.iter().chain(&env.aux).any(|v| v == n)
            || problem.pps.iter().any(|p| p.name == *n)
    };
    // variables that name the outputs they appear in
    for block in ["Variables", "AuxVariables"] {
        for v in root.find(block).map_or(Ok(vec![]), |b| r.active(b))? {
            if let Some(o) = v.str("outputs") {
                let o = o.split_whitespace().map(String::from).collect();
                limited.push((v.name().to_string(), o));
            }
        }
    }
    for o in &mut problem.outputs {
        let shown = o.show.iter().flatten();
        let mut unknown: Vec<&str> = (shown.clone().chain(&o.hide))
            .filter(|n| !exists(n))
            .map(|n| &**n)
            .collect();
        unknown.sort_unstable();
        unknown.dedup();
        if !unknown.is_empty() {
            return Err(Error::input(format!(
                "Output(s) do not exist (must be variable, scalar, postprocessor, or vector postprocessor): {}",
                unknown.join(" ")
            )));
        }
        let mut both: Vec<&str> = shown.filter(|n| o.hide.contains(n)).map(|n| &**n).collect();
        both.sort_unstable();
        if !both.is_empty() {
            return Err(Error::input(format!(
                "Output(s) specified to be both shown and hidden: {}",
                both.join(" ")
            )));
        }
        o.hide
            .extend(hidden.get(&o.name).cloned().unwrap_or_default());
        for (v, list) in &limited {
            if !list.iter().any(|l| *l == o.name || l == "all") {
                o.hide.push(v.clone());
            }
        }
        names(&mut o.hide);
        if let Some(s) = &mut o.show {
            names(s);
        }
    }
    let written = &problem.outputs;
    for p in &problem.pps {
        let known = |n: &String| n == "none" || written.iter().any(|o| o.name == *n);
        if let Some(n) = p.outputs.iter().find(|n| !known(n)) {
            return Err(Error::input(format!(
                "{}: The output object '{n}' is not a defined output object.",
                p.name
            )));
        }
    }
    run::schedules(&r, &mut problem.outputs, |o| {
        let to = |p: &&PpTerm| p.outputs.is_empty() || p.outputs.contains(&o.name);
        let mut own = problem.pps.iter().filter(to);
        let user = |p: &PpTerm| matches!(p.obj, mrs_objects::Postprocessor::User(_));
        let maps = [problem.asm.dofs(), problem.asm.aux()];
        let scalars = (maps.iter().flat_map(|m| &m.vars)).any(|v| v.fe.is_scalar());
        [
            own.clone().any(|p| !user(p)),
            scalars,
            own.any(|p| p.reporter.is_some()),
        ]
    })?;
    let screens = (problem.outputs.iter())
        .filter(|o| o.screen && o.format == mrs_exec::Format::Console)
        .count();
    if screens > 1 {
        env.warnings.push(format!("Multiple ({screens}) Console output objects are writing to the screen, this will likely cause duplicate messages printed."));
    }
    for o in problem.outputs.iter().filter(|o| !o.kinds[0]) {
        for p in problem.pps.iter().filter(|p| p.outputs.contains(&o.name)) {
            env.warnings.push(format!("The post-processor '{}' has requested to be output by the '{}' output, but post-processor output is disabled for that output object", p.name, o.name));
        }
    }
    if let Some(c) = child {
        let (factor, vars, pps) = &c.relaxation;
        problem.fixed.under_parent = convergence::transform(*factor, vars, pps, &env)?;
        problem.fixed.check_parent()?;
    }
    let mut executioner = run.executioner;
    if let Executioner::Transient(x) = &executioner {
        problem.step_tolerance = x.tolerance;
    }
    if let Some(c) = child {
        multiapps::settle(&mut problem, c);
    }
    if let Some(start) = start {
        let controller = control::read(
            objects,
            start,
            &mut env,
            &mut executioner,
            (problem.options.solve, options.error_on_warning),
        )?;
        problem.fields.chain_old.clone_from(&chain);
        problem.fields.chain = chain;
        problem.idle = controller.idle();
        problem.steer = Some(Box::new(controller));
    }
    if !options.allow_unused {
        let mut all = r.unused.take();
        for f in root.fields().filter(|f| !used.contains(f.name())) {
            all.push(Error::input(format!("unused parameter '{}'", f.name())).at(&f.loc));
        }
        if !all.is_empty() {
            let text: Vec<String> = all.iter().map(Error::to_string).collect();
            return Err(Error::input(text.join("\n")));
        }
    }
    for name in env.functions.keys() {
        if mrs_objects::inline_function(name).is_some() {
            env.warnings.push(format!("Function name '{name}' can be interpreted as a parsed function expression. This can be problematic."));
        }
    }
    for (list, error) in [
        (&env.warnings, options.error_on_warning),
        (&env.deprecated, options.error_on_deprecated),
        (&env.remarks, false),
    ] {
        warn(list, error)?;
    }
    // applications may lie at the positions of an object
    problem.fields.held = std::mem::take(&mut env.started);
    if let Some(apps) = multiapps::read(&r, options, &base, &problem, going)? {
        problem.apps = Some(Box::new(apps));
    } else if problem.frame.changes_shape() && options.child.is_none() {
        return Err(Error::input(
            "Coordinate transformation parameters, listed below, are only to be used in the context of application to application field transfers at this time. The mesh is not modified by these parameters within an application.\nYou should likely use a 'TransformGenerator' in the [Mesh] block to achieve the desired mesh modification.\n\n(alpha_rotation, beta_rotation, gamma_rotation, length_unit, scale_factor, up_direction)",
        ));
    }
    warn(&r.warnings.take(), options.error_on_warning)?;
    Ok((problem, executioner))
}

/// Prints warnings, or fails with the first one.
fn warn(list: &[String], error: bool) -> Result<()> {
    for w in list {
        if error {
            return Err(Error::input(w));
        }
        println!("*** Warning ***\n{w}\n");
    }
    Ok(())
}

fn wrong(i: &Item) -> Error {
    i.p.obj_err("the class was registered with the wrong constructor")
}

/// The term of an object on its own variable `var`, and those on other variables.
/// Whether an object asks for the displaced mesh.
fn moves(p: &InputParameters) -> Result<bool> {
    Ok(p.declares("use_displaced_mesh") && p.bool("use_displaced_mesh")?)
}

fn terms(
    i: &Item,
    var: usize,
    obj: Box<dyn WeakObj>,
    extra: Vec<(Coupled, Box<dyn WeakObj>)>,
    ids: &[i32],
) -> Result<Vec<Term>> {
    let old = i.p.declares("implicit") && !i.p.bool("implicit")?;
    if old && i.class.time {
        return Err(Error::not_ported(
            "time derivatives with 'implicit = false' are not ported yet",
        )
        .at(i.p.loc_of("implicit")));
    }
    std::iter::once((Coupled::Sol(var), obj))
        .chain(extra)
        .map(|(v, obj)| match v {
            Coupled::Sol(var) => Ok(Term {
                name: i.p.name.clone(),
                obj,
                var,
                ids: ids.to_vec(),
                time: i.class.time,
                old,
                moved: moves(&i.p)?,
                lump: i.p.declares("lumping") && i.p.bool("lumping")?,
                flux: false,
                tags: i.tags,
            }),
            _ => Err(i
                .p
                .obj_err("the coupled scalar variable must be a nonlinear variable")),
        })
        .collect()
}

/// A source at points. Points at the same place count once, or with their number.
fn point_term(
    i: &Item,
    term: Term,
    points: &[[f64; 3]],
    moving: Option<mrs_objects::Moving>,
) -> Result<PointTerm> {
    let once = i.p.bool("drop_duplicate_points").unwrap_or(false);
    let mut at: Vec<([f64; 3], f64)> = Vec::new();
    for p in points {
        let same = |q: &[f64; 3]| (0..3).map(|k| (p[k] - q[k]).powi(2)).sum::<f64>() < 1e-12;
        match at.iter_mut().find(|q| same(&q.0)) {
            Some(q) if !once => q.1 += 1.0,
            Some(_) => {}
            None => at.push((*p, 1.0)),
        }
    }
    let missing = match &*i.p.option("point_not_found_behavior")? {
        "ERROR" => Missing::Error,
        "WARNING" => Missing::Warn,
        _ => Missing::Ignore,
    };
    Ok(PointTerm {
        term,
        at,
        missing,
        moving,
    })
}

/// The objects, once per component of the variable they act on.
fn components<'a>(items: &'a [Item], env: &mut Env) -> Result<Vec<(&'a Item, usize)>> {
    let mut out = Vec::new();
    for i in items {
        let b = Build::new(&i.p, env);
        b.check_field(i.class.field)?;
        out.extend((0..b.count()?).map(|c| (i, c)));
    }
    Ok(out)
}

/// Index of the variable an object acts on.
fn own_variable(b: &Build, solution: bool) -> Result<usize> {
    let name = b.p.str("variable")?;
    match (b.variable()?, solution) {
        (Coupled::Sol(i), true) | (Coupled::Aux(i), false) => Ok(i),
        (Coupled::Const(_), _) => Err(b
            .p
            .err("variable", "a variable name is needed here, not a number")),
        (_, true) => Err(b.p.err(
            "variable",
            format_args!("No solver variable named {name} found. Did you specify an auxiliary variable when you meant to specify a solver variable?"),
        )),
        (_, false) => Err(b.p.err(
            "variable",
            format_args!("Variable '{name}' does not exist in this system"),
        )),
    }
}

/// The boundaries of an interface object.
fn interface(i: &Item, mesh: &Mesh) -> Result<Vec<i32>> {
    boundaries_on(&i.p, mesh, false)?.ok_or_else(|| {
        i.p.obj_err(
            "In order to use an interface object, you must specify a boundary where it will live.",
        )
    })
}

/// Refuses an interface kernel that would not act on some faces of its boundary because a
/// variable does not exist on the side where the kernel reads it.
fn orientation(
    i: &Item,
    mesh: &Mesh,
    on: &[i32],
    (own, there): (&VarSpec, Coupled),
    (solution, aux): (&[VarSpec], &[VarSpec]),
) -> Result<()> {
    let there = match there {
        Coupled::Sol(v) => &solution[v],
        Coupled::Aux(v) => &aux[v],
        Coupled::Const(_) => return Ok(()),
    };
    let beyond = mesh.neighbors();
    let name = |b: i32| match mesh.block_names.get(&b) {
        Some(n) if !n.is_empty() => n.clone(),
        _ => b.to_string(),
    };
    for id in on {
        let set = mesh.side_sets.get(id).map_or(&[][..], |s| &s[..]);
        let sides: std::collections::BTreeSet<(u32, u8)> = set.iter().copied().collect();
        // pairs of blocks, and whether the other side of the face is in the set too
        let mut pairs = std::collections::BTreeSet::new();
        for &(e, s) in set {
            if let Some(n) = beyond[e as usize][s as usize] {
                let back = (beyond[n as usize].iter())
                    .position(|x| *x == Some(e))
                    .is_some_and(|t| sides.contains(&(n, t as u8)));
                let block = |e: u32| mesh.subdomain[e as usize];
                pairs.insert((block(e), block(n), back));
            }
        }
        let valid = |a: &VarSpec, b: &VarSpec, (x, y, both): (i32, i32, bool)| {
            a.on_block(x) && b.on_block(y) || both && a.on_block(y) && b.on_block(x)
        };
        let list = |keep: &dyn Fn((i32, i32, bool)) -> bool| -> Vec<String> {
            (pairs.iter().filter(|p| keep(**p)))
                .map(|p| format!("{} -> {}", name(p.0), name(p.1)))
                .collect()
        };
        let failing = list(&|p| !valid(own, there, p));
        if failing.is_empty() {
            continue;
        }
        let flipped = list(&|p| !valid(own, there, p) && valid(there, own, p));
        let mut hint = String::new();
        if !flipped.is_empty() {
            let advice = if pairs.iter().all(|p| valid(there, own, *p)) {
                "; swap 'variable' and 'neighbor_var', or reverse the orientation of the boundary."
            } else {
                "; reverse the orientation of the boundary on those pairs."
            };
            hint = format!(
                "\nThe variables appear to be flipped relative to the boundary orientation on block pair(s) {}{advice}",
                flipped.join(", ")
            );
        }
        let boundary = mesh
            .boundary_names
            .get(id)
            .cloned()
            .unwrap_or(id.to_string());
        return Err(i.p.err("boundary", format_args!("The interface kernel will not contribute on all or part of boundary '{boundary}': 'variable' ({}) must be defined on the primary (element) side and 'neighbor_var' ({}) on the secondary (neighbor) side of each face. Failing block pair(s) (primary -> secondary): {}.{hint}", own.name, there.name, failing.join(", "))));
    }
    Ok(())
}

/// Blocks on the far side of each boundary.
fn blocks_behind(mesh: &Mesh) -> BTreeMap<i32, Vec<i32>> {
    let beyond = mesh.neighbors();
    let of = |set: &Vec<(u32, u8)>| {
        let next = |x: &(u32, u8)| beyond[x.0 as usize][x.1 as usize];
        let mut b: Vec<i32> = (set.iter().filter_map(next))
            .map(|e| mesh.subdomain[e as usize])
            .collect();
        b.sort_unstable();
        b.dedup();
        b
    };
    mesh.side_sets
        .iter()
        .map(|(id, set)| (*id, of(set)))
        .collect()
}

/// The properties an interface object reads on its two sides.
fn face_requests(
    b: &Build,
    mesh: &Mesh,
    behind: &BTreeMap<i32, Vec<i32>>,
    on: &[i32],
) -> [Request; 2] {
    let here = Request::new(b, &side_blocks(mesh, on), Some(on));
    let there = Request {
        props: b.used_there.clone(),
        past: Vec::new(),
        by: b.p.name.clone(),
        path: b.p.path.clone(),
        blocks: on
            .iter()
            .filter_map(|i| behind.get(i))
            .flatten()
            .copied()
            .collect(),
        boundaries: None,
    };
    [here, there]
}

/// Blocks an object acts on; by default those of its variable.
fn object_blocks(p: &InputParameters, mesh: &Mesh, var: &VarSpec) -> Result<Vec<i32>> {
    let mut ids = mesh
        .resolve_blocks(&p.strs("block"))
        .map_err(|e| e.at(p.loc_of("block")))?;
    if p.is_set("block") {
        if ids.iter().any(|&b| !var.on_block(b)) {
            return Err(p.err(
                "block",
                format_args!("The 'block' parameter of the object '{}' must be a subset of the 'block' parameter of the variable '{}'", p.name, var.name),
            ));
        }
    } else {
        ids.retain(|&b| var.on_block(b));
    }
    Ok(ids)
}

/// Checks that the variables an object reads exist wherever it acts.
fn check_coupled(b: &Build, ids: &[i32], solution: &[VarSpec], aux: &[VarSpec]) -> Result<()> {
    for (_, name, v) in b.read.borrow().iter() {
        let on = match v {
            Coupled::Sol(v) => &solution[*v],
            Coupled::Aux(v) => &aux[*v],
            Coupled::Const(_) => continue,
        };
        if !on.fe.is_scalar() && ids.iter().any(|&i| !on.on_block(i)) {
            return Err(b.p.obj_err(format_args!("The 'block' parameter of the object '{}' must be a subset of the 'block' parameter of the variable '{name}'", b.p.name)));
        }
    }
    Ok(())
}

fn boundaries(p: &InputParameters, mesh: &Mesh) -> Result<Option<Vec<i32>>> {
    if !p.is_set("boundary") {
        return Ok(None);
    }
    mesh.resolve_boundaries(&p.strs("boundary"))
        .map(Some)
        .map_err(|e| e.at(p.loc_of("boundary")))
}

/// [`boundaries`] of an object that lives on nodes or on sides, with the message of
/// `BoundaryRestrictable` if the mesh has no such set.
fn boundaries_on(p: &InputParameters, mesh: &Mesh, nodal: bool) -> Result<Option<Vec<i32>>> {
    let names = p.strs("boundary");
    if names.iter().any(|n| n == "ANY_BOUNDARY_ID") {
        return boundaries(p, mesh);
    }
    let sides = |id: &i32| mesh.side_sets.contains_key(id);
    let nodes = |id: &i32| mesh.node_sets.contains_key(id);
    // unknown names get the numbers after the last one
    let last = mesh.side_sets.keys().chain(mesh.node_sets.keys()).max();
    let mut next = last.map_or(0, |i| i + 1);
    let (mut missing, mut other) = (Vec::new(), Vec::new());
    for n in &names {
        let id = mesh.boundary_id(n).unwrap_or_else(|| {
            next += 1;
            next - 1
        });
        if if nodal { nodes(&id) } else { sides(&id) } {
            continue;
        }
        let text = id.to_string();
        missing.push(if *n == text {
            text.clone()
        } else {
            format!("{n} ({id})")
        });
        if sides(&id) || nodes(&id) {
            other.push(text);
        }
    }
    if missing.is_empty() {
        return boundaries(p, mesh);
    }
    let (here, there) = if nodal {
        ("node", "side")
    } else {
        ("side", "node")
    };
    let mut text = format!(
        "the following {here} sets (ids) do not exist on the mesh: {}",
        missing.join(", ")
    );
    if !other.is_empty() {
        let all = other.join(", ");
        text += &match other.len() {
            1 => format!(
                "\n\nThe following boundary id exists as a {there} set but is being requested as a {here} set: {all}"
            ),
            _ => format!(
                "\n\nThe following boundary ids exist as {there} sets but are being requested as {here} sets: {all}"
            ),
        };
        if !nodal {
            text += "\n\nTry setting Mesh/construct_side_list_from_node_list=true if you want side sets constructed from node sets.";
        }
    }
    Err(p.err("boundary", text))
}

/// Blocks of the elements that carry sides of the given boundaries.
fn side_blocks(mesh: &Mesh, ids: &[i32]) -> Vec<i32> {
    let sides = ids.iter().filter_map(|b| mesh.side_sets.get(b)).flatten();
    let mut v: Vec<i32> = sides.map(|&(e, _)| mesh.subdomain[e as usize]).collect();
    v.sort_unstable();
    v.dedup();
    v
}

/// Name, kind and range of components of a vector or array variable.
type Fields = Vec<(String, Field, std::ops::Range<usize>)>;

/// Orders from ten.
const HIGHER: [&str; 34] = [
    "TENTH",
    "ELEVENTH",
    "TWELFTH",
    "THIRTEENTH",
    "FOURTEENTH",
    "FIFTEENTH",
    "SIXTEENTH",
    "SEVENTEENTH",
    "EIGHTEENTH",
    "NINETEENTH",
    "TWENTIETH",
    "TWENTYFIRST",
    "TWENTYSECOND",
    "TWENTYTHIRD",
    "TWENTYFOURTH",
    "TWENTYFIFTH",
    "TWENTYSIXTH",
    "TWENTYSEVENTH",
    "TWENTYEIGHTH",
    "TWENTYNINTH",
    "THIRTIETH",
    "THIRTYFIRST",
    "THIRTYSECOND",
    "THIRTYTHIRD",
    "THIRTYFOURTH",
    "THIRTYFIFTH",
    "THIRTYSIXTH",
    "THIRTYSEVENTH",
    "THIRTYEIGHTH",
    "THIRTYNINTH",
    "FORTIETH",
    "FORTYFIRST",
    "FORTYSECOND",
    "FORTYTHIRD",
];

/// Reads a block of variables. Vector and array variables become one scalar variable per
/// component, named as MOOSE writes them to Exodus files.
fn variables(
    r: &Reader,
    mesh: &Mesh,
    name: &str,
    inline: &mut Vec<Item>,
) -> Result<(Vec<VarSpec>, Fields)> {
    let mut out: Vec<VarSpec> = Vec::new();
    let mut fields = Fields::new();
    for block in r.root.sections().filter(|s| s.name() == name) {
        for b in r.active(block)? {
            let path = format!("{name}/{}", b.name());
            if let Some(t) = b.str("type")
                && ![
                    "MooseVariable",
                    "MooseVariableConstMonomial",
                    "MooseVariableBase",
                    "VectorMooseVariable",
                    "ArrayMooseVariable",
                    "MooseVariableScalar",
                ]
                .contains(&t.as_str())
            {
                return Err(unknown_object(&t, name, &b.loc));
            }
            // libMesh knows orders up to 43; scalar variables with them are not ported
            if let Some(o) = b.str("order").map(|o| o.to_uppercase())
                && let Some(n) = HIGHER.iter().position(|h| *h == o)
            {
                let at = b.fields().find(|f| f.name() == "order").map(|f| &f.loc);
                let at = at.unwrap_or(&b.loc);
                let scalar = b
                    .str("family")
                    .is_some_and(|f| f.eq_ignore_ascii_case("scalar"));
                return Err(match scalar {
                    true => Error::not_ported(format!(
                        "scalar variables with order = {o} are not ported yet"
                    )),
                    false => Error::input(format!("Non-scalar {name} must be CONSTANT, FIRST, SECOND, THIRD, FOURTH, FIFTH, SIXTH, SEVENTH, EIGHTH or NINTH order ({} supplied)", n + 10)),
                }
                .at(at));
            }
            let p = r.block(schema::variable(), b, &path)?;
            let not_yet = |param: &str| {
                Error::not_ported(format!(
                    "variables with {param} = {} are not ported yet",
                    p.get(param).unwrap_or_default()
                ))
                .at(p.loc_of(param))
            };
            let family = match b.str("type").as_deref() {
                Some("MooseVariableScalar") => "SCALAR".to_string(),
                _ => p.option("family")?,
            };
            let scalar = family == "SCALAR";
            let order = match p.option("order")?.as_str() {
                // the number of components
                o if scalar => schema::ORDERS
                    .split_whitespace()
                    .position(|n| n == o)
                    .ok_or_else(|| not_yet("order"))?,
                "CONSTANT" => 0,
                "FIRST" => 1,
                "SECOND" => 2,
                "THIRD" if family == "MONOMIAL" => 3,
                "FOURTH" if family == "MONOMIAL" => 4,
                _ => return Err(not_yet("order")),
            };
            let vector = family.strip_suffix("_VEC");
            let fe = match (vector.unwrap_or(&family), order) {
                ("LAGRANGE", 1 | 2) => FeType {
                    family: Family::Lagrange,
                    order: order as u8,
                },
                ("MONOMIAL", _) => FeType {
                    family: Family::Monomial,
                    order: order as u8,
                },
                ("L2_LAGRANGE", 1 | 2) => FeType {
                    family: Family::L2Lagrange,
                    order: order as u8,
                },
                ("SCALAR", _) => FeType::SCALAR,
                ("LAGRANGE" | "L2_LAGRANGE", _) => return Err(not_yet("order")),
                _ => return Err(not_yet("family")),
            };
            let count = p.uint("components")?;
            let refused = |param: &str, text: String| {
                Error::input(format!("{path}/{param}: {text}")).at(p.loc_of(param))
            };
            if vector.is_none() && count > 1 && p.is_set("array") && !p.bool("array")? {
                return Err(refused(
                    "array",
                    format!(
                        "Must be set to true for variable '{}' because 'components' > 1 (is an array variable)",
                        b.name()
                    ),
                ));
            }
            if count == 1 && !p.bool("array")? && p.is_set("array_var_component_names") {
                return Err(refused(
                    "array_var_component_names",
                    format!(
                        "Should not be set because this variable ({}) is a non-array variable",
                        b.name()
                    ),
                ));
            }
            if count == 0 {
                return Err(p.err("components", "Number of components must be positive"));
            }
            // names of the components; none for a standard variable
            let (kind, ends): (Field, Vec<String>) = if vector.is_some() {
                if count > 1 {
                    return Err(p.err(
                        "components",
                        "a vector variable cannot have several components",
                    ));
                }
                // a component gives way to a variable that has its name
                let ends = ["_x", "_y", "_z"][..mesh.dim].iter().map(|s| {
                    let name = format!("{}{s}", b.name());
                    let taken = block.sections().any(|o| o.name() == name);
                    format!("{s}{}", if taken { "'" } else { "" })
                });
                (Field::Vector, ends.collect())
            } else if scalar {
                let n = if order == 1 { 0..0 } else { 0..order };
                (Field::Scalar, n.map(|i| format!("_{i}")).collect())
            } else if count > 1 || p.bool("array")? {
                let ends = if p.is_set("array_var_component_names") {
                    p.strs("array_var_component_names")
                } else {
                    (0..count).map(|i| i.to_string()).collect()
                };
                if ends.len() != count {
                    return Err(Error::input(format!(
                        "{path}/array_var_component_names: Must be the same size as 'components' (size {count}) for array variable '{}'",
                        b.name()
                    ))
                    .at(p.loc_of("array_var_component_names")));
                }
                let ends = ends.iter().map(|s| format!("_{s}")).collect();
                (Field::Array, ends)
            } else {
                (Field::Standard, Vec::new())
            };
            let scaling = if p.is_set("scaling") {
                p.reals("scaling")?
            } else {
                vec![1.0; count]
            };
            if scaling.len() != count {
                return Err(p.obj_err("Size of 'scaling' is not consistent"));
            }
            if p.bool("fv")? {
                return Err(not_yet("fv"));
            }
            let blocks = if p.is_set("block") {
                Some(
                    mesh.resolve_blocks(&p.strs("block"))
                        .map_err(|e| e.at(p.loc_of("block")))?,
                )
            } else {
                None
            };
            if out.iter().any(|v| v.name == b.name()) || fields.iter().any(|f| f.0 == b.name()) {
                return Err(
                    Error::input(format!("Variable '{}' already exists", b.name())).at(&b.loc),
                );
            }
            // an initial value, or an [InitialCondition] sub-block
            let own = |out: &mut Vec<Item>, node: &Node, class: &str, block: &str| -> Result<()> {
                let (system, base, end) = match (block, scalar) {
                    ("AuxKernel", _) => ("AuxKernels", Base::AuxKernel, "aux"),
                    ("AuxScalarKernel", _) => ("AuxScalarKernels", Base::AuxScalarKernel, "aux"),
                    (_, true) => ("ICs", Base::ScalarIc, "ic"),
                    _ => ("ICs", Base::Ic, "ic"),
                };
                let mut item = r.item(node, &format!("{path}/{block}"), class, system, &[base]);
                if let Ok(i) = &mut item {
                    i.p.name = format!("{}_{end}", b.name());
                }
                out.push(item?);
                Ok(())
            };
            let node = |extra: &str| -> Result<Node> {
                let t = format!("[ic]\nvariable = {}\n{extra}[]", b.name());
                let mut root = mrs_hit::parse("initial condition", &t)?;
                let mut n = root.children.remove(0);
                n.loc = b.loc.clone();
                Ok(n)
            };
            if p.is_set("initial_condition") {
                let v = p.strs("initial_condition");
                let (class, text) = match kind {
                    Field::Vector if v.len() == 3 => (
                        "VectorConstantIC",
                        format!(
                            "x_value = {}\ny_value = {}\nz_value = {}\n",
                            v[0], v[1], v[2]
                        ),
                    ),
                    Field::Array if v.len() == count => {
                        ("ArrayConstantIC", format!("value = '{}'\n", v.join(" ")))
                    }
                    Field::Scalar if v.len() == 1 => {
                        ("ScalarConstantIC", format!("value = '{}'\n", v[0]))
                    }
                    Field::Scalar if v.len() == order => {
                        ("ScalarComponentIC", format!("values = '{}'\n", v.join(" ")))
                    }
                    Field::Standard if v.len() == 1 => {
                        ("ConstantIC", format!("value = '{}'\n", v[0]))
                    }
                    _ => {
                        return Err(p.err(
                            "initial_condition",
                            "Size of 'initial_condition' is not consistent",
                        ));
                    }
                };
                own(inline, &node(&text)?, class, "InitialCondition")?;
            }
            for s in b.sections() {
                let aux = name == "AuxVariables"
                    && s.name() == ["AuxKernel", "AuxScalarKernel"][usize::from(scalar)];
                if s.name() != "InitialCondition" && !aux {
                    return Err(
                        Error::input(format!("unexpected section '{path}/{}'", s.name()))
                            .at(&s.loc),
                    );
                }
                let class = s.str("type").ok_or_else(|| {
                    Error::input(format!(
                        "missing required parameter '{path}/{}/type'",
                        s.name()
                    ))
                    .at(&s.loc)
                })?;
                let mut n = s.clone();
                n.children.extend(node("")?.children);
                own(inline, &n, &class, s.name())?;
            }
            let dual = p.declares("use_dual") && p.bool("use_dual")?;
            if ends.is_empty() {
                if scalar {
                    fields.push((b.name().to_string(), kind, out.len()..out.len() + 1));
                }
                out.push(VarSpec {
                    name: b.name().to_string(),
                    fe,
                    blocks,
                    vector: false,
                    dual,
                    scaling: scaling[0],
                });
                continue;
            }
            let first = out.len();
            // libMesh gives the only component of a vector variable in 1D no suffix
            let bare = kind == Field::Vector && ends.len() == 1;
            out.extend(ends.iter().enumerate().map(|(i, e)| VarSpec {
                name: format!("{}{}", b.name(), if bare { "" } else { e }),
                fe,
                blocks: blocks.clone(),
                vector: kind == Field::Vector,
                dual,
                scaling: *scaling.get(i).unwrap_or(&scaling[0]),
            }));
            fields.push((b.name().to_string(), kind, first..out.len()));
        }
    }
    Ok((out, fields))
}

/// Indices of the objects in `names` that the parameters of `p` refer to.
fn references(p: &InputParameters, names: &[String], skip: &[&str]) -> Vec<usize> {
    const TEXT: [&str; 7] = [
        "expression",
        "value",
        "vals",
        "vars",
        "symbol_names",
        "block",
        "boundary",
    ];
    let mut out = Vec::new();
    for d in p.decls() {
        // `vals` of a parsed function holds names; `value` may hold an expression
        if matches!(d.ty, Ty::Enum(_) | Ty::Multi(_))
            || (TEXT.contains(&d.name) && d.name != "vals")
            || skip.contains(&d.name)
            || !p.is_set(d.name)
        {
            continue;
        }
        for w in p.strs(d.name) {
            out.extend(names.iter().position(|n| *n == w));
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

/// A scalar variable that lives on some blocks serves only objects on these
/// (`BlockRestrictable::checkVariable`, `TheWarehouse.C`).
fn scalars_overlap(
    kernels: &[Item],
    scalar_kernels: &[Item],
    vars: &[VarSpec],
    mesh: &Mesh,
) -> Result<()> {
    let limited = |v: &&VarSpec| v.fe.is_scalar() && v.blocks.is_some();
    if !vars.iter().any(|v| limited(&v)) {
        return Ok(());
    }
    let names: Vec<String> = vars.iter().map(|v| v.name.clone()).collect();
    let coupled = |i: &Item| {
        let all = references(&i.p, &names, &[]);
        all.into_iter()
            .map(|v| &vars[v])
            .filter(limited)
            .collect::<Vec<_>>()
    };
    for i in kernels {
        let on =
            (mesh.resolve_blocks(&i.p.strs("block"))).map_err(|e| e.at(i.p.loc_of("block")))?;
        if let Some(v) = (coupled(i).iter()).find(|v| on.iter().any(|&b| !v.on_block(b))) {
            return Err(i.p.obj_err(format_args!("The 'block' parameter of the object '{}' must be a subset of the 'block' parameter of the variable '{}'", i.p.name, v.name)));
        }
    }
    for i in scalar_kernels {
        let own = i.p.strs("variable");
        let Some(blocks) =
            (vars.iter().find(|v| own.contains(&v.name))).and_then(|v| v.blocks.as_ref())
        else {
            continue;
        };
        if let Some(v) = (coupled(i).iter()).find(|v| !blocks.iter().any(|&b| v.on_block(b))) {
            return Err(i.p.obj_err(format_args!("The 'block' parameter of the scalar variable '{}' coupled into the object '{}' must overlap the 'block' parameter of the variable '{}' that the object acts on", v.name, i.p.name, own.concat())));
        }
    }
    Ok(())
}

fn located(items: &[Item]) -> Vec<(String, mrs_core::Loc)> {
    items
        .iter()
        .map(|i| (i.p.name.clone(), i.p.loc.clone()))
        .collect()
}

fn build_functions(items: &[Item], env: &mut Env) -> Result<()> {
    let names: Vec<String> = items.iter().map(|i| i.p.name.clone()).collect();
    let deps: Vec<Vec<usize>> = items
        .iter()
        .enumerate()
        // a function that names itself gets the message of its own class
        .map(|(k, i)| {
            references(&i.p, &names, &[])
                .into_iter()
                .filter(|&d| d != k)
                .collect()
        })
        .collect();
    for i in graph::order("Functions", &located(items), &deps)? {
        let Builder::Function(make) = items[i].class.build else {
            return Err(wrong(&items[i]));
        };
        let f = make(&mut Build::new(&items[i].p, env))?;
        env.functions.insert(names[i].clone(), f);
    }
    Ok(())
}

/// Builds the functor materials in the order in which they use each other.
fn build_functors(items: &[Item], mesh: &Mesh, env: &mut Env) -> Result<()> {
    let gives = |param: &str| param == "prop_names" || param.ends_with("_name");
    let words = |i: &Item, given: bool| -> Vec<String> {
        (i.p.decls().iter())
            .filter(|d| gives(d.name) == given && matches!(d.ty, Ty::Str | Ty::Strs))
            .flat_map(|d| i.p.strs(d.name))
            .collect()
    };
    let out: Vec<Vec<String>> = items.iter().map(|i| words(i, true)).collect();
    let deps: Vec<Vec<usize>> = (items.iter().enumerate())
        .map(|(k, i)| {
            let read = words(i, false);
            let uses = |d: &usize| *d != k && out[*d].iter().any(|n| read.contains(n));
            (0..items.len()).filter(uses).collect()
        })
        .collect();
    env.functors.clear();
    for i in graph::order("FunctorMaterials", &located(items), &deps)? {
        let i = &items[i];
        let Builder::Functors(make) = i.class.build else {
            return Err(wrong(i));
        };
        let ids = mesh
            .resolve_blocks(&i.p.strs("block"))
            .map_err(|e| e.at(i.p.loc_of("block")))?;
        let everywhere = mesh.subdomain.iter().all(|b| ids.contains(b));
        let mut b = Build::new(&i.p, env);
        let made = make(&mut b)?;
        let pps = b.pps.clone();
        for (name, f) in made {
            // one that differs from block to block brings its own blocks
            let mut parts = match f {
                Functor::Blocks(parts) => parts.to_vec(),
                f if everywhere => vec![(Vec::new(), f)],
                f => vec![(ids.clone(), f)],
            };
            let mut all = pps.clone();
            if let Some(old) = env.functors.remove(&name) {
                let twice = || {
                    i.p.obj_err(format_args!("The functor '{name}' is defined twice"))
                };
                let Functor::Blocks(before) = &old.functor else {
                    return Err(twice());
                };
                let taken = |b: &i32| before.iter().any(|(o, _)| o.contains(b));
                if parts
                    .iter()
                    .any(|(on, _)| on.is_empty() || on.iter().any(taken))
                {
                    return Err(twice());
                }
                parts.extend(before.iter().cloned());
                all.extend(&old.pps);
            }
            let functor = match parts.pop() {
                Some((on, f)) if on.is_empty() => f,
                last => {
                    parts.extend(last);
                    Functor::Blocks(Arc::new(parts))
                }
            };
            env.functors.insert(name, Defined { functor, pps: all });
        }
    }
    Ok(())
}

/// Adds the materials in dependency order; returns the properties each one declares and where.
fn build_materials(
    items: &[Item],
    mesh: &Mesh,
    env: &mut Env,
    physics: &mut Physics,
    requests: &mut Vec<Request>,
) -> Result<Vec<Declared>> {
    let mut built = Vec::new();
    for i in items {
        let on = boundaries_on(&i.p, mesh, false)?;
        if on.is_some() && i.p.is_set("block") {
            return Err(i.p.err("boundary", format_args!("Attempted to restrict the object '{}' to a boundary, but the object is already restricted by block(s)", i.p.name)));
        }
        let blocks = match on {
            Some(_) => Vec::new(),
            None => mesh
                .resolve_blocks(&i.p.strs("block"))
                .map_err(|e| e.at(i.p.loc_of("block")))?,
        };
        let Builder::Material(make) = i.class.build else {
            return Err(wrong(i));
        };
        let mut b = Build::new(&i.p, env);
        let obj = make(&mut b)?;
        requests.push(Request::new(&b, &blocks, on.as_deref()));
        let info = mrs_objects::MaterialInfo {
            properties: b.declared.clone(),
            blocks: blocks.clone(),
            boundary: on.is_some(),
        };
        built.push((
            obj,
            b.used,
            b.declared,
            b.offsets,
            blocks,
            on.unwrap_or_default(),
        ));
        env.materials.insert(i.p.name.clone(), info);
    }
    let overlap = |a: &[i32], b: &[i32]| a.iter().any(|x| b.contains(x));
    let mut deps = Vec::new();
    // a control may run two materials in turn
    let runs = |i: usize| items[i].p.bool("enable").unwrap_or(true);
    for (i, a) in built.iter().enumerate() {
        let others = built[..i].iter().enumerate();
        for (_, b) in others.filter(|x| runs(i) && runs(x.0)) {
            let Some(d) = a.2.iter().find(|d| b.2.contains(d)) else {
                continue;
            };
            // upstream lets the materials of a boundary declare a property twice
            let Some(x) = a.4.iter().find(|x| b.4.contains(x)) else {
                continue;
            };
            return Err(items[i].p.obj_err(format_args!(
                "The following material properties are declared on block {x} by multiple materials: {d}"
            )));
        }
        let near = |b: &Vec<i32>| b.is_empty() || a.4.is_empty() || overlap(&a.4, b);
        deps.push(
            (0..built.len())
                .filter(|&j| built[j].2.iter().any(|d| a.1.contains(d)) && near(&built[j].4))
                .filter(|&j| a.5.is_empty() || built[j].5.is_empty() || overlap(&a.5, &built[j].5))
                // a boundary material does not serve those of blocks
                .filter(|&j| built[j].5.is_empty() || !a.5.is_empty())
                .collect::<Vec<_>>(),
        );
    }
    let order = graph::order("Materials", &located(items), &deps)?;
    let declared = (built.iter())
        .map(|b| (b.2.clone(), b.4.clone(), b.5.clone()))
        .collect();
    let mut built: Vec<Option<_>> = built.into_iter().map(Some).collect();
    // those of blocks run first on a side
    let (first, last): (Vec<_>, Vec<_>) =
        (order.into_iter()).partition(|&i| built[i].as_ref().is_some_and(|b| b.5.is_empty()));
    for i in first.into_iter().chain(last) {
        if let Some((obj, _, _, offsets, blocks, boundaries)) = built[i].take() {
            physics.materials.push(MaterialTerm {
                name: items[i].p.name.clone(),
                obj,
                offsets,
                blocks,
                boundaries,
                moved: moves(&items[i].p)?,
            });
        }
    }
    Ok(declared)
}

/// Properties of one material object, with its blocks or its boundaries.
type Declared = (Vec<String>, Vec<i32>, Vec<i32>);

/// Properties that an object reads, and where.
struct Request {
    props: Vec<String>,
    /// Those that a material reads only at earlier steps; MOOSE reports them later.
    past: Vec<String>,
    by: String,
    path: String,
    blocks: Vec<i32>,
    boundaries: Option<Vec<i32>>,
}
impl Request {
    fn new(b: &Build, blocks: &[i32], boundaries: Option<&[i32]>) -> Self {
        Self {
            props: b.required(),
            past: match b.p.declares("constant_on") {
                true => b.recalled.clone(),
                false => Vec::new(),
            },
            by: b.p.name.clone(),
            path: b.p.path.clone(),
            blocks: blocks.to_vec(),
            boundaries: boundaries.map(<[i32]>::to_vec),
        }
    }
}

/// When a block has a material, every block needs one.
fn material_coverage(ph: &Physics, mesh: &Mesh, checked: &[i32]) -> Result<()> {
    let surfaces = mortars::blocks(ph);
    let has = |b: &i32| surfaces.contains(b) || ph.materials.iter().any(|m| m.blocks.contains(b));
    let bare: Vec<i32> = checked.iter().copied().filter(|b| !has(b)).collect();
    if ph.materials.iter().all(|m| m.blocks.is_empty()) || bare.is_empty() {
        return Ok(());
    }
    let ids: String = bare.iter().map(|b| format!("{b} ")).collect();
    let names: Vec<&str> = (bare.iter())
        .map(|b| mesh.block_names.get(b).map_or("", String::as_str))
        .collect();
    Err(Error::input(format!(
        "The following blocks from your input mesh do not contain an active material: {ids}(names: {})\nWhen ANY mesh block contains a Material object, all blocks must contain a Material object.",
        names.join(", ")
    )))
}

/// Every property that is read must be declared on the same block.
fn check_properties(declared: &[Declared], requests: &[Request], mesh: &Mesh) -> Result<()> {
    let mut text = Vec::new();
    for r in requests {
        for prop in &r.props {
            let by: Vec<&Declared> = declared.iter().filter(|d| d.0.contains(prop)).collect();
            let blocks = match &r.boundaries {
                Some(b) => {
                    // where no material of the boundary gives it, the blocks behind must
                    let bare = |b: &&i32| !by.iter().any(|d| d.2.contains(b));
                    let bare: Vec<i32> = b.iter().filter(bare).copied().collect();
                    side_blocks(mesh, &bare)
                }
                None => r.blocks.clone(),
            };
            for b in blocks {
                if !by.iter().any(|d| d.1.contains(&b)) {
                    let name = mesh.block_names.get(&b).cloned();
                    if r.past.contains(prop) {
                        let b = name.map_or(b.to_string(), |n| format!("{n} ({b})"));
                        text.push(format!("One or more Material Properties were not supplied on block {b}:\n{prop}"));
                        continue;
                    }
                    let b = name.unwrap_or_else(|| b.to_string());
                    text.push(format!(
                        "Material property '{prop}', requested by '{}' is not defined on block {b}",
                        r.by
                    ));
                }
            }
        }
    }
    if text.is_empty() {
        Ok(())
    } else {
        Err(Error::input(text.join("\n")))
    }
}

fn exec_flags(p: &InputParameters) -> Result<Exec> {
    exec_flags_of(p, "execute_on")
}

fn exec_flags_of(p: &InputParameters, name: &str) -> Result<Exec> {
    Exec::parse(&p.strs(name)).ok_or_else(|| {
        Error::not_ported(format!(
            "{name} = '{}' is not ported yet",
            p.get(name).unwrap_or_default()
        ))
        .at(p.loc_of(name))
    })
}

fn build_aux(
    items: &[Item],
    mesh: &Mesh,
    (solution, aux): (&[VarSpec], &[VarSpec]),
    env: &mut Env,
    requests: &mut Vec<Request>,
    readers: &mut Vec<Reads>,
    interfaces: &mut Vec<mrs_assembly::MortarSpec>,
) -> Result<Vec<AuxTerm>> {
    let mut terms = Vec::new();
    for (i, comp) in components(items, env)? {
        let mut b = Build::new(&i.p, env);
        b.comp = comp;
        let var = own_variable(&b, false)?;
        let blocks = object_blocks(&i.p, mesh, &aux[var])?;
        let mortar = match i.p.declares("secondary_subdomain") {
            true => {
                if !aux[var].fe.is_nodal() {
                    return Err(i.p.err(
                        "variable",
                        "MortarNodalAuxKernel derived classes populate nodal aux variables only.",
                    ));
                }
                let on = mortars::surfaces(&i.p, mesh, None, interfaces)?;
                Some((on, i.p.bool("incremental")?))
            }
            false => None,
        };
        let bnd = match mortar {
            Some((on, _)) => Some(vec![interfaces[on].boundaries[0]]),
            None => boundaries_on(&i.p, mesh, aux[var].fe.is_nodal())?,
        };
        if let Some(ids) = bnd.as_ref().filter(|_| !aux[var].fe.is_nodal())
            && i.p.declares("check_boundary_restricted")
            && i.p.bool("check_boundary_restricted")?
        {
            let mut seen = std::collections::BTreeSet::new();
            let sides = ids.iter().filter_map(|b| mesh.side_sets.get(b)).flatten();
            for &(e, _) in sides.filter(|s| aux[var].on_block(mesh.subdomain[s.0 as usize])) {
                if !seen.insert(e) {
                    return Err(i.p.obj_err(format_args!("Boundary restricted auxiliary kernel '{}' has element (id={e}) connected with more than one boundary sides.\nTo skip this error check, set 'check_boundary_restricted = false'.\nRefer to the AuxKernel documentation on boundary restricted aux kernels for understanding this error.", i.p.name)));
                }
            }
        }
        let Builder::Aux(make) = i.class.build else {
            return Err(wrong(i));
        };
        let obj = make(&mut b)?;
        if obj
            .copies()
            .is_some_and(|c| solution[c.of].fe != aux[var].fe)
        {
            return Err(i.p.err("variable", "The AuxVariable this AuxKernel is acting on has to have the same order and family as the variable 'v'"));
        }
        if let (Some(u), true) = (b.used.first(), aux[var].fe.is_nodal()) {
            return Err(i.p.obj_err(format_args!(
                "Nodal AuxKernel '{}' attempted to reference material property '{u}'\nConsider using an elemental auxiliary variable for '{}'.",
                i.p.name, aux[var].name
            )));
        }
        if aux[var].fe.is_nodal() && obj.projects().is_none() {
            let elemental: Vec<String> = (solution.iter().chain(aux))
                .filter(|v| !v.fe.is_nodal() && !v.fe.is_scalar())
                .map(|v| v.name.clone())
                .collect();
            if !references(&i.p, &elemental, &["variable", "paired_variable"]).is_empty() {
                return Err(i.p.obj_err(format_args!(
                    "{}: cannot couple elemental variables into nodal objects",
                    i.p.name
                )));
            }
        }
        requests.push(Request::new(&b, &blocks, bnd.as_deref()));
        if let Some(bnd) = &bnd {
            let own = b.variable().ok();
            readers.push(Reads::new(&b, bnd, On::Nodes, own));
            readers.push(Reads::new(&b, bnd, On::Sides, own));
        }
        let pps = b.pps;
        terms.push(AuxTerm {
            name: i.p.name.clone(),
            obj,
            var,
            blocks,
            boundaries: bnd,
            on: exec_flags(&i.p)?,
            pps,
            moved: moves(&i.p)?,
            mortar,
        });
    }
    // a kernel runs after the kernels that compute the auxiliary variables it reads
    let names: Vec<String> = aux
        .iter()
        .map(|v| v.name.clone())
        .chain(env.fields.keys().cloned())
        .collect();
    let on: Vec<Exec> = (items.iter())
        .map(|i| exec_flags(&i.p))
        .collect::<Result<_>>()?;
    let deps: Vec<Vec<usize>> = items
        .iter()
        .enumerate()
        .map(|(k, i)| {
            let read = references(&i.p, &names, &["variable"]);
            (0..items.len())
                // kernels that never run together have no order
                .filter(|&j| on[j].0 & on[k].0 != 0)
                .filter(|&j| {
                    let own = items[j].p.get("variable").unwrap_or_default();
                    j != k && read.iter().any(|&n| names[n] == own.trim())
                })
                .collect()
        })
        .collect();
    let order = graph::order("AuxKernels", &located(items), &deps)?;
    // stable, so that the components keep their order
    terms.sort_by_key(|t: &AuxTerm| {
        order
            .iter()
            .position(|&i| items[i].p.name == t.name)
            .unwrap_or(usize::MAX)
    });
    Ok(terms)
}

fn build_postprocessors<'i>(
    items: &'i [Item],
    mesh: &Mesh,
    (solution, aux): (&[VarSpec], &[VarSpec]),
    env: &mut Env,
    requests: &mut Vec<Request>,
    readers: &mut Vec<Reads>,
) -> Result<(Vec<PpTerm>, Vec<usize>, Vec<SideUser<'i>>)> {
    let mut side_users = Vec::new();
    use mrs_objects::{General, Postprocessor as P};
    let mut terms = Vec::new();
    let mut spatial = Vec::new();
    // what should run at least as often as another object: both, and the parameter
    let mut also: Vec<(usize, &str)> = Vec::new();
    env.started.clear();
    for i in items {
        let mut b = Build::new(&i.p, env);
        let Builder::Postprocessor(make) = i.class.build else {
            return Err(wrong(i));
        };
        let obj = make(&mut b)?;
        b.env.started.push(match &obj {
            P::User(u) => u.start(),
            _ => Default::default(),
        });
        spatial.push(b.gives_spatial);
        also.extend(b.also_on.map(|p| (terms.len(), p)));
        let bnd = boundaries(&i.p, mesh)?;
        if matches!(obj, P::Nodal(..)) && bnd.is_some() && i.p.is_set("block") {
            return Err(i.p.err("boundary", format_args!("Attempted to restrict the object '{}' to a boundary, but the object is already restricted by block(s)", i.p.name)));
        }
        if matches!(obj, P::Side(..)) && bnd.is_none() {
            return Err(Error::input(format!(
                "missing required parameter '{}/boundary'",
                i.p.path
            ))
            .at(&i.p.loc));
        }
        let blocks = mesh
            .resolve_blocks(&i.p.strs("block"))
            .map_err(|e| e.at(i.p.loc_of("block")))?;
        requests.push(Request::new(&b, &blocks, bnd.as_deref()));
        if let Some(bnd) = &bnd {
            match obj {
                P::Nodal(..) => readers.push(Reads::new(&b, bnd, On::Nodes, None)),
                P::Side(..) => {
                    readers.push(Reads::new(&b, bnd, On::Sides, None));
                    side_users.push((i, b.used.clone()));
                }
                _ => {}
            }
        }
        let sweeps = !matches!(obj, P::General(_)) || i.class.name == "PointValue";
        if moves(&i.p)? && !b.env.displacements.is_empty() && !sweeps {
            let text = format!("'{}' on the displaced mesh is not ported yet", i.class.name);
            return Err(Error::not_ported(text).at(i.p.loc_of("use_displaced_mesh")));
        }
        // as MOOSE's check of the block restriction
        let on = |v: Coupled| match v {
            Coupled::Sol(v) => Some(&solution[v]),
            Coupled::Aux(v) => Some(&aux[v]),
            Coupled::Const(_) => None,
        };
        // without `block` it runs on the whole mesh, also when its variable does not
        let inside = matches!(obj, P::Volume(..)) || matches!(obj, P::Nodal(..)) && bnd.is_none();
        if inside && i.p.is_set("variable") {
            let v = Build::new(&i.p, b.env).own()?;
            if let Some(v) = v.first().and_then(|&v| on(v))
                && blocks.iter().any(|&b| !v.on_block(b))
            {
                return Err(i.p.err("block", format_args!("The 'block' parameter of the object '{}' must be a subset of the 'block' parameter of the variable '{}'", i.p.name, v.name)));
            }
        }
        let pps = b.pps;
        let outputs =
            i.p.strs("outputs")
                .into_iter()
                .filter(|o| o != "all")
                .collect();
        terms.push(PpTerm {
            name: i.p.name.clone(),
            obj,
            blocks,
            boundaries: bnd.unwrap_or_default(),
            on: exec_flags(&i.p)?,
            pps,
            outputs,
            moved: moves(&i.p)?,
            group: i.p.int("execution_order_group")?,
            before_aux: match (i.p.bool("force_preaux")?, i.p.bool("force_postaux")?) {
                (true, true) => return Err(i.p.err("force_preaux", "A user object may be specified as executing before or after AuxKernels, not both.")),
                (true, _) => Some(true),
                (_, true) => Some(false),
                _ => None,
            },
            before_ics: i.p.bool("force_preic")?,
            vector: i.class.base == Base::VectorPostprocessor,
            reporter: matches!(i.class.base, Base::Reporter | Base::Positions).then_some(i.class.name),
            spatial: false,
            history: i.p.declares("contains_complete_history")
                && i.p.bool("contains_complete_history")?,
        });
    }
    for (k, t) in terms.iter_mut().enumerate() {
        if let P::User(u) = &mut t.obj {
            u.settle(&env.started);
            env.started[k] = u.start();
        }
    }
    (terms.iter_mut().zip(&spatial)).for_each(|(t, &s)| t.spatial = s);
    for (slot, e) in &env.spatial_uses {
        if !spatial[*slot] {
            return Err(e.clone());
        }
    }
    for (k, param) in also {
        for &s in &terms[k].pps {
            let lacks = Exec(terms[k].on.0 & !terms[s].on.0 & !Exec::FINAL.0);
            if lacks != Exec(0) {
                env.warnings.push(format!("{}/{param}: Postprocessor '{}' is not executed on {}, which it really should be to serve in the criterion expression for throwing.", items[k].p.path, terms[s].name, lacks.first_name()));
            }
        }
    }
    for (t, i) in terms.iter().zip(items) {
        if let P::General(General::Change { initial: true, .. }) = t.obj {
            for (who, k) in [("dependent post-processor", t.pps.first()), ("", None)] {
                let on = k.map_or(t.on, |&k| terms[k].on);
                if !on.has(Exec::INITIAL) {
                    let who = match k {
                        Some(&k) => format!("{who} ('{}')", terms[k].name),
                        None => format!("ChangeOverTimePostprocessor ('{}')", t.name),
                    };
                    return Err(i.p.obj_err(format_args!("When 'change_with_respect_to_initial' is specified to be true, 'execute_on' for the {who} must include 'initial'")));
                }
            }
        }
    }
    let deps: Vec<Vec<usize>> = terms.iter().map(|t: &PpTerm| t.pps.clone()).collect();
    let order = graph::order("Postprocessors", &located(items), &deps)?;
    Ok((terms, order, side_users))
}

/// A side user object with the properties it reads.
type SideUser<'a> = (&'a Item, Vec<String>);

#[derive(Clone, Copy, PartialEq)]
enum On {
    Nodes,
    Sides,
}

/// The variables that an object on boundaries reads there.
struct Reads {
    name: String,
    class: String,
    loc: mrs_core::Loc,
    vars: Vec<(String, Coupled)>,
    boundaries: Vec<i32>,
    on: On,
    /// The object's own variable; at nodes, the object acts only where that exists.
    own: Option<Coupled>,
}

impl Reads {
    fn new(b: &Build, boundaries: &[i32], on: On, own: Option<Coupled>) -> Self {
        let all = b.read.borrow();
        let vars = (all.iter())
            .filter(|(param, ..)| own.is_none() || param != "variable")
            .map(|(_, name, v)| (name.clone(), *v))
            .collect();
        Self {
            name: b.p.name.clone(),
            class: b.p.class.clone(),
            loc: b.p.loc.clone(),
            vars,
            boundaries: boundaries.to_vec(),
            on,
            own,
        }
    }

    /// Every variable must exist on the whole boundary.
    fn check(&self, mesh: &Mesh, (solution, aux): (&[VarSpec], &[VarSpec])) -> Result<()> {
        let spec = |v: Coupled| match v {
            Coupled::Sol(v) => solution.get(v),
            Coupled::Aux(v) => aux.get(v),
            Coupled::Const(_) => None,
        };
        let limited: Vec<(&str, &VarSpec)> = (self.vars.iter())
            .filter_map(|(n, v)| Some((n.as_str(), spec(*v)?)))
            .filter(|(_, s)| s.blocks.is_some() && !s.fe.is_scalar())
            // the values of the others do not belong to nodes
            .filter(|(_, s)| self.on == On::Sides || s.fe.is_nodal())
            .collect();
        if limited.is_empty() {
            return Ok(());
        }
        let own = self.own.and_then(spec);
        let mut around: Vec<Vec<i32>> = Vec::new();
        if self.on == On::Nodes {
            around.resize(mesh.n_nodes(), Vec::new());
            for e in 0..mesh.n_elems() {
                for &n in mesh.elem(e) {
                    around[n as usize].push(mesh.subdomain[e]);
                }
            }
        }
        for id in &self.boundaries {
            let places: Vec<&[i32]> = match self.on {
                On::Nodes => (mesh.node_sets.get(id).into_iter().flatten())
                    .map(|&n| &around[n as usize][..])
                    .filter(|b| own.is_none_or(|v| b.iter().any(|&b| v.on_block(b))))
                    .collect(),
                On::Sides => (mesh.side_sets.get(id).into_iter().flatten())
                    .map(|&(e, _)| std::slice::from_ref(&mesh.subdomain[e as usize]))
                    .collect(),
            };
            for blocks in places {
                let mut missing: Vec<&str> = (limited.iter())
                    .filter(|(_, s)| !blocks.iter().any(|&b| s.on_block(b)))
                    .map(|(n, _)| *n)
                    .collect();
                if !missing.is_empty() {
                    missing.dedup();
                    let boundary = match mesh.boundary_names.get(id) {
                        Some(n) if !n.is_empty() => n.clone(),
                        _ => id.to_string(),
                    };
                    return Err(Error::input(format!(
                        "'{}' of type '{}' depends on variable(s) '{}'. However, that variable does not appear to be defined on (all of) boundary '{boundary}'.",
                        self.name,
                        self.class,
                        missing.join(",")
                    ))
                    .at(&self.loc));
                }
            }
        }
        Ok(())
    }
}

fn build_ics(
    items: &[Item],
    mesh: &Mesh,
    solution: &[VarSpec],
    aux: &[VarSpec],
    pps: &[PpTerm],
    env: &mut Env,
) -> Result<Vec<IcTerm>> {
    let mut out: Vec<IcTerm> = Vec::new();
    for (i, comp) in components(items, env)? {
        let mut b = Build::new(&i.p, env);
        b.comp = comp;
        let var = b.variable()?;
        let spec = match var {
            Coupled::Sol(v) => &solution[v],
            Coupled::Aux(v) => &aux[v],
            Coupled::Const(_) => return Err(i.p.err("variable", "a variable name is needed here")),
        };
        let blocks = object_blocks(&i.p, mesh, spec)?;
        let bnd = boundaries(&i.p, mesh)?;
        let share = |a: &[i32], b: &[i32]| a.iter().any(|x| b.contains(x));
        for o in out.iter().filter(|o| o.var == var) {
            let what = match (&bnd, &o.boundaries) {
                (Some(a), Some(b)) if share(a, b) => "boundary",
                (None, None) if share(&blocks, &o.blocks) => "block",
                _ => continue,
            };
            return Err(Error::input(format!(
                "The initial condition '{}' is being defined on a {what} that already has an initial condition defined.",
                i.p.name
            ))
            .at(&i.p.loc));
        }
        let Builder::Ic(make) = i.class.build else {
            return Err(wrong(i));
        };
        let obj = make(&mut b)?;
        let slots = b.pps;
        if let Some(p) = slots
            .iter()
            .map(|&s| &pps[s])
            .find(|p| obj.divides() && !p.on.has(Exec::INITIAL))
        {
            return Err(i.p.obj_err(format_args!(
                "The 'execute_on' parameter for the '{}' postprocessor must include 'initial'!",
                p.name
            )));
        }
        out.push(IcTerm {
            name: i.p.name.clone(),
            obj,
            var,
            blocks,
            boundaries: bnd,
            pps: slots,
        });
    }
    Ok(out)
}

/// MOOSE's check that blocks and variables have kernels.
fn coverage(ph: &Physics, vars: &[VarSpec], mesh: &Mesh, checked: &[i32]) -> Result<()> {
    let field = |v: &&VarSpec| !v.fe.is_scalar();
    if !vars.iter().any(|v| field(&v)) {
        return Ok(());
    }
    let surfaces = mortars::blocks(ph);
    let lack: Vec<i32> = (checked.iter().copied())
        .filter(|b| !surfaces.contains(b))
        .filter(|&b| {
            vars.iter().filter(field).any(|v| v.on_block(b))
                && !ph.kernels.iter().any(|k| k.ids.contains(&b))
                && !ph.lumped.iter().any(|k| k.2.contains(&b))
                && !ph.nodes.iter().any(|k| k.blocks.contains(&b))
        })
        .collect();
    if !lack.is_empty() && ph.nodes.is_empty() {
        let list = |f: &dyn Fn(&i32) -> String| lack.iter().map(f).collect::<Vec<_>>().join(" ");
        return Err(Error::input(format!(
            "Each subdomain must contain at least one Kernel.\nThe following block(s) lack an active kernel: {} (ids: {} )",
            list(&|b| mesh.block_names.get(b).cloned().unwrap_or_default()),
            list(&|b| b.to_string())
        )));
    }
    let mut lack: Vec<&str> = (0..vars.len())
        .filter(|&v| field(&&vars[v]))
        .filter(|v| !ph.kernels.iter().any(|k| k.var == *v))
        .filter(|v| !ph.lumped.iter().any(|k| k.1 == *v))
        .filter(|v| !ph.nodes.iter().any(|k| k.var == *v))
        .filter(|v| !ph.mortars.iter().any(|k| k.multiplier == Some(*v)))
        .map(|v| vars[v].name.as_str())
        .collect();
    lack.sort_unstable();
    if lack.is_empty() {
        return Ok(());
    }
    Err(Error::input(format!(
        "Each variable must be referenced by at least one active Kernel.\nThe following variable(s) lack an active kernel: {}",
        lack.join(" ")
    )))
}

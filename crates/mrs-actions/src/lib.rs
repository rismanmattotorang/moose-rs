// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Turns an input file into a [`Problem`] and an [`Executioner`].
//!
//! Every block, class and parameter of the input is either honoured or reported: an unknown
//! name is an input error, a known MOOSE feature without implementation is a `NotPorted` error.
#![forbid(unsafe_code)]

pub mod graph;
mod mesh;
mod run;
mod schema;

pub use schema::{ported_classes, schema};

use mrs_assembly::{Assembler, MaterialTerm, NodalTerm, Physics, Term};
use mrs_core::{Error, Result};
use mrs_dof::{DofMap, VarSpec};
use mrs_exec::{AuxTerm, Exec, Executioner, IcTerm, PpTerm, Problem};
use mrs_fe::{Family, FeType};
use mrs_hit::Node;
use mrs_mesh::Mesh;
use mrs_objects::{Base, Build, Builder, Coupled, Env, find_class};
use mrs_params::{InputParameters, unknown_object};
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
}

/// Access to the input tree with the context that parameters need.
pub(crate) struct Reader<'a> {
    pub root: &'a Node,
    pub dir: PathBuf,
    pub refinements: usize,
    pub allow_unused: bool,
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
            b.children.retain(|c| !c.is_field() || p.declares(c.name()));
            return p.read(&b, path, self.root.find("GlobalParams"));
        }
        p.read(block, path, self.root.find("GlobalParams"))
    }

    /// Reads a block that has no class.
    pub fn block(&self, p: InputParameters, block: &Node, path: &str) -> Result<InputParameters> {
        let mut p = p;
        p.class = path.to_string();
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
                    return Err(Error::not_ported(
                        "periodic boundary conditions are not ported yet",
                    )
                    .at(&b.loc));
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
        Ok(out
            .into_iter()
            .filter(|i| i.p.bool("enable").unwrap_or(true))
            .collect())
    }

    /// Residual objects fill the default vectors and matrices; other tags are not ported.
    fn check_tags(&self, c: &mrs_objects::Class, p: &InputParameters) -> Result<()> {
        if !matches!(c.base, Base::Kernel | Base::IntegratedBc | Base::NodalBc) {
            return Ok(());
        }
        let kind = if c.time { "TIME" } else { "NONTIME" };
        let transient = self.root.str("Executioner/type").as_deref() == Some("Transient");
        for (param, what, usual) in [
            ("vector_tags", "Vector tag '", vec![kind]),
            (
                "matrix_tags",
                "Matrix tag: ",
                if c.time {
                    vec!["SYSTEM", "TIME"]
                } else {
                    vec!["SYSTEM"]
                },
            ),
        ] {
            if !p.is_set(param) {
                continue;
            }
            let tags: Vec<String> = p.strs(param).iter().map(|t| t.to_uppercase()).collect();
            if tags.is_empty() && param == "vector_tags" {
                let k = if c.base == Base::Kernel {
                    "Kernel"
                } else {
                    "BC"
                };
                return Err(p.obj_err(format_args!(
                    "MUST provide at least one vector_tag for {k}: {}",
                    p.name
                )));
            }
            let exists = |t: &str| t == "NONTIME" || t == "SYSTEM" || (t == "TIME" && transient);
            if let Some(t) = tags.iter().find(|t| !exists(t)) {
                let quote = if param == "vector_tags" { "'" } else { "" };
                return Err(p.err(param, format_args!("{what}{t}{quote} does not exist")));
            }
            if tags.len() != usual.len() || usual.iter().any(|u| !tags.iter().any(|t| t == u)) {
                return Err(Error::not_ported(
                    "tags other than the default ones are not ported yet",
                )
                .at(p.loc_of(param)));
            }
        }
        Ok(())
    }

    fn item(&self, b: &Node, path: &str, class: &str, block: &str, bases: &[Base]) -> Result<Item> {
        let c = find_class(class).ok_or_else(|| unknown_object(class, block, &b.loc))?;
        if !bases.contains(&c.base) {
            return Err(
                Error::input(format!("'{class}' cannot be used in the [{block}] block")).at(&b.loc),
            );
        }
        let mut p = c.params();
        self.read(&mut p, b, path)?;
        if p.declares("use_displaced_mesh")
            && p.is_set("use_displaced_mesh")
            && p.bool("use_displaced_mesh")?
        {
            return Err(Error::not_ported("displaced meshes are not ported yet")
                .at(p.loc_of("use_displaced_mesh")));
        }
        if c.base == Base::Material && p.strs("outputs").iter().any(|o| o != "none") {
            return Err(
                Error::not_ported("output of material properties is not ported yet")
                    .at(p.loc_of("outputs")),
            );
        }
        self.check_tags(c, &p)?;
        Ok(Item { class: c, p })
    }
}

/// An object of the input with its parameters.
struct Item {
    class: &'static mrs_objects::Class,
    p: InputParameters,
}

/// Top-level blocks handled here.
const BLOCKS: [&str; 17] = [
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

/// Builds the problem described by `root`, which must be merged and expanded. `file` is the
/// path of the input file, `used` the parameters consumed by `${...}` expressions.
pub fn build(
    root: &Node,
    file: &Path,
    options: &Options,
    used: &std::collections::HashSet<String>,
) -> Result<(Problem, Executioner)> {
    for s in root.sections() {
        let empty = s.sections().next().is_none() && s.fields().next().is_none();
        if s.name() == "NodalNormals" {
            return Err(
                Error::not_ported("the [NodalNormals] system is not ported yet").at(&s.loc),
            );
        }
        if !BLOCKS.contains(&s.name()) && !empty {
            let known = matches!(
                s.name(),
                "Adaptivity"
                    | "AuxScalarKernels"
                    | "Bounds"
                    | "Constraints"
                    | "Contact"
                    | "Controls"
                    | "Convergence"
                    | "Correctors"
                    | "Covariance"
                    | "Dampers"
                    | "DGKernels"
                    | "DiracKernels"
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
                    | "InterfaceKernels"
                    | "LinearFVBCs"
                    | "LinearFVKernels"
                    | "MeshDivisions"
                    | "MeshModifiers"
                    | "Modules"
                    | "MultiApps"
                    | "NodalKernels"
                    | "ParameterStudy"
                    | "Physics"
                    | "PhysicsSystems"
                    | "Positions"
                    | "Reporters"
                    | "Samplers"
                    | "ScalarKernels"
                    | "Times"
                    | "Transfers"
                    | "UserObjects"
                    | "VectorPostprocessors"
                    | "DeprecatedBlock"
                    | "TimeSteppers"
            );
            let e = if known {
                Error::not_ported(format!("the [{}] system is not ported yet", s.name()))
            } else {
                Error::input(format!(
                    "section '[{}]' does not have an associated \"Action\".\nDid you misspell it?",
                    s.name()
                ))
            };
            return Err(e.at(&s.loc));
        }
    }
    let r = Reader {
        root,
        dir: file.parent().map(Path::to_path_buf).unwrap_or_default(),
        refinements: options.refinements,
        allow_unused: options.allow_unused,
    };
    if let Some(b) = root.find("Application").or(root
        .find("Problem")
        .filter(|b| b.sections().next().is_some()))
    {
        return Err(
            Error::not_ported(format!("[{}] objects are not ported yet", b.name())).at(&b.loc),
        );
    }
    let (mesh, coord) = mesh::build(&r)?;
    let mesh = Arc::new(mesh);

    // variables and the initial conditions written inside their blocks
    let mut inline_ics = Vec::new();
    let solution = variables(&r, &mesh, "Variables", &mut inline_ics)?;
    let aux = variables(&r, &mesh, "AuxVariables", &mut inline_ics)?;
    if let Some(v) = aux
        .iter()
        .find(|v| solution.iter().any(|s| s.name == v.name))
    {
        return Err(Error::input(format!(
            "Variable '{}' is declared both as a nonlinear and as an auxiliary variable",
            v.name
        )));
    }

    let functions = r.objects("Functions", &[Base::Function])?;
    let kernels = r.objects("Kernels", &[Base::Kernel])?;
    let bcs = r.objects("BCs", &[Base::IntegratedBc, Base::NodalBc])?;
    let materials = r.objects("Materials", &[Base::Material])?;
    let aux_kernels = r.objects("AuxKernels", &[Base::AuxKernel])?;
    let postprocessors = r.objects("Postprocessors", &[Base::Postprocessor])?;
    let mut ics = r.objects("ICs", &[Base::Ic])?;
    ics.extend(inline_ics);

    let names = |v: &[VarSpec]| v.iter().map(|v| v.name.clone()).collect::<Vec<_>>();
    let mut env = Env {
        solution: names(&solution),
        aux: names(&aux),
        postprocessors: postprocessors.iter().map(|p| p.p.name.clone()).collect(),
        dir: r.dir.clone(),
        ..Env::default()
    };
    build_functions(&functions, &mut env)?;

    let mut physics = Physics {
        coord,
        ..Physics::default()
    };
    // property requests: (property, requesting object, blocks)
    let mut requests: Vec<(String, String, Vec<i32>)> = Vec::new();
    let declared = build_materials(&materials, &mesh, &mut env, &mut physics, &mut requests)?;

    for k in &kernels {
        let mut b = Build::new(&k.p, &mut env);
        let v = own_variable(&b, true)?;
        let ids = object_blocks(&k.p, &mesh, &solution[v])?;
        let Builder::Weak(make) = k.class.build else {
            return Err(wrong(k));
        };
        let obj = make(&mut b)?;
        requests.extend(
            b.used
                .into_iter()
                .map(|u| (u, k.p.name.clone(), ids.clone())),
        );
        physics.kernels.push(Term {
            name: k.p.name.clone(),
            obj,
            var: v,
            ids,
            time: k.class.time,
        });
    }
    for k in &bcs {
        let mut b = Build::new(&k.p, &mut env);
        let v = own_variable(&b, true)?;
        let ids = boundaries(&k.p, &mesh)?.ok_or_else(|| {
            Error::input(format!(
                "missing required parameter '{}/boundary'",
                k.p.path
            ))
            .at(&k.p.loc)
        })?;
        match k.class.build {
            Builder::Weak(make) => {
                let obj = make(&mut b)?;
                let blocks = side_blocks(&mesh, &ids);
                if let Some(o) = blocks.iter().find(|&&o| !solution[v].on_block(o)) {
                    return Err(k.p.obj_err(format_args!(
                        "This boundary condition is being executed outside the domain of definition of its variable (block {o})"
                    )));
                }
                requests.extend(
                    b.used
                        .into_iter()
                        .map(|u| (u, k.p.name.clone(), blocks.clone())),
                );
                physics.side_bcs.push(Term {
                    name: k.p.name.clone(),
                    obj,
                    var: v,
                    ids,
                    time: k.class.time,
                });
            }
            Builder::Nodal(make) => {
                if !solution[v].fe.is_nodal() {
                    return Err(k.p.err(
                        "variable",
                        "a nodal boundary condition needs a nodal variable",
                    ));
                }
                let obj = make(&mut b)?;
                physics.nodal_bcs.push(NodalTerm {
                    name: k.p.name.clone(),
                    obj,
                    var: v,
                    boundaries: ids,
                });
            }
            _ => return Err(wrong(k)),
        }
    }
    let aux_terms = build_aux(&aux_kernels, &mesh, &aux, &mut env, &mut requests)?;
    let (pp_terms, pp_order) =
        build_postprocessors(&postprocessors, &mesh, &mut env, &mut requests)?;
    let ic_terms = build_ics(&ics, &mesh, &solution, &aux, &mut env)?;
    physics.n_props = env.props.n;
    check_properties(&declared, &requests)?;

    let run = run::read(&r, options, &env)?;
    if run.coverage {
        coverage(&physics, &solution, &mesh)?;
    }

    // MOOSE's default quadrature is exact to twice the highest order used, plus one
    let order = solution
        .iter()
        .chain(&aux)
        .map(|v| v.fe.default_quadrature_order())
        .max()
        .unwrap_or(1);
    let (qo, qs) = run.quadrature;
    let asm = Assembler::new(
        mesh.clone(),
        DofMap::new(&mesh, solution)?,
        DofMap::new(&mesh, aux)?,
        qo.unwrap_or(order),
        qs.unwrap_or(order),
    )?;
    let mut problem = Problem::new(asm, physics);
    problem.aux = aux_terms;
    problem.pps = pp_terms;
    problem.pp_order = pp_order;
    problem.ics = ic_terms;
    problem.options = run.solver;
    problem.outputs = run::outputs(&r, file)?;
    if !options.allow_unused {
        // last, so that errors of the objects come first, as in MOOSE
        if let Some(f) = root.fields().find(|f| !used.contains(f.name())) {
            return Err(Error::input(format!("unused parameter '{}'", f.name())).at(&f.loc));
        }
    }
    Ok((problem, run.executioner))
}

fn wrong(i: &Item) -> Error {
    i.p.obj_err("the class was registered with the wrong constructor")
}

/// Index of the variable an object acts on.
fn own_variable(b: &Build, solution: bool) -> Result<usize> {
    match (b.variable()?, solution) {
        (Coupled::Sol(i), true) | (Coupled::Aux(i), false) => Ok(i),
        (Coupled::Const(_), _) => Err(b
            .p
            .err("variable", "a variable name is needed here, not a number")),
        (_, true) => Err(b.p.err(
            "variable",
            "must be a nonlinear variable, not an auxiliary one",
        )),
        (_, false) => Err(b.p.err(
            "variable",
            "must be an auxiliary variable, not a nonlinear one",
        )),
    }
}

/// Blocks an object acts on; by default those of its variable.
fn object_blocks(p: &InputParameters, mesh: &Mesh, var: &VarSpec) -> Result<Vec<i32>> {
    let mut ids = mesh
        .resolve_blocks(&p.strs("block"))
        .map_err(|e| e.at(p.loc_of("block")))?;
    if p.is_set("block") {
        if let Some(b) = ids.iter().find(|&&b| !var.on_block(b)) {
            return Err(p.obj_err(format_args!(
                "the variable '{}' is not defined on block {b}",
                var.name
            )));
        }
    } else {
        ids.retain(|&b| var.on_block(b));
    }
    Ok(ids)
}

fn boundaries(p: &InputParameters, mesh: &Mesh) -> Result<Option<Vec<i32>>> {
    if !p.is_set("boundary") {
        return Ok(None);
    }
    mesh.resolve_boundaries(&p.strs("boundary"))
        .map(Some)
        .map_err(|e| e.at(p.loc_of("boundary")))
}

/// Blocks of the elements that carry sides of the given boundaries.
fn side_blocks(mesh: &Mesh, ids: &[i32]) -> Vec<i32> {
    let sides = ids.iter().filter_map(|b| mesh.side_sets.get(b)).flatten();
    let mut v: Vec<i32> = sides.map(|&(e, _)| mesh.subdomain[e as usize]).collect();
    v.sort_unstable();
    v.dedup();
    v
}

fn variables(r: &Reader, mesh: &Mesh, name: &str, ics: &mut Vec<Item>) -> Result<Vec<VarSpec>> {
    let mut out: Vec<VarSpec> = Vec::new();
    for block in r.root.sections().filter(|s| s.name() == name) {
        for b in r.active(block)? {
            let path = format!("{name}/{}", b.name());
            if let Some(t) = b.str("type")
                && ![
                    "MooseVariable",
                    "MooseVariableConstMonomial",
                    "MooseVariableBase",
                ]
                .contains(&t.as_str())
            {
                return Err(unknown_object(&t, name, &b.loc));
            }
            let p = r.block(schema::variable(), b, &path)?;
            let not_yet = |param: &str| {
                Error::not_ported(format!(
                    "variables with {param} = {} are not ported yet",
                    p.get(param).unwrap_or_default()
                ))
                .at(p.loc_of(param))
            };
            let order = match p.option("order")?.as_str() {
                "CONSTANT" => 0,
                "FIRST" => 1,
                "SECOND" => 2,
                _ => return Err(not_yet("order")),
            };
            let fe = match (p.option("family")?.as_str(), order) {
                ("LAGRANGE", 1 | 2) => FeType {
                    family: Family::Lagrange,
                    order,
                },
                ("MONOMIAL", _) => FeType {
                    family: Family::Monomial,
                    order,
                },
                ("LAGRANGE", _) => return Err(not_yet("order")),
                _ => return Err(not_yet("family")),
            };
            if p.uint("components")? != 1 || p.strs("initial_condition").len() > 1 {
                return Err(not_yet("components"));
            }
            if p.bool("fv")? {
                return Err(not_yet("fv"));
            }
            if name == "Variables" && fe.family == Family::Monomial {
                return Err(Error::not_ported(
                    "discontinuous nonlinear variables are not ported yet",
                )
                .at(&p.loc));
            }
            let blocks = if p.is_set("block") {
                Some(
                    mesh.resolve_blocks(&p.strs("block"))
                        .map_err(|e| e.at(p.loc_of("block")))?,
                )
            } else {
                None
            };
            if out.iter().any(|v| v.name == b.name()) {
                return Err(
                    Error::input(format!("Variable '{}' already exists", b.name())).at(&b.loc),
                );
            }
            // an initial value, or an [InitialCondition] sub-block
            let own = |ics: &mut Vec<Item>, node: &Node, class: &str| -> Result<()> {
                let mut item = r.item(
                    node,
                    &format!("{path}/InitialCondition"),
                    class,
                    "ICs",
                    &[Base::Ic],
                );
                if let Ok(i) = &mut item {
                    i.p.name = format!("{}_ic", b.name());
                }
                ics.push(item?);
                Ok(())
            };
            let node = |extra: &str| -> Result<Node> {
                let t = format!("[ic]\nvariable = {}\n{extra}[]", b.name());
                let mut root = mrs_hit::parse("initial condition", &t)?;
                let mut n = root.children.remove(0);
                n.loc = b.loc.clone();
                Ok(n)
            };
            if let Some(v) = p.get("initial_condition") {
                own(ics, &node(&format!("value = '{v}'\n"))?, "ConstantIC")?;
            }
            for s in b.sections() {
                if s.name() != "InitialCondition" {
                    return Err(
                        Error::input(format!("unexpected section '{path}/{}'", s.name()))
                            .at(&s.loc),
                    );
                }
                let class = s.str("type").ok_or_else(|| {
                    Error::input(format!(
                        "missing required parameter '{path}/InitialCondition/type'"
                    ))
                    .at(&s.loc)
                })?;
                let mut n = s.clone();
                n.children.extend(node("")?.children);
                own(ics, &n, &class)?;
            }
            out.push(VarSpec {
                name: b.name().to_string(),
                fe,
                blocks,
            });
        }
    }
    Ok(out)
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
        if (TEXT.contains(&d.name) && d.name != "vals")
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

/// Adds the materials in dependency order; returns the properties each one declares and where.
fn build_materials(
    items: &[Item],
    mesh: &Mesh,
    env: &mut Env,
    physics: &mut Physics,
    requests: &mut Vec<(String, String, Vec<i32>)>,
) -> Result<Vec<(Vec<String>, Vec<i32>)>> {
    let mut built = Vec::new();
    for i in items {
        if i.p.is_set("boundary") {
            return Err(
                Error::not_ported("boundary-restricted materials are not ported yet")
                    .at(i.p.loc_of("boundary")),
            );
        }
        let blocks = mesh
            .resolve_blocks(&i.p.strs("block"))
            .map_err(|e| e.at(i.p.loc_of("block")))?;
        let Builder::Material(make) = i.class.build else {
            return Err(wrong(i));
        };
        let mut b = Build::new(&i.p, env);
        let obj = make(&mut b)?;
        requests.extend(
            b.used
                .iter()
                .map(|u| (u.clone(), i.p.name.clone(), blocks.clone())),
        );
        built.push((obj, b.used, b.declared, b.offsets, blocks));
    }
    let overlap = |a: &[i32], b: &[i32]| a.iter().any(|x| b.contains(x));
    let mut deps = Vec::new();
    for (i, a) in built.iter().enumerate() {
        for b in &built[..i] {
            if let Some(d) = a.2.iter().find(|d| b.2.contains(d) && overlap(&a.4, &b.4)) {
                let block =
                    a.4.iter()
                        .find(|x| b.4.contains(x))
                        .copied()
                        .unwrap_or_default();
                return Err(items[i].p.obj_err(format_args!(
                    "The following material properties are declared on block {block} by multiple materials: {d}"
                )));
            }
        }
        deps.push(
            (0..built.len())
                .filter(|&j| {
                    built[j].2.iter().any(|d| a.1.contains(d)) && overlap(&a.4, &built[j].4)
                })
                .collect::<Vec<_>>(),
        );
    }
    let order = graph::order("Materials", &located(items), &deps)?;
    let declared = built.iter().map(|b| (b.2.clone(), b.4.clone())).collect();
    let mut built: Vec<Option<_>> = built.into_iter().map(Some).collect();
    for i in order {
        if let Some((obj, _, _, offsets, blocks)) = built[i].take() {
            physics.materials.push(MaterialTerm {
                name: items[i].p.name.clone(),
                obj,
                offsets,
                blocks,
            });
        }
    }
    Ok(declared)
}

/// Every property that is read must be declared on the same block.
fn check_properties(
    declared: &[(Vec<String>, Vec<i32>)],
    requests: &[(String, String, Vec<i32>)],
) -> Result<()> {
    let mut text = Vec::new();
    for (prop, by, blocks) in requests {
        for b in blocks {
            let found = declared
                .iter()
                .any(|(names, on)| on.contains(b) && names.contains(prop));
            if !found {
                text.push(format!(
                    "Material property '{prop}', requested by '{by}' is not defined on block {b}"
                ));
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
    Exec::parse(&p.strs("execute_on")).ok_or_else(|| {
        Error::not_ported(format!(
            "execute_on = '{}' is not ported yet",
            p.get("execute_on").unwrap_or_default()
        ))
        .at(p.loc_of("execute_on"))
    })
}

fn build_aux(
    items: &[Item],
    mesh: &Mesh,
    aux: &[VarSpec],
    env: &mut Env,
    requests: &mut Vec<(String, String, Vec<i32>)>,
) -> Result<Vec<AuxTerm>> {
    let mut terms = Vec::new();
    for i in items {
        let mut b = Build::new(&i.p, env);
        let var = own_variable(&b, false)?;
        let blocks = object_blocks(&i.p, mesh, &aux[var])?;
        let bnd = boundaries(&i.p, mesh)?;
        if !aux[var].fe.is_nodal() && aux[var].fe.order > 0 {
            return Err(Error::not_ported(
                "auxiliary kernels on higher-order monomials are not ported yet",
            )
            .at(&i.p.loc));
        }
        let Builder::Aux(make) = i.class.build else {
            return Err(wrong(i));
        };
        let obj = make(&mut b)?;
        if !b.used.is_empty() && aux[var].fe.is_nodal() {
            return Err(i
                .p
                .obj_err("Nodal AuxKernels cannot use material properties"));
        }
        let at = bnd
            .as_ref()
            .map_or(blocks.clone(), |s| side_blocks(mesh, s));
        requests.extend(
            b.used
                .into_iter()
                .map(|u| (u, i.p.name.clone(), at.clone())),
        );
        let pps = b.pps;
        terms.push(AuxTerm {
            name: i.p.name.clone(),
            obj,
            var,
            blocks,
            boundaries: bnd,
            on: exec_flags(&i.p)?,
            pps,
        });
    }
    // a kernel runs after the kernels that compute the auxiliary variables it reads
    let names: Vec<String> = aux.iter().map(|v| v.name.clone()).collect();
    let deps: Vec<Vec<usize>> = items
        .iter()
        .enumerate()
        .map(|(k, i)| {
            let read = references(&i.p, &names, &["variable"]);
            (0..terms.len())
                .filter(|&j| j != k && read.contains(&terms[j].var))
                .collect()
        })
        .collect();
    let order = graph::order("AuxKernels", &located(items), &deps)?;
    let mut terms: Vec<Option<AuxTerm>> = terms.into_iter().map(Some).collect();
    Ok(order.into_iter().filter_map(|i| terms[i].take()).collect())
}

fn build_postprocessors(
    items: &[Item],
    mesh: &Mesh,
    env: &mut Env,
    requests: &mut Vec<(String, String, Vec<i32>)>,
) -> Result<(Vec<PpTerm>, Vec<usize>)> {
    use mrs_objects::Postprocessor as P;
    let mut terms = Vec::new();
    for i in items {
        let mut b = Build::new(&i.p, env);
        let Builder::Postprocessor(make) = i.class.build else {
            return Err(wrong(i));
        };
        let obj = make(&mut b)?;
        let bnd = boundaries(&i.p, mesh)?;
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
        let at = bnd
            .as_ref()
            .map_or(blocks.clone(), |s| side_blocks(mesh, s));
        requests.extend(
            b.used
                .into_iter()
                .map(|u| (u, i.p.name.clone(), at.clone())),
        );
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
        });
    }
    let deps: Vec<Vec<usize>> = terms.iter().map(|t: &PpTerm| t.pps.clone()).collect();
    let order = graph::order("Postprocessors", &located(items), &deps)?;
    Ok((terms, order))
}

fn build_ics(
    items: &[Item],
    mesh: &Mesh,
    solution: &[VarSpec],
    aux: &[VarSpec],
    env: &mut Env,
) -> Result<Vec<IcTerm>> {
    let mut out: Vec<IcTerm> = Vec::new();
    for i in items {
        let mut b = Build::new(&i.p, env);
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
        out.push(IcTerm {
            name: i.p.name.clone(),
            obj,
            var,
            blocks,
            boundaries: bnd,
        });
    }
    Ok(out)
}

/// MOOSE's check that blocks and variables have kernels.
fn coverage(ph: &Physics, vars: &[VarSpec], mesh: &Mesh) -> Result<()> {
    if vars.is_empty() {
        return Ok(());
    }
    let lack: Vec<i32> = mesh
        .blocks()
        .into_iter()
        .filter(|&b| {
            vars.iter().any(|v| v.on_block(b)) && !ph.kernels.iter().any(|k| k.ids.contains(&b))
        })
        .collect();
    if !lack.is_empty() {
        let list = |f: &dyn Fn(&i32) -> String| lack.iter().map(f).collect::<Vec<_>>().join(" ");
        return Err(Error::input(format!(
            "Each subdomain must contain at least one Kernel.\nThe following block(s) lack an active kernel: {} (ids: {} )",
            list(&|b| mesh.block_names.get(b).cloned().unwrap_or_default()),
            list(&|b| b.to_string())
        )));
    }
    let mut lack: Vec<&str> = (0..vars.len())
        .filter(|v| !ph.kernels.iter().any(|k| k.var == *v))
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

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! `[Convergence]`: criteria that end the nonlinear iteration or a transient. Ported from
//! `framework/src/convergence` and `AddDefaultConvergenceAction.C`.

use crate::Reader;
use mrs_core::{Error, Result};
use mrs_exec::{
    Algorithm, Criterion, FixedPoint, FixedTolerances, Group, Limits, Reference, SteadyState,
    Symbol, Test, Tolerances, Track, Transform,
};
use mrs_expr::Expr;
use mrs_objects::{Build, Coupled, Env, Field, Tagged};
use mrs_params::{InputParameters, Ty, unknown_object};

pub(crate) const CLASSES: [&str; 10] = [
    FIXED,
    NONLINEAR,
    STEADY,
    "IterationCountConvergence",
    "MultiPostprocessorConvergence",
    "ParsedConvergence",
    "PostprocessorConvergence",
    "PostprocessorSteadyStateConvergence",
    REFERENCE,
    "SuppliedStatusConvergence",
];
const FIXED: &str = "DefaultMultiAppFixedPointConvergence";
const REFERENCE: &str = "ReferenceResidualConvergence";
const NONLINEAR: &str = "DefaultNonlinearConvergence";
const STEADY: &str = "DefaultSteadyStateConvergence";

/// Parameters that the executioner shares with the default criterion of the nonlinear solve.
pub(crate) fn nonlinear() -> InputParameters {
    InputParameters::new()
        .def("nl_rel_tol", Ty::Real, 1e-8, "Nonlinear Relative Tolerance")
        .def("nl_abs_tol", Ty::Real, 1e-50, "Nonlinear Absolute Tolerance")
        .def("nl_max_its", Ty::Uint, 50, "Max Nonlinear Iterations")
        .def("nl_forced_its", Ty::Uint, 0, "The Number of Forced Nonlinear Iterations")
        .def("nl_max_funcs", Ty::Uint, 10000, "Max Nonlinear solver function evaluations")
        .def("nl_rel_step_tol", Ty::Real, 0.0, "Nonlinear Relative step Tolerance")
        .def("nl_div_tol", Ty::Real, 1e10, "Nonlinear Relative Divergence Tolerance. A negative value disables this check.")
        .def("nl_abs_div_tol", Ty::Real, 1e50, "Nonlinear Absolute Divergence Tolerance. A negative value disables this check.")
        .def("n_max_nonlinear_pingpong", Ty::Uint, 100, "The maximum number of times the nonlinear residual can ping pong before requesting halting the current evaluation and requesting timestep cut for transient simulations")
        // libMesh does not pass it on to PETSc
        .ignored(&["nl_abs_step_tol"])
}

/// The same for the detection of a steady state.
pub(crate) fn steady() -> InputParameters {
    InputParameters::new()
        .def("steady_state_tolerance", Ty::Real, 1e-8, "Whenever the relative residual changes by less than this the solution will be considered to be at steady state.")
        .def("check_aux", Ty::Bool, false, "Whether to check the auxiliary system for convergence to steady-state. If false, then the solution vector from the solver system is used.")
        .def("normalize_solution_diff_norm_by_dt", Ty::Bool, true, "Whether to divide the solution difference norm by dt.")
}

/// The same for the iteration between applications.
pub(crate) fn fixed() -> InputParameters {
    InputParameters::new()
        .def("fixed_point_min_its", Ty::Uint, 1, "Specifies the minimum number of fixed point iterations.")
        .def("fixed_point_max_its", Ty::Uint, 1, "Specifies the maximum number of fixed point iterations.")
        .def("disable_fixed_point_residual_norm_check", Ty::Bool, false, "Disable the residual norm evaluation thus the three parameters fixed_point_rel_tol, fixed_point_abs_tol and fixed_point_force_norms.")
        .def("fixed_point_force_norms", Ty::Bool, false, "Force the evaluation of both the TIMESTEP_BEGIN and TIMESTEP_END norms regardless of the existence of active MultiApps with those execute_on flags, default: false.")
        .def("accept_on_max_fixed_point_iteration", Ty::Bool, false, "True to treat reaching the maximum number of fixed point iterations as converged.")
        .def("fixed_point_rel_tol", Ty::Real, 1e-8, "The relative nonlinear residual drop to shoot for during fixed point iterations. This check is performed based on the main app's nonlinear residual.")
        .range("fixed_point_rel_tol", "fixed_point_rel_tol>0")
        .def("fixed_point_abs_tol", Ty::Real, 1e-50, "The absolute nonlinear residual to shoot for during fixed point iterations. This check is performed based on the main app's nonlinear residual.")
        .range("fixed_point_abs_tol", "fixed_point_abs_tol>0")
        .opt("custom_pp", Ty::Str, "Postprocessor for custom fixed point convergence check.")
        .def("direct_pp_value", Ty::Bool, false, "True to use direct postprocessor value (scaled by value on first iteration). False (default) to use difference in postprocessor value between fixed point iterations.")
        .def("custom_rel_tol", Ty::Real, 1e-8, "The relative nonlinear residual drop to shoot for during fixed point iterations. This check is performed based on the postprocessor defined by custom_pp residual.")
        .range("custom_rel_tol", "custom_rel_tol>0")
        .def("custom_abs_tol", Ty::Real, 1e-50, "The absolute nonlinear residual to shoot for during fixed point iterations. This check is performed based on postprocessor defined by the custom_pp residual.")
        .range("custom_abs_tol", "custom_abs_tol>0")
}

/// Parameters of `FixedPointSolve` that belong to the executioner alone.
pub(crate) fn fixed_solve() -> InputParameters {
    fixed()
        .opt("multiapp_fixed_point_convergence", Ty::Str, "Name of the Convergence object to use to assess convergence of the MultiApp fixed point solve. If not provided, a default Convergence will be constructed internally from the executioner parameters.")
        .def("fixed_point_algorithm", Ty::Enum("picard secant steffensen"), "picard", "The fixed point algorithm to converge the sequence of problems.")
        .def("relaxation_factor", Ty::Real, 1.0, "Fraction of newly computed value to keep.Set between 0 and 2.")
        .range("relaxation_factor", "relaxation_factor>0 & relaxation_factor<2")
        .def("transformed_variables", Ty::Strs, "", "List of main app variables to transform during fixed point iterations")
        .def("transformed_postprocessors", Ty::Strs, "", "List of main app postprocessors to transform during fixed point iterations")
        .def("relaxed_variables", Ty::Strs, "", "List of main app variables to relax during fixed point iterations")
        .opt("auto_advance", Ty::Bool, "Whether to automatically advance sub-applications regardless of whether their solve converges, for transient executioners only.")
        .ignored(&["max_xfem_update", "update_xfem_at_timestep_begin"])
}

/// Parameters of `ReferenceResidualInterface`.
pub(crate) fn reference() -> InputParameters {
    InputParameters::new()
        .only(&[("solver_sys", "nl0")])
        .opt("residual_vector", Ty::Str, "The tag name of the custom vector tag to use in place of the residual vector.")
        .opt("reference_vector", Ty::Str, "The tag name of the reference residual vector.")
        .def("acceptable_multiplier", Ty::Real, 1.0, "Multiplier applied to relative tolerance for acceptable limit")
        .def("acceptable_iterations", Ty::Uint, 0, "Iterations after which convergence to acceptable limits is accepted")
        .opt("group_variables", Ty::Str, "Name of variables that are grouped together to check convergence. (Multiple groups can be provided, separated by semicolon)")
        .opt("converge_on", Ty::Strs, "If supplied, use only these variables in the individual variable convergence check")
        .opt("variable_nl_abs_tol", Ty::Strs, "Pairs of a variable name and the absolute tolerance that replaces nl_abs_tol in that variable's convergence check.")
        .def("unscale_the_residual", Ty::Bool, false, "If set to true, utilize the variable specific residual scalar to unscale the residual before comparing against the absolute tolerance.")
        .def("normalization_type", Ty::Enum("global_L2 local_L2 global_Linf local_Linf"), "global_L2", "The normalization type used to compare the reference and actual residuals.")
        .def("zero_reference_residual_treatment", Ty::Enum("zero_tolerance relative_tolerance"), "relative_tolerance", "Determine behavior if a reference residual value of zero is present for a particular variable.")
}

pub(crate) fn schema(class: &str) -> Option<InputParameters> {
    let p = InputParameters::new()
        .def("enable", Ty::Bool, true, "Set the enabled status of the MooseObject.")
        .def("verbose", Ty::Bool, false, "Enable printing of additional information, including convergence and divergence reasons.")
        .ignored(&["control_tags"]);
    let count = |p: InputParameters| {
        p.def(
            "min_iterations",
            Ty::Uint,
            0,
            "Minimum number of iterations",
        )
        .def(
            "max_iterations",
            Ty::Uint,
            50,
            "Maximum number of iterations",
        )
        .def(
            "converge_at_max_iterations",
            Ty::Bool,
            false,
            "Converge at 'max_iterations' instead of diverging",
        )
    };
    let one = |p: InputParameters| {
        p.req(
            "postprocessor",
            Ty::Str,
            "Post-processor to use for convergence criteria",
        )
        .req(
            "tolerance",
            Ty::Real,
            "Tolerance to use for convergence criteria",
        )
    };
    Some(match class {
        NONLINEAR => p.plus(nonlinear()),
        REFERENCE => p.plus(nonlinear()).plus(reference()),
        STEADY => p.plus(steady()),
        FIXED => p.plus(fixed()),
        "IterationCountConvergence" => count(p),
        "MultiPostprocessorConvergence" => count(p)
            .req("postprocessors", Ty::Strs, "Postprocessors to check")
            .opt("descriptions", Ty::Strs, "Description of each Postprocessor. If not provided, the Postprocessor names are used as their descriptions.")
            .req("tolerances", Ty::Reals, "Tolerance for each Postprocessor"),
        "ParsedConvergence" => p
            .req("convergence_expression", Ty::Str, "Expression to parse for convergence")
            .opt("divergence_expression", Ty::Str, "Expression to parse for divergence")
            .opt("symbol_names", Ty::Strs, "Symbol names to use in the parsed expressions")
            .opt("symbol_values", Ty::Strs, "Values (Convergence names, Postprocessor names, Function names, and constants) corresponding to each entry in 'symbol_names'")
            .ignored(&["enable_jit", "enable_ad_cache", "enable_auto_optimize", "disable_fpoptimizer"])
            .unported(&["epsilon"])
            .only(&[("evalerror_behavior", "nan")]),
        "PostprocessorConvergence" => one(count(p)),
        "PostprocessorSteadyStateConvergence" => one(p),
        "SuppliedStatusConvergence" => count(p).req("convergence_statuses", Ty::Ints, "List of convergence status integers for each iteration. Valid values are: -1 for diverged, 0 for iterating, and 1 for converged."),
        _ => return None,
    })
}

/// Reads shared parameters: the executioner wins, and both must not be set.
struct Shared<'a> {
    own: &'a InputParameters,
    executioner: &'a InputParameters,
    both: Vec<&'static str>,
}
impl Shared<'_> {
    fn of(&mut self, name: &'static str) -> &InputParameters {
        if !self.executioner.is_set(name) {
            return self.own;
        }
        if self.own.is_set(name) {
            self.both.push(name);
        }
        self.executioner
    }
    fn real(&mut self, name: &'static str) -> Result<f64> {
        self.of(name).real(name)
    }
    fn uint(&mut self, name: &'static str) -> Result<usize> {
        self.of(name).uint(name)
    }
    fn bool(&mut self, name: &'static str) -> Result<bool> {
        self.of(name).bool(name)
    }
    fn done(self) -> Result<()> {
        if self.both.is_empty() {
            return Ok(());
        }
        Err(self.own.obj_err(format_args!(
            "The following parameters were set in both this Convergence object and the executioner:\n{}",
            listed(&self.both)
        )))
    }
}

fn listed(names: &[&str]) -> String {
    names.iter().map(|n| format!("  {n}\n")).collect()
}

/// The tolerances of the parameters `own`, unless `executioner` sets them.
pub(crate) fn tolerances(
    own: &InputParameters,
    executioner: &InputParameters,
) -> Result<Tolerances> {
    let mut s = Shared {
        own,
        executioner,
        both: Vec::new(),
    };
    s.of("nl_abs_step_tol");
    let t = Tolerances {
        rel_tol: s.real("nl_rel_tol")?,
        abs_tol: s.real("nl_abs_tol")?,
        max_its: s.uint("nl_max_its")?,
        forced_its: s.uint("nl_forced_its")?,
        max_funcs: s.uint("nl_max_funcs")?,
        rel_step_tol: s.real("nl_rel_step_tol")?,
        div_tol: s.real("nl_div_tol")?,
        abs_div_tol: s.real("nl_abs_div_tol")?,
        max_pingpong: s.uint("n_max_nonlinear_pingpong")?,
    };
    s.done()?;
    Ok(t)
}

fn steady_state(own: &InputParameters, executioner: &InputParameters) -> Result<Test> {
    let mut s = Shared {
        own,
        executioner,
        both: Vec::new(),
    };
    let t = SteadyState {
        tolerance: s.real("steady_state_tolerance")?,
        aux: s.bool("check_aux")?,
        per_time: s.bool("normalize_solution_diff_norm_by_dt")?,
    };
    s.done()?;
    Ok(Test::Steady(t))
}

fn fixed_tolerances(
    own: &InputParameters,
    executioner: &InputParameters,
    env: &mut Env,
) -> Result<FixedTolerances> {
    let mut s = Shared {
        own,
        executioner,
        both: Vec::new(),
    };
    let custom_name = match s.of("custom_pp").is_set("custom_pp") {
        true => s.of("custom_pp").str("custom_pp")?,
        false => String::new(),
    };
    let from = s.of("custom_pp").clone();
    let t = FixedTolerances {
        its: (
            s.uint("fixed_point_min_its")?,
            s.uint("fixed_point_max_its")?,
        ),
        min_given: s.of("fixed_point_min_its").is_set("fixed_point_min_its"),
        norms: !s.bool("disable_fixed_point_residual_norm_check")?,
        force: s.bool("fixed_point_force_norms")?,
        accept_last: s.bool("accept_on_max_fixed_point_iteration")?,
        rel_tol: s.real("fixed_point_rel_tol")?,
        abs_tol: s.real("fixed_point_abs_tol")?,
        custom: match custom_name.is_empty() {
            true => None,
            false => Some(Build::new(&from, env).pp("custom_pp")?),
        },
        custom_name,
        direct: s.bool("direct_pp_value")?,
        custom_rel_tol: s.real("custom_rel_tol")?,
        custom_abs_tol: s.real("custom_abs_tol")?,
    };
    s.done()?;
    let set = |n: &str| own.is_set(n) || executioner.is_set(n);
    if t.its.0 > t.its.1 {
        return Err(from.err(
            "fixed_point_min_its",
            "The minimum number of fixed point iterations may not exceed the maximum.",
        ));
    }
    for n in [
        "fixed_point_rel_tol",
        "fixed_point_abs_tol",
        "fixed_point_force_norms",
    ] {
        if !t.norms && set(n) {
            env.warnings.push(format!(
                "{n} will be ignored because the fixed point residual check is disabled."
            ));
        }
    }
    Ok(t)
}

/// The variables and postprocessors that a fixed-point iteration changes.
pub(crate) fn transform(
    factor: f64,
    variables: &[String],
    postprocessors: &[String],
    env: &Env,
) -> Result<Transform> {
    let mut vars = Vec::new();
    for v in variables {
        if let Some((_, of)) = env.fields.get(v) {
            vars.extend(of.iter().copied());
            continue;
        }
        let at = |names: &[String]| names.iter().position(|n| n == v);
        let one = (at(&env.solution).map(Coupled::Sol)).or(at(&env.aux).map(Coupled::Aux));
        vars.push(one.ok_or_else(|| {
            Error::input(format!("Unknown variable '{v}' in 'transformed_variables'"))
        })?);
    }
    let aux = vars.iter().filter(|v| matches!(v, Coupled::Aux(_))).count();
    if aux != 0 && aux != vars.len() {
        return Err(Error::input(
            "Transformed variables must all belong to the same system. Auxiliary and each solver system cannot be mixed",
        ));
    }
    let slot = |n: &String| {
        (env.postprocessors.iter().position(|p| p == n)).ok_or_else(|| {
            Error::input(format!(
                "A Postprocessor with the name \"{n}\" was not found"
            ))
        })
    };
    let pps = postprocessors.iter().map(slot).collect::<Result<_>>()?;
    Ok(Transform::new(factor, vars, pps))
}

/// `FixedPointSolve::FixedPointSolve`
fn fixed_point(p: &InputParameters, env: &mut Env) -> Result<FixedPoint> {
    let mut variables = p.strs("transformed_variables");
    if p.is_set("relaxed_variables") {
        variables = p.strs("relaxed_variables");
        env.deprecated
            .push("Relaxed variables is deprecated, use transformed_variables instead.".into());
    }
    let postprocessors = p.strs("transformed_postprocessors");
    let factor = p.real("relaxation_factor")?;
    if !variables.is_empty() && !postprocessors.is_empty() {
        env.warnings.push("Both variable and postprocessor transformation are active. If the two share dofs, the transformation will not be correct.".into());
    }
    if factor != 1.0 && variables.is_empty() && postprocessors.is_empty() {
        return Err(p.err("relaxation_factor", "Relaxation factor must act on at least one 'transformed_variables' or one 'transformed_postprocessors'"));
    }
    let iterates = p.uint("fixed_point_max_its")? > 1
        || p.uint("fixed_point_min_its")? > 1
        || p.is_set("multiapp_fixed_point_convergence");
    let changes = [
        (factor != 1.0, "'relaxation_factor', "),
        (!variables.is_empty(), "'transformed_variables', "),
        (!postprocessors.is_empty(), "'transformed_postprocessors', "),
    ];
    if !iterates && changes.iter().any(|c| c.0) {
        let list: String = changes.iter().filter(|c| c.0).map(|c| c.1).collect();
        return Err(p.err("fixed_point_min_its", format_args!("Parameter(s) {list} were passed to the Executioner for multiapp fixed point iterations, but fixed point iterations are only activiated if 'fixed_point_min_its', 'fixed_point_max_its' or 'multiapp_fixed_point_convergence' are passed")));
    }
    let mut found = FixedPoint::default();
    found.iterates = iterates;
    found.algorithm = match p.option("fixed_point_algorithm")?.as_str() {
        "SECANT" => Algorithm::Secant,
        "STEFFENSEN" => Algorithm::Steffensen,
        _ => Algorithm::Picard,
    };
    if p.is_set("auto_advance") {
        found.auto_advance = Some(p.bool("auto_advance")?);
    }
    found.own = transform(factor, &variables, &postprocessors, env)?;
    Ok(found)
}

/// The criteria of a problem.
#[derive(Default)]
pub(crate) struct Criteria {
    pub all: Vec<Criterion>,
    /// Ends the nonlinear iteration instead of `tolerances`.
    pub nonlinear: Option<usize>,
    /// The tolerances that PETSc is told.
    pub tolerances: Tolerances,
    /// The default criterion takes part, which does not use PETSc's own tolerances.
    pub by_tolerances: bool,
    /// Ends a transient.
    pub steady: Option<usize>,
    /// Iteration with other applications.
    pub fixed: FixedPoint,
}

fn position(all: &[Criterion], name: &str) -> Result<usize> {
    all.iter()
        .position(|c| c.name == name)
        .ok_or_else(|| Error::input(format!("The Convergence object '{name}' does not exist.")))
}

/// `checkUnused...ConvergenceParameters`
fn unused(executioner: &InputParameters, shared: &InputParameters, what: &str) -> Result<()> {
    let names: Vec<&str> = (shared.decls().iter().map(|d| d.name))
        .chain((what == "nonlinear").then_some("nl_abs_step_tol"))
        .filter(|n| executioner.is_set(n))
        .collect();
    if names.is_empty() {
        return Ok(());
    }
    Err(Error::input(format!(
        "The following {what} convergence parameters were set in the executioner, but are not used:\n{}",
        listed(&names)
    )))
}

/// Reads the criteria and which of them the executioner uses.
pub(crate) fn read(r: &Reader, executioner: &InputParameters, env: &mut Env) -> Result<Criteria> {
    let mut params = Vec::new();
    for block in r.root.sections().filter(|s| s.name() == "Convergence") {
        for b in r.active(block)? {
            let path = format!("Convergence/{}", b.name());
            let class = b.str("type").ok_or_else(|| {
                Error::input(format!("missing required parameter '{path}/type'")).at(&b.loc)
            })?;
            let p = schema(&class).ok_or_else(|| unknown_object(&class, "Convergence", &b.loc))?;
            let p = r.block_of(&class, p, b, &path)?;
            if p.bool("enable")? {
                params.push(p);
            }
        }
    }
    let names: Vec<String> = params.iter().map(|p| p.name.clone()).collect();
    let verbose = executioner.bool("verbose")?;
    let mut all = Vec::new();
    for p in &params {
        let limits = match p.declares("max_iterations") {
            true => Some(Limits {
                min: p.uint("min_iterations")?,
                max: p.uint("max_iterations")?,
                converge: p.bool("converge_at_max_iterations")?,
            }),
            false => None,
        };
        if limits.is_some_and(|l| l.max < l.min) {
            return Err(p.obj_err("'max_iterations' must be >= 'min_iterations'."));
        }
        all.push(Criterion {
            name: p.name.clone(),
            verbose: verbose || p.bool("verbose")?,
            test: test(p, executioner, &names, r.steered, env)?,
            limits,
        });
    }
    loops(&all)?;

    let mut found = Criteria {
        tolerances: tolerances(executioner, &InputParameters::new())?,
        by_tolerances: true,
        ..Criteria::default()
    };
    // the classes of a criterion and of those it combines
    let direct = |k: usize| &*params[k].class;
    let wrong = |class: &str, only: &str| {
        Error::input(format!("{class} can only be used with {only}."))
            .at(executioner.loc_of("nonlinear_convergence"))
    };
    if executioner.is_set("nonlinear_convergence") {
        let [name] = &executioner.strs("nonlinear_convergence")[..] else {
            return Err(executioner.err(
                "nonlinear_convergence",
                "The number of convergence objects must equal the number of nonlinear systems",
            ));
        };
        let k = position(&all, name)?;
        match direct(k) {
            STEADY => return Err(wrong(STEADY, "steady-state detection")),
            FIXED => return Err(wrong(FIXED, "MultiApp fixed point solves")),
            NONLINEAR | REFERENCE => {}
            _ => unused(executioner, &nonlinear(), "nonlinear")?,
        }
        found.nonlinear = Some(k);
        found.by_tolerances = false;
        found.tolerances = Tolerances::default();
        if let Some(t) = last_tolerances(&all, k) {
            found.tolerances = t.clone();
            found.by_tolerances = true;
        }
    }
    let problem = (r.root.find("Problem"))
        .filter(|b| b.str("type").as_deref() == Some("ReferenceResidualProblem"));
    if let (Some(b), None) = (problem, found.nonlinear) {
        let p = crate::run::schema("ReferenceResidualProblem").unwrap_or_default();
        let p = r.block_of("ReferenceResidualProblem", p, b, "Problem")?;
        let tolerances = found.tolerances.clone();
        all.push(Criterion {
            name: "default_nonlinear_convergencenl0".into(),
            verbose,
            test: by_reference(&p, tolerances, env)?,
            limits: None,
        });
        found.nonlinear = Some(all.len() - 1);
    }
    found.fixed = fixed_point(executioner, env)?;
    if executioner.is_set("multiapp_fixed_point_convergence") {
        let name = executioner.str("multiapp_fixed_point_convergence")?;
        match direct(position(&all, &name)?) {
            c @ (NONLINEAR | REFERENCE) => return Err(wrong(c, "nonlinear solves")),
            STEADY => return Err(wrong(STEADY, "steady-state detection")),
            FIXED => {
                let k = position(&all, &name)?;
                found.fixed.tolerances = fixed_tolerances(&params[k], executioner, env)?;
            }
            _ => {
                unused(executioner, &fixed(), "MultiApp fixed point")?;
                found.fixed.criterion = Some(position(&all, &name)?);
            }
        }
        if found.fixed.algorithm == Algorithm::Steffensen && found.fixed.criterion.is_some() {
            return Err(Error::input(
                "Only DefaultMultiAppFixedPointConvergence objects may be used for 'multiapp_fixed_point_convergence' when using the Steffensen fixed point algorithm.",
            ));
        }
    } else {
        found.fixed.tolerances = fixed_tolerances(executioner, &InputParameters::new(), env)?;
    }
    if executioner.declares("steady_state_detection") {
        found.steady = Some(if executioner.is_set("steady_state_convergence") {
            let k = position(&all, &executioner.str("steady_state_convergence")?)?;
            match direct(k) {
                c @ (NONLINEAR | REFERENCE) => return Err(wrong(c, "nonlinear solves")),
                STEADY => {}
                FIXED => return Err(wrong(FIXED, "MultiApp fixed point solves")),
                _ => unused(executioner, &steady(), "steady-state")?,
            }
            k
        } else {
            all.push(Criterion {
                name: "default_steady_state_convergence".into(),
                verbose,
                test: steady_state(executioner, &InputParameters::new())?,
                limits: None,
            });
            all.len() - 1
        });
    }
    found.all = all;
    Ok(found)
}

/// The tolerances that are set last on the solver: those of the criterion or of the last one
/// that it combines.
fn last_tolerances(all: &[Criterion], k: usize) -> Option<&Tolerances> {
    match &all[k].test {
        Test::Nonlinear(t, _) => Some(t),
        Test::Reference(r) => Some(&r.tol),
        Test::Parsed { symbols, .. } => symbols.iter().rev().find_map(|s| match s {
            Symbol::Criterion(c) => last_tolerances(all, *c),
            _ => None,
        }),
        _ => None,
    }
}

/// Criteria that combine each other in a circle would never give an answer.
fn loops(all: &[Criterion]) -> Result<()> {
    let names: Vec<_> = (all.iter())
        .map(|c| (c.name.clone(), mrs_core::Loc::default()))
        .collect();
    let deps: Vec<Vec<usize>> = (all.iter())
        .map(|c| match &c.test {
            Test::Parsed { symbols, .. } => (symbols.iter())
                .filter_map(|s| match s {
                    Symbol::Criterion(k) => Some(*k),
                    _ => None,
                })
                .collect(),
            _ => Vec::new(),
        })
        .collect();
    crate::graph::order("Convergence", &names, &deps).map(|_| ())
}

fn test(
    p: &InputParameters,
    executioner: &InputParameters,
    names: &[String],
    steered: bool,
    env: &mut Env,
) -> Result<Test> {
    if p.class == REFERENCE {
        return by_reference(p, tolerances(p, executioner)?, env);
    }
    let mut b = Build::new(p, env);
    Ok(match &*p.class {
        NONLINEAR => Test::Nonlinear(tolerances(p, executioner)?, Track::default()),
        STEADY => {
            if !executioner.declares("steady_state_detection") {
                return Err(p.obj_err("DefaultSteadyStateConvergence can only be used for Executioners derived from TransientBase."));
            }
            steady_state(p, executioner)?
        }
        "SuppliedStatusConvergence" => Test::Supplied(p.ints("convergence_statuses")?),
        "PostprocessorConvergence" => {
            Test::Postprocessor(b.pp("postprocessor")?, p.real("tolerance")?)
        }
        "PostprocessorSteadyStateConvergence" => {
            Test::SteadyPostprocessor(b.pp("postprocessor")?, p.real("tolerance")?)
        }
        "MultiPostprocessorConvergence" => {
            let of = p.strs("postprocessors");
            let mut texts = match p.is_set("descriptions") {
                true => p.strs("descriptions"),
                false => of.clone(),
            };
            let tolerances = p.reals("tolerances")?;
            if texts.len() != of.len() || tolerances.len() != of.len() {
                return Err(p.obj_err("The parameters 'postprocessors', 'descriptions', and 'tolerances' must be the same size."));
            }
            let width = texts.iter().map(String::len).max().unwrap_or(0);
            texts.iter_mut().for_each(|t| *t = format!("{t:width$}"));
            let mut list = Vec::new();
            for ((text, name), tol) in texts.into_iter().zip(&of).zip(tolerances) {
                list.push((text, b.pp_named("postprocessors", name)?, tol));
            }
            Test::Postprocessors(list)
        }
        "ParsedConvergence" => parsed(&mut b, names, steered)?,
        _ => Test::Count,
    })
}

/// Whether `name` fits a pattern with `*` and `?`.
fn fits(name: &[u8], pattern: &[u8]) -> bool {
    match (name, pattern) {
        ([], []) => true,
        (_, [b'*', rest @ ..]) => fits(name, rest) || !name.is_empty() && fits(&name[1..], pattern),
        ([_, n @ ..], [b'?', p @ ..]) => fits(n, p),
        ([a, n @ ..], [b, p @ ..]) => a == b && fits(n, p),
        _ => false,
    }
}

fn by_reference(p: &InputParameters, tol: Tolerances, env: &mut Env) -> Result<Test> {
    let tag = |param: &str| -> Result<Option<Tagged>> {
        if !p.is_set(param) {
            return Ok(None);
        }
        let name = p.str(param)?;
        let found = env.tags.vector(&name).ok_or_else(|| {
            let name = name.to_uppercase();
            p.err(param, format_args!("Vector tag '{name}' does not exist"))
        })?;
        Ok(Some(found))
    };
    let (residual, reference) = (tag("residual_vector")?, tag("reference_vector")?);
    let norm = p.option("normalization_type")?;
    let local = norm.starts_with("LOCAL");
    let names = ["global_L2", "local_L2", "global_Linf", "local_Linf"];
    let norm = names.into_iter().find(|n| n.eq_ignore_ascii_case(&norm));
    let norm = norm.unwrap_or("global_L2").to_string();
    if reference.is_none() {
        env.deprecated.push("No `reference_vector` is provided, thus the Reference Residual convergence method will revert to default tolerance checking. `reference_vector` will become a required parameter on June 1st, 2027.".into());
        if local {
            return Err(p.err(
                "reference_vector",
                "If local norm is used, a reference_vector must be provided.",
            ));
        }
    }
    let groups = match reference {
        Some(_) => groups(p, env)?,
        None => Vec::new(),
    };
    Ok(Test::Reference(Box::new(Reference {
        tol,
        track: Track::default(),
        residual,
        reference,
        local,
        largest: norm.ends_with("Linf"),
        norm,
        multiplier: p.real("acceptable_multiplier")?,
        after: p.uint("acceptable_iterations")?,
        strict: p.option("zero_reference_residual_treatment")? == "ZERO_TOLERANCE",
        unscaled: p.bool("unscale_the_residual")?,
        groups,
    })))
}

/// The variables that are checked together (`ReferenceResidualConvergence::initialSetup`).
fn groups(p: &InputParameters, env: &Env) -> Result<Vec<Group>> {
    // a scalar variable counts as one, whatever its order
    let mut vars: Vec<(String, Vec<usize>)> = Vec::new();
    for (i, n) in env.solution.iter().enumerate() {
        let scalar = env
            .fields
            .iter()
            .find(|(_, (kind, of))| *kind == Field::Scalar && of.contains(&Coupled::Sol(i)));
        let name = scalar.map_or(n, |s| s.0);
        match vars.last_mut() {
            Some(last) if last.0 == *name => last.1.push(i),
            _ => vars.push((name.clone(), vec![i])),
        }
    }
    let known = |n: &String| vars.iter().any(|v| v.0 == *n);
    let on = p.strs("converge_on");
    let checked = |n: &str| on.is_empty() || on.iter().any(|c| fits(n.as_bytes(), c.as_bytes()));
    let given: Vec<Vec<String>> = match p.is_set("group_variables") {
        true => (p.str("group_variables")?.split(';'))
            .map(mrs_params::words)
            .filter(|g| !g.is_empty())
            .collect(),
        false => Vec::new(),
    };
    for g in &given {
        if let [one] = &g[..] {
            let text = format!("variable {one} is not grouped with other variables.");
            return Err(p.err("group_variables", text));
        }
        if let Some(n) = g.iter().find(|n| !known(n)) {
            let text = format!("Variable '{n}' is not a variable of the nonlinear system 'nl0'.");
            return Err(p.err("group_variables", text));
        }
    }
    let mut seen = std::collections::BTreeSet::new();
    if !given.iter().flatten().all(|n| seen.insert(n)) {
        let text = "A variable cannot be included in multiple groups.";
        return Err(p.err("group_variables", text));
    }
    if let Some(n) = given.iter().flatten().find(|n| !checked(n)) {
        return Err(p.err("converge_on", format_args!("You added variable '{n}' to a group but excluded it from the convergence check. This is not permitted.")));
    }
    let mut own = std::collections::BTreeMap::new();
    for pair in p.strs("variable_nl_abs_tol").chunks(2) {
        let err = |text: String| p.err("variable_nl_abs_tol", text);
        let value = pair.get(1).and_then(|v| v.parse::<f64>().ok());
        let Some(value) = value else {
            return Err(err(format!("no tolerance follows '{}'", pair[0])));
        };
        if !known(&pair[0]) {
            return Err(err(format!(
                "Variable '{}' is not a variable of nonlinear system 'nl0'.",
                pair[0]
            )));
        }
        if value < 0.0 {
            return Err(err(format!(
                "The absolute tolerance of variable '{}' must be non-negative.",
                pair[0]
            )));
        }
        own.insert(pair[0].clone(), value);
    }
    let alone = (vars.iter().map(|v| &v.0))
        .filter(|n| !seen.contains(n) && checked(n))
        .map(|n| vec![n.clone()]);
    let mut out = Vec::new();
    for names in given.iter().cloned().chain(alone) {
        // in the order of the system
        let of: Vec<&(String, Vec<usize>)> = vars.iter().filter(|v| names.contains(&v.0)).collect();
        let list: Vec<&str> = of.iter().map(|v| &*v.0).collect();
        let name = match &list[..] {
            [one] => (*one).to_string(),
            _ => format!("({})", list.join(", ")),
        };
        let abs_tol = own.get(&of[0].0).copied();
        if of.iter().any(|v| own.get(&v.0).copied() != abs_tol) {
            return Err(p.err(
                "variable_nl_abs_tol",
                format_args!(
                    "The variables in group {name} must all have the same absolute tolerance."
                ),
            ));
        }
        out.push(Group {
            name,
            vars: of.iter().flat_map(|v| v.1.clone()).collect(),
            abs_tol,
        });
    }
    Ok(out)
}

fn parsed(b: &mut Build, names: &[String], steered: bool) -> Result<Test> {
    let p = b.p;
    let (symbols, values) = (p.strs("symbol_names"), p.strs("symbol_values"));
    if symbols.len() != values.len() {
        return Err(p.obj_err(
            "The parameters 'symbol_names' and 'symbol_values' must have the same size.",
        ));
    }
    let mut of = Vec::new();
    let mut criteria = Vec::new();
    for (symbol, v) in symbols.iter().zip(&values) {
        of.push(if b.env.postprocessors.contains(v) {
            Symbol::Postprocessor(b.pp_named("symbol_values", v)?)
        } else if let Some(f) = b.env.functions.get(v) {
            if steered {
                return Err(Error::not_ported(
                    "a function in a ParsedConvergence of a problem with controls is not ported yet",
                )
                .at(p.loc_of("symbol_values")));
            }
            Symbol::Function(f.clone())
        } else if let Some(k) = names.iter().position(|n| n == v) {
            criteria.push(symbol.as_str());
            Symbol::Criterion(k)
        } else {
            Symbol::Constant(v.parse().map_err(|_| {
                p.obj_err(format_args!("The 'symbol_values' entry '{v}' is not a constant value or the name of a Convergence, Postprocessor, or Function."))
            })?)
        });
    }
    let formula = |param: &str, text: &str| -> Result<Box<dyn Fn(&[f64]) -> f64>> {
        let names: Vec<&str> = symbols.iter().map(String::as_str).collect();
        let e = (Expr::parse(text, &names))
            .map_err(|e| p.err(param, format_args!("Invalid function: {text}\n{e}")))?;
        Ok(Box::new(move |x: &[f64]| e.eval(x)))
    };
    let diverged = match p.is_set("divergence_expression") {
        true => p.str("divergence_expression")?,
        false => criteria.join("|"),
    };
    Ok(Test::Parsed {
        converged: formula("convergence_expression", &p.str("convergence_expression")?)?,
        diverged: match diverged.trim() {
            "" => None,
            text => Some(formula("divergence_expression", text)?),
        },
        symbols: of,
    })
}

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! `[Executioner]`, `[Preconditioning]`, `[Problem]` and `[Outputs]`.

use crate::{Options, Reader, exec_flags, exec_flags_of};
use mrs_core::{Error, Result};
use mrs_exec::{
    Coupling, Exec, Executioner, Format, JacobianTest, Keep, Linear, Origin, Output, PetscOptions,
    Rule, Sample, Scheme, SolverOptions, Steady, Stepper, TimeStyle, TimeUnit, Transient, latest,
    resolve,
};
use mrs_hit::Node;
use mrs_mesh::Mesh;
use mrs_objects::{EXEC, Env};
use mrs_params::{InputParameters, Ty, unknown_object};
use std::path::Path;

pub(crate) const CLASSES: [&str; 32] = [
    "Steady",
    "Transient",
    "ImplicitEuler",
    "BDF2",
    "CrankNicolson",
    "ExplicitEuler",
    "ExplicitMidpoint",
    "Heun",
    "Ralston",
    "ExplicitTVDRK2",
    "ImplicitMidpoint",
    "LStableDirk2",
    "LStableDirk3",
    "LStableDirk4",
    "AStableDirk4",
    "ActuallyExplicitEuler",
    "ExplicitSSPRungeKutta",
    "SMP",
    "FDP",
    "FEProblem",
    "TagTestProblem",
    "FailingProblem",
    "ReferenceResidualProblem",
    "ControlOutput",
    "DOFMap",
    crate::properties::OUTPUT,
    "Checkpoint",
    "JSON",
    "Exodus",
    "CSV",
    "Console",
    "MooseVariable",
];

pub(crate) struct Run {
    pub executioner: Executioner,
    pub solver: SolverOptions,
    pub scaling: Option<Scales>,
    /// Quadrature order for volumes and for sides, when given, and whether weights may be negative.
    pub quadrature: Quadrature,
    /// Check that blocks and variables have kernels, on these blocks.
    pub kernel_check: bool,
    pub kernel_coverage: Cover,
    /// Blocks that need a material if any has one.
    pub material_coverage: Cover,
    /// Check that interface kernels act on their whole boundary.
    pub interfaces: bool,
    /// Check that boundary objects find their variables there: at nodes, on element sides.
    pub boundary_variables: [bool; 2],
    /// Check that side user objects do not read properties of interface materials.
    pub side_properties: bool,
    /// Runs auxiliary kernels and user objects twice to compare their results.
    pub check_aux_state: bool,
    pub verbose_apps: bool,
    pub criteria: crate::convergence::Criteria,
    pub verbose: bool,
}

const SOLVE: &str = "PJFNK JFNK NEWTON FD LINEAR";

fn petsc(p: InputParameters) -> InputParameters {
    p.opt(
        "solve_type",
        Ty::Enum(SOLVE),
        "PJFNK, JFNK, NEWTON, FD or LINEAR",
    )
    .opt("petsc_options", Ty::Strs, "Singleton PETSc options")
    .opt(
        "petsc_options_iname",
        Ty::Strs,
        "Names of PETSc name/value pairs",
    )
    .opt(
        "petsc_options_value",
        Ty::Strs,
        "Values of PETSc name/value pairs",
    )
    .opt(
        "line_search",
        Ty::Str,
        "Specifies the PETSc line search type",
    )
    .def(
        "mffd_type",
        Ty::Enum("wp ds"),
        "wp",
        "Specifies the finite differencing type for Jacobian-free solve types. Note that the default is wp (for Walker and Pernice).",
    )
}

fn solve_params() -> InputParameters {
    petsc(InputParameters::new())
        .plus(crate::convergence::nonlinear())
        .opt("nonlinear_convergence", Ty::Strs, "Name of the Convergence object(s) to use to assess convergence of the nonlinear system(s) solve. If not provided, the default Convergence associated with the Problem will be constructed internally.")
        .plus(crate::convergence::fixed_solve())
        .def("use_pre_SMO_residual", Ty::Bool, false, "Compute the pre-SMO residual norm and use it in the relative convergence check.")
        .opt("automatic_scaling", Ty::Bool, "Whether to use automatic scaling for the variables.")
        .def("compute_scaling_once", Ty::Bools, 1, "Whether the scaling factors should only be computed once at the beginning of the simulation through an extra Jacobian evaluation. If this is set to false, then the scaling factors will be computed during an extra Jacobian evaluation at the beginning of every time step.")
        .def("off_diagonals_in_auto_scaling", Ty::Bools, 0, "Whether to consider off-diagonals when determining automatic scaling factors.")
        .def("resid_vs_jac_scaling_param", Ty::Reals, 0, "A parameter that indicates the weighting of the residual vs the Jacobian in determining variable scaling parameters. A value of 1 indicates pure residual-based scaling. A value of 0 indicates pure Jacobian-based scaling")
        .opt("scaling_group_variables", Ty::Strs, "Name of variables that are grouped together for determining scale factors.")
        .opt("ignore_variables_for_autoscaling", Ty::Strs, "List of variables that do not participate in autoscaling.")
        .def("verbose", Ty::Bool, false, "Set to true to print additional information")
        .def("l_tol", Ty::Real, 1e-5, "Linear Relative Tolerance")
        .def("l_max_its", Ty::Uint, 10000, "Max Linear Iterations")
        .def("l_abs_tol", Ty::Real, 1e-50, "Linear Absolute Tolerance")
        .ignored(&[
            "compute_initial_residual_before_preset_bcs",
            "residual_and_jacobian_together",
            "snesmf_reuse_base",
            "contact_line_search_ltol",
            "contact_line_search_allowed_lambda_cuts",
            "outputs",
            "control_tags",
        ])
        .unported(&[
            "picard_max_its",
            "num_grids",
            "splitting",
            "restart_file_base",
            "skip_exception_check",
            "auto_preconditioning",
            "reuse_preconditioner",
        ])
}

fn smp() -> InputParameters {
    // the solver in this program takes the complete matrix; these are for PETSc
    petsc(InputParameters::new())
        .def("full", Ty::Bool, false, "Set to true if you want the full set of couplings between variables simply for convenience so you don't have to set every off_diag_row and off_diag_column combination.")
        .opt("off_diag_row", Ty::Strs, "The variable names for the off-diagonal rows you want to add into the matrix; they will be associated with an off-diagonal column from the same position in off_diag_column.")
        .opt("off_diag_column", Ty::Strs, "The variable names for the off-diagonal columns you want to add into the matrix; they will be associated with an off-diagonal row from the same position in off_diag_row.")
        .opt("coupled_groups", Ty::Strs, "List multiple space separated groups of comma separated variables. Off-diagonal jacobians will be generated for all pairs within a group.")
        .def("ksp_norm", Ty::Enum("none preconditioned unpreconditioned natural default"), "unpreconditioned", "Sets the norm that is used for convergence testing")
        .def("pc_side", Ty::Enum("left right symmetric default"), "default", "Preconditioning side")
        .def("trust_my_coupling", Ty::Bool, false, "Whether to trust my coupling even if the framework wants to be paranoid and create a full coupling matrix, which can happen when using global AD indexing for example.")
}

/// Parameters of automatic scaling (`FEProblemSolve`).
pub(crate) struct Scales {
    once: bool,
    rows: bool,
    residual: f64,
    groups: Vec<Vec<String>>,
    ignored: Vec<String>,
    verbose: bool,
    /// There is no matrix to compute the factors from.
    pub without_matrix: bool,
    by: InputParameters,
}
impl Scales {
    fn read(p: &InputParameters) -> Result<Option<Self>> {
        if !p.is_set("automatic_scaling") || !p.bool("automatic_scaling")? {
            return Ok(None);
        }
        let one = |name: &str| {
            let of = p.strs(name);
            match &of[..] {
                [v] => Ok(mrs_hit::to_bool(v).unwrap_or(v == "1")),
                _ => Err(p.err(name, "one value is needed, for the only nonlinear system")),
            }
        };
        let residual = match p.reals("resid_vs_jac_scaling_param")?[..] {
            [v] if (0.0..=1.0).contains(&v) => v,
            _ => {
                let text = "Range check failed; expression = '0<=resid_vs_jac_scaling_param<=1'";
                return Err(p.err("resid_vs_jac_scaling_param", text));
            }
        };
        let words = |t: &str| t.split_whitespace().map(str::to_string).collect::<Vec<_>>();
        let groups: Vec<Vec<String>> = match p.is_set("scaling_group_variables") {
            true => (p.str("scaling_group_variables")?.split(';'))
                .map(words)
                .collect(),
            false => Vec::new(),
        };
        let ignored = p.strs("ignore_variables_for_autoscaling");
        if groups.iter().flatten().any(|v| ignored.contains(v)) {
            return Err(p.err(
                "ignore_variables_for_autoscaling",
                "Variables cannot be in a scaling grouping and also be ignored",
            ));
        }
        Ok(Some(Self {
            once: one("compute_scaling_once")?,
            rows: one("off_diagonals_in_auto_scaling")?,
            residual,
            groups,
            ignored,
            verbose: p.bool("verbose")?,
            without_matrix: p.is_set("solve_type") && p.option("solve_type")? == "JFNK",
            by: p.clone(),
        }))
    }

    /// The same with positions; `fields` names the variables with components, or all scalars.
    pub fn resolve(
        &self,
        vars: &[mrs_dof::VarSpec],
        fields: &[(String, mrs_objects::Field, std::ops::Range<usize>)],
    ) -> Result<mrs_exec::Scaling> {
        // the variables in the order of the input, as (name, components)
        let mut shown = Vec::new();
        let mut at = 0;
        while at < vars.len() {
            let whole = fields.iter().find(|f| f.2.start == at && !f.2.is_empty());
            let (name, of) = match whole {
                Some((n, _, of)) => (n.clone(), of.clone()),
                None => (vars[at].name.clone(), at..at + 1),
            };
            at = of.end;
            shown.push((name, of));
        }
        // the components of a vector are one variable of libMesh, those of an array are not
        let unit = |v: usize| {
            let whole =
                (fields.iter()).find(|f| f.1 == mrs_objects::Field::Vector && f.2.contains(&v));
            whole.map_or(v..v + 1, |f| f.2.clone())
        };
        let mut groups: Vec<Vec<usize>> = Vec::new();
        for names in &self.groups {
            let mut group = Vec::new();
            for n in names {
                let Some((_, of)) = shown.iter().find(|s| s.0 == *n) else {
                    return Err(self.by.obj_err(format_args!("'{n}', provided to the 'scaling_group_variables' parameter, does not exist in the nonlinear system.")));
                };
                if group.contains(&of.start) || groups.iter().flatten().any(|v| *v == of.start) {
                    return Err(self.by.obj_err(format_args!(
                        "Variable {n} is contained in multiple scaling grouplings"
                    )));
                }
                group.extend(unit(of.start));
            }
            groups.push(group);
        }
        for v in 0..vars.len() {
            let ignored = (shown.iter()).any(|(n, of)| of.contains(&v) && self.ignored.contains(n));
            if !ignored && !groups.iter().flatten().any(|g| *g == v) {
                groups.push(unit(v).collect());
            }
        }
        shown.sort_by_key(|s| vars[s.1.start].fe.is_scalar());
        if !self.verbose {
            shown.clear();
        }
        Ok(mrs_exec::Scaling {
            groups,
            residual: self.residual,
            rows: self.rows,
            once: self.once,
            shown,
            done: false,
        })
    }
}

/// Class of a [Problem] block and its parameters.
pub(crate) fn problem_type(b: &Node) -> Result<(String, InputParameters)> {
    let class = b.str("type").unwrap_or_else(|| "FEProblem".into());
    let p = (class.ends_with("Problem").then(|| schema(&class)).flatten())
        .ok_or_else(|| unknown_object(&class, "Problem", &b.loc))?;
    Ok((class, p))
}

/// Blocks on which a check applies (`CoverageCheckMode`).
#[derive(Default)]
pub(crate) enum Cover {
    #[default]
    All,
    None,
    Except(InputParameters, &'static str),
    Only(InputParameters, &'static str),
}
impl Cover {
    fn read(p: &InputParameters, what: &str) -> Result<Self> {
        let (check, list) = match what {
            "kernel" => ("kernel_coverage_check", "kernel_coverage_block_list"),
            _ => ("material_coverage_check", "material_coverage_block_list"),
        };
        if p.is_set("block") && !p.strs("block").iter().any(|n| n == mrs_mesh::ANY) {
            return Ok(Self::Only(p.clone(), "block"));
        }
        let mode = p.option(check)?;
        let names = p.strs(list);
        let none = ["FALSE", "OFF"].contains(&&*mode);
        if !none && names.len() > 1 && names.iter().any(|n| n == mrs_mesh::ANY) {
            return Err(p.err(check, format_args!("The list of blocks used for {check} cannot contain 'ANY_BLOCK_ID' along with other blocks. ")));
        }
        Ok(match &*mode {
            _ if none => Self::None,
            "SKIP_LIST" => Self::Except(p.clone(), list),
            "ONLY_LIST" => Self::Only(p.clone(), list),
            _ => Self::All,
        })
    }
    pub fn blocks(&self, mesh: &mrs_mesh::Mesh) -> Result<Vec<i32>> {
        let mut all = mesh.blocks();
        let (p, list, only) = match self {
            Self::All => return Ok(all),
            Self::None => return Ok(Vec::new()),
            Self::Except(p, l) => (p, l, false),
            Self::Only(p, l) => (p, l, true),
        };
        let mut ids = Vec::new();
        for n in p.strs(list) {
            let id = mesh.block_id(&n).filter(|b| all.contains(b));
            ids.push(id.ok_or_else(|| {
                p.err(list, format_args!("Subdomain \"{n}\" not found in mesh."))
            })?);
        }
        all.retain(|b| ids.contains(b) == only);
        Ok(all)
    }
}

fn problem() -> InputParameters {
    InputParameters::new()
        .def(
            "solve",
            Ty::Bool,
            true,
            "Whether or not to actually solve the Nonlinear system",
        )
        .def(
            "kernel_coverage_check",
            Ty::Enum("FALSE TRUE OFF ON SKIP_LIST ONLY_LIST"),
            "TRUE",
            "Controls, if and how a kernel subdomain coverage check is performed.",
        )
        .opt("block", Ty::Strs, "List of subdomains for kernel coverage and material coverage checks. Setting this parameter is equivalent to setting 'kernel_coverage_block_list' and 'material_coverage_block_list' as well as using 'ONLY_LIST' as the coverage check mode.")
        .opt("kernel_coverage_block_list", Ty::Strs, "List of subdomains for kernel coverage check.")
        .opt("material_coverage_block_list", Ty::Strs, "List of subdomains for material coverage check.")
        .def(
            "interface_kernel_integrity_check",
            Ty::Bool,
            true,
            "Whether to check that interface kernels act on their whole boundary",
        )
        .def(
            "boundary_restricted_node_integrity_check",
            Ty::Bool,
            true,
            "Whether to check that the variables of nodal objects exist on their boundaries",
        )
        .def(
            "boundary_restricted_elem_integrity_check",
            Ty::Bool,
            true,
            "Whether to check that the variables of elemental objects exist on their boundaries",
        )
        .def(
            "side_uo_interface_mat_prop_integrity_check",
            Ty::Bool,
            true,
            "Whether side user objects may not read properties of interface materials",
        )
        .def(
            "material_coverage_check",
            Ty::Enum("FALSE TRUE OFF ON SKIP_LIST ONLY_LIST"),
            "TRUE",
            "Whether every block must have a material when one has",
        )
        .def(
            "check_uo_aux_state",
            Ty::Bool,
            false,
            "True to turn on a check that no state presents during the evaluation of user objects and aux kernels",
        )
        .opt(
            "restart_file_base",
            Ty::Str,
            "File base name used for restart (e.g. <path>/<filebase> or <path>/LATEST to grab the latest file available)",
        )
        .def("force_restart", Ty::Bool, false, "EXPERIMENTAL: If true, a sub_app may use a restart file instead of using of using the master backup file")
        .def(
            "allow_initial_conditions_with_restart",
            Ty::Bool,
            false,
            "True to allow the user to specify initial conditions when restarting. Initial conditions can override any restarted field",
        )
        .def(
            "skip_nl_system_check",
            Ty::Bool,
            false,
            "Skip the check for a nonlinear system",
        )
        .opt("extra_tag_vectors", Ty::Strs, "Extra vectors to add to the system that can be filled by objects which compute residuals and Jacobians (Kernels, BCs, etc.) by setting tags on them.")
        .opt("extra_tag_matrices", Ty::Strs, "Extra matrices to add to the system that can be filled by objects which compute residuals and Jacobians (Kernels, BCs, etc.) by setting tags on them.")
        .opt("extra_tag_solutions", Ty::Strs, "Extra solution vectors to add to the system that can be used by objects for coupling variable values stored in them.")
        .def("verbose_multiapps", Ty::Bool, false, "Set to True to enable verbose screen printing related to MultiApps")
        .ignored(&[
            "error_on_jacobian_nonzero_reallocation",
            "use_hash_table_matrix_assembly",
            "previous_nl_solution_required",
            "ignore_zeros_in_jacobian",
            "material_dependency_check",
            "fv_bcs_integrity_check",
            "verbose_restore",
            "immediately_print_invalid_solution",
            "identify_variable_groups_in_nl",
            "restore_original_nonzero_pattern",
            "num_concurrent_multiapps",
            "parallel_barrier_messaging",
            "fv_face_integrity_check",
        ])
        .unported(&[
            "not_zeroed_tag_vectors",
            "coord_type",
            "rz_coord_axis",
            "verbose_setup",
            "nl_sys_names",
            "linear_sys_names",
            "null_space_dimension",
            "near_null_space_dimension",
            "transpose_null_space_dimension",
            "allow_invalid_solution",
            "show_invalid_solution_console",
            "regard_general_exceptions_as_errors",
        ])
}

fn steady_params() -> InputParameters {
    solve_params().def("time", Ty::Real, 0.0, "System time")
}

/// Parameters of the classes in [`CLASSES`].
pub(crate) fn schema(class: &str) -> Option<InputParameters> {
    Some(match class {
        "Steady" => steady_params(),
        "Transient" => transient_params(),
        c if crate::steppers::CLASSES.contains(&c) => return crate::steppers::schema(c),
        c if INTEGRATORS.contains(&c) => time_integrator(c),
        "SMP" => smp(),
        "FDP" => smp().ignored(&["finite_difference_type", "implicit_geometric_coupling"]),
        "FEProblem" => problem(),
        "TagTestProblem" => problem()
            .opt(
                "test_tag_vectors",
                Ty::Strs,
                "Vector tags we are going to test against",
            )
            .opt(
                "test_tag_matrices",
                Ty::Strs,
                "Matrix tags we are going to test against",
            ),
        "FailingProblem" => problem().req("fail_steps", Ty::Ints, "The timestep(s) to fail"),
        "ReferenceResidualProblem" => problem().plus(crate::convergence::reference()),
        "Exodus"
        | "CSV"
        | "Console"
        | "ControlOutput"
        | "DOFMap"
        | "JSON"
        | "Checkpoint"
        | crate::properties::OUTPUT => object_params(class),
        "MooseVariable" => crate::schema::variable(),
        _ => return None,
    })
}

const INTEGRATORS: [&str; 15] = [
    "ImplicitEuler",
    "BDF2",
    "CrankNicolson",
    "ExplicitEuler",
    "ExplicitMidpoint",
    "Heun",
    "Ralston",
    "ExplicitTVDRK2",
    "ImplicitMidpoint",
    "LStableDirk2",
    "LStableDirk3",
    "LStableDirk4",
    "AStableDirk4",
    "ActuallyExplicitEuler",
    "ExplicitSSPRungeKutta",
];

fn time_integrator(class: &str) -> InputParameters {
    let p = InputParameters::new().unported(&["variables"]);
    let mass = |p: InputParameters| {
        p.def("solve_type", Ty::Enum("consistent lumped lump_preconditioned"), "consistent", "The way to solve the system.  A 'consistent' solve uses the full mass matrix and actually needs to use a linear solver to solve the problem.  'lumped' uses a lumped mass matrix with a simple inversion - incredibly fast but may be less accurate.  'lump_preconditioned' uses the lumped mass matrix as a preconditioner for the 'consistent' solve")
    };
    match class {
        "AStableDirk4" => p.def(
            "safe_start",
            Ty::Bool,
            true,
            "If true, use LStableDirk4 to bootstrap this method.",
        ),
        "ActuallyExplicitEuler" => mass(p).only(&[("use_constant_mass", "false")]),
        "ExplicitSSPRungeKutta" => {
            mass(p).req("order", Ty::Enum("1 2 3"), "Order of time integration")
        }
        _ => p,
    }
}

fn scheme_named(class: &str) -> Scheme {
    mrs_exec::Tableau::named(class, true).map_or(Scheme::ImplicitEuler, Scheme::Stages)
}

fn transient_params() -> InputParameters {
    solve_params()
        .def(
            "start_time",
            Ty::Real,
            0.0,
            "The start time of the simulation",
        )
        .def("end_time", Ty::Real, 1e30, "The end time of the simulation")
        .def("dt", Ty::Real, 1.0, "The timestep size between solves")
        .def(
            "dtmin",
            Ty::Real,
            1e-12,
            "The minimum timestep size in an adaptive run",
        )
        .def(
            "dtmax",
            Ty::Real,
            1e30,
            "The maximum timestep size in an adaptive run",
        )
        .def(
            "num_steps",
            Ty::Uint,
            u32::MAX,
            "The number of timesteps in a transient run",
        )
        .def(
            "steady_state_detection",
            Ty::Bool,
            false,
            "Whether or not to check for steady state conditions",
        )
        .plus(crate::convergence::steady())
        .opt("steady_state_convergence", Ty::Str, "Name of the Convergence object to use to assess whether the solution has reached a steady state. If not provided, a default Convergence will be constructed internally from the executioner parameters.")
        .def(
            "steady_state_start_time",
            Ty::Real,
            0.0,
            "Minimum time before the check",
        )
        .def(
            "abort_on_solve_fail",
            Ty::Bool,
            false,
            "Abort if solve not converged rather than cut timestep",
        )
        .def(
            "error_on_dtmin",
            Ty::Bool,
            true,
            "Error when the time step falls below dtmin",
        )
        .def(
            "scheme",
            Ty::Enum(
                "implicit-euler explicit-euler crank-nicolson bdf2 explicit-midpoint dirk \
                      explicit-tvd-rk-2 newmark-beta",
            ),
            "implicit-euler",
            "Time integration scheme used.",
        )
        .def(
            "timestep_tolerance",
            Ty::Real,
            1e-12,
            "Tolerance for the final time and the sync times",
        )
        .def("use_multiapp_dt", Ty::Bool, false, "If true then the dt for the simulation will be chosen by the MultiApps.  If false (the default) then the minimum over the parent dt and the MultiApps is used")
        .unported(&[
            "n_startup_steps",
            "reset_dt",
            "time_periods",
            "time_period_starts",
            "time_period_ends",
        ])
}

/// The classes that run the problem (`ConsoleUtils::outputExecutionInformation`).
fn execution(class: &str, node: &Node, p: &InputParameters) -> Result<Vec<(&'static str, String)>> {
    let of = |block: &str| node.find(block).and_then(|n| n.str("type"));
    let mut out = vec![("Executioner", class.to_string())];
    if class != "Steady" {
        let stepper = match (of("TimeStepper"), node.find("TimeSteppers")) {
            (Some(t), _) => t,
            (None, Some(_)) => "CompositionDT".into(),
            (None, None) => "ConstantDT".into(),
        };
        let scheme = match p.option("scheme")?.as_str() {
            "BDF2" => "BDF2",
            "CRANK-NICOLSON" => "CrankNicolson",
            "EXPLICIT-EULER" => "ExplicitEuler",
            "DIRK" => "LStableDirk2",
            "EXPLICIT-MIDPOINT" => "ExplicitMidpoint",
            "EXPLICIT-TVD-RK-2" => "ExplicitTVDRK2",
            _ => "ImplicitEuler",
        };
        out.push(("TimeStepper", stepper));
        let integrator = of("TimeIntegrator").unwrap_or_else(|| scheme.into());
        out.push(("TimeIntegrator(s)", integrator));
    }
    let mode = match p.is_set("solve_type") {
        true => p.option("solve_type")?,
        false => "PJFNK".into(),
    };
    let mode = match mode.as_str() {
        "PJFNK" => "Preconditioned JFNK".into(),
        "LINEAR" => "Linear".into(),
        _ => mode,
    };
    out.push(("Solver Mode", mode));
    Ok(out)
}

pub(crate) fn read(r: &Reader, options: &Options, env: &mut Env) -> Result<Run> {
    let node = r.root.find("Executioner").ok_or_else(|| {
        Error::input("\"Executioner\" does not exist: the input has no [Executioner] block")
    })?;
    let class = node.str("type").ok_or_else(|| {
        Error::input("missing required parameter 'Executioner/type'").at(&node.loc)
    })?;
    let p = match class.as_str() {
        "Steady" => steady_params(),
        "Transient" => transient_params(),
        c => return Err(unknown_object(c, "Executioner", &node.loc)),
    };
    let p = r.block_of(&class, p, node, "Executioner")?;
    let criteria = crate::convergence::read(r, &p, env)?;
    let mut solver = SolverOptions {
        nl: criteria.tolerances.clone(),
        before: p.bool("use_pre_SMO_residual")?,
        l_tol: p.real("l_tol")?,
        l_max_its: p.uint("l_max_its")?,
        l_abs_tol: p.real("l_abs_tol")?,
        ..SolverOptions::default()
    };
    let scaling = Scales::read(&p)?;
    petsc_block(&p, &mut solver)?;
    let mut by_petsc = ByPetsc::default();
    by_petsc.block(&p)?;

    let mut quadrature = (None, None, true);
    let (mut stepper, mut scheme) = (None, None);
    for s in r.active(node)? {
        let path = format!("Executioner/{}", s.name());
        let class = s.str("type");
        match s.name() {
            "Quadrature" => quadrature = quadrature_block(r, s, &path)?,
            // read with [Adaptivity]
            "Adaptivity" => {}
            "TimeStepper" => stepper = Some(crate::steppers::one(r, s, &path, env)?),
            "TimeSteppers" => stepper = Some(crate::steppers::several(r, s, &path, env)?),
            "TimeIntegrator" => {
                if p.is_set("scheme") {
                    return Err(Error::input("You cannot specify time_scheme in the Executioner and independently add a TimeIntegrator.").at(&s.loc));
                }
                let t = class.unwrap_or_default();
                if !INTEGRATORS.contains(&t.as_str()) {
                    return Err(unknown_object(&t, "Executioner", &s.loc));
                }
                let q = r.block(time_integrator(&t), s, &path)?;
                scheme = Some(match t.as_str() {
                    "ImplicitEuler" | "ExplicitEuler" => Scheme::ImplicitEuler,
                    "BDF2" => Scheme::Bdf2,
                    "CrankNicolson" => Scheme::CrankNicolson,
                    "ActuallyExplicitEuler" | "ExplicitSSPRungeKutta" => {
                        if p.is_set("solve_type") && p.option("solve_type")? != "LINEAR" {
                            return Err(Error::input("The chosen time integrator requires 'solve_type = LINEAR' in the Executioner block.").at(&s.loc));
                        }
                        // PETSc reports options of the nonlinear solver, which does not run
                        let names = p.strs("petsc_options_iname");
                        let values = p.strs("petsc_options_value");
                        for (n, v) in names.iter().zip(&values) {
                            if n.to_lowercase().starts_with("-snes_") {
                                println!(
                                    "WARNING! There are options you set that were not used!\nOption left: name:{} value: {v}",
                                    n.to_uppercase()
                                );
                            }
                        }
                        Scheme::Explicit(mrs_exec::Explicit {
                            solve: match q.option("solve_type")?.as_str() {
                                "LUMPED" => mrs_exec::MassSolve::Lumped,
                                "LUMP_PRECONDITIONED" => mrs_exec::MassSolve::LumpPreconditioned,
                                _ => mrs_exec::MassSolve::Consistent,
                            },
                            order: match t.as_str() {
                                "ExplicitSSPRungeKutta" => Some(
                                    q.option("order")?
                                        .parse()
                                        .map_err(|_| q.err("order", "invalid order"))?,
                                ),
                                _ => None,
                            },
                        })
                    }
                    t => {
                        let safe = t != "AStableDirk4" || q.bool("safe_start")?;
                        Scheme::Stages(
                            mrs_exec::Tableau::named(t, safe)
                                .ok_or_else(|| unknown_object(t, "Executioner", &s.loc))?,
                        )
                    }
                });
            }
            n => {
                return Err(
                    Error::not_ported(format!("[Executioner/{n}] is not ported yet")).at(&s.loc),
                );
            }
        }
    }
    env.execution = execution(&class, node, &p)?;
    let executioner = if class == "Steady" {
        Executioner::Steady(Steady {
            time: p.real("time")?,
        })
    } else {
        let scheme = match (scheme, p.option("scheme")?.as_str()) {
            (Some(s), _) => s,
            (None, "IMPLICIT-EULER") => Scheme::ImplicitEuler,
            (None, "BDF2") => Scheme::Bdf2,
            (None, "CRANK-NICOLSON") => Scheme::CrankNicolson,
            // the kernels say that they are explicit
            (None, "EXPLICIT-EULER") => Scheme::ImplicitEuler,
            (None, "DIRK") => scheme_named("LStableDirk2"),
            (None, "EXPLICIT-MIDPOINT") => scheme_named("ExplicitMidpoint"),
            (None, "EXPLICIT-TVD-RK-2") => scheme_named("ExplicitTVDRK2"),
            (None, s) => {
                return Err(Error::not_ported(format!(
                    "time integration scheme '{}' is not ported yet",
                    s.to_lowercase()
                ))
                .at(p.loc_of("scheme")));
            }
        };
        let (start, end) = (p.real("start_time")?, p.real("end_time")?);
        // SetupTimeStepperAction: without a step size, the steps fill the interval
        let dt = if !p.is_set("dt") && p.is_set("num_steps") && p.is_set("end_time") {
            (end - start) / p.uint("num_steps")? as f64
        } else {
            p.real("dt")?
        };
        Executioner::Transient(Box::new(Transient {
            scheme,
            stepper: stepper.unwrap_or_else(|| Stepper::new(Rule::Constant { dt, growth: 2.0 })),
            start,
            start_given: p.is_set("start_time"),
            interrupted: options.half_transient,
            end,
            num_steps: match p.uint("num_steps")? {
                n if options.half_transient => (n / 2).max(1),
                n => n,
            },
            dtmin: p.real("dtmin")?,
            dtmax: p.real("dtmax")?,
            abort_on_solve_fail: p.bool("abort_on_solve_fail")?,
            error_on_dtmin: p.bool("error_on_dtmin")?,
            tolerance: p.real("timestep_tolerance")?,
            sync_times: all_sync_times(r)?,
            steady_state: match criteria.steady {
                Some(k) if p.bool("steady_state_detection")? => {
                    Some((k, p.real("steady_state_start_time")?))
                }
                _ => None,
            },
            steady_criterion: criteria.steady,
            by_apps: p.bool("use_multiapp_dt")?,
        }))
    };

    if let Some(block) = r.root.find("Preconditioning") {
        let active = r.active(block)?;
        if active.len() > 1 {
            return Err(Error::input("More than one active Preconditioner detected").at(&block.loc));
        }
        for s in active {
            let path = format!("Preconditioning/{}", s.name());
            match s.str("type").as_deref() {
                // the exact, complete Jacobian is always assembled
                Some("SMP") => {}
                Some("FDP") => println!(
                    "Note: the exact Jacobian replaces the finite differences of '{path}'."
                ),
                Some(c) => return Err(unknown_object(c, "Preconditioning", &s.loc)),
                None => {
                    return Err(
                        Error::input(format!("missing required parameter '{path}/type'"))
                            .at(&s.loc),
                    );
                }
            }
            let p = schema(&s.str("type").unwrap_or_default()).unwrap_or_else(smp);
            let p = r.block(p, s, &path)?;
            petsc_block(&p, &mut solver)?;
            by_petsc.block(&p)?;
            by_petsc.preconditioner(&p)?;
        }
    }
    let mut kernel_check = true;
    let mut kernel_coverage = Cover::default();
    let mut material_coverage = Cover::default();
    let mut interfaces = true;
    let mut boundary_variables = [true; 2];
    let mut side_properties = true;
    let mut check_aux_state = false;
    let mut verbose_apps = false;
    // global parameters reach the problem also without its block
    let implied = mrs_hit::parse("GlobalParams", "[Problem]\n[]")?;
    let given = (r.root.find("Problem"))
        .or_else(|| (r.root.find("GlobalParams")).and_then(|_| implied.find("Problem")));
    if let Some(b) = given {
        let (class, p) = problem_type(b)?;
        let p = r.block_of(&class, p, b, "Problem")?;
        if class == "TagTestProblem" {
            (solver.no_residual, solver.matrix) = tested(&p, &r.tags)?;
        }
        if class == "FailingProblem" {
            solver.fail_steps = (p.ints("fail_steps")?.iter())
                .map(|&s| s as usize)
                .collect();
            solver.fail_steps.sort_by(|a, b| b.cmp(a));
        }
        solver.solve = p.bool("solve")?;
        check_aux_state = p.bool("check_uo_aux_state")?;
        verbose_apps = p.bool("verbose_multiapps")?;
        interfaces = p.bool("interface_kernel_integrity_check")?;
        boundary_variables = [
            p.bool("boundary_restricted_node_integrity_check")?,
            p.bool("boundary_restricted_elem_integrity_check")?,
        ];
        side_properties = p.bool("side_uo_interface_mat_prop_integrity_check")?;
        kernel_check = !p.bool("skip_nl_system_check")?;
        kernel_coverage = Cover::read(&p, "kernel")?;
        material_coverage = Cover::read(&p, "material")?;
    }
    if options.petsc.iter().any(|(n, _)| n == "-mat_type") {
        return Err(Error::input(
            "Setting option '-mat_type' is not supported without a solver-system prefix. Use an option such as '-nl0_mat_type' for assembled libMesh matrices.",
        ));
    }
    apply_petsc(&options.petsc, &mut solver)?;
    overruled(&mut solver, env, criteria.by_tolerances);
    if options.by_petsc {
        // objects with automatic differentiation contribute to all columns
        if let Some(l @ ("contact" | "project")) = by_petsc.line_search.as_deref() {
            return Err(Error::not_ported(format!(
                "line search '{l}' is not ported yet for the solver of PETSc"
            )));
        }
        if !by_petsc.trusted && r.root.sections().any(uses_ad) {
            by_petsc.full = Some(true);
        }
        solver.petsc = Some(by_petsc.finish(&options.petsc, env.dim));
    }
    Ok(Run {
        executioner,
        solver,
        scaling,
        quadrature,
        kernel_check,
        kernel_coverage,
        material_coverage,
        interfaces,
        boundary_variables,
        side_properties,
        check_aux_state,
        verbose_apps,
        criteria,
        verbose: p.bool("verbose")?,
    })
}

/// What a `TagTestProblem` solves with: whether the residual stays zero, and the matrix that
/// takes the place of the Jacobian.
fn tested(p: &InputParameters, tags: &mrs_objects::TagNames) -> Result<(bool, u8)> {
    use mrs_objects::Tagged;
    let missing = |t: &str| Error::input(format!("Tag {t} does not exist"));
    let vectors = p.strs("test_tag_vectors");
    for t in &vectors {
        tags.vector(t).ok_or_else(|| missing(t))?;
    }
    let has = |t: &str| vectors.iter().any(|v| v.eq_ignore_ascii_case(t));
    if has("residual") && !(has("nontime") && (has("time") || !tags.transient)) {
        return Err(
            Error::not_ported("a residual without some of its parts is not ported yet")
                .at(p.loc_of("test_tag_vectors")),
        );
    }
    let mut first = None;
    for t in p.strs("test_tag_matrices") {
        let Some(Tagged::Matrix(k)) = tags.matrix(&t) else {
            return Err(missing(&t));
        };
        first = Some(first.map_or(k, |f: u8| f.min(k)));
    }
    let first = first.ok_or_else(|| {
        Error::not_ported("a solve without a matrix is not ported yet").at(&p.loc)
    })?;
    Ok((!has("residual"), first))
}

/// Whether a block contains an object with automatic differentiation.
fn uses_ad(b: &Node) -> bool {
    b.str("type").is_some_and(|t| t.starts_with("AD")) || b.sections().any(uses_ad)
}

/// Collects what the solver of PETSc needs, as `PetscSupport.C` does.
#[derive(Default)]
struct ByPetsc {
    solve_type: Option<String>,
    line_search: Option<String>,
    differences: Option<String>,
    options: Vec<(String, Option<String>)>,
    /// Coupling set by the user.
    full: Option<bool>,
    pairs: Vec<(String, String)>,
    trusted: bool,
    side: Option<i32>,
    norm: Option<i32>,
}

impl ByPetsc {
    fn block(&mut self, p: &InputParameters) -> Result<()> {
        for (to, name) in [
            (&mut self.solve_type, "solve_type"),
            (&mut self.line_search, "line_search"),
            (&mut self.differences, "mffd_type"),
        ] {
            if p.is_set(name) {
                *to = Some(p.option(name)?.to_lowercase());
            }
        }
        let flags = p.strs("petsc_options");
        self.options.extend(flags.into_iter().map(|n| (n, None)));
        let names = p.strs("petsc_options_iname");
        for (n, v) in names.into_iter().zip(p.strs("petsc_options_value")) {
            let n = match n.as_str() {
                "-pc_factor_mat_solver_package" => "-pc_factor_mat_solver_type".into(),
                _ => n,
            };
            self.options.push((n, Some(v)));
        }
        Ok(())
    }

    fn preconditioner(&mut self, p: &InputParameters) -> Result<()> {
        self.trusted = p.bool("trust_my_coupling")?;
        if p.is_set("full") {
            self.full = Some(p.bool("full")?);
        }
        let (rows, columns) = (p.strs("off_diag_row"), p.strs("off_diag_column"));
        if rows.len() != columns.len() {
            return Err(p.err(
                "off_diag_row",
                "off_diag_row and off_diag_column must have the same length",
            ));
        }
        self.pairs.extend(rows.into_iter().zip(columns));
        for group in p.strs("coupled_groups") {
            let names: Vec<&str> = group.split(',').collect();
            for a in &names {
                let others = names.iter().filter(|b| *b != a);
                self.pairs
                    .extend(others.map(|b| (a.to_string(), b.to_string())));
            }
        }
        if !self.pairs.is_empty() {
            self.full.get_or_insert(false);
        }
        self.side = match p.option("pc_side")?.as_str() {
            "LEFT" => Some(0),
            "RIGHT" => Some(1),
            "SYMMETRIC" => Some(2),
            _ => None,
        };
        self.norm = Some(match p.option("ksp_norm")?.as_str() {
            "NONE" => 0,
            "PRECONDITIONED" => 1,
            "UNPRECONDITIONED" => 2,
            "NATURAL" => 3,
            _ => -1,
        });
        Ok(())
    }

    fn finish(self, command: &[(String, Option<String>)], dim: usize) -> PetscOptions {
        let mut all: Vec<(String, Option<String>)> = Vec::new();
        let mut add = |n: &str, v: Option<&str>| all.push((n.into(), v.map(Into::into)));
        let differences = self.differences.as_deref().or(Some("wp"));
        let solve_type = self.solve_type.as_deref().unwrap_or("pjfnk");
        match solve_type {
            "pjfnk" => {
                add("-snes_mf_operator", None);
                add("-mat_mffd_type", differences);
            }
            "jfnk" => {
                add("-snes_mf", None);
                add("-mat_mffd_type", differences);
            }
            "fd" => add("-snes_fd", None),
            "linear" => {
                add("-snes_type", Some("ksponly"));
                add("-snes_monitor_cancel", None);
            }
            _ => {}
        }
        match self.line_search.as_deref() {
            Some("none") => add("-snes_linesearch_type", Some("basic")),
            None | Some("default") => {}
            t => add("-snes_linesearch_type", t),
        }
        add("-snes_converged_reason", Some("::failed"));
        add("-ksp_converged_reason", Some("::failed"));
        let given = |n: &str| self.options.iter().any(|o| o.0 == n);
        let is =
            |n: &str, v: &str| (self.options.iter()).any(|o| o.0 == n && o.1.as_deref() == Some(v));
        for (when, name, value) in [
            (
                dim == 3 && is("-pc_hypre_type", "boomeramg"),
                "-pc_hypre_boomeramg_strong_threshold",
                "0.7",
            ),
            (
                dim == 3 && is("-pc_type", "hmg"),
                "-hmg_inner_pc_hypre_boomeramg_strong_threshold",
                "0.7",
            ),
            (is("-pc_type", "hmg"), "-mat_product_algorithm", "allatonce"),
            (
                is("-pc_factor_mat_solver_type", "superlu_dist"),
                "-mat_superlu_dist_fact",
                "SamePattern",
            ),
            (
                is("-pc_factor_mat_solver_type", "superlu_dist"),
                "-mat_superlu_dist_replacetinypivot",
                "1",
            ),
        ] {
            if when && !given(name) {
                add(name, Some(value));
            }
        }
        let exact = ["newton", "linear"].contains(&solve_type);
        let coupling = if self.full.unwrap_or(exact) {
            Coupling::Full
        } else {
            Coupling::Pairs(self.pairs)
        };
        all.extend(self.options);
        all.extend_from_slice(command);
        PetscOptions {
            options: all,
            coupling,
            side: self.side,
            norm: self.norm.unwrap_or(2),
        }
    }
}

fn petsc_block(p: &InputParameters, s: &mut SolverOptions) -> Result<()> {
    if p.is_set("solve_type") {
        s.lump = ["NEWTON", "LINEAR"].contains(&p.option("solve_type")?.as_str());
        s.linear_problem = p.option("solve_type")? == "LINEAR";
    }
    if p.is_set("line_search") && ["NONE", "BASIC"].contains(&p.option("line_search")?.as_str()) {
        s.line_search = false;
    }
    let (n, v) = (p.strs("petsc_options_iname"), p.strs("petsc_options_value"));
    if n.len() != v.len() {
        return Err(p.err(
            "petsc_options_iname",
            "Petsc options names and options are not the same length",
        ));
    }
    let mut all: Vec<_> = p
        .strs("petsc_options")
        .into_iter()
        .map(|n| (n, None))
        .collect();
    all.extend(n.into_iter().zip(v.into_iter().map(Some)));
    apply_petsc(&all, s)
}

/// Options of PETSc with the parameters of the default criterion that replace them.
const SNES: [(&str, &str); 5] = [
    ("-snes_atol", "nl_abs_tol"),
    ("-snes_rtol", "nl_rel_tol"),
    ("-snes_stol", "nl_rel_step_tol"),
    ("-snes_max_it", "nl_max_its"),
    ("-snes_max_funcs", "nl_max_funcs"),
];

/// `DefaultNonlinearConvergence::checkPetscToleranceOverrides`
fn overruled(s: &mut SolverOptions, env: &mut Env, by_tolerances: bool) {
    let mut text = String::new();
    for (option, param) in SNES {
        let Some(&(_, v)) = s.snes.iter().find(|o| o.0 == option) else {
            continue;
        };
        let used = match param {
            "nl_abs_tol" => s.nl.abs_tol,
            "nl_rel_tol" => s.nl.rel_tol,
            "nl_rel_step_tol" => s.nl.rel_step_tol,
            "nl_max_its" => s.nl.max_its as f64,
            _ => s.nl.max_funcs as f64,
        };
        if v != used {
            let [v, used] = [v, used].map(|v| mrs_io::csv::number(v, 6));
            text.push_str(&format!("  {option} = {v} ({param} = {used})\n"));
        }
        if param == "nl_max_its" {
            // PETSc stops by itself
            s.nl.max_its = v as usize;
        }
    }
    if by_tolerances && !text.is_empty() && s.solve && !s.linear_problem {
        env.warnings.push(format!("The following PETSc SNES option(s) were set to a value different from what this Convergence object enforces. Because this object performs its own convergence check using its own cached tolerances, these PETSc-level settings have no effect:\n{text}"));
    }
}

/// Options with an effect on results are applied. The others select or tune PETSc solvers;
/// moose-rs solves the same linear systems to a tighter tolerance, so they have no effect.
fn apply_petsc(options: &[(String, Option<String>)], s: &mut SolverOptions) -> Result<()> {
    let mut ksp_only = false;
    for (n, v) in options {
        let v = v.as_deref().unwrap_or("");
        let num = v.parse::<f64>().ok();
        match (n.as_str(), v) {
            ("-snes_linesearch_type", "basic" | "none") => s.line_search = false,
            ("-pc_type", "lu" | "svd" | "cholesky") => s.linear = Linear::Direct,
            ("-snes_test_jacobian", _) if s.jacobian_test == JacobianTest::Off => {
                s.jacobian_test = JacobianTest::Solve;
            }
            ("-pc_svd_monitor", _) => {
                return Err(Error::not_ported(
                    "the report of singular values (-pc_svd_monitor) is not ported yet",
                ));
            }
            ("-ksp_converged_reason", _) => s.linear_reason = true,
            ("-snes_converged_reason", _) => s.nonlinear_reason = true,
            ("-snes_force_iteration", _) => s.nl.forced_its = s.nl.forced_its.max(1),
            ("-snes_type", "test") => s.jacobian_test = JacobianTest::Only,
            ("-snes_type", "ksponly") => ksp_only = true,
            (n, _) if num.is_some() && SNES.iter().any(|s| s.0 == n) => {
                s.snes.retain(|o| o.0 != n);
                s.snes.push((n.to_string(), num.unwrap_or(0.0)));
            }
            _ => {}
        }
    }
    if ksp_only {
        if s.jacobian_test == JacobianTest::Off {
            s.linear_problem = true;
        } else {
            s.jacobian_test = JacobianTest::Only;
        }
    }
    Ok(())
}

type Quadrature = (Option<usize>, Option<usize>, bool);

fn quadrature_block(r: &Reader, s: &Node, path: &str) -> Result<Quadrature> {
    const ORDERS: &str = "AUTO CONSTANT FIRST SECOND THIRD FOURTH FIFTH SIXTH SEVENTH EIGHTH NINTH TENTH \
         ELEVENTH TWELFTH THIRTEENTH FOURTEENTH FIFTEENTH SIXTEENTH SEVENTEENTH EIGHTTEENTH NINTEENTH TWENTIETH";
    let p = InputParameters::new()
        .def(
            "type",
            Ty::Enum("AUTO CLOUGH CONICAL GAUSS GRID MONOMIAL SIMPSON TRAP GAUSS_LOBATTO"),
            "AUTO",
            "Type of the quadrature rule",
        )
        .def("order", Ty::Enum(ORDERS), "AUTO", "Order of the quadrature")
        .def(
            "element_order",
            Ty::Enum(ORDERS),
            "AUTO",
            "Order of the quadrature for elements",
        )
        .def(
            "side_order",
            Ty::Enum(ORDERS),
            "AUTO",
            "Order of the quadrature for sides",
        )
        .def(
            "allow_negative_qweights",
            Ty::Bool,
            true,
            "Whether or not allow negative quadrature weights",
        )
        .unported(&["custom_blocks", "custom_orders", "custom_types"]);
    let p = r.block(p, s, path)?;
    let t = p.option("type")?;
    if t != "AUTO" && t != "GAUSS" {
        return Err(
            Error::not_ported(format!("quadrature type '{t}' is not ported yet"))
                .at(p.loc_of("type")),
        );
    }
    let get = |n: &str| -> Result<Option<usize>> {
        let v = p.option(n)?;
        let k = ORDERS.split_whitespace().position(|o| o == v).unwrap_or(0);
        Ok(k.checked_sub(1))
    };
    let all = get("order")?;
    Ok((
        get("element_order")?.or(all),
        get("side_order")?.or(all),
        p.bool("allow_negative_qweights")?,
    ))
}

fn outputs_params() -> InputParameters {
    InputParameters::new()
        .def(
            "exodus",
            Ty::Bool,
            false,
            "Output the results using the default settings for Exodus output.",
        )
        .def(
            "csv",
            Ty::Bool,
            false,
            "Output the scalar variable and postprocessors to a *.csv file",
        )
        .def(
            "console",
            Ty::Bool,
            true,
            "Output the results using the default settings for Console output",
        )
        .def(
            "dofmap",
            Ty::Bool,
            false,
            "Create the dof map .json output file",
        )
        .def(
            "json",
            Ty::Bool,
            false,
            "Output Reporter values to a *.json file",
        )
        .def(
            "checkpoint",
            Ty::Bool,
            false,
            "Create checkpoint files using the default options.",
        )
        .opt(
            "file_base",
            Ty::Str,
            "Common file base name to be utilized with all output objects",
        )
        .def(
            "min_simulation_time_interval",
            Ty::Real,
            0.0,
            "The minimum simulation time between output steps",
        )
        .opt("execute_on", Ty::Multi(EXEC), "When output occurs")
        .def(
            "time_step_interval",
            Ty::Uint,
            1,
            "The interval (number of time steps) at which output occurs",
        )
        .opt("show", Ty::Strs, "Variables and postprocessors to output")
        .opt(
            "hide",
            Ty::Strs,
            "Variables and postprocessors NOT to output",
        )
        .opt(
            "sync_times",
            Ty::Reals,
            "Times at which the output and solution is forced to occur",
        )
        .def(
            "controls",
            Ty::Bool,
            false,
            "Enable the screen output of Control systems.",
        )
        // a table of run times, which has no counterpart here
        .ignored(&["perf_graph"])
        .only(&[("progress", "false")])
        .def("print_automatic_aux_variable_creation", Ty::Bool, true, "Flag to print list of aux variables created for automatic output by MaterialOutputAction.")
        .def("print_unsupported_prop_names", Ty::Bool, true, "Flag to print names of material properties that are not supported for automatic output by MaterialOutputAction.")
        .def(
            "print_linear_residuals",
            Ty::Bool,
            true,
            "Enable printing of linear residuals to the screen (Console)",
        )
        .def(
            "print_nonlinear_residuals",
            Ty::Bool,
            true,
            "Enable printing of nonlinear residuals to the screen (Console)",
        )
        .def("print_mesh_changed_info", Ty::Bool, false, "When true, each time the mesh is changed the mesh information is printed")
        .ignored(&[
            "color",
            "print_perf_log",
            "print_linear_converged_reason",
            "print_nonlinear_converged_reason",
            "perf_graph_live",
            "perf_graph_live_time_limit",
            "perf_graph_live_mem_limit",
            "solution_invalidity_history",
        ])
        .unported(&[
            "nemesis",
            "xml",
            "vtk",
            "xda",
            "xdr",
            "gmv",
            "tecplot",
            "gnuplot",
            "solution_history",
            "output_if_base_contains",
            "append_date",
            "append_date_format",
            "perf_graph_json",
            "perf_graph_json_file",
            "wall_time_interval",
        ])
}

fn object_params(class: &str) -> InputParameters {
    let p = InputParameters::new()
        .def(
            "enable",
            Ty::Bool,
            true,
            "Set the enabled status of the MooseObject.",
        )
        .opt(
            "file_base",
            Ty::Str,
            "The desired solution output name without an extension",
        )
        .opt("execute_on", Ty::Multi(EXEC), "When output occurs")
        .def(
            "time_step_interval",
            Ty::Uint,
            1,
            "The interval (number of time steps) at which output occurs",
        )
        .opt("show", Ty::Strs, "Variables and postprocessors to output")
        .opt(
            "hide",
            Ty::Strs,
            "Variables and postprocessors NOT to output",
        )
        .opt(
            "execute_scalars_on",
            Ty::Strs,
            "Control the output of scalar variables",
        )
        .opt(
            "execute_postprocessors_on",
            Ty::Strs,
            "Control of when postprocessors are output",
        )
        .opt(
            "start_time",
            Ty::Real,
            "Time at which this output object begins to operate",
        )
        .opt(
            "end_time",
            Ty::Real,
            "Time at which this output object stop operating",
        )
        .opt(
            "start_step",
            Ty::Uint,
            "Time step at which this output object begins to operate",
        )
        .opt(
            "end_step",
            Ty::Uint,
            "Time step at which this output object stop operating",
        )
        .def(
            "min_simulation_time_interval",
            Ty::Real,
            0.0,
            "The minimum simulation time between output steps",
        )
        .opt(
            "sync_times",
            Ty::Reals,
            "Times at which the output and solution is forced to occur",
        )
        .def(
            "sync_only",
            Ty::Bool,
            false,
            "Only export results at sync times",
        )
        .def(
            "append_object_name",
            Ty::Bool,
            true,
            "Append the object's name to a file name that comes from the common 'file_base'",
        )
        .def(
            "use_displaced",
            Ty::Bool,
            false,
            "Enable/disable the use of the displaced mesh for outputting",
        )
        .ignored(&[
            "execute_system_information_on",
            "control_tags",
            "execute_input_on",
        ])
        .unported(&[
            "additional_execute_on",
            "file_base_suffix",
            "append_date",
            "output_if_base_contains",
            "scalar_as_nodal",
            "output_linear",
            "output_nonlinear",
            "output_limiting_function",
            "sync_times_object",
            "execute_vector_postprocessors_on",
            "minimum_time_interval",
        ]);
    match class {
        "CSV" => p
            .def("append_restart", Ty::Bool, false, "Append existing file on restart")
            .def("precision", Ty::Uint, 14, "Set the output precision")
            .def("delimiter", Ty::Str, ",", "Assign the delimiter (default is ','")
            .def("scientific_notation", Ty::Bool, false, "Output floating point values in scientific notation.")
            .opt("execute_reporters_on", Ty::Strs, "Control of when Reporter values are output")
            .def("time_data", Ty::Bool, false, "When true and VecptorPostprocessor data exists, write a csv file containing the timestep and time information.")
            .def("time_column", Ty::Bool, true, "Whether or not the 'time' column should be written for Postprocessor CSV files")
            .def("create_latest_symlink", Ty::Bool, false, "Enable/disable the creation of a _LATEST symlink for vector postprocessor data.")
            .def("create_final_symlink", Ty::Bool, false, "Enable/disable the creation of a _FINAL symlink for vector postprocessor data with 'execute_on' includes 'FINAL'.")
            .plus(new_rows())
            .ignored(&["sort_columns", "align"]),
        "Exodus" => p
            .def("output_material_properties", Ty::Bool, false, "Flag indicating if material properties should be output")
            .opt("show_material_properties", Ty::Strs, "List of material properties that should be written to the output")
            .opt("output_extra_element_ids", Ty::Bool, "Flag indicating if extra element ids defined on the mesh should be outputted")
            .opt("extra_element_ids_to_output", Ty::Strs, "List of extra element ids defined on the mesh that should be written to the output.")
            .def("discontinuous", Ty::Bool, false, "Enables discontinuous output format for Exodus files.")
            .def("overwrite", Ty::Bool, false, "When true the latest timestep will overwrite the existing file, so only a single timestep exists.")
            .def("position", Ty::Point, "0 0 0", "Set a positional offset, this vector will get added to the nodal coordinates to move the domain.")
            .def("refinements", Ty::Uint, 0, "Number of uniform refinements for oversampling (refinement levels beyond any level of refinements already applied on the regular mesh)")
            .def("output_dimension", Ty::Enum("default 1 2 3 problem_dimension"), "default", "The dimension of the output file")
            .def("elemental_as_nodal", Ty::Bool, false, "Output elemental nonlinear variables as nodal")
            .opt("execute_nodal_on", Ty::Strs, "Control the output of nodal variables")
            .opt("execute_elemental_on", Ty::Strs, "Control the output of elemental variables")
            .opt("file", Ty::Str, "The name of the mesh file to read, for oversampling")
            .opt("sampling_blocks", Ty::Strs, "The list of blocks to restrict the mesh sampling to")
            .ignored(&[
            "write_hdf5",
            // names always have 32 characters at most
            "max_output_name_length",
            // there is one process
            "serialize_sampling",
        ])
        .opt("sequence", Ty::Bool, "Enable/disable sequential file output (enabled by default when 'use_displaced = true', otherwise defaults to false"),
        "JSON" => p
            .opt("reporters", Ty::Strs, "Specific reporter values to output; if not set, all will be output")
            .def("one_file_per_timestep", Ty::Bool, false, "Create a unique output file for each time step of the simulation.")
            .def("postprocessors_as_reporters", Ty::Bool, false, "Output Postprocessors values as Reporter values.")
            .def("vectorpostprocessors_as_reporters", Ty::Bool, false, "Output VectorsPostprocessors vectors as Reporter values.")
            // there is one process, which has all data
            .ignored(&["distributed"])
            .unported(&["execute_reporters_on"])
            .only(&[("use_legacy_reporter_output", "false")]),
        "Checkpoint" => p
            .set_default("execute_on", "TIMESTEP_END")
            .def("num_files", Ty::Uint, 2, "Number of the restart files to save")
            .def("suffix", Ty::Str, "cp", "This will be appended to the file_base to create the directory name for checkpoint files.")
            .def("wall_time_interval", Ty::Real, 3600.0, "The target wall time interval (in seconds) at which to output"),
        crate::properties::OUTPUT => p.set_default("execute_on", "INITIAL"),
        "DOFMap" => p
            .set_default("execute_on", "INITIAL")
            .def("output_screen", Ty::Bool, false, "Output to the screen")
            .def("output_file", Ty::Bool, true, "Output to the file")
            .def("system_name", Ty::Str, "nl0", "System to output")
            .def("nl_sys", Ty::Str, "nl0", "The nonlinear system that we should output information for.")
            .only(&[("system_name", "nl0"), ("nl_sys", "nl0")]),
        "ControlOutput" => p
            .set_default("execute_on", "INITIAL TIMESTEP_BEGIN")
            .def("clear_after_output", Ty::Bool, true, "Clear the active control display after each output.")
            .def("show_active_objects", Ty::Bool, true, "List active MooseObjects."),
        "Console" => p
            .def(
                "max_rows",
                Ty::Uint,
                15,
                "The maximum number of postprocessor/scalar values displayed on screen during a timestep (set to 0 for unlimited)",
            )
            .plus(new_rows())
            .def("append_restart", Ty::Bool, false, "Append existing file on restart")
            .def("scientific_time", Ty::Bool, false, "Control the printing of time and dt in scientific notation")
            .opt("time_precision", Ty::Uint, "The number of significant digits that are printed on time related outputs")
            .def("time_format", Ty::Enum("plain second minute hour day dtime"), "plain", "The format for the printed times ('dtime' means a format like 1d 01:01:0.1)")
            .def("fit_mode", Ty::Str, "ENVIRONMENT", "Specifies the wrapping mode for post-processor tables that are printed to the screen")
            .def("output_screen", Ty::Bool, true, "Output to the screen")
            .def("output_file", Ty::Bool, false, "Output to the file.")
            .def("print_mesh_changed_info", Ty::Bool, false, "When true, each time the mesh is changed the mesh information is printed")
            .def("all_variable_norms", Ty::Bool, false, "If true, all variable norms will be printed after each solve")
            .def("outlier_variable_norms", Ty::Bool, true, "If true, outlier variable norms will be printed after each solve")
            .def("outlier_multiplier", Ty::Reals, "0.8 2", "Multiplier utilized to determine if a residual norm is an outlier.")
            .ignored(&[
                "perf_log",
                "setup_log",
                "setup_log_early",
                "solve_log",
                "libmesh_log",
                "show_multiapp_name",
                "padding",
                "system_info",
                "verbose",
                "color",
            ]),
        _ => p,
    }
}

/// When a table gets a new row (`TableOutput`).
fn new_rows() -> InputParameters {
    InputParameters::new()
        .def("new_row_detection_columns", Ty::Enum("time all"), "time", "Columns to check for duplicate rows; duplicate rows are not output.")
        .def("new_row_tolerance", Ty::Real, 1e-12, "The independent variable tolerance for determining when a new row should be added to the table (Note: This value must be set independently for Postprocessor output to type=Console and type=CSV file separately.")
}

fn rows_of(p: &InputParameters) -> Result<(f64, bool)> {
    Ok((
        p.real("new_row_tolerance")?,
        p.option("new_row_detection_columns")? == "ALL",
    ))
}

fn outputs_block(r: &Reader) -> Result<Option<InputParameters>> {
    r.root
        .find("Outputs")
        .map(|b| r.block(outputs_params(), b, "Outputs"))
        .transpose()
}

/// Times that any output object asks the time stepper to hit.
fn all_sync_times(r: &Reader) -> Result<Vec<f64>> {
    let Some(block) = r.root.find("Outputs") else {
        return Ok(Vec::new());
    };
    let common = r.block(outputs_params(), block, "Outputs")?;
    let mut all = common.reals("sync_times")?;
    for s in r.active(block)? {
        if let Some(t) = s.str("type") {
            let path = format!("Outputs/{}", s.name());
            if ["Exodus", "CSV", "Console"].contains(&t.as_str()) {
                all.extend(r.block(object_params(&t), s, &path)?.reals("sync_times")?);
            }
        }
    }
    all.sort_by(f64::total_cmp);
    all.dedup();
    Ok(all)
}

/// `Checkpoint::validateExecuteOn`
fn checkpoint_flags(on: Exec) -> Result<()> {
    let allowed = [Exec::INITIAL, Exec::TIMESTEP_END, Exec::FINAL];
    let other = Exec(allowed.iter().fold(on.0, |rest, f| rest & !f.0));
    if other == Exec(0) {
        return Ok(());
    }
    Err(Error::input(format!(
        "The exec flag {} is not allowed. Allowed flags are INITIAL, TIMESTEP_END, and FINAL.",
        other.first_name()
    )))
}

/// The checkpoints that are written without an object in `[Outputs]`, once per hour or, with
/// `checkpoint = true`, at every step (`AutoCheckpointAction`).
fn automatic_checkpoint(
    r: &Reader,
    common: &InputParameters,
    options: &Options,
    new: &dyn Fn(&str) -> Result<Output>,
) -> Result<Option<Output>> {
    let mut own = 0;
    if let Some(b) = r.root.find("Outputs") {
        let active = r.active(b)?;
        let is = |s: &&&Node| s.str("type").as_deref() == Some("Checkpoint");
        own = active.iter().filter(is).count();
    }
    let asked = common.bool("checkpoint")?;
    if own > 1 {
        return Err(Error::input(
            "Multiple Checkpoint objects are not allowed and there is more than one Checkpoint defined in the 'Outputs' block.",
        ));
    }
    if own == 1 && asked {
        return Err(Error::input(
            "Shortcut checkpoint syntax cannot be used with another Checkpoint object in the 'Outputs' block",
        ));
    }
    if own == 1 || common.is_set("checkpoint") && !asked {
        return Ok(None);
    }
    let mut o = new("checkpoint")?;
    if !common.is_set("execute_on") {
        o.on = Exec::TIMESTEP_END;
    }
    checkpoint_flags(o.on).map_err(|e| e.at(common.loc_of("execute_on")))?;
    let timed = !asked || options.wall_interval.is_some();
    if timed && !common.is_set("time_step_interval") {
        o.interval = usize::MAX;
    }
    if options.half_transient {
        o.interval = 1;
    }
    o.keep = Some(Keep::new(
        2,
        "cp".into(),
        options.wall_interval.unwrap_or(3600.0),
    ));
    Ok(Some(o))
}

/// The checkpoint from which the run recovers or restarts.
pub(crate) fn origin(
    r: &Reader,
    file: &Path,
    options: &Options,
    outputs: &[Output],
) -> Result<Option<Origin>> {
    if let Some(base) = &options.recover {
        let base = match base {
            Some(b) => resolve(b, "recovery")?,
            None => {
                let own = outputs.iter().find_map(|o| Some((o, o.keep.as_ref()?)));
                let dir = match own {
                    Some((o, k)) => format!("{}_{}", o.base.display(), k.suffix),
                    None => match outputs_block(r)?
                        .and_then(|p| Some(p.get("file_base")?.to_string()))
                    {
                        Some(b) => format!("{}_cp", r.dir.join(b).display()),
                        None => format!("{}_out_cp", file.with_extension("").display()),
                    },
                };
                latest(Path::new(&dir)).ok_or_else(|| Error::input("No checkpoint file found!"))?
            }
        };
        println!("Using {} for recovery.\n", base.display());
        return Ok(Some(Origin {
            base,
            recover: true,
        }));
    }
    let base = r.root.str("Problem/restart_file_base").unwrap_or_default();
    if base.is_empty() {
        let force = r.root.str("Problem/force_restart");
        if force.is_some_and(|v| mrs_hit::to_bool(&v) == Some(true)) {
            return Err(Error::not_ported(
                "'Problem/force_restart' without 'restart_file_base' is not ported yet",
            ));
        }
        return Ok(None);
    }
    let base = resolve(&r.dir.join(base), "restart")?;
    println!("Using {} for restart.\n", base.display());
    Ok(Some(Origin {
        base,
        recover: false,
    }))
}

/// What the outputs say about the further numbers of the elements: whether to write them, and
/// which. Only outputs that say something appear.
pub(crate) fn element_ids(r: &Reader) -> Result<Vec<(bool, Option<Vec<String>>)>> {
    let mut out = Vec::new();
    let Some(block) = r.root.find("Outputs") else {
        return Ok(out);
    };
    for s in r.active(block)? {
        if s.str("type").as_deref() == Some("Exodus") {
            let path = format!("Outputs/{}", s.name());
            let p = r.block(object_params("Exodus"), s, &path)?;
            if p.is_set("output_extra_element_ids") {
                let names = "extra_element_ids_to_output";
                let names = p.is_set(names).then(|| p.strs(names));
                out.push((p.bool("output_extra_element_ids")?, names));
            }
        }
    }
    Ok(out)
}

/// Properties that the outputs ask of all materials, and what to print about their output.
pub(crate) fn material_output(r: &Reader) -> Result<(Option<Vec<String>>, [bool; 2])> {
    let Some(block) = r.root.find("Outputs") else {
        return Ok((None, [true; 2]));
    };
    let common = r.block(outputs_params(), block, "Outputs")?;
    let mut names = None;
    for s in r.active(block)? {
        if s.str("type").as_deref() == Some("Exodus") {
            let path = format!("Outputs/{}", s.name());
            let p = r.block(object_params("Exodus"), s, &path)?;
            if p.bool("output_material_properties")? {
                let v: &mut Vec<String> = names.get_or_insert_default();
                v.extend(p.strs("show_material_properties"));
            }
        }
    }
    let print = [
        common.bool("print_automatic_aux_variable_creation")?,
        common.bool("print_unsupported_prop_names")?,
    ];
    Ok((names, print))
}

/// `Debug/show_controllable`
fn shows_controllable(debug: &Node) -> bool {
    let on = |s: String| ["true", "on", "yes", "1"].contains(&&*s.to_ascii_lowercase());
    debug.str("show_controllable").is_some_and(on)
}

/// Some output lists what is controlled.
pub(crate) fn reports_controls(root: &Node, options: &Options) -> bool {
    let yes = |s: String| !["false", "off", "no", "0"].contains(&&*s.to_ascii_lowercase());
    let own = |s: &Node| s.str("type").as_deref() == Some("ControlOutput");
    options.show_controls
        || root.find("Debug").is_some_and(shows_controllable)
        || root
            .find("Outputs")
            .is_some_and(|b| b.str("controls").is_some_and(yes) || b.sections().any(own))
}

/// The mesh that an Exodus output takes its values on, if it is another than that of the problem.
fn sample(r: &Reader, p: &InputParameters, of: &Mesh) -> Result<Option<Sample>> {
    let (levels, blocks) = (p.uint("refinements")?, p.strs("sampling_blocks"));
    let foreign = p.is_set("file");
    if !foreign && levels == 0 && blocks.is_empty() {
        return Ok(None);
    }
    if p.bool("discontinuous")? {
        return Err(
            Error::not_ported("discontinuous output on another mesh is not ported yet")
                .at(p.loc_of("discontinuous")),
        );
    }
    let mut m = match foreign {
        true => crate::mesh::read_file(r, p)?,
        false => of.clone(),
    };
    m.node_sets_from_side_sets();
    if !blocks.is_empty() {
        let keep = m
            .resolve_blocks(&blocks)
            .map_err(|e| e.at(p.loc_of("sampling_blocks")))?;
        let gone: Vec<bool> = m.subdomain.iter().map(|b| !keep.contains(b)).collect();
        if !gone.contains(&false) {
            return Err(p.err("sampling_blocks", "there are no elements in these blocks"));
        }
        m = mrs_mesh::delete_elements(&m, &gone, None);
    }
    for _ in 0..levels {
        m = mrs_mesh::refine(&m, |t, i, x| mrs_fe::geometric(t, i, x).0)
            .map_err(|e| e.at(p.loc_of("refinements")))?;
    }
    let s = Sample::new(m, of, foreign);
    if !s.is_inside() {
        let text = format!(
            "The output '{}' samples outside of the problem mesh",
            p.name
        );
        r.warnings.borrow_mut().push(text);
    }
    Ok(Some(s))
}

/// Beginning of the names of files with and without the name of an output.
fn own_base(file: &Path, options: &Options) -> (String, String) {
    if let Some(c) = &options.child {
        let base = c.base.to_string_lossy().to_string();
        return (base.clone(), base);
    }
    let text = file.with_extension("").to_string_lossy().to_string();
    let usual = format!("{text}_out");
    (text, usual)
}

/// Beginning of the names of all files (`MooseApp::getOutputFileBase`).
pub(crate) fn file_base(r: &Reader, file: &Path, options: &Options) -> std::path::PathBuf {
    let common = r.root.str("Outputs/file_base").map(|b| r.dir.join(b));
    common.unwrap_or_else(|| own_base(file, options).1.into())
}

/// Output objects of the input file at `file`.
pub(crate) fn outputs(
    r: &Reader,
    file: &Path,
    options: &Options,
    mesh: Option<&Mesh>,
) -> Result<Vec<Output>> {
    let common = match outputs_block(r)? {
        Some(p) => p,
        None => outputs_params(),
    };
    // a sub-application is named after its parent
    let (text, usual) = own_base(file, options);
    let set = |o: &mut Output, p: &InputParameters| -> Result<()> {
        if p.is_set("execute_on") {
            o.on = exec_flags(p)?;
        }
        if p.is_set("time_step_interval") {
            o.interval = p.uint("time_step_interval")?.max(1);
        }
        if p.is_set("sync_times") {
            o.sync_times = p.reals("sync_times")?;
        }
        if p.is_set("show") {
            o.show = Some(p.strs("show"));
        }
        if p.is_set("hide") {
            o.hide = p.strs("hide");
        }
        Ok(())
    };
    let print = [
        (common.bool("print_linear_residuals")?, Exec::LINEAR),
        (common.bool("print_nonlinear_residuals")?, Exec::NONLINEAR),
    ];
    let residuals = |o: &mut Output| {
        for (_, flag) in print.iter().filter(|p| p.0) {
            o.on = Exec(o.on.0 | flag.0);
        }
    };
    let given = common.get("file_base").map(|b| r.dir.join(b));
    let mut out: Vec<Output> = Vec::new();
    // outputs that use the common name, and have no answer to a clash
    let mut shared: Vec<String> = Vec::new();
    for (name, format) in [
        ("exodus", Format::Exodus),
        ("csv", Format::Csv),
        ("json", Format::Json),
        ("dofmap", Format::Dofs),
    ] {
        if common.bool(name)? {
            let base = given.clone().unwrap_or_else(|| usual.clone().into());
            let mut o = Output::new(name, format, base);
            set(&mut o, &common)?;
            if format == Format::Dofs && !common.is_set("execute_on") {
                o.on = Exec::INITIAL;
            }
            shared.push(name.to_string());
            out.push(o);
        }
    }
    out.extend(automatic_checkpoint(r, &common, options, &|name| {
        let base = given.clone();
        let mut o = Output::new(
            name,
            Format::Checkpoint,
            base.unwrap_or_else(|| usual.clone().into()),
        );
        set(&mut o, &common)?;
        Ok(o)
    })?);
    let debug = r.root.find("Debug");
    let common_controls = common.bool("controls")?;
    let name = ["show_controls", "controls"][usize::from(common_controls)];
    for (name, on) in [
        (name, common_controls || options.show_controls),
        (
            "_moose_controllable_debug_output",
            debug.is_some_and(shows_controllable),
        ),
    ] {
        if on {
            let mut o = Output::new(name, Format::Controls, name.into());
            o.on = Exec(Exec::INITIAL.0 | Exec::TIMESTEP_BEGIN.0);
            out.push(o);
        }
    }
    let own = |s: &Node| s.str("type").as_deref() == Some("Console");
    let block = r.root.find("Outputs");
    if common.bool("console")? && !block.is_some_and(|b| b.sections().any(own)) {
        let mut o = Output::new("console", Format::Console, "console".into());
        o.mesh_info = common.bool("print_mesh_changed_info")?;
        set(&mut o, &common)?;
        if !common.is_set("execute_on") {
            residuals(&mut o);
        }
        out.push(o);
    }
    if let Some(block) = block {
        for s in r.active(block)? {
            let path = format!("Outputs/{}", s.name());
            if ["none", "all"].contains(&s.name()) {
                return Err(Error::input(format!(
                    "The name '{}' is a reserved name for output objects",
                    s.name()
                ))
                .at(&s.loc));
            }
            if out.iter().any(|o| o.name == s.name()) {
                return Err(Error::input(format!(
                    "The output object named '{}' already exists.",
                    s.name()
                ))
                .at(&s.loc));
            }
            let class = s.str("type").ok_or_else(|| {
                Error::input(format!("missing required parameter '{path}/type'")).at(&s.loc)
            })?;
            let format = match class.as_str() {
                "Exodus" => Format::Exodus,
                "CSV" => Format::Csv,
                "Console" => Format::Console,
                "ControlOutput" => Format::Controls,
                "DOFMap" => Format::Dofs,
                // written before the solution starts
                crate::properties::OUTPUT => {
                    r.block(object_params(&class), s, &path)?;
                    continue;
                }
                "JSON" => Format::Json,
                "Checkpoint" => Format::Checkpoint,
                c => return Err(unknown_object(c, "Outputs", &s.loc)),
            };
            let p = r.block(object_params(&class), s, &path)?;
            if !p.bool("enable")? {
                continue;
            }
            let base = match p.get("file_base") {
                Some(b) if p.is_set("file_base") => r.dir.join(b),
                _ => match &given {
                    Some(g)
                        if !p.is_set("append_object_name") || !p.bool("append_object_name")? =>
                    {
                        if !p.is_set("append_object_name") {
                            shared.push(s.name().to_string());
                        }
                        g.clone()
                    }
                    Some(g) => format!("{}_{}", g.display(), s.name()).into(),
                    None if p.is_set("append_object_name") && !p.bool("append_object_name")? => {
                        usual.clone().into()
                    }
                    None => format!("{text}_{}", s.name()).into(),
                },
            };
            if format == Format::Exodus && p.is_set("execute_on") && exec_flags(&p)? == Exec(0) {
                return Err(p.obj_err("The current settings results in only the input file and no variables being output to the Exodus file, this is not supported."));
            }
            let mut o = Output::new(s.name(), format, base);
            set(&mut o, &common)?;
            set(&mut o, &p)?;
            o.times = (
                p.opt_real("start_time")?.unwrap_or(f64::NEG_INFINITY),
                p.opt_real("end_time")?.unwrap_or(f64::INFINITY),
            );
            if p.is_set("start_step") {
                o.steps.0 = p.uint("start_step")?;
            }
            if p.is_set("end_step") {
                o.steps.1 = p.uint("end_step")?;
            }
            if p.is_set("min_simulation_time_interval") {
                o.least_interval = p.real("min_simulation_time_interval")?;
            }
            o.sync_only = p.bool("sync_only")?;
            if format == Format::Exodus {
                o.overwrite = p.bool("overwrite")?;
                o.discontinuous = p.bool("discontinuous")?;
                o.position = p.point("position")?;
                o.dimension = match p.option("output_dimension")?.as_str() {
                    "PROBLEM_DIMENSION" => mesh.map(|m| m.dim),
                    d => d.parse().ok(),
                };
                o.elemental_as_nodal = p.bool("elemental_as_nodal")?;
                for (k, name) in ["execute_nodal_on", "execute_elemental_on"]
                    .iter()
                    .enumerate()
                {
                    let none = p.is_set(name) && exec_flags_of(&p, name)? == Exec(0);
                    if p.is_set(name) && !none {
                        let text = format!("'{name}' other than 'none' is not ported yet");
                        return Err(Error::not_ported(text).at(p.loc_of(name)));
                    }
                    o.without[k] = none;
                }
                if o.discontinuous && p.is_set("elemental_as_nodal") && !o.elemental_as_nodal {
                    return Err(p.obj_err(format_args!("{}: Invalid parameters. 'elemental_as_nodal' set to false while 'discontinuous' set to true.", p.name)));
                }
                o.sample = mesh.map(|m| sample(r, &p, m)).transpose()?.flatten();
                o.displaced = p.bool("use_displaced")?;
                if o.displaced && r.displacements()?.is_empty() {
                    o.displaced = false;
                    let text = format!(
                        "{}: Parameter 'use_displaced' ignored, there is no displaced problem in your simulation.",
                        p.name
                    );
                    r.warnings.borrow_mut().push(text);
                }
                let numbered = match p.is_set("sequence") {
                    true => p.bool("sequence")?,
                    false => o.displaced,
                };
                o.sequence = numbered.then_some(0);
                if o.displaced && o.sample.is_some() {
                    return Err(Error::not_ported(
                        "output of the displaced mesh on another mesh is not ported yet",
                    )
                    .at(p.loc_of("use_displaced")));
                }
            }
            if format == Format::Json {
                o.reporters = p.is_set("reporters").then(|| p.strs("reporters"));
                o.file_per_step = p.bool("one_file_per_timestep")?;
                o.as_reporters = [
                    p.bool("postprocessors_as_reporters")?,
                    p.bool("vectorpostprocessors_as_reporters")?,
                ];
            }
            if format == Format::Checkpoint {
                if !p.is_set("execute_on") && !common.is_set("execute_on") {
                    o.on = Exec::TIMESTEP_END;
                }
                checkpoint_flags(o.on).map_err(|e| e.at(p.loc_of("execute_on")))?;
                let wall = options.wall_interval;
                o.keep = Some(Keep::new(
                    p.uint("num_files")?,
                    p.str("suffix")?,
                    wall.map_or_else(|| p.real("wall_time_interval"), Ok)?,
                ));
                // files are written at some wall time only, unless an interval is given
                let timed = wall.is_some() || p.is_set("wall_time_interval");
                if timed && !p.is_set("time_step_interval") && !common.is_set("time_step_interval")
                {
                    o.interval = usize::MAX;
                }
                if options.half_transient {
                    o.interval = 1;
                }
            }
            if format == Format::Dofs {
                if !p.is_set("execute_on") {
                    o.on = exec_flags(&p)?;
                }
                o.screen = p.bool("output_screen")?;
                o.to_file = p.bool("output_file")?;
            }
            if format == Format::Controls {
                if !p.is_set("execute_on") {
                    o.on = exec_flags(&p)?;
                }
                o.controls = [
                    p.bool("clear_after_output")?,
                    p.bool("show_active_objects")?,
                ];
            }
            if format == Format::Console {
                o.mesh_info = [&common, &p]
                    .iter()
                    .try_fold(false, |on, p| -> Result<bool> {
                        Ok(on || p.bool("print_mesh_changed_info")?)
                    })?;
                o.append = p.bool("append_restart")?;
                o.max_rows = p.uint("max_rows")?;
                (o.row_tolerance, o.whole_rows) = rows_of(&p)?;
                o.width = table_width(&p)?;
                o.clock = TimeStyle {
                    unit: match p.option("time_format")?.as_str() {
                        "PLAIN" => TimeUnit::Plain,
                        "SECOND" => TimeUnit::Of(1.0, 's'),
                        "MINUTE" => TimeUnit::Of(60.0, 'm'),
                        "HOUR" => TimeUnit::Of(3600.0, 'h'),
                        "DAY" => TimeUnit::Of(86400.0, 'd'),
                        _ => TimeUnit::Split,
                    },
                    digits: match p.is_set("time_precision") {
                        true => p.uint("time_precision")?,
                        false => 0,
                    },
                    scientific: p.bool("scientific_time")?,
                };
                o.screen = p.bool("output_screen")?;
                o.to_file = p.bool("output_file")?;
                o.norms = [
                    p.bool("all_variable_norms")?,
                    p.bool("outlier_variable_norms")?,
                ];
                if let Some(&m) = p.reals("outlier_multiplier")?.get(1) {
                    o.outlier = m;
                }
                if !p.is_set("execute_on") && !common.is_set("execute_on") {
                    residuals(&mut o);
                }
            }
            if format == Format::Csv {
                o.append = p.bool("append_restart")?;
                o.precision = p.uint("precision")?;
                o.scientific = p.bool("scientific_notation")?;
                o.delimiter = p.get("delimiter").unwrap_or(",").to_string();
                o.time_data = p.bool("time_data")?;
                o.time_column = p.bool("time_column")?;
                (o.row_tolerance, o.whole_rows) = rows_of(&p)?;
                o.links = [
                    p.bool("create_latest_symlink")?,
                    p.bool("create_final_symlink")?,
                ];
                if o.precision > 100 {
                    return Err(p.err("precision", "more than 100 digits"));
                }
            }
            out.push(o);
        }
    }
    for o in out
        .iter()
        .filter(|o| ![Format::Console, Format::Controls].contains(&o.format))
    {
        if o.on.has(Exec::LINEAR) || o.on.has(Exec::NONLINEAR) {
            return Err(Error::not_ported(format!(
                "output of '{}' at every linear or nonlinear iteration is not ported yet",
                o.name
            )));
        }
    }
    for (i, o) in out
        .iter()
        .enumerate()
        .filter(|(_, o)| ![Format::Console, Format::Controls].contains(&o.format))
    {
        let Some(other) = out[..i]
            .iter()
            .find(|p| p.format == o.format && p.base == o.base)
        else {
            continue;
        };
        let file = o.path();
        let file = file.file_name().unwrap_or_default().to_string_lossy();
        let common = given.is_some() && [o, other].iter().any(|o| shared.contains(&o.name));
        return Err(Error::input(if common {
            format!(
                "The output object '{}' would write to the file '{file}', which is also used by another output object, because both fall back to the common 'file_base' set in the [Outputs] block. MOOSE will not silently rename an output to resolve this collision.",
                o.name
            )
        } else {
            format!(
                "An output file with the name, {file}, already exists. If both outputs fall back to a common 'file_base' set in the [Outputs] block, give one of them its own distinct 'file_base' or set 'append_object_name = true' on it to avoid this collision."
            )
        }));
    }
    for o in &out {
        if let Some(d) = o.base.parent().filter(|d| !d.as_os_str().is_empty()) {
            std::fs::create_dir_all(d).map_err(|e| {
                Error::io(format!("cannot create directory '{}': {e}", d.display()))
            })?;
        }
    }
    Ok(out)
}

/// Width of the tables of a console. The width of a terminal is not asked for; upstream uses
/// 132 where it cannot be found.
fn table_width(p: &InputParameters) -> Result<usize> {
    const UNKNOWN: usize = 132;
    let mode = p.get("fit_mode").unwrap_or_default().to_ascii_uppercase();
    match &*mode {
        "ENVIRONMENT" => Ok((std::env::var("MOOSE_PPS_WIDTH").ok())
            .and_then(|w| w.trim().parse().ok())
            .unwrap_or(UNKNOWN)),
        "AUTO" => Ok(UNKNOWN),
        w => (w.parse()).map_err(|_| {
            let text = format!(
                "Unable to convert '{}' to type int",
                p.get("fit_mode").unwrap_or_default()
            );
            Error::input(text).at(p.loc_of("fit_mode"))
        }),
    }
}

/// What the outputs write and when, once the values are known: `any` tells whether an output
/// has postprocessors, scalar variables and reporters.
pub(crate) fn schedules(
    r: &Reader,
    out: &mut Vec<Output>,
    any: impl Fn(&Output) -> [bool; 3],
) -> Result<()> {
    const NAMES: [&str; 3] = [
        "execute_postprocessors_on",
        "execute_scalars_on",
        "execute_reporters_on",
    ];
    if let Some(block) = r.root.find("Outputs") {
        for s in r.active(block)? {
            let Some(o) = out.iter_mut().find(|o| o.name == s.name()) else {
                continue;
            };
            let class = s.str("type").unwrap_or_default();
            let p = r.block(object_params(&class), s, &format!("Outputs/{}", s.name()))?;
            let mut on = [o.on; 3];
            for (on, name) in on.iter_mut().zip(NAMES) {
                if p.declares(name) && p.is_set(name) {
                    *on = exec_flags_of(&p, name)?;
                }
            }
            let any = any(o);
            let active = |i: usize| any[i] && on[i] != Exec(0);
            if o.format == Format::Csv
                && active(0)
                && [1, 2].iter().any(|&i| active(i) && on[i] != on[0])
            {
                return Err(p.obj_err("The parameters 'execute_postprocessors_on', 'execute_scalars_on', and 'execute_reporters_on' must be the same for CSV output."));
            }
            for (i, name) in NAMES.iter().enumerate() {
                if active(i) && on[i] != o.on {
                    let text = format!("'{name}' that differs from 'execute_on' is not ported yet");
                    return Err(Error::not_ported(text).at(p.loc_of(name)));
                }
                o.kinds[i] = on[i] != Exec(0);
            }
        }
    }
    out.retain(|o| o.on != Exec(0) || o.format == Format::Console);
    Ok(())
}

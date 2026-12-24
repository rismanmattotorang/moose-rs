// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! `[TimeStepper]` and `[TimeSteppers]`.

use crate::{Reader, unknown_object};
use mrs_core::{Error, Result};
use mrs_exec::{Adaptive, Rule, Sequence, Smallest, Stepper};
use mrs_hit::Node;
use mrs_objects::Env;
use mrs_params::{InputParameters, Ty};

pub(crate) const CLASSES: [&str; 9] = [
    "ConstantDT",
    "FunctionDT",
    "LogConstantDT",
    "PostprocessorDT",
    "TimeSequenceStepper",
    "CSVTimeSequenceStepper",
    "ExodusTimeSequenceStepper",
    "IterationAdaptiveDT",
    "CompositionDT",
];

pub(crate) fn schema(class: &str) -> Option<InputParameters> {
    let growth = |p: InputParameters| {
        p.def(
            "growth_factor",
            Ty::Real,
            2.0,
            "Maximum ratio of new to previous timestep sizes",
        )
    };
    let sequence = |p: InputParameters| {
        p.def("use_last_dt_after_last_t", Ty::Bool, false, "If true, uses the final time step size for times after the last time in the sequence, instead of taking a single step directly to the simulation end time")
            .def("use_last_t_for_end_time", Ty::Bool, false, "Use last time in sequence as 'end_time' in Executioner.")
    };
    let p = InputParameters::new()
        .def(
            "cutback_factor_at_failure",
            Ty::Real,
            0.5,
            "Factor to apply to timestep if a time step fails to converge.",
        )
        // a stepper that is switched off is left out earlier
        .ignored(&["enable"])
        .unported(&["reset_dt"]);
    Some(match class {
        "ConstantDT" => growth(p).req("dt", Ty::Real, "Size of the time step"),
        "FunctionDT" => p
            .req(
                "function",
                Ty::Str,
                "The name of the time-dependent function that prescribes the time step size.",
            )
            .def("min_dt", Ty::Real, 0.0, "The minimal dt to take.")
            .unported(&["growth_factor", "interpolate"]),
        "LogConstantDT" => growth(p)
            .req("log_dt", Ty::Real, "Time step in log10(time)")
            .req("first_dt", Ty::Real, "Initial time step (in absolute time)"),
        "PostprocessorDT" => p
            .req(
                "postprocessor",
                Ty::Str,
                "The name of the postprocessor that computes the dt",
            )
            .opt("dt", Ty::Real, "Initial value of dt")
            .def("scale", Ty::Real, 1.0, "Multiple scale and supplied postprocessor value.")
            .def("offset", Ty::Real, 0.0, "Add an offset to the supplied postprocessor value.")
            .unported(&["factor"]),
        "TimeSequenceStepper" => sequence(p).req("time_sequence", Ty::Reals, "The values of t"),
        "CSVTimeSequenceStepper" => sequence(p)
            .req(
                "file_name",
                Ty::Str,
                "name of the file in which the time sequence is read",
            )
            .opt(
                "header",
                Ty::Bool,
                "indicates whether the file contains a header with the column names",
            )
            .def("delimiter", Ty::Str, ",", "delimiter used to parse the file")
            .def(
                "column_name",
                Ty::Str,
                "time",
                "name of the column which contains the time sequence",
            )
            .opt(
                "column_index",
                Ty::Uint,
                "index of the column which contains the time sequence",
            ),
        "ExodusTimeSequenceStepper" => sequence(p).req(
            "mesh",
            Ty::Str,
            "The name of the mesh file to read",
        ),
        "IterationAdaptiveDT" => growth(p)
            .opt("optimal_iterations", Ty::Uint, "The target number of solver outer iterations for adaptive timestepping.")
            .opt("iteration_window", Ty::Uint, "Attempt to grow/shrink timestep if the iteration count is below/above 'optimal_iterations plus/minus iteration_window' (default = optimal_iterations/5).")
            .opt("linear_iteration_ratio", Ty::Uint, "The ratio of linear to nonlinear iterations to determine target linear iterations and window for adaptive timestepping (default = 25)")
            .opt("timestep_limiting_postprocessor", Ty::Strs, "If specified, a list of postprocessor values used as an upper limit for the current time step length")
            .opt("timestep_limiting_function", Ty::Strs, "A list of 'PiecewiseBase' type functions used to control the timestep by limiting the change in the function over a timestep")
            .opt("max_function_change", Ty::Real, "The absolute value of the maximum change in timestep_limiting_function over a timestep")
            .def("force_step_every_function_point", Ty::Bool, false, "Forces the timestepper to take a step that is consistent with points defined in the function")
            .opt("post_function_sync_dt", Ty::Real, "Timestep to apply after time sync with function point. To be used in conjunction with 'force_step_every_function_point'.")
            .req("dt", Ty::Real, "The default timestep size between solves")
            .opt("time_t", Ty::Reals, "The values of t")
            .opt("time_dt", Ty::Reals, "The values of dt")
            .def("cutback_factor", Ty::Real, 0.5, "Factor to apply to timestep if difficult convergence occurs (if 'optimal_iterations' is specified). For failed solves, use cutback_factor_at_failure")
            .def("reject_large_step", Ty::Bool, false, "If 'true', time steps that are too large compared to the ideal time step will be rejected and repeated")
            .def("reject_large_step_threshold", Ty::Real, 0.1, "Ratio between the the ideal time step size and the current time step size below which a time step will be rejected if 'reject_large_step' is 'true'"),
        "CompositionDT" => composition(p),
        _ => return None,
    })
}

fn composition(p: InputParameters) -> InputParameters {
    p.opt("initial_dt", Ty::Real, "Initial value of dt")
        .opt("lower_bound", Ty::Strs, "The maximum of these TimeSteppers will form the lower bound on the time step size. A single or multiple time steppers may be specified.")
}

/// `[TimeStepper]`
pub(crate) fn one(r: &Reader, s: &Node, path: &str, env: &Env) -> Result<Stepper> {
    let class = s.str("type").unwrap_or_default();
    let p = match schema(&class) {
        Some(p) if class != "CompositionDT" => r.block(p, s, path)?,
        _ => return Err(unknown_object(&class, "Executioner", &s.loc)),
    };
    let slot = |name: &str| {
        (env.postprocessors.iter().position(|n| n == name)).ok_or_else(|| {
            p.obj_err(format_args!(
                "A Postprocessor with the name \"{name}\" was not found."
            ))
        })
    };
    let function = |name: &str| {
        (env.functions.get(name).cloned())
            .ok_or_else(|| p.obj_err(format_args!("Unable to find function {name}")))
    };
    let opt = |name: &str| p.is_set(name).then(|| p.real(name)).transpose();
    let positive = |name: &str| {
        let v = p.real(name)?;
        if v > 0.0 {
            Ok(v)
        } else {
            Err(p.err(name, format_args!("Range check failed for parameter {path}/{name}; expression = '{name} > 0', value = {v}")))
        }
    };
    let sequence = |times: Vec<f64>| -> Result<Rule> {
        let s = Sequence {
            times,
            keep_last_dt: p.bool("use_last_dt_after_last_t")?,
            sets_end: p.bool("use_last_t_for_end_time")?,
        };
        s.check().map_err(|e| e.at(&p.loc))?;
        Ok(Rule::Sequence(s))
    };
    let rule = match class.as_str() {
        "ConstantDT" => Rule::Constant {
            dt: p.real("dt")?,
            growth: p.real("growth_factor")?,
        },
        "FunctionDT" => {
            let mut e = Env {
                functions: env.functions.clone(),
                ..Env::default()
            };
            Rule::Function {
                f: mrs_objects::Build::new(&p, &mut e).function("function")?,
                min: p.real("min_dt")?,
            }
        }
        "LogConstantDT" => Rule::Logarithmic {
            factor: 10f64.powf(positive("log_dt")?),
            first: positive("first_dt")?,
            growth: p.real("growth_factor")?,
        },
        "PostprocessorDT" => Rule::Postprocessor {
            slot: slot(&p.str("postprocessor")?)?,
            first: opt("dt")?,
            scale: p.real("scale")?,
            offset: p.real("offset")?,
        },
        "TimeSequenceStepper" => sequence(p.reals("time_sequence")?)?,
        "CSVTimeSequenceStepper" => sequence(column(r, &p)?)?,
        "ExodusTimeSequenceStepper" => {
            let file = mrs_io::Exodus::read(&p.file("mesh", &r.dir, &p.str("mesh")?));
            sequence(file.map_err(|e| e.at(&p.loc))?.results.times)?
        }
        _ => {
            for (name, needs) in [
                ("iteration_window", "optimal_iterations"),
                ("linear_iteration_ratio", "optimal_iterations"),
                ("max_function_change", "timestep_limiting_function"),
            ] {
                if p.is_set(name) && !p.is_set(needs) {
                    return Err(p.obj_err(format_args!(
                        "'{needs}' must be used for '{name}' to be used"
                    )));
                }
            }
            let every_point = p.bool("force_step_every_function_point")?;
            if every_point && !p.is_set("timestep_limiting_function") {
                return Err(p.obj_err("'timestep_limiting_function' must be used for 'force_step_every_function_point' to be used"));
            }
            let (t, dt) = (p.reals("time_t")?, p.reals("time_dt")?);
            if t.len() != dt.len() {
                return Err(p.obj_err("Vectors are not the same length"));
            }
            let optimal = if p.is_set("optimal_iterations") {
                let n = p.uint("optimal_iterations")?;
                let window = match p.is_set("iteration_window") {
                    true => p.uint("iteration_window")?,
                    false => n.div_ceil(5),
                };
                Some((n, window))
            } else {
                None
            };
            Rule::Adaptive(Box::new(Adaptive {
                dt: p.real("dt")?,
                optimal,
                linear_ratio: match p.is_set("linear_iteration_ratio") {
                    true => p.uint("linear_iteration_ratio")?,
                    false => 25,
                },
                limits: (p.strs("timestep_limiting_postprocessor").iter())
                    .map(|n| slot(n))
                    .collect::<Result<_>>()?,
                functions: (p.strs("timestep_limiting_function").iter())
                    .map(|n| function(n))
                    .collect::<Result<_>>()?,
                max_change: opt("max_function_change")?.filter(|&x| x > 0.0),
                every_point,
                after_point: opt("post_function_sync_dt")?,
                table: t.into_iter().zip(dt).collect(),
                growth: p.real("growth_factor")?,
                shrink: p.real("cutback_factor")?,
                reject: match p.bool("reject_large_step")? {
                    true => Some(p.real("reject_large_step_threshold")?),
                    false => None,
                },
                ..Adaptive::default()
            }))
        }
    };
    let cutback = p.real("cutback_factor_at_failure")?;
    if !(cutback > 0.0 && cutback <= 1.0) {
        return Err(p.err("cutback_factor_at_failure", format_args!("Range check failed for parameter {path}/cutback_factor_at_failure; expression = 'cutback_factor_at_failure>0 & cutback_factor_at_failure<=1', value = {cutback}")));
    }
    Ok(Stepper {
        cutback,
        ..Stepper::new(rule)
    })
}

/// The column of a text file that holds the times.
fn column(r: &Reader, p: &InputParameters) -> Result<Vec<f64>> {
    let file = p.file("file_name", &r.dir, &p.str("file_name")?);
    let text = std::fs::read_to_string(&file).map_err(|e| {
        p.err(
            "file_name",
            format_args!("cannot read '{}': {e}", file.display()),
        )
    })?;
    let delimiter = p.str("delimiter")?;
    let rows: Vec<Vec<&str>> = (text.lines().map(str::trim))
        .filter(|l| !l.is_empty())
        .map(|l| l.split(delimiter.as_str()).map(str::trim).collect())
        .collect();
    let Some(first) = rows.first() else {
        return Err(p.obj_err(format_args!("empty sequence in file {}", file.display())));
    };
    let header = match p.is_set("header") {
        true => p.bool("header")?,
        false => first.iter().any(|c| c.parse::<f64>().is_err()),
    };
    let at = if p.is_set("column_index") {
        p.uint("column_index")?
    } else {
        let name = p.str("column_name")?;
        let found = first.iter().position(|c| header && *c == name);
        found.ok_or_else(|| {
            p.err(
                "column_name",
                format_args!(
                    "Could not find '{name}' in header of file {}.",
                    file.display()
                ),
            )
        })?
    };
    (rows.iter().skip(usize::from(header)))
        .map(|row| {
            let cell = row.get(at).copied().unwrap_or_default();
            (cell.parse()).map_err(|_| {
                p.obj_err(format_args!(
                    "'{cell}' in {} is not a number",
                    file.display()
                ))
            })
        })
        .collect()
}

/// `[TimeSteppers]`, whose smallest step is taken.
pub(crate) fn several(r: &Reader, s: &Node, path: &str, env: &Env) -> Result<Stepper> {
    let p = r.block(composition(InputParameters::new()), s, path)?;
    let lower = p.strs("lower_bound");
    let mut of = Vec::new();
    let active = r.active(s)?;
    for name in &lower {
        if !active.iter().any(|b| b.name() == name) {
            return Err(p.err(
                "lower_bound",
                format_args!("Failed to find a timestepper with the name '{name}'"),
            ));
        }
    }
    for b in active {
        let stepper = one(r, b, &format!("{path}/{}", b.name()), env)?;
        of.push((stepper, lower.iter().any(|n| n == b.name())));
    }
    if of.is_empty() {
        let stray = |n: &&Node| n.name() != "type" && !p.declares(n.name());
        if let Some(n) = s.fields().find(stray) {
            return Err(p.unused(n.name(), &n.loc));
        }
        return Err(
            Error::input("No TimeStepper(s) are currently active to compute a timestep").at(&s.loc),
        );
    }
    // one alone needs no composition
    if of.len() == 1
        && let Some((one, _)) = of.pop()
    {
        return Ok(one);
    }
    let first = p
        .is_set("initial_dt")
        .then(|| p.real("initial_dt"))
        .transpose()?;
    Ok(Stepper::new(Rule::Smallest(Box::new(Smallest {
        first,
        of,
        used: None,
    }))))
}

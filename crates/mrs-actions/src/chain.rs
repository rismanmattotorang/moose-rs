// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! `[ChainControls]`: controls that pass numbers and truth values to each other. Ported from
//! `framework/src/chaincontrols` and `ChainControlDataSystem.C`. The values are part of the
//! state of the problem; truth values are stored as 1 and 0.

use mrs_core::{Error, Result};
use mrs_exec::Problem;
use mrs_objects::{Build, Env, FunctionRef, PpRef, chain_function};
use mrs_params::{InputParameters, Ty};

pub(crate) const CLASSES: [&str; 13] = [
    "ConstantBoolChainControl",
    "GetFunctionValueChainControl",
    "GetPostprocessorChainControl",
    "LimitChainControl",
    "PIDChainControl",
    "ParsedChainControl",
    "RealToBoolChainControl",
    "ScaleOldChainControl",
    "SetBoolValueChainControl",
    "SetRealValueChainControl",
    "SmootherChainControl",
    "TerminateChainControl",
    "UnitTripChainControl",
];

/// Adds the parameters of `class` to those of every control.
pub(crate) fn schema(class: &str, p: InputParameters) -> Option<InputParameters> {
    let point = |p: InputParameters| {
        p.def(
            "point",
            Ty::Point,
            "0 0 0",
            "Spatial point at which to evaluate the function",
        )
    };
    let input = |p: InputParameters, doc| p.req("input", Ty::Str, doc);
    Some(match class {
        "ConstantBoolChainControl" => p.req("value", Ty::Bool, "Constant boolean value"),
        "GetFunctionValueChainControl" => {
            point(p).req("function", Ty::Str, "Function to be evaluated")
        }
        "GetPostprocessorChainControl" => p
            .req("postprocessor", Ty::Str, "Post-processor name")
            .def("name_data_same_as_postprocessor", Ty::Bool, false, "If true, name the new control data to be the same as the post-processor name; otherwise name as '<control>:value', where '<control>' is the name of this control object."),
        "LimitChainControl" => p
            .req("control_data", Ty::Str, "Control data to limit")
            .def("min_value", Ty::Real, -f64::MAX, "Minimum value for the control data")
            .def("max_value", Ty::Real, f64::MAX, "Maximum value for the control data"),
        "PIDChainControl" => input(p, "Input control data")
            .req("set_point", Ty::Str, "Set point control data")
            .def("initial_integral", Ty::Real, 0.0, "Initial value for the integral component")
            .req("K_p", Ty::Real, "Coefficient for the proportional term")
            .req("K_i", Ty::Real, "Coefficient for the integral term")
            .req("K_d", Ty::Real, "Coefficient for the derivative term"),
        "ParsedChainControl" => point(p)
            .req("expression", Ty::Str, "Expression to parse to create the function to evaluate")
            .opt("symbol_names", Ty::Strs, "Symbols (excluding t,x,y,z) that are bound to the values provided by the corresponding items in the symbol_values vector.")
            .opt("symbol_values", Ty::Strs, "Constant numeric values, postprocessor names, function names, and scalar variables corresponding to the symbols in symbol_names."),
        "RealToBoolChainControl" => {
            input(p, "The Real-valued chain control data to convert to boolean.")
        }
        "ScaleOldChainControl" => p
            .opt("control_data", Ty::Str, "Control data whose old value is to be scaled. If no name is provided, this control data is used.")
            .req("scale_factor", Ty::Str, "Control data by which to scale value")
            .req("initial_value", Ty::Real, "Initial value if scaling this control data"),
        "SetBoolValueChainControl" | "SetRealValueChainControl" => p
            .req("parameter", Ty::Str, "Parameter(s) to control")
            .req("value", Ty::Str, "Control data to use for the value of the parameter(s)"),
        "SmootherChainControl" => input(p, "Control data value to smooth.")
            .req("n_points", Ty::Uint, "The number of points to use in the moving average."),
        "TerminateChainControl" => input(p, "Boolean control data indicating if the simulation should be terminated")
            .def("terminate_on_true", Ty::Bool, true, "If set to 'true', termination occurs if the input has a value of 'true'; else termination occurs if the input has a value of 'false'")
            .def("throw_error", Ty::Bool, false, "Flag to throw an error on termination; else just signal the problem to terminate the solve.")
            .req("termination_message", Ty::Str, "Message to use if termination occurs"),
        "UnitTripChainControl" => input(p, "The boolean chain control data to determine if tripped")
            .def("trip_on_true", Ty::Bool, true, "If set to 'true', the trip occurs if the input has a value of 'true'; else the trip occurs if the input has a value of 'false'.")
            .def("use_old_input", Ty::Bool, false, "Whether to use the input from the previous time step"),
        _ => return None,
    })
}

/// A value that controls pass on: its name, whether it is a truth value, and its first value.
fn declares(p: &InputParameters) -> Result<Vec<(String, bool, f64)>> {
    let own = |what: &str, truth, start| (format!("{}:{what}", p.name), truth, start);
    Ok(match &*p.class {
        "ConstantBoolChainControl" | "RealToBoolChainControl" => vec![own("value", true, 0.0)],
        "UnitTripChainControl" => vec![own("tripped", true, 0.0)],
        "GetPostprocessorChainControl" if p.bool("name_data_same_as_postprocessor")? => {
            vec![(p.str("postprocessor")?, false, 0.0)]
        }
        "GetFunctionValueChainControl"
        | "GetPostprocessorChainControl"
        | "LimitChainControl"
        | "ParsedChainControl"
        | "SmootherChainControl" => vec![own("value", false, 0.0)],
        "ScaleOldChainControl" => vec![own("value", false, p.real("initial_value")?)],
        "PIDChainControl" => vec![
            own("error", false, 0.0),
            own("proportional", false, 0.0),
            own("integral", false, p.real("initial_integral")?),
            own("derivative", false, 0.0),
            own("value", false, 0.0),
        ],
        _ => Vec::new(),
    })
}

/// Positions of the values that a control declares.
pub(crate) fn owned(p: &InputParameters, env: &Env) -> Result<std::ops::Range<usize>> {
    let all = declares(p)?;
    let start = (all.first()).and_then(|d| env.chain.iter().position(|c| c.0 == d.0));
    Ok(start.map_or(0..0, |k| k..k + all.len()))
}

/// Lists the values that the controls declare, before the objects that read them are built.
/// Returns the first values.
pub(crate) fn declare(controls: &[InputParameters], env: &mut Env) -> Result<Vec<f64>> {
    let mut start = Vec::new();
    for p in controls {
        for (name, truth, first) in declares(p)? {
            if env.chain.iter().any(|c| c.0 == name) {
                return Err(p.obj_err(format_args!(
                    "Chain control data '{name}' has already been declared."
                )));
            }
            env.chain.push((name, truth));
            start.push(first);
        }
    }
    Ok(start)
}

/// `ChainControlDataSystem::outputChainControlMap`
pub(crate) fn map(env: &Env, values: &[f64]) -> String {
    let mut lines: Vec<(&String, String)> = (env.chain.iter().zip(values))
        .map(|((name, truth), v)| {
            let (ty, text) = match truth {
                true => ("bool", format!("{}", u8::from(*v != 0.0))),
                false => ("double", format!("{v:.6}")),
            };
            let line = format!("{name} ({ty}) declared? true. Current value: {text}\n");
            (name, line)
        })
        .collect();
    lines.sort();
    let lines: String = lines.into_iter().map(|l| l.1).collect();
    format!("Chain control data:\n{lines}")
}

pub(crate) enum Link {
    Constant(f64),
    Function(FunctionRef, [f64; 3]),
    Postprocessor(PpRef),
    /// Input and limits.
    Limit(usize, [f64; 2]),
    Pid {
        input: usize,
        set_point: usize,
        /// Proportional, integral and derivative coefficients.
        k: [f64; 3],
        last: f64,
    },
    Truth(usize),
    /// Value from the step before, and the factor.
    Scale(usize, usize),
    /// Written to a parameter, as a truth value or a number.
    Set(usize, bool),
    Smooth {
        input: usize,
        points: usize,
        kept: Vec<f64>,
        last: f64,
    },
    Terminate {
        input: usize,
        when: bool,
        error: bool,
    },
    Trip {
        input: usize,
        when: bool,
        old: bool,
    },
}

fn same(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-12
}

/// Position of the value named by a parameter.
fn position(b: &Build, param: &str, truth: bool) -> Result<usize> {
    let name = b.p.str(param)?;
    let found = b.env.chain.iter().position(|c| c.0 == name);
    let k = found.ok_or_else(|| {
        let known: Vec<&str> = b.env.chain.iter().map(|c| &*c.0).collect();
        b.p.obj_err(format_args!(
            "The chain control data '{name}' was requested but never declared.\nChain control data:\n{}",
            known.join("\n")
        ))
    })?;
    if b.env.chain[k].1 != truth {
        let ty = |t: bool| if t { "bool" } else { "double" };
        return Err(b.p.obj_err(format_args!(
            "The chain control data '{name}' has the type '{}', but this chain control requires its type to be '{}'.",
            ty(!truth),
            ty(truth)
        )));
    }
    Ok(k)
}

/// A control with the position of its first value and the positions of the present values it
/// reads.
pub(crate) fn build(b: &mut Build) -> Result<(Link, usize, Vec<usize>)> {
    let p = b.p;
    let first = declares(p)?.first().map(|d| d.0.clone());
    let own = first.and_then(|n| b.env.chain.iter().position(|c| c.0 == n));
    let mut reads = Vec::new();
    let mut read = |b: &Build, param: &str, truth: bool| -> Result<usize> {
        let k = position(b, param, truth)?;
        reads.push(k);
        Ok(k)
    };
    let link = match &*p.class {
        "ConstantBoolChainControl" => Link::Constant(f64::from(u8::from(p.bool("value")?))),
        "GetFunctionValueChainControl" => {
            Link::Function(b.function("function")?, p.point("point")?)
        }
        "GetPostprocessorChainControl" => Link::Postprocessor(b.pp("postprocessor")?),
        "LimitChainControl" => Link::Limit(
            read(b, "control_data", false)?,
            [p.real("min_value")?, p.real("max_value")?],
        ),
        "PIDChainControl" => Link::Pid {
            input: read(b, "input", false)?,
            set_point: read(b, "set_point", false)?,
            k: [p.real("K_p")?, p.real("K_i")?, p.real("K_d")?],
            last: f64::MAX,
        },
        "ParsedChainControl" => {
            let (f, of) = chain_function(b)?;
            reads.extend(of);
            Link::Function(f, p.point("point")?)
        }
        "RealToBoolChainControl" => Link::Truth(read(b, "input", false)?),
        "ScaleOldChainControl" => Link::Scale(
            match p.is_set("control_data") {
                true => position(b, "control_data", false)?,
                false => own.unwrap_or(0),
            },
            read(b, "scale_factor", false)?,
        ),
        "SetBoolValueChainControl" => Link::Set(read(b, "value", true)?, true),
        "SetRealValueChainControl" => Link::Set(read(b, "value", false)?, false),
        "SmootherChainControl" => Link::Smooth {
            input: read(b, "input", false)?,
            points: p.uint("n_points")?,
            kept: Vec::new(),
            last: f64::MAX,
        },
        "TerminateChainControl" => Link::Terminate {
            input: read(b, "input", true)?,
            when: p.bool("terminate_on_true")?,
            error: p.bool("throw_error")?,
        },
        "UnitTripChainControl" => {
            let old = p.bool("use_old_input")?;
            Link::Trip {
                input: match old {
                    true => position(b, "input", true)?,
                    false => read(b, "input", true)?,
                },
                when: p.bool("trip_on_true")?,
                old,
            }
        }
        c => {
            return Err(Error::solve(format!(
                "internal error: '{c}' is no chain control"
            )));
        }
    };
    Ok((link, own.unwrap_or(0), reads))
}

/// Runs a control; returns what [`Link::Set`] writes to its parameter.
pub(crate) fn run(
    link: &mut Link,
    own: usize,
    params: &InputParameters,
    p: &mut Problem,
) -> Result<Option<f64>> {
    let ctx = p.fields.ctx();
    let (t, dt) = (ctx.t, ctx.dt);
    let now = |k: usize| p.fields.chain[k];
    let old = |k: usize| p.fields.chain_old[k];
    let value = match link {
        Link::Constant(v) => *v,
        Link::Function(f, at) => f.value(&ctx, at),
        Link::Postprocessor(r) => r.get(&ctx),
        Link::Limit(k, [min, max]) => now(*k).min(*max).max(*min),
        Link::Pid {
            input,
            set_point,
            k,
            last,
        } => {
            if same(t, std::mem::replace(last, t)) {
                return Ok(None);
            }
            let error = now(*set_point) - now(*input);
            let parts = [
                k[0] * error,
                old(own + 2) + k[1] * (error * dt),
                if same(dt, 0.0) {
                    0.0
                } else {
                    k[2] * (error - old(own)) / dt
                },
            ];
            let all = [error, parts[0], parts[1], parts[2], parts.iter().sum()];
            p.fields.chain[own..own + 5].copy_from_slice(&all);
            return Ok(None);
        }
        Link::Truth(k) => match now(*k) {
            v if same(v, 1.0) => 1.0,
            v if same(v, 0.0) => 0.0,
            v => {
                return Err(params.obj_err(format_args!(
                    "The current input value ({v}) is not equal to 1 or 0."
                )));
            }
        },
        Link::Scale(k, by) => now(*by) * old(*k),
        Link::Set(k, _) => return Ok(Some(now(*k))),
        Link::Smooth {
            input,
            points,
            kept,
            last,
        } => {
            if same(t, std::mem::replace(last, t)) {
                return Ok(None);
            }
            if kept.len() == *points && !kept.is_empty() {
                kept.remove(0);
            }
            kept.push(now(*input));
            kept.iter().sum::<f64>() / kept.len() as f64
        }
        Link::Terminate { input, when, error } => {
            if *when == (now(*input) != 0.0) {
                let text = params.str("termination_message")?;
                if *error {
                    return Err(params.obj_err(text));
                }
                p.terminate(&text);
            }
            return Ok(None);
        }
        Link::Trip {
            input,
            when,
            old: before,
        } => {
            let v = if *before { old(*input) } else { now(*input) };
            if *when != (v != 0.0) {
                return Ok(None);
            }
            1.0
        }
    };
    p.fields.chain[own] = value;
    Ok(None)
}

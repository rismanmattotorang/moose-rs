// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! `[Adaptivity]` with its indicators and markers.

use crate::objects::{Objects, Setting};
use crate::{Item, Reader, Request, check_coupled, graph, located, object_blocks, wrong};
use mrs_core::{Error, Result};
use mrs_dof::VarSpec;
use mrs_exec::{Adaptivity, Estimate, IndicatorTerm, MarkerTerm};
use mrs_fe::{Family, FeType};
use mrs_mesh::{Forest, Mesh};
use mrs_objects::{Base, Build, Builder, Coupled, Env, Marker};
use mrs_params::{InputParameters, Ty};

/// `Moose::commonAdaptivityParams`
fn common() -> InputParameters {
    InputParameters::new()
        .def("steps", Ty::Uint, 0, "The number of adaptive steps to use when doing a Steady simulation.")
        .def("interval", Ty::Uint, 1, "The number of time steps betweeen each adaptivity phase")
        .range("interval", "interval>0")
        .def("max_h_level", Ty::Uint, 0, "Maximum number of times a single element can be refined. If 0 then infinite.")
        .def("start_time", Ty::Real, -f64::MAX, "The time that adaptivity will be active after.")
        .def("stop_time", Ty::Real, f64::MAX, "The time after which adaptivity will no longer be active.")
        .def("enable", Ty::Bool, true, "Whether adaptivity should be enabled.")
        .def("cycles_per_step", Ty::Uint, 1, "The number of adaptive steps to use when on each timestep during a Transient simulation.")
        .def("recompute_markers_during_cycles", Ty::Bool, false, "Recompute markers during adaptivity cycles")
        .only(&[("adaptivity_type", "h")])
        .opt("control_tags", Ty::Strs, "Adds user-defined labels for accessing object parameters via control logic.")
}

/// `SetAdaptivityOptionsAction`
fn schema() -> InputParameters {
    common()
        .opt(
            "marker",
            Ty::Str,
            "The name of the Marker to use to actually adapt the mesh.",
        )
        .def(
            "initial_steps",
            Ty::Uint,
            0,
            "The number of adaptive steps to do based on the initial condition.",
        )
        .opt(
            "initial_marker",
            Ty::Str,
            "The name of the Marker to use to adapt the mesh during initial refinement.",
        )
}

/// `AdaptivityAction`
fn estimates() -> InputParameters {
    common()
        .def(
            "initial_adaptivity",
            Ty::Uint,
            0,
            "The number of adaptivity steps to perform using the initial conditions",
        )
        .def(
            "refine_fraction",
            Ty::Real,
            0.0,
            "The fraction of elements or error to refine. Should be between 0 and 1.",
        )
        .def(
            "coarsen_fraction",
            Ty::Real,
            0.0,
            "The fraction of elements or error to coarsen. Should be between 0 and 1.",
        )
        .def(
            "error_estimator",
            Ty::Enum("KellyErrorEstimator LaplacianErrorEstimator PatchRecoveryErrorEstimator"),
            "KellyErrorEstimator",
            "The class name of the error estimator you want to use.",
        )
        .def(
            "print_changed_info",
            Ty::Bool,
            false,
            "Determines whether information about the mesh is printed when adaptivity occurs",
        )
        .def(
            "weight_names",
            Ty::Strs,
            "",
            "List of names of variables that will be associated with weight_values",
        )
        .def(
            "weight_values",
            Ty::Reals,
            "",
            "List of values between 0 and 1 to weight the associated weight_names error by",
        )
        // upstream reads it nowhere
        .ignored(&["show_initial_progress"])
}

/// The block as written.
pub(crate) struct Given {
    p: InputParameters,
    /// The block belongs to the executioner.
    classic: bool,
    pub indicators: Vec<Item>,
    pub markers: Vec<Item>,
}

pub(crate) fn read(r: &Reader) -> Result<Option<Given>> {
    let executioner = r.root.find("Executioner");
    let inner = match executioner {
        Some(e) => r.active(e)?.into_iter().find(|b| b.name() == "Adaptivity"),
        None => None,
    };
    let block = match (r.root.find("Adaptivity"), inner) {
        (None, None) => return Ok(None),
        (Some(b), None) => b,
        (Some(_), Some(b)) => {
            let text = "[Adaptivity] together with [Executioner/Adaptivity] is not ported yet";
            return Err(Error::not_ported(text).at(&b.loc));
        }
        (None, Some(b)) => {
            let p = r.block(estimates(), b, "Executioner/Adaptivity")?;
            let kind = p.option("error_estimator")?;
            if kind != "KELLYERRORESTIMATOR" {
                let text = format!("the error estimator {kind} is not ported yet");
                return Err(Error::not_ported(text).at(p.loc_of("error_estimator")));
            }
            return Ok(Some(Given {
                p,
                classic: true,
                indicators: Vec::new(),
                markers: Vec::new(),
            }));
        }
    };
    let mut out = Given {
        p: r.block(schema(), block, "Adaptivity")?,
        classic: false,
        indicators: Vec::new(),
        markers: Vec::new(),
    };
    for s in r.active(block)? {
        let (list, base) = match s.name() {
            "Indicators" => (&mut out.indicators, Base::Indicator),
            "Markers" => (&mut out.markers, Base::Marker),
            n => {
                let text = format!("section '[Adaptivity/{n}]' does not have an associated Action");
                return Err(Error::input(text).at(&s.loc));
            }
        };
        let system = format!("Adaptivity/{}", s.name());
        for b in r.active(s)? {
            let path = format!("{system}/{}", b.name());
            let class = b.str("type").ok_or_else(|| {
                Error::input(format!("missing required parameter '{path}/type'")).at(&b.loc)
            })?;
            list.push(r.item(b, &path, &class, &system, &[base])?);
        }
    }
    let enabled = |i: &Item| i.p.bool("enable").unwrap_or(true);
    out.indicators.retain(enabled);
    out.markers.retain(enabled);
    Ok(Some(out))
}

/// Names under which controls find `enable`, and its value.
pub(crate) fn tags(g: &Given) -> Result<(Vec<String>, bool)> {
    let own = if g.classic { "Executioner" } else { "" };
    let all =
        g.p.strs("control_tags")
            .into_iter()
            .chain([own.to_string()]);
    Ok((all.collect(), g.p.bool("enable")?))
}

/// The auxiliary variables that hold the values.
pub(crate) fn variables(g: &Given, mesh: &Mesh) -> Result<Vec<VarSpec>> {
    let of = |i: &Item| {
        let blocks = mesh.resolve_blocks(&i.p.strs("block"));
        Ok(VarSpec {
            name: i.p.name.clone(),
            fe: FeType {
                family: Family::Monomial,
                order: 0,
            },
            blocks: match i.p.is_set("block") {
                true => Some(blocks.map_err(|e| e.at(i.p.loc_of("block")))?),
                false => None,
            },
            vector: false,
            dual: false,
            scaling: 1.0,
        })
    };
    g.indicators.iter().chain(&g.markers).map(of).collect()
}

/// Variables that name the outputs they appear in.
pub(crate) fn outputs(g: &Given) -> impl Iterator<Item = (String, Vec<String>)> + '_ {
    let all = g.indicators.iter().chain(&g.markers);
    all.filter(|i| i.p.is_set("outputs"))
        .map(|i| (i.p.name.clone(), i.p.strs("outputs")))
}

type Terms = (Vec<IndicatorTerm>, Vec<MarkerTerm>);

impl Objects {
    /// Builds the indicators and markers.
    pub(crate) fn estimators(
        &self,
        set: &Setting,
        env: &mut Env,
        aux: &[VarSpec],
        requests: &mut Vec<Request>,
    ) -> Result<Terms> {
        let own = |i: &Item| aux.iter().position(|a| a.name == i.p.name);
        let mut indicators = Vec::new();
        for i in &self.indicators {
            let mut b = Build::new(&i.p, env);
            let (Builder::Indicator(make), Some(var)) = (i.class.build, own(i)) else {
                return Err(wrong(i));
            };
            let obj = make(&mut b)?;
            let blocks = object_blocks(&i.p, set.mesh, &aux[var])?;
            check_coupled(&b, &blocks, set.solution, aux)?;
            requests.push(Request::new(&b, &blocks, None));
            indicators.push(IndicatorTerm {
                name: i.p.name.clone(),
                obj,
                var,
                blocks,
                moved: i.p.bool("use_displaced_mesh")?,
            });
        }
        let mut markers = Vec::new();
        for i in &self.markers {
            let mut b = Build::new(&i.p, env);
            let (Builder::Marker(make), Some(var)) = (i.class.build, own(i)) else {
                return Err(wrong(i));
            };
            let obj = make(&mut b)?;
            let blocks = object_blocks(&i.p, set.mesh, &aux[var])?;
            check_coupled(&b, &blocks, set.solution, aux)?;
            requests.push(Request::new(&b, &blocks, None));
            if let Marker::Tolerance { error, .. } | Marker::Fraction { error, .. } = &obj
                && let Coupled::Aux(v) = *error
                && let Some(on) = &aux[v].blocks
                && !blocks.iter().all(|b| on.contains(b))
            {
                env.warnings.push("The block restriction of the marker is larger than the block restriction of its indicator. Blocks on which the indicator is not active will not be marked, and therefore will not be refined or coarsened".into());
            }
            markers.push(MarkerTerm {
                name: i.p.name.clone(),
                obj,
                var,
                blocks,
            });
        }
        let needs: Vec<Vec<usize>> = (markers.iter())
            .map(|m| {
                let of = m.obj.reads();
                (0..markers.len())
                    .filter(|&k| of.contains(&Coupled::Aux(markers[k].var)))
                    .collect()
            })
            .collect();
        let order = graph::order("Markers", &located(&self.markers), &needs)?;
        let mut all: Vec<Option<MarkerTerm>> = markers.into_iter().map(Some).collect();
        let markers = order.into_iter().filter_map(|k| all[k].take()).collect();
        Ok((indicators, markers))
    }
}

/// When the mesh changes.
pub(crate) fn schedule(g: &Given, forest: Forest, solution: &[VarSpec]) -> Result<Adaptivity> {
    let p = &g.p;
    let marker = |name: &str| -> Result<Option<String>> {
        if !p.is_set(name) {
            return Ok(None);
        }
        let m = p.str(name)?;
        if !g.markers.iter().any(|i| i.p.name == m) {
            let text = format_args!("Unknown variable: Unable to locate the marker '{m}'");
            return Err(p.err(name, text));
        }
        Ok(Some(m))
    };
    let mut a = Adaptivity::new(forest);
    a.steps = p.uint("steps")?;
    a.interval = p.uint("interval")?;
    a.cycles = p.uint("cycles_per_step")?;
    a.recompute = p.bool("recompute_markers_during_cycles")?;
    a.times = [p.real("start_time")?, p.real("stop_time")?];
    a.enable = p.bool("enable")?;
    a.max_level = p.uint("max_h_level")?;
    if g.classic {
        a.initial_steps = p.uint("initial_adaptivity")?;
        let (names, values) = (p.strs("weight_names"), p.reals("weight_values")?);
        let mut weights = vec![if names.is_empty() { 1.0 } else { 0.0 }; solution.len()];
        if !names.is_empty() && names.len() != values.len() {
            return Err(Error::input(
                "Number of weight_names must be equal to number of weight_values in Execution/Adaptivity",
            ));
        }
        for (n, x) in names.iter().zip(&values) {
            let of = solution.iter().position(|v| v.name == *n);
            let text = format_args!("Unknown variable '{n}'");
            weights[of.ok_or_else(|| p.err("weight_names", text))?] = *x;
        }
        for (v, w) in solution.iter().zip(&mut weights) {
            if v.fe.is_scalar() {
                *w = 0.0;
            }
        }
        a.estimate = Some(Estimate {
            weights,
            refine: p.real("refine_fraction")?,
            coarsen: p.real("coarsen_fraction")?,
            print: p.bool("print_changed_info")?,
        });
        return Ok(a);
    }
    a.initial_steps = p.uint("initial_steps")?;
    a.marker = marker("marker")?;
    a.initial_marker = marker("initial_marker")?;
    Ok(a)
}

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! `[Controls]`: objects that change parameters of other objects during the run. Ported from
//! `framework/src/controls`, `InputParameterWarehouse.C`, `MooseObjectName.C` and
//! `ControlOutput.C`.
//!
//! MOOSE objects hold references to their parameters, so that a control may write to them.
//! Here a change builds the terms of the problem again from the changed parameters, which
//! keeps the objects immutable and the assembly free of indirections.

use crate::chain::{self, Link};
use crate::objects::{Objects, Setting};
use crate::{Env, Item, Reader, VarSpec};
use mrs_core::{Error, Loc, Result};
use mrs_exec::{Exec, Executioner, Format, Problem, Rebuilt, Steer};
use mrs_mesh::Mesh;
use mrs_objects::{Base, Build, EXEC, Field, FunctionRef, PpRef};
use mrs_params::{InputParameters, Ty, unknown_object};
use std::collections::BTreeMap;
use std::sync::Arc;

pub(crate) const CLASSES: [&str; 7] = [
    "BoolFunctionControl",
    "ConditionalFunctionEnableControl",
    "PIDTransientControl",
    "RealFunctionControl",
    "RealVectorFunctionControl",
    "TestControl",
    "TimePeriod",
];

const PARAMETER: &str = "The input parameter(s) to control. Specify a single parameter name and all parameters in all objects matching the name will be updated";

pub(crate) fn schema(class: &str) -> Option<InputParameters> {
    let every = InputParameters::new()
        .def(
            "enable",
            Ty::Bool,
            true,
            "Set the enabled status of the MooseObject.",
        )
        .def(
            "execute_on",
            Ty::Multi(EXEC),
            "INITIAL TIMESTEP_END",
            "When this object is executed.",
        )
        .opt(
            "depends_on",
            Ty::Strs,
            "The Controls that this control relies upon (i.e. must execute before this one)",
        )
        .only(&[("implicit", "true")])
        .ignored(&["control_tags"]);
    if let Some(p) = chain::schema(class, every.clone()) {
        return Some(p);
    }
    let p = every;
    let enable = |p: InputParameters| {
        p.opt("disable_objects", Ty::Strs, "A list of object tags to disable.")
            .opt("enable_objects", Ty::Strs, "A list of object tags to enable.")
            .def("reverse_on_false", Ty::Bool, true, "When true, the disable/enable lists are set to opposite values when the specified condition is false.")
    };
    Some(match class {
        "BoolFunctionControl" | "RealFunctionControl" | "RealVectorFunctionControl" => p
            .req(
                "function",
                Ty::Str,
                "The function to use for controlling the specified parameter.",
            )
            .req("parameter", Ty::Str, PARAMETER),
        "ConditionalFunctionEnableControl" => enable(p).req(
            "conditional_function",
            Ty::Str,
            "The function to give a true or false value",
        ),
        "TimePeriod" => enable(p)
            .opt(
                "start_time",
                Ty::Reals,
                "The time at which the objects are to be enabled/disabled.",
            )
            .opt(
                "end_time",
                Ty::Reals,
                "The time at which the objects are to be enable/disabled.",
            )
            .def(
                "set_sync_times",
                Ty::Bool,
                false,
                "Set the start and end time as execute sync times.",
            ),
        "TestControl" => p
            .req("test_type", Ty::Enum("real variable point tid_warehouse_error disable_executioner connection alias mult execflag_error"), "Indicates the type of test to perform")
            .opt("parameter", Ty::Str, PARAMETER),
        "PIDTransientControl" => p
            .req("postprocessor", Ty::Str, "The postprocessor to watch for controlling the specified parameter.")
            .req("target", Ty::Str, "The target value 1D time function for the postprocessor")
            .req("K_integral", Ty::Real, "The coefficient multiplying the integral term")
            .req("K_proportional", Ty::Real, "The coefficient multiplying the difference term")
            .req("K_derivative", Ty::Real, "The coefficient multiplying the derivative term")
            .opt("parameter", Ty::Str, PARAMETER)
            .opt("parameter_pp", Ty::Str, "The postprocessor to control. Should be accessed by reference by the objects depending on its value.")
            .def("start_time", Ty::Real, -f64::MAX, "The time to start the PID controller at")
            .def("stop_time", Ty::Real, f64::MAX, "The time to stop the PID controller at")
            .def("reset_every_timestep", Ty::Bool, false, "Reset the PID integral when changing timestep, for coupling iterations within a timestep")
            .def("reset_integral_windup", Ty::Bool, true, "Reset the PID integral when the error crosses zero and the integral is larger than the error.")
            .def("maximum_output_value", Ty::Real, f64::MAX, "Can be used to limit the maximum value output by the PID controller.")
            .def("minimum_output_value", Ty::Real, -f64::MAX, "Can be used to limit the minimum value output by the PID controller.")
            .def("maximum_change_rate", Ty::Real, f64::MAX, "Can be used to limit the absolute rate of change per second of value output by the PID controller.")
            .range("maximum_change_rate", "maximum_change_rate>0"),
        _ => return None,
    })
}

/// Name of an object, `tag::name` or `tag/name`, or of one of its parameters; `*` stands for
/// anything.
#[derive(Clone, Debug, PartialEq, Eq)]
struct Name {
    tag: String,
    separator: &'static str,
    object: String,
    parameter: String,
}
impl Name {
    /// `MooseObjectName`
    fn object(text: &str) -> Result<Self> {
        let (tag, separator, object) = if let Some((t, o)) = text.split_once("::") {
            (t, "::", o)
        } else if let Some((t, o)) = text.rsplit_once('/') {
            (t, "/", o)
        } else {
            ("", "::", text)
        };
        for (what, part) in [("name", object), ("tag", tag)] {
            if part.is_empty() {
                return Err(Error::input(format!(
                    "The supplied {what} cannot be empty, to allow for any {what} to be supplied use the '*' character."
                )));
            }
        }
        Ok(Self {
            tag: tag.into(),
            separator,
            object: object.into(),
            parameter: String::new(),
        })
    }
    /// `MooseObjectParameterName`
    fn parameter(text: &str) -> Self {
        let (mut tag, separator, rest) = match text.split_once("::") {
            Some((t, r)) => (t, "::", r),
            None => ("", "/", text),
        };
        let (path, parameter) = rest.rsplit_once('/').unwrap_or(("", rest));
        let object = match path.rsplit_once('/') {
            Some((t, o)) => {
                tag = t;
                o
            }
            None => path,
        };
        Self {
            tag: tag.into(),
            separator,
            object: object.into(),
            parameter: parameter.into(),
        }
    }
    fn of(self, parameter: &str) -> Self {
        Self {
            parameter: parameter.into(),
            ..self
        }
    }
    fn matches(&self, o: &Self) -> bool {
        let same = |a: &str, b: &str| a == b || a == "*" || b == "*";
        same(&self.object, &o.object)
            && same(&self.tag, &o.tag)
            && same(&self.parameter, &o.parameter)
    }
}
impl std::fmt::Display for Name {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        match (self.tag.is_empty(), self.object.is_empty()) {
            (true, true) => write!(f, "{}", self.parameter),
            (true, false) => write!(f, "{}/{}", self.object, self.parameter),
            (false, true) => write!(f, "{}{}{}", self.tag, self.separator, self.parameter),
            (false, false) => write!(
                f,
                "{}{}{}/{}",
                self.tag, self.separator, self.object, self.parameter
            ),
        }
    }
}

/// Name under which MOOSE registers the kind of an object.
fn base_name(i: &Item) -> &'static str {
    match (i.class.base, i.class.field) {
        (Base::Kernel, Field::Vector) => "VectorKernel",
        (Base::Kernel, Field::Array) => "ArrayKernel",
        (Base::NodalKernel, Field::Array) => "ArrayNodalKernel",
        (Base::AuxKernel, Field::Vector) => "VectorAuxKernel",
        (Base::AuxKernel, Field::Array) => "ArrayAuxKernel",
        (Base::DiracKernel, Field::Vector) => "VectorDiracKernel",
        (Base::InterfaceKernel, Field::Vector) => "VectorInterfaceKernel",
        (Base::IntegratedBc | Base::NodalBc, _) => "BoundaryCondition",
        (Base::Material | Base::InterfaceMaterial, _) => "MaterialBase",
        (b, _) => b.name(),
    }
}

/// Where the value of a parameter is.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Slot {
    /// List of [`Objects::lists`], object, and the parameter by its name.
    Object(usize, usize, &'static str),
    /// `Problem/solve`
    Solve,
    /// `enable` of a transfer
    Transfer(usize),
    /// `Adaptivity/enable`
    Adaptivity,
}

/// A parameter that controls may change, under one of its names.
struct Entry {
    name: Name,
    /// Its value, followed by those that are connected to it.
    slots: Vec<Slot>,
    /// Changed since the last report.
    changed: bool,
}

#[derive(Clone, Debug, PartialEq)]
enum Value {
    Real(f64),
    Bool(bool),
    Point([f64; 3]),
    Reals(Vec<f64>),
}
impl Value {
    fn text(&self) -> String {
        let list = |v: &[f64]| v.iter().map(|x| format!("{x:?} ")).collect();
        match self {
            Self::Real(x) => format!("{x:?}"),
            Self::Bool(b) => b.to_string(),
            Self::Point(p) => list(p),
            Self::Reals(v) => list(v),
        }
    }
    fn fits(&self, ty: Ty) -> bool {
        match self {
            Self::Real(_) => ty == Ty::Real,
            Self::Bool(_) => ty == Ty::Bool,
            Self::Point(_) => ty == Ty::Point,
            Self::Reals(_) => ty == Ty::Reals,
        }
    }
}

/// C++ name of a type, for messages.
fn type_name(ty: Ty) -> &'static str {
    match ty {
        Ty::Real => "double",
        Ty::Int => "int",
        Ty::Uint => "unsigned int",
        Ty::Bool => "bool",
        Ty::Point => "libMesh::Point",
        Ty::Reals => "std::vector<double>",
        _ => "std::string",
    }
}

/// The controller that `PIDTransientControl` keeps between steps.
#[derive(Clone, Debug)]
struct Pid {
    current: PpRef,
    /// Slot of the postprocessor that is controlled, if it is one.
    slot: Option<usize>,
    /// Integral, proportional and derivative coefficients.
    k: [f64; 3],
    active: [f64; 2],
    reset_every_timestep: bool,
    reset_windup: bool,
    limits: [f64; 2],
    rate: f64,
    integral: f64,
    integral_old: f64,
    value: f64,
    value_old: f64,
    step: Option<usize>,
    old_delta: f64,
    /// Error at the first run in this step, and the one before it.
    delta_begin: f64,
    old_delta_begin: f64,
}

enum Action {
    /// Writes the function to a parameter as a number, a truth value or all components.
    Real,
    Bool,
    Vector,
    /// Enables and disables objects while a condition holds.
    Enable(Vec<Name>, Vec<Name>, Condition),
    Pid(Box<Pid>),
    Point,
    Connection,
    Alias,
    Mult,
    Nothing,
    /// A chained control, and the position of its first value.
    Chain(Box<Link>, usize),
}
enum Condition {
    Function,
    /// Start and end for every object of either list.
    Periods(Vec<[f64; 2]>),
}

struct Control {
    name: String,
    params: InputParameters,
    on: Exec,
    /// Parameter that names the function it evaluates.
    function: Option<(&'static str, FunctionRef)>,
    depends_on: Vec<String>,
    /// Positions of the values that it declares and reads.
    declares: std::ops::Range<usize>,
    reads: Vec<usize>,
    parameter: Option<Name>,
    action: Action,
}

/// What the objects of the problem are built from, before any was built.
pub(crate) struct Start {
    pub env: Env,
    pub aux: Vec<VarSpec>,
    pub solution: Vec<VarSpec>,
    pub mesh: Arc<Mesh>,
    pub outputs: Vec<(String, Format)>,
    pub everything: Option<Vec<String>>,
    /// Parameters of the controls, from [`inputs`].
    pub controls: Vec<InputParameters>,
    /// Prints the values that chained controls pass on.
    pub show_chain: bool,
    pub numerics: crate::Numerics,
    /// Periodic boundaries.
    pub wraps: Vec<mrs_mesh::Wrap>,
    /// Names by which controls know `[Adaptivity]`, if there is one that is enabled or not.
    pub adaptive: Option<(Vec<String>, bool)>,
    /// Names of the transfers, and whether they run.
    pub transfers: Vec<(String, bool)>,
}

/// Runs the controls of a problem.
pub(crate) struct Controller {
    objects: Objects,
    start: Start,
    functions: BTreeMap<String, FunctionRef>,
    entries: Vec<Entry>,
    controls: Vec<Control>,
    solve: bool,
    error_on_warning: bool,
    /// Lists with an object that changed.
    stale: Vec<usize>,
}

const ALIAS: &str = "this/is/alias";

/// Reads `[Controls]` and lists what can be controlled.
pub(crate) fn read(
    objects: Objects,
    mut start: Start,
    env: &mut Env,
    ex: &mut Executioner,
    (solve, error_on_warning): (bool, bool),
) -> Result<Controller> {
    let mut objects = objects;
    objects.activate();
    let controls = std::mem::take(&mut start.controls);
    let mut c = Controller {
        entries: entries(&objects, &start),
        functions: env.functions.clone(),
        objects,
        start,
        controls: Vec::new(),
        solve,
        error_on_warning,
        stale: Vec::new(),
    };
    for p in controls {
        c.add(p, env, ex)?;
    }
    Ok(c)
}

/// Parameters of the enabled controls of the input file.
pub(crate) fn inputs(r: &Reader) -> Result<Vec<InputParameters>> {
    let mut out = Vec::new();
    let is = |s: &&mrs_hit::Node| ["Controls", "ChainControls"].contains(&s.name());
    for block in r.root.sections().filter(is) {
        for b in r.active(block)? {
            let path = format!("{}/{}", block.name(), b.name());
            let class = b.str("type").ok_or_else(|| {
                Error::input(format!("missing required parameter '{path}/type'")).at(&b.loc)
            })?;
            let known = chain::CLASSES.contains(&&*class) == (block.name() == "ChainControls");
            let mut p = (schema(&class).filter(|_| known))
                .ok_or_else(|| unknown_object(&class, block.name(), &b.loc))?;
            p.class = class;
            r.read(&mut p, b, &path)?;
            if p.bool("enable")? {
                out.push(p);
            }
        }
    }
    Ok(out)
}

/// Every controllable parameter under the name of its kind and under its tags.
fn entries(objects: &Objects, start: &Start) -> Vec<Entry> {
    let mut out = Vec::new();
    for (l, list) in objects.lists().into_iter().enumerate() {
        for (k, i) in list.iter().enumerate() {
            let mut tags = vec![(base_name(i).to_string(), "::")];
            tags.extend(i.p.strs("control_tags").into_iter().map(|t| (t, "/")));
            if let Some((parent, _)) = i.p.path.rsplit_once('/') {
                tags.push((parent.to_string(), "/"));
            }
            for (tag, separator) in tags {
                for param in i.p.controllables() {
                    out.push(Entry {
                        name: Name {
                            tag: tag.clone(),
                            separator,
                            object: i.p.name.clone(),
                            parameter: param.into(),
                        },
                        slots: vec![Slot::Object(l, k, param)],
                        changed: false,
                    });
                }
            }
        }
    }
    for tag in start.adaptive.iter().flat_map(|a| &a.0) {
        out.push(Entry {
            name: Name {
                tag: tag.clone(),
                separator: "/",
                object: "Adaptivity".into(),
                parameter: "enable".into(),
            },
            slots: vec![Slot::Adaptivity],
            changed: false,
        });
    }
    for (k, (name, _)) in start.transfers.iter().enumerate() {
        for (tag, separator) in [("Transfer", "::"), ("Transfers", "/")] {
            out.push(Entry {
                name: Name {
                    tag: tag.into(),
                    separator,
                    object: name.clone(),
                    parameter: "enable".into(),
                },
                slots: vec![Slot::Transfer(k)],
                changed: false,
            });
        }
    }
    out.push(Entry {
        name: Name {
            tag: "Problem".into(),
            separator: "::",
            object: "MOOSE Problem".into(),
            parameter: "solve".into(),
        },
        slots: vec![Slot::Solve],
        changed: false,
    });
    out
}

/// `TimePeriodBase::setupTimes`: one period for every object of the longer list.
fn periods(p: &InputParameters, ex: &mut Executioner) -> Result<Condition> {
    let Executioner::Transient(x) = ex else {
        return Err(p.obj_err("TimePeriodBase objects only operate on transient problems."));
    };
    let mut start = vec![x.start];
    if p.is_set("start_time") {
        start = p.reals("start_time")?;
    }
    let mut end = vec![f64::MAX; start.len()];
    if p.is_set("end_time") {
        end = p.reals("end_time")?;
    }
    if start.len() != end.len() {
        return Err(p.obj_err("The end time and start time vectors must be the same length."));
    }
    let lists = ["enable_objects", "disable_objects"].map(|l| p.strs(l).len());
    if end.len() == 1 {
        let n = lists[0].max(lists[1]);
        (start, end) = (vec![start[0]; n], vec![end[0]; n]);
    } else if !lists.contains(&end.len()) {
        return Err(p.obj_err("The start/end time input must be a scalar or the same length as the enable/disable lists."));
    } else if lists.iter().any(|&n| n > end.len()) {
        // MOOSE reads past the end of the times here
        return Err(p.obj_err("a time is missing for some objects of the longer list"));
    }
    if start.iter().zip(&end).any(|(a, b)| a >= b) {
        return Err(p.obj_err("The start time(s) must be less than the end time(s)."));
    }
    if p.bool("set_sync_times")? {
        x.sync_times.extend(start.iter().chain(&end));
        x.sync_times.sort_by(f64::total_cmp);
        x.sync_times.dedup();
    }
    Ok(Condition::Periods(
        start.into_iter().zip(end).map(|(a, b)| [a, b]).collect(),
    ))
}

fn pid(p: &InputParameters, b: &mut Build, ex: &Executioner) -> Result<Pid> {
    if !matches!(ex, Executioner::Transient(_)) {
        return Err(p.obj_err("PIDTransientControl is only meant to be used when the problem is transient, for example with a Transient Executioner. Support for Steady Executioner can be added in the future, however certain parameters are currently not well defined for use with Picard iterations."));
    }
    let reset_every_timestep = p.bool("reset_every_timestep")?;
    let slot = match (p.is_set("parameter"), p.is_set("parameter_pp")) {
        (true, true) => return Err(p.err("parameter_pp", "Either a controllable parameter or a postprocessor to control should be specified, not both.")),
        (false, false) => return Err(p.obj_err("A parameter or a postprocessor to control should be specified.")),
        (true, _) if reset_every_timestep => return Err(p.err("reset_every_timestep", "Resetting the PID every time step is only supported using controlled postprocessors")),
        (true, _) => None,
        _ => match b.pp("parameter_pp")? {
            PpRef::Slot(i) => Some(i),
            PpRef::Const(_) => return Err(p.err("parameter_pp", "the name of a postprocessor is needed here, not a number")),
        },
    };
    let limits = [
        p.real("minimum_output_value")?,
        p.real("maximum_output_value")?,
    ];
    if limits[1] <= limits[0] {
        return Err(p.obj_err("The parameters maximum_output_value and minimum_output_value are inconsistent. The value of maximum_output_value should be greater than the value of minimum_output_value."));
    }
    Ok(Pid {
        current: b.pp("postprocessor")?,
        slot,
        k: [
            p.real("K_integral")?,
            p.real("K_proportional")?,
            p.real("K_derivative")?,
        ],
        active: [p.real("start_time")?, p.real("stop_time")?],
        reset_every_timestep,
        reset_windup: p.bool("reset_integral_windup")?,
        limits,
        rate: p.real("maximum_change_rate")?,
        integral: 0.0,
        integral_old: 0.0,
        value: 0.0,
        value_old: 0.0,
        step: None,
        old_delta: 0.0,
        delta_begin: 0.0,
        old_delta_begin: 0.0,
    })
}

impl Pid {
    /// `PIDTransientControl::execute`; there are no fixed point iterations, so every call
    /// starts from the values at the beginning of the step.
    fn update(&mut self, now: f64, target: f64, step: usize, dt: f64) {
        if self.step != Some(step) {
            if self.reset_every_timestep {
                self.integral = 0.0;
            }
            self.integral_old = self.integral;
            self.value_old = self.value;
            self.step = Some(step);
            self.delta_begin = now - target;
            self.old_delta_begin = self.old_delta;
        }
        self.integral = self.integral_old;
        self.value = self.value_old;
        let delta = self.delta_begin;
        self.old_delta = self.old_delta_begin;
        if self.reset_windup && delta * self.old_delta < 0.0 {
            self.integral = 0.0;
        }
        self.integral += delta * dt;
        self.value += self.k[0] * self.integral + self.k[1] * delta;
        if dt > 0.0 {
            self.value += self.k[2] * (delta - self.old_delta) / dt;
        }
        if self.rate != f64::MAX {
            let most = dt * self.rate;
            self.value = self
                .value
                .max(self.value_old - most)
                .min(self.value_old + most);
        }
        self.value = self.value.max(self.limits[0]).min(self.limits[1]);
        self.old_delta = delta;
    }
}

impl Controller {
    /// Names of the transfers that do not run.
    pub fn idle(&self) -> std::collections::BTreeSet<String> {
        let off = self.start.transfers.iter().filter(|t| !t.1);
        off.map(|t| t.0.clone()).collect()
    }

    /// The constructor of a control.
    fn add(&mut self, p: InputParameters, env: &mut Env, ex: &mut Executioner) -> Result<()> {
        let flags = p.strs("execute_on");
        let on = Exec::parse(&flags)
            .filter(|on| !on.has(Exec::LINEAR) && !on.has(Exec::NONLINEAR))
            .ok_or_else(|| {
                Error::not_ported(format!(
                    "controls that run on '{}' are not ported yet",
                    flags.join(" ")
                ))
                .at(p.loc_of("execute_on"))
            })?;
        let mut b = Build::new(&p, env);
        let class = p.class.clone();
        let parameter = p.get("parameter").map(Name::parameter);
        let lists = || -> Result<[Vec<Name>; 2]> {
            let of = |l: &str| -> Result<Vec<Name>> {
                let names = p.strs(l);
                let read = |n: &String| Name::object(n).map_err(|e| e.at(p.loc_of(l)));
                names.iter().map(|n| Ok(read(n)?.of("enable"))).collect()
            };
            Ok([of("enable_objects")?, of("disable_objects")?])
        };
        if p.declares("enable_objects")
            && p.strs("enable_objects").is_empty()
            && p.strs("disable_objects").is_empty()
        {
            return Err(p.obj_err("Either or both of the 'enable_objects' and 'disable_objects' parameters must be set."));
        }
        let mut function = None;
        for name in ["function", "conditional_function", "target"] {
            if p.declares(name) {
                function = Some((name, b.function(name)?));
            }
        }
        let mut reads = Vec::new();
        let action = match &*class {
            c if chain::CLASSES.contains(&c) => {
                let (link, own, of) = chain::build(&mut b)?;
                reads = of;
                Action::Chain(Box::new(link), own)
            }
            "RealFunctionControl" => Action::Real,
            "BoolFunctionControl" => Action::Bool,
            "RealVectorFunctionControl" => Action::Vector,
            "ConditionalFunctionEnableControl" => {
                let [on, off] = lists()?;
                Action::Enable(on, off, Condition::Function)
            }
            "TimePeriod" => {
                let when = periods(&p, ex)?;
                let [on, off] = lists()?;
                Action::Enable(on, off, when)
            }
            "PIDTransientControl" => Action::Pid(Box::new(pid(&p, &mut b, ex)?)),
            _ => match &*p.option("test_type")? {
                "POINT" => Action::Point,
                "CONNECTION" => Action::Connection,
                "ALIAS" => Action::Alias,
                "MULT" => Action::Mult,
                "REAL" | "DISABLE_EXECUTIONER" => Action::Nothing,
                t => {
                    return Err(Error::not_ported(format!(
                        "'test_type = {}' of 'TestControl' is not ported yet",
                        t.to_lowercase()
                    ))
                    .at(p.loc_of("test_type")));
                }
            },
        };
        let c = Control {
            name: p.name.clone(),
            on,
            function,
            depends_on: p.strs("depends_on"),
            declares: chain::owned(&p, env)?,
            reads,
            parameter,
            action,
            params: p,
        };
        match c.action {
            Action::Nothing => {
                let ty = match &*c.params.option("test_type")? {
                    "REAL" => Ty::Real,
                    _ => Ty::Bool,
                };
                self.get(&c, ty)?;
            }
            Action::Mult => {
                self.get(&c, Ty::Real)?;
            }
            Action::Connection => {
                self.connect("Kernels/diff/coef", "BCs/left/value", None)?;
            }
            Action::Alias => {
                self.connect("", "BCs/left/value", Some(ALIAS))?;
            }
            _ => {}
        }
        self.controls.push(c);
        Ok(())
    }

    /// `addControllableParameterConnection`, or `addControllableParameterAlias`: the second
    /// parameter follows the first, or a new name.
    fn connect(&mut self, primary: &str, secondary: &str, alias: Option<&str>) -> Result<()> {
        let missing = |what: &str, n: &str| {
            Error::input(format!(
                "Unable to locate {what} parameter with name {}",
                Name::parameter(n)
            ))
        };
        let other = Name::parameter(secondary);
        let more: Vec<Slot> = (self.entries.iter())
            .filter(|e| e.name.matches(&other))
            .flat_map(|e| e.slots.clone())
            .collect();
        if more.is_empty() {
            return Err(missing("secondary", secondary));
        }
        if let Some(a) = alias {
            self.entries.push(Entry {
                name: Name::parameter(a),
                slots: more,
                changed: false,
            });
            return Ok(());
        }
        let first = Name::parameter(primary);
        let mut found = false;
        for e in self.entries.iter_mut().filter(|e| e.name.matches(&first)) {
            e.slots.extend(&more);
            found = true;
        }
        match found {
            true => Ok(()),
            false => Err(missing("primary", primary)),
        }
    }

    /// Entries that carry a name.
    fn find(&self, by: &Control, name: &Name) -> Result<Vec<usize>> {
        let found: Vec<usize> = (self.entries.iter().enumerate())
            .filter(|(_, e)| e.name.matches(name))
            .map(|(k, _)| k)
            .collect();
        if !found.is_empty() {
            return Ok(found);
        }
        // parameters that MOOSE lets controls change in places that are not objects here
        let kept = [
            "Outputs",
            "Output",
            "TimeStepper",
            "Predictor",
            "MultiApp",
            "MultiApps",
            "Transfers",
        ];
        let others = [
            "apply",
            "cutback_factor",
            "cutback_factor_at_failure",
            "growth_factor",
            "cli_args",
        ];
        if kept.contains(&&*name.tag) || others.contains(&&*name.parameter) {
            return Err(Error::not_ported(format!(
                "control of the parameter '{name}' is not ported yet"
            ))
            .at(&by.params.loc));
        }
        Err(by.params.obj_err(format_args!(
            "The desired parameter '{name}' was not located for the '{}' object, it either does not exist or has not been declared as controllable.",
            by.name
        )))
    }

    fn target<'c>(&self, by: &'c Control) -> Result<&'c Name> {
        let lack = || by.params.err("parameter", "a parameter name is needed");
        by.parameter.as_ref().ok_or_else(lack)
    }

    /// Type and text of a value.
    fn look(&self, s: Slot) -> (Ty, String) {
        match s {
            Slot::Solve => (Ty::Bool, self.solve.to_string()),
            Slot::Transfer(k) => (Ty::Bool, self.start.transfers[k].1.to_string()),
            Slot::Adaptivity => {
                let on = self.start.adaptive.as_ref().is_some_and(|a| a.1);
                (Ty::Bool, on.to_string())
            }
            Slot::Object(l, k, n) => {
                let p = &self.objects.lists()[l][k].p;
                let ty = p.decls().iter().find(|d| d.name == n).map(|d| d.ty);
                let text = p.get(n).unwrap_or_default().trim().to_string();
                (ty.unwrap_or(Ty::Str), text)
            }
        }
    }

    /// `getControllableValue`: text of the first value under the name of `by`.
    fn get(&self, by: &Control, ty: Ty) -> Result<String> {
        let found = self.find(by, self.target(by)?)?;
        let mut all = Vec::new();
        for &k in &found {
            for &s in &self.entries[k].slots {
                let (is, text) = self.look(s);
                if is != ty {
                    return Err(by.params.obj_err(format_args!(
                        "Failed to get the '{}' parameter the supplied template argument must be of type '{}'.",
                        self.entries[k].name,
                        type_name(is)
                    )));
                }
                all.push(text);
            }
        }
        let number = |t: &String| t.parse::<f64>().ok();
        let differ =
            |t: &&String| **t != all[0] && (number(t) != number(&all[0]) || number(t).is_none());
        if all.iter().any(|t| differ(&t)) {
            let list: String = found.iter().map(|&k| self.dump(k, 0)).collect();
            crate::warn(
                &[format!(
                    "The following controlled parameters are being retrieved, but the values differ:\n{list}"
                )],
                self.error_on_warning,
            )?;
        }
        Ok(all.swap_remove(0))
    }

    /// `ControllableItem::dump`
    fn dump(&self, k: usize, indent: usize) -> String {
        let e = &self.entries[k];
        let line = |(i, &s): (usize, &Slot)| {
            let (ty, text) = self.look(s);
            let (name, indent) = match (i, s) {
                (0, _) => (e.name.to_string(), indent),
                (_, Slot::Object(l, k, n)) => (
                    format!("{}/{n}", self.objects.lists()[l][k].p.path),
                    indent + 2,
                ),
                (_, Slot::Solve) => ("Problem/solve".into(), indent + 2),
                (_, Slot::Adaptivity) => ("Adaptivity/enable".into(), indent + 2),
                (_, Slot::Transfer(k)) => (
                    format!("Transfers/{}/enable", self.start.transfers[k].0),
                    indent + 2,
                ),
            };
            format!("{:indent$}{name} = {text} <{}>\n", "", type_name(ty))
        };
        e.slots.iter().enumerate().map(line).collect()
    }

    /// `setControllableValue`
    fn set(&mut self, by: &Control, name: &Name, v: &Value) -> Result<()> {
        for k in self.find(by, name)? {
            self.entries[k].changed = true;
            for s in self.entries[k].slots.clone() {
                let (ty, old) = self.look(s);
                if !v.fits(ty) {
                    return Err(by.params.obj_err(format_args!(
                        "Failed to set the '{}' parameter the supplied template argument must be of type '{}'.",
                        self.entries[k].name,
                        type_name(ty)
                    )));
                }
                let text = v.text();
                match (s, v) {
                    (Slot::Solve, Value::Bool(b)) => self.solve = *b,
                    (Slot::Transfer(k), Value::Bool(b)) => self.start.transfers[k].1 = *b,
                    (Slot::Adaptivity, Value::Bool(b)) => {
                        self.start.adaptive.iter_mut().for_each(|a| a.1 = *b);
                    }
                    (Slot::Solve | Slot::Transfer(_) | Slot::Adaptivity, _) => {}
                    (Slot::Object(l, k, n), _) => {
                        let p = &mut self.objects.lists_mut()[l][k].p;
                        let loc = p.loc_of(n).clone();
                        p.set(n, &text, &loc)?;
                        if p.get(n).map(str::trim) != Some(&*old) {
                            self.stale.push(l);
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// Writes to the parameter that a control names.
    fn put(&mut self, c: &Control, v: &Value) -> Result<()> {
        let name = self.target(c)?.clone();
        self.set(c, &name, v)
    }

    /// `Control::execute`
    fn act(&mut self, c: &mut Control, p: &mut Problem) -> Result<()> {
        let ctx = p.fields.ctx();
        let (t, dt, step) = (ctx.t, ctx.dt, ctx.step);
        let f = c.function.as_ref().map(|f| f.1.value(&ctx, &[0.0; 3]));
        let f = f.unwrap_or(0.0);
        let mut action = std::mem::replace(&mut c.action, Action::Nothing);
        let done = (|| match &mut action {
            Action::Real => self.put(c, &Value::Real(f)),
            Action::Bool => self.put(c, &Value::Bool(f != 0.0)),
            Action::Vector => {
                let n = self.get(c, Ty::Reals)?.split_whitespace().count();
                self.put(c, &Value::Reals(vec![f; n]))
            }
            Action::Point => {
                let v = Value::Point([0.25, 0.25, 0.0]);
                self.put(c, &v)
            }
            Action::Connection => self.put(c, &Value::Real(0.2)),
            Action::Alias => self.set(c, &Name::parameter(ALIAS), &Value::Real(0.42)),
            Action::Mult => {
                let v: f64 = self.get(c, Ty::Real)?.parse().unwrap_or(f64::NAN);
                self.put(c, &Value::Real(v * 3.0))
            }
            Action::Nothing => Ok(()),
            Action::Chain(link, own) => {
                let v = chain::run(link, *own, &c.params, p)?;
                match (v, &**link) {
                    (Some(v), Link::Set(_, true)) => self.put(c, &Value::Bool(v != 0.0)),
                    (Some(v), _) => self.put(c, &Value::Real(v)),
                    _ => Ok(()),
                }
            }
            Action::Enable(on, off, when) => {
                const TOL: f64 = 1e-12;
                let reverse = c.params.bool("reverse_on_false")?;
                for (list, value) in [(on, true), (off, false)] {
                    for (i, name) in list.iter().enumerate() {
                        let met = match when {
                            Condition::Function => f != 0.0,
                            Condition::Periods(v) => t >= v[i][0] - TOL && t < v[i][1] - TOL,
                        };
                        if met || reverse {
                            self.set(c, name, &Value::Bool(value == met))?;
                        }
                    }
                }
                Ok(())
            }
            Action::Pid(x) => {
                if !(x.active[0]..x.active[1]).contains(&t) {
                    return Ok(());
                }
                x.value = match x.slot {
                    Some(i) => p.fields.pps[i],
                    None => self.get(c, Ty::Real)?.parse().unwrap_or(f64::NAN),
                };
                x.update(x.current.get(&p.fields.ctx()), f, step, dt);
                self.write(c, x, p)
            }
        })();
        c.action = action;
        done
    }

    /// Writes the value of a PID controller to what it controls.
    fn write(&mut self, c: &Control, x: &Pid, p: &mut Problem) -> Result<()> {
        if let Some(i) = x.slot {
            p.fields.pps[i] = x.value;
            return Ok(());
        }
        self.put(c, &Value::Real(x.value))
    }

    /// Builds the terms of the problem again if a parameter changed.
    fn apply(&mut self, p: &mut Problem) -> Result<()> {
        p.options.solve = self.solve;
        p.idle = self.idle();
        if let (Some(a), Some((_, on))) = (&mut p.adaptivity, &self.start.adaptive) {
            a.enable = *on;
        }
        let stale = std::mem::take(&mut self.stale);
        if stale.is_empty() {
            return Ok(());
        }
        let s = &self.start;
        let (mut env, mut aux) = (s.env.clone(), s.aux.clone());
        let functions = !stale.contains(&Objects::FUNCTIONS);
        let set = Setting {
            mesh: &s.mesh,
            solution: &s.solution,
            outputs: &s.outputs,
            everything: s.everything.as_deref(),
            print: [false; 2],
        };
        let old = functions.then(|| self.functions.clone());
        let mut made = self.objects.make(&set, old, &mut env, &mut aux)?;
        self.objects
            .drop_disabled(&mut made.physics, &mut made.aux, &mut made.pps)?;
        p.set_terms(made.physics, made.aux, made.pps)?;
        (p.indicators, p.markers) = (made.indicators, made.markers);
        (p.dampers, p.ties) = (made.dampers, made.ties);
        if !functions {
            self.functions.clone_from(&env.functions);
            for c in &mut self.controls {
                if let Some((n, f)) = &mut c.function {
                    *f = Build::new(&c.params, &mut env).function(n)?;
                }
            }
        }
        Ok(())
    }

    /// Controls that run on `flag`, each after those it depends on.
    fn order(&self, flag: Exec) -> Result<Vec<usize>> {
        let all: Vec<usize> = (0..self.controls.len())
            .filter(|&k| self.controls[k].on.has(flag))
            .collect();
        let mut needs = Vec::new();
        for &k in &all {
            let mut of = Vec::new();
            let c = &self.controls[k];
            let from = |i: &usize| {
                let by = self.controls.iter().find(|c| c.declares.contains(i));
                by.map(|c| c.name.clone())
            };
            let through: Vec<String> = c.reads.iter().filter_map(from).collect();
            for d in c.depends_on.iter().chain(&through) {
                let at = all.iter().position(|&j| self.controls[j].name == *d);
                of.push(at.ok_or_else(|| {
                    Error::input(format!("The Control \"{d}\" was not created, did you make a spelling mistake or forget to include it in your input file?"))
                })?);
            }
            needs.push(of);
        }
        let names: Vec<(String, Loc)> = (all.iter())
            .map(|&k| {
                let c = &self.controls[k];
                (c.name.clone(), c.params.loc.clone())
            })
            .collect();
        let order = crate::graph::order("Controls", &names, &needs)?;
        Ok(order.into_iter().map(|i| all[i]).collect())
    }
}

impl Steer for Controller {
    fn steer(&mut self, flag: Exec, p: &mut Problem) -> Result<()> {
        if self.start.show_chain && [Exec::INITIAL, Exec::TIMESTEP_BEGIN].contains(&flag) {
            p.say(chain::map(&self.start.env, &p.fields.chain).trim_end());
        }
        for k in self.order(flag)? {
            let mut controls = std::mem::take(&mut self.controls);
            let done = self.act(&mut controls[k], p);
            self.controls = controls;
            done?;
        }
        self.apply(p)
    }

    fn activate(&mut self, p: &mut Problem) -> Result<()> {
        if self.objects.activate() {
            self.stale.push(Objects::DAMPERS);
        }
        self.apply(p)
    }

    /// `PIDTransientControl::timestepSetup`
    fn retry(&mut self, p: &mut Problem) -> Result<()> {
        let mut controls = std::mem::take(&mut self.controls);
        let mut done = Ok(());
        for c in controls.iter_mut().filter(|c| c.on.has(Exec::TIMESTEP_END)) {
            let mut action = std::mem::replace(&mut c.action, Action::Nothing);
            if let (Action::Pid(x), true) = (&mut action, done.is_ok()) {
                x.integral = x.integral_old;
                x.value = x.value_old;
                x.old_delta = x.old_delta_begin;
                done = self.write(c, x, p);
            }
            c.action = action;
        }
        self.controls = controls;
        done?;
        self.apply(p)
    }

    fn rebuild(&mut self, mesh: Arc<Mesh>, _: &Problem) -> Result<Rebuilt> {
        crate::describe_mesh(&mut self.start.env, &mesh);
        self.start.mesh = mesh;
        let s = &self.start;
        let (mut env, mut aux) = (s.env.clone(), s.aux.clone());
        let set = Setting {
            mesh: &s.mesh,
            solution: &s.solution,
            outputs: &s.outputs,
            everything: s.everything.as_deref(),
            print: [false; 2],
        };
        let functions = Some(self.functions.clone());
        let mut made = self.objects.make(&set, functions, &mut env, &mut aux)?;
        self.objects
            .drop_disabled(&mut made.physics, &mut made.aux, &mut made.pps)?;
        let ties = crate::periodic::ties(&s.wraps, &s.mesh, s.solution.len())?;
        let mut asm = crate::assembler(
            &s.mesh,
            &s.solution,
            aux,
            &ties,
            &env,
            &made.physics,
            s.numerics,
        )?;
        asm.locate_points(&made.physics.points, None)?;
        Ok(Rebuilt {
            asm,
            functors: crate::functors_of(&env),
            divisions: env.divisions,
            physics: made.physics,
            aux: made.aux,
            pps: made.pps,
            pp_order: made.pp_order,
            ics: made.ics,
            dampers: made.dampers,
            ties: made.ties,
            saves: made.saves,
            indicators: made.indicators,
            markers: made.markers,
        })
    }

    /// `ControlOutput`
    fn report(&mut self, flag: Exec, clear: bool, objects: bool) -> String {
        let mut out = String::new();
        if flag == Exec::INITIAL {
            out += "Controls:\n";
            for i in self.objects.lists().into_iter().flatten() {
                let names = i.p.controllables();
                if names.is_empty() {
                    continue;
                }
                out += &format!(
                    "  {}\n    Name(s): {}::{} {} \n",
                    i.p.name,
                    base_name(i),
                    i.p.name,
                    i.p.path
                );
                let parent = i.p.path.rsplit_once('/').map_or("", |p| p.0);
                let tags = [parent.to_string(), i.p.strs("control_tags").join(" ")].join(" ");
                out += &format!("    Tag(s): {} \n", tags.trim());
                out += "    Parameter(s):\n";
                for n in names {
                    let ty = i.p.decls().iter().find(|d| d.name == n).map(|d| d.ty);
                    out += &format!("      {n:<33}{}\n", type_name(ty.unwrap_or(Ty::Str)));
                }
            }
            out += "\n";
        } else {
            let changed: Vec<usize> = (0..self.entries.len())
                .filter(|&k| self.entries[k].changed)
                .collect();
            if !changed.is_empty() {
                let list: String = changed.iter().map(|&k| self.dump(k, 4)).collect();
                out += &format!("\nActive Controls:\n{list}\n");
            }
            if clear {
                self.entries.iter_mut().for_each(|e| e.changed = false);
            }
        }
        if objects {
            out += "Active Objects:\n  Problem::MOOSE Problem\n";
            for i in self.objects.lists().into_iter().flatten() {
                if i.p.bool("enable").unwrap_or(true) {
                    out += &format!("  {}::{}\n    {}\n", base_name(i), i.p.name, i.p.path);
                }
            }
        }
        out
    }
}

/// Error about an object whose removal during the run is not ported.
pub(crate) fn cannot_disable(i: &Item) -> Error {
    Error::not_ported(format!(
        "objects of class '{}' cannot be disabled during a run yet",
        i.p.class
    ))
    .at(&i.p.loc)
}

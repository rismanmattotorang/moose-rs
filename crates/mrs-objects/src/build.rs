// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Construction of objects from parameters, and the registry of ported classes.

use crate::functions::{Constant, FunctionRef, inline_function};
use crate::postprocessors::{Postprocessor, PpRef};
use crate::{Aux, Coupled, Ic, MaterialObj, NodalObj, Prop, WeakObj};
use mrs_core::{Error, Result};
use mrs_params::{InputParameters, Ty};
use std::collections::BTreeMap;
use std::sync::Arc;

/// System an object belongs to; decides the input block and the common parameters.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Base {
    Kernel,
    IntegratedBc,
    NodalBc,
    Function,
    Material,
    Ic,
    AuxKernel,
    Postprocessor,
}

/// Names and storage of material properties.
#[derive(Clone, Debug, Default)]
pub struct Props {
    /// name -> (offset, number of components)
    pub slots: BTreeMap<String, (usize, usize)>,
    pub n: usize,
}

impl Props {
    fn slot(&mut self, name: &str, size: usize) -> Result<usize> {
        let next = self.n;
        let e = self.slots.entry(name.to_string()).or_insert((next, size));
        if e.1 != size {
            return Err(Error::input(format!(
                "material property '{name}' is used with {size} and with {} components",
                e.1
            )));
        }
        self.n = self.n.max(e.0 + size);
        Ok(e.0)
    }
}

/// Names that objects may refer to.
#[derive(Default)]
pub struct Env {
    pub solution: Vec<String>,
    pub aux: Vec<String>,
    pub functions: BTreeMap<String, FunctionRef>,
    /// Postprocessor names; the position is the slot of the value.
    pub postprocessors: Vec<String>,
    pub props: Props,
    /// Directory of the input file, for relative data files.
    pub dir: std::path::PathBuf,
}

/// Access of a builder to its parameters and to the names it refers to.
pub struct Build<'a> {
    pub p: &'a InputParameters,
    pub env: &'a mut Env,
    /// Properties this object reads.
    pub used: Vec<String>,
    /// Properties this object declares, with the storage offset of every component.
    pub declared: Vec<String>,
    pub offsets: Vec<usize>,
    /// Postprocessors this object reads.
    pub pps: Vec<usize>,
}

impl<'a> Build<'a> {
    pub fn new(p: &'a InputParameters, env: &'a mut Env) -> Self {
        Self {
            p,
            env,
            used: vec![],
            declared: vec![],
            offsets: vec![],
            pps: vec![],
        }
    }

    fn lookup_var(&self, name: &str) -> Option<Coupled> {
        let find = |v: &[String]| v.iter().position(|n| n == name);
        find(&self.env.solution)
            .map(Coupled::Sol)
            .or_else(|| find(&self.env.aux).map(Coupled::Aux))
    }
    fn var_named(&self, param: &str, name: &str) -> Result<Coupled> {
        self.lookup_var(name)
            .or_else(|| name.parse().ok().map(Coupled::Const))
            .ok_or_else(|| {
                self.p.err(
                    param,
                    format_args!("Coupled variable '{name}' was not found"),
                )
            })
    }
    /// The variable the object acts on.
    pub fn variable(&self) -> Result<Coupled> {
        self.var_named("variable", &self.p.str("variable")?)
    }
    /// A coupled variable; a number stands for a constant field.
    pub fn coupled(&self, param: &str) -> Result<Coupled> {
        self.var_named(param, &self.p.str(param)?)
    }
    pub fn coupled_list(&self, param: &str) -> Result<Vec<Coupled>> {
        self.p
            .strs(param)
            .iter()
            .map(|n| self.var_named(param, n))
            .collect()
    }
    /// The coupled variable, or the object's own variable when the parameter is absent. As in
    /// MOOSE, naming the object's own variable explicitly is an error.
    pub fn coupled_or_own(&self, param: &str) -> Result<Coupled> {
        if !self.p.is_set(param) {
            return self.variable();
        }
        let v = self.coupled(param)?;
        if v == self.variable()? {
            return Err(self.p.err(
                param,
                format_args!(
                    "In order to correctly couple the primal variable, leave '{param}' blank"
                ),
            ));
        }
        Ok(v)
    }

    /// A function given by name, number or expression.
    pub fn function_named(&self, param: &str, name: &str) -> Result<FunctionRef> {
        if let Some(f) = self.env.functions.get(name) {
            return Ok(f.clone());
        }
        if let Ok(v) = name.parse() {
            return Ok(Arc::new(Constant(v)));
        }
        inline_function(name).ok_or_else(|| {
            self.p.err(
                param,
                format_args!("Function '{name}' was not found and is not an expression"),
            )
        })
    }
    pub fn function(&self, param: &str) -> Result<FunctionRef> {
        self.function_named(param, &self.p.str(param)?)
    }

    /// Offset of the first component of a property this object reads.
    pub fn prop_slot(&mut self, name: &str, size: usize) -> Result<usize> {
        if !self.used.iter().any(|u| u == name) {
            self.used.push(name.to_string());
        }
        self.env
            .props
            .slot(name, size)
            .map_err(|e| e.at(&self.p.loc))
    }
    pub fn prop_named(&mut self, name: &str) -> Result<Prop> {
        match name.parse() {
            Ok(v) => Ok(Prop::Const(v)),
            Err(_) => self.prop_slot(name, 1).map(Prop::At),
        }
    }
    /// A scalar property given by name or number.
    pub fn prop(&mut self, param: &str) -> Result<Prop> {
        self.prop_named(&self.p.str(param)?)
    }
    pub fn declare(&mut self, name: &str, size: usize) -> Result<()> {
        if self.declared.iter().any(|d| d == name) {
            return Err(self.p.obj_err(format_args!(
                "The following material property is declared twice: {name}"
            )));
        }
        let s = self
            .env
            .props
            .slot(name, size)
            .map_err(|e| e.at(&self.p.loc))?;
        self.declared.push(name.to_string());
        self.offsets.extend(s..s + size);
        Ok(())
    }

    /// A postprocessor given by name or number.
    pub fn pp_named(&mut self, param: &str, name: &str) -> Result<PpRef> {
        if let Some(i) = self.env.postprocessors.iter().position(|n| n == name) {
            self.pps.push(i);
            return Ok(PpRef::Slot(i));
        }
        name.parse().map(PpRef::Const).map_err(|_| {
            self.p.err(
                param,
                format_args!("A Postprocessor with the name \"{name}\" was not found"),
            )
        })
    }
    pub fn pp(&mut self, param: &str) -> Result<PpRef> {
        self.pp_named(param, &self.p.str(param)?)
    }
}

type Make<T> = fn(&mut Build) -> Result<T>;

/// Constructor of a class.
#[derive(Clone, Copy)]
pub enum Builder {
    Weak(Make<Box<dyn WeakObj>>),
    Nodal(Make<Box<dyn NodalObj>>),
    Function(Make<FunctionRef>),
    Material(Make<Box<dyn MaterialObj>>),
    Ic(Make<Box<dyn Ic>>),
    Aux(Make<Box<dyn Aux>>),
    Postprocessor(Make<Postprocessor>),
}

/// A ported MOOSE class.
#[derive(Clone, Copy)]
pub struct Class {
    pub name: &'static str,
    pub base: Base,
    /// Contributes to the time residual, which time integrators do not average.
    pub time: bool,
    params: fn() -> InputParameters,
    pub build: Builder,
}

impl Class {
    pub(crate) const fn new(
        name: &'static str,
        base: Base,
        params: fn() -> InputParameters,
        build: Builder,
    ) -> Self {
        Self {
            name,
            base,
            time: false,
            params,
            build,
        }
    }
    pub(crate) const fn timed(mut self) -> Self {
        self.time = true;
        self
    }
    /// Declared parameters, those of the base included.
    pub fn params(&self) -> InputParameters {
        let mut p = common_params(self.base).plus((self.params)());
        p.class = self.name.to_string();
        p.as_upstream()
    }
}

/// Parameters shared by all classes of a system.
pub fn common_params(base: Base) -> InputParameters {
    use Ty::*;
    const TAGS: [&str; 6] = [
        "extra_vector_tags",
        "extra_matrix_tags",
        "absolute_value_vector_tags",
        "matrix_only",
        "save_in",
        "diag_save_in",
    ];
    let p = InputParameters::new()
        .def(
            "enable",
            Bool,
            true,
            "Set the enabled status of the MooseObject.",
        )
        .ignored(&["control_tags"]);
    let displaced = |p: InputParameters| {
        p.def(
            "use_displaced_mesh",
            Enum("false"),
            "false",
            "Displaced meshes are not ported.",
        )
    };
    let residual = |p: InputParameters| {
        displaced(p)
            .req(
                "variable",
                Str,
                "The name of the variable that this residual object operates on",
            )
            .opt(
                "vector_tags",
                Strs,
                "The tag for the vectors this object should fill",
            )
            .opt(
                "matrix_tags",
                Strs,
                "The tag for the matrices this object should fill",
            )
            .ignored(&["seed"])
            .only(&[("implicit", "true")])
            .unported(&TAGS)
    };
    let block = |p: InputParameters| {
        p.opt(
            "block",
            Strs,
            "The list of blocks (ids or names) that this object will be applied",
        )
    };
    let boundary = |p: InputParameters| {
        p.opt(
            "boundary",
            Strs,
            "The list of boundaries (ids or names) from the mesh where this object applies",
        )
    };
    match base {
        Base::Kernel => block(residual(p)),
        Base::IntegratedBc => {
            boundary(residual(p)).ignored(&["skip_execution_outside_variable_domain"])
        }
        Base::NodalBc => boundary(residual(p)),
        Base::Function => p,
        Base::Material => boundary(block(displaced(p)))
            .def(
                "outputs",
                Strs,
                "none",
                "Output names where to write the material properties",
            )
            .ignored(&["seed"])
            .only(&[
                ("constant_on", "NONE"),
                ("compute", "true"),
                ("implicit", "true"),
            ])
            .unported(&["output_properties", "declare_suffix"]),
        Base::Ic => boundary(block(p))
            .req(
                "variable",
                Str,
                "The variable this initial condition is supposed to provide values for.",
            )
            .ignored(&["ignore_uo_dependency"]),
        Base::AuxKernel => boundary(block(displaced(p)))
            .req(
                "variable",
                Str,
                "The name of the variable that this object applies to",
            )
            .def(
                "execute_on",
                Multi(EXEC),
                "LINEAR TIMESTEP_END",
                "When this object is executed.",
            )
            .ignored(&["check_boundary_restricted", "seed"])
            .only(&[("implicit", "true")]),
        Base::Postprocessor => boundary(block(displaced(p)))
            .def(
                "execute_on",
                Multi(EXEC),
                "TIMESTEP_END",
                "When this object is executed.",
            )
            .opt(
                "outputs",
                Strs,
                "Vector of output names where you would like to restrict the output",
            )
            .ignored(&["allow_duplicate_execution_on_initial", "seed"])
            .only(&[
                ("force_preaux", "false"),
                ("force_postaux", "false"),
                ("force_preic", "false"),
                ("execution_order_group", "0"),
                ("implicit", "true"),
            ]),
    }
}

/// Execution flags of the framework.
pub const EXEC: &str = "NONE INITIAL LINEAR LINEAR_CONVERGENCE NONLINEAR NONLINEAR_CONVERGENCE \
     TIMESTEP_END TIMESTEP_BEGIN MULTIAPP_FIXED_POINT_END MULTIAPP_FIXED_POINT_BEGIN \
     MULTIAPP_FIXED_POINT_CONVERGENCE FINAL CUSTOM FAILED ALWAYS POSTCHECK";

/// Every ported class, in a fixed order.
pub fn registry() -> impl Iterator<Item = &'static Class> {
    [
        crate::kernels::CLASSES,
        crate::bcs::CLASSES,
        crate::functions::CLASSES,
        crate::materials::CLASSES,
        crate::ics::CLASSES,
        crate::aux::CLASSES,
        crate::postprocessors::CLASSES,
        crate::testapp::CLASSES,
    ]
    .into_iter()
    .flatten()
}

pub fn find_class(name: &str) -> Option<&'static Class> {
    registry().find(|c| c.name == name)
}

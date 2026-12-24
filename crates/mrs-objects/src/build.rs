// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Construction of objects from parameters, and the registry of ported classes.

use crate::functions::{Constant, FunctionRef, inline_function};
use crate::functors::Defined;
use crate::postprocessors::{Postprocessor, PpRef};
use crate::user::{Column, SpatialRef};
use crate::{
    Aux, Coord, Coupled, FaceMaterialObj, FaceObj, Ic, MaterialObj, NodalObj, Prop, WeakObj,
};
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
    ScalarKernel,
    ScalarIc,
    AuxScalarKernel,
    UserObject,
    VectorPostprocessor,
    DgKernel,
    InterfaceKernel,
    InterfaceMaterial,
    DiracKernel,
    Reporter,
    Damper,
    Constraint,
    NodalKernel,
    FunctorMaterial,
    Positions,
    MeshDivision,
    Indicator,
    Marker,
    /// A constraint on the segments between two surfaces.
    Mortar,
}
impl Base {
    pub fn name(self) -> &'static str {
        match self {
            Self::Kernel => "Kernel",
            Self::IntegratedBc => "IntegratedBC",
            Self::NodalBc => "NodalBC",
            Self::Function => "Function",
            Self::Material => "Material",
            Self::Ic => "InitialCondition",
            Self::AuxKernel => "AuxKernel",
            Self::Postprocessor => "Postprocessor",
            Self::ScalarKernel => "ScalarKernel",
            Self::ScalarIc => "ScalarInitialCondition",
            Self::AuxScalarKernel => "AuxScalarKernel",
            Self::UserObject => "UserObject",
            Self::VectorPostprocessor => "VectorPostprocessor",
            Self::NodalKernel => "NodalKernel",
            Self::FunctorMaterial => "FunctorMaterial",
            Self::DgKernel => "DGKernel",
            Self::InterfaceKernel => "InterfaceKernel",
            Self::InterfaceMaterial => "InterfaceMaterial",
            Self::DiracKernel => "DiracKernel",
            Self::Reporter => "Reporter",
            Self::Damper => "Damper",
            Self::Constraint | Self::Mortar => "Constraint",
            Self::Positions => "Positions",
            Self::MeshDivision => "MeshDivision",
            Self::Indicator => "Indicator",
            Self::Marker => "Marker",
        }
    }
}

/// Kind of field variable an object acts on.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Field {
    #[default]
    Standard,
    Vector,
    Array,
    /// Unknowns of the whole domain.
    Scalar,
}
impl Field {
    pub fn name(self) -> &'static str {
        match self {
            Self::Standard => "standard",
            Self::Vector => "vector",
            Self::Array => "array",
            Self::Scalar => "scalar",
        }
    }
}

/// Names and storage of material properties.
#[derive(Clone, Debug, Default)]
pub struct Props {
    /// name -> (offset, number of components)
    pub slots: BTreeMap<String, (usize, usize)>,
    /// Types of the declared properties.
    pub kinds: BTreeMap<String, Kind>,
    pub n: usize,
}

/// Type of a material property.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Real,
    Vector,
    /// A list of numbers; `false` if its size is not known to others before the run.
    List(bool),
    /// 3 x 3 components
    Tensor,
    /// 3 x 3 x 3 x 3 components
    Tensor4,
    /// Six components of a symmetric tensor
    Sym,
    /// 6 x 6 components
    Sym4,
    Other,
}
impl Kind {
    /// Endings of the names under which the components are written, in storage order; `None`
    /// for a type that is not written.
    pub fn suffixes(self, size: usize) -> Option<Vec<String>> {
        let digits = |n: usize, base: usize| {
            let of = |mut k: usize| {
                let mut s = Vec::new();
                for _ in 0..n {
                    s.push(char::from(b'0' + (k % base) as u8));
                    k /= base;
                }
                format!("_{}", s.iter().rev().collect::<String>())
            };
            (0..base.pow(n as u32)).map(of).collect()
        };
        Some(match self {
            Self::Real => vec![String::new()],
            Self::Vector => ["_x", "_y", "_z"].map(String::from).to_vec(),
            Self::List(true) => (0..size).map(|k| format!("_{k}")).collect(),
            Self::Tensor => digits(2, 3),
            Self::Tensor4 => digits(4, 3),
            Self::Sym => digits(1, 6),
            Self::Sym4 => digits(2, 6),
            Self::List(false) | Self::Other => return None,
        })
    }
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

/// Contents of files that belong to user objects, by the name of the object.
#[derive(Clone, Default)]
pub struct Files {
    pub(crate) imported: BTreeMap<String, Arc<crate::solution::Imported>>,
    pub(crate) tables: BTreeMap<String, Arc<crate::csv::Table>>,
}

/// Names that objects may refer to.
#[derive(Clone, Default)]
pub struct Env {
    pub solution: Vec<String>,
    pub aux: Vec<String>,
    /// Whether the unknowns and the auxiliary variables are nodal.
    pub nodal: [Vec<bool>; 2],
    /// Orders of the unknowns, and of the auxiliary variables.
    pub orders: Vec<u8>,
    pub aux_orders: Vec<u8>,
    pub tags: crate::TagNames,
    pub coord: Coord,
    /// Variables that displace the mesh along the axes, by name.
    pub displacements: Vec<String>,
    /// The mesh is refined uniformly after it was made.
    pub refined: bool,
    /// Searches across gaps that objects asked for.
    pub gaps: Vec<GapRequest>,
    /// Some object reads the size of the element behind a side.
    pub sizes: bool,
    /// Some term reads a user object that depends on all unknowns, which the matrix lacks.
    pub nonlocal: bool,
    /// Vector and array variables: their kind and components, in order.
    pub fields: BTreeMap<String, (Field, Vec<Coupled>)>,
    /// Some object reads the time derivative of a gradient.
    pub grad_dot: bool,
    /// Array-valued properties: rows, columns of a matrix, and the declaring material.
    pub arrays: BTreeMap<String, (usize, Option<usize>, String)>,
    pub functions: BTreeMap<String, FunctionRef>,
    /// Further numbers of the elements of the mesh, by name.
    pub ids: BTreeMap<String, Arc<Vec<u64>>>,
    /// What the functor materials define, by name.
    pub functors: BTreeMap<String, Defined>,
    /// Postprocessor names; the position is the slot of the value.
    pub postprocessors: Vec<String>,
    /// Those that run before the initial conditions are set.
    pub preic: Vec<String>,
    /// Names of the user objects and vector postprocessors, whose slots follow, and whether they
    /// are vector postprocessors.
    pub users: Vec<(String, bool)>,
    /// Uses of a user object as a quantity over space: its slot, and the error if it is none.
    pub spatial_uses: Vec<(usize, Error)>,
    /// Material objects by name.
    pub materials: BTreeMap<String, MaterialInfo>,
    pub props: Props,
    /// Offsets of the properties whose earlier values some object reads.
    pub remembered: Vec<usize>,
    /// The most steps that some object looks back at each of them.
    pub ages: Vec<usize>,
    /// Warnings, and uses of deprecated input.
    pub warnings: Vec<String>,
    /// Warnings are errors.
    pub strict: bool,
    pub deprecated: Vec<String>,
    /// Remarks where MOOSE says nothing, which are never errors.
    pub remarks: Vec<String>,
    /// Dimension of the mesh.
    pub dim: usize,
    /// Values that chained controls pass on, and whether they are truth values.
    pub chain: Vec<(String, bool)>,
    /// Values of the real parameters of all objects, by path, if some object asks for them.
    pub numbers: BTreeMap<String, f64>,
    /// Identifiers and names of the blocks.
    pub blocks: Vec<(i32, String)>,
    /// What [`prepare`] read.
    pub files: Files,
    /// The first value that a function could not give. It has no other way to report this.
    pub failure: Arc<std::sync::OnceLock<String>>,
    /// Names and values of the classes that run the problem, for the console.
    pub execution: Vec<(&'static str, String)>,
    pub mesh: Option<Arc<mrs_mesh::Mesh>>,
    /// What the objects made so far hold before the run, by slot.
    pub started: Vec<crate::Held>,
    pub divisions: BTreeMap<String, Arc<dyn crate::Division>>,
    /// Element matrices after which a residual is infinite (`NanAtCountKernel`).
    pub infinite_after: Option<usize>,
    /// Directory of the input file, for relative data files.
    pub dir: std::path::PathBuf,
}

/// A search from one boundary for the closest points on another (`PenetrationLocator`), and a
/// variable there.
#[derive(Clone, Debug)]
pub struct GapRequest {
    pub here: String,
    pub paired: String,
    pub order: u8,
    pub of: Coupled,
    /// Shared by the objects that name the same boundaries and order, as is the smoothing.
    pub tolerance: f64,
    /// On the displaced mesh.
    pub moved: bool,
    pub smoothing: Option<Smoothing>,
}

/// How the normals of neighbouring faces are blended (`normal_smoothing_method`).
#[derive(Clone, Copy, Debug)]
pub enum Smoothing {
    /// Along the edges, within this distance in reference coordinates.
    Edges(f64),
    /// By the auxiliary variables that hold the normals at the nodes.
    Nodes([usize; 3]),
}

/// What other objects may ask about a material.
#[derive(Clone, Debug, Default)]
pub struct MaterialInfo {
    pub properties: Vec<String>,
    pub blocks: Vec<i32>,
    pub boundary: bool,
}

/// Access of a builder to its parameters and to the names it refers to.
pub struct Build<'a> {
    pub p: &'a InputParameters,
    pub env: &'a mut Env,
    /// Component of the object's variable that is being built.
    pub comp: usize,
    /// Properties this object reads.
    pub used: Vec<String>,
    /// Properties it reads on the other side of an interface.
    pub used_there: Vec<String>,
    /// Properties it reads at earlier steps, which does not order the materials.
    pub recalled: Vec<String>,
    /// Properties it reads as zero where they do not exist; also listed in `used`.
    pub optional: Vec<String>,
    /// Properties this object declares, with the storage offset of every component.
    pub declared: Vec<String>,
    pub offsets: Vec<usize>,
    /// Postprocessors this object reads.
    pub pps: Vec<usize>,
    /// Terms the object adds to the rows of other variables.
    pub extra: Vec<(Coupled, Box<dyn WeakObj>)>,
    /// The integrals of the condition are the flux for the other side of a gap.
    pub gives_flux: bool,
    /// The user object defines a quantity over space.
    pub gives_spatial: bool,
    /// Parameter whose postprocessors should run whenever the object does.
    pub also_on: Option<&'static str>,
    /// Variables the object reads: parameter, name and the variable or its first component.
    pub read: std::cell::RefCell<Vec<(String, String, Coupled)>>,
}

impl<'a> Build<'a> {
    pub fn new(p: &'a InputParameters, env: &'a mut Env) -> Self {
        Self {
            p,
            env,
            comp: 0,
            used: vec![],
            used_there: vec![],
            recalled: vec![],
            optional: vec![],
            declared: vec![],
            offsets: vec![],
            pps: vec![],
            extra: vec![],
            gives_flux: false,
            gives_spatial: false,
            also_on: None,
            read: Default::default(),
        }
    }

    /// Adds a term to the row of `v`, integrated where the object itself is.
    pub fn also(&mut self, v: Coupled, obj: Box<dyn WeakObj>) {
        self.extra.push((v, obj));
    }

    pub(crate) fn lookup_var(&self, name: &str) -> Option<Coupled> {
        let find = |v: &[String]| v.iter().position(|n| n == name);
        find(&self.env.solution)
            .map(Coupled::Sol)
            .or_else(|| find(&self.env.aux).map(Coupled::Aux))
    }
    fn var_named(&self, param: &str, name: &str) -> Result<Coupled> {
        if let Some((kind, _)) = self.env.fields.get(name) {
            if *kind == Field::Scalar && param != "variable" {
                return Err(self.p.err(param, format_args!("cannot couple '{param}' to a scalar variable ( {name}) where field variable is expected")));
            }
            return Err(self.wrong_field(param, name, Field::Standard, *kind));
        }
        if let Some(v) = self.lookup_var(name) {
            self.note(param, name, v);
            return Ok(v);
        }
        (name.parse().ok().map(Coupled::Const))
            .ok_or_else(|| {
                if param != "variable" {
                    let text = format_args!("coupled variable '{name}' was not found");
                    return self.p.err(param, text);
                }
                let text = if name.trim().is_empty() {
                    format!("Error constructing object '{}' while retrieving value for 'variable' parameter! Did you forget to set 'variable' or set it to '' (empty string) by accident?", self.p.name)
                } else {
                    format!("Unknown variable '{name}'. It does not exist in the solver system(s) or auxiliary system")
                };
                self.p.err(param, text)
            })
    }
    fn note(&self, param: &str, name: &str, v: Coupled) {
        let entry = (param.to_string(), name.to_string(), v);
        self.read.borrow_mut().push(entry);
    }
    /// System (1 for auxiliary) and position of a scalar variable of first order.
    pub fn scalar_position(&self, name: &str) -> Option<(usize, usize)> {
        let (Field::Scalar, v) = self.env.fields.get(name)? else {
            return None;
        };
        let [c] = v[..] else { return None };
        let all = || {
            let of = self.env.fields.values().filter(|f| f.0 == Field::Scalar);
            of.flat_map(|f| f.1.iter())
        };
        match c {
            Coupled::Sol(i) => {
                let before = |c: &&Coupled| matches!(c, Coupled::Sol(j) if *j < i);
                Some((0, all().filter(before).count()))
            }
            Coupled::Aux(i) => {
                let before = |c: &&Coupled| matches!(c, Coupled::Aux(j) if *j < i);
                Some((1, all().filter(before).count()))
            }
            Coupled::Const(_) => None,
        }
    }
    /// Most components of a scalar variable.
    pub fn max_scalar_order(&self) -> usize {
        let of = self.env.fields.values().filter(|f| f.0 == Field::Scalar);
        of.map(|f| f.1.len()).max().unwrap_or(0)
    }
    /// Whether a variable is a scalar one; `None` if there is no such variable.
    pub fn scalar_field(&self, name: &str) -> Option<bool> {
        let kind = self.env.fields.get(name).map(|f| f.0 == Field::Scalar);
        kind.or(self.lookup_var(name).map(|_| false))
    }
    pub fn is_variable(&self, name: &str) -> bool {
        self.env.fields.contains_key(name) || self.lookup_var(name).is_some()
    }
    fn wrong_field(&self, param: &str, name: &str, want: Field, is: Field) -> Error {
        let (want, is) = (want.name(), is.name());
        self.p.err(param, format_args!("No {want} variable named {name} found. Did you specify a {is} variable when you meant to specify a {want} variable?"))
    }
    /// Checks that the object's variable is of the kind its class acts on.
    pub fn check_field(&self, want: Field) -> Result<()> {
        let name = self.p.str("variable")?;
        let is = self.env.fields.get(&name).map_or(Field::Standard, |f| f.0);
        if is == want {
            return Ok(());
        }
        if want == Field::Scalar {
            return Err(self.p.err(
                "variable",
                format_args!("Scalar variable '{name}' does not exist in this system"),
            ));
        }
        Err(self.wrong_field("variable", &name, want, is))
    }
    /// The variable the object acts on; of a vector or array variable, the current component.
    pub fn variable(&self) -> Result<Coupled> {
        Ok(self.own()?[self.comp])
    }
    /// All components of the variable the object acts on.
    pub fn own(&self) -> Result<Vec<Coupled>> {
        self.components_of("variable", &self.p.str("variable")?)
    }
    pub fn count(&self) -> Result<usize> {
        self.own().map(|v| v.len())
    }
    /// Components of a coupled variable; numbers stand for constant components.
    pub fn components(&self, param: &str) -> Result<Vec<Coupled>> {
        match &self.p.strs(param)[..] {
            [n] => self.components_of(param, n),
            v => v.iter().map(|n| self.var_named(param, n)).collect(),
        }
    }
    pub fn components_of(&self, param: &str, name: &str) -> Result<Vec<Coupled>> {
        match self.env.fields.get(name) {
            Some((_, v)) => {
                if let Some(&c) = v.first() {
                    self.note(param, name, c);
                }
                Ok(v.clone())
            }
            None => Ok(vec![self.var_named(param, name)?]),
        }
    }
    /// A coupled variable; a number stands for a constant field.
    pub fn coupled(&self, param: &str) -> Result<Coupled> {
        self.var_named(param, &self.p.str(param)?)
    }
    /// The component of a coupled variable that belongs to the current component of the
    /// object's own variable.
    pub fn coupled_component(&self, param: &str) -> Result<Coupled> {
        let all = self.components_of(param, &self.p.str(param)?)?;
        all.get(self.comp).copied().ok_or_else(|| {
            let text = "the variable has fewer components than 'variable'";
            self.p.err(param, text)
        })
    }
    pub fn coupled_list(&self, param: &str) -> Result<Vec<Coupled>> {
        self.p
            .strs(param)
            .iter()
            .map(|n| self.var_named(param, n))
            .collect()
    }
    /// A coupled unknown whose gradient's time derivative the object reads.
    pub fn grad_dot(&mut self, param: &str) -> Result<Coupled> {
        let v = self.coupled(param)?;
        if let Coupled::Aux(_) = v {
            return Err(Error::not_ported(
                "time derivatives of gradients of auxiliary variables are not ported yet",
            )
            .at(self.p.loc_of(param)));
        }
        self.env.grad_dot = true;
        Ok(v)
    }
    /// A variable whose value is taken at another place than that of the object.
    pub fn elsewhere(&self, param: &str) -> Result<Coupled> {
        let name = self.p.str(param)?;
        self.lookup_var(&name).ok_or_else(|| {
            let text = format_args!("Unknown variable '{name}'. It does not exist in the solver system(s) or auxiliary system");
            self.p.err(param, text)
        })
    }
    /// The parameter `order` of an object that searches across a gap.
    pub fn gap_order(&self) -> Result<u8> {
        match self.p.option("order")?.as_str() {
            "FIRST" => Ok(1),
            "SECOND" => Ok(2),
            o => {
                let text = format!("order = {o} across gaps is not ported yet");
                Err(Error::not_ported(text).at(self.p.loc_of("order")))
            }
        }
    }
    /// Asks for a search from the object's boundary to the one that `paired` names, with the
    /// value of `of` there. Returns its slot in [`Qp::gaps`].
    pub fn gap(&mut self, paired: &str, of: Coupled) -> Result<usize> {
        self.gap_from("boundary", paired, of)
    }
    /// [`Self::gap`] from the boundary that the parameter `here` names.
    pub fn gap_from(&mut self, here: &str, paired: &str, of: Coupled) -> Result<usize> {
        let mut new = GapRequest {
            // as upstream, only the first boundary counts
            here: self.p.strs(here).first().cloned().unwrap_or_default(),
            paired: self.p.str(paired)?,
            order: self.gap_order()?,
            of,
            tolerance: 0.0,
            moved: !self.env.displacements.is_empty() && self.p.bool("use_displaced_mesh")?,
            smoothing: None,
        };
        let same = |g: &GapRequest| {
            (&g.here, &g.paired, g.order, g.moved) == (&new.here, &new.paired, new.order, new.moved)
        };
        let mut known: Vec<usize> = Vec::new();
        for (i, g) in self.env.gaps.iter().enumerate() {
            if same(g) {
                known.push(i);
            }
        }
        if let Some(&k) = known.first() {
            new.tolerance = self.env.gaps[k].tolerance;
            new.smoothing = self.env.gaps[k].smoothing;
        }
        if self.p.declares("tangential_tolerance") && self.p.is_set("tangential_tolerance") {
            new.tolerance = self.p.real("tangential_tolerance")?;
            for &k in &known {
                self.env.gaps[k].tolerance = new.tolerance;
            }
        }
        if let Some(s) = self.smoothing()? {
            new.smoothing = Some(s);
            for &k in &known {
                self.env.gaps[k].smoothing = new.smoothing;
            }
        }
        if let Some(&k) = known.iter().find(|&&k| self.env.gaps[k].of == of) {
            return Ok(k);
        }
        self.env.gaps.push(new);
        Ok(self.env.gaps.len() - 1)
    }
    /// `PenetrationLocator::setNormalSmoothingDistance` and `setNormalSmoothingMethod`.
    fn smoothing(&self) -> Result<Option<Smoothing>> {
        let set = |n| self.p.declares(n) && self.p.is_set(n);
        let method = "normal_smoothing_method";
        let distance = match set("normal_smoothing_distance") {
            true => self.p.real("normal_smoothing_distance")?.max(0.0),
            false => 0.0,
        };
        if !set(method) {
            return Ok((distance > 0.0).then_some(Smoothing::Edges(distance)));
        }
        match self.p.str(method)?.as_str() {
            "edge_based" => Ok(Some(Smoothing::Edges(distance))),
            "nodal_normal_based" => {
                let at = |n| self.env.aux.iter().position(|a| a == n);
                let [Some(x), Some(y), Some(z)] =
                    ["nodal_normal_x", "nodal_normal_y", "nodal_normal_z"].map(at)
                else {
                    return Err(self.p.err(method, "To use nodal-normal-based smoothing, the nodal_normal_x, nodal_normal_y, and nodal_normal_z variables must exist.  Are you missing the [NodalNormals] block?"));
                };
                Ok(Some(Smoothing::Nodes([x, y, z])))
            }
            m => {
                let text = format_args!("Invalid normal_smoothing_method: {m}");
                Err(self.p.err(method, text))
            }
        }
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

    /// Notes a warning; it is printed once, or an error if the user asks for that.
    pub fn warn(&mut self, text: String) {
        if !self.env.warnings.contains(&text) {
            self.env.warnings.push(text);
        }
    }
    pub fn deprecated(&mut self, text: String) {
        if !self.env.deprecated.contains(&text) {
            self.env.deprecated.push(text);
        }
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
                format_args!("Unable to find function {name}, which is not an expression either"),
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
    /// A property on the other side of an interface, given by name or number.
    pub fn neighbor_prop(&mut self, param: &str) -> Result<Prop> {
        let name = self.p.str(param)?;
        let known = self.used.contains(&name);
        let p = self.prop_named(&name)?;
        if let Prop::At(_) = p {
            if !known {
                self.used.retain(|u| *u != name);
            }
            self.used_there.push(name);
        }
        Ok(p)
    }
    /// Square of the order of the object's variable, at least 1; the object divides it by the
    /// size of the element, [`crate::Qp::size`].
    pub fn order_squared(&mut self) -> Result<f64> {
        self.env.sizes = true;
        let order = match self.variable()? {
            Coupled::Sol(i) => self.env.orders[i],
            _ => 1,
        };
        Ok(f64::from(order.max(1)).powi(2))
    }
    /// A property that is zero where it does not exist.
    pub fn prop_or_zero(&mut self, name: &str) -> Result<Prop> {
        if !self.used.iter().any(|u| u == name) {
            self.optional.push(name.to_string());
        }
        self.prop_named(name)
    }
    /// Value of a scalar property one (0) or two (1) steps ago.
    pub fn prop_past(&mut self, name: &str, age: usize) -> Result<Prop> {
        if let Ok(v) = name.parse() {
            return Ok(Prop::Const(v));
        }
        let slot = self.env.props.slot(name, 1);
        let slot = slot.map_err(|e| e.at(&self.p.loc))?;
        self.recalled.push(name.to_string());
        let all = &mut self.env.remembered;
        let k = all.iter().position(|&o| o == slot).unwrap_or_else(|| {
            all.push(slot);
            all.len() - 1
        });
        self.env.ages.resize(self.env.remembered.len(), 0);
        self.env.ages[k] = self.env.ages[k].max(age + 1);
        Ok(Prop::Past(age, k))
    }
    /// Properties that must exist where the object is.
    pub fn required(&self) -> Vec<String> {
        let needed = |u: &&String| !self.optional.contains(u);
        let used = self.used.iter().filter(needed);
        used.chain(&self.recalled).cloned().collect()
    }
    /// A scalar property given by name or number.
    pub fn prop(&mut self, param: &str) -> Result<Prop> {
        self.prop_named(&self.p.str(param)?)
    }
    pub fn declare(&mut self, name: &str, size: usize) -> Result<()> {
        let kind = match size {
            1 => Kind::Real,
            3 => Kind::Vector,
            _ => Kind::Other,
        };
        self.declare_as(name, kind, size)
    }
    pub fn declare_as(&mut self, name: &str, kind: Kind, size: usize) -> Result<()> {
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
        self.env.props.kinds.insert(name.to_string(), kind);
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
    /// Slot of a user object, and whether it is a vector postprocessor.
    pub fn user_slot(&mut self, name: &str) -> Option<(usize, bool)> {
        let i = self.env.users.iter().position(|u| u.0 == name)?;
        let slot = self.env.postprocessors.len() + i;
        self.pps.push(slot);
        Some((slot, self.env.users[i].1))
    }
    /// Slot of a vector postprocessor.
    pub fn vpp_named(&mut self, param: &str, name: &str) -> Result<usize> {
        match self.user_slot(name) {
            Some((slot, true)) => Ok(slot),
            _ => Err(self.p.err(
                param,
                format_args!("A VectorPostprocessor with the name \"{name}\" was not found."),
            )),
        }
    }
    pub fn vpp(&mut self, param: &str) -> Result<usize> {
        self.vpp_named(param, &self.p.str(param)?)
    }
    /// A column of the vector postprocessor given by `param`.
    pub fn column_named(&mut self, param: &str, column: &str) -> Result<Column> {
        Ok(Column {
            slot: self.vpp(param)?,
            object: self.p.str(param)?,
            name: column.to_string(),
        })
    }
    pub fn column(&mut self, param: &str, column: &str) -> Result<Column> {
        self.column_named(param, &self.p.str(column)?)
    }
    /// A user object that defines a quantity over space.
    pub fn spatial(&mut self, param: &str) -> Result<SpatialRef> {
        let name = self.p.str(param)?;
        let Some((slot, _)) = self.user_slot(&name) else {
            return Err(self.p.err(
                param,
                format_args!("The requested UserObject with the name \"{name}\" was not found."),
            ));
        };
        let e = format_args!("{name} does not satisfy the Spatial UserObject interface!");
        let e = self.p.obj_err(e);
        self.env.spatial_uses.push((slot, e));
        Ok(SpatialRef(slot))
    }
    /// Whether a variable has its unknowns at nodes.
    pub fn is_nodal(&self, v: Coupled) -> bool {
        match v {
            Coupled::Sol(i) => self.env.nodal[0].get(i) == Some(&true),
            Coupled::Aux(i) => self.env.nodal[1].get(i) == Some(&true),
            Coupled::Const(_) => true,
        }
    }
    pub fn pp(&mut self, param: &str) -> Result<PpRef> {
        self.pp_named(param, &self.p.str(param)?)
    }
}

/// Reads the files of a user object that others need while they are built.
pub fn prepare(class: &Class, p: &InputParameters, env: &mut Env) -> Result<()> {
    if class.name == crate::solution::SOLUTION {
        let solution = crate::solution::import(p, env)?;
        env.files
            .imported
            .insert(p.name.clone(), Arc::new(solution));
    }
    if let (crate::csv::TABLE, Some(mesh)) = (class.name, env.mesh.clone()) {
        crate::csv::prepare(p, env, &mesh)?;
    }
    Ok(())
}

type Make<T> = fn(&mut Build) -> Result<T>;

/// Constructor of a class.
#[derive(Clone, Copy)]
pub enum Builder {
    Weak(Make<Box<dyn WeakObj>>),
    /// The mass-lumped time derivative, which is not of the form of the others.
    Lumped,
    Nodal(Make<Box<dyn NodalObj>>),
    Function(Make<FunctionRef>),
    Material(Make<Box<dyn MaterialObj>>),
    Face(Make<Box<dyn FaceObj>>),
    FaceMaterial(Make<Box<dyn FaceMaterialObj>>),
    Ic(Make<Box<dyn Ic>>),
    Aux(Make<Box<dyn Aux>>),
    /// A source on the other side of a gap; the slot of the search.
    GapSource(Make<usize>),
    /// A source at points.
    Points(Make<crate::Points>),
    Postprocessor(Make<Postprocessor>),
    Damper(Make<crate::Damper>),
    Tie(Make<Vec<crate::Tie>>),
    Functors(Make<Vec<(String, crate::Functor)>>),
    Division(Make<Arc<dyn crate::Division>>),
    Indicator(Make<crate::Indicator>),
    Marker(Make<crate::Marker>),
    Mortar(Make<Box<dyn crate::MortarObj>>),
}

/// A ported MOOSE class.
#[derive(Clone, Copy)]
pub struct Class {
    pub name: &'static str,
    pub base: Base,
    /// Contributes to the time residual, which time integrators do not average.
    pub time: bool,
    /// Kind of variable the object acts on.
    pub field: Field,
    params: fn() -> InputParameters,
    pub build: Builder,
}

impl Class {
    pub const fn new(
        name: &'static str,
        base: Base,
        params: fn() -> InputParameters,
        build: Builder,
    ) -> Self {
        Self {
            name,
            base,
            time: false,
            field: Field::Standard,
            params,
            build,
        }
    }
    pub const fn timed(mut self) -> Self {
        self.time = true;
        self
    }
    pub const fn on(mut self, field: Field) -> Self {
        self.field = field;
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
            Bool,
            false,
            "Whether or not this object should use the displaced mesh for computation.",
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
            .opt(
                "extra_vector_tags",
                Strs,
                "The extra tags for the vectors this object should fill",
            )
            .opt(
                "extra_matrix_tags",
                Strs,
                "The extra tags for the matrices this object should fill",
            )
            .opt("absolute_value_vector_tags", Strs, "The tags for the vectors this residual object should fill with the absolute value of the residual contribution")
            .def("matrix_only", Bool, false, "Whether this object is only doing assembly to matrices (no vectors)")
            .opt("save_in", Strs, "The name of auxiliary variables to save this object's residual contributions to.")
            .opt("diag_save_in", Strs, "The name of auxiliary variables to save this object's diagonal Jacobian contributions to.")
    };
    let implicit = |p: InputParameters| {
        p.def(
            "implicit",
            Bool,
            true,
            "Determines whether this object is calculated using an implicit or explicit form",
        )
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
        Base::Kernel => implicit(block(residual(p))),
        Base::DgKernel => block(residual(p))
            .only(&[("implicit", "true")])
            .opt(
                "exclude_boundary",
                Strs,
                "The internal side set(s) to be excluded from this kernel",
            )
            .unported(&["boundary"]),
        Base::InterfaceKernel => boundary(residual(p))
            .req(
                "neighbor_var",
                Str,
                "The variable on the other side of the interface.",
            )
            .only(&[("implicit", "true")])
            .opt("save_in_var_side", Strs, "This parameter must exist if save_in variables are specified and must have the same length as save_in.")
            .opt("diag_save_in_var_side", Strs, "This parameter must exist if diag_save_in variables are specified and must have the same length as diag_save_in."),
        Base::InterfaceMaterial => boundary(displaced(p)).ignored(&["seed"]).only(&[
            ("constant_on", "NONE"),
            ("compute", "true"),
            ("implicit", "true"),
            ("outputs", "none"),
        ]),
        Base::IntegratedBc => {
            implicit(boundary(residual(p))).ignored(&["skip_execution_outside_variable_domain"])
        }
        Base::DiracKernel => block(residual(p))
            .only(&[("implicit", "true")])
            .def("drop_duplicate_points", Bool, true, "By default points added to a DiracKernel are dropped if a point at the same location has been added before. If this option is set to false duplicate points are retained and contribute to residual and Jacobian.")
            .def("point_not_found_behavior", Enum("ERROR WARNING IGNORE"), "IGNORE", "By default (IGNORE), it is ignored if an added point cannot be located in the specified subdomains. If this option is set to ERROR, this situation will result in an error. If this option is set to WARNING, then a warning will be issued.")
            // only lifts a check of the cache that MOOSE keeps, which is not needed here
            .ignored(&["allow_moving_sources"]),
        Base::NodalKernel => block(boundary(residual(p))),
        Base::NodalBc => boundary(residual(p)).only(&[("implicit", "true")]),
        Base::Constraint => residual(p)
            .only(&[("implicit", "true")])
            // how MOOSE narrows its search; the search here gives the same faces
            .ignored(&["search_method"]),
        Base::Mortar => residual(p)
            .only(&[("implicit", "true")])
            .plus(crate::mortar::constraint()),
        Base::ScalarKernel => residual(p).only(&[("implicit", "true")]),
        Base::ScalarIc => p
            .opt(
                "variable",
                Str,
                "The variable this initial condition is supposed to provide values for.",
            )
            .only(&[("state", "CURRENT")]),
        Base::AuxScalarKernel => displaced(p)
            .req(
                "variable",
                Str,
                "The name of the variable that this kernel operates on",
            )
            .def(
                "execute_on",
                Multi(EXEC),
                "LINEAR",
                "When this object is executed.",
            ),
        Base::Function => p,
        Base::Damper => p.def(
            "min_damping",
            Real,
            0.0,
            "Minimum value of computed damping. Damping lower than this will result in an exception being thrown and cutting the time step",
        ),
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
            .opt(
                "output_properties",
                Strs,
                "List of material properties, from this material, to output",
            )
            .unported(&["declare_suffix"]),
        Base::FunctorMaterial => block(p)
            // without a store of values there is nothing to renew
            .only(&[("execute_on", "ALWAYS"), ("implicit", "true")])
            .ignored(&["seed"])
            .unported(&["outputs", "output_properties", "declare_suffix"]),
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
            .def("check_boundary_restricted", Bool, true, "Whether to check for multiple element sides on the boundary in the case of a boundary restricted, element aux variable.")
            .ignored(&["seed"])
            .only(&[("implicit", "true")]),
        Base::MeshDivision => p,
        Base::Indicator | Base::Marker => {
            let p = block(p).opt(
                "outputs",
                Strs,
                "Vector of output names where you would like to restrict the output of variables(s) associated with this object",
            );
            match base {
                Base::Indicator => {
                    displaced(p).ignored(&["prop_getter_suffix", "use_interpolated_state"])
                }
                _ => p.private("use_displaced_mesh"),
            }
        }
        Base::Postprocessor
        | Base::UserObject
        | Base::VectorPostprocessor
        | Base::Reporter
        | Base::Positions => {
            let p = boundary(block(displaced(p)))
            .def(
                "execute_on",
                Multi(EXEC),
                "TIMESTEP_END",
                "When this object is executed.",
            )
            .def("force_preaux", Bool, false, "Forces the UserObject to be executed in PREAUX")
            .def("force_postaux", Bool, false, "Forces the UserObject to be executed in POSTAUX")
            .def("execution_order_group", Int, 0, "Execution order groups are executed in increasing order (e.g., the lowest number is executed first).")
            .ignored(&["allow_duplicate_execution_on_initial", "seed", "prop_getter_suffix", "use_interpolated_state"])
            .def("force_preic", Bool, false, "Forces the UserObject to be executed in PREIC during initial setup")
            .only(&[("implicit", "true")]);
            if base == Base::UserObject {
                return p;
            }
            let p = p.opt(
                "outputs",
                Strs,
                "Vector of output names where you would like to restrict the output",
            );
            if base != Base::VectorPostprocessor {
                return p;
            }
            p.def("contains_complete_history", Bool, false, "Set this flag to indicate that the values in all vectors declared by this VPP represent a time history.")
                .ignored(&["parallel_type"])
        }
    }
}

/// Execution flags of the framework.
pub const EXEC: &str = "NONE INITIAL LINEAR LINEAR_CONVERGENCE NONLINEAR NONLINEAR_CONVERGENCE \
     TIMESTEP_END TIMESTEP_BEGIN MULTIAPP_FIXED_POINT_END MULTIAPP_FIXED_POINT_BEGIN \
     MULTIAPP_FIXED_POINT_ITERATION_END MULTIAPP_FIXED_POINT_CONVERGENCE FINAL CUSTOM FAILED ALWAYS POSTCHECK TRANSFER";

/// Every ported class, in a fixed order.
pub fn registry() -> impl Iterator<Item = &'static Class> {
    [
        crate::kernels::CLASSES,
        crate::faces::CLASSES,
        crate::bcs::CLASSES,
        crate::functions::CLASSES,
        crate::materials::CLASSES,
        crate::matlib::CLASSES,
        crate::ics::CLASSES,
        crate::aux::CLASSES,
        crate::postprocessors::CLASSES,
        crate::fields::CLASSES,
        crate::gap::CLASSES,
        crate::points::CLASSES,
        crate::scalars::CLASSES,
        crate::solution::CLASSES,
        crate::tags::CLASSES,
        crate::nodal::CLASSES,
        crate::functors::CLASSES,
        crate::further::CLASSES,
        crate::ids::CLASSES,
        crate::csv::CLASSES,
        crate::layered::CLASSES,
        crate::vectors::CLASSES,
        crate::reporters::CLASSES,
        crate::positions::CLASSES,
        crate::divisions::CLASSES,
        crate::dampers::CLASSES,
        crate::adapt::CLASSES,
        crate::constraints::CLASSES,
        crate::mortar::CLASSES,
        crate::testapp::CLASSES,
    ]
    .into_iter()
    .flatten()
}

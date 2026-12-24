// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Results of another run, read from an Exodus file: `SolutionUserObject` and the function, the
//! auxiliary kernels and the initial conditions that take values from it.

use crate::aux::none;
use crate::build::{Base, Build, Builder, Class, Env, Field};
use crate::functions::{Function, FunctionRef};
use crate::{Aux, Ctx, Ic, Postprocessor, Qp};
use mrs_core::{Error, Result};
use mrs_expr::Expr;
use mrs_fe::{ElemLocator, Family, FeType, eval_at};
use mrs_io::Exodus;
use mrs_mesh::{Mesh, Point};
use mrs_params::{InputParameters, Ty};
use std::sync::{Arc, OnceLock};

/// Where a variable of the file is stored in its results.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Of {
    Nodal(usize),
    Elemental(usize),
    Global(usize),
}

/// How a point of the simulation becomes a point of the file.
enum Step {
    Rotate([[f64; 3]; 3]),
    Subtract(Point),
    Divide(Point),
    Multiply(Point),
}

/// Which stored results are used.
enum When {
    Index(usize),
    /// Interpolated at this function of time.
    At(Expr),
}

/// The results in a file (`SolutionUserObject`).
pub struct Imported {
    name: String,
    mesh: Mesh,
    locator: ElemLocator,
    /// Block and position in it of every element.
    place: Vec<(usize, usize)>,
    data: mrs_io::Results,
    /// Names and identifiers of the blocks in the file.
    blocks: Vec<(String, i32)>,
    file: String,
    vars: Vec<(String, Of)>,
    fe: FeType,
    steps: Vec<Step>,
    when: When,
    /// First point that was asked for and is not in the file.
    failure: Arc<OnceLock<String>>,
}

impl Imported {
    /// The variable `param` of an object, or the only one.
    fn var(&self, b: &Build, param: &str, several: &str) -> Result<Of> {
        if !b.p.is_set(param) {
            return match &self.vars[..] {
                [v] => Ok(v.1),
                [] => Err(b.p.obj_err(
                    "The SolutionUserObject contains no variables for the SolutionFunction to extract",
                )),
                _ => Err(b.p.obj_err(several)),
            };
        }
        let name = b.p.str(param)?;
        let found = self.vars.iter().find(|v| v.0 == name);
        found.map(|v| v.1).ok_or_else(|| {
            let known: Vec<&str> = self.vars.iter().map(|v| &v.0[..]).collect();
            b.p.err(param, format_args!("Value requested for nonexistent variable '{name}' in the '{}' SolutionUserObjectBase.\nAvailable variables:\n{}", self.name, known.join(" ")))
        })
    }

    /// The results at the time of `c`: two positions and the weight of the second.
    fn at(&self, c: &Ctx) -> (usize, usize, f64) {
        let times = &self.data.times;
        let t = match &self.when {
            When::Index(i) => return (*i, *i, 0.0),
            When::At(e) => e.eval(&[c.t]),
        };
        if times.len() < 2 || t < times[0] {
            return (0, 0, 0.0);
        }
        match times[1..].iter().position(|&s| t <= s) {
            Some(i) => (i, i + 1, (t - times[i]) / (times[i + 1] - times[i])),
            None => (times.len() - 1, times.len() - 1, 1.0),
        }
    }

    fn stored(&self, v: Of, c: &Ctx, read: impl Fn(usize) -> f64) -> f64 {
        debug_assert!(!matches!(v, Of::Global(_)));
        let (i, j, w) = self.at(c);
        let a = read(i);
        if i == j { a } else { a + (read(j) - a) * w }
    }
    fn at_node(&self, v: usize, node: u32, c: &Ctx) -> f64 {
        let read = |s: usize| self.data.nodal[v][s][node as usize];
        self.stored(Of::Nodal(v), c, read)
    }
    fn at_elem(&self, v: usize, e: usize, c: &Ctx) -> f64 {
        let (block, k) = self.place[e];
        // zero where the variable is not defined on the block
        let read = |s: usize| (self.data.elem[v][block].get(s)).map_or(0.0, |x| x[k]);
        self.stored(Of::Elemental(v), c, read)
    }
    fn scalar(&self, v: usize, c: &Ctx) -> f64 {
        let (i, j, w) = self.at(c);
        let (a, b) = (self.data.global[v][i], self.data.global[v][j]);
        if i == j { a } else { a + (b - a) * w }
    }

    /// Value and gradient at a point of the simulation. A variable that jumps between elements
    /// is averaged over those that contain the point if `average` is set; otherwise the first
    /// one gives the value.
    fn sample(&self, v: &Wanted, c: &Ctx, p: &Point) -> (f64, Point) {
        let mut x = *p;
        for s in &self.steps {
            x = match s {
                Step::Rotate(r) => r.map(|r| r[0] * x[0] + r[1] * x[1] + r[2] * x[2]),
                Step::Subtract(d) => std::array::from_fn(|k| x[k] - d[k]),
                Step::Divide(d) => std::array::from_fn(|k| x[k] / d[k]),
                Step::Multiply(d) => std::array::from_fn(|k| x[k] * d[k]),
            };
        }
        let mut sum = (0.0, [0.0; 3]);
        let mut n = 0.0;
        // the tolerance of the search in libMesh
        for (e, coords, r) in self.locator.find(&self.mesh, x, 1e-6) {
            if !v.blocks.is_empty() && !v.blocks.contains(&self.mesh.subdomain[e]) {
                continue;
            }
            n += 1.0;
            match v.of {
                Of::Elemental(i) => sum.0 += self.at_elem(i, e, c),
                Of::Nodal(i) => {
                    let basis = eval_at(self.fe, self.mesh.types[e], &coords, r);
                    for ((f, g), &node) in basis.iter().zip(self.mesh.elem(e)) {
                        let u = self.at_node(i, node, c);
                        sum.0 += u * f;
                        (0..3).for_each(|k| sum.1[k] += u * g[k]);
                    }
                }
                Of::Global(_) => return (self.missing(v, &x), [f64::NAN; 3]),
            }
            if !v.average {
                break;
            }
        }
        if n == 0.0 {
            return (self.missing(v, &x), [f64::NAN; 3]);
        }
        (sum.0 / n, sum.1.map(|g| g / n))
    }

    /// Value at the same node or element of an identical mesh.
    fn direct(&self, v: &Wanted, c: &Ctx, p: &Point) -> f64 {
        for (e, coords, _) in self.locator.find(&self.mesh, *p, 1e-6) {
            match v.of {
                Of::Elemental(i) => return self.at_elem(i, e, c),
                Of::Nodal(i) => {
                    let h = mrs_fe::hmax(&self.mesh, e);
                    let near = |x: &Point| (0..3).all(|k| (x[k] - p[k]).abs() <= 1e-6 * h);
                    if let Some(k) = coords.iter().position(near) {
                        return self.at_node(i, self.mesh.elem(e)[k], c);
                    }
                }
                Of::Global(_) => break,
            }
        }
        self.missing(v, p)
    }

    fn missing(&self, v: &Wanted, p: &Point) -> f64 {
        self.failure.get_or_init(|| {
            let name = self.vars.iter().find(|x| x.1 == v.of).map_or("", |x| &x.0);
            format!(
                "Failed to access the data for variable '{name}' at point (x,y,z)=({}, {}, {}) in the '{}' SolutionUserObjectBase",
                p[0], p[1], p[2], self.name
            )
        });
        f64::NAN
    }
}

/// `SolutionUserObjectBase::initialSetup`, for Exodus files.
pub(crate) fn import(p: &InputParameters, env: &Env) -> Result<Imported> {
    let file = p.str("mesh")?;
    let exodus = |n: &str| {
        let end = n.rsplit_once('.').map_or("", |e| e.1);
        let end = end.split_once("-s").map_or(end, |e| e.0);
        end == "e" || end == "exo"
    };
    if !exodus(&file) {
        let known = [".xda", ".xdr", ".n", ".nem"];
        return Err(if known.iter().any(|k| file.contains(k)) {
            Error::not_ported("solutions in XDA, XDR and Nemesis files are not ported yet")
                .at(p.loc_of("mesh"))
        } else {
            p.obj_err("In SolutionUserObjectBase, invalid file type: only .xda, .xdr, .exo and .e supported")
        });
    }
    let x = Exodus::read(&p.file("mesh", &env.dir, &file)).map_err(|e| e.at(p.loc_of("mesh")))?;
    let mesh = x.to_mesh().map_err(|e| e.at(p.loc_of("mesh")))?;
    let order = x.elem_order();
    let data = x.results;
    let n = data.times.len();
    if n == 0 {
        return Err(p.obj_err("In SolutionUserObjectBase, exodus file contains no timesteps."));
    }
    let when = if !p.is_set("timestep") {
        let text = p.str("time_transformation")?;
        let e = Expr::parse(&text, &["t"]);
        When::At(e.map_err(|e| {
            p.err(
                "time_transformation",
                format_args!("Invalid function\n{text}\n{e}"),
            )
        })?)
    } else {
        let s = p.str("timestep")?;
        if s == "-1" {
            return Err(p.obj_err("A \"timestep\" of -1 is no longer supported for interpolation. Instead simply remove this parameter altogether for interpolation"));
        }
        let index = if s == "LATEST" {
            Some(n)
        } else {
            s.parse().ok()
        };
        When::Index(index.filter(|i| (1..=n).contains(i)).ok_or_else(|| {
            p.obj_err(format_args!("Invalid value passed as \"timestep\". Expected \"LATEST\" or a valid integer less than {n}, received {s}"))
        })? - 1)
    };

    let find = |name: &str| {
        let of = |v: &[String]| v.iter().position(|n| n == name);
        (of(&data.nodal_names).map(Of::Nodal))
            .or_else(|| of(&data.elem_names).map(Of::Elemental))
            .or_else(|| of(&data.global_names).map(Of::Global))
    };
    let mut names = p.strs("system_variables");
    if names.is_empty() {
        names = [&data.nodal_names[..], &data.elem_names, &data.global_names].concat();
        let mut seen = std::collections::BTreeSet::new();
        names.retain(|n| seen.insert(n.clone()));
    }
    let vars = (names.into_iter())
        .map(|n| match find(&n) {
            Some(of) => Ok((n, of)),
            None => Err(p.err(
                "system_variables",
                format_args!("Variable '{n}' was not found in Exodus file"),
            )),
        })
        .collect::<Result<Vec<_>>>()?;

    let second = p.option("nodal_variable_order")? == "SECOND";
    let nodal = vars.iter().any(|v| matches!(v.1, Of::Nodal(_)));
    if second && nodal && mesh.types.iter().any(|t| *t == t.linear()) {
        return Err(p.err(
            "nodal_variable_order",
            "the elements in the file have no nodes for variables of second order",
        ));
    }
    let numbers = |name: &str, default: f64| -> Result<Point> {
        let v = p.reals(name)?;
        Ok(std::array::from_fn(|k| {
            v.get(k).copied().unwrap_or(default)
        }))
    };
    let rotation = |k: usize| -> Result<Step> {
        let axis = p.point(&format!("rotation{k}_vector"))?;
        let angle = p.real(&format!("rotation{k}_angle"))?.to_radians();
        Ok(Step::Rotate(rotate(axis, -angle)))
    };
    let steps = (p.strs("transformation_order").iter())
        .map(|s| {
            Ok(match &s.to_ascii_lowercase()[..] {
                "rotation0" => rotation(0)?,
                "rotation1" => rotation(1)?,
                "translation" => Step::Subtract(numbers("translation", 0.0)?),
                "scale" => Step::Divide(numbers("scale", 1.0)?),
                _ => Step::Multiply(numbers("scale_multiplier", 1.0)?),
            })
        })
        .collect::<Result<_>>()?;
    let mut stored = Vec::new();
    for (k, b) in x.blocks.iter().enumerate() {
        stored.extend((0..b.n_elems()).map(|e| (k, e)));
    }
    let place = order.iter().map(|&e| stored[e as usize]).collect();
    Ok(Imported {
        name: p.name.clone(),
        locator: ElemLocator::new(&mesh),
        place,
        data,
        blocks: (x.blocks.iter())
            .map(|b| (b.name.clone(), b.id as i32))
            .collect(),
        file,
        vars,
        fe: FeType {
            family: Family::Lagrange,
            order: if second { 2 } else { 1 },
        },
        steps,
        when,
        mesh,
        failure: env.failure.clone(),
    })
}

/// Matrix of the anticlockwise rotation about an axis.
fn rotate(axis: Point, angle: f64) -> [[f64; 3]; 3] {
    let l = axis.iter().map(|x| x * x).sum::<f64>().sqrt();
    let [x, y, z] = axis.map(|a| a / l);
    let (s, c) = angle.sin_cos();
    let cross = [[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]];
    let u = [x, y, z];
    std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            let one = if i == j { c } else { 0.0 };
            one + s * cross[i][j] + (1.0 - c) * u[i] * u[j]
        })
    })
}

fn p_solution() -> InputParameters {
    none()
        .req("mesh", Ty::Str, "The name of the mesh file (must be xda/xdr, exodusII or nemesis file).")
        .opt("system_variables", Ty::Strs, "The name of the nodal and elemental variables from the file you want to use for values")
        .ignored(&["force_replicated_source_mesh"])
        .def("es", Ty::Str, "<not supplied>", "The name of the file holding the equation system info in xda/xdr format (xda/xdr only).")
        .def("system", Ty::Str, "nl0", "The name of the system to pull values out of (xda/xdr only).")
        .opt("timestep", Ty::Str, "Index of the single timestep used or \"LATEST\" for the last timestep (exodusII only).  If not supplied, time interpolation will occur.")
        .def("nodal_variable_order", Ty::Enum("FIRST SECOND"), "FIRST", "Specifies the order of the nodal solution data.")
        .def("scale", Ty::Reals, "1 1 1", "Scale factor for points in the simulation")
        .def("scale_multiplier", Ty::Reals, "1 1 1", "Scale multiplying factor for points in the simulation")
        .def("translation", Ty::Reals, "0 0 0", "Translation factors for x,y,z coordinates of the simulation")
        .def("rotation0_vector", Ty::Point, "0 0 1", "Vector about which to rotate points of the simulation.")
        .def("rotation0_angle", Ty::Real, 0, "Anticlockwise rotation angle (in degrees) to use for rotation about rotation0_vector.")
        .def("rotation1_vector", Ty::Point, "0 0 1", "Vector about which to rotate points of the simulation.")
        .def("rotation1_angle", Ty::Real, 0, "Anticlockwise rotation angle (in degrees) to use for rotation about rotation1_vector.")
        .def("transformation_order", Ty::Multi("rotation0 translation scale rotation1 scale_multiplier"), "translation scale", "The order to perform the operations in.")
        .def("time_transformation", Ty::Str, "t", "Expression to transform from current simulation time to time at which to sample the solution.")
        .ignored(&["enable_jit", "enable_ad_cache", "enable_auto_optimize", "disable_fpoptimizer"]).unported(&["epsilon"])
        .only(&[("evalerror_behavior", "nan")])
}
/// Read before all other objects by [`import`]; nothing is left to run.
fn solution(_: &mut Build) -> Result<Postprocessor> {
    crate::user::user(|_, _| Ok(()))
}

// ---- users of the results ----------------------------------------------------------------------

/// A variable of the file as an object reads it.
struct Wanted {
    of: Of,
    average: bool,
    /// Blocks of the file that may give the value; all if empty.
    blocks: Vec<i32>,
}

fn imported(b: &Build, param: &str) -> Result<Arc<Imported>> {
    let name = b.p.str(param)?;
    b.env.files.imported.get(&name).cloned().ok_or_else(|| {
        b.p.err(
            param,
            format_args!("Unable to find user object with name '{name}'"),
        )
    })
}

const POLICY: &str =
    "The policy used to select a unique value when the imported solution is multivalued.";
fn p_policy() -> InputParameters {
    none().opt("weighting_type", Ty::Enum("average"), POLICY)
}
/// The variable `from_variable` of a field, with a warning if its value may be ambiguous.
fn wanted(b: &mut Build, s: &Imported, several: &str, direct: bool) -> Result<Wanted> {
    let of = s.var(b, "from_variable", several)?;
    if let Of::Global(_) = of {
        let text = "a scalar variable of the file has no values in space";
        return Err(b.p.err("from_variable", text));
    }
    let average = b.p.is_set("weighting_type");
    if matches!(of, Of::Elemental(_)) && !average && !direct {
        let name = s.vars.iter().find(|v| v.1 == of).map_or("", |v| &v.0);
        let text = format!(
            "{}: A weighting policy should be specified when the imported variable '{name}' is spatially discontinuous. Values evaluated on element interfaces may depend on source element ordering.",
            b.p.path
        );
        b.env.warnings.push(text);
    }
    Ok(Wanted {
        of,
        average,
        blocks: Vec::new(),
    })
}

fn p_scaled() -> InputParameters {
    none()
        .req(
            "solution",
            Ty::Str,
            "The SolutionUserObject to extract data from.",
        )
        .opt(
            "from_variable",
            Ty::Str,
            "The name of the variable in the file that is to be extracted",
        )
        .def(
            "scale_factor",
            Ty::Real,
            1.0,
            "Scale factor (a) to be applied to the solution (x): ax+b, where b is the 'add_factor'",
        )
        .def(
            "add_factor",
            Ty::Real,
            0.0,
            "Add this value (b) to the solution (x): ax+b, where a is the 'scale_factor'",
        )
}

/// `SolutionFunction`.
struct FromFile {
    source: Arc<Imported>,
    var: Wanted,
    a: f64,
    b: f64,
    dim: usize,
}
impl Function for FromFile {
    fn value(&self, c: &Ctx, p: &Point) -> f64 {
        self.a * self.source.sample(&self.var, c, p).0 + self.b
    }
    fn gradient(&self, c: &Ctx, p: &Point) -> Point {
        let g = self.source.sample(&self.var, c, p).1;
        // upstream adds the constant to the gradient too
        std::array::from_fn(|k| self.a * g[k] + if k < self.dim { self.b } else { 0.0 })
    }
}
fn p_function() -> InputParameters {
    p_scaled().plus(p_policy())
}
fn function(b: &mut Build) -> Result<FunctionRef> {
    let source = imported(b, "solution")?;
    let var = wanted(
        b,
        &source,
        "The SolutionUserObject contains multiple variables, the SolutionFunction must specify the desired variable in the input file with 'from_variable'",
        false,
    )?;
    Ok(Arc::new(FromFile {
        source,
        var,
        a: b.p.real("scale_factor")?,
        b: b.p.real("add_factor")?,
        dim: b.env.dim,
    }))
}

const SEVERAL: &str = "The SolutionUserObject contains multiple variables, please specify the desired variables in the input file with 'from_variable' parameter.";

/// `SolutionAux`.
struct SolutionAux {
    source: Arc<Imported>,
    var: Wanted,
    direct: bool,
    a: f64,
    b: f64,
}
impl Aux for SolutionAux {
    fn value(&self, c: &Ctx, _: &Qp<f64>) -> f64 {
        let v = if self.direct {
            self.source.direct(&self.var, c, &c.place)
        } else {
            self.source.sample(&self.var, c, &c.place).0
        };
        self.a * v + self.b
    }
}
fn p_aux() -> InputParameters {
    p_function().def(
        "direct",
        Ty::Bool,
        false,
        "If true the meshes must be the same and then the values are simply copied over.",
    )
}
fn aux(b: &mut Build) -> Result<Box<dyn Aux>> {
    let source = imported(b, "solution")?;
    let direct = b.p.bool("direct")?;
    Ok(Box::new(SolutionAux {
        var: wanted(b, &source, SEVERAL, direct)?,
        source,
        direct,
        a: b.p.real("scale_factor")?,
        b: b.p.real("add_factor")?,
    }))
}

/// `SolutionScalarAux` and `ScalarSolutionIC`.
struct Scalar {
    source: Arc<Imported>,
    var: usize,
    a: f64,
    b: f64,
}
impl Scalar {
    fn new(b: &Build, param: &str) -> Result<Self> {
        let source = imported(b, param)?;
        let Of::Global(var) = source.var(b, "from_variable", SEVERAL)? else {
            let text = "a scalar variable of the file is needed here";
            return Err(b.p.err("from_variable", text));
        };
        Ok(Self {
            source,
            var,
            a: 1.0,
            b: 0.0,
        })
    }
}
impl Aux for Scalar {
    fn value(&self, c: &Ctx, _: &Qp<f64>) -> f64 {
        self.a * self.source.scalar(self.var, c) + self.b
    }
}
impl Ic for Scalar {
    fn value(&self, c: &Ctx, _: &Point) -> f64 {
        self.source.scalar(self.var, c)
    }
}
fn scalar_aux(b: &mut Build) -> Result<Box<dyn Aux>> {
    let mut s = Scalar::new(b, "solution")?;
    (s.a, s.b) = (b.p.real("scale_factor")?, b.p.real("add_factor")?);
    Ok(Box::new(s))
}
fn p_scalar_ic() -> InputParameters {
    none()
        .req(
            "solution_uo",
            Ty::Str,
            "The SolutionUserObject to extract data from.",
        )
        .req(
            "from_variable",
            Ty::Str,
            "The name of the variable in the file that is to be extracted",
        )
}
fn scalar_ic(b: &mut Build) -> Result<Box<dyn Ic>> {
    Ok(Box::new(Scalar::new(b, "solution_uo")?))
}

/// `SolutionIC`.
struct SolutionIc {
    source: Arc<Imported>,
    var: Wanted,
}
impl Ic for SolutionIc {
    fn value(&self, c: &Ctx, p: &Point) -> f64 {
        self.source.sample(&self.var, c, p).0
    }
}
fn p_ic() -> InputParameters {
    p_scalar_ic().plus(p_policy()).opt("from_subdomains", Ty::Strs, "The name(s) of the subdomain(s) in the solution file providing the data. If not specified, will default to the block restriction specified by the 'block' parameter.")
}
fn ic(b: &mut Build) -> Result<Box<dyn Ic>> {
    let source = imported(b, "solution_uo")?;
    let mut var = wanted(b, &source, SEVERAL, false)?;
    let mut names = b.p.strs("from_subdomains");
    if names.is_empty() {
        names = b.p.strs("block");
    }
    if names.is_empty() {
        let all = b.env.blocks.iter();
        names = all
            .map(|(id, n)| {
                if n.is_empty() {
                    id.to_string()
                } else {
                    n.clone()
                }
            })
            .collect();
    }
    for n in names {
        let id = (b.env.blocks.iter())
            .find(|k| k.1 == n)
            .map(|k| k.0)
            .or_else(|| n.parse().ok());
        let here = (source.blocks.iter())
            .find(|(name, k)| *name == n && !name.is_empty() || name.is_empty() && Some(*k) == id);
        let Some(&(_, k)) = here else {
            return Err(b.p.obj_err(format_args!(
                "Block '{n}' does not exist in the file '{}'.",
                source.file
            )));
        };
        var.blocks.push(k);
    }
    Ok(Box::new(SolutionIc { source, var }))
}

pub(crate) const CLASSES: &[Class] = &[
    Class::new(
        SOLUTION,
        Base::UserObject,
        p_solution,
        Builder::Postprocessor(solution),
    ),
    Class::new(
        "SolutionFunction",
        Base::Function,
        p_function,
        Builder::Function(function),
    ),
    Class::new("SolutionAux", Base::AuxKernel, p_aux, Builder::Aux(aux)),
    Class::new("SolutionIC", Base::Ic, p_ic, Builder::Ic(ic)),
    Class::new(
        "SolutionScalarAux",
        Base::AuxScalarKernel,
        p_scaled,
        Builder::Aux(scalar_aux),
    )
    .on(Field::Scalar),
    Class::new(
        "ScalarSolutionIC",
        Base::ScalarIc,
        p_scalar_ic,
        Builder::Ic(scalar_ic),
    )
    .on(Field::Scalar),
];
pub(crate) const SOLUTION: &str = "SolutionUserObject";

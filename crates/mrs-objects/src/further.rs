// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Small objects of the framework and of MOOSE's test application that many upstream specs use
//! next to what they test: convection kernels, counting postprocessors, functions made of
//! pieces, and the projection of one variable on another.

use crate::build::{Base, Build, Builder, Class};
use crate::functions::{Function, FunctionRef};
use crate::postprocessors::General;
use crate::{Aux, Coord, Coupled, Ctx, Flux, Postprocessor, Prop, Qp, Weak, WeakObj};
use mrs_ad::Scalar;
use mrs_core::Result;
use mrs_mesh::{Mesh, Point};
use mrs_params::{InputParameters, Ty};
use std::sync::Arc;

type Obj = Result<Box<dyn WeakObj>>;

fn none() -> InputParameters {
    InputParameters::new()
}
fn along<T: Scalar>(v: Point, g: [T; 3]) -> T {
    g[0] * v[0] + g[1] * v[1] + g[2] * v[2]
}

/// `Convection`: (test, v . grad u).
struct Convection(Point, Coupled);
impl Weak for Convection {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(along(self.0, q.grad(self.1)))
    }
}
fn p_velocity() -> InputParameters {
    none().req("velocity", Ty::Point, "Velocity Vector")
}
fn convection(b: &mut Build) -> Obj {
    Ok(Box::new(Convection(b.p.point("velocity")?, b.variable()?)))
}

/// `OutflowBC`: (test, u v . n).
struct Outflow(Point, Coupled);
impl Weak for Outflow {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let v: f64 = (0..3).map(|k| self.0[k] * q.normal[k]).sum();
        Flux::source(q.val(self.1) * v)
    }
}
fn outflow(b: &mut Build) -> Obj {
    Ok(Box::new(Outflow(b.p.point("velocity")?, b.variable()?)))
}

/// `CoupledConvection`: (test, grad v . grad u).
struct CoupledConvection(Coupled, Coupled);
impl Weak for CoupledConvection {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let (v, u) = (q.grad(self.0), q.grad(self.1));
        Flux::source(v[0] * u[0] + v[1] * u[1] + v[2] * u[2])
    }
}
fn p_coupled_convection() -> InputParameters {
    none()
        .req(
            "velocity_vector",
            Ty::Str,
            "Velocity Vector for the Convection Kernel",
        )
        .def(
            "test_coupling_declaration_error",
            Ty::Bool,
            false,
            "Set to true to verify that error messages are produced if a coupling is requested that wasn't declared",
        )
        .unported(&["lag_coupling"])
}
fn coupled_convection(b: &mut Build) -> Obj {
    if b.p.bool("test_coupling_declaration_error")? {
        return Err(b.p.obj_err(format_args!(
            "{}: The coupled variable 'var_undeclared' was never added to this object's InputParameters",
            b.p.name
        )));
    }
    Ok(Box::new(CoupledConvection(
        b.coupled("velocity_vector")?,
        b.variable()?,
    )))
}

/// `DiffMKernel`: (grad test, k grad u).
struct DiffM(Prop, Coupled);
impl Weak for DiffM {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let k = q.prop(self.0);
        Flux::flux(q.grad(self.1).map(|g| g * k))
    }
}
fn p_diff_m() -> InputParameters {
    none()
        .req(
            "mat_prop",
            Ty::Str,
            "the name of the material property we are going to use",
        )
        .def("offset", Ty::Real, 4.0, "Offset on residual evaluation")
}
fn diff_m(b: &mut Build) -> Obj {
    let k = b.prop("mat_prop")?;
    if b.p.real("offset")? != 0.0 {
        // it is added to the residual without a test function, which no weak form does
        return Err(mrs_core::Error::not_ported(
            "DiffMKernel with a nonzero offset is not ported yet",
        )
        .at(b.p.loc_of("offset")));
    }
    Ok(Box::new(DiffM(k, b.variable()?)))
}

/// `MatConvection`: (test, k v . grad u).
struct MatConvection(Prop, Point, Coupled);
impl Weak for MatConvection {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(along(self.1, q.grad(self.2)) * q.prop(self.0))
    }
}
fn p_mat_convection() -> InputParameters {
    none()
        .req(
            "mat_prop",
            Ty::Str,
            "Name of the property (scalar) to multiply the MatConvection kernel with",
        )
        .req("x", Ty::Real, "Component of velocity in the x direction")
        .req("y", Ty::Real, "Component of velocity in the y direction")
        .def(
            "z",
            Ty::Real,
            0.0,
            "Component of velocity in the z direction",
        )
}
fn mat_convection(b: &mut Build) -> Obj {
    let v = [b.p.real("x")?, b.p.real("y")?, b.p.real("z")?];
    Ok(Box::new(MatConvection(
        b.prop("mat_prop")?,
        v,
        b.variable()?,
    )))
}

/// `OptionallyCoupledForce`: (test, -v).
struct Force(Coupled);
impl Weak for Force {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(-q.val(self.0))
    }
}
fn p_force() -> InputParameters {
    none().def(
        "v",
        Ty::Str,
        1,
        "The coupled variable which provides the force",
    )
}
fn force(b: &mut Build) -> Obj {
    Ok(Box::new(Force(b.coupled("v")?)))
}

/// `ProjectionAux`: the values of another variable. At nodes, and for a source that is not
/// continuous there, the solver averages over the elements around the node.
struct Projection(ProjectionOf);

/// What a kernel projects at nodes, see [`Aux::projects`].
#[derive(Clone, Copy, Debug)]
pub struct ProjectionOf {
    pub v: Coupled,
    /// Weigh by the volumes of the elements.
    pub by_volume: bool,
    /// Only elements in the blocks of the kernel count.
    pub own_blocks: bool,
}
impl Aux for Projection {
    fn value(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        q.val(self.0.v)
    }
    fn projects(&self) -> Option<ProjectionOf> {
        Some(self.0)
    }
}
fn p_projection() -> InputParameters {
    none()
        .req("v", Ty::Str, "Variable to take the value of.")
        .def(
            "use_block_restriction_for_source",
            Ty::Bool,
            false,
            "Whether to use the auxkernel block restriction to also restrict the locations selected for source variable values",
        )
        .def(
            "elem_to_node_projection_weighting",
            Ty::Enum("volume identity"),
            "volume",
            "How to weight individual element contributions when projecting to a nodal degree of freedom",
        )
}
fn projection(b: &mut Build) -> Result<Box<dyn Aux>> {
    Ok(Box::new(Projection(ProjectionOf {
        v: b.coupled("v")?,
        by_volume: b.p.option("elem_to_node_projection_weighting")? == "VOLUME",
        own_blocks: b.p.bool("use_block_restriction_for_source")?,
    })))
}

/// A number for every element that does not change: `ElementIDAux`, `ElementLengthAux`,
/// `ContainsPointAux`, and `VolumeAux` in elements.
struct PerElement(Vec<f64>);
impl Aux for PerElement {
    fn value(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        self.0[q.elem as usize]
    }
}
fn per_element(b: &Build, f: impl Fn(&Mesh, usize) -> f64) -> Result<Box<dyn Aux>> {
    if b.is_nodal(b.variable()?) {
        let text = "This AuxKernel only supports Elemental fields";
        return Err(b.p.err("variable", text));
    }
    let Some(m) = &b.env.mesh else {
        return Err(b.p.obj_err("there is no mesh"));
    };
    Ok(Box::new(PerElement(
        (0..m.n_elems()).map(|e| f(m, e)).collect(),
    )))
}
fn element_id(b: &mut Build) -> Result<Box<dyn Aux>> {
    per_element(b, |_, e| e as f64)
}
fn p_length() -> InputParameters {
    none().req(
        "method",
        Ty::Enum("min max"),
        "The size calculation to perform ('min' or 'max').",
    )
}
fn length(b: &mut Build) -> Result<Box<dyn Aux>> {
    let least = b.p.option("method")? == "MIN";
    per_element(b, |m, e| match least {
        true => mrs_fe::hmin(m, e),
        false => mrs_fe::hmax(m, e),
    })
}
fn p_contains() -> InputParameters {
    none().req(
        "point",
        Ty::Point,
        "The point we're checking containment of",
    )
}
fn contains(b: &mut Build) -> Result<Box<dyn Aux>> {
    let p = b.p.point("point")?;
    let Some(m) = b.env.mesh.clone() else {
        return Err(b.p.obj_err("there is no mesh"));
    };
    let grid = mrs_fe::ElemLocator::new(&m);
    let found: Vec<usize> = grid.find(&m, p, 1e-6).map(|f| f.0).collect();
    per_element(b, |_, e| f64::from(u8::from(found.contains(&e))))
}

/// `VolumeAux` on sides: the area of the side.
struct Area(Vec<f64>);
impl Aux for Area {
    fn value(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        self.0[q.elem as usize] / q.size
    }
}
fn volume_aux(b: &mut Build) -> Result<Box<dyn Aux>> {
    let constant = match b.variable()? {
        Coupled::Aux(v) => b.env.aux_orders.get(v) == Some(&0),
        _ => false,
    };
    if !constant {
        return Err(b.p.err("variable", "Must be of type CONSTANT MONOMIAL"));
    }
    if b.env.coord != Coord::Xyz {
        let text = "'VolumeAux' in curvilinear coordinates is not ported yet";
        return Err(mrs_core::Error::not_ported(text).at(&b.p.loc));
    }
    if !b.p.is_set("boundary") {
        return per_element(b, mrs_fe::volume);
    }
    let Some(m) = b.env.mesh.clone() else {
        return Err(b.p.obj_err("there is no mesh"));
    };
    b.env.sizes = true;
    let all = (0..m.n_elems()).map(|e| mrs_fe::volume(&m, e)).collect();
    Ok(Box::new(Area(all)))
}

/// `CopyValueAux`: the values of a variable of the same family and order.
struct Copy(Coupled);
impl Aux for Copy {
    fn value(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        q.val(self.0)
    }
}
fn p_copy() -> InputParameters {
    none()
        .req("source", Ty::Str, "Variable to take the value of.")
        .def("state", Ty::Enum("CURRENT=0 OLD=1 OLDER=2"), "CURRENT", "This parameter specifies the state being copied. CURRENT=0 OLD=1 OLDER=2. Copying an older state allows access to previous solution information if necessary.")
        .only(&[("state", "CURRENT")])
}
fn copy(b: &mut Build) -> Result<Box<dyn Aux>> {
    let (own, source) = (b.variable()?, b.coupled("source")?);
    let order = |v: Coupled| match v {
        Coupled::Sol(v) => b.env.orders.get(v),
        Coupled::Aux(v) => b.env.aux_orders.get(v),
        Coupled::Const(_) => None,
    };
    let what = if b.is_nodal(own) != b.is_nodal(source) {
        "have different families"
    } else if order(own) != order(source) {
        "are of different orders"
    } else {
        return Ok(Box::new(Copy(source)));
    };
    Err(b.p.err("variable", format_args!("Source and target variable {what}. You may use a ProjectionAux instead of the CopyValueAux")))
}

/// `CoupledGradAux` of the test application: the gradient of a variable along a vector.
struct Along(Point, Coupled);
impl Aux for Along {
    fn value(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        along(self.0, q.grad(self.1))
    }
}
fn p_along() -> InputParameters {
    none()
        .req("coupled", Ty::Str, "Coupled gradient for calculation")
        .req("grad", Ty::Point, "Gradient to dot it with")
}
fn grad_along(b: &mut Build) -> Result<Box<dyn Aux>> {
    Ok(Box::new(Along(b.p.point("grad")?, b.coupled("coupled")?)))
}

/// `PiecewiseFunction`: another function in every interval of an axis.
struct Pieces {
    axis: usize,
    ends: Vec<f64>,
    f: Vec<FunctionRef>,
}
impl Pieces {
    fn at(&self, c: &Ctx, p: &Point) -> &FunctionRef {
        let x = if self.axis == 3 { c.t } else { p[self.axis] };
        &self.f[self.ends.iter().take_while(|e| x >= **e).count()]
    }
}
impl Function for Pieces {
    fn value(&self, c: &Ctx, p: &Point) -> f64 {
        self.at(c, p).value(c, p)
    }
    fn gradient(&self, c: &Ctx, p: &Point) -> Point {
        self.at(c, p).gradient(c, p)
    }
    fn time_derivative(&self, c: &Ctx, p: &Point) -> f64 {
        self.at(c, p).time_derivative(c, p)
    }
}
fn p_pieces() -> InputParameters {
    none()
        .req(
            "axis",
            Ty::Enum("x=0 y=1 z=2 t=3"),
            "Axis on which the N-1 delimiting points lie",
        )
        .req(
            "axis_coordinates",
            Ty::Reals,
            "N-1 coordinates in the chosen axis, in increasing order, delimiting the N function regions",
        )
        .req("functions", Ty::Strs, "Functions in the N regions")
}
fn pieces(b: &mut Build) -> Result<FunctionRef> {
    let (names, ends) = (b.p.strs("functions"), b.p.reals("axis_coordinates")?);
    if ends.len() + 1 != names.len() {
        return Err(b.p.obj_err(format_args!("{}: The number of entries in the parameter 'axis_coordinates' must equal the number of entries in the parameter 'functions' minus one.", b.p.name)));
    }
    if ends.windows(2).any(|e| e[1] < e[0]) {
        return Err(b.p.obj_err(format_args!(
            "{}: The entries in the parameter 'axis_coordinates' must be in ascending order.",
            b.p.name
        )));
    }
    if names.contains(&b.p.name) {
        return Err(b.p.obj_err(format_args!(
            "{}: This function cannot use its own name in the 'functions' parameter.",
            b.p.name
        )));
    }
    let f = (names.iter())
        .map(|n| b.function_named("functions", n))
        .collect::<Result<_>>()?;
    let axis = b.p.option("axis")?;
    Ok(Arc::new(Pieces {
        axis: ["X", "Y", "Z"].iter().position(|a| *a == axis).unwrap_or(3),
        ends,
        f,
    }))
}

/// `PiecewiseBilinear`: a table over two of the coordinates and time, constant outside.
struct Bilinear {
    /// Where the abscissae of the table are taken.
    at: [Take; 2],
    x: Vec<f64>,
    y: Vec<f64>,
    /// One row for every `y`.
    z: Vec<f64>,
    scale: f64,
}
#[derive(Clone, Copy)]
enum Take {
    Time,
    Axis(usize),
    /// Distance from the origin in the plane of two axes.
    Radius(usize, usize),
}
/// The interval around `v`, or one point twice.
fn around(knots: &[f64], v: f64) -> [usize; 2] {
    let last = knots.len() - 1;
    if v <= knots[0] {
        return [0, 0];
    }
    if v >= knots[last] {
        return [last, last];
    }
    let up = knots.iter().position(|&k| v <= k).unwrap_or(last);
    if v == knots[up] {
        [up, up]
    } else {
        [up - 1, up]
    }
}
impl Function for Bilinear {
    fn value(&self, c: &Ctx, p: &Point) -> f64 {
        let [x, y] = self.at.map(|a| match a {
            Take::Time => c.t,
            Take::Axis(k) => p[k],
            Take::Radius(i, j) => (p[i] * p[i] + p[j] * p[j]).sqrt(),
        });
        let ([l, r], [d, u]) = (around(&self.x, x), around(&self.y, y));
        let part = |k: &[f64], [a, b]: [usize; 2], v: f64| match a == b {
            true => 0.0,
            false => (v - k[a]) / (k[b] - k[a]),
        };
        let (s, t) = (part(&self.x, [l, r], x), part(&self.y, [d, u], y));
        let z = |j: usize, i: usize| self.z[j * self.x.len() + i];
        let row = |j| z(j, l) + (z(j, r) - z(j, l)) * s;
        self.scale * (row(d) + (row(u) - row(d)) * t)
    }
}
fn p_bilinear() -> InputParameters {
    none()
        .def(
            "data_file",
            Ty::Str,
            "",
            "File holding csv data for use with PiecewiseBilinear",
        )
        .opt("x", Ty::Reals, "The x abscissa values")
        .opt("y", Ty::Reals, "The y abscissa values")
        .opt("z", Ty::Reals, "The ordinate values")
        .def("axis", Ty::Int, -1, "The axis used (0, 1, or 2 for x, y, or z).")
        .def("xaxis", Ty::Int, -1, "The coordinate used for x-axis data (0, 1, or 2 for x, y, or z).")
        .def("yaxis", Ty::Int, -1, "The coordinate used for y-axis data (0, 1, or 2 for x, y, or z).")
        .def("scale_factor", Ty::Real, 1.0, "Scale factor to be applied to the axis, yaxis, or xaxis values")
        .def("radial", Ty::Bool, false, "Set to true if you want to interpolate along a radius rather that along a specific axis, and note that you have to define xaxis and yaxis in the input file")
}
fn bilinear(b: &mut Build) -> Result<FunctionRef> {
    let p = b.p;
    let own = |s: &str| p.obj_err(format_args!("In PiecewiseBilinear {}: {s}", p.name));
    let axis = |n: &str| -> Result<Option<usize>> {
        let k = p.ints(n)?.first().copied().unwrap_or(-1);
        Ok(usize::try_from(k).ok().filter(|k| *k < 3))
    };
    let (one, xaxis, yaxis) = (axis("axis")?, axis("xaxis")?, axis("yaxis")?);
    let at = match (one, xaxis, yaxis, p.bool("radial")?) {
        (None, None, None, _) => {
            return Err(own(
                "None of axis, yaxis, or xaxis properly defined.  Allowable range is 0-2",
            ));
        }
        (Some(_), Some(_), _, _) | (Some(_), _, Some(_), _) => {
            return Err(own("Cannot define axis with either yaxis or xaxis"));
        }
        (_, Some(x), Some(y), true) => [Take::Radius(x, y), Take::Time],
        (.., true) => {
            return Err(own("yaxis and xaxis must be defined when radial = true"));
        }
        (Some(k), ..) | (_, Some(k), None, _) => [Take::Axis(k), Take::Time],
        (_, Some(x), Some(y), _) => [Take::Axis(x), Take::Axis(y)],
        (_, None, Some(y), _) => [Take::Time, Take::Axis(y)],
    };
    let given = ["x", "y", "z"].map(|n| p.is_set(n));
    let file = p.str("data_file")?;
    let (x, y, z) = if file.is_empty() {
        if given.contains(&false) {
            return Err(p.obj_err("In PiecewiseBilinear: 'x' and 'y' and 'z' must be specified if any one is specified or no 'data_file' is specified."));
        }
        (p.reals("x")?, p.reals("y")?, p.reals("z")?)
    } else if given.contains(&true) {
        return Err(p.obj_err(
            "In PiecewiseBilinear: Cannot specify 'data_file' and 'x', 'y', or 'z' together.",
        ));
    } else {
        table(b, &file)?
    };
    if z.len() != x.len() * y.len() {
        return Err(p.obj_err(
            "In PiecewiseBilinear: Size of z should be the size of x times the size of y.",
        ));
    }
    if z.is_empty() {
        return Err(own("the table is empty"));
    }
    Ok(Arc::new(Bilinear {
        at,
        x,
        y,
        z,
        scale: p.real("scale_factor")?,
    }))
}
/// Reads the abscissae `x` from the first line, and `y` and a row of values from every other.
fn table(b: &Build, file: &str) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>)> {
    let fail = |s: std::fmt::Arguments| b.p.obj_err(format_args!("{} : {s}", b.p.name));
    let text = std::fs::read_to_string(b.env.dir.join(file))
        .map_err(|_| fail(format_args!("Error opening file '{file}'.")))?;
    let (mut x, mut y, mut z) = (Vec::new(), Vec::new(), Vec::new());
    for (i, line) in text.lines().enumerate() {
        let words = line.split([',', ' ']).map(str::trim);
        let row: Option<Vec<f64>> = (words.filter(|w| !w.is_empty()))
            .map(|w| w.parse().ok())
            .collect();
        let row = row.ok_or_else(|| {
            let n = i + 1;
            fail(format_args!("Error parsing file '{file}' on line {n}"))
        })?;
        if i == 0 {
            x = row;
            continue;
        }
        if row.len() != x.len() + 1 {
            return Err(fail(format_args!(
                "Read {} columns of data but expected {} columns in line {}",
                row.len(),
                x.len() + 1,
                i + 1
            )));
        }
        y.push(row[0]);
        z.extend(&row[1..]);
    }
    Ok((x, y, z))
}

type P = Result<Postprocessor>;
fn general(g: General) -> P {
    Ok(Postprocessor::General(g))
}
fn steps(_: &mut Build) -> P {
    general(General::Of(Box::new(|c| Ok(c.step as f64))))
}
fn most_dofs(_: &mut Build) -> P {
    general(General::MostDofs)
}
fn points(_: &mut Build) -> P {
    general(General::Points)
}
fn p_count() -> InputParameters {
    none()
        .req(
            "variable",
            Ty::Str,
            "The name of the variable to conduct a comparison for",
        )
        .opt(
            "subdomain",
            Ty::Str,
            "The subdomain that the variable lives on",
        )
        .def("value", Ty::Real, 0, "The value to compare against")
        .def(
            "comparator",
            Ty::Enum("greater less"),
            "greater",
            "The comparison to perform between the variable and the provided value",
        )
}
fn count(b: &mut Build) -> P {
    let block = match b.p.is_set("subdomain") {
        true => {
            let name = b.p.str("subdomain")?;
            let same = |x: &&(i32, String)| x.1 == name || x.0.to_string() == name;
            let found = b.env.blocks.iter().find(same);
            let unknown = || {
                b.p.err(
                    "subdomain",
                    format_args!("the block '{name}' does not exist"),
                )
            };
            Some(found.ok_or_else(unknown)?.0)
        }
        false => None,
    };
    general(General::Count {
        v: b.variable()?,
        block,
        value: b.p.real("value")?,
        greater: b.p.option("comparator")? == "GREATER",
    })
}

const fn kernel(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> Obj) -> Class {
    Class::new(name, Base::Kernel, p, Builder::Weak(b))
}
const fn pp(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> P) -> Class {
    Class::new(name, Base::Postprocessor, p, Builder::Postprocessor(b))
}
type A = fn(&mut Build) -> Result<Box<dyn Aux>>;
const fn aux(name: &'static str, p: fn() -> InputParameters, b: A) -> Class {
    Class::new(name, Base::AuxKernel, p, Builder::Aux(b))
}
pub(crate) const CLASSES: &[Class] = &[
    aux("ElementIDAux", none, element_id),
    aux("ElementLengthAux", p_length, length),
    aux("ContainsPointAux", p_contains, contains),
    aux("VolumeAux", none, volume_aux),
    aux("CopyValueAux", p_copy, copy),
    aux("CoupledGradAux", p_along, grad_along),
    kernel("Convection", p_velocity, convection),
    kernel(
        "CoupledConvection",
        p_coupled_convection,
        coupled_convection,
    ),
    kernel("MatConvection", p_mat_convection, mat_convection),
    kernel("DiffMKernel", p_diff_m, diff_m),
    kernel("OptionallyCoupledForce", p_force, force),
    Class::new(
        "OutflowBC",
        Base::IntegratedBc,
        p_velocity,
        Builder::Weak(outflow),
    ),
    Class::new(
        "ProjectionAux",
        Base::AuxKernel,
        p_projection,
        Builder::Aux(projection),
    ),
    Class::new(
        "PiecewiseFunction",
        Base::Function,
        p_pieces,
        Builder::Function(pieces),
    ),
    Class::new(
        "PiecewiseBilinear",
        Base::Function,
        p_bilinear,
        Builder::Function(bilinear),
    ),
    pp("NumTimeSteps", none, steps),
    pp("MaxVarNDofsPerElemPP", none, most_dofs),
    pp("NumElemQPs", none, points),
    pp("GreaterThanLessThanPostprocessor", p_count, count),
];

#[cfg(test)]
mod tests {
    use super::around;

    #[test]
    fn intervals_of_a_table() {
        let x = [0.0, 1.0, 3.0];
        let at = |v| around(&x, v);
        assert_eq!([at(-1.0), at(0.0), at(9.0)], [[0, 0], [0, 0], [2, 2]]);
        assert_eq!([at(0.5), at(1.0), at(2.0)], [[0, 1], [1, 1], [1, 2]]);
    }
}

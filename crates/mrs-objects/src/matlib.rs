// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Materials that build vectors, tensors, tables and sums, and the material objects of MOOSE's
//! test application, among them those with memory.

use crate::build::{Base, Build, Builder, Class, Kind};
use crate::functions::FunctionRef;
use crate::materials::derivative_name;
use crate::{Aux, Coupled, Ctx, Flux, Material, MaterialObj, PpRef, Prop, Qp, Weak, WeakObj};
use mrs_ad::Scalar;
use mrs_core::Result;
use mrs_params::{InputParameters, Ty};

type R = Result<Box<dyn MaterialObj>>;
type W = Result<Box<dyn WeakObj>>;
type A = Result<Box<dyn Aux>>;

fn none() -> InputParameters {
    InputParameters::new()
}

/// Constants, whatever they stand for.
struct Constants(Vec<f64>);
impl Material for Constants {
    fn eval<T: Scalar>(&self, _: &Ctx, _: &Qp<T>, out: &mut [T]) {
        for (o, &v) in out.iter_mut().zip(&self.0) {
            *o = T::cst(v);
        }
    }
}
/// Functions of space and time.
struct Functions(Vec<FunctionRef>);
impl Material for Functions {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>, out: &mut [T]) {
        for (o, f) in out.iter_mut().zip(&self.0) {
            *o = T::cst(f.value(c, &q.p));
        }
    }
}
/// Copies of other properties.
struct Copies(Vec<Prop>);
impl Material for Copies {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>, out: &mut [T]) {
        for (o, &p) in out.iter_mut().zip(&self.0) {
            *o = q.prop(p);
        }
    }
}

/// `CoupledValueFunctionMaterial`: a function of up to four variables in place of x, y, z, t.
struct ValueFunction(FunctionRef, Vec<(Coupled, usize)>);
impl Material for ValueFunction {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>, out: &mut [T]) {
        let (mut p, mut at) = ([0.0; 3], Ctx { t: 0.0, ..*c });
        for &(v, k) in &self.1 {
            let v = q.val(v).val();
            match p.get_mut(k) {
                Some(x) => *x = v,
                None => at.t = v,
            }
        }
        let g = self.0.gradient(&at, &p);
        out[0] = T::cst(self.0.value(&at, &p));
        for &(v, k) in &self.1 {
            let v = q.val(v);
            let slope = match g.get(k) {
                Some(&s) => s,
                None => self.0.time_derivative(&at, &p),
            };
            out[0] += (v - T::cst(v.val())) * T::cst(slope);
        }
    }
}
fn p_value_function() -> InputParameters {
    none()
        .req(
            "function",
            Ty::Str,
            "Coupled function to evaluate with values from v",
        )
        .opt("parameter_order", Ty::Multi("X Y Z T"), "If provided, an entry per couple variable specifies the function argument it should apply to.")
        .req("prop_name", Ty::Str, "Output property name")
        .opt("v", Ty::Strs, "List of up to four coupled variables that are substituted for x,y,z, and t in the coupled function (or the order chosen using the `parameter_order` parameter)")
}
fn value_function(b: &mut Build) -> R {
    let v = b.coupled_list("v")?;
    if v.len() > 4 {
        return Err(b.p.err("v", "Couple a maximum of four variables"));
    }
    let mut order: Vec<usize> = (b.p.strs("parameter_order").iter())
        .filter_map(|s| {
            ["x", "y", "z", "t"]
                .iter()
                .position(|n| s.eq_ignore_ascii_case(n))
        })
        .collect();
    if order.is_empty() {
        order = (0..v.len()).collect();
    }
    if order.len() != v.len() {
        return Err(b.p.err("parameter_order", "Specify either as many items as coupled variables, or none at all for the default order of x,y,z,t."));
    }
    if (1..order.len()).any(|i| order[..i].contains(&order[i])) {
        return Err(b
            .p
            .err("parameter_order", "You must not repeat any positions."));
    }
    b.declare(&b.p.str("prop_name")?, 1)?;
    let f = b.function("function")?;
    Ok(Box::new(ValueFunction(
        f,
        v.into_iter().zip(order).collect(),
    )))
}

/// `CoupledGradientMaterial`: k grad u.
struct Gradient(Coupled, Prop);
impl Material for Gradient {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>, out: &mut [T]) {
        let k = q.prop(self.1);
        out.copy_from_slice(&q.grad(self.0).map(|g| g * k));
    }
}
fn p_gradient() -> InputParameters {
    none()
        .req("gradient_material_name", Ty::Str, "Name of gradient material property equal to the gradient of the coupled variable gradient times the scalar.")
        .def("scalar_property_factor", Ty::Str, 1.0, "Scalar material property acting as a factor in the output gradient material property.")
        .req("coupled_variable", Ty::Str, "The coupled variable to take the gradient of")
        .unported(&["grad_mat_prop", "u"])
}
fn gradient(b: &mut Build) -> R {
    b.declare(&b.p.str("gradient_material_name")?, 3)?;
    let k = b.prop("scalar_property_factor")?;
    Ok(Box::new(Gradient(b.coupled("coupled_variable")?, k)))
}

/// `PiecewiseLinearInterpolationMaterial`: a table in a variable. The version without AD also
/// declares the derivative.
struct Table {
    var: Coupled,
    x: Vec<f64>,
    y: Vec<f64>,
    scale: f64,
    extrap: bool,
}
impl Material for Table {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>, out: &mut [T]) {
        let (x, y, n) = (&self.x, &self.y, self.x.len());
        let v = q.val(self.var);
        let i = if v.val() < x[0] {
            0
        } else if v.val() >= x[n - 1] {
            n.saturating_sub(2)
        } else {
            x.partition_point(|&s| s <= v.val()).saturating_sub(1)
        };
        let outside = v.val() < x[0] || v.val() >= x[n - 1];
        let (value, slope) = if n == 1 || outside && !self.extrap {
            let end = if v.val() < x[0] { 0 } else { n - 1 };
            (T::cst(y[end]), 0.0)
        } else {
            let k = (y[i + 1] - y[i]) / (x[i + 1] - x[i]);
            (T::cst(y[i]) + (v - T::cst(x[i])) * T::cst(k), k)
        };
        out[0] = value * T::cst(self.scale);
        if let Some(o) = out.get_mut(1) {
            *o = T::cst(self.scale * slope);
        }
    }
}
fn p_table() -> InputParameters {
    none()
        .req(
            "property",
            Ty::Str,
            "The name of the property this material will compute",
        )
        .req(
            "variable",
            Ty::Str,
            "The name of the variable whose value is used as the abscissa in the interpolation",
        )
        .opt("x", Ty::Reals, "The abscissa values")
        .opt("y", Ty::Reals, "The ordinate values")
        .opt(
            "xy_data",
            Ty::Reals,
            "All function data, supplied in abscissa, ordinate pairs",
        )
        .def(
            "scale_factor",
            Ty::Real,
            1.0,
            "Scale factor to be applied to the ordinate values",
        )
        .def(
            "extrapolation",
            Ty::Bool,
            false,
            "Use linear extrapolation to evaluate points that lie outside given data set domain. ",
        )
}
fn table_of(b: &mut Build, ad: bool) -> R {
    let class = if ad {
        ""
    } else {
        "PiecewiseLinearInterpolationMaterial "
    };
    let fail = |t: &str| Err(b.p.obj_err(format_args!("In {class}{}: {t}", b.p.name)));
    let (mut x, mut y) = (b.p.reals("x")?, b.p.reals("y")?);
    if b.p.is_set("x") != b.p.is_set("y") {
        return fail("Both 'x' and 'y' must be specified if either one is specified.");
    }
    if b.p.is_set("xy_data") {
        if b.p.is_set("x") {
            return fail("Cannot specify 'x', 'y', and 'xy_data' together.");
        }
        let xy = b.p.reals("xy_data")?;
        if xy.len() % 2 != 0 {
            return fail("Length of data provided in 'xy_data' must be a multiple of 2.");
        }
        (x, y) = xy.chunks_exact(2).map(|c| (c[0], c[1])).unzip();
    }
    if x.len() != y.len() {
        return fail("Vectors are not the same length");
    }
    if x.is_empty() {
        return fail("Trying to evaluate an empty LinearInterpolation");
    }
    if let Some(i) = (1..x.len()).find(|&i| x[i] <= x[i - 1]) {
        return fail(&format!(
            "x-values are not strictly increasing: x[{}]: {} x[{i}]: {}",
            i - 1,
            x[i - 1],
            x[i]
        ));
    }
    let var = b.coupled("variable")?;
    let name = b.p.str("property")?;
    b.declare(&name, 1)?;
    if !ad && !matches!(var, Coupled::Const(_)) {
        b.declare(&derivative_name(&name, &[b.p.str("variable")?]), 1)?;
    }
    Ok(Box::new(Table {
        var,
        x,
        y,
        scale: b.p.real("scale_factor")?,
        extrap: b.p.bool("extrapolation")?,
    }))
}
fn table(b: &mut Build) -> R {
    table_of(b, false)
}
fn ad_table(b: &mut Build) -> R {
    table_of(b, true)
}

/// `DerivativeSumMaterial`: a weighted sum of properties, and of their derivatives.
struct Sum(Vec<f64>, Vec<Vec<Prop>>);
impl Material for Sum {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>, out: &mut [T]) {
        for (o, props) in out.iter_mut().zip(&self.1) {
            *o = T::cst(0.0);
            for (&p, &k) in props.iter().zip(&self.0) {
                *o += q.prop(p) * T::cst(k);
            }
        }
    }
}
fn p_sum() -> InputParameters {
    none()
        .def(
            "property_name",
            Ty::Str,
            "F",
            "Name of the parsed material property",
        )
        .def(
            "derivative_order",
            Ty::Uint,
            3,
            "Maximum order of derivatives taken (2 or 3)",
        )
        .range(
            "derivative_order",
            "derivative_order>=2 & derivative_order<=3",
        )
        .opt(
            "sum_materials",
            Ty::Strs,
            "Base name of the parsed sum material property",
        )
        .req(
            "coupled_variables",
            Ty::Strs,
            "Vector of names of variables being summed",
        )
        .opt(
            "prefactor",
            Ty::Reals,
            "Prefactor to multiply the sum term with.",
        )
        // upstream reads `constant` and does not use it
        .def(
            "constant",
            Ty::Real,
            0.0,
            "Constant to be added to the prefactor multiplied sum.",
        )
        // only an additional check of the input
        .ignored(&["validate_coupling"])
        .unported(&["f_name", "third_derivatives", "displacement_gradients"])
}
fn sum(b: &mut Build) -> R {
    let from = b.p.strs("sum_materials");
    if from.is_empty() {
        return Err(b.p.obj_err(format_args!(
            "Please supply at least one material to sum in DerivativeSumMaterial {}",
            b.p.name
        )));
    }
    let mut factors = b.p.reals("prefactor")?;
    if factors.is_empty() {
        factors = vec![1.0; from.len()];
    }
    if factors.len() != from.len() {
        return Err(b
            .p
            .obj_err("Supply the same number of sum materials and prefactors."));
    }
    let vars = b.p.strs("coupled_variables");
    if (1..vars.len()).any(|i| vars[..i].contains(&vars[i])) {
        return Err(b
            .p
            .obj_err("A nonlinear variable can only be coupled in once."));
    }
    let vars: Vec<String> = (vars.into_iter().zip(b.coupled_list("coupled_variables")?))
        .filter(|v| !matches!(v.1, Coupled::Const(_)))
        .map(|v| v.0)
        .collect();
    let name = b.p.str("property_name")?;
    b.declare(&name, 1)?;
    let mut all = vec![
        from.iter()
            .map(|f| b.prop_named(f))
            .collect::<Result<_>>()?,
    ];
    let mut level: Vec<(usize, Vec<String>)> = vec![(0, Vec::new())];
    for _ in 0..b.p.uint("derivative_order")? {
        let mut next = Vec::new();
        for (first, by) in &level {
            for (i, v) in vars.iter().enumerate().skip(*first) {
                let mut by = by.clone();
                by.push(v.clone());
                b.declare(&derivative_name(&name, &by), 1)?;
                let of = |f: &String| b.prop_or_zero(&derivative_name(f, &by));
                all.push(from.iter().map(of).collect::<Result<_>>()?);
                next.push((i, by));
            }
        }
        level = next;
    }
    Ok(Box::new(Sum(factors, all)))
}

/// `MaterialADConverter`; here every property carries derivatives, so it copies.
fn p_converter() -> InputParameters {
    none()
        .opt(
            "reg_props_in",
            Ty::Strs,
            "The names of the regular material properties to convert to AD properties",
        )
        .opt(
            "ad_props_out",
            Ty::Strs,
            "The names of the output AD properties",
        )
        .opt(
            "ad_props_in",
            Ty::Strs,
            "The names of the AD material properties to convert to regular properties",
        )
        .opt(
            "reg_props_out",
            Ty::Strs,
            "The names of the output regular properties",
        )
        .def(
            "intra_convert",
            Ty::Bool,
            false,
            "Whether to allow intra conversion, e.g. regular->regular, ad->ad",
        )
}
fn converter(b: &mut Build) -> R {
    let intra = b.p.bool("intra_convert")?;
    let mut copies = Vec::new();
    for (from, to) in [
        ("reg_props_in", ["ad_props_out", "reg_props_out"]),
        ("ad_props_in", ["reg_props_out", "ad_props_out"]),
    ] {
        let to = to[usize::from(intra)];
        let kind = |p: &str| if p.starts_with("ad") { "AD" } else { "regular" };
        let (names, out) = (b.p.strs(from), b.p.strs(to));
        if names.len() != out.len() {
            return Err(b.p.err(to, format_args!(
                "The number of output {} properties must match the number of input {} properties, which is {}",
                kind(to), kind(from), names.len()
            )));
        }
        for (n, o) in names.iter().zip(&out) {
            copies.push(b.prop_named(n)?);
            b.declare(o, 1)?;
        }
    }
    Ok(Box::new(Copies(copies)))
}

/// Components, row by row, of a tensor given by 1, 3, 6 or 9 entries
/// (`RankTwoTensor::fillFromInputVector`).
pub fn tensor_entries<V: Clone>(b: &Build, v: &[V], zero: V) -> Result<Vec<V>> {
    let at: [usize; 9] = match v.len() {
        1 => [0, 9, 9, 9, 0, 9, 9, 9, 0],
        3 => [0, 9, 9, 9, 1, 9, 9, 9, 2],
        6 => [0, 5, 4, 5, 1, 3, 4, 3, 2],
        9 => [0, 3, 6, 1, 4, 7, 2, 5, 8],
        _ => return Err(b.p.obj_err("Please check the number of entries in the input vector for building a RankTwoTensorTempl. It must be 1, 3, 6, or 9")),
    };
    Ok(at.map(|i| v.get(i).unwrap_or(&zero).clone()).to_vec())
}
fn p_tensor(name: &'static str, ty: Ty, doc: &'static str) -> InputParameters {
    none().req(name, ty, doc).req(
        "tensor_name",
        Ty::Str,
        "Name of the tensor material property to be created",
    )
}
fn p_constant_tensor() -> InputParameters {
    let doc = "Vector of values defining the constant rank two tensor";
    p_tensor("tensor_values", Ty::Reals, doc).only(&[("constant_on", "SUBDOMAIN")])
}
fn constant_tensor(b: &mut Build) -> R {
    let v = tensor_entries(b, &b.p.reals("tensor_values")?, 0.0)?;
    b.declare_as(&b.p.str("tensor_name")?, Kind::Tensor, 9)?;
    Ok(Box::new(Constants(v)))
}
fn constant_symmetric(b: &mut Build) -> R {
    let v = b.p.reals("tensor_values")?;
    let r = std::f64::consts::SQRT_2;
    let v = match v[..] {
        [a] => vec![a, a, a, 0.0, 0.0, 0.0],
        [x, y, z] => vec![x, y, z, 0.0, 0.0, 0.0],
        [x, y, z, yz, xz, xy] => vec![x, y, z, r * yz, r * xz, r * xy],
        _ => return Err(b.p.obj_err("Please check the number of entries in the input vector for building a SymmetricRankTwoTensorTempl. It must be 1, 3, 6")),
    };
    b.declare_as(&b.p.str("tensor_name")?, Kind::Sym, 6)?;
    Ok(Box::new(Constants(v)))
}
fn p_function_tensor() -> InputParameters {
    let doc = "Vector of Function names defining the rank two tensor";
    p_tensor("tensor_functions", Ty::Strs, doc)
}
fn function_list(b: &Build, param: &str) -> Result<Vec<FunctionRef>> {
    let names = b.p.strs(param);
    names.iter().map(|n| b.function_named(param, n)).collect()
}
fn function_tensor(b: &mut Build) -> R {
    let f = function_list(b, "tensor_functions")?;
    let f = tensor_entries(b, &f, b.function_named("tensor_functions", "0")?)?;
    b.declare_as(&b.p.str("tensor_name")?, Kind::Tensor, 9)?;
    Ok(Box::new(Functions(f)))
}
fn p_component_tensor() -> InputParameters {
    none()
        .opt("tensor_name", Ty::Str, "Name of output tensor")
        .req(
            "tensor_values",
            Ty::Strs,
            "9 tensor components (row-major) as material property names or constants",
        )
}
fn component_tensor(b: &mut Build) -> R {
    let v = b.p.strs("tensor_values");
    if v.len() != 9 {
        return Err(b.p.err("tensor_values", "Must provide exactly 9 values"));
    }
    let v = v.iter().map(|n| b.prop_named(n)).collect::<Result<_>>()?;
    b.declare_as(&b.p.str("tensor_name")?, Kind::Tensor, 9)?;
    Ok(Box::new(Copies(v)))
}
fn p_real_vector() -> InputParameters {
    none()
        .req(
            "vector_values",
            Ty::Point,
            "Values defining the constant vector",
        )
        .req(
            "vector_name",
            Ty::Str,
            "Name of the vector material property to be created",
        )
        .only(&[("constant_on", "SUBDOMAIN")])
}
fn real_vector(b: &mut Build) -> R {
    b.declare(&b.p.str("vector_name")?, 3)?;
    Ok(Box::new(Constants(b.p.point("vector_values")?.to_vec())))
}
fn p_lists() -> InputParameters {
    none()
        .req(
            "prop_names",
            Ty::Strs,
            "The names of the properties this material will have",
        )
        .req(
            "prop_values",
            Ty::Str,
            "The values associated with the named properties. ",
        )
        .only(&[("constant_on", "SUBDOMAIN")])
}
fn lists(b: &mut Build) -> R {
    let (names, text) = (b.p.strs("prop_names"), b.p.str("prop_values")?);
    let lists: Vec<&str> = text.split(';').collect();
    if names.len() != lists.len() {
        return Err(b.p.err("prop_values", format_args!("Number of vector property names ({}) does not match the number of vectors of property values ({})", names.len(), lists.len())));
    }
    let mut all = Vec::new();
    for (n, l) in names.iter().zip(lists) {
        let v: Vec<f64> = (l.split_whitespace())
            .map(|s| {
                s.parse()
                    .map_err(|_| b.p.err("prop_values", format_args!("cannot convert '{s}'")))
            })
            .collect::<Result<_>>()?;
        b.declare_as(n, Kind::List(true), v.len())?;
        all.extend(v);
    }
    Ok(Box::new(Constants(all)))
}
fn p_function_vector() -> InputParameters {
    none()
        .opt("prop_names", Ty::Strs, "The names of the properties this material will have")
        .opt("prop_values", Ty::Strs, "The corresponding names of the functions that are going to provide the values for the variables, minor ordering by component")
}
fn function_vector(b: &mut Build) -> R {
    let names = b.p.strs("prop_names");
    let f = function_list(b, "prop_values")?;
    if names.len() * 3 != f.len() {
        return Err(b.p.obj_err(format_args!("Number of prop_names ({}) times the libmesh dimension (3) must match the number of prop_values ({}) for a GenericFunctionVectorMaterial!", names.len(), f.len())));
    }
    for n in &names {
        b.declare(n, 3)?;
    }
    Ok(Box::new(Functions(f)))
}
/// `VectorFromComponentVariablesMaterial`.
struct Values(Vec<Coupled>);
impl Material for Values {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>, out: &mut [T]) {
        for (o, &v) in out.iter_mut().zip(&self.0) {
            *o = q.val(v);
        }
    }
}
fn p_variables() -> InputParameters {
    none()
        .req(
            "vector_prop_name",
            Ty::Str,
            "The name to give the declared vector material property",
        )
        .req("u", Ty::Str, "x-component")
        .def("v", Ty::Str, 0, "y-component")
        .def("w", Ty::Str, 0, "z-component")
}
fn variables(b: &mut Build) -> R {
    b.declare(&b.p.str("vector_prop_name")?, 3)?;
    let v = ["u", "v", "w"].iter().map(|n| b.coupled(n));
    Ok(Box::new(Values(v.collect::<Result<_>>()?)))
}

// ---- test application ----

/// `OutputTestMaterial`: a property of every type.
struct Every(Coupled, f64);
impl Material for Every {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>, out: &mut [T]) {
        let u = q.val(self.0);
        let v = T::cst((u.val() + 0.5).floor());
        let (x, y) = (q.p[0].ceil(), q.p[1].ceil());
        out[0] = v + T::cst(y + x + self.1);
        let vec = [v + T::cst(x), v + T::cst(y), T::cst(0.0)];
        out[1..4].copy_from_slice(&vec);
        let zero = T::cst(0.0);
        let t = [
            v,
            T::cst(x * y),
            zero,
            T::cst(-x * y),
            T::cst(y * y),
            zero,
            zero,
            zero,
            zero,
        ];
        out[4..13].copy_from_slice(&t);
        out[13..22].copy_from_slice(&t);
        let part = u * T::cst(0.1);
        for n in 0..81 {
            let digits = n / 27 * 1000 + n / 9 % 3 * 100 + n / 3 % 3 * 10 + n % 3;
            out[22 + n] = part + T::cst(digits as f64);
        }
        for n in 0..6 {
            out[103 + n] = part + T::cst(n as f64);
        }
        for n in 0..36 {
            out[109 + n] = part + T::cst((n / 6 * 10 + n % 6) as f64);
        }
        if out.len() > 145 {
            out[145..147].copy_from_slice(&vec[..2]);
        }
    }
}
const EVERY: [(&str, &str, Kind, usize, &str); 7] = [
    (
        "real_property_name",
        "real_property",
        Kind::Real,
        1,
        "The name of the scalar real property",
    ),
    (
        "vector_property_name",
        "vector_property",
        Kind::Vector,
        3,
        "The name of the vector real property",
    ),
    (
        "tensor_property_name",
        "tensor_property",
        Kind::Tensor,
        9,
        "The name of the tensor real property",
    ),
    (
        "ranktwotensor_property_name",
        "ranktwotensor_property",
        Kind::Tensor,
        9,
        "The name of the rank two tensor property",
    ),
    (
        "rankfourtensor_property_name",
        "rankfourtensor_property",
        Kind::Tensor4,
        81,
        "The name of the rank four tensor property",
    ),
    (
        "symmetricranktwotensor_property_name",
        "symmetricr2t_property",
        Kind::Sym,
        6,
        "The name of the symmetric rank two tensor property",
    ),
    (
        "symmetricrankfourtensor_property_name",
        "symmetricr4t_property",
        Kind::Sym4,
        36,
        "The name of the symmetric rank four tensor property",
    ),
];
fn p_every() -> InputParameters {
    let p = none()
        .opt(
            "stdvector_property_name",
            Ty::Str,
            "The name of the standard vector property",
        )
        .def(
            "real_factor",
            Ty::Real,
            0,
            "Add this factor to all of the scalar real material property",
        )
        .opt(
            "variable",
            Ty::Str,
            "Variable to use for making this test material more complicated",
        );
    EVERY.iter().fold(p, |p, e| p.def(e.0, Ty::Str, e.1, e.4))
}
fn every(b: &mut Build) -> R {
    for (param, _, kind, size, _) in EVERY {
        b.declare_as(&b.p.str(param)?, kind, size)?;
    }
    if b.p.is_set("stdvector_property_name") {
        b.declare_as(&b.p.str("stdvector_property_name")?, Kind::List(false), 2)?;
    }
    let v = if b.p.is_set("variable") {
        b.coupled("variable")?
    } else {
        Coupled::Const(0.0)
    };
    Ok(Box::new(Every(v, b.p.real("real_factor")?)))
}

/// A material that starts from `start`, and continues from its old value.
struct Memory {
    start: Start,
    old: Vec<Prop>,
    older: Vec<Prop>,
    rule: Rule,
}
enum Start {
    Constants(Vec<f64>),
    Variable(Coupled),
    /// t_step + x y
    Product,
}
enum Rule {
    /// The product with a number.
    Times(f64),
    /// The sum with x + y.
    Place,
    /// The sum with one.
    One,
    /// The sum of the last two.
    Fibonacci,
    Keep,
}
impl Material for Memory {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>, out: &mut [T]) {
        for (i, o) in out.iter_mut().enumerate() {
            let old = q.prop(self.old[i]);
            *o = match self.rule {
                Rule::Times(k) => old * T::cst(k),
                Rule::Place => old + T::cst(q.p[0] + q.p[1]),
                Rule::One => old + T::cst(1.0),
                Rule::Fibonacci => old + q.prop(self.older[i]),
                Rule::Keep => old,
            };
        }
    }
    fn init(&self, c: &Ctx, q: &Qp<f64>, out: &mut [f64]) {
        for (i, o) in out.iter_mut().enumerate() {
            *o = match &self.start {
                Start::Constants(v) => v[i],
                Start::Variable(v) => q.val(*v),
                Start::Product => c.step as f64 + q.p[0] * q.p[1],
            };
        }
    }
}
fn memory(b: &mut Build, names: &[String], start: Start, rule: Rule) -> R {
    let (mut old, mut older) = (Vec::new(), Vec::new());
    for n in names {
        b.declare(n, 1)?;
        old.push(b.prop_past(n, 0)?);
        if let Rule::Fibonacci = rule {
            older.push(b.prop_past(n, 1)?);
        }
    }
    Ok(Box::new(Memory {
        start,
        old,
        older,
        rule,
    }))
}
fn p_place() -> InputParameters {
    none().def(
        "initial_diffusivity",
        Ty::Real,
        0.5,
        "The Initial Diffusivity",
    )
}
fn p_times() -> InputParameters {
    p_place().def(
        "multiplier",
        Ty::Real,
        2,
        "The factor to multiply at each step",
    )
}
fn times(b: &mut Build) -> R {
    let start = Start::Constants(vec![b.p.real("initial_diffusivity")?]);
    let rule = Rule::Times(b.p.real("multiplier")?);
    memory(b, &["diffusivity".into()], start, rule)
}
fn place(b: &mut Build) -> R {
    let start = Start::Constants(vec![b.p.real("initial_diffusivity")?]);
    memory(b, &["diffusivity".into()], start, Rule::Place)
}
fn spatial(b: &mut Build) -> R {
    memory(
        b,
        &["thermal_conductivity".into()],
        Start::Product,
        Rule::One,
    )
}
fn p_fibonacci() -> InputParameters {
    none()
        .opt(
            "prop_names",
            Ty::Strs,
            "The names of the properties this material will have",
        )
        .opt(
            "prop_values",
            Ty::Reals,
            "The values associated with the named properties",
        )
        // upstream takes nodal values by the number of the quadrature point
        .unported(&["coupled"])
}
fn fibonacci(b: &mut Build) -> R {
    let (names, values) = (b.p.strs("prop_names"), b.p.reals("prop_values")?);
    if names.len() != values.len() {
        return Err(b.p.obj_err(
            "Number of prop_names must match the number of prop_values for StatefulTest material!",
        ));
    }
    memory(b, &names, Start::Constants(values), Rule::Fibonacci)
}
fn p_zero() -> InputParameters {
    none().req(
        "property_name",
        Ty::Str,
        "Name of porosity material property",
    )
}
fn zero(b: &mut Build) -> R {
    let name = b.p.str("property_name")?;
    memory(b, &[name], Start::Constants(vec![0.0]), Rule::Times(0.0))
}

/// `VarCouplingMaterial` without memory.
struct Affine(Coupled, f64, f64);
impl Material for Affine {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>, out: &mut [T]) {
        out[0] = T::cst(self.1) + q.val(self.0) * T::cst(self.2);
    }
}
fn p_affine() -> InputParameters {
    none()
        .req("var", Ty::Str, "The variable to be coupled in")
        .def("base", Ty::Real, 0.0, "The baseline of the property")
        .def("coef", Ty::Real, 1.0, "The linear coefficient of the coupled var")
        .def("declare_old", Ty::Bool, false, "When True the old value for the material property is declared.")
        // the solution itself is the only vector that can be read
        .only(&[("tag", "SOLUTION")])
        .def("use_tag", Ty::Bool, true, "Whether the coupled value should come from a tag. If false, then we use an ordinary coupled value.")
        .def("coupled_prop_name", Ty::Str, "diffusion", "The name of the material property that this material declares.")
}
fn affine(b: &mut Build) -> R {
    let (v, name) = (b.coupled("var")?, b.p.str("coupled_prop_name")?);
    if b.p.bool("declare_old")? {
        return memory(b, &[name], Start::Variable(v), Rule::Keep);
    }
    b.declare(&name, 1)?;
    Ok(Box::new(Affine(v, b.p.real("base")?, b.p.real("coef")?)))
}

/// `ImplicitStateful`: another property one or two steps ago.
struct Implicit(Prop, bool);
impl Material for Implicit {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>, out: &mut [T]) {
        let step = if self.1 { c.step as f64 } else { 0.0 };
        out[0] = q.prop(self.0) + T::cst(step);
    }
    fn init(&self, _: &Ctx, _: &Qp<f64>, out: &mut [f64]) {
        out[0] = 0.0;
    }
}
fn p_implicit() -> InputParameters {
    none()
        .req("prop_name", Ty::Str, "name of property to be generated by this material")
        .req("coupled_prop_name", Ty::Str, "name of a property for which Old/Older stateful values will be used as prop_name's value")
        .req("add_time", Ty::Bool, "true to add the current sim time to the value of the prop_name property")
        .req("older", Ty::Bool, "true to use couple_prop_name older values instead of old")
}
fn implicit(b: &mut Build) -> R {
    b.declare(&b.p.str("prop_name")?, 1)?;
    let age = usize::from(b.p.bool("older")?);
    let p = b.prop_past(&b.p.str("coupled_prop_name")?, age)?;
    Ok(Box::new(Implicit(p, b.p.bool("add_time")?)))
}
fn p_bad() -> InputParameters {
    none().def(
        "get_older",
        Ty::Bool,
        false,
        "true to retrieve older property instead of old",
    )
}
fn bad(b: &mut Build) -> R {
    let age = usize::from(b.p.bool("get_older")?);
    b.prop_past("nonexistingpropertyname", age)?;
    Ok(Box::new(Constants(Vec::new())))
}

/// `CoupledMaterial`: 4 / p.
struct Inverse(Prop);
impl Material for Inverse {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>, out: &mut [T]) {
        out[0] = T::cst(4.0) / q.prop(self.0);
    }
}
fn p_inverse() -> InputParameters {
    none()
        .req("mat_prop", Ty::Str, "Name of the property this material defines")
        .req("coupled_mat_prop", Ty::Str, "Name of the property to couple into this material")
        .def("use_old_prop", Ty::Bool, false, "Boolean indicating whether to use the old coupled property instead of the current property")
}
fn inverse(b: &mut Build) -> R {
    b.declare(&b.p.str("mat_prop")?, 1)?;
    let of = b.p.str("coupled_mat_prop")?;
    Ok(Box::new(Inverse(if b.p.bool("use_old_prop")? {
        b.prop_past(&of, 0)?
    } else {
        b.prop_named(&of)?
    })))
}

/// `MTMaterial`: x + c.
struct Shifted(f64);
impl Material for Shifted {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>, out: &mut [T]) {
        out[0] = T::cst(q.p[0] + self.0);
    }
}
fn p_shifted() -> InputParameters {
    none().def("value", Ty::Real, 1.0, "lift")
}
fn shifted(b: &mut Build) -> R {
    b.declare("matp", 1)?;
    Ok(Box::new(Shifted(b.p.real("value")?)))
}

/// `ADCheckGlobalToDerivativeMap`: 1 + u^2 v^3.
struct Powers(Coupled, Coupled);
impl Material for Powers {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>, out: &mut [T]) {
        let (u, v) = (q.val(self.0), q.val(self.1));
        out[0] = T::cst(1.0) + u * u * v * v * v;
    }
}
fn p_powers() -> InputParameters {
    none()
        .req("u", Ty::Str, "A variable u")
        .req("v", Ty::Str, "A variable v")
        .req(
            "mat_prop",
            Ty::Str,
            "Name of the ad property this material defines",
        )
}
fn powers(b: &mut Build) -> R {
    b.declare(&b.p.str("mat_prop")?, 1)?;
    Ok(Box::new(Powers(b.coupled("u")?, b.coupled("v")?)))
}

/// Diffusion with a property as coefficient.
struct Diffusion(Coupled, Prop);
impl Weak for Diffusion {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let k = q.prop(self.1);
        Flux::flux(q.grad(self.0).map(|g| g * k))
    }
}
/// The same without the derivatives of the coefficient, for a property that is not declared with
/// automatic differentiation.
struct FrozenDiffusion(Coupled, Prop);
impl Weak for FrozenDiffusion {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let k = T::cst(q.prop(self.1).val());
        Flux::flux(q.grad(self.0).map(|g| g * k))
    }
}
fn p_diffusion() -> InputParameters {
    none()
        .req(
            "prop_name",
            Ty::Str,
            "the name of the material property we are going to use",
        )
        .def(
            "prop_state",
            Ty::Enum("current old older"),
            "current",
            "Declares which property state we should retrieve",
        )
}
fn diffusion(b: &mut Build) -> W {
    let name = b.p.str("prop_name")?;
    let k = match &*b.p.option("prop_state")? {
        "OLD" => b.prop_past(&name, 0)?,
        "OLDER" => b.prop_past(&name, 1)?,
        _ => b.prop_named(&name)?,
    };
    Ok(Box::new(Diffusion(b.variable()?, k)))
}
fn p_ad_diffusion() -> InputParameters {
    let doc = "the name of the AD material property we are going to use";
    none()
        .def("ad_mat_prop", Ty::Str, "ad_diffusivity", doc)
        .def("regular_mat_prop", Ty::Str, "regular_diffusivity", doc)
        .def("prop_to_use", Ty::Enum("AdAd RegReg"), "AdAd", "What type of property to use. The prefix indicates the getter type in the kernel; the suffix indicates the declaration type in the material.")
}
fn ad_diffusion(b: &mut Build) -> W {
    // both must exist
    let ad = b.prop("ad_mat_prop")?;
    let regular = b.prop("regular_mat_prop")?;
    let use_ad = b.p.option("prop_to_use")?.eq_ignore_ascii_case("AdAd");
    let v = b.variable()?;
    Ok(if use_ad {
        Box::new(Diffusion(v, ad))
    } else {
        Box::new(FrozenDiffusion(v, regular))
    })
}
/// `MTBC`, `MatTestNeumannBC`: (test, -g p).
struct Neumann(Prop, f64);
impl Weak for Neumann {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        Flux::source(q.prop(self.0) * T::cst(-self.1))
    }
}
fn p_mtbc() -> InputParameters {
    none()
        .req(
            "prop_name",
            Ty::Str,
            "the name of the material property we are going to use",
        )
        .req("grad", Ty::Real, "the value of the gradient")
}
fn mtbc(b: &mut Build) -> W {
    Ok(Box::new(Neumann(b.prop("prop_name")?, b.p.real("grad")?)))
}

/// `CoupledAux`: v op c.
struct Operation(Coupled, f64, u8);
impl Aux for Operation {
    fn value(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        let v = q.val(self.0);
        match self.2 {
            b'+' => v + self.1,
            b'-' => v - self.1,
            b'*' => v * self.1,
            _ => self.1 / v,
        }
    }
}
fn p_operation() -> InputParameters {
    none()
        .req("coupled", Ty::Str, "Coupled Value for Calculation")
        .def(
            "value",
            Ty::Real,
            0.0,
            "A value to use in the binary arithmetic operation of this coupled auxkernel",
        )
        .def(
            "operator",
            Ty::Enum("+ - * /"),
            "+",
            "The binary operator to use in the calculation",
        )
}
fn operation(b: &mut Build) -> A {
    let op = b.p.option("operator")?.bytes().next().unwrap_or(b'+');
    Ok(Box::new(Operation(
        b.coupled("coupled")?,
        b.p.real("value")?,
        op,
    )))
}
/// `PostprocessorAux`.
struct Post(PpRef);
impl Aux for Post {
    fn value(&self, c: &Ctx, _: &Qp<f64>) -> f64 {
        self.0.get(c)
    }
}
fn p_post() -> InputParameters {
    none().req("pp", Ty::Str, "The Postprocessor to use as the value")
}
fn post(b: &mut Build) -> A {
    Ok(Box::new(Post(b.pp("pp")?)))
}
/// `DotCouplingAux`: the time derivative of a variable.
struct Rate(Coupled);
impl Aux for Rate {
    fn value(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        q.dot(self.0)
    }
}
fn p_rate() -> InputParameters {
    none().req("v", Ty::Str, "Coupled variable")
}
fn rate(b: &mut Build) -> A {
    Ok(Box::new(Rate(b.coupled("v")?)))
}

/// `MaterialRealVectorValueAux`, `MaterialRealTensorValueAux`, `MaterialStdVectorAux`:
/// factor p + offset for one component.
struct Component(Prop, f64, f64);
impl Aux for Component {
    fn value(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        self.1 * q.prop(self.0) + self.2
    }
}
fn p_component() -> InputParameters {
    none()
        .req("property", Ty::Str, "The material property name.")
        .def(
            "factor",
            Ty::Real,
            1,
            "The factor by which to multiply your material property for visualization",
        )
        .def(
            "offset",
            Ty::Real,
            0,
            "The offset to add to your material property for visualization",
        )
        .unported(&["selected_qp"])
}
fn p_vector_component() -> InputParameters {
    p_component().req(
        "component",
        Ty::Uint,
        "The vector component to consider for this kernel",
    )
}
fn p_tensor_component() -> InputParameters {
    p_component()
        .def(
            "row",
            Ty::Uint,
            0,
            "The row component to consider for this kernel",
        )
        .def(
            "column",
            Ty::Uint,
            0,
            "The column component to consider for this kernel",
        )
}
fn component(b: &mut Build, at: usize, size: usize) -> A {
    let slot = b.prop_slot(&b.p.str("property")?, size)?;
    let (k, c) = (b.p.real("factor")?, b.p.real("offset")?);
    Ok(Box::new(Component(Prop::At(slot + at), k, c)))
}
fn vector_component(b: &mut Build) -> A {
    let k = b.p.uint("component")?;
    if k >= 3 {
        return Err(b.p.obj_err(format_args!(
            "The component {k} does not exist for 3 dimensional problems"
        )));
    }
    component(b, k, 3)
}
fn tensor_component(b: &mut Build) -> A {
    let (row, col) = (b.p.uint("row")?, b.p.uint("column")?);
    for (n, k) in [("row", row), ("column", col)] {
        if k >= 3 {
            return Err(b.p.obj_err(format_args!(
                "The {n} component {k} does not exist for 3 dimensional problems"
            )));
        }
    }
    component(b, 3 * row + col, 9)
}

type P = fn() -> InputParameters;
const fn m(name: &'static str, p: P, f: fn(&mut Build) -> R) -> Class {
    Class::new(name, Base::Material, p, Builder::Material(f))
}
const fn k(name: &'static str, p: P, f: fn(&mut Build) -> W) -> Class {
    Class::new(name, Base::Kernel, p, Builder::Weak(f))
}
const fn a(name: &'static str, p: P, f: fn(&mut Build) -> A) -> Class {
    Class::new(name, Base::AuxKernel, p, Builder::Aux(f))
}
pub(crate) const CLASSES: &[Class] = &[
    m(
        "CoupledValueFunctionMaterial",
        p_value_function,
        value_function,
    ),
    m(
        "ADCoupledValueFunctionMaterial",
        p_value_function,
        value_function,
    ),
    m("CoupledGradientMaterial", p_gradient, gradient),
    m("ADCoupledGradientMaterial", p_gradient, gradient),
    m("PiecewiseLinearInterpolationMaterial", p_table, table),
    m("ADPiecewiseLinearInterpolationMaterial", p_table, ad_table),
    m("DerivativeSumMaterial", p_sum, sum),
    m("ADDerivativeSumMaterial", p_sum, sum),
    m("MaterialADConverter", p_converter, converter),
    m(
        "GenericConstantRankTwoTensor",
        p_constant_tensor,
        constant_tensor,
    ),
    m(
        "ADGenericConstantRankTwoTensor",
        p_constant_tensor,
        constant_tensor,
    ),
    m(
        "GenericConstantSymmetricRankTwoTensor",
        p_constant_tensor,
        constant_symmetric,
    ),
    m(
        "ADGenericConstantSymmetricRankTwoTensor",
        p_constant_tensor,
        constant_symmetric,
    ),
    m(
        "GenericFunctionRankTwoTensor",
        p_function_tensor,
        function_tensor,
    ),
    m(
        "ADGenericFunctionRankTwoTensor",
        p_function_tensor,
        function_tensor,
    ),
    m(
        "RankTwoTensorFromComponentProperties",
        p_component_tensor,
        component_tensor,
    ),
    m("GenericConstantRealVectorValue", p_real_vector, real_vector),
    m(
        "ADGenericConstantRealVectorValue",
        p_real_vector,
        real_vector,
    ),
    m("GenericConstantStdVectorMaterial", p_lists, lists),
    m("ADGenericConstantStdVectorMaterial", p_lists, lists),
    m(
        "GenericFunctionVectorMaterial",
        p_function_vector,
        function_vector,
    ),
    m(
        "ADGenericFunctionVectorMaterial",
        p_function_vector,
        function_vector,
    ),
    m(
        "VectorFromComponentVariablesMaterial",
        p_variables,
        variables,
    ),
    m(
        "ADVectorFromComponentVariablesMaterial",
        p_variables,
        variables,
    ),
    m("OutputTestMaterial", p_every, every),
    m("ADOutputTestMaterial", p_every, every),
    m("StatefulMaterial", p_times, times),
    m("SpatialStatefulMaterial", p_place, place),
    m("StatefulSpatialTest", none, spatial),
    m("StatefulTest", p_fibonacci, fibonacci),
    m("Stateful", p_zero, zero),
    m("ADStateful", p_zero, zero),
    m("TemplateStateful", p_zero, zero),
    m("ADTemplateStateful", p_zero, zero),
    m("ImplicitStateful", p_implicit, implicit),
    m("BadStatefulMaterial", p_bad, bad),
    m("VarCouplingMaterial", p_affine, affine),
    m("CoupledMaterial", p_inverse, inverse),
    m("MTMaterial", p_shifted, shifted),
    m("ADCheckGlobalToDerivativeMap", p_powers, powers),
    k("MatDiffusionTest", p_diffusion, diffusion),
    k("ADMatDiffusionTest", p_ad_diffusion, ad_diffusion),
    Class::new("MTBC", Base::IntegratedBc, p_mtbc, Builder::Weak(mtbc)),
    a("CoupledAux", p_operation, operation),
    a("PostprocessorAux", p_post, post),
    a("DotCouplingAux", p_rate, rate),
    a("ADDotCouplingAux", p_rate, rate),
    a(
        "MaterialRealVectorValueAux",
        p_vector_component,
        vector_component,
    ),
    a(
        "ADMaterialRealVectorValueAux",
        p_vector_component,
        vector_component,
    ),
    a(
        "MaterialRealTensorValueAux",
        p_tensor_component,
        tensor_component,
    ),
    a(
        "ADMaterialRealTensorValueAux",
        p_tensor_component,
        tensor_component,
    ),
];

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Materials, ported from `modules/heat_transfer/src/materials`.

use crate::kernels::SIGMA;
use crate::{none, of_temperature, slope};
use mrs_ad::Scalar;
use mrs_core::Result;
use mrs_objects::{
    Base, Build, Builder, Class, Coupled, Ctx, FunctionRef, Kind, Material, MaterialObj, Prop, Qp,
    derivative_name, tensor_entries,
};
use mrs_params::{InputParameters, Ty};

type R = Result<Box<dyn MaterialObj>>;

/// A variable in an optional coupling. A number in its place does not count as coupled upstream.
fn field(b: &Build, param: &str) -> Result<Option<Coupled>> {
    if !b.p.is_set(param) {
        return Ok(None);
    }
    Ok(Some(b.coupled(param)?).filter(|v| !matches!(v, Coupled::Const(_))))
}
fn optional_function(b: &Build, param: &str) -> Result<Option<FunctionRef>> {
    match b.p.is_set(param) && !b.p.str(param)?.trim().is_empty() {
        true => b.function(param).map(Some),
        false => Ok(None),
    }
}
fn base_name(b: &Build) -> Result<String> {
    match b.p.is_set("base_name") {
        true => Ok(b.p.str("base_name")? + "_"),
        false => Ok(String::new()),
    }
}
fn p_base_name() -> InputParameters {
    none().opt("base_name", Ty::Str, "Material property base name.")
}

/// A property that is a constant or a function of temperature.
enum Law {
    Constant(f64),
    Of(FunctionRef),
}
/// `HeatConductionMaterial`: conductivity and specific heat, each with its derivative.
struct Conduction {
    t: Coupled,
    laws: [Law; 2],
    /// The derivative of the specific heat is declared.
    all: bool,
}
impl Material for Conduction {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>, out: &mut [T]) {
        let t = q.val(self.t);
        for (k, law) in self.laws.iter().enumerate() {
            let (v, d) = match law {
                Law::Constant(v) => (T::cst(*v), 0.0),
                Law::Of(f) => (
                    of_temperature(f, c, t, &[0.0; 3]),
                    slope(f, c, t.val(), &[0.0; 3]),
                ),
            };
            out[2 * k] = v;
            if k == 0 || self.all {
                out[2 * k + 1] = T::cst(d);
            }
        }
    }
}
fn p_conduction() -> InputParameters {
    none()
        .opt("temperature", Ty::Str, "Coupled Temperature")
        .renamed("temp", "temperature")
        .opt(
            "thermal_conductivity",
            Ty::Real,
            "The thermal conductivity value",
        )
        .def(
            "thermal_conductivity_temperature_function",
            Ty::Str,
            "",
            "Thermal conductivity as a function of temperature.",
        )
        .opt("specific_heat", Ty::Real, "The specific heat value")
        .def(
            "specific_heat_temperature_function",
            Ty::Str,
            "",
            "Specific heat as a function of temperature.",
        )
        .unported(&["min_T"])
}
fn conduction(b: &mut Build) -> R {
    let t = field(b, "temperature")?;
    let law = |value: &str, f: &str, name: &str| -> Result<Law> {
        let Some(g) = optional_function(b, f)? else {
            return Ok(Law::Constant(b.p.opt_real(value)?.unwrap_or(0.0)));
        };
        if t.is_none() {
            let text = format_args!("Must couple with temperature if using {name} function");
            return Err(b.p.err(f, text));
        }
        if b.p.is_set(value) {
            return Err(b.p.obj_err(format_args!(
                "Cannot define both {name} and {name} temperature function"
            )));
        }
        Ok(Law::Of(g))
    };
    let k = law(
        "thermal_conductivity",
        "thermal_conductivity_temperature_function",
        "thermal conductivity",
    )?;
    let c = law(
        "specific_heat",
        "specific_heat_temperature_function",
        "specific heat",
    )?;
    let all = !b.p.class.starts_with("AD") || matches!(c, Law::Of(_));
    b.declare("thermal_conductivity", 1)?;
    b.declare("thermal_conductivity_dT", 1)?;
    b.declare("specific_heat", 1)?;
    if all {
        b.declare("specific_heat_dT", 1)?;
    }
    Ok(Box::new(Conduction {
        t: t.unwrap_or(Coupled::Const(0.0)),
        laws: [k, c],
        all,
    }))
}

/// `AnisoHeatConductionMaterial`: K (1 + a(T) (T - T_ref)) and a specific heat c(T).
struct Anisotropic {
    t: Coupled,
    reference: f64,
    k: Vec<f64>,
    a: Option<FunctionRef>,
    c: FunctionRef,
    derivatives: bool,
}
impl Material for Anisotropic {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>, out: &mut [T]) {
        let t = q.val(self.t);
        let (mut s, mut ds) = (T::cst(1.0), 0.0);
        if let Some(a) = &self.a {
            let dt = t - self.reference;
            s = of_temperature(a, c, t, &q.p) * dt + 1.0;
            ds = slope(a, c, t.val(), &q.p) * dt.val();
        }
        for (o, &k) in out.iter_mut().zip(&self.k) {
            *o = s * k;
        }
        out[9] = of_temperature(&self.c, c, t, &q.p);
        if self.derivatives {
            for (o, &k) in out[10..].iter_mut().zip(&self.k) {
                *o = T::cst(ds * k);
            }
            out[19] = T::cst(slope(&self.c, c, t.val(), &q.p));
        }
    }
}
fn p_anisotropic() -> InputParameters {
    p_base_name()
        .opt("temperature", Ty::Str, "Coupled variable for temperature.")
        .def(
            "reference_temperature",
            Ty::Real,
            293,
            "Reference temperature for thermal conductivity in Kelvin.",
        )
        .req(
            "thermal_conductivity",
            Ty::Reals,
            "The thermal conductivity tensor values",
        )
        .def(
            "thermal_conductivity_temperature_coefficient_function",
            Ty::Str,
            "",
            "Temperature coefficient for thermal conductivity as a function of temperature.",
        )
        .req(
            "specific_heat",
            Ty::Str,
            "Specific heat as a function of temperature.",
        )
}
fn anisotropic(b: &mut Build) -> R {
    let base = base_name(b)?;
    let t = field(b, "temperature")?;
    let [k, c] = ["thermal_conductivity", "specific_heat"].map(|n| format!("{base}{n}"));
    b.declare_as(&k, Kind::Tensor, 9)?;
    b.declare(&c, 1)?;
    if t.is_some() {
        let by = [b.p.str("temperature")?];
        b.declare_as(&derivative_name(&k, &by), Kind::Tensor, 9)?;
        b.declare(&derivative_name(&c, &by), 1)?;
    }
    Ok(Box::new(Anisotropic {
        t: t.unwrap_or(Coupled::Const(0.0)),
        reference: b.p.real("reference_temperature")?,
        k: tensor_entries(b, &b.p.reals("thermal_conductivity")?, 0.0)?,
        a: optional_function(b, "thermal_conductivity_temperature_coefficient_function")?,
        c: b.function("specific_heat")?,
        derivatives: t.is_some(),
    }))
}

/// `ElectricalConductivity`: 1 / (r (1 + a (T - T_ref))) and its derivative.
struct Metal {
    t: Coupled,
    r: f64,
    a: f64,
    reference: f64,
}
impl Material for Metal {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>, out: &mut [T]) {
        let r = ((q.val(self.t) - self.reference) * self.a + 1.0) * self.r;
        out[0] = T::cst(1.0) / r;
        out[1] = T::cst(-self.r * self.a / (r.val() * r.val()));
    }
}
fn p_metal() -> InputParameters {
    p_base_name()
        .def("temperature", Ty::Str, 293, "Coupled variable for temperature.")
        .def("reference_resistivity", Ty::Real, 1.68e-8, "Electrical resistivity of the material at reference temperature (default is copper resistivity in ohm-m).")
        .def("temperature_coefficient", Ty::Real, 0.00386, "Coefficient for calculating dependence of resistivity on temperature (with copper as the default material).")
        .def("reference_temperature", Ty::Real, 293, "Reference temperature for Electrical resistivity in Kelvin.")
}
fn metal(b: &mut Build) -> R {
    let name = base_name(b)? + SIGMA;
    b.declare(&name, 1)?;
    b.declare(&(name + "_dT"), 1)?;
    Ok(Box::new(Metal {
        // without a variable MOOSE takes 0, not the default of the parameter
        t: field(b, "temperature")?.unwrap_or(Coupled::Const(0.0)),
        r: b.p.real("reference_resistivity")?,
        a: b.p.real("temperature_coefficient")?,
        reference: b.p.real("reference_temperature")?,
    }))
}

/// `SemiconductorLinearConductivity`: exp((A - 1/T) / B).
struct Semiconductor {
    t: Coupled,
    a: f64,
    b: f64,
    derivative: bool,
}
impl Material for Semiconductor {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>, out: &mut [T]) {
        let t = q.val(self.t);
        out[0] = ((T::cst(self.a) - T::cst(1.0) / t) / self.b).exp();
        if self.derivative {
            out[1] = T::cst(out[0].val() / (self.b * t.val() * t.val()));
        }
    }
}
fn p_semiconductor() -> InputParameters {
    p_base_name()
        .req("temp", Ty::Str, "Variable for temperature in Kelvin.")
        .req(
            "sh_coeff_A",
            Ty::Real,
            "Steinhart_Hart coefficient A of the material",
        )
        .req(
            "sh_coeff_B",
            Ty::Real,
            "Steinhart_Hart coefficient B of the material.",
        )
        .range("sh_coeff_B", "sh_coeff_B != 0")
}
fn semiconductor(b: &mut Build) -> R {
    let name = base_name(b)? + SIGMA;
    let t = b.coupled("temp")?;
    let derivative = !matches!(t, Coupled::Const(_));
    b.declare(&name, 1)?;
    if derivative {
        b.declare(&derivative_name(&name, &[b.p.str("temp")?]), 1)?;
    }
    Ok(Box::new(Semiconductor {
        t,
        a: b.p.real("sh_coeff_A")?,
        b: b.p.real("sh_coeff_B")?,
        derivative,
    }))
}

/// `ElectromagneticHeatingMaterial`: the electric field and the heat it produces.
struct Electromagnetic {
    source: Electric,
    imaginary: Option<[Coupled; 3]>,
    sigma: Prop,
    scaling: f64,
}
enum Electric {
    Potential(Coupled),
    Field([Coupled; 3]),
}
impl Material for Electromagnetic {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>, out: &mut [T]) {
        let square = |e: [T; 3]| e[0] * e[0] + e[1] * e[1] + e[2] * e[2];
        let e = match self.source {
            Electric::Potential(v) => q.grad(v).map(|g| -g),
            Electric::Field(v) => v.map(|c| q.val(c)),
        };
        let (mut power, mut scaling) = (square(e), self.scaling);
        out[..3].copy_from_slice(&e);
        if let Some(v) = self.imaginary {
            let e = v.map(|c| q.val(c));
            out[3..6].copy_from_slice(&e);
            power += square(e);
            scaling *= 0.5;
        }
        out[6] = q.prop(self.sigma) * power * scaling;
    }
}
fn p_electromagnetic() -> InputParameters {
    none()
        .opt(
            "electric_field",
            Ty::Str,
            "The electric field vector or electrostatic potential scalar to produce the field.",
        )
        .opt(
            "complex_electric_field",
            Ty::Str,
            "The complex component of the electric field vector for the time-harmonic formulation.",
        )
        .def(
            "electric_field_material_name",
            Ty::Str,
            "electric_field",
            "User-specified material property name for the field.",
        )
        .def(
            "electric_field_heating_name",
            Ty::Str,
            "electric_field_heating",
            "User-specified material property name for the Joule heating.",
        )
        .def(
            "heating_scaling",
            Ty::Real,
            1.0,
            "Coefficient to multiply by heating term.",
        )
        .def(
            SIGMA,
            Ty::Str,
            SIGMA,
            "Material property providing electrical conductivity of the material.",
        )
        .def(
            "formulation",
            Ty::Enum("time frequency"),
            "time",
            "The domain formulation of the Joule heating, time or frequency (default = time).",
        )
        .def(
            "solver",
            Ty::Enum("electrostatic electromagnetic"),
            "electrostatic",
            "Electrostatic or electromagnetic field solver (default = electrostatic).",
        )
}
fn electromagnetic(b: &mut Build) -> R {
    let components = |param: &str| -> Result<Option<[Coupled; 3]>> {
        if !b.p.is_set(param) {
            return Ok(None);
        }
        let v = b.components(param)?;
        let at = |k: usize| v.get(k).copied().unwrap_or(Coupled::Const(0.0));
        let name = b.p.str(param)?;
        let vector = b.env.fields.contains_key(&name);
        Ok(vector.then(|| [at(0), at(1), at(2)]))
    };
    let frequency = b.p.option("formulation")? == "FREQUENCY";
    let magnetic = b.p.option("solver")? == "ELECTROMAGNETIC";
    let field = components("electric_field")?;
    let wrong = match (frequency, magnetic, field.is_some()) {
        (true, false, _) => {
            "The frequency domain is selected, but the solver type is electrostatic!"
        }
        (_, true, false) => {
            "The solver type is electromagnetic, but only a scalar potential is provided!"
        }
        _ => "",
    };
    if !wrong.is_empty() {
        return Err(b
            .p
            .obj_err(format_args!("{wrong} Please check input file.")));
    }
    let source = match (magnetic, field) {
        (true, Some(v)) => Electric::Field(v),
        // upstream takes a zero gradient if a vector is given for the potential
        (_, Some(_)) => Electric::Potential(Coupled::Const(0.0)),
        _ => Electric::Potential(b.coupled("electric_field")?),
    };
    let zero = [Coupled::Const(0.0); 3];
    let imaginary = match frequency {
        true => Some(components("complex_electric_field")?.unwrap_or(zero)),
        false => None,
    };
    let name = b.p.str("electric_field_material_name")?;
    b.declare(&name, 3)?;
    b.declare(&(name + "_complex"), 3)?;
    b.declare(&b.p.str("electric_field_heating_name")?, 1)?;
    Ok(Box::new(Electromagnetic {
        source,
        imaginary,
        sigma: b.prop(SIGMA)?,
        scaling: b.p.real("heating_scaling")?,
    }))
}

/// `FunctionPathEllipsoidHeatSource`: a moving Gaussian source of heat.
struct Ellipsoid {
    peak: f64,
    radii: [f64; 3],
    centre: [FunctionRef; 3],
}
impl Material for Ellipsoid {
    fn eval<T: Scalar>(&self, c: &Ctx, q: &Qp<T>, out: &mut [T]) {
        let s: f64 = (0..3)
            .map(|k| {
                let d = q.p[k] - self.centre[k].value(c, &[0.0; 3]);
                3.0 * d.powi(2) / self.radii[k].powi(2)
            })
            .sum();
        out[0] = T::cst(self.peak * (-s).exp());
    }
}
fn p_ellipsoid() -> InputParameters {
    none()
        .req("power", Ty::Real, "power")
        .def("efficiency", Ty::Real, 1, "process efficiency")
        .req("rx", Ty::Real, "effective transverse ellipsoid radius")
        .req("ry", Ty::Real, "effective longitudinal ellipsoid radius")
        .req("rz", Ty::Real, "effective depth ellipsoid radius")
        .def(
            "factor",
            Ty::Real,
            1,
            "scaling factor that is multiplied to the heat source to adjust the intensity",
        )
        .def(
            "function_x",
            Ty::Str,
            0,
            "The x component of the center of the heating spot as a function of time",
        )
        .def(
            "function_y",
            Ty::Str,
            0,
            "The y component of the center of the heating spot as a function of time",
        )
        .def(
            "function_z",
            Ty::Str,
            0,
            "The z component of the center of the heating spot as a function of time",
        )
}
fn ellipsoid(b: &mut Build) -> R {
    let radii = [b.p.real("rx")?, b.p.real("ry")?, b.p.real("rz")?];
    let power = b.p.real("power")? * b.p.real("efficiency")? * b.p.real("factor")?;
    let volume = radii.iter().product::<f64>() * std::f64::consts::PI.powf(1.5);
    b.declare("volumetric_heat", 1)?;
    Ok(Box::new(Ellipsoid {
        peak: 6.0 * 3f64.sqrt() * power / volume,
        radii,
        centre: [
            b.function("function_x")?,
            b.function("function_y")?,
            b.function("function_z")?,
        ],
    }))
}

/// `GapConductanceConstant`.
struct Conductance(f64);
impl Material for Conductance {
    fn eval<T: Scalar>(&self, _: &Ctx, _: &Qp<T>, out: &mut [T]) {
        out[0] = T::cst(self.0);
        out[1] = T::default();
    }
}
fn p_conductance() -> InputParameters {
    none()
        .def(
            "appended_property_name",
            Ty::Str,
            "",
            "Name appended to material properties to make them unique",
        )
        .req("gap_conductance", Ty::Real, "Gap conductance")
}
fn conductance(b: &mut Build) -> R {
    let name = format!("gap_conductance{}", b.p.str("appended_property_name")?);
    b.declare(&name, 1)?;
    b.declare(&(name + "_dT"), 1)?;
    Ok(Box::new(Conductance(b.p.real("gap_conductance")?)))
}

/// `ThermalCompliance`: k |grad T|^2 / 2; `ThermalSensitivity`: -(dk/dp) |grad T|^2 / 2.
struct Compliance(Coupled, Prop, f64);
impl Material for Compliance {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>, out: &mut [T]) {
        let g = q.grad(self.0);
        out[0] = q.prop(self.1) * (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]) * self.2;
    }
}
fn p_compliance() -> InputParameters {
    none().req("temperature", Ty::Str, "temperature").req(
        "thermal_conductivity",
        Ty::Str,
        "DerivativeParsedMaterial for cost of materials.",
    )
}
fn compliance(b: &mut Build) -> R {
    b.declare("thermal_compliance", 1)?;
    let k = b.prop("thermal_conductivity")?;
    Ok(Box::new(Compliance(b.coupled("temperature")?, k, 0.5)))
}
fn p_sensitivity() -> InputParameters {
    p_compliance().req("design_density", Ty::Str, "Design density variable name.")
}
fn sensitivity(b: &mut Build) -> R {
    b.declare("thermal_sensitivity", 1)?;
    let by = [b.p.str("design_density")?];
    b.coupled("design_density")?;
    let dk = b.prop_or_zero(&derivative_name(&b.p.str("thermal_conductivity")?, &by))?;
    Ok(Box::new(Compliance(b.coupled("temperature")?, dk, -0.5)))
}

/// `ADConvectiveHeatFluxTest`: T_inf = T + 1 and htc = T / 100 + 1.
struct Convective(Coupled);
impl Material for Convective {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>, out: &mut [T]) {
        let t = q.val(self.0);
        out[0] = t + 1.0;
        out[1] = t * 0.01 + 1.0;
    }
}
fn p_convective() -> InputParameters {
    none().req("temperature", Ty::Str, "Coupled temperature")
}
fn convective(b: &mut Build) -> R {
    b.declare("T_inf", 1)?;
    b.declare("htc", 1)?;
    Ok(Box::new(Convective(b.coupled("temperature")?)))
}
/// `ADThermalConductivityTest`: the conductivity T c.
struct Product(Coupled, Coupled);
impl Material for Product {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>, out: &mut [T]) {
        out[0] = q.val(self.0) * q.val(self.1);
    }
}
fn p_product() -> InputParameters {
    p_convective().req(
        "c",
        Ty::Str,
        "Coupled variable used to help verify automatic differentiation capability",
    )
}
fn product(b: &mut Build) -> R {
    b.declare("thermal_conductivity", 1)?;
    Ok(Box::new(Product(
        b.coupled("temperature")?,
        b.coupled("c")?,
    )))
}

const fn m(
    name: &'static str,
    params: fn() -> InputParameters,
    build: fn(&mut Build) -> R,
) -> Class {
    Class::new(name, Base::Material, params, Builder::Material(build))
}
pub(crate) const CLASSES: &[Class] = &[
    m("HeatConductionMaterial", p_conduction, conduction),
    m("ADHeatConductionMaterial", p_conduction, conduction),
    m("AnisoHeatConductionMaterial", p_anisotropic, anisotropic),
    m("ADAnisoHeatConductionMaterial", p_anisotropic, anisotropic),
    m("ElectricalConductivity", p_metal, metal),
    m("ADElectricalConductivity", p_metal, metal),
    m(
        "SemiconductorLinearConductivity",
        p_semiconductor,
        semiconductor,
    ),
    m(
        "ElectromagneticHeatingMaterial",
        p_electromagnetic,
        electromagnetic,
    ),
    m("FunctionPathEllipsoidHeatSource", p_ellipsoid, ellipsoid),
    m("GapConductanceConstant", p_conductance, conductance),
    m("ThermalCompliance", p_compliance, compliance),
    m("ThermalSensitivity", p_sensitivity, sensitivity),
    // of the module's test application
    m("ADConvectiveHeatFluxTest", p_convective, convective),
    m("ADThermalConductivityTest", p_product, product),
];

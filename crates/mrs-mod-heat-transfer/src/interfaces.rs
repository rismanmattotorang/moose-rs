// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Heat transfer across interfaces, ported from `modules/heat_transfer/src/interfacekernels` and
//! the interface material that goes with it.

use crate::{none, of_temperature};
use mrs_ad::Scalar;
use mrs_core::Result;
use mrs_objects::{
    Base, Build, Builder, Class, Coupled, Ctx, Face, FaceMaterial, FaceMaterialObj, FaceObj,
    FaceWeak, Flux, FunctionRef, Prop,
};
use mrs_params::{InputParameters, Ty};

/// Stefan-Boltzmann constant of `SideSetHeatTransferMaterial`.
const STEFAN_BOLTZMANN: f64 = 5.670374419e-8;

type Obj = Result<Box<dyn FaceObj>>;

/// `ThinLayerHeatTransfer`: conduction across a layer that stores and makes heat.
struct ThinLayer {
    u: Coupled,
    v: Coupled,
    /// Specific heat, density, heat source, conductivity.
    props: [Prop; 4],
    thickness: f64,
}
impl FaceWeak for ThinLayer {
    fn eval<T: Scalar>(&self, _: &Ctx, f: &Face<T>) -> [Flux<T>; 2] {
        let [c, rho, s, k] = self.props.map(|p| f.here.prop(p));
        let half = 0.5 * self.thickness;
        let across =
            k * (f.here.val(self.u) - f.there.val(self.v)) / T::cst(self.thickness.max(1e-6));
        let own = |rate: T| (rho * c * rate - s) * half;
        [
            Flux::source(own(f.here.dot(self.u)) + across),
            // the rate there is that of the same variable
            Flux::source(own(f.there.dot(self.u)) - across),
        ]
    }
}
fn p_thin() -> InputParameters {
    none()
        .opt(
            "specific_heat",
            Ty::Str,
            "Property name of the specific heat material property of the thin layer",
        )
        .opt(
            "density",
            Ty::Str,
            "Property name of the density material property of the thin layer",
        )
        .opt(
            "heat_source",
            Ty::Str,
            "Property name of the heat source material property of the thin layer",
        )
        .def(
            "thermal_conductivity",
            Ty::Str,
            "thermal_conductivity",
            "Property name of the thermal conductivity",
        )
        .req("thickness", Ty::Real, "The thin layer thickness")
}
fn thin(b: &mut Build) -> Obj {
    let mut props = [Prop::Const(0.0); 4];
    let names = [
        "specific_heat",
        "density",
        "heat_source",
        "thermal_conductivity",
    ];
    for (p, n) in props.iter_mut().zip(names) {
        if b.p.get(n).is_some() {
            *p = b.prop(n)?;
        }
    }
    Ok(Box::new(ThinLayer {
        u: b.variable()?,
        v: b.coupled("neighbor_var")?,
        props,
        thickness: b.p.real("thickness")?,
    }))
}

/// `SideSetHeatTransferKernel`: conduction, convection and radiation across a gap that has no
/// width in the mesh.
struct Gap {
    u: Coupled,
    v: Coupled,
    conductance: Prop,
    bulk: Bulk,
    h: [Prop; 2],
    e: [Prop; 2],
}
/// Bulk temperature: a variable or a property.
enum Bulk {
    Variable(Coupled),
    Property(Prop),
}
impl FaceWeak for Gap {
    fn eval<T: Scalar>(&self, _: &Ctx, f: &Face<T>) -> [Flux<T>; 2] {
        let (u, v) = (f.here.val(self.u), f.there.val(self.v));
        let across = f.here.prop(self.conductance) * (u - v);
        let (mut a, mut b) = (across, -across);
        let [hp, hm] = self.h.map(|p| f.here.prop(p));
        if hp.val() != 0.0 && hm.val() != 0.0 {
            let t = match self.bulk {
                Bulk::Variable(v) => f.here.val(v),
                Bulk::Property(p) => f.here.prop(p),
            };
            a += hp * (u - t);
            b += hm * (v - t);
        }
        let [ep, em] = self.e.map(|p| f.here.prop(p));
        if ep.val() != 0.0 && em.val() != 0.0 {
            let fourth = |t: T| t * t * t * t;
            let net = ep * fourth(u) - em * fourth(v);
            a += net;
            b += -net;
        }
        [Flux::source(a), Flux::source(b)]
    }
}
fn p_gap() -> InputParameters {
    none()
        .def("conductance", Ty::Str, "gap_conductance", "Conductivity of gap divided by effective gap width,conductance ignored if not provided")
        .opt("Tbulk_var", Ty::Str, "Bulk temperature of gap as variable")
        .def("Tbulk_mat", Ty::Str, "gap_Tbulk", "Bulk temperature of gap as material property")
        .def("h_primary", Ty::Str, "gap_h_primary", "Convective heat transfer coefficient (primary face), convection ignored if not provided")
        .def("h_neighbor", Ty::Str, "gap_h_neighbor", "Convective heat transfer coefficient (neighbor face), convection ignored if not provided")
        .def("emissivity_eff_primary", Ty::Str, "gap_emissivity_eff_primary", "Effective emmissivity of primary face, radiation ignored if not provided. This value contains contributions from reflectivity, see SideSetHeatTransferMaterial for details.")
        .def("emissivity_eff_neighbor", Ty::Str, "gap_emissivity_eff_neighbor", "Effective emmissivity of neighbor face, radiation ignored if not provided. This value contains contributions from reflectivity, see SideSetHeatTransferMaterial for details.")
}
fn gap(b: &mut Build) -> Obj {
    let bulk = if b.p.is_set("Tbulk_var") {
        if b.p.is_set("Tbulk_mat") {
            return Err(b.p.err(
                "Tbulk_var",
                "Both Tbulk_mat and Tbulk_var set by user, cannot use both.",
            ));
        }
        Bulk::Variable(b.coupled("Tbulk_var")?)
    } else {
        Bulk::Property(b.prop("Tbulk_mat")?)
    };
    let (u, v) = (b.variable()?, b.coupled("neighbor_var")?);
    if u == v && b.is_nodal(u) {
        return Err(b.p.obj_err(
            "Variable and neighbor variable are the same, but they are not elemental variables.",
        ));
    }
    Ok(Box::new(Gap {
        u,
        v,
        conductance: b.prop("conductance")?,
        bulk,
        h: [b.prop("h_primary")?, b.prop("h_neighbor")?],
        e: [
            b.prop("emissivity_eff_primary")?,
            b.prop("emissivity_eff_neighbor")?,
        ],
    }))
}

/// `ConjugateHeatTransfer`: convection between a fluid here and a solid there.
struct Conjugate {
    v: Coupled,
    fluid: Coupled,
    h: Prop,
}
impl FaceWeak for Conjugate {
    fn eval<T: Scalar>(&self, _: &Ctx, f: &Face<T>) -> [Flux<T>; 2] {
        let q = f.here.prop(self.h) * (f.here.val(self.fluid) - f.there.val(self.v));
        [Flux::source(q), Flux::source(-q)]
    }
}
fn p_conjugate() -> InputParameters {
    none()
        .req("htc", Ty::Str, "heat transfer coefficient")
        .req("T_fluid", Ty::Str, "The fluid temperature. It is not always identical to neighbor_var, e.g. when the fluid heat equation is solved for internal energy")
}
fn conjugate(b: &mut Build) -> Obj {
    Ok(Box::new(Conjugate {
        v: b.coupled("neighbor_var")?,
        fluid: b.coupled("T_fluid")?,
        h: b.prop("htc")?,
    }))
}

/// `SideSetHeatTransferMaterial`: the coefficients of `SideSetHeatTransferKernel`.
struct GapMaterial {
    k: FunctionRef,
    /// Temperature at which the conductivity is taken; without it, the time.
    t: Option<Coupled>,
    width: FunctionRef,
    bulk: FunctionRef,
    h: [FunctionRef; 2],
    emissivity: [FunctionRef; 2],
    reflectivity: [Option<FunctionRef>; 2],
}
impl FaceMaterial for GapMaterial {
    fn eval<T: Scalar>(&self, c: &Ctx, f: &Face<T>, out: &mut [T]) {
        let p = &f.here.p;
        let k = match self.t {
            Some(t) => of_temperature(&self.k, c, f.here.val(t), p),
            None => T::cst(self.k.value(c, p)),
        };
        out[0] = k / T::cst(self.width.value(c, p));
        let e = [0, 1].map(|i| self.emissivity[i].value(c, p));
        let r =
            [0, 1].map(|i| (self.reflectivity[i].as_ref()).map_or(1.0 - e[i], |f| f.value(c, p)));
        let effective = |i: usize| {
            let v = STEFAN_BOLTZMANN * e[i] * (1.0 - r[1 - i]);
            if v == 0.0 { v } else { v / (1.0 - r[0] * r[1]) }
        };
        let rest = [
            self.bulk.value(c, p),
            self.h[0].value(c, p),
            self.h[1].value(c, p),
            effective(0),
            effective(1),
        ];
        for (o, v) in out[1..].iter_mut().zip(rest) {
            *o = T::cst(v);
        }
    }
}
fn p_gap_material() -> InputParameters {
    none()
        .def("conductivity", Ty::Str, 0.0, "Heat conductivity in W/m/K.")
        .opt(
            "conductivity_temperature_function",
            Ty::Str,
            "Heat conductivity in W/m/K as a function of temperature.",
        )
        .opt(
            "gap_temperature",
            Ty::Str,
            "Coupled Temperature of gap, used for computing temperature dependent conductivity.",
        )
        .def("gap_length", Ty::Str, 1.0, "Total width of gap in m.")
        .def("Tbulk", Ty::Str, 300, "Bulk temperature of gap in K.")
        .def(
            "h_primary",
            Ty::Str,
            0.0,
            "Convective heat transfer coefficient (primary face) in W/m^2/K.",
        )
        .def(
            "h_neighbor",
            Ty::Str,
            0.0,
            "Convective heat transfer coefficient (neighbor face) in W/m^2/K.",
        )
        .def(
            "emissivity_primary",
            Ty::Str,
            0.0,
            "Primary face emissivity.",
        )
        .def(
            "emissivity_neighbor",
            Ty::Str,
            0.0,
            "Neighbor face emissivity.",
        )
        .opt(
            "reflectivity_primary",
            Ty::Str,
            "Primary face reflectivity, uses (1-emissivity) if not provided.",
        )
        .opt(
            "reflectivity_neighbor",
            Ty::Str,
            "Neighbor face reflectivity, uses (1-emissivity) if not provided.",
        )
}
fn gap_material(b: &mut Build) -> Result<Box<dyn FaceMaterialObj>> {
    let set = |n: &str| b.p.is_set(n);
    let by_temperature = set("conductivity_temperature_function");
    let conducts = set("conductivity") || by_temperature;
    let bad = |param: &str, text: &str| Err(b.p.err(param, text));
    if conducts && !set("gap_length") {
        return bad(
            "gap_length",
            "gap_length not set, but conduction term requested.",
        );
    }
    if set("gap_length") && !conducts {
        return bad(
            "conductivity",
            "conductivity not set, but conduction term requested.",
        );
    }
    if by_temperature && set("conductivity") {
        return bad(
            "conductivity",
            "Cannot specify both conductivity and conductivity_temperature_function.",
        );
    }
    if by_temperature && !set("gap_temperature") {
        return bad(
            "gap_temperature",
            "Variable specification for temp needed if specifying a temperature dependent conductivity.",
        );
    }
    for (name, term) in [
        ("h", "convection term requested."),
        ("emissivity", "radiation term requested"),
    ] {
        let of = ["primary", "neighbor"].map(|s| format!("{name}_{s}"));
        for (a, z) in [(0, 1), (1, 0)] {
            if set(&of[a]) && !set(&of[z]) {
                return bad(&of[z], &format!("{} not set, but {term}", of[z]));
            }
        }
    }
    for n in [
        "gap_conductance",
        "gap_Tbulk",
        "gap_h_primary",
        "gap_h_neighbor",
        "gap_emissivity_eff_primary",
        "gap_emissivity_eff_neighbor",
    ] {
        b.declare(n, 1)?;
    }
    let optional = |n: &str| match b.p.is_set(n) {
        true => b.function(n).map(Some),
        false => Ok(None),
    };
    Ok(Box::new(GapMaterial {
        k: b.function(if by_temperature {
            "conductivity_temperature_function"
        } else {
            "conductivity"
        })?,
        t: match b.p.is_set("gap_temperature") {
            true => Some(b.coupled("gap_temperature")?),
            false => None,
        },
        width: b.function("gap_length")?,
        bulk: b.function("Tbulk")?,
        h: [b.function("h_primary")?, b.function("h_neighbor")?],
        emissivity: [
            b.function("emissivity_primary")?,
            b.function("emissivity_neighbor")?,
        ],
        reflectivity: [
            optional("reflectivity_primary")?,
            optional("reflectivity_neighbor")?,
        ],
    }))
}

const fn i(name: &'static str, p: fn() -> InputParameters, b: fn(&mut Build) -> Obj) -> Class {
    Class::new(name, Base::InterfaceKernel, p, Builder::Face(b))
}
pub(crate) const CLASSES: &[Class] = &[
    i("ThinLayerHeatTransfer", p_thin, thin),
    i("SideSetHeatTransferKernel", p_gap, gap),
    i("ConjugateHeatTransfer", p_conjugate, conjugate),
    Class::new(
        "SideSetHeatTransferMaterial",
        Base::InterfaceMaterial,
        p_gap_material,
        Builder::FaceMaterial(gap_material),
    ),
];

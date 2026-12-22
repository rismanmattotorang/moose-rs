// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Postprocessors and auxiliary kernels, ported from `modules/heat_transfer`.

use crate::kernels::{SIGMA, p_ad_joule};
use crate::none;
use mrs_core::Result;
use mrs_objects::{
    Aux, Base, Build, Builder, Class, Coupled, Ctx, Functor, Postprocessor, Prop, Qp, Reduce,
    Sampler,
};
use mrs_params::{InputParameters, Ty};

type R = Result<Postprocessor>;

/// `ConvectiveHeatTransferSideIntegral`: integral of h (T - T_fluid).
struct Convection {
    wall: Coupled,
    fluid: Functor,
    h: Functor,
}
impl Sampler for Convection {
    fn at(&self, c: &Ctx, q: &Qp<f64>) -> f64 {
        self.h.value(c, q) * (q.val(self.wall) - self.fluid.value(c, q))
    }
}
fn p_convection() -> InputParameters {
    none()
        .req("T_solid", Ty::Str, "The solid temperature.")
        .opt("T_fluid_var", Ty::Str, "The fluid temperature.")
        .opt("htc_var", Ty::Str, "HTC variable")
        .opt(
            "T_fluid",
            Ty::Str,
            "Name of the fluid temperature material property",
        )
        .opt("htc", Ty::Str, "Name of alpha_wall material property")
}
fn convection(b: &mut Build) -> R {
    let mut one = |prop: &str, var: &str| -> Result<Functor> {
        if b.p.is_set(prop) == b.p.is_set(var) {
            return Err(b.p.err(
                prop,
                format_args!("Either {prop} OR {var} must be provided (exactly one, not both)."),
            ));
        }
        match b.p.is_set(var) {
            true => b.coupled(var).map(Functor::Field),
            false => b.prop(prop).map(Functor::Prop),
        }
    };
    let h = one("htc", "htc_var")?;
    let fluid = one("T_fluid", "T_fluid_var")?;
    let wall = b.coupled("T_solid")?;
    Ok(Postprocessor::Side(
        Box::new(Convection { wall, fluid, h }),
        Reduce::Sum,
    ))
}

/// `HomogenizedThermalConductivity`: average of s k_row . (e_col + grad chi_col).
struct Homogenized {
    k: [Prop; 3],
    chi: Coupled,
    col: usize,
    scale: f64,
}
impl Sampler for Homogenized {
    fn at(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        let mut g = q.grad(self.chi);
        g[self.col] += 1.0;
        let s: f64 = (0..3).map(|i| q.prop(self.k[i]) * g[i]).sum();
        self.scale * s
    }
}
fn p_homogenized() -> InputParameters {
    none()
        .req("chi", Ty::Strs, "The characteristic functions used for homogenization of the thermal conductivity.")
        .req("row", Ty::Uint, "The row index of the homogenized thermal conductivity tensor entry computed by this postprocessor.")
        .req("col", Ty::Uint, "The column index of the homogenized thermal conductivity tensor entry computed by this postprocessor.")
        .def("scale_factor", Ty::Real, 1, "Scale factor")
        .def("diffusion_coefficient", Ty::Str, "thermal_conductivity", "Property name of the diffusivity")
        .def("is_tensor", Ty::Bool, false, "True if the material property in diffusion_coefficient is a tensor")
}
fn homogenized(b: &mut Build) -> R {
    let dim = b.env.dim;
    let (row, col) = (b.p.uint("row")?, b.p.uint("col")?);
    for (n, v) in [("row", row), ("col", col)] {
        if v >= dim {
            let text = "Must be smaller than mesh dimension (0, 1, 2 for 1D, 2D, 3D)";
            return Err(b.p.err(n, text));
        }
    }
    let chi = b.coupled_list("chi")?;
    if chi.len() != dim {
        let text = "The number of entries must be identical to the mesh dimension.";
        return Err(b.p.err("chi", text));
    }
    let mut k = [Prop::Const(0.0); 3];
    if b.p.bool("is_tensor")? {
        let at = b.prop_slot(&b.p.str("diffusion_coefficient")?, 9)?;
        for (j, k) in k.iter_mut().enumerate().take(dim) {
            *k = Prop::At(at + 3 * row + j);
        }
    } else {
        k[row] = b.prop("diffusion_coefficient")?;
    }
    let s = Homogenized {
        k,
        chi: chi[col],
        col,
        scale: b.p.real("scale_factor")?,
    };
    Ok(Postprocessor::Volume(Box::new(s), Reduce::Average))
}

/// `JouleHeatingHeatGeneratedAux`: sigma |grad phi|^2, or the property that holds it.
enum Joule {
    Potential(Coupled, Prop),
    Property(Prop),
}
impl Aux for Joule {
    fn value(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        match *self {
            Self::Property(p) => q.prop(p),
            Self::Potential(v, sigma) => {
                q.prop(sigma) * q.grad(v).iter().map(|g| g * g).sum::<f64>()
            }
        }
    }
}
fn joule(b: &mut Build) -> Result<Box<dyn Aux>> {
    if !b.p.is_set("elec") {
        return Ok(Box::new(Joule::Property(b.prop("heating_term")?)));
    }
    b.deprecated("Directly coupling an electrostatic potential will be deprecated in the near future (10/01/2025). Please use the material object 'ElectromagneticHeatingMaterial' to coupled either the electrostatic or electromagnetic field for Joule heating.".into());
    let v = b.coupled("elec")?;
    Ok(Box::new(Joule::Potential(v, b.prop(SIGMA)?)))
}

const fn p(
    name: &'static str,
    params: fn() -> InputParameters,
    build: fn(&mut Build) -> R,
) -> Class {
    Class::new(
        name,
        Base::Postprocessor,
        params,
        Builder::Postprocessor(build),
    )
}
pub(crate) const CLASSES: &[Class] = &[
    p(
        "ConvectiveHeatTransferSideIntegral",
        p_convection,
        convection,
    ),
    p(
        "ADConvectiveHeatTransferSideIntegral",
        p_convection,
        convection,
    ),
    p("HomogenizedThermalConductivity", p_homogenized, homogenized),
    Class::new(
        "JouleHeatingHeatGeneratedAux",
        Base::AuxKernel,
        p_ad_joule,
        Builder::Aux(joule),
    ),
];

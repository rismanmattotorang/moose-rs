// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// It has no counterpart in MOOSE. Written by the Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Materials of the skin layers.

use crate::potts_guy::potts_guy_permeability;
use crate::{D, K, none};
use mrs_ad::Scalar;
use mrs_core::Result;
use mrs_objects::{Base, Build, Builder, Class, Ctx, Material, MaterialObj, Qp};
use mrs_params::{InputParameters, Ty};

/// `PottsGuyStratumCorneum`: properties of the stratum corneum for a compound applied in
/// water, from the correlation of Potts and Guy ([`potts_guy_permeability`]).
///
/// A membrane of thickness `h` with partition coefficient `K` and diffusivity `D` has the
/// permeability `Kp = K D / h`. Given `h` and `K`, the material declares
/// `diffusivity = Kp h / K` in m^2/s, `partition_coefficient = K` and `permeability = Kp` in
/// m/s. `Kp` is an interval; `estimate` says which of its bounds or its central value this run
/// uses, and has no default: a study runs all three. The provenance is printed with the
/// remarks of the run. The reference phase of `K` is water, the vehicle of the correlation.
///
/// Verification: `potts_guy_material_gives_its_permeability`.
struct Constants([f64; 3]);
impl Material for Constants {
    fn eval<T: Scalar>(&self, _: &Ctx, _: &Qp<T>, out: &mut [T]) {
        for (o, v) in out.iter_mut().zip(&self.0) {
            *o = T::cst(*v);
        }
    }
}
fn p_potts_guy() -> InputParameters {
    none()
        .req(
            "log_kow",
            Ty::Real,
            "Decadic logarithm of the octanol-water partition coefficient of the compound.",
        )
        .req(
            "molecular_weight",
            Ty::Real,
            "Molecular weight of the compound in g/mol.",
        )
        .req(
            "log_uncertainty",
            Ty::Real,
            "Half-width of the interval of the permeability in decades; the correlation is not used without one.",
        )
        .req(
            "estimate",
            Ty::Enum("LOWER CENTRAL UPPER"),
            "Which value of the interval of the permeability this run uses.",
        )
        .req(
            "thickness",
            Ty::Real,
            "Thickness of the stratum corneum in m.",
        )
        .req(
            K,
            Ty::Real,
            "Partition coefficient of the compound between stratum corneum and water.",
        )
}
fn potts_guy(b: &mut Build) -> Result<Box<dyn MaterialObj>> {
    let positive = |name: &str| match b.p.real(name)? {
        v if v > 0.0 => Ok(v),
        _ => Err(b.p.err(name, "The value must be positive.")),
    };
    let (h, k) = (positive("thickness")?, positive(K)?);
    let e = potts_guy_permeability(
        b.p.real("log_kow")?,
        b.p.real("molecular_weight")?,
        b.p.real("log_uncertainty")?,
    )
    .map_err(|e| b.p.obj_err(e))?;
    let kp = match b.p.option("estimate")?.as_str() {
        "LOWER" => e.value.lower,
        "UPPER" => e.value.upper,
        _ => e.value.central,
    };
    let text = format!("{}: permeability {e}; this run uses {kp:e} m/s", b.p.name);
    b.env.remarks.push(text);
    b.declare(D, 1)?;
    b.declare(K, 1)?;
    b.declare("permeability", 1)?;
    Ok(Box::new(Constants([kp * h / k, k, kp])))
}

pub(crate) const CLASSES: &[Class] = &[Class::new(
    "PottsGuyStratumCorneum",
    Base::Material,
    p_potts_guy,
    Builder::Material(potts_guy),
)];

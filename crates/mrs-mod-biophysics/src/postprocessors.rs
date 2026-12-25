// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// It has no counterpart in MOOSE. Written by the Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Postprocessors that read the state of the tissue.

use crate::none;
use mrs_core::Result;
use mrs_objects::{Base, Build, Builder, Class, Ctx, Postprocessor, Prop, Qp, Reduce, Sampler};
use mrs_params::{InputParameters, Ty};

/// `DamageVolume`: measure of the region where `damage_fraction >= threshold`, in m^3 (m^2 in
/// two dimensions, m in one). The region is decided at the quadrature points.
///
/// The default threshold `1 - 1/e` is the damage fraction at `Omega = 1`.
///
/// Verification: `arrhenius_at_constant_temperature` (the whole domain passes the threshold at
/// the time the analytic integral does).
struct Damaged(Prop, f64);
impl Sampler for Damaged {
    fn at(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        f64::from(u8::from(q.prop(self.0) >= self.1))
    }
}
fn p_damaged() -> InputParameters {
    none()
        .def(
            "damage_fraction",
            Ty::Str,
            "damage_fraction",
            "Material property: fraction of damaged tissue.",
        )
        .def(
            "threshold",
            Ty::Real,
            1.0 - (-1.0f64).exp(),
            "Damage fraction at and above which a point counts as damaged; the default is that of a damage integral of one.",
        )
}
fn damaged(b: &mut Build) -> Result<Postprocessor> {
    let s = Damaged(b.prop("damage_fraction")?, b.p.real("threshold")?);
    Ok(Postprocessor::Volume(Box::new(s), Reduce::Sum))
}

pub(crate) const CLASSES: &[Class] = &[Class::new(
    "DamageVolume",
    Base::Postprocessor,
    p_damaged,
    Builder::Postprocessor(damaged),
)];

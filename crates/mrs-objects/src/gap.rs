// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! What auxiliary kernels report about the other side of a gap: `GapValueAux`,
//! `PenetrationAux`.

use crate::build::{Base, Build, Builder, Class};
use crate::{Aux, Coupled, Ctx, Qp};
use mrs_core::{Error, Result};
use mrs_params::{InputParameters, Ty};

/// Parameters of a search across a gap (`GeometricSearchInterface` and those that go with it).
pub fn p_search(orders: &'static str) -> InputParameters {
    InputParameters::new()
        .def(
            "order",
            Ty::Enum(orders),
            "FIRST",
            "The finite element order",
        )
        .only(&[
            ("search_method", "nearest_node_connected_sides"),
            ("warnings", "false"),
        ])
        .def(
            "use_displaced_mesh",
            Ty::Bool,
            true,
            "Without displacements in the mesh block the mesh as given is used.",
        )
}

fn p_aux() -> InputParameters {
    p_search("FIRST SECOND THIRD FOURTH")
        .req(
            "paired_boundary",
            Ty::Str,
            "The boundary on the other side of a gap.",
        )
        .opt(
            "tangential_tolerance",
            Ty::Real,
            "Tangential distance to extend edges of contact surfaces",
        )
        .opt(
            "normal_smoothing_distance",
            Ty::Real,
            "Distance from edge in parametric coordinates over which to smooth contact normal",
        )
        .opt(
            "normal_smoothing_method",
            Ty::Str,
            "Method to use to smooth normals (edge_based|nodal_normal_based)",
        )
}

struct Value(usize);
impl Aux for Value {
    fn value(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        q.across(self.0).map_or(0.0, |a| a.value)
    }
}
fn p_value() -> InputParameters {
    p_aux().req(
        "paired_variable",
        Ty::Str,
        "The variable to get the value of.",
    )
}
fn value(b: &mut Build) -> Result<Box<dyn Aux>> {
    let of = b.elsewhere("paired_variable")?;
    let (own, name) = (b.gap_order()?, b.p.str("paired_variable")?);
    let order = match of {
        Coupled::Sol(i) => b.env.orders[i],
        Coupled::Aux(i) => b.env.aux_orders[i],
        Coupled::Const(_) => own,
    };
    if order != own && order != 0 {
        let word = |o: u8| ["CONSTANT", "FIRST", "SECOND"][o.min(2) as usize];
        return Err(b.p.obj_err(format_args!(
            "ERROR: specified order for GapValueAux ({}) does not match order for paired_variable \"{name}\" ({})",
            word(own),
            word(order)
        )));
    }
    Ok(Box::new(Value(b.gap("paired_boundary", of)?)))
}

#[derive(Clone, Copy)]
enum Quantity {
    Distance,
    Tangential,
    Normal(usize),
    Closest(usize),
    Element,
    Side,
}
struct Penetration {
    gap: usize,
    what: Quantity,
    offsets: Vec<Coupled>,
}
impl Aux for Penetration {
    fn value(&self, _: &Ctx, q: &Qp<f64>) -> f64 {
        let Some(a) = q.across(self.gap) else {
            return 0.0;
        };
        match self.what {
            Quantity::Distance => self.offsets.iter().fold(a.distance, |d, &v| d - q.val(v)),
            Quantity::Tangential => a.tangential,
            Quantity::Normal(k) => a.normal[k],
            Quantity::Closest(k) => a.closest[k],
            Quantity::Element => (a.elem + 1) as f64,
            Quantity::Side => a.side as f64,
        }
    }
}
const QUANTITIES: &str = "distance tangential_distance normal_x normal_y normal_z \
    closest_point_x closest_point_y closest_point_z element_id side incremental_slip_magnitude \
    incremental_slip_x incremental_slip_y incremental_slip_z accumulated_slip force_x force_y \
    force_z normal_force_magnitude normal_force_x normal_force_y normal_force_z \
    tangential_force_magnitude tangential_force_x tangential_force_y tangential_force_z \
    frictional_energy lagrange_multiplier mechanical_status";
fn p_penetration() -> InputParameters {
    p_aux()
        .opt(
            "secondary_gap_offset",
            Ty::Str,
            "offset to the gap distance from secondary side",
        )
        .opt(
            "mapped_primary_gap_offset",
            Ty::Str,
            "offset to the gap distance mapped from primary side",
        )
        .def(
            "quantity",
            Ty::Enum(QUANTITIES),
            "distance",
            "The quantity to recover from the available penetration information",
        )
}
fn penetration(b: &mut Build) -> Result<Box<dyn Aux>> {
    let name = b.p.str("quantity")?.to_lowercase();
    let axis = || (name.bytes().last()).map_or(0, |c| usize::from(c.saturating_sub(b'x')));
    let what = match name.as_str() {
        "distance" => Quantity::Distance,
        "tangential_distance" => Quantity::Tangential,
        "element_id" => Quantity::Element,
        "side" => Quantity::Side,
        n if n.starts_with("normal_") && n.len() == 8 => Quantity::Normal(axis()),
        n if n.starts_with("closest_point_") => Quantity::Closest(axis()),
        // slip and forces of mechanical contact
        n => {
            let text = format!("quantity = {n} of PenetrationAux is not ported yet");
            return Err(Error::not_ported(text).at(b.p.loc_of("quantity")));
        }
    };
    let mut offsets = Vec::new();
    for param in ["secondary_gap_offset", "mapped_primary_gap_offset"] {
        if b.p.is_set(param) {
            offsets.push(b.coupled(param)?);
        }
    }
    Ok(Box::new(Penetration {
        gap: b.gap("paired_boundary", Coupled::Const(0.0))?,
        what,
        offsets,
    }))
}

/// `WeightedGapAux`: the assembler computes the integrals over the mortar segments.
struct Weighted;
impl Aux for Weighted {
    fn value(&self, _: &Ctx, _: &Qp<f64>) -> f64 {
        0.0
    }
}
fn p_weighted() -> InputParameters {
    crate::mortar::consumer()
        .set_default("interpolate_normals", false)
        .only(&[("debug_mesh", "false"), ("interpolate_normals", "false")])
        .def(
            "incremental",
            Ty::Bool,
            false,
            "Whether to accumulate mortar auxiliary kernel value",
        )
}

pub(crate) const CLASSES: &[Class] = &[
    Class::new(
        "WeightedGapAux",
        Base::AuxKernel,
        p_weighted,
        Builder::Aux(|_| Ok(Box::new(Weighted))),
    ),
    Class::new("GapValueAux", Base::AuxKernel, p_value, Builder::Aux(value)),
    Class::new(
        "PenetrationAux",
        Base::AuxKernel,
        p_penetration,
        Builder::Aux(penetration),
    ),
];

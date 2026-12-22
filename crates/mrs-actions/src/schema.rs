// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Declared parameters of every ported class, as data for parity checks and front ends.

use crate::mesh;
use mrs_params::{InputParameters, Ty};

const ORDERS: &str = "CONSTANT FIRST SECOND THIRD FOURTH FIFTH SIXTH SEVENTH EIGHTH NINTH";
const FAMILIES: &str = "LAGRANGE MONOMIAL HERMITE SCALAR HIERARCHIC CLOUGH XYZ SZABAB BERNSTEIN \
     L2_LAGRANGE L2_HIERARCHIC NEDELEC_ONE LAGRANGE_VEC MONOMIAL_VEC RAVIART_THOMAS \
     RATIONAL_BERNSTEIN SIDE_HIERARCHIC L2_HIERARCHIC_VEC L2_LAGRANGE_VEC L2_RAVIART_THOMAS";

pub(crate) fn variable() -> InputParameters {
    InputParameters::new()
        .def(
            "family",
            Ty::Enum(FAMILIES),
            "LAGRANGE",
            "Family of FE shape functions",
        )
        .def(
            "order",
            Ty::Enum(ORDERS),
            "FIRST",
            "Order of the FE shape function",
        )
        .opt(
            "block",
            Ty::Strs,
            "The list of blocks (ids or names) that this object will be applied",
        )
        .opt(
            "initial_condition",
            Ty::Reals,
            "A constant initial condition for this variable",
        )
        .def(
            "components",
            Ty::Uint,
            1,
            "Number of components for an array variable",
        )
        .def(
            "fv",
            Ty::Bool,
            false,
            "True to make this variable a finite volume variable",
        )
        .ignored(&[
            "scaling",
            "outputs",
            "use_dual",
            "implicit",
            "eigen",
            "p_refinement",
            "control_tags",
        ])
        .unported(&[
            "initial_from_file_var",
            "initial_from_file_timestep",
            "solver_sys",
            "array",
            "array_var_component_names",
            "disable_p_refinement",
        ])
}

/// Declared parameters of a ported class; `None` if it is not ported.
pub fn schema(class: &str) -> Option<InputParameters> {
    mrs_objects::find_class(class)
        .map(|c| c.params())
        .or_else(|| mesh::schema(class))
        .or_else(|| crate::run::schema(class))
}

/// Names of all ported classes, sorted.
pub fn ported_classes() -> Vec<&'static str> {
    let mut v: Vec<&str> = mrs_objects::registry()
        .map(|c| c.name)
        .chain(mesh::CLASSES)
        .collect();
    v.extend(crate::run::CLASSES);
    v.sort_unstable();
    v
}

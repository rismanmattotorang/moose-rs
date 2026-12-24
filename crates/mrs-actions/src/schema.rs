// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Declared parameters of every ported class, as data for parity checks and front ends.

use crate::mesh;
use mrs_params::{InputParameters, Ty};

pub(crate) const ORDERS: &str =
    "CONSTANT FIRST SECOND THIRD FOURTH FIFTH SIXTH SEVENTH EIGHTH NINTH";
const FAMILIES: &str = "LAGRANGE MONOMIAL HERMITE SCALAR HIERARCHIC CLOUGH XYZ SZABAB BERNSTEIN \
     L2_LAGRANGE L2_HIERARCHIC NEDELEC_ONE LAGRANGE_VEC MONOMIAL_VEC RAVIART_THOMAS \
     RATIONAL_BERNSTEIN SIDE_HIERARCHIC L2_HIERARCHIC_VEC L2_LAGRANGE_VEC L2_RAVIART_THOMAS";

/// Parameters of a sub-block of `[BCs/Periodic]`.
pub(crate) fn periodic() -> InputParameters {
    InputParameters::new()
        .opt(
            "variable",
            Ty::Strs,
            "Variable(s) to apply periodic boundary conditions to; if unset, apply to all field variables.",
        )
        .opt(
            "auto_direction",
            Ty::Strs,
            "If using a generated mesh, the dimension(s) you want to mark as periodic.",
        )
        .opt("primary", Ty::Str, "Boundary associated with the primary boundary.")
        .opt(
            "secondary",
            Ty::Str,
            "Boundary associated with the secondary boundary.",
        )
        .opt(
            "translation",
            Ty::Point,
            "Vector that translates coordinates on the primary boundary to coordinates on the secondary boundary.",
        )
        .opt(
            "transform_func",
            Ty::Strs,
            "Functions that specify the transformation",
        )
        .opt(
            "inv_transform_func",
            Ty::Strs,
            "Functions that specify the inverse transformation",
        )
}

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
        .opt(
            "initial_from_file_var",
            Ty::Str,
            "Gives the name of a variable for which to read an initial condition from a mesh file",
        )
        .def(
            "initial_from_file_timestep",
            Ty::Str,
            "LATEST",
            "Gives the time step number (or \"LATEST\") for which to read the Exodus solution",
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
        .def(
            "array",
            Ty::Bool,
            false,
            "True to make this variable an array variable regardless of number of components.",
        )
        .opt(
            "array_var_component_names",
            Ty::Strs,
            "Only for use with array variables, allows setting custom names for each component.",
        )
        .opt(
            "scaling",
            Ty::Reals,
            "Specifies a scaling factor to apply to this variable",
        )
        .opt("outputs", Ty::Strs, "Vector of output names where you would like to restrict the output of variables(s) associated with this object")
        .def(
            "use_dual",
            Ty::Bool,
            false,
            "True to use dual basis for Lagrange multipliers",
        )
        .ignored(&[
            "implicit",
            "eigen",
            "p_refinement",
            "control_tags",
        ])
        .unported(&[
            "solver_sys",
            "disable_p_refinement",
        ])
}

/// Declared parameters of a ported class; `None` if it is not ported.
pub fn schema(class: &str) -> Option<InputParameters> {
    crate::find_class(class)
        .map(|c| c.params())
        .or_else(|| mesh::schema(class))
        .or_else(|| crate::run::schema(class))
        .or_else(|| crate::control::schema(class))
        .or_else(|| crate::convergence::schema(class))
        .or_else(|| crate::multiapps::schema(class))
        .or_else(|| crate::transfers::schema(class))
}

/// Names of all ported classes, sorted.
pub fn ported_classes() -> Vec<&'static str> {
    let mut v: Vec<&str> = crate::registry()
        .map(|c| c.name)
        .chain(mesh::CLASSES)
        .chain(crate::generators::CLASSES)
        .chain(crate::joining::CLASSES)
        .chain(crate::extruding::CLASSES)
        .chain(crate::reshaping::CLASSES)
        .chain(crate::quadrilateral::CLASSES)
        .chain(crate::numbering::CLASSES)
        .chain(crate::splitting::CLASSES)
        .chain(crate::refining::CLASSES)
        .chain(crate::surfaces::CLASSES)
        .chain(crate::curved::CLASSES)
        .chain([
            crate::radiation::PATCHES,
            crate::spline::CLASS,
            crate::diagnostics::CLASS,
        ])
        .chain(crate::metadata::CLASSES)
        .collect();
    v.extend(crate::run::CLASSES);
    v.extend(crate::control::CLASSES);
    v.extend(crate::chain::CLASSES);
    v.extend(crate::convergence::CLASSES);
    v.extend(crate::multiapps::CLASSES);
    v.extend(crate::transfers::CLASSES);
    v.sort_unstable();
    v
}

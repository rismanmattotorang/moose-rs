// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Auxiliary kernels that read the vectors and matrices that terms are tagged with. Ported
//! from `framework/include/auxkernels/TagAuxBase.h` and the classes based on it.

use crate::aux::none;
use crate::build::{Base, Build, Builder, Class, Field};
use crate::{Aux, Coupled, Ctx, Qp};
use mrs_core::{Error, Result};
use mrs_params::{InputParameters, Ty};

/// Names of the tags beyond those that always exist, by their bits less one.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct TagNames {
    pub vectors: Vec<String>,
    pub solutions: Vec<String>,
    pub matrices: Vec<String>,
    /// Time derivatives have their own vector.
    pub transient: bool,
}

/// A tagged vector, or the diagonal of a tagged matrix.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Tagged {
    /// The residual, and its parts with and without time derivatives.
    Residual,
    Time,
    Static,
    /// Another vector by its bit.
    Vector(u8),
    Solution,
    /// A matrix by its bit; the first is the Jacobian.
    Matrix(u8),
}

impl TagNames {
    /// The vector called `name`, whatever its case.
    pub fn vector(&self, name: &str) -> Option<Tagged> {
        let up = name.to_uppercase();
        Some(match &*up {
            "RESIDUAL" => Tagged::Residual,
            "NONTIME" => Tagged::Static,
            "TIME" if self.transient => Tagged::Time,
            "SOLUTION" => Tagged::Solution,
            _ => Tagged::Vector(bit(&self.vectors, &up)?),
        })
    }
    pub fn matrix(&self, name: &str) -> Option<Tagged> {
        let up = name.to_uppercase();
        Some(Tagged::Matrix(match &*up {
            "SYSTEM" => 0,
            _ => bit(&self.matrices, &up)?,
        }))
    }
}
fn bit(names: &[String], name: &str) -> Option<u8> {
    let k = names.iter().position(|n| n == name)?;
    u8::try_from(k + 1).ok()
}

/// What a kernel copies: the entries of the tag that belong to a variable.
#[derive(Clone, Copy, Debug)]
pub struct TagCopy {
    pub from: Tagged,
    pub of: usize,
    /// Without the scaling factor of the variable.
    pub unscaled: bool,
}
impl Aux for TagCopy {
    /// Never asked for: the entries are copied as a whole.
    fn value(&self, _: &Ctx, _: &Qp<f64>) -> f64 {
        0.0
    }
    fn copies(&self) -> Option<TagCopy> {
        Some(*self)
    }
}

fn base() -> InputParameters {
    none()
        .req(
            "v",
            Ty::Str,
            "The coupled variable whose components are coupled to AuxVariable",
        )
        .def(
            "scaled",
            Ty::Bool,
            true,
            "Return value depending on the variable scaling/autoscaling.",
        )
        .set_default("execute_on", "TIMESTEP_END")
}
fn p_vector() -> InputParameters {
    p_array().def(
        "remove_variable_scaling",
        Ty::Bool,
        false,
        "Whether to remove variable scaling from DOF value.",
    )
}
fn p_array() -> InputParameters {
    base().req(
        "vector_tag",
        Ty::Str,
        "Name of the vector tag to extract values from",
    )
}
fn p_matrix() -> InputParameters {
    base().def(
        "matrix_tag",
        Ty::Str,
        "TagName",
        "Tag Name this Aux works on",
    )
}

fn vector(b: &mut Build) -> Result<Box<dyn Aux>> {
    let name = b.p.str("vector_tag")?;
    let from = b.env.tags.vector(&name).ok_or_else(|| {
        let known = (b.env.tags.solutions).contains(&name.to_uppercase());
        if known {
            return Error::not_ported("reading a tagged solution vector is not ported yet")
                .at(b.p.loc_of("vector_tag"));
        }
        b.p.err(
            "vector_tag",
            format_args!("Vector tag '{}' does not exist", name.to_uppercase()),
        )
    })?;
    // the kernels for array variables do not look at this parameter
    let mut unscaled = b.p.class == "ScalarTagVectorAux" && !b.p.bool("scaled")?;
    if b.p.declares("remove_variable_scaling") {
        unscaled = b.p.bool("remove_variable_scaling")?;
        if b.p.is_set("scaled") {
            b.env.deprecated.push("The 'scaled' parameter has been deprecated. Please use the 'remove_variable_scaling' parameter instead.".into());
            if b.p.is_set("remove_variable_scaling") {
                return Err(b.p.err("scaled", "You cannot set both the 'scaled' and 'remove_variable_scaling' parameters. Please use only the 'remove_variable_scaling' parameter."));
            }
            unscaled = !b.p.bool("scaled")?;
        }
        if unscaled && from == Tagged::Solution {
            return Err(b.p.err("vector_tag", "The provided vector tag does not correspond to a tagged residual vector, which is the only kind of vector tag type for which scaling is applicable, yet variable scaling is requested to be removed."));
        }
    }
    copy(b, from, unscaled)
}

fn matrix(b: &mut Build) -> Result<Box<dyn Aux>> {
    let name = b.p.str("matrix_tag")?;
    let from = b.env.tags.matrix(&name).ok_or_else(|| {
        let text = format_args!("Matrix tag: {} does not exist", name.to_uppercase()).to_string();
        b.p.err("matrix_tag", text)
    })?;
    let unscaled = !b.p.bool("scaled")?;
    copy(b, from, unscaled)
}

fn copy(b: &mut Build, from: Tagged, unscaled: bool) -> Result<Box<dyn Aux>> {
    let [own, all] = ["variable", "v"].map(|n| b.p.str(n).and_then(|v| b.components_of(n, &v)));
    if own?.len() != all?.len() {
        return Err(b.p.err("variable", "The AuxVariable this AuxKernel is acting on has to have the same number of components as the variable 'v'"));
    }
    let Coupled::Sol(of) = b.coupled_component("v")? else {
        return Err(Error::not_ported(
            "the tagged vectors of the auxiliary system are not ported yet",
        )
        .at(b.p.loc_of("v")));
    };
    Ok(Box::new(TagCopy { from, of, unscaled }))
}

fn p_scalar_vector() -> InputParameters {
    base().def(
        "vector_tag",
        Ty::Str,
        "TagName",
        "Tag Name this Aux works on",
    )
}

const fn a(
    name: &'static str,
    base: Base,
    field: Field,
    p: fn() -> InputParameters,
    b: fn(&mut Build) -> Result<Box<dyn Aux>>,
) -> Class {
    Class::new(name, base, p, Builder::Aux(b)).on(field)
}
pub(crate) const CLASSES: &[Class] = &[
    a(
        "TagVectorAux",
        Base::AuxKernel,
        Field::Standard,
        p_vector,
        vector,
    ),
    a(
        "TagMatrixAux",
        Base::AuxKernel,
        Field::Standard,
        p_matrix,
        matrix,
    ),
    a(
        "TagVectorArrayVariableAux",
        Base::AuxKernel,
        Field::Array,
        p_array,
        vector,
    ),
    a(
        "TagVectorArrayVariableValueAux",
        Base::AuxKernel,
        Field::Array,
        p_array,
        vector,
    ),
    a(
        "TagVectorDofValueAux",
        Base::AuxKernel,
        Field::Standard,
        p_array,
        vector,
    ),
    a(
        "ScalarTagVectorAux",
        Base::AuxScalarKernel,
        Field::Scalar,
        p_scalar_vector,
        vector,
    ),
    a(
        "ScalarTagMatrixAux",
        Base::AuxScalarKernel,
        Field::Scalar,
        p_matrix,
        matrix,
    ),
];

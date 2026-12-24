// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! The tags of the input: their names in `[Problem]`, and the vectors and matrices that each
//! object fills. Ported from `framework/src/interfaces/TaggingInterface.C`.

use crate::Item;
use mrs_assembly::Tags;
use mrs_core::{Error, Result};
use mrs_dof::VarSpec;
use mrs_exec::Save;
use mrs_hit::Node;
use mrs_objects::{Base, Build, Builder, Class, Coupled, TagNames, Tagged};
use mrs_params::{InputParameters, words};

/// Bits from here on belong to auxiliary variables that save contributions.
const HIDDEN: usize = 32;

/// The tags that `[Problem]` declares.
pub(crate) fn names(root: &Node) -> Result<TagNames> {
    let list = |param: &str| -> Result<Vec<String>> {
        let Some(text) = root.str(&format!("Problem/{param}")) else {
            return Ok(Vec::new());
        };
        if text.contains(';') {
            let text = "tags of more than one nonlinear system are not ported yet";
            return Err(Error::not_ported(text));
        }
        let mut all: Vec<String> = Vec::new();
        for n in words(&text) {
            let n = n.to_uppercase();
            if !all.contains(&n) {
                all.push(n);
            }
        }
        if all.len() + 1 >= HIDDEN {
            return Err(Error::not_ported(format!(
                "more than {} tags are not ported yet",
                HIDDEN - 2
            )));
        }
        Ok(all)
    };
    if !list("not_zeroed_tag_vectors")?.is_empty() {
        let text = "parameter 'not_zeroed_tag_vectors' is not ported yet";
        return Err(Error::not_ported(text));
    }
    Ok(TagNames {
        vectors: list("extra_tag_vectors")?,
        solutions: list("extra_tag_solutions")?,
        matrices: list("extra_tag_matrices")?,
        transient: root.str("Executioner/type").as_deref() == Some("Transient"),
    })
}

/// Upstream makes auxiliary kernels before the terms, so this error comes first.
pub(crate) fn check_kernels(root: &Node, known: &TagNames) -> Result<()> {
    let blocks =
        (root.sections()).filter(|s| s.name() == "AuxVariables" || s.name() == "AuxKernels");
    for b in blocks
        .flat_map(|s| s.sections())
        .flat_map(|b| b.sections().chain([b]))
    {
        let tag = b.str("vector_tag").unwrap_or_default().to_uppercase();
        if b.str("type").as_deref() == Some("TagVectorAux")
            && b.str("remove_variable_scaling").as_deref() == Some("true")
            && known.solutions.contains(&tag)
        {
            return Err(Error::input("The provided vector tag does not correspond to a tagged residual vector, which is the only kind of vector tag type for which scaling is applicable, yet variable scaling is requested to be removed.").at(&b.loc));
        }
    }
    Ok(())
}

/// What an object fills.
pub(crate) fn of_object(known: &TagNames, c: &Class, p: &InputParameters) -> Result<Tags> {
    let usual = Tags::default();
    let default = match c.base {
        Base::NodalBc => "RESIDUAL",
        Base::Kernel
        | Base::IntegratedBc
        | Base::ScalarKernel
        | Base::NodalKernel
        | Base::DgKernel
        | Base::InterfaceKernel
        | Base::DiracKernel
        | Base::Constraint
        | Base::Mortar => match c.time {
            true => "TIME",
            false => "NONTIME",
        },
        _ => return Ok(usual),
    };
    let set = |n: &str| p.declares(n) && p.is_set(n);
    let list = |n: &str| match set(n) {
        true => p.strs(n).iter().map(|t| t.to_uppercase()).collect(),
        false => Vec::new(),
    };
    let own = p.declares("matrix_only") && p.bool("matrix_only")?;
    let vectors: Vec<String> = match set("vector_tags") {
        true => list("vector_tags"),
        false if own => Vec::new(),
        false => vec![default.into()],
    };
    if vectors.iter().any(|t| t == "PREVIOUS") {
        return Err(
            Error::not_ported("fixed point iterations are not ported yet")
                .at(p.loc_of("vector_tags")),
        );
    }
    if vectors.is_empty() && !own {
        return Err(p.obj_err(format_args!(
            "MUST provide at least one vector_tag for Kernel: {}",
            p.name
        )));
    }
    let mut tags = Tags {
        vectors: 0,
        abs: 0,
        matrices: 0,
    };
    let other = |param: &str| {
        Error::not_ported("tags other than the usual one and those of [Problem] are not ported yet")
            .at(p.loc_of(param))
    };
    for (param, what, names) in [
        ("vector_tags", "Vector", vectors),
        (
            "extra_vector_tags",
            "Extra vector",
            list("extra_vector_tags"),
        ),
        (
            "absolute_value_vector_tags",
            "Absolute value vector",
            list("absolute_value_vector_tags"),
        ),
    ] {
        let absolute = param.starts_with("abs");
        for t in names {
            if t == "SOLUTION" || known.solutions.contains(&t) {
                return Err(p.err(
                    param,
                    format_args!(
                        "{what} tag '{t}' for Kernel '{}' is not a residual vector tag",
                        p.name
                    ),
                ));
            }
            // a time derivative is refused where the steady solve finds it
            let bit = match known.vector(&t) {
                _ if t == default && !absolute => 0,
                Some(Tagged::Vector(k)) => k,
                Some(_) => return Err(other(param)),
                None => {
                    let text = format_args!("Vector tag '{t}' does not exist").to_string();
                    return Err(p.err(param, text));
                }
            };
            *(if absolute {
                &mut tags.abs
            } else {
                &mut tags.vectors
            }) |= 1 << bit;
        }
    }
    let matrices = match set("matrix_tags") {
        true => list("matrix_tags"),
        false if p.class == "MassMatrix" => Vec::new(),
        false => vec!["SYSTEM".into()],
    };
    for (param, names) in [
        ("matrix_tags", matrices),
        ("extra_matrix_tags", list("extra_matrix_tags")),
    ] {
        for t in names {
            tags.matrices |= match known.matrix(&t) {
                Some(Tagged::Matrix(k)) => 1 << k,
                // time derivatives have a matrix that only an eigenvalue solve reads
                _ if t == "TIME" && c.time => 0,
                _ if t == "TIME" || t == "NONTIME" => return Err(other(param)),
                _ => return Err(p.err(param, format_args!("Matrix tag: {t} does not exist"))),
            };
        }
    }
    let plain = matches!(c.base, Base::Constraint)
        || matches!(c.build, Builder::Lumped | Builder::GapSource(_));
    if plain && tags != usual {
        let text = format!("tags of {} are not ported yet", c.name);
        return Err(Error::not_ported(text).at(&p.loc));
    }
    Ok(tags)
}

/// The auxiliary variables that keep contributions.
#[derive(Default)]
pub(crate) struct Saves(pub Vec<Save>);

impl Saves {
    /// The tags of `i`, whose rows belong to the unknown `of`, with those of the variables in
    /// `save_in` and `diag_save_in`. An object at an interface has a `side`: 0 or 1.
    pub fn tags(
        &mut self,
        i: &Item,
        b: &mut Build,
        of: usize,
        side: Option<usize>,
        (solution, aux): (&[VarSpec], &[VarSpec]),
    ) -> Result<Tags> {
        let mut tags = i.tags;
        for (param, sides, diagonal) in [
            ("save_in", "save_in_var_side", false),
            ("diag_save_in", "diag_save_in_var_side", true),
        ] {
            if !i.p.declares(param) || !i.p.is_set(param) {
                continue;
            }
            let names = i.p.strs(param);
            let at = match side {
                Some(_) => i.p.strs(sides),
                None => Vec::new(),
            };
            if side.is_some() && at.len() != names.len() {
                return Err(i.p.err(
                    param,
                    format_args!("{param} and {sides} must be the same length"),
                ));
            }
            for (k, name) in names.iter().enumerate() {
                if let Some(s) = side
                    && !at[k].eq_ignore_ascii_case(["m", "s"][s])
                {
                    continue;
                }
                let v = b.components_of(param, name)?;
                let var = match v.get(b.comp) {
                    Some(&Coupled::Aux(var)) => var,
                    Some(_) => {
                        let what = if diagonal { "diag save-in" } else { "save-in" };
                        return Err(Error::input(format!(
                            "{}/{param}: cannot use solution variable as {what} variable",
                            i.p.path
                        ))
                        .at(i.p.loc_of(param)));
                    }
                    None => {
                        let text = "the variable has fewer components than 'variable'";
                        return Err(i.p.err(param, text));
                    }
                };
                if aux[var].fe != solution[of].fe {
                    return Err(i.p.err(param, format_args!("saved-in auxiliary variable is incompatible with the object's nonlinear variable: '{}' and '{}' have different orders or families", aux[var].name, solution[of].name)));
                }
                if diagonal && i.p.class.starts_with("AD") {
                    // as upstream, whose code for this is never reached
                    let text = format!(
                        "{}: '{param}' of an object with automatic differentiation stays zero, as in MOOSE; use a matrix tag instead.",
                        i.p.path
                    );
                    if !b.env.remarks.contains(&text) {
                        b.env.remarks.push(text);
                    }
                    continue;
                }
                let known = self.0.iter().find(|s| s.var == var);
                if known.is_some_and(|s| s.of != of || s.diagonal != diagonal) {
                    return Err(Error::not_ported(
                        "saving contributions to several variables in one is not ported yet",
                    )
                    .at(i.p.loc_of(param)));
                }
                let bit = match known {
                    Some(s) => s.bit,
                    None => {
                        let bit = HIDDEN + self.0.len();
                        if bit >= 64 {
                            return Err(Error::not_ported(
                                "saving contributions in more than 32 variables is not ported yet",
                            ));
                        }
                        self.0.push(Save {
                            bit: bit as u8,
                            var,
                            of,
                            diagonal,
                        });
                        bit as u8
                    }
                };
                match diagonal {
                    true => tags.matrices |= 1 << bit,
                    false => tags.vectors |= 1 << bit,
                }
            }
        }
        Ok(tags)
    }
}

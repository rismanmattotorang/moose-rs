// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Dampers: they shorten the update of a nonlinear iteration.

use crate::build::{Base, Build, Builder, Class};
use mrs_core::Result;
use mrs_params::{InputParameters, Ty};

/// How much of an update is taken.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Damper {
    Constant(f64),
    /// The least that a rule allows at the nodes or the quadrature points of a variable.
    Local {
        nodal: bool,
        rule: Rule,
    },
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Rule {
    Bounds { min: f64, max: f64 },
    Increment { max: f64, fractional: bool },
}

impl Rule {
    /// The part of the update that is allowed where the full one leads to `u`; `step` is the
    /// value before it minus `u`.
    pub fn at(self, u: f64, step: f64) -> f64 {
        match self {
            Self::Bounds { min, .. } if u < min => 1.0 + (u - min) / step,
            Self::Bounds { max, .. } if u > max => 1.0 + (u - max) / step,
            Self::Bounds { .. } => 1.0,
            Self::Increment { max, fractional } => {
                let scale = if fractional { u.abs() } else { 1.0 };
                let size = step.abs() / scale;
                if size > max { max / size } else { 1.0 }
            }
        }
    }
}

fn on_variable() -> InputParameters {
    InputParameters::new()
        .req(
            "variable",
            Ty::Str,
            "The name of the variable that this damper operates on",
        )
        .ignored(&["prop_getter_suffix", "use_interpolated_state"])
}
fn bounds() -> InputParameters {
    on_variable()
        .def(
            "max_value",
            Ty::Real,
            f64::MAX,
            "The maximum permissible iterative value for the variable.",
        )
        .def(
            "min_value",
            Ty::Real,
            f64::MIN,
            "The minimum permissible iterative value for the variable.",
        )
}
fn bounded(b: &Build, nodal: bool) -> Result<Damper> {
    let [min, max] = [b.p.real("min_value")?, b.p.real("max_value")?];
    if min > max {
        return Err(b.p.obj_err("max_value must be greater than min_value"));
    }
    let rule = Rule::Bounds { min, max };
    Ok(Damper::Local { nodal, rule })
}

pub const CLASSES: &[Class] = &[
    Class::new(
        "ConstantDamper",
        Base::Damper,
        || {
            InputParameters::new().req(
                "damping",
                Ty::Real,
                "The percentage (between 0 and 1) of the newton update to take.",
            )
        },
        Builder::Damper(|b| Ok(Damper::Constant(b.p.real("damping")?))),
    ),
    Class::new(
        "BoundingValueElementDamper",
        Base::Damper,
        bounds,
        Builder::Damper(|b| bounded(b, false)),
    ),
    Class::new(
        "BoundingValueNodalDamper",
        Base::Damper,
        bounds,
        Builder::Damper(|b| bounded(b, true)),
    ),
    Class::new(
        "MaxIncrement",
        Base::Damper,
        || {
            on_variable()
                .req(
                    "max_increment",
                    Ty::Real,
                    "The maximum newton increment for the variable.",
                )
                .range("max_increment", "max_increment > 0")
                .def("increment_type", Ty::Enum("absolute fractional"), "absolute", "Type of increment to compare against max_increment. 'absolute': use variable increment. 'fractional': use variable increment divided by the variable value.")
        },
        Builder::Damper(|b| {
            let rule = Rule::Increment {
                max: b.p.real("max_increment")?,
                fractional: b.p.option("increment_type")? == "FRACTIONAL",
            };
            Ok(Damper::Local { nodal: false, rule })
        }),
    ),
];

#[cfg(test)]
mod tests {
    use super::Rule;

    #[test]
    fn updates_end_at_the_limit() {
        // from 0.5 to 2, limited to 1
        let limit = Rule::Bounds { min: 0.0, max: 1.0 };
        assert!((limit.at(2.0, -1.5) - 1.0 / 3.0).abs() < 1e-15);
        assert!((limit.at(-1.0, 1.5) - 1.0 / 3.0).abs() < 1e-15);
        assert_eq!(limit.at(0.7, -0.2), 1.0);
        let most = |fractional| Rule::Increment {
            max: 0.1,
            fractional,
        };
        assert!((most(false).at(2.0, 0.4) - 0.25).abs() < 1e-15);
        assert!((most(true).at(2.0, 0.4) - 0.5).abs() < 1e-15);
    }
}

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// It has no counterpart in MOOSE. Written by the Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! The correlation of Potts and Guy for the permeability of skin to a compound in water.
//!
//! `log10 Kp [cm/s] = -6.3 + 0.71 log10 Kow - 0.0061 MW`, with the octanol-water partition
//! coefficient `Kow` and the molecular weight `MW` in g/mol (Potts RO, Guy RH: Predicting skin
//! permeability. Pharmaceutical Research 9 (1992) 663-669). The authors fitted it to
//! permeabilities of compounds with `MW` from 18 to above 750 and `log Kow` from -3 to +6.
//!
//! A correlation is an estimate. The function returns an interval with its provenance and
//! never a bare number (invariant 10). The paper gives no half-width that could be taken over,
//! so the caller states one in decades and it is recorded as the caller's.

use std::fmt;

/// An estimate with the bounds it is believed to lie in.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Interval {
    pub lower: f64,
    pub central: f64,
    pub upper: f64,
}

/// Where an estimate comes from.
#[derive(Clone, Debug, PartialEq)]
pub struct Provenance {
    /// Name of the model.
    pub model: &'static str,
    /// The publication.
    pub source: &'static str,
    /// The formula as evaluated.
    pub formula: &'static str,
    /// The inputs, by name.
    pub inputs: Vec<(&'static str, f64)>,
    /// How the bounds were obtained.
    pub interval: String,
}

/// A property that was estimated: interval, unit and provenance.
#[derive(Clone, Debug, PartialEq)]
pub struct Estimate {
    pub value: Interval,
    pub unit: &'static str,
    pub provenance: Provenance,
}
impl fmt::Display for Estimate {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let (v, p) = (&self.value, &self.provenance);
        write!(
            f,
            "{:e} [{:e}, {:e}] {} ({}; {}; {})",
            v.central, v.lower, v.upper, self.unit, p.model, p.source, p.interval
        )
    }
}

/// Why no estimate is given.
#[derive(Clone, Debug, PartialEq)]
pub enum PottsGuyError {
    /// An input is outside the range of the data behind the correlation.
    OutsideDomain {
        input: &'static str,
        value: f64,
        range: [f64; 2],
    },
    /// The half-width of the interval is not a positive, finite number of decades.
    NoInterval(f64),
}
impl fmt::Display for PottsGuyError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::OutsideDomain {
                input,
                value,
                range: [a, b],
            } => write!(
                f,
                "{input} = {value} is outside [{a}, {b}], the range of the data behind the correlation of Potts and Guy"
            ),
            Self::NoInterval(w) => write!(
                f,
                "the half-width of the interval, {w} decades, must be positive and finite: an estimate without an interval is not accepted"
            ),
        }
    }
}
impl std::error::Error for PottsGuyError {}

/// Range of the molecular weight in g/mol.
pub const MW_RANGE: [f64; 2] = [18.0, 750.0];
/// Range of the logarithm of the octanol-water partition coefficient.
pub const LOG_KOW_RANGE: [f64; 2] = [-3.0, 6.0];

/// Permeability coefficient of skin, from water, in m/s.
///
/// `log_kow` is `log10 Kow`, `molecular_weight` is in g/mol, and `half_width` is the half-width
/// of the interval in decades of `Kp`: the bounds are the central value divided and multiplied
/// by `10^half_width`.
pub fn potts_guy_permeability(
    log_kow: f64,
    molecular_weight: f64,
    half_width: f64,
) -> Result<Estimate, PottsGuyError> {
    let inside = |input, value: f64, range: [f64; 2]| match value >= range[0] && value <= range[1] {
        true => Ok(()),
        false => Err(PottsGuyError::OutsideDomain {
            input,
            value,
            range,
        }),
    };
    inside("log_kow", log_kow, LOG_KOW_RANGE)?;
    inside("molecular_weight", molecular_weight, MW_RANGE)?;
    if !(half_width > 0.0 && half_width.is_finite()) {
        return Err(PottsGuyError::NoInterval(half_width));
    }
    // cm/s to m/s: two decades
    let log_kp = -6.3 + 0.71 * log_kow - 0.0061 * molecular_weight - 2.0;
    Ok(Estimate {
        value: Interval {
            lower: 10f64.powf(log_kp - half_width),
            central: 10f64.powf(log_kp),
            upper: 10f64.powf(log_kp + half_width),
        },
        unit: "m/s",
        provenance: Provenance {
            model: "Potts-Guy",
            source: "Potts RO, Guy RH: Predicting skin permeability. Pharm Res 9 (1992) 663-669",
            formula: "log10 Kp [cm/s] = -6.3 + 0.71 log10 Kow - 0.0061 MW",
            inputs: vec![("log_kow", log_kow), ("molecular_weight", molecular_weight)],
            interval: format!("plus and minus {half_width} decades, stated by the caller"),
        },
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn value_interval_and_provenance() {
        // log Kp [cm/s] = -6.3 + 0.71 * 2 - 0.0061 * 100 = -5.49
        let e = potts_guy_permeability(2.0, 100.0, 0.5).expect("inside the domain");
        let log = |x: f64| x.log10();
        assert!((log(e.value.central) + 7.49).abs() < 1e-12);
        assert!((log(e.value.lower) + 7.99).abs() < 1e-12);
        assert!((log(e.value.upper) + 6.99).abs() < 1e-12);
        assert_eq!(e.unit, "m/s");
        assert_eq!(e.provenance.inputs[1], ("molecular_weight", 100.0));
        assert!(e.to_string().contains("Potts"));
    }

    #[test]
    fn rejected_outside_the_domain_and_without_an_interval() {
        assert!(matches!(
            potts_guy_permeability(7.0, 100.0, 0.5),
            Err(PottsGuyError::OutsideDomain {
                input: "log_kow",
                ..
            })
        ));
        assert!(matches!(
            potts_guy_permeability(1.0, 900.0, 0.5),
            Err(PottsGuyError::OutsideDomain {
                input: "molecular_weight",
                ..
            })
        ));
        for w in [0.0, -1.0, f64::NAN, f64::INFINITY] {
            assert!(matches!(
                potts_guy_permeability(1.0, 100.0, w),
                Err(PottsGuyError::NoInterval(_))
            ));
        }
        assert!(potts_guy_permeability(f64::NAN, 100.0, 0.5).is_err());
    }
}

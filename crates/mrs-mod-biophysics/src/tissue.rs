// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// It has no counterpart in MOOSE. Written by the Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Thermal properties of tissue with their source.
//!
//! Every number below is the average and the standard deviation that the IT'IS database gives
//! for the tissue, with the number of studies behind it, read from the pages of the database
//! on 25 December 2026. Nothing is interpolated or estimated here; a tissue or a quantity that
//! was not read from the source is absent.

/// The source of every value in [`TISSUES`] and [`BLOOD`].
pub const SOURCE: &str = "Baumgartner C, Hasgall PA, Di Gennaro F, Neufeld E, Lloyd B, Gosselin MC, Payne D, Klingenboeck A, Kuster N: IT'IS Database for thermal and electromagnetic parameters of biological tissues, Version 5.0, 21 August 2025, DOI 10.13099/VIP21000-05-0, itis.swiss/database";

/// A tabulated quantity: average, standard deviation and number of studies in the source.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Measured {
    pub mean: f64,
    pub sd: f64,
    pub studies: u32,
}
impl Measured {
    /// The interval of one standard deviation around the average.
    pub fn interval(self) -> [f64; 2] {
        [self.mean - self.sd, self.mean + self.sd]
    }
}
const fn m(mean: f64, sd: f64, studies: u32) -> Measured {
    Measured { mean, sd, studies }
}

/// Thermal properties of one tissue, in the units of the source.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Tissue {
    /// Name as in the source.
    pub name: &'static str,
    /// Density in kg/m^3.
    pub density: Measured,
    /// Specific heat capacity in J/(kg K).
    pub specific_heat: Measured,
    /// Thermal conductivity in W/(m K).
    pub thermal_conductivity: Measured,
    /// Heat transfer rate (perfusion) in ml of blood per minute and kg of tissue.
    pub heat_transfer_rate: Measured,
    /// Heat generation rate (metabolism) in W/kg.
    pub heat_generation_rate: Measured,
}

/// The tissues that `TissueProperties` knows.
pub const TISSUES: &[Tissue] = &[
    Tissue {
        name: "Muscle",
        density: m(1090.0, 55.0, 14),
        specific_heat: m(3421.0, 460.0, 5),
        thermal_conductivity: m(0.49, 0.04, 8),
        heat_transfer_rate: m(37.0, 13.0, 58),
        heat_generation_rate: m(0.91, 0.03, 58),
    },
    Tissue {
        name: "Liver",
        density: m(1079.0, 56.0, 16),
        specific_heat: m(3540.0, 119.0, 5),
        thermal_conductivity: m(0.52, 0.03, 9),
        heat_transfer_rate: m(860.0, 170.0, 50),
        heat_generation_rate: m(9.93, 0.20, 50),
    },
    Tissue {
        name: "Fat",
        density: m(911.0, 51.0, 23),
        specific_heat: m(2348.0, 372.0, 6),
        thermal_conductivity: m(0.21, 0.02, 8),
        heat_transfer_rate: m(33.0, 13.0, 12),
        heat_generation_rate: m(0.51, 0.02, 12),
    },
    Tissue {
        name: "Skin",
        density: m(1109.0, 38.0, 10),
        specific_heat: m(3391.0, 233.0, 4),
        thermal_conductivity: m(0.37, 0.06, 8),
        heat_transfer_rate: m(106.0, 37.0, 12),
        heat_generation_rate: m(1.65, 0.06, 12),
    },
];

/// Blood, whose density and specific heat convert a perfusion rate into a heat sink. Its heat
/// transfer and heat generation rates do not enter the bioheat equation and are zero here.
pub const BLOOD: Tissue = Tissue {
    name: "Blood",
    density: m(1050.0, 19.0, 584),
    specific_heat: m(3617.0, 301.0, 3),
    thermal_conductivity: m(0.52, 0.03, 7),
    heat_transfer_rate: m(0.0, 0.0, 0),
    heat_generation_rate: m(0.0, 0.0, 0),
};

/// The entry of a tissue; the case of the name does not matter.
pub fn tissue(name: &str) -> Option<&'static Tissue> {
    TISSUES.iter().find(|t| t.name.eq_ignore_ascii_case(name))
}

/// The coefficient `beta = rho_b c_b w` of the perfusion term in W/(m^3 K).
///
/// `rate` is the heat transfer rate in ml/(min kg), `density` that of the tissue in kg/m^3,
/// and `blood` the product of density and specific heat of blood in J/(m^3 K). One ml per
/// minute is `1e-6 / 60` m^3/s.
pub fn perfusion_coefficient(rate: f64, density: f64, blood: f64) -> f64 {
    blood * rate * density * 1e-6 / 60.0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn perfusion_of_muscle() {
        let t = tissue("muscle").expect("entry");
        let blood = BLOOD.density.mean * BLOOD.specific_heat.mean;
        let beta = perfusion_coefficient(t.heat_transfer_rate.mean, t.density.mean, blood);
        // 1050 * 3617 * 37 * 1090 * 1e-6 / 60
        assert!((beta - 2_552.788_175).abs() < 1e-6, "{beta}");
        assert_eq!(
            t.thermal_conductivity.interval(),
            [0.49 - 0.04, 0.49 + 0.04]
        );
        assert!(tissue("bone").is_none());
    }
}

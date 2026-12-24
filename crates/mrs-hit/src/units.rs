// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Unit conversion for `${units ...}`, ported from `MooseUnits`.

/// Scale to SI, additive shift (temperatures), and exponents of m, kg, s, A, K, pieces, cd.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Unit {
    scale: f64,
    shift: f64,
    dim: [i32; 7],
}
impl Unit {
    /// The product with a power of another unit.
    fn times(self, u: Unit, e: i32) -> Unit {
        Unit {
            scale: match e {
                1 => self.scale * u.scale,
                -1 => self.scale / u.scale,
                e => self.scale * u.scale.powi(e),
            },
            shift: 0.0,
            dim: std::array::from_fn(|i| self.dim[i].saturating_add(u.dim[i].saturating_mul(e))),
        }
    }
}

const ONE: Unit = Unit {
    scale: 1.0,
    shift: 0.0,
    dim: [0; 7],
};

const PREFIXES: [(&str, f64); 20] = [
    ("Y", 1e24),
    ("Z", 1e21),
    ("E", 1e18),
    ("P", 1e15),
    ("T", 1e12),
    ("G", 1e9),
    ("M", 1e6),
    ("k", 1e3),
    ("h", 1e2),
    ("da", 1e1),
    ("d", 1e-1),
    ("c", 1e-2),
    ("m", 1e-3),
    ("mu", 1e-6),
    ("n", 1e-9),
    ("p", 1e-12),
    ("f", 1e-15),
    ("a", 1e-18),
    ("z", 1e-21),
    ("y", 1e-24),
];

/// `_unit_table`; the first name that ends a unit wins, and what is before it is the prefix.
#[rustfmt::skip]
const UNITS: [(&str, f64, f64, [i32; 7]); 42] = [
    ("Ohm", 1.0, 0.0, [2, 1, -3, -2, 0, 0, 0]),
    ("atm", 101.325e3, 0.0, [-1, 1, -2, 0, 0, 0, 0]),
    ("eV", 1.602_176_634e-19, 0.0, [2, 1, -2, 0, 0, 0, 0]),
    ("erg", 1e-7, 0.0, [2, 1, -2, 0, 0, 0, 0]),
    ("degC", 1.0, 273.15, [0, 0, 0, 0, 1, 0, 0]),
    ("degF", 5.0 / 9.0, 459.67, [0, 0, 0, 0, 1, 0, 0]),
    ("degR", 5.0 / 9.0, 0.0, [0, 0, 0, 0, 1, 0, 0]),
    ("Ang", 1e-10, 0.0, [1, 0, 0, 0, 0, 0, 0]),
    ("m", 1.0, 0.0, [1, 0, 0, 0, 0, 0, 0]),
    ("g", 0.001, 0.0, [0, 1, 0, 0, 0, 0, 0]),
    ("s", 1.0, 0.0, [0, 0, 1, 0, 0, 0, 0]),
    ("A", 1.0, 0.0, [0, 0, 0, 1, 0, 0, 0]),
    ("K", 1.0, 0.0, [0, 0, 0, 0, 1, 0, 0]),
    ("mol", 6.022_140_76e23, 0.0, [0, 0, 0, 0, 0, 1, 0]),
    ("cd", 1.0, 0.0, [0, 0, 0, 0, 0, 0, 1]),
    ("N", 1.0, 0.0, [1, 1, -2, 0, 0, 0, 0]),
    ("Pa", 1.0, 0.0, [-1, 1, -2, 0, 0, 0, 0]),
    ("J", 1.0, 0.0, [2, 1, -2, 0, 0, 0, 0]),
    ("cal", 4.184, 0.0, [2, 1, -2, 0, 0, 0, 0]),
    ("W", 1.0, 0.0, [2, 1, -3, 0, 0, 0, 0]),
    ("C", 1.0, 0.0, [0, 0, 1, 1, 0, 0, 0]),
    ("V", 1.0, 0.0, [2, 1, -3, -1, 0, 0, 0]),
    ("F", 1.0, 0.0, [-2, -1, 4, 2, 0, 0, 0]),
    ("S", 1.0, 0.0, [-2, -1, 3, 2, 0, 0, 0]),
    ("Wb", 1.0, 0.0, [2, 1, -2, -1, 0, 0, 0]),
    ("T", 1.0, 0.0, [0, 1, -2, -1, 0, 0, 0]),
    ("H", 1.0, 0.0, [2, 1, -2, -2, 0, 0, 0]),
    ("Ba", 0.1, 0.0, [-1, 1, -2, 0, 0, 0, 0]),
    ("dyn", 1e-5, 0.0, [1, 1, -2, 0, 0, 0, 0]),
    ("ft", 0.3048, 0.0, [1, 0, 0, 0, 0, 0, 0]),
    ("in", 25.4e-3, 0.0, [1, 0, 0, 0, 0, 0, 0]),
    ("lb", 0.453_592_37, 0.0, [0, 1, 0, 0, 0, 0, 0]),
    ("lbf", 4.448_221_615_260_5, 0.0, [1, 1, -2, 0, 0, 0, 0]),
    ("psi", 6.894_757e3, 0.0, [-1, 1, -2, 0, 0, 0, 0]),
    ("BTU", 1055.06, 0.0, [2, 1, -2, 0, 0, 0, 0]),
    ("bar", 1e5, 0.0, [-1, 1, -2, 0, 0, 0, 0]),
    ("h", 3600.0, 0.0, [0, 0, 1, 0, 0, 0, 0]),
    ("day", 86400.0, 0.0, [0, 0, 1, 0, 0, 0, 0]),
    ("year", 31_557_600.0, 0.0, [0, 0, 1, 0, 0, 0, 0]),
    ("l", 1e-3, 0.0, [3, 0, 0, 0, 0, 0, 0]),
    ("u", 1.660_539_066_60e-27, 0.0, [0, 3, 0, 0, 0, 0, 0]),
    ("at", 1.0, 0.0, [0, 0, 0, 0, 0, 1, 0]),
];

/// A number, or a unit with an SI prefix or a number before it.
fn atom(text: &str) -> Result<Unit, String> {
    let digits = text.find(|c: char| !(c.is_ascii_digit() || ".-".contains(c)));
    let whole = text.parse::<f64>().ok().filter(|x| x.is_finite());
    if let Some(scale) = whole {
        return Ok(Unit { scale, ..ONE });
    }
    let (number, text) = text.split_at(digits.unwrap_or(text.len()));
    let (number, text) = match number.parse::<f64>() {
        Ok(x) => (x, text),
        Err(_) if number.is_empty() => (1.0, text),
        Err(_) => return Err(format!("Unknown unit '{number}{text}'")),
    };
    let Some((name, scale, shift, dim)) = UNITS.iter().find(|u| text.ends_with(u.0)) else {
        return Err(format!("Unknown unit '{text}'"));
    };
    let prefix = &text[..text.len() - name.len()];
    let factor = match PREFIXES.iter().find(|p| p.0 == prefix) {
        Some((_, f)) => *f,
        None if prefix.is_empty() => number,
        None => return Err(format!("Unknown SI prefix '{prefix}' on unit '{text}'")),
    };
    Ok(Unit {
        scale: scale * factor,
        shift: shift * factor,
        dim: *dim,
    })
}

/// Reads products, quotients, powers and parentheses.
struct Parser<'a> {
    rest: &'a str,
    /// Open parentheses.
    depth: usize,
}
impl Parser<'_> {
    fn next(&mut self) -> Option<char> {
        self.rest = self.rest.trim_start_matches(' ');
        self.rest.chars().next()
    }

    fn product(&mut self) -> Result<Unit, String> {
        let mut out = self.power()?;
        loop {
            let e = match self.next() {
                Some('*') => 1,
                Some('/') => -1,
                _ => return Ok(out),
            };
            self.rest = &self.rest[1..];
            out = out.times(self.power()?, e);
        }
    }

    fn power(&mut self) -> Result<Unit, String> {
        let mut out = match self.next() {
            Some('(') if self.depth < 100 => {
                self.rest = &self.rest[1..];
                self.depth += 1;
                let out = self.product()?;
                self.depth -= 1;
                if self.next() != Some(')') {
                    return Err("Unit string contains unmatched parenthesis.".into());
                }
                self.rest = &self.rest[1..];
                out
            }
            _ => {
                let end = (self.rest)
                    .find(|c: char| !(c.is_ascii_alphanumeric() || ".-".contains(c)))
                    .unwrap_or(self.rest.len());
                let (name, rest) = self.rest.split_at(end);
                if name.is_empty() {
                    return Err(match rest.chars().next() {
                        Some(c) => format!("Expected unit but found '{c}'."),
                        None => "Expected unit but found end of string.".into(),
                    });
                }
                self.rest = rest;
                atom(name)?
            }
        };
        while self.next() == Some('^') {
            let rest = &self.rest[1..];
            let sign = usize::from(rest.starts_with('-'));
            let end =
                (rest[sign..].find(|c: char| !c.is_ascii_digit())).map_or(rest.len(), |n| n + sign);
            let e = rest[..end].parse::<i32>().ok().filter(|e| e.abs() <= 1000);
            let Some(e) = e else {
                return Err("Expected a number after '^'.".into());
            };
            self.rest = &rest[end..];
            out = ONE.times(out, e);
        }
        Ok(out)
    }
}

fn parse(text: &str) -> Result<Unit, String> {
    let mut p = Parser {
        rest: text,
        depth: 0,
    };
    let bad = |e: String| format!("unable to parse unit '{text}': {e}");
    let out = p.product().map_err(bad)?;
    match p.next() {
        None => Ok(out),
        Some(c) => Err(bad(format!("unexpected '{c}'"))),
    }
}

/// `MooseUnits::convert`
pub(crate) fn convert(x: f64, from: &str, to: &str) -> Result<f64, String> {
    let (a, b) = (parse(from)?, parse(to)?);
    if a.dim != b.dim {
        return Err(format!("{from} does not convert to {to}"));
    }
    Ok(((x + a.shift) * a.scale) / b.scale - b.shift)
}

/// Metres in a length such as `20*cm`, `10m` or `cm`.
pub fn length(text: &str) -> Result<f64, String> {
    let text = text.trim();
    let end = (0..=text.len())
        .rev()
        .find(|&i| text.is_char_boundary(i) && text[..i].trim().parse::<f64>().is_ok());
    let (x, unit) = match end {
        Some(i) => (text[..i].trim().parse().unwrap_or(1.0), &text[i..]),
        None => (1.0, text),
    };
    let unit = unit.trim_start().trim_start_matches('*').trim_start();
    if unit.is_empty() {
        return Err(format!("'{text}' has no unit"));
    }
    convert(x, unit, "m")
}

#[cfg(test)]
mod tests {
    use super::{convert, length};

    #[test]
    fn lengths() {
        assert_eq!(length("5*m"), Ok(5.0));
        assert_eq!(length("10m"), Ok(10.0));
        assert_eq!(length("1e-2 km"), Ok(10.0));
        assert_eq!(length("cm"), Ok(0.01));
        assert!(length("3").is_err() && length("2*s").is_err() && length("").is_err());
    }

    #[test]
    fn conversions() {
        assert_eq!(convert(1.0, "km", "m"), Ok(1000.0));
        assert_eq!(convert(0.0, "degC", "K"), Ok(273.15));
        assert!((convert(212.0, "degF", "degC").unwrap() - 100.0).abs() < 1e-10);
        assert!((convert(1.0, "W/cm/K", "W/m/K").unwrap() - 100.0).abs() < 1e-10);
        assert!(convert(1.0, "m", "s").is_err());
        assert!(convert(1.0, "bogus", "m").is_err());
        let q = convert(1.0, "J/mol", "eV/at").unwrap();
        assert!((q - 1.0364e-5).abs() < 1e-9);
        assert_eq!(convert(1.0, "psi", "Pa"), Ok(6894.757));
        assert_eq!(convert(8.0, "m^2*kg/(N*s)^2", "s^2/kg"), Ok(8.0));
        for wrong in ["", "m*", "(m", "m)", "m^", "^2", "m m", "qm", "m/&"] {
            assert!(convert(1.0, wrong, "m").is_err(), "{wrong}");
        }
    }
}

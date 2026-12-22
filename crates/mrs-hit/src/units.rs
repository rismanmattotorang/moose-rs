// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Unit conversion for `${units ...}` (subset of upstream `MooseUnits`).

/// Scale to SI, additive shift (temperatures), and exponents of m, kg, s, A, K, mol, cd.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Unit {
    scale: f64,
    shift: f64,
    dim: [i32; 7],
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

fn base(name: &str) -> Option<Unit> {
    const Q: f64 = 1.602_176_634e-19;
    let u = |scale, dim| {
        Some(Unit {
            scale,
            shift: 0.0,
            dim,
        })
    };
    match name {
        "m" => u(1.0, [1, 0, 0, 0, 0, 0, 0]),
        "g" => u(1e-3, [0, 1, 0, 0, 0, 0, 0]),
        "s" => u(1.0, [0, 0, 1, 0, 0, 0, 0]),
        "A" => u(1.0, [0, 0, 0, 1, 0, 0, 0]),
        "K" => u(1.0, [0, 0, 0, 0, 1, 0, 0]),
        "mol" => u(1.0, [0, 0, 0, 0, 0, 1, 0]),
        "cd" => u(1.0, [0, 0, 0, 0, 0, 0, 1]),
        "N" => u(1.0, [1, 1, -2, 0, 0, 0, 0]),
        "Pa" => u(1.0, [-1, 1, -2, 0, 0, 0, 0]),
        "J" => u(1.0, [2, 1, -2, 0, 0, 0, 0]),
        "W" => u(1.0, [2, 1, -3, 0, 0, 0, 0]),
        "C" => u(1.0, [0, 0, 1, 1, 0, 0, 0]),
        "V" => u(1.0, [2, 1, -3, -1, 0, 0, 0]),
        "F" => u(1.0, [-2, -1, 4, 2, 0, 0, 0]),
        "Ohm" => u(1.0, [2, 1, -3, -2, 0, 0, 0]),
        "S" => u(1.0, [-2, -1, 3, 2, 0, 0, 0]),
        "Wb" => u(1.0, [2, 1, -2, -1, 0, 0, 0]),
        "T" => u(1.0, [0, 1, -2, -1, 0, 0, 0]),
        "H" => u(1.0, [2, 1, -2, -2, 0, 0, 0]),
        "Hz" | "Bq" => u(1.0, [0, 0, -1, 0, 0, 0, 0]),
        "eV" => u(Q, [2, 1, -2, 0, 0, 0, 0]),
        "l" | "L" => u(1e-3, [3, 0, 0, 0, 0, 0, 0]),
        "bar" => u(1e5, [-1, 1, -2, 0, 0, 0, 0]),
        "Ang" => u(1e-10, [1, 0, 0, 0, 0, 0, 0]),
        "min" => u(60.0, [0, 0, 1, 0, 0, 0, 0]),
        "h" => u(3600.0, [0, 0, 1, 0, 0, 0, 0]),
        "day" => u(86400.0, [0, 0, 1, 0, 0, 0, 0]),
        "atm" => u(101_325.0, [-1, 1, -2, 0, 0, 0, 0]),
        "Torr" | "mmHg" => u(133.322_368_421_052_63, [-1, 1, -2, 0, 0, 0, 0]),
        "psi" => u(6_894.757_293_168_361, [-1, 1, -2, 0, 0, 0, 0]),
        "BTU" => u(1_055.055_852_62, [2, 1, -2, 0, 0, 0, 0]),
        "cal" => u(4.184, [2, 1, -2, 0, 0, 0, 0]),
        "in" => u(0.0254, [1, 0, 0, 0, 0, 0, 0]),
        "ft" => u(0.3048, [1, 0, 0, 0, 0, 0, 0]),
        "yd" => u(0.9144, [1, 0, 0, 0, 0, 0, 0]),
        "mile" => u(1609.344, [1, 0, 0, 0, 0, 0, 0]),
        "lb" => u(0.453_592_37, [0, 1, 0, 0, 0, 0, 0]),
        "lbf" => u(4.448_221_615_260_5, [1, 1, -2, 0, 0, 0, 0]),
        "gal" => u(3.785_411_784e-3, [3, 0, 0, 0, 0, 0, 0]),
        "degC" => Some(Unit {
            scale: 1.0,
            shift: 273.15,
            dim: [0, 0, 0, 0, 1, 0, 0],
        }),
        "degF" => Some(Unit {
            scale: 5.0 / 9.0,
            shift: 459.67 * 5.0 / 9.0,
            dim: [0, 0, 0, 0, 1, 0, 0],
        }),
        "R" => u(5.0 / 9.0, [0, 0, 0, 0, 1, 0, 0]),
        "1" | "rad" | "sr" => u(1.0, [0; 7]),
        _ => None,
    }
}

fn atom(name: &str) -> Option<Unit> {
    base(name).or_else(|| {
        PREFIXES.iter().find_map(|(p, f)| {
            let u = base(name.strip_prefix(p)?)?;
            (u.shift == 0.0).then_some(Unit {
                scale: u.scale * f,
                ..u
            })
        })
    })
}

fn parse(text: &str) -> Result<Unit, String> {
    let mut out = ONE;
    let mut sign = 1;
    let bad = || format!("unable to parse unit '{text}'");
    let mut rest = text;
    while !rest.is_empty() {
        let end = rest.find(['*', '/']).unwrap_or(rest.len());
        let (name, exp) = match rest[..end].split_once('^') {
            Some((n, e)) => (n, e.parse::<i32>().map_err(|_| bad())?),
            None => (&rest[..end], 1),
        };
        if exp.abs() > 20 {
            return Err(bad());
        }
        let u = atom(name).ok_or_else(bad)?;
        let e = sign * exp;
        if u.shift != 0.0 && text == name {
            return Ok(u);
        }
        out.scale *= u.scale.powi(e);
        for (o, d) in out.dim.iter_mut().zip(u.dim) {
            *o += d * e;
        }
        if end == rest.len() {
            break;
        }
        sign = if rest.as_bytes()[end] == b'/' { -1 } else { 1 };
        rest = &rest[end + 1..];
        if rest.is_empty() {
            return Err(bad());
        }
    }
    Ok(out)
}

pub(crate) fn convert(x: f64, from: &str, to: &str) -> Result<f64, String> {
    let (a, b) = (parse(from)?, parse(to)?);
    if a.dim != b.dim {
        return Err(format!("{from} does not convert to {to}"));
    }
    Ok((x * a.scale + a.shift - b.shift) / b.scale)
}

#[cfg(test)]
mod tests {
    use super::convert;

    #[test]
    fn conversions() {
        assert_eq!(convert(1.0, "km", "m"), Ok(1000.0));
        assert_eq!(convert(0.0, "degC", "K"), Ok(273.15));
        assert!((convert(212.0, "degF", "degC").unwrap() - 100.0).abs() < 1e-10);
        assert!((convert(1.0, "W/cm/K", "W/m/K").unwrap() - 100.0).abs() < 1e-10);
        assert!(convert(1.0, "m", "s").is_err());
        assert!(convert(1.0, "bogus", "m").is_err());
    }
}

// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Forward-mode automatic differentiation with a fixed derivative capacity.
//!
//! Physics is written once against [`Scalar`] and instantiated for `f64` (residual) and
//! [`Dual`] (residual and exact Jacobian). Derivatives are seeded on the *quadrature-point
//! state* (value and gradient of each coupled variable), not on the element degrees of
//! freedom, so the capacity is `4 * n_vars` for every element order; the chain rule through the
//! shape functions is applied by the assembler (`SPECS.md` §3.3).
#![forbid(unsafe_code)]
// derivative rules mix operators on purpose
#![allow(clippy::suspicious_arithmetic_impl)]

use std::ops::{Add, AddAssign, Div, Mul, Neg, Sub};

/// Arithmetic available to a physics kernel.
pub trait Scalar:
    Copy
    + Send
    + Sync
    + std::fmt::Debug
    + Default
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
    + AddAssign
    + Add<f64, Output = Self>
    + Sub<f64, Output = Self>
    + Mul<f64, Output = Self>
    + Div<f64, Output = Self>
    + 'static
{
    /// Number of derivative slots (0 for `f64`).
    const CAP: usize;
    fn cst(v: f64) -> Self;
    fn val(self) -> f64;
    /// Derivative with respect to slot `i` (0 when there is no such slot).
    fn d(self, i: usize) -> f64;
    /// A value with the derivative in slot `i` set to `s`.
    fn seed(v: f64, i: usize, s: f64) -> Self;
    /// `f(self)` given the value and first derivative of `f` at `self`.
    fn chain(self, f: f64, df: f64) -> Self;

    fn sqrt(self) -> Self {
        let r = self.val().sqrt();
        self.chain(r, 0.5 / r)
    }
    fn exp(self) -> Self {
        let r = self.val().exp();
        self.chain(r, r)
    }
    fn ln(self) -> Self {
        self.chain(self.val().ln(), 1.0 / self.val())
    }
    fn sin(self) -> Self {
        self.chain(self.val().sin(), self.val().cos())
    }
    fn cos(self) -> Self {
        self.chain(self.val().cos(), -self.val().sin())
    }
    fn tan(self) -> Self {
        let r = self.val().tan();
        self.chain(r, 1.0 + r * r)
    }
    fn asin(self) -> Self {
        let v = self.val();
        self.chain(v.asin(), 1.0 / (1.0 - v * v).sqrt())
    }
    fn acos(self) -> Self {
        let v = self.val();
        self.chain(v.acos(), -1.0 / (1.0 - v * v).sqrt())
    }
    fn atan(self) -> Self {
        let v = self.val();
        self.chain(v.atan(), 1.0 / (1.0 + v * v))
    }
    fn sinh(self) -> Self {
        self.chain(self.val().sinh(), self.val().cosh())
    }
    fn cosh(self) -> Self {
        self.chain(self.val().cosh(), self.val().sinh())
    }
    fn tanh(self) -> Self {
        let r = self.val().tanh();
        self.chain(r, 1.0 - r * r)
    }
    fn abs(self) -> Self {
        let v = self.val();
        self.chain(v.abs(), if v < 0.0 { -1.0 } else { 1.0 })
    }
    fn powi(self, n: i32) -> Self {
        let v = self.val();
        // d(v^0) = 0 even at v = 0
        let df = if n == 0 {
            0.0
        } else {
            f64::from(n) * v.powi(n - 1)
        };
        self.chain(v.powi(n), df)
    }
    fn pow(self, e: Self) -> Self {
        let (a, b) = (self.val(), e.val());
        if b.fract() == 0.0 && b.abs() < 1e9 && (0..Self::CAP).all(|i| e.d(i) == 0.0) {
            return self.powi(b as i32);
        }
        let r = a.powf(b);
        let da = b * a.powf(b - 1.0);
        // d/db a^b = a^b ln a; the limit for a = 0, b > 0 is 0
        let db = if a > 0.0 { r * a.ln() } else { 0.0 };
        self.chain(r, da) + e.chain(0.0, db)
    }
    fn atan2(self, x: Self) -> Self {
        let (a, b) = (self.val(), x.val());
        let n = a * a + b * b;
        self.chain(a.atan2(b), b / n) + x.chain(0.0, -a / n)
    }
    fn max(self, o: Self) -> Self {
        if self.val() >= o.val() { self } else { o }
    }
    fn min(self, o: Self) -> Self {
        if self.val() <= o.val() { self } else { o }
    }
}

impl Scalar for f64 {
    const CAP: usize = 0;
    #[inline(always)]
    fn cst(v: f64) -> Self {
        v
    }
    #[inline(always)]
    fn val(self) -> f64 {
        self
    }
    #[inline(always)]
    fn d(self, _: usize) -> f64 {
        0.0
    }
    #[inline(always)]
    fn seed(v: f64, _: usize, _: f64) -> Self {
        v
    }
    #[inline(always)]
    fn chain(self, f: f64, _: f64) -> Self {
        f
    }
}

/// A value with `N` partial derivatives.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Dual<const N: usize> {
    pub v: f64,
    pub d: [f64; N],
}

impl<const N: usize> Default for Dual<N> {
    fn default() -> Self {
        Self {
            v: 0.0,
            d: [0.0; N],
        }
    }
}

impl<const N: usize> Dual<N> {
    #[inline(always)]
    fn zip(self, o: Self, v: f64, f: impl Fn(f64, f64) -> f64) -> Self {
        Self {
            v,
            d: std::array::from_fn(|i| f(self.d[i], o.d[i])),
        }
    }
}

impl<const N: usize> Scalar for Dual<N> {
    const CAP: usize = N;
    #[inline(always)]
    fn cst(v: f64) -> Self {
        Self { v, d: [0.0; N] }
    }
    #[inline(always)]
    fn val(self) -> f64 {
        self.v
    }
    #[inline(always)]
    fn d(self, i: usize) -> f64 {
        self.d.get(i).copied().unwrap_or(0.0)
    }
    #[inline(always)]
    fn seed(v: f64, i: usize, s: f64) -> Self {
        let mut r = Self::cst(v);
        r.d[i] = s;
        r
    }
    #[inline(always)]
    fn chain(self, f: f64, df: f64) -> Self {
        // A zero derivative stays zero even where df is not finite (e.g. sqrt at a constant 0).
        Self {
            v: f,
            d: self.d.map(|x| if x == 0.0 { 0.0 } else { x * df }),
        }
    }
}

macro_rules! ops {
    ($($tr:ident $f:ident |$a:ident, $b:ident| $v:expr, |$x:ident, $y:ident| $d:expr;)*) => {$(
        impl<const N: usize> $tr for Dual<N> {
            type Output = Self;
            #[inline(always)]
            fn $f(self, o: Self) -> Self {
                let ($a, $b) = (self.v, o.v);
                self.zip(o, $v, |$x, $y| $d)
            }
        }
    )*};
}
ops! {
    Add add |a, b| a + b, |x, y| x + y;
    Sub sub |a, b| a - b, |x, y| x - y;
    Mul mul |a, b| a * b, |x, y| x * b + y * a;
    Div div |a, b| a / b, |x, y| (x - y * (a / b)) / b;
}

impl<const N: usize> Neg for Dual<N> {
    type Output = Self;
    #[inline(always)]
    fn neg(self) -> Self {
        Self {
            v: -self.v,
            d: self.d.map(|x| -x),
        }
    }
}
impl<const N: usize> AddAssign for Dual<N> {
    #[inline(always)]
    fn add_assign(&mut self, o: Self) {
        *self = *self + o;
    }
}
impl<const N: usize> Add<f64> for Dual<N> {
    type Output = Self;
    #[inline(always)]
    fn add(self, o: f64) -> Self {
        Self {
            v: self.v + o,
            d: self.d,
        }
    }
}
impl<const N: usize> Sub<f64> for Dual<N> {
    type Output = Self;
    #[inline(always)]
    fn sub(self, o: f64) -> Self {
        Self {
            v: self.v - o,
            d: self.d,
        }
    }
}
impl<const N: usize> Mul<f64> for Dual<N> {
    type Output = Self;
    #[inline(always)]
    fn mul(self, o: f64) -> Self {
        Self {
            v: self.v * o,
            d: self.d.map(|x| x * o),
        }
    }
}
impl<const N: usize> Div<f64> for Dual<N> {
    type Output = Self;
    #[inline(always)]
    fn div(self, o: f64) -> Self {
        Self {
            v: self.v / o,
            d: self.d.map(|x| x / o),
        }
    }
}

/// Derivative capacities instantiated by the assembler: 1, 2, 4 and 8 coupled variables.
pub const CAPACITIES: [usize; 4] = [4, 8, 16, 32];

#[cfg(test)]
mod tests {
    use super::*;

    fn check(name: &str, f: impl Fn(Dual<1>) -> Dual<1>, x: f64) {
        let h = 1e-6 * x.abs().max(1.0);
        let fd = (f(Dual::cst(x + h)).v - f(Dual::cst(x - h)).v) / (2.0 * h);
        let ad = f(Dual::seed(x, 0, 1.0)).d[0];
        assert!(
            (fd - ad).abs() <= 1e-7 * (1.0 + ad.abs()),
            "{name}({x}): ad {ad} fd {fd}"
        );
    }

    #[test]
    fn derivatives_match_central_differences() {
        for x in [0.3, 0.71, 0.9] {
            check("sqrt", |a| a.sqrt(), x);
            check("exp", |a| a.exp(), x);
            check("ln", |a| a.ln(), x);
            check("sin", |a| a.sin(), x);
            check("cos", |a| a.cos(), x);
            check("tan", |a| a.tan(), x);
            check("asin", |a| a.asin(), x);
            check("acos", |a| a.acos(), x);
            check("atan", |a| a.atan(), x);
            check("sinh", |a| a.sinh(), x);
            check("cosh", |a| a.cosh(), x);
            check("tanh", |a| a.tanh(), x);
            check("abs", |a| (a - 0.8).abs(), x);
            check("powi", |a| a.powi(3), x);
            check("pow", |a| a.pow(a * 2.0), x);
            check("div", |a| (a + 1.0) / (a * a + 2.0), x);
            check("atan2", |a| a.atan2(a * a + 0.5), x);
        }
    }

    #[test]
    fn constants_have_no_derivative_at_singular_points() {
        assert_eq!(Dual::<2>::cst(0.0).sqrt().d, [0.0; 2]);
        assert_eq!(Dual::<1>::seed(0.0, 0, 1.0).powi(0).d, [0.0]);
    }
}

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Symbolic derivatives of expressions, which `DerivativeParsedMaterial` needs to any order.
//!
//! The postfix program is turned into a tree, the tree is differentiated with the constant
//! parts folded, and the result is written as a program again.

use crate::{Expr, Func, MAX_OPS, Op};
use std::rc::Rc;

type T = Rc<Tree>;

#[derive(Debug, PartialEq)]
enum Tree {
    Const(f64),
    Var(usize),
    /// `Neg` or `Not`
    One(Op, T),
    /// Any operator of two operands
    Two(Op, T, T),
    Call(Func, T),
    Call2(Func, T, T),
    If(T, T, T),
}
use Tree::{Call, Call2, If, One, Two, Var};

fn cst(v: f64) -> T {
    Rc::new(Tree::Const(v))
}
fn value(t: &T) -> Option<f64> {
    match **t {
        Tree::Const(v) => Some(v),
        _ => None,
    }
}
fn is(t: &T, v: f64) -> bool {
    value(t) == Some(v)
}
fn neg(a: T) -> T {
    match &*a {
        Tree::Const(v) => cst(-v),
        One(Op::Neg, x) => x.clone(),
        _ => Rc::new(One(Op::Neg, a)),
    }
}
fn add(a: T, b: T) -> T {
    match (value(&a), value(&b)) {
        (Some(x), Some(y)) => cst(x + y),
        (Some(0.0), _) => b,
        (_, Some(0.0)) => a,
        _ => Rc::new(Two(Op::Add, a, b)),
    }
}
fn sub(a: T, b: T) -> T {
    match (value(&a), value(&b)) {
        (Some(x), Some(y)) => cst(x - y),
        (Some(0.0), _) => neg(b),
        (_, Some(0.0)) => a,
        _ if a == b => cst(0.0),
        _ => Rc::new(Two(Op::Sub, a, b)),
    }
}
fn mul(a: T, b: T) -> T {
    match (value(&a), value(&b)) {
        (Some(x), Some(y)) => cst(x * y),
        (Some(0.0), _) | (_, Some(0.0)) => cst(0.0),
        (Some(1.0), _) => b,
        (_, Some(1.0)) => a,
        // constants to the front, where they meet
        (None, Some(_)) => mul(b, a),
        (Some(x), None) => match &*b {
            Two(Op::Mul, y, z) if value(y).is_some() => {
                mul(cst(x * value(y).unwrap_or(1.0)), z.clone())
            }
            _ => Rc::new(Two(Op::Mul, a, b)),
        },
        _ => Rc::new(Two(Op::Mul, a, b)),
    }
}
fn div(a: T, b: T) -> T {
    match (value(&a), value(&b)) {
        (Some(x), Some(y)) => cst(x / y),
        (Some(0.0), _) => cst(0.0),
        (_, Some(1.0)) => a,
        _ => Rc::new(Two(Op::Div, a, b)),
    }
}
fn pow(a: T, b: T) -> T {
    match (value(&a), value(&b)) {
        (Some(x), Some(y)) => cst(x.powf(y)),
        (_, Some(0.0)) => cst(1.0),
        (_, Some(1.0)) => a,
        _ => Rc::new(Two(Op::Pow, a, b)),
    }
}
fn call(f: Func, a: T) -> T {
    Rc::new(Call(f, a))
}
fn sq(a: &T) -> T {
    mul(a.clone(), a.clone())
}
fn choose(c: T, a: T, b: T) -> T {
    if a == b { a } else { Rc::new(If(c, a, b)) }
}

/// The tree of `ops`, whose stack starts empty.
fn tree(ops: &[Op], from: usize, to: usize, locals: &mut Vec<T>) -> Option<T> {
    let mut st: Vec<T> = Vec::new();
    let mut pc = from;
    while pc < to {
        let op = *ops.get(pc)?;
        pc += 1;
        let t = match op {
            Op::Const(c) => cst(c),
            Op::Var(i) => Rc::new(Var(i)),
            Op::Load(k) => locals.get(k)?.clone(),
            Op::Store => {
                locals.push(st.pop()?);
                continue;
            }
            Op::Neg => neg(st.pop()?),
            Op::Not => Rc::new(One(op, st.pop()?)),
            // `cond; JumpIfZero(b); a...; Jump(end); b...`
            Op::JumpIfZero(other) => {
                let c = st.pop()?;
                let Some(Op::Jump(end)) = other.checked_sub(1).and_then(|k| ops.get(k)) else {
                    return None;
                };
                let a = tree(ops, pc, other - 1, locals)?;
                let b = tree(ops, other, *end, locals)?;
                pc = *end;
                Rc::new(If(c, a, b))
            }
            Op::Jump(_) => return None,
            Op::Call(f) => {
                let b = st.pop()?;
                match f {
                    Func::Atan2 | Func::Hypot | Func::Max | Func::Min | Func::PowF | Func::Plog => {
                        let a = st.pop()?;
                        if f == Func::PowF {
                            pow(a, b)
                        } else {
                            Rc::new(Call2(f, a, b))
                        }
                    }
                    _ => call(f, b),
                }
            }
            _ => {
                let b = st.pop()?;
                let a = st.pop()?;
                match op {
                    Op::Add => add(a, b),
                    Op::Sub => sub(a, b),
                    Op::Mul => mul(a, b),
                    Op::Div => div(a, b),
                    Op::Pow => pow(a, b),
                    _ => Rc::new(Two(op, a, b)),
                }
            }
        };
        st.push(t);
    }
    st.pop()
}

fn write(t: &T, ops: &mut Vec<Op>) -> Option<()> {
    if ops.len() > MAX_OPS {
        return None;
    }
    match &**t {
        Tree::Const(v) => ops.push(Op::Const(*v)),
        Var(i) => ops.push(Op::Var(*i)),
        One(op, a) => {
            write(a, ops)?;
            ops.push(*op);
        }
        Two(op, a, b) => {
            write(a, ops)?;
            write(b, ops)?;
            ops.push(*op);
        }
        Call(f, a) => {
            write(a, ops)?;
            ops.push(Op::Call(*f));
        }
        Call2(f, a, b) => {
            write(a, ops)?;
            write(b, ops)?;
            ops.push(Op::Call(*f));
        }
        If(c, a, b) => {
            write(c, ops)?;
            let jz = ops.len();
            ops.push(Op::JumpIfZero(0));
            write(a, ops)?;
            let j = ops.len();
            ops.push(Op::Jump(0));
            ops[jz] = Op::JumpIfZero(ops.len());
            write(b, ops)?;
            ops[j] = Op::Jump(ops.len());
        }
    }
    Some(())
}

/// Derivative of `t`; `var` gives that of a variable.
fn diff(t: &T, var: &dyn Fn(usize) -> T) -> T {
    let zero = || cst(0.0);
    let d = |x: &T| diff(x, var);
    match &**t {
        Tree::Const(_) => zero(),
        Var(i) => var(*i),
        One(Op::Neg, a) => neg(d(a)),
        One(..) => zero(),
        Two(Op::Add, a, b) => add(d(a), d(b)),
        Two(Op::Sub, a, b) => sub(d(a), d(b)),
        Two(Op::Mul, a, b) => add(mul(d(a), b.clone()), mul(a.clone(), d(b))),
        Two(Op::Div, a, b) => {
            let db = d(b);
            if is(&db, 0.0) {
                div(d(a), b.clone())
            } else {
                div(sub(mul(d(a), b.clone()), mul(a.clone(), db)), sq(b))
            }
        }
        Two(Op::Mod, a, b) => {
            let whole = call(Func::Trunc, div(a.clone(), b.clone()));
            sub(d(a), mul(d(b), whole))
        }
        Two(Op::Pow, a, b) => {
            let (da, db) = (d(a), d(b));
            let first = if is(&da, 0.0) {
                zero()
            } else {
                let less = pow(a.clone(), sub(b.clone(), cst(1.0)));
                mul(mul(b.clone(), less), da)
            };
            let second = if is(&db, 0.0) {
                zero()
            } else {
                mul(mul(t.clone(), call(Func::Log, a.clone())), db)
            };
            add(first, second)
        }
        // comparisons and logic
        Two(..) => zero(),
        Call(f, a) => {
            let da = d(a);
            if is(&da, 0.0) {
                return da;
            }
            mul(slope(*f, a, t), da)
        }
        Call2(f, a, b) => {
            let (da, db) = (d(a), d(b));
            let sum = |x: T, y: T| add(mul(x, da.clone()), mul(y, db.clone()));
            match f {
                Func::Atan2 => div(sum(b.clone(), neg(a.clone())), add(sq(a), sq(b))),
                Func::Hypot => div(sum(a.clone(), b.clone()), t.clone()),
                Func::Max => choose(Rc::new(Two(Op::Ge, a.clone(), b.clone())), da, db),
                Func::Min => choose(Rc::new(Two(Op::Le, a.clone(), b.clone())), da, db),
                // `plog`: logarithm above `b`, its Taylor expansion below
                _ => {
                    let x = div(sub(a.clone(), b.clone()), b.clone());
                    let below = div(add(sub(cst(1.0), x.clone()), sq(&x)), b.clone());
                    let above = div(cst(1.0), a.clone());
                    mul(
                        choose(Rc::new(Two(Op::Lt, a.clone(), b.clone())), below, above),
                        da,
                    )
                }
            }
        }
        If(c, a, b) => choose(c.clone(), d(a), d(b)),
    }
}

/// Derivative of a function of one argument; `t` is the call itself.
fn slope(f: Func, a: &T, t: &T) -> T {
    use std::f64::consts::{FRAC_2_SQRT_PI, LN_2, LN_10};
    let one = || cst(1.0);
    let of = |f| call(f, a.clone());
    let root = |x: T| call(Func::Sqrt, x);
    let gauss = |s: f64| mul(cst(s * FRAC_2_SQRT_PI), call(Func::Exp, neg(sq(a))));
    match f {
        Func::Abs => choose(Rc::new(Two(Op::Lt, a.clone(), cst(0.0))), cst(-1.0), one()),
        Func::Acos => div(cst(-1.0), root(sub(one(), sq(a)))),
        Func::Acosh => div(one(), root(sub(sq(a), one()))),
        Func::Asin => div(one(), root(sub(one(), sq(a)))),
        Func::Asinh => div(one(), root(add(sq(a), one()))),
        Func::Atan => div(one(), add(one(), sq(a))),
        Func::Atanh => div(one(), sub(one(), sq(a))),
        Func::Cbrt => div(one(), mul(cst(3.0), sq(t))),
        Func::Cos => neg(of(Func::Sin)),
        Func::Cosh => of(Func::Sinh),
        Func::Cot => neg(add(one(), sq(t))),
        Func::Csc => neg(mul(t.clone(), of(Func::Cot))),
        Func::Erf => gauss(1.0),
        Func::Erfc => gauss(-1.0),
        Func::Exp => t.clone(),
        Func::Exp2 => mul(cst(LN_2), t.clone()),
        Func::Log => div(one(), a.clone()),
        Func::Log10 => div(cst(1.0 / LN_10), a.clone()),
        Func::Log2 => div(cst(1.0 / LN_2), a.clone()),
        Func::Sec => mul(t.clone(), of(Func::Tan)),
        Func::Sin => of(Func::Cos),
        Func::Sinh => of(Func::Cosh),
        Func::Sqrt => div(cst(0.5), t.clone()),
        Func::Tan => add(one(), sq(t)),
        Func::Tanh => sub(one(), sq(t)),
        // steps
        _ => cst(0.0),
    }
}

impl Expr {
    /// Derivative with respect to slot `i`. `rule` names the slot that holds the derivative of
    /// another slot, for symbols that depend on `i` themselves. `None` if the result is too long.
    pub fn derivative(&self, i: usize, rule: &dyn Fn(usize) -> Option<usize>) -> Option<Self> {
        let t = tree(&self.ops, 0, self.ops.len(), &mut Vec::new())?;
        let var = |k: usize| {
            if k == i {
                cst(1.0)
            } else {
                rule(k).map_or_else(|| cst(0.0), |s| Rc::new(Var(s)))
            }
        };
        let mut ops = Vec::new();
        write(&diff(&t, &var), &mut ops)?;
        Some(Self {
            ops,
            vars: self.vars.clone(),
            epsilon: self.epsilon,
        })
    }

    /// The value, if the expression is a number.
    pub fn constant(&self) -> Option<f64> {
        match self.ops[..] {
            [Op::Const(v)] => Some(v),
            _ => None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use mrs_ad::{Dual, Scalar};

    #[test]
    fn agrees_with_dual_numbers() {
        for text in [
            "x^3*y + 2*x - 1/x",
            "sin(x)*cos(y) + tan(x*y)",
            "exp(x*y)/log(x+2) - x^y",
            "a := x*y; b := a^2 + x; sqrt(b) + a",
            "if(x<0.5, x^2*y, y*exp(-x))",
            "if(x>0.5, if(y>0.1, x^2, y), y)",
            "abs(x-1)*max(x,y) + min(x^2,y)",
            "plog(x,0.9) + plog(x*y,0.01)",
            "atan2(x,y) + hypot(x,y) + atan(x) + asin(x*y) + acos(x*y)",
            "erf(x) + erfc(x*y) + cbrt(x) + sec(x) + csc(x) + cot(y*x)",
            "sinh(x) + cosh(x) + tanh(x) + asinh(x) + atanh(x*y) + acosh(x+1)",
            "log2(x) + log10(x) + exp2(x) + (2*x)%y + floor(x) + 2^x",
        ] {
            let e = Expr::parse(text, &["x", "y"]).unwrap();
            for i in 0..2 {
                let d = e.derivative(i, &|_| None).unwrap();
                let dd = d.derivative(0, &|_| None).unwrap();
                for p in [[0.7, 0.3], [0.31, 0.9], [0.45, 0.05]] {
                    let q: [Dual<4>; 2] = std::array::from_fn(|k| Dual::seed(p[k], k, 1.0));
                    let near = |a: f64, b: f64| (a - b).abs() <= 1e-11 * (1.0 + a.abs() + b.abs());
                    assert!(near(e.eval(&q).d(i), d.eval(&p)), "{text} {i} {p:?}");
                    assert!(near(d.eval(&q).d(0), dd.eval(&p)), "{text} {i} 0 {p:?}");
                }
            }
        }
    }

    #[test]
    fn folds_and_applies_rules() {
        let e = Expr::parse("x^2 + 3*x", &["x"]).unwrap();
        let d3 = (0..3).fold(e, |e, _| e.derivative(0, &|_| None).unwrap());
        assert_eq!(d3.constant(), Some(0.0));
        // `p` depends on `x`, and `q` holds its derivative
        let e = Expr::parse("p*x", &["x", "p", "q"]).unwrap();
        let d = e.derivative(0, &|k| (k == 1).then_some(2)).unwrap();
        assert_eq!(d.eval(&[2.0, 5.0, 7.0]), 7.0 * 2.0 + 5.0);
    }
}

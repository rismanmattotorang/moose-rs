// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Interpreter for the expression language of `ParsedFunction` and related objects.
//!
//! The grammar follows the FParser dialect used by MOOSE. Expressions are compiled to a flat
//! postfix program and interpreted over any [`Scalar`]; no code is generated or executed
//! (requirement N-05). Evaluating with dual numbers gives exact derivatives.
#![forbid(unsafe_code)]

mod derivative;

use mrs_ad::Scalar;
use std::collections::HashMap;

/// Tolerance of comparisons, as in FParser.
const EPSILON: f64 = 1e-12;

/// Nesting limit of the recursive-descent parser (hostile-input guard).
const MAX_DEPTH: usize = 200;
/// Program-size limit (hostile-input guard).
const MAX_OPS: usize = 100_000;

#[derive(Clone, Copy, Debug, PartialEq)]
enum Op {
    Const(f64),
    Var(usize),
    /// Value of the `k`-th inline definition.
    Load(usize),
    /// Pops the value of the `k`-th inline definition.
    Store,
    Neg,
    Not,
    Add,
    Sub,
    Mul,
    Div,
    Mod,
    Pow,
    Lt,
    Le,
    Gt,
    Ge,
    Eq,
    Ne,
    And,
    Or,
    Call(Func),
    /// Pops the condition; continues at the target when it is false.
    JumpIfZero(usize),
    Jump(usize),
}

macro_rules! funcs {
    ($($name:literal $var:ident $arity:literal),* $(,)?) => {
        #[derive(Clone, Copy, Debug, PartialEq)]
        enum Func { $($var),* }
        fn func(name: &str) -> Option<(Func, usize)> {
            match name { $($name => Some((Func::$var, $arity)),)* _ => None }
        }
    };
}
funcs! {
    "abs" Abs 1, "acos" Acos 1, "acosh" Acosh 1, "asin" Asin 1, "asinh" Asinh 1, "atan" Atan 1,
    "atan2" Atan2 2, "atanh" Atanh 1, "cbrt" Cbrt 1, "ceil" Ceil 1, "cos" Cos 1, "cosh" Cosh 1,
    "cot" Cot 1, "csc" Csc 1, "erf" Erf 1, "erfc" Erfc 1, "exp" Exp 1, "exp2" Exp2 1,
    "floor" Floor 1, "hypot" Hypot 2, "int" Int 1, "log" Log 1, "log10" Log10 1, "log2" Log2 1,
    "max" Max 2, "min" Min 2, "plog" Plog 2, "pow" PowF 2, "sec" Sec 1, "sin" Sin 1,
    "sinh" Sinh 1, "sqrt" Sqrt 1, "tan" Tan 1, "tanh" Tanh 1, "trunc" Trunc 1,
}

/// A compiled expression.
#[derive(Clone, Debug)]
pub struct Expr {
    ops: Vec<Op>,
    vars: Vec<String>,
    /// Numbers that differ by no more are equal in comparisons.
    epsilon: f64,
}

/// Parse failure with a byte offset into the expression.
#[derive(Clone, Debug, PartialEq)]
pub struct ExprError {
    pub message: String,
    pub offset: usize,
}

impl std::fmt::Display for ExprError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{} (at character {})", self.message, self.offset)
    }
}
impl std::error::Error for ExprError {}

impl Expr {
    /// Compiles `text`. Names in `vars` get the slots `0..vars.len()`; an unknown name is an error.
    pub fn parse(text: &str, vars: &[&str]) -> Result<Self, ExprError> {
        let e = Self::parse_deduce(text, vars)?;
        if let Some(name) = e.vars.get(vars.len()) {
            return Err(ExprError {
                message: format!("Unknown identifier '{name}'"),
                offset: text.find(name.as_str()).unwrap_or(0),
            });
        }
        Ok(e)
    }

    /// Compiles `text`, appending names that are not in `vars` to the variable list.
    pub fn parse_deduce(text: &str, vars: &[&str]) -> Result<Self, ExprError> {
        let mut p = Parser {
            s: text.as_bytes(),
            pos: 0,
            depth: 0,
            ops: Vec::new(),
            vars: vars.iter().map(|v| v.to_string()).collect(),
            slots: vars
                .iter()
                .enumerate()
                .map(|(i, v)| (v.to_string(), i))
                .collect(),
            locals: HashMap::new(),
            stored: 0,
        };
        p.ws();
        while p.definition()? {}
        p.or()?;
        if p.pos < p.s.len() {
            return p.err("Syntax error: unexpected character");
        }
        Ok(Self {
            ops: p.ops,
            vars: p.vars,
            epsilon: EPSILON,
        })
    }

    /// Makes comparisons exact.
    pub fn exact(self) -> Self {
        Self {
            epsilon: 0.0,
            ..self
        }
    }

    /// Variable names by slot.
    pub fn vars(&self) -> &[String] {
        &self.vars
    }

    /// True if the program reads slot `i`.
    pub fn uses(&self, i: usize) -> bool {
        self.ops.contains(&Op::Var(i))
    }

    /// Evaluates with `x[i]` in slot `i`.
    pub fn eval<T: Scalar>(&self, x: &[T]) -> T {
        let mut st: Vec<T> = Vec::with_capacity(16);
        let mut locals: Vec<T> = Vec::new();
        let mut pc = 0;
        // The compiler emits balanced programs, so the fallback is unreachable.
        macro_rules! pop {
            () => {
                st.pop().unwrap_or_default()
            };
        }
        while let Some(op) = self.ops.get(pc) {
            pc += 1;
            let r = match *op {
                Op::Const(c) => T::cst(c),
                Op::Var(i) => x[i],
                Op::Load(k) => locals[k],
                Op::Store => {
                    locals.push(pop!());
                    continue;
                }
                Op::Neg => -pop!(),
                Op::Not => T::cst(f64::from(pop!().val().abs() < 0.5)),
                Op::JumpIfZero(t) => {
                    if pop!().val().abs() < 0.5 {
                        pc = t;
                    }
                    continue;
                }
                Op::Jump(t) => {
                    pc = t;
                    continue;
                }
                Op::Call(f) => {
                    let b = pop!();
                    match f {
                        Func::Atan2 => pop!().atan2(b),
                        Func::Hypot => {
                            let a = pop!();
                            (a * a + b * b).sqrt()
                        }
                        Func::Max => pop!().max(b),
                        Func::Min => pop!().min(b),
                        Func::PowF => pop!().pow(b),
                        Func::Plog => plog(pop!(), b.val()),
                        _ => call1(f, b),
                    }
                }
                bin => {
                    let b = pop!();
                    let a = pop!();
                    let (u, v) = (a.val(), b.val());
                    let t = |c: bool| T::cst(f64::from(c));
                    match bin {
                        Op::Add => a + b,
                        Op::Sub => a - b,
                        Op::Mul => a * b,
                        Op::Div => a / b,
                        Op::Mod => a - b * (u / v).trunc(),
                        Op::Pow => a.pow(b),
                        Op::Lt => t(u < v - self.epsilon),
                        Op::Le => t(u <= v + self.epsilon),
                        Op::Gt => t(u - self.epsilon > v),
                        Op::Ge => t(u + self.epsilon >= v),
                        Op::Eq => t((u - v).abs() <= self.epsilon),
                        Op::Ne => t((u - v).abs() > self.epsilon),
                        Op::And => t(u.abs() >= 0.5 && v.abs() >= 0.5),
                        _ => t(u.abs() >= 0.5 || v.abs() >= 0.5),
                    }
                }
            };
            st.push(r);
        }
        pop!()
    }
}

/// FParser's `plog(x, eps)`: `ln x`, continued by its cubic Taylor expansion below `eps`.
fn plog<T: Scalar>(x: T, eps: f64) -> T {
    if x.val() >= eps {
        return x.ln();
    }
    let d = (x - eps) / eps;
    d - d * d * 0.5 + d * d * d / 3.0 + eps.ln()
}

fn call1<T: Scalar>(f: Func, a: T) -> T {
    let v = a.val();
    let one = T::cst(1.0);
    match f {
        Func::Abs => a.abs(),
        Func::Acos => a.acos(),
        Func::Acosh => a.chain(v.acosh(), 1.0 / (v * v - 1.0).sqrt()),
        Func::Asin => a.asin(),
        Func::Asinh => a.chain(v.asinh(), 1.0 / (v * v + 1.0).sqrt()),
        Func::Atan => a.atan(),
        Func::Atanh => a.chain(v.atanh(), 1.0 / (1.0 - v * v)),
        Func::Cbrt => a.chain(v.cbrt(), 1.0 / (3.0 * v.cbrt() * v.cbrt())),
        Func::Ceil => T::cst(v.ceil()),
        Func::Cos => a.cos(),
        Func::Cosh => a.cosh(),
        Func::Cot => one / a.tan(),
        Func::Csc => one / a.sin(),
        Func::Erf => a.chain(erf(v), std::f64::consts::FRAC_2_SQRT_PI * (-v * v).exp()),
        Func::Erfc => a.chain(
            1.0 - erf(v),
            -std::f64::consts::FRAC_2_SQRT_PI * (-v * v).exp(),
        ),
        Func::Exp => a.exp(),
        Func::Exp2 => (a * std::f64::consts::LN_2).exp(),
        Func::Floor => T::cst(v.floor()),
        Func::Int => T::cst((v + 0.5).floor()),
        Func::Log => a.ln(),
        Func::Log10 => a.ln() / std::f64::consts::LN_10,
        Func::Log2 => a.ln() / std::f64::consts::LN_2,
        Func::Sec => one / a.cos(),
        Func::Sin => a.sin(),
        Func::Sinh => a.sinh(),
        Func::Sqrt => a.sqrt(),
        Func::Tan => a.tan(),
        Func::Tanh => a.tanh(),
        // binary functions are handled by the caller
        _ => T::cst(v.trunc()),
    }
}

/// Error function: Taylor series for small arguments, continued fraction for large ones.
fn erf(x: f64) -> f64 {
    let a = x.abs();
    if a > 6.0 {
        return x.signum();
    }
    if a < 2.5 {
        let (mut term, mut sum, mut n) = (a, a, 0.0);
        while term.abs() > 1e-17 * sum.abs() {
            n += 1.0;
            term *= -a * a / n;
            sum += term / (2.0 * n + 1.0);
        }
        return x.signum() * sum * std::f64::consts::FRAC_2_SQRT_PI;
    }
    // Lentz-free backward evaluation; 60 levels give full precision for a >= 2.5
    let mut t = a;
    for k in (1..=60).rev() {
        t = a + 0.5 * f64::from(k) / t;
    }
    x.signum() * (1.0 - (-a * a).exp() / (t * std::f64::consts::PI.sqrt()))
}

struct Parser<'a> {
    s: &'a [u8],
    pos: usize,
    depth: usize,
    ops: Vec<Op>,
    vars: Vec<String>,
    slots: HashMap<String, usize>,
    locals: HashMap<String, usize>,
    /// Definitions so far, which is the number of slots in use.
    stored: usize,
}

type P<T> = Result<T, ExprError>;

impl Parser<'_> {
    fn err<T>(&self, m: &str) -> P<T> {
        Err(ExprError {
            message: m.to_string(),
            offset: self.pos,
        })
    }
    fn ws(&mut self) {
        while self.s.get(self.pos).is_some_and(u8::is_ascii_whitespace) {
            self.pos += 1;
        }
    }
    fn eat(&mut self, t: &str) -> bool {
        if self.s[self.pos..].starts_with(t.as_bytes()) {
            self.pos += t.len();
            self.ws();
            return true;
        }
        false
    }
    fn emit(&mut self, op: Op) -> P<()> {
        if self.ops.len() >= MAX_OPS {
            return self.err("expression too long");
        }
        self.ops.push(op);
        Ok(())
    }
    fn ident(&mut self) -> Option<String> {
        let start = self.pos;
        if !self
            .s
            .get(start)
            .is_some_and(|c| c.is_ascii_alphabetic() || *c == b'_')
        {
            return None;
        }
        while self
            .s
            .get(self.pos)
            .is_some_and(|c| c.is_ascii_alphanumeric() || *c == b'_')
        {
            self.pos += 1;
        }
        let name = String::from_utf8_lossy(&self.s[start..self.pos]).into_owned();
        self.ws();
        Some(name)
    }
    /// `name := expression;` — an inline definition, evaluated once before the main expression.
    fn definition(&mut self) -> P<bool> {
        let start = self.pos;
        let Some(name) = self.ident() else {
            return Ok(false);
        };
        if !self.eat(":=") {
            self.pos = start;
            return Ok(false);
        }
        self.or()?;
        if !self.eat(";") {
            return self.err("Syntax error: ';' expected after inline definition");
        }
        self.emit(Op::Store)?;
        // a later definition of the same name gets a slot of its own
        self.locals.insert(name, self.stored);
        self.stored += 1;
        Ok(true)
    }
    fn or(&mut self) -> P<()> {
        self.depth += 1;
        if self.depth > MAX_DEPTH {
            return self.err("expression nested too deeply");
        }
        self.and()?;
        while self.eat("|") {
            self.and()?;
            self.emit(Op::Or)?;
        }
        self.depth -= 1;
        Ok(())
    }
    fn and(&mut self) -> P<()> {
        self.cmp()?;
        while self.eat("&") {
            self.cmp()?;
            self.emit(Op::And)?;
        }
        Ok(())
    }
    fn cmp(&mut self) -> P<()> {
        self.sum()?;
        loop {
            let op = if self.eat("<=") {
                Op::Le
            } else if self.eat(">=") {
                Op::Ge
            } else if self.eat("!=") {
                Op::Ne
            } else if self.eat("<") {
                Op::Lt
            } else if self.eat(">") {
                Op::Gt
            } else if self.eat("=") {
                Op::Eq
            } else {
                return Ok(());
            };
            self.sum()?;
            self.emit(op)?;
        }
    }
    fn sum(&mut self) -> P<()> {
        self.term()?;
        loop {
            let op = if self.eat("+") {
                Op::Add
            } else if self.eat("-") {
                Op::Sub
            } else {
                return Ok(());
            };
            self.term()?;
            self.emit(op)?;
        }
    }
    fn term(&mut self) -> P<()> {
        self.unary()?;
        loop {
            let op = if self.eat("*") {
                Op::Mul
            } else if self.eat("/") {
                Op::Div
            } else if self.eat("%") {
                Op::Mod
            } else {
                return Ok(());
            };
            self.unary()?;
            self.emit(op)?;
        }
    }
    fn unary(&mut self) -> P<()> {
        self.depth += 1;
        if self.depth > MAX_DEPTH {
            return self.err("expression nested too deeply");
        }
        if self.eat("-") {
            self.unary()?;
            self.emit(Op::Neg)?;
        } else if self.eat("!") {
            self.unary()?;
            self.emit(Op::Not)?;
        } else if self.eat("+") {
            self.unary()?;
        } else {
            self.power()?;
        }
        self.depth -= 1;
        Ok(())
    }
    /// `^` binds tighter than unary minus on its left and is right-associative.
    fn power(&mut self) -> P<()> {
        self.atom()?;
        if self.eat("^") {
            self.unary()?;
            self.emit(Op::Pow)?;
        }
        Ok(())
    }
    fn atom(&mut self) -> P<()> {
        if self.eat("(") {
            self.or()?;
            return if self.eat(")") {
                Ok(())
            } else {
                self.err("Missing ')'")
            };
        }
        if let Some(name) = self.ident() {
            if name == "if" && self.eat("(") {
                return self.if_call();
            }
            if let (Some((f, n)), true) = (func(&name), self.s.get(self.pos) == Some(&b'(')) {
                self.eat("(");
                for i in 0..n {
                    if i > 0 && !self.eat(",") {
                        return self.err("Illegal number of parameters to function");
                    }
                    self.or()?;
                }
                if !self.eat(")") {
                    return self.err("Illegal number of parameters to function");
                }
                return self.emit(Op::Call(f));
            }
            if let Some(&k) = self.locals.get(&name) {
                return self.emit(Op::Load(k));
            }
            if let Some(&i) = self.slots.get(&name) {
                return self.emit(Op::Var(i));
            }
            match name.as_str() {
                "pi" => return self.emit(Op::Const(std::f64::consts::PI)),
                "e" => return self.emit(Op::Const(std::f64::consts::E)),
                _ => {}
            }
            let i = self.vars.len();
            self.vars.push(name.clone());
            self.slots.insert(name, i);
            return self.emit(Op::Var(i));
        }
        self.number()
    }
    fn if_call(&mut self) -> P<()> {
        self.or()?;
        if !self.eat(",") {
            return self.err("Illegal number of parameters to function");
        }
        let jz = self.ops.len();
        self.emit(Op::JumpIfZero(0))?;
        self.or()?;
        if !self.eat(",") {
            return self.err("Illegal number of parameters to function");
        }
        let j = self.ops.len();
        self.emit(Op::Jump(0))?;
        self.ops[jz] = Op::JumpIfZero(self.ops.len());
        self.or()?;
        self.ops[j] = Op::Jump(self.ops.len());
        if self.eat(")") {
            Ok(())
        } else {
            self.err("Missing ')'")
        }
    }
    fn number(&mut self) -> P<()> {
        let start = self.pos;
        let digits = |p: &mut Self| {
            let s = p.pos;
            while p.s.get(p.pos).is_some_and(u8::is_ascii_digit) {
                p.pos += 1;
            }
            p.pos - s
        };
        let mut n = digits(self);
        if self.s.get(self.pos) == Some(&b'.') {
            self.pos += 1;
            n += digits(self);
        }
        if n == 0 {
            self.pos = start;
            return if start >= self.s.len() {
                self.err("Syntax error: unexpected end of expression")
            } else {
                self.err("Syntax error")
            };
        }
        if matches!(self.s.get(self.pos), Some(b'e' | b'E')) {
            let save = self.pos;
            self.pos += 1;
            if matches!(self.s.get(self.pos), Some(b'+' | b'-')) {
                self.pos += 1;
            }
            if digits(self) == 0 {
                self.pos = save;
            }
        }
        let v = std::str::from_utf8(&self.s[start..self.pos])
            .ok()
            .and_then(|t| t.parse().ok());
        self.ws();
        match v {
            Some(v) => self.emit(Op::Const(v)),
            None => self.err("Syntax error in number"),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use mrs_ad::Dual;

    fn ev(s: &str, x: f64) -> f64 {
        Expr::parse(s, &["x"]).unwrap().eval(&[x])
    }

    #[test]
    fn precedence_and_functions() {
        assert_eq!(ev("-x^2", 3.0), -9.0);
        assert_eq!(ev("2^3^2", 0.0), 512.0);
        assert_eq!(ev("2^-1", 0.0), 0.5);
        assert_eq!(ev("1-2-3", 0.0), -4.0);
        assert_eq!(ev("if(x>1 & x<3, 10, 20)", 2.0), 10.0);
        assert_eq!(ev("if(x>1, if(x>5,1,2), 3)", 2.0), 2.0);
        assert_eq!(ev("1e-3*x + .5", 1000.0), 1.5);
        assert_eq!(ev("r := x*x; s := r+1; r*s", 2.0), 20.0);
        assert!((ev("erf(x)", 0.5) - 0.520_499_877_813_046_5).abs() < 1e-15);
        assert!((ev("erf(x)", 3.0) - 0.999_977_909_503_001_4).abs() < 1e-15);
        assert!((ev("sin(pi/2) + log(e)", 0.0) - 2.0).abs() < 1e-15);
    }

    #[test]
    fn division_guarded_by_if_is_not_evaluated() {
        assert_eq!(ev("if(x=0, 7, 1/x)", 0.0), 7.0);
    }

    #[test]
    fn errors_are_reported_not_panics() {
        for bad in [
            "", "1+", "(1", "foo(x)", "sin(x", "y", "1 2", "if(x,1)", "a := 1", "@",
        ] {
            assert!(Expr::parse(bad, &["x"]).is_err(), "{bad}");
        }
        assert!(Expr::parse(&"(".repeat(100_000), &[]).is_err());
        assert!(Expr::parse(&"-".repeat(100_000), &[]).is_err());
    }

    #[test]
    fn derivative_of_expression() {
        let e = Expr::parse("exp(-x)*sin(2*x)", &["x"]).unwrap();
        let d = e.eval(&[Dual::<1>::seed(0.7, 0, 1.0)]).d[0];
        let exact = (-0.7f64).exp() * (2.0 * 1.4f64.cos() - 1.4f64.sin());
        assert!((d - exact).abs() < 1e-15);
    }
}

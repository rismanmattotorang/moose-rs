// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! When an iteration ends. Ported from `framework/src/convergence`.

use crate::{Exec, Problem};
use mrs_core::{Error, Result};
use mrs_io::csv::number;
use mrs_linalg::norm;
use mrs_objects::{FunctionRef, PpRef, Tagged};

/// What a criterion says about the present state.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Verdict {
    Iterating,
    Converged,
    Diverged,
}

/// State of the nonlinear iteration.
#[derive(Clone, Copy, Debug)]
pub struct Iterate {
    pub iteration: usize,
    /// Norms of the solution, of its last change and of the residual.
    pub x: f64,
    pub step: f64,
    pub residual: f64,
    /// Residual evaluations so far.
    pub evaluations: usize,
}

/// Parameters of `DefaultNonlinearConvergence`, named without their prefix `nl_`.
#[derive(Clone, Debug, PartialEq)]
pub struct Tolerances {
    pub rel_tol: f64,
    pub abs_tol: f64,
    pub max_its: usize,
    pub forced_its: usize,
    pub max_funcs: usize,
    /// Converged when the update is shorter than this fraction of the solution.
    pub rel_step_tol: f64,
    /// Diverged when the residual exceeds this multiple of the first one, or this value.
    pub div_tol: f64,
    pub abs_div_tol: f64,
    /// Diverged when the residual went up and down more often than this without a pause.
    pub max_pingpong: usize,
}
impl Default for Tolerances {
    fn default() -> Self {
        Self {
            rel_tol: 1e-8,
            abs_tol: 1e-50,
            max_its: 50,
            forced_its: 0,
            max_funcs: 10000,
            rel_step_tol: 0.0,
            div_tol: 1e10,
            abs_div_tol: 1e50,
            max_pingpong: 100,
        }
    }
}

/// What the default criterion remembers of a solve.
#[derive(Clone, Copy, Debug, Default)]
pub struct Track {
    pub(crate) reference: f64,
    last: f64,
    pingpong: usize,
}

impl Tolerances {
    /// `DefaultNonlinearConvergence::checkConvergence`, with its explanation. `before` is the
    /// norm of the residual before the solution was modified, if the user asked to compare
    /// with it. `other` is an explanation why the residual is small enough, if this is not
    /// decided by its norm: empty if it is not.
    fn judge(
        &self,
        i: &Iterate,
        before: Option<f64>,
        t: &mut Track,
        other: Option<String>,
    ) -> (Verdict, String) {
        use Verdict::{Converged, Diverged, Iterating};
        let r = i.residual;
        if i.iteration == 0 {
            *t = Track {
                reference: before.unwrap_or(r),
                last: r,
                pingpong: 0,
            };
        }
        let last = std::mem::replace(&mut t.last, r);
        t.pingpong = match t.pingpong % 2 == 1 {
            true if !(r > last) => t.pingpong + 1,
            false if r > last => t.pingpong + 1,
            _ => 0,
        };
        let g = |v: f64| number(v, 6);
        let first = t.reference;
        if i.iteration < self.forced_its {
            let text = format!(
                "Number of forced iterations not yet reached: {} < {}",
                i.iteration, self.forced_its
            );
            (Iterating, text)
        } else if r.is_nan() {
            let text = "Failed to converge, residual norm is NaN";
            (Diverged, text.into())
        } else if let Some(text) = other.as_ref().filter(|t| !t.is_empty()) {
            (Converged, text.clone())
        } else if other.is_none() && r < self.abs_tol {
            let text = format!(
                "Converged due to absolute residual {} < absolute tolerance ({})",
                g(r),
                g(self.abs_tol)
            );
            (Converged, text)
        } else if other.is_none() && i.iteration > 0 && r <= first * self.rel_tol {
            let text = format!(
                "Converged due to relative/normalized residual norm {} < relative tolerance ({})",
                g(r / first),
                g(self.rel_tol)
            );
            (Converged, text)
        } else if i.evaluations >= self.max_funcs {
            let text = format!(
                "Exceeded maximum number of residual evaluations: {} > {}",
                i.evaluations, self.max_funcs
            );
            (Diverged, text)
        } else if i.step < self.rel_step_tol * i.x {
            let text = format!(
                "Converged due to small update length: {} < {} * {}",
                g(i.step),
                g(self.rel_step_tol),
                g(i.x)
            );
            (Converged, text)
        } else if self.div_tol > 0.0 && r > first * self.div_tol {
            let text = format!(
                "Diverged due to residual {} > divergence tolerance {} * initial residual {}",
                g(r),
                g(self.div_tol),
                g(first)
            );
            (Diverged, text)
        } else if self.abs_div_tol > 0.0 && r > self.abs_div_tol {
            let text = format!(
                "Diverged due to residual {} > absolute divergence tolerance {}",
                g(r),
                g(self.abs_div_tol)
            );
            (Diverged, text)
        } else if t.pingpong > self.max_pingpong {
            let text = "Diverged due to maximum nonlinear residual pingpong achieved";
            (Diverged, text.into())
        } else {
            (Iterating, String::new())
        }
    }
}

/// Unknowns whose residuals are measured together.
#[derive(Clone, Debug)]
pub struct Group {
    pub name: String,
    pub vars: Vec<usize>,
    pub abs_tol: Option<f64>,
}

/// Parameters of `ReferenceResidualConvergence`: the residual of each group of variables is
/// compared with a reference.
#[derive(Clone, Debug)]
pub struct Reference {
    pub tol: Tolerances,
    pub track: Track,
    /// Takes the place of the residual.
    pub residual: Option<Tagged>,
    /// Without it the tolerances alone decide.
    pub reference: Option<Tagged>,
    /// Name of the norm, for the terminal.
    pub norm: String,
    /// Compare entry by entry before taking the norm.
    pub local: bool,
    pub largest: bool,
    /// Tolerances grow by this factor after some iterations.
    pub multiplier: f64,
    pub after: usize,
    /// A variable without a reference converges only when its residual is zero.
    pub strict: bool,
    pub unscaled: bool,
    pub groups: Vec<Group>,
}

/// Two digits after the point and an exponent of two digits, as C++ writes them.
fn short(v: f64) -> String {
    let text = format!("{v:.2e}");
    match text.split_once('e') {
        Some((m, e)) => {
            let e: i32 = e.parse().unwrap_or(0);
            format!("{m}e{}{:02}", if e < 0 { '-' } else { '+' }, e.abs())
        }
        None => text,
    }
}

impl Reference {
    /// Prints the residuals of the groups and tells why they are small enough, if they are.
    fn check(&self, p: &Problem, name: &str, iteration: usize) -> Result<Option<String>> {
        let Some(reference) = self.reference else {
            return Ok(None);
        };
        let of = p.tagged(reference)?;
        let own = match self.residual {
            Some(t) => p.tagged(t)?,
            None => p.residual.clone(),
        };
        let ratio: Vec<f64> = (own.iter().zip(&of))
            .map(|(r, f)| r / (f + f64::MIN_POSITIVE))
            .collect();
        let dofs = p.asm.dofs();
        let mut sizes = Vec::new();
        for g in &self.groups {
            let (mut res, mut refs) = (0.0, 0.0);
            for &v in &g.vars {
                let at = dofs.var_dofs(p.asm.mesh(), v);
                let square = |x: &[f64]| {
                    let all = at.iter().map(|&d| x[d as usize].powi(2));
                    match self.largest {
                        true => all.fold(0.0, f64::max),
                        false => all.sum(),
                    }
                };
                let by = match self.unscaled {
                    true => p.factor(v).powi(2),
                    false => 1.0,
                };
                res += square(&own) / by;
                refs += match self.local {
                    true => square(&ratio),
                    false => square(&of) / by,
                };
            }
            sizes.push((g, res.sqrt(), refs.sqrt()));
        }
        let width = sizes.iter().map(|s| s.0.name.len()).max().unwrap_or(0) + 8;
        let mut text = format!("{name}: {} Reference Residual check", self.norm);
        for (g, res, refs) in &sizes {
            let title = format!("{}-> res: ", g.name);
            text.push_str(&format!("\n   {title:>width$}{:>8}", short(*res)));
            text.push_str(&match self.local {
                true => format!("  local res/ref: {:>8}", short(*refs)),
                false => {
                    let by = if *refs == 0.0 { 1.0 } else { *refs };
                    format!(
                        "  ref: {:>8}  res/ref: {:>8}",
                        short(*refs),
                        short(res / by)
                    )
                }
            });
        }
        p.say(text);
        let small = |by: f64| {
            let rel = self.tol.rel_tol * by;
            sizes.iter().all(|&(g, res, refs)| {
                let compared = match self.local {
                    true => refs < rel,
                    false => res < refs * rel,
                };
                let nothing = !self.local && refs == 0.0;
                let enough = if self.strict { res == 0.0 } else { res <= rel };
                let abs = g.abs_tol.unwrap_or(self.tol.abs_tol) * by;
                compared || res < abs || nothing && enough
            })
        };
        Ok(Some(if iteration < self.tol.forced_its {
            String::new()
        } else if small(1.0) {
            "Converged normally".into()
        } else if iteration >= self.after && small(self.multiplier) {
            p.say("  Converged due to ACCEPTABLE tolerances");
            "  Converged due a larger acceptable tolerance due to `acceptible_multiplier` after `acceptible_iterations`.".into()
        } else {
            String::new()
        }))
    }
}

/// Parameters of `DefaultSteadyStateConvergence`.
#[derive(Clone, Debug)]
pub struct SteadyState {
    pub tolerance: f64,
    /// Compare the auxiliary variables instead of the solution.
    pub aux: bool,
    pub per_time: bool,
}

/// Limits of `IterationCountConvergence`.
#[derive(Clone, Copy, Debug)]
pub struct Limits {
    pub min: usize,
    pub max: usize,
    /// Reaching the maximum is success.
    pub converge: bool,
}

/// An input of a `ParsedConvergence`.
pub enum Symbol {
    Postprocessor(PpRef),
    Function(FunctionRef),
    /// Position of another criterion.
    Criterion(usize),
    Constant(f64),
}

type Formula = Box<dyn Fn(&[f64]) -> f64>;

pub enum Test {
    Nonlinear(Tolerances, Track),
    Reference(Box<Reference>),
    Steady(SteadyState),
    /// Only the limits count.
    Count,
    /// -1, 0 or 1 for every iteration.
    Supplied(Vec<i64>),
    /// One postprocessor within its tolerance.
    Postprocessor(PpRef, f64),
    /// The same, ignoring the first check.
    SteadyPostprocessor(PpRef, f64),
    /// Several postprocessors with descriptions of equal length.
    Postprocessors(Vec<(String, PpRef, f64)>),
    Parsed {
        converged: Formula,
        diverged: Option<Formula>,
        symbols: Vec<Symbol>,
    },
}

/// An object of `[Convergence]`.
pub struct Criterion {
    pub name: String,
    pub verbose: bool,
    pub test: Test,
    pub limits: Option<Limits>,
}

fn relative_change(new: &[f64], old: &[f64]) -> f64 {
    let d: f64 = new.iter().zip(old).map(|(a, b)| (a - b).powi(2)).sum();
    d.sqrt() / norm(new)
}

impl SteadyState {
    fn judge(&self, p: &Problem) -> Verdict {
        let f = &p.fields;
        let change = if self.aux {
            let m = p.asm.aux();
            (0..m.vars.len())
                .map(|v| {
                    let of = |x: &[f64]| -> Vec<f64> {
                        let dofs = m.var_dofs(p.asm.mesh(), v);
                        dofs.iter().map(|&i| x[i as usize]).collect()
                    };
                    relative_change(&of(&f.aux), &of(&f.aux_old))
                })
                .fold(0.0, f64::max)
        } else {
            relative_change(&f.u, &f.u_old)
        };
        let change = change / if self.per_time { f.dt } else { 1.0 };
        let text = number(change, 6);
        p.say(format_args!(
            "Steady-State Relative Differential Norm: {text}"
        ));
        match change < self.tolerance {
            true => Verdict::Converged,
            false => Verdict::Iterating,
        }
    }
}

fn truth(value: f64, param: &str, name: &str) -> Result<bool> {
    if (value - 1.0).abs() <= 1e-12 {
        Ok(true)
    } else if value.abs() <= 1e-12 {
        Ok(false)
    } else {
        Err(Error::input(format!(
            "The following error occurred in the Convergence '{name}' of type ParsedConvergence.\n\nThe expression parameter '{param}' evaluated to the value {}, but it must only evaluate to either 0 or 1.",
            number(value, 6)
        )))
    }
}

/// The verdict of criterion `k` on iteration `n`; `at` is there for nonlinear iterations.
fn check(
    all: &mut [Criterion],
    k: usize,
    n: usize,
    at: Option<&Iterate>,
    p: &Problem,
) -> Result<Verdict> {
    use Verdict::{Converged, Diverged, Iterating};
    let mut values = Vec::new();
    if let Test::Parsed { symbols, .. } = &all[k].test {
        let ctx = p.fields.ctx();
        // for the test of convergence, and for that of divergence
        let mut others = Vec::new();
        for (i, s) in symbols.iter().enumerate() {
            values.push(match s {
                Symbol::Postprocessor(r) => [r.get(&ctx); 2],
                Symbol::Function(f) => [f.value(&ctx, &[0.0; 3]); 2],
                Symbol::Constant(v) => [*v; 2],
                Symbol::Criterion(c) => {
                    others.push((i, *c));
                    [0.0; 2]
                }
            });
        }
        for (i, c) in others {
            let v = check(all, c, n, at, p)?;
            values[i] = [Converged, Diverged].map(|w| f64::from(u8::from(v == w)));
        }
    }
    let ctx = p.fields.ctx();
    let c = &mut all[k];
    let (name, verbose) = (&c.name, c.verbose);
    let say = |text: &str| {
        if verbose && !text.is_empty() {
            p.say(format_args!("{name}: {text}"));
        }
    };
    let within = |r: &PpRef, tol: f64| {
        let v = r.get(&ctx).abs();
        let (what, sign, verdict) = match v <= tol {
            true => ("Converged", "<=", Converged),
            false => ("Still iterating", ">", Iterating),
        };
        let (v, tol) = (number(v, 6), number(tol, 6));
        say(&format!(
            "{what} due to |post-processor| ({v}) {sign} tolerance ({tol})."
        ));
        verdict
    };
    let verdict = match &mut c.test {
        Test::Nonlinear(tol, track) => {
            let at = at.ok_or_else(|| {
                Error::input("DefaultNonlinearConvergence can only be used with nonlinear solves.")
            })?;
            let (verdict, text) = tol.judge(at, p.before, track, None);
            say(&text);
            verdict
        }
        Test::Reference(r) => {
            let at = at.ok_or_else(|| {
                Error::input("ReferenceResidualConvergence can only be used with nonlinear solves.")
            })?;
            let small = r.check(p, name, at.iteration)?;
            let (verdict, text) = r.tol.judge(at, p.before, &mut r.track, small);
            say(&text);
            verdict
        }
        Test::Steady(s) => s.judge(p),
        Test::Count => Iterating,
        Test::Supplied(list) => match list.get(n) {
            Some(-1) => {
                say("Diverged as specified.");
                Diverged
            }
            Some(0) => Iterating,
            Some(1) => {
                say("Converged as specified.");
                Converged
            }
            Some(_) => {
                return Err(Error::input(
                    "Invalid status integer in 'convergence_statuses'. Valid values are: -1 for diverged, 0 for iterating, and 1 for converged.",
                ));
            }
            None => {
                return Err(Error::input(
                    "Iteration index greater than last index of 'convergence_statuses'.",
                ));
            }
        },
        Test::SteadyPostprocessor(..) if n == 0 => Iterating,
        Test::Postprocessor(r, tol) | Test::SteadyPostprocessor(r, tol) => within(r, *tol),
        Test::Postprocessors(list) => {
            let (mut text, mut all) = (String::from("\n"), true);
            for (what, r, tol) in list.iter() {
                let v = r.get(&ctx).abs();
                all &= v <= *tol;
                let sign = if v > *tol { ">" } else { "<" };
                text.push_str(&format!("  {what} : {v:.5e} {sign} {tol:.5e}\n"));
            }
            say(&text);
            if all { Converged } else { Iterating }
        }
        Test::Parsed {
            converged,
            diverged,
            ..
        } => {
            let of = |f: &Formula, k: usize| f(&values.iter().map(|v| v[k]).collect::<Vec<_>>());
            let fails = match diverged {
                Some(f) => truth(of(f, 1), "divergence_expression", name)?,
                None => false,
            };
            if fails {
                Diverged
            } else if truth(of(converged, 0), "convergence_expression", name)? {
                Converged
            } else {
                Iterating
            }
        }
    };
    let Some(l) = c.limits else {
        return Ok(verdict);
    };
    Ok(match verdict {
        Iterating if n >= l.max && l.converge => {
            say(&format!(
                "Converged due to iterations ({n}) >= max iterations ({}) and 'converge_at_max_iterations' = 'true'.",
                l.max
            ));
            Converged
        }
        Iterating if n >= l.max => {
            say(&format!(
                "Diverged due to iterations ({n}) >= max iterations ({}).",
                l.max
            ));
            Diverged
        }
        Converged if n < l.min => {
            say(&format!(
                "Still iterating because iterations ({n}) < min iterations ({}).",
                l.min
            ));
            Iterating
        }
        v => v,
    })
}

impl Problem {
    pub(crate) fn check(&mut self, k: usize, n: usize, at: Option<&Iterate>) -> Result<Verdict> {
        let mut all = std::mem::take(&mut self.criteria);
        let verdict = check(&mut all, k, n, at, self);
        self.criteria = all;
        verdict
    }

    /// Whether the nonlinear iteration ends here (`petscNonlinearConverged`).
    pub(crate) fn judge(&mut self, at: &Iterate) -> Result<Verdict> {
        if self.scheduled(Exec::NONLINEAR_CONVERGENCE) {
            self.execute(Exec::NONLINEAR_CONVERGENCE)?;
        }
        if self.fail_step {
            return Ok(Verdict::Diverged);
        }
        if let Some(k) = self.nonlinear_criterion {
            // PETSc gives up before it asks
            if at.residual.is_nan() {
                self.say("Failed to converge, residual norm is NaN");
                return Ok(Verdict::Diverged);
            }
            return self.check(k, at.iteration, Some(at));
        }
        let mut track = self.track;
        let (verdict, text) = self.options.nl.judge(at, self.before, &mut track, None);
        self.track = track;
        match verdict {
            _ if text.is_empty() => {}
            _ if self.verbose => {
                self.say(format_args!("default_nonlinear_convergencenl0: {text}"));
            }
            Verdict::Diverged => self.say(&text),
            _ => {}
        }
        Ok(verdict)
    }

    /// Whether the solution stopped changing (`TransientBase::convergedToSteadyState`).
    pub(crate) fn is_steady(&mut self, k: usize) -> Result<bool> {
        match self.check(k, self.fields.step, None)? {
            Verdict::Converged => Ok(true),
            Verdict::Iterating => Ok(false),
            Verdict::Diverged => Err(Error::solve(format!(
                "The steady-state Convergence object ({}) reported divergence.",
                self.criteria[k].name
            ))),
        }
    }

    /// Some auxiliary kernel or postprocessor runs on `flag`.
    pub(crate) fn scheduled(&self, flag: Exec) -> bool {
        self.aux.iter().any(|a| a.on.has(flag)) || self.pps.iter().any(|p| p.on.has(flag))
    }
}

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Time integrators with several stages, and explicit ones that only solve with the mass matrix.
//! They follow `LStableDirk2.C`, `ExplicitRK2.C`, `ExplicitSSPRungeKutta.C` and their relatives.

use crate::solve::System;
use crate::{Exec, Problem};
use mrs_assembly::Parts;
use mrs_core::{Error, Result};

/// A method with one nonlinear solve per stage. The residual of stage `i` is
/// `M (Y_i - y_n) / dt + sum_j a[i][j] F_j`, with `F_j` the residual without time derivatives.
#[derive(Clone, Debug, PartialEq)]
pub struct Tableau {
    /// Times of the stages, as fractions of the step.
    c: Vec<f64>,
    /// Weights; the last one of each row belongs to the stage itself.
    a: Vec<Vec<f64>>,
    /// The last row only combines earlier stages.
    update: bool,
    /// The first stage becomes the old state of the second, as MOOSE does for the methods whose
    /// kernels have `implicit = false`. Weights of the old and the older solution in the time
    /// derivative of the second stage.
    advance: Option<[f64; 2]>,
    /// Another method for the first step.
    first: Option<Box<Tableau>>,
}

impl Tableau {
    fn new(c: Vec<f64>, a: Vec<Vec<f64>>) -> Self {
        Self {
            c,
            a,
            update: false,
            advance: None,
            first: None,
        }
    }
    /// The method of this name in MOOSE. `safe_start` is a parameter of `AStableDirk4`.
    pub fn named(class: &str, safe_start: bool) -> Option<Self> {
        let rk2 = |a: f64, b1: f64, b2: f64| Self {
            advance: Some([0.0, -1.0]),
            ..Self::new(vec![a, 1.0], vec![vec![a], vec![b1, b2]])
        };
        Some(match class {
            "ExplicitMidpoint" => rk2(0.5, 0.0, 1.0),
            "Heun" => rk2(1.0, 0.5, 0.5),
            "Ralston" => rk2(2.0 / 3.0, 0.25, 0.75),
            "ExplicitTVDRK2" => Self {
                advance: Some([-0.5, -0.5]),
                ..Self::new(vec![1.0, 1.0], vec![vec![1.0], vec![0.0, 0.5]])
            },
            "ImplicitMidpoint" => Self {
                update: true,
                ..Self::new(vec![0.5, 1.0], vec![vec![0.5], vec![1.0, 0.0]])
            },
            "LStableDirk2" => {
                let g = 1.0 - 0.5 * 2f64.sqrt();
                Self::new(vec![g, 1.0], vec![vec![g], vec![1.0 - g, g]])
            }
            "LStableDirk3" => {
                let x = (2f64.sqrt() / 4.0).atan() / 3.0;
                let g = -2f64.sqrt() * x.cos() / 2.0 + 6f64.sqrt() * x.sin() / 2.0 + 1.0;
                Self::new(
                    vec![g, 0.5 * (1.0 + g), 1.0],
                    vec![
                        vec![g],
                        vec![0.5 * (1.0 - g), g],
                        vec![
                            0.25 * (-6.0 * g * g + 16.0 * g - 1.0),
                            0.25 * (6.0 * g * g - 20.0 * g + 5.0),
                            g,
                        ],
                    ],
                )
            }
            "LStableDirk4" => Self::new(
                vec![0.25, 0.0, 0.5, 1.0, 1.0],
                vec![
                    vec![0.25],
                    vec![-0.25, 0.25],
                    vec![0.125, 0.125, 0.25],
                    vec![-1.5, 0.75, 1.5, 0.25],
                    vec![0.0, 1.0 / 6.0, 2.0 / 3.0, -1.0 / 12.0, 0.25],
                ],
            ),
            "AStableDirk4" => {
                let g = 0.5 + 3f64.sqrt() / 3.0 * (std::f64::consts::PI / 18.0).cos();
                let b = 1.0 / (24.0 * (0.5 - g) * (0.5 - g));
                let first = safe_start
                    .then(|| Self::named("LStableDirk4", false))
                    .flatten();
                Self {
                    update: true,
                    first: first.map(Box::new),
                    ..Self::new(
                        vec![g, 0.5, 1.0 - g, 1.0],
                        vec![
                            vec![g],
                            vec![0.5 - g, g],
                            vec![2.0 * g, 1.0 - 4.0 * g, g],
                            vec![b, 1.0 - 1.0 / (12.0 * (0.5 - g) * (0.5 - g)), b, 0.0],
                        ],
                    )
                }
            }
            _ => return None,
        })
    }
}

/// How the explicit methods solve with the mass matrix.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MassSolve {
    Consistent,
    /// The same, with the sums of the rows as preconditioner. The solver in this program does not
    /// need it.
    LumpPreconditioned,
    /// Divides by the sums of the rows.
    Lumped,
}

/// `ActuallyExplicitEuler` and `ExplicitSSPRungeKutta`: no nonlinear solve.
#[derive(Clone, Debug, PartialEq)]
pub struct Explicit {
    pub solve: MassSolve,
    /// Order of the strong-stability-preserving method; `None` for `ActuallyExplicitEuler`.
    pub order: Option<usize>,
}

/// `out += k x`
fn add(out: &mut [f64], k: f64, x: &[f64]) {
    out.iter_mut().zip(x).for_each(|(o, x)| *o += k * x);
}

impl Problem {
    /// The present state becomes the old one.
    pub(crate) fn advance(&mut self) {
        let hold = std::mem::take(&mut self.hold_old);
        let f = &mut self.fields;
        f.u_older.clone_from(&f.u_old);
        f.aux_older.clone_from(&f.aux_old);
        if !hold {
            f.u_old.clone_from(&f.u);
            f.aux_old.clone_from(&f.aux);
        }
    }

    /// One step with several nonlinear solves. Gives the system of the last one, and whether
    /// all of them converged.
    pub(crate) fn stages(&mut self, x: &Tableau, dt: f64) -> Result<(System, bool)> {
        let x = match &x.first {
            Some(first) if self.fields.step == 1 => first,
            _ => x,
        };
        let (begin, end) = (self.fields.t_old, self.fields.t);
        let n = x.a.len();
        let mut done: Vec<Vec<f64>> = Vec::new();
        let (mut nonlinear, mut linear) = (0, 0);
        let mut sys = System::new([1.0 / dt, -1.0 / dt, 0.0]);
        for (i, row) in x.a.iter().enumerate() {
            if let Some([old, older]) = x.advance
                && i > 0
            {
                self.advance();
                self.fields.t_old = self.fields.t;
                sys.dot = [1.0 / dt, old / dt, older / dt];
            }
            self.say(match (n, x.update && i + 1 == n) {
                (2, _) if x.advance.is_some() => ["1st solve", "2nd solve"][i].to_owned(),
                (2, _) => ["1st stage", "2nd stage"][i].to_owned(),
                (_, true) => "Update Stage.".to_owned(),
                _ => format!("Stage {}", i + 1),
            });
            self.fields.t = begin + x.c[i] * dt;
            if i + 1 == n {
                self.fields.t = end;
            }
            let mut fixed = vec![0.0; self.fields.u.len()];
            for (r, &k) in done.iter().zip(row) {
                add(&mut fixed, k, r);
            }
            sys.fixed = Some(fixed);
            sys.weight = row[i];
            // the explicit methods of MOOSE leave out the weight there
            sys.matrix_weight = x.advance.map(|_| 1.0);
            let ok = self.newton(&sys)?;
            nonlinear += self.nonlinear_its;
            linear += self.linear_its;
            (self.nonlinear_its, self.linear_its) = (nonlinear, linear);
            if !ok {
                if x.advance.is_some() && i > 0 {
                    return Err(Error::solve(
                        "Aborting as the explicit time integrator has undefined behavior if it attempts to re-do a timestep after the first stage.",
                    ));
                }
                self.fields.t = end;
                return Ok((sys, false));
            }
            if i + 1 < n {
                done.push(self.static_residual()?);
            }
        }
        self.fields.t_old = begin;
        Ok((sys, true))
    }

    /// One step that only solves with the mass matrix.
    pub(crate) fn explicit(&mut self, x: &Explicit, dt: f64) -> Result<(System, bool)> {
        let (begin, end) = (self.fields.t_old, self.fields.t);
        // weights of the earlier solutions, of the step size, and times of the stages
        let (a, b, c): (&[&[f64]], &[f64], &[f64]) = match x.order {
            None | Some(1) => (&[&[1.0]], &[1.0], &[0.0]),
            Some(2) => (&[&[1.0], &[0.5, 0.5]], &[1.0, 0.5], &[0.0, 1.0]),
            _ => (
                &[&[1.0], &[0.75, 0.25], &[1.0 / 3.0, 0.0, 2.0 / 3.0]],
                &[1.0, 0.25, 2.0 / 3.0],
                &[0.0, 1.0, 0.5],
            ),
        };
        (self.nonlinear_its, self.linear_its) = (0, 0);
        self.history.clear();
        let sys = System::new([1.0 / dt, -1.0 / dt, 0.0]);
        let n = self.fields.u.len();
        if !self.options.solve || n == 0 {
            return Ok((sys, true));
        }
        if self.notes_tags() || self.physics.uneven() {
            return Err(Error::not_ported(
                "tags with an explicit time integrator are not ported yet",
            ));
        }
        self.preset();
        let dofs = self.asm.dofs();
        for (i, v) in dofs.vars.iter().enumerate() {
            let ph = &self.physics;
            let mut terms = ph.kernels.iter().chain(&ph.scalars);
            if !terms.any(|t| t.time && t.var == i)
                && !ph.nodes.iter().any(|t| t.time && t.var == i)
                && !ph.lumped.iter().any(|l| l.1 == i)
            {
                return Err(Error::input(format!(
                    "No objects contributing to the mass matrix were found for variable '{}'. Did you, e.g., forget a time derivative term?",
                    v.name
                )));
            }
        }
        let mut mass = self.matrix()?;
        let perm = mass.rcm(dofs.n_dofs - dofs.n_local);
        let mass_terms = Parts {
            lump: true,
            ..Parts::TIME
        };
        let mut before = vec![self.fields.u_old.clone()];
        for s in 0..a.len() {
            self.fields.t = begin + c[s] * dt;
            if s > 0 {
                before.push(self.fields.u.clone());
            }
            let k = 1.0 / (b[s] * dt);
            self.update_dot(&System::new([k, -k, 0.0]));
            self.execute(Exec::LINEAR)?;
            let mut time = vec![0.0; n];
            let st = self.fields.state();
            self.asm
                .jacobian(&self.physics, &st, mass_terms, &mut time, &mut mass)?;
            self.add_lumped(&mut time, Some(&mut mass), false);
            let mut r = self.static_residual()?;
            if x.order.is_none() {
                add(&mut r, 1.0, &time);
            }
            self.scale_rows(&mut r, Some(&mut mass));
            self.hangs[0].residual(&mut r, false);
            self.hangs[0].matrix(&mut mass, false)?;
            // conditions hold at the end of the step
            self.fields.t = end;
            let mut rows = vec![0.0; n];
            let st = self.fields.state();
            self.asm
                .nodal_bcs(&self.physics, &st, &mut rows, Some(&mut mass));
            if x.order.is_some() && s > 0 {
                let mut d = vec![0.0; n];
                for (u, &k) in before.iter().zip(a[s]) {
                    add(&mut d, k, u);
                }
                add(&mut d, -1.0, &before[s]);
                let mut m = vec![0.0; n];
                mass.mul(&d, &mut m);
                add(&mut r, -1.0, &m);
            }
            self.asm.nodal_bcs(&self.physics, &st, &mut r, None);
            r.iter_mut().for_each(|r| *r = -*r);
            match x.solve {
                MassSolve::Lumped => {
                    let mut sums = vec![0.0; n];
                    mass.mul(&vec![1.0; n], &mut sums);
                    r.iter_mut().zip(&sums).for_each(|(r, m)| *r /= m);
                }
                MassSolve::Consistent | MassSolve::LumpPreconditioned => {
                    if let Err(e) = self.mass_solve(&mass, &perm, x.solve, &mut r) {
                        self.say(format_args!("Linear solve failed: {e}"));
                        return Ok((sys, false));
                    }
                }
            }
            if !r.iter().sum::<f64>().is_finite() {
                return Ok((sys, false));
            }
            self.fields.u.clone_from(&before[s]);
            add(&mut self.fields.u, 1.0, &r);
            self.hangs[0].enforce(&mut self.fields.u);
        }
        Ok((sys, true))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The rows sum to the times of the stages, and the last row fulfils the conditions for
    /// second order.
    #[test]
    fn tableaus_are_consistent() {
        for name in [
            "ExplicitMidpoint",
            "Heun",
            "Ralston",
            "ImplicitMidpoint",
            "LStableDirk2",
            "LStableDirk3",
            "LStableDirk4",
            "AStableDirk4",
        ] {
            let t = Tableau::named(name, true).expect("a known method");
            // stages at which the residuals are taken: those with `advance` start at zero
            let at: Vec<f64> = if t.advance.is_some() {
                vec![0.0, t.c[0]]
            } else {
                t.c.clone()
            };
            for (i, row) in t.a.iter().enumerate() {
                let sum: f64 = row.iter().sum();
                assert!((sum - t.c[i]).abs() < 1e-14, "{name} stage {i}");
            }
            let last = &t.a[t.a.len() - 1];
            let second: f64 = last.iter().zip(&at).map(|(b, c)| b * c).sum();
            assert!((second - 0.5).abs() < 1e-14, "{name}: {second}");
        }
    }
}

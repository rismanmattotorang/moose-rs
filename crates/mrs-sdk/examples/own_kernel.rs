// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! A kernel of one's own, registered and used in an input.
//!
//! `SaturatingReaction` is not a class of MOOSE. It adds the term (test, k u / (1 + u / c)) to
//! the residual: a first-order reaction of rate `k` (1/s) that saturates at the concentration
//! `c` (mol/m^3), as in Michaelis-Menten kinetics.
//!
//! Verification: with a uniform source `q` and no flux over the boundary, the steady solution
//! is the constant at which reaction and source balance, k u / (1 + u / c) = q, that is
//! u = q / (k - q / c). With k = 2, c = 4, q = 1.5 this is 0.923076...; the example solves the
//! problem and compares.
//!
//! ```bash
//! cargo run -p mrs-sdk --example own_kernel
//! ```

use mrs_sdk::extend::{
    Base, Build, Builder, Class, Coupled, Ctx, Event, Flux, InputParameters, Qp, Result, Scalar,
    Ty, Watch, Weak, WeakObj, register, solve,
};
use std::sync::{Arc, Mutex};

/// 1. The term. Written once for plain numbers and for dual numbers: the derivative with
///    respect to `u`, k / (1 + u / c)^2, is never typed in.
struct SaturatingReaction {
    u: Coupled,
    rate: f64,
    saturation: f64,
}

impl Weak for SaturatingReaction {
    fn eval<T: Scalar>(&self, _: &Ctx, q: &Qp<T>) -> Flux<T> {
        let u = q.val(self.u);
        Flux::source(u * self.rate / (u / self.saturation + 1.0))
    }
}

/// 2. The parameters, with units in their documentation.
fn parameters() -> InputParameters {
    InputParameters::new()
        .def(
            "rate",
            Ty::Real,
            1.0,
            "Rate constant k of the reaction, 1/s.",
        )
        .req(
            "saturation",
            Ty::Real,
            "Concentration c at which the rate is half of k, mol/m^3.",
        )
}

/// 3. The builder: reads the parameters at set-up; an error names the place in the input.
fn build(b: &mut Build) -> Result<Box<dyn WeakObj>> {
    let saturation = b.p.real("saturation")?;
    if saturation <= 0.0 {
        return Err(b.p.err("saturation", "the saturation must be positive"));
    }
    Ok(Box::new(SaturatingReaction {
        u: b.variable()?,
        rate: b.p.real("rate")?,
        saturation,
    }))
}

/// 4. The table, in the form of the tables of moose-rs.
static CLASSES: &[Class] = &[Class::new(
    "SaturatingReaction",
    Base::Kernel,
    parameters,
    Builder::Weak(build),
)];

const INPUT: &str = "
[Mesh]
  type = GeneratedMesh
  dim = 2
  nx = 4
  ny = 4
[]
[Variables]
  [u]
    initial_condition = 0.5
  []
[]
[Kernels]
  [diffusion]
    type = Diffusion
    variable = u
  []
  [reaction]
    type = SaturatingReaction
    variable = u
    rate = 2
    saturation = 4
  []
  [source]
    type = BodyForce
    variable = u
    value = 1.5
  []
[]
[Postprocessors]
  [mean]
    type = ElementAverageValue
    variable = u
  []
[]
[Executioner]
  type = Steady
  solve_type = NEWTON
  nl_rel_tol = 1e-12
[]
";

/// Keeps what a run reports.
#[derive(Default)]
struct Seen {
    mean: Mutex<Option<f64>>,
    newton_steps: Mutex<usize>,
}

impl Watch for Seen {
    fn event(&self, e: Event) {
        match e {
            Event::Nonlinear { iteration, .. } => {
                *self.newton_steps.lock().unwrap_or_else(|e| e.into_inner()) = iteration;
            }
            Event::Values { names, values, .. } => {
                let at = names.iter().position(|n| n == "mean");
                *self.mean.lock().unwrap_or_else(|e| e.into_inner()) = at.map(|i| values[i]);
            }
            _ => {}
        }
    }
}

fn main() -> Result<()> {
    register(CLASSES)?;
    // the class is known like any other
    assert!(mrs_sdk::extend::classes().contains(&"SaturatingReaction"));
    // a name that is taken is refused: a class of MOOSE is never replaced
    static TAKEN: &[Class] = &[Class::new(
        "Diffusion",
        Base::Kernel,
        parameters,
        Builder::Weak(build),
    )];
    assert!(register(TAKEN).is_err());

    let dir = std::env::temp_dir().join(format!("mrs-sdk-own-kernel-{}", std::process::id()));
    std::fs::create_dir_all(&dir)?;
    let input = dir.join("saturating.i");
    std::fs::write(&input, INPUT)?;
    let seen = Arc::new(Seen::default());
    let solved = solve(&input, &[], Some(seen.clone()));
    let _ = std::fs::remove_dir_all(&dir);
    solved?;

    let mean = seen.mean.lock().unwrap_or_else(|e| e.into_inner());
    let mean = mean.expect("the run reports its postprocessor");
    let exact = 1.5 / (2.0 - 1.5 / 4.0);
    let steps = *seen.newton_steps.lock().unwrap_or_else(|e| e.into_inner());
    println!("mean of u: {mean:.12}   exact: {exact:.12}   Newton steps: {steps}");
    assert!((mean - exact).abs() < 1e-9 * exact, "{mean} is not {exact}");
    Ok(())
}

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Execution of a problem: nonlinear solve, time stepping, auxiliary system, postprocessors
//! and output.
#![forbid(unsafe_code)]

mod adapt;
mod checkpoint;
mod convergence;
mod evaluate;
mod fixed;
mod frame;
mod hang;
mod initial;
mod output;
mod sample;
mod scaling;
#[cfg(feature = "petsc")]
mod snes;
mod solve;
mod stages;
mod stepping;
mod tags;
mod ties;
mod transient;
mod watch;
mod world;

pub use adapt::{Adaptivity, Estimate, IndicatorTerm, MarkerTerm, Rebuilt};
pub use checkpoint::{Keep, Origin, Remembered, latest, read_mesh, resolve};
pub use convergence::{
    Criterion, Group, Limits, Reference, SteadyState, Symbol, Test, Tolerances, Track,
};
pub use fixed::{Algorithm, Family, FixedPoint, FixedTolerances, STEP_FLAGS, Transform};
pub use frame::Frame;
pub use initial::spd_solve;
pub use output::{Format, Output, TimeStyle, TimeUnit};
pub use sample::Sample;
pub use scaling::Scaling;
pub use solve::{Coupling, JacobianTest, Linear, PetscOptions, SolverOptions};
pub use stages::{Explicit, MassSolve, Tableau};
pub use stepping::{Adaptive, Rule, Sequence, Smallest, Stepper};
pub use tags::Save;
pub use transient::{Backup, Executioner, Scheme, Steady, Transient};
pub use watch::{Event, Requests, Watch};

use mrs_assembly::{Assembler, Physics, State};
use mrs_objects::{Aux, Coupled, Ctx, Held, Ic, Postprocessor};
use std::io::Write as _;

/// Set of execution flags.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub struct Exec(pub u16);
impl Exec {
    pub const INITIAL: Self = Self(1);
    pub const TIMESTEP_BEGIN: Self = Self(2);
    pub const LINEAR: Self = Self(4);
    pub const NONLINEAR: Self = Self(8);
    pub const TIMESTEP_END: Self = Self(16);
    pub const FINAL: Self = Self(32);
    pub const NONLINEAR_CONVERGENCE: Self = Self(64);
    pub const FIXED_POINT_BEGIN: Self = Self(128);
    pub const FIXED_POINT_END: Self = Self(256);
    pub const FIXED_POINT_CONVERGENCE: Self = Self(512);
    pub const FIXED_POINT_ITERATION_END: Self = Self(1024);
    pub const FAILED: Self = Self(2048);
    /// Outputs write whatever their schedule is.
    pub const FORCED: Self = Self(4096);
    /// Before a transfer reads the object.
    pub const TRANSFER: Self = Self(8192);
    /// After the mesh changed.
    pub const POST_ADAPTIVITY: Self = Self(16384);

    /// Reads flags such as `initial timestep_end`; `None` for a flag that is not ported.
    pub fn parse(words: &[String]) -> Option<Self> {
        words.iter().try_fold(Self(0), |a, w| {
            Some(Self(
                a.0 | match w.to_ascii_uppercase().as_str() {
                    "INITIAL" => 1,
                    "TIMESTEP_BEGIN" => 2,
                    "LINEAR" => 4,
                    "NONLINEAR" => 8,
                    "TIMESTEP_END" => 16,
                    "FINAL" => 32,
                    "NONLINEAR_CONVERGENCE" => 64,
                    "MULTIAPP_FIXED_POINT_BEGIN" => 128,
                    "MULTIAPP_FIXED_POINT_END" => 256,
                    "MULTIAPP_FIXED_POINT_CONVERGENCE" => 512,
                    "MULTIAPP_FIXED_POINT_ITERATION_END" => 1024,
                    "FAILED" => 2048,
                    "FORCED" => 4096,
                    "TRANSFER" => 8192,
                    "POST_ADAPTIVITY" => 16384,
                    "ALWAYS" => 1 | 2 | 4 | 8 | 16,
                    "NONE" => 0,
                    _ => return None,
                },
            ))
        })
    }
    /// Names of the flags of the set.
    pub fn names(self) -> Vec<&'static str> {
        let one = |k: usize| Self(self.0 & (1 << k));
        (0..Self::NAMES.len())
            .map(one)
            .filter(|f| f.0 != 0)
            .map(Self::first_name)
            .collect()
    }
    /// Name of the first flag of the set.
    pub fn first_name(self) -> &'static str {
        (Self::NAMES.get(self.0.trailing_zeros() as usize)).unwrap_or(&"NONE")
    }
    const NAMES: [&str; 14] = [
        "INITIAL",
        "TIMESTEP_BEGIN",
        "LINEAR",
        "NONLINEAR",
        "TIMESTEP_END",
        "FINAL",
        "NONLINEAR_CONVERGENCE",
        "MULTIAPP_FIXED_POINT_BEGIN",
        "MULTIAPP_FIXED_POINT_END",
        "MULTIAPP_FIXED_POINT_CONVERGENCE",
        "MULTIAPP_FIXED_POINT_ITERATION_END",
        "FAILED",
        "FORCED",
        "TRANSFER",
    ];
    pub fn has(self, o: Self) -> bool {
        self.0 & o.0 != 0
    }
}

pub struct AuxTerm {
    pub name: String,
    pub obj: Box<dyn Aux>,
    pub var: usize,
    pub blocks: Vec<i32>,
    /// Restricts the kernel to boundaries when present.
    pub boundaries: Option<Vec<i32>>,
    /// Acts on the displaced mesh.
    pub moved: bool,
    pub on: Exec,
    /// Slots of the postprocessors it reads.
    pub pps: Vec<usize>,
    /// Position of the mortar surfaces between which it measures the gap, and whether it adds to
    /// the values of the last step.
    pub mortar: Option<(usize, bool)>,
}

pub struct PpTerm {
    pub name: String,
    pub obj: Postprocessor,
    pub blocks: Vec<i32>,
    pub boundaries: Vec<i32>,
    /// Acts on the displaced mesh.
    pub moved: bool,
    pub on: Exec,
    pub pps: Vec<usize>,
    /// Names of the outputs it is written to; empty for all.
    pub outputs: Vec<String>,
    /// Order among independent objects.
    pub group: i64,
    /// Runs before (`true`) or after the auxiliary kernels, whatever reads it.
    pub before_aux: Option<bool>,
    /// It also runs before the initial conditions are set.
    pub before_ics: bool,
    /// Its columns are written to files, one for the whole run if they hold its history.
    pub vector: bool,
    pub history: bool,
    /// Class of a reporter.
    pub reporter: Option<&'static str>,
    /// Defines a quantity over space.
    pub spatial: bool,
}

pub struct IcTerm {
    pub name: String,
    pub obj: Box<dyn Ic>,
    pub var: Coupled,
    pub blocks: Vec<i32>,
    pub boundaries: Option<Vec<i32>>,
    /// Postprocessors it reads.
    pub pps: Vec<usize>,
}

/// A damper and its variable, which a constant one does not use.
pub struct DamperTerm {
    pub name: String,
    pub obj: mrs_objects::Damper,
    pub var: usize,
    /// A step for which less is left fails.
    pub least: f64,
}

pub use ties::TieTerm;

/// Changes a problem while it runs; implemented by the controls of an input file.
pub trait Steer {
    /// Runs what is scheduled on `flag`.
    fn steer(&mut self, flag: Exec, problem: &mut Problem) -> mrs_core::Result<()>;
    /// The solve is about to start: what was enabled or disabled takes effect.
    fn activate(&mut self, problem: &mut Problem) -> mrs_core::Result<()>;
    /// The last step failed and is about to be repeated.
    fn retry(&mut self, problem: &mut Problem) -> mrs_core::Result<()>;
    /// Text for the terminal: what can be changed (on `INITIAL`) or what was changed since the
    /// last call that asked to `clear`, and the enabled `objects`.
    fn report(&mut self, flag: Exec, clear: bool, objects: bool) -> String;
    /// Builds all terms for another mesh.
    fn rebuild(
        &mut self,
        mesh: std::sync::Arc<mrs_mesh::Mesh>,
        problem: &Problem,
    ) -> mrs_core::Result<Rebuilt>;
}

/// Solution vectors and time of the running problem.
#[derive(Clone, Debug, Default)]
pub struct Fields {
    /// Searches across gaps that follow the solution.
    pub moving: Option<mrs_assembly::Moving>,
    pub u: Vec<f64>,
    pub u_old: Vec<f64>,
    pub u_older: Vec<f64>,
    pub u_dot: Vec<f64>,
    pub dudot: f64,
    pub aux: Vec<f64>,
    pub aux_old: Vec<f64>,
    pub aux_older: Vec<f64>,
    pub aux_dot: Vec<f64>,
    pub pps: Vec<f64>,
    pub pps_old: Vec<f64>,
    pub pps_older: Vec<f64>,
    pub pps_initial: Vec<f64>,
    /// Values that chained controls pass on, and those at the beginning of the step.
    pub chain: Vec<f64>,
    pub chain_old: Vec<f64>,
    /// Memory of the postprocessors that keep some.
    pub memory: Vec<[f64; 2]>,
    /// Results of the user objects, by slot.
    pub held: Vec<Held>,
    /// Remembered material properties, and their present values.
    pub history: Option<mrs_assembly::History>,
    pub remembered: Vec<f64>,
    /// Time steps whose solve failed.
    pub failures: usize,
    /// Steps of the runs from which this one was restarted.
    pub before: usize,
    /// First scalar unknown and first scalar auxiliary unknown.
    pub scalars: [usize; 2],
    pub t: f64,
    /// Time at the beginning of the step.
    pub t_old: f64,
    pub dt: f64,
    pub step: usize,
}

/// A complete problem.
pub struct Problem {
    pub asm: Assembler,
    pub physics: Physics,
    /// In dependency order.
    pub aux: Vec<AuxTerm>,
    /// Slot order; `pp_order` is a valid execution order.
    pub pps: Vec<PpTerm>,
    pub pp_order: Vec<usize>,
    pub ics: Vec<IcTerm>,
    pub dampers: Vec<DamperTerm>,
    pub ties: Vec<TieTerm>,
    pub outputs: Vec<Output>,
    pub options: SolverOptions,
    /// Objects of `[Convergence]`, and the one that ends the nonlinear iteration instead of
    /// the tolerances in `options`.
    pub criteria: Vec<Criterion>,
    pub nonlinear_criterion: Option<usize>,
    /// Memory of the tolerances, and the residual before the solution was modified.
    pub(crate) track: convergence::Track,
    pub(crate) before: Option<f64>,
    /// Tells why iterations end.
    pub verbose: bool,
    pub fields: Fields,
    /// Prints solver progress.
    pub console: bool,
    /// Warnings during the run are errors.
    pub error_on_warning: bool,
    /// Runs auxiliary kernels and user objects twice to find those that depend on their past.
    pub check_aux_state: bool,
    pub steer: Option<Box<dyn Steer>>,
    /// Names of the transfers that are switched off.
    pub idle: std::collections::BTreeSet<String>,
    pub adaptivity: Option<Adaptivity>,
    pub indicators: Vec<IndicatorTerm>,
    /// Each after those that it reads.
    pub markers: Vec<MarkerTerm>,
    /// Sub-applications, and the iteration with them.
    pub apps: Option<Box<dyn Family>>,
    /// State in the checkpoint of the parent; true if the run recovers.
    pub(crate) handed: Option<(mrs_io::Store, bool)>,
    pub fixed: FixedPoint,
    pub(crate) walk: transient::Walk,
    /// Begins every line on the terminal, to tell sub-applications apart.
    pub prefix: String,
    /// Names of the variables with their components.
    pub variables: Vec<(String, Vec<Coupled>)>,
    /// Name among all applications; empty for the main one.
    pub name: String,
    /// Tells more about sub-applications.
    pub verbose_apps: bool,
    /// Names and values of the classes that run the problem, for the console.
    pub execution: Vec<(&'static str, String)>,
    /// Told what happens in the run, if someone watches.
    pub watch: Option<std::sync::Arc<dyn Watch>>,
    /// What may be asked of the run from outside.
    pub requests: Option<std::sync::Arc<Requests>>,
    /// Differences of times below this do not count.
    pub step_tolerance: f64,
    /// The next step does not take the present solution for the old one.
    pub hold_old: bool,
    /// Outputs are switched off, all but the terminal and the terminal.
    pub quiet: [bool; 2],
    /// The next output writes regardless of intervals.
    pub force_output: bool,
    /// Shift of the mesh in the files.
    pub output_position: [f64; 3],
    /// Functions and functor materials by name.
    pub functors: std::collections::BTreeMap<String, mrs_objects::Functor>,
    /// `[MeshDivisions]` by name.
    pub divisions: std::collections::BTreeMap<String, std::sync::Arc<dyn mrs_objects::Division>>,
    /// How the mesh lies in the space shared with other applications.
    pub frame: Frame,
    /// Added to the time of this problem to get that of the whole run.
    pub time_offset: f64,
    /// The checkpoint to go on from.
    pub origin: Option<Origin>,
    /// Values with which variables start, by node or by element.
    pub given: Vec<(Coupled, Vec<f64>)>,
    /// The first value that a function could not give.
    pub failure: std::sync::Arc<std::sync::OnceLock<String>>,
    /// The remembered material properties.
    pub remembered: Vec<Remembered>,
    pub(crate) clock: checkpoint::Clock,
    /// Last update of an explicit method, where PETSc starts the next one.
    #[cfg(feature = "petsc")]
    pub(crate) update: Vec<f64>,
    /// A user object asked to end the run, or to repeat the step.
    pub(crate) end_run: bool,
    pub(crate) fail_step: bool,
    pub nonlinear_its: usize,
    pub linear_its: usize,
    /// Residual norm at every nonlinear iteration of the last solve.
    pub history: Vec<f64>,
    /// Residual at the end of the last solve.
    pub(crate) residual: Vec<f64>,
    /// Factor of every row; empty when all are one.
    row_scale: Vec<f64>,
    /// Factor of every variable, and how to compute them.
    factors: Vec<f64>,
    pub scaling: Option<Scaling>,
    /// Lumped mass: row and value.
    lumped: Vec<(usize, f64)>,
    /// Hanging nodes of the solution and of the auxiliary variables.
    pub(crate) hangs: [hang::Hangs; 2],
    notes: tags::Notes,
}

fn lumped(asm: &Assembler, physics: &Physics) -> Vec<(usize, f64)> {
    (physics.lumped.iter())
        .flat_map(|(_, v, ids)| asm.lumped_mass(physics, *v, ids))
        .collect()
}

impl Problem {
    pub fn new(asm: Assembler, physics: Physics) -> Self {
        let (n, m) = (asm.dofs().n_dofs, asm.aux().n_dofs);
        let z = || vec![0.0; n];
        let scalars = [asm.dofs().n_local, asm.aux().n_local];
        let factors: Vec<f64> = asm.dofs().vars.iter().map(|v| v.scaling).collect();
        let row_scale = Self::row_factors(&asm, &factors);
        let lumped = lumped(&asm, &physics);
        let frame = Frame::new(physics.coord);
        Self {
            asm,
            physics,
            frame,
            divisions: Default::default(),
            functors: Default::default(),
            aux: Vec::new(),
            pps: Vec::new(),
            pp_order: Vec::new(),
            dampers: Vec::new(),
            ties: Vec::new(),
            ics: Vec::new(),
            outputs: Vec::new(),
            options: SolverOptions::default(),
            criteria: Vec::new(),
            nonlinear_criterion: None,
            track: Default::default(),
            before: None,
            verbose: false,
            fields: Fields {
                u: z(),
                u_old: z(),
                u_older: z(),
                u_dot: z(),
                aux: vec![0.0; m],
                aux_old: vec![0.0; m],
                aux_older: vec![0.0; m],
                aux_dot: vec![0.0; m],
                scalars,
                ..Fields::default()
            },
            console: true,
            error_on_warning: false,
            check_aux_state: false,
            steer: None,
            idle: Default::default(),
            adaptivity: None,
            indicators: Vec::new(),
            markers: Vec::new(),
            apps: None,
            handed: None,
            fixed: FixedPoint::default(),
            walk: Default::default(),
            prefix: String::new(),
            variables: Vec::new(),
            name: String::new(),
            verbose_apps: false,
            execution: Vec::new(),
            step_tolerance: 1e-13,
            hold_old: false,
            quiet: [false; 2],
            force_output: false,
            output_position: [0.0; 3],
            time_offset: 0.0,
            origin: None,
            given: Vec::new(),
            failure: Default::default(),
            remembered: Vec::new(),
            clock: checkpoint::Clock::default(),
            #[cfg(feature = "petsc")]
            update: Vec::new(),
            end_run: false,
            watch: None,
            requests: None,
            fail_step: false,
            nonlinear_its: 0,
            linear_its: 0,
            history: Vec::new(),
            residual: Vec::new(),
            row_scale,
            factors,
            notes: Default::default(),
            scaling: None,
            lumped,
            hangs: Default::default(),
        }
    }

    /// Reports a value that a function could not give since the start.
    pub(crate) fn check_functions(&self) -> mrs_core::Result<()> {
        match self.failure.get() {
            Some(text) => Err(mrs_core::Error::input(text)),
            None => Ok(()),
        }
    }

    /// Reads the places of the sources that follow a reporter, and finds their elements.
    pub(crate) fn move_points(&mut self) -> mrs_core::Result<()> {
        let mut changed = false;
        for p in &mut self.physics.points {
            if let Some(moving) = &p.moving {
                let at = moving(&self.fields.ctx())?;
                changed |= at != p.at;
                p.at = at;
            }
        }
        let follows = |p: &mrs_assembly::PointTerm| p.term.moved;
        let mesh = (!self.physics.displacements.is_empty()
            && self.physics.points.iter().any(follows))
        .then(|| (self.asm).displaced(&self.physics, &self.fields.state()));
        if changed || mesh.is_some() {
            for text in (self.asm).locate_points(&self.physics.points, mesh.as_ref())? {
                self.warn(&text)?;
            }
        }
        Ok(())
    }

    /// Replaces the terms. The postprocessors keep their places.
    pub fn set_terms(
        &mut self,
        physics: Physics,
        aux: Vec<AuxTerm>,
        pps: Vec<PpTerm>,
    ) -> mrs_core::Result<()> {
        self.asm.locate_points(&physics.points, None)?;
        self.lumped = lumped(&self.asm, &physics);
        (self.physics, self.aux, self.pps) = (physics, aux, pps);
        Ok(())
    }

    /// Lets the controls that are scheduled on `flag` change the problem.
    fn steered(
        &mut self,
        with: impl FnOnce(&mut dyn Steer, &mut Self) -> mrs_core::Result<()>,
    ) -> mrs_core::Result<()> {
        let Some(mut s) = self.steer.take() else {
            return Ok(());
        };
        let done = with(&mut *s, self);
        self.steer = Some(s);
        done
    }

    /// Prints a message and ends the run after this step (`FEProblemBase::terminateSolve`).
    pub fn terminate(&mut self, text: &str) {
        self.say(text);
        self.end_run = true;
    }

    pub fn say(&self, text: impl std::fmt::Display) {
        if !self.console || muted() {
            return;
        }
        let screen = self.outputs.iter().any(|o| o.screen);
        let logs = || self.outputs.iter().filter_map(|o| o.log.as_ref());
        if !screen && logs().next().is_none() {
            return;
        }
        let text = format!("{text}\n");
        if screen && self.prefix.is_empty() {
            print!("{text}");
        } else if screen {
            for line in text.lines() {
                match line.trim().is_empty() {
                    true => println!(),
                    false => println!("{}{line}", self.prefix),
                }
            }
        }
        for mut log in logs() {
            // a full disk must not stop the solution
            let _ = log.write_all(text.as_bytes());
        }
    }

    /// Some console prints on `flag`.
    pub(crate) fn shows(&self, flag: Exec) -> bool {
        self.console
            && !self.quiet[1]
            && self
                .outputs
                .iter()
                .any(|o| o.is_console() && o.on.has(flag))
    }
}

impl Fields {
    pub(crate) fn keep_past_properties(&mut self) {
        if let Some(h) = &mut self.history {
            h.past.swap(0, 1);
            h.past[0].clone_from(&self.remembered);
        }
    }
    /// Moves the values of postprocessors and material properties one step back.
    pub(crate) fn keep_past(&mut self) {
        self.keep_past_properties();
        self.pps_older.clone_from(&self.pps_old);
        self.pps_old.clone_from(&self.pps);
        self.chain_old.clone_from(&self.chain);
    }
    pub fn ctx(&self) -> Ctx<'_> {
        Ctx {
            t: self.t,
            dt: self.dt,
            step: self.step,
            before: self.before,
            pps: &self.pps,
            pps_old: &self.pps_old,
            pps_older: &self.pps_older,
            pps_initial: &self.pps_initial,
            scalars: [
                self.u.get(self.scalars[0]..).unwrap_or(&[]),
                self.aux.get(self.scalars[1]..).unwrap_or(&[]),
            ],
            held: &self.held,
            chain: &self.chain,
            place: [0.0; 3],
        }
    }
    pub fn state(&self) -> State<'_> {
        State {
            ctx: self.ctx(),
            u: &self.u,
            beyond: &self.u,
            u_dot: &self.u_dot,
            dudot: self.dudot,
            aux: &self.aux,
            aux_dot: &self.aux_dot,
            history: self.history.as_ref(),
            old: (&self.u_old, &self.aux_old, self.t_old),
            moving: self.moving.as_ref(),
        }
    }
}

static MUTE: std::sync::OnceLock<()> = std::sync::OnceLock::new();

/// Makes all problems of this process silent: they write no files and print nothing. For the
/// processes of a parallel run other than the first, which take the same steps as the first.
pub fn mute() {
    let _ = MUTE.set(());
}

pub(crate) fn muted() -> bool {
    MUTE.get().is_some()
}

/// Limits the number of threads used for assembly. Results do not depend on it.
pub fn set_threads(n: usize) -> mrs_core::Result<()> {
    rayon::ThreadPoolBuilder::new()
        .num_threads(n)
        .build_global()
        .map_err(|e| mrs_core::Error::input(format!("cannot start {n} threads: {e}")))
}

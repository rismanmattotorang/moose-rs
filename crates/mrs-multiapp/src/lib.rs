// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Sub-applications (`MultiApp`, `TransientMultiApp`, `FullSolveMultiApp`, `CentroidMultiApp`)
//! and the transfers between them and their parent.

#![forbid(unsafe_code)]

mod family;
mod solve;
pub mod transfers;

pub use family::Apps;
pub use transfers::{Direction, Exchange, Place, Transfer};

use mrs_core::{Error, Result};
use mrs_exec::{Backup, Exec, Executioner, Problem};

use mrs_io::Store;

pub type Point = [f64; 3];

/// Builds application `i` of a [`MultiApp`] from its input.
/// Its arguments are the number, the time offset and the parent.
pub type Maker = Box<dyn Fn(usize, f64, &Problem) -> Result<(Problem, Executioner)>>;

/// `TransientMultiApp`
#[derive(Clone, Debug)]
pub struct Together {
    /// Takes steps of its own between those of the parent.
    pub sub_cycling: bool,
    pub interpolate: bool,
    pub detect_steady: bool,
    /// Writes and prints every step of its own.
    pub output: bool,
    pub print: bool,
    pub max_failures: usize,
    pub tolerate_failure: bool,
    /// Number of smaller steps with which a failed one is repeated.
    pub catch_up: Option<f64>,
}

/// `FullSolveMultiApp`
#[derive(Clone, Debug)]
pub struct Whole {
    pub keep_history: bool,
    pub ignore_failure: bool,
    /// The solution kept from the last iteration is also the old one.
    pub update_old: bool,
}

#[derive(Clone, Debug)]
pub enum Kind {
    Together(Together),
    Whole(Whole),
}

/// What is the same for all kinds of sub-applications.
#[derive(Clone, Debug, Default)]
pub struct Settings {
    pub name: String,
    pub on: Exec,
    /// Lower groups run first.
    pub group: usize,
    pub positions: Vec<Point>,
    /// Objects of the parent that list the positions, which may change.
    pub lists: Vec<String>,
    /// Added to the time of the applications.
    pub offset: f64,
    /// What survives when an iteration takes the state back: solution, auxiliary solution.
    pub keep: [bool; 2],
    pub no_restore: bool,
    pub output_in_position: bool,
    /// The meshes of the applications are moved to their positions.
    pub run_in_position: bool,
    /// Growth of the boxes around the applications, relative and absolute.
    pub inflation: f64,
    pub padding: Point,
    /// Applications that begin anew at some times, and those that move at a time.
    pub reset: (Vec<f64>, Vec<usize>),
    pub moves: (f64, Vec<(usize, Point)>),
}

pub struct App {
    pub problem: Problem,
    pub ex: Executioner,
    /// Transferred values that a sub-cycling application approaches step by step, and the
    /// variables that they belong to.
    pub(crate) coming: Option<(Vec<f64>, Vec<usize>)>,
    /// Wall time of its solves.
    pub(crate) seconds: f64,
}

/// Applications that run from the same kind of input at several positions.
pub struct MultiApp {
    pub set: Settings,
    pub kind: Kind,
    make: Maker,
    pub apps: Vec<App>,
    backups: Vec<Backup>,
    /// No step was solved yet.
    first: bool,
    /// The applications go on from a checkpoint; true if they recover.
    going: Option<bool>,
    failures: usize,
    reset_done: Vec<bool>,
    moved: bool,
    /// The user was told that times do not agree.
    warned: bool,
}

impl MultiApp {
    /// Builds all applications.
    pub fn new(set: Settings, kind: Kind, make: Maker, parent: &Problem) -> Result<Self> {
        let mut m = Self {
            reset_done: vec![false; set.reset.0.len()],
            set,
            kind,
            make,
            apps: Vec::new(),
            backups: Vec::new(),
            first: true,
            going: None,
            failures: 0,
            moved: false,
            warned: false,
        };
        for i in 0..m.set.positions.len() {
            let app = m.build(i, parent, m.set.offset)?;
            m.apps.push(app);
        }
        Ok(m)
    }

    fn build(&self, i: usize, parent: &Problem, offset: f64) -> Result<App> {
        let (mut problem, ex) = (self.make)(i, offset, parent)?;
        problem.time_offset = offset;
        if self.set.output_in_position {
            problem.place_outputs(plus(parent.output_position, self.set.positions[i]));
        }
        Ok(App {
            problem,
            ex,
            coming: None,
            seconds: 0.0,
        })
    }

    /// Name of an application, which begins the names of its files (`getMultiAppName`).
    pub fn name_of(name: &str, i: usize, total: usize) -> String {
        let width = (total as f64).log10().ceil() as usize;
        format!("{name}{i:0width$}")
    }

    /// `initialSetup` and `setupApp`
    fn setup(&mut self) -> Result<()> {
        (0..self.apps.len()).try_for_each(|i| self.setup_app(i))
    }

    fn setup_app(&mut self, i: usize) -> Result<()> {
        let App { problem, ex, .. } = &mut self.apps[i];
        match &self.kind {
            Kind::Together(_) => {
                let Executioner::Transient(x) = &*ex else {
                    return Err(Error::input(format!(
                        "MultiApp {} is not using a Transient Executioner!",
                        self.set.name
                    )));
                };
                problem.init(ex)?;
                problem.begin_steps(x)?;
                if self.going == Some(true) {
                    return Ok(());
                }
                problem.fields.step += 1;
                problem.advance_state();
                Ok(())
            }
            Kind::Whole(w) => {
                if let Executioner::Transient(x) = &*ex
                    && w.ignore_failure
                    && x.error_on_dtmin
                {
                    return Err(Error::input(
                        "Requesting to ignore failed solutions, but 'Executioner/error_on_dtmin' is true in sub-application. Set this parameter to false in sub-application to avoid an error if Transient solve fails.",
                    ));
                }
                problem.init(ex)
            }
        }
    }

    /// Applications that begin anew or move at the time `t` (`preTransfer`).
    /// Asks the objects of the parent for the present positions (`MultiApp::position`).
    fn relocate(&mut self, parent: &Problem) -> Result<()> {
        if self.set.lists.is_empty() {
            return Ok(());
        }
        let all = (self.set.lists.iter())
            .map(|l| parent.positions(l, false))
            .collect::<Result<Vec<_>>>()?
            .concat();
        if all.len() == self.set.positions.len() {
            self.set.positions = all;
        }
        Ok(())
    }

    fn prepare(&mut self, t: f64, tolerance: f64, parent: &Problem) -> Result<()> {
        let mut changed = false;
        let (times, which) = self.set.reset.clone();
        let due = |s: &f64| t + tolerance >= *s;
        let next = (0..times.len()).find(|&i| !self.reset_done[i] && due(&times[i]));
        if next.is_some() {
            for &i in &which {
                self.reset(i, parent)?;
            }
            for (done, s) in self.reset_done.iter_mut().zip(&times) {
                *done |= due(s);
            }
            changed = true;
        }
        if !self.moved && due(&self.set.moves.0) {
            self.move_apps()?;
            changed = true;
        }
        if changed {
            self.backup();
        }
        Ok(())
    }

    /// `resetApp`: the application is built again, and goes on at the present time.
    fn reset(&mut self, i: usize, parent: &Problem) -> Result<()> {
        let old = &self.apps.get(i).ok_or_else(|| self_error(i))?.problem;
        let together = matches!(self.kind, Kind::Together(_));
        let time = match together {
            true => old.time() + old.time_offset,
            false => 0.0,
        };
        let mut app = self.build(i, parent, time)?;
        app.problem.follow_outputs(old);
        // the initial state was written before
        app.problem.quiet = [together; 2];
        self.apps[i] = app;
        let going = self.going.take();
        self.setup_app(i)?;
        self.going = going;
        self.apps[i].problem.quiet = [false; 2];
        Ok(())
    }

    /// Puts the state of all applications into the checkpoint of the parent.
    pub(crate) fn store(&self, to: &mut Store) -> Result<()> {
        let key = format!("apps/{}", self.set.name);
        let head = [
            self.apps.len() as i64,
            self.first.into(),
            self.moved.into(),
            self.failures as i64,
        ];
        to.put_ints(format!("{key}/head"), head);
        let reset = self.reset_done.iter().map(|&d| i64::from(d));
        to.put_ints(format!("{key}/reset"), reset);
        for (i, a) in self.apps.iter().enumerate() {
            to.nest(&format!("{key}/{i}/"), a.problem.whole_state()?);
        }
        Ok(())
    }

    /// Hands the applications their state in a checkpoint of the parent.
    pub(crate) fn load(&mut self, from: &Store, recover: bool) -> Result<()> {
        let (name, key) = (&self.set.name, format!("apps/{}", self.set.name));
        let other = |what| {
            Err(Error::input(format!(
                "The checkpoint {what} MultiApp '{name}'"
            )))
        };
        if !from.has(&format!("{key}/head")) {
            return other("has no state of the");
        }
        let &[n, first, moved, failures] = from.ints(&format!("{key}/head"))? else {
            return other("has too little about the");
        };
        if n != self.apps.len() as i64 {
            return other("has another number of applications of the");
        }
        // an application that is solved as a whole begins anew in a run that recovers
        if !recover || matches!(self.kind, Kind::Together(_)) {
            for (i, a) in self.apps.iter_mut().enumerate() {
                let state = from.nested(&format!("{key}/{i}/"));
                a.problem.hand_over(state, recover);
            }
        }
        self.going = Some(recover);
        if recover {
            self.first = first == 1;
            self.failures = failures.max(0) as usize;
            let done = from.ints(&format!("{key}/reset"))?;
            if done.len() == self.reset_done.len() {
                self.reset_done = done.iter().map(|&d| d == 1).collect();
            }
            if moved == 1 {
                self.move_apps()?;
            }
        }
        Ok(())
    }

    fn move_apps(&mut self) -> Result<()> {
        self.moved = true;
        for (i, to) in self.set.moves.1.clone() {
            *(self.set.positions.get_mut(i)).ok_or_else(|| self_error(i))? = to;
            if self.set.output_in_position {
                self.apps[i].problem.place_outputs(to);
            }
        }
        Ok(())
    }

    fn backup(&mut self) {
        self.backups = self.apps.iter().map(|a| a.problem.backup()).collect();
    }

    /// Takes the last backup back; `failed` after a failed step of the parent.
    fn restore(&mut self, force: bool, failed: bool) -> Result<()> {
        if self.set.no_restore {
            if let Kind::Whole(_) = self.kind {
                return Ok(());
            }
            if !force {
                for a in &mut self.apps {
                    a.problem.restore_family()?;
                }
                return Ok(());
            }
        }
        for (a, b) in self.apps.iter_mut().zip(&self.backups) {
            let p = &mut a.problem;
            let kept = [0, 1].map(|k| {
                let x = [&p.fields.u, &p.fields.aux][k];
                self.set.keep[k].then(|| x.clone())
            });
            p.restore(b);
            let [u, aux] = kept;
            if let Some(u) = u {
                p.fields.u = u;
            }
            if let Some(aux) = aux {
                p.fields.aux = aux;
            }
            if failed {
                p.fixed.forget();
            }
        }
        Ok(())
    }
}

fn self_error(i: usize) -> Error {
    Error::input(format!("there is no sub-application with the number {i}"))
}

pub(crate) fn plus(a: Point, b: Point) -> Point {
    std::array::from_fn(|k| a[k] + b[k])
}

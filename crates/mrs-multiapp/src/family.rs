// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! The order in which sub-applications and transfers run (`FEProblemBase::execMultiApps`).

use crate::{Direction, Kind, MultiApp, Place, Transfer, plus};
use mrs_core::{Error, Result};
use mrs_exec::{Backup, Exec, Family, Problem};
use mrs_io::Store;
use std::any::Any;

/// All sub-applications of a problem and its transfers.
pub struct Apps {
    pub apps: Vec<MultiApp>,
    pub transfers: Vec<Transfer>,
}

/// State of all applications, and the backup that each of them would go back to.
struct Snapshot(Vec<(Vec<Backup>, bool)>);

fn places(m: &mut MultiApp) -> Vec<Place<'_>> {
    let interpolates = matches!(&m.kind, Kind::Together(t) if t.interpolate);
    (m.apps.iter_mut().zip(&m.set.positions))
        .map(|(a, &at)| {
            if interpolates && a.coming.is_none() {
                a.coming = Some((a.problem.fields.aux.clone(), Vec::new()));
            }
            Place {
                problem: &mut a.problem,
                at,
                inflation: m.set.inflation,
                padding: m.set.padding,
                coming: a.coming.as_mut(),
            }
        })
        .collect()
}

fn whole(parent: &mut Problem) -> Place<'_> {
    Place {
        problem: parent,
        at: [0.0; 3],
        inflation: 0.0,
        padding: [0.0; 3],
        coming: None,
    }
}

/// How transfers use the applications: `setup` or `run` of an exchange.
type Act = fn(&mut Transfer, Direction, &mut [Place], &mut [Place]) -> Result<()>;

impl Apps {
    fn with(&mut self, k: usize, way: Direction, parent: &mut Problem, act: Act) -> Result<()> {
        let t = &mut self.transfers[k];
        match way {
            Direction::To => {
                let Some(to) = t.to else { return Ok(()) };
                act(
                    t,
                    way,
                    &mut [whole(parent)],
                    &mut places(&mut self.apps[to]),
                )
            }
            Direction::From => {
                let Some(from) = t.from else { return Ok(()) };
                act(
                    t,
                    way,
                    &mut places(&mut self.apps[from]),
                    &mut [whole(parent)],
                )
            }
            Direction::Between => {
                let (Some(from), Some(to)) = (t.from, t.to) else {
                    return Ok(());
                };
                let (low, high) = self.apps.split_at_mut(from.max(to));
                let (a, b) = match from < to {
                    true => (&mut low[from], &mut high[0]),
                    false => (&mut high[0], &mut low[to]),
                };
                act(t, way, &mut places(a), &mut places(b))
            }
        }
    }

    /// Runs the transfers in one direction; for those between applications, only those that
    /// wait for the application `after`, or all others.
    fn transfer(
        &mut self,
        flag: Exec,
        way: Direction,
        after: Option<usize>,
        parent: &mut Problem,
    ) -> Result<()> {
        for k in 0..self.transfers.len() {
            let t = &self.transfers[k];
            let runs = t.on.has(flag) && !parent.idle.contains(&t.name);
            if !runs || !t.ways().contains(&way) {
                continue;
            }
            if way == Direction::Between {
                let from = t.from.unwrap_or(0);
                let waits = t.after_source && self.apps[from].set.on.has(flag);
                if after != waits.then_some(from) {
                    continue;
                }
            }
            self.transfers[k].exchange.look(parent, flag)?;
            self.with(k, way, parent, |t, way, from, to| {
                t.exchange.run(way, from, to)
            })?;
        }
        Ok(())
    }

    /// Fills the `MultiAppPositions` of the parent.
    fn place(&self, parent: &mut Problem) -> Result<()> {
        for held in &mut parent.fields.held {
            let of = held.places.as_ref().and_then(|p| p.apps.clone());
            let Some((names, centred)) = of else { continue };
            let mut all = Vec::new();
            for name in &names {
                let found = self.apps.iter().find(|m| m.set.name == *name);
                let m = found.ok_or_else(|| {
                    Error::input(format!("MultiApp of name '{name}' does not exist"))
                })?;
                for (a, &at) in m.apps.iter().zip(&m.set.positions) {
                    all.push(match centred {
                        true => plus(at, crate::transfers::middle(a.problem.asm.mesh())),
                        false => at,
                    });
                }
            }
            held.place(all);
        }
        Ok(())
    }

    fn on(&mut self, flag: Exec) -> impl Iterator<Item = &mut MultiApp> {
        self.apps.iter_mut().filter(move |a| a.set.on.has(flag))
    }
}

impl Family for Apps {
    fn setup(&mut self, parent: &mut Problem) -> Result<()> {
        self.apps.iter_mut().try_for_each(MultiApp::setup)?;
        (self.apps.iter_mut()).try_for_each(|m| m.relocate(parent))?;
        self.place(parent)?;
        for now in [Direction::To, Direction::From, Direction::Between] {
            for k in 0..self.transfers.len() {
                let Some(way) = self.transfers[k].ways().into_iter().find(|w| *w == now) else {
                    continue;
                };
                self.with(k, way, parent, |t, way, from, to| {
                    t.exchange.setup(way, from, to)?;
                    t.check(from, to)
                })?;
            }
        }
        Ok(())
    }

    fn times(&self) -> Vec<(String, f64)> {
        let mut all = Vec::new();
        for m in &self.apps {
            for (i, a) in m.apps.iter().enumerate() {
                let name = MultiApp::name_of(&m.set.name, i, m.apps.len());
                all.push((name, a.seconds));
                all.extend(a.problem.apps.iter().flat_map(|f| f.times()));
            }
        }
        all
    }

    fn runs_on(&self, flag: Exec) -> bool {
        self.apps.iter().any(|a| a.set.on.has(flag))
    }

    fn execute(&mut self, flag: Exec, advance: bool, parent: &mut Problem) -> Result<bool> {
        let time = parent.fields.t;
        let tolerance = parent.step_tolerance;
        for m in self.on(flag) {
            m.relocate(parent)?;
            m.prepare(time, tolerance, parent)?;
        }
        self.transfer(flag, Direction::To, None, parent)?;
        self.transfer(flag, Direction::Between, None, parent)?;
        let mut groups: Vec<usize> = self.on(flag).map(|m| m.set.group).collect();
        groups.sort_unstable();
        groups.dedup();
        for g in groups {
            let of: Vec<usize> = (0..self.apps.len())
                .filter(|&i| self.apps[i].set.on.has(flag) && self.apps[i].set.group == g)
                .collect();
            let mut success = true;
            for &i in &of {
                success &= self.apps[i].solve(advance, parent)?;
            }
            if !success {
                return Ok(false);
            }
            for &i in &of {
                self.transfer(flag, Direction::Between, Some(i), parent)?;
            }
        }
        self.transfer(flag, Direction::From, None, parent)?;
        Ok(true)
    }

    fn backup(&mut self, flag: Exec) -> Result<()> {
        self.on(flag).for_each(MultiApp::backup);
        Ok(())
    }

    fn restore(&mut self, flag: Exec, force: bool, parent: &Problem) -> Result<()> {
        let failed = !parent.converged();
        self.on(flag).try_for_each(|m| m.restore(force, failed))
    }

    fn increment(&mut self, flag: Exec, time: f64) -> Result<()> {
        self.on(flag).try_for_each(|m| m.increment(time))
    }

    fn finish(&mut self, flag: Exec, deep: bool) -> Result<()> {
        self.on(flag).try_for_each(|m| m.finish(deep))
    }

    fn largest_step(&mut self, flag: Exec) -> Result<f64> {
        let mut least = f64::MAX;
        for m in self.on(flag) {
            least = least.min(m.largest_step()?);
        }
        Ok(least)
    }

    fn finalize(&mut self) -> Result<()> {
        for m in &mut self.apps {
            // an application that was solved as a whole has done this already
            if matches!(m.kind, Kind::Together(_)) {
                m.apps.iter_mut().try_for_each(|a| a.problem.finalize())?;
            }
        }
        Ok(())
    }

    fn parent_moved(&mut self, parent: &Problem) {
        for m in self.apps.iter_mut().filter(|m| m.set.output_in_position) {
            for (a, at) in m.apps.iter_mut().zip(&m.set.positions) {
                a.problem.place_outputs(plus(parent.output_position, *at));
            }
        }
    }

    fn follow(&mut self, before: &dyn Family) {
        let Some(old) = before.as_any().downcast_ref::<Self>() else {
            return;
        };
        for (m, o) in self.apps.iter_mut().zip(&old.apps) {
            for (a, b) in m.apps.iter_mut().zip(&o.apps) {
                a.problem.follow_outputs(&b.problem);
            }
        }
    }

    fn as_any(&self) -> &dyn Any {
        self
    }

    fn store(&self, to: &mut Store) -> Result<()> {
        for m in &self.apps {
            m.store(to)?;
        }
        for t in &self.transfers {
            let found = t.exchange.found();
            if !found.is_empty() {
                to.put_ints(format!("transfers/{}", t.name), found);
            }
        }
        Ok(())
    }

    fn load(&mut self, from: &Store, recover: bool) -> Result<()> {
        for t in &mut self.transfers {
            let key = format!("transfers/{}", t.name);
            if from.has(&key) {
                t.exchange.recall(from.ints(&key)?);
            }
        }
        (self.apps.iter_mut()).try_for_each(|m| m.load(from, recover))
    }

    fn remeshes(&self) -> bool {
        (self.apps.iter().flat_map(|m| &m.apps)).any(|a| a.problem.remeshes())
    }

    fn snapshot(&self) -> Box<dyn Any> {
        let of = |m: &MultiApp| m.apps.iter().map(|a| a.problem.backup()).collect();
        Box::new(Snapshot(
            self.apps.iter().map(|m| (of(m), m.first)).collect(),
        ))
    }

    fn revert(&mut self, to: &dyn Any) {
        let Some(Snapshot(all)) = to.downcast_ref() else {
            return;
        };
        for (m, (of, first)) in self.apps.iter_mut().zip(all) {
            m.first = *first;
            for (a, b) in m.apps.iter_mut().zip(of) {
                a.problem.restore(b);
            }
        }
    }
}

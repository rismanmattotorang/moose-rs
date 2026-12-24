// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Choice of the time step size, following `TimeStepper.C` and the classes derived from it.

use mrs_core::{Error, Result};
use mrs_objects::{Ctx, FunctionRef};

/// What a rule may look at.
#[derive(Clone, Copy)]
pub(crate) struct Now<'a> {
    pub ctx: Ctx<'a>,
    /// Time reached so far.
    pub time: f64,
    /// Size of the last step tried, and of the one before.
    pub dt: f64,
    pub dt_old: f64,
    /// Size the rule asked for before it was limited.
    pub asked: f64,
    /// The last step was shortened to hit a time of the output.
    pub at_sync: bool,
    /// Nonlinear and linear iterations of the last step.
    pub its: (usize, usize),
    pub min: f64,
    pub end: f64,
    pub tolerance: f64,
}

#[derive(Clone)]
pub enum Rule {
    Constant {
        dt: f64,
        growth: f64,
    },
    Function {
        f: FunctionRef,
        min: f64,
    },
    /// Constant steps of the logarithm of time.
    Logarithmic {
        factor: f64,
        first: f64,
        growth: f64,
    },
    Postprocessor {
        slot: usize,
        first: Option<f64>,
        scale: f64,
        offset: f64,
    },
    Sequence(Sequence),
    Adaptive(Box<Adaptive>),
    Smallest(Box<Smallest>),
}

impl Rule {
    /// Tells the rules apart in a checkpoint.
    fn kind(&self) -> f64 {
        match self {
            Self::Constant { .. } => 0.0,
            Self::Function { .. } => 1.0,
            Self::Logarithmic { .. } => 2.0,
            Self::Postprocessor { .. } => 3.0,
            Self::Sequence(_) => 4.0,
            Self::Adaptive(_) => 5.0,
            Self::Smallest(_) => 6.0,
        }
    }
}

/// `TimeSequenceStepper` and those that read the times from a file.
#[derive(Clone)]
pub struct Sequence {
    pub times: Vec<f64>,
    pub keep_last_dt: bool,
    /// The last time ends the run.
    pub sets_end: bool,
}

/// `IterationAdaptiveDT`.
#[derive(Clone, Default)]
pub struct Adaptive {
    pub dt: f64,
    /// Target of the nonlinear iterations, and the tolerated deviation.
    pub optimal: Option<(usize, usize)>,
    pub linear_ratio: usize,
    /// Postprocessors that limit the step, by slot.
    pub limits: Vec<usize>,
    pub functions: Vec<FunctionRef>,
    pub max_change: Option<f64>,
    pub every_point: bool,
    pub after_point: Option<f64>,
    /// Prescribed times and step sizes.
    pub table: Vec<(f64, f64)>,
    pub growth: f64,
    pub shrink: f64,
    /// Repeats steps that are larger than the limit divided by this.
    pub reject: Option<f64>,
    pub state: AdaptiveState,
}
#[derive(Clone, Default)]
pub struct AdaptiveState {
    dt_old: f64,
    /// Times of the table that lie ahead.
    ahead: Vec<f64>,
    at_table: bool,
    at_sync: bool,
    at_point: bool,
    cut: bool,
    its: (usize, usize),
    rejected: Option<f64>,
}

/// The smallest of several rules (`CompositionDT`).
#[derive(Clone)]
pub struct Smallest {
    pub first: Option<f64>,
    /// Rules, and whether they are lower bounds.
    pub of: Vec<(Stepper, bool)>,
    /// The rule that decided the present step.
    pub used: Option<usize>,
}

#[derive(Clone)]
pub struct Stepper {
    pub rule: Rule,
    /// Factor after a failed solve.
    pub cutback: f64,
    /// Last size asked for.
    pub current: f64,
}

impl Stepper {
    pub fn new(rule: Rule) -> Self {
        Self {
            rule,
            cutback: 0.5,
            current: 1.0,
        }
    }

    /// Prepares the run; may change its end.
    /// `start` is that of the input, `time` where this run begins.
    pub(crate) fn init(
        &mut self,
        start: f64,
        time: f64,
        end: &mut f64,
        tolerance: f64,
    ) -> Result<()> {
        match &mut self.rule {
            Rule::Sequence(s) => s.init(start, end),
            Rule::Adaptive(a) => a.init(time, tolerance),
            Rule::Smallest(m) => {
                (m.of.iter_mut()).try_for_each(|(s, _)| s.init(start, time, end, tolerance))
            }
            _ => Ok(()),
        }
    }

    /// End of a run that stops half way, for tests of checkpoints.
    pub(crate) fn half(&self, start: f64, end: f64) -> f64 {
        match &self.rule {
            Rule::Sequence(s) if !s.times.is_empty() => s.times[(s.times.len() - 1) / 2],
            _ => (start + end) / 2.0,
        }
    }

    /// What the rule remembers between steps, for a checkpoint.
    pub(crate) fn memory(&self, out: &mut Vec<f64>) {
        out.extend([self.rule.kind(), self.current]);
        match &self.rule {
            Rule::Sequence(s) => {
                out.push(s.times.len() as f64);
                out.extend(&s.times);
            }
            Rule::Adaptive(a) => {
                let s = &a.state;
                let flags = [s.at_table, s.at_sync, s.at_point, s.cut];
                out.push(s.dt_old);
                out.extend(flags.map(|b| f64::from(u8::from(b))));
                out.extend([s.its.0 as f64, s.its.1 as f64]);
                out.push(s.rejected.unwrap_or(f64::NAN));
                out.push(s.ahead.len() as f64);
                out.extend(&s.ahead);
            }
            Rule::Smallest(m) => {
                out.push(m.used.map_or(-1.0, |u| u as f64));
                m.of.iter().for_each(|(s, _)| s.memory(out));
            }
            _ => {}
        }
    }

    /// Takes back what [`Self::memory`] gave. A run that starts from the `time` of a checkpoint
    /// may use another rule, which then starts afresh; one that recovers may not.
    pub(crate) fn recall(
        &mut self,
        from: &[f64],
        restart: Option<f64>,
        tolerance: f64,
    ) -> Result<()> {
        match self.take_back(&mut from.iter(), restart, tolerance)? {
            None if restart.is_none() => Err(Error::input(
                "The time stepper is another one than in the checkpoint",
            )),
            _ => Ok(()),
        }
    }

    fn take_back(
        &mut self,
        from: &mut std::slice::Iter<f64>,
        restart: Option<f64>,
        tolerance: f64,
    ) -> Result<Option<()>> {
        if from.next() != Some(&self.rule.kind()) {
            return Ok(None);
        }
        macro_rules! next {
            () => {
                match from.next() {
                    Some(x) => *x,
                    None => return Ok(None),
                }
            };
        }
        self.current = next!();
        match &mut self.rule {
            Rule::Sequence(s) => {
                let n = next!() as usize;
                let then: Vec<f64> = from.by_ref().take(n).copied().collect();
                if let Some(time) = restart {
                    s.check_past(&then, time, tolerance)?;
                }
            }
            Rule::Adaptive(a) => {
                let s = &mut a.state;
                s.dt_old = next!();
                for b in [&mut s.at_table, &mut s.at_sync, &mut s.at_point, &mut s.cut] {
                    *b = next!() != 0.0;
                }
                s.its = (next!() as usize, next!() as usize);
                s.rejected = Some(next!()).filter(|r| !r.is_nan());
                let n = next!() as usize;
                let ahead: Vec<f64> = from.by_ref().take(n).copied().collect();
                // the table of a restarted run may be another
                if restart.is_none() {
                    s.ahead = ahead;
                }
            }
            Rule::Smallest(m) => {
                let used = next!();
                m.used = Some(used as usize).filter(|&u| used >= 0.0 && u < m.of.len());
                for (s, _) in &mut m.of {
                    if s.take_back(from, restart, tolerance)?.is_none() {
                        return Ok(None);
                    }
                }
            }
            _ => {}
        }
        Ok(Some(()))
    }

    /// The next size, before limits.
    pub(crate) fn compute(&mut self, now: &Now, converged: bool) -> Result<f64> {
        let step = now.ctx.step;
        self.current = if !converged {
            if now.dt <= now.min {
                return Err(Error::solve(
                    "Solve failed and timestep already at or below dtmin, cannot continue!",
                ));
            }
            if let Rule::Adaptive(a) = &mut self.rule {
                a.state.cut = true;
            }
            (self.cutback * now.dt).max(now.min)
        } else {
            let last = self.current;
            match &mut self.rule {
                Rule::Constant { dt, .. } if step < 2 => *dt,
                Rule::Constant { dt, growth } => dt.min(*growth * last),
                Rule::Function { f, min } => {
                    let v = f.value(&now.ctx, &[0.0; 3]);
                    let knot = (f.knots().iter().copied())
                        .find(|&k| k > now.time && k - now.time >= 1e-10);
                    let cut = |k: f64| if now.time + v >= k { k - now.time } else { v };
                    knot.map_or(v, cut).max(*min)
                }
                Rule::Logarithmic { first, .. } if step < 2 => *first,
                Rule::Logarithmic { factor, growth, .. } => {
                    (now.time * *factor - now.time).min(*growth * last)
                }
                Rule::Postprocessor {
                    first: Some(dt), ..
                } if step < 2 => *dt,
                Rule::Postprocessor {
                    slot,
                    scale,
                    offset,
                    ..
                } => *scale * now.ctx.pps[*slot] + *offset,
                Rule::Sequence(s) => s.compute(now),
                Rule::Adaptive(a) if step < 2 => a.first(now),
                Rule::Adaptive(a) => a.compute(now),
                Rule::Smallest(m) => match m.first {
                    Some(dt) if step < 2 => dt,
                    _ => m.compute(now)?,
                },
            }
        };
        if self.current < -1e-6 {
            return Err(Error::solve(format!(
                "Negative time step detected :{:.6} Investigate the TimeStepper to resolve this error",
                self.current
            )));
        }
        Ok(self.current)
    }

    /// Limits beyond those of the executioner.
    pub(crate) fn constrain(&mut self, now: &Now, dt: f64) -> Result<f64> {
        match &mut self.rule {
            Rule::Adaptive(a) => a.constrain(now, dt),
            Rule::Smallest(m) => (m.of.iter_mut()).try_fold(dt, |dt, (s, _)| s.constrain(now, dt)),
            _ => Ok(dt),
        }
    }

    /// Whether a converged step has to be repeated with a smaller size.
    pub(crate) fn rejects(&mut self, now: &Now) -> Result<bool> {
        match &mut self.rule {
            Rule::Adaptive(a) => a.rejects(now),
            Rule::Smallest(m) => match m.used {
                Some(i) => m.of[i].0.rejects(now),
                None => Ok(false),
            },
            _ => Ok(false),
        }
    }

    /// Notes an accepted step; `now.time` is its end.
    pub(crate) fn accept(&mut self, now: &Now) {
        match &mut self.rule {
            Rule::Adaptive(a) => a.accept(now),
            Rule::Smallest(m) => m.of.iter_mut().for_each(|(s, _)| s.accept(now)),
            _ => {}
        }
    }
}

impl Sequence {
    /// Fails unless the times ascend.
    pub fn check(&self) -> Result<()> {
        if self.times.windows(2).all(|w| w[0] < w[1]) {
            Ok(())
        } else {
            Err(Error::input(
                "Time points must be in strictly ascending order.",
            ))
        }
    }
    fn init(&mut self, start: f64, end: &mut f64) -> Result<()> {
        self.check()?;
        let stop = *end;
        self.times.retain(|&t| t > start && t <= stop);
        self.times.insert(0, start);
        if self.sets_end {
            *end = self.times[self.times.len() - 1];
        } else {
            self.times.push(stop);
        }
        Ok(())
    }
    /// The times up to `time` must be those of the run that wrote the checkpoint.
    fn check_past(&self, then: &[f64], time: f64, tolerance: f64) -> Result<()> {
        let same = |a: f64, b: f64| (a - b).abs() <= 1e-12;
        let (Some(&a), Some(&b)) = (self.times.first(), then.first()) else {
            return Ok(());
        };
        if !same(a, b) {
            return Err(Error::input(
                "Timesequencestepper does not allow the start time to be modified.",
            ));
        }
        let past = |v: &[f64]| v.iter().take_while(|&&t| t - time <= tolerance).count();
        let (n, m) = (past(&self.times), past(then));
        let must = "The timesequence provided in the restart file must be identical to the one in the old file through the restart time, but";
        if n != m {
            return Err(Error::input(format!(
                "{must} it contains {n} completed value(s) instead of {m}."
            )));
        }
        match (0..n).find(|&i| !same(self.times[i], then[i])) {
            Some(i) => Err(Error::input(format!(
                "{must} entry {} is {} in the restart input and {} in the restarted input.",
                i + 1,
                self.times[i],
                then[i]
            ))),
            None => Ok(()),
        }
    }
    /// First time later than `time`.
    fn next(&self, time: f64, tolerance: f64) -> Option<usize> {
        (0..self.times.len()).find(|&i| self.times[i] - time > tolerance)
    }
    fn compute(&self, now: &Now) -> f64 {
        let t = &self.times;
        let Some(i) = self.next(now.time, now.tolerance) else {
            return now.end - now.time;
        };
        // the last entry is the end of the run
        let last = t.len().saturating_sub(2);
        if self.keep_last_dt && i > last && last > 0 {
            return t[last] - t[last - 1];
        }
        t[i] - now.time
    }
}

impl Smallest {
    fn compute(&mut self, now: &Now) -> Result<f64> {
        if self.of.is_empty() {
            return Err(Error::solve(
                "No TimeStepper(s) are currently active to compute a timestep",
            ));
        }
        let (mut least, mut bound): (Option<(f64, usize)>, Option<(f64, usize)>) = (None, None);
        for (i, (s, lower)) in self.of.iter_mut().enumerate() {
            if matches!(s.rule, Rule::Sequence(_)) {
                continue;
            }
            let dt = s.compute(now, true)?;
            if *lower {
                if bound.is_none_or(|b| dt > b.0) {
                    bound = Some((dt, i));
                }
            } else if least.is_none_or(|b| dt < b.0) {
                least = Some((dt, i));
            }
        }
        let (a, b) = (least.map_or(0.0, |x| x.0), bound.map_or(0.0, |x| x.0));
        let (mut dt, used) = if a > b { (a, least) } else { (b, bound) };
        self.used = used.map(|x| x.1);
        // times to hit
        let hits = self.of.iter().enumerate().filter_map(|(i, (s, _))| {
            let Rule::Sequence(s) = &s.rule else {
                return None;
            };
            Some((s.times[s.next(now.time, now.min)?], i))
        });
        if let Some((t, i)) = hits.min_by(|a, b| a.0.total_cmp(&b.0))
            && t - now.time < dt
        {
            dt = t - now.time;
            self.used = Some(i);
        }
        Ok(dt)
    }
}

/// Linear interpolation, constant outside.
fn interpolate(table: &[(f64, f64)], t: f64) -> f64 {
    let i = table.partition_point(|p| p.0 < t);
    if i == 0 {
        return table[0].1;
    }
    if i == table.len() {
        return table[i - 1].1;
    }
    let ((a, y), (b, z)) = (table[i - 1], table[i]);
    y + (z - y) * (t - a) / (b - a)
}

impl Adaptive {
    fn init(&mut self, start: f64, tolerance: f64) -> Result<()> {
        if self.functions.iter().any(|f| f.knots().is_empty()) {
            return Err(Error::input(
                "timestep_limiting_function must be a PiecewiseBase function",
            ));
        }
        let ahead = self.table.iter().map(|p| p.0);
        self.state = AdaptiveState {
            ahead: ahead.filter(|&t| start + tolerance < t).collect(),
            ..AdaptiveState::default()
        };
        Ok(())
    }
    fn first(&self, now: &Now) -> f64 {
        if self.state.at_table {
            interpolate(&self.table, now.time)
        } else {
            self.dt
        }
    }
    fn compute(&mut self, now: &Now) -> f64 {
        let old = self.state.dt_old;
        if std::mem::take(&mut self.state.cut) {
            // no growth right after a failure
            return match self.optimal {
                Some(_) => self.by_iterations(old, false),
                None => old,
            };
        }
        if self.state.at_table {
            self.state.at_sync = false;
            return interpolate(&self.table, now.time);
        }
        if std::mem::take(&mut self.state.at_sync) {
            return self.after_point.unwrap_or(now.asked);
        }
        if self.optimal.is_some() {
            return self.by_iterations(old, true);
        }
        if self.table.is_empty() {
            return old * self.growth;
        }
        interpolate(&self.table, now.time).min(old * self.growth)
    }
    fn by_iterations(&self, dt: f64, may_grow: bool) -> f64 {
        let Some((best, window)) = self.optimal else {
            return dt;
        };
        let (few, many) = (best.saturating_sub(window), best + window);
        let (nonlinear, linear) = self.state.its;
        let r = self.linear_ratio;
        if may_grow && nonlinear < few && linear < r * few {
            dt * self.growth
        } else if nonlinear > many || linear > r * many {
            dt * self.shrink
        } else {
            dt
        }
    }
    fn by_postprocessor(&self, now: &Now, dt: f64) -> Result<f64> {
        let limit = (self.limits.iter())
            .map(|&s| now.ctx.pps[s])
            .fold(f64::INFINITY, f64::min);
        if now.ctx.step < 2 || dt <= limit {
            return Ok(dt);
        }
        if limit < 0.0 {
            println!("*** Warning ***\nNegative timestep limiting postprocessor: {limit}\n");
        }
        Ok(now.min.max(limit))
    }
    fn constrain(&mut self, now: &Now, dt: f64) -> Result<f64> {
        let dt = match self.state.rejected.take() {
            Some(dt) => dt,
            None => self.by_postprocessor(now, dt)?,
        };
        let dt = self.by_function(now, dt);
        Ok(match self.state.ahead.first() {
            Some(&t) if now.time + dt + now.tolerance >= t => t - now.time,
            _ => dt,
        })
    }
    fn by_function(&mut self, now: &Now, mut dt: f64) -> f64 {
        let (time, tol) = (now.time, now.tolerance);
        let mut restricted = f64::INFINITY;
        for f in &self.functions {
            let at = |t: f64| f.value(&Ctx { t, ..now.ctx }, &[0.0; 3]);
            let Some(most) = self.max_change else { break };
            let here = at(time);
            if f.is_linear_table() {
                for &t in f.knots().iter().skip(1).filter(|&&t| t + tol > time) {
                    let change = (at(t) - here).abs();
                    if change > most {
                        restricted = restricted.min(most / change * (t - time));
                        break;
                    }
                    if t > time + dt {
                        break;
                    }
                }
            } else {
                while (at(time + dt) - here).abs() > most && dt > f64::MIN_POSITIVE {
                    dt /= 2.0;
                }
            }
        }
        if restricted < dt {
            dt = now.min.max(restricted);
        }
        self.state.at_point = false;
        if self.every_point {
            let mut knots: Vec<f64> = (self.functions.iter())
                .flat_map(|f| f.knots().iter().copied())
                .collect();
            knots.sort_unstable_by(f64::total_cmp);
            knots.dedup();
            let next = knots.windows(2).find(|w| time >= w[0] && time < w[1]);
            if let Some(w) = next
                && dt > w[1] - time - tol
            {
                dt = w[1] - time;
                self.state.at_point = true;
            }
        }
        dt
    }
    fn rejects(&mut self, now: &Now) -> Result<bool> {
        let Some(threshold) = self.reject else {
            return Ok(false);
        };
        if now.dt == now.min || now.ctx.step < 2 {
            return Ok(false);
        }
        let limit = self.by_postprocessor(now, now.dt)?;
        if limit != 0.0 && limit < now.dt * threshold {
            self.state.rejected = Some(limit);
            return Ok(true);
        }
        Ok(false)
    }
    fn accept(&mut self, now: &Now) {
        let s = &mut self.state;
        s.at_table = false;
        while let Some(&t) = s.ahead.first()
            && now.time + now.tolerance >= t
        {
            s.at_table |= (now.time - t).abs() <= now.tolerance;
            s.ahead.remove(0);
        }
        s.its = now.its;
        if (s.at_point || now.at_sync) && now.dt + now.tolerance < now.asked {
            s.dt_old = now.dt_old;
            s.at_sync = true;
        } else {
            s.dt_old = now.dt;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_sequence_keeps_its_times_and_ends_the_run() {
        let mut s = Sequence {
            times: vec![0.5, 1.0, 3.0, 9.0],
            keep_last_dt: false,
            sets_end: false,
        };
        let mut end = 4.0;
        s.init(0.5, &mut end).expect("ascending times");
        assert_eq!(s.times, [0.5, 1.0, 3.0, 4.0]);
        assert_eq!(s.next(1.0, 1e-12), Some(2));
        let mut t = Sequence {
            times: vec![1.0, 2.0],
            keep_last_dt: false,
            sets_end: true,
        };
        t.init(0.0, &mut end).expect("ascending times");
        assert_eq!(end, 2.0);
        t.times = vec![1.0, 1.0];
        assert!(t.check().is_err());
    }

    #[test]
    fn iterations_change_the_step() {
        let mut a = Adaptive {
            optimal: Some((5, 1)),
            linear_ratio: 25,
            growth: 2.0,
            shrink: 0.25,
            ..Adaptive::default()
        };
        for (its, dt) in [
            ((3, 3), 2.0),
            ((5, 5), 1.0),
            ((7, 7), 0.25),
            ((3, 200), 0.25),
        ] {
            a.state.its = its;
            assert_eq!(a.by_iterations(1.0, true), dt, "{its:?}");
        }
        a.state.its = (3, 3);
        assert_eq!(a.by_iterations(1.0, false), 1.0);
    }
}

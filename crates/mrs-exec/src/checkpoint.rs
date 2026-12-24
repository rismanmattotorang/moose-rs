// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Checkpoints, following `Checkpoint.C`, and the ways to go on from one: *recovering*
//! continues an interrupted run as if nothing had happened, *restarting* takes the solution as
//! the start of another problem.
//!
//! Files have the names and the arrangement of MOOSE, with content of our own
//! ([`mrs_io::Store`]); neither program reads the checkpoints of the other.

use crate::{Exec, Output, Problem};
use mrs_core::{Error, Result};
use mrs_dof::DofMap;
use mrs_io::Store;
use mrs_mesh::Mesh;
use mrs_objects::{Coupled, Held, Postprocessor, Reported};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::time::Instant;

/// The checkpoint a run goes on from.
#[derive(Clone, Debug)]
pub struct Origin {
    /// Path up to the number, such as `out_cp/0005`.
    pub base: PathBuf,
    /// Continues the run; otherwise its solution starts another one.
    pub recover: bool,
}

/// A material property whose earlier values are kept.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Remembered {
    pub name: String,
    /// Steps that the objects look back.
    pub states: usize,
    /// Its type in MOOSE.
    pub kind: String,
    /// The materials that declare it, with class and name.
    pub by: Vec<String>,
}
impl Remembered {
    fn list(text: &str) -> Option<Vec<Self>> {
        let all: Vec<(String, usize, String, Vec<String>)> = serde_json::from_str(text).ok()?;
        let one = |(name, states, kind, by)| Self {
            name,
            states,
            kind,
            by,
        };
        Some(all.into_iter().map(one).collect())
    }
}

/// Compares the properties of a checkpoint with those of the run that starts from it, as
/// `dataLoad` of `MaterialPropertyStorage` does.
fn check_properties(from: &[Remembered], to: &[Remembered]) -> Result<()> {
    let of = |all: &[Remembered], material: &str| -> Vec<String> {
        let mut names: Vec<String> = (all.iter())
            .filter(|p| p.by.iter().any(|b| b == material))
            .map(|p| p.name.clone())
            .collect();
        names.sort();
        names
    };
    let list = |names: &[String]| -> String { names.iter().map(|n| format!(" - {n}\n")).collect() };
    let mut materials: Vec<&String> = to.iter().flat_map(|p| &p.by).collect();
    materials.sort();
    materials.dedup();
    for m in materials {
        let (old, new) = (of(from, m), of(to, m));
        if !old.is_empty() && old != new {
            return Err(Error::input(format!(
                "The stateful material properties in {m} that are being restarted do not match the stored properties in the same material object from the checkpoint.\n\nCheckpointed stateful properties:\n{}\nCurrent stateful properties:\n{}",
                list(&old),
                list(&new)
            )));
        }
    }
    for old in from {
        let Some(new) = to.iter().find(|p| p.name == old.name) else {
            continue;
        };
        if let Some(m) = new.by.iter().find(|m| !old.by.contains(m)) {
            return Err(Error::input(format!(
                "The stateful material property '{}' was declared in {m} but was not declared in that object on checkpoint.\n\nThis is not currently supported due to ambiguity.",
                old.name
            )));
        }
        if old.kind != new.kind {
            return Err(Error::input(format!(
                "The type for the restarted stateful material property '{}' does not match",
                old.name
            )));
        }
        if old.states != new.states {
            return Err(Error::input(format!(
                "The number of states for the restarted stateful material property '{}' do not match.\n\nCheckpointed states: {}\nCurrent states: {}",
                old.name, old.states, new.states
            )));
        }
    }
    Ok(())
}

/// State of the time loop between two steps.
#[derive(Clone, Debug, Default)]
pub(crate) struct Clock {
    pub start: f64,
    pub time: f64,
    /// Beginning of the last step.
    pub time_old: f64,
    pub dt: f64,
    pub dt_old: f64,
    pub asked: f64,
    pub at_sync: bool,
    /// A steady state was found.
    pub steady: bool,
    pub stepper: Vec<f64>,
}

/// What the `Checkpoint` output needs.
#[derive(Clone, Debug)]
pub struct Keep {
    /// Checkpoints to keep.
    pub files: usize,
    pub suffix: String,
    /// Seconds between two checkpoints, whatever the steps.
    pub wall: f64,
    since: Instant,
    written: Vec<PathBuf>,
}
impl Keep {
    pub fn new(files: usize, suffix: String, wall: f64) -> Self {
        Self {
            files,
            suffix,
            wall,
            since: Instant::now(),
            written: Vec::new(),
        }
    }
    pub(crate) fn is_time(&self) -> bool {
        self.since.elapsed().as_secs_f64() >= self.wall
    }
}

fn ending(base: &Path, end: &str) -> PathBuf {
    let mut p = base.as_os_str().to_owned();
    p.push(end);
    p.into()
}
/// Files of a checkpoint. The one that completes it comes last.
fn files(base: &Path) -> [PathBuf; 6] {
    [
        "-mesh.cpa.gz/1/split-1-0.gz",
        "-mesh.cpa.gz/1/header.gz",
        "-mesh.cpa.gz/meta_data_mesh.rd/data",
        "-mesh.cpa.gz/meta_data_mesh.rd/header",
        "-restart-0.rd/data",
        "-restart-0.rd/header",
    ]
    .map(|e| ending(base, e))
}

/// The newest complete checkpoint in a directory, as path up to its number.
pub fn latest(dir: &Path) -> Option<PathBuf> {
    let mut best: Option<((u64, u64), PathBuf)> = None;
    for f in std::fs::read_dir(dir).ok()?.flatten() {
        let name = f.file_name().to_string_lossy().into_owned();
        let Some(number) = name.strip_suffix("-restart-0.rd") else {
            continue;
        };
        let Ok(n) = number.parse::<u64>() else {
            continue;
        };
        let base = dir.join(number);
        if !files(&base)[4..].iter().all(|f| f.is_file()) {
            continue;
        }
        let time = (f.metadata().and_then(|m| m.modified()).ok())
            .and_then(|t| t.duration_since(std::time::UNIX_EPOCH).ok())
            .map_or(0, |t| t.as_secs());
        if best.as_ref().is_none_or(|b| (time, n) > b.0) {
            best = Some(((time, n), base));
        }
    }
    best.map(|b| b.1)
}

/// Replaces `LATEST` at the end of a path by the newest checkpoint of the directory.
pub fn resolve(base: &Path, purpose: &str) -> Result<PathBuf> {
    if base.file_name().is_none_or(|n| n != "LATEST") {
        return Ok(base.to_path_buf());
    }
    let dir = base.parent().unwrap_or(Path::new(""));
    let dir = if dir.as_os_str().is_empty() {
        Path::new(".")
    } else {
        dir
    };
    latest(dir).ok_or_else(|| {
        let mut found: Vec<String> = (std::fs::read_dir(dir).into_iter().flatten().flatten())
            .map(|f| f.path().display().to_string())
            .collect();
        found.sort();
        if found.is_empty() {
            found.push("(no files found)".into());
        }
        Error::input(format!(
            "Unable to find a suitable {purpose} file: no complete checkpoint ('*.rd' with header and data) exists in directory '{}' (searched because of the 'LATEST' setting in '{}').\nFiles found in that directory: {}",
            dir.display(),
            base.display(),
            found.join(", ")
        ))
    })
}

/// The mesh of a checkpoint.
pub fn read_mesh(base: &Path) -> Result<Mesh> {
    mrs_io::mesh_of(&Store::read(&files(base)[0])?)
}

/// Unknowns of one variable in the order in which the given elements name them.
fn order(map: &DofMap, mesh: &Mesh, var: usize, elems: impl Iterator<Item = usize>) -> Vec<u32> {
    let mut seen = vec![false; map.n_dofs];
    let (mut out, mut own) = (Vec::new(), Vec::new());
    for e in elems {
        own.clear();
        map.elem_dofs(mesh, var, e, &mut own);
        for &d in &own {
            if !std::mem::replace(&mut seen[d as usize], true) {
                out.push(d);
            }
        }
    }
    out
}

/// The element of `now` for every element of the mesh `then`, which has the same nodes and
/// elements, perhaps in another order.
fn same_elements(then: &Mesh, now: &Mesh) -> Result<Vec<usize>> {
    let other = || Error::input("The mesh differs from the mesh of the checkpoint");
    if then.nodes != now.nodes || then.n_elems() != now.n_elems() {
        return Err(other());
    }
    if then.conn == now.conn && then.types == now.types {
        return Ok((0..now.n_elems()).collect());
    }
    let at: HashMap<&[u32], usize> = (0..now.n_elems()).map(|e| (now.elem(e), e)).collect();
    (0..then.n_elems())
        .map(|e| at.get(then.elem(e)).copied().ok_or_else(other))
        .collect()
}

impl Problem {
    /// Names of the variables of a system with their numbers.
    fn variables(&self) -> Vec<(String, bool, usize)> {
        let maps = [self.asm.dofs(), self.asm.aux()];
        let all = maps.iter().enumerate().flat_map(|(s, m)| {
            let of = move |(v, x): (usize, &mrs_dof::VarSpec)| {
                (format!("var/{s}/{}", x.name), s == 1, v)
            };
            m.vars.iter().enumerate().map(of)
        });
        all.collect()
    }

    fn state(&self, outputs: &[Output]) -> Result<Store> {
        let mut s = Store::default();
        let (f, c, mesh) = (&self.fields, &self.present(), self.asm.mesh());
        s.put_reals("time", [f.t, f.t_old, f.dt, f.dudot]);
        s.put_reals(
            "clock",
            [c.start, c.time, c.dt, c.dt_old, c.asked, c.time_old],
        );
        s.put_reals("stepper", &c.stepper[..]);
        let its = [self.nonlinear_its, self.linear_its];
        let counts = [f.step, its[0], its[1], f.failures, f.before];
        s.put_ints("counts", counts.map(|n| n as i64));
        s.put_ints("flags", [c.at_sync.into(), c.steady.into()]);
        for (name, aux, v) in self.variables() {
            let map = [self.asm.dofs(), self.asm.aux()][usize::from(aux)];
            let dofs = order(map, mesh, v, 0..mesh.n_elems());
            let states = match aux {
                false => [&f.u, &f.u_old, &f.u_older, &f.u_dot],
                true => [&f.aux, &f.aux_old, &f.aux_older, &f.aux_dot],
            };
            for (k, x) in states.into_iter().enumerate() {
                let values: Vec<f64> = dofs.iter().map(|&d| x[d as usize]).collect();
                s.put_reals(format!("{name}/{k}"), values);
            }
            s.put_text(format!("{name}/kind"), format!("{:?}", map.vars[v].fe));
        }
        for (i, p) in self.pps.iter().enumerate() {
            let at = |v: &[f64]| v.get(i).copied().unwrap_or_default();
            let [a, b] = f.memory[i];
            let all = [&f.pps, &f.pps_old, &f.pps_older, &f.pps_initial].map(|v| at(v));
            s.put_reals(format!("pps/{}", p.name), [&all[..], &[a, b]].concat());
            let (h, name) = (&f.held[i], format!("held/{}", p.name));
            for (n, (column, v)) in h.columns.iter().enumerate() {
                s.put_text(format!("{name}/{n}/name"), column);
                s.put_reals(format!("{name}/{n}/values"), &v[..]);
            }
            let (step, flag) = h.last.map_or((-1, 0), |l| (l.0 as i64, l.1.into()));
            let has = i64::from(h.spatial.is_some());
            let head = [h.columns.len() as i64, has, step, flag];
            s.put_ints(format!("{name}/head"), head);
            if let Some(p) = &h.places {
                s.put_reals(format!("{name}/places"), p.all.as_flattened());
                if let Some(first) = &p.first {
                    s.put_reals(format!("{name}/places/first"), first.as_flattened());
                }
            }
            s.put_ints(format!("{name}/added"), h.added.iter().map(|&a| a as i64));
            let reported: Vec<_> = (h.reported.iter())
                .map(|r| serde_json::json!([r.name, r.kind, r.value]))
                .collect();
            s.put_text(
                format!("{name}/reported"),
                serde_json::Value::from(reported).to_string(),
            );
        }
        if let Some(h) = &f.history {
            let all: Vec<_> = (self.remembered.iter())
                .map(|p| serde_json::json!([p.name, p.states, p.kind, p.by]))
                .collect();
            s.put_text("properties", serde_json::Value::from(all).to_string());
            s.put_reals("properties/0", &f.remembered[..]);
            s.put_reals("properties/1", &h.past[0][..]);
            s.put_reals("properties/2", &h.past[1][..]);
        }
        for o in outputs {
            o.store(&mut s)?;
        }
        if let Some(a) = &self.apps {
            a.store(&mut s)?;
        }
        Ok(s)
    }

    /// The state of a sub-application with its mesh, for the checkpoint of the parent.
    pub fn whole_state(&self) -> Result<Store> {
        let mut s = self.state(&self.outputs)?;
        s.nest("mesh/", mrs_io::store_mesh(self.asm.mesh()));
        Ok(s)
    }
    /// A state of [`Self::whole_state`] with which this problem will begin.
    pub fn hand_over(&mut self, state: Store, recover: bool) {
        self.handed = Some((state, recover));
    }
    /// The mesh of this problem, or of one below it, changes during the run.
    pub fn remeshes(&self) -> bool {
        self.adaptivity.is_some() || self.apps.as_ref().is_some_and(|a| a.remeshes())
    }

    /// Writes a checkpoint with the state of all `outputs`, and removes the oldest.
    pub(crate) fn write_checkpoint(&self, outputs: &mut [Output], k: usize) -> Result<()> {
        if self.remeshes() {
            // the state would lack the levels of the mesh
            println!(
                "*** Warning ***\nNo checkpoint is written for a mesh that changes: this is not ported yet\n"
            );
            return Ok(());
        }
        let state = self.state(outputs)?;
        let o = &mut outputs[k];
        let Some(keep) = &mut o.keep else {
            return Ok(());
        };
        let mut dir = o.base.clone().into_os_string();
        dir.push(format!("_{}", keep.suffix));
        let base = Path::new(&dir).join(format!("{:04}", self.fields.step));
        let [split, header, data, about, all, last] = files(&base);
        for f in [&split, &data, &all] {
            let d = f.parent().unwrap_or(Path::new(""));
            std::fs::create_dir_all(d).map_err(|e| {
                Error::io(format!("cannot create directory '{}': {e}", d.display()))
            })?;
        }
        // an older checkpoint of this name is not complete while it is replaced
        let _ = std::fs::remove_file(&last);
        let mesh = self.asm.mesh();
        mrs_io::store_mesh(mesh).write(&split)?;
        let mut sizes = Store::default();
        sizes.put_ints("sizes", [mesh.n_nodes() as i64, mesh.n_elems() as i64]);
        sizes.write(&header)?;
        sizes.write(&data)?;
        sizes.write(&about)?;
        state.write(&all)?;
        let mut what = Store::default();
        what.put_text("program", concat!("moose-rs ", env!("CARGO_PKG_VERSION")));
        what.write(&last)?;
        keep.since = Instant::now();
        keep.written.retain(|w| *w != base);
        keep.written.push(base);
        while keep.written.len() > keep.files {
            let old = keep.written.remove(0);
            let gone = files(&old);
            // what cannot be removed stays; directories go only when they are empty
            gone.iter().rev().for_each(|f| {
                let _ = std::fs::remove_file(f);
            });
            for f in [&gone[0], &gone[2], &gone[4]] {
                for d in f.ancestors().skip(1).take_while(|d| *d != Path::new(&dir)) {
                    let _ = std::fs::remove_dir(d);
                }
            }
        }
        Ok(())
    }

    /// Reads the checkpoint this run goes on from, and checks that its mesh is ours.
    pub(crate) fn saved(&mut self) -> Result<Option<Saved>> {
        if let Some((state, recover)) = self.handed.take() {
            let mesh = mrs_io::mesh_of(&state.nested("mesh/"))?;
            let to = same_elements(&mesh, self.asm.mesh())?;
            return Ok(Some(Saved { recover, state, to }));
        }
        let Some(o) = &self.origin else {
            return Ok(None);
        };
        let state = Store::read(&files(&o.base)[4])?;
        let mesh = read_mesh(&o.base)?;
        let to = same_elements(&mesh, self.asm.mesh())?;
        Ok(Some(Saved {
            recover: o.recover,
            state,
            to,
        }))
    }

    /// Takes over the variables: all their states when recovering, or only the present one of
    /// those that still exist.
    pub(crate) fn load_variables(&mut self, s: &Saved) -> Result<()> {
        for (name, aux, v) in self.variables() {
            if !s.recover && !s.state.has(&format!("{name}/0")) {
                continue;
            }
            let map = [self.asm.dofs(), self.asm.aux()][usize::from(aux)];
            let what = &map.vars[v];
            if s.state.text(&format!("{name}/kind"))? != format!("{:?}", what.fe) {
                return Err(Error::input(format!(
                    "The variable '{}' is of another type than in the checkpoint",
                    what.name
                )));
            }
            let dofs = order(map, self.asm.mesh(), v, s.to.iter().copied());
            let f = &mut self.fields;
            let states = match aux {
                false => [&mut f.u, &mut f.u_old, &mut f.u_older, &mut f.u_dot],
                true => [&mut f.aux, &mut f.aux_old, &mut f.aux_older, &mut f.aux_dot],
            };
            for (k, x) in states.into_iter().enumerate() {
                if k > 0 && !s.recover {
                    break;
                }
                let values = s.state.reals(&format!("{name}/{k}"))?;
                if values.len() != dofs.len() {
                    return Err(Error::input(format!(
                        "The variable '{}' does not live where it does in the checkpoint",
                        what.name
                    )));
                }
                dofs.iter()
                    .zip(values)
                    .for_each(|(&d, &y)| x[d as usize] = y);
            }
        }
        Ok(())
    }

    /// Takes over the results and the memory of postprocessors, user objects and reporters.
    pub(crate) fn load_objects(&mut self, s: &Saved) -> Result<()> {
        for i in self.pp_order.clone() {
            let name = self.pps[i].name.clone();
            let short = || Error::io(format!("the checkpoint has too little about '{name}'"));
            let key = format!("pps/{name}");
            if !s.state.has(&key) {
                if s.recover {
                    s.state.reals(&key)?;
                }
                continue;
            }
            let &[a, b, c, d, m, n] = s.state.reals(&key)? else {
                return Err(short());
            };
            let f = &mut self.fields;
            f.pps_initial.resize(f.pps.len(), 0.0);
            (f.pps[i], f.pps_old[i], f.pps_older[i], f.pps_initial[i]) = (a, b, c, d);
            f.memory[i] = [m, n];
            let key = format!("held/{name}");
            let &[columns, spatial, step, flag] = s.state.ints(&format!("{key}/head"))? else {
                return Err(short());
            };
            let mut held = Held::default();
            if spatial == 1 && s.recover && matches!(self.pps[i].obj, Postprocessor::User(_)) {
                if !self.pps[i].on.has(Exec::TIMESTEP_END) {
                    return Err(Error::not_ported(format!(
                        "recovering with '{name}', which gives values in space but does not run at the end of the steps, is not ported yet"
                    )));
                }
                // what it knows about space follows from the state at the end of the step
                self.run_object(i, Exec::TIMESTEP_END)?;
                held.spatial = self.fields.held[i].spatial.clone();
            }
            for n in 0..columns {
                let column = s.state.text(&format!("{key}/{n}/name"))?;
                let values = s.state.reals(&format!("{key}/{n}/values"))?;
                held.columns.push((column.to_string(), values.to_vec()));
            }
            held.places = self.fields.held[i].places.take();
            let points = |key: String| -> Result<Option<Vec<[f64; 3]>>> {
                if !s.state.has(&key) {
                    return Ok(None);
                }
                Ok(Some(s.state.reals(&key)?.as_chunks().0.to_vec()))
            };
            if let Some(all) = points(format!("{key}/places"))? {
                let places = held.places.get_or_insert_default();
                places.all = all;
                places.first = points(format!("{key}/places/first"))?;
            }
            // another run counts its steps anew
            let last = usize::try_from(step).ok().filter(|_| s.recover);
            held.last = last.map(|s| (s, flag as u16));
            let added = s.state.ints(&format!("{key}/added"))?;
            held.added = added.iter().map(|&a| a.max(0) as usize).collect();
            let text = s.state.text(&format!("{key}/reported"))?;
            let all: Vec<(String, String, serde_json::Value)> =
                serde_json::from_str(text).map_err(|_| short())?;
            let one = |(name, kind, value)| Reported { name, kind, value };
            held.reported = all.into_iter().map(one).collect();
            self.fields.held[i] = held;
        }
        Ok(())
    }

    /// Takes over the remembered material properties.
    pub(crate) fn load_properties(&mut self, s: &Saved) -> Result<()> {
        let Some(h) = &mut self.fields.history else {
            return Ok(());
        };
        if !s.recover && !s.state.has("properties") {
            return Ok(());
        }
        let few = || Error::io("the checkpoint has too few material properties");
        let from = Remembered::list(s.state.text("properties")?).ok_or_else(few)?;
        let to = &self.remembered;
        check_properties(&from, to)?;
        let in_order = s.to.iter().enumerate().all(|(a, &b)| a == b);
        let (n, m) = (from.len(), to.len());
        let points = h.past[0].len() / m.max(1);
        if !in_order || s.state.reals("properties/0")?.len() != points * n {
            return Err(Error::not_ported(
                "going on from a checkpoint with stateful material properties at other points, or with the elements in another order, is not ported yet",
            ));
        }
        if s.recover && from != *to {
            return Err(Error::input(
                "The stateful material properties are not those of the interrupted run",
            ));
        }
        // the place that every property of this run has in the checkpoint
        let place: Vec<Option<usize>> = (to.iter())
            .map(|p| from.iter().position(|q| q.name == p.name))
            .collect();
        self.fields.remembered.resize(points * m, 0.0);
        let [one, two] = &mut h.past;
        for (k, now) in [&mut self.fields.remembered, one, two]
            .into_iter()
            .enumerate()
        {
            let old = s.state.reals(&format!("properties/{k}"))?;
            if old.len() != points * n {
                return Err(few());
            }
            for (i, y) in now.iter_mut().enumerate() {
                if let Some(j) = place[i % m] {
                    *y = old[i / m * n + j];
                }
            }
        }
        Ok(())
    }

    /// Counts the steps of the run that wrote the checkpoint.
    pub(crate) fn load_steps(&mut self, s: &Saved) -> Result<()> {
        let counts = s.state.ints("counts")?;
        let of = |i: usize| counts.get(i).map_or(0, |&n: &i64| n.max(0) as usize);
        self.fields.before = of(0) + of(4);
        Ok(())
    }

    /// Takes over the time, the counters and the outputs of an interrupted run.
    pub(crate) fn load_time(&mut self, s: &Saved) -> Result<()> {
        let short = || Error::io("the checkpoint has no complete time");
        let &[t, t_old, dt, dudot] = s.state.reals("time")? else {
            return Err(short());
        };
        let &[start, time, step_size, dt_old, asked, time_old] = s.state.reals("clock")? else {
            return Err(short());
        };
        let counts = s.state.ints("counts")?.iter().map(|&n| n.max(0) as usize);
        let &[step, nonlinear, linear, failures, before] = &counts.collect::<Vec<_>>()[..] else {
            return Err(short());
        };
        let flags = s.state.ints("flags")?;
        let f = &mut self.fields;
        (f.t, f.t_old, f.dt, f.dudot) = (t, t_old, dt, dudot);
        (f.step, f.failures, f.before) = (step, failures, before);
        (self.nonlinear_its, self.linear_its) = (nonlinear, linear);
        self.clock = Clock {
            start,
            time,
            time_old,
            dt: step_size,
            dt_old,
            asked,
            at_sync: flags.first() == Some(&1),
            steady: flags.get(1) == Some(&1),
            stepper: Vec::new(),
        };
        let mut outputs = std::mem::take(&mut self.outputs);
        let done = outputs.iter_mut().try_for_each(|o| o.load(&s.state));
        self.outputs = outputs;
        done
    }

    /// Values from a file with which variables start, before any initial condition.
    pub(crate) fn load_given(&mut self) {
        for (var, values) in std::mem::take(&mut self.given) {
            let (map, v, x) = match var {
                Coupled::Sol(v) => (self.asm.dofs(), v, &mut self.fields.u),
                Coupled::Aux(v) => (self.asm.aux(), v, &mut self.fields.aux),
                Coupled::Const(_) => continue,
            };
            let mesh = self.asm.mesh();
            if map.vars[v].fe.is_nodal() && !map.vars[v].fe.is_scalar() {
                for (n, &y) in values.iter().enumerate().take(mesh.n_nodes()) {
                    if let Some(d) = map.node_dof(v, n as u32) {
                        x[d] = y;
                    }
                }
            } else {
                let mut own = Vec::new();
                for (e, &y) in values.iter().enumerate().take(mesh.n_elems()) {
                    own.clear();
                    map.elem_dofs(mesh, v, e, &mut own);
                    own.iter().take(1).for_each(|&d| x[d as usize] = y);
                }
            }
        }
    }
}

/// An open checkpoint.
pub(crate) struct Saved {
    pub recover: bool,
    pub state: Store,
    /// Our element for every element of its mesh.
    to: Vec<usize>,
}
impl Saved {
    fn first(&self, name: &str) -> Result<f64> {
        let v = self.state.reals(name)?.first();
        v.copied()
            .ok_or_else(|| Error::io("the checkpoint has no time"))
    }
    /// Time of the checkpoint.
    pub fn time(&self) -> Result<f64> {
        self.first("time")
    }
    /// Start of the run that wrote it.
    pub fn start(&self) -> Result<f64> {
        self.first("clock")
    }
}

impl Output {
    /// Lines that describe a checkpoint output.
    pub(crate) fn describe(&self, keep: &Keep) -> String {
        let mut s = String::from("Checkpoint:\n");
        let mut line = |name: &str, v: String| s += &format!("  {:<25}{v}\n", format!("{name}:"));
        // like a C++ stream with six digits
        let wall = mrs_io::csv::number(keep.wall, 6);
        line("Wall Time Interval", format!("Every {wall} s"));
        line("Checkpoint", format!("Outputs/{}", self.name));
        line("# Checkpoints Kept", keep.files.to_string());
        line("Execute On", self.on.names().join(" "));
        s + "\n"
    }
}

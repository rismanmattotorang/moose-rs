// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Exodus, CSV and console output.

use crate::{Exec, Keep, PpTerm, Problem};
use mrs_core::{Error, Result};
use mrs_dof::DofMap;
use mrs_io::{Exodus, Store, Writer, csv};
use mrs_objects::{Held, Postprocessor, Reported};
use serde_json::{Map, Value, json};
use std::io::Write as _;
use std::path::{Path, PathBuf};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    Exodus,
    Csv,
    /// Table of postprocessors on the terminal.
    Console,
    /// Values of reporters.
    Json,
    /// What can be controlled and what the controls changed, on the terminal.
    Controls,
    /// State from which a run can go on.
    Checkpoint,
    /// Which unknowns belong to which variable and block.
    Dofs,
}

/// One output object.
pub struct Output {
    pub name: String,
    pub format: Format,
    /// Path without extension.
    pub base: PathBuf,
    pub on: Exec,
    /// Steps between outputs, and first and last step and time.
    pub interval: usize,
    pub steps: (usize, usize),
    pub times: (f64, f64),
    /// Least time between outputs.
    pub least_interval: f64,
    /// Times that are always written, and whether only these are.
    pub sync_times: Vec<f64>,
    pub sync_only: bool,
    /// Exodus: keeps only the last state, and shifts the coordinates.
    pub overwrite: bool,
    /// Exodus: every element has its own nodes, and all variables are written at nodes.
    pub discontinuous: bool,
    pub position: [f64; 3],
    /// Exodus: writes the mesh where it is displaced to at the first output.
    pub displaced: bool,
    /// Exodus: number of files so far, if every output goes to a new one.
    pub sequence: Option<u32>,
    /// Files written before those counted by `sequence`.
    earlier: u32,
    /// Exodus: number of coordinates to write, if not chosen by the mesh.
    pub dimension: Option<usize>,
    /// Exodus: writes what is constant in the elements at the nodes too.
    pub elemental_as_nodal: bool,
    /// Exodus: leaves out the variables at nodes, and those in elements.
    pub without: [bool; 2],
    /// Exodus: values on another mesh.
    pub sample: Option<crate::Sample>,
    /// Variables and postprocessors to write (`None` for all) and to leave out.
    pub show: Option<Vec<String>>,
    pub hide: Vec<String>,
    /// Significant digits (CSV).
    pub precision: usize,
    /// JSON: the values to write if not all, a file for every step, and whether postprocessors
    /// and vector postprocessors are written too.
    pub reporters: Option<Vec<String>>,
    pub file_per_step: bool,
    pub as_reporters: [bool; 2],
    json: Map<String, Value>,
    json_steps: Vec<Value>,
    /// Number of files with the unknowns so far.
    dof_files: usize,
    /// Controls: forgets the changes once shown, and lists the enabled objects.
    pub controls: [bool; 2],
    /// Separator, time columns and symbolic links (CSV).
    pub delimiter: String,
    pub time_column: bool,
    /// Rows at the time of the last one, up to a tolerance, are left out; or only those with the
    /// same postprocessors, if `whole_rows`.
    pub row_tolerance: f64,
    pub whole_rows: bool,
    pub time_data: bool,
    pub links: [bool; 2],
    /// Console: rows shown (0 for all), width of the tables, whether it writes to the terminal
    /// and to a file, which variables it names with their residuals (all, or only those above
    /// a multiple of the mean).
    pub max_rows: usize,
    pub clock: TimeStyle,
    pub width: usize,
    pub screen: bool,
    pub to_file: bool,
    pub norms: [bool; 2],
    pub outlier: f64,
    /// Console: describes the mesh and the systems whenever the mesh has changed.
    pub mesh_info: bool,
    pub(crate) log: Option<std::fs::File>,
    /// CSV: every number with an exponent.
    pub scientific: bool,
    /// Tables of a restarted run go on with the rows of the checkpoint.
    pub append: bool,
    /// Writes postprocessors, scalar variables and reporters.
    pub kinds: [bool; 3],
    /// Checkpoint: how many to keep, and how often to write.
    pub keep: Option<Keep>,
    file: Option<ExodusFile>,
    /// Exodus: steps and length of the file to go on with.
    resume: Option<(u32, u64)>,
    rows: Vec<(f64, Vec<f64>)>,
    /// CSV: the rows so far.
    table: Vec<(f64, Vec<Cell>)>,
    scalar_rows: Vec<(f64, Vec<f64>)>,
    /// Times and steps of the vector postprocessor files.
    vector_times: Vec<(f64, usize)>,
    /// Last file of every vector postprocessor, and the prefix of its names.
    files: Vec<(PathBuf, String)>,
    last: Option<(Exec, f64)>,
}

/// How the console shows times (`Console::formatTime`).
#[derive(Clone, Copy, Default)]
pub struct TimeStyle {
    pub unit: TimeUnit,
    /// Significant digits, shown with trailing zeros; 0 for the usual six.
    pub digits: usize,
    pub scientific: bool,
}
#[derive(Clone, Copy, Default)]
pub enum TimeUnit {
    #[default]
    Plain,
    /// Seconds in a unit, and its sign.
    Of(f64, char),
    /// Days, hours, minutes and seconds.
    Split,
}
impl TimeStyle {
    fn number(&self, x: f64) -> String {
        if self.scientific {
            return csv::exponential(x, if self.digits > 0 { self.digits } else { 6 });
        }
        if self.digits == 0 {
            return csv::number(x, 6);
        }
        // `showpoint` keeps the zeros at the end
        let e = csv::exponential(x, self.digits - 1);
        let power: i32 = (e.split_once('e')).map_or(0, |(_, p)| p.parse().unwrap_or(0));
        match usize::try_from(self.digits as i32 - 1 - power) {
            Ok(n) if power >= -4 => match format!("{x:.n$}") {
                s if n == 0 => s + ".",
                s => s,
            },
            _ => e,
        }
    }
    pub fn show(&self, t: f64) -> String {
        match self.unit {
            TimeUnit::Plain => self.number(t),
            TimeUnit::Of(size, sign) => format!("{}{sign}", self.number(t / size)),
            TimeUnit::Split => {
                let sign = if t < 0.0 { "-" } else { "" };
                let t = t.abs();
                let days = (t / 24.0 / 3600.0).floor();
                let hours = (t / 3600.0 - days * 24.0).floor();
                let minutes = (t / 60.0 - days * 24.0 * 60.0 - hours * 60.0).floor();
                let seconds = t - days * 24.0 * 3600.0 - hours * 3600.0 - minutes * 60.0;
                let day = match days != 0.0 {
                    true => format!("{days}d"),
                    false => String::new(),
                };
                if hours == 0.0 && minutes == 0.0 && seconds == 0.0 {
                    return match days != 0.0 {
                        true => sign.to_string() + &day,
                        false => format!("{sign}0s"),
                    };
                }
                let gap = if days != 0.0 { " " } else { "" };
                let zero = if seconds < 10.0 { "0" } else { "" };
                format!(
                    "{sign}{day}{gap}{hours:02}:{minutes:02}:{zero}{}",
                    self.number(seconds)
                )
            }
        }
    }
}

struct ExodusFile {
    writer: Writer,
    nodal: Vec<(bool, usize)>,
    elem: Vec<(bool, usize)>,
    /// Elements of each block in file order.
    blocks: Vec<Vec<u32>>,
    truth: Vec<Vec<bool>>,
    /// Time of the first step.
    start: Option<f64>,
}

impl Output {
    pub fn new(name: &str, format: Format, base: PathBuf) -> Self {
        Self {
            name: name.into(),
            format,
            base,
            on: Exec(Exec::INITIAL.0 | Exec::TIMESTEP_END.0),
            interval: 1,
            steps: (0, usize::MAX),
            times: (f64::NEG_INFINITY, f64::INFINITY),
            least_interval: 0.0,
            sync_times: Vec::new(),
            sync_only: false,
            overwrite: false,
            discontinuous: false,
            position: [0.0; 3],
            displaced: false,
            sequence: None,
            earlier: 0,
            dimension: None,
            elemental_as_nodal: false,
            without: [false; 2],
            sample: None,
            show: None,
            hide: Vec::new(),
            reporters: None,
            file_per_step: false,
            as_reporters: [false; 2],
            json: Map::new(),
            json_steps: Vec::new(),
            dof_files: 0,
            controls: [true; 2],
            precision: 14,
            delimiter: ",".into(),
            time_column: true,
            row_tolerance: 1e-12,
            whole_rows: false,
            time_data: false,
            links: [false; 2],
            max_rows: 15,
            clock: TimeStyle::default(),
            width: 132,
            screen: format == Format::Console,
            to_file: format == Format::Dofs,
            norms: [false, true],
            outlier: 2.0,
            mesh_info: false,
            log: None,
            scientific: false,
            append: false,
            kinds: [true; 3],
            keep: None,
            file: None,
            resume: None,
            rows: Vec::new(),
            table: Vec::new(),
            scalar_rows: Vec::new(),
            vector_times: Vec::new(),
            files: Vec::new(),
            last: None,
        }
    }
    pub(crate) fn is_console(&self) -> bool {
        self.format == Format::Console
    }
    /// `Output::onInterval`.
    fn due(&self, t: f64, step: usize) -> bool {
        const TOL: f64 = 1e-14;
        let soon = (self.last).is_some_and(|(_, l)| t > l && l + self.least_interval > t + TOL);
        (self.times.0..=self.times.1).contains(&t)
            && (self.steps.0..=self.steps.1).contains(&step)
            && step.is_multiple_of(self.interval)
            && !self.sync_only
            && !soon
            || self.sync_times.iter().any(|s| (s - t).abs() < TOL)
    }
    fn shows(&self, name: &str) -> bool {
        self.show
            .as_ref()
            .is_none_or(|s| s.iter().any(|n| n == name))
            && !self.hide.iter().any(|n| n == name)
    }
    fn link_final(&self) -> Result<()> {
        if self.links[1] {
            for (file, prefix) in &self.files {
                link(file, &format!("{prefix}_FINAL.csv"))?;
            }
        }
        Ok(())
    }
    pub fn path(&self) -> PathBuf {
        let mut p = self.base.clone().into_os_string();
        p.push(match self.format {
            Format::Exodus => ".e",
            Format::Json | Format::Dofs => ".json",
            Format::Console => ".txt",
            _ => ".csv",
        });
        let n = self.earlier + self.sequence.unwrap_or(1);
        if n > 1 {
            p.push(format!("-s{n:03}"));
        }
        p.into()
    }
}

/// What an output has written, to take steps back.
#[derive(Clone)]
pub(crate) struct Written {
    rows: Vec<(f64, Vec<f64>)>,
    table: Vec<(f64, Vec<Cell>)>,
    scalar_rows: Vec<(f64, Vec<f64>)>,
    vector_times: Vec<(f64, usize)>,
    json: (Map<String, Value>, Vec<Value>),
    last: Option<(Exec, f64)>,
    steps: u32,
}

impl Output {
    pub(crate) fn written(&self) -> Written {
        Written {
            rows: self.rows.clone(),
            table: self.table.clone(),
            scalar_rows: self.scalar_rows.clone(),
            vector_times: self.vector_times.clone(),
            json: (self.json.clone(), self.json_steps.clone()),
            last: self.last,
            steps: self.file.as_ref().map_or(0, |f| f.writer.next()),
        }
    }
    pub(crate) fn take_back(&mut self, w: &Written) {
        self.rows.clone_from(&w.rows);
        self.table.clone_from(&w.table);
        self.scalar_rows.clone_from(&w.scalar_rows);
        self.vector_times.clone_from(&w.vector_times);
        (self.json, self.json_steps) = w.json.clone();
        self.last = w.last;
        if let Some(f) = &mut self.file {
            f.writer.rewind(w.steps);
        }
    }
    /// Begins again with empty tables and files (`OutputWarehouse::reset`).
    fn clear(&mut self) {
        self.rows.clear();
        self.table.clear();
        self.scalar_rows.clear();
        self.vector_times.clear();
        self.last = None;
        if self.format == Format::Exodus {
            self.file = None;
        }
    }
    /// Whether a row of postprocessors at the time `t` would repeat the last one
    /// (`TableOutput::shouldOutputPostprocessorsRow`).
    fn repeats(&self, t: f64, last: Option<(f64, &[f64])>, now: &[f64]) -> bool {
        let close = |a: f64, b: f64| (a - b).abs() <= self.row_tolerance;
        last.is_some_and(|(before, old)| {
            close(before, t)
                && (!self.whole_rows
                    || old.len() == now.len() && old.iter().zip(now).all(|(a, b)| close(*a, *b)))
        })
    }
    fn files_so_far(&self) -> u32 {
        self.earlier + (self.sequence).unwrap_or(u32::from(self.file.is_some()))
    }
}

/// What a parent problem does with the outputs of a sub-application.
impl Problem {
    pub fn clear_outputs(&mut self) {
        self.outputs.iter_mut().for_each(Output::clear);
    }
    /// Counts the files of the application that this one replaces, also of those below it.
    pub fn follow_outputs(&mut self, before: &Self) {
        if let (Some(new), Some(old)) = (&mut self.apps, &before.apps) {
            new.follow(old.as_ref());
        }
        for o in &mut self.outputs {
            let same = |b: &&Output| b.name == o.name && b.format == o.format;
            if let Some(b) = before.outputs.iter().find(same) {
                o.earlier = b.files_so_far();
            }
        }
    }
    /// Shifts the mesh in the files, which begin anew if there are some already.
    pub fn place_outputs(&mut self, at: [f64; 3]) {
        self.output_position = at;
        for o in self
            .outputs
            .iter_mut()
            .filter(|o| o.format == Format::Exodus)
        {
            o.earlier = o.files_so_far();
            o.position = at;
            o.file = None;
        }
        let _ = self.family(|f, p| {
            f.parent_moved(p);
            Ok(())
        });
    }
    /// The next output of the variables goes to a new file.
    pub(crate) fn mesh_changed(&mut self) -> Result<()> {
        for o in &mut self.outputs {
            if o.sample.is_some() {
                return Err(Error::not_ported(format!(
                    "Outputs/{}: values on another mesh are not ported yet for meshes that change",
                    o.name
                )));
            }
            if o.format == Format::Exodus && o.sequence.is_none() {
                o.earlier = o.files_so_far();
                o.file = None;
            }
        }
        Ok(())
    }
    /// Writes whatever the schedule is.
    pub fn output_now(&mut self) -> Result<()> {
        self.output(Exec::FORCED)
    }
}

type Row<T> = (f64, Vec<T>);
fn put_rows(s: &mut Store, key: &str, rows: &[Row<f64>]) {
    s.put_reals(
        format!("{key}/times"),
        rows.iter().map(|r| r.0).collect::<Vec<_>>(),
    );
    s.put_ints(
        format!("{key}/sizes"),
        rows.iter().map(|r| r.1.len() as i64),
    );
    let all: Vec<f64> = rows.iter().flat_map(|r| r.1.iter().copied()).collect();
    s.put_reals(format!("{key}/values"), all);
}
fn rows_of(s: &Store, key: &str) -> Result<Vec<Row<f64>>> {
    let times = s.reals(&format!("{key}/times"))?;
    let sizes = s.ints(&format!("{key}/sizes"))?;
    let mut rest = s.reals(&format!("{key}/values"))?;
    let mut rows = Vec::new();
    for (&t, &n) in times.iter().zip(sizes) {
        let cut = usize::try_from(n)
            .ok()
            .and_then(|n| rest.split_at_checked(n));
        let (row, after) = cut.ok_or_else(|| Error::io("the checkpoint has incomplete tables"))?;
        rows.push((t, row.to_vec()));
        rest = after;
    }
    Ok(rows)
}

/// The part of a checkpoint that lets an output go on.
impl Output {
    pub(crate) fn store(&self, s: &mut Store) -> Result<()> {
        let key = format!("output/{}", self.name);
        let last = self.last.map(|(e, t)| vec![f64::from(e.0), t]);
        s.put_reals(format!("{key}/last"), last.unwrap_or_default());
        put_rows(s, &format!("{key}/rows"), &self.rows);
        put_rows(s, &format!("{key}/scalars"), &self.scalar_rows);
        // texts have their own list, in which their numbers are the places
        let mut texts: Vec<Value> = Vec::new();
        let mut kinds = Vec::new();
        let table: Vec<Row<f64>> = (self.table.iter())
            .map(|(t, row)| {
                let cell = |c: &Cell| {
                    kinds.push(i64::from(matches!(c, Cell::Text(_))));
                    match c {
                        Cell::Number(x) => *x,
                        Cell::Text(t) => {
                            texts.push(t.clone().into());
                            (texts.len() - 1) as f64
                        }
                    }
                };
                (*t, row.iter().map(cell).collect())
            })
            .collect();
        put_rows(s, &format!("{key}/table"), &table);
        s.put_ints(format!("{key}/table/kinds"), kinds);
        s.put_text(format!("{key}/table/texts"), Value::from(texts).to_string());
        let times = self.vector_times.iter().map(|v| v.0).collect::<Vec<_>>();
        s.put_reals(format!("{key}/vectors"), times);
        let steps = self.vector_times.iter().map(|v| v.1 as i64);
        s.put_ints(format!("{key}/vectors/steps"), steps);
        s.put_text(
            format!("{key}/json"),
            json!([self.json, self.json_steps]).to_string(),
        );
        if let Some(f) = &self.file {
            let (steps, length) = f.writer.extent()?;
            s.put_ints(format!("{key}/file"), [steps.into(), length as i64]);
        }
        if let Some(n) = self.sequence {
            s.put_ints(format!("{key}/number"), [n.into()]);
        }
        Ok(())
    }

    pub(crate) fn load(&mut self, s: &Store) -> Result<()> {
        let key = format!("output/{}", self.name);
        if !s.has(&format!("{key}/last")) {
            return Ok(());
        }
        let short = || {
            Error::io(format!(
                "the checkpoint has too little about output '{key}'"
            ))
        };
        if let &[e, t] = s.reals(&format!("{key}/last"))? {
            self.last = Some((Exec(e as u16), t));
        }
        self.load_tables(s)?;
        let times = s.reals(&format!("{key}/vectors"))?.iter().copied();
        let steps = s.ints(&format!("{key}/vectors/steps"))?.iter();
        self.vector_times = times.zip(steps.map(|&k| k.max(0) as usize)).collect();
        (self.json, self.json_steps) =
            serde_json::from_str(s.text(&format!("{key}/json"))?).map_err(|_| short())?;
        if s.has(&format!("{key}/file")) {
            let &[steps, length] = s.ints(&format!("{key}/file"))? else {
                return Err(short());
            };
            let steps = u32::try_from(steps).map_err(|_| short())?;
            self.resume = Some((steps, length.max(0) as u64));
        }
        if s.has(&format!("{key}/number")) && self.sequence.is_some() {
            let n = s.ints(&format!("{key}/number"))?.first();
            let n = n.and_then(|n| u32::try_from(*n).ok());
            self.sequence = Some(n.ok_or_else(short)?);
        }
        Ok(())
    }

    /// The rows of earlier steps.
    pub(crate) fn load_tables(&mut self, s: &Store) -> Result<()> {
        let key = format!("output/{}", self.name);
        if !s.has(&format!("{key}/last")) {
            return Ok(());
        }
        let short = || {
            Error::io(format!(
                "the checkpoint has too little about output '{key}'"
            ))
        };
        self.rows = rows_of(s, &format!("{key}/rows"))?;
        self.scalar_rows = rows_of(s, &format!("{key}/scalars"))?;
        let texts: Vec<String> =
            serde_json::from_str(s.text(&format!("{key}/table/texts"))?).map_err(|_| short())?;
        let mut kinds = s.ints(&format!("{key}/table/kinds"))?.iter();
        self.table.clear();
        for (t, row) in rows_of(s, &format!("{key}/table"))? {
            let cell = |x: f64| match kinds.next()? {
                0 => Some(Cell::Number(x)),
                _ => texts.get(x as usize).cloned().map(Cell::Text),
            };
            let row = row.into_iter().map(cell).collect::<Option<_>>();
            self.table.push((t, row.ok_or_else(short)?));
        }
        Ok(())
    }
}

impl Problem {
    /// Writes to the outputs scheduled on `flag`.
    pub(crate) fn output(&mut self, flag: Exec) -> Result<()> {
        if crate::muted() {
            self.force_output = false;
            return Ok(());
        }
        let mut outs = std::mem::take(&mut self.outputs);
        let mut result = Ok(());
        // checkpoints come last, since they hold the state of the other outputs
        let mut checkpoints = Vec::new();
        let flag = match std::mem::take(&mut self.force_output) {
            true => Exec::FORCED,
            false => flag,
        };
        let forced = flag == Exec::FORCED;
        self.tell_values(flag);
        let asked = flag == Exec::TIMESTEP_END && self.follow_requests();
        if asked && !outs.iter().any(|o| o.format == Format::Checkpoint) {
            self.say("No checkpoint is written: the input has no checkpoint output.");
        }
        for (k, o) in outs.iter_mut().enumerate() {
            if asked && o.format == Format::Checkpoint {
                checkpoints.push(k);
                continue;
            }
            if self.quiet[usize::from(o.is_console())] && !forced {
                continue;
            }
            let due = flag == Exec::FINAL
                || o.due(self.fields.t, self.fields.step)
                || o.keep.as_ref().is_some_and(Keep::is_time);
            // a final output at a time already written would repeat it
            let again =
                o.last.is_some_and(|(_, t)| t == self.fields.t) && (flag == Exec::FINAL || forced);
            if again && result.is_ok() {
                result = o.link_final();
            }
            if (o.on.has(flag) || forced) && due && !again && result.is_ok() {
                o.last = Some((flag, self.fields.t));
                result = match o.format {
                    Format::Exodus => self.write_exodus(o),
                    Format::Csv => self.write_csv(o).and_then(|()| self.write_vectors(o, flag)),
                    Format::Console => {
                        if flag == Exec::FINAL {
                            self.tell(o, "\nFINAL:\n");
                        }
                        self.write_tables(o, flag);
                        Ok(())
                    }
                    Format::Json => self.write_json(o),
                    Format::Dofs => self.write_dofs(o),
                    Format::Checkpoint => {
                        checkpoints.push(k);
                        Ok(())
                    }
                    Format::Controls => {
                        if let Some(s) = &mut self.steer {
                            println!("{}", s.report(flag, o.controls[0], o.controls[1]));
                        }
                        Ok(())
                    }
                };
            }
        }
        for k in checkpoints {
            result = result.and_then(|()| self.write_checkpoint(&mut outs, k));
        }
        self.outputs = outs;
        result
    }

    /// Slots of the postprocessors an output writes, by name.
    fn pps_of(&self, o: &Output) -> Vec<usize> {
        let mut v: Vec<usize> = (0..self.pps.len())
            .filter(|&i| {
                let p = &self.pps[i];
                !matches!(p.obj, Postprocessor::User(_))
                    && o.kinds[0]
                    && o.shows(&p.name)
                    && (p.outputs.is_empty() || p.outputs.contains(&o.name))
            })
            .collect();
        v.sort_by(|&a, &b| self.pps[a].name.cmp(&self.pps[b].name));
        v
    }

    /// Names and values of the scalar variables an output writes, by name.
    fn scalars_of(&self, o: &Output) -> Vec<(String, f64)> {
        let mut out: Vec<(String, f64)> = (self.maps().into_iter())
            .flat_map(|(m, x)| {
                (m.vars.iter().enumerate())
                    .filter(|(_, s)| o.kinds[1] && s.fe.is_scalar() && o.shows(&s.name))
                    .filter_map(|(v, s)| Some((s.name.clone(), x[m.node_dof(v, 0)?])))
                    .collect::<Vec<_>>()
            })
            .collect();
        out.sort_by(|a, b| a.0.cmp(&b.0));
        out
    }

    /// Postprocessors and scalar variables in one list, by name.
    fn globals(&self, o: &Output) -> (Vec<String>, Vec<f64>) {
        let slots = self.pps_of(o);
        let mut all: Vec<(String, f64)> = (slots.iter())
            .map(|&i| (self.pps[i].name.clone(), self.fields.pps[i]))
            .collect();
        all.extend(self.scalars_of(o));
        all.sort_by(|a, b| a.0.cmp(&b.0));
        all.into_iter().unzip()
    }

    /// The values of the reporters that an output writes, by the names of the reporter and of
    /// the value.
    fn reported(&self, o: &Output) -> Vec<(&PpTerm, &Reported)> {
        let mut all: Vec<(&PpTerm, &Reported)> = (self.pps.iter().zip(&self.fields.held))
            .filter(|(p, _)| o.kinds[2] && p.outputs.is_empty() || p.outputs.contains(&o.name))
            .flat_map(|(p, h)| h.reported.iter().map(move |r| (p, r)))
            .filter(|(p, r)| o.shows(&format!("{}/{}", p.name, r.name)))
            .collect();
        all.sort_by_key(|(p, r)| (&p.name, &r.name));
        all
    }

    /// Follows `JSONOutput::outputReporters`.
    /// `DOFMapOutput`: a file for every output.
    fn write_dofs(&self, o: &mut Output) -> Result<()> {
        let (mesh, map) = (self.asm.mesh(), self.asm.dofs());
        let mut blocks = mesh.subdomain.clone();
        blocks.sort_unstable();
        blocks.dedup();
        let mut vars = Vec::new();
        let mut own = Vec::new();
        for (v, spec) in map.vars.iter().enumerate() {
            let mut subdomains = Vec::new();
            for &b in &blocks {
                let kernels: Vec<String> = (self.physics.kernels.iter())
                    .filter(|k| k.var == v && k.ids.contains(&b))
                    .map(|k| {
                        let class = self.physics.classes.get(&k.name).copied();
                        let (name, class) = (json!(k.name), json!(class.unwrap_or_default()));
                        format!("{{\"name\": {name}, \"type\": {class}}}")
                    })
                    .collect();
                own.clear();
                for e in (0..mesh.n_elems()).filter(|&e| mesh.subdomain[e] == b) {
                    map.elem_dofs(mesh, v, e, &mut own);
                }
                own.sort_unstable();
                own.dedup();
                let dofs: Vec<String> = own.iter().map(u32::to_string).collect();
                subdomains.push(format!(
                    "{{\"id\": {b}, \"kernels\": [{}], \"dofs\": [{}]}}",
                    kernels.join(", "),
                    dofs.join(", ")
                ));
            }
            vars.push(format!(
                "{{\"name\": {}, \"subdomains\": [{}]}}",
                json!(spec.name),
                subdomains.join(", ")
            ));
        }
        let text = format!(
            "{{\"ndof\": {}, \"demangled\": true, \"vars\": [{}]}}",
            map.n_dofs,
            vars.join(", ")
        );
        if o.screen {
            // the outputs are being written, so `say` does not see them
            println!("{text}");
        }
        if o.to_file {
            let n = o.dof_files;
            o.dof_files += 1;
            let path = match n {
                0 => o.path(),
                n => PathBuf::from(format!("{}_{n}.json", o.base.display())),
            };
            std::fs::write(&path, text + "\n\n")
                .map_err(|e| Error::io(format!("{}: {e}", path.display())))?;
        }
        Ok(())
    }

    fn write_json(&self, o: &mut Output) -> Result<()> {
        if o.file_per_step {
            o.json.clear();
            o.json_steps.clear();
        }
        if let Some(list) = &o.reporters {
            let has = |n: &str| {
                let (object, value) = n.rsplit_once('/').unwrap_or((n, "value"));
                (self.pps.iter().zip(&self.fields.held)).any(|(p, h)| {
                    p.name == object
                        && (h.reported.iter().any(|r| r.name == value)
                            || h.column(value).is_some()
                            || !matches!(p.obj, Postprocessor::User(_)) && value == "value")
                })
            };
            if let Some(n) = list.iter().find(|n| !has(n)) {
                return Err(Error::input(format!(
                    "Outputs/{}/reporters: Reporter value '{n}' was not found",
                    o.name
                )));
            }
        }
        // object, its class if it is a reporter, value name, C++ type and value
        let mut all: Vec<(&str, Option<&str>, &str, &str, Value)> = (self.reported(o).into_iter())
            .map(|(p, r)| (&*p.name, p.reporter, &*r.name, &*r.kind, r.value.clone()))
            .collect();
        if o.as_reporters[0] {
            let one = |i: usize| {
                let v = self.fields.pps[i].into();
                (&*self.pps[i].name, None, "value", "double", v)
            };
            all.extend(self.pps_of(o).into_iter().map(one));
        }
        if o.as_reporters[1] {
            for (p, h) in self.vectors_of(o) {
                let one = |c: &'_ (String, Vec<f64>)| c.1.clone().into();
                let columns = h.columns.iter();
                all.extend(columns.map(|c| (&*p.name, None, &*c.0, "std::vector<double>", one(c))));
            }
        }
        let mut step = Map::new();
        for (object, class, value, kind, v) in all {
            if let Some(list) = &o.reporters
                && !list.iter().any(|l| *l == format!("{object}/{value}"))
            {
                continue;
            }
            let about = o.json.entry(object).or_insert_with(|| match class {
                Some(c) => json!({"type": c, "values": {}}),
                None => json!({"values": {}}),
            });
            about["values"][value] = json!({"type": kind});
            step.entry(object).or_insert_with(|| json!({}))[value] = v;
        }
        step.insert("time".into(), self.fields.t.into());
        step.insert("time_step".into(), self.fields.step.into());
        o.json_steps.push(step.into());
        let mut all = json!({
            "app_name": "moose-rs",
            "reporters": o.json,
            "time_steps": o.json_steps,
        });
        // MOOSE writes the keys in this order
        all.sort_all_objects();
        // four blanks per level, as MOOSE; a text in the file never holds a line break
        let mut text = String::new();
        for line in format!("{all:#}").lines() {
            let blanks = line.len() - line.trim_start().len();
            text.push_str(&line[..blanks]);
            text.push_str(line);
            text.push('\n');
        }
        let file = match o.file_per_step {
            true => PathBuf::from(format!("{}_{:04}.json", o.base.display(), self.fields.step)),
            false => o.path(),
        };
        std::fs::write(&file, text)
            .map_err(|e| Error::io(format!("cannot write '{}': {e}", file.display())))
    }

    fn write_csv(&self, o: &mut Output) -> Result<()> {
        let (mut names, values) = self.globals(o);
        let mut row: Vec<Cell> = values.into_iter().map(Cell::Number).collect();
        for (p, r) in self.reported(o) {
            if let Some(c) = Cell::of(&r.value) {
                names.push(format!("{}/{}", p.name, r.name));
                row.push(c);
            }
        }
        if names.is_empty() {
            return Ok(());
        }
        let own: Vec<usize> = (self.pps_of(o).iter())
            .filter_map(|&i| names.iter().position(|n| *n == self.pps[i].name))
            .collect();
        let numbers = |row: &[Cell]| -> Vec<f64> {
            let number = |&k: &usize| match row.get(k) {
                Some(Cell::Number(x)) => *x,
                _ => f64::NAN,
            };
            own.iter().map(number).collect()
        };
        let before = o.table.last().map(|(t, r)| (*t, numbers(r)));
        let before = before.as_ref().map(|(t, r)| (*t, r.as_slice()));
        let repeats = !own.is_empty() && o.repeats(self.fields.t, before, &numbers(&row));
        match o.table.last_mut().filter(|_| repeats) {
            // the other columns show their last value at the time
            Some((_, old)) if old.len() == row.len() => {
                for (k, new) in row
                    .into_iter()
                    .enumerate()
                    .filter(|(k, _)| !own.contains(k))
                {
                    old[k] = new;
                }
            }
            _ => o.table.push((self.fields.t, row)),
        }
        let time = o.time_column.then(|| "time".to_string());
        let head: Vec<String> = time.into_iter().chain(names).collect();
        let rows = (o.table.iter()).map(|(t, row)| {
            let time = o.time_column.then_some(Cell::Number(*t));
            time.into_iter().chain(row.iter().cloned()).collect()
        });
        write_rows(&o.path(), &head, rows, o)
    }

    /// Vector postprocessors that an output writes, with their results.
    fn vectors_of(&self, o: &Output) -> Vec<(&PpTerm, &Held)> {
        let written = |(p, h): &(&PpTerm, &Held)| {
            !h.columns.is_empty()
                && p.vector
                && o.shows(&p.name)
                && (p.outputs.is_empty() || p.outputs.contains(&o.name))
        };
        let all = self.pps.iter().zip(&self.fields.held);
        all.filter(written).collect()
    }

    /// Writes one file per vector postprocessor, and per reporter with vectors.
    fn write_vectors(&self, o: &mut Output, flag: Exec) -> Result<()> {
        if o.vector_times.is_empty() {
            // links of an earlier run
            for p in (self.pps.iter()).filter(|p| p.vector || p.reporter.is_some()) {
                for end in ["LATEST", "FINAL"] {
                    let old = format!("{}_{}_{end}.csv", o.base.display(), p.name);
                    if Path::new(&old).is_symlink() {
                        let _ = std::fs::remove_file(old);
                    }
                }
            }
        }
        let cells = |v: &[f64]| v.iter().map(|&x| Cell::Number(x)).collect();
        let mut tables: Vec<(&PpTerm, Vec<(&str, Vec<Cell>)>)> = (self.vectors_of(o).into_iter())
            .map(|(p, h)| {
                let columns = h.columns.iter().map(|c| (&*c.0, cells(&c.1)));
                (p, columns.collect())
            })
            .collect();
        for (p, r) in self.reported(o) {
            let column = r.value.as_array().map(|v| v.iter().map(Cell::of).collect());
            let Some(Some(column)) = column else { continue };
            if r.kind.matches("std::vector").count() != 1 {
                continue;
            }
            match tables.last_mut().filter(|t| t.0.name == p.name) {
                Some(t) => t.1.push((&r.name, column)),
                None => tables.push((p, vec![(&r.name, column)])),
            }
        }
        if tables.is_empty() {
            return Ok(());
        }
        o.vector_times.push((self.fields.t, self.fields.step));
        o.files.clear();
        for (p, mut columns) in tables {
            let prefix = format!("{}_{}", o.base.display(), p.name);
            let step = if p.history {
                String::new()
            } else {
                format!("_{:04}", self.fields.step)
            };
            let file = PathBuf::from(format!("{prefix}{step}.csv"));
            columns.sort_by(|a, b| a.0.cmp(b.0));
            let head: Vec<String> = columns.iter().map(|c| c.0.to_string()).collect();
            let n = columns.iter().map(|c| c.1.len()).max().unwrap_or(0);
            // short columns are filled with zeros, as upstream
            let row = |i: usize| {
                let cell = |c: &(&str, Vec<Cell>)| c.1.get(i).cloned().unwrap_or(Cell::Number(0.0));
                columns.iter().map(cell).collect::<Vec<_>>()
            };
            write_rows(&file, &head, (0..n).map(row), o)?;
            if o.links[0] {
                link(&file, &format!("{prefix}_LATEST.csv"))?;
            }
            if o.time_data {
                let head = ["time".to_string(), "timestep".to_string()];
                let rows = o.vector_times.iter().map(|&(t, s)| cells(&[t, s as f64]));
                write_rows(Path::new(&format!("{prefix}_time.csv")), &head, rows, o)?;
            }
            o.files.push((file, prefix));
        }
        if flag == Exec::FINAL {
            o.link_final()?;
        }
        Ok(())
    }

    /// Prints the last rows of the postprocessors and scalar variables in the layout of MOOSE.
    fn write_tables(&self, o: &mut Output, flag: Exec) {
        if !self.console {
            return;
        }
        if flag == Exec::TIMESTEP_END {
            self.write_norms(o);
        }
        let slots = self.pps_of(o);
        if !slots.is_empty() {
            let values: Vec<f64> = slots.iter().map(|&i| self.fields.pps[i]).collect();
            let last = o.rows.last().map(|(t, v)| (*t, v.as_slice()));
            if !o.repeats(self.fields.t, last, &values) {
                o.rows.push((self.fields.t, values));
            }
            let names: Vec<&str> = slots.iter().map(|&i| self.pps[i].name.as_str()).collect();
            self.write_table("Postprocessor Values:", &names, &o.rows, o);
        }
        let scalars = self.scalars_of(o);
        if !scalars.is_empty() {
            let values = scalars.iter().map(|s| s.1).collect();
            o.scalar_rows.push((self.fields.t, values));
            let names: Vec<&str> = scalars.iter().map(|s| s.0.as_str()).collect();
            self.write_table("Scalar Variable Values:", &names, &o.scalar_rows, o);
        }
    }

    /// Prints to one console.
    fn tell(&self, o: &Output, text: &str) {
        if o.screen && self.console {
            print!("{text}");
        }
        if let Some(mut log) = o.log.as_ref() {
            // a full disk must not stop the solution
            let _ = log.write_all(text.as_bytes());
        }
    }

    /// Follows `Console::writeVariableNorms`. The components of a vector variable are separate
    /// here.
    fn write_norms(&self, o: &Output) {
        let (dofs, r) = (self.asm.dofs(), &self.residual);
        if r.len() != dofs.n_dofs || o.norms == [false; 2] {
            return;
        }
        let total: f64 = r.iter().map(|x| x * x).sum();
        let mean = total / dofs.vars.len().max(1) as f64;
        let mut s = String::new();
        for (v, spec) in dofs.vars.iter().enumerate() {
            let list = dofs.var_dofs(self.asm.mesh(), v);
            let size: f64 = list.iter().map(|&d| r[d as usize].powi(2)).sum();
            let large = size > o.outlier * mean;
            if s.is_empty() && (large || o.norms[0]) {
                let which = if large { "Outlier " } else { "" };
                s = format!("\n{which}Variable Residual Norms:\n");
            }
            if large || o.norms[0] {
                s += &format!("  {}: {}\n", spec.name, csv::scientific(size.sqrt()));
            }
        }
        self.tell(o, &s);
    }

    /// Opens the files of the consoles and describes the problem.
    pub(crate) fn announce(&mut self) -> Result<()> {
        if crate::muted() {
            return Ok(());
        }
        for o in (self.outputs.iter_mut()).filter(|o| o.is_console() && o.to_file) {
            let file = o.path();
            let recover = self.origin.as_ref().is_some_and(|o| o.recover);
            let new = std::fs::OpenOptions::new()
                .create(true)
                .write(true)
                .append(recover)
                .truncate(!recover)
                .open(&file)
                .map_err(|e| Error::io(format!("cannot write '{}': {e}", file.display())))?;
            o.log = Some(new);
        }
        self.say(self.summary());
        Ok(())
    }

    /// Tells the sizes after a change of the mesh, where that is wanted (`Console::meshChanged`).
    pub(crate) fn tell_sizes(&self) {
        if self.outputs.iter().any(|o| o.is_console() && o.mesh_info) {
            self.say(self.sizes());
        }
    }

    /// What runs, and its sizes, in the layout of MOOSE.
    pub fn summary(&self) -> String {
        let version = env!("CARGO_PKG_VERSION");
        let mut s = format!("Framework Information:\n  moose-rs {version}\n\n");
        s += &self.sizes();
        if !self.execution.is_empty() {
            s += "\nExecution Information:\n";
            for (name, value) in &self.execution {
                s += &format!("  {:<25}{value}\n", format!("{name}:"));
            }
        }
        for o in &self.outputs {
            if let Some(k) = &o.keep {
                s += "\n";
                s += &o.describe(k);
            }
        }
        s
    }

    /// Sizes of the mesh and of the systems.
    fn sizes(&self) -> String {
        let mesh = self.asm.mesh();
        let mut s = String::from("Mesh:\n");
        let mut line = |name: &str, n: usize| s += &format!("  {:<25}{n}\n", format!("{name}:"));
        line("Mesh Dimension", mesh.dim);
        line("Nodes", mesh.n_nodes());
        line("Elems", mesh.n_elems());
        line("Num Subdomains", mesh.blocks().len());
        for (name, map) in [
            ("Nonlinear", self.asm.dofs()),
            ("Auxiliary", self.asm.aux()),
        ] {
            if map.n_dofs > 0 {
                s += &format!("\n{name} System:\n  {:<25}{}\n", "Num DOFs:", map.n_dofs);
            }
        }
        s
    }

    fn write_table(&self, title: &str, names: &[&str], rows: &[(f64, Vec<f64>)], o: &Output) {
        const WIDTH: usize = 15;
        let width = |n: &str| if n.len() > WIDTH { n.len() + 1 } else { WIDTH };
        let mut s = format!("\n{title}\n");
        // columns that fit on a terminal line, in groups
        let mut from = 0;
        while from < names.len() {
            let (mut to, mut used) = (from, WIDTH + 4);
            while to < names.len() && used < o.width.max(40) {
                used += width(names[to]) + 3;
                to += 1;
            }
            // the last column may be too wide
            if to < names.len() && to - from > 1 {
                to -= 1;
            }
            let group = from..to;
            let rule = group
                .clone()
                .fold(format!("+{}+", "-".repeat(WIDTH + 1)), |r, i| {
                    r + &"-".repeat(width(names[i]) + 1) + "+"
                });
            s += &format!("{rule}\n|{:<WIDTH$} |", " time");
            for i in group.clone() {
                s += &format!(" {:<w$}|", names[i], w = width(names[i]));
            }
            s += &format!("\n{rule}\n");
            let most = if o.max_rows == 0 {
                rows.len()
            } else {
                o.max_rows
            };
            let skip = rows.len().saturating_sub(most);
            if skip > 0 {
                s += &format!(":{:WIDTH$} :", "");
                for i in group.clone() {
                    s += &format!("{:w$} :", "", w = width(names[i]));
                }
                s.push('\n');
            }
            for (t, row) in &rows[skip..] {
                s += &format!("|{:>WIDTH$} |", csv::scientific(*t));
                for i in group.clone() {
                    s += &format!("{:>w$} |", csv::scientific(row[i]), w = width(names[i]));
                }
                s.push('\n');
            }
            s += &rule;
            s.push('\n');
            from = to;
        }
        s.push('\n');
        self.tell(o, &s);
    }

    fn maps(&self) -> [(&DofMap, &[f64]); 2] {
        [
            (self.asm.dofs(), &self.fields.u),
            (self.asm.aux(), &self.fields.aux),
        ]
    }

    fn write_exodus(&self, o: &mut Output) -> Result<()> {
        let (names, global) = self.globals(o);
        if let Some(n) = &mut o.sequence {
            *n += 1;
            o.file = None;
        }
        if o.file.is_none() || o.overwrite {
            o.file = Some(self.create_exodus(o, names)?);
        }
        let Some(f) = &mut o.file else { return Ok(()) };
        let mesh = self.asm.mesh();
        let maps = self.maps();
        let nodal: Vec<Vec<f64>> = f
            .nodal
            .iter()
            .map(|&(aux, v)| {
                let (m, x) = maps[usize::from(aux)];
                if let Some(s) = &o.sample {
                    return s.at_nodes((m, x), v, mesh);
                }
                let mut out = vec![0.0; mesh.n_nodes()];
                let mut d = Vec::new();
                if o.discontinuous {
                    out.clear();
                    for e in 0..mesh.n_elems() {
                        d.clear();
                        m.elem_dofs(mesh, v, e, &mut d);
                        let (t, fe) = (mesh.types[e], m.vars[v].fe);
                        out.extend((0..t.n_nodes()).map(|i| {
                            (d.iter().enumerate())
                                .map(|(k, &d)| {
                                    x[d as usize] * mrs_fe::shape(fe, t, k, t.node_ref(i)).0
                                })
                                .sum::<f64>()
                        }));
                    }
                    return out;
                }
                if !m.vars[v].fe.is_nodal() {
                    // the average over the elements at the node, with zero where the variable
                    // does not exist, as `EquationSystems::build_parallel_solution_vector` does
                    let mut count = vec![0.0; mesh.n_nodes()];
                    for e in 0..mesh.n_elems() {
                        d.clear();
                        m.elem_dofs(mesh, v, e, &mut d);
                        let (t, fe) = (mesh.types[e], m.vars[v].fe);
                        for (i, &n) in mesh.elem(e).iter().enumerate() {
                            let r = t.node_ref(i);
                            count[n as usize] += 1.0;
                            out[n as usize] += (d.iter().enumerate())
                                .map(|(k, &d)| x[d as usize] * mrs_fe::shape(fe, t, k, r).0)
                                .sum::<f64>();
                        }
                    }
                    out.iter_mut()
                        .zip(&count)
                        .for_each(|(o, c)| *o /= f64::max(*c, 1.0));
                    return out;
                }
                // at a node without a dof MOOSE averages over all elements, with zero where the
                // variable does not exist
                let mut count = vec![[0.0; 2]; mesh.n_nodes()];
                for e in 0..mesh.n_elems() {
                    d.clear();
                    m.elem_dofs(mesh, v, e, &mut d);
                    for &n in mesh.elem(e).iter().skip(d.len()) {
                        count[n as usize][usize::from(d.is_empty())] += 1.0;
                    }
                    if d.is_empty() {
                        continue;
                    }
                    let t = mesh.types[e];
                    for (i, &n) in mesh.elem(e).iter().enumerate() {
                        // nodes without a dof (first order on second-order elements) interpolate
                        out[n as usize] = if i < d.len() {
                            x[d[i] as usize]
                        } else {
                            let fe = m.vars[v].fe;
                            let r = t.node_ref(i);
                            (0..d.len())
                                .map(|k| x[d[k] as usize] * mrs_fe::shape(fe, t, k, r).0)
                                .sum()
                        };
                    }
                }
                for (o, [with, without]) in out.iter_mut().zip(count) {
                    if with > 0.0 && without > 0.0 {
                        *o *= with / (with + without);
                    }
                }
                out
            })
            .collect();
        let mut elem: Vec<Vec<f64>> = Vec::new();
        for (k, &(aux, v)) in f.elem.iter().enumerate() {
            let (m, x) = maps[usize::from(aux)];
            for (b, elems) in f.blocks.iter().enumerate() {
                if !f.truth[k][b] {
                    continue;
                }
                let mut d = Vec::new();
                elem.push(
                    elems
                        .iter()
                        .map(|&e| {
                            if let Some(s) = &o.sample {
                                return s.in_elem((m, x), v, mesh, e);
                            }
                            d.clear();
                            m.elem_dofs(mesh, v, e as usize, &mut d);
                            x[d[0] as usize]
                        })
                        .collect(),
                );
            }
        }
        let mut time = self.fields.t + self.time_offset;
        // MOOSE goes on to the next step only when it writes a field
        if f.nodal.is_empty() && f.elem.is_empty() {
            if let Some(t) = f.start {
                time = t;
                f.writer.rewind(0);
            }
            f.start = Some(time);
        }
        f.writer.append(
            time,
            nodal.iter().map(|v| &v[..]),
            elem.iter().map(|v| &v[..]),
            &global,
        )
    }

    fn create_exodus(&self, o: &Output, globals: Vec<String>) -> Result<ExodusFile> {
        let moved =
            (o.displaced).then(|| (self.asm).displaced(&self.physics, &self.fields.state()));
        let own = moved.as_ref().unwrap_or(self.asm.mesh());
        let mesh = o.sample.as_ref().map_or(own, |s| &s.mesh);
        let torn = o.discontinuous.then(|| mesh.torn());
        let written = torn.as_ref().unwrap_or(mesh);
        let (mut x, order) = Exodus::from_mesh(written);
        if let Some(d) = o.dimension {
            x.dim = d;
            for (k, c) in x.coords.iter_mut().enumerate().take(d) {
                *c = written.nodes.iter().map(|p| p[k]).collect();
            }
        }
        for (c, d) in x.coords.iter_mut().zip(o.position) {
            c.iter_mut().for_each(|c| *c += d);
        }
        let (mut nodal, mut elem) = (Vec::new(), Vec::new());
        for (aux, (m, _)) in self.maps().into_iter().enumerate() {
            for (v, s) in m.vars.iter().enumerate().filter(|(_, s)| o.shows(&s.name)) {
                let kept = |b: &mrs_io::Block| s.on_block(b.id as i32);
                let lost = |m: &crate::Sample| m.same_blocks && !x.blocks.iter().any(kept);
                if s.fe.is_scalar() || o.sample.as_ref().is_some_and(lost) {
                    continue;
                }
                let higher = s.fe.order > 0 && o.sample.is_none();
                let at_nodes = o.discontinuous || s.fe.is_nodal() || higher;
                if (at_nodes || o.elemental_as_nodal) && !o.without[0] {
                    nodal.push((aux == 1, v));
                    x.results.nodal_names.push(s.name.clone());
                }
                if !at_nodes && !o.without[1] {
                    elem.push((aux == 1, v));
                    x.results.elem_names.push(s.name.clone());
                }
            }
        }
        x.results.global_names = globals;
        let mut blocks = Vec::new();
        let mut at = 0;
        for b in &x.blocks {
            blocks.push(order[at..at + b.n_elems()].to_vec());
            at += b.n_elems();
        }
        if at != mesh.n_elems() {
            return Err(Error::not_ported(
                "Exodus output of blocks with mixed element types is not ported yet",
            ));
        }
        let maps = self.maps();
        let truth: Vec<Vec<bool>> = elem
            .iter()
            .map(|&(aux, v)| {
                x.blocks
                    .iter()
                    .map(|b| {
                        o.sample.as_ref().is_some_and(|s| !s.same_blocks)
                            || maps[usize::from(aux)].0.vars[v].on_block(b.id as i32)
                    })
                    .collect()
            })
            .collect();
        let resumed = match o.resume.filter(|_| !o.overwrite && o.sequence.is_none()) {
            Some(at) => Writer::reopen(&o.path(), at)?,
            None => None,
        };
        let writer = match resumed {
            Some(w) => w,
            None => Writer::create(&o.path(), &x, &truth)?,
        };
        Ok(ExodusFile {
            writer,
            nodal,
            elem,
            blocks,
            truth,
            start: None,
        })
    }
}

/// An entry of a CSV file.
#[derive(Clone, Debug)]
enum Cell {
    Number(f64),
    Text(String),
}
impl Cell {
    /// `None` for what is not a single value.
    fn of(v: &Value) -> Option<Self> {
        Some(match v {
            Value::Number(n) => Self::Number(n.as_f64()?),
            Value::String(s) => Self::Text(s.clone()),
            Value::Bool(b) => Self::Text(b.to_string()),
            Value::Null | Value::Array(_) | Value::Object(_) => return None,
        })
    }
}

fn write_rows(
    file: &Path,
    head: &[String],
    rows: impl Iterator<Item = Vec<Cell>>,
    o: &Output,
) -> Result<()> {
    let mut s = head.join(&o.delimiter);
    for row in rows {
        s.push('\n');
        let row: Vec<String> = (row.into_iter())
            .map(|c| match c {
                Cell::Number(v) if o.scientific => csv::exponential(v, o.precision),
                Cell::Number(v) => csv::number(v, o.precision),
                Cell::Text(s) => s,
            })
            .collect();
        s.push_str(&row.join(&o.delimiter));
    }
    s.push('\n');
    std::fs::write(file, s)
        .map_err(|e| Error::io(format!("cannot write '{}': {e}", file.display())))
}

/// Makes `name` a symbolic link to a file in the same directory, replacing an older link.
fn link(file: &Path, name: &str) -> Result<()> {
    let name = Path::new(name);
    let fail = |e| Error::io(format!("cannot link '{}': {e}", name.display()));
    if name.is_symlink() {
        std::fs::remove_file(name).map_err(fail)?;
    }
    #[cfg(unix)]
    std::os::unix::fs::symlink(file.file_name().unwrap_or_default(), name).map_err(fail)?;
    #[cfg(not(unix))]
    std::fs::copy(file, name).map_err(fail)?;
    Ok(())
}

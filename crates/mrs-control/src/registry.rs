// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! The registry and queue of runs (`SPECS.md` §19.1).
//!
//! A run is made from an input and overrides. It gets an identifier, a state and a folder
//! `<root>/.moose-rs/runs/<id>` with a copy of the input, its console (`log.txt`), its records
//! (`events.jsonl`), its provenance (`run.json`) and its result files. At most
//! [`Config::at_once`] runs are solved at a time, the others wait in the order they came. Each
//! run is a child process ([`Run`]) with a thread that reads it.
//!
//! Every call that changes something is appended to `<root>/.moose-rs/audit.log` before it is
//! done; a call that cannot be recorded is refused.

use crate::run::{Engine, Launch, Message, Run};
use crate::wire::{self, Command};
use mrs_core::{Error, Result};
use mrs_exec::Event;
use serde_json::{Value, json};
use std::collections::{BTreeMap, VecDeque};
use std::ffi::OsString;
use std::io::Write;
use std::path::{Component, Path, PathBuf};
use std::sync::{Arc, Condvar, Mutex, MutexGuard, PoisonError};
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

/// Folder below the root for what the service keeps.
pub const OWN: &str = ".moose-rs";
/// Records of one run kept in memory; older ones stay in its `events.jsonl`.
const MOST_RECORDS: usize = 200_000;
/// Records given by one call.
const MOST_GIVEN: usize = 5_000;
/// Largest input.
const MOST_INPUT: u64 = 50 << 20;
/// Lines of the console that the message of a failed run repeats.
const LAST_LINES: usize = 12;

/// What a registry is set up with.
#[derive(Clone, Debug)]
pub struct Config {
    /// Inputs are below this folder, and so is everything the registry writes.
    pub root: PathBuf,
    /// The program `moose-rs`.
    pub solver: PathBuf,
    /// Runs that are solved at the same time; at least one.
    pub at_once: usize,
    /// MOOSE executables that a run may name for the upstream engine. None are searched for.
    pub upstream: Vec<PathBuf>,
}

/// State of a run.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Status {
    Queued,
    Running,
    Finished,
    Failed,
    Cancelled,
}

impl Status {
    const ALL: [Self; 5] = [
        Self::Queued,
        Self::Running,
        Self::Finished,
        Self::Failed,
        Self::Cancelled,
    ];
    pub fn word(self) -> &'static str {
        match self {
            Self::Queued => "queued",
            Self::Running => "running",
            Self::Finished => "finished",
            Self::Failed => "failed",
            Self::Cancelled => "cancelled",
        }
    }
    pub fn parse(word: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|s| s.word() == word)
    }
    /// Nothing more happens to the run.
    pub fn is_over(self) -> bool {
        !matches!(self, Self::Queued | Self::Running)
    }
}

/// Where the input of a run comes from.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Source {
    /// A file below the root, named relative to it. It is solved where it is, so that the
    /// files it names are found; the results go to the folder of the run.
    File(String),
    /// A text, written into the folder of the run under `name` and solved there.
    Text { name: String, text: String },
}

/// What is asked for when a run is made.
#[derive(Clone, Debug)]
pub struct Request {
    pub input: Source,
    /// `Block/parameter=value`, as on the command line.
    pub overrides: Vec<String>,
    pub engine: Engine,
    /// For the upstream engine: one of [`Config::upstream`]. May be left out if there is one.
    pub upstream_exe: Option<PathBuf>,
    /// Threads of the native engine; all cores if not given.
    pub threads: Option<usize>,
}

impl Request {
    pub fn file(input: impl Into<String>) -> Self {
        Self {
            input: Source::File(input.into()),
            overrides: Vec::new(),
            engine: Engine::Native,
            upstream_exe: None,
            threads: None,
        }
    }
}

/// A run with its provenance.
#[derive(Clone, Debug, PartialEq)]
pub struct Info {
    pub id: String,
    pub status: Status,
    /// The input as it was named.
    pub input: String,
    pub engine: Engine,
    /// The program that solves.
    pub executable: PathBuf,
    pub overrides: Vec<String>,
    /// SHA-256 of the input when the run was made.
    pub sha256: String,
    /// Version of the service that made the run.
    pub version: String,
    /// Times in seconds since 1970.
    pub created: u64,
    pub started: Option<u64>,
    pub ended: Option<u64>,
    pub exit_code: Option<i32>,
    /// Why the run failed or was cancelled.
    pub message: String,
    pub folder: PathBuf,
    /// Number of records so far.
    pub records: u64,
}

impl Info {
    pub fn to_json(&self) -> Value {
        json!({
            "id": self.id,
            "status": self.status.word(),
            "input": self.input,
            "engine": self.engine.word(),
            "executable": self.executable.to_string_lossy(),
            "overrides": self.overrides,
            "input_sha256": self.sha256,
            "version": self.version,
            "created": self.created,
            "started": self.started,
            "ended": self.ended,
            "exit_code": self.exit_code,
            "message": self.message,
            "folder": self.folder.to_string_lossy(),
            "records": self.records,
        })
    }

    /// Reads what [`Info::to_json`] wrote. The text may come from a file or another process.
    pub fn from_json(v: &Value) -> Result<Self> {
        let bad = |name: &str| Error::input(format!("description of a run: '{name}' is wrong"));
        let text = |name: &str| -> Result<String> {
            let t = v.get(name).and_then(Value::as_str);
            t.map(String::from).ok_or_else(|| bad(name))
        };
        let time = |name: &str| v.get(name).and_then(Value::as_u64);
        let overrides = v.get("overrides").and_then(Value::as_array);
        let overrides = overrides.ok_or_else(|| bad("overrides"))?.iter();
        Ok(Self {
            id: text("id")?,
            status: Status::parse(&text("status")?).ok_or_else(|| bad("status"))?,
            input: text("input")?,
            engine: Engine::parse(&text("engine")?).ok_or_else(|| bad("engine"))?,
            executable: text("executable")?.into(),
            overrides: overrides
                .map(|o| o.as_str().map(String::from).ok_or_else(|| bad("overrides")))
                .collect::<Result<_>>()?,
            sha256: text("input_sha256")?,
            version: text("version")?,
            created: time("created").ok_or_else(|| bad("created"))?,
            started: time("started"),
            ended: time("ended"),
            exit_code: (v.get("exit_code").and_then(Value::as_i64))
                .and_then(|c| i32::try_from(c).ok()),
            message: text("message")?,
            folder: text("folder")?.into(),
            records: time("records").unwrap_or(0),
        })
    }
}

/// What a record tells.
#[derive(Clone, Debug, PartialEq)]
pub enum Body {
    Event(Event),
    /// A line of the console.
    Log(String),
    /// The run changed its state.
    Status(Status),
}

/// One entry of the stream of a run; `seq` counts from zero without gaps.
#[derive(Clone, Debug, PartialEq)]
pub struct Record {
    pub seq: u64,
    pub body: Body,
}

impl Record {
    /// `step`, `nonlinear`, `linear`, `solved`, `values`, `contraction`, `finished`, `log` or
    /// `status`.
    pub fn kind(&self) -> &'static str {
        match &self.body {
            Body::Event(Event::Step { .. }) => "step",
            Body::Event(Event::Nonlinear { .. }) => "nonlinear",
            Body::Event(Event::Linear { .. }) => "linear",
            Body::Event(Event::Solved { .. }) => "solved",
            Body::Event(Event::Values { .. }) => "values",
            Body::Event(Event::Contraction { .. }) => "contraction",
            Body::Event(Event::Finished { .. }) => "finished",
            Body::Log(_) => "log",
            Body::Status(_) => "status",
        }
    }

    /// The body as one line of JSON; events as in [`wire::encode`].
    pub fn data(&self) -> String {
        match &self.body {
            Body::Event(e) => wire::encode(e),
            Body::Log(line) => json!({"kind": "log", "line": line}).to_string(),
            Body::Status(s) => json!({"kind": "status", "status": s.word()}).to_string(),
        }
    }

    /// Reads what [`Record::data`] wrote.
    pub fn parse(seq: u64, data: &str) -> Result<Self> {
        let bad = |what: &str| Error::input(format!("record of a run: {what}"));
        let v: Value = serde_json::from_str(data).map_err(|e| bad(&e.to_string()))?;
        let text = |name: &str| v.get(name).and_then(Value::as_str);
        let body = match text("kind") {
            Some("log") => Body::Log(text("line").ok_or_else(|| bad("no line"))?.to_string()),
            Some("status") => Body::Status(
                text("status")
                    .and_then(Status::parse)
                    .ok_or_else(|| bad("no status"))?,
            ),
            _ => Body::Event(wire::decode(data)?),
        };
        Ok(Self { seq, body })
    }
}

/// Records from a place in the stream on.
#[derive(Clone, Debug, PartialEq)]
pub struct Page {
    pub records: Vec<Record>,
    /// The place to ask from next.
    pub next: u64,
    /// The run is over and nothing follows `next`.
    pub over: bool,
}

/// A file in the folder of a run.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FileEntry {
    /// Relative to the folder of the run, with `/`.
    pub name: String,
    pub size: u64,
}

/// How a run is started.
struct Plan {
    program: PathBuf,
    args: Vec<OsString>,
    /// The file that is solved if it is not the copy; its content must not have changed.
    original: Option<PathBuf>,
}

struct Entry {
    info: Info,
    records: VecDeque<Record>,
    /// Whether the records of an earlier service were read from the file.
    loaded: bool,
    plan: Option<Plan>,
    commands: Vec<Command>,
    cancel: bool,
    kill: bool,
}

#[derive(Default)]
struct Table {
    runs: BTreeMap<u64, Entry>,
    queue: VecDeque<u64>,
    running: usize,
    next: u64,
    closing: bool,
}

struct Inner {
    config: Config,
    table: Mutex<Table>,
    changed: Condvar,
    audit: Mutex<()>,
}

/// The registry. Clones share their state.
#[derive(Clone)]
pub struct Registry(Arc<Inner>);

fn lock<T>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    // every statement leaves the table whole, also when another thread has failed
    m.lock().unwrap_or_else(PoisonError::into_inner)
}

fn now() -> u64 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| d.as_secs())
}

fn io(what: &Path) -> impl Fn(std::io::Error) -> Error + '_ {
    move |e| Error::io(format!("{}: {e}", what.display()))
}

fn number(id: &str) -> Option<u64> {
    id.strip_prefix('r')?.parse().ok()
}

fn unknown(id: &str) -> Error {
    Error::input(format!("there is no run '{id}'"))
}

/// Writes a file so that a failure half way leaves the old one.
fn replace(file: &Path, text: &str) -> Result<()> {
    let part = file.with_extension("part");
    std::fs::write(&part, text)
        .and_then(|()| std::fs::rename(&part, file))
        .map_err(io(file))
}

fn append(file: &Path, text: &str) -> std::io::Result<()> {
    let mut f = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(file)?;
    f.write_all(text.as_bytes())
}

/// A path below `root` given relative to it; one that leads out, also by a link, is refused.
pub(crate) fn place(root: &Path, file: &str) -> Result<PathBuf> {
    let refuse = || Error::input(format!("'{file}' is outside of the folder of this service"));
    let path = Path::new(file);
    let plain = |c: Component| matches!(c, Component::Normal(_) | Component::CurDir);
    if file.is_empty() || !path.components().all(plain) || file.contains('\0') {
        return Err(refuse());
    }
    let full = root.join(path);
    // links are followed for the part that exists
    let mut there = full.as_path();
    let real = loop {
        match std::fs::canonicalize(there) {
            Ok(p) => break p,
            Err(_) if std::fs::symlink_metadata(there).is_ok() => return Err(refuse()),
            Err(_) => there = there.parent().ok_or_else(refuse)?,
        }
    };
    match real.starts_with(root) {
        true => Ok(full),
        false => Err(refuse()),
    }
}

/// The name of an input written by the service: one plain file name ending in `.i`.
fn input_name(name: &str) -> Result<&str> {
    let fine = |c: char| c.is_ascii_alphanumeric() || "-_.".contains(c);
    let plain = name.chars().all(fine) && !name.starts_with('.');
    match plain && name.len() > 2 && name.len() <= 128 && name.ends_with(".i") {
        true => Ok(name),
        false => Err(Error::input(format!(
            "'{name}' cannot name an input: letters, digits, '-', '_' and '.', ending in '.i'"
        ))),
    }
}

impl Registry {
    /// Opens the registry of a folder. Runs of an earlier service are listed; those that were
    /// not over then are marked, since their processes are gone.
    pub fn open(mut config: Config) -> Result<Self> {
        config.root = std::fs::canonicalize(&config.root).map_err(io(&config.root))?;
        config.at_once = config.at_once.max(1);
        // a relative path would change its meaning with the folder of a run
        if config.solver.components().count() > 1 {
            config.solver = std::fs::canonicalize(&config.solver).map_err(io(&config.solver))?;
        }
        for exe in &mut config.upstream {
            *exe = std::fs::canonicalize(&*exe).map_err(io(exe))?;
        }
        let runs = config.root.join(OWN).join("runs");
        std::fs::create_dir_all(&runs).map_err(io(&runs))?;
        let mut table = Table::default();
        for entry in std::fs::read_dir(&runs).map_err(io(&runs))?.flatten() {
            let file = entry.path().join("run.json");
            let Some(n) = entry.file_name().to_str().and_then(number) else {
                continue;
            };
            table.next = table.next.max(n);
            // a folder without a readable description keeps its number and is not listed
            let read = std::fs::read_to_string(&file).ok();
            let Some(v) = read.and_then(|t| serde_json::from_str::<Value>(&t).ok()) else {
                continue;
            };
            let Ok(mut info) = Info::from_json(&v) else {
                continue;
            };
            if number(&info.id) != Some(n) {
                continue;
            }
            info.folder = entry.path();
            if !info.status.is_over() {
                (info.status, info.message) = match info.status {
                    Status::Queued => (
                        Status::Cancelled,
                        "the service ended before this run was started".into(),
                    ),
                    _ => (Status::Failed, "the service ended during this run".into()),
                };
                info.ended = Some(now());
                replace(&file, &format!("{:#}\n", info.to_json()))?;
            }
            let entry = Entry {
                info,
                records: VecDeque::new(),
                loaded: false,
                plan: None,
                commands: Vec::new(),
                cancel: false,
                kill: false,
            };
            table.runs.insert(n, entry);
        }
        Ok(Self(Arc::new(Inner {
            config,
            table: Mutex::new(table),
            changed: Condvar::new(),
            audit: Mutex::new(()),
        })))
    }

    pub fn config(&self) -> &Config {
        &self.0.config
    }

    /// Appends a call to the audit log. Who calls this before a change gets an error if the
    /// call cannot be recorded.
    pub fn audit(&self, call: &str, mut detail: Value) -> Result<()> {
        let file = self.0.config.root.join(OWN).join("audit.log");
        if let Some(o) = detail.as_object_mut() {
            o.insert("time".into(), now().into());
            o.insert("call".into(), call.into());
        }
        let _one = lock(&self.0.audit);
        append(&file, &format!("{detail}\n")).map_err(io(&file))
    }

    /// Makes a run and puts it into the queue.
    pub fn create(&self, request: Request) -> Result<Info> {
        let config = &self.0.config;
        for o in &request.overrides {
            // an override is data of the input; it must not be read as an option
            if o.starts_with('-') || !o.contains('=') || o.contains(['\n', '\0']) {
                return Err(Error::input(format!(
                    "'{o}' is not an override of the form Block/parameter=value"
                )));
            }
        }
        let (program, executable) = match (request.engine, &request.upstream_exe) {
            (Engine::Native, None) => (config.solver.clone(), config.solver.clone()),
            (Engine::Native, Some(_)) => {
                return Err(Error::input(
                    "an upstream executable was named, but not the upstream engine",
                ));
            }
            (Engine::Upstream, named) => {
                let exe = self.upstream(named.as_deref())?;
                (exe.clone(), exe)
            }
        };
        // the input: its bytes, its name, and the file that is solved if not the copy
        let (bytes, name, shown, original) = match &request.input {
            Source::File(file) => {
                let path = place(&config.root, file)?;
                let size = std::fs::metadata(&path).map_err(io(&path))?.len();
                if size > MOST_INPUT {
                    return Err(Error::input(format!("'{file}' is too large for an input")));
                }
                let name = path.file_name().unwrap_or_default().to_string_lossy();
                let bytes = std::fs::read(&path).map_err(io(&path))?;
                (bytes, name.into_owned(), file.clone(), Some(path))
            }
            Source::Text { name, text } => {
                if text.len() as u64 > MOST_INPUT {
                    return Err(Error::input("the text is too large for an input"));
                }
                let name = input_name(name)?.to_string();
                (text.clone().into_bytes(), name.clone(), name, None)
            }
        };
        let sha256 = crate::sha256::hex(&bytes);
        self.audit(
            "create",
            json!({
                "input": shown, "input_sha256": sha256, "overrides": request.overrides,
                "engine": request.engine.word(), "executable": executable.to_string_lossy(),
            }),
        )?;

        let mut table = lock(&self.0.table);
        if table.closing {
            return Err(Error::input("the service is shutting down"));
        }
        table.next += 1;
        let n = table.next;
        let id = format!("r{n:04}");
        let folder = config.root.join(OWN).join("runs").join(&id);
        std::fs::create_dir_all(&folder).map_err(io(&folder))?;
        let copy = folder.join(&name);
        std::fs::write(&copy, &bytes).map_err(io(&copy))?;

        let mut args: Vec<OsString> = vec!["-i".into()];
        let stem = Path::new(&name).file_stem().unwrap_or_default();
        match &original {
            Some(path) => args.push(path.into()),
            None => args.push(name.as_str().into()),
        }
        args.extend(request.overrides.iter().map(Into::into));
        if original.is_some() {
            // the results of a file that is solved in its place belong to the run; this comes
            // last, so that it holds
            let mut base = OsString::from("Outputs/file_base=");
            base.push(folder.join(stem));
            base.push("_out");
            args.push(base);
        }
        if let (Engine::Native, Some(threads)) = (request.engine, request.threads) {
            args.push(format!("--n-threads={threads}").into());
        }
        let info = Info {
            id,
            status: Status::Queued,
            input: shown,
            engine: request.engine,
            executable,
            overrides: request.overrides,
            sha256,
            version: env!("CARGO_PKG_VERSION").into(),
            created: now(),
            started: None,
            ended: None,
            exit_code: None,
            message: String::new(),
            folder,
            records: 0,
        };
        let mut entry = Entry {
            info,
            records: VecDeque::new(),
            loaded: true,
            plan: Some(Plan {
                program,
                args,
                original,
            }),
            commands: Vec::new(),
            cancel: false,
            kill: false,
        };
        let first = push(&mut entry, Body::Status(Status::Queued));
        keep(&entry, &[first])?;
        let info = entry.info.clone();
        table.runs.insert(n, entry);
        table.queue.push_back(n);
        self.pump(&mut table);
        Ok(info)
    }

    /// The executable of the upstream engine: the one named if it is allowed, or the only one.
    fn upstream(&self, named: Option<&Path>) -> Result<PathBuf> {
        let allowed = &self.0.config.upstream;
        let how = "start the service with '--upstream-exe <MOOSE executable>'";
        match named {
            None => match allowed.as_slice() {
                [one] => Ok(one.clone()),
                [] => Err(Error::input(format!(
                    "the upstream engine needs a MOOSE executable, and this service has none; {how}"
                ))),
                _ => Err(Error::input(
                    "this service has several upstream executables; name one with 'upstream_exe'",
                )),
            },
            Some(exe) => {
                let real = std::fs::canonicalize(exe).unwrap_or_else(|_| exe.to_path_buf());
                match allowed.contains(&real) {
                    true => Ok(real),
                    false => Err(Error::input(format!(
                        "'{}' is not an upstream executable of this service; {how}",
                        exe.display()
                    ))),
                }
            }
        }
    }

    /// Starts runs of the queue while there is room.
    fn pump(&self, table: &mut Table) {
        while table.running < self.0.config.at_once && !table.closing {
            let Some(n) = table.queue.pop_front() else {
                break;
            };
            let Some(entry) = table.runs.get_mut(&n) else {
                continue;
            };
            entry.info.status = Status::Running;
            entry.info.started = Some(now());
            let record = push(entry, Body::Status(Status::Running));
            if let Err(e) = keep(entry, &[record]) {
                eprintln!("{e}");
            }
            table.running += 1;
            let registry = self.clone();
            std::thread::spawn(move || registry.drive(n));
        }
        self.0.changed.notify_all();
    }

    /// Reads a run until its process has ended; the thread of one run.
    fn drive(&self, n: u64) {
        let plan = {
            let mut table = lock(&self.0.table);
            let entry = table.runs.get_mut(&n);
            entry.and_then(|e| Some((e.plan.take()?, e.info.clone())))
        };
        let mut last_lines: VecDeque<String> = VecDeque::new();
        let mut ok = None;
        let mut code = None;
        let mut failure = None;
        let mut killed = false;
        let started = plan
            .ok_or_else(|| Error::input("the run has no plan"))
            .and_then(|(plan, info)| {
                if let Some(file) = &plan.original {
                    let bytes = std::fs::read(file).map_err(io(file))?;
                    if crate::sha256::hex(&bytes) != info.sha256 {
                        return Err(Error::input(format!(
                            "'{}' was changed after this run was made; make a new run",
                            info.input
                        )));
                    }
                }
                Run::launch(Launch {
                    program: &plan.program,
                    args: &plan.args,
                    folder: Some(&info.folder),
                    engine: info.engine,
                    audit: None,
                })
            });
        match started {
            Err(e) => failure = Some(e.to_string()),
            Ok(mut run) => 'read: loop {
                let messages = run.poll();
                let idle = messages.is_empty();
                let mut bodies = Vec::new();
                let mut exited = false;
                for m in messages {
                    match m {
                        Message::Event(e) => {
                            if let Event::Finished { ok: o } = e {
                                ok = Some(o);
                            }
                            bodies.push(Body::Event(e));
                        }
                        Message::Log(line) => {
                            if !line.trim().is_empty() {
                                if last_lines.len() == LAST_LINES {
                                    last_lines.pop_front();
                                }
                                last_lines.push_back(line.clone());
                            }
                            bodies.push(Body::Log(line));
                        }
                        // a record that is no event is counted as a line that says so
                        Message::Refused(why) => {
                            bodies.push(Body::Log(format!("(record refused: {why})")))
                        }
                        Message::Exited(c) => {
                            code = c;
                            exited = true;
                        }
                    }
                }
                let (commands, kill) = {
                    let mut table = lock(&self.0.table);
                    let closing = table.closing;
                    let Some(entry) = table.runs.get_mut(&n) else {
                        break 'read;
                    };
                    let new: Vec<Record> = bodies.into_iter().map(|b| push(entry, b)).collect();
                    if let Err(e) = keep(entry, &new) {
                        eprintln!("{e}");
                    }
                    let kill = entry.kill || closing;
                    (std::mem::take(&mut entry.commands), kill)
                };
                if !idle {
                    self.0.changed.notify_all();
                }
                if exited {
                    break;
                }
                if kill {
                    run.kill();
                    killed = true;
                    continue;
                }
                for c in commands {
                    if let Err(e) = run.send(c) {
                        eprintln!("run r{n:04}: {e}");
                    }
                }
                if idle {
                    std::thread::sleep(Duration::from_millis(20));
                }
            },
        }
        let mut table = lock(&self.0.table);
        let closing = table.closing;
        if let Some(entry) = table.runs.get_mut(&n) {
            let lines = || Vec::from(last_lines.clone()).join("\n");
            let (status, message) = match (&failure, entry.cancel, killed && closing) {
                (Some(why), _, _) => (Status::Failed, why.clone()),
                (None, _, true) => (Status::Failed, "the service was shut down".into()),
                (None, true, _) => (Status::Cancelled, "cancelled on request".to_string()),
                (None, false, _) if code == Some(0) && ok != Some(false) => {
                    (Status::Finished, String::new())
                }
                (None, false, _) => (Status::Failed, lines()),
            };
            entry.info.status = status;
            entry.info.message = message;
            entry.info.exit_code = code;
            entry.info.ended = Some(now());
            let record = push(entry, Body::Status(status));
            if let Err(e) = keep(entry, &[record]) {
                eprintln!("{e}");
            }
        }
        table.running = table.running.saturating_sub(1);
        self.pump(&mut table);
    }

    /// All runs, the oldest first.
    pub fn list(&self) -> Vec<Info> {
        let table = lock(&self.0.table);
        table.runs.values().map(|e| e.info.clone()).collect()
    }

    pub fn get(&self, id: &str) -> Result<Info> {
        let table = lock(&self.0.table);
        let entry = number(id).and_then(|n| table.runs.get(&n));
        entry.map(|e| e.info.clone()).ok_or_else(|| unknown(id))
    }

    /// Ends a run. One that waits leaves the queue. One that is solved is asked to stop after
    /// its present time step and writes its final output; with `force`, or for the upstream
    /// engine, which takes no commands, its process is ended at once.
    pub fn cancel(&self, id: &str, force: bool) -> Result<Info> {
        let n = number(id).ok_or_else(|| unknown(id))?;
        self.get(id)?;
        self.audit("cancel", json!({"run": id, "force": force}))?;
        let mut table = lock(&self.0.table);
        let table = &mut *table;
        let entry = table.runs.get_mut(&n).ok_or_else(|| unknown(id))?;
        match entry.info.status {
            Status::Queued => {
                table.queue.retain(|q| *q != n);
                entry.info.status = Status::Cancelled;
                entry.info.message = "cancelled before it was started".into();
                entry.info.ended = Some(now());
                entry.plan = None;
                let record = push(entry, Body::Status(Status::Cancelled));
                keep(entry, &[record])?;
            }
            Status::Running => {
                entry.cancel = true;
                if force || entry.info.engine == Engine::Upstream {
                    entry.kill = true;
                } else {
                    entry.commands.push(Command::Stop);
                }
            }
            _ => {}
        }
        let info = entry.info.clone();
        self.0.changed.notify_all();
        Ok(info)
    }

    /// Asks a run for a checkpoint after its present time step.
    pub fn checkpoint(&self, id: &str) -> Result<()> {
        let n = number(id).ok_or_else(|| unknown(id))?;
        let info = self.get(id)?;
        if info.status != Status::Running {
            return Err(Error::input(format!(
                "run '{id}' is {}; only a run that is being solved writes a checkpoint",
                info.status.word()
            )));
        }
        if info.engine == Engine::Upstream {
            return Err(Error::input(
                "the upstream engine takes no commands; set checkpoints in its input",
            ));
        }
        self.audit("checkpoint", json!({"run": id}))?;
        let mut table = lock(&self.0.table);
        let entry = table.runs.get_mut(&n).ok_or_else(|| unknown(id))?;
        entry.commands.push(Command::Checkpoint);
        Ok(())
    }

    /// The records of a run from `from` on. If there are none yet and the run is not over,
    /// the call waits for them, at most `patience`.
    pub fn records(&self, id: &str, from: u64, patience: Duration) -> Result<Page> {
        let n = number(id).ok_or_else(|| unknown(id))?;
        let until = Instant::now() + patience;
        let mut table = lock(&self.0.table);
        loop {
            let entry = table.runs.get_mut(&n).ok_or_else(|| unknown(id))?;
            if !entry.loaded {
                entry.loaded = true;
                entry.records = read_records(&entry.info.folder.join("events.jsonl"));
                // the description counts what was written; the file is what is left of it
                let first = entry.records.front().map_or(0, |r| r.seq);
                entry.info.records = first + entry.records.len() as u64;
            }
            let end = entry.info.records;
            let over = entry.info.status.is_over();
            if from < end || over {
                let first = entry.records.front().map_or(end, |r| r.seq);
                let skip = from.saturating_sub(first) as usize;
                let records: Vec<Record> = (entry.records.iter().skip(skip))
                    .take(MOST_GIVEN)
                    .cloned()
                    .collect();
                let next = records.last().map_or(from.max(end), |r| r.seq + 1);
                return Ok(Page {
                    records,
                    next,
                    over: over && next >= end,
                });
            }
            let left = until.saturating_duration_since(Instant::now());
            if left.is_zero() {
                return Ok(Page {
                    records: Vec::new(),
                    next: from,
                    over: false,
                });
            }
            let waited = self.0.changed.wait_timeout(table, left);
            table = waited.map_or_else(|e| e.into_inner().0, |w| w.0);
        }
    }

    /// The files in the folder of a run, sorted by name.
    pub fn files(&self, id: &str) -> Result<Vec<FileEntry>> {
        let folder = self.get(id)?.folder;
        let mut out = Vec::new();
        let mut open = vec![folder.clone()];
        while let Some(dir) = open.pop() {
            for entry in std::fs::read_dir(&dir).map_err(io(&dir))?.flatten() {
                // links are not followed: they could lead out of the folder
                let Ok(kind) = entry.file_type() else {
                    continue;
                };
                let path = entry.path();
                if kind.is_dir() {
                    open.push(path);
                } else if kind.is_file() {
                    let name = path.strip_prefix(&folder).unwrap_or(&path);
                    out.push(FileEntry {
                        name: name.to_string_lossy().replace('\\', "/"),
                        size: entry.metadata().map_or(0, |m| m.len()),
                    });
                }
            }
        }
        out.sort_by(|a, b| a.name.cmp(&b.name));
        Ok(out)
    }

    /// The place of a file of a run, named as in [`Registry::files`].
    pub fn file(&self, id: &str, name: &str) -> Result<PathBuf> {
        let folder = self.get(id)?.folder;
        let folder = std::fs::canonicalize(&folder).map_err(io(&folder))?;
        let path = place(&folder, name)?;
        match path.is_file() {
            true => Ok(path),
            false => Err(Error::input(format!("run '{id}' has no file '{name}'"))),
        }
    }

    /// Ends all runs and waits until their threads are done, at most `patience`. Nothing is
    /// started afterwards.
    pub fn close(&self, patience: Duration) {
        let until = Instant::now() + patience;
        let mut table = lock(&self.0.table);
        table.closing = true;
        let waiting: Vec<u64> = table.queue.drain(..).collect();
        for n in waiting {
            if let Some(entry) = table.runs.get_mut(&n) {
                entry.info.status = Status::Cancelled;
                entry.info.message = "the service was shut down before this run was started".into();
                entry.info.ended = Some(now());
                let record = push(entry, Body::Status(Status::Cancelled));
                if let Err(e) = keep(entry, &[record]) {
                    eprintln!("{e}");
                }
            }
        }
        self.0.changed.notify_all();
        while table.running > 0 {
            let left = until.saturating_duration_since(Instant::now());
            if left.is_zero() {
                break;
            }
            let waited = self.0.changed.wait_timeout(table, left);
            table = waited.map_or_else(|e| e.into_inner().0, |w| w.0);
        }
    }
}

/// Adds a record to a run.
fn push(entry: &mut Entry, body: Body) -> Record {
    let record = Record {
        seq: entry.info.records,
        body,
    };
    entry.info.records += 1;
    if entry.records.len() >= MOST_RECORDS {
        entry.records.pop_front();
    }
    entry.records.push_back(record.clone());
    record
}

/// Writes new records and the description of a run to its folder.
fn keep(entry: &Entry, new: &[Record]) -> Result<()> {
    let folder = &entry.info.folder;
    let (mut events, mut log) = (String::new(), String::new());
    for r in new {
        events.push_str(&r.data());
        events.push('\n');
        if let Body::Log(line) = &r.body {
            log.push_str(line);
            log.push('\n');
        }
    }
    let file = folder.join("events.jsonl");
    append(&file, &events).map_err(io(&file))?;
    if !log.is_empty() {
        let file = folder.join("log.txt");
        append(&file, &log).map_err(io(&file))?;
    }
    // the description changes with the state, not with every line
    if new.iter().any(|r| matches!(r.body, Body::Status(_))) {
        let file = folder.join("run.json");
        replace(&file, &format!("{:#}\n", entry.info.to_json()))?;
    }
    Ok(())
}

/// The records that an earlier service wrote; of a long file the last ones.
fn read_records(file: &Path) -> VecDeque<Record> {
    let text = std::fs::read_to_string(file).unwrap_or_default();
    let mut out = VecDeque::new();
    for (seq, line) in text.lines().enumerate() {
        // a line that is no record keeps its number, so that numbers stay those of the file
        let record = Record::parse(seq as u64, line).unwrap_or_else(|e| Record {
            seq: seq as u64,
            body: Body::Log(format!("(unreadable record: {e})")),
        });
        if out.len() >= MOST_RECORDS {
            out.pop_front();
        }
        out.push_back(record);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn folder(name: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("mrs-registry-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).expect("a directory");
        std::fs::canonicalize(dir).expect("a path")
    }

    /// A shell script stands in for the solver: it prints what it is given, a step and the
    /// end, and waits for a word if the input says so.
    fn stand_in(dir: &Path) -> PathBuf {
        let file = dir.join("solver.sh");
        let script = "#!/bin/sh\n\
            echo \"args: $*\"\n\
            if grep -q wait \"$2\"; then read word; echo \"got $word\"; fi\n\
            if grep -q fail \"$2\"; then echo broken >&2; exit 3; fi\n\
            printf '\\036{\"kind\":\"step\",\"step\":1,\"time\":1,\"dt\":1}\\n'\n\
            printf '\\036{\"kind\":\"finished\",\"ok\":true}\\n'\n";
        std::fs::write(&file, script).expect("written");
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            std::fs::set_permissions(&file, std::fs::Permissions::from_mode(0o755)).expect("mode");
        }
        file
    }

    fn open(dir: &Path, at_once: usize) -> Registry {
        Registry::open(Config {
            root: dir.to_path_buf(),
            solver: stand_in(dir),
            at_once,
            upstream: Vec::new(),
        })
        .expect("opens")
    }

    fn text(name: &str, text: &str) -> Request {
        Request {
            input: Source::Text {
                name: name.into(),
                text: text.into(),
            },
            ..Request::file("")
        }
    }

    fn wait(r: &Registry, id: &str) -> (Info, Vec<Record>) {
        let mut all = Vec::new();
        let mut from = 0;
        for _ in 0..200 {
            let page = r
                .records(id, from, Duration::from_millis(100))
                .expect("records");
            all.extend(page.records);
            from = page.next;
            if page.over {
                return (r.get(id).expect("the run"), all);
            }
        }
        panic!("run {id} does not end: {all:?}");
    }

    #[test]
    fn a_run_has_a_folder_a_stream_and_provenance() {
        let dir = folder("one");
        std::fs::write(dir.join("a.i"), "[Mesh]\n[]\n").expect("written");
        let r = open(&dir, 1);
        let mut request = Request::file("a.i");
        request.overrides = vec!["Mesh/nx=3".into()];
        let made = r.create(request).expect("made");
        assert_eq!(made.id, "r0001");
        assert_eq!(made.sha256, crate::sha256::hex(b"[Mesh]\n[]\n"));
        let (info, records) = wait(&r, &made.id);
        assert_eq!(info.status, Status::Finished, "{info:?}");
        assert_eq!(info.exit_code, Some(0));
        assert!(info.started.is_some() && info.ended.is_some());
        // numbers without gaps; states first and last; the event and the console in between
        assert!(records.iter().enumerate().all(|(i, r)| r.seq == i as u64));
        let kinds: Vec<&str> = records.iter().map(Record::kind).collect();
        assert_eq!(
            kinds,
            ["status", "status", "log", "step", "finished", "status"]
        );
        let Body::Log(line) = &records[2].body else {
            panic!()
        };
        // the file is solved where it is; its results are sent to the folder of the run
        let base = info.folder.join("a_out");
        let wanted = format!(
            "args: -i {} Mesh/nx=3 Outputs/file_base={} --events",
            dir.join("a.i").display(),
            base.display()
        );
        assert_eq!(line, &wanted);
        let names: Vec<String> = r
            .files(&info.id)
            .expect("files")
            .into_iter()
            .map(|f| f.name)
            .collect();
        assert_eq!(names, ["a.i", "events.jsonl", "log.txt", "run.json"]);
        let kept = std::fs::read_to_string(r.file(&info.id, "run.json").expect("a file"));
        let kept: Value = serde_json::from_str(&kept.expect("read")).expect("JSON");
        assert_eq!(Info::from_json(&kept).expect("an info"), info);
        for outside in ["../r0001/a.i", "/etc/passwd", "", "missing.e"] {
            assert!(r.file(&info.id, outside).is_err(), "{outside}");
        }
        let audit = std::fs::read_to_string(dir.join(OWN).join("audit.log")).expect("a log");
        assert!(
            audit.contains("\"call\":\"create\"") && audit.contains(&info.sha256),
            "{audit}"
        );

        // the same folder opened again lists the run with its records
        r.close(Duration::from_secs(5));
        let again = open(&dir, 1);
        assert_eq!(again.list(), vec![info.clone()]);
        let page = again.records(&info.id, 0, Duration::ZERO).expect("records");
        assert_eq!((page.records, page.over), (records, true));
        assert_eq!(again.create(text("b.i", "")).expect("made").id, "r0002");
        again.close(Duration::from_secs(5));
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn runs_wait_their_turn_and_can_be_cancelled() {
        let dir = folder("queue");
        let r = open(&dir, 1);
        let first = r.create(text("first.i", "wait")).expect("made");
        let second = r.create(text("second.i", "wait")).expect("made");
        let third = r.create(text("third.i", "")).expect("made");
        let fourth = r.create(text("fourth.i", "fail")).expect("made");
        // only one at a time: the first is started, the others wait in their order
        let states = |r: &Registry| r.list().iter().map(|i| i.status).collect::<Vec<_>>();
        assert_eq!(
            states(&r),
            [
                Status::Running,
                Status::Queued,
                Status::Queued,
                Status::Queued
            ]
        );
        assert!(r.checkpoint(&second.id).is_err());
        // a run that waits is taken out of the queue
        assert_eq!(
            r.cancel(&second.id, false).expect("cancelled").status,
            Status::Cancelled
        );
        // the first is told to stop, and ends as cancelled
        r.cancel(&first.id, false).expect("asked");
        let (info, records) = wait(&r, &first.id);
        assert_eq!(info.status, Status::Cancelled);
        assert!(
            records.contains(&Record {
                seq: 3,
                body: Body::Log("got stop".into())
            }),
            "{records:?}"
        );
        let (third, _) = wait(&r, &third.id);
        let (fourth, _) = wait(&r, &fourth.id);
        assert_eq!(third.status, Status::Finished);
        assert_eq!((fourth.status, fourth.exit_code), (Status::Failed, Some(3)));
        assert!(fourth.message.ends_with("broken"), "{}", fourth.message);
        // in the order they were made
        assert!(first.created <= third.created);
        assert!(info.ended <= third.started && third.ended <= fourth.started);
        assert_eq!(r.get(&second.id).expect("the run").started, None);
        // a run that waits for a word for ever is ended by force
        let stuck = r.create(text("stuck.i", "wait")).expect("made");
        r.cancel(&stuck.id, true).expect("asked");
        assert_eq!(wait(&r, &stuck.id).0.status, Status::Cancelled);
        assert!(r.cancel("r9999", false).is_err() && r.get("nine").is_err());
        let audit = std::fs::read_to_string(dir.join(OWN).join("audit.log")).expect("a log");
        assert_eq!(audit.matches("\"call\":\"cancel\"").count(), 3, "{audit}");
        assert_eq!(audit.matches("\"call\":\"create\"").count(), 5, "{audit}");
        r.close(Duration::from_secs(5));
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn what_is_asked_wrongly_is_refused() {
        let dir = folder("refused");
        let outside = folder("refused-outside");
        std::fs::write(outside.join("o.i"), "").expect("written");
        std::fs::write(dir.join("a.i"), "").expect("written");
        let r = open(&dir, 1);
        let up = format!(
            "../{}/o.i",
            outside.file_name().unwrap_or_default().to_string_lossy()
        );
        for file in [up.as_str(), "/etc/hosts", "missing.i", ""] {
            assert!(r.create(Request::file(file)).is_err(), "{file}");
        }
        for name in ["../a.i", "a", ".i", "a b.i", "a.sh"] {
            assert!(r.create(text(name, "")).is_err(), "{name}");
        }
        for o in ["--mesh-only", "-i", "nothing", "a=1\nb=2"] {
            let mut request = Request::file("a.i");
            request.overrides = vec![o.into()];
            assert!(r.create(request).is_err(), "{o}");
        }
        // the upstream engine only with an executable that the service was given
        let mut request = Request::file("a.i");
        request.engine = Engine::Upstream;
        let e = r.create(request.clone()).expect_err("no executable");
        assert!(e.message.contains("--upstream-exe"), "{e}");
        request.upstream_exe = Some("/bin/sh".into());
        assert!(r.create(request.clone()).is_err());
        request.engine = Engine::Native;
        assert!(r.create(request).is_err());
        assert!(r.list().is_empty());
        r.close(Duration::from_secs(1));
        assert!(r.create(Request::file("a.i")).is_err());
        let _ = std::fs::remove_dir_all(&dir);
        let _ = std::fs::remove_dir_all(&outside);
    }

    #[test]
    fn records_survive_their_text() {
        let all = [
            Body::Event(Event::Nonlinear {
                iteration: 2,
                norm: 1e-9,
            }),
            Body::Log("a \"line\"\twith {\"kind\":\"status\"}".into()),
            Body::Status(Status::Cancelled),
        ];
        for (seq, body) in all.into_iter().enumerate() {
            let r = Record {
                seq: seq as u64,
                body,
            };
            assert_eq!(Record::parse(r.seq, &r.data()).expect("parses"), r);
        }
        assert!(Record::parse(0, "{\"kind\":\"status\",\"status\":\"lost\"}").is_err());
        assert!(Record::parse(0, "{\"kind\":\"shell\"}").is_err());
    }
}

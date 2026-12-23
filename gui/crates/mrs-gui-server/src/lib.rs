// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE (python/peacock) at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Runs, files and versions behind the graphical front end.
//!
//! Corresponds to `Execute` of Peacock. A solver is a child process, so that its end, good or
//! bad, never takes the front end with it. All files are below one folder; a path that leads
//! out of it is refused. Requests that change something are written to `.moose-rs/log.txt`.
#![forbid(unsafe_code)]

pub mod web;

use mrs_gui_core::chart::Table;
use mrs_gui_core::document::{Document, is_name};
use mrs_gui_core::field::{Request, Results, Scene};
use mrs_gui_core::progress::{Progress, expected_steps, plain};
use mrs_gui_core::protocol::*;
use mrs_gui_core::study::Study;
use std::collections::VecDeque;
use std::io::{BufRead, BufReader, Write};
use std::path::{Component, Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::sync::{Arc, Mutex, MutexGuard, PoisonError};
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

/// Folder for what this program keeps for itself.
const OWN: &str = ".moose-rs";
/// Lines of output kept for each run.
const MOST_LINES: usize = 100_000;
/// Lines sent at once.
const MOST_SENT: usize = 5_000;
/// Largest text file that is read or written.
const MOST_TEXT: u64 = 50 << 20;
/// Longest time for a check or a mesh.
const PATIENCE: Duration = Duration::from_secs(300);
/// Result files kept in memory.
const MOST_RESULTS: usize = 4;

type Reply<T> = Result<T, String>;

fn lock<T>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    // the data are complete after every statement, also when another thread has failed
    m.lock().unwrap_or_else(PoisonError::into_inner)
}

struct Job {
    run: Run,
    lines: VecDeque<String>,
    /// Lines that are gone from the front.
    dropped: usize,
    start: Instant,
    began: SystemTime,
    child: Option<Child>,
    stopped: bool,
    /// Beginning of the names of the result files.
    base: PathBuf,
}

struct Inner {
    root: PathBuf,
    solver: PathBuf,
    jobs: Mutex<Vec<Arc<Mutex<Job>>>>,
    studies: Mutex<Vec<StudyState>>,
    results: Mutex<VecDeque<(PathBuf, SystemTime, u64, Arc<Results>)>>,
    schema: Mutex<Option<String>>,
}

/// The service. Clones share their state.
#[derive(Clone)]
pub struct Service(Arc<Inner>);

fn seconds() -> u64 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| d.as_secs())
}

/// The solver to use: the one given, `MOOSE_RS_SOLVER`, one beside this program, or one in the
/// search path (`utils/ExeFinder.py`).
pub fn find_solver(given: Option<PathBuf>) -> PathBuf {
    let name = format!("moose-rs{}", std::env::consts::EXE_SUFFIX);
    let beside = std::env::current_exe()
        .ok()
        .and_then(|p| Some(p.parent()?.join(&name)));
    (given.or_else(|| std::env::var_os("MOOSE_RS_SOLVER").map(PathBuf::from)))
        .or(beside.filter(|p| p.is_file()))
        .unwrap_or_else(|| PathBuf::from(name))
}

impl Service {
    pub fn new(root: &Path, solver: PathBuf) -> Reply<Self> {
        let root = std::fs::canonicalize(root).map_err(|e| format!("{}: {e}", root.display()))?;
        // a relative path would change its meaning with the folder of a run
        let solver = match solver.components().count() > 1 {
            true => std::fs::canonicalize(&solver).unwrap_or(solver),
            false => solver,
        };
        Ok(Self(Arc::new(Inner {
            root,
            solver,
            jobs: Mutex::default(),
            studies: Mutex::default(),
            results: Mutex::default(),
            schema: Mutex::default(),
        })))
    }

    pub fn root(&self) -> &Path {
        &self.0.root
    }

    /// The place of a file below the folder of the service.
    fn place(&self, file: &str) -> Reply<PathBuf> {
        let refuse = || format!("'{file}' is outside of the folder of this program");
        let path = Path::new(file);
        let plain = |c: Component| matches!(c, Component::Normal(_) | Component::CurDir);
        if !path.components().all(plain) || file.contains('\0') {
            return Err(refuse());
        }
        let full = self.0.root.join(path);
        // links are followed for the part that exists
        let mut there = full.as_path();
        let real = loop {
            match std::fs::canonicalize(there) {
                Ok(p) => break p,
                Err(_) if std::fs::symlink_metadata(there).is_ok() => return Err(refuse()),
                Err(_) => there = there.parent().ok_or_else(refuse)?,
            }
        };
        match real.starts_with(&self.0.root) {
            true => Ok(full),
            false => Err(refuse()),
        }
    }
    fn relative(&self, path: &Path) -> String {
        let p = path.strip_prefix(&self.0.root).unwrap_or(path);
        p.to_string_lossy().replace('\\', "/")
    }

    fn log(&self, ask: &Ask) {
        let mut v = serde_json::to_value(ask).unwrap_or_default();
        // texts are in the files
        for inner in v.as_object_mut().into_iter().flat_map(|o| o.values_mut()) {
            if let Some(t) = inner.get_mut("text") {
                *t = format!("{} bytes", t.as_str().map_or(0, str::len)).into();
            }
        }
        let folder = self.0.root.join(OWN);
        let line = format!("{} {v}\n", seconds());
        let written = std::fs::create_dir_all(&folder).and_then(|()| {
            std::fs::OpenOptions::new()
                .create(true)
                .append(true)
                .open(folder.join("log.txt"))?
                .write_all(line.as_bytes())
        });
        if let Err(e) = written {
            eprintln!("the log cannot be written: {e}");
        }
    }

    /// Answers a request. This may take long; do not call it from a thread that draws.
    pub fn ask(&self, ask: Ask) -> Reply<Answer> {
        if ask.changes() {
            self.log(&ask);
        }
        Ok(match ask {
            Ask::Hello => Answer::Hello(self.hello()),
            Ask::Schema => Answer::Text(self.schema()?),
            Ask::List { folder } => Answer::Folder(self.list(&folder)?),
            Ask::Read { file } => Answer::Text(read(&self.place(&file)?)?),
            Ask::Write { file, text } => {
                self.write(&file, &text)?;
                Answer::Done
            }
            Ask::Check { file, text } => {
                let args = ["--check-input".to_string()];
                Answer::Checked(self.try_input(&file, &text, &args)?)
            }
            Ask::Mesh { file, text } => Answer::File(self.mesh(&file, &text)?),
            Ask::Run { file, options } => Answer::Started(self.run(&file, &options)?),
            Ask::Stop { run } => {
                self.stop(run)?;
                Answer::Done
            }
            Ask::Runs => {
                let jobs = lock(&self.0.jobs).clone();
                Answer::Runs(jobs.iter().map(|j| self.state(j)).collect())
            }
            Ask::Follow { run, from } => Answer::Followed(self.follow(run, from)?),
            Ask::Contents { file } => Answer::Contents(self.results(&file)?.contents()),
            Ask::History {
                file,
                variable,
                on,
                index,
            } => Answer::History(self.results(&file)?.history(&variable, on, index)),
            Ask::Difference { file, other } => {
                Answer::Difference(self.results(&file)?.difference(&*self.results(&other)?)?)
            }
            Ask::Table { file } => Answer::Table(Table::parse(&read(&self.place(&file)?)?)),
            Ask::StartStudy {
                file,
                study,
                options,
            } => {
                self.study(&file, study, options)?;
                Answer::Done
            }
            Ask::Studies => Answer::Studies(self.studies()),
            Ask::Versions { file } => Answer::Versions(self.versions(&file)?),
            Ask::SaveVersion { file, text, note } => {
                Answer::Version(self.save_version(&file, text, note)?)
            }
            Ask::ReadVersion { file, number } => Answer::Version(self.version(&file, number)?),
        })
    }

    /// What of a result file is shown.
    pub fn scene(&self, file: &str, request: &Request) -> Reply<Scene> {
        Ok(self.results(file)?.scene(request))
    }

    fn hello(&self) -> Hello {
        let found = Command::new(&self.0.solver)
            .arg("--version")
            .stdin(Stdio::null())
            .output();
        Hello {
            folder: self.0.root.display().to_string(),
            solver: self.0.solver.display().to_string(),
            problem: found.err().map(|e| {
                format!(
                    "The solver '{}' cannot be started ({e}). Build it with 'cargo build --release -p mrs-cli' and name it with --solver or MOOSE_RS_SOLVER.",
                    self.0.solver.display()
                )
            }),
            version: env!("CARGO_PKG_VERSION").into(),
        }
    }

    fn schema(&self) -> Reply<String> {
        let mut known = lock(&self.0.schema);
        if let Some(s) = &*known {
            return Ok(s.clone());
        }
        let out = Command::new(&self.0.solver)
            .arg("--json")
            .stdin(Stdio::null())
            .output()
            .map_err(|e| format!("the solver cannot be started: {e}"))?;
        if !out.status.success() {
            return Err("the solver does not describe its classes".into());
        }
        let text = String::from_utf8_lossy(&out.stdout).into_owned();
        *known = Some(text.clone());
        Ok(text)
    }

    fn list(&self, folder: &str) -> Reply<Vec<Entry>> {
        let dir = self.place(folder)?;
        let read = std::fs::read_dir(&dir).map_err(|e| format!("{folder}: {e}"))?;
        let mut out: Vec<Entry> = (read.filter_map(Result::ok))
            .filter_map(|e| {
                let name = e.file_name().into_string().ok()?;
                let m = std::fs::metadata(e.path()).ok()?;
                (!name.starts_with('.')).then_some(Entry {
                    name,
                    is_folder: m.is_dir(),
                    size: m.len(),
                })
            })
            .collect();
        out.sort_by_key(|e| (!e.is_folder, e.name.to_lowercase()));
        Ok(out)
    }

    fn write(&self, file: &str, text: &str) -> Reply<()> {
        let to = self.place(file)?;
        if text.len() as u64 > MOST_TEXT {
            return Err("the text is too long".into());
        }
        let folder = to.parent().ok_or("a file name is missing")?;
        let name = to.file_name().ok_or("a file name is missing")?;
        std::fs::create_dir_all(folder).map_err(|e| e.to_string())?;
        // a failure half way leaves the old file
        let part = folder.join(format!(".{}.part", name.to_string_lossy()));
        std::fs::write(&part, text)
            .and_then(|()| std::fs::rename(&part, &to))
            .map_err(|e| format!("{file}: {e}"))
    }

    /// Starts the solver with a text that need not be saved, and waits for its end.
    fn try_input(&self, file: &str, text: &str, args: &[String]) -> Reply<Checked> {
        let place = self.place(file)?;
        let folder = place.parent().unwrap_or(&self.0.root).to_path_buf();
        let stem = place
            .file_stem()
            .unwrap_or_default()
            .to_string_lossy()
            .into_owned();
        // beside the input, so that names of files in it keep their meaning
        static COUNT: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
        let n = COUNT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let copy = folder.join(format!(".{stem}.{}-{n}.i", std::process::id()));
        std::fs::write(&copy, text).map_err(|e| format!("{file}: {e}"))?;
        let done = self.wait_for(&copy, &folder, args);
        let _ = std::fs::remove_file(&copy);
        let mut done = done?;
        // messages name the file that the user knows
        let known = copy
            .file_name()
            .unwrap_or_default()
            .to_string_lossy()
            .into_owned();
        let name = place
            .file_name()
            .unwrap_or_default()
            .to_string_lossy()
            .into_owned();
        done.output = done.output.replace(&known, &name);
        Ok(done)
    }

    fn wait_for(&self, input: &Path, folder: &Path, args: &[String]) -> Reply<Checked> {
        let mut child = Command::new(&self.0.solver)
            .arg("-i")
            .arg(input.file_name().unwrap_or_default())
            .args(args)
            .current_dir(folder)
            .stdin(Stdio::null())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .map_err(|e| format!("the solver cannot be started: {e}"))?;
        // both are read at once, because a full pipe would stop the solver
        let read_all = |r: Option<Box<dyn std::io::Read + Send>>| {
            std::thread::spawn(move || {
                let mut v = Vec::new();
                if let Some(mut r) = r {
                    let _ = r.read_to_end(&mut v);
                }
                String::from_utf8_lossy(&v).into_owned()
            })
        };
        let out = read_all(child.stdout.take().map(|r| Box::new(r) as _));
        let err = read_all(child.stderr.take().map(|r| Box::new(r) as _));
        let start = Instant::now();
        let status = loop {
            match child.try_wait().map_err(|e| e.to_string())? {
                Some(s) => break Some(s),
                None if start.elapsed() > PATIENCE => {
                    let _ = child.kill();
                    let _ = child.wait();
                    break None;
                }
                None => std::thread::sleep(Duration::from_millis(15)),
            }
        };
        let text = out.join().unwrap_or_default() + &err.join().unwrap_or_default();
        Ok(Checked {
            ok: status.is_some_and(|s| s.success()),
            output: match status {
                Some(_) => plain(&text.replace('\n', "\u{0}")).replace('\u{0}', "\n"),
                None => format!("{text}\nstopped after {} s", PATIENCE.as_secs()),
            },
        })
    }

    fn mesh(&self, file: &str, text: &str) -> Reply<String> {
        let folder = self.0.root.join(OWN).join("mesh");
        std::fs::create_dir_all(&folder).map_err(|e| e.to_string())?;
        let to = folder.join(file.replace(['/', '\\'], "_") + ".e");
        let args = ["--mesh-only".to_string(), to.display().to_string()];
        let done = self.try_input(file, text, &args)?;
        if !done.ok {
            let mut p = Progress::default();
            done.output.lines().for_each(|l| p.read(l));
            return Err(p.error.unwrap_or(done.output));
        }
        Ok(self.relative(&to))
    }

    fn results(&self, file: &str) -> Reply<Arc<Results>> {
        let path = self.place(file)?;
        let m = std::fs::metadata(&path).map_err(|e| format!("{file}: {e}"))?;
        let time = m.modified().unwrap_or(UNIX_EPOCH);
        let same = |r: &(PathBuf, SystemTime, u64, Arc<Results>)| {
            r.0 == path && r.1 == time && r.2 == m.len()
        };
        if let Some(r) = lock(&self.0.results).iter().find(|r| same(r)) {
            return Ok(r.3.clone());
        }
        let new = Arc::new(Results::read(&path).map_err(|e| e.to_string())?);
        let mut kept = lock(&self.0.results);
        kept.retain(|r| r.0 != path);
        kept.push_front((path, time, m.len(), new.clone()));
        kept.truncate(MOST_RESULTS);
        Ok(new)
    }

    // ---- runs ----

    fn run(&self, file: &str, options: &RunOptions) -> Reply<RunId> {
        allowed(file, options)?;
        let input = self.place(file)?;
        let doc = Document::new(read(&input)?);
        let busy = lock(&self.0.jobs).iter().any(|j| {
            let j = lock(j);
            j.run.file == file && !j.run.state.is_over()
        });
        if busy {
            return Err(format!("'{file}' is running already"));
        }
        let folder = input.parent().unwrap_or(&self.0.root).to_path_buf();
        let stem = input.file_stem().unwrap_or_default();
        let base = match doc.value("Outputs/file_base") {
            Some(b) => folder.join(b),
            None => folder.join(stem),
        };
        let job = self.queue(file, &folder, base, options, expected_steps(&doc));
        self.start(&job)?;
        Ok(lock(&job).run.id)
    }

    fn queue(
        &self,
        file: &str,
        folder: &Path,
        base: PathBuf,
        options: &RunOptions,
        expected: Option<usize>,
    ) -> Arc<Mutex<Job>> {
        let name = Path::new(file).file_name().unwrap_or_default();
        let mut args = vec!["-i".to_string(), name.to_string_lossy().into_owned()];
        if options.threads > 0 {
            args.push(format!("--n-threads={}", options.threads));
        }
        if options.csv {
            args.push("Outputs/csv=true".into());
        }
        args.extend(options.arguments.iter().filter(|a| !a.is_empty()).cloned());
        if options.recover {
            args.push("--recover".into());
        }
        let mut jobs = lock(&self.0.jobs);
        let job = Arc::new(Mutex::new(Job {
            run: Run {
                id: jobs.len() as u64 + 1,
                file: file.to_string(),
                folder: self.relative(folder),
                command: args.join("\n"),
                state: State::Waiting,
                exit_code: None,
                seconds: 0.0,
                progress: Progress::new(expected),
                files: Vec::new(),
            },
            lines: VecDeque::new(),
            dropped: 0,
            start: Instant::now(),
            began: SystemTime::now(),
            child: None,
            stopped: false,
            base,
        }));
        jobs.push(job.clone());
        job
    }

    /// Starts a waiting run; threads read its output until it ends.
    fn start(&self, job: &Arc<Mutex<Job>>) -> Reply<()> {
        let mut j = lock(job);
        if j.stopped {
            return Ok(());
        }
        let folder = self.0.root.join(&j.run.folder);
        let args: Vec<String> = j.run.command.lines().map(str::to_string).collect();
        let spawned = Command::new(&self.0.solver)
            .args(&args)
            .current_dir(folder)
            .stdin(Stdio::null())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn();
        let mut child = match spawned {
            Ok(c) => c,
            Err(e) => {
                let m = format!("the solver cannot be started: {e}");
                j.run.state = State::Failed;
                j.run.progress.error = Some(m.clone());
                return Err(m);
            }
        };
        j.start = Instant::now();
        // clocks of file systems may be coarse
        j.began = SystemTime::now() - Duration::from_secs(1);
        j.run.state = State::Running;
        let (out, err) = (child.stdout.take(), child.stderr.take());
        j.child = Some(child);
        drop(j);
        let reader = |r: Option<Box<dyn std::io::Read + Send>>| {
            let job = job.clone();
            std::thread::spawn(move || {
                let Some(r) = r else { return };
                let mut r = BufReader::new(r);
                let mut bytes = Vec::new();
                while matches!(r.read_until(b'\n', &mut bytes), Ok(n) if n > 0) {
                    let line = String::from_utf8_lossy(&bytes);
                    let line = plain(line.trim_end_matches('\n'));
                    let mut j = lock(&job);
                    j.run.progress.read(&line);
                    j.lines.push_back(line);
                    if j.lines.len() > MOST_LINES {
                        j.lines.pop_front();
                        j.dropped += 1;
                    }
                    bytes.clear();
                }
            })
        };
        let threads = [
            reader(out.map(|r| Box::new(r) as _)),
            reader(err.map(|r| Box::new(r) as _)),
        ];
        let job = job.clone();
        std::thread::spawn(move || {
            for t in threads {
                let _ = t.join();
            }
            loop {
                let mut j = lock(&job);
                let done = match j.child.as_mut().map(Child::try_wait) {
                    Some(Ok(None)) => None,
                    Some(Ok(Some(s))) => Some(s.code()),
                    _ => Some(None),
                };
                if let Some(code) = done {
                    j.run.exit_code = code;
                    j.run.seconds = j.start.elapsed().as_secs_f64();
                    j.child = None;
                    j.run.state = match code {
                        _ if j.stopped => State::Stopped,
                        Some(0) => State::Finished,
                        _ => State::Failed,
                    };
                    return;
                }
                drop(j);
                std::thread::sleep(Duration::from_millis(10));
            }
        });
        Ok(())
    }

    fn job(&self, id: RunId) -> Reply<Arc<Mutex<Job>>> {
        let i = usize::try_from(id).ok().and_then(|i| i.checked_sub(1));
        let job = i.and_then(|i| lock(&self.0.jobs).get(i).cloned());
        job.ok_or_else(|| format!("there is no run {id}"))
    }

    /// Asks the solver to end, and ends it after a second (`JobRunner.kill`).
    fn stop(&self, id: RunId) -> Reply<()> {
        let job = self.job(id)?;
        let mut j = lock(&job);
        j.stopped = true;
        match &j.child {
            None => {
                if !j.run.state.is_over() {
                    j.run.state = State::Stopped;
                }
                return Ok(());
            }
            Some(c) => {
                if cfg!(unix) {
                    let pid = c.id().to_string();
                    let _ = Command::new("kill").args(["-TERM", &pid]).status();
                }
            }
        }
        drop(j);
        std::thread::spawn(move || {
            std::thread::sleep(Duration::from_secs(1));
            if let Some(c) = lock(&job).child.as_mut() {
                let _ = c.kill();
            }
        });
        Ok(())
    }

    /// Stops all runs, before the program ends.
    pub fn stop_all(&self) {
        for j in lock(&self.0.jobs).iter() {
            let mut j = lock(j);
            j.stopped = true;
            if let Some(c) = j.child.as_mut() {
                let _ = c.kill();
            }
        }
    }

    fn state(&self, job: &Arc<Mutex<Job>>) -> Run {
        let (mut run, base, began) = {
            let j = lock(job);
            let mut run = j.run.clone();
            if run.state == State::Running {
                run.seconds = j.start.elapsed().as_secs_f64();
            }
            (run, j.base.clone(), j.began)
        };
        if run.state != State::Waiting {
            run.files = self.files(&base, began);
        }
        run
    }

    /// Result files whose names begin like `base`, written since a time.
    fn files(&self, base: &Path, since: SystemTime) -> Vec<String> {
        let stem = base
            .file_name()
            .unwrap_or_default()
            .to_string_lossy()
            .into_owned();
        let Some(Ok(dir)) = base.parent().map(std::fs::read_dir) else {
            return Vec::new();
        };
        let mut out: Vec<String> = (dir.filter_map(Result::ok))
            .filter(|e| {
                let name = e.file_name().to_string_lossy().into_owned();
                let kind = [".e", ".csv", ".exo"].iter().any(|k| name.ends_with(k));
                let rest = name.strip_prefix(&stem);
                let own = rest.is_some_and(|r| r.starts_with(['.', '_', '-']));
                let new = || {
                    e.metadata()
                        .and_then(|m| m.modified())
                        .is_ok_and(|t| t >= since)
                };
                kind && own && new()
            })
            .map(|e| self.relative(&e.path()))
            .collect();
        out.sort();
        out
    }

    fn follow(&self, id: RunId, from: usize) -> Reply<Followed> {
        let job = self.job(id)?;
        let run = self.state(&job);
        let j = lock(&job);
        let first = from.max(j.dropped);
        let lines = j.lines.iter().skip(first - j.dropped);
        Ok(Followed {
            run,
            first,
            lines: lines.take(MOST_SENT).cloned().collect(),
        })
    }

    // ---- studies ----

    fn study(&self, file: &str, study: Study, options: RunOptions) -> Reply<()> {
        allowed(file, &options)?;
        let named = |p: &str| p.split('/').all(is_name);
        if let Some(s) = study.sweeps.iter().find(|s| !named(&s.path)) {
            return Err(format!("'{}' is not the name of a parameter", s.path));
        }
        if study
            .sweeps
            .iter()
            .flat_map(|s| &s.values)
            .any(|v| v.contains('\n'))
        {
            return Err("a value has several lines".into());
        }
        let input = self.place(file)?;
        let doc = Document::new(read(&input)?);
        let cases = study.cases()?;
        let folder = input.parent().unwrap_or(&self.0.root).to_path_buf();
        let mut studies = lock(&self.0.studies);
        let id = studies.len() as u64 + 1;
        // a number of an earlier session is not used again
        let own = self.0.root.join(OWN).join("studies");
        let place = (1..)
            .map(|i| own.join(i.to_string()))
            .find(|p| !p.exists())
            .ok_or("no place for the study")?;
        let mut jobs = Vec::new();
        let mut state = StudyState {
            id,
            file: file.to_string(),
            study: study.clone(),
            cases: Vec::new(),
        };
        for (i, values) in cases.into_iter().enumerate() {
            let at = place.join((i + 1).to_string());
            std::fs::create_dir_all(&at).map_err(|e| e.to_string())?;
            let base = at.join("out");
            let mut o = options.clone();
            o.csv = true;
            for (s, v) in study.sweeps.iter().zip(&values) {
                let v = mrs_gui_core::document::quote(v);
                o.arguments.push(format!("{}={v}", s.path));
            }
            o.arguments
                .push(format!("Outputs/file_base={}", base.display()));
            let job = self.queue(file, &folder, base, &o, expected_steps(&doc));
            state.cases.push(Case {
                values,
                run: lock(&job).run.id,
                state: State::Waiting,
                results: Vec::new(),
            });
            jobs.push(job);
        }
        studies.push(state);
        let service = self.clone();
        std::thread::spawn(move || {
            for job in jobs {
                if service.start(&job).is_err() {
                    continue;
                }
                while !lock(&job).run.state.is_over() {
                    std::thread::sleep(Duration::from_millis(20));
                }
            }
        });
        Ok(())
    }

    fn studies(&self) -> Vec<StudyState> {
        let mut studies = lock(&self.0.studies).clone();
        for c in studies.iter_mut().flat_map(|s| &mut s.cases) {
            let Ok(job) = self.job(c.run) else { continue };
            let (state, base) = {
                let j = lock(&job);
                (j.run.state, j.base.clone())
            };
            c.state = state;
            if state == State::Finished {
                let t = read(&base.with_extension("csv")).unwrap_or_default();
                let t = Table::parse(&t);
                c.results = (t.names.iter().zip(&t.columns))
                    .filter(|(n, _)| *n != "time")
                    .filter_map(|(n, v)| Some((n.clone(), *v.last()?)))
                    .collect();
            }
        }
        studies
    }

    // ---- versions ----

    fn version_folder(&self, file: &str) -> Reply<PathBuf> {
        self.place(file)?;
        let name: Vec<&str> = file
            .split('/')
            .filter(|s| !s.is_empty() && *s != ".")
            .collect();
        // `a/b` and `a_b` must not meet
        let name = name
            .join("/")
            .replace('%', "%25")
            .replace(['/', '\\'], "%2F");
        Ok(self.0.root.join(OWN).join("versions").join(name))
    }

    fn versions(&self, file: &str) -> Reply<Vec<Version>> {
        let Ok(dir) = std::fs::read_dir(self.version_folder(file)?) else {
            return Ok(Vec::new());
        };
        let mut out: Vec<Version> = (dir.filter_map(Result::ok))
            .filter_map(|e| serde_json::from_str(&read(&e.path()).ok()?).ok())
            .map(|v: Version| Version {
                text: String::new(),
                ..v
            })
            .collect();
        out.sort_by_key(|v| std::cmp::Reverse(v.number));
        Ok(out)
    }

    fn save_version(&self, file: &str, text: String, note: String) -> Reply<Version> {
        let folder = self.version_folder(file)?;
        std::fs::create_dir_all(&folder).map_err(|e| e.to_string())?;
        let last = self.versions(file)?.first().map_or(0, |v| v.number);
        let v = Version {
            number: last + 1,
            saved: seconds(),
            note,
            text,
        };
        let to = folder.join(format!("{:06}.json", v.number));
        let body = serde_json::to_string(&v).map_err(|e| e.to_string())?;
        // an existing version is never overwritten
        std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(to)
            .and_then(|mut f| f.write_all(body.as_bytes()))
            .map_err(|e| e.to_string())?;
        Ok(Version {
            text: String::new(),
            ..v
        })
    }

    fn version(&self, file: &str, number: usize) -> Reply<Version> {
        let path = self.version_folder(file)?.join(format!("{number:06}.json"));
        serde_json::from_str(&read(&path)?).map_err(|e| e.to_string())
    }
}

/// Further arguments can only set parameters; none of them is an option of the program.
fn allowed(file: &str, options: &RunOptions) -> Reply<()> {
    let fits = |a: &str| {
        let name = a.split_once('=').map(|x| x.0.trim_end_matches(':'));
        !a.contains('\n') && name.is_some_and(|n| !n.starts_with('-') && n.split('/').all(is_name))
    };
    if file.contains('\n') {
        return Err("the name of the file has several lines".into());
    }
    match options.arguments.iter().find(|a| !a.is_empty() && !fits(a)) {
        Some(a) => Err(format!(
            "'{a}' does not have the form Block/parameter=value"
        )),
        None => Ok(()),
    }
}

fn read(path: &Path) -> Reply<String> {
    let name = || path.file_name().unwrap_or_default().to_string_lossy();
    let m = std::fs::metadata(path).map_err(|e| format!("{}: {e}", name()))?;
    if m.len() > MOST_TEXT {
        return Err(format!("{} is too large to be shown as text", name()));
    }
    let bytes = std::fs::read(path).map_err(|e| format!("{}: {e}", name()))?;
    Ok(String::from_utf8_lossy(&bytes).into_owned())
}

// This file is part of moose-rs, a Rust port of the MOOSE framework (https://mooseframework.inl.gov).
// Derived from MOOSE at the commit in PORTING.toml; see COPYRIGHT for the upstream notice.
// Ported to Rust by the Gaussian R&D Team. Licensed under LGPL 2.1, see LICENSE.

//! Execution of test cases.

use crate::compare::{
    Commands, CsvOptions, ExoOptions, JsonOptions, Report, Tol, csvdiff, exodiff, jsondiff,
};
use crate::spec::{Case, cases, shell_words};
use mrs_core::{Error, Result};
use rayon::prelude::*;
use regex::RegexBuilder;
use serde_json::json;
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

/// Text that an executable prints when an input needs a feature that is not ported.
pub const NOT_PORTED: &str = "*** NOT PORTED ***";

#[derive(Clone, Debug)]
pub struct Config {
    pub executable: PathBuf,
    /// Upstream tree; never written to.
    pub root: PathBuf,
    /// Directory for copies of the test directories.
    pub work: PathBuf,
    /// Tests run at the same time.
    pub jobs: usize,
    /// Only tests whose full name contains this text.
    pub filter: Option<String>,
    /// Factor on the time limit of each test.
    pub time_factor: f64,
    /// Interrupts every run half way and recovers it, as `run_tests --recover` of MOOSE.
    pub recover: bool,
    /// Added to the arguments of every run.
    pub extra: Vec<String>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Outcome {
    Passed,
    Failed(String),
    /// The executable reported a feature that is not ported.
    NotPorted(String),
    /// Not run: the spec excludes it, or it needs something outside this runner.
    Skipped(String),
}

#[derive(Clone, Debug)]
pub struct Record {
    pub name: String,
    pub tester: String,
    pub outcome: Outcome,
    pub seconds: f64,
    /// Largest relative difference to the reference, for comparisons that passed or failed.
    pub max_rel: Option<f64>,
}

impl Record {
    pub fn to_json(&self) -> serde_json::Value {
        let (status, reason) = match &self.outcome {
            Outcome::Passed => ("passed", ""),
            Outcome::Failed(r) => ("failed", r.as_str()),
            Outcome::NotPorted(r) => ("not_ported", r.as_str()),
            Outcome::Skipped(r) => ("skipped", r.as_str()),
        };
        json!({"name": self.name, "tester": self.tester, "status": status, "reason": reason, "max_rel": self.max_rel})
    }
}

fn io(what: &Path, e: std::io::Error) -> Error {
    Error::io(format!("{}: {e}", what.display()))
}

fn spec_files(dir: &Path, out: &mut Vec<PathBuf>) -> Result<()> {
    if dir.is_file() {
        out.push(dir.to_path_buf());
        return Ok(());
    }
    for e in std::fs::read_dir(dir).map_err(|e| io(dir, e))? {
        let p = e.map_err(|e| io(dir, e))?.path();
        if p.is_dir() && !p.is_symlink() {
            spec_files(&p, out)?;
        } else if p.file_name().is_some_and(|n| n == "tests") {
            out.push(p);
        }
    }
    Ok(())
}

/// Copies a directory tree. Files are copied by the system tool, which clones them where the
/// file system can.
fn copy_tree(from: &Path, to: &Path) -> Result<()> {
    std::fs::create_dir_all(to).map_err(|e| io(to, e))?;
    let clone = if cfg!(target_os = "macos") {
        "-c"
    } else {
        "--reflink=auto"
    };
    let ok = Command::new("cp")
        .arg("-RP")
        .arg(clone)
        .arg(from.join("."))
        .arg(to)
        .status()
        .map_err(|e| io(from, e))?;
    if !ok.success() {
        return Err(Error::io(format!("cannot copy {}", from.display())));
    }
    resolve_links(from, to)
}

/// Replaces links that lead out of the copied tree by the file they point to.
fn resolve_links(from: &Path, to: &Path) -> Result<()> {
    for e in std::fs::read_dir(to).map_err(|e| io(to, e))? {
        let p = e.map_err(|e| io(to, e))?.path();
        let source = from.join(p.file_name().unwrap_or_default());
        if p.is_symlink() {
            if !p.exists() && source.is_file() {
                std::fs::remove_file(&p).map_err(|e| io(&p, e))?;
                std::fs::copy(&source, &p).map_err(|e| io(&p, e))?;
            }
        } else if p.is_dir() {
            resolve_links(&source, &p)?;
        }
    }
    Ok(())
}

/// Copies the files of other test directories that inputs and specifications name by a path
/// with `..`.
fn copy_named(from: &Path, to: &Path) -> Result<()> {
    for e in std::fs::read_dir(from).map_err(|e| io(from, e))?.flatten() {
        let p = e.path();
        if p.is_dir() && !p.is_symlink() {
            copy_named(&p, &to.join(e.file_name()))?;
        } else if p.extension().is_some_and(|x| x == "i") || e.file_name() == "tests" {
            copy_from(&p, (from, to), false)?;
        }
    }
    Ok(())
}

/// Copies the files that `file` names. Of a file from elsewhere, also those beside it.
fn copy_from(file: &Path, (from, to): (&Path, &Path), beside: bool) -> Result<()> {
    let text = String::from_utf8_lossy(&std::fs::read(file).map_err(|e| io(file, e))?).into_owned();
    let words = text.split(|c: char| c.is_whitespace() || "'\"=".contains(c));
    for w in words.filter(|w| w.starts_with("../") || beside && w.contains('.')) {
        let (source, copy) = (from.join(w), to.join(w));
        if !source.is_file() || copy.exists() {
            continue;
        }
        let Some((d, near)) = copy.parent().zip(source.parent()) else {
            continue;
        };
        std::fs::create_dir_all(d).map_err(|e| io(d, e))?;
        std::fs::copy(&source, &copy).map_err(|e| io(&copy, e))?;
        if source.extension().is_some_and(|x| x == "i") {
            copy_from(&source, (near, d), true)?;
        }
    }
    Ok(())
}

/// Runs all tests below `paths`, which are relative to the upstream root.
pub fn run(paths: &[PathBuf], cfg: &Config) -> Result<Vec<Record>> {
    let mut files = Vec::new();
    for p in paths {
        let full = cfg.root.join(p);
        if !full.exists() {
            return Err(Error::input(format!("{} does not exist", full.display())));
        }
        spec_files(&full, &mut files)?;
    }
    files.sort();
    files.dedup();
    let mut dirs: Vec<&Path> = files.iter().filter_map(|f| f.parent()).collect();
    dirs.sort();
    dirs.dedup();
    let mut copied: Vec<&Path> = Vec::new();
    for d in dirs {
        // nested test directories are part of the copy of their parent
        if !copied.iter().any(|c| d.starts_with(c)) {
            let rel = d
                .strip_prefix(&cfg.root)
                .map_err(|_| Error::input("spec outside the upstream tree"))?;
            copy_tree(d, &cfg.work.join(rel))?;
            // inputs may include files of the directory above
            if let Some((up, to)) = d.parent().zip(rel.parent()) {
                for f in std::fs::read_dir(up)
                    .map_err(|e| io(up, e))?
                    .flatten()
                    .map(|f| f.path())
                {
                    let to = cfg.work.join(to).join(f.file_name().unwrap_or_default());
                    if f.is_file() && !to.exists() {
                        std::fs::copy(&f, &to).map_err(|e| io(&f, e))?;
                    }
                }
            }
            copied.push(d);
        }
    }
    for d in &copied {
        let rel = d.strip_prefix(&cfg.root).unwrap_or(d);
        copy_named(d, &cfg.work.join(rel))?;
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(cfg.jobs)
        .build()
        .map_err(|e| Error::io(e.to_string()))?;
    let all: Vec<Result<Vec<Record>>> = pool.install(|| {
        files
            .par_iter()
            .with_max_len(1)
            .map(|f| spec(f, cfg))
            .collect()
    });
    let mut out = Vec::new();
    for r in all {
        out.extend(r?);
    }
    Ok(out)
}

/// Runs the cases of one spec in order, prerequisites first.
fn spec(file: &Path, cfg: &Config) -> Result<Vec<Record>> {
    let root = mrs_hit::parse_file(file)?;
    let rel = file
        .parent()
        .and_then(|p| p.strip_prefix(&cfg.root).ok())
        .unwrap_or(Path::new(""));
    let dir = cfg.work.join(rel);
    let prefix = rel.to_string_lossy().replace("test/tests/", "");
    let mut list = cases(&root);
    // the nearest `testroot` file gives defaults
    if let Some(f) = file
        .ancestors()
        .map(|d| d.join("testroot"))
        .find(|f| f.is_file())
    {
        let defaults = mrs_hit::parse_file(&f)?;
        for f in defaults.fields().filter(|f| f.name().starts_with("allow_")) {
            for c in &mut list {
                let v = c.params.entry(f.name().to_string());
                v.or_insert_with(|| f.text().unwrap_or_default());
            }
        }
    }
    let mut done: BTreeMap<String, bool> = BTreeMap::new();
    let mut out = Vec::new();
    let mut pending: Vec<&Case> = list.iter().collect();
    while !pending.is_empty() {
        let before = pending.len();
        let mut rest = Vec::new();
        for c in pending {
            // a prerequisite is named relative to the group or in full
            let group = c
                .name
                .rsplit_once('/')
                .map(|(g, _)| format!("{g}/"))
                .unwrap_or_default();
            let pre: Vec<String> = c
                .list("prereq")
                .into_iter()
                .filter(|p| p != "ALL")
                .map(|p| {
                    if list.iter().any(|l| l.name == p) {
                        p
                    } else {
                        format!("{group}{p}")
                    }
                })
                .collect();
            if pre
                .iter()
                .any(|p| !done.contains_key(p) && list.iter().any(|l| l.name == *p))
            {
                rest.push(c);
                continue;
            }
            let name = format!("{prefix}.{}", c.name);
            let wanted = cfg
                .filter
                .as_ref()
                .is_none_or(|f| name.contains(f.as_str()));
            let start = Instant::now();
            let (outcome, max_rel) = if !wanted {
                done.insert(c.name.clone(), true);
                continue;
            } else if pre.iter().any(|p| done.get(p) == Some(&false)) {
                (Outcome::Skipped("a prerequisite did not pass".into()), None)
            } else {
                case(c, &dir, cfg)
            };
            done.insert(c.name.clone(), outcome == Outcome::Passed);
            out.push(Record {
                name,
                tester: c.tester().to_string(),
                outcome,
                seconds: start.elapsed().as_secs_f64(),
                max_rel,
            });
        }
        if rest.len() == before {
            for c in rest {
                let outcome = Outcome::Failed("cyclic prerequisites".into());
                out.push(Record {
                    name: format!("{prefix}.{}", c.name),
                    tester: c.tester().into(),
                    outcome,
                    seconds: 0.0,
                    max_rel: None,
                });
            }
            break;
        }
        pending = rest;
    }
    Ok(out)
}

/// Spec parameters that this runner applies, or that do not affect a single serial run.
const KNOWN: &str = "type input requirement detail issues design collections prereq group \
     exodiff csvdiff check_files cli_args expect_err expect_out absent_out match_literal \
     expect_exit_code gold_dir abs_zero rel_err abs_err ratio_tol difference_tol run_sim \
     only_final_jacobian turn_off_exodus_output map partial use_old_floor custom_cmp \
     exodiff_opts ignore_columns override_columns override_abs_zero override_abs_err \
     override_rel_err comparison_file custom_columns check_not_exists file_expect_out \
     capabilities scale_refine recover restep min_parallel max_parallel min_threads \
     max_threads allow_warnings allow_deprecated allow_unused allow_test_objects valgrind \
     mesh_mode state should_execute heavy deleted skip command command_proxy timing max_time \
     delete_output_before_running jsondiff skip_keys ignored_items ignored_regex_items \
     keep_system_information keep_reporter_types gold_file";
const NUMBERS: [&str; 10] = [
    "abs_zero",
    "rel_err",
    "abs_err",
    "ratio_tol",
    "difference_tol",
    "expect_exit_code",
    "min_parallel",
    "max_time",
    "min_threads",
    "max_threads",
];
const FLAGS: [&str; 15] = [
    "keep_system_information",
    "keep_reporter_types",
    "allow_deprecated",
    "match_literal",
    "run_sim",
    "only_final_jacobian",
    "turn_off_exodus_output",
    "map",
    "partial",
    "use_old_floor",
    "should_execute",
    "heavy",
    "allow_unused",
    "delete_output_before_running",
    "allow_warnings",
];

/// Error in the spec itself. Such a case fails, because it could pass without a check.
fn malformed(c: &Case) -> Option<String> {
    for k in NUMBERS {
        if let Some(v) = c.get(k)
            && v.trim().parse::<f64>().is_err()
        {
            return Some(format!("{k}: '{v}' is not a number"));
        }
    }
    for k in FLAGS {
        if let Some(v) = c.get(k)
            && mrs_hit::to_bool(v.trim()).is_none()
        {
            return Some(format!("{k}: '{v}' is not a boolean"));
        }
    }
    let n = c.list("override_columns").len();
    for k in ["override_abs_zero", "override_abs_err", "override_rel_err"] {
        let l = c.list(k);
        if !l.is_empty() && l.len() != n || l.iter().any(|v| v.parse::<f64>().is_err()) {
            return Some(format!("{k} does not match override_columns"));
        }
    }
    if n > 0
        && !c
            .params
            .keys()
            .any(|k| k.starts_with("override_") && k != "override_columns")
    {
        return Some("override_columns without a tolerance".into());
    }
    let need: &[&str] = match c.tester() {
        "Exodiff" => &["input", "exodiff"],
        "CSVDiff" => &["input", "csvdiff"],
        "JSONDiff" => &["input", "jsondiff"],
        "CheckFiles" if c.get("check_not_exists").is_none() => &["input", "check_files"],
        "RunException" => &["input", "expect_err"],
        _ => &["input"],
    };
    // an empty input is meant: the case only uses the command line
    let given = |k: &str| k == "input" && c.get(k).is_some();
    let missing = need.iter().find(|k| c.list(k).is_empty() && !given(k));
    missing.map(|k| format!("the spec does not give '{k}'"))
}

/// Reason to leave a case out, decided from its spec alone.
fn skip(c: &Case) -> Option<String> {
    for k in ["deleted", "skip"] {
        if let Some(v) = c.get(k)
            && mrs_hit::to_bool(v) != Some(false)
        {
            return Some(format!("{k}: {v}"));
        }
    }
    if !c.flag("should_execute", true) {
        return Some("should_execute = false".into());
    }
    if c.flag("heavy", false) {
        return Some("heavy".into());
    }
    if c.num("min_parallel", 1.0) > 1.0 {
        return Some("needs several processes".into());
    }
    if c.get("command").is_some() || c.get("command_proxy").is_some() {
        return Some("runs another program".into());
    }
    if c.get("mesh_mode")
        .is_some_and(|m| m.eq_ignore_ascii_case("distributed"))
    {
        return Some("needs a distributed mesh".into());
    }
    if let Some(cap) = c.get("capabilities")
        && !capable(cap)
    {
        return Some(format!("capabilities: {cap}"));
    }
    let known = [
        "Exodiff",
        "CSVDiff",
        "JSONDiff",
        "RunApp",
        "RunException",
        "PetscJacobianTester",
        "CheckFiles",
    ];
    if !known.contains(&c.tester()) {
        return Some(format!("tester {} is not supported", c.tester()));
    }
    let known: Vec<&str> = KNOWN.split_whitespace().collect();
    if let Some(k) = c.params.keys().find(|k| !known.contains(&k.as_str())) {
        return Some(format!("spec parameter '{k}' is not supported"));
    }
    None
}

/// Capabilities that do not depend on optional libraries of MOOSE. Solver packages name how
/// upstream solves the same equations, so they do not exclude a test.
fn capable(expr: &str) -> bool {
    let words = expr
        .split(|c: char| " &()".contains(c))
        .filter(|w| !w.is_empty());
    let mut ok = true;
    for w in words {
        ok &= matches!(
            w,
            "mumps"
                | "superlu"
                | "superlu_dist"
                | "strumpack"
                | "method=opt"
                | "method!=dbg"
                | "!hpc"
                | "!vtk"
                | "mumps|superlu_dist"
                | "superlu_dist|mumps"
        );
    }
    ok
}

/// The message of a run that needs a feature that is not ported.
fn not_ported(text: &str) -> Option<Outcome> {
    let rest = &text[text.find(NOT_PORTED)? + NOT_PORTED.len()..];
    let line = rest.lines().map(str::trim).find(|l| !l.is_empty());
    Some(Outcome::NotPorted(line.unwrap_or_default().to_string()))
}

fn case(c: &Case, dir: &Path, cfg: &Config) -> (Outcome, Option<f64>) {
    if let Some(r) = skip(c) {
        return (Outcome::Skipped(r), None);
    }
    if let Some(r) = malformed(c) {
        return (Outcome::Failed(r), None);
    }
    // like upstream, which also leaves out what looks at the text of the run
    let whole = ["RunException", "PetscJacobianTester"].contains(&c.tester())
        || ["expect_out", "absent_out"]
            .iter()
            .any(|k| c.get(k).is_some())
        || c.num("expect_exit_code", 0.0) != 0.0;
    if cfg.recover && (whole || !c.flag("recover", true)) {
        return (Outcome::Skipped("not a test of recovery".into()), None);
    }
    if let Err(e) = remove_outputs(c, dir) {
        return (Outcome::Failed(e.to_string()), None);
    }
    let mut args = Vec::new();
    if let Some(i) = c.get("input").filter(|i| !i.trim().is_empty()) {
        args.extend(["-i".to_string()]);
        args.extend(shell_words(i));
    }
    let jac = c.tester() == "PetscJacobianTester";
    if jac && c.flag("turn_off_exodus_output", true) {
        args.push("Outputs/exodus=false".into());
    }
    args.extend(shell_words(c.get("cli_args").unwrap_or("")));
    if jac {
        args.extend(["-snes_test_jacobian", "-snes_force_iteration"].map(String::from));
        if !c.flag("run_sim", false) {
            let only = [
                "-snes_type",
                "ksponly",
                "-ksp_type",
                "preonly",
                "-pc_type",
                "none",
                "-snes_convergence_test",
                "skip",
            ];
            args.extend(only.map(String::from));
        }
    }
    for (k, default, arg) in [
        ("allow_warnings", true, "--error"),
        ("allow_deprecated", true, "--error-deprecated"),
    ] {
        if !c.flag(k, default) && !args.iter().any(|a| a == arg) {
            args.push(arg.into());
        }
    }
    if c.flag("allow_unused", false) {
        args.push("--allow-unused".into());
    }
    let limit = Duration::from_secs_f64((c.num("max_time", 300.0) * cfg.time_factor).min(1e6));
    if cfg.recover {
        args.push("--test-checkpoint-half-transient".into());
        match execute(cfg, dir, &args, limit) {
            Ok((0, _)) => {}
            Ok((code, text)) => {
                if let Some(o) = not_ported(&text) {
                    return (o, None);
                }
                let m = format!("first half: exit code {code}: {}", tail(&text));
                return (Outcome::Failed(m), None);
            }
            Err(e) => return (Outcome::Failed(e.to_string()), None),
        }
        args.pop();
        args.push("--recover".into());
    }
    let (code, text) = match execute(cfg, dir, &args, limit) {
        Ok(v) => v,
        Err(e) => return (Outcome::Failed(e.to_string()), None),
    };
    // checked first: an unported feature must never satisfy an expected error
    if let Some(o) = not_ported(&text) {
        return (o, None);
    }
    match judge(c, dir, code, &text) {
        Ok(rep) if rep.messages.is_empty() => (Outcome::Passed, Some(rep.max_rel)),
        Ok(rep) => (Outcome::Failed(rep.messages.join("; ")), Some(rep.max_rel)),
        Err(m) => (Outcome::Failed(m), None),
    }
}

fn outputs(c: &Case) -> Vec<String> {
    let lists = [
        "exodiff",
        "csvdiff",
        "jsondiff",
        "check_files",
        "check_not_exists",
    ];
    lists.iter().flat_map(|k| c.list(k)).collect()
}

/// Removes old copies of the files a case must produce. Paths that leave the work directory
/// are refused.
fn remove_outputs(c: &Case, dir: &Path) -> Result<()> {
    for f in outputs(c) {
        let p = Path::new(&f);
        if p.is_absolute() || p.components().any(|c| c == std::path::Component::ParentDir) {
            return Err(Error::input(format!(
                "output '{f}' is outside the test directory"
            )));
        }
        let p = dir.join(p);
        if c.flag("delete_output_before_running", true) && p.is_file() {
            std::fs::remove_file(&p).map_err(|e| io(&p, e))?;
        }
    }
    Ok(())
}

fn execute(cfg: &Config, dir: &Path, args: &[String], limit: Duration) -> Result<(i32, String)> {
    use std::io::Read;
    let mut child = Command::new(&cfg.executable)
        .args(args)
        .args(&cfg.extra)
        .current_dir(dir)
        .env("RAYON_NUM_THREADS", "1")
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .map_err(|e| io(&cfg.executable, e))?;
    // both pipes are drained while the program runs, or it could block on a full one
    let drain = |s: Option<Box<dyn Read + Send>>| {
        std::thread::spawn(move || {
            let mut b = Vec::new();
            if let Some(mut s) = s {
                let _ = s.read_to_end(&mut b);
            }
            String::from_utf8_lossy(&b).into_owned()
        })
    };
    let out = drain(child.stdout.take().map(|s| Box::new(s) as _));
    let err = drain(child.stderr.take().map(|s| Box::new(s) as _));
    let start = Instant::now();
    let status = loop {
        if let Some(s) = child.try_wait()? {
            break s;
        }
        if start.elapsed() > limit {
            child.kill()?;
            child.wait()?;
            return Err(Error::solve(format!(
                "TIMEOUT after {:.0} s",
                limit.as_secs_f64()
            )));
        }
        std::thread::sleep(Duration::from_millis(3));
    };
    let join = |h: std::thread::JoinHandle<String>| h.join().unwrap_or_default();
    let text = join(out) + &join(err);
    // a signal has no exit code
    Ok((status.code().unwrap_or(-1), text))
}

fn tail(text: &str) -> String {
    let l: Vec<&str> = text.lines().filter(|l| !l.trim().is_empty()).collect();
    l[l.len().saturating_sub(4)..].join(" | ")
}

fn judge(c: &Case, dir: &Path, code: i32, text: &str) -> std::result::Result<Report, String> {
    let exception = c.tester() == "RunException";
    let want = c.num("expect_exit_code", if exception { 1.0 } else { 0.0 }) as i32;
    let matches = |k: &str| -> std::result::Result<Option<bool>, String> {
        let Some(p) = c.get(k) else { return Ok(None) };
        if c.flag("match_literal", false) {
            return Ok(Some(text.contains(p)));
        }
        search(&python_regex(p), text)
            .map(Some)
            .map_err(|e| format!("cannot read the pattern of {k}: {e}"))
    };
    for (k, present) in [
        ("expect_err", true),
        ("expect_out", true),
        ("absent_out", false),
    ] {
        if matches(k)?.is_some_and(|m| m != present) {
            return Err(format!(
                "{k} '{}' {}: {}",
                c.get(k).unwrap_or(""),
                if present { "missing" } else { "found" },
                tail(text)
            ));
        }
    }
    if code != want {
        return Err(format!("exit code {code} != {want}: {}", tail(text)));
    }
    let mut all = Report::default();
    let mut add = |r: Report| {
        all.messages.extend(r.messages);
        all.max_rel = all.max_rel.max(r.max_rel);
    };
    let gold = dir.join(c.get("gold_dir").unwrap_or("gold"));
    let (zero, rel) = (c.num("abs_zero", 1e-10), c.num("rel_err", 5.5e-6));
    match c.tester() {
        "Exodiff" => {
            let mut last = false;
            let opts = c.list("exodiff_opts");
            let mut opts = opts.iter().map(String::as_str);
            while let Some(k) = opts.next() {
                match k {
                    // report more, or compare attributes that moose-rs does not write
                    "-pedantic" | "-match_by_name" | "-show_all_diffs" => {}
                    "-steps" if matches!(opts.next(), Some("last" | "-1::")) => last = true,
                    _ => return Err(format!("the exodiff option '{k}' is not supported")),
                }
            }
            let tol = Tol {
                old_floor: c.flag("use_old_floor", false),
                ..Tol::relative(rel, zero)
            };
            let commands = match c.get("custom_cmp") {
                Some(f) => Some(Commands::read(&dir.join(f), tol).map_err(|e| e.to_string())?),
                None => None,
            };
            let o = ExoOptions {
                tol,
                map: c.flag("map", true),
                partial: c.flag("partial", false),
                last,
                commands,
            };
            for f in c.list("exodiff") {
                add(exodiff(&gold.join(&f), &dir.join(&f), &o).map_err(|e| e.to_string())?);
            }
        }
        "CSVDiff" => {
            if c.get("comparison_file").is_some() || c.get("custom_columns").is_some() {
                return Err("csvdiff comparison files are not supported by this runner".into());
            }
            let nums = |k: &str| {
                c.list(k)
                    .iter()
                    .map(|v| v.parse::<f64>().ok())
                    .collect::<Vec<_>>()
            };
            let (z, a, r) = (
                nums("override_abs_zero"),
                nums("override_abs_err"),
                nums("override_rel_err"),
            );
            let at = |v: &[Option<f64>], i: usize, d: f64| v.get(i).copied().flatten().unwrap_or(d);
            let abs = c.num("abs_err", 0.0);
            let custom = c.list("override_columns").into_iter().enumerate();
            let o = CsvOptions {
                abs_zero: zero,
                abs,
                rel,
                ignore: c.list("ignore_columns"),
                custom: custom
                    .map(|(i, n)| (n, (at(&z, i, zero), at(&a, i, abs), at(&r, i, rel))))
                    .collect(),
            };
            for f in c.list("csvdiff") {
                add(csvdiff(&gold.join(&f), &dir.join(&f), &o).map_err(|e| e.to_string())?);
            }
        }
        "JSONDiff" => {
            let mut ignore = c.list("ignored_items");
            ignore.extend(c.list("skip_keys"));
            if !c.flag("keep_system_information", false) {
                let system = "app_name current_time executable executable_time moose_version \
                    libmesh_version petsc_version slepc_version";
                ignore.extend(system.split_whitespace().map(String::from));
            }
            let mut paths = c.list("ignored_regex_items");
            if !c.flag("keep_reporter_types", false) {
                paths.push("reporters/.*/values/.*/type".into());
            }
            let path = |p: &String| {
                let keys: String = p.split('/').map(|k| format!(r"\['{k}'\]")).collect();
                regex::Regex::new(&format!("root{keys}")).map_err(|e| e.to_string())
            };
            let o = JsonOptions {
                abs_zero: zero,
                rel,
                ignore,
                ignore_paths: paths
                    .iter()
                    .map(path)
                    .collect::<std::result::Result<_, _>>()?,
            };
            for f in c.list("jsondiff") {
                let of = c.get("gold_file").unwrap_or(&f);
                add(jsondiff(&gold.join(of), &dir.join(&f), &o).map_err(|e| e.to_string())?);
            }
        }
        "CheckFiles" => {
            for f in c.list("check_files") {
                if !dir.join(&f).is_file() {
                    return Err(format!("file '{f}' was not written"));
                }
            }
            if let Some(f) = (c.list("check_not_exists").iter()).find(|f| dir.join(f).is_file()) {
                return Err(format!("file '{f}' was written"));
            }
            if let Some(pattern) = c.get("file_expect_out") {
                for f in c.list("check_files") {
                    let text = std::fs::read_to_string(dir.join(&f)).map_err(|e| e.to_string())?;
                    if !search(pattern, &text)? {
                        return Err(format!("'{pattern}' missing in file '{f}'"));
                    }
                }
            }
        }
        "PetscJacobianTester" => {
            let re = RegexBuilder::new(
                r"\|\|J - Jfd\|\|_F/\|\|J\|\|_F\s?=?\s?(\S+), \|\|J - Jfd\|\|_F\s?=?\s?(\S+)",
            );
            let re = re.build().map_err(|e| e.to_string())?;
            let mut found: Vec<(f64, f64)> = re
                .captures_iter(text)
                .map(|m| {
                    let n = |i: usize| m[i].trim_end_matches('.').parse().unwrap_or(f64::NAN);
                    (n(1), n(2))
                })
                .collect();
            if found.is_empty() {
                return Err(format!(
                    "no Jacobian comparison in the output: {}",
                    tail(text)
                ));
            }
            if c.flag("only_final_jacobian", false) {
                found.drain(..found.len() - 1);
            }
            let less = |v: f64, t: f64| v < t || (v.is_infinite() && t.is_infinite());
            let (rt, dt) = (
                c.num("ratio_tol", 1e-7),
                c.num("difference_tol", f64::INFINITY),
            );
            for (r, d) in found {
                if !less(r, rt) || !less(d, dt) {
                    return Err(format!(
                        "INCORRECT JACOBIAN: ratio {r:e} (limit {rt:e}), difference {d:e} (limit {dt:e})"
                    ));
                }
            }
        }
        _ => {}
    }
    Ok(all)
}

/// Searches with the flags of the TestHarness. Patterns with back-references or look-around need
/// the backtracking engine, whose work is limited.
fn search(pattern: &str, text: &str) -> std::result::Result<bool, String> {
    let re = RegexBuilder::new(pattern)
        .multi_line(true)
        .dot_matches_new_line(true)
        .build();
    match re {
        Ok(r) => Ok(r.is_match(text)),
        Err(_) => fancy_regex::Regex::new(&format!("(?ms){pattern}"))
            .and_then(|r| r.is_match(text))
            .map_err(|e| e.to_string()),
    }
}

/// Adapts a Python pattern: braces that are no repetition are literal there.
fn python_regex(p: &str) -> String {
    let b: Vec<char> = p.chars().collect();
    let mut out = String::new();
    let mut i = 0;
    while i < b.len() {
        if b[i] == '\\' && i + 1 < b.len() {
            // escapes of ordinary characters are errors here and literals in Python
            if b[i + 1].is_ascii_alphanumeric() || b[i + 1].is_ascii_punctuation() {
                out.push('\\');
            }
            out.push(b[i + 1]);
            i += 2;
            continue;
        }
        if b[i] == '{' {
            let end = b[i..].iter().position(|&c| c == '}').map(|e| i + e);
            let count = end.is_some_and(|e| {
                e > i + 1 && b[i + 1..e].iter().all(|c| c.is_ascii_digit() || *c == ',')
            });
            if !count {
                out.push('\\');
            }
        }
        out.push(b[i]);
        i += 1;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn capability_expressions() {
        assert!(capable("mumps") && capable("method=opt & !hpc"));
        assert!(!capable("vtk") && !capable("slepc") && !capable("mumps & vtk"));
    }

    #[test]
    fn back_references() {
        assert!(search(r"^(\w+) \1$", "x\nab ab\n").unwrap());
        assert!(!search(r"^(\w+) \1$", "ab ac").unwrap());
    }

    #[test]
    fn python_patterns() {
        for (p, s) in [
            ("a {b}", "a {b}"),
            (r"\[x\]", "[x]"),
            ("a{2}", "aa"),
            (r"\'q\'", "'q'"),
        ] {
            assert!(
                regex::Regex::new(&python_regex(p)).unwrap().is_match(s),
                "{p}"
            );
        }
    }

    #[test]
    fn cases_without_a_check_do_not_pass() {
        let case = |t: &str| {
            let n = mrs_hit::parse("tests", &format!("[Tests]\n[a]\n{t}\n[]\n[]")).unwrap();
            cases(&n).remove(0)
        };
        let bad = |t: &str| malformed(&case(t)).is_some();
        assert!(bad("type=Exodiff\ninput=a.i"));
        assert!(bad("type=RunException\ninput=a.i"));
        assert!(bad("type=CSVDiff\ninput=a.i\ncsvdiff=a.csv\nrel_err=1e-x"));
        assert!(bad("type=RunApp\ninput=a.i\nheavy=maybe"));
        assert!(!bad("type=Exodiff\ninput=a.i\nexodiff=a.e"));
        let typo = case("type=Exodiff\ninput=a.i\nexodif=a.e\nexodiff=b.e");
        assert!(skip(&typo).is_some_and(|r| r.contains("exodif")));
    }
}

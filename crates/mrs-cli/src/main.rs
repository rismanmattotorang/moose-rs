// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! `moose-rs -i input.i [block/parameter=value ...]`, `moose-rs test --spec PATH`, and
//! `moose-rs --json`.
#![forbid(unsafe_code)]

use mrs_actions::Options;
use mrs_core::{Error, ErrorKind, Result};
use mrs_test::{Config, Outcome};
use std::path::PathBuf;
use std::process::ExitCode;

const USAGE: &str = "\
moose-rs: MOOSE input files, solved in Rust

usage:
  moose-rs -i FILE... [Block/param=value ...] [options]   solve a problem
  moose-rs test --spec PATH... [options]                  run MOOSE test specs unchanged
  moose-rs tui -i FILE... [options]                       solve under the terminal panel
  moose-rs serve [FOLDER] [options]                       registry and queue of runs over HTTP (docs/SERVICE.md)
  moose-rs run --engine upstream --upstream-exe EXE -i FILE...
                                                          the same input by an unmodified MOOSE executable
  moose-rs --json                                         print classes and their parameters
  mpiexec -n N moose-rs -i FILE...                        the same run by N processes (docs/PARALLEL.md)

options of a run:
  --repeat-assembly N  assemble the first system N times more, to measure time
  --check-input            build the problem and stop
  --mesh-only [FILE]       write the mesh (default: input name with _in.e) and stop
  -w, --allow-unused       accept unused parameters
  --dump-system FILE       write the first residual and Jacobian with their rounding scales
  --recover [BASE]         continue from a checkpoint (default: the newest of this input)
  --n-threads=N            threads used for assembly (default: all cores)
  --events                 write events to the output and read commands (for a panel)
  -snes_*, -ksp_*, -pc_*   PETSc options; those that change results are honoured

options of `test`:
  --root DIR               upstream MOOSE tree (default: vendors/moose)
  --work DIR               directory for test copies (default: target/specs)
  --executable FILE        program under test (default: this one)
  -j N                     tests at a time (default: 2)
  --filter TEXT            only tests whose name contains TEXT
  --recover                interrupt every run half way and recover it
  --report FILE            write the results as JSON
  -v                       list every test, not only the failures";

fn main() -> ExitCode {
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    // `run` names the engine; without it, or with `native`, the engine is this program
    let mut upstream = None;
    if args.first().is_some_and(|a| a == "run") {
        args.remove(0);
        match mrs_control::upstream::take_engine(&mut args) {
            Ok(exe) => upstream = exe,
            Err(e) => {
                eprintln!("\n*** ERROR ***\n{e}\n");
                return ExitCode::FAILURE;
            }
        }
    }
    let result = match args.first().map(String::as_str) {
        _ if upstream.is_some() => {
            let exe = upstream.unwrap_or_default();
            mrs_control::upstream::command(&exe, &args)
        }
        None | Some("-h" | "--help") => {
            println!("{USAGE}");
            return ExitCode::SUCCESS;
        }
        Some("-v" | "--version") => {
            println!(
                "moose-rs\nApplication Version: {}",
                env!("CARGO_PKG_VERSION")
            );
            return ExitCode::SUCCESS;
        }
        Some("--json") => {
            println!("{}", schema());
            return ExitCode::SUCCESS;
        }
        Some("test") => test(&args[1..]),
        Some("tui") => panel(&args[1..]),
        Some("serve") => std::env::current_exe()
            .map_err(Error::from)
            .and_then(|program| mrs_control::service::command(&args[1..], &program)),
        _ => {
            let processes = match mrs_parallel::start() {
                Ok(p) => p,
                Err(e) => {
                    eprintln!(
                        "
*** ERROR ***
{e}
"
                    );
                    return ExitCode::FAILURE;
                }
            };
            if !processes.speaks() {
                mrs_exec::mute();
            }
            let result = solve(&args, processes.speaks());
            if let Err(e) = &result
                && processes.size > 1
            {
                // the first process reports; another one only if it fails alone
                eprintln!(
                    "
*** ERROR *** (process {})
{e}
",
                    processes.rank
                );
                processes.abort();
            }
            result.map(|()| true)
        }
    };
    match result {
        Ok(true) => ExitCode::SUCCESS,
        Ok(false) => ExitCode::FAILURE,
        Err(e) => {
            let title = if e.kind == ErrorKind::NotPorted {
                "*** NOT PORTED ***"
            } else {
                "*** ERROR ***"
            };
            eprintln!("\n{title}\n{e}\n");
            if e.kind == ErrorKind::NotPorted {
                // the other engine is named, never chosen (decision D21)
                eprintln!("{}\n", mrs_control::upstream::HINT);
            }
            ExitCode::FAILURE
        }
    }
}

/// Runs an input. Of several processes only the one that `speaks` prints and writes.
fn solve(args: &[String], speaks: bool) -> Result<()> {
    let (mut files, mut overrides) = (Vec::new(), Vec::new());
    let mut options = Options::default();
    let (mut check, mut dump, mut repeat) = (false, None, 0);
    let mut events = false;
    let mut mesh_only = None;
    let mut it = args.iter().peekable();
    let number = |s: &str| s.parse::<f64>().is_ok();
    while let Some(a) = it.next() {
        let value = |it: &mut std::iter::Peekable<std::slice::Iter<String>>| {
            it.next()
                .cloned()
                .ok_or_else(|| Error::input(format!("option '{a}' needs a value")))
        };
        match a.as_str() {
            "-i" => {
                while let Some(f) = it.next_if(|f| !f.starts_with('-') && !f.contains('=')) {
                    files.push(PathBuf::from(f));
                }
            }
            "--check-input" => check = true,
            "--mesh-only" => {
                let file = it.next_if(|f| !f.starts_with('-') && !f.contains('='));
                mesh_only = Some(file.cloned());
            }
            "--recover" => {
                let base = it.next_if(|f| !f.starts_with('-') && !f.contains('='));
                options.recover = Some(base.map(PathBuf::from));
            }
            "--test-checkpoint-half-transient" => options.half_transient = true,
            "--events" => events = true,
            "--output-wall-time-interval" => {
                let v = value(&mut it)?;
                let seconds = v.parse().ok().filter(|&s: &f64| s > 0.0);
                options.wall_interval = Some(seconds.ok_or_else(|| {
                    Error::input("output-wall-time-interval must be greater than zero.")
                })?);
            }
            "--petsc" => {
                if !cfg!(feature = "petsc") {
                    return Err(Error::input(
                        "this program was built without PETSc; build it with '--features petsc'",
                    ));
                }
                options.by_petsc = true;
            }
            "--dump-system" => dump = Some(PathBuf::from(value(&mut it)?)),
            "--repeat-assembly" => {
                let v = value(&mut it)?;
                repeat = v
                    .parse()
                    .map_err(|_| Error::input(format!("invalid count '{v}'")))?;
            }
            "-w" | "--allow-unused" => options.allow_unused = true,
            "--show-controls" => options.show_controls = true,
            "--error" => options.error_on_warning = true,
            "--error-deprecated" => options.error_on_deprecated = true,
            "--error-unused"
            | "--no-color"
            | "--disable-perf-graph-live"
            | "--allow-warnings"
            | "--no-trap-fpe"
            | "--trap-fpe" => {}
            "--color" => {
                it.next_if(|v| ["on", "off", "auto"].contains(&v.as_str()));
            }
            "-r" => {
                let v = value(&mut it)?;
                options.refinements = v
                    .parse()
                    .map_err(|_| Error::input(format!("invalid refinement level '{v}'")))?;
            }
            s if s.starts_with("--n-threads=") => threads(&s[12..])?,
            s if s.starts_with("--") => {
                return Err(Error::not_ported(format!(
                    "command line option '{s}' is not ported yet"
                )));
            }
            // PETSc style: -name, or -name value
            s if s.starts_with('-') && !s.contains('=') => {
                let v = it.next_if(|v| (!v.starts_with('-') || number(v)) && !v.contains('='));
                options.petsc.push((s.to_string(), v.cloned()));
            }
            s if s.contains('=') => overrides.push(s.to_string()),
            s => return Err(Error::input(format!("unexpected argument '{s}'"))),
        }
    }
    if files.is_empty() && check {
        return Err(Error::input(
            "You specified --check-input, but did not provide an input file. Add -i <inputfile> to your command line.",
        ));
    }
    let Some(last) = files.last().cloned() else {
        return Err(Error::input(
            "No input files specified. Add -i <inputfile> to your command line.",
        ));
    };
    // with several files, messages name the whole path
    if files.len() > 1 {
        for f in &mut files {
            *f = std::fs::canonicalize(&f).unwrap_or_else(|_| f.clone());
        }
    }
    options.overrides = overrides;
    let (root, used) = mrs_actions::load(&files, &options.overrides)?;
    if let Some(to) = mesh_only {
        if !speaks {
            return Ok(());
        }
        print!(
            "{}",
            mrs_actions::mesh_only(&root, &last, &options, to.as_deref())?
        );
        if check {
            println!("Syntax OK");
        }
        return Ok(());
    }
    let (mut problem, executioner) = mrs_actions::build(&root, &last, &options, &used)?;
    problem.options.dump_system = dump;
    problem.options.repeat_assembly = repeat;
    if check {
        if speaks {
            println!("{}", problem.summary());
            println!("Syntax OK");
        }
        return Ok(());
    }
    let start = std::time::Instant::now();
    if events && speaks {
        // a control plane started this process: it reads events and writes commands
        let requests = std::sync::Arc::new(mrs_exec::Requests::default());
        mrs_control::wire::listen(requests.clone());
        problem.requests = Some(requests);
        problem.watch = Some(std::sync::Arc::new(mrs_control::wire::Printer));
    }
    let done = problem.run(&executioner);
    if let Some(w) = &problem.watch {
        w.event(mrs_exec::Event::Finished { ok: done.is_ok() });
    }
    done?;
    let wanted = |b: &mrs_hit::Node| {
        b.name() == "Outputs"
            && b.str("perf_graph")
                .is_some_and(|v| mrs_hit::to_bool(&v) == Some(true))
    };
    if speaks && root.sections().any(wanted) {
        println!(
            "\nPerformance Graph:\n  Section  Total(s)\n  Solve    {:.3}",
            start.elapsed().as_secs_f64()
        );
        let apps = problem.apps.iter().flat_map(|a| a.times());
        apps.for_each(|(name, s)| println!("  MooseTestApp ({name})    {s:.3}"));
    }
    Ok(())
}

/// Runs an input under the terminal panel: `moose-rs tui -i FILE ...` with the arguments of a
/// run.
fn panel(args: &[String]) -> Result<bool> {
    let input = (args.iter().position(|a| a == "-i")).and_then(|i| args.get(i + 1));
    let Some(input) = input else {
        return Err(Error::input(
            "No input files specified. Add -i <inputfile> to your command line.",
        ));
    };
    let file = PathBuf::from(input);
    let audit = file.with_extension("audit.log");
    let title = file.file_name().unwrap_or_default().to_string_lossy();
    let args: Vec<std::ffi::OsString> = args.iter().map(Into::into).collect();
    let program = std::env::current_exe()?;
    mrs_tui::run(&program, &args, title.into_owned(), Some(audit))
}

/// Sets the thread count through the environment that the thread pool reads on first use.
fn threads(n: &str) -> Result<()> {
    let n: usize = n
        .parse()
        .map_err(|_| Error::input(format!("invalid thread count '{n}'")))?;
    mrs_exec::set_threads(n)
}

fn schema() -> String {
    let mut classes = serde_json::Map::new();
    for name in mrs_actions::ported_classes() {
        let Some(p) = mrs_actions::schema(name) else {
            continue;
        };
        let params: serde_json::Map<String, serde_json::Value> = p
            .decls()
            .iter()
            .map(|d| {
                let v = serde_json::json!({
                    "type": format!("{:?}", d.ty), "required": d.required, "default": d.default,
                    "description": d.doc, "ported": !d.unported, "inert": d.inert, "range": d.range,
                });
                (d.name.to_string(), v)
            })
            .collect();
        classes.insert(name.to_string(), params.into());
    }
    serde_json::to_string_pretty(&classes).unwrap_or_default()
}

fn test(args: &[String]) -> Result<bool> {
    let cwd = std::env::current_dir()?;
    let mut cfg = Config {
        executable: std::env::current_exe()?,
        root: cwd.join("vendors/moose"),
        work: cwd.join("target/specs"),
        jobs: 2,
        filter: None,
        time_factor: 1.0,
        recover: false,
        extra: Vec::new(),
    };
    let (mut paths, mut report, mut verbose) = (Vec::new(), None, false);
    let mut it = args.iter().peekable();
    while let Some(a) = it.next() {
        let mut value = || {
            it.next()
                .cloned()
                .ok_or_else(|| Error::input(format!("option '{a}' needs a value")))
        };
        match a.as_str() {
            "--spec" => {
                paths.push(PathBuf::from(value()?));
                while let Some(p) = it.next_if(|p| !p.starts_with('-')) {
                    paths.push(p.into());
                }
            }
            "--root" => cfg.root = cwd.join(value()?),
            "--work" => cfg.work = cwd.join(value()?),
            "--executable" => cfg.executable = cwd.join(value()?),
            "-j" => {
                cfg.jobs = value()?
                    .parse()
                    .map_err(|_| Error::input("invalid number of jobs"))?
            }
            "--filter" => cfg.filter = Some(value()?),
            "--recover" => cfg.recover = true,
            "--petsc" => cfg.extra.push("--petsc".into()),
            "--report" => report = Some(value()?),
            "-v" => verbose = true,
            _ => return Err(Error::input(format!("unexpected argument '{a}'"))),
        }
    }
    if paths.is_empty() {
        return Err(Error::input("no spec given; use --spec PATH"));
    }
    for p in &mut paths {
        if let Ok(r) = cwd.join(&*p).strip_prefix(&cfg.root) {
            *p = r.to_path_buf();
        }
    }
    let records = mrs_test::run(&paths, &cfg)?;
    let mut n = [0usize; 4];
    for r in &records {
        let (k, label, reason) = match &r.outcome {
            Outcome::Passed => (0, "pass", ""),
            Outcome::Failed(m) => (1, "FAIL", m.as_str()),
            Outcome::NotPorted(m) => (2, "not ported", m.as_str()),
            Outcome::Skipped(m) => (3, "skip", m.as_str()),
        };
        n[k] += 1;
        if verbose || k == 1 {
            println!("{label:>10}  {}  {}", r.name, reason.replace('\n', " "));
        }
    }
    println!(
        "\n{} passed, {} failed, {} not ported, {} skipped, {} in total",
        n[0],
        n[1],
        n[2],
        n[3],
        records.len()
    );
    if let Some(f) = report {
        let v: Vec<_> = records.iter().map(mrs_test::Record::to_json).collect();
        std::fs::write(
            &f,
            serde_json::to_string_pretty(&v).unwrap_or_default() + "\n",
        )
        .map_err(|e| Error::io(format!("{f}: {e}")))?;
    }
    Ok(n[1] == 0)
}

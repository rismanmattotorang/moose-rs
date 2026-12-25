// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! The service, its client and the upstream engine, with the real solver: `moose-rs` as cargo
//! built it beside these tests (`cargo build -p mrs-cli`), or `MOOSE_RS_SOLVER`.

use mrs_sdk::{Body, Client, Engine, Error, Event, Record, Request, Source, Start, Status};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};

fn repository() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn solver() -> PathBuf {
    if let Some(named) = std::env::var_os("MOOSE_RS_SOLVER") {
        return named.into();
    }
    // target/<profile>/deps/<this test>
    let here = std::env::current_exe().expect("the path of this test");
    let built = here
        .parent()
        .and_then(Path::parent)
        .map(|p| p.join("moose-rs"));
    match built.filter(|p| p.is_file()) {
        Some(p) => p,
        None => panic!(
            "no moose-rs beside the tests: run 'cargo build -p mrs-cli' with the same profile, or set MOOSE_RS_SOLVER"
        ),
    }
}

/// A folder with a copy of an input.
fn folder(name: &str, input: &Path) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("mrs-sdk-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("a directory");
    let to = dir.join(input.file_name().expect("a file name"));
    std::fs::copy(input, to).expect("copied");
    dir
}

fn start(dir: &Path) -> Client {
    let how = Start {
        solver: Some(solver()),
        ..Start::default()
    };
    Client::start(dir, &how).expect("the service starts")
}

fn heat_block() -> PathBuf {
    repository().join("examples/heat_block.i")
}

fn with(overrides: &[&str]) -> Request {
    Request {
        overrides: overrides.iter().map(|o| o.to_string()).collect(),
        ..Request::file("heat_block.i")
    }
}

#[test]
fn an_input_is_solved_and_its_events_and_files_are_read() {
    let dir = folder("heat", &heat_block());
    let service = start(&dir);
    let hello = service.hello().expect("an answer");
    assert_eq!(hello["service"], "moose-rs");
    assert_eq!(hello["engines"], serde_json::json!(["native"]));

    let schema = service.schema().expect("a schema");
    assert!(schema["MatDiffusion"]["diffusivity"]["description"].is_string());
    assert!(schema.get("Diffusion").is_some() && schema.get("NoSuchKernel").is_none());

    let run = service
        .create(&Request::file("heat_block.i"))
        .expect("a run");
    assert_eq!(run.id, "r0001");
    let mut events = service.events(&run.id, 0).expect("a stream");
    let records: Vec<Record> = (&mut events).map(|r| r.expect("a record")).collect();
    assert!(events.over());
    assert_eq!(events.next_record(), records.len() as u64);
    assert!(records.iter().enumerate().all(|(i, r)| r.seq == i as u64));
    assert_eq!(records[0].body, Body::Status(Status::Queued));
    assert_eq!(records[1].body, Body::Status(Status::Running));
    assert_eq!(
        records.last().map(|r| &r.body),
        Some(&Body::Status(Status::Finished))
    );
    let of = |kind: &str| records.iter().filter(|r| r.kind() == kind).count();
    // 300 s in steps of 10 s, each solved by Newton's method; the postprocessors are reported
    // when a step has ended (`tell_values` in mrs-exec), not for the initial state
    assert_eq!(
        (of("step"), of("solved"), of("values"), of("finished")),
        (30, 30, 30, 1)
    );
    assert!(of("nonlinear") >= 30 && of("log") > 0);
    let last_step = records.iter().rev().find_map(|r| match r.body {
        Body::Event(Event::Step { step, time, dt }) => Some((step, time, dt)),
        _ => None,
    });
    assert_eq!(last_step, Some((30, 300.0, 10.0)));

    let info = service.wait(&run.id).expect("the run");
    assert_eq!((info.status, info.exit_code), (Status::Finished, Some(0)));
    assert_eq!(
        info.sha256,
        mrs_control::sha256::hex(&std::fs::read(heat_block()).expect("read"))
    );
    assert_eq!(service.runs().expect("runs"), vec![info.clone()]);

    // the results are in the folder of the run, and come as bytes
    let files = service.files(&run.id).expect("files");
    let names: Vec<&str> = files.iter().map(|f| f.name.as_str()).collect();
    for name in [
        "heat_block.i",
        "heat_block_out.csv",
        "heat_block_out.e",
        "run.json",
        "log.txt",
    ] {
        assert!(names.contains(&name), "{name} is not in {names:?}");
    }
    assert!(!dir.join("heat_block_out.csv").exists());
    let exodus = service.file(&run.id, "heat_block_out.e").expect("a file");
    let listed = files
        .iter()
        .find(|f| f.name == "heat_block_out.e")
        .map(|f| f.size);
    assert_eq!(Some(exodus.len() as u64), listed);
    assert_eq!(&exodus[..3], b"CDF");
    let table = service.csv(&run.id, "heat_block_out.csv").expect("a table");
    assert_eq!(table.names, ["time", "T_max", "T_mean"]);
    let (time, max, mean) = (&table.columns[0], &table.columns[1], &table.columns[2]);
    assert_eq!((time.len(), time[0], time[30]), (31, 0.0, 300.0));
    // The first row is written before the postprocessors have run: the reference MOOSE writes
    // `0,0,0` for this input too (checked with heat_transfer-opt), so it is not the initial state.
    assert!(
        max[0] == 0.0 && max[30] > mean[30] && mean[30] > 300.0,
        "{max:?}"
    );
    // the stream told the numbers of the file
    let told = records.iter().rev().find_map(|r| match &r.body {
        Body::Event(Event::Values { values, .. }) => Some(values.clone()),
        _ => None,
    });
    let told = told.expect("values");
    assert!(
        (told[0] - max[30]).abs() <= 1e-5 * max[30],
        "{told:?} {}",
        max[30]
    );

    // a part of the stream
    let tail: Vec<Record> = (service.events(&run.id, 5).expect("a stream"))
        .map(|r| r.expect("a record"))
        .collect();
    assert_eq!(tail, records[5..]);

    // what does not exist or leads out of the folder
    for (name, status) in [
        ("missing.e", 404),
        ("../../audit.log", 404),
        ("../r0001/run.json", 404),
    ] {
        match service.file(&run.id, name) {
            Err(Error::Refused { status: s, .. }) => assert_eq!(s, status, "{name}"),
            other => panic!("{name}: {other:?}"),
        }
    }
    assert!(matches!(
        service.run("r0042"),
        Err(Error::Refused { status: 404, .. })
    ));
    assert!(matches!(
        service.events("r0042", 0).map(|_| ()),
        Err(Error::Refused { status: 404, .. })
    ));

    service.shutdown().expect("ends");
    assert!(!dir.join(".moose-rs/service.json").exists());
    assert!(Client::connect(&dir).is_err());
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn runs_queue_in_order_and_are_cancelled() {
    let dir = folder("queue", &heat_block());
    let service = start(&dir);
    // one at a time: a long run, one that is cancelled while it waits, and a short one
    let long = service
        .create(&with(&["Executioner/end_time=1e6"]))
        .expect("a run");
    let waiting = service.create(&with(&[])).expect("a run");
    let short = service
        .create(&with(&["Executioner/end_time=20"]))
        .expect("a run");
    let states: Vec<Status> = service
        .runs()
        .expect("runs")
        .iter()
        .map(|r| r.status)
        .collect();
    assert_eq!(states[1..], [Status::Queued, Status::Queued]);
    assert!(matches!(
        service.checkpoint(&waiting.id),
        Err(Error::Refused { status: 422, .. })
    ));
    assert_eq!(
        service
            .cancel(&waiting.id, false)
            .expect("cancelled")
            .status,
        Status::Cancelled
    );

    // the long run is told to stop when it has made two steps; it ends after a step
    for record in service.events(&long.id, 0).expect("a stream") {
        if let Body::Event(Event::Step { step: 2, .. }) = record.expect("a record").body {
            service.cancel(&long.id, false).expect("asked");
        }
    }
    let long = service.run(&long.id).expect("the run");
    assert_eq!(long.status, Status::Cancelled);
    let time = service
        .csv(&long.id, "heat_block_out.csv")
        .expect("a table");
    let last = *time.columns[0].last().expect("a row");
    assert!((20.0..1e6).contains(&last), "{last}");

    let short = service.wait(&short.id).expect("the run");
    assert_eq!(short.status, Status::Finished);
    assert_eq!(
        service
            .csv(&short.id, "heat_block_out.csv")
            .expect("a table")
            .columns[0],
        [0.0, 10.0, 20.0]
    );
    // in the order of making: the short run began when the long one had ended
    assert!(long.ended <= short.started, "{long:?} {short:?}");
    assert_eq!(service.run(&waiting.id).expect("the run").started, None);

    // a run that is ended by force
    let forced = service
        .create(&with(&["Executioner/end_time=1e6"]))
        .expect("a run");
    for record in service.events(&forced.id, 0).expect("a stream") {
        if let Body::Event(Event::Step { step: 1, .. }) = record.expect("a record").body {
            service.cancel(&forced.id, true).expect("asked");
        }
    }
    assert_eq!(
        service.run(&forced.id).expect("the run").status,
        Status::Cancelled
    );

    // a failure is told with the words of the solver; an unported class names the other engine
    let failed = service
        .create(&with(&["Kernels/source/type=NoSuchKernel"]))
        .expect("a run");
    let failed = service.wait(&failed.id).expect("the run");
    assert_eq!(failed.status, Status::Failed);
    assert!(
        failed.message.contains("NoSuchKernel"),
        "{}",
        failed.message
    );

    // what is refused makes no run
    let before = service.runs().expect("runs").len();
    let refused = [
        Request::file("../outside.i"),
        Request::file("missing.i"),
        with(&["--mesh-only"]),
        Request {
            engine: Engine::Upstream,
            ..Request::file("heat_block.i")
        },
        Request {
            input: Source::Text {
                name: "../x.i".into(),
                text: String::new(),
            },
            ..Request::file("")
        },
    ];
    for request in &refused {
        let e = service.create(request).expect_err("refused");
        assert!(
            matches!(e, Error::Refused { status: 422, .. }),
            "{request:?}: {e}"
        );
    }
    assert_eq!(service.runs().expect("runs").len(), before);

    // every change is in the audit log, in its order
    let audit = std::fs::read_to_string(dir.join(".moose-rs/audit.log")).expect("a log");
    let calls: Vec<String> = (audit.lines())
        .map(|l| serde_json::from_str::<serde_json::Value>(l).expect("JSON")["call"].to_string())
        .collect();
    let calls: Vec<&str> = calls.iter().map(|c| c.trim_matches('"')).collect();
    assert_eq!(
        calls,
        [
            "serve", "create", "create", "create", "cancel", "cancel", "create", "cancel", "create"
        ]
    );
    drop(service);
    // the runs of a service that has ended are kept
    let again = start(&dir);
    let kept = again.runs().expect("runs");
    assert_eq!(kept.len(), before);
    assert_eq!(kept[2], short);
    assert_eq!(
        again
            .create(&with(&["Executioner/end_time=10"]))
            .expect("a run")
            .id,
        "r0006"
    );
    drop(again);
    let _ = std::fs::remove_dir_all(&dir);
}

/// One request as bytes, and the status of its answer.
fn raw(address: &str, request: &str) -> u16 {
    let mut stream = std::net::TcpStream::connect(address).expect("connects");
    stream.write_all(request.as_bytes()).expect("sent");
    let mut answer = String::new();
    let _ = stream.read_to_string(&mut answer);
    let status = answer.split(' ').nth(1).and_then(|s| s.parse().ok());
    status.unwrap_or_else(|| panic!("no status in '{answer}'"))
}

#[test]
fn only_who_has_the_token_and_the_name_is_answered() {
    let dir = folder("guard", &heat_block());
    let service = start(&dir);
    let told = dir.join(".moose-rs/service.json");
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        let mode = std::fs::metadata(&told)
            .expect("the file")
            .permissions()
            .mode();
        assert_eq!(mode & 0o777, 0o600);
    }
    let v: serde_json::Value =
        serde_json::from_slice(&std::fs::read(&told).expect("read")).expect("JSON");
    let token = v["token"].as_str().expect("a token");
    assert_eq!(token.len(), 48);
    let address = service.address();
    assert!(address.starts_with("127.0.0.1:"));
    let ask = |method: &str, path: &str, host: &str, token: &str| {
        let body = if method == "POST" {
            "{\"input\":\"heat_block.i\"}"
        } else {
            ""
        };
        raw(
            address,
            &format!(
                "{method} {path} HTTP/1.1\r\nHost: {host}\r\nx-moose-rs-token: {token}\r\n\
                 Content-Length: {}\r\n\r\n{body}",
                body.len()
            ),
        )
    };
    assert_eq!(ask("GET", "/runs", address, token), 200);
    assert_eq!(ask("GET", "/runs", "localhost", token), 200);
    // the wrong token, none, and one that is almost right
    let almost = format!("{}0", &token[..47]);
    for wrong in ["", "0", almost.as_str(), &token[..47]] {
        if wrong != token {
            for (method, path) in [
                ("GET", "/runs"),
                ("POST", "/runs"),
                ("GET", "/schema"),
                ("POST", "/shutdown"),
            ] {
                assert_eq!(
                    ask(method, path, address, wrong),
                    401,
                    "{method} {path} '{wrong}'"
                );
            }
        }
    }
    // the right token under a foreign name (DNS rebinding), and no name at all
    for host in [
        "example.org",
        "example.org:80",
        "127.0.0.1.example.org",
        "10.1.2.3",
    ] {
        for (method, path) in [("GET", "/runs"), ("POST", "/runs"), ("POST", "/shutdown")] {
            assert_eq!(
                ask(method, path, host, token),
                403,
                "{method} {path} {host}"
            );
        }
    }
    let nameless = format!("GET /runs HTTP/1.1\r\nx-moose-rs-token: {token}\r\n\r\n");
    assert_eq!(raw(address, &nameless), 403);
    // the token as the standard header
    let bearer =
        format!("GET /runs HTTP/1.1\r\nHost: {address}\r\nAuthorization: Bearer {token}\r\n\r\n");
    assert_eq!(raw(address, &bearer), 200);
    // what is not offered, and what is no request
    assert_eq!(ask("DELETE", "/runs", address, token), 405);
    assert_eq!(ask("GET", "/etc/passwd", address, token), 404);
    assert_eq!(
        ask(
            "GET",
            "/runs/r0001/files/%2e%2e/%2e%2e/audit.log",
            address,
            token
        ),
        404
    );
    assert_eq!(raw(address, "hello\r\n\r\n"), 400);
    let chunked = format!(
        "POST /runs HTTP/1.1\r\nHost: {address}\r\nx-moose-rs-token: {token}\r\nTransfer-Encoding: chunked\r\n\r\n"
    );
    assert_eq!(raw(address, &chunked), 411);
    // nothing of all this made a run or ended the service
    assert_eq!(service.runs().expect("runs"), vec![]);
    assert!(matches!(
        Client::at(address, "0".repeat(48)).hello(),
        Err(Error::Refused { status: 401, .. })
    ));
    // another client of the same user finds the service by its file
    let other = Client::connect(&dir).expect("connects");
    assert_eq!(
        other.hello().expect("an answer")["folder"],
        service.hello().expect("an answer")["folder"]
    );
    drop(other);
    assert!(service.hello().is_ok());
    drop(service);
    let _ = std::fs::remove_dir_all(&dir);
}

/// Decision D21: the same input by an unmodified MOOSE executable. Needs the reference build
/// (`scripts/oracle-build.sh`); without it the test says so and does nothing.
#[test]
fn the_upstream_engine_solves_an_upstream_input() {
    let root = std::fs::canonicalize(repository()).expect("the repository");
    let exe = root.join("oracle/moose/test/moose_test-opt");
    let input = root.join("vendors/moose/test/tests/kernels/simple_diffusion/simple_diffusion.i");
    if !exe.is_file() || !input.is_file() {
        eprintln!(
            "skipped: no reference build at {} or no upstream sources",
            exe.display()
        );
        return;
    }
    let dir = folder("upstream", &input);
    let libraries = root.join("oracle/moose/petsc/arch-full/lib");
    let how = Start {
        solver: Some(solver()),
        upstream: vec![exe.clone()],
        env: vec![(
            "DYLD_LIBRARY_PATH".into(),
            libraries.to_string_lossy().into_owned(),
        )],
        ..Start::default()
    };
    let service = Client::start(&dir, &how).expect("the service starts");
    assert_eq!(
        service.hello().expect("an answer")["engines"],
        serde_json::json!(["native", "upstream"])
    );

    // an executable that the service was not given is refused, also a real one
    let other = Request {
        engine: Engine::Upstream,
        upstream_exe: Some("/bin/sh".into()),
        ..Request::file("simple_diffusion.i")
    };
    assert!(matches!(
        service.create(&other),
        Err(Error::Refused { status: 422, .. })
    ));

    let upstream = Request {
        engine: Engine::Upstream,
        ..Request::file("simple_diffusion.i")
    };
    let made = service.create(&upstream).expect("a run");
    assert_eq!((made.engine, &made.executable), (Engine::Upstream, &exe));
    let records: Vec<Record> = (service.events(&made.id, 0).expect("a stream"))
        .map(|r| r.expect("a record"))
        .collect();
    let info = service.run(&made.id).expect("the run");
    let log = String::from_utf8_lossy(&service.file(&made.id, "log.txt").expect("the console"))
        .into_owned();
    assert_eq!(
        (info.status, info.exit_code),
        (Status::Finished, Some(0)),
        "{log}"
    );
    // the console is that of MOOSE, and its lines became the events of a native run
    assert!(
        log.contains("Framework Information:") && log.contains("Solve Converged!"),
        "{log}"
    );
    let norms = |records: &[Record]| -> Vec<(usize, f64)> {
        (records.iter())
            .filter_map(|r| match r.body {
                Body::Event(Event::Nonlinear { iteration, norm }) => Some((iteration, norm)),
                _ => None,
            })
            .collect()
    };
    let theirs = norms(&records);
    assert!(theirs.len() >= 2 && theirs[0].0 == 0, "{theirs:?}");
    for (iteration, norm) in &theirs {
        let line = format!("{iteration} Nonlinear |R| = {norm:e}");
        assert!(
            log.lines().any(|l| same_norm(l, *iteration, *norm)),
            "no line for '{line}'"
        );
    }
    let of = |kind: &str| records.iter().filter(|r| r.kind() == kind).count();
    assert!(of("linear") > 0);
    assert_eq!((of("solved"), of("finished")), (1, 1));
    assert!(records.contains_event(&Event::Solved { converged: true }));
    assert!(records.contains_event(&Event::Finished { ok: true }));
    // its result file is in the folder of the run
    let exodus = service
        .file(&made.id, "simple_diffusion_out.e")
        .expect("the result");
    assert!(
        exodus.starts_with(b"CDF") || exodus.starts_with(b"\x89HDF"),
        "{:?}",
        &exodus[..4]
    );
    assert!(!dir.join("simple_diffusion_out.e").exists());
    // MOOSE takes no commands
    assert!(matches!(
        service.checkpoint(&made.id),
        Err(Error::Refused { status: 422, .. })
    ));

    // the native engine on the same input: the same first residual, to the digits MOOSE prints
    let native = service
        .create(&Request::file("simple_diffusion.i"))
        .expect("a run");
    let ours: Vec<Record> = (service.events(&native.id, 0).expect("a stream"))
        .map(|r| r.expect("a record"))
        .collect();
    assert_eq!(
        service.run(&native.id).expect("the run").status,
        Status::Finished
    );
    let ours = norms(&ours);
    assert!(
        (ours[0].1 - theirs[0].1).abs() <= 1e-6 * theirs[0].1,
        "{ours:?} {theirs:?}"
    );
    drop(service);
    let _ = std::fs::remove_dir_all(&dir);
}

/// A line of the console of MOOSE that states this norm.
fn same_norm(line: &str, iteration: usize, norm: f64) -> bool {
    let Some((count, value)) = line.trim().split_once(" Nonlinear |R| = ") else {
        return false;
    };
    count.parse() == Ok(iteration) && value.trim().parse() == Ok(norm)
}

trait ContainsEvent {
    fn contains_event(&self, e: &Event) -> bool;
}
impl ContainsEvent for Vec<Record> {
    fn contains_event(&self, e: &Event) -> bool {
        self.iter()
            .any(|r| matches!(&r.body, Body::Event(x) if x == e))
    }
}

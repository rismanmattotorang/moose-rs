// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! The service with the real solver, and the server in front of it. The tests that start the
//! solver need `MOOSE_RS_SOLVER`.

use axum::body::Body;
use axum::http::{Request, StatusCode};
use http_body_util::BodyExt;
use mrs_gui_core::field::{Request as SceneRequest, Scene};
use mrs_gui_core::protocol::*;
use mrs_gui_core::study::{Study, Sweep};
use mrs_gui_server::{Service, web};
use std::path::{Path, PathBuf};
use std::time::{Duration, Instant};
use tower::ServiceExt;

const BLOCK: &str = include_str!("../../../../examples/heat_block.i");

/// A folder that is removed at the end of the test.
struct Folder(PathBuf);
impl Folder {
    fn new(name: &str) -> Self {
        let p = std::env::temp_dir().join(format!("mrs-gui-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&p);
        std::fs::create_dir_all(&p).unwrap();
        std::fs::write(p.join("block.i"), BLOCK).unwrap();
        Self(p)
    }
}
impl Drop for Folder {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

fn solver() -> Option<PathBuf> {
    let s = std::env::var_os("MOOSE_RS_SOLVER").map(PathBuf::from);
    if s.is_none() {
        eprintln!("skipped: MOOSE_RS_SOLVER is not set");
    }
    s
}

fn without_solver(f: &Folder) -> Service {
    Service::new(&f.0, "no-such-solver".into()).unwrap()
}

fn block() -> String {
    "block.i".into()
}

fn wait(s: &Service, run: RunId) -> Followed {
    let start = Instant::now();
    loop {
        let Answer::Followed(f) = s.ask(Ask::Follow { run, from: 0 }).unwrap() else {
            panic!()
        };
        if f.run.state.is_over() {
            return f;
        }
        assert!(start.elapsed() < Duration::from_secs(180), "{f:?}");
        std::thread::sleep(Duration::from_millis(30));
    }
}

fn start(s: &Service, options: RunOptions) -> RunId {
    let ask = Ask::Run {
        file: block(),
        options,
    };
    match s.ask(ask) {
        Ok(Answer::Started(id)) => id,
        a => panic!("{a:?}"),
    }
}

#[test]
fn paths_stay_in_the_folder() {
    let f = Folder::new("paths");
    let s = without_solver(&f);
    std::os::unix::fs::symlink("/etc", f.0.join("out")).unwrap();
    std::os::unix::fs::symlink("/nowhere", f.0.join("dangling")).unwrap();
    for file in [
        "../x",
        "/etc/hosts",
        "a/../../x",
        "out/hosts",
        "dangling",
        "a\0b",
    ] {
        let file = file.to_string();
        assert!(s.ask(Ask::Read { file: file.clone() }).is_err(), "{file}");
        let text = "x".to_string();
        assert!(
            s.ask(Ask::Write {
                file: file.clone(),
                text
            })
            .is_err(),
            "{file}"
        );
        assert!(s.ask(Ask::Table { file }).is_err());
    }
    assert!(!f.0.parent().unwrap().join("x").exists());
    let text = "new".to_string();
    let file = "deep/er/new.i".to_string();
    s.ask(Ask::Write {
        file: file.clone(),
        text,
    })
    .unwrap();
    assert_eq!(
        s.ask(Ask::Read { file }).unwrap(),
        Answer::Text("new".into())
    );
    let log = std::fs::read_to_string(f.0.join(".moose-rs/log.txt")).unwrap();
    assert!(log.contains("3 bytes") && !log.contains("new\""));
}

#[test]
fn arguments_can_only_set_parameters() {
    let f = Folder::new("arguments");
    let s = without_solver(&f);
    for a in [
        "--run",
        "--n-threads=3",
        "-i",
        "x",
        "a=1\n--run",
        "a b=1",
        "/x=1",
    ] {
        let options = RunOptions {
            arguments: vec![a.into()],
            ..RunOptions::default()
        };
        let e = s
            .ask(Ask::Run {
                file: block(),
                options,
            })
            .unwrap_err();
        assert!(e.contains("form"), "{a}: {e}");
    }
    // nothing is wrong with the form of this one, but there is no solver
    let options = RunOptions {
        arguments: vec!["Mesh/nx=4".into()],
        ..RunOptions::default()
    };
    let e = s
        .ask(Ask::Run {
            file: block(),
            options,
        })
        .unwrap_err();
    assert!(e.contains("cannot be started"), "{e}");
    let Answer::Hello(h) = s.ask(Ask::Hello).unwrap() else {
        panic!()
    };
    assert!(h.problem.unwrap().contains("--solver"));
}

#[test]
fn versions_are_kept() {
    let f = Folder::new("versions");
    let s = without_solver(&f);
    for (text, note) in [("one", "first"), ("two", "")] {
        let ask = Ask::SaveVersion {
            file: block(),
            text: text.into(),
            note: note.into(),
        };
        s.ask(ask).unwrap();
    }
    let Answer::Versions(v) = s.ask(Ask::Versions { file: block() }).unwrap() else {
        panic!()
    };
    assert_eq!(v.iter().map(|v| v.number).collect::<Vec<_>>(), [2, 1]);
    assert!(v.iter().all(|v| v.text.is_empty()));
    let ask = Ask::ReadVersion {
        file: block(),
        number: 1,
    };
    let Answer::Version(v) = s.ask(ask).unwrap() else {
        panic!()
    };
    assert_eq!((v.text.as_str(), v.note.as_str()), ("one", "first"));
}

#[test]
fn a_run_gives_progress_curves_and_fields() {
    let Some(solver) = solver() else { return };
    let f = Folder::new("run");
    let s = Service::new(&f.0, solver).unwrap();
    let id = start(&s, RunOptions::default());
    let done = wait(&s, id);
    assert_eq!(done.run.state, State::Finished, "{:?}", done.lines);
    assert_eq!(done.run.progress.step(), 30);
    assert_eq!(done.run.progress.fraction(), Some(1.0));
    assert!(
        done.run
            .progress
            .solves
            .iter()
            .all(|s| s.converged == Some(true))
    );
    let of = |end: &str| {
        let found = done.run.files.iter().find(|f| f.ends_with(end));
        found
            .unwrap_or_else(|| panic!("{:?}", done.run.files))
            .clone()
    };
    let Answer::Table(t) = s.ask(Ask::Table { file: of(".csv") }).unwrap() else {
        panic!()
    };
    assert_eq!(t.rows(), 31);
    let Answer::Contents(c) = s.ask(Ask::Contents { file: of(".e") }).unwrap() else {
        panic!()
    };
    assert_eq!((c.nodes, c.elements, c.times.len()), (41 * 21, 800, 31));
    let request = SceneRequest {
        variable: Some("T".into()),
        step: 30,
        ..SceneRequest::default()
    };
    let scene = s.scene(&of(".e"), &request).unwrap();
    // four around the middle of each element
    assert_eq!(scene.triangles.len(), 4 * 800);
    // the largest value drawn is that of the postprocessor
    let most = *t.column("T_max").unwrap().last().unwrap();
    assert!(
        (scene.range[1] - most).abs() < 1e-6 * most,
        "{:?} {most}",
        scene.range
    );
}

#[test]
fn check_and_mesh_leave_the_input_alone() {
    let Some(solver) = solver() else { return };
    let f = Folder::new("check");
    let s = Service::new(&f.0, solver).unwrap();
    let before = std::fs::read_dir(&f.0).unwrap().count();
    let check = |text: String| {
        let ask = Ask::Check {
            file: block(),
            text,
        };
        match s.ask(ask).unwrap() {
            Answer::Checked(c) => c,
            a => panic!("{a:?}"),
        }
    };
    assert!(check(BLOCK.into()).ok);
    let wrong = check(BLOCK.replace("type = BodyForce", "type = BodyForces"));
    assert!(
        !wrong.ok && wrong.output.contains("BodyForces"),
        "{wrong:?}"
    );
    assert!(!wrong.output.contains(".block."), "{wrong:?}");
    let ask = Ask::Mesh {
        file: block(),
        text: BLOCK.replace("nx = 40", "nx = 3"),
    };
    let Answer::File(mesh) = s.ask(ask).unwrap() else {
        panic!()
    };
    let Answer::Contents(c) = s.ask(Ask::Contents { file: mesh }).unwrap() else {
        panic!()
    };
    assert_eq!(c.elements, 60);
    // only the own folder is new
    assert_eq!(std::fs::read_dir(&f.0).unwrap().count(), before + 1);
    assert_eq!(std::fs::read_to_string(f.0.join("block.i")).unwrap(), BLOCK);
}

#[test]
fn a_run_is_stopped() {
    let Some(solver) = solver() else { return };
    let f = Folder::new("stop");
    let s = Service::new(&f.0, solver).unwrap();
    let options = RunOptions {
        arguments: vec![
            // the input ends at 300 s, which a fast machine reaches before the stop
            "Executioner/end_time=1e9".into(),
            "Outputs/exodus=false".into(),
        ],
        ..RunOptions::default()
    };
    let run = start(&s, options.clone());
    // a second run of the same input would write the same files
    assert!(
        s.ask(Ask::Run {
            file: block(),
            options
        })
        .is_err()
    );
    std::thread::sleep(Duration::from_millis(300));
    s.ask(Ask::Stop { run }).unwrap();
    assert_eq!(wait(&s, run).run.state, State::Stopped);
}

#[test]
fn a_study_varies_parameters() {
    let Some(solver) = solver() else { return };
    let f = Folder::new("study");
    let s = Service::new(&f.0, solver).unwrap();
    let sweep = |path: &str, v: &[&str]| Sweep {
        path: path.into(),
        values: v.iter().map(|v| v.to_string()).collect(),
    };
    let ask = Ask::StartStudy {
        file: block(),
        study: Study {
            sweeps: vec![
                sweep("BCs/cold/value", &["300", "350"]),
                sweep("Mesh/nx", &["4", "8"]),
            ],
            together: false,
        },
        options: RunOptions::default(),
    };
    s.ask(ask).unwrap();
    let start = Instant::now();
    let state = loop {
        let Answer::Studies(v) = s.ask(Ask::Studies).unwrap() else {
            panic!()
        };
        if v[0].cases.iter().all(|c| c.state.is_over()) {
            break v[0].clone();
        }
        assert!(start.elapsed() < Duration::from_secs(240));
        std::thread::sleep(Duration::from_millis(50));
    };
    assert_eq!(state.cases.len(), 4);
    let t = state.table();
    assert_eq!(t.names[..2], ["BCs/cold/value", "Mesh/nx"]);
    let mean = t.column("T_mean").unwrap();
    assert!(
        mean[2] > mean[0] + 10.0,
        "a warmer side warms the block: {mean:?}"
    );
    // the results of the input itself are not touched
    assert!(!f.0.join("block_out.e").exists());
}

fn site(f: &Folder) -> axum::Router {
    std::fs::create_dir_all(f.0.join("pages")).unwrap();
    std::fs::write(f.0.join("pages/index.html"), "<p>page</p>").unwrap();
    std::fs::write(f.0.join("pages/secret.txt"), "no").unwrap();
    web::router(
        without_solver(f),
        "right-token",
        f.0.join("pages"),
        vec!["lab".into()],
    )
}

async fn send(
    app: &axum::Router,
    path: &str,
    host: &str,
    token: Option<&str>,
    body: String,
) -> (StatusCode, Vec<u8>) {
    let method = if path.starts_with("/api") {
        "POST"
    } else {
        "GET"
    };
    let mut r = Request::builder()
        .method(method)
        .uri(path)
        .header("host", host);
    if let Some(t) = token {
        r = r.header(web::TOKEN, t);
    }
    let a = app
        .clone()
        .oneshot(r.body(Body::from(body)).unwrap())
        .await
        .unwrap();
    assert!(
        a.headers().contains_key("content-security-policy")
            || a.status() == 403
            || a.status() == 401
    );
    let status = a.status();
    (
        status,
        a.into_body().collect().await.unwrap().to_bytes().to_vec(),
    )
}

#[tokio::test]
async fn the_server_wants_its_token_and_its_name() {
    let f = Folder::new("web");
    let app = site(&f);
    let ask = serde_json::to_string(&Ask::Read { file: block() }).unwrap();
    let here = "127.0.0.1:8765";
    let ok = Some("right-token");
    let (c, v) = send(&app, "/api/ask", here, ok, ask.clone()).await;
    assert_eq!(c, 200);
    assert_eq!(
        serde_json::from_slice::<Answer>(&v).unwrap(),
        Answer::Text(BLOCK.into())
    );
    for (host, token, want) in [
        (here, None, 401),
        (here, Some("wrong-token"), 401),
        ("evil.example", ok, 403),
        ("127.0.0.1.evil.example", ok, 403),
        ("lab:8765", ok, 200),
        ("localhost", ok, 200),
        ("[::1]:8765", ok, 200),
    ] {
        let (c, _) = send(&app, "/api/ask", host, token, ask.clone()).await;
        assert_eq!(c.as_u16(), want, "{host} {token:?}");
    }
    let (c, _) = send(&app, "/api/ask", here, ok, "{}".into()).await;
    assert_eq!(c, 422);
    let (c, _) = send(&app, "/api/scene", here, ok, "[]".into()).await;
    assert_eq!(c, 422);
}

#[tokio::test]
async fn only_pages_are_served() {
    let f = Folder::new("pages");
    let app = site(&f);
    let get = |p: &'static str| send(&app, p, "localhost", None, String::new());
    assert_eq!(get("/").await, (StatusCode::OK, b"<p>page</p>".to_vec()));
    for p in [
        "/secret.txt",
        "/../block.i",
        "/%2e%2e/block.i",
        "/.moose-rs/log.txt",
        "/a/b.js",
    ] {
        assert_eq!(get(p).await.0, 404, "{p}");
    }
}

#[tokio::test]
async fn scenes_travel_as_bytes() {
    let f = Folder::new("scene");
    let mesh = mrs_io_mesh(&f.0);
    let app = site(&f);
    let body = serde_json::json!({ "file": mesh, "request": SceneRequest::default() });
    let (c, v) = send(
        &app,
        "/api/scene",
        "localhost",
        Some("right-token"),
        body.to_string(),
    )
    .await;
    assert_eq!(c, 200, "{}", String::from_utf8_lossy(&v));
    assert_eq!(Scene::from_bytes(&v).unwrap().triangles.len(), 4);
}

/// One square as a result file.
fn mrs_io_mesh(folder: &Path) -> String {
    let mut m = mrs_mesh::Mesh::new(2);
    m.nodes = vec![[0., 0., 0.], [1., 0., 0.], [1., 1., 0.], [0., 1., 0.]];
    m.add_elem(mrs_mesh::ElemType::Quad4, &[0, 1, 2, 3], 0);
    let (e, _) = mrs_io::Exodus::from_mesh(&m);
    mrs_io::Writer::create(&folder.join("square.e"), &e, &[]).unwrap();
    "square.e".into()
}

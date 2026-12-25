// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! `moose-rs serve`: the registry of runs over HTTP (`SPECS.md` §19.1, `docs/SERVICE.md`).
//!
//! Who can use the service can start programs on this machine. So it listens on the loopback
//! address only, every request needs the token of the service, and a request that reached it
//! under a foreign name (DNS rebinding) is refused. The token is random and is written to
//! `<root>/.moose-rs/service.json`, a file that only the user can read; it is never printed.
//!
//! | Request | Answer |
//! |---|---|
//! | `GET /` | the service: version, folder, solver, engines |
//! | `GET /schema` | classes and parameters of the solver, as `moose-rs --json` |
//! | `POST /runs` | makes a run from `{"input": ...}` or `{"name": ..., "text": ...}` |
//! | `GET /runs`, `GET /runs/{id}` | runs with state and provenance |
//! | `POST /runs/{id}/cancel`, `.../checkpoint` | commands |
//! | `GET /runs/{id}/events?from=N&kinds=a,b` | the records as a stream of server-sent events |
//! | `GET /runs/{id}/files`, `.../files/{name}` | names and sizes; the bytes of one file |
//! | `POST /shutdown` | ends all runs and the service |
//!
//! Numbers of fields are never sent as JSON: result files are sent as their bytes.

use crate::http::{self, Refusal, Request, refuse};
use crate::registry::{self, Config, OWN, Registry, Source, Status};
use crate::run::Engine;
use mrs_core::{Error, Result};
use serde_json::{Value, json};
use std::io::{BufReader, Read, Write};
use std::net::{Ipv4Addr, SocketAddr, TcpListener, TcpStream};
use std::path::{Path, PathBuf};
use std::process::Stdio;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, PoisonError};
use std::time::{Duration, Instant};

/// Header with the token; `Authorization: Bearer` is taken as well.
pub const TOKEN: &str = "x-moose-rs-token";
/// Largest body of a request: an input as text.
const MOST_BODY: usize = 64 << 20;
/// Connections at a time; each has a thread.
const MOST_OPEN: usize = 64;
/// A request must arrive in this time.
const PATIENCE: Duration = Duration::from_secs(15);
/// The time a whole request may take to arrive; `PATIENCE` alone bounds only each single read.
const WHOLE_REQUEST: Duration = Duration::from_secs(60);

/// A stream that fails once the time for the whole request has passed.
struct Until {
    stream: TcpStream,
    end: Instant,
}

impl Read for Until {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let left = self.end.saturating_duration_since(Instant::now());
        if left.is_zero() {
            return Err(std::io::ErrorKind::TimedOut.into());
        }
        let _ = self.stream.set_read_timeout(Some(left.min(PATIENCE)));
        self.stream.read(buf)
    }
}
/// A stream without news says so this often, which also finds a reader that has gone.
const BEAT: Duration = Duration::from_secs(5);

const JSON: &str = "application/json";

/// The service on its port.
pub struct Server {
    listener: TcpListener,
    registry: Registry,
    token: String,
    stop: AtomicBool,
    open: AtomicUsize,
    schema: Mutex<Option<String>>,
}

/// A token from the random numbers of the operating system.
pub fn new_token() -> Result<String> {
    use std::io::Read;
    let mut b = [0u8; 24];
    let source = Path::new("/dev/urandom");
    let read = std::fs::File::open(source).and_then(|mut f| f.read_exact(&mut b));
    read.map_err(|e| {
        Error::io(format!(
            "no random numbers ({}: {e}); set MOOSE_RS_TOKEN to at least 16 characters",
            source.display()
        ))
    })?;
    Ok(b.iter().map(|b| format!("{b:02x}")).collect())
}

/// Compares without telling by the time taken how much is right.
fn same(a: &str, b: &str) -> bool {
    a.len() == b.len() && a.bytes().zip(b.bytes()).fold(0, |d, (x, y)| d | (x ^ y)) == 0
}

/// The name in a `Host` header is one of this machine.
fn is_local(host: &str) -> bool {
    let name = match host.strip_prefix('[') {
        Some(r) => r.split(']').next().unwrap_or(""),
        None => host.split(':').next().unwrap_or(""),
    };
    name == "localhost"
        || name
            .parse::<std::net::IpAddr>()
            .is_ok_and(|a| a.is_loopback())
}

fn failed(e: Error) -> Refusal {
    refuse(422, e.to_string())
}

/// What a request is answered with, unless it is a stream or a file.
type Reply = std::result::Result<(u16, Value), Refusal>;

impl Server {
    /// Listens on the loopback address; `port` 0 takes a free one.
    pub fn bind(registry: Registry, port: u16, token: String) -> Result<Arc<Self>> {
        if token.len() < 16 {
            return Err(Error::input("the token needs at least 16 characters"));
        }
        let listener = TcpListener::bind((Ipv4Addr::LOCALHOST, port))
            .map_err(|e| Error::io(format!("127.0.0.1:{port}: {e}")))?;
        Ok(Arc::new(Self {
            listener,
            registry,
            token,
            stop: AtomicBool::new(false),
            open: AtomicUsize::new(0),
            schema: Mutex::new(None),
        }))
    }

    pub fn address(&self) -> Result<SocketAddr> {
        self.listener.local_addr().map_err(Error::from)
    }

    pub fn registry(&self) -> &Registry {
        &self.registry
    }

    /// Answers requests until [`Server::shutdown`], each connection on a thread of its own.
    pub fn serve(self: &Arc<Self>) {
        for stream in self.listener.incoming() {
            if self.stop.load(Ordering::SeqCst) {
                break;
            }
            let Ok(stream) = stream else { continue };
            if self.open.fetch_add(1, Ordering::SeqCst) >= MOST_OPEN {
                self.open.fetch_sub(1, Ordering::SeqCst);
                let mut stream = stream;
                let _ = http::answer(&mut stream, 503, "text/plain", b"too many connections");
                continue;
            }
            let server = self.clone();
            std::thread::spawn(move || {
                server.connection(stream);
                server.open.fetch_sub(1, Ordering::SeqCst);
            });
        }
    }

    /// Lets [`Server::serve`] return. Runs are ended by [`Registry::close`].
    pub fn shutdown(&self) {
        self.stop.store(true, Ordering::SeqCst);
        // the loop looks at the flag when a connection arrives
        if let Ok(at) = self.listener.local_addr() {
            let _ = TcpStream::connect_timeout(&at, Duration::from_secs(1));
        }
    }

    fn connection(&self, stream: TcpStream) {
        let _ = stream.set_read_timeout(Some(PATIENCE));
        let _ = stream.set_write_timeout(Some(PATIENCE));
        let Ok(mut out) = stream.try_clone() else {
            return;
        };
        let until = Until {
            stream,
            end: Instant::now() + WHOLE_REQUEST,
        };
        // the name and the token are judged from the head, before a body is read
        let request = http::read_checked(&mut BufReader::new(until), MOST_BODY, |r| self.guard(r));
        let done = request.and_then(|r| self.route(&r, &mut out));
        let sent = match done {
            Ok(None) => Ok(()),
            Ok(Some((status, body))) => {
                http::answer(&mut out, status, JSON, body.to_string().as_bytes())
            }
            Err(r) => {
                let body = json!({"error": r.message}).to_string();
                http::answer(&mut out, r.status, JSON, body.as_bytes())
            }
        };
        // a reader that has gone is no fault of the service
        let _ = sent;
    }

    /// Checks the name of the server and the token.
    fn guard(&self, r: &Request) -> std::result::Result<(), Refusal> {
        if !r.header("host").is_some_and(is_local) {
            return Err(refuse(403, "this service has another name"));
        }
        let bearer = r
            .header("authorization")
            .and_then(|a| a.strip_prefix("Bearer "));
        let given = r.header(TOKEN).or(bearer).unwrap_or("");
        match same(given, &self.token) {
            true => Ok(()),
            false => Err(refuse(401, "the token is missing or wrong")),
        }
    }

    /// Answers a request; `None` if the answer was written to `out` already.
    fn route(
        &self,
        r: &Request,
        out: &mut TcpStream,
    ) -> std::result::Result<Option<(u16, Value)>, Refusal> {
        let path: Vec<&str> = r.path.iter().map(String::as_str).collect();
        let missing = || refuse(404, "there is nothing at this address");
        let known = |id: &str| {
            self.registry
                .get(id)
                .map_err(|e| refuse(404, e.to_string()))
        };
        let reply: Reply = match (r.method.as_str(), path.as_slice()) {
            ("GET", []) => Ok((200, self.hello())),
            ("GET", ["schema"]) => {
                let text = self.schema().map_err(failed)?;
                http::answer(out, 200, JSON, text.as_bytes()).map_err(gone)?;
                return Ok(None);
            }
            ("GET", ["runs"]) => {
                let runs: Vec<Value> = self.registry.list().iter().map(|i| i.to_json()).collect();
                Ok((200, runs.into()))
            }
            ("POST", ["runs"]) => {
                let made = self.registry.create(request(&r.body)?).map_err(failed)?;
                Ok((201, made.to_json()))
            }
            ("GET", ["runs", id]) => Ok((200, known(id)?.to_json())),
            ("POST", ["runs", id, "cancel"]) => {
                known(id)?;
                let force = match r.body.is_empty() {
                    true => false,
                    false => body(&r.body)?.get("force").and_then(Value::as_bool) == Some(true),
                };
                let info = self.registry.cancel(id, force).map_err(failed)?;
                Ok((200, info.to_json()))
            }
            ("POST", ["runs", id, "checkpoint"]) => {
                known(id)?;
                self.registry.checkpoint(id).map_err(failed)?;
                Ok((200, json!({"asked": "checkpoint"})))
            }
            ("GET", ["runs", id, "events"]) => {
                known(id)?;
                self.events(id, r, out)?;
                return Ok(None);
            }
            ("GET", ["runs", id, "files"]) => {
                known(id)?;
                let files = self.registry.files(id).map_err(failed)?;
                let list: Vec<Value> = (files.iter())
                    .map(|f| json!({"name": f.name, "size": f.size}))
                    .collect();
                Ok((200, list.into()))
            }
            ("GET", ["runs", id, "files", name @ ..]) => {
                known(id)?;
                let name = name.join("/");
                let file =
                    (self.registry.file(id, &name)).map_err(|e| refuse(404, e.to_string()))?;
                send_file(&file, out)?;
                return Ok(None);
            }
            ("POST", ["shutdown"]) => {
                self.registry.audit("shutdown", json!({})).map_err(failed)?;
                self.shutdown();
                Ok((200, json!({"asked": "shutdown"})))
            }
            (_, [] | ["schema"] | ["runs"] | ["runs", _] | ["shutdown"])
            | (_, ["runs", _, "cancel" | "checkpoint" | "events" | "files", ..]) => {
                Err(refuse(405, format!("'{}' cannot be done here", r.method)))
            }
            _ => Err(missing()),
        };
        reply.map(Some)
    }

    fn hello(&self) -> Value {
        let c = self.registry.config();
        let upstream: Vec<String> = (c.upstream.iter())
            .map(|p| p.to_string_lossy().into_owned())
            .collect();
        json!({
            "service": "moose-rs",
            "version": env!("CARGO_PKG_VERSION"),
            "folder": c.root.to_string_lossy(),
            "solver": c.solver.to_string_lossy(),
            "at_once": c.at_once,
            "engines": if upstream.is_empty() { vec!["native"] } else { vec!["native", "upstream"] },
            "upstream": upstream,
        })
    }

    /// The classes of the solver, asked once.
    fn schema(&self) -> Result<String> {
        let mut known = self.schema.lock().unwrap_or_else(PoisonError::into_inner);
        if let Some(s) = &*known {
            return Ok(s.clone());
        }
        let solver = &self.registry.config().solver;
        let out = std::process::Command::new(solver)
            .arg("--json")
            .stdin(Stdio::null())
            .output()
            .map_err(|e| Error::io(format!("cannot start '{}': {e}", solver.display())))?;
        let text = String::from_utf8_lossy(&out.stdout).into_owned();
        // what another program wrote is passed on only if it is what was asked for
        if !out.status.success() || serde_json::from_str::<Value>(&text).is_err() {
            return Err(Error::io("the solver does not describe its classes"));
        }
        *known = Some(text.clone());
        Ok(text)
    }

    /// The records of a run as server-sent events, until the run is over or the reader gone.
    fn events(
        &self,
        id: &str,
        r: &Request,
        out: &mut TcpStream,
    ) -> std::result::Result<(), Refusal> {
        let number = |text: &str| {
            text.parse::<u64>()
                .map_err(|_| refuse(400, format!("'{text}' is not a place in the stream")))
        };
        // a reader that comes again names the last record it has
        let mut from = match (r.query("from"), r.header("last-event-id")) {
            (Some(n), _) => number(n)?,
            (None, Some(n)) => number(n)? + 1,
            (None, None) => 0,
        };
        let kinds: Option<Vec<&str>> = r.query("kinds").map(|k| k.split(',').collect());
        http::head(out, 200, "text/event-stream", None).map_err(gone)?;
        loop {
            let page = self.registry.records(id, from, BEAT).map_err(failed)?;
            let mut text = String::new();
            for record in &page.records {
                if kinds.as_ref().is_none_or(|k| k.contains(&record.kind())) {
                    let (seq, kind, data) = (record.seq, record.kind(), record.data());
                    text.push_str(&format!("id: {seq}\nevent: {kind}\ndata: {data}\n\n"));
                }
            }
            from = page.next;
            if page.over {
                let status = self.registry.get(id).map_or(Status::Failed, |i| i.status);
                let data = json!({"status": status.word(), "next": from});
                text.push_str(&format!("event: end\ndata: {data}\n\n"));
            } else if text.is_empty() {
                text.push_str(": waiting\n\n");
            }
            // an error here is a reader that has gone
            if out
                .write_all(text.as_bytes())
                .and_then(|()| out.flush())
                .is_err()
                || page.over
            {
                return Ok(());
            }
            if self.stop.load(Ordering::SeqCst) {
                return Ok(());
            }
        }
    }
}

/// The answer could not be written: there is nobody to tell.
fn gone(_: std::io::Error) -> Refusal {
    refuse(400, "the reader has gone")
}

fn body(bytes: &[u8]) -> std::result::Result<Value, Refusal> {
    let v: Value = serde_json::from_slice(bytes)
        .map_err(|e| refuse(400, format!("the body is not JSON: {e}")))?;
    match v.is_object() {
        true => Ok(v),
        false => Err(refuse(400, "the body is not a JSON object")),
    }
}

/// What `POST /runs` asks for.
fn request(bytes: &[u8]) -> std::result::Result<registry::Request, Refusal> {
    let v = body(bytes)?;
    let bad = |what: &str| refuse(400, format!("the description of the run is wrong: {what}"));
    let known = [
        "input",
        "name",
        "text",
        "overrides",
        "engine",
        "upstream_exe",
        "threads",
    ];
    if let Some(other) = v
        .as_object()
        .and_then(|o| o.keys().find(|k| !known.contains(&k.as_str())))
    {
        return Err(bad(&format!("'{other}' is not known")));
    }
    let text = |name: &str| match v.get(name) {
        None | Some(Value::Null) => Ok(None),
        Some(Value::String(s)) => Ok(Some(s.clone())),
        Some(_) => Err(bad(&format!("'{name}' is not a text"))),
    };
    let input = match (text("input")?, text("name")?, text("text")?) {
        (Some(file), None, None) => Source::File(file),
        (None, Some(name), Some(text)) => Source::Text { name, text },
        _ => return Err(bad("give 'input', or 'name' and 'text'")),
    };
    let overrides = match v.get("overrides") {
        None | Some(Value::Null) => Vec::new(),
        Some(Value::Array(a)) => (a.iter())
            .map(|o| {
                o.as_str()
                    .map(String::from)
                    .ok_or_else(|| bad("'overrides' holds texts"))
            })
            .collect::<std::result::Result<_, _>>()?,
        Some(_) => return Err(bad("'overrides' is not a list")),
    };
    let engine = match text("engine")? {
        None => Engine::Native,
        Some(e) => {
            Engine::parse(&e).ok_or_else(|| bad("the engines are 'native' and 'upstream'"))?
        }
    };
    let threads = match v.get("threads") {
        None | Some(Value::Null) => None,
        Some(n) => {
            let n = n.as_u64().and_then(|n| usize::try_from(n).ok());
            Some(
                n.filter(|n| *n > 0)
                    .ok_or_else(|| bad("'threads' is not a count"))?,
            )
        }
    };
    Ok(registry::Request {
        input,
        overrides,
        engine,
        upstream_exe: text("upstream_exe")?.map(PathBuf::from),
        threads,
    })
}

/// Sends a file as its bytes.
fn send_file(file: &Path, out: &mut TcpStream) -> std::result::Result<(), Refusal> {
    let unreadable = |e: std::io::Error| refuse(404, format!("the file cannot be read: {e}"));
    let mut f = std::fs::File::open(file).map_err(unreadable)?;
    let length = f.metadata().map_err(unreadable)?.len();
    let kind = match file.extension().and_then(|e| e.to_str()) {
        Some("csv") => "text/csv; charset=utf-8",
        Some("json") => JSON,
        Some("txt" | "i" | "jsonl") => "text/plain; charset=utf-8",
        _ => "application/octet-stream",
    };
    http::head(out, 200, kind, Some(length)).map_err(gone)?;
    // a file that grows while it is read is cut at the length that was stated
    let mut part = std::io::Read::take(&mut f, length);
    let sent = std::io::copy(&mut part, out).and_then(|_| out.flush());
    sent.map_err(gone)
}

/// Writes the address and the token for the clients of this user.
fn announce(file: &Path, address: &SocketAddr, token: &str) -> Result<()> {
    let text =
        json!({"address": address.to_string(), "token": token, "process": std::process::id()});
    let mut options = std::fs::OpenOptions::new();
    options.write(true).create(true).truncate(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        options.mode(0o600);
    }
    let failed = |e: std::io::Error| Error::io(format!("{}: {e}", file.display()));
    // a file left by an earlier service may be readable by others
    let _ = std::fs::remove_file(file);
    let mut f = options.open(file).map_err(failed)?;
    writeln!(f, "{text:#}").map_err(failed)
}

pub const USAGE: &str = "\
usage: moose-rs serve [FOLDER] [options]

  FOLDER               inputs are below this folder; runs are kept in FOLDER/.moose-rs
                       (default: the current folder)
  --port N             port on 127.0.0.1 (default: a free one)
  --at-once N          runs that are solved at the same time (default: 1)
  --upstream-exe FILE  a MOOSE executable that runs may name as upstream engine; may be repeated
  --solver FILE        the program moose-rs for the runs (default: this one)

The address and the token are written to FOLDER/.moose-rs/service.json, which only you can
read. The service listens on this machine only; see docs/SERVICE.md.";

/// `moose-rs serve`: runs the service until it is told to shut down. `program` is this program.
pub fn command(args: &[String], program: &Path) -> Result<bool> {
    let mut config = Config {
        root: ".".into(),
        solver: program.to_path_buf(),
        at_once: 1,
        upstream: Vec::new(),
    };
    let mut port = 0;
    let mut it = args.iter();
    while let Some(a) = it.next() {
        let mut value = || {
            it.next()
                .ok_or_else(|| Error::input(format!("option '{a}' needs a value")))
        };
        let count = |v: &String| {
            v.parse::<u16>()
                .map_err(|_| Error::input(format!("'{v}' is not a number for '{a}'")))
        };
        match a.as_str() {
            "-h" | "--help" => {
                println!("{USAGE}");
                return Ok(true);
            }
            "--port" => port = count(value()?)?,
            "--at-once" => config.at_once = count(value()?)?.into(),
            "--upstream-exe" => config.upstream.push(value()?.into()),
            "--solver" => config.solver = value()?.into(),
            _ if a.starts_with('-') => {
                return Err(Error::input(format!("unknown option '{a}'\n\n{USAGE}")));
            }
            _ => config.root = a.into(),
        }
    }
    let token = match std::env::var("MOOSE_RS_TOKEN") {
        Ok(t) if t.len() >= 16 => t,
        Ok(_) => return Err(Error::input("MOOSE_RS_TOKEN needs at least 16 characters")),
        Err(_) => new_token()?,
    };
    let registry = Registry::open(config)?;
    let server = Server::bind(registry.clone(), port, token.clone())?;
    let address = server.address()?;
    let file = registry.config().root.join(OWN).join("service.json");
    announce(&file, &address, &token)?;
    registry.audit("serve", json!({"address": address.to_string()}))?;
    println!("moose-rs service for {}", registry.config().root.display());
    println!("listening on http://{address}");
    println!("address and token: {}", file.display());
    server.serve();
    registry.close(Duration::from_secs(10));
    let _ = std::fs::remove_file(&file);
    Ok(true)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_of_this_machine() {
        for host in [
            "127.0.0.1:8017",
            "localhost",
            "localhost:1",
            "[::1]:80",
            "127.0.0.2",
        ] {
            assert!(is_local(host), "{host}");
        }
        for host in [
            "example.org",
            "127.0.0.1.example.org:80",
            "10.0.0.1",
            "",
            "[::2]:80",
            "localhost.evil",
        ] {
            assert!(!is_local(host), "{host}");
        }
    }

    #[test]
    fn tokens() {
        let (a, b) = (new_token().expect("a token"), new_token().expect("a token"));
        assert_eq!(a.len(), 48);
        assert_ne!(a, b);
        assert!(same(&a, &a) && !same(&a, &b) && !same(&a, &a[1..]) && !same("", &a));
    }

    #[test]
    fn the_description_of_a_run() {
        let r = request(
            br#"{"input":"a.i","overrides":["Mesh/nx=2"],"engine":"upstream","threads":2}"#,
        );
        let r = r.expect("a request");
        assert_eq!(r.input, Source::File("a.i".into()));
        assert_eq!((r.engine, r.threads), (Engine::Upstream, Some(2)));
        let r = request(br#"{"name":"a.i","text":"[Mesh]\n[]"}"#).expect("a request");
        assert!(matches!(r.input, Source::Text { .. }));
        for bad in [
            "",
            "[]",
            "{}",
            r#"{"input":1}"#,
            r#"{"input":"a.i","text":"x"}"#,
            r#"{"input":"a.i","overrides":"x=1"}"#,
            r#"{"input":"a.i","overrides":[1]}"#,
            r#"{"input":"a.i","engine":"fast"}"#,
            r#"{"input":"a.i","threads":0}"#,
            r#"{"input":"a.i","command":"rm"}"#,
        ] {
            assert_eq!(request(bad.as_bytes()).expect_err(bad).status, 400, "{bad}");
        }
    }
}

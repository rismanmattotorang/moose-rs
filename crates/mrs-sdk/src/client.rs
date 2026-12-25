// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! The client of the service.

use mrs_control::registry::{FileEntry, OWN, Request, Source};
use mrs_control::service::TOKEN;
use mrs_control::{Engine, Info, Record};
use serde_json::{Value, json};
use std::fmt;
use std::io::{BufRead, BufReader, Read, Write};
use std::net::TcpStream;
use std::path::{Path, PathBuf};
use std::process::{Child, Stdio};
use std::time::{Duration, Instant};

/// What can go wrong between a client and the service.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Error {
    /// The service cannot be reached or started.
    Connection(String),
    /// The service refused the request; `status` is that of HTTP.
    Refused { status: u16, message: String },
    /// An answer of the service is not what its interface says.
    Protocol(String),
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Connection(m) => write!(f, "the service cannot be reached: {m}"),
            Self::Refused { status, message } => write!(f, "refused ({status}): {message}"),
            Self::Protocol(m) => write!(f, "the answer of the service is not understood: {m}"),
        }
    }
}

impl std::error::Error for Error {}

pub type Result<T> = std::result::Result<T, Error>;

fn connection(e: impl fmt::Display) -> Error {
    Error::Connection(e.to_string())
}
fn protocol(e: impl fmt::Display) -> Error {
    Error::Protocol(e.to_string())
}

/// How [`Client::start`] starts a service.
#[derive(Clone, Debug)]
pub struct Start {
    /// The program `moose-rs`; without one, `MOOSE_RS_SOLVER`, else `moose-rs` of the search
    /// path.
    pub solver: Option<PathBuf>,
    /// Runs that are solved at the same time.
    pub at_once: usize,
    /// MOOSE executables that runs may name as upstream engine.
    pub upstream: Vec<PathBuf>,
    /// Variables added to the environment of the service and its runs, for instance the
    /// library path of an upstream executable.
    pub env: Vec<(String, String)>,
    /// How long to wait for the service.
    pub patience: Duration,
}

impl Default for Start {
    fn default() -> Self {
        Self {
            solver: None,
            at_once: 1,
            upstream: Vec::new(),
            env: Vec::new(),
            patience: Duration::from_secs(30),
        }
    }
}

/// A table of a CSV file: the names of its columns and their numbers.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Table {
    pub names: Vec<String>,
    pub columns: Vec<Vec<f64>>,
}

impl Table {
    /// Reads a file as the CSV output of MOOSE writes it: a line of names, lines of numbers.
    /// A cell that is no number is not-a-number.
    pub fn parse(text: &str) -> Self {
        let mut lines = text.lines().filter(|l| !l.trim().is_empty());
        let names: Vec<String> = (lines.next().unwrap_or_default().split(','))
            .map(|n| n.trim().to_string())
            .collect();
        let mut columns = vec![Vec::new(); names.len()];
        for line in lines {
            let mut cells = line.split(',');
            for column in &mut columns {
                let cell = cells.next().unwrap_or_default();
                column.push(cell.trim().parse().unwrap_or(f64::NAN));
            }
        }
        Self { names, columns }
    }

    pub fn column(&self, name: &str) -> Option<&[f64]> {
        let at = self.names.iter().position(|n| n == name)?;
        Some(&self.columns[at])
    }
}

/// A connection to a service. If this client started the service, it also ends it when dropped.
#[derive(Debug)]
pub struct Client {
    address: String,
    token: String,
    child: Option<Child>,
}

/// The head of an answer and what is left to read of it.
struct Answer {
    status: u16,
    body: BufReader<TcpStream>,
}

impl Client {
    /// A client of the service at `address` (`127.0.0.1:port`) with its token.
    pub fn at(address: impl Into<String>, token: impl Into<String>) -> Self {
        Self {
            address: address.into(),
            token: token.into(),
            child: None,
        }
    }

    /// Connects to the service that runs for `folder`, by the file that it wrote there.
    pub fn connect(folder: &Path) -> Result<Self> {
        let client = Self::read(folder, None)?;
        client.hello()?;
        Ok(client)
    }

    /// Reads `service.json`; with `process`, only the file of that process counts.
    fn read(folder: &Path, process: Option<u32>) -> Result<Self> {
        let file = folder.join(OWN).join("service.json");
        let none = |e: &dyn fmt::Display| {
            connection(format!(
                "{}: {e}; start a service with 'moose-rs serve {}'",
                file.display(),
                folder.display()
            ))
        };
        let text = std::fs::read_to_string(&file).map_err(|e| none(&e))?;
        let v: Value = serde_json::from_str(&text).map_err(|e| none(&e))?;
        let field = |name: &str| v.get(name).and_then(Value::as_str).map(String::from);
        let (Some(address), Some(token)) = (field("address"), field("token")) else {
            return Err(none(&"it names no address and token"));
        };
        if process.is_some_and(|p| v.get("process").and_then(Value::as_u64) != Some(p.into())) {
            return Err(none(&"it is of another process"));
        }
        Ok(Self::at(address, token))
    }

    /// Starts a service for `folder` and connects to it. The service ends with this client.
    pub fn start(folder: &Path, how: &Start) -> Result<Self> {
        let solver = (how.solver.clone())
            .or_else(|| std::env::var_os("MOOSE_RS_SOLVER").map(PathBuf::from))
            .unwrap_or_else(|| "moose-rs".into());
        let mut command = std::process::Command::new(&solver);
        command.arg("serve").arg(folder);
        command.args(["--at-once", &how.at_once.max(1).to_string()]);
        for exe in &how.upstream {
            command.arg("--upstream-exe").arg(exe);
        }
        // the token comes by the file; a token in the environment would be inherited by all
        command.env_remove("MOOSE_RS_TOKEN");
        command.envs(how.env.iter().map(|(k, v)| (k, v)));
        // what the service complains about is kept beside its other files
        let own = folder.join(OWN);
        let log = own.join("service.log");
        let complaints = std::fs::create_dir_all(&own)
            .and_then(|()| std::fs::File::create(&log))
            .map_err(|e| connection(format!("{}: {e}", log.display())))?;
        let mut child = command
            .stdin(Stdio::null())
            .stdout(Stdio::null())
            .stderr(complaints)
            .spawn()
            .map_err(|e| connection(format!("cannot start '{}': {e}", solver.display())))?;
        let until = Instant::now() + how.patience;
        loop {
            if let Ok(mut client) = Self::read(folder, Some(child.id()))
                && client.hello().is_ok()
            {
                client.child = Some(child);
                return Ok(client);
            }
            let ended = child.try_wait().map_err(connection)?.is_some();
            if ended || Instant::now() > until {
                let _ = child.kill();
                let _ = child.wait();
                let why = std::fs::read_to_string(&log).unwrap_or_default();
                let why = why.trim();
                return Err(connection(match (ended, why.is_empty()) {
                    (_, false) => format!("'{} serve' said: {why}", solver.display()),
                    (true, true) => format!("'{} serve' ended at once", solver.display()),
                    (false, true) => format!("'{} serve' did not answer in time", solver.display()),
                }));
            }
            std::thread::sleep(Duration::from_millis(50));
        }
    }

    pub fn address(&self) -> &str {
        &self.address
    }

    /// Sends a request and reads the head of the answer.
    fn send(&self, method: &str, path: &str, body: Option<&[u8]>) -> Result<Answer> {
        let mut stream = TcpStream::connect(&self.address).map_err(connection)?;
        let length = body.map_or(0, <[u8]>::len);
        let head = format!(
            "{method} {path} HTTP/1.1\r\nHost: {}\r\n{TOKEN}: {}\r\nContent-Length: {length}\r\n\
             Connection: close\r\n\r\n",
            self.address, self.token
        );
        stream.write_all(head.as_bytes()).map_err(connection)?;
        stream
            .write_all(body.unwrap_or_default())
            .map_err(connection)?;
        stream.flush().map_err(connection)?;
        let mut reader = BufReader::new(stream);
        let mut line = String::new();
        reader.read_line(&mut line).map_err(connection)?;
        let status = line.split(' ').nth(1).and_then(|s| s.parse().ok());
        let status = status.ok_or_else(|| protocol(format!("first line '{}'", line.trim())))?;
        // the body ends with the connection, so the other headers are not needed
        loop {
            line.clear();
            let n = reader.read_line(&mut line).map_err(connection)?;
            if n == 0 || line.trim().is_empty() {
                break;
            }
        }
        Ok(Answer {
            status,
            body: reader,
        })
    }

    /// The bytes of an answer; a status that is not one of success is an error.
    fn bytes(&self, method: &str, path: &str, body: Option<&Value>) -> Result<Vec<u8>> {
        let sent = body.map(|b| b.to_string().into_bytes());
        let mut answer = self.send(method, path, sent.as_deref())?;
        let mut bytes = Vec::new();
        answer.body.read_to_end(&mut bytes).map_err(connection)?;
        match answer.status {
            200..300 => Ok(bytes),
            status => Err(refused(status, &bytes)),
        }
    }

    fn json(&self, method: &str, path: &str, body: Option<&Value>) -> Result<Value> {
        serde_json::from_slice(&self.bytes(method, path, body)?).map_err(protocol)
    }

    fn info(&self, method: &str, path: &str, body: Option<&Value>) -> Result<Info> {
        Info::from_json(&self.json(method, path, body)?).map_err(protocol)
    }

    /// The service: `version`, `folder`, `solver`, `engines`.
    pub fn hello(&self) -> Result<Value> {
        self.json("GET", "/", None)
    }

    /// The classes of the solver with their parameters, as `moose-rs --json` prints them.
    pub fn schema(&self) -> Result<Value> {
        self.json("GET", "/schema", None)
    }

    /// Makes a run; it is solved when its turn comes.
    pub fn create(&self, request: &Request) -> Result<Info> {
        let mut v = match &request.input {
            Source::File(file) => json!({"input": file}),
            Source::Text { name, text } => json!({"name": name, "text": text}),
        };
        v["overrides"] = json!(request.overrides);
        v["engine"] = request.engine.word().into();
        if request.engine == Engine::Upstream
            && let Some(exe) = &request.upstream_exe
        {
            v["upstream_exe"] = exe.to_string_lossy().into();
        }
        if let Some(n) = request.threads {
            v["threads"] = n.into();
        }
        self.info("POST", "/runs", Some(&v))
    }

    /// All runs, the oldest first.
    pub fn runs(&self) -> Result<Vec<Info>> {
        let v = self.json("GET", "/runs", None)?;
        let list = v.as_array().ok_or_else(|| protocol("no list of runs"))?;
        list.iter()
            .map(|i| Info::from_json(i).map_err(protocol))
            .collect()
    }

    pub fn run(&self, id: &str) -> Result<Info> {
        self.info("GET", &format!("/runs/{}", segment(id)), None)
    }

    /// Ends a run: after its present time step, or at once with `force`.
    pub fn cancel(&self, id: &str, force: bool) -> Result<Info> {
        let path = format!("/runs/{}/cancel", segment(id));
        self.info("POST", &path, Some(&json!({"force": force})))
    }

    /// Asks a run for a checkpoint after its present time step.
    pub fn checkpoint(&self, id: &str) -> Result<()> {
        let path = format!("/runs/{}/checkpoint", segment(id));
        self.json("POST", &path, None).map(|_| ())
    }

    /// The records of a run from number `from` on, as they come, until the run is over.
    pub fn events(&self, id: &str, from: u64) -> Result<Events> {
        let path = format!("/runs/{}/events?from={from}", segment(id));
        let mut answer = self.send("GET", &path, None)?;
        if answer.status != 200 {
            let mut bytes = Vec::new();
            answer.body.read_to_end(&mut bytes).map_err(connection)?;
            return Err(refused(answer.status, &bytes));
        }
        Ok(Events {
            lines: answer.body,
            next: from,
            over: false,
        })
    }

    /// Waits until a run is over and gives its final state. A stream that breaks is taken up
    /// where it broke.
    pub fn wait(&self, id: &str) -> Result<Info> {
        let mut from = 0;
        loop {
            let mut events = self.events(id, from)?;
            for record in &mut events {
                record?;
            }
            if events.over {
                return self.run(id);
            }
            from = events.next;
            std::thread::sleep(Duration::from_millis(200));
        }
    }

    /// The files in the folder of a run.
    pub fn files(&self, id: &str) -> Result<Vec<FileEntry>> {
        let v = self.json("GET", &format!("/runs/{}/files", segment(id)), None)?;
        let list = v.as_array().ok_or_else(|| protocol("no list of files"))?;
        let entry = |f: &Value| {
            Some(FileEntry {
                name: f.get("name")?.as_str()?.to_string(),
                size: f.get("size")?.as_u64()?,
            })
        };
        let all: Option<Vec<FileEntry>> = list.iter().map(entry).collect();
        all.ok_or_else(|| protocol("a file without name or size"))
    }

    /// The bytes of a file of a run, named as in [`Client::files`].
    pub fn file(&self, id: &str, name: &str) -> Result<Vec<u8>> {
        let name: Vec<String> = name.split('/').map(segment).collect();
        let path = format!("/runs/{}/files/{}", segment(id), name.join("/"));
        self.bytes("GET", &path, None)
    }

    /// A CSV file of a run as a table.
    pub fn csv(&self, id: &str, name: &str) -> Result<Table> {
        let bytes = self.file(id, name)?;
        Ok(Table::parse(&String::from_utf8_lossy(&bytes)))
    }

    /// Ends the service and its runs. A client that started the service does this when it is
    /// dropped; any other client may ask for it.
    pub fn shutdown(mut self) -> Result<()> {
        let asked = self.json("POST", "/shutdown", None).map(|_| ());
        self.reap();
        asked
    }

    /// Waits for a service that this client started; one that does not end is ended.
    fn reap(&mut self) {
        let Some(mut child) = self.child.take() else {
            return;
        };
        let until = Instant::now() + Duration::from_secs(15);
        while Instant::now() < until {
            if matches!(child.try_wait(), Ok(Some(_))) {
                return;
            }
            std::thread::sleep(Duration::from_millis(50));
        }
        let _ = child.kill();
        let _ = child.wait();
    }
}

impl Drop for Client {
    fn drop(&mut self) {
        if self.child.is_some() {
            let _ = self.json("POST", "/shutdown", None);
            self.reap();
        }
    }
}

/// A part of a path with everything but plain characters as `%xx`.
fn segment(text: &str) -> String {
    let plain = |b: u8| b.is_ascii_alphanumeric() || b"-_.~".contains(&b);
    (text.bytes())
        .map(|b| match plain(b) {
            true => char::from(b).to_string(),
            false => format!("%{b:02X}"),
        })
        .collect()
}

fn refused(status: u16, body: &[u8]) -> Error {
    let v: Option<Value> = serde_json::from_slice(body).ok();
    let message = v.as_ref().and_then(|v| v.get("error")?.as_str());
    Error::Refused {
        status,
        message: message.map_or_else(|| String::from_utf8_lossy(body).into_owned(), String::from),
    }
}

/// The records of a run as they arrive. The iterator ends when the run is over, or when the
/// connection breaks; [`Events::over`] tells which, and [`Events::next`] where to go on.
pub struct Events {
    lines: BufReader<TcpStream>,
    next: u64,
    over: bool,
}

impl Events {
    /// The run is over and all its records were given.
    pub fn over(&self) -> bool {
        self.over
    }
    /// The number of the record that would come next.
    pub fn next_record(&self) -> u64 {
        self.next
    }
}

impl Iterator for Events {
    type Item = Result<Record>;

    fn next(&mut self) -> Option<Self::Item> {
        // one event: lines 'field: value' up to an empty line
        let (mut id, mut kind, mut data) = (None, String::new(), String::new());
        let mut line = String::new();
        loop {
            line.clear();
            match self.lines.read_line(&mut line) {
                Ok(0) | Err(_) => return None,
                Ok(_) => {}
            }
            let text = line.trim_end_matches(['\r', '\n']);
            if let Some(v) = text.strip_prefix("id: ") {
                id = v.parse::<u64>().ok();
            } else if let Some(v) = text.strip_prefix("event: ") {
                kind = v.to_string();
            } else if let Some(v) = text.strip_prefix("data: ") {
                data.push_str(v);
            } else if text.is_empty() && kind == "end" {
                self.over = true;
                return None;
            } else if text.is_empty() && !data.is_empty() {
                let Some(seq) = id else {
                    return Some(Err(protocol("a record without number")));
                };
                self.next = seq + 1;
                return Some(Record::parse(seq, &data).map_err(protocol));
            }
            // a line that starts with ':' says that the service is there
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_table_is_read() {
        let t = Table::parse("time,T_max,T_mean\n0,300,300\n10, 301.5,3.0e2\n20,,x\n\n");
        assert_eq!(t.names, ["time", "T_max", "T_mean"]);
        assert_eq!(t.column("time"), Some(&[0.0, 10.0, 20.0][..]));
        assert_eq!(t.column("T_max").map(|c| c[1]), Some(301.5));
        assert!(t.column("T_mean").is_some_and(|c| c[2].is_nan()));
        assert_eq!(t.column("none"), None);
        assert_eq!(
            Table::parse(""),
            Table {
                names: vec!["".into()],
                columns: vec![vec![]]
            }
        );
    }

    #[test]
    fn parts_of_a_path() {
        assert_eq!(segment("heat_block_out.csv"), "heat_block_out.csv");
        assert_eq!(segment("a b/../c?x#"), "a%20b%2F..%2Fc%3Fx%23");
    }

    #[test]
    fn a_refusal_names_its_reason() {
        let e = refused(422, br#"{"error":"'x' is outside"}"#);
        assert_eq!(e.to_string(), "refused (422): 'x' is outside");
        assert_eq!(refused(500, b"plain").to_string(), "refused (500): plain");
    }

    #[test]
    fn no_service_is_an_error_that_says_what_to_do() {
        let dir = std::env::temp_dir().join(format!("mrs-sdk-none-{}", std::process::id()));
        let e = Client::connect(&dir).expect_err("nothing there");
        assert!(e.to_string().contains("moose-rs serve"), "{e}");
    }
}

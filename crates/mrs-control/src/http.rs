// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! As much of HTTP/1.1 as the service needs: one request per connection, a body with a stated
//! length, answers with a stated length or until the connection closes. Written on the
//! standard library, so that the solver's workspace needs no asynchronous runtime for a
//! service that talks to this machine only; `axum` stays the choice for the generated
//! interfaces of `SPECS.md` §19.1.
//!
//! What arrives is data of another program: every length is bounded and what does not parse is
//! refused with a status, never guessed.

use std::io::{BufRead, Read, Write};

/// Longest request line and headers together.
const MOST_HEAD: u64 = 16 << 10;
const MOST_HEADERS: usize = 100;

/// A request as it was sent.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Request {
    pub method: String,
    /// The parts of the path between `/`, decoded.
    pub path: Vec<String>,
    pub query: Vec<(String, String)>,
    /// Names in lower case.
    pub headers: Vec<(String, String)>,
    pub body: Vec<u8>,
}

/// A request that is not answered, with the status that says why.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Refusal {
    pub status: u16,
    pub message: String,
}

pub fn refuse(status: u16, message: impl Into<String>) -> Refusal {
    Refusal {
        status,
        message: message.into(),
    }
}

impl Request {
    pub fn header(&self, name: &str) -> Option<&str> {
        let found = self.headers.iter().find(|(n, _)| n == name);
        found.map(|(_, v)| v.as_str())
    }
    pub fn query(&self, name: &str) -> Option<&str> {
        let found = self.query.iter().find(|(n, _)| n == name);
        found.map(|(_, v)| v.as_str())
    }
}

/// `%41` and `+` of a query as the bytes they stand for.
fn decode(text: &str, plus: bool) -> Result<String, Refusal> {
    let bad = || refuse(400, "the address of the request is not understood");
    let bytes = text.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        match bytes[i] {
            b'%' => {
                let hex = bytes.get(i + 1..i + 3).ok_or_else(bad)?;
                let hex = std::str::from_utf8(hex).map_err(|_| bad())?;
                out.push(u8::from_str_radix(hex, 16).map_err(|_| bad())?);
                i += 2;
            }
            b'+' if plus => out.push(b' '),
            b => out.push(b),
        }
        i += 1;
    }
    let text = String::from_utf8(out).map_err(|_| bad())?;
    match text.contains('\0') {
        true => Err(bad()),
        false => Ok(text),
    }
}

/// Reads one request. `most_body` bounds its body.
pub fn read(from: &mut impl BufRead, most_body: usize) -> Result<Request, Refusal> {
    read_checked(from, most_body, |_| Ok(()))
}

/// Reads one request, calling `check` on its head before any of the body is read, so that a client
/// that is not let in never makes the service read or hold its body.
pub fn read_checked(
    from: &mut impl BufRead,
    most_body: usize,
    check: impl FnOnce(&Request) -> Result<(), Refusal>,
) -> Result<Request, Refusal> {
    let bad = |what: &str| refuse(400, format!("the request is not understood: {what}"));
    let mut head = (&mut *from).take(MOST_HEAD);
    let mut line = String::new();
    let mut next = |line: &mut String| -> Result<(), Refusal> {
        line.clear();
        match head.read_line(line) {
            Ok(n) if n > 0 && line.ends_with('\n') => {
                line.truncate(line.trim_end_matches(['\r', '\n']).len());
                Ok(())
            }
            Ok(_) if head.limit() == 0 => Err(refuse(431, "the head of the request is too long")),
            Ok(_) => Err(bad("it ended early")),
            Err(e) => Err(bad(&e.to_string())),
        }
    };
    next(&mut line)?;
    let mut words = line.split(' ');
    let (Some(method), Some(target), Some(version), None) =
        (words.next(), words.next(), words.next(), words.next())
    else {
        return Err(bad("its first line"));
    };
    if !version.starts_with("HTTP/1.") {
        return Err(refuse(505, "only HTTP/1.1 is spoken here"));
    }
    let (path, query) = target.split_once('?').unwrap_or((target, ""));
    if !path.starts_with('/') {
        return Err(bad("its address"));
    }
    let mut request = Request {
        method: method.to_string(),
        ..Request::default()
    };
    for part in path.split('/').filter(|p| !p.is_empty()) {
        request.path.push(decode(part, false)?);
    }
    for pair in query.split('&').filter(|p| !p.is_empty()) {
        let (name, value) = pair.split_once('=').unwrap_or((pair, ""));
        (request.query).push((decode(name, true)?, decode(value, true)?));
    }
    loop {
        next(&mut line)?;
        if line.is_empty() {
            break;
        }
        let (name, value) = line.split_once(':').ok_or_else(|| bad("a header"))?;
        if request.headers.len() == MOST_HEADERS {
            return Err(refuse(431, "the request has too many headers"));
        }
        (request.headers).push((name.trim().to_ascii_lowercase(), value.trim().to_string()));
    }
    if request.header("transfer-encoding").is_some() {
        return Err(refuse(411, "a body needs its length (Content-Length)"));
    }
    let length = match request.header("content-length") {
        Some(l) => l.parse::<usize>().map_err(|_| bad("the length"))?,
        None => 0,
    };
    if length > most_body {
        return Err(refuse(413, "the body of the request is too large"));
    }
    check(&request)?;
    // grows with what arrives; the claimed length is not trusted to allocate
    let mut body = Vec::new();
    (&mut *from)
        .take(length as u64)
        .read_to_end(&mut body)
        .map_err(|_| bad("its body ended early"))?;
    if body.len() != length {
        return Err(bad("its body ended early"));
    }
    request.body = body;
    Ok(request)
}

fn reason(status: u16) -> &'static str {
    match status {
        200 => "OK",
        201 => "Created",
        400 => "Bad Request",
        401 => "Unauthorized",
        403 => "Forbidden",
        404 => "Not Found",
        405 => "Method Not Allowed",
        411 => "Length Required",
        413 => "Content Too Large",
        422 => "Unprocessable Content",
        431 => "Request Header Fields Too Large",
        503 => "Service Unavailable",
        505 => "HTTP Version Not Supported",
        _ => "Error",
    }
}

/// The first lines of an answer. `length` is that of the body; without one the body ends with
/// the connection.
pub fn head(
    to: &mut impl Write,
    status: u16,
    kind: &str,
    length: Option<u64>,
) -> std::io::Result<()> {
    write!(to, "HTTP/1.1 {status} {}\r\n", reason(status))?;
    write!(to, "Content-Type: {kind}\r\n")?;
    if let Some(n) = length {
        write!(to, "Content-Length: {n}\r\n")?;
    }
    // no page of another site may read or embed an answer, and nothing keeps one
    to.write_all(
        b"Connection: close\r\nCache-Control: no-store\r\nX-Content-Type-Options: nosniff\r\n\
          X-Frame-Options: DENY\r\nReferrer-Policy: no-referrer\r\n\r\n",
    )
}

/// A whole answer.
pub fn answer(to: &mut impl Write, status: u16, kind: &str, body: &[u8]) -> std::io::Result<()> {
    head(to, status, kind, Some(body.len() as u64))?;
    to.write_all(body)?;
    to.flush()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(text: &str) -> Result<Request, Refusal> {
        read(&mut text.as_bytes(), 16)
    }

    #[test]
    fn a_refused_head_leaves_the_body_unread() {
        let text = "POST /runs HTTP/1.1\r\nHost: x\r\nContent-Length: 8\r\n\r\n12345678";
        let mut from = text.as_bytes();
        let refused = read_checked(&mut from, 16, |_| Err(refuse(401, "no"))).expect_err("refused");
        assert_eq!(refused.status, 401);
        assert_eq!(from, b"12345678", "the body must still be waiting");
    }

    #[test]
    fn a_body_shorter_than_its_length_is_refused() {
        let r = parse("POST / HTTP/1.1\r\nContent-Length: 9\r\n\r\n123");
        assert_eq!(r.expect_err("short").status, 400);
    }

    #[test]
    fn a_request_is_read() {
        let r = parse(
            "POST /runs/r0001/files/a%20b/c.csv?from=3&kinds=step%2Clog&x HTTP/1.1\r\n\
             Host: 127.0.0.1:8\r\nX-Moose-Rs-Token:  abc \r\nContent-Length: 4\r\n\r\n{} \nrest",
        )
        .expect("a request");
        assert_eq!(r.method, "POST");
        assert_eq!(r.path, ["runs", "r0001", "files", "a b", "c.csv"]);
        assert_eq!(r.query("from"), Some("3"));
        assert_eq!(r.query("kinds"), Some("step,log"));
        assert_eq!(r.query("x"), Some(""));
        assert_eq!(r.header("host"), Some("127.0.0.1:8"));
        assert_eq!(r.header("x-moose-rs-token"), Some("abc"));
        assert_eq!(r.body, b"{} \n");
        assert_eq!(
            parse("GET / HTTP/1.1\n\n").expect("a request").path,
            [""; 0]
        );
    }

    #[test]
    fn what_is_no_request_is_refused() {
        let long = format!("GET /{} HTTP/1.1\r\n\r\n", "a".repeat(20_000));
        let many = format!("GET / HTTP/1.1\r\n{}\r\n", "a: b\r\n".repeat(101));
        let cases = [
            ("", 400),
            ("GET /\r\n\r\n", 400),
            ("GET / HTTP/1.1 more\r\n\r\n", 400),
            ("GET runs HTTP/1.1\r\n\r\n", 400),
            ("GET / HTTP/2\r\n\r\n", 505),
            ("GET /a%zz HTTP/1.1\r\n\r\n", 400),
            ("GET /a%00 HTTP/1.1\r\n\r\n", 400),
            ("GET /a%ff HTTP/1.1\r\n\r\n", 400),
            ("GET / HTTP/1.1\r\nno colon\r\n\r\n", 400),
            ("GET / HTTP/1.1\r\nHost: a", 400),
            ("POST / HTTP/1.1\r\nContent-Length: 17\r\n\r\n", 413),
            ("POST / HTTP/1.1\r\nContent-Length: 5\r\n\r\nabc", 400),
            ("POST / HTTP/1.1\r\nContent-Length: -1\r\n\r\n", 400),
            ("POST / HTTP/1.1\r\nTransfer-Encoding: chunked\r\n\r\n", 411),
            (long.as_str(), 431),
            (many.as_str(), 431),
        ];
        for (text, status) in cases {
            let short: String = text.chars().take(40).collect();
            assert_eq!(parse(text).expect_err(&short).status, status, "{short}");
        }
    }

    #[test]
    fn an_answer_states_its_length() {
        let mut out = Vec::new();
        answer(&mut out, 404, "application/json", b"{}").expect("written");
        let text = String::from_utf8(out).expect("text");
        assert!(text.starts_with(
            "HTTP/1.1 404 Not Found\r\nContent-Type: application/json\r\nContent-Length: 2\r\n"
        ));
        assert!(text.ends_with("\r\n\r\n{}"));
    }
}

// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! The service over HTTP, with the pages of the web front end.
//!
//! Who can use it can start programs on this machine, so every request needs the token that the
//! program prints at its start. A page of another site cannot send it, and a server that is
//! reached under a foreign name (DNS rebinding) refuses.

use crate::Service;
use axum::Router;
use axum::body::Bytes;
use axum::extract::{DefaultBodyLimit, State};
use axum::http::{HeaderMap, HeaderName, HeaderValue, StatusCode, Uri, header};
use axum::middleware::{self, Next};
use axum::response::{IntoResponse, Response};
use axum::routing::post;
use mrs_gui_core::field::Request;
use mrs_gui_core::protocol::Ask;
use serde::{Deserialize, Serialize};
use std::path::PathBuf;
use std::sync::Arc;

/// Header with the token.
pub const TOKEN: &str = "x-moose-rs-token";

#[derive(Clone)]
struct Site {
    service: Service,
    token: Arc<str>,
    /// Folder with the pages.
    pages: Arc<PathBuf>,
    /// Names under which the server may be reached, besides addresses of this machine.
    names: Arc<Vec<String>>,
}

/// Request for a scene.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct SceneOf {
    pub file: String,
    pub request: Request,
}

/// A token from the random numbers of the operating system.
pub fn new_token() -> std::io::Result<String> {
    let mut b = [0u8; 24];
    getrandom::fill(&mut b).map_err(std::io::Error::other)?;
    Ok(b.iter().map(|b| format!("{b:02x}")).collect())
}

/// Compares without telling by the time taken how much is right.
fn same(a: &str, b: &str) -> bool {
    a.len() == b.len() && a.bytes().zip(b.bytes()).fold(0, |d, (x, y)| d | (x ^ y)) == 0
}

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

pub fn router(service: Service, token: &str, pages: PathBuf, names: Vec<String>) -> Router {
    let site = Site {
        service,
        token: token.into(),
        pages: Arc::new(pages),
        names: Arc::new(names),
    };
    Router::new()
        .route("/api/ask", post(ask))
        .route("/api/scene", post(scene))
        .fallback(page)
        .layer(DefaultBodyLimit::max(64 << 20))
        .layer(middleware::from_fn_with_state(site.clone(), guard))
        .with_state(site)
}

/// Checks the name of the server and, for requests, the token.
async fn guard(
    State(site): State<Site>,
    headers: HeaderMap,
    uri: Uri,
    request: axum::extract::Request,
    next: Next,
) -> Response {
    let text = |h: &HeaderName| headers.get(h).and_then(|v| v.to_str().ok()).unwrap_or("");
    let host = text(&header::HOST);
    let bare = host.rsplit_once(':').map_or(host, |(n, _)| n);
    if !is_local(host) && !site.names.iter().any(|n| n == bare) {
        return (StatusCode::FORBIDDEN, "this server has another name").into_response();
    }
    if uri.path().starts_with("/api/") {
        let given = headers
            .get(TOKEN)
            .and_then(|v| v.to_str().ok())
            .unwrap_or("");
        if !same(given, &site.token) {
            return (StatusCode::UNAUTHORIZED, "the token is missing or wrong").into_response();
        }
    }
    let mut r = next.run(request).await;
    let set = [
        ("x-content-type-options", "nosniff"),
        ("x-frame-options", "DENY"),
        ("referrer-policy", "no-referrer"),
        (
            "content-security-policy",
            "default-src 'self'; script-src 'self' 'wasm-unsafe-eval'; \
             style-src 'self' 'unsafe-inline'; img-src 'self' blob: data:; font-src 'self' data:; \
             connect-src 'self'; frame-ancestors 'none'",
        ),
    ];
    for (k, v) in set {
        r.headers_mut()
            .insert(HeaderName::from_static(k), HeaderValue::from_static(v));
    }
    r
}

/// Runs something slow outside of the threads that answer.
async fn apart<T: Send + 'static>(
    f: impl FnOnce() -> Result<T, String> + Send + 'static,
) -> Result<T, Response> {
    let fail = |m: String| (StatusCode::UNPROCESSABLE_ENTITY, m).into_response();
    match tokio::task::spawn_blocking(f).await {
        Ok(r) => r.map_err(fail),
        Err(_) => Err(fail("the request failed inside of the server".into())),
    }
}

fn parse<T: serde::de::DeserializeOwned>(body: &Bytes) -> Result<T, String> {
    serde_json::from_slice(body).map_err(|e| format!("the request is not understood: {e}"))
}

async fn ask(State(site): State<Site>, body: Bytes) -> Response {
    let done = apart(move || {
        let answer = site.service.ask(parse::<Ask>(&body)?)?;
        serde_json::to_vec(&answer).map_err(|e| e.to_string())
    });
    match done.await {
        Ok(v) => ([(header::CONTENT_TYPE, "application/json")], v).into_response(),
        Err(r) => r,
    }
}

async fn scene(State(site): State<Site>, body: Bytes) -> Response {
    let done = apart(move || {
        let q: SceneOf = parse(&body)?;
        Ok(site.service.scene(&q.file, &q.request)?.to_bytes())
    });
    match done.await {
        Ok(v) => ([(header::CONTENT_TYPE, "application/octet-stream")], v).into_response(),
        Err(r) => r,
    }
}

/// Files of the web front end: a flat folder, known kinds only.
async fn page(State(site): State<Site>, uri: Uri) -> Response {
    let name = match uri.path().trim_start_matches('/') {
        "" => "index.html",
        n => n,
    };
    let kind = match name.rsplit('.').next() {
        Some("html") => "text/html; charset=utf-8",
        Some("js") => "text/javascript; charset=utf-8",
        Some("css") => "text/css; charset=utf-8",
        Some("wasm") => "application/wasm",
        Some("svg") => "image/svg+xml",
        _ => return StatusCode::NOT_FOUND.into_response(),
    };
    let fine = |c: char| c.is_ascii_alphanumeric() || "-_.".contains(c);
    if !name.chars().all(fine) || name.contains("..") {
        return StatusCode::NOT_FOUND.into_response();
    }
    let path = site.pages.join(name);
    let read = tokio::task::spawn_blocking(move || std::fs::read(path)).await;
    match read {
        Ok(Ok(v)) => {
            let head = [
                (header::CONTENT_TYPE, kind),
                (header::CACHE_CONTROL, "no-cache"),
            ];
            (head, v).into_response()
        }
        _ if name == "index.html" => (
            StatusCode::NOT_FOUND,
            "The pages are not built. Run gui/scripts/web.sh first.",
        )
            .into_response(),
        _ => StatusCode::NOT_FOUND.into_response(),
    }
}

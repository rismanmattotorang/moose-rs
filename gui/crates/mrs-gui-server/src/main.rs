// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! `moose-rs-web`: the web front end of moose-rs.
#![forbid(unsafe_code)]

use mrs_gui_server::{Service, find_solver, web};
use std::path::PathBuf;
use std::process::ExitCode;

const USAGE: &str = "\
moose-rs-web: the workbench of moose-rs in the browser

usage: moose-rs-web [FOLDER] [options]

  FOLDER            inputs and results are below this folder (default: the current one)
  --solver FILE     program that solves (default: moose-rs beside this program or in PATH)
  --address A:P     where to listen (default: 127.0.0.1:8017)
  --name HOST       a further name of this machine, for use from elsewhere
  --pages FOLDER    the built web pages (default: 'web' beside this program)

Who has the printed address with its token can start runs and change files below FOLDER. The
connection is not encrypted: from another machine, use an SSH tunnel or a proxy with TLS.";

struct Options {
    folder: PathBuf,
    solver: Option<PathBuf>,
    address: String,
    names: Vec<String>,
    pages: PathBuf,
}

fn options() -> Result<Option<Options>, String> {
    let beside = std::env::current_exe().ok();
    let beside = beside.and_then(|p| Some(p.parent()?.join("web")));
    let mut o = Options {
        folder: ".".into(),
        solver: None,
        address: "127.0.0.1:8017".into(),
        names: Vec::new(),
        pages: beside.unwrap_or_else(|| "web".into()),
    };
    let mut it = std::env::args().skip(1);
    while let Some(a) = it.next() {
        let mut value = || it.next().ok_or_else(|| format!("{a} needs a value"));
        match a.as_str() {
            "-h" | "--help" => return Ok(None),
            "--solver" => o.solver = Some(value()?.into()),
            "--address" => o.address = value()?,
            "--name" => o.names.push(value()?),
            "--pages" => o.pages = value()?.into(),
            _ if a.starts_with('-') => return Err(format!("unknown option {a}")),
            _ => o.folder = a.into(),
        }
    }
    Ok(Some(o))
}

async fn serve(o: Options) -> Result<(), String> {
    let service = Service::new(&o.folder, find_solver(o.solver))?;
    // a fixed token is for tests and for servers that a script starts
    let token = match std::env::var("MOOSE_RS_TOKEN") {
        Ok(t) if t.len() >= 16 => t,
        Ok(_) => return Err("MOOSE_RS_TOKEN needs at least 16 characters".into()),
        Err(_) => web::new_token().map_err(|e| e.to_string())?,
    };
    let app = web::router(service.clone(), &token, o.pages, o.names);
    let listener = tokio::net::TcpListener::bind(&o.address)
        .await
        .map_err(|e| format!("{}: {e}", o.address))?;
    let at = listener.local_addr().map_err(|e| e.to_string())?;
    // what follows '#' is never sent to a server or written to its log
    println!("moose-rs workbench for {}", service.root().display());
    println!("open http://{at}/#{token}");
    let end = async {
        let _ = tokio::signal::ctrl_c().await;
    };
    let done = axum::serve(listener, app).with_graceful_shutdown(end).await;
    service.stop_all();
    done.map_err(|e| e.to_string())
}

#[tokio::main]
async fn main() -> ExitCode {
    let done = match options() {
        Ok(None) => {
            println!("{USAGE}");
            Ok(())
        }
        Ok(Some(o)) => serve(o).await,
        Err(e) => Err(format!("{e}\n\n{USAGE}")),
    };
    match done {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("{e}");
            ExitCode::FAILURE
        }
    }
}

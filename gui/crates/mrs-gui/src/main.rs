// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! `moose-rs-gui [--solver FILE] [FOLDER or INPUT]`: the workbench as a desktop program.

#[cfg(not(target_family = "wasm"))]
fn main() -> std::process::ExitCode {
    use mrs_gui_server::{Service, find_solver};
    use std::path::PathBuf;
    use std::process::ExitCode;

    let mut solver = None;
    let mut place = None;
    let mut args = std::env::args_os().skip(1);
    while let Some(a) = args.next() {
        match a.to_str() {
            Some("--help" | "-h") => {
                println!(
                    "moose-rs-gui [--solver FILE] [FOLDER or INPUT]\n\n\
                     The workbench of moose-rs. Without a place it opens the present folder.\n\
                     The solver is found beside this program, on the PATH, or named here."
                );
                return ExitCode::SUCCESS;
            }
            Some("--solver") => solver = args.next().map(PathBuf::from),
            Some(o) if o.starts_with("--") => {
                eprintln!("unknown option {o}; see --help");
                return ExitCode::from(2);
            }
            _ => place = Some(PathBuf::from(a)),
        }
    }
    let place = place.unwrap_or_else(|| PathBuf::from("."));
    let place = match place.canonicalize() {
        Ok(p) => p,
        Err(e) => {
            eprintln!("{}: {e}", place.display());
            return ExitCode::from(2);
        }
    };
    let file =
        (place.file_name().filter(|_| place.is_file())).map(|n| n.to_string_lossy().into_owned());
    let folder = match (&file, place.parent()) {
        (Some(_), Some(p)) => p.to_path_buf(),
        _ => place,
    };
    let solver = find_solver(solver);
    let service = match Service::new(&folder, solver.clone()) {
        Ok(s) => s,
        Err(e) => {
            eprintln!("{e}");
            return ExitCode::FAILURE;
        }
    };
    let end = service.clone();
    gpui_kit::application()
        .with_assets(mrs_gui::icons::Icons)
        .run(move |cx| {
            gpui_kit::init(cx);
            cx.on_window_closed(|cx, _| {
                if cx.windows().is_empty() {
                    cx.quit();
                }
            })
            .detach();
            let backend = mrs_gui::backend::Local::new(service, solver, cx);
            mrs_gui::open(std::rc::Rc::new(backend), file, cx);
        });
    end.stop_all();
    ExitCode::SUCCESS
}

#[cfg(target_family = "wasm")]
fn main() {}

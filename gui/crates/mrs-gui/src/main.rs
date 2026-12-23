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
    let place = match place.map_or_else(start_folder, Ok) {
        Ok(p) => p,
        Err(e) => {
            eprintln!("{e}");
            return ExitCode::FAILURE;
        }
    };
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

/// The folder to open when none is named: the present one. The Dock and the Finder start programs
/// in the root of the disk; then it is `MOOSE-RS` in the home folder, made with the examples of the
/// app at the first start.
#[cfg(not(target_family = "wasm"))]
fn start_folder() -> Result<std::path::PathBuf, String> {
    use std::path::{Path, PathBuf};
    let here = std::env::current_dir().map_err(|e| e.to_string())?;
    let home = std::env::var_os("HOME").map(PathBuf::from);
    let (true, Some(home)) = (here == Path::new("/"), home) else {
        return Ok(here);
    };
    let folder = home.join("MOOSE-RS");
    if folder.is_dir() {
        return Ok(folder);
    }
    let failed = |e: std::io::Error| format!("{}: {e}", folder.display());
    std::fs::create_dir(&folder).map_err(failed)?;
    // Contents/MacOS/moose-rs-gui and Contents/Resources/examples
    let program = std::env::current_exe().ok();
    let examples = program.and_then(|p| Some(p.parent()?.parent()?.join("Resources/examples")));
    for f in (examples.and_then(|e| std::fs::read_dir(e).ok()))
        .into_iter()
        .flatten()
    {
        let f = f.map_err(failed)?;
        std::fs::copy(f.path(), folder.join(f.file_name())).map_err(failed)?;
    }
    Ok(folder)
}

#[cfg(target_family = "wasm")]
fn main() {}

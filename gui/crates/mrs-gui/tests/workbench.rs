// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! The workbench in a window without a screen, used with keys and clicks. The test that solves
//! needs `MOOSE_RS_SOLVER`.
#![cfg(not(target_family = "wasm"))]

extern crate gpui_kit as gpui;

use gpui_kit::base::Root;
use gpui_kit::test::TestWindowExt;
use gpui_kit::{
    AnyWindowHandle, App, AppContext as _, Context, Entity, TestAppContext, Window, component,
    point, px, size,
};
use mrs_gui::backend::Local;
use mrs_gui::work::{self, Bottom, Main, Middle, Purpose, Workbench};
use mrs_gui_core::protocol::State;
use mrs_gui_server::Service;
use std::path::PathBuf;
use std::rc::Rc;
use std::time::{Duration, Instant};

const BLOCK: &str = include_str!("../../../../examples/heat_block.i");

struct Folder(PathBuf);
impl Drop for Folder {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

struct Bench<'a> {
    folder: Folder,
    window: AnyWindowHandle,
    view: Entity<Workbench>,
    cx: &'a mut TestAppContext,
}

fn bench<'a>(name: &str, solver: PathBuf, cx: &'a mut TestAppContext) -> Bench<'a> {
    // the solver runs in threads of the system
    cx.executor().allow_parking();
    let p = std::env::temp_dir().join(format!("mrs-gui-ui-{name}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&p);
    std::fs::create_dir_all(&p).unwrap();
    std::fs::write(p.join("block.i"), BLOCK).unwrap();
    let service = Service::new(&p, solver.clone()).unwrap();
    cx.update(|cx| {
        gpui_kit::init(cx);
        work::bind_keys(cx);
    });
    let backend = Rc::new(cx.update(|cx| Local::new(service, solver, cx)));
    let mut view = None;
    let window = cx.open_window(size(px(1440.), px(900.)), |window, cx| {
        let v = cx.new(|cx| Workbench::new(backend, Some("block.i".into()), window, cx));
        view = Some(v.clone());
        Root::new(v, window, cx)
    });
    cx.run_until_parked();
    Bench {
        folder: Folder(p),
        window: window.into(),
        view: view.unwrap(),
        cx,
    }
}

impl Bench<'_> {
    fn window<R>(&mut self, f: impl FnOnce(&mut Window, &mut App) -> R) -> R {
        let r = self
            .cx
            .update_window(self.window, |_, w, cx| f(w, cx))
            .unwrap();
        self.cx.run_until_parked();
        r
    }
    fn act<R>(
        &mut self,
        f: impl FnOnce(&mut Workbench, &mut Window, &mut Context<Workbench>) -> R,
    ) -> R {
        let v = self.view.clone();
        self.window(|w, cx| v.update(cx, |b, cx| f(b, w, cx)))
    }
    fn see<R>(&mut self, f: impl FnOnce(&Workbench, &App) -> R) -> R {
        let v = self.view.clone();
        self.cx.update(|cx| f(v.read(cx), cx))
    }
    fn press(&mut self, key: &str) {
        // a frame of its own, as on a screen, so that a lost focus is noticed before the key
        self.window(|w, cx| w.render_frame(cx));
        self.window(|w, cx| w.press(key, cx));
    }
    fn write(&mut self, text: &str) {
        self.window(|w, cx| {
            w.render_frame(cx);
            w.input(text, cx);
        });
    }
    fn click(&mut self, id: &'static str) {
        self.window(|w, cx| {
            w.render_frame(cx);
            w.click(id, cx);
        });
    }
    fn text(&mut self) -> String {
        self.see(|b, _| b.doc.text().to_string())
    }
    /// Lets time pass until something is true.
    fn wait(&mut self, what: &str, done: impl Fn(&Workbench, &App) -> bool) {
        let start = Instant::now();
        while !self.see(&done) {
            assert!(start.elapsed() < Duration::from_secs(200), "{what}");
            std::thread::sleep(Duration::from_millis(20));
            self.cx.executor().advance_clock(Duration::from_millis(500));
            self.cx.run_until_parked();
        }
    }
}

/// The main key of the system, as GPUI names it.
const MAIN: &str = "secondary";

fn key(k: &str) -> String {
    format!("{MAIN}-{k}")
}

fn no_solver() -> PathBuf {
    "no-such-solver".into()
}

#[gpui_kit::test]
fn editing_settings_changes_the_text(cx: &mut TestAppContext) {
    let mut b = bench("edit", no_solver(), cx);
    assert_eq!(b.see(|b, _| b.file.clone()), Some("block.i".into()));
    assert_eq!(b.text(), BLOCK);
    assert!(b.see(|b, _| b.findings.is_empty()));

    b.act(|b, w, cx| b.select("Mesh".into(), w, cx));
    assert!(b.see(|b, _| b.rows.iter().any(|r| r.path == "Mesh/nx")));
    let field = b.see(|b, _| {
        b.rows
            .iter()
            .find(|r| r.path == "Mesh/nx")
            .unwrap()
            .input
            .clone()
    });
    b.window(|w, cx| {
        field.update(cx, |f, cx| {
            f.focus(w, cx);
            f.select_all(w, cx);
        })
    });
    b.write("12");
    b.press("enter");
    assert_eq!(b.text(), BLOCK.replace("nx = 40", "nx = 12"));
    // the text page shows the same
    assert_eq!(
        b.see(|b, cx| b.editor.read(cx).value().to_string()),
        b.text()
    );

    b.act(|b, w, cx| b.undo(true, w, cx));
    assert_eq!(b.text(), BLOCK);
    b.act(|b, w, cx| b.undo(false, w, cx));
    assert!(b.text().contains("nx = 12"));
    b.press(&key("s"));
    let saved = std::fs::read_to_string(b.folder.0.join("block.i")).unwrap();
    assert_eq!(saved, BLOCK.replace("nx = 40", "nx = 12"));
}

#[gpui_kit::test]
fn mistakes_show_while_typing(cx: &mut TestAppContext) {
    let mut b = bench("mistakes", no_solver(), cx);
    b.press(&key("2"));
    assert_eq!(b.see(|b, _| b.middle), Middle::Text);
    let wrong = BLOCK.replace("type = MatDiffusion", "type = MatDifusion");
    b.act(|b, w, cx| b.editor.update(cx, |e, cx| e.set_value(wrong, w, cx)));
    b.act(|b, w, cx| {
        let t = b.editor.read(cx).value().to_string();
        b.doc.set_text(t);
        b.changed(false, w, cx);
    });
    let (message, proposal) = b.see(|b, _| {
        let f = &b.findings[0];
        (f.message.clone(), f.proposal.clone())
    });
    assert!(message.contains("MatDifusion"), "{message}");
    assert_eq!(proposal.as_deref(), Some("MatDiffusion"));
    b.act(|b, w, cx| b.repair(0, w, cx));
    assert_eq!(b.text(), BLOCK);
}

#[gpui_kit::test]
fn blocks_are_added_renamed_and_switched(cx: &mut TestAppContext) {
    let mut b = bench("blocks", no_solver(), cx);
    b.act(|b, w, cx| b.select("Kernels".into(), w, cx));
    b.press(&format!("{MAIN}-shift-a"));
    assert!(
        b.see(|b, _| matches!(&b.overlay, Some(o) if o.purpose == Purpose::Add("Kernels".into())))
    );
    b.write("reaction");
    b.press("enter");
    assert!(b.see(|b, _| b.overlay.is_none()));
    let new = b.see(|b, _| b.selected.clone());
    assert!(new.starts_with("Kernels/"), "{new}");
    assert_eq!(
        b.see(|b, _| b.doc.class(&b.selected)),
        Some("Reaction".into())
    );
    // the new block says what it needs
    assert!(b.see(|b, _| b.findings.iter().any(|f| f.path.ends_with("/variable"))));
    b.press(&key("backspace"));
    assert_eq!(b.text(), BLOCK);

    b.act(|b, w, cx| b.select("Variables/T".into(), w, cx));
    b.press("f2");
    b.press(&key("a"));
    b.write("temp");
    b.press("enter");
    let t = b.text();
    assert!(t.contains("[temp]") && !t.contains("variable = T\n"), "{t}");
    assert!(b.see(|b, _| b.findings.is_empty()));

    b.act(|b, w, cx| b.select("Kernels/source".into(), w, cx));
    b.press(&key("/"));
    assert!(!b.see(|b, _| b.doc.is_active("Kernels/source")));
    b.press(&key("/"));
    assert!(b.see(|b, _| b.doc.is_active("Kernels/source")));
}

#[gpui_kit::test]
fn the_palette_finds_commands(cx: &mut TestAppContext) {
    let mut b = bench("palette", no_solver(), cx);
    b.click("palette");
    assert!(b.see(|b, _| b.overlay.is_some()));
    b.write("light or dark");
    let dark = b.window(|_, cx| component::Theme::global(cx).is_dark());
    b.press("enter");
    assert_ne!(
        b.window(|_, cx| component::Theme::global(cx).is_dark()),
        dark
    );
    b.press(&key("k"));
    assert!(b.see(|b, _| b.overlay.is_some()));
    b.press("escape");
    assert!(b.see(|b, _| b.overlay.is_none()));
    // without a solver a run says what is missing, and the window goes on
    b.press(&key("enter"));
    assert!(b.see(|b, _| b.running().is_none()));
    assert!(b.see(|b, _| b.hello.problem.is_some()));
}

#[gpui_kit::test]
fn every_page_is_drawn(cx: &mut TestAppContext) {
    let mut b = bench("pages", no_solver(), cx);
    for main in [Main::Graphics, Main::Curves, Main::Study, Main::Versions] {
        for middle in [Middle::Settings, Middle::Text, Middle::Form] {
            for bottom in [Bottom::Messages, Bottom::Log, Bottom::Convergence] {
                b.act(|b, _, cx| {
                    (b.main, b.middle, b.bottom) = (main, middle, bottom);
                    cx.notify();
                });
                b.window(|w, cx| w.render_frame(cx));
            }
        }
    }
    b.act(|b, _, cx| b.toggle_app(cx));
    b.window(|w, cx| w.render_frame(cx));
}

#[gpui_kit::test]
fn a_model_is_solved_and_shown(cx: &mut TestAppContext) {
    let Some(solver) = std::env::var_os("MOOSE_RS_SOLVER") else {
        eprintln!("skipped: MOOSE_RS_SOLVER is not set");
        return;
    };
    let mut b = bench("solve", solver.into(), cx);
    b.act(|b, w, cx| b.set("Mesh/nx", "10", w, cx));
    b.press(&key("enter"));
    b.wait("the end of the run", |b, _| {
        b.runs.first().is_some_and(|r| r.state.is_over()) && !b.tables.is_empty()
    });
    assert_eq!(b.see(|b, _| b.runs[0].state), State::Finished);
    assert!(b.see(|b, _| b.log.iter().any(|l| l.contains("Time Step 30"))));
    b.wait("the picture", |b, cx| {
        !b.stage.read(cx).scene.triangles.is_empty()
    });
    let triangles = b.see(|b, cx| b.stage.read(cx).scene.triangles.len());
    assert_eq!(triangles, 4 * 10 * 20);
    // a line across the picture gives the temperature along it
    b.window(|w, cx| w.render_frame(cx));
    b.click("stage-line");
    let area = b.window(|w, cx| {
        w.render_frame(cx);
        w.find("stage").bounds()
    });
    assert!(b.see(|b, cx| b.stage.read(cx).ruler));
    let y = area.center().y;
    b.window(|w, cx| {
        w.drag(
            point(area.left() + px(20.), y),
            point(area.right() - px(20.), y),
            cx,
        )
    });
    let line = b.see(|b, _| b.line.clone()).unwrap_or_else(|| {
        let what = b.see(|b, cx| {
            let s = b.stage.read(cx);
            (s.ruler, s.request.clone(), s.contents.variables.clone())
        });
        panic!("no line plot in {area:?}: {what:?}")
    });
    assert!(line.name.starts_with("T at time"), "{}", line.name);
    let first = line.points.iter().find(|p| p[1].is_finite()).unwrap();
    assert!(
        (first[1] - 300.).abs() < 1.,
        "the left side is held at 300 K: {first:?}"
    );
    b.act(|b, _, cx| {
        b.line = None;
        b.plot(cx);
    });
    let t = b.see(|b, _| b.tables.values().next().unwrap().clone());
    assert_eq!(t.rows(), 31);
    assert!(b.see(|b, _| !b.curve_chart().series.is_empty()));
    for main in [Main::Graphics, Main::Curves] {
        b.act(|b, _, cx| {
            b.main = main;
            cx.notify();
        });
        b.window(|w, cx| w.render_frame(cx));
    }
}

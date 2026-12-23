// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! The workbench of moose-rs: models, runs and results in one window. The same code makes the
//! desktop program and the page in the browser; only [`backend`] differs.

// the macros of GPUI name the crate `gpui`
extern crate gpui_kit as gpui;

pub mod backend;
pub mod icons;
mod panels;
pub mod plot;
pub mod stage;
#[cfg(target_family = "wasm")]
mod web;
pub mod work;

use backend::Backend;
use gpui_kit::component::{ActiveTheme as _, Theme};
use gpui_kit::*;
use std::rc::Rc;
use work::Workbench;

/// In the browser the page brings its own fonts; the theme must name them.
pub fn own_fonts(cx: &mut App) {
    if cfg!(target_family = "wasm") {
        Theme::update(cx, |t| {
            t.font_family = "Inter Variable".into();
            t.mono_font_family = "JetBrains Mono".into();
        });
    }
}

/// Opens the window with the workbench.
pub fn open(backend: Rc<dyn Backend>, file: Option<String>, cx: &mut App) {
    work::bind_keys(cx);
    let options = WindowOptions {
        titlebar: Some(TitlebarOptions {
            title: Some("MOOSE-RS".into()),
            ..TitlebarOptions::default()
        }),
        window_bounds: Some(WindowBounds::Windowed(Bounds::centered(
            None,
            size(px(1440.), px(900.)),
            cx,
        ))),
        window_min_size: Some(size(px(900.), px(600.))),
        // desktops of Linux find name and icon by this, see assets/moose-rs.desktop
        app_id: Some("moose-rs".into()),
        ..WindowOptions::default()
    };
    open_window(options, cx, move |window, cx| {
        let dark = cx.theme().is_dark();
        let view = cx.new(|cx| Workbench::new(backend, file, window, cx));
        view.update(cx, |w, cx| {
            w.stage.update(cx, |s, cx| s.set_dark(dark, cx));
        });
        let asked = view.clone();
        window.on_window_should_close(cx, move |window, cx| {
            asked.update(cx, |w, cx| w.may_close(window, cx))
        });
        let asked = view.clone();
        cx.on_action(move |_: &work::Quit, cx| {
            let Some(window) = cx.windows().first().copied() else {
                cx.quit();
                return;
            };
            let asked = asked.clone();
            let free = window.update(cx, |_, window, cx| {
                asked.update(cx, |w, cx| w.may_close(window, cx))
            });
            if free.unwrap_or(true) {
                cx.quit();
            }
        });
        view
    })
    .detach_and_log_err(cx);
    cx.activate(true);
}

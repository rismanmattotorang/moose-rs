// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Start in the browser.

use crate::backend::Remote;
use gpui_kit::web::{CanvasFontFallback, WebBackendPreference, WebPlatform};
use gpui_kit::*;
use std::borrow::Cow;
use std::cell::RefCell;
use std::rc::Rc;
use std::sync::Arc;
use wasm_bindgen::prelude::*;

thread_local! {
    /// The program lives as long as this handle.
    static RUNNING: RefCell<Option<ApplicationHandle>> = const { RefCell::new(None) };
}

/// Runs the workbench. The token is the one that the server printed; `file` is opened first.
#[wasm_bindgen]
pub fn run(token: String, file: Option<String>) {
    console_error_panic_hook::set_once();
    gpui_kit::platform::web_init();
    let platform = Rc::new(WebPlatform::new_with_backend_and_font_fallback(
        false,
        WebBackendPreference::Auto,
        CanvasFontFallback::EmojiAndCjk,
    ));
    let app = Application::with_platform(platform).with_assets(crate::icons::Icons);
    let handle = app.run_embedded(move |cx: &mut App| {
        gpui_kit::init(cx);
        // the browser gives no access to the fonts of the system; IBM Plex Sans is what
        // `.SystemUIFont` stands for there
        let fonts: [&'static [u8]; 3] = [
            include_bytes!("../../../web/fonts/Inter-Regular.ttf"),
            include_bytes!("../../../web/fonts/JetBrainsMono-Regular.ttf"),
            include_bytes!("../../../web/fonts/IBMPlexSans-Regular.ttf"),
        ];
        if let Err(e) = cx
            .text_system()
            .add_fonts(fonts.map(Cow::Borrowed).to_vec())
        {
            web_sys::console::error_1(&format!("fonts: {e}").into());
        }
        crate::own_fonts(cx);
        crate::open(Rc::new(Remote { token }), file, cx);
    });
    RUNNING.with(|r| *r.borrow_mut() = Some(handle));
}

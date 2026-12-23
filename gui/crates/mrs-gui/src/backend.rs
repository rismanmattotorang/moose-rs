// This file is part of moose-rs. Copyright (C) 2026 Gaussian R&D Team.
// Licensed under LGPL 2.1, see LICENSE.

//! Where the workbench sends its requests: to the service inside of the desktop program, or
//! over HTTP to the server that the page came from.

use gpui_kit::App;
use mrs_gui_core::field::{Request, Scene};
use mrs_gui_core::protocol::{Answer, Ask};
use std::future::Future;
use std::pin::Pin;
use std::rc::Rc;

pub type Reply<T> = Result<T, String>;
pub type Later<T> = Pin<Box<dyn Future<Output = Reply<T>>>>;

pub trait Backend {
    fn ask(&self, ask: Ask) -> Later<Answer>;
    fn scene(&self, file: String, request: Request) -> Later<Scene>;
    /// Hands a file to the user: a save dialog on the desktop, a download in the browser.
    fn export(&self, name: &str, bytes: Vec<u8>, cx: &mut App);
    /// Lets the user choose another folder. Not in the browser, where the server decides.
    fn other_folder(&self, _cx: &mut App) -> Option<Later<Rc<dyn Backend>>> {
        None
    }
}

#[cfg(not(target_family = "wasm"))]
pub use local::Local;
#[cfg(not(target_family = "wasm"))]
mod local {
    use super::*;
    use gpui_kit::{BackgroundExecutor, PathPromptOptions};
    use mrs_gui_server::Service;
    use std::path::PathBuf;

    /// The service in the same program. Requests run outside of the thread that draws.
    #[derive(Clone)]
    pub struct Local {
        service: Service,
        solver: PathBuf,
        threads: BackgroundExecutor,
    }
    impl Local {
        pub fn new(service: Service, solver: PathBuf, cx: &App) -> Self {
            Self {
                service,
                solver,
                threads: cx.background_executor().clone(),
            }
        }
    }
    impl Backend for Local {
        fn ask(&self, ask: Ask) -> Later<Answer> {
            let s = self.service.clone();
            Box::pin(self.threads.spawn(async move { s.ask(ask) }))
        }

        fn scene(&self, file: String, request: Request) -> Later<Scene> {
            let s = self.service.clone();
            Box::pin((self.threads).spawn(async move { s.scene(&file, &request) }))
        }

        fn export(&self, name: &str, bytes: Vec<u8>, cx: &mut App) {
            let path = cx.prompt_for_new_path(self.service.root(), Some(name));
            let threads = self.threads.clone();
            cx.spawn(async move |_| {
                if let Ok(Ok(Some(path))) = path.await {
                    let write = threads.spawn(async move { std::fs::write(&path, bytes) });
                    if let Err(e) = write.await {
                        eprintln!("the file was not written: {e}");
                    }
                }
            })
            .detach();
        }

        fn other_folder(&self, cx: &mut App) -> Option<Later<Rc<dyn Backend>>> {
            let paths = cx.prompt_for_paths(PathPromptOptions {
                files: false,
                directories: true,
                multiple: false,
                prompt: Some("Open".into()),
            });
            let this = self.clone();
            Some(Box::pin(async move {
                let Ok(Ok(Some(paths))) = paths.await else {
                    return Err(String::new());
                };
                let folder = paths.into_iter().next().ok_or_else(String::new)?;
                let service = Service::new(&folder, this.solver.clone())?;
                Ok(Rc::new(Self { service, ..this }) as Rc<dyn Backend>)
            }))
        }
    }
}

#[cfg(target_family = "wasm")]
pub use remote::Remote;
#[cfg(target_family = "wasm")]
mod remote {
    use super::*;
    use js_sys::{Array, Uint8Array};
    use wasm_bindgen::{JsCast, JsValue};
    use wasm_bindgen_futures::JsFuture;
    use web_sys::{Blob, HtmlAnchorElement, RequestInit, Response, Url};

    /// The server that the page came from.
    pub struct Remote {
        pub token: String,
    }

    fn text(e: JsValue) -> String {
        (e.dyn_ref::<js_sys::Error>())
            .map_or_else(|| format!("{e:?}"), |e| String::from(e.message()))
    }

    async fn post(token: String, path: &'static str, body: String) -> Reply<Vec<u8>> {
        let window = web_sys::window().ok_or("no browser window")?;
        let headers = web_sys::Headers::new().map_err(text)?;
        headers.set("x-moose-rs-token", &token).map_err(text)?;
        let init = RequestInit::new();
        init.set_method("POST");
        init.set_headers(&headers);
        init.set_body(&JsValue::from_str(&body));
        let answer = JsFuture::from(window.fetch_with_str_and_init(path, &init))
            .await
            .map_err(|_| "the server does not answer".to_string())?;
        let answer: Response = answer.dyn_into().map_err(text)?;
        let bytes = JsFuture::from(answer.array_buffer().map_err(text)?)
            .await
            .map_err(text)?;
        let bytes = Uint8Array::new(&bytes).to_vec();
        if answer.ok() {
            Ok(bytes)
        } else {
            Err(String::from_utf8_lossy(&bytes).into_owned())
        }
    }

    fn download(name: &str, bytes: &[u8]) -> Result<(), JsValue> {
        let parts = Array::of1(&Uint8Array::from(bytes));
        let url = Url::create_object_url_with_blob(&Blob::new_with_u8_array_sequence(&parts)?)?;
        let page = web_sys::window().and_then(|w| w.document());
        let page = page.ok_or("no page")?;
        let a: HtmlAnchorElement = page.create_element("a")?.dyn_into()?;
        a.set_href(&url);
        a.set_download(name);
        a.click();
        Url::revoke_object_url(&url)
    }

    impl Backend for Remote {
        fn ask(&self, ask: Ask) -> Later<Answer> {
            let token = self.token.clone();
            Box::pin(async move {
                let body = serde_json::to_string(&ask).map_err(|e| e.to_string())?;
                let bytes = post(token, "/api/ask", body).await?;
                serde_json::from_slice(&bytes).map_err(|e| e.to_string())
            })
        }

        fn scene(&self, file: String, request: Request) -> Later<Scene> {
            let token = self.token.clone();
            Box::pin(async move {
                let body = serde_json::json!({ "file": file, "request": request }).to_string();
                let bytes = post(token, "/api/scene", body).await?;
                Scene::from_bytes(&bytes).ok_or_else(|| "the scene is damaged".into())
            })
        }

        fn export(&self, name: &str, bytes: Vec<u8>, _: &mut App) {
            if let Err(e) = download(name, &bytes) {
                web_sys::console::error_1(&e);
            }
        }
    }
}

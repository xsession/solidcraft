//! A page that hosts the whole app and keeps the designs (`?host=/api/designs`): embeddyn's Lab
//! shows SolidCraft this way. Unlike `?embed=editor`, nothing of the app is left out.
//!
//! `host` is an address of the page's own origin. `GET <host>?name=<file>` gives a design's file,
//! `POST <host>?name=<file>` keeps one; both answer with the file's version in `ETag`, and a save
//! names the version it was made from in `If-Match`, so the host can refuse one that would
//! overwrite somebody else's change. To the engine such a design is the file `/host/<file>`.
//!
//! The host may set `window.solidcraftHost = {pickOpen(), pickSave(name), saved(name)}`: Open and
//! Save As then ask it for a file name (a string, or null to cancel; promises are fine).
#![cfg_attr(not(target_arch = "wasm32"), allow(dead_code))]

/// Where the host's designs appear to the engine.
pub const PREFIX: &str = "/host/";

/// A host is a path of the page's own origin, nothing else.
pub fn valid(base: &str) -> bool {
    base.starts_with('/') && !base.starts_with("//") && !base.contains(['\\', '?', '#']) && !base.chars().any(char::is_control)
}

/// The file name of an engine path under [`PREFIX`].
pub fn name(path: &str) -> Option<&str> {
    path.strip_prefix(PREFIX).filter(|n| !n.is_empty() && !n.contains(['/', '\\']))
}

/// The address of a file at the host.
pub fn address(base: &str, name: &str) -> String {
    let query: String = url::form_urlencoded::byte_serialize(name.as_bytes()).collect();
    format!("{base}?name={query}")
}

#[cfg(target_arch = "wasm32")]
pub use browser::*;

#[cfg(target_arch = "wasm32")]
mod browser {
    use std::cell::RefCell;
    use std::collections::HashMap;

    use js_sys::{Function, Promise, Reflect, Uint8Array};
    use solidcraft_engine::io::vfs;
    use wasm_bindgen::{JsCast as _, JsValue};
    use wasm_bindgen_futures::JsFuture;

    use super::{PREFIX, address, name};
    use crate::files::err;

    /// A design the host's page asked to show, as it is kept now.
    pub struct Arrived {
        pub path: String,
        bytes: Vec<u8>,
        version: Option<String>,
        /// This page read or wrote another version of it before.
        pub changed: bool,
    }

    #[derive(Default)]
    struct Host {
        base: Option<String>,
        /// The version of each file as it was read or written last.
        versions: HashMap<String, String>,
        /// Designs that arrived, to open.
        arrived: Vec<Arrived>,
        /// The design shown and whether it, or any other open one, is unsaved.
        shown: (String, bool, bool),
        ctx: Option<egui::Context>,
    }

    thread_local! {
        static HOST: RefCell<Host> = RefCell::default();
    }

    pub fn install(base: &str, ctx: &egui::Context) {
        HOST.with(|h| {
            let mut h = h.borrow_mut();
            h.base = Some(base.to_owned());
            h.ctx = Some(ctx.clone());
        });
    }

    pub fn active() -> bool {
        HOST.with(|h| h.borrow().base.is_some())
    }

    fn base() -> Result<String, String> {
        HOST.with(|h| h.borrow().base.clone()).ok_or_else(|| "no page hosts this app".to_string())
    }

    async fn request(file: &str, body: Option<&[u8]>) -> Result<web_sys::Response, String> {
        let window = web_sys::window().ok_or("no window")?;
        let init = web_sys::RequestInit::new();
        if let Some(bytes) = body {
            let headers = web_sys::Headers::new().map_err(err)?;
            headers.set("Content-Type", "application/octet-stream").map_err(err)?;
            // No version: this page has not seen the file, so there must be none.
            let known = HOST.with(|h| h.borrow().versions.get(file).cloned()).unwrap_or_default();
            headers.set("If-Match", &known).map_err(err)?;
            init.set_method("POST");
            init.set_headers(&headers);
            init.set_body(&Uint8Array::from(bytes));
        }
        let answer = JsFuture::from(window.fetch_with_str_and_init(&address(&base()?, file), &init)).await;
        let answer: web_sys::Response =
            answer.map_err(|_| "the page that keeps the designs does not answer")?.dyn_into().map_err(|_| "no response")?;
        if !answer.ok() {
            let text = JsFuture::from(answer.text().map_err(err)?).await.ok().and_then(|t| t.as_string()).unwrap_or_default();
            let said =
                serde_json::from_str::<serde_json::Value>(&text).ok().and_then(|v| v["detail"].as_str().or(v["error"].as_str()).map(str::to_owned));
            return Err(said.unwrap_or_else(|| format!("HTTP {}", answer.status())));
        }
        Ok(answer)
    }

    fn version(answer: &web_sys::Response) -> Option<String> {
        answer.headers().get("ETag").ok().flatten()
    }

    async fn fetch(file: &str) -> Result<Arrived, String> {
        let path = format!("{PREFIX}{file}");
        name(&path).ok_or("not a file name")?;
        let answer = request(file, None).await?;
        let version = version(&answer);
        let buffer = JsFuture::from(answer.array_buffer().map_err(err)?).await.map_err(err)?;
        let changed = HOST.with(|h| h.borrow().versions.get(file).is_some_and(|known| Some(known) != version.as_ref()));
        Ok(Arrived { path, bytes: Uint8Array::new(&buffer).to_vec(), version, changed })
    }

    /// Take what arrived as the design's file from now on.
    pub fn accept(design: Arrived) -> String {
        vfs::insert(&design.path, design.bytes);
        if let (Some(file), Some(version)) = (name(&design.path), design.version) {
            HOST.with(|h| h.borrow_mut().versions.insert(file.to_owned(), version));
        }
        design.path
    }

    /// Read a file of the host into the engine's files; its path there.
    pub async fn read(file: &str) -> Result<String, String> {
        Ok(accept(fetch(file).await?))
    }

    /// Keep a design at the host.
    pub async fn write(path: &str, bytes: &[u8]) -> Result<(), String> {
        let file = name(path).ok_or("not a file name")?;
        let answer = request(file, Some(bytes)).await?;
        if let Some(version) = version(&answer) {
            HOST.with(|h| h.borrow_mut().versions.insert(file.to_owned(), version));
        }
        let _ = ask("saved", file).await;
        Ok(())
    }

    /// Fetch a design and open it in a tab.
    pub async fn open(file: String) -> Result<JsValue, JsValue> {
        let design = fetch(&file).await.map_err(|e| JsValue::from(js_sys::Error::new(&e)))?;
        HOST.with(|h| {
            let mut h = h.borrow_mut();
            h.arrived.push(design);
            if let Some(ctx) = &h.ctx {
                ctx.request_repaint();
            }
        });
        Ok(JsValue::from_str(&file))
    }

    pub fn arrived() -> Vec<Arrived> {
        HOST.with(|h| std::mem::take(&mut h.borrow_mut().arrived))
    }

    pub fn show(path: Option<&str>, unsaved: bool, any_unsaved: bool) {
        HOST.with(|h| h.borrow_mut().shown = (path.and_then(name).unwrap_or_default().to_owned(), unsaved, any_unsaved));
    }

    /// `{name, unsaved, anyUnsaved}` of the design shown; `name` is empty for one not kept yet.
    pub fn shown() -> JsValue {
        let (name, unsaved, any) = HOST.with(|h| h.borrow().shown.clone());
        let out = js_sys::Object::new();
        for (key, value) in [("name", JsValue::from(name)), ("unsaved", unsaved.into()), ("anyUnsaved", any.into())] {
            let _ = Reflect::set(&out, &key.into(), &value);
        }
        out.into()
    }

    /// Does the host answer `what`?
    pub fn answers(what: &str) -> bool {
        function(what).is_some()
    }

    fn function(what: &str) -> Option<(JsValue, Function)> {
        let object = Reflect::get(&web_sys::window()?.into(), &"solidcraftHost".into()).ok().filter(JsValue::is_object)?;
        let f = Reflect::get(&object, &what.into()).ok()?.dyn_into().ok()?;
        Some((object, f))
    }

    /// Ask the host's page; `None` when it gives no name.
    pub async fn ask(what: &str, name: &str) -> Option<String> {
        let (object, f) = function(what)?;
        let answer = f.call1(&object, &name.into()).ok()?;
        JsFuture::from(Promise::resolve(&answer)).await.ok()?.as_string().filter(|n| !n.is_empty())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_host_is_a_path_of_the_pages_own_origin() {
        assert!(valid("/api/mechanical/file"));
        for not in ["", "api", "//evil.example/x", "https://evil.example/x", "/a?x=1", "/a#b", "/\\evil.example"] {
            assert!(!valid(not), "{not}");
        }
    }

    #[test]
    fn a_hosted_file_is_one_name_and_travels_encoded() {
        assert_eq!(name("/host/Bracket v2.sc"), Some("Bracket v2.sc"));
        for not in ["/host/", "/host/a/b.sc", "/opfs/a.sc", "a.sc"] {
            assert_eq!(name(not), None, "{not}");
        }
        assert_eq!(address("/api/f", "a b&c.sc"), "/api/f?name=a+b%26c.sc");
    }
}

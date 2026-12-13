//! The server: runs cases one per slot, each in a process and a folder of its own.
use crate::proto::grid_server::{Grid, GridServer};
use crate::proto::{run_event::Event, Done, FilePart, RunEvent, RunRequest, Slot, Started, StatusReply, StatusRequest};
use crate::{needs, plain_name, suits, Needs, Result, MAX_CASE_BYTES, MAX_MESSAGE_BYTES, PART_BYTES};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::process::Stdio;
use std::sync::{Arc, Mutex};
use std::time::Duration;
use tokio::io::AsyncReadExt as _;
use tokio::sync::mpsc;
use tokio_stream::wrappers::{ReceiverStream, TcpListenerStream};
use tonic::{Request, Response, Status};

/// How often a run's progress is sent.
const PROGRESS_EVERY: Duration = Duration::from_millis(500);
/// What is kept of what a failing solver says.
const MAX_SAID: usize = 16 << 10;

/// One place to run a case.
#[derive(Clone, Debug)]
pub struct Place {
    pub name: String,
    pub gpu: bool,
    pub memory_bytes: u64,
    /// Its speed by solver, as `cfd-solve cards --speed` measured it.
    pub speeds: HashMap<String, f64>,
    /// `CFD_SOLVE_GPU` for the solver.
    pub card: Option<String>,
}

/// How a server is set up.
#[derive(Clone, Debug)]
pub struct Setup {
    pub solver: PathBuf,
    pub places: Vec<Place>,
    /// Processor threads for each processor slot.
    pub threads: usize,
    pub token: String,
    pub host: String,
}

/// What `cfd-solve cards --json` says of one card.
#[derive(serde::Deserialize)]
struct Card {
    index: usize,
    name: String,
    kind: String,
    max_buffer_bytes: u64,
    #[serde(default)]
    speeds: HashMap<String, f64>,
}

async fn ask(solver: &Path, args: &[&str]) -> Result<String> {
    let out = tokio::process::Command::new(solver)
        .args(args)
        .stdin(Stdio::null())
        .kill_on_drop(true)
        .output()
        .await
        .map_err(|e| format!("cannot run {}: {e}", solver.display()))?;
    if !out.status.success() {
        return Err(format!("{} {}: {}", solver.display(), args.join(" "), String::from_utf8_lossy(&out.stderr).trim()));
    }
    Ok(String::from_utf8_lossy(&out.stdout).trim().to_string())
}

/// Each NVIDIA card's name and memory, as `nvidia-smi` gives them. Vulkan's buffer limit is the
/// same 4 GB for a small card and a large one, so it cannot rank them.
async fn nvidia_memories() -> String {
    let query = ["--query-gpu=name,memory.total", "--format=csv,noheader,nounits"];
    ask(Path::new("nvidia-smi"), &query).await.unwrap_or_default()
}

/// The memory in bytes of the card called `name` in `nvidia-smi`'s lines of `name, MiB`.
fn memory_of(lines: &str, name: &str) -> Option<u64> {
    let (_, mib) = lines.lines().filter_map(|l| l.rsplit_once(',')).find(|(card, _)| card.trim() == name)?;
    mib.trim().parse::<u64>().ok()?.checked_mul(1 << 20)
}

/// This machine's slots: its graphics cards (`integrated` ones too if asked), `only` those whose
/// name holds one of the given words, and `processor` shares of the processor.
pub async fn places(solver: &Path, processor: usize, integrated: bool, only: &[String]) -> Result<Vec<Place>> {
    // A solver too old to list cards has none to offer.
    let cards: Vec<Card> = match ask(solver, &["cards", "--json", "--speed"]).await {
        Ok(text) => serde_json::from_str(&text).map_err(|e| format!("the solver's list of cards: {e}"))?,
        Err(_) => Vec::new(),
    };
    let memories = nvidia_memories().await;
    let mut places: Vec<Place> = cards
        .into_iter()
        .filter(|c| c.kind == "discrete" || (integrated && c.kind == "integrated"))
        .filter(|c| only.is_empty() || only.iter().any(|w| c.name.to_lowercase().contains(&w.to_lowercase())))
        .map(|c| Place {
            name: format!("{} #{}", c.name, c.index),
            gpu: true,
            memory_bytes: memory_of(&memories, &c.name).unwrap_or(c.max_buffer_bytes),
            speeds: c.speeds,
            card: Some(format!("#{}", c.index)),
        })
        .collect();
    places.extend((1..=processor).map(|i| Place { name: format!("processor {i}"), gpu: false, memory_bytes: 0, speeds: HashMap::new(), card: None }));
    Ok(places)
}

struct Service {
    setup: Setup,
    version: String,
    solvers: Vec<String>,
    busy: Arc<Mutex<Vec<bool>>>,
}

/// The slots held for a run, the best first, free again when dropped.
struct Held {
    busy: Arc<Mutex<Vec<bool>>>,
    slots: Vec<usize>,
}

impl Drop for Held {
    fn drop(&mut self) {
        // A poisoned lock still holds sound flags.
        let mut busy = self.busy.lock().unwrap_or_else(|e| e.into_inner());
        for slot in &self.slots {
            if let Some(slot) = busy.get_mut(*slot) {
                *slot = false;
            }
        }
    }
}

/// A run's folder, removed with everything in it when dropped.
struct Folder(PathBuf);

impl Folder {
    fn new() -> std::io::Result<Self> {
        let mut bytes = [0u8; 12];
        getrandom::fill(&mut bytes).map_err(|e| std::io::Error::other(e.to_string()))?;
        let name: String = bytes.iter().map(|b| format!("{b:02x}")).collect();
        let path = std::env::temp_dir().join(format!("cfd-grid-{name}"));
        let mut builder = std::fs::DirBuilder::new();
        #[cfg(unix)]
        {
            use std::os::unix::fs::DirBuilderExt as _;
            builder.mode(0o700);
        }
        builder.create(&path)?;
        Ok(Self(path))
    }
}

impl Drop for Folder {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

impl Service {
    /// Hold the slot `wanted` if it suits and is free; with none wanted the largest free card
    /// that suits, or the first free share of the processor. With `share`, also every other free
    /// card, for a case that can use them.
    fn hold(&self, needs: &Needs, wanted: &str, share: bool) -> std::result::Result<Held, Status> {
        let mut busy = self.busy.lock().unwrap_or_else(|e| e.into_inner());
        let fit: Vec<usize> = (0..self.setup.places.len()).filter(|i| suits(&self.setup.places[*i].name, self.setup.places[*i].gpu, needs)).collect();
        if fit.is_empty() {
            return Err(Status::failed_precondition("no slot of this server suits the case"));
        }
        let mut slots: Vec<usize> = fit.into_iter().filter(|i| !busy[*i]).collect();
        slots.sort_by_key(|i| (self.setup.places[*i].name != wanted, std::cmp::Reverse(self.setup.places[*i].memory_bytes), *i));
        let chosen = slots.first().is_some_and(|i| wanted.is_empty() || self.setup.places[*i].name == wanted);
        if !chosen {
            return Err(Status::resource_exhausted("every slot that suits the case is busy"));
        }
        if !(share && needs.shareable) {
            slots.truncate(1);
        }
        for i in &slots {
            busy[*i] = true;
        }
        Ok(Held { busy: self.busy.clone(), slots })
    }
}

#[tonic::async_trait]
impl Grid for Service {
    async fn status(&self, _: Request<StatusRequest>) -> std::result::Result<Response<StatusReply>, Status> {
        let busy = self.busy.lock().unwrap_or_else(|e| e.into_inner()).clone();
        let slots = self
            .setup
            .places
            .iter()
            .zip(busy)
            .map(|(p, busy)| Slot { name: p.name.clone(), gpu: p.gpu, memory_bytes: p.memory_bytes, busy, speeds: p.speeds.clone() })
            .collect();
        Ok(Response::new(StatusReply {
            version: env!("CARGO_PKG_VERSION").into(),
            host: self.setup.host.clone(),
            solver: self.version.clone(),
            solvers: self.solvers.clone(),
            slots,
        }))
    }

    type RunStream = ReceiverStream<std::result::Result<RunEvent, Status>>;

    async fn run(&self, request: Request<RunRequest>) -> std::result::Result<Response<Self::RunStream>, Status> {
        let RunRequest { case_json: case, slot: wanted, share } = request.into_inner();
        if case.len() > MAX_CASE_BYTES {
            return Err(Status::invalid_argument("the case is too large"));
        }
        let needs = needs(&case).map_err(Status::invalid_argument)?;
        if !self.solvers.contains(&needs.solver) {
            return Err(Status::failed_precondition(format!("this server's solver has no {}", needs.solver)));
        }
        let held = self.hold(&needs, &wanted, share)?;
        let (sender, receiver) = mpsc::channel(8);
        let setup = self.setup.clone();
        tokio::spawn(async move {
            let places: Vec<Place> = held.slots.iter().map(|i| setup.places[*i].clone()).collect();
            let names: Vec<&str> = places.iter().map(|p| p.name.as_str()).collect();
            let started = Started { host: setup.host.clone(), slot: names.join(" + ") };
            if send(&sender, Event::Started(started)).await {
                let done = match work(&setup, &places, &case, &sender).await {
                    Ok(()) => Done { ok: true, message: String::new() },
                    Err(message) => Done { ok: false, message },
                };
                // Free before the client hears it is done, so its next run finds the slot.
                drop(held);
                send(&sender, Event::Done(done)).await;
            }
        });
        Ok(Response::new(ReceiverStream::new(receiver)))
    }
}

/// Send one event; false when the client is gone.
async fn send(sender: &mpsc::Sender<std::result::Result<RunEvent, Status>>, event: Event) -> bool {
    sender.send(Ok(RunEvent { event: Some(event) })).await.is_ok()
}

/// Run the solver and send its files. The process ends when the client goes away.
async fn work(setup: &Setup, places: &[Place], case: &[u8], sender: &mpsc::Sender<std::result::Result<RunEvent, Status>>) -> Result<()> {
    let folder = Folder::new().map_err(|e| format!("cannot make a folder for the run: {e}"))?;
    let (case_file, out) = (folder.0.join("case.json"), folder.0.join("out"));
    tokio::fs::write(&case_file, case).await.map_err(|e| format!("cannot write the case: {e}"))?;
    let mut command = tokio::process::Command::new(&setup.solver);
    command.arg("run").arg(&case_file).arg("--out").arg(&out);
    command.stdin(Stdio::null()).stdout(Stdio::null()).stderr(Stdio::piped()).kill_on_drop(true);
    // The solver needs nothing of the server's secrets.
    command.env_remove("CFD_GRID_TOKEN_FILE").env_remove("CFD_SOLVE_GPU");
    let cards: Vec<&str> = places.iter().filter_map(|p| p.card.as_deref()).collect();
    match cards.is_empty() {
        false => command.env("CFD_SOLVE_GPU", cards.join(",")),
        true => command.env("RAYON_NUM_THREADS", setup.threads.to_string()),
    };
    let mut child = command.spawn().map_err(|e| format!("cannot start the solver: {e}"))?;
    let said = tokio::spawn(last_words(child.stderr.take()));
    let mut tick = tokio::time::interval(PROGRESS_EVERY);
    let mut shown = Vec::new();
    let status = loop {
        tokio::select! {
            status = child.wait() => break status.map_err(|e| format!("the solver's end is unknown: {e}"))?,
            _ = sender.closed() => {
                let _ = child.kill().await;
                return Err("the client went away".into());
            }
            _ = tick.tick() => {
                let latest = tokio::fs::read(out.join("progress.json")).await.unwrap_or_default();
                if !latest.is_empty() && latest.len() <= 64 << 10 && latest != shown {
                    shown = latest.clone();
                    // A slow client misses a step rather than holding up the run.
                    let _ = sender.try_send(Ok(RunEvent { event: Some(Event::Progress(latest)) }));
                }
            }
        }
    };
    if !status.success() {
        let said = said.await.unwrap_or_default();
        return Err(if said.is_empty() { format!("the solver ended with {status}") } else { said });
    }
    send_files(&out, sender).await
}

/// The first part of what the solver writes to its error stream, reading it all.
async fn last_words(stream: Option<tokio::process::ChildStderr>) -> String {
    let Some(mut stream) = stream else { return String::new() };
    let mut kept = Vec::new();
    let mut buffer = vec![0u8; 4096];
    while let Ok(n) = stream.read(&mut buffer).await {
        if n == 0 {
            break;
        }
        let room = MAX_SAID.saturating_sub(kept.len());
        kept.extend_from_slice(&buffer[..n.min(room)]);
    }
    String::from_utf8_lossy(&kept).trim().to_string()
}

/// Send every file of the run, the manifest last: a folder with a manifest is a whole run.
async fn send_files(out: &Path, sender: &mpsc::Sender<std::result::Result<RunEvent, Status>>) -> Result<()> {
    let mut entries = tokio::fs::read_dir(out).await.map_err(|e| format!("the run has no results: {e}"))?;
    let mut names = Vec::new();
    while let Some(entry) = entries.next_entry().await.map_err(|e| format!("cannot list the results: {e}"))? {
        let name = entry.file_name().to_string_lossy().into_owned();
        let kind = entry.file_type().await.map_err(|e| format!("{name}: {e}"))?;
        if kind.is_file() && plain_name(&name) && name != "progress.json" {
            names.push(name);
        }
    }
    names.sort_by_key(|n| (n == "manifest.json", n.clone()));
    for name in names {
        let failed = |e: std::io::Error| format!("{name}: {e}");
        let mut file = tokio::fs::File::open(out.join(&name)).await.map_err(failed)?;
        loop {
            let mut data = Vec::with_capacity(PART_BYTES);
            (&mut file).take(PART_BYTES as u64).read_to_end(&mut data).await.map_err(failed)?;
            let last = data.len() < PART_BYTES;
            if !send(sender, Event::File(FilePart { name: name.clone(), data, last })).await {
                return Err("the client went away".into());
            }
            if last {
                break;
            }
        }
    }
    Ok(())
}

/// Equal without saying, by the time it takes, where they differ.
fn same(a: &[u8], b: &[u8]) -> bool {
    a.len() == b.len() && a.iter().zip(b).fold(0u8, |d, (x, y)| d | (x ^ y)) == 0
}

/// Serve on `listener` until `stop` ends.
pub async fn serve(listener: tokio::net::TcpListener, setup: Setup, stop: impl std::future::Future<Output = ()>) -> Result<()> {
    if setup.places.is_empty() {
        return Err("nothing to offer: no graphics card and no processor slot".into());
    }
    let version = ask(&setup.solver, &["--version"]).await?;
    let solvers = serde_json::from_str(&ask(&setup.solver, &["list", "--json"]).await?).map_err(|e| format!("the solver's list: {e}"))?;
    let expected = format!("Bearer {}", setup.token).into_bytes();
    let busy = Arc::new(Mutex::new(vec![false; setup.places.len()]));
    let service = GridServer::new(Service { setup, version, solvers, busy })
        .max_decoding_message_size(MAX_MESSAGE_BYTES)
        .max_encoding_message_size(MAX_MESSAGE_BYTES);
    let service =
        tonic::service::interceptor::InterceptedService::new(service, move |request: Request<()>| match request.metadata().get("authorization") {
            Some(given) if same(given.as_encoded_bytes(), &expected) => Ok(request),
            _ => Err(Status::unauthenticated("wrong or missing token")),
        });
    tonic::transport::Server::builder()
        // A client that vanished without a goodbye is noticed, and its run stopped.
        .http2_keepalive_interval(Some(Duration::from_secs(15)))
        .http2_keepalive_timeout(Some(Duration::from_secs(15)))
        .add_service(service)
        .serve_with_incoming_shutdown(TcpListenerStream::new(listener), stop)
        .await
        .map_err(|e| format!("the server stopped: {e}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_cards_memory_comes_from_its_driver() {
        let lines = "NVIDIA GeForce GTX 1050 Ti, 4096\nTesla V100-PCIE-32GB, 32768";
        assert_eq!(memory_of(lines, "Tesla V100-PCIE-32GB"), Some(32 << 30));
        assert_eq!(memory_of(lines, "Intel(R) HD Graphics 530 (SKL GT2)"), None);
        assert_eq!(memory_of("", "Tesla V100-PCIE-32GB"), None);
    }

    #[test]
    fn tokens_are_compared_whole() {
        assert!(same(b"abc", b"abc"));
        assert!(!same(b"abc", b"abd") && !same(b"abc", b"ab") && !same(b"", b"a"));
    }
}

//! The client: finds the best free slot for each case and brings its files back.
use crate::proto::grid_client::GridClient;
use crate::proto::{run_event::Event, RunRequest, StatusReply, StatusRequest};
use crate::{needs, plain_name, suits, Needs, Result, MAX_CASE_BYTES, MAX_MESSAGE_BYTES};
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::time::Duration;
use tonic::transport::{Channel, Endpoint};
use tonic::{Code, Request};

/// How long a server has to answer before it counts as away.
const ANSWER: Duration = Duration::from_secs(5);
/// How long to wait before looking again when every slot is busy.
const LOOK_AGAIN: Duration = Duration::from_millis(500);
/// How many servers may die under a run before it is given up.
const MAX_LOST: usize = 2;

/// The servers to use and the token they share.
#[derive(Clone)]
pub struct Client {
    servers: Vec<(String, Endpoint)>,
    token: String,
}

/// Where a run went.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Ran {
    pub host: String,
    pub slot: String,
}

/// Why a try on one server did not finish the run.
enum Miss {
    /// Someone else took the slot, or the server is away: look elsewhere.
    Elsewhere(String),
    /// The server went away during the run.
    Lost(String),
    /// The run itself failed: it would fail anywhere.
    Failed(String),
}

/// One server's answer, or why there is none.
pub type Answer = (String, std::result::Result<StatusReply, String>);

impl Client {
    /// `servers`: addresses such as `100.64.0.3:50071`, separated by commas.
    pub fn new(servers: &str, token: String) -> Result<Self> {
        let mut known = Vec::new();
        for server in servers.split(',').map(str::trim).filter(|s| !s.is_empty()) {
            let address = if server.contains("://") { server.to_string() } else { format!("http://{server}") };
            let endpoint = Endpoint::from_shared(address)
                .map_err(|e| format!("{server} is not an address: {e}"))?
                .connect_timeout(ANSWER)
                .http2_keep_alive_interval(Duration::from_secs(15))
                .keep_alive_timeout(Duration::from_secs(15));
            known.push((server.to_string(), endpoint));
        }
        if known.is_empty() {
            return Err("no servers; set CFD_GRID_SERVERS, such as 127.0.0.1:50071,100.64.0.3:50071".into());
        }
        Ok(Self { servers: known, token })
    }

    async fn connect(&self, endpoint: &Endpoint) -> Result<GridClient<Channel>> {
        let channel = endpoint.connect().await.map_err(|e| {
            use std::error::Error as _;
            e.source().map_or_else(|| e.to_string(), |s| s.to_string())
        })?;
        Ok(GridClient::new(channel).max_decoding_message_size(MAX_MESSAGE_BYTES).max_encoding_message_size(MAX_MESSAGE_BYTES))
    }

    fn request<T>(&self, message: T) -> Result<Request<T>> {
        let mut request = Request::new(message);
        let value = format!("Bearer {}", self.token).parse().map_err(|_| "the token has odd characters".to_string())?;
        request.metadata_mut().insert("authorization", value);
        Ok(request)
    }

    async fn ask(&self, endpoint: &Endpoint) -> std::result::Result<StatusReply, String> {
        let answer = async {
            let mut client = self.connect(endpoint).await?;
            let reply = client.status(self.request(StatusRequest {})?).await.map_err(|s| s.message().to_string())?;
            Ok(reply.into_inner())
        };
        tokio::time::timeout(ANSWER, answer).await.unwrap_or_else(|_| Err("no answer".into()))
    }

    /// Ask every server at once what it has free.
    pub async fn status(&self) -> Vec<Answer> {
        let asked: Vec<_> = self
            .servers
            .iter()
            .map(|(name, endpoint)| {
                let (client, name, endpoint) = (self.clone(), name.clone(), endpoint.clone());
                tokio::spawn(async move { (name, client.ask(&endpoint).await) })
            })
            .collect();
        let mut answers = Vec::new();
        for task in asked {
            if let Ok(answer) = task.await {
                answers.push(answer);
            }
        }
        answers
    }

    /// Run the case in `case` on the best free slot, waiting for one if all are busy, and
    /// write its files into `out`.
    pub async fn run(&self, case: Vec<u8>, out: &Path) -> Result<Ran> {
        if case.len() > MAX_CASE_BYTES {
            return Err(format!("the case is larger than {} MB", MAX_CASE_BYTES >> 20));
        }
        if out.join("manifest.json").exists() {
            return Err(format!("{} already holds a finished run; choose a new folder", out.display()));
        }
        let needs = needs(&case)?;
        let mut lost = 0;
        let mut passed = String::new();
        loop {
            let answers = self.status().await;
            for server in ranked(&answers, &needs)? {
                let Some((_, endpoint)) = self.servers.iter().find(|(name, _)| *name == server) else { continue };
                match self.run_on(endpoint, &case, out).await {
                    Ok(ran) => return Ok(ran),
                    Err(Miss::Failed(why)) => return Err(why),
                    // Said once for each reason: the run goes on looking.
                    Err(Miss::Elsewhere(why)) if why != passed => {
                        eprintln!("cfd-grid: {server} did not take the run: {why}");
                        passed = why;
                    }
                    Err(Miss::Elsewhere(_)) => {}
                    Err(Miss::Lost(why)) => {
                        lost += 1;
                        eprintln!("cfd-grid: {server} was lost during the run: {why}");
                        if lost > MAX_LOST {
                            return Err(format!("{lost} servers were lost during the run; the last: {why}"));
                        }
                    }
                }
            }
            tokio::time::sleep(LOOK_AGAIN).await;
        }
    }

    async fn run_on(&self, endpoint: &Endpoint, case: &[u8], out: &Path) -> std::result::Result<Ran, Miss> {
        let mut client = self.connect(endpoint).await.map_err(Miss::Elsewhere)?;
        let request = self.request(RunRequest { case_json: case.to_vec() }).map_err(Miss::Failed)?;
        let mut events = match client.run(request).await {
            Ok(events) => events.into_inner(),
            Err(s) if matches!(s.code(), Code::InvalidArgument | Code::Unauthenticated) => return Err(Miss::Failed(s.message().into())),
            // Another run took the slot first: nothing to report.
            Err(s) if s.code() == Code::ResourceExhausted => return Err(Miss::Elsewhere(String::new())),
            Err(s) => return Err(Miss::Elsewhere(s.message().into())),
        };
        let mut files = Files::new(out).map_err(Miss::Failed)?;
        let mut ran = Ran::default();
        loop {
            match events.message().await {
                Err(s) => return Err(Miss::Lost(s.message().into())),
                Ok(None) => return Err(Miss::Lost("the stream ended early".into())),
                Ok(Some(event)) => match event.event {
                    Some(Event::Started(s)) => ran = Ran { host: s.host, slot: s.slot },
                    Some(Event::Progress(bytes)) => files.progress(&bytes),
                    Some(Event::File(part)) => files.part(&part.name, &part.data, part.last).map_err(Miss::Failed)?,
                    Some(Event::Done(done)) if done.ok => {
                        files.keep().map_err(Miss::Failed)?;
                        return Ok(ran);
                    }
                    Some(Event::Done(done)) => return Err(Miss::Failed(done.message)),
                    None => {}
                },
            }
        }
    }
}

/// The servers with a free slot for a case, the best first: the largest card, then the most
/// free slots. Empty when all are busy; an error when none could ever run it.
fn ranked(answers: &[Answer], needs: &Needs) -> Result<Vec<String>> {
    let mut able = false;
    let mut free = Vec::new();
    for (name, answer) in answers {
        let Ok(status) = answer else { continue };
        if !status.solvers.contains(&needs.solver) {
            continue;
        }
        let fit: Vec<_> = status.slots.iter().filter(|s| suits(&s.name, s.gpu, needs)).collect();
        able |= !fit.is_empty();
        let open: Vec<_> = fit.iter().filter(|s| !s.busy).collect();
        if let Some(largest) = open.iter().map(|s| s.max_buffer_bytes).max() {
            free.push((largest, open.len(), name.clone()));
        }
    }
    if !able {
        let what = match (&needs.device, needs.gpu) {
            (Some(device), _) => format!("a graphics card like {device:?}"),
            (None, true) => "a graphics card".into(),
            (None, false) => "a processor slot".into(),
        };
        let said: Vec<String> = answers
            .iter()
            .map(|(name, answer)| match answer {
                Ok(_) => format!("{name}: has none"),
                Err(why) => format!("{name}: {why}"),
            })
            .collect();
        return Err(format!("no server can run {} on {what} ({})", needs.solver, said.join("; ")));
    }
    // Stable, so equal servers are taken in the order they were given.
    free.sort_by_key(|(largest, open, _)| std::cmp::Reverse((*largest, *open)));
    Ok(free.into_iter().map(|(_, _, name)| name).collect())
}

/// The files a run writes into its folder. Unless kept, they are removed again.
struct Files<'a> {
    out: &'a Path,
    open: Option<(String, std::fs::File)>,
    written: Vec<PathBuf>,
    kept: bool,
}

impl<'a> Files<'a> {
    fn new(out: &'a Path) -> Result<Self> {
        std::fs::create_dir_all(out).map_err(|e| format!("{}: {e}", out.display()))?;
        Ok(Self { out, open: None, written: Vec::new(), kept: false })
    }

    /// Replaced whole, so a reader never sees half of one. A lost one does no harm.
    fn progress(&self, bytes: &[u8]) {
        let part = self.out.join("progress.json.part");
        if std::fs::write(&part, bytes).is_ok() {
            let _ = std::fs::rename(&part, self.out.join("progress.json"));
        }
    }

    fn clear_progress(&self) {
        let _ = std::fs::remove_file(self.out.join("progress.json.part"));
        let _ = std::fs::remove_file(self.out.join("progress.json"));
    }

    fn part(&mut self, name: &str, data: &[u8], last: bool) -> Result<()> {
        if !plain_name(name) {
            return Err(format!("the server sent a file called {name:?}"));
        }
        if self.open.as_ref().is_none_or(|(open, _)| open != name) {
            let path = self.out.join(name);
            let file = std::fs::OpenOptions::new().write(true).create_new(true).open(&path).map_err(|e| format!("{}: {e}", path.display()))?;
            self.written.push(path);
            self.open = Some((name.to_string(), file));
        }
        if let Some((_, file)) = &mut self.open {
            file.write_all(data).map_err(|e| format!("{name}: {e}"))?;
        }
        if last {
            self.open = None;
        }
        Ok(())
    }

    fn keep(&mut self) -> Result<()> {
        if self.open.is_some() || !self.out.join("manifest.json").is_file() {
            return Err("the server's results are incomplete".into());
        }
        self.kept = true;
        Ok(())
    }
}

impl Drop for Files<'_> {
    fn drop(&mut self) {
        self.open = None;
        self.clear_progress();
        if !self.kept {
            for path in &self.written {
                let _ = std::fs::remove_file(path);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::proto::Slot;

    fn server(name: &str, slots: &[(&str, bool, u64, bool)]) -> Answer {
        let slots = slots.iter().map(|(n, gpu, size, busy)| Slot { name: (*n).into(), gpu: *gpu, max_buffer_bytes: *size, busy: *busy }).collect();
        (name.into(), Ok(StatusReply { solvers: vec!["flow".into()], slots, ..Default::default() }))
    }

    #[test]
    fn the_largest_free_card_comes_first_and_a_busy_one_is_waited_for() {
        let flow = Needs { gpu: true, device: None, solver: "flow".into() };
        let small = server("a", &[("GTX 1050", true, 4, false), ("processor 1", false, 0, false)]);
        let large = server("b", &[("Tesla V100", true, 32, false)]);
        let away: Answer = ("c".into(), Err("no answer".into()));
        assert_eq!(ranked(&[small.clone(), large, away.clone()], &flow).unwrap(), ["b", "a"]);
        let busy = server("b", &[("Tesla V100", true, 32, true)]);
        assert_eq!(ranked(&[small.clone(), busy.clone()], &flow).unwrap(), ["a"]);
        assert!(ranked(std::slice::from_ref(&busy), &flow).unwrap().is_empty());
        // Nothing could ever run these.
        let titan = Needs { device: Some("titan".into()), ..flow.clone() };
        assert!(ranked(&[small.clone(), busy], &titan).unwrap_err().contains("titan"));
        let other = Needs { solver: "other".into(), ..flow };
        assert!(ranked(&[small, away], &other).unwrap_err().contains("no answer"));
    }
}

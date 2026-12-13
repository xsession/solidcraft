//! The client: finds the best free slot for each case and brings its files back.
use crate::proto::grid_client::GridClient;
use crate::proto::{run_event::Event, RunRequest, Slot, StatusReply, StatusRequest};
use crate::{needs, plain_name, suits, Needs, Result, MAX_CASE_BYTES, MAX_MESSAGE_BYTES};
use std::collections::HashMap;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};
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
    known: Arc<Mutex<Known>>,
}

/// Runs of one kind: the solver, and whether on a graphics card.
type Kind = (String, bool);

/// What the client's runs so far tell.
#[derive(Default)]
struct Known {
    /// Runs of a kind that wait for a slot.
    waiting: HashMap<Kind, usize>,
    /// The seconds a run of a kind takes in a slot (server and slot), the latest counting most.
    took: HashMap<(Kind, String, String), f64>,
}

/// A case's place among those waiting for a slot.
pub struct Ticket {
    known: Arc<Mutex<Known>>,
    needs: Needs,
    waits: bool,
}

impl Ticket {
    fn kind(&self) -> Kind {
        (self.needs.solver.clone(), self.needs.gpu)
    }

    /// Count this case among the waiting, or no longer.
    fn wait(&mut self, waits: bool) {
        if waits != self.waits {
            self.waits = waits;
            let mut known = self.known.lock().unwrap_or_else(|e| e.into_inner());
            let count = known.waiting.entry(self.kind()).or_default();
            *count = if waits { *count + 1 } else { count.saturating_sub(1) };
        }
    }
}

impl Drop for Ticket {
    fn drop(&mut self) {
        self.wait(false);
    }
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
        Ok(Self { servers: known, token, known: Arc::default() })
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

    /// Say that `case` will be run, so the choices for other cases reckon with it.
    pub fn queue(&self, case: &[u8]) -> Result<Ticket> {
        let mut ticket = Ticket { known: self.known.clone(), needs: needs(case)?, waits: false };
        ticket.wait(true);
        Ok(ticket)
    }

    /// Run the case in `case` on the best free slot, waiting for one if all are busy, and
    /// write its files into `out`.
    pub async fn run(&self, case: Vec<u8>, out: &Path) -> Result<Ran> {
        let ticket = self.queue(&case)?;
        self.run_queued(ticket, case, out).await
    }

    /// [`Self::run`] for a case already counted among the waiting.
    pub async fn run_queued(&self, mut ticket: Ticket, case: Vec<u8>, out: &Path) -> Result<Ran> {
        if case.len() > MAX_CASE_BYTES {
            return Err(format!("the case is larger than {} MB", MAX_CASE_BYTES >> 20));
        }
        if out.join("manifest.json").exists() {
            return Err(format!("{} already holds a finished run; choose a new folder", out.display()));
        }
        let needs = ticket.needs.clone();
        let mut lost = 0;
        let mut passed = String::new();
        loop {
            let answers = self.status().await;
            let (choices, share) = {
                let known = self.known.lock().unwrap_or_else(|e| e.into_inner());
                let waiting = known.waiting.get(&ticket.kind()).copied().unwrap_or(1);
                let took = |server: &str, slot: &str| known.took.get(&(ticket.kind(), server.to_string(), slot.to_string())).copied();
                (ranked(&answers, &needs, waiting, &took)?, waiting <= 1)
            };
            for (server, slot) in choices {
                let Some((_, endpoint)) = self.servers.iter().find(|(name, _)| *name == server) else { continue };
                let begun = Instant::now();
                let outcome = self.run_on(endpoint, RunRequest { case_json: case.clone(), slot, share }, out, &mut ticket).await;
                if let Ok(ran) = &outcome {
                    let seconds = begun.elapsed().as_secs_f64();
                    let mut known = self.known.lock().unwrap_or_else(|e| e.into_inner());
                    let took = known.took.entry((ticket.kind(), server.clone(), ran.slot.clone())).or_insert(seconds);
                    *took = 0.5 * (*took + seconds);
                }
                match outcome {
                    Ok(ran) => return Ok(ran),
                    Err(Miss::Failed(why)) => return Err(why),
                    // Said once for each reason: the run goes on looking.
                    Err(Miss::Elsewhere(why)) if why != passed => {
                        eprintln!("cfd-grid: {server} did not take the run: {why}");
                        passed = why;
                    }
                    Err(Miss::Elsewhere(_)) => {}
                    Err(Miss::Lost(why)) => {
                        ticket.wait(true);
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

    async fn run_on(&self, endpoint: &Endpoint, run: RunRequest, out: &Path, ticket: &mut Ticket) -> std::result::Result<Ran, Miss> {
        let mut client = self.connect(endpoint).await.map_err(Miss::Elsewhere)?;
        let request = self.request(run).map_err(Miss::Failed)?;
        let mut events = match client.run(request).await {
            Ok(events) => events.into_inner(),
            Err(s) if matches!(s.code(), Code::InvalidArgument | Code::Unauthenticated) => return Err(Miss::Failed(s.message().into())),
            // Another run took the slot first: nothing to report.
            Err(s) if s.code() == Code::ResourceExhausted => return Err(Miss::Elsewhere(String::new())),
            Err(s) => return Err(Miss::Elsewhere(s.message().into())),
        };
        ticket.wait(false);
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

/// The seconds a run of `solver` takes in each slot, from the runs so far (`took`) and, in a slot
/// not tried yet, from the speed its server measured. Before any run only their ratios count.
fn expected(solver: &str, slots: &[(&Slot, Option<f64>)]) -> Vec<Option<f64>> {
    // A solver its server did not measure is taken to go as airflow does.
    let speed = |s: &Slot| s.speeds.get(solver).or_else(|| s.speeds.get("collocated_flow3d")).copied().filter(|v| *v > 0.0);
    let work: Vec<f64> = slots.iter().filter_map(|(s, took)| Some((*took)? * speed(s)?)).collect();
    let work = if work.is_empty() { 1.0 } else { work.iter().sum::<f64>() / work.len() as f64 };
    slots.iter().map(|(s, took)| took.or_else(|| Some(work / speed(s)?))).collect()
}

/// The free slots for a case (server and slot), the best first: those of unknown speed by the
/// card's memory, then the others by their speed. A slot is left out when the faster ones would
/// be done with all that waits before it finished one run: `waiting` runs of the case's kind
/// wait, this one included, and `took` tells what one took in a slot. Empty when none is free or
/// worth it now; an error when none could ever run the case.
fn ranked(answers: &[Answer], needs: &Needs, waiting: usize, took: &dyn Fn(&str, &str) -> Option<f64>) -> Result<Vec<(String, String)>> {
    let mut fit = Vec::new();
    for (name, answer) in answers {
        let Ok(status) = answer else { continue };
        if !status.solvers.contains(&needs.solver) {
            continue;
        }
        let slots = status.slots.iter().filter(|s| suits(&s.name, s.gpu, needs));
        fit.extend(slots.map(|s| (name, s, took(name, &s.name))));
    }
    let known: Vec<(&Slot, Option<f64>)> = fit.iter().map(|(_, s, t)| (*s, *t)).collect();
    for ((_, _, seconds), expected) in fit.iter_mut().zip(expected(&needs.solver, &known)) {
        *seconds = expected;
    }
    if fit.is_empty() {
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
    let worth = |seconds: Option<f64>| {
        let Some(mine) = seconds else { return true };
        // Runs a second of the faster slots, busy ones too: they will be free again.
        let faster: f64 = fit.iter().filter_map(|(_, _, t)| t.filter(|t| *t < 0.9 * mine)).map(|t| 1.0 / t.max(1e-3)).sum();
        faster == 0.0 || waiting as f64 / faster >= mine
    };
    let mut free: Vec<_> = fit.iter().filter(|(_, s, t)| !s.busy && worth(*t)).collect();
    // Stable, so equal slots are taken in the order their servers were given.
    free.sort_by(|(_, a, x), (_, b, y)| match (x, y) {
        (Some(x), Some(y)) => x.total_cmp(y),
        (None, None) => b.memory_bytes.cmp(&a.memory_bytes),
        (x, y) => x.is_some().cmp(&y.is_some()),
    });
    Ok(free.into_iter().map(|(name, s, _)| ((*name).clone(), s.name.clone())).collect())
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

    fn server(name: &str, slots: &[(&str, bool, u64, bool)]) -> Answer {
        let slots = slots
            .iter()
            .map(|(n, gpu, size, busy)| Slot { name: (*n).into(), gpu: *gpu, memory_bytes: *size, busy: *busy, ..Default::default() })
            .collect();
        (name.into(), Ok(StatusReply { solvers: vec!["flow".into()], slots, ..Default::default() }))
    }

    fn places(answers: &[Answer], needs: &Needs, waiting: usize, took: &dyn Fn(&str, &str) -> Option<f64>) -> Vec<String> {
        ranked(answers, needs, waiting, took).unwrap().into_iter().map(|(server, slot)| format!("{server}/{slot}")).collect()
    }

    #[test]
    fn the_largest_free_card_comes_first_and_a_busy_one_is_waited_for() {
        let new = |_: &str, _: &str| None;
        let flow = Needs { gpu: true, solver: "flow".into(), ..Default::default() };
        let small = server("a", &[("GTX 1050", true, 4, false), ("processor 1", false, 0, false)]);
        let large = server("b", &[("Tesla V100", true, 32, false)]);
        let away: Answer = ("c".into(), Err("no answer".into()));
        assert_eq!(places(&[small.clone(), large, away.clone()], &flow, 1, &new), ["b/Tesla V100", "a/GTX 1050"]);
        let busy = server("b", &[("Tesla V100", true, 32, true)]);
        assert_eq!(places(&[small.clone(), busy.clone()], &flow, 1, &new), ["a/GTX 1050"]);
        assert!(places(std::slice::from_ref(&busy), &flow, 1, &new).is_empty());
        // Nothing could ever run these.
        let titan = Needs { device: Some("titan".into()), ..flow.clone() };
        assert!(ranked(&[small.clone(), busy], &titan, 1, &new).unwrap_err().contains("titan"));
        let other = Needs { solver: "other".into(), ..flow };
        assert!(ranked(&[small, away], &other, 1, &new).unwrap_err().contains("no answer"));
    }

    #[test]
    fn a_slow_slot_is_used_only_while_enough_waits() {
        let flow = Needs { gpu: true, solver: "flow".into(), ..Default::default() };
        // The fast card is busy; the slow one takes five times as long.
        let both = [server("a", &[("fast", true, 4, true), ("slow", true, 32, false)])];
        let took = |_: &str, slot: &str| Some(if slot == "fast" { 10.0 } else { 50.0 });
        assert_eq!(places(&both, &flow, 6, &took), ["a/slow"]);
        assert!(places(&both, &flow, 4, &took).is_empty());
        // A slot not tried yet goes by its measured speed.
        let mut measured = both.clone();
        for (slot, speed) in measured[0].1.as_mut().unwrap().slots.iter_mut().zip([500.0, 100.0]) {
            slot.speeds.insert("collocated_flow3d".into(), speed);
        }
        for took in [&(|_: &str, _: &str| None) as &dyn Fn(&str, &str) -> Option<f64>, &|_, slot| (slot == "fast").then_some(10.0)] {
            assert_eq!(places(&measured, &flow, 6, took), ["a/slow"]);
            assert!(places(&measured, &flow, 4, took).is_empty());
        }
        // Known speed counts before size.
        let free = [server("a", &[("fast", true, 4, false), ("slow", true, 32, false)])];
        assert_eq!(places(&free, &flow, 6, &took), ["a/fast", "a/slow"]);
        // Nearly as fast is as good.
        let near = |_: &str, slot: &str| Some(if slot == "fast" { 10.0 } else { 11.0 });
        assert_eq!(places(&both, &flow, 1, &near), ["a/slow"]);
    }
}

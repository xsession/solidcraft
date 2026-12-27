use std::collections::BTreeSet;
use std::fs::{self, File};
use std::io::Read;
use std::path::{Component, Path, PathBuf};
use std::process::{Child, Command, Stdio};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Arc, Mutex, mpsc};
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

use serde_json::Value;
use solidcraft_engine::multiphysics::{Artifact, RunEvidence, validate_artifact_name, validate_evidence, validate_producer};
use solidcraft_engine::multiphysics_jobs::{FrozenRun, Host, Job, JobProgress, Outcome};

// The manifest embeds the authored case and can be pretty-printed. Bound the raw
// file by the domain artifact limit; validate_evidence checks its compact JSON
// and all other semantic limits after parsing.
const MAX_MANIFEST_BYTES: usize = solidcraft_engine::multiphysics::MAX_ARTIFACT_BYTES;
const MAX_ARTIFACT_BYTES: usize = 16 << 20;
const MAX_ARTIFACTS: usize = 128;
const MAX_STDERR_BYTES: usize = 16 << 10;
/// The solver's progress file is a few hundred bytes; anything larger is not read.
const MAX_PROGRESS_BYTES: u64 = 64 << 10;
/// How often the worker reads the progress file.
const PROGRESS_INTERVAL: Duration = Duration::from_millis(250);
static NEXT_DIRECTORY: AtomicU64 = AtomicU64::new(1);

/// Host configuration is application state, never a field in an imported study.
#[derive(Clone)]
pub struct ProcessHost {
    executable: PathBuf,
    timeout: Duration,
}

/// How long one run may take by default: two hours. A run can be cancelled at any time; the
/// limit only ends one nobody is watching. `SOLIDCRAFT_CFD_TIMEOUT_S` sets another (seconds, 1
/// to a week).
pub const DEFAULT_TIMEOUT: Duration = Duration::from_secs(2 * 60 * 60);

/// The run time limit `SOLIDCRAFT_CFD_TIMEOUT_S` asks for, if it holds a whole number of
/// seconds from 1 to a week.
fn timeout_from(value: Option<&std::ffi::OsStr>) -> Option<Duration> {
    let seconds: u64 = value?.to_str()?.trim().parse().ok()?;
    (1..=7 * 24 * 60 * 60).contains(&seconds).then(|| Duration::from_secs(seconds))
}

impl ProcessHost {
    /// Use an explicitly chosen companion. No subprocess is started by this constructor.
    pub fn new(executable: PathBuf) -> Self {
        let timeout = timeout_from(std::env::var_os("SOLIDCRAFT_CFD_TIMEOUT_S").as_deref()).unwrap_or(DEFAULT_TIMEOUT);
        Self { executable, timeout }
    }
}

/// Discover an explicit environment configuration or an installed `cfd-solve` on PATH.
/// Discovery checks files only; a slow or broken executable cannot block application startup.
pub fn configured_host() -> Option<Arc<dyn Host>> {
    if let Some(value) = std::env::var_os("SOLIDCRAFT_CFD_SOLVE") {
        if value.is_empty() {
            return None;
        }
        // Keep an explicit invalid path configured: starting a run reports the actual OS error.
        return Some(Arc::new(ProcessHost::new(PathBuf::from(value))));
    }
    let path = std::env::var_os("PATH")?;
    let name = if cfg!(windows) { "cfd-solve.exe" } else { "cfd-solve" };
    std::env::split_paths(&path).map(|folder| folder.join(name)).find(|candidate| candidate.is_file()).map(|candidate| {
        let host: Arc<dyn Host> = Arc::new(ProcessHost::new(candidate));
        host
    })
}

struct ProcessJob {
    receiver: Mutex<mpsc::Receiver<Outcome>>,
    cancelled: Arc<AtomicBool>,
    finished: bool,
    progress: Arc<Mutex<Option<JobProgress>>>,
}

impl Host for ProcessHost {
    fn start(&self, request: FrozenRun) -> Result<Box<dyn Job>, String> {
        let host = self.clone();
        let cancelled = Arc::new(AtomicBool::new(false));
        let worker_cancelled = cancelled.clone();
        let progress = Arc::new(Mutex::new(None));
        let worker_progress = progress.clone();
        let (sender, receiver) = mpsc::channel();
        std::thread::Builder::new()
            .name("solidcraft-multiphysics".into())
            .spawn(move || {
                let outcome = host.run(request, &worker_cancelled, &worker_progress);
                let _ = sender.send(outcome);
            })
            .map_err(|error| format!("cannot start solver worker: {error}"))?;
        Ok(Box::new(ProcessJob { receiver: Mutex::new(receiver), cancelled, finished: false, progress }))
    }

    fn start_batch(&self, folder: &Path) -> Result<(), String> {
        let log = |name: &str| File::create(folder.join(name)).map_err(|e| format!("cannot write in {}: {e}", folder.display()));
        let mut child = Command::new(&self.executable)
            .arg("batch")
            .arg(folder)
            .stdin(Stdio::null())
            .stdout(log("batch.log")?)
            .stderr(log("batch-errors.log")?)
            .spawn()
            .map_err(|e| format!("cannot start {}: {e}", self.executable.display()))?;
        // Taken note of when it ends, so that no dead process stays.
        std::thread::Builder::new()
            .name("solidcraft-batch".into())
            .spawn(move || {
                let _ = child.wait();
            })
            .map_err(|e| format!("cannot watch the batch: {e}"))?;
        Ok(())
    }
}

impl Job for ProcessJob {
    fn poll(&mut self) -> Option<Outcome> {
        if self.finished {
            return None;
        }
        let outcome = match self.receiver.lock() {
            Ok(receiver) => match receiver.try_recv() {
                Ok(outcome) => Some(outcome),
                Err(mpsc::TryRecvError::Empty) => None,
                Err(mpsc::TryRecvError::Disconnected) => Some(Outcome::Failed("solver worker ended without a terminal result".into())),
            },
            Err(_) => Some(Outcome::Failed("solver result channel is unavailable".into())),
        };
        self.finished = outcome.is_some();
        outcome
    }

    fn cancel(&mut self) {
        self.cancelled.store(true, Ordering::Release);
    }

    fn progress(&self) -> Option<JobProgress> {
        if self.finished {
            return None;
        }
        self.progress.lock().ok().and_then(|progress| progress.clone())
    }
}

impl Drop for ProcessJob {
    fn drop(&mut self) {
        self.cancelled.store(true, Ordering::Release);
    }
}

impl ProcessHost {
    fn run(&self, request: FrozenRun, cancelled: &AtomicBool, progress: &Mutex<Option<JobProgress>>) -> Outcome {
        match self.run_inner(request, cancelled, progress) {
            Ok(outcome) => outcome,
            Err(error) => Outcome::Failed(error),
        }
    }

    fn run_inner(&self, request: FrozenRun, cancelled: &AtomicBool, progress: &Mutex<Option<JobProgress>>) -> Result<Outcome, String> {
        if cancelled.load(Ordering::Acquire) {
            return Ok(Outcome::Cancelled);
        }
        let directory = WorkDirectory::create()?;
        let case_path = directory.0.join("case.json");
        let output = directory.0.join("results");
        let case_bytes = serde_json::to_vec(&request.study.case).map_err(|error| format!("cannot encode frozen case: {error}"))?;
        if case_bytes.len() > solidcraft_engine::multiphysics::MAX_CASE_BYTES {
            return Err("frozen case exceeds the 2 MiB authoring limit".into());
        }
        solidcraft_engine::io::safe_write::write_atomic_no_follow(&case_path, &case_bytes)
            .map_err(|error| format!("cannot write frozen case: {error}"))?;
        let mut child = Command::new(&self.executable)
            .arg("run")
            .arg(&case_path)
            .arg("--out")
            .arg(&output)
            .stdin(Stdio::null())
            .stdout(Stdio::null())
            .stderr(Stdio::piped())
            .spawn()
            .map_err(|error| format!("cannot start cfd-solve ({}): {error}", self.executable.display()))?;
        // Drain stderr while the solver runs, retaining only a bounded prefix. The pipe cannot
        // fill and deadlock a numerical run, and a verbose failure cannot allocate unbounded RAM.
        let stderr = child.stderr.take();
        let diagnostic = Arc::new(Mutex::new(Vec::new()));
        if let Some(mut stderr) = stderr {
            let diagnostic = diagnostic.clone();
            if let Err(error) = std::thread::Builder::new().name("solidcraft-solver-log".into()).spawn(move || {
                let mut buffer = [0_u8; 4096];
                loop {
                    let count = match stderr.read(&mut buffer) {
                        Ok(0) | Err(_) => break,
                        Ok(count) => count,
                    };
                    if let Ok(mut retained) = diagnostic.lock() {
                        let keep = count.min(MAX_STDERR_BYTES.saturating_sub(retained.len()));
                        if let Some(bytes) = buffer.get(..keep) {
                            retained.extend_from_slice(bytes);
                        }
                    }
                }
            }) {
                terminate(&mut child);
                return Err(format!("cannot drain companion diagnostics: {error}"));
            }
        }
        let started = Instant::now();
        let mut read_progress = started;
        let status = loop {
            if read_progress.elapsed() >= PROGRESS_INTERVAL {
                read_progress = Instant::now();
                if let Some(latest) = read_progress_file(&output)
                    && let Ok(mut shared) = progress.lock()
                {
                    *shared = Some(latest);
                }
            }
            if cancelled.load(Ordering::Acquire) {
                terminate(&mut child);
                return Ok(Outcome::Cancelled);
            }
            if started.elapsed() > self.timeout {
                terminate(&mut child);
                return Err(format!(
                    "cfd-solve exceeded the {}-second runtime limit (SOLIDCRAFT_CFD_TIMEOUT_S sets another)",
                    self.timeout.as_secs()
                ));
            }
            if let Err(error) = output_budget(&output) {
                terminate(&mut child);
                return Err(error);
            }
            match child.try_wait() {
                Ok(Some(status)) => break status,
                Ok(None) => std::thread::sleep(Duration::from_millis(20)),
                Err(error) => {
                    terminate(&mut child);
                    return Err(format!("cannot read companion status: {error}"));
                }
            }
        };
        if cancelled.load(Ordering::Acquire) {
            return Ok(Outcome::Cancelled);
        }
        if !status.success() {
            let log = diagnostic.lock().ok().map(|bytes| String::from_utf8_lossy(&bytes).trim().to_string()).unwrap_or_default();
            return Err(if log.is_empty() { format!("cfd-solve failed with {status}") } else { format!("cfd-solve failed with {status}: {log}") });
        }
        let evidence = read_evidence(&output, &request)?;
        if cancelled.load(Ordering::Acquire) {
            return Ok(Outcome::Cancelled);
        }
        Ok(Outcome::Completed(evidence))
    }
}

/// The solver's `progress.json`, if it has written one: the step, the step count and the
/// goals' latest values. A missing, oversized or unreadable file is no progress, never an error;
/// the solver renames each version into place whole, so a read never sees half of one.
fn read_progress_file(output: &Path) -> Option<JobProgress> {
    let path = output.join("progress.json");
    let metadata = fs::symlink_metadata(&path).ok()?;
    if !metadata.is_file() || metadata.len() > MAX_PROGRESS_BYTES {
        return None;
    }
    let progress: JobProgress = serde_json::from_slice(&fs::read(&path).ok()?).ok()?;
    let mut progress = progress;
    progress.goals.truncate(32);
    for goal in &mut progress.goals {
        goal.name = goal.name.chars().take(80).collect();
        goal.unit = goal.unit.chars().take(16).collect();
        goal.value = goal.value.filter(|value| value.is_finite());
    }
    (progress.steps > 0 && progress.step <= progress.steps).then_some(progress)
}

fn terminate(child: &mut Child) {
    let _ = child.kill();
    let _ = child.wait();
}

/// The admitted format is flat. Check growth during execution as well as after exit, so a
/// faulty companion cannot fill the disk for the whole runtime before artifact admission.
fn output_budget(output: &Path) -> Result<(), String> {
    let metadata = match fs::symlink_metadata(output) {
        Ok(metadata) => metadata,
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => return Ok(()),
        Err(error) => return Err(format!("cannot inspect solver output: {error}")),
    };
    if !metadata.is_dir() || metadata.file_type().is_symlink() {
        return Err("companion output must be its own ordinary directory".into());
    }
    let entries = fs::read_dir(output).map_err(|error| format!("cannot inspect solver output: {error}"))?;
    let mut total = 0_u64;
    for (index, entry) in entries.enumerate() {
        if index >= MAX_ARTIFACTS {
            return Err("companion produced more than 128 files".into());
        }
        let entry = entry.map_err(|error| format!("cannot inspect companion artifact: {error}"))?;
        let metadata = match entry.metadata() {
            Ok(metadata) => metadata,
            Err(error) if error.kind() == std::io::ErrorKind::NotFound => continue,
            Err(error) => return Err(format!("cannot inspect companion artifact: {error}")),
        };
        // read_evidence rejects links which leave the result directory. Never walk a subtree.
        if metadata.is_dir() {
            return Err("companion output contains an unsupported artifact directory".into());
        }
        total = total.saturating_add(metadata.len());
        if total > MAX_ARTIFACT_BYTES as u64 {
            return Err("companion result exceeds the 16 MiB output limit".into());
        }
    }
    Ok(())
}

struct WorkDirectory(PathBuf);

impl WorkDirectory {
    fn create() -> Result<Self, String> {
        let stamp = SystemTime::now().duration_since(UNIX_EPOCH).map_err(|error| format!("cannot name solver task: {error}"))?.as_nanos();
        for _ in 0..16 {
            let serial = NEXT_DIRECTORY.fetch_add(1, Ordering::Relaxed);
            let path = std::env::temp_dir().join(format!("solidcraft-multiphysics-{}-{stamp}-{serial}", std::process::id()));
            let mut builder = fs::DirBuilder::new();
            builder.recursive(false);
            #[cfg(unix)]
            {
                use std::os::unix::fs::DirBuilderExt as _;
                builder.mode(0o700);
            }
            match builder.create(&path) {
                Ok(()) => return Ok(Self(path)),
                Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(error) => return Err(format!("cannot create private solver task: {error}")),
            }
        }
        Err("cannot allocate a unique solver task directory".into())
    }
}

impl Drop for WorkDirectory {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn ordinary_relative(name: &str) -> bool {
    !name.is_empty()
        && name.len() <= 240
        && !name.contains(['\\', ':', '\0'])
        && name.split('/').all(|part| !part.is_empty() && part != "." && part != "..")
        && Path::new(name).components().all(|component| matches!(component, Component::Normal(_)))
}

fn read_file(root: &Path, name: &str, limit: usize) -> Result<String, String> {
    if !ordinary_relative(name) {
        return Err(format!("companion artifact path is not a portable relative path: {name}"));
    }
    let path = root.join(name).canonicalize().map_err(|error| format!("cannot resolve artifact {name}: {error}"))?;
    if !path.starts_with(root) {
        return Err(format!("companion artifact leaves its task directory: {name}"));
    }
    let metadata = fs::metadata(&path).map_err(|error| format!("cannot inspect artifact {name}: {error}"))?;
    if !metadata.is_file() || metadata.len() > limit as u64 {
        return Err(format!("companion artifact is not a bounded regular file: {name}"));
    }
    let mut bytes = Vec::new();
    File::open(&path)
        .and_then(|file| file.take(limit as u64 + 1).read_to_end(&mut bytes))
        .map_err(|error| format!("cannot read artifact {name}: {error}"))?;
    if bytes.len() > limit {
        return Err(format!("companion artifact grew beyond its byte limit: {name}"));
    }
    String::from_utf8(bytes).map_err(|error| format!("companion artifact is not UTF-8 text ({name}): {error}"))
}

fn read_evidence(output: &Path, request: &FrozenRun) -> Result<RunEvidence, String> {
    let root = output.canonicalize().map_err(|error| format!("companion produced no results directory: {error}"))?;
    // The directory is freshly allocated by this host; a solver may not replace it with a link.
    if fs::symlink_metadata(output).map_err(|error| error.to_string())?.file_type().is_symlink() {
        return Err("companion results directory is a symbolic link".into());
    }
    let text = read_file(&root, "manifest.json", MAX_MANIFEST_BYTES)?;
    let manifest: Value = serde_json::from_str(&text).map_err(|error| format!("invalid companion manifest: {error}"))?;
    // Use the same capability/version admission for live execution and retained evidence.
    // A legacy executable must not satisfy an obstacle case merely by exiting successfully.
    validate_producer(&manifest, &request.study.case).map_err(|error| format!("unsupported companion: {error}"))?;
    let names = manifest.get("files").and_then(Value::as_array).ok_or("companion manifest has no artifact list")?;
    if names.is_empty() || names.len() > MAX_ARTIFACTS {
        return Err("companion artifact count is outside 1..128".into());
    }
    let mut seen = BTreeSet::new();
    let mut artifacts = Vec::new();
    let mut remaining = MAX_ARTIFACT_BYTES;
    for value in names {
        let name = value.as_str().ok_or("companion artifact name is not a string")?;
        validate_artifact_name(name).map_err(|error| format!("invalid relative path for companion artifact: {error}"))?;
        if !seen.insert(name) {
            return Err("companion artifact names repeat".into());
        }
        let artifact_text = if name == "manifest.json" { text.clone() } else { read_file(&root, name, remaining.min(8 << 20))? };
        if artifact_text.len() > remaining {
            return Err("companion result exceeds 16 MiB".into());
        }
        remaining -= artifact_text.len();
        artifacts.push(Artifact { name: name.to_string(), text: artifact_text });
    }
    let evidence = RunEvidence {
        id: request.id.clone(),
        study_revision: request.study.revision,
        case_hash: request.case_hash.clone(),
        input_case: request.study.case.clone(),
        manifest,
        artifacts,
    };
    validate_evidence(&request.study, &evidence).map_err(|error| format!("companion evidence was refused: {error}"))?;
    Ok(evidence)
}

#[cfg(test)]
mod benchmarks;
#[cfg(test)]
mod example_cases;
#[cfg(test)]
mod tests;

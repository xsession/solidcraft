//! Session-owned numerical work; saved authoring and immutable retained evidence are separate.
use crate::{EngineError, Result, Session};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use solidcraft_multiphysics::{RunEvidence, Study, case_hash, preflight, validate_evidence};
use std::sync::Arc;

const MAX_JOBS: usize = 8;
const MAX_LIVE: usize = 2;

#[derive(Clone)]
pub struct FrozenRun {
    pub id: String,
    pub study: Study,
    pub case_hash: String,
}
pub enum Outcome {
    Completed(RunEvidence),
    Failed(String),
    Cancelled,
}
pub trait Host: Send + Sync {
    fn start(&self, request: FrozenRun) -> std::result::Result<Box<dyn Job>, String>;
    /// Work through a folder of cases (`cfd-solve batch`) beside the app; it goes on when the app
    /// is closed, and stops when a file `stop` appears in the folder.
    fn start_batch(&self, _folder: &std::path::Path) -> std::result::Result<(), String> {
        Err("this solver host runs no batches".into())
    }
}
pub trait Job: Send + Sync {
    fn poll(&mut self) -> Option<Outcome>;
    fn cancel(&mut self);
    /// How far the running solver has come, when it says.
    fn progress(&self) -> Option<JobProgress> {
        None
    }
}

/// How far a running solve has come: the step it is on, how many steps it takes at most, and
/// its goals' latest values. A solver with goals may finish early, when they settle.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct JobProgress {
    pub step: u64,
    pub steps: u64,
    #[serde(default)]
    pub goals: Vec<GoalProgress>,
}

/// One goal's latest value in a running solve.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct GoalProgress {
    pub name: String,
    pub value: Option<f64>,
    #[serde(default)]
    pub unit: String,
    #[serde(default)]
    pub converged: bool,
}

#[derive(Clone, Debug, Serialize, Deserialize, JsonSchema)]
pub struct JobSnapshot {
    pub id: String,
    pub study_id: String,
    pub study_revision: u64,
    pub case_hash: String,
    pub state: String,
    pub message: String,
    pub stale: bool,
    pub evidence: Option<Arc<RunEvidence>>,
    /// How far the solve has come while it runs; cleared when it ends.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub progress: Option<JobProgress>,
}
impl JobSnapshot {
    pub fn active(&self) -> bool {
        matches!(self.state.as_str(), "running" | "cancelling")
    }
}
struct Entry {
    snapshot: JobSnapshot,
    study: Study,
    session_uid: u64,
    document_id: String,
    handle: Option<Box<dyn Job>>,
}
impl Drop for Entry {
    fn drop(&mut self) {
        if let Some(handle) = self.handle.as_mut() {
            handle.cancel();
        }
    }
}
#[derive(Default)]
pub(crate) struct Jobs {
    host: Option<Arc<dyn Host>>,
    entries: Vec<Entry>,
    next_run: u64,
    pub(crate) next_study: u64,
    /// Each climate condition study's latest finished run in this session: its id and the small
    /// files a year summary reads, kept when the job history moves on (it holds 8 jobs, a
    /// climate up to 16).
    climate: std::collections::BTreeMap<String, (String, Vec<solidcraft_multiphysics::Artifact>)>,
}

/// The files of a run that a climate year summary reads.
pub const CLIMATE_FILES: [&str; 4] = ["manifest.json", "thermal_report.json", "dust_deposition.json", "dust_deposits.csv"];
impl Jobs {
    pub(crate) fn scratch(&self) -> Self {
        Self { host: self.host.clone(), ..Self::default() }
    }
}

impl Session {
    pub fn set_multiphysics_host(&mut self, host: Option<Arc<dyn Host>>) {
        self.cancel_multiphysics_jobs();
        self.multiphysics_jobs.host = host;
    }
    /// The program that runs this session's studies, to give a design opened beside it.
    pub fn multiphysics_host(&self) -> Option<Arc<dyn Host>> {
        self.multiphysics_jobs.host.clone()
    }
    pub fn multiphysics_host_available(&self) -> bool {
        self.multiphysics_jobs.host.is_some()
    }
    pub fn cancel_multiphysics_jobs(&mut self) {
        for entry in &mut self.multiphysics_jobs.entries {
            if let Some(job) = entry.handle.as_mut() {
                job.cancel();
                entry.snapshot.state = "cancelling".into();
                entry.snapshot.message = "Waiting for the numerical worker to stop".into();
            }
        }
    }
    pub fn poll_multiphysics_jobs(&mut self) {
        for entry in &mut self.multiphysics_jobs.entries {
            let Some(outcome) = entry.handle.as_mut().and_then(|job| job.poll()) else {
                if let Some(progress) = entry.handle.as_ref().and_then(|job| job.progress()) {
                    entry.snapshot.progress = Some(progress);
                }
                continue;
            };
            let cancelling = entry.snapshot.state == "cancelling";
            entry.handle = None;
            entry.snapshot.progress = None;
            match outcome {
                Outcome::Cancelled => {
                    entry.snapshot.state = "cancelled".into();
                    entry.snapshot.message = "The numerical worker stopped".into();
                }
                Outcome::Failed(message) => {
                    entry.snapshot.state = if cancelling { "cancelled" } else { "failed" }.into();
                    entry.snapshot.message = message.chars().take(4096).collect();
                }
                Outcome::Completed(_) if cancelling => {
                    entry.snapshot.state = "cancelled".into();
                    entry.snapshot.message = "Completion arrived after cancellation; result discarded".into();
                }
                Outcome::Completed(evidence) => {
                    let checked = if evidence.id != entry.snapshot.id {
                        Err("Worker returned another job identity".into())
                    } else {
                        validate_evidence(&entry.study, &evidence).map_err(|e| e.to_string())
                    };
                    match checked {
                        Err(message) => {
                            entry.snapshot.state = "failed".into();
                            entry.snapshot.message = message;
                        }
                        Ok(()) => {
                            entry.snapshot.state = "succeeded".into();
                            entry.snapshot.message = "Execution completed; inspect convergence and model assumptions".into();
                            if entry.study.model.as_ref().is_some_and(|m| m.condition.is_some()) {
                                let files = evidence.artifacts.iter().filter(|a| CLIMATE_FILES.contains(&a.name.as_str())).cloned().collect();
                                self.multiphysics_jobs.climate.insert(entry.study.id.clone(), (evidence.id.clone(), files));
                            }
                            entry.snapshot.evidence = Some(Arc::new(evidence));
                        }
                    }
                }
            }
        }
    }
    /// Climate condition studies' finished runs in this session (study id → run id and the files
    /// a year summary reads).
    pub fn multiphysics_climate_runs(&self) -> &std::collections::BTreeMap<String, (String, Vec<solidcraft_multiphysics::Artifact>)> {
        &self.multiphysics_jobs.climate
    }
    pub fn multiphysics_jobs(&self) -> Vec<JobSnapshot> {
        self.multiphysics_jobs
            .entries
            .iter()
            .map(|entry| {
                let mut snapshot = entry.snapshot.clone();
                snapshot.stale = entry.session_uid != self.uid
                    || entry.document_id != self.document_id
                    || self.doc.multiphysics.study(&entry.study.id).is_none_or(|study| {
                        study.revision != entry.study.revision || case_hash(&study.case).ok().as_ref() != Some(&snapshot.case_hash)
                    });
                snapshot
            })
            .collect()
    }
    pub(crate) fn start_multiphysics_run(&mut self, id: &str) -> Result<JobSnapshot> {
        if self.is_copy {
            return Err(EngineError::Other("Numerical work starts only in a live document session".into()));
        }
        self.poll_multiphysics_jobs();
        let mut study = self.doc.multiphysics.study(id).cloned().ok_or_else(|| EngineError::Other("Select an existing Multiphysics study".into()))?;
        let report = preflight(&study);
        if !report.errors.is_empty() {
            return Err(EngineError::Other(report.errors.join("; ")));
        }
        let host = self.multiphysics_jobs.host.clone().ok_or_else(|| {
            EngineError::Other(
                "Configure SOLIDCRAFT_CFD_SOLVE with a compatible cfd-solvers-rs companion; obstacle airflow requires 0.3.0 or later, fan curves and porous zones 0.4.0 or later, conjugate heat 0.5.0 or later, surface bodies, goals and natural convection 0.6.0 or later, and the circuit, device, battery, antenna, mechanics, particle, kinetic and coupled domain cases 0.7.0 or later, and thermal devices (contact resistance, two-resistor, heat pipes, thermoelectric coolers) with global, point and equation goals 0.8.0 or later, local mesh refinement 0.9.0 or later, transferred boundary conditions (zooming) 0.10.0 or later, rotating regions 0.11.0 or later, internal fans 0.12.0 or later, conditions on model faces inside the domain 0.13.0 or later, cut cells 0.14.0 or later, heat sources on model faces 0.15.0 or later, and global flow goals 0.16.0"
                    .into(),
            )
        })?;
        if self.multiphysics_jobs.entries.iter().filter(|entry| entry.snapshot.active()).count() >= MAX_LIVE
            || self.multiphysics_jobs.entries.iter().any(|entry| entry.snapshot.study_id == id && entry.snapshot.active())
        {
            return Err(EngineError::Other("Wait for the running study or cancel it; at most two numerical workers run at once".into()));
        }
        if self.multiphysics_jobs.entries.len() >= MAX_JOBS {
            if let Some(index) = self.multiphysics_jobs.entries.iter().position(|entry| !entry.snapshot.active()) {
                self.multiphysics_jobs.entries.remove(index);
            } else {
                return Err(EngineError::Other("Numerical job history is full".into()));
            }
        }
        // A name no run kept with the study has: a design opened again counts its runs from one
        // again, and a run named as a kept one could not be kept beside it.
        let mut next = self.multiphysics_jobs.next_run;
        let job_id = loop {
            next = next.checked_add(1).ok_or_else(|| EngineError::Other("Numerical run identities exhausted".into()))?;
            let candidate = format!("mp-{}-{next}", self.uid);
            if !study.runs.iter().any(|run| run.id == candidate) {
                break candidate;
            }
        };
        let hash = case_hash(&study.case).map_err(|e| EngineError::Other(e.to_string()))?;
        study.runs.clear();
        let handle = host.start(FrozenRun { id: job_id.clone(), study: study.clone(), case_hash: hash.clone() }).map_err(EngineError::Other)?;
        self.multiphysics_jobs.next_run = next;
        let snapshot = JobSnapshot {
            id: job_id,
            study_id: id.into(),
            study_revision: study.revision,
            case_hash: hash,
            state: "running".into(),
            message: "Numerical worker started".into(),
            stale: false,
            evidence: None,
            progress: None,
        };
        self.multiphysics_jobs.entries.push(Entry {
            snapshot: snapshot.clone(),
            study,
            session_uid: self.uid,
            document_id: self.document_id.clone(),
            handle: Some(handle),
        });
        Ok(snapshot)
    }
    pub(crate) fn cancel_multiphysics_run(&mut self, id: &str) -> Result<JobSnapshot> {
        self.poll_multiphysics_jobs();
        let entry = self
            .multiphysics_jobs
            .entries
            .iter_mut()
            .find(|entry| entry.snapshot.id == id)
            .ok_or_else(|| EngineError::Other("Numerical job not found in this document".into()))?;
        if let Some(job) = entry.handle.as_mut() {
            job.cancel();
            entry.snapshot.state = "cancelling".into();
            entry.snapshot.message = "Waiting for the numerical worker to stop".into();
        }
        Ok(entry.snapshot.clone())
    }
}
#[cfg(test)]
mod tests;

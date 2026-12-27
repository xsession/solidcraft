//! A blower study's folder: `plan.json` (its fans and runs), `cases/NAME.json`, `order.txt` and,
//! from `cfd-solve batch`, `runs/NAME/fan_report.json` and `batch.json`. The app, the command line
//! and scripts read and write the same files, so a study can be worked through on another computer.
use crate::{IoError, Result, safe_write};
pub use solidcraft_multiphysics::blower_study::{FieldLayer, RunState, RunStatus};
use solidcraft_multiphysics::blower_study::{MAX_RUNS, Matrix, Plan, Row, RunSettings};
use std::path::{Path, PathBuf};

const MAX_PLAN: usize = 8 << 20;
const MAX_REPORT: usize = 32 << 20;

fn invalid(error: impl ToString) -> IoError {
    IoError::Invalid(error.to_string())
}

fn text(path: &Path, max: usize) -> Result<String> {
    crate::vfs::read_to_string(&path.to_string_lossy(), max).map_err(invalid)
}

fn allowed(folder: &Path) -> Result<()> {
    crate::vfs::check(&folder.to_string_lossy()).map_err(invalid)?;
    if cfg!(target_arch = "wasm32") {
        return Err(invalid("A study's folder needs a native host"));
    }
    if folder.as_os_str().is_empty() {
        return Err(invalid("Choose the study's folder"));
    }
    Ok(())
}

/// Start a study in a new folder.
pub fn create(folder: &Path, plan: &Plan) -> Result<()> {
    allowed(folder)?;
    plan.check().map_err(invalid)?;
    std::fs::create_dir(folder).map_err(invalid)?;
    let made = std::fs::create_dir(folder.join("cases")).map_err(invalid).and_then(|()| write(folder, plan, &[]));
    if made.is_err() {
        let _ = std::fs::remove_dir_all(folder);
    }
    made
}

pub fn read(folder: &Path) -> Result<Plan> {
    allowed(folder)?;
    let plan: Plan = serde_json::from_str(&text(&folder.join("plan.json"), MAX_PLAN)?).map_err(|e| invalid(format!("plan.json: {e}")))?;
    plan.check().map_err(invalid)?;
    Ok(plan)
}

/// Write the plan and the cases of the runs named.
fn write(folder: &Path, plan: &Plan, names: &[String]) -> Result<()> {
    for run in plan.runs.iter().filter(|r| names.contains(&r.name)) {
        let case = serde_json::to_vec(&plan.case_of(run).map_err(invalid)?).map_err(invalid)?;
        safe_write::write_atomic(&folder.join("cases").join(format!("{}.json", run.name)), &case, false).map_err(invalid)?;
    }
    let order: String = plan.runs.iter().map(|r| format!("{}\n", r.name)).collect();
    safe_write::write_atomic(&folder.join("order.txt"), order.as_bytes(), false).map_err(invalid)?;
    safe_write::write_atomic(&folder.join("plan.json"), &serde_json::to_vec_pretty(plan).map_err(invalid)?, false).map_err(invalid)
}

/// Add a matrix of runs; a batch that is running takes them up by itself. Returns their names.
pub fn add(folder: &Path, matrix: &Matrix, settings: &RunSettings) -> Result<Vec<String>> {
    let mut plan = read(folder)?;
    let names = plan.add(matrix, settings).map_err(invalid)?;
    write(folder, &plan, &names)?;
    Ok(names)
}

/// Add a fan, or replace one that no run uses yet.
pub fn set_variant(folder: &Path, variant: solidcraft_multiphysics::blower::Variant) -> Result<Plan> {
    let mut plan = read(folder)?;
    match plan.variants.iter().position(|v| v.id == variant.id) {
        Some(_) if plan.runs.iter().any(|r| r.variant == variant.id) => {
            return Err(invalid(format!("the study already has runs of {}; give the changed fan an id of its own", variant.id)));
        }
        Some(at) => plan.variants[at] = variant,
        None => plan.variants.push(variant),
    }
    plan.check().map_err(invalid)?;
    write(folder, &plan, &[])?;
    Ok(plan)
}

fn report_of(folder: &Path, name: &str) -> PathBuf {
    folder.join("runs").join(name).join("fan_report.json")
}

/// Where every run of the plan stands.
pub fn status(folder: &Path, plan: &Plan) -> Vec<RunStatus> {
    plan.runs
        .iter()
        .take(MAX_RUNS)
        .map(|run| {
            let runs = folder.join("runs");
            let progress = || -> Option<f64> {
                let p: serde_json::Value = serde_json::from_str(&text(&runs.join(&run.name).join("progress.json"), 1 << 16).ok()?).ok()?;
                Some((p["step"].as_f64()? / p["steps"].as_f64()?).clamp(0.0, 1.0))
            };
            let mut message = String::new();
            let state = if report_of(folder, &run.name).is_file() {
                RunState::Done
            } else if let Ok(why) = text(&runs.join(format!("{}.failed", run.name)), 1 << 20) {
                message = why.trim().chars().rev().take(600).collect::<Vec<_>>().into_iter().rev().collect();
                RunState::Failed
            } else if runs.join(&run.name).is_dir() && running(folder) {
                RunState::Running
            } else {
                RunState::Waiting
            };
            let progress = match state {
                RunState::Done => 1.0,
                RunState::Running => progress().unwrap_or(0.0),
                _ => 0.0,
            };
            RunStatus { name: run.name.clone(), state, progress, message }
        })
        .collect()
}

/// Whether a batch works on the folder now: `batch.json` names a run and is, or the run's
/// progress is, fresh.
pub fn running(folder: &Path) -> bool {
    let Some(batch) = text(&folder.join("batch.json"), 1 << 20).ok().and_then(|t| serde_json::from_str::<serde_json::Value>(&t).ok()) else { return false };
    let Some(name) = batch["running"].as_str() else { return false };
    // On Linux the process itself says so.
    if cfg!(target_os = "linux") {
        return batch["process"].as_u64().is_some_and(|id| Path::new(&format!("/proc/{id}")).is_dir());
    }
    let fresh = |path: PathBuf| std::fs::metadata(path).and_then(|m| m.modified()).ok().and_then(|t| t.elapsed().ok()).is_some_and(|age| age.as_secs() < 600);
    fresh(folder.join("batch.json")) || fresh(folder.join("runs").join(name).join("progress.json"))
}

/// Ask a running batch to stop; it does within a second and the run it was on starts anew later.
pub fn stop(folder: &Path) -> Result<()> {
    read(folder)?;
    if !running(folder) {
        return Err(invalid("no batch is running in this study"));
    }
    safe_write::write_atomic(&folder.join("stop"), b"stop\n", false).map_err(invalid)
}

/// The finished run's report as the solver wrote it.
pub fn report(folder: &Path, name: &str) -> Result<serde_json::Value> {
    let plan = read(folder)?;
    let run = plan.runs.iter().find(|r| r.name == name).ok_or_else(|| invalid(format!("the study has no run called {name}")))?;
    serde_json::from_str(&text(&report_of(folder, &run.name), MAX_REPORT)?).map_err(invalid)
}

/// The rows of all finished runs, with the names of the runs they come from.
pub fn rows(folder: &Path, plan: &Plan) -> Result<Vec<(String, Row)>> {
    let mut out = Vec::new();
    for run in &plan.runs {
        let path = report_of(folder, &run.name);
        if path.is_file() {
            let row = plan.row_of(run, &text(&path, MAX_REPORT)?).map_err(|e| invalid(format!("{}: {e}", run.name)))?;
            out.push((run.name.clone(), row));
        }
    }
    Ok(out)
}

/// The layer of `fan_fields.vti` at a share `height` of the domain's height. `field` is one of the
/// file's, or `speed_m_per_s` for the length of its velocity.
pub fn field(folder: &Path, name: &str, field: &str, height: f64) -> Result<FieldLayer> {
    use std::io::BufRead as _;
    if !(0.0..=1.0).contains(&height) {
        return Err(invalid("the height is a share, 0 to 1"));
    }
    let plan = read(folder)?;
    let run = plan.runs.iter().find(|r| r.name == name).ok_or_else(|| invalid(format!("the study has no run called {name}")))?;
    let path = folder.join("runs").join(&run.name).join("fan_fields.vti");
    let file = std::fs::File::open(&path).map_err(|_| invalid(format!("{name} was run without fields")))?;
    let (wanted, parts) = if field == "speed_m_per_s" { ("velocity", 3) } else { (field, 1) };
    let of = |line: &str, key: &str| line.split_once(&format!("{key}=\"")).and_then(|(_, rest)| rest.split_once('"')).map(|(v, _)| v.to_owned());
    let mut size = [0usize; 3];
    let mut cell_m = 0.0;
    // The array read now: 1 the field, 2 the bodies.
    let mut reading = 0;
    let mut seen = 0usize;
    let mut out: Vec<Option<f32>> = Vec::new();
    let mut solid: Vec<bool> = Vec::new();
    let mut sum = 0.0f32;
    // Read by the line: the file is far larger than the layer.
    for line in std::io::BufReader::new(file).lines() {
        let line = line.map_err(invalid)?;
        if line.starts_with('<') {
            if let Some(extent) = of(&line, "WholeExtent") {
                let v: Vec<usize> = extent.split_whitespace().filter_map(|v| v.parse().ok()).collect();
                if let [0, x, 0, y, 0, z] = v[..] {
                    size = [x, y, z];
                }
                cell_m = of(&line, "Spacing").and_then(|s| s.split_whitespace().next().and_then(|v| v.parse().ok())).unwrap_or(0.0);
                if size.iter().any(|n| *n == 0 || *n > 4096) {
                    return Err(invalid("the field file has no sensible size"));
                }
            }
            reading = match of(&line, "Name") {
                Some(n) if n == wanted => 1,
                Some(n) if n == "vtkGhostType" => 2,
                _ => 0,
            };
            seen = 0;
            continue;
        }
        if reading == 0 {
            continue;
        }
        let layer = size[0] * size[1];
        let k = ((height * size[2] as f64) as usize).min(size[2].saturating_sub(1));
        let parts = if reading == 1 { parts } else { 1 };
        let (from, to) = (k * layer * parts, (k + 1) * layer * parts);
        for word in line.split_ascii_whitespace() {
            if (from..to).contains(&seen) {
                if reading == 2 {
                    solid.push(word != "0");
                } else {
                    let v: f32 = word.parse().map_err(invalid)?;
                    if parts == 1 {
                        out.push(Some(v));
                    } else {
                        sum += v * v;
                        if seen % parts == parts - 1 {
                            out.push(Some(sum.sqrt()));
                            sum = 0.0;
                        }
                    }
                }
            }
            seen += 1;
        }
    }
    if out.is_empty() || out.len() != size[0] * size[1] {
        return Err(invalid(format!("the run's fields have no {field}")));
    }
    for (v, solid) in out.iter_mut().zip(solid) {
        if solid {
            *v = None;
        }
    }
    Ok(FieldLayer { across: size[0], up: size[1], cell_m, values: out })
}

#[cfg(test)]
mod tests {
    use super::*;
    use solidcraft_multiphysics::blower::{BlowerDesign, variants};

    #[test]
    fn a_study_is_a_folder_that_grows() {
        let folder = std::env::temp_dir().join(format!("solidcraft-blower-study-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&folder);
        create(&folder, &Plan::new("Test", variants(&BlowerDesign::default())).unwrap()).unwrap();
        assert!(create(&folder, &Plan::new("Test", variants(&BlowerDesign::default())).unwrap()).is_err(), "a folder that is there stays as it is");
        let quick = RunSettings { noise: false, ..Default::default() };
        let one = Matrix { variants: vec!["baseline".into()], ..Matrix::blockages() };
        assert_eq!(add(&folder, &one, &quick).unwrap().len(), 16);
        assert!(add(&folder, &one, &quick).unwrap().is_empty());
        let plan = read(&folder).unwrap();
        assert_eq!(std::fs::read_dir(folder.join("cases")).unwrap().count(), 16);
        assert!(status(&folder, &plan).iter().all(|s| s.state == RunState::Waiting));
        assert!(!running(&folder) && stop(&folder).is_err());
        // A fan with runs keeps its shape.
        assert!(set_variant(&folder, plan.variants[0].clone()).is_err());
        let mut own = plan.variants[1].clone();
        own.id = "mine".into();
        assert_eq!(set_variant(&folder, own).unwrap().variants.len(), plan.variants.len() + 1);
        // A finished run.
        let run = folder.join("runs").join(&plan.runs[0].name);
        std::fs::create_dir_all(&run).unwrap();
        std::fs::write(
            run.join("fan_report.json"),
            r#"{"planes":[{"name":"outlet","static_pressure_pa":20.0},{"name":"upper inlet","flow_m3_per_s":0.001},{"name":"lower inlet","flow_m3_per_s":0.0005}],"rotor":{"torque_n_m":0.0005,"shaft_power_w":0.2}}"#,
        )
        .unwrap();
        let rows = rows(&folder, &plan).unwrap();
        assert_eq!(rows.len(), 1);
        assert!((rows[0].1.flow_m3_per_h.unwrap() - 5.4).abs() < 1e-9 && (rows[0].1.efficiency_percent.unwrap() - 15.0).abs() < 1e-9);
        assert_eq!(status(&folder, &plan)[0].state, RunState::Done);
        assert!(report(&folder, "../plan").is_err());
        let name = &plan.runs[0].name;
        assert!(field(&folder, name, "pressure_pa", 0.5).is_err(), "no fields were written");
        std::fs::write(
            run.join("fan_fields.vti"),
            "<?xml version=\"1.0\"?>\n<VTKFile type=\"ImageData\">\n<ImageData WholeExtent=\"0 2 0 1 0 2\" Origin=\"0 0 0\" Spacing=\"5e-4 5e-4 5e-4\">\n<Piece Extent=\"0 2 0 1 0 2\">\n<CellData>\n<DataArray type=\"Float32\" Name=\"velocity\" NumberOfComponents=\"3\" format=\"ascii\">\n0 0 0\n1 0 0\n3 4 0\n0 0 2\n</DataArray>\n<DataArray type=\"Float32\" Name=\"pressure_pa\" format=\"ascii\">\n1 2 3 4\n</DataArray>\n<DataArray type=\"UInt8\" Name=\"vtkGhostType\" format=\"ascii\">\n0 0 0 32\n</DataArray>\n</CellData>\n",
        )
        .unwrap();
        let top = field(&folder, name, "speed_m_per_s", 1.0).unwrap();
        assert_eq!((top.across, top.up, top.cell_m, top.values), (2, 1, 5e-4, vec![Some(5.0), None]));
        assert_eq!(field(&folder, name, "pressure_pa", 0.0).unwrap().values, [Some(1.0), Some(2.0)]);
        assert!(field(&folder, name, "smell", 0.0).is_err());
        std::fs::remove_dir_all(&folder).unwrap();
    }
}

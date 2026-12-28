//! The blower model for other programs: one JSON request on standard input, one JSON answer on
//! standard output, `{"error": "…"}` when something is wrong. Lengths in mm.
//!
//! * `{"do": "start", "design"?: {…}}`: the design with its defaults, and each quietening change;
//! * `{"do": "look", "design": {…}, "run"?: {…}, "mesh"?: true}`: is it a fan, its size, balance and
//!   stress, how many cells its details get, how long the run takes, and its surfaces;
//!   with `"outline": true` the lines its layers are made of;
//! * `{"do": "change", "base": {…}, "changes": [{field: value, …}, …], "run"?: {…}}`: the base with each
//!   set of changes, its housing kept as wide as it was, and what `look` says of it;
//! * `{"do": "plan", "folder": DIR, "name": …, "variants": […], "runs": [{variant, blockage?, run?}]}`:
//!   writes the plan, the cases and their order for `cfd-solve batch DIR`;
//! * `{"do": "rows", "folder": DIR}`: the finished runs of such a folder as rows;
//! * `{"do": "report", "folder": DIR, "out": FILE}`: the study's report as a web page;
//! * `{"do": "export", "design": {…}, "stl"?: FILE, "script"?: FILE}`: for printing, or for CAD.
use std::io::Read;
use std::path::Path;

use serde_json::{Value, json};
use solidcraft_multiphysics::blower::{self, Blockage, BlowerDesign, Variant};
use solidcraft_multiphysics::blower_report::{self, Finished};
use solidcraft_multiphysics::blower_study::{self as study, Plan, PlannedRun, RunSettings};

type Answer = Result<Value, Box<dyn std::error::Error>>;
/// g/cm³ and Pa: a filled plastic impeller against the pressure of a blower this size.
const PLASTIC: f64 = 1.3;
const PRESSURE: f64 = 125.0;

fn part<T: serde::de::DeserializeOwned + Default>(ask: &Value, key: &str) -> Result<T, Box<dyn std::error::Error>> {
    if ask[key].is_null() { Ok(T::default()) } else { serde_json::from_value(ask[key].clone()).map_err(|e| format!("{key}: {e}").into()) }
}

fn text<'a>(ask: &'a Value, key: &str) -> Result<&'a str, Box<dyn std::error::Error>> {
    ask[key].as_str().ok_or_else(|| format!("give {key}").into())
}

fn change(ask: &Value) -> Answer {
    let base: BlowerDesign = part(ask, "base")?;
    base.check()?;
    let mut out = Vec::new();
    for changes in ask["changes"].as_array().into_iter().flatten() {
        let mut fields = serde_json::to_value(&base)?;
        for (key, value) in changes.as_object().into_iter().flatten() {
            fields[key] = value.clone();
        }
        let mut design: BlowerDesign = serde_json::from_value(fields)?;
        // Only a tongue that stands elsewhere; an angle that was asked for stays.
        if design.tongue_gap != base.tongue_gap || design.tongue_radius != base.tongue_radius {
            blower::keep_width(&base, &mut design);
        }
        let mut one = look(&json!({"design": design, "run": ask["run"]}))?;
        one["design"] = serde_json::to_value(&design)?;
        out.push(one);
    }
    Ok(json!({"designs": out}))
}

fn look(ask: &Value) -> Answer {
    let design: BlowerDesign = part(ask, "design")?;
    let run: RunSettings = part(ask, "run")?;
    let blockage: Blockage = part(ask, "blockage")?;
    if let Err(e) = design.check() {
        return Ok(json!({"problem": e.to_string()}));
    }
    let (shake, mass, _) = design.balance(PLASTIC);
    let (inlet, outlet) = design.open_areas();
    let details: Vec<Value> = study::details(&design).iter().map(|(what, mm)| json!({"what": what, "mm": mm, "cells": mm / run.cell_mm})).collect();
    let mut out = json!({
        "problem": null, "design": design, "outer_mm": design.outer_size(), "inlet_mm2": inlet, "outlet_mm2": outlet,
        "imbalance_g_mm": shake, "mass_g": mass, "blade_stress_mpa": design.blade_stress(run.rpm, PLASTIC, PRESSURE),
        "details": details, "cell_updates": study::work(&design, &run),
        "blade_passing_hz": run.rpm / 60.0 * design.blades as f64,
    });
    let short = |p: &[f64; 2]| p.map(|x| (x * 1e3).round() / 1e3);
    if ask["outline"] == true {
        let mut prisms = design.impeller();
        prisms.extend(design.housing());
        prisms.extend(design.plates(&blockage)?);
        let line = |l: &[[f64; 2]]| l.iter().map(short).collect::<Vec<_>>();
        out["layers"] = prisms
            .iter()
            .map(|p| json!({"name": p.name, "part": p.part, "z": [p.z.0, p.z.1], "left": line(&p.left), "right": line(&p.right), "closed": p.closed}))
            .collect();
    }
    if ask["mesh"] == true {
        let mut prisms = design.impeller();
        prisms.extend(design.housing());
        prisms.extend(design.plates(&blockage)?);
        let mut bodies = Vec::new();
        for s in blower::surfaces(&prisms) {
            let part = prisms.iter().find(|p| p.name == s.name).map(|p| p.part);
            bodies.push(json!({"name": s.name, "part": part, "vertices": s.vertices.iter().map(|v| v.map(|x| (x * 1e3).round() / 1e3)).collect::<Vec<_>>(), "triangles": s.triangles}));
        }
        out["bodies"] = Value::Array(bodies);
    }
    Ok(out)
}

fn plan(ask: &Value) -> Answer {
    let folder = Path::new(text(ask, "folder")?);
    let variants: Vec<Variant> = part(ask, "variants")?;
    let mut plan = Plan::new(ask["name"].as_str().unwrap_or("Fan study"), variants)?;
    for wanted in ask["runs"].as_array().into_iter().flatten() {
        let settings: RunSettings = part(wanted, "run")?;
        let blockage: Blockage = part(wanted, "blockage")?;
        let matrix = study::Matrix {
            variants: vec![text(wanted, "variant")?.to_owned()],
            inlet: vec![blockage.inlet],
            outlet: vec![blockage.outlet],
            patterns: vec![blockage.pattern],
            rpm: vec![settings.rpm],
            fin_loss: vec![settings.fin_loss],
        };
        plan.add(&matrix, &settings)?;
    }
    std::fs::create_dir_all(folder.join("cases"))?;
    for run in &plan.runs {
        let to = folder.join("cases").join(format!("{}.json", run.name));
        let case = serde_json::to_vec(&plan.case_of(run)?)?;
        // An unchanged case keeps its time, so that a batch does not take its run for an old one.
        if std::fs::read(&to).ok().as_deref() != Some(&case) {
            std::fs::write(&to, case)?;
        }
    }
    std::fs::write(folder.join("plan.json"), serde_json::to_vec_pretty(&plan)?)?;
    std::fs::write(folder.join("order.txt"), plan.runs.iter().map(|r| format!("{}\n", r.name)).collect::<String>())?;
    let work = plan
        .runs
        .iter()
        .map(|r| Ok(json!({"name": r.name, "variant": r.variant, "noise": r.settings.noise, "cell_updates": plan.work(r)?})))
        .collect::<Result<Vec<_>, Box<dyn std::error::Error>>>()?;
    Ok(json!({"runs": work}))
}

fn finished(ask: &Value) -> Result<(Plan, Vec<(PlannedRun, Finished)>), Box<dyn std::error::Error>> {
    let folder = Path::new(text(ask, "folder")?);
    let plan: Plan = serde_json::from_slice(&std::fs::read(folder.join("plan.json"))?)?;
    plan.check()?;
    let mut out = Vec::new();
    for run in &plan.runs {
        let Ok(report) = std::fs::read_to_string(folder.join("runs").join(&run.name).join("fan_report.json")) else { continue };
        out.push((run.clone(), Finished { name: run.name.clone(), row: plan.row_of(run, &report)?, report: serde_json::from_str(&report)? }));
    }
    Ok((plan, out))
}

fn answer(ask: &Value) -> Answer {
    match text(ask, "do")? {
        "start" => {
            let design: BlowerDesign = part(ask, "design")?;
            design.check()?;
            Ok(json!({"design": design, "variants": blower::variants(&design), "run": RunSettings::default()}))
        }
        "look" => look(ask),
        "change" => change(ask),
        "plan" => plan(ask),
        "rows" => {
            let (_, runs) = finished(ask)?;
            let rows: Vec<Value> = runs
                .iter()
                .map(|(run, f)| {
                    json!({"name": run.name, "noise": run.settings.noise, "row": f.row, "bands": blower_report::bands(&f.report, "user"),
                        "spectrum": blower_report::spectrum(&f.report, "user")})
                })
                .collect();
            Ok(json!({"rows": rows}))
        }
        "report" => {
            let (plan, runs) = finished(ask)?;
            let runs: Vec<Finished> = runs.into_iter().map(|(_, f)| f).collect();
            let page = blower_report::html(&blower_report::report(&plan, &runs, ask["noise_exponent"].as_f64().unwrap_or(50.0)));
            std::fs::write(text(ask, "out")?, page)?;
            Ok(json!({"runs": runs.len()}))
        }
        "export" => {
            let design: BlowerDesign = part(ask, "design")?;
            design.check()?;
            if let Some(to) = ask["stl"].as_str() {
                let mut prisms = design.impeller();
                prisms.extend(design.housing());
                std::fs::write(to, blower::stl(&prisms))?;
            }
            if let Some(to) = ask["script"].as_str() {
                std::fs::write(to, serde_json::to_vec_pretty(&blower::design_script(&design, &Blockage::default())?)?)?;
            }
            Ok(json!({}))
        }
        other => Err(format!("do is not {other:?}").into()),
    }
}

fn main() {
    let mut given = String::new();
    let result = std::io::stdin()
        .read_to_string(&mut given)
        .map_err(Into::into)
        .and_then(|_| serde_json::from_str::<Value>(&given).map_err(Into::into))
        .and_then(|ask| answer(&ask));
    let failed = result.is_err();
    let out = result.unwrap_or_else(|e| json!({"error": e.to_string()}));
    println!("{out}");
    if failed {
        std::process::exit(1);
    }
}

//! Writes the solver case of one blower run: `blower_cases OUT.json '{"variant": "baseline",
//! "blockage": {…}, "run": {…}}'`, with `--geometry DIR` every variant's STL and CAD script, or
//! with `--study DIR` the study that `DIR/matrices.json` asks for, of the fan in `DIR/design.json`
//! if there is one (what it leaves out is the reference blower's).
use solidcraft_multiphysics::{blower, blower_study};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [out, what] = args.as_slice() else { return Err("give OUT.json and the run, or --geometry DIR".into()) };
    let own = std::path::Path::new(what).join("design.json");
    let base: blower::BlowerDesign = if out.starts_with("--") && own.exists() { serde_json::from_slice(&std::fs::read(own)?)? } else { Default::default() };
    let all = blower::variants(&base);
    if out == "--geometry" {
        for v in &all {
            let mut prisms = v.design.impeller();
            prisms.extend(v.design.housing());
            let to = std::path::Path::new(what);
            std::fs::write(to.join(format!("{}.stl", v.id)), blower::stl(&prisms))?;
            std::fs::write(to.join(format!("{}.cad.json", v.id)), serde_json::to_vec_pretty(&blower::design_script(&v.design, &blower::Blockage::default())?)?)?;
        }
        std::fs::write(std::path::Path::new(what).join("variants.json"), serde_json::to_vec_pretty(&all)?)?;
        return Ok(());
    }
    if out == "--study" {
        // DIR/matrices.json: [[matrix, settings], …] become DIR's plan and cases.
        let to = std::path::Path::new(what);
        let mut plan = blower_study::Plan::new(&std::fs::read_to_string(to.join("name.txt")).map_or_else(|_| "Laptop blower noise study".to_owned(), |t| t.trim().to_owned()), all)?;
        let wanted: Vec<(blower_study::Matrix, blower_study::RunSettings)> = serde_json::from_slice(&std::fs::read(to.join("matrices.json"))?)?;
        for (matrix, settings) in &wanted {
            plan.add(matrix, settings)?;
        }
        std::fs::create_dir_all(to.join("cases"))?;
        let mut work = 0.0;
        for run in &plan.runs {
            std::fs::write(to.join("cases").join(format!("{}.json", run.name)), serde_json::to_vec(&plan.case_of(run)?)?)?;
            work += plan.work(run)?;
            println!("{} {:.0} s at 2e9 updates/s, {:.1} h so far", run.name, plan.work(run)? / 2e9, work / 2e9 / 3600.0);
        }
        std::fs::write(to.join("order.txt"), plan.runs.iter().map(|r| format!("{}\n", r.name)).collect::<String>())?;
        std::fs::write(to.join("plan.json"), serde_json::to_vec_pretty(&plan)?)?;
        return Ok(());
    }
    let what: serde_json::Value = serde_json::from_str(what)?;
    let id = what["variant"].as_str().unwrap_or("baseline");
    let variant = all.iter().find(|v| v.id == id).ok_or("no such variant")?;
    let part = |name: &str| if what[name].is_null() { serde_json::json!({}) } else { what[name].clone() };
    let case = blower_study::case(&variant.design, &serde_json::from_value(part("blockage"))?, &serde_json::from_value(part("run"))?)?;
    std::fs::write(out, serde_json::to_vec(&case)?)?;
    Ok(())
}

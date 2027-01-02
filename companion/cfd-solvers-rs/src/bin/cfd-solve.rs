use cfd_solvers::{
    case::{Case, SOLVERS},
    Result, SolverError, UPSTREAM_REVISION,
};
use std::path::PathBuf;
const HELP:&str="cfd-solve — native Rust reference solver port\n\n  cfd-solve list [--json]\n  cfd-solve cards [--json [--speed]]   (graphics cards this build can run on; their speeds)\n  cfd-solve run CASE.json --out DIRECTORY\n  cfd-solve example NAME --out DIRECTORY\n  cfd-solve coverage [--json]\n  cfd-solve verify --out DIRECTORY   (offline self-checks)\n  cfd-solve suite DIRECTORY --out DIRECTORY   (every case file of a folder, with a report)\n  cfd-solve batch DIRECTORY   (a study's cases/*.json into runs/, one after another; goes on where it stopped)\n  cfd-solve --version\n\nExamples: poisson1d, poisson2d, poisson3d, scalar-mixed, heat2d,\n          lbm-taylor-green, maxwell1d, sod-weno, diffusion2d,\n          rf-tem, optics-lens, chemistry-batch, acoustic-kspace2d, acoustic-room,\n          light-curtain, detector-light-leak, ct-scintillator,\n          xray-tube-steering, contact-corrosion, disc-spectrum,\n          casing-modes,\n          poly-scalar, flow-channel, flow-electronics-enclosure,\n          flow-electronics-enclosure-fan, flow-electronics-enclosure-cht,\n          flow-electronics-enclosure-natural,\n          flow-cavity-simple, flow-cavity-pimple,\n          solid-heat, thermal-radiation, rans-sa, rans-kepsilon,\n          rans-sst-des, rans-reynolds-stress,\n          spice-rc-filter, tcad-pn-diode, battery-discharge, battery-pack,\n          wire-dipole, fdtd3d-cavity, edge-cavity, pdn-ir-drop,\n          galvanic-corrosion, elasticity-cantilever, bar-modes, j2-cyclic,\n          phase-field-bar, cosserat-cantilever, dem-settling, pic-two-stream,\n          flat-part-tooth, hairspring, mainspring-strip, pivot-shaft, flank-contact,\n          transport-depth-dose, bioheat-hotspot, joule-busbar, cahn-hilliard,\n          dg-advection, landau-damping, lennard-jones-md, photonic-waveguide,\n          thmc-column, power-network, multiphase-bubble-column,\n          multiphase-vof-stir, spray-evaporation\n\nOutput includes manifest.json and solver-specific VTU/PVD, CSV, S2P or JSON.\nA new output directory is required for each completed run.\nThis release does not yet provide full upstream solver/API/backend parity.\n";
fn example(name: &str) -> Option<&'static str> {
    Some(match name {
        "poisson1d" => include_str!("../../examples/poisson1d.json"),
        "poisson2d" => include_str!("../../examples/poisson2d.json"),
        "poisson3d" => include_str!("../../examples/poisson3d.json"),
        "scalar-mixed" => include_str!("../../examples/scalar-mixed.json"),
        "heat2d" => include_str!("../../examples/heat2d.json"),
        "lbm-taylor-green" => include_str!("../../examples/lbm-taylor-green.json"),
        "maxwell1d" => include_str!("../../examples/maxwell1d.json"),
        "sod-weno" => include_str!("../../examples/sod-weno.json"),
        "diffusion2d" => include_str!("../../examples/diffusion2d.json"),
        "rf-tem" => include_str!("../../examples/rf-tem.json"),
        "optics-lens" => include_str!("../../examples/optics-lens.json"),
        "chemistry-batch" => include_str!("../../examples/chemistry-batch.json"),
        "acoustic-kspace2d" => include_str!("../../examples/acoustic-kspace2d.json"),
        "acoustic-room" => include_str!("../../examples/acoustic-room.json"),
        "patch-antenna" => include_str!("../../examples/patch-antenna.json"),
        "light-curtain" => include_str!("../../examples/light-curtain.json"),
        "detector-light-leak" => include_str!("../../examples/detector-light-leak.json"),
        "ct-scintillator" => include_str!("../../examples/ct-scintillator.json"),
        "xray-tube-steering" => include_str!("../../examples/xray-tube-steering.json"),
        "contact-corrosion" => include_str!("../../examples/contact-corrosion.json"),
        "xray-anode-heat" => include_str!("../../examples/xray-anode-heat.json"),
        "disc-spectrum" => include_str!("../../examples/disc-spectrum.json"),
        "casing-modes" => include_str!("../../examples/casing-modes.json"),
        "poly-scalar" => include_str!("../../examples/poly-scalar.json"),
        "flow-channel" => include_str!("../../examples/flow-channel.json"),
        "flow-electronics-enclosure" => {
            include_str!("../../examples/flow-electronics-enclosure.json")
        }
        "flow-electronics-enclosure-fan" => {
            include_str!("../../examples/flow-electronics-enclosure-fan.json")
        }
        "flow-electronics-enclosure-cht" => {
            include_str!("../../examples/flow-electronics-enclosure-cht.json")
        }
        "flow-electronics-enclosure-natural" => {
            include_str!("../../examples/flow-electronics-enclosure-natural.json")
        }
        "flow-cavity-simple" => include_str!("../../examples/flow-cavity-simple.json"),
        "flow-cavity-pimple" => include_str!("../../examples/flow-cavity-pimple.json"),
        "solid-heat" => include_str!("../../examples/solid-heat.json"),
        "thermal-radiation" => include_str!("../../examples/thermal-radiation.json"),
        "rans-sa" => include_str!("../../examples/rans-sa.json"),
        "rans-kepsilon" => include_str!("../../examples/rans-kepsilon.json"),
        "rans-sst-des" => include_str!("../../examples/rans-sst-des.json"),
        "rans-reynolds-stress" => include_str!("../../examples/rans-reynolds-stress.json"),
        "spice-rc-filter" => include_str!("../../examples/spice-rc-filter.json"),
        "tcad-pn-diode" => include_str!("../../examples/tcad-pn-diode.json"),
        "battery-discharge" => include_str!("../../examples/battery-discharge.json"),
        "battery-pack" => include_str!("../../examples/battery-pack.json"),
        "wire-dipole" => include_str!("../../examples/wire-dipole.json"),
        "fdtd3d-cavity" => include_str!("../../examples/fdtd3d-cavity.json"),
        "edge-cavity" => include_str!("../../examples/edge-cavity.json"),
        "pdn-ir-drop" => include_str!("../../examples/pdn-ir-drop.json"),
        "galvanic-corrosion" => include_str!("../../examples/galvanic-corrosion.json"),
        "elasticity-cantilever" => include_str!("../../examples/elasticity-cantilever.json"),
        "bar-modes" => include_str!("../../examples/bar-modes.json"),
        "j2-cyclic" => include_str!("../../examples/j2-cyclic.json"),
        "phase-field-bar" => include_str!("../../examples/phase-field-bar.json"),
        "cosserat-cantilever" => include_str!("../../examples/cosserat-cantilever.json"),
        "flat-part-tooth" => include_str!("../../examples/flat-part-tooth.json"),
        "hairspring" => include_str!("../../examples/hairspring.json"),
        "mainspring-strip" => include_str!("../../examples/mainspring-strip.json"),
        "pivot-shaft" => include_str!("../../examples/pivot-shaft.json"),
        "flank-contact" => include_str!("../../examples/flank-contact.json"),
        "dem-settling" => include_str!("../../examples/dem-settling.json"),
        "pic-two-stream" => include_str!("../../examples/pic-two-stream.json"),
        "transport-depth-dose" => include_str!("../../examples/transport-depth-dose.json"),
        "bioheat-hotspot" => include_str!("../../examples/bioheat-hotspot.json"),
        "joule-busbar" => include_str!("../../examples/joule-busbar.json"),
        "cahn-hilliard" => include_str!("../../examples/cahn-hilliard.json"),
        "dg-advection" => include_str!("../../examples/dg-advection.json"),
        "landau-damping" => include_str!("../../examples/landau-damping.json"),
        "lennard-jones-md" => include_str!("../../examples/lennard-jones-md.json"),
        "photonic-waveguide" => include_str!("../../examples/photonic-waveguide.json"),
        "thmc-column" => include_str!("../../examples/thmc-column.json"),
        "power-network" => include_str!("../../examples/power-network.json"),
        "multiphase-bubble-column" => include_str!("../../examples/multiphase-bubble-column.json"),
        "multiphase-vof-stir" => include_str!("../../examples/multiphase-vof-stir.json"),
        "spray-evaporation" => include_str!("../../examples/spray-evaporation.json"),
        _ => return None,
    })
}
/// The most memory a process has held so far (kB), where the system tells (Linux).
fn peak_memory_kb(process: u32) -> Option<u64> {
    let status = std::fs::read_to_string(format!("/proc/{process}/status")).ok()?;
    let line = status.lines().find(|line| line.starts_with("VmHWM:"))?;
    line.split_whitespace().nth(1)?.parse().ok()
}

/// Runs every case file of a folder, each in a process of its own (so one that fails, or runs
/// out of memory, does not end the others) and into a folder of its own under `out`, and writes
/// `suite_report.json`: per case its solver, where it ran, whether it finished, how long it
/// took and the most memory it held.
fn suite(cases: &std::path::Path, out: &std::path::Path) -> Result<()> {
    let mut files: Vec<PathBuf> = std::fs::read_dir(cases)?
        .filter_map(|entry| entry.ok().map(|e| e.path()))
        .filter(|path| path.extension().is_some_and(|e| e == "json"))
        .collect();
    files.sort();
    if files.is_empty() {
        return Err(SolverError::InvalidInput(format!("no case files (*.json) in {}", cases.display())));
    }
    if out.join("suite_report.json").exists() {
        return Err(SolverError::InvalidInput("output folder contains a previous suite; choose a new folder".into()));
    }
    std::fs::create_dir_all(out)?;
    let program = std::env::current_exe()?;
    let begun = std::time::Instant::now();
    let mut rows = Vec::new();
    let mut failed = 0;
    for file in &files {
        let name = file.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
        let folder = out.join(&name);
        let log = std::fs::File::create(out.join(format!("{name}.log")))?;
        let clock = std::time::Instant::now();
        let mut child = std::process::Command::new(&program)
            .arg("run")
            .arg(file)
            .arg("--out")
            .arg(&folder)
            .stdout(std::process::Stdio::null())
            .stderr(log)
            .spawn()?;
        let mut peak_kb = 0;
        let status = loop {
            if let Some(kb) = peak_memory_kb(child.id()) {
                peak_kb = peak_kb.max(kb);
            }
            if let Some(status) = child.try_wait()? {
                break status;
            }
            std::thread::sleep(std::time::Duration::from_millis(50));
        };
        let seconds = clock.elapsed().as_secs_f64();
        let manifest: Option<serde_json::Value> =
            std::fs::read_to_string(folder.join("manifest.json")).ok().and_then(|text| serde_json::from_str(&text).ok());
        let completed = status.success() && manifest.as_ref().is_some_and(|m| m["execution_completed"] == true);
        let said = std::fs::read_to_string(out.join(format!("{name}.log"))).unwrap_or_default();
        let error = said.lines().rev().find(|line| !line.trim().is_empty()).unwrap_or("").to_string();
        if !completed {
            failed += 1;
        }
        let field = |key: &str| manifest.as_ref().and_then(|m| m[key].as_str()).unwrap_or("").to_string();
        println!(
            "{} {name}: {} on {}, {seconds:.1} s, {} MB",
            if completed { "PASS" } else { "FAIL" },
            field("solver"),
            field("backend"),
            peak_kb / 1024
        );
        if !completed {
            println!("     {error}");
        }
        rows.push(serde_json::json!({
            "case": name,
            "solver": field("solver"),
            "backend": field("backend"),
            "completed": completed,
            "seconds": seconds,
            "peak_memory_mb": peak_kb as f64 / 1024.0,
            "files": manifest.as_ref().and_then(|m| m["files"].as_array().map(Vec::len)).unwrap_or(0),
            "metrics": manifest.as_ref().map_or(serde_json::Value::Null, |m| m["metrics"].clone()),
            "error": if completed { serde_json::Value::Null } else { error.into() },
        }));
    }
    let report = serde_json::json!({
        "schema": "cfd-solvers-rs/suite/1",
        "cases": rows.len(),
        "failed": failed,
        "seconds": begun.elapsed().as_secs_f64(),
        "runs": rows,
    });
    std::fs::write(out.join("suite_report.json"), serde_json::to_vec_pretty(&report)?)?;
    println!("{} of {} cases finished in {:.0} s; see suite_report.json", files.len() - failed, files.len(), begun.elapsed().as_secs_f64());
    if failed > 0 {
        return Err(SolverError::NumericalFailure(format!("{failed} of the suite's cases did not finish")));
    }
    Ok(())
}

/// Works through a study's folder: every `cases/NAME.json`, in the order of `order.txt` (a name a
/// line; the others after them by name), into `runs/NAME`. A finished run stays as it is, one cut
/// short begins anew, and one that failed is left with its message in `runs/NAME.failed` until
/// that file is removed. New cases may be put in while it goes on. A file `stop` in the folder
/// ends the batch, at once and with the run it is on. `batch.json` says how far it is.
fn batch(folder: &std::path::Path) -> Result<()> {
    let (cases, runs) = (folder.join("cases"), folder.join("runs"));
    std::fs::create_dir_all(&runs)?;
    let stop = folder.join("stop");
    let _ = std::fs::remove_file(&stop);
    let program = std::env::current_exe()?;
    let finished = |name: &str| {
        std::fs::read_to_string(runs.join(name).join("manifest.json"))
            .ok()
            .and_then(|text| serde_json::from_str::<serde_json::Value>(&text).ok())
            .is_some_and(|m| m["execution_completed"] == true)
    };
    let failed = |name: &str| runs.join(format!("{name}.failed"));
    let mut spent = 0.0;
    let mut ran = 0;
    loop {
        let mut names: Vec<String> = std::fs::read_dir(&cases)?
            .filter_map(|entry| entry.ok().map(|e| e.path()))
            .filter(|path| path.extension().is_some_and(|e| e == "json"))
            .filter_map(|path| path.file_stem().map(|s| s.to_string_lossy().into_owned()))
            .collect();
        let order: Vec<String> = std::fs::read_to_string(folder.join("order.txt")).unwrap_or_default().lines().map(|l| l.trim().to_owned()).collect();
        names.sort_by_key(|name| (order.iter().position(|o| o == name).unwrap_or(usize::MAX), name.clone()));
        let done = names.iter().filter(|n| finished(n)).count();
        let wrong = names.iter().filter(|n| failed(n).exists()).count();
        let next = names.iter().find(|n| !finished(n) && !failed(n).exists()).cloned();
        let state = |running: Option<&str>| {
            let mean = if ran > 0 { spent / f64::from(ran) } else { 0.0 };
            serde_json::json!({
                "schema": "cfd-solvers-rs/batch/1", "cases": names.len(), "done": done, "failed": wrong, "running": running,
                "process": std::process::id(), "seconds_per_case": mean, "seconds_left": mean * (names.len() - done - wrong) as f64,
            })
        };
        std::fs::write(folder.join("batch.json"), serde_json::to_vec_pretty(&state(next.as_deref()))?)?;
        let Some(name) = next else {
            println!("{done} of {} cases done, {wrong} failed", names.len());
            return Ok(());
        };
        let out = runs.join(&name);
        // Only a run cut short is here: a finished one was passed over.
        if out.exists() {
            std::fs::remove_dir_all(&out)?;
        }
        let log = runs.join(format!("{name}.log"));
        let clock = std::time::Instant::now();
        let mut child = std::process::Command::new(&program)
            .arg("run")
            .arg(cases.join(format!("{name}.json")))
            .arg("--out")
            .arg(&out)
            .stdout(std::process::Stdio::null())
            .stderr(std::fs::File::create(&log)?)
            .spawn()?;
        let status = loop {
            if stop.exists() {
                let _ = child.kill();
                let _ = child.wait();
                let _ = std::fs::remove_file(&stop);
                std::fs::write(folder.join("batch.json"), serde_json::to_vec_pretty(&state(None))?)?;
                println!("stopped during {name}; run the batch again to go on");
                return Ok(());
            }
            if let Some(status) = child.try_wait()? {
                break status;
            }
            std::thread::sleep(std::time::Duration::from_millis(200));
        };
        let seconds = clock.elapsed().as_secs_f64();
        let good = status.success() && finished(&name);
        if good {
            spent += seconds;
            ran += 1;
            let _ = std::fs::remove_file(&log);
        } else {
            std::fs::rename(&log, failed(&name))?;
        }
        println!("{} {name}: {seconds:.0} s", if good { "done" } else { "FAILED" });
    }
}

fn run() -> Result<()> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    let Some(command) = args.first() else {
        print!("{HELP}");
        return Ok(());
    };
    match command.as_str() {
        "--help" | "-h" => {
            print!("{HELP}");
        }
        "--version" | "-V" => println!(
            "cfd-solvers-rs {} (upstream {UPSTREAM_REVISION})",
            env!("CARGO_PKG_VERSION")
        ),
        "list" | "--list" => {
            if args.get(1).is_some_and(|s| s == "--json") {
                println!("{}", serde_json::to_string_pretty(&SOLVERS[..])?);
            } else {
                for solver in SOLVERS {
                    println!("{solver}");
                }
            }
        }
        "cards" => {
            #[cfg(feature = "gpu")]
            let cards = cfd_solvers::gpu::cards();
            // A build without the `gpu` feature runs on no card.
            #[cfg(not(feature = "gpu"))]
            let cards: [serde_json::Value; 0] = [];
            if args.get(1).is_some_and(|s| s == "--json") {
                #[allow(unused_mut)]
                let mut cards = serde_json::to_value(&cards[..])?;
                #[cfg(feature = "gpu")]
                if args.get(2).is_some_and(|s| s == "--speed") {
                    for card in cards.as_array_mut().into_iter().flatten().filter(|c| c["kind"] != "processor") {
                        let speeds = cfd_solvers::gpu::open_number(card["index"].as_u64().unwrap_or(0) as usize);
                        card["speeds"] = serde_json::to_value(speeds.map(|gpu| cfd_solvers::gpu::split::speeds(&gpu)).unwrap_or_default())?;
                    }
                }
                println!("{}", serde_json::to_string_pretty(&cards)?);
            } else {
                for card in serde_json::to_value(&cards[..])?.as_array().into_iter().flatten() {
                    println!("#{} {} ({})", card["index"], card["name"].as_str().unwrap_or("?"), card["kind"].as_str().unwrap_or("?"));
                }
            }
        }
        "coverage" => {
            let ledger: serde_json::Value =
                serde_json::from_str(include_str!("../../parity/status.json"))?;
            if args.get(1).is_some_and(|s| s == "--json") {
                println!("{}", serde_json::to_string_pretty(&ledger)?);
            } else {
                println!("Complete clone: false\nUpstream public units: {}\nStatus counts: {}\nSee parity/status.json for every method family and limitation.",ledger["unit_count"],ledger["status_counts"]);
            }
        }
        "verify" => {
            if args.len() != 3 || args[1] != "--out" {
                return Err(SolverError::InvalidInput(
                    "usage: cfd-solve verify --out DIRECTORY".into(),
                ));
            }
            let report = cfd_solvers::case::verification::run_suite(&PathBuf::from(&args[2]))?;
            for check in report["checks"].as_array().into_iter().flatten() {
                println!(
                    "{} {}",
                    if check["passed"] == true {
                        "PASS"
                    } else {
                        "FAIL"
                    },
                    check["name"].as_str().unwrap_or("?")
                );
            }
            if report["passed"] != true {
                return Err(SolverError::NumericalFailure(
                    "verification failed; see verification.json".into(),
                ));
            }
        }
        "run" | "example" => {
            if args.len() != 4 || args[2] != "--out" {
                return Err(SolverError::InvalidInput(
                    "usage: cfd-solve run CASE.json --out DIRECTORY, or cfd-solve example NAME --out DIRECTORY".into(),
                ));
            }
            let input = if command == "run" {
                std::fs::read_to_string(&args[1])?
            } else {
                example(&args[1])
                    .ok_or_else(|| {
                        SolverError::Unsupported(format!(
                            "example {}; use --help for available examples",
                            args[1]
                        ))
                    })?
                    .to_string()
            };
            let case: Case = serde_json::from_str(&input)?;
            let folder = PathBuf::from(&args[3]);
            let manifest = case.run(&folder)?;
            println!("{}", serde_json::to_string_pretty(&manifest)?);
        }
        "suite" => {
            if args.len() != 4 || args[2] != "--out" {
                return Err(SolverError::InvalidInput(
                    "usage: cfd-solve suite DIRECTORY --out DIRECTORY".into(),
                ));
            }
            suite(&PathBuf::from(&args[1]), &PathBuf::from(&args[3]))?;
        }
        "batch" => {
            let [_, folder] = args.as_slice() else {
                return Err(SolverError::InvalidInput("usage: cfd-solve batch DIRECTORY".into()));
            };
            batch(&PathBuf::from(folder))?;
        }
        _ => {
            return Err(SolverError::Unsupported(format!(
                "command {command}; use --help"
            )))
        }
    }
    Ok(())
}
fn main() {
    if let Err(error) = run() {
        eprintln!("cfd-solve: {error}");
        std::process::exit(2);
    }
}

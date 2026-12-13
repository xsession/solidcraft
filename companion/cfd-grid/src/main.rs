//! `cfd-grid`: the server, and a stand-in for `cfd-solve` that runs its cases on servers.
use cfd_grid::client::Client;
use cfd_grid::{server, Result};
use std::path::{Path, PathBuf};
use std::time::Instant;

const HELP: &str = "cfd-grid: runs cfd-solve cases on several graphics cards and servers

On each machine that computes:
  cfd-grid serve [--listen 127.0.0.1:50071] [--solver PATH] [--cpu N] [--card NAME]... [--integrated]
      Offers every discrete graphics card, or only those named, and N processor slots (1).

On the machine you work at, with CFD_GRID_SERVERS=127.0.0.1:50071,100.64.0.3:50071:
  cfd-grid status                          what the servers have and what is free
  cfd-grid run CASE.json --out DIRECTORY   one case, on the best free card or processor
  cfd-grid suite DIRECTORY --out DIRECTORY every case of a folder, as many at once as fit

On one machine, once:
  cfd-grid token                           makes the secret the machines share; copy the file

Any other command goes to this machine's cfd-solve, so SolidCraft can use cfd-grid as its solver.
CFD_GRID_SOLVER names that cfd-solve, CFD_GRID_TOKEN_FILE the token's file.
Traffic is not encrypted: listen on a private network or a VPN only.
";

fn client() -> Result<Client> {
    Client::new(&std::env::var("CFD_GRID_SERVERS").unwrap_or_default(), cfd_grid::read_token()?)
}

/// The folder after `--out`.
fn out_of(args: &[String], usage: &str) -> Result<(PathBuf, PathBuf)> {
    match args {
        [_, input, flag, out] if flag == "--out" => Ok((input.into(), out.into())),
        _ => Err(format!("usage: cfd-grid {usage} --out DIRECTORY")),
    }
}

async fn serve(args: &[String]) -> Result<()> {
    let (mut listen, mut solver, mut cpu) = ("127.0.0.1:50071".to_string(), cfd_grid::solver_program(), 1usize);
    let (mut only, mut integrated) = (Vec::new(), false);
    let mut rest = args.iter();
    while let Some(flag) = rest.next() {
        let mut value = || rest.next().cloned().ok_or(format!("{flag} needs a value"));
        match flag.as_str() {
            "--listen" => listen = value()?,
            "--solver" => solver = value()?.into(),
            "--cpu" => cpu = value()?.parse().ok().filter(|n| *n <= 256).ok_or("--cpu takes 0 to 256")?,
            "--card" => only.push(value()?),
            "--integrated" => integrated = true,
            _ => return Err(format!("unknown option {flag}; see cfd-grid --help")),
        }
    }
    let token = cfd_grid::read_token()?;
    let places = server::places(&solver, cpu, integrated, &only).await?;
    let cores = std::thread::available_parallelism().map_or(1, |n| n.get());
    let host = std::fs::read_to_string("/proc/sys/kernel/hostname").ok().or_else(|| std::env::var("COMPUTERNAME").ok());
    let host = host.map(|h| h.trim().to_string()).filter(|h| !h.is_empty()).unwrap_or_else(|| listen.clone());
    let listener = tokio::net::TcpListener::bind(&listen).await.map_err(|e| format!("cannot listen on {listen}: {e}"))?;
    let address = listener.local_addr().map_err(|e| e.to_string())?;
    println!("cfd-grid on {address}");
    for place in &places {
        println!("  {}", place.name);
    }
    if !address.ip().is_loopback() {
        println!("  Traffic is not encrypted; use a private network or a VPN.");
    }
    let setup = server::Setup { solver, places, threads: (cores / cpu.max(1)).max(1), token, host };
    server::serve(listener, setup, async {
        let _ = tokio::signal::ctrl_c().await;
    })
    .await
}

async fn status() -> Result<()> {
    for (server, answer) in client()?.status().await {
        match answer {
            Err(why) => println!("{server}: {why}"),
            Ok(s) => {
                println!("{server}: {} · {}", s.host, s.solver);
                for slot in s.slots {
                    println!("  {} {}", if slot.busy { "busy" } else { "free" }, slot.name);
                }
            }
        }
    }
    Ok(())
}

fn read_case(path: &Path) -> Result<Vec<u8>> {
    std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))
}

async fn run(args: &[String]) -> Result<()> {
    let (case, out) = out_of(args, "run CASE.json")?;
    let ran = client()?.run(read_case(&case)?, &out).await?;
    eprintln!("cfd-grid: ran on {} of {}", ran.slot, ran.host);
    let manifest = out.join("manifest.json");
    println!("{}", std::fs::read_to_string(&manifest).map_err(|e| format!("{}: {e}", manifest.display()))?.trim_end());
    Ok(())
}

/// Every case of a folder at once; the servers' slots decide how many run together.
async fn suite(args: &[String]) -> Result<()> {
    let (cases, out) = out_of(args, "suite DIRECTORY")?;
    let client = client()?;
    let listed = std::fs::read_dir(&cases).map_err(|e| format!("{}: {e}", cases.display()))?;
    let mut files: Vec<PathBuf> = listed.filter_map(|e| Some(e.ok()?.path())).filter(|p| p.extension().is_some_and(|e| e == "json")).collect();
    files.sort();
    if files.is_empty() {
        return Err(format!("no case files (*.json) in {}", cases.display()));
    }
    let report = out.join("suite_report.json");
    if report.exists() {
        return Err("the output folder holds a previous suite; choose a new folder".into());
    }
    let begun = Instant::now();
    // All are counted as waiting before the first is sent, so the choices reckon with them.
    let queued: Vec<_> = files.into_iter().map(|file| (read_case(&file).and_then(|case| client.queue(&case)), file)).collect();
    // Enough to keep many machines busy without every case asking all servers all the time.
    let turns = std::sync::Arc::new(tokio::sync::Semaphore::new(64));
    let tasks: Vec<_> = queued
        .into_iter()
        .map(|(ticket, file)| {
            let name = file.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
            let (client, turns, folder) = (client.clone(), turns.clone(), out.join(&name));
            let task = tokio::spawn(async move {
                let _turn = turns.acquire_owned().await;
                let clock = Instant::now();
                let ran = match ticket.and_then(|ticket| Ok((ticket, read_case(&file)?))) {
                    Ok((ticket, case)) => client.run_queued(ticket, case, &folder).await,
                    Err(why) => Err(why),
                };
                (ran, clock.elapsed().as_secs_f64())
            });
            (name, task)
        })
        .collect();
    let (mut rows, mut failed) = (Vec::new(), 0);
    for (name, task) in tasks {
        let (ran, seconds) = task.await.map_err(|e| format!("{name}: {e}"))?;
        match &ran {
            Ok(ran) => println!("PASS {name}: {} of {}, {seconds:.1} s with waiting", ran.slot, ran.host),
            Err(why) => {
                failed += 1;
                println!("FAIL {name}: {why}");
            }
        }
        let place = ran.as_ref().ok();
        rows.push(serde_json::json!({
            "case": name, "completed": ran.is_ok(), "host": place.map(|p| &p.host), "slot": place.map(|p| &p.slot),
            "seconds_with_waiting": seconds, "error": ran.as_ref().err(),
        }));
    }
    let seconds = begun.elapsed().as_secs_f64();
    let text = serde_json::json!({"schema": "cfd-grid/suite/1", "cases": rows.len(), "failed": failed, "seconds": seconds, "runs": rows});
    std::fs::create_dir_all(&out).and_then(|()| std::fs::write(&report, format!("{text:#}\n"))).map_err(|e| format!("{}: {e}", report.display()))?;
    println!("{} of {} cases finished in {seconds:.0} s; see suite_report.json", rows.len() - failed, rows.len());
    if failed > 0 {
        return Err(format!("{failed} cases did not finish"));
    }
    Ok(())
}

/// Commands that run no case go to this machine's solver.
fn pass_on(args: &[String]) -> Result<()> {
    let solver = cfd_grid::solver_program();
    let status = std::process::Command::new(&solver).args(args).status().map_err(|e| format!("cannot run {}: {e}", solver.display()))?;
    std::process::exit(status.code().unwrap_or(2));
}

#[tokio::main]
async fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let done = match args.first().map(String::as_str) {
        None | Some("--help" | "-h") => {
            print!("{HELP}");
            Ok(())
        }
        Some("serve") => serve(&args[1..]).await,
        Some("status") => status().await,
        Some("run") => run(&args).await,
        Some("suite") => suite(&args).await,
        Some("token") => cfd_grid::make_token().map(|path| println!("{}", path.display())),
        Some(_) => pass_on(&args),
    };
    if let Err(why) = done {
        eprintln!("cfd-grid: {why}");
        std::process::exit(2);
    }
}

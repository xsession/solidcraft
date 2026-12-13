//! Runs `cfd-solve` cases on several graphics cards and servers.
//!
//! A server ([`server`]) offers slots: each of its graphics cards, and shares of its processor.
//! The client ([`client`]) takes the same commands as `cfd-solve`, finds the best free slot
//! among the servers it knows, sends the case there and brings the files back. Whole runs are
//! spread over the machines, learning how long each slot takes; a large airflow study may have
//! all the free cards of one machine, between which its solver shares it.
pub mod client;
pub mod server;

pub mod proto {
    tonic::include_proto!("cfd_grid.v1");
}

use std::path::PathBuf;

pub type Result<T> = std::result::Result<T, String>;

/// The largest case sent, and the largest message either side takes.
pub const MAX_CASE_BYTES: usize = 64 << 20;
pub const MAX_MESSAGE_BYTES: usize = MAX_CASE_BYTES + (1 << 20);
/// Result files travel in parts of this size.
pub const PART_BYTES: usize = 1 << 20;

/// Whether a case asks for a graphics card, and which: part of the card's name, if it says.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Needs {
    pub gpu: bool,
    pub device: Option<String>,
    pub solver: String,
    /// Large enough, and of a kind, to be shared between the cards of one machine.
    pub shareable: bool,
}

/// The fewest lattice cells for which a second card saves time.
const SHARED_CELLS: f64 = 1.6e7;

/// Whether an airflow case on a card is worth sharing between several: by its cells, or because
/// it lists the cards itself.
fn shareable(case: &serde_json::Value, solver: &str, gpu: &serde_json::Value) -> bool {
    let named = gpu.get("device").and_then(|d| d.as_str()).is_some_and(|d| !d.trim().is_empty());
    if solver != "collocated_flow3d" || named {
        return false;
    }
    if gpu.get("devices").and_then(|d| d.as_array()).is_some_and(|d| d.len() > 1 || d.iter().any(|d| d == "all")) {
        return true;
    }
    let sides = case.pointer("/mesh/dimensions").and_then(|d| d.as_array()).map(|d| d.iter().filter_map(|n| n.as_f64()).product::<f64>());
    let refine = gpu.get("refine").and_then(|r| r.as_f64()).unwrap_or(1.0);
    sides.unwrap_or(0.0) * (refine * refine * refine) >= SHARED_CELLS
}

/// What a case needs, from its `solver` and its `gpu` settings (at the top or one level down).
pub fn needs(case: &[u8]) -> Result<Needs> {
    let case: serde_json::Value = serde_json::from_slice(case).map_err(|e| format!("the case is not JSON: {e}"))?;
    let solver = case.get("solver").and_then(|s| s.as_str()).ok_or("the case names no solver")?.to_string();
    let none = serde_json::Value::Null;
    let top = case.as_object().ok_or("the case is not a JSON object")?;
    let gpu = std::iter::once(top).chain(top.values().filter_map(|v| v.as_object())).find_map(|o| o.get("gpu").filter(|g| g.is_object()));
    let device = gpu.and_then(|g| g.get("device")).and_then(|d| d.as_str());
    // `#1` counts one machine's cards, which says nothing about another's.
    let device = device.map(str::trim).filter(|d| !d.is_empty() && !d.starts_with('#')).map(str::to_lowercase);
    let shareable = shareable(&case, &solver, gpu.unwrap_or(&none));
    Ok(Needs { gpu: gpu.is_some(), device, solver, shareable })
}

/// Whether a slot suits what a case needs.
pub fn suits(slot_name: &str, slot_gpu: bool, needs: &Needs) -> bool {
    slot_gpu == needs.gpu && needs.device.as_ref().is_none_or(|d| slot_name.to_lowercase().contains(d))
}

/// A result file's name: one plain part, so it cannot leave its folder.
pub fn plain_name(name: &str) -> bool {
    !name.is_empty() && name.len() <= 240 && !name.starts_with('.') && !name.contains(['/', '\\', ':', '\0'])
}

/// Where the shared token is kept unless `CFD_GRID_TOKEN_FILE` says otherwise.
pub fn token_file() -> Result<PathBuf> {
    if let Some(path) = std::env::var_os("CFD_GRID_TOKEN_FILE").filter(|p| !p.is_empty()) {
        return Ok(path.into());
    }
    let home = std::env::var_os("HOME").or_else(|| std::env::var_os("USERPROFILE")).ok_or("no home folder; set CFD_GRID_TOKEN_FILE")?;
    Ok(PathBuf::from(home).join(".config/cfd-grid/token"))
}

/// The shared token: servers refuse calls without it.
pub fn read_token() -> Result<String> {
    let path = token_file()?;
    let text = std::fs::read_to_string(&path)
        .map_err(|e| format!("no token in {} ({e}); make one with `cfd-grid token` and copy the file to every machine", path.display()))?;
    let token = text.trim().to_string();
    if token.len() < 32 || !token.bytes().all(|b| b.is_ascii_graphic()) {
        return Err(format!("the token in {} is too short or has odd characters; make one with `cfd-grid token`", path.display()));
    }
    Ok(token)
}

/// Make a new token file, readable by its owner only. An existing one is kept.
pub fn make_token() -> Result<PathBuf> {
    use std::io::Write as _;
    let path = token_file()?;
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent).map_err(|e| format!("{}: {e}", parent.display()))?;
    }
    let mut bytes = [0u8; 32];
    getrandom::fill(&mut bytes).map_err(|e| format!("no random numbers: {e}"))?;
    let text: String = bytes.iter().map(|b| format!("{b:02x}")).collect();
    let mut options = std::fs::OpenOptions::new();
    options.write(true).create_new(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt as _;
        options.mode(0o600);
    }
    let mut file = options.open(&path).map_err(|e| format!("{}: {e}", path.display()))?;
    writeln!(file, "{text}").map_err(|e| format!("{}: {e}", path.display()))?;
    Ok(path)
}

/// The solver this machine runs: `CFD_GRID_SOLVER`, else `cfd-solve` beside this program, else
/// the one on PATH.
pub fn solver_program() -> PathBuf {
    if let Some(path) = std::env::var_os("CFD_GRID_SOLVER").filter(|p| !p.is_empty()) {
        return path.into();
    }
    let name = if cfg!(windows) { "cfd-solve.exe" } else { "cfd-solve" };
    let beside = std::env::current_exe().ok().and_then(|p| Some(p.parent()?.join(name))).filter(|p| p.is_file());
    beside.unwrap_or_else(|| name.into())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_case_says_whether_it_needs_a_card_and_which() {
        let plain = needs(br#"{"solver":"heat2d"}"#).unwrap();
        assert_eq!((plain.gpu, plain.device.clone()), (false, None));
        let flow = needs(br#"{"solver":"collocated_flow3d","output":{"gpu":{"device":"Tesla"}}}"#).unwrap();
        assert!(flow.gpu && flow.device.as_deref() == Some("tesla"));
        assert!(suits("Tesla V100", true, &flow) && !suits("GTX 1050", true, &flow) && !suits("processor", false, &flow));
        assert!(suits("processor 1", false, &plain) && !suits("Tesla V100", true, &plain));
        // A number counts one machine's cards only.
        assert_eq!(needs(br##"{"solver":"x","gpu":{"device":"#1"}}"##).unwrap().device, None);
        assert!(!needs(br#"{"solver":"x","gpu":null}"#).unwrap().gpu);
        assert!(needs(b"[]").is_err() && needs(b"nonsense").is_err());
    }

    #[test]
    fn only_large_airflow_studies_are_shared_between_cards() {
        let shared = |text: &str| needs(text.as_bytes()).unwrap().shareable;
        let flow = r#""solver":"collocated_flow3d","mesh":{"dimensions":[100,100,100]}"#;
        assert!(shared(&format!(r#"{{{flow},"gpu":{{"refine":3}}}}"#)));
        assert!(!shared(&format!(r#"{{{flow},"gpu":{{"refine":1}}}}"#)));
        assert!(shared(&format!(r#"{{{flow},"gpu":{{"devices":["all"]}}}}"#)));
        assert!(!shared(&format!(r#"{{{flow},"gpu":{{"refine":3,"device":"V100"}}}}"#)));
        assert!(!shared(r#"{"solver":"acoustic_kspace2d","gpu":{"devices":["all"]}}"#));
    }

    #[test]
    fn result_names_stay_in_their_folder() {
        assert!(plain_name("manifest.json") && plain_name("flow_000010.vtu"));
        for bad in ["", "../x", "/etc/x", "a/b", "a\\b", "C:x", ".hidden", "a\0"] {
            assert!(!plain_name(bad), "{bad}");
        }
    }
}

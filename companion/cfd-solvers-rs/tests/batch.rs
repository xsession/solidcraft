//! `cfd-solve batch`: a study's folder worked through, stopped short, and gone on with.
use std::process::Command;

struct Scratch(std::path::PathBuf);
impl Drop for Scratch {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

#[test]
fn a_batch_goes_on_where_it_stopped() {
    let dir = Scratch(std::env::temp_dir().join(format!("cfd-batch-{}", std::process::id())));
    let cases = dir.0.join("cases");
    std::fs::create_dir_all(&cases).unwrap();
    let good = include_str!("../examples/poisson1d.json");
    std::fs::write(cases.join("a.json"), good).unwrap();
    std::fs::write(cases.join("b.json"), good).unwrap();
    std::fs::write(cases.join("bad.json"), "{\"solver\": \"nothing\"}").unwrap();
    std::fs::write(dir.0.join("order.txt"), "b\n").unwrap();
    // A run cut short, and one that is done.
    std::fs::create_dir_all(dir.0.join("runs/a")).unwrap();
    std::fs::write(dir.0.join("runs/a/half.csv"), "x").unwrap();
    let run = || {
        let out = Command::new(env!("CARGO_BIN_EXE_cfd-solve")).arg("batch").arg(&dir.0).output().unwrap();
        assert!(out.status.success(), "{}", String::from_utf8_lossy(&out.stderr));
        String::from_utf8(out.stdout).unwrap()
    };
    let said = run();
    assert!(said.starts_with("done b"), "{said}");
    assert!(said.contains("2 of 3 cases done, 1 failed"), "{said}");
    assert!(!dir.0.join("runs/a/half.csv").exists());
    assert!(std::fs::read_to_string(dir.0.join("runs/bad.failed")).unwrap().contains("nothing"));
    let before = std::fs::metadata(dir.0.join("runs/b/manifest.json")).unwrap().modified().unwrap();
    std::fs::write(cases.join("c.json"), good).unwrap();
    let said = run();
    assert!(said.contains("done c") && !said.contains("done b"), "{said}");
    assert_eq!(std::fs::metadata(dir.0.join("runs/b/manifest.json")).unwrap().modified().unwrap(), before);
    let state: serde_json::Value = serde_json::from_slice(&std::fs::read(dir.0.join("batch.json")).unwrap()).unwrap();
    assert_eq!((state["done"].as_u64(), state["failed"].as_u64()), (Some(3), Some(1)));
}

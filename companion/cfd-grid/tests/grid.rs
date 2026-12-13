//! Servers and a client on this machine, with a small script standing in for the solver.
#![cfg(unix)]
use cfd_grid::client::Client;
use cfd_grid::server::{self, Place, Setup};
use std::path::PathBuf;
use std::time::{Duration, Instant};

const TOKEN: &str = "0123456789abcdef0123456789abcdef";

/// `sleep` in a case is how long it runs; `fail` makes it fail; its card goes into a file.
const SOLVER: &str = r#"#!/bin/sh
case "$1" in
  --version) echo "fake 1"; exit 0 ;;
  list) echo '["fake","collocated_flow3d"]'; exit 0 ;;
esac
mkdir -p "$4"
echo '{"step":1,"steps":2}' > "$4/progress.json"
if grep -q '"fail"' "$2"; then echo "it diverged" >&2; exit 2; fi
sleep "$(sed 's/.*"sleep":\([0-9.]*\).*/\1/' "$2")"
echo "$CFD_SOLVE_GPU" > "$4/card.txt"
head -c 2500000 /dev/zero > "$4/big.bin"
: > "$4/empty.txt"
echo $$ > "$4/pid.txt"
rm "$4/progress.json"
echo '{"files":["card.txt"]}' > "$4/manifest.json"
"#;

fn folder(name: &str) -> PathBuf {
    let path = std::env::temp_dir().join(format!("cfd_grid_test_{}_{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&path);
    std::fs::create_dir_all(&path).unwrap();
    path
}

fn card(name: &str, number: usize, size: u64) -> Place {
    Place { name: name.into(), gpu: true, memory_bytes: size, speeds: Default::default(), card: Some(format!("#{number}")) }
}

/// The script, written once before any test starts a process: a process started meanwhile would
/// inherit the open file, and Linux runs no program that is open for writing.
fn solver() -> PathBuf {
    use std::os::unix::fs::PermissionsExt as _;
    static WRITTEN: std::sync::OnceLock<PathBuf> = std::sync::OnceLock::new();
    let write = || {
        let path = folder("solver").join("solver.sh");
        std::fs::write(&path, SOLVER).unwrap();
        std::fs::set_permissions(&path, std::fs::Permissions::from_mode(0o755)).unwrap();
        path
    };
    WRITTEN.get_or_init(write).clone()
}

/// Start a server; its address, and the handle that stops it.
async fn start(host: &str, places: Vec<Place>) -> (String, tokio::task::JoinHandle<()>) {
    let solver = solver();
    let listener = tokio::net::TcpListener::bind("127.0.0.1:0").await.unwrap();
    let address = listener.local_addr().unwrap().to_string();
    let setup = Setup { solver, places, threads: 1, token: TOKEN.into(), host: host.into() };
    let task = tokio::spawn(async move { server::serve(listener, setup, std::future::pending()).await.unwrap() });
    (address, task)
}

fn case(sleep: f64) -> Vec<u8> {
    format!(r#"{{"solver":"fake","gpu":{{}},"sleep":{sleep}}}"#).into_bytes()
}

#[tokio::test(flavor = "multi_thread")]
async fn runs_go_to_the_largest_free_card_and_their_files_come_back() {
    let f = folder("spread");
    let (a, _a) = start("a", vec![card("small", 0, 4)]).await;
    let (b, _b) = start("b", vec![card("large", 3, 32)]).await;
    let client = Client::new(&format!("{a},{b},127.0.0.1:1"), TOKEN.into()).unwrap();
    let (one, two) = (f.join("one"), f.join("two"));
    // The second goes to the small card only because the first still holds the large one.
    let first = client.run(case(1.5), &one);
    let second = async {
        tokio::time::sleep(Duration::from_millis(700)).await;
        client.run(case(1.5), &two).await
    };
    let (first, second) = tokio::join!(first, second);
    assert_eq!((first.unwrap().slot, second.unwrap().slot), ("large".into(), "small".into()));
    assert_eq!(std::fs::read_to_string(one.join("card.txt")).unwrap().trim(), "#3");
    assert_eq!(std::fs::read(one.join("big.bin")).unwrap().len(), 2_500_000);
    assert_eq!(std::fs::read(one.join("empty.txt")).unwrap().len(), 0);
    assert!(one.join("manifest.json").exists() && !one.join("progress.json").exists());
    // A finished run is not overwritten.
    assert!(client.run(case(0.0), &one).await.unwrap_err().contains("already holds"));
    let _ = std::fs::remove_dir_all(&f);
}

#[tokio::test(flavor = "multi_thread")]
async fn a_run_waits_for_a_busy_card_and_a_failure_says_why() {
    let f = folder("wait");
    let (a, _a) = start("a", vec![card("only", 0, 4)]).await;
    let client = Client::new(&a, TOKEN.into()).unwrap();
    let (one, two) = (f.join("one"), f.join("two"));
    let (x, y) = tokio::join!(client.run(case(0.5), &one), client.run(case(0.5), &two));
    assert!(x.is_ok() && y.is_ok());
    let out = f.join("failed");
    let why = client.run(br#"{"solver":"fake","gpu":{},"fail":1}"#.to_vec(), &out).await.unwrap_err();
    assert_eq!(why, "it diverged");
    assert_eq!(std::fs::read_dir(&out).unwrap().count(), 0);
    // Nothing here could ever run these.
    assert!(client.run(br#"{"solver":"other","gpu":{}}"#.to_vec(), &out).await.unwrap_err().contains("no server can run other"));
    assert!(client.run(br#"{"solver":"fake"}"#.to_vec(), &out).await.unwrap_err().contains("processor slot"));
    let _ = std::fs::remove_dir_all(&f);
}

#[tokio::test(flavor = "multi_thread")]
async fn a_wrong_token_is_refused() {
    let f = folder("token");
    let (a, _a) = start("a", vec![card("only", 0, 4)]).await;
    let client = Client::new(&a, "f".repeat(32)).unwrap();
    assert!(client.status().await[0].1.as_ref().unwrap_err().contains("token"));
    assert!(client.run(case(0.0), &f.join("out")).await.unwrap_err().contains("token"));
    let _ = std::fs::remove_dir_all(&f);
}

#[tokio::test(flavor = "multi_thread")]
async fn a_dropped_run_frees_its_card() {
    let f = folder("drop");
    let (a, _a) = start("a", vec![card("only", 0, 4)]).await;
    let client = Client::new(&a, TOKEN.into()).unwrap();
    let out = f.join("out");
    let cut = tokio::time::timeout(Duration::from_millis(1500), client.run(case(60.0), &out)).await;
    assert!(cut.is_err());
    let begun = Instant::now();
    while client.status().await[0].1.as_ref().unwrap().slots[0].busy {
        assert!(begun.elapsed() < Duration::from_secs(5), "the card is still held");
        tokio::time::sleep(Duration::from_millis(50)).await;
    }
    let _ = std::fs::remove_dir_all(&f);
}

#[tokio::test(flavor = "multi_thread")]
async fn a_large_airflow_study_gets_every_free_card_unless_others_wait() {
    let f = folder("share");
    let (a, _a) = start("a", vec![card("small", 0, 4), card("large", 1, 32)]).await;
    let client = Client::new(&a, TOKEN.into()).unwrap();
    let flow =
        |sleep: f64| format!(r#"{{"solver":"collocated_flow3d","mesh":{{"dimensions":[300,300,300]}},"gpu":{{}},"sleep":{sleep}}}"#).into_bytes();
    let ran = client.run(flow(0.0), &f.join("alone")).await.unwrap();
    assert_eq!(ran.slot, "large + small");
    assert_eq!(std::fs::read_to_string(f.join("alone/card.txt")).unwrap().trim(), "#1,#0");
    // With a second one waiting each gets a card.
    let other = client.queue(&flow(1.0)).unwrap();
    let (one, two) = (f.join("one"), f.join("two"));
    let (x, y) = tokio::join!(client.run(flow(1.0), &one), async {
        tokio::time::sleep(Duration::from_millis(300)).await;
        client.run_queued(other, flow(1.0), &two).await
    });
    assert_eq!((x.unwrap().slot, y.unwrap().slot), ("large".into(), "small".into()));
    let _ = std::fs::remove_dir_all(&f);
}

//! What the `rustjoy` command says it is.
//!
//! * `rustjoy --version` names rustjoy and the NJOY2016 that it ports, and
//!   reads no deck and writes no file.
//! * A run prints the banner of that NJOY2016, as NJOY2016 does (the
//!   examples check the rest of the output byte for byte).

use std::io::Write;
use std::process::{Command, Stdio};

fn work_dir(name: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("rustjoy-version-{}-{}", name, std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

#[test]
fn version_names_rustjoy_and_the_njoy2016_it_ports() {
    let dir = work_dir("flag");
    for flag in ["--version", "-V"] {
        let out = Command::new(env!("CARGO_BIN_EXE_rustjoy")).arg(flag).current_dir(&dir).output().unwrap();
        assert!(out.status.success());
        let expected = format!(
            "rustjoy {} (NJOY2016 {}, commit {})\n",
            rustjoy::VERSION,
            rustjoy::NJOY_VERSION,
            rustjoy::NJOY_COMMIT
        );
        assert_eq!(String::from_utf8(out.stdout).unwrap(), expected);
    }
    assert_eq!(std::fs::read_dir(&dir).unwrap().count(), 0, "--version wrote a file");
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn a_run_prints_the_njoy2016_banner() {
    let dir = work_dir("banner");
    let mut child = Command::new(env!("CARGO_BIN_EXE_rustjoy"))
        .current_dir(&dir)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(b"stop\n").unwrap();
    let out = child.wait_with_output().unwrap();
    assert!(out.status.success());
    let banner = format!(" njoy {:<8} {:<8}", rustjoy::NJOY_VERSION, rustjoy::NJOY_DATE);
    let stdout = String::from_utf8(out.stdout).unwrap();
    assert!(stdout.contains(&banner), "{:?} not in {:?}", banner, stdout);
    let listing = std::fs::read_to_string(dir.join("output")).unwrap();
    assert!(listing.contains(&format!("vers: {:<8}", rustjoy::NJOY_VERSION)), "{}", listing);
    std::fs::remove_dir_all(&dir).unwrap();
}

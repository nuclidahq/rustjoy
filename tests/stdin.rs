//! The `rustjoy` command reads its deck as NJOY2016 does: a card when a
//! module reads it. A program that writes the deck to the pipe and then
//! waits for the run to end, without closing the pipe (OpenMC's
//! `openmc.data.njoy.run` does this), gets the run, not a hang.

use std::io::Write;
use std::path::Path;
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

#[test]
fn a_deck_runs_while_the_pipe_stays_open() {
    let examples = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples").join("h2-reconr");
    let dir = std::env::temp_dir().join(format!("rustjoy-stdin-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    std::fs::copy(examples.join("tape20"), dir.join("tape20")).unwrap();

    let mut child = Command::new(env!("CARGO_BIN_EXE_rustjoy"))
        .current_dir(&dir)
        .stdin(Stdio::piped())
        .stdout(Stdio::null())
        .spawn()
        .unwrap();
    // the deck, and then the pipe kept open
    let mut stdin = child.stdin.take().unwrap();
    stdin.write_all(&std::fs::read(examples.join("input")).unwrap()).unwrap();
    stdin.flush().unwrap();

    let start = Instant::now();
    let status = loop {
        if let Some(s) = child.try_wait().unwrap() {
            break s;
        }
        if start.elapsed() > Duration::from_secs(60) {
            child.kill().unwrap();
            panic!("rustjoy waited for the end of the input after stop");
        }
        std::thread::sleep(Duration::from_millis(20));
    };
    drop(stdin);
    assert!(status.success());
    assert!(dir.join("tape100").is_file());
    std::fs::remove_dir_all(&dir).unwrap();
}

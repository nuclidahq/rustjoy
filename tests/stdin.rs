//! `rustjoy` reads its deck one record at a time, as NJOY2016 does: a program
//! that writes the deck to a pipe and keeps the pipe open (as
//! `openmc.data.njoy.run` does) gets its run, and does not wait for ever.

use std::fs;
use std::io::Write;
use std::path::Path;
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

#[test]
fn deck_runs_while_standard_input_stays_open() {
    let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/h2-reconr");
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("stdin-open-pipe");
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    fs::copy(src.join("tape20"), dir.join("tape20")).unwrap();
    let deck = fs::read(src.join("input")).unwrap();

    let mut child = Command::new(env!("CARGO_BIN_EXE_rustjoy"))
        .current_dir(&dir)
        .stdin(Stdio::piped())
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .spawn()
        .unwrap();
    // Write the deck, and keep standard input open until the run ends.
    let mut stdin = child.stdin.take().unwrap();
    stdin.write_all(&deck).unwrap();
    stdin.flush().unwrap();

    let start = Instant::now();
    let status = loop {
        if let Some(s) = child.try_wait().unwrap() {
            break s;
        }
        if start.elapsed() > Duration::from_secs(120) {
            let _ = child.kill();
            panic!("rustjoy did not end while its standard input was open");
        }
        std::thread::sleep(Duration::from_millis(50));
    };
    drop(stdin);

    assert!(status.success(), "rustjoy ended with {status}");
    assert!(fs::metadata(dir.join("output")).unwrap().len() > 0);
    assert!(fs::metadata(dir.join("tape100")).unwrap().len() > 0);
}

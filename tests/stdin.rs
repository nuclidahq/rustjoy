//! `rustjoy` reads its deck one record at a time, as NJOY2016 does: a program
//! that writes the deck to a pipe and keeps the pipe open (as
//! `openmc.data.njoy.run` does) gets its run, and does not wait for ever. And a
//! run without standard output and standard error gives the same tapes.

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

/// If a standard file is closed, the first tapes must not get its number: the
/// message of an error (`STOP 77`) went into a tape.
#[cfg(unix)]
#[test]
fn no_message_in_a_tape_if_the_standard_files_are_closed() {
    let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/h2-reconr");
    // material 9999 is not on the tape
    let deck = "reconr\n 20 21/\n 'a title'/\n 9999/\n .001/\n 0/\nstop\n";
    let run = |name: &str, closed: &str| {
        let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        fs::copy(src.join("tape20"), dir.join("tape20")).unwrap();
        fs::write(dir.join("deck"), deck).unwrap();
        let status = Command::new("sh")
            .args(["-c", &format!("exec \"$0\" <deck {closed}"), env!("CARGO_BIN_EXE_rustjoy")])
            .current_dir(&dir)
            .stdout(Stdio::null())
            .stderr(Stdio::null())
            .status()
            .unwrap();
        assert_eq!(status.code(), Some(77), "{closed}");
        fs::read(dir.join("tape21")).unwrap()
    };
    let tape = run("open-files", "");
    assert!(tape.starts_with(b"a title"));
    for (name, closed) in [("closed-1-2", ">&- 2>&-"), ("closed-1", ">&-"), ("closed-2", "2>&-")] {
        assert_eq!(run(name, closed), tape, "{closed}");
    }
}

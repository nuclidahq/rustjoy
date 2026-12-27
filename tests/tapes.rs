//! The `rustjoy` command reads and writes tapes in their files, a small part
//! at a time. These tests are for the files that are not usual.

use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

fn directory(name: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("tapes-{name}"));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/h2-reconr/tape20");
    fs::copy(src, dir.join("tape20")).unwrap();
    dir
}

fn run(dir: &Path, deck: &str) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_rustjoy"))
        .current_dir(dir)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(deck.as_bytes()).unwrap();
    child.wait_with_output().unwrap()
}

/// MODER from formatted to binary and back gives a tape that MODER does not
/// change again.
fn there_and_back(dir: &Path) -> Vec<u8> {
    assert!(run(dir, " moder\n 20 -21\n moder\n -21 22\n stop\n").status.success());
    fs::read(dir.join("tape22")).unwrap()
}

#[test]
fn binary_and_formatted_tapes_agree() {
    let dir = directory("formats");
    let first = there_and_back(&dir);
    assert!(first.len() > 1000);
    fs::copy(dir.join("tape22"), dir.join("tape20")).unwrap();
    assert_eq!(there_and_back(&dir), first);
}

#[test]
fn a_tape_is_written_again() {
    let dir = directory("again");
    let expected = there_and_back(&dir);
    // longer than the new tape
    fs::write(dir.join("tape22"), vec![b'x'; 3 * expected.len()]).unwrap();
    assert_eq!(there_and_back(&dir), expected);
}

/// The input tape of a module is the output tape of a later one.
#[test]
fn an_input_tape_is_written_later() {
    let dir = directory("input-later");
    let expected = there_and_back(&dir);
    assert!(run(&dir, " moder\n 20 -21\n moder\n -21 20\n stop\n").status.success());
    assert_eq!(fs::read(dir.join("tape20")).unwrap(), expected);
}

#[test]
fn crlf_input_gives_the_same_tape() {
    let dir = directory("crlf");
    let expected = there_and_back(&dir);
    let text = String::from_utf8(fs::read(dir.join("tape20")).unwrap()).unwrap();
    fs::write(dir.join("tape20"), text.replace("\r\n", "\n").replace('\n', "\r\n")).unwrap();
    assert_eq!(there_and_back(&dir), expected);
}

#[test]
fn a_missing_tape_is_an_error() {
    let dir = directory("missing");
    let out = run(&dir, " moder\n 30 -21\n stop\n");
    assert!(!out.status.success());
}

/// The tapes and the listing of the modules before an error are complete.
#[test]
fn an_error_keeps_the_tapes_before_it() {
    let dir = directory("late-error");
    let expected = there_and_back(&dir);
    fs::write(dir.join("tape22"), "").unwrap();
    let out = run(&dir, " moder\n 20 -21\n moder\n -21 22\n moder\n 30 -31\n stop\n");
    assert!(!out.status.success());
    assert_eq!(fs::read(dir.join("tape22")).unwrap(), expected);
    let listing = fs::read_to_string(dir.join("output")).unwrap();
    assert_eq!(listing.matches("moder...").count(), 3, "{listing}");
}

/// Files with the name of an output tape that cannot be a tape.
#[cfg(unix)]
#[test]
fn an_output_tape_replaces_a_link() {
    let dir = directory("link");
    let expected = there_and_back(&dir);
    let other = dir.join("other");
    fs::write(&other, "not a tape").unwrap();
    fs::rename(dir.join("tape22"), dir.join("old")).unwrap();
    std::os::unix::fs::symlink(&other, dir.join("tape22")).unwrap();
    assert_eq!(there_and_back(&dir), expected);
}

/// No scratch file stays in the directory of the run.
#[test]
fn scratch_files_go_away() {
    let dir = directory("scratch");
    let deck = fs::read_to_string(Path::new(env!("CARGO_MANIFEST_DIR")).join("examples/h2-reconr/input")).unwrap();
    assert!(run(&dir, &deck).status.success());
    let mut names: Vec<String> =
        fs::read_dir(&dir).unwrap().map(|f| f.unwrap().file_name().into_string().unwrap()).collect();
    names.sort();
    assert!(names.iter().all(|n| n == "output" || n.starts_with("tape")), "{names:?}");
}

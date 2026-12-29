//! `tape::set_max_memory`: the tapes in hidden files give the same results.
//! One test, because the limit is for the whole process.

use std::collections::BTreeMap;
use std::fs;
use std::path::Path;

use rustjoy::deck::{run_deck, run_deck_keep, Options, Output};
use rustjoy::tape::{max_memory, set_max_memory, Mode, Tape, DEFAULT_MAX_MEMORY};

/// The input tapes of an example, in the mode of their units.
fn tapes(dir: &Path) -> BTreeMap<String, Tape> {
    let mut t = BTreeMap::new();
    for f in fs::read_dir(dir).unwrap().map(|f| f.unwrap()) {
        let name = f.file_name().into_string().unwrap();
        if name.starts_with("tape") {
            t.insert(name, Tape::from_file(f.path(), Mode::Text).unwrap());
        }
    }
    t
}

/// The text up to the times and dates of a run.
fn same(a: &Output, b: &Output, what: &str) {
    assert!(a.tapes.keys().eq(b.tapes.keys()), "{what}");
    for (name, t) in &a.tapes {
        assert_eq!(t.mode, b.tapes[name].mode, "{what} {name}");
        assert!(*t == b.tapes[name], "{what} {name}");
        assert!(t.to_bytes() == b.tapes[name].to_bytes(), "{what} {name}");
        let mut n = 0;
        b.tapes[name].for_each_record(|r| {
            assert!(r == &t.records[n], "{what} {name}");
            n += 1;
        });
        assert_eq!(n, t.records.len(), "{what} {name}");
    }
    assert_eq!(a.listing.len(), b.listing.len(), "{what}");
}

/// Text tapes with records that a file would not give back.
fn records_that_are_not_lines() {
    let line = [b'x'; 80];
    for odd in [&b"two\nlines"[..], b"carriage return\r"] {
        let records: Vec<Vec<u8>> = (0..5000).map(|k| if k == 2500 { odd.to_vec() } else { line.to_vec() }).collect();
        let tape = Tape::from_records(Mode::Text, records.clone());
        set_max_memory(None);
        let want = Tape::from_bytes(Mode::Text, &tape.to_bytes());
        // a file whose lines end with two carriage returns and a newline
        let file = Path::new(env!("CARGO_TARGET_TMPDIR")).join("odd-lines");
        fs::write(&file, tape.to_bytes().split(|&c| c == b'\n').collect::<Vec<_>>().join(&b"\r\r\n"[..])).unwrap();
        let from_file = Tape::from_file(&file, Mode::Text).unwrap();
        set_max_memory(Some(0));
        assert!(Tape::from_bytes(Mode::Text, &tape.to_bytes()) == want);
        assert!(Tape::from_file(&file, Mode::Text).unwrap() == from_file);
        assert!(tape.records.to_vec() == records);
    }
}

#[test]
fn examples_with_a_limit() {
    let examples = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples");
    let names = [
        "b10-gaspr", "fe-groupr", "h2-acer", "h2-covr", "h2-matxsr", "mixr-h2-b10", "photon-gaminr", "pu241-ccccr", "pu241-wimsr",
        "sn119-heatr", "sn119-resxsr",
    ];
    let opts = Options { threads: 2 };
    assert_eq!(max_memory(), Some(DEFAULT_MAX_MEMORY));
    records_that_are_not_lines();
    for name in names {
        let dir = examples.join(name);
        let deck = fs::read_to_string(dir.join("input")).unwrap();
        set_max_memory(None);
        let want = run_deck(&deck, tapes(&dir), &opts).unwrap();
        for limit in [0, 2_000_000] {
            set_max_memory(Some(limit));
            let got = run_deck(&deck, tapes(&dir), &opts).unwrap();
            same(&want, &got, &format!("{name}, limit {limit}"));
            let last = want.tapes.keys().next_back().unwrap();
            let kept = run_deck_keep(&deck, tapes(&dir), &[last], &opts).unwrap();
            assert_eq!(kept.tapes.len(), 1, "{name}");
            assert!(kept.tapes[last] == want.tapes[last], "{name}");
        }
    }
    // no place for temporary files: the tapes stay in memory
    let dir = examples.join("sn119-heatr");
    let deck = fs::read_to_string(dir.join("input")).unwrap();
    set_max_memory(None);
    let want = run_deck(&deck, tapes(&dir), &opts).unwrap();
    for name in ["TMPDIR", "TMP", "TEMP"] {
        std::env::set_var(name, dir.join("missing"));
    }
    set_max_memory(Some(0));
    same(&want, &run_deck(&deck, tapes(&dir), &opts).unwrap(), "no place");
    // the largest limit is not the same as no limit
    set_max_memory(Some(usize::MAX));
    assert!(max_memory().is_some());
}

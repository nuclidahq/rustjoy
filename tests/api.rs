//! Tests of the library API (`rustjoy::deck::run_module` and `run_deck`).
//!
//! * A deck run module by module through the API gives the same tapes as
//!   NJOY2016 runs the whole deck (the checksums in `reference.txt`).
//! * The same call twice gives the same bytes.
//! * Calls on 4 threads at the same time give the same bytes as one call.
//! * An error in a module gives an `NjoyError` with the listing and exit
//!   code of NJOY2016.
//!
//! Only the bytes that `tests/examples.rs` masks are masked (CPU times in the
//! listing; undefined bytes of binary tape labels).

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

mod common;
use common::{mask_tape, mask_text, sha256_hex};

use rustjoy::deck::{run_deck, run_deck_keep, run_module, NjoyError, Options, Output};
use rustjoy::tape::{Mode, Tape};

fn examples_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("examples")
}

/// An ENDF file of `examples/endf` as a text tape.
fn endf(file: &str) -> Tape {
    Tape::from_file(examples_dir().join("endf").join(file), Mode::Text).unwrap()
}

/// The masked SHA-256 and length of each file in `examples/NAME/reference.txt`.
fn reference(name: &str) -> BTreeMap<String, (String, usize)> {
    let text = std::fs::read_to_string(common::reference_file(&examples_dir().join(name))).unwrap();
    let mut files = BTreeMap::new();
    for line in text.lines() {
        if let [hash, len, file] = line.split_whitespace().collect::<Vec<_>>().as_slice() {
            files.insert(file.to_string(), (hash.to_string(), len.parse().unwrap()));
        }
    }
    files
}

/// The output of a call with the bytes that change from run to run masked.
fn masked(o: &Output) -> (BTreeMap<String, Vec<u8>>, Vec<u8>, Vec<u8>) {
    let tapes = o.tapes.iter().map(|(n, t)| (n.clone(), mask_tape(&t.to_bytes()))).collect();
    (tapes, mask_text(&o.listing), mask_text(&o.terminal))
}

fn opts(threads: usize) -> Options {
    Options { threads }
}

const SN119_RECONR: &str = "-21 -22\n'pendf tape for ENDF/B-VIII Sn122'/\n5046 0 0/\n.001/\n0/\n";

/// The `sn119-heatr` example deck, one module at a time: each call gets the
/// tapes that the calls before it wrote.
#[test]
fn deck_by_module_gives_the_reference_tapes() {
    let deck: &[(&str, &str)] = &[
        ("moder", "20 -21\n"),
        ("reconr", SN119_RECONR),
        ("broadr", "-21 -22 -23\n5046 1/\n.001/\n296 /\n0/\n"),
        ("heatr", "-21 -23 -24/\n5046 4 0 0 0 1/\n302 402 443 444 /\n"),
        ("moder", "-24 30\n"),
    ];
    let mut tapes: BTreeMap<String, Tape> = BTreeMap::new();
    tapes.insert("tape20".into(), endf("n-050_Sn_119-ENDF8.0.endf"));
    let mut written = Vec::new();
    for (name, cards) in deck {
        let out = run_module(name, cards, tapes.clone(), &opts(2)).unwrap();
        assert!(!out.listing.is_empty(), "{} wrote no listing", name);
        for (n, t) in out.tapes {
            written.push(n.clone());
            tapes.insert(n, t);
        }
    }
    let refs = reference("sn119-heatr");
    let mut checked = 0;
    for (file, (hash, len)) in &refs {
        if !file.starts_with("tape") {
            continue;
        }
        let t = tapes.get(file).unwrap_or_else(|| panic!("{} was not written", file));
        let b = mask_tape(&t.to_bytes());
        assert_eq!(b.len(), *len, "{}: length", file);
        assert_eq!(&sha256_hex(&b), hash, "{}: checksum", file);
        checked += 1;
    }
    assert_eq!(checked, 5);
    assert!(written.iter().all(|n| refs.contains_key(n)), "unexpected tapes: {:?}", written);
}

/// The same call twice gives the same tapes, listing and terminal output,
/// and does not change the input tape.
#[test]
fn same_call_twice() {
    let tape20 = endf("n-001_H_002-ENDF8.0.endf");
    let before = tape20.to_bytes();
    let cards = "20 100\n'reconstructed data' /\n128 /\n0.001 /\n0 /\n";
    let tapes = || vec![("tape20".to_string(), tape20.clone())];
    let a = run_module("reconr", cards, tapes(), &opts(2)).unwrap();
    let b = run_module("reconr", cards, tapes(), &opts(2)).unwrap();
    assert_eq!(masked(&a), masked(&b));
    assert_eq!(a.tapes.keys().collect::<Vec<_>>(), vec!["tape100"]);
    let (hash, len) = &reference("h2-reconr")["tape100"];
    let t = a.tapes["tape100"].to_bytes();
    assert_eq!((sha256_hex(&t), t.len()), (hash.clone(), *len));
    assert_eq!(tape20.to_bytes(), before);
}

/// 4 calls on 4 threads at the same time give the same bytes as one call
/// (reconr with its own worker threads, and heatr, which keeps a cache).
#[test]
fn four_calls_at_once() {
    let one = |module: &'static str| -> (BTreeMap<String, Vec<u8>>, Vec<u8>, Vec<u8>) {
        let mut tapes = vec![("tape20".to_string(), endf("n-050_Sn_119-ENDF8.0.endf"))];
        let m = run_module("moder", "20 -21\n", tapes.clone(), &opts(1)).unwrap();
        tapes.extend(m.tapes);
        let r = run_module("reconr", SN119_RECONR, tapes.clone(), &opts(2)).unwrap();
        if module == "reconr" {
            return masked(&r);
        }
        tapes.extend(r.tapes);
        masked(&run_module("heatr", "-21 -22 -24/\n5046 4 0 0 0 1/\n302 402 443 444 /\n", tapes, &opts(2)).unwrap())
    };
    for module in ["reconr", "heatr"] {
        let alone = one(module);
        let all: Vec<_> = std::thread::scope(|s| {
            let h: Vec<_> = (0..4).map(|_| s.spawn(|| one(module))).collect();
            h.into_iter().map(|h| h.join().unwrap()).collect()
        });
        for r in &all {
            assert!(r == &alone, "{}: a call on a thread gave other bytes", module);
        }
    }
}

fn error_of(r: Result<Output, NjoyError>) -> NjoyError {
    match r {
        Ok(_) => panic!("the call did not fail"),
        Err(e) => e,
    }
}

/// `Ctx::error` (NJOY stops with status 77): a material that is not on the
/// tape. The listing ends with the error message, as in NJOY2016.
#[test]
fn njoy_error_gives_err() {
    let tapes = vec![("tape20".to_string(), endf("n-001_H_002-ENDF8.0.endf"))];
    let e = error_of(run_module("reconr", "20 100\n'x' /\n9999 /\n0.001 /\n0 /\n", tapes, &opts(1)));
    assert_eq!((e.module.as_str(), e.exit_code), ("reconr", 77));
    assert!(e.message.starts_with("***error in "), "{}", e.message);
    let listing = String::from_utf8(e.listing).unwrap();
    let last = listing.trim_end().lines().last().unwrap().trim();
    assert!(e.message.ends_with(last), "{:?} / {:?}", e.message, last);
    assert!(String::from_utf8(e.terminal).unwrap().contains("***error in "));
}

/// The input ends before the module has read all its cards: a run-time
/// error of the Fortran library (status 2).
#[test]
fn end_of_input_gives_err() {
    let tapes = vec![("tape20".to_string(), endf("n-001_H_002-ENDF8.0.endf"))];
    let e = error_of(run_module("reconr", "20 100\n", tapes, &opts(1)));
    assert_eq!((e.module.as_str(), e.exit_code), ("reconr", 2));
    assert!(e.message.contains("End of file"), "{}", e.message);
}

/// A name that is not a module is an NJOY error, as in a deck.
#[test]
fn unknown_module_gives_err() {
    let e = error_of(run_module("nomodl", "", Vec::new(), &opts(1)));
    assert_eq!((e.module.as_str(), e.exit_code), ("nomodl", 77));
    assert!(e.message.contains("illegal module name---nomodl"), "{}", e.message);
}

/// A module name that is not ASCII is an error with the bytes of the name, as
/// in NJOY2016. (Unicode has the bytes A0, the last one of `à`, and 85 as
/// white space.)
#[test]
fn unknown_module_keeps_its_bytes() {
    let ends = |e: &NjoyError, name: &[u8]| {
        let line = [b"***error in njoy***illegal module name---", name, b"\n"].concat();
        e.listing.windows(line.len()).any(|w| w == line) && e.terminal.windows(line.len()).any(|w| w == line)
    };
    let e = error_of(run_deck("abcà\n", Vec::new(), &opts(1)));
    assert_eq!((e.module.as_str(), e.exit_code), ("abcà", 77));
    assert!(e.message.ends_with("name---abcà"), "{}", e.message);
    assert!(ends(&e, b"abc\xc3\xa0"), "{:?}", String::from_utf8_lossy(&e.listing));
    let e = error_of(run_module("abcà", "", Vec::new(), &opts(1)));
    assert_eq!((e.module.as_str(), e.exit_code), ("abcà", 77));
    assert!(ends(&e, b"abc\xc3\xa0"), "{:?}", String::from_utf8_lossy(&e.listing));
    // the field cuts the name after 6 bytes
    let e = error_of(run_deck("stop à\nstop\n", Vec::new(), &opts(1)));
    assert_eq!((e.module.as_str(), e.exit_code), ("stop ", 77));
}

/// The `sn119-heatr` example deck in one call: the tapes are those NJOY2016
/// wrote for the deck, as the `rustjoy` command writes them.
#[test]
fn whole_deck_gives_the_reference_tapes() {
    let cards = std::fs::read_to_string(examples_dir().join("sn119-heatr").join("input")).unwrap();
    let tapes = vec![("tape20".to_string(), endf("n-050_Sn_119-ENDF8.0.endf"))];
    let out = run_deck(&cards, tapes, &opts(2)).unwrap();
    let refs = reference("sn119-heatr");
    let expected: Vec<&String> = refs.keys().filter(|f| f.starts_with("tape")).collect();
    assert_eq!(out.tapes.keys().collect::<Vec<_>>(), expected);
    for (file, t) in &out.tapes {
        let (hash, len) = &refs[file];
        let b = mask_tape(&t.to_bytes());
        assert_eq!(b.len(), *len, "{}: length", file);
        assert_eq!(&sha256_hex(&b), hash, "{}: checksum", file);
    }
}

/// `run_deck_keep` gives only the tapes asked for, with the same bytes.
#[test]
fn a_deck_gives_only_the_tapes_to_keep() {
    let cards = std::fs::read_to_string(examples_dir().join("sn119-heatr").join("input")).unwrap();
    let tapes = || vec![("tape20".to_string(), endf("n-050_Sn_119-ENDF8.0.endf"))];
    let all = run_deck(&cards, tapes(), &opts(2)).unwrap();
    for name in all.tapes.keys() {
        let one = run_deck_keep(&cards, tapes(), &[name], &opts(2)).unwrap();
        assert_eq!(one.tapes.keys().collect::<Vec<_>>(), [name]);
        assert_eq!(mask_tape(&one.tapes[name].to_bytes()), mask_tape(&all.tapes[name].to_bytes()), "{}", name);
    }
    assert!(run_deck_keep(&cards, tapes(), &[], &opts(2)).unwrap().tapes.is_empty());
}

/// A freed tape that a card needs without naming it is an error that says so,
/// and `keep` helps.
#[test]
fn a_freed_tape_that_is_needed_again_gives_err() {
    let h2 = || vec![("tape20".to_string(), endf("n-001_H_002-ENDF8.0.endf"))];
    // the second HEATR leaves out its units: they are the ones of the first
    let heatr = "128 0 0 0 0 0/\n";
    let cards = format!(
        "reconr\n20 21\n'x' /\n128 /\n0.01 /\n0 /\nheatr\n20 21 22 /\n{heatr}moder\n22 -23\nheatr\n/\n{heatr}stop\n"
    );
    let all = run_deck(&cards, h2(), &opts(1)).unwrap();
    let e = error_of(run_deck_keep(&cards, h2(), &["tape22"], &opts(1)));
    assert_eq!((e.module.as_str(), e.exit_code), ("heatr", 2));
    assert!(e.message.contains("tape20 is needed again, but it was freed"), "{}", e.message);
    let kept = run_deck_keep(&cards, h2(), &["tape20", "tape21", "tape22"], &opts(1)).unwrap();
    assert_eq!(kept.tapes.keys().collect::<Vec<_>>(), ["tape21", "tape22"]);
    assert_eq!(mask_tape(&kept.tapes["tape22"].to_bytes()), mask_tape(&all.tapes["tape22"].to_bytes()));
}

/// An error in a module stops the deck: the error names the module, and the
/// tapes that the modules before it wrote are kept.
#[test]
fn an_error_in_a_deck_names_its_module() {
    let tapes = vec![("tape20".to_string(), endf("n-001_H_002-ENDF8.0.endf"))];
    let cards = "moder\n20 -21\nreconr\n-21 -22\n'x' /\n9999 /\n0.001 /\n0 /\nbroadr\n-21 -22 -23\nstop\n";
    let e = error_of(run_deck(cards, tapes, &opts(1)));
    assert_eq!((e.module.as_str(), e.exit_code), ("reconr", 77));
    assert!(e.message.starts_with("***error in "), "{}", e.message);
    assert!(e.tapes.contains_key("tape21"), "moder's tape is lost: {:?}", e.tapes.keys());
}

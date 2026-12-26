//! Tests of the typed functions (`rustjoy::api`).
//!
//! * Each function gives the same tape as the matching one-module deck
//!   through the `rustjoy` command, and its listing is the module part of
//!   the deck listing.
//! * The `pu241-unresr` example as function calls (moder, reconr, broadr,
//!   unresr) gives the NJOY2016 reference tapes.
//! * The nis deck (moder, reconr, broadr, unresr, heatr two times, gaspr) as
//!   function calls gives the same tapes as the deck.
//! * The examples of thermr, purr, leapr, mixr, resxsr, gaminr, dtfr and
//!   groupr as function calls give the NJOY2016 reference tapes of each
//!   deck; a free-gas thermr call, a groupr call with the flux calculator
//!   and powr calls give the same tapes as their decks.
//! * The `h2-errorr` example as function calls gives the NJOY2016
//!   reference tapes; errorr calls with more options give the same tapes
//!   as their decks.
//! * The `h2-matxsr` example as function calls gives the NJOY2016 reference
//!   tapes; a matxsr call with GAMINR data gives the same tape as its deck.
//! * The `pu241-wimsr` example as function calls gives the NJOY2016
//!   reference tapes; a wimsr call with the other options gives the same
//!   tape as its deck.
//! * The `pu241-ccccr` example as function calls gives the NJOY2016
//!   reference tapes; ccccr calls with the other options give the same
//!   tapes as their decks.
//! * The `h2-covr` example as function calls gives the NJOY2016 reference
//!   tapes; covr calls with more options give the same tapes as their
//!   decks.
//! * The `h2-viewr` example as function calls gives the NJOY2016 reference
//!   tapes (the first VIEWR run); viewr on a plot file written by hand gives the same tape as
//!   its deck.
//! * The `b10-plotr` example as function calls gives the NJOY2016 reference
//!   tapes; a plotr call with more options gives the same tape as its deck.
//! * The `h2-acer` example as function calls gives the NJOY2016 reference
//!   tapes; acer calls of each data type and options give the same tapes
//!   as their decks.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

mod common;
use common::{mask_tape, mask_text, sha256_hex};

use rustjoy::api::{
    self, AcerFast, AcerOpts, AcerOutput, AcerThermal, BroadrOpts, CcccrBrkoxs, CcccrChi, CcccrIsotope,
    CcccrIsotopeData, CcccrIsotxs, CcccrOpts, CcccrValues, CovrLibrary, CovrOpts, DataKind, DtfrOpts, ErrorrOpts,
    ErrorrTapes, GaminrOpts, GrouprFlux, GrouprOpts, HeatrOpts, LeaprOpts, LeaprTemp, MatxsrOpts, MatxsrTapes,
    MixrOpts, PlotrAxes, PlotrCurve, PlotrData, PlotrOpts, PlotrPage, PlotrTapeData, PowrFast, PowrLib, PowrOpts,
    PowrThermal, PurrOpts, ReconrOpts, ResxsrOpts, SelectOpts, TapeOutput, ThermrOpts, UnresrOpts, WimsrBurnup,
    WimsrGroups, WimsrOpts,
};
use rustjoy::deck::Options;
use rustjoy::tape::{Mode, Tape};

fn examples_dir() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("examples")
}

fn endf(file: &str) -> Tape {
    Tape::from_file(examples_dir().join("endf").join(file), Mode::Text).unwrap()
}

fn opts() -> Options {
    Options { threads: 2 }
}

/// Run `deck` with the `rustjoy` command in a new directory that holds
/// `inputs`. Returns the masked listing and the tapes that the run wrote.
fn run_deck(test: &str, deck: &str, inputs: &[(&str, &Tape)]) -> (Vec<u8>, BTreeMap<String, Vec<u8>>) {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("api_typed").join(test);
    if dir.exists() {
        // Only the work directory of this test from an earlier run.
        fs::remove_dir_all(&dir).unwrap();
    }
    fs::create_dir_all(&dir).unwrap();
    for (name, t) in inputs {
        t.to_file(dir.join(name)).unwrap();
    }
    fs::write(dir.join("input"), deck).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_rustjoy"))
        .current_dir(&dir)
        .env("NJOY_THREADS", "2")
        .stdin(fs::File::open(dir.join("input")).unwrap())
        .stdout(Stdio::null())
        .status()
        .unwrap();
    assert!(out.success(), "{}: the deck failed", test);
    let mut files = BTreeMap::new();
    for entry in fs::read_dir(&dir).unwrap() {
        let path = entry.unwrap().path();
        let name = path.file_name().unwrap().to_string_lossy().into_owned();
        if name.starts_with("tape") && !inputs.iter().any(|(n, _)| *n == name) {
            files.insert(name, mask_tape(&fs::read(&path).unwrap()));
        }
    }
    let listing = mask_text(&fs::read(dir.join("output")).unwrap());
    fs::remove_dir_all(&dir).unwrap();
    (listing, files)
}

/// The function tapes `outs` are the tapes that the deck wrote (and no
/// other), and the function `listing` is part of the deck listing.
fn check_tapes(test: &str, listing: &[u8], outs: &[(&str, &Tape)], deck: &str, inputs: &[(&str, &Tape)]) {
    let (deck_listing, files) = run_deck(test, deck, inputs);
    let mut names: Vec<&str> = outs.iter().map(|(n, _)| *n).collect();
    names.sort();
    assert_eq!(files.keys().map(|s| s.as_str()).collect::<Vec<_>>(), names, "{}: tapes of the deck", test);
    for (name, t) in outs {
        let t = mask_tape(&t.to_bytes());
        assert!(t == files[*name], "{}: {} is not the same as the deck", test, name);
        assert!(t.len() > 1000, "{}: {} is too short", test, name);
    }
    let l = mask_text(listing);
    assert!(!l.is_empty());
    assert!(
        deck_listing.windows(l.len()).any(|w| w == &l[..]),
        "{}: the listing is not part of the deck listing",
        test
    );
}

/// The function output `o` is the same as the one-module deck `module`
/// `cards`.
fn check_same_as_deck(test: &str, o: &TapeOutput, out: &str, module: &str, cards: &str, inputs: &[(&str, &Tape)]) {
    let deck = format!("{}\n{}stop\n", module, cards);
    check_tapes(test, &o.listing, &[(out, &o.tape)], &deck, inputs);
}

#[test]
fn to_binary_and_to_text() {
    let h2 = endf("n-001_H_002-ENDF8.0.endf");
    let b = api::to_binary(&h2, &opts()).unwrap();
    assert_eq!(b.tape.mode, Mode::Binary);
    check_same_as_deck("to_binary", &b, "tape21", "moder", "20 -21/\n", &[("tape20", &h2)]);
    let t = api::to_text(&b.tape, &opts()).unwrap();
    assert_eq!(t.tape.mode, Mode::Text);
    check_same_as_deck("to_text", &t, "tape21", "moder", "-20 21/\n", &[("tape20", &b.tape)]);
}

#[test]
fn select_materials() {
    let h2 = endf("n-001_H_002-ENDF8.0.endf");
    let b10 = api::to_binary(&endf("n-005_B_010-ENDF8.0.endf"), &opts()).unwrap().tape;
    let sel = SelectOpts {
        kind: DataKind::Endf,
        label: "h-2 and b-10, it's a test".into(),
        materials: vec![(0, 128), (1, 525)],
        output: Mode::Text,
    };
    let o = api::select_materials(&[&h2, &b10], &sel, &opts()).unwrap();
    check_same_as_deck(
        "select_materials",
        &o,
        "tape22",
        "moder",
        "1 22/\n'h-2 and b-10, it''s a test'/\n20 128/\n-21 525/\n0/\n",
        &[("tape20", &h2), ("tape21", &b10)],
    );
}

const PU241_LABEL: &str = "pendf tape for pu-241 from endf/b-vi.3";
const PU241_CARDS: [&str; 3] = [
    "94-pu-241 from endf/b-vi.3",
    "processed by the njoy nuclear data processing system",
    "see original endf/b-iv tape for details of evaluation",
];
const PU241_TEMPS: [f64; 3] = [293.6, 900.0, 2100.0];
const PU241_SIGZ: [f64; 7] = [1e10, 1e5, 1e4, 1000.0, 100.0, 10.0, 1.0];

fn pu241_reconr() -> ReconrOpts {
    ReconrOpts {
        label: PU241_LABEL.into(),
        cards: PU241_CARDS.iter().map(|s| s.to_string()).collect(),
        ..ReconrOpts::new(9443, 0.02)
    }
}

fn pu241_broadr() -> BroadrOpts {
    BroadrOpts { bootstrap: true, temp1: Some(0.0), ..BroadrOpts::new(9443, &PU241_TEMPS, 0.02) }
}

fn pu241_unresr() -> UnresrOpts {
    UnresrOpts { print: true, ..UnresrOpts::new(9443, &PU241_TEMPS, &PU241_SIGZ) }
}

/// reconr, broadr and unresr, each against its deck. The deck cards are
/// written by hand, as in `examples/pu241-unresr/input`.
#[test]
fn reconr_broadr_unresr_same_as_deck() {
    let e = endf("e6pu241c");
    let o = api::reconr(&e, &pu241_reconr(), &opts()).unwrap();
    let cards = format!(
        "20 -21/\n'{}'/\n9443 3/\n.02/\n'{}'/\n'{}'/\n'{}'/\n0/\n",
        PU241_LABEL, PU241_CARDS[0], PU241_CARDS[1], PU241_CARDS[2]
    );
    check_same_as_deck("reconr", &o, "tape21", "reconr", &cards, &[("tape20", &e)]);

    // the defaults written out give the same tape
    let o2 = api::reconr(
        &e,
        &ReconrOpts { tempr: Some(0.0), errmax: Some(0.2), errint: Some(0.02 / 20000.0), ..pu241_reconr() },
        &opts(),
    )
    .unwrap();
    assert!(o2.tape == o.tape);

    let pendf = o.tape;
    let b = api::broadr(&e, &pendf, &pu241_broadr(), &opts()).unwrap();
    check_same_as_deck(
        "broadr",
        &b,
        "tape22",
        "broadr",
        "20 -21 -22/\n9443 3 0 1 0/\n.02/\n293.6 900. 2100./\n0/\n",
        &[("tape20", &e), ("tape21", &pendf)],
    );

    let u = api::unresr(&e, &b.tape, &pu241_unresr(), &opts()).unwrap();
    check_same_as_deck(
        "unresr",
        &u,
        "tape22",
        "unresr",
        "20 -21 -22/\n9443 3 7 1/\n293.6 900 2100/\n1.e10 1.e5 1.e4 1000. 100. 10. 1/\n0/\n",
        &[("tape20", &e), ("tape21", &b.tape)],
    );
}

/// The masked SHA-256 and length of each tape in `examples/NAME/reference.txt`.
fn reference(name: &str) -> BTreeMap<String, (String, usize)> {
    let text = fs::read_to_string(common::reference_file(&examples_dir().join(name))).unwrap();
    let mut files = BTreeMap::new();
    for line in text.lines() {
        if let [hash, len, file] = line.split_whitespace().collect::<Vec<_>>().as_slice() {
            files.insert(file.to_string(), (hash.to_string(), len.parse().unwrap()));
        }
    }
    files
}

/// Check the tapes `tapes` (deck file name, tape) against
/// `examples/NAME/reference.txt`.
fn check_reference(name: &str, tapes: &[(&str, &Tape)]) {
    let refs = reference(name);
    for (file, t) in tapes {
        let b = mask_tape(&t.to_bytes());
        let (hash, len) = &refs[*file];
        assert_eq!((sha256_hex(&b), b.len()), (hash.clone(), *len), "{}: {}", name, file);
    }
}

/// A tape of `examples/NAME`.
fn example_tape(name: &str, file: &str) -> Tape {
    Tape::from_file(examples_dir().join(name).join(file), Mode::Text).unwrap()
}

/// The first four modules of `examples/pu241-unresr` as function calls give
/// the NJOY2016 tapes 21 to 24 of that deck.
#[test]
fn pu241_chain_gives_the_reference_tapes() {
    let refs = reference("pu241-unresr");
    let check = |file: &str, t: &Tape| {
        let b = mask_tape(&t.to_bytes());
        let (hash, len) = &refs[file];
        assert_eq!((sha256_hex(&b), b.len()), (hash.clone(), *len), "{}", file);
    };
    let e = endf("e6pu241c");
    let t21 = api::to_binary(&e, &opts()).unwrap().tape;
    check("tape21", &t21);
    let t22 = api::reconr(&t21, &pu241_reconr(), &opts()).unwrap().tape;
    check("tape22", &t22);
    let t23 = api::broadr(&t21, &t22, &pu241_broadr(), &opts()).unwrap().tape;
    check("tape23", &t23);
    let t24 = api::unresr(&t21, &t23, &pu241_unresr(), &opts()).unwrap().tape;
    check("tape24", &t24);
}

/// An error in a typed function is an `NjoyError`, as with `run_module`.
#[test]
fn typed_error() {
    let e = api::reconr(&endf("n-001_H_002-ENDF8.0.endf"), &ReconrOpts::new(9999, 0.001), &opts()).unwrap_err();
    assert_eq!((e.module.as_str(), e.exit_code), ("reconr", 77));
}

/// The heatr cards of the nis deck (`nisdata/decks.py`), and gaspr, each
/// against its deck.
#[test]
fn heatr_gaspr_same_as_deck() {
    let e = endf("n-050_Sn_119-ENDF8.0.endf");
    let pendf = api::reconr(&e, &ReconrOpts::new(5046, 0.01), &opts()).unwrap().tape;
    let o =
        HeatrOpts { local: true, iprint: 2, plot: true, ..HeatrOpts::new(5046, &[302, 303, 304, 318, 401, 403, 407]) };
    let h = api::heatr(&e, &pendf, &o, &opts()).unwrap();
    check_tapes(
        "heatr",
        &h.listing,
        &[("tape22", &h.tape), ("tape23", h.plot.as_ref().unwrap())],
        "heatr\n20 -21 -22 23\n5046 7 0 0 1 2/\n302 303 304 318 401 403 407/\nstop\n",
        &[("tape20", &e), ("tape21", &pendf)],
    );
    // a user Q value and the displacement energy, without a plot
    let o = HeatrOpts { q_values: vec![(102, 6.5e6)], ed: Some(25.0), ..HeatrOpts::new(5046, &[302, 444]) };
    let h = api::heatr(&e, &pendf, &o, &opts()).unwrap();
    assert!(h.plot.is_none());
    check_tapes(
        "heatr_q",
        &h.listing,
        &[("tape22", &h.tape)],
        "heatr\n20 -21 -22/\n5046 2 1 0 0 0 25/\n302 444/\n102/\n6.5e6/\nstop\n",
        &[("tape20", &e), ("tape21", &pendf)],
    );
    let g = api::gaspr(&e, &h.tape, &opts()).unwrap();
    check_same_as_deck("gaspr", &g, "tape22", "gaspr", "20 -21 -22\n", &[("tape20", &e), ("tape21", &h.tape)]);
}

/// The NJOY deck of nis (`nisdata/decks.py`, `njoy(mat)`), as in nis.
fn nis_deck(mat: i32, temperature: f64) -> String {
    format!(
        "moder\n20 -21\nreconr\n-21 -22\n'pendf for material {mat}'/\n{mat}/\n0.001/\n0/\nmoder\n-22 36\n\
         broadr\n-21 -22 -23\n{mat} 1/\n0.001/\n{temperature}/\n0/\n\
         unresr\n-21 -23 -24\n{mat} 1 1 0/\n{temperature}/\n1.e+10/\n0/\nmoder\n-24 32\n\
         heatr\n-21 -24 -26 30\n{mat} 7 0 0 1 2/\n302 303 304 318 401 403 407/\n\
         heatr\n-21 -26 -27 33\n{mat} 6 0 0 1 2/\n442 443 444 445 446 447/\n\
         gaspr\n-21 -27 -29\nmoder\n-29 35/\nstop\n"
    )
}

/// The whole nis deck as function calls gives the same tapes as the deck
/// through the `rustjoy` command (the final PENDF tape is tape35).
#[test]
fn nis_deck_as_function_calls() {
    let (mat, temperature) = (5046, 293.6);
    let e = endf("n-050_Sn_119-ENDF8.0.endf");
    let o = opts();
    let t21 = api::to_binary(&e, &o).unwrap();
    let t22 = api::reconr(
        &t21.tape,
        &ReconrOpts { label: format!("pendf for material {}", mat), ..ReconrOpts::new(mat, 0.001) },
        &o,
    )
    .unwrap();
    let t36 = api::to_text(&t22.tape, &o).unwrap();
    let t23 = api::broadr(&t21.tape, &t22.tape, &BroadrOpts::new(mat, &[temperature], 0.001), &o).unwrap();
    let t24 = api::unresr(&t21.tape, &t23.tape, &UnresrOpts::new(mat, &[temperature], &[1e10]), &o).unwrap();
    let t32 = api::to_text(&t24.tape, &o).unwrap();
    let h1 =
        HeatrOpts { local: true, iprint: 2, plot: true, ..HeatrOpts::new(mat, &[302, 303, 304, 318, 401, 403, 407]) };
    let t26 = api::heatr(&t21.tape, &t24.tape, &h1, &o).unwrap();
    let h2 = HeatrOpts { local: true, iprint: 2, plot: true, ..HeatrOpts::new(mat, &[442, 443, 444, 445, 446, 447]) };
    let t27 = api::heatr(&t21.tape, &t26.tape, &h2, &o).unwrap();
    let t29 = api::gaspr(&t21.tape, &t27.tape, &o).unwrap();
    let t35 = api::to_text(&t29.tape, &o).unwrap();

    let (_, files) = run_deck("nis", &nis_deck(mat, temperature), &[("tape20", &e)]);
    let tapes: [(&str, &Tape); 12] = [
        ("tape21", &t21.tape),
        ("tape22", &t22.tape),
        ("tape23", &t23.tape),
        ("tape24", &t24.tape),
        ("tape26", &t26.tape),
        ("tape27", &t27.tape),
        ("tape29", &t29.tape),
        ("tape30", t26.plot.as_ref().unwrap()),
        ("tape32", &t32.tape),
        ("tape33", t27.plot.as_ref().unwrap()),
        ("tape35", &t35.tape),
        ("tape36", &t36.tape),
    ];
    let names: Vec<&str> = tapes.iter().map(|(n, _)| *n).collect();
    assert_eq!(files.keys().map(|s| s.as_str()).collect::<Vec<_>>(), names);
    for (name, t) in tapes {
        assert!(mask_tape(&t.to_bytes()) == files[name], "{} is not the same as the deck", name);
    }
}

/// `examples/zrh-thermr` as function calls gives the NJOY2016 tapes.
#[test]
fn zrh_thermr_gives_the_reference_tapes() {
    let o = opts();
    let t21 = api::to_binary(&example_tape("zrh-thermr", "tape20"), &o).unwrap().tape;
    let t31 = api::to_binary(&example_tape("zrh-thermr", "tape30"), &o).unwrap().tape;
    let r = ReconrOpts { label: "reconr/pendf tape for 4025".into(), ..ReconrOpts::new(4025, 0.001) };
    let t22 = api::reconr(&t21, &r, &o).unwrap().tape;
    let t23 = api::broadr(&t21, &t22, &BroadrOpts::new(4025, &[296.0], 0.001), &o).unwrap().tape;
    let th = ThermrOpts {
        mat_thermal: 58,
        mat: 4025,
        nbin: 20,
        temperatures: vec![296.0],
        iinc: 2,
        icoh: 0,
        iform: Some(0),
        natom: Some(1),
        mtref: 227,
        iprint: 2,
        tol: 0.001,
        emax: 1.00022,
    };
    let t24 = api::thermr(Some(&t31), &t23, &th, &o).unwrap().tape;
    let t25 = api::thermr(Some(&t31), &t23, &ThermrOpts { iform: Some(1), ..th }, &o).unwrap().tape;
    let t34 = api::to_text(&t24, &o).unwrap().tape;
    check_reference(
        "zrh-thermr",
        &[
            ("tape21", &t21),
            ("tape22", &t22),
            ("tape23", &t23),
            ("tape24", &t24),
            ("tape25", &t25),
            ("tape31", &t31),
            ("tape34", &t34),
        ],
    );
}

/// thermr for a free gas (no thermal tape) against its deck; `iform` and
/// `natom` are left out of the card.
#[test]
fn thermr_free_gas_same_as_deck() {
    let e = endf("n-001_H_002-ENDF8.0.endf");
    let o = opts();
    let p = api::reconr(&e, &ReconrOpts::new(128, 0.001), &o).unwrap().tape;
    let p = api::broadr(&e, &p, &BroadrOpts::new(128, &[296.0], 0.001), &o).unwrap().tape;
    let th = ThermrOpts {
        mat: 128,
        nbin: 8,
        temperatures: vec![296.0],
        iinc: 1,
        mtref: 221,
        tol: 0.001,
        emax: 4.0,
        ..Default::default()
    };
    let t = api::thermr(None, &p, &th, &o).unwrap();
    check_same_as_deck(
        "thermr",
        &t,
        "tape22",
        "thermr",
        "0 -21 -22/\n0 128 8 1 1 0,,,221 0/\n296/\n.001 4/\n",
        &[("tape21", &p)],
    );
}

/// `examples/sn119-purr` as function calls gives the NJOY2016 tapes.
#[test]
fn sn119_purr_gives_the_reference_tapes() {
    let o = opts();
    let t21 = api::to_binary(&example_tape("sn119-purr", "tape20"), &o).unwrap().tape;
    let r = ReconrOpts { label: "reconr/pendf tape for 5046".into(), ..ReconrOpts::new(5046, 0.001) };
    let t22 = api::reconr(&t21, &r, &o).unwrap().tape;
    let t23 = api::broadr(&t21, &t22, &BroadrOpts::new(5046, &[293.6], 0.001), &o).unwrap().tape;
    let t24 = api::purr(&t21, &t23, &PurrOpts::new(5046, &[293.6], &[1e10], 20, 4), &o).unwrap().tape;
    let t34 = api::to_text(&t24, &o).unwrap().tape;
    check_reference(
        "sn119-purr",
        &[("tape21", &t21), ("tape22", &t22), ("tape23", &t23), ("tape24", &t24), ("tape34", &t34)],
    );
}

/// The leapr options of `examples/parah-leapr`: the lists and comments are
/// read from the deck.
fn parah_leapr() -> LeaprOpts {
    let deck = fs::read_to_string(examples_dir().join("parah-leapr").join("input")).unwrap();
    let lines: Vec<&str> = deck.lines().collect();
    let start = lines.iter().position(|l| l.trim() == "59 105/").unwrap() + 1;
    let first_comment = lines.iter().position(|l| l.trim_start().starts_with("' para-h")).unwrap();
    let text = lines[start..first_comment].join(" ").replace('/', " / ");
    let mut tok = text.split_whitespace();
    let mut list = |n: usize| -> Vec<f64> {
        let v: Vec<f64> = (0..n).map(|_| tok.next().unwrap().parse().unwrap()).collect();
        assert_eq!(tok.next(), Some("/"));
        v
    };
    let alpha = list(59);
    let beta = list(105);
    assert_eq!(list(1), [20.0]);
    assert_eq!(list(2), [0.00025, 48.0]);
    let rho = list(48);
    assert_eq!(list(3), [0.025, 40.0, 0.475]);
    assert_eq!(list(1), [0.0]);
    assert_eq!(list(2), [301.0, 0.05]);
    let ska = list(301);
    let comments: Vec<String> = lines[first_comment..]
        .iter()
        .take_while(|l| l.trim() != "/")
        .map(|l| {
            let l = l.trim();
            l[1..l.len() - 2].to_string()
        })
        .collect();
    assert_eq!(comments.len(), 17);
    LeaprOpts {
        title: "para hydrogen at 20k".into(),
        iprint: 2,
        mat: 2,
        za: 1001.0,
        smin: 2e-38,
        awr: 0.99917,
        spr: 20.478,
        npr: 2,
        ncold: 2,
        alpha,
        beta,
        temperatures: vec![LeaprTemp {
            temperature: 20.0,
            delta: 0.00025,
            rho,
            twt: 0.025,
            c: 40.0,
            tbeta: 0.475,
            dka: 0.05,
            ska,
            ..Default::default()
        }],
        comments,
        output: Mode::Text,
        ..Default::default()
    }
}

/// `examples/parah-leapr` as a function call gives the NJOY2016 tape; a
/// binary output tape gives the same tape after `to_text`.
#[test]
fn parah_leapr_gives_the_reference_tape() {
    let o = opts();
    let l = parah_leapr();
    let t = api::leapr(&l, &o).unwrap().tape;
    assert_eq!(t.mode, Mode::Text);
    check_reference("parah-leapr", &[("tape20", &t)]);
    let b = api::leapr(&LeaprOpts { output: Mode::Binary, ..l }, &o).unwrap().tape;
    assert_eq!(b.mode, Mode::Binary);
    assert!(api::to_text(&b, &o).unwrap().tape == t);
}

/// `examples/mixr-h2-b10` as function calls gives the NJOY2016 tapes.
#[test]
fn mixr_gives_the_reference_tapes() {
    let o = opts();
    let pendf = |file: &str, mat: i32, label: &str| {
        let r = ReconrOpts { label: label.into(), output: Mode::Text, ..ReconrOpts::new(mat, 0.001) };
        api::reconr(&example_tape("mixr-h2-b10", file), &r, &o).unwrap().tape
    };
    let t21 = pendf("tape20", 128, "pendf tape for h-2");
    let t31 = pendf("tape30", 525, "pendf tape for b-10");
    let m = MixrOpts {
        mts: vec![1, 2, 102],
        materials: vec![(128, 0.99), (525, 0.01)],
        temperature: 0.0,
        mat: 9999,
        za: 0.0,
        awr: 1.0,
        description: "99% h-2 and 1% b-10 (atom fractions)".into(),
        output: Mode::Text,
    };
    let t40 = api::mixr(&[&t21, &t31], &m, &o).unwrap().tape;
    check_reference("mixr-h2-b10", &[("tape21", &t21), ("tape31", &t31), ("tape40", &t40)]);
}

/// `examples/sn119-resxsr` as function calls gives the NJOY2016 tapes.
#[test]
fn resxsr_gives_the_reference_tapes() {
    let o = opts();
    let e = example_tape("sn119-resxsr", "tape20");
    let r = ReconrOpts { label: "pendf tape for sn-119".into(), output: Mode::Text, ..ReconrOpts::new(5046, 0.001) };
    let t21 = api::reconr(&e, &r, &o).unwrap().tape;
    let b = BroadrOpts { temp1: Some(0.0), ..BroadrOpts::new(5046, &[293.6, 600.0], 0.001) };
    let t22 = api::broadr(&e, &t21, &b, &o).unwrap().tape;
    let x = ResxsrOpts {
        materials: vec![("sn119".into(), 5046, 0)],
        maxt: 2,
        efirst: 1.0,
        elast: 1000.0,
        eps: 0.001,
        user: "rustjoy example".into(),
        version: 1,
        text: vec!["sn-119 from endf/b-viii.0".into()],
    };
    let t30 = api::resxsr(&[&t22], &x, &o).unwrap().tape;
    assert_eq!(t30.mode, Mode::Binary);
    check_reference("sn119-resxsr", &[("tape21", &t21), ("tape22", &t22), ("tape30", &t30)]);
}

/// `examples/photon-gaminr` as function calls (reconr with two materials
/// through `run_module`, then gaminr and dtfr) gives the NJOY2016 tapes.
#[test]
fn photon_gaminr_dtfr_give_the_reference_tapes() {
    let o = opts();
    let cards = "30 31/\n'pendf tape for photon interaction cross sections from dlc7e'/\n\
                 1 1 0/\n.001/\n'1-hydrogen'/\n92 1 0/\n.001/\n'92-uranium'/\n0/\n";
    let mut r = rustjoy::deck::run_module(
        "reconr",
        cards,
        [("tape30".to_string(), example_tape("photon-gaminr", "tape30"))],
        &o,
    )
    .unwrap();
    let t31 = r.tapes.remove("tape31").unwrap();
    let g = GaminrOpts {
        materials: vec![1, 92],
        igg: 3,
        iwt: 3,
        lord: 4,
        iprint: 1,
        title: "12 group photon interaction library".into(),
        output: Mode::Text,
        ..Default::default()
    };
    let t33 = api::gaminr(&example_tape("photon-gaminr", "tape32"), &t31, &g, &o).unwrap().tape;
    let d = DtfrOpts {
        iprint: 1,
        ifilm: 1,
        nlmax: 5,
        ng: 12,
        iptotl: 4,
        ipingp: 5,
        itabl: 16,
        edit_names: vec!["pheat".into()],
        edits: vec![(1, 621, 1)],
        materials: vec![("h".into(), 1, 1, 0.0), ("u".into(), 92, 1, 0.0)],
        plot: true,
        ..Default::default()
    };
    let r = api::dtfr(&t33, Some(&t31), &d, &o).unwrap();
    let t36 = r.plot.unwrap();
    check_reference("photon-gaminr", &[("tape31", &t31), ("tape33", &t33), ("tape34", &r.tape), ("tape36", &t36)]);
}

/// `examples/h2-matxsr` as function calls gives the NJOY2016 tapes.
#[test]
fn h2_matxsr_gives_the_reference_tapes() {
    let o = opts();
    let t21 = api::to_binary(&example_tape("h2-matxsr", "tape20"), &o).unwrap().tape;
    let r = ReconrOpts { label: "pendf for h-2 matxsr example".into(), ..ReconrOpts::new(128, 0.01) };
    let t22 = api::reconr(&t21, &r, &o).unwrap().tape;
    let t23 = api::broadr(&t21, &t22, &BroadrOpts::new(128, &[300.0, 600.0], 0.01), &o).unwrap().tape;
    let g = GrouprOpts {
        mat: 128,
        ign: 3,
        igg: 3,
        iwt: 6,
        lord: 3,
        title: "h-2 30 neutron and 12 photon groups".into(),
        temperatures: vec![300.0, 600.0],
        sigma_zeros: vec![1e10],
        reactions: vec![(3, None, String::new()), (6, None, String::new()), (16, None, String::new())],
        output: Mode::Binary,
        ..Default::default()
    };
    let t24 = api::groupr(&t21, &t23, &g, &o).unwrap().tape;
    let m = MatxsrOpts {
        version: 1,
        user: "rustjoy example".into(),
        text: vec!["h-2 from endf/b-viii.0".into()],
        particles: vec![("n".into(), 30), ("g".into(), 12)],
        data_types: vec![("nscat".into(), 0, 0), ("ng".into(), 0, 1)],
        materials: vec![("h2".into(), 128, None)],
        output: Mode::Text,
    };
    let tapes = MatxsrTapes { neutron: Some(&t24), ..Default::default() };
    let t25 = api::matxsr(&tapes, &m, &o).unwrap().tape;
    let t26 = api::matxsr(&tapes, &MatxsrOpts { output: Mode::Binary, ..m }, &o).unwrap().tape;
    check_reference(
        "h2-matxsr",
        &[("tape21", &t21), ("tape22", &t22), ("tape23", &t23), ("tape24", &t24), ("tape25", &t25), ("tape26", &t26)],
    );
}

/// matxsr with a GAMINR tape and the MAT number of the photoatomic data
/// gives the same tape as its deck, and so does a run that stops.
#[test]
fn matxsr_with_photoatomic_data_gives_the_tape_of_its_deck() {
    let o = opts();
    let e = example_tape("photon-gaminr", "tape30");
    let p = api::reconr(&e, &ReconrOpts::new(92, 0.01), &o).unwrap().tape;
    let g = GaminrOpts { materials: vec![92], igg: 3, iwt: 3, lord: 3, ..Default::default() };
    let gam = api::gaminr(&example_tape("photon-gaminr", "tape32"), &p, &g, &o).unwrap().tape;
    let m = MatxsrOpts {
        particles: vec![("g".into(), 12)],
        data_types: vec![("gscat".into(), 0, 0)],
        materials: vec![("u".into(), 9228, Some(92))],
        output: Mode::Text,
        ..Default::default()
    };
    let tapes = MatxsrTapes { photoatomic: Some(&gam), ..Default::default() };
    let t = api::matxsr(&tapes, &m, &o).unwrap().tape;
    let deck = "matxsr\n 0 -21 28/\n 0 ' '/\n 1 1 0 1/\n 'g'/\n 12/\n 'gscat'/\n 1/\n 1/\n 'u' 9228 92/\nstop\n";
    let (_, d) = run_deck("matxsr", deck, &[("tape21", &gam)]);
    assert!(t.to_bytes() == d["tape28"]);
    assert!(t.to_bytes().windows(5).any(|w| w == b"gwt0 "));
    // the default MAT of the photoatomic data (9200) is not on the tape
    let bad = MatxsrOpts { materials: vec![("u".into(), 9228, None)], ..m };
    assert!(api::matxsr(&tapes, &bad, &o).is_err());
}

/// `examples/pu241-ccccr` as function calls gives the NJOY2016 tapes, and
/// ccccr with the other options gives the tapes of its decks.
#[test]
fn pu241_ccccr_gives_the_reference_tapes() {
    let o = opts();
    let temps = [300.0, 900.0];
    let sigz = [1e10, 1000.0, 100.0];
    let t21 = api::to_binary(&example_tape("pu241-ccccr", "tape20"), &o).unwrap().tape;
    let r = ReconrOpts { label: "pendf for pu-241 ccccr example".into(), ..ReconrOpts::new(9443, 0.02) };
    let t22 = api::reconr(&t21, &r, &o).unwrap().tape;
    let t23 = api::broadr(&t21, &t22, &BroadrOpts::new(9443, &temps, 0.02), &o).unwrap().tape;
    let t24 = api::unresr(&t21, &t23, &UnresrOpts::new(9443, &temps, &sigz), &o).unwrap().tape;
    let mt = |mf: i32, mt: Option<i32>| (mf, mt, String::new());
    let g = GrouprOpts {
        mat: 9443,
        ign: 3,
        iwt: 5,
        lord: 1,
        iprint: 0,
        title: "pu-241 30 groups for ccccr".into(),
        temperatures: temps.to_vec(),
        sigma_zeros: sigz.to_vec(),
        reactions: vec![
            mt(3, None),
            mt(3, Some(251)),
            mt(3, Some(252)),
            mt(3, Some(259)),
            mt(3, Some(452)),
            mt(3, Some(455)),
            mt(5, Some(455)),
            mt(6, None),
        ],
        output: Mode::Binary,
        ..Default::default()
    };
    let t25 = api::groupr(&t21, &t24, &g, &o).unwrap().tape;

    let isotope = CcccrIsotope {
        name: "pu241".into(),
        absolute: "pu241".into(),
        source: "endfb6".into(),
        id: "9443".into(),
        mat: 9443,
        xspo: 11.5,
    };
    let data = CcccrIsotopeData {
        kbr: 0,
        amass: 239.053,
        efiss: 3.24e-11,
        ecapt: 1.01e-12,
        temp: 300.0,
        sigpot: 1e10,
        adens: 0.0,
    };
    let isotxs = CcccrIsotxs { nsblok: 1, maxup: 0, maxdn: 30, chi: CcccrChi::Flux, data: vec![data] };
    let list = |v: &[f64]| CcccrValues::List(v.to_vec());
    let a = CcccrOpts {
        print: true,
        version: 1,
        user: "rustjoy".into(),
        title: "pu-241 from endf/b-vi".into(),
        ngroup: 30,
        maxord: 1,
        isotopes: vec![isotope.clone()],
        isotxs: Some(isotxs.clone()),
        brkoxs: Some(CcccrBrkoxs { temperatures: list(&temps), sigma_zeros: list(&sigz[1..]) }),
        dlayxs: true,
        ..Default::default()
    };
    let flux: Vec<f64> = (0..30).map(|i| if i < 10 { 1.0 } else { 0.5 }).collect();
    let b = CcccrOpts {
        title: "chi from an input flux".into(),
        ngroup: 30,
        maxord: 1,
        ifopt: 2,
        isotopes: vec![isotope],
        isotxs: Some(CcccrIsotxs { chi: CcccrChi::InputFlux(flux), ..isotxs.clone() }),
        ..Default::default()
    };
    let ra = api::ccccr(&t25, &a, &o).unwrap();
    let rb = api::ccccr(&t25, &b, &o).unwrap();
    assert!(rb.brkoxs.is_none() && rb.dlayxs.is_none());
    check_reference(
        "pu241-ccccr",
        &[
            ("tape21", &t21),
            ("tape22", &t22),
            ("tape23", &t23),
            ("tape24", &t24),
            ("tape25", &t25),
            ("tape26", ra.isotxs.as_ref().unwrap()),
            ("tape27", ra.brkoxs.as_ref().unwrap()),
            ("tape28", ra.dlayxs.as_ref().unwrap()),
            ("tape29", rb.isotxs.as_ref().unwrap()),
        ],
    );

    // the first temperatures and sigma zeros of the tape
    let c = CcccrOpts {
        isotxs: None,
        brkoxs: Some(CcccrBrkoxs { temperatures: CcccrValues::First(1), sigma_zeros: CcccrValues::First(3) }),
        dlayxs: false,
        ..a.clone()
    };
    let r = api::ccccr(&t25, &c, &o).unwrap();
    let id = "'pu241' 'pu241' 'endfb6' '9443' 9443 11.5/";
    let deck =
        format!("ccccr\n-20 0 22 0/\n1 1 'rustjoy'/\n'pu-241 from endf/b-vi'/\n30 0 1 1 1/\n{id}\n-1 -3/\nstop\n");
    check_tapes("ccccr_brkoxs", &r.listing, &[("tape22", &r.brkoxs.unwrap())], &deck, &[("tape20", &t25)]);

    // NJOY2016 crashes for a spectrum matrix from a constant spectrum; this
    // is an error, not a panic
    let mut groups = vec![1; 15];
    groups.resize(30, 2);
    let d = CcccrOpts { isotxs: Some(CcccrIsotxs { chi: CcccrChi::Matrix(groups), ..isotxs.clone() }), ..b.clone() };
    assert!(api::ccccr(&t25, &d, &o).is_err());

    // the checks
    let err = |x: CcccrOpts| x.check().unwrap_err();
    assert_eq!(a.check(), Ok(()));
    assert_eq!(err(CcccrOpts { isotopes: vec![], ..a.clone() }), "1 to 200 isotopes");
    assert_eq!(err(CcccrOpts { ngroup: 0, ..a.clone() }), "the number of groups must be 1 or more");
    assert_eq!(err(CcccrOpts { isotxs: None, ..b.clone() }), "no output file");
    let with = |x: CcccrIsotxs| CcccrOpts { isotxs: Some(x), ..a.clone() };
    assert!(err(with(CcccrIsotxs { data: vec![], ..isotxs.clone() })).contains("each isotope"));
    assert!(err(with(CcccrIsotxs { nsblok: 0, ..isotxs.clone() })).contains("blocks"));
    assert!(err(with(CcccrIsotxs { chi: CcccrChi::InputFlux(vec![1.0]), ..isotxs.clone() })).contains("each group"));
    assert!(err(with(CcccrIsotxs { chi: CcccrChi::Matrix(vec![1; 30]), ..isotxs.clone() })).contains("spectra"));
    let none = CcccrBrkoxs { temperatures: CcccrValues::First(0), sigma_zeros: CcccrValues::First(1) };
    assert!(err(CcccrOpts { brkoxs: Some(none), ..a.clone() }).contains("1 to 20"));
}

/// `examples/pu241-wimsr` as function calls gives the NJOY2016 tapes, and
/// wimsr with the other options gives the tapes of its decks.
#[test]
fn pu241_wimsr_gives_the_reference_tapes() {
    let o = opts();
    let temps = [300.0, 900.0];
    let sigz = [1e10, 1000.0, 100.0];
    let t21 = api::to_binary(&example_tape("pu241-wimsr", "tape20"), &o).unwrap().tape;
    let r = ReconrOpts { label: "pendf for pu-241 wimsr example".into(), ..ReconrOpts::new(9443, 0.02) };
    let t22 = api::reconr(&t21, &r, &o).unwrap().tape;
    let t23 = api::broadr(&t21, &t22, &BroadrOpts::new(9443, &temps, 0.02), &o).unwrap().tape;
    let t24 = api::unresr(&t21, &t23, &UnresrOpts::new(9443, &temps, &sigz), &o).unwrap().tape;
    let th = ThermrOpts {
        mat_thermal: 0,
        mat: 9443,
        nbin: 8,
        temperatures: temps.to_vec(),
        iinc: 1,
        icoh: 0,
        iform: Some(0),
        natom: Some(1),
        mtref: 221,
        iprint: 0,
        tol: 0.05,
        emax: 4.2,
    };
    let t25 = api::thermr(None, &t24, &th, &o).unwrap().tape;
    let mt = |mf: i32, mt: Option<i32>| (mf, mt, String::new());
    let g = GrouprOpts {
        mat: 9443,
        ign: 9,
        iwt: 5,
        lord: 1,
        iprint: 0,
        title: "pu-241 69 groups for wims".into(),
        temperatures: temps.to_vec(),
        sigma_zeros: sigz.to_vec(),
        reactions: vec![mt(3, None), mt(3, Some(221)), mt(3, Some(452)), mt(6, None), mt(6, Some(221))],
        output: Mode::Binary,
        ..Default::default()
    };
    let t26 = api::groupr(&t21, &t25, &g, &o).unwrap().tape;
    let one = [1.0; 13];
    let burnup = WimsrBurnup::Data {
        efiss: 3.24e-11,
        capture: (9444, 1.0),
        decay: (9543, 1.53e-9),
        fission: vec![(4149, 0.05)],
    };
    let d =
        WimsrOpts { iprint: 1, burnup, ires: 2, sigp: 11.5, mti: 221, isof: 1, ..WimsrOpts::new(9443, 9443.1, &one) };
    let e = WimsrOpts { iverw: 5, ntemp: 1, sigp: 11.5, mti: 221, ip1opt: 0, ..WimsrOpts::new(9443, 9443.2, &one) };
    let t27 = api::wimsr(&t26, &d, &o).unwrap().tape;
    let t28 = api::wimsr(&t26, &e, &o).unwrap().tape;
    check_reference(
        "pu241-wimsr",
        &[
            ("tape21", &t21),
            ("tape22", &t22),
            ("tape23", &t23),
            ("tape24", &t24),
            ("tape25", &t25),
            ("tape26", &t26),
            ("tape27", &t27),
            ("tape28", &t28),
        ],
    );

    // card 2a, the current spectrum, no burnup data, a fission product
    let x = WimsrOpts {
        iprint: 2,
        groups: Some(WimsrGroups { ngnd: 69, nfg: 14, nrg: 3, igref: Some(13) }),
        burnup: WimsrBurnup::Suppress,
        ntemp: 1,
        nsigz: 2,
        sgref: 1000.0,
        ires: 1,
        mti: 221,
        inorf: 1,
        ifprod: 1,
        p1flx: vec![1.0, 1.5, 2.0, 2.5, 3.0, 3.5],
        ..WimsrOpts::new(9443, 41.0, &[0.5, 0.25, 0.125])
    };
    let r = api::wimsr(&t26, &x, &o).unwrap();
    let cards = "-20 21/\n2 4 9/\n69 14 3 13/\n9443 0 41. -1/\n1 2 1000. 1 0. 221 0 1 1 0 1 6/\n.5 .25 .125/\n\
                 1. 1.5 2. 2.5 3. 3.5/\n";
    check_same_as_deck("wimsr", &r, "tape21", "wimsr", cards, &[("tape20", &t26)]);
    // a material that is not on the tape
    assert!(api::wimsr(&t26, &WimsrOpts::new(9999, 1.0, &one), &o).is_err());
}

/// The 141 group bounds of `examples/fe-groupr/input`.
fn fe_groups() -> Vec<f64> {
    let text = fs::read_to_string(examples_dir().join("fe-groupr").join("input")).unwrap();
    let mut lines = text.lines().skip_while(|l| l.trim() != "140 /").skip(1);
    let mut v = Vec::new();
    for l in &mut lines {
        v.extend(l.trim_end_matches(" /").split_whitespace().map(|x| x.parse::<f64>().unwrap()));
        if l.ends_with('/') {
            break;
        }
    }
    assert_eq!(v.len(), 141);
    v
}

/// `examples/fe-groupr` as function calls gives the NJOY2016 tapes.
#[test]
fn fe_groupr_gives_the_reference_tapes() {
    let o = opts();
    let t21 = api::to_binary(&example_tape("fe-groupr", "tape20"), &o).unwrap().tape;
    let r = ReconrOpts { label: "PENDF for data from IRDF2".into(), ..ReconrOpts::new(2600, 0.1) };
    let t22 = api::reconr(&t21, &r, &o).unwrap().tape;
    let b = BroadrOpts {
        temp1: Some(293.6),
        thnmax: Some(6e7),
        errmax: Some(0.003),
        ..BroadrOpts::new(2600, &[300.0], 0.001)
    };
    let t23 = api::broadr(&t21, &t22, &b, &o).unwrap().tape;
    let g = GrouprOpts {
        mat: 2600,
        ign: 1,
        igg: 0,
        iwt: 2,
        lord: 0,
        title: "Fe Reactions".into(),
        temperatures: vec![300.0],
        sigma_zeros: vec![1e10],
        neutron_groups: fe_groups(),
        reactions: vec![(10, None, String::new())],
        output: Mode::Text,
        ..Default::default()
    };
    let t31 = api::groupr(&t21, &t23, &g, &o).unwrap().tape;
    let names = [
        (40240510, "(n,x) 24051 production"),
        (40250540, "(n,x) 25054 production"),
        (40250560, "(n,x) 25056 production"),
        (40260530, "(n,x) 26053 production"),
    ];
    let g2 = GrouprOpts { reactions: names.iter().map(|&(mf, n)| (mf, Some(5), n.to_string())).collect(), ..g };
    let t32 = api::groupr(&t21, &t23, &g2, &o).unwrap().tape;
    check_reference(
        "fe-groupr",
        &[("tape21", &t21), ("tape22", &t22), ("tape23", &t23), ("tape31", &t31), ("tape32", &t32)],
    );
}

/// The H-2 PENDF tape at 300 K (binary), from the ENDF tape (binary).
fn h2_pendf(o: &Options) -> (Tape, Tape) {
    let e = api::to_binary(&endf("n-001_H_002-ENDF8.0.endf"), o).unwrap().tape;
    let p = api::reconr(&e, &ReconrOpts::new(128, 0.005), o).unwrap().tape;
    let p = api::broadr(&e, &p, &BroadrOpts::new(128, &[300.0], 0.005), o).unwrap().tape;
    (e, p)
}

/// A groupr call with gamma groups, the flux calculator and a read-in
/// weight function gives the same tape as its deck.
#[test]
fn groupr_flux_calculator_same_as_deck() {
    let o = opts();
    let (e, p) = h2_pendf(&o);
    let g = GrouprOpts {
        mat: 128,
        ign: 3,
        igg: 1,
        iwt: -4,
        lord: 1,
        iprint: 0,
        title: "h-2 flux".into(),
        temperatures: vec![300.0],
        sigma_zeros: vec![1e10, 10.0],
        gamma_groups: vec![1e4, 1e6, 2e7],
        weight: vec![0.1, 0.025, 8.2e5, 1.4e6],
        flux: Some(GrouprFlux { fehi: 1e4, sigpot: 3.4, nflmax: 2000, ..Default::default() }),
        reactions: vec![(3, None, String::new()), (6, Some(2), "elastic".into()), (16, Some(102), "gamma".into())],
        ..Default::default()
    };
    let r = api::groupr(&e, &p, &g, &o).unwrap();
    let cards = "-20 -21 0 -22/\n128 3 1 -4 1 1 2 0/\n'h-2 flux'/\n300/\n1e10 10/\n2/\n1e4 1e6 2e7/\n\
                 1e4 3.4 2000 0/\n.1 .025 8.2e5 1.4e6/\n3/\n6 2 'elastic'/\n16 102 'gamma'/\n0/\n0/\n";
    check_same_as_deck("groupr_flux", &r, "tape22", "groupr", cards, &[("tape20", &e), ("tape21", &p)]);
}

/// The H-2 GENDF tape in the group structure `ign` (binary), for powr.
fn h2_gendf(ign: i32, o: &Options) -> Tape {
    let (e, p) = h2_pendf(o);
    let g = GrouprOpts {
        mat: 128,
        ign,
        iwt: 3,
        lord: 1,
        iprint: 0,
        title: "gendf".into(),
        temperatures: vec![300.0],
        sigma_zeros: vec![1e10],
        reactions: vec![(3, None, String::new()), (6, None, String::new())],
        ..Default::default()
    };
    api::groupr(&e, &p, &g, o).unwrap().tape
}

/// powr calls (the fast, thermal and CPM libraries) give the same tapes as
/// their decks.
#[test]
fn powr_same_as_deck() {
    let o = opts();
    let g = h2_gendf(6, &o);
    let f = PowrOpts {
        lib: PowrLib::Fast(vec![PowrFast {
            mat: 128,
            name: "h2".into(),
            fission_spectrum: "none".into(),
            ..Default::default()
        }]),
        iprint: 1,
        iclaps: 0,
    };
    let r = api::powr(&g, &f, &o).unwrap();
    let cards = "-20 21/\n1 1 0/\n128 300./\n'h2'/\n'none'/\n0/\n";
    check_same_as_deck("powr_fast", &r, "tape21", "powr", cards, &[("tape20", &g)]);

    let g = h2_gendf(8, &o);
    let t = PowrOpts {
        lib: PowrLib::Thermal(vec![
            PowrThermal {
                mat: 128,
                name: "h2".into(),
                itrc: 1,
                mti: 2,
                values: vec![0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.0],
                ..Default::default()
            },
            PowrThermal { mat: 128, name: "h2 again".into(), mti: 2, ..Default::default() },
        ]),
        iprint: 1,
        iclaps: 0,
    };
    let r = api::powr(&g, &t, &o).unwrap();
    let cards = "-20 21/\n2 1/\n128 300 'h2'/\n1 2 0/\n.1 .2 .3 .4 .5 .6 .7 0./\n\
                 128 300 'h2 again'/\n0 2 0/\n/\n0/\n";
    check_same_as_deck("powr_thermal", &r, "tape21", "powr", cards, &[("tape20", &g)]);

    let g = h2_gendf(9, &o);
    let cpm = "1 20260101 1 0 1 1 0/\n128/\n1 0 0 1.e10 1 3.4/\n2 1/\n92235/\n54135 2.1e-5 .065/\n\
               53135 2.9e-5 .063/\n.1 .2 .3 .4 .5 .6 .7 .8 .9 1. 1.1 1.2 1.3/\n";
    let c = PowrOpts { lib: PowrLib::Cpm(cpm.into()), iprint: 1, iclaps: 1 };
    let r = api::powr(&g, &c, &o).unwrap();
    // The CPM output for H-2 is short (507 bytes): compare it without
    // check_same_as_deck (which wants more than 1000 bytes).
    let deck = format!("powr\n-20 21/\n3 1 1/\n{}stop\n", cpm);
    let (_, files) = run_deck("powr_cpm", &deck, &[("tape20", &g)]);
    assert_eq!(files.keys().collect::<Vec<_>>(), ["tape21"]);
    assert!(mask_tape(&r.tape.to_bytes()) == files["tape21"]);
    assert!(r.tape.to_bytes().ends_with(b"end \n"));
}

/// `examples/h2-errorr` as function calls gives the NJOY2016 tapes.
#[test]
fn h2_errorr_gives_the_reference_tapes() {
    let o = opts();
    let t21 = api::to_binary(&example_tape("h2-errorr", "tape20"), &o).unwrap().tape;
    let r = ReconrOpts { label: "pendf for h-2 errorr example".into(), ..ReconrOpts::new(128, 0.01) };
    let t22 = api::reconr(&t21, &r, &o).unwrap().tape;
    let t23 = api::broadr(&t21, &t22, &BroadrOpts::new(128, &[300.0], 0.01), &o).unwrap().tape;
    let e = ErrorrOpts { mat: 128, ign: 3, output: Mode::Text, ..Default::default() };
    let pendf = ErrorrTapes { endf: &t21, pendf: Some(&t23), gendf: None, covariances: None };
    let t24 = api::errorr(&pendf, &e, &o).unwrap().tape;
    let g = GrouprOpts {
        mat: 128,
        ign: 3,
        iwt: 6,
        lord: 1,
        title: "h-2 30-group cross sections".into(),
        temperatures: vec![300.0],
        sigma_zeros: vec![1e10],
        reactions: vec![(3, None, String::new())],
        output: Mode::Text,
        ..Default::default()
    };
    let t25 = api::groupr(&t21, &t23, &g, &o).unwrap().tape;
    let gendf = ErrorrTapes { endf: &t21, pendf: None, gendf: Some(&t25), covariances: None };
    let t26 = api::errorr(&gendf, &ErrorrOpts { mprint: 1, ..e }, &o).unwrap().tape;
    check_reference(
        "h2-errorr",
        &[("tape21", &t21), ("tape22", &t22), ("tape23", &t23), ("tape24", &t24), ("tape25", &t25), ("tape26", &t26)],
    );
}

/// errorr calls with read-in groups and weight function, iread 1 with
/// derived cross sections, null values on card 7, and a covariance input
/// tape give the same tapes as their decks.
#[test]
fn errorr_options_same_as_deck() {
    let o = opts();
    let (e, p) = h2_pendf(&o);
    let x = ErrorrOpts {
        mat: 128,
        ign: 1,
        iwt: 1,
        iprint: 0,
        iread: 1,
        dap: Some(0.1),
        mts: vec![1, 2, 102],
        ek: vec![1e-5, 2e7],
        akxy: vec![vec![0.0, 1.0, 1.0], vec![0.0, 1.0, 0.0], vec![0.0, 0.0, 1.0]],
        neutron_groups: vec![1e-5, 1.0, 1e3, 1e5, 1e6, 2e7],
        weight: vec![0.0, 0.0, 0.0, 0.0, 1.0, 4.0, 4.0, 2.0, 1e-5, 1.0, 1e3, 1e-3, 1e6, 1e-6, 2e7, 1e-7],
        ..Default::default()
    };
    let t = ErrorrTapes { endf: &e, pendf: Some(&p), gendf: None, covariances: None };
    let r = api::errorr(&t, &x, &o).unwrap();
    let cards = "-20 -21 0 -24/\n128 1 1 0 1/\n0 300./\n1,33,1,1,,,.1/\n3 1/\n1 2 102/\n1e-5 2e7/\n\
                 0 1 1/\n0 1 0/\n0 0 1/\n5/\n1e-5 1 1e3 1e5 1e6 2e7/\n\
                 0 0 0 0 1 4 4 2 1e-5 1 1e3 1e-3 1e6 1e-6 2e7 1e-7/\n";
    check_same_as_deck("errorr_iread1", &r, "tape24", "errorr", cards, &[("tape20", &e), ("tape21", &p)]);

    let g = h2_gendf(3, &o);
    let y = ErrorrOpts { mat: 128, ign: 3, ..Default::default() };
    let t = ErrorrTapes { endf: &e, pendf: None, gendf: Some(&g), covariances: Some(&r.tape) };
    let r2 = api::errorr(&t, &y, &o).unwrap();
    let cards = "-20 0 -22 -24 -23/\n128 3 6 1 1/\n0 300./\n0 33/\n";
    let inputs = [("tape20", &e), ("tape22", &g), ("tape23", &r.tape)];
    check_same_as_deck("errorr_nin", &r2, "tape24", "errorr", cards, &inputs);
}

/// `examples/h2-covr` as function calls gives the NJOY2016 tapes.
#[test]
fn h2_covr_gives_the_reference_tapes() {
    let o = opts();
    let t21 = api::to_binary(&example_tape("h2-covr", "tape20"), &o).unwrap().tape;
    let r = ReconrOpts { label: "pendf for h-2 covr example".into(), ..ReconrOpts::new(128, 0.01) };
    let t22 = api::reconr(&t21, &r, &o).unwrap().tape;
    let t23 = api::broadr(&t21, &t22, &BroadrOpts::new(128, &[300.0], 0.01), &o).unwrap().tape;
    let e = ErrorrOpts { mat: 128, ign: 3, output: Mode::Text, ..Default::default() };
    let pendf = ErrorrTapes { endf: &t21, pendf: Some(&t23), gendf: None, covariances: None };
    let t24 = api::errorr(&pendf, &e, &o).unwrap().tape;
    let c = CovrOpts {
        cases: vec![(128, 1, 128, 1), (128, 2, 128, 2), (128, 2, 128, 102)],
        icolor: 1,
        ..Default::default()
    };
    let t35 = api::covr(&t24, &c, &o).unwrap().plot.unwrap();
    let c = CovrOpts {
        cases: vec![(128, 0, 0, 0)],
        icolor: 2,
        levels: vec![0.05, 0.3, 0.7, 1.0],
        epmin: 1e3,
        ..Default::default()
    };
    let t36 = api::covr(&t24, &c, &o).unwrap().plot.unwrap();
    let lib = CovrLibrary { matype: 4, hlibid: "h2".into(), hdescr: "h-2 correlations".into() };
    let c = CovrOpts { cases: vec![(128, 0, 0, 0)], library: Some(lib), ..Default::default() };
    let r = api::covr(&t24, &c, &o).unwrap();
    assert!(r.plot.is_none());
    let t26 = r.library.unwrap();
    check_reference("h2-covr", &[("tape24", &t24), ("tape26", &t26), ("tape35", &t35), ("tape36", &t36)]);
}

/// covr calls with the monochrome plots and the other plot options, a
/// binary input tape, and the library option with covariances give the
/// same tapes as their decks.
#[test]
fn covr_options_same_as_deck() {
    let o = opts();
    let (e, p) = h2_pendf(&o);
    let x = ErrorrOpts { mat: 128, ign: 3, ..Default::default() };
    let t = ErrorrTapes { endf: &e, pendf: Some(&p), gendf: None, covariances: None };
    let cov = api::errorr(&t, &x, &o).unwrap().tape;
    assert_eq!(cov.mode, Mode::Binary);
    let c = CovrOpts {
        cases: vec![(128, 2, 128, 2), (128, 2, 128, 102), (128, 102, 128, 102)],
        irelco: 0,
        noleg: -1,
        nstart: 5,
        ndiv: 2,
        epmin: 1.0,
        ..Default::default()
    };
    let r = api::covr(&cov, &c, &o).unwrap();
    let out = TapeOutput { tape: r.plot.unwrap(), listing: r.listing, terminal: r.terminal };
    let cards = "-20 0 22/\n0/\n1/\n0 3 -1 5 2/\n128 2 128 2/\n128 2 128 102/\n128 102 128 102/\n";
    check_same_as_deck("covr_plot", &out, "tape22", "covr", cards, &[("tape20", &cov)]);

    let lib = CovrLibrary { matype: 3, hlibid: "h-2".into(), hdescr: "covariances".into() };
    let c = CovrOpts { cases: vec![(128, 0, 0, 0)], library: Some(lib), ..Default::default() };
    let r = api::covr(&cov, &c, &o).unwrap();
    let out = TapeOutput { tape: r.library.unwrap(), listing: r.listing, terminal: r.terminal };
    let cards = "-20 21/\n3 1/\n'h-2'/\n'covariances'/\n128 0 0 0/\n";
    check_same_as_deck("covr_library", &out, "tape21", "covr", cards, &[("tape20", &cov)]);
}

/// `examples/h2-viewr` as function calls gives the NJOY2016 tapes.
#[test]
fn h2_viewr_gives_the_reference_tapes() {
    let o = opts();
    let t21 = api::to_binary(&example_tape("h2-viewr", "tape20"), &o).unwrap().tape;
    let r = ReconrOpts { label: "pendf for h-2 viewr example".into(), ..ReconrOpts::new(128, 0.01) };
    let t22 = api::reconr(&t21, &r, &o).unwrap().tape;
    let t23 = api::broadr(&t21, &t22, &BroadrOpts::new(128, &[300.0], 0.01), &o).unwrap().tape;
    let e = ErrorrOpts { mat: 128, ign: 3, output: Mode::Text, ..Default::default() };
    let pendf = ErrorrTapes { endf: &t21, pendf: Some(&t23), gendf: None, covariances: None };
    let t24 = api::errorr(&pendf, &e, &o).unwrap().tape;
    let c = CovrOpts {
        cases: vec![(128, 1, 128, 1), (128, 2, 128, 2), (128, 2, 128, 102)],
        icolor: 1,
        ..Default::default()
    };
    let t35 = api::covr(&t24, &c, &o).unwrap().plot.unwrap();
    let c = CovrOpts {
        cases: vec![(128, 0, 0, 0)],
        icolor: 2,
        levels: vec![0.05, 0.3, 0.7, 1.0],
        epmin: 1e3,
        ..Default::default()
    };
    let t36 = api::covr(&t24, &c, &o).unwrap().plot.unwrap();
    let t37 = api::viewr(&t35, &o).unwrap();
    assert!(String::from_utf8_lossy(&t37.listing).contains("viewr"));
    check_reference("h2-viewr", &[("tape35", &t35), ("tape36", &t36), ("tape37", &t37.tape)]);
    // tape38 is the second VIEWR run of the deck, which keeps the dash
    // pattern of the first run; a function call starts new, so it is
    // checked against a deck with one VIEWR run
    let t38 = api::viewr(&t36, &o).unwrap();
    check_same_as_deck("viewr_h2", &t38, "tape21", "viewr", "20 21/\n", &[("tape20", &t36)]);
}

/// viewr on a plot file written by hand (a 2D plot with a legend and a 3D
/// plot) gives the same tape as its deck.
#[test]
fn viewr_same_as_deck() {
    let o = opts();
    let mut s = String::from(" 1 2 .30 0/\n 1/\n 'two curves'/\n /\n 4 0 2 1/\n /\n '<e>nergy'/\n /\n");
    s.push_str(" '[s]'/\n 0/\n 2 15 0 1 1 0/\n 'first'/\n 0/\n");
    for i in 0..20 {
        let x = 10f64.powf(i as f64 / 4.0);
        s.push_str(&format!(" {:e} {:e}/\n", x, 2.0 + (i as f64).sin()));
    }
    s.push_str(" /\n 2/\n 0/\n 0 0 1 3 2 0/\n 'second'/\n 0/\n");
    for i in 0..20 {
        let x = 10f64.powf(i as f64 / 4.0);
        s.push_str(&format!(" {:e} {:e}/\n", x, 4.0 + (i as f64).cos()));
    }
    s.push_str(" /\n 1/\n 'a 3d plot'/\n /\n -1 1 1 0/\n /\n 'x'/\n /\n 'y'/\n /\n 'z'/\n 0/\n /\n 1/\n");
    for j in 0..4 {
        s.push_str(&format!(" {}/\n", j + 1));
        for i in 0..10 {
            s.push_str(&format!(" {} {:e}/\n", i, 1.0 + ((i + j) as f64).sin() / 2.0));
        }
        s.push_str(" /\n");
    }
    s.push_str(" /\n 99/\n");
    let plot = Tape::from_bytes(Mode::Text, s.as_bytes());
    let out = api::viewr(&plot, &o).unwrap();
    assert!(out.tape.to_bytes().starts_with(b"%!PS"));
    check_same_as_deck("viewr", &out, "tape21", "viewr", "20 21/\n", &[("tape20", &plot)]);
}

#[test]
#[should_panic(expected = "viewr: the plot tape must be text")]
fn viewr_needs_a_text_tape() {
    let _ = api::viewr(&Tape::new(Mode::Binary), &opts());
}

/// `examples/b10-plotr` as function calls gives the NJOY2016 tapes.
#[test]
fn b10_plotr_gives_the_reference_tapes() {
    let o = opts();
    let endf = example_tape("b10-plotr", "tape20");
    let t21 = api::to_binary(&endf, &o).unwrap().tape;
    let r = ReconrOpts { label: "pendf for b-10 plotr example".into(), ..ReconrOpts::new(525, 0.01) };
    let t22 = api::reconr(&t21, &r, &o).unwrap().tape;
    let t23 = api::broadr(&t21, &t22, &BroadrOpts::new(525, &[600.0], 0.01), &o).unwrap().tape;
    let t24 = api::to_text(&t23, &o).unwrap().tape;
    let tape = |t: usize, mf: i32, mt: i32| PlotrTapeData::new(6, t, 525, mf, mt);
    let at600 = |mf: i32, mt: i32| PlotrTapeData { temperature: Some(600.0), ..tape(1, mf, mt) };
    let one = |d: PlotrTapeData| PlotrData::Tape { data: d, second: None };
    let mut c1 = PlotrCurve::new(1, one(tape(0, 3, 107)));
    c1.axes = Some(PlotrAxes {
        title1: "<b>-10 (n,alpha) and capture".into(),
        title2: "endf, 0 k and 600 k".into(),
        itype: Some(4),
        jtype: Some(0),
        igrid: Some(2),
        ileg: Some(1),
        x: Some([1e-5, 2e7, 1.0]),
        ..Default::default()
    });
    c1.legend = "endf".into();
    let mut c2 = PlotrCurve::new(2, one(at600(3, 107)));
    (c2.icon, c2.isym, c2.idash, c2.iccol) = (Some(0), Some(0), Some(1), Some(3));
    c2.legend = "600 k".into();
    let mut c3 = PlotrCurve::new(3, one(tape(0, 3, 102)));
    (c3.icon, c3.isym, c3.idash, c3.iccol) = (Some(0), Some(0), Some(2), Some(1));
    c3.legend = "capture".into();
    let ratio = PlotrTapeData { nth: Some(1), ntp: Some(3), ..at600(3, 2) };
    let endf2 = PlotrTapeData { temperature: Some(0.0), nth: Some(1), ntp: Some(1), ..tape(0, 3, 2) };
    let mut c4 = PlotrCurve::new(1, PlotrData::Tape { data: ratio, second: Some(endf2) });
    c4.axes = Some(PlotrAxes {
        title1: "<b>-10 elastic".into(),
        title2: "600 k vs endf".into(),
        itype: Some(1),
        x: Some([1e5, 2e7, 5e6]),
        ..Default::default()
    });
    let mut c5 = PlotrCurve::new(1, one(tape(0, 4, 2)));
    c5.axes = Some(PlotrAxes {
        title1: "<b>-10 elastic angular distribution".into(),
        title2: " ".into(),
        itype: Some(-1),
        jtype: Some(2),
        y: Some([1e6, 2e7, 5e6]),
        ..Default::default()
    });
    let p = PlotrOpts { page: PlotrPage::default(), curves: vec![c1, c2, c3, c4, c5] };
    let t31 = api::plotr(&[&endf, &t24], &p, &o).unwrap();
    assert!(String::from_utf8_lossy(&t31.listing).contains("plotr"));
    let t32 = api::viewr(&t31.tape, &o).unwrap().tape;
    check_reference("b10-plotr", &[("tape24", &t24), ("tape31", &t31.tape), ("tape32", &t32)]);
}

/// A plotr call with the page and window options, legend tags, an
/// alternate axis, a percent difference plot, points with error bars, an
/// MF7 curve and a 3D plot on one page, on text and binary tapes, gives
/// the same tape as its deck.
#[test]
fn plotr_options_same_as_deck() {
    let o = opts();
    let b10 = endf("n-005_B_010-ENDF8.0.endf");
    let zrh = endf("tsl-ZrinZrH-ENDF8.0.endf");
    let pendf = api::reconr(&b10, &ReconrOpts::new(525, 0.01), &o).unwrap().tape;
    assert_eq!(pendf.mode, Mode::Binary);
    let one = |d: PlotrTapeData| PlotrData::Tape { data: d, second: None };
    let mut c1 = PlotrCurve::new(1, one(PlotrTapeData::new(6, 1, 525, 3, 1)));
    (c1.iwcol, c1.factx, c1.window) = (Some(1), Some(1e-6), Some([0.5, 0.5, 8.0, 6.0, 0.0]));
    c1.axes = Some(PlotrAxes {
        title1: "b-10".into(),
        title2: "options".into(),
        itype: Some(3),
        jtype: Some(1),
        igrid: Some(1),
        ileg: Some(2),
        r: Some([0.0, 10.0, 2.0]),
        rlabel: "ratio".into(),
        ..Default::default()
    });
    (c1.icon, c1.isym, c1.idash, c1.iccol, c1.ithick) = (Some(2), Some(3), Some(0), Some(2), Some(2));
    (c1.legend, c1.tag) = ("total".into(), Some([1.0, 5.0, 2.0]));
    let mut c2 = PlotrCurve::new(2, one(PlotrTapeData::new(6, 0, 525, 3, 2)));
    (c2.legend, c2.tag) = ("elastic".into(), Some([1.0, 3.0, 2.0]));
    let percent = PlotrTapeData { nth: Some(1), ntp: Some(2), ..PlotrTapeData::new(6, 1, 525, 3, 2) };
    let second = Some(PlotrTapeData::new(6, 0, 525, 3, 2));
    let mut c3 = PlotrCurve::new(-2, PlotrData::Tape { data: percent, second });
    c3.legend = "percent".into();
    let pts = vec![[1.0, 2.0, 0.1, 0.0, 0.0, 0.0], [2.0, 3.0, 0.2, 0.3, 0.1, 0.0], [5.0, 4.0, 0.0, 0.0, 0.5, 1.0]];
    let mut c4 = PlotrCurve::new(3, PlotrData::Points(pts));
    (c4.legend, c4.tag) = ("data".into(), Some([2.0, 4.0, 0.0]));
    let sab = PlotrTapeData {
        temperature: Some(296.0),
        nth: Some(1),
        ntp: Some(2),
        nkh: Some(1),
        ..PlotrTapeData::new(6, 2, 58, 7, 4)
    };
    let mut c5 = PlotrCurve::new(1, one(sab));
    c5.axes =
        Some(PlotrAxes { title1: "zr in zrh".into(), title2: "s(alpha)".into(), itype: Some(4), ..Default::default() });
    let mut c6 = PlotrCurve::new(-1, one(PlotrTapeData::new(6, 0, 525, 6, 700)));
    c6.axes = Some(PlotrAxes {
        title1: "b-10 mf6".into(),
        title2: " ".into(),
        itype: Some(-4),
        jtype: Some(2),
        ..Default::default()
    });
    c6.view = Some([10.0, -20.0, 10.0, 2.5, 6.0, 2.5]);
    let page = PlotrPage { lori: Some(0), istyle: Some(1), size: Some(-0.03), ipcol: Some(3) };
    let p = PlotrOpts { page, curves: vec![c1, c2, c3, c4, c5, c6] };
    let out = api::plotr(&[&b10, &pendf, &zrh], &p, &o).unwrap();
    let cards = "23/\n0 1 -.03 3/\n1 1 1e-6 1 .5 .5 8 6 0/\n'b-10'/\n'options'/\n3 1 1 2/\n/\n/\n/\n/\n0 10 2/\n\
'ratio'/\n6 -21 525 3 1/\n2 3 0 2 2/\n'total'/\n1 5 2/\n2/\n6 20 525 3 2/\n/\n'elastic'/\n1 3 2/\n-2/\n\
6 -21 525 3 2 0 1 2/\n6 20 525 3 2/\n/\n'percent'/\n/\n3/\n0/\n/\n'data'/\n2 4 0/\n0/\n1 2 .1/\n2 3 .2 .3 .1/\n\
5 4 0 0 .5 1/\n/\n1/\n'zr in zrh'/\n's(alpha)'/\n4/\n/\n/\n/\n/\n6 22 58 7 4 296 1 2 1/\n/\n-1/\n'b-10 mf6'/\n\
' '/\n-4 2/\n/\n/\n/\n/\n/\n/\n6 20 525 6 700/\n10 -20 10 2.5 6 2.5/\n99/\n";
    let inputs = [("tape20", &b10), ("tape21", &pendf), ("tape22", &zrh)];
    check_same_as_deck("plotr", &out, "tape23", "plotr", cards, &inputs);
}

#[test]
#[should_panic(expected = "plotr: the first curve must not be points")]
fn plotr_refuses_points_first() {
    let mut c = PlotrCurve::new(1, PlotrData::Points(vec![[1.0, 1.0, 0.0, 0.0, 0.0, 0.0]]));
    c.axes = Some(PlotrAxes::default());
    let _ = api::plotr(&[], &PlotrOpts { curves: vec![c], ..Default::default() }, &opts());
}

#[test]
fn plotr_check() {
    let t = |mt: i32| PlotrData::Tape { data: PlotrTapeData::new(6, 0, 525, 3, mt), second: None };
    let mut c1 = PlotrCurve::new(1, t(0));
    c1.axes = Some(PlotrAxes::default());
    let pts = PlotrCurve::new(2, PlotrData::Points(vec![[1.0, 1.0, 0.0, 0.0, 0.0, 0.0]]));
    let p = PlotrOpts { curves: vec![c1.clone(), pts], ..Default::default() };
    assert!(p.check(1).unwrap_err().contains("after an automatic curve"));
    let p = PlotrOpts { curves: vec![c1.clone()], ..Default::default() };
    assert!(p.check(1).is_ok());
    assert!(p.check(0).unwrap_err().contains("no input tape 0"));
    let same = PlotrTapeData { ntp: Some(2), ..PlotrTapeData::new(6, 0, 525, 3, 2) };
    let c = PlotrCurve::new(2, PlotrData::Tape { data: same.clone(), second: Some(same) });
    let p = PlotrOpts { curves: vec![c1.clone(), c], ..Default::default() };
    assert!(p.check(1).unwrap_err().contains("on another tape"));
    let mut c = PlotrCurve::new(2, t(1));
    c.legend = "x".into();
    let p = PlotrOpts { curves: vec![c1, c], ..Default::default() };
    assert!(p.check(1).unwrap_err().contains("needs ileg"));
}

/// The ACER output `o` is the same as the one-module deck `acer` `cards`
/// (ACE file on unit 30, directory on 31, plot tape on 32), and its
/// listing is part of the deck listing.
fn check_acer(test: &str, o: &AcerOutput, cards: &str, inputs: &[(&str, &Tape)]) {
    let deck = format!("acer\n{}stop\n", cards);
    let (deck_listing, files) = run_deck(test, &deck, inputs);
    let mut outs = vec![("tape30", &o.ace), ("tape31", &o.directory)];
    if let Some(p) = &o.plot {
        outs.push(("tape32", p));
    }
    assert_eq!(
        files.keys().map(|s| s.as_str()).collect::<Vec<_>>(),
        outs.iter().map(|(n, _)| *n).collect::<Vec<_>>(),
        "{}: tapes of the deck",
        test
    );
    for (name, t) in &outs {
        assert!(mask_tape(&t.to_bytes()) == files[*name], "{}: {} is not the same as the deck", test, name);
    }
    assert!(o.ace.to_bytes().len() > 1000 && o.directory.to_bytes().len() > 50, "{}: the output is too short", test);
    let l = mask_text(&o.listing);
    assert!(
        deck_listing.windows(l.len()).any(|w| w == &l[..]),
        "{}: the listing is not part of the deck listing",
        test
    );
}

/// The H-2 PENDF tape of `examples/h2-acer` (moder, reconr, broadr, heatr,
/// gaspr as function calls): the binary ENDF tape and tapes 23 to 25.
fn h2_acer_pendf(o: &Options) -> (Tape, Tape, Tape, Tape) {
    let t21 = api::to_binary(&example_tape("h2-acer", "tape20"), o).unwrap().tape;
    let r = ReconrOpts { label: "pendf tape for h-2 acer example".into(), ..ReconrOpts::new(128, 0.001) };
    let t22 = api::reconr(&t21, &r, o).unwrap().tape;
    let t23 = api::broadr(&t21, &t22, &BroadrOpts::new(128, &[293.6], 0.001), o).unwrap().tape;
    let t24 = api::heatr(&t21, &t23, &HeatrOpts::new(128, &[302, 402, 444]), o).unwrap().tape;
    let t25 = api::gaspr(&t21, &t24, o).unwrap().tape;
    (t21, t23, t24, t25)
}

/// `examples/h2-acer` as function calls gives the NJOY2016 tapes.
#[test]
fn h2_acer_gives_the_reference_tapes() {
    let o = opts();
    let (t21, t23, t24, t25) = h2_acer_pendf(&o);
    let a =
        AcerOpts { iprint: Some(1), suff: Some(0.10), hk: "h-2 fast ace data at 293.6 k".into(), ..Default::default() };
    let f = AcerFast {
        mat: 128,
        temp: Some(293.6),
        newfor: Some(1),
        iopp: Some(1),
        ismooth: Some(1),
        ..Default::default()
    };
    let fast = api::acer_fast(&t21, &t25, None, &f, &a, &o).unwrap();
    assert!(fast.plot.is_none());
    let e =
        AcerOpts { iprint: Some(1), suff: Some(-1.0), hk: "h-2 acer check and plot tape".into(), ..Default::default() };
    let edit = api::acer_edit(&fast.ace, true, &e, &o).unwrap();
    let plot = edit.plot.clone().unwrap();
    let ps = api::viewr(&plot, &o).unwrap().tape;
    check_reference(
        "h2-acer",
        &[
            ("tape23", &t23),
            ("tape24", &t24),
            ("tape25", &t25),
            ("tape31", &fast.ace),
            ("tape32", &fast.directory),
            ("tape33", &plot),
            ("tape34", &edit.ace),
            ("tape35", &edit.directory),
            ("tape36", &ps),
        ],
    );
}

/// acer_fast with more options (MCNPX format, a binary file, (iz, aw)
/// pairs, thinning, `newfor=0`) and acer_edit of a text file give the
/// same tapes as their decks.
#[test]
fn acer_fast_and_edit_same_as_deck() {
    let o = opts();
    let (t21, _, _, t25) = h2_acer_pendf(&o);
    let inputs = [("tape20", &t21), ("tape21", &t25)];
    let a = AcerOpts {
        mcnpx: true,
        iprint: Some(0),
        output: Mode::Binary,
        suff: Some(0.711),
        hk: "it's h-2".into(),
        iz_aw: vec![(1002, 1.996), (1001, 0.9992)],
        ..Default::default()
    };
    let f = AcerFast {
        mat: 128,
        temp: Some(293.6),
        newfor: Some(0),
        thin: [Some(1.0), Some(1e6), Some(2.0)],
        ..Default::default()
    };
    let fast = api::acer_fast(&t21, &t25, None, &f, &a, &o).unwrap();
    assert_eq!(fast.ace.mode, Mode::Binary);
    let cards = "-20 -21 0 30 31/\n-1 0 2 .711 2/\n'it''s h-2'/\n1002 1.996\n1001 .9992/\n128 293.6/\n0/\n1 1e6 2/\n";
    check_acer("acer_fast", &fast, cards, &inputs);
    // the same data as a text file (not MCNPX: NJOY2016 edits no MCNPX
    // fast file), and an edit of it
    let t = AcerOpts { mcnpx: false, output: Mode::Text, ..a.clone() };
    let text = api::acer_fast(&t21, &t25, None, &f, &t, &o).unwrap();
    let e = AcerOpts { suff: Some(0.722), iz_aw: vec![(1002, 1.9968)], ..Default::default() };
    let edit = api::acer_edit(&text.ace, false, &e, &o).unwrap();
    assert!(edit.plot.is_none());
    let cards = "0 21 0 30 31/\n7 1 1 .722 1/\n/\n1002 1.9968/\n";
    check_acer("acer_edit", &edit, cards, &[("tape21", &text.ace)]);
}

#[test]
#[should_panic(expected = "acer: the ACE file must be text")]
fn acer_edit_needs_a_text_file() {
    let _ = api::acer_edit(&Tape::new(Mode::Binary), false, &AcerOpts::default(), &opts());
}

/// acer_thermal on the ZrH thermr tape gives the same tapes as its deck.
#[test]
fn acer_thermal_same_as_deck() {
    let o = opts();
    let t21 = api::to_binary(&example_tape("zrh-thermr", "tape20"), &o).unwrap().tape;
    let t31 = api::to_binary(&example_tape("zrh-thermr", "tape30"), &o).unwrap().tape;
    let r = ReconrOpts { label: "zr-90".into(), ..ReconrOpts::new(4025, 0.001) };
    let t22 = api::reconr(&t21, &r, &o).unwrap().tape;
    let t23 = api::broadr(&t21, &t22, &BroadrOpts::new(4025, &[296.0], 0.001), &o).unwrap().tape;
    let th = ThermrOpts {
        mat_thermal: 58,
        mat: 4025,
        nbin: 20,
        temperatures: vec![296.0],
        iinc: 2,
        icoh: 0,
        iform: Some(0),
        natom: Some(1),
        mtref: 227,
        iprint: 0,
        tol: 0.001,
        emax: 1.00022,
    };
    let pendf = api::thermr(Some(&t31), &t23, &th, &o).unwrap().tape;
    let t = AcerThermal {
        mat: 4025,
        temp: Some(296.0),
        tname: Some("zrzrh".into()),
        iza: vec![40090, 40091, 40092],
        mti: 227,
        nbint: 0,
        mte: 0,
        ielas: 0,
        nmix: Some(1),
        emax: Some(1.00022),
        iwt: Some(2),
    };
    let a = AcerOpts { suff: Some(0.80), hk: "zr in zrh at 296 k".into(), ..Default::default() };
    let out = api::acer_thermal(&pendf, &t, &a, &o).unwrap();
    let cards = "0 -21 0 30 31/\n2 1 1 .8 0/\n'zr in zrh at 296 k'/\n4025 296 'zrzrh' 3/\n40090 40091 40092/\n227 0 0 0 1 1.00022 2/\n";
    check_acer("acer_thermal", &out, cards, &[("tape21", &pendf)]);
}

/// acer_dosimetry, acer_photoatomic and acer_photonuclear give the same
/// tapes as their decks.
#[test]
fn acer_other_data_same_as_deck() {
    let o = opts();
    let fe = endf("n-026_Fe_000-IRDFF-II.endf");
    let a = AcerOpts { suff: Some(0.02), hk: "fe dosimetry".into(), ..Default::default() };
    let out = api::acer_dosimetry(&fe, 2600, Some(0.0), &a, &o).unwrap();
    check_acer("acer_dosimetry", &out, "0 21 0 30 31/\n3 1 1 .02 0/\n'fe dosimetry'/\n2600 0/\n", &[("tape21", &fe)]);

    let h = endf("photoat-001_H_000-ENDF8.0.endf");
    let a = AcerOpts { suff: Some(0.12), iprint: Some(0), ..Default::default() };
    let out = api::acer_photoatomic(&h, None, 100, &a, &o).unwrap();
    check_acer("acer_photoatomic", &out, "20 0 0 30 31/\n4 0 1 .12 0/\n/\n100/\n", &[("tape20", &h)]);

    let he3 = endf("g-002-He-3-IAEA.endf");
    let r = ReconrOpts { label: "he3".into(), ..ReconrOpts::new(225, 0.001) };
    let pendf = api::reconr(&he3, &r, &o).unwrap().tape;
    let a = AcerOpts { suff: Some(0.31), hk: "he3 photonuclear".into(), izaopt: Some(1), ..Default::default() };
    let out = api::acer_photonuclear(&he3, &pendf, 225, &a, &o).unwrap();
    assert_eq!(pendf.mode, Mode::Binary);
    let cards = "20 -21 0 30 31/\n5 1 1 .31 0 1/\n'he3 photonuclear'/\n225/\n";
    check_acer("acer_photonuclear", &out, cards, &[("tape20", &he3), ("tape21", &pendf)]);
}

#[test]
#[should_panic(expected = "acer: up to 16 (iz, aw) pairs can be given")]
fn acer_checks_the_pairs() {
    let a = AcerOpts { iz_aw: vec![(1001, 1.0); 17], ..Default::default() };
    let _ = api::acer_dosimetry(&Tape::new(Mode::Text), 1, None, &a, &opts());
}

#[test]
fn text_lengths_are_bytes() {
    // NJOY reads the text into fixed character fields of bytes: text that
    // is not ASCII counts by its bytes
    let a = |hk: String| AcerOpts { hk, ..Default::default() }.check();
    assert_eq!(a("x".repeat(70)), Ok(()));
    assert!(a("é".repeat(36)).unwrap_err().contains("70 characters (bytes)"));
    let lib = |hlibid: &str| {
        CovrOpts {
            cases: vec![(128, 0, 0, 0)],
            library: Some(CovrLibrary { matype: 3, hlibid: hlibid.into(), hdescr: String::new() }),
            ..Default::default()
        }
        .check()
    };
    assert_eq!(lib("ééé"), Ok(()));
    assert!(lib("éééé").unwrap_err().contains("hlibid"));
}

#[test]
fn mask_tape_skips_records_that_are_not_endf() {
    // a binary ACE file: a long header record, then records of a few reals
    let rec = |data: &[u8]| {
        let mut r = (data.len() as i32).to_le_bytes().to_vec();
        r.extend_from_slice(data);
        r.extend_from_slice(&(data.len() as i32).to_le_bytes());
        r
    };
    let mut b = rec(&[b'h'; 200]);
    b.extend(rec(&1.5f64.to_le_bytes()));
    b.extend(rec(&[1, 0, 0, 0, 1, 0, 0, 0, 0xc3, 1, 0, 0]));
    b.extend_from_slice(&(-8i32).to_le_bytes());
    assert_eq!(mask_tape(&b), b);
}

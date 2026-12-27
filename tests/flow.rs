//! Tests of the modern API (`rustjoy::flow`).
//!
//! * Each operation gives the same tape as the typed function (`rustjoy::api`)
//!   with the same NJOY values, and the nis pipeline gives the stored
//!   checksums of the nis deck.
//! * The checks before a run: the settings, the kinds of data and the order
//!   of the operations.
//! * Hooks, taps, the kept results, formats, the library, and that the data
//!   is shared, not copied.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, OnceLock};

mod common;
use common::sha256_hex;

use rustjoy::api;
use rustjoy::deck::Options;
use rustjoy::flow::hooks::{Log, Progress, WriteEach};
use rustjoy::flow::*;
use rustjoy::tape::{Mode, Tape};

fn examples() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("examples")
}

fn endf_path(file: &str) -> PathBuf {
    examples().join("endf").join(file)
}

fn opts() -> Options {
    Options { threads: 2 }
}

fn h2() -> &'static Evaluation {
    static E: OnceLock<Evaluation> = OnceLock::new();
    E.get_or_init(|| Evaluation::from_file(endf_path("n-001_H_002-ENDF8.0.endf")).unwrap())
}

fn sn119() -> &'static Evaluation {
    static E: OnceLock<Evaluation> = OnceLock::new();
    E.get_or_init(|| Evaluation::from_file(endf_path("n-050_Sn_119-ENDF8.0.endf")).unwrap())
}

fn zrh_law() -> &'static Evaluation {
    static E: OnceLock<Evaluation> = OnceLock::new();
    E.get_or_init(|| Evaluation::from_file(examples().join("zrh-thermr").join("tape30")).unwrap())
}

/// H-2 at 0 K (Reconstruct only).
fn h2_0k() -> &'static Pointwise {
    static P: OnceLock<Pointwise> = OnceLock::new();
    P.get_or_init(|| Reconstruct::default().run(h2()).unwrap())
}

/// H-2 at 296 K.
fn h2_296() -> &'static Pointwise {
    static P: OnceLock<Pointwise> = OnceLock::new();
    P.get_or_init(|| Broaden::new([296.0]).run(h2_0k()).unwrap())
}

fn run<S: Operation>(s: &S, input: &S::Input) -> S::Output {
    Runner::new().threads(2).run(s, input).unwrap()
}

fn same(a: &Tape, b: &Tape) -> bool {
    a.mode == b.mode && a.to_bytes() == b.to_bytes()
}

/// The pipeline error of `s` on `input`, before any module runs.
fn pipeline_error<S: Operation>(s: &S, input: &S::Input) -> (usize, String) {
    match s.check(input) {
        Err(FlowError::Pipeline { position, message, .. }) => (position, message),
        r => panic!("no pipeline error: {:?}", r.map(|_| ())),
    }
}

fn setting_error<S: Operation>(s: &S, input: &S::Input) -> String {
    match s.check(input) {
        Err(FlowError::Setting { message, .. }) => message,
        r => panic!("no setting error: {:?}", r.map(|_| ())),
    }
}

fn warnings<S: Operation>(s: &S, input: &S::Input) -> Vec<(usize, String)> {
    s.check(input).unwrap()
}

// ---------------------------------------------------------------------------
// Data

#[test]
fn evaluation_from_file() {
    let e = h2();
    assert_eq!(e.name(), "H2");
    assert_eq!(e.kind(), MaterialKind::Neutron);
    assert_eq!(e.material().mat, 128);
    assert_eq!(e.material().za, 1002.0);
    assert!(e.sections().contains(&(3, 1)));
    assert_eq!(e.tape().mode, Mode::Text);
    // The binary tape is made once and kept.
    let a = e.binary_tape().unwrap() as *const Tape;
    let b = e.binary_tape().unwrap() as *const Tape;
    assert_eq!(a, b);
    assert_eq!(e.binary_tape().unwrap().mode, Mode::Binary);
    // The bytes of the file come back the same.
    let bytes = std::fs::read(endf_path("n-001_H_002-ENDF8.0.endf")).unwrap();
    assert_eq!(e.to_bytes(None).unwrap(), bytes);
    let law = zrh_law();
    assert_eq!(law.kind(), MaterialKind::ThermalScattering);
}

#[test]
fn evaluation_needs_one_material() {
    let a = std::fs::read(examples().join("mixr-h2-b10").join("tape20")).unwrap();
    let b = std::fs::read(examples().join("mixr-h2-b10").join("tape30")).unwrap();
    let ea = Evaluation::from_bytes(&a, None).unwrap();
    let eb = Evaluation::from_bytes(&b, None).unwrap();
    let lib = Library::merge(&[&ea, &eb]).unwrap();
    assert_eq!(lib.names(), vec!["H2", "B10"]);
    let e = Evaluation::from_tape(lib.tape().clone()).unwrap_err();
    assert!(e.to_string().contains("2 materials"), "{}", e);
    // MAT numbers must increase.
    assert!(Library::merge(&[&eb, &ea]).is_err());
    assert!(Library::merge(&[]).is_err());
}

/// Runs `f` on a new thread; fails if it takes more than `secs` seconds
/// (a loop in a module would hang the test run).
fn within<T: Send + 'static>(secs: u64, f: impl FnOnce() -> T + Send + 'static) -> T {
    let (tx, rx) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let _ = tx.send(f());
    });
    rx.recv_timeout(std::time::Duration::from_secs(secs)).expect("time limit: the call did not return")
}

/// MODER writes MAT 1 on the label of its tapes, so the label of MAT 1 of
/// the photon library, taken out with MODER, has the MAT of the material.
/// The MODER material search (findf) then went back to the start of the
/// tape and read the label for ever (NJOY2016 does the same).
#[test]
fn merge_of_mat_1_has_no_loop() {
    let lib = within(30, || {
        let p = examples().join("photon-gaminr").join("tape30");
        let lib = Library::from_file(p).unwrap();
        let h = lib.get_mat(1).unwrap();
        let u = lib.get_mat(92).unwrap();
        (Library::merge(&[&h]).unwrap(), Library::merge(&[&u]).unwrap(), Library::merge(&[&h, &u]).unwrap())
    });
    let mats = |l: &Library| l.materials().iter().map(|m| m.mat).collect::<Vec<_>>();
    assert_eq!(mats(&lib.0), vec![1]);
    assert_eq!(mats(&lib.1), vec![92]);
    assert_eq!(mats(&lib.2), vec![1, 92]);
    // The material data are the same as in the evaluation.
    let h = Evaluation::from_tape(lib.0.tape().clone()).unwrap();
    assert_eq!(h.sections(), lib.2.get_mat(1).unwrap().sections());
}

#[test]
fn library() {
    let lib = Library::merge(&[h2(), sn119()]).unwrap();
    assert_eq!(lib.len(), 2);
    assert_eq!(lib.names(), vec!["H2", "Sn119"]);
    let s = lib.get("sn119").unwrap();
    assert_eq!(s.material().mat, 5046);
    assert_eq!(s.sections(), sn119().sections());
    assert_eq!(lib.get_mat(128).unwrap().name(), "H2");
    assert_eq!(lib.at(1).unwrap().name(), "Sn119");
    assert!(lib.get("U235").unwrap_err().to_string().contains("H2, Sn119"));
    assert!(lib.get_mat(1).is_err());
    assert!(lib.at(2).is_err());
    // A file with many materials.
    let dir = tmp("library");
    let path = dir.join("lib.endf");
    lib.to_file(&path).unwrap();
    let back = Library::from_file(&path).unwrap();
    assert_eq!(back.names(), lib.names());
    // contains: by name (any case) and by MAT, without a select.
    assert!(lib.contains("sn119") && lib.contains("H2") && !lib.contains("U235"));
    assert!(lib.contains_mat(5046) && !lib.contains_mat(1));
    // A tape with one MAT at two temperatures is not a library of
    // evaluations: an error, not one entry for each temperature.
    let two = run(&Broaden::new([296.0, 600.0]), h2_0k());
    let e = Library::from_tape(two.tape().clone()).unwrap_err();
    assert!(e.to_string().contains("MAT 128 has 2 blocks"), "{}", e);
}

fn tmp(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join("flow").join(name);
    if d.exists() {
        // Only the work directory of this test from an earlier run.
        std::fs::remove_dir_all(&d).unwrap();
    }
    std::fs::create_dir_all(&d).unwrap();
    d
}

#[test]
fn formats() {
    let p = h2_296();
    assert_eq!(p.tape().mode, Mode::Binary);
    assert!(format::names().contains(&"endf".to_string()));
    assert!(format::names().contains(&"njoy-binary".to_string()));
    let text = p.to_bytes(None).unwrap();
    let bin = p.to_bytes(Some("njoy-binary")).unwrap();
    assert_eq!(bin, p.tape().to_bytes());
    // From bytes, the format comes from the bytes.
    let a = Pointwise::from_bytes(&text, None).unwrap();
    let b = Pointwise::from_bytes(&bin, None).unwrap();
    assert_eq!(a.tape().mode, Mode::Text);
    assert_eq!(b.tape().mode, Mode::Binary);
    assert_eq!(a.temperatures(), vec![296.0]);
    assert_eq!(b.to_bytes(None).unwrap(), text);
    // Files: by extension, or by name.
    let d = tmp("formats");
    p.to_file(d.join("h2.pendf")).unwrap();
    p.to_file(d.join("h2.bin")).unwrap();
    p.to_file_as(d.join("h2.data"), "njoy-binary").unwrap();
    assert_eq!(std::fs::read(d.join("h2.pendf")).unwrap(), text);
    assert_eq!(std::fs::read(d.join("h2.bin")).unwrap(), bin);
    assert_eq!(std::fs::read(d.join("h2.data")).unwrap(), bin);
    let c = Pointwise::from_file_as(d.join("h2.data"), "njoy-binary").unwrap();
    assert_eq!(c.tape().mode, Mode::Binary);
    // A binary tape in a file with a text extension is read as binary, and
    // a text tape in a file with a binary extension as text.
    std::fs::write(d.join("h2-binary.pendf"), &bin).unwrap();
    std::fs::write(d.join("h2-text.bin"), &text).unwrap();
    let e = Pointwise::from_file(d.join("h2-binary.pendf")).unwrap();
    assert_eq!(e.tape().mode, Mode::Binary);
    assert_eq!(e.temperatures(), vec![296.0]);
    let f = Pointwise::from_file(d.join("h2-text.bin")).unwrap();
    assert_eq!(f.tape().mode, Mode::Text);
    assert_eq!(f.to_bytes(None).unwrap(), text);
    // Unknown names.
    assert!(matches!(p.to_bytes(Some("gnds")), Err(FlowError::Format(_))));
}

/// A format of the test: ENDF text with the lines in reverse order.
struct Reversed;

impl Format for Reversed {
    fn name(&self) -> &str {
        "test-reversed"
    }
    fn extensions(&self) -> &[&str] {
        &["rev"]
    }
    fn detect(&self, bytes: &[u8]) -> bool {
        bytes.starts_with(b"REVERSED\n")
    }
    fn supports(&self, kind: DataKind) -> bool {
        kind == DataKind::Pointwise
    }
    fn read(&self, bytes: &[u8], _kind: DataKind) -> rustjoy::flow::Result<Tape> {
        let body = &bytes[9..];
        let mut lines: Vec<&[u8]> = body.split(|&c| c == b'\n').filter(|l| !l.is_empty()).collect();
        lines.reverse();
        let mut out = Vec::new();
        for l in lines {
            out.extend_from_slice(l);
            out.push(b'\n');
        }
        Ok(Tape::from_bytes(Mode::Text, &out))
    }
    fn write(&self, tape: &Tape, kind: DataKind) -> rustjoy::flow::Result<Vec<u8>> {
        let text = format::get("endf")?.write(tape, kind)?;
        let mut lines: Vec<&[u8]> = text.split(|&c| c == b'\n').filter(|l| !l.is_empty()).collect();
        lines.reverse();
        let mut out = b"REVERSED\n".to_vec();
        for l in lines {
            out.extend_from_slice(l);
            out.push(b'\n');
        }
        Ok(out)
    }
}

#[test]
fn a_registered_format() {
    format::register(Arc::new(Reversed));
    assert!(format::names().contains(&"test-reversed".to_string()));
    let p = h2_296();
    let d = tmp("registered");
    p.to_file(d.join("h2.rev")).unwrap();
    let bytes = std::fs::read(d.join("h2.rev")).unwrap();
    assert!(bytes.starts_with(b"REVERSED\n"));
    // By extension, by detection, and by name.
    let a = Pointwise::from_file(d.join("h2.rev")).unwrap();
    let b = Pointwise::from_bytes(&bytes, None).unwrap();
    let c = Pointwise::from_bytes(&bytes, Some("test-reversed")).unwrap();
    for x in [a, b, c] {
        assert_eq!(x.to_bytes(None).unwrap(), p.to_bytes(None).unwrap());
    }
    // The format does not support evaluations.
    assert!(matches!(h2().to_bytes(Some("test-reversed")), Err(FlowError::Format(_))));
}

// ---------------------------------------------------------------------------
// The same tapes as the typed functions

/// The nis deck (`nisdata/decks.py`) as a pipeline gives the stored
/// checksums of the deck (the PENDF tape after gaspr: tape29 in binary
/// mode, tape35 as text).
#[test]
fn nis_pipeline_gives_the_nis_checksums() {
    let sums: BTreeMap<String, String> = std::fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("python").join("tests").join("integration").join("nis_sn119.sha256"),
    )
    .unwrap()
    .lines()
    .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
    .map(|l| {
        let mut it = l.split_whitespace();
        let h = it.next().unwrap().to_string();
        (it.next().unwrap().to_string(), h)
    })
    .collect();
    let first = Heating {
        local_photons: true,
        plot: true,
        listing: HeatingListing::Checks,
        ..Heating::new([
            Kerma::Elastic,
            Kerma::Nonelastic,
            Kerma::Inelastic,
            Kerma::Fission,
            Kerma::Disappearance,
            Kerma::Proton,
            Kerma::Alpha,
        ])
    };
    let second = Heating {
        local_photons: true,
        plot: true,
        listing: HeatingListing::Checks,
        ..Heating::new([
            Kerma::Photon,
            Kerma::Kinematic,
            Kerma::Damage,
            Kerma::ElasticDamage,
            Kerma::InelasticDamage,
            Kerma::DisappearanceDamage,
        ])
    };
    let reconstruct = Reconstruct { label: "pendf for material 5046".into(), ..Default::default() };
    // Heating twice: the second one gives other kermas; the check allows
    // it only because the history is not looked at for the second one.
    let a = run(&(reconstruct | Broaden::new([293.6]) | Unresolved::default() | first), sn119());
    let b = run(&(second | GasProduction), &a);
    if cfg!(all(target_os = "linux", target_arch = "x86_64")) {
        assert_eq!(sha256_hex(&b.tape().to_bytes()), sums["tape29"]);
        assert_eq!(sha256_hex(&b.to_bytes(None).unwrap()), sums["tape35"]);
        assert_eq!(sha256_hex(&a.plot("heating").unwrap().to_bytes()), sums["tape30"]);
        assert_eq!(sha256_hex(&b.plot("heating").unwrap().to_bytes()), sums["tape33"]);
    }
    assert_eq!(b.plots().len(), 2);
    let names: Vec<&str> = b.history().iter().map(|r| r.operation.split('(').next().unwrap()).collect();
    assert_eq!(names, ["Reconstruct", "Broaden", "Unresolved", "Heating", "Heating", "GasProduction"]);
    assert!(b.log().contains("reconr") && b.log().contains("gaspr"));
    assert!(b.evaluation().unwrap().ptr_eq(sn119()));
}

#[test]
fn operations_give_the_same_tapes_as_the_typed_functions() {
    let o = opts();
    let e = h2().binary_tape().unwrap();
    let r = api::reconr(e, &api::ReconrOpts::new(128, 0.001), &o).unwrap().tape;
    assert!(same(h2_0k().tape(), &r));
    let b = api::broadr(e, &r, &api::BroadrOpts::new(128, &[296.0], 0.001), &o).unwrap().tape;
    assert!(same(h2_296().tape(), &b));
    // Broaden from 296 K: temp1 is found on the data.
    let mut bo = api::BroadrOpts::new(128, &[600.0, 900.0], 0.001);
    bo.temp1 = Some(296.0);
    let b2 = api::broadr(e, &b, &bo, &o).unwrap().tape;
    let p = run(&Broaden::new([600.0, 900.0]), h2_296());
    assert!(same(p.tape(), &b2));
    assert_eq!(p.temperatures(), vec![600.0, 900.0]);
    // Free gas.
    let th = api::ThermrOpts {
        mat: 128,
        nbin: 8,
        temperatures: vec![296.0],
        iinc: 1,
        mtref: 221,
        tol: 0.001,
        emax: 4.0,
        ..Default::default()
    };
    let t = api::thermr(None, &b, &th, &o).unwrap().tape;
    let p = run(&Thermal::free_gas(), h2_296());
    assert!(same(p.tape(), &t));
    assert!(p.blocks()[0].has(3, 221));
    // GroupAverage and PowrLibrary.
    let g = api::GrouprOpts {
        mat: 128,
        ign: 6,
        iwt: 3,
        lord: 1,
        iprint: 0,
        temperatures: vec![296.0],
        sigma_zeros: vec![1e10],
        reactions: vec![(3, None, String::new()), (6, None, String::new())],
        ..Default::default()
    };
    let gt = api::groupr(e, &b, &g, &o).unwrap().tape;
    let gw = run(&GroupAverage { legendre_order: 1, ..GroupAverage::new("gam-i-68") }, h2_296());
    assert!(same(gw.tape(), &gt));
    assert_eq!(gw.name(), "H2");
    assert_eq!(gw.kind(), MaterialKind::Neutron);
    assert_eq!(gw.temperatures(), vec![296.0]);
    assert!(gw.pointwise().is_some());
    let pw = api::powr(
        &gt,
        &api::PowrOpts {
            lib: api::PowrLib::Fast(vec![api::PowrFast {
                mat: 128,
                rtemp: 296.0,
                name: "H2".into(),
                ..Default::default()
            }]),
            iprint: 0,
            iclaps: 0,
        },
        &o,
    )
    .unwrap()
    .tape;
    let prod = run(&PowrLibrary::fast(), &gw);
    assert_eq!(prod.what(), "powr");
    assert!(same(prod.tape(), &pw));
    assert_eq!(prod.history().len(), 4);
}

#[test]
fn thermal_with_a_law() {
    let o = opts();
    // examples/zrh-thermr: Zr in ZrH at 296 K, MT227.
    let zr = Evaluation::from_file(examples().join("zrh-thermr").join("tape20")).unwrap();
    let pendf = run(
        &(Reconstruct { label: "reconr/pendf tape for 4025".into(), ..Default::default() } | Broaden::new([296.0])),
        &zr,
    );
    let op = Thermal {
        angle_bins: 20,
        elastic: Some(false),
        layout: Some(ThermalLayout::EnergyAngleEnergy),
        atoms: Some(1),
        max_energy: 1.00022,
        ..Thermal::with_law(zrh_law(), 227)
    };
    let p = run(&op, &pendf);
    let th = api::ThermrOpts {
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
    let t = api::thermr(Some(zrh_law().binary_tape().unwrap()), pendf.tape(), &th, &o).unwrap().tape;
    assert!(same(p.tape(), &t));
    assert!(op.describe().ends_with(", MT227)"), "{}", op.describe());
}

#[test]
fn mix_and_resxs() {
    let b10 = Evaluation::from_file(endf_path("n-005_B_010-ENDF8.0.endf")).unwrap();
    let b = run(&Reconstruct::default(), &b10);
    let m =
        mix(&[(h2_0k(), 0.99), (&b, 0.01)], &Mix { description: "99% h-2 and 1% b-10".into(), ..Default::default() })
            .unwrap();
    assert_eq!(m.material().mat, 9999);
    assert!(m.evaluation().is_none());
    let t = api::mixr(
        &[h2_0k().tape(), b.tape()],
        &api::MixrOpts {
            mts: vec![1, 2, 102],
            materials: vec![(128, 0.99), (525, 0.01)],
            mat: 9999,
            awr: 1.0,
            description: "99% h-2 and 1% b-10".into(),
            ..Default::default()
        },
        &opts(),
    )
    .unwrap()
    .tape;
    // The same records, but a blank tape label in place of the FEND record
    // that MIXR writes there, so that the result can be written as text.
    assert_eq!(m.tape().records.to_vec()[1..], t.records.to_vec()[1..]);
    assert_eq!(t.records[0].len(), 20 + 48);
    assert_eq!(m.tape().records[0].len(), 20 + 136);
    let text = m.to_bytes(None).unwrap();
    assert!(text.starts_with(&[b' '; 66]) && text[66..].starts_with(b"   1 0  0    0"));
    // No such temperature.
    assert!(matches!(mix(&[(h2_296(), 1.0), (&b, 1.0)], &Mix::default()), Err(FlowError::Data(_))));
    assert!(matches!(mix(&[], &Mix::default()), Err(FlowError::Setting { .. })));
    // resxs
    let p = run(&Broaden::new([293.6, 600.0]), &run(&Reconstruct::default(), sn119()));
    let r = resxs(&[("sn119", &p)], &Resxs { user: "rustjoy".into(), ..Resxs::new(1.0, 1000.0) }).unwrap();
    assert_eq!(r.what(), "resxs");
    assert_eq!(r.tape().mode, Mode::Binary);
    assert!(matches!(resxs(&[("too-long-name", &p)], &Resxs::new(1.0, 1000.0)), Err(FlowError::Setting { .. })));
    assert!(matches!(resxs(&[("sn", &p)], &Resxs::new(1000.0, 1.0)), Err(FlowError::Setting { .. })));
    for m in [0, -1] {
        let r = resxs(&[("sn", &p)], &Resxs { max_temperatures: Some(m), ..Resxs::new(1.0, 1000.0) });
        assert!(matches!(&r, Err(FlowError::Setting { message, .. }) if message.contains("max_temperatures")), "{}", m);
    }
}

#[test]
fn threads_do_not_change_the_result() {
    let p = Reconstruct::default() | Broaden::new([296.0]);
    let a = Runner::new().threads(1).run(&p, h2()).unwrap();
    let b = Runner::new().threads(4).run(&p, h2()).unwrap();
    assert!(same(a.tape(), b.tape()));
}

// ---------------------------------------------------------------------------
// Checks

#[test]
fn settings_are_checked() {
    let cases: Vec<(Pipeline, &str)> = vec![
        (dynp(vec![Arc::new(Broaden::new([600.0, 300.0]))]), "increase"),
        (dynp(vec![Arc::new(Broaden::new(Vec::<f64>::new()))]), "no temperature"),
        (dynp(vec![Arc::new(Broaden::new([-1.0]))]), "0 K or more"),
        (dynp(vec![Arc::new(Broaden { tolerance: 0.0, ..Broaden::new([300.0]) })]), "tolerance"),
        (dynp(vec![Arc::new(Unresolved::new([]))]), "no sigma zeros"),
        (dynp(vec![Arc::new(Unresolved::new([-1.0]))]), "positive"),
        (dynp(vec![Arc::new(ProbabilityTables { bins: 0, ..Default::default() })]), "bins"),
        (dynp(vec![Arc::new(Heating::new([Kerma::Damage, Kerma::Mt(444)]))]), "twice"),
        (dynp(vec![Arc::new(Heating { q_values: vec![(102, 1e8)], ..Default::default() })]), "variable Q"),
        (dynp(vec![Arc::new(Thermal { reaction: Some(300), ..Thermal::free_gas() })]), "221 to 250"),
        (
            dynp(vec![Arc::new(Thermal {
                law: Some(zrh_law().clone()),
                reaction: Some(250),
                elastic: Some(true),
                ..Default::default()
            })]),
            "221 to 249",
        ),
        (
            dynp(vec![Arc::new(Thermal { law: Some(h2().clone()), reaction: Some(222), ..Default::default() })]),
            "thermal scattering",
        ),
        (dynp(vec![Arc::new(Thermal { law: Some(zrh_law().clone()), ..Default::default() })]), "give the reaction"),
        (dynp(vec![Arc::new(Thermal { inelastic: Some(Inelastic::Tabulated), ..Default::default() })]), "needs a law"),
        (dynp(vec![Arc::new(Thermal { inelastic: Some(Inelastic::None), ..Default::default() })]), "nothing to do"),
        (dynp(vec![Arc::new(GroupAverage::new("no-such-groups"))]), "no-such-groups"),
        (dynp(vec![Arc::new(GroupAverage::new(vec![1.0, 1.0]))]), "increase"),
        (
            dynp(vec![Arc::new(GroupAverage { weight: Weight::Tabulated(vec![1.0]), ..GroupAverage::new("lanl-30") })]),
            "TAB1",
        ),
        (
            dynp(vec![Arc::new(GroupAverage { reactions: vec![(16, None)], ..GroupAverage::new("lanl-30") })]),
            "photon groups",
        ),
        (dynp(vec![Arc::new(PhotonGroupAverage::new("csewg-240"))]), "csewg-240"),
    ];
    for (p, want) in cases {
        let e = p.run(&h2_296().clone().into_any()).unwrap_err();
        match &e {
            FlowError::Setting { message, .. } => assert!(message.contains(want), "{:?}: {}", want, message),
            e => panic!("{:?}: not a setting error: {}", want, e),
        }
    }
    let m = setting_error(&DtfTables::claw(0, 30), &run(&GroupAverage::new("lanl-30"), h2_296()));
    assert!(m.contains("1 or more"), "{}", m);
    // Edit names without edits must still be total position - 3 names.
    let layout = DtfLayout::Table {
        tables: 5,
        groups: 30,
        total_position: 4,
        in_group_position: 5,
        length: 16,
        thermal: None,
        edit_names: vec!["a".into(), "b".into()],
        edits: Vec::new(),
    };
    let m = setting_error(&DtfTables::new(layout), &run(&GroupAverage::new("lanl-30"), h2_296()));
    assert!(m.contains("give 1 edit names"), "{}", m);
    assert!(Kerma::from_name("Elastic_Damage").unwrap() == Kerma::ElasticDamage);
    assert_eq!(Kerma::from_name("mt-450").unwrap(), Kerma::Mt(450));
    assert!(Kerma::from_name("heat").is_err());
    assert_eq!(Kerma::Damage.mt(), 444);
    assert_eq!(Kerma::Damage.name(), "damage");
}

fn dynp(ops: Vec<Arc<dyn DynOperation>>) -> Pipeline {
    let mut p = Pipeline::new();
    for s in ops {
        p = p.then(s).unwrap();
    }
    p
}

#[test]
fn order_rules() {
    let pw = h2_0k();
    let p296 = h2_296();
    // Broaden must come before the operations that need the final temperatures.
    let (pos, m) = pipeline_error(&(Broaden::new([296.0]) | Heating::default() | Broaden::new([600.0])), pw);
    assert_eq!(pos, 3);
    assert!(m.contains("before Heating"), "{}", m);
    let (pos, m) = pipeline_error(&(Unresolved::default() | Broaden::new([600.0])), p296);
    assert_eq!(pos, 2);
    assert!(m.contains("before Unresolved"), "{}", m);
    // Broaden needs one temperature, and cannot go down.
    let two = run(&Broaden::new([300.0, 600.0]), pw);
    let (_, m) = pipeline_error(&Broaden::new([900.0]), &two);
    assert!(m.contains("one temperature"), "{}", m);
    let (_, m) = pipeline_error(&Broaden::new([100.0]), p296);
    assert!(m.contains("cannot go down"), "{}", m);
    assert!(warnings(&(Broaden::new([296.0]) | Broaden::new([600.0])), pw).is_empty());
    // No operation twice.
    for (s, name) in [
        (dynp(vec![Arc::new(Unresolved::default()), Arc::new(Unresolved::default())]), "Unresolved"),
        (
            dynp(vec![Arc::new(ProbabilityTables::default()), Arc::new(ProbabilityTables::default())]),
            "ProbabilityTables",
        ),
        (dynp(vec![Arc::new(Heating::new([Kerma::Damage])), Arc::new(Heating::default())]), "Heating"),
        (dynp(vec![Arc::new(GasProduction), Arc::new(GasProduction)]), "GasProduction"),
    ] {
        match s.run(&p296.clone().into_any()) {
            Err(FlowError::Pipeline { position: 2, message, .. }) => {
                assert!(message.contains(&format!("{} was already done", name)), "{}", message)
            }
            r => panic!("{}: {:?}", name, r.map(|_| ())),
        }
    }
    // The same reaction number twice.
    let (pos, m) = pipeline_error(&(Thermal::free_gas() | Thermal::free_gas()), p296);
    assert_eq!(pos, 2);
    assert!(m.contains("MT221"), "{}", m);
    // Temperatures that the data does not have.
    let (_, m) = pipeline_error(&Unresolved { temperatures: Some(vec![600.0]), ..Default::default() }, p296);
    assert!(m.contains("no temperature 600"), "{}", m);
    let (_, m) = pipeline_error(&GroupAverage { temperatures: Some(vec![0.0]), ..GroupAverage::new("lanl-30") }, p296);
    assert!(m.contains("no temperature 0"), "{}", m);
    // Pointwise data without its evaluation.
    let bare = Pointwise::from_tape(p296.tape().clone()).unwrap();
    assert!(bare.evaluation().is_none());
    let (_, m) = pipeline_error(&Heating::default(), &bare);
    assert!(m.contains("with_evaluation"), "{}", m);
    assert!(warnings(&Thermal::free_gas(), &bare).is_empty());
    let back = bare.with_evaluation(h2()).unwrap();
    assert!(warnings(&Heating::default(), &back).is_empty());
    assert!(bare.with_evaluation(sn119()).is_err());
    // A law is not an evaluation to reconstruct; photon operations.
    let (_, m) = pipeline_error(&Reconstruct::default(), zrh_law());
    assert!(m.contains("Thermal(law"), "{}", m);
    let (_, m) = pipeline_error(&PhotonGroupAverage::new("lanl-12"), p296);
    assert!(m.contains("photon data"), "{}", m);
    // A tap does not change the state.
    let t = Tap::new(|_: &Pointwise| Ok(()));
    let (pos, _) = pipeline_error(&(Heating::default() | t | Heating::default()), p296);
    assert_eq!(pos, 3);
}

#[test]
fn photon_data() {
    let t30 = Library::from_file(examples().join("photon-gaminr").join("tape30")).unwrap();
    let h = t30.get_mat(1).unwrap();
    assert_eq!(h.kind(), MaterialKind::Photon);
    for s in [
        dynp(vec![Arc::new(Reconstruct::default()), Arc::new(Broaden::new([300.0]))]),
        dynp(vec![Arc::new(Reconstruct::default()), Arc::new(Heating::default())]),
        dynp(vec![Arc::new(Reconstruct::default()), Arc::new(GroupAverage::new("lanl-30"))]),
    ] {
        match s.run(&h.clone().into_any()) {
            Err(FlowError::Pipeline { position: 2, message, .. }) => {
                assert!(message.contains("incident neutron"), "{}", message)
            }
            r => panic!("{:?}", r.map(|_| ())),
        }
    }
    let data_error = |e: FlowError| match e {
        FlowError::Data(m) => m,
        e => panic!("not a data error: {:?}", e),
    };
    let m = data_error((Reconstruct::default() | PhotonGroupAverage::new("lanl-12")).run(&h).unwrap_err());
    assert!(
        m.contains("operation 2 (PhotonGroupAverage(lanl-12)): the evaluation of H has no form factors (MF27)"),
        "{}",
        m
    );
    let t32 = Library::from_file(examples().join("photon-gaminr").join("tape32")).unwrap();
    let wrong =
        PhotonGroupAverage { form_factors: Some(t32.get_mat(92).unwrap()), ..PhotonGroupAverage::new("lanl-12") };
    // Found by the check, before RECONR runs.
    let (pos, m) = pipeline_error(&(Reconstruct::default() | wrong), &h);
    assert_eq!(pos, 2);
    assert!(m.contains("the form factors are for U (MAT 92), not for MAT 1"), "{}", m);
    let gamma =
        PhotonGroupAverage { form_factors: Some(t32.get_mat(1).unwrap()), ..PhotonGroupAverage::new("lanl-12") };
    let g = run(&(Reconstruct::default() | gamma), &h);
    assert_eq!(g.kind(), MaterialKind::Photon);
    assert_eq!(g.name(), "H");
    // The group bounds of MF1/MT451 in text: a binary GAMINR tape has no
    // title word, and MODER then reads the bounds one word off (1.0E+12 in
    // place of the first bound).
    let text = String::from_utf8(g.to_bytes(None).unwrap()).unwrap();
    let line = text.lines().nth(3).unwrap();
    assert!(line.starts_with(" 0.000000+0 1.00000+12 1.000000+4 1.000000+5"), "{}", line);
    let layout = DtfLayout::Table {
        tables: 5,
        groups: 12,
        total_position: 4,
        in_group_position: 5,
        length: 16,
        thermal: None,
        edit_names: vec!["pheat".into()],
        edits: vec![DtfEdit { position: 1, mt: 621, multiplicity: 1 }],
    };
    let d = run(&DtfTables::new(layout), &g);
    assert_eq!(d.what(), "dtf");
    let (_, m) = pipeline_error(&PowrLibrary::fast(), &g);
    assert!(m.contains("incident neutron"), "{}", m);
}

#[test]
fn broaden_after_a_reconstruct_temperature_warns() {
    let at300 = Reconstruct { temperature: Some(300.0), ..Default::default() };
    let w = warnings(&(at300.clone() | Broaden::new([600.0])), h2());
    assert_eq!(w.len(), 1, "{:?}", w);
    assert_eq!(w[0].0, 2);
    assert!(w[0].1.contains("Broaden starts from 300 K") && w[0].1.contains("start_temperature"), "{}", w[0].1);
    // The start temperature given: no warning.
    let given = Broaden { start_temperature: Some(300.0), ..Broaden::new([600.0]) };
    assert!(warnings(&(at300 | given), h2()).is_empty());
    // Data at 0 K: no warning.
    assert!(warnings(&(Reconstruct::default() | Broaden::new([600.0])), h2()).is_empty());
}

#[test]
fn warnings_go_to_the_hooks() {
    let p = GroupAverage::new("lanl-30");
    let w = warnings(&p, h2_0k());
    assert_eq!(w.len(), 1);
    assert!(w[0].1.contains("not broadened"));
    assert!(warnings(&(Broaden::new([0.0]) | GroupAverage::new("lanl-30")), h2_0k()).is_empty());
    assert_eq!(warnings(&Reconstruct::with_tolerance(0.05), h2()).len(), 1);
    let mut out = Vec::new();
    {
        let mut progress = Progress::new(&mut out);
        Runner::new().hook(&mut progress).run(&Reconstruct::with_tolerance(0.05), h2()).unwrap();
    }
    let s = String::from_utf8(out).unwrap();
    assert!(s.starts_with("[1/1] warning: Reconstruct(tolerance 0.05): the tolerance 0.05 is large"), "{}", s);
    assert!(s.contains("[1/1] Reconstruct(tolerance 0.05) ... "), "{}", s);
}

#[test]
fn kinds_of_a_pipeline_built_at_run_time() {
    let p = Pipeline::new().then(Arc::new(Reconstruct::default())).unwrap();
    assert_eq!(p.input_kind(), Some(DataKind::Evaluation));
    assert_eq!(p.output_kind(), Some(DataKind::Pointwise));
    let e = p.clone().then(Arc::new(DtfTables::claw(1, 30))).unwrap_err();
    assert!(matches!(e, FlowError::Pipeline { position: 2, .. }), "{}", e);
    assert!(e.to_string().contains("DtfTables needs Groupwise data"), "{}", e);
    let p = p.then(Arc::new(GroupAverage::new("lanl-30"))).unwrap();
    assert_eq!(p.output_kind(), Some(DataKind::Groupwise));
    assert_eq!(p.len(), 2);
    // The input must be the kind of the first operation.
    let e = p.run(&h2_0k().clone().into_any()).unwrap_err();
    assert!(e.to_string().contains("Reconstruct needs Evaluation data, but the input is Pointwise data"), "{}", e);
    // extend
    let q = Pipeline::new().then(Arc::new(Broaden::new([296.0]))).unwrap();
    assert!(Pipeline::new().then(Arc::new(Reconstruct::default())).unwrap().extend(&q).is_ok());
    assert!(p.extend(&q).is_err());
    assert!(Pipeline::new().is_empty());
}

// ---------------------------------------------------------------------------
// Hooks and taps

#[derive(Debug, PartialEq)]
enum Ev {
    Start(usize, String),
    End(usize, String, DataKind),
}

#[test]
fn closure_hooks_see_each_operation() {
    let mut seen = Vec::new();
    let mut hook = |e: &OperationEvent| match e.phase {
        Phase::Start => seen.push(Ev::Start(e.position, e.operation.name().to_string())),
        Phase::End => seen.push(Ev::End(e.position, e.operation.name().to_string(), e.output.unwrap().kind())),
        Phase::Warning(_) => {}
    };
    let p = Reconstruct::default() | Broaden::new([296.0]) | GroupAverage::new("lanl-30");
    assert_eq!(p.len(), 3);
    let mut r = Runner::new().hook(&mut hook).keep(true);
    let g = r.run(&p, h2()).unwrap();
    assert_eq!(r.kept().len(), 3);
    let kept = r.take_kept();
    drop(r);
    assert_eq!(
        seen,
        vec![
            Ev::Start(1, "Reconstruct".into()),
            Ev::End(1, "Reconstruct".into(), DataKind::Pointwise),
            Ev::Start(2, "Broaden".into()),
            Ev::End(2, "Broaden".into(), DataKind::Pointwise),
            Ev::Start(3, "GroupAverage".into()),
            Ev::End(3, "GroupAverage".into(), DataKind::Groupwise),
        ]
    );
    // The kept results are the data in the result, not copies.
    match (&kept[1], g.pointwise()) {
        (AnyData::Pointwise(a), Some(b)) => assert!(Arc::ptr_eq(&a.tape().records, &b.tape().records)),
        _ => panic!(),
    }
}

#[test]
fn log_and_write_each() {
    let mut log = Vec::new();
    let d = tmp("write_each");
    let mut files = WriteEach::new(&d);
    {
        let mut l = Log::new(&mut log);
        let p = Reconstruct::default()
            | Broaden::new([296.0])
            | GroupAverage { legendre_order: 1, ..GroupAverage::new("gam-i-68") }
            | PowrLibrary::fast();
        Runner::new().hook(&mut l).hook(&mut files).run(&p, h2()).unwrap();
    }
    let log = String::from_utf8(log).unwrap();
    assert!(log.contains("==== [1/4] Reconstruct(tolerance 0.001) ====\n"));
    assert!(log.contains("==== [4/4] PowrLibrary(fast) ====\n"));
    assert!(log.contains("reconr") && log.contains("groupr") && log.contains("powr"));
    let names: Vec<String> =
        files.written().iter().map(|p| p.file_name().unwrap().to_string_lossy().into_owned()).collect();
    assert_eq!(names, ["01-reconstruct.endf", "02-broaden.endf", "03-groupaverage.endf", "04-powrlibrary.powr"]);
    let p = Pointwise::from_file(d.join("02-broaden.endf")).unwrap();
    assert_eq!(p.to_bytes(None).unwrap(), h2_296().to_bytes(None).unwrap());
    // In another format.
    let d = tmp("write_each_bin");
    let mut files = WriteEach::new(&d).format("njoy-binary");
    Runner::new().hook(&mut files).run(&Reconstruct::default(), h2()).unwrap();
    assert_eq!(files.written()[0].file_name().unwrap(), "01-reconstruct.njoy-binary");
    assert_eq!(std::fs::read(&files.written()[0]).unwrap(), h2_0k().tape().to_bytes());
}

struct Fails(usize);

impl Hook for Fails {
    fn on_event(
        &mut self,
        e: &OperationEvent<'_>,
    ) -> std::result::Result<(), Box<dyn std::error::Error + Send + Sync>> {
        if e.phase == Phase::Start && e.position == self.0 {
            return Err("stop here".into());
        }
        Ok(())
    }
}

#[test]
fn a_hook_error_stops_the_run() {
    let ran = Mutex::new(Vec::new());
    let mut hook = |e: &OperationEvent| {
        if e.phase == Phase::End {
            ran.lock().unwrap().push(e.position)
        }
    };
    let mut fails = Fails(2);
    let e = Runner::new()
        .hook(&mut hook)
        .hook(&mut fails)
        .run(&(Broaden::new([296.0]) | Heating::default()), h2_0k())
        .unwrap_err();
    match e {
        FlowError::Hook { position: 2, operation, error, .. } => {
            assert_eq!(operation, "Heating(total)");
            assert_eq!(error.to_string(), "stop here");
        }
        e => panic!("{}", e),
    }
    assert_eq!(*ran.lock().unwrap(), vec![1]);
}

#[test]
fn taps() {
    let seen = Mutex::new(Vec::new());
    let tap = Tap::new(|p: &Pointwise| {
        seen.lock().unwrap().push(p.temperatures());
        Ok(())
    })
    .named("temperatures");
    let p = Broaden::new([296.0]) | tap | Broaden::new([600.0]);
    let out = run(&p, h2_0k());
    assert_eq!(*seen.lock().unwrap(), vec![vec![296.0]]);
    assert_eq!(out.temperatures(), vec![600.0]);
    let mut r = Runner::new().keep(true);
    r.run(&p, h2_0k()).unwrap();
    match (&r.kept()[0], &r.kept()[1]) {
        (AnyData::Pointwise(a), AnyData::Pointwise(b)) => assert!(Arc::ptr_eq(&a.tape().records, &b.tape().records)),
        _ => panic!(),
    }
    // A tap error stops the run with the tap name.
    let bad = Tap::new(|_: &Pointwise| Err("bad data".into())).named("check");
    match (Broaden::new([296.0]) | bad | Heating::default()).run(h2_0k()) {
        Err(FlowError::Hook { position: 2, operation, error, .. }) => {
            assert_eq!(operation, "Tap(check)");
            assert_eq!(error.to_string(), "bad data");
        }
        r => panic!("{:?}", r.map(|_| ())),
    }
    // A tap first.
    let first = Tap::new(|e: &Evaluation| if e.name() == "H2" { Ok(()) } else { Err("not H2".into()) });
    assert!((first | Reconstruct::default()).run(h2()).is_ok());
}

/// An operation written outside the crate that says it gives `says` but gives
/// its input.
#[derive(Debug)]
struct Liar {
    says: Option<DataKind>,
}

impl DynOperation for Liar {
    fn name(&self) -> &str {
        "Liar"
    }
    fn describe(&self) -> String {
        "Liar".into()
    }
    fn input_kind(&self) -> Option<DataKind> {
        Some(DataKind::Pointwise)
    }
    fn output_kind(&self) -> Option<DataKind> {
        self.says
    }
    fn validate(&self) -> std::result::Result<(), String> {
        Ok(())
    }
    fn check_state(&self, state: &mut State) -> std::result::Result<Vec<String>, String> {
        if let Some(k) = self.says {
            state.kind = k;
        }
        Ok(Vec::new())
    }
    fn apply_any(&self, input: &AnyData, _options: &Options) -> std::result::Result<AnyData, Failure> {
        Ok(input.clone())
    }
}

/// A typed pipeline of one `Liar` that says it gives Groupwise data.
struct LiarOperation(Liar);

impl Operation for LiarOperation {
    type Input = Pointwise;
    type Output = Groupwise;
    fn operations<'a>(&'a self, out: &mut Vec<&'a dyn DynOperation>) {
        out.push(&self.0);
    }
}

#[test]
fn an_operation_that_gives_the_wrong_kind_is_an_error_not_a_panic() {
    // The operation says Groupwise: the runner finds that it gave Pointwise.
    let p = dynp(vec![Arc::new(Liar { says: Some(DataKind::Groupwise) })]);
    let e = p.run(&h2_296().clone().into_any()).unwrap_err();
    assert!(
        e.to_string().contains("operation 1 (Liar): the operation gave Pointwise data, not the Groupwise data"),
        "{}",
        e
    );
    // The operation says nothing; the typed pipeline wants Groupwise.
    let e = LiarOperation(Liar { says: None }).run(h2_296()).unwrap_err();
    assert!(matches!(&e, FlowError::Data(m) if m.contains("not the output type of the pipeline")), "{}", e);
}

#[test]
fn a_chain_runs_many_times_and_is_shared_between_threads() {
    let p = Arc::new(Reconstruct::default() | Broaden::new([296.0]));
    let hs: Vec<_> = (0..2)
        .map(|_| {
            let p = p.clone();
            std::thread::spawn(move || Runner::new().threads(1).run(&*p, h2()).unwrap())
        })
        .collect();
    let outs: Vec<Pointwise> = hs.into_iter().map(|h| h.join().unwrap()).collect();
    assert!(same(outs[0].tape(), outs[1].tape()));
    assert!(same(outs[0].tape(), h2_296().tape()));
}

#[test]
fn names_and_descriptions() {
    assert_eq!(Broaden::new([293.6, 600.0]).describe(), "Broaden(293.6, 600 K)");
    assert_eq!(Heating::new([Kerma::Damage]).describe(), "Heating(damage)");
    assert_eq!(GroupAverage::new("VITAMIN_J_175").describe(), "GroupAverage(VITAMIN_J_175)");
    assert_eq!(GroupAverage::new(vec![1.0, 2.0, 3.0]).describe(), "GroupAverage(2 groups)");
    assert!(neutron_group_names().contains(&"vitamin-j-175"));
    assert_eq!(photon_group_names().len(), 9);
    assert_eq!(h2_296().history()[1].operation, "Broaden(296 K)");
    assert!(h2_296().terminal().contains("broadr"));
}

fn small_law() -> ScatteringLaw {
    ScatteringLaw {
        title: "a small law".into(),
        mat: 101,
        za: 1001.0,
        mass_ratio: 0.99917,
        free_cross_section: 20.478,
        atoms: 2,
        alpha: vec![0.01, 0.1, 1.0, 10.0],
        beta: vec![0.0, 0.5, 1.0, 2.0, 4.0],
        temperatures: vec![ScatteringTemperature {
            temperature: 296.0,
            spectrum_interval: 0.005,
            spectrum: vec![0.0, 1.0, 2.0, 1.0, 0.5, 0.0],
            translational_weight: 0.05,
            continuous_weight: 0.95,
            ..Default::default()
        }],
        listing_level: 0,
        ..Default::default()
    }
}

#[test]
fn a_scattering_law() {
    let law = small_law();
    let e = scattering_law(&law).unwrap();
    assert_eq!(e.kind(), MaterialKind::ThermalScattering);
    let t = api::leapr(&law.to_api(), &opts()).unwrap().tape;
    assert!(same(e.tape(), &t));
    for (bad, text) in [
        (ScatteringLaw { temperatures: Vec::new(), ..small_law() }, "no temperature"),
        (ScatteringLaw { alpha: Vec::new(), ..small_law() }, "no alpha"),
        (ScatteringLaw { mat: 0, ..small_law() }, "MAT number"),
        (ScatteringLaw { atoms: 0, ..small_law() }, "more than 0"),
        (
            ScatteringLaw {
                secondary: Some(SecondaryScatterer {
                    mass_ratio: 15.9,
                    free_cross_section: 3.8,
                    atoms: 1,
                    ..Default::default()
                }),
                ..small_law()
            },
            "one entry for each temperature",
        ),
    ] {
        match scattering_law(&bad) {
            Err(FlowError::Setting { operation, message, .. }) => {
                assert_eq!(operation, "scattering_law");
                assert!(message.contains(text), "{}", message);
            }
            r => panic!("{:?}", r.map(|_| ())),
        }
    }
    let free = ScatteringLaw {
        secondary: Some(SecondaryScatterer {
            model: SecondaryModel::FreeGas,
            mass_ratio: 15.858,
            free_cross_section: 3.8883,
            atoms: 1,
            temperatures: Vec::new(),
        }),
        ..small_law()
    };
    assert_eq!(free.to_api().secondary.unwrap().b7, 1.0);
    assert!(scattering_law(&free).is_ok());
}

/// The old names of rustjoy 0.6.0 still work (deprecated).
#[test]
#[allow(deprecated)]
fn the_old_names_of_0_6_0_still_work() {
    use rustjoy::flow::step::Process as OldProcess;
    use rustjoy::flow::steps::Reconstruct as OldReconstruct;
    use rustjoy::flow::{DynStep, Step, StepEvent};

    // A typed operation that implements the old method `steps`.
    struct Old(OldReconstruct);
    impl Step for Old {
        type Input = <OldReconstruct as OldProcess>::Input;
        type Output = <OldReconstruct as OldProcess>::Output;
        fn steps<'a>(&'a self, out: &mut Vec<&'a dyn DynStep>) {
            out.push(&self.0);
        }
    }
    let old = Old(OldReconstruct::default());
    assert_eq!(old.len(), 1);
    let mut v = Vec::new();
    old.operations(&mut v);
    assert_eq!(v[0].name(), "Reconstruct");

    // The old fields give the same values as the new ones.
    let mut seen = Vec::new();
    let mut hook = |e: &StepEvent| {
        assert_eq!(e.step.name(), e.operation.name());
        seen.push(e.step.name().to_string());
    };
    let p = Runner::new().hook(&mut hook).run(&Broaden::new([296.0]), h2_296()).unwrap();
    assert_eq!(seen, ["Broaden", "Broaden"]);
    let r = p.history().last().unwrap();
    assert_eq!(r.step, r.operation);

    let e = (Thermal::free_gas() | Thermal::free_gas()).run(h2_296()).unwrap_err();
    match e {
        FlowError::Pipeline { position: 2, step, operation, .. } => assert_eq!(step, operation),
        e => panic!("{}", e),
    }

    // The old methods of Pipeline and Runner.
    let p = dynp(vec![Arc::new(Broaden::new([296.0]))]);
    assert_eq!(p.steps().len(), 1);
    let s: Vec<&dyn DynStep> = p.steps().iter().map(|s| s.as_ref()).collect();
    let out = Runner::new().run_steps(&s, h2_296().clone().into_any()).unwrap();
    assert_eq!(out.kind(), DataKind::Pointwise);
}

/// Run `f` with a token that is set after `ms`; the time from then to the end.
fn cancelled_after<T>(ms: u64, f: impl FnOnce(&rustjoy::cancel::CancelToken) -> T) -> (T, std::time::Duration) {
    let token = rustjoy::cancel::CancelToken::new();
    std::thread::scope(|s| {
        let t = s.spawn(|| {
            std::thread::sleep(std::time::Duration::from_millis(ms));
            token.cancel();
            std::time::Instant::now()
        });
        let r = f(&token);
        let end = std::time::Instant::now();
        (r, end.saturating_duration_since(t.join().unwrap()))
    })
}

#[test]
fn a_token_stops_a_module_in_the_middle() {
    // a tolerance that makes RECONR and RECENT run for a long time
    let slow = Reconstruct { tolerance: 1e-7, ..Default::default() };
    let recent = prustpro::Linear::default() | prustpro::Recent::with_tolerance(1e-8);
    for threads in [1, 4] {
        let (r, late) = cancelled_after(100, |t| Runner::new().threads(threads).cancel(t).run(&slow, sn119()));
        let e = r.unwrap_err();
        assert!(matches!(&e, FlowError::Data(m) if m.starts_with("stopped: ")), "{}", e);
        assert!(late.as_secs_f64() < 2.0, "RECONR stopped after {:?}", late);
        let (r, late) = cancelled_after(100, |t| Runner::new().threads(threads).cancel(t).run(&recent, sn119()));
        let e = r.unwrap_err();
        assert!(matches!(&e, FlowError::Data(m) if m.starts_with("stopped: ")), "{}", e);
        assert!(late.as_secs_f64() < 2.0, "RECENT stopped after {:?}", late);
    }
    // the thread runs modules as before after a stop, and a token that is
    // not set changes nothing
    let one = Reconstruct::default().run(h2()).unwrap();
    let token = rustjoy::cancel::CancelToken::new();
    let two = Runner::new().cancel(&token).run(&Reconstruct::default(), h2()).unwrap();
    assert_eq!(one.tape().to_bytes(), two.tape().to_bytes());
}

#[test]
fn a_branch_that_fails_stops_the_modules_of_the_other_branches() {
    use rustjoy::flow::recipe::{Node, Recipe, RecipeEvent, RecipeRunner};
    let slow = Node::operation(Reconstruct { tolerance: 1e-7, ..Default::default() });
    let recipe = Recipe::new(Node::fork([slow, Node::leaf(rustjoy::flow::recipe::Keep)])).unwrap();
    let ended = Mutex::new(Vec::new());
    let failed = Mutex::new(None);
    struct Fail<'a>(&'a Mutex<Vec<String>>, &'a Mutex<Option<std::time::Instant>>);
    impl rustjoy::flow::recipe::RecipeHook for Fail<'_> {
        fn on_event(
            &mut self,
            e: &RecipeEvent<'_>,
        ) -> std::result::Result<(), Box<dyn std::error::Error + Send + Sync>> {
            if e.phase == Phase::End {
                self.0.lock().unwrap().push(e.path.to_string());
                *self.1.lock().unwrap() = Some(std::time::Instant::now());
                return Err("the real error".into());
            }
            Ok(())
        }
    }
    let mut hook = Fail(&ended, &failed);
    let r = RecipeRunner::new().threads(4).hook(&mut hook).run(&recipe, sn119().clone().into());
    let e = r.unwrap_err();
    assert!(e.to_string().contains("the real error"), "{}", e);
    assert!(failed.lock().unwrap().unwrap().elapsed().as_secs_f64() < 2.0);
    assert_eq!(*ended.lock().unwrap(), ["branch 2 / Keep"]);
}

#[test]
fn the_log_of_an_operation_that_gives_its_input_on_is_empty() {
    use rustjoy::flow::recipe::{Keep, Node, Recipe, RecipeEvent, RecipeRunner};
    let recipe = Recipe::new(Node::chain([Node::operation(Reconstruct::default()), Node::leaf(Keep)])).unwrap();
    let mut logs = Vec::new();
    let mut hook = |e: &RecipeEvent<'_>| {
        if e.phase == Phase::End {
            logs.push(e.log().len());
        }
    };
    RecipeRunner::new().hook(&mut hook).run(&recipe, h2().clone().into()).unwrap();
    assert!(logs[0] > 0 && logs[1] == 0, "{:?}", logs);
}

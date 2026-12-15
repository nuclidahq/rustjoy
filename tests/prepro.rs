//! Integration tests for the PREPRO library API (`rustjoy::prepro`) and
//! composable PREPRO + NJOY pipelines (`rustjoy::flow`).

use std::path::Path;
use std::thread;

use rustjoy::flow::prustpro as pp;
use rustjoy::flow::*;
use rustjoy::prepro;
use rustjoy::tape::{Mode, Tape};

fn example_tape(dir: &str) -> Tape {
    let p = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples").join(dir).join("tape20");
    Tape::from_file(p, Mode::Text).expect("read example tape20")
}

fn example_eval(dir: &str) -> Evaluation {
    let p = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples").join(dir).join("tape20");
    Evaluation::from_file(p).expect("read example evaluation")
}

#[test]
fn low_level_prepro_chain_and_idempotency() {
    let h2 = example_tape("h2-reconr");
    let c1 = prepro::endf2c(&h2).expect("endf2c");
    let l1 = prepro::linear(&c1.tape, &prepro::LinearOpts::default()).expect("linear");
    let r1 = prepro::recent(&l1.tape, &prepro::RecentOpts::default()).expect("recent");
    let s1 = prepro::sigma1(&r1.tape, &prepro::Sigma1Opts { temperature: 293.6, ..Default::default() })
        .expect("sigma1");
    let f1 = prepro::fixup(&s1.tape, &prepro::FixupOpts::default()).expect("fixup");
    let d1 = prepro::dictin(&f1.tape).expect("dictin");

    assert!(!d1.tape.records.is_empty());
    assert!(!s1.listing.is_empty());

    // Running again produces byte-for-byte identical output
    let s2 = prepro::sigma1(&r1.tape, &prepro::Sigma1Opts { temperature: 293.6, ..Default::default() })
        .expect("sigma1 second run");
    assert_eq!(s1.tape.to_bytes(), s2.tape.to_bytes());
}

#[test]
fn prepro_concurrent_threads_are_deterministic() {
    let h2 = example_tape("h2-reconr");
    let lin = prepro::linear(&h2, &prepro::LinearOpts::default()).expect("linear").tape;
    let rec = prepro::recent(&lin, &prepro::RecentOpts::default()).expect("recent").tape;
    let reference = prepro::sigma1(&rec, &prepro::Sigma1Opts { temperature: 300.0, ..Default::default() })
        .expect("sigma1 reference")
        .tape
        .to_bytes();

    let handles: Vec<_> = (0..4)
        .map(|_| {
            let t = rec.clone();
            thread::spawn(move || {
                prepro::sigma1(&t, &prepro::Sigma1Opts { temperature: 300.0, ..Default::default() })
                    .expect("sigma1 thread")
                    .tape
                    .to_bytes()
            })
        })
        .collect();

    for h in handles {
        assert_eq!(h.join().expect("thread join"), reference);
    }
}

#[test]
fn pure_prepro_pipeline_flow() {
    let h2 = example_eval("h2-reconr");
    let pipe = pp::Endf2c
        | pp::Linear::default()
        | pp::Recent::default()
        | pp::Sigma1::new(293.6)
        | pp::Legend::default()
        | pp::Fixup::default()
        | pp::Dictin;
    let pw = pipe.run(&h2).expect("pure PREPRO pipeline");
    assert_eq!(pw.name(), "H2");
    assert_eq!(pw.temperatures().len(), 1);
    assert!((pw.temperatures()[0] - 293.6).abs() < 1e-3);
    assert_eq!(pw.history().len(), 6);

    // Pipe into Groupie -> Product
    let prod = pp::Groupie::default().run(&pw).expect("Groupie");
    assert_eq!(prod.what(), "groupie");
    assert!(!prod.log().is_empty());
}

#[test]
fn mixed_prepro_to_njoy_pipeline() {
    // PREPRO Endf2c + Linear + Recent -> NJOY Broaden + Heating + GroupAverage
    let h2 = example_eval("h2-reconr");
    let pipe = pp::Endf2c
        | pp::Linear::default()
        | pp::Recent::default()
        | Broaden::new([296.0])
        | Heating::default()
        | GroupAverage::new("lanl-30");
    let gendf = pipe.run(&h2).expect("PREPRO -> NJOY pipeline");
    assert_eq!(gendf.name(), "H2");
    assert!(!gendf.tape().records.is_empty());
    assert_eq!(gendf.history().len(), 5);
}

#[test]
fn mixed_prepro_sigma1_to_njoy_heating_and_groupr() {
    // PREPRO Linear + Recent + Sigma1 -> NJOY Heating + GroupAverage
    let h2 = example_eval("h2-reconr");
    let pipe = pp::Linear::default()
        | pp::Recent::default()
        | pp::Sigma1::new(296.0)
        | Heating::default()
        | GroupAverage::new("lanl-30");
    let gendf = pipe.run(&h2).expect("PREPRO Sigma1 -> NJOY Heating + GroupAverage");
    assert_eq!(gendf.name(), "H2");
    assert!(!gendf.tape().records.is_empty());
}

#[test]
fn mixed_njoy_reconstruct_to_prepro_sigma1_to_njoy_heating() {
    // NJOY Reconstruct -> PREPRO Sigma1 (auto-splices MF=2) -> NJOY Heating + GroupAverage
    let h2 = example_eval("h2-reconr");
    let pipe = Reconstruct::default()
        | pp::Sigma1::new(296.0)
        | Heating::default()
        | GroupAverage::new("lanl-30");
    let gendf = pipe.run(&h2).expect("NJOY Reconstruct -> PREPRO Sigma1 -> NJOY");
    assert_eq!(gendf.name(), "H2");
    assert!(!gendf.tape().records.is_empty());
}

#[test]
fn mixed_njoy_to_prepro_groupie() {
    // NJOY Reconstruct + Broaden (binary PENDF) -> PREPRO Groupie (auto text conversion)
    let h2 = example_eval("h2-reconr");
    let pipe = Reconstruct::default() | Broaden::new([296.0]) | pp::Groupie::default();
    let prod = pipe.run(&h2).expect("NJOY -> PREPRO Groupie");
    assert_eq!(prod.what(), "groupie");
    assert!(!prod.log().is_empty());
}

#[test]
fn prepro_merge_and_error_handling() {
    let h2 = example_eval("h2-reconr");
    let b10 = example_eval("b10-gaspr");
    let lib = pp::prepro_merge(&[&h2, &b10], "H2 + B10").expect("prepro_merge");
    assert_eq!(lib.len(), 2);
    assert!(lib.contains("H2"));
    assert!(lib.contains("B10"));

    // Invalid setting caught before running
    let bad = pp::Linear::with_tolerance(-0.5);
    let err = bad.run(&h2).unwrap_err();
    assert!(matches!(err, FlowError::Setting { .. }), "unexpected: {:?}", err);

    // Unknown program returns PreproError
    let err = prepro::run_program("nonexistent_prog", &[]).unwrap_err();
    assert!(err.message.contains("unknown PREPRO program"));
}

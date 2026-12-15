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

/// Run the `prustpro` CLI binary in a fresh temporary directory with the given
/// input files and return the bytes of `ENDFB.OUT`.
fn run_cli(program: &str, files: &[(&str, &[u8])]) -> Vec<u8> {
    use std::process::Command;
    use std::sync::atomic::{AtomicUsize, Ordering};
    static COUNTER: AtomicUsize = AtomicUsize::new(0);
    let id = COUNTER.fetch_add(1, Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!("rustjoy_prepro_cli_{}_{}_{}", std::process::id(), program, id));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).expect("create temp dir");
    for (name, data) in files {
        std::fs::write(dir.join(name), data).expect("write temp input");
    }
    let exe = env!("CARGO_BIN_EXE_prustpro");
    let status = Command::new(exe)
        .arg(program)
        .current_dir(&dir)
        .status()
        .expect("run prustpro CLI");
    assert!(status.success(), "prustpro {} exited with {:?}", program, status);
    let out = std::fs::read(dir.join("ENDFB.OUT")).expect("read ENDFB.OUT");
    let _ = std::fs::remove_dir_all(&dir);
    out
}

#[test]
fn nis_decks_byte_identical_to_prustpro_cli() {
    let h2 = example_tape("h2-reconr");
    let h2_bytes = h2.to_bytes();

    // 1. LINEAR (nis card 1: 0 0 1.0e-10 1 0, tolerance 1e-4)
    let lin_inp = concat!(
        "          0          0 1.00000-10          1          0\n",
        "ENDFB.IN\n",
        "ENDFB.OUT\n",
        "\n",
        " 0.0        1.00000-04\n",
        "\n",
    );
    let lin_cli = run_cli("linear", &[("LINEAR.INP", lin_inp.as_bytes()), ("ENDFB.IN", &h2_bytes)]);
    let lin_api = prepro::linear(
        &h2,
        &prepro::LinearOpts {
            tolerance: 1.0e-4,
            minimum_cross_section: 1.0e-10,
            ..Default::default()
        },
    )
    .expect("linear api");
    assert_eq!(lin_api.tape.to_bytes(), lin_cli, "LINEAR output differs from CLI");

    // 2. RECENT (nis card 1: 0 1.0e-10 1 1 1 1, MAT 1-9999, 4-point tolerance table)
    let tol_table = vec![(0.0, 1.0e-3), (1.0e2, 1.0e-3), (1.0e4, 1.0e-3), (2.0e7, 1.0e-3)];
    let rec_inp = concat!(
        "          0 1.00000-10          1          1          1          1\n",
        "ENDFB.IN\n",
        "ENDFB.OUT\n",
        "          1       9999\n",
        "\n",
        " 0.0        0.00100000\n",
        " 100.000000 0.00100000\n",
        " 10000.0000 0.00100000\n",
        " 20000000.0 0.00100000\n",
        "\n",
    );
    let rec_cli = run_cli("recent", &[("RECENT.INP", rec_inp.as_bytes()), ("ENDFB.IN", &lin_cli)]);
    let rec_api = prepro::recent(
        &lin_api.tape,
        &prepro::RecentOpts {
            tolerance_table: tol_table.clone(),
            minimum_cross_section: 1.0e-10,
            output_no_background: true,
            edit_mode: 1,
            make_non_negative: true,
            monitor: true,
            ranges: vec![(1, 9999)],
            ..Default::default()
        },
    )
    .expect("recent api");
    assert_eq!(rec_api.tape.to_bytes(), rec_cli, "RECENT output differs from CLI");

    // 3. SIGMA1 (293.6 K, minimum 1e-10, same 4-point tolerance table)
    let sig_inp = concat!(
        "          0          0 293.600000 1.00000-10          1          0\n",
        "ENDFB.IN\n",
        "ENDFB.OUT\n",
        "\n",
        " 0.0        0.00100000\n",
        " 100.000000 0.00100000\n",
        " 10000.0000 0.00100000\n",
        " 20000000.0 0.00100000\n",
        "\n",
    );
    let sig_cli = run_cli("sigma1", &[("SIGMA1.INP", sig_inp.as_bytes()), ("ENDFB.IN", &rec_cli)]);
    let sig_api = prepro::sigma1(
        &rec_api.tape,
        &prepro::Sigma1Opts {
            temperature: 293.6,
            tolerance_table: tol_table,
            minimum_cross_section: 1.0e-10,
            ..Default::default()
        },
    )
    .expect("sigma1 api");
    assert_eq!(sig_api.tape.to_bytes(), sig_cli, "SIGMA1 output differs from CLI");

    // 4. MERGER with selective request ranges (MERGE_SELECT on single tape)
    let merge_requests = vec![
        (1, 1, 1, 9999, 2, 999),
        (1, 3, 1, 9999, 3, 2),
        (1, 3, 4, 9999, 3, 999),
        (1, 4, 1, 9999, 99, 999),
    ];
    let mer_inp = concat!(
        "ENDFB.OUT\n",
        "MERGED ENDF TAPE                                                     1 0\n",
        "ENDFB.IN1\n",
        "END\n",
        "     1 1  1  9999 2999\n",
        "     1 3  1  9999 3  2\n",
        "     1 3  4  9999 3999\n",
        "     1 4  1  999999999\n",
        "\n",
    );
    let mer_cli = run_cli("merger", &[("MERGER.INP", mer_inp.as_bytes()), ("ENDFB.IN1", &sig_cli)]);
    let mer_api = prepro::merger(
        &[&sig_api.tape],
        &prepro::MergerOpts {
            requests: merge_requests,
            ..Default::default()
        },
    )
    .expect("merger api");
    assert_eq!(mer_api.tape.to_bytes(), mer_cli, "MERGER with requests differs from CLI");

    // 5. FIXUP with exact nis flag string 10001100110001
    let fix_inp = "10001100110001\nENDFB.IN\nENDFB.OUT\n\n";
    let fix_cli = run_cli("fixup", &[("FIXUP.INP", fix_inp.as_bytes()), ("ENDFB.IN", &sig_cli)]);
    let fix_api = prepro::fixup(
        &sig_api.tape,
        &prepro::FixupOpts {
            delete_mode: 0,
            reconstruct_mode: 1,
            make_non_negative: true,
            delete_out_of_order: false,
            delete_duplicates: false,
            check_order: true,
            check_legal_mf_mt: true,
            create_missing: false,
            insert_points: false,
            uniform_grid: false,
            delete_zero_sections: true,
            rules: Vec::new(),
            raw_input: None,
        },
    )
    .expect("fixup api");
    assert_eq!(fix_api.tape.to_bytes(), fix_cli, "FIXUP 10001100110001 differs from CLI");

    // 6. DICTIN
    let dic_inp = "ENDFB.IN\nENDFB.OUT\n";
    let dic_cli = run_cli("dictin", &[("DICTIN.INP", dic_inp.as_bytes()), ("ENDFB.IN", &fix_cli)]);
    let dic_api = prepro::dictin(&fix_api.tape).expect("dictin api");
    assert_eq!(dic_api.tape.to_bytes(), dic_cli, "DICTIN differs from CLI");

    // 7. GROUPIE with custom group bounds (nis-style: band_method=0, weight_spectrum=-1, tol=1e-3, extend_low=true)
    let bounds = vec![1.0e-5, 1.0e-2, 1.0, 1.0e2, 1.0e4, 1.0e6, 2.0e7];
    let grp_inp = concat!(
        "          0          6          0         -1 0.00100000          0   1\n",
        "ENDFB.IN\n",
        "ENDFB.OUT\n",
        "          1          1          1          1          1 0.0       \n",
        "\n",
        "\n",
        " 1.00000-05 0.01000000 1.00000000 100.000000 10000.0000 1000000.00\n",
        " 20000000.0\n",
    );
    let grp_cli = run_cli("groupie", &[("GROUPIE.INP", grp_inp.as_bytes()), ("ENDFB.IN", &dic_cli)]);
    let grp_api = prepro::groupie(
        &dic_api.tape,
        &prepro::GroupieOpts {
            group_bounds: bounds,
            band_method: 0,
            weight_spectrum: -1,
            tolerance: 1.0e-3,
            sigma0_option: 0,
            extend_low: true,
            ..Default::default()
        },
    )
    .expect("groupie api");
    assert_eq!(grp_api.tape.to_bytes(), grp_cli, "GROUPIE with custom group_bounds differs from CLI");
}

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

    // An empty label gives MERGER's default label and tape number
    let lib_default = pp::prepro_merge(&[&h2, &b10], "").expect("prepro_merge default label");
    let direct = prepro::merger(&[h2.tape(), b10.tape()], &prepro::MergerOpts::default()).expect("merger");
    assert_eq!(lib_default.tape().to_bytes(), direct.tape.to_bytes());
    let bytes = lib_default.tape().to_bytes();
    let first = std::str::from_utf8(&bytes[..72]).unwrap();
    assert_eq!(first, format!("{:<66}{:>4}{:>2}", "MERGED ENDF TAPE", 1, 0));

    // Invalid setting caught before running
    let bad = pp::Linear::with_tolerance(-0.5);
    let err = bad.run(&h2).unwrap_err();
    assert!(matches!(err, FlowError::Setting { .. }), "unexpected: {:?}", err);

    // Unknown program returns PreproError
    let err = prepro::run_program("nonexistent_prog", &[]).unwrap_err();
    assert!(err.message.contains("unknown PREPRO program"));
}

/// Run the `prustpro` CLI binary in a fresh temporary directory with the given
/// input files and return the bytes of each requested output file that exists.
fn run_cli_files(
    program: &str,
    files: &[(&str, &[u8])],
    outputs: &[&str],
) -> std::collections::BTreeMap<String, Vec<u8>> {
    use std::collections::BTreeMap;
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
    let mut map = BTreeMap::new();
    for &name in outputs {
        if let Ok(bytes) = std::fs::read(dir.join(name)) {
            if !bytes.is_empty() {
                map.insert(name.to_string(), bytes);
            }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
    map
}

/// Run the `prustpro` CLI binary in a fresh temporary directory with the given
/// input files and return the bytes of `ENDFB.OUT`.
fn run_cli(program: &str, files: &[(&str, &[u8])]) -> Vec<u8> {
    run_cli_files(program, files, &["ENDFB.OUT"])
        .remove("ENDFB.OUT")
        .expect("read ENDFB.OUT")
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

#[test]
fn remaining_wrapped_modules_byte_identical_to_prustpro_cli() {
    let h2 = example_tape("h2-reconr");
    let h2_bytes = h2.to_bytes();

    // Prepare linearized + broadened H-2 tape for downstream modules
    let lin = prepro::linear(&h2, &prepro::LinearOpts::default()).expect("linear");
    let sig = prepro::sigma1(&lin.tape, &prepro::Sigma1Opts::default()).expect("sigma1");
    let sig_bytes = sig.tape.to_bytes();

    // 1. ENDF2C
    let e2c_cli = run_cli("endf2c", &[("ENDFB.IN", &h2_bytes)]);
    let e2c_api = prepro::endf2c(&h2).expect("endf2c api");
    assert_eq!(e2c_api.tape.to_bytes(), e2c_cli, "ENDF2C output differs from CLI");

    // 2. ACTIVATE (H-2 has MF=3 and MF=9)
    let act_inp = "ENDFB.IN\nENDFB.OUT\n";
    let act_cli = run_cli("activate", &[("ACTIVATE.INP", act_inp.as_bytes()), ("ENDFB.IN", &sig_bytes)]);
    let act_api = prepro::activate(&sig.tape).expect("activate api");
    assert_eq!(act_api.tape.to_bytes(), act_cli, "ACTIVATE output differs from CLI");

    // 3. SIXPAK (H-2 has MF=6/MT=16)
    let six_inp = "ENDFB.IN\n\n";
    let six_names = ["ENDFB.MF3", "ENDFB.MF4", "ENDFB.MF5", "ENDFB.MF9", "ENDFB.M12", "ENDFB.M14", "ENDFB.M15"];
    let six_cli = run_cli_files(
        "sixpak",
        &[("SIXPAK.INP", six_inp.as_bytes()), ("ENDFB.IN", &sig_bytes)],
        &six_names,
    );
    let six_api = prepro::sixpak(&sig.tape, &prepro::SixpakOpts::default()).expect("sixpak api");
    let six_api_pairs = [
        ("ENDFB.MF3", &six_api.mf3),
        ("ENDFB.MF4", &six_api.mf4),
        ("ENDFB.MF5", &six_api.mf5),
        ("ENDFB.MF9", &six_api.mf9),
        ("ENDFB.M12", &six_api.mf12),
        ("ENDFB.M14", &six_api.mf14),
        ("ENDFB.M15", &six_api.mf15),
    ];
    for (fname, opt_tape) in six_api_pairs {
        assert_eq!(
            opt_tape.as_ref().map(|t| t.to_bytes()),
            six_cli.get(fname).cloned(),
            "SIXPAK {} differs from CLI",
            fname
        );
    }

    // 4. LEGEND (H-2 has MF=4/MT=2)
    let leg_inp = concat!(
        " 0.00100000          0          1          1          0          0\n",
        "ENDFB.IN\n",
        "ENDFB.OUT\n",
        "\n",
    );
    let leg_cli = run_cli("legend", &[("LEGEND.INP", leg_inp.as_bytes()), ("ENDFB.IN", &sig_bytes)]);
    let leg_api = prepro::legend(&sig.tape, &prepro::LegendOpts::default()).expect("legend api");
    assert_eq!(leg_api.tape.to_bytes(), leg_cli, "LEGEND output differs from CLI");

    // 5. SPECTRA
    let spc_inp = concat!(
        "          0          0 0.0                 1\n",
        "ENDFB.IN\n",
        "ENDFB.OUT\n",
        "\n",
        " 0.0        0.00100000\n",
        "\n",
    );
    let spc_cli = run_cli("spectra", &[("SPECTRA.INP", spc_inp.as_bytes()), ("ENDFB.IN", &sig_bytes)]);
    let spc_api = prepro::spectra(&sig.tape, &prepro::SpectraOpts::default()).expect("spectra api");
    assert_eq!(spc_api.tape.to_bytes(), spc_cli, "SPECTRA output differs from CLI");

    // 6. MIXER
    let mix_inp = concat!(
        "MIXER composite material                                            \n",
        "                                                                    \n",
        "ENDFB.IN\n",
        "ENDFB.OUT\n",
        "          1     1 3  1          1\n",
        "       1002          1 1.00000000\n",
        "\n",
    );
    let mix_cli = run_cli("mixer", &[("MIXER.INP", mix_inp.as_bytes()), ("ENDFB.IN", &sig_bytes)]);
    let mix_api = prepro::mixer(
        &sig.tape,
        &prepro::MixerOpts {
            components: vec![(1002, 1, 1.0)],
            ..Default::default()
        },
    )
    .expect("mixer api");
    assert_eq!(mix_api.tape.to_bytes(), mix_cli, "MIXER output differs from CLI");

    // 7. VIRGIN (compare PLOTTAB.CUR byte-for-byte and VIRGIN.LST excluding timing lines)
    let vir_inp = concat!(
        "ENDFB.IN\n",
        "VIRGIN calculation                                                      \n",
        "                                                                        \n",
        "  1002    1 1.00000000  1002    0 1.00000000     2  -10   -1 1100\n",
        " 293.600000 1.00000000 1.00000000          0\n",
        " 1.00000000 2.00000000\n",
    );
    let vir_cli = run_cli_files(
        "virgin",
        &[("VIRGIN.INP", vir_inp.as_bytes()), ("ENDFB.IN", &sig_bytes)],
        &["PLOTTAB.CUR", "VIRGIN.LST"],
    );
    let vir_api = prepro::virgin(
        &sig.tape,
        &prepro::VirginOpts {
            za_total: 1002,
            mt_total: 1,
            thicknesses: vec![1.0, 2.0],
            ..Default::default()
        },
    )
    .expect("virgin api");
    assert_eq!(
        vir_api.plottab,
        vir_cli.get("PLOTTAB.CUR").cloned(),
        "VIRGIN PLOTTAB.CUR differs from CLI"
    );
    let strip_timing = |bytes: &[u8]| -> Vec<String> {
        String::from_utf8_lossy(bytes)
            .lines()
            .filter(|l| !l.contains("Total Execution Time"))
            .map(str::to_string)
            .collect()
    };
    assert_eq!(
        strip_timing(&vir_api.listing),
        strip_timing(vir_cli.get("VIRGIN.LST").expect("VIRGIN.LST")),
        "VIRGIN.LST differs from CLI"
    );
}

#[test]
fn resonant_nuclide_sigma1_byte_identical_to_cli() {
    let sn119_path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("examples")
        .join("endf")
        .join("n-050_Sn_119-ENDF8.0.endf");
    let sn119 = Tape::from_file(sn119_path, Mode::Text).expect("read Sn-119 ENDF");
    let lin = prepro::linear(&sn119, &prepro::LinearOpts::default()).expect("linear Sn-119");
    let rec = prepro::recent(&lin.tape, &prepro::RecentOpts::default()).expect("recent Sn-119");
    let rec_bytes = rec.tape.to_bytes();

    let sig_inp = concat!(
        "          0          0 293.600000 1.00000-30          1          0\n",
        "ENDFB.IN\n",
        "ENDFB.OUT\n",
        "\n",
        " 0.0        0.00100000\n",
        "\n",
    );
    let t0 = std::time::Instant::now();
    let sig_api = prepro::sigma1(&rec.tape, &prepro::Sigma1Opts { temperature: 293.6, ..Default::default() })
        .expect("sigma1 api Sn-119");
    let api_ms = t0.elapsed().as_secs_f64() * 1000.0;

    let t1 = std::time::Instant::now();
    let sig_cli = run_cli("sigma1", &[("SIGMA1.INP", sig_inp.as_bytes()), ("ENDFB.IN", &rec_bytes)]);
    let cli_ms = t1.elapsed().as_secs_f64() * 1000.0;

    eprintln!("Sn-119 SIGMA1 wall-clock: api={:.1}ms cli={:.1}ms", api_ms, cli_ms);
    assert_eq!(sig_api.tape.to_bytes(), sig_cli, "Sn-119 SIGMA1 differs from CLI");
}

#[test]
fn recent_honors_tolerance_and_tolerance_table_when_ranges_empty() {
    let sn119 = example_eval("sn119-heatr");
    let lin = pp::Linear::default().run(&sn119).expect("linear Sn-119");

    let fine = pp::Recent::with_tolerance(1e-4).run(&lin).expect("recent 1e-4");
    let coarse = pp::Recent::with_tolerance(1e-2).run(&lin).expect("recent 1e-2");
    assert_ne!(
        fine.tape().to_bytes(),
        coarse.tape().to_bytes(),
        "Recent(tolerance=1e-4) and Recent(tolerance=1e-2) must differ"
    );

    let fine_explicit = prepro::recent(
        lin.tape(),
        &prepro::RecentOpts { tolerance: 1e-4, ranges: vec![(1, 9999)], ..Default::default() },
    )
    .expect("recent explicit 1e-4");
    assert_eq!(fine.tape().to_bytes(), fine_explicit.tape.to_bytes());

    let coarse_explicit = prepro::recent(
        lin.tape(),
        &prepro::RecentOpts { tolerance: 1e-2, ranges: vec![(1, 9999)], ..Default::default() },
    )
    .expect("recent explicit 1e-2");
    assert_eq!(coarse.tape().to_bytes(), coarse_explicit.tape.to_bytes());

    let table = vec![(0.0, 1e-2), (1e3, 1e-4)];
    let tabled = (pp::Recent { tolerance_table: table.clone(), ..Default::default() })
        .run(&lin)
        .expect("recent tolerance_table");
    let tabled_explicit = prepro::recent(
        lin.tape(),
        &prepro::RecentOpts { tolerance_table: table, ranges: vec![(1, 9999)], ..Default::default() },
    )
    .expect("recent explicit tolerance_table");
    assert_eq!(tabled.tape().to_bytes(), tabled_explicit.tape.to_bytes());
    assert_ne!(tabled.tape().to_bytes(), coarse.tape().to_bytes());
}

#[test]
fn select_operation_and_pointwise_merge() {
    let h2 = example_eval("h2-reconr");
    let b10 = example_eval("b10-gaspr");
    let pendf = (Reconstruct::default() | Broaden::new([296.0])).run(&h2).expect("NJOY pendf");

    let reqs = vec![(1, 1, 1, 9999, 1, 999), (1, 3, 1, 9999, 3, 2)];
    let reqs2 = vec![(1, 1, 451, 9999, 1, 451), (1, 3, 1, 9999, 3, 1)];
    let filtered = (pp::Select::new(reqs.clone()) | pp::Select::new(reqs2))
        .run(&pendf)
        .expect("chained Select");
    assert_eq!(filtered.name(), "H2");
    assert!(filtered.evaluation().is_some());

    // Empty requests fails validation
    let err = pp::Select::default().run(&pendf).unwrap_err();
    assert!(matches!(err, FlowError::Setting { .. }), "unexpected: {:?}", err);

    // Select::check_state catches stripping MF=3 before Sigma1 and empty selections
    let no_mf3 = pp::Select::new(vec![(1, 1, 1, 9999, 1, 999)]) | pp::Sigma1::new(296.0);
    let err = no_mf3.run(&pendf).unwrap_err();
    assert!(matches!(err, FlowError::Pipeline { .. }), "expected PipelineError, got {:?}", err);

    let empty_sel = pp::Select::new(vec![(9999, 3, 1, 9999, 3, 1)]);
    let err = empty_sel.run(&pendf).unwrap_err();
    assert!(matches!(err, FlowError::Pipeline { .. }), "expected PipelineError, got {:?}", err);

    // Library::to_pointwise works on 1 material and errors on >1 material
    let lib_single = pp::prepro_merge_with(&[&h2], "", &reqs).expect("single-eval merge");
    let pw_from_lib = lib_single.to_pointwise().expect("to_pointwise");
    assert_eq!(pw_from_lib.name(), "H2");

    let lib_multi = pp::prepro_merge(&[&h2, &b10], "H2 + B10").expect("multi-eval merge");
    let err = lib_multi.to_pointwise().unwrap_err();
    assert!(matches!(err, FlowError::Data(_)), "expected DataError, got {:?}", err);

    // prepro_merge_pointwise preserves combined history, plots, and matching evaluation
    let opts = prepro::MergerOpts { label: String::new(), tape_number: 0, by_za: false, requests: Vec::new() };
    let sigma1 = (pp::Linear::default() | pp::Recent::default() | pp::Sigma1::new(296.0))
        .run(&h2)
        .expect("sigma1");
    let merged = pp::prepro_merge_pointwise(
        &[pp::MergeInput::Pointwise(&sigma1), pp::MergeInput::Pointwise(&filtered)],
        &opts,
    )
    .expect("prepro_merge_pointwise single material");
    assert_eq!(merged.name(), "H2");
    assert!(merged.evaluation().is_some());
    let operations: Vec<&str> = merged.history().iter().map(|r| r.operation.as_str()).collect();
    assert!(operations.iter().any(|s| s.starts_with("Linear")), "missing Linear in {:?}", operations);
    assert!(operations.iter().any(|s| s.starts_with("Sigma1")), "missing Sigma1 in {:?}", operations);
    assert!(operations.iter().any(|s| s.starts_with("Select")), "missing Select in {:?}", operations);
    assert_eq!(operations.last().copied(), Some("Merger"));

    // prepro_merge_pointwise errors on multi-material output
    let err = pp::prepro_merge_pointwise(
        &[pp::MergeInput::Evaluation(&h2), pp::MergeInput::Evaluation(&b10)],
        &opts,
    )
    .unwrap_err();
    assert!(matches!(err, FlowError::Data(_)), "expected DataError, got {:?}", err);
}

#[test]
fn describe_shows_the_tolerance_table() {
    let table = vec![(0.0, 1e-2), (1e3, 1e-4)];
    let r = pp::Recent { tolerance_table: table.clone(), ..Default::default() };
    assert_eq!(r.describe(), "Recent(tolerance table: 0.0001 to 0.01, 2 points)");
    let s = pp::Spectra { tolerance_table: table[..1].to_vec(), ..Default::default() };
    assert_eq!(s.describe(), "Spectra(tolerance table: 0.01, 1 point)");
    assert_eq!(pp::Linear::default().describe(), "Linear(tolerance 0.001)");
}

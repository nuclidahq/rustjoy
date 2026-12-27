//! `rustjoy --version` names rustjoy and the NJOY2016 that it ports.

#[test]
fn version_names_rustjoy_and_njoy2016() {
    let expected =
        format!("rustjoy {} (NJOY2016 {}, {})\n", rustjoy::VERSION, rustjoy::NJOY_VERSION, rustjoy::NJOY_COMMIT);
    for flag in ["--version", "-V"] {
        let out = std::process::Command::new(env!("CARGO_BIN_EXE_rustjoy")).arg(flag).output().unwrap();
        assert!(out.status.success());
        assert_eq!(String::from_utf8(out.stdout).unwrap(), expected);
    }
}

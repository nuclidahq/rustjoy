//! `rustjoy --version` names rustjoy and the NJOY2016 that it ports.

#[test]
fn version_names_rustjoy_and_njoy2016() {
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_rustjoy")).arg("--version").output().unwrap();
    assert!(out.status.success());
    let expected = format!("rustjoy {} (NJOY2016 2016.80, ab27c64)\n", env!("CARGO_PKG_VERSION"));
    assert_eq!(String::from_utf8(out.stdout).unwrap(), expected);
}

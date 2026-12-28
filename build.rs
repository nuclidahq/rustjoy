//! Linux programs (`rustjoy`, `prustpro`): link them at a fixed address, with
//! the C library in them if this computer has it as an archive.
//!
//! The programs hold about 14,000 addresses (each array check has the address
//! of its place in the source). In a position-independent program, the loader
//! must correct all of them at each start. That took 0.15 ms, which is 10% of
//! the shortest runs. The load of the C library takes 0.3 ms more, and 1 MB:
//! without it, the shortest runs are faster than those of NJOY2016.
//!
//! A package cannot ask Cargo for `-C target-feature=+crt-static`, so this
//! gives the archives to the linker under the names that the standard library
//! asks for. It first links a small program in the same way; if that does not
//! work, the programs use the shared C library as usual. (Set
//! `RUSTJOY_SHARED_LIBC=1` to have that.) The library and the Python package
//! are not changed.

use std::path::{Path, PathBuf};
use std::process::Command;

fn main() {
    println!("cargo:rerun-if-changed=build.rs");
    println!("cargo:rerun-if-env-changed=RUSTJOY_SHARED_LIBC");
    let var = |name: &str| std::env::var(name).unwrap_or_default();
    if var("CARGO_CFG_TARGET_OS") != "linux" || var("CARGO_CFG_TARGET_ENV") != "gnu" {
        return;
    }
    println!("cargo:rustc-link-arg-bins=-no-pie");
    let is_static = var("CARGO_CFG_TARGET_FEATURE").split(',').any(|x| x == "crt-static");
    // (a program for another computer cannot be tried here)
    if is_static || var("HOST") != var("TARGET") || !var("RUSTJOY_SHARED_LIBC").is_empty() {
        return;
    }
    for arg in static_libc(&PathBuf::from(var("OUT_DIR"))).unwrap_or_default() {
        println!("cargo:rustc-link-arg-bins={arg}");
    }
}

/// The arguments of the linker for a program with the C library in it, or
/// `None` if that does not work here.
fn static_libc(out: &Path) -> Option<Vec<String>> {
    let linker = std::env::var("RUSTC_LINKER").unwrap_or_else(|_| "cc".into());
    let archive = |name: &str| -> Option<String> {
        let found = Command::new(&linker).arg(format!("-print-file-name=lib{name}.a")).output().ok()?;
        let path = String::from_utf8(found.stdout).ok()?.trim().to_string();
        // (only the name, if there is no such file)
        Path::new(&path).is_absolute().then_some(path)
    };
    let dir = out.join("static");
    std::fs::create_dir_all(&dir).ok()?;
    // a text file with the name of an archive is a script for the linker
    for (name, from) in
        [("c", "c"), ("m", "m"), ("gcc_s", "gcc_eh"), ("util", "util"), ("rt", "rt"), ("pthread", "pthread"), ("dl", "dl")]
    {
        std::fs::write(dir.join(format!("lib{name}.a")), format!("INPUT({})\n", archive(from)?)).ok()?;
    }
    // The option goes to the linker and not to the compiler driver: that one
    // would also add start code which registers the tables for the way back
    // from a panic, and then the first one (each deck that stops with an error)
    // takes 0.5 ms to sort them.
    let args: Vec<String> = ["-Wl,-Bstatic,--no-dynamic-linker", &format!("-L{}", dir.to_str()?)]
        .into_iter()
        .chain(["-Wl,--start-group", "-lgcc_s", "-lgcc", "-lc", "-Wl,--end-group"])
        .map(String::from)
        .collect();
    // a program that uses the C library, a thread, the math functions and the
    // way back from a panic
    let (source, program) = (out.join("try.rs"), out.join("try"));
    std::fs::write(
        &source,
        "fn main() {\n\
         std::panic::set_hook(Box::new(|_| ()));\n\
         let x = std::env::args().count() as f64;\n\
         let t = std::thread::spawn(move || if x.exp() > 1.0 { panic!() }).join();\n\
         std::process::exit(if t.is_err() { 42 } else { 1 });\n}\n",
    )
    .ok()?;
    let mut rustc = Command::new(std::env::var("RUSTC").ok()?);
    rustc.arg("--edition=2021").arg("-o").arg(&program).arg(&source);
    rustc.args(["-C", &format!("linker={linker}"), "-C", "link-arg=-no-pie"]);
    for arg in &args {
        rustc.args(["-C", &format!("link-arg={arg}")]);
    }
    rustc.args(std::env::var("CARGO_ENCODED_RUSTFLAGS").unwrap_or_default().split('\x1f').filter(|x| !x.is_empty()));
    let linked = rustc.output().ok()?.status.success();
    (linked && Command::new(&program).status().ok()?.code() == Some(42)).then_some(args)
}

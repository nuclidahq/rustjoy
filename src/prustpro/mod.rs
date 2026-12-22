//! prustpro: Rust port of the PREPRO 2026-1 ENDF/B pre-processing codes
//! (IAEA Nuclear Data Section, D.E. Cullen).
//!
//! This module provides both:
//! * [`run_program`]: in-memory, thread-safe execution of any PREPRO program
//!   with virtual files (no disk I/O, returns `Result<PreproOutput, PreproError>`).
//! * [`cli_main`]: the `prustpro` command-line executable.

mod activate;
mod convert;
mod dictin;
mod endf2c;
mod endfio;
// SIGMA1 and RECENT were a library module before: some of its parts are
// not used now
#[allow(dead_code)]
mod endfio_sr;
pub(crate) mod fio;
mod fixup;
mod groupie;
mod legend;
mod linear;
mod merger;
mod mixer;
mod numcheck;
#[allow(dead_code)]
mod recent;
mod relabel;
mod sigma1;
mod sixpak;
mod spectra;
mod virgin;

use std::collections::{BTreeMap, HashMap, HashSet};
use std::fmt;

/// The programs, in the order of the PREPRO verification run.
const PROGRAMS: &[(&str, fn() -> !)] = &[
    ("endf2c", endf2c::run),
    ("linear", linear::run),
    ("recent", recent::main),
    ("sigma1", sigma1::main),
    ("merger", merger::run),
    ("relabel", relabel::run),
    ("convert", convert::run),
    ("dictin", dictin::run),
    ("mixer", mixer::run),
    ("activate", activate::run),
    ("legend", legend::run),
    ("fixup", fixup::run),
    ("groupie", groupie::run),
    ("sixpak", sixpak::run),
    ("spectra", spectra::run),
    ("virgin", virgin::run),
];

/// Names of all supported PREPRO programs, in verification-run order.
pub const PROGRAM_NAMES: &[&str] = &[
    "endf2c",
    "linear",
    "recent",
    "sigma1",
    "merger",
    "relabel",
    "convert",
    "dictin",
    "mixer",
    "activate",
    "legend",
    "fixup",
    "groupie",
    "sixpak",
    "spectra",
    "virgin",
];

fn find(name: &str) -> Option<(&'static str, fn() -> !)> {
    let n = name.to_ascii_lowercase();
    let n = n.strip_suffix(".exe").unwrap_or(&n);
    PROGRAMS.iter().find(|(p, _)| *p == n).copied()
}

/// Output of one in-memory PREPRO program run.
#[derive(Clone, Debug)]
pub struct PreproOutput {
    /// Files written by the program, keyed by filename (e.g. `"ENDFB.OUT"`, `"LINEAR.LST"`).
    pub files: BTreeMap<String, Vec<u8>>,
    /// The listing file (`<PROGRAM>.LST`), if produced.
    pub listing: Vec<u8>,
    /// The terminal (stdout) output of the program.
    pub terminal: Vec<u8>,
}

/// Error returned when a PREPRO program fails.
#[derive(Clone, Debug)]
pub struct PreproError {
    /// Program name (e.g. `"linear"`, `"recent"`, `"sigma1"`).
    pub program: String,
    /// Human-readable one-line summary of the error.
    pub message: String,
    /// Exit code (1 for PREPRO `ENDERROR`, 2 for Fortran run-time error).
    pub exit_code: i32,
    /// The listing file (`<PROGRAM>.LST`), if produced before stopping.
    pub listing: Vec<u8>,
    /// The terminal output produced before stopping.
    pub terminal: Vec<u8>,
    /// Files written before stopping.
    pub files: BTreeMap<String, Vec<u8>>,
}

impl PreproError {
    /// Construct a validation or pre-flight error with no listing/terminal output.
    pub(crate) fn invalid_input(program: &str, message: impl Into<String>) -> Self {
        PreproError {
            program: program.to_string(),
            message: message.into(),
            exit_code: 1,
            listing: Vec::new(),
            terminal: Vec::new(),
            files: BTreeMap::new(),
        }
    }
}

impl fmt::Display for PreproError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "prepro {} failed: {}", self.program, self.message)
    }
}

impl std::error::Error for PreproError {}

/// Extract the most informative error line from a PREPRO listing or terminal output.
fn extract_error_message(listing: &[u8], terminal: &[u8], program: &str) -> String {
    for src in [terminal, listing] {
        let text = String::from_utf8_lossy(src);
        for line in text.lines() {
            let trimmed = line.trim();
            if trimmed.contains("ERROR") || trimmed.contains("CANNOT ") || trimmed.contains("TERMINATED") {
                return trimmed.to_string();
            }
        }
    }
    format!("{} stopped with an error", program)
}

/// Format a floating-point value into PREPRO's 11-column ENDF representation (`OUT9`).
pub(crate) fn format_en11(x: f64) -> String {
    let mut buf = [b' '; 11];
    endfio::out9(x, &mut buf);
    String::from_utf8_lossy(&buf).into_owned()
}

/// Run a PREPRO program completely in memory with the given virtual input files.
///
/// `name` is the program name (case-insensitive, e.g. `"linear"`, `"recent"`, `"sigma1"`).
/// `files` supplies virtual files in the working directory (e.g. `"LINEAR.INP"`, `"ENDFB.IN"`).
/// Input files are never modified; only files written by the program are returned in
/// [`PreproOutput::files`].
///
/// Safe to call concurrently from multiple threads.
pub fn run_program(name: &str, files: &[(String, Vec<u8>)]) -> Result<PreproOutput, PreproError> {
    run_program_owned(name, files.to_vec())
}

/// Same as [`run_program`], taking ownership of the input buffers to avoid cloning them.
pub(crate) fn run_program_owned(name: &str, files: Vec<(String, Vec<u8>)>) -> Result<PreproOutput, PreproError> {
    let Some((canonical, prog)) = find(name) else {
        return Err(PreproError::invalid_input(
            name,
            format!("unknown PREPRO program {:?}", name),
        ));
    };

    let mut map = HashMap::with_capacity(files.len() + 4);
    for (k, v) in files {
        map.insert(k, std::sync::Arc::new(v));
    }
    let ctx = fio::MemContext {
        program: format!("{}.f", canonical),
        files: map,
        written: HashSet::new(),
        terminal: Vec::with_capacity(4096),
        worker_fpe: 0,
    };

    let (outcome, mut ctx) = fio::run_with_mem_context(ctx, prog);

    let mut out_files = BTreeMap::new();
    for k in ctx.written {
        if let Some(v) = ctx.files.remove(&k) {
            let bytes = std::sync::Arc::try_unwrap(v).unwrap_or_else(|arc| (*arc).clone());
            out_files.insert(k, bytes);
        }
    }
    let lst_name = format!("{}.LST", canonical.to_ascii_uppercase());
    let listing = out_files.get(&lst_name).cloned().unwrap_or_default();
    let terminal = ctx.terminal;

    match outcome {
        Ok(()) => Ok(PreproOutput { files: out_files, listing, terminal }),
        Err(fio::PreproExit::Ok) => Ok(PreproOutput { files: out_files, listing, terminal }),
        Err(fio::PreproExit::Error) => {
            let message = extract_error_message(&listing, &terminal, canonical);
            Err(PreproError {
                program: canonical.to_string(),
                message,
                exit_code: 1,
                listing,
                terminal,
                files: out_files,
            })
        }
        Err(e @ (fio::PreproExit::RuntimeError(_) | fio::PreproExit::Stopped)) => Err(PreproError {
            program: canonical.to_string(),
            exit_code: if matches!(e, fio::PreproExit::Stopped) { crate::cancel::STOPPED } else { 2 },
            message: match e {
                fio::PreproExit::RuntimeError(msg) => msg,
                _ => crate::cancel::MESSAGE.to_string(),
            },
            listing,
            terminal,
            files: out_files,
        }),
    }
}

fn usage() -> ! {
    eprintln!(
        "prustpro {} - Rust port of PREPRO 2026-1",
        env!("CARGO_PKG_VERSION")
    );
    eprintln!();
    eprintln!("usage: prustpro PROGRAM");
    eprintln!("   or: call the executable by a program name (a link named PROGRAM)");
    eprintln!();
    eprintln!("Each program reads and writes the same files in the current");
    eprintln!("directory as the PREPRO program of the same name.");
    eprintln!();
    eprintln!("programs:");
    for (n, _) in PROGRAMS {
        eprintln!("  {}", n);
    }
    std::process::exit(1);
}

/// Entry point of the `prustpro` CLI binary.
pub fn cli_main() -> ! {
    let args: Vec<String> = std::env::args().collect();
    let exe = args
        .first()
        .map(|a| {
            std::path::Path::new(a)
                .file_name()
                .map(|f| f.to_string_lossy().into_owned())
                .unwrap_or_default()
        })
        .unwrap_or_default();
    let (name, prog) = if let Some((_, f)) = find(&exe) {
        (exe.clone(), f)
    } else {
        match args.get(1) {
            Some(a) if a == "-h" || a == "--help" => usage(),
            Some(a) if a == "_numcheck" => numcheck::run(),
            Some(a) => match find(a) {
                Some((_, f)) => (a.clone(), f),
                None => {
                    eprintln!("prustpro: unknown program '{}'", a);
                    usage()
                }
            },
            None => usage(),
        }
    };
    *fio::PROGRAM.lock().unwrap() = format!("{}.f", name.to_ascii_lowercase());
    std::panic::set_hook(Box::new(|info| {
        if info.payload().downcast_ref::<fio::RuntimeError>().is_none() {
            eprintln!("prustpro: internal error: {}", info);
        }
    }));
    match std::panic::catch_unwind(prog) {
        Ok(never) => never,
        Err(e) => {
            fio::flush_stdout();
            if let Some(fio::RuntimeError(m)) = e.downcast_ref::<fio::RuntimeError>() {
                eprintln!("{}\n\nError termination.", m);
                std::process::exit(2);
            }
            std::process::exit(101);
        }
    }
}

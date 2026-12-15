//! prustpro: a Rust port of the PREPRO 2026-1 ENDF/B pre-processing codes
//! (IAEA Nuclear Data Section, D.E. Cullen).
//!
//! Each PREPRO program is a subcommand: `prustpro linear` does what the
//! Fortran program `linear` does, with the same input files, output files,
//! screen output and exit status. If the executable itself is called by a
//! program name (for example through a link named `linear`), it runs that
//! program, so the links can replace the Fortran executables.

fn main() {
    rustjoy::prustpro::cli_main();
}

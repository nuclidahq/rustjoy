//! Typed Rust API for the PREPRO 2026-1 codes (`prustpro`), matching
//! [`crate::api`] (tapes in, module, tapes out — all in memory, thread-safe).
//!
//! Each function takes `&Tape` (text or binary; binary tapes are converted to
//! ENDF text automatically via MODER) and an options struct with PREPRO's
//! standard defaults, and returns a new `Tape` (or program-specific output)
//! along with the listing and terminal output.

use crate::api;
use crate::deck::Options;
use crate::prustpro::{run_program_owned, PreproError, PreproOutput};
use crate::tape::{Mode, Tape};

pub use crate::prustpro::{run_program, PROGRAM_NAMES};

/// The output of a single-tape PREPRO module.
#[derive(Clone, Debug)]
pub struct PreproTapeOutput {
    /// The output ENDF tape (always text mode).
    pub tape: Tape,
    /// The PREPRO listing (`<PROGRAM>.LST`).
    pub listing: Vec<u8>,
    /// The terminal output of the program.
    pub terminal: Vec<u8>,
}

/// The output of `sixpak` (MF=6 translated into MF=3, 4, 5, 9, 12, 14, 15).
#[derive(Clone, Debug)]
pub struct SixpakOutput {
    pub mf3: Option<Tape>,
    pub mf4: Option<Tape>,
    pub mf5: Option<Tape>,
    pub mf9: Option<Tape>,
    pub mf12: Option<Tape>,
    pub mf14: Option<Tape>,
    pub mf15: Option<Tape>,
    pub listing: Vec<u8>,
    pub terminal: Vec<u8>,
}

/// The output of `groupie`.
#[derive(Clone, Debug)]
pub struct GroupieOutput {
    /// The output ENDF/grouped tape (`ENDFB.OUT`), if non-empty.
    pub tape: Tape,
    /// The `PLOTTAB.CUR` output, if produced and non-empty.
    pub plottab: Option<Vec<u8>>,
    /// The `GROUPIE.LST` listing.
    pub listing: Vec<u8>,
    /// The terminal output.
    pub terminal: Vec<u8>,
}

/// The output of `virgin`.
#[derive(Clone, Debug)]
pub struct VirginOutput {
    /// The `PLOTTAB.CUR` output, if produced and non-empty.
    pub plottab: Option<Vec<u8>>,
    /// The `VIRGIN.LST` listing.
    pub listing: Vec<u8>,
    /// The terminal output.
    pub terminal: Vec<u8>,
}

// ---------------------------------------------------------------------------
// Formatting helpers

/// Convert a `Tape` to ENDF text bytes (converting binary tapes via MODER).
fn tape_text_bytes(tape: &Tape, program: &str) -> Result<Vec<u8>, PreproError> {
    match tape.mode {
        Mode::Text => Ok(tape.to_bytes()),
        Mode::Binary => {
            let txt = api::to_text(tape, &Options { threads: 1 }).map_err(|e| {
                PreproError::invalid_input(program, format!("failed to convert binary tape to text ENDF: {}", e))
            })?;
            Ok(txt.tape.to_bytes())
        }
    }
}

/// Sanitize a single-line fixed-width PREPRO input card field: replace control
/// line breaks (`\r`, `\n`) with spaces and truncate safely on UTF-8 character
/// boundaries to at most `max_chars` characters.
fn sanitize_card_line(s: &str, max_chars: usize) -> String {
    s.chars()
        .map(|c| if c == '\n' || c == '\r' { ' ' } else { c })
        .take(max_chars)
        .collect()
}

/// Format an integer into an 11-column right-aligned field (`I11`).
fn i11(n: i32) -> String {
    format!("{:>11}", n)
}

/// Format a floating-point number into an 11-column ENDF/PREPRO field (`11A1`)
/// using PREPRO's own `OUT9` representation, readable by `IN9`.
fn f11(x: f64) -> String {
    crate::prustpro::format_en11(x)
}

/// Format a 6-field MAT/MF/MT range line `(I6,I2,I3,I6,I2,I3)`.
fn range6(r: (i32, i32, i32, i32, i32, i32)) -> String {
    format!("{:>6}{:>2}{:>3}{:>6}{:>2}{:>3}", r.0, r.1, r.2, r.3, r.4, r.5)
}

/// Format a tolerance table (or single scalar tolerance) for LINEAR/RECENT/SIGMA1/SPECTRA.
fn push_tolerance_table(inp: &mut String, tolerance: f64, table: &[(f64, f64)]) {
    if table.is_empty() {
        inp.push_str(&format!("{}{}\n", f11(0.0), f11(tolerance)));
    } else {
        for &(e, tol) in table {
            inp.push_str(&format!("{}{}\n", f11(e), f11(tol)));
        }
    }
    inp.push('\n');
}

fn take_tape_out(mut out: PreproOutput, program: &str, filename: &str) -> Result<PreproTapeOutput, PreproError> {
    let bytes = out.files.remove(filename).unwrap_or_default();
    if bytes.is_empty() {
        return Err(PreproError {
            program: program.to_string(),
            message: format!("{} produced an empty output file {}", program, filename),
            exit_code: 1,
            listing: out.listing,
            terminal: out.terminal,
            files: out.files,
        });
    }
    Ok(PreproTapeOutput {
        tape: Tape::from_bytes(Mode::Text, &bytes),
        listing: out.listing,
        terminal: out.terminal,
    })
}

fn opt_nonempty_tape(out: &PreproOutput, filename: &str) -> Option<Tape> {
    out.files
        .get(filename)
        .filter(|b| !b.is_empty())
        .map(|b| Tape::from_bytes(Mode::Text, b))
}

// ---------------------------------------------------------------------------
// endf2c, activate, dictin

/// Convert ENDF data to standard FORTRAN/C/C++ number format (`ENDF2C`).
pub fn endf2c(endf: &Tape) -> Result<PreproTapeOutput, PreproError> {
    let data = tape_text_bytes(endf, "endf2c")?;
    let out = run_program_owned("endf2c", vec![("ENDFB.IN".into(), data)])?;
    take_tape_out(out, "endf2c", "ENDFB.OUT")
}

/// Create MF=10 activation cross sections from MF=3 and MF=9 (`ACTIVATE`).
pub fn activate(endf: &Tape) -> Result<PreproTapeOutput, PreproError> {
    let data = tape_text_bytes(endf, "activate")?;
    let inp = b"ENDFB.IN\nENDFB.OUT\n".to_vec();
    let out = run_program_owned("activate", vec![("ACTIVATE.INP".into(), inp), ("ENDFB.IN".into(), data)])?;
    take_tape_out(out, "activate", "ENDFB.OUT")
}

/// Rebuild the MF=1/MT=451 section dictionary (`DICTIN`).
pub fn dictin(endf: &Tape) -> Result<PreproTapeOutput, PreproError> {
    let data = tape_text_bytes(endf, "dictin")?;
    let inp = b"ENDFB.IN\nENDFB.OUT\n".to_vec();
    let out = run_program_owned("dictin", vec![("DICTIN.INP".into(), inp), ("ENDFB.IN".into(), data)])?;
    take_tape_out(out, "dictin", "ENDFB.OUT")
}

// ---------------------------------------------------------------------------
// linear

/// Options for [`linear`] (`LINEAR`).
#[derive(Clone, Debug)]
pub struct LinearOpts {
    /// Fractional linearization tolerance (default `0.001`, i.e. 0.1%).
    pub tolerance: f64,
    /// Optional energy-dependent tolerance table `(energy_eV, tolerance)`.
    /// When non-empty, overrides `tolerance`.
    pub tolerance_table: Vec<(f64, f64)>,
    /// Minimum cross section written in card 1 (default `1.0e-30`).
    pub minimum_cross_section: f64,
    /// Keep original evaluated data points (PREPRO `nothin = 1`, default `true`).
    pub keep_evaluated: bool,
    /// Add LINEAR comment lines to MF=1/MT=451 (default `true`).
    pub add_comments: bool,
    /// Enable monitor mode output (default `false`).
    pub monitor: bool,
    /// Optional `(mat1, mf1, mt1, mat2, mf2, mt2)` selection ranges.
    pub ranges: Vec<(i32, i32, i32, i32, i32, i32)>,
    /// Select ranges by ZA instead of MAT (default `false`).
    pub by_za: bool,
}

impl Default for LinearOpts {
    fn default() -> Self {
        LinearOpts {
            tolerance: 0.001,
            tolerance_table: Vec::new(),
            minimum_cross_section: 1.0e-30,
            keep_evaluated: true,
            add_comments: true,
            monitor: false,
            ranges: Vec::new(),
            by_za: false,
        }
    }
}

/// Linearize ENDF/B cross sections (`LINEAR`).
pub fn linear(endf: &Tape, opts: &LinearOpts) -> Result<PreproTapeOutput, PreproError> {
    let data = tape_text_bytes(endf, "linear")?;
    let mut inp = String::new();
    inp.push_str(&format!(
        "{}{}{}{}{}\n",
        i11(i32::from(opts.by_za)),
        i11(i32::from(opts.monitor)),
        f11(opts.minimum_cross_section),
        i11(i32::from(opts.keep_evaluated)),
        i11(i32::from(!opts.add_comments)),
    ));
    inp.push_str("ENDFB.IN\nENDFB.OUT\n");
    if opts.ranges.is_empty() {
        inp.push('\n');
    } else {
        for &r in &opts.ranges {
            inp.push_str(&range6(r));
            inp.push('\n');
        }
        inp.push('\n');
    }
    push_tolerance_table(&mut inp, opts.tolerance, &opts.tolerance_table);

    let out = run_program_owned(
        "linear",
        vec![("LINEAR.INP".into(), inp.into_bytes()), ("ENDFB.IN".into(), data)],
    )?;
    take_tape_out(out, "linear", "ENDFB.OUT")
}

// ---------------------------------------------------------------------------
// recent

/// Options for [`recent`] (`RECENT`).
#[derive(Clone, Debug)]
pub struct RecentOpts {
    /// Fractional reconstruction tolerance (default `0.001`, i.e. 0.1%).
    pub tolerance: f64,
    /// Optional energy-dependent tolerance table `(energy_eV, tolerance)`.
    pub tolerance_table: Vec<(f64, f64)>,
    /// Minimum cross section written in card 1 (default `1.0e-30`).
    pub minimum_cross_section: f64,
    /// Output reactions that have no MF=3 background (default `true`).
    pub output_no_background: bool,
    /// Clamp negative cross sections to 0 (default `true`).
    pub make_non_negative: bool,
    /// Calculate/edit mode: `0` = calculate (minimum listing), `1` = calculate
    /// and list resonance parameters (default `0`).
    pub edit_mode: i32,
    /// Enable monitor mode output (default `false`).
    pub monitor: bool,
    /// Optional `(min, max)` MAT (or ZA) ranges.
    pub ranges: Vec<(i32, i32)>,
    /// Select ranges by ZA instead of MAT (default `false`).
    pub by_za: bool,
}

impl Default for RecentOpts {
    fn default() -> Self {
        RecentOpts {
            tolerance: 0.001,
            tolerance_table: Vec::new(),
            minimum_cross_section: 1.0e-30,
            output_no_background: true,
            make_non_negative: true,
            edit_mode: 0,
            monitor: false,
            ranges: Vec::new(),
            by_za: false,
        }
    }
}

/// Reconstruct resonance cross sections from MF=2 and add to MF=3 (`RECENT`).
pub fn recent(endf: &Tape, opts: &RecentOpts) -> Result<PreproTapeOutput, PreproError> {
    let data = tape_text_bytes(endf, "recent")?;
    let mut inp = String::new();
    inp.push_str(&format!(
        "{}{}{}{}{}{}\n",
        i11(i32::from(opts.by_za)),
        f11(opts.minimum_cross_section),
        i11(i32::from(opts.output_no_background)),
        i11(opts.edit_mode),
        i11(i32::from(opts.make_non_negative)),
        i11(i32::from(opts.monitor)),
    ));
    inp.push_str("ENDFB.IN\nENDFB.OUT\n");
    if opts.ranges.is_empty() {
        let hi = if opts.by_za { 999999 } else { 9999 };
        inp.push_str(&format!("{}{}\n\n", i11(1), i11(hi)));
    } else {
        for &(lo, hi) in &opts.ranges {
            inp.push_str(&format!("{}{}\n", i11(lo), i11(hi)));
        }
        inp.push('\n');
    }
    push_tolerance_table(&mut inp, opts.tolerance, &opts.tolerance_table);

    let out = run_program_owned(
        "recent",
        vec![("RECENT.INP".into(), inp.into_bytes()), ("ENDFB.IN".into(), data)],
    )?;
    take_tape_out(out, "recent", "ENDFB.OUT")
}

// ---------------------------------------------------------------------------
// sigma1

/// Options for [`sigma1`] (`SIGMA1`).
#[derive(Clone, Debug)]
pub struct Sigma1Opts {
    /// Target temperature in Kelvin (default `293.6`).
    pub temperature: f64,
    /// Fractional broadening/thinning tolerance (default `0.001`, i.e. 0.1%).
    pub tolerance: f64,
    /// Optional energy-dependent tolerance table `(energy_eV, tolerance)`.
    pub tolerance_table: Vec<(f64, f64)>,
    /// Minimum cross section written in card 1 (default `1.0e-30`).
    pub minimum_cross_section: f64,
    /// Clamp negative cross sections to 0 (default `true`).
    pub make_non_negative: bool,
    /// Broaden the unresolved resonance region instead of copying it (default `false`).
    pub broaden_unresolved: bool,
    /// Enable monitor mode output (default `false`).
    pub monitor: bool,
    /// Optional `(min, max)` MAT (or ZA) ranges.
    pub ranges: Vec<(i32, i32)>,
    /// Select ranges by ZA instead of MAT (default `false`).
    pub by_za: bool,
}

impl Default for Sigma1Opts {
    fn default() -> Self {
        Sigma1Opts {
            temperature: 293.6,
            tolerance: 0.001,
            tolerance_table: Vec::new(),
            minimum_cross_section: 1.0e-30,
            make_non_negative: true,
            broaden_unresolved: false,
            monitor: false,
            ranges: Vec::new(),
            by_za: false,
        }
    }
}

/// Doppler broaden tabulated MF=3 cross sections (`SIGMA1`).
pub fn sigma1(endf: &Tape, opts: &Sigma1Opts) -> Result<PreproTapeOutput, PreproError> {
    let data = tape_text_bytes(endf, "sigma1")?;
    let mut inp = String::new();
    inp.push_str(&format!(
        "{}{}{}{}{}{}\n",
        i11(i32::from(opts.by_za)),
        i11(i32::from(opts.monitor)),
        f11(opts.temperature),
        f11(opts.minimum_cross_section),
        i11(i32::from(opts.make_non_negative)),
        i11(i32::from(opts.broaden_unresolved)),
    ));
    inp.push_str("ENDFB.IN\nENDFB.OUT\n");
    if opts.ranges.is_empty() {
        inp.push('\n');
    } else {
        for &(lo, hi) in &opts.ranges {
            inp.push_str(&format!("{}{}\n", i11(lo), i11(hi)));
        }
        inp.push('\n');
    }
    push_tolerance_table(&mut inp, opts.tolerance, &opts.tolerance_table);

    let out = run_program_owned(
        "sigma1",
        vec![("SIGMA1.INP".into(), inp.into_bytes()), ("ENDFB.IN".into(), data)],
    )?;
    take_tape_out(out, "sigma1", "ENDFB.OUT")
}

// ---------------------------------------------------------------------------
// legend

/// Options for [`legend`] (`LEGEND`).
#[derive(Clone, Debug)]
pub struct LegendOpts {
    /// Fractional accuracy tolerance (default `0.001`).
    pub tolerance: f64,
    /// Maximum number of cosines per distribution (`0` = PREPRO default).
    pub max_cosines: i32,
    /// Tabulated data mode: `0` = copy, `1` = linearize, `2` = linearize & thin (default `1`).
    pub tabulated_mode: i32,
    /// Legendre data mode: `0` = copy, `1` = tabulate, `2` = tabulate & output coefficients (default `1`).
    pub legendre_mode: i32,
    /// Negative distribution fix: `0` = none, `1` = modify coefs up to 1%, `2` = force positive (default `0`).
    pub negative_fix: i32,
    /// Enable Legendre coefficient tests (default `false`).
    pub coef_tests: bool,
}

impl Default for LegendOpts {
    fn default() -> Self {
        LegendOpts {
            tolerance: 0.001,
            max_cosines: 0,
            tabulated_mode: 1,
            legendre_mode: 1,
            negative_fix: 0,
            coef_tests: false,
        }
    }
}

/// Linearize MF=4 angular distributions (`LEGEND`).
pub fn legend(endf: &Tape, opts: &LegendOpts) -> Result<PreproTapeOutput, PreproError> {
    let data = tape_text_bytes(endf, "legend")?;
    let mut inp = String::new();
    inp.push_str(&format!(
        "{}{}{}{}{}{}\n",
        f11(opts.tolerance),
        i11(opts.max_cosines),
        i11(opts.tabulated_mode),
        i11(opts.legendre_mode),
        i11(opts.negative_fix),
        i11(i32::from(opts.coef_tests)),
    ));
    inp.push_str("ENDFB.IN\nENDFB.OUT\n\n");

    let out = run_program_owned(
        "legend",
        vec![("LEGEND.INP".into(), inp.into_bytes()), ("ENDFB.IN".into(), data)],
    )?;
    take_tape_out(out, "legend", "ENDFB.OUT")
}

// ---------------------------------------------------------------------------
// fixup

/// Options for [`fixup`] (`FIXUP`).
///
/// FIXUP reads a 14-flag string `(14I1)` (`imops[1..=14]`):
/// - Flag 1 (`imops[1]`): Correct ZA/AWR in all sections — mandatory in PREPRO 2026-1 (always `1`).
/// - Flag 2 (`imops[2]`): Correct thresholds — disabled in PREPRO 2026-1 (always `0`).
/// - Flag 3 (`imops[3]`): Extend cross sections to 20 MeV — disabled in PREPRO 2026-1 (always `0`).
/// - Flags 4–14 (`imops[4..=14]`): mapped 1-to-1 to the fields below.
#[derive(Clone, Debug)]
pub struct FixupOpts {
    /// Flag 4: Allow cross-section deletion (`0` = no, `1` = custom `rules`, `2` = built-in table; default `0`).
    pub delete_mode: i32,
    /// Flag 5: Allow cross-section reconstruction (`1` = custom `rules` / none if empty, `2` = built-in table; default `2`).
    pub reconstruct_mode: i32,
    /// Flag 6: Make all cross sections non-negative (default `true`).
    pub make_non_negative: bool,
    /// Flag 7: Delete energies not in ascending order (default `true`).
    pub delete_out_of_order: bool,
    /// Flag 8: Delete duplicate energy points (default `true`).
    pub delete_duplicates: bool,
    /// Flag 9: Check for ascending MAT/MF/MT order (default `true`).
    pub check_order: bool,
    /// Flag 10: Check for legal MF/MT numbers (default `true`).
    pub check_legal_mf_mt: bool,
    /// Flag 11: Allow creation of missing summed sections (default `true`).
    pub create_missing: bool,
    /// Flag 12: Allow insertion of energy points (default `false`).
    pub insert_points: bool,
    /// Flag 13: Build a uniform energy grid for all MTs (default `false`).
    pub uniform_grid: bool,
    /// Flag 14: Delete sections whose cross section is identically 0 (default `true`).
    pub delete_zero_sections: bool,
    /// Custom summation/deletion rule lines read when `delete_mode == 1` or `reconstruct_mode == 1`.
    pub rules: Vec<String>,
    /// Optional raw `FIXUP.INP` text (overrides the structured options when set).
    pub raw_input: Option<String>,
}

impl Default for FixupOpts {
    fn default() -> Self {
        // Matches FIXUP's built-in defaults: imops = [1,0,0,0,2,1,1,1,1,1,1,0,0,1]
        FixupOpts {
            delete_mode: 0,
            reconstruct_mode: 2,
            make_non_negative: true,
            delete_out_of_order: true,
            delete_duplicates: true,
            check_order: true,
            check_legal_mf_mt: true,
            create_missing: true,
            insert_points: false,
            uniform_grid: false,
            delete_zero_sections: true,
            rules: Vec::new(),
            raw_input: None,
        }
    }
}

/// Test and correct ENDF/B data (`FIXUP`).
pub fn fixup(endf: &Tape, opts: &FixupOpts) -> Result<PreproTapeOutput, PreproError> {
    let inp = match &opts.raw_input {
        Some(raw) => raw.clone(),
        None => {
            if !(0..=2).contains(&opts.delete_mode) {
                return Err(PreproError::invalid_input(
                    "fixup",
                    format!("fixup delete_mode must be 0, 1, or 2, not {}", opts.delete_mode),
                ));
            }
            if !(1..=2).contains(&opts.reconstruct_mode) {
                return Err(PreproError::invalid_input(
                    "fixup",
                    format!("fixup reconstruct_mode must be 1 or 2, not {}", opts.reconstruct_mode),
                ));
            }
            let mut s = format!(
                "100{}{}{}{}{}{}{}{}{}{}{}\nENDFB.IN\nENDFB.OUT\n",
                opts.delete_mode,
                opts.reconstruct_mode,
                i32::from(opts.make_non_negative),
                i32::from(opts.delete_out_of_order),
                i32::from(opts.delete_duplicates),
                i32::from(opts.check_order),
                i32::from(opts.check_legal_mf_mt),
                i32::from(opts.create_missing),
                i32::from(opts.insert_points),
                i32::from(opts.uniform_grid),
                i32::from(opts.delete_zero_sections),
            );
            if opts.delete_mode == 1 || opts.reconstruct_mode == 1 {
                for r in &opts.rules {
                    s.push_str(&sanitize_card_line(r, 80));
                    s.push('\n');
                }
                s.push('\n');
            }
            s
        }
    };
    let data = tape_text_bytes(endf, "fixup")?;
    let out = run_program_owned(
        "fixup",
        vec![("FIXUP.INP".into(), inp.into_bytes()), ("ENDFB.IN".into(), data)],
    )?;
    take_tape_out(out, "fixup", "ENDFB.OUT")
}

// ---------------------------------------------------------------------------
// spectra

/// Options for [`spectra`] (`SPECTRA`).
#[derive(Clone, Debug)]
pub struct SpectraOpts {
    /// Fractional linearization tolerance (default `0.001`).
    pub tolerance: f64,
    /// Optional energy-dependent tolerance table `(energy_eV, tolerance)`.
    pub tolerance_table: Vec<(f64, f64)>,
    /// Minimum spectrum value (`0.0` = PREPRO default `1e-20`).
    pub min_spectrum: f64,
    /// Keep evaluated data points (default `true`).
    pub keep_evaluated: bool,
    /// Enable monitor mode output (default `false`).
    pub monitor: bool,
    /// Optional `(mat1, mf1, mt1, mat2, mf2, mt2)` selection ranges.
    pub ranges: Vec<(i32, i32, i32, i32, i32, i32)>,
    /// Select ranges by ZA instead of MAT (default `false`).
    pub by_za: bool,
}

impl Default for SpectraOpts {
    fn default() -> Self {
        SpectraOpts {
            tolerance: 0.001,
            tolerance_table: Vec::new(),
            min_spectrum: 0.0,
            keep_evaluated: true,
            monitor: false,
            ranges: Vec::new(),
            by_za: false,
        }
    }
}

/// Linearize MF=5 and MF=15 energy spectra to tabulated LF=1 (`SPECTRA`).
pub fn spectra(endf: &Tape, opts: &SpectraOpts) -> Result<PreproTapeOutput, PreproError> {
    let data = tape_text_bytes(endf, "spectra")?;
    let mut inp = String::new();
    inp.push_str(&format!(
        "{}{}{}{}\n",
        i11(i32::from(opts.by_za)),
        i11(i32::from(opts.monitor)),
        f11(opts.min_spectrum),
        i11(i32::from(opts.keep_evaluated)),
    ));
    inp.push_str("ENDFB.IN\nENDFB.OUT\n");
    if opts.ranges.is_empty() {
        inp.push('\n');
    } else {
        for &r in &opts.ranges {
            inp.push_str(&range6(r));
            inp.push('\n');
        }
        inp.push('\n');
    }
    push_tolerance_table(&mut inp, opts.tolerance, &opts.tolerance_table);

    let out = run_program_owned(
        "spectra",
        vec![("SPECTRA.INP".into(), inp.into_bytes()), ("ENDFB.IN".into(), data)],
    )?;
    take_tape_out(out, "spectra", "ENDFB.OUT")
}

// ---------------------------------------------------------------------------
// sixpak

/// Options for [`sixpak`] (`SIXPAK`).
#[derive(Clone, Debug, Default)]
pub struct SixpakOpts {
    /// Optional `(mat_min, mt_min, mat_max, mt_max)` selection ranges.
    pub ranges: Vec<(i32, i32, i32, i32)>,
}

/// Translate MF=6 double-differential data into MF=3, 4, 5, 9, 12, 14, 15 (`SIXPAK`).
pub fn sixpak(endf: &Tape, opts: &SixpakOpts) -> Result<SixpakOutput, PreproError> {
    let data = tape_text_bytes(endf, "sixpak")?;
    let mut inp = String::from("ENDFB.IN\n");
    for &(mat1, mt1, mat2, mt2) in &opts.ranges {
        inp.push_str(&format!("{:>6}  {:>3}{:>6}  {:>3}\n", mat1, mt1, mat2, mt2));
    }
    inp.push('\n');

    let out = run_program_owned(
        "sixpak",
        vec![("SIXPAK.INP".into(), inp.into_bytes()), ("ENDFB.IN".into(), data)],
    )?;
    Ok(SixpakOutput {
        mf3: opt_nonempty_tape(&out, "ENDFB.MF3"),
        mf4: opt_nonempty_tape(&out, "ENDFB.MF4"),
        mf5: opt_nonempty_tape(&out, "ENDFB.MF5"),
        mf9: opt_nonempty_tape(&out, "ENDFB.MF9"),
        mf12: opt_nonempty_tape(&out, "ENDFB.M12"),
        mf14: opt_nonempty_tape(&out, "ENDFB.M14"),
        mf15: opt_nonempty_tape(&out, "ENDFB.M15"),
        listing: out.listing,
        terminal: out.terminal,
    })
}

// ---------------------------------------------------------------------------
// groupie

/// Options for [`groupie`] (`GROUPIE`).
#[derive(Clone, Debug)]
pub struct GroupieOpts {
    /// Group structure selector: negative selects a PREPRO built-in group
    /// structure (default `-11`: ABBN 28-group; `-1`: TART 175-group;
    /// `-7`: WIMS 69-group; `-19`: UKAEA 1102-group; etc.). Ignored when
    /// `group_bounds` is non-empty.
    pub group_structure: i32,
    /// Optional custom group energy boundaries in eV (strictly increasing,
    /// length `N + 1` for `N` groups). When non-empty, writes `N` as the group
    /// count on card 1 and appends the bounds in PREPRO 6-per-line `OUT9` format.
    pub group_bounds: Vec<f64>,
    /// Multi-band method: `0` = none (unshielded/self-shielded only), `1` = conserve 1/Total^2,
    /// `2` = conserve 1/[Total+<Total>] (default `2`).
    pub band_method: i32,
    /// Weighting spectrum: `-2` = Maxwellian-1/E-Fission-Constant, `-1` = 1/E,
    /// `0` = flat (default `0`).
    pub weight_spectrum: i32,
    /// Allowable uncertainty (default `0.001`).
    pub tolerance: f64,
    /// Sigma-0 option: `0` = multiples of unshielded total, `1` = fixed barns (default `0`).
    pub sigma0_option: i32,
    /// High-energy extension flag on card 1 (`myxtend`, default `false`).
    pub extend_low: bool,
    /// Select ranges by ZA instead of MAT (default `false`).
    pub by_za: bool,
    /// Output option flags on card 4 (`ops[1..=5]`: self-shielded listing,
    /// multi-band listing, multi-band library, unshielded ENDF/B output law,
    /// unshielded listing; default `[1, 1, 1, 1, 1]`).
    pub output_options: [i32; 5],
    /// Maxwellian temperature in eV for `weight_spectrum == -2` (`0.0` -> 0.0253 eV).
    pub maxwellian_temp: f64,
    /// Optional 72-character library ID line (card 5).
    pub library_id: String,
    /// Optional `(mat1, mf1, mt1, mat2, mf2, mt2)` selection ranges.
    pub ranges: Vec<(i32, i32, i32, i32, i32, i32)>,
    /// Optional raw `GROUPIE.INP` text (overrides structured fields when set).
    pub raw_input: Option<String>,
}

impl Default for GroupieOpts {
    fn default() -> Self {
        GroupieOpts {
            group_structure: -11,
            group_bounds: Vec::new(),
            band_method: 2,
            weight_spectrum: 0,
            tolerance: 0.001,
            sigma0_option: 0,
            extend_low: false,
            by_za: false,
            output_options: [1, 1, 1, 1, 1],
            maxwellian_temp: 0.0,
            library_id: String::new(),
            ranges: Vec::new(),
            raw_input: None,
        }
    }
}

/// Compute multi-group averages, self-shielded cross sections and multi-band
/// parameters (`GROUPIE`).
pub fn groupie(endf: &Tape, opts: &GroupieOpts) -> Result<GroupieOutput, PreproError> {
    let inp = match &opts.raw_input {
        Some(raw) => raw.clone(),
        None => {
            if !opts.group_bounds.is_empty() {
                if opts.group_bounds.len() < 2 {
                    return Err(PreproError::invalid_input(
                        "groupie",
                        "groupie group_bounds requires at least 2 energy boundaries",
                    ));
                }
                if opts.group_bounds.len() - 1 > 20_000 {
                    return Err(PreproError::invalid_input(
                        "groupie",
                        format!("groupie supports at most 20000 groups, got {}", opts.group_bounds.len() - 1),
                    ));
                }
                if opts
                    .group_bounds
                    .windows(2)
                    .any(|w| !(w[0].is_finite() && w[1].is_finite() && w[0] < w[1]))
                {
                    return Err(PreproError::invalid_input(
                        "groupie",
                        "groupie group_bounds must be finite and strictly increasing",
                    ));
                }
            }
            let mgroup = if opts.group_bounds.is_empty() {
                opts.group_structure
            } else {
                (opts.group_bounds.len() - 1) as i32
            };
            let mut s = format!(
                "{}{}{}{}{}{}{:>4}\nENDFB.IN\nENDFB.OUT\n",
                i11(i32::from(opts.by_za)),
                i11(mgroup),
                i11(opts.band_method),
                i11(opts.weight_spectrum),
                f11(opts.tolerance),
                i11(opts.sigma0_option),
                i32::from(opts.extend_low),
            );
            let need_extra = !opts.group_bounds.is_empty()
                || opts.output_options != [1, 1, 1, 1, 1]
                || opts.maxwellian_temp != 0.0
                || !opts.library_id.is_empty()
                || !opts.ranges.is_empty();
            if need_extra {
                s.push_str(&format!(
                    "{}{}{}{}{}{}\n",
                    i11(opts.output_options[0]),
                    i11(opts.output_options[1]),
                    i11(opts.output_options[2]),
                    i11(opts.output_options[3]),
                    i11(opts.output_options[4]),
                    f11(opts.maxwellian_temp),
                ));
                s.push_str(&sanitize_card_line(&opts.library_id, 72));
                s.push('\n');
                if opts.ranges.is_empty() {
                    s.push('\n');
                } else {
                    for &r in &opts.ranges {
                        s.push_str(&range6(r));
                        s.push('\n');
                    }
                    s.push('\n');
                }
                for chunk in opts.group_bounds.chunks(6) {
                    for &e in chunk {
                        s.push_str(&f11(e));
                    }
                    s.push('\n');
                }
            }
            s
        }
    };
    let data = tape_text_bytes(endf, "groupie")?;
    let out = run_program_owned(
        "groupie",
        vec![("GROUPIE.INP".into(), inp.into_bytes()), ("ENDFB.IN".into(), data)],
    )?;
    let tape_bytes = out.files.get("ENDFB.OUT").cloned().unwrap_or_default();
    let plottab = out.files.get("PLOTTAB.CUR").filter(|b| !b.is_empty()).cloned();
    Ok(GroupieOutput {
        tape: Tape::from_bytes(Mode::Text, &tape_bytes),
        plottab,
        listing: out.listing,
        terminal: out.terminal,
    })
}

// ---------------------------------------------------------------------------
// virgin

/// Options for [`virgin`] (`VIRGIN`).
#[derive(Clone, Debug)]
pub struct VirginOpts {
    /// Two-line problem title (each up to 72 chars).
    pub title: [String; 2],
    /// ZA of total cross section material.
    pub za_total: i32,
    /// MT of total cross section (default `1`).
    pub mt_total: i32,
    /// Density of total cross section material (atoms/b-cm or g/cm^3, default `1.0`).
    pub density_total: f64,
    /// ZA of reaction cross section material (`0` = same as `za_total`).
    pub za_reaction: i32,
    /// MT of reaction cross section (`0` = none).
    pub mt_reaction: i32,
    /// Density of reaction material (default `1.0`).
    pub density_reaction: f64,
    /// Layer thicknesses (at least one, e.g. `[1.0]`).
    pub thicknesses: Vec<f64>,
    /// Group structure selector (`<= 0` for built-in; default `-10` = ABBN 28-group).
    pub group_structure: i32,
    /// Weighting spectrum selector (`0` = flat, `-1` = 1/E, `-2` = Maxwellian-1/E-Fission, etc.).
    pub weight_spectrum: i32,
    /// Temperature in K (for Maxwellian weight, default `293.6`).
    pub temperature: f64,
    /// Flux normalization (default `1.0`).
    pub flux_norm: f64,
    /// Spectrum normalization (default `1.0`).
    pub spectrum_norm: f64,
    /// Output options `[flux, reaction, ...]` (4 single-digit flags, default `[1, 1, 0, 0]`).
    pub output_flags: [i32; 4],
    /// Optional raw `VIRGIN.INP` text (overrides structured fields when set).
    pub raw_input: Option<String>,
}

impl Default for VirginOpts {
    fn default() -> Self {
        VirginOpts {
            title: ["VIRGIN calculation".into(), String::new()],
            za_total: 0,
            mt_total: 1,
            density_total: 1.0,
            za_reaction: 0,
            mt_reaction: 0,
            density_reaction: 1.0,
            thicknesses: vec![1.0],
            group_structure: -10,
            weight_spectrum: -1,
            temperature: 293.6,
            flux_norm: 1.0,
            spectrum_norm: 1.0,
            output_flags: [1, 1, 0, 0],
            raw_input: None,
        }
    }
}

/// Uncollided (virgin) flux and reaction rates through material layers (`VIRGIN`).
pub fn virgin(endf: &Tape, opts: &VirginOpts) -> Result<VirginOutput, PreproError> {
    let data = tape_text_bytes(endf, "virgin")?;
    let inp = match &opts.raw_input {
        Some(raw) => raw.clone(),
        None => {
            let mut s = String::new();
            s.push_str("ENDFB.IN\n");
            s.push_str(&format!("{:<72}\n", sanitize_card_line(&opts.title[0], 72)));
            s.push_str(&format!("{:<72}\n", sanitize_card_line(&opts.title[1], 72)));
            let za_r = if opts.za_reaction == 0 { opts.za_total } else { opts.za_reaction };
            s.push_str(&format!(
                "{:>6}{:>5}{}{:>6}{:>5}{}{:>6}{:>5}{:>5} {}{}{}{}\n",
                opts.za_total,
                opts.mt_total,
                f11(opts.density_total),
                za_r,
                opts.mt_reaction,
                f11(opts.density_reaction),
                opts.thicknesses.len(),
                opts.group_structure,
                opts.weight_spectrum,
                opts.output_flags[0],
                opts.output_flags[1],
                opts.output_flags[2],
                opts.output_flags[3],
            ));
            s.push_str(&format!(
                "{}{}{}{}\n",
                f11(opts.temperature),
                f11(opts.flux_norm),
                f11(opts.spectrum_norm),
                i11(0),
            ));
            for chunk in opts.thicknesses.chunks(6) {
                for &th in chunk {
                    s.push_str(&f11(th));
                }
                s.push('\n');
            }
            s
        }
    };
    let out = run_program_owned(
        "virgin",
        vec![("VIRGIN.INP".into(), inp.into_bytes()), ("ENDFB.IN".into(), data)],
    )?;
    let plottab = out.files.get("PLOTTAB.CUR").filter(|b| !b.is_empty()).cloned();
    Ok(VirginOutput { plottab, listing: out.listing, terminal: out.terminal })
}

// ---------------------------------------------------------------------------
// merger

/// Options for [`merger`] (`MERGER`).
#[derive(Clone, Debug)]
pub struct MergerOpts {
    /// Merged tape label (up to 66 chars).
    pub label: String,
    /// Tape number on the label card (default `1`).
    pub tape_number: i32,
    /// Retrieve by ZA instead of MAT (default `false`).
    pub by_za: bool,
    /// Optional global MAT/MF/MT (or ZA/MF/MT) request ranges
    /// `(mat1, mf1, mt1, mat2, mf2, mt2)` (up to 100 ranges).
    /// When non-empty, MERGER extracts only the requested ranges (and allows
    /// a single input tape).
    pub requests: Vec<(i32, i32, i32, i32, i32, i32)>,
}

impl Default for MergerOpts {
    fn default() -> Self {
        MergerOpts {
            label: "MERGED ENDF TAPE".into(),
            tape_number: 1,
            by_za: false,
            requests: Vec::new(),
        }
    }
}

/// Merge ENDF/B data from one or more tapes into one tape in MAT/MF/MT order (`MERGER`).
pub fn merger(tapes: &[&Tape], opts: &MergerOpts) -> Result<PreproTapeOutput, PreproError> {
    if tapes.is_empty() || (tapes.len() == 1 && opts.requests.is_empty()) {
        return Err(PreproError::invalid_input(
            "merger",
            "merger requires at least 2 input tapes (or 1 tape with request ranges)",
        ));
    }
    if tapes.len() > 1000 {
        return Err(PreproError::invalid_input(
            "merger",
            format!("merger allows at most 1000 input tapes, got {}", tapes.len()),
        ));
    }
    if opts.requests.len() > 100 {
        return Err(PreproError::invalid_input(
            "merger",
            format!("merger allows at most 100 request ranges, got {}", opts.requests.len()),
        ));
    }
    let mut files = Vec::with_capacity(tapes.len() + 1);
    let mut inp = String::new();
    inp.push_str("ENDFB.OUT\n");
    let lbl = sanitize_card_line(&opts.label, 66);
    inp.push_str(&format!("{:<66}{:>4}{:>2}\n", lbl, opts.tape_number, i32::from(opts.by_za)));
    for (idx, t) in tapes.iter().enumerate() {
        let fname = format!("ENDFB.IN{}", idx + 1);
        inp.push_str(&fname);
        inp.push('\n');
        files.push((fname, tape_text_bytes(t, "merger")?));
    }
    inp.push_str("END\n");
    for &r in &opts.requests {
        inp.push_str(&range6(r));
        inp.push('\n');
    }
    inp.push('\n');
    files.push(("MERGER.INP".into(), inp.into_bytes()));

    let out = run_program_owned("merger", files)?;
    take_tape_out(out, "merger", "ENDFB.OUT")
}

// ---------------------------------------------------------------------------
// mixer

/// Options for [`mixer`] (`MIXER`).
#[derive(Clone, Debug)]
pub struct MixerOpts {
    /// Two-line problem title (each up to 68 chars).
    pub title: [String; 2],
    /// Output ZA identifier (default `1`).
    pub za: i32,
    /// Output MAT number (default `1`).
    pub mat: i32,
    /// File number: `3` (neutrons) or `23` (photons) (default `3`).
    pub mf: i32,
    /// Output MT number (default `1`).
    pub mt: i32,
    /// `true` for atom fractions/densities, `false` for gram fractions/densities (default `true`).
    pub by_atoms: bool,
    /// Components to mix: `(za, mt, density)` (up to 10 components).
    pub components: Vec<(i32, i32, f64)>,
}

impl Default for MixerOpts {
    fn default() -> Self {
        MixerOpts {
            title: ["MIXER composite material".into(), String::new()],
            za: 1,
            mat: 1,
            mf: 3,
            mt: 1,
            by_atoms: true,
            components: Vec::new(),
        }
    }
}

/// Mix cross sections of up to 10 materials from a tape into one composite material (`MIXER`).
pub fn mixer(endf: &Tape, opts: &MixerOpts) -> Result<PreproTapeOutput, PreproError> {
    if opts.components.is_empty() || opts.components.len() > 10 {
        return Err(PreproError::invalid_input(
            "mixer",
            "mixer requires between 1 and 10 components",
        ));
    }
    let data = tape_text_bytes(endf, "mixer")?;
    let mut inp = String::new();
    inp.push_str(&format!("{:<68}\n", sanitize_card_line(&opts.title[0], 68)));
    inp.push_str(&format!("{:<68}\n", sanitize_card_line(&opts.title[1], 68)));
    inp.push_str("ENDFB.IN\nENDFB.OUT\n");
    inp.push_str(&format!(
        "{:>11}{:>6}{:>2}{:>3}{:>11}\n",
        opts.za,
        opts.mat,
        opts.mf,
        opts.mt,
        i32::from(opts.by_atoms),
    ));
    for &(za, mt, dense) in &opts.components {
        inp.push_str(&format!("{:>11}       {:>4}{}\n", za, mt, f11(dense)));
    }
    inp.push('\n');

    let out = run_program_owned(
        "mixer",
        vec![("MIXER.INP".into(), inp.into_bytes()), ("ENDFB.IN".into(), data)],
    )?;
    take_tape_out(out, "mixer", "ENDFB.OUT")
}

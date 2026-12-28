//! PREPRO 2026-1 pipeline operations and functions, fully composable with NJOY operations
//! via `|`.
//!
//! | Operation | PREPRO | Takes | Gives |
//! |---|---|---|---|
//! | [`Endf2c`] | ENDF2C | [`Evaluation`] | [`Evaluation`] |
//! | [`Linear`] | LINEAR | [`Evaluation`] | [`Pointwise`] |
//! | [`Recent`] | RECENT | [`Pointwise`] | [`Pointwise`] |
//! | [`Sigma1`] | SIGMA1 | [`Pointwise`] | [`Pointwise`] |
//! | [`Activate`] | ACTIVATE | [`Pointwise`] | [`Pointwise`] |
//! | [`Legend`] | LEGEND | [`Pointwise`] | [`Pointwise`] |
//! | [`Fixup`] | FIXUP | [`Pointwise`] | [`Pointwise`] |
//! | [`Dictin`] | DICTIN | [`Pointwise`] | [`Pointwise`] |
//! | [`Spectra`] | SPECTRA | [`Pointwise`] | [`Pointwise`] |
//! | [`Select`] | MERGER | [`Pointwise`] | [`Pointwise`] |
//! | [`Groupie`] | GROUPIE | [`Pointwise`] | [`Product`] |
//! | [`Virgin`] | VIRGIN | [`Pointwise`] | [`Product`] |
//!
//! Because PREPRO operations produce and consume [`Evaluation`], [`Pointwise`], and
//! [`Product`] (and preserve the parent [`Evaluation`] on [`Pointwise`]), they
//! can be freely piped with NJOY operations:
//!
//! ```no_run
//! use rustjoy::flow::*;
//! use rustjoy::flow::prustpro as pp;
//!
//! # fn main() -> rustjoy::flow::Result<()> {
//! let sn119 = Evaluation::from_file("n-050_Sn_119.endf")?;
//! // PREPRO reconstruction + NJOY broadening, heating, and grouping:
//! let gendf = (pp::Linear::default()
//!     | pp::Recent::default()
//!     | Broaden::new([293.6])
//!     | Heating::new([Kerma::Damage])
//!     | GroupAverage::new("lanl-30"))
//!     .run(&sn119)?;
//!
//! // Or NJOY reconstruction + PREPRO Doppler broadening + NJOY heating:
//! let pendf = (Reconstruct::default()
//!     | pp::Sigma1::new(293.6)
//!     | Heating::new([Kerma::Damage]))
//!     .run(&sn119)?;
//! # Ok(()) }
//! ```

use std::sync::Arc;

use crate::deck::Options;
use crate::prepro::{
    self, FixupOpts, GroupieOpts, LegendOpts, LinearOpts, MergerOpts, MixerOpts, RecentOpts, Sigma1Opts, SixpakOpts,
    SpectraOpts, VirginOpts,
};
use crate::tape::{Mode, Tape};

use super::data::{Evaluation, Library, Pointwise, Processed, Product, Record};
use super::error::{FlowError, Result};
use super::format;
use super::operation::{pipe, Failure, Process, State};

type Check = std::result::Result<Vec<String>, String>;
type Valid = std::result::Result<(), String>;
type Applied<T> = std::result::Result<T, Failure>;

fn record(describe: String, listing: &[u8], terminal: &[u8]) -> Record {
    Record::new(describe, String::from_utf8_lossy(listing).into_owned(), String::from_utf8_lossy(terminal).into_owned())
}

fn tolerance_ok(x: f64, what: &str) -> Valid {
    if x.is_finite() && x > 0.0 && x < 1.0 {
        Ok(())
    } else {
        Err(format!("the {} must be more than 0 and less than 1, not {}", what, x))
    }
}

fn temperature_ok(t: f64) -> Valid {
    if t.is_finite() && t >= 0.0 {
        Ok(())
    } else {
        Err(format!("a temperature must be 0 K or more, not {}", t))
    }
}

fn non_negative_ok(x: f64, what: &str) -> Valid {
    if x.is_finite() && x >= 0.0 {
        Ok(())
    } else {
        Err(format!("{} must be non-negative, not {}", what, x))
    }
}

fn tolerance_table_ok(table: &[(f64, f64)]) -> Valid {
    for &(e, tol) in table {
        non_negative_ok(e, "energy in tolerance_table")?;
        tolerance_ok(tol, "tolerance_table tolerance")?;
    }
    Ok(())
}

/// The tolerance for the description of an operation. PREPRO uses the table,
/// if there is one, in place of the tolerance.
fn tolerance_text(tolerance: f64, table: &[(f64, f64)]) -> String {
    let (lo, hi) = table.iter().fold((f64::INFINITY, 0.0f64), |(lo, hi), t| (lo.min(t.1), hi.max(t.1)));
    match table.len() {
        0 => format!("tolerance {}", tolerance),
        n if lo == hi => format!("tolerance table: {}, {} point{}", lo, n, if n == 1 { "" } else { "s" }),
        n => format!("tolerance table: {} to {}, {} points", lo, hi, n),
    }
}

fn next_pointwise(from: &Pointwise, tape: Tape, rec: Record) -> Applied<Pointwise> {
    Ok(Pointwise {
        p: Processed::after(&from.p, tape, rec, Vec::new(), "pointwise")?,
        evaluation: from.evaluation.clone(),
    })
}

fn product_from_pointwise(
    what: &'static str,
    from: &Pointwise,
    tape: Tape,
    rec: Record,
    plots: Vec<(String, Tape)>,
) -> Product {
    let mut h = from.history().to_vec();
    h.push(Arc::new(rec));
    let mut pl = from.plots().to_vec();
    pl.extend(plots);
    Product { what, tape, history: Arc::new(h), plots: Arc::new(pl) }
}

/// Extract MF from an ENDF text record (columns 71-72, 1-indexed -> 70..72).
fn record_mf(rec: &[u8]) -> Option<i32> {
    let f = rec.get(70..72)?;
    std::str::from_utf8(f).ok()?.trim().parse().ok()
}

/// Ensure a text tape contains an MF=2 section before MF=3 when running SIGMA1.
/// NJOY's RECONR may omit MF=2 from the PENDF tape (e.g. for nuclides without
/// unresolved resonances), whereas SIGMA1 requires MF=2 to be present. When
/// MF=2 is missing and the parent evaluation is available, splice MF=2 from the
/// evaluation right after MF=1.
fn ensure_mf2_for_sigma1(pointwise: &Pointwise) -> Applied<Tape> {
    let text_tape = if pointwise.tape().mode == Mode::Text {
        pointwise.tape().clone()
    } else {
        format::in_mode(pointwise.tape(), Mode::Text)?
    };
    let mut records = text_tape.cursor();
    records.next();
    while let Some(r) = records.next() {
        if record_mf(r) == Some(2) {
            drop(records);
            return Ok(text_tape);
        }
    }
    drop(records);
    let Some(eval) = pointwise.evaluation() else {
        return Ok(text_tape);
    };
    let eval_text = if eval.tape().mode == Mode::Text {
        eval.tape().clone()
    } else {
        format::in_mode(eval.tape(), Mode::Text)?
    };
    // Collect MF=2 records from eval_text (including the FEND that closes MF=2).
    let mut mf2_recs: Vec<&[u8]> = Vec::new();
    let mut in_mf2 = false;
    for r in eval_text.records.iter().skip(1) {
        match record_mf(r) {
            Some(2) => {
                in_mf2 = true;
                mf2_recs.push(r);
            }
            Some(0) if in_mf2 => {
                mf2_recs.push(r);
                break;
            }
            _ if in_mf2 => break,
            _ => {}
        }
    }
    if mf2_recs.is_empty() {
        return Ok(text_tape);
    }
    // Insert mf2_recs right before the first MF >= 3 record.
    let mut out = crate::tape::RecordBuf::new();
    let mut inserted = false;
    for (idx, r) in text_tape.records.iter().enumerate() {
        if !inserted && idx > 0 {
            if let Some(mf) = record_mf(r) {
                if mf >= 3 {
                    for m in &mf2_recs {
                        out.push(m);
                    }
                    inserted = true;
                }
            }
        }
        out.push(r);
    }
    out.shrink_to_fit();
    Ok(Tape { mode: Mode::Text, records: Arc::new(out) })
}

// ---------------------------------------------------------------------------
// Endf2c

/// Convert ENDF data to standard FORTRAN/C/C++ number format (`ENDF2C`).
#[derive(Clone, Debug, Default)]
pub struct Endf2c;

impl Process for Endf2c {
    type Input = Evaluation;
    type Output = Evaluation;
    fn name(&self) -> &'static str {
        "Endf2c"
    }
    fn check_state(&self, _state: &mut State) -> Check {
        Ok(Vec::new())
    }
    fn apply(&self, input: &Evaluation, _options: &Options) -> Applied<Evaluation> {
        let out = prepro::endf2c(input.tape())?;
        Ok(Evaluation::from_tape(out.tape)?)
    }
}

// ---------------------------------------------------------------------------
// Linear

/// Linearize ENDF/B cross sections to within an allowable tolerance (`LINEAR`).
///
/// Produces [`Pointwise`] data with the input [`Evaluation`] attached, so it
/// can be followed by [`Recent`], [`Sigma1`], or NJOY operations such as
/// [`super::Broaden`], [`super::Heating`], and [`super::GroupAverage`].
#[derive(Clone, Debug)]
pub struct Linear {
    /// Fractional linearization tolerance (default `0.001`).
    pub tolerance: f64,
    /// Optional energy-dependent tolerance table `(energy_eV, tolerance)`.
    pub tolerance_table: Vec<(f64, f64)>,
    /// Minimum cross section written in card 1 (default `1.0e-30`).
    pub minimum_cross_section: f64,
    /// Keep original evaluated data points (default `true`).
    pub keep_evaluated: bool,
    /// Add LINEAR comment lines to MF=1/MT=451 (default `true`).
    pub add_comments: bool,
    /// Optional `(mat1, mf1, mt1, mat2, mf2, mt2)` selection ranges (empty:
    /// all the data). The same as `ranges` of [`crate::prepro::LinearOpts`].
    pub ranges: Vec<(i32, i32, i32, i32, i32, i32)>,
    /// Select the ranges by ZA instead of MAT (default `false`).
    pub by_za: bool,
}

impl Default for Linear {
    fn default() -> Self {
        Linear {
            tolerance: 0.001,
            tolerance_table: Vec::new(),
            minimum_cross_section: 1.0e-30,
            keep_evaluated: true,
            add_comments: true,
            ranges: Vec::new(),
            by_za: false,
        }
    }
}

impl Linear {
    /// With the fractional tolerance `tolerance` (default `0.001`).
    pub fn with_tolerance(tolerance: f64) -> Linear {
        Linear { tolerance, ..Default::default() }
    }
}

impl Process for Linear {
    type Input = Evaluation;
    type Output = Pointwise;
    fn name(&self) -> &'static str {
        "Linear"
    }
    fn describe(&self) -> String {
        format!("Linear({})", tolerance_text(self.tolerance, &self.tolerance_table))
    }
    fn validate(&self) -> Valid {
        tolerance_ok(self.tolerance, "tolerance")?;
        non_negative_ok(self.minimum_cross_section, "minimum_cross_section")?;
        tolerance_table_ok(&self.tolerance_table)
    }
    fn check_state(&self, state: &mut State) -> Check {
        state.has_evaluation = true;
        state.temperatures = vec![0.0];
        Ok(Vec::new())
    }
    fn apply(&self, input: &Evaluation, _options: &Options) -> Applied<Pointwise> {
        let opts = LinearOpts {
            tolerance: self.tolerance,
            tolerance_table: self.tolerance_table.clone(),
            minimum_cross_section: self.minimum_cross_section,
            keep_evaluated: self.keep_evaluated,
            add_comments: self.add_comments,
            ranges: self.ranges.clone(),
            by_za: self.by_za,
            ..Default::default()
        };
        let out = prepro::linear(input.tape(), &opts)?;
        let rec = record(self.describe(), &out.listing, &out.terminal);
        Ok(Pointwise {
            p: Processed::first(out.tape, rec, Vec::new(), "pointwise")?,
            evaluation: Some(input.clone()),
        })
    }
}

// ---------------------------------------------------------------------------
// Recent

/// Reconstruct resonance cross sections from MF=2 and add to MF=3 (`RECENT`).
#[derive(Clone, Debug)]
pub struct Recent {
    /// Fractional reconstruction tolerance (default `0.001`).
    pub tolerance: f64,
    /// Optional energy-dependent tolerance table `(energy_eV, tolerance)`.
    pub tolerance_table: Vec<(f64, f64)>,
    /// Minimum cross section written in card 1 (default `1.0e-30`).
    pub minimum_cross_section: f64,
    /// Output reactions that have no MF=3 background (default `true`).
    pub output_no_background: bool,
    /// Clamp negative cross sections to 0 (default `true`).
    pub make_non_negative: bool,
    /// Calculate/edit mode (`0` = minimum listing, `1` = list resonance parameters; default `0`).
    pub edit_mode: i32,
    /// Optional `(mat_min, mat_max)` selection ranges (empty: all the data).
    /// The same as `ranges` of [`crate::prepro::RecentOpts`].
    pub ranges: Vec<(i32, i32)>,
    /// Select the ranges by ZA instead of MAT (default `false`).
    pub by_za: bool,
}

impl Default for Recent {
    fn default() -> Self {
        Recent {
            tolerance: 0.001,
            tolerance_table: Vec::new(),
            minimum_cross_section: 1.0e-30,
            output_no_background: true,
            make_non_negative: true,
            edit_mode: 0,
            ranges: Vec::new(),
            by_za: false,
        }
    }
}

impl Recent {
    /// With the fractional tolerance `tolerance` (default `0.001`).
    pub fn with_tolerance(tolerance: f64) -> Recent {
        Recent { tolerance, ..Default::default() }
    }
}

impl Process for Recent {
    type Input = Pointwise;
    type Output = Pointwise;
    fn name(&self) -> &'static str {
        "Recent"
    }
    fn describe(&self) -> String {
        format!("Recent({})", tolerance_text(self.tolerance, &self.tolerance_table))
    }
    fn validate(&self) -> Valid {
        tolerance_ok(self.tolerance, "tolerance")?;
        non_negative_ok(self.minimum_cross_section, "minimum_cross_section")?;
        if !(0..=1).contains(&self.edit_mode) {
            return Err(format!("edit_mode must be 0 or 1, not {}", self.edit_mode));
        }
        tolerance_table_ok(&self.tolerance_table)
    }
    fn check_state(&self, state: &mut State) -> Check {
        state.temperatures = vec![0.0];
        Ok(Vec::new())
    }
    fn apply(&self, input: &Pointwise, _options: &Options) -> Applied<Pointwise> {
        let opts = RecentOpts {
            tolerance: self.tolerance,
            tolerance_table: self.tolerance_table.clone(),
            minimum_cross_section: self.minimum_cross_section,
            output_no_background: self.output_no_background,
            make_non_negative: self.make_non_negative,
            edit_mode: self.edit_mode,
            ranges: self.ranges.clone(),
            by_za: self.by_za,
            ..Default::default()
        };
        let out = prepro::recent(input.tape(), &opts)?;
        let rec = record(self.describe(), &out.listing, &out.terminal);
        next_pointwise(input, out.tape, rec)
    }
}

// ---------------------------------------------------------------------------
// Sigma1

/// Doppler broaden tabulated MF=3 cross sections (`SIGMA1`).
///
/// Works after [`Recent`] / [`Linear`] as well as after NJOY's
/// [`super::Reconstruct`], and can be followed by NJOY operations such as
/// [`super::Heating`], [`super::GasProduction`], [`super::Thermal`], and
/// [`super::GroupAverage`].
#[derive(Clone, Debug)]
pub struct Sigma1 {
    /// Target temperature in Kelvin (default `293.6`).
    pub temperature: f64,
    /// Fractional broadening/thinning tolerance (default `0.001`).
    pub tolerance: f64,
    /// Optional energy-dependent tolerance table `(energy_eV, tolerance)`.
    pub tolerance_table: Vec<(f64, f64)>,
    /// Minimum cross section written in card 1 (default `1.0e-30`).
    pub minimum_cross_section: f64,
    /// Clamp negative cross sections to 0 (default `true`).
    pub make_non_negative: bool,
    /// Broaden the unresolved resonance region instead of copying it (default `false`).
    pub broaden_unresolved: bool,
    /// Optional `(mat_min, mat_max)` selection ranges (empty: all the data).
    /// The same as `ranges` of [`crate::prepro::Sigma1Opts`].
    pub ranges: Vec<(i32, i32)>,
    /// Select the ranges by ZA instead of MAT (default `false`).
    pub by_za: bool,
}

impl Default for Sigma1 {
    fn default() -> Self {
        Sigma1 {
            temperature: 293.6,
            tolerance: 0.001,
            tolerance_table: Vec::new(),
            minimum_cross_section: 1.0e-30,
            make_non_negative: true,
            broaden_unresolved: false,
            ranges: Vec::new(),
            by_za: false,
        }
    }
}

impl Sigma1 {
    /// Broaden to `temperature` K with default tolerance (`0.001`).
    pub fn new(temperature: f64) -> Sigma1 {
        Sigma1 { temperature, ..Default::default() }
    }
}

impl Process for Sigma1 {
    type Input = Pointwise;
    type Output = Pointwise;
    fn name(&self) -> &'static str {
        "Sigma1"
    }
    fn describe(&self) -> String {
        if self.tolerance_table.is_empty() {
            format!("Sigma1({} K)", self.temperature)
        } else {
            format!("Sigma1({} K, {})", self.temperature, tolerance_text(self.tolerance, &self.tolerance_table))
        }
    }
    fn validate(&self) -> Valid {
        temperature_ok(self.temperature)?;
        tolerance_ok(self.tolerance, "tolerance")?;
        non_negative_ok(self.minimum_cross_section, "minimum_cross_section")?;
        tolerance_table_ok(&self.tolerance_table)
    }
    fn check_state(&self, state: &mut State) -> Check {
        if state.temperatures.len() != 1 {
            return Err(format!(
                "Sigma1 needs data at one temperature, but the data has {} temperatures",
                state.temperatures.len()
            ));
        }
        if !state.sections.is_empty() && !state.sections.iter().any(|&(mf, _)| mf == 3) {
            return Err("Sigma1 needs MF=3 cross sections".into());
        }
        state.temperatures = vec![self.temperature];
        Ok(Vec::new())
    }
    fn apply(&self, input: &Pointwise, _options: &Options) -> Applied<Pointwise> {
        let prepared = ensure_mf2_for_sigma1(input)?;
        let opts = Sigma1Opts {
            temperature: self.temperature,
            tolerance: self.tolerance,
            tolerance_table: self.tolerance_table.clone(),
            minimum_cross_section: self.minimum_cross_section,
            make_non_negative: self.make_non_negative,
            broaden_unresolved: self.broaden_unresolved,
            ranges: self.ranges.clone(),
            by_za: self.by_za,
            ..Default::default()
        };
        let out = prepro::sigma1(&prepared, &opts)?;
        let rec = record(self.describe(), &out.listing, &out.terminal);
        next_pointwise(input, out.tape, rec)
    }
}

// ---------------------------------------------------------------------------
// Activate, Dictin, Legend, Fixup, Spectra

/// Create MF=10 activation cross sections from MF=3 and MF=9 (`ACTIVATE`).
#[derive(Clone, Debug, Default)]
pub struct Activate;

impl Process for Activate {
    type Input = Pointwise;
    type Output = Pointwise;
    fn name(&self) -> &'static str {
        "Activate"
    }
    fn check_state(&self, _state: &mut State) -> Check {
        Ok(Vec::new())
    }
    fn apply(&self, input: &Pointwise, _options: &Options) -> Applied<Pointwise> {
        let out = prepro::activate(input.tape())?;
        let rec = record(self.describe(), &out.listing, &out.terminal);
        next_pointwise(input, out.tape, rec)
    }
}

/// Rebuild the MF=1/MT=451 section dictionary (`DICTIN`).
#[derive(Clone, Debug, Default)]
pub struct Dictin;

impl Process for Dictin {
    type Input = Pointwise;
    type Output = Pointwise;
    fn name(&self) -> &'static str {
        "Dictin"
    }
    fn check_state(&self, _state: &mut State) -> Check {
        Ok(Vec::new())
    }
    fn apply(&self, input: &Pointwise, _options: &Options) -> Applied<Pointwise> {
        let out = prepro::dictin(input.tape())?;
        let rec = record(self.describe(), &out.listing, &out.terminal);
        next_pointwise(input, out.tape, rec)
    }
}

/// Linearize MF=4 angular distributions (`LEGEND`).
#[derive(Clone, Debug)]
pub struct Legend {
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

impl Default for Legend {
    fn default() -> Self {
        Legend {
            tolerance: 0.001,
            max_cosines: 0,
            tabulated_mode: 1,
            legendre_mode: 1,
            negative_fix: 0,
            coef_tests: false,
        }
    }
}

impl Process for Legend {
    type Input = Pointwise;
    type Output = Pointwise;
    fn name(&self) -> &'static str {
        "Legend"
    }
    fn describe(&self) -> String {
        format!("Legend(tolerance {})", self.tolerance)
    }
    fn validate(&self) -> Valid {
        tolerance_ok(self.tolerance, "tolerance")?;
        if self.max_cosines < 0 {
            return Err(format!("max_cosines must be 0 or more, not {}", self.max_cosines));
        }
        if !(0..=2).contains(&self.tabulated_mode) {
            return Err(format!("tabulated_mode must be 0, 1, or 2, not {}", self.tabulated_mode));
        }
        if !(0..=2).contains(&self.legendre_mode) {
            return Err(format!("legendre_mode must be 0, 1, or 2, not {}", self.legendre_mode));
        }
        if !(0..=2).contains(&self.negative_fix) {
            return Err(format!("negative_fix must be 0, 1, or 2, not {}", self.negative_fix));
        }
        Ok(())
    }
    fn check_state(&self, _state: &mut State) -> Check {
        Ok(Vec::new())
    }
    fn apply(&self, input: &Pointwise, _options: &Options) -> Applied<Pointwise> {
        let opts = LegendOpts {
            tolerance: self.tolerance,
            max_cosines: self.max_cosines,
            tabulated_mode: self.tabulated_mode,
            legendre_mode: self.legendre_mode,
            negative_fix: self.negative_fix,
            coef_tests: self.coef_tests,
        };
        let out = prepro::legend(input.tape(), &opts)?;
        let rec = record(self.describe(), &out.listing, &out.terminal);
        next_pointwise(input, out.tape, rec)
    }
}

/// Test and correct ENDF/B data (`FIXUP`).
///
/// Covers all 14 FIXUP flags (`imops[1..=14]`): flag 1 (ZA/AWR) is always `1`
/// and flags 2–3 (thresholds / 20 MeV extension) are always `0` in PREPRO 2026-1;
/// flags 4–14 map 1-to-1 to the fields below.
#[derive(Clone, Debug)]
pub struct Fixup {
    /// Flag 4: Allow cross-section deletion (`0` = no, `1` = custom `rules`, `2` = built-in; default `0`).
    pub delete_mode: i32,
    /// Flag 5: Allow cross-section reconstruction (`1` = custom `rules` / none if empty, `2` = built-in; default `2`).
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
}

impl Default for Fixup {
    fn default() -> Self {
        let d = FixupOpts::default();
        Fixup {
            delete_mode: d.delete_mode,
            reconstruct_mode: d.reconstruct_mode,
            make_non_negative: d.make_non_negative,
            delete_out_of_order: d.delete_out_of_order,
            delete_duplicates: d.delete_duplicates,
            check_order: d.check_order,
            check_legal_mf_mt: d.check_legal_mf_mt,
            create_missing: d.create_missing,
            insert_points: d.insert_points,
            uniform_grid: d.uniform_grid,
            delete_zero_sections: d.delete_zero_sections,
            rules: d.rules,
        }
    }
}

impl Process for Fixup {
    type Input = Pointwise;
    type Output = Pointwise;
    fn name(&self) -> &'static str {
        "Fixup"
    }
    fn validate(&self) -> Valid {
        if !(0..=2).contains(&self.delete_mode) {
            return Err(format!("delete_mode must be 0, 1, or 2, not {}", self.delete_mode));
        }
        if !(1..=2).contains(&self.reconstruct_mode) {
            return Err(format!("reconstruct_mode must be 1 or 2, not {}", self.reconstruct_mode));
        }
        Ok(())
    }
    fn check_state(&self, _state: &mut State) -> Check {
        Ok(Vec::new())
    }
    fn apply(&self, input: &Pointwise, _options: &Options) -> Applied<Pointwise> {
        let opts = FixupOpts {
            delete_mode: self.delete_mode,
            reconstruct_mode: self.reconstruct_mode,
            make_non_negative: self.make_non_negative,
            delete_out_of_order: self.delete_out_of_order,
            delete_duplicates: self.delete_duplicates,
            check_order: self.check_order,
            check_legal_mf_mt: self.check_legal_mf_mt,
            create_missing: self.create_missing,
            insert_points: self.insert_points,
            uniform_grid: self.uniform_grid,
            delete_zero_sections: self.delete_zero_sections,
            rules: self.rules.clone(),
            raw_input: None,
        };
        let out = prepro::fixup(input.tape(), &opts)?;
        let rec = record(self.describe(), &out.listing, &out.terminal);
        next_pointwise(input, out.tape, rec)
    }
}

/// Linearize MF=5 and MF=15 energy spectra to tabulated LF=1 (`SPECTRA`).
#[derive(Clone, Debug)]
pub struct Spectra {
    /// Fractional linearization tolerance (default `0.001`).
    pub tolerance: f64,
    /// Optional energy-dependent tolerance table `(energy_eV, tolerance)`.
    pub tolerance_table: Vec<(f64, f64)>,
    /// Minimum spectrum value (`0.0` = PREPRO default `1e-20`).
    pub min_spectrum: f64,
    /// Keep evaluated data points (default `true`).
    pub keep_evaluated: bool,
}

impl Default for Spectra {
    fn default() -> Self {
        Spectra {
            tolerance: 0.001,
            tolerance_table: Vec::new(),
            min_spectrum: 0.0,
            keep_evaluated: true,
        }
    }
}

impl Spectra {
    /// With the fractional tolerance `tolerance` (default `0.001`).
    pub fn with_tolerance(tolerance: f64) -> Spectra {
        Spectra { tolerance, ..Default::default() }
    }
}

impl Process for Spectra {
    type Input = Pointwise;
    type Output = Pointwise;
    fn name(&self) -> &'static str {
        "Spectra"
    }
    fn describe(&self) -> String {
        format!("Spectra({})", tolerance_text(self.tolerance, &self.tolerance_table))
    }
    fn validate(&self) -> Valid {
        tolerance_ok(self.tolerance, "tolerance")?;
        non_negative_ok(self.min_spectrum, "min_spectrum")?;
        tolerance_table_ok(&self.tolerance_table)
    }
    fn check_state(&self, _state: &mut State) -> Check {
        Ok(Vec::new())
    }
    fn apply(&self, input: &Pointwise, _options: &Options) -> Applied<Pointwise> {
        let opts = SpectraOpts {
            tolerance: self.tolerance,
            tolerance_table: self.tolerance_table.clone(),
            min_spectrum: self.min_spectrum,
            keep_evaluated: self.keep_evaluated,
            ..Default::default()
        };
        let out = prepro::spectra(input.tape(), &opts)?;
        let rec = record(self.describe(), &out.listing, &out.terminal);
        next_pointwise(input, out.tape, rec)
    }
}

/// `Select(1 range)`, `Select(3 ranges)`, `Merger(all)`: the description of
/// a MERGER operation with `n` request ranges.
pub(crate) fn ranges_text(name: &str, n: usize) -> String {
    match n {
        0 => format!("{}(all)", name),
        1 => format!("{}(1 range)", name),
        n => format!("{}({} ranges)", name, n),
    }
}

/// Select MAT/MF/MT (or ZA/MF/MT) section ranges from a [`Pointwise`] tape (`MERGER`).
///
/// In a recipe, `Select` also takes an evaluation or a tape of many
/// materials (see [`recipe::Merger`](super::recipe::Merger)).
#[derive(Clone, Debug)]
pub struct Select {
    /// MAT/MF/MT (or ZA/MF/MT) request ranges `(mat1, mf1, mt1, mat2, mf2, mt2)` (1 to 100 ranges).
    pub requests: Vec<(i32, i32, i32, i32, i32, i32)>,
    /// Output tape label (up to 66 chars; default `MERGED ENDF TAPE`). An
    /// empty label goes to MERGER as it is.
    pub label: String,
    /// Tape number on the label card (default `1`).
    pub tape_number: i32,
    /// Retrieve by ZA instead of MAT (default `false`).
    pub by_za: bool,
}

impl Default for Select {
    fn default() -> Self {
        let d = MergerOpts::default();
        Select { requests: Vec::new(), label: d.label, tape_number: d.tape_number, by_za: d.by_za }
    }
}

impl Select {
    /// Select the given `(mat1, mf1, mt1, mat2, mf2, mt2)` request ranges.
    pub fn new(requests: impl Into<Vec<(i32, i32, i32, i32, i32, i32)>>) -> Select {
        Select { requests: requests.into(), ..Default::default() }
    }
}

impl Process for Select {
    type Input = Pointwise;
    type Output = Pointwise;
    fn name(&self) -> &'static str {
        "Select"
    }
    fn describe(&self) -> String {
        ranges_text("Select", self.requests.len())
    }
    fn validate(&self) -> Valid {
        if self.requests.is_empty() {
            return Err("Select needs at least one request range".into());
        }
        if self.requests.len() > 100 {
            return Err(format!("Select allows at most 100 request ranges, got {}", self.requests.len()));
        }
        Ok(())
    }
    fn check_state(&self, state: &mut State) -> Check {
        if !self.by_za && !state.sections.is_empty() {
            let mat = state.mat;
            state.sections.retain(|&(mf, mt)| {
                self.requests.iter().any(|&(m1, f1, t1, m2, f2, t2)| {
                    let m2 = m2.max(m1);
                    let m2 = if m2 <= 0 { 9999 } else { m2 };
                    let f2 = if f2 <= 0 { 99 } else { f2 };
                    let t2 = if t2 <= 0 { 999 } else { t2 };
                    (mat == 0 || (m1..=m2).contains(&mat))
                        && (f1..=f2).contains(&mf)
                        && (t1..=t2).contains(&mt)
                })
            });
            if state.sections.is_empty() {
                return Err("Select removes all sections from the data".into());
            }
        }
        Ok(Vec::new())
    }
    fn apply(&self, input: &Pointwise, _options: &Options) -> Applied<Pointwise> {
        let opts = MergerOpts {
            label: self.label.clone(),
            tape_number: self.tape_number,
            by_za: self.by_za,
            requests: self.requests.clone(),
        };
        let out = prepro::merger(&[input.tape()], &opts)?;
        let rec = record(self.describe(), &out.listing, &out.terminal);
        next_pointwise(input, out.tape, rec)
    }
}

// ---------------------------------------------------------------------------
// Groupie, Virgin (Pointwise -> Product)

/// Compute multi-group averages, self-shielded cross sections and multi-band
/// parameters (`GROUPIE`).
#[derive(Clone, Debug)]
pub struct Groupie {
    /// PREPRO built-in group structure selector (default `-11`: ABBN 28-group).
    /// Ignored when `group_bounds` is non-empty.
    pub group_structure: i32,
    /// Optional custom group energy boundaries in eV (strictly increasing,
    /// length `N + 1` for `N` groups).
    pub group_bounds: Vec<f64>,
    /// Multi-band method: `0` = none, `1` or `2` (default `2`).
    pub band_method: i32,
    /// Weighting spectrum: `-2` = Maxwellian-1/E-Fission-Constant, `-1` = 1/E,
    /// `0` = flat (default `0`).
    pub weight_spectrum: i32,
    /// Allowable uncertainty (default `0.001`).
    pub tolerance: f64,
    /// Sigma-0 option: `0` = multiples of unshielded total, `1` = fixed barns (default `0`).
    pub sigma0_option: i32,
    /// High-energy extension flag on card 1 (default `false`).
    pub extend_low: bool,
    /// Output option flags on card 4 (`ops[1..=5]`, default `[1, 1, 1, 1, 1]`).
    pub output_options: [i32; 5],
    /// Maxwellian temperature in eV for `weight_spectrum == -2` (`0.0` -> 0.0253 eV).
    pub maxwellian_temp: f64,
    /// Optional 72-character library ID line (card 5).
    pub library_id: String,
    /// Optional `(mat1, mf1, mt1, mat2, mf2, mt2)` selection ranges.
    pub ranges: Vec<(i32, i32, i32, i32, i32, i32)>,
}

impl Default for Groupie {
    fn default() -> Self {
        Groupie {
            group_structure: -11,
            group_bounds: Vec::new(),
            band_method: 2,
            weight_spectrum: 0,
            tolerance: 0.001,
            sigma0_option: 0,
            extend_low: false,
            output_options: [1, 1, 1, 1, 1],
            maxwellian_temp: 0.0,
            library_id: String::new(),
            ranges: Vec::new(),
        }
    }
}

impl Process for Groupie {
    type Input = Pointwise;
    type Output = Product;
    fn name(&self) -> &'static str {
        "Groupie"
    }
    fn describe(&self) -> String {
        if self.group_bounds.len() >= 2 {
            format!("Groupie({} groups)", self.group_bounds.len() - 1)
        } else {
            format!("Groupie(groups {})", self.group_structure)
        }
    }
    fn validate(&self) -> Valid {
        tolerance_ok(self.tolerance, "tolerance")?;
        if !(0..=2).contains(&self.band_method) {
            return Err(format!("band_method must be 0, 1, or 2, not {}", self.band_method));
        }
        if !(-2..=0).contains(&self.weight_spectrum) {
            return Err(format!("weight_spectrum must be -2, -1, or 0, not {}", self.weight_spectrum));
        }
        if !(0..=1).contains(&self.sigma0_option) {
            return Err(format!("sigma0_option must be 0 or 1, not {}", self.sigma0_option));
        }
        non_negative_ok(self.maxwellian_temp, "maxwellian_temp")?;
        if !self.group_bounds.is_empty() {
            if self.group_bounds.len() < 2 {
                return Err("group_bounds requires at least 2 energy boundaries".into());
            }
            if self.group_bounds.len() - 1 > 20_000 {
                return Err(format!("group_bounds supports at most 20000 groups, got {}", self.group_bounds.len() - 1));
            }
            if self.group_bounds.windows(2).any(|w| !(w[0].is_finite() && w[1].is_finite() && w[0] < w[1])) {
                return Err("group_bounds must be finite and strictly increasing".into());
            }
        }
        Ok(())
    }
    fn check_state(&self, _state: &mut State) -> Check {
        Ok(Vec::new())
    }
    fn apply(&self, input: &Pointwise, _options: &Options) -> Applied<Product> {
        let opts = GroupieOpts {
            group_structure: self.group_structure,
            group_bounds: self.group_bounds.clone(),
            band_method: self.band_method,
            weight_spectrum: self.weight_spectrum,
            tolerance: self.tolerance,
            sigma0_option: self.sigma0_option,
            extend_low: self.extend_low,
            output_options: self.output_options,
            maxwellian_temp: self.maxwellian_temp,
            library_id: self.library_id.clone(),
            ranges: self.ranges.clone(),
            ..Default::default()
        };
        let out = prepro::groupie(input.tape(), &opts)?;
        let rec = record(self.describe(), &out.listing, &out.terminal);
        let mut plots = Vec::new();
        if let Some(pt) = out.plottab {
            plots.push(("groupie".to_string(), Tape::from_bytes(Mode::Text, &pt)));
        }
        Ok(product_from_pointwise("groupie", input, out.tape, rec, plots))
    }
}

/// Uncollided (virgin) flux and reaction rates through layers of material (`VIRGIN`).
#[derive(Clone, Debug)]
pub struct Virgin {
    /// Two-line problem title.
    pub title: [String; 2],
    /// MT of total cross section (default `1`).
    pub mt_total: i32,
    /// Density of total material (default `1.0`).
    pub density_total: f64,
    /// MT of reaction cross section (`0` = none).
    pub mt_reaction: i32,
    /// Density of reaction material (default `1.0`).
    pub density_reaction: f64,
    /// Layer thicknesses (at least one, default `[1.0]`).
    pub thicknesses: Vec<f64>,
    /// Group structure selector (default `-10`: ABBN 28-group).
    pub group_structure: i32,
    /// Weighting spectrum selector (default `-1`: 1/E).
    pub weight_spectrum: i32,
    /// Temperature in K (default `293.6`).
    pub temperature: f64,
}

impl Default for Virgin {
    fn default() -> Self {
        Virgin {
            title: ["VIRGIN calculation".into(), String::new()],
            mt_total: 1,
            density_total: 1.0,
            mt_reaction: 0,
            density_reaction: 1.0,
            thicknesses: vec![1.0],
            group_structure: -10,
            weight_spectrum: -1,
            temperature: 293.6,
        }
    }
}

impl Process for Virgin {
    type Input = Pointwise;
    type Output = Product;
    fn name(&self) -> &'static str {
        "Virgin"
    }
    fn describe(&self) -> String {
        format!("Virgin({} layers)", self.thicknesses.len())
    }
    fn validate(&self) -> Valid {
        if self.thicknesses.is_empty() {
            return Err("Virgin needs at least one thickness".into());
        }
        if self.thicknesses.iter().any(|&t| !t.is_finite() || t <= 0.0) {
            return Err("Virgin thicknesses must be positive".into());
        }
        if !self.density_total.is_finite() || !self.density_reaction.is_finite() {
            return Err("Virgin densities must be finite".into());
        }
        temperature_ok(self.temperature)?;
        Ok(())
    }
    fn check_state(&self, _state: &mut State) -> Check {
        Ok(Vec::new())
    }
    fn apply(&self, input: &Pointwise, _options: &Options) -> Applied<Product> {
        let za = input.material().za as i32;
        let opts = VirginOpts {
            title: self.title.clone(),
            za_total: za,
            mt_total: self.mt_total,
            density_total: self.density_total,
            za_reaction: za,
            mt_reaction: self.mt_reaction,
            density_reaction: self.density_reaction,
            thicknesses: self.thicknesses.clone(),
            group_structure: self.group_structure,
            weight_spectrum: self.weight_spectrum,
            temperature: self.temperature,
            ..Default::default()
        };
        let out = prepro::virgin(input.tape(), &opts)?;
        let rec = record(self.describe(), &out.listing, &out.terminal);
        let listing_tape = Tape::from_bytes(Mode::Text, &out.listing);
        let mut plots = Vec::new();
        if let Some(pt) = out.plottab {
            plots.push(("virgin".to_string(), Tape::from_bytes(Mode::Text, &pt)));
        }
        Ok(product_from_pointwise("virgin", input, listing_tape, rec, plots))
    }
}

pipe!(Endf2c, Linear, Recent, Sigma1, Activate, Legend, Fixup, Dictin, Spectra, Select, Groupie, Virgin);

// ---------------------------------------------------------------------------
// Multi-material / multi-output functions: prepro_merge, prepro_mix, sixpak

/// An input to [`prepro_merge_library`] or [`prepro_merge_pointwise`].
#[derive(Clone, Copy)]
pub enum MergeInput<'a> {
    Pointwise(&'a Pointwise),
    Evaluation(&'a Evaluation),
    Tape(&'a Tape),
}

impl<'a> MergeInput<'a> {
    fn tape(self) -> &'a Tape {
        match self {
            MergeInput::Pointwise(p) => p.tape(),
            MergeInput::Evaluation(e) => e.tape(),
            MergeInput::Tape(t) => t,
        }
    }
}

/// Copy of `opts` with an empty label replaced by the [`MergerOpts::default`]
/// label (`MERGED ENDF TAPE`).
fn with_default_label(opts: &MergerOpts) -> MergerOpts {
    let mut opts = opts.clone();
    if opts.label.is_empty() {
        opts.label = MergerOpts::default().label;
    }
    opts
}

/// Merge two or more evaluations into a single [`Library`] in MAT/MF/MT order (`MERGER`).
pub fn prepro_merge(evaluations: &[&Evaluation], label: &str) -> Result<Library> {
    prepro_merge_with(evaluations, label, &[])
}

/// Merge one or more evaluations with optional MAT/MF/MT request ranges (`MERGER`).
pub fn prepro_merge_with(
    evaluations: &[&Evaluation],
    label: &str,
    requests: &[(i32, i32, i32, i32, i32, i32)],
) -> Result<Library> {
    let inputs: Vec<MergeInput<'_>> = evaluations.iter().map(|e| MergeInput::Evaluation(e)).collect();
    let opts = MergerOpts {
        label: label.to_string(),
        tape_number: 1,
        by_za: false,
        requests: requests.to_vec(),
    };
    prepro_merge_library(&inputs, &opts)
}

/// Merge one or more [`Pointwise`], [`Evaluation`], or [`Tape`] inputs into a [`Library`] (`MERGER`).
pub fn prepro_merge_library(inputs: &[MergeInput<'_>], opts: &MergerOpts) -> Result<Library> {
    let tapes: Vec<&Tape> = inputs.iter().map(|i| i.tape()).collect();
    let out = prepro::merger(&tapes, &with_default_label(opts)).map_err(|e| FlowError::prepro(1, "Merger", e))?;
    Library::from_tape(out.tape)
}

/// Merge one or more [`Pointwise`], [`Evaluation`], or [`Tape`] inputs into a
/// single-material [`Pointwise`] (`MERGER`).
///
/// Preserves the combined `history` and `plots` of all [`Pointwise`] inputs (in
/// order, deduplicating shared operation records) and appends the `Merger` record.
/// Carries over the first [`Evaluation`] whose MAT matches the merged material
/// (checking `Pointwise::evaluation()` first, then direct `Evaluation` inputs),
/// or `None` if no matching evaluation is present.
///
/// Returns [`FlowError::Data`] if the merged tape does not contain exactly one material.
pub fn prepro_merge_pointwise(inputs: &[MergeInput<'_>], opts: &MergerOpts) -> Result<Pointwise> {
    let tapes: Vec<&Tape> = inputs.iter().map(|i| i.tape()).collect();
    let out = prepro::merger(&tapes, &with_default_label(opts)).map_err(|e| FlowError::prepro(1, "Merger", e))?;

    let mut history: Vec<Arc<Record>> = Vec::new();
    let mut plots: Vec<(String, Tape)> = Vec::new();
    for item in inputs {
        if let MergeInput::Pointwise(pw) = item {
            for r in pw.history() {
                if !history.iter().any(|existing| Arc::ptr_eq(existing, r)) {
                    history.push(r.clone());
                }
            }
            for (name, tape) in pw.plots() {
                if !plots.iter().any(|(n, t)| n == name && Arc::ptr_eq(&t.records, &tape.records)) {
                    plots.push((name.clone(), tape.clone()));
                }
            }
        }
    }
    history.push(Arc::new(record("Merger".into(), &out.listing, &out.terminal)));

    let p = Processed::with_history(out.tape, history, plots, "pointwise")?;
    let mat = p.material.mat;
    let evaluation = inputs
        .iter()
        .find_map(|item| match item {
            MergeInput::Pointwise(pw) => pw.evaluation().filter(|e| e.material().mat == mat),
            _ => None,
        })
        .or_else(|| {
            inputs.iter().find_map(|item| match item {
                MergeInput::Evaluation(e) if e.material().mat == mat => Some(*e),
                _ => None,
            })
        })
        .cloned();

    Ok(Pointwise { p, evaluation })
}

/// Settings for [`prepro_mix`] (`MIXER`).
#[derive(Clone, Debug)]
pub struct PreproMix {
    /// Two-line title.
    pub title: [String; 2],
    /// Output ZA (default `1`).
    pub za: i32,
    /// Output MAT (default `9999`).
    pub mat: i32,
    /// File number: `3` (neutrons) or `23` (photons) (default `3`).
    pub mf: i32,
    /// Output MT (default `1`).
    pub mt: i32,
    /// `true` for atom densities/fractions, `false` for grams (default `true`).
    pub by_atoms: bool,
}

impl Default for PreproMix {
    fn default() -> Self {
        PreproMix {
            title: ["MIXER composite material".into(), String::new()],
            za: 1,
            mat: 9999,
            mf: 3,
            mt: 1,
            by_atoms: true,
        }
    }
}

/// Mix cross sections from one or more [`Pointwise`] materials into a single
/// composite [`Pointwise`] material (`MIXER`).
///
/// `parts` is a slice of `(data, mt, density)` tuples (up to 10 components).
pub fn prepro_mix(parts: &[(&Pointwise, i32, f64)], settings: &PreproMix) -> Result<Pointwise> {
    if parts.is_empty() || parts.len() > 10 {
        return Err(FlowError::setting("Mixer", "prepro_mix requires between 1 and 10 parts"));
    }
    // Combine the tapes into one multi-material tape if more than one distinct tape is passed.
    let combined: Tape = if parts.len() == 1 {
        parts[0].0.tape().clone()
    } else {
        let mut tapes: Vec<&Tape> = Vec::new();
        let mut seen_mats = Vec::new();
        for &(p, _, _) in parts {
            let m = p.material().mat;
            if !seen_mats.contains(&m) {
                seen_mats.push(m);
                tapes.push(p.tape());
            }
        }
        if tapes.len() == 1 {
            tapes[0].clone()
        } else {
            prepro::merger(&tapes, &MergerOpts::default())
                .map_err(|e| FlowError::prepro(1, "Mixer", e))?
                .tape
        }
    };
    let components: Vec<(i32, i32, f64)> = parts
        .iter()
        .map(|&(p, mt, density)| (p.material().za as i32, mt, density))
        .collect();
    let opts = MixerOpts {
        title: settings.title.clone(),
        za: settings.za,
        mat: settings.mat,
        mf: settings.mf,
        mt: settings.mt,
        by_atoms: settings.by_atoms,
        components,
    };
    let out = prepro::mixer(&combined, &opts).map_err(|e| FlowError::prepro(1, "Mixer", e))?;
    let rec = record("Mixer".into(), &out.listing, &out.terminal);
    Ok(Pointwise {
        p: Processed::first(out.tape, rec, Vec::new(), "pointwise")?,
        evaluation: None,
    })
}

/// Output of [`sixpak`] (`SIXPAK`).
#[derive(Clone, Debug)]
pub struct SixpakResult {
    pub mf3: Option<Tape>,
    pub mf4: Option<Tape>,
    pub mf5: Option<Tape>,
    pub mf9: Option<Tape>,
    pub mf12: Option<Tape>,
    pub mf14: Option<Tape>,
    pub mf15: Option<Tape>,
    pub record: Record,
}

impl SixpakResult {
    /// Linearize the extracted `MF=9` tape (if present and non-empty) using `LINEAR`.
    pub fn linearize_mf9(&self, opts: &LinearOpts) -> Result<Option<Tape>> {
        let Some(mf9) = &self.mf9 else {
            return Ok(None);
        };
        let has_mat = mf9.records.iter().skip(1).any(|r| {
            r.get(66..70)
                .and_then(|f| std::str::from_utf8(f).ok()?.trim().parse::<i32>().ok())
                .is_some_and(|m| m > 0)
        });
        if !has_mat {
            return Ok(None);
        }
        let out = prepro::linear(mf9, opts).map_err(|e| FlowError::prepro(1, "Linear(MF9)", e))?;
        Ok(Some(out.tape))
    }
}

/// Translate MF=6 double-differential data into MF=3, 4, 5, 9, 12, 14, 15 (`SIXPAK`).
pub fn sixpak(data: &Pointwise) -> Result<SixpakResult> {
    sixpak_with(data, &[])
}

/// Translate MF=6 double-differential data with optional `(mat_min, mt_min, mat_max, mt_max)` ranges (`SIXPAK`).
pub fn sixpak_with(data: &Pointwise, ranges: &[(i32, i32, i32, i32)]) -> Result<SixpakResult> {
    let opts = SixpakOpts { ranges: ranges.to_vec() };
    let out = prepro::sixpak(data.tape(), &opts).map_err(|e| FlowError::prepro(1, "Sixpak", e))?;
    let rec = record("Sixpak".into(), &out.listing, &out.terminal);
    Ok(SixpakResult {
        mf3: out.mf3,
        mf4: out.mf4,
        mf5: out.mf5,
        mf9: out.mf9,
        mf12: out.mf12,
        mf14: out.mf14,
        mf15: out.mf15,
        record: rec,
    })
}

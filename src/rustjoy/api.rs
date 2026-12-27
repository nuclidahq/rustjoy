//! Typed functions for the NJOY modules.
//!
//! Each function takes the input tapes and an options struct, writes the
//! input cards that a deck would hold, and runs the module with
//! [`deck::run_module`]. So the module reads its input in the same way as in
//! a deck, and the result is the same as the deck through the `rustjoy`
//! command (and NJOY2016).
//!
//! The functions use fixed unit numbers: the input tapes are on units 20,
//! 21, ... and the output tape is on the next unit. The sign of a unit (the
//! tape mode: text or binary) comes from the input tape or from the options.
//! The listing shows these unit numbers.
//!
//! An option that is `None` is left out of the cards (a null value), so the
//! module uses its own default, as in a deck.

use crate::deck::{self, NjoyError, Options, Output};
use crate::tape::{Mode, Tape};

/// The result of a function that writes one tape.
#[derive(Clone, Debug)]
pub struct TapeOutput {
    /// The output tape.
    pub tape: Tape,
    /// The listing (the `output` file of NJOY), without the banner.
    pub listing: Vec<u8>,
    /// The terminal output (standard output of NJOY).
    pub terminal: Vec<u8>,
}

// ---------------------------------------------------------------------------
// Card writing

/// The unit number `n` with the sign of `mode` (+ text, - binary).
fn unit(n: i32, mode: Mode) -> i32 {
    match mode {
        Mode::Text => n,
        Mode::Binary => -n,
    }
}

/// A real number as the shortest text that reads back as the same `f64`.
fn real(x: f64) -> String {
    format!("{:e}", x)
}

/// A string in quotes; a quote in the text is written two times.
fn quoted(s: &str) -> String {
    format!("'{}'", s.replace('\'', "''"))
}

/// One card of values; `None` is a null value. Nulls at the end are left
/// out, and the card ends with `/`.
fn card(values: &[Option<String>]) -> String {
    let n = values.iter().rposition(|v| v.is_some()).map_or(0, |i| i + 1);
    let v: Vec<&str> = values[..n].iter().map(|v| v.as_deref().unwrap_or("")).collect();
    format!("{}/\n", v.join(","))
}

/// A list of reals, 5 on each line (a list-directed read goes on to the next
/// line), ended with `/`.
fn reals(values: &[f64]) -> String {
    let lines: Vec<String> =
        values.chunks(5).map(|c| c.iter().map(|&x| real(x)).collect::<Vec<_>>().join(" ")).collect();
    format!("{}/\n", lines.join("\n"))
}

fn int(i: i32) -> Option<String> {
    Some(i.to_string())
}

fn opt_real(x: Option<f64>) -> Option<String> {
    x.map(real)
}

/// Run `module` with `cards` on `inputs` (on units 20, 21, ...).
fn run_all(module: &str, cards: &str, inputs: &[&Tape], opts: &Options) -> Result<Output, NjoyError> {
    let units: Vec<(i32, &Tape)> = inputs.iter().enumerate().map(|(i, t)| (20 + i as i32, *t)).collect();
    run_units(module, cards, &units, opts)
}

/// Run `module` with `cards` on `inputs` (unit number, tape).
fn run_units(module: &str, cards: &str, inputs: &[(i32, &Tape)], opts: &Options) -> Result<Output, NjoyError> {
    let tapes = inputs.iter().map(|(u, t)| (format!("tape{}", u), (*t).clone()));
    deck::run_module(module, cards, tapes, opts)
}

/// A list of integers on one card, ended with `/`.
fn ints(values: &[i32]) -> String {
    let v: Vec<String> = values.iter().map(|i| i.to_string()).collect();
    format!("{}/\n", v.join(" "))
}

/// Take the tape on unit `u` out of `o` (an empty tape if the module did not
/// write it).
fn take(o: &mut Output, u: i32) -> Tape {
    let mode = if u < 0 { Mode::Binary } else { Mode::Text };
    o.tapes.remove(&format!("tape{}", u.abs())).unwrap_or_else(|| Tape::new(mode))
}

/// Run `module` with `cards` on `inputs` (on units 20, 21, ...) and take the
/// tape on unit `out`.
fn run(module: &str, cards: &str, inputs: &[&Tape], out: i32, opts: &Options) -> Result<TapeOutput, NjoyError> {
    let mut o = run_all(module, cards, inputs, opts)?;
    let tape = take(&mut o, out);
    Ok(TapeOutput { tape, listing: o.listing, terminal: o.terminal })
}

// ---------------------------------------------------------------------------
// moder

/// The tape as a binary (blocked binary, NJOY mode) tape: `moder 20 -21`.
/// The tape can be ENDF, PENDF, GENDF or an errorr output tape.
pub fn to_binary(tape: &Tape, opts: &Options) -> Result<TapeOutput, NjoyError> {
    let cards = format!("{} -21/\n", unit(20, tape.mode));
    run("moder", &cards, &[tape], -21, opts)
}

/// The tape as a text (ENDF format) tape: `moder 20 21`.
pub fn to_text(tape: &Tape, opts: &Options) -> Result<TapeOutput, NjoyError> {
    let cards = format!("{} 21/\n", unit(20, tape.mode));
    run("moder", &cards, &[tape], 21, opts)
}

/// The kind of data for [`select_materials`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DataKind {
    /// ENDF or PENDF tapes (`nin=1`).
    Endf,
    /// GENDF tapes (`nin=2`).
    Gendf,
    /// errorr output (covariance) tapes (`nin=3`).
    Covariance,
}

/// Options for [`select_materials`].
#[derive(Clone, Debug)]
pub struct SelectOpts {
    /// The kind of data on the tapes.
    pub kind: DataKind,
    /// The tape label of the output tape (66 characters).
    pub label: String,
    /// The materials to copy, in order: (index in `tapes`, MAT). For ENDF
    /// data, the MAT numbers must increase.
    pub materials: Vec<(usize, i32)>,
    /// The mode of the output tape.
    pub output: Mode,
}

/// Copy the given materials from one or more tapes to a new tape, with a
/// mode change if the modes are not the same (moder with `nin` 1, 2 or 3).
/// Tape `i` of `tapes` is on unit `20+i`; the output is on unit
/// `20+tapes.len()`.
pub fn select_materials(tapes: &[&Tape], sel: &SelectOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    assert!(tapes.len() <= 70, "select_materials: more than 70 tapes");
    let out = unit(20 + tapes.len() as i32, sel.output);
    let kind = match sel.kind {
        DataKind::Endf => 1,
        DataKind::Gendf => 2,
        DataKind::Covariance => 3,
    };
    let mut cards = format!("{} {}/\n{}/\n", kind, out, quoted(&sel.label));
    for &(i, mat) in &sel.materials {
        let t = tapes.get(i).unwrap_or_else(|| panic!("select_materials: no tape {}", i));
        cards.push_str(&format!("{} {}/\n", unit(20 + i as i32, t.mode), mat));
    }
    cards.push_str("0/\n");
    run("moder", &cards, tapes, out, opts)
}

// ---------------------------------------------------------------------------
// reconr

/// Options for [`reconr`] (the NJOY input cards 2 to 6, for one material).
#[derive(Clone, Debug)]
pub struct ReconrOpts {
    /// The material to reconstruct.
    pub mat: i32,
    /// The fractional reconstruction tolerance.
    pub err: f64,
    /// The label of the new PENDF tape (66 characters).
    pub label: String,
    /// The reconstruction temperature in K (NJOY default 0).
    pub tempr: Option<f64>,
    /// The tolerance when the resonance-integral criterion is satisfied
    /// (NJOY default `10*err`).
    pub errmax: Option<f64>,
    /// The maximum resonance-integral error per grid point, in barns (NJOY
    /// default `err/20000`).
    pub errint: Option<f64>,
    /// Descriptive cards for MF1/MT451 (66 characters each).
    pub cards: Vec<String>,
    /// Energy grid points to add.
    pub grid: Vec<f64>,
    /// The mode of the output PENDF tape.
    pub output: Mode,
}

impl ReconrOpts {
    /// The options for `mat` with the tolerance `err`, a blank label and a
    /// binary output tape; the other values are the NJOY defaults.
    pub fn new(mat: i32, err: f64) -> ReconrOpts {
        ReconrOpts {
            mat,
            err,
            label: String::new(),
            tempr: None,
            errmax: None,
            errint: None,
            cards: Vec::new(),
            grid: Vec::new(),
            output: Mode::Binary,
        }
    }
}

/// Reconstruct pointwise cross sections from the ENDF tape (unit 20); the
/// PENDF tape is on unit 21.
pub fn reconr(endf: &Tape, o: &ReconrOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    let out = unit(21, o.output);
    let mut cards = format!("{} {}/\n{}/\n", unit(20, endf.mode), out, quoted(&o.label));
    cards.push_str(&card(&[int(o.mat), int(o.cards.len() as i32), int(o.grid.len() as i32)]));
    cards.push_str(&card(&[Some(real(o.err)), opt_real(o.tempr), opt_real(o.errmax), opt_real(o.errint)]));
    for c in &o.cards {
        cards.push_str(&format!("{}/\n", quoted(c)));
    }
    if !o.grid.is_empty() {
        cards.push_str(&reals(&o.grid));
    }
    cards.push_str("0/\n");
    run("reconr", &cards, &[endf], out, opts)
}

// ---------------------------------------------------------------------------
// broadr

/// Options for [`broadr`] (the NJOY input cards 2 to 4, for one material).
#[derive(Clone, Debug)]
pub struct BroadrOpts {
    /// The material to broaden and thin.
    pub mat: i32,
    /// The final temperatures in K.
    pub temperatures: Vec<f64>,
    /// The fractional tolerance for thinning.
    pub errthn: f64,
    /// Continue to broaden an existing PENDF tape (`istart`).
    pub restart: bool,
    /// Broaden each temperature from the one before it (`istrap`).
    pub bootstrap: bool,
    /// The starting temperature on the input PENDF tape, in K (NJOY
    /// default 0).
    pub temp1: Option<f64>,
    /// The maximum energy for broadening and thinning (NJOY default: see
    /// the NJOY manual).
    pub thnmax: Option<f64>,
    /// The tolerance when the integral criterion is satisfied (NJOY default
    /// `10*errthn`).
    pub errmax: Option<f64>,
    /// The integral thinning parameter (NJOY default `errthn/20000`).
    pub errint: Option<f64>,
}

impl BroadrOpts {
    /// The options for `mat` at `temperatures` with the tolerance `errthn`;
    /// the other values are the NJOY defaults.
    pub fn new(mat: i32, temperatures: &[f64], errthn: f64) -> BroadrOpts {
        BroadrOpts {
            mat,
            temperatures: temperatures.to_vec(),
            errthn,
            restart: false,
            bootstrap: false,
            temp1: None,
            thnmax: None,
            errmax: None,
            errint: None,
        }
    }
}

/// Doppler-broaden and thin the PENDF tape (unit 21; the ENDF tape is on
/// unit 20). The output PENDF tape (unit 22) has the mode of the input
/// PENDF tape.
pub fn broadr(endf: &Tape, pendf: &Tape, o: &BroadrOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    let out = unit(22, pendf.mode);
    let mut cards = format!("{} {} {}/\n", unit(20, endf.mode), unit(21, pendf.mode), out);
    cards.push_str(&card(&[
        int(o.mat),
        int(o.temperatures.len() as i32),
        int(o.restart as i32),
        int(o.bootstrap as i32),
        opt_real(o.temp1),
    ]));
    cards.push_str(&card(&[Some(real(o.errthn)), opt_real(o.thnmax), opt_real(o.errmax), opt_real(o.errint)]));
    cards.push_str(&reals(&o.temperatures));
    cards.push_str("0/\n");
    run("broadr", &cards, &[endf, pendf], out, opts)
}

// ---------------------------------------------------------------------------
// unresr

/// Options for [`unresr`] (the NJOY input cards 2 to 4, for one material).
#[derive(Clone, Debug)]
pub struct UnresrOpts {
    /// The material to process.
    pub mat: i32,
    /// The temperatures in K.
    pub temperatures: Vec<f64>,
    /// The sigma zero values in barns (including infinity, for example
    /// `1e10`).
    pub sigma_zeros: Vec<f64>,
    /// Print more in the listing (`iprint=1`).
    pub print: bool,
}

impl UnresrOpts {
    pub fn new(mat: i32, temperatures: &[f64], sigma_zeros: &[f64]) -> UnresrOpts {
        UnresrOpts { mat, temperatures: temperatures.to_vec(), sigma_zeros: sigma_zeros.to_vec(), print: false }
    }
}

/// Unresolved-resonance self-shielded cross sections (the ENDF tape is on
/// unit 20, the PENDF tape on unit 21). The output PENDF tape (unit 22) has
/// the mode of the input PENDF tape.
pub fn unresr(endf: &Tape, pendf: &Tape, o: &UnresrOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    let out = unit(22, pendf.mode);
    let mut cards = format!("{} {} {}/\n", unit(20, endf.mode), unit(21, pendf.mode), out);
    cards.push_str(&card(&[
        int(o.mat),
        int(o.temperatures.len() as i32),
        int(o.sigma_zeros.len() as i32),
        int(o.print as i32),
    ]));
    cards.push_str(&reals(&o.temperatures));
    cards.push_str(&reals(&o.sigma_zeros));
    cards.push_str("0/\n");
    run("unresr", &cards, &[endf, pendf], out, opts)
}

// ---------------------------------------------------------------------------
// heatr

/// Options for [`heatr`] (the NJOY input cards 2 to 5).
#[derive(Clone, Debug)]
pub struct HeatrOpts {
    /// The material to process.
    pub mat: i32,
    /// The MT numbers of the partial kermas (`mtk`: 302, 303, 304, 318,
    /// 401, 442 to 447, ...). The total (MT301) is always given.
    pub partial_kermas: Vec<i32>,
    /// User Q values: (MT, Q in eV). A variable Q (Q >= 99e6, with a TAB1
    /// card) is not supported here.
    pub q_values: Vec<(i32, f64)>,
    /// The number of temperatures to process (0: all on the PENDF tape).
    pub ntemp: i32,
    /// Gamma rays are deposited locally (`local=1`), not transported.
    pub local: bool,
    /// The print option: 0 min, 1 max, 2 check.
    pub iprint: i32,
    /// The displacement energy for damage, in eV (NJOY default: from a
    /// table).
    pub ed: Option<f64>,
    /// Write the graphical check output (`nplot`, unit 23, text).
    pub plot: bool,
}

impl HeatrOpts {
    /// The options for `mat` with the partial kermas `partial_kermas`; the
    /// other values are the NJOY defaults.
    pub fn new(mat: i32, partial_kermas: &[i32]) -> HeatrOpts {
        HeatrOpts {
            mat,
            partial_kermas: partial_kermas.to_vec(),
            q_values: Vec::new(),
            ntemp: 0,
            local: false,
            iprint: 0,
            ed: None,
            plot: false,
        }
    }
}

/// The result of [`heatr`].
#[derive(Clone, Debug)]
pub struct HeatrOutput {
    /// The output PENDF tape.
    pub tape: Tape,
    /// The graphical check output (when `HeatrOpts::plot` is set).
    pub plot: Option<Tape>,
    /// The listing, without the banner.
    pub listing: Vec<u8>,
    /// The terminal output.
    pub terminal: Vec<u8>,
}

/// Heating (KERMA) and damage energy production (the ENDF tape is on unit
/// 20, the PENDF tape on unit 21). The output PENDF tape (unit 22) has the
/// mode of the input PENDF tape.
pub fn heatr(endf: &Tape, pendf: &Tape, o: &HeatrOpts, opts: &Options) -> Result<HeatrOutput, NjoyError> {
    assert!(o.q_values.iter().all(|&(_, q)| q < 99e6), "heatr: a variable Q value is not supported");
    let out = unit(22, pendf.mode);
    let nplot = if o.plot { 23 } else { 0 };
    let mut cards = format!("{} {} {} {}/\n", unit(20, endf.mode), unit(21, pendf.mode), out, nplot);
    cards.push_str(&card(&[
        int(o.mat),
        int(o.partial_kermas.len() as i32),
        int(o.q_values.len() as i32),
        int(o.ntemp),
        int(o.local as i32),
        int(o.iprint),
        opt_real(o.ed),
    ]));
    if !o.partial_kermas.is_empty() {
        let mts: Vec<String> = o.partial_kermas.iter().map(|m| m.to_string()).collect();
        cards.push_str(&format!("{}/\n", mts.join(" ")));
    }
    if !o.q_values.is_empty() {
        let mts: Vec<String> = o.q_values.iter().map(|(m, _)| m.to_string()).collect();
        cards.push_str(&format!("{}/\n", mts.join(" ")));
        let qs: Vec<f64> = o.q_values.iter().map(|&(_, q)| q).collect();
        cards.push_str(&reals(&qs));
    }
    let mut r = run_all("heatr", &cards, &[endf, pendf], opts)?;
    let tape = take(&mut r, out);
    let plot = if o.plot { Some(take(&mut r, nplot)) } else { None };
    Ok(HeatrOutput { tape, plot, listing: r.listing, terminal: r.terminal })
}

// ---------------------------------------------------------------------------
// gaspr

/// Gas production (MT203 to MT207) (the ENDF tape is on unit 20, the PENDF
/// tape on unit 21). The output PENDF tape (unit 22) has the mode of the
/// input PENDF tape.
pub fn gaspr(endf: &Tape, pendf: &Tape, opts: &Options) -> Result<TapeOutput, NjoyError> {
    let out = unit(22, pendf.mode);
    let cards = format!("{} {} {}/\n", unit(20, endf.mode), unit(21, pendf.mode), out);
    run("gaspr", &cards, &[endf, pendf], out, opts)
}

// ---------------------------------------------------------------------------
// thermr

/// Options for [`thermr`] (the NJOY input cards 2 to 4). There is no `new`:
/// give the fields that NJOY needs and take the others from `Default`
/// (`..Default::default()`).
#[derive(Clone, Debug, Default)]
pub struct ThermrOpts {
    /// The material on the thermal scattering tape (`matde`; 0 when there
    /// is no thermal tape, for example for a free gas).
    pub mat_thermal: i32,
    /// The material on the PENDF tape (`matdp`).
    pub mat: i32,
    /// The number of equi-probable angles (`nbin`).
    pub nbin: i32,
    /// The temperatures in K.
    pub temperatures: Vec<f64>,
    /// Inelastic option (`iin`): 0 none, 1 free gas, 2 S(alpha,beta).
    pub iinc: i32,
    /// Elastic option (`icoh`): 0 none, 1 from the ENDF-6 data (and the
    /// older values of the NJOY manual).
    pub icoh: i32,
    /// Output format (`iform`): 0 E-mu-E', 1 E-E'-mu.
    pub iform: Option<i32>,
    /// The number of principal atoms (`natom`).
    pub natom: Option<i32>,
    /// The MT number for the inelastic reaction (`mtref`, 221 to 250).
    pub mtref: i32,
    /// The print option: 0 min, 1 max, 2 max and intermediate results.
    pub iprint: i32,
    /// The tolerance.
    pub tol: f64,
    /// The maximum energy for thermal treatment, in eV.
    pub emax: f64,
}

/// Thermal scattering cross sections and distributions. The thermal
/// scattering tape (MF7, for example from [`leapr`]) is on unit 20, or
/// `None` (unit 0, for a free gas); the PENDF tape is on unit 21. The output
/// PENDF tape (unit 22) has the mode of the input PENDF tape.
pub fn thermr(thermal: Option<&Tape>, pendf: &Tape, o: &ThermrOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    let out = unit(22, pendf.mode);
    let nendf = thermal.map_or(0, |t| unit(20, t.mode));
    let mut cards = format!("{} {} {}/\n", nendf, unit(21, pendf.mode), out);
    cards.push_str(&card(&[
        int(o.mat_thermal),
        int(o.mat),
        int(o.nbin),
        int(o.temperatures.len() as i32),
        int(o.iinc),
        int(o.icoh),
        o.iform.map(|i| i.to_string()),
        o.natom.map(|i| i.to_string()),
        int(o.mtref),
        int(o.iprint),
    ]));
    cards.push_str(&reals(&o.temperatures));
    cards.push_str(&card(&[Some(real(o.tol)), Some(real(o.emax))]));
    let mut inputs: Vec<(i32, &Tape)> = Vec::new();
    if let Some(t) = thermal {
        inputs.push((20, t));
    }
    inputs.push((21, pendf));
    let mut r = run_units("thermr", &cards, &inputs, opts)?;
    let tape = take(&mut r, out);
    Ok(TapeOutput { tape, listing: r.listing, terminal: r.terminal })
}

// ---------------------------------------------------------------------------
// purr

/// Options for [`purr`] (the NJOY input cards 2 to 4, for one material).
#[derive(Clone, Debug)]
pub struct PurrOpts {
    /// The material to process.
    pub mat: i32,
    /// The temperatures in K.
    pub temperatures: Vec<f64>,
    /// The sigma zero values in barns (including infinity, for example
    /// `1e10`).
    pub sigma_zeros: Vec<f64>,
    /// The number of probability bins.
    pub nbin: i32,
    /// The number of resonance ladders.
    pub nladr: i32,
    /// The print option: 0 min, 1 max (NJOY default 1).
    pub iprint: i32,
    /// The number of energy points (0: all, the NJOY default).
    pub nunx: i32,
}

impl PurrOpts {
    /// The options for `mat`; `iprint` and `nunx` are the NJOY defaults.
    pub fn new(mat: i32, temperatures: &[f64], sigma_zeros: &[f64], nbin: i32, nladr: i32) -> PurrOpts {
        PurrOpts {
            mat,
            temperatures: temperatures.to_vec(),
            sigma_zeros: sigma_zeros.to_vec(),
            nbin,
            nladr,
            iprint: 1,
            nunx: 0,
        }
    }
}

/// Probability tables for the unresolved range (the ENDF tape is on unit
/// 20, the PENDF tape on unit 21). The output PENDF tape (unit 22) has the
/// mode of the input PENDF tape.
pub fn purr(endf: &Tape, pendf: &Tape, o: &PurrOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    let out = unit(22, pendf.mode);
    let mut cards = format!("{} {} {}/\n", unit(20, endf.mode), unit(21, pendf.mode), out);
    cards.push_str(&card(&[
        int(o.mat),
        int(o.temperatures.len() as i32),
        int(o.sigma_zeros.len() as i32),
        int(o.nbin),
        int(o.nladr),
        int(o.iprint),
        int(o.nunx),
    ]));
    cards.push_str(&reals(&o.temperatures));
    cards.push_str(&reals(&o.sigma_zeros));
    cards.push_str("0/\n");
    run("purr", &cards, &[endf, pendf], out, opts)
}

// ---------------------------------------------------------------------------
// leapr

/// The data for one temperature of [`leapr`] (the NJOY input cards 10 to
/// 19).
#[derive(Clone, Debug, Default)]
pub struct LeaprTemp {
    /// The temperature in K. A negative value (not for the first
    /// temperature) uses the data of the temperature before it; then the
    /// other fields are not used.
    pub temperature: f64,
    /// The energy interval of the frequency spectrum rho, in eV.
    pub delta: f64,
    /// The frequency spectrum rho.
    pub rho: Vec<f64>,
    /// The translational weight.
    pub twt: f64,
    /// The diffusion constant (0 for a free gas).
    pub c: f64,
    /// The weight of the continuous distribution.
    pub tbeta: f64,
    /// The discrete oscillators: (energy in eV, weight).
    pub oscillators: Vec<(f64, f64)>,
    /// The interval of `ska` in kappa, in inverse angstroms (used when
    /// `nsk > 0` or `ncold > 0`).
    pub dka: f64,
    /// The static structure factor S(kappa) (used when `nsk > 0` or
    /// `ncold > 0`).
    pub ska: Vec<f64>,
    /// The coherent fraction (used when `nsk > 0`).
    pub cfrac: f64,
}

/// The secondary scatterer of [`leapr`] (NJOY input card 6).
#[derive(Clone, Debug, Default)]
pub struct LeaprSecondary {
    /// The type (`b7`): 0 S(alpha,beta) from `temperatures`, 1 free gas,
    /// 2 diffusion.
    pub b7: f64,
    /// The mass ratio (awr) of the secondary scatterer.
    pub aws: f64,
    /// The free cross section of the secondary scatterer, in barns.
    pub sps: f64,
    /// The number of secondary atoms in the molecule.
    pub mss: i32,
    /// The data for each temperature (when `b7` is 0; the same number as
    /// for the principal scatterer).
    pub temperatures: Vec<LeaprTemp>,
}

/// Options for [`leapr`] (the NJOY input cards 2 to 20). There is no
/// `new`: give the fields that NJOY needs and take the others from
/// `Default` (`..Default::default()`, which has the NJOY defaults).
#[derive(Clone, Debug)]
pub struct LeaprOpts {
    /// The title (80 characters).
    pub title: String,
    /// The print option: 0 min, 1 more, 2 most (NJOY default 1).
    pub iprint: i32,
    /// The order of the phonon expansion (NJOY default 100).
    pub nphon: i32,
    /// The ENDF material number.
    pub mat: i32,
    /// The ZA of the material.
    pub za: f64,
    /// Write S(alpha,beta) (0, the NJOY default) or the asymmetric
    /// S(alpha,-beta) (1).
    pub isabt: i32,
    /// Write S (0, the NJOY default) or log(S) (1).
    pub ilog: i32,
    /// The smallest S value to keep (NJOY default 1e-75).
    pub smin: f64,
    /// The mass ratio (awr) of the principal scatterer.
    pub awr: f64,
    /// The free cross section of the principal scatterer, in barns.
    pub spr: f64,
    /// The number of principal atoms in the molecule.
    pub npr: i32,
    /// The coherent elastic option (0 none, 1 graphite, ...).
    pub iel: i32,
    /// The cold hydrogen and deuterium option (0 none, 1 to 4).
    pub ncold: i32,
    /// The S(kappa) option: 0 none, 1 Vineyard, 2 Skold.
    pub nsk: i32,
    /// The secondary scatterer (`nss=1`), or none.
    pub secondary: Option<LeaprSecondary>,
    /// The alpha values.
    pub alpha: Vec<f64>,
    /// The beta values.
    pub beta: Vec<f64>,
    /// The alpha and beta values are for room temperature (1) or not (0).
    pub lat: i32,
    /// The data for each temperature of the principal scatterer.
    pub temperatures: Vec<LeaprTemp>,
    /// The comment cards for MF1/MT451 (66 characters each; a card "$"
    /// would end the list).
    pub comments: Vec<String>,
    /// The mode of the output tape.
    pub output: Mode,
}

impl Default for LeaprOpts {
    fn default() -> LeaprOpts {
        LeaprOpts {
            title: String::new(),
            iprint: 1,
            nphon: 100,
            mat: 0,
            za: 0.0,
            isabt: 0,
            ilog: 0,
            smin: 1.0e-75,
            awr: 0.0,
            spr: 0.0,
            npr: 0,
            iel: 0,
            ncold: 0,
            nsk: 0,
            secondary: None,
            alpha: Vec::new(),
            beta: Vec::new(),
            lat: 0,
            temperatures: Vec::new(),
            comments: Vec::new(),
            output: Mode::Binary,
        }
    }
}

/// The cards of the temperatures `temps` of one scatterer (cards 10 to 19,
/// as `leapr` reads them).
fn leapr_temps(cards: &mut String, o: &LeaprOpts, temps: &[LeaprTemp]) {
    for (i, t) in temps.iter().enumerate() {
        cards.push_str(&format!("{}/\n", real(t.temperature)));
        if i > 0 && t.temperature < 0.0 {
            continue;
        }
        cards.push_str(&card(&[Some(real(t.delta)), int(t.rho.len() as i32)]));
        cards.push_str(&reals(&t.rho));
        cards.push_str(&card(&[Some(real(t.twt)), Some(real(t.c)), Some(real(t.tbeta))]));
        cards.push_str(&format!("{}/\n", t.oscillators.len()));
        if !t.oscillators.is_empty() {
            let e: Vec<f64> = t.oscillators.iter().map(|&(e, _)| e).collect();
            let w: Vec<f64> = t.oscillators.iter().map(|&(_, w)| w).collect();
            cards.push_str(&reals(&e));
            cards.push_str(&reals(&w));
        }
        if o.nsk > 0 || o.ncold > 0 {
            cards.push_str(&card(&[int(t.ska.len() as i32), Some(real(t.dka))]));
            cards.push_str(&reals(&t.ska));
        }
        if o.nsk > 0 {
            cards.push_str(&format!("{}/\n", real(t.cfrac)));
        }
    }
}

/// Compute the thermal scattering law S(alpha,beta) and write it as an ENDF
/// File 7 tape (unit 20). LEAPR reads no tape.
pub fn leapr(o: &LeaprOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    let ntemp = o.temperatures.len();
    if let Some(s) = &o.secondary {
        assert!(
            s.b7 > 0.0 || s.temperatures.len() == ntemp,
            "leapr: the secondary scatterer needs the same number of temperatures"
        );
    }
    let out = unit(20, o.output);
    let mut cards = format!("{}/\n{}/\n", out, quoted(&o.title));
    cards.push_str(&card(&[int(ntemp as i32), int(o.iprint), int(o.nphon)]));
    cards.push_str(&card(&[int(o.mat), Some(real(o.za)), int(o.isabt), int(o.ilog), Some(real(o.smin))]));
    cards.push_str(&card(&[Some(real(o.awr)), Some(real(o.spr)), int(o.npr), int(o.iel), int(o.ncold), int(o.nsk)]));
    match &o.secondary {
        None => cards.push_str("0/\n"),
        Some(s) => cards.push_str(&card(&[int(1), Some(real(s.b7)), Some(real(s.aws)), Some(real(s.sps)), int(s.mss)])),
    }
    cards.push_str(&card(&[int(o.alpha.len() as i32), int(o.beta.len() as i32), int(o.lat)]));
    cards.push_str(&reals(&o.alpha));
    cards.push_str(&reals(&o.beta));
    leapr_temps(&mut cards, o, &o.temperatures);
    if let Some(s) = &o.secondary {
        #[allow(clippy::neg_cmp_op_on_partial_ord)] // true for a NaN also
        if !(s.b7 > 0.0) {
            leapr_temps(&mut cards, o, &s.temperatures);
        }
    }
    for c in &o.comments {
        cards.push_str(&format!("{}/\n", quoted(c)));
    }
    cards.push_str("/\n");
    run("leapr", &cards, &[], out, opts)
}

// ---------------------------------------------------------------------------
// mixr

/// Options for [`mixr`] (the NJOY input cards 2 to 6). There is no `new`:
/// give all the fields (`output` can come from `Default`: binary).
#[derive(Clone, Debug)]
pub struct MixrOpts {
    /// The MT numbers to mix (at most 20).
    pub mts: Vec<i32>,
    /// For each input tape, in order: the material and its weight.
    pub materials: Vec<(i32, f64)>,
    /// The temperature in K.
    pub temperature: f64,
    /// The material number of the mixture.
    pub mat: i32,
    /// The ZA of the mixture.
    pub za: f64,
    /// The awr of the mixture.
    pub awr: f64,
    /// The description (66 characters).
    pub description: String,
    /// The mode of the output tape.
    pub output: Mode,
}

impl Default for MixrOpts {
    fn default() -> MixrOpts {
        MixrOpts {
            mts: Vec::new(),
            materials: Vec::new(),
            temperature: 0.0,
            mat: 0,
            za: 0.0,
            awr: 0.0,
            description: String::new(),
            output: Mode::Binary,
        }
    }
}

/// Mix the cross sections of materials on PENDF tapes. Tape `i` of `tapes`
/// is on unit `20+i` and holds material `materials[i]`; the output is on
/// unit `20+tapes.len()`.
pub fn mixr(tapes: &[&Tape], o: &MixrOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    assert!(!tapes.is_empty() && tapes.len() <= 10, "mixr: 1 to 10 tapes");
    assert!(o.materials.len() == tapes.len(), "mixr: one material for each tape");
    assert!(!o.mts.is_empty() && o.mts.len() <= 20, "mixr: 1 to 20 MT numbers");
    let out = unit(20 + tapes.len() as i32, o.output);
    let mut first = vec![out];
    first.extend(tapes.iter().enumerate().map(|(i, t)| unit(20 + i as i32, t.mode)));
    let mut cards = ints(&first);
    cards.push_str(&ints(&o.mts));
    let pairs: Vec<String> = o.materials.iter().map(|&(m, w)| format!("{} {}", m, real(w))).collect();
    cards.push_str(&format!("{}/\n", pairs.join(" ")));
    cards.push_str(&format!("{}/\n", real(o.temperature)));
    cards.push_str(&card(&[int(o.mat), Some(real(o.za)), Some(real(o.awr))]));
    cards.push_str(&format!("{}/\n", quoted(&o.description)));
    run("mixr", &cards, tapes, out, opts)
}

// ---------------------------------------------------------------------------
// resxsr

/// Options for [`resxsr`] (the NJOY input cards 2 to 5). There is no `new`:
/// give all the fields.
#[derive(Clone, Debug, Default)]
pub struct ResxsrOpts {
    /// The materials, in order: (name, 8 characters; MAT; index in
    /// `tapes`).
    pub materials: Vec<(String, i32, usize)>,
    /// The maximum number of temperatures.
    pub maxt: i32,
    /// The lowest energy, in eV.
    pub efirst: f64,
    /// The highest energy, in eV.
    pub elast: f64,
    /// The thinning tolerance.
    pub eps: f64,
    /// The user identification (12 characters).
    pub user: String,
    /// The file version number.
    pub version: i32,
    /// The descriptive cards (72 characters each; read, but not written to
    /// the file).
    pub text: Vec<String>,
}

/// A RESXS resonance cross section file (CCCC format, binary) from the
/// materials on PENDF tapes. Tape `i` of `tapes` is on unit `20+i`; the
/// output is on unit `20+tapes.len()`.
pub fn resxsr(tapes: &[&Tape], o: &ResxsrOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    // resxsr always writes a binary file; its card has a positive unit.
    let out = 20 + tapes.len() as i32;
    let mut cards = format!("{}/\n", out);
    cards.push_str(&card(&[
        int(o.materials.len() as i32),
        int(o.maxt),
        int(o.text.len() as i32),
        Some(real(o.efirst)),
        Some(real(o.elast)),
        Some(real(o.eps)),
    ]));
    cards.push_str(&format!("{} {}/\n", quoted(&o.user), o.version));
    for t in &o.text {
        cards.push_str(&format!("{}/\n", quoted(t)));
    }
    for (name, mat, i) in &o.materials {
        let t = tapes.get(*i).unwrap_or_else(|| panic!("resxsr: no tape {}", i));
        cards.push_str(&format!("{} {} {}/\n", quoted(name), mat, unit(20 + *i as i32, t.mode)));
    }
    run("resxsr", &cards, tapes, -out, opts)
}

// ---------------------------------------------------------------------------
// gaminr

/// Options for [`gaminr`] (the NJOY input cards 2 to 7). There is no `new`:
/// give the fields that you need with `..Default::default()`.
#[derive(Clone, Debug)]
pub struct GaminrOpts {
    /// The materials to process, in order. Each one uses the same reaction
    /// list.
    pub materials: Vec<i32>,
    /// The gamma group structure option (1: `groups`, 2 to 10: built in).
    pub igg: i32,
    /// The weight function option (1: `weight`, 2: constant, 3: 1/E with
    /// roll-offs).
    pub iwt: i32,
    /// The Legendre order.
    pub lord: i32,
    /// The print option: 0 min, 1 max (NJOY default 1).
    pub iprint: i32,
    /// The run title (66 characters).
    pub title: String,
    /// The group bounds in eV, for `igg` 1 (the number of groups plus one
    /// values).
    pub groups: Vec<f64>,
    /// The weight function as the values of a TAB1 record, for `iwt` 1.
    pub weight: Vec<f64>,
    /// The reactions to process: (MF, MT, name). After this list, `auto`
    /// processes all the standard reactions.
    pub reactions: Vec<(i32, i32, String)>,
    /// Process all the standard reactions after `reactions` (the card
    /// `-1/`; the default).
    pub auto: bool,
    /// The mode of the output GENDF tape.
    pub output: Mode,
}

impl Default for GaminrOpts {
    fn default() -> GaminrOpts {
        GaminrOpts {
            materials: Vec::new(),
            igg: 0,
            iwt: 0,
            lord: 0,
            iprint: 1,
            title: String::new(),
            groups: Vec::new(),
            weight: Vec::new(),
            reactions: Vec::new(),
            auto: true,
            output: Mode::Binary,
        }
    }
}

/// Multigroup photon interaction cross sections (the photon ENDF tape is on
/// unit 20, its PENDF tape on unit 21; the output GENDF tape is on unit 22).
pub fn gaminr(endf: &Tape, pendf: &Tape, o: &GaminrOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    assert!(!o.materials.is_empty(), "gaminr: no material");
    assert!(o.materials.iter().all(|&m| m > 0), "gaminr: a material must be positive");
    assert!(o.reactions.iter().all(|r| r.0 > 0), "gaminr: a reaction MF must be positive");
    let out = unit(22, o.output);
    let mut cards = ints(&[unit(20, endf.mode), unit(21, pendf.mode), 0, out]);
    cards.push_str(&ints(&[o.materials[0], o.igg, o.iwt, o.lord, o.iprint]));
    cards.push_str(&format!("{}/\n", quoted(&o.title)));
    if o.igg == 1 {
        cards.push_str(&format!("{}/\n", o.groups.len() as i32 - 1));
        cards.push_str(&reals(&o.groups));
    }
    if o.iwt == 1 {
        cards.push_str(&reals(&o.weight));
    }
    for (i, _) in o.materials.iter().enumerate() {
        for (mf, mt, name) in &o.reactions {
            cards.push_str(&format!("{} {} {}/\n", mf, mt, quoted(name)));
        }
        cards.push_str(if o.auto { "-1/\n" } else { "0/\n" });
        cards.push_str(&format!("{}/\n", o.materials.get(i + 1).copied().unwrap_or(0)));
    }
    run("gaminr", &cards, &[endf, pendf], out, opts)
}

// ---------------------------------------------------------------------------
// groupr

/// The flux calculator input of [`groupr`] (NJOY card 8a; used when `iwt`
/// is negative). The flux is not written to a tape (`ninwt` 0).
#[derive(Clone, Debug)]
pub struct GrouprFlux {
    /// The upper energy limit of the calculation, in eV.
    pub fehi: f64,
    /// The potential scattering cross section, in barns.
    pub sigpot: f64,
    /// The maximum number of points in the flux.
    pub nflmax: i32,
    /// The sigma zero index to use (NJOY default 1).
    pub jsigz: i32,
    /// The alpha of an admixed moderator (0: none).
    pub alpha2: f64,
    /// The cross section of the admixed moderator.
    pub sam: f64,
    /// The heterogeneity parameter.
    pub beta: f64,
    /// The alpha of an external moderator (0: none).
    pub alpha3: f64,
    /// The fraction of the external moderator.
    pub gamma: f64,
}

impl Default for GrouprFlux {
    fn default() -> GrouprFlux {
        GrouprFlux {
            fehi: 0.0,
            sigpot: 0.0,
            nflmax: 0,
            jsigz: 1,
            alpha2: 0.0,
            sam: 0.0,
            beta: 0.0,
            alpha3: 0.0,
            gamma: 0.0,
        }
    }
}

/// Options for [`groupr`] (the NJOY input cards 2 to 9, for one material).
/// There is no `new`: give the fields that you need with
/// `..Default::default()`.
#[derive(Clone, Debug)]
pub struct GrouprOpts {
    /// The material to process.
    pub mat: i32,
    /// The neutron group structure option (1: `neutron_groups`, 2 to 34:
    /// built in).
    pub ign: i32,
    /// The gamma group structure option (0: none, 1: `gamma_groups`, 2 to
    /// 10: built in).
    pub igg: i32,
    /// The weight function option (1: `weight` as a TAB1 record, 4:
    /// `weight` is `eb tb ec tc`, 2, 3 and 5 to 12: built in; negative:
    /// the flux calculator with `flux`). 0 (the flux from a tape) is not
    /// supported.
    pub iwt: i32,
    /// The Legendre order.
    pub lord: i32,
    /// The print option: 0 min, 1 max (NJOY default 1).
    pub iprint: i32,
    /// The smoothing option: 0 off, 1 on (NJOY default 1).
    pub ismooth: i32,
    /// The run title (66 characters).
    pub title: String,
    /// The temperatures in K.
    pub temperatures: Vec<f64>,
    /// The sigma zero values in barns (groupr uses infinity for the first
    /// one).
    pub sigma_zeros: Vec<f64>,
    /// The neutron group bounds in eV, for `ign` 1.
    pub neutron_groups: Vec<f64>,
    /// The gamma group bounds in eV, for `igg` 1.
    pub gamma_groups: Vec<f64>,
    /// The weight function values, for `iwt` 1 and 4 (and -1 and -4).
    pub weight: Vec<f64>,
    /// The flux calculator input, for a negative `iwt`.
    pub flux: Option<GrouprFlux>,
    /// The reactions to process at each temperature: (MF, MT, name). An MT
    /// of `None` processes all the reactions of that MF.
    pub reactions: Vec<(i32, Option<i32>, String)>,
    /// The mode of the output GENDF tape.
    pub output: Mode,
}

impl Default for GrouprOpts {
    fn default() -> GrouprOpts {
        GrouprOpts {
            mat: 0,
            ign: 0,
            igg: 0,
            iwt: 0,
            lord: 0,
            iprint: 1,
            ismooth: 1,
            title: String::new(),
            temperatures: Vec::new(),
            sigma_zeros: Vec::new(),
            neutron_groups: Vec::new(),
            gamma_groups: Vec::new(),
            weight: Vec::new(),
            flux: None,
            reactions: Vec::new(),
            output: Mode::Binary,
        }
    }
}

/// Multigroup cross sections (GENDF) from the ENDF tape (unit 20) and the
/// PENDF tape (unit 21); the output GENDF tape is on unit 22.
pub fn groupr(endf: &Tape, pendf: &Tape, o: &GrouprOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    assert!(o.mat > 0, "groupr: the material must be positive");
    assert!(o.iwt != 0, "groupr: iwt 0 (the flux from a tape) is not supported");
    assert!((o.iwt < 0) == o.flux.is_some(), "groupr: flux is needed when (and only when) iwt is negative");
    assert!(!o.temperatures.is_empty() && !o.sigma_zeros.is_empty(), "groupr: no temperature or sigma zero");
    assert!(o.reactions.iter().all(|r| r.0 > 0), "groupr: a reaction MF must be positive");
    let out = unit(22, o.output);
    let mut cards = ints(&[unit(20, endf.mode), unit(21, pendf.mode), 0, out]);
    cards.push_str(&ints(&[
        o.mat,
        o.ign,
        o.igg,
        o.iwt,
        o.lord,
        o.temperatures.len() as i32,
        o.sigma_zeros.len() as i32,
        o.iprint,
        o.ismooth,
    ]));
    cards.push_str(&format!("{}/\n", quoted(&o.title)));
    cards.push_str(&reals(&o.temperatures));
    cards.push_str(&reals(&o.sigma_zeros));
    if o.ign.abs() == 1 {
        cards.push_str(&format!("{}/\n", o.neutron_groups.len() as i32 - 1));
        cards.push_str(&reals(&o.neutron_groups));
    }
    if o.igg == 1 {
        cards.push_str(&format!("{}/\n", o.gamma_groups.len() as i32 - 1));
        cards.push_str(&reals(&o.gamma_groups));
    }
    if let Some(f) = &o.flux {
        cards.push_str(&card(&[
            Some(real(f.fehi)),
            Some(real(f.sigpot)),
            int(f.nflmax),
            int(0),
            int(f.jsigz),
            Some(real(f.alpha2)),
            Some(real(f.sam)),
            Some(real(f.beta)),
            Some(real(f.alpha3)),
            Some(real(f.gamma)),
        ]));
    }
    if o.iwt.abs() == 1 || o.iwt.abs() == 4 {
        cards.push_str(&reals(&o.weight));
    }
    for _ in &o.temperatures {
        for (mf, mt, name) in &o.reactions {
            match mt {
                Some(mt) => cards.push_str(&format!("{} {} {}/\n", mf, mt, quoted(name))),
                None => cards.push_str(&format!("{}/\n", mf)),
            }
        }
        cards.push_str("0/\n");
    }
    cards.push_str("0/\n");
    run("groupr", &cards, &[endf, pendf], out, opts)
}

// ---------------------------------------------------------------------------
// dtfr

/// Options for [`dtfr`] (the NJOY input cards 2 to 7). There is no `new`:
/// give the fields that you need with `..Default::default()`.
#[derive(Clone, Debug, Default)]
pub struct DtfrOpts {
    /// The print option: 0 min, 1 max.
    pub iprint: i32,
    /// The plot option: 0 none, 1 one plot a page, 2 four plots a page
    /// (used when `plot` is set).
    pub ifilm: i32,
    /// The edit option: 0 the table layout below, 1 CLAW (only `nlmax`
    /// and `ng`).
    pub iedit: i32,
    /// The number of neutron tables.
    pub nlmax: i32,
    /// The number of neutron groups.
    pub ng: i32,
    /// The position of the total cross section.
    pub iptotl: i32,
    /// The position of the in-group scattering.
    pub ipingp: i32,
    /// The table length.
    pub itabl: i32,
    /// The number of thermal groups (0: none; then `mti`, `mtc` and `nlc`
    /// are used).
    pub nthrm: i32,
    /// The thermal incoherent MT.
    pub mti: i32,
    /// The thermal coherent MT.
    pub mtc: i32,
    /// The number of coherent Legendre orders.
    pub nlc: i32,
    /// The names of the edits (6 characters; `iptotl - 3` names).
    pub edit_names: Vec<String>,
    /// The edits: (position, MT, multiplicity).
    pub edits: Vec<(i32, i32, i32)>,
    /// The number of photon tables.
    pub nptabl: i32,
    /// The number of photon groups.
    pub ngp: i32,
    /// The materials: (name, 6 characters; MAT; sigma zero index;
    /// temperature in K).
    pub materials: Vec<(String, i32, i32, f64)>,
    /// Write the plot tape (`DtfrOutput::plot`).
    pub plot: bool,
}

/// The result of [`dtfr`].
#[derive(Clone, Debug)]
pub struct DtfrOutput {
    /// The output tape (DTF tables, text).
    pub tape: Tape,
    /// The plot tape (when `DtfrOpts::plot` is set).
    pub plot: Option<Tape>,
    /// The listing, without the banner.
    pub listing: Vec<u8>,
    /// The terminal output.
    pub terminal: Vec<u8>,
}

/// DTF format tables from the GENDF tape (unit 20; the PENDF tape, if
/// any, is on unit 21). The output tape is on unit 22 (text), the plot tape
/// on unit 23.
pub fn dtfr(gendf: &Tape, pendf: Option<&Tape>, o: &DtfrOpts, opts: &Options) -> Result<DtfrOutput, NjoyError> {
    assert!(o.materials.iter().all(|m| m.1 != 0), "dtfr: a material must not be 0");
    let npend = pendf.map_or(0, |t| unit(21, t.mode));
    let nplot = if o.plot { 23 } else { 0 };
    let mut cards = ints(&[unit(20, gendf.mode), 22, npend, nplot]);
    cards.push_str(&ints(&[o.iprint, o.ifilm, o.iedit]));
    if o.iedit == 0 {
        cards.push_str(&ints(&[o.nlmax, o.ng, o.iptotl, o.ipingp, o.itabl, o.edits.len() as i32, o.nthrm]));
        if o.nthrm != 0 {
            cards.push_str(&ints(&[o.mti, o.mtc, o.nlc]));
        }
        if o.nlmax > 0 && !o.edits.is_empty() {
            if o.iptotl - 3 != 0 {
                let names: Vec<String> = o.edit_names.iter().map(|s| quoted(s)).collect();
                cards.push_str(&format!("{}/\n", names.join(" ")));
            }
            let v: Vec<i32> = o.edits.iter().flat_map(|&(p, mt, m)| [p, mt, m]).collect();
            cards.push_str(&ints(&v));
        }
    } else {
        cards.push_str(&ints(&[o.nlmax, o.ng]));
    }
    cards.push_str(&ints(&[o.nptabl, o.ngp]));
    for (name, mat, jsigz, temp) in &o.materials {
        cards.push_str(&format!("{} {} {} {}/\n", quoted(name), mat, jsigz, real(*temp)));
    }
    cards.push_str("/\n");
    let mut inputs: Vec<(i32, &Tape)> = vec![(20, gendf)];
    if let Some(t) = pendf {
        inputs.push((21, t));
    }
    let mut r = run_units("dtfr", &cards, &inputs, opts)?;
    let tape = take(&mut r, 22);
    let plot = if o.plot { Some(take(&mut r, nplot)) } else { None };
    Ok(DtfrOutput { tape, plot, listing: r.listing, terminal: r.terminal })
}

// ---------------------------------------------------------------------------
// matxsr

/// The input tapes of [`matxsr`]. Each data type needs the tape of its
/// input particle; give at least one tape.
#[derive(Clone, Copy, Debug, Default)]
pub struct MatxsrTapes<'a> {
    /// GROUPR output for incident neutrons (`ngen1`).
    pub neutron: Option<&'a Tape>,
    /// GAMINR output (`ngen2`).
    pub photoatomic: Option<&'a Tape>,
    /// GROUPR output for incident protons (`ngen3`).
    pub proton: Option<&'a Tape>,
    /// GROUPR output for incident deuterons (`ngen4`).
    pub deuteron: Option<&'a Tape>,
    /// GROUPR output for incident tritons (`ngen5`).
    pub triton: Option<&'a Tape>,
    /// GROUPR output for incident He-3 (`ngen6`).
    pub he3: Option<&'a Tape>,
    /// GROUPR output for incident alphas (`ngen7`).
    pub alpha: Option<&'a Tape>,
    /// GROUPR output for photonuclear data (`ngen8`).
    pub photonuclear: Option<&'a Tape>,
}

/// Options for [`matxsr`] (the NJOY input cards 2 to 10). There is no `new`:
/// give all the fields (`output` can come from `Default`: binary).
#[derive(Clone, Debug)]
pub struct MatxsrOpts {
    /// The file version number.
    pub version: i32,
    /// The user identification (16 characters).
    pub user: String,
    /// The lines of the identification of the set (72 characters each).
    pub text: Vec<String>,
    /// The particles (at most 10): (name, 8 characters; number of groups).
    /// NJOY knows the names n, g, p, d, t, h and a. As in NJOY, the numbers
    /// of groups are not compared with the tape, and the first particle gets
    /// the first group structure of the tape: put `n` before `g`.
    pub particles: Vec<(String, i32)>,
    /// The data types (at most 10): (name, 8 characters; index in
    /// `particles` of the input particle; the same for the output particle).
    /// The indices start at 0 (in the NJOY cards they start at 1).
    pub data_types: Vec<(String, usize, usize)>,
    /// The materials (at most 250): (name, 8 characters; MAT; MAT of the
    /// photoatomic data, or `None` for the NJOY default 100*(MAT/100)).
    pub materials: Vec<(String, i32, Option<i32>)>,
    /// The mode of the output tape.
    pub output: Mode,
}

impl Default for MatxsrOpts {
    fn default() -> MatxsrOpts {
        MatxsrOpts {
            version: 0,
            user: String::new(),
            text: Vec::new(),
            particles: Vec::new(),
            data_types: Vec::new(),
            materials: Vec::new(),
            output: Mode::Binary,
        }
    }
}

/// A MATXS file (the multigroup library that TRANSX reads) from GROUPR and
/// GAMINR tapes. The tapes are on units 20 to 27, in the order of
/// [`MatxsrTapes`]; the output is on unit 28.
pub fn matxsr(tapes: &MatxsrTapes, o: &MatxsrOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    assert!((1..=10).contains(&o.particles.len()), "matxsr: 1 to 10 particles");
    assert!((1..=10).contains(&o.data_types.len()), "matxsr: 1 to 10 data types");
    assert!((1..=250).contains(&o.materials.len()), "matxsr: 1 to 250 materials");
    assert!(
        o.data_types.iter().all(|t| t.1.max(t.2) < o.particles.len()),
        "matxsr: a data type has a particle that is not in the list"
    );
    let all = [
        tapes.neutron,
        tapes.photoatomic,
        tapes.proton,
        tapes.deuteron,
        tapes.triton,
        tapes.he3,
        tapes.alpha,
        tapes.photonuclear,
    ];
    let inputs: Vec<(i32, &Tape)> = (20..).zip(all).filter_map(|(u, t)| t.map(|t| (u, t))).collect();
    let mut units: Vec<i32> = (20..).zip(all).map(|(u, t)| t.map_or(0, |t| unit(u, t.mode))).collect();
    let out = unit(28, o.output);
    units.insert(2, out);
    let names = |v: Vec<&String>| format!("{}/\n", v.iter().map(|s| quoted(s)).collect::<Vec<_>>().join(" "));
    let mut cards = ints(&units);
    cards.push_str(&format!("{} {}/\n", o.version, quoted(&o.user)));
    cards.push_str(&ints(&[
        o.particles.len() as i32,
        o.data_types.len() as i32,
        o.text.len() as i32,
        o.materials.len() as i32,
    ]));
    for t in &o.text {
        cards.push_str(&format!("{}/\n", quoted(t)));
    }
    cards.push_str(&names(o.particles.iter().map(|p| &p.0).collect()));
    cards.push_str(&ints(&o.particles.iter().map(|p| p.1).collect::<Vec<_>>()));
    cards.push_str(&names(o.data_types.iter().map(|t| &t.0).collect()));
    cards.push_str(&ints(&o.data_types.iter().map(|t| t.1 as i32 + 1).collect::<Vec<_>>()));
    cards.push_str(&ints(&o.data_types.iter().map(|t| t.2 as i32 + 1).collect::<Vec<_>>()));
    for (name, mat, matgg) in &o.materials {
        let gg = matgg.map_or(String::new(), |m| format!(" {}", m));
        cards.push_str(&format!("{} {}{}/\n", quoted(name), mat, gg));
    }
    let mut r = run_units("matxsr", &cards, &inputs, opts)?;
    let tape = take(&mut r, out);
    Ok(TapeOutput { tape, listing: r.listing, terminal: r.terminal })
}

// ---------------------------------------------------------------------------
// wimsr

/// The group structure of [`wimsr`] (the NJOY input card 2a).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct WimsrGroups {
    /// The number of groups (`ngnd`).
    pub ngnd: i32,
    /// The number of fast groups (`nfg`).
    pub nfg: i32,
    /// The number of resonance groups (`nrg`).
    pub nrg: i32,
    /// The reference group (`igref`); `None` is the last fast group.
    pub igref: Option<i32>,
}

/// The burnup data of [`wimsr`] (`iburn`, and the NJOY input cards 5 and 6).
/// Each pair is the WIMS identifier of a nuclide and a number.
#[derive(Clone, Debug, Default, PartialEq)]
pub enum WimsrBurnup {
    /// No burnup data are given (`iburn` 0): the file has an empty set.
    #[default]
    Empty,
    /// The file has no burnup data (`iburn` -1).
    Suppress,
    /// Burnup data (`iburn` 1).
    Data {
        /// The energy released per fission (`efiss`).
        efiss: f64,
        /// The product of capture, and its yield.
        capture: (i32, f64),
        /// The product of decay (0 if stable), and the decay constant in 1/s.
        decay: (i32, f64),
        /// The fission products, and their yields.
        fission: Vec<(i32, f64)>,
    },
}

/// Options for [`wimsr`] (the NJOY input cards 2 to 8).
#[derive(Clone, Debug)]
pub struct WimsrOpts {
    /// The print option: 0 min, 1 regular, 2 also intermediate results.
    pub iprint: i32,
    /// The WIMS version (`iverw`): 4 WIMS-D, 5 WIMS-E.
    pub iverw: i32,
    /// The groups; `None` is the 69-group structure (14 fast groups and 13
    /// resonance groups).
    pub groups: Option<WimsrGroups>,
    /// The MAT number of the material.
    pub mat: i32,
    /// The identification of the material in the WIMS library.
    pub rdfid: f64,
    /// The burnup data.
    pub burnup: WimsrBurnup,
    /// The number of temperatures; 0 is all on the tape.
    pub ntemp: i32,
    /// The number of sigma zeros; 0 is all on the tape.
    pub nsigz: i32,
    /// The reference sigma zero. With 1e10 or more, all the cross sections
    /// are at infinite dilution, but the elastic matrix is fully shielded.
    pub sgref: f64,
    /// The number of temperatures of the resonance tables; 0 is no tables.
    pub ires: i32,
    /// The potential cross section; 0 is the elastic cross section.
    pub sigp: f64,
    /// The MT number of thermal inelastic scattering; 0 is none.
    pub mti: i32,
    /// The MT number of thermal elastic scattering; 0 is none.
    pub mtc: i32,
    /// The P1 matrices: 0 in the file, 1 not in the file, but the P0
    /// in-group terms have the correction.
    pub ip1opt: i32,
    /// Resonance fission: 0 in the tables, 1 not in the tables.
    pub inorf: i32,
    /// The fission spectrum: 0 not in the file, 1 in the file.
    pub isof: i32,
    /// 1 for a fission product.
    pub ifprod: i32,
    /// The Goldstein lambdas, one for each resonance group.
    pub glam: Vec<f64>,
    /// The neutron current spectrum for the transport correction (`p1flx`),
    /// from the first group on. The groups that are not given have the P1
    /// flux of the tape.
    pub p1flx: Vec<f64>,
}

impl WimsrOpts {
    /// `mat`, `rdfid`, `glam`, and the NJOY default for each other option
    /// (infinite dilution, no thermal data).
    pub fn new(mat: i32, rdfid: f64, glam: &[f64]) -> WimsrOpts {
        WimsrOpts {
            iprint: 0,
            iverw: 4,
            groups: None,
            mat,
            rdfid,
            burnup: WimsrBurnup::Empty,
            ntemp: 0,
            nsigz: 0,
            sgref: 1e10,
            ires: 0,
            sigp: 0.0,
            mti: 0,
            mtc: 0,
            ip1opt: 1,
            inorf: 0,
            isof: 0,
            ifprod: 0,
            glam: glam.to_vec(),
            p1flx: Vec::new(),
        }
    }
}

/// One material of a library for the reactor codes WIMS-D and WIMS-E, from a
/// GROUPR tape (unit 20). The output is a text tape (unit 21).
pub fn wimsr(gendf: &Tape, o: &WimsrOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    let (ngnd, nrg) = o.groups.map_or((69, 13), |g| (g.ngnd, g.nrg));
    assert!(o.glam.len() as i32 == nrg, "wimsr: one lambda for each resonance group ({})", nrg);
    assert!(o.p1flx.len() as i32 <= ngnd, "wimsr: more currents than groups ({})", ngnd);
    let mut cards = ints(&[unit(20, gendf.mode), 21]);
    cards.push_str(&ints(&[o.iprint, o.iverw, if o.groups.is_some() { 9 } else { 0 }]));
    if let Some(g) = o.groups {
        cards.push_str(&ints(&[g.ngnd, g.nfg, g.nrg, g.igref.unwrap_or(0)]));
    }
    let iburn = match o.burnup {
        WimsrBurnup::Empty => 0,
        WimsrBurnup::Suppress => -1,
        WimsrBurnup::Data { .. } => 1,
    };
    cards.push_str(&format!("{} 0 {} {}/\n", o.mat, real(o.rdfid), iburn));
    cards.push_str(&format!("{} {} {} {} {} ", o.ntemp, o.nsigz, real(o.sgref), o.ires, real(o.sigp)));
    cards.push_str(&ints(&[o.mti, o.mtc, o.ip1opt, o.inorf, o.isof, o.ifprod, o.p1flx.len() as i32]));
    if let WimsrBurnup::Data { efiss, capture, decay, fission } = &o.burnup {
        cards.push_str(&format!("{} {}/\n", fission.len() + 2, real(*efiss)));
        for (id, x) in [capture, decay].into_iter().chain(fission) {
            cards.push_str(&format!("{} {}/\n", id, real(*x)));
        }
    }
    cards.push_str(&reals(&o.glam));
    if !o.p1flx.is_empty() {
        cards.push_str(&reals(&o.p1flx));
    }
    run("wimsr", &cards, &[gendf], 21, opts)
}

// ---------------------------------------------------------------------------
// ccccr

/// An isotope of [`ccccr`] (the NJOY input card 5). The four names have
/// 6 characters.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct CcccrIsotope {
    /// The label of the isotope (`hisnm`).
    pub name: String,
    /// The absolute label of the isotope (`habsid`).
    pub absolute: String,
    /// The source of the data, for example `endfb8` (`hident`).
    pub source: String,
    /// The identification of the isotope in the source (`hmat`).
    pub id: String,
    /// The MAT number.
    pub mat: i32,
    /// The average potential scattering cross section, for BRKOXS.
    pub xspo: f64,
}

/// The fission spectrum in ISOTXS (`ichix`, and the CISOTX cards 2 and 3).
#[derive(Clone, Debug, Default, PartialEq)]
pub enum CcccrChi {
    /// A vector, with the flux of the GENDF tape (-1).
    #[default]
    Flux,
    /// No spectrum from the fission matrix (0).
    None,
    /// A vector, with this flux: one number for each group (1).
    InputFlux(Vec<f64>),
    /// A matrix: for each group, the number (from 1) of its spectrum. The
    /// number of spectra is the largest number, and it must be 2 or more.
    Matrix(Vec<i32>),
}

/// The data of one isotope for ISOTXS (the CISOTX card 4).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct CcccrIsotopeData {
    /// The class of the isotope.
    pub kbr: i32,
    /// The gram atomic weight.
    pub amass: f64,
    /// The thermal energy for each fission, in J.
    pub efiss: f64,
    /// The thermal energy for each capture, in J.
    pub ecapt: f64,
    /// The temperature, in K.
    pub temp: f64,
    /// The average effective potential scattering cross section.
    pub sigpot: f64,
    /// The density of the isotope in the mixture.
    pub adens: f64,
}

/// The ISOTXS file of [`ccccr`] (the CISOTX cards).
#[derive(Clone, Debug, PartialEq)]
pub struct CcccrIsotxs {
    /// The number of blocks of the scattering matrix (`nsblok`): 1. (With the
    /// other permitted value, the number of groups, NJOY2016 usually stops.)
    pub nsblok: i32,
    /// The maximum number of upscatter groups.
    pub maxup: i32,
    /// The maximum number of downscatter groups.
    pub maxdn: i32,
    /// The fission spectrum.
    pub chi: CcccrChi,
    /// The data of each isotope, in the order of `CcccrOpts::isotopes`.
    pub data: Vec<CcccrIsotopeData>,
}

/// Temperatures or sigma zeros for [`CcccrBrkoxs`].
#[derive(Clone, Debug, PartialEq)]
pub enum CcccrValues {
    /// The first n values on the tape.
    First(i32),
    /// These values.
    List(Vec<f64>),
}

/// The BRKOXS file of [`ccccr`] (the CBRKXS cards).
#[derive(Clone, Debug, PartialEq)]
pub struct CcccrBrkoxs {
    /// The temperatures (at most 20).
    pub temperatures: CcccrValues,
    /// The sigma zeros (at most 20).
    pub sigma_zeros: CcccrValues,
}

/// Options for [`ccccr`] (the NJOY input cards 2 to 5, and the cards of each
/// file). There is no `new`: give the fields that you need with
/// `..Default::default()`.
#[derive(Clone, Debug)]
pub struct CcccrOpts {
    /// Also print the files in the listing.
    pub print: bool,
    /// The file version number.
    pub version: i32,
    /// The user identification (12 characters).
    pub user: String,
    /// The identification of the set (72 characters).
    pub title: String,
    /// The number of neutron groups.
    pub ngroup: i32,
    /// The maximum Legendre order.
    pub maxord: i32,
    /// The blocks of the matrices: 1 by reaction, 2 by Legendre order.
    pub ifopt: i32,
    /// The isotopes (at most 200).
    pub isotopes: Vec<CcccrIsotope>,
    /// The ISOTXS file, if wanted.
    pub isotxs: Option<CcccrIsotxs>,
    /// The BRKOXS file, if wanted.
    pub brkoxs: Option<CcccrBrkoxs>,
    /// Write the DLAYXS file.
    pub dlayxs: bool,
}

impl Default for CcccrOpts {
    fn default() -> CcccrOpts {
        CcccrOpts {
            print: false,
            version: 0,
            user: String::new(),
            title: String::new(),
            ngroup: 0,
            maxord: 0,
            ifopt: 1,
            isotopes: Vec::new(),
            isotxs: None,
            brkoxs: None,
            dlayxs: false,
        }
    }
}

impl CcccrOpts {
    /// Check the options that [`ccccr`] does not accept.
    pub fn check(&self) -> Result<(), String> {
        if !(1..=200).contains(&self.isotopes.len()) {
            return Err("1 to 200 isotopes".into());
        }
        if self.ngroup < 1 {
            return Err("the number of groups must be 1 or more".into());
        }
        if self.isotxs.is_none() && self.brkoxs.is_none() && !self.dlayxs {
            return Err("no output file".into());
        }
        if let Some(x) = &self.isotxs {
            if x.data.len() != self.isotopes.len() {
                return Err("isotxs needs the data of each isotope".into());
            }
            if x.nsblok < 1 {
                return Err("the number of blocks must be 1 or more".into());
            }
            let n = match &x.chi {
                CcccrChi::InputFlux(v) => v.len(),
                CcccrChi::Matrix(v) => {
                    if v.iter().any(|&k| k < 1) || v.iter().all(|&k| k < 2) {
                        return Err("the spectrum numbers must be 1 or more, with 2 or more spectra".into());
                    }
                    v.len()
                }
                CcccrChi::Flux | CcccrChi::None => self.ngroup as usize,
            };
            if n != self.ngroup as usize {
                return Err("the fission spectrum needs one number for each group".into());
            }
        }
        if let Some(b) = &self.brkoxs {
            for v in [&b.temperatures, &b.sigma_zeros] {
                let n = match v {
                    CcccrValues::First(n) => *n,
                    CcccrValues::List(v) => v.len() as i32,
                };
                if !(1..=20).contains(&n) {
                    return Err("brkoxs has 1 to 20 temperatures and 1 to 20 sigma zeros".into());
                }
            }
        }
        Ok(())
    }
}

/// The result of [`ccccr`]: the binary files that were asked for.
#[derive(Clone, Debug)]
pub struct CcccrOutput {
    /// Cross sections and matrices.
    pub isotxs: Option<Tape>,
    /// Self-shielding factors.
    pub brkoxs: Option<Tape>,
    /// Delayed neutron data. It is empty if no isotope has these data.
    pub dlayxs: Option<Tape>,
    /// The listing, without the banner.
    pub listing: Vec<u8>,
    /// The terminal output.
    pub terminal: Vec<u8>,
}

/// CCCC-IV standard interface files (ISOTXS, BRKOXS, DLAYXS) from a GROUPR
/// tape (unit 20). The output is on units 21, 22 and 23. Panics if
/// [`CcccrOpts::check`] gives an error.
pub fn ccccr(gendf: &Tape, o: &CcccrOpts, opts: &Options) -> Result<CcccrOutput, NjoyError> {
    if let Err(m) = o.check() {
        panic!("ccccr: {}", m);
    }
    let on = |wanted: bool, unit: i32| if wanted { unit } else { 0 };
    let units = [on(o.isotxs.is_some(), 21), on(o.brkoxs.is_some(), 22), on(o.dlayxs, 23)];
    let mut cards = ints(&[unit(20, gendf.mode), units[0], units[1], units[2]]);
    cards.push_str(&format!("{} {} {}/\n", i32::from(o.print), o.version, quoted(&o.user)));
    cards.push_str(&format!("{}/\n", quoted(&o.title)));
    cards.push_str(&ints(&[o.ngroup, 0, o.isotopes.len() as i32, o.maxord, o.ifopt]));
    for i in &o.isotopes {
        let names: Vec<String> = [&i.name, &i.absolute, &i.source, &i.id].into_iter().map(|s| quoted(s)).collect();
        cards.push_str(&format!("{} {} {}/\n", names.join(" "), i.mat, real(i.xspo)));
    }
    if let Some(x) = &o.isotxs {
        let (ichix, spec) = match &x.chi {
            CcccrChi::Flux => (-1, String::new()),
            CcccrChi::None => (0, String::new()),
            CcccrChi::InputFlux(v) => (1, reals(v)),
            CcccrChi::Matrix(v) => (v.iter().copied().max().unwrap_or(0), ints(v)),
        };
        cards.push_str(&ints(&[x.nsblok, x.maxup, x.maxdn, ichix]));
        cards.push_str(&spec);
        for d in &x.data {
            cards.push_str(&format!("{} ", d.kbr));
            cards.push_str(&reals(&[d.amass, d.efiss, d.ecapt, d.temp, d.sigpot, d.adens]));
        }
    }
    if let Some(b) = &o.brkoxs {
        let all = [&b.temperatures, &b.sigma_zeros];
        cards.push_str(&ints(&all.map(|v| match v {
            CcccrValues::First(n) => -n,
            CcccrValues::List(v) => v.len() as i32,
        })));
        for v in all {
            if let CcccrValues::List(v) = v {
                cards.push_str(&reals(v));
            }
        }
    }
    let mut r = run_units("ccccr", &cards, &[(20, gendf)], opts)?;
    let [isotxs, brkoxs, dlayxs] = units.map(|u| if u == 0 { None } else { Some(take(&mut r, -u)) });
    Ok(CcccrOutput { isotxs, brkoxs, dlayxs, listing: r.listing, terminal: r.terminal })
}

// ---------------------------------------------------------------------------
// powr

/// A material of the fast library of [`powr`] (lib 1; NJOY cards 3 to 5).
#[derive(Clone, Debug)]
pub struct PowrFast {
    /// The material.
    pub mat: i32,
    /// The reference temperature in K (NJOY default 300).
    pub rtemp: f64,
    /// The f-factor option: 0 no, 1 yes (NJOY default 1).
    pub iff: i32,
    /// The maximum number of sigma zeros (0: all, the NJOY default).
    pub nsgz: i32,
    /// The index of the reference sigma zero (NJOY default 1).
    pub izref: i32,
    /// The name of the nuclide (12 characters).
    pub name: String,
    /// The name of the fission spectrum (40 characters).
    pub fission_spectrum: String,
}

impl Default for PowrFast {
    fn default() -> PowrFast {
        PowrFast {
            mat: 0,
            rtemp: 300.0,
            iff: 1,
            nsgz: 0,
            izref: 1,
            name: String::new(),
            fission_spectrum: String::new(),
        }
    }
}

/// A material of the thermal library of [`powr`] (lib 2; NJOY cards 3 to
/// 5).
#[derive(Clone, Debug)]
pub struct PowrThermal {
    /// The material.
    pub mat: i32,
    /// The temperature identifier (NJOY default 300).
    pub idtemp: i32,
    /// The isotope name (12 characters).
    pub name: String,
    /// The transport correction option: 0 no, 1 yes.
    pub itrc: i32,
    /// The thermal inelastic MT.
    pub mti: i32,
    /// The thermal elastic MT.
    pub mtc: i32,
    /// Up to 8 values: xi, alpha, mubar, nu, kappa fission, kappa capture,
    /// lambda, sigma s (the values that are not given are 0).
    pub values: Vec<f64>,
}

impl Default for PowrThermal {
    fn default() -> PowrThermal {
        PowrThermal { mat: 0, idtemp: 300, name: String::new(), itrc: 0, mti: 0, mtc: 0, values: Vec::new() }
    }
}

/// The library that [`powr`] makes.
#[derive(Clone, Debug)]
pub enum PowrLib {
    /// lib 1: the EPRI-CELL fast library (GAMTAP input).
    Fast(Vec<PowrFast>),
    /// lib 2: the EPRI-CELL thermal library (LIBRAR input).
    Thermal(Vec<PowrThermal>),
    /// lib 3: the EPRI-CPM library (CLIB input). The cards after card 2,
    /// as in a deck: which cards follow depends on the values on the cards
    /// and on the data on the GENDF tape.
    Cpm(String),
}

/// Options for [`powr`].
#[derive(Clone, Debug)]
pub struct PowrOpts {
    /// The library and its input.
    pub lib: PowrLib,
    /// The print option: 0 min, 1 max.
    pub iprint: i32,
    /// The group collapse option: 0 yes, 1 no.
    pub iclaps: i32,
}

/// Input for the EPRI-CELL and EPRI-CPM codes from the GENDF tape (unit
/// 20); the output tape is on unit 21 (text).
pub fn powr(gendf: &Tape, o: &PowrOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    let lib = match &o.lib {
        PowrLib::Fast(_) => 1,
        PowrLib::Thermal(_) => 2,
        PowrLib::Cpm(_) => 3,
    };
    let mut cards = ints(&[unit(20, gendf.mode), 21]);
    cards.push_str(&ints(&[lib, o.iprint, o.iclaps]));
    match &o.lib {
        PowrLib::Fast(mats) => {
            assert!(mats.iter().all(|m| m.mat > 0), "powr: a material must be positive");
            for m in mats {
                cards.push_str(&card(&[int(m.mat), Some(real(m.rtemp)), int(m.iff), int(m.nsgz), int(m.izref)]));
                cards.push_str(&format!("{}/\n{}/\n", quoted(&m.name), quoted(&m.fission_spectrum)));
            }
            cards.push_str("0/\n");
        }
        PowrLib::Thermal(mats) => {
            assert!(mats.iter().all(|m| m.mat != 0), "powr: a material must not be 0");
            assert!(mats.iter().all(|m| m.values.len() <= 8), "powr: more than 8 values");
            for m in mats {
                cards.push_str(&format!("{} {} {}/\n", m.mat, m.idtemp, quoted(&m.name)));
                cards.push_str(&ints(&[m.itrc, m.mti, m.mtc]));
                cards.push_str(&reals(&m.values));
            }
            cards.push_str("0/\n");
        }
        PowrLib::Cpm(c) => {
            cards.push_str(c);
            if !c.is_empty() && !c.ends_with('\n') {
                cards.push('\n');
            }
        }
    }
    run("powr", &cards, &[gendf], 21, opts)
}

// ---------------------------------------------------------------------------
// errorr

/// Options for [`errorr`] (the NJOY input cards 2, 3, 7 to 10, 12 and 13,
/// for ENDF-5 and ENDF-6 data). The defaults are the NJOY defaults; give the
/// fields that you need with `..Default::default()`. The ratio-to-standard
/// tape (`nstan`, card 11), the ENDF-IV cards 4 to 6 and the `999` option
/// are not supported.
#[derive(Clone, Debug)]
pub struct ErrorrOpts {
    /// The material to process.
    pub mat: i32,
    /// The neutron group structure option (as in groupr; 1:
    /// `neutron_groups`; -1: `neutron_groups` with the ENDF covariance grid
    /// added). NJOY default 1.
    pub ign: i32,
    /// The weight function option (1: `weight` as a TAB1 record, 4:
    /// `weight` is `eb tb ec tc`, 2, 3 and 5 to 12: built in). NJOY default
    /// 6.
    pub iwt: i32,
    /// The print option: 0 min, 1 max (NJOY default 1).
    pub iprint: i32,
    /// The covariance form: 0 absolute, 1 relative (NJOY default 1).
    pub irelco: i32,
    /// The print option for the group averages: 0 min, 1 max (NJOY default
    /// 0).
    pub mprint: i32,
    /// The temperature in K (NJOY default 300). With a GENDF tape, it must
    /// be one of the temperatures on the tape.
    pub tempin: f64,
    /// 0: the MTs from the data; 1: the MTs in `mts` (and the derived cross
    /// sections in `ek` and `akxy`); 2: the MTs from the data and the
    /// cross-material reactions in `cross_material` (NJOY default 0).
    pub iread: i32,
    /// The covariance file: 31, 33, 34, 35 or 40; -33 and 333 are the fast
    /// test options (NJOY default 33). MF32 data are added for 33.
    pub mfcov: i32,
    /// The resonance-parameter method: 0 area sensitivity, 1 1% sensitivity
    /// (NJOY default 1).
    pub irespr: i32,
    /// The Legendre order of MT for mfcov 34 (NJOY default 1).
    pub legord: i32,
    /// mfcov 34: the Legendre order of MT1 (NJOY default 1); mfcov 35: the
    /// subsection to process (NJOY default: the one that holds `efmean`).
    pub ifissp: Option<i32>,
    /// mfcov 35: the incident energy in eV (NJOY default 2e6).
    pub efmean: Option<f64>,
    /// mfcov 33: the scattering-radius uncertainty as a fraction, in place
    /// of the data on the tape (NJOY default 0: use the data).
    pub dap: Option<f64>,
    /// iread 1: the MTs to process.
    pub mts: Vec<i32>,
    /// iread 1: the `nek+1` bounds in eV of the derived cross section
    /// energy ranges (empty: all cross sections are independent).
    pub ek: Vec<f64>,
    /// iread 1: the derived cross section coefficients, `nmt` values on
    /// each row, `nmt` rows for each energy range.
    pub akxy: Vec<Vec<f64>>,
    /// iread 2: the (material, MT) pairs to add.
    pub cross_material: Vec<(i32, i32)>,
    /// The neutron group bounds in eV, for `ign` 1 and -1.
    pub neutron_groups: Vec<f64>,
    /// The weight function values, for `iwt` 1 and 4.
    pub weight: Vec<f64>,
    /// The mode of the output covariance tape.
    pub output: Mode,
}

impl Default for ErrorrOpts {
    fn default() -> ErrorrOpts {
        ErrorrOpts {
            mat: 0,
            ign: 1,
            iwt: 6,
            iprint: 1,
            irelco: 1,
            mprint: 0,
            tempin: 300.0,
            iread: 0,
            mfcov: 33,
            irespr: 1,
            legord: 1,
            ifissp: None,
            efmean: None,
            dap: None,
            mts: Vec::new(),
            ek: Vec::new(),
            akxy: Vec::new(),
            cross_material: Vec::new(),
            neutron_groups: Vec::new(),
            weight: Vec::new(),
            output: Mode::Binary,
        }
    }
}

impl ErrorrOpts {
    /// Check the options and the tapes; the error is the message.
    pub fn check(&self, t: &ErrorrTapes<'_>) -> Result<(), String> {
        let o = self;
        let need = |ok: bool, m: &str| if ok { Ok(()) } else { Err(m.to_string()) };
        need(o.mat > 0, "the material must be positive")?;
        need(t.pendf.is_some() || t.gendf.is_some(), "a PENDF or a GENDF tape is needed")?;
        need(
            t.gendf.is_some() || !(matches!(o.mfcov, 31 | 35 | 40) || o.iread == 2),
            "a GENDF tape is needed for mfcov 31, 35 and 40, and for iread 2",
        )?;
        need(
            t.covariances.is_none_or(|c| c.mode == o.output),
            "the covariance input tape must have the mode of the output tape",
        )?;
        need((0..=2).contains(&o.iread), "iread must be 0, 1 or 2")?;
        need((1..=12).contains(&o.iwt), "iwt must be 1 to 12")?;
        need(o.ign.abs() != 1 || o.neutron_groups.len() >= 2, "ign 1 and -1 need the group bounds")?;
        need(o.iwt != 4 || o.weight.len() == 4, "iwt 4 needs 4 weight values")?;
        need(o.iwt != 1 || !o.weight.is_empty(), "iwt 1 needs the weight function")?;
        if o.iread == 1 {
            let nmt = o.mts.len();
            need(nmt > 0, "iread 1 needs the MTs")?;
            need(o.ek.len() != 1, "ek needs at least 2 bounds")?;
            let nek = o.ek.len().saturating_sub(1);
            need(
                o.akxy.len() == nek * nmt && o.akxy.iter().all(|r| r.len() == nmt),
                "akxy needs nmt rows of nmt values for each energy range",
            )?;
        }
        need(o.cross_material.iter().all(|p| p.0 != 0), "a cross-material reaction needs a material")
    }
}

/// The input tapes of [`errorr`]. `pendf` or `gendf` must be given.
#[derive(Clone, Copy, Debug)]
pub struct ErrorrTapes<'a> {
    /// The ENDF tape (unit 20).
    pub endf: &'a Tape,
    /// The PENDF tape (unit 21): ERRORR computes the group cross sections.
    pub pendf: Option<&'a Tape>,
    /// The GENDF tape (unit 22): ERRORR reads the group cross sections.
    /// Needed for mfcov 31, 35 and 40, and for iread 2.
    pub gendf: Option<&'a Tape>,
    /// An earlier ERRORR output tape (unit 23): its covariances are added.
    /// It must have the mode of the output tape.
    pub covariances: Option<&'a Tape>,
}

/// Multigroup covariances from the ENDF covariance data of one material;
/// the output covariance tape is on unit 24.
pub fn errorr(t: &ErrorrTapes<'_>, o: &ErrorrOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    if let Err(m) = o.check(t) {
        panic!("errorr: {}", m);
    }
    let out = unit(24, o.output);
    let mut inputs: Vec<(i32, &Tape)> = vec![(20, t.endf)];
    let mut units = [0; 3];
    for (k, (n, tape)) in [(21, t.pendf), (22, t.gendf), (23, t.covariances)].into_iter().enumerate() {
        if let Some(tape) = tape {
            units[k] = unit(n, tape.mode);
            inputs.push((n, tape));
        }
    }
    let mut cards = ints(&[unit(20, t.endf.mode), units[0], units[1], out, units[2]]);
    cards.push_str(&ints(&[o.mat, o.ign, o.iwt, o.iprint, o.irelco]));
    cards.push_str(&card(&[int(o.mprint), Some(real(o.tempin))]));
    cards.push_str(&card(&[
        int(o.iread),
        int(o.mfcov),
        int(o.irespr),
        int(o.legord),
        o.ifissp.map(|i| i.to_string()),
        opt_real(o.efmean),
        opt_real(o.dap),
    ]));
    if o.iread == 1 {
        cards.push_str(&ints(&[o.mts.len() as i32, o.ek.len().saturating_sub(1) as i32]));
        cards.push_str(&ints(&o.mts));
        if !o.ek.is_empty() {
            cards.push_str(&reals(&o.ek));
            for row in &o.akxy {
                cards.push_str(&reals(row));
            }
        }
    }
    if o.iread == 2 {
        for &(mat1, mt1) in &o.cross_material {
            cards.push_str(&ints(&[mat1, mt1]));
        }
        cards.push_str("0/\n");
    }
    if o.ign.abs() == 1 {
        cards.push_str(&format!("{}/\n", o.neutron_groups.len() as i32 - 1));
        cards.push_str(&reals(&o.neutron_groups));
    }
    if o.iwt == 1 || o.iwt == 4 {
        cards.push_str(&reals(&o.weight));
    }
    let mut r = run_units("errorr", &cards, &inputs, opts)?;
    let tape = take(&mut r, out);
    Ok(TapeOutput { tape, listing: r.listing, terminal: r.terminal })
}

// ---------------------------------------------------------------------------
// covr

/// The library option of [`covr`] (the NJOY input cards 2b, 3b and 3c).
#[derive(Clone, Debug)]
pub struct CovrLibrary {
    /// The output matrices: 3 covariances, 4 correlations (NJOY default 3).
    pub matype: i32,
    /// The library identification (up to 6 characters).
    pub hlibid: String,
    /// The library description (up to 21 characters).
    pub hdescr: String,
}

/// Options for [`covr`] (the NJOY input cards 2 to 4). The defaults are the
/// NJOY defaults; give the fields that you need with `..Default::default()`.
/// With `library`, COVR writes a covariance library (BOXER format) and the
/// plot fields are not used; else it makes plots.
#[derive(Clone, Debug)]
pub struct CovrOpts {
    /// The cases (card 4): (mat, mt, mat1, mt1). mt, mat1 and mt1 of 0 mean
    /// all MTs of `mat` with mat1 = mat; negative values leave out MTs (see
    /// the NJOY manual). 1 to 100 cases.
    pub cases: Vec<(i32, i32, i32, i32)>,
    /// The library option; `None` is the plot option.
    pub library: Option<CovrLibrary>,
    /// Plot option: write the plot tape (for VIEWR, `CovrOutput::plot`).
    pub plot: bool,
    /// Plot option: 0 monochrome (cross hatching), 1 color, 2 color with
    /// the levels in `levels` (NJOY default 0).
    pub icolor: i32,
    /// Plot option, `icolor` 2: the upper bounds of the correlation
    /// intervals (1 to 9 values that increase; the last one should be 1).
    pub levels: Vec<f64>,
    /// Plot option: the lowest energy of interest in eV (NJOY default 0).
    pub epmin: f64,
    /// Plot option: the covariances on the input tape: 0 absolute, 1
    /// relative (NJOY default 1).
    pub irelco: i32,
    /// Plot option: the legend: -1 the first subcase only, 0 all, 1 none
    /// (NJOY default 0).
    pub noleg: i32,
    /// Plot option: the first figure number (0: no figure numbers; NJOY
    /// default 1).
    pub nstart: i32,
    /// Plot option: the number of subdivisions of each shade (NJOY default
    /// 1).
    pub ndiv: i32,
}

impl Default for CovrOpts {
    fn default() -> CovrOpts {
        CovrOpts {
            cases: Vec::new(),
            library: None,
            plot: true,
            icolor: 0,
            levels: Vec::new(),
            epmin: 0.0,
            irelco: 1,
            noleg: 0,
            nstart: 1,
            ndiv: 1,
        }
    }
}

impl CovrOpts {
    /// Check the options; the error is the message.
    pub fn check(&self) -> Result<(), String> {
        let o = self;
        let need = |ok: bool, m: &str| if ok { Ok(()) } else { Err(m.to_string()) };
        need((1..=100).contains(&o.cases.len()), "1 to 100 cases are needed")?;
        need(o.cases.iter().all(|c| c.0 > 0), "the material of a case must be positive")?;
        if let Some(l) = &o.library {
            need(l.matype == 3 || l.matype == 4, "matype must be 3 or 4")?;
            need(l.hlibid.len() <= 6, "hlibid has up to 6 characters (bytes)")?;
            return need(l.hdescr.len() <= 21, "hdescr has up to 21 characters (bytes)");
        }
        need((0..=2).contains(&o.icolor), "icolor must be 0, 1 or 2")?;
        need(o.icolor != 2 || (1..=9).contains(&o.levels.len()), "icolor 2 needs 1 to 9 levels")?;
        need(o.levels.windows(2).all(|w| w[1] > w[0]), "the levels must increase")?;
        need(o.irelco == 0 || o.irelco == 1, "irelco must be 0 or 1")?;
        need((-1..=1).contains(&o.noleg), "noleg must be -1, 0 or 1")?;
        need(o.nstart >= 0, "nstart must not be negative")?;
        need(o.ndiv >= 0, "ndiv must not be negative")
    }
}

/// The result of [`covr`].
#[derive(Clone, Debug)]
pub struct CovrOutput {
    /// The covariance library (text), with the library option.
    pub library: Option<Tape>,
    /// The plot tape (text, for VIEWR), with the plot option and
    /// `CovrOpts::plot`.
    pub plot: Option<Tape>,
    /// The listing, without the banner.
    pub listing: Vec<u8>,
    /// The terminal output.
    pub terminal: Vec<u8>,
}

/// Plots of the covariances on an ERRORR output tape (unit 20), or a
/// covariance library. The library is on unit 21, the plot tape on unit 22.
pub fn covr(covariances: &Tape, o: &CovrOpts, opts: &Options) -> Result<CovrOutput, NjoyError> {
    if let Err(m) = o.check() {
        panic!("covr: {}", m);
    }
    let nin = unit(20, covariances.mode);
    let mut cards = String::new();
    let nplot = if o.library.is_none() && o.plot { 22 } else { 0 };
    match &o.library {
        Some(l) => {
            cards.push_str(&ints(&[nin, 21]));
            cards.push_str(&ints(&[l.matype, o.cases.len() as i32]));
            cards.push_str(&format!("{}/\n{}/\n", quoted(&l.hlibid), quoted(&l.hdescr)));
        }
        None => {
            cards.push_str(&ints(&[nin, 0, nplot]));
            cards.push_str(&ints(&[o.icolor]));
            if o.icolor == 2 {
                let v: Vec<String> =
                    std::iter::once(o.levels.len().to_string()).chain(o.levels.iter().map(|&x| real(x))).collect();
                cards.push_str(&format!("{}/\n", v.join(" ")));
            }
            cards.push_str(&format!("{}/\n", real(o.epmin)));
            cards.push_str(&ints(&[o.irelco, o.cases.len() as i32, o.noleg, o.nstart, o.ndiv]));
        }
    }
    for &(mat, mt, mat1, mt1) in &o.cases {
        cards.push_str(&ints(&[mat, mt, mat1, mt1]));
    }
    let mut r = run_units("covr", &cards, &[(20, covariances)], opts)?;
    let library = if o.library.is_some() { Some(take(&mut r, 21)) } else { None };
    let plot = if nplot != 0 { Some(take(&mut r, nplot)) } else { None };
    Ok(CovrOutput { library, plot, listing: r.listing, terminal: r.terminal })
}

// ---------------------------------------------------------------------------
// plotr

/// The page options of [`plotr`] (card 1). `None` is the NJOY default.
#[derive(Clone, Debug, Default)]
pub struct PlotrPage {
    /// Page orientation: 0 portrait, 1 landscape (NJOY default 1).
    pub lori: Option<i32>,
    /// Character style: 1 roman, 2 swiss (NJOY default 2).
    pub istyle: Option<i32>,
    /// Character size: positive in page units, negative as a fraction of
    /// the plot size (NJOY default 0.30).
    pub size: Option<f64>,
    /// Page color, 0 (white) to 7 (NJOY default 0).
    pub ipcol: Option<i32>,
}

/// A new set of axes (the NJOY input cards 3 to 7a). `None` is the NJOY
/// default; an empty text is a blank card.
#[derive(Clone, Debug, Default)]
pub struct PlotrAxes {
    /// The first title line (up to 60 characters).
    pub title1: String,
    /// The second title line (up to 60 characters). For an automatic plot
    /// (`mt` 0), PLOTR writes the MT and the reaction name here.
    pub title2: String,
    /// Axis types: 1 linear-linear, 2 linear x and log y, 3 log x and
    /// linear y, 4 log-log; negative for a 3D plot (NJOY default 4).
    pub itype: Option<i32>,
    /// Alternate y axis or z axis: 0 none, 1 linear, 2 log (NJOY default 0).
    pub jtype: Option<i32>,
    /// 0 no grid or tick marks, 1 grid lines, 2 tick marks outside, 3 tick
    /// marks inside (NJOY default 2).
    pub igrid: Option<i32>,
    /// 0 no legend, 1 a legend block at (`xtag`, `ytag`), 2 a tag on each
    /// curve (NJOY default 0).
    pub ileg: Option<i32>,
    /// Upper left corner of the legend block (default: upper left corner
    /// of the plot).
    pub xtag: Option<f64>,
    /// See `xtag`.
    pub ytag: Option<f64>,
    /// x axis (low, high, step); `None` for automatic scales. The step is
    /// not used for a log axis.
    pub x: Option<[f64; 3]>,
    /// x axis label (empty: the NJOY default).
    pub xlabel: String,
    /// y axis (low, high, step); `None` for automatic scales.
    pub y: Option<[f64; 3]>,
    /// y axis label.
    pub ylabel: String,
    /// Alternate y axis or z axis (low, high, step), with `jtype` 1 or 2;
    /// `None` for automatic scales.
    pub r: Option<[f64; 3]>,
    /// Alternate y axis or z axis label, with `jtype` 1 or 2.
    pub rlabel: String,
}

/// The data of a curve on an input tape (the NJOY input card 8).
#[derive(Clone, Debug)]
pub struct PlotrTapeData {
    /// 1 for a GENDF tape; else the ENDF format version of the tape (4, 5
    /// or 6) for ENDF and PENDF tapes.
    pub iverf: i32,
    /// The input tape: an index into the `tapes` of [`plotr`].
    pub tape: usize,
    /// Material.
    pub mat: i32,
    /// File (MF).
    pub mf: i32,
    /// Section (MT); 0 loops over all sections of `mf` (an automatic plot).
    pub mt: i32,
    /// Temperature in K (NJOY default 0).
    pub temperature: Option<f64>,
    /// `nth`, `ntp` and `nkh`: their meaning depends on the file (see the
    /// NJOY manual). For example, `ntp` 2 or 3 on ENDF MF3 data makes a
    /// percent difference or ratio plot with `second`. NJOY default 1.
    pub nth: Option<i32>,
    /// See `nth`.
    pub ntp: Option<i32>,
    /// See `nth`.
    pub nkh: Option<i32>,
}

impl PlotrTapeData {
    /// The data of `mat`, `mf`, `mt` on tape `tape` with the NJOY defaults.
    pub fn new(iverf: i32, tape: usize, mat: i32, mf: i32, mt: i32) -> PlotrTapeData {
        PlotrTapeData { iverf, tape, mat, mf, mt, temperature: None, nth: None, ntp: None, nkh: None }
    }

    /// A second curve is needed: a percent difference or ratio plot.
    fn needs_second(&self) -> bool {
        let ntp = self.ntp.unwrap_or(1);
        (self.iverf > 1 && self.mf == 3 && ntp > 1) || (self.iverf == 1 && ntp.abs() > 20)
    }
}

/// The data of a curve.
#[derive(Clone, Debug)]
pub enum PlotrData {
    /// Data on an input tape (card 8). `second` is the second curve of a
    /// percent difference or ratio plot (card 8a), on another tape.
    Tape { data: PlotrTapeData, second: Option<PlotrTapeData> },
    /// Data given here (cards 12 and 13): x, y, lower and upper y error,
    /// left and right x error (an error of 0: no error bar; an upper or
    /// right error of 0 is the same as the lower or left one).
    Points(Vec<[f64; 6]>),
}

/// One curve (the NJOY input cards 2 to 13). `None` is the NJOY default.
#[derive(Clone, Debug)]
pub struct PlotrCurve {
    /// 1 new axes on a new page, -1 new axes on the same page, n the nth
    /// curve on the axes, -n a new set of curves on the alternate y axis.
    pub iplot: i32,
    /// Window color, 0 (white) to 7.
    pub iwcol: Option<i32>,
    /// Factor for the x values (NJOY default 1).
    pub factx: Option<f64>,
    /// Factor for the y values (NJOY default 1).
    pub facty: Option<f64>,
    /// The window: lower left corner (x, y), width, height and rotation
    /// (default: one plot on the page).
    pub window: Option<[f64; 5]>,
    /// The new axes, with `iplot` 1 or -1 only.
    pub axes: Option<PlotrAxes>,
    /// The data.
    pub data: PlotrData,
    /// 2D curve: symbol and connection option (card 9; NJOY default 0).
    pub icon: Option<i32>,
    /// 2D curve: symbol number (NJOY default 0).
    pub isym: Option<i32>,
    /// 2D curve: line type, 0 solid to 4 dots (NJOY default 0).
    pub idash: Option<i32>,
    /// 2D curve: color, 0 (black) to 7 (NJOY default 0).
    pub iccol: Option<i32>,
    /// 2D curve: line thickness (NJOY default 1).
    pub ithick: Option<i32>,
    /// 2D curve: shade pattern (NJOY default 0).
    pub ishade: Option<i32>,
    /// 2D curve: the legend or tag text, when the axes have `ileg` 1 or 2
    /// (card 10; default blank).
    pub legend: String,
    /// 2D curve: tag position and vector point (x, y, x of the vector
    /// point), when the axes have `ileg` 2 (card 10a).
    pub tag: Option<[f64; 3]>,
    /// 3D plot: view point (x, y, z) and work box sides (x, y, z) (card
    /// 11; NJOY default 15, -15, 15, 2.5, 6.5, 2.5).
    pub view: Option<[f64; 6]>,
}

impl PlotrCurve {
    /// A curve with the NJOY defaults.
    pub fn new(iplot: i32, data: PlotrData) -> PlotrCurve {
        PlotrCurve {
            iplot,
            iwcol: None,
            factx: None,
            facty: None,
            window: None,
            axes: None,
            data,
            icon: None,
            isym: None,
            idash: None,
            iccol: None,
            ithick: None,
            ishade: None,
            legend: String::new(),
            tag: None,
            view: None,
        }
    }
}

/// Options for [`plotr`]: the page and the curves.
#[derive(Clone, Debug, Default)]
pub struct PlotrOpts {
    /// Page options (card 1).
    pub page: PlotrPage,
    /// The curves, in order. The first one makes new axes.
    pub curves: Vec<PlotrCurve>,
}

impl PlotrOpts {
    /// Check the options for `ntapes` input tapes; the error is the
    /// message. Inputs where NJOY2016 reads memory that is not set, or
    /// does not stop, are refused: points as the first curve or after an
    /// automatic curve, and the two curves of a percent difference or ratio
    /// plot on one tape. Not checked (see `docs/PLOTR_PLAN.md`): a 3D plot
    /// of an isotropic MF4 section, and a 3D GENDF plot of a matrix that is
    /// not on the tape.
    pub fn check(&self, ntapes: usize) -> Result<(), String> {
        let need = |ok: bool, m: &str| if ok { Ok(()) } else { Err(m.to_string()) };
        let p = &self.page;
        need(p.lori.is_none_or(|v| v == 0 || v == 1), "lori must be 0 or 1")?;
        need(p.istyle.is_none_or(|v| v == 1 || v == 2), "istyle must be 1 or 2")?;
        need(p.ipcol.is_none_or(|v| (0..=7).contains(&v)), "ipcol must be 0 to 7")?;
        need(!self.curves.is_empty(), "at least one curve is needed")?;
        let text = |s: &str, what: &str| need(s.len() <= 60, &format!("{} has up to 60 characters (bytes)", what));
        let (mut ileg, mut is3d, mut auto) = (0, false, false);
        for (i, c) in self.curves.iter().enumerate() {
            let n = i + 1;
            let new_axes = c.iplot.abs() == 1;
            need(c.iplot != 0 && c.iplot != 99, &format!("curve {}: iplot must not be 0 or 99", n))?;
            need(i > 0 || new_axes, "the first curve must have iplot 1 or -1")?;
            need(c.axes.is_some() == new_axes, &format!("curve {}: axes are given with iplot 1 or -1 only", n))?;
            need(c.iwcol.is_none_or(|v| (0..=7).contains(&v)), &format!("curve {}: iwcol must be 0 to 7", n))?;
            if let Some(a) = &c.axes {
                let itype = a.itype.unwrap_or(4);
                need((1..=4).contains(&itype.abs()), &format!("curve {}: itype must be 1 to 4 or -1 to -4", n))?;
                need(a.jtype.is_none_or(|v| (0..=2).contains(&v)), &format!("curve {}: jtype must be 0, 1 or 2", n))?;
                need(a.igrid.is_none_or(|v| (0..=3).contains(&v)), &format!("curve {}: igrid must be 0 to 3", n))?;
                need(a.ileg.is_none_or(|v| (0..=2).contains(&v)), &format!("curve {}: ileg must be 0, 1 or 2", n))?;
                text(&a.title1, "title1")?;
                text(&a.title2, "title2")?;
                text(&a.xlabel, "xlabel")?;
                text(&a.ylabel, "ylabel")?;
                text(&a.rlabel, "rlabel")?;
                if let Some(r) = a.r {
                    need(r[1] >= r[0], &format!("curve {}: the r axis must not decrease", n))?;
                }
                need(
                    a.jtype.unwrap_or(0) != 0 || (a.r.is_none() && a.rlabel.is_empty()),
                    &format!("curve {}: r and rlabel need jtype 1 or 2", n),
                )?;
                ileg = a.ileg.unwrap_or(0);
                is3d = itype < 0;
            } else {
                need(!is3d, &format!("curve {}: a 3D plot has one curve (give new axes)", n))?;
            }
            need(is3d || c.view.is_none(), &format!("curve {}: view is for a 3D plot", n))?;
            need(ileg != 0 || is3d || c.legend.is_empty(), &format!("curve {}: a legend needs ileg 1 or 2", n))?;
            need(ileg == 2 || c.tag.is_none(), &format!("curve {}: a tag needs ileg 2", n))?;
            text(&c.legend, "legend")?;
            match &c.data {
                PlotrData::Points(p) => {
                    need(i > 0, "the first curve must not be points (as in NJOY2016)")?;
                    need(!auto, &format!("curve {}: points must not come after an automatic curve (mt 0)", n))?;
                    need(!is3d, &format!("curve {}: a 3D plot needs tape data", n))?;
                    need((1..20000).contains(&p.len()), &format!("curve {}: 1 to 19999 points are needed", n))?;
                    need(
                        p.iter().all(|v| !(v[0] == -99.0 && v[1] == -99.0)),
                        &format!("curve {}: the point (-99, -99) ends the data", n),
                    )?;
                    auto = false;
                }
                PlotrData::Tape { data, second } => {
                    for d in std::iter::once(data).chain(second) {
                        need(d.tape < ntapes, &format!("curve {}: no input tape {}", n, d.tape))?;
                        need([1, 4, 5, 6].contains(&d.iverf), &format!("curve {}: iverf must be 1, 4, 5 or 6", n))?;
                    }
                    need(
                        second.is_some() == data.needs_second(),
                        &format!("curve {}: a second curve is given for percent difference and ratio plots only", n),
                    )?;
                    if let Some(s) = second {
                        need(s.tape != data.tape, &format!("curve {}: the second curve must be on another tape", n))?;
                    }
                    auto = data.mt == 0;
                }
            }
        }
        Ok(())
    }
}

/// The NJOY input card 8 of `d` (tapes on units 20, 21, ...).
fn plotr_card8(d: &PlotrTapeData, tapes: &[&Tape]) -> String {
    let u = unit(20 + d.tape as i32, tapes[d.tape].mode);
    card(&[
        int(d.iverf),
        int(u),
        int(d.mat),
        int(d.mf),
        int(d.mt),
        opt_real(d.temperature),
        d.nth.map(|v| v.to_string()),
        d.ntp.map(|v| v.to_string()),
        d.nkh.map(|v| v.to_string()),
    ])
}

/// A text card: an empty text is a null card.
fn text_card(s: &str) -> String {
    if s.is_empty() {
        "/\n".to_string()
    } else {
        format!("{}/\n", quoted(s))
    }
}

/// An optional card of three or more reals.
fn opt_reals(v: Option<&[f64]>) -> String {
    v.map_or("/\n".to_string(), |v| card(&v.iter().map(|&x| Some(real(x))).collect::<Vec<_>>()))
}

/// Plot ENDF, PENDF and GENDF data (or data given here) as PLOTR does:
/// returns the plot tape (text, for VIEWR). The input tapes (text or
/// binary) are on units 20, 21, ..., the plot tape on the next unit.
pub fn plotr(tapes: &[&Tape], o: &PlotrOpts, opts: &Options) -> Result<TapeOutput, NjoyError> {
    if let Err(m) = o.check(tapes.len()) {
        panic!("plotr: {}", m);
    }
    let nplt = 20 + tapes.len() as i32;
    let mut cards = ints(&[nplt]);
    let p = &o.page;
    cards.push_str(&card(&[
        p.lori.map(|v| v.to_string()),
        p.istyle.map(|v| v.to_string()),
        opt_real(p.size),
        p.ipcol.map(|v| v.to_string()),
    ]));
    let (mut ileg, mut is3d) = (0, false);
    for c in &o.curves {
        let mut v = vec![int(c.iplot), c.iwcol.map(|v| v.to_string()), opt_real(c.factx), opt_real(c.facty)];
        if let Some(w) = c.window {
            v.extend(w.iter().map(|&x| Some(real(x))));
        }
        cards.push_str(&card(&v));
        if let Some(a) = &c.axes {
            cards.push_str(&text_card(&a.title1));
            cards.push_str(&text_card(&a.title2));
            cards.push_str(&card(&[
                a.itype.map(|v| v.to_string()),
                a.jtype.map(|v| v.to_string()),
                a.igrid.map(|v| v.to_string()),
                a.ileg.map(|v| v.to_string()),
                opt_real(a.xtag),
                opt_real(a.ytag),
            ]));
            cards.push_str(&opt_reals(a.x.as_ref().map(|x| &x[..])));
            cards.push_str(&text_card(&a.xlabel));
            cards.push_str(&opt_reals(a.y.as_ref().map(|x| &x[..])));
            cards.push_str(&text_card(&a.ylabel));
            if a.jtype.unwrap_or(0) != 0 {
                cards.push_str(&opt_reals(a.r.as_ref().map(|x| &x[..])));
                cards.push_str(&text_card(&a.rlabel));
            }
            ileg = a.ileg.unwrap_or(0);
            is3d = a.itype.unwrap_or(4) < 0;
        }
        match &c.data {
            PlotrData::Tape { data, second } => {
                cards.push_str(&plotr_card8(data, tapes));
                if let Some(s) = second {
                    cards.push_str(&plotr_card8(s, tapes));
                }
            }
            PlotrData::Points(_) => cards.push_str("0/\n"),
        }
        if is3d {
            cards.push_str(&opt_reals(c.view.as_ref().map(|x| &x[..])));
        } else {
            cards.push_str(&card(&[
                c.icon.map(|v| v.to_string()),
                c.isym.map(|v| v.to_string()),
                c.idash.map(|v| v.to_string()),
                c.iccol.map(|v| v.to_string()),
                c.ithick.map(|v| v.to_string()),
                c.ishade.map(|v| v.to_string()),
            ]));
            if ileg != 0 {
                cards.push_str(&text_card(&c.legend));
            }
            if ileg == 2 {
                cards.push_str(&opt_reals(c.tag.as_ref().map(|x| &x[..])));
            }
        }
        if let PlotrData::Points(pts) = &c.data {
            cards.push_str("0/\n");
            for pt in pts {
                cards.push_str(&card(&pt.iter().map(|&x| Some(real(x))).collect::<Vec<_>>()));
            }
            cards.push_str("/\n");
        }
    }
    cards.push_str("99/\n");
    run("plotr", &cards, tapes, nplt, opts)
}

// ---------------------------------------------------------------------------
// acer

/// The options that all ACER runs share (cards 2 to 4).
#[derive(Clone, Debug)]
pub struct AcerOpts {
    /// The MCNPX zaid format (a negative `iopt`).
    pub mcnpx: bool,
    /// The print option: 0 min, 1 max (NJOY default 1).
    pub iprint: Option<i32>,
    /// The form of the output ACE file: text (type 1) or binary (type 2).
    /// The mode of the output tape is the same. [`acer_edit`] always
    /// writes a text file.
    pub output: Mode,
    /// The zaid suffix (`suff`, NJOY default .00). For [`acer_edit`], a
    /// negative value keeps the old zaid.
    pub suff: Option<f64>,
    /// The zaid option (`izaopt`: 0 or 1, NJOY default 0; fast and
    /// photonuclear data only).
    pub izaopt: Option<i32>,
    /// The comment (`hk`, up to 70 characters). An empty text is a null
    /// card (for [`acer_edit`]: keep the old comment).
    pub hk: String,
    /// The (iz, aw) pairs (`nxtra` pairs, up to 16).
    pub iz_aw: Vec<(i32, f64)>,
}

impl Default for AcerOpts {
    fn default() -> AcerOpts {
        AcerOpts {
            mcnpx: false,
            iprint: None,
            output: Mode::Text,
            suff: None,
            izaopt: None,
            hk: String::new(),
            iz_aw: Vec::new(),
        }
    }
}

/// The fast data options of [`acer_fast`] (cards 5 to 7).
#[derive(Clone, Debug, Default)]
pub struct AcerFast {
    /// The material to process.
    pub mat: i32,
    /// The temperature in K (NJOY default 300).
    pub temp: Option<f64>,
    /// The new formats: law 61 and particle production (0 or 1, NJOY
    /// default 1).
    pub newfor: Option<i32>,
    /// Detailed photons (0 or 1, NJOY default 1).
    pub iopp: Option<i32>,
    /// Smoothing (0 or 1, NJOY default 1).
    pub ismooth: Option<i32>,
    /// The thinning values `thin(1)` to `thin(3)` (all null: no
    /// thinning).
    pub thin: [Option<f64>; 3],
}

/// The thermal data options of [`acer_thermal`] (cards 8 to 9).
#[derive(Clone, Debug, Default)]
pub struct AcerThermal {
    /// The material to process.
    pub mat: i32,
    /// The temperature in K (NJOY default 300).
    pub temp: Option<f64>,
    /// The thermal zaid name (up to 6 characters, NJOY default: the za).
    pub tname: Option<String>,
    /// The za values of the moderator components (1 to 16).
    pub iza: Vec<i32>,
    /// The MT of the incoherent inelastic data.
    pub mti: i32,
    /// The number of bins for incoherent scattering (0: 16).
    pub nbint: i32,
    /// The MT of the elastic data (0: none).
    pub mte: i32,
    /// The elastic type: 0 coherent, 1 incoherent, 2 mixed.
    pub ielas: i32,
    /// The number of atom types in a mixed moderator (NJOY default 1).
    pub nmix: Option<i32>,
    /// The maximum energy for the thermal treatment, in eV (NJOY default
    /// 1000).
    pub emax: Option<f64>,
    /// The weight option: 0 variable, 1 constant, 2 tabulated (NJOY
    /// default 0).
    pub iwt: Option<i32>,
}

/// The result of the ACER functions.
#[derive(Clone, Debug)]
pub struct AcerOutput {
    /// The ACE file (text or binary, as `AcerOpts::output`).
    pub ace: Tape,
    /// The directory line for MCNP (`xsdir`, text).
    pub directory: Tape,
    /// The plot tape of [`acer_edit`] (text, VIEWR input), when asked.
    pub plot: Option<Tape>,
    /// The listing, without the banner.
    pub listing: Vec<u8>,
    /// The terminal output.
    pub terminal: Vec<u8>,
}

/// The ACE file and the directory are on units 30 and 31, the plot tape
/// of an edit run on unit 32.
const ACE_UNIT: i32 = 30;
const DIR_UNIT: i32 = 31;
const ACE_PLOT_UNIT: i32 = 32;

impl AcerOpts {
    /// Check the options.
    pub fn check(&self) -> Result<(), String> {
        if self.iz_aw.len() > 16 {
            return Err("up to 16 (iz, aw) pairs can be given".into());
        }
        if self.hk.len() > 70 {
            return Err("hk must be 70 characters (bytes) or fewer".into());
        }
        if self.hk.contains('\n') {
            return Err("hk must be one line".into());
        }
        Ok(())
    }

    /// Cards 1 to 4 for the run option `iopt` (1 to 7), with the ACE file
    /// in the form `output`.
    fn cards(&self, nendf: i32, npend: i32, ngend: i32, iopt: i32, output: Mode) -> String {
        // the ACE unit is positive: ACER opens it as binary for type 2
        let itype = if output == Mode::Text { 1 } else { 2 };
        let mut s = format!("{} {} {} {} {}/\n", nendf, npend, ngend, ACE_UNIT, DIR_UNIT);
        s.push_str(&card(&[
            int(if self.mcnpx { -iopt } else { iopt }),
            self.iprint.map(|i| i.to_string()),
            int(itype),
            opt_real(self.suff),
            int(self.iz_aw.len() as i32),
            self.izaopt.map(|i| i.to_string()),
        ]));
        if self.hk.is_empty() {
            s.push_str("/\n");
        } else {
            s.push_str(&format!("{}/\n", quoted(&self.hk)));
        }
        if !self.iz_aw.is_empty() {
            let v: Vec<String> = self.iz_aw.iter().map(|&(z, a)| format!("{} {}", z, real(a))).collect();
            s.push_str(&format!("{}/\n", v.join("\n")));
        }
        s
    }

    /// Run ACER with `cards` on `inputs` (unit number, tape) and take the
    /// output tapes: the ACE file in the form `output`, and the plot tape
    /// if `plot`.
    fn run(
        &self,
        cards: &str,
        inputs: &[(i32, &Tape)],
        output: Mode,
        plot: bool,
        opts: &Options,
    ) -> Result<AcerOutput, NjoyError> {
        if let Err(m) = self.check() {
            panic!("acer: {}", m);
        }
        let mut r = run_units("acer", cards, inputs, opts)?;
        let ace = take(&mut r, unit(ACE_UNIT, output));
        let directory = take(&mut r, DIR_UNIT);
        let plot = if plot { Some(take(&mut r, ACE_PLOT_UNIT)) } else { None };
        Ok(AcerOutput { ace, directory, plot, listing: r.listing, terminal: r.terminal })
    }
}

/// Fast (continuous energy) neutron or charged-particle data (`iopt=1`).
/// The ENDF tape is on unit 20, the PENDF tape on unit 21 and the GENDF
/// tape with the photon production (if given) on unit 22.
pub fn acer_fast(
    endf: &Tape,
    pendf: &Tape,
    gendf: Option<&Tape>,
    f: &AcerFast,
    o: &AcerOpts,
    opts: &Options,
) -> Result<AcerOutput, NjoyError> {
    let ngend = gendf.map_or(0, |t| unit(22, t.mode));
    let mut cards = o.cards(unit(20, endf.mode), unit(21, pendf.mode), ngend, 1, o.output);
    cards.push_str(&card(&[int(f.mat), opt_real(f.temp)]));
    let i = |x: Option<i32>| x.map(|i| i.to_string());
    cards.push_str(&card(&[i(f.newfor), i(f.iopp), i(f.ismooth)]));
    cards.push_str(&card(&[opt_real(f.thin[0]), opt_real(f.thin[1]), opt_real(f.thin[2])]));
    let mut inputs = vec![(20, endf), (21, pendf)];
    if let Some(g) = gendf {
        inputs.push((22, g));
    }
    o.run(&cards, &inputs, o.output, false, opts)
}

/// Thermal scattering data (`iopt=2`) from a PENDF tape made by THERMR
/// (unit 21).
pub fn acer_thermal(pendf: &Tape, t: &AcerThermal, o: &AcerOpts, opts: &Options) -> Result<AcerOutput, NjoyError> {
    assert!((1..=16).contains(&t.iza.len()), "acer: 1 to 16 za values are needed");
    if let Some(n) = &t.tname {
        assert!(n.len() <= 6 && !n.contains('\'') && !n.contains('\n'), "acer: tname is 1 to 6 characters (bytes)");
    }
    let mut cards = o.cards(0, unit(21, pendf.mode), 0, 2, o.output);
    cards.push_str(&card(&[int(t.mat), opt_real(t.temp), t.tname.as_deref().map(quoted), int(t.iza.len() as i32)]));
    cards.push_str(&ints(&t.iza));
    cards.push_str(&card(&[
        int(t.mti),
        int(t.nbint),
        int(t.mte),
        int(t.ielas),
        t.nmix.map(|i| i.to_string()),
        opt_real(t.emax),
        t.iwt.map(|i| i.to_string()),
    ]));
    o.run(&cards, &[(21, pendf)], o.output, false, opts)
}

/// Dosimetry data (`iopt=3`) from an ENDF or PENDF tape (unit 21).
pub fn acer_dosimetry(
    endf: &Tape,
    mat: i32,
    temp: Option<f64>,
    o: &AcerOpts,
    opts: &Options,
) -> Result<AcerOutput, NjoyError> {
    let mut cards = o.cards(0, unit(21, endf.mode), 0, 3, o.output);
    cards.push_str(&card(&[int(mat), opt_real(temp)]));
    o.run(&cards, &[(21, endf)], o.output, false, opts)
}

/// Photoatomic data (`iopt=4`): the photoatomic tape is on unit 20 and the
/// atomic relaxation tape (for fluorescence data, if given) on unit 21.
pub fn acer_photoatomic(
    photoatomic: &Tape,
    relaxation: Option<&Tape>,
    mat: i32,
    o: &AcerOpts,
    opts: &Options,
) -> Result<AcerOutput, NjoyError> {
    let nlax = relaxation.map_or(0, |t| unit(21, t.mode));
    let mut cards = o.cards(unit(20, photoatomic.mode), nlax, 0, 4, o.output);
    cards.push_str(&ints(&[mat]));
    let mut inputs = vec![(20, photoatomic)];
    if let Some(t) = relaxation {
        inputs.push((21, t));
    }
    o.run(&cards, &inputs, o.output, false, opts)
}

/// Photonuclear data (`iopt=5`): the ENDF tape is on unit 20, the PENDF
/// tape on unit 21.
pub fn acer_photonuclear(
    endf: &Tape,
    pendf: &Tape,
    mat: i32,
    o: &AcerOpts,
    opts: &Options,
) -> Result<AcerOutput, NjoyError> {
    let mut cards = o.cards(unit(20, endf.mode), unit(21, pendf.mode), 0, 5, o.output);
    cards.push_str(&ints(&[mat]));
    o.run(&cards, &[(20, endf), (21, pendf)], o.output, false, opts)
}

/// Check, print and edit a text ACE file that exists (`iopt=7`), on unit
/// 21. The new ACE file (text) has the zaid suffix, the comment and the
/// (iz, aw) pairs of `o` (or the old ones, see [`AcerOpts`]). With `plot`,
/// ACER also writes the standard ACE plots (a VIEWR plot tape).
///
/// A binary ACE file (`iopt=8`) is not accepted: NJOY2016 reads its zaid
/// as binary and then opens the file as text, and stops with a runtime
/// error.
pub fn acer_edit(ace: &Tape, plot: bool, o: &AcerOpts, opts: &Options) -> Result<AcerOutput, NjoyError> {
    assert!(ace.mode == Mode::Text, "acer: the ACE file must be text");
    let ngend = if plot { ACE_PLOT_UNIT } else { 0 };
    let cards = o.cards(0, 21, ngend, 7, Mode::Text);
    o.run(&cards, &[(21, ace)], Mode::Text, plot, opts)
}

// ---------------------------------------------------------------------------
// viewr

/// Draw a plot tape (made by COVR, DTFR or PLOTR, or written by hand in the
/// VIEWR plot-file format) as PostScript. The plot tape is on unit 20, the
/// PostScript tape on unit 21. The plot tape must be text.
///
/// Each call starts as a new program. In a deck, a VIEWR run keeps some
/// state of the VIEWR run before it (as in NJOY2016: the last dash pattern
/// and line width), so its PostScript can differ by a `setdash` or
/// `setlinewidth` line.
pub fn viewr(plot: &Tape, opts: &Options) -> Result<TapeOutput, NjoyError> {
    assert!(plot.mode == Mode::Text, "viewr: the plot tape must be text");
    run("viewr", &ints(&[20, 21]), &[plot], 21, opts)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reals_read_back_the_same() {
        let xs = [
            0.001,
            0.02,
            293.6,
            900.0,
            1e10,
            1e-6,
            0.1 + 0.2,
            2.5e-5,
            6.5e6,
            1.0 / 3.0,
            5e-324,
            1.7976931348623157e308,
        ];
        for x in xs {
            let s = real(x);
            assert_eq!(crate::ffmt::read_f(s.as_bytes(), 0).unwrap(), x, "{}", s);
            assert_eq!(crate::ffmt::read_f(real(-x).as_bytes(), 0).unwrap(), -x, "{}", s);
        }
    }

    #[test]
    fn covr_check_messages() {
        let ok = CovrOpts { cases: vec![(128, 0, 0, 0)], ..Default::default() };
        assert_eq!(ok.check(), Ok(()));
        let err = |o: CovrOpts| o.check().unwrap_err();
        assert_eq!(err(CovrOpts { cases: vec![], ..ok.clone() }), "1 to 100 cases are needed");
        assert_eq!(err(CovrOpts { cases: vec![(128, 0, 0, 0); 101], ..ok.clone() }), "1 to 100 cases are needed");
        assert!(err(CovrOpts { cases: vec![(0, 1, 0, 0)], ..ok.clone() }).contains("material"));
        assert_eq!(err(CovrOpts { icolor: 3, ..ok.clone() }), "icolor must be 0, 1 or 2");
        assert!(err(CovrOpts { icolor: 2, ..ok.clone() }).contains("1 to 9 levels"));
        let ten = vec![0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0];
        assert!(err(CovrOpts { icolor: 2, levels: ten, ..ok.clone() }).contains("1 to 9 levels"));
        let down = CovrOpts { icolor: 2, levels: vec![0.1, 0.3, 0.2, 1.0], ..ok.clone() };
        assert_eq!(err(down), "the levels must increase");
        assert_eq!(err(CovrOpts { irelco: 2, ..ok.clone() }), "irelco must be 0 or 1");
        assert_eq!(err(CovrOpts { noleg: 2, ..ok.clone() }), "noleg must be -1, 0 or 1");
        assert!(err(CovrOpts { nstart: -1, ..ok.clone() }).contains("nstart"));
        assert!(err(CovrOpts { ndiv: -1, ..ok.clone() }).contains("ndiv"));
        let lib = CovrLibrary { matype: 3, hlibid: "abcdef".into(), hdescr: "x".repeat(21) };
        // the plot fields are not used with the library option
        let l = CovrOpts { library: Some(lib.clone()), icolor: 9, ..ok.clone() };
        assert_eq!(l.check(), Ok(()));
        let bad = |l: CovrLibrary| CovrOpts { library: Some(l), ..ok.clone() }.check().unwrap_err();
        assert_eq!(bad(CovrLibrary { matype: 5, ..lib.clone() }), "matype must be 3 or 4");
        assert!(bad(CovrLibrary { hlibid: "abcdefg".into(), ..lib.clone() }).contains("6 characters"));
        assert!(bad(CovrLibrary { hdescr: "x".repeat(22), ..lib }).contains("21 characters"));
    }

    #[test]
    fn errorr_check_messages() {
        let t = Tape::new(Mode::Text);
        let pendf = ErrorrTapes { endf: &t, pendf: Some(&t), gendf: None, covariances: None };
        let gendf = ErrorrTapes { endf: &t, pendf: None, gendf: Some(&t), covariances: None };
        let ok = ErrorrOpts { mat: 125, neutron_groups: vec![1e-5, 2e7], ..Default::default() };
        assert_eq!(ok.check(&pendf), Ok(()));
        let err = |o: ErrorrOpts, t: &ErrorrTapes| o.check(t).unwrap_err();
        assert_eq!(err(ErrorrOpts { mat: 0, ..ok.clone() }, &pendf), "the material must be positive");
        let none = ErrorrTapes { pendf: None, ..pendf };
        assert_eq!(err(ok.clone(), &none), "a PENDF or a GENDF tape is needed");
        for mfcov in [31, 35, 40] {
            assert!(err(ErrorrOpts { mfcov, ..ok.clone() }, &pendf).contains("GENDF tape is needed"));
            assert_eq!(ErrorrOpts { mfcov, ..ok.clone() }.check(&gendf), Ok(()));
        }
        let cov = Tape::new(Mode::Binary);
        let mixed = ErrorrTapes { covariances: Some(&cov), ..pendf };
        assert!(err(ErrorrOpts { output: Mode::Text, ..ok.clone() }, &mixed).contains("mode"));
        assert_eq!(ok.check(&mixed), Ok(()));
        assert_eq!(err(ErrorrOpts { iread: 3, ..ok.clone() }, &pendf), "iread must be 0, 1 or 2");
        assert_eq!(err(ErrorrOpts { iwt: 13, ..ok.clone() }, &pendf), "iwt must be 1 to 12");
        let no_groups = ErrorrOpts { neutron_groups: vec![], ..ok.clone() };
        assert!(err(no_groups.clone(), &pendf).contains("group bounds"));
        assert_eq!(ErrorrOpts { ign: 3, ..no_groups }.check(&pendf), Ok(()));
        assert!(err(ErrorrOpts { iwt: 4, ..ok.clone() }, &pendf).contains("4 weight"));
        assert!(err(ErrorrOpts { iwt: 1, ..ok.clone() }, &pendf).contains("weight function"));
        let r1 = ErrorrOpts { iread: 1, mts: vec![1, 2], ek: vec![1e-5, 1e3, 2e7], ..ok.clone() };
        assert!(err(r1.clone(), &pendf).contains("akxy"));
        let akxy = vec![vec![1.0, 0.0]; 4];
        assert_eq!(ErrorrOpts { akxy: akxy.clone(), ..r1.clone() }.check(&pendf), Ok(()));
        assert!(err(ErrorrOpts { ek: vec![1e-5], akxy, ..r1.clone() }, &pendf).contains("2 bounds"));
        assert!(err(ErrorrOpts { mts: vec![], ..r1 }, &pendf).contains("MTs"));
        let x = ErrorrOpts { cross_material: vec![(0, 2)], ..ok };
        assert!(err(x, &pendf).contains("cross-material"));
    }

    #[test]
    fn cards_with_nulls() {
        assert_eq!(card(&[int(5), None, Some("x".into()), None]), "5,,x/\n");
        assert_eq!(card(&[int(5), None]), "5/\n");
        assert_eq!(quoted("it's"), "'it''s'");
        assert_eq!(reals(&[1.0, 2.0, 3.0, 4.0, 5.0, 6.0]), "1e0 2e0 3e0 4e0 5e0\n6e0/\n");
    }
}

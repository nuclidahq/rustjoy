//! The operations: one NJOY module each, with clear settings and defaults.
//!
//! Each operation finds the material, the evaluation and the temperatures
//! itself. Settings that NJOY must have and that have no good default are
//! arguments of `new`; the others are public fields with defaults (use
//! `..Default::default()` or change a field).
//!
//! | Operation | Module | Takes | Gives |
//! |---|---|---|---|
//! | [`Reconstruct`] | RECONR | [`Evaluation`] | [`Pointwise`] |
//! | [`Broaden`] | BROADR | [`Pointwise`] | [`Pointwise`] |
//! | [`Unresolved`] | UNRESR | [`Pointwise`] | [`Pointwise`] |
//! | [`ProbabilityTables`] | PURR | [`Pointwise`] | [`Pointwise`] |
//! | [`Heating`] | HEATR | [`Pointwise`] | [`Pointwise`] |
//! | [`GasProduction`] | GASPR | [`Pointwise`] | [`Pointwise`] |
//! | [`Thermal`] | THERMR | [`Pointwise`] | [`Pointwise`] |
//! | [`GroupAverage`] | GROUPR | [`Pointwise`] | [`Groupwise`] |
//! | [`PhotonGroupAverage`] | GAMINR | [`Pointwise`] | [`Groupwise`] |
//! | [`DtfTables`] | DTFR | [`Groupwise`] | [`Product`] |
//! | [`PowrLibrary`] | POWR | [`Groupwise`] | [`Product`] |

use std::collections::BTreeSet;

use crate::api;
use crate::deck::Options;
use crate::tape::{Mode, Tape};

use super::data::{Evaluation, Groupwise, Pointwise, Processed, Product, Record};
use super::header::MaterialKind;
use super::names;
use super::operation::{pipe, Failure, Process, State};

type Check = std::result::Result<Vec<String>, String>;
type Valid = std::result::Result<(), String>;
type Applied<T> = std::result::Result<T, Failure>;

// ---------------------------------------------------------------------------
// Helpers

fn record(describe: String, listing: &[u8], terminal: &[u8]) -> Record {
    Record::new(describe, String::from_utf8_lossy(listing).into_owned(), String::from_utf8_lossy(terminal).into_owned())
}

/// The two temperatures are the same (relative tolerance 1e-6).
pub(crate) fn same_temperature(a: f64, b: f64) -> bool {
    (a - b).abs() <= 1e-6 * a.abs().max(b.abs()).max(1.0)
}

/// `293.6, 600 K`.
fn kelvin(ts: &[f64]) -> String {
    let v: Vec<String> = ts.iter().map(|t| format!("{}", t)).collect();
    format!("{} K", v.join(", "))
}

fn list(xs: &[f64]) -> String {
    let v: Vec<String> = xs.iter().map(|x| format!("{}", x)).collect();
    v.join(", ")
}

fn need_neutron(state: &State, op: &str) -> Valid {
    match state.material {
        MaterialKind::Neutron => Ok(()),
        k => Err(format!("{} needs incident neutron data, not {} data", op, k.name())),
    }
}

fn need_evaluation(state: &State, op: &str) -> Valid {
    if state.has_evaluation {
        Ok(())
    } else {
        Err(format!(
            "{} needs the evaluation of the pointwise data; use Pointwise::with_evaluation, or start the \
             pipeline with Reconstruct",
            op
        ))
    }
}

fn not_twice(state: &State, op: &str) -> Valid {
    if state.was_done(op) {
        Err(format!("{} was already done on this data", op))
    } else {
        Ok(())
    }
}

/// All of `ts` are on the data.
fn on_data(state: &State, ts: &[f64], op: &str) -> Valid {
    for &t in ts {
        if !state.temperatures.iter().any(|&s| same_temperature(s, t)) {
            return Err(format!(
                "{}: the data has no temperature {} K (it has {})",
                op,
                t,
                kelvin(&state.temperatures)
            ));
        }
    }
    Ok(())
}

fn positive_list(xs: &[f64], what: &str) -> Valid {
    if xs.is_empty() {
        return Err(format!("no {}", what));
    }
    if let Some(x) = xs.iter().find(|x| !(x.is_finite() && **x > 0.0)) {
        return Err(format!("the {} must be positive, not {}", what, x));
    }
    Ok(())
}

fn temperatures_ok(ts: &[f64]) -> Valid {
    if ts.is_empty() {
        return Err("no temperature".into());
    }
    if let Some(t) = ts.iter().find(|t| !(t.is_finite() && **t >= 0.0)) {
        return Err(format!("a temperature must be 0 K or more, not {}", t));
    }
    Ok(())
}

fn tolerance_ok(x: f64, what: &str) -> Valid {
    if x.is_finite() && x > 0.0 && x < 1.0 {
        Ok(())
    } else {
        Err(format!("the {} must be more than 0 and less than 1, not {}", what, x))
    }
}

fn opt_positive(x: Option<f64>, what: &str) -> Valid {
    match x {
        Some(v) if !(v.is_finite() && v > 0.0) => Err(format!("the {} must be positive, not {}", what, v)),
        _ => Ok(()),
    }
}

fn max_chars(s: &str, n: usize, what: &str) -> Valid {
    if s.chars().count() > n {
        Err(format!("the {} {:?} has more than {} characters", what, s, n))
    } else {
        Ok(())
    }
}

/// The ENDF tape of the evaluation of `p`, in binary mode.
fn endf_of(p: &Pointwise, op: &str) -> Applied<Tape> {
    let e =
        p.evaluation().ok_or_else(|| Failure::Data(format!("{} needs the evaluation of the pointwise data", op)))?;
    Ok(e.binary_tape()?.clone())
}

/// The pointwise data that an operation made from `from`.
fn next_pointwise(from: &Pointwise, tape: Tape, rec: Record, plots: Vec<(String, Tape)>) -> Applied<Pointwise> {
    Ok(Pointwise { p: Processed::after(&from.p, tape, rec, plots, "pointwise")?, evaluation: from.evaluation.clone() })
}

/// The multigroup data that an operation made from `from`. The GENDF header has
/// no sublibrary and no isomer: they come from `from`.
fn next_groupwise(from: &Pointwise, tape: Tape, rec: Record) -> Applied<Groupwise> {
    let mut p = Processed::after(&from.p, tape, rec, Vec::new(), "groupwise")?;
    let mat = p.material.mat;
    p.material = from.material().clone();
    p.material.mat = mat;
    Ok(Groupwise { p, pointwise: Some(from.clone()) })
}

fn product(what: &'static str, from: &Groupwise, tape: Tape, rec: Record, plots: Vec<(String, Tape)>) -> Product {
    let mut h = from.history().to_vec();
    h.push(std::sync::Arc::new(rec));
    let mut pl = from.plots().to_vec();
    pl.extend(plots);
    Product { what, tape, history: std::sync::Arc::new(h), plots: std::sync::Arc::new(pl) }
}

/// The temperatures that an operation uses: the ones given, else all on the data.
fn chosen(given: &Option<Vec<f64>>, data: &[f64]) -> Vec<f64> {
    given.clone().unwrap_or_else(|| data.to_vec())
}

// ---------------------------------------------------------------------------
// Reconstruct

/// Pointwise cross sections from the resonance parameters and the
/// tabulated data of an evaluation (RECONR).
#[derive(Clone, Debug)]
pub struct Reconstruct {
    /// The fractional tolerance of the reconstruction (NJOY `err`).
    pub tolerance: f64,
    /// The largest tolerance when the integral test is met (NJOY `errmax`;
    /// `None`: 10 times `tolerance`).
    pub max_tolerance: Option<f64>,
    /// The integral tolerance (NJOY `errint`; `None`: `tolerance`/20000).
    pub integral_tolerance: Option<f64>,
    /// The reconstruction temperature, in K (NJOY `tempr`; `None`: 0).
    /// RECONR broadens some resonance formalisms to this temperature, but
    /// not the background cross sections; for data at a temperature, use
    /// Broaden.
    pub temperature: Option<f64>,
    /// More energies for the grid, in eV.
    pub extra_energies: Vec<f64>,
    /// Lines of text for the header of the pointwise data.
    pub description: Vec<String>,
    /// The label of the tape.
    pub label: String,
}

impl Default for Reconstruct {
    fn default() -> Reconstruct {
        Reconstruct {
            tolerance: 0.001,
            max_tolerance: None,
            integral_tolerance: None,
            temperature: None,
            extra_energies: Vec::new(),
            description: Vec::new(),
            label: String::new(),
        }
    }
}

impl Reconstruct {
    /// With the tolerance `tolerance` (the default is 0.001).
    pub fn with_tolerance(tolerance: f64) -> Reconstruct {
        Reconstruct { tolerance, ..Default::default() }
    }
}

impl Process for Reconstruct {
    type Input = Evaluation;
    type Output = Pointwise;
    fn name(&self) -> &'static str {
        "Reconstruct"
    }
    fn describe(&self) -> String {
        format!("Reconstruct(tolerance {})", self.tolerance)
    }
    fn validate(&self) -> Valid {
        tolerance_ok(self.tolerance, "tolerance")?;
        opt_positive(self.max_tolerance, "maximum tolerance")?;
        opt_positive(self.integral_tolerance, "integral tolerance")?;
        if let Some(t) = self.temperature {
            temperatures_ok(&[t])?;
        }
        if self.extra_energies.windows(2).any(|w| w[0] >= w[1]) {
            return Err("the extra energies must increase".into());
        }
        if !self.extra_energies.is_empty() {
            positive_list(&self.extra_energies, "extra energies")?;
        }
        for d in &self.description {
            max_chars(d, 66, "description line")?;
        }
        max_chars(&self.label, 66, "label")
    }
    fn check_state(&self, state: &mut State) -> Check {
        if state.material == MaterialKind::ThermalScattering {
            return Err(
                "Reconstruct needs evaluated cross sections; a thermal scattering law is used by Thermal(law=...)"
                    .into(),
            );
        }
        if !state.sections.iter().any(|&(mf, _)| matches!(mf, 3 | 10 | 13 | 23)) {
            return Err("the evaluation has no cross sections (MF3, MF10, MF13 or MF23)".into());
        }
        let mut w = Vec::new();
        if self.tolerance > 0.01 {
            w.push(format!("the tolerance {} is large; 0.001 is usual", self.tolerance));
        }
        state.temperatures = vec![self.temperature.unwrap_or(0.0)];
        state.has_evaluation = true;
        Ok(w)
    }
    fn apply(&self, input: &Evaluation, options: &Options) -> Applied<Pointwise> {
        let o = api::ReconrOpts {
            mat: input.material().mat,
            err: self.tolerance,
            label: self.label.clone(),
            tempr: self.temperature,
            errmax: self.max_tolerance,
            errint: self.integral_tolerance,
            cards: self.description.clone(),
            grid: self.extra_energies.clone(),
            output: Mode::Binary,
        };
        let r = api::reconr(input.binary_tape()?, &o, options)?;
        let rec = record(self.describe(), &r.listing, &r.terminal);
        Ok(Pointwise { p: Processed::first(r.tape, rec, Vec::new(), "pointwise")?, evaluation: Some(input.clone()) })
    }
}

// ---------------------------------------------------------------------------
// Broaden

/// Doppler broadening to new temperatures, and thinning (BROADR). The data
/// must be at one temperature; the result has the new temperatures only.
#[derive(Clone, Debug)]
pub struct Broaden {
    /// The new temperatures in K, in increasing order.
    pub temperatures: Vec<f64>,
    /// The fractional tolerance of the thinning (NJOY `errthn`).
    pub tolerance: f64,
    /// The highest energy to broaden and thin, in eV (NJOY `thnmax`; `None`:
    /// the NJOY default).
    pub max_energy: Option<f64>,
    /// The largest tolerance when the integral test is met (NJOY `errmax`).
    pub max_tolerance: Option<f64>,
    /// The integral tolerance (NJOY `errint`).
    pub integral_tolerance: Option<f64>,
    /// Broaden each temperature from the one before it (NJOY `istrap`).
    pub bootstrap: bool,
    /// The temperature of the input data in K (NJOY `temp1`; `None`: the
    /// temperature on the data). Give it only when the data is at another
    /// temperature than the one written on it.
    pub start_temperature: Option<f64>,
}

impl Broaden {
    /// Broaden to `temperatures` (K) with the default tolerance 0.001.
    pub fn new(temperatures: impl Into<Vec<f64>>) -> Broaden {
        Broaden {
            temperatures: temperatures.into(),
            tolerance: 0.001,
            max_energy: None,
            max_tolerance: None,
            integral_tolerance: None,
            bootstrap: false,
            start_temperature: None,
        }
    }
}

/// The operations that need the data at its final temperatures: they must come
/// after Broaden.
const AFTER_BROADEN: [&str; 5] = ["Unresolved", "ProbabilityTables", "Heating", "GasProduction", "Thermal"];

impl Process for Broaden {
    type Input = Pointwise;
    type Output = Pointwise;
    fn name(&self) -> &'static str {
        "Broaden"
    }
    fn describe(&self) -> String {
        format!("Broaden({})", kelvin(&self.temperatures))
    }
    fn validate(&self) -> Valid {
        temperatures_ok(&self.temperatures)?;
        if self.temperatures.windows(2).any(|w| w[0] >= w[1]) {
            return Err(format!("the temperatures must increase, not {}", kelvin(&self.temperatures)));
        }
        tolerance_ok(self.tolerance, "tolerance")?;
        opt_positive(self.max_energy, "maximum energy")?;
        opt_positive(self.max_tolerance, "maximum tolerance")?;
        opt_positive(self.integral_tolerance, "integral tolerance")?;
        if let Some(t) = self.start_temperature {
            if !t.is_finite() || t < 0.0 {
                return Err(format!("the start temperature must be 0 K or more, not {} K", t));
            }
        }
        Ok(())
    }
    fn check_state(&self, state: &mut State) -> Check {
        need_neutron(state, "Broaden")?;
        need_evaluation(state, "Broaden")?;
        for s in AFTER_BROADEN {
            if state.was_done(s) {
                return Err(format!("Broaden must come before {}: the data already has the result of {}", s, s));
            }
        }
        if state.temperatures.len() != 1 {
            return Err(format!(
                "Broaden needs data at one temperature, but the data has {}",
                kelvin(&state.temperatures)
            ));
        }
        let start = self.start_temperature.unwrap_or(state.temperatures[0]);
        if let Some(t) = self.temperatures.iter().find(|&&t| t < start && !same_temperature(t, start)) {
            return Err(format!("Broaden cannot go down from {} K to {} K", start, t));
        }
        let mut warnings = Vec::new();
        if self.start_temperature.is_none()
            && start > 0.0
            && state.was_done("Reconstruct")
            && !state.was_done("Broaden")
        {
            warnings.push(format!(
                "Broaden starts from {} K, the temperature of Reconstruct; RECONR broadens only some resonance \
                 formalisms to that temperature (not the background cross sections). Give start_temperature \
                 to say that this is what you want",
                start
            ));
        }
        state.temperatures = self.temperatures.clone();
        Ok(warnings)
    }
    fn apply(&self, input: &Pointwise, options: &Options) -> Applied<Pointwise> {
        let start = self.start_temperature.unwrap_or_else(|| input.temperatures().first().copied().unwrap_or(0.0));
        let o = api::BroadrOpts {
            mat: input.material().mat,
            temperatures: self.temperatures.clone(),
            errthn: self.tolerance,
            restart: false,
            bootstrap: self.bootstrap,
            temp1: if start == 0.0 { None } else { Some(start) },
            thnmax: self.max_energy,
            errmax: self.max_tolerance,
            errint: self.integral_tolerance,
        };
        let r = api::broadr(&endf_of(input, "Broaden")?, input.tape(), &o, options)?;
        next_pointwise(input, r.tape, record(self.describe(), &r.listing, &r.terminal), Vec::new())
    }
}

// ---------------------------------------------------------------------------
// Unresolved

/// Self-shielded cross sections in the unresolved resonance range, by the
/// Bondarenko method (UNRESR).
#[derive(Clone, Debug)]
pub struct Unresolved {
    /// The temperatures in K (`None`: all the temperatures of the data).
    pub temperatures: Option<Vec<f64>>,
    /// The background cross sections (sigma zero) in barns; 1e10 is
    /// infinite dilution.
    pub sigma_zeros: Vec<f64>,
    /// More detail in the listing.
    pub detailed_listing: bool,
}

impl Default for Unresolved {
    fn default() -> Unresolved {
        Unresolved { temperatures: None, sigma_zeros: vec![1e10], detailed_listing: false }
    }
}

impl Unresolved {
    /// With the background cross sections `sigma_zeros` (barns).
    pub fn new(sigma_zeros: impl Into<Vec<f64>>) -> Unresolved {
        Unresolved { sigma_zeros: sigma_zeros.into(), ..Default::default() }
    }
}

impl Process for Unresolved {
    type Input = Pointwise;
    type Output = Pointwise;
    fn name(&self) -> &'static str {
        "Unresolved"
    }
    fn describe(&self) -> String {
        format!("Unresolved(sigma zeros {})", list(&self.sigma_zeros))
    }
    fn validate(&self) -> Valid {
        if let Some(t) = &self.temperatures {
            temperatures_ok(t)?;
        }
        positive_list(&self.sigma_zeros, "sigma zeros")
    }
    fn check_state(&self, state: &mut State) -> Check {
        need_neutron(state, "Unresolved")?;
        need_evaluation(state, "Unresolved")?;
        not_twice(state, "Unresolved")?;
        if let Some(t) = &self.temperatures {
            on_data(state, t, "Unresolved")?;
        }
        state.sections.insert((2, 152));
        Ok(Vec::new())
    }
    fn apply(&self, input: &Pointwise, options: &Options) -> Applied<Pointwise> {
        let o = api::UnresrOpts {
            mat: input.material().mat,
            temperatures: chosen(&self.temperatures, &input.temperatures()),
            sigma_zeros: self.sigma_zeros.clone(),
            print: self.detailed_listing,
        };
        let r = api::unresr(&endf_of(input, "Unresolved")?, input.tape(), &o, options)?;
        next_pointwise(input, r.tape, record(self.describe(), &r.listing, &r.terminal), Vec::new())
    }
}

// ---------------------------------------------------------------------------
// ProbabilityTables

/// Probability tables in the unresolved resonance range, from resonance
/// ladders (PURR).
#[derive(Clone, Debug)]
pub struct ProbabilityTables {
    /// The temperatures in K (`None`: all the temperatures of the data).
    pub temperatures: Option<Vec<f64>>,
    /// The background cross sections (sigma zero) in barns.
    pub sigma_zeros: Vec<f64>,
    /// The number of probability bins (NJOY `nbin`).
    pub bins: i32,
    /// The number of resonance ladders (NJOY `nladr`).
    pub ladders: i32,
    /// More detail in the listing (NJOY `iprint`).
    pub detailed_listing: bool,
    /// The number of energy points (NJOY `nunx`; 0: all).
    pub energy_points: i32,
}

impl Default for ProbabilityTables {
    fn default() -> ProbabilityTables {
        ProbabilityTables {
            temperatures: None,
            sigma_zeros: vec![1e10],
            bins: 20,
            ladders: 64,
            detailed_listing: true,
            energy_points: 0,
        }
    }
}

impl ProbabilityTables {
    /// With the background cross sections `sigma_zeros` (barns).
    pub fn new(sigma_zeros: impl Into<Vec<f64>>) -> ProbabilityTables {
        ProbabilityTables { sigma_zeros: sigma_zeros.into(), ..Default::default() }
    }
}

impl Process for ProbabilityTables {
    type Input = Pointwise;
    type Output = Pointwise;
    fn name(&self) -> &'static str {
        "ProbabilityTables"
    }
    fn describe(&self) -> String {
        format!("ProbabilityTables({} bins, {} ladders)", self.bins, self.ladders)
    }
    fn validate(&self) -> Valid {
        if let Some(t) = &self.temperatures {
            temperatures_ok(t)?;
        }
        positive_list(&self.sigma_zeros, "sigma zeros")?;
        if self.bins < 1 || self.ladders < 1 {
            return Err(format!("bins and ladders must be 1 or more, not {} and {}", self.bins, self.ladders));
        }
        if self.energy_points < 0 {
            return Err(format!("energy points must be 0 (all) or more, not {}", self.energy_points));
        }
        Ok(())
    }
    fn check_state(&self, state: &mut State) -> Check {
        need_neutron(state, "ProbabilityTables")?;
        need_evaluation(state, "ProbabilityTables")?;
        not_twice(state, "ProbabilityTables")?;
        if let Some(t) = &self.temperatures {
            on_data(state, t, "ProbabilityTables")?;
        }
        state.sections.insert((2, 153));
        Ok(Vec::new())
    }
    fn apply(&self, input: &Pointwise, options: &Options) -> Applied<Pointwise> {
        let o = api::PurrOpts {
            mat: input.material().mat,
            temperatures: chosen(&self.temperatures, &input.temperatures()),
            sigma_zeros: self.sigma_zeros.clone(),
            nbin: self.bins,
            nladr: self.ladders,
            iprint: self.detailed_listing as i32,
            nunx: self.energy_points,
        };
        let r = api::purr(&endf_of(input, "ProbabilityTables")?, input.tape(), &o, options)?;
        next_pointwise(input, r.tape, record(self.describe(), &r.listing, &r.terminal), Vec::new())
    }
}

// ---------------------------------------------------------------------------
// Heating

macro_rules! kerma {
    ($($v:ident $doc:literal),* $(,)?) => {
        /// A partial kerma (heating) or damage value that [`Heating`] can
        /// give. The total kerma (MT301) is always given.
        #[derive(Clone, Copy, Debug, PartialEq, Eq)]
        pub enum Kerma {
            $(#[doc = $doc] $v,)*
            /// Another MT number.
            Mt(i32),
        }
        const KERMA_VARIANTS: &[Kerma] = &[$(Kerma::$v,)*];
    };
}

kerma!(
    Elastic "Elastic kerma (MT302).",
    Nonelastic "Nonelastic kerma (MT303).",
    Inelastic "Inelastic kerma (MT304).",
    Fission "Fission kerma (MT318).",
    Disappearance "Disappearance kerma (MT401).",
    Capture "Capture kerma (MT402).",
    Proton "Proton kerma (MT403).",
    Deuteron "Deuteron kerma (MT404).",
    Triton "Triton kerma (MT405).",
    Helium3 "Helium-3 kerma (MT406).",
    Alpha "Alpha kerma (MT407).",
    Photon "Photon kerma (MT442).",
    Kinematic "The kinematic kerma limit (MT443).",
    Damage "Total damage energy (MT444).",
    ElasticDamage "Elastic damage energy (MT445).",
    InelasticDamage "Inelastic damage energy (MT446).",
    DisappearanceDamage "Disappearance damage energy (MT447).",
);

impl Kerma {
    /// The MT number on the pointwise data.
    pub fn mt(&self) -> i32 {
        match self {
            Kerma::Mt(m) => *m,
            k => names::KERMA[KERMA_VARIANTS.iter().position(|v| v == k).unwrap()].1,
        }
    }

    /// The name (`elastic`, `damage`, ...; `mt-N` for another MT).
    pub fn name(&self) -> String {
        match self {
            Kerma::Mt(m) => format!("mt-{}", m),
            k => names::KERMA[KERMA_VARIANTS.iter().position(|v| v == k).unwrap()].0.to_string(),
        }
    }

    /// The kerma with this name (as [`Kerma::name`] gives it).
    pub fn from_name(name: &str) -> std::result::Result<Kerma, String> {
        let n = name.trim().to_ascii_lowercase();
        if let Some(m) = n.strip_prefix("mt-").and_then(|m| m.parse().ok()) {
            return Ok(Kerma::Mt(m));
        }
        let mt = names::lookup(&names::KERMA, name, "kerma")?;
        Ok(KERMA_VARIANTS.iter().copied().find(|k| k.mt() == mt).unwrap())
    }
}

/// The listing of [`Heating`] (NJOY `iprint`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum HeatingListing {
    /// The short listing (0).
    #[default]
    Short,
    /// The long listing (1).
    Long,
    /// The long listing and the energy balance checks (2). The check plots
    /// have more in them too.
    Checks,
}

/// Heating (kerma) and damage energy cross sections (HEATR).
#[derive(Clone, Debug, Default)]
pub struct Heating {
    /// The partial kermas to give, as well as the total (MT301).
    pub kerma: Vec<Kerma>,
    /// Q values to use in place of the ones of the evaluation: (MT, Q in
    /// eV).
    pub q_values: Vec<(i32, f64)>,
    /// Deposit the photon energy locally (NJOY `local`).
    pub local_photons: bool,
    /// The displacement energy for damage, in eV (`None`: the NJOY value
    /// for the element).
    pub displacement_energy: Option<f64>,
    /// The listing.
    pub listing: HeatingListing,
    /// Make the check plots (the plot named `heating`).
    pub plot: bool,
}

impl Heating {
    /// With the partial kermas `kerma`.
    pub fn new(kerma: impl Into<Vec<Kerma>>) -> Heating {
        Heating { kerma: kerma.into(), ..Default::default() }
    }
}

impl Process for Heating {
    type Input = Pointwise;
    type Output = Pointwise;
    fn name(&self) -> &'static str {
        "Heating"
    }
    fn describe(&self) -> String {
        if self.kerma.is_empty() {
            "Heating(total)".into()
        } else {
            let k: Vec<String> = self.kerma.iter().map(|k| k.name()).collect();
            format!("Heating({})", k.join(", "))
        }
    }
    fn validate(&self) -> Valid {
        let mut seen = BTreeSet::new();
        for k in &self.kerma {
            if !seen.insert(k.mt()) {
                return Err(format!("the kerma {} is given twice", k.name()));
            }
            if k.mt() <= 0 {
                return Err(format!("{} is not an MT number", k.mt()));
            }
        }
        if let Some((mt, q)) = self.q_values.iter().find(|(_, q)| !(q.is_finite() && *q < 99e6)) {
            return Err(format!("the Q value {} of MT{} is not supported (a variable Q value)", q, mt));
        }
        opt_positive(self.displacement_energy, "displacement energy")
    }
    fn check_state(&self, state: &mut State) -> Check {
        need_neutron(state, "Heating")?;
        need_evaluation(state, "Heating")?;
        // Heating again is right only to add other partial kermas.
        if self.kerma.is_empty() && state.was_done("Heating") {
            return Err("Heating was already done on this data (give the partial kermas to add)".into());
        }
        for k in &self.kerma {
            if state.sections.contains(&(3, k.mt())) {
                return Err(format!("the data already has MT{} ({})", k.mt(), k.name()));
            }
        }
        state.sections.insert((3, 301));
        for k in &self.kerma {
            state.sections.insert((3, k.mt()));
        }
        Ok(Vec::new())
    }
    fn apply(&self, input: &Pointwise, options: &Options) -> Applied<Pointwise> {
        let o = api::HeatrOpts {
            mat: input.material().mat,
            partial_kermas: self.kerma.iter().map(|k| k.mt()).collect(),
            q_values: self.q_values.clone(),
            ntemp: 0,
            local: self.local_photons,
            iprint: match self.listing {
                HeatingListing::Short => 0,
                HeatingListing::Long => 1,
                HeatingListing::Checks => 2,
            },
            ed: self.displacement_energy,
            plot: self.plot,
        };
        let r = api::heatr(&endf_of(input, "Heating")?, input.tape(), &o, options)?;
        let plots = r.plot.map(|p| vec![("heating".to_string(), p)]).unwrap_or_default();
        next_pointwise(input, r.tape, record(self.describe(), &r.listing, &r.terminal), plots)
    }
}

// ---------------------------------------------------------------------------
// GasProduction

/// Gas production cross sections, MT203 to MT207 (GASPR).
#[derive(Clone, Debug, Default)]
pub struct GasProduction;

impl Process for GasProduction {
    type Input = Pointwise;
    type Output = Pointwise;
    fn name(&self) -> &'static str {
        "GasProduction"
    }
    fn check_state(&self, state: &mut State) -> Check {
        need_neutron(state, "GasProduction")?;
        need_evaluation(state, "GasProduction")?;
        not_twice(state, "GasProduction")?;
        for mt in 203..=207 {
            state.sections.insert((3, mt));
        }
        Ok(Vec::new())
    }
    fn apply(&self, input: &Pointwise, options: &Options) -> Applied<Pointwise> {
        let r = api::gaspr(&endf_of(input, "GasProduction")?, input.tape(), options)?;
        next_pointwise(input, r.tape, record(self.describe(), &r.listing, &r.terminal), Vec::new())
    }
}

// ---------------------------------------------------------------------------
// Thermal

/// The thermal inelastic scattering of [`Thermal`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Inelastic {
    /// No inelastic scattering.
    None,
    /// A free gas.
    FreeGas,
    /// From the scattering law S(alpha, beta).
    Tabulated,
}

/// The order of the energy-angle data of [`Thermal`] (NJOY `iform`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ThermalLayout {
    /// Incident energy, angle, secondary energy (`iform` 0).
    EnergyAngleEnergy,
    /// Incident energy, secondary energy, angle (`iform` 1).
    EnergyEnergyAngle,
}

/// Thermal scattering cross sections and distributions (THERMR), for a
/// free gas or from a scattering law.
#[derive(Clone, Debug)]
pub struct Thermal {
    /// The thermal scattering law (`None`: a free gas).
    pub law: Option<Evaluation>,
    /// The inelastic scattering (`None`: tabulated with a law, else free
    /// gas).
    pub inelastic: Option<Inelastic>,
    /// Elastic scattering from the law (`None`: if the law has it).
    pub elastic: Option<bool>,
    /// The MT number of the inelastic reaction, 221 to 250 (`None`: 221 for
    /// a free gas; it must be given with a law).
    pub reaction: Option<i32>,
    /// The number of equi-probable angles (NJOY `nbin`).
    pub angle_bins: i32,
    /// The temperatures in K (`None`: all the temperatures of the data).
    pub temperatures: Option<Vec<f64>>,
    /// The tolerance (NJOY `tol`).
    pub tolerance: f64,
    /// The highest thermal energy, in eV (NJOY `emax`).
    pub max_energy: f64,
    /// The number of principal atoms (NJOY `natom`; `None`: 1).
    pub atoms: Option<i32>,
    /// The order of the energy-angle data (`None`: the NJOY default).
    pub layout: Option<ThermalLayout>,
    /// More detail in the listing.
    pub detailed_listing: bool,
}

impl Default for Thermal {
    fn default() -> Thermal {
        Thermal {
            law: None,
            inelastic: None,
            elastic: None,
            reaction: None,
            angle_bins: 8,
            temperatures: None,
            tolerance: 0.001,
            max_energy: 4.0,
            atoms: None,
            layout: None,
            detailed_listing: false,
        }
    }
}

impl Thermal {
    /// A free gas, as MT221.
    pub fn free_gas() -> Thermal {
        Thermal::default()
    }

    /// From the scattering law `law`, as the reaction `reaction` (MT 222 to
    /// 250).
    pub fn with_law(law: &Evaluation, reaction: i32) -> Thermal {
        Thermal { law: Some(law.clone()), reaction: Some(reaction), ..Default::default() }
    }

    fn inelastic(&self) -> Inelastic {
        self.inelastic.unwrap_or(if self.law.is_some() { Inelastic::Tabulated } else { Inelastic::FreeGas })
    }

    fn elastic(&self) -> bool {
        self.elastic.unwrap_or_else(|| self.law.as_ref().is_some_and(|l| l.sections().contains(&(7, 2))))
    }

    fn reaction(&self) -> i32 {
        self.reaction.unwrap_or(221)
    }
}

impl Process for Thermal {
    type Input = Pointwise;
    type Output = Pointwise;
    fn name(&self) -> &'static str {
        "Thermal"
    }
    fn describe(&self) -> String {
        match &self.law {
            None => format!("Thermal(free gas, MT{})", self.reaction()),
            Some(l) => format!("Thermal({}, MT{})", l.name(), self.reaction()),
        }
    }
    fn validate(&self) -> Valid {
        if let Some(l) = &self.law {
            if l.kind() != MaterialKind::ThermalScattering {
                return Err(format!("the law must be thermal scattering data, not {} data", l.kind().name()));
            }
            if !l.sections().iter().any(|&(mf, _)| mf == 7) {
                return Err("the law has no MF7 data".into());
            }
            if self.reaction.is_none() {
                return Err("give the reaction (an MT number from 222 to 250) for the law".into());
            }
        } else {
            if self.inelastic == Some(Inelastic::Tabulated) {
                return Err("tabulated inelastic scattering needs a law".into());
            }
            if self.elastic == Some(true) {
                return Err("elastic scattering needs a law".into());
            }
        }
        if !(221..=250).contains(&self.reaction()) {
            return Err(format!("the reaction must be an MT number from 221 to 250, not {}", self.reaction()));
        }
        if self.elastic() && self.reaction() == 250 {
            return Err("with elastic scattering the reaction must be from 221 to 249: the elastic data goes in \
                        the next MT (251 is the mubar MT)"
                .into());
        }
        if self.inelastic() == Inelastic::None && !self.elastic() {
            return Err("no inelastic and no elastic scattering: nothing to do".into());
        }
        if self.angle_bins < 1 {
            return Err(format!("angle bins must be 1 or more, not {}", self.angle_bins));
        }
        if let Some(t) = &self.temperatures {
            temperatures_ok(t)?;
        }
        tolerance_ok(self.tolerance, "tolerance")?;
        if !(self.max_energy.is_finite() && self.max_energy > 0.0) {
            return Err(format!("the maximum energy must be positive, not {}", self.max_energy));
        }
        if let Some(a) = self.atoms {
            if a < 1 {
                return Err(format!("atoms must be 1 or more, not {}", a));
            }
        }
        Ok(())
    }
    fn check_state(&self, state: &mut State) -> Check {
        need_neutron(state, "Thermal")?;
        if let Some(t) = &self.temperatures {
            on_data(state, t, "Thermal")?;
        }
        let mt = self.reaction();
        if state.sections.contains(&(3, mt)) {
            return Err(format!("the data already has MT{}; use another reaction number", mt));
        }
        if self.elastic() && state.sections.contains(&(3, mt + 1)) {
            return Err(format!(
                "the data already has MT{}, where the elastic data of reaction {} goes; use another reaction number",
                mt + 1,
                mt
            ));
        }
        state.sections.insert((3, mt));
        state.sections.insert((6, mt));
        if self.elastic() {
            state.sections.insert((3, mt + 1));
            state.sections.insert((6, mt + 1));
        }
        Ok(Vec::new())
    }
    fn apply(&self, input: &Pointwise, options: &Options) -> Applied<Pointwise> {
        let law = match &self.law {
            Some(l) => Some(l.binary_tape()?.clone()),
            None => None,
        };
        let o = api::ThermrOpts {
            mat_thermal: self.law.as_ref().map_or(0, |l| l.material().mat),
            mat: input.material().mat,
            nbin: self.angle_bins,
            temperatures: chosen(&self.temperatures, &input.temperatures()),
            iinc: match self.inelastic() {
                Inelastic::None => 0,
                Inelastic::FreeGas => 1,
                Inelastic::Tabulated => 2,
            },
            icoh: self.elastic() as i32,
            iform: self.layout.map(|l| match l {
                ThermalLayout::EnergyAngleEnergy => 0,
                ThermalLayout::EnergyEnergyAngle => 1,
            }),
            natom: self.atoms,
            mtref: self.reaction(),
            iprint: self.detailed_listing as i32,
            tol: self.tolerance,
            emax: self.max_energy,
        };
        let r = api::thermr(law.as_ref(), input.tape(), &o, options)?;
        next_pointwise(input, r.tape, record(self.describe(), &r.listing, &r.terminal), Vec::new())
    }
}

// ---------------------------------------------------------------------------
// Group structures and weights

/// A group structure: a built-in one by name, or the bounds.
#[derive(Clone, Debug, PartialEq)]
pub enum Groups {
    /// A built-in structure, for example `vitamin-j-175` (see
    /// [`neutron_group_names`] and [`photon_group_names`]).
    Named(String),
    /// The group bounds in eV, in increasing order (the number of groups
    /// plus one values).
    Bounds(Vec<f64>),
}

impl Groups {
    /// A built-in structure.
    pub fn named(name: &str) -> Groups {
        Groups::Named(name.to_string())
    }

    /// The NJOY option and bounds.
    fn resolve(&self, table: &[(&str, i32)], what: &str) -> std::result::Result<(i32, Vec<f64>), String> {
        match self {
            Groups::Named(n) => Ok((names::lookup(table, n, what)?, Vec::new())),
            Groups::Bounds(b) => {
                if b.len() < 2 {
                    return Err(format!("the {} bounds need two values or more", what));
                }
                if b.iter().any(|x| !(x.is_finite() && *x >= 0.0)) {
                    return Err(format!("the {} bounds must be 0 or more", what));
                }
                if b.windows(2).any(|w| w[0] >= w[1]) {
                    return Err(format!("the {} bounds must increase", what));
                }
                Ok((1, b.clone()))
            }
        }
    }

    fn describe(&self) -> String {
        match self {
            Groups::Named(n) => n.clone(),
            Groups::Bounds(b) => format!("{} groups", b.len().saturating_sub(1)),
        }
    }
}

impl From<&str> for Groups {
    fn from(s: &str) -> Groups {
        Groups::named(s)
    }
}

impl From<Vec<f64>> for Groups {
    fn from(b: Vec<f64>) -> Groups {
        Groups::Bounds(b)
    }
}

/// The names of the built-in neutron group structures.
pub fn neutron_group_names() -> Vec<&'static str> {
    names::NEUTRON_GROUPS.iter().map(|g| g.0).collect()
}

/// The names of the built-in photon group structures.
pub fn photon_group_names() -> Vec<&'static str> {
    names::PHOTON_GROUPS.iter().map(|g| g.0).collect()
}

/// The weight function (flux spectrum) of [`GroupAverage`] (NJOY `iwt`).
#[derive(Clone, Debug, Default, PartialEq)]
pub enum Weight {
    /// A tabulated function: the values of an ENDF TAB1 record.
    Tabulated(Vec<f64>),
    /// Constant.
    Constant,
    /// 1/E.
    #[default]
    InverseE,
    /// A thermal Maxwellian, 1/E and a fission spectrum.
    ThermalFission {
        /// The thermal to 1/E break energy, in eV.
        thermal_break: f64,
        /// The thermal temperature, in eV.
        thermal_temperature: f64,
        /// The 1/E to fission break energy, in eV.
        fission_break: f64,
        /// The fission temperature, in eV.
        fission_temperature: f64,
    },
    /// The EPRI-CELL LWR spectrum.
    EpriCell,
    /// Thermal, 1/E, fission and fusion.
    FissionFusion,
    /// Thermal (temperature dependent), 1/E, fission and fusion.
    FissionFusionThermal,
    /// Thermal, 1/E, fast reactor, fission and fusion.
    FastReactor,
    /// The CLAW weight function.
    Claw,
    /// The CLAW weight function with a PWR thermal part.
    ClawPwr,
    /// The VITAMIN-E weight function.
    VitaminE,
    /// The VITAMIN-E weight function with a fine thermal part.
    VitaminEThermal,
}

impl Weight {
    fn iwt(&self) -> (i32, Vec<f64>) {
        match self {
            Weight::Tabulated(v) => (1, v.clone()),
            Weight::Constant => (2, Vec::new()),
            Weight::InverseE => (3, Vec::new()),
            Weight::ThermalFission { thermal_break, thermal_temperature, fission_break, fission_temperature } => {
                (4, vec![*thermal_break, *thermal_temperature, *fission_break, *fission_temperature])
            }
            Weight::EpriCell => (5, Vec::new()),
            Weight::FissionFusion => (6, Vec::new()),
            Weight::FissionFusionThermal => (7, Vec::new()),
            Weight::FastReactor => (8, Vec::new()),
            Weight::Claw => (9, Vec::new()),
            Weight::ClawPwr => (10, Vec::new()),
            Weight::VitaminE => (11, Vec::new()),
            Weight::VitaminEThermal => (12, Vec::new()),
        }
    }
}

/// Check a TAB1 record: C1 C2 L1 L2 NR NP, NR pairs, NP pairs.
fn tab1_ok(v: &[f64]) -> Valid {
    let bad = || "the tabulated weight is not a TAB1 record (c1 c2 l1 l2 nr np, nr pairs, np pairs)".to_string();
    if v.len() < 6 {
        return Err(bad());
    }
    let (nr, np) = (v[4], v[5]);
    if nr < 1.0 || np < 2.0 || nr.fract() != 0.0 || np.fract() != 0.0 {
        return Err(bad());
    }
    if v.len() != 6 + 2 * nr as usize + 2 * np as usize {
        return Err(bad());
    }
    Ok(())
}

/// The flux calculator of [`GroupAverage`]: GROUPR computes the weight
/// flux for a material in a moderator (NJOY card 8a).
#[derive(Clone, Debug, PartialEq)]
pub struct FluxCalculator {
    /// The upper energy of the calculation, in eV.
    pub upper_energy: f64,
    /// The potential scattering cross section, in barns.
    pub potential_cross_section: f64,
    /// The maximum number of points of the flux.
    pub max_points: i32,
    /// The index of the sigma zero to use (1 is the first).
    pub sigma_zero_index: i32,
    /// The alpha of an admixed moderator (0: none).
    pub admixed_alpha: f64,
    /// The cross section of the admixed moderator, in barns.
    pub admixed_cross_section: f64,
    /// The heterogeneity parameter.
    pub heterogeneity: f64,
    /// The alpha of an external moderator (0: none).
    pub external_alpha: f64,
    /// The fraction of the external moderator.
    pub external_fraction: f64,
}

impl Default for FluxCalculator {
    fn default() -> FluxCalculator {
        FluxCalculator {
            upper_energy: 0.0,
            potential_cross_section: 0.0,
            max_points: 0,
            sigma_zero_index: 1,
            admixed_alpha: 0.0,
            admixed_cross_section: 0.0,
            heterogeneity: 0.0,
            external_alpha: 0.0,
            external_fraction: 0.0,
        }
    }
}

// ---------------------------------------------------------------------------
// GroupAverage

/// Multigroup cross sections and matrices of neutron data (GROUPR).
#[derive(Clone, Debug)]
pub struct GroupAverage {
    /// The neutron group structure.
    pub groups: Groups,
    /// The photon group structure, for photon production (`None`: no
    /// photon groups).
    pub photon_groups: Option<Groups>,
    /// The weight function.
    pub weight: Weight,
    /// Compute the weight flux (`None`: use `weight` as it is).
    pub flux: Option<FluxCalculator>,
    /// The Legendre order.
    pub legendre_order: i32,
    /// The temperatures in K (`None`: all the temperatures of the data).
    pub temperatures: Option<Vec<f64>>,
    /// The background cross sections (sigma zero) in barns.
    pub sigma_zeros: Vec<f64>,
    /// The reactions: (MF, MT); an MT of `None` is all the reactions of
    /// that MF.
    pub reactions: Vec<(i32, Option<i32>)>,
    /// The title of the run.
    pub title: String,
    /// Smooth the weight (NJOY `ismooth`).
    pub smoothing: bool,
    /// More detail in the listing.
    pub detailed_listing: bool,
}

impl GroupAverage {
    /// Into the groups `groups`, with the defaults: 1/E weight, Legendre
    /// order 3, infinite dilution, all the temperatures, and all the MF3
    /// and MF6 reactions.
    pub fn new(groups: impl Into<Groups>) -> GroupAverage {
        GroupAverage {
            groups: groups.into(),
            photon_groups: None,
            weight: Weight::default(),
            flux: None,
            legendre_order: 3,
            temperatures: None,
            sigma_zeros: vec![1e10],
            reactions: vec![(3, None), (6, None)],
            title: String::new(),
            smoothing: true,
            detailed_listing: false,
        }
    }
}

impl Process for GroupAverage {
    type Input = Pointwise;
    type Output = Groupwise;
    fn name(&self) -> &'static str {
        "GroupAverage"
    }
    fn describe(&self) -> String {
        format!("GroupAverage({})", self.groups.describe())
    }
    fn validate(&self) -> Valid {
        self.groups.resolve(&names::NEUTRON_GROUPS, "neutron group")?;
        if let Some(g) = &self.photon_groups {
            g.resolve(&names::PHOTON_GROUPS, "photon group")?;
        }
        if let Weight::Tabulated(v) = &self.weight {
            tab1_ok(v)?;
        }
        if let Some(f) = &self.flux {
            if f.sigma_zero_index < 1 || f.sigma_zero_index as usize > self.sigma_zeros.len() {
                return Err(format!("the flux sigma zero index {} is not a sigma zero", f.sigma_zero_index));
            }
        }
        if !(0..=64).contains(&self.legendre_order) {
            return Err(format!("the Legendre order must be 0 to 64, not {}", self.legendre_order));
        }
        if let Some(t) = &self.temperatures {
            temperatures_ok(t)?;
        }
        positive_list(&self.sigma_zeros, "sigma zeros")?;
        if self.reactions.is_empty() {
            return Err("no reaction".into());
        }
        if let Some(r) = self.reactions.iter().find(|r| r.0 <= 0 || r.1.is_some_and(|m| m <= 0)) {
            return Err(format!("the reaction {:?} is not an MF and an MT", r));
        }
        if self.photon_groups.is_none() {
            if let Some(r) = self.reactions.iter().find(|r| matches!(r.0, 12..=18)) {
                return Err(format!("the reaction MF{} needs photon groups", r.0));
            }
        }
        max_chars(&self.title, 66, "title")
    }
    fn check_state(&self, state: &mut State) -> Check {
        need_neutron(state, "GroupAverage")?;
        need_evaluation(state, "GroupAverage")?;
        let ts = chosen(&self.temperatures, &state.temperatures);
        on_data(state, &ts, "GroupAverage")?;
        let mut w = Vec::new();
        if ts.contains(&0.0) && !state.was_done("Broaden") {
            w.push("the data is at 0 K and was not broadened; use Broaden first for data at a temperature".into());
        }
        state.temperatures = ts;
        state.sections.clear();
        state.has_pointwise = true;
        Ok(w)
    }
    fn apply(&self, input: &Pointwise, options: &Options) -> Applied<Groupwise> {
        let (ign, neutron_groups) =
            self.groups.resolve(&names::NEUTRON_GROUPS, "neutron group").map_err(Failure::Data)?;
        let (igg, gamma_groups) = match &self.photon_groups {
            Some(g) => g.resolve(&names::PHOTON_GROUPS, "photon group").map_err(Failure::Data)?,
            None => (0, Vec::new()),
        };
        let (iwt, weight) = self.weight.iwt();
        let o = api::GrouprOpts {
            mat: input.material().mat,
            ign,
            igg,
            iwt: if self.flux.is_some() { -iwt } else { iwt },
            lord: self.legendre_order,
            iprint: self.detailed_listing as i32,
            ismooth: self.smoothing as i32,
            title: self.title.clone(),
            temperatures: chosen(&self.temperatures, &input.temperatures()),
            sigma_zeros: self.sigma_zeros.clone(),
            neutron_groups,
            gamma_groups,
            weight,
            flux: self.flux.as_ref().map(|f| api::GrouprFlux {
                fehi: f.upper_energy,
                sigpot: f.potential_cross_section,
                nflmax: f.max_points,
                jsigz: f.sigma_zero_index,
                alpha2: f.admixed_alpha,
                sam: f.admixed_cross_section,
                beta: f.heterogeneity,
                alpha3: f.external_alpha,
                gamma: f.external_fraction,
            }),
            reactions: self.reactions.iter().map(|&(mf, mt)| (mf, mt, String::new())).collect(),
            output: Mode::Binary,
        };
        let r = api::groupr(&endf_of(input, "GroupAverage")?, input.tape(), &o, options)?;
        next_groupwise(input, r.tape, record(self.describe(), &r.listing, &r.terminal))
    }
}

// ---------------------------------------------------------------------------
// PhotonGroupAverage

/// The weight function of [`PhotonGroupAverage`] (NJOY `iwt`).
#[derive(Clone, Debug, Default, PartialEq)]
pub enum PhotonWeight {
    /// A tabulated function: the values of an ENDF TAB1 record.
    Tabulated(Vec<f64>),
    /// Constant.
    Constant,
    /// 1/E with high and low energy roll-offs.
    #[default]
    InverseE,
}

/// Multigroup photon interaction cross sections (GAMINR).
#[derive(Clone, Debug)]
pub struct PhotonGroupAverage {
    /// The photon group structure.
    pub groups: Groups,
    /// The weight function.
    pub weight: PhotonWeight,
    /// The Legendre order.
    pub legendre_order: i32,
    /// The reactions (MF, MT) to do first.
    pub reactions: Vec<(i32, i32)>,
    /// Then do all the standard reactions.
    pub all_reactions: bool,
    /// The title of the run.
    pub title: String,
    /// More detail in the listing.
    pub detailed_listing: bool,
    /// The evaluation with the form factors (MF27) of the same material, if
    /// they are not in the evaluation of the data. Older libraries (before
    /// ENDF-6) keep them on a separate tape.
    pub form_factors: Option<Evaluation>,
}

impl PhotonGroupAverage {
    /// Into the groups `groups`, with a 1/E weight, Legendre order 3 and
    /// all the reactions.
    pub fn new(groups: impl Into<Groups>) -> PhotonGroupAverage {
        PhotonGroupAverage {
            groups: groups.into(),
            weight: PhotonWeight::InverseE,
            legendre_order: 3,
            reactions: Vec::new(),
            all_reactions: true,
            title: String::new(),
            detailed_listing: true,
            form_factors: None,
        }
    }
}

impl Process for PhotonGroupAverage {
    type Input = Pointwise;
    type Output = Groupwise;
    fn name(&self) -> &'static str {
        "PhotonGroupAverage"
    }
    fn describe(&self) -> String {
        format!("PhotonGroupAverage({})", self.groups.describe())
    }
    fn validate(&self) -> Valid {
        self.groups.resolve(&names::PHOTON_GROUPS, "photon group")?;
        if let PhotonWeight::Tabulated(v) = &self.weight {
            tab1_ok(v)?;
        }
        if !(0..=64).contains(&self.legendre_order) {
            return Err(format!("the Legendre order must be 0 to 64, not {}", self.legendre_order));
        }
        if let Some(r) = self.reactions.iter().find(|r| r.0 <= 0 || r.1 <= 0) {
            return Err(format!("the reaction {:?} is not an MF and an MT", r));
        }
        if self.reactions.is_empty() && !self.all_reactions {
            return Err("no reaction".into());
        }
        max_chars(&self.title, 66, "title")
    }
    fn check_state(&self, state: &mut State) -> Check {
        if state.material != MaterialKind::Photon {
            return Err(format!("PhotonGroupAverage needs photon data, not {} data", state.material.name()));
        }
        match &self.form_factors {
            Some(f) if f.material().mat != state.mat => {
                return Err(format!(
                    "the form factors are for {} (MAT {}), not for MAT {}",
                    f.name(),
                    f.material().mat,
                    state.mat
                ))
            }
            Some(_) => {}
            None => need_evaluation(state, "PhotonGroupAverage")?,
        }
        state.sections.clear();
        state.has_pointwise = true;
        Ok(Vec::new())
    }
    fn apply(&self, input: &Pointwise, options: &Options) -> Applied<Groupwise> {
        let (igg, groups) = self.groups.resolve(&names::PHOTON_GROUPS, "photon group").map_err(Failure::Data)?;
        let (iwt, weight) = match &self.weight {
            PhotonWeight::Tabulated(v) => (1, v.clone()),
            PhotonWeight::Constant => (2, Vec::new()),
            PhotonWeight::InverseE => (3, Vec::new()),
        };
        let o = api::GaminrOpts {
            materials: vec![input.material().mat],
            igg,
            iwt,
            lord: self.legendre_order,
            iprint: self.detailed_listing as i32,
            title: self.title.clone(),
            groups,
            weight,
            reactions: self.reactions.iter().map(|&(mf, mt)| (mf, mt, String::new())).collect(),
            auto: self.all_reactions,
            // NJOY writes no title word (NTW=0) in a binary GAMINR tape, and
            // MODER then reads the group bounds one word off when it writes
            // text. The text output has the title word: convert that.
            output: Mode::Text,
        };
        let endf = match &self.form_factors {
            Some(f) => {
                if f.material().mat != input.material().mat {
                    return Err(Failure::Data(format!(
                        "the form factors are for {}, not for {}",
                        f.name(),
                        input.name()
                    )));
                }
                f.binary_tape()?.clone()
            }
            None => {
                let e = input.evaluation().ok_or_else(|| {
                    Failure::Data("PhotonGroupAverage needs the evaluation of the pointwise data".into())
                })?;
                if !e.sections().iter().any(|&(mf, _)| mf == 27) {
                    return Err(Failure::Data(format!(
                        "the evaluation of {} has no form factors (MF27): give them in form_factors",
                        input.name()
                    )));
                }
                e.binary_tape()?.clone()
            }
        };
        let r = api::gaminr(&endf, input.tape(), &o, options)?;
        let tape = super::format::in_mode(&r.tape, Mode::Binary)?;
        next_groupwise(input, tape, record(self.describe(), &r.listing, &r.terminal))
    }
}

// ---------------------------------------------------------------------------
// DtfTables

/// The thermal part of a [`DtfLayout::Table`].
#[derive(Clone, Debug, PartialEq)]
pub struct DtfThermal {
    /// The number of thermal groups.
    pub groups: i32,
    /// The MT of the thermal incoherent data.
    pub incoherent_mt: i32,
    /// The MT of the thermal coherent data.
    pub coherent_mt: i32,
    /// The number of coherent Legendre orders.
    pub coherent_orders: i32,
}

/// One edit (a row) of a [`DtfLayout::Table`].
#[derive(Clone, Debug, PartialEq)]
pub struct DtfEdit {
    /// The position in the table.
    pub position: i32,
    /// The MT number.
    pub mt: i32,
    /// The multiplicity.
    pub multiplicity: i32,
}

/// The layout of the neutron tables of [`DtfTables`].
#[derive(Clone, Debug, PartialEq)]
pub enum DtfLayout {
    /// The CLAW layout.
    Claw {
        /// The number of tables (Legendre orders).
        tables: i32,
        /// The number of groups.
        groups: i32,
    },
    /// A layout of your own.
    Table {
        /// The number of tables (Legendre orders).
        tables: i32,
        /// The number of groups.
        groups: i32,
        /// The position of the total cross section.
        total_position: i32,
        /// The position of the in-group scattering.
        in_group_position: i32,
        /// The length of a table.
        length: i32,
        /// The thermal data (`None`: none).
        thermal: Option<DtfThermal>,
        /// The names of the edits (6 characters; `total_position - 3` of
        /// them).
        edit_names: Vec<String>,
        /// The edits.
        edits: Vec<DtfEdit>,
    },
    /// No neutron tables (photon tables only).
    None,
}

/// How the plots of [`DtfTables`] are put on the pages.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum DtfPlot {
    /// No plot.
    #[default]
    None,
    /// One plot on each page.
    OnePerPage,
    /// Four plots on each page.
    FourPerPage,
}

/// DTF format tables, for discrete ordinates codes (DTFR).
#[derive(Clone, Debug)]
pub struct DtfTables {
    /// The layout of the neutron tables.
    pub layout: DtfLayout,
    /// The number of photon tables.
    pub photon_tables: i32,
    /// The number of photon groups.
    pub photon_groups: i32,
    /// The name of the material in the tables (6 characters; `None`: the
    /// material name).
    pub name: Option<String>,
    /// The index of the sigma zero to use (1 is the first).
    pub sigma_zero_index: i32,
    /// The temperature in K (`None`: the first one of the data).
    pub temperature: Option<f64>,
    /// More detail in the listing.
    pub detailed_listing: bool,
    /// The plots (the plot named `dtf`).
    pub plot: DtfPlot,
}

impl DtfTables {
    /// Tables with the layout `layout`.
    pub fn new(layout: DtfLayout) -> DtfTables {
        DtfTables {
            layout,
            photon_tables: 0,
            photon_groups: 0,
            name: None,
            sigma_zero_index: 1,
            temperature: None,
            detailed_listing: false,
            plot: DtfPlot::None,
        }
    }

    /// Tables in the CLAW layout.
    pub fn claw(tables: i32, groups: i32) -> DtfTables {
        DtfTables::new(DtfLayout::Claw { tables, groups })
    }
}

impl Process for DtfTables {
    type Input = Groupwise;
    type Output = Product;
    fn name(&self) -> &'static str {
        "DtfTables"
    }
    fn describe(&self) -> String {
        match &self.layout {
            DtfLayout::Claw { tables, groups } => format!("DtfTables(CLAW, {} tables, {} groups)", tables, groups),
            DtfLayout::Table { tables, groups, .. } => format!("DtfTables({} tables, {} groups)", tables, groups),
            DtfLayout::None => format!("DtfTables({} photon tables)", self.photon_tables),
        }
    }
    fn validate(&self) -> Valid {
        match &self.layout {
            DtfLayout::Claw { tables, groups } => {
                if *tables < 1 || *groups < 1 {
                    return Err("tables and groups must be 1 or more".into());
                }
            }
            DtfLayout::Table {
                tables,
                groups,
                total_position,
                in_group_position,
                length,
                thermal,
                edit_names,
                edits,
            } => {
                if *tables < 1 || *groups < 1 {
                    return Err("tables and groups must be 1 or more".into());
                }
                if *total_position < 1 || *in_group_position < 1 || *length < 1 {
                    return Err("the positions and the table length must be 1 or more".into());
                }
                if (!edits.is_empty() || !edit_names.is_empty()) && edit_names.len() as i32 != total_position - 3 {
                    return Err(format!(
                        "give {} edit names (total position - 3), not {}",
                        total_position - 3,
                        edit_names.len()
                    ));
                }
                for n in edit_names {
                    max_chars(n, 6, "edit name")?;
                }
                if let Some(e) = edits.iter().find(|e| e.position < 1 || e.position > *length) {
                    return Err(format!("the edit position {} is not in the table", e.position));
                }
                if let Some(t) = thermal {
                    if t.groups < 1 {
                        return Err("the thermal groups must be 1 or more".into());
                    }
                }
            }
            DtfLayout::None => {
                if self.photon_tables < 1 {
                    return Err("no neutron tables and no photon tables".into());
                }
            }
        }
        if self.photon_tables < 0 || self.photon_groups < 0 || (self.photon_tables > 0) != (self.photon_groups > 0) {
            return Err("give both photon tables and photon groups, or neither".into());
        }
        if let Some(n) = &self.name {
            max_chars(n, 6, "name")?;
        }
        if self.sigma_zero_index < 1 {
            return Err(format!("the sigma zero index must be 1 or more, not {}", self.sigma_zero_index));
        }
        if let Some(t) = self.temperature {
            temperatures_ok(&[t])?;
        }
        Ok(())
    }
    fn check_state(&self, state: &mut State) -> Check {
        if let Some(t) = self.temperature {
            on_data(state, &[t], "DtfTables")?;
        }
        Ok(Vec::new())
    }
    fn apply(&self, input: &Groupwise, options: &Options) -> Applied<Product> {
        let mut o = api::DtfrOpts {
            iprint: self.detailed_listing as i32,
            ifilm: match self.plot {
                DtfPlot::None => 0,
                DtfPlot::OnePerPage => 1,
                DtfPlot::FourPerPage => 2,
            },
            nptabl: self.photon_tables,
            ngp: self.photon_groups,
            plot: self.plot != DtfPlot::None,
            ..Default::default()
        };
        match &self.layout {
            DtfLayout::Claw { tables, groups } => {
                o.iedit = 1;
                o.nlmax = *tables;
                o.ng = *groups;
            }
            DtfLayout::Table {
                tables,
                groups,
                total_position,
                in_group_position,
                length,
                thermal,
                edit_names,
                edits,
            } => {
                o.nlmax = *tables;
                o.ng = *groups;
                o.iptotl = *total_position;
                o.ipingp = *in_group_position;
                o.itabl = *length;
                if let Some(t) = thermal {
                    o.nthrm = t.groups;
                    o.mti = t.incoherent_mt;
                    o.mtc = t.coherent_mt;
                    o.nlc = t.coherent_orders;
                }
                o.edit_names = edit_names.clone();
                o.edits = edits.iter().map(|e| (e.position, e.mt, e.multiplicity)).collect();
            }
            DtfLayout::None => {}
        }
        let name = self.name.clone().unwrap_or_else(|| input.name().chars().take(6).collect());
        let temperature = self.temperature.unwrap_or_else(|| input.temperatures().first().copied().unwrap_or(0.0));
        o.materials = vec![(name, input.material().mat, self.sigma_zero_index, temperature)];
        let pendf = input.pointwise().map(|p| p.tape());
        let r = api::dtfr(input.tape(), pendf, &o, options)?;
        let plots = r.plot.map(|p| vec![("dtf".to_string(), p)]).unwrap_or_default();
        Ok(product("dtf", input, r.tape, record(self.describe(), &r.listing, &r.terminal), plots))
    }
}

// ---------------------------------------------------------------------------
// PowrLibrary

/// The settings of a fast library of [`PowrLibrary`].
#[derive(Clone, Debug, PartialEq)]
pub struct FastLibrary {
    /// The reference temperature in K (`None`: the lowest temperature of the data).
    pub reference_temperature: Option<f64>,
    /// Give the self-shielding factors (f-factors).
    pub self_shielding: bool,
    /// The largest number of sigma zeros (0: all).
    pub max_sigma_zeros: i32,
    /// The index of the reference sigma zero (1 is the first).
    pub reference_sigma_zero: i32,
    /// The name of the nuclide (12 characters; `None`: the material name).
    pub name: Option<String>,
    /// The name of the fission spectrum (40 characters).
    pub fission_spectrum: String,
}

impl Default for FastLibrary {
    fn default() -> FastLibrary {
        FastLibrary {
            reference_temperature: None,
            self_shielding: true,
            max_sigma_zeros: 0,
            reference_sigma_zero: 1,
            name: None,
            fission_spectrum: String::new(),
        }
    }
}

/// The settings of a thermal library of [`PowrLibrary`].
#[derive(Clone, Debug, PartialEq)]
pub struct ThermalLibrary {
    /// The temperature identifier.
    pub temperature_id: i32,
    /// The name of the isotope (12 characters; `None`: the material name).
    pub name: Option<String>,
    /// Apply the transport correction.
    pub transport_correction: bool,
    /// The MT of the thermal inelastic data.
    pub inelastic_mt: i32,
    /// The MT of the thermal elastic data.
    pub elastic_mt: i32,
    /// Up to 8 values: xi, alpha, mubar, nu, kappa fission, kappa capture,
    /// lambda, sigma s.
    pub values: Vec<f64>,
}

impl Default for ThermalLibrary {
    fn default() -> ThermalLibrary {
        ThermalLibrary {
            temperature_id: 300,
            name: None,
            transport_correction: false,
            inelastic_mt: 0,
            elastic_mt: 0,
            values: Vec::new(),
        }
    }
}

/// The library that [`PowrLibrary`] makes.
#[derive(Clone, Debug, PartialEq)]
pub enum PowrKind {
    /// The EPRI-CELL fast library (GAMTAP).
    Fast(FastLibrary),
    /// The EPRI-CELL thermal library (LIBRAR).
    Thermal(ThermalLibrary),
    /// The EPRI-CPM library (CLIB): the NJOY input cards after card 2, as
    /// in a deck.
    Cpm(String),
}

/// Libraries for the EPRI-CELL and EPRI-CPM codes (POWR).
#[derive(Clone, Debug)]
pub struct PowrLibrary {
    /// The library.
    pub library: PowrKind,
    /// Collapse the groups.
    pub collapse: bool,
    /// More detail in the listing.
    pub detailed_listing: bool,
}

impl PowrLibrary {
    /// A library of the kind `library`.
    pub fn new(library: PowrKind) -> PowrLibrary {
        PowrLibrary { library, collapse: true, detailed_listing: false }
    }

    /// A fast library with the default settings.
    pub fn fast() -> PowrLibrary {
        PowrLibrary::new(PowrKind::Fast(FastLibrary::default()))
    }

    /// A thermal library with the default settings.
    pub fn thermal() -> PowrLibrary {
        PowrLibrary::new(PowrKind::Thermal(ThermalLibrary::default()))
    }
}

impl Process for PowrLibrary {
    type Input = Groupwise;
    type Output = Product;
    fn name(&self) -> &'static str {
        "PowrLibrary"
    }
    fn describe(&self) -> String {
        match &self.library {
            PowrKind::Fast(_) => "PowrLibrary(fast)".into(),
            PowrKind::Thermal(_) => "PowrLibrary(thermal)".into(),
            PowrKind::Cpm(_) => "PowrLibrary(cpm)".into(),
        }
    }
    fn validate(&self) -> Valid {
        match &self.library {
            PowrKind::Fast(f) => {
                if let Some(n) = &f.name {
                    max_chars(n, 12, "name")?;
                }
                max_chars(&f.fission_spectrum, 40, "fission spectrum")?;
                if let Some(t) = f.reference_temperature {
                    temperatures_ok(&[t])?;
                }
                if f.max_sigma_zeros < 0 || f.reference_sigma_zero < 1 {
                    return Err("the sigma zero settings must be 0 or more (index 1 or more)".into());
                }
            }
            PowrKind::Thermal(t) => {
                if let Some(n) = &t.name {
                    max_chars(n, 12, "name")?;
                }
                if t.values.len() > 8 {
                    return Err(format!("at most 8 values, not {}", t.values.len()));
                }
            }
            PowrKind::Cpm(c) => {
                if c.trim().is_empty() {
                    return Err("the CPM library needs its input cards".into());
                }
            }
        }
        Ok(())
    }
    fn check_state(&self, state: &mut State) -> Check {
        need_neutron(state, "PowrLibrary")?;
        Ok(Vec::new())
    }
    fn apply(&self, input: &Groupwise, options: &Options) -> Applied<Product> {
        let mat = input.material().mat;
        let name = |n: &Option<String>| n.clone().unwrap_or_else(|| input.name().chars().take(12).collect());
        let lib = match &self.library {
            PowrKind::Fast(f) => api::PowrLib::Fast(vec![api::PowrFast {
                mat,
                rtemp: f
                    .reference_temperature
                    .unwrap_or_else(|| input.temperatures().into_iter().fold(f64::INFINITY, f64::min).min(1e30)),
                iff: f.self_shielding as i32,
                nsgz: f.max_sigma_zeros,
                izref: f.reference_sigma_zero,
                name: name(&f.name),
                fission_spectrum: f.fission_spectrum.clone(),
            }]),
            PowrKind::Thermal(t) => api::PowrLib::Thermal(vec![api::PowrThermal {
                mat,
                idtemp: t.temperature_id,
                name: name(&t.name),
                itrc: t.transport_correction as i32,
                mti: t.inelastic_mt,
                mtc: t.elastic_mt,
                values: t.values.clone(),
            }]),
            PowrKind::Cpm(c) => api::PowrLib::Cpm(c.clone()),
        };
        let o = api::PowrOpts { lib, iprint: self.detailed_listing as i32, iclaps: (!self.collapse) as i32 };
        let r = api::powr(input.tape(), &o, options)?;
        Ok(product("powr", input, r.tape, record(self.describe(), &r.listing, &r.terminal), Vec::new()))
    }
}

pipe!(
    Reconstruct,
    Broaden,
    Unresolved,
    ProbabilityTables,
    Heating,
    GasProduction,
    Thermal,
    GroupAverage,
    PhotonGroupAverage,
    DtfTables,
    PowrLibrary,
);

#[cfg(test)]
mod tests {
    //! Unit tests of the settings and order checks of each operation, on a
    //! hand-made state. No module runs.

    use super::*;
    use crate::flow::testing::{state, Fake};

    fn refused(op: &impl Process, s: &mut State) -> String {
        op.check_state(s).unwrap_err()
    }

    #[test]
    fn reconstruct_needs_cross_sections() {
        let mut s = state(&[0.0], &[(1, 451), (2, 151)], &[]);
        assert!(refused(&Reconstruct::default(), &mut s).contains("no cross sections"));
        for mf in [3, 10, 13, 23] {
            let mut s = state(&[0.0], &[(mf, 1)], &[]);
            assert!(Reconstruct::default().check_state(&mut s).is_ok(), "MF{}", mf);
        }
    }

    #[test]
    fn reconstruct_refuses_a_scattering_law() {
        let mut s = state(&[0.0], &[(7, 4)], &[]);
        s.material = MaterialKind::ThermalScattering;
        assert!(refused(&Reconstruct::default(), &mut s).contains("Thermal(law=...)"));
    }

    #[test]
    fn reconstruct_sets_the_temperature_and_warns_on_a_large_tolerance() {
        let mut s = state(&[300.0], &[(3, 1)], &[]);
        let op = Reconstruct { tolerance: 0.05, temperature: Some(293.6), ..Default::default() };
        let w = op.check_state(&mut s).unwrap();
        assert_eq!(w.len(), 1);
        assert!(w[0].contains("large"));
        assert_eq!(s.temperatures, vec![293.6]);
    }

    #[test]
    fn reconstruct_settings() {
        assert!(Reconstruct::with_tolerance(0.0).validate().is_err());
        let r = Reconstruct { extra_energies: vec![2.0, 1.0], ..Default::default() };
        assert!(r.validate().unwrap_err().contains("increase"));
        let r = Reconstruct { label: "x".repeat(67), ..Default::default() };
        assert!(r.validate().unwrap_err().contains("label"));
        assert!(Reconstruct::default().validate().is_ok());
    }

    #[test]
    fn broaden_temperatures_must_increase() {
        assert!(Broaden::new([600.0, 300.0]).validate().unwrap_err().contains("increase"));
        assert!(Broaden::new([300.0, 300.0]).validate().is_err());
        assert!(Broaden::new([-1.0]).validate().is_err());
        assert!(Broaden::new([300.0, 600.0]).validate().is_ok());
    }

    #[test]
    fn broaden_sets_the_new_temperatures() {
        let mut s = state(&[0.0], &[(3, 1)], &["Reconstruct"]);
        assert!(Broaden::new([300.0, 600.0]).check_state(&mut s).unwrap().is_empty());
        assert_eq!(s.temperatures, vec![300.0, 600.0]);
    }

    #[test]
    fn broaden_comes_before_the_operations_that_need_the_temperature() {
        for after in AFTER_BROADEN {
            let mut s = state(&[0.0], &[(3, 1)], &[after]);
            assert!(refused(&Broaden::new([300.0]), &mut s).contains(&format!("before {}", after)));
        }
    }

    #[test]
    fn broaden_needs_one_temperature_and_cannot_go_down() {
        let mut s = state(&[300.0, 600.0], &[(3, 1)], &[]);
        assert!(refused(&Broaden::new([900.0]), &mut s).contains("one temperature"));
        let mut s = state(&[600.0], &[(3, 1)], &[]);
        assert!(refused(&Broaden::new([300.0]), &mut s).contains("go down"));
    }

    #[test]
    fn broaden_warns_after_reconstruct_at_a_temperature() {
        let mut s = state(&[293.6], &[(3, 1)], &["Reconstruct"]);
        let w = Broaden::new([600.0]).check_state(&mut s).unwrap();
        assert_eq!(w.len(), 1);
        assert!(w[0].contains("start_temperature"));
        let mut s = state(&[293.6], &[(3, 1)], &["Reconstruct"]);
        let b = Broaden { start_temperature: Some(293.6), ..Broaden::new([600.0]) };
        assert!(b.check_state(&mut s).unwrap().is_empty());
    }

    #[test]
    fn operations_need_neutron_data_and_the_evaluation() {
        let mut s = state(&[0.0], &[(3, 1)], &[]);
        s.material = MaterialKind::Photon;
        assert!(refused(&Heating::default(), &mut s).contains("neutron"));
        let mut s = state(&[0.0], &[(3, 1)], &[]);
        s.has_evaluation = false;
        assert!(refused(&GasProduction, &mut s).contains("with_evaluation"));
    }

    #[test]
    fn some_operations_are_done_once() {
        let mut s = state(&[300.0], &[(3, 1)], &["Unresolved"]);
        assert!(refused(&Unresolved::default(), &mut s).contains("already done"));
        let mut s = state(&[300.0], &[(3, 1)], &["ProbabilityTables"]);
        assert!(refused(&ProbabilityTables::default(), &mut s).contains("already done"));
        let mut s = state(&[300.0], &[(3, 1)], &["GasProduction"]);
        assert!(refused(&GasProduction, &mut s).contains("already done"));
    }

    #[test]
    fn a_temperature_must_be_on_the_data() {
        let op = Unresolved { temperatures: Some(vec![600.0]), ..Default::default() };
        let mut s = state(&[300.0], &[(3, 1)], &[]);
        assert!(refused(&op, &mut s).contains("no temperature 600"));
    }

    #[test]
    fn operations_add_their_sections() {
        let mut s = state(&[300.0], &[(3, 1)], &[]);
        Unresolved::default().check_state(&mut s).unwrap();
        ProbabilityTables::default().check_state(&mut s).unwrap();
        GasProduction.check_state(&mut s).unwrap();
        assert!(s.sections.contains(&(2, 152)) && s.sections.contains(&(2, 153)));
        assert!((203..=207).all(|mt| s.sections.contains(&(3, mt))));
    }

    #[test]
    fn heating_again_only_for_new_partial_kermas() {
        let mut s = state(&[300.0], &[(3, 1), (3, 301), (3, 302)], &["Heating"]);
        assert!(refused(&Heating::default(), &mut s).contains("already done"));
        assert!(refused(&Heating::new([Kerma::Elastic]), &mut s).contains("MT302"));
        Heating::new([Kerma::Capture]).check_state(&mut s).unwrap();
        assert!(s.sections.contains(&(3, 402)));
    }

    #[test]
    fn heating_settings() {
        assert!(Heating::new([Kerma::Elastic, Kerma::Mt(302)]).validate().unwrap_err().contains("twice"));
        assert!(Heating::new([Kerma::Mt(0)]).validate().is_err());
        let h = Heating { q_values: vec![(18, 99e6)], ..Default::default() };
        assert!(h.validate().is_err());
        assert_eq!(Kerma::Damage.mt(), 444);
        assert_eq!(Kerma::Mt(500).mt(), 500);
    }

    #[test]
    fn thermal_settings() {
        assert!(Thermal::free_gas().validate().is_ok());
        let t = Thermal { elastic: Some(true), ..Default::default() };
        assert!(t.validate().unwrap_err().contains("needs a law"));
        let t = Thermal { reaction: Some(251), ..Default::default() };
        assert!(t.validate().unwrap_err().contains("221 to 250"));
        let t = Thermal { angle_bins: 0, ..Default::default() };
        assert!(t.validate().is_err());
    }

    #[test]
    fn thermal_reaction_must_be_free() {
        let mut s = state(&[300.0], &[(3, 1), (3, 221)], &[]);
        assert!(refused(&Thermal::free_gas(), &mut s).contains("MT221"));
        let mut s = state(&[300.0], &[(3, 1)], &[]);
        Thermal::free_gas().check_state(&mut s).unwrap();
        assert!(s.sections.contains(&(3, 221)) && s.sections.contains(&(6, 221)));
        assert!(!s.sections.contains(&(3, 222)));
    }

    #[test]
    fn group_average_warns_on_data_at_0_k() {
        let mut s = state(&[0.0], &[(3, 1)], &["Reconstruct"]);
        let w = GroupAverage::new("vitamin-j-175").check_state(&mut s).unwrap();
        assert!(w[0].contains("0 K"));
        assert!(s.sections.is_empty() && s.has_pointwise);
        let mut s = state(&[300.0], &[(3, 1)], &["Reconstruct", "Broaden"]);
        assert!(GroupAverage::new("vitamin-j-175").check_state(&mut s).unwrap().is_empty());
    }

    #[test]
    fn photon_group_average_needs_photon_data() {
        let mut s = state(&[0.0], &[(23, 501)], &[]);
        assert!(refused(&PhotonGroupAverage::new("csewg-94"), &mut s).contains("photon data"));
        s.material = MaterialKind::Photon;
        assert!(PhotonGroupAverage::new("csewg-94").check_state(&mut s).is_ok());
    }

    #[test]
    fn photon_form_factors_must_be_of_the_same_material() {
        let other = Fake::h2().mat(100, 1000.0).nsub(3).sections(&[(23, 501), (27, 502)]).evaluation();
        let op = PhotonGroupAverage { form_factors: Some(other), ..PhotonGroupAverage::new("csewg-94") };
        let mut s = state(&[0.0], &[(23, 501)], &[]);
        s.material = MaterialKind::Photon;
        assert!(refused(&op, &mut s).contains("MAT 100"));
    }
}

//! Functions for the modules that take or give more than one material, or
//! no material: [`mix`], [`resxs`] and [`scattering_law`].

use crate::api;
use crate::deck::{NjoyError, Options};
use crate::tape::Mode;

use super::data::{Evaluation, Pointwise, Processed, Product, Record};
use super::error::{FlowError, Result};
use super::operations::same_temperature;

/// The model of a [`SecondaryScatterer`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum SecondaryModel {
    /// S(alpha,beta) from its own temperatures (NJOY `b7` 0).
    #[default]
    Tabulated,
    /// A free gas (NJOY `b7` 1).
    FreeGas,
    /// Diffusion (NJOY `b7` 2).
    Diffusion,
}

/// One temperature of a [`ScatteringLaw`] (LEAPR cards 11 to 19).
#[derive(Clone, Debug, PartialEq, Default)]
pub struct ScatteringTemperature {
    /// The temperature in K. A negative value (not for the first
    /// temperature) uses the data of the temperature before it.
    pub temperature: f64,
    /// The energy interval of `spectrum`, in eV (NJOY `delta`).
    pub spectrum_interval: f64,
    /// The phonon frequency spectrum (NJOY `rho`).
    pub spectrum: Vec<f64>,
    /// The translational weight (NJOY `twt`).
    pub translational_weight: f64,
    /// The diffusion constant; 0 for a free gas (NJOY `c`).
    pub diffusion_constant: f64,
    /// The weight of the continuous spectrum (NJOY `tbeta`).
    pub continuous_weight: f64,
    /// The discrete oscillators: (energy in eV, weight).
    pub oscillators: Vec<(f64, f64)>,
    /// The interval of `structure_factor` in kappa, in 1/angstrom (NJOY
    /// `dka`).
    pub kappa_interval: f64,
    /// The static structure factor S(kappa) (NJOY `ska`).
    pub structure_factor: Vec<f64>,
    /// The coherent fraction (NJOY `cfrac`).
    pub coherent_fraction: f64,
}

/// The secondary scatterer of a [`ScatteringLaw`] (LEAPR card 6).
#[derive(Clone, Debug, PartialEq, Default)]
pub struct SecondaryScatterer {
    /// The model.
    pub model: SecondaryModel,
    /// The mass ratio to the neutron.
    pub mass_ratio: f64,
    /// The free cross section, in barns.
    pub free_cross_section: f64,
    /// The number of atoms in the molecule.
    pub atoms: i32,
    /// The data of each temperature (for [`SecondaryModel::Tabulated`]:
    /// one for each temperature of the law).
    pub temperatures: Vec<ScatteringTemperature>,
}

/// The input of [`scattering_law`] (LEAPR).
#[derive(Clone, Debug, PartialEq)]
pub struct ScatteringLaw {
    /// The title.
    pub title: String,
    /// The ENDF material number of the law (written on the tape).
    pub mat: i32,
    /// The ZA value of the material.
    pub za: f64,
    /// The mass ratio of the principal scatterer to the neutron.
    pub mass_ratio: f64,
    /// The free cross section of the principal scatterer, in barns.
    pub free_cross_section: f64,
    /// The number of principal atoms in the molecule.
    pub atoms: i32,
    /// The alpha values.
    pub alpha: Vec<f64>,
    /// The beta values.
    pub beta: Vec<f64>,
    /// The alpha and beta values are for room temperature (0.0253 eV).
    pub room_temperature_grid: bool,
    /// The data of each temperature.
    pub temperatures: Vec<ScatteringTemperature>,
    /// The secondary scatterer.
    pub secondary: Option<SecondaryScatterer>,
    /// The order of the phonon expansion.
    pub phonon_order: i32,
    /// The coherent elastic option: 0 none, 1 graphite, 2 beryllium, 3
    /// beryllium oxide, ... (NJOY `iel`).
    pub coherent_elastic: i32,
    /// The cold hydrogen or deuterium option, 0 to 4 (NJOY `ncold`).
    pub cold_hydrogen: i32,
    /// The S(kappa) option: 0 none, 1 Vineyard, 2 Skold (NJOY `nsk`).
    pub structure_factor: i32,
    /// Write the asymmetric S(alpha,-beta).
    pub asymmetric: bool,
    /// Write log(S) in place of S.
    pub log_values: bool,
    /// The smallest S value to keep.
    pub min_value: f64,
    /// The listing: 0 short, 1 more, 2 most.
    pub listing_level: i32,
    /// The comment lines for MF1/MT451 (66 characters each).
    pub comments: Vec<String>,
}

impl Default for ScatteringLaw {
    fn default() -> ScatteringLaw {
        ScatteringLaw {
            title: String::new(),
            mat: 0,
            za: 0.0,
            mass_ratio: 0.0,
            free_cross_section: 0.0,
            atoms: 1,
            alpha: Vec::new(),
            beta: Vec::new(),
            room_temperature_grid: false,
            temperatures: Vec::new(),
            secondary: None,
            phonon_order: 100,
            coherent_elastic: 0,
            cold_hydrogen: 0,
            structure_factor: 0,
            asymmetric: false,
            log_values: false,
            min_value: 1e-75,
            listing_level: 1,
            comments: Vec::new(),
        }
    }
}

impl ScatteringTemperature {
    fn to_api(&self) -> api::LeaprTemp {
        api::LeaprTemp {
            temperature: self.temperature,
            delta: self.spectrum_interval,
            rho: self.spectrum.clone(),
            twt: self.translational_weight,
            c: self.diffusion_constant,
            tbeta: self.continuous_weight,
            oscillators: self.oscillators.clone(),
            dka: self.kappa_interval,
            ska: self.structure_factor.clone(),
            cfrac: self.coherent_fraction,
        }
    }
}

impl ScatteringLaw {
    /// The LEAPR options of the typed API.
    pub fn to_api(&self) -> api::LeaprOpts {
        let temps = |t: &[ScatteringTemperature]| t.iter().map(|t| t.to_api()).collect();
        api::LeaprOpts {
            title: self.title.clone(),
            iprint: self.listing_level,
            nphon: self.phonon_order,
            mat: self.mat,
            za: self.za,
            isabt: self.asymmetric as i32,
            ilog: self.log_values as i32,
            smin: self.min_value,
            awr: self.mass_ratio,
            spr: self.free_cross_section,
            npr: self.atoms,
            iel: self.coherent_elastic,
            ncold: self.cold_hydrogen,
            nsk: self.structure_factor,
            secondary: self.secondary.as_ref().map(|s| api::LeaprSecondary {
                b7: match s.model {
                    SecondaryModel::Tabulated => 0.0,
                    SecondaryModel::FreeGas => 1.0,
                    SecondaryModel::Diffusion => 2.0,
                },
                aws: s.mass_ratio,
                sps: s.free_cross_section,
                mss: s.atoms,
                temperatures: temps(&s.temperatures),
            }),
            alpha: self.alpha.clone(),
            beta: self.beta.clone(),
            lat: self.room_temperature_grid as i32,
            temperatures: temps(&self.temperatures),
            comments: self.comments.clone(),
            output: Mode::Binary,
        }
    }

    /// The setting errors.
    pub fn validate(&self) -> std::result::Result<(), String> {
        if self.temperatures.is_empty() {
            return Err("no temperature".into());
        }
        if self.alpha.is_empty() || self.beta.is_empty() {
            return Err("no alpha or no beta values".into());
        }
        if self.mat < 1 || self.mat > 9999 {
            return Err(format!("the MAT number must be 1 to 9999, not {}", self.mat));
        }
        #[allow(clippy::neg_cmp_op_on_partial_ord)] // true for a NaN also
        if !(self.mass_ratio > 0.0) || !(self.free_cross_section > 0.0) || self.atoms < 1 {
            return Err("the mass ratio, the free cross section and the atoms must be more than 0".into());
        }
        if let Some(s) = &self.secondary {
            if s.model == SecondaryModel::Tabulated && s.temperatures.len() != self.temperatures.len() {
                return Err("the secondary scatterer needs one entry for each temperature".into());
            }
        }
        Ok(())
    }
}

fn njoy(operation: &str, e: NjoyError) -> FlowError {
    FlowError::njoy(1, operation.to_string(), e)
}

fn setting(operation: &str, message: impl Into<String>) -> FlowError {
    FlowError::setting(operation.to_string(), message.into())
}

fn record(operation: &str, listing: &[u8], terminal: &[u8]) -> Record {
    Record::new(
        operation.to_string(),
        String::from_utf8_lossy(listing).into_owned(),
        String::from_utf8_lossy(terminal).into_owned(),
    )
}

// ---------------------------------------------------------------------------
// mix

/// The settings of [`mix`].
#[derive(Clone, Debug)]
pub struct Mix {
    /// The MT numbers to mix (1 to 20 of them).
    pub reactions: Vec<i32>,
    /// The temperature in K (`None`: the first temperature of the first
    /// material).
    pub temperature: Option<f64>,
    /// The MAT number of the mixture.
    pub mat: i32,
    /// The ZA value of the mixture.
    pub za: f64,
    /// The mass ratio of the mixture to the neutron.
    pub awr: f64,
    /// A description (66 characters).
    pub description: String,
}

impl Default for Mix {
    fn default() -> Mix {
        Mix { reactions: vec![1, 2, 102], temperature: None, mat: 9999, za: 0.0, awr: 1.0, description: String::new() }
    }
}

/// Mix the cross sections of materials (MIXR): `parts` is each material
/// with its weight (for example its atom fraction).
pub fn mix(parts: &[(&Pointwise, f64)], settings: &Mix) -> Result<Pointwise> {
    mix_with(parts, settings, &Options::default())
}

/// [`mix`] with options.
pub fn mix_with(parts: &[(&Pointwise, f64)], settings: &Mix, options: &Options) -> Result<Pointwise> {
    const S: &str = "mix";
    if parts.is_empty() || parts.len() > 10 {
        return Err(setting(S, format!("give 1 to 10 materials, not {}", parts.len())));
    }
    if settings.reactions.is_empty() || settings.reactions.len() > 20 {
        return Err(setting(S, format!("give 1 to 20 reactions, not {}", settings.reactions.len())));
    }
    if settings.reactions.iter().any(|&m| m <= 0) {
        return Err(setting(S, "a reaction must be a positive MT number"));
    }
    if settings.mat <= 0 || settings.mat > 9999 {
        return Err(setting(S, format!("the MAT number must be 1 to 9999, not {}", settings.mat)));
    }
    if settings.description.chars().count() > 66 {
        return Err(setting(S, "the description has more than 66 characters"));
    }
    if let Some((p, w)) = parts.iter().find(|(_, w)| !w.is_finite()) {
        return Err(setting(S, format!("the weight {} of {} is not a number", w, p.name())));
    }
    let temperature = settings.temperature.unwrap_or_else(|| parts[0].0.temperatures()[0]);
    for (p, _) in parts {
        if !p.temperatures().iter().any(|&t| same_temperature(t, temperature)) {
            return Err(FlowError::Data(format!(
                "mix: {} has no temperature {} K (it has {:?} K)",
                p.name(),
                temperature,
                p.temperatures()
            )));
        }
    }
    let o = api::MixrOpts {
        mts: settings.reactions.clone(),
        materials: parts.iter().map(|(p, w)| (p.material().mat, *w)).collect(),
        temperature,
        mat: settings.mat,
        za: settings.za,
        awr: settings.awr,
        description: settings.description.clone(),
        output: Mode::Binary,
    };
    let tapes: Vec<&crate::tape::Tape> = parts.iter().map(|(p, _)| p.tape()).collect();
    let r = api::mixr(&tapes, &o, options).map_err(|e| njoy(S, e))?;
    let tape = with_tape_label(&r.tape);
    let names: Vec<String> = parts.iter().map(|(p, w)| format!("{} {}", p.name(), w)).collect();
    let operation = format!("Mix({})", names.join(", "));
    let p = Processed::first(tape, record(&operation, &r.listing, &r.terminal), Vec::new(), "mixture")?;
    Ok(Pointwise { p, evaluation: None })
}

/// MIXR writes an FEND record (MAT 1, 6 words) in place of the tape label.
/// In text this is the same line as a blank label, but MODER (and so the
/// change to ENDF text) cannot read it in a binary tape. Put a blank tape
/// label there: the record that a blank label gives in a binary tape.
fn with_tape_label(tape: &crate::tape::Tape) -> crate::tape::Tape {
    let first = tape.records.first();
    let is_fend = first.is_some_and(|r| {
        r.len() == 20 + 48
            && i32::from_le_bytes(r[0..4].try_into().unwrap()) == 1
            && r[4..16].iter().all(|&b| b == 0)
            && i32::from_le_bytes(r[16..20].try_into().unwrap()) == 6
    });
    if tape.mode != Mode::Binary || !is_fend {
        return tape.clone();
    }
    let mut label = Vec::with_capacity(20 + 136);
    for v in [1i32, 0, 0, 0, 17] {
        label.extend_from_slice(&v.to_le_bytes());
    }
    label.extend_from_slice(&[b' '; 66]);
    label.resize(20 + 136, 0);
    let records: crate::tape::RecordBuf = std::iter::once(&label[..]).chain(tape.records.iter().skip(1)).collect();
    crate::tape::Tape::from_records(Mode::Binary, records)
}

// ---------------------------------------------------------------------------
// resxs

/// The settings of [`resxs`].
#[derive(Clone, Debug)]
pub struct Resxs {
    /// The lowest energy, in eV.
    pub min_energy: f64,
    /// The highest energy, in eV.
    pub max_energy: f64,
    /// The fractional tolerance of the thinning.
    pub tolerance: f64,
    /// The largest number of temperatures (`None`: the most of the
    /// materials).
    pub max_temperatures: Option<i32>,
    /// The user identification (12 characters).
    pub user: String,
    /// The version of the file.
    pub version: i32,
    /// Lines of text (72 characters each).
    pub text: Vec<String>,
}

impl Resxs {
    /// From `min_energy` to `max_energy` (eV), with a tolerance of 0.001.
    pub fn new(min_energy: f64, max_energy: f64) -> Resxs {
        Resxs {
            min_energy,
            max_energy,
            tolerance: 0.001,
            max_temperatures: None,
            user: String::new(),
            version: 1,
            text: Vec::new(),
        }
    }
}

/// A RESXS file of resonance cross sections (RESXSR; CCCC format):
/// `parts` is each material with its name in the file (8 characters).
pub fn resxs(parts: &[(&str, &Pointwise)], settings: &Resxs) -> Result<Product> {
    resxs_with(parts, settings, &Options::default())
}

/// [`resxs`] with options.
pub fn resxs_with(parts: &[(&str, &Pointwise)], settings: &Resxs, options: &Options) -> Result<Product> {
    const S: &str = "resxs";
    if parts.is_empty() {
        return Err(setting(S, "no material"));
    }
    if let Some((n, _)) = parts.iter().find(|(n, _)| n.is_empty() || n.chars().count() > 8) {
        return Err(setting(S, format!("the name {:?} must have 1 to 8 characters", n)));
    }
    if !(settings.min_energy > 0.0 && settings.min_energy < settings.max_energy && settings.max_energy.is_finite()) {
        return Err(setting(S, "the energies must be positive and the minimum less than the maximum"));
    }
    if !(settings.tolerance > 0.0 && settings.tolerance < 1.0) {
        return Err(setting(S, "the tolerance must be more than 0 and less than 1"));
    }
    if settings.user.chars().count() > 12 {
        return Err(setting(S, "the user has more than 12 characters"));
    }
    if settings.text.iter().any(|t| t.chars().count() > 72) {
        return Err(setting(S, "a line of text has more than 72 characters"));
    }
    if let Some(m) = settings.max_temperatures.filter(|&m| m < 1) {
        return Err(setting(S, format!("max_temperatures must be 1 or more, not {}", m)));
    }
    let maxt = settings
        .max_temperatures
        .unwrap_or_else(|| parts.iter().map(|(_, p)| p.temperatures().len() as i32).max().unwrap_or(1));
    let o = api::ResxsrOpts {
        materials: parts.iter().enumerate().map(|(i, (n, p))| (n.to_string(), p.material().mat, i)).collect(),
        maxt,
        efirst: settings.min_energy,
        elast: settings.max_energy,
        eps: settings.tolerance,
        user: settings.user.clone(),
        version: settings.version,
        text: settings.text.clone(),
    };
    let tapes: Vec<&crate::tape::Tape> = parts.iter().map(|(_, p)| p.tape()).collect();
    let r = api::resxsr(&tapes, &o, options).map_err(|e| njoy(S, e))?;
    let names: Vec<&str> = parts.iter().map(|(n, _)| *n).collect();
    let operation = format!("Resxs({})", names.join(", "));
    Ok(Product {
        what: "resxs",
        tape: r.tape,
        history: std::sync::Arc::new(vec![std::sync::Arc::new(record(&operation, &r.listing, &r.terminal))]),
        plots: std::sync::Arc::new(Vec::new()),
    })
}

// ---------------------------------------------------------------------------
// scattering_law

/// A thermal scattering law (LEAPR), as an evaluation for
/// [`super::Thermal`].
pub fn scattering_law(input: &ScatteringLaw) -> Result<Evaluation> {
    scattering_law_with(input, &Options::default())
}

/// [`scattering_law`] with options.
pub fn scattering_law_with(input: &ScatteringLaw, options: &Options) -> Result<Evaluation> {
    const S: &str = "scattering_law";
    input.validate().map_err(|m| setting(S, m))?;
    let r = api::leapr(&input.to_api(), options).map_err(|e| njoy(S, e))?;
    Evaluation::from_tape(r.tape)
}

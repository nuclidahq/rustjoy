//! Functions for the modules that take or give more than one material, or
//! no material: [`mix`], [`resxs`] and [`scattering_law`].

use crate::api;
use crate::deck::{NjoyError, Options};
use crate::tape::Mode;

use super::data::{Evaluation, Pointwise, Processed, Product, Record};
use super::error::{FlowError, Result};
use super::steps::same_temperature;

/// The input of [`scattering_law`] (the LEAPR input, with the NJOY names).
pub type ScatteringLaw = api::LeaprOpts;
/// One temperature of a [`ScatteringLaw`].
pub type ScatteringTemperature = api::LeaprTemp;
/// The secondary scatterer of a [`ScatteringLaw`].
pub type SecondaryScatterer = api::LeaprSecondary;

fn njoy(step: &str, e: NjoyError) -> FlowError {
    FlowError::Njoy { position: 1, step: step.to_string(), error: Box::new(e) }
}

fn setting(step: &str, message: impl Into<String>) -> FlowError {
    FlowError::Setting { step: step.to_string(), message: message.into() }
}

fn record(step: &str, listing: &[u8], terminal: &[u8]) -> Record {
    Record {
        step: step.to_string(),
        listing: String::from_utf8_lossy(listing).into_owned(),
        terminal: String::from_utf8_lossy(terminal).into_owned(),
    }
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
    let names: Vec<String> = parts.iter().map(|(p, w)| format!("{} {}", p.name(), w)).collect();
    let step = format!("Mix({})", names.join(", "));
    let p = Processed::first(r.tape, record(&step, &r.listing, &r.terminal), Vec::new(), "mixture")?;
    Ok(Pointwise { p, evaluation: None })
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
    let maxt = settings.max_temperatures.unwrap_or_else(|| {
        parts.iter().map(|(_, p)| p.temperatures().len() as i32).max().unwrap_or(1)
    });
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
    let step = format!("Resxs({})", names.join(", "));
    Ok(Product {
        what: "resxs",
        tape: r.tape,
        history: std::sync::Arc::new(vec![std::sync::Arc::new(record(&step, &r.listing, &r.terminal))]),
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
    if input.temperatures.is_empty() {
        return Err(setting(S, "no temperature"));
    }
    if input.alpha.is_empty() || input.beta.is_empty() {
        return Err(setting(S, "no alpha or no beta values"));
    }
    if let Some(s) = &input.secondary {
        if !(s.b7 > 0.0) && s.temperatures.len() != input.temperatures.len() {
            return Err(setting(S, "the secondary scatterer needs one entry for each temperature"));
        }
    }
    let r = api::leapr(input, options).map_err(|e| njoy(S, e))?;
    Evaluation::from_tape(r.tape)
}

//! A modern API: data types, steps joined with `|`, and checks before a
//! run.
//!
//! ```no_run
//! use rustjoy::flow::*;
//!
//! # fn main() -> rustjoy::flow::Result<()> {
//! let sn119 = Evaluation::from_file("n-050_Sn_119.endf")?;
//! let pendf = (Reconstruct::default() | Broaden::new([293.6, 600.0]) | Heating::new([Kerma::Damage]))
//!     .run(&sn119)?;
//! pendf.to_file("sn119.pendf")?;
//! # Ok(()) }
//! ```
//!
//! The data types are [`Evaluation`] (one material from an ENDF file),
//! [`Library`] (many), [`Pointwise`] (PENDF), [`Groupwise`] (GENDF) and
//! [`Product`] (DTF tables, a POWR or a RESXS file). Each one holds its tape
//! behind an `Arc`: a clone copies no data. All runs are in memory; no file
//! is written unless you ask for one.
//!
//! The steps are in [`steps`]: one NJOY module each, with clear names and
//! defaults. `a | b` compiles only when `b` takes the data that `a` gives;
//! the other rules (for example, Broaden before Heating) are checked before
//! the first module runs.
//!
//! These do not compile: DtfTables needs groupwise data, and a PENDF step
//! cannot come after a GENDF step.
//!
//! ```compile_fail
//! use rustjoy::flow::*;
//! let _ = Reconstruct::default() | DtfTables::claw(1, 30);
//! ```
//!
//! ```compile_fail
//! use rustjoy::flow::*;
//! let _ = Reconstruct::default() | GroupAverage::new("lanl-30") | Broaden::new([300.0]);
//! ```
//!
//! ```compile_fail
//! use rustjoy::flow::*;
//! # fn f(p: &Pointwise) {
//! let _ = Reconstruct::default().run(p);
//! # }
//! ```
//!
//! A hook sees each step; here it prints one line for each step:
//!
//! ```no_run
//! use rustjoy::flow::*;
//!
//! # fn main() -> rustjoy::flow::Result<()> {
//! let h2 = Evaluation::from_file("n-001_H_002.endf")?;
//! let steps = Reconstruct::default() | Broaden::new([296.0]) | GroupAverage::new("lanl-30");
//! let mut print = |e: &StepEvent| {
//!     if let Phase::End = e.phase {
//!         println!("{} done in {:.2} s", e.step.describe(), e.seconds);
//!     }
//! };
//! let gendf = Runner::new().hook(&mut print).run(&steps, &h2)?;
//! gendf.to_file("h2.gendf")?;
//! # Ok(()) }
//! ```
//!
//! Files are read and written by [`Format`]s: ENDF (the default) and the
//! NJOY binary mode. More formats can be registered with
//! [`format::register`].

pub mod data;
pub mod error;
pub mod format;
mod funcs;
pub mod header;
pub mod hooks;
pub mod names;
pub mod prepro;
pub mod step;
pub mod steps;
#[cfg(test)]
#[allow(dead_code)] // the inherent methods that pipe! adds to the fake steps
mod testing;

pub use data::{AnyData, Data, Evaluation, Groupwise, Library, Material, Pointwise, Product, Record};
pub use error::{FlowError, Result};
pub use format::{DataKind, Format};
pub use funcs::{
    mix, mix_with, resxs, resxs_with, scattering_law, scattering_law_with, Mix, Resxs, ScatteringLaw,
    ScatteringTemperature, SecondaryModel, SecondaryScatterer,
};
pub use header::{Block, MaterialKind};
pub use prepro::{
    prepro_merge, prepro_mix, sixpak, Activate, Dictin, Endf2c, Fixup, Groupie, Legend, Linear, PreproMix, Recent,
    Sigma1, SixpakResult, Spectra, Virgin,
};
pub use step::{Chain, DynStep, Failure, Hook, Phase, Pipeline, Process, Runner, State, Step, StepEvent, Tap};
pub use steps::*;

//! A modern API: data types, operations joined with `|`, and checks before a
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
//! The operations are in [`operations`]: one NJOY module each, with clear names and
//! defaults. `a | b` compiles only when `b` takes the data that `a` gives;
//! the other rules (for example, Broaden before Heating) are checked before
//! the first module runs.
//!
//! These do not compile: DtfTables needs groupwise data, and a PENDF operation
//! cannot come after a GENDF operation.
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
//! A hook sees each operation; here it prints one line for each operation:
//!
//! ```no_run
//! use rustjoy::flow::*;
//!
//! # fn main() -> rustjoy::flow::Result<()> {
//! let h2 = Evaluation::from_file("n-001_H_002.endf")?;
//! let pipeline = Reconstruct::default() | Broaden::new([296.0]) | GroupAverage::new("lanl-30");
//! let mut print = |e: &OperationEvent| {
//!     if let Phase::End = e.phase {
//!         println!("{} done in {:.2} s", e.operation.describe(), e.seconds);
//!     }
//! };
//! let gendf = Runner::new().hook(&mut print).run(&pipeline, &h2)?;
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
pub mod operation;
pub mod operations;
pub mod prustpro;
pub mod recipe;
#[cfg(test)]
#[allow(dead_code)] // the inherent methods that pipe! adds to the fake operations
mod testing;

pub use data::{AnyData, Data, Evaluation, Groupwise, Library, Material, Pointwise, Product, Record};
pub use error::{FlowError, Result};
pub use format::{DataKind, Format};
pub use funcs::{
    mix, mix_with, resxs, resxs_with, scattering_law, scattering_law_with, Mix, Resxs, ScatteringLaw,
    ScatteringTemperature, SecondaryModel, SecondaryScatterer,
};
pub use header::{Block, MaterialKind};
pub use operation::{
    Chain, DynOperation, Failure, Hook, Operation, OperationEvent, Phase, Pipeline, Process, Runner, State, Tap,
};
pub use operations::*;

// The old names (rustjoy 0.6.0). Rust cannot give a warning for an old
// name of a trait or a module, so these are deprecated in the docs only.

/// Deprecated: the old name of [`Operation`].
#[doc(hidden)]
pub use operation::Operation as Step;

/// Deprecated: the old name of [`DynOperation`].
#[doc(hidden)]
pub use operation::DynOperation as DynStep;

/// Deprecated: the old name of [`OperationEvent`].
#[deprecated(note = "use OperationEvent")]
pub type StepEvent<'a> = OperationEvent<'a>;

/// Deprecated: the old name of [`operation`].
#[doc(hidden)]
pub mod step {
    pub use super::operation::*;
    #[allow(deprecated)]
    pub use super::{DynStep, Step, StepEvent};
}

/// Deprecated: the old name of [`operations`].
#[doc(hidden)]
pub mod steps {
    pub use super::operations::*;
}

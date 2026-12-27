//! Rust port of the MODER, RECONR, BROADR, HEATR, THERMR, UNRESR, GASPR,
//! PURR, LEAPR, MIXR, RESXSR, MATXSR, WIMSR, CCCCR, DTFR, GAMINR, GROUPR,
//! POWR, ERRORR, COVR, PLOTR, VIEWR and ACER modules of NJOY2016, and of
//! PREPRO.
//!
//! This crate needs `panic = "unwind"` (the default of Cargo). An NJOY or
//! PREPRO error, and a stop by a [`cancel::CancelToken`], unwind from the
//! module to the library call, which returns them as an `Err`. With
//! `panic = "abort"` they would stop the whole process with no message, so
//! the crate does not compile with that setting.

// Lints. Most modules are ports that follow the Fortran statement by
// statement, so that they can be compared with it: the style lints do not
// apply there, and a rewrite could change the last bit of a result. The
// modules below that are not ports have all the lints on (`warn`).
#![allow(
    clippy::style,
    clippy::complexity,
    clippy::perf,
    // the constants have the digits of the Fortran source
    clippy::approx_constant,
    // Fortran fixes the number of passes of a DO loop at its start, and so
    // does a Rust range
    clippy::mut_range_bound,
    // the Fortran sets variables that it does not read
    unused_assignments
)]

#[cfg(panic = "abort")]
compile_error!("rustjoy needs panic = \"unwind\": NJOY and PREPRO errors unwind to the library call");

/// The version of rustjoy.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
/// The NJOY2016 version that rustjoy ports.
pub const NJOY_VERSION: &str = "2016.80";
/// The NJOY2016 commit that rustjoy ports.
pub const NJOY_COMMIT: &str = "ab27c64";

#[warn(clippy::all, unused_assignments)]
pub mod api;
pub mod broadr;
#[warn(clippy::all, unused_assignments)]
#[path = "../common/cancel.rs"]
pub mod cancel;
pub mod cli;
pub mod covr;
#[warn(clippy::all, unused_assignments)]
pub mod deck;
pub mod dtfr;
pub mod endf;
pub mod errorr;
pub mod farr;
#[warn(clippy::all, unused_assignments)]
#[path = "../common/ffmt.rs"]
pub mod ffmt;
pub mod gaminr;
pub mod gaspr;
pub mod graph;
pub mod groupr;
pub mod powr;
#[warn(clippy::all, unused_assignments)]
pub mod prelude;
// the tables keep their lines
#[rustfmt::skip]
pub mod groupr_tables;
pub mod acer;
pub mod ccccr;
#[warn(clippy::all, unused_assignments)]
mod container;
pub mod fio;
#[warn(clippy::all, unused_assignments)]
pub mod flow;
#[warn(clippy::all, unused_assignments)]
#[path = "../common/fmath.rs"]
pub mod fmath;
pub mod heatr;
pub mod leapr;
pub mod mathm;
pub mod matxsr;
pub mod mixr;
pub mod moder;
pub mod plotr;
#[warn(clippy::all, unused_assignments)]
#[path = "../common/prefetch.rs"]
pub mod prefetch;
#[warn(clippy::all, unused_assignments)]
pub mod prepro;
#[path = "../prustpro/mod.rs"]
pub mod prustpro;
pub mod purr;
pub mod reconr;
#[warn(clippy::all, unused_assignments)]
mod records;
pub mod resxsr;
pub mod samm;
#[warn(clippy::all, unused_assignments)]
#[path = "../common/simd2.rs"]
pub(crate) mod simd2;
#[warn(clippy::all, unused_assignments)]
pub mod tape;
pub mod thermr;
pub mod unresr;
pub mod util;
pub mod viewr;
pub mod wimsr;

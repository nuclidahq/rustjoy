//! Rust port of the MODER, RECONR, BROADR, HEATR, THERMR, UNRESR, GASPR,
//! PURR, LEAPR, MIXR, RESXSR, MATXSR, WIMSR, CCCCR, DTFR, GAMINR, GROUPR,
//! POWR, ERRORR, COVR, PLOTR, VIEWR and ACER modules of NJOY2016, and of
//! PREPRO.

/// The version of rustjoy.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
/// The NJOY2016 version that rustjoy ports.
pub const NJOY_VERSION: &str = "2016.80";
/// The NJOY2016 commit that rustjoy ports.
pub const NJOY_COMMIT: &str = "ab27c64";

pub mod api;
pub mod broadr;
#[path = "../common/cancel.rs"]
pub mod cancel;
pub mod cli;
pub mod covr;
pub mod deck;
pub mod dtfr;
pub mod errorr;
pub mod gaminr;
pub mod endf;
pub mod farr;
#[path = "../common/ffmt.rs"]
pub mod ffmt;
pub mod gaspr;
pub mod graph;
pub mod groupr;
pub mod powr;
pub mod prelude;
pub mod groupr_tables;
pub mod heatr;
pub mod leapr;
pub mod ccccr;
mod container;
pub mod matxsr;
pub mod mixr;
pub mod fio;
pub mod flow;
#[path = "../common/fmath.rs"]
pub mod fmath;
pub mod mathm;
pub mod moder;
#[path = "../common/prefetch.rs"]
pub mod prefetch;
#[path = "../common/simd2.rs"]
pub(crate) mod simd2;
pub mod purr;
pub mod thermr;
pub mod unresr;
pub mod reconr;
mod records;
mod disk;
mod trim;
#[cfg(test)]
mod kernels;
pub mod resxsr;
pub mod samm;
pub mod tape;
pub mod util;
pub mod acer;
pub mod plotr;
pub mod prepro;
pub mod viewr;
pub mod wimsr;
#[path = "../prustpro/mod.rs"]
pub mod prustpro;

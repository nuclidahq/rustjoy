//! Rust port of NJOY2016 (MODER, RECONR, BROADR, HEATR, THERMR, UNRESR,
//! GASPR, PURR, LEAPR, MIXR, RESXSR, DTFR, GAMINR, GROUPR, POWR, ERRORR,
//! COVR, PLOTR, VIEWR and ACER).
//!
//! [`VERSION`] is the version of rustjoy, and [`NJOY_VERSION`] and
//! [`NJOY_COMMIT`] name the NJOY2016 that it ports: its output is the same
//! as that NJOY2016 writes. The `rustjoy` command prints the NJOY2016 banner
//! (so its listing stays the same as NJOY2016's); `rustjoy --version` prints
//! all three.

/// The version of rustjoy.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
/// The NJOY2016 version that rustjoy ports, as NJOY2016 prints it (`vers`).
pub const NJOY_VERSION: &str = "2016.80";
/// The date of that NJOY2016 version, as NJOY2016 prints it (`vday`).
pub const NJOY_DATE: &str = "08Oct26";
/// The commit of NJOY2016 (github.com/njoy/NJOY2016) that rustjoy ports.
pub const NJOY_COMMIT: &str = "ab27c64";

pub mod api;
pub mod broadr;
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
pub mod mixr;
pub mod fio;
pub mod flow;
#[path = "../common/fmath.rs"]
pub mod fmath;
pub mod mathm;
pub mod moder;
#[path = "../common/prefetch.rs"]
pub mod prefetch;
pub mod purr;
pub mod thermr;
pub mod unresr;
pub mod reconr;
pub mod resxsr;
pub mod samm;
pub mod tape;
pub mod util;
pub mod acer;
pub mod plotr;
pub mod prepro;
pub mod viewr;
#[path = "../prustpro/mod.rs"]
pub mod prustpro;

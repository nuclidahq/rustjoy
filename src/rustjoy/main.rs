//! `rustjoy`: a Rust port of the MODER, RECONR, BROADR, HEATR, THERMR,
//! UNRESR, GASPR, PURR, LEAPR, MIXR, RESXSR, MATXSR, WIMSR, CCCCR, DTFR,
//! GAMINR, GROUPR, POWR, ERRORR, COVR, PLOTR, VIEWR and ACER modules of
//! NJOY2016.
//!
//! Usage is the same as `njoy`: the input deck is read from standard input,
//! the listing is written to the file `output`, terminal messages go to
//! standard output, and ENDF/PENDF tapes are `tapeNN` files in the current
//! directory. Only those modules (and `--` comment cards) are supported.
//! `rustjoy --version` prints the version of rustjoy and of the NJOY2016 it
//! ports.

fn main() {
    std::process::exit(rustjoy::cli::run(std::env::args_os().skip(1)));
}

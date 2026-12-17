//! `rustjoy`: a Rust port of the MODER, RECONR, BROADR, HEATR, THERMR,
//! UNRESR, GASPR, PURR, LEAPR, MIXR, RESXSR, DTFR, GAMINR, GROUPR, POWR,
//! ERRORR, COVR, PLOTR, VIEWR and ACER modules of NJOY2016.
//!
//! Usage is the same as `njoy`: the input deck is read from standard input,
//! the listing is written to the file `output`, terminal messages go to
//! standard output, and ENDF/PENDF tapes are `tapeNN` files in the current
//! directory. Only those 20 modules (and `--` comment cards) are supported.
//!
//! `rustjoy --version` (or `-V`) prints the version of rustjoy and the
//! NJOY2016 that it ports, and reads no deck.

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let code = rustjoy::cli::run(&args);
    if code != 0 {
        std::process::exit(code);
    }
}

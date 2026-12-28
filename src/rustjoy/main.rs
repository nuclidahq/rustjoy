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

#![cfg_attr(all(target_os = "linux", target_env = "gnu", not(test)), no_main)]

fn run() -> ! {
    std::process::exit(rustjoy::cli::run(std::env::args_os().skip(1)));
}

#[cfg(not(all(target_os = "linux", target_env = "gnu", not(test))))]
fn main() {
    run()
}

/// The start of the program for the C library, without the start of the Rust
/// runtime. That one takes 0.2 ms and 1 MB of code: as much as a small run. It
/// only makes a message for a stack overflow and checks that the files 0 to 2
/// are open. (The C library also gives the arguments to `std::env`.)
#[cfg(all(target_os = "linux", target_env = "gnu", not(test)))]
#[no_mangle]
extern "C" fn main() -> std::ffi::c_int {
    extern "C" {
        fn signal(number: std::ffi::c_int, action: usize) -> usize;
    }
    const SIGPIPE: std::ffi::c_int = 13;
    const SIG_IGN: usize = 1;
    // SAFETY: no other thread runs yet. As in the Rust runtime: a write to a
    // closed pipe is an error, and does not stop the program.
    unsafe { signal(SIGPIPE, SIG_IGN) };
    run()
}

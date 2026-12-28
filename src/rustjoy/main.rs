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

#[cfg(not(all(target_os = "linux", target_env = "gnu", not(test))))]
fn main() {
    rustjoy::cli::run_program(std::env::args_os().skip(1))
}

/// The start of the program for the C library, without the start of the Rust
/// runtime. That one takes 0.2 ms and 1 MB of code: as much as a small run. It
/// makes a message for a stack overflow, and does the two steps that are here.
#[cfg(all(target_os = "linux", target_env = "gnu", not(test)))]
#[no_mangle]
extern "C" fn main(n: std::ffi::c_int, args: *const *const std::ffi::c_char) -> std::ffi::c_int {
    use std::ffi::{c_char, c_int, CStr, OsStr};
    use std::os::unix::ffi::OsStrExt;
    extern "C" {
        fn signal(number: c_int, action: usize) -> usize;
        fn fcntl(file: c_int, command: c_int, ...) -> c_int;
        fn open(name: *const c_char, flags: c_int, ...) -> c_int;
    }
    const F_GETFD: c_int = 1;
    const O_RDWR: c_int = 2;
    const SIGPIPE: c_int = 13;
    const SIG_IGN: usize = 1;
    for file in 0..3 {
        // SAFETY: calls of the C library with the arguments that they need.
        // If a standard file is closed, the next tape would get its number,
        // and a message would go into the tape. A new file gets the lowest
        // free number, which is this one.
        if unsafe { fcntl(file, F_GETFD) == -1 && open(c"/dev/null".as_ptr(), O_RDWR) != file } {
            std::process::abort();
        }
    }
    // SAFETY: no other thread runs yet. As in the Rust runtime: a write to a
    // closed pipe is an error, and does not stop the program.
    unsafe { signal(SIGPIPE, SIG_IGN) };
    // SAFETY: the C library gives `n` texts, which stay until the end.
    let args = (1..n.max(1) as usize).map(|i| OsStr::from_bytes(unsafe { CStr::from_ptr(*args.add(i)) }.to_bytes()).into());
    rustjoy::cli::run_program(args)
}

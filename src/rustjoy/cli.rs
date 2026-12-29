//! The `rustjoy` command as a function. The `rustjoy` program (`main.rs`) and
//! the `rustjoy` command of the Python package both call [`run`], so they do
//! the same.

use crate::trim::{between_modules, join_free_pieces, small_parts, trim_loader};
use crate::deck::{DeckState, Options};
use crate::{ffmt, fio, tape, util};

use std::ffi::OsString;
use std::mem::ManuallyDrop;
use std::panic::{catch_unwind, resume_unwind, AssertUnwindSafe};
use std::path::Path;

const VERS: &str = "2016.80 ";
const VDAY: &str = "08Oct26 ";
const LAB: &str = "lanl t2 ";
const MX: &str = "        ";

/// Run the `rustjoy` command with the arguments `args` (without the program
/// name): the deck from standard input, the listing to `output` and the tapes
/// to `tapeNN` files in the current directory. `--version` (or `-V`) prints
/// the versions and does not read a deck.
///
/// Returns the exit status: 0, 77 for an NJOY error, or 2 for a run-time
/// error of the Fortran library.
pub fn run(args: impl IntoIterator<Item = OsString>) -> i32 {
    run_deck(args, false)
}

/// As [`run`], and ends the process with the exit status (101 after a panic).
/// An NJOY error does not go back through the callers first: that takes 0.1 ms,
/// which is much for a short run. Only this one changes settings of the whole
/// process to use less memory (`trim.rs`).
#[doc(hidden)]
pub fn run_program(args: impl IntoIterator<Item = OsString>) -> ! {
    std::process::exit(run_deck(args, true))
}

fn run_deck(args: impl IntoIterator<Item = OsString>, ends_process: bool) -> i32 {
    if args.into_iter().any(|a| a == "--version" || a == "-V") {
        println!("rustjoy {} (NJOY2016 {}, {})", crate::VERSION, crate::NJOY_VERSION, crate::NJOY_COMMIT);
        return 0;
    }
    // The settings of the allocator and the pages of the program are of the
    // whole process, so only the program itself changes them.
    if ends_process {
        join_free_pieces();
        small_parts();
        trim_loader();
    }
    // The deck is read one record at a time, when a card needs it, as
    // NJOY2016 reads it: a program that writes the deck to a pipe and keeps
    // the pipe open does not wait for ever.
    let input = Box::new(std::io::BufReader::new(std::io::stdin()));
    // The units read and write the tapes in their files.
    let tapes = tape::TapeStore::with_files();
    let mut io = fio::Io::from_reader(input, tapes);
    io.list_to("output");
    io.ends_process = ends_process;
    // If the process ends after the run: do not free its data, piece by piece.
    let mut deck = ManuallyDrop::new(DeckState::new(io, &Options { threads: util::threads_from_env() }));

    let date = util::dater();
    let time = util::wclock();
    let star77 = "*".repeat(77);
    let hdr = format!(
        "1{s}\n \
         *{b41}*{b14}*{b18}*\n \
         *   $$   $$       $$   $$$$$   $$    $$   *{b14}*  vers: {v}  *\n \
         *   $$$  $$       $$  $$$$$$$   $$  $$    *  nuclear     *  vday: {vd}  *\n \
         *   $$$$ $$       $$  $$   $$    $$$$     *  data        *  site: {l}  *\n \
         *   $$ $$$$  $$   $$  $$   $$     $$      *  processing  *  mach: {m}  *\n \
         *   $$  $$$  $$$$$$$  $$$$$$$     $$      *  system      *  date: {d}  *\n \
         *   $$   $$   $$$$$    $$$$$      $$      *{b14}*  time: {t}  *\n \
         *{b41}*{b14}*{b18}*\n \
         {s}",
        s = star77,
        b41 = " ".repeat(41),
        b14 = " ".repeat(14),
        b18 = " ".repeat(18),
        v = VERS,
        vd = VDAY,
        l = LAB,
        m = MX,
        d = date,
        t = time
    );
    deck.ctx.io.so(&hdr);
    deck.ctx.io.se(&format!("\n njoy {} {}{}{} {}\n {}", VERS, VDAY, " ".repeat(38), date, time, star77));

    // An error stops the deck with its exit status. A panic is a bug: the
    // files of the units that were closed are complete.
    let r = match catch_unwind(AssertUnwindSafe(|| {
        deck.run_deck_with(|_| {
            if ends_process {
                between_modules()
            }
        })
    })) {
        Ok(r) => r.map_err(|(_, e)| e),
        Err(p) => {
            deck.ctx.io.tapes.write_changes_to(Path::new("."));
            // (its message is on standard error already)
            if ends_process {
                std::process::exit(101);
            }
            drop(ManuallyDrop::into_inner(deck));
            resume_unwind(p);
        }
    };
    let status = match r {
        Ok(()) => {
            let secs = deck.ctx.timer();
            deck.ctx.io.se(&format!("{}{}s\n {}", " ".repeat(69), ffmt::f(secs, 8, 1), star77));
            finish(&mut deck.ctx.io);
            0
        }
        // `error` (stop 77) or a run-time error of the Fortran library
        Err(e) => {
            finish(&mut deck.ctx.io);
            eprintln!("{}", e.message);
            e.code
        }
    };
    if !ends_process {
        drop(ManuallyDrop::into_inner(deck));
    }
    status
}

/// The end of the process after an error of the deck (see [`run_program`]).
#[cold]
pub(crate) fn end_with_error(io: &mut fio::Io, code: i32, message: &str) -> ! {
    finish(io);
    eprintln!("{message}");
    std::process::exit(code)
}

/// The end of the program: write the rest of the listing and of the tapes
/// whose units are still open, and delete the tapes that the run deleted.
fn finish(io: &mut fio::Io) {
    io.flush_all();
    io.flush_listing();
    io.tapes.write_changes_to(Path::new("."));
}

//! The `rustjoy` command as a function. The `rustjoy` program (`main.rs`) and
//! the `rustjoy` command of the Python package both call [`run`], so they do
//! the same.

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

/// When the tapes that the deck wrote have more bytes than this, they go to
/// their files after each module, not at the end, and are not held in memory.
/// Below it, a tape that a later module reads needs no file.
const HOLD_BYTES: usize = 64 << 20;

/// Run the `rustjoy` command with the arguments `args` (without the program
/// name): the deck from standard input, the listing to `output` and the tapes
/// to `tapeNN` files in the current directory. `--version` (or `-V`) prints
/// the versions and does not read a deck.
///
/// Returns the exit status: 0, 77 for an NJOY error, or 2 for a run-time
/// error of the Fortran library. The caller must then end the process: the
/// data of the run is not freed.
pub fn run(args: impl IntoIterator<Item = OsString>) -> i32 {
    if args.into_iter().any(|a| a == "--version" || a == "-V") {
        println!("rustjoy {} (NJOY2016 {}, {})", crate::VERSION, crate::NJOY_VERSION, crate::NJOY_COMMIT);
        return 0;
    }
    // The deck is read one record at a time, when a card needs it, as
    // NJOY2016 reads it: a program that writes the deck to a pipe and keeps
    // the pipe open does not wait for ever.
    let input = Box::new(std::io::BufReader::new(std::io::stdin()));
    // A tape is read from its file the first time a unit opens it.
    let tapes = tape::TapeStore::with_files();
    let io = fio::Io::from_reader(input, tapes);
    let threads = util::threads_from_env();
    // The process ends after the run: do not free its data, piece by piece.
    let mut deck = ManuallyDrop::new(DeckState::new(io, &Options { threads: threads.unwrap_or(1) }));
    // (0: the number of CPUs, when a module needs it)
    deck.ctx.threads = threads.unwrap_or(0);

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
    // files of the units that were closed are written, as they were written
    // at the close.
    let r = match catch_unwind(AssertUnwindSafe(|| deck.run_deck_with(|io| io.tapes.spill(HOLD_BYTES)))) {
        Ok(r) => r.map_err(|(_, e)| e),
        Err(p) => {
            deck.ctx.io.tapes.write_changes_to(Path::new("."));
            resume_unwind(p);
        }
    };
    match r {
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
    }
}

/// The end of the program: write the listing, and the tapes that the run
/// wrote or deleted (with the units that are still open).
fn finish(io: &mut fio::Io) {
    io.flush_all();
    let _ = std::fs::write("output", &io.out);
    io.tapes.write_changes_to(Path::new("."));
}

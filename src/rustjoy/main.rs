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

use rustjoy::deck::{DeckState, Options};
use rustjoy::{ffmt, fio, tape, util};

use std::panic::{catch_unwind, resume_unwind, AssertUnwindSafe};
use std::path::Path;

const LAB: &str = "lanl t2 ";
const MX: &str = "        ";

fn main() {
    if std::env::args().skip(1).any(|a| a == "--version" || a == "-V") {
        println!(
            "rustjoy {} (NJOY2016 {}, commit {})",
            rustjoy::VERSION,
            rustjoy::NJOY_VERSION,
            rustjoy::NJOY_COMMIT
        );
        return;
    }
    // A tape is read from its file the first time a unit opens it, and a
    // card from standard input when a module reads it, as NJOY2016 reads
    // them: the end of the input is not waited for.
    let tapes = tape::TapeStore::with_source(Box::new(|name| std::fs::read(name).ok()));
    let input = Box::new(std::io::BufReader::new(std::io::stdin()));
    let io = fio::Io::from_reader(input, tapes);
    let opts = Options { threads: util::threads_from_env() };
    let mut deck = DeckState::new(io, &opts);

    let date = util::dater();
    let time = util::wclock();
    let star77 = "*".repeat(77);
    // the banner of NJOY2016: `vers` and `vday` in 8 columns
    let vers = format!("{:<8}", rustjoy::NJOY_VERSION);
    let vday = format!("{:<8}", rustjoy::NJOY_DATE);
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
        v = vers,
        vd = vday,
        l = LAB,
        m = MX,
        d = date,
        t = time
    );
    deck.ctx.io.so(&hdr);
    deck.ctx.io.se(&format!("\n njoy {} {}{}{} {}\n {}", vers, vday, " ".repeat(38), date, time, star77));

    // An error stops the deck with its exit status. A panic is a bug: the
    // files of the units that were closed are written, as they were written
    // at the close.
    let r = match catch_unwind(AssertUnwindSafe(|| deck.run_deck())) {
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
        }
        // `error` (stop 77) or a run-time error of the Fortran library
        Err(e) => {
            finish(&mut deck.ctx.io);
            eprintln!("{}", e.message);
            std::process::exit(e.code);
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

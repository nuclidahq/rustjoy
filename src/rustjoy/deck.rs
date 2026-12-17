//! Run NJOY modules as library calls.
//!
//! [`run_module`] runs one module on tapes in memory and gives back the tapes
//! that it wrote, its listing and its terminal output. It reads no files and
//! writes no files, and each call starts from new state: the result is the
//! same as NJOY2016 running that module alone, and two calls with the same
//! inputs give the same bytes. Calls on different threads at the same time
//! do not change each other.
//!
//! [`run_deck`] does the same for a whole deck: the modules that the input
//! names, up to `stop`, as the `rustjoy` command runs them.
//!
//! A [`DeckState`] is the state of a whole deck: the input cards, the units
//! and tapes, the listing, the variables of the `endf` module and the saved
//! state of each module. NJOY2016 keeps some module state from one call of a
//! module to the next in a deck (see `docs/API_PLAN.md`, step 1 notes), so
//! the `rustjoy` command runs a deck with one `DeckState`, and its output
//! stays the same as NJOY2016.
//!
//! An error in a module (`Ctx::error`, which stops NJOY2016 with status 77,
//! or a run-time error of the Fortran library, status 2) gives an
//! [`NjoyError`]. A panic (a bug in rustjoy) is not caught.

use std::collections::BTreeMap;
use std::fmt;
use std::panic::{catch_unwind, resume_unwind, AssertUnwindSafe};

use crate::endf::Ctx;
use crate::fio::{Exit, Io, Kind};
use crate::samm::Samm;
use crate::tape::{Tape, TapeStore};
use crate::{
    broadr, covr, dtfr, errorr, ffmt, gaminr, gaspr, groupr, heatr, leapr, mixr, moder, powr, purr, reconr, resxsr, thermr,
    plotr, unresr, util, viewr, acer,
};

/// Options for a run.
#[derive(Clone, Debug)]
pub struct Options {
    /// Number of threads for the work that runs ahead in parallel (1: none).
    /// The results do not depend on it.
    pub threads: usize,
}

impl Default for Options {
    /// As many threads as CPUs.
    fn default() -> Options {
        Options { threads: util::default_threads() }
    }
}

/// The result of [`run_module`] or [`run_deck`].
#[derive(Clone, Debug)]
pub struct Output {
    /// The tapes that the module wrote, by file name (`tape21`, ...).
    pub tapes: BTreeMap<String, Tape>,
    /// The listing (the `output` file of NJOY).
    pub listing: Vec<u8>,
    /// The terminal output (standard output of NJOY).
    pub terminal: Vec<u8>,
}

/// An error that stopped a module. NJOY2016 stops the program here; the
/// fields hold what it would have written up to the stop.
#[derive(Clone, Debug)]
pub struct NjoyError {
    /// The module that was running: `njoy` (the main program of NJOY2016)
    /// for an error between modules in a deck, such as the end of the input
    /// before `stop`.
    pub module: String,
    /// What went wrong, on one line (for example
    /// `***error in reconr***mat not found`).
    pub message: String,
    /// The exit status of NJOY2016: 77 for an NJOY error, 2 for a run-time
    /// error of the Fortran library.
    pub exit_code: i32,
    /// The listing up to the error.
    pub listing: Vec<u8>,
    /// The terminal output up to the error.
    pub terminal: Vec<u8>,
    /// The tapes that the module (and, in a deck, the modules before it)
    /// wrote before the error, as NJOY2016 leaves them on disk.
    pub tapes: BTreeMap<String, Tape>,
}

impl fmt::Display for NjoyError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}: {} (exit code {})", self.module, self.message, self.exit_code)
    }
}

impl std::error::Error for NjoyError {}

/// Run the module `name` (`reconr`, `broadr`, ...) with the input `cards`
/// (the cards that follow the module name in a deck) on the tapes `tapes`
/// (by file name: `tape20`, ...). A tape is read in the mode of the unit
/// that opens it, as a file would be.
pub fn run_module(
    name: &str,
    cards: &str,
    tapes: impl IntoIterator<Item = (String, Tape)>,
    opts: &Options,
) -> Result<Output, NjoyError> {
    // a module that reads past the end of `cards` stops with an error,
    // as NJOY2016 does at the end of its input
    run_in_memory(cards, tapes, opts, |deck| deck.run_module(name).map_err(|e| (name.to_string(), e)))
}

/// Run the deck `cards` (module names, each followed by its cards, up to
/// `stop`) on the tapes `tapes` (by file name: `tape20`, ...), with one
/// [`DeckState`] for the whole deck as the `rustjoy` command runs it. The
/// tapes are the same as NJOY2016 writes for the deck, and
/// [`Output::tapes`] holds every tape that the deck wrote. The listing and
/// the terminal output are those of the modules: the banner that the
/// `rustjoy` command writes first is not in them.
///
/// The first error stops the deck, as it stops NJOY2016: the end of the
/// input before `stop` is an error of module `njoy`, with exit code 2.
pub fn run_deck(
    cards: &str,
    tapes: impl IntoIterator<Item = (String, Tape)>,
    opts: &Options,
) -> Result<Output, NjoyError> {
    run_in_memory(cards, tapes, opts, DeckState::run_deck)
}

/// Run `run` on a new [`DeckState`] that reads `cards` and has the tapes
/// `tapes`, and collect what it wrote.
fn run_in_memory(
    cards: &str,
    tapes: impl IntoIterator<Item = (String, Tape)>,
    opts: &Options,
    run: impl FnOnce(&mut DeckState) -> Result<(), (String, Exit)>,
) -> Result<Output, NjoyError> {
    let mut store = TapeStore::new();
    for (n, t) in tapes {
        store.insert(&n, t);
    }
    let mut io = Io::new(cards.as_bytes().to_vec(), store);
    io.term = Some(Vec::new());
    let mut deck = DeckState::new(io, opts);
    let r = run(&mut deck);
    // the end of the program: the units that are still open are written
    deck.ctx.io.flush_all();
    let io = &mut deck.ctx.io;
    let out = Output {
        tapes: io.tapes.changes().filter_map(|(n, t)| t.map(|t| (n.to_string(), t.clone()))).collect(),
        listing: std::mem::take(&mut io.out),
        terminal: io.term.take().unwrap_or_default(),
    };
    match r {
        Ok(()) => Ok(out),
        Err((module, e)) => Err(NjoyError {
            module,
            message: e.reason,
            exit_code: e.code,
            listing: out.listing,
            terminal: out.terminal,
            tapes: out.tapes,
        }),
    }
}

/// Run `f`; an [`Exit`] unwind becomes `Err`. Another panic goes on.
fn catch_exit<T>(f: impl FnOnce() -> T) -> Result<T, Exit> {
    catch_unwind(AssertUnwindSafe(f)).map_err(|p| match p.downcast::<Exit>() {
        Ok(e) => *e,
        Err(p) => resume_unwind(p),
    })
}

/// The state of an NJOY deck: the I/O and `endf` variables (`ctx`) and the
/// state that each module keeps from one call to the next.
pub struct DeckState {
    pub ctx: Ctx,
    reconr: reconr::Reconr,
    broadr: broadr::Broadr,
    heatr: heatr::Heatr,
    moder: moder::Moder,
    thermr: thermr::Thermr,
    unresr: unresr::Unresr,
    purr: purr::Purr,
    leapr: leapr::Leapr,
    mixr: mixr::Mixr,
    resxsr: resxsr::Resxsr,
    dtfr: dtfr::Dtfr,
    gaminr: gaminr::Gaminr,
    groupr: groupr::Groupr,
    powr: powr::Powr,
    errorr: errorr::Errorr,
    covr: covr::Covr,
    plotr: plotr::Plotr,
    acer: acer::Acer,
    viewr: viewr::Viewr,
    /// The `samm` module of NJOY2016, shared by RECONR and ERRORR: it is
    /// put in the module while the module runs.
    samm: Samm,
}

impl DeckState {
    /// A new deck that reads its cards from `io.input`.
    pub fn new(io: Box<Io>, opts: &Options) -> DeckState {
        let mut ctx = Ctx::new(io);
        ctx.npage = (ctx.npage / 102) * 102;
        ctx.threads = opts.threads.max(1);
        DeckState {
            ctx,
            reconr: reconr::Reconr::new(),
            broadr: broadr::Broadr::new(),
            heatr: heatr::Heatr::new(),
            moder: moder::Moder::new(),
            thermr: thermr::Thermr::new(),
            unresr: unresr::Unresr::new(),
            purr: purr::Purr::new(),
            leapr: leapr::Leapr::new(),
            mixr: mixr::Mixr::new(),
            resxsr: resxsr::Resxsr::new(),
            dtfr: dtfr::Dtfr::new(),
            gaminr: gaminr::Gaminr::new(),
            groupr: groupr::Groupr::new(),
            powr: powr::Powr::new(),
            errorr: errorr::Errorr::new(),
            covr: covr::Covr::new(),
            plotr: plotr::Plotr::new(),
            acer: acer::Acer::new(),
            viewr: viewr::Viewr::new(),
            samm: Samm::default(),
        }
    }

    /// Run the module `name`; it reads its cards from the deck input.
    /// `--` (a comment card) does nothing. Another name is an error, as in
    /// NJOY. An error gives the [`Exit`] value: the program stops there.
    pub fn run_module(&mut self, name: &str) -> Result<(), Exit> {
        catch_exit(|| self.run(name))
    }

    /// Run the modules that the deck input names, one after another, up to
    /// `stop`, as NJOY2016 does: the modules share this state. The first
    /// error stops the deck and gives the module that was running (`njoy`
    /// for an error between modules, such as the end of the input) and the
    /// [`Exit`] value.
    pub fn run_deck(&mut self) -> Result<(), (String, Exit)> {
        loop {
            let v = catch_exit(|| self.ctx.io.input.read(&[Kind::Char(6)])).map_err(|e| ("njoy".to_string(), e))?;
            // a null value leaves the variable unchanged (blank on first read)
            let module = match &v[0] {
                Some(x) => x.chars(),
                None => "      ".to_string(),
            };
            let m = module.trim_end();
            if m == "stop" {
                return Ok(());
            }
            self.run_module(m).map_err(|e| (m.to_string(), e))?;
        }
    }

    fn run(&mut self, name: &str) {
        let c = &mut self.ctx;
        match name {
            "reconr" => {
                std::mem::swap(&mut self.reconr.samm, &mut self.samm);
                self.reconr.reconr(c);
                std::mem::swap(&mut self.reconr.samm, &mut self.samm);
            }
            "broadr" => self.broadr.broadr(c),
            "heatr" => self.heatr.heatr(c),
            "moder" => self.moder.moder(c),
            "thermr" => self.thermr.thermr(c),
            "unresr" => self.unresr.unresr(c),
            "gaspr" => gaspr::gaspr(c),
            "purr" => self.purr.purr(c),
            "leapr" => self.leapr.leapr(c),
            "mixr" => self.mixr.mixr(c),
            "resxsr" => self.resxsr.resxsr(c),
            "dtfr" => self.dtfr.dtfr(c),
            "groupr" => self.groupr.groupr(c),
            "powr" => self.powr.powr(c),
            "gaminr" => self.gaminr.gaminr(c),
            "errorr" => {
                std::mem::swap(&mut self.errorr.samm, &mut self.samm);
                self.errorr.errorr(c);
                std::mem::swap(&mut self.errorr.samm, &mut self.samm);
            }
            "covr" => self.covr.covr(c),
            "plotr" => self.plotr.plotr(c),
            "acer" => self.acer.acer(c),
            "viewr" => self.viewr.viewr(c),
            "--" => {}
            _ => {
                let strng = format!("illegal module name---{}", ffmt::a(name, 6));
                c.error("njoy", &strng, " ");
            }
        }
    }
}

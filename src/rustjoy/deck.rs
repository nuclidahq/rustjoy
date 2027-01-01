//! Run NJOY modules as library calls.
//!
//! [`run_module`] runs one module on tapes in memory and gives back the tapes
//! that it wrote, its listing and its terminal output. It reads no files and
//! writes no files (but see [`crate::tape::set_max_memory`]), and each call starts from new state: the result is the
//! same as NJOY2016 running that module alone, and two calls with the same
//! inputs give the same bytes. Calls on different threads at the same time
//! do not change each other.
//!
//! [`run_deck`] does the same for a whole deck, up to `stop`.
//! [`run_deck_keep`] gives back only the tapes that the caller names, and
//! frees the others as soon as the deck does not need them.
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
//! [`NjoyError`]. A panic (a bug in rustjoy) is not caught. The error
//! unwinds to the call, so it needs `panic = "unwind"` (the default).

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;
use std::panic::{catch_unwind, resume_unwind, AssertUnwindSafe};

use crate::cancel;

use crate::endf::Ctx;
use crate::ffmt;
use crate::fio::{Exit, Io, Kind};
use crate::samm::Samm;
use crate::tape::{Tape, TapeStore};
use crate::{
    broadr, ccccr, covr, dtfr, errorr, gaminr, gaspr, groupr, heatr, leapr, matxsr, mixr, moder, powr, purr, reconr, resxsr, thermr,
    plotr, unresr, util, viewr, wimsr, acer,
};

/// Options for a run.
#[derive(Clone, Debug)]
pub struct Options {
    /// Number of threads for the work that runs ahead in parallel (1: none).
    /// The results do not depend on it. Use 1 when running many decks at once.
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
    /// The module that was running (`njoy` for an error between the modules
    /// of a deck).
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
    /// The tapes that the module wrote before the error, as NJOY2016 leaves
    /// them on disk.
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
/// `stop`) on the tapes `tapes`, as the `rustjoy` command does. The first
/// error stops the deck.
pub fn run_deck(
    cards: &str,
    tapes: impl IntoIterator<Item = (String, Tape)>,
    opts: &Options,
) -> Result<Output, NjoyError> {
    run_in_memory(cards, tapes, opts, DeckState::run_deck)
}

/// [`run_deck`] for a caller that needs only the tapes `keep` (`tape26`,
/// ...). The result has only these. After each module, the run frees every
/// other tape whose unit number is not on a later card, so the peak memory is
/// lower: the PENDF tapes between the modules of a deck are often most of it.
///
/// A module that runs twice can use a unit of its first call without naming
/// it (a card that leaves the unit out). If that tape was freed, the run stops
/// with an error that says so; put the tape in `keep`. When the deck stops with
/// an error, [`NjoyError::tapes`] has the tapes that were not freed yet.
///
/// An input tape is also freed, but its memory is given back only if the
/// caller has no other copy of the [`Tape`].
pub fn run_deck_keep(
    cards: &str,
    tapes: impl IntoIterator<Item = (String, Tape)>,
    keep: &[&str],
    opts: &Options,
) -> Result<Output, NjoyError> {
    run_in_memory(cards, tapes, opts, |deck| {
        deck.run_deck_with(|io| io.tapes.free(keep, &io.input.numbers_left()))?;
        // (the text after `stop` can have numbers too)
        deck.ctx.io.flush_all();
        deck.ctx.io.tapes.free(keep, &BTreeSet::new());
        Ok(())
    })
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
    catch_unwind(AssertUnwindSafe(|| cancel::armed(f))).map_err(|p| match p.downcast::<Exit>() {
        Ok(e) => *e,
        Err(p) if p.is::<cancel::Stopped>() => {
            Exit { code: cancel::STOPPED, message: cancel::MESSAGE.into(), reason: cancel::MESSAGE.into() }
        }
        Err(p) => resume_unwind(p),
    })
}

/// The state of a module, made when the deck first runs the module: most
/// decks use few modules, and a short run must not pay for all of them.
struct Lazy<T> {
    new: fn() -> T,
    state: Option<Box<T>>,
}

impl<T> Lazy<T> {
    fn new(new: fn() -> T) -> Self {
        Lazy { new, state: None }
    }
    fn get(&mut self) -> &mut T {
        let new = self.new;
        self.state.get_or_insert_with(|| Box::new(new()))
    }
}

/// The state of an NJOY deck: the I/O and `endf` variables (`ctx`) and the
/// state that each module keeps from one call to the next.
pub struct DeckState {
    pub ctx: Ctx,
    reconr: Lazy<reconr::Reconr>,
    broadr: Lazy<broadr::Broadr>,
    heatr: Lazy<heatr::Heatr>,
    moder: Lazy<moder::Moder>,
    thermr: Lazy<thermr::Thermr>,
    unresr: Lazy<unresr::Unresr>,
    purr: Lazy<purr::Purr>,
    leapr: Lazy<leapr::Leapr>,
    ccccr: Lazy<ccccr::Ccccr>,
    matxsr: Lazy<matxsr::Matxsr>,
    wimsr: Lazy<wimsr::Wimsr>,
    mixr: Lazy<mixr::Mixr>,
    resxsr: Lazy<resxsr::Resxsr>,
    dtfr: Lazy<dtfr::Dtfr>,
    gaminr: Lazy<gaminr::Gaminr>,
    groupr: Lazy<groupr::Groupr>,
    powr: Lazy<powr::Powr>,
    errorr: Lazy<errorr::Errorr>,
    covr: Lazy<covr::Covr>,
    plotr: Lazy<plotr::Plotr>,
    acer: Lazy<acer::Acer>,
    viewr: Lazy<viewr::Viewr>,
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
            reconr: Lazy::new(reconr::Reconr::new),
            broadr: Lazy::new(broadr::Broadr::new),
            heatr: Lazy::new(heatr::Heatr::new),
            moder: Lazy::new(moder::Moder::new),
            thermr: Lazy::new(thermr::Thermr::new),
            unresr: Lazy::new(unresr::Unresr::new),
            purr: Lazy::new(purr::Purr::new),
            leapr: Lazy::new(leapr::Leapr::new),
            ccccr: Lazy::new(ccccr::Ccccr::new),
            matxsr: Lazy::new(matxsr::Matxsr::new),
            wimsr: Lazy::new(wimsr::Wimsr::new),
            mixr: Lazy::new(mixr::Mixr::new),
            resxsr: Lazy::new(resxsr::Resxsr::new),
            dtfr: Lazy::new(dtfr::Dtfr::new),
            gaminr: Lazy::new(gaminr::Gaminr::new),
            groupr: Lazy::new(groupr::Groupr::new),
            powr: Lazy::new(powr::Powr::new),
            errorr: Lazy::new(errorr::Errorr::new),
            covr: Lazy::new(covr::Covr::new),
            plotr: Lazy::new(plotr::Plotr::new),
            acer: Lazy::new(acer::Acer::new),
            viewr: Lazy::new(viewr::Viewr::new),
            samm: Samm::default(),
        }
    }

    /// Run the module `name`; it reads its cards from the deck input.
    /// `--` (a comment card) does nothing. Another name is an error, as in
    /// NJOY. An error gives the [`Exit`] value: the program stops there.
    pub fn run_module(&mut self, name: &str) -> Result<(), Exit> {
        self.run_name(&ffmt::text(name.as_bytes()))
    }

    /// Run the modules that the input names, up to `stop`. The first error
    /// stops the deck and gives the module that was running.
    pub fn run_deck(&mut self) -> Result<(), (String, Exit)> {
        self.run_deck_with(|_| ())
    }

    /// [`DeckState::run_deck`], with a call of `between` before each module but
    /// the first.
    pub(crate) fn run_deck_with(&mut self, mut between: impl FnMut(&mut Io)) -> Result<(), (String, Exit)> {
        for n in 0.. {
            let v = catch_exit(|| self.ctx.io.input.read(&[Kind::Char(6)])).map_err(|e| ("njoy".to_string(), e))?;
            // a null value leaves the variable unchanged (blank on first read)
            let module = match &v[0] {
                Some(x) => x.chars(),
                None => "      ".to_string(),
            };
            let m = ffmt::trim(&module);
            if m == "stop" {
                return Ok(());
            }
            if n > 0 {
                between(&mut self.ctx.io);
            }
            self.run_name(m).map_err(|e| (ffmt::utf8(m), e))?;
        }
        Ok(())
    }

    /// Run the module `name` (one `char` for each byte, see [`ffmt::text`]).
    fn run_name(&mut self, name: &str) -> Result<(), Exit> {
        catch_exit(|| self.run(name))
    }

    fn run(&mut self, name: &str) {
        let c = &mut self.ctx;
        match name {
            "reconr" => {
                std::mem::swap(&mut self.reconr.get().samm, &mut self.samm);
                self.reconr.get().reconr(c);
                std::mem::swap(&mut self.reconr.get().samm, &mut self.samm);
            }
            "broadr" => self.broadr.get().broadr(c),
            "heatr" => self.heatr.get().heatr(c),
            "moder" => self.moder.get().moder(c),
            "thermr" => self.thermr.get().thermr(c),
            "unresr" => self.unresr.get().unresr(c),
            "gaspr" => gaspr::gaspr(c),
            "purr" => self.purr.get().purr(c),
            "leapr" => self.leapr.get().leapr(c),
            "ccccr" => self.ccccr.get().ccccr(c),
            "matxsr" => self.matxsr.get().matxsr(c),
            "wimsr" => self.wimsr.get().wimsr(c),
            "mixr" => self.mixr.get().mixr(c),
            "resxsr" => self.resxsr.get().resxsr(c),
            "dtfr" => self.dtfr.get().dtfr(c),
            "groupr" => self.groupr.get().groupr(c),
            "powr" => self.powr.get().powr(c),
            "gaminr" => self.gaminr.get().gaminr(c),
            "errorr" => {
                std::mem::swap(&mut self.errorr.get().samm, &mut self.samm);
                self.errorr.get().errorr(c);
                std::mem::swap(&mut self.errorr.get().samm, &mut self.samm);
            }
            "covr" => self.covr.get().covr(c),
            "plotr" => self.plotr.get().plotr(c),
            "acer" => self.acer.get().acer(c),
            "viewr" => self.viewr.get().viewr(c),
            "--" => {}
            _ => {
                let strng = format!("illegal module name---{name:<6.6}");
                c.error("njoy", &strng, " ");
            }
        }
    }
}

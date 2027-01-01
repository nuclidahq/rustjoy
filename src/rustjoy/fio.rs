//! Emulation of Fortran sequential I/O units as gfortran implements them.
//!
//! Every unit is held in memory as a list of records plus a position, so the
//! Fortran semantics (rewind, backspace, "a write truncates the file after the
//! current record") are exact. Named units (`tapeNN`) get their records from
//! the tape store (`crate::tape::TapeStore`) when they are opened and give
//! them back when they are closed or when the run ends. This module reads
//! and writes no files.

#![allow(dead_code)]

use std::collections::{BTreeMap, BTreeSet};
use std::io::{BufRead, Write};
use std::sync::Arc;

use crate::ffmt;
use crate::disk::FileTape;
use crate::records::over_limit;
use crate::tape::{Mode, RecordBuf, Records, TapeStore};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Status {
    Old,
    New,
    Scratch,
}

pub struct Unit {
    pub formatted: bool,
    body: Body,
    pub pos: usize,
    pub path: Option<String>,
    pub dirty: bool,
    /// the records cannot go to a hidden file (do not try it for each write)
    stays: bool,
}

/// Where the records of a unit are.
enum Body {
    /// in memory, for a run in a program
    Memory(Records),
    /// in a file, for the `rustjoy` command, or in a hidden file if the
    /// tapes are over the limit of the caller (`tape::set_max_memory`)
    File(FileTape),
    /// with [`Io::copy_rec`], which uses them
    Away,
}

/// An error of a read or write of a file, which stops the program.
fn file_error(e: std::io::Error) -> ! {
    let text = e.to_string();
    fatal_runtime(&format!("Fortran runtime error: {}", text.split(" (os error").next().unwrap()))
}

impl Body {
    /// The records of a tape, for a unit of this mode.
    fn of(r: Records, mode: Mode) -> Body {
        r.file_tape(mode).map_or(Body::Memory(r), Body::File)
    }

    /// Record `i`, if there is one. The records before it were read or
    /// written.
    fn get(&mut self, i: usize) -> Option<&[u8]> {
        match self {
            Body::Memory(r) => r.get(i),
            Body::File(f) => f.get(i).unwrap_or_else(|e| file_error(e)),
            Body::Away => unreachable!(),
        }
    }

    /// Write record `i`, which is the last one then: a write ends the tape
    /// after the record that it writes.
    fn write(&mut self, i: usize, rec: Rec) {
        match self {
            Body::Memory(r) => {
                // (copied first if they are shared)
                let r = Arc::make_mut(r);
                r.truncate(i);
                match rec {
                    Rec::Bytes(b) => r.push(b),
                    Rec::Reals(head, v) => r.push_reals(head, v),
                    Rec::From(Body::Memory(from), k) => r.push_from(from, k),
                    Rec::From(from, k) => r.push(from.get(k).unwrap()),
                }
            }
            Body::File(f) => {
                let r = match rec {
                    Rec::Bytes(b) => f.write(i, |t| t.extend_from_slice(b)),
                    Rec::Reals(head, v) => f.write(i, |t| {
                        t.reserve(head.len() + 8 * v.len() + 4);
                        t.extend_from_slice(head);
                        real_bytes(v, |b| t.extend_from_slice(b));
                    }),
                    Rec::From(from, k) => {
                        let b = from.get(k).unwrap();
                        f.write(i, |t| t.extend_from_slice(b))
                    }
                };
                r.unwrap_or_else(|e| file_error(e));
            }
            Body::Away => unreachable!(),
        }
    }
}

/// A record to write.
enum Rec<'a> {
    Bytes(&'a [u8]),
    /// some bytes, then reals
    Reals(&'a [u8], &'a [f64]),
    /// this record of another unit
    From(&'a mut Body, usize),
}

impl Unit {
    fn mode(&self) -> Mode {
        Mode::from_formatted(self.formatted)
    }

    /// Write a record at the position.
    fn write(&mut self, rec: Rec) {
        self.dirty = true;
        self.body.write(self.pos, rec);
        self.pos += 1;
        if over_limit(0) && !self.stays {
            let mode = self.mode();
            if let Body::Memory(r) = &self.body {
                match r.moved_to_file(mode) {
                    Ok(Some(f)) => self.body = Body::File(f),
                    Ok(None) => {}
                    Err(_) => self.stays = true,
                }
            }
        }
    }

    /// True if there is a record at the position.
    fn more(&mut self) -> bool {
        match &mut self.body {
            Body::File(f) => f.has(self.pos).unwrap_or_else(|e| file_error(e)),
            b => b.get(self.pos).is_some(),
        }
    }

    /// The record at the position, which is read now.
    fn next(&mut self, nun: i32) -> &[u8] {
        let Some(r) = self.body.get(self.pos) else {
            fatal_runtime(&format!("Fortran runtime error: End of file (unit {})", nun));
        };
        self.pos += 1;
        r
    }
}

/// A copy of a formatted record: on the stack, unless it is long.
pub enum Line {
    #[doc(hidden)]
    Short([u8; 88], u8),
    #[doc(hidden)]
    Long(Vec<u8>),
}

impl Line {
    #[inline]
    fn new(s: &[u8]) -> Line {
        let mut b = [0; 88];
        match b.get_mut(..s.len()) {
            Some(to) => {
                to.copy_from_slice(s);
                Line::Short(b, s.len() as u8)
            }
            None => Line::Long(s.to_vec()),
        }
    }
}

impl std::ops::Deref for Line {
    type Target = [u8];
    #[inline]
    fn deref(&self) -> &[u8] {
        match self {
            Line::Short(b, n) => &b[..*n as usize],
            Line::Long(v) => v,
        }
    }
}

/// Give `put` the bytes of the reals in a record, in one or more parts.
#[inline]
pub(crate) fn real_bytes(v: &[f64], mut put: impl FnMut(&[u8])) {
    if cfg!(target_endian = "little") {
        // SAFETY: a real is 8 bytes, each with a value, in the order of the
        // record.
        put(unsafe { std::slice::from_raw_parts(v.as_ptr().cast(), std::mem::size_of_val(v)) });
    } else {
        v.iter().for_each(|x| put(&x.to_le_bytes()));
    }
}

/// Builder for one unformatted record (default integers are 4 bytes).
#[derive(Default)]
pub struct RecW {
    pub b: Vec<u8>,
}

impl RecW {
    pub fn new() -> Self {
        RecW { b: Vec::new() }
    }
    /// A record that will have `n` bytes.
    pub fn with_len(n: usize) -> Self {
        RecW { b: Vec::with_capacity(n) }
    }
    pub fn i(&mut self, v: i32) -> &mut Self {
        self.b.extend_from_slice(&v.to_le_bytes());
        self
    }
    pub fn r(&mut self, v: f64) -> &mut Self {
        self.b.extend_from_slice(&v.to_le_bytes());
        self
    }
    pub fn rs(&mut self, v: &[f64]) -> &mut Self {
        self.b.reserve(8 * v.len());
        real_bytes(v, |b| self.b.extend_from_slice(b));
        self
    }
}

/// Reader over one unformatted record.
pub struct RecR<'a> {
    pub b: &'a [u8],
    pub off: usize,
}

impl<'a> RecR<'a> {
    pub fn i(&mut self) -> i32 {
        if self.off + 4 > self.b.len() {
            fatal_runtime("Fortran runtime error: I/O past end of record on unformatted file");
        }
        let v = i32::from_le_bytes(self.b[self.off..self.off + 4].try_into().unwrap());
        self.off += 4;
        v
    }
    pub fn r(&mut self) -> f64 {
        if self.off + 8 > self.b.len() {
            fatal_runtime("Fortran runtime error: I/O past end of record on unformatted file");
        }
        let v = f64::from_le_bytes(self.b[self.off..self.off + 8].try_into().unwrap());
        self.off += 8;
        v
    }
    /// out.len() reals, as that many calls of `r` would read them.
    pub fn rs(&mut self, out: &mut [f64]) {
        let end = self.off + 8 * out.len();
        if end > self.b.len() {
            // the same error, after the reals that are there
            for x in out.iter_mut() {
                *x = self.r();
            }
            return;
        }
        for (x, s) in out.iter_mut().zip(self.b[self.off..end].chunks_exact(8)) {
            *x = f64::from_le_bytes(s.try_into().unwrap());
        }
        self.off = end;
    }
}

/// How a run stops before its end: the payload of the unwind that
/// [`fatal_runtime`] and `Ctx::error` start. The program that runs the deck
/// catches it, saves the units and the listing, writes `message` to standard
/// error and exits with `code`. `deck::run_module` catches it and returns
/// a `deck::NjoyError`.
#[derive(Debug, Clone)]
pub struct Exit {
    /// the exit status (77: `error`, 2: a run-time error)
    pub code: i32,
    /// the text that the program writes to standard error at the exit
    pub message: String,
    /// what went wrong, on one line
    pub reason: String,
}

/// A run-time error of the Fortran library: gfortran prints a message and
/// exits with status 2.
pub fn fatal_runtime(msg: &str) -> ! {
    std::panic::resume_unwind(Box::new(Exit { code: 2, message: msg.to_string(), reason: msg.trim().to_string() }))
}

pub struct Io {
    pub units: BTreeMap<i32, Unit>,
    /// the tapes that units open and close
    pub tapes: TapeStore,
    /// the listing (nsyso), or its last part if it goes to a file
    pub out: Vec<u8>,
    /// the file for the listing, and the bytes that are in it
    listing: Option<(&'static str, Option<std::fs::File>, usize)>,
    pub input: ListInput,
    /// worker mode (see `detached`): nothing is written anywhere
    pub quiet: bool,
    /// set in worker mode when anything tried to write
    pub touched: bool,
    /// the process is only for this run (the `rustjoy` program): an error of
    /// NJOY ends it at once, see `cli::run_program`
    pub(crate) ends_process: bool,
    /// the buffer of `with_text`
    text: String,
    /// the terminal output (nsyse), when it is kept here; None: it goes to
    /// standard output
    pub term: Option<Vec<u8>>,
}

/// Payload of the unwind that `Ctx::error` starts in worker mode.
pub struct WorkerAbort;

impl Io {
    pub fn new(input_text: Vec<u8>, tapes: TapeStore) -> Box<Io> {
        Self::with_input(ListInput::new(input_text), tapes)
    }

    /// An `Io` that reads its input records from `reader` one at a time,
    /// when a READ needs them (see [`ListInput::from_reader`]).
    pub fn from_reader(reader: Box<dyn BufRead + Send>, tapes: TapeStore) -> Box<Io> {
        Self::with_input(ListInput::from_reader(reader), tapes)
    }

    fn with_input(input: ListInput, tapes: TapeStore) -> Box<Io> {
        Box::new(Io {
            units: BTreeMap::new(),
            tapes,
            out: Vec::new(),
            listing: None,
            input,
            quiet: false,
            ends_process: false,
            text: String::new(),
            touched: false,
            term: None,
        })
    }

    /// An `Io` for a worker thread that computes values ahead of the main
    /// program: it has no units and no tapes, and writes nothing (listing,
    /// terminal, tapes). Any attempt to
    /// write sets `touched`, so the worker knows its result had a side
    /// effect and must not be used in place of the real call.
    pub fn detached() -> Box<Io> {
        Box::new(Io {
            units: BTreeMap::new(),
            tapes: TapeStore::new(),
            out: Vec::new(),
            listing: None,
            input: ListInput::new(Vec::new()),
            quiet: true,
            ends_process: false,
            text: String::new(),
            touched: false,
            term: None,
        })
    }

    /// Write one or more records to the listing (nsyso). `s` may contain '\n'
    /// for Fortran '/' record breaks; a final newline is added. Each `char` is
    /// one byte ([`ffmt::bytes`]).
    pub fn so(&mut self, s: &str) {
        if self.quiet {
            self.touched = true;
            return;
        }
        self.out.extend_from_slice(&ffmt::bytes(s));
        self.out.push(b'\n');
        self.listed();
    }

    /// The listing goes to the file `name`, a part at a time, and is not
    /// kept.
    pub(crate) fn list_to(&mut self, name: &'static str) {
        self.listing = Some((name, None, 0));
    }

    fn listed(&mut self) {
        if self.listing.is_some() && self.out.len() >= 1 << 14 {
            self.flush_listing();
        }
    }

    /// Write the listing up to here to its file.
    pub(crate) fn flush_listing(&mut self) {
        if let Some((name, file, n)) = &mut self.listing {
            if file.is_none() {
                *file = std::fs::File::create(*name).ok();
            }
            if let Some(f) = file {
                let _ = f.write_all(&self.out);
            }
            *n += self.out.len();
            self.out.clear();
        }
    }

    /// The number of bytes in the listing.
    pub fn listing_len(&self) -> usize {
        self.out.len() + self.listing.as_ref().map_or(0, |l| l.2)
    }

    /// Write to the terminal (nsyse). Each `char` is one byte.
    pub fn se(&mut self, s: &str) {
        if self.quiet {
            self.touched = true;
            return;
        }
        if let Some(t) = &mut self.term {
            t.extend_from_slice(&ffmt::bytes(s));
            t.push(b'\n');
            return;
        }
        let stdout = std::io::stdout();
        let mut h = stdout.lock();
        let _ = h.write_all(&ffmt::bytes(s));
        let _ = h.write_all(b"\n");
    }

    /// Give the records of every changed unit to the tape store, or complete
    /// its file (as the end of the program writes the files of the units that
    /// are still open). The units stay open.
    pub fn flush_all(&mut self) {
        if self.quiet {
            return;
        }
        for u in self.units.values_mut().filter(|u| u.dirty) {
            let mode = u.mode();
            if let Some(p) = &u.path {
                match &mut u.body {
                    Body::Memory(recs) => {
                        // the store gets a copy of the Arc, so trim the records
                        // here: a stored tape needs no room to grow
                        if let Some(r) = Arc::get_mut(recs) {
                            r.shrink_to_fit();
                        }
                        self.tapes.write(p, mode, Arc::clone(recs));
                    }
                    Body::File(f) if !self.tapes.has_files() => match f.share() {
                        Ok(r) => self.tapes.write(p, mode, Records::new(r)),
                        Err(e) => eprintln!("cannot write {p}: {e}"),
                    },
                    Body::File(f) => {
                        // (no error here: this can be after one)
                        if let Err(e) = f.finish() {
                            eprintln!("cannot write {p}: {e}");
                        }
                    }
                    Body::Away => {}
                }
            }
            u.dirty = false;
        }
        let _ = std::io::stdout().flush();
    }

    /// The tape that a unit opens, or None if there is no such tape.
    fn open_tape(&self, path: &str, mode: Mode) -> Option<Body> {
        if self.tapes.is_freed(path) {
            // NJOY2016 would read the tape here: do not go on without it
            fatal_runtime(&format!(
                "{path} is needed again, but it was freed: no card after its last use names it. Add {path} to the tapes to keep"
            ));
        }
        if self.tapes.is_file(path) {
            match FileTape::open(path, mode) {
                Ok(f) => return Some(Body::File(f)),
                Err(e) if e.kind() == std::io::ErrorKind::Unsupported => {}
                Err(_) => return None,
            }
        }
        self.tapes.read(path, mode).map(|r| Body::of(r, mode))
    }

    /// A new tape for a unit (without a path: a scratch tape).
    fn new_tape(&mut self, path: Option<&str>, mode: Mode) -> Body {
        if self.tapes.has_files() {
            match path {
                None => return Body::File(FileTape::scratch(mode)),
                Some(p) => {
                    if let Ok(f) = FileTape::create(p, mode) {
                        self.tapes.made_file(p);
                        return Body::File(f);
                    }
                    // the end of the run reports the error
                }
            }
        }
        Body::Memory(Records::new(RecordBuf::for_mode(mode)))
    }

    pub fn open(&mut self, nun: i32, formatted: bool, status: Status, path: Option<&str>) {
        if self.units.contains_key(&nun) {
            // Re-opening a connected unit without FILE= refers to the same
            // file: gfortran leaves the connection as it is.
            if path.is_none() || self.units[&nun].path.as_deref() == path {
                return;
            }
            self.close(nun, false);
        }
        let mode = Mode::from_formatted(formatted);
        let path = if status == Status::Scratch { None } else { path };
        let body = if status == Status::Old {
            let p = path.unwrap();
            self.open_tape(p, mode).unwrap_or_else(|| {
                fatal_runtime(&format!("Fortran runtime error: Cannot open file '{}': No such file or directory", p))
            })
        } else {
            self.new_tape(path, mode)
        };
        let path = path.map(|s| s.to_string());
        self.units.insert(nun, Unit { formatted, body, pos: 0, path, dirty: status == Status::New, stays: false });
    }

    fn unit(&mut self, nun: i32, formatted: bool) -> &mut Unit {
        crate::cancel::check();
        if !self.units.contains_key(&nun) {
            // implicit open, as gfortran does with fort.N
            // (gfortran creates the file when it does not exist)
            let path = format!("fort.{}", nun);
            let mode = Mode::from_formatted(formatted);
            let old = self.open_tape(&path, mode);
            let dirty = old.is_none();
            let body = old.unwrap_or_else(|| self.new_tape(Some(&path), mode));
            self.units.insert(nun, Unit { formatted, body, pos: 0, path: Some(path), dirty, stays: false });
        }
        let u = self.units.get_mut(&nun).unwrap();
        if u.formatted != formatted {
            fatal_runtime(&format!(
                "Fortran runtime error: {} I/O on {} unit {}",
                if formatted { "Formatted" } else { "Unformatted" },
                if u.formatted { "formatted" } else { "unformatted" },
                nun
            ));
        }
        u
    }

    pub fn rewind(&mut self, nun: i32) {
        if let Some(u) = self.units.get_mut(&nun) {
            u.pos = 0;
        }
    }

    /// The number of records before the position of unit nun (0 at the
    /// start of the tape, or for a unit that is not open).
    pub fn position(&self, nun: i32) -> usize {
        self.units.get(&nun).map_or(0, |u| u.pos)
    }

    pub fn backspace(&mut self, nun: i32) {
        if let Some(u) = self.units.get_mut(&nun) {
            if u.pos > 0 {
                u.pos -= 1;
            }
        }
    }

    pub fn close(&mut self, nun: i32, _delete: bool) {
        if let Some(u) = self.units.remove(&nun) {
            let mode = u.mode();
            if let Some(p) = u.path.filter(|_| u.dirty) {
                match u.body {
                    Body::Memory(recs) => self.tapes.write(&p, mode, recs),
                    Body::File(mut f) if !self.tapes.has_files() => {
                        let r = f.share().unwrap_or_else(|e| file_error(e));
                        self.tapes.write(&p, mode, Records::new(r));
                    }
                    Body::File(mut f) => f.finish().unwrap_or_else(|e| file_error(e)),
                    Body::Away => {}
                }
            }
        }
    }

    pub fn is_open(&self, nun: i32) -> bool {
        self.units.contains_key(&nun)
    }

    /// Read one formatted record.
    pub fn read_line(&mut self, nun: i32) -> Line {
        Line::new(self.unit(nun, true).next(nun))
    }

    /// `write_line` of a byte string.
    pub fn write_line_bytes(&mut self, nun: i32, s: &[u8]) {
        self.unit(nun, true).write(Rec::Bytes(s));
    }

    /// Write one formatted record. Each `char` of `s` is one byte.
    pub fn write_line(&mut self, nun: i32, s: &str) {
        self.write_line_bytes(nun, &ffmt::bytes(s));
    }

    /// `write_line` of `format_args!`: the text is made in a buffer that
    /// stays, for the lines that a module writes many of.
    pub fn write_line_args(&mut self, nun: i32, args: std::fmt::Arguments) {
        self.with_text(args, |io, s| io.write_line(nun, s));
    }

    /// `so` of `format_args!`.
    pub fn so_args(&mut self, args: std::fmt::Arguments) {
        self.with_text(args, |io, s| io.so(s));
    }

    fn with_text(&mut self, args: std::fmt::Arguments, put: impl FnOnce(&mut Io, &str)) {
        let mut text = std::mem::take(&mut self.text);
        text.clear();
        std::fmt::Write::write_fmt(&mut text, args).unwrap();
        put(self, &text);
        self.text = text;
    }

    /// The records of unit nun from its start, for list-directed reads. The
    /// unit itself does not move.
    pub(crate) fn list_input_of(&mut self, nun: i32) -> ListInput {
        let hidden = !self.tapes.has_files();
        let u = self.unit(nun, true);
        let copy = match (&mut u.body, &u.path) {
            (Body::File(f), _) if hidden => {
                let r = f.share().unwrap_or_else(|e| file_error(e));
                Some(Body::of(Records::new(r), Mode::Text))
            }
            (Body::Memory(r), _) => Some(Body::Memory(Arc::clone(r))),
            (Body::File(f), Some(p)) => {
                f.finish().unwrap_or_else(|e| file_error(e));
                FileTape::open(p, Mode::Text).ok().map(Body::File)
            }
            _ => None,
        };
        let copy = copy.unwrap_or_else(|| {
            let mut r = RecordBuf::for_mode(Mode::Text);
            while let Some(b) = u.body.get(r.len()) {
                r.push(b);
            }
            Body::Memory(Records::new(r))
        });
        ListInput::from_source(Box::new(TapeLines(copy, 0)))
    }

    /// Read one unformatted record; the caller decodes it.
    pub fn read_rec(&mut self, nun: i32) -> Vec<u8> {
        self.unit(nun, false).next(nun).to_vec()
    }

    /// Like read_rec but returns a borrowed record (avoids a copy).
    pub fn read_rec_with<T>(&mut self, nun: i32, f: impl FnOnce(&mut RecR) -> T) -> T {
        let mut rr = RecR { b: self.unit(nun, false).next(nun), off: 0 };
        f(&mut rr)
    }

    /// Read one unformatted record of unit nun and write its first `n(record)`
    /// bytes to each unit of `to` (0: no unit).
    pub fn copy_rec(&mut self, nun: i32, to: [i32; 2], n: impl FnOnce(&[u8]) -> usize) {
        let u = self.unit(nun, false);
        let p = u.pos;
        let rec = u.next(nun);
        let (len, whole) = (n(rec), rec.len());
        if to.contains(&nun) {
            let rec = rec[..len].to_vec();
            to.into_iter().filter(|&t| t != 0).for_each(|t| self.write_bytes(t, &rec));
            return;
        }
        // the records leave their unit while they are read
        let mut from = std::mem::replace(&mut u.body, Body::Away);
        for t in to.into_iter().filter(|&t| t != 0) {
            if len == whole {
                self.unit(t, false).write(Rec::From(&mut from, p));
            } else {
                self.write_bytes(t, &from.get(p).unwrap()[..len]);
            }
        }
        if let Some(u) = self.units.get_mut(&nun) {
            u.body = from;
        }
    }

    /// Record i (from 0) of unit nun, which has been read.
    pub fn record(&mut self, nun: i32, i: usize) -> &[u8] {
        self.units.get_mut(&nun).unwrap().body.get(i).unwrap()
    }

    /// True when the next unformatted read of unit nun would hit the end
    /// of file (Fortran `END=`).
    pub fn rec_eof(&mut self, nun: i32) -> bool {
        let u = self.unit(nun, false);
        !u.more()
    }

    /// True when the next formatted read of unit nun would hit the end
    /// of file (Fortran `END=`).
    pub fn line_eof(&mut self, nun: i32) -> bool {
        let u = self.unit(nun, true);
        !u.more()
    }

    pub fn write_rec(&mut self, nun: i32, rec: RecW) {
        self.write_bytes(nun, &rec.b);
    }

    /// `write_rec` for the bytes of a record.
    pub fn write_bytes(&mut self, nun: i32, rec: &[u8]) {
        self.unit(nun, false).write(Rec::Bytes(rec));
    }

    /// `write_rec` for a record that has only reals.
    pub fn write_reals(&mut self, nun: i32, v: &[f64]) {
        self.unit(nun, false).write(Rec::Reals(&[], v));
    }

    /// `write_rec` for a record of integers, then reals.
    pub(crate) fn write_ints_reals<const N: usize>(&mut self, nun: i32, ints: [i32; N], v: &[f64]) {
        let ints = ints.map(i32::to_le_bytes);
        self.unit(nun, false).write(Rec::Reals(ints.as_flattened(), v));
    }
}

// --------------------------------------------------- list-directed input --

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Kind {
    Int,
    Real,
    /// `real(4)`: the text is rounded one time only, to 4 bytes.
    Real4,
    /// text: the value has one `char` for each byte ([`ffmt::text`])
    Char(usize),
}

#[derive(Clone, Debug)]
pub enum Val {
    Int(i32),
    Real(f64),
    Char(String),
}

impl Val {
    pub fn int(&self) -> i32 {
        match self {
            Val::Int(i) => *i,
            _ => unreachable!(),
        }
    }
    pub fn real(&self) -> f64 {
        match self {
            Val::Real(x) => *x,
            _ => unreachable!(),
        }
    }
    pub fn chars(&self) -> String {
        match self {
            Val::Char(s) => s.clone(),
            _ => unreachable!(),
        }
    }
}

/// The value of a list-directed integer item: `d` (the value the
/// variable had) when the input gives none.
pub fn geti(v: &Option<Val>, d: i32) -> i32 {
    match v {
        Some(Val::Int(i)) => *i,
        Some(Val::Real(x)) => *x as i32,
        _ => d,
    }
}

/// The value of a list-directed real item: `d` (the value the variable
/// had) when the input gives none.
pub fn getr(v: &Option<Val>, d: f64) -> f64 {
    match v {
        Some(Val::Real(x)) => *x,
        Some(Val::Int(i)) => *i as f64,
        _ => d,
    }
}

/// The value of a list-directed character item: the first `n`
/// characters, blank padded to `n`; `d` (the value the variable had)
/// when the input gives none.
pub fn getc(v: &Option<Val>, n: usize, d: &str) -> String {
    match v {
        Some(Val::Char(s)) => format!("{:<n$}", s.chars().take(n).collect::<String>()),
        _ => d.to_string(),
    }
}

/// The bytes of a list-directed character item; blanks when the input gives
/// none.
pub fn getb<const N: usize>(v: &Option<Val>) -> [u8; N] {
    let mut b = [b' '; N];
    if let Some(Val::Char(s)) = v {
        for (d, s) in b.iter_mut().zip(ffmt::bytes(s).iter()) {
            *d = *s;
        }
    }
    b
}

/// The `real(4)` nearest to the number in `s`, which is `v` as an 8-byte
/// real.
fn real4(s: &str, v: f64) -> f32 {
    let mut t = s.to_ascii_lowercase().replace(['d', 'q'], "e");
    // 1.5+3 is 1.5e+3
    if !t.contains('e') {
        if let Some(i) = t[1.min(t.len())..].find(['+', '-']) {
            t.insert(i + 1, 'e');
        }
    }
    t.parse().unwrap_or(v as f32)
}

/// gfortran list-directed (`read(nsysi,*)`) input.
pub struct ListInput {
    lines: Vec<Vec<u8>>,
    rec: usize,
    /// where the records after `lines` come from; None: `lines` is all
    source: Option<Box<dyn Lines>>,
    /// the number of the first record in `lines`: with a source, the records
    /// that were read are not kept
    first: usize,
}

/// Something that gives records one at a time, and None at the end.
trait Lines: Send {
    fn next_line(&mut self) -> Option<Vec<u8>>;
}

struct Reader(Box<dyn BufRead + Send>);

impl Lines for Reader {
    fn next_line(&mut self) -> Option<Vec<u8>> {
        let mut buf = Vec::new();
        match self.0.read_until(b'\n', &mut buf) {
            Ok(0) => None,
            Ok(_) => {
                if buf.last() == Some(&b'\n') {
                    buf.pop();
                }
                Some(buf)
            }
            Err(e) => panic!("reading standard input: {}", e),
        }
    }
}

/// The records of a tape from a position.
struct TapeLines(Body, usize);

impl Lines for TapeLines {
    fn next_line(&mut self) -> Option<Vec<u8>> {
        self.1 += 1;
        self.0.get(self.1 - 1).map(<[u8]>::to_vec)
    }
}

enum Tok {
    Value(Line, bool), // text, quoted
    Null,
    Slash,
}

impl ListInput {
    pub fn new(text: Vec<u8>) -> Self {
        let mut lines = Vec::new();
        let mut start = 0;
        for (i, b) in text.iter().enumerate() {
            if *b == b'\n' {
                lines.push(text[start..i].to_vec());
                start = i + 1;
            }
        }
        if start < text.len() {
            lines.push(text[start..].to_vec());
        }
        ListInput { lines, rec: 0, source: None, first: 0 }
    }

    /// Input that reads its records from `reader` only when a READ needs
    /// them, as gfortran reads standard input. NJOY2016 reads its deck this
    /// way, so a program that writes the deck to a pipe and keeps the pipe
    /// open (OpenMC's `openmc.data.njoy`) gets its run, as with NJOY2016.
    pub fn from_reader(reader: Box<dyn BufRead + Send>) -> Self {
        ListInput::from_source(Box::new(Reader(reader)))
    }

    fn from_source(source: Box<dyn Lines>) -> Self {
        ListInput { lines: Vec::new(), rec: 0, source: Some(source), first: 0 }
    }

    /// Record `i`, which exists.
    fn line(&self, i: usize) -> &[u8] {
        &self.lines[i - self.first]
    }

    /// Whether record `i` exists: records up to `i` are read from the
    /// source if they are not read yet.
    fn has_line(&mut self, i: usize) -> bool {
        while i >= self.first + self.lines.len() {
            let Some(src) = self.source.as_mut() else { return false };
            let Some(l) = src.next_line() else {
                self.source = None;
                return false;
            };
            self.lines.push(l);
        }
        true
    }

    /// All the whole numbers in the records that are not read yet: each group
    /// of digits, also in a text or in a real number. So a unit whose number
    /// is not here is not on a later card. Only for input that is in memory.
    pub(crate) fn numbers_left(&self) -> BTreeSet<u32> {
        debug_assert!(self.source.is_none());
        self.lines[self.rec.min(self.lines.len())..]
            .iter()
            .flat_map(|l| l.split(|b| !b.is_ascii_digit()))
            .filter_map(|d| std::str::from_utf8(d).ok()?.parse().ok())
            .collect()
    }

    /// Perform one list-directed READ for the given item kinds. Items that
    /// receive no value (null values, or a terminating slash) are `None` and
    /// must be left unchanged by the caller.
    pub fn read(&mut self, kinds: &[Kind]) -> Vec<Option<Val>> {
        let mut out = self.read_dyn(|o| kinds.get(o.len()).copied());
        while out.len() < kinds.len() {
            out.push(None);
        }
        out
    }

    /// One list-directed READ where the list depends on the values read
    /// so far (an implied DO such as `read(nsysi,*) n,(x(i),i=1,n)`, whose
    /// limit is the value of `n` just read). `next` gives the kind of the
    /// next item from the items read so far, or `None` at the end of the
    /// list. A slash ends the READ early: the result is then shorter.
    pub fn read_dyn(&mut self, mut next: impl FnMut(&[Option<Val>]) -> Option<Kind>) -> Vec<Option<Val>> {
        let mut out: Vec<Option<Val>> = Vec::new();
        if !self.has_line(self.rec) {
            fatal_runtime("Fortran runtime error: End of file (standard input)");
        }
        let mut line = self.rec;
        let mut p = 0usize;
        let mut first = true; // at start of the READ (a leading comma is a null)
        let mut after_comma = false;
        let mut pending: Option<(usize, Option<(Vec<u8>, bool)>)> = None; // repeat
        let mut done = false;
        while let Some(kind) = next(&out) {
            if let Some((n, v)) = pending.take() {
                let k = kind;
                out.push(match &v {
                    None => None,
                    Some((t, q)) => Some(Self::convert(t, *q, k)),
                });
                if n > 1 {
                    pending = Some((n - 1, v));
                }
                continue;
            }
            // get next token
            let tok = self.next_token(&mut line, &mut p, &mut first, &mut after_comma, kind);
            match tok {
                Tok::Slash => {
                    done = true;
                    break;
                }
                Tok::Null => out.push(None),
                Tok::Value(t, q) => {
                    // repeat count?
                    if !q {
                        if let Some(star) = t.iter().position(|c| *c == b'*') {
                            let (r, rest) = (&t[..star], &t[star + 1..]);
                            if !r.is_empty() && r.iter().all(|c| c.is_ascii_digit()) {
                                let n: usize = String::from_utf8_lossy(r).parse().unwrap();
                                let v = if rest.is_empty() {
                                    None
                                } else {
                                    let (rt, rq) = if rest[0] == b'\'' || rest[0] == b'"' {
                                        (rest[1..rest.len() - 1].iter().copied().filter(|&b| b != b'\r').collect(), true)
                                    } else {
                                        (rest.to_vec(), false)
                                    };
                                    Some((rt, rq))
                                };
                                pending = Some((n, v));
                                continue;
                            }
                        }
                    }
                    out.push(Some(Self::convert(&t, q, kind)));
                }
            }
        }
        let _ = done;
        // the rest of the current record is skipped
        if self.source.is_some() {
            let read = (line + 1 - self.first).min(self.lines.len());
            self.lines.drain(..read);
            self.first += read;
        }
        self.rec = line + 1;
        out
    }

    fn convert(t: &[u8], quoted: bool, k: Kind) -> Val {
        let s = || String::from_utf8_lossy(t);
        match k {
            Kind::Int => {
                if quoted {
                    fatal_runtime("Fortran runtime error: Bad integer for item in list input");
                }
                match ffmt::read_i(t) {
                    Ok(v) if !t.contains(&b'.') => Val::Int(v),
                    _ => fatal_runtime(&format!(
                        "Fortran runtime error: Bad integer for item in list input: '{}'",
                        s()
                    )),
                }
            }
            Kind::Real | Kind::Real4 => {
                if quoted {
                    fatal_runtime("Fortran runtime error: Bad real number in item of list input");
                }
                match ffmt::read_f(t, 0) {
                    Ok(v) if k == Kind::Real4 => Val::Real(f64::from(real4(&s(), v))),
                    Ok(v) => Val::Real(v),
                    Err(_) => fatal_runtime(&format!(
                        "Fortran runtime error: Bad real number in item of list input: '{}'",
                        s()
                    )),
                }
            }
            Kind::Char(n) => {
                let mut v: Vec<u8> = t.to_vec();
                v.resize(n, b' ');
                Val::Char(ffmt::text(&v))
            }
        }
    }

    fn next_token(
        &mut self,
        line: &mut usize,
        p: &mut usize,
        first: &mut bool,
        after_comma: &mut bool,
        _kind: Kind,
    ) -> Tok {
        loop {
            if !self.has_line(*line) {
                fatal_runtime("Fortran runtime error: End of file (standard input)");
            }
            let l = self.line(*line);
            // skip blanks
            while *p < l.len() && (l[*p] == b' ' || l[*p] == b'\t' || l[*p] == b'\r') {
                *p += 1;
            }
            if *p >= l.len() {
                // end of record acts as a blank
                *line += 1;
                *p = 0;
                continue;
            }
            let c = l[*p];
            if c == b',' {
                *p += 1;
                if *first || *after_comma {
                    *first = false;
                    *after_comma = true;
                    return Tok::Null;
                }
                *after_comma = true;
                continue;
            }
            if c == b'/' {
                *p += 1;
                return Tok::Slash;
            }
            *first = false;
            *after_comma = false;
            if c == b'\'' || c == b'"' {
                // quoted string; may continue on following records
                let q = c;
                *p += 1;
                let mut s = Vec::new();
                loop {
                    let l = self.line(*line);
                    if *p >= l.len() {
                        *line += 1;
                        *p = 0;
                        if !self.has_line(*line) {
                            fatal_runtime("Fortran runtime error: End of file (standard input)");
                        }
                        continue;
                    }
                    let ch = l[*p];
                    if ch == q {
                        if *p + 1 < l.len() && l[*p + 1] == q {
                            s.push(q);
                            *p += 2;
                            continue;
                        }
                        *p += 1;
                        break;
                    }
                    // (gfortran drops a carriage return in quoted text)
                    if ch != b'\r' {
                        s.push(ch);
                    }
                    *p += 1;
                }
                self.after_value(line, p, after_comma);
                return Tok::Value(Line::new(&s), true);
            }
            // unquoted value: up to blank, comma, slash or end of record
            let l = self.line(*line);
            let start = *p;
            while *p < l.len() {
                let ch = l[*p];
                if ch == b' ' || ch == b'\t' || ch == b',' || ch == b'/' || ch == b'\r' {
                    break;
                }
                // a repeat count followed by a quoted string, e.g. 3*'abc'
                if (ch == b'\'' || ch == b'"') && *p > start && l[*p - 1] == b'*' {
                    let q = ch;
                    *p += 1;
                    while *p < l.len() && l[*p] != q {
                        *p += 1;
                    }
                    if *p < l.len() {
                        *p += 1;
                    }
                    break;
                }
                *p += 1;
            }
            let t = Line::new(&l[start..*p]);
            self.after_value(line, p, after_comma);
            return Tok::Value(t, false);
        }
    }

    /// Consume a value separator after a value: blanks and at most one comma.
    fn after_value(&mut self, line: &mut usize, p: &mut usize, after_comma: &mut bool) {
        let l = self.line(*line);
        while *p < l.len() && (l[*p] == b' ' || l[*p] == b'\t' || l[*p] == b'\r') {
            *p += 1;
        }
        if *p < l.len() && l[*p] == b',' {
            *p += 1;
            *after_comma = true;
        } else {
            *after_comma = false;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Text that is not ASCII (UTF-8, cut in a letter, and Latin-1) has the
    /// same bytes in all outputs as in the input.
    #[test]
    fn text_keeps_its_bytes() {
        let deck = b"'abcde\xc3\xa9' 'abcd\xc3\xa9' '\xfcran'\n".to_vec();
        let mut io = Io::new(deck, TapeStore::new());
        io.term = Some(Vec::new());
        let v = io.input.read(&[Kind::Char(6); 3]);
        let want: [&[u8; 6]; 3] = [b"abcde\xc3", b"abcd\xc3\xa9", b"\xfcran  "];
        io.open(20, true, Status::New, Some("tape20"));
        for (i, (v, w)) in v.iter().zip(want).enumerate() {
            assert_eq!(&getb::<6>(v), w);
            let s = getc(v, 6, "");
            assert_eq!(s.chars().count(), 6);
            io.so(&s);
            io.se(&s);
            io.write_line(20, &s);
            assert_eq!(io.record(20, i), w);
        }
        let all = [&want[0][..], want[1], want[2], b""].join(&b'\n');
        assert_eq!(io.out, all);
        assert_eq!(io.term.unwrap(), all);
    }

    /// gfortran drops a carriage return in quoted text, also at the end of a
    /// record in the text (a deck with CR LF).
    #[test]
    fn quoted_text_has_no_carriage_return() {
        let mut inp = ListInput::new(b"'$\r'/\n'te\rxt' \"\ra\"\r\n'ab\r\ncd'/\r\n2*'x\ry'/\n".to_vec());
        let mut next = |n| inp.read(&vec![Kind::Char(4); n]).iter().map(|v| getc(v, 4, "")).collect::<Vec<_>>();
        assert_eq!(next(1), ["$   "]);
        assert_eq!(next(2), ["text", "a   "]);
        assert_eq!(next(1), ["abcd"]);
        assert_eq!(next(2), ["xy  ", "xy  "]);
    }
}

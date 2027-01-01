//! Tapes in memory.
//!
//! A [`Tape`] is the content of one NJOY tape: its mode (text or binary) and
//! its records. The bytes of a tape file are the bytes that gfortran writes:
//! for a text tape, each record and a newline; for a binary tape, each record
//! between two 4-byte little-endian length markers.
//!
//! A [`TapeStore`] holds the tapes that a run reads and writes, by file name
//! (`tape20`, ...). The modules never read or write files: they open units,
//! and the units get their records from the store and give them back when
//! they are closed. The `rustjoy` command gives the store a *source* that
//! reads a file from disk the first time a name is asked for, and at the end
//! it writes the tapes that changed to disk (see `cli.rs`). When the tapes
//! are large, it writes them after each module and does not hold them.
//!
//! The store behaves exactly as files on disk would: a unit that opens a
//! name gets the records that a file written at the last close would give
//! when read back, in the mode of the unit.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;
use std::sync::Arc;

pub use crate::records::RecordBuf;
use crate::disk::{is_line, FileTape};
use crate::records::{self, Block, FileRest};

/// The limit of [`set_max_memory`] at the start of a process: 512 MB.
pub const DEFAULT_MAX_MEMORY: usize = 512_000_000;

/// The most memory for the tapes of the process, in bytes. The default is
/// [`DEFAULT_MAX_MEMORY`]. None: no limit, and rustjoy writes no files that the
/// caller did not ask for.
///
/// A tape that goes over the limit moves to a hidden file in the directory for temporary files (`TMPDIR` on Linux and macOS). The system
/// frees the file when nothing uses the tape any more, also after a crash. The
/// results are the same.
///
/// The limit is for the tapes only: the arrays of a module, and the PREPRO
/// functions while they run, need memory in addition. [`RecordBuf::get`]
/// and [`RecordBuf::iter`] read all of a tape in a hidden file to memory.
/// A tape that is in memory already stays there.
pub fn set_max_memory(bytes: Option<usize>) {
    records::set_limit(bytes);
}

/// The limit of [`set_max_memory`].
pub fn max_memory() -> Option<usize> {
    records::limit()
}

/// Text (formatted, a positive unit number in NJOY) or binary (unformatted,
/// a negative unit number).
#[derive(Clone, Copy, PartialEq, Eq, Debug, Hash)]
pub enum Mode {
    Text,
    Binary,
}

impl Mode {
    pub fn from_formatted(formatted: bool) -> Mode {
        if formatted {
            Mode::Text
        } else {
            Mode::Binary
        }
    }
}

/// The records of a tape. They are shared and copied only on a change, so a
/// tape given to a run is never changed by it.
pub type Records = Arc<RecordBuf>;

/// One tape: its mode and its records.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Tape {
    pub mode: Mode,
    pub records: Records,
}

impl Tape {
    /// The records one at a time, also if they are in a hidden file (see
    /// [`set_max_memory`]).
    pub(crate) fn cursor(&self) -> records::Cursor<'_> {
        self.records.cursor()
    }

    /// Give each record to `f`. This does not read a tape that is in a hidden
    /// file to memory (see [`set_max_memory`]).
    pub fn for_each_record(&self, mut f: impl FnMut(&[u8])) {
        let mut records = self.cursor();
        while let Some(r) = records.next() {
            f(r);
        }
    }

    /// True if a record after the tape label has a material number.
    pub(crate) fn has_material(&self) -> bool {
        let mut records = self.cursor();
        records.next();
        while let Some(r) = records.next() {
            let mat = r.get(66..70).and_then(|f| std::str::from_utf8(f).ok()?.trim().parse::<i32>().ok());
            if mat.is_some_and(|m| m > 0) {
                return true;
            }
        }
        false
    }

    /// This tape with another first record. A tape in a hidden file gives one
    /// in a hidden file, if there can be one.
    pub(crate) fn with_first(&self, first: &[u8]) -> Tape {
        let in_file = || -> std::io::Result<RecordBuf> {
            let mut t = FileTape::hidden(self.mode)?;
            t.add_record(first)?;
            let mut records = self.cursor();
            records.next();
            while let Some(r) = records.next() {
                t.add_record(r)?;
            }
            t.share()
        };
        if self.records.is_in_file() {
            if let Ok(r) = in_file() {
                return Tape::from_records(self.mode, r);
            }
        }
        let records: RecordBuf = std::iter::once(first).chain(self.records.iter().skip(1)).collect();
        Tape::from_records(self.mode, records)
    }

    /// An empty tape.
    pub fn new(mode: Mode) -> Tape {
        Tape { mode, records: Arc::new(RecordBuf::for_mode(mode)) }
    }

    pub fn from_records(mode: Mode, records: impl Into<RecordBuf>) -> Tape {
        Tape { mode, records: Arc::new(records.into()) }
    }

    /// The records of a file's bytes, read in the given mode, as gfortran
    /// reads them.
    pub fn from_bytes(mode: Mode, bytes: &[u8]) -> Tape {
        Tape::from_vec(mode, bytes.to_vec())
    }

    /// [`Tape::from_bytes`] of bytes that the caller does not need any more:
    /// the records stay in the same memory.
    pub fn from_vec(mode: Mode, bytes: Vec<u8>) -> Tape {
        let t = Tape::from_records(mode, RecordBuf::from_file_bytes(mode, Block::from(bytes)));
        if records::over_limit(0) {
            // (after an error the tape stays in memory)
            if let Ok(Some(r)) = t.records.moved_to_file(mode).and_then(|f| f.map(|mut f| f.share()).transpose()) {
                return Tape::from_records(mode, r);
            }
        }
        t
    }

    /// The bytes of the file that gfortran would write for this tape.
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut out = Vec::with_capacity(self.records.file_size(self.mode));
        self.records.write_to(self.mode, &mut out).expect("writing to a Vec does not fail");
        out
    }

    pub fn from_file(path: impl AsRef<Path>, mode: Mode) -> std::io::Result<Tape> {
        let size = path.as_ref().metadata().map_or(0, |m| usize::try_from(m.len()).unwrap_or(usize::MAX));
        if size >= records::LEAST_IN_FILE && records::over_limit(size) {
            // (a copy: the file can change while the tape is used; after an
            // error the tape goes to memory)
            if let Ok(r) = FileTape::open(&path, mode).and_then(|mut f| f.copied()?.share()) {
                return Ok(Tape::from_records(mode, r));
            }
        }
        let (mut records, mut rest) = FileRest::open(path.as_ref(), mode)?;
        while let Some(f) = &mut rest {
            if !f.read_part(&mut records)? {
                rest = None;
            }
        }
        Ok(Tape::from_records(mode, records))
    }

    /// Write the tape's file, without making a copy of its bytes first.
    pub fn to_file(&self, path: impl AsRef<Path>) -> std::io::Result<()> {
        self.records.write_to(self.mode, &mut std::fs::File::create(path)?)
    }

    /// True when the file bytes of this tape, read back in its own mode,
    /// give the same records. Always true for a binary tape. A text record
    /// that holds a newline, or ends with a carriage return, reads back
    /// differently.
    fn reads_back_same(&self) -> bool {
        match self.mode {
            Mode::Binary => true,
            Mode::Text if self.records.is_in_file() => true,
            Mode::Text => self.records.iter().all(is_line),
        }
    }

    /// The records that a unit of the given mode reads from the file of this
    /// tape.
    fn read_as(&self, mode: Mode, same: bool) -> Records {
        if mode == self.mode && same {
            Arc::clone(&self.records)
        } else if let Some(r) = self.records.file_tape(mode).and_then(|mut f| f.share().ok()) {
            Arc::new(r)
        } else {
            Tape::from_vec(mode, self.to_bytes()).records
        }
    }
}

/// What the store knows about a name.
#[derive(Clone, Debug)]
enum Entry {
    Tape {
        tape: Tape,
        /// written in this run (by the close of a unit, or at the end)
        written: bool,
        /// deleted in this run before it was written: the file is deleted
        /// before it is written (it is not written through a link)
        replaced: bool,
        /// `tape.reads_back_same()`, computed once
        same: bool,
    },
    /// deleted in this run (an output tape is deleted before it is opened)
    Removed,
    /// given up in this run, to save memory: no later card of the deck names
    /// it, and the caller did not ask for it
    Freed,
}

/// The number at the end of a tape's name (21 for `tape21`).
fn unit_number(name: &str) -> Option<u32> {
    name[name.trim_end_matches(|c: char| c.is_ascii_digit()).len()..].parse().ok()
}

/// A function that gives the bytes of a file by name, or None if there is no
/// such file.
pub type Source = Box<dyn Fn(&str) -> Option<Vec<u8>> + Send + Sync>;

#[derive(Default)]
pub struct TapeStore {
    entries: BTreeMap<String, Entry>,
    source: Option<Source>,
    /// read the names that it does not hold from files
    from_files: bool,
}

impl TapeStore {
    /// A store with no tapes and no source.
    pub fn new() -> TapeStore {
        TapeStore::default()
    }

    /// A store for the tapes in the current directory: the units read and
    /// write them in their files, as in NJOY2016 (see `disk.rs`). The store
    /// holds only a tape whose file cannot be made, and one that is not a
    /// plain file.
    pub fn with_files() -> TapeStore {
        TapeStore { from_files: true, ..TapeStore::default() }
    }

    /// A store that asks `source` for a name that it does not hold.
    pub fn with_source(source: Source) -> TapeStore {
        TapeStore { source: Some(source), ..TapeStore::default() }
    }

    /// Give the run a tape (an input tape).
    pub fn insert(&mut self, name: &str, tape: Tape) {
        let same = tape.reads_back_same();
        self.entries.insert(name.to_string(), Entry::Tape { tape, written: false, replaced: false, same });
    }

    /// The records that a unit of the given mode reads when it opens `name`,
    /// or None if there is no such tape.
    pub fn read(&self, name: &str, mode: Mode) -> Option<Records> {
        match self.entries.get(name) {
            Some(Entry::Tape { tape, same, .. }) => Some(tape.read_as(mode, *same)),
            Some(Entry::Removed | Entry::Freed) => None,
            None if self.from_files => Tape::from_file(name, mode).ok().map(|t| t.records),
            None => {
                let src = self.source.as_ref()?;
                src(name).map(|b| Tape::from_vec(mode, b).records)
            }
        }
    }

    /// True if the units read and write this tape in its file, and not in
    /// memory: the store has nothing for the name.
    pub(crate) fn is_file(&self, name: &str) -> bool {
        self.from_files && !matches!(self.entries.get(name), Some(Entry::Tape { .. } | Entry::Removed))
    }

    /// True for a store of the tapes in the current directory
    /// ([`TapeStore::with_files`]).
    pub(crate) fn has_files(&self) -> bool {
        self.from_files
    }

    /// A unit made the file of this name: it is the tape now.
    pub(crate) fn made_file(&mut self, name: &str) {
        self.entries.remove(name);
    }

    /// Store the records of a unit (the unit is closed or the run ends).
    pub fn write(&mut self, name: &str, mode: Mode, mut records: Records) {
        // a unit's records keep room to grow; a stored tape needs none
        if let Some(r) = Arc::get_mut(&mut records) {
            r.shrink_to_fit();
        }
        let tape = Tape { mode, records };
        let same = tape.reads_back_same();
        let replaced = match self.entries.get(name) {
            Some(Entry::Removed) => true,
            Some(Entry::Tape { replaced, .. }) => *replaced,
            Some(Entry::Freed) | None => false,
        };
        self.entries.insert(name.to_string(), Entry::Tape { tape, written: true, replaced, same });
    }

    /// Delete a tape (as a file is deleted). No effect if there is none.
    pub fn remove(&mut self, name: &str) {
        self.entries.insert(name.to_string(), Entry::Removed);
    }

    /// Free the tapes that are not in `keep` and whose unit number is not in
    /// `named`.
    pub(crate) fn free(&mut self, keep: &[&str], named: &BTreeSet<u32>) {
        for (name, e) in self.entries.iter_mut() {
            let used = keep.contains(&name.as_str()) || unit_number(name).is_some_and(|n| named.contains(&n));
            if !used && matches!(e, Entry::Tape { .. }) {
                *e = Entry::Freed;
            }
        }
    }

    /// True if [`TapeStore::free`] freed this tape.
    pub(crate) fn is_freed(&self, name: &str) -> bool {
        matches!(self.entries.get(name), Some(Entry::Freed))
    }

    /// The tape of this name, if the store holds it.
    pub fn get(&self, name: &str) -> Option<&Tape> {
        match self.entries.get(name) {
            Some(Entry::Tape { tape, .. }) => Some(tape),
            _ => None,
        }
    }

    /// The changes of this run, in name order: `Some(tape)` for a tape that
    /// was written, `None` for a tape that was deleted and not written
    /// again.
    pub fn changes(&self) -> impl Iterator<Item = (&str, Option<&Tape>)> {
        self.changes_full().map(|(k, t, _)| (k, t))
    }

    /// As `changes`, with the `replaced` flag of each written tape.
    fn changes_full(&self) -> impl Iterator<Item = (&str, Option<&Tape>, bool)> {
        self.entries.iter().filter_map(|(k, e)| match e {
            Entry::Tape { tape, written: true, replaced, .. } => Some((k.as_str(), Some(tape), *replaced)),
            Entry::Tape { written: false, .. } | Entry::Freed => None,
            Entry::Removed => Some((k.as_str(), None, true)),
        })
    }

    /// Write the changes to files in `dir`: write the tapes that were
    /// written, and delete the files of the tapes that were deleted.
    pub fn write_changes_to(&self, dir: &Path) {
        for (name, t, replaced) in self.changes_full() {
            let p = dir.join(name);
            if replaced {
                let _ = std::fs::remove_file(&p);
            }
            match t {
                Some(t) => {
                    if let Err(e) = t.to_file(&p) {
                        eprintln!("cannot write {}: {}", p.display(), e);
                    }
                }
                None => {}
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bytes_round_trip() {
        let t = Tape::from_records(Mode::Binary, vec![vec![1, 2, 3], vec![], vec![9; 10]]);
        assert_eq!(Tape::from_bytes(Mode::Binary, &t.to_bytes()), t);
        let t = Tape::from_records(Mode::Text, vec![b"abc".to_vec(), b"".to_vec(), b" x ".to_vec()]);
        assert_eq!(t.to_bytes(), b"abc\n\n x \n");
        assert_eq!(Tape::from_bytes(Mode::Text, &t.to_bytes()), t);
    }

    #[test]
    fn text_lines_of_all_lengths() {
        // a plain split of the bytes gives the same records
        let mut bytes = Vec::new();
        for n in 0..150usize {
            bytes.extend((0..n).map(|k| b'a' + (k % 26) as u8));
            bytes.extend_from_slice(if n % 3 == 0 { b"\r\n" } else { b"\n" });
        }
        for last in [&b""[..], b"end", b"\r", b"\n", b"\r\r\n"] {
            let b = [&bytes[..], last].concat();
            let mut lines: Vec<&[u8]> = b.split(|&c| c == b'\n').collect();
            let tail = lines.pop().unwrap();
            let mut want: Vec<Vec<u8>> = lines.iter().map(|l| l.strip_suffix(b"\r").unwrap_or(l).to_vec()).collect();
            if !tail.is_empty() {
                want.push(tail.to_vec());
            }
            assert_eq!(Tape::from_bytes(Mode::Text, &b).records.to_vec(), want);
        }
    }

    #[test]
    fn short_binary_bytes_do_not_panic() {
        let good = Tape::from_records(Mode::Binary, vec![vec![7; 3]]).to_bytes();
        let mut b = good.clone();
        b.extend_from_slice(&[100, 0, 0, 0, 1, 2, 3]);
        assert_eq!(Tape::from_bytes(Mode::Binary, &b).records.len(), 1);
        assert_eq!(Tape::from_bytes(Mode::Binary, &b"\xff\xff\xff\x7fabc"[..]).records.len(), 0);
    }

    #[test]
    fn text_read_back_is_as_from_a_file() {
        let t = Tape::from_records(Mode::Text, vec![b"a\nb".to_vec(), b"c\r".to_vec()]);
        let mut s = TapeStore::new();
        s.write("tape20", Mode::Text, t.records.clone());
        let r = s.read("tape20", Mode::Text).unwrap();
        assert_eq!(r.to_vec(), Tape::from_bytes(Mode::Text, &t.to_bytes()).records.to_vec());
        assert_eq!(r.len(), 3);
    }

    #[test]
    fn other_mode_reads_the_file_bytes() {
        // a text record that is also a binary record of one byte
        let t = Tape::from_records(Mode::Text, vec![b"\x01\0\0\0A\x01\0\0".to_vec()]);
        let mut s = TapeStore::new();
        s.write("tape20", Mode::Text, t.records.clone());
        let r = s.read("tape20", Mode::Binary).unwrap();
        assert_eq!(r.to_vec(), vec![b"A".to_vec()]);
    }

    #[test]
    fn removed_hides_the_source() {
        let mut s = TapeStore::with_source(Box::new(|_| Some(b"x\n".to_vec())));
        assert!(s.read("tape20", Mode::Text).is_some());
        s.remove("tape20");
        assert!(s.read("tape20", Mode::Text).is_none());
        assert_eq!(s.changes().collect::<Vec<_>>(), vec![("tape20", None)]);
    }

    #[test]
    fn a_freed_tape_is_not_a_change() {
        let mut s = TapeStore::new();
        let t = Tape::from_records(Mode::Text, vec![b"x".to_vec()]);
        for n in ["tape2", "tape21", "tape22", "tape23"] {
            s.write(n, Mode::Text, t.records.clone());
        }
        s.free(&["tape23"], &BTreeSet::from([22]));
        assert_eq!(s.changes().map(|(n, _)| n).collect::<Vec<_>>(), ["tape22", "tape23"]);
        assert!(s.is_freed("tape2") && s.is_freed("tape21") && s.read("tape21", Mode::Text).is_none());
        // a later module can write it again
        s.remove("tape21");
        s.write("tape21", Mode::Text, t.records.clone());
        assert!(s.read("tape21", Mode::Text).is_some());
    }
}

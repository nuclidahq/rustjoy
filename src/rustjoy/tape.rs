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
//! it writes the tapes that changed to disk (see `main.rs`).
//!
//! The store behaves exactly as files on disk would: a unit that opens a
//! name gets the records that a file written at the last close would give
//! when read back, in the mode of the unit.

use std::collections::BTreeMap;
use std::path::Path;
use std::sync::Arc;

pub use crate::records::RecordBuf;
use crate::records::{Block, FileRest};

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
        Tape::from_records(mode, RecordBuf::from_file_bytes(mode, Block::from(bytes)))
    }

    /// The bytes of the file that gfortran would write for this tape.
    pub fn to_bytes(&self) -> Vec<u8> {
        let mut out = Vec::with_capacity(self.records.file_size(self.mode));
        self.records.write_to(self.mode, &mut out).expect("writing to a Vec does not fail");
        out
    }

    pub fn from_file(path: impl AsRef<Path>, mode: Mode) -> std::io::Result<Tape> {
        let (mut records, mut rest) = FileRest::open(path.as_ref(), mode, false)?;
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
            Mode::Text => !self.records.iter().any(|r| r.last() == Some(&b'\r') || r.contains(&b'\n')),
        }
    }

    /// The records that a unit of the given mode reads from the file of this
    /// tape.
    fn read_as(&self, mode: Mode, same: bool) -> Records {
        if mode == self.mode && same {
            Arc::clone(&self.records)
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
}

/// A function that gives the bytes of a file by name, or None if there is no
/// such file.
pub type Source = Box<dyn Fn(&str) -> Option<Vec<u8>> + Send + Sync>;

/// The device and the number of the file at this path, through links.
fn file_id(path: &Path) -> Option<(u64, u64)> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        std::fs::metadata(path).ok().map(|m| (m.dev(), m.ino()))
    }
    #[cfg(not(unix))]
    {
        let _ = path;
        None
    }
}

/// The tapes of one run, by file name.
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

    /// A store that reads a name that it does not hold from the file of that
    /// name in the current directory. Do not change such a file during the
    /// run: on Linux a binary tape is mapped, not copied.
    /// ([`TapeStore::write_changes_to`] takes care of the files that it
    /// writes.)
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
            Some(Entry::Removed) => None,
            None if self.from_files => Tape::from_file(name, mode).ok().map(|t| t.records),
            None => {
                let src = self.source.as_ref()?;
                src(name).map(|b| Tape::from_vec(mode, b).records)
            }
        }
    }

    /// [`TapeStore::read`] for a unit that reads its tape from the start: the
    /// first records, and the rest of the file if there is more to read.
    pub(crate) fn open(&self, name: &str, mode: Mode) -> Option<(Records, Option<FileRest>)> {
        if self.from_files && !self.entries.contains_key(name) {
            return FileRest::open(Path::new(name), mode, true).ok().map(|(r, rest)| (Arc::new(r), rest));
        }
        self.read(name, mode).map(|r| (r, None))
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
            None => false,
        };
        self.entries.insert(name.to_string(), Entry::Tape { tape, written: true, replaced, same });
    }

    /// Delete a tape (as a file is deleted). No effect if there is none.
    pub fn remove(&mut self, name: &str) {
        self.entries.insert(name.to_string(), Entry::Removed);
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
            Entry::Tape { written: false, .. } => None,
            Entry::Removed => Some((k.as_str(), None, true)),
        })
    }

    /// Write the changes to files in `dir`: write the tapes that were
    /// written, and delete the files of the tapes that were deleted.
    pub fn write_changes_to(&self, dir: &Path) {
        // the records of a file that is written now must not come from it
        let ids: Vec<_> = self.changes_full().filter_map(|(name, _, _)| file_id(&dir.join(name))).collect();
        let copies: BTreeMap<&str, Tape> = self
            .changes_full()
            .filter_map(|(name, t, _)| t.map(|t| (name, t)))
            .filter(|(_, t)| t.records.mapped_files().any(|f| ids.contains(&f)))
            .map(|(name, t)| (name, Tape::from_records(t.mode, t.records.copied())))
            .collect();
        for (name, t, replaced) in self.changes_full() {
            let p = dir.join(name);
            if replaced {
                let _ = std::fs::remove_file(&p);
            }
            match copies.get(name).or(t) {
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

    /// The files of a run can be the ones that its input tapes come from.
    #[test]
    #[cfg(unix)]
    fn a_tape_is_written_over_an_input_file() {
        let dir = std::env::temp_dir().join(format!("rustjoy-tapes-{}", std::process::id()));
        std::fs::create_dir(&dir).unwrap();
        let a = Tape::from_records(Mode::Binary, (0..3000).map(|i| vec![i as u8; 1000]).collect::<Vec<_>>());
        let small = Tape::from_records(Mode::Binary, vec![vec![1u8; 9]]);
        let path = |n: &str| dir.join(n).to_str().unwrap().to_string();
        a.to_file(path("a")).unwrap();
        std::os::unix::fs::symlink("a", path("link")).unwrap();
        let mut store = TapeStore::with_files();
        let (mut records, mut rest) = store.open(&path("a"), Mode::Binary).unwrap();
        while rest.as_mut().is_some_and(|f| f.read_part(Arc::make_mut(&mut records)).unwrap()) {}
        assert!(records == a.records);
        // "link" shortens the file "a" while two other tapes use its records
        store.write(&path("b"), Mode::Binary, Arc::clone(&records));
        store.write(&path("link"), Mode::Binary, Arc::clone(&small.records));
        store.write(&path("z"), Mode::Binary, records);
        store.write_changes_to(Path::new(""));
        assert!(Tape::from_file(path("a"), Mode::Binary).unwrap().records == small.records);
        for n in ["b", "z"] {
            assert!(Tape::from_file(path(n), Mode::Binary).unwrap().records == a.records);
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }
}

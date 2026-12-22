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

/// Records one after another in one buffer, with where each ends.
///
/// A tape holds millions of records of 80 bytes or so. One allocation for
/// all of them costs 8 bytes more per record (its end); a `Vec` per record
/// cost its 24-byte header, the allocator's own header and its rounding,
/// about half again the bytes of the record, and an allocation for every
/// record written or read.
#[derive(Clone, Default, PartialEq, Eq)]
pub struct RecordBuf {
    data: Vec<u8>,
    ends: Vec<usize>,
}

impl RecordBuf {
    pub fn new() -> RecordBuf {
        RecordBuf::default()
    }

    /// The number of records.
    pub fn len(&self) -> usize {
        self.ends.len()
    }

    pub fn is_empty(&self) -> bool {
        self.ends.is_empty()
    }

    fn start(&self, i: usize) -> usize {
        if i == 0 {
            0
        } else {
            self.ends[i - 1]
        }
    }

    /// Record `i` (from 0).
    pub fn get(&self, i: usize) -> Option<&[u8]> {
        (i < self.len()).then(|| &self.data[self.start(i)..self.ends[i]])
    }

    pub fn first(&self) -> Option<&[u8]> {
        self.get(0)
    }

    /// The records in order.
    pub fn iter(&self) -> impl DoubleEndedIterator<Item = &[u8]> + ExactSizeIterator + Clone + '_ {
        (0..self.len()).map(move |i| &self.data[self.start(i)..self.ends[i]])
    }

    /// Add a record at the end.
    pub fn push(&mut self, record: &[u8]) {
        self.make_room(record.len());
        self.data.extend_from_slice(record);
        self.ends.push(self.data.len());
    }

    /// Add a record of reals at the end.
    pub fn push_reals(&mut self, v: &[f64]) {
        self.make_room(8 * v.len());
        self.data.extend(v.iter().flat_map(|x| x.to_le_bytes()));
        self.ends.push(self.data.len());
    }

    fn make_room(&mut self, len: usize) {
        let need = self.data.len() + len;
        if need > self.data.capacity() {
            // grow by a quarter, not double: a tape is written once, and
            // doubling would leave up to its size again unused
            let more = (self.data.capacity() / 4).max(len).max(4096);
            self.data.reserve_exact(more);
        }
    }

    /// Keep the first `n` records.
    pub fn truncate(&mut self, n: usize) {
        if n < self.len() {
            self.data.truncate(self.start(n));
            self.ends.truncate(n);
        }
    }

    /// Give back the memory that the records do not use.
    pub fn shrink_to_fit(&mut self) {
        self.data.shrink_to_fit();
        self.ends.shrink_to_fit();
    }

    /// The records, each as its own `Vec`.
    pub fn to_vec(&self) -> Vec<Vec<u8>> {
        self.iter().map(<[u8]>::to_vec).collect()
    }
}

impl std::ops::Index<usize> for RecordBuf {
    type Output = [u8];
    fn index(&self, i: usize) -> &[u8] {
        match self.get(i) {
            Some(r) => r,
            None => panic!("record {} of {}", i, self.len()),
        }
    }
}

impl<R: AsRef<[u8]>> FromIterator<R> for RecordBuf {
    fn from_iter<I: IntoIterator<Item = R>>(records: I) -> RecordBuf {
        let records = records.into_iter();
        let mut b = RecordBuf::new();
        b.ends.reserve(records.size_hint().0);
        for r in records {
            b.push(r.as_ref());
        }
        b.shrink_to_fit();
        b
    }
}

impl From<Vec<Vec<u8>>> for RecordBuf {
    fn from(records: Vec<Vec<u8>>) -> RecordBuf {
        records.iter().collect()
    }
}

impl std::fmt::Debug for RecordBuf {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_list().entries(self.iter()).finish()
    }
}

/// One tape: its mode and its records.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Tape {
    pub mode: Mode,
    pub records: Records,
}

impl Tape {
    /// An empty tape.
    pub fn new(mode: Mode) -> Tape {
        Tape { mode, records: Arc::new(RecordBuf::new()) }
    }

    pub fn from_records(mode: Mode, records: impl Into<RecordBuf>) -> Tape {
        Tape { mode, records: Arc::new(records.into()) }
    }

    /// The records of a file's bytes, read in the given mode, as gfortran
    /// reads them.
    pub fn from_bytes(mode: Mode, bytes: &[u8]) -> Tape {
        let mut recs = RecordBuf::new();
        // a text record is a line of the file less its newline, a binary
        // record the file less its length markers: their bytes are at most
        // the file's
        recs.data.reserve_exact(bytes.len());
        match mode {
            Mode::Text => {
                let mut start = 0;
                for (i, b) in bytes.iter().enumerate() {
                    if *b == b'\n' {
                        // libgfortran treats CR-LF as a record terminator
                        let end = if i > start && bytes[i - 1] == b'\r' { i - 1 } else { i };
                        recs.push(&bytes[start..end]);
                        start = i + 1;
                    }
                }
                if start < bytes.len() {
                    recs.push(&bytes[start..]);
                }
            }
            Mode::Binary => {
                let mut off = 0;
                while off + 4 <= bytes.len() {
                    let n = i32::from_le_bytes(bytes[off..off + 4].try_into().unwrap());
                    let n = n.unsigned_abs() as usize;
                    // a record that goes past the end of the bytes (a
                    // damaged or short file) is left out, with all that
                    // follows it: a read there finds the end of the file
                    if n > bytes.len() - off - 4 {
                        break;
                    }
                    recs.push(&bytes[off + 4..off + 4 + n]);
                    off += 8 + n;
                }
            }
        }
        recs.shrink_to_fit();
        Tape::from_records(mode, recs)
    }

    /// The bytes of the file that gfortran would write for this tape.
    pub fn to_bytes(&self) -> Vec<u8> {
        let per_record = if self.mode == Mode::Text { 1 } else { 8 };
        let mut out = Vec::with_capacity(self.records.data.len() + per_record * self.records.len());
        self.write_to(&mut out).expect("writing to a Vec does not fail");
        out
    }

    /// Write the bytes of [`Tape::to_bytes`] to `w`, a record at a time.
    fn write_to(&self, w: &mut impl std::io::Write) -> std::io::Result<()> {
        for r in self.records.iter() {
            match self.mode {
                Mode::Text => {
                    w.write_all(r)?;
                    w.write_all(b"\n")?;
                }
                Mode::Binary => {
                    let n = (r.len() as i32).to_le_bytes();
                    w.write_all(&n)?;
                    w.write_all(r)?;
                    w.write_all(&n)?;
                }
            }
        }
        Ok(())
    }

    pub fn from_file(path: impl AsRef<Path>, mode: Mode) -> std::io::Result<Tape> {
        Ok(Tape::from_bytes(mode, &std::fs::read(path)?))
    }

    /// Write the tape's file, without making a copy of its bytes first.
    pub fn to_file(&self, path: impl AsRef<Path>) -> std::io::Result<()> {
        let mut w = std::io::BufWriter::with_capacity(1 << 20, std::fs::File::create(path)?);
        self.write_to(&mut w)?;
        std::io::Write::flush(&mut w)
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
            Tape::from_bytes(mode, &self.to_bytes()).records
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

/// The tapes of one run, by file name.
#[derive(Default)]
pub struct TapeStore {
    entries: BTreeMap<String, Entry>,
    source: Option<Source>,
}

impl TapeStore {
    /// A store with no tapes and no source.
    pub fn new() -> TapeStore {
        TapeStore::default()
    }

    /// A store that asks `source` for a name that it does not hold.
    pub fn with_source(source: Source) -> TapeStore {
        TapeStore { entries: BTreeMap::new(), source: Some(source) }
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
            None => {
                let src = self.source.as_ref()?;
                src(name).map(|b| Tape::from_bytes(mode, &b).records)
            }
        }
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
    fn record_buf_truncate_and_growth() {
        // records of 0 to 89 bytes, 9000 bytes in all: past the first 4096
        let rec = |i: usize| vec![i as u8; i % 90];
        let mut b = RecordBuf::new();
        for i in 0..200 {
            b.push(&rec(i));
        }
        assert_eq!(b.len(), 200);
        assert!(b.iter().enumerate().all(|(i, r)| r == rec(i).as_slice()));
        // grown by a quarter at a time, not doubled
        assert!(b.data.capacity() <= b.data.len() + (b.data.len() / 4).max(4096));
        b.truncate(100);
        assert_eq!(b.len(), 100);
        assert_eq!(b.data.len(), (0..100).map(|i| i % 90).sum::<usize>());
        assert_eq!(&b[99], rec(99).as_slice());
        b.push(b"next");
        assert_eq!((b.len(), &b[100]), (101, &b"next"[..]));
        b.truncate(0);
        assert!(b.is_empty() && b.data.is_empty() && b.get(0).is_none());
    }

    #[test]
    fn bytes_round_trip() {
        let t = Tape::from_records(Mode::Binary, vec![vec![1, 2, 3], vec![], vec![9; 10]]);
        assert_eq!(Tape::from_bytes(Mode::Binary, &t.to_bytes()), t);
        let t = Tape::from_records(Mode::Text, vec![b"abc".to_vec(), b"".to_vec(), b" x ".to_vec()]);
        assert_eq!(t.to_bytes(), b"abc\n\n x \n");
        assert_eq!(Tape::from_bytes(Mode::Text, &t.to_bytes()), t);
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
}

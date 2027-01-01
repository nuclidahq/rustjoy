//! The records of a tape in memory.
//!
//! A [`RecordBuf`] keeps the records in the layout of the tape's file (each
//! text record with its newline, each binary record between its two length
//! markers), in large blocks that do not move. So to read a file is one read
//! for each block, and to write it is about one write for each block. A
//! record that a module copies from one tape to another is not copied in
//! memory: the two tapes share the block. For a run that mostly copies tapes,
//! that is most of the time.

use std::alloc::{alloc, dealloc, handle_alloc_error, realloc, Layout};
use std::fs::File;
use std::io::Write;
use std::ops::{Deref, DerefMut};
use std::path::Path;
use std::ptr::NonNull;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
use std::sync::{Arc, OnceLock};

use crate::disk::FileTape;
use crate::tape::Mode;

/// The memory of all the blocks of the process, and the limit for it (see
/// [`crate::tape::set_max_memory`]).
static USED: AtomicUsize = AtomicUsize::new(0);
static LIMIT: AtomicUsize = AtomicUsize::new(crate::tape::DEFAULT_MAX_MEMORY);
const NO_LIMIT: usize = usize::MAX;

pub(crate) fn set_limit(bytes: Option<usize>) {
    LIMIT.store(bytes.map_or(NO_LIMIT, |n| n.min(NO_LIMIT - 1)), Relaxed);
}

pub(crate) fn limit() -> Option<usize> {
    Some(LIMIT.load(Relaxed)).filter(|&n| n != NO_LIMIT)
}

/// True if the tapes in memory, with `more` bytes, are over the limit.
#[inline]
pub(crate) fn over_limit(more: usize) -> bool {
    let limit = LIMIT.load(Relaxed);
    limit != NO_LIMIT && USED.load(Relaxed).saturating_add(more) > limit
}

/// The least size of a tape that goes to a hidden file.
pub(crate) const LEAST_IN_FILE: usize = 128 << 10;

/// Records one after another in blocks of memory, with where each ends.
///
/// A tape holds millions of records of 80 bytes or so. One allocation for
/// many of them costs 8 bytes more per record (its end); a `Vec` per record
/// cost its 24-byte header, the allocator's own header and its rounding,
/// about half again the bytes of the record, and an allocation for every
/// record written or read.
///
/// New records go in a block of the tape's own. The first grows up to
/// [`FIRST_BLOCK`]; after that a new block is added.
#[derive(Clone)]
pub struct RecordBuf {
    /// the file layout of the records in the blocks
    mode: Mode,
    /// the memory; other tapes can use the same blocks, and a block that
    /// others use is not changed
    blocks: Vec<Arc<Block>>,
    /// the bytes of the tape's file, in order
    runs: Vec<Run>,
    /// where the bytes of each record end: the number of its run and the
    /// place in the block
    ends: Vec<End>,
    /// the number of the block that takes new records
    own: Option<usize>,
    /// the records are in a hidden file, and the fields before this one (but
    /// for the mode) are not used
    file: Option<Arc<InFile>>,
}

/// Records in a hidden file.
struct InFile {
    file: Arc<File>,
    size: u64,
    records: usize,
    /// the same records in memory, for a caller that needs them there
    memory: OnceLock<RecordBuf>,
}

/// The records of a tape one at a time, also when they are in a hidden file:
/// then only a small part of them is in memory.
pub(crate) enum Cursor<'a> {
    Memory(&'a RecordBuf, usize),
    File(Box<FileTape>, usize),
}

impl Cursor<'_> {
    pub(crate) fn next(&mut self) -> Option<&[u8]> {
        let (r, i) = match self {
            Cursor::Memory(r, i) => (r.get(*i), i),
            Cursor::File(f, i) => (f.get(*i).unwrap_or_else(|e| hidden_file_error(e)), i),
        };
        *i += r.is_some() as usize;
        r
    }
}

fn hidden_file_error(e: std::io::Error) -> ! {
    panic!("cannot read a tape in a temporary file: {e}")
}

/// Records of the tape that are one after another in one block.
#[derive(Clone, Copy)]
struct Run {
    block: usize,
    start: usize,
    end: usize,
}

/// The first block of a tape's own grows up to this size.
const FIRST_BLOCK: usize = 512 << 10;
/// The least size of the other blocks. Memory that is not used yet costs
/// nothing.
const NEXT_BLOCK: usize = 8 << 20;
/// The size of the first block of a file that is read: some modules need
/// only its first lines.
const FIRST_PART: usize = 32 << 10;
/// The size of the other blocks for a file that is read.
const FILE_BLOCK: usize = LARGE;
/// A record is shared if it has this many bytes, or if it comes after the
/// record that was shared last; and a tape has at most this many runs before
/// it copies all.
const SHARED_BYTES: usize = 1024;
const SHARED_RUNS: usize = 4096;

/// The bytes before and after a record in the file.
fn around(mode: Mode) -> (usize, usize) {
    match mode {
        Mode::Text => (0, 1),
        Mode::Binary => (4, 4),
    }
}

/// A run number (16 bits) and a place in its block (48 bits).
#[derive(Clone, Copy)]
struct End(u64);

impl End {
    fn new(run: usize, at: usize) -> End {
        assert!(run < 1 << 16 && (at as u64) < 1 << 48, "a tape is too large");
        End((run as u64) << 48 | at as u64)
    }
    fn run(self) -> usize {
        (self.0 >> 48) as usize
    }
    fn at(self) -> usize {
        (self.0 & ((1 << 48) - 1)) as usize
    }
}

impl RecordBuf {
    /// No records (kept in the layout of a text file).
    pub fn new() -> RecordBuf {
        RecordBuf::for_mode(Mode::Text)
    }

    /// No records, to be kept in the layout of a file of this mode. Any tape
    /// can hold them; a tape of this mode is written faster.
    pub fn for_mode(mode: Mode) -> RecordBuf {
        RecordBuf { mode, blocks: Vec::new(), runs: Vec::new(), ends: Vec::new(), own: None, file: None }
    }

    /// Records in a hidden file of `size` bytes, which does not change.
    pub(crate) fn in_file(mode: Mode, file: Arc<File>, size: u64, records: usize) -> RecordBuf {
        let mut r = RecordBuf::for_mode(mode);
        r.file = Some(Arc::new(InFile { file, size, records, memory: OnceLock::new() }));
        r
    }

    /// The tape in the hidden file, read in the given mode, if there is one.
    pub(crate) fn file_tape(&self, mode: Mode) -> Option<FileTape> {
        self.file.as_ref().map(|f| FileTape::shared(mode, &f.file, f.size))
    }

    pub(crate) fn is_in_file(&self) -> bool {
        self.file.is_some()
    }

    /// The records one at a time.
    pub(crate) fn cursor(&self) -> Cursor<'_> {
        match self.file_tape(self.mode) {
            Some(f) => Cursor::File(Box::new(f), 0),
            None => Cursor::Memory(self, 0),
        }
    }

    /// These records in memory: a caller has the bytes of a record for as
    /// long as it has the tape, so those of a hidden file are all read.
    #[inline]
    fn memory(&self) -> &RecordBuf {
        match &self.file {
            None => self,
            Some(f) => f.memory.get_or_init(|| {
                let mut r = RecordBuf::for_mode(self.mode);
                let mut from = self.cursor();
                while let Some(b) = from.next() {
                    r.push(b);
                }
                r
            }),
        }
    }

    /// Before a change: the records are in memory, and are these only.
    #[inline]
    fn to_memory(&mut self) {
        if self.file.is_some() {
            *self = self.memory().clone();
        }
    }

    /// The same records in a hidden file. None if they are few, or in a file
    /// already. An error if they must stay in memory: there can be no file, or
    /// it would not give the same records.
    pub(crate) fn moved_to_file(&self, mode: Mode) -> std::io::Result<Option<FileTape>> {
        if self.file.is_some() || self.bytes() < LEAST_IN_FILE {
            return Ok(None);
        }
        let mut f = FileTape::hidden(mode)?;
        for r in self.iter() {
            f.add_record(r)?;
        }
        Ok(Some(f))
    }

    /// The records of a file's bytes, read in the given mode, as gfortran
    /// reads them. They stay in the same memory.
    pub(crate) fn from_file_bytes(mode: Mode, bytes: Block) -> RecordBuf {
        let mut r = RecordBuf::for_mode(mode);
        r.add_file_bytes(bytes, true);
        r.ends.shrink_to_fit();
        r
    }

    /// Add the records of a part of a file, which starts with a record.
    /// Nothing moves unless a line ends with CR-LF. `last`: the file ends
    /// here; if not, the bytes after the last whole record are given back.
    fn add_file_bytes(&mut self, mut b: Block, last: bool) -> Vec<u8> {
        let len = b.len();
        let run = self.runs.len();
        // where the next record comes from, and where it goes
        let (mut from, mut to) = (0, 0);
        match self.mode {
            Mode::Text => {
                self.ends.reserve(len / 80);
                let mut newlines = Newlines::default();
                while from < len {
                    let n = newlines.next(&b);
                    if n.is_none() && !last {
                        break;
                    }
                    let i = n.unwrap_or(len);
                    // libgfortran treats CR-LF as a record terminator
                    let cr = n.is_some() && i > from && b[i - 1] == b'\r';
                    let end = if cr { i - 1 } else { i };
                    if to != from {
                        b.copy_within(from..end, to);
                    }
                    to += end - from;
                    self.ends.push(End::new(run, to));
                    if to == b.len() {
                        // the last line has no newline
                        b.reserve_exact(1);
                        b.extend(b"\n");
                    }
                    b[to] = b'\n';
                    to += 1;
                    from = i + 1;
                }
            }
            Mode::Binary => {
                while from + 4 <= len {
                    let n = i32::from_le_bytes(b[from..from + 4].try_into().unwrap());
                    let n = n.unsigned_abs() as usize;
                    let end = from + 4 + n;
                    if end + 4 > len {
                        // a record that goes past the end of the bytes (a
                        // damaged or short file) is left out, with all that
                        // follows it: a read there finds the end of the file
                        if !last || end > len {
                            break;
                        }
                        // no room for the last marker (the file ends there)
                        b.reserve_exact(4);
                        b.extend(&[0; 4]);
                    }
                    let marker = (n as i32).to_le_bytes();
                    b[from..from + 4].copy_from_slice(&marker);
                    b[end..end + 4].copy_from_slice(&marker);
                    self.ends.push(End::new(run, end));
                    from = end + 4;
                }
                to = from;
            }
        }
        let rest = if last { Vec::new() } else { b[from..].to_vec() };
        if to > 0 {
            b.truncate(to);
            self.runs.push(Run { block: self.blocks.len(), start: 0, end: to });
            self.blocks.push(Arc::new(b));
        }
        rest
    }

    /// The number of records.
    pub fn len(&self) -> usize {
        self.file.as_ref().map_or(self.ends.len(), |f| f.records)
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The run of record `i`, which exists, and where the bytes of the
    /// record are in the run's block.
    fn place(&self, i: usize) -> (Run, std::ops::Range<usize>) {
        let (before, after) = around(self.mode);
        let end = self.ends[i];
        let run = self.runs[end.run()];
        let start = match i.checked_sub(1).map(|j| self.ends[j]) {
            Some(e) if e.run() == end.run() => e.at() + after,
            _ => run.start,
        };
        (run, start + before..end.at())
    }

    fn record(&self, i: usize) -> &[u8] {
        let (run, bytes) = self.place(i);
        &self.blocks[run.block][bytes]
    }

    /// Record `i` (from 0).
    pub fn get(&self, i: usize) -> Option<&[u8]> {
        let r = self.memory();
        (i < r.ends.len()).then(|| r.record(i))
    }

    pub fn first(&self) -> Option<&[u8]> {
        self.get(0)
    }

    /// The records in order.
    pub fn iter(&self) -> impl DoubleEndedIterator<Item = &[u8]> + ExactSizeIterator + Clone + '_ {
        let r = self.memory();
        (0..r.ends.len()).map(move |i| r.record(i))
    }

    /// Add a record at the end.
    pub fn push(&mut self, record: &[u8]) {
        self.push_with(record.len(), |b| b.extend(record));
    }

    /// Add a record at the end: the bytes `head`, then reals.
    pub fn push_reals(&mut self, head: &[u8], v: &[f64]) {
        self.push_with(head.len() + 8 * v.len(), |b| {
            b.extend(head);
            crate::fio::real_bytes(v, |part| b.extend(part));
        });
    }

    /// Add record `i` of another tape at the end.
    pub(crate) fn push_from(&mut self, from: &RecordBuf, i: usize) {
        self.to_memory();
        let from = from.memory();
        let (before, after) = around(self.mode);
        let (run, bytes) = from.place(i);
        let block = &from.blocks[run.block];
        if self.mode == from.mode {
            // the record with what the file has around it
            let (start, end) = (bytes.start - before, bytes.end + after);
            let next = self.runs.last().is_some_and(|r| r.end == start && Arc::ptr_eq(&self.blocks[r.block], block));
            if next || (end - start >= SHARED_BYTES && self.runs.len() < SHARED_RUNS) {
                if next {
                    self.runs.last_mut().unwrap().end = end;
                } else {
                    let known = self.blocks.iter().rposition(|b| Arc::ptr_eq(b, block));
                    let block = known.unwrap_or_else(|| {
                        self.blocks.push(Arc::clone(block));
                        self.blocks.len() - 1
                    });
                    self.runs.push(Run { block, start, end });
                }
                self.ends.push(End::new(self.runs.len() - 1, bytes.end));
                return;
            }
        }
        self.push(&block[bytes]);
    }

    /// Add a record of `len` bytes, which `put` adds to the block.
    fn push_with(&mut self, len: usize, put: impl FnOnce(&mut Block)) {
        self.to_memory();
        let (before, after) = around(self.mode);
        let marker = (len as i32).to_le_bytes();
        let text = self.mode == Mode::Text;
        let (k, b) = self.block_for(before + len + after);
        let start = b.len();
        b.extend(&marker[..before]);
        put(b);
        let at = b.len();
        b.extend(if text { b"\n" } else { &marker });
        let end = b.len();
        match self.runs.last_mut() {
            Some(r) if r.block == k && r.end == start => r.end = end,
            _ => self.runs.push(Run { block: k, start, end }),
        }
        self.ends.push(End::new(self.runs.len() - 1, at));
    }

    /// The block for `len` more bytes, with room for them, and its number.
    fn block_for(&mut self, len: usize) -> (usize, &mut Block) {
        let mut size = 4096;
        if let Some(k) = self.own {
            let mut change = None;
            // (a block that another tape uses now is not changed)
            if let Some(b) = Arc::get_mut(&mut self.blocks[k]) {
                if len <= b.capacity() - b.len() {
                    change = Some(0);
                } else if b.is_empty() || b.len() + len <= FIRST_BLOCK {
                    // grow by a quarter, not double: a tape is written once,
                    // and doubling would leave up to its size again unused
                    change = Some((b.capacity() / 4).max(len).max(4096));
                }
            }
            if let Some(more) = change {
                let b = Arc::get_mut(&mut self.blocks[k]).unwrap();
                if more > 0 {
                    b.reserve_exact(more);
                }
                return (k, b);
            }
            if self.blocks[k].len() + len > FIRST_BLOCK {
                size = (self.bytes() / 4).max(NEXT_BLOCK);
                // (the room in a block counts for the limit)
                if over_limit(size) {
                    size = FIRST_BLOCK;
                }
            }
        }
        self.blocks.push(Arc::new(Block::with_capacity(size.max(len))));
        let k = self.blocks.len() - 1;
        self.own = Some(k);
        (k, Arc::get_mut(&mut self.blocks[k]).unwrap())
    }

    /// Keep the first `n` records.
    pub fn truncate(&mut self, n: usize) {
        if n >= self.len() {
            return;
        }
        self.to_memory();
        self.ends.truncate(n);
        let after = around(self.mode).1;
        self.runs.truncate(self.ends.last().map_or(0, |e| e.run() + 1));
        if let (Some(r), Some(e)) = (self.runs.last_mut(), self.ends.last()) {
            r.end = e.at() + after;
        }
        // The block for new records stays (a scratch tape is written again
        // and again), as long as no other tape uses it. The bytes in it that
        // are not used any more are the ones after its last run.
        let used = self.runs.iter().map(|r| r.block + 1).max().unwrap_or(0);
        let own = self.own.take().map(|k| (k, Arc::clone(&self.blocks[k])));
        self.blocks.truncate(used);
        if let Some((k, b)) = own {
            let len = self.runs.iter().rev().find(|r| r.block == k).map_or(0, |r| r.end);
            let k = if k < used {
                k
            } else {
                self.blocks.push(Arc::clone(&b));
                used
            };
            drop(b);
            if let Some(b) = Arc::get_mut(&mut self.blocks[k]) {
                b.truncate(len);
                self.own = Some(k);
            } else if k == used {
                self.blocks.pop();
            }
        }
    }

    /// The bytes of the tape's file, if it has the mode of these records.
    fn bytes(&self) -> usize {
        if let Some(f) = &self.file {
            return f.size as usize;
        }
        self.runs.iter().map(|r| r.end - r.start).sum()
    }

    /// Give back the memory that the records do not use, if it is much.
    pub fn shrink_to_fit(&mut self) {
        if self.file.is_some() {
            return;
        }
        self.truncate_blocks();
        let kept: usize = self.blocks.iter().map(|b| b.len()).sum();
        if kept > 2 * self.bytes() + (LARGE >> 1) {
            // a small part of large blocks: a copy, and not the blocks
            *self = self.copied();
        }
        if let Some(b) = self.own.and_then(|k| Arc::get_mut(&mut self.blocks[k])) {
            b.shrink();
        }
        self.ends.shrink_to_fit();
    }

    /// These records in memory that nothing else uses.
    fn copied(&self) -> RecordBuf {
        let mut b = RecordBuf::for_mode(self.mode);
        for r in self.iter() {
            b.push(r);
        }
        b
    }

    /// Drop the blocks at the end that no run uses.
    fn truncate_blocks(&mut self) {
        let used = self.runs.iter().map(|r| r.block + 1).max().unwrap_or(0);
        self.blocks.truncate(used);
        self.own = self.own.filter(|&k| k < used);
    }

    /// The records, each as its own `Vec`.
    pub fn to_vec(&self) -> Vec<Vec<u8>> {
        self.iter().map(<[u8]>::to_vec).collect()
    }

    /// The number of bytes in a file of this mode. (For a hidden file that
    /// does not end with a whole record, it can be some bytes less.)
    pub(crate) fn file_size(&self, mode: Mode) -> usize {
        if mode == self.mode {
            return self.bytes();
        }
        let (kept, wanted) = (around(self.mode), around(mode));
        self.bytes().saturating_sub(self.len() * (kept.0 + kept.1)) + self.len() * (wanted.0 + wanted.1)
    }

    /// Write the bytes that gfortran would write in a file of this mode.
    pub(crate) fn write_to(&self, mode: Mode, w: &mut impl Write) -> std::io::Result<()> {
        // (a long run is written from its block)
        let mut w = std::io::BufWriter::with_capacity(1 << 16, w);
        if let Some(mut f) = self.file_tape(self.mode).filter(|_| mode == self.mode) {
            f.copy_to(&mut w)?;
            return w.flush();
        }
        if mode == self.mode {
            for r in &self.runs {
                w.write_all(&self.blocks[r.block][r.start..r.end])?;
            }
            return w.flush();
        }
        let mut from = self.cursor();
        while let Some(r) = from.next() {
            let n = (r.len() as i32).to_le_bytes();
            let (before, after): (&[u8], &[u8]) = match mode {
                Mode::Text => (b"", b"\n"),
                Mode::Binary => (&n, &n),
            };
            w.write_all(before)?;
            w.write_all(r)?;
            w.write_all(after)?;
        }
        w.flush()
    }
}

/// The rest of a file that is read a part at a time, when a run needs it: a
/// module often reads only the start of a tape, and memory that was filled a
/// moment ago is fast.
pub struct FileRest {
    file: File,
    /// bytes read from the file that are the start of the next record
    start: Vec<u8>,
    /// the bytes left in the file by its size
    left: u64,
    /// the number of parts that were read: the first ones are smaller
    parts: usize,
}

impl FileRest {
    /// Open a file and read its first records. The rest is None if that is
    /// the whole file.
    pub(crate) fn open(path: &Path, mode: Mode) -> std::io::Result<(RecordBuf, Option<FileRest>)> {
        let file = File::open(path)?;
        let left = file.metadata().map_or(0, |m| m.len());
        let mut records = RecordBuf::for_mode(mode);
        let mut rest = FileRest { file, start: Vec::new(), left, parts: 0 };
        let more = rest.read_part(&mut records)?;
        Ok((records, more.then_some(rest)))
    }

    /// Read the next part of the file (at least one record, if there is one)
    /// and add its records. False at the end of the file.
    pub(crate) fn read_part(&mut self, records: &mut RecordBuf) -> std::io::Result<bool> {
        // one more than the size: the read that finds the end needs room
        let left = usize::try_from(self.left).unwrap_or(usize::MAX).saturating_add(self.start.len() + 1);
        let part = match self.parts {
            0 => FIRST_PART,
            1 => 4 * FIRST_PART,
            _ => FILE_BLOCK,
        };
        self.parts += 1;
        let mut size = left.clamp(4096, part);
        loop {
            let mut b = Block::with_capacity(size.max(2 * self.start.len()));
            b.extend(&self.start);
            let end = loop {
                if b.len() == b.capacity() {
                    break false;
                }
                match b.read_more(&mut self.file) {
                    Ok(0) => break true,
                    Ok(n) => self.left = self.left.saturating_sub(n as u64),
                    Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
                    Err(e) => return Err(e),
                }
            };
            let before = records.len();
            self.start = records.add_file_bytes(b, end);
            if end || records.len() > before {
                return Ok(!end);
            }
            // a record that is larger than the block
            size = FILE_BLOCK;
        }
    }
}

impl Default for RecordBuf {
    fn default() -> RecordBuf {
        RecordBuf::new()
    }
}

impl PartialEq for RecordBuf {
    fn eq(&self, o: &RecordBuf) -> bool {
        if self.file.is_none() && o.file.is_none() {
            return self.len() == o.len() && self.iter().eq(o.iter());
        }
        if self.len() != o.len() {
            return false;
        }
        let (mut a, mut b) = (self.cursor(), o.cursor());
        (0..self.len()).all(|_| a.next() == b.next())
    }
}

impl Eq for RecordBuf {}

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
        let mut b = RecordBuf::new();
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

/// Gives the places of the newlines in some bytes, in order.
#[derive(Default)]
struct Newlines {
    /// the bytes before this place are done
    at: usize,
    /// the newlines in the 64 bytes before `at` that are still to come, one
    /// bit for each byte
    left: u64,
}

impl Newlines {
    /// The next newline. The bytes after the last one that this gave must be
    /// the same in each call.
    #[inline]
    fn next(&mut self, bytes: &[u8]) -> Option<usize> {
        while self.left == 0 {
            if let Some(b) = bytes.get(self.at..self.at + 64) {
                self.left = newline_bits(b.try_into().unwrap());
            } else {
                let rest = bytes.get(self.at..).filter(|b| !b.is_empty())?;
                let mut b = [0; 64];
                b[..rest.len()].copy_from_slice(rest);
                self.left = newline_bits(&b);
            }
            self.at += 64;
        }
        let i = self.at - 64 + self.left.trailing_zeros() as usize;
        self.left &= self.left - 1;
        Some(i)
    }
}

/// The place of the first newline.
#[inline]
pub(crate) fn newline_at(bytes: &[u8]) -> Option<usize> {
    Newlines::default().next(bytes)
}

/// A bit for each byte that is a newline, the lowest for the first.
#[inline]
fn newline_bits(b: &[u8; 64]) -> u64 {
    #[cfg(target_arch = "x86_64")]
    {
        use std::arch::x86_64::*;
        // SAFETY: every x86-64 processor has SSE2, and each load is of 16
        // bytes of `b`.
        unsafe {
            let newline = _mm_set1_epi8(b'\n' as i8);
            let bits = |k: usize| {
                let v = _mm_loadu_si128(b.as_ptr().add(16 * k).cast());
                (_mm_movemask_epi8(_mm_cmpeq_epi8(v, newline)) as u64) << (16 * k)
            };
            bits(0) | bits(1) | bits(2) | bits(3)
        }
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        b.iter().rev().fold(0, |a, &x| a << 1 | (x == b'\n') as u64)
    }
}

/// A buffer of bytes like `Vec<u8>`, but a large one (1 MB or more) starts
/// at a multiple of 2 MB, and Linux is asked to give it memory in pages of
/// 2 MB, not 4 kB. The first use of each page costs time.
pub(crate) struct Block {
    at: NonNull<u8>,
    len: usize,
    capacity: usize,
}

/// The size of a large page.
const LARGE: usize = 2 << 20;

// SAFETY: a Block owns its memory, as a Vec does.
unsafe impl Send for Block {}
unsafe impl Sync for Block {}

/// Calls of the C library for the memory of a process.
#[cfg(target_os = "linux")]
mod map {
    use std::ffi::c_void;
    extern "C" {
        pub fn madvise(addr: *mut c_void, length: usize, advice: i32) -> i32;
    }
}

impl Block {
    /// The layout of a block of this capacity: `with_capacity` and
    /// `reserve_exact` give only capacities that `rounded` returns, and a
    /// small block may have come from a `Vec`.
    fn layout(capacity: usize) -> Layout {
        let large = capacity >= LARGE && capacity % LARGE == 0;
        Layout::from_size_align(capacity, if large { LARGE } else { 1 }).expect("a tape is too large")
    }

    /// The capacity to use for at least `capacity` bytes.
    fn rounded(capacity: usize) -> usize {
        if capacity >= LARGE / 2 {
            capacity.next_multiple_of(LARGE)
        } else {
            capacity
        }
    }

    fn with_capacity(capacity: usize) -> Block {
        let capacity = Block::rounded(capacity);
        if capacity == 0 {
            return Block { at: NonNull::dangling(), len: 0, capacity };
        }
        let layout = Block::layout(capacity);
        // SAFETY: the size is not 0.
        let at = NonNull::new(unsafe { alloc(layout) }).unwrap_or_else(|| handle_alloc_error(layout));
        USED.fetch_add(capacity, Relaxed);
        #[cfg(target_os = "linux")]
        if capacity >= LARGE {
            const MADV_HUGEPAGE: i32 = 14;
            // SAFETY: the range is this block, and the advice does not change
            // what the memory holds. After an error the pages are small.
            unsafe { map::madvise(at.as_ptr().cast(), capacity, MADV_HUGEPAGE) };
        }
        Block { at, len: 0, capacity }
    }

    fn capacity(&self) -> usize {
        self.capacity
    }

    /// Make room for `more` bytes after the bytes in use.
    fn reserve_exact(&mut self, more: usize) {
        let need = self.len.checked_add(more).expect("a tape is too large");
        if need > self.capacity {
            self.resize(need);
        }
    }

    /// Change the capacity to at least `need`, which holds the bytes in use.
    fn resize(&mut self, need: usize) {
        let capacity = Block::rounded(need);
        let old = Block::layout(self.capacity);
        if self.capacity > 0 && capacity > 0 && Block::layout(capacity).align() == 1 && old.align() == 1 {
            // SAFETY: the memory is from this allocator with this layout, and
            // the new size is not 0.
            let at = unsafe { realloc(self.at.as_ptr(), old, capacity) };
            self.at = NonNull::new(at).unwrap_or_else(|| handle_alloc_error(Block::layout(capacity)));
            USED.fetch_add(capacity, Relaxed);
            USED.fetch_sub(self.capacity, Relaxed);
            self.capacity = capacity;
        } else {
            let mut b = Block::with_capacity(capacity);
            b.extend(self);
            *self = b;
        }
    }

    /// Give back unused memory, if there is much of it. A large block keeps
    /// it: Linux gives memory only to the pages in use.
    fn shrink(&mut self) {
        if Block::rounded(self.len) < self.capacity && (self.len < LARGE / 4 || self.capacity < LARGE) {
            self.resize(self.len);
        }
    }

    /// Add bytes at the end.
    fn extend(&mut self, bytes: &[u8]) {
        if bytes.len() > self.capacity - self.len {
            self.reserve_exact(bytes.len());
        }
        // SAFETY: there is room for the bytes, and they are not in this block
        // (it is borrowed mutably).
        unsafe { std::ptr::copy_nonoverlapping(bytes.as_ptr(), self.at.as_ptr().add(self.len), bytes.len()) };
        self.len += bytes.len();
    }

    fn truncate(&mut self, len: usize) {
        self.len = self.len.min(len);
    }

    /// One read from the file into the free part, which is not empty.
    #[cfg(unix)]
    fn read_more(&mut self, f: &mut File) -> std::io::Result<usize> {
        use std::os::fd::AsRawFd;
        extern "C" {
            fn read(fd: i32, buf: *mut std::ffi::c_void, count: usize) -> isize;
        }
        // (macOS refuses a read of 2 GB or more)
        let room = (self.capacity - self.len).min(1 << 30);
        // SAFETY: `room` bytes after the bytes in use belong to this block.
        let n = unsafe { read(f.as_raw_fd(), self.at.as_ptr().add(self.len).cast(), room) };
        let n = usize::try_from(n).map_err(|_| std::io::Error::last_os_error())?;
        // these bytes are set now
        self.len += n;
        Ok(n)
    }

    #[cfg(not(unix))]
    fn read_more(&mut self, f: &mut File) -> std::io::Result<usize> {
        let mut piece = vec![0u8; (self.capacity - self.len).min(1 << 18)];
        let n = std::io::Read::read(f, &mut piece)?;
        self.extend(&piece[..n]);
        Ok(n)
    }
}

impl Drop for Block {
    fn drop(&mut self) {
        if self.capacity > 0 {
            // SAFETY: the memory is from this allocator with this layout.
            unsafe { dealloc(self.at.as_ptr(), Block::layout(self.capacity)) };
            USED.fetch_sub(self.capacity, Relaxed);
        }
    }
}

impl From<Vec<u8>> for Block {
    fn from(v: Vec<u8>) -> Block {
        if Block::layout(v.capacity()).align() != 1 {
            // the capacity of a large block, but not its layout
            let mut b = Block::with_capacity(v.len());
            b.extend(&v);
            return b;
        }
        USED.fetch_add(v.capacity(), Relaxed);
        let mut v = std::mem::ManuallyDrop::new(v);
        Block { at: NonNull::new(v.as_mut_ptr()).unwrap(), len: v.len(), capacity: v.capacity() }
    }
}

impl Deref for Block {
    type Target = [u8];
    fn deref(&self) -> &[u8] {
        // SAFETY: the first `len` bytes are set.
        unsafe { std::slice::from_raw_parts(self.at.as_ptr(), self.len) }
    }
}

impl DerefMut for Block {
    fn deref_mut(&mut self) -> &mut [u8] {
        // SAFETY: as in `deref`.
        unsafe { std::slice::from_raw_parts_mut(self.at.as_ptr(), self.len) }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The bytes that a file of this mode has, made the plain way.
    fn file(mode: Mode, records: &[Vec<u8>]) -> Vec<u8> {
        let mut f = Vec::new();
        for r in records {
            let n = (r.len() as i32).to_le_bytes();
            match mode {
                Mode::Text => f.extend([&r[..], b"\n"].concat()),
                Mode::Binary => f.extend([&n[..], r, &n].concat()),
            }
        }
        f
    }

    fn check(b: &RecordBuf, want: &[Vec<u8>]) {
        assert_eq!(b.len(), want.len());
        assert!(b.iter().eq(want.iter().map(Vec::as_slice)));
        for mode in [Mode::Text, Mode::Binary] {
            let mut f = Vec::new();
            b.write_to(mode, &mut f).unwrap();
            assert!(f == file(mode, want) && f.len() == b.file_size(mode));
        }
        assert!(b.clone() == *b);
    }

    /// The size of a hidden file that ends in the middle of a record.
    #[test]
    fn size_of_a_file_that_is_cut() {
        let name = std::env::temp_dir().join(format!("rustjoy-cut-{}", std::process::id()));
        for (mode, bytes) in [(Mode::Text, &b"a"[..]), (Mode::Text, b"\n\nb"), (Mode::Binary, b"\x04\0\0\0ab")] {
            std::fs::write(&name, bytes).unwrap();
            let mut f = FileTape::open(&name, mode).unwrap();
            let mut n = 0;
            while f.get(n).unwrap().is_some() {
                n += 1;
            }
            let r = RecordBuf::in_file(mode, std::sync::Arc::new(File::open(&name).unwrap()), bytes.len() as u64, n);
            assert_eq!(r.file_size(mode), bytes.len());
            for other in [Mode::Text, Mode::Binary] {
                assert!(r.file_size(other) <= bytes.len() + 8 * n);
            }
        }
        std::fs::remove_file(&name).unwrap();
    }

    #[test]
    fn truncate_and_growth() {
        // records of 0 to 89 bytes, 9000 bytes in all: past the first 4096
        let rec = |i: usize| vec![i as u8; i % 90];
        let mut b = RecordBuf::new();
        for i in 0..200 {
            b.push(&rec(i));
        }
        check(&b, &(0..200).map(rec).collect::<Vec<_>>());
        // grown by a quarter at a time, not doubled
        assert!(b.blocks.len() == 1 && b.blocks[0].capacity() <= b.blocks[0].len() + 4096);
        b.truncate(100);
        check(&b, &(0..100).map(rec).collect::<Vec<_>>());
        b.push(b"next");
        assert_eq!((b.len(), &b[100]), (101, &b"next"[..]));
        b.truncate(0);
        assert!(b.is_empty() && b.get(0).is_none());
        check(&b, &[]);
    }

    #[test]
    fn many_blocks() {
        // records of 0 bytes to 9 MB; the same steps on a plain list of
        // records give the same tape
        for mode in [Mode::Text, Mode::Binary] {
            let mut b = RecordBuf::for_mode(mode);
            let mut want: Vec<Vec<u8>> = Vec::new();
            let mut next = 0u8;
            let mut add = |b: &mut RecordBuf, want: &mut Vec<Vec<u8>>, n: usize| {
                next = next.wrapping_add(1);
                want.push(vec![next; n]);
                b.push(want.last().unwrap());
            };
            let sizes = [0, 5, 4096, 0, 400_000, 200_000, 3_000_000, 80, 0, 9_000_000, 17, 3_000_000, 2_500_000, 0];
            for keep in [0, 14, 9, 5, 1, 0, 3] {
                b.truncate(keep);
                want.truncate(keep);
                check(&b, &want);
                for n in sizes {
                    add(&mut b, &mut want, n);
                }
                check(&b, &want);
                assert!(b.blocks.len() > 1);
            }
            b.shrink_to_fit();
            check(&b, &want);
            b.truncate(2);
            b.shrink_to_fit();
            check(&b, &want[..2]);
            assert!(b.blocks.len() == 1 && b.blocks[0].capacity() < 100);
            want.truncate(2);
            add(&mut b, &mut want, 6);
            check(&b, &want);
            // large records first, and into a kept block that is too small
            let (mut b, mut want) = (RecordBuf::for_mode(mode), Vec::new());
            for n in [2_000_000, 1, 9_000_000] {
                add(&mut b, &mut want, n);
            }
            check(&b, &want);
            b.truncate(0);
            want.clear();
            for n in [0, 5_000_000, 0, 20_000_000, 3] {
                add(&mut b, &mut want, n);
            }
            check(&b, &want);
        }
    }

    #[test]
    fn reals_are_their_bytes() {
        for n in [0, 1, 63, 64, 65, 1000] {
            let v: Vec<f64> = (0..n).map(|i| i as f64 / 7.0).collect();
            let mut b = RecordBuf::for_mode(Mode::Binary);
            b.push_reals(&[], &v);
            check(&b, &[v.iter().flat_map(|x| x.to_le_bytes()).collect()]);
        }
    }

    #[test]
    fn text_lines_of_all_lengths() {
        // a plain split of the bytes gives the same records
        let mut bytes = Vec::new();
        for n in 0..150usize {
            bytes.extend((0..n).map(|k| b'a' + (k % 26) as u8));
            bytes.extend_from_slice(if n % 3 == 2 { b"\r\n" } else { b"\n" });
        }
        for first in [0, 100] {
            for last in [&b""[..], b"end", b"\r", b"\n", b"\r\r\n", b"\r\nx"] {
                let b = [&bytes[first..], last].concat();
                let mut lines: Vec<&[u8]> = b.split(|&c| c == b'\n').collect();
                let tail = lines.pop().unwrap();
                let mut want: Vec<Vec<u8>> =
                    lines.iter().map(|l| l.strip_suffix(b"\r").unwrap_or(l).to_vec()).collect();
                if !tail.is_empty() {
                    want.push(tail.to_vec());
                }
                check(&RecordBuf::from_file_bytes(Mode::Text, Block::from(b)), &want);
            }
        }
    }

    #[test]
    fn binary_bytes_with_damage() {
        let want = vec![vec![1, 2, 3], vec![], vec![9; 10]];
        let good = file(Mode::Binary, &want);
        let read = |b: &[u8]| RecordBuf::from_file_bytes(Mode::Binary, Block::from(b.to_vec()));
        check(&read(&good), &want);
        // the last marker is short, missing or wrong, and the first negative
        for cut in 1..=4 {
            check(&read(&good[..good.len() - cut]), &want);
        }
        check(&read(&good[..good.len() - 5]), &want[..2]);
        let mut b = good.clone();
        b[..4].copy_from_slice(&(-3i32).to_le_bytes());
        b[7] = 77;
        check(&read(&b), &want);
        b.extend_from_slice(&[100, 0, 0, 0, 1, 2, 3]);
        check(&read(&b), &want);
        check(&read(b"\xff\xff\xff\x7fabc"), &[]);
        check(&read(b"\0\0\0\x80abc"), &[]);
        check(&read(b"ab"), &[]);
        check(&read(b""), &[]);
    }

    #[test]
    fn a_file_is_read_in_parts() {
        let p = std::env::temp_dir().join(format!("rustjoy-records-{}", std::process::id()));
        let read = |mode| {
            let (mut r, mut rest) = FileRest::open(&p, mode).unwrap();
            let mut parts = 1;
            while let Some(f) = &mut rest {
                let n = r.len();
                if !f.read_part(&mut r).unwrap() {
                    rest = None;
                } else {
                    assert!(r.len() > n);
                }
                parts += 1;
            }
            (r, parts)
        };
        // sizes around one and two parts; a record longer than two parts
        for (n, long) in [(0, 0), (1, 0), (50, 0), (12_000, 0), (24_600, 0), (60_000, 0), (30_000, 5_000_000)] {
            let mut want: Vec<Vec<u8>> = (0..n).map(|i| vec![b'a' + (i % 26) as u8; i % 171]).collect();
            if long > 0 {
                want[7000] = vec![b'z'; long];
            }
            for mode in [Mode::Text, Mode::Binary] {
                let bytes = file(mode, &want);
                for cut in [0, 1, 4] {
                    // without the end: the last newline or marker is missing
                    let bytes = &bytes[..bytes.len().saturating_sub(cut)];
                    std::fs::write(&p, bytes).unwrap();
                    let (r, parts) = read(mode);
                    let all = RecordBuf::from_file_bytes(mode, Block::from(bytes.to_vec()));
                    assert!(r == all);
                    assert!(r.copied() == all);
                    assert!(parts <= bytes.len() / FILE_BLOCK + 3 && (parts > 1) == (bytes.len() >= FIRST_PART));
                    if cut == 0 {
                        check(&r, &want);
                    }
                }
            }
            let crlf: Vec<u8> = want.iter().flat_map(|r| [&r[..], b"\r\n"].concat()).collect();
            std::fs::write(&p, crlf).unwrap();
            check(&read(Mode::Text).0, &want);
        }
        // markers that are not equal or are negative, as gfortran reads them
        let want: Vec<Vec<u8>> = (0..30_000).map(|i| vec![i as u8; i % 171]).collect();
        for k in [0, 100, 20_000] {
            for (after, marker) in [(0, -(want[k].len() as i32)), (4 + want[k].len(), 77)] {
                let mut bytes = file(Mode::Binary, &want);
                let at = want[..k].iter().map(|r| r.len() + 8).sum::<usize>() + after;
                bytes[at..at + 4].copy_from_slice(&marker.to_le_bytes());
                std::fs::write(&p, &bytes).unwrap();
                check(&read(Mode::Binary).0, &want);
            }
        }
        std::fs::remove_file(&p).unwrap();
        assert!(FileRest::open(&p, Mode::Text).is_err());
        assert!(FileRest::open(&std::env::temp_dir(), Mode::Text).is_err());
        // a file with no size that has bytes
        #[cfg(target_os = "linux")]
        assert!(!FileRest::open(Path::new("/proc/self/status"), Mode::Text).unwrap().0.is_empty());
    }

    #[test]
    fn shared_records() {
        // random steps on three tapes and on plain lists of records: copies
        // from tape to tape, new records and cuts do not change other tapes
        let mut seed = 12345u64;
        let mut random = |n: usize| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 33) as usize % n
        };
        for mode in [Mode::Text, Mode::Binary] {
            for first_mode in [Mode::Text, Mode::Binary] {
                let modes = [first_mode, mode, mode];
                let mut tapes = modes.map(RecordBuf::for_mode);
                let mut want: [Vec<Vec<u8>>; 3] = Default::default();
                for step in 0..3000 {
                    let t = random(3);
                    match random(8) {
                        0..=2 => {
                            let r = vec![(step % 251) as u8; [0, 80, 1500, 4000, 60_000][random(5)]];
                            tapes[t].push(&r);
                            want[t].push(r);
                        }
                        3..=5 => {
                            // some records in order
                            let f = (t + 1 + random(2)) % 3;
                            if want[f].is_empty() {
                                continue;
                            }
                            let i = random(want[f].len());
                            let from = tapes[f].clone();
                            for i in i..want[f].len().min(i + 1 + random(20)) {
                                tapes[t].push_from(&from, i);
                                let r = want[f][i].clone();
                                want[t].push(r);
                            }
                        }
                        6 if random(4) == 0 => {
                            let n = random(want[t].len() + 1);
                            tapes[t].truncate(n);
                            want[t].truncate(n);
                        }
                        7 if random(6) == 0 => tapes[t].shrink_to_fit(),
                        _ => {}
                    }
                    if step % 100 == 99 || tapes[t].len() < 20 {
                        for (b, w) in tapes.iter().zip(&want) {
                            check(b, w);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn a_small_part_of_a_tape_does_not_keep_it() {
        let mut big = RecordBuf::for_mode(Mode::Binary);
        (0..5000).for_each(|i| big.push(&[i as u8; 2000]));
        let mut b = RecordBuf::for_mode(Mode::Binary);
        (1000..1010).for_each(|i| b.push_from(&big, i));
        assert!(b.blocks[0].len() > 5_000_000);
        b.shrink_to_fit();
        assert!(b.blocks.len() == 1 && b.blocks[0].len() < 30_000);
        check(&b, &(1000..1010).map(|i| vec![i as u8; 2000]).collect::<Vec<_>>());
    }
}

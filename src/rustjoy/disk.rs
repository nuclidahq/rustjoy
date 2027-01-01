//! A tape in its file, for the `rustjoy` command.
//!
//! NJOY2016 has only a small buffer of each tape in memory, and so has a
//! [`FileTape`]: one part of the file (`WINDOW` bytes, or one record if that is
//! larger), and where the records are: one place for all the lines of the same
//! size, and one for each 32 kB of other records.
//!
//! The records are the ones that gfortran reads from such a file, and the
//! bytes are the ones that it writes (see `tape.rs`). A scratch tape gets a
//! file only when it is larger than the buffer.
//!
//! A run in a program has its tapes in memory, up to a limit
//! ([`crate::tape::set_max_memory`]). A tape that goes over it moves to a
//! hidden file: a [`FileTape`] with no path, whose file other tapes can read
//! ([`FileTape::share`]).

use std::fs::{File, OpenOptions};
use std::io::{Error, ErrorKind, Result};
use std::ops::Range;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use crate::records::{newline_at, RecordBuf};
use crate::tape::Mode;
use crate::trim::between_steps;

/// The size of the buffer.
const WINDOW: usize = 64 << 10;

/// The buffer of a tape that is written has room for `WINDOW` bytes, and these
/// for its last record, when the tape has more than these bytes.
const SMALL: usize = 4 << 10;

/// The most bytes of a [`Run`] of records of different sizes, if it has more than
/// one record. (Much less than the buffer: some modules go back one record at a
/// time.)
const SPAN: u64 = WINDOW as u64 / 2;

/// The size of records that do not have the same size, or not the usual end.
const MIXED: u32 = u32::MAX;

/// Records after each other in the file.
#[derive(Clone, Copy)]
struct Run {
    /// the number of the first one
    first: u32,
    /// the size of each in the file, if it is the same (as for the lines of
    /// ENDF tapes; there can be any number of them), or `MIXED`
    size: u32,
    /// the start of the first one
    at: u64,
}

/// Where one record is in the file.
#[derive(Clone, Copy)]
struct Place {
    /// the number of the record
    i: usize,
    /// its bytes
    start: u64,
    end: u64,
    /// the start of the record after it
    next: u64,
}

pub(crate) struct FileTape {
    mode: Mode,
    /// where the file is; None: a scratch tape
    path: Option<PathBuf>,
    /// None: a scratch tape that is all in the buffer
    file: Option<Arc<File>>,
    /// there can be no file for a scratch tape: it stays in the buffer
    no_place: bool,
    /// a file that is open only to read, or a hidden one that others read
    read_only: bool,
    /// where the known records are
    runs: Vec<Run>,
    /// the run of the last look
    run: usize,
    /// the number of records that are known, and where the last of them ends
    known: usize,
    known_end: u64,
    /// there are no records after the known ones
    all: bool,
    /// the size of the tape, with the bytes that are only in the buffer
    len: u64,
    /// the size of the file
    file_len: u64,
    /// the bytes of the tape from `at`
    buf: Vec<u8>,
    at: u64,
    /// the bytes of the buffer from here are not in the file yet
    clean: usize,
    /// the record that was read last
    last: Option<Place>,
    /// the last record, if the file ends before its newline or marker
    short: Option<Place>,
}

impl FileTape {
    fn new(mode: Mode, path: Option<PathBuf>, file: Option<File>, len: u64) -> FileTape {
        FileTape {
            mode,
            path,
            file: file.map(Arc::new),
            no_place: false,
            read_only: false,
            runs: Vec::new(),
            run: 0,
            known: 0,
            known_end: 0,
            all: len == 0,
            len,
            file_len: len,
            buf: Vec::new(),
            at: 0,
            clean: 0,
            last: None,
            short: None,
        }
    }

    /// A tape that has no records and no name.
    pub(crate) fn scratch(mode: Mode) -> FileTape {
        FileTape::new(mode, None, None, 0)
    }

    /// A tape that has no records and no name, with a file from the start. An
    /// error if there can be none.
    pub(crate) fn hidden(mode: Mode) -> Result<FileTape> {
        let file = scratch_file().ok_or_else(|| Error::new(ErrorKind::NotFound, "no place for a temporary file"))?;
        Ok(FileTape::new(mode, None, Some(file), 0))
    }

    /// Add a record at the end. An error if a read of the file would give
    /// another record: a line cannot have a newline in it, or a carriage return
    /// at its end.
    pub(crate) fn add_record(&mut self, r: &[u8]) -> Result<()> {
        if self.mode == Mode::Text && !is_line(r) {
            return Err(Error::new(ErrorKind::InvalidData, "a record that is not one line"));
        }
        self.write(self.known, |b| b.extend_from_slice(r))
    }

    /// The tape in a hidden file of `len` bytes, which others can read too.
    pub(crate) fn shared(mode: Mode, file: &Arc<File>, len: u64) -> FileTape {
        let mut t = FileTape::new(mode, None, None, len);
        t.file = Some(Arc::clone(file));
        t.read_only = true;
        t
    }

    /// The records of this tape, which has no path. They stay in its file, or
    /// in memory if it has none. A later write goes to a new file.
    pub(crate) fn share(&mut self) -> Result<RecordBuf> {
        debug_assert!(self.path.is_none());
        // (the number of records must be known)
        while !self.all && self.find(self.known)?.is_some() {}
        // (a tape that is all in the buffer needs no file)
        if !self.read_only && self.file.is_some() {
            self.write_out()?;
        }
        let Some(f) = &self.file else {
            return Ok(RecordBuf::from_file_bytes(self.mode, self.buf.clone().into()));
        };
        if !self.read_only && self.file_len > self.len {
            f.set_len(self.len)?;
            self.file_len = self.len;
        }
        self.read_only = true;
        Ok(RecordBuf::in_file(self.mode, Arc::clone(f), self.len, self.known))
    }

    /// All the records, in a new tape in a hidden file.
    pub(crate) fn copied(&mut self) -> Result<FileTape> {
        let mut t = FileTape::hidden(self.mode)?;
        let mut i = 0;
        while let Some(r) = self.get(i)? {
            t.add_record(r)?;
            i += 1;
        }
        Ok(t)
    }

    /// The first `n` records, in a new tape that has no path.
    fn copy_of_first(&mut self, n: usize) -> Result<FileTape> {
        let mut t = FileTape::scratch(self.mode);
        for i in 0..n {
            let r = self.get(i)?.ok_or(ErrorKind::UnexpectedEof)?;
            t.write(i, |b| b.extend_from_slice(r))?;
        }
        Ok(t)
    }

    /// A new file for a tape. A file of this name is deleted first, and not
    /// written over: another unit can still read it.
    pub(crate) fn create(path: &str, mode: Mode) -> Result<FileTape> {
        match std::fs::remove_file(path) {
            Err(e) if e.kind() != ErrorKind::NotFound => return Err(e),
            _ => {}
        }
        let file = OpenOptions::new().read(true).write(true).create_new(true).open(path)?;
        Ok(FileTape::new(mode, Some(path.into()), Some(file), 0))
    }

    /// The tape in a file. An error of the kind `Unsupported` if this is not
    /// a plain file, which can be read only once from its start, or if its
    /// size is not known.
    pub(crate) fn open(path: impl AsRef<Path>, mode: Mode) -> Result<FileTape> {
        let path = path.as_ref();
        let file = File::open(path)?;
        let m = file.metadata()?;
        if !m.is_file() || m.len() == 0 {
            return Err(ErrorKind::Unsupported.into());
        }
        let mut t = FileTape::new(mode, Some(path.into()), Some(file), m.len());
        t.read_only = true;
        Ok(t)
    }

    /// Record `i` if it exists. The records before it must be known (they
    /// were read or written).
    pub(crate) fn get(&mut self, i: usize) -> Result<Option<&[u8]>> {
        Ok(match self.find(i)? {
            Some(p) => Some(&self.buf[self.range(p)]),
            None => None,
        })
    }

    /// True if there is a record `i`; as for [`FileTape::get`].
    pub(crate) fn has(&mut self, i: usize) -> Result<bool> {
        Ok(i < self.known || self.find(i)?.is_some())
    }

    /// Write all the bytes of a tape that nothing changes.
    pub(crate) fn copy_to(&mut self, w: &mut impl std::io::Write) -> Result<()> {
        let mut at = 0;
        while at < self.len {
            self.fill(at, 1)?;
            let b = &self.buf[(at - self.at) as usize..];
            if b.is_empty() {
                return Err(ErrorKind::UnexpectedEof.into());
            }
            w.write_all(b)?;
            at += b.len() as u64;
        }
        Ok(())
    }

    fn range(&self, p: Place) -> Range<usize> {
        (p.start - self.at) as usize..(p.end - self.at) as usize
    }

    /// Bring record `i` in the buffer.
    fn find(&mut self, i: usize) -> Result<Option<Place>> {
        if let Some(p) = self.last {
            if p.i == i && p.start >= self.at && p.end <= self.at + self.buf.len() as u64 {
                return Ok(Some(p));
            }
        }
        let p = match self.known_place(i) {
            Some(p) => {
                let run = self.runs[self.run];
                if p.start < self.at {
                    self.fill_back(p.next, run)?;
                }
                self.fill(p.next - run.size as u64, run.size as usize)?;
                if p.next > self.at + self.buf.len() as u64 {
                    return Err(Error::new(ErrorKind::UnexpectedEof, "a tape became shorter"));
                }
                Some(p)
            }
            None => {
                let at = self.start_of(i)?;
                self.parse(i, at)?
            }
        };
        if p.is_some() {
            self.last = p;
        }
        Ok(p)
    }

    /// The run of the known record `i`, which becomes `self.run`.
    fn run_of(&mut self, i: usize) -> Run {
        let has = |k: usize| {
            self.runs.get(k).is_some_and(|r| r.first as usize <= i)
                && self.runs.get(k + 1).is_none_or(|r| i < r.first as usize)
        };
        if !has(self.run) {
            self.run = self.runs.partition_point(|r| r.first as usize <= i) - 1;
        }
        self.runs[self.run]
    }

    /// The place of a known record that is among records of the same size.
    fn known_place(&mut self, i: usize) -> Option<Place> {
        if i >= self.known {
            return None;
        }
        let run = self.run_of(i);
        if run.size == MIXED {
            return None;
        }
        let at = run.at + (i - run.first as usize) as u64 * run.size as u64;
        let next = at + run.size as u64;
        Some(match self.mode {
            Mode::Text => Place { i, start: at, end: next - 1, next },
            Mode::Binary => Place { i, start: at + 4, end: next - 4, next },
        })
    }

    /// Where record `i` starts, or would start: `i` is at most `known`.
    fn start_of(&mut self, i: usize) -> Result<u64> {
        debug_assert!(i <= self.known);
        if i == self.known {
            return Ok(self.known_end);
        }
        let run = self.run_of(i);
        let (mut k, mut at) = (run.first as usize, run.at);
        if run.size != MIXED {
            return Ok(at + (i - k) as u64 * run.size as u64);
        }
        if let Some(p) = self.last.filter(|p| (k..i).contains(&p.i)) {
            (k, at) = (p.i + 1, p.next);
        } else if at < self.at {
            let end = self.runs.get(self.run + 1).map_or(self.known_end, |r| r.at);
            self.fill_back(end, run)?;
        }
        while k < i {
            at = self.parse(k, at)?.expect("a known record").next;
            k += 1;
        }
        Ok(at)
    }

    /// The record `i` that starts at `at`, in the buffer. None at the end of
    /// the tape, or if a binary record is not whole (as in `RecordBuf`).
    fn parse(&mut self, i: usize, at: u64) -> Result<Option<Place>> {
        let p = match self.mode {
            Mode::Text => {
                self.fill(at, 1)?;
                let mut looked = 0;
                loop {
                    let b = &self.buf[(at - self.at) as usize..];
                    if b.is_empty() {
                        self.all |= i == self.known;
                        return Ok(None);
                    }
                    if let Some(n) = newline_at(&b[looked..]).map(|n| looked + n) {
                        // libgfortran treats CR-LF as a record terminator
                        let cr = n > 0 && b[n - 1] == b'\r';
                        let end = at + n as u64;
                        break Place { i, start: at, end: end - cr as u64, next: end + 1 };
                    }
                    looked = b.len();
                    let end = at + looked as u64;
                    if end >= self.len {
                        // the last line has no newline
                        break Place { i, start: at, end, next: end };
                    }
                    self.fill(at, looked + WINDOW)?;
                }
            }
            Mode::Binary => {
                self.fill(at, 4)?;
                let b = &self.buf[(at - self.at) as usize..];
                let n = b.get(..4).map(|m| i32::from_le_bytes(m.try_into().unwrap()).unsigned_abs() as u64);
                let Some(n) = n.filter(|n| at + 4 + n <= self.len) else {
                    self.all |= i == self.known;
                    return Ok(None);
                };
                self.fill(at, 4 + n as usize)?;
                let end = at + 4 + n;
                // (there can be no room for the last marker)
                Place { i, start: at + 4, end, next: (end + 4).min(self.len) }
            }
        };
        if p.end > self.at + self.buf.len() as u64 {
            return Err(Error::new(ErrorKind::UnexpectedEof, "a tape became shorter"));
        }
        if i == self.known {
            let tail = if self.mode == Mode::Text { 1 } else { 4 };
            self.add(at, p.next, p.next == p.end + tail);
            if p.next < p.end + tail {
                self.short = Some(p);
            }
        }
        Ok(Some(p))
    }

    /// The record after the known ones is from `at` to `next`. `usual`: its
    /// text ends just before one newline, or its marker is there.
    fn add(&mut self, at: u64, next: u64, usual: bool) {
        let size = u32::try_from(next - at).ok().filter(|_| usual).unwrap_or(MIXED);
        let same = match self.runs.last_mut() {
            Some(r) if r.size == size && size != MIXED => true,
            // (a short run of the same size can get other records too)
            Some(r) if next - r.at <= SPAN => {
                r.size = MIXED;
                true
            }
            _ => false,
        };
        if !same {
            if self.runs.len() == self.runs.capacity() {
                self.runs.reserve_exact(self.runs.len() / 4 + 4);
            }
            let first = u32::try_from(self.known).expect("less than 2**32 records");
            self.runs.push(Run { first, size, at });
        }
        self.known += 1;
        self.known_end = next;
    }

    /// Bring the known records that end at `end` in the buffer, with as many
    /// before them as there is room for: some modules go back one record at a
    /// time. They are all of `self.run`, which is `run`, or the last of it.
    fn fill_back(&mut self, end: u64, run: Run) -> Result<()> {
        let from = end.saturating_sub(WINDOW as u64);
        let at = if run.at >= from {
            self.runs[self.runs[..self.run].partition_point(|r| r.at < from)].at
        } else if run.size != MIXED {
            // (the start of a record)
            run.at + (from - run.at).next_multiple_of(run.size as u64).min(end - run.size as u64 - run.at)
        } else {
            run.at
        };
        self.fill(at, 1)
    }

    /// Bring the `n` bytes from `at` in the buffer, or those up to the end of
    /// the tape, and the ones after them if the file is read.
    fn fill(&mut self, at: u64, n: usize) -> Result<()> {
        let end = (at + n as u64).min(self.len);
        let have = self.at + self.buf.len() as u64;
        if at >= self.at && end <= have {
            return Ok(());
        }
        self.write_out()?;
        // keep the bytes that are there already
        let mut from = 0;
        if at >= self.at && at < have {
            self.buf.copy_within((at - self.at) as usize.., 0);
            from = (have - at) as usize;
        }
        self.at = at;
        let size = ((n.max(WINDOW) as u64).min(self.len.saturating_sub(at)) as usize).max(from);
        self.buf.truncate(from);
        if n <= WINDOW {
            self.buf.shrink_to(WINDOW);
        }
        self.buf.reserve_exact(size - from);
        while from < size {
            match add_from(self.file.as_ref().unwrap(), &mut self.buf, size - from, at + from as u64) {
                Ok(0) => {
                    // the file is shorter now
                    self.len = at + from as u64;
                    break;
                }
                Ok(k) => from += k,
                Err(e) if e.kind() == ErrorKind::Interrupted => {}
                Err(e) => return Err(e),
            }
        }
        self.clean = self.buf.len();
        between_steps();
        Ok(())
    }

    /// Write record `i`, which `put` adds to the bytes that it gets. It is
    /// the last record of the tape then.
    pub(crate) fn write(&mut self, i: usize, put: impl FnOnce(&mut Vec<u8>)) -> Result<()> {
        if self.read_only {
            match &self.path {
                Some(path) => {
                    self.file = Some(Arc::new(OpenOptions::new().read(true).write(true).open(path)?));
                    self.read_only = false;
                }
                None => *self = self.copy_of_first(i)?,
            }
        }
        let at = self.cut(i)?;
        let from = self.buf.len();
        // (all the room at once: growth copies the bytes and leaves holes in
        // the heap, and a page that is not used needs no memory)
        if from >= SMALL && self.buf.capacity() < WINDOW + SMALL {
            self.buf.reserve_exact(WINDOW + SMALL - from);
        }
        if self.mode == Mode::Binary {
            self.buf.extend([0; 4]);
        }
        put(&mut self.buf);
        match self.mode {
            Mode::Text => {
                debug_assert!(!self.buf[from..].contains(&b'\n'), "one record has more than one line");
                self.buf.push(b'\n');
            }
            Mode::Binary => {
                let n = ((self.buf.len() - from - 4) as i32).to_le_bytes();
                self.buf[from..from + 4].copy_from_slice(&n);
                self.buf.extend(n);
            }
        }
        self.len = self.at + self.buf.len() as u64;
        let usual = self.mode == Mode::Binary || !self.buf[from..].ends_with(b"\r\n");
        self.add(at, self.len, usual);
        if self.buf.len() >= WINDOW {
            self.write_out()?;
            if self.file.is_some() {
                self.at = self.len;
                self.buf.clear();
                self.buf.shrink_to(2 * WINDOW);
                self.clean = 0;
            }
        }
        Ok(())
    }

    /// End the tape before record `i`, with the buffer at its end. Gives the
    /// place of the end.
    fn cut(&mut self, i: usize) -> Result<u64> {
        let mut at = self.start_of(i)?;
        self.runs.truncate(self.runs.partition_point(|r| (r.first as usize) < i));
        self.known = i;
        self.all = true;
        self.last = None;
        // the newline or marker that the end of a file did not have
        let mut missing: &[u8] = &[];
        let marker;
        if let Some(p) = self.short.take().filter(|p| p.i + 1 == i) {
            at = p.end;
            marker = ((p.end - p.start) as i32).to_le_bytes();
            missing = if self.mode == Mode::Text { b"\n" } else { &marker };
        }
        if at < self.at || at > self.at + self.buf.len() as u64 {
            if at > self.at {
                self.write_out()?;
            }
            // (what is after the end of the tape is not written)
            self.buf.clear();
            self.at = at;
        }
        self.buf.truncate((at - self.at) as usize);
        self.clean = self.clean.min(self.buf.len());
        self.buf.extend(missing);
        self.len = self.at + self.buf.len() as u64;
        self.known_end = self.len;
        Ok(self.len)
    }

    /// Write the bytes that are only in the buffer to the file.
    fn write_out(&mut self) -> Result<()> {
        if self.clean == self.buf.len() {
            return Ok(());
        }
        if self.file.is_none() {
            if !self.no_place {
                self.file = scratch_file().map(Arc::new);
                self.no_place = self.file.is_none();
            }
            if self.no_place {
                return Ok(());
            }
        }
        let at = self.at + self.clean as u64;
        write_at(self.file.as_ref().unwrap(), &self.buf[self.clean..], at)?;
        self.clean = self.buf.len();
        self.file_len = self.file_len.max(self.at + self.clean as u64);
        between_steps();
        Ok(())
    }

    /// Make the file the tape as it is now.
    pub(crate) fn finish(&mut self) -> Result<()> {
        if self.path.is_none() || self.read_only {
            return Ok(());
        }
        self.write_out()?;
        if self.file_len > self.len {
            self.file.as_ref().unwrap().set_len(self.len)?;
            self.file_len = self.len;
        }
        Ok(())
    }
}

/// True if a text file with this record gives the same record.
pub(crate) fn is_line(r: &[u8]) -> bool {
    r.last() != Some(&b'\r') && newline_at(r).is_none()
}

/// Read up to `n` bytes of a file from the place `at`, and add them to `b`.
#[cfg(all(unix, target_pointer_width = "64"))]
fn add_from(f: &File, b: &mut Vec<u8>, n: usize, at: u64) -> Result<usize> {
    use std::ffi::{c_int, c_void};
    extern "C" {
        fn pread(file: c_int, to: *mut c_void, n: usize, at: i64) -> isize;
    }
    b.reserve_exact(n);
    // SAFETY: there is room for n bytes after those in `b`. The call sets the
    // bytes that it counts; so the room is not cleared before.
    unsafe {
        let k = pread(std::os::fd::AsRawFd::as_raw_fd(f), b.as_mut_ptr().add(b.len()).cast(), n, at as i64);
        let k = usize::try_from(k).map_err(|_| std::io::Error::last_os_error())?;
        b.set_len(b.len() + k);
        Ok(k)
    }
}

#[cfg(not(all(unix, target_pointer_width = "64")))]
fn add_from(f: &File, b: &mut Vec<u8>, n: usize, at: u64) -> Result<usize> {
    let from = b.len();
    b.resize(from + n, 0);
    let k = read_at(f, &mut b[from..], at);
    b.truncate(from + *k.as_ref().unwrap_or(&0));
    k
}

/// Read bytes of a file from the place `at`.
#[cfg(not(all(unix, target_pointer_width = "64")))]
fn read_at(#[allow(unused_mut)] mut f: &File, b: &mut [u8], at: u64) -> Result<usize> {
    #[cfg(unix)]
    return std::os::unix::fs::FileExt::read_at(f, b, at);
    // (more than one thread can read a hidden file)
    #[cfg(windows)]
    return std::os::windows::fs::FileExt::seek_read(f, b, at);
    #[cfg(not(any(unix, windows)))]
    {
        use std::io::{Read, Seek, SeekFrom};
        f.seek(SeekFrom::Start(at))?;
        f.read(b)
    }
}

/// Write bytes to a file from the place `at`.
fn write_at(#[allow(unused_mut)] mut f: &File, b: &[u8], at: u64) -> Result<()> {
    #[cfg(unix)]
    return std::os::unix::fs::FileExt::write_all_at(f, b, at);
    #[cfg(not(unix))]
    {
        use std::io::{Seek, SeekFrom, Write};
        f.seek(SeekFrom::Start(at))?;
        f.write_all(b)
    }
}

/// A file for a scratch tape, in the directory for temporary files, which
/// the system deletes when it is closed. None if there can be none.
fn scratch_file() -> Option<File> {
    use std::sync::atomic::{AtomicUsize, Ordering};
    static N: AtomicUsize = AtomicUsize::new(0);
    for _ in 0..100 {
        let name = format!("rustjoy-{}-{}.tmp", std::process::id(), N.fetch_add(1, Ordering::Relaxed));
        let path = std::env::temp_dir().join(name);
        let mut o = OpenOptions::new();
        o.read(true).write(true).create_new(true);
        // (it has a name for a moment)
        #[cfg(unix)]
        std::os::unix::fs::OpenOptionsExt::mode(&mut o, 0o600);
        #[cfg(windows)]
        {
            const FILE_FLAG_DELETE_ON_CLOSE: u32 = 0x0400_0000;
            std::os::windows::fs::OpenOptionsExt::custom_flags(&mut o, FILE_FLAG_DELETE_ON_CLOSE);
        }
        match o.open(&path) {
            Ok(f) => {
                #[cfg(not(windows))]
                let _ = std::fs::remove_file(&path);
                return Some(f);
            }
            Err(e) if e.kind() == ErrorKind::AlreadyExists => {}
            Err(_) => return None,
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tape::{RecordBuf, Tape};

    /// A tape without a path, which is shared, read, and written again.
    #[test]
    fn shared_tapes_do_not_change() {
        for mode in [Mode::Text, Mode::Binary] {
            for n in [0, 1, 50, 5000] {
                let record = |k: usize| vec![b'a' + (k % 26) as u8; 1 + k % 97];
                let mut t = FileTape::scratch(mode);
                (0..n).for_each(|k| t.write(k, |b| b.extend(record(k))).unwrap());
                let first = t.share().unwrap();
                assert_eq!(first.is_in_file(), n == 5000);
                // a write in the middle ends the tape there
                let at = n / 2;
                t.write(at, |b| b.extend(b"new")).unwrap();
                let second = t.share().unwrap();
                assert!(second.iter().eq((0..at).map(record).chain([b"new".to_vec()])));
                assert_eq!(second.len(), at + 1);
                assert!(first.iter().eq((0..n).map(record)));
                // the bytes, by both ways, and read in the other mode
                let (mut a, mut b) = (Vec::new(), Vec::new());
                first.write_to(mode, &mut a).unwrap();
                first.iter().collect::<RecordBuf>().write_to(mode, &mut b).unwrap();
                assert!(a == b);
                let other = if mode == Mode::Text { Mode::Binary } else { Mode::Text };
                if let Some(mut f) = first.file_tape(other) {
                    assert!(f.share().unwrap() == *Tape::from_bytes(other, &a).records);
                }
            }
        }
    }

    /// If another program makes the file shorter, each read past its end is
    /// an error.
    #[test]
    fn a_file_that_becomes_shorter() {
        for (name, mode) in [("text", Mode::Text), ("binary", Mode::Binary)] {
            let p = std::env::temp_dir().join(format!("rustjoy-short-{name}-{}", std::process::id()));
            let path = p.to_str().unwrap();
            let mut t = FileTape::create(path, mode).unwrap();
            for i in 0..10_000 {
                t.write(i, |b| b.extend([b'x'; 80])).unwrap();
            }
            t.finish().unwrap();
            let mut t = FileTape::open(path, mode).unwrap();
            for i in 0..10_000 {
                assert!(t.has(i).unwrap() && t.get(i).unwrap().is_some());
            }
            t.get(0).unwrap();
            OpenOptions::new().write(true).open(&p).unwrap().set_len(1000).unwrap();
            for i in [9000, 9000, 5000, 9999] {
                assert!(t.get(i).is_err(), "{name} {i}");
            }
            let _ = std::fs::remove_file(&p);
        }
    }

    /// Random reads and writes give the records and the file that the same
    /// steps on a tape in memory give.
    #[test]
    fn random_steps_as_in_memory() {
        let p = std::env::temp_dir().join(format!("rustjoy-disk-{}", std::process::id()));
        let path = p.to_str().unwrap();
        let mut seed = 1u64;
        let mut random = |n: usize| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 33) as usize % n
        };
        for round in 0..600 {
            let mode = if round % 2 == 0 { Mode::Text } else { Mode::Binary };
            let small = round % 3 == 0;
            // (most ENDF lines have the same size)
            let same = round % 4 > 1;
            let size = |r: usize| match r % 100 {
                1.. if same => 80,
                _ if small => r % 90,
                k if k % 50 == 0 => r % 100_000,
                _ => r % 3000,
            };
            // a new tape, a scratch tape or a file (which can end too early)
            let mut m = RecordBuf::for_mode(mode);
            let mut t = match round % 5 {
                0 => FileTape::scratch(mode),
                1 => FileTape::create(path, mode).unwrap(),
                _ => {
                    for k in 0..random(400) {
                        m.push(&vec![b'a' + (k % 26) as u8; size(random(1 << 20))]);
                    }
                    let mut b = Vec::new();
                    m.write_to(mode, &mut b).unwrap();
                    b.truncate(b.len().saturating_sub(random(6)));
                    if mode == Mode::Text && round % 4 == 0 {
                        b = b.iter().flat_map(|&c| if c == b'\n' { vec![b'\r', c] } else { vec![c] }).collect();
                    }
                    std::fs::write(&p, &b).unwrap();
                    m = RecordBuf::clone(&Tape::from_file(&p, mode).unwrap().records);
                    FileTape::open(path, mode).unwrap()
                }
            };
            let mut pos = 0usize;
            let mut wrote = false;
            for _ in 0..random(1500) {
                match random(40) {
                    0 => pos = 0,
                    1..4 => pos = pos.saturating_sub(1 + random(3)),
                    4 if m.len() > 0 && pos > 0 => {
                        let k = random(pos);
                        assert_eq!(t.get(k).unwrap(), m.get(k));
                    }
                    5 => t.finish().unwrap(),
                    6..20 if round % 7 != 0 => {
                        let r = vec![b'A' + random(26) as u8; size(random(1 << 20))];
                        t.write(pos, |b| b.extend(&r)).unwrap();
                        m.truncate(pos);
                        m.push(&r);
                        pos += 1;
                        wrote = true;
                    }
                    _ => {
                        assert_eq!(t.has(pos).unwrap(), pos < m.len(), "round {round}");
                        assert!(t.get(pos).unwrap() == m.get(pos), "round {round}");
                        pos += (pos < m.len()) as usize;
                    }
                }
                assert!(t.buf.capacity() <= 400_000);
            }
            let named = t.path.is_some();
            t.finish().unwrap();
            drop(t);
            if named && wrote {
                let mut b = Vec::new();
                m.write_to(mode, &mut b).unwrap();
                // (records before the first write keep their CR-LF)
                let f = std::fs::read(&p).unwrap();
                let f: Vec<u8> = f.iter().copied().filter(|&c| c != b'\r' || mode == Mode::Binary).collect();
                assert!(f == b, "round {round}");
            }
        }
        std::fs::remove_file(&p).unwrap();
    }
}

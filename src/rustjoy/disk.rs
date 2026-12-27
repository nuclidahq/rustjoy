//! A tape in its file, for the `rustjoy` command.
//!
//! NJOY2016 has only a small buffer of each tape in memory, and so has a
//! [`FileTape`]: one part of the file (`WINDOW` bytes, or one record if that is
//! larger) and the place of one record in `STEP`. So the memory that a unit
//! uses does not grow with the size of its tape, but for that short list.
//!
//! The records are the ones that gfortran reads from such a file, and the
//! bytes are the ones that it writes (see `tape.rs`). A scratch tape gets a
//! file only when it is larger than the buffer.

use std::fs::{File, OpenOptions};
use std::io::{Error, ErrorKind, Result};
use std::ops::Range;
use std::path::PathBuf;

use crate::records::newline_at;
use crate::tape::Mode;

/// The size of the buffer.
const WINDOW: usize = 64 << 10;
/// The place of each record whose number is a multiple of this is kept.
const STEP: usize = 64;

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
    file: Option<File>,
    /// a file that is open only to read
    read_only: bool,
    /// the start of the records 0, STEP, 2*STEP, ... that are known
    starts: Vec<u64>,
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
            file,
            read_only: false,
            starts: Vec::new(),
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
    pub(crate) fn open(path: &str, mode: Mode) -> Result<FileTape> {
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
        let at = self.start_of(i)?;
        let p = self.parse(i, at)?;
        if p.is_some() {
            self.last = p;
        }
        Ok(p)
    }

    /// Where record `i` starts, or would start: `i` is at most `known`.
    fn start_of(&mut self, i: usize) -> Result<u64> {
        debug_assert!(i <= self.known);
        if i == self.known {
            return Ok(self.known_end);
        }
        let (mut k, mut at) = (i / STEP * STEP, self.starts[i / STEP]);
        if let Some(p) = self.last.filter(|p| (k..i).contains(&p.i)) {
            (k, at) = (p.i + 1, p.next);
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
            self.add(at, p.next);
            if p.next < p.end + if self.mode == Mode::Text { 1 } else { 4 } {
                self.short = Some(p);
            }
        }
        Ok(Some(p))
    }

    /// The record after the known ones is from `at` to `next`.
    fn add(&mut self, at: u64, next: u64) {
        if self.known % STEP == 0 {
            self.starts.push(at);
        }
        self.known += 1;
        self.known_end = next;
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
        // (the old bytes after them stay until the read: no need to clear)
        let size = ((n.max(WINDOW) as u64).min(self.len - at) as usize).max(from);
        self.buf.truncate(size);
        if n <= WINDOW {
            self.buf.shrink_to(WINDOW);
        }
        self.buf.reserve_exact(size - self.buf.len());
        self.buf.resize(size, 0);
        while from < size {
            match read_at(self.file.as_mut().unwrap(), &mut self.buf[from..size], at + from as u64) {
                Ok(0) => {
                    // the file is shorter now
                    self.buf.truncate(from);
                    self.len = at + from as u64;
                    break;
                }
                Ok(k) => from += k,
                Err(e) if e.kind() == ErrorKind::Interrupted => {}
                Err(e) => return Err(e),
            }
        }
        self.clean = self.buf.len();
        Ok(())
    }

    /// Write record `i`, which `put` adds to the bytes that it gets. It is
    /// the last record of the tape then.
    pub(crate) fn write(&mut self, i: usize, put: impl FnOnce(&mut Vec<u8>)) -> Result<()> {
        if self.read_only {
            let path = self.path.as_ref().unwrap();
            self.file = Some(OpenOptions::new().read(true).write(true).open(path)?);
            self.read_only = false;
        }
        let at = self.cut(i)?;
        let from = self.buf.len();
        if self.mode == Mode::Binary {
            self.buf.extend([0; 4]);
        }
        put(&mut self.buf);
        match self.mode {
            Mode::Text => self.buf.push(b'\n'),
            Mode::Binary => {
                let n = ((self.buf.len() - from - 4) as i32).to_le_bytes();
                self.buf[from..from + 4].copy_from_slice(&n);
                self.buf.extend(n);
            }
        }
        self.len = self.at + self.buf.len() as u64;
        self.add(at, self.len);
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
        self.starts.truncate(i.div_ceil(STEP));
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
            match scratch_file() {
                Some(f) => self.file = Some(f),
                // no place for a file: the tape stays in memory
                None => return Ok(()),
            }
        }
        let at = self.at + self.clean as u64;
        write_at(self.file.as_mut().unwrap(), &self.buf[self.clean..], at)?;
        self.clean = self.buf.len();
        self.file_len = self.file_len.max(self.at + self.clean as u64);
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

/// Read bytes of a file from the place `at`.
fn read_at(f: &mut File, b: &mut [u8], at: u64) -> Result<usize> {
    #[cfg(unix)]
    return std::os::unix::fs::FileExt::read_at(f, b, at);
    #[cfg(not(unix))]
    {
        use std::io::{Read, Seek, SeekFrom};
        f.seek(SeekFrom::Start(at))?;
        f.read(b)
    }
}

/// Write bytes to a file from the place `at`.
fn write_at(f: &mut File, b: &[u8], at: u64) -> Result<()> {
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
        for round in 0..300 {
            let mode = if round % 2 == 0 { Mode::Text } else { Mode::Binary };
            let small = round % 3 == 0;
            let size = |r: usize| if small { r % 90 } else if r % 50 == 0 { r % 100_000 } else { r % 3000 };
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

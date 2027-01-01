//! The container array of the CCCC modules (MATXSR and CCCCR). The Fortran
//! keeps its data in one array that is seen four ways
//! (`equivalence(a(1),ia(1),ha(1),ta(1))`: 4-byte reals, 4-byte integers,
//! 8-byte words and 8-character text), with pointers into it.

use crate::endf::Ctx;
use crate::fio::{fatal_runtime, RecW};

/// Extra words past the Fortran array sizes.
pub const SLACK: usize = 20000;
/// `mult`: words of the container array for one 8-byte entry.
pub const MULT: i32 = 2;

/// `character(8)`.
pub type A8 = [u8; 8];

/// The first 8 characters of `s`, blank padded.
pub fn a8(s: &str) -> A8 {
    let mut h = [b' '; 8];
    for (d, b) in h.iter_mut().zip(crate::ffmt::bytes(s).iter()) {
        *d = *b;
    }
    h
}

/// Characters for the listing.
pub fn text(s: &[u8]) -> String {
    crate::ffmt::text(s)
}

/// `a(isiza)`, `ia(isiza)`, `ha(isiza/2)` and `ta(isiza/2)`, equivalenced.
/// The indices are the Fortran ones (from 1).
pub struct Mem {
    w: Vec<u32>,
    isiza: i32,
    /// The number of words before the array that can be used.
    before: i32,
    /// The words of `w` from here on are zero: nothing was written there.
    used: usize,
}

impl Mem {
    pub fn new(isiza: i32) -> Mem {
        Mem::with_before(isiza, 0)
    }
    /// An array with `before` words before its first one: the Fortran does
    /// not check a pointer that is less than 1.
    pub fn with_before(isiza: i32, before: i32) -> Mem {
        Mem { w: crate::farr::zeros((before + isiza) as usize + SLACK), isiza, before, used: 0 }
    }
    /// The position of the Fortran index `i` in `w`.
    fn k(&self, i: i32) -> usize {
        (i as isize + self.before as isize - 1) as usize
    }
    /// The word `k` of `w`, to write it.
    #[inline]
    fn word(&mut self, k: usize) -> &mut u32 {
        self.used = self.used.max(k + 1);
        &mut self.w[k]
    }
    /// True if the index is in the memory of this array.
    pub fn has(&self, i: i32) -> bool {
        self.k(i) < self.w.len()
    }
    pub fn a(&self, i: i32) -> f32 {
        f32::from_bits(self.w[self.k(i)])
    }
    /// `a(i)=v`: rounds to 4 bytes.
    pub fn a_set(&mut self, i: i32, v: f64) {
        let k = self.k(i);
        *self.word(k) = (v as f32).to_bits();
    }
    /// `a(i)=v` for the result of a 4-byte operation.
    pub fn a4_set(&mut self, i: i32, v: f32) {
        let k = self.k(i);
        *self.word(k) = v.to_bits();
    }
    /// `a(i)=a(i)+v` with an 8-byte `v`.
    pub fn a_add(&mut self, i: i32, v: f64) {
        self.a_set(i, f64::from(self.a(i)) + v);
    }
    /// `a(i)=a(j)`: the same bits, also if the word is an integer.
    pub fn copy(&mut self, i: i32, j: i32) {
        let k = self.k(i);
        *self.word(k) = self.w[self.k(j)];
    }
    /// Move the `n` words from `from` down to `to` (`a(to+k)=a(from+k)` in
    /// increasing order of k).
    pub fn move_words(&mut self, to: i32, from: i32, n: i32) {
        let (k, to) = (self.k(from), self.k(to));
        self.used = self.used.max(to + n as usize);
        self.w.copy_within(k..k + n as usize, to);
    }
    pub fn ia(&self, i: i32) -> i32 {
        self.w[self.k(i)] as i32
    }
    pub fn ia_set(&mut self, i: i32, v: i32) {
        let k = self.k(i);
        *self.word(k) = v as u32;
    }
    pub fn ta(&self, i: i32) -> A8 {
        let k = self.k(2 * i - 1);
        let mut h = [0; 8];
        h[..4].copy_from_slice(&self.w[k].to_le_bytes());
        h[4..].copy_from_slice(&self.w[k + 1].to_le_bytes());
        h
    }
    pub fn ta_set(&mut self, i: i32, v: &A8) {
        let k = self.k(2 * i - 1);
        *self.word(k) = u32::from_le_bytes([v[0], v[1], v[2], v[3]]);
        *self.word(k + 1) = u32::from_le_bytes([v[4], v[5], v[6], v[7]]);
    }
    /// Set the words `from` to the end of the Fortran array to zero.
    pub fn clear(&mut self, from: i32) {
        debug_assert!(self.w[self.used.min(self.w.len())..].iter().all(|w| *w == 0));
        if from <= self.isiza {
            // (the Fortran clears all of them; most were never used)
            let (k, end) = (self.k(from), (self.k(self.isiza) + 1).min(self.used));
            if k < end {
                self.w[k..end].fill(0);
            }
            if self.used <= self.k(self.isiza) + 1 {
                self.used = self.used.min(k);
            }
        }
    }
    /// Write the `n` words from `from` as one unformatted record.
    pub fn write(&self, c: &mut Ctx, unit: i32, from: i32, n: i32) {
        self.write_parts(c, unit, &[(from, n)]);
    }
    /// Write one unformatted record of several parts of the array: the first
    /// word and the number of words of each.
    pub fn write_parts(&self, c: &mut Ctx, unit: i32, parts: &[(i32, i32)]) {
        let mut r = RecW::with_len(parts.iter().map(|p| 4 * p.1.max(0) as usize).sum());
        for &(from, n) in parts {
            if n > 0 {
                let k = self.k(from);
                for w in &self.w[k..k + n as usize] {
                    r.b.extend_from_slice(&w.to_le_bytes());
                }
            }
        }
        c.io.write_rec(unit, r);
    }
    /// Read the next record of `unit` into the `n` words from `from`.
    pub fn read(&mut self, c: &mut Ctx, unit: i32, from: i32, n: i32) {
        let n = n.max(0) as usize;
        let k = self.k(from);
        self.used = self.used.max(k + n);
        c.io.read_rec_with(unit, |r| {
            if r.b.len() < 4 * n {
                fatal_runtime("Fortran runtime error: I/O past end of record on unformatted file");
            }
            for (w, s) in self.w[k..k + n].iter_mut().zip(r.b.chunks_exact(4)) {
                *w = u32::from_le_bytes([s[0], s[1], s[2], s[3]]);
            }
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The four views see the same words, and a copy keeps the bits.
    #[test]
    fn the_views_share_the_words() {
        let mut m = Mem::new(10);
        m.ta_set(2, &a8("isotxs"));
        assert_eq!(m.ia(3), i32::from_le_bytes(*b"isot"));
        assert_eq!(&m.ta(2), b"isotxs  ");
        m.ia_set(5, 7);
        m.copy(6, 5);
        assert_eq!((m.ia(6), m.a(6).to_bits()), (7, 7));
        m.a_set(7, 0.1);
        assert_eq!(m.a(7), 0.1f32);
        m.a_add(7, 1.0);
        assert_eq!(m.a(7), (f64::from(0.1f32) + 1.0) as f32);
        let mut b = Mem::with_before(10, 4);
        b.ia_set(-3, 1);
        b.ia_set(1, 2);
        b.clear(0);
        assert_eq!((b.ia(-3), b.ia(1), b.has(-3), b.has(-4)), (1, 0, true, false));
        m.clear(6);
        assert_eq!((m.ia(5), m.ia(6), m.ia(7)), (7, 0, 0));
        m.ia_set(9, 3);
        m.move_words(8, 9, 1);
        m.clear(9);
        assert_eq!((m.ia(5), m.ia(8), m.ia(9)), (7, 3, 0));
        m.clear(1);
        assert!((1..=10).all(|i| m.ia(i) == 0));
    }
}

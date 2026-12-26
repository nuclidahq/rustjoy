//! The ACE file itself: the header and the `xss` array in type 1 (text)
//! and type 2 (binary) form, and the line of the MCNP directory. Each
//! part of ACER (`acedo`, `acepa`, `acepn`, `aceth`, `acefc`) has its own
//! copy of this code in the Fortran; the small differences between the
//! copies are the arguments here.

use super::acecm::{fix, len_trim};
use super::{rd_a, rd_f, rd_i, wr_chars};
use crate::endf::Ctx;
use crate::farr::RV;
use crate::ffmt;
use crate::fio::{fatal_runtime, RecW};

/// The identification of an ACE table: the zaid and class `hz` (10
/// characters, or 13 for MCNPX), the atomic weight ratio `aw0`, the
/// temperature `tz` (MeV), the date `hd` and the material `hm`.
#[derive(Clone, Debug, Default)]
pub struct AceId {
    pub hz: String,
    pub hd: String,
    pub hm: String,
    pub aw0: f64,
    pub tz: f64,
}

impl AceId {
    /// The values before anything is read: `hz` is zero bytes (an unset
    /// module variable in gfortran) and `hd` and `hm` hold `fill` (a
    /// blank, or a zero byte where the Fortran sets no value either).
    pub fn new(fill: char) -> AceId {
        AceId {
            hz: "\0".repeat(13),
            hd: fill.to_string().repeat(10),
            hm: fill.to_string().repeat(10),
            aw0: 0.0,
            tz: 0.0,
        }
    }

    /// The part of `hz` that the file holds (10 characters, 13 for MCNPX).
    pub fn hz_field(&self, mcnpx: i32) -> String {
        fix(&self.hz, 13)[..hz_len(mcnpx)].to_string()
    }
}

/// The length of the zaid field.
fn hz_len(mcnpx: i32) -> usize {
    if mcnpx == 0 {
        10
    } else {
        13
    }
}

/// How the first line of a type 1 file gives `aw0` and `tz`.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum FirstLine {
    /// `(a10,f12.6,1x,1p,e11.4,1x,a10)`
    Standard,
    /// `(a10,f12.0,e12.0,1x,a10)` (`thrfix`)
    Thermal,
}

/// The parts of a header that a fix run reads but does not keep in the
/// table: the comment and the (iz,aw) pairs.
pub struct AceHeader {
    pub hko: String,
    pub izo: [i32; 16],
    pub awo: [f64; 16],
}

impl AceHeader {
    /// Keep the comment of the file when `hk` is blank, and copy the
    /// first `n` (iz,aw) pairs of the file to `izn` and `awn`.
    pub fn adjust(self, hk: &mut String, n: usize, izn: &mut [i32; 16], awn: &mut [f64; 16]) {
        if len_trim(hk) == 0 {
            *hk = self.hko;
        }
        izn[..n].copy_from_slice(&self.izo[..n]);
        awn[..n].copy_from_slice(&self.awo[..n]);
    }
}

/// The 48 slots of the nxs and jxs blocks, in order.
pub const ALL_INTS: [usize; 48] = {
    let mut a = [0usize; 48];
    let mut i = 0;
    while i < 48 {
        a[i] = i;
        i += 1;
    }
    a
};

/// The past-end error of an unformatted read.
fn past_end() -> ! {
    fatal_runtime("Fortran runtime error: I/O past end of record on unformatted file")
}

/// Read the header of a type 1 (`itype=1`) or type 2 (`itype=2`) ACE
/// file from `nin` into `id` and `ints` (the 48 nxs and jxs values).
/// A type 2 header gives the values of the slots `bin_ints` of `ints`
/// only (`ALL_INTS`, or fewer for `dosfix`); the other slots keep their
/// values. Another `itype` reads nothing.
pub fn read_header(
    c: &mut Ctx,
    nin: i32,
    itype: i32,
    mcnpx: i32,
    first: FirstLine,
    id: &mut AceId,
    ints: &mut [i32],
    bin_ints: &[usize],
) -> AceHeader {
    let mut h = AceHeader { hko: " ".repeat(70), izo: [0; 16], awo: [0.0; 16] };
    let n_hz = hz_len(mcnpx);
    let mut hz = fix(&id.hz, 13).into_bytes();
    if itype == 1 {
        let r = c.io.read_line(nin);
        hz[..n_hz].copy_from_slice(rd_a(&r, 0, n_hz).as_bytes());
        match first {
            FirstLine::Standard => {
                id.aw0 = rd_f(&r, n_hz, 12, 6);
                id.tz = rd_f(&r, n_hz + 13, 11, 4);
            }
            FirstLine::Thermal => {
                id.aw0 = rd_f(&r, n_hz, 12, 0);
                id.tz = rd_f(&r, n_hz + 12, 12, 0);
            }
        }
        id.hd = rd_a(&r, n_hz + 25, 10);
        let r = c.io.read_line(nin);
        h.hko = rd_a(&r, 0, 70);
        id.hm = rd_a(&r, 70, 10);
        for k in 0..4 {
            let r = c.io.read_line(nin);
            for m in 0..4 {
                h.izo[4 * k + m] = rd_i(&r, 18 * m, 7);
                h.awo[4 * k + m] = rd_f(&r, 18 * m + 7, 11, 0);
            }
        }
        for k in 0..6 {
            let r = c.io.read_line(nin);
            for m in 0..8 {
                ints[8 * k + m] = rd_i(&r, 9 * m, 9);
            }
        }
    } else if itype == 2 {
        let rec = c.io.read_rec(nin);
        let mut p = 0usize;
        let mut take = |n: usize| -> &[u8] {
            if p + n > rec.len() {
                past_end();
            }
            let s = &rec[p..p + n];
            p += n;
            s
        };
        let f8 = |b: &[u8]| f64::from_le_bytes(b.try_into().expect("8 bytes"));
        let i4 = |b: &[u8]| i32::from_le_bytes(b.try_into().expect("4 bytes"));
        hz[..n_hz].copy_from_slice(take(n_hz));
        id.aw0 = f8(take(8));
        id.tz = f8(take(8));
        id.hd = String::from_utf8_lossy(take(10)).into_owned();
        h.hko = String::from_utf8_lossy(take(70)).into_owned();
        id.hm = String::from_utf8_lossy(take(10)).into_owned();
        for i in 0..16 {
            h.izo[i] = i4(take(4));
            h.awo[i] = f8(take(8));
        }
        for &k in bin_ints {
            ints[k] = i4(take(4));
        }
    } else {
        return h;
    }
    id.hz = String::from_utf8_lossy(&hz).into_owned();
    h
}

/// Read `len2` values of `xss` from a type 1 file: `(4e20.0)` lines.
/// With `partial`, the last line gives only the values up to `len2`
/// (`thrfix`); otherwise it gives all four.
pub fn read_xss_text(c: &mut Ctx, nin: i32, len2: i32, partial: bool, xss: &mut RV) {
    let mut l = 0;
    if partial {
        while l < len2 {
            let r = c.io.read_line(nin);
            for j in 1..=4 {
                if l + j > len2 {
                    break;
                }
                xss[l + j] = rd_f(&r, 20 * (j - 1) as usize, 20, 0);
            }
            l += 4;
        }
    } else {
        for _ in 1..=(len2 + 3) / 4 {
            let r = c.io.read_line(nin);
            for j in 1..=4 {
                xss[l + j] = rd_f(&r, 20 * (j - 1) as usize, 20, 0);
            }
            l += 4;
        }
    }
}

/// Read `xss` from a type 2 file: `nrec` records of up to `ner` values,
/// to a total of `len2`.
pub fn read_xss_bin(c: &mut Ctx, nin: i32, nrec: i32, len2: i32, ner: i32, xss: &mut RV) {
    let mut l = 0;
    for _ in 1..=nrec {
        let max = (len2 - l).min(ner);
        let rec = c.io.read_rec(nin);
        if rec.len() < 8 * max.max(0) as usize {
            past_end();
        }
        for j in 1..=max {
            let o = 8 * (j - 1) as usize;
            xss[l + j] = f64::from_le_bytes(rec[o..o + 8].try_into().expect("8 bytes"));
        }
        l += max;
    }
}

/// Write the header of a type 1 file: the id and the comment `hk`,
/// `(4(i7,f11.0))` of the (iz,aw) pairs and `(8i9)` of `ints`.
pub fn write_header_text(
    c: &mut Ctx,
    nout: i32,
    id: &AceId,
    mcnpx: i32,
    hk: &str,
    izn: &[i32; 16],
    awn: &[f64; 16],
    ints: &[i32],
) {
    let l1 =
        format!("{}{} {} {}", id.hz_field(mcnpx), ffmt::f(id.aw0, 12, 6), ffmt::e1p(id.tz, 11, 4), fix(&id.hd, 10));
    c.io.write_line(nout, &l1);
    c.io.write_line(nout, &format!("{}{}", fix(hk, 70), fix(&id.hm, 10)));
    write_izaw(c, nout, izn, awn);
    write_ints(c, nout, ints);
}

/// `(4(i7,f11.0))` of the 16 (iz,aw) pairs.
pub fn write_izaw(c: &mut Ctx, nout: i32, izn: &[i32; 16], awn: &[f64; 16]) {
    for k in 0..4 {
        let mut s = String::new();
        for m in 0..4 {
            s.push_str(&ffmt::i(izn[4 * k + m], 7));
            s.push_str(&ffmt::f(awn[4 * k + m], 11, 0));
        }
        c.io.write_line(nout, &s);
    }
}

/// `(8i9)` of the nxs and jxs blocks.
pub fn write_ints(c: &mut Ctx, nout: i32, v: &[i32]) {
    for ch in v.chunks(8) {
        let s: String = ch.iter().map(|&x| ffmt::i(x, 9)).collect();
        c.io.write_line(nout, &s);
    }
}

/// Write a type 2 file: the header record, then `len2` values of `xss`
/// in records of up to `ner` values.
pub fn write_bin(
    c: &mut Ctx,
    nout: i32,
    id: &AceId,
    mcnpx: i32,
    hk: &str,
    izn: &[i32; 16],
    awn: &[f64; 16],
    ints: &[i32],
    len2: i32,
    ner: i32,
    xss: &RV,
) {
    let mut r = RecW::new();
    wr_chars(&mut r, &id.hz_field(mcnpx));
    r.r(id.aw0).r(id.tz);
    wr_chars(&mut r, &fix(&id.hd, 10));
    wr_chars(&mut r, &fix(hk, 70));
    wr_chars(&mut r, &fix(&id.hm, 10));
    for i in 0..16 {
        r.i(izn[i]).r(awn[i]);
    }
    for &v in ints {
        r.i(v);
    }
    c.io.write_rec(nout, r);
    let mut ll = 0;
    let mut nn = len2;
    while nn > 0 {
        let n = nn.min(ner);
        let mut r = RecW::new();
        for i in 1..=n {
            r.r(xss[ll + i]);
        }
        c.io.write_rec(nout, r);
        ll += n;
        nn -= n;
    }
}

/// Write the line of the MCNP directory on `ndir`:
/// `(a10,f12.6,' filename route',i2,' 1 ',iw,2i6,1p,e10.3)` with `iw`
/// = `len_width` (8, or 9 for thermal data).
pub fn write_dir(
    c: &mut Ctx,
    ndir: i32,
    id: &AceId,
    mcnpx: i32,
    itype: i32,
    len2: i32,
    lrec: i32,
    nern: i32,
    len_width: usize,
) {
    c.openz(ndir, 1);
    let s = format!(
        "{}{} filename route{} 1 {}{}{}{}",
        id.hz_field(mcnpx),
        ffmt::f(id.aw0, 12, 6),
        ffmt::i(itype, 2),
        ffmt::i(len2, len_width),
        ffmt::i(lrec, 6),
        ffmt::i(nern, 6),
        ffmt::e1p(id.tz, 10, 3)
    );
    c.io.write_line(ndir, &s);
    c.closz(ndir);
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fio::Io;
    use crate::tape::TapeStore;

    fn ctx() -> Ctx {
        Ctx::new(Io::new(Vec::new(), TapeStore::new()))
    }

    fn sample() -> (AceId, [i32; 16], [f64; 16], Vec<i32>) {
        let id = AceId {
            hz: format!("{:<13}", "92235.80c"),
            hd: "  12/13/26".to_string(),
            hm: "   mat9228".to_string(),
            aw0: 233.024800,
            tz: 2.5301e-8,
        };
        let izn: [i32; 16] = core::array::from_fn(|i| i as i32 * 1001);
        let awn: [f64; 16] = core::array::from_fn(|i| i as f64 * 2.0);
        let ints: Vec<i32> = (0..48).map(|i| if i == 0 { 5 } else { 100 + i }).collect();
        (id, izn, awn, ints)
    }

    #[test]
    fn text_header_round_trip() {
        let mut c = ctx();
        let (id, izn, awn, ints) = sample();
        c.openz(30, 1);
        write_header_text(&mut c, 30, &id, 0, "a comment", &izn, &awn, &ints);
        c.closz(30);
        c.openz(30, 0);
        let mut back = AceId::new(' ');
        let mut got = vec![0; 48];
        let h = read_header(&mut c, 30, 1, 0, FirstLine::Standard, &mut back, &mut got, &ALL_INTS);
        assert_eq!(&back.hz[..10], &id.hz[..10]);
        assert_eq!((back.aw0, back.tz), (id.aw0, id.tz));
        assert_eq!((back.hd.as_str(), back.hm.as_str()), (id.hd.as_str(), id.hm.as_str()));
        assert_eq!(h.hko, format!("{:<70}", "a comment"));
        assert_eq!((h.izo, h.awo), (izn, awn));
        assert_eq!(got, ints);
    }

    #[test]
    fn binary_file_round_trip() {
        let mut c = ctx();
        let (id, izn, awn, ints) = sample();
        let mut xss = RV::new(10);
        for i in 1..=5 {
            xss[i] = i as f64 / 3.0;
        }
        c.openz(-31, 1);
        write_bin(&mut c, 31, &id, 1, "binary", &izn, &awn, &ints, 5, 2, &xss);
        c.closz(-31);
        c.openz(-31, 0);
        let mut back = AceId::new('\0');
        let mut got = vec![0; 48];
        let h = read_header(&mut c, 31, 2, 1, FirstLine::Standard, &mut back, &mut got, &ALL_INTS);
        let mut xin = RV::new(10);
        read_xss_bin(&mut c, 31, 3, 5, 2, &mut xin);
        assert_eq!(back.hz, id.hz);
        assert_eq!((back.aw0, back.tz), (id.aw0, id.tz));
        assert_eq!(h.hko, format!("{:<70}", "binary"));
        assert_eq!(got, ints);
        assert_eq!(&xin.0[1..=5], &xss.0[1..=5]);
    }

    #[test]
    fn a_short_binary_header_reads_only_its_slots() {
        let mut c = ctx();
        let (id, izn, awn, _) = sample();
        let mut ints = vec![7; 48];
        ints[0] = 0;
        c.openz(-32, 1);
        write_bin(&mut c, 32, &id, 0, "", &izn, &awn, &ints[..3], 0, 1, &RV::new(1));
        c.closz(-32);
        c.openz(-32, 0);
        let mut got = vec![-1; 48];
        read_header(&mut c, 32, 2, 0, FirstLine::Standard, &mut AceId::new(' '), &mut got, &[0, 1, 2]);
        assert_eq!(&got[..4], &[0, 7, 7, -1]);
    }

    #[test]
    fn adjust_keeps_the_comment_and_the_pairs() {
        let h = AceHeader { hko: "old".into(), izo: [3; 16], awo: [4.0; 16] };
        let mut hk = " ".repeat(70);
        let (mut izn, mut awn) = ([0; 16], [0.0; 16]);
        h.adjust(&mut hk, 2, &mut izn, &mut awn);
        assert_eq!(hk, "old");
        assert_eq!((izn[1], izn[2], awn[1], awn[2]), (3, 0, 4.0, 0.0));
    }
}

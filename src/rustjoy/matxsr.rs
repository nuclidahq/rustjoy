//! MATXSR: a MATXS file (the CCCC-like multigroup library that TRANSX
//! reads) from GROUPR and GAMINR output, ported from NJOY2016 `matxsr.f90`
//! (module matxsm).
//!
//! The Fortran keeps all its data in one container array that is seen four
//! ways (`equivalence(a(1),ia(1),ha(1),ta(1))`: 4-byte reals, 4-byte
//! integers, 8-byte words and 8-character text), with pointers into it. The
//! port keeps the same array (`Mem`) and the same pointers, so every value
//! has the same rounding to 4 bytes, and a word that the Fortran does not
//! set has the same old contents (the file name in a binary MATXS file).
//!
//! The module variables, which keep their values from one MATXSR run to the
//! next, are the fields of `Matxsr`. The large local arrays `b` of `vector`,
//! `band` and `shufl` are there too: gfortran makes them static.
//!
//! Not ported, because nothing can reach it: the output half of `lst1io`
//! (it is only called without output units) and the ENDF-5 level names of
//! `hname` (it sets `iverf=6` first).

#![allow(clippy::too_many_lines)]

use crate::endf::{rd_e, rd_i, Ctx};
use crate::farr::{F, RV};
use crate::ffmt;
use crate::fio::{fatal_runtime, getc, geti, Kind, RecW};
use crate::fmath::nint;

/// Extra words past the Fortran array sizes.
const SLACK: usize = 20000;
/// `isiza`: the size of the container array.
const ISIZA: i32 = 200_000;
/// `mult`: words of the container array for one 8-byte entry.
const MULT: i32 = 2;
/// `maxb` of `vector`, `band` and `shufl`.
const MAXB: i32 = 30000;
/// `nbmax` of `mtxdat`.
const NBMAX: i32 = 2000;
/// `nsubmx`, set in `cmatxs`.
const NSUBMX: i32 = 100;
/// `maxw`, set in `cmatxs`: the maximum size of a block.
const MAXW: i32 = 5000;

// scratch units
const NSCRT1: i32 = 10;
const NSCRT2: i32 = 11;
const NSCRT3: i32 = 12;
const NSCRT4: i32 = 13;
const NSCRT5: i32 = 14;
const NSCRT6: i32 = 15;
const NSCRT7: i32 = 16;

/// `character(8)`.
type A8 = [u8; 8];

/// The first 8 characters of `s`, blank padded.
fn a8(s: &str) -> A8 {
    let mut h = [b' '; 8];
    for (d, b) in h.iter_mut().zip(s.bytes()) {
        *d = b;
    }
    h
}

fn text(s: &[u8]) -> String {
    String::from_utf8_lossy(s).to_string()
}

/// `a(200000)`, `ia(200000)`, `ha(100000)` and `ta(100000)`, equivalenced.
/// The indices are the Fortran ones (from 1).
struct Mem(Vec<u32>);

impl Mem {
    fn a(&self, i: i32) -> f32 {
        f32::from_bits(self.0[(i - 1) as usize])
    }
    /// `a(i)=v`: rounds to 4 bytes.
    fn a_set(&mut self, i: i32, v: f64) {
        self.0[(i - 1) as usize] = (v as f32).to_bits();
    }
    fn ia(&self, i: i32) -> i32 {
        self.0[(i - 1) as usize] as i32
    }
    fn ia_set(&mut self, i: i32, v: i32) {
        self.0[(i - 1) as usize] = v as u32;
    }
    fn ta(&self, i: i32) -> A8 {
        let k = 2 * (i - 1) as usize;
        let mut h = [0; 8];
        h[..4].copy_from_slice(&self.0[k].to_le_bytes());
        h[4..].copy_from_slice(&self.0[k + 1].to_le_bytes());
        h
    }
    fn ta_set(&mut self, i: i32, v: &A8) {
        let k = 2 * (i - 1) as usize;
        self.0[k] = u32::from_le_bytes([v[0], v[1], v[2], v[3]]);
        self.0[k + 1] = u32::from_le_bytes([v[4], v[5], v[6], v[7]]);
    }
    /// Set the words `from` to the end of the Fortran array to zero.
    fn clear(&mut self, from: i32) {
        if from <= ISIZA {
            self.0[(from - 1) as usize..ISIZA as usize].fill(0);
        }
    }
    /// Write the `n` words from `from` as one unformatted record. (Every
    /// record of the module is a contiguous part of the array.)
    fn write(&self, c: &mut Ctx, unit: i32, from: i32, n: i32) {
        let n = n.max(0) as usize;
        let k = (from - 1) as usize;
        let mut r = RecW::with_len(4 * n);
        for w in &self.0[k..k + n] {
            r.b.extend_from_slice(&w.to_le_bytes());
        }
        c.io.write_rec(unit, r);
    }
    /// Read the next record of `unit` into the `n` words from `from`.
    fn read(&mut self, c: &mut Ctx, unit: i32, from: i32, n: i32) {
        let n = n.max(0) as usize;
        let k = (from - 1) as usize;
        let to = &mut self.0[k..k + n];
        c.io.read_rec_with(unit, |r| {
            if r.b.len() < 4 * n {
                fatal_runtime("Fortran runtime error: I/O past end of record on unformatted file");
            }
            for (w, s) in to.iter_mut().zip(r.b.chunks_exact(4)) {
                *w = u32::from_le_bytes([s[0], s[1], s[2], s[3]]);
            }
        });
    }
}

/// Write `n` items with a format like `('' 7d '',8x,5e12.5/(6e12.5))`:
/// `lead` and `n0` items on the first line, then `n1` items per line. The
/// `/` is done as soon as the first line is full, so there is an empty line
/// when there are exactly `n0` items.
fn put(c: &mut Ctx, unit: i32, lead: &str, n0: i32, n1: i32, n: i32, mut item: impl FnMut(i32, &mut Vec<u8>)) {
    let mut line = lead.as_bytes().to_vec();
    let n = n.max(0);
    for i in 0..n.min(n0) {
        item(i, &mut line);
    }
    c.io.write_line_bytes(unit, &line);
    if n < n0 {
        return;
    }
    let mut i = n0;
    loop {
        line.clear();
        for k in i..n.min(i + n1) {
            item(k, &mut line);
        }
        c.io.write_line_bytes(unit, &line);
        i += n1;
        if i >= n {
            return;
        }
    }
}

/// `write(unit,'(12i6)')` of the `n` integers from `from`.
fn put_ints(c: &mut Ctx, unit: i32, m: &Mem, from: i32, n: i32) {
    let mut i = 0;
    loop {
        let line: String = (i..n.min(i + 12)).map(|k| ffmt::i(m.ia(from + k), 6)).collect();
        c.io.write_line(unit, &line);
        i += 12;
        if i >= n {
            return;
        }
    }
}

/// One data record of the MATXS file: `n` reals from `from`, binary or with
/// the format `('' 7d '',1p,8x,5e12.5/(6e12.5))`.
fn put_reals(c: &mut Ctx, nmatx: i32, card: &str, m: &Mem, from: i32, n: i32) {
    if nmatx < 0 {
        m.write(c, -nmatx, from, n);
    } else if nmatx > 0 {
        let lead = format!("{card}        ");
        put(c, nmatx, &lead, 5, 6, n, |i, s| {
            s.extend_from_slice(ffmt::e1p(f64::from(m.a(from + i)), 12, 5).as_bytes());
        });
    }
}

/// `e11.0` input with the scale factor of a `1p` before it: a field with no
/// exponent is divided by ten.
fn rd_e_1p(f: &[u8]) -> f64 {
    let t: Vec<u8> = f.iter().copied().filter(|b| *b != b' ').collect();
    let has_exponent = t.iter().enumerate().any(|(i, b)| b.is_ascii_alphabetic() || (i > 0 && matches!(b, b'+' | b'-')));
    if t.is_empty() || has_exponent {
        return rd_e(f);
    }
    rd_e(&[&t[..], b"-1"].concat())
}

/// Module variables of `matxsm`.
pub struct Matxsr {
    mem: Mem,
    /// `ngen1` to `ngen8`, from index 1.
    ngen: [i32; 9],
    nmatx: i32,
    next: i32,
    icont: i32,
    iholl: i32,
    ifild: i32,
    igrup: i32,
    tuse: [A8; 2],
    ivers: i32,
    ntype: i32,
    npart: i32,
    nholl: i32,
    nmat: i32,
    length: i32,
    hprt: Vec<A8>,
    htype: Vec<A8>,
    hmatn: Vec<A8>,
    ngrp: Vec<i32>,
    jinp: Vec<i32>,
    joutp: Vec<i32>,
    matno: Vec<i32>,
    matgg: Vec<i32>,
    ning: i32,
    noutg: i32,
    hvps: Vec<A8>,
    hmtx: Vec<A8>,
    iz: i32,
    imcon: i32,
    icdat: i32,
    ijgll: i32,
    imdat: i32,
    ng2z: i32,
    lord1: i32,
    jconst: i32,
    maxord: i32,
    nritev: i32,
    nritem: i32,
    ntw: i32,
    /// `b(maxb)` of `vector`, `band` and `shufl`.
    bvec: RV,
    bband: RV,
    bshufl: RV,
}

impl Default for Matxsr {
    fn default() -> Self {
        let nul = [0u8; 8];
        let nb = MAXB as usize + SLACK;
        Matxsr {
            mem: Mem(vec![0; ISIZA as usize + SLACK]),
            ngen: [0; 9],
            nmatx: 0,
            next: 0,
            icont: 0,
            iholl: 0,
            ifild: 0,
            igrup: 0,
            tuse: [nul; 2],
            ivers: 0,
            ntype: 0,
            npart: 0,
            nholl: 0,
            nmat: 0,
            length: 0,
            hprt: vec![nul; 11],
            htype: vec![nul; 11],
            hmatn: vec![nul; 251],
            ngrp: vec![0; 11],
            jinp: vec![0; 11],
            joutp: vec![0; 11],
            matno: vec![0; 251],
            matgg: vec![0; 251],
            ning: 0,
            noutg: 0,
            hvps: vec![nul; 3001],
            hmtx: vec![nul; 3001],
            iz: 0,
            imcon: 0,
            icdat: 0,
            ijgll: 0,
            imdat: 0,
            ng2z: 0,
            lord1: 0,
            jconst: 0,
            maxord: 0,
            nritev: 0,
            nritem: 0,
            ntw: 0,
            bvec: RV::new(nb),
            bband: RV::new(nb),
            bshufl: RV::new(nb),
        }
    }
}

impl Matxsr {
    pub fn new() -> Self {
        Self::default()
    }

    /// Produce a MATXS interface file from GROUPR and GAMINR output.
    pub fn matxsr(&mut self, c: &mut Ctx) {
        //--initialize.
        let time = c.timer();
        c.io.so(&format!(
            "\n matxsr...produce a matxs format output file{}{}s",
            " ".repeat(25),
            ffmt::f(time, 8, 1)
        ));
        c.io.se(&format!("\n matxsr...{}{}s", " ".repeat(59), ffmt::f(time, 8, 1)));

        //--read users input/output unit numbers.
        let v = c.io.input.read(&[Kind::Int; 9]);
        self.ngen[1] = geti(&v[0], 0);
        self.ngen[2] = geti(&v[1], 0);
        self.nmatx = geti(&v[2], 0);
        for i in 3..=8 {
            self.ngen[i] = geti(&v[i], 0);
        }
        let row = |label: &str, v: i32| format!(" {label:.<38} {}", ffmt::i(v, 10));
        let g = self.ngen;
        c.io.so(&format!(
            "\n{}\n{}\n{}",
            row("input gendf unit ", g[1]),
            row("input gamout unit ", g[2]),
            row("output matxs unit ", self.nmatx)
        ));
        if g[3] != 0 {
            for (label, u) in [
                ("incident proton unit ", g[3]),
                ("incident deuteron unit ", g[4]),
                ("incident triton unit ", g[5]),
                ("incident he3 unit ", g[6]),
                ("incident alpha unit ", g[7]),
                ("photonuclear unit ", g[8]),
            ] {
                c.io.so(&row(label, u));
            }
        }
        for u in &g[1..] {
            c.openz(*u, 0);
        }
        c.openz(self.nmatx, 1);
        c.openz(-NSCRT2, 1);
        c.openz(-NSCRT3, 1);
        c.openz(-NSCRT6, 1);

        //--user input for file identification
        let v = c.io.input.read(&[Kind::Int, Kind::Char(16)]);
        self.ivers = geti(&v[0], 0);
        let word = getc(&v[1], 16, "                ").into_bytes();
        for (t, w) in self.tuse.iter_mut().zip(word.chunks_exact(8)) {
            t.copy_from_slice(w);
        }
        c.io.so(&format!(
            "{}\n user id .............................. {}{}",
            row("file version number ", self.ivers),
            text(&self.tuse[0]),
            text(&self.tuse[1])
        ));

        //--generate matxs file
        self.cmatxs(c);

        //--finished
        c.closz(self.nmatx);
        for u in &g[1..] {
            c.closz(*u);
        }
        c.closz(-NSCRT2);
        c.closz(-NSCRT3);
        c.closz(-NSCRT6);
        let time = c.timer();
        c.io.so(&format!("{}{}s\n {}", " ".repeat(69), ffmt::f(time, 8, 1), "*".repeat(77)));
    }

    /// Write the MATXS interface file to nmatx.
    fn cmatxs(&mut self, c: &mut Ctx) {
        self.maxord = 5;

        //--read user input
        self.ruinm(c);

        //--initiate reformatting of data
        self.mtxdat(c);
        c.repoz(-NSCRT2);
        c.repoz(-NSCRT3);
        c.repoz(-NSCRT6);

        //--point to scratch area
        let nmatx = self.nmatx;
        let (npart, ntype, nmat) = (self.npart, self.ntype, self.nmat);
        let iscrt = (self.next / 2) * 2 + 1;
        let iscrh = (iscrt - 1) / MULT + 1;

        //--write file identification to nmatx
        // (the Fortran does not set ha(iscrh), the file name of a binary
        // file: it has the name of the last material there)
        let tuse = self.tuse;
        let m = &mut self.mem;
        m.ta_set(iscrh + 1, &tuse[0]);
        m.ta_set(iscrh + 2, &tuse[1]);
        m.ia_set(iscrt + 3 * MULT, self.ivers);
        if nmatx < 0 {
            m.write(c, -nmatx, iscrt, 3 * MULT + 1);
        }
        if nmatx > 0 {
            let line = [b" 0v   matxs *", &tuse[0][..], &tuse[1], b"*", ffmt::i(self.ivers, 6).as_bytes()].concat();
            c.io.write_line_bytes(nmatx, &line);
        }

        //--write file control record to nmatx
        m.ia_set(self.icont + 4, MAXW);
        m.ia_set(self.icont + 5, self.length + 5 + npart);
        if nmatx < 0 {
            m.write(c, -nmatx, self.icont, 6);
        }
        if nmatx > 0 {
            let mut line = " 1d   ".to_string();
            for i in 0..6 {
                line.push_str(&ffmt::i(m.ia(self.icont + i), 6));
            }
            c.io.write_line(nmatx, &line);
        }

        //--write set hollerith id to nmatx
        let ihholl = (self.iholl - 1) / MULT;
        if nmatx < 0 {
            m.write(c, -nmatx, ihholl * MULT + 1, MULT * self.nholl);
        }
        if nmatx > 0 {
            put(c, nmatx, " 2d ", 0, 9, self.nholl, |i, s| s.extend_from_slice(&m.ta(ihholl + 1 + i)));
        }

        //--write file data
        let ndr = npart + ntype + nmat;
        let nir = npart + 2 * ntype + 2 * nmat;
        let ihfild = (self.ifild - 1) / MULT;
        if nmatx < 0 {
            m.write(c, -nmatx, self.ifild, ndr * MULT + nir);
        }
        if nmatx > 0 {
            put(c, nmatx, " 3d     ", 8, 9, ndr, |i, s| s.extend_from_slice(&m.ta(ihfild + 1 + i)));
            put_ints(c, nmatx, m, self.ifild + ndr * MULT, nir);
        }

        //--write group structures
        let mut lout = self.igrup;
        for i in 1..=npart {
            let nwds = m.ia(self.ifild - 1 + ndr * MULT + i) + 1;
            put_reals(c, nmatx, " 4d ", m, lout, nwds);
            lout += nwds;
        }

        //--loop over materials
        for j in 1..=nmat {
            //--copy material control
            let imatc = iscrt;
            let nsubj = m.ia(self.ifild - 1 + ndr * MULT + npart + 2 * ntype + j);
            let nwds = MULT + 1 + 6 * nsubj;
            m.read(c, NSCRT6, imatc, nwds);
            if nmatx < 0 {
                m.write(c, -nmatx, imatc, nwds);
            }
            if nmatx > 0 {
                let name = m.ta((imatc - 1) / MULT + 1);
                let awr = ffmt::e1p(f64::from(m.a(imatc + MULT)), 12, 5);
                c.io.write_line_bytes(nmatx, &[b" 5d ", &name[..], awr.as_bytes()].concat());
                for i in 1..=nsubj {
                    let ll = imatc + MULT + 1 + 6 * (i - 1);
                    let mut line = ffmt::e1p(f64::from(m.a(ll)), 12, 5);
                    line.push_str(&ffmt::e1p(f64::from(m.a(ll + 1)), 12, 5));
                    for k in 2..=5 {
                        line.push_str(&ffmt::i(m.ia(ll + k), 6));
                    }
                    c.io.write_line(nmatx, &line);
                }
            }
            self.next = imatc + nwds + MULT - 1;

            //--loop over all submaterials
            for ij in 1..=nsubj {
                let loc = imatc + MULT + 6 * (ij - 1);
                let itype = m.ia(loc + 3) as usize;
                let n1d = m.ia(loc + 4);
                let n2d = m.ia(loc + 5);
                let ning = self.ngrp[self.jinp[itype] as usize];
                let noutg = self.ngrp[self.joutp[itype] as usize];
                self.ning = ning;
                self.noutg = noutg;
                if n1d != 0 {
                    //--copy vector control
                    let ivcon = self.next;
                    let nwds = (MULT + 2) * n1d;
                    let ihvcon = (ivcon - 1) / MULT;
                    m.read(c, NSCRT2, ivcon, nwds);
                    if nmatx < 0 {
                        m.write(c, -nmatx, ivcon, nwds);
                    } else if nmatx > 0 {
                        put(c, nmatx, " 6d     ", 8, 9, n1d, |i, s| s.extend_from_slice(&m.ta(ihvcon + 1 + i)));
                        put_ints(c, nmatx, m, ivcon + n1d * MULT, 2 * n1d);
                    }
                    let ivdat = ivcon + nwds;

                    //--copy vector partial blocks
                    let mut nwds = 0;
                    for l in 1..=n1d {
                        let loc = ivcon - 1 + MULT * n1d + l;
                        let nw = m.ia(loc + n1d) - m.ia(loc) + 1;
                        if nwds + nw >= MAXW {
                            m.read(c, NSCRT3, ivdat, nwds);
                            put_reals(c, nmatx, " 7d ", m, ivdat, nwds);
                            nwds = 0;
                        }
                        nwds += nw;
                    }
                    if nwds > 0 {
                        m.read(c, NSCRT3, ivdat, nwds);
                        put_reals(c, nmatx, " 7d ", m, ivdat, nwds);
                    }
                }

                //--loop over matrix blocks
                if n2d != 0 {
                    let imcon = self.next;
                    let nwmcr = MULT + 2 + 2 * noutg;
                    let icdat = imcon + nwmcr;
                    let imdat = icdat + noutg + ning;
                    self.imcon = imcon;
                    self.icdat = icdat;
                    self.imdat = imdat;
                    for _ in 1..=n2d {
                        //--copy matrix control record
                        m.read(c, NSCRT2, imcon, nwmcr);
                        if nmatx < 0 {
                            m.write(c, -nmatx, imcon, nwmcr);
                        } else if nmatx > 0 {
                            let name = m.ta((imcon - 1) / MULT + 1);
                            c.io.write_line_bytes(nmatx, &[b" 8d     ", &name[..]].concat());
                            put_ints(c, nmatx, m, imcon + MULT, nwmcr - MULT);
                        }

                        //--copy matrix sub-blocks
                        let loc = imcon + MULT + 1;
                        let lord = m.ia(loc - 1);
                        self.jconst = m.ia(loc);
                        if lord != 0 {
                            let mut nwds = 0;
                            for jj in 1..=noutg {
                                let nw = m.ia(loc + jj);
                                if nwds + nw * lord >= MAXW && nwds > 0 {
                                    m.read(c, NSCRT3, imdat, nwds);
                                    put_reals(c, nmatx, " 9d ", m, imdat, nwds);
                                    nwds = 0;
                                }
                                nwds += nw * lord;
                            }
                            if nwds > 0 {
                                m.read(c, NSCRT3, imdat, nwds);
                                put_reals(c, nmatx, " 9d ", m, imdat, nwds);
                            }
                        }
                        if self.jconst > 0 {
                            let nwdc = noutg + self.jconst;
                            m.read(c, NSCRT3, icdat, nwdc);
                            put_reals(c, nmatx, "10d ", m, icdat, nwdc);
                        }
                    }
                }
            }
        }
    }

    /// Read user input.
    fn ruinm(&mut self, c: &mut Ctx) {
        //--read file control parameters
        let v = c.io.input.read(&[Kind::Int; 4]);
        self.npart = geti(&v[0], self.npart);
        self.ntype = geti(&v[1], self.ntype);
        self.nholl = geti(&v[2], self.nholl);
        self.nmat = geti(&v[3], self.nmat);
        let (npart, ntype, nmat) = (self.npart, self.ntype, self.nmat);
        let row = |label: &str, v: i32| format!(" {label:.<38} {}", ffmt::i(v, 10));
        c.io.so(&format!(
            "{}\n{}\n{}\n{}\n{}",
            row("npart ", npart),
            row("ntype ", ntype),
            row("nholl ", self.nholl),
            row("nmat ", nmat),
            row("maxw ", MAXW)
        ));

        //--load file identification record
        let lim = 9;
        self.icont = 1;
        self.next = self.icont + 6;
        let m = &mut self.mem;
        for (i, v) in [npart, ntype, self.nholl * lim, nmat, 0, 0].into_iter().enumerate() {
            m.ia_set(self.icont + i as i32, v);
        }

        //--read and load hollerith set identification
        c.io.so("\n set identification\n ------------------");
        self.iholl = self.next;
        self.next = self.iholl + self.nholl * MULT * lim;
        for i in 1..=self.nholl {
            let v = c.io.input.read(&[Kind::Char(72)]);
            let t = getc(&v[0], 72, &" ".repeat(72));
            let loc = (self.iholl - 1) / MULT + lim * (i - 1);
            for (j, w) in t.as_bytes().chunks_exact(8).take(9).enumerate() {
                m.ta_set(loc + 1 + j as i32, w.try_into().unwrap());
            }
            c.io.so(&format!("      {}", t));
        }
        self.nholl *= lim;

        // a list of character(8) values: a null value keeps the old one
        let names = |c: &mut Ctx, n: i32, to: &mut [A8]| {
            let v = c.io.input.read(&vec![Kind::Char(8); n.max(0) as usize]);
            for (i, v) in v.iter().enumerate() {
                if v.is_some() {
                    to[i + 1] = a8(&getc(v, 8, ""));
                }
            }
        };
        let ints = |c: &mut Ctx, n: i32, to: &mut [i32]| {
            let v = c.io.input.read(&vec![Kind::Int; n.max(0) as usize]);
            for (i, v) in v.iter().enumerate() {
                to[i + 1] = geti(v, to[i + 1]);
            }
        };
        let list = |v: &[A8]| v.iter().map(|h| text(h)).collect::<Vec<_>>();
        let row10 = |v: &[i32]| v.iter().map(|k| ffmt::i(*k, 10)).collect::<String>();
        let (np, nt) = (npart.max(0) as usize, ntype.max(0) as usize);

        //--read particle identifiers
        names(c, npart, &mut self.hprt);
        // 5(a8,2x), and the same again for more particles
        let h = list(&self.hprt[1..=np]);
        let h: Vec<String> = h.chunks(5).map(|l| l.join("  ")).collect();
        c.io.so(&format!("\n names of particles ...................       {}", h.join("\n")));

        //--read number of groups for each particle
        ints(c, npart, &mut self.ngrp);
        c.io.so(&format!(" no. groups for each particle .........   {}", row10(&self.ngrp[1..=np])));

        //--read hollerith names for data types
        names(c, ntype, &mut self.htype);
        c.io.so(&format!(" names of data types ..................       {}", list(&self.htype[1..=nt]).join("  ")));

        //--read input and output particles for data types
        ints(c, ntype, &mut self.jinp);
        ints(c, ntype, &mut self.joutp);
        c.io.so(&format!(" input particles ......................   {}", row10(&self.jinp[1..=nt])));
        c.io.so(&format!(" output particles .....................   {}", row10(&self.joutp[1..=nt])));

        //--read in material names and id numbers
        for i in 1..=nmat.max(0) as usize {
            let v = c.io.input.read(&[Kind::Char(8), Kind::Int, Kind::Int]);
            if v[0].is_some() {
                self.hmatn[i] = a8(&getc(&v[0], 8, ""));
            }
            self.matno[i] = geti(&v[1], self.matno[i]);
            self.matgg[i] = geti(&v[2], 0);
            if self.matgg[i] == 0 {
                self.matgg[i] = 100 * (self.matno[i] / 100);
            }
        }

        //--set up file data record
        self.ifild = self.next;
        let ndr = npart + ntype + nmat;
        let nwds = ndr * MULT + 2 * ntype + 2 * nmat + npart;
        self.next = self.ifild + ((nwds + 1) / 2) * 2;
        let mut loc = (self.ifild - 1) / MULT;
        for (n, h) in [(npart, &self.hprt), (ntype, &self.htype), (nmat, &self.hmatn)] {
            for i in 1..=n {
                m.ta_set(loc + i, &h[i as usize]);
            }
            loc += n;
        }
        let mut loc = self.ifild - 1 + ndr * MULT;
        for (n, v) in [(npart, &self.ngrp), (ntype, &self.jinp), (ntype, &self.joutp)] {
            for i in 1..=n {
                m.ia_set(loc + i, v[i as usize]);
            }
            loc += n;
        }
    }

    /// Process the data of all materials and write it to scratch tapes.
    fn mtxdat(&mut self, c: &mut Ctx) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let mut b = RV::new(NBMAX as usize + SLACK);
        let eps = 1.0e-6f64;
        let (npart, ntype, nmat) = (self.npart, self.ntype, self.nmat);
        let hnt = a8("n");
        let hgm = a8("g");
        let hprot = a8("p");
        let hdeut = a8("d");
        let htrit = a8("t");
        let hhe3 = a8("h");
        let halph = a8("a");
        let hgsct = a8("gscat");
        let hgg = a8("gg");
        let hnthr = a8("ntherm");
        let (mtt1, mtt2) = (221, 250);
        let lz = 6;

        //--assign storage for group structure records
        let mut ngpb = 0;
        for i in 1..=npart as usize {
            ngpb += self.ngrp[i] + 1;
        }
        self.igrup = self.next;
        self.next = self.igrup + ((ngpb - 1) / 2 + 1) * 2;

        //--choose input file to read group structures
        //--for now, all particles are assumed to use the neutron structure
        //--this is a limitation of the current implementation in groupr
        let mut nin = [1, 3, 4, 5, 6, 7, 8, 2].into_iter().map(|k| self.ngen[k]).find(|u| *u != 0).unwrap_or(0);
        if nin == 0 {
            c.error("mtxdat", "input error (nin=0)", " ");
        }

        //--read head record and store groups bounds
        c.repoz(nin);
        c.tpidio(nin, 0, 0, &mut b.all(), &mut nb, &mut nw);
        c.mfh = 0;
        while c.mfh == 0 || c.mth == 0 {
            c.contio(nin, 0, 0, &mut b.all(), &mut nb, &mut nw);
        }
        let nz = c.l2h;
        self.ntw = c.n2h;
        self.lst1io(c, nin, &mut b.all(), &mut nb, &mut nw);
        let (ng1, ng2) = (c.l1h, c.l2h);
        let iqd = 1 + 6 + self.ntw + nz;
        let iqg = iqd + ng1 + 1;
        let mut ndex = self.igrup;
        for ip in 1..=npart as usize {
            let (n, from) = if ip == 1 || self.hprt[ip] != hgm { (ng1 + 1, iqd) } else { (ng2 + 1, iqg) };
            for i in 1..=n {
                self.mem.a_set(ndex + n - i, b[from - 1 + i]);
            }
            ndex += n;
        }

        //--material loop
        let nwmc = ((2 * MULT + 6 * NSUBMX - 1) / 2 + 1) * 2;
        let imatc = self.next;
        self.next = imatc + nwmc;
        let mut loca = 0;
        self.length = 0;
        c.io.so("\n");
        let mut awr = 0.0f64;
        let mut temp;
        let mut mfm = 0;
        for im in 1..=nmat as usize {
            for k in 1..=nwmc {
                self.mem.a_set(k - 1 + imatc, 0.0);
            }
            self.mem.ta_set((imatc - 1) / MULT + 1, &self.hmatn[im]);
            let mut isubm = 0;
            let mut locs = 0;

            //--data type loop
            for i in 1..=ntype as usize {
                let htyp = self.htype[i];
                let mut imat = self.matno[im];
                if htyp == hgsct {
                    imat = self.matgg[im];
                    if self.hmatn[im].starts_with(b"fm") {
                        imat = 9920;
                    }
                }
                let ip1 = self.jinp[i] as usize;
                let ip2 = self.joutp[i] as usize;
                self.ning = self.ngrp[ip1];
                self.noutg = self.ngrp[ip2];

                //--choose input unit and data files for this data type
                // (an unknown particle keeps the unit and the matrix file
                // of the last data type)
                let (h1, h2) = (self.hprt[ip1], self.hprt[ip2]);
                for (h, k) in [(hnt, 1), (hgm, 8), (hprot, 3), (hdeut, 4), (htrit, 5), (hhe3, 6), (halph, 7)] {
                    if h1 == h {
                        nin = self.ngen[if k == 8 && htyp == hgsct { 2 } else { k }];
                    }
                }
                c.repoz(nin);
                let sign = if nin < 0 { -1 } else { 1 };
                let nscr = sign * NSCRT1;
                let nref = sign * NSCRT5;
                c.openz(nscr, 1);
                c.openz(nref, 1);
                let mut mfv = 3;
                if ip1 != ip2 {
                    mfv = 0;
                }
                if h2 == hgm && htyp != hgg {
                    mfv = 13;
                }
                if h1 == hgm && htyp == hgsct {
                    mfv = 23;
                }
                if mfv != 0 {
                    mfm = mfv + 3;
                }
                for (h, mf) in [(hnt, 6), (hprot, 21), (hdeut, 22), (htrit, 23), (hhe3, 24), (halph, 25)] {
                    if h2 == h {
                        mfm = mf;
                    }
                }
                if h2 == hgm && htyp == hgg {
                    mfm = 16;
                }
                let hp = h1[0];

                //--find the material
                c.tpidio(nin, 0, 0, &mut b.all(), &mut nb, &mut nw);
                findg(c, imat, 1, 451, nin);

                //--read head record for material
                c.contio(nin, 0, 0, &mut b.all(), &mut nb, &mut nw);
                let ll = 1 + 6;
                if i == 1 {
                    awr = c.c2h;
                }
                let nsigz = c.l2h;
                self.ntw = c.n2h;
                c.nsh = 1;
                self.lst1io(c, nin, &mut b.at(ll), &mut nb, &mut nw);
                temp = c.c1h;
                let ns = nsigz.max(0) as usize;
                let mut sigz = vec![0.0f64; ns + 1];
                for k in 1..=ns {
                    sigz[k] = b[k as i32 + lz + self.ntw - 1 + ll];
                }
                let mut itemp = 1;

                //--loop over temperatures
                loop {
                    //--copy this material to scratch files
                    // label 320
                    c.repoz(nscr);
                    let iref = if itemp == 1 { nref } else { 0 };
                    c.repoz(iref);
                    c.nsh = 0;
                    c.nsc = 0;
                    c.amend(nscr, iref);
                    let mut noned = vec![0i32; ns.max(1) + 1];
                    let mut ntwod = vec![0i32; ns.max(1) + 1];
                    loop {
                        // label 340
                        c.contio(nin, 0, 0, &mut b.all(), &mut nb, &mut nw);
                        if c.math <= 0 {
                            break;
                        }
                        if c.mfh == 0 || c.mth == 0 {
                            continue;
                        }
                        let nl = c.l1h;
                        let nz = c.l2h;
                        let ng = c.n2h;
                        c.listio(nin, 0, 0, &mut b.at(ll), &mut nb, &mut nw);
                        let (mfh, mth) = (c.mfh, c.mth);
                        // only the last group is there, and it is zero
                        let empty = c.l1h == 2 && c.n2h == ng && b[ll + 6 + nl * nz].abs() < eps;
                        let thermal = (mtt1..=mtt2).contains(&mth);
                        let skip = empty
                            || (htyp == hnthr) != thermal
                            || (htyp == hnthr && mfh >= 90)
                            || (!(mfv == 3 && mfh > 90)
                                && mfh != mfv
                                && mfh != mfv + 2
                                && mfh != mfm
                                && mfh != mfm + 1);
                        if skip {
                            // label 420
                            c.tosend(nin, 0, 0, &mut b.all());
                            continue;
                        }
                        // label 365
                        for mz in 1..=ns.min(nz.max(0) as usize) {
                            if mfh <= 90 && mfh != mfv {
                                if mfh == mfv + 2 {
                                    // search for delayed fission neutrons
                                    if mth == 455 {
                                        noned[mz] += 1;
                                    }
                                } else {
                                    // matrices (2-d arrays)
                                    if mfh == mfm {
                                        ntwod[mz] += 1;
                                    }
                                    if mfh == 17 && mfm == 16 {
                                        ntwod[mz] += 1;
                                    }
                                }
                            } else if mfh <= 90 && mth == 1 {
                                // flux and ntot for all l-orders
                                noned[mz] += 2 * nl;
                            } else if mfh <= 90 && mth == 501 {
                                // flux and gtot
                                noned[mz] += 2;
                            } else {
                                // other vector partials (the Fortran adds 3
                                // for mf2, but mfv is never 2)
                                noned[mz] += 1;
                            }
                        }
                        c.contio(0, nscr, iref, &mut b.all(), &mut nb, &mut nw);
                        c.listio(0, nscr, iref, &mut b.at(ll), &mut nb, &mut nw);
                        c.tosend(nin, nscr, iref, &mut b.all());
                    }
                    // label 430
                    c.amend(nscr, iref);
                    c.atend(nscr, iref);
                    if noned[1] <= 0 && ntwod[1] <= 0 {
                        //--no data found
                        let strng = format!(
                            "no data for itype={} mat={} itemp={}",
                            ffmt::i(i as i32, 2),
                            ffmt::i(imat, 4),
                            ffmt::i(itemp, 1)
                        );
                        c.mess("mtxdat", &strng, " ");
                    }

                    //--label what we are now doing
                    if itemp == 1 {
                        let sec = c.timer();
                        c.io.so(&format!(
                            "          doing {} for {} ... {}s",
                            text(&self.hmatn[im]),
                            text(&htyp),
                            ffmt::f(sec, 7, 1)
                        ));
                    }

                    //--loop over sigzeroes for this mat and temperature
                    for isigz in 1..=ns {
                        c.repoz(nscr);
                        let iref = if isigz == 1 && itemp == 1 { 0 } else { nref };
                        c.repoz(iref);
                        self.iz = isigz as i32;
                        let mut n1d = noned[isigz];
                        self.nritev = 0;
                        let n2d = ntwod[isigz];
                        self.nritem = 0;
                        if n1d == 0 && n2d == 0 {
                            continue;
                        }

                        //--produce vector cross sections
                        if n1d != 0 {
                            self.vector(c, mfv, hp, &mut n1d, nscr, iref);
                        }

                        //--produce matrix cross sections
                        if n2d != 0 {
                            self.matrix(c, mfm, hp, n2d, nscr, iref);
                        }

                        //--enter submaterial data into material control
                        isubm += 1;
                        if isubm > NSUBMX {
                            c.error("mtxdat", "too many submaterials", " ");
                        }
                        let imloc = imatc + MULT + 6 * (isubm - 1);
                        self.mem.a_set(imloc + 1, temp);
                        self.mem.a_set(imloc + 2, sigz[isigz]);
                        self.mem.ia_set(imloc + 3, i as i32);
                        self.mem.ia_set(imloc + 4, n1d);
                        self.mem.ia_set(imloc + 5, n2d);
                        self.mem.ia_set(imloc + 6, locs);
                        locs += self.nritev + self.nritem;
                    }

                    //--next temperature
                    // label 300
                    c.contio(nin, 0, 0, &mut b.all(), &mut nb, &mut nw);
                    if c.math != imat {
                        break;
                    }
                    itemp += 1;
                    if c.mfh != 1 || c.mth != 451 {
                        c.listio(nin, 0, 0, &mut b.at(ll), &mut nb, &mut nw);
                        temp = c.c1h;
                        while nb != 0 {
                            c.moreio(nin, 0, 0, &mut b.at(ll), &mut nb, &mut nw);
                        }
                    } else {
                        self.ntw = c.n2h;
                        self.lst1io(c, nin, &mut b.at(ll), &mut nb, &mut nw);
                        temp = c.c1h;
                    }
                }

                //--close the scratch files
                // label 475
                c.closz(nref);
                c.closz(nscr);
            }

            //--write material control and continue material loop
            self.mem.a_set(imatc + MULT, awr);
            self.mem.write(c, NSCRT6, imatc, MULT + 1 + 6 * isubm);
            let loc = self.ifild - 1 + (npart + ntype + nmat) * MULT + npart + 2 * ntype + im as i32;
            self.mem.ia_set(loc, isubm);
            self.mem.ia_set(loc + nmat, loca);
            loca += 1 + locs;
            self.length += 1 + locs;
        }

        //--finished
        self.next = imatc;
    }

    /// Load vector control and vector cross sections onto scratch files.
    fn vector(&mut self, c: &mut Ctx, mfd: i32, hp: u8, n1d: &mut i32, nscr: i32, iref: i32) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let stol = 1.0e-3f64;
        let small = 1.0e-30f64;
        let (ning, noutg, iz) = (self.ning, self.noutg, self.iz);
        let m = &mut self.mem;
        let b = &mut self.bvec;
        let hvps = &mut self.hvps;
        let hpc = hp as char;

        //--initialize.
        // k004, k103, ..., k016: the sum of a set of levels is there
        let mut seen = [false; 7];
        const SUMS: [(i32, i32, i32); 7] = [
            (4, 50, 91),
            (103, 600, 649),
            (104, 650, 699),
            (105, 700, 749),
            (106, 750, 799),
            (107, 800, 849),
            (16, 875, 891),
        ];
        let lz = 6;
        let mut n1i = 0;
        let ivcon = self.next;
        let ivdat = ivcon + (((3 + MULT) * *n1d - 1) / 2 + 1) * 2;
        m.clear(ivcon);

        //--read input data
        c.repoz(nscr);
        c.repoz(iref);
        c.contio(nscr, 0, 0, &mut b.all(), &mut nb, &mut nw);
        if iref != 0 {
            c.contio(iref, 0, 0, &mut b.all(), &mut nb, &mut nw);
        }
        let mut ig = ning;
        let (mut igr, mut igw, mut nl, mut nz) = (0, 0, 0, 0);
        let (mut loc, mut idref) = (1, 1);

        loop {
            // label 115
            if ig >= ning {
                //--set up next reaction
                c.contio(nscr, 0, 0, &mut b.all(), &mut nb, &mut nw);
                if c.math <= 0 {
                    break;
                }
                if c.mfh == 0 || c.mth == 0 {
                    continue;
                }
                if c.mfh == 12 {
                    c.mfh = 13;
                }
                let skip = c.mfh <= 1 || {
                    nl = c.l1h;
                    nz = c.l2h;
                    nz < iz || (c.mfh != mfd + 2 && c.mfh != mfd && c.mfh <= 90)
                };
                if skip {
                    // label 145
                    c.tosend(nscr, 0, 0, &mut b.all());
                    continue;
                }
                let izam = if c.mfh > 90 { nint(c.c2h) } else { 0 };
                if c.mfh == mfd + 2 {
                    // delayed fission chi
                    n1i += 1;
                    hvps[n1i as usize] = a8("chid");
                } else if c.mth == 1 {
                    // flux and total cross section
                    let ltot = c.l1h;
                    for i in 1..=ltot {
                        let l = ffmt::i(i - 1, 1);
                        hvps[i as usize] = a8(&format!("{hpc}wt{l}"));
                        hvps[(i + ltot) as usize] = a8(&format!("{hpc}tot{l}"));
                    }
                    n1i += 2 * ltot;
                } else if c.mth == 501 {
                    // label 130
                    hvps[1] = a8("gwt0");
                    hvps[2] = a8("gtot0");
                    n1i += 2;
                } else {
                    // label 134
                    if c.mth == 2 && hp != b'n' {
                        hvps[1] = a8(&format!("{hpc}wt0"));
                        hvps[2] = a8(&format!("{hpc}tot0"));
                        n1i += 2;
                    }
                    // other vector partials (including delayed nu)
                    n1i += 1;
                    // find the hollerith identifier
                    hvps[n1i as usize] = hname(c, hp, c.mth, c.n1h, izam);
                }
                // label 140
                if iref != 0 {
                    findg(c, c.math, c.mfh, c.mth, iref);
                    c.contio(iref, 0, 0, &mut b.all(), &mut nb, &mut nw);
                }
                // label 150
                ig = 0;
                igr = 0;
                igw = 0;
            }

            //--read data for this group
            // label 155
            if iref == 0 || ig <= igr {
                c.listio(nscr, 0, 0, &mut b.all(), &mut nb, &mut nw);
                if c.mfh == 12 {
                    c.mfh = 13;
                }
                ig = c.n2h;
                loc = 1 + nw;
                while nb != 0 {
                    if loc + 302 > MAXB {
                        c.error("vector", "exceeded input data array size", " ");
                    }
                    c.moreio(nscr, 0, 0, &mut b.at(loc), &mut nb, &mut nw);
                    if c.mfh == 12 {
                        c.mfh = 13;
                    }
                    loc += nw;
                }
            }
            if iref != 0 && igr <= ig {
                idref = loc;
                c.listio(iref, 0, 0, &mut b.at(idref), &mut nb, &mut nw);
                igr = c.n2h;
                loc += nw;
                while nb != 0 {
                    if loc + 302 > MAXB {
                        c.error("vector", "exceeded input data array size", " ");
                    }
                    c.moreio(iref, 0, 0, &mut b.at(loc), &mut nb, &mut nw);
                    loc += nw;
                }
            }

            if c.mfh == mfd + 2 {
                //--delayed fission spectrum(chi)
                let ng2 = c.l1h;
                let ig2lo = c.l2h;
                for i in 2..=ng2 {
                    let jg2 = noutg + 1 - ig2lo - i + 2;
                    let lout = ivdat - 1 + (n1i - 1) * ning + jg2;
                    let lin = lz + nl * (i - 1);
                    for j in 1..=nl {
                        m.a_set(lout, b[j + lin] + f64::from(m.a(lout)));
                    }
                }
                continue;
            }

            //--all other reactions
            // label 300
            let mth = c.mth;
            if mth == 1 || mth == 501 {
                // flux and total cross section
                for il in 1..=nl {
                    // flux
                    m.a_set(ivdat + il * ning - ig, b[lz + nl * (iz - 1) + il]);
                    // total cross sections
                    if iref == 0 || ig <= igr {
                        m.a_set(ivdat + (nl + il) * ning - ig, b[lz + nz * nl + nl * (iz - 1) + il]);
                    }
                    if iref != 0 && igr <= ig {
                        let lout = ivdat + (nl + il) * ning - igr;
                        let r = b[idref - 1 + lz + nz * nl + il];
                        m.a_set(lout, f64::from(m.a(lout)) - r);
                        let x = f64::from(m.a(lout)).abs();
                        if x >= stol * r {
                            igw = 1;
                        }
                        if x < stol * r && igw > 0 {
                            m.a_set(lout, 0.0);
                        }
                    }
                }
                continue;
            }
            if mth == 2 && hp != b'n' {
                // charged-particle elastic and flux
                let lout = ivdat + ning - ig;
                let lin = lz + nl * (iz - 1) + 1;
                m.a_set(lout, b[lin]);
                m.a_set(lout + ning, b[lin + nl * nz]);
                m.a_set(lout + 2 * ning, b[lin + nl * nz]);
                continue;
            }
            if iref == 0 || ig <= igr {
                let lin = lz + nl * (nz + iz - 1) + 1;
                m.a_set(ivdat + n1i * ning - ig, b[lin]);
                // for a charged particle, add up the total
                if hp != b'n' && hp != b'g' && mth != 500 && !(201..=207).contains(&mth) {
                    let mut part = false;
                    for (s, (sum, lo, hi)) in seen.iter_mut().zip(SUMS) {
                        *s = *s || mth == sum;
                        part = *s && (lo..=hi).contains(&mth);
                        if part {
                            break;
                        }
                    }
                    if !part {
                        let lout = ivdat + 2 * ning - ig;
                        m.a_set(lout, f64::from(m.a(lout)) + b[lin]);
                    }
                }
            }
            // label 310
            if iref == 0 || igr > ig {
                continue;
            }
            let lout = ivdat + n1i * ning - igr;
            let r = b[idref - 1 + lz + nl * nz + 1];
            m.a_set(lout, f64::from(m.a(lout)) - r);
            if f64::from(m.a(lout)).abs() < stol * r {
                m.a_set(lout, 0.0);
            }
        }

        //--add up separate contributions to production reactions
        // label 410
        loop {
            let same = |i: i32| (1..i).find(|j| hvps[*j as usize] == hvps[i as usize]).map(|j| (i, j));
            let Some((n1i, n1j)) = (1..=*n1d).rev().find_map(same) else { break };
            for k in 1..=ning {
                let lout = ivdat + n1j * ning - k;
                let lin = ivdat + n1i * ning - k;
                m.0[(lout - 1) as usize] = (m.a(lout) + m.a(lin)).to_bits();
            }
            if n1i != *n1d {
                let k = (ivdat + (n1i - 1) * ning - 1) as usize;
                let (n, move_) = (ning as usize, ((*n1d - n1i) * ning) as usize);
                m.0.copy_within(k + n..k + n + move_, k);
                hvps.copy_within(n1i as usize + 1..=*n1d as usize, n1i as usize);
            }
            *n1d -= 1;
        }
        let n1d = *n1d;

        //--output the vector data to the scratch files
        let mut ndex = ivdat;
        let mut mdex = ivdat;
        for i in 1..=n1d {
            //--calculate nfg and nlg
            let used = |k: &i32| f64::from(m.a(ndex - 1 + k)).abs() >= small;
            //--if entire partial is zero, keep group 1 only
            let nfg = (1..=ning).find(used).unwrap_or(1);
            let nlg = (1..=ning).rev().find(used).unwrap_or(1);

            //--crunch data using nfg and nlg
            let k = (ndex - 1 + nfg - 1) as usize;
            m.0.copy_within(k..k + (nlg - nfg + 1) as usize, (mdex - 1) as usize);
            mdex += nlg - nfg + 1;
            ndex += ning;

            //--write vector control data
            m.ta_set((ivcon - 1) / MULT + i, &hvps[i as usize]);
            m.ia_set(ivcon + n1d * MULT - 1 + i, nfg);
            m.ia_set(ivcon + n1d * MULT + n1d - 1 + i, nlg);
        }

        //--write vector blocks to nscrt3
        let mut nwds = 0;
        let mut ivnow = ivdat;
        for i in 1..=n1d {
            let loc = ivcon - 1 + MULT * n1d + i;
            let nw = m.ia(loc + n1d) - m.ia(loc) + 1;
            if nwds + nw >= MAXW {
                m.write(c, NSCRT3, ivnow, nwds);
                ivnow += nwds;
                self.nritev += 1;
                nwds = 0;
            }
            nwds += nw;
        }
        if nwds > 0 {
            m.write(c, NSCRT3, ivnow, nwds);
            self.nritev += 1;
        }

        //--write vector control record
        m.write(c, NSCRT2, ivcon, (MULT + 2) * n1d);
        self.nritev += 1;

        //--vector production complete
        self.next = ivcon;
    }

    /// Produce matrix data and write it to scratch tape.
    fn matrix(&mut self, c: &mut Ctx, mfd: i32, hp: u8, n2d: i32, nscr: i32, iref: i32) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let mut b = RV::new(350 + SLACK);
        let (ning, noutg, iz) = (self.ning, self.noutg, self.iz);

        //--open scratch files for reaction data
        let nscrr = if nscr < 0 { -NSCRT4 } else { NSCRT4 };
        let irefr = NSCRT7 * iref.signum();
        c.openz(nscrr, 1);
        c.openz(irefr, 1);

        //--set pointers for matrix control and matrix data blocks
        let nwmcr = MULT + 2 + 2 * noutg;
        let nwdc = noutg + ning;
        self.imcon = self.next;
        self.icdat = self.imcon + nwmcr;
        self.ijgll = self.icdat + nwdc;
        self.imdat = self.ijgll + 2 * noutg;
        let (imcon, icdat, imdat) = (self.imcon, self.icdat, self.imdat);

        //--loop over matrix partials
        c.repoz(nscr);
        c.repoz(iref);
        c.contio(nscr, 0, 0, &mut b.all(), &mut nb, &mut nw);
        if iref != 0 {
            c.contio(iref, 0, 0, &mut b.all(), &mut nb, &mut nw);
        }
        self.nritem = 0;
        for i in 1..=n2d {
            //--process this reaction
            for j in 0..nwmcr + nwdc {
                self.mem.a_set(imcon + j, 0.0);
            }
            self.lord1 = 0;
            self.ng2z = 0;
            self.jconst = 0;
            let lr = loop {
                if iref != 0 {
                    c.contio(iref, 0, 0, &mut b.all(), &mut nb, &mut nw);
                }
                c.contio(nscr, 0, 0, &mut b.all(), &mut nb, &mut nw);
                if c.l2h >= iz && (c.mfh == mfd || (c.mfh == 17 && mfd == 16)) {
                    break c.n1h;
                }
                if iref != 0 {
                    c.tosend(iref, 0, 0, &mut b.all());
                }
                c.tosend(nscr, 0, 0, &mut b.all());
            };
            c.findf(c.math, c.mfh, c.mth, nscr);
            c.repoz(nscrr);
            c.repoz(irefr);
            c.contio(nscr, nscrr, 0, &mut b.all(), &mut nb, &mut nw);
            if iref != 0 {
                c.findf(c.math, c.mfh, c.mth, iref);
                c.contio(iref, irefr, 0, &mut b.all(), &mut nb, &mut nw);
            }
            self.mem.clear(imdat);

            //--find hollerith names
            self.hmtx[i as usize] = hname(c, hp, c.mth, lr, 0);

            //--read and copy this reaction
            //--while computing banding information
            self.band(c, nscr, iref, nscrr, irefr);

            //--read reaction again from scratch file
            //--and shuffle the numbers into the bands
            let mut irite = self.shufl(c, nscrr, irefr);

            //--calculate lord(n),  hmtx(n)
            let m = &mut self.mem;
            m.ta_set((imcon - 1) / MULT + 1, &self.hmtx[i as usize]);
            let nlord = imcon + MULT;
            let njcon = nlord + 1;
            c.tosend(nscr, 0, 0, &mut b.all());
            let empty = irite == 0;
            if empty {
                if self.lord1 == 0 {
                    self.lord1 = self.maxord + 1;
                }
                m.ia_set(njcon + 1, 1);
                m.ia_set(njcon + 1 + noutg, 1);
            }
            m.ia_set(nlord, self.lord1);
            m.ia_set(njcon, self.jconst);
            m.write(c, NSCRT2, imcon, nwmcr);
            irite += 1;
            if empty {
                let lordn = self.maxord + 1;
                for j in 0..lordn {
                    m.a_set(imdat + j, 0.0);
                }
                m.write(c, NSCRT3, imdat, lordn);
                irite += 1;
            }

            //--write constant sub-block if present
            if self.jconst != 0 {
                let ioff = ning - self.jconst;
                let k = (icdat - 1 + noutg) as usize;
                let from = k + ioff as usize;
                m.0.copy_within(from..from + self.jconst as usize, k);
                m.write(c, NSCRT3, icdat, noutg + self.jconst);
                irite += 1;
            }

            //--close loop over matrix partials
            self.nritem += irite;
        }

        //--finished
        self.next = imcon;
        c.closz(nscrr);
        c.closz(irefr);
    }

    /// Read one entire mt file, copy it to scratch files, and compute the
    /// banding parameters.
    fn band(&mut self, c: &mut Ctx, nscr: i32, iref: i32, nscrr: i32, irefr: i32) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let (ning, noutg) = (self.ning, self.noutg);
        let m = &mut self.mem;
        let b = &mut self.bband;
        // jg1lo(i) and jg1hi(i)
        let lo = self.ijgll - 1;
        let hi = lo + noutg;

        //--initialize banding data
        for i in 1..=noutg {
            m.ia_set(lo + i, ning + 1);
            m.ia_set(hi + i, 0);
        }
        let widen = |m: &mut Mem, ig: i32, ig2lo: i32, ng2: i32| {
            let jg1 = ning + 1 - ig;
            for ik in 2..=ng2 {
                let jg2 = noutg + 1 - (ig2lo + ik - 2);
                if jg1 < m.ia(lo + jg2) {
                    m.ia_set(lo + jg2, jg1);
                }
                if jg1 > m.ia(hi + jg2) {
                    m.ia_set(hi + jg2, jg1);
                }
            }
        };

        //--loop over records on input tape
        let mut igr = 0;
        self.maxord = c.l1h - 1;
        let (mut ng2r, mut ig2lor) = (0, 0);

        //--main group loop
        let mut ig = 0;
        while ig < ning {
            c.listio(nscr, nscrr, 0, &mut b.all(), &mut nb, &mut nw);
            let ng2 = c.l1h;
            let ig2lo = c.l2h;
            ig = c.n2h;
            let mut loc = 1 + nw;
            while nb != 0 {
                if loc + 302 > MAXB {
                    c.error("band", "input too large", " ");
                }
                c.moreio(nscr, nscrr, 0, &mut b.at(loc), &mut nb, &mut nw);
                loc += nw;
            }

            //--reference group loop
            loop {
                // label 120
                if iref != 0 && ig > igr {
                    let idref = loc;
                    if idref + 302 > MAXB {
                        c.error("band", "input too large", " ");
                    }
                    c.listio(iref, irefr, 0, &mut b.at(idref), &mut nb, &mut nw);
                    ng2r = c.l1h;
                    ig2lor = c.l2h;
                    igr = c.n2h;
                    loc = idref + nw;
                    while nb != 0 {
                        if loc + 302 > MAXB {
                            c.error("band", "input too large", " ");
                        }
                        c.moreio(iref, irefr, 0, &mut b.at(loc), &mut nb, &mut nw);
                        loc += nw;
                    }
                }

                //--analyze banding for matrix sub-blocks
                if ig != 0 && ig2lo != 0 {
                    if iref == 0 || ig <= igr {
                        widen(m, ig, ig2lo, ng2);
                    }
                    if iref != 0 && igr <= ig {
                        widen(m, igr, ig2lor, ng2r);
                    }
                }
                if iref == 0 || igr >= ig {
                    break;
                }
            }
        }

        //--load jband and ijj for the matrix control record
        let loc = self.imcon + MULT + 1;
        for i in 1..=noutg {
            let n = (m.ia(hi + i) - m.ia(lo + i) + 1).max(0);
            m.ia_set(loc + i, n);
            m.ia_set(loc + noutg + i, m.ia(hi + i));
        }
    }

    /// Read one entire mt file and rearrange data using the banding
    /// information computed by `band`. Make multiple passes through the
    /// files if necessary. Returns the number of blocks written.
    fn shufl(&mut self, c: &mut Ctx, nscr: i32, iref: i32) -> i32 {
        let (mut nb, mut nw) = (0i32, 0i32);
        let (ning, noutg, iz) = (self.ning, self.noutg, self.iz);
        let (imdat, icdat) = (self.imdat, self.icdat);
        let m = &mut self.mem;
        let b = &mut self.bshufl;
        let hi = self.ijgll - 1 + noutg;
        let lz = 6;
        let mut irite = 0;
        let mut imax = 0;
        // the band width of each final group (the data does not change it)
        let width: Vec<i32> =
            (0..=noutg).map(|i| if i == 0 { 0 } else { (m.ia(hi + i) - m.ia(hi - noutg + i) + 1).max(0) }).collect();
        // the first word of each final group in its pass, for one order
        let mut start = vec![0i32; noutg as usize + 1];

        //--loop over records on input tape
        self.ng2z = 0;
        loop {
            // label 100
            let i0 = self.ng2z + 1;

            //--how many groups and sub blocks will fit?
            let mut num = 0;
            let mut nwds = 0;
            let mut fits = true;
            for i in i0..=noutg {
                let n = width[i as usize] * (self.maxord + 1);
                nwds += n;
                if imdat + nwds > ISIZA {
                    fits = false;
                    break;
                }
                if num + n >= MAXW {
                    imax = i - 1;
                    num = 0;
                }
                num += n;
            }
            if fits {
                imax = noutg;
            }
            let mut jp = 0;
            for i in i0..=noutg {
                start[i as usize] = jp;
                jp += width[i as usize];
            }

            //--read the head record
            c.repoz(nscr);
            c.repoz(iref);
            c.contio(nscr, 0, 0, &mut b.all(), &mut nb, &mut nw);
            let mut igr = 0;
            let nl = c.l1h;
            let nz = c.l2h;
            if iref != 0 {
                c.contio(iref, 0, 0, &mut b.all(), &mut nb, &mut nw);
            }
            let (mut idref, mut ng2r, mut ig2lor) = (1, 0, 0);

            // the word of order 0 for the initial group ig and the final
            // group jg2, and the step to the next order
            let place = |m: &Mem, ig: i32, jg2: i32| {
                if jg2 < i0 || jg2 > imax {
                    return None;
                }
                let jg1 = ning + 1 - ig;
                Some((imdat + nl * start[jg2 as usize] + m.ia(hi + jg2) - jg1, width[jg2 as usize]))
            };

            //--read the group records
            loop {
                // label 110
                c.listio(nscr, 0, 0, &mut b.all(), &mut nb, &mut nw);
                let ng2 = c.l1h;
                let ig2lo = c.l2h;
                let ig = c.n2h;
                let mut loc = 1 + nw;
                while nb != 0 {
                    if loc + 302 >= MAXB {
                        c.error("shufl", "input too large", " ");
                    }
                    c.moreio(nscr, 0, 0, &mut b.at(loc), &mut nb, &mut nw);
                    loc += nw;
                }
                loop {
                    // label 120
                    if iref != 0 && ig > igr {
                        idref = loc;
                        if idref + 302 >= MAXB {
                            c.error("shufl", "input too large", " ");
                        }
                        c.listio(iref, 0, 0, &mut b.at(idref), &mut nb, &mut nw);
                        ng2r = c.l1h;
                        ig2lor = c.l2h;
                        igr = c.n2h;
                        loc = idref + nw;
                        while nb != 0 {
                            if loc + 302 >= MAXB {
                                c.error("shufl", "input too large", " ");
                            }
                            c.moreio(iref, 0, 0, &mut b.at(loc), &mut nb, &mut nw);
                            loc += nw;
                        }
                    }

                    if ig == 0 {
                        //--store constant sub-block if present
                        // label 135
                        for ik in 1..=ng2 {
                            m.a_set(icdat - 1 + noutg - ig2lo - ik + 2, b[lz + ik]);
                        }
                    } else if ig2lo == 0 {
                        // label 140
                        self.jconst = ig;
                        m.a_set(icdat - 1 + noutg + ning + 1 - ig, b[1 + lz + 1]);
                    } else {
                        //--store matrix sub-blocks
                        // label 145
                        if iref == 0 || ig <= igr {
                            for ik in 2..=ng2 {
                                let niloc = 1 + lz + nl * nz * (ik - 1) + nl * (iz - 1);
                                if let Some((noloc, np)) = place(m, ig, noutg + 1 - (ig2lo + ik - 2)) {
                                    for il in 0..nl {
                                        m.a_set(noloc + np * il, b[niloc + il]);
                                    }
                                }
                            }
                        }
                        if iref != 0 && igr <= ig {
                            for ik in 2..=ng2r {
                                let niloc = idref + lz + nl * nz * (ik - 1);
                                if let Some((noloc, np)) = place(m, igr, noutg + 1 - (ig2lor + ik - 2)) {
                                    for il in 0..nl {
                                        let k = noloc + np * il;
                                        m.a_set(k, f64::from(m.a(k)) - b[niloc + il]);
                                    }
                                }
                            }
                        }
                    }
                    // label 240
                    if iref == 0 || igr >= ig {
                        break;
                    }
                }
                if ig >= ning {
                    break;
                }
            }
            self.lord1 = self.lord1.max(nl + 1).min(self.maxord + 1);

            //--write out this range of sub-block data
            let mut nwds = 0;
            let mut i1 = imdat;
            for i in i0..=imax {
                let np = width[i as usize] * nl;
                if nwds != 0 && nwds + np >= MAXW {
                    m.write(c, NSCRT3, i1, nwds);
                    irite += 1;
                    i1 += nwds;
                    nwds = 0;
                }
                nwds += np;
            }
            if nwds != 0 {
                m.write(c, NSCRT3, i1, nwds);
                irite += 1;
            }
            self.ng2z = imax;
            if self.ng2z >= noutg {
                return irite;
            }
        }
    }

    /// Read a GENDF file 1 mt 451 list record from `nin`, all of it.
    fn lst1io(&mut self, c: &mut Ctx, nin: i32, a: &mut F, nb: &mut i32, nw: &mut i32) {
        let (mut nb1, mut nw1) = (0i32, 0i32);
        let ntw = self.ntw;
        if nin > 0 {
            c.contio(nin, 0, 0, a, &mut nb1, &mut nw1);
            *nw = 6 + c.n1h;
            if ntw != 0 {
                // the text words (which nothing uses) are not kept
                let nwh = (ntw * 4 + 10) / 11;
                if ntw < 14 {
                    let line = c.io.read_line(nin);
                    let nwd = 6 - nwh;
                    for i in 1..=nwd {
                        a[i + nw1 + ntw] = rd_e_1p(&ffmt::fieldx(&line, (11 * (nwh + i - 1)) as usize, 11));
                    }
                    nw1 += ntw + nwd;
                } else {
                    // 16a4,a2
                    for _ in 0..(ntw + 16) / 17 {
                        c.io.read_line(nin);
                    }
                    nw1 += ntw;
                }
            }
            // a read of no items reads one record too
            let lim = *nw - nw1;
            let mut i = 0;
            loop {
                let line = c.io.read_line(nin);
                for k in 0..(lim - i).clamp(0, 6) {
                    a[i + k + 1 + nw1] = rd_e(&ffmt::fieldx(&line, 11 * k as usize, 11));
                }
                i += 6;
                if i >= lim {
                    break;
                }
            }
        } else if nin < 0 {
            c.listio(nin, 0, 0, a, nb, nw);
            let mut l = 1;
            while *nb != 0 {
                l += *nw;
                c.moreio(nin, 0, 0, &mut a.at(l), nb, nw);
                if l - 1 + *nw > NBMAX {
                    c.error("lst1io", "storage exceeded", " ");
                }
            }
        }
        c.c1h = a[1];
        c.c2h = a[2];
        c.l1h = nint(a[3]);
        c.l2h = nint(a[4]);
        c.n1h = nint(a[5]);
        c.n2h = nint(a[6]);
        *nw = 6 + c.n1h;
        *nb = 0;
    }
}

/// Search a gendf tape for the desired section.
fn findg(c: &mut Ctx, mat: i32, mf: i32, mt: i32, ntape: i32) {
    if mat <= 0 || mf <= 0 || mt <= 0 {
        c.error("findg", "mat or mf or mt le 0 not allowed", " ");
    }
    if ntape == 0 {
        // no unit for this particle: the Fortran reads its listing
        fatal_runtime(
            "Fortran runtime error: Sequential READ or WRITE not allowed after EOF marker, \
             possibly use REWIND or BACKSPACE",
        );
    }
    let nt = ntape.abs();
    let mut rewound = false;
    let mut first: Option<(i32, i32, i32)> = None;
    loop {
        // label 110; None: the end of the tape
        let rec = if ntape >= 0 {
            if c.io.line_eof(nt) {
                None
            } else {
                let l = c.io.read_line(nt);
                Some((rd_i(&ffmt::fieldx(&l, 66, 4)), rd_i(&ffmt::fieldx(&l, 70, 2)), rd_i(&ffmt::fieldx(&l, 72, 3))))
            }
        } else if c.io.rec_eof(nt) {
            None
        } else {
            Some(c.io.read_rec_with(nt, |r| (r.i(), r.i(), r.i())))
        };
        if let Some(r) = rec {
            if first.is_none() {
                if r == (0, 0, 0) {
                    continue;
                }
                first = Some(r);
            }
            // label 150
            if r.0 == mat {
                // desired mat found.  check for mf and mt
                if (r.1, r.2) == (mf, mt) {
                    // desired section found.  backspace one record
                    c.skiprz(ntape, -1);
                    return;
                }
                continue;
            }
            if r.0 != -1 {
                if !rewound || first != Some(r) {
                    continue;
                }
                break;
            }
        }
        // at end of tape.  rewind and try beginning
        // label 160
        if rewound {
            break;
        }
        rewound = true;
        c.repoz(ntape);
    }
    // desired section not on tape
    let strng = format!(
        "mat={} mf={} mt={} not on tape {}",
        ffmt::i(mat, 4),
        ffmt::i(mf, 2),
        ffmt::i(mt, 3),
        ffmt::i(ntape, 3)
    );
    c.error("findg", &strng, " ");
}

/// Assign a hollerith name to a reaction. If the lr flag is set, an
/// additional identifier is placed in the last three characters.
fn hname(c: &mut Ctx, hp: u8, mt: i32, lr: i32, izam: i32) -> A8 {
    const H1: [(i32, &str); 33] = [
        (2, "elas"),
        (3, "nonel"),
        (4, "inel"),
        (5, "x"),
        (6, "2n1"),
        (7, "2n2"),
        (8, "2n3"),
        (9, "2n4"),
        (16, "2n"),
        (17, "3n"),
        (18, "ftot"),
        (19, "f"),
        (20, "nf"),
        (21, "2nf"),
        (22, "na"),
        (23, "n3a"),
        (24, "2na"),
        (25, "3na"),
        (26, "2ni"),
        (28, "np"),
        (29, "n2a"),
        (30, "2n2a"),
        (32, "nd"),
        (33, "nt"),
        (34, "nh"),
        (35, "nd2a"),
        (36, "nt2a"),
        (37, "4n"),
        (38, "3nf"),
        (41, "2np"),
        (42, "3np"),
        (44, "n2p"),
        (45, "npa"),
    ];
    const H2: [(i32, &str); 16] = [
        (101, "abs"),
        (102, "g"),
        (103, "p"),
        (104, "d"),
        (105, "t"),
        (106, "h"),
        (107, "a"),
        (108, "2a"),
        (109, "h3a"),
        (111, "2p"),
        (112, "pa"),
        (113, "t2a"),
        (114, "d2a"),
        (115, "pd"),
        (116, "pt"),
        (117, "da"),
    ];
    // (5 characters written with a6: a blank comes first)
    const H3: [&str; 7] = [" .neut", " .gam", " .h1", " .h2", " .h3", " .he3", " .he4"];
    const H4: [&str; 26] = [
        "free", "hh2o", "poly", "poly$", "hzrh", "hzrh$", "benz", "dd2o", "graph", "graph$", "be", "be$", "bebeo",
        "bebeo$", "zrzrh", "zrzrh$", "obeo", "obeo$", "ouo2", "ouo2$", "uuo2", "uuo2$", "al", "al$", "fe", "fe$",
    ];
    const H5: [(i32, &str); 10] = [
        (251, "mubar"),
        (252, "xi"),
        (253, "gamma"),
        (259, "invel"),
        (301, "heat"),
        (443, "kerma"),
        (444, "dame"),
        (452, "nutot"),
        (455, "nudel"),
        (456, "nupmt"),
    ];
    // (602 and 621 are in this table too, but are never looked up)
    const H6: [(i32, &str); 8] = [
        (500, "stop"),
        (502, "gcoh"),
        (504, "ginch"),
        (515, "gpaire"),
        (516, "gpair"),
        (517, "gpairn"),
        (522, "gabs"),
        (525, "gheat"),
    ];
    const HLR: [(i32, &str); 19] = [
        (31, "g"),
        (16, "n"),
        (17, "nn"),
        (22, "a"),
        (23, "aaa"),
        (24, "na"),
        (25, "nna"),
        (26, "ni"),
        (28, "p"),
        (29, "aa"),
        (30, "naa"),
        (32, "d"),
        (33, "t"),
        (34, "h"),
        (35, "daa"),
        (36, "taa"),
        (37, "nnn"),
        (39, "ic"),
        (40, "ee"),
    ];
    fn find(t: &[(i32, &'static str)], mt: i32) -> Option<&'static str> {
        t.iter().find(|x| x.0 == mt).map(|x| x.1)
    }
    // particle-emitting levels: letter(s), first mt, last mt (continuum) and
    // the name of the continuum
    const LEVELS: [(&str, i32, i32, &str); 7] = [
        ("n", 50, 91, "ncn"),
        ("p", 600, 649, "pcn"),
        ("d", 650, 699, "dcn"),
        ("t", 700, 749, "tcd"),
        ("h", 750, 799, "hcn"),
        ("a", 800, 849, "acn"),
        ("2n", 875, 891, "2ncn"),
    ];

    c.iverf = 6;
    let hp = hp as char;
    //--radionuclide production
    if izam > 0 {
        let ii = izam / 10;
        let jj = ii + 100 * (izam - 10 * ii);
        let h = if mt == 102 { 'c' } else { 'r' };
        return a8(&if jj >= 10000 { format!("{h}{}", ffmt::i(jj, 5)) } else { format!("{h}0{}", ffmt::i(jj, 4)) });
    }
    //--particle-emitting levels, with the lr flag
    if let Some((h, lo, hi, continuum)) = LEVELS.into_iter().find(|l| (l.1..=l.2).contains(&mt)) {
        let s = if mt == hi { continuum.to_string() } else { format!("{h}{:02}", mt - lo) };
        return match find(&HLR, lr) {
            Some(l) if lr != 0 => a8(&format!("{s:.3}{l}")),
            _ => a8(&s),
        };
    }
    let name = match mt {
        ..=49 => find(&H1, mt).map(|h| format!("{hp}{h}")),
        92..=150 => find(&H2, mt).map(|h| format!("{hp}{h}")),
        201..=207 => Some(H3[(mt - 201) as usize].to_string()),
        221..=246 => Some(H4[(mt - 221) as usize].to_string()),
        247..=499 => find(&H5, mt).map(str::to_string),
        500..=599 => find(&H6, mt).map(str::to_string),
        // the Fortran sets no name here (an unset local)
        850..=874 => Some(String::new()),
        _ => None,
    };
    //--encode mt number into name
    a8(&name.unwrap_or_else(|| format!("mt{}", ffmt::i(mt, 3))))
}

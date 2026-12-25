//! CCCCR: the CCCC-IV interface files ISOTXS, BRKOXS and DLAYXS from GROUPR
//! output, ported from NJOY2016 `ccccr.f90` (module ccccm).
//!
//! The Fortran keeps its data in one container array that is seen four ways
//! (4-byte reals, 4-byte integers, 8-byte words and text), with pointers into
//! it. The port keeps the same array ([`Mem`]) and the same pointers, so every
//! value has the same rounding to 4 bytes, and a word that the Fortran does
//! not set has the same old contents. A Fortran argument such as `a(l22)`,
//! which the subroutine sees as an array from 1, is here the pointer before
//! its first word (`l22-1`).
//!
//! The module variables, which keep their values from one CCCCR run to the
//! next, are the fields of `Ccccr`. The pages of the three files:
//! * `isotxs.rs`: cisotx, ruinis, isxdat, prinxs, isomtx, shuffl, wrtmtx, pisotx
//! * `brkoxs.rs`: cbrkxs, ruinbr, brkdat, xsproc, mxproc, thnwrt, pbrkxs
//! * `dlayxs.rs`: cdlyxs, dldata, pdlyxs

#![allow(clippy::too_many_lines)]

mod brkoxs;
mod dlayxs;
mod isotxs;

use crate::container::{a8, Mem, A8, MULT, SLACK};
use crate::endf::Ctx;
use crate::farr::RV;
use crate::ffmt;
use crate::fio::{fatal_runtime, getc, geti, getr, Kind};

/// `isiza4`: the size of the container array.
const ISIZA4: i32 = 100_000;
/// The words before the container array. With `ifopt` 0 a pointer can be less
/// than 1; NJOY2016 then uses the memory there (the container array of MATXSR).
const BEFORE: i32 = 200_000;
/// `maxe`: the size of the array for GENDF data.
const MAXE: i32 = 8000;
/// The size of the arrays with a value for each isotope (the Fortran has 200).
const MAXISO: usize = 201;

// scratch units
const NSCRT2: i32 = 11;
const NSCRT3: i32 = 12;

/// Module variables of `ccccm`.
pub struct Ccccr {
    mem: Mem,
    e: RV,
    nin: i32,
    nisot: i32,
    nbrks: i32,
    ndlay: i32,
    nscrt1: i32,
    huse: [A8; 2],
    ivers: i32,
    /// `hsetid(12)`, from index 0.
    hsetid: Vec<A8>,
    ngps: i32,
    nggrup: i32,
    niso: i32,
    maxord: i32,
    ifopt: i32,
    nsblk: i32,
    nscmax: i32,
    ichix: i32,
    // for each isotope, from index 1; the names are `character(6)`
    imat: Vec<i32>,
    kbr: Vec<i32>,
    hisonm: Vec<A8>,
    habsid: Vec<A8>,
    hident: Vec<A8>,
    hmat: Vec<A8>,
    amass: Vec<f64>,
    efiss: Vec<f64>,
    ecapt: Vec<f64>,
    temp: Vec<f64>,
    sigpot: Vec<f64>,
    adens: Vec<f64>,
    xspot: Vec<f64>,
    iflags: [i32; 16],
    ltot: i32,
    ltrn: i32,
    irsize: i32,
    ng2z: i32,
    jlz: i32,
    lord1: i32,
    nsiza: i32,
    nti: i32,
    nzi: i32,
    nreact: i32,
    nzt: i32,
    ntj: i32,
    nzj: i32,
    atem: RV,
    ctem: RV,
    /// `ntat`, `ntap` and `isig` are `real(kr)` in the Fortran.
    ntat: RV,
    asig: RV,
    csig: RV,
    ntap: RV,
    isig: RV,
    xspo: f64,
    tzro: f64,
    next: i32,
    isopec: i32,
    l1: i32,
    l2: i32,
    l13: i32,
    jbl: i32,
    jbh: i32,
    mt2tem: Vec<i32>,
    ntfl: i32,
    matd: i32,
    nsb: i32,
    lrsize: i32,
    nisod: i32,
    nfam: i32,
}

impl Default for Ccccr {
    fn default() -> Self {
        let nul = [0u8; 8];
        let table = || RV::new(20 + SLACK);
        Ccccr {
            mem: Mem::with_before(ISIZA4, BEFORE),
            e: RV::new(0),
            nin: 0,
            nisot: 0,
            nbrks: 0,
            ndlay: 0,
            nscrt1: 0,
            huse: [nul; 2],
            ivers: 0,
            hsetid: vec![nul; 12],
            ngps: 0,
            nggrup: 0,
            niso: 0,
            maxord: 0,
            ifopt: 0,
            nsblk: 0,
            nscmax: 0,
            ichix: 0,
            imat: vec![0; MAXISO],
            kbr: vec![0; MAXISO],
            hisonm: vec![nul; MAXISO],
            habsid: vec![nul; MAXISO],
            hident: vec![nul; MAXISO],
            hmat: vec![nul; MAXISO],
            amass: vec![0.0; MAXISO],
            efiss: vec![0.0; MAXISO],
            ecapt: vec![0.0; MAXISO],
            temp: vec![0.0; MAXISO],
            sigpot: vec![0.0; MAXISO],
            adens: vec![0.0; MAXISO],
            xspot: vec![0.0; MAXISO],
            iflags: [0; 16],
            ltot: 0,
            ltrn: 0,
            irsize: 0,
            ng2z: 0,
            jlz: 0,
            lord1: 0,
            nsiza: 0,
            nti: 0,
            nzi: 0,
            nreact: 0,
            nzt: 0,
            ntj: 0,
            nzj: 0,
            atem: table(),
            ctem: table(),
            ntat: table(),
            asig: table(),
            csig: table(),
            ntap: table(),
            isig: table(),
            xspo: 0.0,
            tzro: 0.0,
            next: 0,
            isopec: 0,
            l1: 0,
            l2: 0,
            l13: 0,
            jbl: 0,
            jbh: 0,
            mt2tem: vec![0; 21],
            ntfl: 0,
            matd: 0,
            nsb: 0,
            lrsize: 0,
            nisod: 0,
            nfam: 0,
        }
    }
}

/// The first 6 characters of `h`, for [`Io::so_latin1`](crate::fio::Io): one
/// `char` for each byte (NJOY2016 can print data that are not text).
fn a6(h: &A8) -> String {
    h[..6].iter().map(|&b| char::from(b)).collect()
}

/// The 6 bytes of `w` with two blanks after them. (A cut in a character that
/// is not ASCII must not change the bytes.)
fn a8b(w: &[u8]) -> A8 {
    let mut h = [b' '; 8];
    h[..6].copy_from_slice(w);
    h
}

/// The unit of an unformatted output file. NJOY2016 opens the file for text
/// if the user gives a negative number, and stops when it writes to it.
fn out(unit: i32) -> i32 {
    if unit < 0 {
        fatal_runtime("Fortran runtime error: Unit number in I/O statement too small");
    }
    unit
}

/// `1p,e<w>.<d>` of each value.
fn reals(v: impl Iterator<Item = f32>, w: usize, d: usize) -> String {
    v.map(|x| ffmt::e1p(f64::from(x), w, d)).collect()
}

impl Ccccr {
    pub fn new() -> Self {
        Self::default()
    }

    /// Produce CCCC-IV files from a GROUPR tape.
    pub fn ccccr(&mut self, c: &mut Ctx) {
        //--initialize.
        let time = c.timer();
        c.io.so(&format!(
            "\n ccccr...produce cccc format output files{}{}s",
            " ".repeat(28),
            ffmt::f(time, 8, 1)
        ));
        c.io.se(&format!("\n ccccr...{}{}s", " ".repeat(60), ffmt::f(time, 8, 1)));
        self.e = RV::new(MAXE as usize + SLACK);
        self.next = 1;
        self.nscrt1 = 10;
        c.openz(-NSCRT2, 1);
        c.openz(-NSCRT3, 1);

        //--user input for units to be used.
        let v = c.io.input.read(&[Kind::Int; 4]);
        self.nin = geti(&v[0], self.nin);
        self.nisot = geti(&v[1], 0);
        self.nbrks = geti(&v[2], 0);
        self.ndlay = geti(&v[3], 0);
        let (nin, nisot, nbrks, ndlay) = (self.nin, self.nisot, self.nbrks, self.ndlay);
        c.io.so(&format!(
            "\n input gendf unit ..................... {}\
             \n output isotxs unit ................... {}\
             \n output brkoxs unit ................... {}\
             \n output dlayxs unit ................... {}",
            ffmt::i(nin, 10),
            ffmt::i(nisot, 10),
            ffmt::i(nbrks, 10),
            ffmt::i(ndlay, 10)
        ));
        if nin < 0 {
            self.nscrt1 = -self.nscrt1;
        }
        c.openz(nin, 0);
        c.openz(-nisot, 1);
        c.openz(-nbrks, 1);
        c.openz(-ndlay, 1);
        c.openz(self.nscrt1, 1);

        //--user input for file identification
        let v = c.io.input.read(&[Kind::Int, Kind::Int, Kind::Char(12)]);
        let lprint = geti(&v[0], 0);
        self.ivers = geti(&v[1], 0);
        let word = getc(&v[2], 12, &" ".repeat(12));
        for (h, w) in self.huse.iter_mut().zip(word.as_bytes().chunks_exact(6)) {
            *h = a8b(w);
        }

        //--read other user input
        let v = c.io.input.read(&[Kind::Char(72)]);
        let words = getc(&v[0], 72, &" ".repeat(72));
        for (h, w) in self.hsetid.iter_mut().zip(words.as_bytes().chunks_exact(6)) {
            *h = a8b(w);
        }
        let v = c.io.input.read(&[Kind::Int; 5]);
        self.ngps = geti(&v[0], self.ngps);
        self.nggrup = geti(&v[1], self.nggrup);
        self.niso = geti(&v[2], self.niso);
        self.maxord = geti(&v[3], self.maxord);
        self.ifopt = geti(&v[4], self.ifopt);
        for i in 1..=self.niso.max(0) as usize {
            let h = Kind::Char(6);
            let v = c.io.input.read(&[h, h, h, h, Kind::Int, Kind::Real]);
            for (v, to) in v.iter().zip([&mut self.hisonm, &mut self.habsid, &mut self.hident, &mut self.hmat]) {
                if v.is_some() {
                    to[i] = a8(&getc(v, 6, ""));
                }
            }
            self.imat[i] = geti(&v[4], self.imat[i]);
            self.xspot[i] = getr(&v[5], self.xspot[i]);
        }

        //--prepare isotxs file if desired
        if nisot != 0 {
            self.cisotx(c);
            if lprint == 1 {
                self.pisotx(c, nisot);
            }
        }

        //--prepare brkoxs file if desired
        if nbrks != 0 {
            self.cbrkxs(c);
            if lprint == 1 {
                self.pbrkxs(c, nbrks);
            }
        }

        //--prepare dlayxs file if desired
        if ndlay != 0 {
            self.cdlyxs(c, ndlay, nin);
            if lprint == 1 && self.nisod != 0 {
                self.pdlyxs(c, ndlay);
            }
        }

        //--finished
        for u in [-nisot, -nbrks, -ndlay, nin] {
            c.repoz(u);
        }
        for u in [nin, -nisot, -nbrks, -ndlay, self.nscrt1, -NSCRT2, -NSCRT3] {
            c.closz(u);
        }
        let time = c.timer();
        c.io.so(&format!("{}{}s\n {}", " ".repeat(69), ffmt::f(time, 8, 1), "*".repeat(77)));
    }

    /// `listio` and `moreio`: read a list record of `unit` into `e`. `limit`
    /// has the name of the routine and its message for a record that is too
    /// long.
    fn list(&mut self, c: &mut Ctx, unit: i32, limit: (&str, &str)) {
        let (mut nb, mut nw) = (0, 0);
        c.listio(unit, 0, 0, &mut self.e.all(), &mut nb, &mut nw);
        let mut loc = 1 + nw;
        while nb != 0 {
            if loc + 302 > MAXE {
                c.error(limit.0, limit.1, " ");
            }
            c.moreio(unit, 0, 0, &mut self.e.at(loc), &mut nb, &mut nw);
            loc += nw;
        }
    }

    /// Print a single one-, two-, or three-dimensional real array, which
    /// starts at word `x` of the container.
    #[allow(clippy::too_many_arguments)]
    fn wot(&self, c: &mut Ctx, x: i32, ii: i32, jj: i32, kk: i32, top1: &str, top2: &str, top3: &str) {
        let at = |i: i32, j: i32, k: i32| self.mem.a(x + (i - 1) + ii * ((j - 1) + jj * (k - 1)));
        for k in 1..=kk {
            let mut jo2 = 0;
            let jo3 = (jj + 8) / 9;
            if kk > 1 {
                c.io.so(&format!("       {top3}{}", ffmt::i(k, 5)));
            }
            for _ in 1..=jo3 {
                let jo1 = jo2 + 1;
                jo2 = (jo1 + 8).min(jj);
                let row = |i: i32| reals((jo1..=jo2).map(|j| at(i, j, k)), 13, 5);
                let head: String = (jo1..=jo2).map(|j| format!("    {top2}{}", ffmt::i(j, 3))).collect();
                c.io.so(&format!("       {top1}{head}"));
                let mut nflag = 0;
                for i in 1..=ii {
                    let mut ssum = 0.0f64;
                    for j in jo1..=jo2 {
                        ssum += f64::from(at(i, j, k).abs());
                    }
                    if ssum == 0.0 {
                        nflag += 1;
                        if i < ii {
                            continue;
                        }
                    }
                    // the rows of zeros before this one
                    if nflag > 1 {
                        let (mut n, mut im1) = (i - nflag, i - 1);
                        if i >= ii && ssum == 0.0 {
                            n += 1;
                            im1 = i;
                        }
                        c.io.so(&format!(" {} to{}{}", ffmt::i(n, 7), ffmt::i(im1, 4), row(im1)));
                    } else if nflag == 1 && !(ssum <= 0.0) {
                        c.io.so(&format!(" {}    {}", ffmt::i(i - 1, 10), row(i - 1)));
                    }
                    let one = nflag == 1 && ssum <= 0.0;
                    if nflag != 0 && !one {
                        nflag = 0;
                        if ssum <= 0.0 {
                            continue;
                        }
                    }
                    c.io.so(&format!(" {}    {}", ffmt::i(i, 10), row(i)));
                }
            }
        }
    }

    /// Print a two-dimensional integer array (every call has one plane),
    /// which starts at word `ix` of the container.
    fn woti(&self, c: &mut Ctx, ix: i32, ii: i32, jj: i32, top1: &str, top2: &str) {
        let mut jo2 = 0;
        for _ in 1..=(jj + 24) / 25 {
            let jo1 = jo2 + 1;
            jo2 = (jo1 + 24).min(jj);
            let head: String = (jo1..=jo2).map(|j| ffmt::i(j, 4)).collect();
            c.io.so(&format!(" {top1}/{top2}{head}"));
            for i in 1..=ii {
                let row: String = (jo1..=jo2).map(|j| ffmt::i(self.mem.ia(ix + (i - 1) + ii * (j - 1)), 4)).collect();
                c.io.so(&format!(" {}       {row}", ffmt::i(i, 6)));
            }
        }
    }
}

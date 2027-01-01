//! WIMSR: a library file for the reactor codes WIMS-D and WIMS-E from
//! GROUPR output, ported from NJOY2016 `wimsr.f90` (module wimsm).
//!
//! The routines keep the Fortran structure and 1-based indices. The module
//! variables, which keep their values from one WIMSR run to the next, are
//! the fields of `Wimsr`. The errors of the Fortran are kept too (see
//! "Known limits" in the README).

#![allow(clippy::too_many_lines)]
#![allow(clippy::too_many_arguments)]
#![allow(clippy::assign_op_pattern)]
#![allow(clippy::manual_range_contains)]
#![allow(clippy::if_same_then_else)]

use crate::endf::Ctx;
use crate::farr::{IV, RV};
use crate::ffmt;
use crate::fio::{geti, getr, Kind, RecW};
use crate::fmath::{int, log, nint};
use crate::util::physics::AMASSN;

/// The Fortran has 10 temperatures and no check. The next two words are not
/// used in the reference build, so 11 and 12 are good too; it crashes with 13.
const NTMAX: usize = 12;
const NYMAX: i32 = 100;
const NWSCR: i32 = 30000;
/// Extra words past the Fortran array sizes.
const SLACK: usize = 20000;
/// The words before the data of a GENDF list record.
const LZ: i32 = 6;
const ZERO: f64 = 0.0;
const UNDL: &str = "-------------";

const NSCR0: i32 = 10;
const NSCR1: i32 = 11;
const NSCR2: i32 = 12;
const NSCR3: i32 = 13;
const NSCR4: i32 = 14;

/// Write the lines of `text` on a unit, each as a record.
fn write_lines(c: &mut Ctx, nun: i32, text: &str) {
    for line in text.split('\n') {
        c.io.write_line(nun, line);
    }
}

/// `vals` with `n` values per line in `1p,ew.d`, after `lead` on each line
/// (one empty line if there are no values).
fn lines(vals: &[f64], n: usize, w: usize, d: usize, lead: &str) -> String {
    let mut s = String::with_capacity(vals.len() * (w + 1) + lead.len());
    for (k, x) in vals.iter().enumerate() {
        if k % n == 0 {
            if k > 0 {
                s.push('\n');
            }
            s.push_str(lead);
        }
        s.push_str(&ffmt::e1p(*x, w, d));
    }
    s
}

/// The values `a(i),i=from,to` (none if `to` is less than `from`).
fn part(a: &RV, from: i32, to: i32) -> &[f64] {
    if to < from {
        return &[];
    }
    &a.0[(from - 1) as usize..to as usize]
}

/// `write(nsyso,'(1p,6e12.4)') (a(i),i=from,to)`.
fn list6(c: &mut Ctx, a: &RV, from: i32, to: i32) {
    c.io.so(&lines(part(a, from, to), 6, 12, 4, ""));
}

/// `a(i)` of an allocated array of `n` words, also for a reference group that
/// is not in the array. The Fortran then reads the memory next to it: the
/// size of the block (as an integer, so a very small real) just before it, the
/// size of the next block just after it, and other data, here 0, farther away.
fn beside(a: &RV, n: i32, i: i32) -> f64 {
    if i >= 1 && i <= n {
        return a[i];
    }
    // (glibc, 64 bits: the size is a multiple of 16 with 8 bytes for itself,
    // and the lowest bit is set)
    let bytes = ((8 * i64::from(n.max(0)) + 8 + 15) / 16 * 16).max(32);
    if i == 0 || i64::from(i) == bytes / 8 {
        return f64::from_bits(bytes as u64 | 1);
    }
    ZERO
}

/// Module variables of `wimsm`.
pub struct Wimsr {
    iprint: i32,
    iverw: i32,
    ngnd: i32,
    nfg: i32,
    nrg: i32,
    igref: i32,
    mat: i32,
    nfid: i32,
    rdfid: f64,
    iburn: i32,
    ntemp: i32,
    tempr: RV,
    nsigz: i32,
    sgref: f64,
    ires: i32,
    sigp: f64,
    mti: i32,
    mtc: i32,
    ip1opt: i32,
    inorf: i32,
    isof: i32,
    ifprod: i32,
    ngendf: i32,
    nout: i32,
    awr: f64,
    iznum: i32,
    yld: RV,
    ifisp: IV,
    ifiss: i32,
    nfiss: i32,
    isg: i32,
    /// The first value of `ig` in `p1scat`. The Fortran does not set it, so it
    /// has what is on the stack (gfortran without optimisation): the counter of
    /// the first loop of `resint`, or the low half of `cnorm` of `xsecs`.
    ig0: i32,
    snu: RV,
    spot: RV,
    abs2: RV,
    uff: RV,
    glam: RV,
    p1flx: RV,
    flux: RV,
    egb: RV,
    scr: RV,
}

impl Default for Wimsr {
    fn default() -> Self {
        Wimsr {
            iprint: 0,
            iverw: 0,
            ngnd: 0,
            nfg: 0,
            nrg: 0,
            igref: 0,
            mat: 0,
            nfid: 0,
            rdfid: 0.0,
            iburn: 0,
            ntemp: 0,
            tempr: RV::new(NTMAX),
            nsigz: 0,
            sgref: 0.0,
            ires: 0,
            sigp: 0.0,
            mti: 0,
            mtc: 0,
            ip1opt: 0,
            inorf: 0,
            isof: 0,
            ifprod: 0,
            ngendf: 0,
            nout: 0,
            awr: 0.0,
            iznum: 0,
            yld: RV::new(NYMAX as usize + 2),
            ifisp: IV::new(NYMAX as usize),
            ifiss: 0,
            nfiss: 0,
            isg: 0,
            ig0: 0,
            snu: RV::default(),
            spot: RV::default(),
            abs2: RV::default(),
            uff: RV::default(),
            glam: RV::default(),
            p1flx: RV::default(),
            flux: RV::default(),
            egb: RV::default(),
            scr: RV::default(),
        }
    }
}

/// The arrays of `xsecs` that `xseco` writes.
struct Xs {
    l1: IV,
    l2: IV,
    xs: RV,
    sn2n: RV,
    sdp: RV,
    xtr: RV,
    snus: RV,
    sf0: RV,
    ab0: RV,
}

/// How a group record leaves the group loop.
enum Go {
    /// label 360: the next group, or the next section after the last group
    Group,
    /// label 365: the next section
    Section,
}

impl Wimsr {
    pub fn new() -> Self {
        Self::default()
    }

    /// Format multigroup cross sections from groupr for WIMS.
    pub fn wimsr(&mut self, c: &mut Ctx) {
        let sec = c.timer();
        c.io.so(&format!("\n wimsr...create data for wims{}{}s", " ".repeat(40), ffmt::f(sec, 8, 1)));
        c.io.se(&format!("\n wimsr...{}{}s", " ".repeat(60), ffmt::f(sec, 8, 1)));

        //--read and write user input.
        let row = |label: &str, v: i32| format!(" {label:.<38} {}", ffmt::i(v, 10));
        let v = c.io.input.read(&[Kind::Int; 2]);
        self.ngendf = geti(&v[0], self.ngendf);
        self.nout = geti(&v[1], self.nout).wrapping_abs();
        c.openz(self.ngendf, 0);
        let v = c.io.input.read(&[Kind::Int; 3]);
        self.iprint = geti(&v[0], 0);
        self.iverw = geti(&v[1], 4);
        let igroup = geti(&v[2], 0);
        c.io.so(&format!(
            "\n{}\n{}\n{}\n{}\n{}",
            row("input gendf unit ", self.ngendf),
            row("output unit ", self.nout),
            row("print option ", self.iprint),
            row("wims version ", self.iverw),
            row("group structure ", igroup)
        ));
        if igroup == 0 {
            self.ngnd = 69;
            self.nfg = 14;
            self.nrg = 13;
            self.igref = self.nfg;
        } else if igroup == 9 {
            let v = c.io.input.read(&[Kind::Int; 4]);
            self.ngnd = geti(&v[0], self.ngnd);
            self.nfg = geti(&v[1], self.nfg);
            self.nrg = geti(&v[2], self.nrg);
            self.igref = geti(&v[3], 0);
            if self.igref == 0 {
                self.igref = self.nfg;
            }
        }
        c.io.so(&format!(
            "\n{}\n{}\n{}\n{}",
            row("ngnd ", self.ngnd),
            row("nfg ", self.nfg),
            row("nrg ", self.nrg),
            row("igref ", self.igref)
        ));
        c.openz(self.nout, 1);
        c.repoz(self.nout);
        self.scr = RV::new(NWSCR as usize + SLACK);

        //--input material data
        let v = c.io.input.read(&[Kind::Int, Kind::Int, Kind::Real, Kind::Int]);
        self.mat = geti(&v[0], self.mat);
        self.rdfid = getr(&v[2], self.rdfid);
        self.iburn = geti(&v[3], 0);
        self.nfid = nint(self.rdfid);
        c.io.so(&format!(
            "\n{}\n{}\n wims resonance identifier ............ {}\n burn data (0=no, 1=yes, def=0) ....... {}",
            row("endf mat number ", self.mat),
            row("wims material identifier ", self.nfid),
            ffmt::f(self.rdfid, 12, 1),
            ffmt::i(self.iburn, 10)
        ));
        let mut kinds = [Kind::Int; 12];
        kinds[2] = Kind::Real;
        kinds[4] = Kind::Real;
        let v = c.io.input.read(&kinds);
        self.ntemp = geti(&v[0], self.ntemp);
        self.nsigz = geti(&v[1], self.nsigz);
        self.sgref = getr(&v[2], self.sgref);
        self.ires = geti(&v[3], self.ires);
        self.sigp = getr(&v[4], self.sigp);
        self.mti = geti(&v[5], self.mti);
        self.mtc = geti(&v[6], self.mtc);
        self.ip1opt = geti(&v[7], 1);
        self.inorf = geti(&v[8], 0);
        self.isof = geti(&v[9], 0);
        self.ifprod = geti(&v[10], 0);
        let jp1 = geti(&v[11], 0);
        if self.ifprod > 0 {
            self.ifprod = 1;
            if self.ires > 0 {
                self.ifprod = 2;
            }
        }
        c.io.so(&format!(
            "\n{}\n{}\n{}{}\n{}{}\n{}{}\n{}\n{}\n{}{}\n{}{}\n{}{}\n{}\n{}",
            " no. temperatures (thermal)............ ".to_string() + &ffmt::i(self.ntemp, 10),
            row("no. sigma zeroes ", self.nsigz),
            " reference sigma zero ................. ",
            ffmt::e1p(self.sgref, 10, 2),
            " resonance absorber (0=no, >0=no.temp.) ",
            ffmt::i(self.ires, 10),
            " pot. scatt. cross section ............ ",
            ffmt::f(self.sigp, 10, 2),
            row("thermal inelastic mt ", self.mti),
            row("thermal elastic mt ", self.mtc),
            " p1 matrix option (0=yes, 1=no) ....... ",
            ffmt::i(self.ip1opt, 10),
            " resonance fission option (0=yes, 1=no) ",
            ffmt::i(self.inorf, 10),
            " fission spectrum option (0=no, 1=yes)  ",
            ffmt::i(self.isof, 10),
            row("fission product indicator ", self.ifprod),
            row("current spectrum indicator ", jp1)
        ));

        //--input burn data
        self.yld[1] = 0.0;
        self.ifisp[1] = self.nfid;
        let mut jcc = 0;
        if self.iburn > 0 {
            let v = c.io.input.read(&[Kind::Int, Kind::Real]);
            let ntis = geti(&v[0], 0);
            let efiss = getr(&v[1], 0.0);
            if ntis > NYMAX {
                c.error("wimsr", "too many time-dependent isotopes", " ");
            }
            jcc = ntis * 2 + 4;
            self.yld[4] = efiss;
            self.ifisp[4] = 0;
            let mut ij = 1;
            for i in 1..=ntis {
                if i == 1 || i == 3 {
                    ij = ij + 1;
                }
                let v = c.io.input.read(&[Kind::Int, Kind::Real]);
                let old = self.fisp(ij);
                *self.fisp_mut(ij) = geti(&v[0], old);
                self.yld[ij] = getr(&v[1], self.yld[ij]);
                ij = ij + 1;
            }
        }

        //--input resonance lambdas
        let nrg = self.nrg.max(0) as usize;
        self.glam = RV::new(nrg);
        let v = c.io.input.read(&vec![Kind::Real; nrg]);
        for (g, v) in self.glam.0.iter_mut().zip(&v) {
            *g = getr(v, 0.0);
        }

        //--input current spectrum
        self.p1flx = RV::new(self.ngnd.max(0) as usize + SLACK);
        if jp1 >= 1 {
            let v = c.io.input.read(&vec![Kind::Real; jp1 as usize]);
            for (g, v) in self.p1flx.0.iter_mut().zip(&v) {
                *g = getr(v, 0.0);
            }
        }

        //--read in the cross section data
        self.wminit(c);

        //--process cross sections.
        self.xsecs(c);

        //--process effective resonance integrals.
        self.resint(c);

        //--process p1 scattering matrix.
        self.p1scat(c);

        //--write output tape.
        if self.iburn == 0 {
            jcc = 2;
        }
        if self.nout != 0 {
            self.wimout(c, jcc);
        }

        //--wimsr is finished.
        c.repoz(self.nout);
        c.closz(self.nout);
        for u in [NSCR0, NSCR1, NSCR2, NSCR3, NSCR4] {
            c.closz(u);
        }
        let sec = c.timer();
        c.io.so(&format!("{}{}s\n {}*******", " ".repeat(69), ffmt::f(sec, 8, 1), "**********".repeat(7)));
    }

    /// `ifisp(i)`. The check of the number of isotopes is two too high, and the
    /// two words after the array are `ifiss` and `ifprod`.
    fn fisp_mut(&mut self, i: i32) -> &mut i32 {
        match i - NYMAX {
            1 => &mut self.ifiss,
            2 => &mut self.ifprod,
            _ => &mut self.ifisp[i],
        }
    }

    fn fisp(&mut self, i: i32) -> i32 {
        *self.fisp_mut(i)
    }

    /// Read a list record of the input tape into `scr` from word 1; the
    /// result is the first word of its last page.
    fn list(&mut self, c: &mut Ctx, from: &str, nb: &mut i32, nw: &mut i32) -> i32 {
        let mut l = 1;
        while *nb != 0 {
            l = l + *nw;
            c.moreio(self.ngendf, 0, 0, &mut self.scr.at(l), nb, nw);
            if l + *nw - 1 > NWSCR {
                c.error(from, "storage exceeded", " ");
            }
        }
        l
    }

    /// Make room for `scr(k)`: the Fortran checks some limits too late, or
    /// not at all.
    fn room(&mut self, k: i32) {
        if k > self.scr.len() {
            self.scr.0.resize(k as usize + SLACK, 0.0);
        }
    }

    /// Store materials from ngendf.
    fn wminit(&mut self, c: &mut Ctx) {
        let (mut nb, mut nw) = (0, 0);
        let ngendf = self.ngendf;

        //--read gendf tape for groups and flags
        let ngnd1 = self.ngnd + 1;
        self.egb = RV::new(ngnd1.max(0) as usize);
        c.repoz(ngendf);
        c.tpidio(ngendf, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
        c.contio(ngendf, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
        if c.math != self.mat {
            c.error("wminit", "desired material is not on gendf tape", " ");
        }
        let iza = nint(c.c1h);
        self.iznum = iza / 1000;
        self.awr = c.c2h;
        self.uff = RV::new(self.ngnd.max(0) as usize + SLACK);
        let nz = c.l2h;
        let ntw = c.n2h;
        c.listio(ngendf, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
        self.tempr[1] = c.c1h;
        let i1 = 7 + ntw + nz;
        let ngn = c.l1h;
        if ngn != self.ngnd {
            c.error("wminit", "incorrect group structure", " ");
        }
        // (only the first page of the record is read)
        for i in 1..=ngnd1 {
            self.egb[i] = self.scr[ngnd1 - i + i1];
        }
        // check for presence of mf3, mt252, mf3, mt18 and mf6, mt18.
        let (mut i318, mut mess3, mut i618, mut mess6, mut i252) = (false, false, false, false, false);
        c.tosend(ngendf, 0, 0, &mut self.scr.all());
        loop {
            // label 130
            c.contio(ngendf, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
            if c.math == 0 {
                break;
            }
            if c.mfh == 0 || c.mth == 0 {
                continue;
            }
            let fission = c.mth >= 18 && c.mth <= 38;
            if fission && (c.mfh == 3 || c.mfh == 6) {
                let (has18, messd) = if c.mfh == 3 { (&mut i318, &mut mess3) } else { (&mut i618, &mut mess6) };
                if c.mth > 21 && c.mth < 38 {
                } else if c.mth == 18 {
                    *has18 = true;
                } else if *has18 && !*messd {
                    let s = format!(
                        "mat {} mf {} has both mt18 and mt{}",
                        ffmt::i(c.math, 4),
                        ffmt::i(c.mfh, 2),
                        ffmt::i(c.mth, 2)
                    );
                    c.mess("wminit", &s, "mt18 will be used");
                    *messd = true;
                    if mess3 && mess6 {
                        break;
                    }
                }
            } else if c.mfh == 3 && c.mth == 252 {
                i252 = true;
            }
            // label 125
            c.tosend(ngendf, 0, 0, &mut self.scr.all());
        }
        // label 150
        if !i252 {
            let s = format!("mat {} has no mf3, mt252 ", ffmt::i(self.mat, 4));
            c.mess("wminit", &s, "isotropic c.m.scattering will be assumed");
        }

        //--check the number of temperatures and sigma zeroes
        let mut jtemp = 1;
        c.math = self.mat;
        while c.math == self.mat {
            c.contio(ngendf, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
            if c.math == self.mat {
                jtemp = jtemp + 1;
                c.listio(ngendf, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
                self.tempr[jtemp] = c.c1h;
                c.tomend(ngendf, 0, 0, &mut self.scr.all());
            }
        }
        if self.ntemp == 0 {
            self.ntemp = jtemp;
        }
        if self.ntemp > jtemp {
            self.ntemp = jtemp;
        }
        if self.ires > 0 && self.ntemp < self.ires {
            self.ires = jtemp;
        }
        if self.nsigz == 0 {
            self.nsigz = nz;
        }
        if self.nsigz > nz {
            self.nsigz = nz;
        }
        c.io.so(&format!(
            "\n processing{} temperatures\n processing{} sigma zeroes",
            ffmt::i(self.ntemp, 3),
            ffmt::i(self.nsigz, 3)
        ));
        let mut nwflx = self.ntemp * self.nsigz * self.nrg;
        if self.ires > self.ntemp {
            nwflx = self.ires * self.nsigz * self.nrg;
        }
        self.flux = RV::new(nwflx.max(0) as usize + SLACK);

        //--print out group structure
        if self.iprint > 0 {
            c.io.so("\n group structure\n ---------------");
            list6(c, &self.egb, 1, ngnd1);
        }
    }

    /// Process effective resonance integrals.
    fn resint(&mut self, c: &mut Ctx) {
        //--allocate storage.
        if self.ires == 0 {
            return;
        }
        let (mut nb, mut nw) = (0, 0);
        let (ngendf, ngnd, nfg, nrg) = (self.ngendf, self.ngnd, self.nfg, self.nrg);
        let (ires, nsigz) = (self.ires, self.nsigz);
        c.io.so("\n ***resonance integrals***");
        let ntsr = (ires * nsigz * nrg).max(0) as usize + SLACK;
        let mut sabs = RV::new(ntsr);
        let mut snux = RV::new(ntsr);
        let mut snsf = RV::new(ntsr);
        let nwflxr = ires * nsigz;
        let mut flxr = RV::new(nwflxr.max(0) as usize + SLACK);
        let mut sigz = RV::new(nsigz.max(0) as usize);
        let mut abs = RV::new(ires.max(1) as usize);
        let mut elas = RV::new(ntsr);
        let nghi = ngnd - nfg;
        let nglo = nghi - nrg + 1;

        //--read gendf data
        c.repoz(ngendf);
        c.tpidio(ngendf, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
        for jg in 1..=nrg {
            self.ig0 = nwflxr.max(0) + 1;
            for is in 1..=nwflxr {
                let i = (jg - 1) * nwflxr + is;
                sabs[i] = self.abs2[nfg + jg];
            }
        }
        let mut jtemp = 0;
        let mut jfiss = 1;
        let mut xid = 0.0;

        //--loop over temperatures
        loop {
            // label 130
            c.contio(ngendf, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
            if c.math < 0 {
                break;
            }
            let ntw = c.n2h;
            c.listio(ngendf, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
            jtemp = jtemp + 1;
            for i in 1..=nsigz {
                sigz[nsigz - i + 1] = self.scr[6 + ntw + i];
            }
            abs[jtemp] = 0.0;
            c.tosend(ngendf, 0, 0, &mut self.scr.all());

            //--loop over reactions
            loop {
                // label 310
                c.contio(ngendf, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
                if c.math == 0 {
                    break;
                }
                if c.mfh == 0 || c.mth == 0 {
                    continue;
                }
                xid = f64::from(self.mat);
                let nl = c.l1h;
                let nz = c.l2h;

                //--loop over groups for this reaction
                loop {
                    // label 140
                    c.listio(ngendf, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
                    let mth = c.mth;
                    if (mth >= 18 && mth <= 21 || mth == 38) && self.inorf > 0 {
                        break;
                    }
                    if c.mfh != 3 {
                        break;
                    }
                    if mth != 1 && mth != 2 {
                        if mth < 18 || mth > 150 {
                            break;
                        }
                        if mth > 21 && mth < 102 && mth != 38 {
                            break;
                        }
                    }
                    let ig = c.n2h;
                    // (for a record of more than one page, l is the start of
                    // the last page, not of the record)
                    let l = self.list(c, "resint", &mut nb, &mut nw);
                    if (mth == 1 && ig == ngnd - self.igref + 1) || (ig >= nglo && ig <= nghi) {
                        // label 172
                        let kg = ngnd - ig + 1;
                        let jg = kg - nfg;
                        let mut lim = nsigz;
                        if nsigz > nz {
                            lim = nz;
                        }
                        let scr = &self.scr;
                        let iadd = nsigz + nsigz * (jtemp - 1 + ires * (jg - 1));
                        let loca = l + LZ + nl * (nz - 1);
                        match mth {
                            //--absorption
                            102 => {
                                for jz in 1..=lim {
                                    sabs[iadd - jz + 1] += scr[nl * jz + loca];
                                }
                                abs[jtemp] = 1.0;
                            }
                            //--flux
                            1 => {
                                if jg >= 1 && jg <= nrg {
                                    let loc = iadd + 1;
                                    let loca = l + LZ - nl;
                                    for jz in 1..=lim {
                                        self.flux[loc - jz] = scr[nl * jz + loca];
                                    }
                                }
                                // reference group flux
                                if kg == self.igref {
                                    for jz in 1..=lim {
                                        let loca = l + LZ + nl * (jz - 1);
                                        let loc = 1 + nsigz - jz + nsigz * (jtemp - 1);
                                        flxr[loc] = scr[loca];
                                    }
                                }
                            }
                            //--fission
                            18 => {
                                for jz in 1..=lim {
                                    snsf[iadd - jz + 1] += scr[nl * jz + loca];
                                }
                                jfiss = 3;
                                for jz in 1..=lim {
                                    sabs[iadd - jz + 1] += scr[nl * jz + loca];
                                }
                            }
                            //--elastic
                            2 => {
                                for jz in 1..=lim {
                                    elas[iadd - jz + 1] += scr[nl * jz + loca];
                                }
                            }
                            _ => break,
                        }
                    }

                    //--continue group loop
                    if ig >= ngnd {
                        break;
                    }
                }
                // label 300
                c.tosend(ngendf, 0, 0, &mut self.scr.all());
            }

            //--continue loop over temperatures
            if jtemp >= ires {
                break;
            }
        }

        //--desired data is loaded.
        //--calculate nu times sigma f
        if jfiss != 1 {
            for jg in 1..=nrg {
                let locn = nfg + jg;
                for jz in 1..=nsigz {
                    for jtem in 1..=ires {
                        let iterm = jz - 1 + nsigz * ires * (jg - 1) - nsigz;
                        let ioff = nsigz * jtem + iterm;
                        snux[ioff + 1] = snsf[ioff + 1] * self.snu[locn];
                    }
                }
            }
        }

        // (the Fortran reads before the start of the array if there is no
        // value for the first temperature; here it is zero)
        let before = |a: &RV, i: i32| if i < 1 { 0.0 } else { a[i] };

        //--check flux arrays for temperature dependence.
        for jz in 1..=nsigz {
            for it in 1..=ires {
                if flxr[jz + nsigz * (it - 1)] == ZERO {
                    flxr[jz + nsigz * (it - 1)] = before(&flxr, jz + nsigz * (it - 2));
                }
            }
        }
        for jg in 1..=nrg {
            for jz in 1..=nsigz {
                for it in 1..=ires {
                    let index = 1 + jz - 1 + nsigz * (it - 1 + ires * (jg - 1));
                    if self.flux[index] == ZERO {
                        let indexl = 1 + jz - 1 + nsigz * (it - 2 + ires * (jg - 1));
                        self.flux[index] = before(&self.flux, indexl);
                    }
                }
            }
        }

        //--correct non-temperature dependent absorption if necessary
        if ires != 1 {
            for it in 1..=ires {
                if abs[it] <= ZERO {
                    for jg in 1..=nrg {
                        // (one word too far, as in the Fortran)
                        let loc = 1 + nsigz * (it - 2 + ires * (jg - 1));
                        let loca = loc + nsigz;
                        for jz in 1..=nsigz {
                            sabs[jz + loca] = sabs[jz + loca] + before(&sabs, jz + loc);
                        }
                    }
                }
            }
        }

        //--convert njoy cross sections to resonance integrals
        for jg in 1..=nrg {
            let siglam = self.spot[nfg + jg] * self.glam[jg];
            for it in 1..=ires {
                let loc = 1 + nsigz * (it - 1 + ires * (jg - 1));
                for iz in 1..=nsigz {
                    let sigb = sigz[iz] + siglam;
                    let siga = sabs[loc + iz - 1];
                    let sig = snux[loc + iz - 1];
                    sabs[loc + iz - 1] = sigb * siga / (sigb + siga);
                    snux[loc + iz - 1] = sigb * sig / (sigb + siga);
                }
            }
        }

        //--write out results
        self.rsiout(c, xid, jfiss, &sabs, &snux, &flxr, &sigz, &elas);
    }

    /// Write resonance integrals.
    fn rsiout(&mut self, c: &mut Ctx, xid: f64, ifiss: i32, sabs: &RV, snux: &RV, flxr: &RV, sigz: &RV, elas: &RV) {
        const NMAX: i32 = 5;
        const NCOL: i32 = 8;
        let (ires, nsigz, nfg, nrg) = (self.ires, self.nsigz, self.nfg, self.nrg);
        let nscr = NSCR1;
        c.openz(-nscr, 1);
        c.repoz(-nscr);
        let ntnp = ires * nsigz;
        let mut r = RecW::new();
        r.i(ntnp);
        c.io.write_rec(nscr, r);
        let mut r = RecW::new();
        r.r(xid).i(ires).i(nsigz);
        c.io.write_rec(nscr, r);
        for jg in 1..=nrg {
            let siglam = self.spot[nfg + jg] * self.glam[jg];
            let loc = 1 + ires * nsigz * (jg - 1);
            let mut put = |a: &RV| {
                let mut r = RecW::new();
                r.rs(part(&self.tempr, 1, ires));
                for j in 1..=nsigz {
                    r.r(sigz[j] + siglam);
                }
                r.rs(part(a, loc, loc - 1 + ntnp));
                c.io.write_rec(nscr, r);
            };
            put(sabs);
            if ifiss == 3 {
                put(snux);
            }
            if self.iverw != 4 {
                put(elas);
            }
        }
        let n = nsigz.min(NMAX);
        let m = n.max(4);
        let under = |n: i32| UNDL.repeat(n.max(0) as usize);
        c.io.so("\n temperatures (down)\n -------------------");
        c.io.so(&lines(part(&self.tempr, 1, ires), 9, 11, 3, " "));
        c.io.so("\n potential cross sections (across)\n ---------------------------------");
        c.io.so(&lines(part(sigz, 1, nsigz), 9, 11, 3, " "));

        // the values of one group and temperature: 8 on the first line, for
        // the first temperature after the group number
        let table = |c: &mut Ctx, jg: i32, it: i32, v: &[f64]| {
            let (first, rest) = v.split_at(v.len().min(NCOL as usize));
            let lead = " ".repeat(10);
            if it == 1 {
                c.io.so(&format!("\n{}     {}", ffmt::i(jg, 5), lines(first, 9, 13, 5, "")));
            } else {
                c.io.so(&lines(first, 9, 13, 5, &lead));
            }
            if !rest.is_empty() {
                c.io.so(&lines(rest, 9, 13, 5, &lead));
            }
        };

        if self.iprint >= 2 {
            c.io.so(&format!(
                "\n group      flux per unit lethargy normalized at group {}\n ----------{}",
                ffmt::i(self.igref, 3),
                under(m)
            ));
            let mut v = vec![0.0; nsigz.max(0) as usize];
            let n = self.ngnd + 1;
            for ig in 1..=nrg {
                for it in 1..=ires {
                    let locf = nsigz * (it - 1 + ires * (ig - 1));
                    let locr = nsigz * (it - 1);
                    for jz in 1..=nsigz {
                        let refflx = flxr[jz + locr] / log(beside(&self.egb, n, self.igref) / beside(&self.egb, n, self.igref + 1));
                        let mut x = self.flux[jz + locf] / log(self.egb[nfg + ig] / self.egb[nfg + ig + 1]);
                        x = x / refflx;
                        v[(jz - 1) as usize] = x;
                    }
                    if it == 1 {
                        table(c, ig + nfg, it, &v);
                    } else {
                        // (here with 9 values on the first line)
                        c.io.so(&lines(&v, 9, 13, 5, &" ".repeat(10)));
                    }
                }
            }
        }

        if self.iprint == 0 {
            return;
        }
        let tables = |c: &mut Ctx, title: &str, a: &RV| {
            c.io.so(&format!("\n group      {}\n ----------{}", title, under(n)));
            for ig in 1..=nrg {
                for it in 1..=ires {
                    let loca = nsigz * (it - 1 + ires * (ig - 1));
                    table(c, ig + nfg, it, part(a, loca + 1, loca + nsigz));
                }
            }
        };
        tables(c, "absorption", sabs);
        if ifiss >= 2 {
            tables(c, "fission yield", snux);
        }
        if self.iverw != 4 {
            tables(c, "shielded total scattering cross sections", elas);
        }
    }

    /// Process cross sections.
    fn xsecs(&mut self, c: &mut Ctx) {
        const DILINF: f64 = 1.0e10;
        let (mut nb, mut nw) = (0, 0);
        let (ngendf, ngnd, nfg, nrg) = (self.ngendf, self.ngnd, self.nfg, self.nrg);

        //--allocate storage.
        c.io.so("\n ***cross sections***");
        // (group ngnd+1 is the constant spectrum, ig=0)
        let n = ngnd.max(0) as usize + SLACK;
        self.snu = RV::new(n);
        self.spot = RV::new(n);
        self.abs2 = RV::new(n);
        let ngndsq = ngnd * ngnd;
        let mut x = Xs {
            l1: IV::new(n),
            l2: IV::new(n),
            xs: RV::new(ngndsq as usize + SLACK),
            sn2n: RV::new(n),
            sdp: RV::new(n),
            xtr: RV::new(n),
            snus: RV::new(n),
            sf0: RV::new(n),
            ab0: RV::new(n),
        };
        let mut sfi = RV::new(n);
        let mut chi = RV::new(n);
        let mut cspc = RV::new(n);
        // (not set to zero for each temperature)
        let mut abs1 = RV::new(n);
        let mut scat = RV::new(n);
        let mut xi = RV::new(n);
        let mut csp1 = RV::new(n);
        self.nfiss = 0;
        let ngr1 = nfg + nrg;
        let mut p1nrm = 1.0;

        //--read gendf data
        c.repoz(ngendf);
        c.tpidio(ngendf, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
        self.isg = 0;
        if self.sgref < DILINF {
            self.isg = 1;
        }
        let mut jtemp = 0;
        let mut i318 = false;
        let (mut jfisd, mut jfist, mut jfspd, mut jfspt, mut jfspp) = (false, false, false, false, false);
        let mut jfiss = 0;
        let mut jfis = 0;
        let mut jn2n = 0;
        // preset aver.log.decrement per collision assuming isotropic scatt.
        let mut alf = (self.awr - 1.0) / (self.awr + 1.0);
        alf = alf * alf;
        let xxi = 1.0 + log(alf) * alf / (1.0 - alf);

        //--loop over temperatures
        loop {
            // label 140
            for i in 1..=ngnd {
                csp1[i] = 0.0;
                self.spot[i] = self.sigp;
                xi[i] = xxi;
                self.abs2[i] = 0.0;
                x.sf0[i] = 0.0;
                sfi[i] = 0.0;
                x.snus[i] = 0.0;
                cspc[i] = 0.0;
                chi[i] = 0.0;
                scat[i] = 0.0;
                x.sn2n[i] = 0.0;
                x.l1[i] = ngnd;
                x.l2[i] = 1;
            }
            x.xs.0[..ngndsq as usize].fill(0.0);
            let mut dnorm = 0.0;
            self.ig0 = 0;
            let mut nth1 = 0;
            let mut nth = 0;
            let mut if6 = false;
            c.contio(ngendf, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
            if c.math != self.mat {
                break;
            }
            let mut nz = c.l2h;
            let ntw = c.n2h;
            c.listio(ngendf, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
            let mut iz = 0;
            for i in 1..=nz {
                if (self.sgref - self.scr[6 + ntw + i]).abs() <= self.sgref / 100.0 {
                    iz = i;
                    break;
                }
            }
            if iz == 0 {
                let s = format!("ref. sig0{} not on the list", ffmt::e1p(self.sgref, 10, 3));
                c.mess("xsecs ", &s, "first entry used as default");
                iz = 1;
                self.sgref = self.scr[6 + ntw + iz];
            }
            if self.isg > 0 {
                self.isg = iz;
            }
            let isg = self.isg;
            jtemp = jtemp + 1;
            c.tosend(ngendf, 0, 0, &mut self.scr.all());
            let mut jic = false;

            //--loop over reactions
            loop {
                // label 150
                c.contio(ngendf, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
                if c.math == 0 {
                    break;
                }
                if c.mfh == 0 || c.mth == 0 {
                    continue;
                }
                let nl = c.l1h;
                nz = c.l2h;

                //--loop over groups
                loop {
                    // label 160
                    c.listio(ngendf, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
                    let ng2 = c.l1h;
                    let ig2lo = c.l2h;
                    let ig = c.n2h;
                    self.list(c, "xsecs", &mut nb, &mut nw);
                    let jg = ngnd - ig + 1;
                    let l = 1;
                    let (mfh, mth) = (c.mfh, c.mth);
                    let scr = &self.scr;
                    // the first cross section, or the one for the reference
                    // sigma zero
                    let dil = l + LZ + nl * nz;
                    let at_ref = if isg > 0 && nz >= iz { l + LZ + nl * (iz - 1 + nz) } else { dil };

                    //--branch according to type of data
                    let go = if mth == 452 {
                        //--fission nu and chi from 3/452 and 5/452
                        if jtemp > 1 {
                            Go::Section
                        } else {
                            if jfiss == 0 {
                                jfiss = 1;
                            }
                            if mfh != 5 {
                                // total fission yield
                                jfist = true;
                                self.snu[jg] = scr[l + LZ + 1];
                                Go::Group
                            } else {
                                if self.isof != 0 {
                                    jfspt = true;
                                    for i in 2..=ng2 {
                                        let jg2 = ngnd - ig2lo - i + 3;
                                        if jg2 >= 1 && jg2 <= ngnd {
                                            self.uff[jg2] = scr[l + LZ + nl * (i - 1)];
                                        }
                                    }
                                }
                                Go::Section
                            }
                        }
                    } else if mth == 455 {
                        //--delayed fission contributions from 3/455 and 5/455
                        if jtemp > 1 {
                            Go::Section
                        } else {
                            if mfh != 5 {
                                jfisd = true;
                                let loca = l + LZ;
                                x.snus[jg] = x.snus[jg] + scr[loca + 1] * scr[loca + 2];
                                dnorm = dnorm + scr[loca] * scr[loca + 1] * scr[loca + 2];
                            } else {
                                jfspd = true;
                                for i in 2..=ng2 {
                                    let locc = 1 + ngnd - ig2lo - i + 2;
                                    for ll in 1..=nl {
                                        chi[locc] = chi[locc] + dnorm * scr[l + LZ + ll - 1 + nl * (i - 1)];
                                    }
                                }
                            }
                            Go::Group
                        }
                    } else if mfh == 3 && mth >= 102 && mth <= 150 {
                        //--absorption cross section
                        if mth == 102 {
                            abs1[jg] = scr[at_ref];
                        } else {
                            self.abs2[jg] = self.abs2[jg] + scr[dil];
                        }
                        Go::Group
                    } else if mfh == 3 && (mth >= 18 && mth <= 21 || mth == 38) {
                        //--fission cross section
                        if mth == 18 {
                            i318 = true;
                        }
                        if mth != 18 && i318 {
                            Go::Section
                        } else {
                            sfi[jg] = sfi[jg] + scr[dil];
                            x.sf0[jg] = x.sf0[jg] + scr[at_ref];
                            Go::Group
                        }
                    } else if mfh == 3 && mth == 1 {
                        //--p1-flux for transport correction (if not read in from input)
                        //--normalize the input current to the first common njoy p1-flux
                        let mut loca = l + LZ + nl * (nz - 1);
                        if isg > 0 && nz >= iz {
                            loca = l + LZ + nl * (iz - 1);
                        }
                        if nl > 1 {
                            loca = loca + 1;
                        }
                        if self.p1flx[jg] == 0.0 {
                            self.p1flx[jg] = scr[loca];
                            p1nrm = 1.0;
                        } else {
                            if p1nrm == 1.0 {
                                p1nrm = scr[loca] / self.p1flx[jg];
                            }
                            self.p1flx[jg] = self.p1flx[jg] * p1nrm;
                        }
                        Go::Group
                    } else if mfh == 3 && mth == 2 {
                        //--elastic cross section
                        Go::Group
                    } else if mfh == 3 && (mth == 16 || mth == 24 || (mth >= 875 && mth <= 891 && jn2n != 16)) {
                        //--n2n cross section
                        if mth == 16 {
                            jn2n = 16;
                        }
                        x.sn2n[jg] = x.sn2n[jg] + scr[dil];
                        Go::Group
                    } else if mfh == 3 && (mth == 17 || mth == 25) {
                        //--n3n, n3n-alpha cross section
                        x.sn2n[jg] = x.sn2n[jg] + 2.0 * scr[dil];
                        Go::Group
                    } else if mfh == 3 && mth == 252 {
                        //--log slowing down
                        xi[jg] = scr[dil];
                        Go::Group
                    } else if mfh == 3 && mth == self.mti {
                        //--incoherent thermal scattering
                        if ig > nth1 && scr[dil] != ZERO {
                            nth1 = ig;
                        }
                        nth = ngnd - nth1 + 1;
                        Go::Group
                    } else if mfh != 6 {
                        Go::Section
                    } else if mth != 2 && (mth == self.mti || mth == self.mtc) || (mth == 2 && jg >= nth) {
                        //--temperature-dependent file 6 matrices
                        // (mt2 is never here as mti or mtc: the Fortran takes its
                        // groups above the thermal ones at label 301)
                        if mth != 2 {
                            jic = true;
                            let mut max = 0;
                            let mut min = ngnd;
                            for i in 2..=ng2 {
                                let ig2 = ig2lo + i - 2;
                                if ig2 >= 1 && ig2 <= ngnd {
                                    let jg2 = ngnd - ig2 + 1;
                                    let mut loca = l + LZ + nl * nz * (i - 1);
                                    if isg > 0 && nz >= iz {
                                        loca = loca + nl * (iz - 1);
                                    }
                                    if scr[loca] != ZERO && (jg2 - jg >= -1 || scr[loca] >= ZERO) {
                                        let loc = 1 + jg - 1 + ngnd * (jg2 - 1);
                                        x.xs[loc] = x.xs[loc] + scr[loca];
                                        scat[jg] = scat[jg] + scr[loca];
                                        // for the thermal groups
                                        // accumulate csp1,
                                        // the sum of the p1 components of scattering
                                        // from group i to group j for all j
                                        if jg > ngr1 {
                                            csp1[jg] = csp1[jg] + scr[loca + 1];
                                        }
                                        max = max.max(jg2);
                                        min = min.min(jg2);
                                    }
                                }
                            }
                            x.l1[jg] = x.l1[jg].min(min);
                            x.l2[jg] = x.l2[jg].max(max);
                        }
                        Go::Group
                    } else if jtemp > 1 && mth != 2 {
                        Go::Group
                    } else {
                        //--temperature-independent file 6 matrices
                        // label 301
                        if !if6 {
                            if nth1 == 0 {
                                nth1 = ngnd - nfg - nrg;
                            }
                            nth = ngnd - nth1 + 1;
                            if6 = true;
                        }
                        if mth >= 18 && mth <= 21 || mth == 38 {
                            //--process nu*sigf and chi from fission matrix
                            if ig != 0 {
                                jfiss = 2;
                                jfspp = true;
                                let locf = l + LZ;
                                for i in 2..=ng2 {
                                    let loca = l + LZ + nl * nz * (i - 1);
                                    if ig2lo != 0 {
                                        // matrix part
                                        x.snus[jg] = x.snus[jg] + scr[loca];
                                        let locc = 1 + ngnd - i - ig2lo + 2;
                                        chi[locc] = chi[locc] + scr[locf] * scr[loca];
                                    } else {
                                        // production part
                                        for k in 1..=ngnd {
                                            x.snus[jg] = x.snus[jg] + cspc[k] * scr[loca];
                                            let locc = 1 + ngnd - k;
                                            chi[locc] = chi[locc] + cspc[k] * scr[loca - 1] * scr[loca];
                                        }
                                    }
                                }
                            } else {
                                // spectrum part
                                for i in 1..=ng2 {
                                    cspc[ig2lo + i - 1] = scr[l + LZ + nl * nz * (i - 1)];
                                }
                            }
                            Go::Group
                        } else if mth == 2 && jg >= nth {
                            Go::Section
                        } else if mth >= 221 && mth <= 250 {
                            Go::Section
                        } else {
                            let mut max = 0;
                            let mut min = ngnd;
                            for i in 2..=ng2 {
                                let ig2 = ig2lo + i - 2;
                                if ig2 >= 1 && ig2 <= ngnd {
                                    let jg2 = ngnd - ig2 + 1;
                                    let mut loca = l + LZ + nl * nz * (i - 1);
                                    if mth == 2 {
                                        loca = l + LZ + nl * nz * (i - 1) + (nz - 1) * nl;
                                        if isg > 0 && nz >= iz {
                                            loca = l + LZ + nl * nz * (i - 1) + nl * (iz - 1);
                                        }
                                    }
                                    let loc = 1 + jg - 1 + ngnd * (jg2 - 1);
                                    x.xs[loc] = x.xs[loc] + scr[loca];
                                    scat[jg] = scat[jg] + scr[loca];
                                    max = max.max(jg2);
                                    min = min.min(jg2);
                                    // for fast and resonance groups
                                    // accumulate csp1,
                                    // the sum of the p1 components of scattering
                                    // from group j to i for all j
                                    if nl != 1 && jg2 < nth {
                                        csp1[jg2] = csp1[jg2] + scr[loca + 1] * self.p1flx[jg] / self.p1flx[jg2];
                                    }
                                }
                            }
                            x.l1[jg] = x.l1[jg].min(min);
                            x.l2[jg] = x.l2[jg].max(max);
                            Go::Group
                        }
                    };

                    //--continue loop over groups
                    if matches!(go, Go::Section) || ig >= ngnd {
                        break;
                    }
                }

                //--continue loop over reactions
                c.tosend(ngendf, 0, 0, &mut self.scr.all());
            }

            //--data is loaded for this temperature
            if jtemp <= 1 && jfiss >= 2 && (jfisd || !jfist) {
                // fix up nu if computed from matrix
                for i in 1..=ngnd {
                    if sfi[i] != ZERO {
                        self.snu[i] = x.snus[i] / sfi[i];
                    }
                }
                if !jfisd {
                    c.mess("xsecs", "nu-bar calculated from fission matrix", "only prompt contribution available");
                }
            }
            if !jic {
                jtemp = jtemp - 1;
                let s = format!("use only {} temps for mat {}", ffmt::i(jtemp, 2), ffmt::i(self.mat, 4));
                c.mess("xsecs", &s, "mti missing from higher temps");
                break;
            }
            // label 385
            if jfiss != 0 {
                // calculate nu*sigma f
                for i in 1..=ngnd {
                    x.snus[i] = self.snu[i] * x.sf0[i];
                }
            }
            // calculate total absorption
            for i in 1..=ngnd {
                x.ab0[i] = x.sf0[i] + abs1[i] + self.abs2[i] - x.sn2n[i];
            }
            // (the correction of l1 and l2 for the elastic matrix has no
            // effect: the Fortran never sets its limits)
            // correct transport
            for i in 1..=ngnd {
                if self.ip1opt > 0 {
                    let k = 1 + (i - 1) * (1 + ngnd);
                    x.xs[k] = x.xs[k] - csp1[i];
                }
                x.xtr[i] = scat[i] + x.ab0[i] - csp1[i];
            }
            // compute xx - slowing down power per unit lethargy
            if ngnd > 0 {
                // suppress upscattering from thermal into resonance groups
                suppress_upscatter(ngnd, ngr1 + 1, &mut x.l1, &mut x.xs);
            }
            for i in 1..=ngnd {
                x.sdp[i] = scat[i] * xi[i] / log(self.egb[i] / self.egb[i + 1]);
                // replace constant potential with scattering cross section
                if self.sigp == ZERO {
                    self.spot[i] = scat[i];
                }
            }
            if jtemp == 1 {
                jfis = 0;
                if self.ires > 0 {
                    jfis = 1;
                }
                if jfis >= 1 && jfiss > 0 {
                    jfis = 3;
                }
                if jfis > 1 && self.inorf > 0 {
                    jfis = 2;
                }
                if jfis == 0 && jfiss > 0 {
                    jfis = 4;
                }
            }

            //--print out the results
            self.xseco(c, jtemp, jfis, &x);
            i318 = false;
            self.ifiss = jfis;
            if self.isof != 0 && jtemp <= 1 && jfiss != 0 {
                // normalize chi
                // check for fission spectrum consistency
                if !jfspt {
                    if !jfspd || !jfspp {
                        c.mess("xsecs ", "spectrum calculated from fission matrix", "only prompt contribution available");
                    }
                    for i in 1..=ngnd {
                        self.uff[i] = chi[i];
                    }
                }
                // normalize the fission spectrum
                let mut cnorm = 0.0;
                for i in 1..=ngr1 {
                    if self.uff[i] > ZERO {
                        cnorm = cnorm + self.uff[i];
                        self.nfiss = i;
                    }
                }
                if cnorm > ZERO {
                    cnorm = 1.0 / cnorm;
                    self.ig0 = cnorm.to_bits() as i32;
                    for i in 1..=self.nfiss {
                        self.uff[i] = self.uff[i] * cnorm;
                    }
                }
            }

            //--continue loop over temperatures
            if jtemp >= self.ntemp && self.ntemp != 0 {
                break;
            }
        }

        //--xsecs is finished.
        if self.isof != 0 && self.iprint != 0 {
            c.io.so(&format!(
                "\n fission spectrum (groups 1 -{})\n --------------------------------",
                ffmt::i(self.nfiss, 3)
            ));
            list6(c, &self.uff, 1, self.nfiss);
        }
    }

    /// Write cross sections on nout and nsyso.
    fn xseco(&mut self, c: &mut Ctx, itemp: i32, ifiss: i32, x: &Xs) {
        let (ngnd, nfg, nrg, iprint) = (self.ngnd, self.nfg, self.nrg, self.iprint);
        let ngr0 = nfg + 1;
        let ngr1 = nfg + nrg;
        let nnt = ngr1;
        let i3 = |v: i32| ffmt::i(v, 3);
        let wide = |n: usize| "----------".repeat(n);

        //--temperature-independent data
        if itemp == 1 {
            //--set up scratch units for xsec output
            c.openz(-NSCR2, 1);
            c.openz(-NSCR3, 1);

            //--write temperature-independent part
            //--what is the correct definition of xx?---
            if self.iverw == 5 || self.iverw == 4 {
                let mut r = RecW::new();
                r.rs(part(&self.spot, ngr0, ngr1)).rs(part(&x.sdp, ngr0, ngr1));
                if self.iverw == 5 {
                    r.rs(part(&x.sn2n, 1, nfg));
                }
                r.rs(part(&x.xtr, 1, nnt)).rs(part(&x.ab0, 1, nnt));
                for _ in ngr0..=ngr1 {
                    r.r(ZERO);
                }
                r.rs(part(&self.glam, 1, nrg));
                c.io.write_rec(NSCR2, r);
            }
            if iprint != 0 {
                // (an integer in the Fortran, so 1/flux loses its fraction)
                let mut p1nrm = 1;
                if self.igref <= nnt {
                    p1nrm = int(1.0 / beside(&self.p1flx, ngnd, self.igref));
                }
                c.io.so(&format!(
                    "\n neutron current spectrum  (groups 1-{})\n ---------------------------------------",
                    i3(nnt)
                ));
                let v: Vec<f64> = part(&self.p1flx, 1, nnt).iter().map(|p| f64::from(p1nrm) * p).collect();
                c.io.so(&lines(&v, 6, 12, 4, ""));
                c.io.so(&format!(
                    "\n sigma potential (groups {}-{})\n ------------------------------",
                    i3(ngr0),
                    i3(ngr1)
                ));
                list6(c, &self.spot, ngr0, ngr1);
                c.io.so(&format!(
                    "\n scattering power per unit lethargy (groups {}-{})\n -------------------------------------------------",
                    i3(ngr0),
                    i3(ngr1)
                ));
                list6(c, &x.sdp, ngr0, ngr1);
                if self.iverw != 4 {
                    c.io.so(&format!("\n n,2n (groups 1-{})\n------------------", i3(nfg)));
                    list6(c, &x.sn2n, 1, nfg);
                }
                c.io.so(&format!(
                    "\n transport corrected total (groups 1-{})\n ---------------------------------------",
                    i3(nnt)
                ));
                list6(c, &x.xtr, 1, nnt);
                c.io.so(&format!("\n absorption (groups 1-{})\n ------------------------", i3(nnt)));
                list6(c, &x.ab0, 1, nnt);
                c.io.so(&format!(
                    "\n goldstein-cohen intermediate resonance factors (groups {}-{})\n {}-",
                    i3(ngr0),
                    i3(ngr1),
                    wide(6)
                ));
                list6(c, &self.glam, 1, nrg);
            }
            if ifiss > 1 {
                let mut r = RecW::new();
                r.rs(part(&x.snus, 1, nnt)).rs(part(&x.sf0, 1, nnt));
                c.io.write_rec(NSCR2, r);
                if iprint != 0 {
                    c.io.so(&format!("\n nu*fission (groups 1-{})\n ------------------------", i3(nnt)));
                    list6(c, &x.snus, 1, nnt);
                    c.io.so(&format!("\n fission (groups 1-{})\n ---------------------", i3(nnt)));
                    list6(c, &x.sf0, 1, nnt);
                }
            }
            if iprint > 0 {
                c.io.so("\n nonthermal p0 scattering matrix\n -------------------------------");
            }
            self.p0_matrix(c, NSCR2, 1, nnt, x);
            if iprint != 0 {
                c.io.so(&format!(
                    "\n thermal cross sections vs temperature (groups {}-{})\n {}--",
                    i3(nnt + 1),
                    i3(ngnd),
                    wide(5)
                ));
            }
        }

        //--write temperature-dependent part
        let nt0 = nnt + 1;
        let jtemp = ffmt::i(nint(self.tempr[itemp]), 4);
        if itemp == 1 {
            c.io.so("\n temperatures\n ------------");
            list6(c, &self.tempr, 1, self.ntemp);
        }
        let mut r = RecW::new();
        r.rs(part(&x.xtr, nt0, ngnd)).rs(part(&x.ab0, nt0, ngnd));
        c.io.write_rec(NSCR3, r);
        if iprint != 0 {
            c.io.so(&format!("\n transport corrected total at {} deg k\n {}---------", jtemp, wide(3)));
            list6(c, &x.xtr, nt0, ngnd);
            c.io.so(&format!("\n absorption at {} deg k\n ------------------------", jtemp));
            list6(c, &x.ab0, nt0, ngnd);
        }
        if ifiss > 1 {
            let mut r = RecW::new();
            r.rs(part(&x.snus, nt0, ngnd)).rs(part(&x.sf0, nt0, ngnd));
            c.io.write_rec(NSCR3, r);
            if iprint != 0 {
                c.io.so(&format!("\n nu*fission at {} deg k\n ------------------------", jtemp));
                list6(c, &x.snus, nt0, ngnd);
                c.io.so(&format!("\n fission at {} deg k\n ---------------------", jtemp));
                list6(c, &x.sf0, nt0, ngnd);
            }
        }
        if iprint > 0 {
            c.io.so(&format!(
                "\n thermal p0 scattering matrix at {} deg k\n ------------------------------------------",
                jtemp
            ));
        }
        self.p0_matrix(c, NSCR3, nt0, ngnd, x);
    }

    /// The p0 scattering matrix of the groups `from` to `to`, on the listing
    /// and on `nscr` (the Fortran has this text two times in `xseco`).
    fn p0_matrix(&mut self, c: &mut Ctx, nscr: i32, from: i32, to: i32, x: &Xs) {
        const NCOL: usize = 5;
        let (ngnd, iprint) = (self.ngnd, self.iprint);
        if iprint > 0 {
            let plus: String = (1..=4).map(|i| format!("          +{i}")).collect();
            c.io.so(&format!(
                " initl   final    cross section vs final group\n group   group    +0{}\n -----   -----   {}---------",
                plus,
                "----------".repeat(5)
            ));
        }
        let mut k = 0;
        for ia in from..=to {
            let lone = x.l1[ia];
            let ltwo = x.l2[ia];
            self.room(k + 2 + (ltwo - lone + 1).max(0));
            let lead = |ib: i32| format!(" {}    {}  ", ffmt::i(ia, 4), ffmt::i(ib, 4));
            if lone != ngnd || ltwo != 1 {
                k = k + 1;
                self.scr[k] = f64::from(ia - lone + 1);
                k = k + 1;
                self.scr[k] = f64::from(ltwo - lone + 1);
                // (a band of one group has a count but no value)
                if lone != ltwo {
                    let ks = k + 1;
                    for i in lone..=ltwo {
                        k = k + 1;
                        self.scr[k] = x.xs[1 + ia - 1 + ngnd * (i - 1)];
                    }
                    if iprint != 0 {
                        let v = part(&self.scr, ks, k);
                        let (first, rest) = v.split_at(v.len().min(NCOL));
                        c.io.so(format!("{}{}", lead(lone), lines(first, NCOL, 12, 4, "")).trim_end());
                        let mut ib = lone;
                        for row in rest.chunks(NCOL) {
                            ib = ib + NCOL as i32;
                            c.io.so(&format!("         {}  {}", ffmt::i(ib, 4), lines(row, NCOL, 12, 4, "")));
                        }
                    }
                }
            } else {
                k = k + 1;
                self.scr[k] = 1.0;
                k = k + 1;
                self.scr[k] = 0.0;
                if iprint != 0 {
                    c.io.so(&format!("{}{}", lead(lone), ffmt::e1p(ZERO, 12, 4)));
                }
            }
        }
        if k > NWSCR {
            c.error("xseco", "scratch storage exceeded", " ");
        }
        let mut r = RecW::new();
        r.i(k);
        c.io.write_rec(nscr, r);
        c.io.write_reals(nscr, part(&self.scr, 1, k));
    }

    /// Process P1 scattering matrix.
    fn p1scat(&mut self, c: &mut Ctx) {
        const IL: i32 = 2;
        //--allocate storage.
        if self.ip1opt == 1 {
            return;
        }
        let (mut nb, mut nw) = (0, 0);
        let (ngendf, ngnd, matd) = (self.ngendf, self.ngnd, self.mat);
        c.io.so("\n ***p1 scattering matrices***");
        let nther = ngnd - self.nfg - self.nrg;
        let n = ngnd.max(0) as usize;
        let mut l1 = IV::new(n);
        let mut l2 = IV::new(n);
        // (the Fortran does not set these four until it finds mf6, mt2; here
        // they have the values that it sets then)
        let mut l1e = IV(vec![ngnd; n]);
        let mut l2e = IV(vec![1; n]);
        let mut elas = RV::new(n * n);
        let mut sloc = RV::new(n * n);
        c.openz(-NSCR4, 1);
        let nscr = NSCR0;
        c.openz(-nscr, 1);

        //--read gendf data
        c.repoz(ngendf);
        c.tpidio(ngendf, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
        let mut mtelas = false;
        let mut itd = false;
        l1.0.fill(ngnd);
        l2.0.fill(1);
        let mut jtemp = -1;
        let mut nth1 = 0;
        let mut nth = nther;
        let mut ip1 = false;
        // (not set in the Fortran before the first section of file 6: see ig0)
        let mut ig = self.ig0;
        // (these two keep their values for a record of file 3)
        let (mut ng2, mut ig2lo) = (0, 0);

        //--search for required reactions.
        loop {
            // label 125
            c.contio(ngendf, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
            if c.math == 0 {
                // label 200
                if jtemp <= 0 {
                    //--write non-temperature dependent matrix on scratch tape.
                    c.repoz(-nscr);
                    for l in [&l1, &l2] {
                        let mut r = RecW::new();
                        for v in &l.0 {
                            r.i(*v);
                        }
                        c.io.write_rec(nscr, r);
                    }
                    c.io.write_reals(nscr, &sloc.0);
                    c.repoz(-nscr);
                    c.repoz(ngendf);
                    c.tpidio(ngendf, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
                    c.findf(matd, 1, 451, ngendf);
                    nth = nth1;
                    continue;
                }

                //--desired data is loaded
                if !ip1 {
                    let s = format!("no p1 matrices found for mat {}", ffmt::i(matd, 4));
                    c.error("p1scat", &s, " ");
                }
                if self.mti > 0 && !itd {
                    let s = format!("no temperature-dependent reactions for mat {}", ffmt::i(matd, 4));
                    c.error("p1scat", &s, " ");
                }
                if !mtelas {
                    for i in 1..=ngnd {
                        l1[i] = l1[i].min(l1e[i]);
                        l2[i] = l2[i].max(l2e[i]);
                    }
                    for (s, e) in sloc.0.iter_mut().zip(&elas.0) {
                        *s = *s + *e;
                    }
                }

                //--suppress upscattering from thermal into resonance groups
                suppress_upscatter(ngnd, self.nfg + self.nrg + 1, &mut l1, &mut sloc);

                //--print to output and to scratch tape
                self.p1sout(c, &l1, &l2, &sloc, jtemp);
                c.repoz(-nscr);
                for l in [&mut l1, &mut l2] {
                    c.io.read_rec_with(nscr, |r| l.0.iter_mut().for_each(|v| *v = r.i()));
                }
                c.io.read_rec_with(nscr, |r| r.rs(&mut sloc.0));
                mtelas = false;
                continue;
            }
            if c.math < 0 || c.math != matd {
                break;
            }
            if c.mfh == 0 || c.mth == 0 {
                continue;
            }
            if c.mfh == 1 && jtemp == self.ntemp {
                break;
            }
            let nl = c.l1h;
            if nl < IL && c.mfh != 1 {
                c.tosend(ngendf, 0, 0, &mut self.scr.all());
                continue;
            }
            let nz = c.l2h;

            //--loop over groups for this reaction; true: go to label 155
            let skip = loop {
                // label 140
                c.listio(ngendf, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
                let (mfh, mth) = (c.mfh, c.mth);
                if mfh == 1 {
                    jtemp = jtemp + 1;
                }
                if mfh != 3 {
                    if mfh != 6 {
                        break true;
                    }
                    if mth == 2 && !mtelas {
                        mtelas = true;
                        l1e.0.fill(ngnd);
                        l2e.0.fill(1);
                        elas.0.fill(0.0);
                    }
                    ng2 = c.l1h;
                    ig2lo = c.l2h;
                    ig = c.n2h;
                    self.list(c, "p1scat", &mut nb, &mut nw);
                }
                // label 160
                if ig == 0 || ig > ngnd {
                    if ig < ngnd {
                        continue;
                    }
                    break false;
                }
                let jg = ngnd - ig + 1;
                let thermal = mth == self.mti || mth == self.mtc;

                if jtemp <= 0 {
                    //--store non-temperature dependent scattering matrix
                    if mfh == 3 {
                        //--coarse group flux
                        if mth != 1 {
                            break true;
                        }
                        if ig < ngnd {
                            continue;
                        }
                        break false;
                    }
                    if mth >= 18 && mth <= 21 || mth == 38 || mth == 2 {
                        break true;
                    }
                    if thermal {
                        // label 180
                        if ig > nth1 && ig <= nth {
                            nth1 = ig;
                        }
                        if ig < nth {
                            continue;
                        }
                        break true;
                    }
                    if mth >= 221 && mth <= 250 {
                        break true;
                    }
                } else {
                    //--add temperature-dependent reaction to matrix.
                    if mth != 2 && !thermal {
                        break true;
                    }
                    if mth == 2 && ig <= nth {
                        continue;
                    }
                    if mth == self.mti && ig > nth {
                        break true;
                    }
                    if mth == self.mtc && ig > nth && self.mtc != 0 {
                        break true;
                    }
                    itd = true;
                }
                for i in 2..=ng2 {
                    let ig2 = ig2lo + i - 2;
                    if ig2 != 0 && ig2 <= ngnd {
                        let jg2 = ngnd - ig2 + 1;
                        let mut jz = nz;
                        if self.isg > 0 && self.isg < nz {
                            jz = self.isg;
                        }
                        let loca = 1 + LZ + (IL - 1) + nl * nz * (i - 1) + (jz - 1) * nl;
                        let loc = 1 + jg - 1 + ngnd * (jg2 - 1);
                        sloc[loc] = sloc[loc] + self.scr[loca];
                        if jtemp > 0 && mth == 2 {
                            elas[loc] = elas[loc] + self.scr[loca];
                        }
                    }
                }
                ip1 = true;
                let l1t = ngnd - ig2lo - ng2 + 3;
                if l1t < l1[jg] && l1t != 0 && (jtemp > 0 || l1t <= ngnd) {
                    l1[jg] = l1t;
                }
                let l2t = l1t + ng2 - 2;
                if l2t > l2[jg] && l2t != l1t && l2t > 0 && l2t <= ngnd {
                    l2[jg] = l2t;
                }
                if jtemp > 0 && mth == 2 {
                    l1e[jg] = l1t;
                    if l2t != l1t {
                        l2e[jg] = l2t;
                    }
                }

                //--continue loop over groups
                if ig >= ngnd {
                    break false;
                }
            };
            if skip {
                // label 155
                c.tosend(ngendf, 0, 0, &mut self.scr.all());
            }
        }
    }

    /// Write P1 scattering matrices.
    fn p1sout(&mut self, c: &mut Ctx, l1: &IV, l2: &IV, sloc: &RV, it: i32) {
        const NCOL: usize = 5;
        let ngnd = self.ngnd;

        //--write p1 scattering matrix on nscr4
        let ktemp = nint(self.tempr[it]);
        if self.iprint > 1 {
            let plus: String = (1..=4).map(|i| format!("          +{i}")).collect();
            let wide = |n: usize| "----------".repeat(n);
            c.io.so(&format!(
                "\n p1 scattering matrix at {} deg k\n {}--------\n ig l1 l2    l1+0{}\n {}----",
                ffmt::i(ktemp, 4),
                wide(5),
                plus,
                wide(7)
            ));
        }
        for ig in 1..=ngnd {
            let lone = l1[ig];
            let ltwo = l2[ig];
            let mut j = 0;
            for i in lone..=ltwo {
                j = j + 1;
                self.scr[j] = sloc[1 + ig - 1 + ngnd * (i - 1)];
            }
            let v = part(&self.scr, 1, j);
            let mut r = RecW::new();
            r.i(ig).i(lone).i(ltwo);
            c.io.write_rec(NSCR4, r);
            c.io.write_reals(NSCR4, v);
            if self.iprint != 0 {
                let i3 = |v: i32| ffmt::i(v, 3);
                let (first, rest) = v.split_at(v.len().min(NCOL));
                c.io.so(format!("{}{}{}     {}", i3(ig), i3(lone), i3(ltwo), lines(first, NCOL, 12, 4, "")).trim_end());
                if !rest.is_empty() {
                    c.io.so(&lines(rest, NCOL, 12, 4, &" ".repeat(14)));
                }
            }
        }
    }

    /// Read the next record of `unit`: `n` reals into `scr` from word `from`.
    fn read(&mut self, c: &mut Ctx, unit: i32, from: i32, n: i32) {
        let n = n.max(0);
        self.room(from + n);
        let k = (from - 1) as usize;
        let to = &mut self.scr.0[k..k + n as usize];
        c.io.read_rec_with(unit, |r| r.rs(to));
    }

    /// `write(nout,'(1p,5e15.8)') (scr(i),i=from,from+n-1)`.
    fn data(&self, c: &mut Ctx, from: i32, n: i32) {
        write_lines(c, self.nout, &lines(part(&self.scr, from, from + n - 1), 5, 15, 8, ""));
    }

    /// Write the WIMS-format data on nout.
    fn wimout(&mut self, c: &mut Ctx, jcc: i32) {
        const MARK: &str = "      999999999";
        let nout = self.nout;
        let i15 = |v: i32| ffmt::i(v, 15);
        let i6 = |v: i32| ffmt::i(v, 6);
        let e15 = |v: f64| ffmt::e1p(v, 15, 8);

        //--print timer message
        let time = c.timer();
        c.io.so(&format!("\n ***output***{}{}s", " ".repeat(56), ffmt::f(time, 8, 1)));

        //--initialize.
        let ngr0 = self.nfg + 1;
        let ngr1 = self.nfg + self.nrg;
        let nnt = ngr1;

        //--retrieve fission flag
        let ifis = self.ifiss;
        let nrestb = i32::from(ifis > 0 && ifis < 4);
        let mut jfis = ifis;
        if self.ifprod == 1 {
            jfis = -1;
        }
        if self.ifprod == 2 {
            jfis = -2;
        }
        let mut nw = 4 * (ngr1 - ngr0 + 1) + 2 * nnt;
        if self.iverw == 5 {
            nw = nw + self.nfg;
        }

        //--write identifiers
        let ident = self.nfid;
        if self.iverw != 4 {
            c.io.write_line(nout, &i15(self.nfid));
            c.io.write_line(nout, &format!("{}{}", i15(ident), i15(1)));
        }

        //--write burnup data.
        if self.iburn >= 0 {
            if self.iburn == 0 && self.iverw != 4 {
                c.io.write_line(nout, &i15(0));
            }
            if jcc >= 8 {
                self.ifisp[4] = jfis;
            }
            c.io.write_line(nout, &format!("{}{}", i15(999999999), i15(3)));
            c.io.write_line(nout, &i15(jcc));
            let pairs: Vec<String> = (1..=jcc / 2).map(|i| [e15(self.yld[i]), i6(self.fisp(i))].into_iter().collect()).collect();
            let rows: Vec<String> = pairs.chunks(3).map(|r| r.concat()).collect();
            write_lines(c, nout, &rows.join("\n"));
            c.io.write_line(nout, &format!("{}{}", i15(999999999), i15(4)));
        }

        //--write material identifier data
        let awt = self.awr * AMASSN;
        c.io.write_line(
            nout,
            &format!(
                "{}{}{}{}{}{}{}",
                i6(ident),
                e15(awt),
                i6(self.iznum),
                i6(ifis),
                i6(self.ntemp),
                i6(nrestb),
                i6(self.isof)
            ),
        );

        //--write temperature-independent data
        //--potential, scatter, transport, absorption, (unused), lambda
        c.repoz(-NSCR2);
        self.read(c, NSCR2, 1, nw);
        self.data(c, 1, nw);
        if ifis > 1 {
            // nu*fission, fission
            nw = 2 * nnt;
            self.read(c, NSCR2, 1, nw);
            self.data(c, 1, nw);
        }
        // nonthermal scattering matrix
        let ndat = c.io.read_rec_with(NSCR2, |r| r.i());
        c.io.write_line(nout, &i15(ndat));
        if ndat > 0 {
            self.read(c, NSCR2, 1, ndat);
            self.data(c, 1, ndat);
        }

        //--write temperature-dependent data
        c.repoz(-NSCR3);
        write_lines(c, nout, &lines(part(&self.tempr, 1, self.ntemp), 5, 15, 8, ""));
        let nt0 = nnt + 1;
        for _ in 1..=self.ntemp {
            nw = 2 * (self.ngnd - nt0 + 1);
            // transport, absorption
            self.read(c, NSCR3, 1, nw);
            self.data(c, 1, nw);
            if ifis > 1 {
                // nu*fission, fission
                self.read(c, NSCR3, 1, nw);
                self.data(c, 1, nw);
            }
            // thermal scattering matrix
            let ndat = c.io.read_rec_with(NSCR3, |r| r.i());
            c.io.write_line(nout, &i15(ndat));
            if ndat != 0 {
                self.read(c, NSCR3, 1, ndat);
                self.data(c, 1, ndat);
            }
        }
        if self.iverw == 4 {
            c.io.write_line(nout, MARK);
        }

        //--write resonance data
        if self.ires != 0 {
            c.repoz(-NSCR1);
            let ntnp = c.io.read_rec_with(NSCR1, |r| r.i());
            let (jres, jsigz) = c.io.read_rec_with(NSCR1, |r| {
                r.r();
                (r.i(), r.i())
            });
            let head = format!("{}{}{}", e15(self.rdfid), i6(jres), i6(jsigz));
            let nw = jres + jsigz + ntnp;
            for _ in 1..=self.nrg {
                // temperatures, sig pots, resonance integrals; then
                // temperatures, sig pots, fission resonance integrals
                for _ in 0..if ifis == 3 { 2 } else { 1 } {
                    if self.iverw == 4 {
                        c.io.write_line(nout, &i15(ntnp));
                    }
                    c.io.write_line(nout, &head);
                    self.read(c, NSCR1, 2, nw);
                    self.data(c, 2, nw);
                }
                if self.iverw == 4 {
                    c.io.write_line(nout, MARK);
                }
            }
            if self.iverw != 4 {
                for _ in 1..=self.nrg {
                    c.io.write_line(nout, &head);
                    self.read(c, NSCR1, 2, nw);
                    self.data(c, 2, nw);
                }
            }
        }

        //--write fission spectrum
        if self.isof != 0 {
            write_lines(c, nout, &lines(part(&self.uff, 1, self.nfiss), 5, 15, 8, ""));
        }

        //--write p1 data
        if self.ip1opt != 1 {
            c.repoz(-NSCR4);
            for _ in 1..=self.ntemp {
                let mut nump1 = 0;
                for _ in 1..=self.ngnd {
                    let (nw, lone, ltwo) = c.io.read_rec_with(NSCR4, |r| (r.i(), r.i(), r.i()));
                    let nb = ltwo - lone + 1;
                    self.room(nump1 + 2);
                    self.scr[1 + nump1] = f64::from(nw - lone + 1);
                    self.scr[1 + nump1 + 1] = f64::from(nb);
                    nump1 = nump1 + 2;
                    self.read(c, NSCR4, nump1 + 1, nb);
                    nump1 = nump1 + nb;
                }
                c.io.write_line(nout, &i15(nump1));
                self.data(c, 1, nump1);
            }
        }
    }
}

/// Add the scattering from the thermal groups (from `nthr` on) into the
/// groups above to group `nthr`.
fn suppress_upscatter(ngnd: i32, nthr: i32, l1: &mut IV, xs: &mut RV) {
    for jg in nthr..=ngnd {
        let mut jg2 = l1[jg];
        while jg2 < nthr {
            let loc1 = 1 + jg - 1 + ngnd * (jg2 - 1);
            let loc2 = 1 + jg - 1 + ngnd * (nthr - 1);
            xs[loc2] = xs[loc2] + xs[loc1];
            xs[loc1] = 0.0;
            jg2 = jg2 + 1;
            l1[jg] = jg2;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn words_beside_an_array() {
        let a = RV(vec![1.0; 9]);
        assert_eq!(beside(&a, 9, 1), 1.0);
        assert_eq!(beside(&a, 9, 9), 1.0);
        // 9 words: a block of 80 bytes, and the size of the next one is word 10
        assert_eq!(beside(&a, 9, 0).to_bits(), 81);
        assert_eq!(beside(&a, 9, 10).to_bits(), 81);
        assert_eq!(beside(&a, 9, 11), 0.0);
        assert_eq!(beside(&a, 9, -1), 0.0);
        // 70 words: a free word, then the size
        let a = RV(vec![1.0; 70]);
        assert_eq!(beside(&a, 70, 71), 0.0);
        assert_eq!(beside(&a, 70, 72).to_bits(), 577);
    }

    #[test]
    fn isotopes_after_the_array_are_the_next_variables() {
        let mut w = Wimsr::new();
        for i in [100, 101, 102] {
            *w.fisp_mut(i) = i;
        }
        assert_eq!((w.ifisp[100], w.ifiss, w.ifprod), (100, 101, 102));
        assert_eq!(w.fisp(102), 102);
    }
}

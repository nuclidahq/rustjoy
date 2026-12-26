//! RECENT: R-Matrix Limited (LRF=7), the SAMMY routines of recent.f
//! statement by statement: the reading (RDRML, READPART, READRESP, RMBACK,
//! CHEKQUAN, Fxradi, Betset), the cross sections (SIGRML, Abpart, Crosss,
//! Setr, Sectio, the matrix inversion Onech/Twoch/Threech/Fourch with the
//! complex symmetric solver Xspfa/Xspsl) and the Coulomb functions
//! (COULOMB, COOL1, COOL2, JWKB, ASYMP1/2, XSIGLL, TAYLOR, GETFG, BIGETA),
//! with the same0/same1/same2/same3, Answer1 and Answers glue. The COMMON
//! arrays of rmlcom.h are the fields of `Rml` (1-based).
//!
//! An LRF=7 section is computed on the main thread only (its threshold
//! flags keep state), so the run-ahead workers are off for it.

use super::sx::{facphi, facts2, facts3};
use super::*;
use crate::fmath::{atan, atan2, cos, exp, log, pow, powi, sin, sqrt};

// rmlcom.h PARAMETERs
pub(crate) const MAXNGROUP: usize = 100;
pub(crate) const MAXNPP: usize = 10;
pub(crate) const MAXNCHAN: usize = 10;
pub(crate) const MAXNRES: usize = 100000;
pub(crate) const MAXNTRIAG: usize = 55;

/// A Fortran array A(n1, n2), 1-based, stored by columns.
#[derive(Clone, Default)]
pub(crate) struct A2<T> {
    ld: usize,
    v: Vec<T>,
}

impl<T: Copy + Default> A2<T> {
    pub(crate) fn new(n1: usize, n2: usize) -> A2<T> {
        A2 { ld: n1 + 1, v: vec![T::default(); (n1 + 1) * (n2 + 1)] }
    }
}

impl<T> std::ops::Index<(usize, usize)> for A2<T> {
    type Output = T;
    #[inline]
    fn index(&self, (i, j): (usize, usize)) -> &T {
        &self.v[i + self.ld * j]
    }
}

impl<T> std::ops::IndexMut<(usize, usize)> for A2<T> {
    #[inline]
    fn index_mut(&mut self, (i, j): (usize, usize)) -> &mut T {
        &mut self.v[i + self.ld * j]
    }
}

/// The RML COMMON blocks (rmlcom.h and the others the RML code uses).
/// All arrays are 1-based, as in the Fortran.
#[derive(Default)]
pub(crate) struct Rml {
    // /MRMLVCOM/
    pub(crate) awr7: f64,
    pub(crate) su: f64,
    // /MRMLWCOM/
    pub(crate) npp: i32,
    pub(crate) ngroup: i32,
    pub(crate) nres: i32,
    pub(crate) nro7: i32,
    pub(crate) naps7: i32,
    pub(crate) kg: i32,
    pub(crate) minr: i32,
    pub(crate) maxr: i32,
    // /rmldataf/
    pub(crate) ema: [f64; MAXNPP + 1],
    pub(crate) emb: [f64; MAXNPP + 1],
    pub(crate) spina: [f64; MAXNPP + 1],
    pub(crate) spinb: [f64; MAXNPP + 1],
    pub(crate) qqq: [f64; MAXNPP + 1],
    pub(crate) pa: [f64; MAXNPP + 1],
    pub(crate) pb: [f64; MAXNPP + 1],
    pub(crate) spin: Vec<f64>,
    pub(crate) parity: Vec<f64>,
    pub(crate) eres: Vec<f64>,
    pub(crate) gamgam: Vec<f64>,
    pub(crate) goj: Vec<f64>,
    pub(crate) crss: [f64; MAXNPP + 1],
    // /rmldatai/
    pub(crate) nchan: Vec<i32>,
    pub(crate) kza: [i32; MAXNPP + 1],
    pub(crate) kzb: [i32; MAXNPP + 1],
    pub(crate) ishift: [i32; MAXNPP + 1],
    pub(crate) lpent: [i32; MAXNPP + 1],
    pub(crate) mt7: [i32; MAXNPP + 1],
    pub(crate) nresg: Vec<i32>,
    pub(crate) nent: Vec<i32>,
    pub(crate) next: Vec<i32>,
    // /rmldat2f/
    pub(crate) chspin7: A2<f64>,
    pub(crate) bndry: A2<f64>,
    pub(crate) rdeff: A2<f64>,
    pub(crate) rdtru: A2<f64>,
    pub(crate) zke: A2<f64>,
    pub(crate) zkfe: A2<f64>,
    pub(crate) zkte: A2<f64>,
    pub(crate) zeta7: A2<f64>,
    pub(crate) echan: A2<f64>,
    pub(crate) gamma: A2<f64>,
    pub(crate) betapr: A2<f64>,
    pub(crate) gbetpr: A2<f64>,
    // /rmldat2i/
    pub(crate) ipp: A2<i32>,
    pub(crate) lspin: A2<i32>,
    // /rmldat3f/
    pub(crate) beta7: A2<f64>,
    pub(crate) alphar: Vec<f64>,
    pub(crate) alphai: Vec<f64>,
    pub(crate) difen: Vec<f64>,
    pub(crate) xden: Vec<f64>,
    pub(crate) sinsqr: [f64; MAXNCHAN + 1],
    pub(crate) sin2ph: [f64; MAXNCHAN + 1],
    pub(crate) sinphi: [f64; MAXNCHAN + 1],
    pub(crate) cosphi: [f64; MAXNCHAN + 1],
    pub(crate) cscs: A2<f64>,
    pub(crate) rootp: [f64; MAXNCHAN + 1],
    pub(crate) elinvr: [f64; MAXNCHAN + 1],
    pub(crate) elinvi: [f64; MAXNCHAN + 1],
    pub(crate) xxxxr: Vec<f64>,
    pub(crate) xxxxi: Vec<f64>,
    pub(crate) xqr: A2<f64>,
    pub(crate) xqi: A2<f64>,
    pub(crate) yinv: A2<f64>,
    pub(crate) rmat: A2<f64>,
    pub(crate) ymat: A2<f64>,
    // /rmlflags/
    pub(crate) dgoj: f64,
    pub(crate) nchann: i32,
    pub(crate) lrmat: i32,
    pub(crate) nentnn: i32,
    pub(crate) nextnn: i32,
    // /rmlfinal/
    pub(crate) rmlsigma: [f64; 12],
    // /rmlcross/
    pub(crate) sigma: Vec<f64>,
    // /usemt/
    pub(crate) dumrml: Vec<f64>,
    pub(crate) quse: [f64; 12],
    pub(crate) mtuse: [i32; 12],
    // /TABLECOM/
    pub(crate) ltable: Vec<i32>,
    pub(crate) ajtable: Vec<f64>,
    pub(crate) ishtable: Vec<i32>,
    pub(crate) ntablo: Vec<i32>,
    pub(crate) ntabhi: Vec<i32>,
    pub(crate) ntable: i32,
    // /RHOCOM/
    pub(crate) rhobase: f64,
    // SAVEd local of Setr (S is only set for an uncharged channel)
    pub(crate) setr_s: f64,
    // LOW, LHI of /RANGER/ as SIGMA sets them for the section
    pub(crate) low: i32,
    pub(crate) lhi: i32,
    // PI of /CONJOB/
    pub(crate) pi: f64,
    pub(crate) cool: Cool,
}

impl Rml {
    pub(crate) fn new() -> Rml {
        Rml {
            sigma: vec![0.0; 101],
            xxxxr: vec![0.0; MAXNTRIAG + 1],
            xxxxi: vec![0.0; MAXNTRIAG + 1],
            dumrml: vec![0.0; 101],
            ltable: vec![0; 101],
            ajtable: vec![0.0; 101],
            ishtable: vec![0; 101],
            ntablo: vec![0; 101],
            ntabhi: vec![0; 101],
            ..Default::default()
        }
    }

    /// The COMMON arrays (static in the Fortran, so zero at the start).
    fn alloc(&mut self) {
        if !self.eres.is_empty() {
            return;
        }
        let g = MAXNGROUP + 1;
        let r = MAXNRES + 1;
        self.spin = vec![0.0; g];
        self.parity = vec![0.0; g];
        self.goj = vec![0.0; g];
        self.eres = vec![0.0; r];
        self.gamgam = vec![0.0; r];
        self.nchan = vec![0; g];
        self.nresg = vec![0; g];
        self.nent = vec![0; g];
        self.next = vec![0; g];
        for a in [
            &mut self.chspin7,
            &mut self.bndry,
            &mut self.rdeff,
            &mut self.rdtru,
            &mut self.zke,
            &mut self.zkfe,
            &mut self.zkte,
            &mut self.zeta7,
            &mut self.echan,
        ] {
            *a = A2::new(MAXNCHAN, MAXNGROUP);
        }
        self.gamma = A2::new(MAXNCHAN, MAXNRES);
        self.betapr = A2::new(MAXNCHAN, MAXNRES);
        self.gbetpr = A2::new(3, MAXNRES);
        self.ipp = A2::new(MAXNCHAN, MAXNGROUP);
        self.lspin = A2::new(MAXNCHAN, MAXNGROUP);
        self.beta7 = A2::new(MAXNTRIAG, MAXNRES);
        self.alphar = vec![0.0; r];
        self.alphai = vec![0.0; r];
        self.difen = vec![0.0; r];
        self.xden = vec![0.0; r];
        self.cscs = A2::new(2, MAXNTRIAG);
        self.xqr = A2::new(MAXNCHAN, MAXNCHAN);
        self.xqi = A2::new(MAXNCHAN, MAXNCHAN);
        self.yinv = A2::new(2, MAXNTRIAG);
        self.rmat = A2::new(2, MAXNTRIAG);
        self.ymat = A2::new(2, MAXNTRIAG);
    }
}

/// Out9 of v as 11 characters.
fn o9(v: f64) -> [u8; 11] {
    let mut f = [b' '; 11];
    out9(v, &mut f);
    f
}

impl Recent {
    /// `same0`
    pub(crate) fn same0(&mut self) {
        self.lrf7 = 0;
        self.imfissy = 0;
        self.kres_sum = 0;
        self.kgr_sum = 0;
        self.npp_sum = 0;
    }

    /// `Answer1`: the list of reactions to calculate.
    pub(crate) fn answer1(&mut self) {
        let mut lbl20 = false;
        if self.lrf7 <= 0 {
            self.mtreact[1] = 1;
            self.mtreact[2] = 2;
            self.mtreact[3] = 102;
            self.qreact[1] = 0.0;
            self.qreact[2] = 0.0;
            self.qreact[3] = 0.0;
            self.nreact = 3;
            if self.lfwsum > 0 {
                self.mtreact[4] = 18;
                self.qreact[4] = 0.0;
                self.nreact = 4;
            }
            lbl20 = true;
        }
        if !lbl20 {
            self.imfissy = 0;
            if self.lfwsum > 0 {
                self.imfissy = 1;
            }
            let mut nofiss = 0;
            for i in 1..=self.npp_sum as usize {
                if self.mtuse_sum[i] == 18 {
                    nofiss = 1;
                }
            }
            self.mtreact[1] = 1;
            self.mtreact[2] = 2;
            self.mtreact[3] = 102;
            self.qreact[1] = 0.0;
            self.qreact[2] = 0.0;
            self.qreact[3] = 0.0;
            self.nreact = 3;
            if nofiss != 0 {
                self.imfissy = 0;
            }
            if self.imfissy == 1 && nofiss == 0 {
                self.mtreact[4] = 18;
                self.qreact[4] = 0.0;
                self.nreact = 4;
            }
            if self.npp_sum > 2 {
                for i in 1..=self.npp_sum as usize {
                    if self.mtuse_sum[i] != 2 && self.mtuse_sum[i] != 102 {
                        self.nreact += 1;
                        let n = self.nreact as usize;
                        self.mtreact[n] = self.mtuse_sum[i];
                        self.qreact[n] = self.quse_sum[i];
                    }
                }
            }
        }
        // 20
        let mut t = L::new();
        t.s(&rule('=', 78)).nl().s(" Summary of Calculated MT #").nl().s(&rule('-', 78)).nl();
        let n = self.nreact.max(0) as usize;
        for (k, i) in (1..=n).enumerate() {
            t.i(self.mtreact[i], 5);
            if k % 10 == 9 {
                t.nl();
            }
        }
        if n == 0 || n % 10 != 0 {
            t.nl();
        }
        self.e.tty(&t);
        self.e.lst(&t);
    }

    /// `Answers`: the RECENT cross sections from the SAMMY ones.
    pub(crate) fn answers(&mut self) {
        let s = &self.rm.sigma;
        let mut out = [0.0f64; 12];
        out[1] = s[1] + s[2];
        out[2] = s[1];
        let npp = self.rm.npp;
        if npp <= 2 {
            out[3] = s[2];
            if self.imfissy == 1 {
                out[4] = 0.0;
            }
            self.rm.rmlsigma = out;
            return;
        }
        let mut subrml = 0.0f64;
        for i in 3..=npp as usize {
            subrml = subrml + s[i];
        }
        out[3] = s[2] - subrml;
        let mut kpp = 3usize;
        if self.imfissy == 1 {
            out[4] = 0.0;
            kpp = 4;
        }
        for i in 3..=npp as usize {
            kpp += 1;
            if kpp < 12 {
                out[kpp] = s[i];
            }
        }
        self.rm.rmlsigma = out;
    }

    /// `RDRML`: R-Matrix Limited parameters for one energy range (all in
    /// one section).
    pub(crate) fn rdrml(&mut self) {
        self.rm.ntable = 0;
        self.rm.ntabhi[0] = 0;
        // Setdim
        self.rm.alloc();
        self.rm.pi = self.pi;
        self.same1();
        self.readpart();
        self.readresp();
        self.chekquan();
        self.fxradi();
        let (g1, g2) = (self.ngr1, self.ngr2);
        self.rm.betset(&mut self.e, g1, g2);
    }

    /// `same1`: the RECENT parameters SAMRML uses.
    fn same1(&mut self) {
        if self.nis != 1 {
            let mut t = L::new();
            t.nl().nl().nl().s(" ERROR - Only one isotope allowed for LRF=7 data.").nl().nl().nl().nl();
            self.e.both(&t);
            self.e.enderror();
        }
        self.lrf7 += 1;
        self.rm.awr7 = self.awr;
        self.rm.nro7 = self.nro;
        self.rm.naps7 = self.naps;
        self.ereslow = self.elx;
        self.ereshigh = self.ehx;
        let c3 = 1.23e-01f64;
        let c5 = 8.0e-2f64;
        let c4 = 1.00866491578f64;
        let c6 = 2.196807122623e-3f64;
        let third = 1.0f64 / 3.0;
        let apxrml = c3 * pow(c4 * self.awr, third) + c5;
        let ak1rml = c6 * self.awr / (self.awr + 1.0);
        let x = apxrml * ak1rml;
        self.rm.rhobase = x * x;
    }

    /// `RMBACK(1,...)`: copy lines (skipping Reich-Moore background
    /// groups) up to one with N2 = 2 to 8; its N2 and columns 1-66.
    fn rmback1(&mut self) -> (i32, [u8; 66]) {
        self.iskip = 0;
        loop {
            let rec = match self.e.itape.as_mut().and_then(|f| f.next().map(|r| r.to_vec())) {
                Some(r) => r,
                None => crate::prustpro::endfio_sr::fatal("Fortran runtime error: End of file"),
            };
            let r = crate::prustpro::endfio_sr::Rec(&rec);
            let mut line = [b' '; 66];
            r.col(0, 66, &mut line);
            let mat = r.int(66, 4, 10);
            let mf = r.int(70, 2, 10);
            let mt = r.int(72, 3, 10);
            self.e.ld.mat = mat;
            self.e.ld.mf = mf;
            self.e.ld.mt = mt;
            let mut t = L::new();
            t.b(&line).i(mat, 4).i(mf, 2).i(mt, 3);
            // WRITE(OTAPE,...) without the OTAPE <= 0 test: with IMEDIT=2
            // (OTAPE = 0) the output file is open on unit 0, so the line
            // is written all the same
            if let Some(o) = self.e.otape.as_mut() {
                o.line(&t.0);
            }
            let x2 = in9(&line[55..66], &mut self.e.tty);
            let n2x = x2 as i32;
            if (2..=8).contains(&n2x) {
                return (n2x, line);
            }
            // 50
            self.iskip += 1;
            let mut t = L::new();
            t.s(" SKIP=").b(&line).nl();
            self.e.lst(&t);
            if self.iskip == 1 {
                continue;
            }
            if self.iskip == 2 {
                let xn1 = in9(&line[44..55], &mut self.e.tty);
                let n1x = xn1 as i32;
                if n1x != 5 {
                    let mut t = L::new();
                    t.s(" WARNING - Expect 5 extra words - found").i(n1x, 3).nl();
                    self.e.tty(&t);
                    self.e.lst(&t);
                }
                continue;
            }
            if self.iskip == 3 {
                self.nskip += 1;
                let mut kk = 0usize;
                for k in 1..=5 {
                    let v = in9(&line[kk..kk + 11], &mut self.e.tty);
                    if (self.nskip as usize) < 21 {
                        self.rmbk[k][self.nskip as usize] = v;
                    }
                    kk += 11;
                }
            }
        }
    }

    /// `READPART`: the particle-pair definitions.
    fn readpart(&mut self) {
        let one = 1.0f64;
        let aneutron = 1.00866491588f64;
        let proton = 1.00727646662f64;
        let deuteron = 2.01410177811f64;
        let triton = 3.01604920000f64;
        let he3 = 3.01602930000f64;
        let alpha = 4.00150617912f64;
        // CARDIO(C1x, C2x, L1x, L2x, NLx, L2x): L2x is both L2 and N2, so
        // it holds N2 after the read and is written in both fields
        let mut c = self.e.cardi();
        c.l2 = c.n2;
        self.e.cardo(&mut c);
        let nlx = c.n1;
        if self.npp_sum <= 0 {
            for i in 1..=11 {
                self.rm.quse[i] = 0.0;
                self.rm.mtuse[i] = 0;
                self.quse_sum[i] = 0.0;
                self.mtuse_sum[i] = 0;
            }
        }
        // same2
        self.nls = nlx;
        self.rm.ngroup = nlx;
        let c = self.e.cardio();
        self.rm.npp = c.l1;
        let mut t = L::new();
        t.s(&rule('=', 78)).nl();
        t.s(" Number of J Values-------------------").i(self.rm.ngroup, 11).nl();
        t.s(" Number of Particle-Pairs-------------").i(self.rm.npp, 11).nl();
        self.e.tty(&t);
        self.e.lst(&t);
        if self.imedit != 0 {
            let mut t = L::new();
            t.s(&rule('=', 78)).nl().s(" Particle Pair Information").nl().s(&rule('=', 78)).nl();
            t.s("   I").x(6).s("MassA").x(6).s("MassB").x(9).s("ZA").x(9).s("ZB").x(6).s("SpinA").x(6).s("SPinB").nl();
            t.x(4).x(10).s("Q").x(5).s("Pentra").x(6).s("Shift").x(9).s("MT").x(4).s("ParityA").x(4).s("ParityB").nl();
            t.s(&rule('-', 78)).nl();
            self.e.lst(&t);
        }
        let npp = self.rm.npp;
        for i in 1..=npp.max(0) as usize {
            let mut d = [0.0f64; 12];
            self.e.listio(&mut d, 12);
            self.rm.dumrml[1..=12].copy_from_slice(&d);
            let rm = &mut self.rm;
            rm.ema[i] = d[0];
            rm.emb[i] = d[1];
            let zax = d[2];
            let zbx = d[3];
            rm.spina[i] = d[4];
            rm.spinb[i] = d[5];
            rm.qqq[i] = d[6];
            let xlpent = d[7];
            let xishift = d[8];
            let amt = d[9];
            rm.pa[i] = d[10];
            rm.pb[i] = d[11];
            rm.ishift[i] = (xishift + 0.01) as i32;
            rm.lpent[i] = (xlpent + 0.01) as i32;
            rm.kza[i] = zax as i32;
            rm.kzb[i] = zbx as i32;
            rm.mt7[i] = amt as i32;
            rm.quse[i] = rm.qqq[i];
            rm.mtuse[i] = rm.mt7[i];
            let mut found = false;
            if self.npp_sum > 0 {
                for k in 1..=self.npp_sum as usize {
                    if self.mtuse_sum[k] == self.rm.mtuse[i] {
                        found = true;
                        break;
                    }
                }
            }
            if !found {
                self.npp_sum += 1;
                let n = self.npp_sum as usize;
                self.mtuse_sum[n] = self.rm.mtuse[i];
                self.quse_sum[n] = self.rm.quse[i];
            }
            // 30
            let rm = &self.rm;
            let f = [
                o9(rm.ema[i]),
                o9(rm.emb[i]),
                o9(rm.spina[i]),
                o9(rm.spinb[i]),
                o9(rm.qqq[i]),
                o9(rm.pa[i]),
                o9(rm.pb[i]),
            ];
            if self.imedit != 0 {
                let mut t = L::new();
                t.i(i as i32, 4).b(&f[0]).b(&f[1]).i(rm.kza[i], 11).i(rm.kzb[i], 11).b(&f[2]).b(&f[3]).nl();
                t.x(4).b(&f[4]).i(rm.lpent[i], 11).i(rm.ishift[i], 11).i(rm.mt7[i], 11).b(&f[5]).b(&f[6]).nl();
                self.e.lst(&t);
            }
        }
        // the defaults
        let rm = &mut self.rm;
        for i in 1..=npp.max(0) as usize {
            match rm.mt7[i] {
                102 => {}
                2 => {
                    rm.ema[i] = one;
                    rm.spina[i] = 0.5;
                    rm.kza[i] = 0;
                    rm.lpent[i] = 1;
                }
                18 => rm.lpent[i] = 0,
                51..=98 => {
                    rm.ema[i] = one;
                    rm.spina[i] = 0.5;
                    rm.kza[i] = 0;
                    rm.lpent[i] = 1;
                }
                103 => {
                    rm.ema[i] = proton / aneutron;
                    rm.spina[i] = 0.5;
                    rm.kza[i] = 1;
                    rm.lpent[i] = 1;
                }
                104 => {
                    rm.ema[i] = deuteron / aneutron;
                    rm.spina[i] = 1.0;
                    rm.kza[i] = 1;
                    rm.lpent[i] = 1;
                }
                105 => {
                    rm.ema[i] = triton / aneutron;
                    rm.spina[i] = 0.5;
                    rm.kza[i] = 1;
                    rm.lpent[i] = 1;
                }
                106 => {
                    rm.ema[i] = he3 / aneutron;
                    rm.spina[i] = 0.5;
                    rm.kza[i] = 2;
                    rm.lpent[i] = 1;
                }
                107 => {
                    rm.ema[i] = alpha / aneutron;
                    rm.spina[i] = 0.0;
                    rm.pa[i] = 0.0;
                    rm.kza[i] = 2;
                    rm.lpent[i] = 1;
                }
                _ => {}
            }
        }
    }

    /// The number of channels of group g with Ipp > 0 (statements 80, 140).
    fn nipp(&self, g: usize) -> usize {
        for i in 1..=MAXNCHAN {
            if self.rm.ipp[(i, g)] <= 0 {
                return i - 1;
            }
        }
        MAXNCHAN
    }

    /// `READRESP`: the channel information and the resonance parameters.
    fn readresp(&mut self) {
        self.ngr1 = self.kgr_sum + 1;
        self.ngr2 = self.kgr_sum + self.rm.ngroup;
        if self.ngr2 > MAXNGROUP as i32 {
            let mut t = L::new();
            t.nl().nl().s(" ERROR - Ngr2=").i(self.ngr2, 5).s(" Exceeeds MaxNgroup=").i(MAXNGROUP as i32, 5).nl();
            t.s("         Increase MaxNgroup and try again.").nl();
            t.s("         Execution Terminated.").nl().nl().nl().nl();
            self.e.tty(&t);
            self.e.lst(&t);
            self.e.enderror();
        }
        self.kgr_sum = self.ngr2;
        for igroup in self.ngr1..=self.ngr2 {
            let g = igroup as usize;
            self.rm.ntable += 1;
            let nt = self.rm.ntable as usize;
            let (ichanp1, line66) = self.rmback1();
            self.rm.spin[g] = in9(&line66[0..11], &mut self.e.tty);
            self.rm.parity[g] = in9(&line66[11..22], &mut self.e.tty);
            let f1 = o9(self.rm.spin[g]);
            let f2 = o9(self.rm.parity[g]);
            let mut t = L::new();
            t.s(&rule('=', 78)).nl();
            t.s(" J Value #----------------------------").i(igroup, 11).nl();
            t.s(" J Value------------------------------").b(&f1).nl();
            t.s(" Parity-------------------------------").b(&f2).nl();
            t.s(" Number of Spin-Pairs-----------------").i(ichanp1, 11).nl();
            self.e.lst(&t);
            self.e.tty(&t);
            let ichan = ichanp1 - 1;
            self.rm.nchan[g] = ichan;
            let mut ix = 0;
            let mut i = 0usize;
            let mut kgamma = 0i32;
            if self.imedit != 0 {
                let mut t = L::new();
                t.s(&rule('-', 78)).nl();
                t.s(" Spin-Pair#").x(4).s("L Value").x(3).s("    Spin").x(8).s("Bnd").x(8).s("Rde").x(8).s("Rdt").nl();
                self.e.lst(&t);
            }
            for ich in 1..=ichanp1 {
                let mut d = [0.0f64; 6];
                self.e.listio(&mut d, 6);
                self.rm.dumrml[1..=6].copy_from_slice(&d);
                let (pp, elz, spz, bnd, rde, rdt) = (d[0], d[1], d[2], d[3], d[4], d[5]);
                let mpp = pp as i32;
                if self.imedit != 0 {
                    let mut t = L::new();
                    t.i(mpp, 11).b(&o9(elz)).b(&o9(spz)).b(&o9(bnd)).b(&o9(rde)).b(&o9(rdt)).nl();
                    self.e.lst(&t);
                }
                let ippx = pp as i32;
                if ippx == 1 {
                    kgamma = ich;
                } else {
                    i += 1;
                    let rm = &mut self.rm;
                    rm.ipp[(i, g)] = ippx;
                    if ippx == 2 {
                        ix += 1;
                    }
                    rm.lspin[(i, g)] = elz as i32;
                    rm.ltable[nt] = elz as i32;
                    rm.ajtable[nt] = rm.spin[g];
                    rm.ishtable[nt] = rm.ishift[2];
                    rm.chspin7[(i, g)] = spz;
                    rm.bndry[(i, g)] = bnd;
                    rm.rdeff[(i, g)] = rde;
                    rm.rdtru[(i, g)] = rdt;
                }
            }
            if ix == 0 {
                let mut t = L::new();
                t.nl().nl().s(" ERROR - At least one Spin-Pair# MUST = 2").nl();
                t.s("         Check and Correct Data and Try Again.").nl();
                t.s("         Execution Terminated.").nl().nl().nl().nl();
                self.e.tty(&t);
                self.e.lst(&t);
                self.e.enderror();
            }
            let mut t = L::new();
            t.s(&rule('-', 78)).nl();
            self.e.lst(&t);
            let c = self.e.cardio();
            self.rm.nresg[g] = c.l2;
            let mut t = L::new();
            t.s(" Number of Resonances-----------------").i(self.rm.nresg[g], 11).nl();
            self.e.lst(&t);
            self.e.tty(&t);
            self.rm.ntablo[nt] = self.rm.ntabhi[nt - 1] + 1;
            self.rm.ntabhi[nt] = self.rm.ntabhi[nt - 1] + self.rm.nresg[g];
            let nresgrp = self.rm.nresg[g];
            if self.rm.nresg[g] == 0 {
                let mut d = [0.0f64; 1];
                self.e.listio(&mut d, 1);
                self.rm.dumrml[1] = d[0];
            } else {
                let ni = self.nipp(g);
                if self.imedit != 0 {
                    let mut t = L::new();
                    t.s(&rule('=', 78)).nl().s(" Reich-Moore Resonance Parameters").nl().s(&rule('=', 78)).nl();
                    t.s("     Energy").nl().s("       (eV)").x(5).s("MT=102");
                    for k in 1..=ni {
                        let ip = self.rm.ipp[(k, g)] as usize;
                        t.x(5).s("MT=").i(self.rm.mtuse[ip], 3);
                    }
                    if ni == 11 {
                        t.nl().s(&rule('=', 78));
                    }
                    t.nl();
                    self.e.lst(&t);
                }
                for _ires in 1..=self.rm.nresg[g] {
                    self.kres_sum += 1;
                    if self.kres_sum > MAXNRES as i32 {
                        let mut t = L::new();
                        t.nl()
                            .nl()
                            .s(" ERROR - Number of resonances")
                            .i(self.kres_sum, 8)
                            .s(" exceeds maximum")
                            .s(" allowed")
                            .i(MAXNRES as i32, 8)
                            .nl();
                        t.s("         Increase MaxNres and try again.").nl();
                        t.s("         Execution Terminated.").nl().nl().nl().nl();
                        self.e.tty(&t);
                        self.e.lst(&t);
                        self.e.enderror();
                    }
                    let k = self.kres_sum as usize;
                    for kk in 1..=MAXNCHAN + 1 {
                        self.rm.dumrml[kk] = 0.0;
                    }
                    let n = (ichan + 2).max(0) as usize;
                    let mut d = vec![0.0f64; n.max(MAXNCHAN + 1)];
                    self.e.listio(&mut d, ichan + 2);
                    self.rm.dumrml[1..=n.min(100)].copy_from_slice(&d[..n.min(100)]);
                    let rm = &mut self.rm;
                    rm.eres[k] = d[0];
                    rm.gamgam[k] = d[1];
                    let mut widtot = d[1].abs();
                    let mut f: Vec<[u8; 11]> = vec![[b' '; 11]; n + 1];
                    for i in 1..=ichan.max(0) as usize {
                        widtot = widtot + d[i + 1].abs();
                        rm.gamma[(i, k)] = d[i + 1];
                        f[i + 2] = o9(rm.gamma[(i, k)]);
                    }
                    f[1] = o9(rm.eres[k]);
                    f[2] = o9(rm.gamgam[k]);
                    if self.imedit != 0 {
                        let mut t = L::new();
                        for fi in f.iter().skip(1).take(n) {
                            t.b(fi);
                        }
                        t.nl();
                        self.e.lst(&t);
                    }
                    let (eres, elo, ehi) = (self.rm.eres[k], self.ereslow, self.ereshigh);
                    self.noodle(eres, widtot, elo, ehi);
                    let rm = &mut self.rm;
                    if kgamma != 1 {
                        let kg = kgamma.max(0) as usize;
                        let x = rm.gamma[(kg + 1, k)];
                        if kgamma > 1 {
                            for i in (2..=kg).rev() {
                                rm.gamma[(i, k)] = rm.gamma[(i - 1, k)];
                            }
                        }
                        rm.gamma[(1, k)] = rm.gamgam[k];
                        rm.gamgam[k] = x;
                    }
                }
            }
            if nresgrp > 0 {
                let e = self.rm.eres[self.kres_sum as usize];
                self.warn_rr(e, false);
            }
        }
        let (g1, g2) = (self.ngr1 as usize, self.ngr2 as usize);
        let rm = &mut self.rm;
        if g1 > 1 {
            rm.nresg[g1] = rm.nresg[g1 - 1] + rm.nresg[g1];
        }
        if g2 > g1 {
            for g in g1 + 1..=g2 {
                rm.nresg[g] = rm.nresg[g - 1] + rm.nresg[g];
            }
        }
        rm.nres = rm.nresg[g2];
        if self.kres_sum != self.rm.nresg[g2] {
            let mut t = L::new();
            t.s(" ERROR - Nresg/KresSum=")
                .i(self.rm.ngroup, 8)
                .i(self.rm.nresg[g2], 8)
                .i(self.kres_sum, 8)
                .s(" MUST be equal.")
                .nl();
            t.s("         Execution Terminated.").nl().nl().nl().nl();
            self.e.lst(&t);
            self.e.tty(&t);
            self.e.enderror();
        }
        let mut t = L::new();
        t.s(&rule('=', 78)).nl().s(" Summary of Sequences (MT #s used)").nl().s(&rule('-', 78)).nl();
        for g in g1..=g2 {
            let ni = self.nipp(g);
            let mut items = vec![g as i32];
            for k in 1..=ni {
                items.push(self.rm.mtuse[self.rm.ipp[(k, g)] as usize]);
            }
            for (n, v) in items.iter().enumerate() {
                t.i(*v, 5);
                if n % 10 == 9 && n + 1 < items.len() {
                    t.nl();
                }
            }
            t.nl();
        }
        t.s(&rule('=', 78)).nl();
        self.e.tty(&t);
        self.e.lst(&t);
        let (nres, npp) = (self.rm.nres, self.rm.npp);
        self.same3(nres, npp);
    }

    /// `same3`: one section of mode 7 for RECENT.
    fn same3(&mut self, nresx: i32, npp: i32) {
        self.nsect += 1;
        let ns = self.nsect as usize;
        self.el[ns] = self.elx;
        self.eh[ns] = self.ehx;
        self.ngrtab[ns][1] = self.ngr1;
        self.ngrtab[ns][2] = self.ngr2;
        self.npptab[ns] = npp;
        self.mode[ns] = 7;
        // same3 has COMMON/MAXIE/NEDSEC,NEDNOD,NEDRES, but the rest of
        // RECENT has NEDSEC,NEDRES,NEDNOD: by position, "NEDNOD = NODES"
        // sets NEDRES and "NEDRES = NRESX" sets NEDNOD
        self.nedsec = 1;
        self.nedres = self.nodes;
        self.nednod = nresx;
        let ii1 = if ns == 1 { 1 } else { self.nhigh[ns - 1] + 1 };
        self.nlow[ns] = ii1;
        self.nhigh[ns] = ii1 + nresx - 1;
    }

    /// `CHEKQUAN`: check the quantum numbers.
    fn chekquan(&mut self) {
        let zero = 0.0f64;
        let half = 0.5f64;
        let one = 1.0f64;
        let two = 2.0f64;
        for j in 1..=self.rm.npp.max(0) as usize {
            if self.rm.lpent[j] < 0 || self.rm.lpent[j] > 1 {
                let mut t = L::new();
                t.s(&rule('=', 78)).nl();
                t.s(" WARNING..J/Lpent(J)=").i(j as i32, 5).i(self.rm.lpent[j], 5).s(" Expect either 0 or 1").nl();
                t.s("                     ").x(10).s(" Will assume Lpent=0.").nl().s(&rule('=', 78)).nl();
                self.e.lst(&t);
                self.e.tty(&t);
                self.rm.lpent[j] = 0;
            }
            if self.rm.ishift[j] != 0 {
                let mut t = L::new();
                t.s(&rule('-', 78))
                    .nl()
                    .s(" WARNING...IShift=")
                    .i(self.rm.ishift[j], 5)
                    .s(" LRF=7 Shift Option Used")
                    .nl();
                self.e.lst(&t);
                self.e.tty(&t);
                self.rm.ishift[j] = 1;
            }
        }
        for jj in self.ngr1..=self.ngr2 {
            let j = jj as usize;
            if self.rm.spin[j] % half != zero {
                let mut t = L::new();
                t.s(" ERROR - Quantum Numbers for Spin Group ").nl();
                t.s("         Number ")
                    .i(jj, 3)
                    .s(" spin =")
                    .f(self.rm.spin[j], 10, 5)
                    .s("(MUST be multiple of 1/2)")
                    .nl();
                t.s("         Execution Terminated.").nl().nl().nl().nl();
                self.e.lst(&t);
                self.e.tty(&t);
                self.e.enderror();
            }
            let rm = &mut self.rm;
            rm.goj[j] = zero;
            rm.nent[j] = 0;
            rm.next[j] = 0;
            let nchanj = rm.nchan[j];
            for nn in 1..=nchanj.max(0) {
                let n = nn as usize;
                let rm = &mut self.rm;
                let ip = rm.ipp[(n, j)];
                if ip == 2 {
                    rm.nent[j] += 1;
                    if rm.goj[j] == zero {
                        let ipu = ip as usize;
                        rm.goj[j] = (two * rm.spin[j].abs() + one)
                            / ((two * rm.spina[ipu].abs() + one) * (two * rm.spinb[ipu].abs() + one));
                    }
                } else if ip > 2 {
                    rm.next[j] += 1;
                }
                if rm.lspin[(n, j)] < 0 {
                    let mut t = L::new();
                    t.s(" WARNING..N/J/Lspin(N,J)=").i(nn, 5).i(jj, 5).i(rm.lspin[(n, j)], 5).s(" Is Negative").nl();
                    self.e.lst(&t);
                }
                let rm = &self.rm;
                if rm.chspin7[(n, j)] == zero || rm.spin[j] == zero {
                } else {
                    let mut x = one;
                    let i = rm.lspin[(n, j)] % 2;
                    if i != 0 {
                        x = -x;
                    }
                    if rm.chspin7[(n, j)] < zero {
                        x = -x;
                    }
                    if rm.spin[j] < zero {
                        x = -x;
                    }
                    if x < zero {
                        let mut t = L::new();
                        t.s(" *** Parity problem ***").nl();
                        t.s("     Group and channel #").i(jj, 5).i(nn, 5).nl();
                        t.s("     Spin, L, Chspin7 =")
                            .f(rm.spin[j], 7, 1)
                            .i(rm.lspin[(n, j)], 4)
                            .f(rm.chspin7[(n, j)], 7, 1)
                            .nl();
                        self.e.lst(&t);
                    }
                }
                let rm = &self.rm;
                let ipu = rm.ipp[(n, j)] as usize;
                let (sa, sb, ch) = (rm.spina[ipu], rm.spinb[ipu], rm.chspin7[(n, j)]);
                let smin = (sa.abs() - sb.abs()).abs();
                let smax = sa.abs() + sb.abs();
                let err80 = |t: &mut L| {
                    t.nl()
                        .s(" ****** Error in quantum numbers for")
                        .x(1)
                        .s("Group Number")
                        .i(jj, 3)
                        .s(" and Channel Number")
                        .i(nn, 2)
                        .nl();
                };
                if ch.abs() < smin {
                    let mut t = L::new();
                    err80(&mut t);
                    t.s(" ******* |Chspin|<|Spina-Spinb|=Smin")
                        .x(3)
                        .f(ch, 5, 1)
                        .f(sa, 5, 1)
                        .f(sb, 5, 1)
                        .f(smin, 5, 1)
                        .nl();
                    self.e.lst(&t);
                } else if ch.abs() > smax {
                    let mut t = L::new();
                    err80(&mut t);
                    t.s(" ******* |Chspin|>|Spina+Spinb|=Smax")
                        .x(3)
                        .f(ch, 5, 1)
                        .f(sa, 5, 1)
                        .f(sb, 5, 1)
                        .f(smax, 5, 1)
                        .nl();
                    self.e.lst(&t);
                }
                let rm = &self.rm;
                if rm.lpent[ipu] != 0 {
                    let ls = rm.lspin[(n, j)] as f64;
                    let smin = (ls - ch.abs()).abs().abs();
                    let smax = ls + ch.abs();
                    let sp = rm.spin[j];
                    let which = if sp.abs() < smin {
                        Some(" ****** |Spin|<|Lspin-Chspin|=Smin")
                    } else if sp.abs() > smax {
                        Some(" ****** |Spin|>|Lspin-Chspin|=Smin")
                    } else {
                        None
                    };
                    if let Some(w) = which {
                        let mut t = L::new();
                        err80(&mut t);
                        // FORMAT 90/100 is F5.1 for the INTEGER Lspin: the
                        // record stops at item 2 with a run-time error
                        t.s(w).x(3).f(sp, 5, 1);
                        self.e.lst(&t);
                        crate::prustpro::endfio_sr::fatal(
                            "Fortran runtime error: Expected REAL for item 2 in formatted transfer, got INTEGER",
                        );
                    }
                }
            }
        }
    }

    /// `Fxradi`: the constants of k, rho and eta, and the default masses.
    fn fxradi(&mut self) {
        let zero = 0.0f64;
        let one = 1.0f64;
        let ten = 1.0e1f64;
        let rm = &mut self.rm;
        for ii in self.ngr1..=self.ngr2 {
            let g = ii as usize;
            for jj in 1..=MAXNCHAN {
                rm.zke[(jj, g)] = 0.0;
                rm.zkfe[(jj, g)] = 0.0;
                rm.zkte[(jj, g)] = 0.0;
                rm.zeta7[(jj, g)] = 0.0;
                rm.echan[(jj, g)] = 0.0;
            }
        }
        let emneut = 1.00866491578f64;
        let hbarrr = 6.582118890e-16f64;
        let amuevv = 931.494013e+06f64;
        let cspeed = 2.99792458e+08f64;
        let fininv = 1.0f64 / 137.03599976;
        let ff = 1.0e+15f64;
        let twomhb = sqrt(2.0 * emneut * amuevv) / (hbarrr * ff * cspeed);
        let etac = fininv * amuevv / (hbarrr * ff * cspeed) * emneut;
        for ippx in 1..=rm.npp.max(0) as usize {
            if rm.ema[ippx] == zero {
                rm.ema[ippx] = one;
            }
            if rm.emb[ippx] == zero {
                rm.emb[ippx] = rm.awr7;
            }
        }
        for kgroup in self.ngr1..=self.ngr2 {
            let g = kgroup as usize;
            let nchank = rm.nchan[g];
            let factor = rm.emb[2] + rm.ema[2];
            let alabcm = rm.emb[2] / factor;
            let factor = alabcm / rm.ema[2];
            for ichan in 1..=nchank.max(0) as usize {
                let ippx = rm.ipp[(ichan, g)] as usize;
                let aa = rm.emb[ippx] + rm.ema[ippx];
                let aa = rm.emb[ippx] / aa;
                if rm.qqq[ippx] != zero && rm.echan[(ichan, g)] == zero {
                    rm.echan[(ichan, g)] = -rm.qqq[ippx] / alabcm;
                }
                let redmas = aa * rm.ema[ippx];
                let z = twomhb * sqrt(redmas * factor);
                rm.zke[(ichan, g)] = z;
                rm.zkfe[(ichan, g)] = z * rm.rdeff[(ichan, g)] * ten;
                rm.zkte[(ichan, g)] = z * rm.rdtru[(ichan, g)] * ten;
                let dcoulomb = (rm.kzb[ippx] * rm.kza[ippx]) as f64;
                if dcoulomb > 0.0 {
                    rm.zeta7[(ichan, g)] = etac * dcoulomb * redmas / rm.zke[(ichan, g)];
                }
            }
        }
    }

    /// `SIGRML`: all the cross sections at energy enow.
    pub(crate) fn sigrml(&mut self, enow: f64) {
        self.rm.su = enow;
        self.rm.abpart();
        let (g1, g2, npp_sum) = (self.ngr1, self.ngr2, self.npp_sum);
        self.rm.crosss(&mut self.e, g1, g2, npp_sum);
        self.answers();
    }
}

impl Rml {
    /// `Abpart`: Alphar and Alphai.
    fn abpart(&mut self) {
        let one = 1.0f64;
        for n in self.low..=self.lhi {
            let n = n as usize;
            self.difen[n] = self.eres[n] - self.su;
            let aa = self.difen[n] * self.difen[n] + self.gbetpr[(3, n)];
            self.xden[n] = one / aa;
            self.alphar[n] = self.difen[n] * self.xden[n];
            self.alphai[n] = self.gbetpr[(2, n)] * self.xden[n];
        }
    }

    /// `Crosss`: the cross sections Sigma.
    fn crosss(&mut self, e: &mut Endf, ngr1: i32, ngr2: i32, npp_sum: i32) {
        // Fourpi = 4*pi/100
        let fourpi = 0.1256637061435917295385057f64;
        for ii in 1..=npp_sum.max(0) as usize {
            self.sigma[ii] = 0.0;
        }
        self.kg = ngr1;
        self.maxr = if self.kg <= 1 { 0 } else { self.nresg[(self.kg - 1) as usize] };
        loop {
            // 10
            for ii in 1..=npp_sum.max(0) as usize {
                self.crss[ii] = 0.0;
            }
            let kg = self.kg as usize;
            self.minr = self.maxr + 1;
            self.maxr = self.nresg[kg];
            self.nchann = self.nchan[kg];
            self.nentnn = self.nent[kg];
            self.nextnn = self.next[kg];
            self.lrmat = 0;
            self.setr(e);
            if self.lrmat == 1 {
                self.zeror();
            } else {
                self.yinvrs(e);
                self.setxqx();
            }
            self.dgoj = self.goj[kg];
            self.sectio(npp_sum);
            for ip in 1..=self.npp.max(0) as usize {
                self.sigma[ip] = self.crss[ip] + self.sigma[ip];
            }
            self.kg += 1;
            if self.kg > ngr2 {
                break;
            }
        }
        for ip in 1..=self.npp.max(0) as usize {
            self.sigma[ip] = self.sigma[ip] * fourpi / self.su;
        }
    }

    /// `Setr`: Linv, Rootp, Rmat and Ymat for group Kg.
    fn setr(&mut self, e: &mut Endf) {
        let zero = 0.0f64;
        let one = 1.0f64;
        let two = 2.0f64;
        let tiny = 1.0e-8f64;
        let kg = self.kg as usize;
        let su = self.su;
        let mut nnntot = self.nchann + 1;
        for _ in 1..=self.nchann {
            nnntot -= 1;
            if su >= zero && su <= self.echan[(nnntot as usize, kg)] {
                self.nchann = nnntot - 1;
            } else {
                break;
            }
        }
        let nch = self.nchann.max(0) as usize;
        let mut kl = 0usize;
        for k in 1..=nch {
            for _l in 1..=k {
                kl += 1;
                self.rmat[(1, kl)] = zero;
                self.rmat[(2, kl)] = zero;
            }
        }
        if self.maxr >= self.minr && self.minr > 0 {
            for ires in self.minr as usize..=self.maxr as usize {
                let mut kl = 0usize;
                for k in 1..=nch {
                    for l in 1..=k {
                        kl += 1;
                        if su > self.echan[(k, kg)] && su > self.echan[(l, kg)] && self.beta7[(kl, ires)] != zero {
                            self.rmat[(1, kl)] = self.rmat[(1, kl)] + self.alphar[ires] * self.beta7[(kl, ires)];
                            self.rmat[(2, kl)] = self.rmat[(2, kl)] + self.alphai[ires] * self.beta7[(kl, ires)];
                        }
                    }
                }
            }
        }
        let mut nonzero = false;
        let mut kl = 0usize;
        'chk: for k in 1..=nch {
            for _l in 1..=k {
                kl += 1;
                if self.rmat[(1, kl)] != zero || self.rmat[(2, kl)] != zero {
                    nonzero = true;
                    break 'chk;
                }
            }
        }
        if !nonzero {
            self.lrmat = 1;
        }
        let mut kl = 0usize;
        for k in 1..=nch {
            for _l in 1..=k {
                kl += 1;
                self.ymat[(1, kl)] = -self.rmat[(1, kl)];
                self.ymat[(2, kl)] = -self.rmat[(2, kl)];
            }
        }
        let mut ii = 0usize;
        for i in 1..=nch {
            let ipx = self.ipp[(i, kg)] as usize;
            ii += i;
            self.rootp[i] = one;
            self.elinvr[i] = zero;
            self.elinvi[i] = -one;
            if su <= self.echan[(i, kg)] {
                // 40: below threshold
                self.rootp[i] = zero;
                self.elinvr[i] = one;
                self.elinvi[i] = zero;
                continue;
            }
            if self.lpent[ipx] != 1 {
                // 30
                self.ymat[(2, ii)] = self.ymat[(2, ii)] - one;
                continue;
            }
            let lsp = self.lspin[(i, kg)];
            let ex = sqrt((su - self.echan[(i, kg)]).abs());
            let rho = self.zkte[(i, kg)] * ex;
            let rhof = self.zkfe[(i, kg)] * ex;
            let mut p;
            if self.zeta7[(i, kg)] == zero {
                let rho2z = rho * rho;
                let (s, pf) = facts2(lsp, rho2z);
                self.setr_s = s;
                p = pf;
            } else {
                let eta = self.zeta7[(i, kg)] / ex;
                p = self.cool.coulomb(e, self.pi, rho, lsp, eta);
            }
            if p <= 1.0e-35 {
                p = 0.0;
            }
            let psf = facphi(lsp, rhof);
            self.sinphi[i] = sin(psf);
            self.cosphi[i] = cos(psf);
            self.sinsqr[i] = self.sinphi[i] * self.sinphi[i];
            self.sin2ph[i] = two * self.sinphi[i] * self.cosphi[i];
            self.rootp[i] = sqrt(p);
            if !(one - p * self.rmat[(2, ii)] == one || p < tiny) {
                let (hr, hi);
                if self.ishift[ipx] == 0 {
                    hr = 0.0;
                    hi = if p != 0.0 { -1.0 / p } else { 0.0 };
                } else {
                    let sh = two * self.setr_s - self.bndry[(i, kg)];
                    let den = sh * sh + p * p;
                    hr = sh / den;
                    hi = -p / den;
                }
                self.elinvr[i] = hr;
                self.elinvi[i] = hi;
                self.ymat[(1, ii)] = hr + self.ymat[(1, ii)];
                self.ymat[(2, ii)] = hi + self.ymat[(2, ii)];
            } else {
                self.ymat[(1, ii)] = p * self.ymat[(1, ii)];
                self.ymat[(2, ii)] = p * self.ymat[(2, ii)] - one;
                self.rmat[(1, ii)] = p * self.rmat[(1, ii)];
                self.rmat[(2, ii)] = p * self.rmat[(2, ii)];
                if nch > 1 {
                    let rp = self.rootp[i];
                    if i > 1 {
                        for j in 1..i {
                            let ji = (i * (i - 1)) / 2 + j;
                            self.ymat[(1, ji)] = rp * self.ymat[(1, ji)];
                            self.ymat[(2, ji)] = rp * self.ymat[(2, ji)];
                            self.rmat[(1, ji)] = rp * self.rmat[(1, ji)];
                            self.rmat[(2, ji)] = rp * self.rmat[(2, ji)];
                        }
                    }
                    if i < nch {
                        for j in i + 1..=nch {
                            let ji = (j * (j - 1)) / 2 + i;
                            self.ymat[(1, ji)] = rp * self.ymat[(1, ji)];
                            self.ymat[(2, ji)] = rp * self.ymat[(2, ji)];
                            self.rmat[(1, ji)] = rp * self.rmat[(1, ji)];
                            self.rmat[(2, ji)] = rp * self.rmat[(2, ji)];
                        }
                    }
                }
                self.rootp[i] = one;
                self.elinvr[i] = zero;
                self.elinvi[i] = -one;
            }
        }
        if self.lrmat != 1 {
            let mut kl = 0usize;
            for k in 1..=nch {
                kl += k;
                if self.ymat[(1, kl)] == zero && self.ymat[(2, kl)] == zero {
                    self.ymat[(1, kl)] = one;
                }
            }
        }
    }

    /// `Zeror`
    fn zeror(&mut self) {
        let n = self.nchann.max(0) as usize;
        let mut jk = 0usize;
        for j in 1..=n {
            for _k in 1..=j {
                jk += 1;
                self.xxxxr[jk] = 0.0;
                self.xxxxi[jk] = 0.0;
            }
        }
        for j in 1..=n {
            for k in 1..=n {
                self.xqr[(k, j)] = 0.0;
                self.xqi[(k, j)] = 0.0;
            }
        }
    }
}

/// `Scale3`: scale the 3x3 packed matrix r (r[1..=6] of (re, im)).
fn scale3(r: &mut [[f64; 3]; 7]) -> (f64, f64, f64) {
    let zero = 0.0f64;
    let aa = 1.0e10f64;
    let (mut v1, mut v2, mut v3) = (zero, zero, zero);
    if r[1][1].abs() >= aa || r[1][2].abs() >= aa {
        let mut bb = r[1][1].abs();
        let cc = r[1][2].abs();
        if cc > bb {
            bb = cc;
        }
        v1 = sqrt(bb);
        for c in 1..=2 {
            r[1][c] = r[1][c] / bb;
            r[2][c] = r[2][c] / v1;
            r[4][c] = r[4][c] / v1;
        }
    }
    if r[3][1].abs() >= aa || r[3][2].abs() >= aa {
        let mut bb = r[3][1].abs();
        let cc = r[3][2].abs();
        if cc > bb {
            bb = cc;
        }
        v2 = sqrt(bb);
        for c in 1..=2 {
            r[2][c] = r[2][c] / v2;
            r[3][c] = r[3][c] / bb;
            r[5][c] = r[5][c] / v2;
        }
    }
    if r[6][1].abs() >= aa || r[6][2].abs() >= aa {
        let mut bb = r[6][1].abs();
        let cc = r[6][2].abs();
        if cc > bb {
            bb = cc;
        }
        v3 = sqrt(bb);
        for c in 1..=2 {
            r[4][c] = r[4][c] / v3;
            r[5][c] = r[5][c] / v3;
            r[6][c] = r[6][c] / bb;
        }
    }
    (v1, v2, v3)
}

/// `Unscl3`
fn unscl3(v1: f64, v2: f64, v3: f64, r: &mut [[f64; 3]; 7], ri: &mut [[f64; 3]; 7]) {
    let zero = 0.0f64;
    if v1 > zero {
        let bb = v1 * v1;
        for c in 1..=2 {
            r[1][c] = r[1][c] * bb;
            r[2][c] = r[2][c] * v1;
            r[4][c] = r[4][c] * v1;
        }
        for c in 1..=2 {
            ri[1][c] = ri[1][c] / bb;
            ri[2][c] = ri[2][c] / v1;
            ri[4][c] = ri[4][c] / v1;
        }
    }
    if v2 > zero {
        let bb = v2 * v2;
        for c in 1..=2 {
            r[2][c] = r[2][c] * v2;
            r[3][c] = r[3][c] * bb;
            r[5][c] = r[5][c] * v2;
        }
        for c in 1..=2 {
            ri[2][c] = ri[2][c] / v2;
            ri[3][c] = ri[3][c] / bb;
            ri[5][c] = ri[5][c] / v2;
        }
    }
    if v3 > zero {
        let bb = v3 * v3;
        for c in 1..=2 {
            r[4][c] = r[4][c] * v3;
            r[5][c] = r[5][c] * v3;
            r[6][c] = r[6][c] * bb;
        }
        for c in 1..=2 {
            ri[4][c] = ri[4][c] / v3;
            ri[5][c] = ri[5][c] / v3;
            ri[6][c] = ri[6][c] / bb;
        }
    }
}

/// gfortran MAX(a, b) of two reals.
#[inline]
fn dmax1(a: f64, b: f64) -> f64 {
    if b > a || a.is_nan() {
        b
    } else {
        a
    }
}

/// gfortran MIN(a, b) of two reals.
#[inline]
fn dmin1(a: f64, b: f64) -> f64 {
    if b < a || a.is_nan() {
        b
    } else {
        a
    }
}

/// `Ijkl`
#[inline]
fn ijkl(m: usize, n: usize) -> usize {
    if m <= n {
        (n * (n - 1)) / 2 + m
    } else {
        (m * (m - 1)) / 2 + n
    }
}

/// `Ixamax` of x[1..=n] (complex, INCX=1).
fn ixamax(n: i32, x: &[[f64; 2]]) -> i32 {
    if n < 1 {
        return 0;
    }
    let mut ix = 1;
    if n == 1 {
        return ix;
    }
    let mut smax = x[1][0] * x[1][0] + x[1][1] * x[1][1];
    for i in 2..=n as usize {
        let aa = x[i][0] * x[i][0] + x[i][1] * x[i][1];
        if aa > smax {
            ix = i as i32;
            smax = aa;
        }
    }
    ix
}

/// `Xaxpy`: y[1..=n] += (sa, sai) * x[1..=n] (complex, INCX=INCY=1).
fn xaxpy(n: i32, sa: f64, sai: f64, x: &[[f64; 2]], y: &mut [[f64; 2]]) {
    if n <= 0 {
        return;
    }
    if sa == 0.0 && sai == 0.0 {
        return;
    }
    for i in 1..=n as usize {
        let aa = y[i][0] + sa * x[i][0] - sai * x[i][1];
        y[i][1] = y[i][1] + sa * x[i][1] + sai * x[i][0];
        y[i][0] = aa;
    }
}

/// `XdotQ`: the complex sum of x[i]*y[i], i = 1..=n (INCX=INCY=1).
fn xdotq(n: i32, x: &[[f64; 2]], y: &[[f64; 2]]) -> (f64, f64) {
    let mut st = 0.0f64;
    let mut sti = 0.0f64;
    if n <= 0 {
        return (0.0, 0.0);
    }
    let n = n as usize;
    let m = n % 5;
    if m != 0 {
        for i in 1..=m {
            st = st + x[i][0] * y[i][0] - x[i][1] * y[i][1];
            sti = sti + x[i][1] * y[i][0] + x[i][0] * y[i][1];
        }
        if n < 5 {
            return (st, sti);
        }
    }
    let mut i = m + 1;
    while i <= n {
        st = st + x[i][0] * y[i][0] - x[i][1] * y[i][1] + x[i + 1][0] * y[i + 1][0] - x[i + 1][1] * y[i + 1][1]
            + x[i + 2][0] * y[i + 2][0]
            - x[i + 2][1] * y[i + 2][1]
            + x[i + 3][0] * y[i + 3][0]
            - x[i + 3][1] * y[i + 3][1]
            + x[i + 4][0] * y[i + 4][0]
            - x[i + 4][1] * y[i + 4][1];
        sti = sti
            + x[i][1] * y[i][0]
            + x[i][0] * y[i][1]
            + x[i + 1][1] * y[i + 1][0]
            + x[i + 1][0] * y[i + 1][1]
            + x[i + 2][1] * y[i + 2][0]
            + x[i + 2][0] * y[i + 2][1]
            + x[i + 3][1] * y[i + 3][0]
            + x[i + 3][0] * y[i + 3][1]
            + x[i + 4][1] * y[i + 4][0]
            + x[i + 4][0] * y[i + 4][1];
        i += 5;
    }
    (st, sti)
}

/// `Xaxpy` inside one packed array: bp(iy+1..) += t * bp(ix+1..), iy + n <= ix.
fn xaxpy_in(n: i32, sa: f64, sai: f64, bp: &mut [[f64; 2]], ix: usize, iy: usize) {
    if n <= 0 {
        return;
    }
    if sa == 0.0 && sai == 0.0 {
        return;
    }
    for i in 1..=n as usize {
        let (xr, xi) = (bp[ix + i][0], bp[ix + i][1]);
        let aa = bp[iy + i][0] + sa * xr - sai * xi;
        bp[iy + i][1] = bp[iy + i][1] + sa * xi + sai * xr;
        bp[iy + i][0] = aa;
    }
}

/// `Xswap` inside one packed array: bp(a+1..a+n) with bp(b+1..b+n).
fn xswap_in(n: i32, bp: &mut [[f64; 2]], a: usize, b: usize) {
    for i in 1..=n.max(0) as usize {
        bp.swap(a + i, b + i);
    }
}

/// `Xspfa`: factor the complex symmetric packed matrix bp[1..] (order n).
fn xspfa(bp: &mut [[f64; 2]], n: i32, kpvt: &mut [i32]) -> i32 {
    let zero = 0.0f64;
    let one = 1.0f64;
    let alpha = (one + sqrt(17.0)) / 8.0;
    let mut info = 0;
    let mut k = n;
    let mut ik = ((n * (n - 1)) / 2) as usize;
    loop {
        // 10
        if k == 0 {
            break;
        }
        if k <= 1 {
            kpvt[1] = 1;
            if bp[1][0] == zero && bp[1][1] == zero {
                info = 1;
            }
            break;
        }
        let ku = k as usize;
        let km1 = k - 1;
        let kk = ik + ku;
        let absakk = bp[kk][0] * bp[kk][0] + bp[kk][1] * bp[kk][1];
        let imax = ixamax(k - 1, &bp[ik..]);
        let imk = ik + imax as usize;
        let colmax = bp[imk][0] * bp[imk][0] + bp[imk][1] * bp[imk][1];
        let kstep;
        let iswap;
        let im = ((imax * (imax - 1)) / 2) as usize;
        if absakk >= alpha * colmax {
            kstep = 1;
            iswap = 0;
        } else {
            let mut rowmax = zero;
            let imaxp1 = imax + 1;
            let mut imj = im + 2 * imax as usize;
            for j in imaxp1..=k {
                let aa = bp[imj][0] * bp[imj][0] + bp[imj][1] * bp[imj][1];
                rowmax = dmax1(rowmax, aa);
                imj += j as usize;
            }
            if imax != 1 {
                let jmax = ixamax(imax - 1, &bp[im..]);
                let jmim = jmax as usize + im;
                let aa = bp[jmim][0] * bp[jmim][0] + bp[jmim][1] * bp[jmim][1];
                rowmax = dmax1(rowmax, aa);
            }
            let imim = imax as usize + im;
            let aa = bp[imim][0] * bp[imim][0] + bp[imim][1] * bp[imim][1];
            if aa >= alpha * rowmax {
                kstep = 1;
                iswap = 1;
            } else if absakk >= alpha * colmax * (colmax / rowmax) {
                kstep = 1;
                iswap = 0;
            } else {
                kstep = 2;
                iswap = if imax != km1 { 1 } else { 0 };
            }
        }
        if dmax1(absakk, colmax) == zero {
            kpvt[ku] = k;
            info = k;
        } else if kstep != 2 {
            if iswap != 0 {
                xswap_in(imax, bp, im, ik);
                let mut imj = ik + imax as usize;
                for jj in imax..=k {
                    let j = (k + imax - jj) as usize;
                    let jk = ik + j;
                    bp.swap(jk, imj);
                    imj -= j - 1;
                }
            }
            let mut ij = ik - (ku - 1);
            for jj in 1..=km1 {
                let j = (k - jj) as usize;
                let jk = ik + j;
                let aa = bp[kk][0] * bp[kk][0] + bp[kk][1] * bp[kk][1];
                let dmulk = -(bp[jk][0] * bp[kk][0] + bp[jk][1] * bp[kk][1]) / aa;
                let dmulki = (bp[jk][0] * bp[kk][1] - bp[jk][1] * bp[kk][0]) / aa;
                xaxpy_in(j as i32, dmulk, dmulki, bp, ik, ij);
                bp[jk][0] = dmulk;
                bp[jk][1] = dmulki;
                ij -= j - 1;
            }
            kpvt[ku] = k;
            if iswap != 0 {
                kpvt[ku] = imax;
            }
        } else {
            let km1k = ik + ku - 1;
            let ikm1 = ik - (ku - 1);
            if iswap != 0 {
                xswap_in(imax, bp, im, ikm1);
                let mut imj = ikm1 + imax as usize;
                for jj in imax..=km1 {
                    let j = (km1 + imax - jj) as usize;
                    let jkm1 = ikm1 + j;
                    bp.swap(jkm1, imj);
                    imj -= j - 1;
                }
                bp.swap(km1k, imk);
            }
            let km2 = k - 2;
            if km2 != 0 {
                let aa = bp[km1k][0] * bp[km1k][0] + bp[km1k][1] * bp[km1k][1];
                let ak = (bp[kk][0] * bp[km1k][0] + bp[kk][1] * bp[km1k][1]) / aa;
                let aki = (bp[kk][1] * bp[km1k][0] - bp[kk][0] * bp[km1k][1]) / aa;
                let km1km1 = ikm1 + ku - 1;
                let akm1 = (bp[km1km1][0] * bp[km1k][0] + bp[km1km1][1] * bp[km1k][1]) / aa;
                let akm1i = (bp[km1km1][1] * bp[km1k][0] - bp[km1km1][0] * bp[km1k][1]) / aa;
                let denom = one - (ak * akm1 - aki * akm1i);
                let denomi = -(ak * akm1i + aki * akm1);
                let dd = denom * denom + denomi * denomi;
                let mut ij = ik - (ku - 1) - (ku - 2);
                for jj in 1..=km2 {
                    let j = (km1 - jj) as usize;
                    let jk = ik + j;
                    let bk = (bp[jk][0] * bp[km1k][0] + bp[jk][1] * bp[km1k][1]) / aa;
                    let bki = (bp[jk][1] * bp[km1k][0] - bp[jk][0] * bp[km1k][1]) / aa;
                    let jkm1 = ikm1 + j;
                    let bkm1 = (bp[jkm1][0] * bp[km1k][0] + bp[jkm1][1] * bp[km1k][1]) / aa;
                    let bkm1i = (bp[jkm1][1] * bp[km1k][0] - bp[jkm1][0] * bp[km1k][1]) / aa;
                    let xx = akm1 * bk - akm1i * bki - bkm1;
                    let xxi = akm1 * bki + akm1i * bk - bkm1i;
                    let dmulk = (xx * denom + xxi * denomi) / dd;
                    let dmulki = (xxi * denom - xx * denomi) / dd;
                    let xx = ak * bkm1 - aki * bkm1i - bk;
                    let xxi = ak * bkm1i + aki * bkm1 - bki;
                    let dmlkm1 = (xx * denom + xxi * denomi) / dd;
                    let dmlkmi = (xxi * denom - xx * denomi) / dd;
                    xaxpy_in(j as i32, dmulk, dmulki, bp, ik, ij);
                    xaxpy_in(j as i32, dmlkm1, dmlkmi, bp, ikm1, ij);
                    bp[jk][0] = dmulk;
                    bp[jk][1] = dmulki;
                    bp[jkm1][0] = dmlkm1;
                    bp[jkm1][1] = dmlkmi;
                    ij -= j - 1;
                }
            }
            kpvt[ku] = 1 - k;
            if iswap != 0 {
                kpvt[ku] = -imax;
            }
            kpvt[ku - 1] = kpvt[ku];
        }
        ik -= ku - 1;
        if kstep == 2 {
            ik -= ku - 2;
        }
        k -= kstep;
    }
    info
}

/// `Xspsl`: solve with the factors of `xspfa` (b[1..=n] in and out).
fn xspsl(bp: &[[f64; 2]], n: i32, kpvt: &[i32], b: &mut [[f64; 2]]) {
    let one = 1.0f64;
    let mut k = n;
    let mut ik = ((n * (n - 1)) / 2) as i64;
    while k != 0 {
        let ku = k as usize;
        let iku = ik as usize;
        let kk = iku + ku;
        if kpvt[ku] >= 0 {
            if k != 1 {
                let kp = kpvt[ku] as usize;
                if kp != ku {
                    b.swap(ku, kp);
                }
                let (sa, sai) = (b[ku][0], b[ku][1]);
                xaxpy(k - 1, sa, sai, &bp[iku..], b);
            }
            let aa = bp[kk][0] * bp[kk][0] + bp[kk][1] * bp[kk][1];
            let ab = (b[ku][0] * bp[kk][0] + b[ku][1] * bp[kk][1]) / aa;
            b[ku][1] = (b[ku][1] * bp[kk][0] - b[ku][0] * bp[kk][1]) / aa;
            b[ku][0] = ab;
            k -= 1;
            ik -= k as i64;
        } else {
            let ikm1 = iku - (ku - 1);
            if k != 2 {
                let kp = kpvt[ku].unsigned_abs() as usize;
                if kp != ku - 1 {
                    b.swap(ku - 1, kp);
                }
                let (sa, sai) = (b[ku][0], b[ku][1]);
                xaxpy(k - 2, sa, sai, &bp[iku..], b);
                let (sa, sai) = (b[ku - 1][0], b[ku - 1][1]);
                xaxpy(k - 2, sa, sai, &bp[ikm1..], b);
            }
            let km1k = iku + ku - 1;
            let kk = iku + ku;
            let aa = bp[km1k][0] * bp[km1k][0] + bp[km1k][1] * bp[km1k][1];
            let ak = (bp[kk][0] * bp[km1k][0] + bp[kk][1] * bp[km1k][1]) / aa;
            let aki = (bp[kk][1] * bp[km1k][0] - bp[kk][0] * bp[km1k][1]) / aa;
            let km1km1 = ikm1 + ku - 1;
            let akm1 = (bp[km1km1][0] * bp[km1k][0] + bp[km1km1][1] * bp[km1k][1]) / aa;
            let akm1i = (bp[km1km1][1] * bp[km1k][0] - bp[km1km1][0] * bp[km1k][1]) / aa;
            let bk = (b[ku][0] * bp[km1k][0] + b[ku][1] * bp[km1k][1]) / aa;
            let bki = (b[ku][1] * bp[km1k][0] - b[ku][0] * bp[km1k][1]) / aa;
            let bkm1 = (b[ku - 1][0] * bp[km1k][0] + b[ku - 1][1] * bp[km1k][1]) / aa;
            let bkm1i = (b[ku - 1][1] * bp[km1k][0] - b[ku - 1][0] * bp[km1k][1]) / aa;
            let denom = ak * akm1 - aki * akm1i - one;
            let denomi = ak * akm1i + aki * akm1;
            let dd = denom * denom + denomi * denomi;
            let ab = akm1 * bk - akm1i * bki - bkm1;
            let abi = akm1i * bk + akm1 * bki - bkm1i;
            b[ku][0] = (ab * denom + abi * denomi) / dd;
            b[ku][1] = (abi * denom - ab * denomi) / dd;
            let ab = ak * bkm1 - aki * bkm1i - bk;
            let abi = aki * bkm1 + ak * bkm1i - bki;
            b[ku - 1][0] = (ab * denom + abi * denomi) / dd;
            b[ku - 1][1] = (abi * denom - ab * denomi) / dd;
            k -= 2;
            ik = ik - (k as i64 + 1) - k as i64;
        }
    }
    let mut k = 1i32;
    let mut ik = 0usize;
    while k <= n {
        let ku = k as usize;
        if kpvt[ku] >= 0 {
            if k != 1 {
                let (xr, xi) = xdotq(k - 1, &bp[ik..], b);
                b[ku][0] = b[ku][0] + xr;
                b[ku][1] = b[ku][1] + xi;
                let kp = kpvt[ku] as usize;
                if kp != ku {
                    b.swap(ku, kp);
                }
            }
            ik += ku;
            k += 1;
        } else {
            if k != 1 {
                let (xr, xi) = xdotq(k - 1, &bp[ik..], b);
                b[ku][0] = b[ku][0] + xr;
                b[ku][1] = b[ku][1] + xi;
                let ikp1 = ik + ku;
                let (xr, xi) = xdotq(k - 1, &bp[ikp1..], b);
                b[ku + 1][0] = b[ku + 1][0] + xr;
                b[ku + 1][1] = b[ku + 1][1] + xi;
                let kp = kpvt[ku].unsigned_abs() as usize;
                if kp != ku {
                    b.swap(ku, kp);
                }
            }
            ik += ku + ku + 1;
            k += 2;
        }
    }
}

impl Rml {
    /// `Yinvrs`: Yinv = inverse of Ymat (by the number of channels).
    fn yinvrs(&mut self, e: &mut Endf) {
        match self.nchann {
            2 => self.twoch(),
            3 => self.threech(),
            n if n > 3 => self.fourch(e),
            // 1, and a computed GO TO out of range falls through to 10
            _ => self.onech(),
        }
    }

    /// `Onech`
    fn onech(&mut self) {
        let zero = 0.0f64;
        let one = 1.0f64;
        let (y1, y2) = (self.ymat[(1, 1)], self.ymat[(2, 1)]);
        if y1 + y2 == y1 {
            self.yinv[(1, 1)] = one / y1;
            self.yinv[(2, 1)] = -(y2 / y1) / y1;
        } else if y1 + y2 == y2 {
            self.yinv[(1, 1)] = (y1 / y2) / y2;
            self.yinv[(2, 1)] = -one / y2;
        } else if y1 == zero {
            self.yinv[(1, 1)] = zero;
            self.yinv[(2, 1)] = -one / y2;
        } else {
            let aa = y1 * y1 + y2 * y2;
            self.yinv[(1, 1)] = y1 / aa;
            self.yinv[(2, 1)] = -y2 / aa;
        }
    }

    /// `Twoch`
    fn twoch(&mut self) {
        let zero = 0.0f64;
        let one = 1.0f64;
        let y = &mut self.ymat;
        if y[(1, 1)] != zero || y[(1, 2)] != zero || y[(1, 3)] != zero {
            let mut v = zero;
            let mut k = 0usize;
            for i in 1..=3 {
                if y[(1, i)].abs() > v {
                    k = i;
                }
                if y[(1, i)].abs() > v {
                    v = y[(1, i)].abs();
                }
                if y[(2, i)].abs() > v {
                    k = i;
                }
                if y[(2, i)].abs() > v {
                    v = y[(2, i)].abs();
                }
            }
            if v > zero {
                if k == 2 {
                    for i in 1..=3 {
                        y[(1, i)] = y[(1, i)] / v;
                        y[(2, i)] = y[(2, i)] / v;
                    }
                } else {
                    y[(1, k)] = y[(1, k)] / v;
                    y[(2, k)] = y[(2, k)] / v;
                    y[(1, 2)] = y[(1, 2)] / sqrt(v);
                    y[(2, 2)] = y[(2, 2)] / sqrt(v);
                }
            }
            let bbr = y[(1, 1)] * y[(1, 3)] - y[(2, 1)] * y[(2, 3)] - y[(1, 2)] * y[(1, 2)] + y[(2, 2)] * y[(2, 2)];
            let bbi = y[(1, 1)] * y[(2, 3)] + y[(2, 1)] * y[(1, 3)] - 2.0 * y[(1, 2)] * y[(2, 2)];
            let (aar, aai);
            if bbr + bbi != bbi {
                if bbr + bbi != bbr {
                    let aa = one / (bbr * bbr + bbi * bbi);
                    aar = bbr * aa;
                    aai = -bbi * aa;
                } else {
                    aar = one / bbr;
                    aai = -(bbi / bbr) / bbr;
                }
            } else {
                aar = (bbr / bbi) / bbi;
                aai = -one / bbi;
            }
            let z = &mut self.yinv;
            z[(1, 1)] = aar * y[(1, 3)] - aai * y[(2, 3)];
            z[(2, 1)] = aar * y[(2, 3)] + aai * y[(1, 3)];
            z[(1, 2)] = -aar * y[(1, 2)] + aai * y[(2, 2)];
            z[(2, 2)] = -aar * y[(2, 2)] - aai * y[(1, 2)];
            z[(1, 3)] = aar * y[(1, 1)] - aai * y[(2, 1)];
            z[(2, 3)] = aar * y[(2, 1)] + aai * y[(1, 1)];
            if v != zero {
                if k == 2 {
                    for i in 1..=3 {
                        z[(1, i)] = z[(1, i)] / v;
                        z[(2, i)] = z[(2, i)] / v;
                    }
                } else {
                    z[(1, k)] = z[(1, k)] / v;
                    z[(2, k)] = z[(2, k)] / v;
                    z[(1, 2)] = z[(1, 2)] / sqrt(v);
                    z[(2, 2)] = z[(2, 2)] / sqrt(v);
                }
            }
        } else if y[(2, 2)] != zero {
            let z = &mut self.yinv;
            z[(1, 1)] = zero;
            z[(1, 2)] = zero;
            z[(1, 3)] = zero;
            let v = y[(2, 1)] * y[(2, 3)] - y[(2, 2)] * y[(2, 2)];
            z[(2, 1)] = -y[(2, 3)] / v;
            z[(2, 2)] = y[(2, 2)] / v;
            z[(2, 3)] = -y[(2, 1)] / v;
        } else {
            let z = &mut self.yinv;
            z[(1, 1)] = zero;
            z[(1, 2)] = zero;
            z[(1, 3)] = zero;
            z[(2, 1)] = -one / y[(2, 1)];
            z[(2, 2)] = zero;
            z[(2, 3)] = -one / y[(2, 3)];
        }
    }

    /// `Threech`
    fn threech(&mut self) {
        let zero = 0.0f64;
        let one = 1.0f64;
        let two = 2.0f64;
        let mut r = [[0.0f64; 3]; 7];
        for i in 1..=6 {
            r[i][1] = self.ymat[(1, i)];
            r[i][2] = self.ymat[(2, i)];
        }
        let (v1, v2, v3) = scale3(&mut r);
        let mut izz = 0;
        for i in 1..=6 {
            if r[i][1] != zero {
                izz = 1;
            }
        }
        if r[2][2] != zero || r[4][2] != zero || r[5][2] != zero {
            izz = 1;
        }
        let mut ri = [[0.0f64; 3]; 7];
        for i in 1..=6 {
            ri[i][1] = self.yinv[(1, i)];
            ri[i][2] = self.yinv[(2, i)];
        }
        // r[k][1] = Ymat(1,k), r[k][2] = Ymat(2,k)
        let a = |k: usize| r[k][1];
        let b = |k: usize| r[k][2];
        if izz == 0 {
            for i in 1..=6 {
                ri[i][1] = zero;
                ri[i][2] = zero;
            }
            ri[1][2] = -one / b(1);
            ri[3][2] = -one / b(3);
            ri[6][2] = -one / b(6);
        } else {
            let fc1r = a(3) * a(6) - b(3) * b(6) - a(5) * a(5) + b(5) * b(5);
            let fc1i = b(3) * a(6) + a(3) * b(6) - two * a(5) * b(5);
            let fc2r = a(2) * a(6) - b(2) * b(6) - a(4) * a(5) + b(4) * b(5);
            let fc2i = b(2) * a(6) + a(2) * b(6) - a(4) * b(5) - b(4) * a(5);
            let fc3r = a(2) * a(5) - b(2) * b(5) - a(4) * a(3) + b(4) * b(3);
            let fc3i = b(2) * a(5) + a(2) * b(5) - b(4) * a(3) - a(4) * b(3);
            let aar = a(1) * fc1r - a(2) * fc2r + a(4) * fc3r - (b(1) * fc1i - b(2) * fc2i + b(4) * fc3i);
            let aai = a(1) * fc1i - a(2) * fc2i + a(4) * fc3i + (b(1) * fc1r - b(2) * fc2r + b(4) * fc3r);
            let (dcr, dci);
            if aar + aai != aai {
                if aar + aai != aar {
                    let aa = aar * aar + aai * aai;
                    dcr = aar / aa;
                    dci = -aai / aa;
                } else {
                    dcr = one / aar;
                    dci = -(aai / aar) / aar;
                }
            } else {
                dcr = (aar / aai) / aai;
                dci = -one / aai;
            }
            ri[1][1] = fc1r * dcr - fc1i * dci;
            ri[1][2] = fc1r * dci + fc1i * dcr;
            ri[2][1] = -fc2r * dcr + fc2i * dci;
            ri[2][2] = -fc2r * dci - fc2i * dcr;
            let p3 = a(1) * a(6) - a(4) * a(4) - b(1) * b(6) + b(4) * b(4);
            let q3 = b(1) * a(6) - two * a(4) * b(4) + a(1) * b(6);
            ri[3][1] = p3 * dcr - q3 * dci;
            ri[3][2] = p3 * dci + q3 * dcr;
            ri[4][1] = fc3r * dcr - fc3i * dci;
            ri[4][2] = fc3r * dci + fc3i * dcr;
            let p5 = a(1) * a(5) - a(2) * a(4) - b(1) * b(5) + b(2) * b(4);
            let q5 = a(1) * b(5) - a(2) * b(4) + b(1) * a(5) - b(2) * a(4);
            ri[5][1] = -p5 * dcr + q5 * dci;
            ri[5][2] = -p5 * dci - q5 * dcr;
            let p6 = a(1) * a(3) - a(2) * a(2) - b(1) * b(3) + b(2) * b(2);
            let q6 = b(1) * a(3) - two * a(2) * b(2) + a(1) * b(3);
            ri[6][1] = p6 * dcr - q6 * dci;
            ri[6][2] = p6 * dci + q6 * dcr;
            unscl3(v1, v2, v3, &mut r, &mut ri);
        }
        for i in 1..=6 {
            self.ymat[(1, i)] = r[i][1];
            self.ymat[(2, i)] = r[i][2];
            self.yinv[(1, i)] = ri[i][1];
            self.yinv[(2, i)] = ri[i][2];
        }
    }

    /// `Fourch`: the inverse by Xspfa and Xspsl.
    fn fourch(&mut self, e: &mut Endf) {
        let zero = 0.0f64;
        let one = 1.0f64;
        let n = self.nchann;
        let nt = ((n * (n + 1)) / 2) as usize;
        let mut bp = vec![[0.0f64; 2]; nt + 2];
        for k in 1..=nt {
            bp[k] = [self.ymat[(1, k)], self.ymat[(2, k)]];
        }
        let mut kpvt = [0i32; 101];
        let info = xspfa(&mut bp, n, &mut kpvt);
        for k in 1..=nt {
            self.ymat[(1, k)] = bp[k][0];
            self.ymat[(2, k)] = bp[k][1];
        }
        if info != 0 {
            let mut t = L::new();
            t.s(" Problem in Xspfa with Info=").i(info, 5).nl();
            e.lst(&t);
        }
        let nu = n.max(0) as usize;
        let mut dummy = vec![[0.0f64; 2]; MAXNCHAN.max(nu) + 2];
        let mut kj = 0usize;
        for k in 1..=nu {
            for j in 1..=nu {
                dummy[j] = [zero, zero];
            }
            dummy[k][0] = one;
            xspsl(&bp, n, &kpvt, &mut dummy);
            for j in 1..=k {
                kj += 1;
                self.yinv[(1, kj)] = dummy[j][0];
                self.yinv[(2, kj)] = dummy[j][1];
            }
        }
        // (Dummy is EQUIVALENCEd to Xqr, which Setxqx sets again)
    }

    /// `Setxqx`: the Xq and Xxxx matrices.
    fn setxqx(&mut self) {
        let n = self.nchann.max(0) as usize;
        for i in 1..=n {
            for j in 1..=n {
                self.xqr[(i, j)] = 0.0;
                self.xqi[(i, j)] = 0.0;
            }
        }
        for i in 1..=n {
            for j in 1..=n {
                let ij = ijkl(j, i);
                for k in 1..=n {
                    let jk = ijkl(k, j);
                    self.xqr[(k, i)] = self.xqr[(k, i)] + self.yinv[(1, ij)] * self.rmat[(1, jk)]
                        - self.yinv[(2, ij)] * self.rmat[(2, jk)];
                    self.xqi[(k, i)] = self.xqi[(k, i)]
                        + self.yinv[(1, ij)] * self.rmat[(2, jk)]
                        + self.yinv[(2, ij)] * self.rmat[(1, jk)];
                }
            }
        }
        let mut ij = 0usize;
        for i in 1..=n {
            let plr = self.rootp[i] * self.elinvr[i];
            let pli = self.rootp[i] * self.elinvi[i];
            for j in 1..=i {
                ij += 1;
                self.xxxxr[ij] = self.rootp[j] * (self.xqr[(j, i)] * plr - self.xqi[(j, i)] * pli);
                self.xxxxi[ij] = self.rootp[j] * (self.xqi[(j, i)] * plr + self.xqr[(j, i)] * pli);
            }
        }
    }

    /// `Sectio`: the cross section pieces Crss of group Kg.
    fn sectio(&mut self, npp_sum: i32) {
        let zero = 0.0f64;
        let one = 1.0f64;
        let two = 2.0f64;
        let kg = self.kg as usize;
        for jj in 1..=npp_sum.max(0) as usize {
            self.crss[jj] = zero;
        }
        let nent = self.nentnn.max(0) as usize;
        let mut ii = 0usize;
        let mut ij = 0usize;
        for i in 1..=nent {
            let zz = self.zke[(i, kg)] * self.zke[(i, kg)];
            ii += i;
            let mut termn = self.sinsqr[i] * (one - two * self.xxxxi[ii]) - self.sin2ph[i] * self.xxxxr[ii];
            termn = termn / zz;
            for j in 1..=i {
                ij += 1;
                let mut ar = (self.xxxxr[ij] * self.xxxxr[ij] + self.xxxxi[ij] * self.xxxxi[ij]) / zz;
                if i != j {
                    ar = ar + ar;
                }
                termn = termn + ar;
            }
            self.crss[1] = termn + self.crss[1];
        }
        self.crss[1] = self.crss[1] * self.dgoj;
        let mut ii = 0usize;
        let mut ij = 0usize;
        for i in 1..=nent {
            ii += i;
            let zz = self.zke[(i, kg)] * self.zke[(i, kg)];
            let mut terma = self.xxxxi[ii] / zz;
            for j in 1..=i {
                ij += 1;
                let mut ar = (-(self.xxxxr[ij] * self.xxxxr[ij]) - self.xxxxi[ij] * self.xxxxi[ij]) / zz;
                if i != j {
                    ar = ar + ar;
                }
                terma = terma + ar;
            }
            self.crss[2] = terma + self.crss[2];
        }
        self.crss[2] = self.crss[2] * self.dgoj;
        for jj in 1..=self.nextnn.max(0) {
            let j = (jj + self.nentnn) as usize;
            if j <= self.nchann.max(0) as usize {
                let ip = self.ipp[(j, kg)] as usize;
                for i in 1..=nent {
                    let zz = self.zke[(i, kg)] * self.zke[(i, kg)];
                    let ij = (j * (j - 1)) / 2 + i;
                    self.crss[ip] =
                        self.crss[ip] + (self.xxxxr[ij] * self.xxxxr[ij] + self.xxxxi[ij] * self.xxxxi[ij]) / zz;
                }
            }
        }
        if self.npp > 2 {
            for ip in 3..=self.npp as usize {
                self.crss[ip] = self.crss[ip] * self.dgoj;
            }
        }
    }

    /// `Betset`: the energy-independent channel constants.
    fn betset(&mut self, e: &mut Endf, ngr1: i32, ngr2: i32) {
        let zero = 0.0f64;
        let one = 1.0f64;
        let half = 0.5f64;
        if self.nres <= 0 {
            return;
        }
        let mut minres = if ngr1 <= 1 { 1 } else { self.nresg[(ngr1 - 1) as usize] + 1 };
        for igg in ngr1..=ngr2 {
            let ig = igg as usize;
            let mmaxc = self.nchan[ig].max(0) as usize;
            for j in 1..=mmaxc {
                let lsp = self.lspin[(j, ig)];
                for ires in minres..=self.nresg[ig] {
                    let ir = ires as usize;
                    self.betapr[(j, ir)] = zero;
                    let mut p = one;
                    if self.gamma[(j, ir)] == zero {
                    } else {
                        if self.lpent[self.ipp[(j, ig)] as usize] != 0 {
                            let mut ex = (self.eres[ir] - self.echan[(j, ig)]).abs();
                            if ex != zero {
                                ex = sqrt(ex);
                                let rho = self.zkte[(j, ig)] * ex;
                                if self.zeta7[(j, ig)] == zero {
                                    let rho2z = rho * rho;
                                    p = facts3(lsp, rho2z);
                                    if p <= 0.0 {
                                        p = 1.0;
                                    }
                                } else {
                                    let eta = self.zeta7[(j, ig)] / ex;
                                    p = self.cool.coulomb(e, self.pi, rho, lsp, eta);
                                    if p <= 0.0 {
                                        p = 1.0;
                                    }
                                }
                            }
                        }
                        self.betapr[(j, ir)] = sqrt(half * self.gamma[(j, ir)].abs() / p);
                        if self.gamma[(j, ir)] < zero {
                            self.betapr[(j, ir)] = -self.betapr[(j, ir)];
                        }
                    }
                }
            }
            for ires in minres..=self.nresg[ig] {
                let ir = ires as usize;
                let mut kl = 0usize;
                for k in 1..=mmaxc {
                    for l in 1..=k {
                        kl += 1;
                        self.beta7[(kl, ir)] = self.betapr[(l, ir)] * self.betapr[(k, ir)];
                    }
                }
            }
            for ires in minres..=self.nresg[ig] {
                let ir = ires as usize;
                self.gbetpr[(2, ir)] = half * self.gamgam[ir].abs();
                self.gbetpr[(1, ir)] = sqrt(self.gbetpr[(2, ir)]);
                if self.gamgam[ir] < zero {
                    self.gbetpr[(1, ir)] = -self.gbetpr[(1, ir)];
                }
                self.gbetpr[(3, ir)] = self.gbetpr[(2, ir)] * self.gbetpr[(2, ir)];
            }
            minres = self.nresg[ig] + 1;
        }
    }
}

/// COMMON/COOLCOM/ (MAXL = 100; one more for the L+1 indexes at MAXL).
const MAXL: usize = 100;

/// The Coulomb functions of the RML code (COULOMB, COOL1, COOL2, JWKB,
/// ASYMP1, XSIGLL, ASYMP2, TAYLOR, GETFG, BIGETA) and their COMMON.
#[derive(Clone)]
pub(crate) struct Cool {
    f: [f64; MAXL + 3],
    fpr: [f64; MAXL + 3],
    g: [f64; MAXL + 3],
    gpr: [f64; MAXL + 3],
    sigcool: [f64; MAXL + 3],
    // SAVEd locals of COOL2 that a call can read before it sets them
    cool2_xl: f64,
    cool2_fjwkb: f64,
}

impl Default for Cool {
    fn default() -> Cool {
        Cool {
            f: [0.0; MAXL + 3],
            fpr: [0.0; MAXL + 3],
            g: [0.0; MAXL + 3],
            gpr: [0.0; MAXL + 3],
            sigcool: [0.0; MAXL + 3],
            cool2_xl: 0.0,
            cool2_fjwkb: 0.0,
        }
    }
}

impl Cool {
    /// `COULOMB`: the Coulomb penetrability.
    pub(crate) fn coulomb(&mut self, e: &mut Endf, pi: f64, rho: f64, lnow: i32, eta: f64) -> f64 {
        let mut pencoul = 0.0f64;
        if lnow < 0 {
            return pencoul;
        }
        let mut llmax = lnow + 2;
        if llmax > 100 {
            return pencoul;
        }
        if rho < 0.02 {
            self.cool1(e, pi, eta, rho, lnow, &mut llmax, &mut pencoul);
        } else {
            // IFAIL > 0 would call COOL1, but the IF before it catches all
            // IFAIL /= 0 with an empty branch
            let _ifail = self.cool2(e, rho, eta, lnow, llmax, &mut pencoul);
        }
        pencoul
    }

    fn cool1(&mut self, e: &mut Endf, pi: f64, eeta: f64, rrho: f64, lnow: i32, llmax: &mut i32, pencoul: &mut f64) {
        let ten = 1.0e1f64;
        let five = 5.0f64;
        let eta = eeta;
        let rho = rrho;
        let lmax = *llmax;
        if eta > ten * rho && eta > five {
            self.bigeta(e, pi, eta, rho, lnow, llmax, pencoul);
        } else {
            let (mut u, mut upr, mut rhoi);
            if eta >= five {
                let (a, b, c) = asymp1(eta);
                rhoi = a;
                u = b;
                upr = c;
                taylor(eta, rho, &mut u, &mut upr, &mut rhoi);
            } else {
                let sigma0 = self.xsigll(pi, eta, lmax);
                let (a, b, c) = asymp2(eta, rho, sigma0);
                u = a;
                upr = b;
                rhoi = c;
                if u.abs() <= 1.0e25 {
                    taylor(eta, rho, &mut u, &mut upr, &mut rhoi);
                }
            }
            let g0 = u;
            let g0pr = upr;
            if g0.abs() > 1.0e+25 {
                *llmax = 0;
                self.g[1] = g0;
                self.gpr[1] = g0pr;
                self.f[1] = 0.0;
                self.fpr[1] = 0.0;
            } else {
                self.getfg(eta, rho, llmax, lnow, g0, g0pr);
            }
            let lplus1 = (lnow + 1) as usize;
            let asq = self.f[lplus1] * self.f[lplus1] + self.g[lplus1] * self.g[lplus1];
            *pencoul = rho / asq;
        }
    }

    fn cool2(&mut self, e: &mut Endf, xx: f64, eta1: f64, lnow: i32, llmax: i32, pencoul: &mut f64) -> i32 {
        let zero = 0.0f64;
        let half = 0.5f64;
        let one = 1.0f64;
        let two = 2.0f64;
        let ten = 1.0e1f64;
        let ten2 = 100.0f64;
        let tm30 = 1.0e-30f64;
        let abort = 2.0e4f64;
        let accur = 1.0e-16f64;
        let mut iexp = 1i32;
        let eta = eta1;
        let mut gjwkb = zero;
        let acc = accur;
        let acc4 = acc * ten2 * ten2 * 0.1;
        let acch = sqrt(acc);
        if xx <= acch {
            return -1;
        }
        let x = xx;
        let xlm = zero;
        let e2mm1 = eta * eta + xlm * xlm + xlm;
        let mut ixlturn = if x * (x - two * eta) < xlm * xlm + xlm { 1 } else { 0 };
        let xll = llmax as f64;
        let l1x = (llmax + 1) as usize;
        let xi = one / x;
        let mut fcl = one;
        let mut pk = xll + one;
        let px = pk + abort;
        let mut fx;
        let mut pk1;
        let mut ek;
        loop {
            // 10
            ek = eta / pk;
            fx = (ek + pk * xi) * fcl + (fcl - one) * xi;
            pk1 = pk + one;
            if (eta * x + pk * pk1).abs() <= acc {
                let t = eta / pk1;
                fcl = (one + ek * ek) / (one + t * t);
                pk = two + pk;
                continue;
            }
            break;
        }
        let mut d = one / ((pk + pk1) * (xi + ek / pk1));
        let mut df = -fcl * (one + ek * ek) * d;
        if fcl != one {
            fcl = -one;
        }
        if d < zero {
            fcl = -fcl;
        }
        fx = fx + df;
        let mut p = one;
        loop {
            // 20
            pk = pk1;
            pk1 = pk1 + one;
            ek = eta / pk;
            let tk = (pk + pk1) * (xi + ek / pk1);
            d = tk - d * (one + ek * ek);
            if d.abs() <= acch {
                let mut t = L::new();
                t.nl().s(" CF1 ACCURACY LOSS: D,DF,ACCH,K,ETA/K,ETA,X = ");
                for v in [d, df, acch, pk, ek, eta, x] {
                    t.s(&crate::ffmt::ep(v, 9, 2, 1));
                }
                t.nl().nl();
                e.tty(&t);
                p = p + one;
                if p > two {
                    return 1;
                }
            }
            d = one / d;
            if d < zero {
                fcl = -fcl;
            }
            df = df * (d * tk - one);
            fx = fx + df;
            if pk > px {
                return 1;
            }
            if df.abs() >= fx.abs() * acc {
                continue;
            }
            break;
        }
        let mut xl = self.cool2_xl;
        if llmax > 0 {
            fcl = fcl * tm30;
            let mut fpl = fcl * fx;
            self.fpr[l1x] = fpl;
            self.f[l1x] = fcl;
            xl = xll;
            for lp in 1..=llmax as usize {
                let elxx = eta / xl;
                let rl = sqrt(one + elxx * elxx);
                let sl = elxx + xl * xi;
                let l = l1x - lp;
                let fcl1 = (fcl * sl + fpl) / rl;
                fpl = fcl1 * sl - fcl * rl;
                fcl = fcl1;
                self.f[l] = fcl;
                self.fpr[l] = fpl;
                self.g[l + 1] = rl;
                xl = xl - one;
            }
            if fcl == zero {
                fcl = acc;
            }
            fx = fpl / fcl;
        }
        let mut fjwkb = self.cool2_fjwkb;
        if ixlturn != 0 {
            let xlmmax = dmax1(xlm, zero);
            jwkb(x, eta, xlmmax, &mut fjwkb, &mut gjwkb, &mut iexp);
            self.cool2_fjwkb = fjwkb;
        }
        let (w0, gam, q);
        if iexp > 1 || gjwkb > one / (acch * ten2) {
            w0 = fjwkb;
            gam = gjwkb * w0;
            p = fx;
            q = one;
        } else {
            ixlturn = 0;
            let ta = two * abort;
            let mut pk = zero;
            let wi = eta + eta;
            p = zero;
            let mut qq = one - eta * xi;
            let mut ar = -e2mm1;
            let mut ai = eta;
            let br = two * (x - eta);
            let mut bi = two;
            let mut dr = br / (br * br + bi * bi);
            let mut di = -bi / (br * br + bi * bi);
            let mut dp = -xi * (ar * di + ai * dr);
            let mut dq = xi * (ar * dr - ai * di);
            loop {
                // 40
                p = p + dp;
                qq = qq + dq;
                pk = pk + two;
                ar = ar + pk;
                ai = ai + wi;
                bi = bi + two;
                let dd = ar * dr - ai * di + br;
                di = ai * dr + ar * di + bi;
                let c = one / (dd * dd + di * di);
                dr = c * dd;
                di = -c * di;
                let a = br * dr - bi * di - one;
                let b = bi * dr + br * di;
                let c = dp * a - dq * b;
                dq = dp * b + dq * a;
                dp = c;
                if pk > ta {
                    return 2;
                }
                if dp.abs() + dq.abs() >= (p.abs() + qq.abs()) * acc {
                    continue;
                }
                break;
            }
            let mut paccq = half * acc / dmin1(qq.abs(), one);
            if p.abs() > qq.abs() {
                paccq = paccq * p.abs();
            }
            let _ = paccq;
            if qq <= acc4 * p.abs() {
                return 3;
            }
            gam = (fx - p) / qq;
            w0 = one / sqrt((fx - p) * gam + qq);
            q = qq;
        }
        let fcm = w0.abs().copysign(fcl);
        self.f[1] = fcm;
        let mut gcl = if ixlturn == 0 { fcm * gam } else { gjwkb };
        self.g[1] = gcl;
        let mut gpl = gcl * (p - q / gam);
        self.gpr[1] = gpl;
        self.fpr[1] = fcm * fx;
        let w = w0 / fcl.abs();
        for l in 1..=llmax.max(0) as usize {
            xl = xl + one;
            let elxx = eta / xl;
            let rl = self.g[l + 1];
            let sl = elxx + xl * xi;
            let gcl1 = (sl * gcl - gpl) / rl;
            gpl = rl * gcl - sl * gcl1;
            gcl = gcl1;
            self.g[l + 1] = gcl1;
            self.gpr[l + 1] = gpl;
            self.fpr[l + 1] = w * self.fpr[l + 1];
            self.f[l + 1] = w * self.f[l + 1];
        }
        self.cool2_xl = xl;
        let l = (lnow + 1) as usize;
        if iexp > 1 {
            if iexp < 150 {
                let asq = self.g[l] * self.g[l];
                let aaa = powi(ten, -iexp * 2);
                *pencoul = xx / asq * aaa;
            }
        } else {
            let asq = self.f[l] * self.f[l] + self.g[l] * self.g[l];
            *pencoul = xx / asq;
        }
        0
    }

    /// `XSIGLL`: the Coulomb phase shifts (SIGCOOL); returns SIGMA0.
    fn xsigll(&mut self, pi: f64, eeta: f64, lmax: i32) -> f64 {
        let zero = 0.0f64;
        let one = 1.0f64;
        let two = 2.0f64;
        let mmmxxx = 100000;
        let small = 0.000001f64;
        let euler = 0.577215664901532860606512f64;
        let ber = [
            0.0,
            0.1666666666666666666666666666666666667f64,
            -0.0333333333333333333333333333333333333,
            0.0238095238095238095238095238095238095,
            -0.0333333333333333333333333333333333333,
            0.0757575757575757575757575757575757576,
        ];
        let eta = eeta;
        let peta = eta.abs();
        let mut sigma0;
        if peta >= 3.0 {
            let mut sum = zero;
            for i in 1..=5 {
                let xi = i as f64;
                let m = 2 * i - 1;
                let xm = m as f64;
                sum = sum + ber[i as usize] / (two * xi * xm * powi(peta, m));
            }
            sigma0 = pi / 4.0 + peta * (log(peta) - one) - sum;
        } else {
            let mut sumas = zero;
            for is in 1..=mmmxxx {
                let s = is as f64;
                let tempx = peta / s;
                let mut as_;
                if s <= two * peta {
                    as_ = tempx - atan(tempx);
                } else {
                    as_ = zero;
                    let mut k = 0;
                    for j in 1..=mmmxxx {
                        let m = j + j + 1;
                        let xm = m as f64;
                        let add = powi(tempx, m) / xm;
                        if k == 0 {
                            as_ = as_ + add;
                            k = 1;
                        } else {
                            as_ = as_ - add;
                            k = 0;
                        }
                        if (add / as_).abs() <= small {
                            break;
                        }
                    }
                }
                sumas = sumas + as_;
                if (as_ / sumas).abs() <= small {
                    break;
                }
            }
            sigma0 = -euler * peta + sumas;
        }
        if eta < zero {
            sigma0 = -sigma0;
        }
        self.sigcool[1] = sigma0;
        if lmax > 0 {
            for ll in 1..=lmax as usize {
                let xl = ll as f64;
                self.sigcool[ll + 1] = self.sigcool[ll] + atan(eta / xl);
            }
        }
        sigma0
    }

    /// `GETFG`: the Coulomb functions F and G for L up to LLMAX.
    fn getfg(&mut self, eta: f64, rho: f64, llmax: &mut i32, lnow: i32, g0: f64, g0pr: f64) {
        let one = 1.0f64;
        let two = 2.0f64;
        let three = 3.0f64;
        let lmax = *llmax;
        let mut limit = 3.max(lmax + 1);
        self.g[1] = g0;
        self.gpr[1] = g0pr;
        self.g[2] = ((eta + one / rho) * self.g[1] - self.gpr[1]) / sqrt(eta * eta + one);
        for l in 3..=limit {
            let lu = l as usize;
            let xl = (l - 1) as f64;
            let tempx = sqrt(xl * xl + eta * eta);
            let t = eta / (xl - one);
            self.g[lu] = (two * xl - one) / tempx * (eta / (xl - one) + xl / rho) * self.g[lu - 1]
                - xl / tempx * sqrt(one + t * t) * self.g[lu - 2];
            if self.g[lu].abs() > 1.0e+12 && l > lnow {
                limit = l;
                break;
            }
        }
        // 10
        let lim = limit as usize;
        let mut gm2 = self.g[lim - 1];
        let mut gm1 = self.g[lim];
        let mut gm = 0.0f64;
        let mut il = -1;
        let mut j = limit;
        let mut found = false;
        while j <= 10000 {
            let xl = j as f64;
            let tempx = sqrt(xl * xl + eta * eta);
            let t = eta / (xl - one);
            gm = (two * xl - one) / tempx * (eta / (xl - one) + xl / rho) * gm1 - xl / tempx * sqrt(one + t * t) * gm2;
            if (self.g[lim] / gm).abs() > 1.0e-4 {
                il = -2;
            }
            if il > 0 {
                found = true;
                break;
            }
            il += 1;
            gm2 = gm1;
            gm1 = gm;
            j += 1;
        }
        let _ = found;
        // 20
        let xl = j as f64;
        let mut fp1 = xl / gm / sqrt(xl * xl + eta * eta);
        let mut fp2 = 0.0f64;
        let mut l = j - 1;
        for _ll in 1..=j - 3 - limit {
            l -= 1;
            let xl = l as f64;
            let temp2 = sqrt((xl + one) * (xl + one) + eta * eta);
            let t = eta / (xl + two);
            let fp = ((two * xl + three) * (eta / (xl + two) + (xl + one) / rho) * fp1
                - (xl + one) * sqrt(one + t * t) * fp2)
                / temp2;
            fp2 = fp1;
            fp1 = fp;
        }
        for _ll in 1..=limit + 2 {
            l -= 1;
            let xl = l as f64;
            let temp2 = sqrt((xl + one) * (xl + one) + eta * eta);
            let t = eta / (xl + two);
            let fp = ((two * xl + three) * (eta / (xl + two) + (xl + one) / rho) * fp1
                - (xl + one) * sqrt(one + t * t) * fp2)
                / temp2;
            self.f[(l + 1) as usize] = fp;
            fp2 = fp1;
            fp1 = fp;
        }
        self.fpr[1] = (one / rho + eta) * self.f[1] - sqrt(one + eta * eta) * self.f[2];
        for l in 2..=limit {
            let lu = l as usize;
            let xl = l as f64;
            let t = eta / xl;
            self.fpr[lu] = (xl / rho + eta / xl) * self.f[lu] - sqrt(one + t * t) * self.f[lu + 1];
            let tempx = eta / (xl - one);
            self.gpr[lu] = sqrt(one + tempx * tempx) * self.g[lu - 1] - ((xl - one) / rho + tempx) * self.g[lu];
        }
        if limit <= lmax {
            *llmax = limit - 1;
        }
    }

    /// `BIGETA`: the penetrability for a large eta.
    #[allow(clippy::too_many_arguments)]
    fn bigeta(&mut self, e: &mut Endf, pi: f64, eeta: f64, rrho: f64, lnow: i32, llmax: &mut i32, pencoul: &mut f64) {
        let half = 0.5f64;
        let one = 1.0f64;
        let two = 2.0f64;
        let euler = 0.577215664901532860606512f64;
        let eta = eeta;
        let rho = rrho;
        let q = two * rho * eta;
        let zhalf = sqrt(q);
        let z = zhalf * two;
        fn stop(e: &mut Endf, n: i32, lst_first: bool) -> ! {
            let mut t = L::new();
            t.nl().nl().nl().s(" ERROR - STOP IN BIGETA IN RML/MRML08.F    # ").i(n, 1).nl().nl().nl().nl();
            if lst_first {
                e.lst(&t);
                e.tty(&t);
            } else {
                e.tty(&t);
                e.lst(&t);
            }
            e.enderror();
        }
        let mut sum = one;
        let mut a = q;
        let mut ok = false;
        for k in 1..=100 {
            if sum + a == sum {
                ok = true;
                break;
            }
            sum = sum + a;
            let t = (k + 1) as f64;
            a = a * q / (t * t);
        }
        if !ok {
            stop(e, 1, true);
        }
        let ai0 = sum;
        sum = -(log(zhalf) + euler) * ai0;
        a = q;
        let mut b = one;
        ok = false;
        for k in 1..=100 {
            if sum + a * b == sum {
                ok = true;
                break;
            }
            sum = sum + a * b;
            b = b + one / ((k + 1) as f64);
            let t = (k + 1) as f64;
            a = a * q / (t * t);
        }
        if !ok {
            stop(e, 2, false);
        }
        let ak0 = sum;
        sum = one;
        a = q / two;
        ok = false;
        for k in 1..=100 {
            if sum + a == sum {
                ok = true;
                break;
            }
            sum = sum + a;
            a = a * q / (((k + 1) as f64) * ((k + 2) as f64));
        }
        if !ok {
            stop(e, 3, false);
        }
        let ai1 = sum * zhalf;
        sum = one / z + (log(zhalf) + euler) * ai1 - zhalf * half;
        a = zhalf * q / two;
        b = one;
        let mut c = half * half;
        ok = false;
        for k in 1..=100 {
            if sum - a * (b + c) == sum {
                ok = true;
                break;
            }
            sum = sum - a * (b + c);
            c = half / ((k + 2) as f64);
            b = b + one / ((k + 1) as f64);
            a = a * q / (((k + 1) as f64) * ((k + 2) as f64));
        }
        if !ok {
            stop(e, 4, false);
        }
        let ak1 = sum;
        let mut c = sqrt(pi * rho);
        let mut d = sqrt(two * pi * eta);
        self.f[1] = c * ai1;
        self.fpr[1] = d * ai0;
        c = two * c / pi;
        d = two * d / pi;
        self.g[1] = c * ak1;
        self.gpr[1] = -d * ak0;
        let g0 = self.g[1];
        let g0pr = self.gpr[1];
        if lnow > 0 {
            self.getfg(eta, rho, llmax, lnow, g0, g0pr);
        }
        let a = pi * eta;
        let b = exp(-a);
        let n = (lnow + 1) as usize;
        if self.f[n] * b * b + self.g[n] == self.g[n] {
            *pencoul = (rho * b / self.g[n]) / self.g[n] * b;
        } else {
            self.f[n] = self.f[n] * b;
            self.g[n] = self.g[n] / b;
            self.fpr[n] = self.fpr[n] * b;
            self.gpr[n] = self.gpr[n] / b;
            let lplus1 = n;
            let asq = self.f[lplus1] * self.f[lplus1] + self.g[lplus1] * self.g[lplus1];
            *pencoul = rho / asq;
        }
    }
}

/// `JWKB`: the WKB approximation of F and G.
fn jwkb(xx: f64, eta1: f64, xl: f64, fjwkb: &mut f64, gjwkb: &mut f64, iexp: &mut i32) {
    let zero = 0.0f64;
    let half = 0.5f64;
    let one = 1.0f64;
    let ten = 1.0e1f64;
    let aloge = 0.434294481903251816667932f64;
    let six35 = 0.1714285714285714285714285714285714285714285f64;
    let x = xx;
    let eta = eta1;
    let gh2 = x * (eta + eta - x);
    let xll1 = dmax1(xl * xl + xl, zero);
    if gh2 + xll1 <= zero {
        return;
    }
    let hll = xll1 + six35;
    let hl = sqrt(hll);
    let sl = eta / hl + hl / x;
    let rl2 = one + eta * eta / hll;
    let gh = sqrt(gh2 + hll) / x;
    let t = gh + sl;
    let mut phi = x * gh - half * (hl * log(t * t / rl2) - log(gh));
    if eta != zero {
        phi = phi - eta * atan2(x * gh, x - eta);
    }
    let phi10 = -phi * aloge;
    *iexp = phi10 as i32;
    if *iexp > 70 {
        *gjwkb = pow(ten, phi10 - *iexp as f64);
    } else {
        *gjwkb = exp(-phi);
        *iexp = 0;
    }
    *fjwkb = half / (gh * *gjwkb);
}

/// `ASYMP1`: (RHOI, U, UPR) for eta >= 5.
fn asymp1(eeta: f64) -> (f64, f64, f64) {
    let eta = eeta;
    let ceta = pow(eta, 0.3333333333333333f64);
    let seta = sqrt(ceta);
    let temp = 1.0f64 / (ceta * ceta);
    let t2 = temp * temp;
    let u = 1.223404016f64
        * seta
        * (1.0
            + t2 * (0.04959570165
                + temp * (-0.008888888889 + t2 * (0.002455199181 + temp * (-0.0009108958061 + t2 * 0.0002534684115)))));
    let upr = -0.7078817734f64
        * (1.0
            + temp
                * (-0.1728260369
                    + t2 * (0.0003174603174
                        + temp * (-0.003581214850 + t2 * (0.0003117824680 - temp * 0.0009073966427)))))
        / seta;
    let rhoi = 2.0 * eta;
    (rhoi, u, upr)
}

/// `ASYMP2`: (U, UPR, RHOI) by the asymptotic series.
fn asymp2(eeta: f64, rrho: f64, sigma0: f64) -> (f64, f64, f64) {
    let zero = 0.0f64;
    let one = 1.0f64;
    let two = 2.0f64;
    let ten = 1.0e1f64;
    let del = 100.0f64;
    let epslon = 0.000001f64;
    let eta = eeta;
    let rho = rrho;
    let mut rhoi = dmax1(dmax1(rho * two, ten), ten * eta);
    let mut z = [0.0f64; 5];
    'outer: loop {
        // 10
        let mut xn = zero;
        let mut zold = [0.0, one, zero, zero, one - eta / rhoi];
        let mut bigz = [0.0f64; 5];
        for i in 1..=4 {
            z[i] = zold[i];
            bigz[i] = z[i].abs();
        }
        let mut jcheck = 0;
        let mut znew = [0.0f64; 5];
        for _n in 1..=100 {
            let temp = two * (xn + one) * rhoi;
            let an = (two * xn + one) * eta / temp;
            let bn = (eta * eta - xn * (xn + one)) / temp;
            xn = xn + one;
            znew[1] = an * zold[1] - bn * zold[2];
            znew[2] = an * zold[2] + bn * zold[1];
            znew[3] = an * zold[3] - bn * zold[4] - znew[1] / rhoi;
            znew[4] = an * zold[4] + bn * zold[3] - znew[2] / rhoi;
            let mut icheck = 0;
            for i in 1..=4 {
                z[i] = z[i] + znew[i];
                zold[i] = znew[i];
                let temp2 = z[i].abs();
                bigz[i] = dmax1(bigz[i], z[i].abs());
                if bigz[i] / temp2 > del {
                    rhoi = rhoi * 2.0;
                    continue 'outer;
                }
                if (znew[i] / z[i]).abs() <= epslon {
                    icheck += 1;
                }
            }
            let w = z[1] * z[4] - z[2] * z[3];
            if w.abs() > ten {
                rhoi = rhoi * 2.0;
                continue 'outer;
            }
            if icheck == 4 {
                jcheck += 1;
                if jcheck >= 4 {
                    break 'outer;
                }
            } else {
                jcheck = 0;
            }
        }
        // 20
        rhoi = rhoi * 2.0;
    }
    // 30
    let phi = rhoi - eta * log(two * rhoi) + sigma0;
    let cosphix = cos(phi);
    let sinphix = sin(phi);
    let g0 = z[1] * cosphix - z[2] * sinphix;
    let g0pr = z[3] * cosphix - z[4] * sinphix;
    (g0, g0pr, rhoi)
}

/// `TAYLOR`: move U, UPR from RHOI to RHO by Taylor series.
fn taylor(eeta: f64, rrho: f64, u: &mut f64, upr: &mut f64, rhoi: &mut f64) {
    let zero = 0.0f64;
    let one = 1.0f64;
    let two = 2.0f64;
    let epslon = 1.0e-6f64;
    let bigger = 1.0e10f64;
    let biggst = 1.0e30f64;
    let del = 100.0f64;
    let eta = eeta;
    let rho = rrho;
    let mut delta = rho - *rhoi;
    if delta == zero {
        return;
    }
    let mut a = [0.0f64; 102];
    loop {
        // 10
        a[1] = *u;
        a[2] = delta * *upr;
        a[3] = -delta * delta / two * (one - two * eta / *rhoi) * a[1];
        let mut nstart = 4usize;
        let (sum, sumpr);
        'pass: loop {
            // 20
            let mut jcheck = 0;
            let mut s = zero;
            let mut spr = zero;
            let mut big = zero;
            let mut bigpr = zero;
            let mut nstop = 100usize;
            let mut done = false;
            for n in 1..=100usize {
                let xn = (n - 1) as f64;
                if n >= nstart {
                    a[n] = -(delta * (xn - one) * (xn - two) * a[n - 1]
                        + (*rhoi - two * eta) * (delta * delta) * a[n - 2]
                        + (delta * delta * delta) * a[n - 3])
                        / (*rhoi * (xn - one) * xn);
                    if a[n] > bigger {
                        nstop = n;
                        break;
                    }
                }
                s = s + a[n];
                spr = spr + xn * a[n];
                if s >= biggst || spr >= biggst {
                    nstop = n;
                    break;
                }
                big = dmax1(big, s.abs());
                bigpr = dmax1(bigpr, spr.abs());
                if s == zero || spr == zero {
                    jcheck = 0;
                } else {
                    if (big / s).abs() >= del || (bigpr / spr).abs() >= del {
                        nstop = n;
                        break;
                    }
                    if (a[n] / s).abs() >= epslon || (xn * a[n] / spr).abs() >= epslon {
                        jcheck = 0;
                    } else {
                        jcheck += 1;
                        if jcheck >= 4 {
                            done = true;
                            break;
                        }
                    }
                }
            }
            if done {
                sum = s;
                sumpr = spr;
                break 'pass;
            }
            // 30
            nstart = nstart.max(nstop + 1);
            let m = nstart - 1;
            delta = delta / two;
            let mut temp = two;
            for n in 1..=m {
                temp = temp / two;
                a[n] = a[n] * temp;
            }
        }
        // 40
        *u = sum;
        *upr = sumpr / delta;
        *rhoi = *rhoi + delta;
        delta = rho - *rhoi;
        if delta.abs() >= epslon {
            continue;
        }
        return;
    }
}

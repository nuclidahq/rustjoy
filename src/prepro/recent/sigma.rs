//! RECENT: cross sections at one energy (SIGMA and the formalisms), the
//! penetration and shift factors, and the energy grid helpers (SUBINT,
//! NOODLE).

use super::times::{NTIMES, TIMES};
use super::*;
use crate::fmath::{atan, cos, exp, log, sin, sqrt};

/// COMMON/PARAMS/ and SAVEd values of the cross-section routines.
#[derive(Default)]
pub(crate) struct SigmaSave {
    pub(crate) rho2: f64,
    pub(crate) rhop: f64,
    pub(crate) betae: f64,
    pub(crate) sf2: f64,
    pub(crate) pf: f64,
    pub(crate) ps: f64,
    pub(crate) cosps: f64,
    pub(crate) sinps: f64,
    pub(crate) signti: f64,
    pub(crate) signni: f64,
    pub(crate) signgi: f64,
    pub(crate) signfi: f64,
    pub(crate) signxi: f64,
    pub(crate) signli: f64,
    // SIGAA4
    comfc1: f64,
    comfc2: f64,
    // NOODLE
    addnod: i32,
}

impl Recent {
    #[inline]
    fn rt(&self, k: i32, i: i32) -> f64 {
        self.b[x_restab(k, i)]
    }

    /// `SIGMA`: the resonance cross sections at energy e.
    pub(crate) fn sigma(&mut self, e: f64, signow: &mut [f64; MAXNREACT + 1]) {
        if self.numrho > 0 {
            self.setrho(e);
        }
        let nreact = self.nreact;
        for j in 2..=nreact as usize {
            signow[j] = 0.0;
        }
        let nsect = self.nsect;
        for isect in 1..=nsect {
            self.isect = isect;
            let is = isect as usize;
            let mode1 = self.mode[is];
            if mode1 <= 0 {
                continue;
            }
            self.low = self.nlow[is];
            self.lhi = self.nhigh[is];
            self.ngr1 = self.ngrtab[is][1];
            self.ngr2 = self.ngrtab[is][2];
            self.rm.npp = self.npptab[is];
            self.sg.signti = 0.0;
            self.sg.signni = 0.0;
            self.sg.signgi = 0.0;
            self.sg.signfi = 0.0;
            match mode1 {
                2 => self.sigbwm(e),
                3 => self.sigrm1(e),
                4 => self.sigaa5(e),
                5 => self.siggrm(),
                6 => self.sighrf(e),
                7 => {
                    self.sigrml(e);
                    for j in 1..=nreact as usize {
                        signow[j] = self.rm.rmlsigma[j];
                        if self.nthres[j] <= 0 {
                            if signow[j] < self.ec.xclow {
                                signow[j] = 0.0;
                            } else {
                                self.nthres[j] = 1;
                            }
                        }
                    }
                    continue;
                }
                8 => self.sigaa4(e),
                9 | 10 => {
                    let mut t = L::new();
                    t.nl().nl().nl().s(" ERROR - Illegal Resonance Parameter Mode.").nl();
                    t.s("         Execution Terminated.").nl().nl().nl().nl();
                    self.e.lst(&t);
                    self.e.tty(&t);
                    self.e.enderror();
                }
                11 => self.sigurp(e),
                12 => self.sigurs(),
                // 1, and a computed GO TO out of range (falls through to 10)
                _ => self.sigbw1(e),
            }
            // 130
            self.sg.betae = self.beta[is] / e;
            let be = self.sg.betae;
            signow[2] = signow[2] + self.sg.signni * be;
            signow[3] = signow[3] + self.sg.signgi * be;
            signow[4] = signow[4] + self.sg.signfi * be;
        }
        self.isect = nsect + 1;
        let mut totsum = 0.0f64;
        for j in 2..=nreact as usize {
            totsum = totsum + signow[j];
        }
        signow[1] = totsum;
    }

    /// `SETRHO`: the energy dependent scattering radii at e.
    fn setrho(&mut self, e: f64) {
        for ksect in 1..=self.nsect as usize {
            if self.nrho[ksect] == 0 {
                continue;
            }
            self.setrho_one(e, ksect);
            if self.naptab[ksect] == 1 {
                self.rhox2[ksect] = self.rhop1[ksect] * self.rhop1[ksect];
            }
        }
    }

    fn setrho_one(&mut self, e: f64, ksect: usize) {
        let lnx = self.nrho[ksect] as usize;
        let inx1 = self.inxrho[lnx][1];
        let inx2 = self.inxrho[lnx][2];
        let inx3 = self.inxrho[lnx][3];
        let inx4 = self.inxrho[lnx][4];
        let mut l = inx3;
        let mut at = None;
        while l <= inx4 {
            if e < self.erhotb[l as usize] {
                at = Some(20);
                break;
            }
            if e == self.erhotb[l as usize] {
                at = Some(50);
                break;
            }
            l += 1;
        }
        let mut go50 = false;
        match at {
            None => {
                l = inx4;
                go50 = true;
            }
            Some(50) => go50 = true,
            _ => {
                if l == inx3 {
                    go50 = true;
                }
            }
        }
        if go50 {
            self.rhop1[ksect] = self.rhotab[l as usize];
            return;
        }
        l -= 1;
        let inx5 = l - inx3 + 1;
        let mut j = inx1;
        let mut found = false;
        while j <= inx2 {
            if inx5 > self.nbtrho[j as usize] {
                found = true;
                break;
            }
            j += 1;
        }
        if !found {
            j = inx2 + 1;
        }
        j -= 1;
        let intx = self.intrho[j as usize];
        let (e1, e2) = (self.erhotb[l as usize], self.erhotb[l as usize + 1]);
        let (r1, r2) = (self.rhotab[l as usize], self.rhotab[l as usize + 1]);
        self.rhop1[ksect] = self.rhoint(e, e1, e2, r1, r2, intx);
    }

    /// `SETRHO1`: the scattering radius at |Er| for section ksect.
    pub(crate) fn setrho1(&mut self, erabs: f64, ksect: i32) {
        let k = ksect as usize;
        self.setrho_one(erabs, k);
        self.rhox2[k] = self.rhop1[k] * self.rhop1[k];
    }

    /// `RHOINT`
    fn rhoint(&mut self, e: f64, e1: f64, e2: f64, r1: f64, r2: f64, intx: i32) -> f64 {
        let one = self.one;
        if intx < 1 || intx > 5 {
            let mut t = L::new();
            t.nl().nl().nl().s(" ERROR - Interpolating Scattering Radius.").nl();
            t.s("         Illegal Interpolation Code =").i(intx, 5).s(" (MUST be 1 to 5).").nl();
            t.s("         Correct Evaluated Data and Re-Run Program.").nl();
            self.e.both(&t);
            self.e.enderror();
        }
        let de12 = e2 - e1;
        if de12 == 0.0 {
            let mut f = [[b' '; 11]; 2];
            out9(e1, &mut f[0]);
            out9(e2, &mut f[1]);
            let mut t = L::new();
            t.nl().nl().nl().s(" ERROR - Interpolating Scattering Radius.").nl();
            t.s("         Illegal Interpolation Over ZERO Length Interval.").nl();
            t.s("         E1,E2=").b(&f[0]).x(1).b(&f[1]).nl();
            t.s("         Correct Evaluated Data and Rr-Run Program.").nl();
            t.s("         Execution Terminated.").nl().nl().nl().nl();
            self.e.both(&t);
            self.e.enderror();
        }
        let bad_log = |s: &mut Recent| -> ! {
            let mut t = L::new();
            t.nl().nl().nl().s(" ERROR - Interpolating Scattering Radius.").nl();
            t.s("         Illegal Log Energy Interpolation Using Negative Energy.").nl();
            t.s("         Interpolation Code=");
            // the first item of the list is a character: a run-time error
            s.e.both(&t);
            super::super::endfio::fatal("Fortran runtime error: Expected INTEGER for item 1 in formatted transfer, got CHARACTER");
        };
        match intx {
            1 => r1,
            2 => {
                let wt2 = (e - e1) / de12;
                let wt1 = one - wt2;
                wt1 * r1 + wt2 * r2
            }
            3 => {
                if e1 <= 0.0 || e2 <= 0.0 || e <= 0.0 {
                    bad_log(self);
                }
                let wt2 = log(e / e1) / log(e2 / e1);
                let wt1 = one - wt2;
                wt1 * r1 + wt2 * r2
            }
            4 => {
                let wt2 = (e - e1) / de12;
                let wt1 = one - wt2;
                exp(wt1 * log(r1) + wt2 * log(r2))
            }
            _ => {
                if e1 <= 0.0 || e2 <= 0.0 || e <= 0.0 {
                    bad_log(self);
                }
                let wt2 = log(e / e1) / log(e2 / e1);
                let wt1 = one - wt2;
                exp(wt1 * log(r1) + wt2 * log(r2))
            }
        }
    }

    /// The common start of SIGBW1, SIGBWM and SIGHRF.
    fn bw_start(&mut self, e: f64) -> (f64, f64) {
        let is = self.isect as usize;
        self.sg.rho2 = e * self.rhox2[is];
        self.sg.rhop = self.rhop1[is] * sqrt(e);
        let (sf2, pf) = self.facts2(self.lvalue[is], self.sg.rho2);
        self.sg.sf2 = sf2;
        self.sg.pf = pf;
        self.sg.ps = self.facphi(self.lvalue[is], self.sg.rhop);
        self.sg.cosps = cos(self.sg.ps);
        self.sg.sinps = sin(self.sg.ps);
        let sin2ps = self.two * self.sg.sinps * self.sg.cosps;
        let sinps2 = self.two * self.sg.sinps * self.sg.sinps;
        (sin2ps, sinps2)
    }

    /// `SIGBW1`: single level Breit-Wigner.
    fn sigbw1(&mut self, e: f64) {
        let (sin2ps, sinps2) = self.bw_start(e);
        let is = self.isect as usize;
        let pfc = if self.lrxtab[is] > 0 {
            let rhoz2 = (e + self.qvalue[is]) * self.rhox2[is];
            self.facts3(self.lrxtab[is] - 1, rhoz2)
        } else {
            0.0
        };
        let (half, two, zero) = (self.half, self.two, self.zero);
        let (pf, sf2) = (self.sg.pf, self.sg.sf2);
        let lhi = self.lhi;
        loop {
            let low = self.low;
            let gj = self.rt(2, low);
            let ajnow = self.b[x_resjtab(low)];
            let mut signn1 = zero;
            let mut signn2 = zero;
            let mut signn3 = zero;
            let mut signgj = zero;
            let mut signfj = zero;
            let mut jr = low;
            while jr <= lhi {
                if (ajnow - self.b[x_resjtab(jr)]).abs() > 0.01 {
                    break;
                }
                let er = self.b[x_enres(jr)];
                if er.abs() <= 0.0 {
                    jr += 1;
                    continue;
                }
                let gamc = pfc * self.rt(3, jr);
                let gn = self.rt(4, jr);
                let gamn = pf * gn;
                let gamg = self.rt(5, jr);
                let gamf = self.rt(6, jr);
                let gamt = gamn + gamg + gamf + gamc;
                let gamt2 = half * gamt;
                let de = e - (er + gn * (self.b[x_shift2(jr)] - sf2));
                let den = de * de + gamt2 * gamt2;
                let comfac = gamn / den;
                signn1 = signn1 + comfac * gamn;
                signn2 = signn2 + comfac * gamt;
                signn3 = signn3 + comfac * de;
                signgj = signgj + comfac * gamg;
                signfj = signfj + comfac * gamf;
                jr += 1;
            }
            self.sg.signni = self.sg.signni + gj * (signn1 - signn2 * sinps2 + two * signn3 * sin2ps);
            self.sg.signgi = self.sg.signgi + gj * signgj;
            self.sg.signfi = self.sg.signfi + gj * signfj;
            self.low = jr;
            if self.low > lhi {
                break;
            }
        }
        self.sg.signni = self.sg.signni + self.potl[is] * sinps2;
    }

    /// `SIGBWM`: multi-level Breit-Wigner.
    fn sigbwm(&mut self, e: f64) {
        let (sin2ps, sinps2) = self.bw_start(e);
        let is = self.isect as usize;
        let pfc = if self.lrxtab[is] > 0 {
            let rhoz2 = (e + self.qvalue[is]) * self.rhox2[is];
            self.facts3(self.lrxtab[is] - 1, rhoz2)
        } else {
            0.0
        };
        let (half, zero) = (self.half, self.zero);
        let (pf, sf2) = (self.sg.pf, self.sg.sf2);
        let lhi = self.lhi;
        loop {
            let low = self.low;
            let gj = self.rt(2, low);
            let ajnow = self.b[x_resjtab(low)];
            let mut signn1 = zero;
            let mut signn2 = zero;
            let mut signgj = zero;
            let mut signfj = zero;
            let mut jr = low;
            while jr <= lhi {
                if (ajnow - self.b[x_resjtab(jr)]).abs() > 0.01 {
                    break;
                }
                let er = self.b[x_enres(jr)];
                if er.abs() <= 0.0 {
                    jr += 1;
                    continue;
                }
                let gamc = pfc * self.rt(3, jr);
                let gn = self.rt(4, jr);
                let gamn = pf * gn;
                let gamg = self.rt(5, jr);
                let gamf = self.rt(6, jr);
                let de = e - (er + gn * (self.b[x_shift2(jr)] - sf2));
                let gamt2 = half * (gamn + gamg + gamf + gamc);
                let den = de * de + gamt2 * gamt2;
                let comfac = gamn / den;
                signn1 = signn1 + comfac * gamt2;
                signn2 = signn2 + comfac * de;
                signgj = signgj + comfac * gamg;
                signfj = signfj + comfac * gamf;
                jr += 1;
            }
            let a = sinps2 - signn1;
            let b = sin2ps + signn2;
            self.sg.signni = self.sg.signni + gj * (a * a + b * b);
            self.sg.signgi = self.sg.signgi + gj * signgj;
            self.sg.signfi = self.sg.signfi + gj * signfj;
            self.low = jr;
            if self.low > lhi {
                break;
            }
        }
        self.sg.signni = self.sg.signni + self.addl[is] * sinps2;
    }

    /// `SIGRM1`: Reich-Moore.
    fn sigrm1(&mut self, e: f64) {
        let is = self.isect as usize;
        self.sg.rho2 = e * self.rhox2[is];
        self.sg.rhop = self.rhop1[is] * sqrt(e);
        self.sg.pf = self.facts3(self.lvalue[is], self.sg.rho2);
        self.sg.ps = self.facphi(self.lvalue[is], self.sg.rhop);
        self.sg.cosps = cos(self.sg.ps);
        self.sg.sinps = sin(self.sg.ps);
        let (zero, one, two, four) = (self.zero, self.one, self.two, self.four);
        let sin2ps = two * self.sg.sinps * self.sg.cosps;
        let sinps2 = two * self.sg.sinps * self.sg.sinps;
        let pf = self.sg.pf;
        let lhi = self.lhi;
        if self.lfwl[is] == 0 {
            loop {
                let low = self.low;
                let gj = self.rt(2, low);
                let ajnow = self.b[x_resjtab(low)];
                let mut r11 = zero;
                let mut s11 = zero;
                let mut jr = low;
                while jr <= lhi {
                    if (ajnow - self.b[x_resjtab(jr)]).abs() > 0.01 {
                        break;
                    }
                    let er = self.b[x_enres(jr)];
                    if er.abs() <= 0.0 {
                        jr += 1;
                        continue;
                    }
                    let gamn = pf * self.rt(3, jr);
                    let gamng2 = self.rt(4, jr);
                    let de = er - e;
                    let den = de * de + gamng2 * gamng2;
                    let de2 = de / den;
                    let gamng4 = gamng2 / den;
                    r11 = r11 + gamng4 * gamn;
                    s11 = s11 + de2 * gamn;
                    jr += 1;
                }
                let det = (r11 + one) * (r11 + one) + s11 * s11;
                let si11 = -s11 / det;
                let ri11 = -(r11 * (r11 + one) + s11 * s11) / det;
                let signg1 = -four * gj * (ri11 + (ri11 * ri11 + si11 * si11));
                let a = sinps2 + two * ri11;
                let b = sin2ps + two * si11;
                self.sg.signni = self.sg.signni + gj * (a * a + b * b);
                self.sg.signgi = self.sg.signgi + signg1;
                self.low = jr;
                if self.low > lhi {
                    break;
                }
            }
            self.sg.signni = self.sg.signni + self.addl[is] * sinps2;
            return;
        }
        // 40: with fission
        loop {
            let low = self.low;
            let gj = self.rt(2, low);
            let ajnow = self.b[x_resjtab(low)];
            let mut r = [[0.0f64; 4]; 4];
            let mut s = [[0.0f64; 4]; 4];
            let mut jr = low;
            while jr <= lhi {
                if (ajnow - self.b[x_resjtab(jr)]).abs() > 0.01 {
                    break;
                }
                let er = self.b[x_enres(jr)];
                if er.abs() <= 0.0 {
                    jr += 1;
                    continue;
                }
                let gamn = pf * self.rt(3, jr);
                let gamn2 = sqrt(gamn);
                let gamng2 = self.rt(4, jr);
                let gamfa2 = self.rt(5, jr);
                let gamfa = gamfa2 * gamfa2;
                let gamfb2 = self.rt(6, jr);
                let gamfb = gamfb2 * gamfb2;
                let de = er - e;
                let den = de * de + gamng2 * gamng2;
                let de2 = de / den;
                let gamng4 = gamng2 / den;
                let gamnfa = gamn2 * gamfa2;
                let gamnfb = gamn2 * gamfb2;
                let gamfab = gamfa2 * gamfb2;
                r[1][1] = r[1][1] + gamng4 * gamn;
                r[1][2] = r[1][2] + gamng4 * gamnfa;
                r[1][3] = r[1][3] + gamng4 * gamnfb;
                r[2][2] = r[2][2] + gamng4 * gamfa;
                r[2][3] = r[2][3] + gamng4 * gamfab;
                r[3][3] = r[3][3] + gamng4 * gamfb;
                s[1][1] = s[1][1] + de2 * gamn;
                s[1][2] = s[1][2] + de2 * gamnfa;
                s[1][3] = s[1][3] + de2 * gamnfb;
                s[2][2] = s[2][2] + de2 * gamfa;
                s[2][3] = s[2][3] + de2 * gamfab;
                s[3][3] = s[3][3] + de2 * gamfb;
                jr += 1;
            }
            r[2][1] = r[1][2];
            s[2][1] = s[1][2];
            r[3][1] = r[1][3];
            s[3][1] = s[1][3];
            r[3][2] = r[2][3];
            s[3][2] = s[2][3];
            let (ri, si) = frobns3(&r, &s, one, zero);
            let gj4 = four * gj;
            let (ri11, si11, ri12, si12, ri13, si13) = (ri[1][1], si[1][1], ri[1][2], si[1][2], ri[1][3], si[1][3]);
            let signg1 = -gj4 * (ri11 + (ri11 * ri11 + si11 * si11));
            let a = sinps2 + two * ri11;
            let b = sin2ps + two * si11;
            self.sg.signni = self.sg.signni + gj * (a * a + b * b);
            let signf1 = gj4 * (ri12 * ri12 + ri13 * ri13 + si12 * si12 + si13 * si13);
            self.sg.signgi = self.sg.signgi + (signg1 - signf1);
            self.sg.signfi = self.sg.signfi + signf1;
            self.low = jr;
            if self.low > lhi {
                break;
            }
        }
        self.sg.signni = self.sg.signni + self.addl[is] * sinps2;
    }

    fn backgr(&self, jr: i32, e: f64) -> f64 {
        let r = |k| self.rt(k, jr);
        (((r(4) / e + r(3)) / e + r(2)) / e + r(1)) + (r(6) * e + r(5)) * e
    }

    fn aa_background(&mut self, li: i32, e: f64) {
        let low = self.low;
        match li {
            1 => self.sg.signti = self.backgr(low, e),
            2 => self.sg.signfi = self.backgr(low, e),
            3 => {
                self.sg.signti = self.backgr(low, e);
                self.sg.signfi = self.backgr(low + 1, e);
            }
            4 => self.sg.signgi = self.backgr(low, e),
            5 => {
                self.sg.signti = self.backgr(low, e);
                self.sg.signgi = self.backgr(low + 1, e);
            }
            6 => {
                self.sg.signfi = self.backgr(low, e);
                self.sg.signgi = self.backgr(low + 1, e);
            }
            7 => {
                self.sg.signti = self.backgr(low, e);
                self.sg.signfi = self.backgr(low + 1, e);
                self.sg.signgi = self.backgr(low + 2, e);
            }
            _ => {}
        }
    }

    /// `SIGAA4`: Adler-Adler (ENDF/B-4 form).
    fn sigaa4(&mut self, e: f64) {
        let is = self.isect as usize;
        let esqrt = sqrt(e);
        let li = self.lvalue[is];
        self.sg.rhop = self.rhop1[is] * sqrt(e);
        self.sg.cosps = cos(self.sg.rhop);
        self.sg.sinps = sin(self.sg.rhop);
        self.aa_background(li, e);
        self.low += 3;
        let (cosps, sinps) = (self.sg.cosps, self.sg.sinps);
        for jr in self.low..=self.lhi {
            let er = self.b[x_enres(jr)];
            if er.abs() <= 0.0 {
                continue;
            }
            let det = er - e;
            let dwt = self.rt(2, jr);
            let den = det * det + dwt * dwt;
            self.sg.comfc1 = dwt / den;
            self.sg.comfc2 = det / den;
            let (c1, c2) = (self.sg.comfc1, self.sg.comfc2);
            let reser = |gr: f64, gi: f64| c1 * (gr * cosps + gi * sinps) + c2 * (gi * cosps - gr * sinps);
            self.sg.signti = self.sg.signti + reser(self.rt(3, jr), self.rt(4, jr));
            self.sg.signfi = self.sg.signfi + reser(self.rt(7, jr), self.rt(8, jr));
            self.sg.signgi = self.sg.signgi + reser(self.rt(11, jr), self.rt(12, jr));
        }
        self.sg.signti = esqrt * self.sg.signti + self.two * (self.one - cosps);
        self.sg.signfi = esqrt * self.sg.signfi;
        self.sg.signgi = esqrt * self.sg.signgi;
        self.sg.signni = self.sg.signti - (self.sg.signfi + self.sg.signgi);
    }

    /// `SIGAA5`: Adler-Adler.
    fn sigaa5(&mut self, e: f64) {
        let is = self.isect as usize;
        let esqrt = sqrt(e);
        let li = self.lvalue[is];
        self.sg.rhop = self.rhop1[is] * esqrt;
        self.sg.cosps = cos(self.sg.rhop);
        self.sg.sinps = sin(self.sg.rhop);
        let zero = self.zero;
        let (mut signt1, mut signt2, mut signt3, mut signt4) = (zero, zero, zero, zero);
        let (mut signf1, mut signf2, mut signg1, mut signg2) = (zero, zero, zero, zero);
        self.aa_background(li, e);
        self.low += 3;
        for jr in self.low..=self.lhi {
            let er = self.b[x_enres(jr)];
            if er.abs() <= 0.0 {
                continue;
            }
            let det = er - e;
            let dwt = self.rt(2, jr);
            let grt = self.rt(3, jr);
            let git = self.rt(4, jr);
            let den = det * det + dwt * dwt;
            let comfc1 = dwt / den;
            let comfc2 = det / den;
            signt1 = signt1 + comfc1 * grt;
            signt2 = signt2 + comfc1 * git;
            signt3 = signt3 + comfc2 * git;
            signt4 = signt4 + comfc2 * grt;
            signf1 = signf1 + comfc1 * self.rt(7, jr);
            signf2 = signf2 + comfc2 * self.rt(8, jr);
            signg1 = signg1 + comfc1 * self.rt(11, jr);
            signg2 = signg2 + comfc2 * self.rt(12, jr);
        }
        let (cosps, sinps) = (self.sg.cosps, self.sg.sinps);
        self.sg.signti = self.two * (self.one - cosps) + esqrt * (self.sg.signti + (signt1 + signt3) * cosps + (signt2 - signt4) * sinps);
        self.sg.signfi = esqrt * (self.sg.signfi + signf1 + signf2);
        self.sg.signgi = esqrt * (self.sg.signgi + signg1 + signg2);
        self.sg.signni = self.sg.signti - (self.sg.signfi + self.sg.signgi);
    }

    /// `SIGHRF`: hybrid R-function.
    fn sighrf(&mut self, e: f64) {
        let r0r = 0.0f64;
        let r0i = 0.0f64;
        let is = self.isect as usize;
        let gj = self.gjtab[is];
        let (sin2ps, sinps2) = self.bw_start(e);
        let lrx = self.lrxtab[is];
        let (pf, sf2) = (self.sg.pf, self.sg.sf2);
        let (half, one, two, zero) = (self.half, self.one, self.two, self.zero);
        let mut rr = pf * r0r;
        let mut ri = pf * r0i;
        let mut signgj = zero;
        let mut signfj = zero;
        for jr in self.low..=self.lhi {
            let er = self.b[x_enres(jr)];
            if er.abs() <= 0.0 {
                continue;
            }
            let gn = self.rt(2, jr);
            let gamn = pf * gn;
            let gamg = self.rt(3, jr);
            let gamf = self.rt(4, jr);
            let mut gamer = gamg;
            if lrx > 0 {
                let mut ll1 = 4;
                let mut ll2 = 8;
                for i in 1..=lrx as usize {
                    ll1 += 1;
                    ll2 += 1;
                    let lcom = self.rt(ll2, jr) as i32;
                    let rhoz2 = (e + self.excite[is][i]) * self.rhox2[is];
                    let pfc = self.facts3(lcom, rhoz2);
                    let gamc = pfc * self.rt(ll1, jr);
                    gamer = gamer + gamc;
                }
            }
            let gamer2 = half * gamer;
            let de = e - (er + gn * (self.b[x_shift2(jr)] - sf2));
            let den = de * de + gamer2 * gamer2;
            let comfac = gamn / den;
            rr = rr + comfac * de;
            ri = ri + comfac * gamer;
            let gamt = gamer + gamn + gamf;
            let gamt2 = half * gamt;
            let den = de * de + gamt2 * gamt2;
            let comfac = gamn / den;
            signgj = signgj + comfac * gamg;
            signfj = signfj + comfac * gamf;
        }
        let den2 = (one + ri) * (one + ri) + rr * rr;
        ri = two * (ri + ri * ri + rr * rr) / den2;
        rr = -two * rr / den2;
        let a = sinps2 + ri;
        let b = sin2ps + rr;
        self.sg.signni = self.sg.signni + gj * (a * a + b * b);
        self.sg.signgi = self.sg.signgi + gj * signgj;
        self.sg.signfi = self.sg.signfi + gj * signfj;
    }

    /// `SIGGRM`: general R-matrix (not implemented): stop.
    fn siggrm(&mut self) {
        let mut t = L::new();
        t.nl().nl().nl().s(" ERROR - General R-Matrix Formalism has NOT yet been Implemented").nl();
        t.s("         Execution Terminated").nl().nl().nl().nl();
        self.e.both(&t);
        self.e.enderror();
    }

    /// `SIGURS`: (not implemented): stop.
    fn sigurs(&mut self) {
        let mut t = L::new();
        t.nl().nl().nl().s(" ERROR - Unresolved Parameter Interpolation has not yet been imlemented.").nl();
        t.s("         Execution Terminated").nl();
        self.e.both(&t);
        self.e.enderror();
    }

    /// `SIGURP`: unresolved resonance region, average parameters.
    fn sigurp(&mut self, e: f64) {
        let is = self.isect as usize;
        let lnow = self.lvalue[is];
        let low = self.low;
        let lhi = self.lhi;
        let intx = self.rt(1, low) as i32;
        let gj = self.rt(2, low);
        let mut mux = self.rt(3, low) as i32;
        let mut mun = self.rt(4, low) as i32;
        let mut muf = self.rt(6, low) as i32;
        let amun = mun as f64;
        let lowp1 = low + 1;
        // DUMSET(2..6): DX, GXX, GNOX, GGX, GFX
        let mut dumset = [0.0f64; 7];
        let mut l = lowp1;
        let mut at = None;
        while l <= lhi {
            if e < self.b[x_enres(l)] {
                at = Some(20);
                break;
            }
            if e == self.b[x_enres(l)] {
                at = Some(30);
                break;
            }
            l += 1;
        }
        let mut go30 = false;
        match at {
            None => {
                l = lhi;
                go30 = true;
            }
            Some(30) => go30 = true,
            _ => {
                if l == lowp1 {
                    go30 = true;
                }
            }
        }
        if go30 {
            for i in 2..=6 {
                dumset[i] = self.rt(i as i32, l);
            }
        } else {
            self.terpup(e, &mut dumset, l, intx);
        }
        let (dx, gxx, gnox, ggx, gfx) = (dumset[2], dumset[3], dumset[4], dumset[5], dumset[6]);
        let e2 = sqrt(e);
        self.sg.rho2 = e * self.rhox2[is];
        let rhoc = e2 * self.rhop1[is];
        let (vl, ps) = self.unfac(lnow, self.sg.rho2, rhoc, amun);
        self.sg.ps = ps;
        let gnx = gnox * vl * e2;
        let (rn, rc, rf, rx) = gnrl3(gnx, ggx, gfx, gxx, &mut mun, &mut muf, &mut mux);
        let temp = self.pi2 * gj * gnx / dx;
        let sps = sin(ps);
        self.sg.signni = (rn * gnx - self.two * (sps * sps)) * temp;
        self.sg.signgi = rc * ggx * temp;
        self.sg.signfi = rf * gfx * temp;
        self.sg.signxi = rx * gxx * temp;
        let mut add = true;
        if self.isect != 1 && self.mode[is - 1] == self.mode[is] && self.lvalue[is - 1] == self.lvalue[is] {
            add = false;
        }
        if add {
            let fl = (lnow as f32) as f64;
            self.sg.signni = self.sg.signni + (self.eight * fl + self.four) * (sps * sps);
        }
    }

    /// `TERPUP`: interpolate the unresolved parameters (DUMSET(2..6)).
    fn terpup(&mut self, e: f64, dumset: &mut [f64; 7], l: i32, intx: i32) {
        let one = self.one;
        if intx < 1 || intx > 5 {
            let mut t = L::new();
            t.nl().nl().nl().s(" ERROR - Interpolating Unresolved Parameters.").nl();
            t.s("         Illegal Interpolation Code =").i(intx, 5).s(" (MUST be 1 to 5).").nl();
            t.s("         Correct Evaluated Data and Re-Run Program.").nl();
            t.s("         Execution Terminated.").nl().nl().nl().nl();
            self.e.both(&t);
            self.e.enderror();
        }
        let lm1 = l - 1;
        let e1 = self.b[x_enres(lm1)];
        let e2 = self.b[x_enres(l)];
        let de12 = e2 - e1;
        if de12 == 0.0 {
            let mut f = [[b' '; 11]; 2];
            out9(e1, &mut f[0]);
            out9(e2, &mut f[1]);
            let mut t = L::new();
            t.nl().nl().nl().s(" ERROR - Interpolating Unresolved Parameters.").nl();
            t.s("         Illegal Interpolation Over ZERO Length Interval.").nl();
            t.s("         E1,E2=").b(&f[0]).x(1).b(&f[1]).nl();
            t.s("         Correct Evaluated Data and Re-Run Program.").nl();
            t.s("         Execution Terminated.").nl().nl().nl().nl();
            self.e.both(&t);
            self.e.enderror();
        }
        let bad_log = |s: &mut Recent| -> ! {
            let mut t = L::new();
            t.nl().nl().nl().s(" ERROR - Interpolating Unresolved Parameters.").nl();
            t.s("         Illegal Log Energy Interpolation Using Negative Energy.").nl();
            t.s("         Interpolation Code=");
            s.e.both(&t);
            super::super::endfio::fatal("Fortran runtime error: Expected INTEGER for item 1 in formatted transfer, got CHARACTER");
        };
        let lin = |s: &Recent, d: &mut [f64; 7], wt1: f64, wt2: f64| {
            for i in 2..=6 {
                d[i as usize] = wt1 * s.rt(i, lm1) + wt2 * s.rt(i, l);
            }
        };
        match intx {
            1 => {
                for i in 2..=6 {
                    dumset[i as usize] = self.rt(i, lm1);
                }
            }
            2 => {
                let wt2 = (e - e1) / de12;
                let wt1 = one - wt2;
                lin(self, dumset, wt1, wt2);
            }
            3 => {
                if e1 <= 0.0 || e2 <= 0.0 || e <= 0.0 {
                    bad_log(self);
                }
                let wt2 = log(e / e1) / log(e2 / e1);
                let wt1 = one - wt2;
                lin(self, dumset, wt1, wt2);
            }
            4 | 5 => {
                if intx == 5 && (e1 <= 0.0 || e2 <= 0.0 || e <= 0.0) {
                    bad_log(self);
                }
                let wt2 = if intx == 4 { (e - e1) / de12 } else { log(e / e1) / log(e2 / e1) };
                let wt1 = one - wt2;
                for i in 2..=6 {
                    let (a, b) = (self.rt(i, lm1), self.rt(i, l));
                    if a > 0.0 && b > 0.0 {
                        dumset[i as usize] = exp(wt1 * log(a) + wt2 * log(b));
                        continue;
                    }
                    if a == b {
                        dumset[i as usize] = a;
                        continue;
                    }
                    // GO TO 120 / 150: linear for this and all the others
                    lin(self, dumset, wt1, wt2);
                    return;
                }
            }
            _ => {}
        }
    }

    /// `UNFAC`: (VL, PS) for the unresolved region (L = 0, 1, 2).
    fn unfac(&self, l: i32, rho2: f64, rhoc: f64, amun: f64) -> (f64, f64) {
        let dnine = 9.0f64;
        let (one, three) = (self.one, self.three);
        match l + 1 {
            1 => (amun, rhoc),
            2 => (amun * rho2 / (one + rho2), rhoc - atan(rhoc)),
            3 => {
                let rho4 = rho2 * rho2;
                (amun * rho4 / (dnine + three * rho2 + rho4), rhoc - atan(three * rhoc / (three - rhoc * rhoc)))
            }
            // a computed GO TO out of range falls through to statement 10
            _ => (amun, rhoc),
        }
    }

    /// `FACTS2`: shift (SF2) and penetration (PF) factors.
    pub(crate) fn facts2(&self, l: i32, rho2: f64) -> (f64, f64) {
        let (half, one, three, zero) = (self.half, self.one, self.three, self.zero);
        let dnine = 9.0f64;
        let ca = 1.5f64;
        let cb = 2.25e2f64;
        let c3 = 4.5e1f64;
        let c4 = 6.0f64;
        let c5 = 3.375e2f64;
        let c6 = 3.0f64;
        let c7 = 1.1025e4f64;
        let c8 = 1.575e3f64;
        let c9 = 1.35e2f64;
        let c10 = 1.0e1f64;
        let c11 = 2.2050e4f64;
        let c12 = 2.3625e3f64;
        let c13 = 1.35e2f64;
        let c14 = 5.0f64;
        let c15 = 8.93025e5f64;
        let c16 = 9.9225e4f64;
        let c17 = 6.3e3f64;
        let c18 = 3.15e2f64;
        let c19 = 1.5e1f64;
        let c20 = 2.2325625e6f64;
        let c21 = 1.9845e5f64;
        let c22 = 9.45e3f64;
        let c23 = 3.15e2f64;
        let c24 = 7.5f64;
        if !(rho2 > zero) {
            return (zero, zero);
        }
        let rho = sqrt(rho2);
        if l > 5 {
            let rho4 = rho2 * rho2;
            let rho6 = rho4 * rho2;
            let rho8 = rho4 * rho4;
            let rho10 = rho4 * rho6;
            let mut den = c15 + c16 * rho2 + c17 * rho4 + c18 * rho6 + c19 * rho8 + rho10;
            let mut pf = rho10 * rho / den;
            let mut sf = -2.0 * (c20 + c21 * rho2 + c22 * rho4 + c23 * rho6 + c24 * rho8) / den;
            for ll in 6..=l {
                let fll = ll as f64;
                let par = fll - sf;
                den = par * par + pf * pf;
                pf = rho2 * pf / den;
                sf = rho2 * par / den - fll;
            }
            return (sf / 2.0, pf);
        }
        match l + 1 {
            1 => (zero, rho),
            2 => {
                let den = one + rho2;
                (-half / den, rho2 * rho / den)
            }
            3 => {
                let rho4 = rho2 * rho2;
                let den = three * rho2 + rho4 + dnine;
                (-(dnine + ca * rho2) / den, rho4 * rho / den)
            }
            4 => {
                let rho4 = rho2 * rho2;
                let rho6 = rho4 * rho2;
                let den = cb + c3 * rho2 + c4 * rho4 + rho6;
                (-(c5 + c3 * rho2 + c6 * rho4) / den, rho6 * rho / den)
            }
            5 => {
                let rho4 = rho2 * rho2;
                let rho6 = rho4 * rho2;
                let rho8 = rho4 * rho4;
                let den = c7 + c8 * rho2 + c9 * rho4 + c10 * rho6 + rho8;
                (-(c11 + c12 * rho2 + c13 * rho4 + c14 * rho6) / den, rho8 * rho / den)
            }
            6 => {
                let rho4 = rho2 * rho2;
                let rho6 = rho4 * rho2;
                let rho8 = rho4 * rho4;
                let rho10 = rho4 * rho6;
                let den = c15 + c16 * rho2 + c17 * rho4 + c18 * rho6 + c19 * rho8 + rho10;
                (-(c20 + c21 * rho2 + c22 * rho4 + c23 * rho6 + c24 * rho8) / den, rho10 * rho / den)
            }
            // L < 0: a computed GO TO out of range falls through to 20
            _ => (zero, rho),
        }
    }

    /// `FACTS3`: penetration factor (PF).
    pub(crate) fn facts3(&self, l: i32, rho2: f64) -> f64 {
        let (one, three, zero) = (self.one, self.three, self.zero);
        let dnine = 9.0f64;
        let cb = 2.25e2f64;
        let c3 = 4.5e1f64;
        let c4 = 6.0f64;
        let c7 = 1.1025e4f64;
        let c8 = 1.575e3f64;
        let c9 = 1.35e2f64;
        let c10 = 1.0e1f64;
        let c15 = 8.93025e5f64;
        let c16 = 9.9225e4f64;
        let c17 = 6.3e3f64;
        let c18 = 3.15e2f64;
        let c19 = 1.5e1f64;
        let c20 = 2.2325625e6f64;
        let c21 = 1.9845e5f64;
        let c22 = 9.45e3f64;
        let c23 = 3.15e2f64;
        let c24 = 7.5f64;
        if !(rho2 > zero) {
            return zero;
        }
        let rho = sqrt(rho2);
        if l > 5 {
            let rho4 = rho2 * rho2;
            let rho6 = rho4 * rho2;
            let rho8 = rho4 * rho4;
            let rho10 = rho4 * rho6;
            let mut den = c15 + c16 * rho2 + c17 * rho4 + c18 * rho6 + c19 * rho8 + rho10;
            let mut pf = rho10 * rho / den;
            let mut sf = -200.0 * (c20 + c21 * rho2 + c22 * rho4 + c23 * rho6 + c24 * rho8) / den;
            for ll in 6..=l {
                let fll = ll as f64;
                let par = fll - sf;
                den = par * par + pf * pf;
                pf = rho2 * pf / den;
                sf = rho2 * par / den - fll;
            }
            return pf;
        }
        match l + 1 {
            1 => rho,
            2 => rho2 * rho / (one + rho2),
            3 => {
                let rho4 = rho2 * rho2;
                rho4 * rho / (three * rho2 + rho4 + dnine)
            }
            4 => {
                let rho4 = rho2 * rho2;
                let rho6 = rho4 * rho2;
                rho6 * rho / (cb + c3 * rho2 + c4 * rho4 + rho6)
            }
            5 => {
                let rho4 = rho2 * rho2;
                let rho6 = rho4 * rho2;
                let rho8 = rho4 * rho4;
                rho8 * rho / (c7 + c8 * rho2 + c9 * rho4 + c10 * rho6 + rho8)
            }
            6 => {
                let rho4 = rho2 * rho2;
                let rho6 = rho4 * rho2;
                let rho8 = rho4 * rho4;
                let rho10 = rho4 * rho6;
                rho10 * rho / (c15 + c16 * rho2 + c17 * rho4 + c18 * rho6 + c19 * rho8 + rho10)
            }
            _ => rho,
        }
    }

    /// `FACPHI`: hard sphere phase shift.
    pub(crate) fn facphi(&self, l: i32, rhop: f64) -> f64 {
        let three = self.three;
        let ca = 1.5e1f64;
        let cb = 6.0f64;
        let c3 = 1.05e2f64;
        let c4 = 1.0e1f64;
        let c5 = 4.5e1f64;
        let c6 = 9.45e2f64;
        let c7 = 4.2e2f64;
        let c15 = 8.93025e5f64;
        let c16 = 9.9225e4f64;
        let c17 = 6.3e3f64;
        let c18 = 3.15e2f64;
        let c19 = 1.5e1f64;
        let c20 = 2.2325625e6f64;
        let c21 = 1.9845e5f64;
        let c22 = 9.45e3f64;
        let c23 = 3.15e2f64;
        let c24 = 7.5f64;
        if l > 5 {
            let mut rhop2 = rhop * rhop;
            let rhop4 = rhop2 * rhop2;
            let rhop6 = rhop4 * rhop2;
            let rhop8 = rhop4 * rhop4;
            let rhop10 = rhop4 * rhop6;
            let mut den = c15 + c16 * rhop2 + c17 * rhop4 + c18 * rhop6 + c19 * rhop8 + rhop10;
            let mut pfx = rhop10 * rhop / den;
            let mut sf = -2.0 * (c20 + c21 * rhop2 + c22 * rhop4 + c23 * rhop6 + c24 * rhop8) / den;
            rhop2 = rhop * rhop;
            let ratio = (c6 - (c3 - rhop2) * rhop2) / (c6 - (c7 - ca * rhop2) * rhop2);
            let mut ps = rhop - atan(ratio * rhop);
            for ll in 6..=l {
                let fll = ll as f64;
                let par = fll - sf;
                ps = ps - atan(pfx / par);
                den = par * par + pfx * pfx;
                pfx = rhop2 * pfx / den;
                sf = rhop2 * par / den - fll;
            }
            return ps;
        }
        let ratio = match l + 1 {
            1 => return rhop,
            2 => return rhop - atan(rhop),
            3 => three / (three - rhop * rhop),
            4 => {
                let rhop2 = rhop * rhop;
                (ca - rhop2) / (ca - cb * rhop2)
            }
            5 => {
                let rhop2 = rhop * rhop;
                (c3 - c4 * rhop2) / (c3 - (c5 - rhop2) * rhop2)
            }
            6 => {
                let rhop2 = rhop * rhop;
                (c6 - (c3 - rhop2) * rhop2) / (c6 - (c7 - ca * rhop2) * rhop2)
            }
            _ => return rhop,
        };
        rhop - atan(ratio * rhop)
    }

    /// `SUBINT`: the energies between two nodes.
    pub(crate) fn subint(&mut self) {
        let dnode = 1.1f64;
        let nstep = 4i32;
        let nt = NTIMES as i32;
        let times = |i: i32| TIMES[i as usize];
        let (enodm, enodp, widm, widp) = (self.enodm, self.enodp, self.widm, self.widp);
        self.nsub = 1;
        let mut v = enodm;
        incore10(&mut v);
        self.esub[1] = v;
        let push = |s: &mut Recent, mut en: f64| {
            incore10(&mut en);
            if en > s.esub[s.nsub as usize] {
                s.nsub += 1;
                s.esub[s.nsub as usize] = en;
            }
        };
        'done: {
            if widm > 0.0 {
                // 70
                if !(widp > 0.0) {
                    let mut ip = 1;
                    while ip <= nt {
                        let ep = enodm + times(ip) * widm;
                        if ep >= enodp {
                            break 'done;
                        }
                        push(self, ep);
                        ip += nstep;
                    }
                    break 'done;
                }
                // 80
                let mut ip = 1;
                let mut ep = enodm + widm * times(ip);
                let mut im = nt;
                let mut em = 0.0;
                let mut found = false;
                while im >= 0 {
                    em = enodp - widp * times(im);
                    if em > enodm {
                        found = true;
                        break;
                    }
                    im -= nstep;
                }
                if !found {
                    break 'done;
                }
                loop {
                    // 90
                    let en;
                    if ep < em {
                        // 100
                        en = ep;
                        ip += nstep;
                        if ip <= nt {
                            ep = enodm + widm * times(ip);
                        } else {
                            ep = enodp + enodp;
                        }
                    } else if em < ep {
                        // 110
                        en = em;
                        im -= nstep;
                        if im <= 0 {
                            break 'done;
                        }
                        em = enodp - widp * times(im);
                    } else {
                        im -= nstep;
                        if im <= 0 {
                            break 'done;
                        }
                        em = enodp - widp * times(im);
                        en = ep;
                        ip += nstep;
                        if ip <= nt {
                            ep = enodm + widm * times(ip);
                        } else {
                            ep = enodp + enodp;
                        }
                    }
                    push(self, en);
                }
            }
            if !(widp > 0.0) {
                // 50
                if enodp > 1.0e-1 {
                    break 'done;
                }
                let mut ep = enodm * dnode;
                while !(ep >= enodp) {
                    push(self, ep);
                    ep = ep * dnode;
                }
                break 'done;
            }
            let mut ep = enodm * dnode;
            let mut im = nt;
            let mut em = 0.0;
            let mut found = false;
            while im >= 0 {
                em = enodp - widp * times(im);
                if em > enodm {
                    found = true;
                    break;
                }
                im -= nstep;
            }
            if !found {
                break 'done;
            }
            loop {
                // 10
                let en;
                if ep < em {
                    // 20
                    en = ep;
                    ep = ep * dnode;
                } else if em < ep {
                    // 30
                    en = em;
                    im -= nstep;
                    if im < 0 {
                        break 'done;
                    }
                    em = enodp - widp * times(im);
                } else {
                    im -= nstep;
                    if im < 0 {
                        break 'done;
                    }
                    em = enodp - widp * times(im);
                    en = ep;
                    ep = ep * dnode;
                }
                push(self, en);
            }
        }
        // 130
        if enodp > self.esub[self.nsub as usize] {
            self.nsub += 1;
            let mut v = enodp;
            incore10(&mut v);
            self.esub[self.nsub as usize] = v;
        }
    }

    /// `NOODLE`: add a node (energy with a width) to the ordered table.
    pub(crate) fn noodle(&mut self, eres: f64, wid: f64, elow: f64, ehigh: f64) {
        if eres < elow || eres > ehigh {
            return;
        }
        let maxres = MAXRES as i32;
        let mut go40 = self.nodes <= 0;
        if !go40 {
            let mut i = 1;
            let mut ins = 0;
            while i <= self.nodes {
                let en = self.b[x_enode(i)];
                if eres < en {
                    ins = i;
                    break;
                }
                if !(eres > en) {
                    self.b[x_widnod(i)] += wid;
                    return;
                }
                i += 1;
            }
            if ins == 0 {
                go40 = true;
            } else {
                // 20
                let mut nn = self.nodes + 1;
                if nn + self.sg.addnod > self.nednod {
                    self.nednod = nn + self.sg.addnod;
                }
                if nn > maxres {
                    self.noodle_full(eres, wid);
                    return;
                }
                for _j in ins..=self.nodes {
                    self.b[x_enode(nn)] = self.b[x_enode(nn - 1)];
                    self.b[x_widnod(nn)] = self.b[x_widnod(nn - 1)];
                    nn -= 1;
                }
                self.b[x_enode(ins)] = eres;
                self.b[x_widnod(ins)] = wid;
                self.nodes += 1;
                return;
            }
        }
        if go40 {
            self.nodes += 1;
            if self.nodes + self.sg.addnod > self.nednod {
                self.nednod = self.nodes + self.sg.addnod;
            }
            if self.nodes > maxres {
                self.noodle_full(eres, wid);
                return;
            }
            self.b[x_enode(self.nodes)] = eres;
            self.b[x_widnod(self.nodes)] = wid;
        }
    }

    fn noodle_full(&mut self, eres: f64, wid: f64) {
        if self.imedit != 2 {
            let mut t = L::new();
            t.nl().nl().nl().s(" ERROR - More than").i(MAXRES as i32, 5).s(" Nodes").nl();
            t.s("         Re-Run Program in Edit Mode to Determine Memory Requirements").nl();
            t.s("         Execution Terminated").nl().nl().nl().nl();
            self.e.both(&t);
            self.e.enderror();
        }
        self.sg.addnod += MAXRES as i32;
        self.nodes = 1;
        self.b[x_enode(self.nodes)] = eres;
        self.b[x_widnod(self.nodes)] = wid;
    }
}

/// `FROBNS3` (with `COFACT3`): the 3x3 Frobenius-Schur inversion of
/// (1 + R) + iS. Returns (RI, SI).
fn frobns3(am1: &[[f64; 4]; 4], b: &[[f64; 4]; 4], one: f64, zero: f64) -> ([[f64; 4]; 4], [[f64; 4]; 4]) {
    let mut a = [[0.0f64; 4]; 4];
    for i in 1..=3 {
        for j in 1..=3 {
            a[i][j] = am1[i][j];
        }
        a[i][i] = a[i][i] + one;
    }
    let ai = cofact3(&a);
    let mut aib = [[0.0f64; 4]; 4];
    for i in 1..=3 {
        for j in 1..=3 {
            let mut sum = zero;
            for k in 1..=3 {
                sum = sum + ai[i][k] * b[k][j];
            }
            aib[i][j] = sum;
        }
    }
    let mut c = [[0.0f64; 4]; 4];
    let mut c2 = [[0.0f64; 4]; 4];
    for i in 1..=3 {
        for j in 1..=3 {
            let mut sum = zero;
            for k in 1..=3 {
                sum = sum + b[i][k] * aib[k][j];
            }
            c[i][j] = a[i][j] + sum;
            c2[i][j] = am1[i][j] + sum;
        }
    }
    let c3 = cofact3(&c);
    let mut cm1 = [[0.0f64; 4]; 4];
    for i in 1..=3 {
        for j in 1..=3 {
            let mut sum = zero;
            for k in 1..=3 {
                sum = sum + c3[i][k] * c2[k][j];
            }
            c[i][j] = -sum;
            cm1[i][j] = -sum;
        }
        c[i][i] = c[i][i] + one;
    }
    let mut d = [[0.0f64; 4]; 4];
    for i in 1..=3 {
        for j in 1..=3 {
            let mut sum = zero;
            for k in 1..=3 {
                sum = sum + aib[i][k] * c[k][j];
            }
            d[i][j] = -sum;
        }
    }
    (cm1, d)
}

fn cofact3(a: &[[f64; 4]; 4]) -> [[f64; 4]; 4] {
    let mut ai = [[0.0f64; 4]; 4];
    let det1 = a[2][2] * a[3][3] - a[2][3] * a[3][2];
    let det2 = a[2][3] * a[3][1] - a[2][1] * a[3][3];
    let det3 = a[2][1] * a[3][2] - a[2][2] * a[3][1];
    let det = a[1][1] * det1 + a[1][2] * det2 + a[1][3] * det3;
    ai[1][1] = det1 / det;
    ai[2][1] = det2 / det;
    ai[3][1] = det3 / det;
    ai[1][2] = ai[2][1];
    ai[2][2] = (a[1][1] * a[3][3] - a[3][1] * a[1][3]) / det;
    ai[3][2] = (a[1][2] * a[3][1] - a[1][1] * a[3][2]) / det;
    ai[1][3] = ai[3][1];
    ai[2][3] = ai[3][2];
    ai[3][3] = (a[1][1] * a[2][2] - a[1][2] * a[2][1]) / det;
    ai
}

const XX: [[f64; 10]; 5] = {
    let cols: [[f64; 5]; 10] = [
        [3.0013465e-03, 1.3219203e-02, 1.0004488e-03, 1.3219203e-02, 1.0e+0],
        [7.8592886e-02, 7.2349624e-02, 2.6197629e-02, 7.2349624e-02, 0.0],
        [4.3282415e-01, 1.9089473e-01, 1.4427472e-01, 1.9089473e-01, 0.0],
        [1.3345267e+00, 3.9528842e-01, 4.4484223e-01, 3.9528842e-01, 0.0],
        [3.0481846e+00, 7.4083443e-01, 1.0160615e+00, 7.4083443e-01, 0.0],
        [5.8263198e+00, 1.3498293e+00, 1.9421066e+00, 1.3498293e+00, 0.0],
        [9.9452656e+00, 2.5297983e+00, 3.3150885e+00, 2.5297983e+00, 0.0],
        [1.5782128e+01, 5.2384894e+00, 5.2607092e+00, 5.2384894e+00, 0.0],
        [2.3996824e+01, 1.3821772e+01, 7.9989414e+00, 1.3821772e+01, 0.0],
        [3.6216208e+01, 7.5647525e+01, 1.2072069e+01, 7.5647525e+01, 0.0],
    ];
    let mut t = [[0.0f64; 10]; 5];
    let mut j = 0;
    while j < 10 {
        let mut m = 0;
        while m < 5 {
            t[m][j] = cols[j][m];
            m += 1;
        }
        j += 1;
    }
    t
};

const WW: [[f64; 10]; 5] = {
    let cols: [[f64; 5]; 10] = [
        [1.1120413e-01, 3.3773418e-02, 3.3376214e-04, 1.7623788e-03, 1.0e+0],
        [2.3546798e-01, 7.9932171e-02, 1.8506108e-02, 2.1517749e-02, 0.0],
        [2.8440987e-01, 1.2835937e-01, 1.2309946e-01, 8.0979849e-02, 0.0],
        [2.2419127e-01, 1.7652616e-01, 2.9918923e-01, 1.8797998e-01, 0.0],
        [1.0967668e-01, 2.1347043e-01, 3.3431475e-01, 3.0156335e-01, 0.0],
        [3.0493789e-02, 2.1154965e-01, 1.7766657e-01, 2.9616091e-01, 0.0],
        [4.2930874e-03, 1.3365186e-01, 4.2695894e-02, 1.0775649e-01, 0.0],
        [2.5827047e-04, 2.2630659e-02, 4.0760575e-03, 2.5171914e-03, 0.0],
        [4.9031965e-06, 1.6313638e-05, 1.1766115e-04, 8.9630388e-10, 0.0],
        [1.4079206e-08, 0.0000000e+00, 5.0989546e-07, 0.0000000e+00, 0.0],
    ];
    let mut t = [[0.0f64; 10]; 5];
    let mut j = 0;
    while j < 10 {
        let mut m = 0;
        while m < 5 {
            t[m][j] = cols[j][m];
            m += 1;
        }
        j += 1;
    }
    t
};

/// `GNRL3`: the unresolved fluctuation integrals. MUN, MUF, MUX may be
/// changed to 5 (as the Fortran changes its arguments).
fn gnrl3(gnx: f64, ggx: f64, gfx: f64, gxx: f64, mun: &mut i32, muf: &mut i32, mux: &mut i32) -> (f64, f64, f64, f64) {
    let (mut rn, mut rc, mut rf, mut rx) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    if gnx <= 0.0 || ggx <= 0.0 {
        return (rn, rc, rf, rx);
    }
    if *mun < 1 || *mun > 4 {
        *mun = 5;
    }
    let xx = |m: i32, j: usize| XX[(m - 1) as usize][j];
    let ww = |m: i32, j: usize| WW[(m - 1) as usize][j];
    if gfx < 0.0 {
        return (rn, rc, rf, rx);
    }
    if !(gfx > 0.0) {
        if !(gxx > 0.0) {
            for j in 0..10 {
                let xj = xx(*mun, j);
                let factor = ww(*mun, j) * xj / (gnx * xj + ggx);
                rn = rn + xj * factor;
                rc = rc + factor;
            }
            return (rn, rc, rf, rx);
        }
        if *mux < 1 || *mux > 4 {
            *mux = 5;
        }
        for j in 0..10 {
            let xj = xx(*mun, j);
            let wjxj = ww(*mun, j) * xj;
            let effj = gnx * xj + ggx;
            for k in 0..10 {
                let xk = xx(*mux, k);
                let factor = ww(*mux, k) * wjxj / (effj + gxx * xk);
                rn = rn + xj * factor;
                rx = rx + xk * factor;
                rc = rc + factor;
            }
        }
        return (rn, rc, rf, rx);
    }
    if *muf < 1 || *muf > 4 {
        *muf = 5;
    }
    if !(gxx > 0.0) {
        for j in 0..10 {
            let xj = xx(*mun, j);
            let wjxj = ww(*mun, j) * xj;
            let effj = gnx * xj + ggx;
            for k in 0..10 {
                let xk = xx(*muf, k);
                let factor = ww(*muf, k) * wjxj / (effj + gfx * xk);
                rn = rn + xj * factor;
                rc = rc + factor;
                rf = rf + xk * factor;
            }
        }
        return (rn, rc, rf, rx);
    }
    if *mux < 1 || *mux > 4 {
        *mux = 5;
    }
    for j in 0..10 {
        let xj = xx(*mun, j);
        let wjxj = ww(*mun, j) * xj;
        let effj = gnx * xj + ggx;
        for k in 0..10 {
            let xk = xx(*muf, k);
            let wkwjxj = ww(*muf, k) * wjxj;
            let effjk = effj + gfx * xk;
            for i in 0..10 {
                let xl = xx(*mux, i);
                let factor = ww(*mux, i) * wkwjxj / (effjk + gxx * xl);
                rn = rn + xj * factor;
                rx = rx + xl * factor;
                rc = rc + factor;
                rf = rf + xk * factor;
            }
        }
    }
    (rn, rc, rf, rx)
}

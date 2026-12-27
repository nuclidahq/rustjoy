//! RECENT `SIGMA` and the formalisms, on a copy of the parameters (`Sx`), so
//! that worker threads can compute cross sections ahead of the main program.
//! The arithmetic is the Fortran's, statement by statement; only the layout
//! of the parameters in memory differs (one row per resonance).

use super::MAXNREACT;
use crate::fmath::{atan, cos, exp, log, sin, sqrt};
use crate::simd2::F2;

const ZERO: f64 = 0.0;
const HALF: f64 = 0.5;
const ONE: f64 = 1.0;
const TWO: f64 = 2.0;
const THREE: f64 = 3.0;
const FOUR: f64 = 4.0;
const EIGHT: f64 = 8.0;

/// A run-time error of SIGMA (printed and stopped by the main program).
#[derive(Debug, Clone, Copy)]
pub(crate) enum SigErr {
    IllegalMode,
    Grm,
    Urs,
    RhoCode(i32),
    RhoZero(f64, f64),
    RhoLog,
    UpCode(i32),
    UpZero(f64, f64),
    UpLog,
    /// an R-Matrix Limited section: computed by the main program only
    Rml,
}

/// One resonance: RESTAB(1..12), ENRES, SHIFT2, RESJTAB.
#[derive(Clone, Copy, Default)]
pub(crate) struct Res {
    pub(crate) t: [f64; 13],
    pub(crate) enres: f64,
    pub(crate) shift2: f64,
    pub(crate) resj: f64,
}

/// The resonances of one Reich-Moore section without fission widths, in
/// the groups of equal J that SIGRM1 sums (resonances at E = 0, which it
/// skips, left out), one array per value.
#[derive(Default)]
pub(crate) struct RmPack {
    /// (GJ, first, end) of each group, into er/r3/r4
    groups: Vec<(f64, usize, usize)>,
    er: Vec<f64>,
    r3: Vec<f64>,
    r4: Vec<f64>,
}

/// The resonances of one Reich-Moore section with fission widths, in the
/// groups of equal J that SIGRM1 sums (as `RmPack`). The products of two
/// fission widths do not depend on the energy: they are made once.
#[derive(Default)]
pub(crate) struct RmFisPack {
    /// (GJ, first, end) of each group
    groups: Vec<(f64, usize, usize)>,
    er: Vec<f64>,
    r3: Vec<f64>,
    r4: Vec<f64>,
    /// the fission widths of channels A and B
    fa: Vec<f64>,
    fb: Vec<f64>,
    /// GAMFA = fa*fa
    faa: Vec<f64>,
    /// (GAMFAB, GAMFB) = (fa*fb, fb*fb)
    fab: Vec<[f64; 2]>,
}

impl RmFisPack {
    pub(crate) fn build(res: &[Res], low: i32, lhi: i32) -> RmFisPack {
        let mut p = RmFisPack::default();
        let mut l = low;
        while l <= lhi {
            let gj = res[l as usize].t[2];
            let ajnow = res[l as usize].resj;
            let first = p.er.len();
            let mut jr = l;
            while jr <= lhi {
                let r = &res[jr as usize];
                if (ajnow - r.resj).abs() > 0.01 {
                    break;
                }
                if !(r.enres.abs() <= 0.0) {
                    let (fa, fb) = (r.t[5], r.t[6]);
                    p.er.push(r.enres);
                    p.r3.push(r.t[3]);
                    p.r4.push(r.t[4]);
                    p.fa.push(fa);
                    p.fb.push(fb);
                    p.faa.push(fa * fa);
                    p.fab.push([fa * fb, fb * fb]);
                }
                jr += 1;
            }
            p.groups.push((gj, first, p.er.len()));
            l = jr;
        }
        p
    }

    /// The R and S matrix sums (the upper triangles) of the resonances
    /// a..b at energy e. The terms are the ones of the Fortran loop, added
    /// in the same order; two resonances at a time.
    #[inline]
    fn sums(&self, a: usize, b: usize, pf: f64, e: f64) -> ([[f64; 4]; 4], [[f64; 4]; 4]) {
        let n = b - a;
        let (er, r3, r4) = (&self.er[a..b], &self.r3[a..b], &self.r4[a..b]);
        let (fa, fb, faa, fab) = (&self.fa[a..b], &self.fb[a..b], &self.faa[a..b], &self.fab[a..b]);
        let zero = F2::splat(ZERO);
        // (11, 12), (13, 22), (23, 33)
        let mut r = [zero; 3];
        let mut s = [zero; 3];
        let (vpf, ve) = (F2::splat(pf), F2::splat(e));
        let mut k = 0;
        while k < n {
            // an odd last resonance is in both lanes, and added once
            let two = k + 1 < n;
            let get = |v: &[f64]| if two { F2::at(v, k) } else { F2::splat(v[k]) };
            let gamn = vpf * get(r3);
            let gamn2 = gamn.sqrt();
            let gamng2 = get(r4);
            let de = get(er) - ve;
            let den = de * de + gamng2 * gamng2;
            let de2 = de / den;
            let gamng4 = gamng2 / den;
            let gamnfa = gamn2 * get(fa);
            let gamnfb = gamn2 * get(fb);
            let gamfa = get(faa);
            let t = [gamn.lo(gamnfa), gamnfb.lo(gamfa), F2::load(&fab[k])];
            let (g, d) = (gamng4.lo(gamng4), de2.lo(de2));
            for i in 0..3 {
                r[i] = r[i] + g * t[i];
                s[i] = s[i] + d * t[i];
            }
            if two {
                let t = [gamn.hi(gamnfa), gamnfb.hi(gamfa), F2::load(&fab[k + 1])];
                let (g, d) = (gamng4.hi(gamng4), de2.hi(de2));
                for i in 0..3 {
                    r[i] = r[i] + g * t[i];
                    s[i] = s[i] + d * t[i];
                }
            }
            k += 2;
        }
        let full = |v: [F2; 3]| {
            let ([a11, a12], [a13, a22], [a23, a33]) = (v[0].get(), v[1].get(), v[2].get());
            [[ZERO; 4], [ZERO, a11, a12, a13], [ZERO, a12, a22, a23], [ZERO, a13, a23, a33]]
        };
        (full(r), full(s))
    }
}

impl RmPack {
    pub(crate) fn build(res: &[Res], low: i32, lhi: i32) -> RmPack {
        let mut p = RmPack::default();
        let mut l = low;
        while l <= lhi {
            let gj = res[l as usize].t[2];
            let ajnow = res[l as usize].resj;
            let first = p.er.len();
            let mut jr = l;
            while jr <= lhi {
                let r = &res[jr as usize];
                if (ajnow - r.resj).abs() > 0.01 {
                    break;
                }
                if !(r.enres.abs() <= 0.0) {
                    p.er.push(r.enres);
                    p.r3.push(r.t[3]);
                    p.r4.push(r.t[4]);
                }
                jr += 1;
            }
            p.groups.push((gj, first, p.er.len()));
            l = jr;
        }
        p
    }
}

/// The parameters SIGMA uses and the state it keeps (COMMON/PARAMS/, LOW,
/// LHI, ISECT, the energy dependent radii).
#[derive(Clone, Default)]
pub(crate) struct Sx {
    pub(crate) pi2: f64,
    pub(crate) nreact: i32,
    pub(crate) nsect: i32,
    pub(crate) mode: Vec<i32>,
    pub(crate) nlow: Vec<i32>,
    pub(crate) nhigh: Vec<i32>,
    pub(crate) lvalue: Vec<i32>,
    pub(crate) rhox2: Vec<f64>,
    pub(crate) rhop1: Vec<f64>,
    pub(crate) beta: Vec<f64>,
    pub(crate) potl: Vec<f64>,
    pub(crate) addl: Vec<f64>,
    pub(crate) lrxtab: Vec<i32>,
    pub(crate) qvalue: Vec<f64>,
    pub(crate) lfwl: Vec<i32>,
    pub(crate) gjtab: Vec<f64>,
    pub(crate) excite: Vec<[f64; 5]>,
    pub(crate) naptab: Vec<i32>,
    pub(crate) nrho: Vec<i32>,
    pub(crate) numrho: i32,
    pub(crate) inxrho: Vec<[i32; 5]>,
    pub(crate) erhotb: Vec<f64>,
    pub(crate) rhotab: Vec<f64>,
    pub(crate) nbtrho: Vec<i32>,
    pub(crate) intrho: Vec<i32>,
    pub(crate) res: Vec<Res>,
    /// per section: the (L, J) groups of the Reich-Moore loop, packed
    pub(crate) rmpack: Vec<Option<std::sync::Arc<RmPack>>>,
    /// the same for the sections with fission widths
    pub(crate) rmfis: Vec<Option<std::sync::Arc<RmFisPack>>>,
    // the state SIGMA leaves (COMMON/RANGER/, ISECT, COMMON/PARAMS/)
    pub(crate) low: i32,
    pub(crate) lhi: i32,
    pub(crate) isect: i32,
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
    pub(crate) comfc1: f64,
    pub(crate) comfc2: f64,
}

impl Sx {
    #[inline]
    fn rt(&self, k: i32, i: i32) -> f64 {
        self.res[i as usize].t[k as usize]
    }

    /// `SIGMA`: the resonance cross sections at energy e. An R-Matrix
    /// Limited section is computed by `rml(e, signow)`.
    pub(crate) fn sigma(
        &mut self,
        e: f64,
        signow: &mut [f64; MAXNREACT + 1],
        rml: &mut dyn FnMut(f64, i32, &mut [f64; MAXNREACT + 1]) -> Result<(), SigErr>,
    ) -> Result<(), SigErr> {
        if self.numrho > 0 {
            self.setrho(e)?;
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
            self.signti = 0.0;
            self.signni = 0.0;
            self.signgi = 0.0;
            self.signfi = 0.0;
            match mode1 {
                2 => self.sigbwm(e),
                3 => self.sigrm1(e),
                4 => self.sigaa5(e),
                5 => return Err(SigErr::Grm),
                6 => self.sighrf(e),
                7 => {
                    rml(e, isect, signow)?;
                    continue;
                }
                8 => self.sigaa4(e),
                9 | 10 => return Err(SigErr::IllegalMode),
                11 => self.sigurp(e)?,
                12 => return Err(SigErr::Urs),
                // 1, and a computed GO TO out of range (falls through to 10)
                _ => self.sigbw1(e),
            }
            // 130
            self.betae = self.beta[is] / e;
            let be = self.betae;
            signow[2] = signow[2] + self.signni * be;
            signow[3] = signow[3] + self.signgi * be;
            signow[4] = signow[4] + self.signfi * be;
        }
        self.isect = nsect + 1;
        let mut totsum = 0.0f64;
        for j in 2..=nreact as usize {
            totsum = totsum + signow[j];
        }
        signow[1] = totsum;
        Ok(())
    }

    /// `SETRHO`: the energy dependent scattering radii at e.
    fn setrho(&mut self, e: f64) -> Result<(), SigErr> {
        for ksect in 1..=self.nsect as usize {
            if self.nrho[ksect] == 0 {
                continue;
            }
            self.rhop1[ksect] =
                rho_at(e, ksect, &self.nrho, &self.inxrho, &self.erhotb, &self.rhotab, &self.nbtrho, &self.intrho)?;
            if self.naptab[ksect] == 1 {
                self.rhox2[ksect] = self.rhop1[ksect] * self.rhop1[ksect];
            }
        }
        Ok(())
    }

    /// The common start of SIGBW1, SIGBWM and SIGHRF.
    fn bw_start(&mut self, e: f64) -> (f64, f64) {
        let is = self.isect as usize;
        self.rho2 = e * self.rhox2[is];
        self.rhop = self.rhop1[is] * sqrt(e);
        let (sf2, pf) = facts2(self.lvalue[is], self.rho2);
        self.sf2 = sf2;
        self.pf = pf;
        self.ps = facphi(self.lvalue[is], self.rhop);
        self.cosps = cos(self.ps);
        self.sinps = sin(self.ps);
        let sin2ps = TWO * self.sinps * self.cosps;
        let sinps2 = TWO * self.sinps * self.sinps;
        (sin2ps, sinps2)
    }

    /// `SIGBW1`: single level Breit-Wigner.
    fn sigbw1(&mut self, e: f64) {
        let (sin2ps, sinps2) = self.bw_start(e);
        let is = self.isect as usize;
        let pfc = if self.lrxtab[is] > 0 {
            let rhoz2 = (e + self.qvalue[is]) * self.rhox2[is];
            facts3(self.lrxtab[is] - 1, rhoz2)
        } else {
            0.0
        };
        let (pf, sf2) = (self.pf, self.sf2);
        let lhi = self.lhi;
        loop {
            let low = self.low;
            let gj = self.rt(2, low);
            let ajnow = self.res[low as usize].resj;
            let mut signn1 = ZERO;
            let mut signn2 = ZERO;
            let mut signn3 = ZERO;
            let mut signgj = ZERO;
            let mut signfj = ZERO;
            let mut jr = low;
            while jr <= lhi {
                let r = &self.res[jr as usize];
                if (ajnow - r.resj).abs() > 0.01 {
                    break;
                }
                let er = r.enres;
                if er.abs() <= 0.0 {
                    jr += 1;
                    continue;
                }
                let gamc = pfc * r.t[3];
                let gn = r.t[4];
                let gamn = pf * gn;
                let gamg = r.t[5];
                let gamf = r.t[6];
                let gamt = gamn + gamg + gamf + gamc;
                let gamt2 = HALF * gamt;
                let de = e - (er + gn * (r.shift2 - sf2));
                let den = de * de + gamt2 * gamt2;
                let comfac = gamn / den;
                signn1 = signn1 + comfac * gamn;
                signn2 = signn2 + comfac * gamt;
                signn3 = signn3 + comfac * de;
                signgj = signgj + comfac * gamg;
                signfj = signfj + comfac * gamf;
                jr += 1;
            }
            self.signni = self.signni + gj * (signn1 - signn2 * sinps2 + TWO * signn3 * sin2ps);
            self.signgi = self.signgi + gj * signgj;
            self.signfi = self.signfi + gj * signfj;
            self.low = jr;
            if self.low > lhi {
                break;
            }
        }
        self.signni = self.signni + self.potl[is] * sinps2;
    }

    /// `SIGBWM`: multi-level Breit-Wigner.
    fn sigbwm(&mut self, e: f64) {
        let (sin2ps, sinps2) = self.bw_start(e);
        let is = self.isect as usize;
        let pfc = if self.lrxtab[is] > 0 {
            let rhoz2 = (e + self.qvalue[is]) * self.rhox2[is];
            facts3(self.lrxtab[is] - 1, rhoz2)
        } else {
            0.0
        };
        let (pf, sf2) = (self.pf, self.sf2);
        let lhi = self.lhi;
        loop {
            let low = self.low;
            let gj = self.rt(2, low);
            let ajnow = self.res[low as usize].resj;
            let mut signn1 = ZERO;
            let mut signn2 = ZERO;
            let mut signgj = ZERO;
            let mut signfj = ZERO;
            let mut jr = low;
            while jr <= lhi {
                let r = &self.res[jr as usize];
                if (ajnow - r.resj).abs() > 0.01 {
                    break;
                }
                let er = r.enres;
                if er.abs() <= 0.0 {
                    jr += 1;
                    continue;
                }
                let gamc = pfc * r.t[3];
                let gn = r.t[4];
                let gamn = pf * gn;
                let gamg = r.t[5];
                let gamf = r.t[6];
                let de = e - (er + gn * (r.shift2 - sf2));
                let gamt2 = HALF * (gamn + gamg + gamf + gamc);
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
            self.signni = self.signni + gj * (a * a + b * b);
            self.signgi = self.signgi + gj * signgj;
            self.signfi = self.signfi + gj * signfj;
            self.low = jr;
            if self.low > lhi {
                break;
            }
        }
        self.signni = self.signni + self.addl[is] * sinps2;
    }

    /// `SIGRM1`: Reich-Moore.
    fn sigrm1(&mut self, e: f64) {
        let is = self.isect as usize;
        self.rho2 = e * self.rhox2[is];
        self.rhop = self.rhop1[is] * sqrt(e);
        self.pf = facts3(self.lvalue[is], self.rho2);
        self.ps = facphi(self.lvalue[is], self.rhop);
        self.cosps = cos(self.ps);
        self.sinps = sin(self.ps);
        let sin2ps = TWO * self.sinps * self.cosps;
        let sinps2 = TWO * self.sinps * self.sinps;
        let pf = self.pf;
        let lhi = self.lhi;
        if self.lfwl[is] == 0 {
            if let Some(pk) = self.rmpack.get(is).and_then(|p| p.clone()) {
                // the same sums, in the same order: the terms of 8
                // resonances at a time first (each one as in the loop below)
                const CH: usize = 8;
                for &(gj, a, b) in &pk.groups {
                    let mut r11 = ZERO;
                    let mut s11 = ZERO;
                    let mut k = a;
                    while k + CH <= b {
                        let er: &[f64; CH] = pk.er[k..k + CH].try_into().unwrap();
                        let r3: &[f64; CH] = pk.r3[k..k + CH].try_into().unwrap();
                        let r4: &[f64; CH] = pk.r4[k..k + CH].try_into().unwrap();
                        let (t1, t2) = rm_terms(pf, e, er, r3, r4);
                        for q in 0..CH {
                            r11 = r11 + t1[q];
                            s11 = s11 + t2[q];
                        }
                        k += CH;
                    }
                    while k < b {
                        let gamn = pf * pk.r3[k];
                        let gamng2 = pk.r4[k];
                        let de = pk.er[k] - e;
                        let den = de * de + gamng2 * gamng2;
                        let de2 = de / den;
                        let gamng4 = gamng2 / den;
                        r11 = r11 + gamng4 * gamn;
                        s11 = s11 + de2 * gamn;
                        k += 1;
                    }
                    let det = (r11 + ONE) * (r11 + ONE) + s11 * s11;
                    let si11 = -s11 / det;
                    let ri11 = -(r11 * (r11 + ONE) + s11 * s11) / det;
                    let signg1 = -FOUR * gj * (ri11 + (ri11 * ri11 + si11 * si11));
                    let a2 = sinps2 + TWO * ri11;
                    let b2 = sin2ps + TWO * si11;
                    self.signni = self.signni + gj * (a2 * a2 + b2 * b2);
                    self.signgi = self.signgi + signg1;
                }
                self.low = lhi + 1;
                self.signni = self.signni + self.addl[is] * sinps2;
                return;
            }
            loop {
                let low = self.low;
                let gj = self.rt(2, low);
                let ajnow = self.res[low as usize].resj;
                let mut r11 = ZERO;
                let mut s11 = ZERO;
                let mut jr = low;
                while jr <= lhi {
                    let r = &self.res[jr as usize];
                    if (ajnow - r.resj).abs() > 0.01 {
                        break;
                    }
                    let er = r.enres;
                    if er.abs() <= 0.0 {
                        jr += 1;
                        continue;
                    }
                    let gamn = pf * r.t[3];
                    let gamng2 = r.t[4];
                    let de = er - e;
                    let den = de * de + gamng2 * gamng2;
                    let de2 = de / den;
                    let gamng4 = gamng2 / den;
                    r11 = r11 + gamng4 * gamn;
                    s11 = s11 + de2 * gamn;
                    jr += 1;
                }
                let det = (r11 + ONE) * (r11 + ONE) + s11 * s11;
                let si11 = -s11 / det;
                let ri11 = -(r11 * (r11 + ONE) + s11 * s11) / det;
                let signg1 = -FOUR * gj * (ri11 + (ri11 * ri11 + si11 * si11));
                let a = sinps2 + TWO * ri11;
                let b = sin2ps + TWO * si11;
                self.signni = self.signni + gj * (a * a + b * b);
                self.signgi = self.signgi + signg1;
                self.low = jr;
                if self.low > lhi {
                    break;
                }
            }
            self.signni = self.signni + self.addl[is] * sinps2;
            return;
        }
        // 40: with fission
        let pk = match self.rmfis.get(is).and_then(|p| p.clone()) {
            Some(p) => p,
            None => std::sync::Arc::new(RmFisPack::build(&self.res, self.low, lhi)),
        };
        for &(gj, a, b) in &pk.groups {
            let (r, s) = pk.sums(a, b, pf, e);
            let (ri, si) = frobns3(&r, &s);
            let gj4 = FOUR * gj;
            let (ri11, si11, ri12, si12, ri13, si13) = (ri[1][1], si[1][1], ri[1][2], si[1][2], ri[1][3], si[1][3]);
            let signg1 = -gj4 * (ri11 + (ri11 * ri11 + si11 * si11));
            let a = sinps2 + TWO * ri11;
            let b = sin2ps + TWO * si11;
            self.signni = self.signni + gj * (a * a + b * b);
            let signf1 = gj4 * (ri12 * ri12 + ri13 * ri13 + si12 * si12 + si13 * si13);
            self.signgi = self.signgi + (signg1 - signf1);
            self.signfi = self.signfi + signf1;
        }
        self.low = lhi + 1;
        self.signni = self.signni + self.addl[is] * sinps2;
    }

    fn backgr(&self, jr: i32, e: f64) -> f64 {
        let r = |k| self.rt(k, jr);
        (((r(4) / e + r(3)) / e + r(2)) / e + r(1)) + (r(6) * e + r(5)) * e
    }

    fn aa_background(&mut self, li: i32, e: f64) {
        let low = self.low;
        match li {
            1 => self.signti = self.backgr(low, e),
            2 => self.signfi = self.backgr(low, e),
            3 => {
                self.signti = self.backgr(low, e);
                self.signfi = self.backgr(low + 1, e);
            }
            4 => self.signgi = self.backgr(low, e),
            5 => {
                self.signti = self.backgr(low, e);
                self.signgi = self.backgr(low + 1, e);
            }
            6 => {
                self.signfi = self.backgr(low, e);
                self.signgi = self.backgr(low + 1, e);
            }
            7 => {
                self.signti = self.backgr(low, e);
                self.signfi = self.backgr(low + 1, e);
                self.signgi = self.backgr(low + 2, e);
            }
            _ => {}
        }
    }

    /// `SIGAA4`: Adler-Adler (ENDF/B-4 form).
    fn sigaa4(&mut self, e: f64) {
        let is = self.isect as usize;
        let esqrt = sqrt(e);
        let li = self.lvalue[is];
        self.rhop = self.rhop1[is] * sqrt(e);
        self.cosps = cos(self.rhop);
        self.sinps = sin(self.rhop);
        self.aa_background(li, e);
        self.low += 3;
        let (cosps, sinps) = (self.cosps, self.sinps);
        for jr in self.low..=self.lhi {
            let er = self.res[jr as usize].enres;
            if er.abs() <= 0.0 {
                continue;
            }
            let det = er - e;
            let dwt = self.rt(2, jr);
            let den = det * det + dwt * dwt;
            self.comfc1 = dwt / den;
            self.comfc2 = det / den;
            let (c1, c2) = (self.comfc1, self.comfc2);
            let reser = |gr: f64, gi: f64| c1 * (gr * cosps + gi * sinps) + c2 * (gi * cosps - gr * sinps);
            self.signti = self.signti + reser(self.rt(3, jr), self.rt(4, jr));
            self.signfi = self.signfi + reser(self.rt(7, jr), self.rt(8, jr));
            self.signgi = self.signgi + reser(self.rt(11, jr), self.rt(12, jr));
        }
        self.signti = esqrt * self.signti + TWO * (ONE - cosps);
        self.signfi = esqrt * self.signfi;
        self.signgi = esqrt * self.signgi;
        self.signni = self.signti - (self.signfi + self.signgi);
    }

    /// `SIGAA5`: Adler-Adler.
    fn sigaa5(&mut self, e: f64) {
        let is = self.isect as usize;
        let esqrt = sqrt(e);
        let li = self.lvalue[is];
        self.rhop = self.rhop1[is] * esqrt;
        self.cosps = cos(self.rhop);
        self.sinps = sin(self.rhop);
        let (mut signt1, mut signt2, mut signt3, mut signt4) = (ZERO, ZERO, ZERO, ZERO);
        let (mut signf1, mut signf2, mut signg1, mut signg2) = (ZERO, ZERO, ZERO, ZERO);
        self.aa_background(li, e);
        self.low += 3;
        for jr in self.low..=self.lhi {
            let r = &self.res[jr as usize];
            let er = r.enres;
            if er.abs() <= 0.0 {
                continue;
            }
            let det = er - e;
            let dwt = r.t[2];
            let grt = r.t[3];
            let git = r.t[4];
            let den = det * det + dwt * dwt;
            let comfc1 = dwt / den;
            let comfc2 = det / den;
            signt1 = signt1 + comfc1 * grt;
            signt2 = signt2 + comfc1 * git;
            signt3 = signt3 + comfc2 * git;
            signt4 = signt4 + comfc2 * grt;
            signf1 = signf1 + comfc1 * r.t[7];
            signf2 = signf2 + comfc2 * r.t[8];
            signg1 = signg1 + comfc1 * r.t[11];
            signg2 = signg2 + comfc2 * r.t[12];
        }
        let (cosps, sinps) = (self.cosps, self.sinps);
        self.signti =
            TWO * (ONE - cosps) + esqrt * (self.signti + (signt1 + signt3) * cosps + (signt2 - signt4) * sinps);
        self.signfi = esqrt * (self.signfi + signf1 + signf2);
        self.signgi = esqrt * (self.signgi + signg1 + signg2);
        self.signni = self.signti - (self.signfi + self.signgi);
    }

    /// `SIGHRF`: hybrid R-function.
    fn sighrf(&mut self, e: f64) {
        let r0r = 0.0f64;
        let r0i = 0.0f64;
        let is = self.isect as usize;
        let gj = self.gjtab[is];
        let (sin2ps, sinps2) = self.bw_start(e);
        let lrx = self.lrxtab[is];
        let (pf, sf2) = (self.pf, self.sf2);
        let mut rr = pf * r0r;
        let mut ri = pf * r0i;
        let mut signgj = ZERO;
        let mut signfj = ZERO;
        for jr in self.low..=self.lhi {
            let r = self.res[jr as usize];
            let er = r.enres;
            if er.abs() <= 0.0 {
                continue;
            }
            let gn = r.t[2];
            let gamn = pf * gn;
            let gamg = r.t[3];
            let gamf = r.t[4];
            let mut gamer = gamg;
            if lrx > 0 {
                let mut ll1 = 4;
                let mut ll2 = 8;
                for i in 1..=lrx as usize {
                    ll1 += 1;
                    ll2 += 1;
                    let lcom = r.t[ll2] as i32;
                    let rhoz2 = (e + self.excite[is][i]) * self.rhox2[is];
                    let pfc = facts3(lcom, rhoz2);
                    let gamc = pfc * r.t[ll1];
                    gamer = gamer + gamc;
                }
            }
            let gamer2 = HALF * gamer;
            let de = e - (er + gn * (r.shift2 - sf2));
            let den = de * de + gamer2 * gamer2;
            let comfac = gamn / den;
            rr = rr + comfac * de;
            ri = ri + comfac * gamer;
            let gamt = gamer + gamn + gamf;
            let gamt2 = HALF * gamt;
            let den = de * de + gamt2 * gamt2;
            let comfac = gamn / den;
            signgj = signgj + comfac * gamg;
            signfj = signfj + comfac * gamf;
        }
        let den2 = (ONE + ri) * (ONE + ri) + rr * rr;
        ri = TWO * (ri + ri * ri + rr * rr) / den2;
        rr = -TWO * rr / den2;
        let a = sinps2 + ri;
        let b = sin2ps + rr;
        self.signni = self.signni + gj * (a * a + b * b);
        self.signgi = self.signgi + gj * signgj;
        self.signfi = self.signfi + gj * signfj;
    }

    /// `SIGURP`: unresolved resonance region, average parameters.
    fn sigurp(&mut self, e: f64) -> Result<(), SigErr> {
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
        let mut at = 0;
        while l <= lhi {
            let en = self.res[l as usize].enres;
            if e < en {
                at = 20;
                break;
            }
            if e == en {
                at = 30;
                break;
            }
            l += 1;
        }
        let mut go30 = false;
        if at == 0 {
            l = lhi;
            go30 = true;
        } else if at == 30 || l == lowp1 {
            go30 = true;
        }
        if go30 {
            for i in 2..=6 {
                dumset[i] = self.rt(i as i32, l);
            }
        } else {
            self.terpup(e, &mut dumset, l, intx)?;
        }
        let (dx, gxx, gnox, ggx, gfx) = (dumset[2], dumset[3], dumset[4], dumset[5], dumset[6]);
        let e2 = sqrt(e);
        self.rho2 = e * self.rhox2[is];
        let rhoc = e2 * self.rhop1[is];
        let (vl, ps) = unfac(lnow, self.rho2, rhoc, amun);
        self.ps = ps;
        let gnx = gnox * vl * e2;
        let (rn, rc, rf, rx) = gnrl3(gnx, ggx, gfx, gxx, &mut mun, &mut muf, &mut mux);
        let temp = self.pi2 * gj * gnx / dx;
        let sps = sin(ps);
        self.signni = (rn * gnx - TWO * (sps * sps)) * temp;
        self.signgi = rc * ggx * temp;
        self.signfi = rf * gfx * temp;
        self.signxi = rx * gxx * temp;
        let mut add = true;
        if self.isect != 1 && self.mode[is - 1] == self.mode[is] && self.lvalue[is - 1] == self.lvalue[is] {
            add = false;
        }
        if add {
            let fl = (lnow as f32) as f64;
            self.signni = self.signni + (EIGHT * fl + FOUR) * (sps * sps);
        }
        Ok(())
    }

    /// `TERPUP`: interpolate the unresolved parameters (DUMSET(2..6)).
    fn terpup(&self, e: f64, dumset: &mut [f64; 7], l: i32, intx: i32) -> Result<(), SigErr> {
        if intx < 1 || intx > 5 {
            return Err(SigErr::UpCode(intx));
        }
        let lm1 = l - 1;
        let e1 = self.res[lm1 as usize].enres;
        let e2 = self.res[l as usize].enres;
        let de12 = e2 - e1;
        if de12 == 0.0 {
            return Err(SigErr::UpZero(e1, e2));
        }
        let lin = |d: &mut [f64; 7], wt1: f64, wt2: f64| {
            for i in 2..=6 {
                d[i as usize] = wt1 * self.rt(i, lm1) + wt2 * self.rt(i, l);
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
                let wt1 = ONE - wt2;
                lin(dumset, wt1, wt2);
            }
            3 => {
                if e1 <= 0.0 || e2 <= 0.0 || e <= 0.0 {
                    return Err(SigErr::UpLog);
                }
                let wt2 = log(e / e1) / log(e2 / e1);
                let wt1 = ONE - wt2;
                lin(dumset, wt1, wt2);
            }
            _ => {
                if intx == 5 && (e1 <= 0.0 || e2 <= 0.0 || e <= 0.0) {
                    return Err(SigErr::UpLog);
                }
                let wt2 = if intx == 4 { (e - e1) / de12 } else { log(e / e1) / log(e2 / e1) };
                let wt1 = ONE - wt2;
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
                    lin(dumset, wt1, wt2);
                    return Ok(());
                }
            }
        }
        Ok(())
    }
}

/// SETRHO/SETRHO1: the scattering radius of section ksect at energy e.
#[allow(clippy::too_many_arguments)]
pub(crate) fn rho_at(
    e: f64,
    ksect: usize,
    nrho: &[i32],
    inxrho: &[[i32; 5]],
    erhotb: &[f64],
    rhotab: &[f64],
    nbtrho: &[i32],
    intrho: &[i32],
) -> Result<f64, SigErr> {
    let lnx = nrho[ksect] as usize;
    let inx1 = inxrho[lnx][1];
    let inx2 = inxrho[lnx][2];
    let inx3 = inxrho[lnx][3];
    let inx4 = inxrho[lnx][4];
    let mut l = inx3;
    let mut at = 0;
    while l <= inx4 {
        if e < erhotb[l as usize] {
            at = 20;
            break;
        }
        if e == erhotb[l as usize] {
            at = 50;
            break;
        }
        l += 1;
    }
    if at == 0 {
        l = inx4;
        return Ok(rhotab[l as usize]);
    }
    if at == 50 || l == inx3 {
        return Ok(rhotab[l as usize]);
    }
    l -= 1;
    let inx5 = l - inx3 + 1;
    let mut j = inx1;
    let mut found = false;
    while j <= inx2 {
        if inx5 > nbtrho[j as usize] {
            found = true;
            break;
        }
        j += 1;
    }
    if !found {
        j = inx2 + 1;
    }
    j -= 1;
    let intx = intrho[j as usize];
    let (e1, e2) = (erhotb[l as usize], erhotb[l as usize + 1]);
    let (r1, r2) = (rhotab[l as usize], rhotab[l as usize + 1]);
    rhoint(e, e1, e2, r1, r2, intx)
}

/// `RHOINT`
fn rhoint(e: f64, e1: f64, e2: f64, r1: f64, r2: f64, intx: i32) -> Result<f64, SigErr> {
    if intx < 1 || intx > 5 {
        return Err(SigErr::RhoCode(intx));
    }
    let de12 = e2 - e1;
    if de12 == 0.0 {
        return Err(SigErr::RhoZero(e1, e2));
    }
    Ok(match intx {
        1 => r1,
        2 => {
            let wt2 = (e - e1) / de12;
            let wt1 = ONE - wt2;
            wt1 * r1 + wt2 * r2
        }
        3 => {
            if e1 <= 0.0 || e2 <= 0.0 || e <= 0.0 {
                return Err(SigErr::RhoLog);
            }
            let wt2 = log(e / e1) / log(e2 / e1);
            let wt1 = ONE - wt2;
            wt1 * r1 + wt2 * r2
        }
        4 => {
            let wt2 = (e - e1) / de12;
            let wt1 = ONE - wt2;
            exp(wt1 * log(r1) + wt2 * log(r2))
        }
        _ => {
            if e1 <= 0.0 || e2 <= 0.0 || e <= 0.0 {
                return Err(SigErr::RhoLog);
            }
            let wt2 = log(e / e1) / log(e2 / e1);
            let wt1 = ONE - wt2;
            exp(wt1 * log(r1) + wt2 * log(r2))
        }
    })
}

/// `UNFAC`: (VL, PS) for the unresolved region (L = 0, 1, 2).
fn unfac(l: i32, rho2: f64, rhoc: f64, amun: f64) -> (f64, f64) {
    let dnine = 9.0f64;
    match l + 1 {
        2 => (amun * rho2 / (ONE + rho2), rhoc - atan(rhoc)),
        3 => {
            let rho4 = rho2 * rho2;
            (amun * rho4 / (dnine + THREE * rho2 + rho4), rhoc - atan(THREE * rhoc / (THREE - rhoc * rhoc)))
        }
        // 1, and a computed GO TO out of range (falls through to 10)
        _ => (amun, rhoc),
    }
}

const C15: f64 = 8.93025e5;
const C16: f64 = 9.9225e4;
const C17: f64 = 6.3e3;
const C18: f64 = 3.15e2;
const C19: f64 = 1.5e1;
const C20: f64 = 2.2325625e6;
const C21: f64 = 1.9845e5;
const C22: f64 = 9.45e3;
const C23: f64 = 3.15e2;
const C24: f64 = 7.5;

/// `FACTS2`: (shift SF2, penetration PF).
pub(crate) fn facts2(l: i32, rho2: f64) -> (f64, f64) {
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
    if !(rho2 > ZERO) {
        return (ZERO, ZERO);
    }
    let rho = sqrt(rho2);
    if l > 5 {
        let rho4 = rho2 * rho2;
        let rho6 = rho4 * rho2;
        let rho8 = rho4 * rho4;
        let rho10 = rho4 * rho6;
        let mut den = C15 + C16 * rho2 + C17 * rho4 + C18 * rho6 + C19 * rho8 + rho10;
        let mut pf = rho10 * rho / den;
        let mut sf = -2.0 * (C20 + C21 * rho2 + C22 * rho4 + C23 * rho6 + C24 * rho8) / den;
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
        2 => {
            let den = ONE + rho2;
            (-HALF / den, rho2 * rho / den)
        }
        3 => {
            let rho4 = rho2 * rho2;
            let den = THREE * rho2 + rho4 + dnine;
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
            let den = C15 + C16 * rho2 + C17 * rho4 + C18 * rho6 + C19 * rho8 + rho10;
            (-(C20 + C21 * rho2 + C22 * rho4 + C23 * rho6 + C24 * rho8) / den, rho10 * rho / den)
        }
        // 1, and L < 0: a computed GO TO out of range falls through to 20
        _ => (ZERO, rho),
    }
}

/// `FACTS3`: the penetration factor (PF).
pub(crate) fn facts3(l: i32, rho2: f64) -> f64 {
    let dnine = 9.0f64;
    let cb = 2.25e2f64;
    let c3 = 4.5e1f64;
    let c4 = 6.0f64;
    let c7 = 1.1025e4f64;
    let c8 = 1.575e3f64;
    let c9 = 1.35e2f64;
    let c10 = 1.0e1f64;
    if !(rho2 > ZERO) {
        return ZERO;
    }
    let rho = sqrt(rho2);
    if l > 5 {
        let rho4 = rho2 * rho2;
        let rho6 = rho4 * rho2;
        let rho8 = rho4 * rho4;
        let rho10 = rho4 * rho6;
        let mut den = C15 + C16 * rho2 + C17 * rho4 + C18 * rho6 + C19 * rho8 + rho10;
        let mut pf = rho10 * rho / den;
        let mut sf = -200.0 * (C20 + C21 * rho2 + C22 * rho4 + C23 * rho6 + C24 * rho8) / den;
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
        2 => rho2 * rho / (ONE + rho2),
        3 => {
            let rho4 = rho2 * rho2;
            rho4 * rho / (THREE * rho2 + rho4 + dnine)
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
            rho10 * rho / (C15 + C16 * rho2 + C17 * rho4 + C18 * rho6 + C19 * rho8 + rho10)
        }
        _ => rho,
    }
}

/// `FACPHI`: the hard sphere phase shift.
pub(crate) fn facphi(l: i32, rhop: f64) -> f64 {
    let ca = 1.5e1f64;
    let cb = 6.0f64;
    let c3 = 1.05e2f64;
    let c4 = 1.0e1f64;
    let c5 = 4.5e1f64;
    let c6 = 9.45e2f64;
    let c7 = 4.2e2f64;
    if l > 5 {
        let mut rhop2 = rhop * rhop;
        let rhop4 = rhop2 * rhop2;
        let rhop6 = rhop4 * rhop2;
        let rhop8 = rhop4 * rhop4;
        let rhop10 = rhop4 * rhop6;
        let mut den = C15 + C16 * rhop2 + C17 * rhop4 + C18 * rhop6 + C19 * rhop8 + rhop10;
        let mut pfx = rhop10 * rhop / den;
        let mut sf = -2.0 * (C20 + C21 * rhop2 + C22 * rhop4 + C23 * rhop6 + C24 * rhop8) / den;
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
        2 => return rhop - atan(rhop),
        3 => THREE / (THREE - rhop * rhop),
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

/// `FROBNS3` (with `COFACT3`): the 3x3 Frobenius-Schur inversion of
/// (1 + R) + iS. Returns (RI, SI).
fn frobns3(am1: &[[f64; 4]; 4], b: &[[f64; 4]; 4]) -> ([[f64; 4]; 4], [[f64; 4]; 4]) {
    let mut a = [[0.0f64; 4]; 4];
    for i in 1..=3 {
        for j in 1..=3 {
            a[i][j] = am1[i][j];
        }
        a[i][i] = a[i][i] + ONE;
    }
    let ai = cofact3(&a);
    let mut aib = [[0.0f64; 4]; 4];
    for i in 1..=3 {
        for j in 1..=3 {
            let mut sum = ZERO;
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
            let mut sum = ZERO;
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
            let mut sum = ZERO;
            for k in 1..=3 {
                sum = sum + c3[i][k] * c2[k][j];
            }
            c[i][j] = -sum;
            cm1[i][j] = -sum;
        }
        c[i][i] = c[i][i] + ONE;
    }
    let mut d = [[0.0f64; 4]; 4];
    for i in 1..=3 {
        for j in 1..=3 {
            let mut sum = ZERO;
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

const fn transpose(cols: [[f64; 5]; 10]) -> [[f64; 10]; 5] {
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
}

const XX: [[f64; 10]; 5] = transpose([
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
]);

const WW: [[f64; 10]; 5] = transpose([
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
]);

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

/// The SIGRM1 terms (GAMNG4*GAMN, DE2*GAMN) of 8 resonances, each computed
/// with the operations of the scalar loop, two at a time (IEEE SIMD
/// arithmetic gives the same results as scalar arithmetic).
#[inline(always)]
fn rm_terms(pf: f64, e: f64, er: &[f64; 8], r3: &[f64; 8], r4: &[f64; 8]) -> ([f64; 8], [f64; 8]) {
    let mut t1 = [0.0f64; 8];
    let mut t2 = [0.0f64; 8];
    #[cfg(target_arch = "x86_64")]
    unsafe {
        use std::arch::x86_64::*;
        let vpf = _mm_set1_pd(pf);
        let ve = _mm_set1_pd(e);
        let mut q = 0;
        while q < 8 {
            let gamn = _mm_mul_pd(vpf, _mm_loadu_pd(r3.as_ptr().add(q)));
            let gamng2 = _mm_loadu_pd(r4.as_ptr().add(q));
            let de = _mm_sub_pd(_mm_loadu_pd(er.as_ptr().add(q)), ve);
            let den = _mm_add_pd(_mm_mul_pd(de, de), _mm_mul_pd(gamng2, gamng2));
            let de2 = _mm_div_pd(de, den);
            let gamng4 = _mm_div_pd(gamng2, den);
            _mm_storeu_pd(t1.as_mut_ptr().add(q), _mm_mul_pd(gamng4, gamn));
            _mm_storeu_pd(t2.as_mut_ptr().add(q), _mm_mul_pd(de2, gamn));
            q += 2;
        }
    }
    #[cfg(target_arch = "aarch64")]
    unsafe {
        use std::arch::aarch64::*;
        let vpf = vdupq_n_f64(pf);
        let ve = vdupq_n_f64(e);
        let mut q = 0;
        while q < 8 {
            let gamn = vmulq_f64(vpf, vld1q_f64(r3.as_ptr().add(q)));
            let gamng2 = vld1q_f64(r4.as_ptr().add(q));
            let de = vsubq_f64(vld1q_f64(er.as_ptr().add(q)), ve);
            // no fused multiply-add: the products are rounded first, as in Fortran
            let den = vaddq_f64(vmulq_f64(de, de), vmulq_f64(gamng2, gamng2));
            let de2 = vdivq_f64(de, den);
            let gamng4 = vdivq_f64(gamng2, den);
            vst1q_f64(t1.as_mut_ptr().add(q), vmulq_f64(gamng4, gamn));
            vst1q_f64(t2.as_mut_ptr().add(q), vmulq_f64(de2, gamn));
            q += 2;
        }
    }
    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
    for q in 0..8 {
        let gamn = pf * r3[q];
        let gamng2 = r4[q];
        let de = er[q] - e;
        let den = de * de + gamng2 * gamng2;
        let de2 = de / den;
        let gamng4 = gamng2 / den;
        t1[q] = gamng4 * gamn;
        t2[q] = de2 * gamn;
    }
    (t1, t2)
}

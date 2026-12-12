//! Resonance cross sections and helpers for the MF32 processing:
//! `ggrmat`, `ggmlbw`, `ssmlbw`, `ssslbw`, `ggunr1`, `efacphi`, `efacts`,
//! `eunfac`, `egnrl`, `efrobns`, `ethrinv` and `eabcmat`.
//!
//! The cross-section routines set the module variables (`naps`, `ra`,
//! `ap`, `nls`, `arat`, ...) as the Fortran does. Arrays keep the Fortran
//! 1-based indices (element 0 is not used).

use super::Errorr;
use crate::farr::{RM, RV};
use crate::fmath::{atan, cos, nint, pow, powc, sin, sqrt};
use crate::util::physics::{AMASSN, PI};

/// A 3x3 matrix with 1-based indices: `m[i][j]` is `m(i,j)`.
pub(super) type M3 = [[f64; 4]; 4];

const RC1: f64 = 0.123e0;
const RC2: f64 = 0.08e0;
const THIRD: f64 = 0.333333333e0;

impl Errorr {
    /// Reich-Moore cross sections at energy `e` (`a` is the MF2 range as
    /// `rpxlc12` stores it).
    pub(super) fn ggrmat(&mut self, e: f64, sigp: &mut [f64; 5], a: &RV, npnls: i32, valspi: f64) {
        let quar = 0.25e0f64;
        let haf = 0.50e0f64;
        let uno = 1.0f64;
        let two = 2.0f64;
        let four = 4.0f64;
        let small = 3.0e-4f64;
        let zero = 0.0f64;
        let mut r: M3 = [[0.0; 4]; 4];
        let mut s: M3 = [[0.0; 4]; 4];
        let mut ri: M3 = [[0.0; 4]; 4];
        let mut si: M3 = [[0.0; 4]; 4];

        //--initialize
        for i in 1..=4 {
            sigp[i] = 0.0;
        }
        let mut inow = 1i32;
        let mut inn = 0i32;

        //--retrieve nuclide information
        self.naps = nint(a[inow + 5]);
        let awri = a[inow + 12];
        self.ap = a[inow + 7];
        let aw = AMASSN * awri;
        self.ra = RC1 * pow(aw, THIRD) + RC2;
        if self.naps == 1 {
            self.ra = self.ap;
        }
        let spi = a[inow + 6];
        let gjd = 2.0 * (2.0 * spi + 1.0);
        self.nls = nint(a[inow + 10]);

        //--calculate wave number(k),rho and rhocap at energy (e)
        self.arat = awri / (awri + 1.0);
        let k = self.cwaven * self.arat * sqrt(e.abs());
        let pifac = PI / (k * k);
        let mut rho;
        let mut rhoc;
        let mut gf = 0.0f64;
        inow += 12;

        //--loop over l states
        let mut nlsmax = self.nls;
        if npnls < nlsmax {
            nlsmax = npnls;
        }
        for l in 1..=nlsmax {
            let inowb = inow;
            let nrs = nint(a[inow + 5]);
            let ncyc = nint(a[inow + 4]) / nrs;
            let ll = nint(a[inow + 2]);
            self.apl = a[inow + 1];
            rhoc = k * self.ap;
            rho = k * self.ra;
            if self.apl != zero {
                rhoc = k * self.apl;
            }
            if self.apl != zero && self.naps == 1 {
                rho = k * self.apl;
            }

            //--calculate shift and penetration factors at cross section energy
            let (mut se, mut dum1) = (0.0, 0.0);
            efacts(ll, rho, &mut se, &mut dum1);
            let pe = dum1;
            let mut phi = 0.0;
            efacphi(ll, rhoc, &mut phi);
            let phid = phi;
            let p1 = cos(2.0 * phid);
            let p2 = sin(2.0 * phid);

            //--loop over possible j values
            let fl = ll as f64;
            self.ajmin = ((spi - fl).abs() - haf).abs();
            let ajmax = spi + fl + haf;
            let numj = nint(ajmax - self.ajmin + 1.0);
            let mut ajc = self.ajmin - 1.0;
            let jjl = if ll != 0 && (fl > spi - haf && fl <= spi) { 0 } else { 1 };
            for jj in 1..=numj {
                inow = inowb;
                ajc += 1.0;
                if ((ajc - valspi).abs() > 0.01e0 || l != npnls) && npnls != 99 {
                    inn = (inow + 6) + nrs * 6 + nrs * 3;
                    continue;
                }
                let gj = (2.0 * ajc + 1.0) / gjd;

                //--loop over possible channel spins
                let mut kchanl = 0;
                let idone = 0;
                while kchanl < 2 && idone == 0 {
                    kchanl += 1;
                    inow = inowb;
                    let mut kpstv = 0;
                    let mut kngtv = 0;
                    //--initialize matricies
                    for j in 1..=3 {
                        for i in 1..=3 {
                            s[j][i] = 0.0;
                            r[j][i] = 0.0;
                        }
                    }

                    //--loop over resonances
                    inow += 6;
                    inn = inow + nrs * 6;
                    for _i in 1..=nrs {
                        let aj = a[inow + 1].abs();

                        //--select only resonances with current j value
                        if (aj - ajc).abs() <= quar {
                            if a[inow + 1] < zero {
                                kngtv += 1;
                            }
                            if a[inow + 1] > zero {
                                kpstv += 1;
                            }
                            let mut iskip = 0;
                            if kchanl == 1 && a[inow + 1] < zero {
                                iskip = 1;
                            }
                            if kchanl == 2 && a[inow + 1] > zero {
                                iskip = 1;
                            }
                            if iskip == 0 {
                                //--retrieve parameters
                                let er = a[inow];
                                let gn = a[inow + 2];
                                let gg = a[inow + 3];
                                let gfa = a[inow + 4];
                                let gfb = a[inow + 5];
                                let per = a[inn + 1];
                                let a1 = sqrt(gn * pe / per);
                                let mut a2 = 0.0;
                                if gfa != zero {
                                    a2 = sqrt(gfa.abs());
                                }
                                if gfa < zero {
                                    a2 = -a2;
                                }
                                let mut a3 = 0.0;
                                if gfb != zero {
                                    a3 = sqrt(gfb.abs());
                                }
                                if gfb < zero {
                                    a3 = -a3;
                                }
                                //--compute energy factors
                                self.diff = er - e;
                                let den = self.diff * self.diff + quar * gg * gg;
                                let de2 = haf * self.diff / den;
                                let gg4 = quar * gg / den;
                                //--calculate r-function, or
                                //  calculate upper triangular matrix terms
                                r[1][1] = r[1][1] + gg4 * a1 * a1;
                                s[1][1] = s[1][1] - de2 * a1 * a1;
                                if gfa != zero || gfb != zero {
                                    r[1][2] = r[1][2] + gg4 * a1 * a2;
                                    s[1][2] = s[1][2] - de2 * a1 * a2;
                                    r[1][3] = r[1][3] + gg4 * a1 * a3;
                                    s[1][3] = s[1][3] - de2 * a1 * a3;
                                    r[2][2] = r[2][2] + gg4 * a2 * a2;
                                    s[2][2] = s[2][2] - de2 * a2 * a2;
                                    r[3][3] = r[3][3] + gg4 * a3 * a3;
                                    s[3][3] = s[3][3] - de2 * a3 * a3;
                                    r[2][3] = r[2][3] + gg4 * a2 * a3;
                                    s[2][3] = s[2][3] - de2 * a2 * a3;
                                    gf = 1.0;
                                }
                            }
                        }
                        inow += ncyc;
                        inn += 3;
                    }

                    //--take care of channel spin per the sign of aj
                    let mid = jj > jjl && jj < numj;
                    let mut kkkkkk = 0;
                    if kchanl == 1 {
                        if kpstv > 0 {
                            if kngtv == 0 {
                                kkkkkk = if mid { 2 } else { 1 };
                            } else if kngtv > 0 {
                                kkkkkk = 1;
                            }
                        } else if kpstv == 0 {
                            if kngtv == 0 {
                                kkkkkk = if mid { 2 } else { 1 };
                            } else if kngtv > 0 {
                                kkkkkk = 0;
                            }
                        }
                    } else if kchanl == 2 {
                        if kpstv > 0 {
                            if kngtv > 0 {
                                kkkkkk = 1;
                            }
                        } else if kpstv == 0 {
                            if kngtv > 0 {
                                kkkkkk = if mid { 2 } else { 1 };
                            }
                        }
                    }
                    if kkkkkk != 0 {
                        let termf;
                        let mut termt;
                        let mut termn;
                        //--r-matrix path -- make symmetric matrix
                        if gf != zero {
                            r[1][1] = uno + r[1][1];
                            r[2][2] = uno + r[2][2];
                            r[3][3] = uno + r[3][3];
                            r[2][1] = r[1][2];
                            s[2][1] = s[1][2];
                            r[3][1] = r[1][3];
                            s[3][1] = s[1][3];
                            r[3][2] = r[2][3];
                            s[3][2] = s[2][3];

                            //--invert the complex matrix
                            efrobns(&mut r, &s, &mut ri, &mut si);

                            //--fission term for r-matrix path
                            let t1 = ri[1][2];
                            let t2 = si[1][2];
                            let t3 = ri[1][3];
                            let t4 = si[1][3];
                            termf = four * gj * (t1 * t1 + t2 * t2 + t3 * t3 + t4 * t4);
                            let u11r = p1 * (two * ri[1][1] - uno) + two * p2 * si[1][1];
                            let u11i = p2 * (uno - two * ri[1][1]) + two * p1 * si[1][1];
                            termt = two * gj * (uno - u11r);
                            termn = gj * (powc(uno - u11r, 2) + powc(u11i, 2));

                        //--r-function path
                        } else {
                            let dd = r[1][1];
                            let rr = uno + dd;
                            let ss = s[1][1];
                            let amag = powc(rr, 2) + powc(ss, 2);
                            let rri = rr / amag;
                            let ssi = -ss / amag;
                            let uur = p1 * (two * rri - uno) + two * p2 * ssi;
                            let uui = p2 * (uno - two * rri) + two * p1 * ssi;
                            if dd.abs() < small && phid.abs() < small {
                                let mut xx = 2.0 * dd;
                                xx = xx + 2.0 * (dd * dd + ss * ss + phid * phid + p2 * ss);
                                xx = xx - 2.0 * phid * phid * (dd * dd + ss * ss);
                                xx = xx / amag;
                                termt = two * gj * xx;
                                termn = gj * (powc(xx, 2) + powc(uui, 2));
                            } else {
                                termt = two * gj * (uno - uur);
                                termn = gj * (powc(uno - uur, 2) + powc(uui, 2));
                            }
                            termf = 0.0;
                        }

                        //--cross section contributions
                        if kkkkkk == 2 {
                            termn = termn + two * gj * (1.0 - p1);
                            termt = termt + two * gj * (1.0 - p1);
                        }
                        let termg = termt - termf - termn;
                        sigp[2] += termn;
                        sigp[4] += termg;
                        sigp[3] += termf;
                        sigp[1] += termt;
                    }
                }
            }
            inow = inn;
        }

        //--calculate final cross sections and store for return
        sigp[1] = pifac * sigp[1];
        sigp[2] = pifac * sigp[2];
        sigp[3] = pifac * sigp[3];
        sigp[4] = pifac * sigp[4];
    }

    /// Multilevel Breit-Wigner cross sections at energy `e` for one
    /// section (`a` is the MF2 range as `rpxlc12` stores it).
    pub(super) fn ggmlbw(&mut self, e: f64, sigp: &mut [f64; 5], a: &RV) {
        let half = 0.5e0f64;
        let mut sigj = [[0.0f64; 3]; 11];
        let mut gj = [0.0f64; 11];

        //--initialize
        for i in 1..=4 {
            sigp[i] = 0.0;
        }
        let mut inow = 1i32;

        //--retrieve nuclide information
        self.naps = nint(a[inow + 5]);
        let awri = a[inow + 12];
        self.ap = a[inow + 7];
        let aw = AMASSN * awri;
        self.ra = RC1 * pow(aw, THIRD) + RC2;
        if self.naps == 1 {
            self.ra = self.ap;
        }
        self.spi = a[inow + 6];
        let den = 4.0 * self.spi + 2.0;
        self.nls = nint(a[inow + 10]);

        //--calculate wave number(k),rho and rhocap at energy (e)
        self.arat = awri / (awri + 1.0);
        let k = self.cwaven * self.arat * sqrt(e.abs());
        let pifac = PI / (k * k);
        let rho = k * self.ra;
        let rhoc = k * self.ap;
        inow += 12;

        //--loop over l states
        for _l in 1..=self.nls {
            let nrs = nint(a[inow + 5]);
            let ll = nint(a[inow + 2]);
            let qx = a[inow + 1];
            let lrx = nint(a[inow + 3]);
            let (mut se, mut pe) = (0.0, 0.0);
            efacts(ll, rho, &mut se, &mut pe);
            let mut pec = 0.0;
            if lrx != 0 {
                let rhop = self.cwaven * self.arat * sqrt((e + qx).abs()) * self.ra;
                let mut sec = 0.0;
                efacts(ll, rhop, &mut sec, &mut pec);
            }
            let mut phi = 0.0;
            efacphi(ll, rhoc, &mut phi);
            let cos2p = 1.0 - cos(2.0 * phi);
            let sin2p = sin(2.0 * phi);
            let mut sum = 0.0;
            let fl = ll as f64;
            self.ajmin = ((self.spi - fl).abs() - half).abs();
            let ajmax = self.spi + fl + half;
            self.nj = nint(ajmax - self.ajmin + 1.0);
            let mut aj = self.ajmin;
            for i in 1..=self.nj as usize {
                gj[i] = (2.0 * aj + 1.0) / den;
                aj += 1.0;
                sum += gj[i];
            }
            self.diff = 2.0 * fl + 1.0 - sum;
            for ii in 1..=2 {
                for i in 1..=self.nj as usize {
                    sigj[i][ii] = 0.0;
                }
            }
            inow += 6;
            let mut inn = inow + nrs * 6;

            //--loop over all resonances
            for _i in 1..=nrs {
                let er = a[inow];
                let j = nint(a[inow + 1] - self.ajmin + 1.0) as usize;
                let gn = a[inow + 3];
                let gg = a[inow + 4];
                let gf = a[inow + 5];
                let ser = a[inn];
                let per = a[inn + 1];
                let rper = 1.0 / per;
                let gc = a[inn + 2];
                inn += 3;
                inow += 6;
                let erp = er + gn * (ser - se) * rper / 2.0;
                let edelt = e - erp;
                let gne = gn * pe * rper;
                let gx = gg + gf;
                let mut gtt = gne + gx;
                gtt = gtt + gc * pec;
                let x = 2.0 * edelt / gtt;
                let mut comfac = 2.0 * gne / gtt / (1.0 + x * x);
                sigj[j][1] += comfac;
                sigj[j][2] += comfac * x;
                comfac = comfac * gj[j] / gtt;
                sigp[3] += comfac * gf;
                sigp[4] += comfac * gg;
            }
            for j in 1..=self.nj as usize {
                let add = gj[j] * (powc(cos2p - sigj[j][1], 2) + powc(sin2p + sigj[j][2], 2));
                sigp[2] += add;
            }
            sigp[2] = sigp[2] + 2.0 * self.diff * cos2p;
            inow = inn;
        }

        //--construct the final cross sections
        sigp[2] = sigp[2] * pifac;
        sigp[3] = sigp[3] * 2.0 * pifac;
        sigp[4] = sigp[4] * 2.0 * pifac;
        sigp[1] = sigp[2] + sigp[3] + sigp[4];
    }

    /// Multilevel Breit-Wigner contributions at energy `e` for one
    /// resonance (`a` holds its 6 parameters, `aa` the shift, penetration
    /// and competitive factors).
    pub(super) fn ssmlbw(&mut self, e: f64, sigp: &mut [f64; 5], a: &[f64; 7], aa: &[f64; 4]) {
        let mut sigj = [[0.0f64; 3]; 11];

        //-initialize
        for i in 1..=4 {
            sigp[i] = 0.0;
        }

        //--compute cross sections for this energy
        let k = self.cwaven * self.arat * sqrt(e.abs());
        let pifac = PI / (k * k);
        let rho = k * self.ra;
        let rhoc = k * self.ap;

        //--calculate shift and penetration factors at cross section energy
        let (mut se, mut pe) = (0.0, 0.0);
        efacts(self.ll, rho, &mut se, &mut pe);
        let pec = 0.0;
        let mut phi = 0.0;
        efacphi(self.ll, rhoc, &mut phi);
        let cos2p = 1.0 - cos(2.0 * phi);
        let sin2p = sin(2.0 * phi);

        //--retrieve resonance pararameters
        let er = a[1];
        let j = nint(a[2] - self.ajmin + 1.0) as usize;
        let gn = a[4];
        let gg = a[5];
        let gf = a[6];
        let ser = aa[1];
        let per = aa[2];
        let rper = 1.0 / per;
        let gc = aa[3];
        let erp = er + gn * (ser - se) * rper / 2.0;
        let edelt = e - erp;

        //--calculate the neutron widths at e
        let gne = gn * pe * rper;
        let gx = gg + gf;
        let mut gtt = gne + gx;
        gtt = gtt + gc * pec;
        let x = 2.0 * edelt / gtt;

        //--common calculational factor
        let mut comfac = 2.0 * gne / gtt / (1.0 + x * x);

        //--elastic components
        sigj[j][1] += comfac;
        sigj[j][2] += comfac * x;
        comfac = comfac * self.gj[j] / gtt;

        //--fission
        sigp[3] += comfac * gf;

        //--capture
        sigp[4] += comfac * gg;

        //--complete cross sections
        for j in 1..=self.nj as usize {
            sigp[2] = sigp[2] + self.gj[j] * (powc(cos2p - sigj[j][1], 2) + powc(sin2p + sigj[j][2], 2));
        }
        sigp[2] = sigp[2] + 2.0 * self.diff * cos2p;
        sigp[2] = sigp[2] * pifac;
        sigp[3] = sigp[3] * 2.0 * pifac;
        sigp[4] = sigp[4] * 2.0 * pifac;
        sigp[1] = sigp[2] + sigp[3] + sigp[4];
    }

    /// Single-level Breit-Wigner cross sections at energy `e` for one
    /// resonance.
    pub(super) fn ssslbw(&mut self, e: f64, sigp: &mut [f64; 5], a: &[f64; 7], aa: &[f64; 4]) {
        //--initialize
        for i in 1..=4 {
            sigp[i] = 0.0;
        }

        //--retrieve resonance parameters
        let k = self.cwaven * self.arat * sqrt(e.abs());
        let pifac = PI / (k * k);
        let rho = k * self.ra;
        let rhoc = k * self.ap;
        let (mut se, mut pe) = (0.0, 0.0);
        efacts(self.ll, rho, &mut se, &mut pe);
        let pec = 0.0;
        let mut phi = 0.0;
        efacphi(self.ll, rhoc, &mut phi);
        let cos2p = cos(2.0 * phi);
        let sin2p = sin(2.0 * phi);
        let sinsq = powc(sin(phi), 2);
        let spot = (4 * (2 * self.ll + 1)) as f64 * pifac * sinsq;
        let er = a[1];
        let aj = a[2];
        let gn = a[4];
        let gg = a[5];
        let gf = a[6];
        let ser = aa[1];
        let per = aa[2];
        let rper = 1.0 / per;
        let gc = aa[3];
        let gx = gg + gf;
        let gj = (2.0 * aj + 1.0) * self.spifac / 2.0;
        let erp = er + gn * (ser - se) * rper / 2.0;
        let edelt = e - erp;
        let gne = gn * pe * rper;
        let mut gtt = gne + gx;
        gtt = gtt + gc * pec;
        let comfac = pifac * gj * gne / (powc(edelt, 2) + gtt * gtt / 4.0);

        //--compute cross sections for temp=0.
        //--elastic
        sigp[2] = sigp[2] + comfac * (gne * cos2p - 2.0 * gx * sinsq + 2.0 * edelt * sin2p);
        sigp[2] += spot;
        //--fission
        sigp[3] += comfac * gf;
        //--capture
        sigp[4] += comfac * gg;
        //--total
        sigp[1] = sigp[2] + sigp[3] + sigp[4];
    }

    /// Unresolved resonance cross sections (format 1, single-level
    /// Breit-Wigner, energy-dependent parameters).
    pub(super) fn ggunr1(&mut self, e: f64, sigp: &mut [f64; 5], a: &RV, amur: &RM) {
        //--initialize
        for i in 2..=4 {
            sigp[i] = 0.0;
        }
        self.spi = a[1];
        self.ap = a[2];
        self.nls = nint(a[5]);
        let mut nlru2 = 0i32;
        let mut inow = 7i32;
        let mut vl = 0.0f64;
        let mut ps = 0.0f64;
        let mut spot = 0.0f64;

        //--do loop over all l states
        for _l in 1..=self.nls {
            let awri = a[inow];
            let ll = nint(a[inow + 2]);
            let njs = nint(a[inow + 5]);
            self.arat = awri / (awri + 1.0);
            let aw = awri * AMASSN;
            self.ra = RC1 * pow(aw, THIRD) + RC2;
            let cnst = (2.0 * powc(PI, 2)) / powc(self.cwaven * self.arat, 2);
            inow += 6;

            //--do loop over all j states
            for j in 1..=njs {
                let dx = a[inow];
                let aj = a[inow + 1];
                let gnox = a[inow + 2];
                let ggx = a[inow + 3];
                let gfx = a[inow + 4];
                let gxx = a[inow + 5];
                nlru2 += 1;
                let amun = amur[(1, nlru2)];
                let mu = nint(amur[(1, nlru2)]);
                let nu = nint(amur[(2, nlru2)]);
                let lamda = nint(amur[(3, nlru2)]);
                let gj = (2.0 * aj + 1.0) / (4.0 * self.spi + 2.0);
                let e2 = sqrt(e);
                let k = self.arat * e2 * self.cwaven;
                let rho = k * self.ra;
                let rhoc = k * self.ap;

                //--calculate penetrability (vl) and phase shift(ps)
                eunfac(ll, rho, rhoc, amun, &mut vl, &mut ps);
                vl = vl * e2;

                //--calculate potential scattering
                if j == 1 {
                    spot = 4.0 * PI * (2 * ll + 1) as f64 * powc(sin(ps) / k, 2);
                }

                //--compute cross section contributions
                let gnx = gnox * vl;
                self.diff = gxx;
                let den = e * dx;
                let temp = cnst * gj * gnx / den;
                let terg = temp * ggx;
                let ters = temp * gnx;
                let terf = temp * gfx;

                //--calculate fluctuation integrals
                let (mut gs, mut gc, mut gff) = (0.0, 0.0, 0.0);
                egnrl(gnx, gfx, ggx, mu, nu, lamda, &mut gs, self.diff, 1);
                egnrl(gnx, gfx, ggx, mu, nu, lamda, &mut gc, self.diff, 2);
                egnrl(gnx, gfx, ggx, mu, nu, lamda, &mut gff, self.diff, 3);
                gc = gc * terg;
                gff = gff * terf;
                gs = gs * ters;

                //--add interference correction
                let mut add = cnst * gj * 2.0 * gnx * powc(sin(ps), 2);
                add = add / (e * dx);
                gs = gs - add;

                //--cross sections
                sigp[2] += gs;
                sigp[3] += gff;
                sigp[4] += gc;
                inow += 6;
            }
            sigp[2] += spot;
        }

        //--calculate total
        sigp[1] = sigp[2] + sigp[3] + sigp[4];
    }
}

/// Phase shift.
pub(super) fn efacphi(l: i32, rho: f64, phi: &mut f64) {
    let test = 1.0e-6f64;
    let r2 = rho * rho;
    if l == 0 {
        *phi = rho;
    } else if l == 1 {
        *phi = rho - atan(rho);
    } else if l == 2 {
        *phi = rho - atan(3.0 * rho / (3.0 - r2));
        if (*phi / rho) < test {
            *phi = 0.0;
        }
    } else if l == 3 {
        *phi = rho - atan((15.0 * rho - rho * r2) / (15.0 - 6.0 * r2));
        if (*phi / rho) < test {
            *phi = 0.0;
        }
    } else {
        let r4 = r2 * r2;
        let top = 105.0 * rho - 10.0 * r2 * rho;
        let bot = 105.0 - 45.0 * r2 + r4;
        *phi = rho - atan(top / bot);
        if (*phi / rho) < test {
            *phi = 0.0;
        }
    }
}

/// Penetration and shift factors. For l above 4 the outputs keep their
/// values (as in the Fortran).
pub(super) fn efacts(l: i32, rho: f64, se: &mut f64, pe: &mut f64) {
    let r2 = rho * rho;
    if l == 0 {
        *se = 0.0;
        *pe = rho;
    } else if l == 1 {
        let den = 1.0 + r2;
        *pe = r2 * rho / den;
        *se = -1.0 / den;
    } else if l == 2 {
        let r4 = r2 * r2;
        let den = 3.0 * r2 + r4 + 9.0;
        *pe = r4 * rho / den;
        *se = -(18.0 + 3.0 * r2) / den;
    } else if l == 3 {
        let r4 = r2 * r2;
        let r6 = r4 * r2;
        let den = 225.0 + 45.0 * r2 + 6.0 * r4 + r6;
        *pe = r6 * rho / den;
        *se = -(675.0 + 90.0 * r2 + 6.0 * r4) / den;
    } else if l == 4 {
        let r4 = r2 * r2;
        let r6 = r4 * r2;
        let r8 = r4 * r4;
        let den = 11025.0 + 1575.0 * r2 + 135.0 * r4 + 10.0 * r6 + r8;
        *pe = r8 * rho / den;
        *se = -(44100.0 + 4725.0 * r2 + 270.0 * r4 + 10.0 * r6) / den;
    }
}

/// Penetrability factor (vl) and phase shift (ps) for the unresolved range.
pub(super) fn eunfac(l: i32, rho: f64, rhoc: f64, amun: f64, vl: &mut f64, ps: &mut f64) {
    let r2 = rho * rho;
    if l == 0 {
        *vl = amun;
        *ps = rhoc;
    } else if l == 1 {
        *vl = amun * r2 / (1.0 + r2);
        *ps = rhoc - atan(rhoc);
    } else if l == 2 {
        let r4 = r2 * r2;
        *vl = amun * r4 / (9.0 + 3.0 * r2 + r4);
        *ps = rhoc - atan(3.0 * rhoc / (3.0 - rhoc * rhoc));
    }
}

/// `qw(10,4)` of `egnrl`, column-major.
#[rustfmt::skip]
const QW: [f64; 40] = [
    1.1120413e-1, 2.3546798e-1, 2.8440987e-1,
    2.2419127e-1, 0.10967668e0, 0.030493789e0,
    0.0042930874e0, 2.5827047e-4, 4.9031965e-6,
    1.4079206e-8, 0.033773418e0, 0.079932171e0,
    0.12835937e0, 0.17652616e0, 0.21347043e0,
    0.21154965e0, 0.13365186e0, 0.022630659e0,
    1.6313638e-5, 2.745383e-31, 3.3376214e-4,
    0.018506108e0, 0.12309946e0, 0.29918923e0,
    0.33431475e0, 0.17766657e0, 0.042695894e0,
    4.0760575e-3, 1.1766115e-4, 5.0989546e-7,
    1.7623788e-3, 0.021517749e0, 0.080979849e0,
    0.18797998e0, 0.30156335e0, 0.29616091e0,
    0.10775649e0, 2.5171914e-3, 8.9630388e-10,
    0.0e0,
];

/// `qp(10,4)` of `egnrl`, column-major.
#[rustfmt::skip]
const QP: [f64; 40] = [
    3.0013465e-3, 7.8592886e-2, 4.3282415e-1,
    1.3345267e0, 3.0481846e0, 5.8263198e0,
    9.9452656e0, 1.5782128e1, 23.996824e0,
    36.216208e0, 1.3219203e-2, 7.2349624e-2,
    0.19089473e0, 0.39528842e0, 0.74083443e0,
    1.3498293e0, 2.5297983e0, 5.2384894e0,
    13.821772e0, 75.647525e0, 1.0004488e-3,
    0.026197629e0, 0.14427472e0, 0.44484223e0,
    1.0160615e0, 1.9421066e0, 3.3150885e0,
    5.2607092e0, 7.9989414e0, 12.072069e0,
    0.013219203e0, 0.072349624e0, 0.19089473e0,
    0.39528842e0, 0.74083443e0, 1.3498293e0,
    2.5297983e0, 5.2384894e0, 13.821772e0,
    75.647525e0,
];

#[inline]
fn qw(j: i32, m: i32) -> f64 {
    QW[(j - 1) as usize + 10 * (m - 1) as usize]
}
#[inline]
fn qp(j: i32, m: i32) -> f64 {
    QP[(j - 1) as usize + 10 * (m - 1) as usize]
}

/// Fluctuation integrals for unresolved resonances.
pub(super) fn egnrl(
    galpha: f64,
    gbeta: f64,
    gamma: f64,
    mu: i32,
    nu: i32,
    lamda: i32,
    s: &mut f64,
    df: f64,
    id: i32,
) {
    let zero = 0.0f64;
    *s = 0.0;
    if galpha <= zero {
        return;
    }
    if gamma <= zero {
        return;
    }
    if gbeta < zero {
        return;
    }
    if gbeta > zero && df < zero {
        return;
    }

    if gbeta == zero && df == zero {
        if id == 1 {
            for j in 1..=10 {
                *s = *s + qw(j, mu) * qp(j, mu) * qp(j, mu) / (galpha * qp(j, mu) + gamma);
            }
        } else if id == 2 {
            for j in 1..=10 {
                *s = *s + qw(j, mu) * qp(j, mu) / (galpha * qp(j, mu) + gamma);
            }
        }
        return;
    }

    if gbeta == zero && df > zero {
        if id == 1 {
            for j in 1..=10 {
                let xj = qp(j, mu);
                for k in 1..=10 {
                    *s = *s + qw(j, mu) * qw(k, lamda) * xj * xj / (galpha * xj + gamma + df * qp(k, lamda));
                }
            }
        } else if id == 2 {
            for j in 1..=10 {
                let xj = qp(j, mu);
                for k in 1..=10 {
                    *s = *s + qw(j, mu) * qw(k, lamda) * xj / (galpha * xj + gamma + df * qp(k, lamda));
                }
            }
        }
        return;
    }

    if gbeta > zero && df == 0.0 {
        if id == 1 {
            for j in 1..=10 {
                let xj = qp(j, mu);
                for k in 1..=10 {
                    *s = *s + qw(j, mu) * qw(k, nu) * xj * xj / (galpha * xj + gbeta * qp(k, nu) + gamma);
                }
            }
        } else if id == 2 {
            for j in 1..=10 {
                let xj = qp(j, mu);
                for k in 1..=10 {
                    *s = *s + qw(j, mu) * qw(k, nu) * xj / (galpha * xj + gbeta * qp(k, nu) + gamma);
                }
            }
        } else if id == 3 {
            for j in 1..=10 {
                for k in 1..=10 {
                    *s = *s
                        + qw(j, mu) * qw(k, nu) * qp(j, mu) * qp(k, nu)
                            / (galpha * qp(j, mu) + gbeta * qp(k, nu) + gamma);
                }
            }
        }
        return;
    }

    if gbeta > zero && df > zero {
        if id == 1 {
            for j in 1..=10 {
                let xj = qp(j, mu);
                for k in 1..=10 {
                    for l in 1..=10 {
                        *s = *s
                            + qw(j, mu) * qw(k, nu) * qw(l, lamda) * xj * xj
                                / (galpha * xj + gbeta * qp(k, nu) + gamma + df * qp(l, lamda));
                    }
                }
            }
        } else if id == 2 {
            for j in 1..=10 {
                for k in 1..=10 {
                    for l in 1..=10 {
                        *s = *s
                            + qw(j, mu) * qw(k, nu) * qw(l, lamda) * qp(j, mu)
                                / (galpha * qp(j, mu) + gbeta * qp(k, nu) + gamma + df * qp(l, lamda));
                    }
                }
            }
        } else if id == 3 {
            for j in 1..=10 {
                for k in 1..=10 {
                    for l in 1..=10 {
                        *s = *s
                            + qw(j, mu) * qw(k, nu) * qw(l, lamda) * qp(j, mu) * qp(k, nu)
                                / (galpha * qp(j, mu) + gbeta * qp(k, nu) + gamma + df * qp(l, lamda));
                    }
                }
            }
        }
    }
}

/// Invert the complex matrix a+ib (Frobenius-Schur): c+id is the
/// inverse. `ethrinv` changes `a`, as in the Fortran. When the real part
/// is singular, `d` keeps its values.
pub(super) fn efrobns(a: &mut M3, b: &M3, c: &mut M3, d: &mut M3) {
    let mut q: M3 = [[0.0; 4]; 4];
    for i in 1..=3 {
        for j in 1..=3 {
            c[i][j] = a[i][j];
        }
    }
    let mut ind = 0;
    ethrinv(a, 3, &mut ind);
    if ind != 1 {
        eabcmat(a, b, &mut q);
        eabcmat(b, &q, d);
        for i in 1..=3 {
            for j in 1..=3 {
                c[i][j] = c[i][j] + d[i][j];
            }
        }
        ethrinv(c, 3, &mut ind);
        eabcmat(&q, c, d);
        for i in 1..=3 {
            for j in 1..=3 {
                d[i][j] = -d[i][j];
            }
        }
    }
}

/// Invert a symmetric matrix in place.
pub(super) fn ethrinv(d: &mut M3, n: usize, kimerr: &mut i32) {
    let zero = 0.0f64;
    let uno = 1.0f64;
    let mut s = [0.0f64; 4];
    *kimerr = 0;
    for j in 1..=n {
        for i in 1..=j {
            d[i][j] = -d[i][j];
            d[j][i] = d[i][j];
        }
        d[j][j] = uno + d[j][j];
    }
    for lr in 1..=n {
        let fooey = uno - d[lr][lr];
        if fooey == zero {
            *kimerr = 1;
            return;
        }
        d[lr][lr] = uno / fooey;
        for j in 1..=n {
            s[j] = d[lr][j];
            if j != lr {
                d[j][lr] = d[j][lr] * d[lr][lr];
                d[lr][j] = d[j][lr];
            }
        }
        for j in 1..=n {
            if j != lr {
                for i in 1..=j {
                    if i != lr {
                        d[i][j] = d[i][j] + d[i][lr] * s[j];
                        d[j][i] = d[i][j];
                    }
                }
            }
        }
    }
}

/// Matrix product c = a b.
pub(super) fn eabcmat(a: &M3, b: &M3, c: &mut M3) {
    for i in 1..=3 {
        for j in 1..=3 {
            c[i][j] = 0.0;
            for k in 1..=3 {
                c[i][j] = c[i][j] + a[i][k] * b[k][j];
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn efacts_l0_l1() {
        let (mut se, mut pe) = (9.0, 9.0);
        efacts(0, 0.5, &mut se, &mut pe);
        assert_eq!((se, pe), (0.0, 0.5));
        efacts(1, 0.5, &mut se, &mut pe);
        assert_eq!(pe, 0.25 * 0.5 / 1.25);
        assert_eq!(se, -1.0 / 1.25);
    }

    #[test]
    fn efrobns_inverts() {
        // (a + i b) (c + i d) = identity for a well-conditioned matrix
        let a0: M3 = [[0.0; 4], [0.0, 2.0, 0.1, 0.2], [0.0, 0.1, 3.0, 0.3], [0.0, 0.2, 0.3, 4.0]];
        let b: M3 = [[0.0; 4], [0.0, 0.5, 0.1, 0.0], [0.0, 0.1, 0.4, 0.2], [0.0, 0.0, 0.2, 0.3]];
        let mut a = a0;
        let mut c: M3 = [[0.0; 4]; 4];
        let mut d: M3 = [[0.0; 4]; 4];
        efrobns(&mut a, &b, &mut c, &mut d);
        for i in 1..=3 {
            for j in 1..=3 {
                let mut re = 0.0;
                let mut im = 0.0;
                for k in 1..=3 {
                    re += a0[i][k] * c[k][j] - b[i][k] * d[k][j];
                    im += a0[i][k] * d[k][j] + b[i][k] * c[k][j];
                }
                let want = if i == j { 1.0 } else { 0.0 };
                assert!((re - want).abs() < 1e-12, "re {} {} {}", i, j, re);
                assert!(im.abs() < 1e-12, "im {} {} {}", i, j, im);
            }
        }
    }

    #[test]
    fn efacphi_hard_sphere_phases() {
        let mut phi = 0.0;
        efacphi(0, 0.7, &mut phi);
        assert_eq!(phi, 0.7);
        efacphi(1, 0.7, &mut phi);
        assert_eq!(phi, 0.7 - atan(0.7));
        // phi_l = rho - atan(...) is of order rho**(2l+1): below the cut-off
        // the Fortran sets it to zero.
        for l in 2..=4 {
            efacphi(l, 1e-4, &mut phi);
            assert_eq!(phi, 0.0, "l={}", l);
            // small but not zero at rho=1, and smaller for higher l
            let mut lower = 0.0;
            efacphi(l - 1, 1.0, &mut lower);
            efacphi(l, 1.0, &mut phi);
            assert!(phi > 0.0 && phi < lower, "l={} phi={}", l, phi);
        }
    }

    #[test]
    fn efacts_limits() {
        // shift factor -l at rho=0; penetrability -> rho for large rho
        for l in 0..=4 {
            let (mut se, mut pe) = (9.0, 9.0);
            efacts(l, 0.0, &mut se, &mut pe);
            assert_eq!(se, -(l as f64), "l={}", l);
            assert_eq!(pe, 0.0);
            efacts(l, 1e4, &mut se, &mut pe);
            assert!((pe / 1e4 - 1.0).abs() < 1e-6, "l={} pe={}", l, pe);
            assert!(se.abs() < 1e-3, "l={} se={}", l, se);
        }
        // above l=4 the outputs keep their values
        let (mut se, mut pe) = (9.0, 8.0);
        efacts(5, 0.5, &mut se, &mut pe);
        assert_eq!((se, pe), (9.0, 8.0));
    }

    #[test]
    fn eunfac_agrees_with_efacts_and_efacphi() {
        let (rho, rhoc, amun) = (0.8, 0.6, 2.0);
        for l in 0..=2 {
            let (mut vl, mut ps, mut se, mut pe, mut phi) = (0.0, 0.0, 0.0, 0.0, 0.0);
            eunfac(l, rho, rhoc, amun, &mut vl, &mut ps);
            efacts(l, rho, &mut se, &mut pe);
            efacphi(l, rhoc, &mut phi);
            assert!((vl - amun * pe / rho).abs() < 1e-15, "l={}", l);
            assert!((ps - phi).abs() < 1e-15, "l={}", l);
        }
        let (mut vl, mut ps) = (7.0, 7.0);
        eunfac(3, rho, rhoc, amun, &mut vl, &mut ps);
        assert_eq!((vl, ps), (7.0, 7.0));
    }

    #[test]
    fn quadrature_tables_are_chi_square_moments() {
        // each column of qw sums to 1, and the mean of qp is 1 (chi-square
        // with 1 to 4 degrees of freedom, scaled to mean 1)
        for m in 1..=4 {
            let w: f64 = (1..=10).map(|j| qw(j, m)).sum();
            let mean: f64 = (1..=10).map(|j| qw(j, m) * qp(j, m)).sum();
            assert!((w - 1.0).abs() < 5e-4, "m={} sum={}", m, w);
            assert!((mean - 1.0).abs() < 2e-3, "m={} mean={}", m, mean);
            for j in 1..10 {
                assert!(qp(j, m) < qp(j + 1, m), "qp not increasing at m={} j={}", m, j);
            }
        }
    }

    fn mat(rows: [[f64; 3]; 3]) -> M3 {
        let mut a: M3 = [[0.0; 4]; 4];
        for i in 0..3 {
            for j in 0..3 {
                a[i + 1][j + 1] = rows[i][j];
            }
        }
        a
    }

    #[test]
    fn ethrinv_inverts_symmetric() {
        let a0 = mat([[4.0, 1.0, 0.5], [1.0, 3.0, 0.2], [0.5, 0.2, 2.0]]);
        let mut a = a0;
        let mut ind = 9;
        ethrinv(&mut a, 3, &mut ind);
        assert_eq!(ind, 0);
        let mut p: M3 = [[0.0; 4]; 4];
        eabcmat(&a0, &a, &mut p);
        for i in 1..=3 {
            for j in 1..=3 {
                assert!((p[i][j] - if i == j { 1.0 } else { 0.0 }).abs() < 1e-13);
                assert_eq!(a[i][j], a[j][i]);
            }
        }
        // the 2 x 2 block alone
        let mut b = a0;
        ethrinv(&mut b, 2, &mut ind);
        let det = 4.0 * 3.0 - 1.0;
        assert!((b[1][1] - 3.0 / det).abs() < 1e-15 && (b[1][2] + 1.0 / det).abs() < 1e-15);
        // a zero pivot stops with kimerr=1
        let mut z = mat([[0.0, 1.0, 0.0], [1.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
        ethrinv(&mut z, 3, &mut ind);
        assert_eq!(ind, 1);
    }

    #[test]
    fn eabcmat_product() {
        let a = mat([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]]);
        let i = mat([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);
        let mut c: M3 = [[5.0; 4]; 4];
        eabcmat(&a, &i, &mut c);
        assert_eq!(&c[1..], &a[1..].iter().map(|r| [5.0, r[1], r[2], r[3]]).collect::<Vec<_>>()[..]);
        eabcmat(&a, &a, &mut c);
        assert_eq!((c[1][1], c[2][3], c[3][2]), (30.0, 96.0, 126.0));
    }
}

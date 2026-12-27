//! MF32 (resonance-parameter covariances) without SAMMY: `resprx`,
//! `rdumrd2`, `rskiprp`, `rpxlc0`, `rpxlc12`, `rpxlc2`, `rpxunr`, `rpendf`,
//! `rpxgrp`, `resprp` (the old method, `irespr=0`) and `rescon`.
//!
//! The Fortran module arrays `cff` to `utt` are the fields of the same
//! names. The work arrays keep the Fortran sizes (`maxe`, `mxnpar`,
//! `ngmax`); Rust gives zero pages without touching them.

use super::resfun::{efacphi, efacts, ml_lists, rm_sums};
use super::{Errorr, SLACK};
use crate::endf::Ctx;
use crate::farr::{R3, RM, RV};
use crate::ffmt;
use crate::fmath::{exp, ipow, log, nint, pow, powc, sqrt};
use crate::util::physics::{AMASSN, AMU, EV, HBAR, PI};
use crate::util::sigfig;

const NGMAX: usize = 2501;
const MAXE: usize = 600000;
const RC1: f64 = 0.123e0;
const RC2: f64 = 0.08e0;
const THIRD: f64 = 0.333333333e0;
/// `isammy` of the Fortran (sammy processing on).
const ISAMMY: i32 = 1;

/// Index of `gsig(j,k)` in a `gsig(4,ngmax)` slice.
#[inline]
fn gi(j: i32, k: i32) -> usize {
    (j - 1) as usize + 4 * (k - 1) as usize
}

/// Fortran `i1`, `i3`, ... in a message.
fn fi(v: i32, w: usize) -> String {
    ffmt::i(v, w)
}

impl Errorr {
    /// Prepare the tables of the resonance-parameter contributions to the
    /// coarse-group covariances.
    pub(super) fn resprx(&mut self, c: &mut Ctx, nwscr: i32, a: &mut RV, cflx: &RV, csig: &RM) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let mxlru2 = 100usize;
        let mut amur = RM::new(3, mxlru2 + SLACK);
        let ngn = self.ngn;

        //--initialize
        self.nresg = 0;
        self.ifresr = 0;
        self.ifunrs = 0;
        self.nscr6 = 0;
        let mut indx = 0usize;
        let iscr = 1i32;
        if self.mfcov == 33 && self.mf32 != 0 {
            c.repoz(self.nendf);
            c.tpidio(self.nendf, 0, 0, &mut a.at(iscr), &mut nb, &mut nw);
            let nngn = ngn * (ngn + 1) / 2;
            for ig in 1..=nngn {
                self.cff[ig] = 0.0;
                self.cee[ig] = 0.0;
                self.cgg[ig] = 0.0;
                self.ctt[ig] = 0.0;
                self.uff[ig] = 0.0;
                self.ugg[ig] = 0.0;
                self.uee[ig] = 0.0;
                self.utt[ig] = 0.0;
            }
            let nngn = ngn * ngn;
            for ig in 1..=nngn {
                self.cfg[ig] = 0.0;
                self.cef[ig] = 0.0;
                self.ceg[ig] = 0.0;
                self.ufg[ig] = 0.0;
                self.uef[ig] = 0.0;
                self.ueg[ig] = 0.0;
            }
            self.nscr6 = 16;
            if self.nendf < 0 {
                self.nscr6 = -self.nscr6;
            }
            c.openz(self.nscr6, 1);
            c.repoz(self.nscr6);
            self.rdumrd2(c, a, &mut amur, mxlru2 as i32);
            c.repoz(self.nscr6);

            //--start reading the covariance files
            c.findf(self.matd, 32, 151, self.nendf);
            c.contio(self.nendf, 0, 0, &mut a.at(iscr), &mut nb, &mut nw);
            self.nis = c.n1h;
        }

        // iest and ieed are locals of the Fortran without an initial value
        let mut iest = 0i32;
        let mut ieed = 0i32;

        //--loop over isotopes
        let nis = self.nis;
        for isrr in 1..=nis {
            self.isrr = isrr;
            c.contio(self.nendf, 0, 0, &mut a.at(iscr), &mut nb, &mut nw);
            self.abn = c.c2h;
            self.lfw = c.l2h;
            let ner = c.n1h;

            //--loop over energy ranges
            // the Fortran DO variable is the module variable ier, which
            // rpxsamm sets to 1; the trip count is fixed at the start
            self.ier = 1;
            for _trip in 1..=ner {
                indx += 1;
                c.io.se(&format!("\n Energy range : {}/{}", fi(self.ier, 5), fi(ner, 5)));
                c.contio(self.nendf, 0, 0, &mut a.at(iscr), &mut nb, &mut nw);
                self.elr = c.c1h;
                self.ehr = c.c2h;
                self.ehg = self.ehr;
                self.elg = self.elr;
                let mut ip1 = 0;
                let mut ip2 = 0;
                for i in 2..=ngn + 1 {
                    let ee = self.egn[i];
                    if ip1 == 0 && ee > self.elr {
                        ip1 = 1;
                        self.elg = self.egn[i - 1];
                        iest = i - 1;
                    }
                    if ip2 == 0 && ee >= self.ehr {
                        ip2 = 1;
                        self.ehg = self.egn[i];
                        ieed = i - 1;
                    }
                }
                if self.elg >= self.ehr {
                    ieed = 0;
                }
                self.lru = c.l1h;
                self.lrf = c.l2h;
                self.nro = c.n1h;
                self.naps = c.n2h;
                let (lru, lrf) = (self.lru, self.lrf);
                let ok = (lru == 1 && (1..=3).contains(&lrf))
                    || (lru == 1 && (1..=7).contains(&lrf))
                    || (lru == 2 && (1..=2).contains(&lrf));
                if !ok {
                    let strng2 = format!("lrf={}  lru={}", fi(lrf, 4), fi(lru, 4));
                    c.error("resprx", "illegal or no coding data structure in mf32", &strng2);
                }
                if self.nro != 0 {
                    let strng2 = format!("nro={}", fi(self.nro, 4));
                    c.error("resprx", "illegal or unrecognized data structure in mf32", &strng2);
                }
                if lrf == 7 && ISAMMY == 0 {
                    c.error("resprx", "cannot handle lrf=7 RML resonance representation", "with isammy=0");
                }
                c.contio(self.nendf, 0, 0, &mut a.at(iscr), &mut nb, &mut nw);
                self.spi = c.c1h;
                self.spifac = 1.0 / (2.0 * self.spi + 1.0);
                self.ap = c.c2h;
                self.lcomp = c.l2h;
                if lrf != 7 {
                    self.nls = self.nlspepi[indx];
                    if c.n1h > self.nls {
                        c.error("resprx", "mf2/mf32 l-state mis-match", "probable evaluation file error");
                    } else if c.n1h < self.nls {
                        let strng1 = format!("mf2 nls={}, but mf32 nls={}", fi(self.nls, 1), fi(c.n1h, 1));
                        c.mess("resprx", &strng1, "continue with partial urr covariance data");
                        self.nls = c.n1h;
                    }
                } else {
                    self.nls = c.n1h;
                }

                //--Scattering radius uncertainty processing.  May be no data,
                //  may be data on file, may be user data.
                self.isr = c.n2h;
                let nls = self.nls.max(0) as usize;
                if lrf != 7 {
                    if self.isr == 1 {
                        let jscr = iscr + 6;
                        if lrf == 1 || lrf == 2 {
                            c.contio(self.nendf, 0, 0, &mut a.at(jscr), &mut nb, &mut nw);
                            if self.isru == 0 {
                                self.dap = a[jscr + 1];
                            } else {
                                self.dap = self.ap * self.dap;
                            }
                            for i in 1..=nls {
                                self.dap3[i] = self.dap;
                            }
                        } else if lrf == 3 {
                            c.listio(self.nendf, 0, 0, &mut a.at(jscr), &mut nb, &mut nw);
                            let mls;
                            if self.isru == 0 {
                                mls = nint(a[jscr + 4]);
                                self.dap = a[jscr + 6];
                            } else {
                                mls = 1;
                                self.dap = self.ap * self.dap;
                            }
                            let nlsi = self.nls;
                            if mls == 1 {
                                for i in 1..=nls {
                                    self.dap3[i] = self.dap;
                                }
                            } else if mls > 1 && mls == nlsi + 1 {
                                for i in 1..=nls {
                                    self.dap3[i] = a[jscr + 6 + i as i32];
                                }
                            } else if mls > 1 && mls < nlsi + 1 {
                                for i in 1..=(mls - 1) as usize {
                                    self.dap3[i] = a[jscr + 6 + i as i32];
                                }
                                for i in mls as usize..=nls {
                                    self.dap3[i] = self.dap;
                                }
                            } else {
                                let strng1 = format!("mls={}, nls={}are inconsistent", fi(mls, 1), fi(nlsi, 1));
                                let strng2 = "will ignore scattering radius uncertainty";
                                c.mess("resprx", &strng1, strng2);
                                self.isr = 0;
                                self.dap = 0.0;
                            }
                        } else {
                            let strng1 = format!("not ready for isr=1, lrf={}", fi(lrf, 1));
                            c.error("resprx", &strng1, " ");
                        }
                    } else if self.isr == 0 && self.isru != 0 {
                        self.isr = 1;
                        self.dap = self.ap * self.dap;
                        if self.nls > 0 {
                            for i in 1..=nls {
                                self.dap3[i] = self.dap;
                            }
                        }
                    } else if self.isr != 0 {
                        let strng1 = format!(" illegal isr{}", fi(self.isr, 12));
                        c.error("resprx", &strng1, " ");
                    }
                    if self.isr != 0 && self.isru != 0 {
                        let strng1 = "user override for scattering radius uncertainty";
                        let strng2 = format!("use DAP ={}*AP for all L", ffmt::f(self.dap / self.ap, 6, 3));
                        c.mess("resprx", strng1, &strng2);
                    }
                } else if lrf == 7 && (self.isr != 0 || self.isru != 0) {
                    c.mess("resprx", "scat. radius unc not ready for lrf=7", " ");
                }

                self.lptr = iscr + 6;

                //--Unresolved
                if self.lru == 2 {
                    self.rpxunr(c, a, &amur, iest, ieed, nwscr, cflx);

                //--Resolved with sammy method
                } else if self.nmtres > 0 {
                    self.rpxsamm(c, nwscr, a, cflx, csig);

                //--Resolved with errorj method
                } else {
                    if self.lcomp == 0 {
                        self.rpxlc0(c, nwscr, a, cflx);
                    } else if self.lcomp == 1 || self.lcomp == 2 {
                        self.rpxlc12(c, nwscr, a, iest, ieed, cflx);
                    }
                }
                self.ier += 1;
            }
        }
        self.isrr = nis.max(0) + 1;
        c.closz(self.nscr6);
    }

    /// Resolved resonances, lru=1, lcomp=0.
    fn rpxlc0(&mut self, c: &mut Ctx, nwscr: i32, a: &mut RV, cflx: &RV) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let maxnls = 10usize;
        let half = 0.5e0f64;
        let zero = 0.0f64;
        let ngn = self.ngn;
        let mut istloc = [0i32; 11];
        let mut sig = RM::new(MAXE, 5);
        let mut gsig = R3::new(4, NGMAX, 6);
        let mut sens = R3::new(4, 6, NGMAX);
        let mut sig1 = [0.0f64; 5];
        let mut cov = [[0.0f64; 6]; 6];
        let mut ag = [0.0f64; 7];
        let mut aa = [0.0f64; 4];
        let mut aa2 = [0.0f64; 4];
        let mut strng2 = " ".repeat(60);
        let mut lneger = false;

        if self.isr != 0 {
            c.mess("rpxlc0", "lcomp=0, scattering radius uncertainty is not included", " ");
        }

        //--resolved resonance parameters (lru=1)
        //--compatible resolved resonance subsection format (lcomp=0)
        if self.nls as usize > maxnls {
            let s2 = format!("nls={}  maxnls={}", fi(self.nls, 8), fi(maxnls as i32, 8));
            c.error("rpxlc0", "storage exceeded.", &s2);
        }
        for nl in 1..=self.nls.max(0) as usize {
            istloc[nl] = self.lptr;
            c.listio(self.nendf, 0, 0, &mut a.at(self.lptr), &mut nb, &mut nw);
            self.lptr += nw;
            if nb > 0 {
                if (self.lptr + nb - 1) > nwscr {
                    let s2 = format!("need {} words but only {} allocated", fi(self.lptr + nb - 1, 7), fi(nwscr, 7));
                    c.error("rpxlc0", "scr storage exceeded", &s2);
                }
                while nb != 0 {
                    c.moreio(self.nendf, 0, 0, &mut a.at(self.lptr), &mut nb, &mut nw);
                    self.lptr += nw;
                }
            }
        }

        //--loop over l states
        for nl in 1..=self.nls.max(0) as usize {
            let iloc = istloc[nl];
            let awri = a[iloc];
            self.ll = nint(a[iloc + 2]);
            let nrs = nint(a[iloc + 5]);
            self.arat = awri / (awri + 1.0);
            let aw = AMASSN * awri;
            self.ra = RC1 * pow(aw, THIRD) + RC2;
            self.ral = self.ra;
            self.apl = self.ap;
            if self.naps == 1 {
                self.ral = self.apl;
                self.ra = self.ap;
            }
            if self.lrf == 2 {
                let mut sum = 0.0;
                let den = 4.0 * self.spi + 2.0;
                let fl = self.ll as f64;
                self.ajmin = ((self.spi - fl).abs() - half).abs();
                let ajmax = self.spi + fl + half;
                self.nj = nint(ajmax - self.ajmin + 1.0);
                let mut aj = self.ajmin;
                for i in 1..=10.min(self.nj).max(0) as usize {
                    self.gj[i] = (2.0 * aj + 1.0) / den;
                    aj += 1.0;
                    sum += self.gj[i];
                }
                self.diff = 2.0 * fl + 1.0 - sum;
            }
            let mut inow = iloc + 6;

            //--loop over all resonances
            for nr in 1..=nrs {
                let er = a[inow].abs();
                let rho = self.cwaven * self.arat * sqrt(er) * self.ral;
                let (mut ser, mut per) = (0.0, 0.0);
                efacts(self.ll, rho, &mut ser, &mut per);
                aa[1] = ser;
                aa[2] = per;
                aa[3] = 0.0;

                for ig in 1..=ngn {
                    for j in 1..=6 {
                        for i in 1..=4 {
                            gsig[(i, ig, j)] = 0.0;
                            sens[(i, j, ig)] = 0.0;
                        }
                    }
                }

                for lp in 1..=6i32 {
                    for j in 1..=6 {
                        ag[j] = a[inow + j as i32 - 1];
                    }
                    aa2[1..=3].copy_from_slice(&aa[1..=3]);
                    if lp == 2 {
                        if ag[1] < zero {
                            ag[1] = ag[1] * 1.0001e0;
                            lneger = false;
                        } else {
                            let mut ig1 = 1;
                            while ig1 <= ngn {
                                if ag[1] >= self.egn[ig1] && ag[1] < self.egn[ig1 + 1] {
                                    break;
                                }
                                ig1 += 1;
                            }
                            let e1 = ag[1] * 1.0001e0;
                            let mut ig2 = ig1;
                            while ig2 <= ngn {
                                if e1 >= self.egn[ig2] && e1 < self.egn[ig2 + 1] {
                                    break;
                                }
                                ig2 += 1;
                            }
                            if ig1 == ig2 {
                                ag[1] = e1;
                                lneger = false;
                            } else {
                                ag[1] = ag[1] * 0.9999e0;
                                lneger = true;
                            }
                        }
                        let rho = self.cwaven * self.arat * sqrt(ag[1].abs()) * self.ral;
                        efacts(self.ll, rho, &mut ser, &mut per);
                        aa2[1] = ser;
                        aa2[2] = per;
                    } else if lp == 3 {
                        continue;
                    } else if (4..=6).contains(&lp) {
                        if ag[lp as usize] == 0.0 {
                            continue;
                        }
                        ag[lp as usize] = ag[lp as usize] * 1.01e0;
                        ag[3] = ag[4] + ag[5] + ag[6];
                    }
                    let mut e1 = self.elg;
                    let mut ii = 0i32;
                    let (er1, er2);
                    if nr == 1 {
                        er1 = er / 10.0;
                        er2 = er * 10.0;
                    } else if er <= 1.0e+2 {
                        er1 = er / 4.0;
                        er2 = er * 4.0;
                    } else {
                        er1 = er / 2.5e0;
                        er2 = er * 2.5e0;
                    }
                    let (er3, er4, er5, er6);
                    if lp == 2 {
                        er3 = ag[1].abs() * 0.995e0;
                        er4 = ag[1].abs() * 1.005e0;
                        er5 = ag[1].abs() * 0.9992e0;
                        er6 = ag[1].abs() * 1.0008e0;
                    } else {
                        er3 = er * 0.995e0;
                        er4 = er * 1.005e0;
                        er5 = er * 0.9992e0;
                        er6 = er * 1.0008e0;
                    }
                    let mut first = true;
                    loop {
                        if !first {
                            // 210
                            let ekp = if e1 >= er5 && e1 <= er6 {
                                1.000001e0
                            } else if e1 >= er3 && e1 <= er4 {
                                1.00001e0
                            } else if e1 >= er1 && e1 <= er2 {
                                1.0018e0
                            } else {
                                1.02e0
                            };
                            e1 = e1 * ekp;
                            let ebc = e1 / ekp;
                            if ebc < self.elr && e1 > self.elr {
                                e1 = self.elr;
                            }
                            if ebc < self.ehr && e1 > self.ehr {
                                e1 = self.ehr;
                            }
                        }
                        first = false;
                        // 220
                        if e1 > self.ehg {
                            e1 = self.ehg;
                        }
                        if e1 >= self.elr && e1 <= self.ehr {
                            if self.lrf == 1 {
                                self.ssslbw(e1, &mut sig1, &ag, &aa2);
                            } else if self.lrf == 2 {
                                self.ssmlbw(e1, &mut sig1, &ag, &aa2);
                            } else {
                                let s2 = format!("lrf={} for lcomp=0", fi(self.lrf, 4));
                                c.error("rpxlc0", "not allowed lrf.", &s2);
                            }
                        } else {
                            for i in 1..=4 {
                                sig1[i] = 0.0;
                            }
                        }
                        ii += 1;
                        if ii as usize > MAXE {
                            c.error(
                                "rpxlc0",
                                "number of pointwise xsec of resonance exceeded.",
                                "please increase the maxe parameter.",
                            );
                        }
                        for i in 1..=4 {
                            sig[(ii, i)] = sig1[i as usize];
                        }
                        sig[(ii, 5)] = e1;
                        if e1 >= self.ehg {
                            break;
                        }
                    }
                    // 230
                    let off = gsig.n1 * gsig.n2 * (lp - 1) as usize;
                    let len = gsig.n1 * gsig.n2;
                    let g = &mut gsig.v[off..off + len];
                    self.rpxgrp(c, ngn, &sig, ii, g);
                }

                for ig in 1..=ngn {
                    if gsig[(1, ig, 1)] > zero {
                        for j in 1..=4 {
                            for i in 1..=5 {
                                if gsig[(j, ig, i + 1)] <= zero {
                                    continue;
                                }
                                let mut s = gsig[(j, ig, i + 1)] - gsig[(j, ig, 1)];
                                let ij;
                                if i == 1 {
                                    // Parameter is resonance energy
                                    if lneger {
                                        s = -s;
                                    }
                                    s = 10000.0 * s / er;
                                    ij = 1;
                                } else if i == 2 {
                                    // Parameter is total width (irrelevant)
                                    ij = 5;
                                } else {
                                    // Parameter is width
                                    if a[inow + i] == zero {
                                        continue;
                                    }
                                    s = 100.0 * s / a[inow + i];
                                    ij = i - 1;
                                }
                                if s.abs() >= 1.0e-10 {
                                    sens[(j, ij, ig)] = s * cflx[ig] * self.abn;
                                }
                            }
                        }
                    }
                }
                for j in 1..=5 {
                    for i in 1..=5 {
                        cov[i][j] = 0.0;
                    }
                }

                inow += 6;
                cov[1][1] = a[inow];
                for i in 2..=5 {
                    for j in 2..=i {
                        inow += 1;
                        cov[i][j] = a[inow];
                        cov[j][i] = a[inow];
                    }
                }

                //--check for bad covariance data
                inow += 2;
                if c.iverf == 6 {
                    // For ENDFB/6 only four parameters per resonance
                    let jd = 5;
                    for i in 1..=5 {
                        let id = i as i32;
                        if cov[i][5] != zero {
                            strng2 = format!(
                                " resonance parameters {} and {} at er={}",
                                fi(id, 1),
                                fi(jd, 1),
                                ffmt::e1p(er, 12, 4)
                            );
                            c.error("rpxlc0", "bad covariance data for", &strng2);
                        }
                    }
                }
                for i in 1..=5 {
                    let id = i as i32;
                    let jd = i as i32;
                    if cov[i][i] < zero {
                        strng2 = format!(
                            " resonance parameters {} and {} at er={}",
                            fi(id, 1),
                            fi(jd, 1),
                            ffmt::e1p(er, 12, 4)
                        );
                        c.error("rpxlc0", "bad covariance data for", &strng2);
                    }
                }
                for i in 1..=5 {
                    let id = i as i32;
                    for j in 1..=5 {
                        let jd = j as i32;
                        if cov[i][i] > zero && cov[j][j] > zero {
                            let corr = cov[i][j] / sqrt(cov[i][i] * cov[j][j]);
                            if corr.abs() >= 1.0001e0 {
                                if corr.abs() > 2.0e0 {
                                    strng2 = format!(
                                        " resonance parameters {} and {} at er={}",
                                        fi(id, 1),
                                        fi(jd, 1),
                                        ffmt::e1p(er, 12, 4)
                                    );
                                }
                                c.error("rpxlc0", "bad covariance data for", &strng2);
                            }
                        } else {
                            if cov[i][j] != zero {
                                strng2 = format!(
                                    " resonance parameters {} and {} at er={}",
                                    fi(id, 1),
                                    fi(jd, 1),
                                    ffmt::e1p(er, 12, 4)
                                );
                                c.error("rpxlc0", "bad covariance data for", &strng2);
                            }
                        }
                    }
                }

                let sens_zero = |sens: &R3, i: i32, ig: i32| {
                    sens[(1, i, ig)] == zero
                        && sens[(2, i, ig)] == zero
                        && sens[(3, i, ig)] == zero
                        && sens[(4, i, ig)] == zero
                };
                let mut igind = 0i32;
                for ig in 1..=ngn {
                    if gsig[(1, ig, 1)] <= zero {
                        igind += ngn - ig + 1;
                        continue;
                    }
                    for ig2 in ig..=ngn {
                        igind += 1;
                        for i in 1..=5 {
                            if sens_zero(&sens, i, ig) {
                                continue;
                            }
                            for j in 1..=5 {
                                let cij = cov[i as usize][j as usize];
                                if cij.abs() <= zero {
                                    continue;
                                }
                                self.cff[igind] = self.cff[igind] + cij * sens[(3, i, ig)] * sens[(3, j, ig2)];
                                self.cgg[igind] = self.cgg[igind] + cij * sens[(4, i, ig)] * sens[(4, j, ig2)];
                                self.cee[igind] = self.cee[igind] + cij * sens[(2, i, ig)] * sens[(2, j, ig2)];
                                self.ctt[igind] = self.ctt[igind] + cij * sens[(1, i, ig)] * sens[(1, j, ig2)];
                            }
                        }
                    }
                    if ig > self.nresg {
                        self.nresg = ig;
                    }
                }

                igind = 0;
                for ig in 1..=ngn {
                    for ig2 in 1..=ngn {
                        igind += 1;
                        for i in 1..=5 {
                            if sens_zero(&sens, i, ig) {
                                continue;
                            }
                            for j in 1..=5 {
                                let cij = cov[i as usize][j as usize];
                                if cij.abs() <= zero {
                                    continue;
                                }
                                self.cef[igind] = self.cef[igind] + cij * sens[(2, i, ig)] * sens[(3, j, ig2)];
                                self.ceg[igind] = self.ceg[igind] + cij * sens[(2, i, ig)] * sens[(4, j, ig2)];
                                self.cfg[igind] = self.cfg[igind] + cij * sens[(3, i, ig)] * sens[(4, j, ig2)];
                            }
                        }
                    }
                }
            }
        }

        //--end of do loops
        self.ifresr = 1;
    }

    /// Resolved resonances, lru=1, lcomp=1 or 2.
    fn rpxlc12(&mut self, c: &mut Ctx, nwscr: i32, a: &mut RV, iest: i32, ieed: i32, cflx: &RV) {
        let (mut nb, mut nw) = (0i32, 0i32);
        const MXNPAR: usize = 7000;
        const MAXB: i32 = 30000;
        let zero = 0.0f64;
        let ngn = self.ngn;
        let mut b = RV::new(MAXB as usize + SLACK);
        let mut sigr = RM::new(MAXE, 5);
        let mut sigp = RM::new(MAXE, 5);
        let mut gsig = vec![0.0f64; 4 * NGMAX];
        let mut sens = R3::new(4, MXNPAR, NGMAX);
        let mut cov = RM::new(MXNPAR, MXNPAR);
        let mut pneorg = RV::new(10000);
        let mut llmat = vec![0i32; 6 + SLACK];
        let (mut ser, mut per) = (0.0f64, 0.0f64);
        let mut ii = 0i32;

        //--general resolved resonance subsection formats (lcomp=1)
        //--compact resolved resonance subsection formats (lcomp=2)
        let mut imess = 0;
        if self.lcomp == 1 {
            c.contio(self.nendf, 0, 0, &mut a.at(self.lptr), &mut nb, &mut nw);
            let awri = c.c1h;
            self.nsrs = c.n1h;
            self.nlrs = c.n2h;
            if self.nsrs > 0 {
                self.arat = awri / (awri + 1.0);
                let aw = AMASSN * awri;
                self.ra = RC1 * pow(aw, THIRD) + RC2;
                self.ral = self.ra;
                self.apl = self.ap;
            }
        } else {
            self.rpxlc2(c, nwscr, &mut cov, MXNPAR as i32, a);
        }

        if !(self.lcomp == 1 && self.nsrs <= 0) {
            //--write MF=2 data on b array
            self.rskiprp(c, self.nscr6, &mut b, self.isrr, self.ier, MAXB);
            c.contio(self.nscr6, 0, 0, &mut b.at(1), &mut nb, &mut nw);
            let lru1 = c.l1h;
            let lrf1 = c.l2h;
            if lrf1 == 7 {
                c.error("rpxlc12", "cannot handle RML with isammy=0", " ");
            }
            let mut lb = 7i32;
            c.contio(self.nscr6, 0, 0, &mut b.at(lb), &mut nb, &mut nw);
            self.nls1 = c.n1h;
            if self.lru != lru1 || self.lrf != lrf1 {
                let strng2 = format!(
                    "lru/lrf(mf=32)={}/{}  vs.  lru/lrf(mf=2)={}/{}",
                    fi(self.lru, 3),
                    fi(self.lrf, 3),
                    fi(lru1, 3),
                    fi(lrf1, 3)
                );
                c.error("rpxlc12", "different type of resonance for lcomp=1", &strng2);
            }
            lb += 6;
            let mut l2 = lb;

            for il in 1..=self.nls1 {
                let itmp = l2;
                c.listio(self.nscr6, 0, 0, &mut b.at(l2), &mut nb, &mut nw);
                l2 += nw;
                if nb > 0 {
                    if (l2 + nb - 1) > MAXB {
                        let strng2 = format!("need {} words but only {} allocated", fi(l2 + nb - 1, 7), fi(MAXB, 7));
                        c.error("rpxlc12", "b array storage exceeded", &strng2);
                    }
                    while nb != 0 {
                        c.moreio(self.nscr6, 0, 0, &mut b.at(l2), &mut nb, &mut nw);
                        l2 += nw;
                    }
                }

                let ind = itmp;
                if lrf1 == 3 {
                    self.apl = b[ind + 1];
                    if self.apl == zero {
                        self.apl = self.ap;
                    }
                }
                if self.naps == 1 {
                    self.ral = self.apl;
                    self.ra = self.ap;
                }
                self.ll = nint(b[ind + 2]);
                llmat[il as usize] = self.ll;
                let nrs1 = nint(b[ind + 5]);
                for nr in 1..=nrs1 {
                    let rho = self.cwaven * self.arat * sqrt(b[ind + 6 * nr].abs()) * self.ral;
                    efacts(self.ll, rho, &mut ser, &mut per);
                    b[l2] = ser;
                    b[l2 + 1] = per;
                    b[l2 + 2] = 0.0;
                    l2 += 3;
                }
            }
            //--end of writing MF=2 data to b array

            let nsmax;
            if self.lcomp == 1 {
                self.lptr += 6;
                nsmax = self.nsrs;
            } else {
                nsmax = 1;
            }

            // locals that keep their values from one parameter to the next
            let mut il = 0i32;
            let mut il2 = 0i32;
            let mut il3 = 0i32;
            let mut ipos = 0i32;
            let mut ilnum = 0i32;
            let mut eres = 0.0f64;
            let mut ajres = 0.0f64;

            //--loop over the number of "sections" of covariance matrix
            //--store that information in array "a"
            for _ns in 1..=nsmax {
                if self.lcomp == 1 {
                    let mut l1 = self.lptr;
                    c.listio(self.nendf, 0, 0, &mut a.at(l1), &mut nb, &mut nw);
                    l1 += nw;
                    if nb > 0 {
                        if (l1 + nb - 1) > nwscr {
                            let strng2 =
                                format!("need {} words but only {} allocated", fi(l1 + nb - 1, 7), fi(nwscr, 7));
                            c.error("rpxlc12", "a array storage exceeded", &strng2);
                        }
                        while nb != 0 {
                            c.moreio(self.nendf, 0, 0, &mut a.at(l1), &mut nb, &mut nw);
                            l1 += nw;
                        }
                    }
                    self.mpar = nint(a[self.lptr + 2]);
                    self.nrb = nint(a[self.lptr + 5]);
                    self.nvs1 = 6 * self.nrb;
                    self.npar = self.mpar * self.nrb;
                    if self.npar + 1 > MXNPAR as i32 {
                        let strng2 = format!("npar={} +1 >  mxnpar={}", fi(self.npar, 8), fi(MXNPAR as i32, 8));
                        c.error("rpxlc12", "storage exceeded.", &strng2);
                    }
                }

                if self.mpar > 4 && self.lrf <= 2 {
                    c.error("rpxlc12", "mpar.gt.4.and.lrf.le.2 not coded", " ");
                }
                if self.lrf <= 0 || self.lrf > 3 {
                    let strng2 = format!("lrf={} is not coded.", fi(self.lrf, 3));
                    c.error("rpxlc12", "lcomp=1 general form.", &strng2);
                }

                //--check for presence or absence of scattering radius uncertainty
                //  data.  Advise user via mess and proceed.
                if self.isr == 0 && imess == 0 {
                    imess = 1;
                    c.mess("rpxlc12", "no scattering radius uncertainty", " ");
                } else if self.isr == 1 && imess == 0 {
                    imess = 1;
                    c.mess("rpxlc12", "include scattering radius uncertainty", " ");
                }

                if self.isr == 1 {
                    //--start with reference (no perturbation) calculation
                    self.rpendf(c, &mut ii, 99, 0.0, &mut sigr, -1.0, &b);

                    //--now perturb the system, including
                    //  - perturbation of scattering radius from mf=2
                    //  - perturbation of penetration factor
                    let mut inow = 1i32;
                    self.ap = b[inow + 7];
                    self.ap = self.ap + self.dap;
                    b[inow + 7] = self.ap;
                    self.nls = nint(b[inow + 10]);
                    inow += 12;
                    let mut itmp = 1i32;
                    for lll in 1..=self.nls {
                        self.apl = b[inow + 1];
                        if self.apl == 0.0 {
                            self.apl = self.ap;
                        } else {
                            self.apl = self.apl + self.dap3[lll as usize];
                        }
                        b[inow + 1] = self.apl;
                        self.ll = nint(b[inow + 2]);
                        let nrs = nint(b[inow + 5]);
                        inow += 6;
                        for jj in 1..=nrs {
                            let rho = self.cwaven * self.arat * sqrt(b[inow + 6 * (jj - 1)].abs()) * self.apl;
                            efacts(self.ll, rho, &mut ser, &mut per);
                            pneorg[itmp] = b[inow + 6 * nrs + 3 * (jj - 1)];
                            pneorg[itmp + 1] = b[inow + 6 * nrs + 3 * (jj - 1) + 1];
                            itmp += 2;
                            b[inow + 6 * nrs + 3 * (jj - 1)] = ser;
                            b[inow + 6 * nrs + 3 * (jj - 1) + 1] = per;
                        }
                        inow = inow + 6 * nrs + 3 * nrs;
                    }
                    self.rpendf(c, &mut ii, 99, 0.0, &mut sigp, -1.0, &b);

                    //--sensitivity calculation
                    for ii1 in 1..=4 {
                        for ii2 in 1..=ii {
                            let tmp = (sigp[(ii2, ii1)] - sigr[(ii2, ii1)]) / self.dap;
                            sigp[(ii2, ii1)] = tmp;
                        }
                    }
                    self.rpxgrp(c, ngn, &sigp, ii, &mut gsig);
                    for ii1 in 1..=ngn {
                        let tmp = cflx[ii1] * self.abn;
                        for j in 1..=4 {
                            gsig[gi(j, ii1)] = gsig[gi(j, ii1)] * tmp;
                        }
                    }

                    //--to get absolute standard deviation for scattering radius
                    let dap2 = self.dap * self.dap;

                    //--error propagation
                    let mut igind = 0i32;
                    for ig in 1..=ngn {
                        for ig2 in ig..=ngn {
                            igind += 1;
                            self.cff[igind] = self.cff[igind] + dap2 * gsig[gi(3, ig)] * gsig[gi(3, ig2)];
                            self.cgg[igind] = self.cgg[igind] + dap2 * gsig[gi(4, ig)] * gsig[gi(4, ig2)];
                            self.cee[igind] = self.cee[igind] + dap2 * gsig[gi(2, ig)] * gsig[gi(2, ig2)];
                            self.ctt[igind] = self.ctt[igind] + dap2 * gsig[gi(1, ig)] * gsig[gi(1, ig2)];
                        }
                    }

                    igind = 0;
                    for ig in 1..=ngn {
                        for ig2 in 1..=ngn {
                            igind += 1;
                            self.cef[igind] = self.cef[igind] + dap2 * gsig[gi(2, ig)] * gsig[gi(3, ig2)];
                            self.ceg[igind] = self.ceg[igind] + dap2 * gsig[gi(2, ig)] * gsig[gi(4, ig2)];
                            self.cfg[igind] = self.cfg[igind] + dap2 * gsig[gi(3, ig)] * gsig[gi(4, ig2)];
                        }
                    }

                    //--restore reference data
                    inow = 1;
                    self.ap = b[inow + 7];
                    self.ap = self.ap - self.dap;
                    b[inow + 7] = self.ap;
                    self.nls = nint(b[inow + 10]);
                    itmp = 1;
                    inow += 12;
                    for lll in 1..=self.nls {
                        self.apl = b[inow + 1];
                        self.apl = self.apl / (1.0 + self.dap3[lll as usize]);
                        b[inow + 1] = self.apl;
                        let nrs = nint(b[inow + 5]);
                        inow += 6;
                        for jj in 1..=nrs {
                            b[inow + 6 * nrs + 3 * (jj - 1)] = pneorg[itmp];
                            b[inow + 6 * nrs + 3 * (jj - 1) + 1] = pneorg[itmp + 1];
                            itmp += 2;
                        }
                        inow = inow + 6 * nrs + 3 * nrs;
                    }
                    //--end of scattering radius uncertainty treatment
                }

                let mut lp = 0i32;
                for loopm in 1..=self.nrb {
                    for loopn in 1..=self.mpar {
                        lp += 1;
                        if loopn == 1 {
                            c.io.se(&format!(
                                "Resonance number{}(/{})   Resonance energy{}",
                                fi(loopm, 5),
                                fi(self.nrb, 5),
                                ffmt::e1p(a[self.lptr + 6 * loopm], 15, 7)
                            ));
                        } else {
                            c.io.se(&format!(
                                "Resonance number{}(/{})   Width number{}",
                                fi(loopm, 5),
                                fi(self.nrb, 5),
                                fi(loopn - 1, 2)
                            ));
                        }

                        //--search aimed mf32 resonance in mf=2
                        if loopn == 1 {
                            eres = a[self.lptr + 6 * loopm];
                            ajres = a[self.lptr + 6 * loopm + 1];
                            il2 = lb;
                            let mut found = false;
                            il = 1;
                            'search: while il <= self.nls1 {
                                let itmp = il2;
                                let ipara = nint(b[il2 + 5]);
                                if ipara != 0 {
                                    for ipp in 1..=ipara {
                                        il2 += 6;
                                        let eres2 = b[il2];
                                        let ajres2 = b[il2 + 1];
                                        if eres * eres2 > zero {
                                            let rr = (eres / eres2 - 1.0).abs();
                                            let rr2 = (ajres - ajres2).abs();
                                            if rr < 1e-6 && rr2 < 1e-4 {
                                                ipos = itmp + 6 + ipara * 6 + (ipp - 1) * 3;
                                                found = true;
                                                break 'search;
                                            }
                                        }
                                    }
                                    il2 += 6;
                                    il2 += ipara * 3;
                                }
                                il += 1;
                            }
                            if !found {
                                // the Fortran format has no data item: only "E:" is written
                                c.error("rpxlc12", "problem", "E:");
                            }
                            // 461
                            ajres = ajres.abs();
                            ilnum = il;
                        }

                        //--perturbed(-)
                        let backdt;
                        let gwidth;
                        let mut backdt2 = 0.0;
                        let mut backdt3 = 0.0;
                        if loopn == 1 {
                            il3 = il2;
                            backdt = b[il2];
                            b[il2] = backdt * 0.9999e0;
                            gwidth = backdt * 0.0001e0;
                            backdt2 = b[ipos];
                            backdt3 = b[ipos + 1];
                            let rho = self.cwaven * self.arat * sqrt(b[il2].abs()) * self.ral;
                            let lldum = llmat[il as usize];
                            efacts(lldum, rho, &mut ser, &mut per);
                            b[ipos] = ser;
                            b[ipos + 1] = per;
                        } else {
                            if self.lrf == 1 || self.lrf == 2 {
                                il3 = il2 + loopn + 1;
                            } else if self.lrf == 3 {
                                il3 = il2 + loopn;
                            }
                            backdt = b[il3];
                            gwidth = backdt * 0.01e0;
                            b[il3] = backdt * 0.99e0;
                        }
                        if gwidth != zero {
                            self.rpendf(c, &mut ii, ilnum, ajres, &mut sigr, eres, &b);
                        }

                        b[il3] = backdt;
                        if loopn == 1 {
                            b[ipos] = backdt2;
                            b[ipos + 1] = backdt3;
                        }

                        //--perturbed(+)
                        if loopn == 1 {
                            il3 = il2;
                            b[il2] = backdt * 1.0001e0;
                            let rho = self.cwaven * self.arat * sqrt(b[il2].abs()) * self.ral;
                            let lldum = llmat[il as usize];
                            efacts(lldum, rho, &mut ser, &mut per);
                            b[ipos] = ser;
                            b[ipos + 1] = per;
                        } else {
                            b[il3] = backdt * 1.01e0;
                        }
                        if gwidth != zero {
                            self.rpendf(c, &mut ii, ilnum, ajres, &mut sigp, eres, &b);
                        }

                        b[il3] = backdt;
                        if loopn == 1 {
                            b[ipos] = backdt2;
                            b[ipos + 1] = backdt3;
                        }
                        if gwidth != zero {
                            //--differencing
                            for ii1 in 1..=4 {
                                for ii2 in 1..=ii {
                                    let tmp = (sigp[(ii2, ii1)] - sigr[(ii2, ii1)]) / (gwidth * 2.0);
                                    sigp[(ii2, ii1)] = tmp;
                                }
                            }

                            //--integration
                            self.rpxgrp(c, ngn, &sigp, ii, &mut gsig);
                            for ig in iest..=ieed {
                                let tmp = cflx[ig] * self.abn;
                                for j in 1..=4 {
                                    sens[(j, lp, ig)] = gsig[gi(j, ig)] * tmp;
                                }
                            }
                        } else {
                            for ig in iest..=ieed {
                                for j in 1..=4 {
                                    sens[(j, lp, ig)] = 0.0;
                                }
                            }
                        }
                    }
                }
                self.il2 = il2;
                self.il3 = il3;

                let npar = self.npar;
                if self.lcomp == 1 {
                    let mut l3 = self.lptr + 5 + self.nvs1;
                    for i in 1..=npar {
                        for j in i..=npar {
                            l3 += 1;
                            let tmp = a[l3];
                            cov[(i, j)] = tmp;
                            cov[(j, i)] = tmp;
                        }
                    }
                }
                let time = c.timer();
                let strng1 = format!("resonance parameter loop done{}{}s", " ".repeat(13), ffmt::f(time, 8, 1));
                c.mess("rpxlc12", &strng1, "");

                let mut igind = 0i32;
                for ig in 1..=ieed {
                    for ig2 in ig..=ngn {
                        igind += 1;
                        if ig >= iest && ig <= ieed && ig2 >= iest && ig2 <= ieed {
                            for i in 1..=npar {
                                for j in i..=npar {
                                    let tmp = cov[(i, j)];
                                    if tmp != zero {
                                        self.cff[igind] = self.cff[igind] + tmp * sens[(3, i, ig)] * sens[(3, j, ig2)];
                                        self.cgg[igind] = self.cgg[igind] + tmp * sens[(4, i, ig)] * sens[(4, j, ig2)];
                                        self.cee[igind] = self.cee[igind] + tmp * sens[(2, i, ig)] * sens[(2, j, ig2)];
                                        self.ctt[igind] = self.ctt[igind] + tmp * sens[(1, i, ig)] * sens[(1, j, ig2)];
                                        if i != j {
                                            self.cff[igind] =
                                                self.cff[igind] + tmp * sens[(3, j, ig)] * sens[(3, i, ig2)];
                                            self.cgg[igind] =
                                                self.cgg[igind] + tmp * sens[(4, j, ig)] * sens[(4, i, ig2)];
                                            self.cee[igind] =
                                                self.cee[igind] + tmp * sens[(2, j, ig)] * sens[(2, i, ig2)];
                                            self.ctt[igind] =
                                                self.ctt[igind] + tmp * sens[(1, j, ig)] * sens[(1, i, ig2)];
                                        }
                                    }
                                }
                            }
                        }
                    }
                    if ig > self.nresg {
                        self.nresg = ig;
                    }
                }
                let time = c.timer();
                let strng1 = format!("sensitivity calculation continues{}{}s", " ".repeat(9), ffmt::f(time, 8, 1));
                c.mess("rpxlc12", &strng1, "");

                igind = 0;
                for ig in 1..=ieed {
                    for ig2 in 1..=ngn {
                        igind += 1;
                        if ig >= iest && ig <= ieed && ig2 >= iest && ig2 <= ieed {
                            for i in 1..=npar {
                                for j in i..=npar {
                                    let tmp = cov[(i, j)];
                                    if tmp != zero {
                                        self.cef[igind] = self.cef[igind] + tmp * sens[(2, i, ig)] * sens[(3, j, ig2)];
                                        self.ceg[igind] = self.ceg[igind] + tmp * sens[(2, i, ig)] * sens[(4, j, ig2)];
                                        self.cfg[igind] = self.cfg[igind] + tmp * sens[(3, i, ig)] * sens[(4, j, ig2)];
                                        if i != j {
                                            self.cef[igind] =
                                                self.cef[igind] + tmp * sens[(2, j, ig)] * sens[(3, i, ig2)];
                                            self.ceg[igind] =
                                                self.ceg[igind] + tmp * sens[(2, j, ig)] * sens[(4, i, ig2)];
                                            self.cfg[igind] =
                                                self.cfg[igind] + tmp * sens[(3, j, ig)] * sens[(4, i, ig2)];
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                let time = c.timer();
                let strng1 = format!("sensitivity calculation completed{}{}s", " ".repeat(9), ffmt::f(time, 8, 1));
                c.mess("rpxlc12", &strng1, "");
            }
            //--end of "sections of covariance matrix" from ENDF File32
        }

        // 600
        if self.nlrs > 0 {
            // as NJOY2016: the first pass always ends in the error below
            #[allow(clippy::never_loop)]
            for _ns in 1..=self.nlrs {
                c.listio(self.nendf, 0, 0, &mut a.at(self.lptr), &mut nb, &mut nw);
                let mut l1 = self.lptr + nw;
                if nb > 0 {
                    if (l1 + nb - 1) > nwscr {
                        let strng2 = format!("need {} words but only {} allocated", fi(l1 + nb - 1, 7), fi(nwscr, 7));
                        c.error("rpxlc12", "a array for nlrs storage exceeded", &strng2);
                    }
                    while nb != 0 {
                        c.moreio(self.nendf, 0, 0, &mut a.at(l1), &mut nb, &mut nw);
                        l1 += nw;
                    }
                }
                c.error("rpxlc12", "nlrs>0 not coded.", " ");
            }
        }
        self.ifresr = 1;
    }

    /// Resolved resonances, lru=1, lcomp=2: read the compact covariance
    /// data into `cov` and repack the parameters in `a`.
    fn rpxlc2(&mut self, c: &mut Ctx, nwscr: i32, cov: &mut RM, mxnpar: i32, a: &mut RV) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let half = 0.5e0f64;
        let mpidbw = [0, 1, 4, 5, 6, 0, 0];
        let mpidrm = [0, 1, 3, 4, 5, 6, 0];
        let mpid = if self.lrf == 1 || self.lrf == 2 {
            mpidbw
        } else if self.lrf == 3 {
            mpidrm
        } else {
            let strng2 = format!("not ready for lrf={}, lcomp=2", fi(self.lrf, 1));
            c.error("rpxlc2", &strng2, "");
        };
        for i2 in 1..=mxnpar {
            for i1 in 1..=mxnpar {
                cov[(i1, i2)] = 0.0;
            }
        }
        let lbg = self.lptr;
        let mut l1 = self.lptr;
        c.listio(self.nendf, 0, 0, &mut a.at(l1), &mut nb, &mut nw);
        l1 += nw;
        if nb > 0 {
            if (l1 + nb - 1) > nwscr {
                let strng2 = format!("need {} words but only {} allocated", fi(l1 + nb - 1, 7), fi(nwscr, 7));
                c.error("rpxlc2", "a array storage exceeded", &strng2);
            }
            while nb != 0 {
                c.moreio(self.nendf, 0, 0, &mut a.at(l1), &mut nb, &mut nw);
                l1 += nw;
            }
        }
        let awri = a[self.lptr];
        self.arat = awri / (awri + 1.0);
        let aw = AMASSN * awri;
        self.ra = RC1 * pow(aw, THIRD) + RC2;
        self.ral = self.ra;
        self.apl = self.ap;

        //--number of resonances (nrsa in endf manual)
        self.nrb = nint(a[lbg + 5]);
        let mut l3 = lbg;

        //--pack uncertainties of selected parameters into the diagonal
        let mut mm = 0i32;
        for _n2 in 1..=self.nrb {
            l3 += 12;
            for m in 1..=5 {
                mm += 1;
                let ii = l3 + mpid[m] - 1;
                cov[(mm, mm)] = a[ii];
            }
        }

        //--repack the resonance parameters, without uncertainties,
        //--into the work array.
        l3 = lbg + 6;
        let mut l2 = lbg + 6;
        for _n2 in 1..=self.nrb {
            for n3 in 1..=6 {
                a[l3 + n3 - 1] = a[l2 + n3 - 1];
            }
            l3 += 6;
            l2 += 12;
        }
        self.lptr = l1;

        //--read the correlation matrix in compact representation and
        //--expand to the full covariance matrix
        c.contio(self.nendf, 0, 0, &mut a.at(l3), &mut nb, &mut nw);
        let mut ndigit = c.l1h;
        if ndigit < 2 || ndigit > 6 {
            if ndigit == 0 {
                ndigit = 2;
                c.mess("rpxlc2", "ndigit from file is zero", "reset to default, ndigit=2");
            } else {
                c.error("rpxlc2", "illegal value of ndigit", " ");
            }
        }
        let nnn = c.l2h;
        let nm = c.n1h;

        self.mpar = nnn / self.nrb;
        if self.mpar != 5 {
            mm = 0;
            for nr in 1..=self.nrb {
                let mbase = 5 * (nr - 1);
                for m in 1..=self.mpar {
                    mm += 1;
                    let mmm = mbase + m;
                    cov[(mm, mm)] = cov[(mmm, mmm)];
                }
            }
        }

        if nm != 0 {
            for _n2 in 1..=nm {
                nw = ndigit;
                let fd = ipow(10, ndigit) as f64;
                c.intgio(self.nendf, 0, 0, &mut a.at(l3), &mut nb, &mut nw);
                let nn1 = nint(a[l3]);
                let nn2 = nint(a[l3 + 1]);
                let mut nn2p = nn2 - 1;
                for n3 in 3..=nw {
                    nn2p += 1;
                    if nn2p >= nn1 {
                        break;
                    }
                    let std1 = cov[(nn2p, nn2p)];
                    let std2 = cov[(nn1, nn1)];
                    let l2 = l3 - 1 + n3;
                    if nint(a[l2]) > 0 {
                        cov[(nn2p, nn1)] = ((a[l2] + half) / fd) * std1 * std2;
                    } else if nint(a[l2]) < 0 {
                        cov[(nn2p, nn1)] = (-(-a[l2] + half) / fd) * std1 * std2;
                    }
                    cov[(nn1, nn2p)] = cov[(nn2p, nn1)];
                }
            }
        }

        //--square the diagonal terms to get the variance
        self.npar = self.nrb * self.mpar;
        for n1 in 1..=self.npar {
            cov[(n1, n1)] = cov[(n1, n1)] * cov[(n1, n1)];
        }
        self.lptr = lbg;
    }

    /// Unresolved resonance region (lru=2).
    fn rpxunr(&mut self, c: &mut Ctx, a: &mut RV, amur: &RM, iest: i32, ieed: i32, _nwscr: i32, cflx: &RV) {
        let (mut nb, mut nw) = (0i32, 0i32);
        const MAXB: usize = 4000;
        const MXNPAR: usize = 100;
        let zero = 0.0f64;
        let ngn = self.ngn;
        let mut sig1 = [0.0f64; 5];
        let mut sig = RM::new(MAXE, 5);
        let mut gsigr = vec![0.0f64; 4 * NGMAX];
        let mut gsigp = vec![0.0f64; 4 * NGMAX];
        let mut cov = RM::new(MXNPAR, MXNPAR);
        let mut sens = R3::new(4, MXNPAR, NGMAX);
        let mut b = RV::new(MAXB + SLACK);

        c.io.se(" Unresolved resonance energy range.");
        let mut l1 = self.lptr;
        for _nl in 1..=self.nls {
            c.listio(self.nendf, 0, 0, &mut a.at(l1), &mut nb, &mut nw);
            l1 += nw;
            while nb > 0 {
                c.moreio(self.nendf, 0, 0, &mut a.at(l1), &mut nb, &mut nw);
                l1 += nw;
            }
        }
        c.listio(self.nendf, 0, 0, &mut a.at(l1), &mut nb, &mut nw);
        let mut l2 = l1 + nw;
        while nb > 0 {
            c.moreio(self.nendf, 0, 0, &mut a.at(l2), &mut nb, &mut nw);
            l2 += nw;
        }

        self.mpar = nint(a[l1 + 2]);
        self.npar = nint(a[l1 + 5]);
        let (mpar, npar) = (self.mpar, self.npar);
        if npar + 1 > MXNPAR as i32 {
            let strng2 = format!("npar={} +1 >  mxnpar={}", fi(npar, 8), fi(MXNPAR as i32, 8));
            c.error("rpxunr", "storage exceeded (lru=2).", &strng2);
        }

        for ig in 1..=ngn {
            for i in 1..=npar {
                for j in 1..=4 {
                    sens[(j, i, ig)] = 0.0;
                }
            }
        }

        let mut njs = 0i32;
        let mut inow = 6i32;
        let l0 = l1 - self.lptr + 6;
        l2 = l0 + 1;

        for lp in 1..=npar + 1 {
            for i in 1..=l0 {
                b[i] = a[self.lptr + i - 7];
            }
            if lp != 1 {
                let loopn = (lp - 1) % mpar;
                if loopn == 1 || mpar == 1 {
                    if njs == 0 {
                        njs = nint(b[inow + 6]);
                    } else {
                        njs -= 1;
                    }
                    inow += 6;
                    l2 += 1;
                    b[l2] = b[inow + 1];
                    b[inow + 1] = b[inow + 1] * 1.01e0;
                } else if loopn == 2 || (mpar == 2 && loopn == 0) {
                    l2 += 1;
                    b[l2] = b[inow + 3];
                    b[inow + 3] = b[inow + 3] * 1.01e0;
                } else if loopn == 3 || (mpar == 3 && loopn == 0) {
                    l2 += 1;
                    b[l2] = b[inow + 4];
                    b[inow + 4] = b[inow + 4] * 1.01e0;
                } else if loopn == 4 || (mpar == 4 && loopn == 0) {
                    if self.lfw == 1 {
                        l2 += 1;
                        b[l2] = b[inow + 5];
                        b[inow + 5] = b[inow + 5] * 1.01e0;
                    } else if self.lfw == 0 {
                        l2 += 1;
                        b[l2] = b[inow + 6];
                        b[inow + 6] = b[inow + 6] * 1.01e0;
                    }
                } else if loopn == 5 || (mpar == 5 && loopn == 0) {
                    l2 += 1;
                    b[l2] = b[inow + 6];
                    b[inow + 6] = b[inow + 6] * 1.01e0;
                }
                if loopn == 0 && njs == 1 {
                    inow += 6;
                    njs = 0;
                }
            }
            // 860
            self.unr_fluct.pass(lp == 1);
            let mut e1 = self.elg;
            let mut ii = 0i32;
            let mut first = true;
            loop {
                if !first {
                    // 870
                    e1 = e1 * 1.015e0;
                    let ebc = e1 / 1.015e0;
                    if ebc < self.elr && e1 > self.elr {
                        e1 = self.elr;
                    }
                    if ebc < self.ehr && e1 > self.ehr {
                        e1 = self.ehr;
                    }
                }
                first = false;
                // 880
                if e1 > self.ehg {
                    e1 = self.ehg;
                }
                if e1 >= self.elr && e1 <= self.ehr {
                    self.ggunr1(e1, &mut sig1, &b, amur);
                } else {
                    for i in 1..=4 {
                        sig1[i] = 0.0;
                    }
                }
                ii += 1;
                if ii as usize > MAXE {
                    c.error(
                        "rpxunr",
                        "number of pointwise xsec of resonance exceeded.",
                        "please increase the maxe parameter.",
                    );
                }
                for i in 1..=4 {
                    sig[(ii, i)] = sig1[i as usize];
                }
                sig[(ii, 5)] = e1;
                if e1 >= self.ehg {
                    break;
                }
            }
            // 890
            if lp == 1 {
                self.rpxgrp(c, ngn, &sig, ii, &mut gsigr);
            } else {
                self.rpxgrp(c, ngn, &sig, ii, &mut gsigp);

                //--sensitivity calculation
                for ig in iest..=ieed {
                    for j in 1..=4 {
                        let sfac = gsigr[gi(j, ig)];
                        let i = lp - 1;
                        if b[l0 + 1 + i] != zero {
                            let mut s = gsigp[gi(j, ig)] - sfac;
                            s = 100.0 * s / b[l0 + 1 + i];
                            if s.abs() >= 1.0e-10 {
                                sens[(j, i, ig)] = s * cflx[ig] * self.abn;
                            }
                        }
                    }
                }
            }
        }

        l2 = l0 + 1;
        let mut l3 = l1 + 5;
        for i in 1..=npar {
            for j in i..=npar {
                l3 += 1;
                let bb = b[l2 + i] * b[l2 + j];
                let tmp = a[l3] * bb;
                cov[(i, j)] = tmp;
                cov[(j, i)] = tmp;
            }
        }

        let mut igind = 0i32;
        for ig in 1..=ngn {
            for ig2 in ig..=ngn {
                igind += 1;
                if ig >= iest && ig <= ieed && ig2 >= iest && ig2 <= ieed {
                    for i in 1..=npar {
                        for j in 1..=npar {
                            let cij = cov[(i, j)];
                            if cij == zero {
                                continue;
                            }
                            self.uff[igind] = self.uff[igind] + cij * sens[(3, i, ig)] * sens[(3, j, ig2)];
                            self.ugg[igind] = self.ugg[igind] + cij * sens[(4, i, ig)] * sens[(4, j, ig2)];
                            self.uee[igind] = self.uee[igind] + cij * sens[(2, i, ig)] * sens[(2, j, ig2)];
                            self.utt[igind] = self.utt[igind] + cij * sens[(1, i, ig)] * sens[(1, j, ig2)];
                        }
                    }
                }
                if ig > self.nresg {
                    self.nresg = ig;
                }
            }
        }

        igind = 0;
        for ig in 1..=ngn {
            for _ig2 in 1..=ngn {
                igind += 1;
                let ig2 = _ig2;
                for i in 1..=npar {
                    if sens[(1, i, ig)] == zero
                        && sens[(2, i, ig)] == zero
                        && sens[(3, i, ig)] == zero
                        && sens[(4, i, ig)] == zero
                    {
                        continue;
                    }
                    for j in 1..=npar {
                        let cij = cov[(i, j)];
                        if cij == zero {
                            continue;
                        }
                        self.uef[igind] = self.uef[igind] + cij * sens[(2, i, ig)] * sens[(3, j, ig2)];
                        self.ueg[igind] = self.ueg[igind] + cij * sens[(2, i, ig)] * sens[(4, j, ig2)];
                        self.ufg[igind] = self.ufg[igind] + cij * sens[(3, i, ig)] * sens[(4, j, ig2)];
                    }
                }
            }
        }

        self.ifunrs = 1;
        c.io.se(" ... ended.");
    }

    /// Pointwise cross sections for lcomp=1 or 2 (on the grid that
    /// depends on the resonance energy `eres`).
    fn rpendf(&mut self, c: &mut Ctx, ii: &mut i32, npnls: i32, valspi: f64, sig: &mut RM, eres: f64, b: &RV) {
        let zero = 0.0f64;
        let mut e1 = self.elg;

        let elb1 = 0.9e0 * eres;
        let elu1 = 1.1e0 * eres;
        let elb2 = 0.8e0 * eres;
        let elu2 = 1.2e0 * eres;
        let elb3 = 0.7e0 * eres;
        let elu3 = 1.3e0 * eres;

        // The Fortran calculates the cross sections at each energy as it
        // finds it. The energies do not depend on them, so all the energies
        // come first here, and threads can share them.
        let mut grid = Vec::new();
        loop {
            // 520
            e1 = sigfig(e1, 8, 0);
            if e1 > self.ehg {
                e1 = self.ehg;
            }

            grid.push(e1);
            if grid.len() > MAXE {
                c.error(
                    "rpendf",
                    "number of pointwise xsec of resonance exceeded.",
                    "please increase the maxe parameter.",
                );
            }

            if e1 < self.ehg {
                let e2;
                if eres < zero {
                    e2 = 1.0 + 5.0 * (self.eskip1 - 1.0);
                } else {
                    if e1 < 0.1e0 {
                        e2 = self.eskip4;
                    } else if e1 > elb1 && e1 < elu1 {
                        e2 = self.eskip1;
                    } else if e1 > elb2 && e1 < elu2 {
                        e2 = self.eskip2;
                    } else if e1 > elb3 && e1 < elu3 {
                        e2 = self.eskip3;
                    } else {
                        e2 = 1.02e0;
                    }
                }
                let ebc = e1;
                e1 = e1 * e2;
                if ebc < self.elr && e1 > self.elr {
                    e1 = self.elr;
                }
                if ebc < self.ehr && e1 > self.ehr {
                    e1 = self.ehr;
                }
            } else {
                break;
            }
        }

        *ii = grid.len() as i32;
        let (elr, ehr) = (self.elr, self.ehr);
        let inside = |e1: f64| e1 >= elr && e1 <= ehr;
        let mut rows = vec![[0.0f64; 5]; grid.len()];
        if self.lrf == 3 || self.lrf == 2 {
            let sums = if self.lrf == 3 { rm_sums(b, npnls, valspi) } else { Vec::new() };
            let lists = if self.lrf == 2 { ml_lists(b) } else { Vec::new() };
            // Each thread gets the same number of energies (at most 32 parts,
            // each with work for much longer than a thread needs to start).
            // The last part is done here: it leaves the module variables as
            // the last energy of the grid does.
            let lens = sums.iter().map(|s| s.len()).chain(lists.iter().map(|s| s.len()));
            let work = lens.map(|n| n + 20).sum::<usize>() * grid.len();
            let parts = if work < 100_000 { 1 } else { c.threads().min(work / 50_000).min(32) };
            let size = grid.len().div_ceil(parts);
            let (start, lrf) = (self.rm_vars(), self.lrf);
            let run = |grid: &[f64], rows: &mut [[f64; 5]]| {
                let mut v = start;
                for (&e1, sig1) in grid.iter().zip(rows).filter(|x| inside(*x.0)) {
                    if lrf == 3 {
                        v.ggrmat(e1, sig1, b, npnls, valspi, &sums);
                    } else {
                        v.ggmlbw(e1, sig1, b, &lists);
                    }
                }
                v
            };
            let end = std::thread::scope(|scope| {
                let mut end = start;
                for (grid, rows) in grid.chunks(size).zip(rows.chunks_mut(size)) {
                    if grid.last() == Some(&e1) {
                        end = run(grid, rows);
                    } else {
                        scope.spawn(|| run(grid, rows));
                    }
                }
                end
            });
            self.set_rm_vars(end);
            // (the last energy that has cross sections can be in another part)
            let last = grid.iter().rposition(|&e1| inside(e1));
            if let Some(k) = last.filter(|&k| k < (grid.len() - 1) / size * size) {
                self.set_rm_vars(run(&grid[k..=k], &mut [[0.0; 5]]));
            }
        }
        for (k, (e1, sig1)) in (1..).zip(grid.iter().zip(&rows)) {
            for i in 1..=4 {
                sig[(k, i)] = sig1[i as usize];
            }
            sig[(k, 5)] = *e1;
        }
    }

    /// Dummy read of the resonance parameters (MF2): copy them to `nscr6`,
    /// and keep `nls` of each range and the `amur` values of lrf=2.
    fn rdumrd2(&mut self, c: &mut Ctx, a: &mut RV, amur: &mut RM, mxlru2: i32) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let (matd, nendf, nscr6) = (self.matd, self.nendf, self.nscr6);

        //--read mf=2 (resonance parameters)
        c.findf(matd, 2, 151, nendf);
        c.contio(nendf, nscr6, 0, &mut a.at(1), &mut nb, &mut nw);
        self.nis = c.n1h;
        let mut nlru2 = 0i32;
        let mut indx = 0usize;

        let more = |c: &mut Ctx, a: &mut RV, nb: &mut i32, nw: &mut i32| {
            while *nb > 0 {
                c.moreio(nendf, nscr6, 0, &mut a.at(1), nb, nw);
            }
        };

        //--loop over all isotopes
        for _ni in 1..=self.nis {
            c.contio(nendf, nscr6, 0, &mut a.at(1), &mut nb, &mut nw);
            self.lfw = c.l2h;
            let ner = c.n1h;

            //--loop over all energy ranges
            for _ne in 1..=ner {
                indx += 1;
                c.contio(nendf, nscr6, 0, &mut a.at(1), &mut nb, &mut nw);
                self.lru = c.l1h;
                self.lrf = c.l2h;
                let nro = c.n1h;
                if nro > 0 {
                    c.tab1io(nendf, nscr6, 0, &mut a.at(1), &mut nb, &mut nw);
                }
                let (lru, lrf, lfw) = (self.lru, self.lrf, self.lfw);

                if lru == 1 && (lrf == 1 || lrf == 2) {
                    //--breit-wigner
                    c.contio(nendf, nscr6, 0, &mut a.at(1), &mut nb, &mut nw);
                    self.nls = c.n1h;
                    self.nlspepi[indx] = self.nls;
                    for _nl in 1..=self.nls {
                        c.listio(nendf, nscr6, 0, &mut a.at(1), &mut nb, &mut nw);
                        more(c, a, &mut nb, &mut nw);
                    }
                } else if lru == 1 && lrf == 3 {
                    //--reich-moore
                    c.contio(nendf, nscr6, 0, &mut a.at(1), &mut nb, &mut nw);
                    self.nls = c.n1h;
                    self.nlspepi[indx] = self.nls;
                    for _nl in 1..=self.nls {
                        c.listio(nendf, nscr6, 0, &mut a.at(1), &mut nb, &mut nw);
                        more(c, a, &mut nb, &mut nw);
                    }
                } else if lru == 1 && lrf == 7 {
                    //--reich-moore limited
                    c.contio(nendf, nscr6, 0, &mut a.at(1), &mut nb, &mut nw);
                    let njs = c.n1h;
                    c.listio(nendf, nscr6, 0, &mut a.at(1), &mut nb, &mut nw);
                    for _nj in 1..=njs {
                        c.listio(nendf, nscr6, 0, &mut a.at(1), &mut nb, &mut nw);
                        more(c, a, &mut nb, &mut nw);
                        c.listio(nendf, nscr6, 0, &mut a.at(1), &mut nb, &mut nw);
                        more(c, a, &mut nb, &mut nw);
                    }
                } else if lru == 2 && lrf == 1 && lfw == 0 {
                    //--unresolved resonance (lrf=1,lfw=0)
                    c.contio(nendf, nscr6, 0, &mut a.at(1), &mut nb, &mut nw);
                    self.nls = c.n1h;
                    self.nlspepi[indx] = self.nls;
                    for _nl in 1..=self.nls {
                        c.listio(nendf, nscr6, 0, &mut a.at(1), &mut nb, &mut nw);
                        more(c, a, &mut nb, &mut nw);
                    }
                } else if lru == 2 && lrf == 1 && lfw == 1 {
                    //--unresolved resonance (lrf=1,lfw=1)
                    c.listio(nendf, nscr6, 0, &mut a.at(1), &mut nb, &mut nw);
                    self.nls = nint(a[6]);
                    self.nlspepi[indx] = self.nls;
                    for _nl in 1..=self.nls {
                        c.contio(nendf, nscr6, 0, &mut a.at(1), &mut nb, &mut nw);
                        let njs = c.n1h;
                        for _nj in 1..=njs {
                            c.listio(nendf, nscr6, 0, &mut a.at(1), &mut nb, &mut nw);
                            more(c, a, &mut nb, &mut nw);
                        }
                    }
                } else if lru == 2 && lrf == 2 {
                    //--unresolved resonance (lrf=2)
                    c.contio(nendf, nscr6, 0, &mut a.at(1), &mut nb, &mut nw);
                    self.nls = c.n1h;
                    self.nlspepi[indx] = self.nls;
                    for _nl in 1..=self.nls {
                        c.contio(nendf, nscr6, 0, &mut a.at(1), &mut nb, &mut nw);
                        let njs = c.n1h;
                        for _nj in 1..=njs {
                            c.listio(nendf, nscr6, 0, &mut a.at(1), &mut nb, &mut nw);
                            nlru2 += 1;
                            amur[(1, nlru2)] = a[10];
                            amur[(2, nlru2)] = a[12];
                            amur[(3, nlru2)] = a[9];
                            more(c, a, &mut nb, &mut nw);
                        }
                    }
                } else {
                    let strng = format!(" *** lru={}  lrf={} no coding.", fi(lru, 3), fi(lrf, 3));
                    c.error("dumrd2", &strng, " ");
                }
                if nlru2 > mxlru2 {
                    c.error("dumrd2", "nlru2 was exceeded mxlru2", " ");
                }
            }
        }
    }

    /// Simple groupwise cross sections from the pointwise ones
    /// (`gsig(4,ngmax)` in column-major order).
    fn rpxgrp(&mut self, c: &mut Ctx, igx: i32, sig: &RM, ipoint: i32, gsig: &mut [f64]) {
        let half = 0.5e0f64;
        let two = 2.0f64;
        let six = 6.0f64;
        let zero = 0.0f64;
        let (mut enext, mut idis) = (0.0f64, 0i32);

        for k in 1..=igx {
            for i in 2..=4 {
                gsig[gi(i, k)] = 0.0;
            }
        }

        let mut sumde = 0.0f64;
        let mut i0 = 1i32;
        let mut ig;
        // 100
        loop {
            ig = 1;
            let mut found = false;
            while ig <= igx {
                if sig[(i0, 5)] >= self.egn[ig] && sig[(i0, 5)] < self.egn[ig + 1] {
                    found = true;
                    break;
                }
                ig += 1;
            }
            if found {
                break;
            }
            if i0 < ipoint {
                i0 += 1;
            } else {
                c.error("rxgrpg", "i0>ipoint not coded.", " ");
            }
        }
        // 110

        let mut x1 = 0.0f64;
        let mut wt1 = 0.0f64;
        self.egtwtf(c, x1, &mut enext, &mut idis, &mut wt1);
        x1 = sig[(i0, 5)];
        self.egtwtf(c, x1, &mut enext, &mut idis, &mut wt1);

        let (mut y1, mut y2) = (0.0f64, 0.0f64);

        //--loop over all pointwise cross sections in a range
        for i in i0 + 1..=ipoint {
            let wt2 = wt1;
            let x2 = x1;
            x1 = sig[(i, 5)];
            let x12 = x1 - x2;
            let egnt = self.egn[ig];
            let egnt1 = self.egn[ig + 1];
            self.egtwtf(c, x1, &mut enext, &mut idis, &mut wt1);
            if x1 >= egnt && x1 <= egnt1 {
                let de = half * (x1 - x2) * (wt1 + wt2);
                sumde = sumde + de;
                let z1 = (two * wt1 + wt2) * x12 / six;
                let z2 = (two * wt2 + wt1) * x12 / six;
                for j in 2..=4 {
                    y1 = sig[(i, j)];
                    y2 = sig[(i - 1, j)];
                    if y1 != zero || y2 != zero {
                        let xx = y1 * z1 + y2 * z2;
                        gsig[gi(j, ig)] = gsig[gi(j, ig)] + xx;
                    }
                }
                if x1 == egnt1 {
                    for j in 2..=4 {
                        gsig[gi(j, ig)] = gsig[gi(j, ig)] / sumde;
                    }
                    ig += 1;
                    sumde = 0.0;
                }
            } else if x1 > egnt1 {
                let ebb = egnt1;
                let mut ebx = ebb - x2;
                let wt12 = wt1 - wt2;
                let coef = ebx / x12;
                let wt3 = wt2 + wt12 * ebx / x12;
                let de = ebx * (wt2 + wt3) / 2.0;
                sumde = sumde + de;
                let z2 = (two * wt2 + wt3) * ebx / six;
                let z3 = (two * wt3 + wt2) * ebx / six;
                for j in 2..=4 {
                    y1 = sig[(i, j)];
                    y2 = sig[(i - 1, j)];
                    let y3 = y2 + (y1 - y2) * coef;
                    if y2 != zero || y3 != zero {
                        let xx = y2 * z2 + y3 * z3;
                        gsig[gi(j, ig)] = gsig[gi(j, ig)] + xx;
                    }
                }
                for j in 2..=4 {
                    gsig[gi(j, ig)] = gsig[gi(j, ig)] / sumde;
                }
                // 1000
                loop {
                    ig += 1;
                    if x1 > self.egn[ig + 1] {
                        let xl = self.egn[ig];
                        let xr = self.egn[ig + 1];
                        ebx = xr - xl;
                        let wtl = wt2 + wt12 * (xl - x2) / x12;
                        let wtr = wt2 + wt12 * (xr - x2) / x12;
                        sumde = ebx * (wtl + wtr) / 2.0;
                        let zl = (2.0 * wtl + wtr) * ebx / six;
                        let zr = (2.0 * wtr + wtl) * ebx / six;
                        for j in 2..=4 {
                            let yl = y2 + (y1 - y2) * (xl - x2) / (x1 - x2);
                            let yr = y2 + (y1 - y2) * (xr - x2) / (x1 - x2);
                            if yl != zero || yr != zero {
                                gsig[gi(j, ig)] = yl * zl + yr * zr / sumde;
                            }
                        }
                    } else {
                        ebx = x1 - self.egn[ig];
                        let de = ebx * (wt3 + wt1) / 2.0;
                        sumde = de;
                        let z1 = (two * wt3 + wt1) * ebx / six;
                        let z3 = (two * wt1 + wt3) * ebx / six;
                        for j in 2..=4 {
                            y1 = sig[(i, j)];
                            y2 = sig[(i - 1, j)];
                            let y3 = y2 + (y1 - y2) * coef;
                            if y3 != zero || y1 != zero {
                                let xx = y1 * z1 + y3 * z3;
                                gsig[gi(j, ig)] = gsig[gi(j, ig)] + xx;
                            }
                        }
                        break;
                    }
                }
            }
        }

        //--calculate group total cross section
        for k in 1..=igx {
            gsig[gi(1, k)] = gsig[gi(2, k)] + gsig[gi(3, k)] + gsig[gi(4, k)];
        }
    }

    /// Skip to the resonance parameters of the subsection given by `ni`
    /// and `ne`.
    pub(super) fn rskiprp(&mut self, c: &mut Ctx, iu: i32, adim: &mut RV, ni: i32, ne: i32, _maxad: i32) {
        let (mut nb, mut nw) = (0i32, 0i32);
        c.repoz(iu);
        c.contio(iu, 0, 0, &mut adim.at(1), &mut nb, &mut nw);
        let nis1 = c.n1h;
        for ni1 in 1..=nis1 {
            c.contio(iu, 0, 0, &mut adim.at(1), &mut nb, &mut nw);
            let ner1 = c.n1h;
            for ne1 in 1..=ner1 {
                if ni1 == ni && ne1 == ne {
                    return;
                }
                c.contio(iu, 0, 0, &mut adim.at(1), &mut nb, &mut nw);
                let lrf1 = c.l2h;
                if lrf1 >= 4 {
                    let strng = format!("lrf={}", fi(lrf1, 3));
                    c.error("skiprp", "no coding type", &strng);
                }
                c.contio(iu, 0, 0, &mut adim.at(1), &mut nb, &mut nw);
                self.nls1 = c.n1h;
                for _nl1 in 1..=self.nls1 {
                    c.listio(iu, 0, 0, &mut adim.at(1), &mut nb, &mut nw);
                    while nb > 0 {
                        c.moreio(iu, 0, 0, &mut adim.at(1), &mut nb, &mut nw);
                    }
                }
            }
        }
    }

    /// Prepare the tables of the resonance-parameter contributions to the
    /// coarse-group covariances (the old method, `irespr=0`).
    pub(super) fn resprp(&mut self, c: &mut Ctx, nwscr: i32, cflx: &RV, scr: &mut RV) {
        let (mut nb, mut nw) = (0i32, 0i32);
        const NPARMX: usize = 60;
        const IGUMAX: i32 = 20;
        let r1 = 0.123e0f64;
        let r2 = 0.333333333e0f64;
        let r3 = 0.08e0f64;
        let zero = 0.0f64;
        let mut us = R3::new(3, NPARMX, IGUMAX as usize);
        let mut rcov = RM::new(NPARMX, IGUMAX as usize);
        let mut s = [[0.0f64; 6]; 4];
        let mut cov = [[0.0f64; 6]; 6];
        let (mut enext, mut idis) = (0.0f64, 0i32);
        let cwaven = sqrt(2.0 * AMASSN * AMU * EV) * 1.0e-12 / HBAR;
        let ngn = self.ngn;

        self.nresg = 0;
        self.ifresr = 0;
        self.ifunrs = 0;
        if self.mfcov != 33 && self.mfcov != 34 {
            return;
        }
        if self.mf32 == 0 {
            return;
        }
        let mut igmin = 0i32;
        let mut igmax = 0i32;
        let mut gno = 0.0f64;

        //--initialize
        c.repoz(self.nendf);
        c.tpidio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        for ig in 1..=ngn {
            self.cff[ig] = 0.0;
            self.cfg[ig] = 0.0;
            self.cgg[ig] = 0.0;
            self.cef[ig] = 0.0;
            self.ceg[ig] = 0.0;
            self.cee[ig] = 0.0;
            self.ctt[ig] = 0.0;
            self.uff[ig] = 0.0;
            self.ufg[ig] = 0.0;
            self.ugg[ig] = 0.0;
            self.uee[ig] = 0.0;
        }
        c.findf(self.matd, 32, 151, self.nendf);
        c.contio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        self.nis = c.n1h;

        //--loop over isotopes
        for _is in 1..=self.nis {
            c.contio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            self.abn = c.c2h;
            let mut ner = c.n1h;
            if c.iverf == 6 {
                ner = c.n2h;
            }
            'ranges: for _ie in 1..=ner {
                c.contio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                self.lru = c.l1h;
                self.lrf = c.l2h;
                let (lru, lrf) = (self.lru, self.lrf);
                if !((lru == 1 && (1..=2).contains(&lrf)) || (lru == 2 && (1..=2).contains(&lrf))) {
                    let strng2 = format!("lrf={}  lru={}", fi(lrf, 4), fi(lru, 4));
                    c.error("resprp", "illegal or unrecognized data structure in mf32", &strng2);
                }
                if lru == 1 && lrf == 1 {
                    c.mess(
                        "resprp",
                        "for resolved resonance of single level breit-wigner,",
                        "contributions to total and elastic was not coded.",
                    );
                }
                if lru != 1 {
                    let strng2 = format!("lru={}", fi(lru, 4));
                    c.error("resprp", "illegal or unrecognized data structure in mf32", &strng2);
                }
                if lrf != 1 && lrf != 2 {
                    let strng2 = format!("lrf={}", fi(lrf, 4));
                    c.error("resprp", "illegal or unrecognized data structure in mf32", &strng2);
                }
                self.nro = c.n1h;
                if self.nro != 0 {
                    let strng2 = format!("nro={}", fi(self.nro, 4));
                    c.error("resprp", "illegal or unrecognized data structure in mf32", &strng2);
                }
                self.naps = c.n2h;
                c.contio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                self.spi = c.c1h;
                self.spifac = 1.0 / (2.0 * self.spi + 1.0);
                self.ap = c.c2h;
                self.lcomp = c.l2h;
                if self.lcomp != 0 {
                    let strng2 = format!("lcomp={}", fi(self.lcomp, 4));
                    c.error("resprp", "illegal or unrecognized data structure in mf32", &strng2);
                }
                self.nls = c.n1h;
                if lru != 2 {
                    //--resolved resonance parameters

                    //--process all resonance parameters for this isotope
                    for _nl in 1..=self.nls {
                        // read parameters for this l-value
                        c.listio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        let mut l = 1i32;
                        while nb != 0 {
                            l += nw;
                            c.moreio(self.nendf, 0, 0, &mut scr.at(l), &mut nb, &mut nw);
                            if (l + nw - 1) > nwscr {
                                c.error("resprp", "storage exceeded.", " ");
                            }
                        }
                        let awri = scr[1];
                        let nrs = nint(scr[6]);
                        let xk = cwaven * awri / (awri + 1.0);
                        let x2 = 2.0 * powc(PI / xk, 2);
                        let aw = AMASSN * awri;
                        self.ra = r1 * pow(aw, r2) + r3;
                        if self.naps == 1 {
                            self.ra = self.ap;
                        }
                        let mut iloc = 7i32;

                        //--loop over resonances
                        for _nr in 1..=nrs {
                            let er = scr[iloc];
                            let aj = scr[iloc + 1];
                            let gt = scr[iloc + 2];
                            let rgt = 1.0 / gt;
                            let gn = scr[iloc + 3];
                            let gg = scr[iloc + 4];
                            let gf = scr[iloc + 5];

                            //--index energy group
                            if er >= self.egn[1] {
                                if er >= self.egn[ngn + 1] {
                                    break;
                                }
                                let mut ig = 0;
                                for i in 1..=ngn {
                                    ig = i;
                                    if er < self.egn[i + 1] {
                                        break;
                                    }
                                }

                                //--calculate fission and capture covariances in group ig
                                //--due to this resonance
                                if ig > self.nresg {
                                    self.nresg = ig;
                                }
                                let mut wt = 0.0;
                                if self.iwt != 0 {
                                    // retrieve user's weight function at er
                                    self.egtwtf(c, er, &mut enext, &mut idis, &mut wt);
                                } else {
                                    // if weight function is unavailable, flat weight the resonance
                                    wt = cflx[ig] / (self.egn[ig + 1] - self.egn[ig]);
                                }
                                let g = (2.0 * aj + 1.0) * self.spifac / 2.0;
                                let cc = self.abn * wt * x2 * g / er;

                                //--estimate fission and capture cross section contributions
                                //--from this resonance
                                let sf = cc * gn * gf * rgt;
                                let sg = cc * gn * gg * rgt;
                                let se = cc * gn * gn * rgt;

                                //--calculate sensitivity of sf, sg, and se to resonance parameters
                                s[1][1] = -sf / er;
                                s[2][1] = -sg / er;
                                s[3][1] = -se / er;
                                s[1][2] = sf * (1.0 / gn - rgt);
                                s[2][2] = sg * (1.0 / gn - rgt);
                                s[3][2] = se * (1.0 / gn - rgt);
                                s[1][3] = -sf * rgt;
                                s[2][3] = sg * (1.0 / gg - rgt);
                                s[3][3] = -se * rgt;
                                s[1][4] = 0.0;
                                if gf > zero {
                                    s[1][4] = sf * (1.0 / gf - rgt);
                                }
                                s[2][4] = -sg * rgt;
                                s[3][4] = -se * rgt;
                                s[1][5] = 2.0 * sf / (2.0 * aj + 1.0);
                                s[2][5] = 2.0 * sg / (2.0 * aj + 1.0);
                                s[3][5] = 2.0 * se / (2.0 * aj + 1.0);

                                //--retrieve resonance parameter covariances from the list record
                                for i in 1..=5 {
                                    for j in 1..=5 {
                                        cov[i][j] = 0.0;
                                    }
                                }
                                iloc += 6;
                                cov[1][1] = scr[iloc];
                                for i in 2..=5 {
                                    for j in 2..=i {
                                        iloc += 1;
                                        cov[i][j] = scr[iloc];
                                        cov[j][i] = scr[iloc];
                                    }
                                }

                                //--check covariance matrix for validity
                                let bad = |id: i32, jd: i32| {
                                    format!(
                                        "res parameters {} and {} at er={}",
                                        fi(id, 1),
                                        fi(jd, 1),
                                        ffmt::e1p(er, 12, 4)
                                    )
                                };
                                if c.iverf >= 6 {
                                    for i in 1..=5 {
                                        if cov[i][5] != zero {
                                            c.error("resprp", "bad covariance data for", &bad(i as i32, 5));
                                        }
                                    }
                                }
                                for i in 1..=5 {
                                    if cov[i][i] < zero {
                                        c.error("resprp", "bad covariance data for", &bad(i as i32, i as i32));
                                    }
                                }
                                for i in 1..=5 {
                                    for j in 1..=5 {
                                        if cov[i][i] <= zero || cov[j][j] <= zero {
                                            if cov[i][j] != zero {
                                                c.error("resprp", "bad covariance data for", &bad(i as i32, j as i32));
                                            }
                                        } else {
                                            let corr = cov[i][j] / sqrt(cov[i][i] * cov[j][j]);
                                            let mut test = 1.0f64;
                                            test = test + test / 10000.0;
                                            if corr.abs() >= test {
                                                test = 2.0;
                                                if corr.abs() > test {
                                                    c.error(
                                                        "resprp",
                                                        "bad covariance data for",
                                                        &bad(i as i32, j as i32),
                                                    );
                                                }
                                                let strng1 = format!("correlation coeff={}", ffmt::f(corr, 8, 4));
                                                let strng2 = format!(
                                                    "for res parameters {} and {}at er={}",
                                                    fi(i as i32, 1),
                                                    fi(j as i32, 1),
                                                    ffmt::e1p(er, 12, 4)
                                                );
                                                c.mess("resprp", &strng1, &strng2);
                                            }
                                        }
                                    }
                                }

                                //--calculate cross section covariances by propagation of errors
                                for i in 1..=5 {
                                    for j in 1..=5 {
                                        self.cff[ig] = self.cff[ig] + s[1][i] * s[1][j] * cov[i][j];
                                        self.cfg[ig] = self.cfg[ig] + s[1][i] * s[2][j] * cov[i][j];
                                        self.cgg[ig] = self.cgg[ig] + s[2][i] * s[2][j] * cov[i][j];
                                        self.cef[ig] = self.cef[ig] + s[1][i] * s[3][j] * cov[i][j];
                                        self.ceg[ig] = self.ceg[ig] + s[2][i] * s[3][j] * cov[i][j];
                                        self.cee[ig] = self.cee[ig] + s[3][i] * s[3][j] * cov[i][j];
                                    }
                                }
                                self.ctt[ig] = self.cee[ig] + self.cff[ig] + self.cgg[ig];
                                iloc += 16;
                            } else {
                                iloc += 2;
                            }
                        }
                    }
                    self.ifresr = 1;
                    continue 'ranges;
                }

                //--unresolved average Breit-Wigner resonance parameters
                // 120
                let emid = exp(log(self.elr * self.ehr) / 2.0);
                let mut found = false;
                for i in 1..=ngn {
                    igmin = i;
                    if self.elr < self.egn[i + 1] {
                        found = true;
                        break;
                    }
                }
                if !found {
                    let strng2 = format!("el={}", ffmt::e1p(self.elr, 12, 5));
                    c.error("resprp", "unresolved energy range was illegal.", &strng2);
                }
                found = false;
                for i in igmin..=ngn {
                    igmax = i;
                    if self.ehr < self.egn[i + 1] {
                        found = true;
                        break;
                    }
                }
                if !found {
                    let strng2 = format!("eh={}", ffmt::e1p(self.ehr, 12, 5));
                    c.error("resprp", "unresolved energy range was illegal.", &strng2);
                }
                if igmax > self.nresg {
                    self.nresg = igmax;
                }

                //--read resonance parameters for each l-value
                let mut iscr01 = 1i32;
                for _nl in 1..=self.nls {
                    c.listio(self.nendf, 0, 0, &mut scr.at(iscr01), &mut nb, &mut nw);
                    loop {
                        iscr01 += nw;
                        if nb == 0 {
                            break;
                        }
                        c.moreio(self.nendf, 0, 0, &mut scr.at(iscr01), &mut nb, &mut nw);
                        if (iscr01 + nw) > nwscr {
                            let strng2 = format!(
                                "require={}  supply={} for nwds given in s.covout",
                                fi(iscr01 + nw - 1, 8),
                                fi(nwscr, 8)
                            );
                            c.error("resprp", "storage exceeded (lru=2).", &strng2);
                        }
                    }
                }

                //--read relative covariance from list record
                c.listio(self.nendf, 0, 0, &mut scr.at(iscr01), &mut nb, &mut nw);
                let mut l = iscr01;
                loop {
                    if nb == 0 {
                        break;
                    }
                    l += nw;
                    c.moreio(self.nendf, 0, 0, &mut scr.at(l), &mut nb, &mut nw);
                    if (l + nw - iscr01) > nwscr {
                        let strng2 = format!(
                            "require={}  supply={} for nwds given in s.covout",
                            fi(l + nw - iscr01, 8),
                            fi(nwscr, 8)
                        );
                        c.error("resprp", "storage exceeded (lru=2).", &strng2);
                    }
                }

                //--retrieve relative covariance
                self.mpar = nint(scr[iscr01 + 2]);
                self.npar = nint(scr[iscr01 + 5]);
                let (mpar, npar) = (self.mpar, self.npar);
                if mpar < 3 || mpar > 5 {
                    let strng1 = format!("mpar={} was not coded.", fi(mpar, 2));
                    c.error("resprp", &strng1, " ");
                }
                if npar as usize > NPARMX {
                    let strng2 = format!("npar={}  maximum={}", fi(npar, 5), fi(NPARMX as i32, 5));
                    c.error("resprp", "storage exceeded for rel.covariance.", &strng2);
                }
                let mut iloc = iscr01 + 5;
                for i in 1..=npar {
                    for j in i..=npar {
                        iloc += 1;
                        rcov[(i, j)] = scr[iloc];
                        rcov[(j, i)] = scr[iloc];
                    }
                }

                //--check covariance matrix for validity
                for i in 1..=npar {
                    if rcov[(i, i)] < zero {
                        let strng2 = format!("res parameters {} and {}", fi(i, 1), fi(i, 1));
                        c.error("resprp", "bad rel.covariance data for", &strng2);
                    }
                }

                //--loop over l-state
                let mut jscr = 1i32;
                let mut nj0 = 0i32;
                for _nl in 1..=self.nls {
                    let awri = scr[jscr];
                    let l = nint(scr[jscr + 2]);
                    let njs6 = nint(scr[jscr + 4]);
                    let njs = nint(scr[jscr + 5]);
                    let xk = cwaven * awri / (awri + 1.0);
                    let x2 = 2.0 * powc(PI / xk, 2);
                    let aw = AMASSN * awri;
                    self.ra = r1 * pow(aw, r2) + r3;
                    if self.naps == 1 {
                        self.ra = self.ap;
                    }
                    let mut iloc = jscr + 6;

                    //--loop over j-states
                    for nj in 1..=njs {
                        self.nj = nj;
                        let d = scr[iloc];
                        let aj = scr[iloc + 1];
                        let gnox = scr[iloc + 2];
                        let gg = scr[iloc + 3];
                        let gf = scr[iloc + 4];
                        let gx = scr[iloc + 5];
                        iloc += 6;
                        nj0 += 1;
                        let nj1 = mpar * (nj0 - 1);
                        let g = (2.0 * aj + 1.0) * self.spifac / 2.0;
                        let cc = self.abn * g * x2 / d;

                        //--loop over groups
                        for ig in igmin..=igmax {
                            let mut e1 = self.egn[ig];
                            let mut e2 = self.egn[ig + 1];
                            let f;
                            if ig == igmin && ig == igmax {
                                f = (self.ehr - self.elr) / (self.egn[ig + 1] - self.egn[ig]);
                                e1 = self.elr;
                                e2 = self.ehr;
                            } else if ig == igmin {
                                f = (self.egn[ig + 1] - self.elr) / (self.egn[ig + 1] - self.egn[ig]);
                                e1 = self.elr;
                            } else if ig == igmax {
                                f = (self.ehr - self.egn[ig]) / (self.egn[ig + 1] - self.egn[ig]);
                                e2 = self.ehr;
                            } else {
                                f = 1.0;
                            }
                            let em = (e2 + e1) / 2.0;
                            let mut wt = 0.0;
                            if self.iwt == 0 {
                                wt = cflx[ig] / emid;
                            } else {
                                self.egtwtf(c, em, &mut enext, &mut idis, &mut wt);
                            }
                            wt = wt * f;
                            let mut phi1 = 0.0;
                            let mut phi2 = 0.0;
                            let rhoc = xk * sqrt(e1) * self.ap;
                            efacphi(l, rhoc, &mut phi1);
                            let rhoc = xk * sqrt(e2) * self.ap;
                            efacphi(l, rhoc, &mut phi2);

                            //--correction of penetrability for reduced neutron width
                            //--gno only gets initialised for l=0,1,2
                            if l == 0 {
                                gno = gnox * sqrt(em);
                            } else if l == 1 {
                                let rho = xk * sqrt(em) * self.ra;
                                gno = gnox * powc(rho, 2) / (1.0 + powc(rho, 2)) * sqrt(em);
                            } else if l == 2 {
                                let rho = xk * sqrt(em) * self.ra;
                                gno = gnox * powc(rho, 4) / (9.0 + 3.0 * powc(rho, 2) + powc(rho, 4)) * sqrt(em);
                            }
                            let gt = gno + gg + gf + gx;
                            let rgn = 1.0 / gno;
                            let rgt = 1.0 / gt;
                            let cx = cc * gno / gt / emid;

                            //--estimate cross section contributions
                            let sf = cx * wt * gf;
                            let sg = cx * wt * gg;
                            let se = cx * wt * gno;

                            //--calculate sensitivity, s(i,j)
                            let igu = ig - igmin + 1;
                            if igu > IGUMAX {
                                let strng2 = format!("igu={}  maximum={}", fi(igu, 5), fi(IGUMAX, 5));
                                c.error("resprp", "storage exceeded for sensitivities.", &strng2);
                            }
                            us[(1, nj1 + 1, igu)] = -sf / d;
                            us[(2, nj1 + 1, igu)] = -sg / d;
                            us[(3, nj1 + 1, igu)] = -se / d;
                            if mpar == 1 {
                                continue;
                            }
                            us[(1, nj1 + 2, igu)] = sf * (rgn - rgt);
                            us[(2, nj1 + 2, igu)] = sg * (rgn - rgt);
                            us[(3, nj1 + 2, igu)] = se * (2.0 * rgn - rgt);
                            if mpar == 2 {
                                continue;
                            }
                            us[(1, nj1 + 3, igu)] = -sf * rgt;
                            us[(2, nj1 + 3, igu)] = sg * (1.0 / gg - rgt);
                            us[(3, nj1 + 3, igu)] = -se * rgt;
                            if mpar == 3 {
                                continue;
                            }
                            if mpar == 4 && self.lfw == 0 {
                                us[(1, nj1 + 4, igu)] = -sf * rgt;
                                us[(2, nj1 + 4, igu)] = -sg * rgt;
                                us[(3, nj1 + 4, igu)] = -se * rgt;
                                continue;
                            }
                            us[(1, nj1 + 4, igu)] = 0.0;
                            if gf > zero {
                                us[(1, nj1 + 4, igu)] = sf * (1.0 / gf - rgt);
                            }
                            us[(2, nj1 + 4, igu)] = -sg * rgt;
                            us[(3, nj1 + 4, igu)] = -se * rgt;
                            if mpar == 4 {
                                continue;
                            }
                            us[(1, nj1 + 5, igu)] = -sf * rgt;
                            us[(2, nj1 + 5, igu)] = -sg * rgt;
                            us[(3, nj1 + 5, igu)] = -se * rgt;
                        }
                    }
                    self.nj = njs.max(0) + 1;
                    jscr = jscr + njs6 + 6;
                }

                //--calculate relative covariance cross sections
                for ig in igmin..=igmax {
                    let igu = ig - igmin + 1;
                    for i in 1..=npar {
                        for j in 1..=npar {
                            self.uff[ig] = self.uff[ig] + us[(1, i, igu)] * us[(1, j, igu)] * rcov[(i, j)];
                            self.ufg[ig] = self.ufg[ig] + us[(1, i, igu)] * us[(2, j, igu)] * rcov[(i, j)];
                            self.ugg[ig] = self.ugg[ig] + us[(2, i, igu)] * us[(2, j, igu)] * rcov[(i, j)];
                            self.uee[ig] = self.uee[ig] + us[(3, i, igu)] * us[(3, j, igu)] * rcov[(i, j)];
                        }
                    }
                }
                self.ifunrs = 1;
            }
        }
    }

    /// Add the File 32 contributions (`resprp` or `resprx`) to the
    /// covariance from File 33 for this range of coarse groups.
    pub(super) fn rescon(&mut self, _c: &mut Ctx, ix: usize, ixp: usize, csig: &RM, cova: &mut RM, izero: &mut i32) {
        let zero = 0.0f64;
        let ngn = self.ngn;

        //--special branch for sammy method
        if self.nmtres > 0 {
            for ig in 1..=ngn {
                for ig2 in 1..=ngn {
                    // the Fortran does not check the bounds of crr
                    let r = self.crr_off(ig, ig2, ix as i32, ixp as i32);
                    cova[(ig, ig2)] = cova[(ig, ig2)] + self.crr.get(r).copied().unwrap_or(0.0);
                }
            }
            for ig in 1..=ngn {
                if cova[(ig, ig)] != zero {
                    *izero = 1;
                }
                if *izero == 1 {
                    break;
                }
            }
            return;
        }

        if self.mats[ixp] != 0 {
            return;
        }
        let (mx, mxp) = (self.mts[ix], self.mts[ixp]);
        let mut itp = 0;
        if mx == 18 && mxp == 18 {
            itp = 1;
        }
        if mx == 18 && mxp == 102 {
            itp = 2;
        }
        if mx == 102 && mxp == 102 {
            itp = 3;
        }
        if mx == 2 && mxp == 2 {
            itp = 4;
        }
        if mx == 2 && mxp == 18 {
            itp = 5;
        }
        if mx == 2 && mxp == 102 {
            itp = 6;
        }
        if mx == 1 && mxp == 1 {
            itp = 7;
        }
        if itp == 0 {
            return;
        }
        let mut iglast = ngn;
        if iglast > self.nresg {
            iglast = self.nresg;
        }

        // add a packed upper-triangle array (rows 1..last) to cova
        fn add_tri(cova: &mut RM, v: &RV, last: i32, ngn: i32) {
            let mut igind = 0i32;
            for ig in 1..=last {
                for ig2 in ig..=ngn {
                    igind += 1;
                    cova[(ig2, ig)] = cova[(ig2, ig)] + v[igind];
                    if ig != ig2 {
                        cova[(ig, ig2)] = cova[(ig, ig2)] + v[igind];
                    }
                }
            }
        }
        // add a full ngn*ngn array to cova
        fn add_full(cova: &mut RM, v: &RV, ngn: i32) {
            for ig in 1..=ngn {
                for ig2 in 1..=ngn {
                    let igd = (ig - 1) * ngn + ig2;
                    cova[(ig2, ig)] = cova[(ig2, ig)] + v[igd];
                }
            }
        }

        if self.ifresr != 0 {
            match itp {
                1 => add_tri(cova, &self.cff, iglast, ngn),
                2 => add_full(cova, &self.cfg, ngn),
                3 => add_tri(cova, &self.cgg, ngn, ngn),
                4 => add_tri(cova, &self.cee, ngn, ngn),
                5 => add_full(cova, &self.cef, ngn),
                6 => add_full(cova, &self.ceg, ngn),
                7 => add_tri(cova, &self.ctt, ngn, ngn),
                _ => {}
            }
        }

        //--unresolved resonance contribution
        // 1000
        if self.ifunrs != 0 {
            if self.irespr != 1 {
                //--convert to absolute covariance from relative
                if self.ifunrs == 1 {
                    self.ifunrs = 2;
                    let mut iif = 0i32;
                    let mut iig = 0i32;
                    let find = |mts: &[i32], nmt: i32, mt: i32| -> Option<i32> {
                        (1..=nmt).find(|&ii| mts[ii as usize] == mt)
                    };
                    if let Some(i) = find(&self.mts, self.nmt, 2) {
                        let mut igind = 0i32;
                        for ig in 1..=ngn {
                            for ig2 in ig..=ngn {
                                igind += 1;
                                if csig[(ig, i)] <= zero {
                                    self.uee[igind] = 0.0;
                                } else {
                                    self.uee[igind] = self.uee[igind] * csig[(ig, i)] * csig[(ig2, i)];
                                }
                            }
                        }
                    }
                    if let Some(i) = find(&self.mts, self.nmt, 18) {
                        iif = i;
                        let mut igind = 0i32;
                        for ig in 1..=ngn {
                            for ig2 in ig..=ngn {
                                igind += 1;
                                if csig[(ig, i)] <= zero {
                                    self.uff[igind] = 0.0;
                                } else {
                                    self.uff[igind] = self.uff[igind] * csig[(ig, i)] * csig[(ig2, i)];
                                }
                            }
                        }
                    }
                    if let Some(i) = find(&self.mts, self.nmt, 102) {
                        iig = i;
                        let mut igind = 0i32;
                        for ig in 1..=ngn {
                            for ig2 in 1..=ngn {
                                igind += 1;
                                if csig[(ig, i)] <= zero {
                                    self.ugg[igind] = 0.0;
                                } else {
                                    self.ugg[igind] = self.ugg[igind] * csig[(ig, i)] * csig[(ig2, i)];
                                }
                            }
                        }
                    }
                    if iig > 0 && iif > 0 {
                        for ig in 1..=ngn {
                            if csig[(ig, iig)] <= zero || csig[(ig, iif)] <= zero {
                                self.ufg[ig] = 0.0;
                            } else {
                                self.ufg[ig] = self.ufg[ig] * csig[(ig, iig)] * csig[(ig, iif)];
                            }
                        }
                    } else {
                        for ig in 1..=ngn {
                            self.ufg[ig] = 0.0;
                        }
                    }
                }
            }
            // 1090
            match itp {
                1 => add_tri(cova, &self.uff, iglast, ngn),
                2 => add_full(cova, &self.ufg, ngn),
                3 => add_tri(cova, &self.ugg, iglast, ngn),
                4 => add_tri(cova, &self.uee, iglast, ngn),
                5 => add_full(cova, &self.uef, ngn),
                6 => add_full(cova, &self.ueg, ngn),
                7 => {
                    if self.irespr == 0 {
                        let mut igind = 0i32;
                        for ig in 1..=iglast {
                            for ig2 in ig..=ngn {
                                igind += 1;
                                let uegf = self.uee[igind] + self.ugg[igind] + self.uff[igind];
                                cova[(ig2, ig)] = cova[(ig2, ig)] + uegf;
                                if ig != ig2 {
                                    cova[(ig, ig2)] = cova[(ig, ig2)] + uegf;
                                }
                            }
                        }
                    } else if self.irespr == 1 {
                        add_tri(cova, &self.utt, iglast, ngn);
                    }
                }
                _ => {}
            }
        }

        //--check for nonzero array
        // 2000
        for ig in 1..=ngn {
            if cova[(ig, ig)] != zero {
                *izero = 1;
            }
            if *izero == 1 {
                break;
            }
        }
    }
}

impl Errorr {
    /// covout: write out the diagonal covariance matrix elements of the
    /// resonance parameters for this pair of reactions.
    pub(super) fn res_diag(&mut self, c: &mut Ctx, ix: usize, ixp: usize, csig: &RM, cflx: &RV, scr: &mut RV) {
        let zero = 0.0f64;
        let ngn = self.ngn;
        let mut itp = 0;
        let mut irpc = 0;
        let mut iupc = 0;
        // 1 is tt; 2 is ee, 3 is eg, 4 is ef; 5 is ff, 6 is fg; 7 is gg
        let mth = c.mth;
        let mtp = self.mts[ixp];
        if mth == 18 {
            if mtp == 18 {
                (itp, irpc, iupc) = (1, 5, 5);
            } else if mtp == 102 {
                (itp, irpc, iupc) = (1, 6, 6);
            }
        } else if mth == 102 && mtp == 102 {
            (itp, irpc, iupc) = (1, 7, 7);
        } else if mth == 2 {
            if mtp == 2 {
                (itp, irpc, iupc) = (1, 2, 2);
            } else if mtp == 18 {
                (itp, irpc) = (1, 4);
            } else if mtp == 102 {
                (itp, irpc) = (1, 3);
            }
        } else if mth == 1 && mtp == 1 {
            (itp, irpc, iupc) = (1, 1, 1);
        }
        if itp == 0 {
            return;
        }
        let pk = |ig: i32| ngn * (ig - 1) - (ig - 1) * (ig - 2) / 2 + 1;
        let rarr = |k: i32| -> Option<&RV> {
            match k {
                1 => Some(&self.ctt),
                2 => Some(&self.cee),
                3 => Some(&self.ceg),
                4 => Some(&self.cef),
                5 => Some(&self.cff),
                6 => Some(&self.cfg),
                7 => Some(&self.cgg),
                _ => None,
            }
        };
        let uarr = |k: i32| -> Option<&RV> {
            match k {
                1 => Some(&self.utt),
                2 => Some(&self.uee),
                3 => Some(&self.ueg),
                4 => Some(&self.uef),
                5 => Some(&self.uff),
                6 => Some(&self.ufg),
                7 => Some(&self.ugg),
                _ => None,
            }
        };
        let mut ig1 = 1;
        let mut hit = false;
        while ig1 <= ngn {
            let ig2 = pk(ig1);
            if rarr(irpc).is_some_and(|v| v[ig2] > zero) {
                hit = true;
                break;
            }
            // the Fortran tests uee with irpc (not iupc) for ee
            if irpc == 2 && self.uee[ig2] > zero {
                hit = true;
                break;
            }
            if iupc != 2 && uarr(iupc).is_some_and(|v| v[ig2] > zero) {
                hit = true;
                break;
            }
            ig1 += 1;
        }
        if !hit {
            return;
        }
        let res = self.ifresr > 0;
        let unr = self.ifunrs > 0 && iupc > 0;
        let head = "     ...contribution from resonance parameters (mf=32)...";
        if res && unr {
            c.io.so("");
            c.io.so(head);
            c.io.so("       ig   igp   resolved  unresolve");
            c.io.so("      ---   ---   --------  ---------");
        } else if res {
            c.io.so("");
            c.io.so(head);
            c.io.so("       ig   igp   resolved");
            c.io.so("      ---   ---   --------");
        } else if unr {
            c.io.so("");
            c.io.so(head);
            c.io.so("       ig   igp  unresolve");
            c.io.so("      ---   ---  ---------");
        }
        let iscr = 1i32;
        let jscr = iscr + ngn;
        for i in 1..=ngn {
            scr[iscr + i - 1] = 0.0;
            scr[jscr + i - 1] = 0.0;
        }
        if let Some(v) = rarr(irpc) {
            for ig in ig1..=ngn {
                scr[iscr + ig - 1] = v[pk(ig)] / powc(cflx[ig], 2);
            }
        }
        if unr {
            if let Some(v) = uarr(iupc) {
                for ig in ig1..=ngn {
                    scr[jscr + ig - 1] = v[pk(ig)] / powc(cflx[ig], 2);
                }
            }
        }
        if self.irelco == 1 {
            for ig in ig1..=ngn {
                scr[iscr + ig - 1] = scr[iscr + ig - 1] / (csig[(ig, ix as i32)] * csig[(ig, ixp as i32)]);
            }
            if unr {
                for ig in ig1..=ngn {
                    scr[jscr + ig - 1] = scr[jscr + ig - 1] / (csig[(ig, ix as i32)] * csig[(ig, ixp as i32)]);
                }
            }
        }
        let row = |ig: i32, vals: &[f64]| {
            let mut s = format!("     {}{}", ffmt::i(ig, 4), ffmt::i(ig, 6));
            for &x in vals {
                s.push_str(&ffmt::e1p(x, 11, 3));
            }
            s
        };
        for ig in ig1..=ngn {
            let (r, u) = (scr[iscr + ig - 1], scr[jscr + ig - 1]);
            if res && unr {
                if r > zero || u > zero {
                    c.io.so(&row(ig, &[r, u]));
                }
            } else if res {
                if r > zero {
                    c.io.so(&row(ig, &[r]));
                }
            } else if unr && u > 0.0 {
                c.io.so(&row(ig, &[u]));
            }
        }
    }
}

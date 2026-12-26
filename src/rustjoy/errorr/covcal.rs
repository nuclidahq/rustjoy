//! ERRORR: covariances on the union grid (covcal) and its helpers
//! (sumchk, spcint, covbin, stand, lumpxs).

use super::{Errorr, NDIG, SLACK};
use crate::endf::Ctx;
use crate::farr::{F, RV};
use crate::ffmt;
use crate::fmath::nint;
use crate::util::sigfig;

const LOCM: usize = 100;

impl Errorr {
    /// Calculate absolute covariances in the union-group structure.
    #[allow(unused_assignments)]
    pub(super) fn covcal(&mut self, c: &mut Ctx) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let small = 1.0e-10f64;
        let zero = 0.0f64;
        let mut loc = [0i32; LOCM + 1];

        //--initialize
        let mut ifoundmf34 = 0;
        let izero = 0;
        self.nscr2 = 13;
        if self.ngout < 0 {
            self.nscr2 = -self.nscr2;
        }
        self.nscr1 = 11 * self.imode;
        c.openz(self.nscr1, 1);
        c.openz(self.nscr2, 1);
        c.repoz(self.nscr1);
        let nscr1 = self.nscr1;
        let nunion = self.nunion;
        let mut nmts = 0i32;
        self.za = 0.0;
        let nwi = nunion + 1;
        nw = nwi;
        if (c.npage + 50) > nw {
            nw = c.npage + 50;
        }
        let mut b = RV::new(nw as usize + SLACK);
        let mut egt = RV::new(nwi as usize + SLACK);
        let mut mfd = 1;
        let mut mtd = 451;
        let mut kmt1 = 0i32;
        let mut mat2 = 0i32;
        let mut mt2 = 0i32;
        let mut nl;
        // skip over energy group bounds on ngout
        self.rdgout(c, self.ngout, self.matd, mfd, &mut mtd, izero, &mut b.at(1), &mut egt.at(1));
        if mtd > nwi {
            c.error("covcal", "storage exceeded in egt.", " ");
        }
        drop(egt);
        // assign storage.
        let mut flx = RV::new(nunion as usize + SLACK);
        let mut sig = RV::new(nunion as usize + 1 + SLACK);
        let mut cov = RV::new(nunion as usize + SLACK);
        let mut sig1 = RV::new(nunion as usize + 1 + SLACK);
        let mut scr2 = RV::new(nunion as usize + 1 + SLACK);
        let mut alp1 = RV::new(0);
        let mut alp2 = RV::new(0);
        if self.mfcov == 34 {
            alp1 = RV::new(nunion as usize + SLACK);
            alp2 = RV::new(nunion as usize + SLACK);
        }
        let namx = if self.mfcov == 35 { (c.npage + 6).max(self.ncovl) } else { 2_000_000 };
        let mut scr = RV::new(namx as usize + SLACK);
        mfd = 3;
        mtd = -1;
        // store flux array for later use
        self.rdgout(c, self.ngout, self.matd, mfd, &mut mtd, izero, &mut b.at(1), &mut flx.at(1));
        c.nsc = 0;
        self.rdsig(c, self.matd, izero, izero, &mut b.at(1), &mut scr.at(1));
        let un = self.un.clone();

        //--temporary patch for missing mf33
        let skip = self.mf33 == 0 && self.mfcov == 33;
        if !skip {
            //--if the total cross section is absent, estimate the
            //--fine-group fluxes in the sub-threshold energy region
            //--by assuming dn/de is constant
            if mtd == -2 {
                let mut dne = small;
                for is in 1..=nunion {
                    let isrrr = nunion + 1 - is;
                    let flux = flx[isrrr];
                    let de = un[1 + isrrr] - un[isrrr];
                    if flux != zero && de != zero {
                        dne = flux / de;
                    } else {
                        flx[isrrr] = dne * de;
                    }
                }
            }
            let mut kmtb = 0usize;

            //--loop over reactions in mfcov
            c.findf(self.matd, self.mfcov, 0, self.nendf);
            'l140: loop {
                c.contio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                if c.math < 1 {
                    break 'l140;
                }
                if c.math != self.matd {
                    break 'l140;
                }
                if c.mth == 0 {
                    continue 'l140;
                }
                if c.mfh < self.mfcov {
                    continue 'l140;
                }
                if c.mfh > self.mfcov {
                    break 'l140;
                }
                if self.mfcov == 34 && c.mth != 2 {
                    break 'l140;
                }
                nl = 0;
                if c.iverf == 4 {
                    nl = c.l2h;
                } else if c.iverf > 4 {
                    nl = c.n2h;
                }
                let mut izap = 0;
                if self.mfcov == 34 {
                    nl = 1;
                } else if self.mfcov == 35 {
                    nl = c.n1h;
                } else if self.mfcov == 40 {
                    self.za = c.c1h;
                    self.awr = c.c2h;
                    nl = c.n1h;
                    c.contio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    if c.l1h == 0 {
                        let strng = format!("WARNING!  izap=0 for mf40, mt{} is nonstandard", ffmt::i(c.mth, 3));
                        if c.l2h == 0 {
                            c.mess("covcal", &strng, "if produced, covr plot title will be ambiguous");
                        } else {
                            c.mess("covcal", &strng, "covcal may skip this mt, or covr plot title will be ambiguous");
                        }
                    }
                    izap = 10 * c.l1h + c.l2h;
                }

                // ignore components of a lumped reaction
                if nl == 0 {
                    continue 'l140;
                }

                if self.iread == 1 {
                    let mut found = false;
                    for i in 1..=self.nmt as usize {
                        if c.mth == self.mts[i] {
                            found = true;
                            break;
                        }
                    }
                    if !found {
                        c.tosend(self.nendf, 0, 0, &mut scr.at(1));
                        continue 'l140;
                    }
                }
                // 170
                if self.za == zero {
                    self.za = c.c1h;
                    self.awr = c.c2h;
                }
                nmts += 1;
                if self.mts[nmts as usize] != c.mth {
                    c.error("covcal", "mfcov mt found not equal to input mt.", " ");
                }
                if self.mfcov == 34 {
                    c.contio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    mat2 = c.l1h;
                    mt2 = c.l2h;
                    let nlg1 = c.n1h.min(self.legord);
                    let nlg2 = c.n2h.min(self.legord);
                    nl = nlg1 * (nlg2 + 1) / 2;
                    b[1] = self.za;
                    b[2] = self.awr;
                    b[3] = nlg1 as f64;
                    b[4] = nlg2 as f64;
                    b[5] = nl as f64;
                    b[6] = nunion as f64;
                    nl = c.n1h * (c.n2h + 1) / 2;
                } else {
                    b[1] = self.za;
                    b[2] = self.awr;
                    b[3] = 0.0;
                    b[4] = nl as f64;
                    b[5] = 0.0;
                    b[6] = nunion as f64;
                }
                c.contio(0, 0, nscr1, &mut b.at(1), &mut nb, &mut nw);
                let mtl = c.mth;
                if c.mth <= 850 || c.mth > 870 {
                    if self.mfcov == 35 {
                        let m = c.math;
                        self.rdchi(c, m, &mut b, &mut sig);
                    } else {
                        // the Fortran passes the module variable math as mat
                        let t = c.mth;
                        self.rdsig_math(c, t, izap, &mut b.at(1), &mut sig.at(1));
                    }
                } else {
                    self.lumpxs(c, mtl, mtl, &mut sig, &mut sig1, &mut b, &mut scr2);
                }

                //--loop over different covariance matrices for this reaction
                let mut mat1 = 0i32;
                let mut mt1 = 0i32;
                let (mut ld, mut ld1) = (0i32, 0i32);
                'il: for _il in 1..=nl {
                    let nc;
                    let mut ni;
                    if self.mfcov == 35 {
                        mat1 = 0;
                        mt1 = c.mth;
                        nc = 0;
                        ni = 1;
                    } else {
                        c.contio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        if self.mfcov == 34 && c.mth == 0 {
                            break 'il;
                        }
                        if self.mfcov == 34 {
                            mat1 = mat2;
                            mt1 = mt2;
                            ld = c.l1h;
                            ld1 = c.l2h;
                            nc = 0;
                            ni = c.n2h;
                        } else {
                            mat1 = c.l1h;
                            mt1 = c.l2h;
                            nc = c.n1h;
                            ni = c.n2h;
                        }
                        if mt1 == 0 {
                            c.error("covcal", "illegal mt1=0.", " ");
                        }
                    }
                    if ni > LOCM as i32 {
                        c.error("covcal", "storage exceeded in loc.", " ");
                    }
                    let mut iok = 1;
                    let mut found = false;
                    for i in 1..=self.nmt1 {
                        kmt1 = i;
                        if mt1 == self.mts[i as usize] && mat1 == self.mats[i as usize] {
                            found = true;
                            break;
                        }
                    }
                    // covariance matrix for mat1-mt1 is present in mfcov, but is
                    // not wanted by user.  flag this by setting iok=0, and later
                    // write a null matrix on the output file.
                    if !found {
                        iok = 0;
                    }

                    //--if necessary, redefine mat1 and mt1
                    // 220
                    if self.nas != 0 && mat1 == -self.matb[1] && mt1 == -self.mtb[1] {
                        if iok == 0 {
                            let strng = format!("must request mat1={} and mt1={}", ffmt::i(mat1, 3), ffmt::i(mt1, 3));
                            c.error("covcal", &strng, "on card 10.");
                        }
                        mat1 = self.matc[1];
                        mt1 = self.mtc[1];
                        kmtb = kmt1 as usize;
                    }

                    //--read in all sub-subsections for this matrix.
                    // 230
                    let mut li = 0i32;
                    let mut l = 1i32;
                    if nc > 0 {
                        let mut lty = 0;
                        for _ic in 1..=nc {
                            if c.iverf > 4 {
                                c.contio(self.nendf, 0, 0, &mut scr.at(l), &mut nb, &mut nw);
                                lty = c.l2h;
                            }
                            c.listio(self.nendf, 0, 0, &mut scr.at(l), &mut nb, &mut nw);
                            while nb != 0 {
                                c.moreio(self.nendf, 0, 0, &mut scr.at(l), &mut nb, &mut nw);
                            }
                            if iok != 0 {
                                if self.mfcov == 34 && (ld > self.legord || ld1 > self.legord) {
                                    continue;
                                }
                                if lty > 0 && lty < 4 {
                                    self.stand(c, &mut li, &mut l, &mut loc, lty, &mut scr);
                                }
                            }
                        }
                    }
                    let null_matrix;
                    if ni == 0 && li == 0 {
                        null_matrix = true;
                    } else {
                        if ni > 0 {
                            // 285
                            let ltyi = 0;
                            ni += li;
                            loop {
                                // 290
                                li += 1;
                                loc[li as usize] = l;
                                c.listio(self.nendf, 0, 0, &mut scr.at(l), &mut nb, &mut nw);
                                let np = c.n1h;
                                if c.l2h == 6 {
                                    scr[l + 2] = ((c.n1h - 1) / c.n2h) as f64;
                                }
                                scr[l + 4] = ltyi as f64;
                                l += nw;
                                while nb != 0 {
                                    if l > namx {
                                        c.error("covcal", "storage exceeded in scr.", "see namx.");
                                    }
                                    c.moreio(self.nendf, 0, 0, &mut scr.at(l), &mut nb, &mut nw);
                                    l += nw;
                                }
                                let locli = loc[li as usize] + 5;
                                if self.mfcov == 35 {
                                    let at = loc[li as usize];
                                    self.sumchk(c, &mut scr.at(at));
                                    self.covbin(c, &mut scr.at(at));
                                }
                                for i in 1..=np {
                                    scr[i + locli] = sigfig(scr[i + locli], NDIG, 0);
                                }
                                if li >= ni {
                                    break;
                                }
                            }
                        } else {
                            ni = li;
                        }
                        // 320
                        null_matrix = iok == 0;
                    }

                    if !null_matrix {
                        if self.mfcov == 34 {
                            if !(ld == self.legord && ld1 == self.ifissp) {
                                continue 'il;
                            }
                            ifoundmf34 = 1;
                        }

                        //--retrieve sigma for mt1, either from ngout or sig.
                        if kmt1 != nmts {
                            if mt1 < 851 || mt1 > 870 {
                                self.rdsig(c, mat1, mt1, izero, &mut b.at(1), &mut sig1.at(1));
                            } else {
                                self.lumpxs(c, mt1, mtl, &mut sig, &mut sig1, &mut b, &mut scr2);
                            }
                        } else {
                            for jg in 1..=nunion {
                                sig1[jg] = sig[jg];
                            }
                        }

                        if self.mfcov == 34 {
                            let (nscr4, matd, mth) = (self.nscr4, self.matd, c.mth);
                            self.rdlgnd(c, nscr4, matd, mth, ld, &mut b, &mut alp1);
                            self.rdlgnd(c, nscr4, matd, mt1, ld1, &mut b, &mut alp2);
                        }

                        //--generate covariance matrix using specified laws.
                        // The interval of eg in subsection i (0: not known yet, -1: none).
                        // It is the same for each jh.
                        let mut keg = vec![0i32; ni.max(0) as usize + 1];
                        for jg in 1..=nunion {
                            let eg = un[jg];
                            keg.fill(0);
                            for jh in 1..=nunion {
                                let ehr = un[jh];
                                self.ehr = ehr;
                                cov[jh] = 0.0;
                                for i in 1..=ni {
                                    let loci = loc[i as usize];
                                    'l510: {
                                        let lt = nint(scr[loci + 2]);
                                        let lb = nint(scr[loci + 3]);
                                        let ltyi = nint(scr[loci + 4]);
                                        let np = nint(scr[loci + 5]);
                                        if self.mfcov == 34 && (lb < 0 || lb == 3 || lb == 4 || lb == 7 || lb > 8) {
                                            let strng = format!("unpermitted for lb={}", ffmt::i(lb, 2));
                                            c.error("covcal", &strng, "in mf=34.");
                                        } else if self.mfcov == 35 && lb != 7 {
                                            let strng = format!("unpermitted for lb={}", ffmt::i(lb, 2));
                                            c.error("covcal", &strng, "in mf=35.");
                                        }
                                        // the energy windows (labels 340 to 346)
                                        let mut w345 = false;
                                        if ltyi == 0 {
                                            w345 = true;
                                        } else {
                                            if ltyi < 1 || ltyi > 3 || scr[loci] <= 0.0 || scr[loci + 1] <= scr[loci] {
                                                c.error("covcal", "data in scr(loci) is illegal.", " ");
                                            }
                                            if ltyi != 3 {
                                                // for lty = 1 and 2, apply energy window to mt groups
                                                if eg < scr[loci] || eg >= scr[loci + 1] {
                                                    break 'l510;
                                                }
                                                if ltyi == 2 {
                                                    w345 = true;
                                                }
                                            }
                                            if !w345 {
                                                // 340: for lty = 1 and 3, apply energy window to mt1 groups
                                                if ehr < scr[loci] || ehr >= scr[loci + 1] {
                                                    break 'l510;
                                                }
                                            }
                                        }
                                        if w345 {
                                            // 345: if necessary, apply ety energy window to mt1 groups
                                            if self.nas != 0
                                                && self.matb[1] < 0
                                                && mat1 == self.matc[1]
                                                && mt1 == self.mtc[1]
                                                && (ehr < self.ety1 || ehr >= self.ety2)
                                            {
                                                break 'l510;
                                            }
                                        }
                                        // 346
                                        let mut skip347 = false;
                                        if lb == 7 || lb > 8 {
                                            if self.mfcov == 35 && lb == 7 {
                                                skip347 = true;
                                            } else {
                                                let strng = format!("not coded for lb={}", ffmt::i(lb, 2));
                                                c.error("covcal", &strng, " ");
                                            }
                                        }
                                        if !skip347 && lb < 3 && lt > 0 {
                                            let strng = format!("lb={} when lt={}", ffmt::i(lb, 2), ffmt::i(lt, 2));
                                            c.error("covcal", &strng, " ");
                                        }
                                        // 347
                                        let locip4 = loci + 4;
                                        let locip6 = loci + 6;
                                        let mut nk1 = np - 1;

                                        if lb == 8 {
                                            //--separate treatment for lb=8
                                            if jh != jg {
                                                break 'l510;
                                            }
                                            let mut k = 0;
                                            let k2 = loop {
                                                k += 1;
                                                let k2 = k * 2;
                                                if eg >= scr[locip4 + k2] && eg < scr[locip6 + k2] {
                                                    break k2;
                                                }
                                                if k >= nk1 {
                                                    break 'l510;
                                                }
                                            };
                                            // assume flux is constant within a union group
                                            let xcv = (scr[locip6 + k2] - scr[locip4 + k2]) / (un[1 + jg] - un[jg]);
                                            cov[jh] = cov[jh] + scr[loci + 5 + k2] * xcv;
                                            break 'l510;
                                        }

                                        if lb == 7 {
                                            //--separate treatment for lb=7 (mf=35)
                                            let mut k = 0;
                                            loop {
                                                k += 1;
                                                if eg >= scr[locip6 + k - 1] && eg < scr[locip6 + k] {
                                                    break;
                                                }
                                                if k >= nk1 {
                                                    break 'l510;
                                                }
                                            }
                                            let mut l = 0;
                                            loop {
                                                l += 1;
                                                if ehr >= scr[locip6 + l - 1] && ehr < scr[locip6 + l] {
                                                    break;
                                                }
                                                if l >= nk1 {
                                                    break 'l510;
                                                }
                                            }
                                            let ifloc = if l >= k {
                                                locip6 + nk1 * np / 2 - (np - k + 1) * (np - k) / 2 + l - k
                                            } else {
                                                locip6 + nk1 * np / 2 - (np - l + 1) * (np - l) / 2 + k - l
                                            };
                                            cov[jh] = cov[jh] + scr[ifloc + np];
                                            break 'l510;
                                        }

                                        if lb == 6 {
                                            //--separate treatment for lb=6
                                            let mut k = 0;
                                            loop {
                                                k += 1;
                                                if eg >= scr[locip6 + k - 1] && eg < scr[locip6 + k] {
                                                    break;
                                                }
                                                if k >= nk1 {
                                                    break 'l510;
                                                }
                                            }
                                            let locnec = locip6 + np;
                                            let nl1 = lt - 1;
                                            let mut l = 0;
                                            loop {
                                                l += 1;
                                                if ehr >= scr[locnec + l - 1] && ehr < scr[locnec + l] {
                                                    break;
                                                }
                                                if l >= nl1 {
                                                    break 'l510;
                                                }
                                            }
                                            let ifloc = locnec + lt + (k - 1) * nl1 + l - 1;
                                            if self.mfcov == 34 {
                                                cov[jh] = cov[jh] + scr[ifloc] * alp1[jg] * alp2[jh];
                                            } else {
                                                cov[jh] = cov[jh] + scr[ifloc] * sig[jg] * sig1[jh];
                                            }
                                            break 'l510;
                                        }

                                        if lb == 5 {
                                            //--separate treatment for lb=5.
                                            let known = &mut keg[i as usize];
                                            if *known == 0 {
                                                let mut k = 0;
                                                *known = loop {
                                                    k += 1;
                                                    if eg >= scr[locip6 + k - 1] && eg < scr[locip6 + k] {
                                                        break k;
                                                    }
                                                    if k >= nk1 {
                                                        break -1;
                                                    }
                                                };
                                            }
                                            let k = *known;
                                            if k < 0 {
                                                break 'l510;
                                            }
                                            let mut l = 0;
                                            loop {
                                                l += 1;
                                                if ehr >= scr[locip6 + l - 1] && ehr < scr[locip6 + l] {
                                                    break;
                                                }
                                                if l >= nk1 {
                                                    break 'l510;
                                                }
                                            }
                                            let ifloc = if lt == 1 {
                                                // 390
                                                if l >= k {
                                                    locip6 + nk1 * np / 2 - (np - k + 1) * (np - k) / 2 + l - k
                                                } else {
                                                    locip6 + nk1 * np / 2 - (np - l + 1) * (np - l) / 2 + k - l
                                                }
                                            } else {
                                                locip6 + (k - 1) * nk1 + l - 1
                                            };
                                            if self.mfcov == 34 {
                                                cov[jh] = cov[jh] + scr[ifloc + np] * alp1[jg] * alp2[jh];
                                            } else {
                                                cov[jh] = cov[jh] + scr[ifloc + np] * sig[jg] * sig1[jh];
                                            }
                                            break 'l510;
                                        }

                                        //--integrated treatment for lb=0 thru lb=4.
                                        // 410
                                        let nlt = lt;
                                        let nk = np - nlt;
                                        nk1 = nk - 1;
                                        let nlt1 = nlt - 1;
                                        let known = &mut keg[i as usize];
                                        if *known == 0 {
                                            let mut k = 0;
                                            *known = loop {
                                                k += 1;
                                                let k2 = k * 2;
                                                if !(eg < scr[locip4 + k2] || eg >= scr[locip6 + k2]) {
                                                    break k;
                                                }
                                                // 430
                                                if k >= nk1 {
                                                    break -1;
                                                }
                                            };
                                        }
                                        if *known < 0 {
                                            break 'l510;
                                        }
                                        let k2 = *known * 2;
                                        let (locl, lend);
                                        if lb == 2 || lb == 3 {
                                            // 440
                                            if lb > 2 {
                                                locl = loci + nk * 2;
                                                lend = nlt1;
                                            } else {
                                                locl = loci;
                                                lend = nk1;
                                            }
                                        } else {
                                            if !(ehr >= scr[locip4 + k2] && ehr < scr[locip6 + k2]) {
                                                break 'l510;
                                            }
                                            // 490
                                            if lb == 4 {
                                                // 450
                                                locl = loci + nk * 2;
                                                lend = nlt1;
                                            } else if lb == 0 {
                                                // 500
                                                cov[jh] = cov[jh] + scr[loci + 5 + k2];
                                                break 'l510;
                                            } else {
                                                if self.mfcov == 34 {
                                                    cov[jh] = cov[jh] + scr[loci + 5 + k2] * alp1[jg] * alp2[jh];
                                                } else {
                                                    cov[jh] = cov[jh] + scr[loci + 5 + k2] * sig[jg] * sig1[jh];
                                                }
                                                break 'l510;
                                            }
                                        }
                                        // 460
                                        let loclp4 = locl + 4;
                                        let loclp6 = locl + 6;
                                        let mut l = 0;
                                        let l2 = loop {
                                            l += 1;
                                            let l2 = l * 2;
                                            if ehr >= scr[loclp4 + l2] && ehr < scr[loclp6 + l2] {
                                                break l2;
                                            }
                                            if l >= lend {
                                                break 'l510;
                                            }
                                        };
                                        // 480
                                        if lb == 4 {
                                            let mut m = 0;
                                            let m2 = loop {
                                                m += 1;
                                                let m2 = m * 2;
                                                if eg >= scr[loclp4 + m2] && ehr < scr[loclp6 + m2] {
                                                    break m2;
                                                }
                                                if m >= lend {
                                                    break 'l510;
                                                }
                                            };
                                            // 484
                                            if self.mfcov == 34 {
                                                cov[jh] = cov[jh]
                                                    + scr[loci + 5 + k2]
                                                        * scr[locl + 5 + m2]
                                                        * scr[locl + 5 + l2]
                                                        * alp1[jg]
                                                        * alp2[jh];
                                            } else {
                                                cov[jh] = cov[jh]
                                                    + scr[loci + 5 + k2]
                                                        * scr[locl + 5 + m2]
                                                        * scr[locl + 5 + l2]
                                                        * sig[jg]
                                                        * sig1[jh];
                                            }
                                            break 'l510;
                                        }
                                        // 486
                                        if self.mfcov == 34 {
                                            cov[jh] =
                                                cov[jh] + scr[loci + 5 + k2] * scr[locl + 5 + l2] * alp1[jg] * alp2[jh];
                                        } else {
                                            cov[jh] =
                                                cov[jh] + scr[loci + 5 + k2] * scr[locl + 5 + l2] * sig[jg] * sig1[jh];
                                        }
                                    }
                                    // 510
                                }
                                // 520
                            }

                            //--write one row of the covariance matrix on scratch tape.
                            let mut jgend = 0;
                            for ih in 1..=nunion {
                                if cov[ih] != zero {
                                    jgend = ih;
                                }
                            }
                            if jgend == 0 {
                                if jg < nunion {
                                    continue;
                                }
                                jgend = 1;
                            }
                            // 540
                            c.mfh = self.mfcov;
                            c.math = self.matd;
                            c.mth = self.mts[nmts as usize];
                            if self.mfcov == 34 {
                                b[1] = ld as f64;
                                b[2] = ld1 as f64;
                            } else {
                                b[1] = 0.0;
                                b[2] = 0.0;
                            }
                            b[3] = mat1 as f64;
                            b[4] = mt1 as f64;
                            b[5] = jgend as f64;
                            b[6] = jg as f64;
                            let mut ibase = 6;
                            let mut ic = ibase;
                            for ij in 1..=jgend {
                                ic += 1;
                                if self.mfcov == 34 {
                                    b[ic] = cov[ij] * (sig[jg] * flx[jg]) * (sig1[ij] * flx[ij]);
                                } else {
                                    b[ic] = cov[ij] * flx[jg] * flx[ij];
                                }
                                if (ic - ibase) >= c.npage || ij == jgend {
                                    if ibase != 0 {
                                        c.listio(0, 0, nscr1, &mut b.at(1), &mut nb, &mut ic);
                                        ibase = 0;
                                        ic = 0;
                                    } else {
                                        c.moreio(0, 0, nscr1, &mut b.at(1), &mut nb, &mut ic);
                                        ic = 0;
                                    }
                                }
                            }
                            // 570
                        }
                        continue 'il;
                    }

                    //--write a null covariance matrix on scratch tape.
                    // 600
                    c.mth = self.mts[nmts as usize];
                    c.math = self.matd;
                    c.mfh = self.mfcov;
                    b[1] = 0.0;
                    b[2] = 0.0;
                    b[3] = mat1 as f64;
                    b[4] = mt1 as f64;
                    b[5] = 1.0;
                    b[6] = nunion as f64;
                    b[7] = 0.0;
                    nw = 7;
                    c.listio(0, 0, nscr1, &mut b.at(1), &mut nb, &mut nw);

                    //--close loop over subsections of mfcov
                    // 650
                }
                // 660
                c.asend(0, nscr1);

                //--check if we found the MF34 l,l1 sub-subsection
                if self.mfcov == 34 && ifoundmf34 == 0 {
                    let strng = format!(
                        "no sub-subsection for l={} and l1={}",
                        ffmt::i(self.legord, 2),
                        ffmt::i(self.ifissp, 2)
                    );
                    c.error("covcal", &strng, "in mf=34.");
                }

                //--close loop over sections of mfcov
            }
            // 700
            // if necessary, redefine one mats(i)-mts(i) pair
            if kmtb > 0 {
                self.mats[kmtb] = self.matc[1];
                self.mts[kmtb] = self.mtc[1];
            }
        }

        //--covcal is finished
        // 1000
        c.afend(0, nscr1);
        c.amend(0, nscr1);
        c.atend(0, nscr1);
        let time = c.timer();
        if self.mf33 > 0 || self.mfcov != 33 {
            let s = format!(
                "\n covariances calculated for {} reactions and {} groups{}{}s",
                ffmt::i(nmts, 2),
                ffmt::i(nunion, 4),
                " ".repeat(13),
                ffmt::f(time, 8, 1)
            );
            c.io.so(&s);
            c.io.se(&s);
        }
        self.flx = flx;
        self.sig = sig;
        self.cov = cov;
    }

    /// Compute the row sums of an MF35 covariance matrix and the spectrum
    /// integrals on its energy grid, do the endf "zero-sum" test, and if
    /// necessary correct the matrix elements (ENDF manual, section 35.3).
    pub(super) fn sumchk(&mut self, c: &mut Ctx, covl: &mut F) {
        let stst = 1.0e-5f64;
        let sml = 1.0e-30f64;

        //--check for required symmetry and lb=7 flags
        let isym = nint(covl[3]);
        let lb = nint(covl[4]);
        if isym != 1 {
            c.error("sumchk", "endf file error", "mf35 matrix must be symmetric");
        }
        if lb != 7 {
            c.error("sumchk", "endf file error", "mf35 matrix lb flag must be 7");
        }
        let mut ibase = 6;
        let ne = nint(covl[ibase]);
        if ne > self.ncove {
            c.error("sumchk", "ne, ncove mismatch", " ");
        }
        let ne1 = ne - 1;

        //--reserve space for ne1 row (column) sums
        //--and ne1 spectrum integrals.
        let mut rcs = vec![0.0f64; ne1.max(0) as usize + 1];
        let mut spc = vec![0.0f64; ne1.max(0) as usize + 1];

        //--accumulate the sum over rows (or columns) and a cumulative sum
        //--of all matrix elements.
        ibase += ne;
        let mut sumt = 0.0f64;
        for i in 1..=ne1 {
            for j in i..=ne1 {
                ibase += 1;
                rcs[i as usize] = rcs[i as usize] + covl[ibase];
                sumt = sumt + covl[ibase];
                if j > i {
                    rcs[j as usize] = rcs[j as usize] + covl[ibase];
                    sumt = sumt + covl[ibase];
                }
            }
        }

        //--get multigroup spectrum integrals on the covariance matrix
        //--energy grid (needed for zero-sum rule test).
        self.spcint(c, covl, &mut spc, ne1);

        //--perform zero-sum test on the covariance matrix and apply
        //--correction if needed.
        let mut is = 0;
        let mut i = 1;
        while is == 0 && i < ne1 {
            if (rcs[i as usize] / spc[i as usize]) > stst {
                is += 1;
            }
            i += 1;
        }
        if is == 0 {
            c.mess("sumchk", "zero-sum test passed", " ");
        } else {
            c.mess("sumchk", "zero-sum test failed", "applying normalization correction");
            ibase = ne + 6;
            for i in 1..=ne1 {
                for j in i..=ne1 {
                    ibase += 1;
                    let (iu, ju) = (i as usize, j as usize);
                    covl[ibase] = covl[ibase] - spc[iu] * rcs[ju] - spc[ju] * rcs[iu] + spc[iu] * spc[ju] * sumt;
                    if covl[ibase].abs() < sml {
                        covl[ibase] = 0.0;
                    }
                }
            }
        }
    }

    /// Read the spectrum from nendf2 (MF5 LF=1, or MF6 LAW=1 LANG=1) and
    /// integrate it over the groups of the covariance matrix energy grid.
    #[allow(unused_assignments)]
    fn spcint(&mut self, c: &mut Ctx, covm: &F, spc: &mut [f64], ne1: i32) {
        const NNW: usize = 10000;
        let (mut nb, mut nw) = (0i32, 0i32);
        let mut b = RV::new(NNW + SLACK);

        //--allocate scratch storage and initialize the spectrum
        //--integral array
        let mut scr3 = RV::new(NNW + SLACK);
        for i in 1..=ne1 {
            spc[i as usize] = 0.0;
        }
        let mtt = c.mth;

        //--read the endf2 input tape until reach the required mf/mtt
        let nendf2 = self.nendf2;
        c.repoz(nendf2);
        c.tpidio(nendf2, 0, 0, &mut b.at(1), &mut nb, &mut nw);
        c.contio(nendf2, 0, 0, &mut b.at(1), &mut nb, &mut nw);
        let m = c.math;
        c.findf(m, 3, 0, nendf2);
        let mut mf56;
        loop {
            c.contio(nendf2, 0, 0, &mut b.at(1), &mut nb, &mut nw);
            if c.mfh == 0 && c.mth == 0 {
                c.contio(nendf2, 0, 0, &mut b.at(1), &mut nb, &mut nw);
            }
            mf56 = 0;
            if (c.mfh == 5 || c.mfh == 6) && c.mth == mtt {
                mf56 = c.mfh;
            }
            if c.mfh > 6 {
                mf56 = 999;
            }
            if mf56 > 0 {
                break;
            }
            c.tosend(nendf2, 0, 0, &mut b.at(1));
        }
        if mf56 == 999 {
            let strng = format!("no mf5 or mf6, mt={} spectrum on nendf2", ffmt::i(mtt, 3));
            c.error("spcint", &strng, " ");
        }
        let nk = c.n1h;
        let (mut pe, mut enext, mut idis) = (0.0f64, 0.0f64, 0i32);
        let mut aaa = 0.0f64;
        if mf56 == 5 {
            //--loop over the nk subsections.  First subsection is always a
            //--tab1 regardless of subsequent lf flag.
            for _k in 1..=nk {
                c.tab1io(nendf2, 0, 0, &mut scr3.at(1), &mut nb, &mut nw);
                let lf = nint(scr3[4]);
                if lf != 1 {
                    let strng = format!("not ready for lf = {}", ffmt::i(lf, 2));
                    c.error("spcint", &strng, " ");
                }
                let nr1 = nint(scr3[5]);
                let np1 = nint(scr3[6]);
                let ib = 6 + 2 * (nr1 + np1);
                c.tab2io(nendf2, 0, 0, &mut scr3.at(ib), &mut nb, &mut nw);
                let nr2 = nint(scr3[ib + 4]);
                let np2 = nint(scr3[ib + 5]);
                let ib2 = ib + 6 + 2 * nr2;
                let mut iloop = 0;
                let mut ibx = 0;

                //--loop over tab1 spectrum data.  Use the first
                //--spectrum whose incident energy equals or exceeds
                //--the covariance matrix lower energy bound.
                while iloop <= np2 {
                    iloop += 1;
                    c.tab1io(nendf2, 0, 0, &mut scr3.at(ib2), &mut nb, &mut nw);
                    if nb != 0 {
                        ibx = ib2 + nw;
                    }
                    while nb != 0 {
                        c.moreio(nendf2, 0, 0, &mut scr3.at(ibx), &mut nb, &mut nw);
                        ibx += nw;
                        if ibx >= NNW as i32 {
                            c.error("spcint", "array overflow", " ");
                        }
                    }
                    let esp = scr3[ib2 + 1];
                    if esp >= covm[1] {
                        let (mut ir, mut ip) = (1, 2);
                        c.terpa(&mut pe, esp, &mut enext, &mut idis, &scr3.at(1), &mut ip, &mut ir);
                        ir = 1;
                        ip = 2;
                        for i in 1..=ne1 {
                            let elow = covm[i + 6];
                            let ehigh = covm[i + 7];
                            c.intega(&mut aaa, elow, ehigh, &scr3.at(ib2), &mut ip, &mut ir);
                            spc[i as usize] = spc[i as usize] + pe * aaa;
                        }
                        iloop = np2 + 1;
                    }
                }
            }
        } else if mf56 == 6 {
            //--general format is a loop over nk, but the neutron (zap=1)
            //--should be the first particle defined, therefore restrict
            //--the do loop to a single iteration.
            let nnk = 1;
            for _k in 1..=nnk {
                c.tab1io(nendf2, 0, 0, &mut scr3.at(1), &mut nb, &mut nw);
                let izap = nint(scr3[1]);
                if izap != 1 {
                    let strng = format!(
                        "looking for mf=6,mt={},izap=1 but found izap ={}",
                        ffmt::i(mtt, 3),
                        ffmt::i(nint(scr3[1]), 5)
                    );
                    c.error("spcint", &strng, " ");
                }
                let law = nint(scr3[4]);
                if law != 1 {
                    let strng = format!("not ready for mf=6, mt={}, law = {}", ffmt::i(mtt, 3), ffmt::i(law, 2));
                    c.error("spcint", &strng, " ");
                }
                let nr1 = nint(scr3[5]);
                let np1 = nint(scr3[6]);
                let ib = 6 + 2 * (nr1 + np1);
                c.tab2io(nendf2, 0, 0, &mut scr3.at(ib), &mut nb, &mut nw);
                let lep = nint(scr3[ib + 3]);
                let nr2 = nint(scr3[ib + 4]);
                let np2 = nint(scr3[ib + 5]);
                let ib2 = ib + 6 + 2 * nr2;
                let mut iloop = 0;

                //--loop over list spectrum data.  Use the first spectrum
                //--whose incident energy equals or exceeds the covariance
                //--matrix lower energy bound.  When found, convert it into an
                //--equivalent tab1 record (over the tab2 record at a(ib)) and
                //--use intega to get the spectrum integral.
                while iloop <= np2 {
                    iloop += 1;
                    c.listio(nendf2, 0, 0, &mut scr3.at(ib2), &mut nb, &mut nw);
                    let mut ib2x = ib2 + nw;
                    while nb != 0 {
                        c.moreio(nendf2, 0, 0, &mut scr3.at(ib2x), &mut nb, &mut nw);
                        ib2x += nw;
                    }
                    let esp = scr3[ib2 + 1];
                    let nwl = nint(scr3[ib2 + 4]);
                    let nep = nint(scr3[ib2 + 5]);
                    if esp >= covm[1] {
                        let (mut ir, mut ip) = (1, 2);
                        c.terpa(&mut pe, esp, &mut enext, &mut idis, &scr3.at(1), &mut ip, &mut ir);
                        let mut indx1 = ib + 6;
                        scr3[ib] = 0.0;
                        scr3[ib + 1] = 0.0;
                        scr3[ib + 2] = 0.0;
                        scr3[ib + 3] = 0.0;
                        scr3[ib + 4] = 1.0;
                        scr3[ib + 5] = nep as f64;
                        scr3[ib + 6] = nep as f64;
                        scr3[ib + 7] = lep as f64;
                        let step = nwl / nep;
                        let mut i = 1;
                        while i <= nep {
                            indx1 += 2;
                            scr3[indx1] = scr3[ib2 + i + 6];
                            scr3[indx1 + 1] = scr3[ib2 + i + 7];
                            i += step;
                        }
                        ir = 1;
                        ip = 2;
                        for i in 1..=ne1 {
                            let elow = covm[i + 6];
                            let ehigh = covm[i + 7];
                            c.intega(&mut aaa, elow, ehigh, &scr3.at(ib), &mut ip, &mut ir);
                            spc[i as usize] = spc[i as usize] + pe * aaa;
                        }
                    }
                    iloop = np2 + 1;
                }
            }
        }
    }

    /// Divide the MF35 covariances (of the bin probabilities) by the bin
    /// widths, to get the covariances of the probability distribution.
    pub(super) fn covbin(&mut self, c: &mut Ctx, covl: &mut F) {
        c.mess("covbin", "converting mf35 convariance data to errorj format", " ");
        let ibase = 6;
        let ng = nint(covl[6]) - 1;
        let mut midx = ibase + ng + 1;
        for i in 1..=ng {
            let dei = covl[ibase + i + 1] - covl[ibase + i];
            for j in i..=ng {
                let dej = covl[ibase + j + 1] - covl[ibase + j];
                midx += 1;
                covl[midx] = covl[midx] / (dei * dej);
            }
        }
    }

    /// Read and store the appropriate data from nstan.
    fn stand(&mut self, c: &mut Ctx, li: &mut i32, l: &mut i32, loc: &mut [i32], lty: i32, scr: &mut RV) {
        let (mut nb, mut nw) = (0i32, 0i32);
        self.elr = sigfig(c.c1h, NDIG, 0);
        self.ehr = sigfig(c.c2h, NDIG, 0);
        let mut matstd = c.l1h;
        let mut mtstd = c.l2h;

        //--redefine standard if necessary
        if self.nas > 0 {
            for i in 1..=self.nas as usize {
                if matstd == self.matb[i] && mtstd == self.mtb[i] {
                    matstd = self.matc[i];
                    mtstd = self.mtc[i];
                    break;
                }
            }
        }
        let nstan = self.nstan;
        c.findf(matstd, self.mfcov, mtstd, nstan);
        c.contio(nstan, 0, 0, &mut scr.at(*l), &mut nb, &mut nw);

        //--first subsection is the one we want
        c.contio(nstan, 0, 0, &mut scr.at(*l), &mut nb, &mut nw);
        let nc = c.n1h;
        let ni = c.n2h;

        //--skip over nc sub-subsections
        for _ic in 1..=nc {
            c.contio(nstan, 0, 0, &mut scr.at(*l), &mut nb, &mut nw);
            c.listio(nstan, 0, 0, &mut scr.at(*l), &mut nb, &mut nw);
            while nb != 0 {
                c.moreio(nstan, 0, 0, &mut scr.at(*l), &mut nb, &mut nw);
            }
        }

        //--loop over ni sub-subsections
        for _ii in 1..=ni {
            c.listio(nstan, 0, 0, &mut scr.at(*l), &mut nb, &mut nw);
            *li += 1;
            loc[*li as usize] = *l;
            scr[*l] = self.elr;
            scr[1 + *l] = self.ehr;
            if c.l2h == 6 {
                scr[*l + 2] = ((c.n1h - 1) / c.n2h) as f64;
            }
            scr[*l + 4] = lty as f64;
            let np = c.n1h;
            *l += nw;
            while nb != 0 {
                c.moreio(nstan, 0, 0, &mut scr.at(*l), &mut nb, &mut nw);
                *l += nw;
            }
            let locli = loc[*li as usize] + 5;
            for i in 1..=np {
                scr[i + locli] = sigfig(scr[i + locli], NDIG, 0);
            }
        }
    }

    /// Read the cross sections of the component MTs for a lumped
    /// covariance MT.
    pub(super) fn lumpxs(
        &mut self,
        c: &mut Ctx,
        mti: i32,
        mtk: i32,
        sig: &mut RV,
        sig1: &mut RV,
        b: &mut RV,
        scr2: &mut RV,
    ) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let izero = 0;
        let mut mtl = 0;
        let mut l = 0;
        while mtl != mti && l < self.nlump {
            l += 1;
            mtl = self.lump[1 + 2 * (l - 1)];
        }
        let nmtl = self.lump[1 + 2 * (l - 1) + 1];
        for i in 1..=self.nunion {
            if mti == mtk {
                sig[i] = 0.0;
            } else {
                sig1[i] = 0.0;
            }
        }

        //--loop over component mts
        let loc = self.nlmt * (l - 1);
        for i in 1..=nmtl {
            let mtd = self.lmt[i + loc];
            c.findf(self.matd, self.mfcov, mtd, self.nscr3);
            c.contio(self.nscr3, 0, 0, &mut scr2.at(1), &mut nb, &mut nw);
            self.za = c.c1h;
            self.awr = c.c2h;
            self.rdsig(c, self.matd, mtd, izero, &mut b.at(1), &mut scr2.at(1));
            for j in 1..=self.nunion {
                if mti == mtk {
                    sig[j] = sig[j] + scr2[j];
                } else {
                    sig1[j] = sig1[j] + scr2[j];
                }
            }
        }
    }
}

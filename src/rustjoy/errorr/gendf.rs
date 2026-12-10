//! ERRORR and the GENDF (multigroup) tapes: condense the input GENDF tape
//! (ngchk), collapse it to the union grid (colaps) and read cross sections
//! from it (rdsig, rdgout).

use super::{Errorr, NDIG, SLACK};
use crate::endf::Ctx;
use crate::farr::{F, RV};
use crate::ffmt;
use crate::fmath::nint;
use crate::util::sigfig;

impl Errorr {
    /// Read through the input ngout tape (which may have data for several
    /// materials, temperatures, Legendre orders and sigma-0 values) and
    /// write the materials and temperature of interest, with only the
    /// infinitely dilute data and the P0 and P1 moments, on nscr5.
    #[allow(unused_assignments)] // buffers are sized at first use, as in the Fortran
    pub(super) fn ngchk(&mut self, c: &mut Ctx) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let (mut nt, mut ntwds) = (0i32, 0i32);
        // t(17) and c1(6) in the Fortran; a binary tomend reads a whole
        // record into them (see the plan notes)
        let mut t = RV::new(17 + SLACK);
        let mut c1 = RV::new(6 + SLACK);
        let matds = self.matd;
        let mut matsofar: Vec<i32> = Vec::new();
        if self.nmt1 > 0 {
            matsofar = vec![0; self.nmt1 as usize + 2];
        }

        self.nscr5 = 18;
        if self.ngout < 0 {
            self.nscr5 = -18;
        }
        c.openz(self.nscr5, 1);

        //--first verify that this is a gendf-formatted tape, then
        //  look for the user specified material, matd.
        c.repoz(self.ngout);
        c.nsh = 0;
        let mut iloop = 0;
        let mut mloop = 0usize;
        c.tpidio(self.ngout, self.nscr5, 0, &mut t.at(1), &mut nt, &mut ntwds);
        let mut scr1 = RV::new(0);
        let mut scrl = RV::new(0);
        let mut gscr = RV::new(0);
        'mats: loop {
            // 100
            loop {
                iloop += 1;
                c.contio(self.ngout, 0, 0, &mut c1.at(1), &mut nb, &mut nw);
                if iloop == 1 && nint(c1[5]) != -1 {
                    let strng = format!("ngout = {} is not a gendf tape", ffmt::i(self.ngout, 2));
                    c.error("ngchk", &strng, "");
                }
                if c.math == -1 {
                    let strng = format!("can't find matd {} on the gendf tape", ffmt::i(self.matd, 4));
                    c.error("ngchk", &strng, "");
                }
                if c.math == 0 {
                    continue;
                }
                if c.math != self.matd {
                    c.tomend(self.ngout, 0, 0, &mut t.at(1));
                    iloop = 0;
                    continue;
                }
                break;
            }

            //--now look for user requested temperature
            scr1 = RV::new(c.npage as usize + 50 + SLACK);
            let (nbsave, nwsave);
            loop {
                // 200
                if c.math == -1 {
                    let strng = format!("can't find tempin = {}K on the gendf tape", ffmt::e1p(self.tempin, 10, 4));
                    c.error("ngchk", &strng, "");
                }
                c.listio(self.ngout, 0, 0, &mut scr1.at(1), &mut nb, &mut nw);
                let (nbs, nws) = (nb, nw);
                if self.tempin == 0.0 && scr1[1] <= 0.1 {
                    nbsave = nbs;
                    nwsave = nws;
                    break;
                }
                if self.tempin < 1.0e4 && (self.tempin - scr1[1]).abs() > 0.1 {
                    c.tomend(self.ngout, 0, 0, &mut c1.at(1));
                    c.contio(self.ngout, 0, 0, &mut c1.at(1), &mut nb, &mut nw);
                    continue;
                }
                if self.tempin >= 1.0e4 && ((scr1[1] / self.tempin) < 0.9999 || (scr1[1] / self.tempin) > 1.0001) {
                    c.tomend(self.ngout, 0, 0, &mut c1.at(1));
                    continue;
                }
                nbsave = nbs;
                nwsave = nws;
                break;
            }

            //--found material and temperature, now create a new gendf
            //  tape with just this material, just this temperature, just
            //  the infinitely dilute sig0 data and just the p0 and p1 data.
            // 300
            let ns0 = nint(c1[4]);
            let ntw = nint(c1[6]);
            if ns0 != 1 {
                c1[4] = 1.0;
            }
            c.nsh = 1;
            c.contio(0, self.nscr5, 0, &mut c1.at(1), &mut nb, &mut nw);
            let nng = nint(scr1[3]);
            let ngg = nint(scr1[4]);
            let mut nwl = nint(scr1[5]);
            let mut newnwl = nint(c1[4]) + nint(c1[6]) + nng + 2;
            if ngg != 0 {
                scr1[4] = 0.0;
            }
            if newnwl != nwl {
                scr1[5] = newnwl as f64;
            }
            scrl = RV::new(nwl.max(0) as usize + 6 + SLACK);
            for k in 1..=nwsave {
                scrl[k] = scr1[k];
            }
            let mut i = 1;
            if nbsave != 0 {
                nb = nbsave;
                nw = nwsave;
                while nb != 0 {
                    i += nw;
                    c.moreio(self.ngout, 0, 0, &mut scr1.at(1), &mut nb, &mut nw);
                    for k in 0..nw {
                        scrl[i + k] = scr1[1 + k];
                    }
                }
            }

            let mut lgscr = newnwl + 6;
            gscr = RV::new(lgscr as usize + SLACK);
            for k in 1..=6 {
                gscr[k] = scrl[k]; // list header
            }
            for k in 7..=6 + ntw {
                gscr[k] = scrl[k]; // title words
            }
            gscr[7 + ntw] = scrl[7 + ntw]; // first sig-0 only
            for k in 0..=nng {
                gscr[8 + ntw + k] = scrl[7 + ntw + ns0 + k]; // n-group e mesh
            }
            gscr[9 + ntw + nng] = 0.0; // no g-group mesh
            c.listio(0, self.nscr5, 0, &mut gscr.at(1), &mut nb, &mut nw);
            let mut i = 1;
            while nb != 0 {
                i += nw;
                c.moreio(0, self.nscr5, 0, &mut gscr.at(i), &mut nb, &mut nw);
            }
            c.afend(self.nscr5, 0); // mf1/mt451 done, but no send card used

            c.contio(self.ngout, 0, 0, &mut c1.at(1), &mut nb, &mut nw); // read mf1/mt451 fend record
            c.contio(self.ngout, 0, 0, &mut c1.at(1), &mut nb, &mut nw); // first cont record of next mf
            let mut mfnow = c.mfh;

            //--finished with the new mf1/mt451 section, now loop over
            //  possible mf3, mf5, mf6 and mf8 sections
            for mftest in [3, 5, 6, 8] {
                // 400
                let mut lenscrl = c.npage + 6;
                scrl = RV::new(lenscrl as usize + SLACK);
                while mfnow == mftest {
                    let nl = nint(c1[3]);
                    let mut nlnew = nl;
                    if nl > 1 {
                        nlnew = 1;
                    }
                    if nl > 1 && c.mfh != 3 {
                        nlnew = 2;
                    }
                    let nz = nint(c1[4]);
                    let nznew = 1;
                    let ng = nint(c1[6]);
                    for k in 1..=6 {
                        gscr[k] = c1[k];
                    }
                    gscr[3] = nlnew as f64;
                    gscr[4] = nznew as f64;
                    c.contio(0, self.nscr5, 0, &mut gscr.at(1), &mut nb, &mut nw);
                    let mut ig = 1;
                    while ig < ng {
                        c.listio(self.ngout, 0, 0, &mut scr1.at(1), &mut nb, &mut nw);
                        let ng2 = nint(scr1[3]);
                        nwl = nint(scr1[5]) + 6;
                        ig = nint(scr1[6]);
                        if nb == 0 {
                            for k in 1..=nwl {
                                scrl[k] = scr1[k];
                            }
                        } else {
                            if nwl > lenscrl {
                                lenscrl = nwl;
                                scrl = RV::new(lenscrl as usize + SLACK);
                            }
                            for k in 1..=nw {
                                scrl[k] = scr1[k];
                            }
                            let mut i2 = nw;
                            while nb != 0 {
                                c.moreio(self.ngout, 0, 0, &mut scr1.at(1), &mut nb, &mut nw);
                                let i1 = i2 + 1;
                                i2 += nw;
                                for k in 0..=(i2 - i1) {
                                    scrl[i1 + k] = scr1[1 + k];
                                }
                            }
                        }
                        newnwl = nlnew * nznew * ng2;
                        if (newnwl + 6) > lgscr {
                            lgscr = newnwl + 6;
                            gscr = RV::new(lgscr as usize + SLACK);
                        }
                        for k in 1..=6 {
                            gscr[k] = scrl[k];
                        }
                        if nint(gscr[5]) != newnwl {
                            gscr[5] = newnwl as f64;
                        }
                        let mut j = 6;
                        let step = (nl * nz) as usize;
                        let mut ii = 7;
                        while ii <= nwl {
                            for kk in 1..=nlnew {
                                j += 1;
                                let k = ii + kk - 1;
                                gscr[j] = scrl[k];
                            }
                            ii += step as i32;
                        }
                        c.listio(0, self.nscr5, 0, &mut gscr.at(1), &mut nb, &mut nw);
                        let mut i1 = 1;
                        while nb != 0 {
                            i1 += nw;
                            c.moreio(0, self.nscr5, 0, &mut gscr.at(i1), &mut nb, &mut nw);
                        }
                    }
                    c.asend(self.nscr5, 0);
                    c.contio(self.ngout, 0, 0, &mut scr1.at(1), &mut nb, &mut nw); // should be send
                    if c.mfh != mfnow || c.mth != 0 {
                        c.error("ngchk", "ngout records out of order", "");
                    }
                    c.contio(self.ngout, 0, 0, &mut c1.at(1), &mut nb, &mut nw); // next mf/mt
                    mfnow = c.mfh;
                }
            }

            //--finished with all relevant mf's for this material:
            //  write material end record on the condensed GENDF tape
            c.amend(self.nscr5, 0);

            if self.nmt1 == 0 {
                break 'mats;
            }
            //-- rewind the input GENDF tape
            c.repoz(self.ngout);
            loop {
                // 500
                mloop += 1;
                matsofar[mloop] = self.matd;
                if mloop as i32 > self.nmt1 {
                    break 'mats;
                }
                //-- check nmt1 list for more materials ... but don't
                //   process any matn more than once.
                self.matd = self.mats[mloop];
                if (1..=mloop).any(|i| self.matd == matsofar[i]) {
                    continue;
                }
                break;
            }
            iloop = 0;
            c.tpidio(self.ngout, 0, 0, &mut t.at(1), &mut nt, &mut ntwds);
        }

        //-- all done: restore original matd and write tape end record
        self.matd = matds;
        c.atend(self.nscr5, 0);

        //-- rewind the original and condensed gendf tapes
        c.repoz(self.ngout);
        c.repoz(self.nscr5);
        drop((scr1, scrl, gscr));
    }

    /// Collapse (or expand) all MTs on unit ngout to the union grid, and
    /// write the new data onto a new gout tape (ngout=-10). The cross
    /// section and the flux are taken as constant within an input group.
    pub(super) fn colaps(&mut self, c: &mut Ctx) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let nt = 1;
        let ngg = 0;
        let big = 1.0e10f64;
        let zero = 0.0f64;

        if self.iwt != 0 {
            self.egnwtf(c);
        }
        let ntp = -10; // careful ... must match ngout (grpav) and ntape (errorr)!
        let mut matn = 0;
        let nun1 = self.nunion + 1;
        c.repoz(self.ngout);
        c.repoz(ntp);
        let mut er = 0.0f64;
        let mut ea3 = 0.0f64;
        let mut flxa;
        let mut xnua;
        let mut siga;
        let mut ea1;
        let mut ea2;

        //--test that ngout is really a groupr output tape
        //--then set scratch space based on problem dependent variables
        // (scr has 17 words in the Fortran; a binary contio of a LIST
        // record reads the whole record into it)
        let mut scr = RV::new(17 + c.npage as usize + 50 + SLACK);
        c.tpidio(self.ngout, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        c.contio(self.ngout, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        if c.n1h != -1 {
            c.error("colaps", "ngout is not a groupr output tape", " ");
        }
        c.contio(self.ngout, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        c.repoz(self.ngout);
        let mut nwscr = if self.mffis != 6 {
            17.max(c.n1h + 6).max(self.nunion + 10)
        } else {
            17.max(3 * c.n1h + 13).max(self.nunion + 10)
        };
        if nwscr < c.npage + 50 {
            nwscr = c.npage + 50;
        }
        let mut scr = RV::new(nwscr as usize + SLACK);
        c.nsh = 0;
        c.tpidio(self.ngout, ntp, 0, &mut scr.at(1), &mut nb, &mut nw);
        let mut ela = RV::new(0);
        let mut scr18 = RV::new(0);
        let mut scr0 = RV::new(0);

        //--loop over tape
        'tape: loop {
            // 110
            c.contio(self.ngout, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            if c.math == -1 {
                break 'tape;
            }
            if c.mfh != 1 || c.mth != 451 {
                c.error("colaps", "did not find expected mf1, mt451.", " ");
            }
            if c.math == matn {
                // skip later temperatures for this material
                c.tomend(self.ngout, 0, 0, &mut scr.at(1));
                continue 'tape;
            }
            // 120
            let ntw = c.n2h;
            scr[6] = 1.0;
            c.contio(0, ntp, 0, &mut scr.at(1), &mut nb, &mut nw);
            matn = c.math;
            let nsigz = c.l2h;
            c.listio(self.ngout, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            self.tempin = c.c1h;
            if nw > nwscr {
                c.error("colaps", "storage exceeded.", " ");
            }
            let mut is = 1;
            let ng = c.l1h;
            while nb != 0 {
                is += nw;
                if is > nwscr {
                    c.error("colaps", "storage exceeded.", " ");
                }
                c.moreio(self.ngout, 0, 0, &mut scr.at(is), &mut nb, &mut nw);
            }
            let ng1 = ng + 1;
            ela = RV::new(ng1.max(0) as usize + 8);
            let is = 6 + ntw + nsigz;
            for i in 1..=ng1 {
                ela[i] = sigfig(scr[i + is], NDIG, 0);
            }
            if ela[1] > self.un[1] {
                c.error("colaps", "ngout group structure does not span union grid.", " ");
            }
            scr[3] = self.nunion as f64;
            scr[4] = ngg as f64;
            scr[5] = (nt + self.cl_nz + nun1 + 1) as f64;
            scr[6] = 0.0;
            scr[7] = 0.0;
            scr[8] = big;
            for i in 1..=nun1 {
                scr[8 + i] = self.un[i];
            }
            scr[9 + nun1] = 0.0;
            nw = 3 + nun1;
            c.listio(0, ntp, 0, &mut scr.at(1), &mut nb, &mut nw);
            let mut is = 1;
            while nb != 0 {
                is += nw;
                if is > nwscr {
                    c.error("colaps", "storage exceeded.", " ");
                }
                c.moreio(0, ntp, 0, &mut scr.at(is), &mut nb, &mut nw);
            }
            c.afend(ntp, 0);
            c.tofend(self.ngout, 0, 0, &mut scr.at(1));

            //--loop over all sections of this mat
            'sections: loop {
                // 210
                c.contio(self.ngout, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                if c.math == 0 {
                    break 'sections; // 390
                }
                let mut chi = false;
                if self.mffis > 0 && c.mfh > self.mffis {
                    // 380
                    c.tomend(self.ngout, 0, 0, &mut scr.at(1));
                    c.afend(ntp, 0);
                    break 'sections;
                } else if c.mfh == self.mffis {
                    if c.mth == 18 {
                        chi = true;
                    } else {
                        c.tosend(self.ngout, 0, 0, &mut scr.at(1));
                        continue 'sections;
                    }
                } else {
                    if c.mth == 0 {
                        continue 'sections;
                    }
                    if c.mfh > 3 {
                        c.tosend(self.ngout, 0, 0, &mut scr.at(1));
                        continue 'sections;
                    }
                }
                if !chi {
                    scr[6] = self.nunion as f64;
                    c.contio(0, ntp, 0, &mut scr.at(1), &mut nb, &mut nw);
                    let nl = nint(scr[3]);
                    self.cl_nz = nint(scr[4]);
                    if nl != 1 || self.cl_nz != 1 {
                        c.error("colaps", "not coded for multiple sigma zeroes or legendre orders.", " ");
                    }
                    let mut ib = 0;
                    let mut inuf = 0;
                    if c.mth == 452 || c.mth == 455 || c.mth == 456 {
                        inuf = 1;
                    }

                    //--skip over low energy groups in input grid.
                    ea3 = 0.0;
                    flxa = 0.0;
                    xnua = 0.0;
                    siga = 0.0;
                    ea1 = 0.0;
                    ea2 = 0.0;
                    while ea3 <= self.un[1] {
                        c.listio(self.ngout, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        let jg = c.n2h;
                        flxa = scr[7];
                        xnua = scr[8];
                        siga = scr[8 + inuf];
                        ea1 = ea3;
                        ea2 = ela[jg];
                        ea3 = ela[1 + jg];
                    }
                    let _ = ea1;

                    //--loop over output groups
                    loop {
                        // 230
                        ib += 1;
                        let mut xnub = 0.0f64;
                        let mut sigb = 0.0f64;
                        let mut flxb = 0.0f64;
                        let mut el = self.un[ib];
                        loop {
                            // 250
                            if ea2 > self.un[1 + ib] {
                                break;
                            }
                            if ea2 > el {
                                el = ea2;
                            }
                            er = self.un[1 + ib];
                            if ea3 < er {
                                er = ea3;
                            }
                            let flux = flxa * (er - el) / (ea3 - ea2);
                            xnub = xnub + siga * xnua * flux;
                            sigb = sigb + siga * flux;
                            flxb = flxb + flux;
                            if ea3 > self.un[1 + ib] {
                                break;
                            }
                            if ea3 == self.un[1 + ib] && ib >= self.nunion {
                                break;
                            }
                            c.listio(self.ngout, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                            let jg = c.n2h;
                            flxa = scr[7];
                            xnua = scr[8];
                            siga = scr[8 + inuf];
                            ea1 = ea3;
                            ea2 = ela[jg];
                            ea3 = ela[jg + 1];
                            el = ea1;
                            if ea1 == self.un[1 + ib] {
                                break;
                            }
                        }

                        //--write results for this group
                        // 280
                        if sigb == zero && ib < self.nunion {
                            continue;
                        }
                        nw = 2 + inuf;
                        let temp = 0.0;
                        scr[1] = temp;
                        scr[2] = 0.0;
                        scr[3] = nw as f64;
                        scr[4] = 1.0;
                        scr[5] = nw as f64;
                        scr[6] = ib as f64;
                        scr[7] = flxb;
                        scr[8] = 0.0;
                        scr[8 + inuf] = 0.0;
                        if sigb != zero && flxb != zero {
                            scr[8] = xnub / sigb;
                            scr[8 + inuf] = sigb / flxb;
                        }
                        c.listio(0, ntp, 0, &mut scr.at(1), &mut nb, &mut nw);
                        if ib < self.nunion {
                            continue;
                        }
                        break;
                    }
                    c.tosend(self.ngout, 0, 0, &mut scr.at(1));
                    c.asend(ntp, 0);
                    continue 'sections;
                }

                //--fission spectrum (chi)
                // 300
                scr18 = RV::new(ng1.max(0) as usize + 8);
                scr0 = RV::new(8 + 8);
                c.repoz(self.ngout);
                c.findf(self.matd, 3, 18, self.ngout);
                for i in 1..=ng1 {
                    scr18[i] = 0.0;
                }
                c.contio(self.ngout, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                loop {
                    // 310
                    c.listio(self.ngout, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    let jg = c.n2h;
                    scr18[jg] = scr[7];
                    if jg >= ng {
                        break;
                    }
                }
                c.findf(self.matd, self.mffis, 18, self.ngout);
                c.contio(self.ngout, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                scr[6] = self.nunion as f64;

                //--write an mf5 cont record to ntp regardless of mffis
                c.mfh = 5;
                c.contio(0, ntp, 0, &mut scr.at(1), &mut nb, &mut nw);

                //--read the spectrum.  if mffis=5, it is a simple incident
                //--neutron energy dependent vector.  otherwise, it comes
                //--from the mf6 matrix.
                if self.mffis == 5 {
                    c.listio(self.ngout, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    let mut is = 1;
                    while nb != 0 {
                        is += nw;
                        if is > nwscr {
                            c.error("colaps", "storage exceeded", " ");
                        }
                        c.moreio(self.ngout, 0, 0, &mut scr.at(is), &mut nb, &mut nw);
                    }
                } else {
                    //--this coding assumes a groupr mf6 file created from
                    //--an original endf mf5 input file.

                    //--start by reading the "isotropic" spectrum, save at
                    //--scr(iscrx)
                    let iscrx = 1 + ng + 6;
                    c.listio(self.ngout, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    if c.n2h != 0 {
                        c.error("colaps", "not ready for file6", " ");
                    }
                    let mut ig2lo = c.l2h;
                    let mut np = c.n1h;
                    let mut is = 1;
                    while nb != 0 {
                        is += nw;
                        if is > nwscr {
                            c.error("colaps", "storage exceeded", " ");
                        }
                        c.moreio(self.ngout, 0, 0, &mut scr.at(is), &mut nb, &mut nw);
                    }
                    for i in 1..=ng {
                        scr[iscrx - 1 + i] = 0.0;
                    }
                    for i in 1..=np {
                        scr[iscrx + ig2lo - 2 + i] = scr[6 + i];
                    }
                    for i in 1..=ng {
                        scr[6 + i] = 0.0;
                    }

                    let iscr2 = iscrx + ng;
                    let mut jg = 0;
                    let mut eltst = self.eclo;
                    let mut ehtst = self.echi;

                    //--read the flux and either nu*sigf for groups in the
                    //--"isotropic" energy range or nu*sigf*chi for higher
                    //--energy groups and create a merged nu*sigf*chi vector
                    //--for all groups in the eclo-to-echi energy interval,
                    //--or for the group that encompasses efmean.
                    while jg < ng {
                        c.listio(self.ngout, 0, 0, &mut scr.at(iscr2), &mut nb, &mut nw);
                        ig2lo = c.l2h;
                        np = c.n1h;
                        jg = c.n2h;
                        let mut is = iscr2;
                        while nb != 0 {
                            is += nw;
                            if is > nwscr {
                                c.error("colaps", "storage exceeded.", " ");
                            }
                            c.moreio(self.ngout, 0, 0, &mut scr.at(is), &mut nb, &mut nw);
                        }
                        flxa = scr[iscr2 + 6];
                        ea1 = ela[jg];
                        ea2 = ela[jg + 1];
                        if self.igflag != 0 {
                            eltst = ea1;
                            ehtst = ea2;
                        }
                        // set flux weight only in the energy range
                        if self.efmean >= ehtst || self.efmean <= eltst {
                            flxa = 0.0;
                        } else {
                            let ea12 = ea2 - ea1;
                            if ea1 < eltst {
                                ea1 = eltst;
                            }
                            if ea2 > ehtst {
                                ea2 = ehtst;
                            }
                            flxa = flxa * (ea2 - ea1) / ea12;
                        }
                        if ig2lo == 0 {
                            // contribution comes from isotropic part of the spectrum
                            let sfnuf = scr[iscr2 + 7];
                            for i in 1..=ng {
                                scr[6 + i] = scr[6 + i] + scr[iscrx - 1 + i] * flxa * sfnuf;
                            }
                        } else {
                            // contribution comes from a matrix vector
                            for i in 2..=np {
                                scr[4 + ig2lo + i] = scr[4 + ig2lo + i] + scr[iscr2 + 5 + i] * flxa;
                            }
                        }
                        // if ea1>efmean, done.  Reset jg to force do while exit
                        if ea1 > self.efmean {
                            jg = ng + 1;
                        }
                    }

                    //--normalize nu*sigf*chi
                    let mut sfnuf = 0.0f64;
                    for i in 1..=ng {
                        sfnuf = sfnuf + scr[6 + i];
                    }
                    for i in 1..=ng {
                        scr[6 + i] = scr[6 + i] / sfnuf;
                    }
                    c.mfh = 5;
                }

                //--translate GROUPR's chi and flux to nunion's group structure
                let mut jg = 0;
                let mut egu = 0.0f64;
                for ib in 1..=self.nunion {
                    let mut enl = self.un[ib];
                    let enu = self.un[ib + 1];
                    while egu <= enl {
                        jg += 1;
                        egu = ela[jg + 1];
                    }
                    let mut egl = ela[jg];
                    let mut dea = egu - egl;
                    let mut flxg = scr18[jg];
                    let mut chig = scr[jg + 6];
                    let mut chiu;
                    let mut flxu;
                    if er <= ea3 {
                        // union group ib is within groupr group jg.
                        let flux = flxg * (enu - enl) / dea;
                        chiu = chig * flux;
                        flxu = flux;
                    } else {
                        // union group ib spans multiple groupr groups
                        let mut enuu = egu;
                        let flux = flxg * (enuu - enl) / dea;
                        chiu = chig * flux;
                        flxu = flux;
                        while egu <= enu {
                            jg += 1;
                            enl = enuu;
                            egl = egu;
                            egu = ela[jg + 1];
                            dea = egu - egl;
                            flxg = scr18[jg];
                            chig = scr[jg + 6];
                            if egu <= enu {
                                enuu = egu;
                            } else {
                                enuu = enu;
                            }
                            let flux = flxg * (enuu - enl) / dea;
                            chiu = chiu + chig * flux;
                            flxu = flxu + flux;
                        }
                    }

                    //--write the union group flux and chi (using the groupr
                    //--mf3 format even though it is mf5 data) to ntp.
                    nw = 2;
                    let temp = 0.0;
                    scr0[1] = temp;
                    scr0[2] = 0.0;
                    scr0[3] = nw as f64;
                    scr0[4] = 1.0;
                    scr0[5] = nw as f64;
                    scr0[6] = ib as f64;
                    scr0[7] = flxu;
                    if flxu != 0.0 {
                        scr0[8] = chiu / flxu;
                    } else {
                        scr0[8] = 0.0;
                    }
                    c.listio(0, ntp, 0, &mut scr0.at(1), &mut nb, &mut nw);
                }
                c.tosend(self.ngout, 0, 0, &mut scr.at(1));
                c.asend(ntp, 0);
                // 380
                c.tomend(self.ngout, 0, 0, &mut scr.at(1));
                c.afend(ntp, 0);
                break 'sections;
            }
            // 390
            c.amend(ntp, 0);
        }

        //--finished
        // 400
        c.atend(ntp, 0);
        c.repoz(self.ngout);

        //--now redefine ngout to be the colaps output tape
        self.ngout = ntp;
        c.repoz(self.ngout);
        drop((ela, scr18, scr0));
    }

    /// Read cross sections from the ngout tape using rdgout,
    /// re-initializing that routine for each new value of mat.
    pub(super) fn rdsig(&mut self, c: &mut Ctx, mat: i32, mt: i32, izap: i32, b: &mut F, sig: &mut F) {
        self.rdsig_x(c, mat, mt, izap, b, sig, false);
    }

    /// `call rdsig(math,...)`: the argument `mat` is the endf module
    /// variable `math`, so `matlst=mat` stores the value of `math` after
    /// the first rdgout call (-1, from its atend), not the value on entry.
    pub(super) fn rdsig_math(&mut self, c: &mut Ctx, mt: i32, izap: i32, b: &mut F, sig: &mut F) {
        let mat = c.math;
        self.rdsig_x(c, mat, mt, izap, b, sig, true);
    }

    fn rdsig_x(&mut self, c: &mut Ctx, mat: i32, mt: i32, _izap: i32, b: &mut F, sig: &mut F, alias: bool) {
        let izero = 0;
        if mt == 0 {
            self.rs_matd = mat;
            self.rs_mfrd = 3;
            self.rs_matlst = 10000;
        } else {
            let mut matrd = mat;
            if mat == 0 {
                matrd = self.rs_matd;
            }
            let mut mtrd = mt;
            if mat != self.rs_matlst {
                let mfri = 1;
                let mut mtri = 451;
                self.rdgout(c, self.ngout, matrd, mfri, &mut mtri, izero, b, sig);
                self.rs_matlst = if alias { c.math } else { mat };
            }
            let mfrd = self.rs_mfrd;
            self.rdgout(c, self.ngout, matrd, mfrd, &mut mtrd, izero, b, sig);
        }
    }

    /// Find the desired information on a groupr-type output tape. The
    /// flag mti=-1 is used to retrieve the flux from mt=1 records.
    pub(super) fn rdgout(
        &mut self,
        c: &mut Ctx,
        ngout: i32,
        matd: i32,
        mfd: i32,
        mti: &mut i32,
        izap: i32,
        b: &mut F,
        sig: &mut F,
    ) {
        let (mut nb, mut nwds) = (0i32, 0i32);
        let mut nwds2 = 0i32;
        let mut mtd = mti.abs();
        if mfd <= 1 {
            for i in 1..=100 {
                self.rg_mtsig0[i] = 0;
            }

            //--copy rest of this mat to a scratch file.
            c.repoz(self.nscr2);
            c.repoz(ngout);
            c.tpidio(ngout, 0, 0, b, &mut nb, &mut nwds);
            loop {
                // 100
                c.contio(ngout, 0, 0, b, &mut nb, &mut nwds);
                if c.math == matd {
                    break;
                }
                if c.math == -1 {
                    let strng = format!("mat{} not found.", ffmt::i(matd, 4));
                    c.error("rdgout", &strng, " ");
                }
                c.tomend(ngout, 0, 0, b);
            }
            // 120
            if c.mfh != mfd || c.mth != mtd {
                let strng = format!("mf{} mt{} not found.", ffmt::i(mfd, 2), ffmt::i(mtd, 3));
                c.error("rdgout", &strng, " ");
            }
            let nz = c.l2h;
            let ntw = c.n2h;
            c.listio(ngout, 0, 0, b, &mut nb, &mut nwds);
            self.rg_ngt = c.l1h;
            let ngtp1 = self.rg_ngt + 1;
            let mut ibase = ntw + nz + 6;
            let mut isave = 0;
            for i in 1..=ngtp1 {
                isave += 1;
                sig[i] = b[ibase + isave];
                if nb > 0 && ibase + isave >= nwds {
                    c.moreio(ngout, 0, 0, b, &mut nb, &mut nwds);
                    ibase = 0;
                    isave = 0;
                }
            }
            *mti = self.rg_ngt;
            self.rg_iz = 1;
            c.nsc = 0;
            c.tofend(ngout, 0, 0, b);
            // copy rest of material to scratch tape
            c.contio(ngout, 0, self.nscr2, b, &mut nb, &mut nwds);
            c.tomend(ngout, 0, self.nscr2, b);
            c.atend(0, self.nscr2);
            self.rg_mtlast = 1000;
            return;
        }

        //--retrieve desired cross section or flux.
        //--construct mt=3 from total minus elastic
        // 200
        if mtd <= self.rg_mtlast {
            c.repoz(self.nscr2);
        }
        if mtd == 3 {
            c.repoz(self.nscr2);
        }
        self.rg_mtlast = mtd;
        if mtd == 3 {
            mtd = 1;
        }
        for is in 1..=self.rg_ngt {
            sig[is] = 0.0;
        }
        let iz = self.rg_iz;
        'l210: loop {
            c.contio(self.nscr2, 0, 0, b, &mut nb, &mut nwds);
            if c.math < 1 {
                if *mti != -2 {
                    let mut seen = false;
                    if self.rg_mtsig > 0 {
                        for i in 1..=self.rg_mtsig as usize {
                            if mtd == self.rg_mtsig0[i] {
                                seen = true;
                                break;
                            }
                        }
                        if !seen {
                            self.rg_mtsig += 1;
                            self.rg_mtsig0[self.rg_mtsig as usize] = mtd;
                        }
                    } else {
                        self.rg_mtsig0[1] = mtd;
                        self.rg_mtsig = 1;
                    }
                    if !seen {
                        let strng = format!("mf{} mt{} not found.", ffmt::i(mfd, 2), ffmt::i(mtd, 3));
                        c.mess("rdgout", &strng, "calculation continued with sigma=0");
                    }
                }
                c.repoz(self.nscr2);
                return;
            }
            let mut jzap = 0;
            if izap != 0 {
                jzap = nint(c.c2h);
            }
            if c.mfh == 0 || c.mth == 0 {
                continue 'l210;
            }
            if c.mfh == mfd && c.mth == mtd && jzap == izap {
                // 230
            } else if c.mfh == mfd && c.mth > mtd && *mti < 0 {
                //--if the total cross-section is absent, construct the
                //--flux vector as the union of the fluxes
                //--from all partials present
                // 220
                *mti = -2;
                mtd = c.mth;
            } else {
                c.tosend(self.nscr2, 0, 0, b);
                continue 'l210;
            }
            // 230
            let nl = c.l1h;
            let nz = c.l2h;
            loop {
                // 240
                c.listio(self.nscr2, 0, 0, b, &mut nb, &mut nwds);
                let jg = c.n2h;
                let if_ = 1 + nl * (iz - 1);
                let is = nl * nz + 1 + nl * (iz - 1);
                let mut ib = is;
                if *mti < 0 {
                    ib = if_;
                }
                if (ib + 6) > nwds {
                    // 250
                    let ibn;
                    loop {
                        if nb == 0 {
                            c.error("rdgout", "bad index for b equivalent to sig(ig).", " ");
                        }
                        c.moreio(self.nscr2, 0, 0, b, &mut nb, &mut nwds2);
                        let k = ib + 6 - nwds;
                        if k <= nwds2 {
                            ibn = k;
                            break;
                        }
                        nwds += nwds2;
                    }
                    // 260
                    if mtd == 1 || self.rg_mtlast != 3 {
                        sig[jg] = b[ibn];
                    }
                    if mtd == 2 && self.rg_mtlast == 3 {
                        sig[jg] = sig[jg] - b[ibn];
                    }
                } else {
                    if mtd == 1 || self.rg_mtlast != 3 {
                        sig[jg] = b[ib + 6];
                    }
                    if mtd == 2 && self.rg_mtlast == 3 {
                        sig[jg] = sig[jg] - b[ib + 6];
                    }
                }
                // 270
                while nb != 0 {
                    c.moreio(self.nscr2, 0, 0, b, &mut nb, &mut nwds);
                }
                if jg < self.rg_ngt {
                    continue;
                }
                break;
            }
            if *mti == -2 {
                continue 'l210;
            }
            if self.rg_mtlast == 3 && mtd == 2 {
                mtd = 3;
            }
            if self.rg_mtlast != 3 || mtd == 3 {
                return;
            }
            mtd = 2;
        }
    }
}

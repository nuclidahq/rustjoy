//! ERRORR: MF34 (angular distributions, Legendre coefficients) and MF35
//! (fission spectrum): grpav4, egtlgc, matrixin, alsigc, musigc, rdlgnd,
//! fssigc and rdchi.

use super::{Errorr, NDIG, SLACK};
use crate::endf::Ctx;
use crate::farr::{pack_text, IV, RM, RV};
use crate::ffmt;
use crate::fmath::{ipow, nint, powc, powi, sqrt};
use crate::util::sigfig;

/// Max number of groups in the union grid (`ngmax`).
const NGMAX: usize = 2501;
/// Max Legendre order (`lomax`).
const LOMAX: usize = 10;
/// Max Legendre order in egtlgc (`maxleg`).
const MAXLEG: usize = 64;

impl Errorr {
    /// Compute multigroup Legendre coefficients on the union grid for the
    /// reactions of MF34, and write them on nscr4 (a GENDF-like tape with
    /// MF4/MT2). With a GENDF tape (nscr5 not 0), MF3/MT251 is collapsed
    /// to the union grid instead.
    pub(super) fn grpav4(&mut self, c: &mut Ctx, mprint: i32) {
        let mut nb = 0i32;
        let mut nw: i32;
        let eps = 1.0e-9f64;
        let elow = 1.0e-5f64;
        let zero = 0.0f64;
        let oneeps = 0.99999999f64;
        // ans(10,2)
        let mut ans = [0.0f64; 20];
        let aix = |i: i32, j: i32| ((i - 1) + 10 * (j - 1)) as usize;
        let mut z = RV::new(26 + SLACK);
        let mut flux = [[0.0f64; 11]; 11];
        let mut al = [0.0f64; 11];

        // allocate storage
        self.plele = RM::new(NGMAX, LOMAX);

        //--initialize
        if self.iread == 2 {
            c.error("grpav4", "not coded for multimaterial group averaging.", " ");
        }
        let sec = c.timer();
        c.io.so(&format!("\n computing multigroup legendre coef.{}{}s", " ".repeat(33), ffmt::f(sec, 8, 1)));
        self.egnwtf(c);
        let mut nwds = self.nunion + 10;
        if c.npage + 50 > nwds {
            nwds = c.npage + 50;
        }
        let mut scr = RV::new(nwds as usize + SLACK);
        self.nscr4 = 14;
        if self.nendf < 0 {
            self.nscr4 = -self.nscr4;
        }
        c.openz(self.nscr4, 1);
        c.repoz(self.nscr4);
        c.math = 0;
        c.mfh = 0;
        c.mth = 0;
        nw = 17;
        pack_text(&[b' '; 68], &mut z.0[..17]);
        c.tpidio(0, self.nscr4, 0, &mut z.at(1), &mut nb, &mut nw);
        if (self.egn[1] - elow).abs() <= eps {
            self.egn[1] = elow;
        }
        let etop = self.un[1 + self.nunion];

        //--search for desired mat on nendf tape
        c.repoz(self.nendf);
        c.findf(self.matd, 1, 0, self.nendf);
        c.contio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        self.za = c.c1h;
        self.awr = c.c2h;

        //--main loop over reactions
        c.math = self.matd;
        c.mfh = 4;
        let mut il = 10;
        if self.nscr5 != 0 {
            il = 1;
        }
        let iz = 1;
        let nwl = self.legord * iz + 1;
        let mut ge = RV::new(0);
        let mut gmu = RV::new(0);
        let mut gels = RV::new(0);
        let mut gscr = RV::new(0);
        for imt in 1..=self.nga {
            c.math = self.matd;
            c.mfh = 4;
            self.mtd = self.iga[imt];
            if self.mtd != 2 {
                let strng = format!("skipping over mf=3, mt={}", ffmt::i(self.mtd, 3));
                c.mess("grpav4", &strng, "");
                continue;
            }
            let time = c.timer();

            c.mth = self.mtd;
            z[1] = self.za;
            z[2] = self.awr;
            z[3] = 1.0;
            z[4] = self.legord as f64;
            z[5] = 0.0;
            z[6] = self.nunion as f64;
            c.contio(0, self.nscr4, 0, &mut z.at(1), &mut nb, &mut nwds);

            //--initialize
            let ng2 = 2;
            let mut idis = 0i32;
            let mut enext = 0.0f64;

            if self.nscr5 == 0 {
                let e = 0.0f64;
                let mut thresh = 0.0f64;
                self.egtlgc(c, e, &mut thresh, &mut idis, &mut al);
                if thresh > etop {
                    // 270: write message if mt has threshold gt highest union energy
                    let strng = format!("mf {} mt {}", ffmt::i(self.mfd, 2), ffmt::i(self.mtd, 3));
                    c.mess("grpav4", &strng, "has threshold gt highest union energy.");
                    continue;
                }
                self.egtflx(c, e, &mut enext, &mut idis, &mut flux, il, iz);
                if mprint != 0 {
                    c.io.so(&format!(
                        "\n legendre group constants: pl-order 1 to {}{}{}s",
                        ffmt::i(self.legord, 2),
                        " ".repeat(26),
                        ffmt::f(time, 8, 1)
                    ));
                    c.io.se(&format!(" pl={}   {}s", ffmt::i(self.legord, 2), ffmt::f(time, 8, 1)));
                    c.io.so(&format!(
                        " u(1,1) element of transformation matrix (cm -> lab)={}",
                        ffmt::e1p(self.u1lele[2], 12, 5)
                    ));
                    let s = format!(
                        " for mf{} and mt{}  (same as mf=3/mt=251)",
                        ffmt::i(self.mfd, 2),
                        ffmt::i(self.mtd, 3)
                    );
                    c.io.so(&s);
                    c.io.se(&s);
                    c.io.so("     group     legendre constant");
                }
            } else {
                let m = if self.iga[imt] == 2 { 251 } else { self.iga[imt] };
                let strng = format!("collapsing NGOUT mf=3, mt={} to the union grid", ffmt::i(m, 3));
                c.mess("grpav4", &strng, "");
                c.repoz(self.nscr5);
                c.findf(c.math, 1, 0, self.nscr5);
                gscr = RV::new((c.npage + 6) as usize + SLACK);
                c.contio(self.nscr5, 0, 0, &mut gscr.at(1), &mut nb, &mut nwds);
                let nz = nint(gscr[4]);
                let ntw = nint(gscr[6]);
                c.listio(self.nscr5, 0, 0, &mut gscr.at(1), &mut nb, &mut nwds);
                let nng = nint(gscr[3]);
                ge = RV::new(nng as usize + 1);
                gmu = RV::new(nng as usize);
                gels = RV::new(nng as usize);
                let n1 = 7 + nz + ntw;
                let mut n2 = n1 + nng;
                let mut n3 = 1;
                let mut n4 = n3 + nng;
                if n2 > c.npage + 6 {
                    n2 = c.npage + 6;
                    n4 = c.npage - 2;
                }
                let _ = n2;
                for k in 0..=(n4 - n3) {
                    ge[n3 + k] = gscr[n1 + k];
                }
                while nb != 0 {
                    n3 = n4 + 1;
                    c.moreio(self.nscr5, 0, 0, &mut gscr.at(1), &mut nb, &mut nwds);
                    if n3 > nng + 1 {
                        break;
                    }
                    if n3 + nwds - 1 < nng {
                        n4 = n3 + nwds - 1;
                    } else {
                        n4 = nng + 1;
                    }
                    for k in 0..=(n4 - n3) {
                        ge[n3 + k] = gscr[1 + k];
                    }
                }
                c.findf(c.math, 3, m, self.nscr5);
                c.contio(self.nscr5, 0, 0, &mut gscr.at(1), &mut nb, &mut nwds);
                let nmu = nint(gscr[6]);
                for _ in 1..=nmu {
                    c.listio(self.nscr5, 0, 0, &mut gscr.at(1), &mut nb, &mut nwds);
                    gmu[nint(gscr[6])] = gscr[8];
                    gels[nint(gscr[6])] = gscr[9];
                }
            }

            //--loop over union energy groups
            let mut n = 1i32;
            self.mfd = 3;
            self.mtd = self.iga[imt];
            for ig in 1..=self.nunion {
                let mut elo = self.un[ig];
                let ehi = self.un[1 + ig];
                let mut ig2lo = 0i32;
                for j in 1..=2 {
                    for i in 1..=il {
                        ans[aix(i, j)] = 0.0;
                    }
                }
                if self.nscr5 == 0 {
                    //--if no NGOUT, get Legendre data from the endf tape
                    enext = ehi;
                    loop {
                        self.epanel(c, elo, &mut enext, &mut ans, il, iz, &mut ig2lo, 34);
                        if (enext / ehi - 1.0).abs() < eps {
                            break;
                        }
                        elo = enext;
                        enext = ehi;
                    }
                    //--write this group on nscr4 tape
                    for i in 1..=9 {
                        ans[aix(i, 2)] = ans[aix(i, 2)] / ans[aix(1, 1)];
                        // legendre coefficient a_i in center mass system
                        self.plele[(ig, i)] = ans[aix(i, 2)];
                    }
                    if self.lct4 == 2 {
                        ans[aix(1, 2)] = ans[aix(1, 2)] * self.u1lele[2];
                    }
                    if mprint != 0 {
                        let vals: Vec<f64> = (1..=self.legord).map(|i| ans[aix(i, 2)]).collect();
                        let mut s = format!("    {}", ffmt::i(ig, 4));
                        for (k, chunk) in vals.chunks(6).enumerate() {
                            if k == 0 {
                                s.push_str("     ");
                            } else {
                                c.io.so(&s);
                                s = " ".repeat(13);
                            }
                            for v in chunk {
                                s.push_str(&ffmt::e1p(*v, 14, 6));
                            }
                        }
                        c.io.so(&s);
                    }
                    if ig != self.nunion {
                        let mut nonzero = false;
                        for i in 1..=self.legord {
                            if ans[aix(i, 2)] != zero {
                                nonzero = true;
                                break;
                            }
                        }
                        if !nonzero {
                            continue;
                        }
                    }
                } else {
                    //--collapse NGOUT (now nscr5) Legendre data to the union grid
                    //  - we already know ge(1).le.un(1) & ge(nng+1).ge.un(nunion)
                    //  - n is a group number, bounded by ge(n) to ge(n+1)
                    while ge[n + 1] / elo < oneeps {
                        n += 1;
                    }
                    //-- now know ge(n)<=elo<ge(n+1)
                    let mut dele = ge[n + 1].min(ehi) - elo;
                    let mut emu = dele * gels[n] * gmu[n];
                    let mut els = dele * gels[n];
                    //--test if more GROUPR groups to merge into the union grid
                    if ge[n + 1] / ehi < oneeps {
                        n += 1;
                        while ge[n + 1] / ehi < oneeps {
                            //--this group is within the current union group
                            dele = ge[n + 1] - ge[n];
                            emu = emu + dele * gels[n] * gmu[n];
                            els = els + dele * gels[n];
                            n += 1;
                        }
                        //-- now know ehi<=ge(n+1)
                        dele = ehi - ge[n];
                        emu = emu + dele * gels[n] * gmu[n];
                        els = els + dele * gels[n];
                    }
                    ans[aix(1, 1)] = ehi - elo;
                    ans[aix(1, 2)] = emu / els;
                }
                // 250
                c.mfh = self.mfd;
                c.mth = self.mtd;
                z[1] = 0.0;
                z[2] = 0.0;
                z[3] = ng2 as f64;
                z[4] = ig2lo as f64;
                z[5] = nwl as f64;
                z[6] = ig as f64;
                z[7] = ans[aix(1, 1)];
                for i in 1..=self.legord {
                    if ans[aix(i, 2)] < 1e-30 {
                        z[i + 7] = 0.0;
                    } else {
                        z[i + 7] = ans[aix(i, 2)];
                    }
                }
                nwds = self.legord + 7;
                c.listio(0, self.nscr4, 0, &mut z.at(1), &mut nb, &mut nwds);
            }
            // 260
            c.asend(self.nscr4, 0);
        }

        //--grpav4 is finished.
        c.afend(self.nscr4, 0);
        c.amend(self.nscr4, 0);
        c.atend(self.nscr4, 0);
        drop(scr);
        self.iga = IV::new(0);
        drop((ge, gmu, gels, gscr));
        let sec = c.timer();
        let s = format!("\n legendre group averaging completed{}{}s\n", " ".repeat(34), ffmt::f(sec, 8, 1));
        c.io.so(&s);
        c.io.se(&s);
    }

    /// Retrieve the Legendre coefficients of MF4 for mfd and mtd at e.
    /// Initialize if e=0.
    pub(super) fn egtlgc(&mut self, c: &mut Ctx, e: f64, enext: &mut f64, idis: &mut i32, al: &mut [f64; 11]) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let zero = 0.0f64;

        //--initialize
        *idis = 0;
        if e <= zero {
            self.lg_nsig = self.nendf;
            let nsig = self.lg_nsig;
            let mf = 4;
            let mt = self.mtd;
            let mut alnr = RV::new(46 + SLACK);
            let mut alg = RV::new(70 + SLACK);
            c.findf(self.matd, mf, mt, nsig);
            c.contio(nsig, 0, 0, &mut alnr.at(1), &mut nb, &mut nw);
            let aww = c.c2h;
            let lvt = c.l1h;
            let ltt = c.l2h;
            if lvt == 1 {
                nw = ((MAXLEG + 1) * (MAXLEG + 1) + 6) as i32;
                let mut alv = RV::new(nw as usize + SLACK);
                c.listio(nsig, 0, 0, &mut alv.at(1), &mut nb, &mut nw);
                let mut ialv1 = 1;
                while nb > 0 {
                    ialv1 += nw;
                    c.moreio(nsig, 0, 0, &mut alv.at(ialv1), &mut nb, &mut nw);
                }
                let nm = nint(alv[6]);
                for ij in 1..=10 {
                    self.u1lele[ij as usize] = alv[6 + (nm + 1) + ij];
                }
            } else {
                c.contio(nsig, 0, 0, &mut alnr.at(1), &mut nb, &mut nw);
                matrixin(aww, &mut self.u1lele);
            }
            if ltt == 2 {
                c.error("egtlgc", "not coded for ltt=2.", " ");
            }
            c.tab2io(nsig, 0, 0, &mut alnr.at(1), &mut nb, &mut nw);
            let nr = c.n1h;
            self.lg_ne = c.n2h;
            for i in 1..=nr {
                self.lg_nbt[i as usize] = nint(alnr[i * 2 + 5]);
                self.lg_jnt[i as usize] = nint(alnr[i * 2 + 6]);
            }
            self.lg_intl = self.lg_jnt[1];
            c.listio(nsig, 0, 0, &mut alg.at(1), &mut nb, &mut nw);
            self.lg_e1 = c.c2h;
            self.lg_nl1 = c.n1h;
            for i in 1..=self.lg_nl1 {
                self.lg_al1[i as usize] = alg[6 + i];
            }
            if (self.lg_nl1 as usize) < MAXLEG {
                for i in self.lg_nl1 as usize + 1..=MAXLEG {
                    self.lg_al1[i] = 0.0;
                }
            }
            c.listio(nsig, 0, 0, &mut alg.at(1), &mut nb, &mut nw);
            self.lg_e2 = c.c2h;
            self.lg_nl2 = c.n1h;
            for i in 1..=self.lg_nl2 {
                self.lg_al2[i as usize] = alg[6 + i];
            }
            if (self.lg_nl2 as usize) < MAXLEG {
                for i in self.lg_nl2 as usize + 1..=MAXLEG {
                    self.lg_al2[i] = 0.0;
                }
            }
            self.lg_nnr = 1;
            self.lg_nne = 2;
            *enext = self.lg_e2;
            return;
        }

        //--retrieve legendre coefficient
        // 200
        for i in 1..=10 {
            al[i] = 0.0;
        }
        let mut interp = true;
        if e >= self.lg_e2 {
            if self.lg_nne == self.lg_ne && e <= self.lg_e2 * 1.00001e0 {
                // go to 300
            } else if self.lg_nne >= self.lg_ne {
                interp = false; // go to 400
            } else {
                for i in 1..=self.lg_nl2 as usize {
                    self.lg_al1[i] = self.lg_al2[i];
                }
                if (self.lg_nl2 as usize) < MAXLEG {
                    for i in self.lg_nl2 as usize + 1..=MAXLEG {
                        self.lg_al1[i] = 0.0;
                    }
                }
                self.lg_nl1 = self.lg_nl2;
                self.lg_e1 = self.lg_e2;
                let mut alg = RV::new(70 + SLACK);
                c.listio(self.lg_nsig, 0, 0, &mut alg.at(1), &mut nb, &mut nw);
                self.lg_e2 = c.c2h;
                self.lg_nl2 = c.n1h;
                for i in 1..=self.lg_nl2 {
                    self.lg_al2[i as usize] = alg[6 + i];
                }
                if (self.lg_nl2 as usize) < MAXLEG {
                    for i in self.lg_nl2 as usize + 1..=MAXLEG {
                        self.lg_al2[i] = 0.0;
                    }
                }
                self.lg_nne += 1;
            }
        }

        if interp {
            // 300
            let mut n = self.lg_nl1.max(self.lg_nl2);
            if n > 10 {
                n = 10;
            }
            if self.lg_nne > self.lg_nbt[self.lg_nnr as usize] {
                self.lg_nnr += 1;
                self.lg_intl = self.lg_jnt[self.lg_nnr as usize];
            }
            for i in 1..=n as usize {
                let mut y = 0.0f64;
                c.terp1(self.lg_e1, self.lg_al1[i], self.lg_e2, self.lg_al2[i], e, &mut y, self.lg_intl);
                al[i] = y;
            }
        }

        // 400
        *enext = self.lg_e2;
    }

    /// Calculate the coarse-group Legendre*sigma for mt1 (component ld)
    /// and mt2 (component ld1).
    pub(super) fn alsigc(
        &mut self,
        c: &mut Ctx,
        alsig: &mut RM,
        clflx: &mut RM,
        b: &mut RV,
        alp: &mut RV,
        ld: i32,
        ld1: i32,
        mt1: i32,
        mt2: i32,
    ) {
        let ngn = self.ngn;
        let nunion = self.nunion;

        //--initialize
        let izero = 0;
        if self.nlump > 0 {
            c.error("alsigc", "no coded lump xsec.", " ");
        }
        if self.al_mfinit == 0 {
            self.al_mfinit = 3;
            for i in 1..=nunion + 1 {
                self.un[i] = sigfig(self.un[i], NDIG, 0);
            }
            for i in 1..=ngn + 1 {
                self.egn[i] = sigfig(self.egn[i], NDIG, 0);
            }
        }

        //--compute cross-group legendre*sigma*flux and sigma*flux
        let mut sig = std::mem::take(&mut self.sig);
        for (k, mt, l) in [(1, mt1, ld), (2, mt2, ld1)] {
            self.rdsig(c, self.matd, mt, izero, &mut b.at(1), &mut sig.at(1));
            self.rdlgnd(c, self.nscr4, self.matd, mt, l, b, alp);
            let egt = &self.un;
            let egn = &self.egn;
            let flux = &self.flx;
            for ig in 1..=ngn {
                alsig[(ig, k)] = 0.0;
                clflx[(ig, k)] = 0.0;
                for jg in 1..=nunion {
                    if egt[jg] < egn[ig] || egt[jg] >= egn[ig + 1] {
                        continue;
                    }
                    alsig[(ig, k)] = alsig[(ig, k)] + alp[jg] * sig[jg] * flux[jg];
                    clflx[(ig, k)] = clflx[(ig, k)] + sig[jg] * flux[jg];
                }
                alsig[(ig, k)] = alsig[(ig, k)] / clflx[(ig, k)];
            }
        }
        self.sig = sig;
    }

    /// Calculate the coarse-group mubar (MT251), write it (and the group
    /// structure) on nout, and list it.
    pub(super) fn musigc(&mut self, c: &mut Ctx, csig: &mut RM, cflx: &mut RV, b: &mut RV, alp: &mut RV) {
        let mut nb = 0i32;
        let mut nwds = 0i32;
        let ngn = self.ngn;
        let nunion = self.nunion;
        let nout = self.nout;
        let izero = 0;

        //--put the coarse group structure on nout, ala groupr
        if nout != 0 {
            self.write_groups(c, b, -11.0);
        }

        //--initialize
        self.mfd = 3;
        for i in 1..=nunion + 1 {
            self.un[i] = sigfig(self.un[i], NDIG, 0);
        }
        for i in 1..=ngn + 1 {
            self.egn[i] = sigfig(self.egn[i], NDIG, 0);
        }
        let egt = self.un.clone();
        let flux = self.flx.clone();

        //--calculate coarse group flux
        for ig in 1..=ngn {
            cflx[ig] = 0.0;
            for jg in 1..=nunion {
                if egt[jg] < self.egn[ig] || egt[jg] >= self.egn[ig + 1] {
                    continue;
                }
                cflx[ig] = cflx[ig] + flux[jg];
            }
        }

        //--mt=251, mubar: average cosine of the scattering angle
        //--(laboratory system) for elastic scattering.
        //--compute cross-group cross sections and write on output tape.
        c.math = self.matd;
        c.mfh = 3;
        c.mth = 2;
        let mut sig = std::mem::take(&mut self.sig);
        // the Fortran passes the module variable math as mat (see rdsig_math)
        let mth = c.mth;
        self.rdsig_math(c, mth, izero, &mut b.at(1), &mut sig.at(1));
        let ld = 1;
        let (math, mth) = (c.math, c.mth);
        self.rdlgnd(c, self.nscr4, math, mth, ld, b, alp);
        let ix = 1;
        for ig in 1..=ngn {
            csig[(ig, ix)] = 0.0;
            let mut abit = 0.0f64;
            for jg in 1..=nunion {
                if egt[jg] < self.egn[ig] || egt[jg] >= self.egn[ig + 1] {
                    continue;
                }
                let mut sss0 = 0.0f64;
                for ij in 2..=9 {
                    sss0 = sss0 + self.plele[(jg, ij)] * self.u1lele[ij as usize + 1];
                }
                csig[(ig, ix)] = csig[(ig, ix)] + sig[jg] * flux[jg] * (alp[jg] + self.u1lele[1] + sss0);
                abit = abit + sig[jg] * flux[jg];
            }
            csig[(ig, ix)] = csig[(ig, ix)] / abit;
        }
        self.sig = sig;

        c.mfh = 3;
        c.mth = 251;
        if nout != 0 {
            b[1] = self.za;
            b[2] = 0.0;
            b[3] = 0.0;
            b[4] = 0.0;
            b[5] = ngn as f64;
            b[6] = 0.0;
            self.write_column(c, csig, ix, b, &mut nb, &mut nwds);
        }

        //--print cross sections in columns.
        self.print_column(c, "cosine", 251, cflx, csig);
        if nout != 0 {
            c.afend(nout, 0);
        }
    }

    /// Read the Legendre coefficient of order npl from the nscr4 tape made
    /// by grpav4.
    pub(super) fn rdlgnd(&mut self, c: &mut Ctx, nscr4: i32, matd: i32, mtd: i32, npl: i32, b: &mut RV, alp: &mut RV) {
        let (mut nb, mut nwds) = (0i32, 0i32);

        //--set up header record
        c.repoz(nscr4);
        c.findf(matd, 4, mtd, nscr4);
        c.contio(nscr4, 0, 0, &mut b.at(1), &mut nb, &mut nwds);
        let nl = c.l2h;
        let ngt = c.n2h;
        for i in 1..=ngt {
            alp[i] = 0.0;
        }
        if npl > nl {
            return;
        }
        let il = npl + 7;

        //--retrieve desired legendre coefficient
        let mut jg = 0;
        while jg < ngt {
            c.listio(nscr4, 0, 0, &mut b.at(1), &mut nb, &mut nwds);
            jg = c.n2h;
            alp[jg] = b[il];
        }
    }

    /// Calculate the coarse-group fission spectrum chi, write it (and the
    /// group structure) on nout, and list it.
    pub(super) fn fssigc(&mut self, c: &mut Ctx, csig: &mut RM, cflx: &mut RV, b: &mut RV) {
        let mut nb = 0i32;
        let mut nwds = 0i32;
        let ngn = self.ngn;
        let nunion = self.nunion;
        let nout = self.nout;

        //--put the coarse group structure on nout, ala groupr
        if nout != 0 {
            self.write_groups(c, b, -12.0);
        }

        //--initialize
        for i in 1..=nunion + 1 {
            self.un[i] = sigfig(self.un[i], NDIG, 0);
        }
        for i in 1..=ngn + 1 {
            self.egn[i] = sigfig(self.egn[i], NDIG, 0);
        }
        let egt = self.un.clone();
        let flux = self.flx.clone();

        //--calculate coarse group flux
        for ig in 1..=ngn {
            cflx[ig] = 0.0;
            for jg in 1..=nunion {
                if egt[jg] < self.egn[ig] || egt[jg] >= self.egn[ig + 1] {
                    continue;
                }
                cflx[ig] = cflx[ig] + flux[jg];
            }
        }

        //--mt=18, chi: fission spectrum (mf=5/mt=18)
        //--compute cross-group cross sections and write on output tape.
        c.math = self.matd;
        c.mfh = 5;
        c.mth = 18;
        let mut sig = std::mem::take(&mut self.sig);
        let math = c.math;
        self.rdchi(c, math, b, &mut sig);
        let ix = 1;
        for ig in 1..=ngn {
            csig[(ig, ix)] = 0.0;
            for jg in 1..=nunion {
                if egt[jg] < self.egn[ig] || egt[jg] >= self.egn[ig + 1] {
                    continue;
                }
                csig[(ig, ix)] = csig[(ig, ix)] + sig[jg] * flux[jg];
            }
            csig[(ig, ix)] = csig[(ig, ix)] / cflx[ig];
        }
        self.sig = sig;
        if nout != 0 {
            b[1] = 0.0;
            b[2] = self.efmean;
            b[3] = 0.0;
            b[4] = 0.0;
            b[5] = ngn as f64;
            b[6] = 0.0;
            self.write_column(c, csig, ix, b, &mut nb, &mut nwds);
        }

        //--print data in columns.
        self.print_column(c, "chi   ", 18, cflx, csig);
        if nout != 0 {
            c.afend(nout, 0);
        }
    }

    /// Read the fission spectrum (chi) from the ngout tape.
    pub(super) fn rdchi(&mut self, c: &mut Ctx, matd: i32, b: &mut RV, chi: &mut RV) {
        let (mut nb, mut nwds) = (0i32, 0i32);

        //--set up header record
        c.repoz(self.ngout);
        c.findf(matd, 5, 18, self.ngout);
        c.contio(self.ngout, 0, 0, &mut b.at(1), &mut nb, &mut nwds);
        let ngt = c.n2h;
        for i in 1..=ngt {
            chi[i] = 0.0;
        }

        //--retrieve desired chi
        let mut jg = 0;
        while jg < ngt {
            c.listio(self.ngout, 0, 0, &mut b.at(1), &mut nb, &mut nwds);
            jg = c.n2h;
            chi[jg] = b[8];
        }
    }

    /// The 1/451 record of musigc and fssigc: the coarse group structure
    /// on nout, as groupr writes it (`n1` is -11 or -12).
    fn write_groups(&mut self, c: &mut Ctx, b: &mut RV, n1: f64) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let nout = self.nout;
        let ngn = self.ngn;
        c.math = self.matd;
        c.mfh = 1;
        c.mth = 451;
        b[1] = self.za;
        b[2] = self.awr;
        // pass iverf on to covr
        b[3] = c.iverf as f64;
        b[4] = 0.0;
        b[5] = n1;
        b[6] = 0.0;
        c.contio(0, nout, 0, &mut b.at(1), &mut nb, &mut nw);
        b[1] = self.tempin;
        b[2] = 0.0;
        b[3] = ngn as f64;
        nw = 6;
        for i in 1..=ngn + 1 {
            nw += 1;
            b[nw] = self.egn[i];
        }
        let np = nw - 6;
        b[5] = np as f64;
        let mut loc = 1;
        c.listio(0, nout, 0, &mut b.at(loc), &mut nb, &mut nw);
        while nb > 0 {
            loc += nw;
            c.moreio(0, nout, 0, &mut b.at(loc), &mut nb, &mut nw);
        }
        c.asend(nout, 0);
        c.afend(nout, 0);
    }

    /// Write csig(:,ix) as a LIST record on nout (b(1:6) is the head) and
    /// the SEND record (labels 300 to 310 of musigc and fssigc).
    fn write_column(&mut self, c: &mut Ctx, csig: &RM, ix: i32, b: &mut RV, nb: &mut i32, nwds: &mut i32) {
        let nout = self.nout;
        let ngn = self.ngn;
        let mut ibase = 6;
        let mut ip = 0;
        for ig in 1..=ngn {
            ip += 1;
            b[ibase + ip] = csig[(ig, ix)];
            if ip < c.npage && ig < ngn {
                continue;
            }
            if ibase != 0 {
                c.listio(0, nout, 0, &mut b.at(1), nb, nwds);
                ibase = 0;
                ip = 0;
            } else {
                c.moreio(0, nout, 0, &mut b.at(1), nb, &mut ip);
                ip = 0;
            }
        }
        c.asend(nout, 0);
    }

    /// The table of multigroup data of musigc and fssigc.
    fn print_column(&self, c: &mut Ctx, name: &str, mt: i32, cflx: &RV, csig: &RM) {
        c.io.so("\n table of multigroup data\n");
        c.io.so(&format!(" group   lower       group     {}", name));
        c.io.so(&format!("  no.    energy      flux      mt{}", ffmt::i(mt, 3)));
        c.io.so(" -----   ------      -----     ----------");
        for ig in 1..=self.ngn {
            c.io.so(&format!(
                "{}{}{}{}",
                ffmt::i(ig, 5),
                ffmt::e1p(self.egn[ig], 12, 4),
                ffmt::e1p(cflx[ig], 12, 4),
                ffmt::e1p(csig[(ig, 1)], 12, 4)
            ));
        }
    }
}

/// Driver routine for the transformation matrix (cm to lab).
fn matrixin(awr: f64, res: &mut [f64; 11]) {
    let nlmax = 20;
    matrixej(awr, nlmax, res);
}

/// Calculate a transformation matrix. Only `res` (the first 10 elements
/// of row 2) leaves the routine; the rest of the matrix (the Fortran
/// `bc`) is not used by the caller, but it is calculated as in the
/// Fortran.
fn matrixej(awr: f64, nm: i32, res: &mut [f64; 11]) {
    let m = nm + 1;
    let a = awr;
    let g = 1.0 / a;
    let mm = (2 * m).min(30);
    // t(65,65), as t[l][i]
    let mut t = vec![[0.0f64; 66]; 66];
    for i in 1..=mm as usize {
        for l in 1..=m as usize {
            t[l][i] = 0.0;
        }
    }
    t[1][1] = 1.0;
    t[2][1] = 2.0 * g / 3.0;
    t[2][2] = 1.0 - 6.0 * powc(g, 2) / 10.0;
    let mut mup = 0i32;
    let mut to120 = false;
    for i in 3..=mm {
        let i1 = i - 1;
        let z1 = i1 as f64;
        let z2 = (i1 + 2) as f64;
        let z3 = (2 * i1 - 1) as f64;
        let z4 = (2 * i1 + 3) as f64;
        let i2 = i1 - 1;
        let x1 = (z1 / z3 - z2 * powc(g, 2) / z4) * powi(-g, i2);
        t[2][i as usize] = x1;
        if mup == 0 {
            if x1.abs() >= 1.0e-16 {
                continue;
            }
            mup = i1;
        }
        // 105
        if x1.abs() < 1.0e-32 {
            to120 = true;
            break;
        }
    }
    if !to120 && mup == 0 {
        mup = m;
    }
    // 120
    let mut ilo = 1;
    for l in 3..=m {
        let l1 = l - 2;
        let z1 = (2 * l1 + 1) as f64;
        let z2 = (l1 + 1) as f64;
        let z3 = l1 as f64;
        let ilow = ilo;
        for i in ilow..=mm {
            let i1 = i - 1;
            let mut sum = -(z3 * t[l1 as usize][i as usize] / z2);
            for n1 in 1..=mup {
                let x2 = t[2][n1 as usize];
                if x2.abs() == 0.0 {
                    continue;
                }
                let n2 = n1 - 1;
                let mut max = n2 + i1 + 1;
                if max > mm {
                    max = mm;
                }
                let min = (n2 - i1).abs() + 1;
                let mut sum1 = 0.0f64;
                let mut m1 = min;
                while m1 <= max {
                    let x1 = t[(l1 + 1) as usize][m1 as usize];
                    if x1.abs() >= 1.0e-16 {
                        let m2 = m1 - 1;
                        sum1 = sum + powc(cleb(n2, m2, i1), 2) * x1;
                    }
                    m1 += 2;
                }
                sum = sum + z1 * x2 * sum1 / z2;
            }
            if i >= l || sum.abs() < t[(l - 1) as usize][i as usize].abs() {
                // 147
                t[l as usize][i as usize] = sum;
            } else {
                // 148
                ilo = i + 1;
            }
        }
    }
    for i in 1..=10 {
        res[i] = t[2][i];
    }
}

/// Clebsch-Gordan coefficient.
fn cleb(i1: i32, i2: i32, i3: i32) -> f64 {
    const FAC: [f64; 101] = [
        1.0e0,
        1.0e0,
        2.0e0,
        6.0e0,
        2.4e0,
        1.2e0,
        7.2e0,
        5.04e0,
        4.032e0,
        3.6288e0,
        3.6288e0,
        3.99168e0,
        4.790016e0,
        6.2270208e0,
        8.7178291e0,
        1.3076744e0,
        2.0922790e0,
        3.5568743e0,
        6.4023737e0,
        1.2164510e0,
        2.4329020e0,
        5.1090942e0,
        1.1240007e0,
        2.5852017e0,
        6.2044840e0,
        1.5511210e0,
        4.0329146e0,
        1.0888869e0,
        3.0488834e0,
        8.8417620e0,
        2.6525286e0,
        8.2228387e0,
        2.6313084e0,
        8.6833176e0,
        2.9523280e0,
        1.0333148e0,
        3.7199333e0,
        1.3763753e0,
        5.2302262e0,
        2.0397882e0,
        8.1591528e0,
        3.3452527e0,
        1.4050061e0,
        6.0415263e0,
        2.6582716e0,
        1.1962222e0,
        5.5026222e0,
        2.5862324e0,
        1.2413916e0,
        6.0828186e0,
        3.0414093e0,
        1.5511188e0,
        8.0658175e0,
        4.2748833e0,
        2.3084370e0,
        1.2696403e0,
        7.1099859e0,
        4.0526920e0,
        2.3505613e0,
        1.3868312e0,
        8.3209871e0,
        5.0758021e0,
        3.1469973e0,
        1.9826083e0,
        1.2688693e0,
        8.2476506e0,
        5.4434494e0,
        3.6471111e0,
        2.4800355e0,
        1.7112245e0,
        1.1978572e0,
        8.5047859e0,
        6.1234458e0,
        4.4701155e0,
        3.3078854e0,
        2.4809141e0,
        1.8854947e0,
        1.4518309e0,
        1.1324281e0,
        8.9461821e0,
        7.1569457e0,
        5.7971260e0,
        4.7536433e0,
        3.9455240e0,
        3.3142401e0,
        2.8171041e0,
        2.4227095e0,
        2.1077573e0,
        1.8548264e0,
        1.6507955e0,
        1.4857160e0,
        1.3520015e0,
        1.2438414e0,
        1.1567725e0,
        1.0873662e0,
        1.0329978e0,
        9.9167793e0,
        9.6192760e0,
        9.4268904e0,
        9.3326215e0,
        9.3326215e0,
    ];
    const NFAC: [i32; 101] = [
        0, 0, 0, 0, 1, 2, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 13, 14, 15, 17, 18, 19, 21, 22, 23, 25, 26, 28, 29, 30, 32,
        33, 35, 36, 38, 40, 41, 43, 44, 46, 47, 49, 51, 52, 54, 56, 57, 59, 61, 62, 64, 66, 67, 69, 71, 73, 74, 76, 78,
        80, 81, 83, 85, 87, 89, 90, 92, 94, 96, 98, 100, 101, 103, 105, 107, 109, 111, 113, 115, 116, 118, 120, 122,
        124, 126, 128, 130, 132, 134, 136, 138, 140, 142, 144, 146, 148, 149, 151, 153, 155, 157,
    ];
    let fac = |n: i32| FAC[(n - 1) as usize];
    let nfac = |n: i32| NFAC[(n - 1) as usize];

    let n1 = i1 + i2 - i3 + 1;
    if n1 <= 0 {
        return 0.0;
    }
    let n2 = i1 - i2 + i3 + 1;
    if n2 <= 0 {
        return 0.0;
    }
    let n3 = -i1 + i2 + i3 + 1;
    if n3 <= 0 {
        return 0.0;
    }
    let it = i1 + i2 + i3;
    if it % 2 != 0 {
        return 0.0;
    }
    let n4 = it + 2;
    let mut nept = nfac(n1) + nfac(n2) + nfac(n3) - nfac(n4);
    if nept >= 33 {
        return 0.0;
    }
    // 50
    let mut arg = fac(n1) * fac(n2) * fac(n3) / fac(n4);
    let mut z1 = arg * ipow(10, nept) as f64;
    let d123 = sqrt(z1);
    let is = it / 2;
    let mut signx = 1.0f64;
    if (is + i3) % 2 == 1 {
        signx = -1.0;
    }
    let ia = is + 1;
    let ib = is - i1 + 1;
    let ic = is - i2 + 1;
    let id = is - i3 + 1;
    nept = nfac(ia) - nfac(ib) - nfac(ic) - nfac(id);
    arg = fac(ia) / (fac(ib) * fac(ic) * fac(id));
    z1 = (2 * i3 + 1) as f64;
    signx * sqrt(z1) * d123 * arg * ipow(10, nept) as f64
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matrixin_row2() {
        // t(2,1) = 2/(3A) and t(2,2) = 1 - 0.6/A**2
        let mut res = [0.0f64; 11];
        matrixin(10.0, &mut res);
        assert_eq!(res[1], 2.0 * 0.1 / 3.0);
        assert_eq!(res[2], 1.0 - 6.0 * (0.1 * 0.1) / 10.0);
        assert!(res[3] != 0.0);
    }

    #[test]
    fn cleb_zero_cases() {
        assert_eq!(cleb(0, 0, 1), 0.0); // odd sum
        assert_eq!(cleb(3, 0, 0), 0.0); // triangle rule
                                        // <1 0 1 0|0 0> case of the Fortran formula: -sqrt(1/3)
        assert_eq!(cleb(1, 1, 0), -1.0 * sqrt(1.0f64 / 3.0) * 1.0 * 1.0);
    }

    /// log10 of n! (n up to 20, exact enough for the floor).
    fn lf(n: i32) -> f64 {
        (2..=n).map(|k| (k as f64).log10()).sum()
    }

    /// The two powers of ten of `cleb` (`nept`), and the exact
    /// <l1 0 l2 0|L 0> (Racah formula).
    fn racah(l1: i32, l2: i32, l: i32) -> (i32, i32, f64) {
        let fl = |n: i32| lf(n).floor() as i32;
        let g = (l1 + l2 + l) / 2;
        let n1 = fl(l1 + l2 - l) + fl(l1 - l2 + l) + fl(-l1 + l2 + l) - fl(l1 + l2 + l + 1);
        let n2 = fl(g) - fl(g - l1) - fl(g - l2) - fl(g - l);
        let d = lf(l1 + l2 - l) + lf(l1 - l2 + l) + lf(-l1 + l2 + l) - lf(l1 + l2 + l + 1);
        let a = lf(g) - lf(g - l1) - lf(g - l2) - lf(g - l);
        let sign = if (g + l) % 2 == 1 { -1.0 } else { 1.0 };
        (n1, n2, sign * ((2 * l + 1) as f64).sqrt() * 10f64.powf(d / 2.0 + a))
    }

    #[test]
    fn cleb_matches_racah_or_fortran_integer_power() {
        // The Fortran scales with the integer 10**nept: for a negative
        // nept that is 0, so cleb is 0. Otherwise cleb is the
        // Clebsch-Gordan coefficient <l1 0 l2 0|L 0>.
        let (mut exact, mut zero) = (0, 0);
        for l1 in 0..=6i32 {
            for l2 in 0..=6i32 {
                for l in (l1 - l2).abs()..=(l1 + l2) {
                    if (l1 + l2 + l) % 2 != 0 {
                        assert_eq!(cleb(l1, l2, l), 0.0);
                        continue;
                    }
                    let (n1, n2, want) = racah(l1, l2, l);
                    let got = cleb(l1, l2, l);
                    if n1 < 0 || n2 < 0 {
                        assert_eq!(got, 0.0, "{} {} {}", l1, l2, l);
                        zero += 1;
                    } else if n1 <= 9 && n2 <= 9 {
                        assert!((got - want).abs() < 1e-7, "{} {} {}: {} {}", l1, l2, l, got, want);
                        exact += 1;
                    }
                }
            }
        }
        // Most cases are 0 (for example <1 0 1 0|2 0>, where nept = -1).
        assert!(exact >= 4 && zero > 100, "exact {} zero {}", exact, zero);
        assert_eq!(cleb(1, 1, 2), 0.0);
    }

    #[test]
    fn matrixin_heavy_target() {
        // for a very heavy target the cm and lab frames are the same: row 2
        // is (0, 1, 0, ...)
        let mut res = [0.0f64; 11];
        matrixin(1e8, &mut res);
        assert!(res[1].abs() < 1e-8);
        assert!((res[2] - 1.0).abs() < 1e-15);
        assert!(res[3].abs() < 1e-8 && res[4].abs() < 1e-16);
        // the terms fall off as powers of 1/A
        matrixin(12.0, &mut res);
        for i in 3..10 {
            assert!(res[i + 1].abs() < res[i].abs(), "i={}", i);
        }
    }
}

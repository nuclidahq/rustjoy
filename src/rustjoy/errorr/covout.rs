//! ERRORR: covariances in the user group structure and the output tape
//! (covout), and the coarse-group cross sections (sigc).

use super::{Errorr, NDIG, NMTMAX, SLACK};
use crate::endf::Ctx;
use crate::farr::{RM, RV};
use crate::ffmt;
use crate::fmath::nint;
use crate::util::sigfig;

/// The labels of the loop over the input covariance matrices in covout.
#[derive(Clone, Copy)]
enum St {
    L200,
    L205,
    L210,
    L220,
    L225,
    L380,
    L383,
    L385,
}

/// Fortran `nx` before a data edit descriptor: gfortran writes the blanks
/// only when more output follows in the record, so a list that ends the
/// record has no trailing blanks.
fn join_groups(items: &[String], sep: usize) -> String {
    items.join(&" ".repeat(sep))
}

impl Errorr {
    /// Compute the output covariances for all requested reactions in the
    /// user group structure, list them and write them on the output tape.
    pub(super) fn covout(&mut self, c: &mut Ctx) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let eps = 1.0e-20f64;
        let zero = 0.0f64;

        //--allocate storage.
        let nmts = self.nmt1;
        let mut nmt1d = self.nmt1;
        let mut nm = 0i32;
        let mut mt1old = 0i32;
        let mut mt1lst = 0i32;
        let mut ldlst = -1i32;
        let mut ldold = -1i32;
        let mut iyp = 0usize;
        let mut iy = 0usize;
        let mut nmt1h = 0i32;
        let mut ld0 = 0i32;
        let mut nmd = 0i32;
        let mut nwds = 10_000_000i32;
        let ngn = self.ngn;
        let nunion = self.nunion;
        let mut scr = RV::new(nwds as usize + SLACK);
        if self.mf32 != 0 {
            let nngn = (ngn * (ngn + 1) / 2) as usize;
            let ngn2 = (ngn * ngn) as usize;
            self.cff = RV::new(nngn);
            self.cfg = RV::new(ngn2);
            self.cgg = RV::new(nngn);
            self.cee = RV::new(nngn);
            self.cef = RV::new(ngn2);
            self.ceg = RV::new(ngn2);
            self.ctt = RV::new(nngn);
            self.ufg = RV::new(ngn2);
            self.uef = RV::new(ngn2);
            self.ueg = RV::new(ngn2);
            self.uff = RV::new(nngn);
            self.ugg = RV::new(nngn);
            self.uee = RV::new(nngn);
            self.utt = RV::new(nngn);
        }
        let mut cflx = RV::new(ngn as usize);
        let mut xmu = RV::new(0);
        let mut alsig = RM::new(0, 0);
        let mut clflx = RM::new(0, 0);
        if self.mfcov == 34 {
            xmu = RV::new(ngn as usize);
            alsig = RM::new(ngn as usize, 2);
            clflx = RM::new(ngn as usize, 2);
        }
        let mut lmt1 = vec![0i32; 0];
        let mut lmt2 = vec![0i32; 0];
        if self.nlump > 0 {
            lmt1 = vec![0i32; NMTMAX + 2];
            lmt2 = vec![0i32; NMTMAX + 2];
        }
        let mut alp = RV::new(nunion as usize + SLACK);
        let mut csig = RM::new(ngn as usize, self.nmt1.max(1) as usize);
        let mut cova = RM::new(ngn as usize, ngn as usize);
        let mut lmtold;
        let mut nmtold = 0usize;
        if self.nlump > 0 {
            let mut k = 0usize;
            for i in 1..=self.nlump {
                let mtl = self.lump[1 + 2 * (i - 1)];
                let n = self.lump[1 + 2 * (i - 1) + 1];
                let loc = self.nlmt * (i - 1);
                for j in 1..=n {
                    k += 1;
                    self.mtd = self.lmt[loc + j];
                    lmt1[k] = self.mtd;
                    lmt2[k] = mtl;
                }
            }
            lmtold = lmt1[1];
            nmtold = 0;
            lmt1[k + 1] = 1000;
        } else {
            lmtold = 1000;
        }

        //--position new gout tape (if any) for output.
        c.repoz(self.nscr1);
        let nout = self.nout;
        if nout != 0 {
            c.repoz(nout);
            c.repoz(self.ngout);
            c.nsh = 0;
            c.repoz(self.nin);
            let mut ntape = self.nin;
            if self.nin == 0 {
                ntape = self.ngout;
            }
            // write a tape id on nout
            c.tpidio(ntape, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            c.math = 0;
            c.mfh = 0;
            c.mth = 0;
            c.tpidio(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
            if self.nin != 0 {
                // copy input covariance tape to nout
                c.contio(self.nin, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                loop {
                    c.tomend(self.nin, nout, 0, &mut scr.at(1));
                    c.contio(self.nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    if c.math == -1 {
                        break;
                    }
                    c.contio(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                }
            }
        }

        //--compute coarse-group cross sections.
        if self.mfcov == 31 {
            self.sigc(c, &mut csig, &mut cflx, &mut scr);
        } else if self.mfcov == 33 {
            self.sigc(c, &mut csig, &mut cflx, &mut scr);
            if self.irespr == 0 {
                self.resprp(c, nwds, &cflx, &mut scr);
            } else if self.irespr == 1 {
                self.resprx(c, nwds, &mut scr, &cflx, &csig);
            }
        } else if self.mfcov == 34 {
            self.musigc(c, &mut csig, &mut cflx, &mut scr, &mut alp);
            for ijk in 1..=ngn {
                xmu[ijk] = csig[(ijk, 1)];
            }
        } else if self.mfcov == 35 {
            self.fssigc(c, &mut csig, &mut cflx, &mut scr);
        } else if self.mfcov == 40 {
            self.sigc(c, &mut csig, &mut cflx, &mut scr);
        }
        c.closz(self.nscr2); // opened in covcal, finished with it now

        //--make a second copy of the fine-group covariance scratch tape
        self.nscr2 = 12 * self.imode;
        c.openz(self.nscr2, 1);
        c.repoz(self.nscr1);
        c.repoz(self.nscr2);
        c.nsc = 0;
        c.totend(self.nscr1, 0, self.nscr2, &mut scr.at(1));
        c.repoz(self.nscr1);
        c.repoz(self.nscr2);

        let mut un = self.un.clone();
        let mut egn = self.egn.clone();
        let mut cov = std::mem::take(&mut self.cov);
        let nek = self.nek;
        let mut k = 0i32;
        let (mut ld, mut ld1) = (0i32, 0i32);
        let mut mt1 = 0i32;
        let mut jg;

        //--loop over first reactions
        for ix in 1..=self.nmt as usize {
            let mut iabort = 0;
            self.mtd = self.mts[ix];
            let izap = self.mzap[ix];

            //--write the head record for this section on nout
            c.math = self.matd;
            c.mfh = self.mfcov;
            if c.mfh == 31 {
                c.mfh = 33;
            }
            if self.nlump > 0 && lmtold < self.mts[ix] {
                while lmtold < self.mts[ix] {
                    c.mth = lmtold;
                    scr[1] = self.za;
                    if self.mfcov != 40 {
                        scr[2] = self.awr;
                    } else {
                        scr[2] = izap as f64;
                    }
                    scr[3] = 0.0;
                    scr[4] = lmt2[nmtold + 1] as f64;
                    scr[5] = 0.0;
                    scr[6] = 0.0;
                    c.contio(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                    c.asend(nout, 0);
                    nmtold += 1;
                    lmtold = lmt1[nmtold + 1];
                }
            }
            c.mth = self.mts[ix];
            scr[1] = self.za;
            if self.mfcov != 40 {
                scr[2] = self.awr;
            } else {
                scr[2] = izap as f64;
            }
            scr[3] = 0.0;
            scr[4] = 0.0;
            scr[5] = 0.0;
            scr[6] = (nmts - ix as i32 + 1) as f64;
            if self.mfcov == 34 {
                c.mth = 251;
                scr[4] = self.irelco as f64;
                scr[5] = self.legord as f64;
                scr[6] = self.legord as f64;
            }
            c.contio(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);

            //--loop over second reactions
            'l180: for ixp in ix..=nmts as usize {
                let mut izero = 0;

                //--check for the trivial derivation case where both ix and ixp
                //--are directly evaluated. if it is, set isd=1.
                let mut isd = 0;
                if iabort != 1 {
                    let mut all = true;
                    k = 1;
                    while k <= nek {
                        if self.akxy[(ix as i32, ix as i32, k)] == zero {
                            all = false;
                            break;
                        }
                        if self.akxy[(ixp as i32, ixp as i32, k)] == zero {
                            all = false;
                            break;
                        }
                        k += 1;
                    }
                    if all {
                        isd = 1;
                    }
                }

                //--initialize this covariance matrix
                for i in 1..=ngn {
                    for j in 1..=ngn {
                        cova[(i, j)] = 0.0;
                    }
                }

                self.nscr1 = (11 + isd) * self.imode;
                let nscr1 = self.nscr1;
                if isd != 1 {
                    c.repoz(nscr1);
                }

                //--accumulate contributions to this matrix
                //--from all matrices and fine groups on tape.
                let mut mta = 0i32;
                let mut st = St::L200;
                jg = 0;
                loop {
                    match st {
                        St::L200 => {
                            if isd == 1 && ix != ixp {
                                st = St::L210;
                                continue;
                            }
                            c.contio(nscr1, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                            if c.mfh == 0 {
                                break;
                            }
                            if c.mth == 0 {
                                continue;
                            }
                            if self.mfcov == 34 {
                                nmt1h = c.n1h;
                            } else {
                                nmt1h = c.l2h;
                            }
                            if isd != 1 {
                                st = St::L205;
                                continue;
                            }
                            nmt1d = nmt1h;
                            nmd = 0;
                            if c.mth == self.mts[ix] {
                                st = St::L205;
                                continue;
                            }
                            // skip empty covariance matrices for the derived mts
                            c.tosend(nscr1, 0, 0, &mut scr.at(1));
                        }
                        St::L205 => {
                            mt1lst = 1000;
                            mt1old = mt1lst;
                            nm = 0;
                            if self.mfcov == 34 {
                                ldlst = -1;
                                ldold = -1;
                            }
                            st = St::L210;
                        }
                        St::L210 => {
                            if isd == 1 && nmd >= nmt1d {
                                break;
                            }
                            st = St::L220;
                        }
                        St::L220 => {
                            //--loop over list records
                            c.listio(nscr1, 0, 0, &mut scr.at(1), &mut nb, &mut nwds);
                            if self.mfcov == 35 && self.ifissp - 1 != nm {
                                jg = c.n2h;
                                st = St::L380;
                                continue;
                            }
                            let mat1 = c.l1h;
                            mt1 = c.l2h;
                            mta = mt1 + 1000 * mat1;
                            if self.mfcov == 34 {
                                if c.mth == 0 {
                                    continue 'l180;
                                }
                                ld = nint(c.c1h);
                                ld1 = nint(c.c2h);
                                ld0 = ld * 100 + ld1;
                                if ld0 != ldlst {
                                    k = 1;
                                }
                                if isd != 1 {
                                    st = St::L225;
                                    continue;
                                }
                                if ld0 != ldlst {
                                    nmd += 1;
                                }
                                if mt1 == self.mts[ixp] && mat1 == self.mats[ixp] {
                                    st = St::L225;
                                    continue;
                                }
                                let strng = format!(
                                    "ld={}  ld1={}  mt1={}",
                                    ffmt::i(ld, 3),
                                    ffmt::i(ld1, 3),
                                    ffmt::i(mt1, 3)
                                );
                                c.error("covout", "illegal condition for sad.", &strng);
                            }
                            if mta != mt1lst {
                                k = 1;
                            }
                            if isd != 1 {
                                st = St::L225;
                                continue;
                            }
                            if mta != mt1lst {
                                nmd += 1;
                            }
                            if mt1 == self.mts[ixp] && mat1 == self.mats[ixp] {
                                st = St::L225;
                                continue;
                            }
                            // skip empty covariance matrices for the derived and
                            // non-requested mt1-s
                            if nmd < nmt1d {
                                while nb != 0 {
                                    c.moreio(nscr1, 0, 0, &mut scr.at(1), &mut nb, &mut nwds);
                                }
                                continue;
                            }

                            //--desired mt1 missing.  write empty matrix and abort
                            //--speed-up logic for this mt.
                            iabort = 1;
                            while nb != 0 {
                                c.moreio(nscr1, 0, 0, &mut scr.at(1), &mut nb, &mut nwds);
                            }
                            break;
                        }
                        St::L225 => {
                            let mat1 = c.l1h;
                            mt1 = c.l2h;
                            if self.mfcov == 34 {
                                if ld0 != ldlst {
                                    nm += 1;
                                }
                                ldlst = ld0;
                            } else if self.mfcov != 35 {
                                if mta != mt1lst {
                                    nm += 1;
                                }
                            }
                            mt1lst = mta;
                            let nwr = c.n1h;
                            jg = c.n2h;
                            st = St::L380;
                            if nwr == 1 && scr[7] == zero {
                                continue;
                            }
                            // index first coarse group
                            let egtjg = un[jg];
                            let mut ig = 0;
                            for i in 1..=ngn {
                                ig = i;
                                if egtjg >= egn[i] && egtjg < egn[i + 1] {
                                    break;
                                }
                            }
                            // read in rest of data for this group
                            let mut ibase = 6;
                            let mut ia = 0;
                            for i in 1..=nwr {
                                ia += 1;
                                cov[i] = scr[ibase + ia];
                                if nb > 0 && ibase + ia >= nwds {
                                    c.moreio(nscr1, 0, 0, &mut scr.at(1), &mut nb, &mut nwds);
                                    ibase = 0;
                                    ia = 0;
                                }
                            }
                            if egtjg >= egn[ngn + 1] {
                                continue;
                            }
                            // index reactions
                            let same = if self.mfcov == 34 { ld0 == ldold } else { mta == mt1old };
                            if !same {
                                iy = 0;
                                for i in 1..=self.nmt as usize {
                                    if c.mth == self.mts[i] {
                                        iy = i;
                                    }
                                }
                                iyp = 0;
                                for i in 1..=nmts as usize {
                                    if mt1 == self.mts[i] && mat1 == self.mats[i] {
                                        iyp = i;
                                    }
                                }
                                if iy == 0 || iyp == 0 {
                                    c.error("covout", "unable to find iy or iyp from mts array.", " ");
                                }
                                mt1old = mta;
                                if self.mfcov == 34 {
                                    ldold = ld0;
                                }
                            }
                            // index derived energy range for jg
                            // 280
                            loop {
                                if egtjg >= self.ek[k as usize] && egtjg < self.ek[k as usize + 1] {
                                    break;
                                }
                                if k == nek {
                                    break;
                                }
                                k += 1;
                            }
                            if !(egtjg >= self.ek[k as usize] && egtjg < self.ek[k as usize + 1]) {
                                continue;
                            }
                            // 300
                            let mut igp = 1;
                            let mut kp = 1i32;
                            'l310: for jgp in 1..=nwr {
                                if cov[jgp] == zero {
                                    continue;
                                }
                                let egtjgp = un[jgp];
                                // index derived energy range for jgp
                                loop {
                                    // 320
                                    if egtjgp >= self.ek[kp as usize] && egtjgp < self.ek[kp as usize + 1] {
                                        break;
                                    }
                                    if kp == nek {
                                        continue 'l310;
                                    }
                                    kp += 1;
                                }
                                // index second coarse group
                                loop {
                                    // 330
                                    if egtjgp >= egn[igp] && egtjgp < egn[igp + 1] {
                                        break;
                                    }
                                    if igp == ngn {
                                        continue 'l310;
                                    }
                                    igp += 1;
                                }
                                // add this contribution
                                // 350
                                let (iy3, ix3, iyp3, ixp3) = (iy as i32, ix as i32, iyp as i32, ixp as i32);
                                if iyp == iy {
                                    cova[(igp, ig)] = cova[(igp, ig)]
                                        + self.akxy[(iy3, ix3, k)] * self.akxy[(iyp3, ixp3, kp)] * cov[jgp];
                                    if cova[(igp, ig)] != zero {
                                        izero = 1;
                                    }
                                } else {
                                    cova[(igp, ig)] = cova[(igp, ig)]
                                        + self.akxy[(iy3, ix3, k)] * self.akxy[(iyp3, ixp3, kp)] * cov[jgp];
                                    if cova[(igp, ig)] != zero {
                                        izero = 1;
                                    }
                                    cova[(ig, igp)] = cova[(ig, igp)]
                                        + self.akxy[(iyp3, ix3, kp)] * self.akxy[(iy3, ixp3, k)] * cov[jgp];
                                    if cova[(ig, igp)] != zero {
                                        izero = 1;
                                    }
                                }
                            }
                            // 380
                        }
                        St::L380 => {
                            // close loops over groups and covariance matrices.
                            if jg < nunion {
                                st = St::L220;
                                continue;
                            }
                            if self.mfcov == 35 {
                                nm += 1;
                                if nm == self.ifissp {
                                    break;
                                }
                                st = St::L383;
                                continue;
                            }
                            if isd != 1 {
                                st = St::L385;
                                continue;
                            }
                            if izero == 0 {
                                break;
                            }
                            if ix != iy || ixp != iyp {
                                c.error("covout", "unexpectedly, ix ne iy or ixp ne iyp..", " ");
                            }
                            // in the trivial derivation case, terminate loops over mt and mt1
                            st = St::L383;
                        }
                        St::L383 => {
                            if nmt1h > 1 && nm < nmt1h {
                                st = St::L220;
                            } else {
                                break;
                            }
                        }
                        St::L385 => {
                            if self.mfcov == 34 {
                                c.error("covout", "please check isd=1", " ");
                            }
                            if nm < nmt1h {
                                st = St::L220;
                            } else {
                                st = St::L200;
                            }
                        }
                    }
                }
                // 390

                // add contribution from resonance-parameter uncertainty
                if self.mfcov == 33 && self.mf32 != 0 {
                    self.rescon(c, ix, ixp, &csig, &mut cova, &mut izero);
                }

                //--write out covariance matrix elements for this
                //--range of coarse groups.
                c.math = self.matd;
                c.mfh = self.mfcov;
                if c.mfh == 31 {
                    c.mfh = 33;
                }
                c.mth = self.mts[ix];
                scr[1] = 0.0;
                scr[2] = 0.0;
                scr[3] = self.mats[ixp] as f64;
                scr[4] = self.mts[ixp] as f64;
                scr[5] = 0.0;
                scr[6] = ngn as f64;
                if self.mfcov == 34 {
                    c.mth = 251;
                    scr[3] = c.mth as f64;
                    scr[4] = ld as f64;
                    scr[5] = ld1 as f64;
                }
                nwds = 6;
                c.contio(0, nout, 0, &mut scr.at(1), &mut nb, &mut nwds);
                let time = c.timer();
                let rel = if self.irelco == 0 { " absolute" } else { " relative" };
                if self.mats[ixp] != 0 {
                    if self.irelco == 0 || self.irelco == 1 {
                        c.io.so(&format!(
                            "\n{} covariance ( mt{} , ig , mat{}/mt{} , igp ){}{}s\n",
                            rel,
                            ffmt::i(c.mth, 3),
                            ffmt::i(self.mats[ixp], 4),
                            ffmt::i(self.mts[ixp], 3),
                            " ".repeat(11),
                            ffmt::f(time, 9, 1)
                        ));
                    }
                } else if self.mfcov == 31 || self.mfcov == 33 || self.mfcov == 35 || self.mfcov == 40 {
                    if self.irelco == 0 || self.irelco == 1 {
                        c.io.so(&format!(
                            "\n{} covariance ( mt{} , ig , mt{} , igp ){}{}s\n",
                            rel,
                            ffmt::i(c.mth, 3),
                            ffmt::i(self.mts[ixp], 3),
                            " ".repeat(19),
                            ffmt::f(time, 9, 1)
                        ));
                    }
                    if self.mfcov == 40 {
                        c.io.so(&format!("final metastable state lfs{}\n", ffmt::i(self.lfs, 3)));
                    }
                } else if self.mfcov == 34 {
                    if self.irelco == 0 || self.irelco == 1 {
                        c.io.so(&format!(
                            "\n{} covariance ( mt{} , ig , mt{} , igp ){}{}s\n             same as ( mt{} , ig , mt{} , igp )",
                            rel,
                            ffmt::i(self.mts[ix], 3),
                            ffmt::i(self.mts[ixp], 3),
                            " ".repeat(19),
                            ffmt::f(time, 9, 1),
                            ffmt::i(251, 3),
                            ffmt::i(251, 3)
                        ));
                    }
                }
                if self.mfcov == 34 {
                    c.io.so(&format!(" for legendre component: {} and {}", ffmt::i(ld, 2), ffmt::i(ld1, 2)));
                }
                if self.iprint != 0 {
                    if izero == 1 {
                        c.io.so("  ig   igp         +0         +1         +2");
                        c.io.so(" ---   ---       ----       ----       ----");
                    }
                    if izero == 0 {
                        c.io.so(" zero");
                    }
                }
                if self.mfcov == 34 {
                    let mtd = self.mtd;
                    self.alsigc(c, &mut alsig, &mut clflx, &mut scr, &mut alp, ld, ld1, mtd, mt1);
                    c.mth = 251;
                    // alsigc can apply sigfig to un and egn (the Fortran
                    // uses the module arrays)
                    un = self.un.clone();
                    egn = self.egn.clone();
                }
                for ig in 1..=ngn {
                    let mut ig2lo = 0;
                    let mut ng2 = 0;
                    let mut ip = 0;
                    let mut ibase = 6;
                    for igp in 1..=ngn {
                        ip += 1;
                        // calculate absolute covariances
                        if self.mfcov == 34 {
                            scr[ibase + ip] = cova[(igp, ig)] / (clflx[(ig, 1)] * clflx[(igp, 2)]);
                        } else {
                            scr[ibase + ip] = cova[(igp, ig)] / (cflx[ig] * cflx[igp]);
                        }
                        if scr[ibase + ip] != zero && self.irelco != 0 {
                            // calculate relative covariances
                            let mut denom = if self.mfcov == 34 {
                                xmu[igp] * xmu[ig]
                            } else {
                                csig[(ig, ix as i32)] * csig[(igp, ixp as i32)]
                            };
                            if self.mfcov == 35 {
                                if denom > zero {
                                    denom = denom.max(eps);
                                    scr[ibase + ip] =
                                        scr[ibase + ip] / denom * (egn[ig + 1] - egn[ig]) * (egn[igp + 1] - egn[igp]);
                                } else {
                                    scr[ibase + ip] = 0.0;
                                }
                            } else {
                                if denom > zero {
                                    denom = denom.max(eps);
                                    scr[ibase + ip] = scr[ibase + ip] / denom;
                                } else {
                                    scr[ibase + ip] = 0.0;
                                }
                            }
                        }
                        if scr[ibase + ip].abs() <= eps {
                            if ig2lo == 0 {
                                ip -= 1;
                            }
                        } else {
                            if ig2lo == 0 {
                                ig2lo = igp;
                            }
                            ng2 = igp;
                        }
                    }
                    if ng2 != 0 || ig >= ngn {
                        if ng2 == 0 {
                            ig2lo = ig;
                        }
                        if ng2 == 0 {
                            ng2 = ig;
                        }
                        scr[1] = 0.0;
                        scr[2] = 0.0;
                        scr[3] = (ng2 - ig2lo + 1) as f64;
                        scr[4] = ig2lo as f64;
                        scr[5] = (ng2 - ig2lo + 1) as f64;
                        scr[6] = ig as f64;
                        ip = ng2 - ig2lo + 1;
                        let mut istart = 1;
                        if self.mfcov == 34 {
                            c.mfh = self.mfcov;
                        }
                        c.listio(0, nout, 0, &mut scr.at(istart), &mut nb, &mut nw);
                        while nb != 0 {
                            istart += nw;
                            c.moreio(0, nout, 0, &mut scr.at(istart), &mut nb, &mut nw);
                        }
                        if izero != 0 && self.iprint != 0 {
                            ibase = 6;
                            let mut nwp = ip;
                            while nwp > 0 {
                                let nc = nwp.min(6);
                                let mut s = format!("{}{}", ffmt::i(ig, 4), ffmt::i(ig2lo, 6));
                                for i in 1..=nc {
                                    s.push_str(&ffmt::e1p(scr[ibase + i], 11, 3));
                                }
                                c.io.so(&s);
                                ibase += nc;
                                ig2lo += nc;
                                nwp -= nc;
                            }
                        }
                    }
                }

                //--write out diagonal covariance matrix elements of resonance
                //--parameters.
                if self.mfcov == 33 && self.mf32 != 0 {
                    self.res_diag(c, ix, ixp, &csig, &cflx, &mut scr);
                }

                //--close loops over reaction types.
                self.nscr1 = 11 * self.imode;
                mt1lst = 1000;
            }
            // 180
            c.asend(nout, 0);
        }

        //--covout is finished.
        c.closz(self.nscr1);
        c.closz(self.nscr2);
        if self.mfcov == 34 {
            c.closz(self.nscr4);
        }
        for v in [
            &mut self.cff, &mut self.cfg, &mut self.cgg, &mut self.cee, &mut self.cef, &mut self.ceg, &mut self.ctt,
            &mut self.ufg, &mut self.uef, &mut self.ueg, &mut self.uff, &mut self.ugg, &mut self.uee, &mut self.utt,
        ] {
            *v = RV::default();
        }
        self.crr = Vec::new();
        self.plele = RM::default();
        self.cov = cov;
        if nout == 0 {
            return;
        }
        c.afend(nout, 0);
        c.amend(nout, 0);
    }

    /// Calculate the coarse-group cross sections, write them (and the
    /// group structure) on nout, and list them.
    fn sigc(&mut self, c: &mut Ctx, csig: &mut RM, cflx: &mut RV, b: &mut RV) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let mut nwds = 0i32;
        let ngn = self.ngn;
        let nunion = self.nunion;
        let nout = self.nout;

        //--put the coarse group structure on nout, ala groupr
        if self.nlump != 0 {
            c.repoz(self.nscr3);
            c.closz(self.nscr3);
        }
        if nout != 0 {
            c.math = self.matd;
            c.mfh = 1;
            c.mth = 451;
            b[1] = self.za;
            b[2] = self.awr;
            b[3] = c.iverf as f64;
            b[4] = 0.0;
            b[5] = -11.0;
            if self.mfcov == 40 {
                b[5] = -14.0;
            }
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
            while nb != 0 {
                loc += nw;
                c.moreio(0, nout, 0, &mut b.at(loc), &mut nb, &mut nw);
            }
            c.asend(nout, 0);
            c.afend(nout, 0);
        }

        //--initialize
        let mut sg = RV::new(nunion as usize + SLACK);
        for i in 1..=nunion + 1 {
            self.un[i] = sigfig(self.un[i], NDIG, 0);
        }
        for i in 1..=ngn + 1 {
            self.egn[i] = sigfig(self.egn[i], NDIG, 0);
        }
        let egt = self.un.clone();
        let flux = self.flx.clone();
        // calculate coarse group flux
        for ig in 1..=ngn {
            cflx[ig] = 0.0;
            for jg in 1..=nunion {
                if egt[jg] >= self.egn[ig] && egt[jg] < self.egn[ig + 1] {
                    cflx[ig] = cflx[ig] + flux[jg];
                }
            }
        }

        //--loop over all reaction types.
        //--compute cross-group cross sections and write on output tape.
        let mut sig = std::mem::take(&mut self.sig);
        let izero = 0;
        for ix in 1..=self.nmt1 {
            let ixu = ix as usize;
            if self.mts[ixu] >= 851 && self.mts[ixu] <= 870 {
                let mut l = 0;
                for il in 1..=self.nlump {
                    let mtl = self.lump[1 + 2 * (il - 1)];
                    if mtl == self.mts[ixu] {
                        l = il;
                    }
                }
                if l == 0 {
                    let strng = format!("covariance reaction{}", ffmt::i(self.mts[ixu], 4));
                    c.error("sigc", &strng, "missing from lumping table.)");
                }
                let nmtl = self.lump[1 + 2 * (l - 1) + 1];
                for jg in 1..=nunion {
                    sig[jg] = 0.0;
                }
                for k in 1..=nmtl {
                    let mtd = self.lmt[self.nlmt * (l - 1) + k];
                    self.rdsig(c, self.mats[ixu], mtd, izero, &mut b.at(1), &mut sg.at(1));
                    for jg in 1..=nunion {
                        sig[jg] = sig[jg] + sg[jg];
                    }
                }
            } else {
                self.rdsig(c, self.mats[ixu], self.mts[ixu], self.mzap[ixu], &mut b.at(1), &mut sig.at(1));
            }
            for ig in 1..=ngn {
                csig[(ig, ix)] = 0.0;
                for jg in 1..=nunion {
                    if egt[jg] >= self.egn[ig] && egt[jg] < self.egn[ig + 1] {
                        csig[(ig, ix)] = csig[(ig, ix)] + sig[jg] * flux[jg];
                    }
                }
                if cflx[ig] > 0.0 {
                    csig[(ig, ix)] = csig[(ig, ix)] / cflx[ig];
                } else {
                    csig[(ig, ix)] = 0.0;
                }
            }
            if nout != 0 && self.mats[ixu] == 0 {
                c.math = self.matd;
                c.mfh = 3;
                c.mth = self.mts[ixu];
                b[1] = self.za;
                b[2] = self.mzap[ixu] as f64;
                b[3] = 0.0;
                b[4] = 0.0;
                b[5] = ngn as f64;
                b[6] = 0.0;
                let mut ibase = 6;
                let mut ip = 0;
                for ig in 1..=ngn {
                    ip += 1;
                    b[ibase + ip] = csig[(ig, ix)];
                    if ip >= c.npage || ig >= ngn {
                        if ibase != 0 {
                            c.listio(0, nout, 0, &mut b.at(1), &mut nb, &mut nwds);
                            ibase = 0;
                            ip = 0;
                        } else {
                            c.moreio(0, nout, 0, &mut b.at(1), &mut nb, &mut ip);
                            ip = 0;
                        }
                    }
                }
                c.asend(nout, 0);
            }
        }
        self.sig = sig;
        c.math = self.matd;

        //--print cross sections in columns.
        let nmt1 = self.nmt1;
        let mut nmtend = nmt1.min(4);
        let mut ic = 0;
        let mut matp = vec![0i32; nmt1.max(0) as usize + 1];
        for i in 1..=nmt1 as usize {
            matp[i] = self.matd;
            if self.mats[i] != 0 {
                ic += 1;
                matp[i] = self.mats[i];
            }
        }
        let heads = |from: i32, to: i32, mats: &[i32], mts: &[i32; NMTMAX + 1]| -> Vec<String> {
            (from..=to)
                .map(|i| {
                    let i = i as usize;
                    if ic == 0 {
                        format!("mt{}", ffmt::i(mts[i], 3))
                    } else {
                        format!("{}/{}", ffmt::i(mats[i], 4), ffmt::i(mts[i], 3))
                    }
                })
                .collect()
        };
        let sep = if ic == 0 { 7 } else { 4 };
        let h = heads(1, nmtend, &matp, &self.mts);
        c.io.so("\n table of multigroup cross sections\n");
        c.io.so(" group   lower       group     cross section");
        c.io.so(&format!("  no.    energy      flux      {}", join_groups(&h, sep)));
        let dashes: Vec<String> = (0..nmtend).map(|_| "----------".to_string()).collect();
        c.io.so(&format!(" -----   ------      -----     {}", join_groups(&dashes, 2)));
        for ig in 1..=ngn {
            let mut s = format!(
                "{}{}{}",
                ffmt::i(ig, 5),
                ffmt::e1p(self.egn[ig], 12, 4),
                ffmt::e1p(cflx[ig], 12, 4)
            );
            for ia in 1..=nmtend {
                s.push_str(&ffmt::e1p(csig[(ig, ia)], 12, 4));
            }
            c.io.so(&s);
        }
        // 510
        while nmt1 != nmtend {
            let nmtst = nmtend + 1;
            let ndiff = (nmt1 - nmtst + 1).min(6);
            nmtend = nmtst + ndiff - 1;
            // 460
            let h = heads(nmtst, nmtend, &matp, &self.mts);
            c.io.so("\n group cross section");
            c.io.so(&format!("  no.  {}", join_groups(&h, sep)));
            let dashes: Vec<String> = (0..ndiff).map(|_| "----------".to_string()).collect();
            c.io.so(&format!(" ----- {}", join_groups(&dashes, 2)));
            for ig in 1..=ngn {
                let mut nonzero = false;
                let mut s = String::from(ffmt::i(ig, 5));
                for ia in 1..=ndiff {
                    let v = csig[(ig, ia - 1 + nmtst)];
                    if v != 0.0 {
                        nonzero = true;
                    }
                    s.push_str(&ffmt::e1p(v, 12, 4));
                }
                if nonzero {
                    c.io.so(&s);
                }
            }
        }
        // 550
        if nout != 0 {
            c.afend(nout, 0);
        }
        if self.nlump != 0 {
            self.lmt = crate::farr::IV::new(0);
            self.lump = crate::farr::IV::new(0);
        }
    }
}

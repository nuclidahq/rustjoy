//! The BRKOXS file: Bondarenko self-shielding factors.

use super::*;
use crate::fmath::{log10, nint};

const LIMIT: &str = "max size of endf record exceeded";

impl Ccccr {
    /// Write a CCCC-IV BRKOXS interface file.
    pub(super) fn cbrkxs(&mut self, c: &mut Ctx) {
        let nbrks = self.nbrks;

        //--set first pointer
        self.l1 = 1;
        let l1 = self.l1;
        self.next = l1 + 3 * MULT + 1 + 6 + 1;

        //--read user input
        self.ruinbr(c);

        //--create and write brkoxs data sets on scratch tapes
        self.brkdat(c);

        //--file identification
        let nwds = 3 * MULT + 1;
        let m = &mut self.mem;
        m.ta_set(l1, &a8("brkoxs"));
        m.ta_set(l1 + 1, &self.huse[0]);
        m.ta_set(l1 + 2, &self.huse[1]);
        m.ia_set(3 * MULT + l1, self.ivers);
        c.repoz(-nbrks);
        m.write(c, out(nbrks), 1, nwds);

        //--file control
        self.l2 = l1 + 3 * MULT + 1;
        let l2 = self.l2;
        let ngps = m.ia(l2);
        let nisosh = m.ia(l2 + 1);
        let nsigpt = m.ia(l2 + 2);
        let ntempt = m.ia(l2 + 3);
        let nreact = m.ia(l2 + 4);
        let iblk = m.ia(l2 + 5);
        m.write(c, nbrks, l2, 6);

        //--file data
        // (NJOY2016 writes twice the number of names: the record has
        // 2*nisosh words too many at its end)
        let l3 = l2 + 7;
        let nwds = MULT * (MULT * nisosh) + nsigpt + ntempt + ngps + 1 + 4 * nisosh;
        m.write(c, nbrks, l3, nwds);
        let l4 = l3 + nwds;

        //--loop over isotopes
        c.repoz(-NSCRT3);
        for i in 1..=nisosh {
            //--self-shielding factors
            let loc = l3 + MULT * nisosh + nsigpt + ntempt + ngps + 1 + i - 1;
            let jbl = m.ia(loc);
            let jbh = m.ia(loc + nisosh);
            let ntap = m.ia(loc + 2 * nisosh);
            let ntat = m.ia(loc + 3 * nisosh);
            let (nblok, mu) = if iblk == 0 { (1, nreact) } else { (nreact, 1) };
            let nwds = ntap * ntat * (jbh - jbl + 1) * mu;
            for _ in 1..=nblok {
                m.read(c, NSCRT3, l4, nwds);
                m.write(c, nbrks, l4, nwds);
            }

            //--cross sections
            m.read(c, NSCRT3, l4, 6 * ngps);
            m.write(c, nbrks, l4, 6 * ngps);
        }
        self.next = l1;
    }

    /// Read the user input for the BRKOXS file.
    fn ruinbr(&mut self, c: &mut Ctx) {
        //--read sig0 and temperature data
        let v = c.io.input.read(&[Kind::Int; 2]);
        self.nti = geti(&v[0], self.nti);
        self.nzi = geti(&v[1], self.nzi);
        self.nreact = 6;
        for (n, to) in [(self.nti, &mut self.atem), (self.nzi, &mut self.asig)] {
            if n > 0 {
                let v = c.io.input.read(&vec![Kind::Real; n as usize]);
                for (i, v) in (1..).zip(&v) {
                    to[i] = getr(v, to[i]);
                }
            }
        }
    }

    /// Process all BRKOXS data and write it on a scratch tape.
    fn brkdat(&mut self, c: &mut Ctx) {
        let (mut nb, mut nw) = (0, 0);
        let eps = 1.0e-4f64;
        let eps2 = 1.0e-10f64;
        let sstol = 0.00001f64;
        let nin = self.nin;
        let (l1, niso, nreact) = (self.l1, self.niso, self.nreact);
        // the words of the file control record
        let control = l1 + 3 * MULT;

        //--file data
        self.mem.ia_set(control + 1, self.ngps);
        self.mem.ia_set(control + 2, niso);
        self.mem.ia_set(control + 5, nreact);
        let ntl = self.nti.abs();
        let nzl = self.nzi.abs();
        for i in 1..=20 {
            self.isig[i] = 0.0;
        }

        //--assign pointers
        let l9 = self.next;
        let l10 = l9 + MULT * niso;
        let l11 = l10 + self.ngps;
        let l12 = l11 + 1;
        self.l13 = l12 + niso;
        let l13 = self.l13;
        let l14 = l13 + niso;
        let l15 = l14 + niso;
        let l16 = l15 + niso;
        let l17 = l16 + niso * nzl;
        self.next = l17 + niso * ntl;
        let l18 = self.next;

        //--process header for first material
        c.repoz(nin);
        c.tpidio(nin, 0, 0, &mut self.e.all(), &mut nb, &mut nw);
        loop {
            c.contio(nin, 0, 0, &mut self.e.all(), &mut nb, &mut nw);
            if c.mfh != 0 && c.mth != 0 {
                break;
            }
        }
        let nz = c.l2h;
        let ntw = c.n2h;
        c.listio(nin, 0, 0, &mut self.e.all(), &mut nb, &mut nw);
        let ngpn = c.l1h;
        if ngpn != self.mem.ia(control + 1) {
            c.error("brkdat", "incompatible group structures.", " ");
        }
        self.more(c, nin, nb, nw);
        let iqd = 1 + 6 + ntw + nz + ngpn;
        // reorder group bounds, store in a(l10)
        for i in 1..=ngpn + 1 {
            self.mem.a_set(i - 1 + l10, self.e[iqd + 1 - i]);
        }

        //--more pointers
        self.irsize = ((self.maxord + 1) * (ngpn + 1) * 7 + 100).min(2000);
        let mut l20 = l18 + self.irsize + (13 + nzl) * self.ngps;

        //--determine sub blocking for self shielding file
        //--nosize--space available in a(i) for output file
        //--iffile--length of entire self shielding file
        //--nsblk--number of s-s records to be written on scratch tape
        //--lrsize--length of one s-s record
        let nosize = ISIZA4 - l20 + 1;
        let iffile = nreact * ngpn * ntl * nzl;
        self.nsblk = if iffile > nosize { nreact } else { 1 };
        let nsblk = self.nsblk;
        self.lrsize = iffile / nsblk;
        let inv = nreact / nsblk;
        self.mem.ia_set(control + 6, i32::from(nsblk > 1));

        //--begin isotope loop
        let mut imusd = [false; MAXISO];
        let mut ntabt = [0; MAXISO];
        let mut ntabp = [0; MAXISO];
        self.mem.ia_set(control + 3, 0);
        self.mem.ia_set(control + 4, 0);
        let mut jiso = 0;
        c.repoz(-NSCRT3);
        for i in 1..=niso {
            c.repoz(nin);
            c.repoz(-NSCRT2);
            self.jbl = ngpn;
            self.jbh = 0;
            self.mem.clear(l18);
            self.mt2tem[..11].fill(0);
            self.ntfl = 0;
            // find a desired mat on nin file tape
            c.tpidio(nin, 0, 0, &mut self.e.all(), &mut nb, &mut nw);
            let (iin, mut nrec) = loop {
                c.contio(nin, 0, 0, &mut self.e.all(), &mut nb, &mut nw);
                if c.mfh == 0 || c.mth == 0 {
                    // (also the end of the tape: NJOY2016 reads on and stops
                    // there, so its message "all available mats have been
                    // processed" is never written)
                    continue;
                }
                let Some(j) = (1..=niso as usize).find(|&j| c.math == self.imat[j] && !imusd[j]) else {
                    c.tomend(nin, 0, 0, &mut self.e.all());
                    continue;
                };
                let ntw = c.n2h;
                self.matd = self.imat[j];
                self.xspo = self.xspot[j];
                imusd[j] = true;
                self.nzj = 0;
                self.nzt = c.l2h;
                c.listio(nin, 0, 0, &mut self.e.all(), &mut nb, &mut nw);
                let nwl = nint(self.e[5]);
                let nlines = 1 + (nwl + 5) / 6;
                let pages = self.more(c, nin, nb, nw);
                // check which values of sig0 are present
                for k in 1..=self.nzt {
                    let sig = self.e[6 + ntw + k];
                    if self.nzi < 0
                        || (1..=nzl).any(|l| (self.asig[l] - sig).abs() <= eps * self.asig[l])
                    {
                        self.nzj += 1;
                        self.isig[self.nzj] = f64::from(k);
                        self.csig[self.nzj] = sig;
                    }
                }
                break (j, if nin > 0 { nlines + 1 } else { 2 + pages });
            };
            let nscrt1 = self.nscrt1;
            c.repoz(nscrt1);
            c.nsh = 1;
            // copy desired temperatures to nscrt1
            nrec = -nrec;
            c.skiprz(nin, nrec);
            self.ntj = 0;
            let mut itzro = false;
            'temperatures: for _ in 1..=ntl {
                loop {
                    c.contio(nin, 0, 0, &mut self.e.all(), &mut nb, &mut nw);
                    if c.math != self.matd {
                        break 'temperatures;
                    }
                    self.list(c, nin, ("brkdat", LIMIT));
                    let t = c.c1h;
                    let wanted =
                        self.nti < 0 || (1..=ntl).any(|l| (self.atem[l] - t).abs() <= eps * t);
                    if !itzro {
                        // the first temperature is always copied
                        self.tzro = t;
                        itzro = true;
                        c.tofend(nin, 0, 0, &mut self.e.all());
                        c.tomend(nin, nscrt1, 0, &mut self.e.all());
                    } else if wanted {
                        c.tofend(nin, 0, 0, &mut self.e.all());
                        c.tomend(nin, nscrt1, 0, &mut self.e.all());
                    } else {
                        c.tomend(nin, 0, 0, &mut self.e.all());
                    }
                    if wanted {
                        self.ntj += 1;
                        self.ctem[self.ntj] = t;
                        break;
                    }
                }
            }
            c.atend(nscrt1, 0);
            if self.ntj <= 0 {
                let s = format!("no temperatures for mat={}", ffmt::i(self.matd, 4));
                c.mess("brkdat", &s, " ");
                continue;
            }
            jiso += 1;
            self.mem.ta_set((l9 - 1) / MULT + jiso, &self.hisonm[iin]);
            self.mem.ia_set(control + 2, jiso);
            let (ntj, nzj) = (self.ntj, self.nzj);
            let l19 = l18 + self.irsize;
            l20 = l19 + (13 + nzj) * ngpn;
            self.next = l20;
            for nsb in 1..=nsblk {
                self.nsb = nsb;
                c.repoz(nscrt1);
                loop {
                    c.contio(nscrt1, 0, 0, &mut self.e.all(), &mut nb, &mut nw);
                    if c.math == -1 {
                        break;
                    }
                    if c.mfh == 0 || c.mth == 0 {
                        continue;
                    }
                    //--process cross sections (mf=3)
                    if c.mfh == 3 {
                        self.xsproc(c, l19, l20);
                    }
                    //--process scattering matrix (mf=6)
                    if c.mfh == 6 {
                        self.mxproc(c, l18 - 1, l20);
                    }
                    c.tosend(nscrt1, 0, 0, &mut self.e.all());
                }

                //--calculate transport self-shielding factors
                if nsblk == 1 || nsb == 4 {
                    for j in 1..=ngpn {
                        let sig = self.mem.a(l19 - 1 + 3 * ngpn + j);
                        let at = l20 - 1 + (3 / nsb) * ngpn * nzj * ntj + (j - 1) * nzj * ntj;
                        for k in at + 1..=at + nzj * ntj {
                            let f = if f64::from(sig) >= eps2 { self.mem.a(k) / sig } else { 1.0 };
                            self.mem.a4_set(k, f);
                        }
                    }
                }

                //--check whether transport cross section properly calculated
                if self.ntfl != 1 {
                    let mtc: i32 = self.mt2tem[1..=10].iter().sum();
                    if mtc != ntj {
                        c.mess("brkdat", "need elastic matrices at higher temperatures", " ");
                    }
                }
                // write data to scratch tape
                if nsb == 1 {
                    self.mem.write(c, NSCRT2, l19 + 7 * ngpn, 6 * ngpn);
                }
                let mut noloc = l20 - 1;
                for _ in 1..=inv {
                    for j in 1..=ngpn {
                        for k in 1..=ntj {
                            for l in 1..=nzj {
                                noloc += 1;
                                let mut f = self.mem.a(noloc);
                                if f64::from(f.abs()) < eps2 {
                                    f = 1.0;
                                }
                                let test = 1.0f64 / 100.0;
                                if f64::from(f) < test {
                                    f = test as f32;
                                }
                                self.mem.a4_set(noloc, f);
                                if f64::from((f - 1.0).abs()) >= sstol {
                                    self.jbh = self.jbh.max(j);
                                    self.jbl = self.jbl.min(j);
                                    // (these flags are never set back to
                                    // zero, not for the next isotope either)
                                    self.ntat[k] = 1.0;
                                    self.ntap[l] = 1.0;
                                }
                            }
                        }
                    }
                }
                self.mem.ia_set(l12 - 1 + i, self.jbl);
                self.mem.ia_set(l13 - 1 + i, self.jbh);
                // write f-factors to nscrt2
                self.mem.write(c, NSCRT2, l20, self.lrsize);
            }

            //--calculate isotope flags
            let k = i as usize;
            for j in 1..=ntj {
                if self.ntat[j] != 0.0 {
                    ntabt[k] += 1;
                    self.mem.a_set(l17 + (i - 1) * ntl + ntabt[k] - 1, self.ctem[j]);
                }
            }
            for j in 1..=nzj {
                if self.ntap[j] != 0.0 {
                    ntabp[k] += 1;
                    self.mem.a_set(l16 + (i - 1) * nzl + ntabp[k] - 1, self.csig[j]);
                }
            }
            self.mem.ia_set(l14 + i - 1, ntabp[k]);
            self.mem.ia_set(l15 + i - 1, ntabt[k]);

            //--thin data and write on scratch tape
            self.thnwrt(c, l18 - 1);
        }

        //--rearrange and thin file data

        //--build file data record
        for i in 0..ngpn + 1 {
            self.mem.copy(l20 + i, l10 + i);
            self.mem.a_set(l10 + i, 0.0);
        }
        for i in 1..=4 * niso {
            let ndex = ngpn + i;
            self.mem.copy(l20 + ndex, l10 + ndex);
            self.mem.ia_set(l10 + ndex, 0);
        }
        // thin x and tb, and store in l10
        let mut ndex = l10 - 1;
        let mut nsigpt = 0;
        for i in 1..=jiso {
            for jz in 1..=self.mem.ia(l20 - 1 + ngpn + 1 + 2 * niso + i) {
                ndex += 1;
                let mdex = l16 + (i - 1) * nzl + jz - 1;
                self.mem.a_set(ndex, log10(f64::from(self.mem.a(mdex))));
                let test = 1.0f64 / 100000.0;
                if f64::from(self.mem.a(ndex).abs()) < test {
                    self.mem.a_set(ndex, 0.0);
                }
                self.mem.a_set(mdex, 0.0);
                nsigpt += 1;
                self.mem.ia_set(control + 3, nsigpt);
            }
        }
        let mut ntempt = 0;
        for i in 1..=jiso {
            for jt in 1..=self.mem.ia(l20 - 1 + ngpn + 1 + 3 * niso + i) {
                ndex += 1;
                let mdex = l17 + (i - 1) * ntl + jt - 1;
                self.mem.a4_set(ndex, self.mem.a(mdex) - 273.16f32);
                ntempt += 1;
                self.mem.ia_set(control + 4, ntempt);
                self.mem.a_set(mdex, 0.0);
            }
        }
        // move up remaining file data
        for i in 1..=ngpn + 1 {
            self.mem.copy(ndex + i, l20 + i - 1);
            self.mem.a_set(l20 + i - 1, 0.0);
        }
        ndex += ngpn + 1;
        for i in 0..4 {
            let k = i * jiso;
            let l = ngpn + i * niso;
            for j in 1..=jiso {
                self.mem.copy(j + k + ndex, j + l + l20);
                self.mem.ia_set(j + l + l20, 0);
            }
        }
    }

    /// The `moreio` calls after a `listio` in `brkdat`; the result is their
    /// number.
    fn more(&mut self, c: &mut Ctx, nin: i32, mut nb: i32, mut nw: i32) -> i32 {
        let mut loc = 1 + nw;
        let mut pages = 0;
        while nb != 0 {
            if loc + 302 > MAXE {
                c.error("brkdat", LIMIT, " ");
            }
            c.moreio(nin, 0, 0, &mut self.e.at(loc), &mut nb, &mut nw);
            pages += 1;
            loc += nw;
        }
        pages
    }

    /// The number of the temperature `temp` in `ctem`.
    fn itemp(&self, temp: f64) -> Option<i32> {
        (1..=self.ntj).find(|&j| (temp - self.ctem[j]).abs() <= 1.0e-6 * temp)
    }

    /// Derive the information needed from a cross section section (MF=3).
    fn xsproc(&mut self, c: &mut Ctx, l19: i32, l20: i32) {
        let eps = 1.0e-6f64;
        let ngps = self.ngps;
        let (nsb, ntj, nzj) = (self.nsb, self.ntj, self.nzj);
        let inv = self.nreact / self.nsblk;
        let nl = c.l1h;
        let nz = c.l2h;
        let lz = 6;
        // the position of the scratch area a(l18)
        let l18 = l19 - self.irsize;

        //--read all records for this reaction
        loop {
            self.list(c, self.nscrt1, ("xsproc", "max endf input record exceeded"));
            let mth = c.mth;
            let temp = c.c1h;
            let abtm = (temp - self.tzro).abs() - 0.01;
            let ig = c.n2h;
            let jg = ngps + 1 - ig;

            //--store flux for this temperature
            if mth == 1 {
                let noloc = l18 - 1 + 13 * ngps + nzj * (ngps - ig) + self.irsize;
                for i in 1..=nzj {
                    let isig2 = (self.isig[i] * self.isig[i]) as i32;
                    self.mem.a_set(i + noloc, self.e[lz + isig2]);
                }
            }

            //--store infinite dilution cross sections in a(l19)
            let first = nsb == 1 && !(abtm > eps * temp);
            // the place of this group in block n
            let at = |n: i32| l19 + n * ngps - ig;
            let sig = self.e[lz + nl * nz + 1];
            let jmt = match mth {
                // total
                1 => {
                    if first {
                        self.mem.a_set(at(1), sig);
                        self.mem.a_set(at(4), self.e[lz + nl * nz + nl]);
                        self.mem.a_set(at(6), self.e[lz + nl * nz + nl]);
                        self.mem.a_set(at(7), self.e[lz + nl]);
                    }
                    1
                }
                // capture
                102 => {
                    if first {
                        self.mem.a_set(at(2), sig);
                    }
                    2
                }
                // fission
                18 => {
                    if first {
                        self.mem.a_set(at(3), sig);
                    }
                    3
                }
                // elastic
                2 => {
                    if first {
                        self.mem.a_set(at(5), sig);
                        // load geometric hard core scattering cross section into xspo
                        self.mem.a_set(at(8), self.xspo);
                    }
                    5
                }
                _ => {
                    // mubar and xi
                    if first && mth == 251 {
                        self.mem.a_set(at(11), sig);
                    }
                    if first && mth == 252 {
                        self.mem.a_set(at(13), sig);
                    }
                    if ig < ngps {
                        continue;
                    }
                    0
                }
            };

            //--calculate and store self-shielding factors
            //--(for transport cross section store sigma total)
            if let Some(itm) = self.itemp(temp) {
                for imt in nsb..nsb + inv {
                    let (idum, sg0) = if imt == jmt {
                        let sg0 = f64::from(self.mem.a(l19 - 1 + (imt - 1) * ngps + jg));
                        (if mth == 1 && nl == 2 { 2 } else { 1 }, sg0)
                    } else if imt == 4 && mth == 1 {
                        (nl, 1.0)
                    } else {
                        continue;
                    };
                    for jz in 1..=nzj {
                        let x = self.e[lz + nl * nz + nl * (self.isig[jz] as i32 - 1) + idum];
                        if x != 0.0 {
                            let locss = l20 - 1
                                + (imt - nsb) * ntj * nzj * ngps
                                + (jg - 1) * nzj * ntj
                                + (itm - 1) * nzj
                                + jz;
                            if sg0 == 0.0 {
                                let s = format!(
                                    "infinite f-factor {}{}{}{}",
                                    ffmt::i(mth, 6),
                                    ffmt::i(jg, 6),
                                    ffmt::i(jz, 6),
                                    ffmt::e1p(temp, 12, 3)
                                );
                                c.mess("xsproc", &s, " ");
                            } else {
                                self.mem.a_add(locss, x / sg0);
                            }
                        }
                    }
                }
            }
            if ig >= ngps {
                return;
            }
        }
    }

    /// Derive the information needed from a matrix section (MF=6). `a` is
    /// the position of the scratch area.
    fn mxproc(&mut self, c: &mut Ctx, a: i32, l20: i32) {
        let eps = 1.0e-6f64;
        let ngps = self.ngps;
        let (nsb, ntj, nzj, irsize) = (self.nsb, self.ntj, self.nzj, self.irsize);
        let nl = c.l1h;
        let nz = c.l2h;
        let lz = 6;

        //--process all records for this reaction
        loop {
            self.list(c, self.nscrt1, ("mxproc", "max endf size exceeded"));
            let mth = c.mth;
            let temp = c.c1h;
            let abtm = (temp - self.tzro).abs() - 0.01;
            let other = abtm > eps * temp;
            let ng2 = c.l1h;
            let ig2lo = c.l2h;
            let ig = c.n2h;
            let jg1 = ngps + 1 - ig;
            let jg2 = |j: i32| ngps + 1 - (ig2lo + j - 2);
            if mth > 91 || matches!(mth, 18..=21 | 38) {
                if ig < ngps {
                    continue;
                }
                return;
            }
            let removal = a + irsize + 11 * ngps + jg1;

            //--complete the cross section block
            if !other && nsb <= 1 {
                // elastic xsec and elastic removal
                if mth == 2 {
                    for j in 2..=ng2 {
                        let x = self.e[lz + 1 + nl * nz * (j - 1)];
                        self.mem.a_add(a + irsize + 9 * ngps + jg1, x);
                        if jg2(j) != jg1 {
                            self.mem.a_add(removal, x);
                        }
                    }
                }
                // inelastic scattering cross section
                // i. e., everything but elastic and n2n including multiplicity
                if !matches!(mth, 2 | 16 | 6..=9 | 46..=49) {
                    for j in 2..=ng2 {
                        self.mem.a_add(a + irsize + 8 * ngps + jg1, self.e[lz + 1 + nl * nz * (j - 1)]);
                    }
                }
                // transport xsec (total-p1 scattering)
                if nl >= 2 {
                    for j in 2..=ng2 {
                        self.mem.a_add(a + irsize + 3 * ngps + jg1, -self.e[lz + 1 + nl * nz * (j - 1) + 1]);
                    }
                }
            }

            //--transport shielding factor
            let inc = if self.nsblk > 1 { 1 } else { 4 };
            if nl >= 2 && inc + nsb == 5 {
                let block = l20 - 1 + (inc - 1) * ngps * nzj * ntj + (jg1 - 1) * nzj * ntj;
                if !other && !(nz > 1 && mth == 2) {
                    // finite dilution for non-self-shielded reactions
                    if mth == 2 {
                        self.ntfl = 1;
                    }
                    for j in 1..=nzj {
                        for k in 2..=ng2 {
                            let x = self.e[lz + nl * nz * (k - 1) + 2];
                            for l in 0..ntj {
                                self.mem.a_add(block + nzj * l + j, -x);
                            }
                        }
                    }
                } else if mth == 2 && self.ntfl != 1 && nz != 1 {
                    // finite dilution for elastic scattering
                    if let Some(itemp) = self.itemp(temp) {
                        self.mt2tem[itemp as usize] = 1;
                        for j in 1..=nzj {
                            let locsg = lz - nl * nz + nl * (self.isig[j] as i32 - 1) + 2;
                            for k in 2..=ng2 {
                                self.mem.a_add(block + (itemp - 1) * nzj + j, -self.e[nl * nz * k + locsg]);
                            }
                        }
                    }
                }
            }

            //--elastic removal shielding factor
            let inc = if self.nsblk > 1 { 1 } else { 6 };
            if mth == 2 && inc + nsb == 7 {
                if let Some(itemp) = self.itemp(temp) {
                    let block = l20 - 1 + (inc - 1) * ngps * nzj * ntj + (jg1 - 1) * nzj * ntj;
                    for j in 1..=nzj {
                        for k in 2..=ng2 {
                            if jg2(k) != jg1 {
                                let x = self.e[lz + nl * nz * (k - 1) + (self.isig[j] as i32 - 1) * nl + 1];
                                let sig = f64::from(self.mem.a(removal));
                                self.mem.a_add(block + (itemp - 1) * nzj + j, x / sig);
                            }
                        }
                    }
                }
            }
            if ig >= ngps {
                return;
            }
        }
    }

    /// Thin the data and write it on nscrt3 in the right order. `a` is the
    /// position of the scratch area.
    fn thnwrt(&mut self, c: &mut Ctx, a: i32) {
        let (ngps, ntj, nzj) = (self.ngps, self.ntj, self.nzj);

        //--read self-shielding factors
        c.repoz(-NSCRT2);
        let nrnge = 6 * ngps;
        self.mem.read(c, NSCRT2, a + 1, nrnge);
        for i in 1..=self.nsblk {
            self.mem.read(c, NSCRT2, a + nrnge + ngps * ntj * nzj * (i - 1) + 1, self.lrsize);

            //--thin data (to (jbh-jbl+1)*ntap*ntat)
            let mut ndex = a + nrnge;
            for ir in 1..=self.nreact / self.nsblk {
                for jg in self.jbl.max(1)..=self.jbh.min(ngps) {
                    for jt in 1..=ntj {
                        if self.ntat[jt] == 0.0 {
                            continue;
                        }
                        for jz in 1..=nzj {
                            if self.ntap[jz] == 0.0 {
                                continue;
                            }
                            let mdex = a
                                + (ir - 1) * ngps * ntj * nzj
                                + (jg - 1) * ntj * nzj
                                + (jt - 1) * nzj
                                + jz
                                + nrnge;
                            ndex += 1;
                            //--set s-s factors equal to 1.0
                            //--if reaction is not present
                            if self.mem.a(mdex) == 0.0 {
                                self.mem.a_set(mdex, 1.0);
                            }
                            self.mem.copy(ndex, mdex);
                        }
                    }
                }
            }
            //--write on nscrt3
            self.mem.write(c, NSCRT3, a + nrnge + 1, ndex - a - nrnge);
        }

        //--write cross sections to nscrt3
        self.mem.write(c, NSCRT3, a + 1, nrnge);
    }

    /// Print the BRKOXS file.
    pub(super) fn pbrkxs(&mut self, c: &mut Ctx, n4: i32) {
        c.repoz(-n4);
        let check = |c: &mut Ctx, nwds: i32| {
            if nwds >= ISIZA4 {
                c.error("pbrkxs", "input record too large.", " ");
            }
        };

        //--file identification
        let nwds = 1 + 3 * MULT;
        let m = &mut self.mem;
        m.read(c, n4, 1, nwds);
        c.io.so_latin1(&format!(
            "1\n ***file {} -- version{} -- unit{}***\n **user identification**{}   {}",
            a6(&m.ta(1)),
            ffmt::i(m.ia(nwds), 3),
            ffmt::i(n4, 3),
            a6(&m.ta(2)),
            a6(&m.ta(3))
        ));

        //--file control
        m.read(c, n4, 1, 6);
        let ngroup = m.ia(1);
        let nisosh = m.ia(2);
        let nsigpt = m.ia(3);
        let ntempt = m.ia(4);
        let nreact = m.ia(5);
        let iblk = m.ia(6);
        let i12 = |i: i32| ffmt::i(m.ia(i), 12);
        c.io.so(&format!(
            "\n file control parameters\
             \n\
             \n  ngroup    number of energy groups in set         {}\
             \n  nisosh    number of isotopes with self-\
             \n              shielding factors                    {}\
             \n  nsigpt    total number of values of variable x\
             \n              which are given.  nsigpt is equal to\
             \n              the sum from 1 to nisosh of ntabp(i) {}\
             \n  ntempt    total number of values of variable tb\
             \n              which are given.  ntempt is equal to\
             \n            the sum from 1 to nisosh of ntabt(i)   {}\
             \n  nreact    number of reactions                    {}\
             \n  iblk      blocking option                        {}",
            i12(1),
            i12(2),
            i12(3),
            i12(4),
            i12(5),
            i12(6)
        ));

        //--file data
        let nwds = MULT * nisosh + nsigpt + ntempt + ngroup + 1 + 4 * nisosh;
        check(c, nwds);
        m.read(c, n4, 1, nwds);
        c.io.so("\n    isotope    name");
        for i in 1..=nisosh {
            c.io.so_latin1(&format!("     {}       {}", ffmt::i(i, 3), a6(&m.ta(i))));
        }
        if nisosh <= 0 {
            c.io.so("");
        }
        let mut next = nisosh * MULT + 1;
        let mut nex1 = (MULT + 2) * nisosh + nsigpt + ntempt + ngroup + 1;
        for head in [
            "\n ln(sigp0)/ln(10) values for all isotopes\
             \n     isotope      1st value      2nd value          . . .",
            "\n temperatures (deg c) for all isotopes\
             \n\
             \n isotope      1st value      2nd value          . . .",
        ] {
            c.io.so(head);
            for i in 1..=nisosh {
                nex1 += 1;
                let n = m.ia(nex1);
                let v = reals((next..next + n.min(8)).map(|j| m.a(j)), 15, 5);
                c.io.so(&format!("       {}{v}", ffmt::i(i, 3)));
                if n > 8 {
                    // the format starts again with the integer
                    fatal_runtime(
                        "Fortran runtime error: Expected INTEGER for item 10 in formatted transfer, got REAL",
                    );
                }
                next += n;
            }
        }
        c.io.so("\n maximum energy bound\n   group j");
        for i in 1..=ngroup {
            c.io.so(&format!("{}{}", ffmt::i(i, 10), ffmt::e1p(f64::from(m.a(next + i - 1)), 13, 5)));
        }
        next += ngroup;
        c.io.so(&format!(
            "\n minimum energy bound of set\n\n           {}",
            ffmt::e1p(f64::from(m.a(next)), 12, 5)
        ));
        c.io.so(
            "\n f-factor start and stop groups\
             \n and number of sig0 and temperature values\
             \n\
             \n isotope           jbfh           jbfl          ntabf          ntabt",
        );
        for i in 1..=nisosh {
            let v: String = (0..4).map(|k| ffmt::i(m.ia(next + i + k * nisosh), 15)).collect();
            c.io.so(&format!(" {}{v}", ffmt::i(i, 7)));
        }
        if nisosh <= 0 {
            c.io.so("");
        }
        let nex1 = nisosh * MULT + nsigpt + ntempt + ngroup + 2;
        let nex2 = nex1 + nisosh;
        let nex3 = nex2 + nisosh;
        let nex4 = nex3 + nisosh;

        //--self-shielding factors
        let jssf = nex4 + nisosh;
        for i in 1..=nisosh {
            let nbint = self.mem.ia(nex3 - 1 + i);
            let nbtem = self.mem.ia(nex4 - 1 + i);
            let ndiff = self.mem.ia(nex2 - 1 + i) - self.mem.ia(nex1 - 1 + i) + 1;
            let npro = nbint * nbtem * ndiff;
            let nwds = nreact * npro;
            if nwds > 0 {
                // (for a file with one record for each reaction, iblk=1,
                // NJOY2016 stops here: it reads the first record as if it
                // had all the reactions)
                check(c, nwds);
                self.mem.read(c, n4, jssf, nwds);
                for (k, name) in (0..).zip(["total", "capture", "fission", "transport", "elastic", "removal"]) {
                    if iblk != 0 && k > 0 {
                        self.mem.read(c, n4, jssf + k * npro, nwds);
                    }
                    c.io.so(&format!("\n {name} self-shielding factors          isotope{}", ffmt::i(i, 3)));
                    self.wot(c, jssf + k * npro, nbint, nbtem, ndiff, "sigo  ", "temp  ", "index ");
                }
            }

            //--cross sections
            let nwds = 6 * ngroup;
            check(c, nwds);
            self.mem.read(c, n4, jssf, nwds);
            c.io.so("\n group         xspo         xsin          xse         xsmu         xsed         xsxi");
            for n in 1..=ngroup {
                let row = reals((0..6).map(|j| self.mem.a(jssf - 1 + n + j * ngroup)), 13, 6);
                c.io.so(&format!(" {}{row}", ffmt::i(n, 5)));
            }
        }
    }
}

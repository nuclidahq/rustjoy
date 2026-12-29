//! The ISOTXS file: cross sections and scattering matrices for each isotope.

use super::*;
use crate::fmath::nint;
use crate::util::{a10, sigfig};

const HTOTAL: &str = " total";
const HELAS: &str = "elastc";
const HINEL: &str = "inelas";
const HN2N: &str = "   n2n";

/// True for a fission reaction.
fn fission(mt: i32) -> bool {
    matches!(mt, 18..=21 | 38)
}

impl Ccccr {
    /// Write the CCCC-IV ISOTXS interface file.
    pub(super) fn cisotx(&mut self, c: &mut Ctx) {
        let n4 = self.nisot;

        //--read user input
        self.ruinis(c);

        //--create and write isotxs data sets on scratch tape
        self.isxdat(c);

        //--file identification
        let nwds = 3 * MULT + 1;
        let l1 = self.l1;
        let l1h = (l1 - 1) / MULT + 1;
        self.mem.ta_set(l1h, &a8("isotxs"));
        self.mem.ta_set(l1h + 1, &self.huse[0]);
        self.mem.ta_set(l1h + 2, &self.huse[1]);
        self.mem.ia_set(3 * MULT + l1, self.ivers);
        c.repoz(-n4);
        self.mem.write_parts(c, out(n4), &[(MULT * (l1h - 1) + 1, 3 * MULT), (l1 + 3 * MULT, 1)]);

        //--file control
        self.l2 = l1 + nwds;
        let l2 = self.l2;
        self.mem.write(c, n4, l2, 8);
        let ngroup = self.mem.ia(l2);
        self.niso = self.mem.ia(l2 + 1);
        let ichist = self.mem.ia(l2 + 5);
        self.nscmax = self.mem.ia(l2 + 6);
        let nsblok = self.mem.ia(l2 + 7);
        let nscmax = self.nscmax;

        //--file data
        let l13h = (self.l13 - 1) / MULT;
        let nwh = 12 + self.niso;
        let l13r = self.l13 - 1 + nwh * MULT;
        let nwr = ngroup * (2 + ichist * (2 / (ichist + 1))) + 1;
        let l13i = l13r + nwr;
        self.mem.write_parts(
            c,
            n4,
            &[(MULT * l13h + 1, MULT * nwh), (l13r + 1, nwr), (l13i + 1, self.niso)],
        );

        //--set chi data
        // no set chi data provided

        //--loop over isotopes
        c.repoz(-NSCRT3);
        c.repoz(-NSCRT2);
        let jlord = l1;
        let jband = jlord + 2 * nscmax;
        let jtemp = jband + nscmax * ngroup;
        for _ in 1..=self.niso {
            //--isotope control and group independent data
            let nwds = MULT * 3 + 6 + 11 + 2 * nscmax + 2 * ngroup * nscmax;
            // (the last list can have a length of less than 0)
            let n = nwds.max(MULT * 3 + 6);
            self.mem.read(c, NSCRT3, l1, n);
            self.mem.write(c, n4, l1, n);
            let lnext = l1 + 3 * MULT;
            let ichi = self.mem.ia(lnext + 7);
            let flag = |k: i32| self.mem.ia(lnext + k);
            // ifis; ialf, inp, in2n, ind, int, ltot, ltrn and istrpd
            let nsig = 1 + (9..=16).map(flag).sum::<i32>() + 2 * flag(8) + ichi * (2 / (ichi + 1));
            // (stow)
            for n in 0..2 * nscmax {
                self.mem.copy(jlord + n, lnext + 17 + n);
            }
            for n in 0..nscmax * ngroup {
                self.mem.copy(jband + n, lnext + 17 + 2 * nscmax + n);
            }

            //--principal cross sections
            let nwr = nsig * ngroup;
            self.mem.read(c, NSCRT2, jtemp, nwr);
            self.mem.write(c, n4, jtemp, nwr);

            //--isotope chi data
            if ichi > 1 {
                let nwds = ngroup * ichi + ngroup;
                self.mem.read(c, NSCRT2, jtemp, nwds);
                self.mem.write(c, n4, jtemp, nwds);
            }

            //--scattering data
            // (the Fortran divides the (n,2n) matrix by two for version III
            // of the format only, with a constant in the code)
            let inc = (ngroup - 1) / nsblok + 1;
            for n in 1..=nscmax {
                let lordn = self.mem.ia(jlord + nscmax + n - 1);
                if lordn == 0 {
                    continue;
                }
                let lord = if self.ifopt == 2 { 1 } else { self.maxord + 1 };
                let k = jlord - 1 + 2 * nscmax + (n - 1) * ngroup;
                for ji in 1..=nsblok {
                    let (jl, ju) = ((ji - 1) * inc + 1, ji * inc);
                    let nwds = lord * (jl..=ju).map(|jj| self.mem.ia(k + jj)).sum::<i32>();
                    if nwds <= 0 {
                        continue;
                    }
                    self.mem.read(c, NSCRT2, jtemp, nwds);
                    let mut ndex = jtemp - 1;
                    let mut mdex = jtemp - 1;
                    for j in jl..=ju {
                        let ibw = self.mem.ia(k + j);
                        if ibw != 0 {
                            for i in 1..=lordn * ibw {
                                self.mem.copy(ndex + i, mdex + i);
                            }
                            // (the Fortran is one band too far here if lordn
                            // is not positive, which cannot be)
                            ndex += lordn * ibw;
                        }
                        mdex += ibw * lord;
                    }
                    let nwds = ndex - jtemp + 1;
                    if nwds > 0 {
                        self.mem.write(c, n4, jtemp, nwds);
                    }
                }
            }
        }
        self.next = self.isopec;
    }

    /// Read the user input for the ISOTXS file.
    fn ruinis(&mut self, c: &mut Ctx) {
        //--isotope independent data
        let v = c.io.input.read(&[Kind::Int; 4]);
        self.nsblk = geti(&v[0], self.nsblk);
        let maxup = geti(&v[1], 0);
        let maxdn = geti(&v[2], 0);
        self.ichix = geti(&v[3], self.ichix);
        self.nscmax = 4 + 4 * self.maxord * (self.ifopt - 1);
        let ngps = self.ngps;
        let nwds = if 2 * (ngps / 2) != ngps { ngps + 1 } else { ngps };
        self.isopec = self.next;
        self.next = self.isopec + nwds;
        if self.ichix > 0 {
            let v = c.io.input.read(&vec![Kind::Real4; ngps.max(0) as usize]);
            for (i, v) in (self.isopec..).zip(&v) {
                if v.is_some() {
                    self.mem.a_set(i, getr(v, 0.0));
                }
            }
        }
        self.l1 = self.next;
        self.next = self.l1 + 3 * MULT + 8 + MULT;
        self.l13 = self.next;
        self.next = self.l13 + 12 * MULT;
        let ndex = self.l1 + 3 * MULT;
        let control = [ngps, self.niso, maxup, maxdn, self.maxord, 0, self.nscmax, self.nsblk];
        for (i, v) in (ndex + 1..).zip(control) {
            self.mem.ia_set(i, v);
        }
        let j = (self.l13 - 1) / MULT;
        for (i, h) in (j + 1..).zip(&self.hsetid) {
            self.mem.ta_set(i, h);
        }

        //--isotope dependent data
        for i in 1..=self.niso.max(0) as usize {
            let r = Kind::Real;
            let v = c.io.input.read(&[Kind::Int, r, r, r, r, r, r]);
            self.kbr[i] = geti(&v[0], self.kbr[i]);
            for (v, to) in v[1..].iter().zip([
                &mut self.amass,
                &mut self.efiss,
                &mut self.ecapt,
                &mut self.temp,
                &mut self.sigpot,
                &mut self.adens,
            ]) {
                to[i] = getr(v, to[i]);
            }
        }
    }

    /// Process all ISOTXS data and write it on scratch tapes.
    fn isxdat(&mut self, c: &mut Ctx) {
        let (mut nb, mut nw) = (0, 0);
        let nin = self.nin;
        let (l1, niso) = (self.l1, self.niso);
        let mut take = |n: i32| {
            let l = self.next;
            self.next += n;
            l
        };

        //--assign storage
        let l14 = take(MULT * niso);
        let l16 = take(self.ngps);
        let l17 = take(self.ngps);
        let l18 = take(1);
        let l19 = take(if ((l18 + niso + 1) / MULT) * MULT == l18 + niso { niso } else { niso + 1 });
        let l20 = take(3 * MULT + 17);
        let l21 = take(2 * self.nscmax * (1 + self.ngps));
        let l21a = take(self.ngps);
        let l22 = take(0);

        //--read header for first material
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
        self.ngps = c.l1h;
        let ngps = self.ngps;
        if ngps != self.mem.ia(l1 + 1 + 3 * MULT) {
            c.error("isxdat", "incompatible group structures.", " ");
        }
        // (no check of the size of e here)
        let mut loc = 1 + nw;
        while nb != 0 {
            c.moreio(nin, 0, 0, &mut self.e.at(loc), &mut nb, &mut nw);
            loc += nw;
        }
        let iqd = 1 + 6 + ntw + nz + ngps;
        // rearrange group bounds, store at l17
        for i in 1..=ngps + 1 {
            self.mem.a_set(i - 1 + l17, self.e[iqd + 1 - i]);
        }

        //--begin isotope loop
        let mut jiso = 0;
        let mut loca = 0;
        self.mem.ia_set(l19, 0);
        let mut imusd = [false; MAXISO];
        c.repoz(nin);
        c.repoz(-NSCRT2);
        c.repoz(-NSCRT3);
        let mut all = true;
        'isotopes: for i in 1..=niso {
            c.tpidio(nin, 0, 0, &mut self.e.all(), &mut nb, &mut nw);
            let iin = loop {
                c.contio(nin, 0, 0, &mut self.e.all(), &mut nb, &mut nw);
                if c.math == -1 {
                    all = false;
                    break 'isotopes;
                }
                if c.math == 0 || c.mfh == 0 || c.mth == 0 {
                    continue;
                }
                if c.mfh <= 1 {
                    c.tosend(nin, 0, 0, &mut self.e.all());
                    continue;
                }
                if let Some(j) = (1..=niso as usize).find(|&j| c.math == self.imat[j] && !imusd[j]) {
                    break j;
                }
                c.tomend(nin, 0, 0, &mut self.e.all());
            };
            jiso += 1;
            imusd[iin] = true;
            self.mem.ta_set((l14 - 1) / MULT + jiso, &self.hisonm[iin]);

            //--copy this material to a scratch tape
            let nsz = c.l2h;
            let nscrt1 = self.nscrt1;
            c.repoz(nscrt1);
            c.nsh = 1;
            c.contio(0, nscrt1, 0, &mut self.e.all(), &mut nb, &mut nw);
            c.tomend(nin, nscrt1, 0, &mut self.e.all());
            c.atend(nscrt1, 0);
            c.repoz(nscrt1);

            //--process principal cross section file
            let ichid = self.prinxs(c, self.isopec - 1, l16 - 1, l22 - 1, l21a - 1, i, nsz);

            //--write isotope independent data
            let jj = (l20 - 1) / MULT + 1;
            self.mem.ta_set(jj, &self.habsid[iin]);
            self.mem.ta_set(jj + 1, &self.hident[iin]);
            self.mem.ta_set(jj + 2, &self.hmat[iin]);
            let l20m = l20 + 3 * MULT - 1;
            for (k, v) in (l20m + 1..).zip([
                self.amass[iin],
                self.efiss[iin],
                self.ecapt[iin],
                self.temp[iin],
                self.sigpot[iin],
                self.adens[iin],
            ]) {
                self.mem.a_set(k, v);
            }
            let f = self.iflags;
            let flags = [self.kbr[iin], ichid, f[4], f[7], f[8], f[9], f[10], f[11], self.ltrn, self.ltot, 0];
            for (k, v) in (l20m + 7..).zip(flags) {
                self.mem.ia_set(k, v);
            }

            //--process scattering matrix file
            let loci = self.isomtx(c, l21, l22, nsz);
            self.mem.ia_set(l1 + 3 * MULT + 8, self.nsblk);
            let nrct = [200, 100, 300, 0];
            let nl = if self.ifopt != 2 { 1 } else { self.maxord + 1 };
            for (k, mt) in (0..).zip(nrct) {
                for l in 0..nl {
                    self.mem.ia_set(l21 + k * nl + l, l + mt);
                }
            }
            let ijz = l21 - 1 + self.nscmax * (2 + ngps);
            for k in 1..=ngps * self.nscmax {
                self.mem.ia_set(ijz + k, 1);
            }
            // calculate loca(i)
            if i != niso {
                loca += loci + 2;
                self.mem.ia_set(l19 + i, loca);
            }

            //--write isotope-dependent data to nscrt3
            let nwi = 11 + 2 * self.nscmax + 2 * ngps * self.nscmax;
            self.mem.write(c, NSCRT3, l20, MULT * 3 + 6 + nwi.max(0));
        }
        if !all {
            c.io.so("\n input tape does not contain all specified isotopes.");
        }
        self.mem.ia_set(l1 + 3 * MULT + 2, jiso);

        //--thin out the file data (jiso not equal to niso)
        // (each name has two words, but the data move by one word only: the
        // file data are wrong if an isotope is missing, as in NJOY2016)
        let isol = niso - jiso;
        for i in l16..=l20 {
            self.mem.copy(i - isol, i);
        }
    }

    /// Create the principal cross section file. The arguments are the
    /// positions of `spec`, `b`, `a` (and `ia`) and `cspc` in the container;
    /// the result is `ichid`.
    #[allow(clippy::too_many_arguments)]
    fn prinxs(&mut self, c: &mut Ctx, spec: i32, b: i32, a: i32, cspc: i32, iiso: i32, nsz: i32) -> i32 {
        let (mut nb, mut nw) = (0, 0);
        const NSM: [i32; 15] = [0, 1, 102, 0, 0, 0, 107, 103, 16, 104, 105, 6, 7, 8, 9];
        const NSTX: [i32; 11] = [0, 1, 102, 0, 0, 0, 107, 103, 0, 104, 105];
        const NTN: [i32; 5] = [6, 7, 8, 9, 16];
        let epsn = 1.0e-10f64;
        let zero = 0.0f64;
        let (ngps, ichix) = (self.ngps, self.ichix);
        let nscrt1 = self.nscrt1;

        self.ltot = 1;
        self.ltrn = 1;
        let mut fr = Frame::new(ngps);
        for i in 1..=ngps {
            self.mem.a_set(cspc + i, 0.0);
        }
        let mut mt19 = 0;

        //--write principal cross sections
        let mut nptr = fr.iptr(12) + ngps - 1 + ngps * nsz * (self.maxord + 1);
        let mut mchi = 0;
        if ichix > 1 {
            mchi = nptr + 1;
            nptr += ichix * ngps;
        }
        // clear iflags(i),a(i)
        for i in 1..=nptr {
            self.mem.a_set(a + i, 0.0);
        }
        self.iflags = [0; 16];
        let mut ichid = 0;
        // (NJOY2016 does not set ispec. It has 1 in it after a binary tape,
        // and four blanks after a text tape: then the use of it is a crash.
        // It does not set mchi if ichix is less than 2 either: that has 0)
        let mut ispec = if nscrt1 < 0 { 1 } else { i32::from_le_bytes(*b"    ") };
        // read input data
        let nwd = nsz * (self.maxord + 1) * ngps;
        c.repoz(nscrt1);
        let mut ig = ngps;
        let (mut nl, mut nz) = (0, 0);
        loop {
            if ig >= ngps {
                c.contio(nscrt1, 0, 0, &mut self.e.all(), &mut nb, &mut nw);
                nl = c.l1h;
                nz = c.l2h;
                if c.math == 0 {
                    break;
                }
                if c.mfh == 0 || c.mth == 0 {
                    continue;
                }
                if c.mfh <= 1 {
                    c.tofend(nscrt1, 0, 0, &mut self.e.all());
                    continue;
                }
            }
            self.list(c, nscrt1, ("prinxs", "endf input size exceeded"));
            let ng2 = c.l1h;
            let ig2lo = c.l2h;
            ig = c.n2h;
            let lz = 6;
            let (mfh, mth) = (c.mfh, c.mth);
            // the place of this group in block i
            let here = |fr: &Frame, i: i32| (a + ngps - ig + nwd).wrapping_add(fr.iptr(i));

            if mfh == 3 {
                //--process mf=3 data
                // read average velocities.
                if mth == 259 {
                    if iiso == 1 {
                        // assume reciprocal average velocities.
                        let v = sigfig(100.0 / self.e[lz + nl * nz + 1], 7, 0);
                        self.mem.a_set(b + ngps - ig + 1, v);
                    }
                    continue;
                }
                // check mt numbers and set flags
                if let Some(i) = NSM.iter().position(|&m| m == mth) {
                    self.iflags[i + 1] = 1;
                    let sig = self.e[lz + nl * nz + 1];
                    // check for (n,2n) and sum
                    if NTN.contains(&mth) {
                        self.mem.a_add(here(&fr, 9), sig);
                        self.iflags[9] = 1;
                        continue;
                    }
                    // check for total, capture, (n,p), (n,d), (n,t), (n,alpha)
                    if let Some(i) = NSTX.iter().position(|&m| m == mth) {
                        self.mem.a_set(here(&fr, i as i32 + 1), sig);
                    }
                }
                if mth == 1 {
                    // store parameters for transport cross section
                    self.mem.a_set(here(&fr, 1), self.e[lz + nl * (nz + 1)]);
                    self.mem.a_set(here(&fr, 12), self.e[lz + nl]);
                } else if fission(mth) {
                    // fission cross section
                    if mth == 19 {
                        mt19 = 1;
                    }
                    if mth == 18 {
                        self.iflags[4] = 1;
                        self.iflags[5] = 1;
                        if ichix != 0 {
                            ichid = ichix.abs();
                        }
                        self.iflags[6] = ichid;
                        self.mem.a_set(here(&fr, 4), self.e[lz + nl * nz + 1]);
                    }
                } else if mth == 455 {
                    // delay nu
                    self.mem.a_add(here(&fr, 5), self.e[lz + 2] * self.e[lz + 3]);
                    let flux;
                    if ichid == 1 {
                        ispec = 1;
                        flux = if ichix > 0 { f64::from(self.mem.a(spec + ngps - ig + 1)) } else { self.e[lz + 1] };
                    } else {
                        ispec = nint(f64::from(self.mem.a(spec + ngps - ig + 1)));
                        flux = self.e[lz + 1];
                    }
                    fr.add_d(ispec, flux * self.e[lz + 2] * self.e[lz + 3]);
                }
            }

            //--process mf=6 data
            if mfh == 6 && !fission(mth) {
                // transport cross section
                if nl >= 2 {
                    for j in 2..=ng2 {
                        self.mem.a_add(here(&fr, 1), -self.e[lz + nl * nz * (j - 1) + 2]);
                    }
                }
            } else if mfh == 6 && (mt19 == 1) != (mth == 18) {
                // snutot and chi
                if ig != 0 {
                    for j in 2..=ng2 {
                        let jg2 = ngps + 1 - ig2lo - j + 2;
                        let x = self.e[lz + nl * nz * (j - 1) + 1];
                        if ig2lo > 0 {
                            //-- matrix part
                            self.add(here(&fr, 5), x);
                            let (flux, mptr);
                            if ichid == 1 {
                                ispec = 1;
                                flux = if ichix > 0 {
                                    f64::from(self.mem.a(spec + ngps - ig + 1))
                                } else {
                                    self.e[lz + 1]
                                };
                                mptr = fr.iptr(6) - 1 + jg2 + nwd;
                            } else {
                                ispec = nint(f64::from(self.mem.a(spec + ngps - ig + 1)));
                                // (NJOY2016 has a here, not e)
                                flux = f64::from(self.mem.a(a + lz + 1));
                                mptr = mchi + (jg2 - 1) * ichid + ispec - 1;
                            }
                            self.add(a.wrapping_add(mptr), x * flux);
                            fr.add_c(ispec, x * flux);
                        } else {
                            //--production part
                            for i in 1..=ngps {
                                let sig = x * f64::from(self.mem.a(cspc + i));
                                self.add(here(&fr, 5), sig);
                                let (flux, mptr);
                                if ichid == 1 {
                                    ispec = 1;
                                    flux = if ichix > 0 {
                                        f64::from(self.mem.a(spec + ngps - ig + 1))
                                    } else {
                                        self.e[lz + 1]
                                    };
                                    mptr = fr.iptr(6) - 1 + i + nwd;
                                } else {
                                    // (from the word before spec, and from
                                    // the old number)
                                    let s = self.mem.a(spec + i - 1);
                                    ispec = nint(f64::from(s * ichid as f32)).wrapping_add(ispec).wrapping_sub(1);
                                    flux = self.e[lz + 1];
                                    mptr = (mchi + (i - 1) * ichid - 1).wrapping_add(ispec);
                                }
                                self.add(a.wrapping_add(mptr), sig * flux);
                                fr.add_c(ispec, sig * flux);
                            }
                        }
                    }
                } else {
                    //--spectrum part
                    for j in 1..=ng2 {
                        self.mem.a_set(cspc + ngps - ig2lo - j + 2, self.e[lz + nl * nz * (j - 1) + 1]);
                    }
                }
            }

            //--process mf=5 data
            // complete accumulation of data for snutot and chiso
            if mfh == 5 && mth == 455 {
                for ig2 in 2..=ng2 {
                    let jg = ngps + 1 - ig2lo - ig2 + 2;
                    for is in 1..=ichid {
                        let locch =
                            a + if ichid == 1 { fr.iptr(6) - 1 + jg + nwd } else { mchi + (jg - 1) * ichid + is - 1 };
                        for id in 1..=nl {
                            let x = self.e[id + lz + nl * (ig2 - 1)] * fr.d(is);
                            self.mem.a_add(locch, x);
                            fr.add_c(is, x);
                        }
                    }
                    ispec = ichid + 1;
                }
            }
        }

        //--complete calculations of fission nu and chi
        if self.iflags[4] != 0 {
            for j in 1..=ngps {
                //--fission nu
                let locn = a + fr.iptr(5) - 1 + j + nwd;
                let locd = a + fr.iptr(4) - 1 + j + nwd;
                let nu = if f64::from(self.mem.a(locd)) <= epsn { 0.0 } else { self.mem.a(locn) / self.mem.a(locd) };
                self.mem.a4_set(locn, nu);
                //--fission chi
                for ispec in 1..=ichid {
                    let locn = a + if ichid == 1 { fr.iptr(6) - 1 + j + nwd } else { mchi + (j - 1) * ichid + ispec - 1 };
                    if fr.c(ispec) != zero {
                        self.mem.a_set(locn, f64::from(self.mem.a(locn)) / fr.c(ispec));
                    }
                }
            }
        }

        //--collapse principal cross section file to eliminate reactions
        //--which have zero cross section
        let mut irct = self.ltot + self.ltrn + 1;
        let mut ndex = a + irct * ngps + 1 + nwd;
        let mut mdex = ndex;
        for i in 4..=11 {
            if self.iflags[i] == 1 {
                for j in 0..ngps {
                    self.mem.copy(ndex + j, mdex + j);
                }
                irct += 1;
                ndex += ngps;
            }
            mdex += ngps;
        }

        //--write principal cross sections on scratch file
        self.mem.write(c, NSCRT2, a + nwd + 1, irct * ngps);
        if ichid <= 1 {
            return ichid;
        }

        //--write isotope chi data
        for i in 1..=ngps {
            self.mem.ia_set(a + nptr + i, nint(f64::from(self.mem.a(spec + i))));
        }
        self.mem.write(c, NSCRT2, a + mchi, ngps * (ichid + 1));
        ichid
    }

    /// `a(i)=a(i)+x` with an index that NJOY2016 can make wrong.
    fn add(&mut self, i: i32, x: f64) {
        if !self.mem.has(i) {
            crash("prinxs", "ispec");
        }
        self.mem.a_add(i, x);
    }

    /// Supervise the change of the matrix format to standard 4C. `ia` is
    /// `ia(l21)` and `b` is `a(l22)`; the result is `loci`.
    fn isomtx(&mut self, c: &mut Ctx, l21: i32, l22: i32, nsz: i32) -> i32 {
        let (mut nb, mut nw) = (0, 0);
        let (ngps, maxord, nscmax) = (self.ngps, self.maxord, self.nscmax);
        let nscrt1 = self.nscrt1;
        let ia = l21 - 1;

        //--assign storage
        // nsiza--space available in b(i)
        // irsize--length of one input record
        // nosiza--space available in b(i) for output matrix
        // lrsize--maximum length of output record
        // nrmx--total number of records in matrix
        // nrec--number of output records which fit in nosiza
        // npass--number of tape passes necessary to fill entire matrix
        // for ifopt=2 and nsblk=ngps, nrec and npass are not used
        self.nsiza = ISIZA4 - l22 + 1;
        self.irsize = (6 + (ngps + 1) * (maxord + 1) * nsz).max(6 * ngps);
        if self.irsize > self.nsiza {
            c.error("isomtx", "input record too large.", " ");
        }
        let nosiza = self.nsiza - self.irsize;
        let (mut lrsize, nrmx);
        if self.ifopt != 2 {
            lrsize = ((maxord + 1) * ngps * (ngps + 1)) / 2;
            if nosiza < lrsize {
                self.nsblk = ngps;
            }
            if self.nsblk == 1 {
                nrmx = 1;
            } else {
                lrsize = ngps * (maxord + 1);
                nrmx = ngps;
            }
        } else {
            lrsize = (ngps * (ngps + 1)) / 2;
            if nosiza < lrsize {
                self.nsblk = ngps;
            }
            if self.nsblk == 1 {
                nrmx = maxord + 1;
            } else {
                nrmx = ngps * (maxord + 1);
                lrsize = ngps;
            }
        }
        let nrec = (nosiza / lrsize).min(nrmx);
        if nrec < 1 {
            c.error("isomtx", "output record too large.", " ");
        }
        let npass = (nrmx + nrec - 1) / nrec;

        //--clear ia(i)
        for j in 1..=l22 - l21 {
            self.mem.ia_set(ia + j, 0);
        }

        //--loop over data for inelastic, elastic, (n,2n) and total
        for i in 1..=4 {
            self.lord1 = 0;
            self.ng2z = 0;
            self.jlz = 0;
            // loop through input tape
            'passes: for _ in 1..=npass {
                self.mem.clear(l22);
                c.repoz(nscrt1);
                loop {
                    c.contio(nscrt1, 0, 0, &mut self.e.all(), &mut nb, &mut nw);
                    if c.math == 0 {
                        break;
                    }
                    if c.mfh == 0 || c.mth == 0 {
                        continue;
                    }
                    if c.mfh != 6 {
                        c.tosend(nscrt1, 0, 0, &mut self.e.all());
                        continue;
                    }
                    // check for end of block
                    if self.ng2z >= ngps || self.jlz > maxord {
                        break 'passes;
                    }
                    // check mt number
                    let mth = c.mth;
                    let n2n = matches!(mth, 6..=9 | 16 | 46..=49);
                    match i {
                        // inelastic
                        1 if mth == 2 || n2n || fission(mth) => continue,
                        // elastic
                        2 if mth > 2 => break,
                        // (n,2n)
                        3 if mth > 49 => break,
                        3 if !n2n => continue,
                        // total
                        4 if fission(mth) => continue,
                        _ => {}
                    }
                    self.lord1 = if i == 2 { 1 } else { self.lord1.max(1) };
                    //--rearrange matrix elements
                    self.shuffl(c, l22 - 1);
                }

                //--calculate bandwidths and write matrix elements to nscrt2
                self.wrtmtx(c, ia, l22 - 1, i, nrec);
            }

            //--calculate lord(n)
            if self.ifopt != 2 {
                self.mem.ia_set(ia + 4 + i, self.lord1);
            } else {
                for m in 1..=self.lord1 {
                    self.mem.ia_set(ia + nscmax + (maxord + 1) * (i - 1) + m, 1);
                }
            }
        }

        //--calculate loci
        let (from, n) = if self.nsblk == 1 { (nscmax, nscmax) } else { (2 * nscmax, nscmax * ngps) };
        (1..=n).filter(|m| self.mem.ia(ia + from + m) != 0).count() as i32
    }

    /// Read one entire MT file and transfer the data to `a`.
    fn shuffl(&mut self, c: &mut Ctx, a: i32) {
        let (ngps, maxord, irsize) = (self.ngps, self.maxord, self.irsize);
        let (ng2z, jlz) = (self.ng2z, self.jlz);
        let nl = c.l1h;
        let nz = c.l2h;
        let mut ig = 0;
        while ig < ngps {
            self.list(c, self.nscrt1, ("shuffl", "size of endf input array exceeded"));
            let ng2 = c.l1h;
            let ig2lo = c.l2h;
            ig = c.n2h;
            //--calculate lord1
            if nl > self.lord1 {
                self.lord1 = nl.min(maxord + 1);
            }
            let jg1 = ngps + 1 - ig;
            //--step through the input record
            for il in 1..=nl.min(maxord + 1) {
                for ik in 2..=ng2 {
                    let niloc = 6 + il + nz * nl * (ik - 1);
                    let jg2 = ngps + 1 - (ig2lo + ik - 2);
                    //--calculate noloc, the corresponding
                    //--word in the output matrix
                    let noloc = if self.ifopt == 1 {
                        irsize + (maxord + 1) * (jg2 * (jg2 - 1) - ng2z * (ng2z + 1)) / 2 + (il - 1) * jg2 + jg2 - jg1
                            + 1
                    } else if self.nsblk == 1 {
                        //--ifopt=2     nsblk=1
                        irsize + (jg2 - jg1) + (jg2 * (jg2 - 1)) / 2 + ((il - jlz - 1) * ngps * (ngps + 1)) / 2 + 1
                    } else {
                        //--ifopt=2     nsblk=ngps
                        let inl = jlz + 1;
                        if inl >= il {
                            irsize + 1 + (jg2 - jg1) + (jg2 * (jg2 - 1) - ng2z * (ng2z + 1)) / 2
                        } else {
                            irsize
                                + 1
                                + (jg2 - jg1)
                                + (jg2 * (jg2 - 1)) / 2
                                + ((il - inl) * ngps * (ngps + 1) - ng2z * (ng2z + 1)) / 2
                        }
                    };
                    if noloc > irsize && noloc <= self.nsiza {
                        self.mem.a_add(a + noloc, self.e[niloc]);
                    }
                }
            }
        }
    }

    /// The number of values up to the last one that is not zero, in the `n`
    /// values after `from`.
    fn band(&self, from: i32, n: i32) -> i32 {
        let eps = 1.0e-10f64;
        (1..=n).rev().find(|nrd| f64::from(self.mem.a(from + nrd).abs()) >= eps).unwrap_or(0)
    }

    /// Calculate the bandwidths and write the matrix elements to nscrt2.
    fn wrtmtx(&mut self, c: &mut Ctx, ia: i32, a: i32, i: i32, nrec: i32) {
        let (ngps, maxord, nscmax, nsblk) = (self.ngps, self.maxord, self.nscmax, self.nsblk);
        let nzero = self.irsize;

        if self.ifopt != 2 {
            //--ifopt=1 (calculate only pzero bandwidths)
            let lord = maxord + 1;
            let mut nupp = nzero;
            for nrc in 1..=nrec {
                let (nlow, nrnge);
                if nsblk != 1 {
                    nlow = nupp + 1;
                    if self.ng2z + nrc > nsblk {
                        continue;
                    }
                    nrnge = lord * (self.ng2z + nrc);
                } else {
                    nlow = nzero + 1;
                    nrnge = (ngps * (ngps + 1) * lord) / 2;
                }
                nupp = nlow + nrnge - 1;
                let inc = (ngps - 1) / nsblk + 1;
                for jg in 1..=inc {
                    let jg2 = self.ng2z + (nrc - 1) + jg;
                    let ibw = self.band(a + nlow - 1 + (lord * jg * (jg - 1)) / 2, jg2);
                    self.mem.ia_set(ia + 2 * nscmax + jg2 + (i - 1) * ngps, ibw);
                }

                //--thin and copy matrix records
                let mut ndex = a + nlow - 1;
                let mut mdex = ndex;
                for jg in 1..=inc {
                    let jj = self.ng2z + (nrc - 1) + jg;
                    let ibw = self.mem.ia(ia + 2 * nscmax + (i - 1) * ngps + jj);
                    for jm in 0..if ibw > 0 { lord } else { 0 } {
                        for jk in 1..=ibw {
                            self.mem.copy(ndex + jm * ibw + jk, mdex + jm * jj + jk);
                        }
                    }
                    if ibw > 0 {
                        ndex += lord * ibw;
                    }
                    mdex += jj * lord;
                }
                self.put_block(c, a + nlow, ndex);
            }
            self.ng2z += nrec;
            self.jlz = 0;
        } else if nsblk <= 1 {
            //--ifopt=2, nsblk=1
            for nrc in 1..=nrec {
                let nlow = nzero + 1 + ((nrc - 1) * ngps * (ngps + 1)) / 2;
                let bands = ia + 2 * nscmax + (i - 1) * ngps * (maxord + 1) + (nrc + self.jlz - 1) * ngps;
                for jg2 in 1..=ngps {
                    let ibw = self.band(a + nlow - 1 + (jg2 * (jg2 - 1)) / 2, jg2);
                    self.mem.ia_set(bands + jg2, ibw);
                }

                //--thin and copy matrix records
                let mut ndex = a + nlow - 1;
                let mut mdex = ndex;
                for jj in 1..=ngps {
                    let ibw = self.mem.ia(bands + jj);
                    for jk in 1..=ibw {
                        self.mem.copy(ndex + jk, mdex + jk);
                    }
                    ndex += ibw.max(0);
                    mdex += jj;
                }
                self.put_block(c, a + nlow, ndex);
            }
            self.ng2z = 0;
            self.jlz += nrec;
        } else {
            //--ifopt=2, nsblk=ngps
            let mut inl = 1;
            let mut nupp = nzero;
            for nrc in 1..=nrec * (maxord + 1) {
                let mut jg2 = nrc + self.ng2z - (inl - 1) * ngps;
                if jg2 > ngps {
                    jg2 -= ngps;
                    inl += 1;
                    // do not write beyond the end of the scattering matrix
                    if self.jlz + inl - maxord - 1 > 0 {
                        self.jlz = maxord + 1;
                    }
                    if self.jlz > maxord {
                        return;
                    }
                }
                let nlow = nupp + 1;
                nupp = nlow + jg2 - 1;
                if nupp > self.nsiza {
                    self.jlz += inl - 1;
                    self.ng2z = jg2 - 1;
                    if self.ng2z <= 0 {
                        self.ng2z = ngps;
                    }
                    return;
                }
                // (the first values are in their place: no thinning)
                let ibw = self.band(a + nlow - 1, jg2);
                let bands = ia + 2 * nscmax + (i - 1) * ngps * (maxord + 1) + (self.jlz + inl - 1) * ngps;
                self.mem.ia_set(bands + jg2, ibw);
                self.put_block(c, a + nlow, a + nlow - 1 + ibw);
            }
        }
    }

    /// Write the words `from` to `last` to nscrt2, if there are any.
    fn put_block(&self, c: &mut Ctx, from: i32, last: i32) {
        if last >= from {
            self.mem.write(c, NSCRT2, from, last - from + 1);
        }
    }

    /// Print the ISOTXS file.
    pub(super) fn pisotx(&mut self, c: &mut Ctx, n4: i32) {
        let blank = "      ";
        c.repoz(-n4);
        let check = |c: &mut Ctx, nwds: i32| {
            if nwds >= ISIZA4 {
                c.error("pisotx", "input record too large.", " ");
            }
        };

        //--file identification
        let nwds = 1 + 3 * MULT;
        self.mem.read(c, n4, 1, nwds);
        let m = &mut self.mem;
        c.io.so_latin1(&format!(
            "\n ***file {} -- version{} -- unit{}***\n **user identification**{}   {}",
            a6(&m.ta(1)),
            ffmt::i(m.ia(nwds), 3),
            ffmt::i(n4, 3),
            a6(&m.ta(2)),
            a6(&m.ta(3))
        ));

        //--file control
        m.read(c, n4, 1, 8);
        let ngroup = m.ia(1);
        let niso = m.ia(2);
        let ichist = m.ia(6);
        let nscmax = m.ia(7);
        let nsblok = m.ia(8);
        let i12 = |i: i32| ffmt::i(m.ia(i), 12);
        c.io.so(&format!(
            "\n file control parameters\
             \n\
             \n  ngroup    number of energy groups in set         {}\
             \n  niso      number of isotopes in set              {}\
             \n  maxup     maximum number of upscatter groups     {}\
             \n  maxdn     maximum number of downscatter groups   {}\
             \n  maxord    maximum scattering order               {}\
             \n  ichist    set fission spectrum flag              {}\
             \n              ichist=1       set vector\
             \n                    =ngroup, set matrix\
             \n  nscmax    maximum number of blocks of            {}\
             \n              scattering data\
             \n  nsblok    blocking control for scattering data   {}",
            i12(1),
            i12(2),
            i12(3),
            i12(4),
            i12(5),
            i12(6),
            i12(7),
            i12(8)
        ));

        //--file data
        // (ichist is always 0: CCCCR makes no set chi data)
        let nwds = MULT * (12 + niso) + 1 + ngroup * (2 + ichist * (2 / (ichist + 1))) + niso;
        check(c, nwds);
        m.read(c, n4, 1, nwds);
        let id: String = (1..=12).map(|i| a6(&m.ta(i))).collect();
        c.io.so_latin1(&format!("\n {id}\n\n    isotope    name"));
        for i in 1..=niso {
            c.io.so_latin1(&format!("      {}      {}", ffmt::i(i, 3), a6(&m.ta(12 + i))));
        }
        let mut next = (12 + niso) * MULT + 1;
        c.io.so(
            "\n           neutron velocity         upper energy\
             \n group             (cm/sec)                 (ev)\n\n",
        );
        for j in 1..=ngroup {
            let v = reals([m.a(next - 1 + j), m.a(next - 1 + ngroup + j)].into_iter(), 21, 6);
            c.io.so(&format!(" {}{v}", ffmt::i(j, 5)));
        }
        next += 2 * ngroup;
        c.io.so(&format!("{}{}", " ".repeat(27), ffmt::e1p(f64::from(m.a(next)), 21, 6)));
        next += 1;
        c.io.so("\n number of records to be skipped\n\n     isotope  number");
        for i in 1..=niso {
            c.io.so(&format!("{}{}", ffmt::i(i, 10), ffmt::i(m.ia(next + i - 1), 8)));
        }

        //--isotope control and group independent data
        for i in 1..=niso {
            let m = &mut self.mem;
            let nwds = MULT * 3 + 6 + 11 + 2 * nscmax + 2 * ngroup * nscmax;
            check(c, nwds);
            m.read(c, n4, 1, nwds.max(MULT * 3 + 6));
            let jread = 1 + nwds;
            let l = 3 * MULT + 7;
            let ichi = m.ia(l + 1);
            let ifis = m.ia(l + 2);
            let l1 = 3 * MULT;
            let l2 = l1 + 6;
            let e12 = |j: i32| ffmt::e1p(f64::from(m.a(l1 + j)), 12, 5);
            c.io.so_latin1(&format!(
                "\n isotope{}\
                 \n\
                 \n isotope control parameters\
                 \n\
                 \n  habsid  absolute isotope label                          {}\
                 \n  hident  library identifier                              {}\
                 \n  hmat    isotope identification                          {}\
                 \n  amass   gram atomic weight                        {}\
                 \n  efiss   thermal energy/fission (w*sec/fiss)       {}\
                 \n  ecapt   thermal energy/capture (w*sec/capt)       {}\
                 \n  temp    isotope temperature (deg k)               {}\
                 \n  sigpot  ave. potential scattering (barns/atom)    {}\
                 \n  adens   reference atom density (a/b*cm)           {}\
                 \n  kbr     isotope classification                    {}\
                 \n  ichi    fission spectrum flag (0/1/n=set chi/vector/matrix){}",
                ffmt::i(i, 3),
                a6(&m.ta(1)),
                a6(&m.ta(2)),
                a6(&m.ta(3)),
                e12(1),
                e12(2),
                e12(3),
                e12(4),
                e12(5),
                e12(6),
                ffmt::i(m.ia(l2 + 1), 12),
                ffmt::i(m.ia(l2 + 2), 3)
            ));
            let l1 = l2 + 2;
            let i12 = |j: i32| ffmt::i(m.ia(l1 + j), 12);
            c.io.so(&format!(
                "  ifis    (n,f) x-sec flag (0/1=no/yes)             {}\
                 \n  ialf    (n,a) x-sec flag (0/1=no/yes)             {}\
                 \n  inp     (n,p) x-sec flag (0/1=no/yes)             {}\
                 \n  in2n    (n,2n) x-sec flag (0/1=no/yes)            {}\
                 \n  ind     (n,d) x-sec flag (0/1=no/yes)             {}\
                 \n  int     (n,t) x-sec flag (0/1=no/yes)             {}\
                 \n  ltot    number of total x-sec moments             {}\
                 \n  ltrn    number of transport x-sec moments         {}\
                 \n  istrpd  number of transport x-sec directions{}\n",
                i12(1),
                i12(2),
                i12(3),
                i12(4),
                i12(5),
                i12(6),
                i12(7),
                i12(8),
                ffmt::i(m.ia(l1 + 9), 18)
            ));
            let l1 = l1 + 9;
            c.io.so(" block     type    ident   orders\n");
            for j in 1..=nscmax {
                let id = m.ia(l1 + j);
                let htype = match id {
                    300.. => HN2N,
                    200.. => HINEL,
                    100.. => HELAS,
                    _ => HTOTAL,
                };
                let orders = ffmt::i(m.ia(l1 + nscmax + j), 9);
                c.io.so(&format!(" {}   {htype}{}{orders}", ffmt::i(j, 5), ffmt::i(id, 9)));
            }
            if nscmax <= 0 {
                c.io.so("");
            }
            let j1 = l1 + 2 * nscmax;
            c.io.so("\n scattering bandwidth and in-group scattering position");
            let iblk = (nscmax + 1) / 10 + 1;
            let jblk = nscmax / iblk + 1;
            let mut mblk = 1;
            for _ in 1..=iblk {
                let nblk = (mblk + jblk - 1).min(nscmax);
                let n: String = (mblk..=nblk).map(|j| ffmt::i(j, 5)).collect();
                // (blanks at the end of a line are not written)
                let gap = |n: usize| if mblk > nblk { String::new() } else { " ".repeat(n) };
                c.io.so(&format!("\n group/block{}{n}{n}", gap(3)));
                for n in 1..=ngroup {
                    let row: String = [j1, j1 + ngroup * nscmax]
                        .iter()
                        .flat_map(|j1| (mblk..=nblk).map(move |j| j1 + j * ngroup - ngroup + n))
                        .map(|k| ffmt::i(m.ia(k), 5))
                        .collect();
                    c.io.so(&format!(" {}{}{row}", ffmt::i(n, 5), gap(9)));
                }
                mblk = nblk + 1;
            }

            //--principal cross sections
            let nsig = 1 + (3..=10).map(|k| m.ia(l + k)).sum::<i32>() + 2 * ifis + ichi * (2 / (ichi + 1));
            let nwds = nsig * ngroup;
            let mut htype = vec![" strpl", "stotpl", " sngam"];
            if ifis > 0 {
                htype.extend(["  sfis", "snutot"]);
            }
            if ichi == 1 {
                htype.push(" chiso");
            }
            for (k, h) in (3..).zip([" snalf", "   snp", "  sn2n", "   snd", "   snt"]) {
                if m.ia(l + k) == 1 {
                    htype.push(h);
                }
            }
            check(c, nwds);
            m.read(c, n4, jread, nwds);
            c.io.so("\n principal cross-sections");
            let ntype = nwds / ngroup;
            let iblk = (ntype - 1) / 8 + 1;
            let jblk = ntype / iblk + 1;
            let mut mblk = 1;
            for _ in 1..=iblk {
                let nblk = (mblk + jblk - 1).min(ntype);
                let head: String = (mblk..=nblk)
                    .map(|j| format!("   {:>8}  ", htype.get(j as usize - 1).unwrap_or(&HTOTAL)))
                    .collect();
                c.io.so(&format!("\n group{head}"));
                for n in 1..=ngroup {
                    let row = reals((mblk..=nblk).map(|j| m.a(jread - 1 + n + j * ngroup - ngroup)), 13, 6);
                    c.io.so(&format!(" {}  {row}", ffmt::i(n, 3)));
                }
                mblk = nblk + 1;
            }

            //--isotope chi data
            if ichi > 1 {
                let nwr = ngroup * ichi;
                let nwds = nwr + ngroup;
                check(c, nwds);
                // NJOY2016 reads all the values into the one word with the
                // number of the isotope, and prints what was there before
                let old: Vec<f32> = (0..nwr).map(|k| m.a(jread + k)).collect();
                m.read(c, n4, jread, nwds);
                let last = m.a(jread + nwr - 1);
                for (k, v) in (jread..).zip(old) {
                    m.a4_set(k, v);
                }
                m.a4_set(jread - 1 + i, last);
                c.io.so(" isotope fission spectrum");
                self.wot(c, jread, ichi, ngroup, 1, "in gp ", "out gp", blank);
            }

            //--scattering cross sections
            c.io.so("\n scattering matrices");
            for n in 1..=nscmax {
                let k = n + 3 * MULT + 17;
                let id = self.mem.ia(k);
                let lonow = id - 100 * (id / 100);
                let lordn = self.mem.ia(k + nscmax);
                let hblock = match id / 100 + 1 {
                    1 => HTOTAL,
                    2 => HELAS,
                    3 => HINEL,
                    _ => HN2N,
                };
                if lordn == 0 {
                    c.io.so(&format!("\n no data for {hblock}  p{}", ffmt::i(lonow, 1)));
                    continue;
                }
                if lonow == 0 {
                    c.io.so(&format!("\n matrix ** {hblock} **"));
                } else if lonow > 0 {
                    c.io.so(&format!("\n matrix ** {hblock} ** p{}", ffmt::i(lonow, 1)));
                }
                let rule = |n: i32| "------------".repeat(n.max(0) as usize);
                if lordn == 1 {
                    c.io.so(&format!(
                        "\n  final  initl    xsec vs initl group\
                         \n  group  group     -0          -1          -2          -3\
                         \n  -----  -----  {}",
                        rule(5)
                    ));
                } else if lordn > 1 {
                    // 9 columns on a line
                    let head: Vec<String> =
                        (0..lordn).map(|ii| format!(" order {}", ffmt::i(ii, 1))).collect();
                    let head: Vec<String> = head.chunks(9).map(|h| h.join("    ")).collect();
                    let rules: Vec<String> = (0..(lordn + 8) / 9).map(|k| rule((lordn - 9 * k).min(9))).collect();
                    c.io.so(&format!(
                        "\n  final  initl    xsec vs legendre order\
                         \n  group  group    {}\
                         \n  -----  -----  {}",
                        head.join("\n"),
                        rules.join("\n")
                    ));
                }
                let k = 3 * MULT + 17 + 2 * nscmax + (n - 1) * ngroup;
                let inc = (ngroup - 1) / nsblok + 1;
                for j in 1..=nsblok {
                    let (jl, ju) = ((j - 1) * inc + 1, j * inc);
                    let nwds = lordn * (jl..=ju).map(|jj| self.mem.ia(k + jj)).sum::<i32>();
                    if nwds == 0 {
                        continue;
                    }
                    check(c, nwds);
                    self.mem.read(c, n4, jread, nwds);
                    let mut ndn = jread;
                    for jj in jl..=ju {
                        let np = self.mem.ia(k + jj);
                        if np != 0 {
                            self.pisotx_group(c, ndn, j + jj / jl - 1, np, lordn);
                            ndn += lordn * np;
                        }
                    }
                }
            }
        }
    }

    /// Print the scattering to the final group `jk`: `np` initial groups and
    /// `lordn` orders, from word `ndn`.
    fn pisotx_group(&self, c: &mut Ctx, ndn: i32, jk: i32, np: i32, lordn: i32) {
        let m = &self.mem;
        let mut first = true;
        // one line: the final group (on the first line only), the initial
        // group and the values
        let mut put = |c: &mut Ctx, initial: i32, at: &[i32]| {
            let mut head = ffmt::Text::from("          ");
            if first {
                head = ffmt::Text::of(10, |b| ffmt::i_into(jk, &mut b[3..6]));
            }
            first = false;
            let mut s = String::with_capacity(128);
            s.extend([head, ffmt::i(initial, 3), "  ".into()]);
            for &k in at.iter().take(9) {
                s.extend(["  ".into(), a10(f64::from(m.a(k)))]);
            }
            c.io.so(&s);
            if at.len() > 9 {
                // the format starts again with the integer
                fatal_runtime("Fortran runtime error: Expected INTEGER for item 12 in formatted transfer, got CHARACTER");
            }
        };
        if lordn <= 1 {
            // up to 6 initial groups on a line, without the zeros at its ends
            let lll = ndn - 1;
            let mut ip1 = 1;
            while ip1 <= np {
                if m.a(lll + ip1) == 0.0 {
                    ip1 += 1;
                    continue;
                }
                let mut ip2 = (ip1 + 5).min(np);
                while m.a(lll + ip2) == 0.0 && ip2 != ip1 {
                    ip2 -= 1;
                }
                let at: Vec<i32> = (ip1..=ip2).map(|ii| lll + ii).collect();
                put(c, jk + 1 - ip1, &at);
                ip1 = ip2 + 1;
            }
        } else {
            for ip in 1..=np {
                let lll = ndn - 1 + ip - np;
                let at: Vec<i32> = (1..=lordn).map(|ii| np * ii + lll).collect();
                if at.iter().any(|&k| m.a(k) != 0.0) {
                    put(c, jk + 1 - ip, &at);
                }
            }
        }
    }
}

/// The part of the stack frame of `prinxs` with `iptr(12)`, `dnorm(20)` and
/// `cnorm(20)`, one directly after the other as in the reference build. The
/// Fortran does not check the index of `dnorm` and `cnorm`, which is wrong for
/// some values of `ichix` (see the known limits in README.md); then it changes
/// the other two arrays. (The three 8-byte words at the end are variables that
/// NJOY2016 sets again before it uses them.)
struct Frame([u8; 392]);

impl Frame {
    /// `iptr(i)`: the position in the container where each MT file begins.
    fn new(ngps: i32) -> Frame {
        let mut f = Frame([0; 392]);
        for i in 0..12 {
            f.0[4 * i..4 * i + 4].copy_from_slice(&(i as i32 * ngps + 1).to_le_bytes());
        }
        f
    }
    fn iptr(&self, i: i32) -> i32 {
        let k = 4 * (i - 1) as usize;
        i32::from_le_bytes([self.0[k], self.0[k + 1], self.0[k + 2], self.0[k + 3]])
    }
    /// The 8 bytes of `dnorm(i)`.
    fn at(&mut self, i: i32) -> Option<&mut [u8]> {
        let k = usize::try_from(48 + 8 * (i64::from(i) - 1)).ok()?;
        self.0.get_mut(k..k + 8)
    }
    fn d(&mut self, i: i32) -> f64 {
        let mut b = [0; 8];
        b.copy_from_slice(self.at(i).unwrap_or_else(|| crash("prinxs", "ispec")));
        f64::from_le_bytes(b)
    }
    /// `dnorm(i)=dnorm(i)+x`
    fn add_d(&mut self, i: i32, x: f64) {
        // Below this frame the stack is free, and above it (after the return
        // address) are the frames of the callers: NJOY2016 changes a number
        // there that it does not use again, and continues.
        if self.at(i).is_none() && (x == 0.0 || (-100_000..=-6).contains(&i) || (63..=1000).contains(&i)) {
            return;
        }
        let v = self.d(i) + x;
        if let Some(b) = self.at(i) {
            b.copy_from_slice(&v.to_le_bytes());
        }
    }
    /// `cnorm(i)`
    fn c(&mut self, i: i32) -> f64 {
        self.d(i.saturating_add(20))
    }
    /// `cnorm(i)=cnorm(i)+x`
    fn add_c(&mut self, i: i32, x: f64) {
        self.add_d(i.saturating_add(20), x);
    }
}

/// Stop where NJOY2016 uses memory that is not its own, because the integer
/// `name` has a wrong value or none.
fn crash(from: &str, name: &str) -> ! {
    fatal_runtime(&format!("NJOY2016 crashes here (segmentation fault): {name} in {from} is not valid"))
}

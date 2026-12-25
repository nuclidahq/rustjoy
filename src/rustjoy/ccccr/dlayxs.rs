//! The DLAYXS file: delayed neutron yields and spectra.

use super::*;
use crate::fmath::nint;

/// `ndmax`: the maximum number of delayed neutron groups.
const NDMAX: i32 = 8;

impl Ccccr {
    /// Write a CCCC-III DLAYXS interface file.
    pub(super) fn cdlyxs(&mut self, c: &mut Ctx, idlay: i32, idlayt: i32) {
        //--read delayed neutron data
        let lzero = self.next;
        self.dldata(c, idlayt);
        let (nisod, nfam, ngps) = (self.nisod, self.nfam, self.ngps);
        if nisod != 0 {
            //--file identification
            let m = &mut self.mem;
            let lzeroh = (lzero - 1) / MULT + 1;
            m.ta_set(lzeroh, &a8("dlayxs"));
            m.ta_set(lzeroh + 1, &self.huse[0]);
            m.ta_set(lzeroh + 2, &self.huse[1]);
            m.ia_set(3 * MULT + lzero, self.ivers);
            c.repoz(idlay);
            // (NJOY2016 takes the version number from word lzeroh+6, which
            // is right only if lzero is 1)
            m.write_parts(c, out(idlay), &[(MULT * (lzeroh - 1) + 1, 3 * MULT), (lzeroh + 3 * MULT, 1)]);

            //--file control
            for (i, v) in (lzero..).zip([ngps, nisod, nfam, nfam]) {
                m.ia_set(i, v);
            }
            m.write(c, idlay, lzero, 4);

            //--file data, decay constants, and emission spectra
            // (the data are thinned neither for nisod < niso nor for a
            // material with fewer families, as in NJOY2016)
            let l1 = self.l1;
            let l1h = (l1 - 1) / MULT;
            let l1r = l1 + MULT * nisod - 1;
            let nwr = (ngps + 1) * (nfam + 1);
            let nwds = MULT * nisod + nwr + 2 * nisod;
            m.write_parts(
                c,
                idlay,
                &[(MULT * l1h + 1, MULT * nisod), (l1r + 1, nwr), (l1r + nwr + 1, 2 * nisod)],
            );

            //--delayed neutron precursor yield data by isotope
            let mut l3 = l1 + nwds;
            for n in 1..=nisod {
                let l4 = l1 + nisod * MULT + nfam + ngps * nfam + ngps;
                let nkfam = m.ia(l4 + n);
                let nwds = ngps * nkfam + nkfam;
                m.write_parts(c, idlay, &[(l3, ngps * nkfam), (l3 + ngps * nkfam, nkfam)]);
                l3 += nwds;
            }
        } else {
            //--no delayed neutron data found
            c.mess("cdlyxs", "no delayed neutron data found.", " ");
        }
        self.next = self.l1;
    }

    /// Read the delayed neutron data from the input tape.
    ///
    /// In this routine, "family" means an isotope and time group (there are
    /// typically nisod*ndg families, where ndg is the number of delayed
    /// neutron groups for this isotope).
    fn dldata(&mut self, c: &mut Ctx, nin: i32) {
        let (mut nb, mut nw) = (0, 0);
        let nisoo = self.niso;
        let ngps = self.ngps;

        //--get the number of delayed neutron groups for this nuclide
        //--from groupr's mf5, mt455 head record.
        self.nisod = 0;
        c.repoz(nin);
        c.tpidio(nin, 0, 0, &mut self.e.all(), &mut nb, &mut nw);
        while c.mfh < 5 {
            c.contio(nin, 0, 0, &mut self.e.all(), &mut nb, &mut nw);
        }
        if c.mth > 455 {
            return;
        }
        if c.mth < 455 {
            // only in file 5 of the first material that has one, and with
            // any section after MT455 too, as in NJOY2016
            while c.mfh == 5 && c.mth < 455 {
                c.contio(nin, 0, 0, &mut self.e.all(), &mut nb, &mut nw);
            }
            if c.mfh != 5 {
                return;
            }
        }
        let ndg = nint(self.e[3]);
        if ndg == 0 {
            return;
        }
        if ndg > NDMAX {
            c.mess("dldata", "too many delayed neutron groups", "dlayxs request ignored");
            return;
        }

        //--assign storage
        self.nfam = ndg * nisoo;
        let nfam = self.nfam;
        let mut take = |n: i32| {
            let l = self.next;
            self.next += n;
            l
        };
        take(3 * MULT + MULT + 4);
        let l1 = take(nisoo * MULT);
        let l2 = take(nfam);
        let l3 = take(ngps * nfam);
        let l4 = take(ngps);
        take(1);
        let l6 = take(nisoo);
        let l7 = take(nisoo);
        let l8 = take(ngps * nfam + nfam);
        let l9 = take(0);
        (self.l1, self.l2) = (l1, l2);
        let last = l9 + 5 + 10 * ngps;
        if last > ISIZA4 {
            c.error("dldata", "max4a for container a exceeded", " ");
        }

        //--read through input tape for desired data
        let mut imusd = [false; MAXISO];
        let mut fract = RV::new(NDMAX as usize + SLACK);
        for i in l1..=last {
            self.mem.a_set(i, 0.0);
        }
        c.repoz(nin);
        c.tpidio(nin, 0, 0, &mut self.e.all(), &mut nb, &mut nw);
        let mut ngn = 0;
        let mut hisnm = [0u8; 8];
        let mut found = false;
        loop {
            // the next section: of a new material or of the same one
            if !found {
                c.contio(nin, 0, 0, &mut self.e.all(), &mut nb, &mut nw);
                if c.math == -1 {
                    return;
                }
                if c.mfh == 0 {
                    continue;
                }
                for i in 1..=nisoo as usize {
                    hisnm = self.hisonm[i];
                    if c.math == self.imat[i] && !imusd[i] {
                        imusd[i] = true;
                        found = true;
                        break;
                    }
                }
                if !found {
                    c.tomend(nin, 0, 0, &mut self.e.all());
                    continue;
                }
            } else {
                c.contio(nin, 0, 0, &mut self.e.all(), &mut nb, &mut nw);
                if c.math == 0 {
                    found = false;
                    continue;
                }
                if c.mfh == 0 || c.mth == 0 {
                    continue;
                }
            }
            let nl = c.l1h;
            let nz = c.l2h;
            let ng = c.n2h;
            // its records
            loop {
                self.list(c, nin, ("dldata", "max for endf input data exceeded"));
                let ng2 = c.l1h;
                let mut ig = c.n2h;
                if c.mth == 451 {
                    //--process material header
                    self.nisod += 1;
                    if self.nisod == 1 {
                        ngn = ng2;
                        if ngn != ngps {
                            c.error("dldata", "incompatible group structures.", " ");
                        }
                        for i in 1..=ngn + 1 {
                            self.mem.a_set(l4 + ngn - i + 1, self.e[6 + ng + nz + i]);
                        }
                        ig = ngps;
                    }
                } else if c.mfh == 3 && c.mth == 455 {
                    //--process delayed neutron yield records
                    for i in 1..=ndg {
                        let ifam = ndg * (self.nisod - 1) + i;
                        self.mem.a_set(l8 + ngn - ig + ngn * (ifam - 1) + ndg * (self.nisod - 1), self.e[8]);
                    }
                } else if c.mfh == 5 && c.mth == 455 {
                    //--process delayed neutron spectra record
                    let nisod = self.nisod;
                    let nd = nl;
                    // lowest energy group that holds delayed data
                    // subtraction of -1 because first position in gendf mf5mt455
                    // is decay constant of that precursor family
                    let ig1 = c.l1h - 1;
                    // hisnm--isotope name
                    self.mem.ta_set((l1 - 1) / MULT + nisod, &hisnm);
                    // loca--number of records before desired isotope.
                    self.mem.ia_set(l7 + nisod - 1, nisod - 1);
                    // nkfam--number of families for this isotope.
                    self.mem.ia_set(l6 + nisod - 1, nd);
                    // flam--decay constants for these families.
                    for i in 1..=nd {
                        self.mem.a_set(i + ndg * (nisod - 1) - 1 + l2, self.e[i + 6]);
                    }
                    // chid--delayed neutron spectra for these families.
                    for i in 1..=nd {
                        let ifam = ndg * (nisod - 1) + i;
                        let loca = l3 + ngn + ngn * (ifam - 1);
                        fract[i] = 0.0;
                        for j in 1..=ig1 {
                            let x = self.e[nl * j + 6 + i];
                            self.mem.a_set(loca - j, x);
                            fract[i] = x + fract[i];
                        }
                    }
                    // snudel--yield of delayed neutrons for each family.
                    for i in 1..=nd {
                        let ifam = i + ndg * (nisod - 1);
                        let loca = l8 + ngn + ngn * (ifam - 1) + ndg * (nisod - 1);
                        //--numfam--family number for each yield vector
                        self.mem.ia_set(l8 - 1 + ndg * ngn * nisod + ndg * (nisod - 1) + i, ifam);
                        for j in 1..=ngn {
                            let y = fract[i] * f64::from(self.mem.a(loca - j));
                            self.mem.a_set(loca - j, y);
                        }
                    }
                }
                if ig >= ngps {
                    break;
                }
            }
        }
    }

    /// Print the DLAYXS file.
    pub(super) fn pdlyxs(&mut self, c: &mut Ctx, n4: i32) {
        let blank = "      ";
        let check = |c: &mut Ctx, nwds: i32| {
            if nwds >= ISIZA4 {
                c.error("pdlyxs", "input record too large.", " ");
            }
        };

        //--file identification
        let nwds = 1 + 3 * MULT;
        c.repoz(n4);
        let m = &mut self.mem;
        m.read(c, n4, 1, nwds);
        c.io.so_latin1(&format!(
            "1delayed neutron precursor data {}\n user identification {}{}\n file version number{}",
            a6(&m.ta(1)),
            a6(&m.ta(2)),
            a6(&m.ta(3)),
            ffmt::i(m.ia(nwds), 6)
        ));

        //--file control
        m.read(c, n4, 1, 4);
        let ngroup = m.ia(1);
        let nisod = m.ia(2);
        let nfam = m.ia(3);
        let i12 = |i: i32| ffmt::i(m.ia(i), 12);
        c.io.so(&format!(
            "\n file control parameters\
             \n\
             \n  ngroup    number of neutron energy groups in set {}\
             \n  nisod     number of isotopes in delayed          {}\
             \n              neutron set                          \
             \n  nfam      number of delayed neutron families     {}\
             \n              in set                               \
             \n  idum      dummy to make up 4-word record         {}",
            i12(1),
            i12(2),
            i12(3),
            i12(4)
        ));

        //--file data
        let nwds = nisod * MULT + (nfam + 1) * (ngroup + 1) + 2 * nisod;
        check(c, nwds);
        m.read(c, n4, 1, nwds);
        c.io.so("\n   isotope     name");
        for i in 1..=nisod {
            c.io.so_latin1(&format!("     {}       {}", ffmt::i(i, 3), a6(&m.ta(i))));
        }
        let mut next = MULT * nisod;
        c.io.so("\n delayed neutron precursor decay constant for family n\n      family         n");
        for i in 1..=nfam {
            c.io.so(&format!("      {}      {}", ffmt::i(i, 3), ffmt::e1p(f64::from(m.a(next + i)), 12, 5)));
        }
        next += nfam + 1;
        c.io.so("\n fraction of delayed neutrons emitted into neutron energy group from precursor family");
        self.wot(c, next, ngroup, nfam, 1, " group", "family", blank);
        next += ngroup * nfam;
        c.io.so("\n maximum energy bound\n       group     j");
        for i in 1..=ngroup {
            c.io.so(&format!("{}{}", ffmt::i(i, 10), ffmt::e1p(f64::from(self.mem.a(next + i - 1)), 13, 5)));
        }
        next += ngroup;
        c.io.so(&format!(
            "\n minimum energy bound of set\n\n           {}",
            ffmt::e1p(f64::from(self.mem.a(next)), 12, 5)
        ));
        let nex1 = next + 1;
        c.io.so("\n number of families to which fission in isotope contributes delayed neutron precursors");
        self.woti(c, nex1, nisod, 1, "isotop", "number");
        c.io.so("\n number of records to be skipped to read data for isotope");
        self.woti(c, nex1 + nisod, nisod, 1, "isotop", "number");
        let next = MULT * nisod + (ngroup + 1) * (nfam + 1);

        //--delayed neutron procursor yield data
        let jwd1 = nwds + 1;
        for i in 1..=nisod {
            let kk = self.mem.ia(next + i);
            let nwds = ngroup * kk + kk;
            check(c, nwds);
            self.mem.read(c, n4, jwd1, nwds);
            c.io.so("\nnumber of delayed neutron precursors produced in family per fission in group");
            self.wot(c, jwd1, ngroup, kk, 1, " group", "family", blank);
            c.io.so("\n family number of k-th yield vector");
            self.woti(c, jwd1 + ngroup * kk, 1, kk, "family", "vector");
        }
    }
}

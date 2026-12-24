//! ERRORR energy grids: the union of the ENDF covariance energies and the
//! user groups (gridd, merge, grist, uniong, egngpn) and the list of
//! lumped reactions (lumpmt).

use super::{Errorr, NDIG, NENIMX, NKMAX, NMTMAX, SLACK};
use crate::endf::Ctx;
use crate::farr::{pack_text, IV, F, R3, RM, RV};
use crate::ffmt;
use crate::fmath::nint;
use crate::groupr::gengpn;
use crate::util::sigfig;

/// Merge an energy grid in x with a previously existing one in y.
/// Both grids are assumed to be in increasing order.
pub(super) fn merge(
    c: &mut Ctx,
    x: &mut F,
    nx: &mut i32,
    nxmax: i32,
    y: &mut F,
    ny: &mut i32,
    nymax: i32,
    ndig: i32,
    e1: f64,
    e2: f64,
) {
    let eps = 1.0e-5f64;
    let zero = 0.0f64;
    if *nx == 0 {
        return;
    }
    let mut j = 0;
    for i in 1..=*nx {
        x[i] = sigfig(x[i], ndig, 0);
        if !(e1 == zero && e2 == zero) {
            if x[i] <= e1 {
                continue;
            }
            if x[i] >= e2 {
                break;
            }
        }
        j += 1;
        x[j] = x[i];
    }
    *nx = j;
    if *ny <= 0 {
        if *nx > nxmax {
            c.error("merge", "x storage exceeded.", " ");
        }
        for i in 1..=*nx {
            y[i] = x[i];
        }
        *ny = *nx;
    } else {
        let mut j = 0;
        for i in 1..=*nx {
            // 150
            loop {
                j += 1;
                if j > *ny {
                    // 170
                    *ny += 1;
                    y[j] = x[i];
                    break;
                }
                if y[j] < x[i] {
                    continue;
                }
                if y[j] == x[i] {
                    break;
                }
                if (y[j] - x[i]).abs() <= eps * y[j] {
                    break;
                }
                // insert x(i) in the y array.
                if *ny == nymax {
                    c.error("merge", "y storage exceeded.", " ");
                }
                for k in j..=*ny {
                    let loc = *ny + j - k;
                    y[loc + 1] = y[loc];
                }
                *ny += 1;
                y[j] = x[i];
                break;
            }
        }
    }

    //--check grid for data inconsistencies
    let ny1 = *ny - 1;
    for i in 1..=ny1 {
        let isave = i;
        for j in i..=*ny {
            let jsave = j;
            if y[i] > y[j] {
                let strng = format!(
                    "y({})={} lt y({})={}",
                    ffmt::i(jsave, 4),
                    ffmt::e1p(y[jsave], 12, 4),
                    ffmt::i(isave, 4),
                    ffmt::e1p(y[isave], 12, 4)
                );
                c.error("merge", &strng, " ");
            }
        }
    }
}

impl Errorr {
    /// Read through mfcov and extract the union energy grid for the
    /// derivation relations (NC-type sub-subsections with LTY=0), build
    /// the matrix of derivation coefficients, and extract the union energy
    /// grid from the NI-type sub-subsections.
    #[allow(unused_assignments)]
    pub(super) fn gridd(&mut self, c: &mut Ctx, neki: &mut i32) {
        let (mut nb, mut nw) = (0i32, 0i32);
        const IRMAX: usize = 80;
        const NXMAX: i32 = 5000;
        let small = 1.0e-10f64;
        let small5 = 1.0e-5f64;
        let big = 1.0e10f64;
        let zero = 0.0f64;
        let mut el = [0.0f64; IRMAX + 1];
        let mut eh = [0.0f64; IRMAX + 1];
        let mut nmtr = [0i32; IRMAX + 1];
        let mut imtr = [0i32; IRMAX + 1];
        let mut jak = [0i32; NMTMAX + 1];
        let mut x = RV::new(NXMAX as usize + SLACK);

        //--allocate storage and initialize.
        let mut ak = if self.iread != 1 { RM::new(NMTMAX * 2, IRMAX) } else { RM::new(0, 0) };
        let nwscr = 1400000i32;
        let mut scr = RV::new(nwscr as usize + SLACK);
        *neki = 0;
        self.neni = 0;
        let mut ir = 0usize;
        let nmtt = self.nmt1;
        c.repoz(self.nendf);
        c.tpidio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);

        if self.mfcov == 34 {
            //--get ltt, lct and (maybe) transition energy, eltt4, between
            //  Legendre and probability distribution representations.
            c.findf(self.matd, 4, 2, self.nendf);
            c.contio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            self.ltt4 = c.l2h;
            c.contio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            self.lct4 = c.l2h;
            self.eltt4 = self.emaxx;
            if self.ltt4 == 3 {
                c.tab2io(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                let ii = c.n2h;
                for _ in 1..=ii {
                    c.listio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                }
                self.eltt4 = c.c2h;
            }
        }

        c.findf(self.matd, self.mfcov, 0, self.nendf);
        let mut ld = 0;
        let mut ld1 = 0;
        let mut mat2 = 0;
        let mut mt2 = 0;

        //--loop over sections.
        'sections: loop {
            // 110
            c.contio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            if c.mfh == 0 && self.iread == 1 {
                // 610
                return;
            }
            if self.mfcov == 34 && c.mth != 2 {
                c.tofend(self.nendf, 0, 0, &mut scr.at(1));
                break 'sections;
            } else if self.mfcov == 34 {
                self.ltt34 = c.l2h;
            }
            if c.mfh == 0 {
                break 'sections;
            }
            // ignore components of a lumped reaction
            let mut izap = 0;
            let mut nfs = 1;
            let mut nsub;
            if self.mfcov == 35 {
                nsub = c.n1h;
            } else {
                nsub = c.n2h; // NMT1 in the manual
                if self.mfcov == 40 {
                    self.za = c.c1h;
                    nfs = c.n1h;
                    nsub = 1;
                    c.contio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    self.lfs = c.l2h;
                    izap = 10 * c.l1h + c.l2h;
                }
            }
            if nsub == 0 {
                // 410
                c.contio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                continue 'sections;
            }
            if self.iread == 1 {
                if !(1..=self.nmt).any(|i| c.mth == self.mts[i as usize]) {
                    // 420
                    c.tosend(self.nendf, 0, 0, &mut scr.at(1));
                    continue 'sections;
                }
            } else {
                // 130
                self.nmt += 1;
                self.nmt1 += 1;
                if self.nmt1 > NMTMAX as i32 {
                    c.error("gridd", "too many reaction types.", " ");
                }
                let nmt = self.nmt as usize;
                if self.iread == 2 {
                    for i in 1..=nmtt as usize {
                        self.mats[nmt + nmtt as usize + 1 - i] = self.mats[nmt + nmtt as usize - i];
                        self.mts[nmt + nmtt as usize + 1 - i] = self.mts[nmt + nmtt as usize - i];
                    }
                }
                self.mats[nmt] = 0;
                self.mts[nmt] = c.mth;
                self.mzap[nmt] = izap;
            }
            // 160

            //--angular distribution covariances
            if self.mfcov == 34 {
                if nsub > 1 {
                    c.error("gridd", "not coded for nmt1>1 of mf=34", " ");
                }
                c.contio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                mat2 = c.l1h; // MAT1 in the manual
                mt2 = c.l2h; // MT1  in the manual
                let nl = c.n1h;
                let nl1 = c.n2h;
                nsub = nl * nl1;
                if c.mth == mt2 {
                    nsub = nl * (nl + 1) / 2;
                }
            }

            //--loop over subsections
            for _ilfs in 1..=nfs {
                for _isub in 1..=nsub {
                    if self.mfcov != 35 {
                        c.contio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    }
                    if self.mfcov == 34 && c.mth == 0 {
                        continue 'sections;
                    }
                    let mut iok = 1;
                    let mat1;
                    let mt1;
                    let nc;
                    let ni;
                    if self.mfcov == 34 {
                        mat1 = mat2;
                        mt1 = mt2;
                        ld = c.l1h; // L1  in the manual
                        ld1 = c.l2h; // L11 in the manual
                        self.lct34 = c.n1h;
                        ni = c.n2h;
                        nc = 0;
                        let _ = (mat1, mt1);
                    } else {
                        if self.mfcov == 35 {
                            mat1 = 0;
                            mt1 = c.mth;
                        } else {
                            mat1 = c.l1h;
                            mt1 = c.l2h;
                        }
                        if mt1 == 0 {
                            c.error("gridd", "illegal mt1=0.", " ");
                        }
                        let nmt = self.nmt;
                        let ok = if self.iread == 0 {
                            mat1 <= 0
                        } else if self.iread == 1 {
                            mat1 <= 0 && (1..=nmt).any(|i| mt1 == self.mts[i as usize])
                        } else {
                            mat1 == 0
                                || (nmt + 1..=self.nmt1)
                                    .any(|i| mat1 == self.mats[i as usize] && mt1 == self.mts[i as usize])
                        };
                        // covariance matrix for mat1-mt1 is present in
                        // mfcov, but is not wanted by user: iok=0, so that
                        // no points are added to the union energy grid.
                        if !ok {
                            iok = 0;
                        }
                        // 180
                        if self.mfcov == 35 {
                            nc = 0;
                            ni = 1;
                        } else {
                            nc = c.n1h;
                            ni = c.n2h;
                        }

                        //--loop over nc sub-subsections
                        for _ic in 1..=nc {
                            c.contio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                            let lty = c.l2h;
                            if lty > 3 {
                                let s = format!(
                                    "\n ***error in gridd***covariances of reaction mt={} with (mat1={} mt1={})\n    cannot be calculated.  not coded for lty={}",
                                    ffmt::i(c.mth, 3),
                                    ffmt::i(mat1, 4),
                                    ffmt::i(mt1, 3),
                                    ffmt::i(lty, 3)
                                );
                                c.io.so(&s);
                                c.io.se(&s);
                                c.error("gridd", " ", " ");
                            }
                            c.listio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                            let mut l = 1;
                            while nb != 0 {
                                l += nw;
                                if l > nwscr {
                                    c.error("gridd", "nc subsection too big", "see nwscr");
                                }
                                c.moreio(self.nendf, 0, 0, &mut scr.at(l), &mut nb, &mut nw);
                            }
                            if iok == 0 {
                                continue;
                            }
                            let mut nt = 2;
                            merge(
                                c,
                                &mut scr.at(1),
                                &mut nt,
                                NXMAX,
                                &mut self.eni.at(1),
                                &mut self.neni,
                                NENIMX as i32,
                                NDIG,
                                zero,
                                zero,
                            );
                            let elh = sigfig(c.c1h, NDIG, 0);
                            let ehh = sigfig(c.c2h, NDIG, 0);
                            if lty == 0 {
                                // 260
                                if self.iread == 1 {
                                    continue;
                                }
                                ir += 1;
                                if ir > IRMAX {
                                    c.error("gridd", "too many formulas in nc-type sub-subsections with lty=0.", " ");
                                }
                                imtr[ir] = self.nmt;
                                el[ir] = elh;
                                eh[ir] = ehh;
                                nmtr[ir] = c.n2h;
                                if c.n2h > NMTMAX as i32 {
                                    c.error("gridd", "too many mt-numbers in nc-type subsections with lty=0.", " ");
                                }

                                //--save the derivation formula for later processing.
                                let jtop = c.n1h;
                                for j in 1..=jtop {
                                    ak[(j, ir as i32)] = scr[j + 6];
                                }
                                let mut nt = 2;
                                merge(
                                    c,
                                    &mut scr.at(1),
                                    &mut nt,
                                    NXMAX,
                                    &mut F(&mut self.ek[1..]),
                                    neki,
                                    NKMAX as i32,
                                    NDIG,
                                    zero,
                                    zero,
                                );
                                continue;
                            }
                            let mut matstd = c.l1h;
                            let mut mtstd = c.l2h;
                            if self.nstan == 0 {
                                // Four values for two i3 fields (the other two are inside the
                                // quotes): the Fortran repeats the format with matstd and mtstd.
                                let s: String = [(c.mth, mt1), (matstd, mtstd)]
                                    .iter()
                                    .map(|&(a, b)| {
                                        format!(
                                            "\n ***error in gridd***cannot calculate covariances of reaction mt={} with\n    mt1={} because nstan=0.  to proceed, mount an endf tape containing\n    the standard reaction (matstd=,i4,8h, mtstd=,i3,16h) on unit nstan.\n    if necessary matstd and mtstd can be redefined on input card 11.",
                                            ffmt::i(a, 3),
                                            ffmt::i(b, 3)
                                        )
                                    })
                                    .collect::<Vec<_>>()
                                    .join("\n");
                                c.io.so(&s);
                                c.io.se(&s);
                                c.error("gridd", " ", " ");
                            }
                            if lty == 1 {
                                self.grist(c, &mut matstd, &mut mtstd, NXMAX, elh, ehh, &mut scr, &mut x);
                            }
                            if lty == 2 {
                                self.grist(c, &mut matstd, &mut mtstd, NXMAX, zero, zero, &mut scr, &mut x);
                            }
                        }
                    }
                    // 290
                    if ni == 0 {
                        continue;
                    }

                    //--loop over ni sub-subsections
                    for _ii in 1..=ni {
                        c.listio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        if c.mfh == 35 {
                            if c.n2h > self.ncove {
                                self.ncove = c.n2h;
                            }
                        }
                        let mut l = 1;
                        while nb != 0 {
                            l += nw;
                            if l > nwscr {
                                c.error("gridd", "ni subsection too big", "see nwscr");
                            }
                            c.moreio(self.nendf, 0, 0, &mut scr.at(l), &mut nb, &mut nw);
                        }
                        if iok == 0 {
                            continue;
                        }
                        if self.mfcov == 34 {
                            if ld > self.legord || ld1 > self.legord {
                                continue;
                            }
                        }
                        let mut nx = c.n2h;
                        if nx > NXMAX {
                            c.error("gridd", "nx is too large", "increase nxmax");
                        }
                        let lb = c.l2h;
                        if lb < 5 || lb == 8 {
                            for i in 1..=nx {
                                x[i] = scr[2 * i + 5];
                            }
                            let mut nl = c.l1h;
                            nx -= nl;
                            merge(
                                c,
                                &mut x.at(1),
                                &mut nx,
                                NXMAX,
                                &mut self.eni.at(1),
                                &mut self.neni,
                                NENIMX as i32,
                                NDIG,
                                zero,
                                zero,
                            );
                            merge(
                                c,
                                &mut x.at(1 + nx),
                                &mut nl,
                                NXMAX,
                                &mut self.eni.at(1),
                                &mut self.neni,
                                NENIMX as i32,
                                NDIG,
                                zero,
                                zero,
                            );
                        } else {
                            merge(
                                c,
                                &mut scr.at(7),
                                &mut nx,
                                NXMAX,
                                &mut self.eni.at(1),
                                &mut self.neni,
                                NENIMX as i32,
                                NDIG,
                                zero,
                                zero,
                            );
                            if lb == 5 {
                                continue;
                            }
                            if self.mfcov == 35 && lb == 7 {
                                continue;
                            }
                            let mut nec = (c.n1h - 1) / nx;
                            let iloc = 7 + nx;
                            merge(
                                c,
                                &mut scr.at(iloc),
                                &mut nec,
                                NXMAX,
                                &mut self.eni.at(1),
                                &mut self.neni,
                                NENIMX as i32,
                                NDIG,
                                zero,
                                zero,
                            );
                        }
                    }
                }
            }
            // 410
            c.contio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        }

        //--set up coefficients for derived cross sections.
        // 450
        c.repoz(self.nendf);
        c.tpidio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        drop(scr);
        if *neki > 0 && small5 + small5 / 1000.0 < self.ek[1] {
            // if necessary, increment neki so that a default coefficient
            // table is produced for the energy range 10**-5 eV to ek(1),
            // plus redefine the ek(neki) array to include this interval.
            *neki += 1;
            for ijk in (2..=*neki as usize).rev() {
                self.ek[ijk] = self.ek[ijk - 1];
            }
            self.ek[1] = small5;
        }
        self.nek = *neki - 1;
        if *neki == 0 {
            self.nek = 1;
        }
        let nmt1 = self.nmt1;
        self.akxy = R3::new(nmt1.max(1) as usize, nmt1.max(1) as usize, self.nek.max(1) as usize);
        for ik in 1..=self.nek {
            for i in 1..=nmt1 {
                for j in 1..=nmt1 {
                    self.akxy[(j, i, ik)] = 0.0;
                    if i == j {
                        self.akxy[(j, i, ik)] = 1.0;
                    }
                }
            }
        }
        if *neki <= 0 {
            self.ek[1] = small;
            self.ek[2] = big;
            return;
        }

        //--reconstruct full akxy table.
        // 500
        let nr = ir;
        for ir in 1..=nr {
            let irs = ir;
            let mut ilo = 0usize;
            loop {
                ilo += 1;
                if el[ir] == self.ek[ilo] {
                    break;
                }
            }
            let mut ihi = ilo;
            loop {
                ihi += 1;
                if eh[ir] == self.ek[ihi] {
                    break;
                }
            }
            ihi -= 1;
            let ntr = nmtr[ir];
            for nim in 1..=ntr as usize {
                let ixm = nint(ak[(2 * nim as i32, ir as i32)]);
                let mut found = false;
                for i in 1..=self.nmt {
                    jak[nim] = i;
                    if ixm == self.mts[i as usize] {
                        found = true;
                        break;
                    }
                }
                if !found {
                    let strng1 = format!("mt{} referenced in derivation formula", ffmt::i(ixm, 3));
                    let strng2 = format!("for range {} does not appear in mfcov", ffmt::i(irs as i32, 2));
                    c.error("gridd", &strng1, &strng2);
                }
            }
            let ider = imtr[ir];
            let nder = nmtr[ir];
            for i in ilo..=ihi {
                for j in 1..=nder as usize {
                    let jakj = jak[j];
                    self.akxy[(jakj, ider, i as i32)] = ak[(2 * j as i32 - 1, ir as i32)];
                }
                self.akxy[(ider, ider, i as i32)] = 0.0;
            }
        }
    }

    /// Merge the energy grid from the standard tape nstan into the union
    /// energy grid from nendf.
    fn grist(
        &mut self,
        c: &mut Ctx,
        matstd: &mut i32,
        mtstd: &mut i32,
        nxmax: i32,
        el: f64,
        eh: f64,
        scr: &mut RV,
        x: &mut RV,
    ) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let small = 1.0e-10f64;

        c.repoz(self.nstan);
        c.tpidio(self.nstan, 0, 0, &mut scr.at(1), &mut nb, &mut nw);

        //--redefine standard if necessary
        if self.nas > 0 {
            let mut i = 0;
            let mut idone = 0;
            while i < self.nas && idone == 0 {
                i += 1;
                let iu = i as usize;
                if *matstd == self.matb[iu] && *mtstd == self.mtb[iu] {
                    let strng = format!(
                        "standards reaction (,{},{}) replaced by ({},{})",
                        ffmt::i(*matstd, 4),
                        ffmt::i(*mtstd, 3),
                        ffmt::i(self.matc[iu], 4),
                        ffmt::i(self.mtc[iu], 3)
                    );
                    c.mess("grist", &strng, " ");
                    *matstd = self.matc[iu];
                    *mtstd = self.mtc[iu];
                    idone = 1;
                }
            }
        }
        c.findf(*matstd, self.mfcov, *mtstd, self.nstan);
        c.contio(self.nstan, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        let nsub = c.n2h;
        if nsub <= 0 {
            c.error("grist", "standards tape bad.", " ");
        }

        //--loop over subsections
        let mut il = 0;
        let mut idone = 0;
        while il < nsub && idone == 0 {
            il += 1;
            c.contio(self.nstan, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            let mat1 = c.l1h;
            let mt1 = c.l2h;
            let nc = c.n1h;
            let ni = c.n2h;

            //--read and merge energies from the nc-type sub-subsections
            if nc > 0 {
                for _ic in 1..=nc {
                    c.contio(self.nstan, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    let lty = c.l2h;
                    c.listio(self.nstan, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    while nb != 0 {
                        c.moreio(self.nstan, 0, 0, &mut scr.at(3), &mut nb, &mut nw);
                    }
                    if il != 1 {
                        if mat1 == self.matc[1] && mt1 == self.mtc[1] && lty == 3 {
                            self.ety1 = sigfig(c.c1h, NDIG, 0);
                            self.ety2 = sigfig(c.c2h, NDIG, 0);
                            let mut nt = 2;
                            let zero = 0.0;
                            merge(
                                c,
                                &mut scr.at(1),
                                &mut nt,
                                nxmax,
                                &mut self.eni.at(1),
                                &mut self.neni,
                                NENIMX as i32,
                                NDIG,
                                zero,
                                zero,
                            );
                        }
                    }
                }
            }

            //--read and merge the energies from the ni sub-subsections
            if ni == 0 && il == 1 {
                let strng = format!("matstd={}, mtstd={}", ffmt::i(*matstd, 4), ffmt::i(*mtstd, 3));
                c.error("grist", "illegal ni=0 in the standard", &strng);
            }
            if ni != 0 {
                for _ii in 1..=ni {
                    c.listio(self.nstan, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    let mut l = 1;
                    while nb != 0 {
                        l += nw;
                        c.moreio(self.nstan, 0, 0, &mut scr.at(l), &mut nb, &mut nw);
                    }
                    if il <= 1 {
                        let lb = c.l2h;
                        let mut nx = c.n2h;
                        if lb == 0 {
                            c.error("grist", "illegal lb=0.", " ");
                        }
                        if lb >= 5 && lb != 8 {
                            merge(
                                c,
                                &mut scr.at(7),
                                &mut nx,
                                nxmax,
                                &mut self.eni.at(1),
                                &mut self.neni,
                                NENIMX as i32,
                                NDIG,
                                el,
                                eh,
                            );
                            if lb != 5 {
                                let mut nec = (c.n1h - 1) / nx;
                                let iloc = 7 + nx;
                                merge(
                                    c,
                                    &mut scr.at(iloc),
                                    &mut nec,
                                    nxmax,
                                    &mut self.eni.at(1),
                                    &mut self.neni,
                                    NENIMX as i32,
                                    NDIG,
                                    el,
                                    eh,
                                );
                            }
                        } else {
                            for i in 1..=nx {
                                x[i] = scr[2 * i + 5];
                            }
                            let mut nl = c.l1h;
                            nx -= nl;
                            merge(
                                c,
                                &mut x.at(1),
                                &mut nx,
                                nxmax,
                                &mut self.eni.at(1),
                                &mut self.neni,
                                NENIMX as i32,
                                NDIG,
                                el,
                                eh,
                            );
                            merge(
                                c,
                                &mut x.at(1 + nx),
                                &mut nl,
                                nxmax,
                                &mut self.eni.at(1),
                                &mut self.neni,
                                NENIMX as i32,
                                NDIG,
                                el,
                                eh,
                            );
                        }
                    }
                }
                if el > small {
                    idone = 1;
                }
                if self.nas == 0 {
                    idone = 1;
                }
                if self.matb[1] >= 0 {
                    idone = 1;
                }
                if *matstd != -self.matb[1] || *mtstd != -self.mtb[1] {
                    idone = 1;
                }
            }
        }
    }

    /// Read through the File 33 MTs and store the list of component MTs
    /// making up the lumped MTs.
    pub(super) fn lumpmt(&mut self, c: &mut Ctx) {
        let (mut nb, mut nw): (i32, i32);
        let mut nwl = self.nlump * self.nlmt;
        self.lmt = IV::new(nwl.max(0) as usize + 1);
        nw = 2 * c.npage + 50;
        let mut scr = RV::new(nw as usize + SLACK);
        nb = 0;
        for i in 1..=nwl {
            self.lmt[i] = 0;
        }
        c.findf(self.matd, self.mfcov, 0, self.nendf);
        let mut max = 0;

        //--loop over mts
        loop {
            // 110
            c.contio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            if c.mfh == 0 {
                break;
            }
            let mt1 = c.l2h;
            if (851..=870).contains(&mt1) {
                'lumps: for l in 1..=self.nlump {
                    let mtl = self.lump[1 + 2 * (l - 1)];
                    if mt1 != mtl {
                        continue;
                    }
                    self.lump[1 + 2 * (l - 1) + 1] += 1;
                    let k = self.lump[1 + 2 * (l - 1) + 1];
                    if k > self.nlmt {
                        c.error("lumpmt", "storage exceeded.", " ");
                    }
                    if k > max {
                        max = k;
                    }
                    self.lmt[self.nlmt * (l - 1) + k] = c.mth;
                    // set this mth in mts negative
                    for j in 1..=self.nmt as usize {
                        if self.mts[j] != c.mth {
                            continue;
                        }
                        self.mts[j] = -self.mts[j];
                        if self.mats[j] == 0 {
                            self.mats[j] = -1;
                        }
                        if self.mats[j] > 0 {
                            self.mats[j] = -self.mats[j];
                        }
                        break 'lumps;
                    }
                }
            }
            // 140
            c.tosend(self.nendf, 0, 0, &mut scr.at(1));
        }

        //--determine the maximum no. of words needed
        // 200
        if max != self.nlmt {
            // squeeze storage
            let mut loc1 = max;
            for l in 2..=self.nlump {
                let loc = self.nlmt * (l - 1);
                for j in 1..=max {
                    self.lmt[j + loc1] = self.lmt[j + loc];
                }
                loc1 += max;
            }
            nwl = max * self.nlump;
            let _ = nwl;
            self.nlmt = max;
        }
        // copy mfcov to nscr3 for use in lumpxs
        self.nscr3 = 15;
        if self.nendf < 0 {
            self.nscr3 = -self.nscr3;
        }
        c.openz(self.nscr3, 1);
        c.repoz(self.nscr3);
        let mut rid = RV::new(17 + SLACK);
        pack_text(&[b' '; 68], &mut rid.0[..17]);
        c.math = 0;
        c.mfh = 0;
        c.mth = 0;
        c.nsc = 0;
        c.tpidio(0, 0, self.nscr3, &mut rid.at(1), &mut nb, &mut nw);
        c.findf(self.matd, self.mfcov, 0, self.nendf);
        c.contio(self.nendf, 0, self.nscr3, &mut scr.at(1), &mut nb, &mut nw);
        c.tofend(self.nendf, 0, self.nscr3, &mut scr.at(1));
        c.amend(0, self.nscr3);
        c.atend(0, self.nscr3);
        c.repoz(self.nscr3);
    }

    /// Form the union of the user's energy mesh with the mfcov energy mesh.
    fn uniong(&mut self, c: &mut Ctx, nendf: i32) {
        let (mut nb, mut nw): (i32, i32);
        nw = c.npage + 50;
        nb = 0;
        let mut scr1 = RV::new(nw as usize + SLACK);
        let nunmax = 5000i32;
        let mut scr2 = RV::new(nunmax as usize + 2);
        if c.iverf <= 4 {
            //--read energy mesh from mfcov.
            c.findf(self.matd, self.mfcov, 0, nendf);
            c.contio(nendf, 0, 0, &mut scr1.at(1), &mut nb, &mut nw);
            c.contio(nendf, 0, 0, &mut scr1.at(1), &mut nb, &mut nw);
            c.listio(nendf, 0, 0, &mut scr1.at(1), &mut nb, &mut nw);
            let mut istart = 7;
            self.neni = 0;
            loop {
                let iend = nw;
                let mut i = istart;
                while i <= iend {
                    self.neni += 1;
                    if self.neni > NENIMX as i32 {
                        c.error("uniong", "exceeded storage in mfcov energy grid.", " ");
                    }
                    self.eni[self.neni] = scr1[i];
                    i += 2;
                }
                if nb > 0 {
                    c.moreio(nendf, 0, 0, &mut scr1.at(1), &mut nb, &mut nw);
                    istart = 1;
                    continue;
                }
                break;
            }
            for i in 1..=self.neni {
                self.eni[i] = sigfig(self.eni[i], NDIG, 0);
            }
        }

        //--unionize energy mesh.
        // 120
        let mut j = 1;
        let ngnp1 = self.ngn + 1;
        let mut k = 0;
        let mut inn = 0;
        let mut go170 = false;
        'groups: for i in 1..=ngnp1 {
            loop {
                // 140
                if self.eni[j] < self.egn[1] {
                    // 160: treat endf energies below first group boundary
                    if j == self.neni {
                        continue 'groups;
                    }
                    j += 1;
                    continue;
                }
                if self.eni[j] <= self.egn[i] {
                    // 150
                    k += 1;
                    if k > nunmax {
                        c.error("uniong", "exceeded storage in union energy grid.", " ");
                    }
                    scr2[k] = self.eni[j];
                    j += 1;
                    if j <= self.neni && self.egn[i] != self.eni[j - 1] {
                        continue;
                    }
                    if j <= self.neni && self.egn[i] == self.eni[j - 1] {
                        continue 'groups;
                    }
                    //--finished with endf energies
                    inn = i;
                    go170 = true;
                    break 'groups;
                }
                k += 1;
                if k > nunmax {
                    c.error("uniong", "exceeded storage in union energy grid.", " ");
                }
                scr2[k] = self.egn[i];
                continue 'groups;
            }
        }

        //--all mfcov energies used, some ngn energies left.
        if go170 {
            for i in inn..=ngnp1 {
                if self.egn[i] != scr2[k] {
                    k += 1;
                    if k > nunmax {
                        c.error("uniong", "exceeded storage in union energy grid.", " ");
                    }
                    scr2[k] = self.egn[i];
                }
            }
        }
        // 200
        self.nunion = k - 1;
        for i in 2..=k {
            if scr2[i] <= scr2[i - 1] {
                let strng = format!("{} le {}", ffmt::e1p(scr2[i], 12, 4), ffmt::e1p(scr2[i - 1], 12, 4));
                c.error("uniong", "union energies out of order", &strng);
            }
        }
        self.un = RV::new(k.max(1) as usize + 8);
        for i in 1..=k {
            self.un[i] = scr2[i];
        }
        self.eni = RV::new(0);
    }

    /// Generate the requested neutron group structure (or read it in), and
    /// form its union with the ENDF covariance grid.
    pub(super) fn egngpn(&mut self, c: &mut Ctx) {
        let mut ngn = self.ngn;
        let mut egn = std::mem::take(&mut self.egn);
        gengpn(c, self.ign, &mut ngn, &mut egn);
        self.ngn = ngn;
        self.egn = egn;
        let mut ewmin = 1.05e0f64;
        for ig in 1..=self.ngn {
            if self.egn[ig + 1] < 0.1e0 {
                let ew = self.egn[ig + 1] / self.egn[ig];
                if ew < ewmin {
                    ewmin = ew;
                }
            }
        }
        if ewmin < 1.05e0 {
            self.eskip4 = 1.0e0 + 0.5e0 * (ewmin - 1.0e0);
        }

        //--prepare union of users grid with endf covariance grid.
        let ngp = self.ngn + 1;
        for ig in 1..=ngp {
            self.egn[ig] = sigfig(self.egn[ig], NDIG, 0);
        }
        self.uniong(c, self.nendf);
        if self.ign == -1 {
            c.io.so(&format!("\n union structure (= user structure) has{} groups\n", ffmt::i(self.nunion, 5)));
            self.egn = RV::new(self.nunion as usize + 1 + 8);
            for ig in 1..=self.nunion {
                self.egn[ig] = self.un[ig];
            }
            self.egn[self.nunion + 1] = self.un[1 + self.nunion];
            self.ngn = self.nunion;
        } else {
            c.io.so(&format!("\n union structure has{} groups\n", ffmt::i(self.nunion, 5)));
        }
        for ig in 1..=self.nunion {
            c.io.so(&format!(
                " {}      {}  -  {}",
                ffmt::i(ig, 5),
                ffmt::e1p(self.un[ig], 11, 5),
                ffmt::e1p(self.un[1 + ig], 11, 5)
            ));
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::farr::F;

    /// Run `merge` of `x` into `y`; return the new y grid.
    fn run(x: &[f64], y: &[f64], e1: f64, e2: f64) -> Vec<f64> {
        let mut c = Ctx::new(crate::fio::Io::detached());
        let (mut xs, mut ys) = (x.to_vec(), y.to_vec());
        ys.resize(y.len() + x.len() + 1, 0.0);
        let (mut nx, mut ny) = (x.len() as i32, y.len() as i32);
        let nmax = ys.len() as i32;
        merge(&mut c, &mut F(&mut xs), &mut nx, nmax, &mut F(&mut ys), &mut ny, nmax, 9, e1, e2);
        ys.truncate(ny as usize);
        ys
    }

    /// The grid point that `merge` makes from `v` (9 digits, times the
    /// NJOY bias 1.0000000000001).
    fn s(v: &[f64]) -> Vec<f64> {
        v.iter().map(|&x| sigfig(x, 9, 0)).collect()
    }

    #[test]
    fn merge_into_empty_copies() {
        assert_eq!(run(&[1.0, 2.0, 3.0], &[], 0.0, 0.0), s(&[1.0, 2.0, 3.0]));
    }

    #[test]
    fn merge_makes_the_union() {
        let y = run(&[0.5, 2.0, 3.0, 6.0], &s(&[1.0, 3.0, 5.0]), 0.0, 0.0);
        assert_eq!(y, s(&[0.5, 1.0, 2.0, 3.0, 5.0, 6.0]));
    }

    #[test]
    fn merge_skips_near_duplicates_below() {
        // 2.99999 is within 1e-5 * 3 below 3: it is not added.
        // 4.9999 is not within 1e-5 * 5 of 5: it is added.
        let y = run(&[2.99999, 4.9999], &s(&[1.0, 3.0, 5.0]), 0.0, 0.0);
        assert_eq!(y, s(&[1.0, 3.0, 4.9999, 5.0]));
        // A point just above a y point is added (as in the Fortran).
        let y = run(&[3.00001], &s(&[1.0, 3.0, 5.0]), 0.0, 0.0);
        assert_eq!(y, s(&[1.0, 3.0, 3.00001, 5.0]));
    }

    #[test]
    fn merge_keeps_the_open_window() {
        // Only points with e1 < x < e2 are used (after the rounding).
        assert_eq!(run(&[0.5, 2.0, 3.0, 4.0, 5.0], &[], 1.0, 4.0), s(&[2.0, 3.0]));
    }

    #[test]
    fn merge_rounds_to_ndig() {
        assert_eq!(run(&[1.0000000001, 2.123456789123], &[], 0.0, 0.0), s(&[1.0, 2.12345679]));
    }
}

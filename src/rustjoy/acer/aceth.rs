//! `aceth`: ACE thermal data (`iopt=2`), the thermal fix path and its
//! plots.

use super::acecm::{ascle, ascll, fix, len_trim, newsuff, NXSS};
use super::acedo::{write_ints, write_izaw};
use super::{rd_a, rd_f, rd_i, wr_chars, Acer};
use crate::endf::Ctx;
use crate::farr::RV;
use crate::ffmt;
use crate::fio::{fatal_runtime, RecW};
use crate::fmath::nint;
use crate::util::dater;
use crate::util::physics::BK;

/// The module variables of `aceth` (they keep their values from one ACER
/// run to the next).
pub struct Th {
    hz: String,
    hd: String,
    hm: String,
    aw0: f64,
    tz: f64,
    len2: i32,
    idpni: i32,
    nil: i32,
    nieb: i32,
    idpnc: i32,
    ncl: i32,
    ifeng: i32,
    ncli: i32,
    nxsd: [i32; 8],
    itie: i32,
    itix: i32,
    itxe: i32,
    itce: i32,
    itcx: i32,
    itca: i32,
    itcei: i32,
    itcxi: i32,
    itcai: i32,
    jxsd: [i32; 23],
    nei: i32,
    wt: Vec<f64>,
    ndp: Vec<i32>,
    // the saved locals of acesix (initial values 10 and 11)
    nout: i32,
    nscr: i32,
}

impl Th {
    pub fn new() -> Th {
        Th {
            // an unset module variable: gfortran gives zero bytes
            hz: "\0".repeat(13),
            hd: " ".repeat(10),
            hm: " ".repeat(10),
            aw0: 0.0,
            tz: 0.0,
            len2: 0,
            idpni: 0,
            nil: 0,
            nieb: 0,
            idpnc: 0,
            ncl: 0,
            ifeng: 0,
            ncli: 0,
            nxsd: [0; 8],
            itie: 0,
            itix: 0,
            itxe: 0,
            itce: 0,
            itcx: 0,
            itca: 0,
            itcei: 0,
            itcxi: 0,
            itcai: 0,
            jxsd: [0; 23],
            nei: 0,
            wt: vec![0.0; 5001],
            ndp: vec![0; 5001],
            nout: 10,
            nscr: 11,
        }
    }

    /// The 48 integers of the nxs and jxs blocks, in file order.
    fn ints(&self) -> Vec<i32> {
        let mut v = vec![self.len2, self.idpni, self.nil, self.nieb, self.idpnc, self.ncl, self.ifeng, self.ncli];
        v.extend_from_slice(&self.nxsd);
        v.extend_from_slice(&[
            self.itie, self.itix, self.itxe, self.itce, self.itcx, self.itca, self.itcei, self.itcxi, self.itcai,
        ]);
        v.extend_from_slice(&self.jxsd);
        v
    }

    fn set_ints(&mut self, v: &[i32]) {
        self.len2 = v[0];
        self.idpni = v[1];
        self.nil = v[2];
        self.nieb = v[3];
        self.idpnc = v[4];
        self.ncl = v[5];
        self.ifeng = v[6];
        self.ncli = v[7];
        self.nxsd.copy_from_slice(&v[8..16]);
        self.itie = v[16];
        self.itix = v[17];
        self.itxe = v[18];
        self.itce = v[19];
        self.itcx = v[20];
        self.itca = v[21];
        self.itcei = v[22];
        self.itcxi = v[23];
        self.itcai = v[24];
        self.jxsd.copy_from_slice(&v[25..48]);
    }
}

impl Default for Th {
    fn default() -> Self {
        Th::new()
    }
}

const EMEV: f64 = 1.0e6;

/// Write a binary record of two integers.
fn wr_ii(c: &mut Ctx, nout: i32, a: i32, b: i32) {
    let mut r = RecW::new();
    r.i(a).i(b);
    c.io.write_rec(nout, r);
}

/// Write a binary record of the reals `six(1..n)`.
fn wr_reals(c: &mut Ctx, nout: i32, six: &RV, n: i32) {
    let mut r = RecW::new();
    for i in 1..=n {
        r.r(six[i]);
    }
    c.io.write_rec(nout, r);
}

/// Read a binary record of two integers.
fn rd_ii(c: &mut Ctx, nin: i32) -> (i32, i32) {
    let r = c.io.read_rec(nin);
    if r.len() < 8 {
        fatal_runtime("Fortran runtime error: I/O past end of record on unformatted file");
    }
    (i32::from_le_bytes(r[0..4].try_into().unwrap()), i32::from_le_bytes(r[4..8].try_into().unwrap()))
}

/// Read `n` reals of a binary record into `scr(1..n)`.
fn rd_reals(c: &mut Ctx, nin: i32, scr: &mut RV, n: i32) {
    let r = c.io.read_rec(nin);
    if r.len() < 8 * n.max(0) as usize {
        fatal_runtime("Fortran runtime error: I/O past end of record on unformatted file");
    }
    for i in 1..=n {
        let o = 8 * (i - 1) as usize;
        scr[i] = f64::from_le_bytes(r[o..o + 8].try_into().unwrap());
    }
}

impl Acer {
    /// `acesix`: convert thermal matrices in NJOY MF6 format to ACE
    /// thermal formats.
    pub fn acesix(
        &mut self,
        c: &mut Ctx,
        xss: &mut RV,
        nin: i32,
        nace: i32,
        ndir: i32,
        matd: i32,
        tempd: f64,
        tname: &str,
        suff: f64,
        izn: &[i32; 16],
        awn: &[f64; 16],
        mti: i32,
        nbin: i32,
        mte: i32,
        ielas: i32,
        nmix: i32,
        emax_in: f64,
        iwt: i32,
        iprint: i32,
        mcnpx: i32,
    ) {
        let eps = 1.0e-5;
        let ttol = 1.0;
        let mut emax = emax_in;

        //--check for thermal data
        if nace == 0 && iprint == 0 {
            c.closz(self.th.nscr);
            c.closz(-self.th.nout);
            return;
        }

        //--process the thermal data
        self.th.nxsd = [0; 8];
        self.th.jxsd = [0; 23];
        // xss=0: xss is new for this run
        let ninmax = 5000000;
        c.openz(nin, 0);
        let mut nscr = self.th.nscr.abs();
        if nin < 0 {
            nscr = -nscr;
        }
        self.th.nscr = nscr;
        c.openz(nscr, 1);
        c.repoz(nscr);
        let nout = self.th.nout.abs();
        self.th.nout = nout;
        c.openz(-nout, 1);
        c.repoz(-nout);
        c.repoz(nin);

        //--allocate storage
        let npage = c.npage;
        let mut xs = RV::new((npage + 50) as usize);
        let mut six = RV::new(ninmax as usize + 50);
        let nwscr = 5000000;
        let mut scr = RV::new((nwscr + npage + 50) as usize);
        let (mut nb, mut nw) = (0, 0);

        //--determine what endf version is being used
        c.repoz(nin);
        c.tpidio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        if c.n1h != 0 {
            c.iverf = 4;
        } else if c.n2h == 0 {
            c.iverf = 5;
        } else {
            c.iverf = 6;
        }
        c.io.so(&format!("\n using endf-{} format", ffmt::i(c.iverf, 1)));

        //--find desired temperature on pendf tape
        c.repoz(nin);
        c.tpidio(nin, 0, 0, &mut xs.at(1), &mut nb, &mut nw);
        let mut delta = ttol;
        while delta >= ttol {
            c.contio(nin, 0, 0, &mut xs.at(1), &mut nb, &mut nw);
            self.th.aw0 = xs[2];
            if c.iverf >= 5 {
                c.contio(nin, 0, 0, &mut xs.at(1), &mut nb, &mut nw);
            }
            if c.iverf >= 6 {
                c.contio(nin, 0, 0, &mut xs.at(1), &mut nb, &mut nw);
            }
            c.contio(nin, 0, 0, &mut xs.at(1), &mut nb, &mut nw);
            let temp = xs[1];
            delta = (temp - tempd).abs();
            if delta >= ttol {
                c.tomend(nin, 0, 0, &mut xs.at(1));
            }
        }

        //--copy incoherent inelastic cross section to nscr
        c.findf(matd, 3, mti, nin);
        c.contio(nin, 0, nscr, &mut xs.at(1), &mut nb, &mut nw);
        c.tosend(nin, 0, nscr, &mut xs.at(1));

        //--determine mt numbers for coherent and incoherent elastic
        let mut mtec = 0;
        let mut mtei = 0;
        if mte != 0 {
            if ielas == 0 || ielas == 2 {
                mtec = mte;
                if ielas == 2 {
                    mtei = mte + 1;
                }
            } else {
                mtei = mte;
            }
        }

        //--copy incoherent elastic if it is present
        //--coherent elastic (Bragg edges) needs additional processing
        if mtei != 0 {
            c.findf(matd, 3, mtei, nin);
            c.contio(nin, 0, nscr, &mut xs.at(1), &mut nb, &mut nw);
            c.tosend(nin, 0, nscr, &mut xs.at(1));
        }

        //--determine or check emax
        c.repoz(nscr);
        c.contio(nscr, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        let mut indx = 1;
        let mut nwt = 0;
        c.tab1io(nscr, 0, 0, &mut scr.at(indx), &mut nb, &mut nw);
        indx += nw;
        nwt += nw;
        while nb != 0 {
            if indx > nwscr - npage {
                c.error("aceth", "exceeded scr storage", " ");
            }
            c.moreio(nscr, 0, 0, &mut scr.at(indx), &mut nb, &mut nw);
            indx += nw;
            nwt += nw;
        }
        let mut em = scr[nwt - 3];
        if scr[nwt - 2] < eps {
            em = scr[nwt - 5];
        }
        if emax > em {
            let strng = format!("emax reset to {}", ffmt::e1p(em, 12, 4));
            c.mess("acesix", &strng, " ");
        }
        if emax > em {
            emax = em;
        }

        let (mut e, mut enext, mut idis, mut x): (f64, f64, i32, f64);
        enext = 0.0;
        idis = 0;
        x = 0.0;

        //--check for elastic data
        if mte == 0 {
            // size of the coherent and incoherent elastic blocks are all zero
            wr_ii(c, nout, 0, 0);
            wr_ii(c, nout, 0, 0);
        } else {
            //--process coherent reaction if requested
            if mtec != 0 {
                c.findf(matd, 3, mtec, nin);
                c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                e = 0.0;
                c.gety1(e, &mut enext, &mut idis, &mut x, nin, &mut scr.at(1));

                //--locate bragg edges and compute cumulative probabilities
                let mut loc = 1;
                let mut j = 0;
                let mut clast = 0.0;
                let mut idone = 0;
                while idone == 0 {
                    e = enext;
                    c.gety1(e, &mut enext, &mut idis, &mut x, nin, &mut scr.at(1));
                    let cnow = e * x;
                    if enext > emax || (enext - emax).abs() <= eps {
                        idone = 1;
                    } else if (cnow - clast) > (clast + 1.0) / 1000000.0 {
                        j += 1;
                        if 2 * j > ninmax {
                            c.error("acesix", "storage six exceeded for coherent reactions.", " ");
                        }
                        six[loc] = e;
                        six[loc + 1] = cnow;
                        clast = cnow;
                        loc += 2;
                    }
                }

                //--write out coherent reaction record
                let nee = j;
                wr_ii(c, nout, nee, 0);
                wr_reals(c, nout, &six, 2 * nee);
            } else {
                wr_ii(c, nout, 0, 0);
            }

            //--incoherent elastic
            if mtei != 0 {
                c.findf(matd, 6, mtei, nin);
                c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                c.tab2io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                let nee = nint(scr[6]);
                let mut neie = 0;
                c.repoz(nscr);
                c.findf(matd, 3, mtei, nscr);
                c.contio(nscr, 0, 0, &mut xs.at(1), &mut nb, &mut nw);
                e = 0.0;
                c.gety1(e, &mut enext, &mut idis, &mut x, nscr, &mut xs.at(1));
                let mut loc = 1;
                let mut idone = 0;
                let mut iee = 0;
                let mut nea = 0;
                while iee < nee && idone == 0 {
                    iee += 1;
                    let mut indx = 1;
                    c.listio(nin, 0, 0, &mut scr.at(indx), &mut nb, &mut nw);
                    indx += nw;
                    if indx > nwscr {
                        c.error("acesix", "exceeded scr storage for incoherent elastic", " ");
                    }
                    while nb != 0 {
                        if indx > nwscr - npage {
                            c.error("acesix", "exceeded scr storage for incoherent elastic", " ");
                        }
                        c.moreio(nin, 0, 0, &mut scr.at(indx), &mut nb, &mut nw);
                        indx += nw;
                    }
                    nea = nint(scr[6]) - 1;
                    e = scr[7];
                    if e > emax || (e - emax).abs() < eps {
                        idone = 1;
                    } else {
                        neie += 1;
                        c.gety1(e, &mut enext, &mut idis, &mut x, nscr, &mut xs.at(1));
                        if loc > ninmax - nea - 1 {
                            c.error("acesix", "exceeded six storage for incoherent elastic", " ");
                        }
                        six[loc] = e;
                        six[loc + 1] = x;
                        for iea in 2..=nea {
                            six[iea + loc] = scr[iea + 7];
                        }
                        loc += 1 + nea;
                    }
                }
                loc -= 1;
                nea -= 1;
                wr_ii(c, nout, neie, nea);
                wr_reals(c, nout, &six, loc);
            } else {
                wr_ii(c, nout, 0, 0);
            }
        }

        //--find inelastic energy-angle distribution
        c.findf(matd, 6, mti, nin);
        c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        let law = c.l2h;
        if law != 1 {
            c.error("acesix", "coded for E-E-mu ordering only.", " ");
        }
        c.tab2io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        let ne = nint(scr[6]);
        c.repoz(nscr);
        self.th.nei = 0;
        c.contio(nscr, 0, 0, &mut xs.at(1), &mut nb, &mut nw);
        e = 0.0;
        c.gety1(e, &mut enext, &mut idis, &mut x, nscr, &mut xs.at(1));

        //--construct pattern of weights (constant or variable)
        //--if needed
        if iwt == 0 {
            let mut wtt = 1.0f64;
            wtt = wtt / 10.0;
            wtt = wtt / (nbin - 3) as f64;
            for i in 1..=nbin as usize {
                self.th.wt[i] = 10.0 * wtt;
                if i == 1 || i == nbin as usize {
                    self.th.wt[i] = wtt;
                }
                if i == 2 || i == (nbin - 1) as usize {
                    self.th.wt[i] = 4.0 * wtt;
                }
            }
            c.io.so("\n relative weights for energy bins are  1  4  10...10  4  1");
        } else if iwt == 1 {
            let mut wtt = 1.0f64;
            wtt = wtt / nbin as f64;
            for i in 1..=nbin as usize {
                self.th.wt[i] = wtt;
            }
            c.io.so("\n constant weighting for energy bins");
        } else {
            c.io.so("\n tabulated probability distribution\n\n original and modified number of secondary energies");
        }

        //--loop over incident energies
        self.th.len2 = 0;
        // unset when no incident energy is used
        let mut nang = 0;
        for ie in 1..=ne {
            c.listio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            e = scr[2];
            let mut emin = 1.0f64;
            emin = emin / 1000000.0;
            emin = emin + emin / 1000000.0;
            if ie == 1 && e < emin {
                e = emin;
            }
            if e > emax {
                break;
            }
            if (e - emax).abs() < eps {
                break;
            }
            self.th.nei += 1;
            let nl = nint(scr[6]);
            nang = nl - 2;
            let nep = nint(scr[5] / nl as f64);
            let mut indx = 1 + nw;
            while nb != 0 {
                if indx > nwscr - npage {
                    c.error("acesix", "exceeded scr storage for incoherent inelastic.", " ");
                }
                c.moreio(nin, 0, 0, &mut scr.at(indx), &mut nb, &mut nw);
                indx += nw;
            }

            //--fix the angular distribution of the first and last points
            let nn0 = 2 + nang;
            let mut isn = 8;
            for i in 1..=nang {
                scr[isn + i] = scr[isn + i + nn0];
            }
            isn = 8 + nl * (nep - 1);
            for i in 1..=nang {
                scr[isn + i] = scr[isn + i - nn0];
            }

            //--get cross section
            c.gety1(e, &mut enext, &mut idis, &mut x, nscr, &mut xs.at(1));
            six[1] = e;
            six[2] = x;
            let mut loc = 3;
            let is = 1;
            let nl1 = nl;
            let mut nn = 0;

            //--determine equal or variable probable energies
            let mut fract = if iwt <= 1 { self.th.wt[1] } else { 1.0 };
            let mut sum = 0.0f64;
            let mut grall = 0.0f64;
            let mut xl = scr[is + 6];
            let mut yl = scr[is + 7];
            let mut i = 0;
            let mut j = 0;
            let mut xn = 0.0f64;
            let mut yn: f64;
            // label 240
            'l240: loop {
                if i >= nep {
                    break 'l240;
                }
                i += 1;
                let x = scr[is + 6 + nl1 * (i - 1)];
                let y = scr[is + 7 + nl1 * (i - 1)];
                // label 250
                loop {
                    let add = (y + yl) * (x - xl) / 2.0;
                    if x == xl {
                        break;
                    }
                    let mut to270 = false;
                    if iwt <= 1 && i == nep && j == nbin - 1 {
                        xn = x;
                        j += 1;
                        to270 = true;
                    } else if iwt > 1 && i == nep {
                        xn = x;
                        fract = sum + add;
                        j += 1;
                        to270 = true;
                    }
                    if !to270 {
                        if iwt > 1 && sum + add > eps / 10.0 {
                            fract = sum + add;
                        }
                        if !(sum + add >= fract - fract / 10000.0) {
                            sum = sum + add;
                            grall = grall
                                + (yl - (y - yl) * xl / (x - xl)) * (x * x - xl * xl) / 2.0
                                + ((y - yl) / (x - xl)) * (x * x * x - xl * xl * xl) / 3.0;
                            break;
                        }
                        // label 260
                        j += 1;
                        if sum + add < fract + fract / 10000.0 {
                            xn = x;
                        } else if (y - yl).abs() > (y + yl) / 100000.0 {
                            let f = (y - yl) / (x - xl);
                            let t = yl / f;
                            let mut disc = t * t + 2.0 * (fract - sum) / f;
                            if disc < 0.0 {
                                let strng = format!("disc={}", ffmt::e1p(disc, 12, 4));
                                c.mess("acesix", &strng, "set to abs value and continue");
                                disc = -disc;
                            }
                            let mut sign = 1.0;
                            if f < 0.0 {
                                sign = -1.0;
                            }
                            xn = xl - (yl / f) + sign * disc.sqrt();
                            if xn <= xl || xn > x {
                                c.error("acesix", "solution out of range1", " ");
                            }
                        } else {
                            xn = xl + (fract - sum) / yl;
                            if xn > x {
                                xn = x;
                            } else if xn <= xl || xn > x {
                                c.error("acesix", "solution out of range2", " ");
                            }
                        }
                    }
                    // label 270
                    yn = yl + (y - yl) * (xn - xl) / (x - xl);
                    sum = sum + (yn + yl) * (xn - xl) / 2.0;
                    grall = grall
                        + (yl - (y - yl) * xl / (x - xl)) * (xn * xn - xl * xl) / 2.0
                        + ((y - yl) / (x - xl)) * (xn * xn * xn - xl * xl * xl) / 3.0;
                    let xbar = grall / sum;
                    let mut l = 2;
                    let (mut xlo, mut xhi);
                    loop {
                        xlo = scr[7 + nl1 * (l - 2)];
                        xhi = scr[7 + nl1 * (l - 1)];
                        if l == nep {
                            break;
                        }
                        if iwt <= 1 && xhi >= xbar {
                            break;
                        }
                        if iwt == 2 && xhi >= xn {
                            break;
                        }
                        l += 1;
                    }
                    if loc > ninmax - nang {
                        c.error("acesix", "exceeded storage in six", " ");
                    }
                    nn += 1;
                    let isl = is + 7 + nl1 * (l - 2);
                    let isn = is + 7 + nl1 * (l - 1);
                    if iwt <= 1 {
                        six[loc] = xbar;
                    } else {
                        six[loc] = xn;
                        loc += 1;
                        six[loc] = yn;
                        loc += 1;
                        six[loc] = fract;
                    }
                    for k in 1..=nang {
                        if iwt <= 1 {
                            six[k + loc] =
                                scr[k + isl] + (scr[k + isn] - scr[k + isl]) * (xbar - xlo) / (xhi - xlo);
                        } else if (xn - xhi).abs() < eps {
                            six[k + loc] = scr[k + isn];
                        } else if (xn - xlo).abs() < eps {
                            six[k + loc] = scr[k + isl];
                        } else {
                            six[k + loc] = scr[k + isl] + (scr[k + isn] - scr[k + isl]) * (xn - xlo) / (xhi - xlo);
                        }
                        if six[k + loc] < -1.0 || six[k + loc] > 1.0 {
                            // the message is longer than strng (60 characters)
                            fatal_runtime("Fortran runtime error: End of record");
                        }
                    }
                    loc += 1 + nang;
                    xl = xn;
                    yl = yn;
                    fract = if iwt <= 1 { self.th.wt[(j + 1) as usize] } else { 1.0 };
                    sum = 0.0;
                    grall = 0.0;
                    if iwt <= 1 && j == nbin {
                        break 'l240;
                    }
                    if xl < x {
                        continue;
                    }
                    break;
                }
                // label 280
                xl = x;
                yl = y;
            }
            // label 285

            //--check normalization for tabulated distribution
            if iwt > 1 {
                let mut area = 0.0;
                let mut j = 3;
                for _ in 1..=nn {
                    area = area + six[j + 2];
                    six[j + 2] = area;
                    j += 3 + nang;
                }
                let mut j = 3;
                for _ in 1..=nn {
                    six[j + 1] = six[j + 1] / area;
                    six[j + 2] = six[j + 2] / area;
                    j += 3 + nang;
                }
                c.io.so(&format!("      {}{}{}", ffmt::i(ie, 8), ffmt::i(nep, 8), ffmt::i(nn, 8)));
            }

            //--write incoherent reaction record for this energy
            loc -= 1;
            self.th.len2 += loc - 2;
            self.th.ndp[ie as usize] = loc;
            wr_reals(c, nout, &six, loc);
        }
        // label 290

        //--write ace format thermal tape
        self.thrlod(c, xss, nout, matd, tempd, tname, suff, nbin, nang, nmix, iwt, mcnpx);
        let hk = self.hk.clone();
        if iprint > 0 {
            self.thrprt(c, xss, &hk);
        }
        let itype = 1;
        self.throut(c, xss, itype, nace, ndir, mcnpx, &hk, izn, awn);

        //--finished with thermal data
        c.closz(nscr);
        c.closz(-nout);
    }

    /// `thrfix`: print and or edit an ACE thermal file.
    pub fn thrfix(
        &mut self,
        c: &mut Ctx,
        xss: &mut RV,
        itype: i32,
        nin: i32,
        nout: i32,
        ndir: i32,
        iprint: i32,
        nplot: i32,
        mcnpx: i32,
        suff: f64,
        nxtra: i32,
        izn: &mut [i32; 16],
        awn: &mut [f64; 16],
    ) {
        let ner = 1;
        let mut izo = [0i32; 16];
        let mut awo = [0f64; 16];
        let mut hko = " ".repeat(70);
        let n_hz = if mcnpx == 0 { 10 } else { 13 };

        //--read type 1 ace format file
        c.openz(nin, 0);
        if itype == 1 {
            let r = c.io.read_line(nin);
            let t = &mut self.th;
            let mut hz = fix(&t.hz, 13).into_bytes();
            hz[..n_hz].copy_from_slice(rd_a(&r, 0, n_hz).as_bytes());
            t.hz = String::from_utf8_lossy(&hz).into_owned();
            t.aw0 = rd_f(&r, n_hz, 12, 0);
            t.tz = rd_f(&r, n_hz + 12, 12, 0);
            t.hd = rd_a(&r, n_hz + 25, 10);
            let r = c.io.read_line(nin);
            hko = rd_a(&r, 0, 70);
            self.th.hm = rd_a(&r, 70, 10);
            for k in 0..4 {
                let r = c.io.read_line(nin);
                for m in 0..4 {
                    izo[4 * k + m] = rd_i(&r, 18 * m, 7);
                    awo[4 * k + m] = rd_f(&r, 18 * m + 7, 11, 0);
                }
            }
            let mut v = Vec::with_capacity(48);
            for _ in 0..6 {
                let r = c.io.read_line(nin);
                for m in 0..8 {
                    v.push(rd_i(&r, 9 * m, 9));
                }
            }
            self.th.set_ints(&v);
            let len2 = self.th.len2;
            let mut l = 0;
            while l < len2 {
                let r = c.io.read_line(nin);
                for j in 1..=4 {
                    if l + j > len2 {
                        break;
                    }
                    xss[l + j] = rd_f(&r, 20 * (j - 1) as usize, 20, 0);
                }
                l += 4;
            }
        //--read type 2 ace format file
        } else if itype == 2 {
            let rec = c.io.read_rec(nin);
            let mut p = 0usize;
            let mut take = |n: usize| -> &[u8] {
                if p + n > rec.len() {
                    fatal_runtime("Fortran runtime error: I/O past end of record on unformatted file");
                }
                let s = &rec[p..p + n];
                p += n;
                s
            };
            let t = &mut self.th;
            let mut hz = fix(&t.hz, 13).into_bytes();
            hz[..n_hz].copy_from_slice(take(n_hz));
            t.hz = String::from_utf8_lossy(&hz).into_owned();
            t.aw0 = f64::from_le_bytes(take(8).try_into().unwrap());
            t.tz = f64::from_le_bytes(take(8).try_into().unwrap());
            t.hd = String::from_utf8_lossy(take(10)).into_owned();
            hko = String::from_utf8_lossy(take(70)).into_owned();
            t.hm = String::from_utf8_lossy(take(10)).into_owned();
            for i in 0..16 {
                izo[i] = i32::from_le_bytes(take(4).try_into().unwrap());
                awo[i] = f64::from_le_bytes(take(8).try_into().unwrap());
            }
            let v: Vec<i32> = (0..48).map(|_| i32::from_le_bytes(take(4).try_into().unwrap())).collect();
            t.set_ints(&v);
            let len2 = t.len2;
            let n = (len2 + ner - 1) / ner;
            let mut l = 0;
            for _ in 1..=n {
                let mut max = len2 - l;
                if max > ner {
                    max = ner;
                }
                let rec = c.io.read_rec(nin);
                if rec.len() < 8 * max.max(0) as usize {
                    fatal_runtime("Fortran runtime error: I/O past end of record on unformatted file");
                }
                for j in 1..=max {
                    let o = 8 * (j - 1) as usize;
                    xss[l + j] = f64::from_le_bytes(rec[o..o + 8].try_into().unwrap());
                }
                l += max;
            }
            c.closz(-nin);
        }

        //--adjust zaid
        if suff >= 0.0 {
            let mut hz = fix(&self.th.hz, 13);
            newsuff(c, mcnpx, suff, &mut hz);
            self.th.hz = hz;
        }

        //--adjust comment and (iz,aw) list
        if len_trim(&self.hk) == 0 {
            self.hk = hko;
        }
        if nxtra == 0 {
            izn.copy_from_slice(&izo);
            awn.copy_from_slice(&awo);
        }

        //--print, plot, and/or write the file.
        let hk = self.hk.clone();
        if iprint > 0 {
            self.thrprt(c, xss, &hk);
        }
        if nout > 0 {
            self.throut(c, xss, itype, nout, ndir, mcnpx, &hk, izn, awn);
        }
        if nplot != 0 {
            self.tplots(c, xss, nplot, &hk);
        }
    }

    /// `thrlod`: load the thermal data into `xss` (from the scratch tape
    /// that `acesix` wrote).
    fn thrlod(
        &mut self,
        c: &mut Ctx,
        xss: &mut RV,
        nin: i32,
        matd: i32,
        tempd: f64,
        tname: &str,
        suff: f64,
        nbini: i32,
        nang: i32,
        nmix: i32,
        iwt: i32,
        mcnpx: i32,
    ) {
        //--initialize
        let nwscr = 5000000;
        let mut scr = RV::new(nwscr as usize + 50);
        let fmix = nmix as f64;
        let t = &mut self.th;
        t.hm = format!("   mat{}", ffmt::i(matd, 4));
        t.tz = tempd * BK / EMEV;
        t.hz = if mcnpx == 0 {
            fix(&format!("{}{}t", fix(tname, 6), ffmt::f(suff, 3, 2)), 13)
        } else {
            fix(&format!("{}{}nt ", fix(tname, 6), ffmt::f(suff, 4, 3)), 13)
        };
        t.hd = format!("  {}", dater());
        t.ncl = 0;
        t.idpni = 3;
        t.idpnc = 0;
        t.ifeng = 0;
        if iwt == 0 {
            t.ifeng = 1;
        }
        if iwt == 2 {
            t.ifeng = 2;
        }
        c.repoz(-nin);

        //--assign pointers in xss array
        let t = &mut self.th;
        let nei = t.nei;
        t.itie = 1;
        t.itix = t.itie + 1 + nei;
        t.itxe = t.itix + nei;
        t.itce = 0;
        t.itcx = 0;
        t.itca = 0;
        t.itcei = 0;
        t.itcxi = 0;
        t.itcai = 0;

        //--xss length
        if t.ifeng > 1 {
            t.len2 += 2 * nei;
        }
        t.len2 += t.itxe - 1;
        if t.len2 > NXSS as i32 {
            let l = t.len2;
            c.io.so(&ffmt::i(l, 10));
            c.error("thrlod", "xss too small", " ");
        }

        //--read first elastic block - coherent elastic
        let (nee, _nea) = rd_ii(c, nin);
        if nee > 0 {
            let t = &mut self.th;
            //--set idpnc value
            t.idpnc = 4;
            //--assign pointers in xss array
            t.itce = t.len2 + 1;
            t.itcx = t.itce + nee + 1;
            t.itca = 0;
            //--xss length
            t.len2 += 2 * nee + 1;
            if t.len2 > NXSS as i32 {
                let l = t.len2;
                c.io.so(&ffmt::i(l, 10));
                c.error("thrlod", "xss too small", " ");
            }
            //--nxs values
            let t = &mut self.th;
            t.ncl = -1;
            //--fill xss array
            let itce = t.itce;
            xss[itce] = nee as f64;
            let nw = 2 * nee;
            if nw > nwscr {
                c.error("thrlod", "scr exceeded", " ");
            }
            rd_reals(c, nin, &mut scr, nw);
            for i in 1..=nee {
                xss[i + itce] = scr[1 + 2 * (i - 1)] / EMEV;
                xss[i + nee + itce] = scr[2 + 2 * (i - 1)] / EMEV / fmix;
            }
        }

        //--read second elastic block - incoherent elastic
        let (nee, nea) = rd_ii(c, nin);
        if nee > 0 {
            let t = &mut self.th;
            let (start, middle);
            if t.idpnc == 0 {
                //--set idpnc value
                t.idpnc = 3;
                //--assign pointers in xss array
                t.itce = t.len2 + 1;
                t.itcx = t.itce + nee + 1;
                t.itca = t.itcx + nee;
                //--xss length
                t.len2 = t.itca + nee * nea - 1;
                //--nxs values
                t.ncl = nea - 1;
                //--set indices
                start = t.itce;
                middle = t.itca;
            } else {
                //--set idpnc value
                t.idpnc = 5;
                //--assign pointers in xss array
                t.itcei = t.len2 + 1;
                t.itcxi = t.itcei + nee + 1;
                t.itcai = t.itcxi + nee;
                //--xss length
                t.len2 = t.itcai + nee * nea - 1;
                //--nxs values
                t.ncli = nea - 1;
                //--set indices
                start = t.itcei;
                middle = t.itcai;
            }
            if self.th.len2 > NXSS as i32 {
                let l = self.th.len2;
                c.io.so(&ffmt::i(l, 10));
                c.error("thrlod", "xss too small", " ");
            }

            //--fill xss array
            xss[start] = nee as f64;
            let nw = nee * (2 + nea);
            if nw > nwscr {
                c.error("thrlod", "scr exceeded", " ");
            }
            rd_reals(c, nin, &mut scr, nw);
            let mut loc = middle - 1;
            let mut indx = 1;
            for i in 1..=nee {
                xss[start + i] = scr[indx] / EMEV;
                xss[start + nee + i] = scr[indx + 1] / fmix;
                for j in 1..=nea {
                    xss[j + loc] = scr[indx + 1 + j];
                }
                loc += nea;
                indx += nea + 2;
            }
        }

        //--process inelastic data
        let t = &mut self.th;
        t.nieb = nbini;
        if t.ifeng <= 1 {
            t.nil = nang - 1;
        } else {
            t.nil = nang + 1;
        }
        let (itie, itxe, ifeng) = (t.itie, t.itxe, t.ifeng);
        xss[itie] = nei as f64;
        let mut indx = itxe - 1;
        if ifeng > 1 {
            indx += 2 * nei;
        }
        for i in 1..=nei {
            let mut nw = self.th.ndp[i as usize];
            if nw > nwscr {
                c.error("thrlod", "scr exceeded", " ");
            }
            rd_reals(c, nin, &mut scr, nw);
            nw -= 2;
            xss[itie + i] = scr[1] / EMEV;
            xss[itie + nei + i] = scr[2] / fmix;
            if ifeng > 1 {
                xss[itxe - 1 + i] = indx as f64;
                xss[itxe - 1 + nei + i] = (nw / (nang + 3)) as f64;
            }
            let mut k = 0;
            while k < nw - 1 {
                k += 1;
                xss[indx + k] = scr[2 + k] / EMEV;
                if ifeng > 1 {
                    k += 1;
                    xss[indx + k] = scr[2 + k] * EMEV;
                    k += 1;
                    xss[indx + k] = scr[2 + k];
                }
                for _ in 1..=nang {
                    k += 1;
                    xss[indx + k] = scr[2 + k];
                }
            }
            indx += k;
        }
    }

    /// `thrprt`: print thermal ACE data.
    fn thrprt(&mut self, c: &mut Ctx, xss: &RV, hk: &str) {
        let t = &self.th;
        let (itie, itxe, itce, itcei, itca, itcai) = (t.itie, t.itxe, t.itce, t.itcei, t.itca, t.itcai);
        let (ifeng, nil, nieb, idpnc, ncl, ncli) = (t.ifeng, t.nil, t.nieb, t.idpnc, t.ncl, t.ncli);

        //--print thermal header information
        let nie = nint(xss[itie]);
        let mut nee = 0;
        let mut neei = 0;
        if itce > 0 {
            nee = nint(xss[itce]);
        }
        if itcei > 0 {
            neei = nint(xss[itcei]);
        }
        let bar = "      *                     *";
        let star = "      ***********************";
        let s38 = " ".repeat(38);
        let mut h = String::new();
        h.push_str(&format!("1{}", "\n".repeat(6)));
        h.push_str(&format!("\n{}zaid {}", s38, fix(&t.hz, 13)));
        h.push_str(&format!("\n{}awr{}", " ".repeat(39), ffmt::f(t.aw0, 10, 3)));
        h.push_str(&format!("\n{}temp{}", s38, ffmt::e1p(t.tz, 10, 2)));
        h.push_str(&format!("\n{}date{}", s38, fix(&t.hd, 10)));
        h.push_str(&format!("\n{}mat{}", " ".repeat(39), fix(&t.hm, 10)));
        h.push_str(&format!("\n{}", star));
        h.push_str(&format!("\n{}{}len2{}", bar, " ".repeat(9), ffmt::i(t.len2, 10)));
        h.push_str(&format!("\n      *       thermal       *{}idpni{}", " ".repeat(8), ffmt::i(t.idpni, 10)));
        h.push_str(&format!("\n{}{}nil{}", bar, " ".repeat(10), ffmt::i(t.nil, 10)));
        h.push_str(&format!("\n      *   ace format file   *{}nieb{}", " ".repeat(9), ffmt::i(t.nieb, 10)));
        h.push_str(&format!("\n{}{}idpnc{}", bar, " ".repeat(8), ffmt::i(t.idpnc, 10)));
        h.push_str(&format!("\n      *     processed by    *{}ncl{}", " ".repeat(10), ffmt::i(t.ncl, 10)));
        h.push_str(&format!("\n{}{}ifeng{}", bar, " ".repeat(8), ffmt::i(t.ifeng, 10)));
        h.push_str(&format!("\n      *        njoy         *{}ncli{}", " ".repeat(9), ffmt::i(t.ncli, 10)));
        h.push_str(&format!("\n{}", bar));
        h.push_str(&format!("\n{}{}itie{}", star, " ".repeat(9), ffmt::i(t.itie, 10)));
        h.push_str(&format!("\n{}itix{}", s38, ffmt::i(t.itix, 10)));
        h.push_str(&format!("\n{}itxe{}", s38, ffmt::i(t.itxe, 10)));
        h.push_str(&format!("\n{}itce{}", s38, ffmt::i(t.itce, 10)));
        h.push_str(&format!("\n{}itcx{}", s38, ffmt::i(t.itcx, 10)));
        h.push_str(&format!("\n{}itca{}", s38, ffmt::i(t.itca, 10)));
        h.push_str(&format!("\n{}itcei{}", " ".repeat(37), ffmt::i(t.itcei, 10)));
        h.push_str(&format!("\n{}itcxi{}", " ".repeat(37), ffmt::i(t.itcxi, 10)));
        h.push_str(&format!("\n{}itcai{}\n", " ".repeat(37), ffmt::i(t.itcai, 10)));
        h.push_str(&format!("\n{}nie{}", " ".repeat(39), ffmt::i(nie, 10)));
        h.push_str(&format!("\n{}nee{}", " ".repeat(39), ffmt::i(nee, 10)));
        h.push_str(&format!("\n{}neei{}\n\n", s38, ffmt::i(neei, 10)));
        h.push_str(&format!("\n      hk---{}", fix(hk, 70)));
        c.io.so(&h);

        //--print inelastic data
        let mut loc = itxe - 1;
        if ifeng > 1 {
            loc += 2 * nie;
        }
        let ne = nie;
        let mut lines = 0;
        for i in 1..=ne {
            let (nang, nbini) = if ifeng <= 1 { (nil + 1, nieb) } else { (nil - 1, nint(xss[itxe - 1 + ne + i])) };
            let nln = ((nang + 7) / 8) * nbini;
            let lim = if ifeng <= 1 {
                if nang > 8 {
                    9
                } else {
                    nang + 1
                }
            } else if nang > 8 {
                11
            } else {
                nang + 3
            };
            let lim1 = lim + 1;
            if i == 1 {
                c.io.so("\n inelastic data - equally probable angles\n ----------------------------------------\n");
                lines = 4;
            } else if (lines + nln + 4) > 58 {
                c.io.so("1");
                lines = 1;
            }
            c.io.so(&format!(
                "\n      incident energy = {}        cross section = {}",
                ffmt::e1p(xss[itie + i], 13, 6),
                ffmt::e1p(xss[itie + ne + i], 13, 6)
            ));
            c.io.so(&format!("      num of e-prime {}", ffmt::i(nbini, 5)));
            if ifeng <= 1 {
                c.io.so(&format!(
                    "\n         exit energy     cosines\n         -----------    {}",
                    "------------".repeat(8)
                ));
            } else {
                c.io.so(&format!(
                    "\n         exit energy        pdf           cdf          cosines\n         -----------    -----------   ------------    {}",
                    "------------".repeat(8)
                ));
            }
            lines += 4;
            for _ in 1..=nbini {
                if ifeng <= 1 {
                    let mut s = format!("       {}", ffmt::e1p(xss[1 + loc], 13, 6));
                    if lim >= 2 {
                        s.push(' ');
                    }
                    for k in 2..=lim {
                        s.push_str(&ffmt::f(xss[k + loc], 12, 6));
                    }
                    c.io.so(&s);
                    if nang > 8 {
                        f12_lines(c, xss, loc, lim1, nang + 1, 21);
                    }
                } else {
                    let mut s = format!("       {}", ffmt::e1p(xss[1 + loc], 13, 6));
                    if lim >= 2 {
                        s.push_str(&ffmt::e1p(xss[2 + loc], 15, 6));
                    }
                    if lim >= 3 {
                        s.push_str(&ffmt::e1p(xss[3 + loc], 15, 6));
                    }
                    if lim >= 4 {
                        s.push(' ');
                    }
                    for k in 4..=lim {
                        s.push_str(&ffmt::f(xss[k + loc], 12, 6));
                    }
                    c.io.so(&s);
                    if nang > 8 {
                        f12_lines(c, xss, loc, lim1, nang + 3, 51);
                    }
                }
                if ifeng <= 1 {
                    loc += nang + 1;
                } else {
                    loc += nang + 3;
                }
            }
            lines += nln;
        }

        //--check for elastic data
        if idpnc == 0 {
            return;
        }

        if idpnc == 4 || idpnc == 5 {
            c.io.so(&format!(
                "1\n coherent elastic data - bragg edges and cumulative intensity\n {}",
                "-".repeat(60)
            ));
            let mut ncol = (nee + 49) / 50;
            let npg = (ncol + 3) / 4;
            let mut ipg = 0;
            let mut indx = itce + 1;
            while ipg < npg {
                ipg += 1;
                if ipg > 1 {
                    c.io.so("1");
                }
                let mut mcol = ncol;
                if mcol > 4 {
                    mcol = 4;
                }
                ncol -= mcol;
                // (/4(9x,a10,5x,a7,1x)): the 1x at the end is not written
                let mut s = String::new();
                for j in 1..=mcol {
                    s.push_str("         bragg edge     e*cross");
                    if j < mcol {
                        s.push(' ');
                    }
                }
                c.io.so(&format!("\n{}", s));
                let mut s = "     ".to_string();
                for j in 1..=mcol {
                    s.push_str("i     energy       section");
                    if j < mcol {
                        s.push_str("      ");
                    }
                }
                c.io.so(&s);
                c.io.so(&" ".repeat(32 * mcol as usize));
                let mut ifini = 0;
                let mut i = 0;
                let mut ind = [0i32; 4];
                let mut b = [0f64; 4];
                let mut cc = [0f64; 4];
                while i < 50 && ifini == 0 {
                    i += 1;
                    for j in 0..mcol.min(4) as usize {
                        let o = 50 * j as i32;
                        ind[j] = indx + o - itce;
                        b[j] = xss[indx + o];
                        cc[j] = xss[indx + nee + o];
                    }
                    let mut s = String::new();
                    for j in 0..mcol as usize {
                        s.push_str(&ffmt::i(ind[j], 6));
                        s.push_str(&ffmt::e1p(b[j], 13, 4));
                        s.push_str(&ffmt::e1p(cc[j], 13, 4));
                    }
                    c.io.so(&s);
                    indx += 1;
                    if ipg >= npg {
                        if indx - itce > nee {
                            ifini = 1;
                        }
                        if ifini != 1 {
                            if (indx - itce + (mcol - 1) * 50) > nee {
                                mcol -= 1;
                            }
                            if mcol == 0 {
                                ifini = 1;
                            }
                        }
                    }
                }
                if ifini == 0 {
                    indx = itce + 1 + 200 * ipg;
                }
            }
        }

        //--print incoherent elastic data
        if idpnc == 3 || idpnc == 5 {
            let (start, middle, nea) = if idpnc == 5 { (itcei, itcai, ncli + 1) } else { (itce, itca, ncl + 1) };
            c.io.so(&format!("1\n incoherent elastic data - equally probable angles\n {}\n", "-".repeat(49)));
            let head = "\n         incident         cross\n    i     energy         section                         angles";
            c.io.so(head);
            let mut lines = 7;
            let nln = (nea + 8) / 9;
            let lim = if nea > 8 { 8 } else { nea };
            let lim1 = lim + 1;
            let mut loc = middle - 1;
            for i in 1..=neei {
                if (lines + nln) > 58 {
                    c.io.so("1");
                    c.io.so(head);
                    lines = 4;
                }
                let mut s = format!(
                    "\n  {} {}   {}",
                    ffmt::i(i, 3),
                    ffmt::e1p(xss[start + i], 12, 4),
                    ffmt::e1p(xss[start + neei + i], 12, 4)
                );
                if lim >= 1 {
                    s.push_str("   ");
                }
                for j in 1..=lim {
                    s.push_str(&ffmt::f(xss[loc + j], 10, 4));
                }
                c.io.so(&s);
                if nea > 8 {
                    let v: Vec<f64> = (lim1..=nea).map(|j| xss[loc + j]).collect();
                    for ch in v.chunks(8) {
                        let s: String = ch.iter().map(|&x| ffmt::f(x, 10, 4)).collect();
                        c.io.so(&format!("{}{}", " ".repeat(36), s));
                    }
                }
                loc += nea;
                lines += nln;
            }
        }
    }

    /// `throut`: write thermal ACE data to output and directory files.
    fn throut(
        &mut self,
        c: &mut Ctx,
        xss: &RV,
        itype: i32,
        nout: i32,
        ndir: i32,
        mcnpx: i32,
        hk: &str,
        izn: &[i32; 16],
        awn: &[f64; 16],
    ) {
        let ner = 1;
        let nbw = 1;
        let n_hz = if mcnpx == 0 { 10 } else { 13 };

        //--open ace file
        if itype == 1 {
            c.openz(nout, 1);
        }
        if itype == 2 {
            c.openz(-nout, 1);
        }
        let (mut lrec, mut nern) = (0, 0);

        //--branch according to ace file type
        if itype == 1 {
            //--write type-1 header block
            let t = &self.th;
            let l1 = format!(
                "{}{} {} {}",
                &fix(&t.hz, 13)[..n_hz],
                ffmt::f(t.aw0, 12, 6),
                ffmt::e1p(t.tz, 11, 4),
                fix(&t.hd, 10)
            );
            c.io.write_line(nout, &l1);
            c.io.write_line(nout, &format!("{}{}", fix(hk, 70), fix(&t.hm, 10)));
            write_izaw(c, nout, izn, awn);
            write_ints(c, nout, &t.ints());
            let (itie, itxe, itce, itca, itcei, itcai) = (t.itie, t.itxe, t.itce, t.itca, t.itcei, t.itcai);
            let (ifeng, nieb, nil, ncl, ncli) = (t.ifeng, t.nieb, t.nil, t.ncl, t.ncli);

            //--itie block
            let mut l = 1;
            self.advance_to_locator(c, xss, nout, &mut l, itie);
            let ne = nint(xss[l]);
            self.write_integer(c, xss, nout, &mut l);
            self.write_real_list(c, xss, nout, &mut l, 2 * ne);

            //--itxe block
            self.advance_to_locator(c, xss, nout, &mut l, itxe);
            if ifeng <= 1 {
                self.write_real_list(c, xss, nout, &mut l, ne * nieb * (nil + 2));
            } else {
                let mut locator = 1;
                self.write_integer_list(c, xss, nout, &mut l, 2 * ne);
                for i in 1..=ne {
                    let loc = nint(xss[itxe + locator - 1]) + 1;
                    self.advance_to_locator(c, xss, nout, &mut l, loc);
                    let nprime = nint(xss[itxe + ne + i - 1]);
                    self.write_real_list(c, xss, nout, &mut l, nprime * (nil + 2));
                    locator += 1;
                }
            }

            //--itce block
            // nexe is unset when there is no itce block
            let mut nexe = 0;
            if itce != 0 {
                self.advance_to_locator(c, xss, nout, &mut l, itce);
                let ne = nint(xss[l]);
                nexe = ne;
                self.write_integer(c, xss, nout, &mut l);
                self.write_real_list(c, xss, nout, &mut l, 2 * ne);
            }

            //--itca block
            if itca != 0 {
                self.advance_to_locator(c, xss, nout, &mut l, itca);
                let n = nexe * (ncl + 1);
                for _ in 1..=n {
                    self.typen(c, xss, l, nout, 2);
                    l += 1;
                }
            }

            //--itcei block
            if itcei != 0 {
                self.advance_to_locator(c, xss, nout, &mut l, itcei);
                let ne = nint(xss[l]);
                nexe = ne;
                self.write_integer(c, xss, nout, &mut l);
                self.write_real_list(c, xss, nout, &mut l, 2 * ne);
            }

            //--itcai block
            if itcai != 0 {
                self.advance_to_locator(c, xss, nout, &mut l, itcai);
                let n = nexe * (ncli + 1);
                for _ in 1..=n {
                    self.typen(c, xss, l, nout, 2);
                    l += 1;
                }
            }

            //--finished
            self.typen(c, xss, l, nout, 3);
            c.closz(nout);

        //--write ace file in type 2 format
        } else if itype == 2 {
            let t = &self.th;
            let mut r = RecW::new();
            wr_chars(&mut r, &fix(&t.hz, 13)[..n_hz]);
            r.r(t.aw0).r(t.tz);
            wr_chars(&mut r, &fix(&t.hd, 10));
            wr_chars(&mut r, &fix(hk, 70));
            wr_chars(&mut r, &fix(&t.hm, 10));
            for i in 0..16 {
                r.i(izn[i]).r(awn[i]);
            }
            for v in t.ints() {
                r.i(v);
            }
            c.io.write_rec(nout, r);
            let mut ll = 0;
            let mut nn = t.len2;
            while nn > 0 {
                let mut n = nn;
                if n > ner {
                    n = ner;
                }
                let mut r = RecW::new();
                for i in 1..=n {
                    r.r(xss[ll + i]);
                }
                c.io.write_rec(nout, r);
                ll += n;
                nn -= n;
            }
            lrec = ner * nbw;
            nern = ner;
            c.closz(-nout);
        }
        let t = &self.th;
        c.openz(ndir, 1);
        let s = format!(
            "{}{} filename route{} 1 {}{}{}{}",
            &fix(&t.hz, 13)[..n_hz],
            ffmt::f(t.aw0, 12, 6),
            ffmt::i(itype, 2),
            ffmt::i(t.len2, 9),
            ffmt::i(lrec, 6),
            ffmt::i(nern, 6),
            ffmt::e1p(t.tz, 10, 3)
        );
        c.io.write_line(ndir, &s);
        c.closz(ndir);
    }

    /// `tplots`: standard plots of a thermal ACE file (VIEWR input).
    fn tplots(&mut self, c: &mut Ctx, xss: &RV, nout: i32, hk: &str) {
        let t = &self.th;
        let (itie, itxe, itce, itcei, itca, itcai) = (t.itie, t.itxe, t.itce, t.itcei, t.itca, t.itcai);
        let (idpnc, ifeng, nil, nieb, ncl, ncli) = (t.idpnc, t.ifeng, t.nil, t.nieb, t.ncl, t.ncli);
        let big = 1.0e10;
        let ten = 10.0f64;
        let scale = 1.0e6;
        let one = 1.0;
        let q = "'";
        let w = |c: &mut Ctx, s: &str| c.io.write_line(nout, s);
        let p2 = |a: f64, b: f64| format!("{}{}/", ffmt::e1p(a, 14, 6), ffmt::e1p(b, 14, 6));
        let p3 = |a: f64, b: f64, d: f64| format!("{}{}{}/", ffmt::e1p(a, 12, 3), ffmt::e1p(b, 12, 3), ffmt::e1p(d, 12, 3));

        //--colored pages
        let ipcol = 2;
        let iwcol = 3;

        //--start the viewr input text
        c.openz(nout, 1);
        w(c, &format!("1 2 .30{}/", ffmt::i(ipcol, 3)));
        let nie = nint(xss[itie]);
        let mut nee = 0;
        let mut neei = 0;
        if itce > 0 {
            nee = nint(xss[itce]);
        }
        if itcei > 0 {
            neei = nint(xss[itcei]);
        }
        // interpolate in a table of n points (e at base+j, y at base+n+j)
        let terp = |e: f64, base: i32, n: i32, y: &mut f64| {
            let mut j = 0;
            while j < n {
                j += 1;
                let e1 = xss[base + j];
                let x1 = xss[base + n + j];
                let e2 = xss[base + j + 1];
                let x2 = xss[base + n + j + 1];
                if e >= e1 && e <= e2 {
                    *y = x1 + (e - e1) * (x2 - x1) / (e2 - e1);
                }
            }
        };

        //--plot log-log total, inelastic, and elastic (if present)
        let mut xmin = big;
        let mut xmax = 0.0;
        let mut ymin = big;
        let mut ymax = -big;
        let mut xielas = 0.0f64;
        let mut xn = 0.0f64;
        for i in 1..=nie {
            let e = xss[itie + i];
            let xnelas = xss[itie + nie + i];
            if e < xmin {
                xmin = e;
            }
            if e > xmax {
                xmax = e;
            }
            if xnelas < ymin {
                ymin = xnelas;
            }
            if xnelas > ymax {
                ymax = xnelas;
            }
            if idpnc != 0 {
                let mut j = 0;
                let mut xelas = 0.0;
                xielas = 0.0;
                while j < nee {
                    j += 1;
                    let e1 = xss[itce + j];
                    let mut x1 = xss[itce + nee + j];
                    if idpnc == 4 || idpnc == 5 {
                        x1 = x1 / e1;
                    }
                    let e2 = xss[itce + j + 1];
                    let mut x2 = xss[itce + nee + j + 1];
                    if idpnc == 4 || idpnc == 5 {
                        x2 = x2 / e2;
                    }
                    if e >= e1 && e <= e2 {
                        xelas = x1 + (e - e1) * (x2 - x1) / (e2 - e1);
                        if xelas < ymin {
                            ymin = xelas;
                        }
                        if xelas > ymax {
                            ymax = xelas;
                        }
                    }
                }
                if idpnc == 5 {
                    let mut j = 0;
                    while j < neei {
                        j += 1;
                        let e1 = xss[itcei + j];
                        let x1 = xss[itcei + neei + j];
                        let e2 = xss[itcei + j + 1];
                        let x2 = xss[itcei + neei + j + 1];
                        if e >= e1 && e <= e2 {
                            xielas = x1 + (e - e1) * (x2 - x1) / (e2 - e1);
                            if xielas < ymin {
                                ymin = xielas;
                            }
                            if xielas > ymax {
                                ymax = xielas;
                            }
                        }
                    }
                }
                if xelas > 0.0 {
                    let tot = xnelas + xelas + xielas;
                    if tot < ymin {
                        ymin = tot;
                    }
                    if tot > ymax {
                        ymax = tot;
                    }
                }
            }
        }
        ascll(&mut xmin, &mut xmax, false);
        if ymin < ymax / scale {
            ymin = ymax / scale;
        }
        ascll(&mut ymin, &mut ymax, false);
        w(c, &format!("1{}/", ffmt::i(iwcol, 3)));
        let mut it = 1;
        let hb = fix(hk, 70);
        for (i, ch) in hb.bytes().enumerate() {
            if ch != b' ' {
                it = i + 1;
            }
        }
        let hkt = &hb[..it];
        w(c, &format!("{q}<{hkt}>{q}/"));
        w(c, &format!("{q}<t>hermal cross sections{q}/"));
        let xtag = 2.0 * xmin;
        let mut ytag = 7.0 * ymin.log10() / 10.0 + 3.0 * ymax.log10() / 10.0;
        ytag = ten.powf(ytag);
        w(c, &format!("4 0 2 1{}{}/", ffmt::e(xtag, 12, 4), ffmt::e(ytag, 12, 4)));
        w(c, &p3(xmin, xmax, one));
        w(c, &format!("{q}<e>nergy (<m>e<v>){q}/"));
        w(c, &p3(ymin, ymax, one));
        w(c, &format!("{q}<c>ross section (barns){q}/"));
        w(c, "/");
        w(c, "0 0 0 1/");
        w(c, &format!("{q}inelastic{q}/"));
        w(c, "0/");
        for i in 1..=nie {
            w(c, &p2(xss[itie + i], xss[itie + nie + i]));
        }
        w(c, "/");
        if idpnc != 0 {
            w(c, "2/");
            w(c, "/");
            w(c, "0 0 0 2/");
            if idpnc == 3 {
                w(c, &format!("{q}incoherent elastic{q}/"));
            } else {
                w(c, &format!("{q}coherent elastic{q}/"));
            }
            w(c, "0/");
            let mut e = 0.0;
            if idpnc == 4 || idpnc == 5 {
                e = xss[itce + 1];
                let mut xs = xss[itce + nee + 1] / e;
                xs = xs / 100.0;
                w(c, &p2(e, xs));
            }
            for i in 1..=nee {
                e = xss[itce + i];
                let mut xs = xss[itce + nee + i];
                if idpnc == 4 || idpnc == 5 {
                    xs = xs / e;
                }
                w(c, &p2(e, xs));
                if (idpnc == 4 || idpnc == 5) && i < nee {
                    e = xss[itce + i + 1];
                    let xs = xss[itce + nee + i] / e;
                    w(c, &p2(e, xs));
                }
            }
            if idpnc == 4 || idpnc == 5 {
                for _ in 1..=25 {
                    e = e + e / 10.0;
                    if e > xmax {
                        break;
                    }
                    let xs = xss[itce + 2 * nee] / e;
                    w(c, &p2(e, xs));
                }
            }
            w(c, "/");
            if idpnc == 5 {
                w(c, "3/");
                w(c, "/");
                w(c, "0 0 0 3/");
                w(c, &format!("{q}incoherent elastic{q}/"));
                w(c, "0/");
                for i in 1..=neei {
                    w(c, &p2(xss[itcei + i], xss[itcei + neei + i]));
                }
                w(c, "/");
                w(c, "4/");
            } else {
                w(c, "3/");
            }
            w(c, "/");
            w(c, "/");
            w(c, &format!("{q}total{q}/"));
            w(c, "0/");
            let mut i = 0;
            let mut idone = 0;
            e = 0.0;
            while idone == 0 && i < nee {
                i += 1;
                e = xss[itie + i];
                if e >= xss[itce + 1] {
                    idone = 1;
                } else {
                    xn = xss[itie + nie + i];
                    if idpnc == 5 {
                        terp(e, itcei, neei, &mut xielas);
                    }
                    let tot = xn + xielas;
                    w(c, &p2(e, tot));
                }
            }
            if idpnc == 4 || idpnc == 5 {
                let e = xss[itce + 1];
                terp(e, itie, nie, &mut xn);
                if idpnc == 5 {
                    terp(e, itcei, neei, &mut xielas);
                }
                let tot = xn + xielas;
                w(c, &p2(e, tot));
            }
            for i in 1..=nee {
                e = xss[itce + i];
                let mut xs = xss[itce + nee + i];
                xn = 0.0;
                xielas = 0.0;
                if idpnc == 4 || idpnc == 5 {
                    xs = xs / e;
                }
                terp(e, itie, nie, &mut xn);
                if idpnc == 5 {
                    terp(e, itcei, neei, &mut xielas);
                }
                let tot = xs + xn + xielas;
                w(c, &p2(e, tot));
                if i < nee && (idpnc == 4 || idpnc == 5) {
                    e = xss[itce + i + 1];
                    let xs = xss[itce + nee + i] / e;
                    terp(e, itie, nie, &mut xn);
                    if idpnc == 5 {
                        terp(e, itcei, neei, &mut xielas);
                    }
                    let tot = xs + xn + xielas;
                    w(c, &p2(e, tot));
                }
            }
            if idpnc == 4 || idpnc == 5 {
                for _ in 1..=25 {
                    e = e + e / 10.0;
                    if e > xmax {
                        break;
                    }
                    let xs = xss[itce + 2 * nee] / e;
                    terp(e, itie, nie, &mut xn);
                    if idpnc == 5 {
                        terp(e, itcei, neei, &mut xielas);
                    }
                    let tot = xs + xn + xielas;
                    w(c, &p2(e, tot));
                }
            }
            if idpnc == 5 {
                for i in 1..=neei {
                    if e < xss[itcei + i] {
                        e = xss[itcei + i];
                        xielas = xss[itcei + neei + i];
                        terp(e, itie, nie, &mut xn);
                        let tot = xn + xielas;
                        w(c, &p2(e, tot));
                    }
                }
            }
            w(c, "/");
        }

        //--mubar plot
        let nang0 = if ifeng > 1 { nil - 1 } else { nil + 1 };
        // the mean cosine of incident energy i (loc advances)
        let mubar = |loc: &mut i32, nbini: i32| -> f64 {
            let nang = nang0;
            let mut ubar = 0.0f64;
            let mut sum = 0.0f64;
            if ifeng <= 1 {
                for j in 1..=nbini {
                    let wt = if ifeng == 0 {
                        1.0
                    } else if j == 1 || j == nbini {
                        1.0
                    } else if j == 2 || j == nbini - 1 {
                        4.0
                    } else {
                        10.0
                    };
                    for k in 2..=nang + 1 {
                        ubar = ubar + wt * xss[*loc + k];
                        sum = sum + wt;
                    }
                    *loc += nang + 1;
                }
            } else {
                let mut cdl = 0.0;
                *loc += nang + 3;
                for _ in 2..=nbini {
                    let p = xss[*loc + 3] - cdl;
                    for k in 1..=nang {
                        ubar = ubar + xss[*loc + 3 + k] * p / 2.0;
                        ubar = ubar + xss[*loc + 3 + k - nang - 3] * p / 2.0;
                        sum = sum + p;
                    }
                    cdl = xss[*loc + 3];
                    *loc += nang + 3;
                }
            }
            ubar / sum
        };
        let mut nbini = nieb;
        xmin = big;
        xmax = 0.0;
        ymin = big;
        ymax = -big;
        let mut loc = itxe - 1;
        if ifeng > 1 {
            loc += 2 * nie;
        }
        for i in 1..=nie {
            let e = xss[itie + i];
            if ifeng > 1 {
                nbini = nint(xss[itxe - 1 + nie + i]);
            }
            let ubar = mubar(&mut loc, nbini);
            if e < xmin {
                xmin = e;
            }
            if e > xmax {
                xmax = e;
            }
            if ubar < ymin {
                ymin = ubar;
            }
            if ubar > ymax {
                ymax = ubar;
            }
        }
        if nee > 0 {
            ymin = -1.0;
            ymax = 1.0;
        }
        ascll(&mut xmin, &mut xmax, false);
        let (mut major, mut minor) = (0, 0);
        ascle(4, &mut ymin, &mut ymax, &mut major, &mut minor);
        let ystep = (ymax - ymin) / major as f64;
        w(c, &format!("1{}/", ffmt::i(iwcol, 3)));
        w(c, &format!("{q}<{hkt}>{q}/"));
        w(c, &format!("{q}<t>hermal mubar{q}/"));
        let xtag = 2.0 * xmin;
        let ytag = 7.0 * ymin / 10.0 + 3.0 * ymax / 10.0;
        w(c, &format!("3 0 2 1{}{}/", ffmt::e(xtag, 12, 4), ffmt::e(ytag, 12, 4)));
        w(c, &p3(xmin, xmax, one));
        w(c, &format!("{q}<e>nergy (<m>e<v>){q}/"));
        w(c, &p3(ymin, ymax, ystep));
        w(c, &format!("{q}<m>ubar{q}/"));
        w(c, "/");
        w(c, "0 0 0 1/");
        w(c, &format!("{q}inelastic{q}/"));
        w(c, "0/");
        let mut loc = itxe - 1;
        if ifeng > 1 {
            loc += 2 * nie;
        }
        for i in 1..=nie {
            let e = xss[itie + i];
            if ifeng > 1 {
                nbini = nint(xss[itxe - 1 + nie + i]);
            }
            let ubar = mubar(&mut loc, nbini);
            w(c, &p2(e, ubar));
        }
        w(c, "/");
        if nee != 0 {
            if idpnc == 4 || idpnc == 5 {
                w(c, "2/");
                w(c, "/");
                w(c, "0 0 0 2/");
                w(c, &format!("{q}coherent elastic{q}/"));
                w(c, "0/");
                let mut e = xss[itce + 1];
                let ell = xss[itce + nee];
                while e <= ell {
                    let mut idone = 0;
                    let mut i = 0;
                    let mut ubar = 0.0;
                    let mut sum = 0.0;
                    let mut bl = 0.0;
                    while idone == 0 && i < nee {
                        i += 1;
                        let ei = xss[itce + i];
                        if ei > e {
                            idone = 1;
                        } else {
                            let ui = 1.0 - 2.0 * ei / e;
                            let bi = xss[itce + nee + i] - bl;
                            ubar = ubar + bi * ui / e;
                            sum = sum + bi / e;
                        }
                        bl = xss[itce + nee + i];
                    }
                    ubar = ubar / sum;
                    w(c, &p2(e, ubar));
                    e = e + e / 50.0;
                }
                w(c, "/");
            }
            if idpnc == 3 {
                w(c, "2/");
                w(c, "/");
                w(c, "0 0 0 2/");
                w(c, &format!("{q}incoherent elastic{q}/"));
                w(c, "0/");
                let mut loc = itca - 1;
                for i in 1..=nee {
                    let e = xss[itce + i];
                    let mut ubar = 0.0;
                    for j in 1..=ncl + 1 {
                        ubar = ubar + xss[loc + j] / (ncl + 1) as f64;
                    }
                    w(c, &p2(e, ubar));
                    loc += ncl + 1;
                }
                w(c, "/");
            }
            if idpnc == 5 {
                w(c, "3/");
                w(c, "/");
                w(c, "0 0 0 3/");
                w(c, &format!("{q}incoherent elastic{q}/"));
                w(c, "0/");
                let mut loc = itcai - 1;
                for i in 1..=neei {
                    let e = xss[itcei + i];
                    let mut ubar = 0.0;
                    for j in 1..=ncli + 1 {
                        ubar = ubar + xss[loc + j] / (ncli + 1) as f64;
                    }
                    w(c, &p2(e, ubar));
                    loc += ncli + 1;
                }
                w(c, "/");
            }
        }

        //--ebar plot
        let ebarf = |loc: &mut i32, nbini: i32| -> f64 {
            let nang = nang0;
            let mut ebar = 0.0f64;
            let mut sum = 0.0f64;
            if ifeng <= 1 {
                for j in 1..=nbini {
                    let eprime = xss[*loc + 1];
                    let wt = if ifeng == 0 {
                        1.0
                    } else if j == 1 || j == nbini {
                        1.0
                    } else if j == 2 || j == nbini - 1 {
                        4.0
                    } else {
                        10.0
                    };
                    ebar = ebar + wt * eprime;
                    sum = sum + wt;
                    *loc += nang + 1;
                }
            } else {
                let mut cdl = 0.0;
                let mut xl = 0.0f64;
                let mut pl = 0.0f64;
                *loc += nang + 3;
                for _ in 2..=nbini {
                    let x = xss[*loc + 1];
                    let p = xss[*loc + 2];
                    let mut u = (pl - (p - pl) * xl / (x - xl)) * (x * x - xl * xl) / 2.0
                        + ((p - pl) / (x - xl)) * (x * x * x - xl * xl * xl) / 3.0;
                    let ul = (x - xl) * (p + pl) / 2.0;
                    u = u / ul;
                    let un = xss[*loc + 3] - cdl;
                    ebar = ebar + u * un;
                    sum = sum + un;
                    xl = x;
                    pl = p;
                    cdl = xss[*loc + 3];
                    *loc += nang + 3;
                }
            }
            ebar / sum
        };
        nbini = nieb;
        xmin = big;
        xmax = 0.0;
        ymin = big;
        ymax = -big;
        let mut loc = itxe - 1;
        if ifeng > 1 {
            loc += 2 * nie;
        }
        for i in 1..=nie {
            let e = xss[itie + i];
            if ifeng > 1 {
                nbini = nint(xss[itxe - 1 + nie + i]);
            }
            let ebar = ebarf(&mut loc, nbini);
            if e < xmin {
                xmin = e;
            }
            if e > xmax {
                xmax = e;
            }
            if ebar < ymin {
                ymin = ebar;
            }
            if ebar > ymax {
                ymax = ebar;
            }
        }
        ascll(&mut xmin, &mut xmax, false);
        ascll(&mut ymin, &mut ymax, false);
        if ymin < ymax / scale {
            ymin = ymax / scale;
        }
        w(c, &format!("1{}/", ffmt::i(iwcol, 3)));
        w(c, &format!("{q}<{hkt}>{q}/"));
        w(c, &format!("{q}<t>hermal ebar{q}/"));
        let xtag = 2.0 * xmin;
        let mut ytag = 2.0 * ymin.log10() / 10.0 + 8.0 * ymax.log10() / 10.0;
        ytag = ten.powf(ytag);
        w(c, &format!("4 0 2 1{}{}/", ffmt::e(xtag, 12, 4), ffmt::e(ytag, 12, 4)));
        w(c, &p3(xmin, xmax, one));
        w(c, &format!("{q}<e>nergy (<m>e<v>){q}/"));
        w(c, &p3(ymin, ymax, one));
        w(c, &format!("{q}<e>bar (<m>e<v>){q}/"));
        w(c, "/");
        w(c, "0 0 0 1/");
        w(c, &format!("{q}inelastic{q}/"));
        w(c, "0/");
        let mut loc = itxe - 1;
        if ifeng > 1 {
            loc += 2 * nie;
        }
        for i in 1..=nie {
            let e = xss[itie + i];
            if ifeng > 1 {
                nbini = nint(xss[itxe - 1 + nie + i]);
            }
            let ebar = ebarf(&mut loc, nbini);
            w(c, &p2(e, ebar));
        }
        w(c, "/");
        if ifeng <= 1 {
            w(c, "99/");
            return;
        }

        //--3-d plots of thermal inelastic distributions
        //--when continuous probability distribution option is used
        let nang = nil - 1;
        // (xmin, xmax, ymin, ymax, zmin divisor) of the four energy ranges
        let ranges = [
            (5.0 / scale / 100000.0, 0.5f32 as f64 / scale, 1.0 / scale / 100000.0, 2.0 / scale / 100.0, 1000.0),
            (2.0 / scale / 1000.0, 5.0 / scale / 10.0, 2.0 / scale / 100.0, 2.0 / scale / 10.0, 500.0),
            (2.0 / scale / 100.0, 2.0 / scale, 2.0 / scale / 10.0, 2.0 / scale, 500.0),
            (1.0 / scale / 100.0, 10.0 / scale, 2.0 / scale, 10.0 / scale, 500.0),
        ];
        for &(xmin, xmax, ymin, ymax, zdiv) in ranges.iter() {
            let mut loc = itxe - 1 + 2 * nie;
            let mut zmin = 1000.0f64;
            let mut zmax = 0.0f64;
            for ie in 1..=nie {
                let e = xss[itie + ie];
                let nbini = nint(xss[itxe - 1 + nie + ie]);
                for _ in 1..=nbini {
                    let ep = xss[loc + 1];
                    if e >= ymin && e <= ymax && ep > xmin && ep < xmax {
                        let p = xss[loc + 2];
                        if p < zmin {
                            zmin = p;
                        }
                        if p > zmax {
                            zmax = p;
                        }
                    }
                    loc += nang + 3;
                }
            }
            if zmax > 0.0 {
                zmin = zmax / zdiv;
                ascll(&mut zmin, &mut zmax, false);
                w(c, &format!("1{}/", ffmt::i(iwcol, 3)));
                w(c, &format!("{q}<{hkt}>{q}/"));
                w(c, &format!("{q}thermal inelastic{q}/"));
                w(c, "-4 2/");
                w(c, &p3(xmin, xmax, 1.0));
                w(c, &format!("{q}<s>ec. <e>nergy{q}/"));
                w(c, &p3(ymin, ymax, 1.0));
                w(c, &format!("{q}<e>nergy (<m>e<v>){q}/"));
                w(c, &p3(zmin, zmax, 1.0));
                w(c, &format!("{q}<p>rob/<m>e<v>{q}/"));
                w(c, "/");
                w(c, "10 -15 15 3.5 5.5 2.5/");
                w(c, "1/");
                let mut loc = itxe - 1 + 2 * nie;
                for ie in 1..=nie {
                    let e = xss[itie + ie];
                    if e >= ymin && e <= ymax {
                        w(c, &format!("{}/", ffmt::e1p(e, 14, 6)));
                    }
                    let nbini = nint(xss[itxe - 1 + nie + ie]);
                    for _ in 1..=nbini {
                        let ep = xss[loc + 1];
                        let mut p = xss[loc + 2];
                        if p < zmin {
                            p = zmin;
                        }
                        if e >= ymin && e <= ymax && ep > xmin && ep <= xmax {
                            w(c, &p2(ep, p));
                        }
                        loc += nang + 3;
                    }
                    if e >= ymin && e <= ymax {
                        w(c, "/");
                    }
                }
                w(c, "/");
            }
        }

        // plot angle-energy distribution for several incident energies
        let mut ie = 19;
        let iskip = (nie - ie) / 4;
        if iskip <= 0 && ie < nie {
            // the Fortran loop never ends here
            fatal_runtime("acer: tplots does not end (nie from 20 to 22)");
        }
        // one cosine bin: the limits and the probability density
        let bins = |loc: i32| -> Vec<(f64, f64, f64)> {
            let mut v = Vec::new();
            let mut ul = -1.0f64;
            for k in 1..=nang {
                let u = xss[loc + 3 + k];
                let mut un = if k < nang { (u + xss[loc + 3 + k + 1]) / 2.0 } else { 1.0 };
                if k == 1 && u - ul > 5.0 * (un - u) {
                    ul = u - 3.0 * (un - u);
                }
                if k == nang && un - u > 5.0 * (u - ul) {
                    un = u + 3.0 * (u - ul);
                }
                let mut p = 1.0f64;
                p = p / nang as f64;
                if un != ul {
                    p = p / (un - ul);
                }
                v.push((ul, u, p));
                if k == nang {
                    v.push((un, 0.0, 0.0));
                }
                ul = un;
            }
            v
        };
        while ie < nie {
            let mut loc = nint(xss[itxe - 1 + ie]);
            let nbini = nint(xss[itxe - 1 + nie + ie]);
            let mut zmin = 1.0f64;
            zmin = zmin / 100.0;
            let zmax = 10.0;
            let mut ymin = 10.0f64;
            let mut ymax = 1.0 / scale / 10000000.0;
            let xmin = -1.0;
            let xmax = 1.0;
            let mut epl = 0.0f64;
            loc += nang + 3;
            for _ in 2..=nbini - 1 {
                let ep = (xss[loc + 1] + epl) / 2.0;
                if xss[loc + 1] > epl {
                    if ep < ymin {
                        ymin = ep;
                    }
                    if ep > ymax {
                        ymax = ep;
                    }
                    epl = xss[loc + 1];
                }
                loc += nang + 3;
            }
            ascll(&mut ymin, &mut ymax, false);
            w(c, &format!("1{}/", ffmt::i(iwcol, 3)));
            w(c, &format!("{q}<{hkt}>{q}/"));
            w(c, &format!("{q}thermal inelastic for e={} MeV{q}/", ffmt::e1p(xss[itie + ie], 10, 3)));
            w(c, "-2 2/");
            w(c, &p3(xmin, xmax, 0.5));
            w(c, &format!("{q}<c>osine{q}/"));
            w(c, &p3(ymin, ymax, 1.0));
            w(c, &format!("{q}<s>ec. <e>nergy{q}/"));
            w(c, &p3(zmin, zmax, 1.0));
            w(c, &format!("{q}<p>rob/cosine{q}/"));
            w(c, "/");
            w(c, "10 -15 15 3.5 5.5 2.5/");
            w(c, "1/");
            let mut loc = nint(xss[itxe - 1 + ie]);
            let skip = 1.0 + (ymax / ymin).log10() / 60.0;
            let mut epl = 0.0f64;
            loc += nang + 3;
            for j in 2..=nbini - 1 {
                let ep = (xss[loc + 1] + epl) / 2.0;
                if xss[loc + 1] > epl && (j == 2 || ep > skip * epl) {
                    w(c, &format!("{}/", ffmt::e1p(ep, 14, 6)));
                    w(c, &p2(-1.0, zmin));
                    let v = bins(loc);
                    for (k, &(ul, u, p)) in v.iter().enumerate() {
                        let k = k as i32 + 1;
                        if k > nang {
                            // the upper limit of the last bin
                            w(c, &p2(ul, zmin));
                            break;
                        }
                        if k == 1 {
                            w(c, &p2(ul, zmin));
                        }
                        w(c, &p2(u, p));
                    }
                    w(c, &p2(1.0, zmin));
                    w(c, "/");
                    epl = xss[loc + 1];
                }
                loc += nang + 3;
            }
            w(c, "/");
            ie += iskip;
        }

        w(c, "99/");
    }
}

/// `(nx,8f12.6)` of `xss(loc+lim1..loc+last)`, 8 to a line.
fn f12_lines(c: &mut Ctx, xss: &RV, loc: i32, lim1: i32, last: i32, nx: usize) {
    let v: Vec<f64> = (lim1..=last).map(|k| xss[loc + k]).collect();
    for ch in v.chunks(8) {
        let s: String = ch.iter().map(|&x| ffmt::f(x, 12, 6)).collect();
        c.io.so(&format!("{}{}", " ".repeat(nx), s));
    }
}

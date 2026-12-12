//! `acedo`: ACE dosimetry data (`iopt=3`) and the dosimetry fix path.

use super::acecm::{fix, len_trim, mtname};
use super::{rd_a, rd_f, rd_i, wr_chars, Acer};
use crate::endf::Ctx;
use crate::farr::RV;
use crate::ffmt;
use crate::fio::{fatal_runtime, RecW};
use crate::fmath::nint;
use crate::util::dater;
use crate::util::physics::BK;

/// The module variables of `acedo` (they keep their values from one ACER
/// run to the next).
#[derive(Default)]
pub struct Dos {
    awi: f64,
    izai: i32,
    hz: String,
    hd: String,
    hm: String,
    aw0: f64,
    tz: f64,
    len2: i32,
    za: i32,
    nxs3: i32,
    ntr: i32,
    nxsd: [i32; 12],
    lone: i32,
    jxs2: i32,
    mtr: i32,
    jxs4: i32,
    jxs5: i32,
    lsig: i32,
    sigd: i32,
    jxsd: [i32; 14],
    end: i32,
    jxsd2: [i32; 10],
}

impl Dos {
    pub fn new() -> Dos {
        Dos {
            // an unset module variable: gfortran gives zero bytes
            hz: "\0".repeat(13),
            hd: " ".repeat(10),
            hm: " ".repeat(10),
            ..Default::default()
        }
    }

    /// The 48 integers of the nxs and jxs blocks, in file order.
    fn ints(&self) -> Vec<i32> {
        let mut v = vec![self.len2, self.za, self.nxs3, self.ntr];
        v.extend_from_slice(&self.nxsd);
        v.extend_from_slice(&[self.lone, self.jxs2, self.mtr, self.jxs4, self.jxs5, self.lsig, self.sigd]);
        v.extend_from_slice(&self.jxsd);
        v.push(self.end);
        v.extend_from_slice(&self.jxsd2);
        v
    }

    fn set_ints(&mut self, v: &[i32]) {
        self.len2 = v[0];
        self.za = v[1];
        self.nxs3 = v[2];
        self.ntr = v[3];
        self.nxsd.copy_from_slice(&v[4..16]);
        self.lone = v[16];
        self.jxs2 = v[17];
        self.mtr = v[18];
        self.jxs4 = v[19];
        self.jxs5 = v[20];
        self.lsig = v[21];
        self.sigd = v[22];
        self.jxsd.copy_from_slice(&v[23..37]);
        self.end = v[37];
        self.jxsd2.copy_from_slice(&v[38..48]);
    }
}

const EMEV: f64 = 1.0e6;

impl Acer {
    /// Read one TAB1 record (with its continuation pages) into `scr`, as
    /// `acedos` does (`tmpscr`, then `moreio` into `scr`).
    fn dos_tab1(&mut self, c: &mut Ctx, nin: i32, scr: &mut RV, nwscr: &mut i32, what: &str) {
        let npage = c.npage;
        let mut tmpscr = RV::new((npage + 46) as usize);
        let mut jscr = 1;
        let (mut nb, mut nw) = (0, 0);
        c.tab1io(nin, 0, 0, &mut tmpscr.at(jscr), &mut nb, &mut nw);
        if nb > *nwscr {
            *nwscr = nb + nw + 1;
            *scr = RV::new(*nwscr as usize + npage as usize + 50);
        }
        for i in 1..=nw {
            scr[i] = tmpscr[i];
        }
        jscr += nw;
        if jscr > *nwscr {
            c.error("acedos", what, " ");
        }
        while nb != 0 {
            c.moreio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
            jscr += nw;
            if jscr > *nwscr {
                c.error("acedos", what, " ");
            }
        }
    }

    /// `acedos`: load dosimetry data in ACE format.
    #[allow(clippy::too_many_arguments)]
    pub fn acedos(
        &mut self,
        c: &mut Ctx,
        xss: &mut RV,
        matd: i32,
        tempd: f64,
        nin: i32,
        nace: i32,
        ndir: i32,
        itype: i32,
        iprint: i32,
        mcnpx: i32,
        suff: f64,
        izn: &[i32; 16],
        awn: &[f64; 16],
    ) {
        let d = &mut self.dos;
        d.nxs3 = 0;
        d.nxsd = [0; 12];
        d.jxs2 = 0;
        d.jxs4 = 0;
        d.jxs5 = 0;
        d.jxsd2 = [0; 10];
        // xss=0: xss is new for this run

        let mut nwscr = 250000;
        let npage = c.npage;
        let mut scr = RV::new(nwscr as usize + npage as usize + 50);
        let (mut nb, mut nw) = (0, 0);

        //--determine what endf version is being used
        c.openz(nin, 0);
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

        //--find desired temperature on endf tape
        c.repoz(nin);
        c.tpidio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        let mut temp = 0.0f64;
        // awr is an unset local when the first temperature test is false
        // (tempd near 0): gfortran -O0 gives NaN there every time
        let mut awr = f64::NAN;
        while (temp - tempd).abs() >= tempd / 100.0 + 1.0 {
            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            if c.math < 0 {
                c.error("acedos", "desired mat and temp not found.", " ");
            }
            self.dos.za = nint(scr[1]);
            awr = scr[2];
            if c.iverf >= 5 {
                c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            }
            if c.iverf == 6 {
                c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                self.dos.awi = scr[1];
                self.dos.izai = nint(scr[5] / 10.0);
            } else {
                self.dos.awi = 0.0;
                self.dos.izai = 1; // assume incident neutron if not a version 6 file
            }
            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            temp = scr[1];
            if (temp - tempd).abs() >= tempd / 100.0 + 1.0 {
                c.tomend(nin, 0, 0, &mut scr.at(1));
            }
        }

        //--locate first reaction in file 3 or file 10
        while c.mfh != 3 && c.mfh != 10 {
            c.tofend(nin, 0, 0, &mut scr.at(1));
            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            if c.mfh > 10 || c.math <= 0 {
                c.error("acedos", "no xs data for desired mat.", " ");
            }
        }

        //--define locators for dosimetry data
        let nmax = 350;
        let lone = 1;
        let mtr = lone;
        let lsig = mtr + nmax;
        let mut sigd = lsig + nmax;
        let mut l = sigd;
        let mut j = 1;
        let mut file10 = c.mfh > 3;

        if !file10 {
            //--loop over file 3 reactions on nin
            while c.mfh != 0 {
                xss[lsig - 1 + j] = l as f64;
                if c.mth != 1 {
                    xss[mtr - 1 + j] = c.mth as f64;
                    self.dos_tab1(c, nin, &mut scr, &mut nwscr, "scr array storage exceeded");
                    let nr = nint(scr[5]);
                    let ne = nint(scr[6]);
                    let intr = nint(scr[8]);
                    if nr != 1 || intr != 2 {
                        xss[l] = nr as f64;
                        l += 1;
                        for i in 1..=nr {
                            xss[l + i - 1] = scr[5 + 2 * i];
                            xss[l + nr + i - 1] = scr[6 + 2 * i];
                        }
                        l += 2 * nr;
                    } else {
                        xss[l] = 0.0;
                        l += 1;
                    }
                    xss[l] = ne as f64;
                    let mut k = 7 + 2 * nr;
                    l += 1;
                    for _ in 1..=ne {
                        xss[l] = scr[k] / EMEV;
                        xss[l + ne] = scr[k + 1];
                        l += 1;
                        k += 2;
                    }
                    l += ne;
                    j += 1;
                    if j > nmax {
                        c.error("acedos", "too many reactions", "need larger nmax");
                    }
                }
                c.tosend(nin, 0, 0, &mut scr.at(1));
                c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            }
            //--locate first reaction in file 10
            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            if !(c.mfh > 10 || c.math <= 0) {
                file10 = true;
                while c.mfh != 10 {
                    c.tofend(nin, 0, 0, &mut scr.at(1));
                    c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    if c.mfh > 10 || c.math <= 0 {
                        file10 = false;
                        break;
                    }
                }
            }
        }
        if file10 {
            // label 110: loop over reactions on nin
            while c.mfh != 0 {
                let ns = c.n1h.max(1);
                xss[lsig - 1 + j] = l as f64;
                if c.mth != 1 {
                    for is in 1..=ns {
                        self.dos_tab1(c, nin, &mut scr, &mut nwscr, "array storage exceeded");
                        let lfs = c.l2h;
                        xss[mtr - 1 + j] = (c.mth + 1000 * (10 + lfs)) as f64;
                        let nr = nint(scr[5]);
                        let ne = nint(scr[6]);
                        let intr = nint(scr[8]);
                        if nr != 1 || intr != 2 {
                            xss[l] = nr as f64;
                            l += 1;
                            for i in 1..=nr {
                                xss[l + 2 * i - 2] = scr[5 + 2 * i];
                                xss[l + 2 * i - 1] = scr[6 + 2 * i];
                            }
                            l += 2 * nr;
                        } else {
                            xss[l] = 0.0;
                            l += 1;
                        }
                        xss[l] = ne as f64;
                        let mut k = 7 + 2 * nr;
                        l += 1;
                        for _ in 1..=ne {
                            xss[l] = scr[k] / EMEV;
                            xss[l + ne] = scr[k + 1];
                            l += 1;
                            k += 2;
                        }
                        l += ne;
                        j += 1;
                        if j > nmax {
                            c.error("acedos", "too many reactions", "need larger nmax");
                        }
                        if is != ns {
                            xss[lsig - 1 + j] = l as f64;
                        }
                    }
                }
                c.tosend(nin, 0, 0, &mut scr.at(1));
                c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            }
        }
        // label 120
        let ntr = j - 1;

        //--squeeze out space in mtr and lsig
        let l1 = nint(xss[lsig]);
        let nn = l1 + mtr - 2;
        for i in 1..=ntr {
            xss[mtr + ntr - 1 + i] = xss[lsig - 1 + i] - nn as f64;
        }
        let lsig = mtr + ntr;
        let n = l - sigd;
        for i in 1..=n {
            xss[mtr + 2 * ntr - 1 + i] = xss[sigd - 1 + i];
        }
        sigd = mtr + 2 * ntr;
        let len2 = sigd + n - 1;

        //--dosimetry load is finished
        c.closz(nin);
        let d = &mut self.dos;
        d.lone = lone;
        d.mtr = mtr;
        d.lsig = lsig;
        d.sigd = sigd;
        d.ntr = ntr;
        d.len2 = len2;
        d.end = len2;
        let zaid = d.za as f64 + suff;
        d.hz = if mcnpx == 0 {
            fix(&format!("{}y", ffmt::f(zaid, 9, 2)), 13)
        } else {
            fix(&format!("{}ny ", ffmt::f(zaid, 10, 3)), 13)
        };
        d.tz = temp * BK / EMEV;
        d.hd = format!("  {}", dater());
        d.hm = format!("   mat{}", ffmt::i(matd, 4));
        d.aw0 = awr;
        let hk = self.hk.clone();
        if iprint > 0 {
            self.dosprt(c, xss, &hk);
        }
        self.dosout(c, xss, itype, nace, ndir, mcnpx, &hk, izn, awn);
    }

    /// `dosfix`: print and or edit an ACE dosimetry file.
    #[allow(clippy::too_many_arguments)]
    pub fn dosfix(
        &mut self,
        c: &mut Ctx,
        xss: &mut RV,
        itype: i32,
        nin: i32,
        nout: i32,
        ndir: i32,
        iprint: i32,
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

        //--read type 1 ace format file
        c.openz(nin, 0);
        if itype == 1 {
            let n_hz = if mcnpx == 0 { 10 } else { 13 };
            let r = c.io.read_line(nin);
            let d = &mut self.dos;
            let mut hz = fix(&d.hz, 13).into_bytes();
            hz[..n_hz].copy_from_slice(rd_a(&r, 0, n_hz).as_bytes());
            d.hz = String::from_utf8_lossy(&hz).into_owned();
            d.aw0 = rd_f(&r, n_hz, 12, 6);
            d.tz = rd_f(&r, n_hz + 13, 11, 4);
            d.hd = rd_a(&r, n_hz + 25, 10);
            let r = c.io.read_line(nin);
            hko = rd_a(&r, 0, 70);
            self.dos.hm = rd_a(&r, 70, 10);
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
            self.dos.set_ints(&v);
            let n = (self.dos.len2 + 3) / 4;
            let mut l = 0;
            for _ in 1..=n {
                let r = c.io.read_line(nin);
                for j in 1..=4 {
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
            let n_hz = if mcnpx == 0 { 10 } else { 13 };
            let d = &mut self.dos;
            let mut hz = fix(&d.hz, 13).into_bytes();
            hz[..n_hz].copy_from_slice(take(n_hz));
            d.hz = String::from_utf8_lossy(&hz).into_owned();
            d.aw0 = f64::from_le_bytes(take(8).try_into().unwrap());
            d.tz = f64::from_le_bytes(take(8).try_into().unwrap());
            d.hd = String::from_utf8_lossy(take(10)).into_owned();
            hko = String::from_utf8_lossy(take(70)).into_owned();
            d.hm = String::from_utf8_lossy(take(10)).into_owned();
            for i in 0..16 {
                izo[i] = i32::from_le_bytes(take(4).try_into().unwrap());
                awo[i] = f64::from_le_bytes(take(8).try_into().unwrap());
            }
            // len2,za,nxs3,ntr,nxsd(1:12),lone,jxs2,mtr,jxs4,jxs5,lsig,sigd,
            // jxsd(14),end,jxsd2(10): one value each for jxsd and jxsd2
            let mut gi = || i32::from_le_bytes(take(4).try_into().unwrap());
            d.len2 = gi();
            d.za = gi();
            d.nxs3 = gi();
            d.ntr = gi();
            for k in 0..12 {
                d.nxsd[k] = gi();
            }
            d.lone = gi();
            d.jxs2 = gi();
            d.mtr = gi();
            d.jxs4 = gi();
            d.jxs5 = gi();
            d.lsig = gi();
            d.sigd = gi();
            d.jxsd[13] = gi();
            d.end = gi();
            d.jxsd2[9] = gi();
            let n = (d.lone + ner - 1) / ner;
            let len2 = d.len2;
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
        let d = &mut self.dos;
        let hz = fix(&d.hz, 13);
        let (mut zaid, ht);
        if mcnpx > 0 {
            zaid = rd_f(hz.as_bytes(), 0, 10, 0);
            ht = rd_a(hz.as_bytes(), 10, 3);
        } else {
            zaid = 0.0;
            let mut h = rd_a(hz.as_bytes(), 9, 1);
            if !h.starts_with('t') {
                zaid = rd_f(hz.as_bytes(), 0, 9, 0);
                h = rd_a(hz.as_bytes(), 9, 1);
            }
            ht = h;
        }
        let ht1 = ht.chars().next().unwrap_or(' ');
        if suff >= 0.0 && ht1 != 't' {
            let iza = nint(zaid);
            zaid = iza as f64 + suff;
            d.hz = if mcnpx > 0 {
                fix(&format!("{}{}", ffmt::f(zaid, 10, 3), fix(&ht, 3)), 13)
            } else {
                fix(&format!("{}{}", ffmt::f(zaid, 9, 2), ht1), 13)
            };
        }

        //--adjust comment and (iz,aw) list
        if len_trim(&self.hk) == 0 {
            self.hk = hko;
        }
        if nxtra != 0 {
            for i in 1..=nxtra as usize {
                izn[i - 1] = izo[i - 1];
                awn[i - 1] = awo[i - 1];
            }
        }

        //--print, plot, and/or write the file.
        let hk = self.hk.clone();
        if iprint > 0 {
            self.dosprt(c, xss, &hk);
        }
        if nout > 0 {
            self.dosout(c, xss, itype, nout, ndir, mcnpx, &hk, izn, awn);
        }
    }

    /// `dosprt`: print dosimetry cross sections from data in memory.
    fn dosprt(&mut self, c: &mut Ctx, xss: &RV, hk: &str) {
        let d = &self.dos;
        let o = &mut c.io;
        o.so("1\n\n\n");
        o.so(&format!("\n{}zaid {}", " ".repeat(38), fix(&d.hz, 13)));
        o.so(&format!("      ***********************{}awr{}", " ".repeat(10), ffmt::f(d.aw0, 10, 3)));
        o.so(&format!("      *                     *{}temp{}", " ".repeat(9), ffmt::e1p(d.tz, 10, 2)));
        o.so(&format!("      *      dosimetry      *{}date{}", " ".repeat(9), fix(&d.hd, 10)));
        o.so(&format!("      *                     *{}mat{}", " ".repeat(10), fix(&d.hm, 10)));
        o.so("      *   ace format file   *");
        o.so(&format!("      *                     *{}len2{}", " ".repeat(9), ffmt::i(d.len2, 10)));
        o.so(&format!("      *     processed by    *{}za{}", " ".repeat(11), ffmt::i(d.za, 10)));
        o.so("      *                     *");
        o.so(&format!("      *        njoy         *{}ntr{}", " ".repeat(10), ffmt::i(d.ntr, 10)));
        o.so("      *                     *");
        o.so(&format!("      ***********************{}lone{}", " ".repeat(9), ffmt::i(d.lone, 10)));
        o.so(&format!("{}mtr{}", " ".repeat(39), ffmt::i(d.mtr, 10)));
        o.so(&format!("{}lsig{}", " ".repeat(38), ffmt::i(d.lsig, 10)));
        o.so(&format!("{}sigd{}\n\n", " ".repeat(38), ffmt::i(d.sigd, 10)));
        o.so(&format!("      hk>>> {}", fix(hk, 70)));

        //--print sigd block
        let (ntr, mtr, lsig, sigd) = (d.ntr, d.mtr, d.lsig, d.sigd);
        let izai = d.izai;
        for j in 1..=ntr {
            let mt = nint(xss[mtr - 1 + j]);
            let name = mtname(c.iverf, mt, izai);
            let mut l = nint(xss[lsig - 1 + j] + sigd as f64 - 1.0);
            let nr = nint(xss[l]);
            l += 1;
            if nr != 0 {
                let lim = 2 * nr;
                if lim > 12 {
                    // the format would start again with ' reaction mt',
                    // i6,3x,a10 and get an integer for a10
                    fatal_runtime("Fortran runtime error: Expected CHARACTER for item 15 in formatted transfer, got INTEGER");
                }
                let mut s = String::new();
                for i in 1..=lim {
                    s.push_str(&ffmt::i(nint(xss[l - 1 + i]), 6));
                }
                c.io.so(&format!("1\n\n\n reaction mt = {}   {}\n interpolation: {}", ffmt::i(mt, 6), name, s));
                l += 2 * nr;
            } else {
                c.io.so(&format!("1\n\n\n reaction mt = {}   {}\n linear interpolation", ffmt::i(mt, 6), name));
            }
            let ne = nint(xss[l]);
            l += 1;
            let mut k = 1;
            let mut line = 1;
            let mut col: [String; 6] = Default::default();
            for _ in 1..=ne {
                let e = xss[l];
                let s = xss[l + ne];
                l += 1;
                col[k - 1] = ffmt::e1p(e, 14, 4);
                col[k] = ffmt::e1p(s, 14, 4);
                k += 2;
                if k >= 7 {
                    if line == 1 {
                        c.io.so(&format!(
                            "\n {}\n {}",
                            "        energy          xsec".repeat(3),
                            "        ------          ----".repeat(3)
                        ));
                    }
                    c.io.so(&format!(" {}", col.concat()));
                    k = 1;
                    line += 1;
                }
            }
            let k = k - 1;
            if k != 0 {
                c.io.so(&format!(" {}", col[..k].concat()));
            }
        }
    }

    /// `dosout`: write out the dosimetry file.
    #[allow(clippy::too_many_arguments)]
    fn dosout(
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
        if itype == 1 {
            c.openz(nout, 1);
        }
        if itype == 2 {
            c.openz(-nout, 1);
        }
        let n_hz = if mcnpx == 0 { 10 } else { 13 };
        let (mut lrec, mut nern) = (0, 0);
        if itype == 1 {
            let d = &self.dos;
            let l1 = format!(
                "{}{} {} {}",
                &fix(&d.hz, 13)[..n_hz],
                ffmt::f(d.aw0, 12, 6),
                ffmt::e1p(d.tz, 11, 4),
                fix(&d.hd, 10)
            );
            c.io.write_line(nout, &l1);
            c.io.write_line(nout, &format!("{}{}", fix(hk, 70), fix(&d.hm, 10)));
            write_izaw(c, nout, izn, awn);
            write_ints(c, nout, &d.ints());
            let (ntr, mtr, lsig, sigd) = (d.ntr, d.mtr, d.lsig, d.sigd);

            //--mtr block
            let mut l = mtr;
            for _ in 1..=ntr {
                self.typen(c, xss, l, nout, 1);
                l += 1;
            }
            //--lsig block
            let mut l = lsig;
            for _ in 1..=ntr {
                self.typen(c, xss, l, nout, 1);
                l += 1;
            }
            //--sigd block
            let mut l = sigd;
            for _ in 1..=ntr {
                let nr = nint(xss[l]);
                self.typen(c, xss, l, nout, 1);
                l += 1;
                if nr != 0 {
                    for _ in 1..=2 * nr {
                        self.typen(c, xss, l, nout, 1);
                        l += 1;
                    }
                }
                let ne = nint(xss[l]);
                self.typen(c, xss, l, nout, 1);
                l += 1;
                for _ in 1..=2 * ne {
                    self.typen(c, xss, l, nout, 2);
                    l += 1;
                }
            }
            self.typen(c, xss, 0, nout, 3);
            c.closz(nout);
        } else {
            let d = &self.dos;
            let mut r = RecW::new();
            wr_chars(&mut r, &fix(&d.hz, 13)[..n_hz]);
            r.r(d.aw0).r(d.tz);
            wr_chars(&mut r, &fix(&d.hd, 10));
            wr_chars(&mut r, &fix(hk, 70));
            wr_chars(&mut r, &fix(&d.hm, 10));
            for i in 0..16 {
                r.i(izn[i]).r(awn[i]);
            }
            for v in d.ints() {
                r.i(v);
            }
            c.io.write_rec(nout, r);
            let mut ll = 0;
            let mut nn = d.len2;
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
        }

        //--output directory for mcnp
        let d = &self.dos;
        c.openz(ndir, 1);
        let s = format!(
            "{}{} filename route{} 1 {}{}{}{}",
            &fix(&d.hz, 13)[..n_hz],
            ffmt::f(d.aw0, 12, 6),
            ffmt::i(itype, 2),
            ffmt::i(d.len2, 8),
            ffmt::i(lrec, 6),
            ffmt::i(nern, 6),
            ffmt::e1p(d.tz, 10, 3)
        );
        c.io.write_line(ndir, &s);
        c.closz(ndir);
    }
}

/// `(4(i7,f11.0))` of the 16 (iz,aw) pairs.
pub fn write_izaw(c: &mut Ctx, nout: i32, izn: &[i32; 16], awn: &[f64; 16]) {
    for k in 0..4 {
        let mut s = String::new();
        for m in 0..4 {
            s.push_str(&ffmt::i(izn[4 * k + m], 7));
            s.push_str(&ffmt::f(awn[4 * k + m], 11, 0));
        }
        c.io.write_line(nout, &s);
    }
}

/// `(8i9)` of the nxs and jxs blocks.
pub fn write_ints(c: &mut Ctx, nout: i32, v: &[i32]) {
    for ch in v.chunks(8) {
        let s: String = ch.iter().map(|&x| ffmt::i(x, 9)).collect();
        c.io.write_line(nout, &s);
    }
}

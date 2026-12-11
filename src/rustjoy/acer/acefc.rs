//! `acefc`: the fast (continuous-energy) ACE data. This part has the
//! fix path (`acefix`), the checks (`consis`), the print (`aceprt` and
//! its parts), the output (`aceout`, `change`); the plots are in
//! `acefp.rs`.

use super::acecm::{fix, ilines, len_trim, mtname, ptitle, rows, vlines};
use super::acedo::{write_ints, write_izaw};
use super::{rd_a, rd_f, rd_i, wr_chars, Acer};
use crate::endf::Ctx;
use crate::farr::RV;
use crate::ffmt;
use crate::fio::{fatal_runtime, RecW};
use crate::fmath::{nint, sqrt};
use crate::util::sigfig;

/// The module variables of `acefc` (they keep their values from one ACER
/// run to the next).
pub struct Fc {
    pub hz: String,
    pub hd: String,
    pub hm: String,
    pub aw0: f64,
    pub tz: f64,
    // nxs block
    pub len2: i32,
    pub izaid: i32,
    pub nes: i32,
    pub ntr: i32,
    pub nr: i32,
    pub ntrp: i32,
    pub ntype: i32,
    pub ndnf: i32,
    pub is: i32,
    pub iz: i32,
    pub ia: i32,
    pub nxsd: [i32; 5],
    // jxs block
    pub esz: i32,
    pub nu: i32,
    pub mtr: i32,
    pub lqr: i32,
    pub tyr: i32,
    pub lsig: i32,
    pub sig: i32,
    pub land: i32,
    pub and: i32,
    pub ldlw: i32,
    pub dlw: i32,
    pub gpd: i32,
    pub mtrp: i32,
    pub lsigp: i32,
    pub sigp: i32,
    pub landp: i32,
    pub andp: i32,
    pub ldlwp: i32,
    pub dlwp: i32,
    pub yp: i32,
    pub fis: i32,
    pub end: i32,
    pub iurpt: i32,
    pub nud: i32,
    pub dndat: i32,
    pub ldnd: i32,
    pub dnd: i32,
    pub jxsd: [i32; 2],
    pub ptype: i32,
    pub ntro: i32,
    pub ploct: i32,
    // other module variables (set by `acetop`; zero in a fix-only run)
    pub ner: i32,
    pub nbw: i32,
    pub nbina: i32,
    pub nbinp: i32,
    pub negn: i32,
    pub egn: Vec<f64>,
    pub izai: i32,
    pub awi: f64,
}

impl Fc {
    pub fn new() -> Fc {
        Fc {
            // an unset module variable: gfortran gives zero bytes
            hz: "\0".repeat(13),
            hd: "\0".repeat(10),
            hm: "\0".repeat(10),
            aw0: 0.0,
            tz: 0.0,
            len2: 0,
            izaid: 0,
            nes: 0,
            ntr: 0,
            nr: 0,
            ntrp: 0,
            ntype: 0,
            ndnf: 0,
            is: 0,
            iz: 0,
            ia: 0,
            nxsd: [0; 5],
            esz: 0,
            nu: 0,
            mtr: 0,
            lqr: 0,
            tyr: 0,
            lsig: 0,
            sig: 0,
            land: 0,
            and: 0,
            ldlw: 0,
            dlw: 0,
            gpd: 0,
            mtrp: 0,
            lsigp: 0,
            sigp: 0,
            landp: 0,
            andp: 0,
            ldlwp: 0,
            dlwp: 0,
            yp: 0,
            fis: 0,
            end: 0,
            iurpt: 0,
            nud: 0,
            dndat: 0,
            ldnd: 0,
            dnd: 0,
            jxsd: [0; 2],
            ptype: 0,
            ntro: 0,
            ploct: 0,
            ner: 0,
            nbw: 0,
            nbina: 0,
            nbinp: 0,
            negn: 0,
            egn: Vec::new(),
            izai: 0,
            awi: 0.0,
        }
    }

    /// The 48 integers of the nxs and jxs blocks, in file order.
    pub fn ints(&self) -> Vec<i32> {
        let mut v = vec![
            self.len2, self.izaid, self.nes, self.ntr, self.nr, self.ntrp, self.ntype, self.ndnf, self.is, self.iz,
            self.ia,
        ];
        v.extend_from_slice(&self.nxsd);
        v.extend_from_slice(&[
            self.esz, self.nu, self.mtr, self.lqr, self.tyr, self.lsig, self.sig, self.land, self.and, self.ldlw,
            self.dlw, self.gpd, self.mtrp, self.lsigp, self.sigp, self.landp, self.andp, self.ldlwp, self.dlwp,
            self.yp, self.fis, self.end, self.iurpt, self.nud, self.dndat, self.ldnd, self.dnd,
        ]);
        v.extend_from_slice(&self.jxsd);
        v.extend_from_slice(&[self.ptype, self.ntro, self.ploct]);
        v
    }

    /// Set the nxs and jxs blocks from 48 integers in file order.
    pub fn set_ints(&mut self, v: &[i32]) {
        let mut it = v.iter().copied();
        let mut g = || it.next().unwrap_or(0);
        self.len2 = g();
        self.izaid = g();
        self.nes = g();
        self.ntr = g();
        self.nr = g();
        self.ntrp = g();
        self.ntype = g();
        self.ndnf = g();
        self.is = g();
        self.iz = g();
        self.ia = g();
        for k in 0..5 {
            self.nxsd[k] = g();
        }
        self.esz = g();
        self.nu = g();
        self.mtr = g();
        self.lqr = g();
        self.tyr = g();
        self.lsig = g();
        self.sig = g();
        self.land = g();
        self.and = g();
        self.ldlw = g();
        self.dlw = g();
        self.gpd = g();
        self.mtrp = g();
        self.lsigp = g();
        self.sigp = g();
        self.landp = g();
        self.andp = g();
        self.ldlwp = g();
        self.dlwp = g();
        self.yp = g();
        self.fis = g();
        self.end = g();
        self.iurpt = g();
        self.nud = g();
        self.dndat = g();
        self.ldnd = g();
        self.dnd = g();
        self.jxsd[0] = g();
        self.jxsd[1] = g();
        self.ptype = g();
        self.ntro = g();
        self.ploct = g();
    }
}

impl Default for Fc {
    fn default() -> Self {
        Self::new()
    }
}

const AWIT: [f64; 6] = [1.0e0, 0.99862e0, 1.99626e0, 2.98960e0, 2.98903e0, 3.96713e0];

/// The (izai, awi) of the particle letter of a zaid (`acefix`).
fn particle(c: &mut Ctx, ch: u8, mcnpx: i32) -> (i32, f64) {
    if mcnpx > 0 {
        match ch {
            b'p' => (0, 0.0),
            b'n' => (1, AWIT[0]),
            b'h' => (1001, AWIT[1]),
            b'd' => (1002, AWIT[2]),
            b't' => (1003, AWIT[3]),
            b's' => (2003, AWIT[4]),
            b'a' => (2004, AWIT[5]),
            _ => c.error("acefix", "problem with particle id in zaid", " "),
        }
    } else {
        match ch {
            b'p' | b'u' => (0, 0.0),
            b'c' | b't' | b'y' => (1, AWIT[0]),
            b'h' => (1001, AWIT[1]),
            b'o' => (1002, AWIT[2]),
            b'r' => (1003, AWIT[3]),
            b's' => (2003, AWIT[4]),
            b'a' => (2004, AWIT[5]),
            _ => c.error("acefix", "problem with particle id in zaid", " "),
        }
    }
}

/// `terpc`: interpolate in an mftype=12 or 16 ACE table that starts at
/// `xss(loc)`.
fn terpc(c: &Ctx, x: f64, xss: &RV, loc: i32) -> f64 {
    let a = |i: i32| xss[loc + i - 1];
    let mut y = 0.0;
    let mut i = 1;
    let m = nint(a(i));
    i += 1;
    if m != 0 {
        i += 2 * m;
    }
    let mut mm = 2;
    let mut jj = 0;
    if m > 0 {
        jj = 1;
        mm = nint(a(1 + jj + m));
    }
    let n = nint(a(i));
    for j in 1..n {
        if m > 0 && j >= nint(a(1 + jj)) {
            jj += 1;
            mm = nint(a(1 + jj + m));
        }
        if a(i + j) <= x && a(i + j + 1) >= x {
            c.terp1(a(i + j), a(i + n + j), a(i + j + 1), a(i + j + 1 + n), x, &mut y, mm);
        }
    }
    y
}

fn e14(x: f64) -> String {
    ffmt::e1p(x, 14, 6)
}
fn e13(x: f64) -> String {
    ffmt::e1p(x, 13, 6)
}

impl Acer {
    /// `acefix`: print or edit ACE files.
    #[allow(clippy::too_many_arguments)]
    pub fn acefix(
        &mut self,
        c: &mut Ctx,
        xss: &mut RV,
        nin: i32,
        itype: i32,
        nout: i32,
        ndir: i32,
        iprint: i32,
        nplot: i32,
        suff: f64,
        nxtra: i32,
        izn: &mut [i32; 16],
        awn: &mut [f64; 16],
        mcnpx: i32,
    ) {
        let mut izo = [0i32; 16];
        let mut awo = [0f64; 16];
        let mut hko = " ".repeat(70);
        let n_hz = if mcnpx == 0 { 10 } else { 13 };

        //--read type 1 ace format file
        c.openz(nin, 0);
        if itype == 1 {
            let r = c.io.read_line(nin);
            let f = &mut self.fc;
            let mut hz = fix(&f.hz, 13).into_bytes();
            hz[..n_hz].copy_from_slice(rd_a(&r, 0, n_hz).as_bytes());
            f.hz = String::from_utf8_lossy(&hz).into_owned();
            f.aw0 = rd_f(&r, n_hz, 12, 6);
            f.tz = rd_f(&r, n_hz + 13, 11, 4);
            f.hd = rd_a(&r, n_hz + 25, 10);
            let r = c.io.read_line(nin);
            hko = rd_a(&r, 0, 70);
            self.fc.hm = rd_a(&r, 70, 10);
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
            self.fc.set_ints(&v);
            let n = (self.fc.len2 + 3) / 4;
            let mut l = 0;
            for _ in 1..=n {
                let r = c.io.read_line(nin);
                for j in 1..=4 {
                    xss[l + j] = rd_f(&r, 20 * (j - 1) as usize, 20, 0);
                }
                l += 4;
            }
            c.closz(nin);
            let pos = if mcnpx > 0 { 10 } else { 9 };
            let ch = self.fc.hz.as_bytes()[pos];
            let (izai, awi) = particle(c, ch, mcnpx);
            self.fc.izai = izai;
            self.fc.awi = awi;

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
            let f = &mut self.fc;
            let mut hz = fix(&f.hz, 13).into_bytes();
            hz[..n_hz].copy_from_slice(take(n_hz));
            f.hz = String::from_utf8_lossy(&hz).into_owned();
            f.aw0 = f64::from_le_bytes(take(8).try_into().unwrap());
            f.tz = f64::from_le_bytes(take(8).try_into().unwrap());
            f.hd = String::from_utf8_lossy(take(10)).into_owned();
            hko = String::from_utf8_lossy(take(70)).into_owned();
            f.hm = String::from_utf8_lossy(take(10)).into_owned();
            for i in 0..16 {
                izo[i] = i32::from_le_bytes(take(4).try_into().unwrap());
                awo[i] = f64::from_le_bytes(take(8).try_into().unwrap());
            }
            let v: Vec<i32> = (0..48).map(|_| i32::from_le_bytes(take(4).try_into().unwrap())).collect();
            f.set_ints(&v);
            let (len2, ner) = (f.len2, f.ner);
            if ner == 0 {
                // (len2+ner-1)/ner: an integer division by zero
                fatal_runtime(
                    "\nProgram received signal SIGFPE: Floating-point exception - erroneous arithmetic operation.",
                );
            }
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
            let pos = if mcnpx > 0 { 7 } else { 9 };
            let ch = self.fc.hz.as_bytes()[pos];
            let (izai, awi) = particle(c, ch, mcnpx);
            self.fc.izai = izai;
            self.fc.awi = awi;
        }

        //--adjust zaid
        let f = &mut self.fc;
        let hz = fix(&f.hz, 13);
        let (mut zaid, ht);
        if mcnpx > 0 {
            zaid = rd_f(hz.as_bytes(), 0, 10, 0);
            ht = fix(&rd_a(hz.as_bytes(), 10, 3), 3);
        } else {
            zaid = 0.0;
            let mut h = rd_a(hz.as_bytes(), 9, 1);
            if !h.starts_with('t') {
                zaid = rd_f(hz.as_bytes(), 0, 9, 0);
                h = rd_a(hz.as_bytes(), 9, 1);
            }
            ht = fix(&h, 3);
        }
        let htb = ht.as_bytes().to_vec();
        if suff >= 0.0 && htb[0] != b't' {
            let iza = (zaid + 0.001) as i32;
            zaid = iza as f64 + suff;
            f.hz = if mcnpx > 0 {
                fix(&format!("{}{}", ffmt::f(zaid, 10, 3), ht), 13)
            } else {
                fix(&format!("{}{}", ffmt::f(zaid, 9, 2), &ht[..1]), 13)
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
        //--check consistency for c files.
        let cfile = (mcnpx == 0 && htb[1] == b' ' && htb[2] == b' ' && b"chorsa".contains(&htb[0]))
            || (mcnpx > 0 && htb[1] == b'c');
        if cfile {
            consis(c, &self.fc, xss);
            let hk = self.hk.clone();
            if iprint > 0 {
                self.aceprt(c, xss, &hk);
            }
            if nout > 0 {
                self.aceout(c, xss, itype, nout, ndir, &hk, izn, awn, mcnpx);
            }
            if nplot != 0 {
                self.aplots(c, xss, nplot, &hk);
                c.closz(nplot);
            }
        } else {
            c.error("acefix", "illegal file type.", " ");
        }
    }

    /// `aceout`: write ACE data out in the desired format.
    #[allow(clippy::too_many_arguments)]
    pub fn aceout(
        &mut self,
        c: &mut Ctx,
        xss: &RV,
        itype: i32,
        nace: i32,
        ndir: i32,
        hk: &str,
        izn: &[i32; 16],
        awn: &[f64; 16],
        mcnpx: i32,
    ) {
        let nout = nace;
        let n_hz = if mcnpx == 0 { 10 } else { 13 };
        let (mut lrec, mut nern, irec1) = (0, 0, 1);

        //--write type-1 header block
        if itype == 1 {
            c.openz(nout, 1);
            let f = &self.fc;
            let l1 = format!(
                "{}{} {} {}",
                &fix(&f.hz, 13)[..n_hz],
                ffmt::f(f.aw0, 12, 6),
                ffmt::e1p(f.tz, 11, 4),
                fix(&f.hd, 10)
            );
            c.io.write_line(nout, &l1);
            c.io.write_line(nout, &format!("{}{}", fix(hk, 70), fix(&f.hm, 10)));
            write_izaw(c, nout, izn, awn);
            write_ints(c, nout, &f.ints());

            //--write data in memory
            self.change(c, xss, nout);
            lrec = 0;
            nern = 0;
            c.closz(nout);

        //--write ace file in type 2 format
        } else if itype == 2 {
            c.openz(-nout, 1);
            let f = &self.fc;
            let mut r = RecW::new();
            wr_chars(&mut r, &fix(&f.hz, 13)[..n_hz]);
            r.r(f.aw0).r(f.tz);
            wr_chars(&mut r, &fix(&f.hd, 10));
            wr_chars(&mut r, &fix(hk, 70));
            wr_chars(&mut r, &fix(&f.hm, 10));
            for i in 0..16 {
                r.i(izn[i]).r(awn[i]);
            }
            for v in f.ints() {
                r.i(v);
            }
            c.io.write_rec(nout, r);
            let ner = f.ner;
            let mut ll = 0;
            let mut nn = f.len2;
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
            lrec = ner * f.nbw;
            nern = ner;
            c.closz(-nout);
        }

        //--output directory for mcnp
        let f = &self.fc;
        c.openz(ndir, 1);
        let route = if mcnpx == 0 { " filename route" } else { " file route" };
        let mut s = format!(
            "{}{}{}{}{} {}{}{}{}",
            &fix(&f.hz, 13)[..n_hz],
            ffmt::f(f.aw0, 12, 6),
            route,
            ffmt::i(itype, 2),
            ffmt::i(irec1, 4),
            ffmt::i(f.len2, 8),
            ffmt::i(lrec, 6),
            ffmt::i(nern, 6),
            ffmt::e1p(f.tz, 10, 3)
        );
        if f.iurpt > 0 {
            s.push_str(" ptable");
        }
        c.io.write_line(ndir, &s);
        c.closz(ndir);
    }

    /// `change` (with `nout>1`): write the data in memory in type 1
    /// format, one block after the other.
    fn change(&mut self, c: &mut Ctx, xss: &RV, nout: i32) {
        let f = &self.fc;
        let (esz, nes, nu, ntr, mtr, lqr, tyr, lsig, sig, land, nr, and, ldlw, dlw) =
            (f.esz, f.nes, f.nu, f.ntr, f.mtr, f.lqr, f.tyr, f.lsig, f.sig, f.land, f.nr, f.and, f.ldlw, f.dlw);
        let (iurpt, ndnf, nud, dndat, ldnd, dnd, gpd, mtrp, ntrp, lsigp, sigp, landp, andp, ldlwp, dlwp, yp) = (
            f.iurpt, f.ndnf, f.nud, f.dndat, f.ldnd, f.dnd, f.gpd, f.mtrp, f.ntrp, f.lsigp, f.sigp, f.landp, f.andp,
            f.ldlwp, f.dlwp, f.yp,
        );
        let (ntype, ptype, ntro, ploct) = (f.ntype, f.ptype, f.ntro, f.ploct);
        let x = |k: i32| nint(xss[k]);

        // initialise starting position
        let mut l = 1;

        //--write esz block
        self.advance_to_locator(c, xss, nout, &mut l, esz);
        self.write_real_list(c, xss, nout, &mut l, 5 * nes);

        //--write nu block
        if nu != 0 {
            self.advance_to_locator(c, xss, nout, &mut l, nu);
            let lnu = x(l);
            let m = if lnu > 0 {
                1
            } else {
                self.write_integer(c, xss, nout, &mut l);
                2
            };
            for _ in 1..=m {
                let lnu = x(l);
                self.write_integer(c, xss, nout, &mut l);
                if lnu != 2 {
                    let nc = x(l);
                    self.write_integer(c, xss, nout, &mut l);
                    self.write_real_list(c, xss, nout, &mut l, nc);
                } else {
                    let nrr = x(l);
                    self.write_integer(c, xss, nout, &mut l);
                    if nrr != 0 {
                        self.write_integer_list(c, xss, nout, &mut l, 2 * nrr);
                    }
                    let ne = x(l);
                    self.write_integer(c, xss, nout, &mut l);
                    self.write_real_list(c, xss, nout, &mut l, 2 * ne);
                }
            }
        }

        //--cross section data
        if ntr != 0 {
            self.advance_to_locator(c, xss, nout, &mut l, mtr);
            self.write_integer_list(c, xss, nout, &mut l, ntr);
            self.advance_to_locator(c, xss, nout, &mut l, lqr);
            self.write_real_list(c, xss, nout, &mut l, ntr);
            self.advance_to_locator(c, xss, nout, &mut l, tyr);
            self.write_integer_list(c, xss, nout, &mut l, ntr);
            self.advance_to_locator(c, xss, nout, &mut l, lsig);
            let mut rlocator = l;
            self.write_integer_list(c, xss, nout, &mut l, ntr);
            self.advance_to_locator(c, xss, nout, &mut l, sig);
            for _ in 1..=ntr {
                self.advance_to_locator(c, xss, nout, &mut l, sig + x(rlocator) - 1);
                self.write_integer(c, xss, nout, &mut l);
                let ne = x(l);
                self.write_integer(c, xss, nout, &mut l);
                self.write_real_list(c, xss, nout, &mut l, ne);
                rlocator += 1;
            }
        }

        //--land block
        self.advance_to_locator(c, xss, nout, &mut l, land);
        let n = nr + 1;
        let mut rlocator = l;
        self.write_integer_list(c, xss, nout, &mut l, n);

        //--and block
        self.advance_to_locator(c, xss, nout, &mut l, and);
        for _ in 1..=n {
            let nn = x(rlocator);
            if nn > 0 {
                self.advance_to_locator(c, xss, nout, &mut l, and + nn - 1);
                let ne = x(l);
                self.write_integer(c, xss, nout, &mut l);
                self.write_real_list(c, xss, nout, &mut l, ne);
                let mut ielocator = l;
                self.write_integer_list(c, xss, nout, &mut l, ne);
                for _ in 1..=ne {
                    let nn = x(ielocator);
                    if nn != 0 {
                        self.advance_to_locator(c, xss, nout, &mut l, and + nn.abs() - 1);
                        if nn >= 0 {
                            self.write_real_list(c, xss, nout, &mut l, 33);
                        } else {
                            self.write_integer(c, xss, nout, &mut l);
                            let np = x(l);
                            self.write_integer(c, xss, nout, &mut l);
                            self.write_real_list(c, xss, nout, &mut l, 3 * np);
                        }
                    }
                    ielocator += 1;
                }
            }
            rlocator += 1;
        }

        //--distributions
        if nr != 0 {
            self.advance_to_locator(c, xss, nout, &mut l, ldlw);
            let mut rlocator = l;
            self.write_integer_list(c, xss, nout, &mut l, nr);
            self.advance_to_locator(c, xss, nout, &mut l, dlw);
            for i in 1..=nr {
                let ly = x(tyr + i - 1).abs();
                if ly > 100 {
                    self.advance_to_locator(c, xss, nout, &mut l, dlw + ly - 101);
                    self.tab1_ints(c, xss, nout, &mut l, 2);
                }

                //--loop over laws
                self.advance_to_locator(c, xss, nout, &mut l, dlw + x(rlocator) - 1);
                let mut lnw = 1;
                while lnw > 0 {
                    lnw = x(l);
                    let law = self.law_head(c, xss, nout, &mut l);
                    self.dlw_law(c, xss, nout, &mut l, law, dlw, "dlw", false);
                }
                rlocator += 1;
            }
        }

        //--unresolved-range probability-table block
        if iurpt > 0 {
            self.advance_to_locator(c, xss, nout, &mut l, iurpt);
            let nure = x(l);
            self.write_integer(c, xss, nout, &mut l);
            let nurb = x(l);
            self.write_integer(c, xss, nout, &mut l);
            self.write_integer_list(c, xss, nout, &mut l, 4);
            self.write_real_list(c, xss, nout, &mut l, nure * (1 + 6 * nurb));
        }

        //--delayed neutron blocks
        if ndnf != 0 {
            self.advance_to_locator(c, xss, nout, &mut l, nud);
            self.write_integer(c, xss, nout, &mut l);
            self.tab1_ints(c, xss, nout, &mut l, 2);
            self.advance_to_locator(c, xss, nout, &mut l, dndat);
            for _ in 1..=ndnf {
                self.write_real(c, xss, nout, &mut l);
                self.tab1_ints(c, xss, nout, &mut l, 2);
            }
            self.advance_to_locator(c, xss, nout, &mut l, ldnd);
            let mut rlocator = l;
            self.write_integer_list(c, xss, nout, &mut l, ndnf);
            self.advance_to_locator(c, xss, nout, &mut l, dnd);
            for _ in 1..=ndnf {
                self.advance_to_locator(c, xss, nout, &mut l, dnd + x(rlocator) - 1);
                self.law_head(c, xss, nout, &mut l);
                // law=4 data
                self.law4_like(c, xss, nout, &mut l, dnd, 3);
                rlocator += 1;
            }
        }

        //--gpd block
        if gpd != 0 {
            self.advance_to_locator(c, xss, nout, &mut l, gpd);
            self.write_real_list(c, xss, nout, &mut l, nes);
            if mtrp > gpd + nes {
                self.write_real_list(c, xss, nout, &mut l, 20 * 30);
            }
        }

        //--detailed photon production
        if ntrp != 0 {
            self.advance_to_locator(c, xss, nout, &mut l, mtrp);
            self.write_integer_list(c, xss, nout, &mut l, ntrp);
            self.advance_to_locator(c, xss, nout, &mut l, lsigp);
            let mut rlocator = l;
            self.write_integer_list(c, xss, nout, &mut l, ntrp);
            self.advance_to_locator(c, xss, nout, &mut l, sigp);
            for _ in 1..=ntrp {
                self.advance_to_locator(c, xss, nout, &mut l, sigp + x(rlocator) - 1);
                let mftype = x(l);
                self.write_integer(c, xss, nout, &mut l);
                if mftype != 12 && mftype != 16 {
                    self.write_integer(c, xss, nout, &mut l);
                    let ne = x(l);
                    self.write_integer(c, xss, nout, &mut l);
                    self.write_real_list(c, xss, nout, &mut l, ne);
                } else {
                    self.write_integer(c, xss, nout, &mut l);
                    self.tab1_ints(c, xss, nout, &mut l, 2);
                }
                rlocator += 1;
            }

            //--landp block
            self.advance_to_locator(c, xss, nout, &mut l, landp);
            let mut rlocator = l;
            self.write_integer_list(c, xss, nout, &mut l, ntrp);

            //--andp block
            self.advance_to_locator(c, xss, nout, &mut l, andp);
            for _ in 1..=ntrp {
                let nn = x(rlocator);
                if nn > 0 {
                    self.advance_to_locator(c, xss, nout, &mut l, andp + nn - 1);
                    let ne = x(l);
                    self.write_integer(c, xss, nout, &mut l);
                    self.write_real_list(c, xss, nout, &mut l, ne);
                    let mut ielocator = l;
                    self.write_integer_list(c, xss, nout, &mut l, ne);
                    for _ in 1..=ne {
                        let nn = x(ielocator);
                        if nn > 0 {
                            self.advance_to_locator(c, xss, nout, &mut l, andp + nn - 1);
                            self.write_real_list(c, xss, nout, &mut l, 33);
                        }
                        ielocator += 1;
                    }
                }
                rlocator += 1;
            }

            //--ldlwp block
            self.advance_to_locator(c, xss, nout, &mut l, ldlwp);
            let mut rlocator = l;
            self.write_integer_list(c, xss, nout, &mut l, ntrp);

            //--dlwp block
            self.advance_to_locator(c, xss, nout, &mut l, dlwp);
            for _ in 1..=ntrp {
                self.advance_to_locator(c, xss, nout, &mut l, dlwp + x(rlocator) - 1);
                let mut lnw = 1;
                while lnw != 0 {
                    lnw = x(l);
                    let law = self.law_head(c, xss, nout, &mut l);
                    if law == 1 {
                        self.law1(c, xss, nout, &mut l);
                    } else if law == 2 {
                        self.write_integer(c, xss, nout, &mut l);
                        self.write_real(c, xss, nout, &mut l);
                    } else if law == 4 || law == 44 {
                        self.law4_like(c, xss, nout, &mut l, dlwp, 3);
                    } else {
                        let text = format!("Undefined law for dlwp block: {}", ffmt::i(law, 3));
                        c.error("change", &text, " ");
                    }
                }
                rlocator += 1;
            }

            //--yp block
            self.advance_to_locator(c, xss, nout, &mut l, yp);
            let nyp = x(l);
            self.write_integer(c, xss, nout, &mut l);
            self.write_integer_list(c, xss, nout, &mut l, nyp);
        }

        //--particle production blocks
        if ntype > 0 {
            self.advance_to_locator(c, xss, nout, &mut l, ptype);
            self.write_integer_list(c, xss, nout, &mut l, ntype);
            self.advance_to_locator(c, xss, nout, &mut l, ntro);
            self.write_integer_list(c, xss, nout, &mut l, ntype);
            self.advance_to_locator(c, xss, nout, &mut l, ploct);
            let mut plocator = l;
            self.write_integer_list(c, xss, nout, &mut l, 10 * ntype);
            for i in 1..=ntype {
                let hpd = x(plocator);
                let mtrh = x(plocator + 1);
                let tyrh = x(plocator + 2);
                let lsigh = x(plocator + 3);
                let sigh = x(plocator + 4);
                let landh = x(plocator + 5);
                let andh = x(plocator + 6);
                let ldlwh = x(plocator + 7);
                let dlwh = x(plocator + 8);
                let yh = x(plocator + 9);

                //--hpd block
                self.advance_to_locator(c, xss, nout, &mut l, hpd);
                self.write_integer(c, xss, nout, &mut l);
                let ne = x(l);
                self.write_integer(c, xss, nout, &mut l);
                if ne != 0 {
                    self.write_real_list(c, xss, nout, &mut l, 2 * ne);
                    let ntrh = x(ntro + i - 1);
                    self.advance_to_locator(c, xss, nout, &mut l, mtrh);
                    self.write_integer_list(c, xss, nout, &mut l, ntrh);
                    self.advance_to_locator(c, xss, nout, &mut l, tyrh);
                    self.write_integer_list(c, xss, nout, &mut l, ntrh);
                    self.advance_to_locator(c, xss, nout, &mut l, lsigh);
                    let mut rlocator = l;
                    self.write_integer_list(c, xss, nout, &mut l, ntrh);

                    //--sigh block
                    self.advance_to_locator(c, xss, nout, &mut l, sigh);
                    for _ in 1..=ntrh {
                        self.advance_to_locator(c, xss, nout, &mut l, sigh + x(rlocator) - 1);
                        self.write_integer(c, xss, nout, &mut l);
                        self.write_integer(c, xss, nout, &mut l);
                        self.tab1_ints(c, xss, nout, &mut l, 2);
                        rlocator += 1;
                    }

                    //--landh block
                    self.advance_to_locator(c, xss, nout, &mut l, landh);
                    let mut rlocator = l;
                    self.write_integer_list(c, xss, nout, &mut l, ntrh);

                    //--andh block
                    self.advance_to_locator(c, xss, nout, &mut l, andh);
                    for _ in 1..=ntrh {
                        let nn = x(rlocator);
                        if nn > 0 {
                            self.advance_to_locator(c, xss, nout, &mut l, andh + nn - 1);
                            let ne = x(l);
                            self.write_integer(c, xss, nout, &mut l);
                            self.write_real_list(c, xss, nout, &mut l, ne);
                            let mut ielocator = l;
                            self.write_integer_list(c, xss, nout, &mut l, ne);
                            for _ in 1..=ne {
                                let nn = x(ielocator);
                                self.advance_to_locator(c, xss, nout, &mut l, andh + nn.abs() - 1);
                                if nn > 0 {
                                    self.write_real_list(c, xss, nout, &mut l, 33);
                                } else if nn < 0 {
                                    self.write_integer(c, xss, nout, &mut l);
                                    let np = x(l);
                                    self.write_integer(c, xss, nout, &mut l);
                                    self.write_real_list(c, xss, nout, &mut l, 3 * np);
                                }
                                ielocator += 1;
                            }
                        }
                        rlocator += 1;
                    }

                    //--ldlwh block
                    self.advance_to_locator(c, xss, nout, &mut l, ldlwh);
                    let mut rlocator = l;
                    self.write_integer_list(c, xss, nout, &mut l, ntrh);

                    //--dlwh block
                    self.advance_to_locator(c, xss, nout, &mut l, dlwh);
                    for _ in 1..=ntrh {
                        let nn = x(rlocator);
                        if nn > 0 {
                            self.advance_to_locator(c, xss, nout, &mut l, dlwh + nn - 1);
                            let law = self.law_head(c, xss, nout, &mut l);
                            self.dlw_law(c, xss, nout, &mut l, law, dlwh, "dlwh", true);
                        }
                        rlocator += 1;
                    }

                    //--yh block
                    self.advance_to_locator(c, xss, nout, &mut l, yh);
                    let nyh = x(l);
                    self.write_integer(c, xss, nout, &mut l);
                    self.write_integer_list(c, xss, nout, &mut l, nyh);
                }
                plocator += 10;
            }
        }
        self.typen(c, xss, 0, nout, 3);
    }

    /// NR, (NBT, INT), NE, then `k*NE` reals.
    fn tab1_ints(&mut self, c: &mut Ctx, xss: &RV, nout: i32, l: &mut i32, k: i32) {
        let nrr = nint(xss[*l]);
        self.write_integer(c, xss, nout, l);
        if nrr != 0 {
            self.write_integer_list(c, xss, nout, l, 2 * nrr);
        }
        let ne = nint(xss[*l]);
        self.write_integer(c, xss, nout, l);
        self.write_real_list(c, xss, nout, l, k * ne);
    }

    /// LNW, LAW, IDAT and the law probability table; returns LAW.
    fn law_head(&mut self, c: &mut Ctx, xss: &RV, nout: i32, l: &mut i32) -> i32 {
        self.write_integer(c, xss, nout, l);
        let law = nint(xss[*l]);
        self.write_integer(c, xss, nout, l);
        self.write_integer(c, xss, nout, l);
        self.tab1_ints(c, xss, nout, l, 2);
        law
    }

    /// The law 1 data.
    fn law1(&mut self, c: &mut Ctx, xss: &RV, nout: i32, l: &mut i32) {
        let nrr = nint(xss[*l]);
        self.write_integer(c, xss, nout, l);
        if nrr > 0 {
            self.write_integer_list(c, xss, nout, l, 2 * nrr);
        }
        let ne = nint(xss[*l]);
        self.write_integer(c, xss, nout, l);
        self.write_real_list(c, xss, nout, l, ne);
        let net = nint(xss[*l]);
        self.write_integer(c, xss, nout, l);
        self.write_real_list(c, xss, nout, l, ne * net);
    }

    /// NR, (NBT, INT), NE, E, L and for each energy INTT, NP and `k*NP`
    /// reals (laws 4 and 44); the locators are relative to `base`.
    fn law4_like(&mut self, c: &mut Ctx, xss: &RV, nout: i32, l: &mut i32, base: i32, k: i32) {
        let nrr = nint(xss[*l]);
        self.write_integer(c, xss, nout, l);
        if nrr > 0 {
            self.write_integer_list(c, xss, nout, l, 2 * nrr);
        }
        let ne = nint(xss[*l]);
        self.write_integer(c, xss, nout, l);
        self.write_real_list(c, xss, nout, l, ne);
        let mut ielocator = *l;
        self.write_integer_list(c, xss, nout, l, ne);
        for _ in 1..=ne {
            let loc = base + nint(xss[ielocator]) - 1;
            self.advance_to_locator(c, xss, nout, l, loc);
            self.write_integer(c, xss, nout, l);
            let np = nint(xss[*l]);
            self.write_integer(c, xss, nout, l);
            self.write_real_list(c, xss, nout, l, k * np);
            ielocator += 1;
        }
    }

    /// The law data of the dlw block (`part=false`) or of a dlwh block
    /// (`part=true`: law 33 instead of laws 1, 3, 5, 7, 9 and 11).
    #[allow(clippy::too_many_arguments)]
    fn dlw_law(&mut self, c: &mut Ctx, xss: &RV, nout: i32, l: &mut i32, law: i32, base: i32, what: &str, part: bool) {
        let x = |k: i32| nint(xss[k]);
        if !part && law == 1 {
            self.law1(c, xss, nout, l);
        } else if !part && law == 3 {
            self.write_real(c, xss, nout, l);
            self.write_real(c, xss, nout, l);
        } else if law == 4 {
            self.law4_like(c, xss, nout, l, base, 3);
        } else if !part && law == 5 {
            let nrr = x(*l);
            self.write_integer(c, xss, nout, l);
            if nrr > 0 {
                self.write_integer_list(c, xss, nout, l, 2 * nrr);
            }
            let ne = x(*l);
            self.write_integer(c, xss, nout, l);
            self.write_real_list(c, xss, nout, l, 2 * ne);
            let net = x(*l);
            self.write_integer(c, xss, nout, l);
            self.write_real_list(c, xss, nout, l, net);
        } else if !part && (law == 7 || law == 9) {
            let nrr = x(*l);
            self.write_integer(c, xss, nout, l);
            if nrr > 0 {
                self.write_integer_list(c, xss, nout, l, 2 * nrr);
            }
            let ne = x(*l);
            self.write_integer(c, xss, nout, l);
            self.write_real_list(c, xss, nout, l, 2 * ne);
            self.write_real(c, xss, nout, l);
        } else if !part && law == 11 {
            for _ in 0..2 {
                let nrr = x(*l);
                self.write_integer(c, xss, nout, l);
                if nrr > 0 {
                    self.write_integer_list(c, xss, nout, l, 2 * nrr);
                }
                let ne = x(*l);
                self.write_integer(c, xss, nout, l);
                self.write_real_list(c, xss, nout, l, 2 * ne);
            }
            self.write_real(c, xss, nout, l);
        } else if law == 44 {
            self.law4_like(c, xss, nout, l, base, 5);
        } else if part && law == 33 {
            self.write_real(c, xss, nout, l);
            self.write_real(c, xss, nout, l);
        } else if law == 61 {
            let nrr = x(*l);
            self.write_integer(c, xss, nout, l);
            if nrr > 0 {
                self.write_integer_list(c, xss, nout, l, 2 * nrr);
            }
            let ne = x(*l);
            self.write_integer(c, xss, nout, l);
            self.write_real_list(c, xss, nout, l, ne);
            let mut ielocator = *l;
            self.write_integer_list(c, xss, nout, l, ne);
            for _ in 1..=ne {
                self.advance_to_locator(c, xss, nout, l, base + x(ielocator) - 1);
                self.write_integer(c, xss, nout, l);
                let np = x(*l);
                self.write_integer(c, xss, nout, l);
                self.write_real_list(c, xss, nout, l, 3 * np);
                let mut oelocator = *l;
                self.write_integer_list(c, xss, nout, l, np);
                for _ in 1..=np {
                    self.advance_to_locator(c, xss, nout, l, base + x(oelocator) - 1);
                    self.write_integer(c, xss, nout, l);
                    let nmu = x(*l);
                    self.write_integer(c, xss, nout, l);
                    self.write_real_list(c, xss, nout, l, 3 * nmu);
                    oelocator += 1;
                }
                ielocator += 1;
            }
        } else if law == 66 {
            self.write_integer(c, xss, nout, l);
            self.write_real(c, xss, nout, l);
            self.write_integer(c, xss, nout, l);
            let np = x(*l);
            self.write_integer(c, xss, nout, l);
            self.write_real_list(c, xss, nout, l, 3 * np);
        } else if law == 67 {
            let nrr = x(*l);
            self.write_integer(c, xss, nout, l);
            if nrr > 0 {
                self.write_integer_list(c, xss, nout, l, 2 * nrr);
            }
            let ne = x(*l);
            self.write_integer(c, xss, nout, l);
            self.write_real_list(c, xss, nout, l, ne);
            let mut ielocator = *l;
            self.write_integer_list(c, xss, nout, l, ne);
            for _ in 1..=ne {
                self.advance_to_locator(c, xss, nout, l, base + x(ielocator) - 1);
                self.write_integer(c, xss, nout, l);
                let nmu = x(*l);
                self.write_integer(c, xss, nout, l);
                self.write_real_list(c, xss, nout, l, nmu);
                let mut oelocator = *l;
                self.write_integer_list(c, xss, nout, l, nmu);
                for _ in 1..=nmu {
                    self.advance_to_locator(c, xss, nout, l, base + x(oelocator) - 1);
                    self.write_integer(c, xss, nout, l);
                    let nep = x(*l);
                    self.write_integer(c, xss, nout, l);
                    self.write_real_list(c, xss, nout, l, 3 * nep);
                    oelocator += 1;
                }
                ielocator += 1;
            }
        } else {
            let text = format!("Undefined law for {} block: {}", what, ffmt::i(law, 3));
            c.error("change", &text, " ");
        }
    }
}

/// `consis`: basic consistency checks on the ACE file in memory (it can
/// also fix the energy distributions in `xss`).
pub fn consis(c: &mut Ctx, f: &Fc, xss: &mut RV) {
    let elow = 1.0e-11f64;
    let oneup = 1.0001e0f64;
    let oplus = 1.000001e0f64;
    let zero = 0.0f64;
    let one = 1.0f64;
    let iverf = c.iverf;
    let izai = f.izai;
    let (aw0, awi) = (f.aw0, f.awi);
    let (esz, nes, ntr, nr, mtr, lqr, tyr, lsig, sig, land, and, ldlw, dlw) =
        (f.esz, f.nes, f.ntr, f.nr, f.mtr, f.lqr, f.tyr, f.lsig, f.sig, f.land, f.and, f.ldlw, f.dlw);
    let x = |xss: &RV, k: i32| nint(xss[k]);
    let trim = |name: &str| -> String { name[..len_trim(name)].to_string() };

    c.io.so("\n ace consistency checks\n ----------------------");
    let mut nerr = 0;

    //--check threshold against q values
    c.io.so("\n check reaction thresholds against q values");
    for i in 1..=ntr {
        let k = nint(xss[lsig - 1 + i] + sig as f64 - 1.0);
        let iaa = x(xss, k);
        let iin = x(xss, mtr - 1 + i);
        let name = fix(&mtname(iverf, iin, izai), 10);
        let mut thresh = (aw0 + awi) * (-xss[lqr - 1 + i]) / aw0;
        if thresh < elow {
            thresh = elow;
        }
        if xss[esz - 1 + iaa] < thresh && thresh > elow {
            c.io.so(&format!(
                "   consis: threshold{} less than the expected{} for {}",
                ffmt::e1p(xss[esz - 1 + iaa], 16, 8),
                ffmt::e1p(thresh, 16, 8),
                name
            ));
            nerr += 1;
        }
    }

    //--check for monotonic energy grid
    c.io.so("\n check that main energy grid is monotonic");
    let mut elast = 0.0;
    for i in 1..=nes {
        let e = xss[esz - 1 + i];
        if e <= elast {
            c.io.so(&format!(
                "   consis: energy{} less than{} (see point no.{})",
                ffmt::e1p(e, 16, 8),
                ffmt::e1p(elast, 16, 8),
                ffmt::i(i, 7)
            ));
            nerr += 1;
        }
        elast = e;
    }

    //--check angular distributions for correct reference frame
    c.io.so("\n check angular distributions for correct reference frame");
    for nn in 1..=nr + 1 {
        let n = nn - 1;
        let na = x(xss, land + n);
        if na >= 0 {
            let ic = if n == 0 { 2 } else { x(xss, mtr - 1 + n) };
            let id = if n == 0 { -1 } else { x(xss, tyr - 1 + n) };
            let name = fix(&mtname(iverf, ic, izai), 10);
            if (((51..=90).contains(&ic)) || ((6..=9).contains(&ic))) && id > 0 {
                c.io.so(&format!("   consis: should be cm: {}", name));
                nerr += 1;
            }
            if (((16..50).contains(&ic)) || ic == 91) && id < 0 {
                c.io.so(&format!("   consis: should be lab: {}", name));
                nerr += 1;
            }
        }
    }

    //--check angular distributions for reasonable cosines
    c.io.so("\n check angular distributions for unreasonable cosine values");
    for nn in 1..=nr + 1 {
        let n = nn - 1;
        let mut na = x(xss, land + n);
        let name = if n == 0 { fix("elastic", 10) } else { fix(&mtname(iverf, x(xss, mtr + n - 1).abs(), izai), 10) };
        let nm = trim(&name);
        if na > 0 {
            na = na + and - 1;
            let ne = x(xss, na);
            let nb = na + ne;
            let k = x(xss, nb + 1);

            //--equiprobable bins
            if k >= 0 {
                let mut nk = 0;
                for ie in 1..=ne {
                    let k = x(xss, ie + nb);
                    if k != 0 {
                        let k1 = k + and - 1;
                        if ie < ne {
                            nk = x(xss, ie + 1 + nb) - k;
                        }
                        for im in 1..=nk {
                            let v = xss[k1 + im - 1];
                            if v < -oneup || v > oneup {
                                c.io.so(&format!("   consis: mu out of range for {} at e={}{}", nm, e14(xss[na + ie]), e14(v)));
                                nerr += 1;
                            }
                            if im > 1 && v <= xss[k1 + im - 2] {
                                c.io.so(&format!(
                                    "   consis: mu values not monotonic for {}at e={}{}{}",
                                    nm,
                                    e14(xss[na + ie]),
                                    e14(xss[k1 + im - 2]),
                                    e14(v)
                                ));
                                nerr += 1;
                            }
                        }
                    }
                }

            //--cummulative distributions
            } else {
                let mut nk = 0;
                for ie in 1..=ne {
                    let k = x(xss, ie + nb);
                    if k != 0 {
                        let k1 = k + and - 1;
                        if ie < ne {
                            nk = x(xss, ie + 1 + nb) - k;
                        }
                        for im in 1..=nk {
                            let ll = k1 + im - 1;
                            if xss[ll] < -oneup || xss[ll] > oneup {
                                c.io.so(&format!(
                                    "   consis: mu out of range for {} at e={}{}",
                                    nm,
                                    e14(xss[na + ie]),
                                    e14(xss[ll])
                                ));
                                nerr += 1;
                            }
                            if im > 1 && xss[ll] <= xss[ll - 1] {
                                c.io.so(&format!(
                                    "   consis: mu values not monotonic for {} at e={}{}{}",
                                    nm,
                                    e14(xss[na + ie]),
                                    e14(xss[ll - 1]),
                                    e14(xss[ll])
                                ));
                                nerr += 1;
                            }
                            let ll = k1 + 2 * nk + im - 1;
                            if xss[ll] < zero || xss[ll] > one {
                                c.io.so(&format!(
                                    "   consis: cumm prob out of range for {} at e={}{}",
                                    nm,
                                    e14(xss[na + ie]),
                                    e14(xss[ll])
                                ));
                                nerr += 1;
                            }
                            if im > 1 && xss[ll] < xss[ll - 1] {
                                c.io.so(&format!(
                                    "   consis: cumm probs not monotonic for {} at e={}{}{}",
                                    nm,
                                    e14(xss[na + ie]),
                                    e14(xss[ll - 1]),
                                    e14(xss[ll])
                                ));
                                nerr += 1;
                            }
                        }
                    }
                }
            }
        }
    }

    //--check energy distributions
    c.io.so("\n check energy distributions");
    if nr != 0 {
        for n in 1..=nr {
            let mt = x(xss, mtr + n - 1).abs();
            let name = fix(&mtname(iverf, mt, izai), 10);
            let nm = trim(&name);
            let aprime = 1.0f64;
            let q = xss[lqr + n - 1];
            let mut nlaw = 1;
            let mut locl = [0i32; 21];
            let mut l = nint(xss[ldlw + n - 1] + dlw as f64 - 1.0);
            locl[1] = l;
            while x(xss, l) != 0 {
                l = x(xss, l);
                l = l + dlw - 1;
                nlaw += 1;
                locl[nlaw as usize] = l;
            }
            l = x(xss, tyr + n - 1).abs();
            let icm = if x(xss, tyr + n - 1) < 0 { 1 } else { 0 };
            if l >= 100 {
                l = l - 100 + dlw - 1;
                let j = x(xss, l);
                if j != 0 {
                    l += 2 * j;
                }
                l += 1;
                let j = x(xss, l);
                l += 2 * j;
            }
            let _ = l;
            for m in 1..=nlaw {
                let mut l = locl[m as usize] + 1;
                let law = x(xss, l);
                l += 2;
                let j = x(xss, l);
                if j != 0 {
                    l += 2 * j;
                }
                l += 1;
                let j = x(xss, l);
                l = l + 2 * j + 1;

                //--law18
                if law == 18 {
                    // (only moves the pointer)

                //--law4 and law44
                } else if law == 4 || law == 44 {
                    let j = x(xss, l);
                    if j != 0 {
                        l += 2 * j;
                    }
                    l += 1;
                    let ne = x(xss, l);
                    for ie in 1..=ne {
                        let e = xss[ie + l];
                        let mut loci = nint(xss[ie + ne + l] + dlw as f64 - 1.0);
                        let intt = x(xss, loci);
                        if intt != 1 && intt != 2 {
                            c.io.so("   consis: illegal interpolation--only int=1 and 2 are allowed");
                            nerr += 1;
                        }
                        let nn = x(xss, loci + 1);
                        loci += 1;
                        let mut epmax = e;
                        if icm == 1 {
                            epmax = cm_epmax(e, aprime, aw0, awi);
                            epmax = sigfig(epmax, 7, -1);
                        }
                        let mut n2big = 0;
                        let mut clast = 0.0;
                        for j in 1..=nn {
                            let ep = xss[j + loci];
                            let cc = xss[j + 2 * nn + loci];
                            let text = || -> String {
                                fix(
                                    &format!(
                                        "   consis: ep.gt.epmax{} with q.lt.0 for {} mt{} law {} at e{} -> eprime{}",
                                        e13(epmax),
                                        nm,
                                        mt,
                                        law,
                                        e13(e),
                                        e13(ep)
                                    ),
                                    120,
                                )
                            };
                            if law == 4 {
                                if ep > epmax && q < zero {
                                    c.io.so(&text());
                                    n2big += 1;
                                    nerr += 1;
                                }
                                if cc < zero || cc > oplus {
                                    c.io.so(&format!("   consis: bad cumm. prob for {} at {} ->{}", nm, e14(e), e13(ep)));
                                    nerr += 1;
                                }
                                if cc < clast {
                                    c.io.so(&format!(
                                        "   consis: decreasing cumm. prob for {} at {} ->{}",
                                        nm,
                                        e14(e),
                                        e13(ep)
                                    ));
                                    nerr += 1;
                                }
                                clast = cc;
                            } else {
                                let r = xss[j + 3 * nn + loci];
                                if ep > epmax {
                                    if mt != 5 && q < 0.0 {
                                        c.io.so(&text());
                                        n2big += 1;
                                        nerr += 1;
                                    } else if mt == 5 && aw0 < 180.0 {
                                        c.io.so(&text());
                                        c.io.so("   consis:   awr.lt.180---this is probably an error.");
                                        n2big += 1;
                                        nerr += 1;
                                    } else if mt == 5 && aw0 >= 180.0 {
                                        c.io.so(&text());
                                        c.io.so("   consis: awr.ge.180---there could be a legitimate positive-q channel or admixed fission.");
                                        nerr += 1;
                                    }
                                }
                                if cc < zero || cc > oplus {
                                    c.io.so(&format!("   consis: bad cumm. prob. for {}at{} ->{}", nm, e14(e), e13(ep)));
                                    nerr += 1;
                                }
                                if cc < clast {
                                    c.io.so(&format!(
                                        "   consis: decreasing cumm. prob for {} at {} ->{}",
                                        nm,
                                        e14(e),
                                        e13(ep)
                                    ));
                                    nerr += 1;
                                }
                                clast = cc;
                                if r < zero || r > oneup {
                                    c.io.so(&format!("   consis: bad kalbach r for {}at{} ->{}", nm, e14(e), e13(ep)));
                                    nerr += 1;
                                }
                            }
                        }
                        if n2big > 0 {
                            let ishift = n2big - 1;
                            if ishift == 0 {
                                c.io.so("   consis: shifting one eprime greater than epmax and renorming the distribution");
                            } else {
                                c.io.so(&format!(
                                    "   consis: shifting one eprime greater than epmax, removing {} eprimes and renorming the distribution",
                                    ishift
                                ));
                            }
                            let nnew = nn - ishift;
                            xss[loci] = nnew as f64;
                            xss[loci + nnew] = sigfig(epmax, 7, -1);
                            if intt == 1 {
                                let p = (1.0 - xss[loci + nnew - 1 + 2 * nn]) / (xss[loci + nnew] - xss[loci + nnew - 1]);
                                xss[loci + nnew - 1 + nn] = p;
                                xss[loci + nnew + nn] = p;
                            } else {
                                let p = 2.0 * (1.0 - xss[loci + nnew - 1 + 2 * nn])
                                    / (xss[loci + nnew] - xss[loci + nnew - 1])
                                    - xss[loci + nnew - 1 + nn];
                                xss[loci + nnew + nn] = p;
                            }
                            xss[loci + nnew + 2 * nn] = 1.0;
                            let nblk = if law == 4 { 3 } else { 5 };
                            for j in nnew + 1..=nn {
                                for b in 0..nblk {
                                    xss[loci + j + b * nn] = 0.0;
                                }
                            }
                            if nnew != nn {
                                for i in 1..nblk {
                                    for j in i * nnew + 1..=nblk * nn {
                                        xss[loci + j] = xss[loci + j + ishift];
                                    }
                                }
                                for j in nblk * nnew + 1..=nblk * nn {
                                    xss[loci + j] = 0.0;
                                }
                            }
                        }
                    }

                //--law61
                } else if law == 61 {
                    let j = x(xss, l);
                    if j != 0 {
                        l += 2 * j;
                    }
                    l += 1;
                    let ne = x(xss, l);
                    for ie in 1..=ne {
                        let e = xss[ie + l];
                        let mut loci = x(xss, ie + ne + l) + dlw - 1;
                        let nn = x(xss, loci + 1);
                        loci += 1;
                        let mut clast = 0.0;
                        for j in 1..=nn {
                            let ep = xss[j + loci];
                            let cc = xss[j + 2 * nn + loci];
                            if cc < zero || cc > oplus {
                                c.io.so(&format!("   consis: bad cumm. prob. for {} at{} ->{}", nm, e14(e), e13(ep)));
                                nerr += 1;
                            }
                            if cc < clast {
                                c.io.so(&format!(
                                    "   consis: decreasing cumm. prob for {} at {} ->{}",
                                    nm,
                                    e14(e),
                                    e13(ep)
                                ));
                                nerr += 1;
                            }
                            clast = cc;
                            let locj = nint(xss[j + 3 * nn + loci] + dlw as f64 - 1.0);
                            let nmu = x(xss, locj + 1);
                            let mut cclast = 0.0;
                            for k in 1..=nmu {
                                let co = xss[locj + 1 + k];
                                let ccc = xss[locj + 1 + 2 * nmu + k];
                                if ccc < zero || ccc > oplus {
                                    c.io.so(&format!(
                                        " consis: bad angular cumm. prob. for {}at{} ->{}{}",
                                        nm,
                                        e14(e),
                                        e13(ep),
                                        e14(co)
                                    ));
                                    nerr += 1;
                                }
                                if ccc < cclast {
                                    c.io.so(&format!(
                                        "   consis: decreasing angular cumm. prob for {} at {} ->{}{}",
                                        nm,
                                        e14(e),
                                        e13(ep),
                                        e14(co)
                                    ));
                                    nerr += 1;
                                }
                                cclast = ccc;
                            }
                        }
                    }
                }
            }
        }
    }

    //--check unresolved-range probability tables
    let iurpt = f.iurpt;
    if iurpt != 0 {
        c.io.so("\n check probability tables\n ------------------------");
        let nure = x(xss, iurpt);
        let nurb = x(xss, iurpt + 1);
        let lurt = x(xss, iurpt + 2);
        let luri = x(xss, iurpt + 3);
        let lura = x(xss, iurpt + 4);
        let lurf = x(xss, iurpt + 5);
        c.io.so(&format!(
            "\n     number of energies: {}\n     number of bins:     {}\n     interpolation law:  {}\n     inelastic reaction: {}\n     absorption reaction:{}",
            ffmt::i(nure, 6),
            ffmt::i(nurb, 6),
            ffmt::i(lurt, 6),
            ffmt::i(luri, 6),
            ffmt::i(lura, 6)
        ));
        if lurf == 0 {
            c.io.so("     tables are cross sections (lssf=0)");
        }
        if lurf == 1 {
            c.io.so("     tables are factors (lssf=1)");
        }
        let what = ["probability value", "total cross section/factor", "elastic cross section/factor",
            "fission cross section/factor", "capture cross section/factor", "heating cross section/factor"];
        for ie in 1..=nure {
            c.io.so(&format!("\n energy={}", e14(xss[iurpt + 5 + ie])));
            let ll = iurpt + 5 + nure + (ie - 1) * 6 * nurb;
            for ib in 1..=nurb {
                for (t, w) in what.iter().enumerate() {
                    let v = xss[ll + t as i32 * nurb + ib];
                    if v < 0.0 {
                        c.io.so(&format!(" consis: negative {}={} for bin {}", w, e14(v), ffmt::i(ib, 4)));
                        nerr += 1;
                    }
                }
            }
        }
    }

    //--check delayed neutron data
    let (ndnf, dndat, ldnd, dnd) = (f.ndnf, f.dndat, f.ldnd, f.dnd);
    if ndnf > 0 {
        c.io.so("\n check delayed neutron fractions");
        let mut l = dndat;
        let mut sum = 0.0;
        for _ in 1..=ndnf {
            l += 1;
            let nj = x(xss, l);
            l = l + 1 + 2 * nj;
            let nn = x(xss, l);
            l += nn;
            let frac = xss[l + 1];
            sum += frac;
            l = l + nn + 1;
        }
        if (sum - 1.0).abs() * 1000.0 > one {
            c.io.so("   consis: delayed fractions do not sum to one");
            nerr += 1;
        }
        c.io.so("\n check delayed neutron distributions");
        for i in 1..=ndnf {
            let mut loct = nint(xss[i - 1 + ldnd] + dnd as f64 - 1.0);
            let m = x(xss, loct + 3);
            loct = loct + 3 + 2 * m;
            loct += 1;
            let n = x(xss, loct);
            loct = loct + 1 + 2 * n;
            let m = x(xss, loct);
            loct += 2 * m;
            loct += 1;
            let ne = x(xss, loct);
            let mut loci = x(xss, 1 + ne + loct) + dnd - 1;
            let n = x(xss, loci + 1);
            loci += 1;
            let (mut xlast, mut clast) = (0.0, 0.0);
            for j in 1..=n {
                let xv = xss[j + loci];
                let cv = xss[j + loci + 2 * n];
                if j > 1 {
                    if xv < xlast {
                        c.io.so("   consis: delayed spectrum energies not monotonic");
                        nerr += 1;
                    }
                    if cv < clast {
                        c.io.so("   consis: delayed spectrum cummulative probs not monotonic");
                        nerr += 1;
                    }
                }
                xlast = xv;
                clast = cv;
            }
        }
    }

    //--check detailed photon data
    let (ntrp, lsigp, sigp, ldlwp, dlwp, gpd, mtrp) = (f.ntrp, f.lsigp, f.sigp, f.ldlwp, f.dlwp, f.gpd, f.mtrp);
    if ntrp != 0 {
        //--total photon production cross section
        c.io.so("\n check photon production sum");
        for ie in 1..=nes {
            let e = xss[esz + ie - 1];
            let mut gsum = 0.0;
            for i in 1..=ntrp {
                let mut loct = nint(xss[i - 1 + lsigp] + sigp as f64 - 1.0);
                let loc1 = nint(xss[i - 1 + ldlwp] + dlwp as f64 - 1.0);
                let mftype = x(xss, loct);
                if mftype == 13 {
                    loct += 1;
                    let j = ie - x(xss, loct) + 1;
                    if j >= 1 && j <= x(xss, loct + 1) {
                        gsum += xss[loct + 1 + j];
                    }
                } else {
                    loct += 1;
                    let mtmult = x(xss, loct);
                    for ii in 1..=ntr {
                        let mi = x(xss, mtr + ii - 1);
                        if mtmult == mi || (mtmult == 18 && (mi == 19 || mi == 20 || mi == 21 || mi == 38)) {
                            let k = nint(xss[lsig + ii - 1] + sig as f64 - 1.0);
                            let iaa = x(xss, k);
                            let naa = x(xss, k + 1);
                            if ie >= iaa && ie < iaa + naa {
                                let mut locv = loct + 1;
                                let locc = locv;
                                let m = x(xss, locv);
                                locv = locv + 1 + 2 * m;
                                let n = x(xss, locv);
                                let law = x(xss, loc1 + 1);
                                let mut iflag = 0;
                                if law != 2 {
                                    iflag = 1;
                                }
                                if m != 0 || n > 2 {
                                    iflag = 1;
                                }
                                if xss[locv + 3] != xss[locv + 4] {
                                    iflag = 1;
                                }
                                if iflag == 0 {
                                    gsum += xss[locv + 3] * xss[2 + k + ie - iaa];
                                } else {
                                    let y = terpc(c, e, xss, locc);
                                    gsum += y * xss[2 + k + ie - iaa];
                                }
                            }
                        }
                    }
                }
            }
            let gg = xss[gpd + ie - 1];
            if (gg - gsum).abs() > gg / 10000.0 {
                nerr += 1;
                c.io.so(&format!("   consis: mismatch at{}  gpd={}  sum={}", e14(e), e14(gg), e14(gsum)));
            }
        }

        //--photon production distributions
        c.io.so("\n check photon distributions");
        for i in 1..=ntrp {
            let mut loct = nint(xss[i - 1 + ldlwp] + dlwp as f64 - 1.0);
            let law = x(xss, loct + 1);
            let nm = ffmt::i(nint(xss[i - 1 + mtrp]), 6);
            if law == 4 {
                loct += 3;
                let m = x(xss, loct);
                if m != 0 {
                    loct += 2 * m;
                }
                loct += 1;
                let n = x(xss, loct);
                loct = loct + 1 + 2 * n;
                let m = x(xss, loct);
                if m != 0 {
                    loct += 2 * m;
                }
                loct += 1;
                let ne = x(xss, loct);
                for ie in 1..=ne {
                    let e = xss[ie + loct];
                    let mut loci = nint(xss[ie + ne + loct] + dlwp as f64 - 1.0);
                    let n = x(xss, loci + 1);
                    loci += 1;
                    let mut clast = 0.0;
                    for j in 1..=n {
                        let ep = xss[j + loci];
                        let cc = xss[j + 2 * n + loci];
                        if cc < zero || cc > oplus {
                            c.io.so(&format!("   consis: bad cumm. prob. for {}at{} ->{}", nm, e14(e), e13(ep)));
                            nerr += 1;
                        }
                        if cc < clast {
                            c.io.so(&format!("   consis:decreasing cumm. prob for {} at {} ->{}", nm, e14(e), e13(ep)));
                            nerr += 1;
                        }
                        clast = cc;
                    }
                }
            }
        }
    }

    //--do consistency checks for particle production
    let (ntype, ptype, ploct, ntro) = (f.ntype, f.ptype, f.ploct, f.ntro);
    if ntype != 0 {
        c.io.so("\n checking particle production sections");
        for i in 1..=ntype {
            let ipt = x(xss, ptype + i - 1);
            match ipt {
                1 => c.io.so("\n   neutron production:"),
                9 => c.io.so("\n   proton production:"),
                31 => c.io.so("\n   deuteron production:"),
                32 => c.io.so("\n   triton production:"),
                33 => c.io.so("\n   he-3 production:"),
                34 => c.io.so("\n   alpha production:"),
                _ => {}
            }
            c.io.so("\n   checking energy distributions");
            let p = ploct + 10 * (i - 1);
            let mtrh = x(xss, p + 1);
            let nmtr = x(xss, ntro + i - 1);
            let ldlwh = x(xss, p + 7);
            let dlwh = x(xss, p + 8);
            for imt in 1..=nmtr {
                let mt = x(xss, mtrh + imt - 1);
                let name = fix(&mtname(iverf, mt, izai), 10);
                let nm = trim(&name);
                let l1 = x(xss, ldlwh + imt - 1);
                let l2 = dlwh + l1 - 1;
                let law = x(xss, l2 + 1);
                let mut l3 = dlwh + x(xss, l2 + 2) - 1;
                if law == 4 || law == 44 || law == 61 {
                    let j = x(xss, l3);
                    if j != 0 {
                        l3 += 2 * j;
                    }
                    l3 += 1;
                    let ne = x(xss, l3);
                    for ie in 1..=ne {
                        let e = xss[l3 + ie];
                        let mut loci = x(xss, l3 + ne + ie) + dlwh - 1;
                        let nn = x(xss, loci + 1);
                        loci += 1;
                        let mut clast = 0.0;
                        for j in 1..=nn {
                            let ep = xss[j + loci];
                            let cc = xss[j + 2 * nn + loci];
                            if law == 4 {
                                if cc < zero || cc > oplus {
                                    c.io.so(&format!("   consis: bad law4 cumm. prob for {} at {} ->{}", nm, e14(e), e13(ep)));
                                    nerr += 1;
                                }
                                if cc < clast {
                                    c.io.so(&format!(
                                        "   consis: decreasing law4 cumm. prob for {} at {} ->{}",
                                        nm,
                                        e14(e),
                                        e13(ep)
                                    ));
                                    nerr += 1;
                                }
                                clast = cc;
                            } else if law == 44 {
                                let r = xss[j + 3 * nn + loci];
                                if cc < zero || cc > oplus {
                                    c.io.so(&format!(
                                        "   consis:   bad law44 cumm. prob for {} at {} ->{}",
                                        nm,
                                        e14(e),
                                        e13(ep)
                                    ));
                                    nerr += 1;
                                }
                                if cc < clast {
                                    c.io.so(&format!(
                                        "   consis: decreasing law44 cumm. prob for {} at {} ->{}",
                                        nm,
                                        e14(e),
                                        e13(ep)
                                    ));
                                    nerr += 1;
                                }
                                if r < zero || r > oplus {
                                    c.io.so(&format!(
                                        "   consis: bad law44 kalbach r for {} at {} ->{}",
                                        nm,
                                        e14(e),
                                        e13(ep)
                                    ));
                                    nerr += 1;
                                }
                                clast = cc;
                            } else {
                                if cc < zero || cc > oplus {
                                    c.io.so(&format!(" consis: bad law61 cumm. prob for {} at {} ->{}", nm, e14(e), e13(ep)));
                                    nerr += 1;
                                }
                                if cc < clast {
                                    c.io.so(&format!(
                                        "   consis: decreasing law61 cumm. prob for {} at {} ->{}",
                                        nm,
                                        e14(e),
                                        e13(ep)
                                    ));
                                    nerr += 1;
                                }
                                clast = cc;
                                let locj = nint(xss[j + 3 * nn + loci] + dlwh as f64 - 1.0);
                                let nmu = x(xss, locj + 1);
                                let mut cclast = 0.0;
                                for k in 1..=nmu {
                                    let co = xss[locj + 1 + k];
                                    let ccc = xss[locj + 1 + 2 * nmu + k];
                                    if ccc < zero || ccc > oplus {
                                        c.io.so(&format!(
                                            "   consis: bad law61 angular cumm. prob. for {} at{} ->{}{}",
                                            nm,
                                            e14(e),
                                            e13(ep),
                                            e14(co)
                                        ));
                                        nerr += 1;
                                    }
                                    if ccc < cclast {
                                        c.io.so(&format!(
                                            "   consis: decreasing angular cumm. prob for {} at {} ->{}{}",
                                            nm,
                                            e14(e),
                                            e13(ep),
                                            e14(co)
                                        ));
                                        nerr += 1;
                                    }
                                    cclast = ccc;
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    if nerr == 0 {
        c.io.so("\n no problems found");
    } else {
        c.io.so(&format!("\n{} problems found", ffmt::i(nerr, 5)));
        c.mess("consis", "consistency problems found", " ");
    }
}

/// `epmax=(sqrt(e)-sqrt(aprime*e/(aw0+awi)**2))**2` of `consis`.
fn cm_epmax(e: f64, aprime: f64, aw0: f64, awi: f64) -> f64 {
    let s = aw0 + awi;
    let d = sqrt(e) - sqrt(aprime * e / (s * s));
    d * d
}

fn sp(n: usize) -> String {
    " ".repeat(n)
}

/// `(12x,'nr =',i4)` and, if `nr>0`, the NBT and INT lines; `l` moves
/// past the NBT and INT values.
fn nr_lines(c: &mut Ctx, xss: &RV, lead: usize, l: &mut i32) -> i32 {
    let j = nint(xss[*l]);
    c.io.so(&format!("{}nr ={}", sp(lead), ffmt::i(j, 4)));
    if j != 0 {
        let v: Vec<i32> = (1..=j).map(|i| nint(xss[*l + i])).collect();
        c.io.so(&ilines(lead, "nbt(i=1,nr) = ", &v));
        *l += j;
        let v: Vec<i32> = (1..=j).map(|i| nint(xss[*l + i])).collect();
        c.io.so(&ilines(lead, "int(i=1,nr) = ", &v));
        *l += j;
    }
    j
}

fn vals(xss: &RV, l: i32, n: i32) -> Vec<f64> {
    (1..=n).map(|i| xss[l + i]).collect()
}

/// The table `(1x,2('        energy           pdf           cdf')/1x,
/// 2('  ------------  ------------  ------------')/(1x,1p,6e14.6))` of
/// `n` (energy, pdf, cdf) triplets at `xss(loc+j)`, `xss(loc+n+j)`,
/// `xss(loc+2n+j)`.
fn trip_table(xss: &RV, loc: i32, n: i32) -> String {
    let mut v = Vec::new();
    for j in 1..=n {
        v.push(xss[j + loc]);
        v.push(xss[j + n + loc]);
        v.push(xss[j + 2 * n + loc]);
    }
    format!(
        " {}\n {}\n{}",
        "        energy           pdf           cdf".repeat(2),
        "  ------------  ------------  ------------".repeat(2),
        rows(6, &v)
    )
}

/// `(/6x,' incident energy = ',1p,e14.6,'   intt =',i2,'    nd = ',i4,
/// '    np = ',i4//` + the triplet table.
fn inc_trip(e: f64, intt: i32, nd: i32, n: i32, xss: &RV, loc: i32) -> String {
    format!(
        "\n       incident energy = {}   intt ={}    nd = {}    np = {}\n\n{}",
        e14(e),
        ffmt::i(intt, 2),
        ffmt::i(nd, 4),
        ffmt::i(n, 4),
        trip_table(xss, loc, n)
    )
}

/// The law 61 secondary-energy blocks (`acepdd` and `acepcp`).
fn law61_sec(c: &mut Ctx, xss: &RV, loci: i32, nn: i32, base: i32) {
    for ip in 1..=nn {
        let locj = nint(xss[ip + 3 * nn + loci] + base as f64);
        let intmu = nint(xss[locj]);
        let nmu = nint(xss[locj + 1]);
        c.io.so(&format!(
            "\n       secondary energy = {}\n                    pdf = {}\n                    cdf = {}\n                  intmu = {}\n                    nmu = {}\n         cosine           pdf           cdf        cosine           pdf           cdf\n   ------------  ------------  ------------  ------------  ------------  ------------",
            e14(xss[ip + loci]),
            e14(xss[ip + nn + loci]),
            e14(xss[ip + 2 * nn + loci]),
            ffmt::i(intmu, 8),
            ffmt::i(nmu, 8)
        ));
        let mut imu = 1;
        while imu <= nmu {
            let a = |k: i32| e14(xss[locj + 1 + k]);
            if imu == nmu {
                c.io.so(&format!(" {}{}{}", a(imu), a(nmu + imu), a(2 * nmu + imu)));
            } else {
                c.io.so(&format!(
                    " {}{}{}{}{}{}",
                    a(imu),
                    a(nmu + imu),
                    a(2 * nmu + imu),
                    a(imu + 1),
                    a(nmu + imu + 1),
                    a(2 * nmu + imu + 1)
                ));
            }
            imu += 2;
        }
    }
}

/// The cumulative angular table lines `(1p,2x,6e16.6)` (`aceprt` and
/// `acepcp`).
fn cum_ang(c: &mut Ctx, xss: &RV, k: i32, np: i32) {
    let a = |i: i32| ffmt::e1p(xss[i], 16, 6);
    let mut j = 1;
    while j <= np {
        if j < np {
            c.io.so(&format!(
                "  {}{}{}{}{}{}",
                a(k + j),
                a(k + np + j),
                a(k + 2 * np + j),
                a(k + j + 1),
                a(k + np + j + 1),
                a(k + 2 * np + j + 1)
            ));
        } else {
            c.io.so(&format!("  {}{}{}", a(k + j), a(k + np + j), a(k + 2 * np + j)));
        }
        j += 2;
    }
}

const CUM_HEAD: &str = "\n            cosine             pdf             cdf          cosine             pdf             cdf\n      ------------    ------------    ------------    ------------    ------------    ------------";

/// The equally-probable bin table lines of the angular distributions.
fn bin_table(c: &mut Ctx, xss: &RV, loc: &[i32], ic: usize, nbin1: i32) {
    for j in 1..=nbin1 {
        let mut s = format!(" {}", ffmt::i(j, 4));
        for m in 0..ic {
            if loc[m] != 0 {
                let i = loc[m] + j - 1;
                s.push_str(&ffmt::e1p(xss[i], 14, 5));
            } else {
                s.push_str(&sp(14));
            }
        }
        c.io.so(&s);
    }
}

/// The `energy` header and the energy line of a bin table.
fn bin_head(c: &mut Ctx, energies: &[f64]) {
    let mut s = sp(6);
    for _ in 0..energies.len() {
        s.push_str("    energy    ");
    }
    c.io.so(&s);
    let mut s = sp(5);
    for e in energies {
        s.push_str(&ffmt::e1p(*e, 14, 5));
    }
    c.io.so(&s);
    c.io.so("\n");
}

impl Acer {
    /// `aceprt`: print the ACE file from the information in memory.
    pub fn aceprt(&mut self, c: &mut Ctx, xss: &RV, hk: &str) {
        let iverf = c.iverf;
        {
            let f = &self.fc;
            let i10 = |v: i32| ffmt::i(v, 10);
            let bx = |t: &str, n: usize, lab: &str, v: i32| format!("      {}{}{}{}", t, sp(n), lab, i10(v));
            let lb = |n: usize, lab: &str, v: i32| format!("{}{}{}", sp(n), lab, i10(v));
            let blank = "*                     *";
            let star = "***********************";
            let lines = vec![
                format!("{}{}zaid {}", "\n".repeat(8), sp(38), fix(&f.hz, 13)),
                format!("{}awr{}", sp(39), ffmt::f(f.aw0, 10, 3)),
                format!("{}temp{}", sp(38), ffmt::e1p(f.tz, 10, 2)),
                format!("{}date{}", sp(38), fix(&f.hd, 10)),
                format!("{}mat{}", sp(39), fix(&f.hm, 10)),
                format!("      {}", star),
                bx(blank, 9, "len2", f.len2),
                bx("*        fast         *", 10, "nes", f.nes),
                bx(blank, 10, "ntr", f.ntr),
                bx("*   ace format file   *", 11, "nr", f.nr),
                bx(blank, 9, "ntrp", f.ntrp),
                bx("*     processed by    *", 8, "ntype", f.ntype),
                bx(blank, 9, "ndnf", f.ndnf),
                bx("*        njoy         *", 12, "z", f.iz),
                bx(blank, 12, "a", f.ia),
                bx(star, 12, "s", f.is),
                lb(39, "esz", f.esz),
                lb(40, "nu", f.nu),
                lb(39, "mtr", f.mtr),
                lb(39, "lqr", f.lqr),
                lb(39, "tyr", f.tyr),
                lb(38, "lsig", f.lsig),
                lb(39, "sig", f.sig),
                lb(38, "land", f.land),
                lb(39, "and", f.and),
                lb(38, "ldlw", f.ldlw),
                String::new(),
                lb(39, "dlw", f.dlw),
                lb(39, "gpd", f.gpd),
                lb(38, "mtrp", f.mtrp),
                lb(37, "lsigp", f.lsigp),
                lb(38, "sigp", f.sigp),
                lb(37, "landp", f.landp),
                lb(38, "andp", f.andp),
                lb(37, "ldlwp", f.ldlwp),
                lb(38, "dlwp", f.dlwp),
                lb(40, "yp", f.yp),
                lb(39, "fis", f.fis),
                lb(39, "end", f.end),
                lb(37, "iurpt", f.iurpt),
                lb(39, "nud", f.nud),
                lb(37, "dndat", f.dndat),
                lb(38, "ldnd", f.ldnd),
                lb(39, "dnd", f.dnd),
                lb(37, "ptype", f.ptype),
                lb(38, "ntro", f.ntro),
                lb(37, "ploct", f.ploct),
                String::new(),
                String::new(),
                format!("      hk---{}", fix(hk, 70)),
            ];
            c.io.so(&lines.join("\n"));
        }

        //--temporarily change pointers
        {
            let f = &mut self.fc;
            f.esz -= 1;
            f.mtr -= 1;
            f.tyr -= 1;
            f.lsig -= 1;
            f.sig -= 1;
            f.and -= 1;
            f.ldlw -= 1;
            f.dlw -= 1;
            f.lqr -= 1;
        }
        let f = &self.fc;
        let (esz, mtr, tyr, lsig, sig, and, ldlw, lqr) = (f.esz, f.mtr, f.tyr, f.lsig, f.sig, f.and, f.ldlw, f.lqr);
        let (nes, ntr, nr, land, gpd, izai, nbina) = (f.nes, f.ntr, f.nr, f.land, f.gpd, f.izai, f.nbina);
        let x = |k: i32| nint(xss[k]);
        let e15 = |v: f64| ffmt::e1p(v, 15, 6);

        //--print reaction descriptions
        c.io.so("\n\n       reaction descriptors\n       --------------------");
        c.io.so("\n       reaction        mt     tyr      lsig      land      ldlw              emin           emax              q\n       --------        --     ---      ----      ----      ----      ------------   ------------   ------------");
        let lll = x(land);
        c.io.so(&format!(
            "       elastic          2{}{}{}{}{}",
            sp(16),
            ffmt::i(lll, 12),
            sp(13),
            e15(xss[esz + 1]),
            e15(xss[esz + nes])
        ));
        for i in 1..=ntr {
            let k = nint(xss[lsig + i] + sig as f64);
            let iaa = x(k);
            let ib = iaa + x(k + 1) - 1;
            let ic = x(mtr + i);
            let name = ptitle(iverf, ic, izai);
            let i1 = x(mtr + i);
            let i2 = x(tyr + i);
            let i3 = x(lsig + i);
            if i <= nr {
                let i4 = x(land + i);
                let i5 = x(ldlw + i);
                c.io.so(&format!(
                    "       {}{}{}{}{}{}   {}{}{}",
                    name,
                    ffmt::i(i1, 8),
                    ffmt::i(i2, 8),
                    ffmt::i(i3, 10),
                    ffmt::i(i4, 10),
                    ffmt::i(i5, 10),
                    e15(xss[esz + iaa]),
                    e15(xss[esz + ib]),
                    e15(xss[lqr + i])
                ));
            } else {
                c.io.so(&format!(
                    "       {}{}{}{}{}{}{}{}",
                    name,
                    ffmt::i(i1, 8),
                    ffmt::i(i2, 8),
                    ffmt::i(i3, 10),
                    sp(23),
                    e15(xss[esz + iaa]),
                    e15(xss[esz + ib]),
                    e15(xss[lqr + i])
                ));
            }
        }

        //--print esz block plus gpd cross sections
        let iaa = esz + nes;
        let ib = iaa + nes;
        let ic = ib + nes;
        let id = ic + nes;
        let ig = gpd - 1;
        for i in 1..=nes {
            if i % 57 == 1 {
                let head = "1\n      i     energy            total         absorption     elastic        heating";
                if gpd > 0 {
                    c.io.so(&format!(
                        "{}       gamma prod\n ------   --------------{}",
                        head,
                        "   ------------".repeat(5)
                    ));
                }
                if gpd == 0 {
                    c.io.so(&format!("{}\n ------   --------------{}", head, "   ------------".repeat(4)));
                }
            }
            let mut s = format!(
                " {}{}{}{}{}{}",
                ffmt::i(i, 6),
                ffmt::e1p(xss[esz + i], 17, 8),
                e15(xss[iaa + i]),
                e15(xss[ib + i]),
                e15(xss[ic + i]),
                e15(xss[id + i])
            );
            if gpd != 0 {
                s.push_str(&e15(xss[ig + i]));
            }
            c.io.so(&s);
        }

        //--print nonelastic cross sections
        let list = (ntr + 5) / 6;
        for l in 1..=list {
            let na = (l - 1) * 6 + 1;
            let nb = (na + 5).min(ntr);
            let nc = (nb - na + 1) as usize;
            let mut iaa = nes;
            let mut ib = 1;
            let mut imn = [0i32; 8];
            let mut imx = [0i32; 8];
            let mut loc = [0i32; 8];
            let mut title: Vec<String> = Vec::new();
            for (j, n) in (na..=nb).enumerate() {
                let mut k = nint(xss[lsig + n] + sig as f64);
                imn[j] = x(k);
                iaa = iaa.min(imn[j]);
                k += 1;
                loc[j] = k;
                imx[j] = imn[j] + x(k) - 1;
                ib = ib.max(imx[j]);
                let kk = x(mtr + n).abs();
                title.push(ptitle(iverf, kk, izai));
            }
            for m in iaa..=ib {
                if (m + 1 - iaa) % 57 == 1 {
                    let mut s = "1\n      i     energy           ".to_string();
                    for (ii, t) in title.iter().enumerate() {
                        if ii > 0 {
                            s.push_str(&sp(5));
                        }
                        s.push_str(t);
                    }
                    c.io.so(&s);
                    c.io.so(&format!(" ------   --------------{}", "   ------------".repeat(nc)));
                }
                let mut s = format!(" {}{}", ffmt::i(m, 6), ffmt::e1p(xss[esz + m], 17, 8));
                for i in 0..nc {
                    if m >= imn[i] && m <= imx[i] {
                        let j = loc[i] + m - imn[i] + 1;
                        s.push_str(&e15(xss[j]));
                    } else {
                        s.push_str(&sp(15));
                    }
                }
                c.io.so(&s);
            }
        }

        //--print angular distributions
        let hlabl1 = [" elastic  ", "   center ", "of mass   "];
        let hlabl2 = ["     labor", "atory     "];
        for nn in 1..=nr + 1 {
            let n = nn - 1;
            let mut na = x(land + n);
            if na > 0 {
                na += and;
                let mut title = [String::new(), String::new(), String::new()];
                if n == 0 {
                    for itl in 0..3 {
                        title[itl] = hlabl1[itl].to_string();
                    }
                } else {
                    let j = x(mtr + n).abs();
                    title[0] = ptitle(iverf, j, izai);
                    if xss[tyr + n] <= 0.0 {
                        title[1] = hlabl1[1].to_string();
                        title[2] = hlabl1[2].to_string();
                    } else {
                        title[1] = hlabl2[0].to_string();
                        title[2] = hlabl2[1].to_string();
                    }
                }
                let ne = x(na);
                let nb = na + ne;

                //--check on elastic format
                let k = x(nb + 1);
                if k >= 0 {
                    //--equally-probable bins format
                    let list = (ne + 7) / 8;
                    let nbin1 = nbina + 1;
                    for l in 1..=list {
                        let iaa = (l - 1) * 8 + 1;
                        let ib = ne.min(iaa + 7);
                        let ic = (ib - iaa + 1) as usize;
                        let mut loc = Vec::new();
                        for m in iaa..=ib {
                            let mut k = x(m + nb);
                            if k > 0 {
                                k += and;
                            }
                            loc.push(k);
                        }
                        c.io.so(&format!(
                            "1\n\n\n{}angular distributions for {} reaction in the {}{} system\n\n",
                            sp(22),
                            title[0],
                            title[1],
                            title[2]
                        ));
                        if l == 1 {
                            c.io.so(&format!("      ne ={}", ffmt::i(ne, 4)));
                            c.io.so("");
                        }
                        let ev: Vec<f64> = (iaa..=ib).map(|i| xss[i + na]).collect();
                        bin_head(c, &ev);
                        bin_table(c, xss, &loc, ic, nbin1);
                    }
                } else {
                    //--cummulative-distribution format
                    c.io.so(&format!(
                        "1\n\n\n{}angular distributions for {} reaction in the {}{} system\n\n",
                        sp(16),
                        title[0],
                        title[1],
                        title[2]
                    ));
                    c.io.so(&format!("      ne ={}", ffmt::i(ne, 4)));
                    for i in 1..=ne {
                        let e = xss[na + i];
                        let mut k = nint(xss[nb + i].abs()) + and;
                        let int = x(k);
                        let np = x(k + 1);
                        k += 1;
                        c.io.so(&format!(
                            "\n      incident particle energy ={}    int ={}    np ={}",
                            e14(e),
                            ffmt::i(int, 2),
                            ffmt::i(np, 3)
                        ));
                        c.io.so(CUM_HEAD);
                        cum_ang(c, xss, k, np);
                    }
                }
            }
        }

        //--print fission nu data, if present
        let nu = f.nu;
        let mut jnu = 0;
        if nu != 0 {
            c.io.so("1\n    fission nu data for any of the reactions mt = 18 or 19,20,21,38\n");
            let mut l = nu;
            let mut j = x(l);
            let kf = j;
            let mut idone = 0;
            while idone == 0 {
                if kf < 0 {
                    l += 1;
                    jnu += 1;
                    j = x(l);
                    if jnu == 1 {
                        c.io.so(" prompt nu\n ---------\n");
                    }
                    if jnu == 2 {
                        c.io.so(" total nu\n --------\n");
                    }
                }

                //--print fission nu, polynomial form
                if j != 2 {
                    c.io.so(&format!(
                        "            lnu = {}{}polynomial nu, nu = sum(c,i)*(e**(i-1))",
                        ffmt::i(j, 2),
                        sp(14)
                    ));
                    l += 1;
                    j = x(l);
                    c.io.so(&format!("            nc ={}", ffmt::i(j, 4)));
                    c.io.so(&vlines(12, "c(i=1,nc) =   ", 0, 6, 14, 6, &vals(xss, l, j)));
                    l += j;

                //--print fission nu, tabular form
                } else {
                    c.io.so(&format!("            lnu = {}{}tabular nu", ffmt::i(j, 2), sp(24)));
                    l += 1;
                    nr_lines(c, xss, 12, &mut l);
                    l += 1;
                    j = x(l);
                    c.io.so(&format!("            ne ={}", ffmt::i(j, 4)));
                    c.io.so(&vlines(12, "e(i=1,ne) =   ", 0, 6, 14, 6, &vals(xss, l, j)));
                    l += j;
                    c.io.so(&vlines(12, "nu(i=1,ne) =  ", 0, 6, 14, 6, &vals(xss, l, j)));
                    l += j;
                }
                idone = 1;
                if jnu == 1 && kf < 0 {
                    idone = 0;
                }
            }
        }

        //--print energy distributions for secondary neutrons
        if nr != 0 {
            acepdd(c, &self.fc, xss);
        }

        //--print unresolved-range probability tables
        let f = &self.fc;
        let iurpt = f.iurpt;
        if iurpt != 0 {
            c.io.so("1\n unresolved-range probability tables\n -----------------------------------");
            let nure = x(iurpt);
            let nurb = x(iurpt + 1);
            let lurt = x(iurpt + 2);
            let luri = x(iurpt + 3);
            let lura = x(iurpt + 4);
            let lurf = x(iurpt + 5);
            c.io.so(&format!(
                "\n     number of energies: {}\n     number of bins:     {}\n     interpolation law:  {}\n     inelastic reaction: {}\n     absorption reaction:{}",
                ffmt::i(nure, 6),
                ffmt::i(nurb, 6),
                ffmt::i(lurt, 6),
                ffmt::i(luri, 6),
                ffmt::i(lura, 6)
            ));
            if lurf == 0 {
                c.io.so("     tables are cross sections");
            }
            if lurf == 1 {
                c.io.so("     tables are factors");
            }
            for ie in 1..=nure {
                c.io.so(&format!("\n energy={}", e14(xss[iurpt + 5 + ie])));
                c.io.so("   bin     prob           tot          elas          fiss          capt          heat\n   ---   ------   -----------   -----------  ------------   -----------   -----------");
                for ib in 1..=nurb {
                    let ll = iurpt + 5 + nure + (ie - 1) * 6 * nurb;
                    let mut s = format!("{}{}", ffmt::i(ib, 6), ffmt::f(xss[ll + ib], 9, 4));
                    for t in 1..=5 {
                        s.push_str(&e14(xss[ll + t * nurb + ib]));
                    }
                    c.io.so(&s);
                }
            }
        }

        //--print delayed neutron data
        let (nud, ndnf, dndat, ldnd, dnd) = (f.nud, f.ndnf, f.dndat, f.ldnd, f.dnd);
        if nud > 0 {
            //--delayed nubar
            c.io.so("1\n delayed nubar data\n ------------------\n");
            let mut l = nud;
            let j = x(l);
            c.io.so(&format!("            lnu = {}{}tabular nu", ffmt::i(j, 2), sp(24)));
            l += 1;
            nr_lines(c, xss, 12, &mut l);
            l += 1;
            let j = x(l);
            c.io.so(&format!("            ne ={}", ffmt::i(j, 4)));
            c.io.so(&vlines(12, "e(i=1,ne) =   ", 0, 6, 14, 6, &vals(xss, l, j)));
            l += j;
            c.io.so(&vlines(12, "nu(i=1,ne) =  ", 0, 6, 14, 6, &vals(xss, l, j)));

            //--precursor information
            c.io.so("\n precursor information\n ---------------------");
            let mut l = dndat;
            for i in 1..=ndnf {
                c.io.so(&format!(
                    "\n      decay constant{} of{} (per shake) ={}",
                    ffmt::i(i, 3),
                    ffmt::i(ndnf, 3),
                    ffmt::e1p(xss[l], 13, 5)
                ));
                c.io.so("\n      delayed fraction");
                l += 1;
                let nn = x(l);
                c.io.so(&format!("            nr ={}", ffmt::i(nn, 4)));
                if nn != 0 {
                    let v: Vec<i32> = (1..=nn).map(|j| x(j + l)).collect();
                    c.io.so(&ilines(12, "nbt(i=1,nr) = ", &v));
                    let v: Vec<i32> = (1..=nn).map(|j| x(j + nn + l)).collect();
                    c.io.so(&ilines(12, "int(i=1,nr) = ", &v));
                    l += 2 * nn;
                }
                l += 1;
                let j = x(l);
                c.io.so(&format!("            ne ={}", ffmt::i(j, 4)));
                c.io.so(&vlines(12, "e(i=1,ne) =   ", 0, 6, 14, 6, &vals(xss, l, j)));
                l += j;
                c.io.so(&vlines(12, "p(i=1,ne) =   ", 0, 6, 14, 6, &vals(xss, l, j)));
                l = l + j + 1;
            }

            //--precursor energy distributions
            c.io.so("\n delayed neutron energy distributions by precursor\n -------------------------------------------------");
            let mut l = 0;
            let mut k = 3;
            for i in 1..=ndnf {
                let nlaw = 1;
                let mut loct = nint(xss[i - 1 + ldnd] + dnd as f64 - 1.0);
                let law = x(loct + 1);
                if law == 4 {
                    l += 1;
                    if l > 1 {
                        c.io.so("\n");
                    }
                    if l > 1 {
                        k = 1;
                    }
                    c.io.so(&format!(
                        "\n\n   energy distribution for delayed neutrons from precursor {} of{}",
                        ffmt::i(i, 3),
                        ffmt::i(ndnf, 3)
                    ));
                    c.io.so(&format!(
                        "\n    law ={}{}st of{} laws\n",
                        ffmt::i(law, 2),
                        ffmt::i(nlaw, 5),
                        ffmt::i(nlaw, 2)
                    ));
                    k += 3;
                    let m = x(loct + 3);
                    loct += 3;
                    c.io.so("        probability of law");
                    c.io.so(&format!("            nr ={}", ffmt::i(m, 4)));
                    if m != 0 {
                        let v: Vec<i32> = (1..=m).map(|j| x(j + loct)).collect();
                        c.io.so(&ilines(12, "nbt(i=1,nr) = ", &v));
                        let v: Vec<i32> = (1..=m).map(|j| x(j + m + loct)).collect();
                        c.io.so(&ilines(12, "int(i=1,nr) = ", &v));
                        k += 4;
                        loct += 2 * m;
                    }
                    loct += 1;
                    let n = x(loct);
                    c.io.so(&format!("            ne ={}", ffmt::i(n, 4)));
                    c.io.so(&vlines(12, "e(i=1,ne) =   ", 0, 6, 14, 6, &vals(xss, loct, n)));
                    c.io.so(&vlines(12, "p(i=1,ne) =   ", 0, 6, 14, 6, &vals(xss, loct + n, n)));
                    k += 3;
                    loct = loct + 1 + 2 * n;
                    c.io.so("\n");
                    c.io.so("        data for law");
                    k += 2;
                    let m = x(loct);
                    c.io.so(&format!("            nr ={}", ffmt::i(m, 4)));
                    if m != 0 {
                        k += 4;
                        let v: Vec<i32> = (1..=m).map(|j| x(j + loct)).collect();
                        c.io.so(&ilines(12, "nbt(i=1,nr) = ", &v));
                        let v: Vec<i32> = (1..=m).map(|j| x(j + m + loct)).collect();
                        c.io.so(&ilines(12, "int(i=1,nr) = ", &v));
                        loct += 2 * m;
                    }
                    loct += 1;
                    let ne = x(loct);
                    c.io.so(&format!("            ne ={}", ffmt::i(ne, 4)));
                    if m == 0 {
                        k += 1;
                    }
                    for ie in 1..=ne {
                        let eg = xss[ie + loct];
                        let mut loci = x(ie + ne + loct) + dnd - 1;
                        let intt = x(loci);
                        let n = x(loci + 1);
                        loci += 1;
                        if ie != 1 && k + 6 + n >= 57 {
                            c.io.so("\n");
                            k = 1;
                        }
                        c.io.so(&format!(
                            "\n       incident energy = {}   intt ={}    np = {}\n\n{}",
                            e14(eg),
                            ffmt::i(intt, 2),
                            ffmt::i(n, 4),
                            trip_table(xss, loci, n)
                        ));
                        k = k + n + 6;
                    }
                }
            }
        }

        //--old-style gamma production matrix
        let (mtrp, negn, nbinp) = (f.mtrp, f.negn, f.nbinp);
        if gpd != 0 && negn != 0 && mtrp > gpd + nes {
            let mut l = gpd + nes - 1;
            c.io.so("1\n\n gamma production energy distribution\n ------------------------------------\n");
            c.io.so(&format!(
                "\n       neutron energy{}equally-probable gamma energies\n       --------------{}-------------------------------\n",
                sp(35),
                sp(35)
            ));
            for i in 1..=negn {
                let v: Vec<f64> = (1..=nbinp).map(|k| xss[l + k]).collect();
                let mut s = format!("\n{} {}   ", ffmt::i(i, 6), ffmt::e1p(f.egn[(i - 1) as usize], 12, 4));
                for (q, ch) in v.chunks(10).enumerate() {
                    if q > 0 {
                        s.push('\n');
                        s.push_str(&sp(22));
                    }
                    for y in ch {
                        s.push_str(&ffmt::f(*y, 10, 4));
                    }
                }
                c.io.so(&s);
                l += nbinp;
            }
        }

        //--print detailed photon production
        if f.ntrp != 0 {
            aceppp(c, &self.fc, xss);
        }

        //--restore pointers
        {
            let f = &mut self.fc;
            f.esz += 1;
            f.mtr += 1;
            f.tyr += 1;
            f.lsig += 1;
            f.sig += 1;
            f.and += 1;
            f.ldlw += 1;
            f.dlw += 1;
            f.lqr += 1;
        }

        //--print out particle production data, if present.
        if self.fc.ntype != 0 {
            acepcp(c, &self.fc, xss);
        }
    }
}

/// `acepdd`: print energy and angle-energy distribution data (the
/// pointers are the decremented ones of `aceprt`).
fn acepdd(c: &mut Ctx, f: &Fc, xss: &RV) {
    let iverf = c.iverf;
    let (nr, mtr, ldlw, dlw, tyr, izai) = (f.nr, f.mtr, f.ldlw, f.dlw, f.tyr, f.izai);
    let x = |k: i32| nint(xss[k]);
    let ordnl = ["1st", "2nd", "3rd", "4th", "5th", "6th", "7th", "8th", "9th"];
    let mut title2 = String::from("\0\0\0\0\0\0\0\0\0\0");

    //--loop over all distribution reactions
    c.io.so("\n");
    for n in 1..=nr {
        let mtrn = x(mtr + n).abs();
        let title1 = ptitle(iverf, mtrn, izai);

        //--count number of laws and store locators for each
        let mut nlaw = 1;
        let mut loc = [0i32; 9];
        let mut l = nint(xss[ldlw + n] + dlw as f64);
        loc[1] = l;
        while x(l) != 0 {
            l = x(l) + dlw;
            nlaw += 1;
            loc[nlaw as usize] = l;
        }
        match izai {
            1 => title2 = fix("neutrons", 10),
            1001 => title2 = fix("protons", 10),
            1002 => title2 = fix("deuterons", 10),
            1003 => title2 = fix("tritons", 10),
            2003 => title2 = fix("he3s", 10),
            2004 => title2 = fix("alphas", 10),
            _ => {}
        }
        c.io.so(&format!(
            "1\n\n energy distribution for secondary {} from reaction {} (mt ={}) with {} law(s)",
            &title2[..9],
            title1,
            ffmt::i(mtrn, 3),
            ffmt::i(nlaw, 2)
        ));

        //--print generalized particle yield, if present.
        let mut l = x(tyr + n).abs();
        if l >= 100 {
            l = l - 100 + dlw;
            c.io.so("\n        particle yield");
            nr_lines(c, xss, 12, &mut l);
            l += 1;
            let j = x(l);
            c.io.so(&format!("            ne ={}", ffmt::i(j, 4)));
            c.io.so(&vlines(12, "e(i=1,ne) =   ", 0, 6, 14, 6, &vals(xss, l, j)));
            l += j;
            c.io.so(&vlines(12, "nu(i=1,ne) =  ", 0, 6, 14, 6, &vals(xss, l, j)));
        }

        //--print energy distributions by law
        for m in 1..=nlaw {
            let mut l = loc[m as usize] + 1;
            let law = x(l);
            l += 2;
            c.io.so(&format!(
                "\n    law = {}     {} of {} laws for reaction {}",
                ffmt::i(law, 3),
                ordnl[(m - 1) as usize],
                ffmt::i(nlaw, 2),
                title1
            ));
            c.io.so("        probability of law");
            nr_lines(c, xss, 12, &mut l);
            l += 1;
            let j = x(l);
            c.io.so(&format!("            ne ={}", ffmt::i(j, 4)));
            c.io.so(&vlines(12, "e(i=1,ne) =   ", 0, 6, 14, 6, &vals(xss, l, j)));
            l += j;
            c.io.so(&vlines(12, "p(i=1,ne) =   ", 0, 6, 14, 6, &vals(xss, l, j)));
            l = l + j + 1;
            c.io.so("        data for law");

            //--fission law
            if law == 18 {
                let j = x(l);
                if j != 2 {
                    c.io.so(&format!("            lnu =  {}polynomial nu, nu = sum(c,i)*(e**(i-1)))", sp(15)));
                    l += 1;
                    let j = x(l);
                    c.io.so("            nc =");
                    c.io.so(&vlines(12, "c(i=1,nc) =   ", 0, 6, 14, 6, &vals(xss, l, j)));
                } else {
                    c.io.so(&format!("            lnu =  {}tabular nu", sp(25)));
                    l += 1;
                    nr_lines(c, xss, 12, &mut l);
                    l += 1;
                    let j = x(l);
                    c.io.so(&format!("            ne ={}", ffmt::i(j, 4)));
                    c.io.so(&vlines(12, "e(i=1,ne) =   ", 0, 6, 14, 6, &vals(xss, l, j)));
                    l += j;
                    c.io.so(&vlines(12, "nu(i=1,ne) = ", 0, 6, 14, 6, &vals(xss, l, j)));
                }

            //--law 1
            } else if law == 1 {
                nr_lines(c, xss, 12, &mut l);
                l += 1;
                let iaa = x(l);
                let mut ib = l + iaa + 1;
                let ic = x(ib);
                c.io.so(&format!("            ne ={}", ffmt::i(iaa, 4)));
                for j in 1..=iaa {
                    c.io.so(&format!("            e({} ) = {}", ffmt::i(j, 3), e14(xss[l + j])));
                    let lab = format!("eout(i=1,{}) =", ffmt::i(ic, 3));
                    c.io.so(&vlines(12, &lab, 13, 5, 14, 6, &vals(xss, ib, ic)));
                    ib += ic;
                }

            //--law 3
            } else if law == 3 {
                c.io.so(&format!("            eout = c*(e-ec)   ec ={}     c ={}", e14(xss[l]), e14(xss[l + 1])));

            //--law 4 and law 44
            } else if law == 4 || law == 44 {
                nr_lines(c, xss, 12, &mut l);
                l += 1;
                let ne = x(l);
                c.io.so(&format!("            ne ={}", ffmt::i(ne, 4)));
                for ie in 1..=ne {
                    let e2 = xss[ie + l];
                    let mut loci = nint(xss[ie + ne + l] + dlw as f64);
                    let intt = if law == 4 { x(loci) } else { x(loci) % 10 };
                    let nd = nint(xss[loci] / 10.0);
                    let nn = x(loci + 1);
                    loci += 1;
                    if law == 4 {
                        c.io.so(&inc_trip(e2, intt, nd, nn, xss, loci));
                    } else {
                        let mut v = Vec::new();
                        for j in 1..=nn {
                            for b in 0..5 {
                                v.push(xss[j + b * nn + loci]);
                            }
                        }
                        c.io.so(&format!(
                            "\n       incident energy = {}   intt ={}    nd = {}    np = {}\n\n         energy           pdf           cdf             r             a\n   ------------  ------------  ------------  ------------  ------------\n{}",
                            e14(e2),
                            ffmt::i(intt, 2),
                            ffmt::i(nd, 4),
                            ffmt::i(nn, 4),
                            rows(5, &v)
                        ));
                    }
                }

            //--law 5
            } else if law == 5 {
                nr_lines(c, xss, 12, &mut l);
                l += 1;
                let j = x(l);
                c.io.so(&format!("            ne ={}", ffmt::i(j, 4)));
                c.io.so(&vlines(12, "e(i=1,ne) = ", 16, 5, 14, 6, &vals(xss, l, j)));
                l += j;
                c.io.so(&vlines(12, "theta(i=1,ne) =", 13, 5, 13, 5, &vals(xss, l, j)));
                l = l + j + 1;
                let j = x(l);
                c.io.so(&format!("            nx ={}", ffmt::i(j, 4)));
                c.io.so(&vlines(12, "x(i=1,nx) =   ", 0, 6, 14, 6, &vals(xss, l, j)));

            //--laws 7 and 9
            } else if law == 7 || law == 9 {
                nr_lines(c, xss, 12, &mut l);
                l += 1;
                let j = x(l);
                c.io.so(&format!("            ne ={}", ffmt::i(j, 4)));
                c.io.so(&vlines(12, "e(i=1,ne) = ", 16, 5, 14, 6, &vals(xss, l, j)));
                l += j;
                c.io.so(&vlines(12, "theta(i=1,ne) = ", 12, 5, 14, 6, &vals(xss, l, j)));
                l = l + j + 1;
                c.io.so(&format!("            u =  {}{}", sp(9), e14(xss[l])));

            //--law 10
            } else if law == 10 {
                c.io.so(&format!(
                    "            rejection scheme constants      b = {}     m = {}     u = {}",
                    e14(xss[l]),
                    e14(xss[l + 1]),
                    e14(xss[l + 2])
                ));

            //--law 11
            } else if law == 11 {
                nr_lines(c, xss, 12, &mut l);
                l += 1;
                let j = x(l);
                c.io.so(&format!("            ne ={}", ffmt::i(j, 4)));
                c.io.so(&vlines(12, "e(i=1,ne) = ", 16, 5, 14, 6, &vals(xss, l, j)));
                l += j;
                c.io.so(&vlines(12, "    a(i=1,ne) = ", 12, 5, 14, 6, &vals(xss, l, j)));
                l = l + j + 1;
                nr_lines(c, xss, 12, &mut l);
                l += 1;
                let j = x(l);
                c.io.so(&format!("            ne ={}", ffmt::i(j, 4)));
                c.io.so(&vlines(12, "e(i=1,ne) =", 17, 5, 14, 6, &vals(xss, l, j)));
                l += j;
                c.io.so(&vlines(12, "    b(i=1,ne) = ", 12, 5, 14, 6, &vals(xss, l, j)));
                l = l + j + 1;
                c.io.so(&format!("            u =  {}{}", sp(9), e14(xss[l])));

            //--law 61 (energy-angle cummulative distributions)
            } else if law == 61 {
                nr_lines(c, xss, 12, &mut l);
                l += 1;
                let ne = x(l);
                c.io.so(&format!("            ne ={}", ffmt::i(ne, 4)));
                for ie in 1..=ne {
                    let e2 = xss[ie + l];
                    let mut loci = nint(xss[ie + ne + l] + dlw as f64);
                    let intt = x(loci) % 10;
                    let nd = nint(xss[loci] / 10.0);
                    let nn = x(loci + 1);
                    loci += 1;
                    c.io.so(&format!(
                        "\n       incident energy = {}   intt ={}    nd = {}    np = {}",
                        e14(e2),
                        ffmt::i(intt, 2),
                        ffmt::i(nd, 4),
                        ffmt::i(nn, 4)
                    ));
                    law61_sec(c, xss, loci, nn, dlw);
                }

            //--law 66 (phase-space)
            } else if law == 66 {
                let npsx = x(l);
                let apsx = xss[l + 1];
                let intt = x(l + 2);
                let nn = x(l + 3);
                let loci = l + 3;
                c.io.so(&format!(
                    "            npsx ={}\n            apsx ={}\n            intt ={}",
                    ffmt::i(npsx, 2),
                    ffmt::f(apsx, 10, 4),
                    ffmt::i(intt, 2)
                ));
                c.io.so(&trip_table(xss, loci, nn));

            //--law 67 (angle-energy)
            } else if law == 67 {
                nr_lines(c, xss, 12, &mut l);
                l += 1;
                let ne = x(l);
                c.io.so(&format!("            ne ={}", ffmt::i(ne, 4)));
                for ie in 1..=ne {
                    let ein = xss[l + ie];
                    let lein = nint(xss[ie + ne + l] + dlw as f64);
                    let intmu = x(lein);
                    let nmu = x(lein + 1);
                    c.io.so(&format!(
                        "\n    ein ={}    intmu ={}    nmu ={}",
                        ffmt::f(ein, 10, 5),
                        ffmt::i(intmu, 2),
                        ffmt::i(nmu, 3)
                    ));
                    let locmu = lein + 1;
                    for k in 1..=nmu {
                        let amu = xss[locmu + k];
                        let mut ll = nint(xss[locmu + nmu + k] + dlw as f64);
                        let intep = x(ll);
                        ll += 1;
                        let npep = x(ll);
                        c.io.so(&format!(
                            "\n     mu ={}    intep ={}    npep ={}",
                            ffmt::f(amu, 10, 5),
                            ffmt::i(intep, 2),
                            ffmt::i(npep, 3)
                        ));
                        c.io.so(&trip_table(xss, ll, npep));
                    }
                }
            }
        }
        c.io.so("\n");
        c.io.so("\n");
    }
}

/// `aceppp`: print detailed photon production (the pointers are the
/// decremented ones of `aceprt`).
fn aceppp(c: &mut Ctx, f: &Fc, xss: &RV) {
    let iverf = c.iverf;
    let (ntrp, lsigp, sigp, ldlwp, dlwp, mtrp, landp, andp, esz, nes, yp, izai, nbina) =
        (f.ntrp, f.lsigp, f.sigp, f.ldlwp, f.dlwp, f.mtrp, f.landp, f.andp, f.esz, f.nes, f.yp, f.izai, f.nbina);
    let x = |k: i32| nint(xss[k]);
    let dashes = "----------- ";
    let head = "       mt    lsigp   landp   ldlwp  mftype  mtmult       emin          emax         egamma        yield        lp\n    ------   -----   -----  ------  ------  ------    ------------  ------------  ------------  ------------   --";

    c.io.so("1\n\n ********** photons **********");
    let mut k = 4;
    c.io.so(&format!("\n{}", head));
    let mut indx: Vec<i32> = Vec::new();
    let mut ipy = 0;
    let nesp = nes;
    let i6 = |v: i32| ffmt::i(v, 6);

    //--print photon reaction descriptions
    for i in 1..=ntrp {
        let mut loct = nint(xss[i - 1 + lsigp] + sigp as f64 - 1.0);
        let mftype = x(loct);
        loct += 1;
        let loc1 = nint(xss[i - 1 + ldlwp] + dlwp as f64 - 1.0);
        k += 1;
        if k % 57 == 1 {
            c.io.so("1\n       mt    lsigp   landp   ldlwp  mftype  mtmult       emin          emax         egamma        yield        lp\n    ------   -----   -----   -----  ------  ------    ------------  ------------  ------------  ------------   --");
            k = 3;
        }
        let lead = format!(
            "    {}  {}  {} {}  {}",
            i6(x(i - 1 + mtrp)),
            i6(x(i - 1 + lsigp)),
            i6(x(i - 1 + landp)),
            ffmt::i(x(i - 1 + ldlwp), 7),
            i6(mftype)
        );
        if mftype == 13 {
            indx.push(i);
            let je = x(loct);
            let nje = x(loct + 1);
            let law = x(loc1 + 1);
            if law == 2 {
                c.io.so(&format!(
                    "{}{}{}{}{}{}{}",
                    lead,
                    sp(10),
                    e14(xss[je + esz]),
                    e14(xss[je + nje - 1 + esz]),
                    e14(xss[loc1 + 10]),
                    sp(16),
                    ffmt::i(x(loc1 + 9), 3)
                ));
            } else {
                c.io.so(&format!("{}{}{}{}", lead, sp(10), e14(xss[je + esz]), e14(xss[je + nje - 1 + esz])));
            }
        } else {
            let mtmult = x(loct);
            loct += 1;
            let m = x(loct);
            loct += 1;
            let n = x(loct);
            let law = x(loc1 + 1);
            if law != 2 || (m != 0 || n > 2) || xss[loct + 3] != xss[loct + 4] {
                indx.push(i);
                ipy += 1;
                loct += 2 * m;
                if law == 2 {
                    c.io.so(&format!(
                        "{}  {}  {}{}{}{}{}",
                        lead,
                        i6(mtmult),
                        e14(xss[loct + 1]),
                        e14(xss[loct + n]),
                        e14(xss[loc1 + 10]),
                        sp(16),
                        ffmt::i(x(loc1 + 9), 3)
                    ));
                } else {
                    c.io.so(&format!("{}  {}  {}{}", lead, i6(mtmult), e14(xss[loct + 1]), e14(xss[loct + n])));
                }
            } else {
                c.io.so(&format!(
                    "{}  {}  {}{}{}{}  {}",
                    lead,
                    i6(mtmult),
                    e14(xss[loct + 1]),
                    e14(xss[loct + 2]),
                    e14(xss[loc1 + 10]),
                    e14(xss[loct + 3]),
                    ffmt::i(x(loc1 + 9), 3)
                ));
            }
        }
    }
    let nindx = indx.len() as i32;

    //--print energy-dependent photon production yields
    let mut kl = 0;
    if nindx != 0 {
        if ipy > 0 {
            c.io.so("1\n photon production yields\n ------------------------");
        }
        let mut k = 0;
        let mut mftype = 0;
        for i in 1..=nindx {
            let itrp = indx[(i - 1) as usize];
            let mut loct = nint(xss[itrp - 1 + lsigp] + sigp as f64 - 1.0);
            mftype = x(loct);
            loct += 1;
            if mftype == 13 && k == 0 {
                k = i;
            }
            if mftype == 13 {
                kl = i;
            }
            if mftype != 13 {
                let mtnow = x(itrp - 1 + mtrp);
                let loc1 = nint(xss[itrp - 1 + ldlwp] + dlwp as f64 - 1.0);
                let law = x(loc1 + 1);
                let mut egamma = 0.0;
                if law == 2 {
                    egamma = xss[loc1 + 10];
                }
                let mtmult = x(loct);
                if law == 2 {
                    c.io.so(&format!(
                        "\n\n file type = {}{}   mt = {}   egamma = {}   mtmult = {}",
                        ffmt::i(mftype, 2),
                        sp(6),
                        i6(mtnow),
                        ffmt::e1p(egamma, 12, 5),
                        ffmt::i(mtmult, 3)
                    ));
                } else {
                    c.io.so(&format!(
                        "\n\n file type = {}{}   mt = {}   continuum gammas     mtmult = {}",
                        ffmt::i(mftype, 2),
                        sp(6),
                        i6(mtnow),
                        ffmt::i(mtmult, 3)
                    ));
                }
                loct += 1;
                let m = x(loct);
                c.io.so(&format!("            nr ={}", ffmt::i(m, 4)));
                if m != 0 {
                    let v: Vec<i32> = (1..=m).map(|j| x(j + loct)).collect();
                    c.io.so(&ilines(12, "nbt(i=1,nr) = ", &v));
                    let v: Vec<i32> = (1..=m).map(|j| x(j + m + loct)).collect();
                    c.io.so(&ilines(12, "int(i=1,nr) = ", &v));
                    loct += 2 * m;
                }
                loct += 1;
                let n = x(loct);
                c.io.so(&format!("            ne ={}", ffmt::i(n, 4)));
                c.io.so(&vlines(12, "e(i=1,ne) =", 17, 5, 14, 6, &vals(xss, loct, n)));
                c.io.so(&vlines(12, "yield(i=1,ne) =", 13, 5, 14, 6, &vals(xss, loct + n, n)));
            }
        }

        //--print photon production cross sections
        if mftype != 12 && k != 0 {
            let list = (kl - k + 7) / 7;
            c.io.so("1\n photon production cross sections\n --------------------------------\n");
            for lst in 1..=list {
                let na = (lst - 1) * 6 + 1;
                let nb = (na + 5).min(kl - k + 1);
                let nc = nb - na + 1;
                let mut ielo = 2 * nesp;
                let mut iehi = -ielo;
                let mut title: Vec<String> = Vec::new();
                for n in na..=nb {
                    let j = indx[(k + n - 2) as usize];
                    let mtn = x(j - 1 + mtrp);
                    let loct = nint(xss[j - 1 + lsigp] + sigp as f64 - 1.0);
                    let je = x(loct + 1);
                    if je < ielo {
                        ielo = je;
                    }
                    let nje = x(loct + 2);
                    if je + nje - 1 > iehi {
                        iehi = je + nje - 1;
                    }
                    title.push(format!("  mt{}", i6(mtn)));
                }
                let mut ke = 1;
                for ie in ielo..=iehi {
                    if ke % 57 == 1 {
                        if ke > 1 || lst > 1 {
                            c.io.so("1");
                        }
                        let mut s = "      i     energy         ".to_string();
                        for (q, t) in title.iter().enumerate() {
                            if q > 0 {
                                s.push_str(&sp(5));
                            }
                            s.push_str(t);
                        }
                        c.io.so(&s);
                        let mut s = " ------   ------------".to_string();
                        for _ in 0..nc {
                            s.push_str("   ");
                            s.push_str(dashes);
                        }
                        c.io.so(&s);
                    }
                    let mut s = format!(" {}{}", i6(ie), ffmt::e1p(xss[ie + esz], 15, 6));
                    for m in na..=nb {
                        let j = indx[(k + m - 2) as usize];
                        let mut loct = nint(xss[j - 1 + lsigp] + sigp as f64 - 1.0);
                        let je = x(loct + 1);
                        let nje = x(loct + 2);
                        if je <= ie && je + nje - 1 >= ie {
                            loct = loct + 3 + ie - je;
                            s.push_str(&ffmt::e1p(xss[loct], 15, 6));
                        } else {
                            s.push_str(&sp(15));
                        }
                    }
                    ke += 1;
                    c.io.so(&s);
                }
            }
        }
    }

    //--print photon angular distributions
    let mut iflag = 0;
    for i in 1..=ntrp {
        if x(i + landp - 1) != 0 {
            iflag = 1;
        }
    }
    if iflag == 0 {
        c.io.so("1\n photon angular distributions\n ----------------------------\n\n all are isotropic.");
    } else {
        for i in 1..=ntrp {
            let ngg = x(i - 1 + mtrp);
            let mut na = x(i + landp - 1);
            if na > 0 {
                na = na + andp - 1;
                let ne = x(na);
                let list = (ne + 7) / 8;
                let nb = na + ne;
                let nbin1 = nbina + 1;
                for l in 1..=list {
                    let iaa = (l - 1) * 8 + 1;
                    let ib = ne.min(iaa + 7);
                    let ic = (ib - iaa + 1) as usize;
                    let mut loc = Vec::new();
                    for m in iaa..=ib {
                        let mut k = x(m + nb);
                        if k > 0 {
                            k = k + andp - 1;
                        }
                        loc.push(k);
                    }
                    c.io.so(&format!("1\n\n\n{}angular distributions for photon{}\n\n", sp(22), ffmt::i(ngg, 10)));
                    let ev: Vec<f64> = (iaa..=ib).map(|ii| xss[ii + na]).collect();
                    bin_head(c, &ev);
                    bin_table(c, xss, &loc, ic, nbin1);
                }
            }
        }
    }

    //--print tabulated photon energy distributions
    if ntrp != 0 {
        c.io.so("1\n photon energy distributions\n ---------------------------");
        let mut l = 0;
        let mut k = 3;
        for i in 1..=ntrp {
            let mti = nint(xss[i - 1 + mtrp] / 1000.0);
            let mtrn = x(i - 1 + mtrp);
            let title1 = ptitle(iverf, mti, izai);
            let nlaw = 1;
            let mut loct = nint(xss[i - 1 + ldlwp] + dlwp as f64 - 1.0);
            let law = x(loct + 1);
            if law == 4 || law == 44 {
                l += 1;
                if l > 1 {
                    c.io.so("\n");
                }
                if l > 1 {
                    k = 1;
                }
                c.io.so(&format!(
                    "\n\n energy distribution for secondary photons from reaction {} (mt={}) with {} law(s)",
                    title1,
                    i6(mtrn),
                    ffmt::i(nlaw, 1)
                ));
                c.io.so(&format!(
                    "\n    law ={}{}st of{} laws\n",
                    ffmt::i(law, 2),
                    ffmt::i(nlaw, 5),
                    ffmt::i(nlaw, 2)
                ));
                k += 3;
                let m = x(loct + 3);
                loct += 3;
                c.io.so("        probability of law");
                c.io.so("\n");
                c.io.so(&format!("            nr ={}", ffmt::i(m, 4)));
                if m != 0 {
                    let v: Vec<i32> = (1..=m).map(|j| x(j + loct)).collect();
                    c.io.so(&ilines(12, "nbt(i=1,nr) = ", &v));
                    let v: Vec<i32> = (1..=m).map(|j| x(j + m + loct)).collect();
                    c.io.so(&ilines(12, "int(i=1,nr) = ", &v));
                    k += 4;
                    loct += 2 * m;
                }
                loct += 1;
                let n = x(loct);
                c.io.so(&format!("            ne ={}", ffmt::i(n, 4)));
                c.io.so(&vlines(12, "e(i=1,ne) =   ", 0, 6, 14, 6, &vals(xss, loct, n)));
                c.io.so(&vlines(12, "p(i=1,ne) =   ", 0, 6, 14, 6, &vals(xss, loct + n, n)));
                k += 3;
                loct = loct + 1 + 2 * n;
                c.io.so("\n");
                c.io.so("        data for law");
                c.io.so("\n");
                k += 2;
                let m = x(loct);
                c.io.so(&format!("            nr ={}", ffmt::i(m, 4)));
                if m != 0 {
                    k += 4;
                    let v: Vec<i32> = (1..=m).map(|j| x(j + loct)).collect();
                    c.io.so(&ilines(12, "nbt(i=1,nr) = ", &v));
                    let v: Vec<i32> = (1..=m).map(|j| x(j + m + loct)).collect();
                    c.io.so(&ilines(12, "int(i=1,nr) = ", &v));
                    loct += 2 * m;
                }
                loct += 1;
                let ne = x(loct);
                if m != 0 {
                    c.io.so(&format!("            ne ={}", ffmt::i(ne, 4)));
                }
                if m == 0 {
                    c.io.so(&format!("        number of incident energies = {}", ffmt::i(ne, 3)));
                    k += 1;
                }
                for ie in 1..=ne {
                    let eg = xss[ie + loct];
                    let mut loci = x(ie + ne + loct) + dlwp - 1;
                    let intt = x(loci) % 10;
                    let nd = nint(xss[loci] / 10.0);
                    let n = x(loci + 1);
                    loci += 1;
                    if ie != 1 && k + 6 + n >= 57 {
                        c.io.so("\n");
                        k = 1;
                    }
                    c.io.so(&inc_trip(eg, intt, nd, n, xss, loci));
                    k = k + n + 6;
                }
            }
        }
    }

    //--print yp block
    let nyp = x(yp);
    if nyp != 0 {
        let mut s = "\n\n neutron mts needed as multipliers for photon yields\n ---------------------------------------------------\n".to_string();
        let v: Vec<i32> = (1..=nyp).map(|i| x(i + yp)).collect();
        for (q, ch) in v.chunks(12).enumerate() {
            s.push('\n');
            let _ = q;
            s.push_str(&sp(6));
            for y in ch {
                s.push_str(&i6(*y));
            }
        }
        c.io.so(&s);
    }
}

/// `acepcp`: print particle production information.
fn acepcp(c: &mut Ctx, f: &Fc, xss: &RV) {
    let iverf = c.iverf;
    let _ = iverf;
    let (ntype, ptype, ploct, ntro, esz, and, nbina) = (f.ntype, f.ptype, f.ploct, f.ntro, f.esz, f.and, f.nbina);
    let x = |k: i32| nint(xss[k]);
    let pname = |ipt: i32| -> Option<&'static str> {
        match ipt {
            1 => Some("neutron"),
            9 => Some("proton"),
            31 => Some("deuteron"),
            32 => Some("triton"),
            33 => Some("he-3"),
            34 => Some("alpha"),
            _ => None,
        }
    };

    //--loop over production types
    for i in 1..=ntype {
        let ipt = x(ptype + i - 1);
        let p = ploct + 10 * (i - 1);
        let hpd = x(p);
        let iaa = x(hpd);
        let naa = x(hpd + 1);
        if let Some(nm) = pname(ipt) {
            c.io.so(&format!("1\n\n ********** {} production **********", nm));
        }

        //--print reaction information for this type
        let mtrh = x(p + 1);
        let nmtr = x(ntro + i - 1);
        let tyrh = x(p + 2);
        let lsigh = x(p + 3);
        let sigh = x(p + 4);
        let landh = x(p + 5);
        let andh = x(p + 6);
        let ldlwh = x(p + 7);
        let dlwh = x(p + 8);
        let yh = x(p + 9);
        let i7 = |v: i32| ffmt::i(v, 7);
        c.io.so(&format!(
            "\n              nmtr ={}\n              mtrh ={}\n              tyrh ={}\n             lsigh ={}\n              sigh ={}\n             landh ={}\n              andh ={}\n             ldlwh ={}\n              dlwh ={}\n                yh ={}",
            i7(nmtr),
            i7(mtrh),
            i7(tyrh),
            i7(lsigh),
            i7(sigh),
            i7(landh),
            i7(andh),
            i7(ldlwh),
            i7(dlwh),
            i7(yh)
        ));
        c.io.so("\n   mtrh   tyrh   lsigh   landh   ldlwh   mtmult\n   ----   ----   -----   -----   -----   ------");
        for imt in 1..=nmtr {
            c.io.so(&format!(
                "{}{}{}{}{}{}",
                i7(x(mtrh + imt - 1)),
                i7(x(tyrh + imt - 1)),
                ffmt::i(x(lsigh + imt - 1), 8),
                ffmt::i(x(landh + imt - 1), 8),
                ffmt::i(x(ldlwh + imt - 1), 8),
                ffmt::i(x(yh + imt), 9)
            ));
        }

        //--print production cross section and heating
        c.io.so("\n production cross section\n    ie         energy             xs        heating\n  ----  -------------  -------------  -------------");
        for ie in 1..=naa {
            let e = xss[esz + iaa + ie - 2];
            let xs = xss[hpd + 1 + ie];
            let heat = xss[hpd + 1 + naa + ie];
            c.io.so(&format!(
                "{}{}{}{}",
                ffmt::i(iaa + ie - 1, 6),
                ffmt::e1p(e, 15, 6),
                ffmt::e1p(xs, 15, 6),
                ffmt::e1p(heat, 15, 6)
            ));
        }

        //--print production distributions
        if let Some(nm) = pname(ipt) {
            c.io.so(&format!("1\n {} production distributions", nm));
        }

        //--loop over mts contributing to this production
        for imt in 1..=nmtr {
            let mt = x(mtrh + imt - 1);
            c.io.so(&format!("\n contributions from mt={} ------->", ffmt::i(mt, 3)));
            let l1 = x(lsigh + imt - 1);
            let mut l2 = sigh + l1 + 1;
            nr_lines(c, xss, 4, &mut l2);
            l2 += 1;
            let ne = x(l2);
            c.io.so(&format!("    ne ={}", ffmt::i(ne, 4)));
            c.io.so("\n              energy         yield\n        ------------  ------------");
            for ii in 1..=ne {
                c.io.so(&format!("      {}{}", e14(xss[l2 + ii]), e14(xss[l2 + ne + ii])));
            }
            let mut ll = x(landh + imt - 1);

            //--angular distributions
            if ll > 0 {
                c.io.so("\n   angular distribution:");
                ll = ll + andh - 1;
                let ne = x(ll);
                c.io.so(&format!("\n      ne ={}", ffmt::i(ne, 4)));
                let na = ll;
                let nb = na + ne;
                let m = x(nb + 1);

                //--cummulative form
                if m < 0 {
                    for ie in 1..=ne {
                        let e = xss[na + ie];
                        let mut k = nint(xss[nb + ie].abs()) + andh - 1;
                        let int = x(k);
                        let np = x(k + 1);
                        k += 1;
                        c.io.so(&format!(
                            "\n      incident particle energy ={}    int ={}    np ={}",
                            e14(e),
                            ffmt::i(int, 2),
                            ffmt::i(np, 4)
                        ));
                        c.io.so(CUM_HEAD);
                        cum_ang(c, xss, k, np);
                    }

                //--equally probable bins
                } else {
                    let list = (ne + 7) / 8;
                    let nbin1 = nbina + 1;
                    for l in 1..=list {
                        let iaa = (l - 1) * 8 + 1;
                        let ib = ne.min(iaa + 7);
                        let ic = (ib - iaa + 1) as usize;
                        let mut loc = Vec::new();
                        for m in iaa..=ib {
                            let mut k = x(m + nb);
                            if k > 0 {
                                k += and;
                            }
                            loc.push(k);
                        }
                        // the energies are xss(i+na) with i the
                        // production type index (as in the Fortran)
                        let ev: Vec<f64> = (iaa..=ib).map(|_| xss[i + na]).collect();
                        bin_head(c, &ev);
                        bin_table(c, xss, &loc, ic, nbin1);
                    }
                }
            }

            //--energy-angle distributions
            let l1 = x(ldlwh + imt - 1);
            if l1 > 0 {
                let l2 = dlwh + l1 - 1;
                let law = x(l2 + 1);
                c.io.so(&format!("\n   distributions (law{}):", ffmt::i(law, 2)));
                let mut l3 = dlwh + x(l2 + 2) - 1;

                //--law=4
                if law == 4 {
                    nr_lines(c, xss, 4, &mut l3);
                    l3 += 1;
                    let ne = x(l3);
                    c.io.so(&format!("    ne ={}", ffmt::i(ne, 4)));
                    for ie in 1..=ne {
                        let e2 = xss[l3 + ie];
                        let mut loci = x(l3 + ne + ie) + dlwh - 1;
                        let intt = x(loci);
                        let nn = x(loci + 1);
                        loci += 1;
                        c.io.so(&format!(
                            "\n       incident energy = {}   intt ={}    np = {}\n\n         energy           pdf           cdf        energy           pdf           cdf\n {}",
                            e14(e2),
                            ffmt::i(intt, 2),
                            ffmt::i(nn, 4),
                            "  ------------".repeat(6)
                        ));
                        let mut j = 1;
                        while j <= nn {
                            if j < nn {
                                c.io.so(&format!(
                                    " {}{}{}{}{}{}",
                                    e14(xss[j + loci]),
                                    e14(xss[j + nn + loci]),
                                    e14(xss[j + 2 * nn + loci]),
                                    e14(xss[j + 1 + loci]),
                                    e14(xss[j + 1 + nn + loci]),
                                    e14(xss[j + 1 + 2 * nn + loci])
                                ));
                            } else {
                                c.io.so(&format!(
                                    " {}{}{}",
                                    e14(xss[j + loci]),
                                    e14(xss[j + nn + loci]),
                                    e14(xss[j + 2 * nn + loci])
                                ));
                            }
                            j += 2;
                        }
                    }

                //--law=44
                } else if law == 44 {
                    nr_lines(c, xss, 4, &mut l3);
                    l3 += 1;
                    let ne = x(l3);
                    c.io.so(&format!("    ne ={}", ffmt::i(ne, 4)));
                    for ie in 1..=ne {
                        let e2 = xss[l3 + ie];
                        let mut loci = x(l3 + ne + ie) + dlwh - 1;
                        let intt = x(loci) % 10;
                        let nd = 0;
                        let nn = x(loci + 1);
                        loci += 1;
                        let mut v = Vec::new();
                        for j in 1..=nn {
                            for b in 0..5 {
                                v.push(xss[j + b * nn + loci]);
                            }
                        }
                        c.io.so(&format!(
                            "\n       incident energy = {}   intt ={}   nd = {}    np = {}\n\n         energy           pdf           cdf             r             a\n {}\n{}",
                            e14(e2),
                            ffmt::i(intt, 2),
                            ffmt::i(nd, 4),
                            ffmt::i(nn, 4),
                            "  ------------".repeat(5),
                            rows(5, &v)
                        ));
                    }

                //--law=33
                } else if law == 33 {
                    c.io.so(&format!("            eout = c*(e-ec)   ec ={}     c ={}", e14(xss[l3]), e14(xss[l3 + 1])));

                //--law=61
                } else if law == 61 {
                    nr_lines(c, xss, 4, &mut l3);
                    l3 += 1;
                    let ne = x(l3);
                    c.io.so(&format!("    ne ={}", ffmt::i(ne, 4)));
                    for ie in 1..=ne {
                        let e2 = xss[ie + l3];
                        let mut loci = nint(xss[ie + ne + l3] + dlwh as f64 - 1.0);
                        let intt = x(loci) % 10;
                        let nd = nint(xss[loci] / 10.0);
                        let nn = x(loci + 1);
                        loci += 1;
                        c.io.so(&format!(
                            "\n       incident energy = {}   intt ={}    nd = {}    np = {}",
                            e14(e2),
                            ffmt::i(intt, 2),
                            ffmt::i(nd, 4),
                            ffmt::i(nn, 4)
                        ));
                        law61_sec(c, xss, loci, nn, dlwh - 1);
                    }

                //--law=66
                } else if law == 66 {
                    let npsx = x(l3);
                    let apsx = xss[l3 + 1];
                    let intt = x(l3 + 2);
                    let nn = x(l3 + 3);
                    let loci = l3 + 3;
                    c.io.so(&format!(
                        "            npsx ={}\n            apsx ={}\n            intt ={}",
                        ffmt::i(npsx, 2),
                        ffmt::f(apsx, 10, 4),
                        ffmt::i(intt, 2)
                    ));
                    c.io.so(&trip_table(xss, loci, nn));

                //--law=67
                } else if law == 67 {
                    nr_lines(c, xss, 4, &mut l3);
                    l3 += 1;
                    let ne = x(l3);
                    c.io.so(&format!("    ne ={}", ffmt::i(ne, 4)));
                    for ie in 1..=ne {
                        let e2 = xss[l3 + ie];
                        let loci = x(l3 + ne + ie) + dlwh - 1;
                        let intmu = x(loci);
                        let nmu = x(loci + 1);
                        c.io.so(&format!(
                            "\n    ein ={}    intmu ={}    nmu ={}",
                            ffmt::f(e2, 10, 5),
                            ffmt::i(intmu, 2),
                            ffmt::i(nmu, 3)
                        ));
                        let locmu = loci + 1;
                        for k in 1..=nmu {
                            let amu = xss[locmu + k];
                            let mut ll = nint(xss[locmu + nmu + k] + dlwh as f64 - 1.0);
                            let intep = x(ll);
                            ll += 1;
                            let npep = x(ll);
                            c.io.so(&format!(
                                "\n     mu ={}    intep ={}    npep ={}",
                                ffmt::f(amu, 10, 5),
                                ffmt::i(intep, 2),
                                ffmt::i(npep, 3)
                            ));
                            c.io.so(&trip_table(xss, ll, npep));
                        }
                    }
                }
            }
        }

        //--print out yh block
        let nyh = x(yh);
        if nyh != 0 {
            let mut s = format!("\n\n mts needed as multipliers for particle yields\n {}-\n", "----------".repeat(5));
            let v: Vec<i32> = (1..=nyh).map(|ii| x(ii + yh)).collect();
            for ch in v.chunks(12) {
                s.push('\n');
                s.push_str(&sp(6));
                for y in ch {
                    s.push_str(&ffmt::i(*y, 6));
                }
            }
            c.io.so(&s);
        }
    }
}

//! `acepa`: ACE photoatomic data (`iopt=4`) and the photoatomic fix path.

use super::acecm::{fix, len_trim};
use super::acedo::{write_ints, write_izaw};
use super::{rd_a, rd_f, rd_i, wr_chars, Acer};
use crate::endf::Ctx;
use crate::farr::RV;
use crate::ffmt;
use crate::fio::{fatal_runtime, RecW};
use crate::fmath::nint;
use crate::util::{dater, sigfig};

/// The module variables of `acepa` (they keep their values from one ACER
/// run to the next).
#[derive(Default)]
pub struct Pho {
    hz: String,
    hd: String,
    hm: String,
    aw0: f64,
    tz: f64,
    len2: i32,
    z: i32,
    nes: i32,
    nflo: i32,
    nxsd: [i32; 12],
    eszg: i32,
    jinc: i32,
    jcoh: i32,
    jflo: i32,
    lhnm: i32,
    jxsd: [i32; 27],
}

impl Pho {
    pub fn new() -> Pho {
        Pho {
            // an unset module variable: gfortran gives zero bytes
            hz: "\0".repeat(13),
            hd: " ".repeat(10),
            hm: " ".repeat(10),
            ..Default::default()
        }
    }

    /// The 48 integers of the nxs and jxs blocks, in file order.
    fn ints(&self) -> Vec<i32> {
        let mut v = vec![self.len2, self.z, self.nes, self.nflo];
        v.extend_from_slice(&self.nxsd);
        v.extend_from_slice(&[self.eszg, self.jinc, self.jcoh, self.jflo, self.lhnm]);
        v.extend_from_slice(&self.jxsd);
        v
    }

    fn set_ints(&mut self, v: &[i32]) {
        self.len2 = v[0];
        self.z = v[1];
        self.nes = v[2];
        self.nflo = v[3];
        self.nxsd.copy_from_slice(&v[4..16]);
        self.eszg = v[16];
        self.jinc = v[17];
        self.jcoh = v[18];
        self.jflo = v[19];
        self.lhnm = v[20];
        self.jxsd.copy_from_slice(&v[21..48]);
    }
}

const NWSCR: i32 = 50000;
const EMEV: f64 = 1.0e6;

const VI: [f64; 21] = [
    0.0, 0.005, 0.01, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 8.0,
];
const VC: [f64; 55] = [
    0.0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.10, 0.12, 0.15, 0.18, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50,
    0.55, 0.60, 0.70, 0.80, 0.90, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2,
    3.4, 3.6, 3.8, 4.0, 4.2, 4.4, 4.6, 4.8, 5.0, 5.2, 5.4, 5.6, 5.8, 6.0,
];

/// Read a TAB1 record and its continuation pages into `scr`.
fn read_tab1(c: &mut Ctx, nin: i32, scr: &mut RV, what: &str) {
    let (mut nb, mut nw) = (0, 0);
    c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
    let mut l = 1 + nw;
    while nb != 0 {
        if l > NWSCR {
            c.error("acepho", what, " ");
        }
        c.moreio(nin, 0, 0, &mut scr.at(l), &mut nb, &mut nw);
        l += nw;
    }
}

impl Acer {
    /// `acepho`: prepare ACE photo-atomic files.
    pub fn acepho(
        &mut self,
        c: &mut Ctx,
        xss: &mut RV,
        nin: i32,
        nlax: i32,
        nace: i32,
        ndir: i32,
        matd: i32,
        mcnpx: i32,
        iprint: i32,
        itype: i32,
        suff: f64,
        izn: &[i32; 16],
        awn: &[f64; 16],
    ) {
        let emin = 1.0e3;
        let emax = 1.01e11;
        let epair = 1.022e0;
        let zero = 0.0;
        self.pho.nxsd = [0; 12];
        self.pho.jxsd = [0; 27];
        // xss=0: xss is new for this run

        //--allocate scratch storage
        let npage = c.npage;
        let mut scr = RV::new((NWSCR + npage + 50) as usize);
        let (mut nb, mut nw) = (0, 0);

        //--assign input file
        c.openz(nin, 0);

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

        //--locate and store energy grid of total cross section
        let mut l = 0;
        c.findf(matd, 23, 501, nin);
        c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        let iza = nint(scr[1]);
        self.pho.aw0 = scr[2];
        let mut e = 0.0;
        let (mut enext, mut idis, mut s) = (0.0, 0, 0.0);
        c.gety1(e, &mut enext, &mut idis, &mut s, nin, &mut scr.at(1));
        enext = emin;
        while enext < emax {
            e = sigfig(enext, 9, 0);
            if idis != 0 {
                e = sigfig(e, 9, -1);
                c.gety1(e, &mut enext, &mut idis, &mut s, nin, &mut scr.at(1));
                l += 1;
                xss[l] = e;
                e = sigfig(e, 9, 2);
            }
            c.gety1(e, &mut enext, &mut idis, &mut s, nin, &mut scr.at(1));
            l += 1;
            xss[l] = e;
        }
        c.tosend(nin, 0, 0, &mut scr.at(1));
        let nes = l;

        //--define cross section locators
        let eszg = 1;
        let iinc = eszg + nes;
        let icoh = iinc + nes;
        let iabs = icoh + nes;
        let ipair = iabs + nes;
        let next = ipair + nes;

        //--loop over photon reactions on file 23
        c.mfh = 23;
        while c.mfh != 0 {
            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            let mut l = 0;
            if c.mfh != 0 {
                let mth = c.mth;
                if mth == 502 {
                    l = icoh;
                }
                if mth == 504 {
                    l = iinc;
                }
                if mth == 516 {
                    l = ipair;
                }
                if c.iverf < 6 && mth == 602 {
                    l = iabs;
                }
                if c.iverf >= 6 && mth == 522 {
                    l = iabs;
                }
                if l != 0 {
                    let e = 0.0;
                    c.gety1(e, &mut enext, &mut idis, &mut s, nin, &mut scr.at(1));
                    for i in 1..=nes {
                        let e = xss[eszg - 1 + i];
                        c.gety1(e, &mut enext, &mut idis, &mut s, nin, &mut scr.at(1));
                        xss[l - 1 + i] = s;
                    }
                }
                c.tosend(nin, 0, 0, &mut scr.at(1));
            }
        }

        //--fix up energy units
        for i in 1..=nes {
            xss[eszg - 1 + i] = xss[eszg - 1 + i] / EMEV;
        }

        //--set number of fluorescence lines
        let iz = matd / 100;
        let nflo = if iz < 12 {
            0
        } else if iz < 20 {
            2
        } else if iz < 31 {
            4
        } else if iz < 37 {
            5
        } else {
            6
        };

        //--assign locators for the other data blocks
        let jinc = next;
        let jcoh = jinc + 21;
        let jflo = jcoh + 110;
        let lhnm = jflo + 4 * nflo;
        let len2 = lhnm + nes - 1;

        //--process the coherent form factors
        c.findf(matd, 27, 502, nin);
        c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        let z = nint(scr[1] / 1000.0);
        read_tab1(c, nin, &mut scr, "storage exceeded for the coherent form factors");
        let mut ip = 2;
        let mut ir = 1;
        let mut vnext = 0.0;
        for i in 1..=55 {
            let v = VC[i - 1];
            c.terpa(&mut s, v, &mut vnext, &mut idis, &scr.at(1), &mut ip, &mut ir);
            xss[jcoh + 54 + i as i32] = s;
        }
        let nr = nint(scr[5]);
        let np = nint(scr[6]);
        let mut l = 1 + 6 + 2 * nr;
        let z2 = (z * z) as f64;
        for _ in 1..=np {
            scr[l] = scr[l] * scr[l];
            scr[l + 1] = scr[l + 1] * scr[l + 1] / z2;
            l += 2;
        }
        for i in 1..=55 {
            ir = 1;
            ip = 2;
            let v2 = VC[i - 1] * VC[i - 1];
            let mut f = 0.0;
            c.intega(&mut f, zero, v2, &scr.at(1), &mut ip, &mut ir);
            xss[jcoh - 1 + i as i32] = f;
        }

        //--process the incoherent scattering function
        c.findf(matd, 27, 504, nin);
        c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        read_tab1(c, nin, &mut scr, "storage exceeded for the incoherent scattering function");
        ip = 2;
        ir = 1;
        for i in 1..=21 {
            let v = VI[i - 1];
            c.terpa(&mut s, v, &mut vnext, &mut idis, &scr.at(1), &mut ip, &mut ir);
            xss[jinc - 1 + i as i32] = s;
        }
        for i in 1..=nes {
            let (mut en, mut heat, mut siginc) = (0.0, 0.0, 0.0);
            iheat(c, xss[i] * EMEV, &mut en, &mut idis, &mut scr, &mut heat, &mut siginc);
            xss[lhnm - 1 + i] = xss[iinc - 1 + i] * heat / EMEV;
        }

        //--process photoelectric data
        //--for fluorescence photons
        //--and contribution to heating
        for i in 1..=nes {
            xss[lhnm - 1 + i] = xss[lhnm - 1 + i] + xss[eszg - 1 + i] * xss[iabs - 1 + i];
        }
        if nlax == 0 {
            c.mess("acepho", "no atomic relaxation data", "fluorescence data not processed");
        } else if nflo > 0 {
            alax(c, nin, nlax, matd, xss, jflo, eszg, iabs, lhnm, &mut scr, nes);
        }

        //--add in heating contribution from pair production
        for i in 1..=nes {
            xss[lhnm - 1 + i] = xss[lhnm - 1 + i] + xss[ipair - 1 + i] * (xss[eszg - 1 + i] - epair);
        }

        //--convert heating to a per collision basis
        for i in 1..=nes {
            let tot = xss[iinc - 1 + i] + xss[icoh - 1 + i] + xss[iabs - 1 + i] + xss[ipair - 1 + i];
            xss[lhnm - 1 + i] = xss[lhnm - 1 + i] / tot;
        }

        //--finished with photon data
        c.closz(nin);
        let p = &mut self.pho;
        p.len2 = len2;
        p.z = z;
        p.nes = nes;
        p.nflo = nflo;
        p.eszg = eszg;
        p.jinc = jinc;
        p.jcoh = jcoh;
        p.jflo = jflo;
        p.lhnm = lhnm;
        let zaid = iza as f64 + suff;
        p.hz = if mcnpx == 0 {
            fix(&format!("{}p", ffmt::f(zaid, 9, 2)), 13)
        } else {
            fix(&format!("{}pp ", ffmt::f(zaid, 10, 3)), 13)
        };
        p.tz = 0.0;
        p.hd = format!("  {}", dater());
        p.hm = format!("   mat{}", ffmt::i(matd, 4));
        let hk = self.hk.clone();
        if iprint > 0 {
            self.phoprt(c, xss, &hk);
        }
        self.phoout(c, xss, itype, nace, ndir, mcnpx, &hk, izn, awn);
    }

    /// `phofix`: print and or edit an ACE photoatomic file.
    pub fn phofix(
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
        let n_hz = if mcnpx == 0 { 10 } else { 13 };

        //--read type 1 ace format file
        c.openz(nin, 0);
        if itype == 1 {
            let r = c.io.read_line(nin);
            let p = &mut self.pho;
            let mut hz = fix(&p.hz, 13).into_bytes();
            hz[..n_hz].copy_from_slice(rd_a(&r, 0, n_hz).as_bytes());
            p.hz = String::from_utf8_lossy(&hz).into_owned();
            p.aw0 = rd_f(&r, n_hz, 12, 6);
            p.tz = rd_f(&r, n_hz + 13, 11, 4);
            p.hd = rd_a(&r, n_hz + 25, 10);
            let r = c.io.read_line(nin);
            hko = rd_a(&r, 0, 70);
            self.pho.hm = rd_a(&r, 70, 10);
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
            self.pho.set_ints(&v);
            let n = (self.pho.len2 + 3) / 4;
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
            let ph = &mut self.pho;
            let mut hz = fix(&ph.hz, 13).into_bytes();
            hz[..n_hz].copy_from_slice(take(n_hz));
            ph.hz = String::from_utf8_lossy(&hz).into_owned();
            ph.aw0 = f64::from_le_bytes(take(8).try_into().unwrap());
            ph.tz = f64::from_le_bytes(take(8).try_into().unwrap());
            ph.hd = String::from_utf8_lossy(take(10)).into_owned();
            hko = String::from_utf8_lossy(take(70)).into_owned();
            ph.hm = String::from_utf8_lossy(take(10)).into_owned();
            for i in 0..16 {
                izo[i] = i32::from_le_bytes(take(4).try_into().unwrap());
                awo[i] = f64::from_le_bytes(take(8).try_into().unwrap());
            }
            let v: Vec<i32> = (0..48).map(|_| i32::from_le_bytes(take(4).try_into().unwrap())).collect();
            ph.set_ints(&v);
            let len2 = ph.len2;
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
        let p = &mut self.pho;
        let hz = fix(&p.hz, 13);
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
            p.hz = if mcnpx > 0 {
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
            self.phoprt(c, xss, &hk);
        }
        if nout > 0 {
            self.phoout(c, xss, itype, nout, ndir, mcnpx, &hk, izn, awn);
        }
    }

    /// `phoprt`: print ACE photon interaction data from memory.
    fn phoprt(&mut self, c: &mut Ctx, xss: &RV, hk: &str) {
        let p = &self.pho;
        let o = &mut c.io;
        let star = "      ***********************";
        let bar = "      *                     *";
        o.so(&format!("1{}", "\n".repeat(7)));
        o.so(&format!("{}zaid {}", " ".repeat(38), fix(&p.hz, 13)));
        o.so(&format!("{}awr{}", " ".repeat(39), ffmt::f(p.aw0, 10, 3)));
        o.so(&format!("{}{}temp{}", star, " ".repeat(9), ffmt::e1p(p.tz, 10, 2)));
        o.so(&format!("{}{}date{}", bar, " ".repeat(9), fix(&p.hd, 10)));
        o.so(&format!("      *     photo-atomic    *{}mat{}", " ".repeat(10), fix(&p.hm, 10)));
        o.so(bar);
        o.so(&format!("      *   ace format file   *{}len2{}", " ".repeat(9), ffmt::i(p.len2, 10)));
        o.so(&format!("{}{}z{}", bar, " ".repeat(12), ffmt::i(p.z, 10)));
        o.so(&format!("      *     processed by    *{}nes{}", " ".repeat(10), ffmt::i(p.nes, 10)));
        o.so(&format!("{}{}nflo{}", bar, " ".repeat(9), ffmt::i(p.nflo, 10)));
        o.so("      *        njoy         *");
        o.so(&format!("{}{}eszg{}", bar, " ".repeat(9), ffmt::i(p.eszg, 10)));
        o.so(&format!("{}{}jinc{}", star, " ".repeat(9), ffmt::i(p.jinc, 10)));
        o.so(&format!("{}jcoh{}", " ".repeat(38), ffmt::i(p.jcoh, 10)));
        o.so(&format!("{}jflo{}", " ".repeat(38), ffmt::i(p.jflo, 10)));
        o.so(&format!("{}lhnm{}\n\n", " ".repeat(38), ffmt::i(p.lhnm, 10)));
        o.so(&format!("      hk--- {}\n\n\n", fix(hk, 70)));

        //--print eszg block
        let nes = p.nes;
        let ieg = p.eszg - 1;
        let iinc = ieg + nes;
        let icoh = iinc + nes;
        let iabs = icoh + nes;
        let ipair = iabs + nes;
        let ihtng = p.lhnm - 1;

        //--if this is a stand-alone acer iopt=7 job then iverf retains
        //  its default -1 value and the values written as natural logs
        //  need to be converted back to real numbers prior to printing.
        let iverf = c.iverf;
        let col = |x: f64, logs: bool| -> String {
            let mut x = x;
            if logs && iverf == -1 && x != 0.0 {
                x = x.exp();
            }
            if x != 0.0 {
                ffmt::e1p(x, 14, 4)
            } else {
                " ".repeat(14)
            }
        };
        let dash = "    ----------";
        for i in 1..=nes {
            if i % 57 == 1 {
                c.io.so(&format!(
                    "1\n     i        energy    incoherent      coherent    photoelect     pair prod       heating\n  ----{}",
                    dash.repeat(6)
                ));
            }
            let s = format!(
                " {}{}{}{}{}{}{}",
                ffmt::i(i, 5),
                col(xss[ieg + i], true),
                col(xss[iinc + i], true),
                col(xss[icoh + i], true),
                col(xss[iabs + i], true),
                col(xss[ipair + i], true),
                col(xss[ihtng + i], false)
            );
            c.io.so(&s);
        }
        c.io.so("\n the above numbers are stored as logs on the ace file");

        //--print the incoherent scattering function
        c.io.so("\n\n incoherent scattering function\n ------------------------------");
        let (jinc, jcoh, jflo, nflo) = (p.jinc, p.jcoh, p.jflo, p.nflo);
        print6(c, xss, jinc, 21);

        //--print the coherent from factors
        c.io.so("\n\n coherent sampling integral\n --------------------------");
        print6(c, xss, jcoh, 55);
        c.io.so("\n\n coherent scattering function\n ----------------------------");
        print6(c, xss, jcoh + 55, 55);

        //--print the fluorescence data
        if nflo > 0 {
            c.io.so("\n\n fluorescence data\n -----------------");
            c.io.so("\n          edge       phi         y           f\n    ----------   -------   -------   ---------");
            for i in 1..=nflo {
                // xss(0) (jflo=0, a photonuclear file read as photo-atomic)
                // is the malloc header before the array in gfortran: a tiny
                // number that prints as zero.
                let v = |j: i32| {
                    let k = jflo + i - 1 + nflo * (j - 1);
                    if k < 1 { 0.0 } else { xss[k] }
                };
                c.io.so(&format!(
                    "   {}{}{}  {}",
                    ffmt::f(v(1), 11, 7),
                    ffmt::f(v(2), 10, 4),
                    ffmt::f(v(3), 10, 4),
                    ffmt::f(v(4), 10, 6)
                ));
            }
        }
    }

    /// `phoout`: write photo-atomic ACE data to output and directory files.
    fn phoout(
        &mut self,
        c: &mut Ctx,
        xss: &mut RV,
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

        //--branch according to ace file type
        if itype == 1 {
            c.openz(nout, 1);
        }
        if itype == 2 {
            c.openz(-nout, 1);
        }
        let n_hz = if mcnpx == 0 { 10 } else { 13 };
        let (lrec, nern);

        //--write type-1 header block
        if itype == 1 {
            let p = &self.pho;
            let l1 = format!(
                "{}{} {} {}",
                &fix(&p.hz, 13)[..n_hz],
                ffmt::f(p.aw0, 12, 6),
                ffmt::e1p(p.tz, 11, 4),
                fix(&p.hd, 10)
            );
            c.io.write_line(nout, &l1);
            c.io.write_line(nout, &format!("{}{}", fix(hk, 70), fix(&p.hm, 10)));
            write_izaw(c, nout, izn, awn);
            write_ints(c, nout, &p.ints());
            let (eszg, nes, jinc, jflo, nflo, lhnm) = (p.eszg, p.nes, p.jinc, p.jflo, p.nflo, p.lhnm);

            //--eszg block.
            //  convert to natural log, if not already done, prior to writing
            let mut l = eszg;
            for _ in 1..=5 * nes {
                if xss[l] != 0.0 && c.iverf != -1 {
                    xss[l] = xss[l].ln();
                }
                self.typen(c, xss, l, nout, 2);
                l += 1;
            }

            //--form factor blocks
            let mut l = jinc;
            for _ in 1..=21 + 2 * 55 {
                self.typen(c, xss, l, nout, 2);
                l += 1;
            }

            //--fluorescence data block
            let mut l = jflo;
            if nflo != 0 {
                for _ in 1..=4 * nflo {
                    self.typen(c, xss, l, nout, 2);
                    l += 1;
                }
            }

            //--heating block
            let mut l = lhnm;
            for _ in 1..=nes {
                self.typen(c, xss, l, nout, 2);
                l += 1;
            }

            //--finished
            self.typen(c, xss, l, nout, 3);
            nern = 0;
            lrec = 0;

        //--write ace file in type 2 format
        } else {
            let p = &self.pho;
            let mut r = RecW::new();
            wr_chars(&mut r, &fix(&p.hz, 13)[..n_hz]);
            r.r(p.aw0).r(p.tz);
            wr_chars(&mut r, &fix(&p.hd, 10));
            wr_chars(&mut r, &fix(hk, 70));
            wr_chars(&mut r, &fix(&p.hm, 10));
            for i in 0..16 {
                r.i(izn[i]).r(awn[i]);
            }
            for v in p.ints() {
                r.i(v);
            }
            c.io.write_rec(nout, r);
            let mut ll = 0;
            let mut nn = p.len2;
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
            nern = ner;
            lrec = ner * nbw;
        }

        //--output directory for mcnp
        let p = &self.pho;
        c.openz(ndir, 1);
        let s = format!(
            "{}{} filename route{} 1 {}{}{}{}",
            &fix(&p.hz, 13)[..n_hz],
            ffmt::f(p.aw0, 12, 6),
            ffmt::i(itype, 2),
            ffmt::i(p.len2, 8),
            ffmt::i(lrec, 6),
            ffmt::i(nern, 6),
            ffmt::e1p(p.tz, 10, 3)
        );
        c.io.write_line(ndir, &s);
        c.closz(ndir);
    }
}

/// `(1x,1p,6e14.4)` of `n` values of `xss` from `l`.
fn print6(c: &mut Ctx, xss: &RV, l: i32, n: i32) {
    let v: Vec<f64> = (0..n).map(|i| xss[l + i]).collect();
    for ch in v.chunks(6) {
        let s: String = ch.iter().map(|&x| ffmt::e1p(x, 14, 4)).collect();
        c.io.so(&format!(" {}", s));
    }
}

/// `iheat`: compute incoherent heating and cross section.
fn iheat(c: &Ctx, e: f64, enext: &mut f64, idis: &mut i32, a: &mut RV, heat: &mut f64, siginc: &mut f64) {
    const QP10: [f64; 10] = [
        -1.0,
        -0.9195339082,
        -0.7387738651,
        -0.4779249498,
        -0.1652789577,
        0.1652789577,
        0.4779249498,
        0.7387738651,
        0.9195339082,
        1.0,
    ];
    const QW10: [f64; 10] = [
        0.0222222222,
        0.1333059908,
        0.2248893420,
        0.2920426836,
        0.3275397612,
        0.3275397612,
        0.2920426836,
        0.2248893420,
        0.1333059908,
        0.0222222222,
    ];
    let c2 = 0.249467e0;
    let c3 = 1.95693e-6;
    let c4 = 0.0485262e0;
    let c5 = 20.60744e0;
    let rndoff = 1.0000001e0;
    let big = 1.0e10;
    let one = 1.0;
    // single precision literals in the Fortran
    let u_lim = 0.99999f32 as f64;
    let u_end = -0.9999f32 as f64;

    //--photon incoherent scattering and heating.
    let zz = a[2];
    let enow = c3 * e;
    let enowi = 1.0 / enow;
    let enow2 = enow * enow;
    let mut pnow = enow;
    let mut xnow = 0.0;
    let xzz = c5 * (enow / 500.0).sqrt();
    let t = 2.0 * enow * (1.0 + enow) / (1.0 + 2.0 * enow);
    let q2m = t * t;
    let (mut ip, mut ir) = (0, 0);
    let (mut snow, mut xnext) = (0.0, 0.0);
    if xzz <= zz {
        ip = 2;
        ir = 1;
        c.terpa(&mut snow, xnow, &mut xnext, idis, &a.at(1), &mut ip, &mut ir);
    } else {
        snow = zz;
        xnext = big;
    }
    let mut arg = 0.0;
    *siginc = 0.0;
    let mut ebar = 0.0;
    let mut unow = 0.0;

    //--loop over panels defined by form factor breaks.
    //--also limit panels by the fractional energy change
    let mut idone = 0;
    while idone == 0 {
        let mut unext = 0.0;
        while idone == 0 {
            let t = c4 * xnext;
            let q2 = t * t;
            unext = -1.0;
            if q2 > q2m {
                idone = 1;
            } else {
                unext = 1.0 - ((1.0 - q2 * enowi) - (1.0 + q2).sqrt()) / (q2 - enow2 - 2.0 * enow);
                if unext < -one {
                    unext = -1.0;
                }
                if unext < u_lim {
                    idone = 1;
                } else {
                    xnow = xnext * rndoff;
                    c.terpa(&mut snow, xnow, &mut xnext, idis, &a.at(1), &mut ip, &mut ir);
                }
            }
        }
        idone = 0;
        let mut pnext = enow / (1.0 + 2.0 * enow);
        let px = enow / (1.0 + enow * (1.0 - unext));
        if px > pnext {
            pnext = px;
        }
        if pnext < pnow / 2.0 {
            pnext = pnow / 2.0;
        }
        if pnext > pnow / rndoff {
            pnext = pnow / rndoff;
        }
        let aq = (pnext + pnow) / 2.0;
        let bq = (pnext - pnow) / 2.0;
        for iq in 1..=10 {
            let uq = aq + bq * QP10[iq - 1];
            let wq = -c2 * bq * QW10[iq - 1];
            pnow = uq;
            if iq > 1 {
                let pnowi = 1.0 / pnow;
                unow = 1.0 + enowi - pnowi;
                if xzz <= zz {
                    let rm2 = (1.0 - unow) / 2.0;
                    let rm = rm2.sqrt();
                    let rt = 1.0 + 2.0 * enow * rm2;
                    xnow = c5 * 2.0 * enow * rm * (rt + enow2 * rm2).sqrt() / rt;
                    xnow = xnow * rndoff;
                    c.terpa(&mut snow, xnow, &mut xnext, idis, &a.at(1), &mut ip, &mut ir);
                }
                let dk = unow - 1.0;
                let fact = snow * (enow * pnowi + pnow * enowi + dk * (2.0 + dk)) / enow2;
                arg = fact;
            }
            *siginc = *siginc + wq * arg;
            ebar = ebar + wq * arg * pnow / c3;
        }
        if unow < u_end {
            idone = 1;
        }
    }

    //--compute final results
    ebar = ebar / *siginc;
    *heat = e - ebar;
    *enext = big;
}

/// `alax`: generate fluorescence data in the Cashwell-Everett format.
/// `fluor`, `ener`, `abs` and `heat` are the parts of `xss` at `jflo`,
/// `eszg`, `iabs` and `lhnm`.
fn alax(
    c: &mut Ctx,
    nin: i32,
    nlax: i32,
    matd: i32,
    xss: &mut RV,
    jflo: i32,
    eszg: i32,
    iabs: i32,
    lhnm: i32,
    a: &mut RV,
    nes: i32,
) {
    let dn = 0.9999e0;
    let up = 1.0001e0;
    let mut loc = [0i32; 51];
    let (mut nb, mut nw) = (0, 0);
    let fl = |k: i32| jflo - 1 + k;
    let ener = |xss: &RV, i: i32| xss[eszg - 1 + i];
    let abs = |xss: &RV, i: i32| xss[iabs - 1 + i];
    let ht = |i: i32| lhnm - 1 + i;

    //--charge for desired material
    let iz = matd / 100;

    //--read in the atomic relaxation file for the desired material
    c.repoz(nin);
    c.openz(nlax, 0);
    c.tpidio(nlax, 0, 0, &mut a.at(1), &mut nb, &mut nw);
    loop {
        c.contio(nlax, 0, 0, &mut a.at(1), &mut nb, &mut nw);
        if c.math <= 0 {
            c.error("alax", "mat not found", " ");
        }
        if c.math == matd {
            break;
        }
        c.tomend(nlax, 0, 0, &mut a.at(1));
    }
    c.tofend(nlax, 0, 0, &mut a.at(1));
    c.contio(nlax, 0, 0, &mut a.at(1), &mut nb, &mut nw);
    let nss = c.n1h;
    let mut ll = 1;
    for iss in 1..=nss {
        loc[iss as usize] = ll;
        if ll > NWSCR {
            c.error("alax", "storage exceeded for the atomic relaxation data", " ");
        }
        c.listio(nlax, 0, 0, &mut a.at(ll), &mut nb, &mut nw);
        ll += nw;
        while nb != 0 {
            if ll > NWSCR {
                c.error("alax", "storage exceeded for the atomic relaxation data", " ");
            }
            c.moreio(nlax, 0, 0, &mut a.at(ll), &mut nb, &mut nw);
            ll += nw;
        }
    }

    //--read in the photoionization cross section for the material
    c.openz(nin, 0);
    c.tpidio(nin, 0, 0, &mut a.at(ll), &mut nb, &mut nw);
    loop {
        c.contio(nin, 0, 0, &mut a.at(ll), &mut nb, &mut nw);
        if c.math <= 0 {
            c.error("spect", "mat not found", " ");
        }
        if c.math == matd {
            break;
        }
        c.tomend(nin, 0, 0, &mut a.at(ll));
    }
    c.tofend(nin, 0, 0, &mut a.at(ll));
    c.findf(matd, 23, 522, nin);
    c.contio(nin, 0, 0, &mut a.at(ll), &mut nb, &mut nw);
    let (mut en, mut idis, mut sig) = (0.0, 0, 0.0);
    c.gety1(0.0, &mut en, &mut idis, &mut sig, nin, &mut a.at(ll));
    let _ = sig;

    //--for z>30, get the l1, l2, and l3 edges and jumps
    // (unset locals: gfortran -O0 gives what the stack has; the data
    // used here sets them before use)
    let mut enl = [0f64; 4];
    let mut rhol = [0f64; 4];
    let (mut slo, mut shi) = (0.0, 0.0);
    if iz > 30 {
        for i in 1..=3usize {
            let jj = loc[5 - i];
            enl[4 - i] = a[jj + 6];
            let e = dn * enl[4 - i];
            c.gety1(e, &mut en, &mut idis, &mut slo, nin, &mut a.at(ll));
            let e = up * enl[4 - i];
            c.gety1(e, &mut en, &mut idis, &mut shi, nin, &mut a.at(ll));
            rhol[4 - i] = slo / shi;
        }
    }

    //--get the energy and jump of the k edge
    let ek = a[7];
    let e = dn * ek;
    c.gety1(e, &mut en, &mut idis, &mut slo, nin, &mut a.at(ll));
    let e = up * ek;
    c.gety1(e, &mut en, &mut idis, &mut shi, nin, &mut a.at(ll));
    let rhok = slo / shi;

    let (mut el2, mut pl2, mut el3, mut pl3) = (0.0, 0.0, 0.0, 0.0);

    //--case of 11<z<20
    if iz > 11 && iz < 20 {
        //--average all the transitions to the k shell
        let n = nint(a[6]);
        let mut sum1 = 0.0;
        let mut sum2 = 0.0;
        for i in 1..=n {
            let jj = 8 + 6 * i;
            if nint(a[jj]) == 0 {
                sum1 = sum1 + a[jj + 2];
                sum2 = sum2 + a[jj + 1] * a[jj + 2];
            }
        }
        sum2 = sum2 / sum1;

        //--subtract the photon energy from the heating
        for i in 1..=nes {
            if ener(xss, i) > ek / EMEV {
                xss[ht(i)] = xss[ht(i)] - abs(xss, i) * sum1 * sum2 / EMEV;
            }
        }

        //--store the results
        xss[fl(1)] = ek / EMEV;
        xss[fl(2)] = ek / EMEV;
        xss[fl(3)] = rhok;
        xss[fl(4)] = 1.0;
        xss[fl(5)] = 0.0;
        xss[fl(6)] = (1.0 - rhok) * sum1;
        xss[fl(7)] = 0.0;
        xss[fl(8)] = sum2 / EMEV;

    //--case of z>19 and z<31
    } else if iz > 19 && iz < 31 {
        //--extract l2, l3, and total for higher shells
        let n = nint(a[6]);
        let mut sum1 = 0.0;
        let mut sum2 = 0.0;
        for i in 1..=n {
            let jj = 8 + 6 * i;
            if nint(a[jj]) == 0 && nint(a[jj - 1]) == 3 {
                el2 = a[jj + 1];
                pl2 = a[jj + 2];
            } else if nint(a[jj]) == 0 && nint(a[jj - 1]) == 4 {
                el3 = a[jj + 1];
                pl3 = a[jj + 2];
            } else if nint(a[jj]) == 0 && nint(a[jj - 1]) > 4 {
                sum1 = sum1 + a[jj + 2];
                sum2 = sum2 + a[jj + 1] * a[jj + 2];
            }
        }
        sum2 = sum2 / sum1;

        //--subtract the photon energy from the heating
        for i in 1..=nes {
            if ener(xss, i) > ek / EMEV {
                xss[ht(i)] = xss[ht(i)] - abs(xss, i) * (sum1 * sum2 + el2 * pl2 + el3 * pl3) / EMEV;
            }
        }

        //--store the results
        let tot = (pl2 + pl3 + sum1) / (1.0 - rhok);
        let mut y = 0.0;
        let mut phi = rhok;
        xss[fl(1)] = ek / EMEV;
        xss[fl(5)] = phi;
        xss[fl(9)] = y;
        xss[fl(13)] = 0.0;
        phi = phi + pl3 / tot;
        y = y + (1.0 - rhok) * pl3;
        xss[fl(2)] = ek / EMEV;
        xss[fl(6)] = phi;
        xss[fl(10)] = y;
        xss[fl(14)] = el3 / EMEV;
        phi = phi + pl2 / tot;
        y = y + (1.0 - rhok) * pl2;
        xss[fl(3)] = ek / EMEV;
        xss[fl(7)] = phi;
        xss[fl(11)] = y;
        xss[fl(15)] = el2 / EMEV;
        phi = 1.0;
        y = y + (1.0 - rhok) * sum1;
        xss[fl(4)] = ek / EMEV;
        xss[fl(8)] = phi;
        xss[fl(12)] = y;
        xss[fl(16)] = sum2 / EMEV;

    //--all other z values
    } else {
        let rholt = rhol[1] * rhol[2] * rhol[3];
        let elav = (enl[1] + enl[2] + enl[3]) / 3.0;
        let mut wtl = [0f64; 4];
        wtl[1] = 1.0 / rhol[1];
        wtl[2] = wtl[1] / rhol[2];
        wtl[3] = wtl[2] / rhol[3];
        let denom = wtl[3] - 1.0;
        wtl[3] = (wtl[3] - wtl[2]) / denom;
        wtl[2] = (wtl[2] - wtl[1]) / denom;
        wtl[1] = (wtl[1] - 1.0) / denom;

        //--compute the average yield and energy for l fluorescence
        let mut sum1 = 0.0;
        let mut sum2 = 0.0;
        for iss in 2..=4usize {
            let jj = loc[iss];
            let n = nint(a[jj + 5]);
            let wt = wtl[iss - 1];
            for i in 1..=n {
                if nint(a[jj + 7 + 6 * i]) == 0 {
                    sum1 = sum1 + a[jj + 9 + 6 * i] * wt;
                    sum2 = sum2 + a[jj + 8 + 6 * i] * a[jj + 9 + 6 * i] * wt;
                }
            }
        }
        sum2 = sum2 / sum1;
        let ylt = sum1;
        let flt = sum2;
        if flt > enl[1] {
            c.io.so(" L edge problem");
            c.io.so(&format!(" {}{}{}", ffmt::f(flt, 10, 4), ffmt::f(enl[1], 10, 4), ffmt::f(elav, 10, 4)));
        }

        //--extract kalpha1, kalpha2, kbeta1, and kbeta2
        let n = nint(a[6]);
        let mut sum11 = 0.0;
        let mut sum12 = 0.0;
        let mut sum21 = 0.0;
        let mut sum22 = 0.0;
        for i in 1..=n {
            let jj = 8 + 6 * i;
            if nint(a[jj]) == 0 {
                let mm = nint(a[jj - 1]);
                if mm == 3 {
                    el2 = a[jj + 1];
                    pl2 = a[jj + 2];
                } else if mm == 4 {
                    el3 = a[jj + 1];
                    pl3 = a[jj + 2];
                } else if (5..=9).contains(&mm) {
                    sum11 = sum11 + a[jj + 2];
                    sum12 = sum12 + a[jj + 1] * a[jj + 2];
                } else if (10..=16).contains(&mm) {
                    sum21 = sum21 + a[jj + 2];
                    sum22 = sum22 + a[jj + 1] * a[jj + 2];
                }
            }
        }
        if iz >= 37 {
            sum22 = sum22 / sum21;
        } else {
            sum11 = sum11 + sum21;
            sum12 = sum12 + sum22;
            sum21 = 0.0;
        }
        sum12 = sum12 / sum11;

        //--subtract the photon energy from the heating
        for i in 1..=nes {
            if ener(xss, i) > elav / EMEV {
                xss[ht(i)] = xss[ht(i)] - abs(xss, i) * ylt * flt / EMEV;
            }
            if ener(xss, i) > ek / EMEV {
                xss[ht(i)] = xss[ht(i)] - abs(xss, i) * (sum11 * sum12 + sum21 * sum22 + el2 * pl2 + el3 * pl3) / EMEV;
            }
        }

        //--store the results
        let n = if iz > 36 { 6 } else { 5 };
        xss[fl(1)] = elav / EMEV;
        xss[fl(1 + n)] = rholt;
        xss[fl(1 + 2 * n)] = 0.0;
        xss[fl(1 + 3 * n)] = 0.0;
        let mut y = (1.0 - rholt) * ylt;
        xss[fl(2)] = elav / EMEV;
        xss[fl(2 + n)] = 1.0;
        xss[fl(2 + 2 * n)] = y;
        xss[fl(2 + 3 * n)] = flt / EMEV;
        let mut phi = 1.0 / rhok;
        let phik = phi - 1.0;
        let tot = (pl2 + pl3 + sum11 + sum21) / phik;
        phi = 1.0;
        phi = phi + pl3 / tot;
        y = y + phik * pl3;
        xss[fl(3)] = ek / EMEV;
        xss[fl(3 + n)] = phi;
        xss[fl(3 + 2 * n)] = y;
        xss[fl(3 + 3 * n)] = el3 / EMEV;
        phi = phi + pl2 / tot;
        y = y + phik * pl2;
        xss[fl(4)] = ek / EMEV;
        xss[fl(4 + n)] = phi;
        xss[fl(4 + 2 * n)] = y;
        xss[fl(4 + 3 * n)] = el2 / EMEV;
        phi = phi + sum11 / tot;
        y = y + phik * sum11;
        xss[fl(5)] = ek / EMEV;
        xss[fl(5 + n)] = phi;
        xss[fl(5 + 2 * n)] = y;
        xss[fl(5 + 3 * n)] = sum12 / EMEV;
        if iz >= 37 {
            phi = phi + sum21 / tot;
            y = y + phik * sum21;
            xss[fl(6)] = ek / EMEV;
            xss[fl(6 + n)] = phi;
            xss[fl(6 + 2 * n)] = y;
            xss[fl(6 + 3 * n)] = sum22 / EMEV;
        }
    }
}

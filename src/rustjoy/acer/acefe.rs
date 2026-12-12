//! `acefc`, the ENDF stage of the fast data (`acetop` up to `acelod`):
//! the routines that read the ENDF and PENDF tapes and write the scratch
//! tape `mscr` that `acelod` reads (`first`, `tabize`, `unionx`, `awt`,
//! `topfil`, `ordr`, `ptinit`, `ptleg`, `cptab`, `pttab`, `chekit`,
//! `summer`, `fix6`, `gamsum`, `convr`, `aordr`, `gamout`).
//!
//! The module variables of `acefc` that these routines use are the
//! fields of `Fe` (and of `Fc` for the ones that the other parts use
//! too). They keep their values from one ACER run to the next.

// the Fortran initial values are kept, also where they are not read
#![allow(unused_assignments)]

use super::acefc::Fc;
use super::Acer;
use crate::endf::Ctx;
use crate::farr::{IV, RV};
use crate::ffmt;
use crate::fio::{RecR, RecW};
use crate::fmath::{exp, log, nint, sqrt};
use crate::mathm::legndr;
use crate::util::sigfig;

const NXCMAX: i32 = 1000;
const MAXPR: i32 = 300;
const MAXPP: i32 = 250;
/// Extra words at the end of the scratch arrays: the Fortran arrays
/// have no bounds checks, so a small overrun there is no error.
const SLACK: usize = 2000;

/// The module variables of `acefc` for the ENDF stage.
pub struct Fe {
    pub nxc: i32,
    pub mfs: IV,
    pub mts: IV,
    pub ncs: IV,
    pub mscr: i32,
    pub iold: i32,
    pub inew: i32,
    pub nscr: i32,
    pub za: f64,
    pub awr: f64,
    pub mt19: i32,
    /// mf1x(1:3)
    pub mf1x: IV,
    pub elast: f64,
    pub elim: f64,
    pub ngmt: i32,
    pub nned: i32,
    pub mt16: i32,
    pub mt455: i32,
    pub mt5n: i32,
    pub mt5p: i32,
    pub mt5d: i32,
    pub mt5t: i32,
    pub mt5he3: i32,
    pub mt5a: i32,
    pub mt103: i32,
    pub mt104: i32,
    pub mt105: i32,
    pub mt106: i32,
    pub mt107: i32,
    pub mpmin: i32,
    pub mpmax: i32,
    pub mdmin: i32,
    pub mdmax: i32,
    pub mtmin: i32,
    pub mtmax: i32,
    pub m3min: i32,
    pub m3max: i32,
    pub m4min: i32,
    pub m4max: i32,
    pub nlib: i32,
    pub lrel: i32,
    pub nver: i32,
    pub mcoars: i32,
    pub npt: i32,
    pub ipnu: i32,
    pub jpnu: i32,
    pub nkk: i32,
    pub nsix: i32,
    pub n16: i32,
    pub t201: f64,
    pub t203: f64,
    pub t204: f64,
    pub t205: f64,
    pub t206: f64,
    pub t207: f64,
    pub nprod: i32,
    pub kprod: IV,
    pub mprod: IV,
    pub iprod: IV,
    pub lprod: IV,
    pub ntrpp: i32,
    pub nf12s: i32,
    pub mf12s: IV,
    pub nf16s: i32,
    pub mf16s: IV,
    pub ethr: RV,
    pub disc: RV,
    pub gmt: RV,
    pub xat: RV,
}

impl Default for Fe {
    fn default() -> Self {
        Self::new()
    }
}

impl Fe {
    pub fn new() -> Fe {
        Fe {
            nxc: 0,
            mfs: IV::new(NXCMAX as usize + 10),
            mts: IV::new(NXCMAX as usize + 10),
            ncs: IV::new(NXCMAX as usize + 10),
            mscr: 0,
            iold: 0,
            inew: 0,
            nscr: 0,
            za: 0.0,
            awr: 0.0,
            mt19: 0,
            mf1x: IV::new(3),
            elast: 0.0,
            elim: 0.0,
            ngmt: 0,
            nned: 0,
            mt16: 0,
            mt455: 0,
            mt5n: 0,
            mt5p: 0,
            mt5d: 0,
            mt5t: 0,
            mt5he3: 0,
            mt5a: 0,
            mt103: 0,
            mt104: 0,
            mt105: 0,
            mt106: 0,
            mt107: 0,
            mpmin: 0,
            mpmax: 0,
            mdmin: 0,
            mdmax: 0,
            mtmin: 0,
            mtmax: 0,
            m3min: 0,
            m3max: 0,
            m4min: 0,
            m4max: 0,
            nlib: 0,
            lrel: 0,
            nver: 0,
            mcoars: 0,
            npt: 0,
            ipnu: 0,
            jpnu: 0,
            nkk: 0,
            nsix: 0,
            n16: 0,
            t201: 0.0,
            t203: 0.0,
            t204: 0.0,
            t205: 0.0,
            t206: 0.0,
            t207: 0.0,
            nprod: 0,
            kprod: IV::new(MAXPR as usize + 10),
            mprod: IV::new(MAXPR as usize + 10),
            iprod: IV::new(MAXPR as usize + 10),
            lprod: IV::new(MAXPR as usize + 10),
            ntrpp: 0,
            nf12s: 0,
            mf12s: IV::new(MAXPP as usize + 10),
            nf16s: 0,
            mf16s: IV::new(MAXPP as usize + 10),
            ethr: RV::new(0),
            disc: RV::new(0),
            gmt: RV::new(0),
            xat: RV::new(0),
        }
    }
}

/// `write(nsyso,...)` of a message line of the ENDF stage.
fn so(c: &mut Ctx, s: &str) {
    c.io.so(s);
}

/// `(1p,e12.5)` and friends.
fn e1p(x: f64, w: usize, d: usize) -> String {
    ffmt::e1p(x, w, d)
}

impl Acer {
    /// `acetop`: the fast data.
    #[allow(clippy::too_many_arguments)]
    pub fn acetop(
        &mut self,
        c: &mut Ctx,
        nendf: i32,
        npend: i32,
        ngend: i32,
        matd: i32,
        tempd: f64,
        newfor: i32,
        iopp: i32,
        thin: &[f64; 4],
        xss: &mut RV,
        nace: i32,
        ndir: i32,
        iprint: i32,
        itype: i32,
        mcnpx: i32,
        suff: f64,
        izn: &[i32; 16],
        awn: &[f64; 16],
        ismooth: i32,
        izaoption: i32,
    ) {
        let fc = &mut self.fc;
        let fe = &mut self.fe;
        let mut matd = matd;
        let (mut nb, mut nw) = (0i32, 0i32);
        let mut b = RV::new(17 + SLACK);

        //--initialize
        fc.nxsd = [0; 5];
        fc.jxsd = [0; 2];
        fc.esz = 0;
        fc.nu = 0;
        fc.mtr = 0;
        fc.lqr = 0;
        fc.tyr = 0;
        fc.lsig = 0;
        fc.sig = 0;
        fc.land = 0;
        fc.and = 0;
        fc.ldlw = 0;
        fc.dlw = 0;
        fc.gpd = 0;
        fc.mtrp = 0;
        fc.lsigp = 0;
        fc.sigp = 0;
        fc.landp = 0;
        fc.andp = 0;
        fc.ldlwp = 0;
        fc.dlwp = 0;
        fc.yp = 0;
        fc.fis = 0;
        fc.end = 0;
        fc.iurpt = 0;
        fc.nud = 0;
        fc.dndat = 0;
        fc.ldnd = 0;
        fc.dnd = 0;
        fc.ptype = 0;
        fc.ntro = 0;
        fc.ploct = 0;

        //--assign units
        c.openz(nendf, 0);
        c.openz(npend, 0);
        c.openz(ngend, 0);

        //--determine what endf version is being used
        c.repoz(nendf);
        c.tpidio(nendf, 0, 0, &mut b.at(1), &mut nb, &mut nw);
        c.contio(nendf, 0, 0, &mut b.at(1), &mut nb, &mut nw);
        fe.nlib = c.n1h;
        c.contio(nendf, 0, 0, &mut b.at(1), &mut nb, &mut nw);
        if c.n1h != 0 {
            c.iverf = 4;
        } else if c.n2h == 0 {
            c.iverf = 5;
        } else {
            c.iverf = 6;
        }
        so(c, &format!("\n using endf-{} format", ffmt::i(c.iverf, 1)));
        c.contio(nendf, 0, 0, &mut b.at(1), &mut nb, &mut nw);
        fe.lrel = c.l1h;
        fe.nver = c.n2h;

        //--assign scratch units
        fe.mscr = 10;
        if npend < 0 {
            fe.mscr = -fe.mscr;
        }
        c.openz(fe.mscr, 1);
        fe.iold = 11;
        fe.inew = 12;
        fe.nscr = 13;
        let mut nscr2 = 14;

        //--ace parameters
        fc.ner = 512;
        fc.nbw = 8;
        fc.nbina = 32;
        fc.nbinp = 20;

        //--read the endf and pendf tapes
        let mut nethr = 0;
        let mut itab = 0;
        let mscr = fe.mscr;
        fe.first(c, fc, nendf, npend, mscr, &mut nethr, &mut itab, matd, tempd, newfor, iopp);
        let mut nedis = 0;
        fe.convr(c, fc, nendf, npend, &mut nscr2, 0, &mut nedis, &mut nethr, &mut matd);
        fe.unionx(c, fc, nendf, npend, mscr, matd, nedis, nethr, thin);
        fe.topfil(c, fc, nendf, mscr, matd, newfor);
        if fe.ngmt != 0 {
            fe.gamsum(c, npend, mscr, nscr2, matd, iopp);
        }
        if fe.ngmt != 0 {
            fe.gamout(c, fc, ngend, nendf, mscr, nscr2, matd);
        }

        //--terminate the scratch file
        c.amend(mscr, 0);
        c.atend(mscr, 0);
        if std::env::var_os("RUSTJOY_ACER_SCRATCH").is_some() {
            dump_scratch(c, mscr);
            // and the listing so far, to compare with the start of the
            // Fortran listing
            let _ = std::fs::write("acer_listing.txt", &c.io.out);
        }

        //--load ace data into memory.
        self.acelod(c, xss, mscr, suff, matd, tempd, newfor, mcnpx, ismooth, izaoption);

        //--print ace file.
        let hk = self.hk.clone();
        if iprint > 0 {
            self.aceprt(c, xss, &hk);
        }

        //--write output file in desired mode.
        if nace != 0 {
            self.aceout(c, xss, itype, nace, ndir, &hk, izn, awn, mcnpx);
        }

        //--acetop is finished.
        self.fc.egn.clear();
        c.closz(nendf);
        c.closz(npend);
        c.closz(nscr2);
        c.closz(ngend);
        c.closz(mscr);
    }
}

/// Write the scratch tape `mscr` to `acer_scratch.txt` in the working
/// directory, in the same form as the dump of the patched Fortran used
/// for the checks (text: the lines; binary: `(6i8)` of the record head
/// and the count, then `(4z17)` of the values).
fn dump_scratch(c: &mut Ctx, mscr: i32) {
    let nun = mscr.abs();
    c.io.rewind(nun);
    let mut out = String::new();
    if mscr > 0 {
        while !c.io.line_eof(nun) {
            let r = c.io.read_line(nun);
            let s = String::from_utf8_lossy(&r).into_owned();
            out.push_str(s.trim_end());
            out.push('\n');
        }
    } else {
        while !c.io.rec_eof(nun) {
            let r = c.io.read_rec(nun);
            let gi = |k: usize| i32::from_le_bytes(r[4 * k..4 * k + 4].try_into().unwrap());
            if r.len() < 20 {
                out.push_str("bad record\n");
                break;
            }
            let (m, f, t, nb, nw) = (gi(0), gi(1), gi(2), gi(3), gi(4));
            let have = ((r.len() - 20) / 8) as i32;
            let k = if have >= nw {
                nw
            } else if have >= 6 {
                6
            } else {
                out.push_str("bad record\n");
                break;
            };
            for v in [m, f, t, nb, nw, k] {
                out.push_str(&ffmt::i(v, 8));
            }
            out.push('\n');
            if f != 0 || t != 0 || k != 17 {
                let vals: Vec<u64> =
                    (0..k as usize).map(|i| u64::from_le_bytes(r[20 + 8 * i..28 + 8 * i].try_into().unwrap())).collect();
                if vals.is_empty() {
                    out.push('\n');
                }
                for ch in vals.chunks(4) {
                    for v in ch {
                        out.push_str(&format!("{:>17X}", v));
                    }
                    out.push('\n');
                }
            }
        }
    }
    c.io.rewind(nun);
    let _ = std::fs::write("acer_scratch.txt", out);
}

impl Fe {
    /// `first`: the first pass on the endf and pendf tapes.
    fn first(
        &mut self,
        c: &mut Ctx,
        fc: &mut Fc,
        nendf: i32,
        npend: i32,
        nout: i32,
        nethr: &mut i32,
        itab: &mut i32,
        matd: i32,
        tempd: f64,
        newfor: i32,
        iopp: i32,
    ) {
        const NGMTMX: i32 = 500;
        let itape = 11;
        let etop = 1.0e10f64;
        let elo = 1.0e-5f64;
        let ehi = 2.0e7f64;
        let zero = 0.0f64;
        let ttol = 1.0f64;
        let err = 0.01f64;
        let (mut nb, mut nw) = (0i32, 0i32);
        let (mut nbt, mut nwt) = (0i32, 0i32);
        let mut b = RV::new(350 + SLACK);
        let (mut e, mut enext, mut y) = (0.0f64, 0.0f64, 0.0f64);
        let mut idis = 0i32;

        *nethr = 300;
        self.ethr = RV::new(*nethr as usize + SLACK);
        self.gmt = RV::new(NGMTMX as usize + SLACK);
        self.ngmt = 0;
        self.ntrpp = 0;
        self.nf12s = 0;
        let mut nwscr = 2 * c.npage + 50;
        let mut scr = RV::new(nwscr as usize + SLACK);
        c.nsh = 0;
        c.nsc = 0;
        *itab = 0;
        c.repoz(nendf);
        c.repoz(npend);
        c.repoz(nout);
        c.tpidio(npend, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
        c.tpidio(nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        c.findf(matd, 1, 451, npend);
        c.findf(matd, 1, 451, nendf);
        let mut delta = ttol;
        let mut nxp = 0;
        let mut jscr = 7;
        let mut temp;
        while delta >= ttol {
            c.contio(npend, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            if c.math != matd {
                c.error("first", "desired temperature not found.", " ");
            }
            self.za = nint(scr[1]) as f64;
            self.awr = scr[2];
            nxp = c.n2h;
            jscr = 7;
            fc.is = 0;
            if c.iverf >= 5 {
                c.contio(npend, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
                jscr += 6;
                fc.is = nint(scr[10]);
            }
            if c.iverf == 6 {
                c.contio(npend, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
                jscr += 6;
            }
            fc.awi = 1.0;
            fc.izai = 1;
            fc.izaid = nint(scr[1]);
            fc.ia = fc.izaid % 1000;
            fc.iz = (fc.izaid - fc.ia) / 1000;
            if c.iverf == 6 {
                fc.awi = scr[13];
                let nlib = nint(scr[17]);
                fc.izai = nlib / 10;
                if fc.izai != 1 {
                    so(c, &format!("\n charged incident particle:{}", ffmt::i(fc.izai, 6)));
                }
            }
            c.hdatio(npend, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
            if c.iverf >= 5 {
                nxp = c.n2h;
            }
            temp = scr[jscr];
            delta = (temp - tempd).abs();
            if delta >= ttol {
                c.tomend(npend, 0, 0, &mut scr.at(1));
            }
        }
        c.contio(0, nout, 0, &mut scr.at(1), &mut nbt, &mut nwt);
        if c.iverf >= 5 {
            c.contio(0, nout, 0, &mut scr.at(7), &mut nbt, &mut nwt);
        }
        if c.iverf == 6 {
            c.contio(0, nout, 0, &mut scr.at(13), &mut nbt, &mut nwt);
        }
        c.hdatio(0, nout, 0, &mut scr.at(jscr), &mut nb, &mut nw);
        let nwd = nint(scr[jscr + 4]);
        while nb != 0 {
            c.moreio(npend, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
        }
        c.asend(nout, 0);

        //--read the endf dictionary
        c.contio(nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        let mut nx = c.n2h;
        if c.iverf >= 5 {
            c.contio(nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        }
        if c.iverf == 6 {
            c.contio(nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        }
        self.elim = ehi;
        if c.iverf == 6 && scr[2] > ehi {
            self.elim = scr[2];
        }
        c.hdatio(nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        if c.iverf >= 5 {
            nx = c.n2h;
        }
        while nb != 0 {
            c.moreio(nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        }
        nw = nx * 6;
        let mut dict = RV::new(nw.max(0) as usize + SLACK);
        self.mt5n = 1;
        self.mt5p = 1;
        self.mt5d = 1;
        self.mt5t = 1;
        self.mt5he3 = 1;
        self.mt5a = 1;
        self.mt16 = 0;
        self.mt455 = 0;
        self.mt19 = 0;
        self.mf1x[1] = 0;
        self.mf1x[2] = 0;
        self.mf1x[3] = 0;
        self.nsix = 0;
        self.nxc = 1;
        self.mfs[self.nxc] = 1;
        self.mts[self.nxc] = 451;
        let mut ncds = 0;
        if npend > 0 {
            ncds = nwd + 2;
        }
        if npend < 0 {
            ncds = nwd / 17 + 2;
        }
        self.ncs[self.nxc] = ncds;
        nw = nx;
        let za = self.za;
        let izai = fc.izai;
        if nw != 0 {
            c.dictio(nendf, 0, 0, &mut dict.at(1), &mut nb, &mut nw);
            self.nprod = 0;
            let mut i = 1;
            while i <= nw {
                let mfd = nint(dict[i + 2]);
                let mtd = nint(dict[i + 3]);
                if mfd >= 3 {
                    if (875..=891).contains(&mtd) {
                        self.mt16 = 1;
                    }
                    if mfd == 5 && mtd == 455 {
                        self.mt455 = 1;
                    }
                    if (4..=6).contains(&mfd) && mtd == 19 {
                        self.mt19 = 1;
                    }
                    if mfd == 6 {
                        self.nsix += 1;
                    }
                    if mfd == 12 && iopp != 0 {
                        self.mf1x[1] += 1;
                    }
                    if mfd == 12 && (mtd < 5 || mtd > 600) {
                        self.nf12s += 1;
                        if self.nf12s > MAXPP {
                            c.error("first", "storage exceeded.", " ");
                        }
                        self.mf12s[self.nf12s] = mtd;
                    }
                    if mfd == 13 && iopp != 0 {
                        self.mf1x[2] += 1;
                    }
                    if mfd == 15 && iopp != 0 {
                        self.mf1x[3] += 1;
                    }
                    if iopp != 0 && ((mfd == 12 && mtd != 460) || mfd == 13) {
                        self.ngmt += 1;
                        self.gmt[self.ngmt] = (mfd * 1000 + mtd) as f64;
                    }
                    let mut iflag = 0;
                    if mfd == 3 && mtd == 102 && izai == 1 && za + (izai as f64) < 2004.1f32 as f64 {
                        iflag = 1;
                    }
                    if mfd == 4 && mtd == 2 {
                        iflag = 1;
                    }
                    if mfd == 4
                        && ((600..=648).contains(&mtd)
                            || (650..=698).contains(&mtd)
                            || (700..=748).contains(&mtd)
                            || (750..=798).contains(&mtd)
                            || (800..=848).contains(&mtd))
                    {
                        iflag = 1;
                    }
                    if iflag != 0 && newfor != 0 {
                        if self.nprod + 6 > MAXPR {
                            c.error("first", "too many production items", " ");
                        }
                        let (mut y201, mut y203, mut y204, mut y205, mut y206, mut y207) =
                            (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
                        let mt = mtd;
                        let mf = mfd;
                        let mut izr = 0;
                        let zi = nint(za + izai as f64);
                        if mt == 2 {
                            izr = zi - izai;
                        } else if (50..=91).contains(&mt) {
                            izr = zi - 1;
                            y201 = 1.0;
                        } else if mt == 102 {
                            izr = zi;
                        } else if (600..=649).contains(&mt) {
                            izr = zi - 1001;
                            y203 = 1.0;
                        } else if (650..=699).contains(&mt) {
                            izr = zi - 1002;
                            y204 = 1.0;
                        } else if (700..=749).contains(&mt) {
                            izr = zi - 1003;
                            y205 = 1.0;
                        } else if (750..=799).contains(&mt) {
                            izr = zi - 2003;
                            y206 = 1.0;
                        } else if (800..=849).contains(&mt) {
                            izr = zi - 2004;
                            y207 = 1.0;
                        }
                        if izr == 1001 {
                            y203 += 1.0;
                        }
                        if izr == 1002 {
                            y204 += 1.0;
                        }
                        if izr == 1003 {
                            y205 += 1.0;
                        }
                        if izr == 2003 {
                            y206 += 1.0;
                        }
                        if izr == 2004 {
                            y207 += 1.0;
                        }
                        if izr == 4008 {
                            y207 += 2.0;
                        }
                        let mut ip = 0;
                        if y201 > zero && izai != 1 {
                            ip = 1;
                        } else if y203 > zero && izai != 1001 {
                            ip = 1001;
                        } else if y204 > zero && izai != 1002 {
                            ip = 1002;
                        } else if y205 > zero && izai != 1003 {
                            ip = 1003;
                        } else if y206 > zero && izai != 2003 {
                            ip = 2003;
                        } else if y207 > zero && izai != 2004 {
                            ip = 2004;
                        }
                        if ip != 0 {
                            self.nprod += 1;
                            let n = self.nprod;
                            self.mprod[n] = mt;
                            self.iprod[n] = ip;
                            self.kprod[n] = mf;
                            self.lprod[n] = 0;
                        }
                    }
                }
                i += 6;
            }
        }
        let mut dictp = RV::new((nxp * 6).max(0) as usize + SLACK);
        c.dictio(npend, 0, 0, &mut dictp.at(1), &mut nb, &mut nxp);
        if self.ngmt > NGMTMX {
            c.error("first", "storage exceeded.", " ");
        }
        c.tosend(nendf, 0, 0, &mut scr.at(1));

        //--check for tabulated nubar in mf1
        c.mfh = 1;
        while c.mfh != 0 {
            c.contio(nendf, 0, 0, &mut b.at(1), &mut nb, &mut nw);
            if c.mfh == 1 {
                if c.mth != 452 && c.mth != 455 && c.mth != 456 {
                    c.tosend(nendf, 0, 0, &mut scr.at(1));
                } else {
                    let ln = c.l2h;
                    let mt = c.mth;
                    self.tabize(c, fc, mt, ln, nendf, nout, itape, err, &mut b);
                    *itab = 1;
                }
            }
        }
        c.afend(nout, 0);

        //--write the mf2 records
        c.mfh = 2;
        c.mth = 151;
        let mtt = 151;
        scr[1] = self.za;
        scr[2] = self.awr;
        scr[3] = 0.0;
        scr[4] = 0.0;
        scr[5] = 1.0;
        scr[6] = 0.0;
        c.contio(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
        scr[2] = 1.0;
        c.contio(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
        scr[1] = elo;
        scr[2] = ehi;
        scr[5] = 0.0;
        c.contio(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
        scr[1] = 0.0;
        scr[2] = 0.0;
        c.contio(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
        let nc2 = 4;
        c.asend(nout, 0);

        //--copy mf2/mt153 from the pendf tape
        c.mfh = 2;
        while c.mfh != 0 {
            c.contio(npend, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            if c.mfh > 0 {
                if c.mth == 153 {
                    c.contio(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                    c.tosend(npend, nout, 0, &mut scr.at(1));
                } else {
                    c.tosend(npend, 0, 0, &mut scr.at(1));
                }
            }
        }
        c.afend(nout, 0);
        self.nxc += 1;
        self.mfs[self.nxc] = 2;
        self.mts[self.nxc] = mtt;
        self.ncs[self.nxc] = nc2;
        self.nxc += 1;
        self.mfs[self.nxc] = 3;
        self.mts[self.nxc] = 1;
        self.ncs[self.nxc] = 0;

        //--find the thresholds
        c.findf(matd, 3, 2, npend);
        c.tosend(npend, 0, 0, &mut scr.at(1));
        self.t201 = etop;
        self.t203 = etop;
        self.t204 = etop;
        self.t205 = etop;
        self.t206 = etop;
        self.t207 = etop;
        let mut jethr = 0;
        c.mfh = 1;
        while c.mfh != 0 {
            c.contio(npend, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            if c.mfh != 0 {
                e = 0.0;
                c.gety1(e, &mut enext, &mut idis, &mut y, npend, &mut scr.at(1));
                self.ethr[1 + jethr] = enext;
                jethr += 1;
                if self.nprod > 0 {
                    for i in 1..=self.nprod {
                        if self.mprod[i] == c.mth {
                            let ip = self.iprod[i];
                            if ip == 1 && enext < self.t201 {
                                self.t201 = enext;
                            }
                            if ip == 1001 && enext < self.t203 {
                                self.t203 = enext;
                            }
                            if ip == 1002 && enext < self.t204 {
                                self.t204 = enext;
                            }
                            if ip == 1003 && enext < self.t205 {
                                self.t205 = enext;
                            }
                            if ip == 2003 && enext < self.t206 {
                                self.t206 = enext;
                            }
                            if ip == 2004 && enext < self.t207 {
                                self.t207 = enext;
                            }
                        }
                    }
                }
                c.tosend(npend, 0, 0, &mut scr.at(1));
                if jethr >= *nethr {
                    c.error("first", "too many thresholds", " ");
                }
            }
        }
        if jethr > 1 {
            aordr(&mut jethr, &mut self.ethr);
        }
        *nethr = jethr;
        c.skiprz(npend, -2);

        //--find the particle production thresholds
        if newfor != 0 {
            let nprod3 = self.nprod;
            if self.nsix > 0 {
                c.findf(matd, 6, 0, nendf);
                let mut isix = 0;
                let mut newnw = 0;
                while isix < self.nsix {
                    isix += 1;
                    c.contio(nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    let nk = c.n1h;
                    for _ik in 1..=nk {
                        c.tab1io(nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        if c.mth == 5 {
                            if (c.c1h - 1.0).abs() < 0.0001f32 as f64 {
                                self.mt5n = 0;
                            }
                            if (c.c1h - 1001.0).abs() < 0.0001f32 as f64 {
                                self.mt5p = 0;
                            }
                            if (c.c1h - 1002.0).abs() < 0.0001f32 as f64 {
                                self.mt5d = 0;
                            }
                            if (c.c1h - 1003.0).abs() < 0.0001f32 as f64 {
                                self.mt5t = 0;
                            }
                            if (c.c1h - 2003.0).abs() < 0.0001f32 as f64 {
                                self.mt5he3 = 0;
                            }
                            if (c.c1h - 2004.0).abs() < 0.0001f32 as f64 {
                                self.mt5a = 0;
                            }
                        }
                        let law = c.l2h;
                        let nwtst = 6 + 2 * (nint(scr[5]) + nint(scr[6]));
                        newnw = nwscr.max(nwtst).max(newnw);
                        while nb != 0 {
                            c.moreio(nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        }
                        c.skip6(nendf, 0, 0, &mut scr.at(1), law);
                    }
                    c.contio(nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                }
                if newnw > nwscr {
                    nwscr = newnw;
                    scr = RV::new(nwscr as usize + SLACK);
                }
                c.repoz(nendf);
                c.findf(matd, 6, 0, nendf);
            }
            let mut isix = 0;
            while isix < self.nsix {
                isix += 1;
                c.contio(nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                let nk = c.n1h;
                let mtd = c.mth;
                c.findf(matd, 3, mtd, npend);
                c.contio(npend, 0, 0, &mut b.at(1), &mut nb, &mut nw);
                e = 0.0;
                c.gety1(e, &mut enext, &mut idis, &mut y, npend, &mut b.at(1));
                let xsthr = enext;
                for ik in 1..=nk {
                    c.tab1io(nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    let izap = nint(c.c1h);
                    let law = c.l2h;
                    let mut ll = 1 + nw;
                    while nb != 0 {
                        c.moreio(nendf, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                        ll += nw;
                    }
                    let nn = nint(scr[6]);
                    let mut jj = 0;
                    for ii in 1..=nn {
                        if jj == 0 && scr[8 + 2 * ii] > zero {
                            jj = ii;
                        }
                    }
                    if jj > 1 {
                        jj -= 1;
                    }
                    if self.nprod + 6 > MAXPR {
                        c.error("first", "too many production items", " ");
                    }
                    let ep = scr[7 + 2 * jj];
                    let mut ip = 0;
                    if izap == 1 && izai != 1 {
                        let mut e201 = ep;
                        if xsthr > e201 {
                            e201 = xsthr;
                        }
                        if e201 < self.t201 {
                            self.t201 = e201;
                        }
                        ip = 1;
                    } else if izap == 1001 && izai != 1001 {
                        let mut e203 = ep;
                        if xsthr > e203 {
                            e203 = xsthr;
                        }
                        if e203 < self.t203 {
                            self.t203 = e203;
                        }
                        ip = 1001;
                    } else if izap == 1002 && izai != 1002 {
                        let mut e204 = ep;
                        if xsthr > e204 {
                            e204 = xsthr;
                        }
                        if e204 < self.t204 {
                            self.t204 = e204;
                        }
                        ip = 1002;
                    } else if izap == 1003 && izai != 1003 {
                        let mut e205 = ep;
                        if xsthr > e205 {
                            e205 = xsthr;
                        }
                        if e205 < self.t205 {
                            self.t205 = e205;
                        }
                        ip = 1003;
                    } else if izap == 2003 && izai != 2003 {
                        let mut e206 = ep;
                        if xsthr > e206 {
                            e206 = xsthr;
                        }
                        if e206 < self.t206 {
                            self.t206 = e206;
                        }
                        ip = 2003;
                    } else if izap == 2004 && izai != 2004 {
                        let mut e207 = ep;
                        if xsthr > e207 {
                            e207 = xsthr;
                        }
                        if e207 < self.t207 {
                            self.t207 = e207;
                        }
                        ip = 2004;
                    }
                    if ip != 0 {
                        self.nprod += 1;
                        let n = self.nprod;
                        self.mprod[n] = c.mth;
                        self.iprod[n] = ip;
                        self.kprod[n] = 6;
                        self.lprod[n] = ik;
                    }
                    c.skip6(nendf, 0, 0, &mut scr.at(1), law);
                }
                c.tosend(nendf, 0, 0, &mut scr.at(1));
            }

            //--sort the production list and remove duplicates
            let nprod = self.nprod;
            if nprod > 0 {
                for i in 1..=nprod - 1 {
                    for j in i..=nprod {
                        let isort1 = 100000 * self.mprod[i] + 10 * self.iprod[i] + self.lprod[i];
                        let isort2 = 100000 * self.mprod[j] + 10 * self.iprod[j] + self.lprod[j];
                        if isort1 > isort2 {
                            let s1 = self.iprod[j];
                            let s2 = self.mprod[j];
                            let s3 = self.kprod[j];
                            let s4 = self.lprod[j];
                            self.iprod[j] = self.iprod[i];
                            self.mprod[j] = self.mprod[i];
                            self.kprod[j] = self.kprod[i];
                            self.lprod[j] = self.lprod[i];
                            self.iprod[i] = s1;
                            self.mprod[i] = s2;
                            self.kprod[i] = s3;
                            self.lprod[i] = s4;
                        }
                    }
                }
                if self.nprod != nprod3 && self.nprod > 1 {
                    let mut nprodt = 2;
                    while nprodt <= self.nprod {
                        if self.mprod[nprodt] == self.mprod[nprodt - 1]
                            && self.iprod[nprodt] == self.iprod[nprodt - 1]
                            && self.kprod[nprodt] != self.kprod[nprodt - 1]
                        {
                            self.nprod -= 1;
                            if nprodt <= self.nprod {
                                nprodt -= 1;
                                for n in nprodt..=self.nprod {
                                    self.iprod[n] = self.iprod[n + 1];
                                    self.mprod[n] = self.mprod[n + 1];
                                    self.kprod[n] = self.kprod[n + 1];
                                    self.lprod[n] = self.lprod[n + 1];
                                }
                            }
                        }
                        nprodt += 1;
                    }
                }
            }
        }
    }

    /// `tabize`: write a nubar section (mf1, mt452, 455 or 456) in the
    /// form that `acelod` wants (linear-linear).
    fn tabize(
        &mut self,
        c: &mut Ctx,
        fc: &mut Fc,
        mti: i32,
        ln: i32,
        nin: i32,
        nout: i32,
        itape: i32,
        err: f64,
        b: &mut RV,
    ) {
        const NBUF: i32 = 1000;
        const NDIM: i32 = 100;
        const MAXSCR: usize = 2000;
        let xmax = 2.0e7f64;
        let errlim = 1.0e-5f64;
        let mut scr = RV::new(MAXSCR + SLACK);
        self.nxc += 1;
        let nxc = self.nxc;
        self.mfs[nxc] = 1;
        self.mts[nxc] = mti;
        self.ncs[nxc] = 0;
        let mut nb = 0i32;
        let mut nw = 6i32;

        //--polynomial representation
        if ln == 1 {
            c.contio(0, nout, 0, &mut b.at(1), &mut nb, &mut nw);
            c.listio(nin, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
            self.ncs[nxc] += 1 + nint((scr[5] + 5.0) / 6.0);
            if mti == 455 {
                while nb != 0 {
                    c.moreio(nin, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                }
                c.listio(nin, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                self.ncs[nxc] += 1 + nint((scr[5] + 5.0) / 6.0);
            }
            c.tosend(nin, nout, 0, &mut scr.at(1));
            return;
        }

        //--tabulated representation
        b[4] = 2.0;
        self.ncs[nxc] += 1;
        c.contio(0, nout, 0, &mut b.at(1), &mut nb, &mut nw);
        if mti == 455 {
            c.listio(nin, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
            self.ncs[nxc] += 1 + nint((scr[5] + 5.0) / 6.0);
            while nb != 0 {
                c.moreio(nin, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
            }
        }
        c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        fc.nr = nint(scr[5]);
        let nr = fc.nr;
        let mut i = 0;
        let mut nonlin = 0;
        let mut int;
        while i < nr && nonlin == 0 {
            i += 1;
            int = nint(scr[6 + 2 * i]);
            if int > 2 {
                nonlin = 1;
            }
        }

        //--linear: copy it
        if nonlin == 0 {
            c.tab1io(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
            self.ncs[nxc] += 1 + nint((scr[5] + 2.0) / 3.0) + nint((scr[6] + 2.0) / 3.0);
            if mti == 456 {
                self.ipnu = nint(scr[6]);
            }
            while nb != 0 {
                c.moreio(nin, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
            }
            c.contio(nin, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
            return;
        }

        //--nonlinear: linearize it
        c.openz(-itape, 1);
        let nwscr = c.npage + 50;
        let mut scr2 = RV::new(nwscr as usize + SLACK);
        let mut buf = vec![0.0f64; NBUF as usize];
        let mut x = RV::new(NDIM as usize);
        let mut y = RV::new(NDIM as usize);
        let mut ia = 1 + 6 + 2 * nr;
        let mut ir = 1;
        let mut in_ = 1;
        let mut nbt = nint(scr[5 + 2 * ir]);
        int = nint(scr[6 + 2 * ir]);
        let mut ibase = 6 + 2 * nr;
        x[2] = scr[ia];
        y[2] = scr[ia + 1];
        scr2[1] = 0.0;
        scr2[2] = 0.0;
        scr2[3] = 0.0;
        scr2[4] = 0.0;
        scr2[5] = 1.0;
        scr2[6] = 0.0;
        scr2[7] = 0.0;
        scr2[8] = 2.0;
        let mut id = 8;
        let mut ne = 0;
        let mut idone = 0;
        let mut nwm = 0i32;
        let (mut yy, mut ym) = (0.0f64, 0.0f64);
        while idone == 0 {
            let mut i = 2;
            ia += 2;
            if ia > nw && nb == 0 {
                idone = 1;
            } else {
                in_ += 1;
                if in_ > nbt {
                    ir += 1;
                    nbt = nint(scr[5 + 2 * ir]);
                    int = nint(scr[6 + 2 * ir]);
                }
                x[1] = scr[ia];
                y[1] = scr[ia + 1];
                if ia >= nw && nb != 0 {
                    c.moreio(nin, 0, 0, &mut scr.at(1 + ibase), &mut nb, &mut nwm);
                    nw = ibase + nwm;
                }
                while i > 1 {
                    let mut dy = 0.0;
                    let mut xm = (x[i] + x[i - 1]) / 2.0;
                    xm = sigfig(xm, 7, 0);
                    if xm > x[i] && xm < x[i - 1] {
                        c.terp1(x[i], y[i], x[i - 1], y[i - 1], xm, &mut yy, int);
                        c.terp1(x[i], y[i], x[i - 1], y[i - 1], xm, &mut ym, 2);
                        dy = (yy - ym).abs();
                    }
                    if i == NDIM {
                        dy = 0.0;
                    }
                    let mut test = err * ym;
                    if test < errlim {
                        test = errlim;
                    }
                    if dy > test {
                        i += 1;
                        x[i] = x[i - 1];
                        y[i] = y[i - 1];
                        x[i - 1] = xm;
                        y[i - 1] = ym;
                    } else {
                        ne += 1;
                        b[1] = x[i];
                        b[2] = y[i];
                        c.loada(ne, &b.0[..2], 2, itape, &mut buf, NBUF);
                        i -= 1;
                    }
                }
                if x[1] == xmax {
                    idone = 1;
                }
                x[2] = x[1];
                y[2] = y[1];
            }
        }
        ne += 1;
        let nen = -ne;
        b[1] = x[1];
        b[2] = y[1];
        c.loada(nen, &b.0[..2], 2, itape, &mut buf, NBUF);

        //--write the linearized table
        scr2[6] = ne as f64;
        scr2[7] = ne as f64;
        if mti == 456 {
            self.ipnu = ne;
        }
        for i in 1..=ne {
            c.finda(i, &mut b.0[..2], 2, itape, &mut buf, NBUF);
            id += 1;
            scr2[id] = b[1];
            id += 1;
            scr2[id] = b[2];
            if id >= c.npage || i == ne {
                if ibase != 0 {
                    c.tab1io(0, nout, 0, &mut scr2.at(1), &mut nb, &mut id);
                    id = 0;
                    ibase = 0;
                } else {
                    c.moreio(0, nout, 0, &mut scr2.at(1), &mut nb, &mut id);
                    id = 0;
                }
            }
        }
        c.contio(nin, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
        c.closz(-itape);
    }
}

/// `aordr`: sort an energy list into ascending order and remove the
/// duplicates (they are moved to the end as 1e10).
fn aordr(n: &mut i32, e: &mut RV) {
    let emax = 1.0e10f64;
    let eps = 1.0e-10f64;
    if *n < 2 {
        return;
    }
    let nm1 = *n - 1;
    let mut k = 0;
    for i in 1..=nm1 {
        let i1 = i + 1;
        for j in i1..=*n {
            if e[j] <= (1.0 + eps) * e[i] {
                if e[j] < (1.0 - eps) * e[i] {
                    let save = e[i];
                    e[i] = e[j];
                    e[j] = save;
                } else if e[j] < emax {
                    e[j] = emax;
                    k += 1;
                }
            }
        }
    }
    *n -= k;
}

impl Fe {
    /// `convr`: copy the photon production files (mf12 to mf16) to the
    /// scratch tape `nout`, with the yields of the multiplicity sections
    /// summed, the transition-probability (lo=2) sections changed to
    /// multiplicities, and the mf6 photons changed to mf16.
    fn convr(
        &mut self,
        c: &mut Ctx,
        fc: &mut Fc,
        nin: i32,
        npend: i32,
        nout: &mut i32,
        nscr: i32,
        nedis: &mut i32,
        nethr: &mut i32,
        matd: &mut i32,
    ) {
        const NQMX: usize = 450;
        const NWTOT: i32 = 5000;
        const NYOLD: usize = 1000;
        let etop = 1.0e10f64;
        let zero = 0.0f64;
        let (mut nb, mut nw) = (0i32, 0i32);
        let mut nbt = 0i32;

        *nout = nout.abs();
        if nin < 0 {
            *nout = -*nout;
        }
        let nout = *nout;
        c.openz(nout, 1);
        let mut mt0 = 0;
        let mut mt0old = 0;
        let imax: i32 = 50;
        let imaxsq = imax * imax;
        let lmax = imax * (imax - 1) / 2;
        self.nned = 50;
        self.disc = RV::new(self.nned as usize + SLACK);
        let mut ee = RV::new(imax as usize);
        let mut eg = RV::new(lmax as usize);
        let mut es = RV::new(lmax as usize);
        let mut yy = RV::new(lmax as usize);
        let mut aa = RV::new(imaxsq as usize);
        let mut rr = RV::new(imaxsq as usize);
        let nwscr = c.npage + 50;
        let mut scr = RV::new(nwscr as usize + SLACK);
        let mut yold = RV::new(NYOLD + SLACK);
        let mut tot = RV::new(NWTOT as usize + SLACK);
        let mut ngam = IV::new(300 + 10);
        let mut mtth = IV::new(NQMX);
        let mut eeth = RV::new(NQMX);
        self.n16 = 0;
        self.nf16s = 0;
        let mut kscr = self.inew;
        if nin < 0 {
            kscr = -kscr;
        }
        let mut kt = 0;
        let mf12 = self.mf1x[1];

        //--write a blank tape id
        c.math = 1;
        c.mfh = 0;
        c.mth = 0;
        let mut gamid = RV::new(17 + SLACK);
        crate::farr::pack_text(&[b' '; 68], &mut gamid.0[..17]);
        nw = 17;
        c.tpidio(0, nout, 0, &mut gamid.at(1), &mut nb, &mut nw);

        //--initialize
        let mut l2flg = 0;
        ee[1] = 0.0;
        for i in 1..=imax {
            for j in 1..=imax {
                rr[(j - 1) * imax + i] = 0.0;
                if i == j {
                    rr[(j - 1) * imax + i] = 1.0;
                }
                aa[(j - 1) * imax + i] = 0.0;
            }
        }
        c.nsh = 0;
        c.nsc = 0;
        let mut nnth = 0i32;
        let mut mf = 12;
        let (mut e, mut e1, mut y, mut enext, mut enxt, mut x) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let (mut idis, mut jdis) = (0i32, 0i32);
        let (mut nk, mut mfd, mut mtd, mut np, mut l, mut ik) = (0i32, 0i32, 0i32, 0i32, 0i32, 0i32);
        let mut lbl = if self.mf1x[1] == 0 && self.mf1x[2] == 0 { 515 } else { 100 };
        loop {
            match lbl {
                100 => {
                    //--find the thresholds of the reactions in mf3
                    c.findf(*matd, 3, 0, npend);
                    nnth = 0;
                    loop {
                        c.contio(npend, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        if c.mfh == 0 {
                            c.skiprz(npend, -2);
                            break;
                        }
                        e = 0.0;
                        c.gety1(e, &mut enxt, &mut jdis, &mut x, npend, &mut scr.at(1));
                        nnth += 1;
                        eeth[nnth] = enxt;
                        mtth[nnth] = c.mth;
                        c.tosend(npend, 0, 0, &mut scr.at(1));
                    }
                    lbl = if mf12 == 0 { 92 } else { 102 };
                }
                102 => {
                    //--check for missing discrete-level photon sections
                    c.findf(*matd, 12, 0, nin);
                    let mut mtnow = -1;
                    let maths = *matd;
                    loop {
                        c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        if c.mfh == 0 || c.math == 0 || c.math == -1 {
                            break;
                        }
                        let mth = c.mth;
                        let v6 = c.iverf >= 6;
                        let v5 = c.iverf <= 5;
                        if mth == 51
                            || (v6 && (mth == 601 || mth == 651 || mth == 701 || mth == 751 || mth == 801 || mth == 876))
                            || (v5 && (mth == 701 || mth == 721 || mth == 741 || mth == 761 || mth == 781))
                        {
                            mtnow = mth;
                        } else if (mth > 51 && mth < 91)
                            || (v6 && mth > 601 && mth < 648)
                            || (v6 && mth > 651 && mth < 698)
                            || (v6 && mth > 701 && mth < 748)
                            || (v6 && mth > 751 && mth < 798)
                            || (v6 && mth > 801 && mth < 848)
                            || (v6 && mth > 876 && mth < 890)
                            || (v5 && mth > 701 && mth < 718)
                            || (v5 && mth > 721 && mth < 738)
                            || (v5 && mth > 741 && mth < 758)
                            || (v5 && mth > 761 && mth < 778)
                            || (v5 && mth > 781 && mth < 798)
                        {
                            if mtnow + 1 != mth {
                                let strng = format!(" mf12, mt{} may be missing", ffmt::i(mth - 1, 2));
                                c.mess("convr", &strng, "discrete photon data may be incomplete");
                            }
                            mtnow = mth;
                        }
                        c.tosend(nin, 0, 0, &mut scr.at(1));
                    }
                    c.repoz(nin);
                    *matd = maths;
                    lbl = 92;
                }
                92 => {
                    mf = 12;
                    if mf12 == 0 {
                        mf = 13;
                    }
                    c.findf(*matd, mf, 0, nin);
                    lbl = 110;
                }
                110 => {
                    c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    if c.mfh == 0 && c.math != 0 {
                        lbl = 190;
                    } else if c.mfh == 13 {
                        lbl = 125;
                    } else if (c.mfh == 12 && c.mth == 460) || (c.mfh == 14 && c.mth == 460) {
                        c.tosend(nin, 0, 0, &mut scr.at(1));
                        lbl = 110;
                    } else if c.mfh == 12 {
                        lbl = if c.l1h == 2 { 200 } else { 125 };
                    } else if c.mfh == 14 && l2flg == 1 {
                        lbl = 500;
                    } else if c.mfh > 15 {
                        lbl = 515;
                    } else {
                        c.contio(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                        if c.math == 0 || c.mfh > 15 {
                            lbl = 515;
                        } else {
                            c.tofend(nin, nout, nscr, &mut scr.at(1));
                            lbl = 110;
                        }
                    }
                }
                125 => {
                    //--multiplicities
                    c.contio(0, nout, nscr, &mut scr.at(1), &mut nb, &mut nw);
                    nk = c.n1h;
                    mfd = c.mfh;
                    mtd = c.mth;
                    if nk == 1 {
                        lbl = 180;
                        continue;
                    }
                    kt += 1;
                    if kt == 1 {
                        c.openz(kscr, 1);
                    }
                    ik = 0;
                    c.repoz(kscr);
                    c.nsc = 0;
                    c.tab1io(nin, 0, kscr, &mut scr.at(1), &mut nb, &mut nw);
                    np = c.n2h;
                    fc.nr = c.n1h;
                    let nr = fc.nr;
                    let nwt = 6 + 2 * nr + 2 * np;
                    if nwt > NWTOT {
                        c.error("convr", "storage exceeded for photon data", " ");
                    }
                    c.tosend(nin, 0, kscr, &mut scr.at(1));
                    c.repoz(kscr);
                    let mut jtot = 1;
                    c.tab1io(kscr, 0, 0, &mut tot.at(jtot), &mut nb, &mut nw);
                    while nb != 0 {
                        jtot += nw;
                        c.moreio(kscr, 0, 0, &mut tot.at(jtot), &mut nb, &mut nw);
                        if jtot > NWTOT {
                            c.error("convr", "exceeded tot array", " ");
                        }
                    }
                    l = 6 + 2 * nr;
                    for i in 1..=np {
                        if i == 1 && c.mfh == 13 {
                            self.ethr[1 + *nethr] = tot[l + 2 * i - 1];
                            *nethr += 1;
                        } else if i != 1 && tot[l + 2 * i - 1] == tot[l + 2 * i - 3] {
                            *nedis += 1;
                            if *nedis > self.nned {
                                c.error("convr", "storage exceeded for edis", " ");
                            }
                            self.disc[*nedis] = tot[l + 2 * i - 3];
                            tot[l + 2 * i - 3] = sigfig(tot[l + 2 * i - 3], 7, -1);
                            tot[l + 2 * i - 1] = sigfig(tot[l + 2 * i - 1], 7, 1);
                        }
                        yold[i] = tot[l + 2 * i];
                        tot[l + 2 * i] = 0.0;
                    }
                    while ik < nk {
                        e = 0.0;
                        c.gety1(e, &mut e1, &mut idis, &mut y, kscr, &mut scr.at(1));
                        enext = e1;
                        let test = etop - etop / 100.0;
                        for i in 1..=np {
                            e = tot[l + 2 * i - 1];
                            if e >= e1 && enext <= test {
                                c.gety1(e, &mut enext, &mut idis, &mut y, kscr, &mut scr.at(1));
                                tot[l + 2 * i] += y;
                            }
                        }
                        ik += 1;
                    }
                    c.mfh = mfd;
                    c.mth = mtd;
                    let mut jtot = 1;
                    c.tab1io(0, nout, nscr, &mut tot.at(jtot), &mut nb, &mut nw);
                    while nb != 0 {
                        jtot += nw;
                        c.moreio(0, nout, nscr, &mut tot.at(jtot), &mut nb, &mut nw);
                    }
                    c.repoz(kscr);
                    c.tab1io(kscr, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    while nb != 0 {
                        c.moreio(kscr, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    }
                    c.tab1io(kscr, nout, nscr, &mut scr.at(1), &mut nb, &mut nw);
                    c.tosend(kscr, nout, nscr, &mut scr.at(1));
                    let mut kprnt = 0;
                    for i in 1..=np {
                        if yold[i] != zero {
                            let diff = ((tot[l + 2 * i] - yold[i]).abs() / yold[i]) * 100.0;
                            let mut test = 1.0f64;
                            test /= 10.0;
                            if diff > test {
                                kprnt += 1;
                                if kprnt == 1 {
                                    so(c, "\n");
                                }
                                so(
                                    c,
                                    &format!(
                                        " ({}/{}) at energy{}, endf yield={}, correct yield={}, p.c. diff={}",
                                        ffmt::i(mfd, 2),
                                        ffmt::i(mtd, 3),
                                        e1p(tot[l + 2 * i - 1], 13, 5),
                                        e1p(yold[i], 13, 5),
                                        e1p(tot[l + 2 * i], 13, 5),
                                        e1p(diff, 13, 5)
                                    ),
                                );
                            }
                        }
                    }
                    lbl = 110;
                }
                180 => {
                    let mut jtot = 1;
                    c.tab1io(nin, nout, nscr, &mut tot.at(jtot), &mut nb, &mut nw);
                    np = c.n2h;
                    fc.nr = c.n1h;
                    let nwt = 6 + 2 * fc.nr + 2 * np;
                    if nwt > NWTOT {
                        c.error("convr", "storage exceeded for photon data", " ");
                    }
                    while nb != 0 {
                        jtot += nw;
                        c.moreio(nin, nout, nscr, &mut tot.at(jtot), &mut nb, &mut nw);
                    }
                    fc.nr = c.n1h;
                    let nr = fc.nr;
                    if mf == 13 {
                        self.ethr[1 + *nethr] = tot[7 + 2 * nr];
                        *nethr += 1;
                    }
                    l = 6 + 2 * nr;
                    for i in 1..=np {
                        if i != 1 && tot[l + 2 * i - 1] == tot[l + 2 * i - 3] {
                            *nedis += 1;
                            if *nedis > self.nned {
                                c.error("convr", "storage exceeded for edis", " ");
                            }
                            self.disc[*nedis] = tot[l + 2 * i - 3];
                        }
                    }
                    c.tosend(nin, nout, nscr, &mut scr.at(1));
                    lbl = 110;
                }
                190 => {
                    c.contio(0, nout, nscr, &mut scr.at(1), &mut nb, &mut nw);
                    lbl = 110;
                }
                200 => {
                    //--transition probabilities
                    self.za = scr[1];
                    self.awr = scr[2];
                    let awr = self.awr;
                    let lg = c.l2h;
                    l2flg = 1;
                    c.listio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    let mth = c.mth;
                    if (51..=90).contains(&mth) && mt0 != 49 {
                        mt0 = 49;
                    }
                    if c.iverf >= 6 {
                        if (601..=649).contains(&mth) && mt0 != 599 {
                            mt0 = 599;
                        }
                        if (651..=699).contains(&mth) && mt0 != 649 {
                            mt0 = 649;
                        }
                        if (701..=749).contains(&mth) && mt0 != 699 {
                            mt0 = 699;
                        }
                        if (751..=799).contains(&mth) && mt0 != 749 {
                            mt0 = 749;
                        }
                        if (801..=849).contains(&mth) && mt0 != 799 {
                            mt0 = 799;
                        }
                        if (876..=891).contains(&mth) && mt0 != 874 {
                            mt0 = 874;
                        }
                    } else if c.iverf <= 5 {
                        if (701..=719).contains(&mth) && mt0 != 699 {
                            mt0 = 699;
                        }
                        if (721..=739).contains(&mth) && mt0 != 719 {
                            mt0 = 719;
                        }
                        if (741..=759).contains(&mth) && mt0 != 739 {
                            mt0 = 739;
                        }
                        if (761..=779).contains(&mth) && mt0 != 759 {
                            mt0 = 759;
                        }
                        if (781..=799).contains(&mth) && mt0 != 779 {
                            mt0 = 779;
                        }
                    }
                    if mt0 != mt0old {
                        for v in ee.0.iter_mut() {
                            *v = 0.0;
                        }
                        mt0old = mt0;
                        let m1 = mt0 + 2;
                        let mut m2 = 0;
                        if mt0 == 49 {
                            m2 = 91;
                        } else if c.iverf >= 6 && mt0 != 874 {
                            m2 = m1 + 48;
                        } else if c.iverf >= 6 && mt0 == 874 {
                            m2 = m1 + 15;
                        } else if c.iverf <= 5 {
                            m2 = m1 + 17;
                        }
                        let mut nn = 1;
                        let mut mttst = -1;
                        while mttst < m2 && nn <= nnth {
                            mttst = mtth[nn];
                            if mttst >= m1 && mttst <= m2 {
                                ee[mttst - mt0] = eeth[nn] * awr / (awr + 1.0);
                            }
                            nn += 1;
                        }
                    }
                    let j = mth - mt0;
                    ee[j] = scr[1];
                    let n = nint(scr[6]);
                    let jm1 = j - 1;
                    for kk in 1..=jm1 {
                        let k = jm1 - kk + 1;
                        let mut idone = 0;
                        let mut ii = 0;
                        let mut i = 0;
                        while ii < n && idone == 0 {
                            ii += 1;
                            i = ii;
                            let ei = scr[6 + (lg + 1) * i - lg];
                            if ei == zero && ee[k] == zero {
                                idone = 1;
                            }
                            if ei != zero {
                                if (ei - ee[k]).abs() / ei < 0.0001f32 as f64 {
                                    idone = 1;
                                }
                            }
                        }
                        if idone == 0 {
                            aa[(k - 1) * imax + j] = 0.0;
                            rr[(k - 1) * imax + j] = 0.0;
                        } else {
                            let p = scr[7 + (lg + 1) * i - lg];
                            let mut g = 1.0;
                            if lg == 2 {
                                g = scr[6 + (lg + 1) * i];
                            }
                            aa[(k - 1) * imax + j] = p * g;
                            rr[(k - 1) * imax + j] = p;
                        }
                        if k != jm1 {
                            let kp1 = k + 1;
                            for ii in kp1..=jm1 {
                                rr[(k - 1) * imax + j] += rr[(ii - 1) * imax + j] * aa[(k - 1) * imax + ii];
                            }
                        }
                    }
                    l = 0;
                    let mut ysum = 0.0;
                    for i in 2..=j {
                        let ja = j + 2 - i;
                        let eja = ee[ja];
                        for ii in 1..=jm1 {
                            let jb = j - ii;
                            let ejb = ee[jb];
                            let y = aa[(jb - 1) * imax + ja] * rr[(ja - 1) * imax + j];
                            if y != zero {
                                l += 1;
                                if l > lmax {
                                    c.error("convr", "too many lo=2 photons", " ");
                                }
                                eg[l] = eja - ejb;
                                es[l] = eja;
                                yy[l] = y;
                                ysum += yy[l];
                            }
                        }
                    }
                    ee[1] = 0.0;
                    if l > 1 {
                        let lm1 = l - 1;
                        for i in 1..=lm1 {
                            let ip1 = i + 1;
                            for ii in ip1..=l {
                                if eg[i] < eg[ii] {
                                    let s = eg[i];
                                    eg[i] = eg[ii];
                                    eg[ii] = s;
                                    let s = yy[i];
                                    yy[i] = yy[ii];
                                    yy[ii] = s;
                                    let s = es[i];
                                    es[i] = es[ii];
                                    es[ii] = s;
                                }
                            }
                        }
                    }
                    scr[1] = self.za;
                    scr[2] = awr;
                    scr[3] = 1.0;
                    scr[4] = 0.0;
                    scr[5] = l as f64;
                    scr[6] = 0.0;
                    let mut mtl = 49;
                    if c.iverf <= 5 && mth >= 700 {
                        mtl = 649;
                    }
                    if c.iverf >= 6 && mth >= 600 {
                        mtl = 549;
                    }
                    ngam[mth - mtl] = l;
                    c.contio(0, nout, nscr, &mut scr.at(1), &mut nb, &mut nw);
                    let mut elow = 0.0;
                    for i in 1..=nnth {
                        if mtth[i] == mth {
                            elow = eeth[i];
                        }
                    }
                    if l > 1 {
                        scr[1] = 0.0;
                        scr[2] = 0.0;
                        scr[3] = 0.0;
                        scr[5] = 1.0;
                        scr[6] = 2.0;
                        scr[7] = 2.0;
                        scr[8] = 2.0;
                        scr[9] = elow;
                        scr[10] = ysum;
                        scr[11] = self.elim;
                        scr[12] = ysum;
                        nw = 12;
                        c.tab1io(0, nout, nscr, &mut scr.at(1), &mut nb, &mut nw);
                    }
                    for i in 1..=l {
                        scr[1] = eg[i];
                        scr[2] = es[i];
                        scr[3] = 0.0;
                        scr[4] = 2.0;
                        scr[5] = 1.0;
                        scr[6] = 2.0;
                        scr[7] = 2.0;
                        scr[8] = 2.0;
                        scr[9] = elow;
                        scr[10] = yy[i];
                        scr[11] = self.elim;
                        scr[12] = yy[i];
                        nw = 12;
                        c.tab1io(0, nout, nscr, &mut scr.at(1), &mut nb, &mut nw);
                    }
                    c.contio(nin, nout, nscr, &mut scr.at(1), &mut nb, &mut nw);
                    lbl = 110;
                }
                500 => {
                    //--fix the mf14 sections of the lo=2 photons
                    let mth = c.mth;
                    let v5 = c.iverf <= 5;
                    let v6 = c.iverf >= 6;
                    mt0 = 0;
                    if (50..=90).contains(&mth) {
                        mt0 = 50;
                    }
                    if v5 && (700..=717).contains(&mth) {
                        mt0 = 700;
                    }
                    if v5 && (720..=737).contains(&mth) {
                        mt0 = 720;
                    }
                    if v5 && (740..=757).contains(&mth) {
                        mt0 = 740;
                    }
                    if v5 && (760..=777).contains(&mth) {
                        mt0 = 760;
                    }
                    if v5 && (780..=797).contains(&mth) {
                        mt0 = 780;
                    }
                    if v6 && (600..=648).contains(&mth) {
                        mt0 = 600;
                    }
                    if v6 && (650..=698).contains(&mth) {
                        mt0 = 650;
                    }
                    if v6 && (700..=748).contains(&mth) {
                        mt0 = 700;
                    }
                    if v6 && (750..=798).contains(&mth) {
                        mt0 = 750;
                    }
                    if v6 && (800..=848).contains(&mth) {
                        mt0 = 800;
                    }
                    if mt0 != 0 {
                        let mut mtl = 49;
                        if v5 && mth >= 700 {
                            mtl = 649;
                        }
                        if v6 && mth >= 600 {
                            mtl = 549;
                        }
                        scr[3] = 1.0;
                        scr[4] = 0.0;
                        scr[6] = 0.0;
                        scr[5] = ngam[mth - mtl] as f64;
                        c.contio(0, nout, nscr, &mut scr.at(1), &mut nb, &mut nw);
                        c.tosend(nin, 0, 0, &mut scr.at(1));
                        c.asend(nout, nscr);
                    } else {
                        c.contio(0, nout, nscr, &mut scr.at(1), &mut nb, &mut nw);
                        c.tosend(nin, nout, nscr, &mut scr.at(1));
                    }
                    lbl = 110;
                }
                _ => {
                    // 515: photons from mf6 go to mf16
                    break;
                }
            }
        }
        if self.nsix != 0 {
            c.findf(*matd, 6, 0, nin);
            c.mfh = 6;
            while c.mfh != 0 {
                c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                let jp = c.l1h;
                let jpn = jp % 10;
                let jpp = jp - 10 * jpn;
                if c.mfh != 0 && c.mth == 18 && jpp != 0 {
                    c.tosend(nin, 0, 0, &mut scr.at(1));
                } else if c.mfh != 0 {
                    let mut igm = 0;
                    let nk = c.n1h;
                    let mut ik = 0;
                    while ik < nk {
                        c.tab1io(nin, 0, 0, &mut scr.at(7), &mut nb, &mut nw);
                        let zap = c.c1h;
                        let law = c.l2h;
                        let mut egamma = 0.0;
                        if zap == zero && law != 0 {
                            if law == 2 {
                                c.mess("convr", "discrete anisotropic photon", "treated as simple primary photon");
                                egamma = c.c2h;
                            }
                            scr[5] = 1.0;
                            c.mfh = 16;
                            self.n16 += 1;
                            if c.mth >= 600 {
                                self.nf16s += 1;
                            }
                            if c.mth >= 600 {
                                self.mf16s[self.nf16s] = c.mth;
                            }
                            self.ngmt += 1;
                            self.gmt[self.ngmt] = (1000 * c.mfh + c.mth) as f64;
                            igm = 1 + (nw + 5) / 6;
                            c.contio(0, nout, 0, &mut scr.at(1), &mut nbt, &mut nw);
                            c.tab1io(0, nout, 0, &mut scr.at(7), &mut nbt, &mut nw);
                        }
                        while nb != 0 {
                            c.moreio(nin, 0, 0, &mut scr.at(7), &mut nb, &mut nw);
                            if zap == zero && law != 0 {
                                c.mfh = 16;
                                c.moreio(0, nout, 0, &mut scr.at(7), &mut nbt, &mut nw);
                            }
                        }
                        if law == 1 || law == 2 || law == 5 {
                            c.tab2io(nin, 0, 0, &mut scr.at(7), &mut nb, &mut nw);
                            let ne = c.n2h;
                            c.mfh = 16;
                            if zap == zero {
                                c.tab2io(0, nout, 0, &mut scr.at(7), &mut nbt, &mut nw);
                            }
                            if zap == zero {
                                igm += (nw + 5) / 6;
                            }
                            for _ie in 1..=ne {
                                c.listio(nin, 0, 0, &mut scr.at(7), &mut nb, &mut nw);
                                c.mfh = 16;
                                if egamma > 0.0 {
                                    let e = c.c2h;
                                    scr[9] = 1.0;
                                    scr[10] = 0.0;
                                    scr[11] = 2.0;
                                    scr[12] = 1.0;
                                    scr[13] = egamma + self.awr * e / (self.awr + 1.0);
                                    scr[14] = 1.0;
                                }
                                if zap == 0.0 {
                                    c.listio(0, nout, 0, &mut scr.at(7), &mut nbt, &mut nw);
                                }
                                if zap == 0.0 {
                                    igm += (nw + 5) / 6;
                                }
                                while nb != 0 {
                                    c.moreio(nin, 0, 0, &mut scr.at(7), &mut nb, &mut nw);
                                    if zap == zero {
                                        c.mfh = 16;
                                        c.moreio(0, nout, 0, &mut scr.at(7), &mut nbt, &mut nw);
                                    }
                                }
                            }
                        } else if law == 6 {
                            c.contio(nin, 0, 0, &mut scr.at(7), &mut nb, &mut nw);
                        } else if law == 7 {
                            c.tab2io(nin, 0, 0, &mut scr.at(7), &mut nb, &mut nw);
                            let ne = c.n2h;
                            for _ie in 1..=ne {
                                c.tab2io(nin, 0, 0, &mut scr.at(7), &mut nb, &mut nw);
                                let nmu = c.n2h;
                                for _imu in 1..=nmu {
                                    c.tab1io(nin, 0, 0, &mut scr.at(7), &mut nb, &mut nw);
                                    while nb != 0 {
                                        c.moreio(nin, 0, 0, &mut scr.at(7), &mut nb, &mut nw);
                                    }
                                }
                            }
                        }
                        ik += 1;
                    }
                    c.tosend(nin, 0, 0, &mut scr.at(1));
                    if igm != 0 {
                        c.mfh = 16;
                        c.asend(nout, 0);
                    }
                }
            }
            c.contio(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
        }

        c.amend(nout, 0);
        c.atend(nout, 0);
        if *nedis > 1 {
            aordr(nedis, &mut self.disc);
        }
        if *nethr > 1 {
            aordr(nethr, &mut self.ethr);
        }
        let nemax = *nedis;
        if nemax > self.nned {
            c.error("convr", "storage exceeded.", " ");
        }
        if kt > 0 {
            c.closz(kscr);
        }
        if *nedis > 0 {
            let mut s = String::from("\n energy discontinuities found in gamma files");
            for iedis in 1..=*nedis {
                s.push_str(&format!("\n{}{}", " ".repeat(10), e1p(self.disc[iedis], 13, 5)));
            }
            so(c, &s);
        }
        let _ = (mfd, l, e1, enext, y, idis);
    }
}

/// `awt`: the weight function for the thinning (1 flat, 2 1/e).
fn awt(iwtt: i32, e: f64) -> f64 {
    if iwtt <= 1 {
        1.0
    } else {
        let mut test = 1.0f64;
        test /= 10.0;
        let mut a = 0.0;
        if e < test {
            a = 10.0;
        }
        if e >= test {
            a = 1.0 / e;
        }
        a
    }
}

impl Fe {
    /// `unionx`: make the union energy grid, write the cross sections on
    /// it to the scratch tape, and the total (mf3, mt1) to `nout`.
    fn unionx(
        &mut self,
        c: &mut Ctx,
        fc: &mut Fc,
        nendf: i32,
        nin: i32,
        nout: i32,
        matd: i32,
        nedis: i32,
        nethr: i32,
        thin: &[f64; 4],
    ) {
        const MITER: i32 = 9;
        const NBUF: i32 = 1000;
        let fac = 2.0f64;
        let rfact = 0.0025f64;
        let errm = 0.95f64;
        let eps = 1.0e-10f64;
        let etop = 1.0e10f64;
        let elow = 1.0e-5f64;
        let step = 1.2f64;
        let zero = 0.0f64;
        let one = 1.0f64;
        let (mut nb, mut nw) = (0i32, 0i32);
        let mut nin = nin;

        self.inew = self.inew.abs();
        self.nscr = self.nscr.abs();
        let mut e1 = zero;
        let mut e2 = zero;
        if nin < 0 {
            self.nscr = -self.nscr;
        }
        let nscr = self.nscr;
        c.openz(-self.inew, 1);
        c.openz(-self.iold, 1);
        c.openz(nscr, 1);
        c.repoz(nscr);
        let nxcs = self.nxc;
        let nws = 2 * c.npage + 50;
        let mut scr = RV::new(nws as usize + SLACK);
        let nwscr = c.npage + 50;
        let mut scr2 = RV::new(nwscr as usize + SLACK);
        let mut buf = vec![0.0f64; NBUF as usize];
        let mut bufn = vec![0.0f64; NBUF as usize];
        let mut b = RV::new(6 + SLACK);
        let mut cc = [0.0f64; 4];
        let ithopt = nint(thin[3]);
        let mut npts = 0;
        let mut iwtt = 0;
        let mut rsigz = 0.0;
        if ithopt == 2 {
            iwtt = nint(thin[0]);
            npts = nint(thin[1]);
            rsigz = thin[2];
        }
        let mut iskp = 0;
        if ithopt == 1 {
            iskp = nint(thin[2]);
            e1 = thin[0];
            e2 = thin[1];
        }
        let mut j = 0i32;
        cc[1] = 0.0;
        cc[2] = 0.0;
        let ethrr = 0.0f64;
        self.mt103 = 0;
        self.mt104 = 0;
        self.mt105 = 0;
        self.mt106 = 0;
        self.mt107 = 0;
        if c.iverf >= 6 {
            self.mpmin = 600;
            self.mpmax = 649;
            self.mdmin = 650;
            self.mdmax = 699;
            self.mtmin = 700;
            self.mtmax = 749;
            self.m3min = 750;
            self.m3max = 799;
            self.m4min = 800;
            self.m4max = 849;
        } else {
            self.mpmin = 700;
            self.mpmax = 718;
            self.mdmin = 720;
            self.mdmax = 738;
            self.mtmin = 740;
            self.mtmax = 758;
            self.m3min = 760;
            self.m3max = 768;
            self.m4min = 780;
            self.m4max = 798;
        }

        //--check for a compound (mt4) inelastic in mf2/mt153
        let mut mtcomp = 0;
        let izai = fc.izai;
        if izai == 1 {
            c.findf(matd, 2, 151, nin);
            c.mfh = 2;
            while c.mfh == 2 && c.mth != 153 {
                c.tosend(nin, 0, 0, &mut scr.at(1));
                c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            }
            if c.mfh != 0 {
                let mut iinel = c.l1h;
                c.listio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                if iinel as f64 == zero && c.l2h as f64 > zero {
                    iinel = c.l2h % 1000;
                }
                if iinel == 4 {
                    mtcomp = 4;
                }
            }
        }

        //--set up the discontinuities and thresholds
        let mut iedis = 1;
        let mut egl = etop;
        let mut egh = etop;
        let mut egd;
        if iedis <= nedis {
            egd = self.disc[iedis];
            egl = sigfig(egd, 7, -1);
            egh = sigfig(egd, 7, 1);
        }
        let mut jethr = 1;
        let mut eet = 0.0;
        if jethr <= nethr {
            eet = self.ethr[jethr];
        }
        let mut edl = 0.0;
        let mut edh = 0.0;
        let (mut e, mut enext, mut y) = (0.0f64, 0.0f64, 0.0f64);
        let mut idis = 0i32;
        let mut lt = 0;
        let mut lr = 0;
        let mut nc;
        let nen;

        if izai == 1 {
            //--neutrons: the grid is the grid of the pendf total
            c.findf(matd, 3, 1, nin);
            c.contio(nin, 0, 0, &mut b.at(1), &mut nb, &mut nw);
            e = 0.0;
            c.gety1(e, &mut enext, &mut idis, &mut y, nin, &mut scr.at(1));
            let mut test = elow + elow / 1000.0;
            if enext > test {
                enext = elow;
            }
            lt = nint(scr[3]);
            lr = nint(scr[4]);
            let mut el = 0.0;
            let mut rsum = 0.0;
            let mut r;
            let mut rl = 0.0;
            let mut i = 0;
            let mut jt = 1;
            while jt > 0 {
                i += 1;
                e = enext;
                c.gety1(e, &mut enext, &mut idis, &mut y, nin, &mut scr.at(1));
                if e >= (1.0 - eps) * eet {
                    i = iskp;
                    jethr += 1;
                    eet = 0.0;
                    if jethr <= nethr {
                        eet = self.ethr[jethr];
                    }
                }
                if (e - egl).abs() < eps * egl {
                    enext = egh;
                    i = iskp;
                } else if (e - egh).abs() < eps * egh {
                    i = iskp;
                    egl = etop;
                    egh = etop;
                    iedis += 1;
                    if iedis <= nedis {
                        egd = self.disc[iedis];
                        egl = sigfig(egd, 7, -1);
                        egh = sigfig(egd, 7, 1);
                    }
                    if idis != 0 {
                        edl = sigfig(enext, 7, -1);
                        edh = sigfig(enext, 7, 1);
                        enext = edl;
                    }
                } else if (e - edl).abs() < eps * edl {
                    enext = edh;
                    i = iskp;
                } else if (e - edh).abs() < eps * edh {
                    i = iskp;
                    edl = 0.0;
                    edh = 0.0;
                    if idis != 0 {
                        edl = sigfig(enext, 7, -1);
                        edh = sigfig(enext, 7, 1);
                        enext = edl;
                    }
                } else if enext >= (1.0 - eps) * egl {
                    enext = egl;
                }
                cc[0] = e;
                cc[1] = y;
                if ithopt == 2 {
                    r = y * awt(iwtt, e) / (1.0 + y / rsigz);
                    if j > 1 {
                        rsum += (e - el) * (r + rl) / 2.0;
                    }
                    cc[2] = r;
                    rl = r;
                }
                el = e;
                let mut itest = 0;
                if iskp <= 0 || i >= iskp {
                    itest = 1;
                }
                if itest == 0 && ithopt == 1 {
                    if e < (1.0 - eps) * e1 || e > (1.0 + eps) * e2 {
                        itest = 1;
                    }
                }
                if itest == 1 {
                    i = 0;
                    j += 1;
                    jt = j;
                    test = etop - etop / 100.0;
                    if enext > test {
                        jt = -jt;
                    }
                    c.loada(jt, &cc, 4, self.iold, &mut buf, NBUF);
                }
            }
            let ne = j;

            //--thinning by integrals (option 2)
            if ithopt == 2 {
                c.findf(matd, 3, 102, nin);
                c.contio(nin, 0, 0, &mut b.at(1), &mut nb, &mut nw);
                e = 0.0;
                c.gety1(e, &mut enext, &mut idis, &mut y, nin, &mut scr.at(1));
                j = 0;
                let mut csum = 0.0;
                el = elow;
                rl = 0.0;
                jt = 1;
                while jt > 0 {
                    j += 1;
                    c.finda(j, &mut cc, 4, self.iold, &mut buf, NBUF);
                    e = cc[0];
                    c.gety1(e, &mut enext, &mut idis, &mut y, nin, &mut scr.at(1));
                    r = y * awt(iwtt, e) / (1.0 + cc[1] / rsigz);
                    if j > 1 {
                        csum += (e - el) * (r + rl) / 2.0;
                    }
                    cc[3] = r;
                    rl = r;
                    el = e;
                    jt = j;
                    if j == ne {
                        jt = -j;
                    }
                    c.loada(jt, &cc, 4, self.inew, &mut bufn, NBUF);
                }
                std::mem::swap(&mut self.inew, &mut self.iold);
                let mut rmin = rfact * rsum / npts as f64;
                so(c, &format!("\n original grid={} with integrals {}{}", ffmt::i(ne, 6), e1p(rsum, 12, 4), e1p(csum, 12, 4)));

                let mut iter = 1;
                jethr = 1;
                let mut ee = 0.0;
                if jethr <= nethr {
                    ee = self.ethr[jethr];
                }
                iedis = 1;
                egl = etop;
                egh = etop;
                if iedis <= nedis {
                    let eg = self.disc[iedis];
                    egl = sigfig(eg, 7, -1);
                    egh = sigfig(eg, 7, 1);
                }
                let mut jsave = [0i32; 11];
                let mut esave = [0.0f64; 11];
                let mut rsave = [[0.0f64; 11]; 11];
                let mut csave = [[0.0f64; 11]; 11];
                let mut nsave = 1;
                let mut idone = 0;
                while idone == 0 {
                    let mut i = 1;
                    j = 1;
                    nsave = 1;
                    c.finda(i, &mut cc, 4, self.iold, &mut buf, NBUF);
                    c.loada(j, &cc, 4, self.inew, &mut bufn, NBUF);
                    el = cc[0];
                    let mut es = cc[0];
                    rl = cc[2];
                    let mut rs = cc[2];
                    let mut cl = cc[3];
                    let mut cs = cc[3];
                    rsum = 0.0;
                    csum = 0.0;
                    let mut rtot = 0.0;
                    let mut ctot = 0.0;
                    let mut sum = 0.0;
                    let mut cap = 0.0;
                    let mut errr = 0.0;
                    jt = 1;
                    while jt > 0 {
                        i += 1;
                        c.finda(i, &mut cc, 4, self.iold, &mut buf, NBUF);
                        let en = cc[0];
                        let rn = cc[2];
                        let rinc = (rn + rl) * (en - el) / 2.0;
                        rsum += rinc;
                        let rlin = (rn + rs) * (en - es) / 2.0;
                        let cn = cc[3];
                        let cinc = (cn + cl) * (en - el) / 2.0;
                        csum += cinc;
                        let clin = (cn + cs) * (en - es) / 2.0;
                        if i == nsave * ne / 10 {
                            let ns = nsave as usize;
                            let it1 = (iter + 1) as usize;
                            rsave[ns][it1] = sum + rlin;
                            csave[ns][it1] = cap + clin;
                            jsave[ns] = j;
                            if iter == 1 {
                                esave[ns] = cc[0];
                                rsave[ns][1] = rtot + rsum;
                                csave[ns][1] = ctot + csum;
                            }
                            let mut test = 100.0 * (rsave[ns][it1] - rsave[ns][1]) / rsave[ns][1];
                            if test > errr {
                                errr = test;
                            }
                            test = 100.0 * (csave[ns][it1] - csave[ns][1]) / csave[ns][1];
                            if test > errr {
                                errr = test;
                            }
                            nsave += 1;
                        }
                        let mut ilast = 0;
                        let mut inext = 1;
                        if (ee - egl).abs() >= eps * egl {
                            if (ee - egh).abs() < eps * egh {
                                iedis = jethr + 1;
                                egl = etop;
                                egh = etop;
                                if iedis <= nedis {
                                    let eg = self.disc[iedis];
                                    egl = sigfig(eg, 7, -1);
                                    egh = sigfig(eg, 7, 1);
                                }
                            } else if ee != zero && en >= (1.0 - eps) * ee {
                                jethr += 1;
                                ee = 0.0;
                                if jethr <= nethr {
                                    ee = self.ethr[jethr];
                                }
                            } else if rsum >= rmin || rlin >= rmin {
                                ilast = 1;
                            } else if (rsum - rlin).abs() >= rlin / 10.0 || (csum - clin).abs() >= clin / 10.0 {
                                ilast = 1;
                            } else if i < ne && en < es + es / 20.0 {
                                cl = cn;
                                rl = rn;
                                el = en;
                                inext = 0;
                            }
                        }
                        if ilast == 1 {
                            if (el - es).abs() >= eps * es {
                                sum += (rl + rs) * (el - es) / 2.0;
                                rtot += rsum - rinc;
                                rsum = rinc;
                                cap += (cl + cs) * (el - es) / 2.0;
                                ctot += csum - cinc;
                                csum = cinc;
                                cc[0] = el;
                                cc[2] = rl;
                                cc[3] = cl;
                            } else {
                                sum += rlin;
                                rtot += rsum;
                                rsum = 0.0;
                                cap += clin;
                                ctot += csum;
                                csum = 0.0;
                                cc[0] = en;
                                cc[2] = rn;
                                cc[3] = cn;
                            }
                        }
                        if inext == 1 {
                            sum += rlin;
                            rtot += rsum;
                            rsum = 0.0;
                            cap += clin;
                            ctot += csum;
                            csum = 0.0;
                            cc[0] = en;
                            cc[2] = rn;
                            cc[3] = cn;
                        }
                        if ilast == 1 || inext == 1 {
                            j += 1;
                            jt = j;
                            if i == ne {
                                jt = -j;
                            }
                            c.loada(jt, &cc, 4, self.inew, &mut bufn, NBUF);
                            es = cc[0];
                            rs = cc[2];
                            cs = cc[3];
                            cl = cn;
                            rl = rn;
                            el = en;
                        }
                    }
                    so(c, &format!("\n new grid={} with integrals {}{}", ffmt::i(j, 6), e1p(sum, 12, 4), e1p(cap, 12, 4)));
                    if iter == 1 && j < 3 * npts / 4 {
                        rmin /= fac.powi(6);
                    }
                    if iter == 1 && j < 3 * npts / 4 {
                        j = npts + 1;
                    }
                    if j <= npts || j == ne || iter == MITER || errr > errm {
                        idone = 1;
                    } else {
                        jethr = 1;
                        ee = 0.0;
                        if jethr <= nethr {
                            ee = self.ethr[jethr];
                        }
                        rmin *= fac;
                        iter += 1;
                    }
                }
                std::mem::swap(&mut self.iold, &mut self.inew);
                e = cc[0];

                //--print the integral checks
                let limit = (iter + 1) as usize;
                nsave -= 1;
                let ns = nsave as usize;
                for i in 2..=ns {
                    let ii = ns - i + 2;
                    jsave[ii] -= jsave[ii - 1];
                    for k in 1..=limit {
                        rsave[ii][k] -= rsave[ii - 1][k];
                        csave[ii][k] -= csave[ii - 1][k];
                    }
                }
                let line = |v0: f64, v: &[f64]| {
                    let mut s = format!(" {}", e1p(v0, 12, 4));
                    for (k, x) in v.iter().enumerate() {
                        if k == 0 {
                            s.push_str(&e1p(*x, 12, 4));
                        } else {
                            s.push_str(&ffmt::f(*x, 6, 1));
                        }
                    }
                    s
                };
                let mut s = String::from("\n total");
                for i in 1..=ns {
                    for k in 2..=limit {
                        if rsave[i][1] != zero {
                            rsave[i][k] = 100.0 * (rsave[i][k] - rsave[i][1]) / rsave[i][1];
                        }
                    }
                    s.push('\n');
                    s.push_str(&line(esave[i], &rsave[i][1..=limit]));
                }
                so(c, &s);
                let mut s = String::from("\n capture");
                for i in 1..=ns {
                    for k in 2..=limit {
                        if csave[i][1] != zero {
                            csave[i][k] = 100.0 * (csave[i][k] - csave[i][1]) / csave[i][1];
                        }
                    }
                    s.push('\n');
                    s.push_str(&line(esave[i], &csave[i][1..=limit]));
                }
                so(c, &s);
                let mut s = String::from("\n");
                for (k, v) in jsave[1..=ns].iter().enumerate() {
                    if k > 0 && k % 10 == 0 {
                        s.push('\n');
                    }
                    if k % 10 == 0 {
                        s.push(' ');
                    }
                    s.push_str(&ffmt::i(*v, 6));
                }
                so(c, &s);
            }
            nc = 4;
            nen = j;
            self.elast = e;
            c.findf(matd, 3, 2, nin);
        } else {
            //--charged particles: the union of the grids of all reactions
            c.findf(matd, 3, 0, nin);
            lt = 0;
            lr = 0;
            let mut nold = 0;
            c.mfh = 3;
            let mut k;
            let mut eg;
            let mut er;
            while c.mfh != 0 {
                if c.mth == 2 {
                    c.contio(nin, 0, 0, &mut b.at(1), &mut nb, &mut nw);
                } else {
                    c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                }
                if c.mfh != 0 {
                    k = 0;
                    j = 0;
                    if nold > 0 {
                        k += 1;
                        c.finda(k, &mut cc, 2, self.iold, &mut bufn, NBUF);
                        eg = cc[0];
                    } else {
                        eg = etop;
                    }
                    er = 0.0;
                    c.gety1(er, &mut enext, &mut idis, &mut y, nin, &mut scr.at(1));
                    er = enext;
                    let mut jt = 1;
                    while jt > 0 {
                        if er > eg {
                            j += 1;
                            jt = j;
                            let test = etop - etop / 100.0;
                            if enext > test && k == nold {
                                jt = -jt;
                            }
                            cc[0] = eg;
                            cc[1] = 0.0;
                            c.loada(jt, &cc, 2, self.inew, &mut buf, NBUF);
                            if k < nold {
                                k += 1;
                                c.finda(k, &mut cc, 2, self.iold, &mut bufn, NBUF);
                                eg = cc[0];
                            } else {
                                eg = etop;
                            }
                        } else {
                            c.gety1(er, &mut enext, &mut idis, &mut y, nin, &mut scr.at(1));
                            j += 1;
                            jt = j;
                            let test = etop - etop / 100.0;
                            if enext > test && k == nold {
                                jt = -jt;
                            }
                            cc[0] = er;
                            cc[1] = 0.0;
                            c.loada(jt, &cc, 2, self.inew, &mut buf, NBUF);
                            if er == eg && k < nold {
                                k += 1;
                                c.finda(k, &mut cc, 2, self.iold, &mut bufn, NBUF);
                                eg = cc[0];
                            }
                            er = enext;
                        }
                    }
                    c.tosend(nin, 0, 0, &mut scr.at(1));
                    std::mem::swap(&mut self.iold, &mut self.inew);
                    nold = j;
                }
            }

            //--add the energies of the mf6/mt2 distributions
            let nins = nin;
            nin = nendf;
            c.findf(matd, 6, 2, nin);
            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            let mut ll = 1 + nw;
            while nb != 0 {
                c.moreio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                ll += nw;
            }
            c.tab2io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            let nee = nint(scr[6]);
            j = 0;
            k = 1;
            c.finda(k, &mut cc, 2, self.iold, &mut bufn, NBUF);
            eg = cc[0];
            for iee in 1..=nee {
                c.listio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                let mut ll = 1 + nb;
                while nb != 0 {
                    c.moreio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                    ll += nw;
                }
                let ee = scr[2];
                while eg < ee {
                    j += 1;
                    c.loada(j, &cc, 2, self.inew, &mut buf, NBUF);
                    k += 1;
                    c.finda(k, &mut cc, 2, self.iold, &mut bufn, NBUF);
                    eg = cc[0];
                }
                j += 1;
                let mut jt = j;
                if iee == nee {
                    jt = -jt;
                }
                cc[0] = ee;
                cc[1] = 0.0;
                c.loada(jt, &cc, 2, self.inew, &mut buf, NBUF);
                if eg == ee && jt > 0 {
                    k += 1;
                    c.finda(k, &mut cc, 2, self.iold, &mut bufn, NBUF);
                    eg = cc[0];
                }
            }
            std::mem::swap(&mut self.iold, &mut self.inew);
            nold = j;

            //--fill in the grid with steps of 1.2
            j = 0;
            k = 1;
            c.finda(k, &mut cc, 2, self.iold, &mut bufn, NBUF);
            eg = cc[0];
            while k < nold {
                k += 1;
                c.finda(k, &mut cc, 2, self.iold, &mut bufn, NBUF);
                if k < nold {
                    er = cc[0];
                    let mut egrid = 0.0;
                    while egrid < er {
                        j += 1;
                        cc[0] = eg;
                        cc[1] = 0.0;
                        c.loada(j, &cc, 2, self.inew, &mut buf, NBUF);
                        egrid = sigfig(step * eg, 2, 0);
                        if egrid < er {
                            eg = egrid;
                        }
                    }
                    eg = er;
                }
            }
            j += 1;
            let jt = -j;
            c.loada(jt, &cc, 2, self.inew, &mut buf, NBUF);
            std::mem::swap(&mut self.iold, &mut self.inew);
            nold = j;
            nc = 2;
            nen = nold;
            self.elast = cc[0];
            nin = nins;
            c.findf(matd, 3, 0, nin);
        }

        //--put the reactions on the grid
        c.mfh = 3;
        let eps10 = eps;
        while c.mfh != 0 {
            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            if c.mfh == 0 {
                continue;
            }
            let mth = c.mth;
            let mut idone;
            if mth == 3 || (mth == 4 && izai == 1) {
                idone = 0;
                if self.nf12s != 0 {
                    let mut i = 0;
                    while i < self.nf12s && idone == 0 {
                        i += 1;
                        if mth == self.mf12s[i] {
                            idone = 1;
                        }
                    }
                }
                if idone == 0 && self.nf16s != 0 {
                    idone = 0;
                    let mut i = 0;
                    while i < self.nf16s && idone == 0 {
                        i += 1;
                        if mth == self.mf16s[i] {
                            idone = 1;
                        }
                    }
                }
                if mtcomp == 4 && mth == 4 {
                    idone = 1;
                }
            } else {
                idone = 1;
                let v = c.iverf;
                if (self.mt19 == 1 && mth == 18)
                    || (self.mt19 == 0 && (mth == 19 || mth == 20 || mth == 21 || mth == 38))
                    || (mth == 26 || mth == 27)
                    || (mth == 101 || mth == 120)
                    || (mth == 151)
                    || (mth > 207 && mth < 221)
                    || (221..=260).contains(&mth)
                    || (mth > 250 && mth <= 300)
                    || (mth > 301 && mth < 444)
                    || (v < 6 && (mth > 444 && mth < 700))
                    || (v < 6 && mth > 800)
                    || (v >= 6 && (mth > 444 && mth < 600))
                    || (v >= 6 && (851..=870).contains(&mth))
                    || (v >= 6 && mth > 900)
                {
                    idone = 0;
                }
                if mth == 10 {
                    idone = 0;
                    c.mess("unionx", "redundant mt=10 found", "cross section and distribution excluded");
                }
            }

            if idone == 0 {
                c.tosend(nin, 0, 0, &mut scr.at(1));
            } else {
                let mtn = mth;
                if mth == 103 {
                    self.mt103 = 1;
                }
                if mth == 104 {
                    self.mt104 = 1;
                }
                if mth == 105 {
                    self.mt105 = 1;
                }
                if mth == 106 {
                    self.mt106 = 1;
                }
                if mth == 107 {
                    self.mt107 = 1;
                }
                c.contio(0, 0, nscr, &mut scr.at(1), &mut nb, &mut nw);
                e = 0.0;
                let mut thresh = 0.0;
                c.gety1(e, &mut thresh, &mut idis, &mut y, nin, &mut scr.at(1));
                let mut thrx = (self.awr + fc.awi) * (-c.c2h) / self.awr;
                if thrx < zero {
                    thrx = 0.0;
                }
                let mut test = 0.0;
                if thrx != zero {
                    test = thresh / thrx;
                }
                let messs = format!("{}{}{}{}", ffmt::i(mth, 6), e1p(thresh, 15, 7), e1p(thrx, 15, 7), e1p(test, 15, 7));
                if test < one && test != zero {
                    c.mess("unionx", "threshold error", &messs);
                }
                if mth == 2 || mth == 3 || mth == 102 || mth == 301 {
                    thresh = elow;
                }
                if mth == 444 {
                    thresh = elow;
                }
                let mut k = 8;
                let mut kbase = k;
                scr2[1] = scr[1];
                scr2[2] = scr[2];
                scr2[3] = scr[3];
                scr2[4] = scr[4];
                scr2[5] = 1.0;
                scr2[6] = 0.0;
                scr2[7] = 0.0;
                scr2[8] = 2.0;
                let mut np = 0;
                let mut ifrst = 0;
                for i in 1..=nen {
                    if i == 1 {
                        ifrst = 0;
                    }
                    c.finda(i, &mut cc, nc, self.iold, &mut buf, NBUF);
                    if cc[0] >= (1.0 - eps10) * thresh {
                        e = cc[0];
                        if i == 1 {
                            e *= 1.0 + eps10;
                        }
                        c.gety1(e, &mut enext, &mut idis, &mut y, nin, &mut scr.at(1));
                        if mth == 2 && e < ethrr {
                            y = 0.0;
                        }
                        if i > 1 && ifrst == 0 {
                            y = 0.0;
                        }
                        ifrst = 1;
                        if mth <= 45 || mth >= 50 {
                            if mth <= 120
                                || (self.mt103 == 0 && mth >= self.mpmin && mth <= self.mpmax)
                                || (self.mt104 == 0 && mth >= self.mdmin && mth <= self.mdmax)
                                || (self.mt105 == 0 && mth >= self.mtmin && mth <= self.mtmax)
                                || (self.mt106 == 0 && mth >= self.m3min && mth <= self.m3max)
                                || (self.mt107 == 0 && mth >= self.m4min && mth <= self.m4max)
                            {
                                if mth == 2 {
                                    cc[1] = 0.0;
                                }
                                cc[1] += y;
                            }
                        }
                    }
                    let mut it = i;
                    if i == nen {
                        it = -it;
                    }
                    c.loada(it, &cc, 2, self.inew, &mut bufn, NBUF);
                    if cc[0] >= (1.0 - eps10) * thresh {
                        if np <= 0 {
                            np = nen - i + 1;
                            scr2[6] = np as f64;
                            scr2[7] = np as f64;
                        }
                        k += 2;
                        scr2[k - 1] = cc[0];
                        scr2[k] = y;
                        if k >= c.npage + kbase || i == nen {
                            if kbase != 0 {
                                c.tab1io(0, 0, nscr, &mut scr2.at(1), &mut nb, &mut k);
                                k = 0;
                                kbase = 0;
                            } else {
                                c.moreio(0, 0, nscr, &mut scr2.at(1), &mut nb, &mut k);
                                k = 0;
                            }
                        }
                    }
                }
                c.tosend(nin, 0, 0, &mut scr.at(1));
                c.asend(nscr, 0);
                self.nxc += 1;
                let nxc = self.nxc;
                self.mfs[nxc] = c.mfh;
                self.mts[nxc] = mtn;
                self.ncs[nxc] = 3 + (np + 2) / 3;
                std::mem::swap(&mut self.iold, &mut self.inew);
                nc = 2;
            }
        }
        c.contio(0, 0, nscr, &mut scr.at(1), &mut nb, &mut nw);

        //--write the total
        c.mfh = 3;
        c.mth = 1;
        c.contio(0, nout, 0, &mut b.at(1), &mut nb, &mut nw);
        c.repoz(nscr);
        scr[1] = 0.0;
        scr[2] = 0.0;
        scr[3] = lt as f64;
        scr[4] = lr as f64;
        scr[5] = 1.0;
        scr[6] = nen as f64;
        scr[7] = nen as f64;
        scr[8] = 2.0;
        let mut ibase = 8;
        let mut jj = ibase;
        for i in 1..=nen {
            c.finda(i, &mut cc, 2, self.iold, &mut buf, NBUF);
            jj += 2;
            scr[jj - 1] = cc[0];
            scr[jj] = sigfig(cc[1], 7, 0);
            if jj >= c.npage + ibase || i == nen {
                if ibase != 0 {
                    c.tab1io(0, nout, 0, &mut scr.at(1), &mut nb, &mut jj);
                    jj = 0;
                    ibase = 0;
                } else {
                    c.moreio(0, nout, 0, &mut scr.at(1), &mut nb, &mut jj);
                    jj = 0;
                }
            }
        }
        self.ncs[nxcs] = 3 + (nen + 2) / 3;
        c.asend(nout, 0);

        //--copy the reactions
        c.mfh = 3;
        while c.mfh != 0 {
            c.contio(nscr, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
            if c.mfh != 0 && c.mth != 0 {
                c.tab1io(nscr, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                while nb != 0 {
                    c.moreio(nscr, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                }
            }
        }
        c.closz(nscr);
        if self.ngmt == 0 {
            c.closz(self.iold);
            c.closz(self.inew);
        }
    }
}

impl Fe {
    /// `topfil`: prepare files 4, 5 and 6 for the later work. For the
    /// old format, angular distributions go to equally probable bins and
    /// mf6 law 1 lab or cm sections go to law 7. For the new formats the
    /// sections are copied, and law 7 goes to law 1 (`no7=1`).
    fn topfil(&mut self, c: &mut Ctx, fc: &mut Fc, nin: i32, nout: i32, matd: i32, newfor: i32) {
        let mut nin = nin;
        let (mut nb, mut nw) = (0i32, 0i32);
        let mut nwb = 0i32;
        let nwmaxn = 1_000_000usize;
        let big = 1.0e9f64;
        let zero = 0.0f64;
        let one = 1.0f64;
        //--this flag says convert law=7 to law=1
        let no7 = 1;

        //--initialize and compute coefficients.
        self.jpnu = 0;
        self.nkk = 0;
        let nt1w = 20000i32;
        let mut tab1 = RV::new(nt1w as usize + SLACK);
        self.nsix = 19;
        let mut nin0 = 0;
        self.mcoars = fc.nbina;
        c.nsc = 1;
        self.npt = self.mcoars + 1;
        let mut intep = 0;
        let mut ne1 = 0;
        self.ptinit();
        let mut scr = RV::new(nwmaxn + SLACK);
        let mut b = RV::new(50 + SLACK);
        so(c, "\n");

        //--read through sections of endf tape.
        c.repoz(nin);
        c.tpidio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        if fc.izai != 1 {
            c.findf(matd, 6, 0, nin);
        } else {
            c.findf(matd, 4, 0, nin);
        }
        loop {
            let mut iso = 0;
            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            #[allow(unused_assignments)]
            let mut ltt = 0;
            #[allow(unused_assignments)]
            let mut lf = 0;
            if c.mfh > 6 || c.math == 0 {
                break;

            //--just copy send or fend records
            } else if c.mth == 0 || c.mfh == 0 {
                c.contio(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);

            //--skip over some particular reaction sections
            } else if (self.mt19 == 1 && c.mth == 18)
                || (self.mt19 == 0 && (c.mth == 19 || c.mth == 20 || c.mth == 21 || c.mth == 38))
                || (c.mfh == 6 && c.mth == 10)
                || (c.mfh == 5 && c.mth > 900)
            {
                c.tosend(nin, 0, 0, &mut scr.at(1));

            //--for the new format, just copy mf4 sections.
            } else if c.mfh == 4 && newfor == 1 {
                c.contio(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                let (mf, mt) = (c.mfh, c.mth);
                self.add_xc(c, "topfil", "nxc.gt.nxcmax.", mf, mt);
                let nxc = self.nxc;
                self.ncs[nxc] = 1;
                c.tosend(nin, nout, 0, &mut scr.at(1));

            //--for the old format, process file 4.
            //--skip transformation matrix in mf4.
            } else if c.mfh == 4 {
                let lvt = c.l1h;
                ltt = c.l2h;
                scr[3] = 0.0;
                scr[4] = 2.0;
                let (mf, mt) = (c.mfh, c.mth);
                self.add_xc(c, "topfil", "nxc.gt.nxcmax.", mf, mt);
                let nxc = self.nxc;
                self.ncs[nxc] = 0;
                c.contio(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                let ltt3 = ltt;
                let mut lttn = 0;
                if ltt3 == 3 {
                    ltt = 1;
                    lttn = 1;
                }
                self.ncs[nxc] += 1;
                if lvt != 0 {
                    c.listio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    while nb != 0 {
                        c.moreio(nin, 0, 0, &mut scr.at(7), &mut nb, &mut nw);
                    }
                } else {
                    c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    iso = nint(scr[3]);
                }
                scr[5] = 0.0;
                scr[6] = 0.0;
                c.contio(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                self.ncs[nxc] += 1;

                //--convert distributions to equal probability form.
                if iso != 1 {
                    c.tab2io(nin, 0, 0, &mut b.at(1), &mut nb, &mut nwb);
                    let mut no = nout;
                    if ltt3 == 3 {
                        no = self.nscr;
                        c.repoz(self.nscr);
                    } else {
                        c.tab2io(0, nout, 0, &mut b.at(1), &mut nb, &mut nwb);
                    }
                    let mut ne = nint(b[6]);
                    self.ncs[nxc] += 2;
                    let mut idone = 0;
                    while idone == 0 {
                        if ltt3 == 3 && lttn == 2 {
                            ltt = 2;
                        }
                        lttn += 1;
                        for _ie in 1..=ne {
                            if ltt != 2 {
                                c.listio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                                let mut now = 1 + nw;
                                while nb != 0 {
                                    c.moreio(nin, 0, 0, &mut scr.at(now), &mut nb, &mut nw);
                                    now += nw;
                                }
                                self.ptleg(c, no, &mut scr.at(1));
                            } else {
                                c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                                let mut now = 1 + nw;
                                while nb != 0 {
                                    c.moreio(nin, 0, 0, &mut scr.at(now), &mut nb, &mut nw);
                                    now += nw;
                                }
                                self.pttab(c, ltt, &mut scr.at(1), no);
                            }
                        }
                        idone = 1;
                        if ltt3 == 3 && lttn == 2 {
                            ne1 = ne;
                            c.tab2io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                            ne = nint(scr[6]);
                            idone = 0;
                        } else if ltt3 == 3 && lttn == 3 {
                            ne += ne1;
                            b[6] = ne as f64;
                            b[7] = ne as f64;
                            c.tab2io(0, nout, 0, &mut b.at(1), &mut nw, &mut nwb);
                            c.asend(self.nscr, 0);
                            c.repoz(self.nscr);
                            c.tosend(self.nscr, nout, 0, &mut scr.at(1));
                        }
                    }
                }
                c.tosend(nin, nout, 0, &mut scr.at(1));

            //--for file 5, get mf, mt, and tab1 lf values.
            //--if lf.ne.1, copy as is to nout
            //--if lf.eq.1, check secondary spectrum tab1 functions for
            //--multiple [e,f(e)=0.] data pairs and remove them.
            } else if c.mfh == 5 {
                c.contio(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                let (mf, mt) = (c.mfh, c.mth);
                self.add_xc(c, "topfil", "nxc.gt.nxcmax.", mf, mt);
                let nxc = self.nxc;
                self.ncs[nxc] = 1;
                let nk = c.n1h;
                let mut ik = 0;
                loop {
                    ik += 1;
                    // read the initial tab1 and get lf.
                    let mut loct1 = 1;
                    c.tab1io(nin, 0, 0, &mut tab1.at(loct1), &mut nb, &mut nw);
                    while nb != 0 {
                        loct1 += nw;
                        if loct1 > nt1w {
                            c.error("topfil", "tab1 allocation is too small", " ");
                        }
                        c.moreio(nin, 0, 0, &mut tab1.at(loct1), &mut nb, &mut nw);
                    }
                    lf = nint(tab1[4]);
                    // move this tab1 to nout (all the time).
                    loct1 = 1;
                    c.tab1io(0, nout, 0, &mut tab1.at(loct1), &mut nb, &mut nw);
                    loct1 += nw;
                    while nb != 0 {
                        c.moreio(0, nout, 0, &mut tab1.at(loct1), &mut nb, &mut nw);
                        loct1 += nw;
                    }
                    // if not lf=1, write the rest of this section to nout
                    if lf != 1 {
                        c.tosend(nin, nout, 0, &mut scr.at(1));
                        break;
                    }
                    // lf=1, read the tab2 record
                    let loct2 = 1;
                    c.tab2io(nin, 0, 0, &mut tab1.at(loct2), &mut nb, &mut nw);
                    let ne2 = nint(tab1[6]);
                    // copy this tab2 to nout (all the time).
                    c.tab2io(0, nout, 0, &mut tab1.at(loct2), &mut nb, &mut nw);
                    // check secondary tab1 records
                    for _nn in 1..=ne2 {
                        loct1 = 1;
                        c.tab1io(nin, 0, 0, &mut tab1.at(loct1), &mut nb, &mut nw);
                        while nb != 0 {
                            loct1 += nw;
                            if loct1 > nt1w {
                                c.error("topfil", "tab1 allocation is too small2", " ");
                            }
                            c.moreio(nin, 0, 0, &mut tab1.at(loct1), &mut nb, &mut nw);
                        }
                        let nr = nint(tab1[5]);
                        let nf = nint(tab1[6]);
                        // check tab1 for multiple f(e)=0 data.
                        let mut loc = 8 + 2 * nr;
                        if tab1[loc] == zero {
                            if nint(tab1[8]) != 1 {
                                loc += 2;
                            }
                            let locmx = 7 + 2 * nr + 2 * nf;
                            let mut npe = 0;
                            while tab1[loc] == zero {
                                if loc > locmx {
                                    let string = format!(
                                        "mf=5,mt={}, entire tab1 function is zero.",
                                        ffmt::i(c.mth, 3)
                                    );
                                    c.error("topfil", &string, " ");
                                }
                                loc += 2;
                                npe += 1;
                            }
                            if npe != 0 {
                                // yes multiple zero data found, eliminate them.
                                tab1[6] -= npe as f64;
                                let mut n = 7;
                                while n <= 7 + 2 * nr {
                                    tab1[n] -= npe as f64;
                                    n += 2;
                                }
                                let loc = 6 + 2 * nr;
                                for n in 1..=nint(2.0 * tab1[6]) {
                                    tab1[loc + n] = tab1[loc + n + 2 * npe];
                                }
                            }
                        }
                        // write the modified tab1 record to nout.
                        loct1 = 1;
                        c.tab1io(0, nout, 0, &mut tab1.at(loct1), &mut nb, &mut nw);
                        loct1 += nw;
                        while nb != 0 {
                            c.moreio(0, nout, 0, &mut tab1.at(loct1), &mut nb, &mut nw);
                            loct1 += nw;
                        }
                    }
                    if ik < nk {
                        continue;
                    }
                    // copy section end record to nout.
                    c.contio(nin, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                    break;
                }

            //--check for conversion to law7
            } else if c.mfh == 6 {
                if newfor == 0 {
                    let nk = c.n1h;
                    let mut new6 = 0;
                    let mut dzap = 1.0f64;
                    let mut test = 1.0f64;
                    test /= 1000.0;
                    let mut ik = 0;
                    while dzap > test && ik < nk {
                        ik += 1;
                        c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        let zap = c.c1h;
                        lf = c.l2h;
                        dzap = (zap - 1.0).abs();
                        while nb != 0 {
                            c.moreio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        }
                        if lf == 6 {
                            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        } else if lf == 1 || lf == 2 || lf == 5 {
                            c.tab2io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                            let lang = c.l1h;
                            if dzap <= test && lf == 1 && lang != 2 {
                                new6 = 1;
                            }
                            let ne = c.n2h;
                            for _ie in 1..=ne {
                                c.listio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                                while nb != 0 {
                                    c.moreio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                                }
                            }
                        } else if lf == 7 {
                            c.tab2io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                            let ne = c.n2h;
                            for _ie in 1..=ne {
                                c.tab2io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                                let nmu = c.n2h;
                                for _imu in 1..=nmu {
                                    c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                                    while nb != 0 {
                                        c.moreio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                                    }
                                }
                            }
                        }
                    }
                    let mtd = c.mth;
                    c.findf(matd, 6, mtd, nin);

                    //--convert mf6,law1 lab or cm distributions to law7
                    if new6 != 0 {
                        if nin < 0 {
                            self.nsix = -self.nsix.abs();
                        }
                        c.openz(self.nsix, 1);
                        fix6(c, nin, self.nsix, ik);
                        c.repoz(self.nsix);
                        nin0 = nin;
                        nin = self.nsix;
                    }
                    c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                }

                //--work on file 6
                ltt = 0;
                let jp = c.l1h;
                let jpn = jp % 10;
                let _jpp = (jp - jpn) / 10;
                let nk = c.n1h;
                let mut ik = 0;
                scr[5] = nk as f64;
                let (mf, mt) = (c.mfh, c.mth);
                self.add_xc(c, "topfil", "nxc.gt.nxcmax.", mf, mt);
                let nxc = self.nxc;
                self.ncs[nxc] = 0;
                c.contio(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                self.ncs[nxc] += 1;
                while ik < nk {
                    ik += 1;
                    c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    self.ncs[nxc] += 1 + nint((scr[5] + 2.0) / 3.0) + nint((scr[6] + 2.0) / 3.0);
                    lf = c.l2h;
                    if nint(scr[1]) == 1 && (jpn == 2 || (jpn == 1 && ik >= 2)) {
                        self.nkk += 1;
                        let jpnut = 6 + 2 * (c.n1h + c.n2h);
                        if jpnut > self.jpnu {
                            self.jpnu = jpnut;
                        }
                    }
                    if newfor == 1 && lf == 7 && no7 == 1 {
                        scr[4] = 1.0;
                    }
                    c.tab1io(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                    while nb != 0 {
                        c.moreio(nin, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                    }

                    // negative laws, law 0, 3 and 4 have no law dependent
                    // structure so no need to do anything
                    if lf == 6 {
                        c.contio(nin, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                    } else if lf == 7 && newfor == 1 && no7 == 1 {
                        // law=7 for newfor=1 -- convert the law7
                        // data into law1 format.
                        c.tab2io(nin, 0, 0, &mut b.at(1), &mut nb, &mut nwb);
                        let ne = nint(b[6]);
                        for ie in 1..=ne {
                            // read in the data
                            c.tab2io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                            let ei = scr[2];
                            let intmu = nint(scr[8]);
                            let nmu = c.n2h;
                            let mut loc = 1 + nmu;
                            for imu in 1..=nmu {
                                scr[imu] = loc as f64;
                                c.tab1io(nin, 0, 0, &mut scr.at(loc), &mut nb, &mut nw);
                                intep = nint(scr[loc + 7]);
                                loc += nw;
                                while nb != 0 {
                                    c.moreio(nin, 0, 0, &mut scr.at(loc), &mut nb, &mut nw);
                                    loc += nw;
                                }
                            }
                            // fix up the tab2 for law1
                            if ie == 1 {
                                b[3] = (10 + intmu) as f64;
                                b[4] = intep as f64;
                                c.tab2io(0, nout, 0, &mut b.at(1), &mut nb, &mut nwb);
                                self.ncs[nxc] += 2;
                            }
                            // construct a union grid for eprime
                            let igrd = loc;
                            let mut ngrd = 0;
                            for imu in 1..=nmu {
                                let loc = nint(scr[imu]);
                                let m = nint(scr[loc + 4]);
                                let n = nint(scr[loc + 5]);
                                for iep in 1..=n {
                                    ngrd += 1;
                                    scr[igrd + ngrd - 1] = scr[loc + 4 + 2 * m + 2 * iep];
                                }
                            }
                            ordr(&mut scr.at(igrd), &mut ngrd);
                            // interpolate for angular distributions
                            // on the union eprime grid to construct
                            // the law1 distribution.
                            let ians = igrd + ngrd;
                            scr[ians] = 0.0;
                            scr[ians + 1] = ei;
                            scr[ians + 2] = 0.0;
                            scr[ians + 3] = (2 * nmu) as f64;
                            scr[ians + 4] = (ngrd * (2 + 2 * nmu)) as f64;
                            scr[ians + 5] = ngrd as f64;
                            let mut ll = ians + 6;
                            for iep in 1..=ngrd {
                                let ep = scr[igrd + iep - 1];
                                scr[ll] = ep;
                                let mut ss = 0.0f64;
                                for imu in 1..=nmu {
                                    let loc = nint(scr[imu]);
                                    let mut ipp = 2;
                                    let mut irr = 1;
                                    let mut ff = 0.0;
                                    let mut epn = 0.0;
                                    let mut idis = 0;
                                    c.terpa(&mut ff, ep, &mut epn, &mut idis, &scr.at(loc), &mut ipp, &mut irr);
                                    scr[ll + 2 * imu] = scr[loc + 1];
                                    scr[ll + 1 + 2 * imu] = ff;
                                    if imu > 1 {
                                        let dmu = scr[ll + 2 * imu] - scr[ll + 2 * imu - 2];
                                        if intmu == 1 {
                                            ss += dmu * scr[ll + 1 + 2 * imu - 2];
                                        } else {
                                            ss += dmu * (scr[ll + 1 + 2 * imu] + scr[ll + 1 + 2 * imu - 2]) / 2.0;
                                        }
                                    }
                                }
                                scr[ll + 1] = ss;
                                for imu in 1..=nmu {
                                    if ss != zero {
                                        scr[ll + 1 + 2 * imu] /= ss;
                                    } else {
                                        scr[ll + 1 + 2 * imu] = one / 2.0;
                                    }
                                }
                                ll += 2 + 2 * nmu;
                            }
                            c.listio(0, nout, 0, &mut scr.at(ians), &mut nb, &mut nw);
                            ll = ians + nw;
                            while nb != 0 {
                                c.moreio(0, nout, 0, &mut scr.at(ll), &mut nb, &mut nw);
                                ll += nw;
                            }
                            nw = ngrd * (2 + 2 * nmu);
                            nw = (nw + 5) / 6;
                            self.ncs[nxc] += 1 + nw;
                        }
                    } else if lf == 1 || lf == 2 || lf == 5 || lf == 7 {
                        c.tab2io(nin, nout, 0, &mut b.at(1), &mut nb, &mut nw);
                        let ne = nint(b[6]);
                        self.ncs[nxc] += 2;
                        for _ie in 1..=ne {
                            if lf == 1 {
                                // law=1 -- copy the subsection,
                                // but also check interpolation
                                c.listio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                                let mut now = 1 + nw;
                                while nb != 0 {
                                    c.moreio(nin, 0, 0, &mut scr.at(now), &mut nb, &mut nw);
                                    now += nw;
                                }
                                cptab(c, nout, &mut scr.at(1));
                            } else if lf == 2 && newfor == 1 {
                                // law=2 for newfor=1 - copy the subsection
                                c.listio(nin, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                                let mut now = 1 + nw;
                                while nb != 0 {
                                    c.moreio(nin, nout, 0, &mut scr.at(now), &mut nb, &mut nw);
                                    now += nw;
                                }
                            } else if lf == 2 && newfor == 0 {
                                // law=2 for newfor=0 - convert to probability bins
                                c.listio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                                let mut now = 1 + nw;
                                while nb != 0 {
                                    c.moreio(nin, 0, 0, &mut scr.at(now), &mut nb, &mut nw);
                                    now += nw;
                                }
                                now -= 1;
                                let lang = nint(scr[3]);
                                if lang == 0 {
                                    // legendre coefficients
                                    self.ptleg(c, nout, &mut scr.at(1));
                                } else {
                                    // tabulated angular distribution
                                    for i in 1..=now {
                                        scr[now + 2 - i + 1] = scr[now - i + 1];
                                    }
                                    let np = nint(scr[8]);
                                    scr[1] = scr[3];
                                    scr[2] = scr[4];
                                    scr[3] = 0.0;
                                    scr[4] = 0.0;
                                    scr[5] = 1.0;
                                    scr[6] = np as f64;
                                    scr[7] = np as f64;
                                    scr[8] = (lang - 10) as f64;
                                    self.pttab(c, ltt, &mut scr.at(1), nout);
                                }
                            } else if lf == 5 {
                                // law=5 -- copy the subsection
                                c.listio(nin, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                                let mut now = 1 + nw;
                                while nb != 0 {
                                    c.moreio(nin, nout, 0, &mut scr.at(now), &mut nb, &mut nw);
                                    now += nw;
                                }
                            } else if lf == 7 {
                                // law=7 -- the tab2 is converted to a special tab1
                                // containing the overall angular distribution and
                                // the angle-energy data are copied
                                let mut l = 1;
                                c.tab2io(nin, 0, 0, &mut scr.at(l), &mut nb, &mut nw);
                                l += nw;
                                let l2 = l;
                                let nmu = c.n2h;
                                l += 66;
                                let l3 = l;
                                for imu in 1..=nmu {
                                    let l1 = l;
                                    c.tab1io(nin, 0, 0, &mut scr.at(l), &mut nb, &mut nw);
                                    l += nw;
                                    while nb != 0 {
                                        c.moreio(nin, 0, 0, &mut scr.at(l), &mut nb, &mut nw);
                                        l += nw;
                                    }
                                    let e1 = 0.0;
                                    let e2 = big;
                                    let mut ir = 1;
                                    let mut ip = 2;
                                    let mut f = 0.0;
                                    c.intega(&mut f, e1, e2, &scr.at(l1), &mut ip, &mut ir);
                                    scr[l2 + 2 * imu - 2] = scr[l1 + 1];
                                    scr[l2 + 2 * imu - 1] = f;
                                    let nr = nint(scr[l1 + 4]);
                                    let nep = nint(scr[l1 + 5]);
                                    let ll = l1 + 5 + 2 * nr;
                                    for iep in 1..=nep {
                                        if f != 0.0 {
                                            scr[ll + 2 * iep] /= f;
                                        }
                                    }
                                }
                                scr[4] = nmu as f64;
                                if newfor == 0 {
                                    self.pttab(c, 3, &mut scr.at(1), nout);
                                } else {
                                    c.tab1io(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                                }
                                l = l3;
                                for _imu in 1..=nmu {
                                    c.tab1io(0, nout, 0, &mut scr.at(l), &mut nb, &mut nw);
                                    l += nw;
                                    while nb != 0 {
                                        c.moreio(0, nout, 0, &mut scr.at(l), &mut nb, &mut nw);
                                        l += nw;
                                    }
                                }
                            }
                        }
                    }
                }
                c.tosend(nin, nout, 0, &mut scr.at(1));
                if nin == self.nsix {
                    c.closz(nin);
                    nin = nin0;
                }
            }
        }
    }

    /// `nxc=nxc+1` with the size check, and the new mf and mt.
    fn add_xc(&mut self, c: &mut Ctx, from: &str, msg: &str, mf: i32, mt: i32) {
        self.nxc += 1;
        if self.nxc > NXCMAX {
            c.error(from, msg, " ");
        }
        let nxc = self.nxc;
        self.mfs[nxc] = mf;
        self.mts[nxc] = mt;
    }
}

/// `ordr`: sort the n elements of x into ascending order and remove
/// the duplicate elements.
fn ordr(x: &mut crate::farr::F, n: &mut i32) {
    let small = 1.0e-10f64;
    if *n <= 2 {
        return;
    }
    // sort
    let mut i = 0;
    loop {
        i += 1;
        let mut j = i;
        loop {
            j += 1;
            if x[j] < x[i] {
                let tsave = x[j];
                x[j] = x[i];
                x[i] = tsave;
            }
            if j >= *n {
                break;
            }
        }
        if i >= *n - 1 {
            break;
        }
    }
    // remove duplicates
    let mut m = *n;
    let mut i = 1;
    while i < m {
        i += 1;
        if (x[i] - x[i - 1]).abs() <= small * x[i] {
            m -= 1;
            for k in i..=m {
                x[k] = x[k + 1];
            }
            i -= 1;
        }
    }
    *n = m;
}

/// The gfortran `(1p,e12.5)`-style edit with the 1p scale factor.
fn ep(x: f64, w: usize, d: usize) -> String {
    ffmt::e1p(x, w, d)
}

impl Fe {
    /// `ptinit`: the coefficients `xat` for the integrals of the
    /// Legendre polynomials (see `ptleg`).
    fn ptinit(&mut self) {
        const NI: i32 = 64;
        let nwords = NI * (1 + NI / 2);
        self.xat = RV::new(nwords as usize);
        let mut afac = 1.0f64;
        let asign = -1.0f64;
        for n in 1..=NI {
            if n > 1 {
                afac = afac * (2 * n - 1) as f64 / n as f64;
            }
            let mut cf = 1.0f64;
            let no = 1 + n / 2;
            let mut ist = 0;
            let mut ifi = 1;
            let mut jfi = 1;
            let mut ivar = 2;
            let mut aa = (2 * n + 1) as f64;
            aa /= 2.0;
            self.xat[n] = cf * afac * aa / (n + jfi) as f64;
            if no >= 2 {
                let kxat = n - NI;
                for k in 2..=no {
                    jfi -= 2;
                    let b = ((n - ist) * (n - ifi)) as f64;
                    let cc = (ivar * (2 * n - ifi)) as f64;
                    let d = (n + jfi) as f64;
                    cf = cf * asign * b / cc;
                    self.xat[NI * k + kxat] = cf * afac * aa / d;
                    ist += 2;
                    ifi += 2;
                    ivar += 2;
                }
            }
        }
    }

    /// `ptleg`: ENDF Legendre angular data to a table with equally
    /// probable cosine bins.
    fn ptleg(&mut self, c: &mut Ctx, nout: i32, scr: &mut crate::farr::F) {
        const NI: i32 = 64;
        let half = 0.5f64;
        let oh2 = 0.02f64;
        let tiny = 1.0e-50f64;
        let zero = 0.0f64;
        let (mut nb, mut nw) = (0i32, 0i32);
        let mut mmfne = 100;
        let mfine = 1000;

        //--work with list record read in topfil
        let nord = c.n1h;
        let nfl = (nord.max(64) + 2) as usize;
        let mut fl = vec![0.0f64; nfl];
        for j in 1..=nord {
            fl[j as usize] = scr[6 + j];
        }

        //--test for isotropy.
        let mut iso = 1;
        if fl[1] != zero {
            iso = 0;
        }
        for nz in 1..=nord {
            if fl[nz as usize] != zero {
                iso = 0;
            }
        }
        if iso == 1 {
            scr[5] = 1.0;
            scr[6] = 2.0;
            scr[7] = 2.0;
            scr[8] = 2.0;
            scr[9] = -1.0;
            scr[10] = half;
            scr[11] = 1.0;
            scr[12] = half;
            nw = 12;
            c.tab1io(0, nout, 0, scr, &mut nb, &mut nw);
            let nxc = self.nxc;
            self.ncs[nxc] += 3;
            return;
        }

        //--process anisotropic distribution.
        let int = 1;
        let e = scr[2];
        scr[5] = 1.0;
        scr[6] = self.npt as f64;
        scr[7] = self.npt as f64;
        scr[8] = 1.0;
        let ibase = 8;

        // the arrays keep the Fortran indices (element 0 is not used,
        // except acum(0), which the Fortran can read out of bounds)
        let mut afnc = vec![0.0f64; 1002];
        let mut acum = vec![0.0f64; 1002];
        let mut amu = vec![0.0f64; 1002];
        let mut prob = vec![0.0f64; 1001];
        let mut pro = vec![0.0f64; 101];
        let mut acmu = vec![0.0f64; 66];
        let mut xxmu = vec![0.0f64; 67];
        let mut pmu = vec![0.0f64; 67];
        let mut expm = vec![0.0f64; (nord + 3).max(66) as usize];

        let delmuf = oh2;
        let mut mm = mmfne + 1;
        amu[1] = -1.0;
        for j in 2..=mm as usize {
            amu[j] = amu[j - 1] + delmuf;
        }
        let nexp = nord + 1;
        let mut iloop = 1;
        let mut sum = 0.0f64;
        while iloop <= 2 {
            for j in 1..=mm as usize {
                let varmu = amu[j];
                expm[1] = varmu;
                for l in 2..=nexp as usize {
                    expm[l] = expm[l - 1] * varmu;
                    if expm[l].abs() < tiny {
                        expm[l] = 0.0;
                    }
                }
                let mut afunc = varmu / 2.0;
                for n in 1..=nord {
                    let no = 1 + n / 2;
                    let mut index = n + 1;
                    let temp = fl[n as usize];
                    for k in 1..=no {
                        afunc += self.xat[(k - 1) * NI + n] * expm[index as usize] * temp;
                        index -= 2;
                    }
                }
                afnc[j] = afunc;
            }
            sum = 0.0;
            let mut idone = 0;
            let mut j = 0usize;
            while j < mmfne as usize && idone == 0 {
                j += 1;
                prob[j] = afnc[j + 1] - afnc[j];
                if prob[j] <= zero {
                    so(
                        c,
                        &format!(
                            " ---message from ptleg---negative area between mu={} and {},  {},  e={}",
                            ep(amu[j], 12, 5),
                            ep(amu[j + 1], 12, 5),
                            ep(prob[j], 12, 5),
                            ep(e, 12, 5)
                        ),
                    );
                    so(
                        c,
                        &format!(
                            "    mat={}, mf={}, mt={}",
                            ffmt::i(c.math, 4),
                            ffmt::i(c.mfh, 2),
                            ffmt::i(c.mth, 3)
                        ),
                    );
                }
                sum += prob[j];
                if iloop <= 1 && sum > half {
                    idone = 1;
                }
                acum[j] = sum;
            }
            if iloop == 2 {
                iloop = 3;
            } else {
                let amumid = amu[j];
                let mfmid = mfine / 2;
                let delmu1 = (amumid + 1.0) / mfmid as f64;
                amu[1] = -1.0;
                let mut mvar = mfmid + 1;
                for j in 2..=mvar as usize {
                    amu[j] = amu[j - 1] + delmu1;
                }
                let delmu2 = (1.0 - amumid) / mfmid as f64;
                mvar += 1;
                mm = mfine + 1;
                for j in mvar as usize..=mm as usize {
                    amu[j] = amu[j - 1] + delmu2;
                }
                iloop = 2;
                // after finding amumid, mmfne=mfine
                mmfne = mfine;
            }
        }

        //--a message when the area differs from 1 by more than 1e-5
        let avar = sum;
        let mut test = 1.0f64;
        test /= 100000.0;
        if (1.0 - sum).abs() > test {
            so(c, " ---message from ptleg---integrated area of legendre dist");
            so(c, &format!("{} using 1000 subintervals is {}", " ".repeat(20), ep(avar, 12, 5)));
            so(
                c,
                &format!(
                    "{}mat={} mf={} mt={} e={}",
                    " ".repeat(21),
                    ffmt::i(c.math, 4),
                    ffmt::i(c.mfh, 2),
                    ffmt::i(c.mth, 3),
                    ep(e, 12, 6)
                ),
            );
        }

        //--equal probability figure
        let dprob = sum / self.mcoars as f64;

        //--compute the mu values for the equal probability coarse bins.
        let mut j = 1usize;
        let mut k = 1usize;
        let mut varmu;
        pro[k] = 0.0;
        loop {
            pro[k] = acum[j];
            varmu = amu[j + 1];
            if pro[k] == sum {
                break;
            }
            let ap = pro[k] - dprob * k as f64;
            if ap == zero {
                acmu[k] = varmu;
                j += 1;
                k += 1;
            } else if ap > zero {
                let b = dprob * k as f64;
                let cc = amu[j + 1] - amu[j];
                let d = b - acum[j - 1];
                let g = acum[j] - acum[j - 1];
                varmu = amu[j] + (d * cc / g);
                acmu[k] = varmu;
                k += 1;
            } else {
                j += 1;
            }
        }
        acmu[k] = varmu;
        xxmu[1] = -1.0;
        let mcoars = self.mcoars as usize;
        for l in 1..=mcoars {
            xxmu[l + 1] = acmu[l];
        }

        //--the p(mu) values for a histogram, and the table
        for j in 1..=mcoars {
            pmu[j] = dprob / (xxmu[j + 1] - xxmu[j]);
        }
        let npt = self.npt;
        pmu[npt as usize] = 0.0;
        for l in 1..=npt {
            scr[2 * l - 1 + ibase] = sigfig(xxmu[l as usize], 7, 0);
            scr[2 * l + ibase] = sigfig(pmu[l as usize], 7, 0);
        }
        nw = ibase + 2 * npt - 1;
        let mut nwds = nw;
        // j is mcoars+1 after the loop above
        if self.mcoars + 1 > c.npage {
            nw = ibase + c.npage;
        }
        c.tab1io(0, nout, 0, scr, &mut nb, &mut nw);
        while nb != 0 {
            nwds -= nw;
            let jscr = 1 + nw;
            nw = nwds;
            if nw > c.npage {
                nw = c.npage;
            }
            c.moreio(0, nout, 0, &mut scr.at(jscr), &mut nb, &mut nw);
        }
        let nxc = self.nxc;
        self.ncs[nxc] += 2 + (npt + 2) / 3;

        //--area for the mu-pmu histogram
        let mut dum = 0.0;
        summer(c, &xxmu, &pmu, npt, int, 2, &mut dum, e);
    }
}

/// `cptab`: copy tabulated energy distributions as they are, except
/// that sections with nr>1 or int>2 are linearized to nr=1.
fn cptab(c: &mut Ctx, nout: i32, a: &mut crate::farr::F) {
    const IMAX: usize = 10;
    let err = 0.01f64;
    let (mut nb, mut nw);
    let mut x = [0.0f64; IMAX + 1];
    let mut y = [0.0f64; IMAX + 1];
    let mut jn = 0;
    let nr;
    let mut np = 0;
    let mut int;

    //--work with tab1 or list record read in topfil
    if c.mfh == 6 {
        nr = 1;
        int = 2;
        nw = 6 + nint(a[5]);
    } else {
        nr = nint(a[5]);
        np = nint(a[6]);
        int = nint(a[8]);
        nw = 6 + 2 * nr + 2 * np;
    }
    nb = 0;
    let mut now = nw + 1;
    let mut ll = 1;
    if nr != 1 || int > 2 {
        //--linearize the secondary energy distribution
        ll = now;
        a[ll] = a[1];
        a[ll + 1] = a[2];
        a[ll + 2] = a[3];
        a[ll + 3] = a[4];
        let mut k = 0;
        // prime the adaptive stack
        let mut i = 2usize;
        x[2] = a[6 + 2 * nr + 1];
        y[2] = a[6 + 2 * nr + 2];
        x[1] = a[6 + 2 * nr + 2 * np - 1];
        y[1] = a[6 + 2 * nr + 2 * np];
        let mut xm = 0.0;
        let mut yt = 0.0;
        // do adaptive reconstruction
        while i > 0 {
            let mut dy = 0.0f64;
            if i > 1 && i < IMAX {
                xm = (x[i - 1] + x[i]) / 2.0;
                let ym = (y[i - 1] + y[i]) / 2.0;
                let mut ir = 1;
                let mut jnt = nint(a[6 + 2 * (ir - 1) + 1]);
                int = nint(a[6 + 2 * (ir - 1) + 2]);
                let mut xn = xm;
                let mut j = 0;
                while j < np - 1 && xm >= xn {
                    j += 1;
                    jn = j;
                    if j >= jnt {
                        ir += 1;
                        jnt = nint(a[6 + 2 * (ir - 1) + 1]);
                        int = nint(a[6 + 2 * (ir - 1) + 2]);
                    }
                    xn = a[6 + 2 * nr + 2 * j + 1];
                }
                let xl = a[6 + 2 * nr + 2 * (jn - 1) + 1];
                c.terp1(xl, a[6 + 2 * nr + 2 * (jn - 1) + 2], xn, a[6 + 2 * nr + 2 * jn + 2], xm, &mut yt, int);
                dy = (yt - ym).abs();
            }
            if dy > err * yt {
                // not converged: add the midpoint to the stack
                i += 1;
                x[i] = x[i - 1];
                y[i] = y[i - 1];
                x[i - 1] = xm;
                y[i - 1] = yt;
            } else {
                // converged: use the top point off the stack
                k += 1;
                a[ll + 5 + 2 + 2 * (k - 1) + 1] = x[i];
                a[ll + 5 + 2 + 2 * (k - 1) + 2] = y[i];
                i -= 1;
            }
        }
        nw = 6 + 2 + 2 * k;
        a[ll + 4] = 1.0;
        a[ll + 5] = k as f64;
        a[ll + 6] = k as f64;
        a[ll + 7] = 2.0;
    }

    //--copy subsection to output unit.
    if c.mfh == 5 {
        c.tab1io(0, nout, 0, &mut a.at(ll), &mut nb, &mut nw);
    }
    if c.mfh == 6 {
        c.listio(0, nout, 0, &mut a.at(ll), &mut nb, &mut nw);
    }
    now = nw + ll;
    while nb != 0 {
        c.moreio(0, nout, 0, &mut a.at(now), &mut nb, &mut nw);
        now += nw;
    }
}

/// The message lines of `pttab` for an area that is off.
fn pttab_area_msg(c: &mut Ctx, area1: f64, e: f64) {
    so(c, "");
    so(c, " ---message from pttab---integrated area of distribution");
    so(c, &format!("{}is off by {} at e={}", " ".repeat(20), ep(area1, 12, 5), ep(e, 12, 4)));
    so(
        c,
        &format!(
            "{}mat={} mf={} mt={}",
            " ".repeat(20),
            ffmt::i(c.math, 4),
            ffmt::i(c.mfh, 2),
            ffmt::i(c.mth, 3)
        ),
    );
}

impl Fe {
    /// `pttab`: ENDF tabulated angular data to equally probable cosine
    /// bins.
    fn pttab(&mut self, c: &mut Ctx, ltt: i32, a: &mut crate::farr::F, nout: i32) {
        const NPMAX: usize = 300;
        let aback = 1.0e-4f64;
        let zero = 0.0f64;
        let mut amu = vec![0.0f64; NPMAX + 2];
        let mut p = vec![0.0f64; NPMAX + 2];
        let mut tbmu = vec![0.0f64; NPMAX + 2];
        let mut pmu = vec![0.0f64; NPMAX + 2];
        let mut intmu = 0;
        let mut nmu = 0;
        let mut nw = 0;
        let mut nb = 0;
        let mut slpe = 0.0f64;

        //--work on tab1 record read (or constructed) by topfil
        let t = a[1];
        let e = a[2];
        let lt = nint(a[3]);
        let mut nr = nint(a[5]);
        let mut np = nint(a[6]);
        if ltt == 3 {
            nmu = np;
            intmu = nint(a[8]);
        }
        if np as usize > NPMAX {
            c.error("pttab", "storage exceeded.", " ");
        }
        if nr > 2 {
            c.error("pttab", "tab ang dist has more than one terp range.", " ");
        }
        if nr > 1 {
            chekit(c, a, &mut nw);
        }
        nr = nint(a[5]);
        np = nint(a[6]);
        let nbt = nint(a[7]);
        let int = nint(a[8]);
        let mut ibase = 8;
        if int == 3 || int == 5 {
            c.error("pttab", "tab ang dist not allowed for.", " ");
        }
        for i in 1..=np {
            amu[i as usize] = a[2 * i - 1 + ibase];
            p[i as usize] = a[2 * i + ibase];
        }

        //--integrate the distribution as given in the endf file
        let mut sum = 0.0;
        summer(c, &amu, &p, np, int, 1, &mut sum, e);

        //--test for isotropy.
        if np == 2 && p[1] == p[2] {
            a[1] = t;
            a[2] = e;
            a[3] = lt as f64;
            a[4] = 0.0;
            if ltt == 3 {
                a[3] = intmu as f64;
                a[4] = nmu as f64;
            }
            a[5] = nr as f64;
            a[6] = np as f64;
            a[7] = nbt as f64;
            a[8] = int as f64;
            ibase = 8;
            for i in 1..=np {
                a[2 * i - 1 + ibase] = amu[i as usize];
                a[2 * i + ibase] = p[i as usize];
            }
            c.tab1io(0, nout, 0, a, &mut nb, &mut nw);
            while nb != 0 {
                c.moreio(0, nout, 0, a, &mut nb, &mut nw);
            }
            let nxc = self.nxc;
            self.ncs[nxc] += 2 + (np + 2) / 3;
            return;
        }

        //--equal probability figure
        let dprob = sum / self.mcoars as f64;
        let npt = self.npt as usize;
        let npi = np as usize;

        //--process according to interpolation scheme.
        if int == 1 {
            //--int=1 -- histogram interpolation
            let mut l = 2usize;
            let mut j = 2usize;
            let mut k = 1usize;
            let mut area1 = 0.0f64;
            let mut aneed = dprob;
            tbmu[1] = amu[1];
            loop {
                let area = p[k] * (amu[j] - amu[k]);
                if area > aneed && l < npt {
                    if p[k] <= zero {
                        p[k] = p[k - 1] / 1000.0;
                    }
                    tbmu[l] = (aneed / p[k]) + amu[k];
                    amu[k] = tbmu[l];
                    area1 = 0.0;
                    aneed = dprob;
                    l += 1;
                } else {
                    area1 += area;
                    aneed -= area;
                    if l == 2 && area1 < aback {
                        tbmu[1] = amu[j];
                    }
                    if j >= npi {
                        break;
                    }
                    k += 1;
                    j += 1;
                }
            }
            tbmu[l] = amu[npi];
            area1 -= dprob;
            let test = 1.0f64 / 100000.0;
            if area1.abs() > test {
                pttab_area_msg(c, area1, e);
            }
        } else if int == 2 {
            //--int=2 -- linear-linear interpolation
            let mut l = 2usize;
            let mut j = 2usize;
            let mut k = 1usize;
            let mut area1 = 0.0f64;
            let mut aneed = dprob;
            tbmu[1] = amu[1];
            loop {
                let area = (p[j] + p[k]) * (amu[j] - amu[k]) / 2.0;
                if area > aneed && l < npt {
                    let test = 1.0f64 / 10000.0;
                    if aneed < test {
                        tbmu[l] = amu[k] + aneed / p[k];
                    } else {
                        slpe = (p[j] - p[k]) / (amu[j] - amu[k]);
                        if slpe.abs() < test {
                            if p[k] <= zero {
                                p[k] = p[k - 1] / 1000.0;
                            }
                            tbmu[l] = aneed / p[k] + amu[k];
                        } else {
                            let aa = slpe / 2.0;
                            let b = p[k] - slpe * amu[k];
                            let cc = (slpe * amu[k] / 2.0 - p[k]) * amu[k] - aneed;
                            let w = b * b - 4.0 * aa * cc;
                            if w <= zero {
                                so(c, "");
                                so(c, " ---message from pttab---neg arg in sqrt for int=2");
                                so(
                                    c,
                                    &format!(
                                        "  mat={}  mf={}  mt={}  e={}",
                                        ffmt::i(c.math, 4),
                                        ffmt::i(c.mfh, 2),
                                        ffmt::i(c.mth, 3),
                                        ep(e, 12, 5)
                                    ),
                                );
                                so(c, "");
                                so(
                                    c,
                                    &format!(
                                        "    values are as follows {}{}{}{}",
                                        ep(p[j], 12, 5),
                                        ep(p[k], 12, 5),
                                        ep(amu[j], 12, 5),
                                        ep(amu[k], 12, 5)
                                    ),
                                );
                            }
                            let d = sqrt(w);
                            let x1 = (-b + d) / (2.0 * aa);
                            let x2 = (-b - d) / (2.0 * aa);
                            if amu[k] < x1 && x1 <= amu[j] {
                                tbmu[l] = x1;
                            }
                            if amu[k] < x2 && x2 <= amu[j] {
                                tbmu[l] = x2;
                            }
                        }
                    }
                    p[k] += slpe * (tbmu[l] - amu[k]);
                    amu[k] = tbmu[l];
                    area1 = 0.0;
                    aneed = dprob;
                    l += 1;
                } else {
                    area1 += area;
                    aneed -= area;
                    if l == 2 && area1 < aback {
                        tbmu[1] = amu[j];
                    }
                    if j >= npi {
                        break;
                    }
                    k += 1;
                    j += 1;
                }
            }
            tbmu[l] = amu[npi];
            area1 -= dprob;
            let test = 1.0f64 / 100000.0;
            if area1.abs() > test {
                pttab_area_msg(c, area1, e);
            }
        } else if int == 4 {
            //--int=4 -- lin-log interpolation
            let mut l = 2usize;
            let mut j = 2usize;
            let mut k = 1usize;
            let mut area1 = 0.0f64;
            let mut aneed = dprob;
            tbmu[1] = amu[1];
            loop {
                let b = log(p[j] / p[k]) / (amu[j] - amu[k]);
                let test = 1.0f64 / 10000.0;
                let area = if b.abs() < test {
                    p[k] * (amu[j] - amu[k])
                } else {
                    p[k] * (exp(b * (amu[j] - amu[k])) - 1.0) / b
                };
                if area > aneed && l < npt {
                    if b.abs() < test {
                        tbmu[l] = aneed / p[k] + amu[k];
                    } else {
                        tbmu[l] = log(1.0 + b * aneed / p[k]) / b + amu[k];
                    }
                    p[k] *= exp(b * (tbmu[l] - amu[k]));
                    amu[k] = tbmu[l];
                    area1 = 0.0;
                    aneed = dprob;
                    l += 1;
                } else {
                    area1 += area;
                    aneed -= area;
                    if l == 2 && area1 < aback {
                        tbmu[1] = amu[j];
                    }
                    if j >= npi {
                        break;
                    }
                    k += 1;
                    j += 1;
                }
            }
            tbmu[l] = amu[npi];
            area1 -= dprob;
            let test = 1.0f64 / 100000.0;
            if area1.abs() > test {
                pttab_area_msg(c, area1, e);
            }
        }

        //--the p(mu) values for a histogram
        let mcoars = self.mcoars as usize;
        for j in 1..=mcoars {
            pmu[j] = dprob / (tbmu[j + 1] - tbmu[j]);
        }
        let test = 1.0f64;
        if tbmu[npt] != test && c.mfh == 4 {
            so(c, "");
            so(
                c,
                &format!(
                    " ---message from pttab---last value of mu ne 1 at e={} for mt={}",
                    ep(e, 12, 4),
                    ffmt::i(c.mth, 3)
                ),
            );
        }
        pmu[npt] = pmu[npt - 1];

        //--write out mu-pmu pairs for equal probability bins.
        a[1] = t;
        a[2] = e;
        a[3] = lt as f64;
        a[4] = 0.0;
        if ltt == 3 {
            a[3] = intmu as f64;
            a[4] = nmu as f64;
        }
        a[5] = nr as f64;
        a[6] = npt as f64;
        a[7] = npt as f64;
        a[8] = 1.0;
        ibase = 8;
        for i in 1..=npt as i32 {
            a[2 * i - 1 + ibase] = sigfig(tbmu[i as usize], 7, 0);
            a[2 * i + ibase] = sigfig(pmu[i as usize], 7, 0);
        }
        nw = 2 * npt as i32 + ibase;
        c.tab1io(0, nout, 0, a, &mut nb, &mut nw);
        while nb != 0 {
            c.moreio(0, nout, 0, a, &mut nb, &mut nw);
        }
        let nxc = self.nxc;
        self.ncs[nxc] += 2 + (npt as i32 + 2) / 3;

        //--integrate the distribution with equal probability bins
        let mut dum = 0.0;
        summer(c, &tbmu, &pmu, npt as i32, 1, 2, &mut dum, e);
    }
}

/// `chekit`: convert some file 5 tables with nr=2 to nr=1.
fn chekit(c: &mut Ctx, a: &mut crate::farr::F, nw: &mut i32) {
    let zero = 0.0f64;
    let nbt1 = nint(a[7]);
    let int1 = nint(a[8]);
    let nbt2 = nint(a[9]);
    if nbt2 != nbt1 + 1 {
        c.error("chekit", "wrong type of nr=2 file 5 mt.", " ");
    }
    if int1 != 1 {
        c.error("chekit", "wrong type of nr=2 file 5 mt.", " ");
    }
    // pttab gives nw=0 here, so the Fortran reads a(0) and before:
    // that is not a valid table, and the result is this error
    if *nw < 5 || a[*nw] != zero || a[*nw - 1] != a[*nw - 3] || a[*nw - 2] != a[*nw - 4] {
        c.error("chekit", "wrong type of nr=2 file 5 mt.", " ");
    }
    a[6] -= 1.0;
    a[5] = 1.0;
    a[7] = a[6];
    *nw -= 4;
    let nwm = *nw - 1;
    for i in 9..=nwm {
        a[i] = a[i + 2];
    }
    a[*nw] = 0.0;
}

/// `summer`: integrate a lin-lin or log-lin tabulated angular
/// distribution (x and y keep the Fortran indices).
#[allow(clippy::too_many_arguments)]
fn summer(c: &mut Ctx, x: &[f64], y: &[f64], nopts: i32, jnt: i32, itype: i32, area: &mut f64, e: f64) {
    let test = 1.0e-4f64;
    *area = 0.0;
    for j in 2..=nopts as usize {
        let jj = j - 1;
        *area += c.gral(x[jj], y[jj], x[j], y[j], x[jj], x[j], jnt);
    }
    if (1.0 - *area).abs() > test {
        so(c, "");
        if itype != 2 {
            so(c, " ---message from summer---for distribution as per endf");
        } else {
            so(c, " ---message from summer---for distr with equal prob bins, ");
        }
        so(
            c,
            &format!(
                "      area={}  mat={}  mf={}  mt={}  e={}",
                ep(*area, 12, 5),
                ffmt::i(c.math, 4),
                ffmt::i(c.mfh, 2),
                ffmt::i(c.mth, 3),
                ep(e, 12, 5)
            ),
        );
    }
}

/// `fix6`: convert a section of file 6 with Legendre or tabulated
/// angular distributions to law 7 with 33 cosines (only the first nk
/// subsections).
fn fix6(c: &mut Ctx, nin: i32, nout: i32, nk: i32) {
    const NAMAX: i32 = 9000;
    let zero = 0.0f64;
    let mut a = RV::new(NAMAX as usize + SLACK);
    let mut amu = [0.0f64; 51];
    let mut p = vec![0.0f64; 70];
    let (mut nb, mut nw) = (0i32, 0i32);
    let mut acos = 0.0f64;

    //--start the conversion process
    let ndebug = 0;
    let ncos = 33;
    let mut dmu = 2.0f64;
    dmu /= (ncos - 1) as f64;
    for i in 1..=ncos {
        amu[i as usize] = -1.0 + (i - 1) as f64 * dmu;
    }
    c.contio(nin, 0, 0, &mut a.at(1), &mut nb, &mut nw);
    let awr = c.c2h;
    let lct = c.l2h;
    // force laboratory coordinate system
    a[4] = 1.0;
    a[5] = nk as f64;
    so(c, "");
    so(c, &format!(" converting mf=6, mt={} to law 7 format", ffmt::i(c.mth, 3)));
    if nk > 1 {
        so(c, &format!("{} neutron subsections found", ffmt::i(nk, 6)));
    }
    c.contio(0, nout, ndebug, &mut a.at(1), &mut nb, &mut nw);

    //--loop over the desired subsections
    let mut ik = 0;
    while ik < nk {
        ik += 1;
        c.tab1io(nin, 0, 0, &mut a.at(1), &mut nb, &mut nw);
        a[4] = 7.0;
        c.tab1io(0, nout, ndebug, &mut a.at(1), &mut nb, &mut nw);
        while nb != 0 {
            c.moreio(nin, nout, ndebug, &mut a.at(1), &mut nb, &mut nw);
        }
        c.tab2io(nin, 0, 0, &mut a.at(1), &mut nb, &mut nw);
        let lang = c.l1h;
        let lep = c.l2h;
        let ne = c.n2h;
        a[3] = 0.0;
        a[4] = 0.0;
        c.tab2io(0, nout, ndebug, &mut a.at(1), &mut nb, &mut nw);
        let l1 = 1;

        //--loop over incident energies
        for _i in 1..=ne {
            let mut l = l1;
            c.listio(nin, 0, 0, &mut a.at(l), &mut nb, &mut nw);
            l += nw;
            while nb != 0 {
                if l > NAMAX {
                    c.error("fix6", "storage exceeded", " ");
                }
                c.moreio(nin, 0, 0, &mut a.at(l), &mut nb, &mut nw);
                l += nw;
            }
            let l2 = l;
            let ein = a[l1 + 1];
            let nep = nint(a[l1 + 5]);
            nw = nint(a[l1 + 4]);
            let ncyc = nw / nep;
            let nl = ncyc - 1;
            let mut nmu = ncos;
            if nl == 1 {
                nmu = 2;
            }

            //--write the tab2 for the cosine grid
            a[l2] = 0.0;
            a[l2 + 1] = a[l1 + 1];
            a[l2 + 2] = 0.0;
            a[l2 + 3] = 0.0;
            a[l2 + 4] = 1.0;
            a[l2 + 5] = nmu as f64;
            a[l2 + 6] = nmu as f64;
            a[l2 + 7] = 2.0;
            nw = 8;
            c.tab2io(0, nout, ndebug, &mut a.at(l2), &mut nb, &mut nw);

            //--loop over the cosines for law 7
            for imu in 1..=nmu {
                if nl == 1 {
                    if imu == 1 {
                        acos = -1.0;
                    }
                    if imu == 2 {
                        acos = 1.0;
                    }
                } else {
                    acos = amu[imu as usize];
                }

                //--reconstruct the energy distribution for this cosine
                a[l2] = 0.0;
                a[l2 + 1] = acos;
                a[l2 + 2] = 0.0;
                a[l2 + 3] = 0.0;
                a[l2 + 4] = 1.0;
                a[l2 + 5] = nep as f64;
                a[l2 + 6] = nep as f64;
                a[l2 + 7] = lep as f64;
                let mut j = l2 + 8;
                let mut iep = 0;
                loop {
                    iep += 1;
                    let ep = a[l1 + 6 + ncyc * (iep - 1)];
                    let mut csn = acos;
                    let mut elb = ep;
                    let mut drv = 1.0f64;
                    if lct != 1 {
                        let aw1 = awr + 1.0;
                        let mut clb = csn;
                        // minimum lab cosine (= zero particle energy in cm)
                        let mut cmn = -1.0f64;
                        let mut qq = 1.0 - aw1 * aw1 * ep / ein;
                        if qq > zero {
                            cmn = sqrt(qq);
                        }
                        if clb < cmn {
                            clb = cmn;
                            // zero distribution when far outside
                            // valid cosine range
                            if imu < nmu && amu[(imu + 1) as usize] <= cmn {
                                drv = 0.0;
                            }
                        }
                        // outgoing particle energy in the laboratory system
                        qq = ep - ein * (1.0 - clb * clb) / (aw1 * aw1);
                        if qq < zero {
                            qq = 0.0;
                        }
                        elb = clb * sqrt(ein) / aw1 + sqrt(qq);
                        elb *= elb;
                        // calculate corresponding cosine in the cm system
                        if ep > zero {
                            csn = clb * sqrt(elb / ep) - sqrt(ein / ep) / aw1;
                        }
                        // check the limits
                        qq = -1.0;
                        if csn < qq {
                            csn = qq;
                        }
                        qq = 1.0;
                        if csn > qq {
                            csn = qq;
                        }
                        // include jacobian for cm-to-lab transformation
                        if ep != zero {
                            drv *= sqrt(elb / ep);
                        }
                    }
                    let mut fmu = 0.0f64;
                    if lang <= 10 {
                        // the probability from Legendre polynomials
                        legndr(csn, &mut p, nl);
                        for ll in 1..=nl {
                            fmu += (2 * ll - 1) as f64 * p[(ll - 1) as usize]
                                * a[l1 + 6 + ncyc * (iep - 1) + ll]
                                / 2.0;
                        }
                    } else {
                        // the probability from the pointwise representation
                        let mmu = (ncyc - 1) / 2;
                        for kmu in 1..=mmu - 1 {
                            let ll = l1 + 5 + 2 * kmu + ncyc * (iep - 1);
                            if csn >= a[ll] && csn <= a[ll + 2] {
                                c.terp1(a[ll], a[ll + 1], a[ll + 2], a[ll + 3], csn, &mut fmu, lang - 10);
                            }
                        }
                    }
                    if j <= l2 + 8 || elb > a[j - 2] {
                        a[j] = elb;
                        a[j + 1] = fmu * drv;
                        j += 2;
                    }
                    if j >= NAMAX - 1 {
                        c.error("fix6", "storage in a exceeded", " ");
                    }
                    if iep == nep {
                        break;
                    }
                }
                let mut nnep = (j - (l2 + 8)) / 2;
                if nnep == 1 {
                    a[l2 + 10] = 2.0 * a[l2 + 8];
                    a[l2 + 11] = 0.0;
                    nnep = 2;
                }
                a[l2 + 5] = nnep as f64;
                a[l2 + 6] = nnep as f64;
                let mut j2 = l2;
                c.tab1io(0, nout, ndebug, &mut a.at(j2), &mut nb, &mut nw);
                while nb != 0 {
                    j2 += nw;
                    c.moreio(0, nout, ndebug, &mut a.at(j2), &mut nb, &mut nw);
                }
            }
        }
    }

    //--finished with this section
    c.tosend(nin, nout, ndebug, &mut a.at(1));
}

impl Fe {
    /// Swap the two grid units `iold` and `inew`.
    fn swap_old_new(&mut self) {
        std::mem::swap(&mut self.iold, &mut self.inew);
    }

    /// `gamsum`: sum all the photon production cross sections (mf12 or
    /// mf16 times mf3, or mf13) on the union grid, and write the sum as
    /// mf13, mt1.
    fn gamsum(&mut self, c: &mut Ctx, npend: i32, nout: i32, nf12c: i32, matd: i32, iopp: i32) {
        const NBUF: i32 = 1000;
        let eps = 1.0e-10f64;
        let (mut nb, mut nw) = (0i32, 0i32);

        //--set up units and storage
        c.repoz(nf12c);
        let mut bufo = vec![0.0f64; NBUF as usize];
        let mut bufn = vec![0.0f64; NBUF as usize];
        let nwscr = 2 * (c.npage + 50);
        let mut scr = RV::new(nwscr as usize + SLACK);
        let nwscr2 = c.npage + 50;
        let mut scr2 = RV::new(nwscr2 as usize + SLACK);
        let jscr = 1 + c.npage + 50;
        let mut nin = npend;
        self.nscr = 13;
        let mut cc = [0.0f64; 2];

        //--use the energy grid from unionx
        self.swap_old_new();
        let mut jt = 1;
        let mut j = 0;
        while jt > 0 {
            j += 1;
            c.finda(j, &mut cc, 2, self.inew, &mut bufn, NBUF);
            cc[1] = 0.0;
            jt = j;
            if cc[0] >= (1.0 - eps) * self.elast {
                jt = -j;
            }
            c.loada(jt, &cc, 2, self.iold, &mut bufo, NBUF);
        }
        let nen = j;
        let mut kw = 0;

        //--sum all reactions found in mf12, mf16, or mf13.
        let mut mfd = 3;
        c.repoz(nf12c);
        c.tpidio(nf12c, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        let mut i16 = 0;
        let mut ntape = 0;
        let mut nsave = 0;
        let mut nk = 0;
        let mut l = 1;
        let mut ntemp = 0;
        let mut mtd = 0;
        let mut mtx = 0;
        let (mut e, mut enxt, mut x, mut thresh, mut y, mut enext) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let (mut jdis, mut idis) = (0i32, 0i32);
        if self.mf1x[1] == 0 && iopp != 0 {
            so(c, "");
            so(c, " message from gamsum---file 12 not found.");
        }
        let mut lab = 240;
        if self.mf1x[1] != 0 {
            c.findf(matd, 12, 0, nf12c);
            lab = 150;
        }
        loop {
            match lab {
                150 => {
                    c.contio(nf12c, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    if c.mfh == 16 {
                        i16 = 1;
                    }
                    if c.mfh == 0 {
                        lab = 240;
                        continue;
                    }
                    if c.mth == 0 {
                        continue;
                    }
                    if c.mfh == 12 && c.mth == 460 {
                        c.tosend(nf12c, 0, 0, &mut scr.at(1));
                        continue;
                    }
                    nk = c.n1h;
                    if iopp > 0 {
                        self.ntrpp += nk;
                    }
                    mtd = c.mth;
                    mtx = c.mth;
                    if c.mth == 3 {
                        mtd = 1;
                    }
                    lab = 160;
                }
                160 => {
                    c.findf(matd, mfd, mtd, nin);
                    lab = 170;
                }
                170 => {
                    c.contio(nin, 0, ntape, &mut scr.at(1), &mut nb, &mut nw);
                    if c.mfh == 0 || c.mfh > 13 {
                        lab = 245;
                        continue;
                    }
                    let mut ik = 0;
                    e = 0.0;
                    if mfd == 13 {
                        nk = c.n1h;
                        if iopp > 0 {
                            self.ntrpp += nk;
                        }
                        mtd = c.mth;
                    } else {
                        c.gety1(e, &mut enxt, &mut jdis, &mut x, nf12c, &mut scr.at(1));
                    }
                    let mut jscr2 = 0;
                    let mut idone = 0;
                    let mut jw = 0;
                    let mut k = 0;
                    let mut kk = 0;
                    while idone == 0 {
                        c.gety2(e, &mut thresh, &mut idis, &mut y, nin, &mut scr.at(jscr));
                        if iopp != 0 {
                            jw = 0;
                            k = 0;
                            kk = 0;
                            scr2[1] = scr[l];
                            scr2[2] = scr[l + 1];
                            scr2[3] = scr[l + 2];
                            scr2[4] = scr[l + 3];
                            scr2[5] = 1.0;
                            scr2[6] = 0.0;
                            scr2[7] = 0.0;
                            scr2[8] = 2.0;
                            jscr2 = 7;
                        }
                        for i in 1..=nen {
                            c.finda(i, &mut cc, 2, self.iold, &mut bufo, NBUF);
                            if cc[0] >= (1.0 - eps) * thresh {
                                e = cc[0];
                                if i == 1 {
                                    e *= 1.0 + eps;
                                }
                                if i == nen {
                                    e *= 1.0 - eps;
                                }
                                if mfd == 3 {
                                    c.gety1(e, &mut enxt, &mut jdis, &mut x, nf12c, &mut scr.at(1));
                                }
                                c.gety2(e, &mut enext, &mut idis, &mut y, nin, &mut scr.at(jscr));
                                if i > 1 && e < thresh * (1.0 + eps) {
                                    y = 0.0;
                                }
                                if mfd != 13 {
                                    if mtd == 2 {
                                        cc[1] -= x * y;
                                    }
                                    if mtd != 2 {
                                        cc[1] += x * y;
                                    }
                                } else {
                                    if nk == 1 || ik != 0 {
                                        cc[1] += y;
                                    }
                                    if iopp != 0 {
                                        y = sigfig(y, 7, 0);
                                        k += 1;
                                        kk += 1;
                                        scr2[jscr2 + 2 * kk] = cc[0];
                                        scr2[jscr2 + 1 + 2 * kk] = y;
                                        if 2 * kk >= c.npage || (i >= nen && jw != 0) {
                                            jw += 1;
                                            kw += 1;
                                            nw = 2 * kk;
                                            if jw == 1 {
                                                nw += 8;
                                            }
                                            let mut r = RecW::new();
                                            r.i(nw);
                                            r.rs(&scr2.0[..nw as usize]);
                                            c.io.write_rec(ntemp, r);
                                            kk = 0;
                                            jscr2 = -1;
                                        }
                                    }
                                }
                            }
                            let mut it = i;
                            if i == nen {
                                it = -it;
                            }
                            c.loada(it, &cc, 2, self.inew, &mut bufn, NBUF);
                        }
                        if mfd != 13 || iopp != 1 {
                            c.tosend(nf12c, 0, 0, &mut scr.at(1));
                            idone = 1;
                        } else {
                            if jw != 0 {
                                c.repoz(-ntemp);
                                read_temp(c, ntemp, &mut scr2);
                            }
                            scr2[6] = k as f64;
                            scr2[7] = k as f64;
                            c.math = matd;
                            c.mfh = 13;
                            c.mth = mtd;
                            c.tab1io(0, 0, self.nscr, &mut scr2.at(1), &mut nb, &mut nw);
                            while nb != 0 {
                                read_temp(c, ntemp, &mut scr2);
                                c.moreio(0, 0, self.nscr, &mut scr2.at(1), &mut nb, &mut nw);
                            }
                            c.repoz(-ntemp);
                            if nk == 1 {
                                idone = 1;
                            } else {
                                ik += 1;
                                if ik == nk + 1 {
                                    idone = 1;
                                } else {
                                    self.swap_old_new();
                                    e = 0.0;
                                }
                            }
                        }
                    }
                    c.tosend(nin, 0, ntape, &mut scr.at(1));
                    self.swap_old_new();
                    if mfd == 13 {
                        lab = 170;
                    } else if mtx == 3 && mtd == 1 {
                        lab = 235;
                    } else {
                        lab = 150;
                    }
                }
                235 => {
                    mtd = 2;
                    c.findf(matd, 12, mtx, nf12c);
                    c.contio(nf12c, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    lab = 160;
                }
                //--finished with file 12.  check for mf16.
                240 => {
                    if i16 == 1 || self.n16 == 0 {
                        lab = 242;
                    } else {
                        c.findf(matd, 16, 0, nf12c);
                        lab = 150;
                    }
                }
                //--read and add file 13 using same loop
                242 => {
                    if self.mf1x[2] == 0 {
                        lab = 245;
                        continue;
                    }
                    mfd = 13;
                    mtd = 0;
                    if iopp == 0 {
                        lab = 160;
                        continue;
                    }
                    self.nscr = 13;
                    if nout < 0 {
                        self.nscr = -self.nscr;
                    }
                    c.openz(self.nscr, 1);
                    c.repoz(self.nscr);
                    ntemp = 18;
                    c.openz(-ntemp, 1);
                    c.repoz(-ntemp);
                    c.nsc = 0;
                    ntape = self.nscr;
                    nsave = nin;
                    nin = nf12c;
                    l = jscr;
                    lab = 160;
                }
                _ => break,
            }
        }

        // copy file 12 from nf12c to nout
        if self.mf1x[1] != 0 {
            c.repoz(nf12c);
            c.findf(matd, 12, 0, nf12c);
            c.contio(nf12c, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
            c.tofend(nf12c, nout, 0, &mut scr.at(1));
        }
        if self.mf1x[2] != 0 {
            let _ = nsave;
        }
        if kw > 0 {
            c.closz(-ntemp);
        }

        //--write new mf13, mt1 on nout
        c.math = matd;
        c.mfh = 13;
        c.mth = 1;
        self.add_xc(c, "gamsum", "exceeded storage in dictionary.", 13, 1);
        scr[1] = self.za;
        scr[2] = self.awr;
        scr[3] = 0.0;
        scr[4] = 0.0;
        scr[5] = 1.0;
        scr[6] = 0.0;
        c.contio(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
        scr[1] = 0.0;
        scr[2] = 0.0;
        scr[3] = 0.0;
        scr[4] = 0.0;
        scr[5] = 1.0;
        scr[6] = nen as f64;
        scr[7] = nen as f64;
        scr[8] = 2.0;
        let mut j = 8;
        for i in 1..=nen {
            c.finda(i, &mut cc, 2, self.iold, &mut bufo, NBUF);
            j += 2;
            scr[j - 1] = cc[0];
            scr[j] = sigfig(cc[1], 7, 0);
            if i > c.npage / 2 {
                if j == c.npage || i == nen {
                    c.moreio(0, nout, 0, &mut scr.at(1), &mut nb, &mut j);
                    j = 0;
                }
            } else if i >= c.npage / 2 || i == nen {
                c.tab1io(0, nout, 0, &mut scr.at(1), &mut nb, &mut j);
                j = 0;
            }
        }
        c.asend(nout, 0);
        if self.mf1x[2] == 0 {
            c.afend(nout, 0);
        }
        if self.mf1x[2] != 0 {
            // copy file 13 from nscr to nout
            c.afend(0, self.nscr);
            c.repoz(self.nscr);
            c.contio(self.nscr, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
            c.tofend(self.nscr, nout, 0, &mut scr.at(1));
            c.closz(self.nscr);
        }
        c.closz(-self.iold);
        c.closz(-self.inew);
        c.repoz(nf12c);
    }
}

/// `read(ntemp) nw,(scr2(ii),ii=1,nw)`
fn read_temp(c: &mut Ctx, ntemp: i32, scr2: &mut RV) {
    let rec = c.io.read_rec(ntemp.abs());
    let mut r = RecR { b: &rec, off: 0 };
    let nw2 = r.i();
    r.rs(&mut scr2.0[..nw2.max(0) as usize]);
}

impl Fe {
    /// `gamout`: write files 14 and 15. Multigroup photon data, when
    /// there are some, give an isotropic mf14/mt1 and an mf15/mt1 with
    /// equally probable photon energies (law lf=3). The ENDF mf14
    /// angular data go to equally probable bins; the ENDF mf15 and the
    /// converted mf16 are copied.
    #[allow(clippy::too_many_arguments)]
    fn gamout(&mut self, c: &mut Ctx, fc: &mut Fc, ngend: i32, nendf: i32, nout: i32, nf12c: i32, matd: i32) {
        let elo = 1.0e-5f64;
        let ehi = 2.0e7f64;
        let zero = 0.0f64;
        let (mut nb, mut nw) = (0i32, 0i32);
        let nin = ngend;

        //--set up storage
        let nbin = fc.nbinp;
        let nbinp1 = nbin + 1;
        let nbinp6 = nbin + 6;
        let mut egn = RV::new(241 + SLACK);
        let mut egg = RV::new(151 + SLACK);
        let nwamax = 3 * c.npage + 50;
        let mut scr = RV::new(nwamax as usize + SLACK);
        let nsmax = 5000;
        let mut sig = RV::new(nsmax as usize + SLACK);
        let mut ee = RV::new(0);
        let mut eb = RV::new(0);
        let mut ngg = 0;
        let mut nggp1 = 0;

        //--write the isotropic mf14/mt1 for the multigroup photons
        if nin != 0 {
            scr[1] = self.za;
            scr[2] = self.awr;
            scr[3] = 1.0;
            scr[4] = 0.0;
            scr[5] = 1.0;
            scr[6] = 0.0;
            c.math = matd;
            c.mfh = 14;
            c.mth = 1;
            c.contio(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
            self.nxc += 1;
            let nxc = self.nxc;
            self.mfs[nxc] = 14;
            self.mts[nxc] = 1;
            self.ncs[nxc] = 1;
            c.asend(nout, 0);
        }

        if !(self.mf1x[1] == 0 && self.mf1x[2] == 0) {
            //--convert the endf mf14 distributions to equal-prob bins
            c.findf(matd, 14, 0, nf12c);
            c.mfh = 14;
            while c.mfh != 0 {
                c.contio(nf12c, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                if c.mfh != 0 {
                    let li = nint(scr[3]);
                    if li != 0 {
                        // this entire reaction is isotropic
                        c.tosend(nf12c, nout, 0, &mut scr.at(1));
                    } else {
                        // this reaction contains anisotropic photons
                        let ltt = nint(scr[4]);
                        let nk = nint(scr[5]);
                        let ni = nint(scr[6]);
                        for ik in 1..=nk {
                            if ik <= ni {
                                // this subsection is isotropic
                                c.contio(nf12c, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                            } else {
                                // this subsection is anisotropic.  convert it.
                                c.tab2io(nf12c, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                                let ne = nint(scr[6]);
                                for _ie in 1..=ne {
                                    if ltt != 2 {
                                        c.listio(nf12c, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                                        self.ptleg(c, nout, &mut scr.at(1));
                                    } else {
                                        c.tab1io(nf12c, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                                        let mut now = 1 + nw;
                                        while nb != 0 {
                                            c.moreio(nf12c, 0, 0, &mut scr.at(now), &mut nb, &mut nw);
                                            now += nw;
                                        }
                                        self.pttab(c, ltt, &mut scr.at(1), nout);
                                    }
                                }
                            }
                        }
                        c.contio(nf12c, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                        if c.mth != 0 {
                            c.error("gamout", "expected send card while reading mf14", " ");
                        }
                    }
                }
            }

            //--check for multigroup mf15 data
            let n15 = self.mf1x[3];
            if nin != 0 {
                let ip = 1;
                //--find desired material on input tape.
                c.repoz(nin);
                c.tpidio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                let mut ig = 0;
                let mut ngn = 1;
                let (mut nl, mut nz, mut ng) = (0, 0, 0);
                let mut lab = 110;
                loop {
                    match lab {
                        110 => {
                            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                            if c.math == 1 {
                                continue;
                            }
                            if c.math == -1 {
                                c.error("gamout", "mat not found.", " ");
                            }
                            if c.math == matd {
                                lab = 116;
                            } else {
                                c.tomend(nin, 0, 0, &mut scr.at(1));
                            }
                        }
                        //--process all photon production sections.
                        115 => {
                            if ig < ngn {
                                lab = 120;
                                continue;
                            }
                            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                            if c.math == 0 {
                                break;
                            }
                            if c.mfh == 0 || c.mth == 0 {
                                continue;
                            }
                            lab = 116;
                        }
                        116 => {
                            nl = c.l1h;
                            nz = c.l2h;
                            ng = c.n2h;
                            lab = 120;
                        }
                        _ => {
                            c.listio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                            let ng2 = c.l1h;
                            let ig2lo = c.l2h;
                            nw = c.n1h;
                            ig = c.n2h;
                            let mut nwa = nw + 1;
                            let lz = 6;
                            while nb != 0 {
                                c.moreio(nin, 0, 0, &mut scr.at(nwa), &mut nb, &mut nw);
                                nwa += nw;
                                if nwa > nwamax {
                                    c.error("gamout", "storage in a exceeded", " ");
                                }
                            }

                            //--store information from header record.
                            if c.mfh == 1 {
                                let mut ibase = lz + ng + nz;
                                ngn = ng2;
                                ngg = ig2lo;
                                if ngg == 0 {
                                    c.error("gamout", "no gamma groups on ngend.", " ");
                                }
                                if ngn * ngg > nsmax {
                                    c.error("gamout", "storage in sig exceeded.", " ");
                                }
                                let ngnp1 = ngn + 1;
                                for i in 1..=ngnp1 {
                                    egn[i] = scr[i + ibase];
                                }
                                ibase += ngnp1;
                                nggp1 = ngg + 1;
                                for i in 1..=nggp1 {
                                    egg[i] = scr[i + ibase];
                                }
                                ig = ngn;
                                ee = RV::new(nbinp1 as usize + 1);
                                eb = RV::new(nbinp1 as usize + 1);

                            //--sum all gamma production matrices.
                            } else if c.mfh == 16 || c.mfh == 17 {
                                let jg = ig - 1;
                                if jg > 0 {
                                    for i in 2..=ng2 {
                                        let jpos = ig2lo + i - 2;
                                        if jpos >= 1 && jpos <= ngg {
                                            let loca = lz + ip + nl * nz * (i - 1);
                                            let locs = jpos + ngg * jg;
                                            if locs > nsmax {
                                                c.error("gamout", "exceeded size of sig array", " ");
                                            }
                                            sig[locs] += scr[loca];
                                        }
                                    }
                                }
                            }
                            lab = 115;
                        }
                    }
                }

                //--compute break energies and equal probability bins.
                let iabase = 13 + nbinp6;
                let mut ia = iabase;
                ee[1] = egg[1];
                for ign in 1..=ngn {
                    let mut sum = 0.0f64;
                    let jpos = ngg * (ign - 1);
                    let mut jgghi = 1;
                    for jgg in 1..=ngg {
                        let locs = jgg + jpos;
                        sum += sig[locs];
                        if sig[locs] != zero {
                            jgghi = jgg;
                        }
                    }
                    if sum == zero {
                        // if no photons for this group, set all eb to zero.
                        for jb in 1..=nbin {
                            eb[jb] = 0.0;
                        }
                    } else {
                        let sumn = sum / nbin as f64;
                        let rsumn = 1.0 / sumn;
                        let mut jgg = 1;
                        let mut elast = ee[1];
                        for jb in 2..=nbinp1 {
                            let mut r = sumn;
                            let mut s = 0.0f64;
                            loop {
                                let locs = jgg + jpos;
                                let dist = sig[locs] / (egg[jgg + 1] - egg[jgg]);
                                if jgg == jgghi || !((dist * (egg[jgg + 1] - elast)) < r) {
                                    ee[jb] = elast + r / dist;
                                    eb[jb - 1] = rsumn * (s + dist * (ee[jb] * ee[jb] - elast * elast) / 2.0);
                                    elast = ee[jb];
                                    break;
                                }
                                r -= dist * (egg[jgg + 1] - elast);
                                s += dist * (egg[jgg + 1] * egg[jgg + 1] - elast * elast) / 2.0;
                                elast = egg[jgg + 1];
                                jgg += 1;
                            }
                        }
                        ee[nbinp1] = egg[nggp1];
                        for jb in 1..=nbin {
                            eb[jb] = sigfig(eb[jb], 7, 0);
                        }
                    }
                    // save new array in list record format.
                    scr[ia + 1] = 0.0;
                    scr[ia + 2] = egn[ign];
                    scr[ia + 3] = 0.0;
                    scr[ia + 4] = 0.0;
                    scr[ia + 5] = nbin as f64;
                    scr[ia + 6] = 0.0;
                    ia += 6;
                    for jb in 1..=nbin {
                        ia += 1;
                        if ia > nwamax {
                            c.error("gamout", "storage in a exceeded.", " ");
                        }
                        scr[ia] = eb[jb];
                    }
                }

                //--write file 15, mt 1
                c.mfh = 15;
                c.mth = 1;
                c.math = matd;
                scr[1] = self.za;
                scr[2] = self.awr;
                scr[3] = 0.0;
                scr[4] = 0.0;
                scr[5] = 1.0;
                scr[6] = 0.0;
                nw = 6;
                c.contio(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                let mut ncds = 1;
                for (i, v) in [0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, elo, 1.0, ehi, 1.0].iter().enumerate() {
                    scr[i as i32 + 1] = *v;
                }
                nw = 12;
                c.tab1io(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                ncds += 3;
                scr[1] = 0.0;
                scr[2] = 0.0;
                scr[3] = 0.0;
                scr[4] = 0.0;
                scr[5] = 1.0;
                scr[6] = ngn as f64;
                scr[7] = ngn as f64;
                scr[8] = 1.0;
                nw = 8;
                c.tab2io(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                ncds += 2;
                ia = iabase;
                for _n in 1..=ngn {
                    for jb in 1..=nbinp6 {
                        ia += 1;
                        scr[jb] = scr[ia];
                    }
                    nw = nbinp6;
                    c.listio(0, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                    ncds += 1 + (nbin + 5) / 6;
                }
                self.nxc += 1;
                let nxc = self.nxc;
                self.mfs[nxc] = c.mfh;
                self.mts[nxc] = c.mth;
                self.ncs[nxc] = ncds;
                self.mf1x[3] += 1;
                c.asend(nout, 0);
            }

            //--copy the endf mf15 data
            if n15 != 0 {
                c.findf(matd, 15, 0, nendf);
                c.contio(nendf, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
                c.tofend(nendf, nout, 0, &mut scr.at(1));
            }
        }

        //--copy the mf16 data derived from the endf mf6, if any
        if self.n16 != 0 {
            c.findf(matd, 16, 0, nf12c);
            c.contio(nf12c, nout, 0, &mut scr.at(1), &mut nb, &mut nw);
            c.tofend(nf12c, nout, 0, &mut scr.at(1));
        }

        //--the gamma angle and energy distributions are ready
        c.amend(nout, 0);
        c.atend(nout, 0);
    }
}

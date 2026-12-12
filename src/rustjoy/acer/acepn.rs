//! `acepn`: ACE photonuclear data (`iopt=5`), the photonuclear fix path
//! and its plots.

use super::acecm::{ascle, ascll, bachaa, eavl, fix, len_trim, mtname, ptleg2, pttab2, NXSS};
use super::acedo::{write_ints, write_izaw};
use super::{rd_a, rd_f, rd_i, wr_chars, Acer};
use crate::endf::Ctx;
use crate::farr::RV;
use crate::ffmt;
use crate::fio::{fatal_runtime, RecW};
use crate::fmath::{exp, nint, powc, sqrt};
use crate::mathm::erfc;
use crate::util::physics::{AMASSN, AMU, CLIGHT, EV, PI};
use crate::util::{dater, sigfig};

/// The module variables of `acepn` (they keep their values from one ACER
/// run to the next).
pub struct Phn {
    hz: String,
    hd: String,
    hm: String,
    aw0: f64,
    tz: f64,
    // nxs block
    lxs: i32,
    za: i32,
    nes: i32,
    ntr: i32,
    ntype: i32,
    npixs: i32,
    neixs: i32,
    ignored: i32,
    is: i32,
    iz: i32,
    ia: i32,
    nxsd: [i32; 4],
    tvn: i32,
    // jxs block
    esz: i32,
    tot: i32,
    non: i32,
    els: i32,
    thn: i32,
    mtr: i32,
    lqr: i32,
    lsig: i32,
    sig: i32,
    ixsa: i32,
    ixs: i32,
    jxsd: [i32; 21],
}

impl Phn {
    pub fn new() -> Phn {
        Phn {
            // an unset module variable: gfortran gives zero bytes
            hz: "\0".repeat(13),
            hd: "\0".repeat(10),
            hm: "\0".repeat(10),
            aw0: 0.0,
            tz: 0.0,
            lxs: 0,
            za: 0,
            nes: 0,
            ntr: 0,
            ntype: 0,
            npixs: 0,
            neixs: 0,
            ignored: 0,
            is: 0,
            iz: 0,
            ia: 0,
            nxsd: [0; 4],
            tvn: 0,
            esz: 0,
            tot: 0,
            non: 0,
            els: 0,
            thn: 0,
            mtr: 0,
            lqr: 0,
            lsig: 0,
            sig: 0,
            ixsa: 0,
            ixs: 0,
            jxsd: [0; 21],
        }
    }

    /// The 48 integers of the nxs and jxs blocks, in file order.
    fn ints(&self) -> Vec<i32> {
        let mut v = vec![
            self.lxs, self.za, self.nes, self.ntr, self.ntype, self.npixs, self.neixs, self.ignored, self.is, self.iz,
            self.ia,
        ];
        v.extend_from_slice(&self.nxsd);
        v.push(self.tvn);
        v.extend_from_slice(&[
            self.esz, self.tot, self.non, self.els, self.thn, self.mtr, self.lqr, self.lsig, self.sig, self.ixsa,
            self.ixs,
        ]);
        v.extend_from_slice(&self.jxsd);
        v
    }

    fn set_ints(&mut self, v: &[i32]) {
        self.lxs = v[0];
        self.za = v[1];
        self.nes = v[2];
        self.ntr = v[3];
        self.ntype = v[4];
        self.npixs = v[5];
        self.neixs = v[6];
        self.ignored = v[7];
        self.is = v[8];
        self.iz = v[9];
        self.ia = v[10];
        self.nxsd.copy_from_slice(&v[11..15]);
        self.tvn = v[15];
        self.esz = v[16];
        self.tot = v[17];
        self.non = v[18];
        self.els = v[19];
        self.thn = v[20];
        self.mtr = v[21];
        self.lqr = v[22];
        self.lsig = v[23];
        self.sig = v[24];
        self.ixsa = v[25];
        self.ixs = v[26];
        self.jxsd.copy_from_slice(&v[27..48]);
    }
}

impl Default for Phn {
    fn default() -> Self {
        Phn::new()
    }
}

/// The neutron yield of a reaction that has no File 6 yield (by MT).
fn mt_yield(mth: i32) -> f64 {
    let mut y = 1.0;
    if mth == 11
        || mth == 16
        || mth == 24
        || mth == 30
        || mth == 41
        || mth == 154
        || mth == 159
        || mth == 176
        || mth == 190
        || (875..=891).contains(&mth)
    {
        y = 2.0;
    } else if mth == 17
        || mth == 25
        || mth == 42
        || mth == 157
        || mth == 172
        || mth == 177
        || mth == 179
        || (181..=199).contains(&mth)
    {
        y = 3.0;
    } else if mth == 37
        || mth == 156
        || mth == 165
        || mth == 169
        || mth == 173
        || mth == 178
        || (194..=196).contains(&mth)
    {
        y = 4.0;
    } else if mth == 152 || mth == 162 || mth == 166 || mth == 170 || mth == 174 || mth == 200 {
        y = 5.0;
    } else if mth == 153 || mth == 163 || mth == 167 || mth == 171 || mth == 175 {
        y = 6.0;
    } else if mth == 160 || mth == 164 || mth == 168 {
        y = 7.0;
    } else if mth == 161 {
        y = 8.0;
    }
    y
}

/// `copynubar`: put the nubar table in place of the yield in `scr`.
fn copynubar(scr: &mut RV, fnubar: &RV, jscr: &mut i32) {
    let nrr = nint(fnubar[5]);
    let npp = nint(fnubar[6]);
    scr[5] = nrr as f64;
    scr[6] = npp as f64;
    for ii in 1..=nrr {
        scr[5 + 2 * ii] = fnubar[5 + 2 * ii];
        scr[6 + 2 * ii] = fnubar[6 + 2 * ii];
    }
    for ii in 1..=npp {
        scr[5 + 2 * nrr + 2 * ii] = fnubar[5 + 2 * nrr + 2 * ii];
        scr[6 + 2 * nrr + 2 * ii] = fnubar[6 + 2 * nrr + 2 * ii];
    }
    *jscr = 6 + 2 * nrr + 2 * npp + 1;
}

/// Read a TAB1 record and its continuation pages into `scr` at 1; return
/// the index after it (`jscr`).
fn tab1_more(c: &mut Ctx, nin: i32, scr: &mut RV) -> i32 {
    let (mut nb, mut nw) = (0, 0);
    c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
    let mut jscr = 1 + nw;
    while nb != 0 {
        c.moreio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
        jscr += nw;
    }
    jscr
}

/// Read a LIST record and its continuation pages into `scr` at `ll`;
/// return the index after it.
fn list_more(c: &mut Ctx, nin: i32, scr: &mut RV, mut ll: i32) -> i32 {
    let (mut nb, mut nw) = (0, 0);
    c.listio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
    ll += nw;
    while nb != 0 {
        c.moreio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
        ll += nw;
    }
    ll
}

/// The format `(12x,'<label>',<pad>x,1p,<n1>e14.6/(12x,7e14.6))`: the
/// first line holds n1 values, the next ones 7. With exactly n1 values
/// the `/` still ends the record: an empty line follows.
fn e_lines(label: &str, pad: usize, n1: usize, vals: &[f64]) -> String {
    let mut s = format!("{}{}", " ".repeat(12), label);
    if vals.is_empty() {
        return s;
    }
    s.push_str(&" ".repeat(pad));
    for v in vals.iter().take(n1) {
        s.push_str(&ffmt::e1p(*v, 14, 6));
    }
    if vals.len() >= n1 {
        s.push('\n');
        let rest = &vals[n1..];
        if !rest.is_empty() {
            let mut first = true;
            for ch in rest.chunks(7) {
                if !first {
                    s.push('\n');
                }
                first = false;
                s.push_str(&" ".repeat(12));
                for v in ch {
                    s.push_str(&ffmt::e1p(*v, 14, 6));
                }
            }
        }
    }
    s
}

/// The format `(12x,'<label>',20i5)` (it starts again on a new line after
/// 20 values).
fn i5_lines(label: &str, vals: &[i32]) -> String {
    let mut s = String::new();
    for (k, ch) in vals.chunks(20).enumerate() {
        if k > 0 {
            s.push('\n');
        }
        s.push_str(&" ".repeat(12));
        s.push_str(label);
        for v in ch {
            s.push_str(&ffmt::i(*v, 5));
        }
    }
    s
}

const EMEV: f64 = 1.0e6;

/// The law 33 block for a File 6 law 2 or law 4 subsection: the
/// energy range comes from the yield TAB1 at `scr(1)`.
#[allow(clippy::too_many_arguments)]
fn law33(xss: &mut RV, scr: &RV, nex: &mut i32, dlwp: i32, last: i32, q: f64, awr: f64, awp: f64) {
    let emev = EMEV;
    let n0 = *nex;
    xss[n0] = 0.0;
    xss[n0 + 1] = 2.0;
    let nnr = nint(scr[5]);
    let nnp = nint(scr[6]);
    xss[n0 + 2] = sigfig(scr[7 + 2 * nnr] / emev, 7, 0);
    xss[n0 + 3] = sigfig(scr[5 + 2 * nnr + 2 * nnp] / emev, 7, 0);
    xss[n0 + 4] = 1.0;
    xss[n0 + 5] = 1.0;
    *nex = n0 + 2 + 2 * 2;
    xss[last + 2] = (*nex - dlwp + 1) as f64;
    xss[*nex] = sigfig(-q, 7, 0);
    xss[*nex + 1] = sigfig((awr - awp) / awr, 7, 0);
    *nex += 2;
}

impl Acer {
    /// `acephn`: prepare ACE photo-nuclear files.
    pub fn acephn(
        &mut self,
        c: &mut Ctx,
        xss: &mut RV,
        nendf: i32,
        npend: i32,
        nace: i32,
        ndir: i32,
        matd: i32,
        iprint: i32,
        mcnpx: i32,
        ityp: i32,
        suff: f64,
        izn: &[i32; 16],
        awn: &[f64; 16],
        izaoption: i32,
    ) {
        let emev = EMEV;
        let etop = 1.0e10f64;
        let small = 1.0e-12f64;
        let rmin = 1.0e-30f64;
        let eps = 1.0e-10f64;
        let zero = 0.0f64;
        let one = 1.0f64;
        const MMAX: usize = 1000;
        let emc2 = AMASSN * AMU * CLIGHT * CLIGHT / EV / emev;
        let tvn = 1;
        let mut ilaw2mt5 = 0;
        let mut yld = 1.0f64;
        let mut nxsd = [0i32; 4];
        let jxsd = [0i32; 21];
        nxsd.fill(0);
        // xss=0: xss is new for this run

        //--allocate scratch storage
        let nwscr = 50000;
        let npage = c.npage;
        let mut scr = RV::new((nwscr + 2 * npage + 100) as usize);
        let mut fnubar = RV::new((300 + 2 * npage + 100) as usize);
        let mut mfm = vec![0i32; MMAX + 1];
        let mut mtm = vec![0i32; MMAX + 1];
        let mut nr6 = vec![0i32; MMAX + 1];
        let (mut nb, mut nw) = (0i32, 0i32);

        // the locals that keep their values from one use to the next
        let (mut e, mut enext, mut s, mut y, mut ynext) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let (mut en, mut idis) = (0.0f64, 0i32);
        let (mut h, mut heat, mut ep, mut g, mut epl, mut gl) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
        let (mut q, mut awp, mut thresh) = (0.0f64, 0.0f64, 0.0f64);
        let (mut k, mut n, mut iaa, mut ir, mut mtt) = (0i32, 0i32, 0i32, 0i32, 0i32);
        let (mut nrr, mut npp) = (0i32, 0i32);
        let (mut ll, mut lld, mut llh, mut lly, mut lep, mut ne) = (0i32, 0i32, 0i32, 1i32, 0i32, 0i32);
        let (mut jscr, mut law, mut izap, mut jp, mut it) = (0i32, 0i32, 0i32, 0i32, 0i32);
        let (mut rkal, mut akal) = (0.0f64, 0.0f64);
        let mut ip = 0i32;
        let mut last = 0i32;

        //--assign input file
        let mut nin = nendf;
        c.openz(nin, 0);
        c.openz(npend, 0);

        //--determine what endf version is being used
        c.repoz(nin);
        c.tpidio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        let awr = c.c2h;
        c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        if c.n1h != 0 {
            c.iverf = 4;
        } else if c.n2h == 0 {
            c.iverf = 5;
        } else {
            c.iverf = 6;
        }
        c.io.so(&format!("\n using endf-{} format", ffmt::i(c.iverf, 1)));

        //--process dictionary from endf tape.
        c.findf(matd, 1, 451, nin);
        let mut i = 1;
        c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        let mut nx = c.n2h;
        let mut izai = 0;
        let mut is = 0;
        if c.iverf >= 5 {
            i += 6;
            c.contio(nin, 0, 0, &mut scr.at(i), &mut nb, &mut nw);
            is = nint(scr[10]);
        }
        if c.iverf == 6 {
            i += 6;
            c.contio(nin, 0, 0, &mut scr.at(i), &mut nb, &mut nw);
            izai = nint(scr[17]) / 10;
            if izai != 0 {
                c.error("acephn", "endf input tape is not a photonuclear tape", " ");
            }
        }
        let za = nint(scr[1]);
        let ia = za % 1000;
        let iz = (za - ia) / 1000;
        c.io.se(&format!("{}{}{}{}", ffmt::i(iz, 12), ffmt::i(ia, 12), ffmt::i(is, 12), ffmt::i(za, 12)));
        c.hdatio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        if c.iverf >= 5 {
            nx = c.n2h;
        }
        while nb != 0 {
            c.moreio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        }
        nw = nx;
        let mut ntr = 0;
        let mut mtx = 0usize;
        let mut ielas = 0;
        let mut mf4 = 0;
        let mut mf6 = 0;
        let (mut mt103, mut mt104, mut mt105, mut mt106, mut mt107) = (0, 0, 0, 0, 0);
        let mut mt452 = 0;
        let mut mt456 = 0;
        c.dictio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        let mut i = 1;
        while i <= nw {
            let mfd = nint(scr[i + 2]);
            let mtd = nint(scr[i + 3]);
            if mfd == 1 && mtd == 452 {
                mt452 = 1;
            }
            if mfd == 1 && mtd == 456 {
                mt456 = 1;
            }
            if mfd >= 3 && mfd < 30 && (mtd == 2 || mtd > 4) {
                if mfd == 3 {
                    ntr += 1;
                }
                if mtd == 2 {
                    ielas = 1;
                }
                if mfd == 3 && (600..=649).contains(&mtd) {
                    mt103 = 1;
                }
                if mfd == 3 && (650..=699).contains(&mtd) {
                    mt104 = 1;
                }
                if mfd == 3 && (700..=749).contains(&mtd) {
                    mt105 = 1;
                }
                if mfd == 3 && (750..=799).contains(&mtd) {
                    mt106 = 1;
                }
                if mfd == 3 && (800..=849).contains(&mtd) {
                    mt107 = 1;
                }
                mtx += 1;
                if mtx > MMAX {
                    c.error("acephn", "too many reactions in mtr list", " ");
                }
                if mfd == 6 && (201..=207).contains(&mtd) {
                    c.error("acephn", "mf=6/mt=201-207 not supported.", "does not conform to endf format.");
                }
                mfm[mtx] = mfd;
                mtm[mtx] = mtd;
                nr6[mtx] = 0;
                if mfd == 4 {
                    mf4 = 1;
                }
                if mfd == 6 {
                    mf6 = 1;
                }
            }
            i += 6;
        }

        //--save the nubar tabulation, if present
        let mut mtxnu = 0;
        if mt452 == 1 {
            c.findf(matd, 1, 452, nin);
            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            if scr[4] == 1.0 {
                c.error(
                    "acephn",
                    "mf=1/mt=452 uses polynomial representation.",
                    "this is currently unsupported for photonuclear ACE files.",
                );
            }
            c.tab1io(nin, 0, 0, &mut fnubar.at(1), &mut nb, &mut nw);
            mtxnu = 452;
        }
        if mt456 == 1 {
            c.findf(matd, 1, 456, nin);
            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            if scr[4] == 1.0 {
                c.error(
                    "acephn",
                    "mf=1/mt=456 uses polynomial representation.",
                    "this is currently unsupported for photonuclear ACE files.",
                );
            }
            c.tab1io(nin, 0, 0, &mut fnubar.at(1), &mut nb, &mut nw);
            mtxnu = 456;
        }

        //--locate and store energy grid of total cross section
        //--using the pendf input
        nin = npend;
        let mut l = 0;
        c.findf(matd, 3, 0, nin);
        c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        let mttot = c.mth;
        e = 0.0;
        c.gety1(e, &mut enext, &mut idis, &mut s, nin, &mut scr.at(1));
        while enext < etop {
            e = enext;
            c.gety1(e, &mut enext, &mut idis, &mut s, nin, &mut scr.at(1));
            if l == 0 && s != zero {
                l += 1;
                xss[l] = sigfig(e, 7, -1);
            }
            l += 1;
            xss[l] = e;
        }
        c.tosend(nin, 0, 0, &mut scr.at(1));
        let nes = l;

        //--define cross section locators
        let esz = 1;
        let tot = esz + nes;
        let (non, els, thn);
        if ielas == 1 {
            non = tot + nes;
            els = non + nes;
            thn = els + nes;
        } else {
            non = tot;
            els = 0;
            thn = tot + nes;
        }
        for i in 1..=nes {
            xss[thn + i] = 0.0;
        }
        let mut nex = thn + nes;

        //--assign locators for the partial cross sections
        let mtr = nex;
        let lqr = mtr + ntr;
        let lsig = lqr + ntr;
        let sig = lsig + ntr;
        nex = sig;
        ir = 0;

        //--read the reaction cross sections from file 3
        if mttot == 5 {
            c.findf(matd, 3, 5, nin);
        }
        c.mfh = 3;
        while c.mfh != 0 {
            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            if c.mfh != 0 {
                let mth = c.mth;
                let skip = (mth == 103 && mt103 != 0)
                    || (mth == 104 && mt104 != 0)
                    || (mth == 105 && mt105 != 0)
                    || (mth == 106 && mt106 != 0)
                    || (mth == 107 && mt107 != 0);
                if (mth == 2 || mth > 4) && !skip {
                    e = 0.0;
                    c.gety1(e, &mut enext, &mut idis, &mut s, nin, &mut scr.at(1));
                    e = enext;
                    c.gety1(e, &mut enext, &mut idis, &mut s, nin, &mut scr.at(1));
                    if s != zero {
                        e = sigfig(e, 7, -1);
                    }

                    //--locate energy index for reaction threshold
                    let mut j = nes;
                    let mut idone = 0;
                    while idone == 0 {
                        if j >= 1 {
                            if e <= (1.0 + eps) * xss[esz + j - 1] {
                                j -= 1;
                            } else {
                                idone = 1;
                            }
                        } else {
                            idone = 1;
                        }
                    }
                    j += 1;

                    //--store reaction parameters
                    ir += 1;
                    xss[mtr + ir - 1] = mth as f64;
                    xss[lqr + ir - 1] = sigfig(scr[2] / emev, 7, 0);
                    xss[lsig + ir - 1] = (nex - sig + 1) as f64;
                    xss[nex] = j as f64;
                    let nnex = nex + 1;
                    nex += 2;
                    n = 0;

                    //--store cross sections
                    //--compute total from the partials
                    for i in j..=nes {
                        e = xss[i];
                        c.gety1(e, &mut enext, &mut idis, &mut s, nin, &mut scr.at(1));
                        s = sigfig(s, 7, 0);
                        xss[tot + i - 1] = xss[tot + i - 1] + s;
                        if mth == 2 {
                            xss[els + i - 1] = s;
                        }
                        xss[nex] = s;
                        n += 1;
                        nex += 1;
                    }
                    xss[nnex] = n as f64;
                }
                c.tosend(nin, 0, 0, &mut scr.at(1));
            }
        }

        // find reaction mt in the mtr list: sets ir, q, k, n, iaa
        macro_rules! find_mt {
            ($mt:expr) => {{
                let mtw = $mt;
                mtt = 0;
                ir = 0;
                while mtt != mtw {
                    ir += 1;
                    mtt = nint(xss[mtr + ir - 1]);
                    q = xss[lqr + ir - 1];
                    k = nint(xss[lsig + ir - 1]) + sig - 1;
                    n = nint(xss[k + 1]);
                    iaa = nint(xss[k]);
                }
            }};
        }

        // add the recoil heating table at scr(llh) to the total heating
        // (the search for the reaction does not set q here)
        macro_rules! recoil_heat {
            () => {{
                mtt = 0;
                ir = 0;
                while mtt != c.mth {
                    ir += 1;
                    mtt = nint(xss[mtr + ir - 1]);
                    k = nint(xss[lsig + ir - 1]) + sig - 1;
                    n = nint(xss[k + 1]);
                    iaa = nint(xss[k]);
                }
                nrr = 1;
                npp = 2;
                for ie in iaa..=nes {
                    e = xss[esz + ie - 1];
                    c.terpa(&mut h, e, &mut en, &mut idis, &scr.at(llh), &mut npp, &mut nrr);
                    h = (h / emev) * xss[2 + k + ie - iaa];
                    if xss[tot + ie - 1] != zero {
                        h /= xss[tot + ie - 1];
                    }
                    xss[thn + ie - 1] = sigfig(xss[thn + ie - 1] + h, 7, 0);
                }
            }};
        }

        //--make one pass through the distributions to
        //--count the different particles produced,
        //--to determine the production thresholds, and
        //--to accumulate the heating from mf=6 recoils.
        nin = nendf;
        let (mut nneut, mut nphot, mut nprot, mut ndeut, mut ntrit, mut nhe3, mut nhe4) = (0, 0, 0, 0, 0, 0, 0);
        let (mut tneut, mut tphot, mut tprot, mut tdeut, mut ttrit, mut the3, mut the4) =
            (etop, etop, etop, etop, etop, etop, etop);
        while c.math > 0 {
            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            if c.math > 0 && c.mfh != 0 {
                //--file 4
                if c.mfh == 4 {
                    nneut += 1;
                    find_mt!(c.mth);
                    thresh = xss[esz + iaa - 1];
                    if thresh < tneut {
                        tneut = thresh;
                    }

                //--file 6
                } else if c.mfh == 6 {
                    let _lct = nint(scr[4]);
                    let nk = nint(scr[5]);
                    let mut ik = 0;
                    while ik < nk {
                        ik += 1;
                        lly = 1;
                        jscr = tab1_more(c, nin, &mut scr);
                        izap = nint(scr[1]);
                        law = nint(scr[4]);
                        match izap {
                            1 => nneut += 1,
                            0 => nphot += 1,
                            1001 => nprot += 1,
                            1002 => ndeut += 1,
                            1003 => ntrit += 1,
                            2003 => nhe3 += 1,
                            2004 => nhe4 += 1,
                            _ => {}
                        }
                        if c.mth == 18 && izap == 1 && mtxnu > 0 {
                            if scr[6 + 2 * nint(scr[5]) + 2] != fnubar[6 + 2 * nint(fnubar[5]) + 2] {
                                let text = format!(
                                    "the multiplicity will be replaced with nubar from mf=1/mt={}.",
                                    ffmt::i(mtxnu, 3)
                                );
                                c.mess("acephn", "mf=6/mt=18 neutron multiplicity not consistent with nubar.", &text);
                            }
                            copynubar(&mut scr, &fnubar, &mut jscr);
                        }
                        find_mt!(c.mth);
                        thresh = xss[esz + iaa - 1];

                        //--for particles
                        //--check for production thresholds
                        if izap <= 2004 {
                            nrr = nint(scr[5]);
                            npp = nint(scr[6]);
                            y = 0.0;
                            let mut i = 0;
                            ynext = 0.0;
                            while ynext <= zero {
                                i += 1;
                                e = scr[5 + 2 * nrr + 2 * i];
                                ynext = scr[6 + 2 * nrr + 2 * i + 2];
                            }
                            if e < thresh {
                                e = thresh;
                            }
                            if izap == 1 && e < tneut {
                                tneut = e;
                            }
                            if izap == 0 && e < tphot {
                                tphot = e;
                            }
                            if izap == 1001 && e < tprot {
                                tprot = e;
                            }
                            if izap == 1002 && e < tdeut {
                                tdeut = e;
                            }
                            if izap == 1003 && e < ttrit {
                                ttrit = e;
                            }
                            if izap == 2003 && e < the3 {
                                the3 = e;
                            }
                            if izap == 2004 && e < the4 {
                                the4 = e;
                            }

                            //--skip to the next subsection
                            c.skip6(nin, 0, 0, &mut scr.at(1), law);

                        //--for recoil nuclides
                        //--compute the heating contributions
                        //--for law=1 continuous distributions
                        } else if law == 1 {
                            ll = jscr;
                            c.tab2io(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                            lep = nint(scr[ll + 3]);
                            ne = nint(scr[ll + 5]);
                            llh = ll;
                            self.heat_head(&mut scr, llh, ne);
                            lld = llh + 8 + 2 * ne;
                            nrr = 1;
                            npp = 2;
                            for ie in 1..=ne {
                                list_more(c, nin, &mut scr, lld);
                                e = c.c2h;
                                heat = 0.0;
                                let na = nint(scr[lld + 3]);
                                let np = nint(scr[lld + 5]);
                                c.terpa(&mut y, e, &mut en, &mut idis, &scr.at(lly), &mut npp, &mut nrr);
                                for ip in 1..=np {
                                    ep = scr[lld + 6 + (na + 2) * (ip - 1)];
                                    g = scr[lld + 7 + (na + 2) * (ip - 1)];
                                    if ip > 1 {
                                        heat = heat + (ep - epl) * gl * (ep + epl) / 2.0;
                                    }
                                    epl = ep;
                                    gl = g;
                                }
                                scr[llh + 6 + 2 * ie] = e;
                                scr[llh + 7 + 2 * ie] = y * heat;
                            }
                            recoil_heat!();
                            for ii in 1..=mtx {
                                if mfm[ii] == 6 && mtm[ii] == c.mth {
                                    nr6[ii] += 1;
                                }
                            }

                        //--heating from discrete recoils
                        //--back up to corresponding law=2 distribution
                        } else if law == 4 {
                            let mf = c.mfh;
                            let mt = c.mth;
                            c.findf(matd, mf, mt, nin);
                            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                            lly = 1;
                            c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                            izap = nint(scr[1]);
                            awp = scr[2];
                            law = nint(scr[4]);
                            jscr = 1 + nw;
                            while nb != 0 {
                                c.moreio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
                                jscr += nw;
                            }
                            ll = jscr;
                            c.tab2io(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                            lep = nint(scr[ll + 3]);
                            ne = nint(scr[ll + 5]);
                            llh = ll;
                            self.heat_head(&mut scr, llh, ne);
                            lld = llh + 8 + 2 * ne;
                            nrr = 1;
                            npp = 2;
                            for ie in 1..=ne {
                                list_more(c, nin, &mut scr, lld);
                                e = c.c2h;
                                scr[llh + 6 + 2 * ie] = e;
                                scr[llh + 7 + 2 * ie] = awp * (e + q * emev) / (awr - awp);
                            }
                            recoil_heat!();
                            for ii in 1..=mtx {
                                if mfm[ii] == 6 && mtm[ii] == c.mth {
                                    nr6[ii] += 1;
                                }
                            }

                            // read subsections until we're back at the right one
                            ir = 1;
                            while ir < ik {
                                ir += 1;
                                c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                                law = nint(scr[4]);
                                jscr = 1 + nw;
                                while nb != 0 {
                                    c.moreio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
                                    jscr += nw;
                                }
                                c.skip6(nin, 0, 0, &mut scr.at(1), law);
                            }

                        //--unknown distribution
                        } else if law == 0 {
                            let text = format!("recoil{} in MT{}", ffmt::i(izap, 6), ffmt::i(c.mth, 4));
                            c.mess("acephn", "no heating info for ", &text);

                        //--this law is not currently handled
                        } else {
                            let text = format!("particle {} law{}", ffmt::i(izap, 5), ffmt::i(law, 4));
                            c.mess("acephn", "file 6 law not coded for ", &text);
                        }
                    }
                }
                c.tosend(nin, 0, 0, &mut scr.at(1));
            }
        }

        //--add in e+q heating for capture when recoil is not given.
        let mut icapt = 0;
        for ii in 1..=mtx {
            if mfm[ii] == 3 && mtm[ii] == 102 {
                icapt = 1;
            }
            if mfm[ii] == 6 && mtm[ii] == 102 && nr6[ii] > 0 {
                icapt = 0;
            }
        }
        for ii in 1..=ntr {
            let mt = xss[mtr + ii - 1] as i32;
            if mt == 102 && icapt == 1 {
                k = nint(xss[lsig + ii - 1]) + sig - 1;
                let j = nint(xss[k]);
                for ie in j..=nes {
                    e = xss[esz + ie - 1];
                    if xss[tot + ie - 1] != zero {
                        xss[thn + ie - 1] = xss[thn + ie - 1] + (e / emev) * xss[2 + k + ie - j] / xss[tot + ie - 1];
                    }
                }
            }
        }

        //--add in e+q heating for mf=6 sections with no recoil
        for ii in 1..=ntr {
            let mt = xss[mtr + ii - 1] as i32;
            for jj in 1..=mtx {
                if mfm[jj] == 6 && mtm[jj] == mt && nr6[jj] == 0 {
                    q = xss[lqr + ii - 1];
                    k = nint(xss[lsig + ii - 1]) + sig - 1;
                    let j = nint(xss[k]);
                    for ie in j..=nes {
                        e = xss[esz + ie - 1];
                        if xss[tot + ie - 1] != zero {
                            xss[thn + ie - 1] =
                                xss[thn + ie - 1] + (e / emev + q) * xss[2 + k + ie - j] / xss[tot + ie - 1];
                        }
                    }
                }
            }
        }

        //--fill in the ixs array block
        let mut ntype = 0;
        let npixs = 2;
        let neixs = 12;
        for cnt in [nneut, nphot, nprot, ndeut, ntrit, nhe3, nhe4] {
            if cnt > 0 {
                ntype += 1;
            }
        }
        let ixsa = nex;
        let mut itype = 0;
        for (cnt, kind) in [(nneut, 1), (nphot, 2), (nprot, 9), (ndeut, 31), (ntrit, 32), (nhe3, 33), (nhe4, 34)] {
            if cnt > 0 {
                itype += 1;
                xss[ixsa + neixs * (itype - 1)] = kind as f64;
                xss[ixsa + neixs * (itype - 1) + 1] = cnt as f64;
            }
        }
        nex = ixsa + neixs * ntype;
        let ixs = nex;

        //--loop over each of the ntype productions
        //--to build the production data.
        for itype in 1..=ntype {
            let ipt = nint(xss[ixsa + neixs * (itype - 1)]);
            let ntrp = nint(xss[ixsa + neixs * (itype - 1) + 1]);
            match ipt {
                1 => ip = 1,
                2 => ip = 0,
                9 => ip = 1001,
                31 => ip = 1002,
                32 => ip = 1003,
                33 => ip = 2003,
                34 => ip = 2004,
                _ => {}
            }

            //--determine the threshold
            //--and assign some locators
            match ip {
                1 => thresh = tneut,
                0 => thresh = tphot,
                1001 => thresh = tprot,
                1002 => thresh = tdeut,
                1003 => thresh = ttrit,
                2003 => thresh = the3,
                2004 => thresh = the4,
                _ => {}
            }
            it = 1;
            while xss[esz + it - 1] < thresh {
                it += 1;
            }
            if it > 1 {
                it -= 1;
            }
            let pxs = nex;
            xss[ixsa + neixs * (itype - 1) + 2] = pxs as f64;
            xss[pxs] = it as f64;
            xss[pxs + 1] = (nes - it + 1) as f64;
            let phn = pxs + 2 + nes - it + 1;
            xss[ixsa + neixs * (itype - 1) + 3] = phn as f64;
            xss[phn] = it as f64;
            xss[phn + 1] = (nes - it + 1) as f64;
            let mtrp = phn + 2 + nes - it + 1;
            xss[ixsa + neixs * (itype - 1) + 4] = mtrp as f64;
            let tyrp = mtrp + ntrp;
            xss[ixsa + neixs * (itype - 1) + 5] = tyrp as f64;
            let lsigp = tyrp + ntrp;
            xss[ixsa + neixs * (itype - 1) + 6] = lsigp as f64;
            let sigp = lsigp + ntrp;
            xss[ixsa + neixs * (itype - 1) + 7] = sigp as f64;
            nex = sigp;

            //--find each contribution to this production.
            c.repoz(nin);
            jp = 0;

            //--here for mf4/5 representations - i.e. neutrons only
            if mf4 == 1 {
                for i in 1..=mtx {
                    if mfm[i] == 4 && ip == 1 {
                        jp += 1;
                        let mt = mtm[i];
                        find_mt!(mt);
                        xss[mtrp + jp - 1] = mt as f64;
                        xss[tyrp + jp - 1] = 1.0;
                        xss[lsigp + jp - 1] = (nex - sigp + 1) as f64;
                        if mt == 18 {
                            nrr = 1;
                            npp = 2;
                            for j in iaa..=nes {
                                e = xss[esz + j - 1];
                                c.terpa(&mut y, e, &mut en, &mut idis, &fnubar.at(1), &mut npp, &mut nrr);
                                let ss = xss[2 + k + j - iaa];
                                let tt = xss[pxs + 2 + j - it] + y * ss;
                                xss[pxs + 2 + j - it] = sigfig(tt, 7, 0);
                                if xss[tot + j - 1] != zero {
                                    xss[thn + j - 1] = xss[thn + j - 1] + ss * (e / emev + q) / xss[tot + j - 1];
                                }
                            }
                            let nr = nint(fnubar[5]);
                            ne = nint(fnubar[6]);
                            xss[nex] = 12.0;
                            xss[nex + 1] = mt as f64;
                            xss[nex + 2] = 0.0;
                            xss[nex + 3] = ne as f64;
                            for j in 1..=ne {
                                xss[nex + 3 + j] = sigfig(fnubar[5 + 2 * nr + 2 * j] / emev, 7, 0);
                                xss[nex + 3 + ne + j] = sigfig(fnubar[6 + 2 * nr + 2 * j], 7, 0);
                            }
                            nex = nex + 4 + 2 * ne;
                        } else {
                            // the yield from the (stale) global mth
                            y = mt_yield(c.mth);
                            for j in iaa..=nes {
                                e = xss[esz + j - 1];
                                let ss = xss[2 + k + j - iaa];
                                let tt = xss[pxs + 2 + j - it] + y * ss;
                                xss[pxs + 2 + j - it] = sigfig(tt, 7, 0);
                                if xss[tot + j - 1] != zero {
                                    xss[thn + j - 1] = xss[thn + j - 1] + ss * (e / emev + q) / xss[tot + j - 1];
                                }
                            }
                            xss[nex] = 12.0;
                            xss[nex + 1] = mt as f64;
                            xss[nex + 2] = 0.0;
                            xss[nex + 3] = 2.0;
                            xss[nex + 4] = sigfig(xss[esz + iaa - 1] / emev, 7, 0);
                            xss[nex + 5] = sigfig(xss[esz + nes - 1] / emev, 7, 0);
                            xss[nex + 6] = y;
                            xss[nex + 7] = y;
                            nex += 8;
                        }
                    }
                }
            }

            //--here for mf6 representations
            if mf6 != 0 {
                c.findf(matd, 6, 0, nin);
                c.mfh = 6;
                while c.mfh > 0 {
                    c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    if c.mfh > 0 {
                        let lct = nint(scr[4]);
                        let nk = nint(scr[5]);
                        find_mt!(c.mth);
                        let mut ik = 0;
                        while ik < nk {
                            ik += 1;
                            jscr = tab1_more(c, nin, &mut scr);
                            izap = nint(scr[1]);
                            law = nint(scr[4]);

                            //--find the desired particle
                            if izap == ip {
                                if c.mth == 18 && izap == 1 && mtxnu > 0 {
                                    copynubar(&mut scr, &fnubar, &mut jscr);
                                }
                                jp += 1;
                                xss[mtrp + jp - 1] = c.mth as f64;
                                xss[lsigp + jp - 1] = (nex - sigp + 1) as f64;
                                if lct == 1 {
                                    xss[tyrp + jp - 1] = 1.0;
                                } else {
                                    xss[tyrp + jp - 1] = -1.0;
                                }

                                //--accumulate yield times cross section
                                nrr = 1;
                                npp = 2;
                                for i in iaa..=nes {
                                    e = xss[esz + i - 1];
                                    c.terpa(&mut y, e, &mut en, &mut idis, &scr.at(1), &mut npp, &mut nrr);
                                    let ss = xss[2 + k + i - iaa];
                                    let tt = xss[pxs + 2 + i - it] + y * ss;
                                    xss[pxs + 2 + i - it] = sigfig(tt, 7, 0);
                                }

                                let nr = nint(scr[5]);
                                if nr > 1 && nint(scr[8]) != 2 {
                                    let text = format!(
                                        "no linearised multiplicity for izap={} in mf=6/mt={}.",
                                        ffmt::i(izap, 4),
                                        ffmt::i(c.mth, 3)
                                    );
                                    c.mess(
                                        "acephn",
                                        &text,
                                        "this is currently unsupported for photonuclear ACE files.",
                                    );
                                }

                                //--store the yield
                                xss[nex] = 6.0;
                                xss[nex + 1] = c.mth as f64;
                                xss[nex + 2] = 0.0;
                                ne = nint(scr[6]);
                                xss[nex + 3] = ne as f64;
                                for i in 1..=ne {
                                    xss[nex + 3 + i] = sigfig(scr[7 + 2 * i] / emev, 7, 0);
                                    xss[nex + 3 + i + ne] = sigfig(scr[8 + 2 * i], 7, 0);
                                }
                                nex = nex + 4 + 2 * ne;
                            }
                            c.skip6(nin, 0, 0, &mut scr.at(1), law);
                        }
                    }
                }
            }

            //--assign the pointers for the angular data
            let landp = nex;
            xss[ixsa + neixs * (itype - 1) + 8] = landp as f64;
            let andp = landp + ntrp;
            xss[ixsa + neixs * (itype - 1) + 9] = andp as f64;
            nex = andp;

            //--angular distributions
            for i in 1..=ntrp {
                let mt = nint(xss[mtrp + i - 1]);
                find_mt!(mt);
                jp = 0;
                for j in 1..=mtx {
                    //--for file 4, just assume isotropy.
                    if mfm[j] == 4 && mtm[j] == mt {
                        jp = i;
                        xss[landp + jp - 1] = 0.0;

                    //--for file 6, check for subsections for this
                    //--production with law=2.
                    } else if mfm[j] == 6 && mtm[j] == mt {
                        c.findf(matd, 6, mt, nin);
                        c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        let nk = nint(scr[5]);
                        let mut ik = 0;
                        while ik < nk {
                            ik += 1;
                            c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                            izap = nint(scr[1]);
                            awp = scr[2];
                            law = nint(scr[4]);
                            jscr = 1 + nw;
                            while nb != 0 {
                                c.moreio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
                                jscr += nw;
                            }

                            //--special steps for two-body recoil
                            //--back up to the corresponding law=2 distr.
                            let mut izarec = -1;
                            let mut awprec = -1.0;
                            if izap == ip && law == 4 {
                                izarec = izap;
                                awprec = awp;
                                let mf = 6;
                                c.findf(matd, mf, mt, nin);
                                c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                                c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                                izap = nint(c.c1h);
                                awp = c.c2h;
                                law = c.l2h;
                                jscr = 1 + nw;
                                while nb != 0 {
                                    c.moreio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
                                    jscr += nw;
                                }
                            }

                            //--law2 angular distribution
                            //--also used for law 4 two-body recoils
                            if (izap == ip && law == 2) || (izarec == ip && law == 2) {
                                lld = jscr;
                                jp = i;
                                ll = jscr;
                                c.tab2io(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                                xss[landp + jp - 1] = (nex - andp + 1) as f64;
                                ne = nint(scr[ll + 5]);
                                xss[nex] = ne as f64;
                                let ie0 = nex;
                                let il = ie0 + ne;
                                nex = il + ne + 1;
                                let llht = lld;
                                lld = llht + 8 + 2 * ne;
                                self.heat_head(&mut scr, llht, ne);
                                let awpp = if izarec == -1 { awp } else { awprec };
                                for iie in 1..=ne {
                                    ll = lld;
                                    c.listio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                                    let lang = nint(scr[lld + 2]);
                                    if lang == 0 {
                                        if izarec != -1 {
                                            let nl = nint(scr[lld + 5]);
                                            for iil in 1..=nl {
                                                if iil % 2 == 1 {
                                                    scr[lld + 5 + iil] = -scr[lld + 5 + iil];
                                                }
                                            }
                                        }
                                        ptleg2(c, &mut scr.at(lld));
                                    } else {
                                        let iint = lang - 10;
                                        let nn = nint(scr[lld + 5]);
                                        for kk in 1..=nw - 4 {
                                            scr[lld + 2 + nw - kk] = scr[lld + nw - kk];
                                        }
                                        scr[lld + 4] = 1.0;
                                        scr[lld + 5] = nn as f64;
                                        scr[lld + 6] = nn as f64;
                                        scr[lld + 7] = iint as f64;
                                        pttab2(&mut scr.at(lld));
                                    }
                                    xss[ie0 + iie] = sigfig(scr[lld + 1] / emev, 7, 0);
                                    let m = nint(scr[lld + 4]);
                                    n = nint(scr[lld + 5]);
                                    xss[il + iie] = (nex - andp + 1) as f64;
                                    xss[il + iie] = -xss[il + iie];
                                    let intt = nint(scr[lld + 7]);
                                    xss[nex] = intt as f64;
                                    xss[nex + 1] = n as f64;
                                    if nex + 2 + 3 * n > NXSS as i32 {
                                        c.error("acephn", "insufficient storage for", " angular distributions.");
                                    }
                                    let mut ubar;
                                    for ii in 1..=n {
                                        xss[nex + 1 + ii] = sigfig(scr[lld + 4 + 2 * m + 2 * ii], 7, 0);
                                        xss[nex + 1 + n + ii] = sigfig(scr[lld + 5 + 2 * m + 2 * ii], 7, 0);
                                        if xss[nex + 1 + n + ii] < rmin {
                                            xss[nex + 1 + n + ii] = 0.0;
                                        }
                                        if ii == 1 {
                                            xss[nex + 1 + 2 * n + ii] = 0.0;
                                            ubar = 0.0;
                                            let _ = ubar;
                                        }
                                        if ii > 1 && intt == 1 {
                                            let sum = xss[nex + 1 + 2 * n + ii - 1]
                                                + xss[nex + 1 + n + ii - 1] * (xss[nex + 1 + ii] - xss[nex + 1 + ii - 1]);
                                            xss[nex + 1 + 2 * n + ii] = sum;
                                        }
                                        if ii > 1 && intt == 2 {
                                            let sum = xss[nex + 1 + 2 * n + ii - 1]
                                                + (xss[nex + 1 + n + ii] + xss[nex + 1 + n + ii - 1])
                                                    * (xss[nex + 1 + ii] - xss[nex + 1 + ii - 1])
                                                    / 2.0;
                                            xss[nex + 1 + 2 * n + ii] = sum;
                                        }
                                    }
                                    // renormalize cummulative probabilities
                                    let renorm = one / xss[nex + 1 + 3 * n];
                                    for ii in 1..=n {
                                        xss[nex + 1 + n + ii] = sigfig(renorm * xss[nex + 1 + n + ii], 7, 0);
                                        xss[nex + 1 + 2 * n + ii] = sigfig(renorm * xss[nex + 1 + 2 * n + ii], 9, 0);
                                    }
                                    nex = nex + 2 + 3 * n;
                                    e = xss[ie0 + iie];
                                    scr[llht + 6 + 2 * iie] = e;
                                    scr[llht + 7 + 2 * iie] = (awr - awpp) * (e + q) / awr;
                                }
                                // add in contribution to heating
                                nrr = 1;
                                npp = 2;
                                let phn = nint(xss[ixsa + neixs * (itype - 1) + 3]);
                                for ie in it..=nes {
                                    e = xss[esz + ie - 1] / emev;
                                    c.terpa(&mut h, e, &mut en, &mut idis, &scr.at(llht), &mut npp, &mut nrr);
                                    c.terpa(&mut yld, e * emev, &mut en, &mut idis, &scr.at(1), &mut npp, &mut nrr);
                                    h = yld * h;
                                    if ilaw2mt5 == 0 && mt == 5 && yld != one {
                                        ilaw2mt5 = 1;
                                        let text =
                                            format!("yield different from 1 for outgoing particle {}.", ffmt::i(ip, 5));
                                        if izarec == ip {
                                            c.mess(
                                                "acephn",
                                                "law=2 (discrete two-body scattering) used in mt=5 recoil",
                                                &text,
                                            );
                                        } else {
                                            c.mess("acephn", "law=2 (discrete two-body scattering) used in mt=5", &text);
                                        }
                                    }
                                    let mut ss = 0.0;
                                    if ie >= iaa {
                                        ss = xss[2 + k + ie - iaa];
                                    }
                                    xss[phn + 2 + ie - it] = xss[phn + 2 + ie - it] + h * ss;
                                    if xss[tot + ie - 1] != zero {
                                        xss[thn + ie - 1] = xss[thn + ie - 1] + h * ss / xss[tot + ie - 1];
                                    }
                                }
                                ilaw2mt5 = 0;
                            } else {
                                c.skip6(nin, 0, 0, &mut scr.at(1), law);
                            }
                        }
                    }
                }
            }

            //--assign the pointers for the distribution data
            let ldlwp = nex;
            xss[ixsa + neixs * (itype - 1) + 10] = ldlwp as f64;
            let dlwp = ldlwp + ntrp;
            xss[ixsa + neixs * (itype - 1) + 11] = dlwp as f64;
            nex = dlwp;

            //--energy distributions from discrete levels in file 4.
            //--only neutron producing reactions are given here.
            for i in 1..=ntrp {
                let mt = nint(xss[mtrp + i - 1]);
                find_mt!(mt);
                jp = 0;
                for j in 1..=mtx {
                    if mfm[j] == 4 && mtm[j] == mt && mt >= 50 && mt < 91 {
                        jp = i;
                    }
                }
                if jp > 0 {
                    // distribution using law33
                    xss[ldlwp + jp - 1] = (nex - dlwp + 1) as f64;
                    last = nex;
                    xss[nex] = 0.0;
                    xss[nex + 1] = 33.0;
                    nex += 3;
                    xss[nex] = 0.0;
                    xss[nex + 1] = 2.0;
                    xss[nex + 2] = sigfig(xss[esz + iaa - 1] / emev, 7, 0);
                    xss[nex + 3] = sigfig(xss[esz + nes - 1] / emev, 7, 0);
                    xss[nex + 4] = 1.0;
                    xss[nex + 5] = 1.0;
                    nex = nex + 2 + 2 * 2;
                    xss[last + 2] = (nex - dlwp + 1) as f64;
                    awp = 1.0; // MF4 is for outgoing neutrons
                    xss[nex] = sigfig(-q, 7, 0);
                    xss[nex + 1] = sigfig((awr - awp) / awr, 7, 0);
                    nex += 2;
                    // neutron ebar for this reaction
                    // and local heating from recoil+photon
                    // neglecting photon momentum.
                    for j in iaa..=nes {
                        e = xss[esz + j - 1] / emev;
                        let ebar = awr * (e - q.abs()) / (1.0 + awr);
                        let mut hh = ebar * xss[2 + k + j - iaa];
                        xss[phn + 2 + j - it] = xss[phn + 2 + j - it] + hh;
                        hh = (e - q.abs()) * xss[2 + k + j - iaa] - hh;
                        if xss[tot + j - 1] != zero {
                            xss[thn + j - 1] = xss[thn + j - 1] + hh / xss[tot + j - 1];
                        }
                    }
                }
            }

            //--energy distributions from file 5.
            //--only neutron producing reactions are given here.
            for i in 1..=ntrp {
                let mt = nint(xss[mtrp + i - 1]);
                find_mt!(mt);
                jp = 0;
                for j in 1..=mtx {
                    if mfm[j] == 5 && mtm[j] == mt {
                        jp = i;
                    }
                }
                if jp > 0 {
                    c.findf(matd, 5, mt, nin);
                    c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    let nk = nint(scr[5]);
                    xss[ldlwp + jp - 1] = (nex - dlwp + 1) as f64;

                    //--loop over subsections
                    for ik in 1..=nk {
                        c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        let u = scr[1];
                        let lf = nint(scr[4]);
                        let mut m = nint(scr[5]);
                        n = nint(scr[6]);
                        let mut jnt = nint(scr[8]);
                        if ik > 1 {
                            xss[last] = (nex - dlwp + 1) as f64;
                        }
                        last = nex;
                        xss[nex] = 0.0;
                        xss[nex + 1] = lf as f64;
                        if lf == 1 {
                            xss[nex + 1] = 4.0;
                        }
                        if lf == 12 {
                            xss[nex + 1] = 4.0;
                        }
                        if m != 1 || jnt != 2 {
                            let ja = nex + 3;
                            xss[ja] = m as f64;
                            let jb = ja + m;
                            for j in 1..=m {
                                xss[ja + j] = scr[5 + 2 * j];
                                xss[jb + j] = scr[6 + 2 * j];
                            }
                            nex = jb + m + 1;
                        } else {
                            xss[nex + 3] = 0.0;
                            nex += 4;
                        }
                        xss[nex] = n as f64;
                        let l = 5 + 2 * m;
                        for j in 1..=n {
                            xss[j + nex] = sigfig(scr[2 * j + l] / emev, 7, 0);
                            xss[j + n + nex] = scr[2 * j + 1 + l];
                        }
                        nex = nex + 2 * n + 1;
                        xss[last + 2] = (nex - dlwp + 1) as f64;

                        //--store data according to type
                        if lf == 1 {
                            c.tab2io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                            m = nint(scr[5]);
                            n = nint(scr[6]);
                            jnt = nint(scr[8]);
                            jnt %= 10;
                            if jnt > 2 {
                                jnt = 2;
                            }
                            if m != 1 || jnt != 2 {
                                xss[nex] = m as f64;
                                for j in 1..=m {
                                    xss[j + nex] = scr[2 * j + 5];
                                    jnt = nint(scr[2 * j + 6]);
                                    jnt %= 10;
                                    if jnt > 2 {
                                        jnt = 2;
                                    }
                                    xss[j + m + nex] = jnt as f64;
                                }
                                nex = nex + 1 + 2 * m;
                            } else {
                                xss[nex] = 0.0;
                                nex += 1;
                            }
                            xss[nex] = n as f64;
                            let nexn = nex + n;
                            let mut nexd = nexn + n + 1;
                            ne = n;
                            for j in 1..=ne {
                                c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                                jscr = 1;
                                while nb != 0 {
                                    jscr += nw;
                                    c.moreio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
                                }
                                e = c.c2h;
                                xss[nex + j] = sigfig(e / emev, 6, 0);
                                xss[nexn + j] = (nexd - dlwp + 1) as f64;
                                m = c.n1h;
                                n = c.n2h;
                                jnt = nint(scr[6 + 2 * m]);
                                xss[nexd] = jnt as f64;
                                xss[nexd + 1] = n as f64;
                                nexd += 1;
                                xss[nexd + 1 + 2 * n] = 0.0;
                                for ki in 1..=n {
                                    ep = scr[5 + 2 * m + 2 * ki];
                                    let ll = 5 + 2 * m + 2 * ki;
                                    xss[ki + nexd] = sigfig(scr[ll] / emev, 7, 0);
                                    xss[ki + n + nexd] = sigfig(scr[ll + 1] * emev, 7, 0);
                                    if xss[ki + n + nexd] < rmin {
                                        xss[ki + n + nexd] = 0.0;
                                    }
                                    if ki > 1 && jnt == 1 {
                                        xss[ki + 2 * n + nexd] =
                                            xss[ki + 2 * n - 1 + nexd] + scr[ll - 1] * (scr[ll] - scr[ll - 2]);
                                    }
                                    if ki > 1 && jnt == 2 {
                                        xss[ki + 2 * n + nexd] = xss[ki + 2 * n - 1 + nexd]
                                            + ((scr[ll - 1] + scr[ll + 1]) / 2.0) * (scr[ll] - scr[ll - 2]);
                                    }
                                }
                                //renormalize
                                let mut renorm = 1.0;
                                if xss[3 * n + nexd] != zero {
                                    renorm = 1.0 / xss[3 * n + nexd];
                                }
                                for ki in 1..=n {
                                    xss[ki + n + nexd] = sigfig(xss[ki + n + nexd] * renorm, 7, 0);
                                    xss[ki + 2 * n + nexd] = sigfig(xss[ki + 2 * n + nexd] * renorm, 9, 0);
                                }
                                nexd = nexd + 3 * n + 1;
                            }
                            nex = nexd;
                        } else if lf == 7 || lf == 9 {
                            c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                            m = nint(scr[5]);
                            n = nint(scr[6]);
                            jnt = nint(scr[8]);
                            if m != 1 || jnt != 2 {
                                xss[nex] = m as f64;
                                for j in 1..=m {
                                    xss[j + nex] = scr[5 + 2 * j];
                                    xss[j + m + nex] = scr[6 + 2 * j];
                                }
                                nex = nex + 2 * m + 1;
                            } else {
                                xss[nex] = 0.0;
                                nex += 1;
                            }
                            xss[nex] = n as f64;
                            for j in 1..=n {
                                xss[j + nex] = sigfig(scr[5 + 2 * j + 2 * m] / emev, 7, 0);
                                xss[j + n + nex] = sigfig(scr[6 + 2 * j + 2 * m] / emev, 7, 0);
                            }
                            nex = nex + 1 + 2 * n;
                            xss[nex] = u / emev;
                            nex += 1;
                            nrr = 1;
                            npp = 2;
                            for ie in iaa..=nes {
                                e = xss[esz + ie - 1];
                                if c.mth == 18 {
                                    let mut ipp = 2;
                                    let mut irr = 1;
                                    c.terpa(&mut y, e, &mut en, &mut idis, &fnubar.at(1), &mut ipp, &mut irr);
                                } else {
                                    y = mt_yield(c.mth);
                                }
                                let mut theta = 0.0;
                                c.terpa(&mut theta, e, &mut en, &mut idis, &scr.at(1), &mut npp, &mut nrr);
                                let mut x = 0.0;
                                if theta > zero {
                                    x = (e - u) / theta;
                                }
                                let mut ebar = 0.0;
                                if lf == 7 && x > zero {
                                    let anorm = powc(sqrt(theta), 3)
                                        * (sqrt(PI) * (1.0 - erfc(x)) / 2.0 - sqrt(x) * exp(-x));
                                    ebar = 3.0 * theta / 2.0
                                        - (powc(sqrt(theta), 2) * powc(sqrt(x), 3) * exp(-x)) / anorm;
                                } else if lf == 9 && x > zero {
                                    let anorm = powc(theta, 2) * (1.0 - exp(-x) * (1.0 + x));
                                    ebar = 2.0 * theta - (powc(theta, 3) * powc(x, 2) * exp(-x)) / anorm;
                                }
                                let hh = y * (ebar / emev) * xss[2 + k + ie - iaa];
                                xss[phn + 2 + ie - it] = xss[phn + 2 + ie - it] + hh;
                                if xss[tot + ie - 1] != zero {
                                    xss[thn + ie - 1] = xss[thn + ie - 1] - hh / xss[tot + ie - 1];
                                }
                            }
                        } else {
                            c.error("acephn", "file 5 law not ready", " ");
                        }
                    }
                }
            }

            //--now check for file-6 distribution data
            //--find each subsection that contributes to this production
            if mf6 != 0 {
                jp = 0;
                for i in 1..=ntrp {
                    let mt = nint(xss[mtrp + i - 1]);
                    for j in 1..=mtx {
                        if mfm[j] == 6 && mtm[j] == mt {
                            jp = i;
                        }
                    }
                    if jp != 0 {
                        c.findf(matd, 6, mt, nin);
                        c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        let _lct = nint(scr[4]);
                        let nk = nint(scr[5]);
                        find_mt!(c.mth);
                        let mut ik = 0;
                        while ik < nk {
                            ik += 1;
                            jscr = tab1_more(c, nin, &mut scr);
                            izap = nint(scr[1]);
                            awp = scr[2];
                            law = nint(scr[4]);

                            if izap != ip {
                                c.skip6(nin, 0, 0, &mut scr.at(1), law);
                            } else {
                                if c.mth == 18 && izap == 1 && mtxnu > 0 {
                                    copynubar(&mut scr, &fnubar, &mut jscr);
                                }
                                xss[ldlwp + jp - 1] = (nex - dlwp + 1) as f64;
                                last = nex;
                                xss[last] = 0.0;
                                xss[last + 1] = 0.0;
                                xss[last + 2] = 0.0;
                                nex += 3;

                                //--we can only process law=1, 2, and 4 currently
                                if law != 1 && law != 2 && law != 4 {
                                    c.mess("acephn", "can only do law=1,", " law=2, or law=4 currently");
                                    c.skip6(nin, 0, 0, &mut scr.at(1), law);
                                } else if law == 1 {
                                    ll = jscr;
                                    c.tab2io(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                                    let lang = nint(scr[ll + 2]);
                                    lep = nint(scr[ll + 3]);
                                    ne = nint(scr[ll + 5]);
                                    if lang == 1 {
                                        xss[last + 1] = 61.0;
                                    } else if lang == 2 {
                                        xss[last + 1] = 44.0;
                                    } else {
                                        let text = format!(
                                            "lang={} not supported for law={}",
                                            ffmt::i(lang, 3),
                                            ffmt::i(law, 2)
                                        );
                                        c.error("acephn", &text, "");
                                    }
                                    xss[landp + jp - 1] = -1.0;
                                    let mut nr = 0;
                                    xss[nex] = nr as f64;
                                    let lee = nex;
                                    nex = nex + 2 * nr + 1;
                                    let nle = 2;
                                    xss[nex] = nle as f64;
                                    nex = nex + 1 + 2 * nle;
                                    xss[last + 2] = (nex - dlwp + 1) as f64;
                                    nr = 0;
                                    xss[nex] = nr as f64;
                                    nex = nex + 1 + 2 * nr;
                                    xss[nex] = ne as f64;
                                    nex += 1;
                                    let lle = nex;
                                    nex = lle + 2 * ne;

                                    llh = ll;
                                    self.heat_head(&mut scr, llh, ne);
                                    lld = llh + 8 + 2 * ne;

                                    let mut nexc = 0;
                                    for ie in 1..=ne {
                                        // read distribution, store starting at scr(lld)
                                        ll = lld;
                                        c.listio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                                        ll += nw;
                                        if ll > nwscr {
                                            c.error("acephn", "scr array overflow in file 6 list", " ");
                                        }
                                        while nb != 0 {
                                            c.moreio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                                            ll += nw;
                                            if ll > nwscr {
                                                c.error("acephn", "scr array overflow in file 6 list", " ");
                                            }
                                        }
                                        let nd = nint(scr[lld + 2]);
                                        let na = nint(scr[lld + 3]);
                                        let ng = nint(scr[lld + 5]);
                                        let ncyc = na + 2;

                                        if ie == 1 {
                                            xss[lee + 2] = sigfig(scr[lld + 1] / emev, 7, 0);
                                            xss[lee + 4] = 1.0;
                                        } else if ie == ne {
                                            xss[lee + 3] = sigfig(scr[lld + 1] / emev, 7, 0);
                                            xss[lee + 5] = 1.0;
                                        }

                                        xss[lle + ie - 1] = sigfig(scr[lld + 1] / emev, 7, 0);
                                        let ee = xss[lle + ie - 1];
                                        xss[lle + ne + ie - 1] = (nex - dlwp + 1) as f64;
                                        xss[nex] = (lep + 10 * nd) as f64;
                                        xss[nex + 1] = ng as f64;
                                        if lang == 1 {
                                            nexc = nex + 2 + 4 * ng;
                                        }

                                        let amass = awp * emc2;
                                        let avadd = ee / (awr * emc2);
                                        let mut avlab = 0.0;
                                        let mut avll = 0.0;

                                        for ig in 1..=ng {
                                            xss[nex + 1 + ig] = sigfig(scr[lld + 6 + ncyc * (ig - 1)] / emev, 7, 0);
                                            if ig <= nd {
                                                xss[nex + 1 + ig + ng] = sigfig(scr[lld + 7 + ncyc * (ig - 1)], 7, 0);
                                            } else {
                                                xss[nex + 1 + ig + ng] =
                                                    sigfig(scr[lld + 7 + ncyc * (ig - 1)] * emev, 7, 0);
                                            }
                                            let test = xss[nex + 1 + ig + ng];
                                            if test > zero && test < small {
                                                xss[nex + 1 + ig + ng] = small;
                                            }
                                            // cdf
                                            if ig == 1 {
                                                if nd == 0 {
                                                    xss[nex + 1 + ig + 2 * ng] = 0.0;
                                                } else {
                                                    xss[nex + 1 + ig + 2 * ng] = scr[lld + 7 + ncyc * (ig - 1)];
                                                }
                                            } else if ig <= nd {
                                                xss[nex + 1 + ig + 2 * ng] =
                                                    xss[nex + ig + 2 * ng] + scr[lld + 7 + ncyc * (ig - 1)];
                                            } else if ig == nd + 1 {
                                                xss[nex + 1 + ig + 2 * ng] = xss[nex + ig + 2 * ng];
                                            }
                                            if ig > nd + 1 {
                                                if lep == 1 {
                                                    xss[nex + 1 + ig + 2 * ng] = xss[nex + ig + 2 * ng]
                                                        + scr[lld + 7 + ncyc * (ig - 2)]
                                                            * (scr[lld + 6 + ncyc * (ig - 1)]
                                                                - scr[lld + 6 + ncyc * (ig - 2)]);
                                                } else if lep == 2 {
                                                    xss[nex + 1 + ig + 2 * ng] = xss[nex + ig + 2 * ng]
                                                        + ((scr[lld + 7 + ncyc * (ig - 2)]
                                                            + scr[lld + 7 + ncyc * (ig - 1)])
                                                            / 2.0)
                                                            * (scr[lld + 6 + ncyc * (ig - 1)]
                                                                - scr[lld + 6 + ncyc * (ig - 2)]);
                                                }
                                            }
                                            if lang == 2 {
                                                // kalbach-mann
                                                rkal = scr[lld + 8 + ncyc * (ig - 1)];
                                                ep = xss[nex + 1 + ig];
                                                akal = bachaa(c, izai, izap, za, ee, ep);
                                                xss[nex + 1 + ig + 3 * ng] = sigfig(rkal, 7, 0);
                                                xss[nex + 1 + ig + 4 * ng] = sigfig(akal, 7, 0);
                                            } else if lang == 1 {
                                                xss[nex + 1 + ig + 3 * ng] = (nexc - dlwp + 1) as f64;
                                                // convert the lang=1 list to a normalized
                                                // P(1) to P(NA) list for ptleg2
                                                scr[ll] = 0.0;
                                                scr[ll + 1] = scr[lld + 6 + ncyc * (ig - 1)];
                                                scr[ll + 2] = 0.0;
                                                scr[ll + 3] = 0.0;
                                                scr[ll + 4] = na as f64;
                                                scr[ll + 5] = 0.0;
                                                for ib in 1..=na {
                                                    let lll = lld + 7 + ncyc * (ig - 1);
                                                    scr[ll + 5 + ib] = 0.0;
                                                    if scr[lll] != zero {
                                                        scr[ll + 5 + ib] = scr[lll + ib] / scr[lll];
                                                    }
                                                }

                                                ptleg2(c, &mut scr.at(ll));

                                                let intmu = 2;
                                                xss[nexc] = intmu as f64;
                                                let nmu = nint(scr[ll + 5]);
                                                xss[nexc + 1] = nmu as f64;
                                                for imu in 1..=nmu {
                                                    xss[nexc + 1 + imu] = sigfig(scr[ll + 6 + 2 * imu], 7, 0);
                                                    xss[nexc + 1 + nmu + imu] = sigfig(scr[ll + 7 + 2 * imu], 7, 0);
                                                    if imu == 1 {
                                                        xss[nexc + 1 + 2 * nmu + imu] = 0.0;
                                                    } else if imu == nmu {
                                                        xss[nexc + 1 + 2 * nmu + imu] = 1.0;
                                                    } else {
                                                        let del = scr[ll + 6 + 2 * imu] - scr[ll + 4 + 2 * imu];
                                                        let av = (scr[ll + 7 + 2 * imu] + scr[ll + 5 + 2 * imu]) / 2.0;
                                                        xss[nexc + 1 + 2 * nmu + imu] =
                                                            xss[nexc + 1 + 2 * nmu + imu - 1] + del * av;
                                                        xss[nexc + 1 + 2 * nmu + imu] =
                                                            sigfig(xss[nexc + 1 + 2 * nmu + imu], 7, 0);
                                                    }
                                                }
                                                nexc = nexc + 2 + 3 * nmu;
                                            }
                                            // average lab energy
                                            if ig != 1 {
                                                let eavi = xss[nex + 1 + ig];
                                                let avl;
                                                if lang != 2 || na == 0 {
                                                    avl = eavi;
                                                } else {
                                                    let avcm = sqrt(2.0 * eavi / amass);
                                                    let sign = 1.0;
                                                    avl = eavl(akal, amass, avcm, avadd, rkal, sign);
                                                }
                                                let dele = xss[nex + 1 + ig] - xss[nex + ig];
                                                let avav;
                                                if lep == 1 {
                                                    avav = xss[nex + ig + ng] * (avll + avl) / 2.0;
                                                } else {
                                                    avav = (xss[nex + ig + ng] * avll + xss[nex + ig + 1 + ng] * avl) / 2.0;
                                                }
                                                avlab = avlab + avav * dele;
                                                avll = avl;
                                            }
                                        }
                                        // renormalize cummulative probabilities
                                        let renorm = one / xss[nex + 1 + 3 * ng];
                                        for ig in 1..=ng {
                                            xss[nex + 1 + ng + ig] = sigfig(renorm * xss[nex + 1 + ng + ig], 7, 0);
                                            xss[nex + 1 + 2 * ng + ig] = sigfig(renorm * xss[nex + 1 + 2 * ng + ig], 9, 0);
                                        }
                                        scr[llh + 6 + 2 * ie] = ee;
                                        scr[llh + 7 + 2 * ie] = avlab;
                                        if lang == 1 {
                                            nex = nexc;
                                        } else {
                                            nex = nex + 2 + (2 * na + 3) * ng;
                                        }
                                    }

                                    //add in contribution to heating
                                    //for this subsection
                                    nrr = 1;
                                    npp = 2;
                                    for ie in iaa..=nes {
                                        e = xss[esz + ie - 1];
                                        c.terpa(&mut y, e, &mut en, &mut idis, &scr.at(lly), &mut npp, &mut nrr);
                                        scr[lld + ie - iaa] = y * xss[2 + k + ie - iaa];
                                    }
                                    it = nint(xss[pxs]);
                                    nrr = 1;
                                    npp = 2;
                                    for ie in iaa..=nes {
                                        e = xss[esz + ie - 1] / emev;
                                        c.terpa(&mut h, e, &mut en, &mut idis, &scr.at(llh), &mut npp, &mut nrr);
                                        let hh = h * scr[lld + ie - iaa];
                                        xss[phn + 2 + ie - it] = xss[phn + 2 + ie - it] + hh;
                                        for ii in 1..=mtx {
                                            if mfm[ii] == 6 && mtm[ii] == c.mth && nr6[ii] == 0 && xss[tot + ie - 1] != 0.0
                                            {
                                                xss[thn + ie - 1] = xss[thn + ie - 1] - hh / xss[tot + ie - 1];
                                            }
                                        }
                                    }
                                } else if law == 2 {
                                    ll = jscr;
                                    xss[last + 1] = 33.0;
                                    law33(xss, &scr, &mut nex, dlwp, last, q, awr, awp);
                                    c.tab2io(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                                    lep = nint(scr[ll + 3]);
                                    ne = nint(scr[ll + 5]);
                                    for _ie in 1..=ne {
                                        ll = list_more(c, nin, &mut scr, lld);
                                    }
                                } else if law == 4 {
                                    xss[last + 1] = 33.0;
                                    law33(xss, &scr, &mut nex, dlwp, last, q, awr, awp);
                                }
                            }
                        }
                    }
                }

                //--divide the heating contribution by the total xsec
                //--and add it into the total heating, if appropriate
                for ie in it..=nes {
                    if xss[tot + ie - 1] != zero {
                        xss[phn + 2 + ie - it] = xss[phn + 2 + ie - it] / xss[tot + ie - 1];
                    }
                    if ip > 1 {
                        xss[thn + ie - 1] = xss[thn + ie - 1] + xss[phn + 2 + ie - it];
                    }
                    xss[phn + 2 + ie - it] = sigfig(xss[phn + 2 + ie - it], 7, 0);
                }
            }
        }
        let _ = (lep, ll, s);
        let lxs = nex - 1;

        //--convert main energy grid to mev
        for i in 1..=nes {
            xss[esz + i - 1] = sigfig(xss[esz + i - 1] / emev, 7, 0);
            xss[thn + i - 1] = sigfig(xss[thn + i - 1], 7, 0);
        }
        c.closz(nin);

        //--print and write the photonuclear file
        let mut zaid = za as f64 + suff;
        if izaoption == 1 && is > 0 {
            zaid = (za + 300 + 100 * is) as f64 + suff;
        }
        if izaoption == 1 && za == 95242 {
            if is == 0 {
                zaid = (za + 400) as f64 + suff;
            } else if is == 1 {
                zaid = za as f64 + suff;
            }
        }
        let p = &mut self.phn;
        p.hz = if mcnpx == 0 {
            fix(&format!("{}u", ffmt::f(zaid, 9, 2)), 13)
        } else {
            fix(&format!("{}pu ", ffmt::f(zaid, 10, 3)), 13)
        };
        p.aw0 = awr;
        p.tz = 0.0;
        p.hd = format!("  {}", dater());
        p.hm = format!("   mat{}", ffmt::i(matd, 4));
        p.lxs = lxs;
        p.za = za;
        p.nes = nes;
        p.ntr = ntr;
        p.ntype = ntype;
        p.npixs = npixs;
        p.neixs = neixs;
        p.is = is;
        p.iz = iz;
        p.ia = ia;
        p.nxsd = nxsd;
        p.tvn = tvn;
        p.esz = esz;
        p.tot = tot;
        p.non = non;
        p.els = els;
        p.thn = thn;
        p.mtr = mtr;
        p.lqr = lqr;
        p.lsig = lsig;
        p.sig = sig;
        p.ixsa = ixsa;
        p.ixs = ixs;
        p.jxsd = jxsd;
        let hk = self.hk.clone();
        if iprint > 0 {
            self.phnprt(c, xss, &hk);
        }
        self.phnout(c, xss, ityp, nace, ndir, mcnpx, &hk, izn, awn);
    }

    /// The TAB1 head at `scr(llh)` for a heating table of `ne` points.
    fn heat_head(&self, scr: &mut RV, llh: i32, ne: i32) {
        scr[llh] = 0.0;
        scr[llh + 1] = 0.0;
        scr[llh + 2] = 0.0;
        scr[llh + 3] = 0.0;
        scr[llh + 4] = 1.0;
        scr[llh + 5] = ne as f64;
        scr[llh + 6] = ne as f64;
        scr[llh + 7] = 2.0;
    }
}

impl Acer {
    /// `phnfix`: print and or edit an ACE photonuclear file.
    #[allow(clippy::too_many_arguments)]
    pub fn phnfix(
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
            let p = &mut self.phn;
            let mut hz = fix(&p.hz, 13).into_bytes();
            hz[..n_hz].copy_from_slice(rd_a(&r, 0, n_hz).as_bytes());
            p.hz = String::from_utf8_lossy(&hz).into_owned();
            p.aw0 = rd_f(&r, n_hz, 12, 6);
            p.tz = rd_f(&r, n_hz + 13, 11, 4);
            p.hd = rd_a(&r, n_hz + 25, 10);
            let r = c.io.read_line(nin);
            hko = rd_a(&r, 0, 70);
            self.phn.hm = rd_a(&r, 70, 10);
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
            self.phn.set_ints(&v);
            let n = (self.phn.lxs + 3) / 4;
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
            let ph = &mut self.phn;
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
            let lxs = ph.lxs;
            let n = (lxs + ner - 1) / ner;
            let mut l = 0;
            for _ in 1..=n {
                let mut max = lxs - l;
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
        let p = &mut self.phn;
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
            self.phnprt(c, xss, &hk);
        }
        if nout > 0 {
            self.phnout(c, xss, itype, nout, ndir, mcnpx, &hk, izn, awn);
        }
        if nplot != 0 {
            self.phnplo(c, xss, nplot, &hk);
        }
    }

    /// `phnprt`: print ACE photo-nuclear data from memory.
    fn phnprt(&mut self, c: &mut Ctx, xss: &RV, hk: &str) {
        let p = &self.phn;
        let iverf = c.iverf;
        let o = &mut c.io;
        let star = "      ***********************";
        let bar = "      *                     *";
        let sp = |n: usize| " ".repeat(n);
        let i10 = |v: i32| ffmt::i(v, 10);

        //--print information block
        o.so(&format!("1{}", "\n".repeat(7)));
        o.so(&format!("{}zaid {}", sp(38), fix(&p.hz, 13)));
        o.so(&format!("{}awr{}", sp(39), ffmt::f(p.aw0, 10, 3)));
        o.so(&format!("{}{}temp{}", star, sp(9), ffmt::e1p(p.tz, 10, 2)));
        o.so(&format!("{}{}date{}", bar, sp(9), fix(&p.hd, 10)));
        o.so(&format!("      *    photo-nuclear    *{}mat{}", sp(10), fix(&p.hm, 10)));
        o.so(bar);
        o.so(&format!("      *   ace format file   *{}lxs{}", sp(10), i10(p.lxs)));
        o.so(&format!("{}{}za{}", bar, sp(11), i10(p.za)));
        o.so(&format!("      *     processed by    *{}nes{}", sp(10), i10(p.nes)));
        o.so(&format!("{}{}ntr{}", bar, sp(10), i10(p.ntr)));
        o.so(&format!("      *        njoy         *{}ntype{}", sp(8), i10(p.ntype)));
        o.so(&format!("{}{}npixs{}", bar, sp(8), i10(p.npixs)));
        o.so(&format!("{}{}neixs{}", star, sp(8), i10(p.neixs)));
        o.so(&format!("{}z{}", sp(41), i10(p.iz)));
        o.so(&format!("{}a{}", sp(41), i10(p.ia)));
        o.so(&format!("{}s{}", sp(41), i10(p.is)));
        o.so(&format!("{}tvn{}", sp(39), i10(p.tvn)));
        o.so(&format!("{}esz{}", sp(39), i10(p.esz)));
        o.so(&format!("{}mtr{}", sp(39), i10(p.mtr)));
        o.so(&format!("{}lqr{}", sp(39), i10(p.lqr)));
        o.so(&format!("{}lsig{}", sp(38), i10(p.lsig)));
        o.so(&format!("{}sig{}\n\n", sp(39), i10(p.sig)));
        o.so(&format!("      hk--- {}\n\n\n", fix(hk, 70)));

        let (ntr, nes, esz, tot, non, els, thn, mtr, lqr, lsig, sig, ntype, ixsa, neixs) = (
            p.ntr, p.nes, p.esz, p.tot, p.non, p.els, p.thn, p.mtr, p.lqr, p.lsig, p.sig, p.ntype, p.ixsa, p.neixs,
        );
        let gname = |mt: i32| -> String {
            let mut name = fix(&mtname(iverf, mt, 0), 10).into_bytes();
            if name[0] == b'(' {
                name[1] = b'g';
            }
            String::from_utf8_lossy(&name).into_owned()
        };

        //--photonuclear reaction descriptions
        o.so("\n\n       photonuclear reactions\n       ----------------------");
        o.so(&format!(
            "\n       reaction        mt      lsig                 emin           emax              q\n       --------        --      ----         ------------   ------------   ------------"
        ));
        for i in 1..=ntr {
            let k = nint(xss[lsig + i - 1] + sig as f64 - 1.0);
            let iaa = nint(xss[k]);
            let ib = iaa + nint(xss[k + 1]) - 1;
            let ic = nint(xss[mtr + i - 1]);
            let name = gname(ic);
            let i1 = nint(xss[mtr + i - 1]);
            let i3 = nint(xss[lsig + i - 1]);
            o.so(&format!(
                "       {}{}{}      {}{}{}",
                name,
                ffmt::i(i1, 8),
                ffmt::i(i3, 10),
                ffmt::e1p(xss[esz + iaa - 1], 15, 6),
                ffmt::e1p(xss[esz + ib - 1], 15, 6),
                ffmt::e1p(xss[lqr + i - 1], 15, 6)
            ));
        }

        //--print principal cross sections
        for i in 1..=nes {
            if i % 57 == 1 {
                o.so(&format!(
                    "1\n     i     energy            total         nonelastic     elastic        heating\n   ---   --------------{}",
                    "   ------------".repeat(4)
                ));
            }
            let e15 = |x: f64| ffmt::e1p(x, 15, 6);
            let mut s = format!("{}{}{}{}", ffmt::i(i, 6), ffmt::e1p(xss[esz + i - 1], 17, 8), e15(xss[tot + i - 1]), e15(xss[non + i - 1]));
            if els == 0 && thn == 0 {
            } else if els == 0 {
                s.push_str(&sp(15));
                s.push_str(&e15(xss[thn + i - 1]));
            } else if thn == 0 {
                s.push_str(&e15(xss[els + i - 1]));
            } else {
                s.push_str(&e15(xss[els + i - 1]));
                s.push_str(&e15(xss[thn + i - 1]));
            }
            o.so(&s);
        }

        //--print reaction cross sections
        let list = (ntr + 5) / 6;
        for l in 1..=list {
            let na = (l - 1) * 6 + 1;
            let nb = (na + 5).min(ntr);
            let nc = nb - na + 1;
            let mut iaa = nes;
            let mut ib = 1;
            let mut imn = [0i32; 8];
            let mut imx = [0i32; 8];
            let mut loc = [0i32; 8];
            let mut title: Vec<String> = Vec::new();
            let mut j = 1usize;
            for n in na..=nb {
                let mut k = nint(xss[lsig + n - 1] + sig as f64 - 1.0);
                imn[j] = nint(xss[k]);
                iaa = iaa.min(imn[j]);
                k += 1;
                loc[j] = k;
                imx[j] = imn[j] + nint(xss[k]) - 1;
                ib = ib.max(imx[j]);
                let kk = nint(xss[mtr + n - 1]).abs();
                title.push(gname(kk));
                j += 1;
            }
            for m in iaa..=ib {
                if (m + 1 - iaa) % 57 == 1 {
                    let mut s = "1\n    i     energy           ".to_string();
                    for (ii, t) in title.iter().enumerate() {
                        if ii > 0 {
                            s.push_str(&sp(5));
                        }
                        s.push_str(t);
                    }
                    o.so(&s);
                    let mut s = "   ---   --------------".to_string();
                    for _ in 0..nc {
                        s.push_str("   ------------");
                    }
                    o.so(&s);
                }
                let mut s = format!(" {}{}", ffmt::i(m, 5), ffmt::e1p(xss[esz + m - 1], 17, 8));
                for i in 1..=nc as usize {
                    if m >= imn[i] && m <= imx[i] {
                        let j = loc[i] + m - imn[i] + 1;
                        s.push_str(&ffmt::e1p(xss[j], 15, 6));
                    } else {
                        s.push_str(&sp(15));
                    }
                }
                o.so(&s);
            }
        }

        //--print particle production data
        let pname = |ipt: i32| -> &'static str {
            match ipt {
                1 => "neutron",
                2 => "photon",
                9 => "proton",
                31 => "deuteron",
                32 => "triton",
                33 => "he-3",
                34 => "alpha",
                _ => "",
            }
        };
        for i in 1..=ntype {
            let ipt = nint(xss[ixsa + neixs * (i - 1)]);
            let ntrp = nint(xss[ixsa + neixs * (i - 1) + 1]);
            if !pname(ipt).is_empty() {
                o.so(&format!("1\n\n ********** {} production **********", pname(ipt)));
            }

            //--print reaction information for this type
            let g = |k: i32| nint(xss[ixsa + neixs * (i - 1) + k]);
            let (pxs, phn, mtrp, tyrp, lsigp, sigp, landp, andp, ldlwp, dlwp) =
                (g(2), g(3), g(4), g(5), g(6), g(7), g(8), g(9), g(10), g(11));
            o.so("\n   mtrp   tyrp   lsigp   landp   ldlwp\n   ----   ----   -----   -----   -----");
            for imt in 1..=ntrp {
                o.so(&format!(
                    "{}{}{}{}{}",
                    ffmt::i(nint(xss[mtrp + imt - 1]), 7),
                    ffmt::i(nint(xss[tyrp + imt - 1]), 7),
                    ffmt::i(nint(xss[lsigp + imt - 1]), 8),
                    ffmt::i(nint(xss[landp + imt - 1]), 8),
                    ffmt::i(nint(xss[ldlwp + imt - 1]), 8)
                ));
            }

            //--print production cross section and heating
            let iaa = nint(xss[pxs]);
            let naa = nint(xss[pxs + 1]);
            o.so(&format!(
                "\n production cross section\n    ie         energy             xs        heating\n  ----{}",
                "  -------------".repeat(3)
            ));
            for ie in 1..=naa {
                let e = xss[esz + iaa + ie - 2];
                let xs = xss[pxs + 1 + ie];
                let heat = xss[phn + 1 + ie];
                o.so(&format!(
                    "{}{}{}{}",
                    ffmt::i(iaa + ie - 1, 6),
                    ffmt::e1p(e, 15, 6),
                    ffmt::e1p(xs, 15, 6),
                    ffmt::e1p(heat, 15, 6)
                ));
            }

            //--print production distributions
            if !pname(ipt).is_empty() {
                o.so(&format!("1\n {} production distributions", pname(ipt)));
            }

            //--loop over mts contributing to this production
            for imt in 1..=ntrp {
                let mt = nint(xss[mtrp + imt - 1]);
                o.so(&format!("\n contributions from mt={} ------->", ffmt::i(mt, 3)));
                let l1 = nint(xss[lsigp + imt - 1]);
                let l2 = sigp + l1 - 1;
                let ne = nint(xss[l2 + 3]);
                o.so("\n   yields:\n\n              energy         yield\n        ------------  ------------");
                for ii in 1..=ne {
                    o.so(&format!(
                        "      {}{}",
                        ffmt::e1p(xss[l2 + 4 + ii - 1], 14, 6),
                        ffmt::e1p(xss[l2 + 4 + ne + ii - 1], 14, 6)
                    ));
                }
                let mut ll = nint(xss[landp + imt - 1]);

                //--angular distributions
                if ll > 0 {
                    o.so("\n   angular distribution:");
                    ll = ll + andp - 1;
                    let ne = nint(xss[ll]);
                    let na = ll;
                    let nb = na + ne;

                    //--check on elastic format
                    let k = nint(xss[nb + 1]);
                    if k >= 0 {
                        //--equally-probable bins format
                        let list = (ne + 7) / 8;
                        let nbin1 = 33;
                        for l in 1..=list {
                            let iaa = (l - 1) * 8 + 1;
                            let ib = ne.min(iaa + 7);
                            let ic = ib - iaa + 1;
                            let mut loc = [0i32; 9];
                            let mut j = 1usize;
                            for m in iaa..=ib {
                                let mut k = nint(xss[m + nb]);
                                if k > 0 {
                                    k += andp;
                                }
                                loc[j] = k;
                                j += 1;
                            }
                            if l == 1 {
                                o.so(&format!("      ne ={}", ffmt::i(ne, 4)));
                                o.so("");
                            }
                            o.so(&format!("      {}", "    energy    ".repeat(ic as usize)));
                            // the Fortran prints xss(i+na) with the outer
                            // (particle type) index i
                            let mut s = sp(5);
                            for _ in iaa..=ib {
                                s.push_str(&ffmt::e1p(xss[i + na], 14, 5));
                            }
                            o.so(&s);
                            o.so("\n");
                            for j in 1..=nbin1 {
                                let mut s = format!(" {}", ffmt::i(j, 4));
                                for m in 1..=ic as usize {
                                    if loc[m] != 0 {
                                        let ii = loc[m] + j - 1;
                                        s.push_str(&ffmt::e1p(xss[ii], 14, 5));
                                    } else {
                                        s.push_str(&sp(14));
                                    }
                                }
                                o.so(&s);
                            }
                        }
                    } else {
                        //--cummulative-distribution format
                        o.so(&format!("      ne ={}", ffmt::i(ne, 4)));
                        for ii in 1..=ne {
                            let e = xss[na + ii];
                            let mut k = nint(xss[nb + ii].abs()) + andp - 1;
                            let intt = nint(xss[k]);
                            let np = nint(xss[k + 1]);
                            k += 1;
                            o.so(&format!(
                                "\n      incident particle energy ={}    int ={}    np ={}",
                                ffmt::e1p(e, 14, 6),
                                ffmt::i(intt, 2),
                                ffmt::i(np, 4)
                            ));
                            o.so(&format!(
                                "\n            cosine             pdf             cdf          cosine             pdf             cdf\n  {}",
                                "    ------------".repeat(6)
                            ));
                            let mut j = 1;
                            while j <= np {
                                let e16 = |x: f64| ffmt::e1p(x, 16, 6);
                                if j < np {
                                    o.so(&format!(
                                        "  {}{}{}{}{}{}",
                                        e16(xss[k + j]),
                                        e16(xss[k + np + j]),
                                        e16(xss[k + 2 * np + j]),
                                        e16(xss[k + j + 1]),
                                        e16(xss[k + np + j + 1]),
                                        e16(xss[k + 2 * np + j + 1])
                                    ));
                                } else {
                                    o.so(&format!(
                                        "  {}{}{}",
                                        e16(xss[k + j]),
                                        e16(xss[k + np + j]),
                                        e16(xss[k + 2 * np + j])
                                    ));
                                }
                                j += 2;
                            }
                        }
                    }
                }

                //--energy and energy-angle distributions
                let l1 = nint(xss[ldlwp + imt - 1]);
                let mut l2 = dlwp + l1 - 1;
                let mut ln = 1;
                while ln != 0 {
                    ln = nint(xss[l2]);
                    let law = nint(xss[l2 + 1]);
                    o.so(&format!("\n   distributions (law{}):", ffmt::i(law, 2)));
                    let l3 = dlwp + nint(xss[l2 + 2]) - 1;
                    let mut l;

                    //--fractional probability for this law
                    if ln != 0 || l2 != dlwp + l1 - 1 {
                        l = l2 + 3;
                        o.so("        probability of law");
                        let j = nint(xss[l]);
                        o.so(&format!("            nr ={}", ffmt::i(j, 4)));
                        if j > 0 {
                            let v: Vec<i32> = (1..=j).map(|ii| nint(xss[l + ii])).collect();
                            o.so(&i5_lines("nbt(i=1,nr) = ", &v));
                            l += j;
                            let v: Vec<i32> = (1..=j).map(|ii| nint(xss[l + ii])).collect();
                            o.so(&i5_lines("int(i=1,nr) = ", &v));
                            l += j;
                        }
                        l += 1;
                        let j = nint(xss[l]);
                        o.so(&format!("            ne ={}", ffmt::i(j, 4)));
                        let v: Vec<f64> = (1..=j).map(|ii| xss[l + ii]).collect();
                        o.so(&e_lines("e(i=1,ne) =   ", 0, 6, &v));
                        l += j;
                        let v: Vec<f64> = (1..=j).map(|ii| xss[l + ii]).collect();
                        o.so(&e_lines("p(i=1,ne) =   ", 0, 6, &v));
                        o.so("        data for law");
                    }

                    //--law=4
                    if law == 4 || law == 44 || law == 61 {
                        let ne = nint(xss[l3 + 1]);
                        l = l3 + 2 + 2 * ne;
                        for ie in 1..=ne {
                            let e2 = xss[l3 + 2 + ie - 1];
                            let mut loci = nint(xss[l3 + 2 + ne + ie - 1]) + dlwp - 1;
                            let intt = nint(xss[loci]) % 10;
                            let mut nd = nint(xss[loci] / 10.0);
                            if law == 44 {
                                nd = 0;
                            }
                            let nn = nint(xss[loci + 1]);
                            loci += 1;
                            let head = format!(
                                "\n       incident energy = {}   intt ={}    nd = {}    np = {}",
                                ffmt::e1p(e2, 14, 6),
                                ffmt::i(intt, 2),
                                ffmt::i(nd, 4),
                                ffmt::i(nn, 4)
                            );
                            let e14 = |x: f64| ffmt::e1p(x, 14, 6);
                            if law == 4 {
                                o.so(&format!(
                                    "{}\n\n         energy           pdf           cdf        energy           pdf           cdf\n {}",
                                    head,
                                    "  ------------".repeat(6)
                                ));
                                let mut j = 1;
                                while j <= nn {
                                    if j < nn {
                                        o.so(&format!(
                                            " {}{}{}{}{}{}",
                                            e14(xss[j + loci]),
                                            e14(xss[j + nn + loci]),
                                            e14(xss[j + 2 * nn + loci]),
                                            e14(xss[j + 1 + loci]),
                                            e14(xss[j + 1 + nn + loci]),
                                            e14(xss[j + 1 + 2 * nn + loci])
                                        ));
                                    } else {
                                        o.so(&format!(
                                            " {}{}{}",
                                            e14(xss[j + loci]),
                                            e14(xss[j + nn + loci]),
                                            e14(xss[j + 2 * nn + loci])
                                        ));
                                    }
                                    j += 2;
                                }
                                l += 3 * nn;
                            } else if law == 44 {
                                let mut s = format!(
                                    "{}\n\n         energy           pdf           cdf             r             a\n {}\n",
                                    head,
                                    "  ------------".repeat(5)
                                );
                                for j in 1..=nn {
                                    if j > 1 {
                                        s.push('\n');
                                    }
                                    s.push(' ');
                                    for m in 0..5 {
                                        s.push_str(&e14(xss[j + m * nn + loci]));
                                    }
                                }
                                o.so(&s);
                                l += 4 * nn;
                            } else {
                                o.so(&head);
                                for ip in 1..=nn {
                                    o.so(&format!(
                                        "\n       secondary energy = {}\n{}pdf = {}\n{}cdf = {}",
                                        e14(xss[ip + loci]),
                                        sp(20),
                                        e14(xss[ip + nn + loci]),
                                        sp(20),
                                        e14(xss[ip + 2 * nn + loci])
                                    ));
                                    let locj = nint(xss[ip + 3 * nn + loci] + dlwp as f64 - 1.0);
                                    if locj != 0 {
                                        let intmu = nint(xss[locj]);
                                        let nmu = nint(xss[locj + 1]);
                                        o.so(&format!(
                                            "{}intmu = {}\n{}nmu = {}\n         cosine           pdf           cdf        cosine           pdf           cdf\n   ------------  ------------  ------------  ------------  ------------  ------------",
                                            sp(18),
                                            ffmt::i(intmu, 8),
                                            sp(20),
                                            ffmt::i(nmu, 8)
                                        ));
                                        let mut imu = 1;
                                        while imu <= nmu {
                                            if imu == nmu {
                                                o.so(&format!(
                                                    " {}{}{}",
                                                    e14(xss[locj + 1 + imu]),
                                                    e14(xss[locj + 1 + nmu + imu]),
                                                    e14(xss[locj + 1 + 2 * nmu + imu])
                                                ));
                                            } else {
                                                o.so(&format!(
                                                    " {}{}{}{}{}{}",
                                                    e14(xss[locj + 1 + imu]),
                                                    e14(xss[locj + 1 + nmu + imu]),
                                                    e14(xss[locj + 1 + 2 * nmu + imu]),
                                                    e14(xss[locj + 1 + imu + 1]),
                                                    e14(xss[locj + 1 + nmu + imu + 1]),
                                                    e14(xss[locj + 1 + 2 * nmu + imu + 1])
                                                ));
                                            }
                                            imu += 2;
                                        }
                                    } else {
                                        o.so(" angular distribution is isotropic");
                                    }
                                }
                                l += 4 * nn;
                            }
                        }
                        l2 = l;

                    //--law=7 or 9
                    } else if law == 7 || law == 9 {
                        l = l3;
                        let j = nint(xss[l]);
                        o.so(&format!("            nr ={}", ffmt::i(j, 4)));
                        if j != 0 {
                            let v: Vec<i32> = (1..=j).map(|ii| nint(xss[l + ii])).collect();
                            o.so(&i5_lines("nbt(i=1,nr) = ", &v));
                            l += j;
                            let v: Vec<i32> = (1..=j).map(|ii| nint(xss[l + ii])).collect();
                            o.so(&i5_lines("int(i=1,nr) = ", &v));
                            l += j;
                        }
                        l += 1;
                        let j = nint(xss[l]);
                        o.so(&format!("            ne ={}", ffmt::i(j, 4)));
                        let v: Vec<f64> = (1..=j).map(|ii| xss[l + ii]).collect();
                        o.so(&e_lines("e(i=1,ne) = ", 16, 5, &v));
                        l += j;
                        let v: Vec<f64> = (1..=j).map(|ii| xss[l + ii]).collect();
                        o.so(&e_lines("theta(i=1,ne) = ", 12, 5, &v));
                        l = l + j + 1;
                        o.so(&format!("            u =  {}{}", sp(9), ffmt::e1p(xss[l], 14, 6)));
                        l2 = l + 1;

                    //--law=33
                    } else if law == 33 {
                        o.so(&format!(
                            "            eout = c*(e-ec)   ec ={}     c ={}",
                            ffmt::e1p(xss[l3], 14, 6),
                            ffmt::e1p(xss[l3 + 1], 14, 6)
                        ));

                    //--law not installed
                    } else {
                        c.error("phnprt", "law not installed", " ");
                    }
                }
            }
        }
    }

    /// `phnout`: write photo-nuclear ACE data to output and directory
    /// files.
    #[allow(clippy::too_many_arguments)]
    fn phnout(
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
        let (lrec, nern);

        //--open the output file
        if itype == 1 {
            c.openz(nout, 1);
        }
        if itype == 2 {
            c.openz(-nout, 1);
        }

        //--write type-1 header block
        if itype == 1 {
            let p = &self.phn;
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
            let (esz, nes, els, thn, mtr, ntr, lqr, lsig, sig, ntype, ixsa, neixs) =
                (p.esz, p.nes, p.els, p.thn, p.mtr, p.ntr, p.lqr, p.lsig, p.sig, p.ntype, p.ixsa, p.neixs);

            //--esz block
            let mut l = 1;
            self.advance_to_locator(c, xss, nout, &mut l, esz);
            self.write_real_list(c, xss, nout, &mut l, 2 * nes);

            //--els block
            if els != 0 {
                self.advance_to_locator(c, xss, nout, &mut l, els);
                self.write_real_list(c, xss, nout, &mut l, nes);
            }

            //--thn block
            if thn != 0 {
                self.advance_to_locator(c, xss, nout, &mut l, thn);
                self.write_real_list(c, xss, nout, &mut l, nes);
            }

            //--mtr block
            self.advance_to_locator(c, xss, nout, &mut l, mtr);
            self.write_integer_list(c, xss, nout, &mut l, ntr);

            //--lqr block
            self.advance_to_locator(c, xss, nout, &mut l, lqr);
            self.write_real_list(c, xss, nout, &mut l, ntr);

            //--lsig block
            self.advance_to_locator(c, xss, nout, &mut l, lsig);
            let mut rlocator = l;
            self.write_integer_list(c, xss, nout, &mut l, ntr);

            //--sig block
            self.advance_to_locator(c, xss, nout, &mut l, sig);
            for _ in 1..=ntr {
                self.advance_to_locator(c, xss, nout, &mut l, sig + nint(xss[rlocator]) - 1);
                self.write_integer(c, xss, nout, &mut l);
                let ne = nint(xss[l]);
                self.write_integer(c, xss, nout, &mut l);
                self.write_real_list(c, xss, nout, &mut l, ne);
                rlocator += 1;
            }

            //--particle production blocks
            if ntype > 0 {
                //--ixs arrays
                self.advance_to_locator(c, xss, nout, &mut l, ixsa);
                let mut plocator = l;
                self.write_integer_list(c, xss, nout, &mut l, neixs * ntype);

                //--loop over the ntype productions
                for _ in 1..=ntype {
                    let g = |k: i32| nint(xss[plocator + k]);
                    let (ntrp, pxs, phn, mtrp, tyrp, lsigp, sigp, landp, andp, ldlwp, dlwp) =
                        (g(1), g(2), g(3), g(4), g(5), g(6), g(7), g(8), g(9), g(10), g(11));

                    //--pxs and phn blocks
                    for loc in [pxs, phn] {
                        self.advance_to_locator(c, xss, nout, &mut l, loc);
                        self.write_integer(c, xss, nout, &mut l);
                        let ne = nint(xss[l]);
                        self.write_integer(c, xss, nout, &mut l);
                        self.write_real_list(c, xss, nout, &mut l, ne);
                    }

                    //--mtrp and tyrp blocks
                    self.advance_to_locator(c, xss, nout, &mut l, mtrp);
                    self.write_integer_list(c, xss, nout, &mut l, ntrp);
                    self.advance_to_locator(c, xss, nout, &mut l, tyrp);
                    self.write_integer_list(c, xss, nout, &mut l, ntrp);

                    //--lsigp block
                    self.advance_to_locator(c, xss, nout, &mut l, lsigp);
                    let mut rlocator = l;
                    self.write_integer_list(c, xss, nout, &mut l, ntrp);

                    //--sigp block
                    self.advance_to_locator(c, xss, nout, &mut l, sigp);
                    for _ in 1..=ntrp {
                        self.advance_to_locator(c, xss, nout, &mut l, sigp + nint(xss[rlocator]) - 1);
                        let mftype = nint(xss[l]);
                        self.write_integer(c, xss, nout, &mut l);
                        if mftype == 13 {
                            self.write_integer(c, xss, nout, &mut l);
                            let ne = nint(xss[l]);
                            self.write_integer(c, xss, nout, &mut l);
                            self.write_real_list(c, xss, nout, &mut l, ne);
                        } else {
                            self.write_integer(c, xss, nout, &mut l);
                            let nr = nint(xss[l]);
                            self.write_integer(c, xss, nout, &mut l);
                            if nr > 0 {
                                self.write_integer_list(c, xss, nout, &mut l, 2 * nr);
                            }
                            let ne = nint(xss[l]);
                            self.write_integer(c, xss, nout, &mut l);
                            self.write_real_list(c, xss, nout, &mut l, 2 * ne);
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
                        let nn = nint(xss[rlocator]);
                        if nn > 0 {
                            self.advance_to_locator(c, xss, nout, &mut l, andp + nn - 1);
                            let ne = nint(xss[l]);
                            self.write_integer(c, xss, nout, &mut l);
                            self.write_real_list(c, xss, nout, &mut l, ne);
                            let mut ielocator = l;
                            self.write_integer_list(c, xss, nout, &mut l, ne);
                            for _ in 1..=ne {
                                let nn = nint(xss[ielocator]);
                                self.advance_to_locator(c, xss, nout, &mut l, andp + nn.abs() - 1);
                                if nn > 0 {
                                    self.write_real_list(c, xss, nout, &mut l, 33);
                                } else if nn < 0 {
                                    self.write_integer(c, xss, nout, &mut l);
                                    let np = nint(xss[l]);
                                    self.write_integer(c, xss, nout, &mut l);
                                    self.write_real_list(c, xss, nout, &mut l, 3 * np);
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
                        let nn = nint(xss[rlocator]);
                        if nn > 0 {
                            self.advance_to_locator(c, xss, nout, &mut l, dlwp + nn - 1);
                            let mut lnw = 1;
                            while lnw != 0 {
                                lnw = nint(xss[l]);
                                self.write_integer(c, xss, nout, &mut l);
                                let law = nint(xss[l]);
                                self.write_integer(c, xss, nout, &mut l);
                                self.write_integer(c, xss, nout, &mut l);
                                let nr = nint(xss[l]);
                                self.write_integer(c, xss, nout, &mut l);
                                if nr > 0 {
                                    self.write_integer_list(c, xss, nout, &mut l, 2 * nr);
                                }
                                let ne = nint(xss[l]);
                                self.write_integer(c, xss, nout, &mut l);
                                self.write_real_list(c, xss, nout, &mut l, 2 * ne);

                                if law == 4 || law == 44 || law == 61 {
                                    let nr = nint(xss[l]);
                                    self.write_integer(c, xss, nout, &mut l);
                                    if nr > 0 {
                                        self.write_integer_list(c, xss, nout, &mut l, 2 * nr);
                                    }
                                    let ne = nint(xss[l]);
                                    self.write_integer(c, xss, nout, &mut l);
                                    self.write_real_list(c, xss, nout, &mut l, ne);
                                    let mut ielocator = l;
                                    self.write_integer_list(c, xss, nout, &mut l, ne);
                                    for _ in 1..=ne {
                                        self.advance_to_locator(c, xss, nout, &mut l, dlwp + nint(xss[ielocator]) - 1);
                                        self.write_integer(c, xss, nout, &mut l);
                                        let np = nint(xss[l]);
                                        self.write_integer(c, xss, nout, &mut l);
                                        if law == 44 {
                                            self.write_real_list(c, xss, nout, &mut l, 5 * np);
                                        } else {
                                            self.write_real_list(c, xss, nout, &mut l, 3 * np);
                                        }
                                        if law == 61 {
                                            let mut oelocator = l;
                                            self.write_integer_list(c, xss, nout, &mut l, np);
                                            for _ in 1..=np {
                                                self.advance_to_locator(
                                                    c,
                                                    xss,
                                                    nout,
                                                    &mut l,
                                                    dlwp + nint(xss[oelocator]) - 1,
                                                );
                                                self.write_integer(c, xss, nout, &mut l);
                                                let nmu = nint(xss[l]);
                                                self.write_integer(c, xss, nout, &mut l);
                                                self.write_real_list(c, xss, nout, &mut l, 3 * nmu);
                                                oelocator += 1;
                                            }
                                        }
                                        ielocator += 1;
                                    }
                                } else if law == 7 || law == 9 {
                                    let nr = nint(xss[l]);
                                    self.write_integer(c, xss, nout, &mut l);
                                    if nr > 0 {
                                        self.write_integer_list(c, xss, nout, &mut l, 2 * nr);
                                    }
                                    let ne = nint(xss[l]);
                                    self.write_integer(c, xss, nout, &mut l);
                                    self.write_real_list(c, xss, nout, &mut l, 2 * ne);
                                    self.write_real(c, xss, nout, &mut l);
                                } else if law == 33 {
                                    self.write_real(c, xss, nout, &mut l);
                                    self.write_real(c, xss, nout, &mut l);
                                } else {
                                    let text = format!("Undefined law for dlwp block: {}", ffmt::i(law, 3));
                                    c.error("phnout", &text, " ");
                                }
                            }
                        }
                        rlocator += 1;
                    }
                    plocator += neixs;
                }
            }
            self.typen(c, xss, 0, nout, 3);
            nern = 0;
            lrec = 0;
            c.closz(nout);

        //--type-2 format
        } else {
            let p = &self.phn;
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
            let mut nn = p.lxs;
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
            c.closz(nout);
        }

        //--output directory for mcnp
        let p = &self.phn;
        c.openz(ndir, 1);
        let s = format!(
            "{}{} filename route{} 1 {}{}{}{}",
            &fix(&p.hz, 13)[..n_hz],
            ffmt::f(p.aw0, 12, 6),
            ffmt::i(itype, 2),
            ffmt::i(p.lxs, 8),
            ffmt::i(lrec, 6),
            ffmt::i(nern, 6),
            ffmt::e1p(p.tz, 10, 3)
        );
        c.io.write_line(ndir, &s);
        c.closz(ndir);
    }
}

impl Acer {
    /// `phnplo`: do standard plots of an ACE photonuclear file (VIEWR
    /// input).
    fn phnplo(&mut self, c: &mut Ctx, xss: &RV, nout: i32, hk: &str) {
        let p = &self.phn;
        let (nes, esz, non, els, thn, ntr, mtr, lsig, sig, ntype, ixsa) =
            (p.nes, p.esz, p.non, p.els, p.thn, p.ntr, p.mtr, p.lsig, p.sig, p.ntype, p.ixsa);
        let big = 1.0e10f64;
        let delta = 0.01f64;
        let up = 1.01f64;
        let dn = 0.99f64;
        let eps = 1.0e-5f64;
        let zero = 0.0f64;
        let one = 1.0f64;
        let q = "'";
        let w = |c: &mut Ctx, s: &str| c.io.write_line(nout, s);
        let p1 = |a: f64| format!("{}/", ffmt::e1p(a, 14, 6));
        let p2 = |a: f64, b: f64| format!("{}{}/", ffmt::e1p(a, 14, 6), ffmt::e1p(b, 14, 6));
        let p3 = |a: f64, b: f64, d: f64| format!("{}{}{}/", ffmt::e1p(a, 12, 3), ffmt::e1p(b, 12, 3), ffmt::e1p(d, 12, 3));
        let tag = |a: f64, b: f64| format!("1 0 2 1{}{}/", ffmt::e(a, 12, 4), ffmt::e(b, 12, 4));
        let iverf = c.iverf;
        let gname = |mt: i32| -> String {
            let mut name = fix(&mtname(iverf, mt, 0), 10).into_bytes();
            if name[0] == b'(' {
                name[1] = b'g';
            }
            String::from_utf8_lossy(&name).into_owned()
        };
        let pl = |ipt: i32, photons: &str| -> Option<String> {
            let s = match ipt {
                1 => "neutrons",
                2 => photons,
                9 => "protons",
                31 => "deuterons",
                32 => "tritons",
                33 => "he-3",
                34 => "alphas",
                _ => return None,
            };
            Some(s.to_string())
        };
        let hb = fix(hk, 70);
        let mut it = 1usize;
        let set_it = |it: &mut usize| {
            for (i, ch) in hb.bytes().enumerate() {
                if ch != b' ' {
                    *it = i + 1;
                }
            }
        };
        let (mut major, mut minor) = (0i32, 0i32);

        //--default colors
        let ipcol = 2;
        let iwcol = 3;

        //--start the viewr input text
        c.openz(nout, 1);
        w(c, &format!("1 2 .30{}/", ffmt::i(ipcol, 3)));

        //--plot lin-lin total, nonelastic, and elastic (if any)
        let mut xmin = big;
        let mut xmax = 0.0;
        let mut ymin = big;
        let mut ymax = -big;
        for i in 1..=nes {
            let e = xss[esz - 1 + i];
            let stot = xss[esz + nes - 1 + i];
            if e < xmin {
                xmin = e;
            }
            if e > xmax {
                xmax = e;
            }
            if stot < ymin {
                ymin = stot;
            }
            if stot > ymax {
                ymax = stot;
            }
            if els != 0 {
                let snon = xss[non - 1 + i];
                if snon < ymin {
                    ymin = snon;
                }
                if snon > ymax {
                    ymax = snon;
                }
                let selas = xss[els - 1 + i];
                if selas < ymin {
                    ymin = selas;
                }
                if selas > ymax {
                    ymax = selas;
                }
            }
        }
        ascle(4, &mut xmin, &mut xmax, &mut major, &mut minor);
        let mut xstep = (xmax - xmin) / major as f64;
        ascle(4, &mut ymin, &mut ymax, &mut major, &mut minor);
        let mut ystep = (ymax - ymin) / major as f64;
        w(c, &format!("1{}/", ffmt::i(iwcol, 3)));
        it = 1;
        set_it(&mut it);
        w(c, &format!("{q}<{}>{q}/", &hb[..it]));
        w(c, &format!("{q}<p>rincipal cross sections{q}/"));
        let mut xtag = 95.0 * xmin / 100.0 + 5.0 * xmax / 100.0;
        let mut test = 30.0;
        if xmax > test {
            xtag = 35.0 * xmin / 100.0 + 65.0 * xmax / 100.0;
        }
        let mut ytag = ymin / 10.0 + 9.0 * ymax / 10.0;
        w(c, &tag(xtag, ytag));
        w(c, &p3(xmin, xmax, xstep));
        w(c, &format!("{q}<e>nergy (<m>e<v>){q}/"));
        w(c, &p3(ymin, ymax, ystep));
        w(c, &format!("{q}<c>ross section (barns){q}/"));
        w(c, "/");
        w(c, "/");
        w(c, &format!("{q}total{q}/"));
        w(c, "0/");
        for i in 1..=nes {
            w(c, &p2(xss[esz - 1 + i], xss[esz + nes - 1 + i]));
        }
        w(c, "/");
        if els > 0 {
            w(c, "2/");
            w(c, "/");
            w(c, "0 0 1/");
            w(c, &format!("{q}nonelastic{q}/"));
            w(c, "0/");
            for i in 1..=nes {
                w(c, &p2(xss[esz - 1 + i], xss[non - 1 + i]));
            }
            w(c, "/");
            w(c, "3/");
            w(c, "/");
            w(c, "0 0 2/");
            w(c, &format!("{q}elastic{q}/"));
            w(c, "0/");
            for i in 1..=nes {
                w(c, &p2(xss[esz - 1 + i], xss[els - 1 + i]));
            }
            w(c, "/");
        }

        //--plot lin-lin partial cross sections
        if ntr > 1 {
            xmin = big;
            xmax = 0.0;
            ymin = big;
            ymax = -big;
            for i in 1..=ntr {
                let k = nint(xss[lsig + i - 1] + sig as f64 - 1.0);
                let n = nint(xss[k + 1]);
                let iaa = nint(xss[k]);
                for j in 1..=n {
                    let x = xss[iaa + j - 1];
                    let y = xss[k + 2 + j - 1];
                    if y != zero || j <= 1 {
                        if x < xmin {
                            xmin = x;
                        }
                        if x > xmax {
                            xmax = x;
                        }
                        if y < ymin {
                            ymin = y;
                        }
                        if y > ymax {
                            ymax = y;
                        }
                    }
                }
            }
            ascle(4, &mut xmin, &mut xmax, &mut major, &mut minor);
            xstep = (xmax - xmin) / major as f64;
            ascle(4, &mut ymin, &mut ymax, &mut major, &mut minor);
            ystep = (ymax - ymin) / major as f64;
            w(c, &format!("1{}/", ffmt::i(iwcol, 3)));
            it = 1;
            set_it(&mut it);
            w(c, &format!("{q}<{}>{q}/", &hb[..it]));
            w(c, &format!("{q}<p>artial cross sections{q}/"));
            xtag = 95.0 * xmin / 100.0 + 5.0 * xmax / 100.0;
            test = 30.0;
            if xmax > test {
                xtag = 35.0 * xmin / 100.0 + 65.0 * xmax / 100.0;
            }
            ytag = ymin / 10.0 + 9.0 * ymax / 10.0;
            w(c, &tag(xtag, ytag));
            w(c, &p3(xmin, xmax, xstep));
            w(c, &format!("{q}<e>nergy (<m>e<v>){q}/"));
            w(c, &p3(ymin, ymax, ystep));
            w(c, &format!("{q}<c>ross section (barns){q}/"));
            w(c, "/");
            for ii in 1..=ntr {
                let mt = nint(xss[mtr + ii - 1]);
                let name = gname(mt);
                let k = nint(xss[lsig + ii - 1] + sig as f64 - 1.0);
                let n = nint(xss[k + 1]);
                let iaa = nint(xss[k]);
                if ii == 1 {
                    w(c, &format!("0 0 0{}/", ffmt::i(ii - 1, 2)));
                } else {
                    w(c, "2/");
                    w(c, "/");
                    let mut idash = 0;
                    let mut icolor = ii - 1;
                    while icolor >= 8 {
                        idash += 1;
                        icolor -= 8;
                    }
                    w(c, &format!("0 0{}{}/", ffmt::i(idash, 2), ffmt::i(icolor, 2)));
                }
                w(c, &format!("{q}{name}{q}/"));
                w(c, "0/");
                for j in 1..=n {
                    w(c, &p2(xss[iaa + j - 1], xss[k + 2 + j - 1]));
                }
                w(c, "/");
            }
        }

        //--plot lin-lin heating per reaction
        xmin = big;
        xmax = 0.0;
        ymin = big;
        ymax = -big;
        for i in 1..=nes {
            let e = xss[esz - 1 + i];
            let heat = xss[thn - 1 + i];
            if e < xmin {
                xmin = e;
            }
            if e > xmax {
                xmax = e;
            }
            if heat < ymin {
                ymin = heat;
            }
            if heat > ymax {
                ymax = heat;
            }
        }
        ascle(4, &mut xmin, &mut xmax, &mut major, &mut minor);
        xstep = (xmax - xmin) / major as f64;
        ascle(4, &mut ymin, &mut ymax, &mut major, &mut minor);
        ystep = (ymax - ymin) / major as f64;
        w(c, &format!("1{}/", ffmt::i(iwcol, 3)));
        it = 1;
        set_it(&mut it);
        w(c, &format!("{q}<{}>{q}/", &hb[..it]));
        w(c, &format!("{q}<h>eating{q}/"));
        w(c, "1 0 2 1/");
        w(c, &p3(xmin, xmax, xstep));
        w(c, &format!("{q}<e>nergy (<m>e<v>){q}/"));
        w(c, &p3(ymin, ymax, ystep));
        w(c, &format!("{q}<h>eating (<m>e<v>/reaction){q}/"));
        w(c, "/");
        w(c, "/");
        w(c, &format!("{q}heating{q}/"));
        w(c, "0/");
        for i in 1..=nes {
            w(c, &p2(xss[esz - 1 + i], xss[thn - 1 + i]));
        }
        w(c, "/");

        //--lin-lin plot of particle heating values
        //--and of particle production cross sections
        for pass in 0..2 {
            let heating = pass == 0;
            xmin = big;
            xmax = 0.0;
            ymin = big;
            ymax = -big;
            for i in 1..=ntype {
                let ipt = nint(xss[ixsa + 12 * (i - 1)]);
                let pxs = nint(xss[ixsa + 12 * (i - 1) + 2]);
                let phn = nint(xss[ixsa + 12 * (i - 1) + 3]);
                let iaa = nint(xss[pxs]);
                let naa = nint(xss[pxs + 1]);
                for ie in 1..=naa {
                    let e = xss[esz + iaa + ie - 2];
                    let mut xs;
                    if heating {
                        xs = xss[phn + 1 + ie];
                    } else {
                        xs = xss[pxs + 1 + ie];
                        if ipt == 2 {
                            xs /= 5.0;
                        }
                    }
                    if e < xmin {
                        xmin = e;
                    }
                    if e > xmax {
                        xmax = e;
                    }
                    if xs < ymin {
                        ymin = xs;
                    }
                    if xs > ymax {
                        ymax = xs;
                    }
                }
            }
            if heating && ymax == zero {
                continue;
            }
            ascle(4, &mut xmin, &mut xmax, &mut major, &mut minor);
            xstep = (xmax - xmin) / major as f64;
            ascle(4, &mut ymin, &mut ymax, &mut major, &mut minor);
            ystep = (ymax - ymin) / major as f64;
            w(c, &format!("1{}/", ffmt::i(iwcol, 3)));
            it = 1;
            set_it(&mut it);
            w(c, &format!("{q}<{}>{q}/", &hb[..it]));
            if heating {
                w(c, &format!("{q}<p>article heating contributions{q}/"));
            } else {
                w(c, &format!("{q}<p>article production cross sections{q}/"));
            }
            xtag = 95.0 * xmin / 100.0 + 5.0 * xmax / 100.0;
            if !heating {
                test = 30.0;
                if xmax > test {
                    xtag = 35.0 * xmin / 100.0 + 65.0 * xmax / 100.0;
                }
            }
            ytag = ymin / 10.0 + 9.0 * ymax / 10.0;
            w(c, &tag(xtag, ytag));
            w(c, &p3(xmin, xmax, xstep));
            w(c, &format!("{q}<e>nergy (<m>e<v>){q}/"));
            w(c, &p3(ymin, ymax, ystep));
            if heating {
                w(c, &format!("{q}<m>e<v>/collision{q}/"));
            } else {
                w(c, &format!("{q}<c>ross section (barns){q}/"));
            }
            w(c, "/");
            for ii in 1..=ntype {
                let ipt = nint(xss[ixsa + 12 * (ii - 1)]);
                let pxs = nint(xss[ixsa + 12 * (ii - 1) + 2]);
                let phn = nint(xss[ixsa + 12 * (ii - 1) + 3]);
                let iaa = nint(xss[pxs]);
                let naa = nint(xss[pxs + 1]);
                if ii > 1 {
                    w(c, "2/");
                    w(c, "/");
                }
                w(c, &format!("0 0 0{}/", ffmt::i(ii - 1, 2)));
                if let Some(t) = pl(ipt, if heating { "photons" } else { "photons/5" }) {
                    w(c, &format!("{q}{t}{q}/"));
                }
                w(c, "0/");
                for i in 1..=naa {
                    let e = xss[esz + iaa - 2 + i];
                    let mut xs;
                    if heating {
                        xs = xss[phn + 1 + i];
                    } else {
                        xs = xss[pxs + 1 + i];
                        if ipt == 2 {
                            xs /= 5.0;
                        }
                    }
                    w(c, &p2(e, xs));
                }
                w(c, "/");
            }
        }

        //--make 3-d plots of particle emission
        //--loop over each production type
        for i in 1..=ntype {
            let g = |k: i32| nint(xss[ixsa + 12 * (i - 1) + k]);
            let (ipt, ntrp, mtrp, lsigp, sigp, landp, andp, ldlwp, dlwp) =
                (g(0), g(1), g(4), g(6), g(7), g(8), g(9), g(10), g(11));

            //--loop over the reactions contributing to this production
            for imt in 1..=ntrp {
                let mt = nint(xss[mtrp + imt - 1]);
                let l1 = nint(xss[lsigp + imt - 1]);
                let l2 = sigp + l1 - 1;
                let _ne = nint(xss[l2 + 3]);
                let mut na = nint(xss[landp + imt - 1]);
                let l1 = nint(xss[ldlwp + imt - 1]);
                let l2 = dlwp + l1 - 1;
                let law = nint(xss[l2 + 1]);
                let name = gname(mt);
                let l = len_trim(&name);
                let name = &name[..l];

                //--check for an angular distribution
                if na > 0 {
                    na = na + andp - 1;
                    let ne = nint(xss[na]);
                    let nb = na + ne;
                    xmin = -1.0;
                    xmax = 1.0;
                    xstep = 1.0;
                    xstep /= 2.0;
                    ymin = xss[na + 1];
                    ymax = xss[na + ne];
                    let mut itwo = 0;
                    let mut brk = 0.0f64;
                    if ne > 4 {
                        test = 3.0;
                        if ymax > test * xss[na + ne - 1] {
                            ymax = xss[na + ne - 1];
                        }
                        test = 50.0;
                        if ymax >= test {
                            brk = 20.0;
                            if ymin < dn * brk && ymax > up * brk {
                                itwo = 1;
                            }
                        }
                    }
                    while (0..=2).contains(&itwo) {
                        if itwo == 1 {
                            ymax = brk;
                        } else if itwo == 2 {
                            ymin = brk;
                            ymax = xss[na + ne];
                        }
                        ascle(4, &mut ymin, &mut ymax, &mut major, &mut minor);
                        ystep = (ymax - ymin) / major as f64;
                        let mut zmin = big;
                        let mut zmax = 0.0;
                        for ie in 1..=ne {
                            let e = xss[na + ie];
                            if e <= (1.0 + eps) * ymax && e >= ymin {
                                let mut k = nint(xss[nb + ie].abs()) + andp - 1;
                                let np = nint(xss[k + 1]);
                                k += 1;
                                for j in 1..=np {
                                    let pp = xss[k + np + j];
                                    if pp < zmin {
                                        zmin = pp;
                                    }
                                    if pp > zmax {
                                        zmax = pp;
                                    }
                                }
                            }
                        }
                        let rat = 100000.0;
                        if zmin <= zero {
                            zmin = zmax / rat;
                        }
                        if zmax / zmin > rat {
                            zmin = zmax / rat;
                        }
                        ascll(&mut zmin, &mut zmax, false);
                        if zmin == zmax {
                            zmax *= 2.0;
                            zmin = zmax / 10.0;
                        }
                        set_it(&mut it);
                        w(c, &format!("1{}/", ffmt::i(iwcol, 3)));
                        w(c, &format!("{q}<{}>{q}/", &hb[..it]));
                        let part = match ipt {
                            1 => Some("neutron"),
                            9 => Some("proton"),
                            31 => Some("deuteron"),
                            32 => Some("triton"),
                            33 => Some("3he"),
                            34 => Some("alpha"),
                            _ => None,
                        };
                        if let Some(pn) = part {
                            w(c, &format!("{q}angular distribution for {name} {pn}{q}/"));
                        }
                        w(c, "-1 2/");
                        w(c, &p3(xmin, xmax, xstep));
                        w(c, &format!("{q}<c>osine{q}/"));
                        w(c, &p3(ymin, ymax, ystep));
                        w(c, &format!("{q}<e>nergy (<m>e<v>){q}/"));
                        w(c, &p3(zmin, zmax, one));
                        w(c, &format!("{q}<p>rob/<C>os{q}/"));
                        w(c, "/");
                        w(c, " 15. -15. 15. -2.5 6.5 2.5/");
                        w(c, "1/");
                        let stepm = (ymax - ymin) / 150.0;
                        let mut elast = 0.0;
                        for ie in 1..=ne {
                            let e = xss[na + ie];
                            let mut iflag = 0;
                            if e > (1.0 + eps) * ymax {
                                iflag = 1;
                            }
                            if e < ymin {
                                iflag = 1;
                            }
                            if ie > 1 && ie < ne && ne > 150 && e - elast < stepm {
                                iflag = 1;
                            }
                            if iflag == 0 {
                                w(c, &p1(e));
                                let mut k = nint(xss[nb + ie].abs()) + andp - 1;
                                let intt = nint(xss[k]);
                                let np = nint(xss[k + 1]);
                                k += 1;
                                let mut ylast = zmin;
                                for j in 1..=np {
                                    let cc = xss[k + j];
                                    let mut pp = xss[k + np + j];
                                    if pp < zmin {
                                        pp = zmin;
                                    }
                                    if intt == 1 {
                                        w(c, &p2(cc, ylast));
                                    }
                                    w(c, &p2(cc, pp));
                                    ylast = pp;
                                }
                                w(c, "/");
                                elast = e;
                            }
                        }
                        w(c, "/");
                        if itwo == 0 {
                            itwo = 3;
                        }
                        if itwo == 2 {
                            itwo = 3;
                        }
                        if itwo == 1 {
                            itwo = 2;
                        }
                    }
                }

                //--make a 3d plot of the particle emission for this reaction
                if law == 4 || law == 44 || law == 61 {
                    let l3 = dlwp + nint(xss[l2 + 2]) - 1;
                    let ne = nint(xss[l3 + 1]);
                    let mut zmin = 1000.0f64;
                    let mut zmax = 0.0f64;
                    ymin = xss[l3 + 2];
                    ymax = xss[l3 + 2 + ne - 1];
                    test = 3.0;
                    if ymax > test * xss[l3 + 2 + ne - 2] {
                        ymax = xss[l3 + 2 + ne - 2];
                    }
                    for ie in 2..=ne {
                        let e = xss[l3 + 2 + ie - 1];
                        if e <= up * ymax {
                            let mut loci = nint(xss[l3 + 2 + ne + ie - 1]) + dlwp - 1;
                            let nn = nint(xss[loci + 1]);
                            if nn > 2 {
                                loci += 1;
                                //--skip first two point that may be pseudo-threshold
                                for j in 3..=nn {
                                    let pd = xss[loci + nn + j];
                                    if pd < zmin {
                                        zmin = pd;
                                    }
                                    if pd > zmax {
                                        zmax = pd;
                                    }
                                }
                            }
                        }
                    }
                    if zmax == 0.0 {
                        continue;
                    }
                    zmin = zmax / 10000.0;
                    ascll(&mut zmin, &mut zmax, false);
                    xmin = 1000.0;
                    xmax = 0.0;
                    for ie in 1..=ne {
                        let e = xss[l3 + 2 + ie - 1];
                        if e <= up * ymax {
                            let mut loci = nint(xss[l3 + 2 + ne + ie - 1]) + dlwp - 1;
                            let nn = nint(xss[loci + 1]);
                            loci += 1;
                            for j in 1..=nn {
                                let ep = xss[loci + j];
                                let pd = xss[loci + nn + j];
                                if pd >= zmin && pd <= zmax {
                                    if ep < xmin {
                                        xmin = ep;
                                    }
                                    if ep > xmax {
                                        xmax = ep;
                                    }
                                }
                            }
                        }
                    }
                    ascle(2, &mut xmin, &mut xmax, &mut major, &mut minor);
                    xstep = (xmax - xmin) / major as f64;
                    ascle(4, &mut ymin, &mut ymax, &mut major, &mut minor);
                    ystep = (ymax - ymin) / major as f64;
                    w(c, &format!("1{}/", ffmt::i(iwcol, 3)));
                    it = 1;
                    set_it(&mut it);
                    w(c, &format!("{q}<{}>{q}/", &hb[..it]));
                    let part = match ipt {
                        1 => Some("neutrons"),
                        2 => Some("photons"),
                        9 => Some("protons"),
                        31 => Some("deuterons"),
                        32 => Some("tritons"),
                        33 => Some("he3s"),
                        34 => Some("alphas"),
                        _ => None,
                    };
                    if let Some(pn) = part {
                        w(c, &format!("{q}{pn} from {name}{q}/"));
                    }
                    w(c, "-1 2/");
                    w(c, &p3(xmin, xmax, xstep));
                    w(c, &format!("{q}<s>ec. <e>nergy{q}/"));
                    w(c, &p3(ymin, ymax, ystep));
                    w(c, &format!("{q}<e>nergy (<m>e<v>){q}/"));
                    w(c, &p3(zmin, zmax, one));
                    w(c, &format!("{q}<p>rob/<m>e<v>{q}/"));
                    w(c, "/");
                    w(c, "/");
                    w(c, "1/");
                    for ie in 1..=ne {
                        let e = xss[l3 + 2 + ie - 1];
                        if e <= up * ymax {
                            let mut loci = nint(xss[l3 + 2 + ne + ie - 1]) + dlwp - 1;
                            let intt = nint(xss[loci]);
                            let nd = nint(xss[loci]) / 10;
                            let nn = nint(xss[loci + 1]);
                            if nn > 2 {
                                w(c, &p1(e));
                                loci += 1;
                                let mut ylast = zmin;
                                let mut k = 0;
                                for j in 1..=nn {
                                    let ep = xss[loci + j];
                                    if ep >= xmin && ep <= xmax {
                                        let mut pd = xss[loci + nn + j];
                                        if j <= nd {
                                            pd *= 100.0;
                                        }
                                        if pd < zmin {
                                            pd = zmin;
                                        }
                                        if pd > zmax {
                                            pd = zmax;
                                        }
                                        if j <= nd {
                                            w(c, &p2(ep - delta, zmin));
                                        }
                                        if intt == 1 && j > nd {
                                            w(c, &p2(ep, ylast));
                                        }
                                        w(c, &p2(ep, pd));
                                        if j <= nd {
                                            w(c, &p2(ep + delta, zmin));
                                        }
                                        k += 1;
                                        ylast = pd;
                                    }
                                }
                                if k < 2 {
                                    w(c, &p2(xmin, zmin));
                                    w(c, &p2(xmax, zmin));
                                }
                                w(c, "/");
                            }
                        }
                    }
                    w(c, "/");
                }
            }
        }

        //--end the plotr input text
        w(c, "99/");
        w(c, "stop");
    }
}

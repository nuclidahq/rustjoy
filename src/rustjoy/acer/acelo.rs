//! `acefc`, the load of the fast data into `xss` (`acelod`) and its
//! parts: `acensd`, `acecpe`, `acelf5`, `acelf6`, `skip6a`, `ptlegc`,
//! `coul`, `fndar1`, `fndar2`, `acelpp` and `acelcp`.
//!
//! The routines read the scratch tape `mscr` that the ENDF stage
//! (`acefe.rs`) writes.

// the Fortran initial values are kept, also where they are not read
#![allow(unused_assignments)]

use super::acecm::{bachaa, eavl, fix, ptleg2, pttab2, NXSS};
use super::acefc::Fc;
use super::acefe::Fe;
use super::Acer;
use crate::endf::Ctx;
use crate::farr::{F, RV};
use crate::ffmt;
use crate::fmath::{cos, cosh, exp, int, ipow, log, nint, pow, powc, sin, sinh, sqrt, tanh};
use crate::mathm::{e1, gami, legndr};
use crate::util::physics::{AMASSN, AMU, BK, CLIGHT, EV, HBAR, PI};
use crate::util::{dater, sigfig};

const EMEV: f64 = 1.0e6;
const NXSS_I: i32 = NXSS as i32;
/// Extra words at the end of the scratch arrays: the Fortran arrays
/// have no bounds checks, so a small overrun there is no error.
const SLACK: usize = 20000;

fn so(c: &mut Ctx, s: &str) {
    c.io.so(s);
}

fn e1p(x: f64, w: usize, d: usize) -> String {
    ffmt::e1p(x, w, d)
}

/// The members of the reaction lists of `acelod` for a charged incident
/// particle, other than mt=2 and mt=5.
fn cp_list(izai: i32, mt: i32) -> bool {
    match izai {
        1001 => {
            matches!(
                mt,
                28 | 41 | 42 | 44 | 45 | 103 | 111 | 112 | 115 | 116 | 156 | 159 | 162 | 163 | 164 | 179 | 181 | 183
                    | 184 | 186 | 190 | 191 | 194 | 196 | 197 | 198 | 199 | 200
            ) || (600..=649).contains(&mt)
        }
        1002 => {
            matches!(
                mt,
                11 | 32 | 35 | 104 | 114 | 115 | 117 | 157 | 158 | 169 | 170 | 171 | 182 | 183 | 185 | 187 | 192
            ) || (650..=699).contains(&mt)
        }
        1003 => {
            matches!(
                mt,
                33 | 36 | 105 | 113 | 116 | 154 | 155 | 172 | 173 | 174 | 175 | 182 | 184 | 185 | 188 | 189
            ) || (700..=749).contains(&mt)
        }
        2003 => {
            matches!(mt, 34 | 106 | 176 | 177 | 178 | 186 | 187 | 188 | 191 | 192 | 193) || (750..=799).contains(&mt)
        }
        2004 => {
            // "mt.eq.35.or.mt.eq.36.and.mt.eq.45": mt=36 is not in the list
            (22..=25).contains(&mt)
                || matches!(
                    mt,
                    29 | 30
                        | 35
                        | 107
                        | 108
                        | 109
                        | 112
                        | 113
                        | 114
                        | 117
                        | 155
                        | 158
                        | 159
                        | 165
                        | 166
                        | 167
                        | 168
                        | 180
                        | 181
                        | 189
                        | 193
                        | 195
                        | 196
                        | 199
                )
                || (800..=849).contains(&mt)
        }
        _ => false,
    }
}

/// The mt5 flag of the incident charged particle.
fn mt5_of(fe: &Fe, izai: i32) -> i32 {
    match izai {
        1001 => fe.mt5p,
        1002 => fe.mt5d,
        1003 => fe.mt5t,
        2003 => fe.mt5he3,
        2004 => fe.mt5a,
        _ => fe.mt5n,
    }
}

/// The nu array of a tabulated nubar section (`acelod`).
fn nu_tab(scr: &RV, lnu: i32, m: i32, n: i32, jnt: i32, nw: i32) -> RV {
    let mut a = RV::new(nw.max(1) as usize + 8);
    a[1] = lnu as f64;
    let mut j = 2;
    a[j] = 0.0;
    if m != 1 || jnt != 2 {
        a[j] = m as f64;
        for i in 1..=m {
            a[i + j] = scr[2 * i + 5];
            a[i + m + j] = scr[2 * i + 6];
        }
        j += 2 * m;
    }
    j += 1;
    a[j] = n as f64;
    for i in 1..=n {
        a[i + j] = sigfig(scr[2 * i + 2 * m + 5] / EMEV, 7, 0);
        a[i + j + n] = scr[2 * i + 2 * m + 6];
    }
    a
}

impl Acer {
    /// `acelod`: load data in ace format from the input file.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn acelod(
        &mut self,
        c: &mut Ctx,
        xss: &mut RV,
        nin: i32,
        suff: f64,
        matd: i32,
        tempd: f64,
        newfor: i32,
        mcnpx: i32,
        ismooth: i32,
        izaoption: i32,
    ) {
        let fc = &mut self.fc;
        let fe = &mut self.fe;
        let eps = 1.0e-10f64;
        let emev = EMEV;
        let shake = 1.0e8f64;
        let etop = 1.0e10f64;
        let zero = 0.0f64;
        let (mut nb, mut nw) = (0i32, 0i32);
        let (mut e, mut enext, mut s) = (0.0f64, 0.0f64, 0.0f64);
        let mut idis = 0i32;

        //--initialize
        let mut inow;
        let mut nnex = 0i32;
        let nwscr = 1_000_000usize;
        let mut scr = RV::new(nwscr + SLACK);
        fc.nxsd = [0; 5];
        fc.jxsd = [0; 2];
        c.repoz(nin);
        let iza = fc.izaid;
        fc.aw0 = fe.awr;
        fc.hm = format!("   mat{}", ffmt::i(matd, 4));
        fc.tz = tempd * BK / emev;
        let mut zaid = fc.izaid as f64 + suff;
        if izaoption == 1 && fc.is > 0 {
            zaid = (fc.izaid + 300 + 100 * fc.is) as f64 + suff;
        }
        if izaoption == 1 && fc.izaid == 95242 {
            if fc.is == 0 {
                zaid = (fc.izaid + 400) as f64 + suff;
            } else if fc.is == 1 {
                zaid = fc.izaid as f64 + suff;
            }
        }
        let izai = fc.izai;
        if mcnpx == 0 {
            let ch = match izai {
                1 => "c",
                1001 => "h",
                1002 => "o",
                1003 => "r",
                2003 => "s",
                2004 => "a",
                _ => c.error("acelod", "not coded for this incident particle", " "),
            };
            fc.hz = fix(&format!("{}{}", ffmt::f(zaid, 9, 2), ch), 13);
        } else {
            let ch = match izai {
                0 => "pc ",
                1 => "nc ",
                1001 => "hc ",
                1002 => "dc ",
                1003 => "tc ",
                2003 => "sc ",
                2004 => "ac ",
                _ => c.error("acelod", "not coded for this incident particle", " "),
            };
            fc.hz = fix(&format!("{}{}", ffmt::f(zaid, 10, 3), ch), 13);
        }
        fc.ntrp = fe.ntrpp;
        fc.hd = format!("  {}", dater());

        //--count reactions and set flags
        //--keep all reactions that survived unionx
        let mut nnu = 0i32;
        let mut nnud = 0i32;
        let mut nnup = 0i32;
        fc.ntr = 0;
        fc.nr = 0;
        let mut kfis = 0;
        let mut mtnr = 0;
        let mut mtntr = 0;
        for i in 1..=fe.nxc {
            let mf = fe.mfs[i];
            let mt = fe.mts[i];
            if mf == 1 && mt == 452 {
                kfis = 1;
            }
            if mf == 1 && mt == 455 {
                kfis = 2;
            }
            if mf != 3 {
                continue;
            }
            if izai == 1 {
                if mt != 1 && mt != 2 && mt != 301 && (mt != 5 || (mt == 5 && fe.mt5n == 0)) {
                    fc.ntr += 1;
                    if (5..=91).contains(&mt)
                        || (152..=154).contains(&mt)
                        || (156..=181).contains(&mt)
                        || (183..=190).contains(&mt)
                        || (194..=196).contains(&mt)
                        || (198..=200).contains(&mt)
                        || (875..=899).contains(&mt)
                    {
                        fc.nr += 1;
                        if fe.mt16 > 0 && mt == 16 {
                            fc.nr -= 1;
                        }
                        mtnr = mt;
                    }
                }
                mtntr = mt;
            } else if matches!(izai, 1001 | 1002 | 1003 | 2003 | 2004) {
                let mt5 = mt5_of(fe, izai);
                if mt != 1 && mt != 2 && (mt != 5 || (mt == 5 && mt5 == 0)) {
                    fc.ntr += 1;
                    if mt == 5 || cp_list(izai, mt) {
                        fc.nr += 1;
                        mtnr = mt;
                    }
                }
                mtntr = mt;
            }
        }
        let mut nurd = 0i32;
        fc.iurpt = 0;
        let mut urhi = 0.0f64;
        let mut nut = RV::new(1);
        let mut nup = RV::new(1);
        let mut nudn = RV::new(1);
        let mut dntc = RV::new(8 + 100);
        let mut urd = RV::new(1);
        let (mut iinel, mut iabso, mut lssf) = (0i32, 0i32, 0i32);

        //--process file 1 fission nu data
        if kfis != 0 {
            let mut idone = 0;
            let mut mta = 452;
            while idone == 0 {
                c.findf(matd, 1, mta, nin);
                c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                let lnu = nint(scr[4]);
                if lnu == 1 && (mta == 452 || mta == 456) {
                    // polynomial representation
                    c.listio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    let n = nint(scr[5]);
                    nw = n + 2;
                    let mut a = RV::new(nw as usize + 8);
                    a[1] = lnu as f64;
                    a[2] = n as f64;
                    for i in 1..=n {
                        a[i + 2] = scr[i + 6];
                        if i > 1 {
                            a[i + 2] = a[i + 2] * emev * (i - 1) as f64;
                        }
                    }
                    if mta == 452 {
                        nut = a;
                        nnu = nw;
                    } else {
                        nup = a;
                        nnup = nw;
                    }
                } else if lnu == 1 && mta == 455 {
                    // polynomial expansion for spontaneous fission
                    c.listio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    let nnf = c.n1h;
                    for i in 1..=nnf {
                        dntc[i] = scr[6 + i];
                    }
                    c.listio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    let n = c.n1h;
                    nw = 3 + 2 * (n + 1);
                    nudn = RV::new(nw.max(7) as usize + 8);
                    nudn[1] = 2.0;
                    nudn[2] = 0.0;
                    nudn[3] = n as f64;
                    nudn[4] = 1.0e-11;
                    nudn[5] = scr[7];
                    nudn[6] = etop;
                    nudn[7] = scr[7];
                    nnud = nw;
                } else {
                    // tabular representation
                    if mta == 455 {
                        c.listio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        let nnf = c.n1h;
                        for i in 1..=nnf {
                            dntc[i] = scr[6 + i];
                        }
                    }
                    c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    inow = 1 + nw;
                    while nb != 0 {
                        c.moreio(nin, 0, 0, &mut scr.at(inow), &mut nb, &mut nw);
                        inow += nw;
                    }
                    let m = nint(scr[5]);
                    let n = nint(scr[6]);
                    let jnt = nint(scr[8]);
                    nw = 3 + 2 * n;
                    if m != 1 || jnt != 2 {
                        nw += 2 * m;
                    }
                    let a = nu_tab(&scr, lnu, m, n, jnt, nw);
                    if mta == 452 {
                        nut = a;
                        nnu = nw;
                    } else if mta == 455 {
                        nudn = a;
                        nnud = nw;
                    } else if mta == 456 {
                        nup = a;
                        nnup = nw;
                    }
                }
                if mta == 452 && kfis == 2 {
                    mta = 455;
                } else if mta == 455 {
                    mta = 456;
                } else {
                    idone = 1;
                }
            }
            c.tofend(nin, 0, 0, &mut scr.at(1));
        }

        //--process unresolved probability tables if found
        c.findf(matd, 2, 0, nin);
        c.mfh = 2;
        while c.mfh != 0 {
            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            if c.mth == 153 {
                so(c, "\n found mt=153 with unresolved-range probability tables");
                iinel = c.l1h;
                iabso = c.l2h;
                c.listio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                lssf = c.l1h;
                if iinel == 0 {
                    //--old competition flags are used
                    iinel = -1;
                    iabso = -1;
                    if c.l2h % 1000 != 0 {
                        iinel = c.l2h % 1000;
                    }
                    if c.l2h / 1000 != 0 {
                        iabso = c.l2h / 1000;
                    }
                }
                let nunr = c.n2h;
                let ncyc = c.n1h / nunr;
                nurd = c.n1h + 6;
                urd = RV::new(nurd as usize + SLACK);
                let mut i1 = 1;
                for i in 1..=nw {
                    urd[i1 - 1 + i] = scr[i];
                }
                while nb != 0 {
                    i1 += nw;
                    c.moreio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    for i in 1..=nw {
                        urd[i1 - 1 + i] = scr[i];
                    }
                }
                let urlo = urd[7];
                urhi = urd[7 + ncyc * (nunr - 1)];
                so(c, &format!("   energy range: {} - {} ev", e1p(urlo, 11, 4), e1p(urhi, 11, 4)));
                if lssf == 0 {
                    so(c, "   tables are cross sections");
                }
                if lssf == 1 {
                    so(c, "   tables are factors");
                }
                if iinel < 0 && iabso < 0 {
                    so(c, "   no competition");
                } else {
                    so(
                        c,
                        &format!(
                            "   inelastic competition ={}\n   absorption competition ={}",
                            ffmt::i(iinel, 3),
                            ffmt::i(iabso, 3)
                        ),
                    );
                }
            }
            if c.mfh != 0 {
                c.tosend(nin, 0, 0, &mut scr.at(1));
            }
        }
        let _ = urhi;

        //--locate and store energy grid of total xsec
        fc.esz = 0;
        let esz = 0i32;
        c.findf(matd, 3, 1, nin);
        c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        e = 0.0;
        c.gety1(e, &mut enext, &mut idis, &mut s, nin, &mut scr.at(1));
        let mut k = 0i32;
        let mut test = etop - etop / 100.0;
        while enext < test {
            e = enext;
            c.gety1(e, &mut enext, &mut idis, &mut s, nin, &mut scr.at(1));
            k += 1;
            xss[esz + k] = e;
        }
        fc.nes = k;
        let nes = k;
        if esz + 5 * nes > NXSS_I {
            c.error("acelod", "insufficient storage for esz block.", " ");
        }
        c.tosend(nin, 0, 0, &mut scr.at(1));

        //--assign locators for esz block
        let it = esz + nes;
        let ic = it + nes;
        let mut ie = ic + nes;
        let ih = ie + nes;
        let mut next = ih + nes;
        next += 1;

        //--assign locators for nu thru sig blocks
        fc.nu = 0;
        if kfis != 0 {
            fc.nu = next;
            next = fc.nu + nnu;
            if kfis != 1 {
                next = next + 1 + nnup;
            }
        }
        fc.mtr = next;
        fc.lqr = fc.mtr + fc.ntr;
        fc.tyr = fc.lqr + fc.ntr;
        fc.lsig = fc.tyr + fc.ntr;
        fc.sig = fc.lsig + fc.ntr;
        let (mtr, lqr, tyr, lsig, sig) = (fc.mtr, fc.lqr, fc.tyr, fc.lsig, fc.sig);
        let mut keep3 = 0;
        let mut keep4 = 0;
        let mut keep;
        next = sig;
        let mut ir = 0i32;
        let mut n: i32;
        let mut j: i32;

        //--read and store cross sections producing incident particle
        let mut iskip;
        let mut mt = -1i32;
        while mt < mtnr {
            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            mt = c.mth;
            if c.mth == 3 {
                keep3 = 1;
            }
            if c.mth == 4 && izai == 1 {
                keep4 = 1;
            }
            iskip = -1;
            if izai == 1 {
                iskip = 0;
                if mt == 3 || mt == 4 {
                    iskip = 1;
                }
                if mt == 5 && fe.mt5n == 1 {
                    iskip = 1;
                }
                if mt > 91 && mt <= 151 {
                    iskip = 1;
                }
                if mt == 155 || mt == 182 || mt == 191 {
                    iskip = 1;
                }
                if mt == 192 || mt == 193 || mt == 197 {
                    iskip = 1;
                }
                if mt > 200 && mt <= 849 {
                    iskip = 1;
                }
                if fe.mt16 > 0 && mt == 16 {
                    iskip = 1;
                }
            } else if matches!(izai, 1001 | 1002 | 1003 | 2003 | 2004) {
                iskip = 1;
                if mt == 2 || cp_list(izai, mt) {
                    iskip = 0;
                }
                if mt == 5 && mt5_of(fe, izai) == 0 {
                    iskip = 0;
                }
            }
            if iskip == 0 {
                e = 0.0;
                c.gety1(e, &mut enext, &mut idis, &mut s, nin, &mut scr.at(1));
                j = 1;
                n = -1;

                //--check for reaction cross sections
                if c.mth != 2 {
                    //--locate energy index for threshold
                    j = nes;
                    while j >= 1 && enext <= (1.0 + eps) * xss[esz + j] {
                        j -= 1;
                    }

                    //--store reaction parameters
                    j += 1;
                    xss[mtr + ir] = c.mth as f64;
                    xss[lqr + ir] = sigfig(scr[2] / emev, 7, 0);
                    xss[tyr + ir] = 0.0;
                    xss[lsig + ir] = (next - sig + 1) as f64;
                    ir += 1;
                    if c.mth == 18 {
                        fc.fis = next;
                    }
                    xss[next] = j as f64;
                    nnex = next + 1;
                    next += 2;
                    n = 0;
                }

                //--store cross sections
                while j <= nes {
                    e = xss[esz + j];
                    c.gety1(e, &mut enext, &mut idis, &mut s, nin, &mut scr.at(1));
                    test = 100.0;
                    if j > 1 && n == 0 && enext > test {
                        s = 0.0;
                    }
                    s = sigfig(s, 7, 0);
                    let mth = c.mth;
                    if mth == 2 {
                        xss[ie + j] = s;
                        xss[it + j] = xss[it + j] + s;
                    } else {
                        if (6..=9).contains(&mth) {
                            s = sigfig(s / 2.0, 7, 0);
                        }
                        if (46..=49).contains(&mth) {
                            s = sigfig(s / 2.0, 7, 0);
                        }
                        xss[next] = s;
                        if mth >= 5 {
                            xss[it + j] = xss[it + j] + s;
                        }
                        n += 1;
                        next += 1;
                        if next > NXSS_I {
                            c.error("acelod", "insufficient space for cross sections", " ");
                        }
                    }
                    j += 1;
                }
                if c.mth != 2 {
                    xss[nnex] = n as f64;
                }
            }
            c.tosend(nin, 0, 0, &mut scr.at(1));
        }

        //--read and store cross sections not producing incident particle
        c.findf(matd, 3, 2, nin);
        mt = 2;
        while mt < mtntr {
            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            mt = c.mth;
            iskip = -1;
            if izai == 1 {
                iskip = 1;
                if mt > 91 && mt < 152 {
                    iskip = 0;
                }
                if mt == 155 || mt == 182 || mt == 191 {
                    iskip = 0;
                }
                if mt == 192 || mt == 193 || mt == 197 {
                    iskip = 0;
                }
                if mt > 200 && mt <= 849 {
                    iskip = 0;
                }
                if fe.mt16 > 0 && mt == 16 {
                    iskip = 0;
                }
            } else if matches!(izai, 1001 | 1002 | 1003 | 2003 | 2004) {
                iskip = 0;
                if mt == 2 || mt == 5 || cp_list(izai, mt) {
                    iskip = 1;
                }
            }
            if iskip == 0 {
                e = 0.0;
                c.gety1(e, &mut enext, &mut idis, &mut s, nin, &mut scr.at(1));
                j = 1;
                n = -1;

                //--check for reaction cross sections
                if c.mth != 301 {
                    //--locate energy index for threshold
                    j = nes;
                    while j >= 1 && enext <= (1.0 + eps) * xss[esz + j] {
                        j -= 1;
                    }

                    //--store reaction parameters
                    j += 1;
                    xss[mtr + ir] = c.mth as f64;
                    xss[lqr + ir] = sigfig(scr[2] / emev, 7, 0);
                    xss[tyr + ir] = 0.0;
                    xss[lsig + ir] = (next - sig + 1) as f64;
                    ir += 1;
                    if c.mth == 18 {
                        fc.fis = next;
                    }
                    xss[next] = j as f64;
                    nnex = next + 1;
                    next += 2;
                    n = 0;
                }

                //--store cross sections
                while j <= nes {
                    e = xss[esz + j];
                    c.gety1(e, &mut enext, &mut idis, &mut s, nin, &mut scr.at(1));
                    test = 100.0;
                    if j > 1 && n == 0 && enext > test {
                        s = 0.0;
                    }
                    s = sigfig(s, 7, 0);
                    let mth = c.mth;
                    if mth == 301 {
                        if xss[it + j] == zero {
                            xss[ih + j] = 0.0;
                        } else {
                            xss[ih + j] = sigfig(s / emev / xss[it + j], 7, 0);
                        }
                    } else {
                        let lumped = (fe.mt103 == 0 && mth >= fe.mpmin && mth <= fe.mpmax)
                            || (fe.mt104 == 0 && mth >= fe.mdmin && mth <= fe.mdmax)
                            || (fe.mt105 == 0 && mth >= fe.mtmin && mth <= fe.mtmax)
                            || (fe.mt106 == 0 && mth >= fe.m3min && mth <= fe.m3max)
                            || (fe.mt107 == 0 && mth >= fe.m4min && mth <= fe.m4max);
                        if izai == 1 {
                            if (102..=150).contains(&mth)
                                || mth == 155
                                || mth == 182
                                || mth == 191
                                || mth == 192
                                || mth == 193
                                || mth == 197
                                || lumped
                            {
                                xss[ic + j] = xss[ic + j] + s;
                            }
                        } else if mth <= 200 || mth >= 600 {
                            xss[ic + j] = xss[ic + j] + s;
                        }
                        if mth == 444 {
                            s = sigfig(s / emev, 7, 0);
                        }
                        xss[next] = s;
                        if izai == 1 {
                            if (5..=150).contains(&mth) || (152..=200).contains(&mth) || lumped {
                                xss[it + j] = xss[it + j] + s;
                            }
                        } else if mth <= 200 || mth >= 600 {
                            xss[it + j] = xss[it + j] + s;
                        }
                        n += 1;
                        next += 1;
                        if next > NXSS_I {
                            c.error("acelod", "insufficient space for cross sections", " ");
                        }
                    }
                    j += 1;
                }
                if c.mth != 2 && c.mth != 301 {
                    xss[nnex] = n as f64;
                }
            }
            c.tosend(nin, 0, 0, &mut scr.at(1));
        }

        //--go back and add mt3 and/or 4, if needed
        if keep3 == 1 || keep4 == 1 {
            let mut keep1 = 3;
            if keep3 == 0 {
                keep1 = 4;
            }
            let mut keep2 = 4;
            if keep4 == 0 {
                keep2 = 3;
            }
            keep = keep1;
            while keep <= keep2 {
                c.findf(matd, 3, keep, nin);
                c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                e = 0.0;
                c.gety1(e, &mut enext, &mut idis, &mut s, nin, &mut scr.at(1));

                //--locate energy index for threshold
                j = nes;
                while j >= 1 && enext <= (1.0 + eps) * xss[esz + j] {
                    j -= 1;
                }

                //--store reaction parameters
                j += 1;
                xss[mtr + ir] = c.mth as f64;
                xss[lqr + ir] = sigfig(scr[2] / emev, 7, 0);
                xss[tyr + ir] = 0.0;
                xss[lsig + ir] = (next - sig + 1) as f64;
                ir += 1;
                if c.mth == 18 {
                    fc.fis = next;
                }
                xss[next] = j as f64;
                nnex = next + 1;
                next += 2;
                n = 0;

                //--store cross sections
                while j <= nes {
                    e = xss[esz + j];
                    c.gety1(e, &mut enext, &mut idis, &mut s, nin, &mut scr.at(1));
                    test = 100.0;
                    if j > 1 && n == 0 && enext > test {
                        s = 0.0;
                    }
                    s = sigfig(s, 7, 0);
                    xss[next] = s;
                    n += 1;
                    next += 1;
                    if next > NXSS_I {
                        c.error("acelod", "insufficient space for cross sections", " ");
                    }
                    j += 1;
                }
                xss[nnex] = n as f64;
                keep += 1;
            }
        }

        //--store fission nu data
        if fc.nu != 0 {
            let mut l = fc.nu - 1;
            if nnup != 0 {
                l += 1;
                xss[l] = -nnup as f64;
                for i in 1..=nnup {
                    l += 1;
                    xss[l] = nup[i];
                }
            }
            for i in 1..=nnu {
                l += 1;
                xss[l] = nut[i];
            }
        }

        //--loop over angular distributions
        fc.land = next;
        fc.and = fc.land + 1 + fc.nr;
        let (land, and) = (fc.land, fc.and);
        next = and;
        let mut mf = 0i32;
        let (mut lct, mut ltt, mut ltt3, mut lttn, mut law) = (0i32, 0i32, 0i32, 0i32, 0i32);
        let (mut awp, mut spi, mut lidp, mut ne, mut iso) = (0.0f64, 0.0f64, 0i32, 0i32, 0i32);
        for ij in 1..=fc.nr + 1 {
            let mut mt418 = 0;
            ir = ij - 1;
            if ij == 1 {
                mt = 2;
            } else {
                mt = nint(xss[mtr + ij - 2]);
            }
            mf = 0;
            iso = 0;
            for k in 1..=fe.nxc {
                if fe.mts[k] == mt {
                    if mt != 18 && (fe.mfs[k] == 4 || fe.mfs[k] == 6) {
                        mf = fe.mfs[k];
                    } else if mt == 18 && fe.mfs[k] == 4 && mt418 == 0 {
                        mt418 = 1;
                        mf = fe.mfs[k];
                        break;
                    } else if mt == 18 && fe.mfs[k] == 6 {
                        mf = fe.mfs[k];
                        break;
                    }
                }
            }
            if mf == 4 || mf == 6 {
                c.findf(matd, mf, mt, nin);
                c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                fe.awr = c.c2h;
                iso = 0;
                if c.mfh != 6 {
                    law = -999;
                    let lvt = nint(scr[3]);
                    ltt = nint(scr[4]);
                    ltt3 = ltt;
                    lttn = 1;
                    if lvt == 0 {
                        c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    } else {
                        let mut jscr = 1;
                        c.listio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
                        jscr += nw;
                        while nb != 0 {
                            c.moreio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
                            jscr += nw;
                        }
                    }
                    iso = nint(scr[3]);
                    lct = nint(scr[4]);
                    if iso != 1 {
                        c.tab2io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        ne = nint(scr[6]);
                    }
                } else {
                    lct = c.l2h;
                    c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    while nb != 0 {
                        c.moreio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    }
                    awp = c.c2h;
                    ltt = 1;
                    law = c.l2h;
                    c.tab2io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    ne = nint(scr[6]);
                    spi = scr[1];
                    lidp = nint(scr[3]);
                }

                //--coupled energy-angle distributions
                if c.mfh == 6 && (law == 1 || law == 6) {
                    xss[land + ir] = -1.0;

                //--regular angular distributions
                } else {
                    if c.mfh == 6 && (law == 2 || law == 3) {
                        for k in 1..=fe.nxc {
                            if fe.mts[k] == c.mth && fe.mfs[k] == 6 {
                                fe.mfs[k] = 64;
                            }
                        }
                        if law == 3 {
                            iso = 1;
                        }
                    }
                    let last = next;
                    xss[land + ir] = (next - and + 1) as f64;
                    let mth = c.mth;
                    let mut nn = 1;
                    if (6..=9).contains(&mth) {
                        nn = 2;
                    }
                    if mth == 16 || mth == 24 || mth == 26 || mth == 0 {
                        nn = 2;
                    }
                    if (46..=49).contains(&mth) {
                        nn = 2;
                    }
                    if mth == 11 || mth == 41 {
                        nn = 2;
                    }
                    if mth == 17 || mth == 25 {
                        nn = 3;
                    }
                    if mth == 42 {
                        nn = 3;
                    }
                    if mth == 37 {
                        nn = 4;
                    }
                    if mth == 18 {
                        nn = 19;
                    }
                    if (19..=21).contains(&mth) || mth == 38 {
                        nn = 19;
                    }
                    if lct >= 2 && mth != 18 {
                        nn = -nn;
                    }
                    if mth != 2 && mth <= 91 {
                        xss[tyr + ir - 1] = nn as f64;
                    }

                    //--shorten table for all-isotropic reactions.
                    if iso == 1 {
                        xss[land + ir] = 0.0;
                        next = last;

                    //--treat anisotropic reactions.
                    } else {
                        xss[next] = ne as f64;
                        ie = next;
                        let mut il = ie + ne;
                        next = il + ne + 1;
                        iso = 1;

                        //--store neutron angular distributions
                        if izai == 1 {
                            acensd(
                                c, fc, xss, ir, &mut next, &mut scr, nin, ltt3, &mut lttn, &mut ltt, last, law,
                                &mut ne, &mut ie, &mut il, &mut iso, newfor,
                            );

                        //--treat charged-particle elastic
                        } else {
                            let awr = fe.awr;
                            acecpe(c, fc, fe.za, xss, &mut next, &mut scr, nin, awr, awp, spi, ne, lidp, ie, il, nes);
                        }
                    }
                }
            }
        }
        c.skiprz(nin, -1);

        //--store energy distribution data
        fc.ldlw = next;
        next = fc.ldlw + fc.nr;
        fc.dlw = next;
        let (ldlw, dlw) = (fc.ldlw, fc.dlw);
        if fc.nr != 0 {
            for i in 1..=fc.nr {
                let mut mt518 = 0;
                mt = nint(xss[mtr + i - 1]);
                let q = xss[lqr + i - 1];
                for k in 1..=fe.nxc {
                    if fe.mts[k] == mt {
                        if mt == 18 && fe.mfs[k] == 5 && mt518 == 0 {
                            mt518 = 1;
                            mf = fe.mfs[k];
                            break;
                        } else if mt == 18 && fe.mfs[k] == 6 {
                            mf = fe.mfs[k];
                            break;
                        } else {
                            mf = fe.mfs[k];
                        }
                    }
                }
                if mf == 5 {
                    acelf5(c, fc, xss, &mut next, i, matd, mt, q, nin, ismooth);
                } else if mf == 6 {
                    if mt518 == 0 {
                        acelf6(c, fc, xss, &mut next, i, matd, mt, q, iza, izai, nin, newfor, ismooth);
                    }
                } else {
                    if next + 11 > NXSS_I {
                        c.error("acelod", "insufficient space for energy distributions", " ");
                    }
                    xss[ldlw + i - 1] = (next - dlw + 1) as f64;
                    xss[next] = 0.0;
                    xss[next + 1] = 3.0;
                    xss[next + 2] = (next - dlw + 10) as f64;
                    xss[next + 3] = 0.0;
                    xss[next + 4] = 2.0;
                    let l = nint(xss[lsig + i - 1]);
                    let ja = nint(xss[sig + l - 1]);
                    let jb = nint(xss[sig + l] + ja as f64 - 1.0);
                    xss[next + 5] = sigfig(xss[esz + ja] / emev, 7, 0);
                    xss[next + 6] = sigfig(xss[esz + jb] / emev, 7, 0);
                    xss[next + 7] = 1.0;
                    xss[next + 8] = 1.0;
                    let awr = fe.awr;
                    let x = (awr + 1.0) / awr;
                    xss[next + 9] = sigfig(x * (-q), 7, 0);
                    xss[next + 10] = sigfig(1.0 / powc(x, 2), 7, 0);
                    if xss[next + 9] > xss[next + 5] {
                        xss[next + 9] = sigfig(xss[next + 5] * 0.999998, 7, 0);
                    }
                    next += 11;
                }
            }
        }
        c.tofend(nin, 0, 0, &mut scr.at(1));

        //--store unresolved-range probability tables
        //--after energy distributions
        if nurd != 0 {
            fc.iurpt = next;
            let nure = nint(urd[6]);
            xss[next] = nure as f64;
            let mut nurb = nint(urd[5]);
            nurb = (nurb / nure - 1) / 6;
            xss[next + 1] = nurb as f64;
            xss[next + 2] = 2.0;
            xss[next + 3] = iinel as f64;
            xss[next + 4] = iabso as f64;
            xss[next + 5] = lssf as f64;
            next += 6;
            for ie in 1..=nure {
                let jj = 7 + (ie - 1) * (1 + 6 * nurb);
                xss[next - 1 + ie] = sigfig(urd[jj] / emev, 7, 0);
                let ll = next - 1 + nure + (ie - 1) * 6 * nurb;
                for ib in 1..=nurb {
                    if ib == 1 {
                        xss[ll + ib] = urd[jj + ib];
                    }
                    if ib > 1 {
                        xss[ll + ib] = xss[ll + ib - 1] + urd[jj + ib];
                    }
                    xss[ll + nurb + ib] = urd[jj + nurb + ib];
                    xss[ll + 2 * nurb + ib] = urd[jj + 2 * nurb + ib];
                    xss[ll + 3 * nurb + ib] = urd[jj + 3 * nurb + ib];
                    xss[ll + 4 * nurb + ib] = urd[jj + 4 * nurb + ib];
                    if lssf == 0 {
                        xss[ll + 5 * nurb + ib] = urd[jj + 5 * nurb + ib] / emev;
                    } else {
                        xss[ll + 5 * nurb + ib] = urd[jj + 5 * nurb + ib];
                    }
                }
                for ib in 1..=nurb {
                    xss[ll + ib] = sigfig(xss[ll + ib], 7, 0);
                }
                xss[ll + nurb] = 1.0;
            }
            next += nure * (1 + 6 * nurb);
        }

        //--store delayed neutron data
        fc.ndnf = 0;
        if nnud > 0 && fe.mt455 == 0 {
            so(
                c,
                "\n  a delayed nubar section was found, but\n   no delayed neutron spectra were found:\n   delayed neutron data supressed",
            );
        }
        if nnud > 0 && fe.mt455 == 1 {
            so(c, "\n  adding delayed neutron data");
            fc.nud = next;
            let mut l = next - 1;

            //--fission delayed nubar data
            for i in 1..=nnud {
                l += 1;
                xss[l] = nudn[i];
            }
            next = l + 1;

            //--locate the delayed neutron data in file 5
            c.findf(matd, 5, 455, nin);
            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            fc.ndnf = c.n1h;
            let ndnf = fc.ndnf;

            //--dndat block
            fc.dndat = next;

            //--read through the section to load the dndat block
            let mut lff = fc.dndat;
            for i in 1..=ndnf {
                c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                law = c.l2h;
                let nn = c.n1h;
                n = c.n2h;
                let mut loc = 1 + nw;
                while nb != 0 {
                    c.moreio(nin, 0, 0, &mut scr.at(loc), &mut nb, &mut nw);
                    loc += nw;
                }
                //--dndat entry
                xss[lff] = dntc[i] / shake;
                lff += 1;
                if nn == 1 && nint(scr[8]) == 2 {
                    xss[lff] = 0.0;
                    lff += 1;
                } else {
                    xss[lff] = nn as f64;
                    for j in 1..=nn {
                        xss[lff + j] = scr[5 + 2 * j];
                        xss[lff + nn + j] = scr[6 + 2 * j];
                    }
                    lff = lff + 1 + 2 * nn;
                }
                xss[lff] = n as f64;
                for j in 1..=n {
                    xss[lff + j] = sigfig(scr[5 + 2 * nn + 2 * j] / emev, 7, 0);
                    xss[lff + n + j] = sigfig(scr[6 + 2 * nn + 2 * j], 7, 0);
                }
                lff = lff + 1 + 2 * n;
                if law == 1 {
                    //--law=1
                    c.tab2io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    ne = c.n2h;
                    for _ie in 1..=ne {
                        c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        while nb != 0 {
                            c.moreio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        }
                    }
                } else if law == 5 {
                    //--law=5
                    for _ in 0..2 {
                        c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        while nb != 0 {
                            c.moreio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        }
                    }
                }
            }
            next = lff;

            //--ldnd block
            fc.ldnd = next;
            next = fc.ldnd + ndnf;

            //--dnd block
            fc.dnd = next;
            let (ldnd, dnd) = (fc.ldnd, fc.dnd);

            //--go back to the start of the sections
            c.skiprz(nin, -2);
            c.findf(matd, 5, 455, nin);
            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);

            //--store the data
            for i in 1..=ndnf {
                c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                law = c.l2h;
                let mut nn = c.n1h;
                n = c.n2h;
                let mut loc = 1 + nw;
                while nb != 0 {
                    c.moreio(nin, 0, 0, &mut scr.at(loc), &mut nb, &mut nw);
                    loc += nw;
                }
                let xxmin = scr[7 + 2 * nn];
                let xxmax = scr[5 + 2 * nn + 2 * n];
                //--ldnd entry
                xss[ldnd - 1 + i] = (next - dnd + 1) as f64;
                //--dnd data
                //--there is only one law per family
                xss[next] = 0.0;
                xss[next + 1] = 4.0;
                xss[next + 2] = (next - dnd + 10) as f64;
                xss[next + 3] = 0.0;
                xss[next + 4] = 2.0;
                xss[next + 5] = sigfig(xxmin / emev, 7, 0);
                xss[next + 6] = sigfig(xxmax / emev, 7, 0);
                xss[next + 7] = 1.0;
                xss[next + 8] = 1.0;
                if law == 1 {
                    //--law=1
                    c.tab2io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    ne = c.n2h;
                    xss[next + 9] = 0.0;
                    xss[next + 10] = ne as f64;
                    next += 11;
                    let lxx = next;
                    next += 2 * ne;
                    for ie in 1..=ne {
                        c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        nn = c.n1h;
                        let mm = c.n2h;
                        let iint = nint(scr[8]);
                        xss[lxx + ie - 1] = sigfig(c.c2h / emev, 7, 0);
                        xss[lxx + ne + ie - 1] = (next - dnd + 1) as f64;
                        xss[next] = iint as f64;
                        xss[next + 1] = mm as f64;
                        loc = 1 + nw;
                        while nb != 0 {
                            c.moreio(nin, 0, 0, &mut scr.at(loc), &mut nb, &mut nw);
                            loc += nw;
                        }
                        let l = next + 1;
                        let mut sumup = 0.0f64;
                        for j in 1..=mm {
                            xss[l + j] = sigfig(scr[5 + 2 * nn + 2 * j] / emev, 7, 0);
                            xss[l + mm + j] = sigfig(scr[5 + 2 * nn + 2 * j + 1] * emev, 7, 0);
                            xss[l + 2 * mm + j] = sigfig(sumup, 9, 0);
                            let ll = 5 + 2 * nn + 2 * j;
                            if j < mm && iint == 1 {
                                sumup = sumup + (scr[ll + 2] - scr[ll]) * scr[ll + 1];
                            } else if j < mm && iint == 2 {
                                sumup = sumup + (scr[ll + 2] - scr[ll]) * (scr[ll + 3] + scr[ll + 1]) / 2.0;
                            }
                        }
                        if 100000000.0 * (sumup - 1.0).abs() > 1.0 {
                            so(
                                c,
                                &format!(
                                    " renormalizing delayed spectrum: precursor{} norm={}",
                                    ffmt::i(i, 2),
                                    ffmt::f(sumup, 11, 8)
                                ),
                            );
                            for j in 1..=mm {
                                xss[l + mm + j] = sigfig(xss[l + mm + j] / sumup, 7, 0);
                                xss[l + 2 * mm + j] = sigfig(xss[l + 2 * mm + j] / sumup, 9, 0);
                            }
                        }
                        next = next + 2 + 3 * mm;
                    }
                } else if law == 5 {
                    //--law=5
                    c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    while nb != 0 {
                        c.moreio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    }
                    c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    loc = 1 + nw;
                    while nb != 0 {
                        c.moreio(nin, 0, 0, &mut scr.at(loc), &mut nb, &mut nw);
                        loc += nw;
                    }
                    nn = c.n1h;
                    let mut mm = c.n2h;

                    // extend lowest delayed bin using sqrt(e) shape
                    if ismooth > 0 && nint(scr[8]) == 1 {
                        let ex = 40.0f64;
                        // a default real constant
                        let fx = 0.8409f32 as f64;
                        so(c, " extending lowest delayed bin using sqrt(E)");
                        while scr[11] > ex {
                            let mut ix = 2 * mm;
                            while ix >= 1 {
                                scr[10 + ix] = scr[8 + ix];
                                ix -= 1;
                            }
                            scr[11] = fx * scr[13];
                            let val = scr[10];
                            scr[10] = sqrt(fx) * val;
                            scr[12] = (1.0 - fx * sqrt(fx)) * val / (1.0 - fx);
                            mm += 1;
                        }
                    }

                    //--there is no incident energy dependence, we represent
                    //--this by two energies with duplicated distributions
                    xss[next + 9] = 0.0;
                    xss[next + 10] = 2.0;
                    xss[next + 11] = sigfig(xxmin / emev, 7, 0);
                    xss[next + 12] = sigfig(xxmax / emev, 7, 0);
                    xss[next + 13] = (next + 15 - dnd + 1) as f64;
                    xss[next + 14] = (next + 15 + 2 + 3 * mm - dnd + 1) as f64;
                    let iint = nint(scr[8]);
                    xss[next + 15] = iint as f64;
                    xss[next + 15 + 2 + 3 * mm] = iint as f64;
                    xss[next + 16] = mm as f64;
                    xss[next + 16 + 2 + 3 * mm] = mm as f64;
                    let l = next + 16;
                    let mut sumup = 0.0f64;
                    let d = 2 + 3 * mm;
                    for j in 1..=mm {
                        xss[l + j] = sigfig(scr[5 + 2 * nn + 2 * j] / emev, 7, 0);
                        xss[l + j + d] = sigfig(scr[5 + 2 * nn + 2 * j] / emev, 7, 0);
                        xss[l + mm + j] = sigfig(scr[5 + 2 * nn + 2 * j + 1] * emev, 7, 0);
                        xss[l + mm + j + d] = sigfig(scr[5 + 2 * nn + 2 * j + 1] * emev, 7, 0);
                        xss[l + 2 * mm + j] = sigfig(sumup, 9, 0);
                        xss[l + 2 * mm + j + d] = sigfig(sumup, 9, 0);
                        let ll = 5 + 2 * nn + 2 * j;
                        if j < mm && iint == 1 {
                            sumup = sumup + (scr[ll + 2] - scr[ll]) * scr[ll + 1];
                        } else if j < mm && iint == 2 {
                            sumup = sumup + (scr[ll + 2] - scr[ll]) * (scr[ll + 3] + scr[ll + 1]) / 2.0;
                        }
                    }
                    if 100000000.0 * (sumup - 1.0).abs() > 1.0 {
                        so(
                            c,
                            &format!(
                                " renormalizing single delayed spectrum: precursor{} norm={}",
                                ffmt::i(i, 2),
                                ffmt::f(sumup, 11, 8)
                            ),
                        );
                        for j in 1..=mm {
                            xss[l + mm + j] = sigfig(xss[l + mm + j] / sumup, 7, 0);
                            xss[l + mm + j + d] = sigfig(xss[l + mm + j + d] / sumup, 7, 0);
                            xss[l + 2 * mm + j] = sigfig(xss[l + 2 * mm + j] / sumup, 9, 0);
                            xss[l + 2 * mm + j + d] = sigfig(xss[l + 2 * mm + j + d] / sumup, 9, 0);
                            if xss[l + 2 * mm + j] >= 0.999999997 && xss[l + 2 * mm + j] <= 1.000100000 {
                                xss[l + 2 * mm + j] = 1.0;
                                xss[l + 2 * mm + j + d] = 1.0;
                            }
                        }
                        if xss[l + 3 * mm] < 1.0 {
                            xss[l + 3 * mm] = 1.0;
                            xss[l + 6 * mm + 2] = 1.0;
                        }
                    }
                    next = next + 15 + 2 * (2 + 3 * mm);
                }
            }
        }

        //--store photon production cross section
        if fe.mf1x[1] != 0 || fe.mf1x[2] != 0 || fe.n16 != 0 {
            if next + nes > NXSS_I {
                c.error("acelod", "insufficient storage for photon production", " ");
            }
            c.findf(matd, 13, 1, nin);
            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            e = 0.0;
            c.gety1(e, &mut enext, &mut idis, &mut s, nin, &mut scr.at(1));
            fc.gpd = next;
            let gpd = fc.gpd;
            for i in 1..=nes {
                e = xss[esz + i];
                let teste = e / 10000.0 + eps;
                if i == 1 && (e - enext).abs() < teste {
                    e = enext;
                }
                c.gety1(e, &mut enext, &mut idis, &mut s, nin, &mut scr.at(1));
                xss[gpd + i - 1] = s;
            }
            next = gpd + nes;

            //--store photon spectra
            //--omit obsolete 30x20 photon spectrum
            fc.negn = 0;
            if fe.mf1x[3] != 0 {
                if next + 600 > NXSS_I {
                    c.error("acelod", "insufficient storage for photon spectra.", " ");
                }
                c.findf(matd, 15, 0, nin);
                c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                if c.mth == 1 {
                    c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    while nb != 0 {
                        c.moreio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    }
                    c.tab2io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    fc.negn = nint(scr[6]);
                    if fc.negn != 30 {
                        c.error("acelod", "30 groups are required for 30x20 photon matrix", " ");
                    }
                    fc.egn = vec![0.0; fc.negn as usize];
                    for i in 1..=fc.negn {
                        c.listio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        fc.egn[(i - 1) as usize] = sigfig(scr[2] / emev, 7, 0);
                        for j in 1..=fc.nbinp {
                            xss[next] = sigfig(scr[6 + j] / emev, 7, 0);
                            next += 1;
                        }
                    }
                }
            }
        }
        let lend = next - 1;
        let mut lendp = lend;

        //--store detailed photon production
        if fc.ntrp != 0 {
            acelpp(c, fc, fe, xss, &mut next, matd, nin);
            lendp = next - 1;
        }

        //--change energies to mev, and
        //--fix up sig figs in summation cross sections.
        for i in 1..=nes {
            xss[esz + i] = sigfig(xss[esz + i] / emev, 9, 0);
            xss[it + i] = sigfig(xss[it + i], 9, 0);
            xss[ic + i] = sigfig(xss[ic + i], 9, 0);
        }
        fc.esz = esz + 1;
        fc.end = lendp;
        fc.len2 = lendp;
        let _ = ie;

        //--load particle production information
        acelcp(c, fc, fe, xss, &mut next, matd, nin);
    }
}

/// `acensd`: process this neutron scattering distribution.
#[allow(clippy::too_many_arguments)]
fn acensd(
    c: &mut Ctx,
    fc: &Fc,
    xss: &mut RV,
    ir: i32,
    next: &mut i32,
    scr: &mut RV,
    nin: i32,
    ltt3: i32,
    lttn: &mut i32,
    ltt: &mut i32,
    last: i32,
    law: i32,
    ne: &mut i32,
    ie: &mut i32,
    il: &mut i32,
    iso: &mut i32,
    newfor: i32,
) {
    let emev = EMEV;
    let rmin = 1.0e-30f64;
    let (mut nb, mut nw, mut nw2) = (0i32, 0i32, 0i32);
    let and = fc.and;
    let land = fc.land;

    let mut idone = 0;
    let mut ne1 = 0;
    let mut nmu = 0;
    while idone == 0 {
        for j in 1..=*ne {
            if newfor == 0 {
                c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                while nb != 0 {
                    c.moreio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                }
            } else if law == 7 {
                c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                while nb != 0 {
                    c.moreio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                }
            } else if *ltt == 2 {
                c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                let mut ll = 1 + nw;
                while nb != 0 {
                    c.moreio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                    ll += nw;
                }
                pttab2(&mut scr.at(1));
            } else {
                c.listio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                let mut ll = 1 + nw;
                while nb != 0 {
                    c.moreio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw2);
                    ll += nw2;
                    nw += nw2; // nw is used in the if block that follows
                }
                if c.mfh == 6 {
                    let lang = nint(scr[3]);
                    if lang == 0 {
                        ptleg2(c, &mut scr.at(1));
                    } else {
                        let iint = lang - 10;
                        let nn = nint(scr[6]);
                        for kk in 1..=nw - 4 {
                            scr[3 + nw - kk] = scr[1 + nw - kk];
                        }
                        scr[5] = 1.0;
                        scr[6] = nn as f64;
                        scr[7] = nn as f64;
                        scr[8] = iint as f64;
                        pttab2(&mut scr.at(1));
                    }
                } else {
                    ptleg2(c, &mut scr.at(1));
                }
            }
            xss[*ie + j] = sigfig(scr[2] / emev, 7, 0);
            if law == 7 {
                nmu = nint(scr[4]);
            }
            let m = nint(scr[5]);
            let n = nint(scr[6]);
            if n <= 2 && newfor != 1 {
                xss[*il + j] = 0.0;
            } else {
                xss[*il + j] = (*next - and + 1) as f64;
                let nx = *next;
                if newfor != 0 {
                    xss[*il + j] = -xss[*il + j];
                    *iso = 0;
                    let iint = nint(scr[8]);
                    xss[nx] = iint as f64;
                    xss[nx + 1] = n as f64;
                    if nx + 2 + 3 * n > NXSS_I {
                        c.error("acensd", "insufficient storage for angular distributions.", " ");
                    }
                    for i in 1..=n {
                        xss[nx + 1 + i] = sigfig(scr[5 + 2 * m + 2 * i], 7, 0);
                        xss[nx + 1 + n + i] = sigfig(scr[6 + 2 * m + 2 * i], 7, 0);
                        if xss[nx + 1 + n + i] < rmin {
                            xss[nx + 1 + n + i] = 0.0;
                        }
                        if i == 1 {
                            xss[nx + 1 + 2 * n + i] = 0.0;
                        }
                        if i > 1 && iint == 1 {
                            let sum = xss[nx + 1 + 2 * n + i - 1]
                                + xss[nx + 1 + n + i - 1] * (xss[nx + 1 + i] - xss[nx + 1 + i - 1]);
                            xss[nx + 1 + 2 * n + i] = sigfig(sum, 7, 0);
                        }
                        if i > 1 && iint == 2 {
                            let sum = xss[nx + 1 + 2 * n + i - 1]
                                + (xss[nx + 1 + n + i] + xss[nx + 1 + n + i - 1])
                                    * (xss[nx + 1 + i] - xss[nx + 1 + i - 1])
                                    / 2.0;
                            xss[nx + 1 + 2 * n + i] = sigfig(sum, 7, 0);
                        }
                    }
                    let renorm = 1.0 / xss[nx + 1 + 3 * n];
                    for i in 1..=n {
                        xss[nx + 1 + 2 * n + i] = renorm * xss[nx + 1 + 2 * n + i];
                        xss[nx + 1 + 2 * n + i] = sigfig(xss[nx + 1 + 2 * n + i], 9, 0);
                    }
                    *next = nx + 2 + 3 * n;
                } else {
                    *iso = 0;
                    for i in 1..=n {
                        xss[*next] = sigfig(scr[2 * i + 2 * m + 5], 6, 0);
                        *next += 1;
                    }
                    if *next > NXSS_I {
                        c.error("acensd", "insufficient storage for angular distributions.", " ");
                    }
                }
            }
            if law == 7 {
                for _ in 1..=nmu {
                    c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    while nb != 0 {
                        c.moreio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    }
                }
            }
        }

        //--for ltt=3, there are two series, one for the legendre
        //--data, and one for the tabulated distributions.  after
        //--the first series, read the the tab2 for the second,
        //--move the already loaded data up to make room, and
        //--start reading the tabulated distributions.
        idone = 1;
        if ltt3 == 3 && *lttn == 1 {
            ne1 = *ne;
            c.tab2io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            *ne = nint(scr[6]);
            *ltt = 2;
            *lttn = 2;
            for i in *il + ne1 + 1..=*next {
                let ii = *next + *il + ne1 + 1 - i;
                xss[ii + 2 * *ne] = xss[ii];
            }
            for i in *il + 1..=*il + ne1 {
                let ii = *il + ne1 + *il + 1 - i;
                xss[ii + *ne] = xss[ii] - (2 * *ne) as f64;
            }
            *next += 2 * *ne;
            *il = *il + ne1 + *ne;
            *ie += ne1;
            xss[last] = (ne1 + *ne) as f64;
            idone = 0;
        } else if ltt3 == 3 && *lttn == 2 {
            *ne += ne1;
        }
    }

    //--shorten table for all-isotropic reactions.
    if *iso != 0 {
        xss[land + ir] = 0.0;
        *next = last;
    }
}

/// `acecpe`: process this charged-particle elastic distribution.
#[allow(clippy::too_many_arguments)]
fn acecpe(
    c: &mut Ctx,
    fc: &Fc,
    za: f64,
    xss: &mut RV,
    next: &mut i32,
    scr: &mut RV,
    nin: i32,
    awr: f64,
    awp: f64,
    spi: f64,
    ne: i32,
    lidp: i32,
    ie: i32,
    il: i32,
    nes: i32,
) {
    let emev = EMEV;
    let fm = 1.0e-12f64;
    let (mut nb, mut nw) = (0i32, 0i32);
    let and = fc.and;
    let esz = fc.esz;
    let izai = fc.izai;
    let awi = fc.awi;

    //--allocate scratch storage area
    let mut xxs = vec![0.0f64; ne.max(0) as usize + 2];
    let mut yys = vec![0.0f64; ne.max(0) as usize + 2];

    so(c, "\n working on charged-particle elastic");
    let amass = awr / awp;
    let llht = 1;
    scr[llht] = 0.0;
    scr[llht + 1] = 0.0;
    scr[llht + 2] = 0.0;
    scr[llht + 3] = 0.0;
    scr[llht + 4] = 1.0;
    scr[llht + 5] = ne as f64;
    scr[llht + 6] = ne as f64;
    scr[llht + 7] = 5.0;
    let lld = llht + 8 + 2 * ne;
    for j in 1..=ne {
        let mut ll = lld;
        c.listio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
        ll += nw;
        while nb != 0 {
            c.moreio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
            ll += nw;
        }
        let e = scr[lld + 1];
        let ltp = nint(scr[lld + 2]);
        scr[lld + 3] = lidp as f64;
        let mut nl = nint(scr[lld + 5]);
        if ltp < 12 {
            ptlegc(c, &mut scr.at(lld), awi, izai, awr, nint(za), spi);
            nl = nint(scr[lld + 5]);
            ll = lld + 6 + 2 * nl;
        }
        xss[ie + j] = sigfig(e / emev, 7, 0);
        xss[il + j] = -((*next - and + 1) as f64);
        let mut ien = 1;
        while xss[esz + ien + 1] < e && ien < nes {
            ien += 1;
        }
        let f = (xss[esz + ien + 1] - e) / (xss[esz + ien + 1] - xss[esz + ien]);
        let xelas = xss[esz + 3 * nes + ien] * f + xss[esz + 3 * nes + ien + 1] * (1.0 - f);
        so(c, &format!(" e,elas={}{}", e1p(e, 12, 4), e1p(xelas, 12, 4)));
        so(c, &format!("{}mu{}signi{}sigc{}sige{}ratr{}cumm", " ".repeat(15), " ".repeat(7), " ".repeat(8), " ".repeat(8), " ".repeat(8), " ".repeat(8)));
        let mut cumm = 0.0f64;
        let mut amul = 0.0f64;
        let mut smul = 0.0f64;
        let mut sigcl = 0.0f64;
        let mut ratr = 0.0f64;
        let mut ratrl = 0.0f64;
        let mut kk = 0i32;
        let mut iterp = 0;
        let mut eht = 0.0f64;
        for jl in 1..=nl {
            let mut ione = 0;
            while ione == 0 {
                let mut amuu = scr[lld + 6 + 2 * (jl - 1)];
                let mut pmu = scr[lld + 7 + 2 * (jl - 1)];
                let mut itwo = 0;
                let mut signi = 0.0f64;
                let mut sigc = 0.0f64;
                while itwo == 0 {
                    let i2s = nint(2.0 * spi);
                    let ai = awi * AMASSN;
                    let at = awr * AMASSN;
                    let zt = nint(za / 1000.0) as f64;
                    let zi = int((izai / 1000) as f64) as f64;
                    let cc1 = 2.0 * AMU * EV * powc(fm, 2) / powc(HBAR, 2);
                    let ee = (EV / 10000000.0) * (CLIGHT / 10.0);
                    let cc2 = powc(ee, 4) * AMU / (2.0 * powc(HBAR, 2) * EV);
                    let wn = at * sqrt(cc1 * e * ai) / (ai + at);
                    let eta = zt * zi * sqrt(cc2 * ai / e);
                    sigc = 0.0;
                    if lidp == 0 {
                        sigc = (powc(eta, 2) / powc(wn, 2)) / powc(1.0 - amuu, 2);
                    }
                    if lidp == 1 {
                        sigc = ((2.0 * powc(eta, 2) / powc(wn, 2)) / (1.0 - powc(amuu, 2)))
                            * ((1.0 + powc(amuu, 2)) / (1.0 - powc(amuu, 2))
                                + (ipow(-1, i2s) as f64) * cos(eta * log((1.0 + amuu) / (1.0 - amuu)))
                                    / (2.0 * spi + 1.0));
                    }
                    if ltp < 12 {
                        pmu -= sigc;
                    }
                    if iterp == 1 {
                        signi = (ratr - 1.0) * sigc;
                    } else {
                        signi = pmu * xelas;
                        if signi < -sigc {
                            signi = -sigc;
                        }
                    }
                    ratr = (sigc + signi) / sigc;
                    itwo = 1;
                    if jl > 1 && iterp == 0 && sigc > signi.abs() && sigc > (2.0 * sigcl) {
                        iterp = 1;
                        amuu = (amul + amuu) / 2.0;
                        ratr = (ratrl + ratr) / 2.0;
                        itwo = 0;
                    }
                }
                if jl > 1 {
                    cumm = cumm + (amuu - amul) * (signi + sigc + smul) / 2.0;
                }
                so(
                    c,
                    &format!(
                        "     {}{}{}{}{}{}",
                        e1p(amuu, 12, 4),
                        e1p(signi, 12, 4),
                        e1p(sigc, 12, 4),
                        e1p(sigc + signi, 12, 4),
                        e1p(ratr, 12, 4),
                        e1p(cumm, 12, 4)
                    ),
                );
                kk += 1;
                scr[ll + 3 * (kk - 1)] = amuu;
                scr[ll + 1 + 3 * (kk - 1)] = signi + sigc;
                scr[ll + 2 + 3 * (kk - 1)] = cumm;
                if jl > 1 {
                    eht = eht + (amuu - amul) * ((1.0 - amuu) * (signi + sigc) + (1.0 - amul) * smul) / 2.0;
                }
                amul = amuu;
                sigcl = sigc;
                smul = signi + sigc;
                ratrl = ratr;
                ione = 1;
                if iterp == 1 {
                    iterp = 0;
                    ione = 0;
                }
            }
        }
        scr[llht + 6 + 2 * j] = e;
        scr[llht + 7 + 2 * j] = 2.0 * amass * (e / emev) * eht * 2.0 * PI / powc(1.0 + amass, 2);
        if izai == nint(za) {
            scr[llht + 7 + 2 * j] = 0.0;
        }
        xxs[j as usize] = e;
        yys[j as usize] = cumm * 2.0 * PI;
        xss[*next] = 2.0;
        xss[*next + 1] = kk as f64;
        for ii in 1..=kk {
            xss[*next + 1 + ii] = sigfig(scr[ll + 3 * (ii - 1)], 7, 0);
            xss[*next + 1 + kk + ii] = sigfig(scr[ll + 1 + 3 * (ii - 1)] / cumm, 7, 0);
            xss[*next + 1 + 2 * kk + ii] = sigfig(scr[ll + 2 + 3 * (ii - 1)] / cumm, 9, 0);
        }
        *next = *next + 2 + 3 * kk;
    }

    //--adjust the elastic and total cross sections
    //--use log-log interpolation for the elastic and heat
    //--note that the heating for the elastic recoil
    //--particles up through alphas comes from acelcp
    //--and is reported as zero here.
    so(c, "\n new total, elastic, and heat");
    let mut nrr = 1;
    let mut npp = 2;
    let (mut en, mut idis) = (0.0f64, 0i32);
    for j in 1..=nes {
        let e = xss[esz + j];
        let signi = xss[esz + 3 * nes + j];
        xss[esz + nes + j] = xss[esz + nes + j] - signi;
        let mut jj = 1usize;
        while xxs[jj + 1] < e && (jj as i32) < ne {
            jj += 1;
        }
        let mut signow = 0.0f64;
        c.terp1(xxs[jj], yys[jj], xxs[jj + 1], yys[jj + 1], e, &mut signow, 5);
        signow = sigfig(signow, 7, 0);
        xss[esz + nes + j] = sigfig(xss[esz + nes + j] + signow, 9, 0);
        xss[esz + 3 * nes + j] = signow;
        let mut h = 0.0f64;
        c.terpa(&mut h, e, &mut en, &mut idis, &scr.at(llht), &mut npp, &mut nrr);
        h /= xss[esz + nes + j];
        if izai <= 2004 {
            h = 0.0;
        }
        so(
            c,
            &format!(
                "     {}{}{}{}",
                e1p(xss[esz + j], 12, 4),
                e1p(xss[esz + nes + j], 12, 4),
                e1p(xss[esz + 3 * nes + j], 12, 4),
                e1p(h, 12, 4)
            ),
        );
        xss[esz + 4 * nes + j] = sigfig(h, 7, 0);
    }
}

/// `acelf5`: process this reaction from File 5.
#[allow(clippy::too_many_arguments)]
fn acelf5(c: &mut Ctx, fc: &Fc, xss: &mut RV, next: &mut i32, i: i32, matd: i32, mt: i32, q: f64, nin: i32, ismooth: i32) {
    let nwscr = 5000i32;
    let emev = EMEV;
    let rmin = 1.0e-30f64;
    let zero = 0.0f64;
    let (mut nb, mut nw) = (0i32, 0i32);
    let ldlw = fc.ldlw;
    let dlw = fc.dlw;

    //--allocate scratch storage area
    let mut scr = RV::new(nwscr as usize + 200_000);

    //--find desired reaction
    c.findf(matd, 5, mt, nin);
    c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
    let nk = nint(scr[5]);
    xss[ldlw + i - 1] = (*next - dlw + 1) as f64;

    //--store each subsection
    let mut last = 0i32;
    for k in 1..=nk {
        c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        let u = scr[1];
        let lf = nint(scr[4]);
        let mut m = nint(scr[5]);
        let mut n = nint(scr[6]);
        let mut loc = 1 + nw;
        while nb != 0 {
            c.moreio(nin, 0, 0, &mut scr.at(loc), &mut nb, &mut nw);
            loc += nw;
        }
        if *next + 2 * m + 2 * n + 3 > NXSS_I {
            c.error("acelf5", "insufficient space for energy distributions", " ");
        }
        let mut jnt = nint(scr[8]);
        if k > 1 {
            xss[last] = (*next - dlw + 1) as f64;
        }
        last = *next;
        xss[*next] = 0.0;
        xss[*next + 1] = lf as f64;
        if lf == 1 {
            xss[*next + 1] = 4.0;
        }
        if lf == 12 {
            xss[*next + 1] = 4.0;
        }
        if m != 1 || jnt != 2 {
            let ja = *next + 3;
            xss[ja] = m as f64;
            let jb = ja + m;
            for j in 1..=m {
                xss[ja + j] = scr[5 + 2 * j];
                xss[jb + j] = scr[6 + 2 * j];
            }
            *next = jb + m + 1;
        } else {
            xss[*next + 3] = 0.0;
            *next += 4;
        }
        xss[*next] = n as f64;
        let l = 5 + 2 * m;
        for j in 1..=n {
            xss[j + *next] = sigfig(scr[2 * j + l] / emev, 7, 0);
            xss[j + n + *next] = scr[2 * j + 1 + l];
        }
        *next = *next + 2 * n + 1;
        xss[last + 2] = (*next - dlw + 1) as f64;

        //--store law data according to type
        //--laws 1, 5, 7, 9, 11 only

        //--law 1...tabulated distributions
        if lf == 1 {
            c.tab2io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            m = nint(scr[5]);
            n = nint(scr[6]);
            let mut jscr = 1;
            while nb != 0 {
                jscr += nw;
                if jscr > nwscr {
                    c.error("acelf5", "scratch storage exceeded reading lf=1", " ");
                }
                c.moreio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
            }
            if *next + 2 * m + 1 > NXSS_I {
                c.error("acelf5", "insufficient space for energy distributions", " ");
            }
            jnt = nint(scr[8]);
            jnt %= 10;
            if jnt > 2 {
                jnt = 2;
            }
            if m != 1 || jnt != 2 {
                xss[*next] = m as f64;
                for j in 1..=m {
                    xss[j + *next] = scr[5 + 2 * j];
                    jnt = nint(scr[6 + 2 * j]);
                    jnt %= 10;
                    if jnt > 2 {
                        jnt = 2;
                    }
                    xss[j + m + *next] = jnt as f64;
                }
                *next = *next + 1 + 2 * m;
            } else {
                xss[*next] = 0.0;
                *next += 1;
            }
            xss[*next] = n as f64;
            let nextn = *next + n;
            let mut nexd = nextn + n + 1;
            let ne = n;
            for j in 1..=ne {
                c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                let mut jscr = 1;
                while nb != 0 {
                    jscr += nw;
                    if jscr > nwscr {
                        c.error("acelf5", "scratch storage exceeded reading lf=1", " ");
                    }
                    c.moreio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
                }
                let e = c.c2h;
                xss[*next + j] = sigfig(e / emev, 7, 0);
                xss[nextn + j] = (nexd - dlw + 1) as f64;
                m = c.n1h;
                n = c.n2h;
                jnt = nint(scr[6 + 2 * m]);
                if ismooth > 0 && mt == 18 && jnt == 2 {
                    so(
                        c,
                        " may supplement the fission grid above 10 MeV using exponential shape if delta-E exceeds 200 keV.",
                    );
                    let mut ix = 1;
                    while ix < n {
                        let jscr = 5 + 2 * m + 2 * ix;
                        if scr[jscr] < 9.99e6 {
                            ix += 1;
                        } else {
                            let dele = scr[jscr + 2] - scr[jscr];
                            if dele > 2.0e5 {
                                let mut ixx = n;
                                while ixx >= ix + 1 {
                                    scr[6 + 2 * m + 2 * ixx + 8] = scr[6 + 2 * m + 2 * ixx];
                                    scr[5 + 2 * m + 2 * ixx + 8] = scr[5 + 2 * m + 2 * ixx];
                                    ixx -= 1;
                                }
                                let mut ta11 = zero;
                                if scr[jscr + 11] == zero {
                                    ta11 = scr[jscr + 11];
                                    scr[jscr + 11] = 1.0e-6 * scr[jscr + 1];
                                }
                                for ixx in 1..=4 {
                                    scr[jscr + 2 * ixx] = scr[jscr] + ixx as f64 * dele / 5.0;
                                    let mut y = 0.0f64;
                                    c.terp1(
                                        scr[jscr],
                                        scr[jscr + 1],
                                        scr[jscr + 10],
                                        scr[jscr + 11],
                                        scr[jscr + 2 * ixx],
                                        &mut y,
                                        4,
                                    );
                                    scr[jscr + 2 * ixx + 1] = y;
                                }
                                if ta11 != zero {
                                    scr[jscr + 11] = ta11;
                                }
                                n += 4;
                                ix += 5;
                            } else {
                                ix += 1;
                            }
                        }
                    }
                }
                xss[nexd] = jnt as f64;
                xss[nexd + 1] = n as f64;
                nexd += 1;
                xss[nexd + 1 + 2 * n] = 0.0;
                for ki in 1..=n {
                    let mut ep = scr[5 + 2 * m + 2 * ki];
                    if ep > e && q < zero {
                        so(
                            c,
                            &format!(
                                "\n ---warning from acelod---      mf5 ep.gt.e with negative q\n      mt={} e={} ep={}\n      patching...",
                                ffmt::i(mt, 3),
                                e1p(e / emev, 12, 4),
                                e1p(ep / emev, 12, 4)
                            ),
                        );
                        ep = e - ((n - ki) * 1000) as f64;
                        scr[5 + 2 * m + 2 * ki] = ep;
                    }
                    xss[ki + nexd] = sigfig(scr[5 + 2 * m + 2 * ki] / emev, 7, 0);
                    xss[ki + n + nexd] = sigfig(scr[6 + 2 * m + 2 * ki] * emev, 7, 0);
                    if xss[ki + n + nexd] < rmin {
                        xss[ki + n + nexd] = 0.0;
                    }
                    if ki > 1 && jnt == 1 {
                        xss[ki + 2 * n + nexd] = xss[ki + 2 * n - 1 + nexd]
                            + scr[6 + 2 * m + 2 * (ki - 1)] * (scr[5 + 2 * m + 2 * ki] - scr[5 + 2 * m + 2 * (ki - 1)]);
                    }
                    if ki > 1 && jnt == 2 {
                        xss[ki + 2 * n + nexd] = xss[ki + 2 * n - 1 + nexd]
                            + ((scr[6 + 2 * m + 2 * (ki - 1)] + scr[6 + 2 * m + 2 * ki]) / 2.0)
                                * (scr[5 + 2 * m + 2 * ki] - scr[5 + 2 * m + 2 * (ki - 1)]);
                    }
                }
                // renormalize
                let mut renorm = 1.0f64;
                if xss[3 * n + nexd] != zero {
                    renorm = 1.0 / xss[3 * n + nexd];
                }
                for ki in 1..=n {
                    xss[ki + n + nexd] = sigfig(xss[ki + n + nexd] * renorm, 7, 0);
                    xss[ki + 2 * n + nexd] = sigfig(xss[ki + 2 * n + nexd] * renorm, 9, 0);
                }
                nexd = nexd + 3 * n + 1;
            }
            *next = nexd;

        //--law 5...generalized evaporation spectrum
        } else if lf == 5 {
            c.error("acelf5", "sorry. acer cannot handle lf=5.", "you will have to patch the evaluation to use lf=1.");

        //--law 7...simple fission spectrum
        //--law 9...evaporation spectrum
        } else if lf == 7 || lf == 9 {
            c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            m = nint(scr[5]);
            n = nint(scr[6]);
            let mut jscr = 1;
            while nb != 0 {
                jscr += nw;
                if jscr > nwscr {
                    c.error("acelf5", "scratch storage exceeded reading lf=7 or 9", " ");
                }
                c.moreio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
            }
            if *next + 2 * m + 2 * n + 2 > NXSS_I {
                c.error("acelf5", "insufficient space for energy distributions", " ");
            }
            jnt = nint(scr[8]);
            if m != 1 || jnt != 2 {
                xss[*next] = m as f64;
                for j in 1..=m {
                    xss[j + *next] = scr[5 + 2 * j];
                    xss[j + m + *next] = scr[6 + 2 * j];
                }
                *next = *next + 2 * m + 1;
            } else {
                xss[*next] = 0.0;
                *next += 1;
            }
            xss[*next] = n as f64;
            for j in 1..=n {
                xss[j + *next] = sigfig(scr[5 + 2 * j + 2 * m] / emev, 7, 0);
                xss[j + n + *next] = sigfig(scr[6 + 2 * j + 2 * m] / emev, 7, 0);
            }
            *next = *next + 1 + 2 * n;
            xss[*next] = u / emev;
            *next += 1;

        //--law 11...watt fission spectrum
        } else if lf == 11 {
            c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            m = nint(scr[5]);
            n = nint(scr[6]);
            jnt = nint(scr[8]);
            loc = 1 + nw;
            while nb != 0 {
                c.moreio(nin, 0, 0, &mut scr.at(loc), &mut nb, &mut nw);
                loc += nw;
            }
            if *next + 2 * m + 2 * n + 2 > NXSS_I {
                c.error("acelf5", "insufficient space for energy distributions", " ");
            }
            if m != 1 || jnt != 2 {
                xss[*next] = m as f64;
                for j in 1..=m {
                    xss[j + *next] = sigfig(scr[5 + 2 * j] / emev, 7, 0);
                    xss[j + m + *next] = sigfig(scr[6 + 2 * j] / emev, 7, 0);
                }
                *next = *next + 2 * m + 1;
            } else {
                xss[*next] = 0.0;
                *next += 1;
            }
            xss[*next] = n as f64;
            for j in 1..=n {
                xss[j + *next] = sigfig(scr[5 + 2 * j + 2 * m] / emev, 7, 0);
                xss[j + n + *next] = sigfig(scr[6 + 2 * j + 2 * m] / emev, 7, 0);
            }
            *next = *next + 1 + 2 * n;
            c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            m = nint(scr[5]);
            n = nint(scr[6]);
            loc = 1 + nw;
            while nb != 0 {
                c.moreio(nin, 0, 0, &mut scr.at(loc), &mut nb, &mut nw);
                loc += nw;
            }
            if *next + 2 * m + 2 * n + 2 > NXSS_I {
                c.error("acelf5", "insufficient space for energy distributions", " ");
            }
            jnt = nint(scr[8]);
            if m != 1 || jnt != 2 {
                xss[*next] = m as f64;
                for j in 1..=m {
                    // as in the Fortran (index n, values of the table)
                    xss[j + *next] = sigfig(scr[5 + 2 * j + 2 * m] / emev, 7, 0);
                    xss[j + n + *next] = sigfig(scr[6 + 2 * j + 2 * m] / emev, 7, 0);
                }
                *next = *next + 1 + 2 * m;
            } else {
                xss[*next] = 0.0;
                *next += 1;
            }
            xss[*next] = n as f64;
            for j in 1..=n {
                xss[j + *next] = sigfig(scr[5 + 2 * j + 2 * m] / emev, 7, 0);
                xss[j + n + *next] = sigfig(scr[6 + 2 * j + 2 * m] * emev, 7, 0);
            }
            *next = *next + 1 + 2 * n;
            xss[*next] = sigfig(u / emev, 7, 0);
            *next += 1;

        //--law 12...madland-nix fission spectrum
        } else if lf == 12 {
            let ismax = 20usize;
            let jsmax = 500i32;
            let tol = 0.02e0f64;
            let tmin = 1.0e-12f64;
            let mut xs = [0.0f64; 21];
            let mut ys = [0.0f64; 21];
            let mut xxs = vec![0.0f64; jsmax as usize + 1];
            let mut yys = vec![0.0f64; jsmax as usize + 1];
            c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            loc = 1 + nw;
            while nb != 0 {
                c.moreio(nin, 0, 0, &mut scr.at(loc), &mut nb, &mut nw);
                loc += nw;
            }
            let efl = scr[1];
            let efh = scr[2];
            m = nint(scr[5]);
            n = nint(scr[6]);
            jnt = nint(scr[8]);
            let emin = scr[7 + 2 * m];
            let emax = scr[7 + 2 * m + 2 * n - 2];
            xss[*next] = 0.0;
            *next += 1;
            xss[*next] = n as f64;
            let nextn = *next + n;
            let mut nexd = nextn + n + 1;
            // convert madland-nix to ace law=4 using the given e grid
            // and developing the e' grid adaptively.
            for ie in 1..=n {
                let tme = scr[5 + 2 * m + 2 * ie];
                let tmt = scr[6 + 2 * m + 2 * ie];
                // prime the adaptive stack
                let mut renorm = 0.0f64;
                let mut js = 0i32;
                let mut is = 3usize;
                xs[3] = emin;
                ys[3] = fmn(c, emin, efl, efh, tmt);
                xs[2] = emev;
                ys[2] = fmn(c, xs[2], efl, efh, tmt);
                xs[1] = emax;
                ys[1] = fmn(c, emax, efl, efh, tmt);
                let (mut xm, mut yt) = (0.0f64, 0.0f64);
                // carry out the adaptive linearization
                while is > 0 {
                    let mut dy = 0.0f64;
                    let mut test = 1.0f64;
                    if is > 1 && is < ismax {
                        xm = (xs[is - 1] + xs[is]) / 2.0;
                        let ym = (ys[is - 1] + ys[is]) / 2.0;
                        yt = fmn(c, xm, efl, efh, tmt);
                        test = tol * yt.abs() + tmin;
                        dy = (yt - ym).abs();
                    }
                    if dy > test {
                        // not converged.
                        // add midpoint to stack and continue.
                        is += 1;
                        xs[is] = xs[is - 1];
                        ys[is] = ys[is - 1];
                        xs[is - 1] = xm;
                        ys[is - 1] = yt;
                    } else {
                        // converged.
                        // move top point in stack to temporary spectrum.
                        js += 1;
                        if js > jsmax {
                            js = jsmax;
                        }
                        let ju = js as usize;
                        xxs[ju] = xs[is];
                        yys[ju] = ys[is];
                        if js > 1 {
                            renorm = renorm + (xxs[ju] - xxs[ju - 1]) * (yys[ju] + yys[ju - 1]) / 2.0;
                        }
                        is -= 1;
                    }
                }
                // transfer spectrum to law 4
                renorm = 1.0 / renorm;
                jnt = 2;
                xss[*next + ie] = sigfig(tme / emev, 7, 0);
                xss[nextn + ie] = (nexd - dlw + 1) as f64;
                xss[nexd] = jnt as f64;
                nexd += 1;
                xss[nexd] = js as f64;
                xss[nexd + 1 + 2 * js] = 0.0;
                for ki in 1..=js {
                    let ku = ki as usize;
                    xss[ki + nexd] = sigfig(xxs[ku] / emev, 7, 0);
                    xss[ki + js + nexd] = sigfig(yys[ku] * renorm * emev, 7, 0);
                    if ki > 1 && jnt == 1 {
                        xss[ki + 2 * js + nexd] = xss[ki + 2 * js - 1 + nexd] + renorm * yys[ku] * (xxs[ku] - xxs[ku - 1]);
                    }
                    if ki > 1 && jnt == 2 {
                        xss[ki + 2 * js + nexd] =
                            xss[ki + 2 * js - 1 + nexd] + renorm * (yys[ku] + yys[ku - 1]) * (xxs[ku] - xxs[ku - 1]) / 2.0;
                    }
                }
                nexd = nexd + 3 * js + 1;
            }
            *next = nexd;

        //--illegal value of lf
        } else {
            c.error("acelf5", &format!("illegal lf={}", ffmt::i(lf, 2)), " ");
        }
    }
    c.tosend(nin, 0, 0, &mut scr.at(1));
}

/// `acelf6`: prepare generalized yields and energy-angle distributions
/// for this reaction from File 6.
#[allow(clippy::too_many_arguments)]
fn acelf6(
    c: &mut Ctx,
    fc: &Fc,
    xss: &mut RV,
    next: &mut i32,
    i: i32,
    matd: i32,
    mt: i32,
    q: f64,
    iza: i32,
    izai: i32,
    nin: i32,
    newfor: i32,
    ismooth: i32,
) {
    let nwscr = 1_000_000i32;
    let emev = EMEV;
    let small = 1.0e-30f64;
    let etop = 1.0e10f64;
    let up = 1.00001e0f64;
    let elow = 1.0e-5f64;
    let zero = 0.0f64;
    let one = 1.0f64;
    let ten = 10.0f64;
    let (mut nb, mut nw) = (0i32, 0i32);
    let tyr = fc.tyr;
    let ldlw = fc.ldlw;
    let dlw = fc.dlw;

    //--allocate scratch storage
    let mut scr = RV::new(nwscr as usize + SLACK);
    let mut loc = vec![0i32; 64];

    //--generalized yield from file 6
    c.findf(matd, 6, mt, nin);
    c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
    let mut jp = nint(scr[3]);
    let mut jpn = jp % 10;
    let mut lct = nint(scr[4]);
    if lct > 2 {
        lct = 2;
    }
    let nk = nint(scr[5]);
    let mut jscr = 1i32;
    let mut ivar = 0;
    let mut ik = 0i32;
    let mut idone = 0;
    let mut ikk = 0;
    let mut m = 0i32;
    let mut n: i32;
    let mut jnt: i32;
    let mut igyl = 0i32;
    let mut yield_ = 0.0f64;
    let mut last = 0i32;
    let mut nexd: i32;
    let mut law = 0i32;
    let mut zap: f64;
    let mut test: f64;
    let mut eemx = 0.0f64;
    let mut ii = 0i32;
    while idone == 0 {
        ikk += 1;
        c.tab1io(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
        zap = scr[jscr];
        test = 1.0;
        test /= 1000.0;
        law = nint(scr[jscr + 3]);
        if zap == zero || zap - izai as f64 > test || jpn == 2 || (jpn == 1 && ikk > 1) {
            idone = 1;
        } else {
            //--wrong zap.  skip this subsection
            if (zap - izai as f64).abs() > test {
                while nb != 0 {
                    c.moreio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
                }
                skip6a(c, nin, &mut scr.at(jscr), law);

            //--got desired zap
            } else {
                ik += 1;
                loc[ik as usize] = jscr;
                if law != 1 && law != 6 && law != 7 {
                    c.error("acelf6", "illegal law for endf6 file6 neutrons", " ");
                }
                m = nint(scr[jscr + 4]);
                n = nint(scr[jscr + 5]);
                jnt = nint(scr[jscr + 5 + 2 * m]);
                if *next + 2 * m + 2 * n + 3 > NXSS_I {
                    c.error("acelf6", "insufficient space for mf6 neutron yield", " ");
                }
                jscr += nw;
                while nb != 0 {
                    c.moreio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
                    jscr += nw;
                    if jscr > nwscr {
                        c.error("acelf6", "exceeded scratch storage", " ");
                    }
                }
                let mut nnn = n;
                if jnt == 1 {
                    nnn -= 1;
                }
                if nnn >= 2 {
                    for j in 2..=nnn {
                        ii = loc[ik as usize] + 5 + 2 * m + 2 * j;
                        if scr[ii] - scr[ii - 2] != zero {
                            ivar = 1;
                        }
                    }
                    eemx = scr[ii - 1];
                }
                ii = loc[ik as usize] + 5 + 2 * m + 2;
                test = 1.0;
                test /= 1000.0;
                if ivar == 0 && (scr[ii] - nint(scr[ii]) as f64).abs() > test {
                    ivar = 2;
                }
                skip6a(c, nin, &mut scr.at(jscr), law);
            }
        }
        if ikk == nk {
            idone = 1;
        }
    }
    if ik == 0 {
        let strng = format!("outgoing{} mt {}", ffmt::i(izai, 6), ffmt::i(mt, 3));
        c.error("acelf6", "could not find required mf6 subsection", &strng);
    }
    if ik > 1 {
        so(c, &format!("\n multiple mf6 subsections found for mt={}", ffmt::i(c.mth, 3)));
    }
    if ivar == 1 {
        so(c, &format!("\n energy-dependent mf6 yields found for mt={}", ffmt::i(c.mth, 3)));
    }
    if ivar == 2 {
        so(c, &format!("\n non-integer mf6 yields found for mt={}", ffmt::i(c.mth, 3)));
    }

    //--constant integer yield or yields
    if ivar <= 0 {
        yield_ = 0.0;
        for j in 1..=ik {
            ii = loc[j as usize] + 7 + 2 * m;
            yield_ += scr[ii];
        }
        let mut ntyr = nint(yield_);
        let mth = c.mth;
        if (6..=9).contains(&mth) {
            ntyr *= 2;
        }
        if (46..=49).contains(&mth) {
            ntyr *= 2;
        }
        if mth == 18 {
            ntyr = 19;
        }
        if mth == 18 {
            lct = 1; // forces lab system for fission
        }
        xss[tyr + i - 1] = ((3 - 2 * lct) * ntyr) as f64;
        if law == 6 {
            xss[tyr + i - 1] = -ntyr as f64;
        }

    //--generalized yield
    } else {
        let ntyr = 100 + *next - dlw + 1;
        xss[tyr + i - 1] = ((3 - 2 * lct) * ntyr) as f64;
        igyl = *next;
        let mut xnext = 0.0f64;
        let mut k = -1i32;
        let ishift = 500;
        let (mut y, mut xn, mut idis) = (0.0f64, 0.0f64, 0i32);
        while k <= 0 || xnext < etop {
            k += 1;
            let xx = xnext;
            let mut yy = 0.0f64;
            xnext = etop;
            for j in 1..=ik {
                let iij = loc[j as usize];
                let mut ip = 2;
                let mut ir = 1;
                c.terpa(&mut y, xx, &mut xn, &mut idis, &scr.at(iij), &mut ip, &mut ir);
                if k == 0 && xn < xnext {
                    xnext = xn;
                }
                if k != 0 {
                    yy += y;
                    if idis == 1 && xx < xn - xn / 10000.0 {
                        xn = sigfig(xn, 7, -1);
                    }
                    if xx < eemx {
                        xnext = xn;
                    }
                }
            }
            if k > 0 {
                xss[*next + 2 * k + ishift] = xx;
                xss[*next + 2 * k + 1 + ishift] = sigfig(yy, 7, 0);
                if 2 * k + 2 >= ishift {
                    c.error("acelf6", "storage exceeded for generalized yield", " ");
                }
            }
        }
        xss[*next] = 0.0;
        xss[*next + 1] = k as f64;
        for j in 1..=k {
            let eyl = xss[*next + 2 * j + ishift];
            xss[*next + 1 + j] = sigfig(eyl / emev, 7, 0);
            xss[*next + 1 + k + j] = sigfig(xss[*next + 2 * j + 1 + ishift], 7, 0);
        }
        *next = *next + 2 * k + 2;
    }

    //--return to the beginning of the section
    c.findf(matd, 6, mt, nin);
    c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
    xss[ldlw + i - 1] = (*next - dlw + 1) as f64;
    jp = nint(scr[3]);
    jpn = jp % 10;
    ik = 0;
    ikk = 0;
    loop {
        // 110
        ikk += 1;
        if ikk > nk {
            break;
        }
        jscr = 1;
        c.tab1io(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
        zap = scr[1];
        test = 1.0;
        test /= 1000.0;
        law = nint(scr[4]);
        if zap == zero || zap - izai as f64 > test {
            break;
        }
        if jpn == 2 || (jpn == 1 && ikk > 1) {
            break;
        }
        if (zap - izai as f64).abs() >= test {
            // skip this subsection
            while nb != 0 {
                c.moreio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
            }
            skip6a(c, nin, &mut scr.at(jscr), law);
            continue;
        }
        // 120
        ik += 1;
        m = nint(scr[5]);
        n = nint(scr[6]);
        jnt = nint(scr[8]);
        jscr += nw;
        while nb != 0 {
            c.moreio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
            jscr += nw;
            if jscr > nwscr {
                c.error("acelf6", "exceeded scratch storage", " ");
            }
        }

        //--store yield
        if ik > 1 {
            xss[last] = (*next - dlw + 1) as f64;
        }
        last = *next;
        xss[*next] = 0.0;
        if law == 1 {
            xss[*next + 1] = 44.0;
        } else if law == 7 {
            xss[*next + 1] = 67.0;
        } else {
            xss[*next + 1] = 66.0;
        }
        *next += 3;
        if ivar <= 0 {
            if m != 1 || jnt != 2 {
                xss[*next] = m as f64;
                for k in 1..=m {
                    xss[*next + k] = scr[5 + 2 * k];
                    xss[*next + m + k] = scr[6 + 2 * k];
                }
                *next = *next + 1 + 2 * m;
            } else {
                xss[*next] = 0.0;
                *next += 1;
            }
            xss[*next] = n as f64;
            for k in 1..=n {
                xss[*next + k] = sigfig(scr[5 + 2 * m + 2 * k] / emev, 7, 0);
                xss[*next + n + k] = sigfig(scr[6 + 2 * m + 2 * k] / yield_, 7, 0);
            }
            *next = *next + 1 + 2 * n;
        } else {
            let ngyl = nint(xss[igyl + 1]);
            xss[*next] = 0.0;
            *next += 1;
            xss[*next] = ngyl as f64;
            for j in 1..=ngyl {
                let mut eyl = xss[igyl + 1 + j] * emev;
                if j == 1 {
                    eyl *= up;
                }
                if j == ngyl {
                    eyl /= up;
                }
                let mut gyl = xss[igyl + 1 + ngyl + j];
                let mut lgyl = igyl + 2;
                if j == 1 {
                    c.terp1(xss[lgyl], xss[lgyl + ngyl], xss[lgyl + 1], xss[lgyl + 1 + ngyl], eyl / emev, &mut gyl, 2);
                }
                lgyl = igyl + 1 + ngyl;
                if j == ngyl {
                    c.terp1(xss[lgyl - 1], xss[lgyl - 1 + ngyl], xss[lgyl], xss[lgyl + ngyl], eyl / emev, &mut gyl, 2);
                }
                let mut ir = 1;
                let mut ip = 2;
                let (mut y, mut en, mut idis) = (0.0f64, 0.0f64, 0i32);
                c.terpa(&mut y, eyl, &mut en, &mut idis, &scr.at(1), &mut ip, &mut ir);
                if j == 1 {
                    eyl /= up;
                }
                if j == ngyl {
                    eyl *= up;
                }
                xss[*next + j] = sigfig(eyl / emev, 7, 0);
                let mut yy = y;
                if gyl > 0.0 {
                    yy /= gyl;
                }
                xss[*next + ngyl + j] = sigfig(yy, 7, 0);
            }
            *next = *next + 1 + 2 * ngyl;
        }

        //--phase-space distribution
        if law == 6 {
            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            let apsx = scr[1];
            let npsx = nint(scr[6]);
            xss[last + 2] = (*next - dlw + 1) as f64;
            xss[*next] = npsx as f64;
            xss[*next + 1] = apsx;
            xss[*next + 2] = 2.0;
            *next += 3;
            let step1 = pow(ten, one / 5.0);
            let step2 = one / 50.0;
            let mut xx = elow;
            n = 1;
            let test1 = one + one / 100000.0;
            let test2 = one / 10.0 - one / 1000000.0;
            let test3 = one - one / 10000.0;
            while xx < test1 {
                n += 1;
                if xx < test2 {
                    xx *= step1;
                } else {
                    xx += step2;
                }
            }
            let nn = n;
            xss[*next] = nn as f64;
            let mut xl = 0.0f64;
            let mut pl = 0.0f64;
            let mut yn = 0.0f64;
            n = 1;
            xss[*next + n] = xl; // values between zero and one, Eout/E^i_max
            xss[*next + nn + n] = pl; // probability
            xss[*next + 2 * nn + n] = yn; // cumulative probability
            xx = elow; // 1e-5
            while xx < test1 {
                // as long as xx is smaller than 0.99999
                n += 1;
                let pn;
                if xx > test3 {
                    xx = 1.0;
                    pn = 0.0;
                } else {
                    let rn = 3.0f64;
                    // ENDF formula 6.21, with Eprime normalised to E^i_max
                    pn = sqrt(xx) * pow(1.0 - xx, rn * npsx as f64 / 2.0 - 4.0);
                }
                yn = yn + (xx - xl) * (pn + pl) / 2.0;
                xss[*next + n] = sigfig(xx, 7, 0);
                xss[*next + nn + n] = pn;
                xss[*next + 2 * nn + n] = yn;
                xl = xx;
                pl = pn;
                test = one / 10.0;
                test = test - test / 10000.0;
                if xx < test {
                    xx *= step1;
                } else {
                    xx += step2;
                }
            }
            let sum = yn;
            for k in 1..=nn {
                xss[*next + nn + k] = sigfig(xss[*next + nn + k] / sum, 7, 0);
                xss[*next + 2 * nn + k] = sigfig(xss[*next + 2 * nn + k] / sum, 9, 0);
            }
            *next = *next + 1 + 3 * nn;

        //--other energy-angle distributions
        } else {
            c.tab2io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            let lang = nint(scr[3]);
            if law == 1 && (lang < 1 || (lang > 2 && lang < 11) || lang > 13) {
                c.error("acelf6", "only lang=1,2,11-13 allowed for endf-6 file 6 neutrons", " ");
            }
            if newfor == 0 && law == 1 && lct == 2 && lang != 2 {
                so(c, &format!("\n converting to kalbach: mt ={}", ffmt::i(c.mth, 4)));
                xss[tyr + i - 1] = -xss[tyr + i - 1].abs();
            }
            if newfor == 1 && law == 1 && lang != 2 {
                xss[last + 1] = 61.0;
            }
            let lep = nint(scr[4]);
            m = nint(scr[5]);
            n = nint(scr[6]);
            if *next + 2 * m + 1 > NXSS_I {
                c.error("acelf6", "insufficient space for mf6 tab2", " ");
            }
            jnt = nint(scr[8]);
            jnt %= 10;
            if jnt > 2 {
                jnt = 2;
            }
            xss[last + 2] = (*next - dlw + 1) as f64;
            if m != 1 || jnt != 2 {
                xss[*next] = m as f64;
                for k in 1..=m {
                    xss[*next + k] = scr[5 + 2 * k];
                    jnt = nint(scr[6 + 2 * k]);
                    jnt %= 10;
                    if jnt > 2 {
                        jnt = 2;
                    }
                    xss[*next + m + k] = jnt as f64;
                }
                *next = *next + 1 + 2 * m;
            } else {
                xss[*next] = 0.0;
                *next += 1;
            }
            xss[*next] = n as f64;
            let nextn = *next + n;
            nexd = nextn + n + 1;
            let ne = n;

            //--loop over incident energies
            for j in 1..=ne {
                if law != 7 {
                    jscr = 1;
                    c.listio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
                    jscr += nw;
                    while nb != 0 {
                        c.moreio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
                        jscr += nw;
                    }
                    xss[*next + j] = sigfig(c.c2h / emev, 7, 0);
                    let ee = c.c2h / emev;
                    xss[nextn + j] = (nexd - dlw + 1) as f64;
                    let nd = nint(scr[3]);
                    let na = nint(scr[4]);
                    let ncyc = na + 2;
                    let mut nx = nint(scr[5]);
                    n = nint(scr[6]);
                    let eout1 = scr[7] / emev; // First tabulated outgoing energy (in MeV) at incident energy ee
                    if *next + 5 * n > NXSS_I {
                        c.error("acelf6", "insufficient storage for energy distributions.", " ");
                    }

                    // extend low histogram bins as sqrt(e) using log energy scale
                    // only do this for outgoing neutrons with law=1, lang=2
                    // only do this if there are no discrete data
                    // only do this if the first tabulated outgoing energy is zero
                    if ismooth > 0 && law == 1 && lang == 2 && lep == 1 && zap == 1.0 && nd == 0 && eout1 == 0.0 {
                        // a default real constant
                        let fx = 0.8409f32 as f64;
                        let ex = 40.0f64;
                        let mut cx = scr[7 + ncyc] * scr[8];
                        while n > 2 {
                            let cxx = cx + scr[8 + ncyc] * (scr[7 + 2 * ncyc] - scr[7 + ncyc]);
                            if (cxx / pow(scr[7 + 2 * ncyc], 1.5) - cx / pow(scr[7 + ncyc], 1.5)).abs()
                                > cx / pow(scr[7 + ncyc], 1.5) / 50.0
                            {
                                break;
                            }
                            scr[8] = (scr[8] * scr[7 + ncyc] + scr[8 + ncyc] * (scr[7 + 2 * ncyc] - scr[7 + ncyc]))
                                / scr[7 + 2 * ncyc];
                            for ix in 1..=nx - 2 * ncyc {
                                scr[6 + ix + ncyc] = scr[6 + ix + 2 * ncyc];
                            }
                            cx = cxx;
                            nx -= ncyc;
                            n -= 1;
                        }
                        so(
                            c,
                            &format!(
                                " extending histograms as sqrt(E) below{} MeV for E={} MeV mt={}",
                                e1p(scr[7 + ncyc] / emev, 10, 2),
                                e1p(ee, 10, 2),
                                ffmt::i(mt, 3)
                            ),
                        );
                        while scr[7 + ncyc] > ex {
                            let mut ix = nx;
                            while ix >= 1 {
                                scr[6 + ncyc + ix] = scr[6 + ix];
                                ix -= 1;
                            }
                            scr[7 + ncyc] = fx * scr[7 + 2 * ncyc];
                            scr[7 + ncyc] = sigfig(scr[7 + ncyc], 6, 0);
                            let val = scr[8];
                            scr[8] = sqrt(fx) * val;
                            scr[8] = sigfig(scr[8], 6, 0);
                            scr[8 + ncyc] = (1.0 - fx * sqrt(fx)) * val / (1.0 - fx);
                            scr[8 + ncyc] = sigfig(scr[8 + ncyc], 6, 0);
                            nx += ncyc;
                            jscr += ncyc;
                            n += 1;
                        }
                    // extend to lower energy as sqrt(e) using linear interpol
                    // only do this for outgoing neutrons with law=1, lang=2
                    // only do this if there are no discrete data
                    // only do this if the first tabulated outgoing energy is zero
                    } else if ismooth > 0
                        && law == 1
                        && lang == 2
                        && lep == 2
                        && zap == 1.0
                        && n > 3
                        && nd == 0
                        && eout1 == 0.0
                    {
                        let ex = 40.0f64;
                        let fx = 0.50f64;
                        let mut nn = 0;
                        // make room for initial data at zero energy, then
                        // insert those zero energy data
                        if scr[7] > ex {
                            so(
                                c,
                                &format!(
                                    " extending lin-lin as sqrt(E) below{} MeV for E={} MeV mt={}",
                                    e1p(scr[7] / emev, 10, 2),
                                    e1p(ee, 10, 2),
                                    ffmt::i(mt, 3)
                                ),
                            );
                            let mut ix = nx;
                            while ix >= 1 {
                                scr[6 + ncyc + ix] = scr[6 + ix];
                                ix -= 1;
                            }
                            for iij in 1..=ncyc {
                                scr[6 + iij] = 0.0;
                            }
                            nx += ncyc;
                            jscr += ncyc;
                            n += 1;
                        }
                        // insert new data between the original E1 and zero.
                        // continue until reach an energy below ex.
                        while scr[7 + ncyc] > ex {
                            nn += 1;
                            let mut ix = nx;
                            while ix >= ncyc + 1 {
                                scr[6 + ncyc + ix] = scr[6 + ix];
                                ix -= 1;
                            }
                            scr[7 + ncyc] = fx * scr[7 + 2 * ncyc];
                            scr[7 + ncyc] = sigfig(scr[7 + ncyc], 6, 0);
                            for iij in 2..=ncyc {
                                scr[6 + ncyc + iij] = scr[6 + 2 * ncyc + iij] * sqrt(scr[7 + ncyc] / scr[7 + 2 * ncyc]);
                            }
                            nx += ncyc;
                            jscr += ncyc;
                            n += 1;
                            scr[5] = nx as f64;
                            scr[6] = n as f64;
                        }
                        // if new data were inserted, need to renormalize
                        // the emission distribution back to unity.
                        if nn > 0 {
                            let mut cxx = 0.0f64;
                            let mut e1 = scr[7];
                            let mut p1 = scr[8];
                            let mut ix = 1 + ncyc;
                            while ix <= nx {
                                let e2 = scr[6 + ix];
                                let p2 = scr[7 + ix];
                                cxx = cxx + (e2 - e1) * (p1 + p2) / 2.0;
                                e1 = e2;
                                p1 = p2;
                                ix += ncyc;
                            }
                            if cxx != 0.0 {
                                cxx = 1.0 / cxx;
                                let mut ix = 2 + ncyc;
                                while ix <= nx {
                                    scr[6 + ix] = cxx * scr[6 + ix];
                                    ix += ncyc;
                                }
                            }
                        }
                    }

                    xss[nexd] = (lep + 10 * nd) as f64;
                    xss[nexd + 1] = n as f64;
                    nexd += 1;
                    xss[nexd + 1 + 2 * n] = 0.0;
                    let mut nexcd = nexd + 4 * n + 1;

                    //--loop over secondary energies
                    let mut sum = 0.0f64;
                    for ki in 1..=n {
                        let mut ep = scr[7 + ncyc * (ki - 1)];
                        let e = ee * emev;
                        let mth = c.mth;
                        if ep > e - e / 1000.0 && ki < n && mth != 5 && q < zero {
                            so(
                                c,
                                &format!(
                                    "\n ---warning from acelf6---      mf6 ep.gt.e with negative q\n      mt={} e={} ep={}\n      patching...",
                                    ffmt::i(mt, 3),
                                    e1p(e / emev, 12, 4),
                                    e1p(ep / emev, 12, 4)
                                ),
                            );
                            ep = e - ((n - ki) * 1000) as f64;
                            scr[7 + ncyc * (ki - 1)] = ep;
                        } else if ep > e && ki == n && mth != 5 && q < zero {
                            so(
                                c,
                                &format!(
                                    "\n ---warning from acelf6---      mf6 ep.gt.e with negative q\n      mt={} e={} ep={}\n      patching...",
                                    ffmt::i(mt, 3),
                                    e1p(e / emev, 12, 4),
                                    e1p(ep / emev, 12, 4)
                                ),
                            );
                            ep = e - ((n - ki) * 1000) as f64;
                            scr[7 + ncyc * (ki - 1)] = ep;
                        } else if ep > e && mth == 5 {
                            so(
                                c,
                                &format!(
                                    "\n ---warning from acelf6---      mf6/mt5 ep.gt.e\n      mt={} e={} ep={}\n      leaving it as is...",
                                    ffmt::i(mt, 3),
                                    e1p(e / emev, 12, 4),
                                    e1p(ep / emev, 12, 4)
                                ),
                            );
                        }
                        xss[ki + nexd] = sigfig(scr[7 + ncyc * (ki - 1)] / emev, 7, 0);
                        if ki <= nd {
                            xss[ki + n + nexd] = scr[8 + ncyc * (ki - 1)];
                        }
                        if ki > nd {
                            xss[ki + n + nexd] = sigfig(scr[8 + ncyc * (ki - 1)] * emev, 7, 0);
                        }
                        test = xss[ki + n + nexd];
                        if test > 0.0 && test < small {
                            xss[ki + n + nexd] = small;
                        }
                        let bzro = xss[nexd + ki + n] / emev;
                        if ki <= nd {
                            xss[ki + 2 * n + nexd] = xss[ki + 2 * n - 1 + nexd] + scr[8 + ncyc * (ki - 1)];
                        }
                        if nd > 0 && ki == nd + 1 {
                            xss[ki + 2 * n + nexd] = xss[ki + 2 * n - 1 + nexd];
                        }
                        if ki > nd + 1 && lep == 1 {
                            xss[ki + 2 * n + nexd] = xss[ki + 2 * n - 1 + nexd]
                                + scr[8 + ncyc * (ki - 2)] * (scr[7 + ncyc * (ki - 1)] - scr[7 + ncyc * (ki - 2)]);
                        }
                        if ki > nd + 1 && lep == 2 {
                            xss[ki + 2 * n + nexd] = xss[ki + 2 * n - 1 + nexd]
                                + ((scr[8 + ncyc * (ki - 2)] + scr[8 + ncyc * (ki - 1)]) / 2.0)
                                    * (scr[7 + ncyc * (ki - 1)] - scr[7 + ncyc * (ki - 2)]);
                        }
                        ep = xss[ki + nexd];

                        //--process according to lang

                        //--distribution given in kalbach format
                        if lang == 2 {
                            xss[ki + 3 * n + nexd] = scr[9 + ncyc * (ki - 1)];
                            let aa = if na == 2 { scr[10 + ncyc * (ki - 1)] } else { bachaa(c, 1, 1, iza, ee, ep) };
                            xss[ki + 4 * n + nexd] = sigfig(aa, 7, 0);

                        //--convert legendre distribution to kalbach form
                        } else if lang == 1 && newfor != 1 {
                            let mut iso = 1;
                            for ik3 in 1..=na {
                                if scr[8 + ik3 + ncyc * (ki - 1)] != zero {
                                    iso = 0;
                                }
                            }
                            if bzro == 0.0 {
                                iso = 1;
                            }

                            //--isotropic case
                            if iso != 0 {
                                xss[ki + 3 * n + nexd] = 0.0;
                                xss[ki + 4 * n + nexd] = elow;

                            //--nonisotropic case
                            } else {
                                let mut sfe = 1.0f64;
                                sfe /= 2.0;
                                let mut sfo = 0.0f64;
                                for ii1 in 1..=na {
                                    let bbi = (2 * ii1 + 1) as f64 * scr[8 + ii1 + ncyc * (ki - 1)] / (2.0 * bzro);
                                    if ii1 == 2 * (ii1 / 2) {
                                        sfe += bbi;
                                    } else {
                                        sfo += 2.0 * bbi;
                                    }
                                }
                                let fbarcm = sfe;
                                let mut delfcm = sfo;
                                // don't accept unreasonable distributions
                                if delfcm < zero {
                                    let strng = format!(
                                        " for mt={}  e={}  eprime={}",
                                        ffmt::i(c.mth, 3),
                                        e1p(ee, 12, 4),
                                        e1p(ep, 12, 4)
                                    );
                                    c.mess("acelf6", "converted cm distribution unreasonable", &strng);
                                    delfcm = 0.0;
                                }
                                let (mut akal, mut rkal) = (0.0f64, 0.0f64);
                                fndar1(c, &mut akal, &mut rkal, fbarcm, delfcm, ee, ep);
                                xss[ki + 3 * n + nexd] = rkal;
                                xss[ki + 4 * n + nexd] = akal;
                            }

                        //--convert tabulated distribution to kalbach form
                        } else if lang > 2 && newfor == 0 {
                            let emu1 = scr[9 + ncyc * (ki - 1)];
                            let emu2 = scr[7 + na + ncyc * (ki - 1)];
                            let fbl = scr[10 + ncyc * (ki - 1)];
                            let ffl = scr[8 + na + ncyc * (ki - 1)];
                            test = 1.0;
                            test /= 1000.0;
                            if (emu1 + 1.0).abs() >= test || (emu2 - 1.0).abs() >= test {
                                let fbcm = fbl;
                                let ffcm = ffl;
                                let (mut akak, mut rkal) = (0.0f64, 0.0f64);
                                fndar2(c, &mut akak, &mut rkal, fbcm, ffcm, emu1, emu2, ee, ep);
                                c.mess("acelf6", "tabulated angular distribution", "does not extend over entire cosine range.");
                            } else {
                                let fbarcm = (ffl + fbl) / 2.0;
                                let mut delfcm = ffl - fbl;
                                if delfcm < zero {
                                    let strng = format!(
                                        " for mt={}  e={}  eprime={}",
                                        ffmt::i(c.mth, 3),
                                        e1p(ee, 12, 4),
                                        e1p(ep, 12, 4)
                                    );
                                    c.mess("acelf6", "converted cm distribution unreasonable", &strng);
                                    delfcm = 0.0;
                                }
                                let (mut akal, mut rkal) = (0.0f64, 0.0f64);
                                fndar1(c, &mut akal, &mut rkal, fbarcm, delfcm, ee, ep);
                                xss[ki + 3 * n + nexd] = sigfig(rkal, 7, 0);
                                xss[ki + 4 * n + nexd] = sigfig(akal, 7, 0);
                            }

                        //--convert legendre distribution to law 61
                        } else if lang == 1 && newfor == 1 {
                            scr[jscr] = 0.0;
                            scr[jscr + 1] = ep;
                            scr[jscr + 2] = 0.0;
                            scr[jscr + 3] = 0.0;
                            scr[jscr + 4] = na as f64;
                            scr[jscr + 5] = 0.0;
                            for ia in 1..=na {
                                let ll = 8 + ncyc * (ki - 1);
                                scr[jscr + 5 + ia] = 0.0;
                                if scr[ll] != zero {
                                    scr[jscr + 5 + ia] = scr[ll + ia] / scr[ll];
                                }
                            }
                            ptleg2(c, &mut scr.at(jscr));
                            xss[ki + 3 * n + nexd] = (nexcd - dlw + 1) as f64;
                            let intmu = 2;
                            xss[nexcd] = intmu as f64;
                            let nmu = nint(scr[jscr + 5]);
                            xss[nexcd + 1] = nmu as f64;
                            for imu in 1..=nmu {
                                xss[nexcd + 1 + imu] = sigfig(scr[jscr + 6 + 2 * imu], 7, 0);
                                xss[nexcd + 1 + nmu + imu] = sigfig(scr[jscr + 7 + 2 * imu], 7, 0);
                                if imu == 1 {
                                    xss[nexcd + 1 + 2 * nmu + imu] = 0.0;
                                } else if imu == nmu {
                                    xss[nexcd + 1 + 2 * nmu + imu] = 1.0;
                                } else {
                                    let del = scr[jscr + 6 + 2 * imu] - scr[jscr + 4 + 2 * imu];
                                    let av = (scr[jscr + 7 + 2 * imu] + scr[jscr + 5 + 2 * imu]) / 2.0;
                                    xss[nexcd + 1 + 2 * nmu + imu] = xss[nexcd + 1 + 2 * nmu + imu - 1] + del * av;
                                    xss[nexcd + 1 + 2 * nmu + imu] = sigfig(xss[nexcd + 1 + 2 * nmu + imu], 7, 0);
                                }
                            }
                            nexcd = nexcd + 2 + 3 * nmu;

                        //--convert tabulated distribution to law 61
                        } else if lang > 2 && newfor == 1 {
                            xss[ki + 3 * n + nexd] = (nexcd - dlw + 1) as f64;
                            let ll = 7 + ncyc * (ki - 1);
                            let intmu = lang - 10;
                            xss[nexcd] = intmu as f64;
                            let nmu = na / 2;
                            xss[nexcd + 1] = nmu as f64;
                            for imu in 1..=nmu {
                                xss[nexcd + 1 + imu] = scr[ll + 2 * imu];
                                xss[nexcd + 1 + nmu + imu] = scr[ll + 2 * imu + 1];
                                if imu == 1 {
                                    sum = 0.0;
                                    xss[nexcd + 1 + 2 * nmu + imu] = 0.0;
                                } else {
                                    let del = scr[ll + 2 * imu] - scr[ll + 2 * imu - 2];
                                    if intmu == 1 {
                                        sum += del * scr[ll + 1 + 2 * imu - 2];
                                        xss[nexcd + 1 + 2 * nmu + imu] = sum;
                                    } else {
                                        let av = (scr[ll + 1 + 2 * imu] + scr[ll + 1 + 2 * imu - 2]) / 2.0;
                                        sum += del * av;
                                        xss[nexcd + 1 + 2 * nmu + imu] = sum;
                                    }
                                }
                            }
                            for imu in 1..=nmu {
                                xss[nexcd + 1 + imu] = sigfig(xss[nexcd + 1 + imu] / sum, 7, 0);
                                xss[nexcd + 1 + nmu + imu] = sigfig(xss[nexcd + 1 + nmu + imu] / sum, 7, 0);
                                xss[nexcd + 1 + 2 * nmu + imu] = sigfig(xss[nexcd + 1 + 2 * nmu + imu] / sum, 7, 0);
                            }
                            nexcd = nexcd + 2 + 3 * nmu;
                        }
                    }
                    let renorm = if xss[3 * n + nexd] != zero { 1.0 / xss[3 * n + nexd] } else { 1.0 };
                    for ki in 1..=n {
                        xss[ki + n + nexd] = sigfig(xss[ki + n + nexd] * renorm, 7, 0);
                        xss[ki + 2 * n + nexd] = sigfig(xss[ki + 2 * n + nexd] * renorm, 9, 0);
                    }
                    nexd = nexd + 5 * n + 1;
                    if nint(xss[last + 1]) == 61 {
                        nexd = nexcd;
                    }

                //--law 7, angle-energy format
                } else {
                    jscr = 1;
                    c.tab1io(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
                    let intmu = c.l1h;
                    let nmu = c.l2h;
                    let ee = c.c2h / emev;
                    xss[*next + j] = sigfig(ee, 7, 0);
                    xss[nextn + j] = (nexd - dlw + 1) as f64;
                    xss[nexd] = intmu as f64;
                    xss[nexd + 1] = nmu as f64;
                    nexd += 2;
                    let mus = nexd;
                    nexd += 2 * nmu;
                    while nb != 0 {
                        c.moreio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
                    }
                    for imu in 1..=nmu {
                        jscr = 1;
                        c.tab1io(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
                        let npep = c.n2h;
                        let intep = nint(scr[jscr + 7]);
                        jscr += nw;
                        while nb != 0 {
                            c.moreio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
                            jscr += nw;
                        }
                        xss[mus + imu - 1] = c.c2h;
                        xss[mus + nmu + imu - 1] = (nexd - dlw + 1) as f64;
                        xss[nexd] = intep as f64;
                        xss[nexd + 1] = npep as f64;
                        nexd += 1;
                        xss[nexd + 1 + 2 * npep] = 0.0;
                        for ki in 1..=npep {
                            xss[nexd + ki] = sigfig(scr[9 + 2 * (ki - 1)] / emev, 7, 0);
                            xss[nexd + npep + ki] = sigfig(scr[10 + 2 * (ki - 1)] * emev, 7, 0);
                            if ki != 1 {
                                if intep == 1 {
                                    xss[nexd + 2 * npep + ki] = xss[nexd + 2 * npep + ki - 1]
                                        + scr[10 + 2 * (ki - 2)] * (scr[9 + 2 * (ki - 1)] - scr[9 + 2 * (ki - 2)]);
                                }
                                if intep == 2 {
                                    xss[nexd + 2 * npep + ki] = xss[nexd + 2 * npep + ki - 1]
                                        + (scr[10 + 2 * (ki - 2)] + scr[10 + 2 * (ki - 1)])
                                            * (scr[9 + 2 * (ki - 1)] - scr[9 + 2 * (ki - 2)])
                                            / 2.0;
                                }
                            }
                        }
                        let renorm = 1.0 / xss[nexd + 3 * npep];
                        for ki in 1..=npep {
                            xss[nexd + npep + ki] = sigfig(renorm * xss[nexd + npep + ki], 7, 0);
                            xss[nexd + 2 * npep + ki] = sigfig(renorm * xss[nexd + 2 * npep + ki], 9, 0);
                        }
                        nexd = nexd + 3 * npep + 1;
                    }
                }
            }
            *next = nexd;
        }
    }
    // 130
    c.tosend(nin, 0, 0, &mut scr.at(1));
}

/// `fmn`: the Madland-Nix fission spectrum.
fn fmn(c: &mut Ctx, e2: f64, efl: f64, efh: f64, tm: f64) -> f64 {
    let thrhaf = 1.5e0f64;
    let mut u1 = powc(sqrt(e2) - sqrt(efl), 2) / tm;
    let mut u2 = powc(sqrt(e2) + sqrt(efl), 2) / tm;
    let g1 = (pow(u2, thrhaf) * e1(c, u2) - pow(u1, thrhaf) * e1(c, u1) + gami(c, thrhaf, u2) - gami(c, thrhaf, u1))
        / (3.0 * sqrt(efl * tm));
    u1 = powc(sqrt(e2) - sqrt(efh), 2) / tm;
    u2 = powc(sqrt(e2) + sqrt(efh), 2) / tm;
    let g2 = (pow(u2, thrhaf) * e1(c, u2) - pow(u1, thrhaf) * e1(c, u1) + gami(c, thrhaf, u2) - gami(c, thrhaf, u1))
        / (3.0 * sqrt(efh * tm));
    (g1 + g2) / 2.0
}

/// `skip6a`: skip the next subsection of the special File 6 of ACER
/// (law=7 has a TAB1 for each incident energy).
fn skip6a(c: &mut Ctx, nin: i32, a: &mut F, law: i32) {
    let (mut nb, mut nw) = (0i32, 0i32);
    if law == 6 {
        c.contio(nin, 0, 0, a, &mut nb, &mut nw);
    } else if law == 1 || law == 2 || law == 5 {
        c.tab2io(nin, 0, 0, a, &mut nb, &mut nw);
        let ne = c.n2h;
        for _ in 1..=ne {
            c.listio(nin, 0, 0, a, &mut nb, &mut nw);
            while nb != 0 {
                c.moreio(nin, 0, 0, a, &mut nb, &mut nw);
            }
        }
    } else if law == 7 {
        c.tab2io(nin, 0, 0, a, &mut nb, &mut nw);
        let ne = c.n2h;
        for _ in 1..=ne {
            c.tab1io(nin, 0, 0, a, &mut nb, &mut nw);
            let nmu = nint(a[4]);
            for _ in 1..=nmu {
                c.tab1io(nin, 0, 0, a, &mut nb, &mut nw);
                while nb != 0 {
                    c.moreio(nin, 0, 0, a, &mut nb, &mut nw);
                }
            }
        }
    }
}

/// `ptlegc`: for charged particle Legendre coefficient representations,
/// reconstruct the angular distribution adaptively.
fn ptlegc(c: &mut Ctx, cc: &mut F, awp: f64, izai: i32, awt: f64, iza: i32, spi: f64) {
    const IMAX: usize = 20;
    const MAXANG: i32 = 4000;
    let tol1 = 0.001e0f64;
    let tol2 = 0.01e0f64;
    let one = 1.0f64;
    let half = 0.5f64;
    let hund = 0.01f64;
    let umin = 0.96e0f64;
    let zero = 0.0f64;
    let mut x = [0.0f64; IMAX + 2];
    let mut y = [0.0f64; IMAX + 2];
    let mut aco = vec![0.0f64; MAXANG as usize + 2];
    let mut cprob = vec![0.0f64; MAXANG as usize + 2];

    // initialise
    let mut test = 0.0f64;

    //--adaptive reconstruction of angular distribution
    let mut ii = 0i32;
    // prime the adaptive stack
    let mut i = 2usize;
    x[2] = -1.0;
    if iza == izai {
        x[2] = -umin;
    }
    y[2] = coul(x[2], cc, awp, izai, awt, iza, spi);
    x[1] = umin;
    y[1] = coul(x[1], cc, awp, izai, awt, iza, spi);
    let (mut xm, mut yt) = (0.0f64, 0.0f64);
    // carry out the adaptive reconstruction
    while i > 0 {
        let mut dy = 0.0f64;
        if i > 1 && i < IMAX {
            let dm = x[i - 1] - x[i];
            xm = half * (x[i - 1] + x[i]);
            xm = sigfig(xm, 3, 0);
            if xm > x[i] && xm < x[i - 1] {
                let ym = half * (y[i - 1] + y[i]);
                yt = coul(xm, cc, awp, izai, awt, iza, spi);
                test = tol1 * yt.abs();
                dy = (yt - ym).abs();
                if dm > hund {
                    dy = 2.0 * test;
                }
                if ym != zero && yt / ym > one * 5.0 {
                    dy = 2.0 * test;
                }
                if ym != zero && yt / ym < one / 5.0 {
                    dy = 2.0 * test;
                }
            }
        }
        if dy > test {
            // not converged.
            // add midpoint to stack and continue.
            i += 1;
            x[i] = x[i - 1];
            y[i] = y[i - 1];
            x[i - 1] = xm;
            y[i - 1] = yt;
        } else {
            // converged.
            // use top point in stack.
            ii += 1;
            if ii > MAXANG {
                c.error("ptlegc", "too many coulomb angles, increase maxang", " ");
            }
            aco[ii as usize] = x[i];
            cprob[ii as usize] = y[i];
            i -= 1;
        }
    }
    let nn = ii - 1;

    //--now thin the distribution to a coarser tolerance
    let mut i = 1i32;
    ii = 1;
    let mut idone = 0;
    let mut dco = 0.0f64;
    let mut jj = 0i32;
    let mut check = 0.0f64;
    let a = |v: &Vec<f64>, k: i32| v[k as usize];
    while i < nn - 1 && idone == 0 {
        let mut j = i + 1;
        check = 0.0;
        while j < nn + 1 && check <= 0.0 && dco <= one / 2.0 {
            j += 1;
            jj = j - 1;
            dco = a(&aco, j) - a(&aco, i);
            if dco <= one / 2.0 {
                let mut k = i;
                while k < j - 1 && check <= 0.0 {
                    k += 1;
                    let f = (a(&aco, j) - a(&aco, k)) / dco;
                    test = f * a(&cprob, i) + (1.0 - f) * a(&cprob, j);
                    let diff = tol2 * a(&cprob, k).abs();
                    check = (test - a(&cprob, k)).abs() - diff;
                }
            }
        }
        if dco > one / 2.0 || check > zero {
            i = jj;
            ii += 1;
            aco[ii as usize] = aco[i as usize];
            cprob[ii as usize] = cprob[i as usize];
            dco = 0.0;
        } else {
            idone = 1;
        }
    }
    let i = nn + 1;
    ii += 1;
    aco[ii as usize] = aco[i as usize];
    cprob[ii as usize] = cprob[i as usize];

    //--load the new distribution back into the input array
    cc[5] = (2 * ii) as f64;
    cc[6] = ii as f64;
    for i in 1..=ii {
        cc[5 + 2 * i] = aco[i as usize];
        cc[6 + 2 * i] = cprob[i as usize];
    }
}

/// Complex product (gfortran `-fcx-fortran-rules`).
fn cmul(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}

/// `exp` of (0, b), as glibc `cexp`.
fn cexp_i(b: f64) -> (f64, f64) {
    let e = exp(0.0);
    (cos(b) * e, sin(b) * e)
}

/// `coul`: the charged-particle elastic scattering cross section and the
/// normal Coulomb cross section from the LTP=1 or LTP=2 representations
/// of File 6.
fn coul(x: f64, cc: &F, awp: f64, izap: i32, awt: f64, izat: i32, spi: f64) -> f64 {
    let fm = 1.0e-12f64;
    let mut p = [0.0f64; 65 + 2];

    //--initialize constants
    let e = cc[2];
    let ltp = nint(cc[3]);
    let lidp = nint(cc[4]);
    let ai = awp * AMASSN;
    let at = awt * AMASSN;
    let zt = int((izat / 1000) as f64) as f64;
    let zi = int((izap / 1000) as f64) as f64;
    let i2s = nint(2.0 * spi);
    let cc1 = 2.0 * AMU * EV * powc(fm, 2) / powc(HBAR, 2);
    let ee = (EV / 10000000.0) * (CLIGHT / 10.0);
    let cc2 = powc(ee, 4) * AMU / (2.0 * powc(HBAR, 2) * EV);
    let eta = zt * zi * sqrt(cc2 * ai / e);
    let wn = at * sqrt(cc1 * ai * e) / (ai + at);
    let mut sigc = 0.0f64;
    if lidp == 0 {
        sigc = (powc(eta, 2) / powc(wn, 2)) / powc(1.0 - x, 2);
    }
    if lidp == 1 {
        sigc = ((2.0 * powc(eta, 2) / powc(wn, 2)) / (1.0 - powc(x, 2)))
            * ((1.0 + powc(x, 2)) / (1.0 - powc(x, 2))
                + (ipow(-1, i2s) as f64) * cos(eta * log((1.0 + x) / (1.0 - x))) / (2.0 * spi + 1.0));
    }
    let nt = nint(cc[6]);
    let np = 2 * nt;
    legndr(x, &mut p[..], np);
    // p(k) of the Fortran is p[k-1]
    let pf = |k: i32| p[(k - 1) as usize];
    let half = |z: (f64, f64)| (z.0 / 2.0, z.1 / 2.0);
    let rc = |r: f64, z: (f64, f64)| (r * z.0, r * z.1);
    let cadd = |a: (f64, f64), b: (f64, f64)| (a.0 + b.0, a.1 + b.1);

    //--ltp=1: nuclear amplitude expansion
    if ltp == 1 {
        if lidp != 1 {
            let mut sigr = cc[7] / 2.0;
            for ip in 1..=np {
                sigr = sigr + (2 * ip + 1) as f64 * pf(ip + 1) * cc[ip + 7] / 2.0;
            }
            let mut cs1 = half((cc[8 + np], cc[9 + np]));
            for it in 1..=nt {
                cs1 = cadd(cs1, half(rc((2 * it + 1) as f64 * pf(it + 1), (cc[8 + np + 2 * it], cc[9 + np + 2 * it]))));
            }
            let carg1 = eta * log((1.0 - x) / 2.0);
            let sigi = (-2.0 * eta / (1.0 - x)) * cmul(cs1, cexp_i(carg1)).0;
            sigc + sigr + sigi
        } else {
            let mut sigr = cc[7] / 2.0;
            for it in 1..=nt {
                sigr = sigr + (4 * it + 1) as f64 * pf(2 * it + 1) * cc[it + 7] / 2.0;
            }
            let mut cs1 = half((cc[8 + nt], cc[9 + nt]));
            let mut cs2 = cs1;
            let mut sgn = -1.0f64;
            for it in 1..=nt {
                let z = (cc[8 + nt + 2 * it], cc[9 + nt + 2 * it]);
                cs1 = cadd(cs1, half(rc((2 * it + 1) as f64 * pf(it + 1), z)));
                cs2 = cadd(cs2, half(rc(sgn * (2 * it + 1) as f64 * pf(it + 1), z)));
                sgn = -sgn;
            }
            let carg1 = eta * log((1.0 - x) / 2.0);
            let carg2 = eta * log((1.0 + x) / 2.0);
            let t1 = cmul(rc(1.0 + x, cs1), cexp_i(carg1));
            let t2 = cmul(rc(1.0 - x, cs2), cexp_i(carg2));
            let sigi = (-2.0 * eta / (1.0 - x * x)) * (t1.0 + t2.0);
            sigc + sigr + sigi
        }

    //--ltp=2: residual cross section expansion
    } else if lidp != 1 {
        let mut sigr = cc[7] / 2.0;
        for ip in 1..=np {
            sigr = sigr + (2 * ip + 1) as f64 * pf(ip + 1) * cc[ip + 7] / 2.0;
        }
        sigc + sigr
    } else {
        let mut sigr = cc[7] / 2.0;
        for it in 1..=nt {
            sigr = sigr + (4 * it + 1) as f64 * pf(2 * it + 1) * cc[it + 7] / 2.0;
        }
        sigc + sigr
    }
}

/// `fndar1`: the Kalbach parameters from the average and the difference
/// of the forward and backward cm amplitudes (A. J. Sierk, LANL, 1990).
pub(super) fn fndar1(c: &mut Ctx, akal: &mut f64, rkal: &mut f64, fbarc: f64, delfc: f64, ee: f64, ep: f64) {
    let test = 1.0e-10f64;
    let small = 1.0e-5f64;
    let zero = 0.0f64;
    let one = 1.0f64;

    let mut iq1 = 0;
    let mut idone = 0;
    *akal = 2.0 * fbarc * (1.0 - 4.0 * powc(fbarc, 2) / 3.0);

    //--use newton's method to converge to a solution of fofa=0,
    //--where fofa=akal/tanh(akal)-2*fbarc
    while iq1 < 30 && idone == 0 {
        let fofa = *akal / tanh(*akal) - 2.0 * fbarc;
        if fofa.abs() < test {
            idone = 1;
        } else {
            let s2a = sinh(2.0 * *akal);
            let c2a = cosh(2.0 * *akal);
            let dela = (2.0 * fbarc * (c2a - 1.0) - *akal * s2a) / (s2a - 2.0 * *akal);
            *akal += dela;
            if *akal < zero {
                *akal = -*akal;
            }
            iq1 += 1;
        }
    }
    let strng = || format!(" e={}  eprime={}", e1p(ee, 12, 4), e1p(ep, 12, 4));
    if idone == 0 {
        c.mess("fndar1", "loop to find kalbach a not converged", &strng());
        *akal = small;
        *rkal = 0.0;
    } else if *akal < zero {
        c.mess("fndar1", "kalbach a is negative", &strng());
        *akal = small;
        *rkal = 0.0;
    } else {
        *rkal = 0.0;
        if *akal != zero {
            *rkal = delfc / *akal;
        }
        if *rkal < zero || *rkal > one {
            c.mess("fndar1", "kalbach r is unreasonable", &strng());
            if *rkal < zero {
                *rkal = 0.0;
            }
            if *rkal > one {
                *rkal = 1.0;
            }
        }
        if *akal < small {
            *akal = small;
        }
    }
}

/// `fndar2`: the Kalbach parameters from a tabulated distribution that
/// does not cover the whole cosine range. As in the Fortran, the loop
/// count is not incremented.
#[allow(clippy::too_many_arguments)]
pub(super) fn fndar2(
    c: &mut Ctx,
    akal: &mut f64,
    rkal: &mut f64,
    fbcm: f64,
    ffcm: f64,
    emu1: f64,
    emu2: f64,
    ee: f64,
    ep: f64,
) {
    let test = 1.0e-10f64;
    let small = 1.0e-5f64;
    let zero = 0.0f64;
    let one = 1.0f64;

    let iq1 = 0;
    let mut idone = 0;
    let fb = fbcm + ffcm;
    let dmu = emu2 - emu1;
    *akal = fb * (1.0 - powc(fb, 2) / 3.0);
    let (mut cam, mut cap, mut sa, mut s2a) = (0.0f64, 0.0f64, 0.0f64, 0.0f64);
    while iq1 < 30 && idone == 0 {
        cam = cosh(*akal * emu1);
        cap = cosh(*akal * emu2);
        let sam = sinh(*akal * emu1);
        let sap = sinh(*akal * emu2);
        sa = sinh(*akal);
        let ca = cosh(*akal);
        s2a = sinh(2.0 * *akal);
        let cad = cosh(*akal * dmu);
        let sad = sinh(*akal * dmu);
        let fofa = ffcm * sam - fbcm * sap + *akal * sad / (2.0 * sa);
        if fofa.abs() <= test {
            idone = 1;
        } else {
            let denom =
                sad * (sa - *akal * ca) + *akal * dmu * cad * sa + 2.0 * sa * sa * (ffcm * emu1 * cam - fbcm * emu2 * cap);
            let dela = (2.0 * (fbcm * sap - ffcm * sam) * sa - *akal * sad) * sa / denom;
            *akal += dela;
        }
    }
    let strng = || format!(" e={}  eprime={}", e1p(ee, 12, 4), e1p(ep, 12, 4));
    if idone == 0 {
        c.mess("fndar2", "loop to find kalbach a not converged", &strng());
        *akal = small;
        *rkal = 0.0;
    } else if *akal < zero {
        c.mess("fndar2", "kalbach a is negative", &strng());
        *akal = small;
        *rkal = 0.0;
    } else {
        *rkal = 0.0;
        if *akal != zero {
            *rkal = 2.0 * sa * (ffcm * cam - fbcm * cap) / (*akal * s2a);
        }
        if *rkal < zero || *rkal > one {
            c.mess("fndar2", "kalbach r is unreasonable", &strng());
            if *rkal < zero {
                *rkal = 0.0;
            }
            if *rkal > one {
                *rkal = 1.0;
            }
        }
        if *akal < small {
            *akal = small;
        }
    }
}

/// `acelpp`: store the detailed photon production data starting at
/// location `next`.
fn acelpp(c: &mut Ctx, fc: &mut Fc, fe: &Fe, xss: &mut RV, next: &mut i32, matd: i32, nin: i32) {
    let nwscr = 1_000_000i32;
    let ndise = 5000i32;
    let emev = EMEV;
    let rmin = 1.0e-30f64;
    let eps = 4.0e-6f64;
    let zero = 0.0f64;
    let (mut nb, mut nw) = (0i32, 0i32);
    let ngmt = fe.ngmt;
    let ntrp = fc.ntrp;
    let nes = fc.nes;
    let esz = fc.esz;

    //--initialize
    fc.mtrp = *next;
    let mtrp = fc.mtrp;
    let nesp = nes;
    fc.lsigp = mtrp + ntrp;
    fc.sigp = fc.lsigp + ntrp;
    let (lsigp, sigp) = (fc.lsigp, fc.sigp);
    let mut nex = sigp;
    let mut j = 0i32;
    let nwords = 5 * ntrp;
    let mut phot = RV::new(nwords.max(1) as usize + 5);
    let mut scr = RV::new(nwscr as usize + SLACK);
    let mut dise = RV::new(ndise as usize + 2);
    let mut nexd = 0i32;
    let mut awr = 0.0f64;
    let (mut eg, mut en, mut ef, mut el): (f64, f64, f64, f64) = (0.0, 0.0, 0.0, 0.0);
    let (mut lp, mut m, mut n, mut jnt, mut law): (i32, i32, i32, i32, i32);
    let mut mtd: i32;
    let mut mfd: i32;

    //--loop over photon production reactions
    let mut kgmt = 0;
    while kgmt < ngmt {
        kgmt += 1;
        mfd = int(fe.gmt[kgmt] / 1000.0) as i32;
        mtd = nint(fe.gmt[kgmt] - (mfd * 1000) as f64);
        c.findf(matd, mfd, mtd, nin);
        c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        let nk = c.n1h;
        let mut mto = mtd * 10000;
        let mut ik = 0;
        let mut ifini = 0;
        while ifini == 0 {
            c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            let mut jscr = 1;
            let mut idone = 0;
            while idone == 0 {
                if nb == 0 {
                    idone = 1;
                }
                if mfd == 13 && (ik > 0 || nk == 1) {
                    idone = 1;
                }
                if idone == 0 {
                    if mfd != 13 {
                        jscr += nw;
                    }
                    if jscr > nwscr {
                        c.error("acelpp", "unit error.", " ");
                    }
                    c.moreio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
                }
            }
            if ik != 0 || nk == 1 {
                let lf = c.l2h;
                j += 1;
                xss[lsigp - 1 + j] = (nex - sigp + 1) as f64;
                xss[nex] = mfd as f64;
                nex += 1;
                if mfd == 12 {
                    xss[nex] = mtd as f64;
                    nex += 1;
                }
                eg = c.c1h;
                en = c.c2h;
                lp = c.l1h;
                m = c.n1h;
                n = c.n2h;
                if mfd == 16 {
                    xss[nex] = mtd as f64;
                    nex += 1;
                    eg = 0.0;
                    en = 0.0;
                    lp = 0;
                }
                jnt = nint(scr[6 + 2 * m]);

                //--file 12
                if mfd != 13 {
                    ef = scr[7 + 2 * m];
                    el = scr[5 + 2 * m + 2 * n];
                    xss[nex] = m as f64;
                    if m != 1 || jnt != 2 {
                        for i in 1..=m {
                            xss[nex + i] = scr[5 + 2 * i];
                            xss[i + nex + m] = scr[6 + 2 * i];
                        }
                        nex = nex + 2 * m + 1;
                    } else {
                        xss[nex] = 0.0;
                        nex += 1;
                    }
                    xss[nex] = n as f64;
                    let jscr = 5 + 2 * m;
                    for i in 1..=n {
                        xss[nex + i] = sigfig(scr[jscr + 2 * i] / emev, 7, 0);
                        xss[i + n + nex] = scr[2 * i + jscr + 1];
                    }
                    nex = nex + 2 * n + 1;
                    if nex - 1 > NXSS_I {
                        c.error("acelpp", "insufficient storage for photon production.", " ");
                    }

                //--file 13
                } else {
                    let e1 = scr[7 + 2 * m];
                    let mut teste = e1 / 100000000.0;
                    let mut idone = 0;
                    let mut ie = 0;
                    while ie < nes && idone == 0 {
                        ie += 1;
                        if (xss[ie + esz] - e1).abs() < teste {
                            idone = 1;
                        }
                    }
                    xss[nex] = ie as f64;
                    nex += 1;
                    let mut je = 0;
                    let mut jn = 0;
                    let mut jfirst = 0;
                    let mut jlast = 0;
                    let mut jscr = 6 + 2 * m;
                    let mut nlast = (nw - (6 + 2 * m)) / 2;
                    idone = 0;
                    let mut i = 0;
                    while i < n && idone == 0 {
                        i += 1;
                        if i > nlast && nb != 0 {
                            c.moreio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                            jscr = 1 - 2 * nlast - 1;
                            nlast += nw / 2;
                        }
                        teste = xss[esz + ie + je] / 100000000.0;
                        if (scr[jscr + 2 * i - 1] - xss[esz + ie + je]).abs() <= teste {
                            je += 1;
                            if scr[jscr + 2 * i] == zero && jlast == 0 && jn == 1 {
                                jn = 0;
                            }
                            if jn == 0 {
                                jfirst = ie + je - 1;
                            }
                            jn += 1;
                            if scr[jscr + 2 * i] != zero {
                                jlast = jn;
                            }
                            xss[jn + nex] = scr[jscr + 2 * i];
                            if ie + je > nesp {
                                idone = 1;
                            }
                        }
                    }
                    if jlast < jn {
                        jlast += 1;
                    }
                    n = jlast;
                    xss[nex - 1] = jfirst as f64;
                    if ie != jfirst {
                        ie = jfirst;
                    }
                    ef = xss[esz + ie];
                    el = xss[esz + ie + n - 1];
                    xss[nex] = n as f64;
                    nex = nex + n + 1;
                    if nex - 1 > NXSS_I {
                        c.error("acelpp", "insufficient storage for photon production", " ");
                    }
                }
                mto += 10;
                xss[mtrp - 1 + j] = mto as f64;
                if lf == 1 {
                    xss[mtrp - 1 + j] = (mto + 1) as f64;
                }
                if c.mfh == 16 {
                    xss[mtrp - 1 + j] = (mto + 2) as f64;
                }
                phot[5 * (j - 1) + 1] = eg;
                phot[5 * (j - 1) + 2] = en;
                phot[5 * (j - 1) + 3] = lp as f64;
                phot[5 * (j - 1) + 4] = ef;
                phot[5 * (j - 1) + 5] = el;
            }
            ik += 1;
            if nk == 1 {
                ifini = 1;
            }
            if ik > nk {
                ifini = 1;
            }
        }
    }
    if j != ntrp {
        c.error("acelpp", "no. of gamma energies not complete.", " ");
    }

    //--store the photon angular distributions
    fc.landp = nex;
    nex += ntrp;
    fc.andp = nex;
    let (landp, andp) = (fc.landp, fc.andp);
    let mut i = 0i32;
    let mut mtdold = -1i32;
    while i < ntrp {
        i += 1;
        let lff = nint(xss[i - 1 + mtrp]) % 10;
        if lff <= 1 {
            mtd = int(xss[i - 1 + mtrp] / 10000.0) as i32;
            if mtd != mtdold {
                mtdold = mtd;
            } else {
                c.error("acelpp", "mf14/mt infinite loop", "probable endf error");
            }
            c.findf(matd, 14, mtd, nin);
            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            let li = c.l1h;
            let nk = c.n1h;
            if li != 0 {
                // all gammas isotropic for this reaction
                for _ in 1..=nk {
                    xss[i + landp - 1] = 0.0;
                    i += 1;
                }
                i -= 1;
            } else {
                // some of the gammas are anisotropic
                let ni = c.n2h;
                let mut ik = 0;
                i -= 1;
                if ni != 0 {
                    for _ in 1..=ni {
                        ik += 1;
                        i += 1;
                        c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        eg = c.c1h;
                        for j in 1..=ntrp {
                            let mmm = nint(xss[mtrp + j - 1]) / 10000;
                            if mmm == mtd && (eg - phot[5 * (j - 1) + 1]).abs() <= eg / 10000000.0 {
                                xss[j + landp - 1] = 0.0;
                            }
                        }
                    }
                }
                while ik < nk {
                    ik += 1;
                    i += 1;
                    c.tab2io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    eg = c.c1h;
                    let ne = c.n2h;
                    for j in 1..=ntrp {
                        let mmm = nint(xss[mtrp + j - 1]) / 10000;
                        if mmm == mtd && (eg - phot[5 * (j - 1) + 1]).abs() <= eg / 10000000.0 {
                            xss[j + landp - 1] = (nex - andp + 1) as f64;
                        }
                    }
                    xss[nex] = ne as f64;
                    let mut lc = nex + 2 * ne;
                    for ie in 1..=ne {
                        c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        xss[nex + ie] = sigfig(c.c2h / emev, 7, 0);
                        if c.n2h != 2 {
                            xss[nex + ne + ie] = (lc - andp + 2) as f64;
                            for imu in 1..=33 {
                                xss[lc + imu] = scr[7 + 2 * imu];
                            }
                            lc += 33;
                        } else {
                            xss[nex + ne + ie] = 0.0;
                        }
                    }
                    nex = lc + 1;
                }
            }
        }
    }

    //--store photon energy distributions
    fc.ldlwp = nex;
    nex = fc.ldlwp + ntrp;
    fc.dlwp = nex;
    let (ldlwp, dlwp) = (fc.ldlwp, fc.dlwp);
    let mut tdise = RV::new(1);
    for i in 1..=ntrp {
        xss[i - 1 + ldlwp] = (nex - dlwp + 1) as f64;
        let lff = nint(xss[mtrp - 1 + i]) % 10;
        xss[mtrp - 1 + i] /= 10.0;

        //--discrete energies
        //--law=2
        if lff == 0 {
            eg = phot[5 * (i - 1) + 1];
            lp = nint(phot[5 * (i - 1) + 3]);
            ef = phot[5 * (i - 1) + 4];
            el = phot[5 * (i - 1) + 5];
            xss[nex + 1] = 2.0;
            xss[nex + 2] = (nex + 9 - dlwp + 1) as f64;
            xss[nex + 3] = 0.0;
            xss[nex + 4] = 2.0;
            xss[nex + 5] = sigfig(ef / emev, 7, 0);
            xss[nex + 6] = sigfig(el / emev, 7, 0);
            xss[nex + 7] = 1.0;
            xss[nex + 8] = 1.0;
            xss[nex + 9] = lp as f64;
            xss[nex + 10] = sigfig(eg / emev, 7, 0);
            nex += 11;

        //--data from file 15
        //--law=4
        } else if lff == 1 {
            mtd = int(xss[i - 1 + mtrp] / 1000.0) as i32;
            let mut mtdnc = int(xss[i - 1 + mtrp]) as i32 - mtd * 1000;
            xss[nex] = 0.0;
            xss[nex + 1] = 4.0;
            let nexl = nex + 2;
            c.findf(matd, 15, mtd, nin);
            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            let nc = c.n1h;
            if mtdnc > nc {
                mtdnc = 1;
            }
            for ic in 1..=nc {
                if ic != mtdnc {
                    // dummy read of the unmatched probability record
                    c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    while nb != 0 {
                        c.moreio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    }
                    c.tab2io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    let ne = c.n2h;
                    for _ in 1..=ne {
                        c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        while nb != 0 {
                            c.moreio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        }
                    }
                } else {
                    // read probability record
                    c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    let mut jscr = 1;
                    while nb != 0 {
                        jscr += nw;
                        c.moreio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
                    }
                    m = c.n1h;
                    n = c.n2h;
                    jnt = nint(scr[6 + 2 * m]);
                    if m != 1 || jnt != 2 {
                        xss[nex + 3] = m as f64;
                        for j in 1..=m {
                            xss[j + 3 + nex] = scr[5 + 2 * j];
                            xss[j + 3 + m + nex] = scr[6 + 2 * j];
                        }
                        nex = nex + 4 + 2 * m;
                    } else {
                        xss[nex + 3] = 0.0;
                        nex += 4;
                    }
                    xss[nex] = n as f64;
                    for j in 1..=n {
                        xss[j + nex] = sigfig(scr[5 + 2 * j + 2 * m] / emev, 7, 0);
                        xss[j + n + nex] = scr[6 + 2 * j + 2 * m];
                    }
                    nex = nex + 2 * n + 1;
                    xss[nexl] = (nex - dlwp + 1) as f64;
                    c.tab2io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    m = c.n1h;
                    jnt = nint(scr[6 + 2 * m]);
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
                    let ne = c.n2h;
                    xss[nex] = ne as f64;
                    nex += 1;
                    nexd = nex + 2 * ne;
                    for ie in 1..=ne {
                        c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        let mut jscr = 1;
                        while nb != 0 {
                            jscr += nw;
                            if jscr > nwscr {
                                c.error("acelpp", "insufficient storage for input photon data.", " ");
                            }
                            c.moreio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
                        }
                        xss[nex - 1 + ie] = sigfig(c.c2h / emev, 7, 0);
                        xss[nex - 1 + ne + ie] = (nexd - dlwp + 1) as f64;
                        m = c.n1h;
                        n = c.n2h;
                        jnt = nint(scr[6 + 2 * m]);
                        xss[nexd] = jnt as f64;
                        xss[nexd + 1] = n as f64;
                        nexd += 1;
                        xss[nexd + 1 + 2 * n] = 0.0;
                        for k in 1..=n {
                            xss[k + nexd] = sigfig(scr[7 + 2 * k] / emev, 7, 0);
                            xss[k + n + nexd] = sigfig(scr[8 + 2 * k] * emev, 7, 0);
                            if xss[k + n + nexd] < rmin {
                                xss[k + n + nexd] = 0.0;
                            }
                            if k > 1 && jnt == 1 {
                                xss[k + 2 * n + nexd] =
                                    xss[k + 2 * n - 1 + nexd] + scr[8 + 2 * (k - 1)] * (scr[7 + 2 * k] - scr[7 + 2 * (k - 1)]);
                            }
                            if k > 1 && jnt == 2 {
                                xss[k + 2 * n + nexd] = xss[k + 2 * n - 1 + nexd]
                                    + ((scr[8 + 2 * (k - 1)] + scr[8 + 2 * k]) / 2.0)
                                        * (scr[7 + 2 * k] - scr[7 + 2 * (k - 1)]);
                            }
                        }
                        // renormalize cdf to sum to 1, and pdf correspondingly
                        let renorm = 1.0 / xss[3 * n + nexd];
                        for k in 1..=n {
                            xss[k + n + nexd] = sigfig(xss[k + n + nexd] * renorm, 9, 0);
                            xss[k + 2 * n + nexd] = sigfig(xss[k + 2 * n + nexd] * renorm, 9, 0);
                        }
                        nexd = nexd + 3 * n + 1;
                    }
                    nex = nex + 2 * ne + 1;
                }
            }
            nex = nexd;
            if nex > NXSS_I {
                c.error("acelpp", "insufficient space for cross sections", " ");
            }

        //--data from file 16
        //--law=4
        } else {
            mtd = int(xss[mtrp - 1 + i] / 1000.0) as i32;
            xss[nex] = 0.0;
            xss[nex + 1] = 4.0;
            xss[nex + 2] = (nex - dlwp + 10) as f64;
            c.findf(matd, 16, mtd, nin);

            //--create a union list of all discrete photons for this mtd
            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            awr = c.c2h;
            c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            law = nint(scr[4]);
            while nb != 0 {
                c.moreio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            }
            c.tab2io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            let mut ne = c.n2h;
            let mut nd0 = 0i32;
            let endf81 = fe.nlib == 0 && fe.nver == 8 && fe.lrel == 1;
            //--loop over incident energies
            for ie in 1..=ne {
                c.listio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                let ei = scr[2];
                let nd = nint(scr[3]);
                let mut jscr = 1;
                while nb != 0 {
                    jscr += nw;
                    c.moreio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
                }
                if nd > 0 {
                    //--create an initial list of discrete photons.
                    if nd0 == 0 {
                        for ki in 1..=nd {
                            let mut ep = scr[5 + 2 * ki];
                            if ep == zero {
                                c.mess("acelpp", "1discrete photon energy must .ne. 0", "reset to 1.e-5 eV");
                                ep = 1.0e-5;
                            }
                            if law == 1 && ep < zero {
                                if endf81 {
                                    //-- convert to the (negated) binding energy value
                                    ep = ep + ei * awr / (awr + 1.0);
                                    c.mess(
                                        "acelpp",
                                        "Handling MF6 ENDF-8.1 discrete primary gamma ",
                                        "format by converting to JENDL format",
                                    );
                                } else {
                                    c.mess(
                                        "acelpp",
                                        "Handling MF6 discrete primary gammas by ",
                                        "assuming the JENDL-5.0 format.",
                                    );
                                }
                            }
                            if law == 2 {
                                ep = ep - awr * ei / (awr + 1.0);
                            }
                            dise[ki] = ep;
                            if ki > 1 && dise[ki - 1] == dise[ki] {
                                dise[ki] *= 1.0 + 2.0 * eps;
                            }
                        }
                        nd0 = nd;
                    } else {
                        //--compare discrete photon list at higher incident
                        //--neutron energies with a union list from lower
                        //--incident neutron energies.
                        'ki: for ki in 1..=nd {
                            let mut ep = scr[5 + 2 * ki];
                            if ep == zero {
                                c.mess("acelpp", "2discrete photon energy must .ne. 0", "reset to 1.e-5 eV");
                                ep = 1.0e-5;
                            }
                            if law == 1 && ep < zero && endf81 {
                                ep = ep + ei * awr / (awr + 1.0);
                            }
                            if law == 2 {
                                ep = ep - awr * ei / (awr + 1.0);
                            }
                            if ki > 1 && ep == scr[5 + 2 * (ki - 1)] {
                                ep *= 1.0 + 2.0 * eps;
                            }
                            for m in 1..=nd0 {
                                let r = (ep / dise[m] - 1.0).abs();
                                if r <= eps {
                                    continue 'ki;
                                }
                            }
                            //--found a new discrete energy.  insert it into
                            //--the existing dise array, making sure to
                            //--maintain a highest to lowest energy order.
                            if ep.abs() > dise[1].abs() {
                                let mut m = nd0;
                                while m >= 1 {
                                    dise[m + 1] = dise[m];
                                    m -= 1;
                                }
                                dise[1] = ep;
                                nd0 += 1;
                            } else if ep.abs() < dise[nd0].abs() {
                                dise[nd0 + 1] = ep;
                                nd0 += 1;
                            } else {
                                let mut found = false;
                                for m in 1..=nd0 - 1 {
                                    if ep.abs() < dise[m].abs() && ep.abs() > dise[m + 1].abs() {
                                        let mut j = nd0;
                                        while j >= m + 1 {
                                            dise[j + 1] = dise[j];
                                            j -= 1;
                                        }
                                        dise[m + 1] = ep;
                                        found = true;
                                        break;
                                    }
                                }
                                if !found {
                                    let strng = format!(
                                        "mtd={}  mt={}  ie={}{}  nd={}{}{} ed={}",
                                        ffmt::i(mtd, 3),
                                        ffmt::i(int(xss[mtrp - 1 + i]) as i32, 6),
                                        ffmt::i(ie, 4),
                                        ffmt::i(ne, 5),
                                        ffmt::i(nd, 4),
                                        ffmt::i(nd0, 4),
                                        ffmt::i(ki, 4),
                                        e1p(scr[5 + 2 * ki], 12, 5)
                                    );
                                    c.error("acelpp", "a discrete energy was not consistent.", &strng);
                                }
                                nd0 += 1;
                            }
                        }
                    }
                    if nd0 > ndise {
                        let strng = format!("nwords is{} but need {}", ffmt::i(nwords, 6), ffmt::i(nd0, 6));
                        c.error("acelpp", "too many discrete photons found", &strng);
                    }
                }
            }
            //--union list of discrete photons is complete.

            c.repoz(nin);
            c.findf(matd, 16, mtd, nin);
            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            let mut jscr = 1;
            c.tab1io(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
            while nb != 0 {
                jscr += nw;
                c.moreio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
            }
            m = c.n1h;
            n = c.n2h;
            xss[nex + 3] = 0.0;
            xss[nex + 4] = 2.0;
            xss[nex + 5] = sigfig(scr[7 + 2 * m] / emev, 7, 0);
            xss[nex + 6] = sigfig(scr[5 + 2 * m + 2 * n] / emev, 7, 0);
            xss[nex + 7] = 1.0;
            xss[nex + 8] = 1.0;
            nex += 9;
            c.tab2io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            let lep = c.l2h;
            m = c.n1h;
            jnt = nint(scr[6 + 2 * m]);
            if m != 1 || jnt != 2 {
                xss[nex] = m as f64;
                for j in 1..=m {
                    xss[nex + j] = scr[5 + 2 * j];
                    xss[nex + m + j] = scr[6 + 2 * j];
                }
                nex = nex + 2 * m + 1;
            } else {
                xss[nex] = 0.0;
                nex += 1;
            }
            ne = c.n2h;
            xss[nex] = ne as f64;
            nex += 1;
            nexd = nex + 2 * ne;
            //--loop over incident energies
            if nd0 > 0 {
                tdise = RV::new(2 * ndise as usize + 2);
            }
            for ie in 1..=ne {
                c.listio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                let ei = scr[2];
                let mut nd = nint(scr[3]);
                let na = nint(scr[4]);
                let ncyc = na + 2;
                let mut jscr = 1;
                while nb != 0 {
                    jscr += nw;
                    c.moreio(nin, 0, 0, &mut scr.at(jscr), &mut nb, &mut nw);
                }
                xss[nex - 1 + ie] = sigfig(c.c2h / emev, 7, 0);
                xss[nex - 1 + ne + ie] = (nexd - dlwp + 1) as f64;
                n = c.n2h;

                //--if discrete photons are present make sure all energies
                //--are non-zero, then save a copy of these energies and
                //--their probabilities.
                if nd != 0 {
                    for nn in 1..=nd {
                        if scr[5 + 2 * nn] == zero {
                            scr[5 + 2 * nn] = 1.0e-5;
                        }
                        tdise[2 * (nn - 1) + 1] = scr[5 + 2 * nn];
                        if nn > 1 && tdise[2 * (nn - 1) + 1] == tdise[2 * (nn - 2) + 1] {
                            tdise[2 * (nn - 1) + 1] *= 1.0 + 2.0 * eps;
                        }
                        tdise[2 * nn] = scr[6 + 2 * nn];
                    }
                }

                //--make sure all (nd0) discrete photons are included for
                //--all incident energies.
                if nd0 != 0 && nd == nd0 {
                    for nn in 1..=nd {
                        if law == 1 && scr[5 + 2 * nn] < zero {
                            if endf81 {
                                scr[5 + 2 * nn] = -scr[5 + 2 * nn];
                            } else {
                                scr[5 + 2 * nn] = -scr[5 + 2 * nn] + ei * awr / (awr + 1.0);
                            }
                        }
                    }
                } else if nd0 != 0 && nd != nd0 {
                    //--if nd=0 then must insert all discrete photons
                    //--with zero probability
                    if nd == 0 {
                        //--move continuous data, then insert discrete data
                        let mut ki = n * 2;
                        while ki >= 1 {
                            scr[6 + 2 * nd0 + ki] = scr[6 + ki];
                            ki -= 1;
                        }
                        for ki in 1..=nd0 {
                            let mut epu = dise[ki];
                            if law == 1 && epu < zero {
                                epu = -epu + ei * awr / (awr + 1.0);
                            }
                            if law == 2 {
                                epu = epu + ei * awr / (awr + 1.0);
                            }
                            scr[5 + 2 * ki] = epu;
                            scr[6 + 2 * ki] = 0.0;
                        }
                        //--update length of list record
                        n += nd0;

                    //--already have some, but not all discrete photons
                    //--tabulated.  compare current list versus union
                    //--and insert missing data
                    } else {
                        //--move continuous data, then insert discrete data
                        let mut ki = n * 2;
                        while ki >= nd * 2 + 1 {
                            scr[6 + 2 * nd0 + ki - 2 * nd] = scr[6 + ki];
                            ki -= 1;
                        }
                        let mut m = nd0;
                        while m >= 1 {
                            let mut ep = dise[m];
                            if law == 1 && ep < zero {
                                if endf81 {
                                    ep = -ep;
                                } else {
                                    ep = -ep + ei * awr / (awr + 1.0);
                                }
                            }
                            if law == 2 {
                                ep = ep + ei * awr / (awr + 1.0);
                            }
                            scr[5 + 2 * m] = ep;
                            scr[6 + 2 * m] = zero;
                            let mut nn = nd + 1;
                            while nn > 1 {
                                nn -= 1;
                                let r = (tdise[2 * (nn - 1) + 1].abs() / dise[m].abs()) - 1.0;
                                // a default real constant
                                if r.abs() < (0.001f32 as f64) * eps {
                                    scr[6 + 2 * m] = tdise[2 * nn];
                                    nn = -1;
                                } else if r > zero {
                                    nn = -1;
                                }
                            }
                            m -= 1;
                        }
                        //--update length of list record
                        n = n - nd + nd0;
                    }
                    //--update number of discrete photons
                    nd = nd0;
                }
                //--done with discrete photon corrections

                xss[nexd] = (lep + 10 * nd) as f64;
                xss[nexd + 1] = n as f64;
                nexd += 1;
                xss[nexd + 1 + 2 * n] = 0.0;
                for ki in 1..=n {
                    xss[ki + nexd] = sigfig(scr[7 + ncyc * (ki - 1)] / emev, 7, 0);
                    if ki <= nd {
                        xss[ki + n + nexd] = scr[8 + ncyc * (ki - 1)];
                    }
                    if ki > nd {
                        xss[ki + n + nexd] = scr[8 + ncyc * (ki - 1)] * emev;
                    }
                    if xss[ki + n + nexd] < rmin {
                        xss[ki + n + nexd] = 0.0;
                    }
                    if nd > 0 && ki == 1 {
                        xss[ki + 2 * n + nexd] = xss[ki + n + nexd];
                    } else if ki <= nd {
                        xss[ki + 2 * n + nexd] = xss[ki + 2 * n - 1 + nexd] + scr[8 + ncyc * (ki - 1)];
                    }
                    if nd > 0 && ki == nd + 1 {
                        xss[ki + 2 * n + nexd] = xss[ki + 2 * n - 1 + nexd];
                    }
                    if ki > nd + 1 && lep == 1 {
                        xss[ki + 2 * n + nexd] = xss[ki + 2 * n - 1 + nexd]
                            + scr[8 + ncyc * (ki - 2)] * (scr[7 + ncyc * (ki - 1)] - scr[7 + ncyc * (ki - 2)]);
                    }
                    if ki > nd + 1 && lep == 2 {
                        xss[ki + 2 * n + nexd] = xss[ki + 2 * n - 1 + nexd]
                            + ((scr[8 + ncyc * (ki - 2)] + scr[8 + ncyc * (ki - 1)]) / 2.0)
                                * (scr[7 + ncyc * (ki - 1)] - scr[7 + ncyc * (ki - 2)]);
                    }
                }
                let mut renorm = 1.0f64;
                if xss[3 * n + nexd] != 0.0 {
                    renorm = 1.0 / xss[3 * n + nexd];
                }
                for ki in 1..=n {
                    xss[ki + n + nexd] = sigfig(xss[ki + n + nexd] * renorm, 9, 0);
                    xss[ki + 2 * n + nexd] = sigfig(xss[ki + 2 * n + nexd] * renorm, 9, 0);
                }
                nexd = nexd + 3 * n + 1;
            }
            nex = nexd;
            if nex > NXSS_I {
                c.error("acelpp", "insufficient space for cross sections", " ");
            }
        }
    }
    let _ = (en, el, ef);
    fc.yp = nex;
    nex += 1;
    let mut nyp = 0;
    let mut mtl = 0;
    for i in 1..=ntrp {
        mtd = int(xss[i - 1 + mtrp] / 1000.0) as i32;
        let loct = nint(xss[i - 1 + lsigp] + sigp as f64 - 1.0);
        mfd = nint(xss[loct]);
        if mfd != 13 && mtd != mtl {
            mtl = mtd;
            nyp += 1;
            xss[nex] = mtd as f64;
            nex += 1;
        }
    }
    xss[fc.yp] = nyp as f64;
    *next = nex;
    if *next > NXSS_I {
        c.error("acelpp", "insufficient space for cross sections.", " ");
    }
}

/// The cumulative distribution and the mean cosine of an angular
/// distribution in `xss` at `next` (`n` cosines, then `n` pdf values,
/// then the `n` cdf values), then the normalization, as the repeated
/// block of `acelcp`. The cosines and pdf values must be set.
fn cp_cdf(xss: &mut RV, next: i32, n: i32, int: i32) -> f64 {
    let mut ubar = 0.0f64;
    for i in 1..=n {
        if i == 1 {
            xss[next + 1 + 2 * n + i] = 0.0;
            ubar = 0.0;
        }
        if i > 1 && int == 1 {
            let sum = xss[next + 1 + 2 * n + i - 1] + xss[next + 1 + n + i - 1] * (xss[next + 1 + i] - xss[next + 1 + i - 1]);
            xss[next + 1 + 2 * n + i] = sigfig(sum, 7, 0);
            ubar = ubar
                + xss[next + 1 + n + i - 1] * (xss[next + 1 + i] - xss[next + 1 + i - 1])
                + (xss[next + 1 + i] + xss[next + 1 + i - 1]) / 2.0;
        }
        if i > 1 && int == 2 {
            let sum = xss[next + 1 + 2 * n + i - 1]
                + (xss[next + 1 + n + i] + xss[next + 1 + n + i - 1]) * (xss[next + 1 + i] - xss[next + 1 + i - 1]) / 2.0;
            xss[next + 1 + 2 * n + i] = sigfig(sum, 7, 0);
            ubar = ubar
                + (xss[next + 1 + n + i] + xss[next + 1 + n + i - 1])
                    * (xss[next + 1 + i] - xss[next + 1 + i - 1])
                    * (xss[next + 1 + i] + xss[next + 1 + i - 1])
                    / 4.0;
        }
    }
    let renorm = 1.0 / xss[next + 1 + 3 * n];
    for i in 1..=n {
        xss[next + 1 + n + i] = sigfig(renorm * xss[next + 1 + n + i], 7, 0);
        xss[next + 1 + 2 * n + i] = sigfig(renorm * xss[next + 1 + 2 * n + i], 9, 0);
    }
    ubar
}

/// Set the 8-word head of a TAB1 record with `ne` points and linear
/// interpolation in `scr` at `l` (used for the heating tables).
fn cp_head(scr: &mut RV, l: i32, ne: i32) {
    scr[l] = 0.0;
    scr[l + 1] = 0.0;
    scr[l + 2] = 0.0;
    scr[l + 3] = 0.0;
    scr[l + 4] = 1.0;
    scr[l + 5] = ne as f64;
    scr[l + 6] = ne as f64;
    scr[l + 7] = 2.0;
}

/// The mass ratio for the charged-particle MT numbers of mf=4 data.
fn cp_awp(mt: i32) -> f64 {
    let awr1 = 0.99862e0f64;
    let awr2 = 1.99626e0f64;
    let awr3 = 2.98960e0f64;
    let awr4 = 2.98903e0f64;
    let awr5 = 3.96713e0f64;
    let mut awp = 1.0;
    if (600..=649).contains(&mt) {
        awp = awr1;
    }
    if (650..=699).contains(&mt) {
        awp = awr2;
    }
    if (700..=749).contains(&mt) {
        awp = awr3;
    }
    if (750..=799).contains(&mt) {
        awp = awr4;
    }
    if (800..=849).contains(&mt) {
        awp = awr5;
    }
    awp
}

/// `acelcp`: store particle production data.
#[allow(unused_variables, unused_mut)]
fn acelcp(c: &mut Ctx, fc: &mut Fc, fe: &Fe, xss: &mut RV, next: &mut i32, matd: i32, nin: i32) {
    let nwscr: i32 = 10_000_000;
    let small = 1.0e-30f64;
    let emev = 1.0e6f64;
    let etop = 1.0e10f64;
    let elow = 1.0e-5f64;
    let delt = 1.0e-10f64;
    let zero = 0.0f64;
    let one = 1.0f64;
    let ten = 10.0f64;
    let za = fe.za;
    let awr = fe.awr;
    let izai = fc.izai;
    let awi = fc.awi;
    let (esz, nes, mtr, lsig, sig, lqr, land, and) = (fc.esz, fc.nes, fc.mtr, fc.lsig, fc.sig, fc.lqr, fc.land, fc.and);

    //--allocate scratch storage
    let mut scr = RV::new(nwscr as usize);
    let (mut nb, mut nw) = (0i32, 0i32);

    // initialise
    let mut aprime = 0.0f64;
    let mut awp = 0.0f64;
    let mut chkl = 0.0f64;
    let mut suml = 0.0f64;
    let mut iaa = 0i32;
    let mut k = 0i32;
    let mut lld = 0i32;
    let mut lle = 0i32;
    let mut ne = 0i32;
    let mut pp1l = 0.0f64;
    let mut pp2l = 0.0f64;
    let mut q = 0.0f64;
    let mut ubar = 0.0f64;

    // the other Fortran locals (they keep their values from one use
    // to the next, as in the Fortran)
    let (mut n, mut mt, mut mf, mut mtt, mut ir, mut ik, mut nk) = (0i32, 0i32, 0i32, 0i32, 0i32, 0i32, 0i32);
    let (mut ll, mut lly, mut izap, mut law, mut lang, mut lep, mut na) = (0i32, 0i32, 0i32, 0i32, 0i32, 0i32, 0i32);
    let (mut lct, mut nrr, mut npp, mut idis, mut nrint, mut llht, mut int) = (0i32, 0i32, 0i32, 0i32, 0i32, 0i32, 0i32);
    let (mut naa, mut ltt, mut m, mut izarec, mut nl, mut iint, mut nn) = (0i32, 0i32, 0i32, 0i32, 0i32, 0i32, 0i32);
    let (mut nc, mut nmu, mut nx, mut intx, mut last, mut lawnow, mut lee) = (0i32, 0i32, 0i32, 0i32, 0i32, 0i32, 0i32);
    let (mut llh, mut nd, mut ncyc, mut ng, mut nexcd, mut llx, mut intmu) = (0i32, 0i32, 0i32, 0i32, 0i32, 0i32, 0i32);
    let (mut npsx, mut llad, mut mus, mut nra, mut npa, mut npep, mut intep) = (0i32, 0i32, 0i32, 0i32, 0i32, 0i32, 0i32);
    let (mut np, mut isocp, mut idone, mut iskip) = (0i32, 0i32, 0i32, 0i32);
    let (mut e, mut y, mut en, mut ss, mut tt, mut amass, mut renorm) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let (mut h, mut th, mut r1, mut r2, mut betasq, mut awprec, mut ee) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let (mut avadd, mut avlab, mut avll, mut test, mut rkal, mut ep, mut akal) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let (mut del, mut av, mut eavi, mut avl, mut avcm, mut sign, mut dele) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let (mut avav, mut tt1, mut tt2, mut apsx, mut xx, mut sum) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let (mut xl, mut pl, mut yn, mut pn, mut rn, mut ecm, mut ea, mut eim) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let (mut chek, mut dmu, mut e1l, mut e2l, mut chk, mut pp, mut disc) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let (mut v1, mut v2, mut e1, mut e2, mut pp1, mut pp2, mut de) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let (mut eav, mut ebar, mut ad, mut amuu, mut amulst, mut chklst) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);
    let (mut heat, mut g, mut epl, mut gl, mut gammsq, mut amun, mut eavlst) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64);

    let iza = nint(za);
    let emc2 = AMASSN * AMU * CLIGHT * CLIGHT / EV / emev;

    //--store particle production data
    fc.ptype = fc.end + 1;
    let ptype = fc.ptype;
    fc.ntype = 0;
    let list = [
        (fe.t201, 1, 1.0),
        (fe.t203, 1001, 9.0),
        (fe.t204, 1002, 31.0),
        (fe.t205, 1003, 32.0),
        (fe.t206, 2003, 33.0),
        (fe.t207, 2004, 34.0),
    ];
    for (t, iz, v) in list {
        if t < etop && izai != iz {
            fc.ntype += 1;
            xss[ptype + fc.ntype - 1] = v;
        }
    }

    //--exit if none are found
    if fc.ntype == 0 {
        fc.ptype = 0;
        fc.ntro = 0;
        fc.ploct = 0;
        return;
    }
    let ntype = fc.ntype;

    // the particle za for an ACE particle code
    let ip_of = |ipt: i32, ip: i32| -> i32 {
        match ipt {
            1 => 1,
            9 => 1001,
            31 => 1002,
            32 => 1003,
            33 => 2003,
            34 => 2004,
            _ => ip,
        }
    };

    //--count up productions
    let mut ip = 0i32;
    let mut thresh = 0.0f64;
    fc.ntro = ptype + ntype;
    fc.ploct = fc.ntro + ntype;
    let ntro = fc.ntro;
    let ploct = fc.ploct;
    for i in 1..=ntype {
        ip = ip_of(nint(xss[ptype + i - 1]), ip);
        let mut ntrh = 0;
        for j in 1..=fe.nprod {
            if fe.iprod[j] == ip && fe.kprod[j] > 0 {
                ntrh += 1;
            }
        }
        xss[ntro + i - 1] = ntrh as f64;
    }
    *next = ploct + 10 * ntype;

    //--loop over each of the ntype productions to build data
    for itype in 1..=ntype {
        let ipt = nint(xss[ptype + itype - 1]);
        let ntrh = nint(xss[ntro + itype - 1]);
        ip = ip_of(ipt, ip);

        //--determine the threshold
        //--and assign some locators
        if ip == 1 {
            thresh = fe.t201 / emev;
        }
        if ip == 1001 {
            thresh = fe.t203 / emev;
        }
        if ip == 1002 {
            thresh = fe.t204 / emev;
        }
        if ip == 1003 {
            thresh = fe.t205 / emev;
        }
        if ip == 2003 {
            thresh = fe.t206 / emev;
        }
        if ip == 2004 {
            thresh = fe.t207 / emev;
        }
        let ipp = ip;
        let mut it = 1;
        while xss[esz + it - 1] < thresh * (1.0 - delt) {
            it += 1;
        }
        let hpd = *next; // ixs values are being set
        xss[ploct + 10 * (itype - 1)] = hpd as f64;
        xss[hpd] = it as f64;
        xss[hpd + 1] = (nes - it + 1) as f64;
        let mtrh = hpd + 2 + 2 * (nes - it + 1);
        xss[ploct + 10 * (itype - 1) + 1] = mtrh as f64;
        let tyrh = mtrh + ntrh;
        xss[ploct + 10 * (itype - 1) + 2] = tyrh as f64;
        let lsigh = tyrh + ntrh;
        xss[ploct + 10 * (itype - 1) + 3] = lsigh as f64;
        let sigh = lsigh + ntrh;
        xss[ploct + 10 * (itype - 1) + 4] = sigh as f64;
        *next = sigh;
        for ie in it..=nes {
            // initialise xs and heating to 0.0
            xss[hpd + 2 + ie - it] = 0.0;
            xss[hpd + 2 + (nes - it + 1) + ie - it] = 0.0;
        }

        //--find each mt and subsection that contributes
        //--to this production
        let mut jp = 0;
        for j in 1..=fe.nprod {
            let ipn = fe.iprod[j];
            mt = fe.mprod[j];
            mf = fe.kprod[j];
            if ipn == ip && mf != 0 {
                jp += 1;
                xss[mtrh + jp - 1] = mt as f64;
                xss[lsigh + jp - 1] = (*next - sigh + 1) as f64;
                mtt = 0;
                ir = 0;
                while mtt != mt {
                    ir += 1;
                    mtt = nint(xss[mtr + ir - 1]);
                    k = nint(xss[lsig + ir - 1]) + sig - 1;
                    n = nint(xss[k + 1]);
                    iaa = nint(xss[k]);
                }
                if mt == 2 {
                    iaa = 1;
                }

                //--special branch for mf4, neutron elastic recoil,
                //--or neutron capture recoil
                if (mt == 102 && izai == 1) || mf == 4 {
                    xss[tyrh + jp - 1] = -1.0;
                    if mt == 102 {
                        xss[tyrh + jp - 1] = 1.0;
                    }
                    for ie in iaa..=nes {
                        if mt == 2 {
                            xss[hpd + 2 + ie - it] = sigfig(xss[esz + 3 * nes + ie - it], 7, 0);
                        } else {
                            tt = xss[hpd + 2 + ie - it] + xss[2 + k + ie - iaa];
                            xss[hpd + 2 + ie - it] = sigfig(tt, 7, 0);
                        }
                    }
                    let nx0 = *next;
                    xss[nx0] = 12.0;
                    xss[nx0 + 1] = mt as f64;
                    xss[nx0 + 2] = 0.0;
                    xss[nx0 + 3] = 2.0;
                    xss[nx0 + 4] = sigfig(xss[esz + it - 1], 7, 0);
                    xss[nx0 + 6] = 1.0;
                    xss[nx0 + 5] = sigfig(xss[esz + nes - 1], 7, 0);
                    xss[nx0 + 7] = 1.0;
                    *next += 8;

                //--normal branch for other reactions (mf=6)
                } else {
                    //--first check the subsection to see whether
                    //--the distribution is isotropic or not.
                    isocp = 1;
                    c.findf(matd, mf, mt, nin);
                    c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    nk = c.n1h;
                    ik = 0;
                    idone = 0;
                    while ik < nk && idone == 0 {
                        ik += 1;
                        ll = 1;
                        lly = ll;
                        c.tab1io(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                        izap = nint(c.c1h);
                        awp = c.c2h;
                        law = c.l2h;
                        ll += nw;
                        while nb != 0 {
                            c.moreio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                            ll += nw;
                        }

                        //--if not the desired particle,
                        //--or not a law=1 subsection,
                        //--skip the subsection
                        if izap != ip || law != 1 {
                            skip6a(c, nin, &mut scr.at(1), law);
                        } else {
                            c.tab2io(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                            lang = nint(scr[ll + 2]);
                            lep = nint(scr[ll + 3]);
                            ne = nint(scr[ll + 5]);
                            for _ie in 1..=ne {
                                ll = 1;
                                c.listio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                                ll += nw;
                                while nb != 0 {
                                    c.moreio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                                    ll += nw;
                                }
                                na = nint(scr[4]);
                                if na > 0 {
                                    isocp = 0;
                                }
                            }
                        }
                    }

                    //--go back and process the subsection
                    c.findf(matd, mf, mt, nin);
                    c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    lct = c.l2h;
                    if lct == 1 {
                        xss[tyrh + jp - 1] = 1.0;
                    } else {
                        xss[tyrh + jp - 1] = -1.0;
                    }
                    nk = c.n1h;

                    //--loop over subsections
                    for ik in 1..=nk {
                        c.tab1io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        izap = nint(c.c1h);
                        law = c.l2h;
                        ll = 1 + nw;
                        while nb != 0 {
                            c.moreio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                            ll += nw;
                            if ll > nwscr {
                                c.error("acelcp", "exceeded scratch storage", " ");
                            }
                        }
                        if mt == 2 && nk == 1 {
                            izap = nint(za);
                        }

                        //--accumulate contribution to production and
                        //--store the yield from this subsection
                        if ik == fe.lprod[j] {
                            nrr = 1;
                            npp = 2;
                            for ie in iaa..=nes {
                                e = xss[esz + ie - 1] * emev;
                                c.terpa(&mut y, e, &mut en, &mut idis, &scr.at(1), &mut npp, &mut nrr);
                                if y < delt {
                                    y = 0.0;
                                }
                                e /= emev;
                                if c.mth == 2 {
                                    ss = xss[esz + 3 * nes + ie - 1];
                                } else {
                                    ss = xss[2 + k + ie - iaa];
                                }
                                tt = xss[hpd + 2 + ie - it] + y * ss;
                                xss[hpd + 2 + ie - it] = sigfig(tt, 7, 0);
                            }

                            //--store the yield
                            xss[*next] = 12.0;
                            xss[*next + 1] = mt as f64;
                            *next += 2;
                            nrint = nint(scr[5]);
                            if nrint == 1 && nint(scr[8]) == 2 {
                                xss[*next] = 0.0;
                            } else {
                                xss[*next] = nrint as f64;
                                for i in 1..=nrint {
                                    xss[*next + i] = nint(scr[5 + 2 * i]) as f64;
                                    xss[*next + nrint + i] = nint(scr[6 + 2 * i]) as f64;
                                }
                                *next += 2 * nrint;
                            }
                            *next += 1;
                            ne = nint(scr[6]);
                            xss[*next] = ne as f64;
                            for i in 1..=ne {
                                xss[*next + i] = sigfig(scr[5 + 2 * nrint + 2 * i] / emev, 7, 0);
                                xss[*next + i + ne] = sigfig(scr[6 + 2 * nrint + 2 * i], 7, 0);
                            }
                            *next += 1 + 2 * ne;
                        }

                        //--skip to the next subsection
                        skip6a(c, nin, &mut scr.at(1), law);
                    }
                }
            }

        //--continue searching for the mts that contribute
        }

        //--now go back and look for angular distribution data
        let landh = *next;
        xss[ploct + 10 * (itype - 1) + 5] = landh as f64;
        let andh = landh + ntrh;
        xss[ploct + 10 * (itype - 1) + 6] = andh as f64;
        *next = andh;
        jp = 0;

        //--loop over production types
        for j in 1..=fe.nprod {
            let ipj = fe.iprod[j];
            mt = fe.mprod[j];
            mf = fe.kprod[j];
            if ipj == ip && mf != 0 {
                mtt = 0;
                ir = 0;
                while mtt != mt {
                    ir += 1;
                    mtt = nint(xss[mtr + ir - 1]);
                    k = nint(xss[lsig + ir - 1]) + sig - 1;
                    n = nint(xss[k + 1]);
                    iaa = nint(xss[k]);
                    q = xss[lqr + ir - 1];
                }
                jp += 1;
                if mt == 2 {
                    iaa = 1;
                }

                //--angular representation for elastic recoil particle
                //--just reverse the distribution of scattered particle
                if mt == 2 {
                    xss[landh + jp - 1] = (*next - andh + 1) as f64;
                    let mut loce = nint(xss[land]) + and - 1;
                    ne = nint(xss[loce]);
                    xss[*next] = ne as f64;
                    let leee = *next;
                    for ie in 1..=ne {
                        xss[*next + ie] = xss[loce + ie];
                    }
                    let nbx = *next + ne;
                    *next += 1 + 2 * ne;
                    loce += 1 + 2 * ne;
                    llht = 1;
                    cp_head(&mut scr, llht, ne);
                    scr[llht + 7] = 5.0;
                    amass = awr / awi;
                    for ie in 1..=ne {
                        int = nint(xss[loce]);
                        n = nint(xss[loce + 1]);
                        xss[nbx + ie] = -((*next - andh + 1) as f64);
                        let nx0 = *next;
                        xss[nx0] = int as f64;
                        xss[nx0 + 1] = n as f64;
                        for i in 1..=n {
                            xss[nx0 + 1 + i] = -xss[loce + 2 + n - i];
                            xss[nx0 + 1 + n + i] = xss[loce + 2 + 2 * n - i];
                            if xss[nx0 + 1 + n + i] < small {
                                xss[nx0 + 1 + n + i] = 0.0;
                            }
                        }
                        ubar = cp_cdf(xss, nx0, n, int);
                        *next += 2 + 3 * n;
                        loce += 2 + 3 * n;
                        e = xss[leee + ie];
                        scr[llht + 6 + 2 * ie] = e;
                        scr[llht + 7 + 2 * ie] = 2.0 * amass * e * (1.0 + ubar) / powc(1.0 + amass, 2);
                    }
                    // add in contribution to heating
                    naa = nint(xss[hpd + 1]);
                    nrr = 1;
                    npp = 2;
                    for ie in it..=nes {
                        e = xss[esz + ie - 1];
                        c.terpa(&mut h, e, &mut en, &mut idis, &scr.at(llht), &mut npp, &mut nrr);
                        xss[hpd + 2 + naa + ie - it] = xss[hpd + 2 + naa + ie - it] + h * xss[hpd + 2 + ie - it];
                    }

                //--angular representation for neutron capture recoil
                //--just construct a straight-ahead distribution
                } else if mt == 102 && izai == 1 {
                    xss[landh + jp - 1] = (*next - andh + 1) as f64;
                    let nx0 = *next;
                    xss[nx0] = 2.0;
                    xss[nx0 + 1] = xss[esz + iaa - 1];
                    xss[nx0 + 2] = xss[esz + nes - 1];
                    xss[nx0 + 3] = -((nx0 - andh + 6) as f64);
                    xss[nx0 + 4] = -((nx0 - andh + 17) as f64);
                    *next += 5;
                    for _ie in 1..=2 {
                        let nx0 = *next;
                        xss[nx0] = 2.0;
                        xss[nx0 + 1] = 3.0; // three points in the cosine grid
                        xss[nx0 + 2] = -1.0; // three cosine values
                        xss[nx0 + 3] = one - one / 100.0;
                        xss[nx0 + 4] = 1.0;
                        xss[nx0 + 5] = 0.0; // three pdf values
                        xss[nx0 + 6] = 0.0;
                        xss[nx0 + 7] = 200.0;
                        xss[nx0 + 8] = 0.0; // three cdf values
                        xss[nx0 + 9] = 0.0;
                        xss[nx0 + 10] = 1.0;
                        *next += 11;
                    }

                //--particle distributions using mf=4
                } else if mf == 4 {
                    c.findf(matd, mf, mt, nin);
                    c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    ltt = c.l2h;
                    lld = 1;
                    awp = cp_awp(mt);

                    //--legendre (ltt=1) or tabulated (ltt=2) distributions
                    if ltt == 1 || ltt == 2 {
                        c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        lct = c.l2h;
                        c.tab2io(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        ne = c.n2h;
                        xss[landh + jp - 1] = (*next - andh + 1) as f64;
                        xss[*next] = ne as f64;
                        let iex = *next;
                        let il = iex + ne;
                        *next = il + ne + 1;
                        llht = 1;
                        lld = llht + 8 + 2 * ne;
                        cp_head(&mut scr, llht, ne);
                        amass = awr / awi;
                        aprime = awp / awi;
                        for iie in 1..=ne {
                            ll = lld;
                            if ltt == 1 {
                                c.listio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                                ptleg2(c, &mut scr.at(lld));
                            } else {
                                c.tab1io(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                                ll += nw;
                                while nb != 0 {
                                    c.moreio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                                    ll += nw;
                                }
                                pttab2(&mut scr.at(lld));
                            }
                            xss[iex + iie] = sigfig(scr[lld + 1] / emev, 7, 0);
                            m = nint(scr[lld + 4]);
                            n = nint(scr[lld + 5]);
                            xss[il + iie] = (*next - andh + 1) as f64;
                            xss[il + iie] = -xss[il + iie];
                            int = nint(scr[lld + 7]);
                            let nx0 = *next;
                            xss[nx0] = int as f64;
                            xss[nx0 + 1] = n as f64;
                            if nx0 + 2 + 3 * n > NXSS_I {
                                c.error("acelcp", "insufficient storage for angular distributions.", " ");
                            }
                            for i in 1..=n {
                                xss[nx0 + 1 + i] = sigfig(scr[lld + 4 + 2 * m + 2 * i], 7, 0);
                                xss[nx0 + 1 + n + i] = sigfig(scr[lld + 5 + 2 * m + 2 * i], 7, 0);
                                if ltt == 2 && xss[nx0 + 1 + n + i] < small {
                                    xss[nx0 + 1 + n + i] = 0.0;
                                }
                            }
                            ubar = cp_cdf(xss, nx0, n, int);
                            *next += 2 + 3 * n;
                            e = xss[iex + iie];
                            th = (1.0 + amass) * q / amass;
                            r1 = amass * (amass + 1.0 - aprime) / aprime;
                            r2 = aprime / powc(1.0 + amass, 2);
                            betasq = r1 * (1.0 + th / e);
                            if betasq < zero {
                                betasq = 0.0;
                            }
                            scr[llht + 6 + 2 * iie] = e;
                            scr[llht + 7 + 2 * iie] = e * r2 * (betasq + 1.0 + 2.0 * ubar * sqrt(betasq));
                        }
                        // add in contribution to heating
                        naa = nint(xss[hpd + 1]);
                        nrr = 1;
                        npp = 2;
                        for ie in it..=nes {
                            e = xss[esz + ie - 1];
                            c.terpa(&mut h, e, &mut en, &mut idis, &scr.at(llht), &mut npp, &mut nrr);
                            ss = 0.0;
                            if ie >= iaa {
                                ss = xss[2 + k + ie - iaa];
                            }
                            xss[hpd + 2 + naa + ie - it] = xss[hpd + 2 + naa + ie - it] + h * ss;
                        }
                    }

                //--normal branch for other laws (mf=6)
                } else {
                    c.findf(matd, mf, mt, nin);
                    c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                    nk = c.n1h;
                    for ik in 1..=nk {
                        ll = 1;
                        lly = ll;
                        c.tab1io(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                        izap = nint(c.c1h);
                        awp = c.c2h;
                        law = c.l2h;
                        ll += nw;
                        while nb != 0 {
                            c.moreio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                            ll += nw;
                        }
                        if ik == fe.lprod[j] {
                            lld = ll;
                            xss[landh + jp - 1] = -1.0;
                        }

                        //--special steps for two-body recoil distributions
                        //--back up to corresponding law=2 distribution
                        izarec = 0;
                        awprec = 0.0;
                        if ik == fe.lprod[j] && law == 4 {
                            izarec = izap;
                            awprec = awp;
                            c.findf(matd, mf, mt, nin);
                            c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                            ll = 1;
                            lly = ll;
                            c.tab1io(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                            izap = nint(c.c1h);
                            awp = c.c2h;
                            law = c.l2h;
                            ll += nw;
                            while nb != 0 {
                                c.moreio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                                ll += nw;
                            }
                        }

                        //--law 2 angular distribution
                        //--also used for law 4 two-body recoils
                        if (ik == fe.lprod[j] && law == 2) || (izarec == ip && law == 2) {
                            ll = lld;
                            c.tab2io(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                            xss[landh + jp - 1] = (*next - andh + 1) as f64;
                            ne = nint(scr[ll + 5]);
                            xss[*next] = ne as f64;
                            let iex = *next;
                            let il = iex + ne;
                            *next = il + ne + 1;
                            llht = lld;
                            lld = llht + 8 + 2 * ne;
                            cp_head(&mut scr, llht, ne);
                            amass = awr / awi;
                            if izarec == 0 {
                                aprime = awp / awi;
                            } else {
                                aprime = awprec / awi;
                            }
                            for iie in 1..=ne {
                                ll = lld;
                                c.listio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                                lang = nint(scr[lld + 2]);
                                if lang == 0 {
                                    if izarec != 0 {
                                        nl = nint(scr[lld + 5]);
                                        for iil in 1..=nl {
                                            if iil % 2 == 1 {
                                                scr[lld + 5 + iil] = -scr[lld + 5 + iil];
                                            }
                                        }
                                    }
                                    ptleg2(c, &mut scr.at(lld));
                                } else {
                                    iint = lang - 10;
                                    nn = nint(scr[lld + 5]);
                                    for kk in 1..=nw - 4 {
                                        scr[lld + 2 + nw - kk] = scr[lld + nw - kk];
                                    }
                                    scr[lld + 4] = 1.0;
                                    scr[lld + 5] = nn as f64;
                                    scr[lld + 6] = iint as f64;
                                    scr[lld + 7] = iint as f64;
                                    pttab2(&mut scr.at(lld));
                                }
                                xss[iex + iie] = sigfig(scr[lld + 1] / emev, 7, 0);
                                m = nint(scr[lld + 4]);
                                n = nint(scr[lld + 5]);
                                xss[il + iie] = (*next - andh + 1) as f64;
                                xss[il + iie] = -xss[il + iie];
                                int = nint(scr[lld + 7]);
                                let nx0 = *next;
                                xss[nx0] = int as f64;
                                xss[nx0 + 1] = n as f64;
                                if nx0 + 2 + 3 * n > NXSS_I {
                                    c.error("acelcp", "insufficient storage for angular distributions.", " ");
                                }
                                for i in 1..=n {
                                    xss[nx0 + 1 + i] = sigfig(scr[lld + 4 + 2 * m + 2 * i], 7, 0);
                                    xss[nx0 + 1 + n + i] = sigfig(scr[lld + 5 + 2 * m + 2 * i], 7, 0);
                                    if xss[nx0 + 1 + n + i] < small {
                                        xss[nx0 + 1 + n + i] = 0.0;
                                    }
                                }
                                ubar = cp_cdf(xss, nx0, n, int);
                                *next += 2 + 3 * n;
                                e = xss[iex + iie];
                                th = (1.0 + amass) * q / amass;
                                r1 = amass * (amass + 1.0 - aprime) / aprime;
                                r2 = aprime / powc(1.0 + amass, 2);
                                betasq = r1 * (1.0 + th / e);
                                if betasq < zero {
                                    betasq = 0.0;
                                }
                                scr[llht + 6 + 2 * iie] = e;
                                scr[llht + 7 + 2 * iie] = e * r2 * (betasq + 1.0 + 2.0 * ubar * sqrt(betasq));
                            }
                            // add in contribution to heating
                            naa = nint(xss[hpd + 1]);
                            nrr = 1;
                            npp = 2;
                            for ie in it..=nes {
                                e = xss[esz + ie - 1];
                                c.terpa(&mut h, e, &mut en, &mut idis, &scr.at(llht), &mut npp, &mut nrr);
                                ss = 0.0;
                                if ie >= iaa {
                                    ss = xss[2 + k + ie - iaa];
                                }
                                xss[hpd + 2 + naa + ie - it] = xss[hpd + 2 + naa + ie - it] + h * ss;
                            }

                        //--law 7 angle-energy distribution
                        } else if ik == fe.lprod[j] && law == 7 {
                            ll = lld;
                            c.tab2io(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                            xss[landh + jp - 1] = (*next - andh + 1) as f64;
                            ne = nint(scr[ll + 5]);
                            xss[*next] = ne as f64;
                            na = *next;
                            nc = *next + ne;
                            *next += 1 + 2 * ne;
                            for ie in 1..=ne {
                                ll = lld;
                                c.tab1io(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                                ll += nw;
                                while nb != 0 {
                                    c.moreio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                                    ll += nw;
                                }
                                nmu = nint(scr[lld + 3]);
                                nx = nint(scr[lld + 5]);
                                intx = nint(scr[lld + 7]);
                                xss[na + ie] = scr[lld + 1];
                                xss[nc + ie] = -((*next - andh + 1) as f64);
                                let nx0 = *next;
                                xss[nx0] = intx as f64;
                                xss[nx0 + 1] = nx as f64;
                                if nx0 + 2 + 3 * nx > NXSS_I {
                                    c.error("acelcp", "insufficient storage for angular distributions.", " ");
                                }
                                for ix in 1..=nx {
                                    xss[nx0 + 1 + ix] = sigfig(scr[lld + 6 + 2 * ix], 7, 0);
                                    xss[nx0 + 1 + nx + ix] = sigfig(scr[lld + 7 + 2 * ix], 7, 0);
                                    if xss[nx0 + 1 + nx + ix] < small {
                                        xss[nx0 + 1 + nx + ix] = 0.0;
                                    }
                                    if ix == 1 {
                                        xss[nx0 + 1 + 2 * nx + ix] = 0.0;
                                    }
                                    if ix > 1 {
                                        sum = xss[nx0 + 1 + 2 * nx + ix - 1]
                                            + (xss[nx0 + 1 + nx + ix] + xss[nx0 + 1 + nx + ix - 1])
                                                * (xss[nx0 + 1 + ix] - xss[nx0 + 1 + ix - 1])
                                                / 2.0;
                                        xss[nx0 + 1 + 2 * nx + ix] = sigfig(sum, 7, 0);
                                    }
                                }
                                renorm = 1.0 / xss[nx0 + 1 + 3 * nx];
                                for ix in 1..=nx {
                                    xss[nx0 + 1 + nx + ix] = sigfig(renorm * xss[nx0 + 1 + nx + ix], 7, 0);
                                    xss[nx0 + 1 + 2 * nx + ix] = sigfig(renorm * xss[nx0 + 1 + 2 * nx + ix], 9, 0);
                                }
                                *next += 2 + 3 * nx;
                                ll = lld;
                                for _imu in 1..=nmu {
                                    c.tab1io(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                                    while nb != 0 {
                                        c.moreio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                                    }
                                }
                            }

                        //--skip to the next subsection
                        } else {
                            skip6a(c, nin, &mut scr.at(1), law);
                        }
                    }
                }
            }
        }

        //--now go back and get the energy distribution data
        let ldlwh = *next;
        xss[ploct + 10 * (itype - 1) + 7] = ldlwh as f64;
        let dlwh = ldlwh + ntrh;
        xss[ploct + 10 * (itype - 1) + 8] = dlwh as f64;
        *next = dlwh;
        jp = 0;
        for j in 1..=fe.nprod {
            let ipj = fe.iprod[j];
            mt = fe.mprod[j];
            mf = fe.kprod[j];
            iskip = 0;
            if ipj != ip {
                iskip = 1;
            }
            if mf == 0 {
                iskip = 1;
            }
            if iskip == 0 {
                jp += 1;
                if mt == 2 {
                    xss[ldlwh + jp - 1] = 0.0;
                    iskip = 1;
                }
            }
            if iskip != 0 {
                continue;
            }
            xss[ldlwh + jp - 1] = (*next - dlwh + 1) as f64;
            last = *next;
            xss[*next] = 0.0;
            xss[*next + 1] = 0.0;
            *next += 3;
            mtt = 0;
            ir = 0;
            while mtt != mt {
                ir += 1;
                mtt = nint(xss[mtr + ir - 1]);
                k = nint(xss[lsig + ir - 1]) + sig - 1;
                n = nint(xss[k + 1]);
                iaa = nint(xss[k]);
                q = xss[lqr + ir - 1];
            }

            //--special branch for neutron mt102
            if mt == 102 && izai == 1 {
                xss[last + 1] = 33.0;
                let nx0 = *next;
                xss[nx0] = 0.0;
                xss[nx0 + 1] = 2.0;
                xss[nx0 + 2] = sigfig(xss[esz + it - 1], 7, 0);
                xss[nx0 + 3] = sigfig(xss[esz + nes - 1], 7, 0);
                xss[nx0 + 4] = 1.0;
                xss[nx0 + 5] = 1.0;
                *next += 2 + 2 * 2;
                xss[last + 2] = (*next - dlwh + 1) as f64;
                amass = awr / awi;
                aprime = awp / awi;
                xss[*next] = sigfig((1.0 + amass) * (-q) / amass, 7, 0);
                xss[*next + 1] = sigfig(amass * (amass + 1.0 - aprime) / powc(1.0 + amass, 2), 7, 0);
                *next += 2;
                // add in contribution to heating
                naa = nint(xss[hpd + 1]);
                for ie in it..=nes {
                    tt = xss[esz + ie - 1] * xss[hpd + 2 + ie - it] * awi / (awr + awi);
                    xss[hpd + 2 + naa + ie - it] = xss[hpd + 2 + naa + ie - it] + tt;
                }

            //--branch for mf=4 reactions
            } else if mf == 4 {
                c.findf(matd, mf, mt, nin);
                c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                ltt = c.l2h;
                awp = cp_awp(mt);
                xss[last + 1] = 33.0;
                xss[*next] = 0.0;
                xss[*next + 1] = 2.0;
                *next += 2 + 2 * 2;
                xss[last + 2] = (*next - dlwh + 1) as f64;
                amass = awr / awi;
                aprime = awp / awi;
                xss[*next] = sigfig((1.0 + amass) * (-q) / amass, 7, 0);
                xss[*next + 1] = sigfig(amass * (amass + 1.0 - aprime) / powc(1.0 + amass, 2), 7, 0);
                // add in contribution to heating
                if ltt == 0 {
                    naa = nint(xss[hpd + 1]);
                    for ie in it..=nes {
                        e = xss[esz + ie - 1];
                        ss = 0.0;
                        if ie >= iaa {
                            ss = xss[2 + k + ie - iaa];
                        }
                        tt = xss[*next + 1] * (e - xss[*next]) * ss;
                        xss[hpd + 2 + naa + ie - it] = xss[hpd + 2 + naa + ie - it] + tt;
                    }
                }
                *next += 2;

            //--normal branch for other reactions (mf=6)
            } else {
                //--first check the subsection to see whether
                //--the distribution is isotropic or not.
                isocp = 1;
                c.findf(matd, mf, mt, nin);
                c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                nk = c.n1h;
                ik = 0;
                idone = 0;
                while ik < nk && idone == 0 {
                    ik += 1;
                    ll = 1;
                    lly = ll;
                    c.tab1io(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                    izap = nint(c.c1h);
                    awp = c.c2h;
                    law = c.l2h;
                    ll += nw;
                    while nb != 0 {
                        c.moreio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                        ll += nw;
                    }

                    //--if not the desired particle, skip the subsection
                    if ik != fe.lprod[j] || law != 1 {
                        skip6a(c, nin, &mut scr.at(1), law);

                    //--we only need to check law 1 subsections
                    } else {
                        c.tab2io(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                        lang = nint(scr[ll + 2]);
                        lep = nint(scr[ll + 3]);
                        ne = nint(scr[ll + 5]);
                        for _ie in 1..=ne {
                            ll = lld;
                            c.listio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                            ll += nw;
                            while nb != 0 {
                                c.moreio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                                ll += nw;
                            }
                            na = nint(scr[lld + 3]);
                            if na > 0 {
                                isocp = 0;
                            }
                        }
                    }
                }

                //--go back and process the subsection
                c.findf(matd, mf, mt, nin);
                c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                nk = c.n1h;
                ik = 0;
                idone = 0;
                while ik < nk && idone == 0 {
                    ik += 1;
                    ll = 1;
                    lly = ll;
                    c.tab1io(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                    izap = nint(c.c1h);
                    awp = c.c2h;
                    law = c.l2h;
                    ll += nw;
                    while nb != 0 {
                        c.moreio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                        ll += nw;
                    }

                    //--if not the desired particle, skip the subsection
                    if izap != ip {
                        skip6a(c, nin, &mut scr.at(1), law);

                    //--mt102 subsection
                    } else if mt == 102 {
                        xss[last + 1] = 33.0;
                        let nx0 = *next;
                        xss[nx0] = 0.0;
                        xss[nx0 + 1] = 2.0;
                        xss[nx0 + 2] = sigfig(xss[esz + it - 1], 7, 0);
                        xss[nx0 + 3] = sigfig(xss[esz + nes - 1], 7, 0);
                        xss[nx0 + 4] = 1.0;
                        xss[nx0 + 5] = 1.0;
                        *next += 2 + 2 * 2;
                        xss[last + 2] = (*next - dlwh + 1) as f64;
                        amass = awr / awi;
                        aprime = awp / awi;
                        xss[*next] = sigfig((1.0 + amass) * (-q) / amass, 7, 0);
                        xss[*next + 1] = sigfig(amass * (amass + 1.0 - aprime) / powc(1.0 + amass, 2), 7, 0);
                        *next += 2;
                        // add in contribution to heating
                        naa = nint(xss[hpd + 1]);
                        for ie in it..=nes {
                            tt = xss[esz + ie - 1] * xss[hpd + 2 + ie - it] * awi / (awr + awi);
                            xss[hpd + 2 + naa + ie - it] = xss[hpd + 2 + naa + ie - it] + tt;
                        }
                        skip6a(c, nin, &mut scr.at(1), law);

                    //--skip if not correct subsection
                    } else if ik != fe.lprod[j] {
                        skip6a(c, nin, &mut scr.at(1), law);

                    //--law 1 or 2 subsections
                    } else if law == 1 || law == 2 {
                        c.tab2io(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                        lang = nint(scr[ll + 2]);
                        lawnow = 0;
                        if law == 1 && lang == 1 && isocp == 0 {
                            lawnow = 61;
                        }
                        if law == 1 && lang == 1 && isocp == 1 {
                            lawnow = 4;
                        }
                        if law == 1 && lang == 2 {
                            lawnow = 44;
                        }
                        if law == 2 {
                            lawnow = 33;
                        }
                        if law == 1 && lang >= 11 {
                            lawnow = 61;
                        }
                        if lawnow == 0 {
                            c.error("acelcp", "unsupported law and lang", " ");
                        }
                        xss[last + 1] = lawnow as f64;
                        if law == 1 && isocp == 1 {
                            xss[landh + jp - 1] = 0.0;
                        }
                        lep = nint(scr[ll + 3]);
                        ne = nint(scr[ll + 5]);
                        xss[*next] = 0.0;
                        lee = *next;
                        xss[*next + 1] = 2.0;
                        *next += 2 + 2 * 2;
                        xss[last + 2] = (*next - dlwh + 1) as f64;
                        if law == 1 {
                            xss[*next] = 0.0;
                            xss[*next + 1] = ne as f64;
                            lle = *next + 2;
                            *next = lle + 2 * ne;
                        }
                        llh = ll;
                        cp_head(&mut scr, llh, ne);
                        lld = llh + 8 + 2 * ne;
                        for ie in 1..=ne {
                            ll = lld;
                            c.listio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                            ll += nw;
                            while nb != 0 {
                                c.moreio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                                ll += nw;
                            }
                            if ie == 1 {
                                xss[lee + 2] = sigfig(scr[lld + 1] / emev, 7, 0);
                                xss[lee + 4] = 1.0;
                            } else if ie == ne {
                                xss[lee + 3] = sigfig(scr[lld + 1] / emev, 7, 0);
                                xss[lee + 5] = 1.0;
                            }
                            if law != 2 {
                                // law=1
                                xss[lle + ie - 1] = sigfig(scr[lld + 1] / emev, 7, 0);
                                ee = xss[lle + ie - 1];
                                xss[lle + ne + ie - 1] = (*next - dlwh + 1) as f64;
                                nd = nint(scr[lld + 2]);
                                na = nint(scr[lld + 3]);
                                ncyc = na + 2;
                                ng = nint(scr[lld + 5]);
                                let nx0 = *next;
                                if lawnow == 4 {
                                    xss[nx0] = lep as f64;
                                } else {
                                    xss[nx0] = (lep + 10 * nd) as f64;
                                }
                                xss[nx0 + 1] = ng as f64;
                                nexcd = nx0 + 4 * ng + 2;
                                amass = awp * emc2;
                                avadd = awi * sqrt(2.0 * ee / (emc2 * awi)) / (awi + awr);
                                avlab = 0.0;
                                avll = 0.0;
                                for ig in 1..=ng {
                                    // distribution
                                    xss[nx0 + 1 + ig] = sigfig(scr[lld + 6 + ncyc * (ig - 1)] / emev, 7, 0);
                                    xss[nx0 + 1 + ig + ng] = sigfig(scr[lld + 7 + ncyc * (ig - 1)] * emev, 7, 0);
                                    test = xss[nx0 + 1 + ig + ng];
                                    if test > 0.0 && test < small {
                                        xss[nx0 + 1 + ig + ng] = small;
                                    }
                                    xss[nx0 + 1 + ig + 2 * ng] = 0.0;
                                    if ig <= nd {
                                        xss[nx0 + 1 + ig + 2 * ng] =
                                            xss[nx0 + 1 + ig + 2 * ng] + scr[lld + 7 + ncyc * (ig - 1)];
                                    }
                                    if nd > 0 && ig == nd + 1 {
                                        xss[nx0 + 1 + ig + 2 * ng] = xss[nx0 + ig + 2 * ng];
                                    }
                                    if ig > nd + 1 && lep == 1 {
                                        xss[nx0 + 1 + ig + 2 * ng] = xss[nx0 + ig + 2 * ng]
                                            + scr[lld + 7 + ncyc * (ig - 2)]
                                                * (scr[lld + 6 + ncyc * (ig - 1)] - scr[lld + 6 + ncyc * (ig - 2)]);
                                    }
                                    if ig > nd + 1 && lep == 2 {
                                        xss[nx0 + 1 + ig + 2 * ng] = xss[nx0 + ig + 2 * ng]
                                            + ((scr[lld + 7 + ncyc * (ig - 2)] + scr[lld + 7 + ncyc * (ig - 1)]) / 2.0)
                                                * (scr[lld + 6 + ncyc * (ig - 1)] - scr[lld + 6 + ncyc * (ig - 2)]);
                                    }
                                    rkal = 0.0;
                                    akal = 0.0;
                                    // kalbach distribution
                                    if lang == 2 {
                                        rkal = scr[lld + 8 + ncyc * (ig - 1)];
                                        xss[nx0 + 1 + ig + 3 * ng] = sigfig(rkal, 7, 0);
                                        ep = xss[nx0 + 1 + ig];
                                        if na == 2 {
                                            akal = scr[lld + 9 + ncyc * (ig - 1)];
                                        } else {
                                            akal = bachaa(c, izai, izap, iza, ee, ep);
                                        }
                                        xss[nx0 + 1 + ig + 4 * ng] = sigfig(akal, 7, 0);
                                    // legendre or tabulated distribution
                                    } else if lawnow == 61 {
                                        ep = xss[nx0 + 1 + ig];
                                        if lang == 1 {
                                            scr[ll] = 0.0;
                                            scr[ll + 1] = ep;
                                            scr[ll + 2] = 0.0;
                                            scr[ll + 3] = 0.0;
                                            scr[ll + 4] = na as f64;
                                            scr[ll + 5] = 0.0;
                                            for ia in 1..=na {
                                                let lll = lld + 7 + ncyc * (ig - 1);
                                                scr[ll + 5 + ia] = 0.0;
                                                if scr[lll] != zero {
                                                    scr[ll + 5 + ia] = scr[lll + ia] / scr[lll];
                                                }
                                            }
                                            ptleg2(c, &mut scr.at(ll));
                                            intmu = 2;
                                            nmu = nint(scr[ll + 5]);
                                            llx = ll + 6;
                                        } else {
                                            intmu = lang - 10;
                                            nmu = na / 2;
                                            llx = lld + 6 + ncyc * (ig - 1);
                                        }
                                        xss[nx0 + 1 + 3 * ng + ig] = (nexcd - dlwh + 1) as f64;
                                        xss[nexcd] = intmu as f64;
                                        xss[nexcd + 1] = nmu as f64;
                                        for imu in 1..=nmu {
                                            xss[nexcd + 1 + imu] = scr[llx + 2 * imu];
                                            xss[nexcd + 1 + nmu + imu] = scr[llx + 1 + 2 * imu];
                                            if imu == 1 {
                                                sum = 0.0;
                                                xss[nexcd + 1 + 2 * nmu + imu] = 0.0;
                                            } else {
                                                del = scr[llx + 2 * imu] - scr[llx + 2 * imu - 2];
                                                if intmu == 1 {
                                                    sum = sum + del * scr[llx + 1 + 2 * imu - 2];
                                                    xss[nexcd + 1 + 2 * nmu + imu] = sum;
                                                } else {
                                                    av = (scr[llx + 1 + 2 * imu] + scr[llx + 1 + 2 * imu - 2]) / 2.0;
                                                    sum = sum + del * av;
                                                    xss[nexcd + 1 + 2 * nmu + imu] = sum;
                                                }
                                            }
                                        }
                                        for imu in 1..=nmu {
                                            xss[nexcd + 1 + imu] = sigfig(xss[nexcd + 1 + imu] / sum, 7, 0);
                                            xss[nexcd + 1 + nmu + imu] = sigfig(xss[nexcd + 1 + nmu + imu] / sum, 7, 0);
                                            xss[nexcd + 1 + 2 * nmu + imu] =
                                                sigfig(xss[nexcd + 1 + 2 * nmu + imu] / sum, 7, 0);
                                        }
                                        nexcd = nexcd + 2 + 3 * nmu;
                                    }
                                    // average lab energy
                                    if ig != 1 {
                                        eavi = xss[nx0 + 1 + ig];
                                        if na == 0 {
                                            avl = eavi;
                                        } else {
                                            avcm = sqrt(2.0 * eavi / amass);
                                            sign = 1.0;
                                            avl = eavl(akal, amass, avcm, avadd, rkal, sign);
                                        }
                                        dele = xss[nx0 + 1 + ig] - xss[nx0 + ig];
                                        if lep == 1 {
                                            avav = xss[nx0 + ig + ng] * (avll + avl) / 2.0;
                                        } else {
                                            avav = (xss[nx0 + ig + ng] * avll + xss[nx0 + ig + 1 + ng] * avl) / 2.0;
                                        }
                                        avlab = avlab + avav * dele;
                                        avll = avl;
                                    }
                                }
                                renorm = 1.0 / xss[nx0 + 1 + 3 * ng];
                                for ig in 1..=ng {
                                    xss[nx0 + 1 + ng + ig] = sigfig(renorm * xss[nx0 + 1 + ng + ig], 7, 0);
                                    xss[nx0 + 1 + 2 * ng + ig] = sigfig(renorm * xss[nx0 + 1 + 2 * ng + ig], 9, 0);
                                }
                                scr[llh + 6 + 2 * ie] = ee;
                                scr[llh + 7 + 2 * ie] = avlab;
                                if lawnow == 61 {
                                    *next = nexcd;
                                } else {
                                    *next = nx0 + 2 + (2 * na + 3) * ng;
                                }
                            }
                        }
                        // law2
                        if law == 2 {
                            amass = awr / awi;
                            aprime = awp / awi;
                            xss[*next] = sigfig((1.0 + amass) * (-q) / amass, 7, 0);
                            xss[*next + 1] = sigfig(amass * (amass + 1.0 - aprime) / powc(1.0 + amass, 2), 7, 0);
                            *next += 2;
                        } else {
                            // add in contribution to heating
                            // for this subsection
                            if lld + nes - it > nwscr {
                                c.error("acelcp", "scratch array overflowing.", "reduce the number of energy points. ");
                            }
                            nrr = 1;
                            npp = 2;
                            for ie in it..=nes {
                                e = xss[esz + ie - 1] * emev;
                                c.terpa(&mut y, e, &mut en, &mut idis, &scr.at(lly), &mut npp, &mut nrr);
                                ss = 0.0;
                                if ie >= iaa {
                                    ss = xss[2 + k + ie - iaa];
                                }
                                scr[lld + ie - it] = y * ss;
                            }
                            naa = nint(xss[hpd + 1]);
                            nrr = 1;
                            npp = 2;
                            for ie in it..=nes {
                                e = xss[esz + ie - 1];
                                if law == 1 {
                                    c.terpa(&mut h, e, &mut en, &mut idis, &scr.at(llh), &mut npp, &mut nrr);
                                } else {
                                    tt1 = amass * (amass + 1.0 - aprime) / aprime;
                                    tt2 = 1.0 + ((1.0 + amass) / amass) * (q / e);
                                    h = e * (1.0 + tt1 * tt2) * aprime / powc(1.0 + amass, 2);
                                }
                                xss[hpd + 2 + naa + ie - it] = xss[hpd + 2 + naa + ie - it] + h * scr[lld + ie - it];
                            }
                        }
                        idone = 1;

                    //--law 3 isotropic two-body distributions
                    //--and law 4 two-body recoil distributions
                    } else if law == 3 || law == 4 {
                        xss[last + 1] = 33.0;
                        if law == 3 {
                            xss[landh + jp - 1] = 0.0;
                        }
                        xss[*next] = 0.0;
                        xss[*next + 1] = 2.0;
                        *next += 2 + 2 * 2;
                        xss[last + 2] = (*next - dlwh + 1) as f64;
                        amass = awr / awi;
                        aprime = awp / awi;
                        xss[*next] = sigfig((1.0 + amass) * (-q) / amass, 7, 0);
                        xss[*next + 1] = sigfig(amass * (amass + 1.0 - aprime) / powc(1.0 + amass, 2), 7, 0);
                        if law != 4 {
                            // add in contribution to heating
                            naa = nint(xss[hpd + 1]);
                            for ie in it..=nes {
                                e = xss[esz + ie - 1];
                                ss = 0.0;
                                if ie >= iaa {
                                    ss = xss[2 + k + ie - iaa];
                                }
                                tt = xss[*next + 1] * (e - xss[*next]) * ss;
                                xss[hpd + 2 + naa + ie - it] = xss[hpd + 2 + naa + ie - it] + tt;
                            }
                        }
                        *next += 2;
                        idone = 1;

                    //--law 6, phase space
                    } else if law == 6 {
                        xss[last + 1] = 66.0;
                        c.contio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                        apsx = scr[ll];
                        npsx = nint(scr[ll + 5]);
                        xss[*next] = 0.0;
                        lee = *next;
                        xss[*next + 1] = 2.0;
                        *next += 2 + 2 * 2;
                        xss[last + 2] = (*next - dlwh + 1) as f64;
                        xss[*next] = npsx as f64;
                        xss[*next + 1] = apsx;
                        xss[*next + 2] = 2.0;
                        *next += 3;
                        let step1 = pow(ten, one / 5.0);
                        let step2 = one / 50.0;
                        xx = elow;
                        n = 1;
                        let test1 = one + one / 100000.0;
                        let test2 = one / 10.0 - one / 1000000.0;
                        let test3 = one - one / 100000.0;
                        while xx < test1 {
                            n += 1;
                            if xx < test2 {
                                xx *= step1;
                            } else {
                                xx += step2;
                            }
                        }
                        nn = n;
                        let nx0 = *next;
                        xss[nx0] = nn as f64;
                        xl = 0.0;
                        pl = 0.0;
                        yn = 0.0;
                        n = 1;
                        xss[nx0 + n] = xl;
                        xss[nx0 + nn + n] = pl;
                        xss[nx0 + 2 * nn + n] = yn;
                        xx = elow;
                        while xx < test1 {
                            n += 1;
                            if xx > test3 {
                                xx = 1.0;
                                pn = 0.0;
                            } else {
                                rn = 3.0;
                                pn = sqrt(xx) * pow(1.0 - xx, rn * npsx as f64 / 2.0 - 4.0);
                            }
                            yn = yn + (xx - xl) * (pn + pl) / 2.0;
                            xss[nx0 + n] = sigfig(xx, 7, 0);
                            xss[nx0 + nn + n] = pn;
                            xss[nx0 + 2 * nn + n] = yn;
                            xl = xx;
                            pl = pn;
                            if xx < test2 {
                                xx *= step1;
                            } else {
                                xx += step2;
                            }
                        }
                        sum = yn;
                        for kk in 1..=nn {
                            xss[nx0 + nn + kk] = sigfig(xss[nx0 + nn + kk] / sum, 7, 0);
                            xss[nx0 + 2 * nn + kk] = sigfig(xss[nx0 + 2 * nn + kk] / sum, 9, 0);
                        }
                        naa = nint(xss[hpd + 1]);
                        nrr = 1;
                        npp = 2;
                        // add in this part of the heating
                        for ie in it..=nes {
                            e = xss[esz + ie - 1];
                            ee = e * emev;
                            ecm = e * awi / (awi + awr);
                            ecm = ecm * awp / (awi + awr);
                            ea = e * awr / (awi + awr) + q;
                            eim = ea * (apsx - awp) / apsx;
                            h = 0.0;
                            chek = 0.0;
                            dmu = 1.0;
                            dmu /= 5.0;
                            for imu in 1..=11 {
                                amuu = -1.0 + dmu * (imu - 1) as f64;
                                e1l = 0.0;
                                e2l = 0.0;
                                sum = 0.0;
                                chk = 0.0;
                                for iep in 1..=nn {
                                    ep = xss[nx0 + iep] * eim;
                                    pp = xss[nx0 + nn + iep] / eim;
                                    disc = ep - ecm * (1.0 - amuu * amuu);
                                    if disc >= zero {
                                        v1 = amuu * sqrt(ecm) + sqrt(disc);
                                        v2 = amuu * sqrt(ecm) - sqrt(disc);
                                        e1 = v1 * v1;
                                        e2 = v2 * v2;
                                        if v2 < zero {
                                            e2 = -e2;
                                        }
                                        pp1 = 0.0;
                                        if ep > zero {
                                            pp1 = pp * sqrt(e1) / sqrt(ep);
                                        }
                                        pp2 = 0.0;
                                        if v2 > zero && ep > zero {
                                            pp2 = pp * sqrt(e2) / sqrt(ep);
                                        }
                                        if e1l > zero {
                                            de = e1 - e1l;
                                            if de < zero {
                                                de = -de;
                                            }
                                            sum = sum + de * (e1 * pp1 + e1l * pp1l) / 2.0;
                                            chk = chk + de * (pp1 + pp1l) / 2.0;
                                            if e2 > zero && e2l > zero {
                                                de = e2l - e2;
                                                if de < zero {
                                                    de = -de;
                                                }
                                                sum = sum + de * (e2 * pp2 + e2l * pp2l) / 2.0;
                                                chk = chk + de * (pp2 + pp2l) / 2.0;
                                            }
                                        }
                                        e1l = e1;
                                        e2l = e2;
                                        pp1l = pp1;
                                        pp2l = pp2;
                                    }
                                }
                                eav = sum;
                                if chk != zero {
                                    eav /= chk;
                                }
                                if imu > 1 {
                                    h = h + (sum + suml) / 10.0;
                                }
                                if imu > 1 {
                                    chek = chek + (chk + chkl) / 10.0;
                                }
                                suml = sum;
                                chkl = chk;
                            }
                            if chek > zero {
                                h /= chek;
                            }
                            c.terpa(&mut y, ee, &mut en, &mut idis, &scr.at(lly), &mut npp, &mut nrr);
                            ss = 0.0;
                            if ie >= iaa {
                                ss = xss[2 + k + ie - iaa];
                            }
                            xss[hpd + 2 + naa + ie - it] = xss[hpd + 2 + naa + ie - it] + h * y * ss;
                        }
                        *next += 1 + 3 * nn;
                        idone = 1;

                    //--law 7, angle-energy
                    } else if law == 7 {
                        xss[last + 1] = 67.0;
                        c.tab2io(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                        lep = nint(scr[ll + 3]);
                        ne = nint(scr[ll + 5]);
                        xss[last + 2] = (*next - dlwh + 1) as f64;
                        xss[*next] = 0.0;
                        xss[*next + 1] = ne as f64;
                        lee = *next + 2;
                        *next = lee + 2 * ne;
                        llht = ll;
                        llad = llht + 8 + 2 * ne;
                        cp_head(&mut scr, llht, ne);
                        nrr = 1;
                        npp = 2;
                        for ie in 1..=ne {
                            ll = llad;
                            c.tab1io(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                            ll += nw;
                            while nb != 0 {
                                c.moreio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                                ll += nw;
                            }
                            intmu = c.l1h;
                            nmu = c.l2h;
                            e = c.c2h;
                            ee = c.c2h / emev;
                            xss[lee + ie - 1] = sigfig(ee, 7, 0);
                            xss[lee + ne + ie - 1] = (*next - dlwh + 1) as f64;
                            xss[*next] = intmu as f64;
                            xss[*next + 1] = nmu as f64;
                            *next += 2;
                            mus = *next;
                            *next += 2 * nmu;
                            lld = llad + nw;
                            nra = 1;
                            npa = 2;
                            ebar = 0.0;
                            chek = 0.0;
                            for imu in 1..=nmu {
                                ll = lld;
                                c.tab1io(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                                npep = c.n2h;
                                intep = nint(scr[ll + 7]);
                                ll += nw;
                                while nb != 0 {
                                    c.moreio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                                    ll += nw;
                                }
                                xss[mus + imu - 1] = c.c2h;
                                amuu = c.c2h;
                                xss[mus + nmu + imu - 1] = (*next - dlwh + 1) as f64;
                                xss[*next] = intep as f64;
                                xss[*next + 1] = npep as f64;
                                *next += 1;
                                let nx0 = *next;
                                xss[nx0 + 1 + 2 * npep] = 0.0;
                                eav = 0.0;
                                chk = 0.0;
                                for ki in 1..=npep {
                                    xss[nx0 + ki] = sigfig(scr[lld + 8 + 2 * (ki - 1)] / emev, 7, 0);
                                    xss[nx0 + npep + ki] = sigfig(scr[lld + 9 + 2 * (ki - 1)] * emev, 7, 0);
                                    if ki != 1 {
                                        let x1 = scr[lld + 8 + 2 * (ki - 2)];
                                        let x2 = scr[lld + 8 + 2 * (ki - 1)];
                                        let y1 = scr[lld + 9 + 2 * (ki - 2)];
                                        let y2 = scr[lld + 9 + 2 * (ki - 1)];
                                        if intep == 1 {
                                            xss[nx0 + 2 * npep + ki] = xss[nx0 + 2 * npep + ki - 1] + y1 * (x2 - x1);
                                            eav = eav + y1 * (x2 - x1) * (x2 + x1) / 2.0;
                                            chk = chk + y1 * (x2 - x1);
                                        } else if intep == 2 {
                                            xss[nx0 + 2 * npep + ki] = xss[nx0 + 2 * npep + ki - 1] + (y1 + y2) * (x2 - x1) / 2.0;
                                            eav = eav + (y1 * x1 + y2 * x2) * (x2 - x1) / 2.0;
                                            chk = chk + (y1 + y2) * (x2 - x1) / 2.0;
                                        }
                                    }
                                }
                                renorm = 1.0;
                                if xss[nx0 + 3 * npep] != zero {
                                    renorm = 1.0 / xss[nx0 + 3 * npep];
                                }
                                for ki in 1..=npep {
                                    xss[nx0 + npep + ki] = sigfig(renorm * xss[nx0 + npep + ki], 7, 0);
                                    xss[nx0 + 2 * npep + ki] = sigfig(renorm * xss[nx0 + 2 * npep + ki], 9, 0);
                                }
                                *next = nx0 + 3 * npep + 1;
                                c.terpa(&mut ad, amuu, &mut amun, &mut idis, &scr.at(llad), &mut npa, &mut nra);
                                eav = ad * eav;
                                chk = ad * chk;
                                if imu > 1 {
                                    ebar = ebar + (amuu - amulst) * (eav + eavlst) / 2.0;
                                    chek = chek + (amuu - amulst) * (chk + chklst) / 2.0;
                                }
                                eavlst = eav;
                                amulst = amuu;
                                chklst = chk;
                            }
                            c.terpa(&mut y, e, &mut en, &mut idis, &scr.at(lly), &mut npp, &mut nrr);
                            scr[llht + 6 + 2 * ie] = ee;
                            scr[llht + 7 + 2 * ie] = y * ebar / emev;
                        }
                        // add in this contribution to the heating
                        naa = nint(xss[hpd + 1]);
                        nrr = 1;
                        npp = 2;
                        for ie in it..=nes {
                            e = xss[esz + ie - 1];
                            c.terpa(&mut h, e, &mut en, &mut idis, &scr.at(llht), &mut npp, &mut nrr);
                            ss = 0.0;
                            if ie >= iaa {
                                ss = xss[2 + k + ie - iaa];
                            }
                            xss[hpd + 2 + naa + ie - it] = xss[hpd + 2 + naa + ie - it] + h * ss;
                        }
                        idone = 1;
                    }
                }
            }

        //--continue the loop over contributions to this production
        }

        //--divide the heating contribution by the total xsec
        naa = nint(xss[hpd + 1]);
        for ie in it..=nes {
            if xss[esz + nes + ie - 1] != zero {
                xss[hpd + 2 + naa + ie - it] = xss[hpd + 2 + naa + ie - it] / xss[esz + nes + ie - 1];
            }
            if xss[hpd + 2 + naa + ie - it] < delt {
                xss[hpd + 2 + naa + ie - it] = 0.0;
            }
            if ip == 1 {
                xss[hpd + 2 + naa + ie - it] = 0.0;
            }
            if izai > 1 {
                xss[esz + 4 * nes + ie - 1] = xss[esz + 4 * nes + ie - 1] + xss[hpd + 2 + naa + ie - it];
            }
            xss[hpd + 2 + naa + ie - it] = sigfig(xss[hpd + 2 + naa + ie - it], 7, 0);
            xss[esz + 4 * nes + ie - 1] = sigfig(xss[esz + 4 * nes + ie - 1], 7, 0);
        }

        //--fill in the yh block
        let yh = *next;
        xss[ploct + 10 * (itype - 1) + 9] = yh as f64;
        xss[yh] = 0.0;
        *next += 1;
        for j in 1..=fe.nprod {
            if fe.iprod[j] == ipp {
                xss[*next] = fe.mprod[j] as f64;
                *next += 1;
            }
        }
        xss[yh] = (*next - yh - 1) as f64;

    //--continue loop over production types
    }
    fc.len2 = *next - 1;
    if izai <= 1 {
        return;
    }

    //--for incident charged particles,
    //--go back through file 6 and get heating from recoils
    c.findf(matd, 6, 0, nin);
    while c.mfh == 6 {
        c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        if c.mfh == 6 && c.mth > 2 {
            mt = c.mth;
            mtt = 0;
            ir = 0;
            while mtt != mt {
                ir += 1;
                mtt = nint(xss[mtr + ir - 1]);
                k = nint(xss[lsig + ir - 1]) + sig - 1;
                n = nint(xss[k + 1]);
                iaa = nint(xss[k]);
                q = xss[lqr + ir - 1];
            }
            nk = c.n1h;
            lly = 1;
            for _ik in 1..=nk {
                ll = lly;
                c.tab1io(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                izap = nint(c.c1h);
                awp = c.c2h;
                law = c.l2h;
                ll += nw;
                while nb != 0 {
                    c.moreio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                    ll += nw;
                }

                //--compute the heating from this recoil nuclide
                if izap > 2004 {
                    //--law 1
                    if law == 1 {
                        c.tab2io(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                        lep = nint(scr[ll + 3]);
                        ne = nint(scr[ll + 5]);
                        llh = ll;
                        cp_head(&mut scr, llh, ne);
                        lld = llh + 8 + 2 * ne;
                        nrr = 1;
                        npp = 2;
                        for ie in 1..=ne {
                            ll = lld;
                            c.listio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                            ll += nw;
                            while nb != 0 {
                                c.moreio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                                ll += nw;
                            }
                            e = c.c2h;
                            if law != 2 {
                                heat = 0.0;
                                np = nint(scr[lld + 5]);
                                c.terpa(&mut y, e, &mut en, &mut idis, &scr.at(lly), &mut npp, &mut nrr);
                                for ipx in 1..=np {
                                    ep = scr[lld + 4 + 2 * ipx];
                                    g = scr[lld + 5 + 2 * ipx];
                                    if ipx > 1 {
                                        heat = heat + (ep - epl) * gl * (ep + epl) / 2.0;
                                    }
                                    epl = ep;
                                    gl = g;
                                }
                                scr[llh + 6 + 2 * ie] = e;
                                scr[llh + 7 + 2 * ie] = y * heat;
                            }
                        }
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
                            e = xss[esz + ie - 1] * emev;
                            if law == 1 {
                                c.terpa(&mut h, e, &mut en, &mut idis, &scr.at(llh), &mut npp, &mut nrr);
                            } else {
                                amass = awr / awp;
                                h = 2.0 * amass * e / powc(1.0 + amass, 2);
                            }
                            h = (h / emev) * xss[2 + k + ie - iaa] / xss[esz + nes + ie - 1];
                            xss[esz + 4 * nes + ie - 1] = sigfig(xss[esz + 4 * nes + ie - 1] + h, 7, 0);
                        }
                    } else if law == 4 {
                        izarec = izap;
                        awprec = awp;
                        c.findf(matd, 6, mt, nin);
                        c.contio(nin, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
                        nk = c.n1h;
                        lly = 1;
                        llht = lly;
                        llad = llht + 8 + 2 * ne;
                        cp_head(&mut scr, llht, ne);
                        lly = lly + 8 + 2 * ne;
                        ll = lly;
                        c.tab1io(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                        izap = nint(c.c1h);
                        awp = c.c2h;
                        law = c.l2h;
                        aprime = awp / awr;
                        ll += nw;
                        while nb != 0 {
                            c.moreio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                            ll += nw;
                        }
                        c.tab2io(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                        ne = nint(scr[ll + 5]);
                        th = (1.0 + amass) * q / amass;
                        r1 = amass * (amass + 1.0 - aprime) / aprime;
                        r2 = (amass + 1.0 - aprime) / powc(1.0 + amass, 2);
                        betasq = r1 * (1.0 + th / e);
                        if betasq < zero {
                            betasq = 0.0;
                        }
                        gammsq = powc(aprime / (amass + 1.0 - aprime), 2) * betasq;
                        for ie in 1..=ne {
                            c.listio(nin, 0, 0, &mut scr.at(ll), &mut nb, &mut nw);
                            e = scr[ll + 1];
                            ubar = scr[ll + 6];
                            scr[llht + 6 + 2 * ie] = e;
                            scr[llht + 7 + 2 * ie] = e * r2 * (gammsq + 1.0 - 2.0 * ubar * sqrt(gammsq));
                        }
                        nrr = 1;
                        npp = 2;
                        for ie in iaa..=nes {
                            e = xss[esz + ie - 1] * emev;
                            c.terpa(&mut h, e, &mut en, &mut idis, &scr.at(llht), &mut npp, &mut nrr);
                            h = (h / emev) * xss[2 + k + ie - iaa] / xss[esz + nes + ie - 1];
                            xss[esz + 4 * nes + ie - 1] = sigfig(xss[esz + 4 * nes + ie - 1] + h, 7, 0);
                        }
                    } else if law == 6 {
                        let s = format!(" warning: law=6 heating for mt={} recoil neglected", ffmt::i(c.mth, 3));
                        so(c, &s);
                    } else if law == 0 {
                        let strng = format!("no heating info for recoil particle {}", ffmt::i(izap, 5));
                        c.mess("acelcp", &strng, " ");
                    } else {
                        c.mess("acelcp", "unexpected law for recoil", "subsection skipped");
                    }

                //--skip to the next subsection
                } else {
                    skip6a(c, nin, &mut scr.at(1), law);
                }
            }
        }
        c.tosend(nin, 0, 0, &mut scr.at(1));

    //--continue loop over mts
    }

    //--finished
}

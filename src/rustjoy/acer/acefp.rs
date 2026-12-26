//! ACER fast-data plots: `aplots` and its helpers (`aplotr`, `aplopf`,
//! `aplof4`, `aplonu`, `aplodd`, `aplodn`, `aplopp`, `aploxp`, `getl7`)
//! of `acefc.f90`. They write the plot input text for VIEWR.

use super::acecm::{ascle, ascll, fix, mtname};
use super::Acer;
use crate::endf::Ctx;
use crate::farr::RV;
use crate::ffmt;
use crate::fmath::nint;
use crate::util::sigfig;

pub(super) const Q: &str = "'";

pub(super) fn w(c: &mut Ctx, nout: i32, s: &str) {
    c.io.write_line(nout, s);
}

/// `(1p,2e14.6,'/')`
pub(super) fn p2(a: f64, b: f64) -> String {
    format!("{}{}/", ffmt::e1p(a, 14, 6), ffmt::e1p(b, 14, 6))
}

/// `(1p,3e12.3,'/')`
pub(super) fn p3(a: f64, b: f64, d: f64) -> String {
    format!("{}{}{}/", ffmt::e1p(a, 12, 3), ffmt::e1p(b, 12, 3), ffmt::e1p(d, 12, 3))
}

/// `(i,2e12.4,'/')` tag line (no scale factor).
pub(super) fn tagl(head: &str, a: f64, b: f64) -> String {
    format!("{}{}{}/", head, ffmt::e(a, 12, 4), ffmt::e(b, 12, 4))
}

/// The title `hk(1:it)` with `it` the last nonblank (at least 1).
pub(super) fn hkt(hk: &str) -> String {
    let hb = fix(hk, 70);
    let mut it = 1;
    for (i, ch) in hb.bytes().enumerate() {
        if ch != b' ' {
            it = i + 1;
        }
    }
    hb[..it].to_string()
}

/// The page start: `('1',i3,'/')` and the title line `'<hk>'/`.
pub(super) fn page(c: &mut Ctx, nout: i32, iwcol: i32, hk: &str) {
    w(c, nout, &format!("1{}/", ffmt::i(iwcol, 3)));
    w(c, nout, &format!("{Q}<{}>{Q}/", hkt(hk)));
}

/// `'text'/`
pub(super) fn qt(c: &mut Ctx, nout: i32, s: &str) {
    w(c, nout, &format!("{Q}{}{Q}/", s));
}

/// The reaction name of `mtname` with the incident particle letter
/// (`n`, `p`, `d`, `t`, `s` or `a`).
pub(super) fn nname(iverf: i32, mt: i32, izai: i32) -> String {
    let mut b = fix(&mtname(iverf, mt, izai), 10).into_bytes();
    if b[0] == b'(' {
        match izai {
            1 => b[1] = b'n',
            1001 => b[1] = b'p',
            1002 => b[1] = b'd',
            1003 => b[1] = b't',
            2003 => b[1] = b's',
            2004 => b[1] = b'a',
            _ => {}
        }
    }
    String::from_utf8_lossy(&b).into_owned()
}

/// The single-precision constant `1.e-6`.
pub(super) fn sp1em6() -> f64 {
    1.0e-6f32 as f64
}

/// The local state of the UR plots and of the fission and capture
/// locators (saved between the parts of `aplots`).
struct Ur {
    ee: Vec<f64>,
    s0: Vec<f64>,
    s1: Vec<f64>,
    s2: Vec<f64>,
}

impl Acer {
    /// `aplots`: do the standard plots of an ACE file.
    pub fn aplots(&mut self, c: &mut Ctx, xss: &RV, nout: i32, hk: &str) {
        const PLTUMX: usize = 10000;
        let big = 1.0e10f64;
        let ten = 10.0f64;
        let small = 1.0e-12f64;
        let scale = 1.0e6f64;
        let hmin = 1.0e-10f64;
        let zero = 0.0f64;
        let one = 1.0f64;
        let nden = 4000i32;
        let ndf = nden as f64;
        let iverf = c.iverf;
        let f = &self.fc;
        let (nes, esz, gpd, ntr, mtr, lsig, sig, iurpt, izai) =
            (f.nes, f.esz, f.gpd, f.ntr, f.mtr, f.lsig, f.sig, f.iurpt, f.izai);
        let (nu, nr, ndnf, ntype) = (f.nu, f.nr, f.ndnf, f.ntype);
        let x = |k: i32| nint(xss[k]);
        let o = nout;

        //--colored pages
        let ipcol = 2;
        let iwcol = 3;

        let mut k: i32 = 0;
        let mut kf: i32 = 0;
        let mut kc: i32 = 0;
        let mut iif: i32 = 0;
        let mut iic: i32 = 0;
        let mut mtl: i32 = 0;
        let mut u = Ur {
            ee: vec![0.0; PLTUMX + 1],
            s0: vec![0.0; PLTUMX + 1],
            s1: vec![0.0; PLTUMX + 1],
            s2: vec![0.0; PLTUMX + 1],
        };
        let (mut major, mut minor) = (0i32, 0i32);

        //--start the viewr input text
        c.openz(nout, 1);
        w(c, o, &format!("1 2 .30{}/", ffmt::i(ipcol, 3)));

        //--plot log-log total, absorption, elastic, and gamma production
        let mut xmin = big;
        let mut xmax = 0.0;
        let mut ymin = big;
        let mut ymax = -big;
        for i in 1..=nes {
            let e = xss[esz - 1 + i];
            let tot = xss[esz + nes - 1 + i];
            let abso = xss[esz + 2 * nes - 1 + i];
            let elas = xss[esz + 3 * nes - 1 + i];
            if e < xmin {
                xmin = e;
            }
            if e > xmax {
                xmax = e;
            }
            for v in [tot, abso, elas] {
                if v < ymin {
                    ymin = v;
                }
                if v > ymax {
                    ymax = v;
                }
            }
            if gpd != 0 {
                let gprod = xss[gpd - 1 + i];
                if gprod < ymin {
                    ymin = gprod;
                }
                if gprod > ymax {
                    ymax = gprod;
                }
            }
        }
        ascll(&mut xmin, &mut xmax, true);
        if ymin < ymax / scale {
            ymin = ymax / scale;
        }
        ascll(&mut ymin, &mut ymax, true);
        page(c, o, iwcol, hk);
        qt(c, o, "<p>rincipal cross sections");
        let xtag = 5.0 * xmin;
        let ytag = 7.0 * crate::fmath::log10(ymin) / 10.0 + 3.0 * crate::fmath::log10(ymax) / 10.0;
        let ytag = crate::fmath::pow(ten, ytag);
        w(c, o, &tagl("4 0 2 1", xtag, ytag));
        w(c, o, &p3(xmin, xmax, one));
        qt(c, o, "<e>nergy (<m>e<v>)");
        w(c, o, &p3(ymin, ymax, one));
        qt(c, o, "<c>ross section (barns)");
        w(c, o, "/");
        w(c, o, "/");
        let thin = crate::fmath::pow(ten, crate::fmath::log10(xmax / xmin) / ndf);
        let curve = |c: &mut Ctx, col: usize| {
            let mut xlast = small;
            for i in 1..=nes {
                let e = xss[esz - 1 + i];
                let mut v = if col == 9 { xss[gpd - 1 + i] } else { xss[esz + col as i32 * nes - 1 + i] };
                if v < ymin {
                    v = ymin;
                }
                if nes <= nden || e >= thin * xlast {
                    w(c, o, &p2(e, v));
                    xlast = e;
                }
            }
            w(c, o, "/");
        };
        qt(c, o, "total");
        w(c, o, "0/");
        curve(c, 1);
        w(c, o, "2/");
        w(c, o, "/");
        w(c, o, "0 0 0 3/");
        qt(c, o, "absorption");
        w(c, o, "0/");
        curve(c, 2);
        w(c, o, "3/");
        w(c, o, "/");
        w(c, o, "0 0 0 2/");
        qt(c, o, "elastic");
        w(c, o, "0/");
        curve(c, 3);
        if gpd != 0 {
            w(c, o, "4/");
            w(c, o, "/");
            w(c, o, "0 0 0 1/");
            qt(c, o, "gamma production");
            w(c, o, "0/");
            curve(c, 9);
        }

        //--plot expanded resonance data for total, then for fission
        //--and capture
        for pass in 0..2 {
            if nes < 1500 {
                break;
            }
            let maxii = if pass == 0 { 120 } else { 100 };
            let mut idone = 0;
            let mut e1 = xss[esz];
            let mut ii1 = 1;
            while idone == 0 {
                let mut ii2 = ii1;
                while idone == 0 {
                    ii2 = ii1;
                    let mut e2 = 10.0 * e1;
                    let iil = nint(crate::fmath::log10(e2));
                    e2 = ten.powi(iil);
                    while ii2 < nes && xss[esz + ii2 - 1] < e2 + small * e2 {
                        ii2 += 1;
                    }
                    if ii2 - ii1 > maxii {
                        idone = 1;
                    }
                    if ii2 >= nes {
                        idone = 2;
                    }
                    ii2 -= 1;
                    if idone == 0 {
                        e1 = e2;
                        ii1 = ii2;
                    }
                }
                if idone == 1 {
                    let e2 = xss[esz - 1 + ii2];
                    let nn = ii2 - ii1 + 1;
                    let mut nnf = 0;
                    if pass == 1 {
                        for i in 1..=ntr {
                            let mt = x(mtr + i - 1);
                            if mt == 18 || mt == 19 {
                                kf = nint(xss[lsig + i - 1] + sig as f64 - 1.0);
                                nnf = x(kf + 1);
                                iif = x(kf);
                            } else if mt == 102 {
                                kc = nint(xss[lsig + i - 1] + sig as f64 - 1.0);
                                iic = x(kc);
                            }
                        }
                    }
                    let mut xmin = big;
                    let mut xmax = small;
                    let mut ymin = big;
                    let mut ymax = small;
                    let mut nofiss = 1;
                    for i in ii1..=ii2 {
                        let e = xss[esz - 1 + i];
                        if e < xmin {
                            xmin = e;
                        }
                        if e > xmax {
                            xmax = e;
                        }
                        let mut vs = Vec::new();
                        if pass == 0 {
                            vs.push(xss[esz + nes - 1 + i]);
                        } else {
                            let mut fiss = 0.0;
                            if nnf > 0 && i >= iif {
                                fiss = xss[kf + 2 + i - iif];
                            }
                            if fiss > zero {
                                nofiss = 0;
                            }
                            vs.push(fiss);
                            vs.push(xss[kc + 2 + i - iic]);
                        }
                        for v in vs {
                            if v > zero && v < ymin {
                                ymin = v;
                            }
                            if v > zero && v > ymax {
                                ymax = v;
                            }
                        }
                    }
                    ascll(&mut xmin, &mut xmax, true);
                    if ymin < ymax / scale {
                        ymin = ymax / scale;
                    }
                    ascll(&mut ymin, &mut ymax, true);
                    page(c, o, iwcol, hk);
                    if pass == 0 {
                        qt(c, o, "resonance total cross section");
                    } else {
                        qt(c, o, "resonance absorption cross sections");
                    }
                    w(c, o, "4 0 2 1/");
                    w(c, o, &p3(xmin, xmax, one));
                    qt(c, o, "<e>nergy (<m>e<v>)");
                    w(c, o, &p3(ymin, ymax, one));
                    qt(c, o, "<c>ross section (barns)");
                    w(c, o, "/");
                    w(c, o, "/");
                    qt(c, o, if pass == 0 { "total" } else { "capture" });
                    w(c, o, "0/");
                    let thin = crate::fmath::pow(ten, crate::fmath::log10(xmax / xmin) / ndf);
                    let mut xlast = small;
                    for i in ii1..=ii2 {
                        let e = xss[esz - 1 + i];
                        if nn <= nden || e >= thin * xlast {
                            let mut v = if pass == 0 { xss[esz + nes - 1 + i] } else { xss[kc + 2 + i - iic] };
                            if v < ymin {
                                v = ymin;
                            }
                            w(c, o, &p2(e, v));
                            xlast = e;
                        }
                    }
                    w(c, o, "/");
                    if pass == 1 && nofiss != 1 {
                        w(c, o, "2/");
                        w(c, o, "/");
                        w(c, o, "0 0 1/");
                        qt(c, o, "fission");
                        w(c, o, "0/");
                        let mut xlast = small;
                        for i in ii1..=ii2 {
                            let e = xss[esz - 1 + i];
                            if nn <= nden || e >= thin * xlast {
                                let mut fiss = 0.0;
                                if i >= iif {
                                    fiss = xss[kf + 2 + i - iif];
                                }
                                if fiss < ymin {
                                    fiss = ymin;
                                }
                                w(c, o, &p2(e, fiss));
                                xlast = e;
                            }
                        }
                        w(c, o, "/");
                    }
                    if ii2 < nes - 200 && e2 < ten {
                        e1 = e2;
                        ii1 = ii2;
                        idone = 0;
                    }
                }
            }
        }

        //--plot ur cross sections
        if iurpt != 0 {
            let nure = x(iurpt);
            if nure as usize > PLTUMX {
                let strng = format!("1need to redefine pltumx to{}", ffmt::i(nure, 5));
                c.error("aplots", &strng, "");
            }
            let intunr = x(iurpt + 2);
            let nurb = x(iurpt + 1);
            let lssf = x(iurpt + 5);
            // part 1 total, 2 elastic, 3 fission, 4 capture
            for part in 1..=4 {
                let mut xmin;
                let mut xmax;
                let mut ymin = 1.0e10f64;
                let mut ymax = 0.0f64;
                let nunu;
                if lssf == 0 {
                    xmin = 1.0e10;
                    xmax = 0.0;
                    for ie in 1..=nure {
                        let iu = ie as usize;
                        u.ee[iu] = xss[iurpt + 5 + ie].abs();
                        if u.ee[iu] > xmax {
                            xmax = u.ee[iu];
                        }
                        if u.ee[iu] < xmin {
                            xmin = u.ee[iu];
                        }
                        u.s0[iu] = 0.0;
                        u.s1[iu] = 0.0;
                        u.s2[iu] = 0.0;
                        let mut f1 = 0.0;
                        let mut f2 = 0.0;
                        let mut cl = 0.0;
                        let ll = iurpt + 5 + nure + (ie - 1) * 6 * nurb;
                        for ib in 1..=nurb {
                            let dp = xss[ll + ib] - cl;
                            let sv = xss[ll + part * nurb + ib];
                            let pt = xss[ll + nurb + ib];
                            u.s0[iu] = u.s0[iu] + dp * sv;
                            u.s1[iu] = u.s1[iu] + dp * sv / (100.0 + pt);
                            u.s2[iu] = u.s2[iu] + dp * sv / (1.0 + pt);
                            f1 = f1 + dp / (100.0 + pt);
                            f2 = f2 + dp / (1.0 + pt);
                            cl = xss[ll + ib];
                        }
                        u.s1[iu] = u.s1[iu] / f1;
                        u.s2[iu] = u.s2[iu] / f2;
                        let (s0, s1, s2) = (u.s0[iu], u.s1[iu], u.s2[iu]);
                        if s0 > ymax {
                            ymax = s0;
                        }
                        if s1 > ymax {
                            ymax = s1;
                        }
                        if s2 > ymax {
                            ymax = if part == 1 { s1 } else { s2 };
                        }
                        if s0 < ymin {
                            ymin = s0;
                        }
                        if s1 < ymin {
                            ymin = s1;
                        }
                        if s2 < ymin {
                            ymin = s2;
                        }
                    }
                    nunu = nure;
                } else {
                    xmin = xss[iurpt + 5 + 1].abs();
                    xmax = xss[iurpt + 5 + nure].abs();
                    let mut nnf = 0;
                    if part == 3 {
                        for i in 1..=ntr {
                            let mt = x(mtr - 1 + i);
                            if mt == 18 || mt == 19 {
                                kf = nint(xss[lsig - 1 + i] + sig as f64 - 1.0);
                                nnf = x(kf + 1);
                                iif = x(kf);
                            }
                        }
                    } else if part == 4 {
                        for i in 1..=ntr {
                            let mt = x(mtr - 1 + i);
                            if mt == 102 {
                                kc = nint(xss[lsig - 1 + i] + sig as f64 - 1.0);
                                iic = x(kc);
                            }
                        }
                    }
                    let mut ie: i32 = 0;
                    for i in 1..=nes {
                        let e = xss[esz - 1 + i];
                        if e < xmin || e >= xmax {
                            continue;
                        }
                        ie += 1;
                        if part == 1 && ie as usize > PLTUMX {
                            continue;
                        }
                        let iu = ie as usize;
                        u.ee[iu] = e;
                        let tot = xss[esz + nes - 1 + i];
                        let sx = match part {
                            1 => tot,
                            2 => xss[esz + 3 * nes - 1 + i],
                            3 => {
                                let mut fiss = 0.0;
                                if nnf > 0 && i >= iif {
                                    fiss = xss[kf + 2 + i - iif];
                                }
                                fiss
                            }
                            _ => xss[kc + 2 + i - iic],
                        };
                        u.s0[iu] = sx;
                        for ii in 1..=nure - 1 {
                            let e1 = xss[iurpt + 5 + ii].abs();
                            let e2 = xss[iurpt + 5 + ii + 1].abs();
                            if e < e1 || e >= e2 {
                                continue;
                            }
                            let kk = iurpt + 5 + nure + (ii - 1) * 6 * nurb;
                            let ll = iurpt + 5 + nure + ii * 6 * nurb;
                            u.s1[iu] = 0.0;
                            u.s2[iu] = 0.0;
                            let mut f1 = 0.0;
                            let mut f2 = 0.0;
                            let mut c1 = 0.0;
                            let mut c2 = 0.0;
                            for j in 1..=nurb {
                                let mut dp = 0.0;
                                let mut pp = 0.0;
                                c.terp1(e1, xss[kk + j] - c1, e2, xss[ll + j] - c2, e, &mut dp, intunr);
                                c.terp1(e1, xss[kk + nurb + j], e2, xss[ll + nurb + j], e, &mut pp, intunr);
                                if part == 1 {
                                    u.s1[iu] = u.s1[iu] + dp * pp * tot / (100.0 + pp * tot);
                                    u.s2[iu] = u.s2[iu] + dp * pp * tot / (1.0 + pp * tot);
                                } else {
                                    let mut pe = 0.0;
                                    c.terp1(
                                        e1,
                                        xss[kk + part * nurb + j],
                                        e2,
                                        xss[ll + part * nurb + j],
                                        e,
                                        &mut pe,
                                        intunr,
                                    );
                                    u.s1[iu] = u.s1[iu] + dp * pe * sx / (100.0 + pp * tot);
                                    u.s2[iu] = u.s2[iu] + dp * pe * sx / (1.0 + pp * tot);
                                }
                                f1 = f1 + dp / (100.0 + pp * tot);
                                f2 = f2 + dp / (1.0 + pp * tot);
                                c1 = xss[kk + j];
                                c2 = xss[ll + j];
                            }
                            u.s1[iu] = u.s1[iu] / f1;
                            u.s2[iu] = u.s2[iu] / f2;
                            for v in [u.s0[iu], u.s1[iu], u.s2[iu]] {
                                if v > ymax {
                                    ymax = v;
                                }
                                if v < ymin {
                                    ymin = v;
                                }
                            }
                        }
                    }
                    if part == 1 && ie as usize > PLTUMX {
                        let strng = format!("2need to redefine pltumx to{}", ffmt::i(ie, 5));
                        c.error("aplots", &strng, "");
                    }
                    nunu = ie;
                }
                if part == 3 && ymax <= zero {
                    continue;
                }
                ymax = ymax + ymax / 10.0;
                if ymin < ymax / 1000.0 {
                    ymin = ymax / 1000.0;
                }
                ascll(&mut xmin, &mut xmax, true);
                ascll(&mut ymin, &mut ymax, true);
                page(c, o, iwcol, hk);
                qt(
                    c,
                    o,
                    match part {
                        1 => "UR total cross section",
                        2 => "UR elastic cross section",
                        3 => "UR fission cross section",
                        _ => "UR capture cross section",
                    },
                );
                w(c, o, "4 0 2 1/");
                w(c, o, &p3(xmin, xmax, one));
                qt(c, o, "<e>nergy (<m>e<v>)");
                w(c, o, &p3(ymin, ymax, one));
                qt(c, o, "<c>ross section (barns)");
                w(c, o, "/");
                w(c, o, "/");
                qt(c, o, "Inf. Dil.");
                w(c, o, "0/");
                for ie in 1..=nunu as usize {
                    w(c, o, &p2(u.ee[ie], u.s0[ie]));
                }
                w(c, o, "/");
                w(c, o, "2/");
                w(c, o, "/");
                w(c, o, "0 0 0 1/");
                qt(c, o, "100 b");
                w(c, o, "0/");
                for ie in 1..=nunu as usize {
                    w(c, o, &p2(u.ee[ie], u.s1[ie]));
                }
                w(c, o, "/");
                w(c, o, "3/");
                w(c, o, "/");
                w(c, o, "0 0 0 2/");
                qt(c, o, "1 b");
                w(c, o, "0/");
                for ie in 1..=nunu as usize {
                    w(c, o, &p2(u.ee[ie], u.s2[ie]));
                }
                w(c, o, "/");
            }
        }

        //--plot log-log heating per reaction, then damage
        for pass in 0..2 {
            let mut xmin = big;
            let mut xmax = 0.0;
            let mut ymin = big;
            let mut ymax = -big;
            let mut n = nes;
            let mut iaa = esz;
            let mut kd = esz + 4 * nes - 2;
            if pass == 1 {
                n = 0;
                for i in 1..=ntr {
                    let mt = x(mtr + i - 1);
                    if mt == 444 {
                        k = nint(xss[lsig + i - 1] + sig as f64 - 1.0);
                        n = x(k + 1);
                        iaa = x(k);
                    }
                }
                if n == 0 {
                    continue;
                }
                kd = k;
            }
            for i in 1..=n {
                let e = xss[iaa + i - 1];
                let mut v = xss[kd + 2 + i - 1];
                if v < hmin {
                    v = hmin;
                }
                if e < xmin {
                    xmin = e;
                }
                if e > xmax {
                    xmax = e;
                }
                if v < ymin {
                    ymin = v;
                }
                if v > ymax {
                    ymax = v;
                }
            }
            if ymax > ymin {
                ascll(&mut xmin, &mut xmax, true);
                if ymin < ymax / scale {
                    ymin = ymax / scale;
                }
                ascll(&mut ymin, &mut ymax, true);
                page(c, o, iwcol, hk);
                qt(c, o, if pass == 0 { "<h>eating" } else { "<d>amage" });
                w(c, o, "4 0 2 1/");
                w(c, o, &p3(xmin, xmax, one));
                qt(c, o, "<e>nergy (<m>e<v>)");
                w(c, o, &p3(ymin, ymax, one));
                qt(c, o, if pass == 0 { "<h>eating (<m>e<v>/reaction)" } else { "<d>amage (<m>e<v>-barns)" });
                w(c, o, "/");
                w(c, o, "/");
                qt(c, o, if pass == 0 { "heating" } else { "damage" });
                w(c, o, "0/");
                let thin = crate::fmath::pow(ten, crate::fmath::log10(xmax / xmin) / ndf);
                let mut xlast = small;
                for i in 1..=n {
                    let e = xss[iaa + i - 1];
                    if nes <= nden || e >= thin * xlast {
                        let mut v = xss[kd + 2 + i - 1];
                        if v < hmin {
                            v = hmin;
                        }
                        if v < ymin {
                            v = ymin;
                        }
                        w(c, o, &p2(e, v));
                        xlast = e;
                    }
                }
                w(c, o, "/");
            }
        }

        //--plot log-log non-threshold reactions
        let nonthr = |mt: i32, nlev: i32, mtlast: i32, iaa: i32| -> bool {
            !(nlev == 5 || mt <= mtlast || mt > 207 || xss[iaa] > sp1em6())
        };
        let mut mtlast = 0;
        let mut nlev = 1;
        while nlev > 0 {
            let mut xmin = 1000.0;
            let mut xmax = 0.0;
            let mut ymin = 1000.0;
            let mut ymax = 0.0;
            nlev = 0;
            for i in 1..=ntr {
                let mt = x(mtr + i - 1);
                let k = nint(xss[lsig + i - 1] + sig as f64 - 1.0);
                let n = x(k + 1);
                let iaa = x(k);
                if nonthr(mt, nlev, mtlast, iaa) {
                    nlev += 1;
                    for j in 1..=n {
                        let xx = xss[iaa + j - 1];
                        let y = xss[k + 2 + j - 1];
                        if y != zero || j <= 1 {
                            if xx < xmin {
                                xmin = xx;
                            }
                            if xx > xmax {
                                xmax = xx;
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
            }
            if nlev != 0 {
                ascll(&mut xmin, &mut xmax, true);
                if ymin < ymax / scale {
                    ymin = ymax / scale;
                }
                ascll(&mut ymin, &mut ymax, true);
                let thin = crate::fmath::pow(ten, crate::fmath::log10(xmax / xmin) / ndf);
                page(c, o, iwcol, hk);
                qt(c, o, "<n>on-threshold reactions");
                w(c, o, "4 0 2 1/");
                w(c, o, &p3(xmin, xmax, one));
                qt(c, o, "<e>nergy (<m>e<v>)");
                w(c, o, &p3(ymin, ymax, one));
                qt(c, o, "<c>ross section (barns)");
                w(c, o, "/");
                nlev = 0;
                for i in 1..=ntr {
                    let mt = x(mtr + i - 1);
                    let k = nint(xss[lsig + i - 1] + sig as f64 - 1.0);
                    let n = x(k + 1);
                    let iaa = x(k);
                    if nonthr(mt, nlev, mtlast, iaa) {
                        mtl = mt;
                        nlev += 1;
                        if nlev > 1 {
                            w(c, o, &format!("{}/", ffmt::i(nlev, 2)));
                            w(c, o, "/");
                        }
                        let icurv = (nlev - 1) % 5;
                        w(c, o, &format!("0 0 0{}/", ffmt::i(icurv, 2)));
                        let name = nname(iverf, mt, izai);
                        qt(c, o, &name);
                        w(c, o, "0/");
                        let mut xlast = small;
                        for j in 1..=n {
                            let xx = xss[iaa + j - 1];
                            let mut y = xss[k + 2 + j - 1];
                            if y < ymin {
                                y = ymin;
                            }
                            if n <= nden || xx >= thin * xlast {
                                w(c, o, &p2(xx, y));
                                xlast = xx;
                            }
                        }
                        w(c, o, "/");
                    }
                }
                mtlast = mtl;
            }
        }

        //--plot lin-lin total, absorption, elastic, and gamma production
        let mut xmin = big;
        let mut xmax = 0.0;
        let mut ymin = big;
        let mut ymax = -big;
        for i in 1..=nes {
            let e = xss[esz - 1 + i];
            if e > 2.0 {
                let tot = xss[esz + nes - 1 + i];
                let abso = xss[esz + 2 * nes - 1 + i];
                let elas = xss[esz + 3 * nes - 1 + i];
                if e < xmin {
                    xmin = e;
                }
                if e > xmax {
                    xmax = e;
                }
                for v in [tot, abso, elas] {
                    if v < ymin {
                        ymin = v;
                    }
                    if v > ymax {
                        ymax = v;
                    }
                }
                if gpd != 0 {
                    let gprod = xss[gpd - 1 + i];
                    if gprod < ymin {
                        ymin = gprod;
                    }
                    if gprod > ymax {
                        ymax = gprod;
                    }
                }
            }
        }
        let _ = ymin;
        ymin = 0.0;
        ascle(4, &mut xmin, &mut xmax, &mut major, &mut minor);
        let xstep = (xmax - xmin) / major as f64;
        ascle(4, &mut ymin, &mut ymax, &mut major, &mut minor);
        let ystep = (ymax - ymin) / major as f64;
        page(c, o, iwcol, hk);
        qt(c, o, "<p>rincipal cross sections");
        let xtag = 35.0 * xmin / 100.0 + 65.0 * xmax / 100.0;
        let ytag = ymin / 10.0 + 9.0 * ymax / 10.0;
        w(c, o, &tagl("1 0 2 1", xtag, ytag));
        w(c, o, &p3(xmin, xmax, xstep));
        qt(c, o, "<e>nergy (<m>e<v>)");
        w(c, o, &p3(ymin, ymax, ystep));
        qt(c, o, "<c>ross section (barns)");
        w(c, o, "/");
        w(c, o, "/");
        let thin = (xmax - xmin) / ndf;
        // col: 1 total, 2 absorption, 3 elastic, 9 gamma production
        let lcurve = |c: &mut Ctx, col: i32| {
            let test = if col == 1 { 1.0 / 5.0 } else { 1.0 / 10.0 };
            let mut xlast = small;
            for i in 1..=nes {
                let e = xss[esz - 1 + i];
                if e >= test {
                    let last = col != 9 && i == nes;
                    if nes <= nden || last || e >= xlast + thin {
                        let v = if col == 9 { xss[gpd - 1 + i] } else { xss[esz + col * nes - 1 + i] };
                        w(c, o, &p2(e, v));
                        xlast = e;
                    }
                }
            }
            w(c, o, "/");
        };
        qt(c, o, "total");
        w(c, o, "0/");
        lcurve(c, 1);
        w(c, o, "2/");
        w(c, o, "/");
        w(c, o, "0 0 0 3/");
        qt(c, o, "absorption");
        w(c, o, "0/");
        lcurve(c, 2);
        w(c, o, "3/");
        w(c, o, "/");
        w(c, o, "0 0 0 2/");
        qt(c, o, "elastic");
        w(c, o, "0/");
        lcurve(c, 3);
        if gpd != 0 {
            w(c, o, "4/");
            w(c, o, "/");
            w(c, o, "0 0 0 1/");
            qt(c, o, "gamma production");
            w(c, o, "0/");
            lcurve(c, 9);
        }

        //--plot lin-lin heating per reaction, then damage
        for pass in 0..2 {
            let mut xmin = big;
            let mut xmax = 0.0;
            let mut ymin = big;
            let mut ymax = -big;
            let mut n = nes;
            let mut iaa = esz;
            let mut kd = esz + 4 * nes - 2;
            if pass == 1 {
                n = 0;
                for i in 1..=ntr {
                    let mt = x(mtr + i - 1);
                    if mt == 444 {
                        k = nint(xss[lsig + i - 1] + sig as f64 - 1.0);
                        n = x(k + 1);
                        iaa = x(k);
                    }
                }
                if n == 0 {
                    continue;
                }
                kd = k;
            }
            let test = 1.0 / 5.0;
            for i in 1..=n {
                let e = xss[iaa + i - 1];
                if pass == 0 {
                    let heat = xss[kd + 2 + i - 1];
                    if e < xmin {
                        xmin = e;
                    }
                    if e > xmax {
                        xmax = e;
                    }
                    if heat < ymin {
                        ymin = heat;
                    }
                    if heat > ymax && e > one {
                        ymax = heat;
                    }
                } else if e >= test {
                    let mut dam = xss[kd + 2 + i - 1];
                    if dam < hmin {
                        dam = hmin;
                    }
                    if e < xmin {
                        xmin = e;
                    }
                    if e > xmax {
                        xmax = e;
                    }
                    if dam < ymin {
                        ymin = dam;
                    }
                    if dam > ymax && e > 1.0 {
                        ymax = dam;
                    }
                }
            }
            if ymin != zero || ymax != zero {
                ascle(4, &mut xmin, &mut xmax, &mut major, &mut minor);
                let xstep = (xmax - xmin) / major as f64;
                ascle(4, &mut ymin, &mut ymax, &mut major, &mut minor);
                let ystep = (ymax - ymin) / major as f64;
                page(c, o, iwcol, hk);
                qt(c, o, if pass == 0 { "<h>eating" } else { "<d>amage" });
                w(c, o, "1 0 2 1/");
                w(c, o, &p3(xmin, xmax, xstep));
                qt(c, o, "<e>nergy (<m>e<v>)");
                w(c, o, &p3(ymin, ymax, ystep));
                qt(c, o, if pass == 0 { "<h>eating (<m>e<v>/reaction)" } else { "<d>amage (<m>e<v>-barns)" });
                w(c, o, "/");
                w(c, o, "/");
                qt(c, o, if pass == 0 { "heating" } else { "damage" });
                w(c, o, "0/");
                let thin = (xmax - xmin) / ndf;
                let mut xlast = small;
                for i in 1..=n {
                    let e = xss[iaa + i - 1];
                    if e >= test {
                        if nes <= nden || e >= xlast + thin || i == nes {
                            let mut v = xss[kd + 2 + i - 1];
                            if pass == 1 && v < hmin {
                                v = hmin;
                            }
                            w(c, o, &p2(e, v));
                            xlast = e;
                        }
                    }
                }
                w(c, o, "/");
            }
        }

        //--plot lin-log non-threshold reactions
        let mut mtlast = 0;
        let mut idone = 0;
        while idone == 0 {
            let mut xmin = 1000.0;
            let mut xmax = 0.0;
            let mut ymin = 1000.0;
            let mut ymax = 0.0;
            let mut nlev = 0;
            let test = 1.0 / 5.0;
            for i in 1..=ntr {
                let mt = x(mtr + i - 1);
                let k = nint(xss[lsig + i - 1] + sig as f64 - 1.0);
                let n = x(k + 1);
                let iaa = x(k);
                if nonthr(mt, nlev, mtlast, iaa) {
                    nlev += 1;
                    for j in 1..=n {
                        let xx = xss[iaa + j - 1];
                        let y = xss[k + 2 + j - 1];
                        if !(xx < test || (y == zero && j > 1)) {
                            if xx < xmin {
                                xmin = xx;
                            }
                            if xx > xmax {
                                xmax = xx;
                            }
                            if y < ymin {
                                ymin = y;
                            }
                            if y > ymax && xx > one {
                                ymax = y;
                            }
                        }
                    }
                }
            }
            if nlev == 0 || ymax == zero {
                idone = 1;
            } else {
                ascle(4, &mut xmin, &mut xmax, &mut major, &mut minor);
                let xstep = (xmax - xmin) / major as f64;
                ascll(&mut ymin, &mut ymax, true);
                if ymax == ymin {
                    idone = 1;
                } else {
                    let thin = (xmax - xmin) / ndf;
                    page(c, o, iwcol, hk);
                    qt(c, o, "<n>on-threshold reactions");
                    w(c, o, "2 0 2 1/");
                    w(c, o, &p3(xmin, xmax, xstep));
                    qt(c, o, "<e>nergy (<m>e<v>)");
                    w(c, o, &p3(ymin, ymax, one));
                    qt(c, o, "<c>ross section (barns)");
                    w(c, o, "/");
                    nlev = 0;
                    for i in 1..=ntr {
                        let mt = x(mtr + i - 1);
                        let k = nint(xss[lsig + i - 1] + sig as f64 - 1.0);
                        let n = x(k + 1);
                        let iaa = x(k);
                        if nonthr(mt, nlev, mtlast, iaa) {
                            mtl = mt;
                            nlev += 1;
                            if nlev > 1 {
                                w(c, o, &format!("{}/", ffmt::i(nlev, 2)));
                                w(c, o, "/");
                            }
                            let icurv = (nlev - 1) % 5;
                            w(c, o, &format!("0 0 0{}/", ffmt::i(icurv, 2)));
                            let name = nname(iverf, mt, izai);
                            qt(c, o, &name);
                            w(c, o, "0/");
                            let mut xlast = small;
                            for j in 1..=n {
                                let xx = xss[iaa + j - 1];
                                if xx >= test {
                                    if n <= nden || xx >= xlast + thin || j == n {
                                        let mut y = xss[k + 2 + j - 1];
                                        if y < ymin {
                                            y = ymin;
                                        }
                                        w(c, o, &p2(xx, y));
                                        xlast = xx;
                                    }
                                }
                            }
                            w(c, o, "/");
                        }
                    }
                    mtlast = mtl;
                }
            }
        }

        //--threshold reactions, higher fission, angular distributions
        self.aplotr(c, xss, nout, iwcol, hk);
        self.aplopf(c, xss, nout, iwcol, hk);
        self.aplof4(c, xss, nout, iwcol, hk);
        if nu > 0 {
            self.aplonu(c, xss, nout, iwcol, hk);
        }
        if nr != 0 {
            self.aplodd(c, xss, nout, iwcol, hk);
        }
        if ndnf > 0 {
            self.aplodn(c, xss, nout, iwcol, hk);
        }
        self.aplopp(c, xss, nout, iwcol, hk);
        if ntype > 0 {
            self.aploxp(c, xss, nout, iwcol, hk);
        }

        //--end the plotr input text
        w(c, o, "99/");
        w(c, o, "stop");
    }
}

/// The `hk(1:it)` of `aplof4`, where `it` starts at 0 (an empty title
/// when `hk` is blank).
fn hkt0(hk: &str) -> String {
    let hb = fix(hk, 70);
    let mut it = 0;
    for (i, ch) in hb.bytes().enumerate() {
        if ch != b' ' {
            it = i + 1;
        }
    }
    hb[..it].to_string()
}

/// The page head of a 2D plot with curves: limits, axis labels and
/// the empty legend line.
#[allow(clippy::too_many_arguments)]
fn axes(c: &mut Ctx, o: i32, head: &str, x: (f64, f64, f64), xl: &str, y: (f64, f64, f64), yl: &str) {
    w(c, o, head);
    w(c, o, &p3(x.0, x.1, x.2));
    qt(c, o, xl);
    w(c, o, &p3(y.0, y.1, y.2));
    qt(c, o, yl);
    w(c, o, "/");
}

/// The curve head: `n/` and `/` for curves after the first, then the
/// curve style `0 0 0 icurv/`.
fn curve_head(c: &mut Ctx, o: i32, nlev: i32) {
    if nlev > 1 {
        w(c, o, &format!("{}/", ffmt::i(nlev, 2)));
        w(c, o, "/");
    }
    let icurv = (nlev - 1) % 5;
    w(c, o, &format!("0 0 0{}/", ffmt::i(icurv, 2)));
}

/// The emission title of `aplodd`.
fn emission(c: &mut Ctx, o: i32, izai: i32, name: &str) {
    let t = match izai {
        1 => "<n>eutron",
        1001 => "<p>roton",
        1002 => "<d>euteron",
        1003 => "<t>riton",
        2003 => "<H>e-3",
        2004 => "<a>lpha",
        _ => return,
    };
    qt(c, o, &format!("{} emission for {}", t, name));
}

/// The head of a 3D energy-distribution page (`aplodd`, `aplopp`,
/// `aploxp`) after the title lines.
#[allow(clippy::too_many_arguments)]
fn head3d(c: &mut Ctx, o: i32, x: (f64, f64, f64), xl: &str, y: (f64, f64, f64), yl: &str, z: (f64, f64)) {
    w(c, o, "-1 2/");
    w(c, o, &p3(x.0, x.1, x.2));
    qt(c, o, xl);
    w(c, o, &p3(y.0, y.1, y.2));
    qt(c, o, yl);
    w(c, o, &p3(z.0, z.1, 1.0));
    qt(c, o, "<p>rob/<m>e<v>");
    w(c, o, "/");
    w(c, o, "/");
    w(c, o, "1/");
}

/// `(1p,e14.6,'/')`
fn p1(a: f64) -> String {
    format!("{}/", ffmt::e1p(a, 14, 6))
}

/// `getl7`: the isotropic part `f0` of a law 7 (law 67) distribution
/// at `ep`, and the next grid value `epnext` (`1.e10` at the end). A
/// call with `ep<0` starts the grid (and sets `ep`). `a7(i)` is
/// `xss(dlw+i-1)`.
fn getl7(c: &Ctx, xss: &RV, dlw: i32, ep: &mut f64, epnext: &mut f64, loci: i32, f0: &mut f64) {
    let emax = 1.0e10f64;
    let one = 1.0f64;
    let a7 = |i: i32| xss[dlw + i - 1];
    if *ep < 0.0 {
        let nmu = nint(a7(loci + 1));
        let locmu = loci + 2;
        *epnext = emax;
        for imu in 1..=nmu {
            let locimu = nint(a7(locmu + nmu + imu - 1));
            *ep = a7(locimu + 2);
            if *ep < *epnext {
                *epnext = *ep;
            }
        }
        return;
    }
    let intmu = nint(a7(loci));
    let nmu = nint(a7(loci + 1));
    let locmu = loci + 2;
    *epnext = emax;
    *f0 = 0.0;
    let mut ulast = 0.0;
    let mut flast = 0.0;
    let mut inow = 0;
    let (mut ep1, mut ep2) = (0.0, 0.0);
    for imu in 1..=nmu {
        let u = a7(locmu + imu - 1);
        let locimu = nint(a7(locmu + nmu + imu - 1));
        let intep = nint(a7(locimu));
        let npep = nint(a7(locimu + 1));
        let mut iep = 0;
        let mut idone = 0;
        while iep < npep && idone == 0 {
            iep += 1;
            inow = locimu + 1 + iep;
            ep1 = a7(inow);
            ep2 = a7(inow + 1);
            if *ep >= ep1 && *ep < ep2 {
                idone = 1;
            }
        }
        let mut f = 0.0;
        if *ep >= ep2 {
            f = a7(inow + 1 + npep);
        } else {
            c.terp1(ep1, a7(inow + npep), ep2, a7(inow + 1 + npep), *ep, &mut f, intep);
            let mut epn = ep2;
            let fact1 = one - one / 10000.0;
            let fact2 = one - 2.0 * one / 10000.0;
            if intep == 1 && *ep < fact2 * ep2 {
                epn = fact1 * ep2;
            }
            if epn < *epnext {
                *epnext = epn;
            }
        }
        if intmu == 1 && imu > 1 {
            *f0 = *f0 + flast * (u - ulast);
        }
        if intmu == 2 && imu > 1 {
            *f0 = *f0 + (f + flast) * (u - ulast) / 2.0;
        }
        ulast = u;
        flast = f;
    }
}

/// The perspective plot of a tabulated angular distribution (`aplof4`
/// and `aploxp`): `na` and `nb` locate the energies and locators, `and`
/// is the block base (`and-1` added to the locators).
#[allow(clippy::too_many_arguments)]
fn ang3d(c: &mut Ctx, xss: &RV, o: i32, iwcol: i32, htitle: &str, title: Option<&str>, na: i32, ne: i32, base: i32) {
    let eps = 1.0e-5f64;
    let big = 1.0e10f64;
    let dn = 0.99f64;
    let up = 1.01f64;
    let zero = 0.0f64;
    let one = 1.0f64;
    let nb = na + ne;
    let (mut major, mut minor) = (0, 0);
    let xmin = -1.0f64;
    let xmax = 1.0f64;
    let xstep = 1.0 / 2.0;
    let mut ymin = xss[na + 1];
    let mut ymax = xss[na + ne];
    let mut itwo = 0;
    let mut brk = 0.0;
    if ne > 4 {
        let test = 3.0;
        if ymax > test * xss[na + ne - 1] {
            ymax = xss[na + ne - 1];
        }
        let test = 50.0;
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
        let ystep = (ymax - ymin) / major as f64;
        let mut zmin = big;
        let mut zmax = 0.0;
        for i in 1..=ne {
            let e = xss[na + i];
            if e <= (1.0 + eps) * ymax && e >= ymin {
                let mut k = nint(xss[nb + i].abs()) + base - 1;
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
        ascll(&mut zmin, &mut zmax, true);
        if zmin == zmax {
            zmax = 2.0 * zmax;
            zmin = zmax / 10.0;
        }
        w(c, o, &format!("1{}/", ffmt::i(iwcol, 3)));
        w(c, o, &format!("{Q}<{}>{Q}/", htitle));
        if let Some(t) = title {
            qt(c, o, t);
        }
        w(c, o, "-1 2/");
        w(c, o, &p3(xmin, xmax, xstep));
        qt(c, o, "<c>osine");
        w(c, o, &p3(ymin, ymax, ystep));
        qt(c, o, "<e>nergy (<m>e<v>)");
        w(c, o, &p3(zmin, zmax, one));
        qt(c, o, "<p>rob/<C>os");
        w(c, o, "/");
        w(c, o, " 15. -15. 15. -2.5 6.5 2.5/");
        w(c, o, "1/");
        let stepm = (ymax - ymin) / 150.0;
        let mut elast = 0.0;
        for i in 1..=ne {
            let e = xss[na + i];
            let skip = e > (1.0 + eps) * ymax || e < ymin || (i > 1 && i < ne && ne > 150 && e - elast < stepm);
            if !skip {
                w(c, o, &p1(e));
                let mut k = nint(xss[nb + i].abs()) + base - 1;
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
                        w(c, o, &p2(cc, ylast));
                    }
                    w(c, o, &p2(cc, pp));
                    ylast = pp;
                }
                w(c, o, "/");
                elast = e;
            }
        }
        w(c, o, "/");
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

/// The `zmax` choice of the 3D plots from the two largest values.
fn zpick(zmax1: f64, zmax2: f64) -> f64 {
    if zmax2 / zmax1 < 1.0e-4 && zmax2 != 0.0 {
        zmax2
    } else {
        zmax1
    }
}

/// Keep the two largest values `zmax1>zmax2` (the update of the 3D plots).
fn ztop(p: f64, zmax1: &mut f64, zmax2: &mut f64) {
    if p > *zmax2 && p < *zmax1 {
        *zmax2 = p;
    }
    if p > *zmax1 {
        *zmax2 = *zmax1;
        *zmax1 = p;
    }
}

impl Acer {
    /// `aplotr`: plot the inelastic levels and the threshold reactions
    /// with up to 5 curves per page.
    fn aplotr(&mut self, c: &mut Ctx, xss: &RV, o: i32, iwcol: i32, hk: &str) {
        let small = 1.0e-12f64;
        let xsmin = 1.0e-6f64;
        let zero = 0.0f64;
        let nden = 4000i32;
        let iverf = c.iverf;
        let f = &self.fc;
        let (ntr, mtr, lsig, sig, izai) = (f.ntr, f.mtr, f.lsig, f.sig, f.izai);
        let x = |k: i32| nint(xss[k]);
        let (mut major, mut minor) = (0, 0);
        let mut mtl = 0;
        let mut ilev = 0;

        //--loop over the inelastic levels in pages with 5 curves
        let mut ilast = 0;
        while ilast == 0 {
            let mut xmin = 1000.0;
            let mut xmax = 0.0;
            let mut ymin = 1000.0;
            let mut ymax = 0.0;
            let mut nlev = 0;
            for i in 1..=ntr {
                let mt = x(mtr + i - 1);
                if mt >= 51 + ilev && mt <= 90 && izai == 1 && nlev < 5 {
                    nlev += 1;
                    let k = nint(xss[lsig + i - 1] + sig as f64 - 1.0);
                    let n = x(k + 1);
                    let iaa = x(k);
                    let mut ylast = -1.0;
                    for j in 1..=n {
                        let xx = xss[iaa + j - 1];
                        let y = xss[k + 2 + j - 1];
                        if y != ylast {
                            if xx < xmin {
                                xmin = xx;
                            }
                            if xx > xmax {
                                xmax = xx;
                            }
                            if y < ymin {
                                ymin = y;
                            }
                            if y > ymax {
                                ymax = y;
                            }
                        }
                        ylast = y;
                    }
                }
            }
            if nlev == 0 {
                ilast = 1;
            } else {
                ascle(4, &mut xmin, &mut xmax, &mut major, &mut minor);
                let xstep = (xmax - xmin) / major as f64;
                ascle(4, &mut ymin, &mut ymax, &mut major, &mut minor);
                let ystep = (ymax - ymin) / major as f64;
                let thin = (xmax - xmin) / nden as f64;
                page(c, o, iwcol, hk);
                qt(c, o, "<i>nelastic levels");
                let xtag = 3.0 * xmin / 10.0 + 7.0 * xmax / 10.0;
                let ytag = ymin / 10.0 + 9.0 * ymax / 10.0;
                axes(
                    c,
                    o,
                    &tagl("1 0 2 1", xtag, ytag),
                    (xmin, xmax, xstep),
                    "<e>nergy (<m>e<v>)",
                    (ymin, ymax, ystep),
                    "<c>ross section (barns)",
                );
                nlev = 0;
                let mut idone = 0;
                let mut i = 0;
                while i < ntr && idone == 0 {
                    i += 1;
                    let mt = x(mtr + i - 1);
                    if mt >= 51 + ilev {
                        if mt > 90 || nlev >= 5 {
                            idone = 1;
                        } else {
                            nlev += 1;
                            let k = nint(xss[lsig + i - 1] + sig as f64 - 1.0);
                            let n = x(k + 1);
                            let iaa = x(k);
                            curve_head(c, o, nlev);
                            qt(c, o, &nname(iverf, mt, izai));
                            w(c, o, "0/");
                            let mut xlast = small;
                            for j in 1..=n {
                                let xx = xss[iaa + j - 1];
                                if n <= nden || xx >= xlast + thin || j == n {
                                    let y = xss[k + 2 + j - 1];
                                    w(c, o, &p2(xx, y));
                                    xlast = xx;
                                }
                            }
                            w(c, o, "/");
                        }
                    }
                }
            }
            ilev += nlev;
        }

        //--loop over the threshold reactions
        let thr = |mt: i32, nlev: i32, mtlast: i32, iaa: i32| -> bool {
            let mut iflag = 0;
            if nlev == 5 {
                iflag = 1;
            }
            if mt < 5 {
                iflag = 1;
            }
            if (18..=21).contains(&mt) {
                iflag = 1;
            }
            if mt == 38 {
                iflag = 1;
            }
            if (50..91).contains(&mt) && izai == 1 {
                iflag = 1;
            }
            if mt > 207 && mt < 600 {
                iflag = 1;
            }
            if mt <= mtlast {
                iflag = 1;
            }
            if xss[iaa] < xsmin {
                iflag = 1;
            }
            iflag == 0
        };
        let brk = |i: i32, mt: i32| mt < 203 && x(mtr + i) >= 203 && x(mtr + i) <= 207;
        let mut idone = 0;
        let mut mtlast = 0;
        while idone == 0 {
            let mut xmin = 1000.0;
            let mut xmax = 0.0;
            let mut ymin = 1000.0;
            let mut ymax = 0.0;
            let mut nlev = 0;
            for i in 1..=ntr {
                let mt = x(mtr + i - 1);
                let k = nint(xss[lsig + i - 1] + sig as f64 - 1.0);
                let n = x(k + 1);
                let iaa = x(k);
                if thr(mt, nlev, mtlast, iaa) {
                    nlev += 1;
                    for j in 1..=n {
                        let xx = xss[iaa + j - 1];
                        let y = xss[k + 2 + j - 1];
                        if y != zero || j <= 1 {
                            if xx < xmin {
                                xmin = xx;
                            }
                            if xx > xmax {
                                xmax = xx;
                            }
                            if y < ymin {
                                ymin = y;
                            }
                            if y > ymax {
                                ymax = y;
                            }
                        }
                    }
                    if brk(i, mt) {
                        nlev = 5;
                    }
                }
            }
            if nlev == 0 || ymax == zero {
                idone = 1;
            } else {
                ascle(4, &mut xmin, &mut xmax, &mut major, &mut minor);
                let xstep = (xmax - xmin) / major as f64;
                ascle(4, &mut ymin, &mut ymax, &mut major, &mut minor);
                let ystep = (ymax - ymin) / major as f64;
                let thin = (xmax - xmin) / nden as f64;
                page(c, o, iwcol, hk);
                qt(c, o, "<t>hreshold reactions");
                axes(
                    c,
                    o,
                    "1 0 2 1/",
                    (xmin, xmax, xstep),
                    "<e>nergy (<m>e<v>)",
                    (ymin, ymax, ystep),
                    "<c>ross section (barns)",
                );
                nlev = 0;
                for i in 1..=ntr {
                    let mt = x(mtr + i - 1);
                    let k = nint(xss[lsig + i - 1] + sig as f64 - 1.0);
                    let n = x(k + 1);
                    let iaa = x(k);
                    if thr(mt, nlev, mtlast, iaa) {
                        mtl = mt;
                        nlev += 1;
                        curve_head(c, o, nlev);
                        qt(c, o, &nname(iverf, mt, izai));
                        w(c, o, "0/");
                        let mut xlast = small;
                        for j in 1..=n {
                            let xx = xss[iaa + j - 1];
                            if n <= nden || xx >= xlast + thin || j == 1 || j == n {
                                let y = xss[k + 2 + j - 1];
                                w(c, o, &p2(xx, y));
                                xlast = xx;
                            }
                        }
                        w(c, o, "/");
                        if brk(i, mt) {
                            nlev = 5;
                        }
                    }
                }
                mtlast = mtl;
            }
        }
    }

    /// `aplopf`: plot the higher fission reactions.
    fn aplopf(&mut self, c: &mut Ctx, xss: &RV, o: i32, iwcol: i32, hk: &str) {
        let small = 1.0e-12f64;
        let zero = 0.0f64;
        let nden = 4000i32;
        let iverf = c.iverf;
        let f = &self.fc;
        let (ntr, mtr, lsig, sig, izai) = (f.ntr, f.mtr, f.lsig, f.sig, f.izai);
        let x = |k: i32| nint(xss[k]);
        let (mut major, mut minor) = (0, 0);
        let hf = |mt: i32| !(mt < 20 || (mt > 21 && mt < 38) || mt > 38);
        let mut xmin = 1000.0;
        let mut xmax = 0.0;
        let mut ymin = 1000.0;
        let mut ymax = 0.0;
        let mut nlev = 0;
        for i in 1..=ntr {
            let mt = x(mtr + i - 1);
            if hf(mt) {
                nlev += 1;
                let k = nint(xss[lsig + i - 1] + sig as f64 - 1.0);
                let n = x(k + 1);
                let iaa = x(k);
                for j in 1..=n {
                    let xx = xss[iaa + j - 1];
                    let y = xss[k + 2 + j - 1];
                    if y != zero || j <= 1 {
                        if xx < xmin {
                            xmin = xx;
                        }
                        if xx > xmax {
                            xmax = xx;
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
        }
        if nlev != 0 && ymax != zero {
            ascle(4, &mut xmin, &mut xmax, &mut major, &mut minor);
            let xstep = (xmax - xmin) / major as f64;
            ascle(4, &mut ymin, &mut ymax, &mut major, &mut minor);
            let ystep = (ymax - ymin) / major as f64;
            let thin = (xmax - xmin) / nden as f64;
            page(c, o, iwcol, hk);
            qt(c, o, "<h>igh-order fission reactions");
            axes(
                c,
                o,
                "1 0 2 1/",
                (xmin, xmax, xstep),
                "<e>nergy (<m>e>v>)",
                (ymin, ymax, ystep),
                "<c>ross section (barns)",
            );
            nlev = 0;
            for i in 1..=ntr {
                let mt = x(mtr + i - 1);
                if hf(mt) {
                    nlev += 1;
                    let k = nint(xss[lsig + i - 1] + sig as f64 - 1.0);
                    let n = x(k + 1);
                    let iaa = x(k);
                    curve_head(c, o, nlev);
                    qt(c, o, &fix(&mtname(iverf, mt, izai), 10));
                    w(c, o, "0/");
                    let mut xlast = small;
                    for j in 1..=n {
                        let xx = xss[iaa + j - 1];
                        if n <= nden || xx >= xlast + thin || j == 1 || j == n {
                            let y = xss[k + 2 + j - 1];
                            w(c, o, &p2(xx, y));
                            xlast = xx;
                        }
                    }
                    w(c, o, "/");
                }
            }
        }
    }

    /// `aplof4`: plot the angular distributions (contours of the
    /// equiprobable bins, or perspective views of the tables).
    fn aplof4(&mut self, c: &mut Ctx, xss: &RV, o: i32, iwcol: i32, hk: &str) {
        const MAXE: i32 = 1200;
        let iverf = c.iverf;
        let f = &self.fc;
        let (nr, land, and, mtr, izai) = (f.nr, f.land, f.and, f.mtr, f.izai);
        let x = |k: i32| nint(xss[k]);
        let (mut major, mut minor) = (0, 0);
        let ht = hkt0(hk);
        for nn in 1..=nr + 1 {
            let n = nn - 1;
            let mut na = x(land + n);
            if na > 0 {
                let name = if n == 0 {
                    fix("elastic", 10)
                } else {
                    let mt = x(mtr + n - 1).abs();
                    nname(iverf, mt, izai)
                };
                na = na + and - 1;
                let ne = x(na);
                let nb = na + ne;
                let k = x(nb + 1);

                //--plot equiprobable contours
                if k >= 0 {
                    if ne > MAXE {
                        c.error("aplof4", "too many e values in angular distribution", " ");
                    }
                    let mut xmin = 1000.0;
                    let mut imin = ne;
                    let mut loce = vec![0i32; (ne + 1) as usize];
                    for ie in 1..=ne {
                        let k = x(ie + nb);
                        if k > 0 {
                            let xx = xss[na + ie];
                            if xx < xmin {
                                xmin = xx;
                                imin = ie;
                            }
                        }
                        loce[ie as usize] = k + and - 1;
                    }
                    let nk = loce[ne as usize] - loce[(ne - 1) as usize];
                    if imin != ne && nk >= 1 {
                        let mut xmax = xss[na + ne];
                        ascle(4, &mut xmin, &mut xmax, &mut major, &mut minor);
                        let xstep = (xmax - xmin) / major as f64;
                        w(c, o, &format!("1{}/", ffmt::i(iwcol, 3)));
                        w(c, o, &format!("{Q}<{}>{Q}/", ht));
                        qt(c, o, &format!("<s>cattering contours for {}", name));
                        w(c, o, "1/");
                        w(c, o, &p3(xmin, xmax, xstep));
                        qt(c, o, "<e>nergy (<m>e<v>)");
                        w(c, o, &p3(-1.0, 1.0, 0.5));
                        qt(c, o, "<c>osine>");
                        w(c, o, "/");
                        for j in 1..=nk {
                            if j > 1 {
                                w(c, o, &format!("{}/", ffmt::i(j, 2)));
                                w(c, o, "/");
                            }
                            w(c, o, "/");
                            w(c, o, "0");
                            for ie in imin..=ne {
                                let k = loce[ie as usize] + j - 1;
                                w(c, o, &p2(xss[na + ie], xss[k]));
                            }
                            w(c, o, "/");
                        }
                    }

                //--plot perspective view of distribution
                } else {
                    ang3d(c, xss, o, iwcol, &ht, Some(&format!("angular distribution for {}", name)), na, ne, and);
                }
            }
        }
    }

    /// `aplonu`: plot the total fission nubar curve.
    fn aplonu(&mut self, c: &mut Ctx, xss: &RV, o: i32, iwcol: i32, hk: &str) {
        let big = 1.0e10f64;
        let step = 1.2f64;
        let f = &self.fc;
        let (nu, esz, nes) = (f.nu, f.esz, f.nes);
        let x = |k: i32| nint(xss[k]);
        let (mut major, mut minor) = (0, 0);
        let mut xmin = big;
        let mut xmax = 0.0;
        let mut ymin = big;
        let mut ymax = -big;
        let start = || {
            let mut l = nu;
            let mut j = x(l);
            let kf = j;
            if kf < 0 {
                l = l + kf.abs() + 1;
                j = x(l);
            }
            (l, j)
        };
        let (mut l, j) = start();
        if j != 2 {
            let emax = xss[esz + nes - 1];
            l += 1;
            let n = x(l);
            xmin = xss[esz];
            xmax = emax;
            ymin = xss[l + 1];
            ymax = ymin;
            for i in 2..=n {
                ymax = ymax + xss[l + i] * emax.powi(i - 1);
            }
        } else {
            l += 1;
            let nr1 = x(l);
            if nr1 > 0 {
                l += 2 * nr1;
            }
            l += 1;
            let ne = x(l);
            for i in 1..=ne {
                let xx = xss[l + i];
                let y = xss[l + i + ne];
                if xx < xmin {
                    xmin = xx;
                }
                if xx > xmax {
                    xmax = xx;
                }
                if y < ymin {
                    ymin = y;
                }
                if y > ymax {
                    ymax = y;
                }
            }
        }
        ascle(4, &mut ymin, &mut ymax, &mut major, &mut minor);
        let ystep = (ymax - ymin) / major as f64;
        let xstep = (xmax - xmin) / 4.0;
        page(c, o, iwcol, hk);
        qt(c, o, "<t>otal fission nubar");
        axes(c, o, "1 0 2/", (xmin, xmax, xstep), "<e>nergy (<m>e<v>)", (ymin, ymax, ystep), "<f>ission nubar");
        w(c, o, "/");
        w(c, o, "0/");
        let (mut l, j) = start();
        if j != 2 {
            let mut e = xss[esz];
            let emax = xss[esz + nes - 1];
            l += 1;
            let n = x(l);
            while e < emax {
                let mut sum = xss[l + 1];
                for i in 2..=n {
                    sum = sum + xss[l + i] * e.powi(i - 1);
                }
                w(c, o, &p2(e, sum));
                e = e + step;
            }
        } else {
            l += 1;
            let nr1 = x(l);
            if nr1 > 0 {
                l += 2 * nr1;
            }
            l += 1;
            let ne = x(l);
            for i in 1..=ne {
                w(c, o, &p2(xss[l + i], xss[l + i + ne]));
            }
        }
        w(c, o, "/");
    }

    /// `aplodd`: plot the energy distributions in 3D form.
    fn aplodd(&mut self, c: &mut Ctx, xss: &RV, o: i32, iwcol: i32, hk: &str) {
        let emax = 1.0e10f64;
        let small = 1.0e-12f64;
        let dp = 0.01f64;
        let zero = 0.0f64;
        let iverf = c.iverf;
        let f = &self.fc;
        let (nr, mtr, ldlw, dlw, tyr, izai) = (f.nr, f.mtr, f.ldlw, f.dlw, f.tyr, f.izai);
        let x = |k: i32| nint(xss[k]);
        let (mut major, mut minor) = (0, 0);
        let ht = hkt(hk);
        let sec = "<s>ec. <e>nergy";
        let en = "<e>nergy (<m>e<v>)";

        for n in 1..=nr {
            let mt = x(mtr + n - 1).abs();
            let name = nname(iverf, mt, izai);
            let mut nlaw = 1usize;
            let mut l = nint(xss[ldlw + n - 1] + dlw as f64 - 1.0);
            let mut locl = vec![0i32, l];
            while x(l) != 0 {
                l = x(l);
                l = l + dlw - 1;
                nlaw += 1;
                locl.push(l);
            }

            //--loop over laws
            for m in 1..=nlaw {
                let mut l = locl[m] + 1;
                let law = x(l);
                l += 2;
                let j = x(l);
                if j != 0 {
                    l += 2 * j;
                }
                l += 1;
                let j = x(l);
                l = l + 2 * j + 1;

                if law == 18 {
                    // nothing to plot

                    //--law 4
                } else if law == 4 {
                    let mut zmin = 1000.0;
                    let mut zmax1 = 0.0;
                    let mut zmax2 = 0.0;
                    let j = x(l);
                    if j != 0 {
                        l += 2 * j;
                    }
                    l += 1;
                    let ne = x(l);
                    let mut ymin = xss[l + 1];
                    let mut ymax = xss[l + ne];
                    let mut test = 3.0;
                    if ymax > test * xss[l + ne - 1] {
                        ymax = xss[l + ne - 1];
                    }
                    for ie in 2..=ne {
                        let e = xss[ie + l];
                        test = ymax + ymax / 1000.0;
                        if e <= test {
                            let mut loci = nint(xss[ie + ne + l] + dlw as f64 - 1.0);
                            let nn = x(loci + 1);
                            loci += 1;
                            if nn > 2 {
                                for j in 1..=nn {
                                    let p = xss[j + nn + loci];
                                    if p < zmin {
                                        zmin = p;
                                    }
                                    ztop(p, &mut zmax1, &mut zmax2);
                                }
                            }
                        }
                    }
                    if zmax1 > zero {
                        let mut zmax = zpick(zmax1, zmax2);
                        zmin = zmax / 10000.0;
                        ascll(&mut zmin, &mut zmax, true);
                        let mut xmin = 1000.0;
                        let mut xmax = 0.0;
                        for ie in 2..=ne {
                            let e = xss[ie + l];
                            test = test + test / 1000.0;
                            if e <= test {
                                let mut loci = nint(xss[ie + ne + l] + dlw as f64 - 1.0);
                                let nn = x(loci + 1);
                                loci += 1;
                                if nn > 2 {
                                    let mut epl = xss[1 + loci];
                                    let mut ppl = xss[1 + n + loci];
                                    for j in 1..=nn {
                                        let ep = xss[j + loci];
                                        let p = xss[j + nn + loci];
                                        if p >= zmin && epl < xmin {
                                            xmin = epl;
                                        }
                                        if ppl >= zmin && ep > xmax {
                                            xmax = ep;
                                        }
                                        epl = ep;
                                        ppl = p;
                                    }
                                }
                            }
                        }
                        ascle(2, &mut xmin, &mut xmax, &mut major, &mut minor);
                        let xstep = (xmax - xmin) / major as f64;
                        ascle(4, &mut ymin, &mut ymax, &mut major, &mut minor);
                        let ystep = (ymax - ymin) / major as f64;
                        w(c, o, &format!("1{}/", ffmt::i(iwcol, 3)));
                        w(c, o, &format!("{Q}<{}>{Q}/", ht));
                        emission(c, o, izai, &name);
                        head3d(c, o, (xmin, xmax, xstep), sec, (ymin, ymax, ystep), en, (zmin, zmax));
                        for ie in 2..=ne {
                            let e = xss[ie + l];
                            let mut loci = nint(xss[ie + ne + l] + dlw as f64 - 1.0);
                            let intt = x(loci);
                            let nn = x(loci + 1);
                            if nn > 2 {
                                loci += 1;
                                w(c, o, &p1(e));
                                let mut ylast = zmin;
                                for j in 1..=nn {
                                    let ep = xss[j + loci];
                                    let mut p = xss[j + nn + loci];
                                    if p < zmin {
                                        p = zmin;
                                    }
                                    if ep <= xmax {
                                        if intt == 1 {
                                            w(c, o, &p2(ep, ylast));
                                        }
                                        w(c, o, &p2(ep, p));
                                    }
                                    ylast = p;
                                }
                                w(c, o, "/");
                            }
                        }
                        w(c, o, "/");
                    }

                //--law 44 or law 61
                } else if law == 44 || law == 61 {
                    let j = x(l);
                    if j != 0 {
                        l += 2 * j;
                    }
                    l += 1;
                    let ne = x(l);
                    let mut ymin = xss[l + 1];
                    let mut ymax = xss[l + ne];
                    let test = 3.0;
                    if ymax > test * xss[l + ne - 1] {
                        ymax = xss[l + ne - 1];
                    }
                    let mut zmin = 1000.0;
                    let mut zmax1 = 0.0;
                    let mut zmax2 = 0.0;
                    for ie in 2..=ne {
                        let e = xss[ie + l];
                        let test = ymax + ymax / 1000.0;
                        if e <= test {
                            let mut loci = nint(xss[ie + ne + l] + dlw as f64 - 1.0);
                            let nd = nint(xss[loci] / 10.0);
                            let nn = x(loci + 1);
                            if nn > 2 {
                                loci += 1;
                                for j in 1..=nn {
                                    let mut p = xss[j + nn + loci];
                                    if j <= nd {
                                        p = 100.0 * p;
                                    }
                                    if p < zmin {
                                        zmin = p;
                                    }
                                    ztop(p, &mut zmax1, &mut zmax2);
                                }
                            }
                        }
                    }
                    if zmax1 > zero {
                        let mut zmax = zpick(zmax1, zmax2);
                        zmin = zmax / 10000.0;
                        ascll(&mut zmin, &mut zmax, true);
                        let mut xmin = 1000.0;
                        let mut xmax = 0.0;
                        for ie in 2..=ne {
                            let e = xss[ie + l];
                            let test = ymax + ymax / 1000.0;
                            if e <= test {
                                let mut loci = nint(xss[ie + ne + l] + dlw as f64 - 1.0);
                                let nd = nint(xss[loci] / 10.0);
                                let nn = x(loci + 1);
                                if nn > 2 {
                                    loci += 1;
                                    let mut epl = xss[1 + loci];
                                    let mut ppl = xss[1 + nn + loci];
                                    for j in 1..=nn {
                                        let ep = xss[j + loci];
                                        let mut p = xss[j + nn + loci];
                                        if j <= nd {
                                            p = 100.0 * p;
                                        }
                                        if p >= zmin && epl < xmin {
                                            xmin = epl;
                                        }
                                        if ppl >= zmin && ep > xmax {
                                            xmax = ep;
                                        }
                                        epl = ep;
                                        ppl = p;
                                    }
                                }
                            }
                        }
                        ascle(2, &mut xmin, &mut xmax, &mut major, &mut minor);
                        let xstep = (xmax - xmin) / major as f64;
                        ascle(4, &mut ymin, &mut ymax, &mut major, &mut minor);
                        let ystep = (ymax - ymin) / major as f64;
                        zmin = zmax / 10000.0;
                        ascll(&mut zmin, &mut zmax, true);
                        let thin = (xmax - xmin) / 500.0;
                        w(c, o, &format!("1{}/", ffmt::i(iwcol, 3)));
                        w(c, o, &format!("{Q}<{}>{Q}/", ht));
                        emission(c, o, izai, &name);
                        head3d(c, o, (xmin, xmax, xstep), sec, (ymin, ymax, ystep), en, (zmin, zmax));
                        for ie in 2..=ne {
                            let e = xss[ie + l];
                            let test = ymax + ymax / 1000.0;
                            if e <= test {
                                let mut loci = nint(xss[ie + ne + l] + dlw as f64 - 1.0);
                                let intt = x(loci) % 10;
                                let nd = nint(xss[loci] / 10.0);
                                let nn = x(loci + 1);
                                loci += 1;
                                w(c, o, &p1(e));
                                let mut xlast = small;
                                let mut ylast = zmin;
                                let mut k = 0;
                                for j in 1..=nn {
                                    let ep = xss[j + loci];
                                    let skip =
                                        ep < xmin || ep > xmax || (nn > 500 && ep < xlast + thin && j != 1 && j != nn);
                                    if !skip {
                                        let mut p = xss[j + nn + loci];
                                        if j <= nd {
                                            p = 100.0 * p;
                                        }
                                        if p < zmin {
                                            p = zmin;
                                        }
                                        if p > zmax {
                                            p = zmax;
                                        }
                                        if j <= nd {
                                            w(c, o, &p2(ep - dp, zmin));
                                        }
                                        if intt == 1 && j > nd {
                                            w(c, o, &p2(ep, ylast));
                                        }
                                        w(c, o, &p2(ep, p));
                                        if j <= nd {
                                            w(c, o, &p2(ep + dp, zmin));
                                        }
                                        k += 1;
                                        xlast = ep;
                                        ylast = p;
                                    }
                                }
                                if k < 2 {
                                    w(c, o, &p2(xmin, zmin));
                                    w(c, o, &p2(xmax, zmin));
                                }
                                w(c, o, "/");
                            }
                        }
                        w(c, o, "/");
                    }

                //--law 67
                } else if law == 67 {
                    let mut xmin = 1000.0;
                    let mut xmax = 0.0;
                    let mut ymin = 1000.0;
                    let mut ymax = 0.0;
                    let mut zmax1 = 0.0;
                    let mut zmax2 = 0.0;
                    let j = x(l);
                    if j != 0 {
                        l += 2 * j;
                    }
                    l += 1;
                    let ne = x(l);
                    let mut ep: f64;
                    let (mut epnext, mut f0) = (0.0, 0.0);
                    for ie in 2..=ne {
                        let e = xss[ie + l];
                        if e < ymin {
                            ymin = e;
                        }
                        if e > ymax {
                            ymax = e;
                        }
                        let loci = x(ie + ne + l);
                        ep = -1.0;
                        getl7(c, xss, dlw, &mut ep, &mut epnext, loci, &mut f0);
                        while epnext != emax {
                            ep = epnext;
                            getl7(c, xss, dlw, &mut ep, &mut epnext, loci, &mut f0);
                            ztop(f0, &mut zmax1, &mut zmax2);
                        }
                    }
                    if zmax1 > zero {
                        let mut zmax = zpick(zmax1, zmax2);
                        let mut zmin = zmax / 10000.0;
                        ascll(&mut zmin, &mut zmax, true);
                        for ie in 2..=ne {
                            let loci = x(ie + ne + l);
                            ep = -1.0;
                            getl7(c, xss, dlw, &mut ep, &mut epnext, loci, &mut f0);
                            let mut epl = ep;
                            let mut ppl = 0.0;
                            while epnext != emax {
                                ep = epnext;
                                getl7(c, xss, dlw, &mut ep, &mut epnext, loci, &mut f0);
                                if f0 >= zmin && epl < xmin {
                                    xmin = epl;
                                }
                                if ppl >= zmin && ep > xmax {
                                    xmax = ep;
                                }
                                epl = ep;
                                ppl = f0;
                            }
                        }
                        ascle(2, &mut xmin, &mut xmax, &mut major, &mut minor);
                        let xstep = (xmax - xmin) / major as f64;
                        ascle(4, &mut ymin, &mut ymax, &mut major, &mut minor);
                        let ystep = (ymax - ymin) / major as f64;
                        w(c, o, &format!("1{}/", ffmt::i(iwcol, 3)));
                        w(c, o, &format!("{Q}<{}>{Q}/", ht));
                        emission(c, o, izai, &name);
                        head3d(c, o, (xmin, xmax, xstep), sec, (ymin, ymax, ystep), en, (zmin, zmax));
                        for ie in 2..=ne {
                            let e = xss[ie + l];
                            let loci = x(ie + ne + l);
                            w(c, o, &p1(e));
                            ep = -1.0;
                            getl7(c, xss, dlw, &mut ep, &mut epnext, loci, &mut f0);
                            while epnext != emax {
                                ep = epnext;
                                getl7(c, xss, dlw, &mut ep, &mut epnext, loci, &mut f0);
                                if f0 < zmin {
                                    f0 = zmin;
                                }
                                w(c, o, &p2(ep, f0));
                            }
                            w(c, o, "/");
                        }
                        w(c, o, "/");
                    }
                }
            }
        }
        let _ = tyr;
    }

    /// `aplodn`: plot the delayed-neutron data. As in the Fortran, it
    /// sets the module variable `nr` (to the delayed-nubar NR).
    fn aplodn(&mut self, c: &mut Ctx, xss: &RV, o: i32, iwcol: i32, hk: &str) {
        let big = 1.0e10f64;
        let step = 1.2f64;
        let scale = 1.0e2f64;
        let zero = 0.0f64;
        let one = 1.0f64;
        let f = &self.fc;
        let (nud, ndnf, ldnd, dnd, dndat) = (f.nud, f.ndnf, f.ldnd, f.dnd, f.dndat);
        let x = |k: i32| nint(xss[k]);
        let (mut major, mut minor) = (0, 0);

        //--set up the page for the delayed nubar curve
        let mut xmin = big;
        let mut xmax = 0.0;
        let mut ymin = big;
        let mut ymax = -big;
        let mut l = nud + 1;
        let nr = x(l);
        if nr > 0 {
            l += 2 * nr;
        }
        l += 1;
        let ne = x(l);
        for i in 1..=ne {
            let xx = xss[l + i];
            let y = xss[l + i + ne];
            if xx < xmin {
                xmin = xx;
            }
            if xx > xmax {
                xmax = xx;
            }
            if y < ymin {
                ymin = y;
            }
            if y > ymax {
                ymax = y;
            }
        }
        ymin = ymin / step;
        ymax = ymax * step;
        ascle(4, &mut ymin, &mut ymax, &mut major, &mut minor);
        let ystep = (ymax - ymin) / major as f64;
        let xstep = (xmax - xmin) / 4.0;
        page(c, o, iwcol, hk);
        qt(c, o, "<d>elayed nubar");
        axes(c, o, "1 0 2/", (xmin, xmax, xstep), "<e>nergy (<m>e<v>)", (ymin, ymax, ystep), "<d>elayed nubar");
        w(c, o, "/");
        w(c, o, "0/");
        for i in 1..=ne {
            w(c, o, &p2(xss[l + i], xss[l + i + ne]));
        }
        w(c, o, "/");

        //--the spectrum of precursor i: (loci, intt, n), decay and frac
        let spec = |i: i32| -> (i32, i32, i32, f64, f64) {
            let mut loct = nint(xss[i - 1 + ldnd] + dnd as f64 - 1.0);
            let m = x(loct + 3);
            loct = loct + 3 + 2 * m;
            loct += 1;
            let n = x(loct);
            loct = loct + 1 + 2 * n;
            let m = x(loct);
            loct += 2 * m;
            loct += 1;
            let ne = x(loct);
            let mut loci = x(1 + ne + loct) + dnd - 1;
            let intt = x(loci);
            let n = x(loci + 1);
            loci += 1;
            let mut l = dndat;
            let (mut decay, mut frac) = (0.0, 0.0);
            for j in 1..=ndnf {
                if j == i {
                    decay = xss[l];
                }
                l += 2;
                let nn = x(l);
                l += nn;
                if j == i {
                    frac = xss[l + 1];
                }
                l = l + nn + 1;
            }
            (loci, intt, n, decay, frac)
        };

        //--set up the page for the delayed spectra curves
        let mut xmin = big;
        let mut xmax = 0.0;
        let mut ymin = big;
        let mut ymax = -big;
        for i in 1..=ndnf {
            let (loci, _intt, n, _decay, frac) = spec(i);
            for j in 1..=n {
                let mut xx = xss[j + loci];
                if xx == zero {
                    xx = xss[j + 1 + loci] / 10.0;
                }
                let y = frac * xss[j + loci + n];
                if xx < xmin {
                    xmin = xx;
                }
                if xx > xmax {
                    xmax = xx;
                }
                if y < ymin {
                    ymin = y;
                }
                if y > ymax {
                    ymax = y;
                }
            }
        }
        ascll(&mut xmin, &mut xmax, true);
        if ymin < ymax / scale {
            ymin = ymax / scale;
        }
        ascll(&mut ymin, &mut ymax, true);
        page(c, o, iwcol, hk);
        qt(c, o, "<d>elayed neutron spectra");
        let xtag = step * xmin;
        let ytag = ymax / 30.0;
        axes(
            c,
            o,
            &tagl("4 0 2 1", xtag, ytag),
            (xmin, xmax, one),
            "<e>nergy (<m>e<v>)",
            (ymin, ymax, one),
            "<p>robability",
        );
        for i in 1..=ndnf {
            if i > 1 {
                w(c, o, &format!("{}/", ffmt::i(i, 2)));
                w(c, o, "/");
            }
            w(c, o, &format!("0 0 0{}/", ffmt::i(i, 2)));
            let (loci, intt, n, decay, frac) = spec(i);
            w(
                c,
                o,
                &format!(
                    "{Q}group{} frac{} decay/shake{}{Q}/",
                    ffmt::i(i, 2),
                    ffmt::f(frac, 7, 4),
                    ffmt::e1p(decay, 10, 3)
                ),
            );
            w(c, o, "0/");
            let mut m = n;
            if intt == 1 {
                m -= 1;
            }
            for j in 1..=m {
                let mut xx = xss[j + loci];
                if xx == zero {
                    xx = xss[j + 1 + loci] / 10.0;
                }
                let mut y = frac * xss[j + loci + n];
                if y < ymin {
                    y = ymin;
                }
                w(c, o, &p2(xx, y));
                if intt == 1 {
                    let xx = xss[j + 1 + loci];
                    let mut y = frac * xss[j + loci + n];
                    if y < ymin {
                        y = ymin;
                    }
                    w(c, o, &p2(xx, y));
                }
            }
            w(c, o, "/");
        }
        self.fc.nr = nr;
    }

    /// `aplopp`: plot the photon production distributions, then the
    /// thermal capture and the 14 MeV photon spectra.
    fn aplopp(&mut self, c: &mut Ctx, xss: &RV, o: i32, iwcol: i32, hk: &str) {
        let small = 1.0e-12f64;
        let up = 1.001f64;
        let delt = 0.01f64;
        let eth = 2.53e-8f64;
        let e14 = 14.0f64;
        let zero = 0.0f64;
        let one = 1.0f64;
        let iverf = c.iverf;
        let f = &self.fc;
        let (ntrp, mtrp, ldlwp, dlwp, lsigp, sigp) = (f.ntrp, f.mtrp, f.ldlwp, f.dlwp, f.lsigp, f.sigp);
        let (izai, aw0, awi, nes, esz, ntr, mtr, lsig, sig) =
            (f.izai, f.id.aw0, f.awi, f.nes, f.esz, f.ntr, f.mtr, f.lsig, f.sig);
        let x = |k: i32| nint(xss[k]);
        let (mut major, mut minor) = (0, 0);
        let ht = hkt(hk);
        let mut egmth = 0.0f64;
        let mut egm14 = 0.0f64;
        let mut s = 0.0f64;
        let mut iimax = 0i32;

        //--skip the law-4 header to the energy table
        let skip4 = |mut loct: i32| -> i32 {
            loct += 3;
            let m = x(loct);
            if m != 0 {
                loct += 2 * m;
            }
            loct += 1;
            let n = x(loct);
            loct = loct + 1 + 2 * n;
            let m = x(loct);
            if m != 0 {
                loct += 2 * m;
            }
            loct + 1
        };

        if ntrp != 0 {
            for i in 1..=ntrp {
                let mti = nint(xss[i - 1 + mtrp] / 1000.0);
                let name = fix(&mtname(iverf, mti, izai), 10);
                let mut loct = nint(xss[i - 1 + ldlwp] + dlwp as f64 - 1.0);
                let law = x(loct + 1);
                if law != 4 {
                    continue;
                }
                loct = skip4(loct);
                let ne = x(loct);
                let mut ymin = xss[loct + 1];
                let mut ymax = xss[loct + ne];
                let test = 3.0;
                if ne > 3 && ymax > test * xss[loct + ne - 1] {
                    ymax = xss[loct + ne - 1];
                }
                let mut zmin = 1000.0;
                let mut zmax = 0.0;
                let ie1 = if ne > 2 && mti != 102 && mti != 18 { 2 } else { 1 };
                for ie in ie1..=ne {
                    let e = xss[ie + loct];
                    if e <= up * ymax {
                        let mut loci = nint(xss[ie + ne + loct] + dlwp as f64 - 1.0);
                        let intt = x(loci) % 10;
                        let nd = x(loci) / 10;
                        let n = x(loci + 1);
                        loci += 1;
                        if nd > 0 {
                            for j in 1..=nd {
                                let p = xss[j + n + loci] * 100.0;
                                if p < zmin {
                                    zmin = p;
                                }
                                if p > zmax {
                                    zmax = p;
                                }
                            }
                        }
                        if n > nd && n > 2 {
                            for j in nd + 1..=n {
                                let p = xss[j + n + loci];
                                if intt != 1 || j != n {
                                    if p < zmin {
                                        zmin = p;
                                    }
                                    if p > zmax {
                                        zmax = p;
                                    }
                                }
                            }
                        }
                    }
                }
                if zmax <= zero {
                    continue;
                }
                zmin = zmax / 10000.0;
                ascll(&mut zmin, &mut zmax, true);
                let mut xmin = 1000.0;
                let mut xmax = 0.0;
                for ie in ie1..=ne {
                    let e = xss[ie + loct];
                    if e <= up * ymax {
                        let mut loci = nint(xss[ie + ne + loct] + dlwp as f64 - 1.0);
                        let nd = x(loci) / 10;
                        let n = x(loci + 1);
                        loci += 1;
                        if nd > 0 {
                            for j in 1..=nd {
                                let mut ep = xss[j + loci];
                                if ep < zero {
                                    ep = -ep + e * aw0 / (aw0 + awi);
                                }
                                if ep - delt < xmin {
                                    xmin = ep - delt;
                                }
                                if ep + delt > xmax {
                                    xmax = ep + delt;
                                }
                            }
                        }
                        if n > nd {
                            let mut epl = xss[1 + nd + loci];
                            let mut ppl = xss[1 + nd + n + loci];
                            for j in nd + 1..=n {
                                let ep = xss[j + loci];
                                let p = xss[j + n + loci];
                                if p >= zmin && epl < xmin {
                                    xmin = epl;
                                }
                                if ppl >= zmin && ep > xmax {
                                    xmax = ep;
                                }
                                epl = ep;
                                ppl = p;
                            }
                        }
                        if e <= 100.0 * eth && xmax > egmth {
                            egmth = xmax;
                        }
                        if e <= e14 + e14 / 10.0 && xmax > egm14 {
                            egm14 = xmax;
                        }
                    }
                }
                if xmax - xmin < xmax / 10.0 {
                    xmin = xmin - xmin / 10.0;
                    xmax = xmax + xmax / 10.0;
                }
                ascle(1, &mut xmin, &mut xmax, &mut major, &mut minor);
                let xstep = (xmax - xmin) / major as f64;
                ascle(4, &mut ymin, &mut ymax, &mut major, &mut minor);
                let ystep = (ymax - ymin) / major as f64;
                let thin = (xmax - xmin) / 500.0;
                w(c, o, &format!("1{}/", ffmt::i(iwcol, 3)));
                w(c, o, &format!("{Q}<{}>{Q}/", ht));
                qt(c, o, &format!("<p>hoton emission for {}", name));
                w(c, o, "-1 2/");
                w(c, o, &p3(xmin, xmax, xstep));
                qt(c, o, "<e>#L.3H.8]g#HXLX> (<m>e<v>)");
                w(c, o, &p3(ymin, ymax, ystep));
                qt(c, o, "<e>#L.3H.8>n#HXLX> (<m>e<v>)");
                w(c, o, &p3(zmin, zmax, one));
                qt(c, o, "<p>rob/<m>e<v>");
                w(c, o, "/");
                w(c, o, "/");
                w(c, o, "1/");
                for ie in ie1..=ne {
                    let e = xss[ie + loct];
                    if e <= up * ymax {
                        let mut loci = nint(xss[ie + ne + loct] + dlwp as f64 - 1.0);
                        let intt = x(loci) % 10;
                        let nd = x(loci) / 10;
                        let n = x(loci + 1);
                        w(c, o, &p1(e));
                        loci += 1;
                        let mut xlast = small;
                        let mut ylast = zmin;
                        let mut k = 0;
                        for j in 1..=n {
                            let mut ep = xss[j + loci];
                            if j <= nd && ep < zero {
                                ep = -ep + e * aw0 / (aw0 + awi);
                            }
                            let skip = ep < xmin || ep > xmax || (n > 500 && ep < xlast + thin && j != 1 && j != n);
                            if !skip {
                                let mut p = xss[j + n + loci];
                                if j < nd {
                                    p = 100.0 * p;
                                }
                                if p < zmin {
                                    p = zmin;
                                }
                                if p > zmax {
                                    p = zmax;
                                }
                                if j <= nd {
                                    w(c, o, &p2(ep - delt, zmin));
                                }
                                if intt == 1 && j > nd {
                                    w(c, o, &p2(ep, ylast));
                                }
                                w(c, o, &p2(ep, p));
                                if j <= nd {
                                    w(c, o, &p2(ep + delt, zmin));
                                }
                                k += 1;
                                xlast = ep;
                                ylast = p;
                            }
                        }
                        if k < 2 {
                            w(c, o, &p2(xmin, zmin));
                            w(c, o, &p2(xmax, zmin));
                        }
                        w(c, o, "/");
                    }
                }
                w(c, o, "/");
            }
        }
        egmth = sigfig(egmth + egmth / 20.0, 2, 0);
        egm14 = sigfig(egm14 + egm14 / 20.0, 2, 0);
        if egmth == zero {
            egmth = 10.0;
        }
        if egm14 == zero {
            egm14 = 25.0;
        }

        if izai != 1 {
            return;
        }

        //--the law 4 part of a spectrum at energy et (shared by both)
        let law4spec =
            |loc1: i32, et: f64, delta: f64, y: f64, s: f64, shift: bool, spect: &mut Vec<f64>, ymax: &mut f64| {
                let loc1 = skip4(loc1);
                let ne = x(loc1);
                for ie in 1..=ne {
                    let mut iflag = 0;
                    if ie < ne && xss[ie + loc1] <= et && xss[ie + 1 + loc1] > et {
                        iflag = 1;
                    }
                    if ie > 1 && xss[ie - 1 + loc1] <= et && xss[ie + loc1] > et {
                        iflag = 1;
                    }
                    if iflag != 1 {
                        continue;
                    }
                    let f = if xss[ie + loc1] <= et {
                        (xss[ie + 1 + loc1] - et) / (xss[ie + 1 + loc1] - xss[ie + loc1])
                    } else {
                        (et - xss[ie - 1 + loc1]) / (xss[ie + loc1] - xss[ie - 1 + loc1])
                    };
                    let mut loci = nint(xss[ie + ne + loc1] + dlwp as f64 - 1.0);
                    let intt = x(loci) % 10;
                    let nd = x(loci) / 10;
                    let n = x(loci + 1);
                    loci += 1;
                    if nd != 0 {
                        for j in 1..=nd {
                            let mut ep = xss[j + loci];
                            if shift && ep < zero {
                                ep = -ep + e14 * aw0 / (aw0 + awi);
                            }
                            let p = xss[j + n + loci];
                            let iii = 1.max(nint(ep / delta));
                            if iii <= 2000 {
                                let v = &mut spect[iii as usize];
                                *v = *v + f * p / delta;
                                if *v > *ymax {
                                    *ymax = *v;
                                }
                            }
                        }
                    }
                    if !shift || n > nd {
                        for ii in 1..=2000 {
                            let eii = delta * ii as f64;
                            for j in nd + 1..=n {
                                let mut iflag = 0;
                                if intt == 1 && j < n && xss[j + loci] <= eii && xss[j + loci + 1] > eii {
                                    iflag = 1;
                                }
                                if intt != 1 && j < n && xss[j + loci] <= eii && xss[j + loci + 1] > eii {
                                    iflag = 1;
                                }
                                if intt != 1 && j > 1 && xss[j - 1 + loci] <= eii && xss[j + loci] > eii {
                                    iflag = 1;
                                }
                                if iflag == 1 {
                                    let g = if intt == 1 {
                                        1.0
                                    } else if xss[j + loci] <= eii {
                                        (xss[j + loci + 1] - eii) / (xss[j + loci + 1] - xss[j + loci])
                                    } else {
                                        (eii - xss[j + loci - 1]) / (xss[j + loci] - xss[j + loci - 1])
                                    };
                                    let p = xss[j + n + loci];
                                    let v = &mut spect[ii as usize];
                                    *v = *v + y * s * p * f * g;
                                    if *v > *ymax {
                                        *ymax = *v;
                                    }
                                }
                            }
                        }
                    }
                }
            };

        //--the s value of reaction mtmult at energy index iie
        let sval = |mtmult: i32, iie: i32, s: f64| -> f64 {
            let mut s = s;
            for ir in 1..=ntr {
                let mt = x(mtr + ir - 1);
                if mt == mtmult {
                    let k = nint(xss[lsig + ir - 1] + sig as f64 - 1.0);
                    let iaa = x(k);
                    s = xss[k + 2 + iie - iaa];
                }
            }
            s
        };

        let mut spect = vec![0.0f64; 2001];

        //--thermal capture photon spectrum
        let delta = egmth / 2000.0;
        if ntrp != 0 {
            let mut idone = 0;
            let mut iie = 0;
            while iie < nes && idone == 0 {
                iie += 1;
                if xss[esz + iie - 1] > eth {
                    idone = 1;
                }
            }
            for v in spect.iter_mut() {
                *v = 0.0;
            }
            let mut ymin;
            let mut ymax = 0.0;
            let mut y: f64;
            for i in 1..=ntrp {
                let mti = nint(xss[i - 1 + mtrp] / 1000.0);
                if mti != 102 {
                    continue;
                }
                let mut loct = nint(xss[i - 1 + lsigp] + sigp as f64 - 1.0);
                let mftype = x(loct);
                loct += 1;
                if mftype != 13 {
                    let mtmult = x(loct);
                    loct += 1;
                    let m = x(loct);
                    let intt = if m > 0 { x(loct + 2) } else { 2 };
                    loct = loct + 1 + 2 * m;
                    let n = x(loct);
                    let mut idone = 0;
                    let mut ii = 0;
                    while ii < n - 1 && idone == 0 {
                        ii += 1;
                        if xss[loct + ii + 1] > eth {
                            idone = 1;
                        }
                    }
                    if intt == 1 {
                        y = xss[loct + ii + n];
                    } else {
                        y = (eth - xss[loct + ii]) * xss[loct + ii + 1 + n] / (xss[loct + ii + 1] - xss[loct + ii])
                            + (xss[loct + ii + 1] - eth) * xss[loct + ii + n] / (xss[loct + ii + 1] - xss[loct + ii]);
                    }
                    s = sval(mtmult, iie, s);
                } else {
                    let je = x(loct);
                    s = 0.0;
                    if iie >= je {
                        s = xss[loct + 2 + iie - je];
                    }
                    y = 1.0;
                }
                let loc1 = nint(xss[i - 1 + ldlwp] + dlwp as f64 - 1.0);
                let law = x(loc1 + 1);
                if law == 2 {
                    let eg = xss[loc1 + 10];
                    let iii = 1.max(nint(eg / delta));
                    if iii <= 2000 {
                        let v = &mut spect[iii as usize];
                        *v = *v + y * s / delta;
                        if *v > ymax {
                            ymax = *v;
                        }
                    }
                }
                if law == 4 {
                    law4spec(loc1, eth, delta, y, s, false, &mut spect, &mut ymax);
                }
            }
            if ymax > zero {
                ymin = ymax / 1000.0;
                ascll(&mut ymin, &mut ymax, true);
                for ii in 1..=2000 {
                    if spect[ii] < ymin {
                        spect[ii] = ymin;
                    }
                    if spect[ii] > ymin {
                        iimax = ii as i32;
                    }
                }
                let mut xmin = delta;
                let mut xmax = delta * (iimax + 1) as f64;
                ascle(2, &mut xmin, &mut xmax, &mut major, &mut minor);
                let xstep = (xmax - xmin) / major as f64;
                self.spect_page(c, o, iwcol, &ht, "thermal capture photon spectrum", (xmin, xmax, xstep), (ymin, ymax));
                for ie in 1..=iimax {
                    let e = delta * ie as f64;
                    let mut p = spect[ie as usize];
                    if p < ymin {
                        p = ymin;
                    }
                    w(c, o, &p2(e, p));
                }
                w(c, o, "/");
            }
        }

        //--14 MeV photon spectrum
        let delta = egm14 / 2000.0;
        if ntrp != 0 {
            let mut idone = 0;
            let mut i = 0;
            let mut iie = 0;
            while i < nes && idone == 0 {
                i += 1;
                iie = nes - i;
                if xss[esz + iie - 1] <= e14 {
                    idone = 1;
                }
            }
            for v in spect.iter_mut() {
                *v = 0.0;
            }
            let mut ymin;
            let mut ymax = 0.0;
            let mut y = 0.0;
            for i in 1..=ntrp {
                let mut loct = nint(xss[i - 1 + lsigp] + sigp as f64 - 1.0);
                let mftype = x(loct);
                loct += 1;
                if mftype != 13 {
                    let mtmult = x(loct);
                    loct += 1;
                    loct += 1;
                    let n = x(loct);
                    let mut idone = 0;
                    let mut ii = 0;
                    while idone == 0 && ii < n {
                        ii += 1;
                        if xss[loct + ii + 1] > e14 {
                            idone = 1;
                        }
                    }
                    y = (e14 - xss[loct + ii]) * xss[loct + ii + 1 + n] / (xss[loct + ii + 1] - xss[loct + ii])
                        + (xss[loct + ii + 1] - e14) * xss[loct + ii + n] / (xss[loct + ii + 1] - xss[loct + ii]);
                    s = sval(mtmult, iie, s);
                } else {
                    let je = x(loct);
                    s = 0.0;
                    if iie >= je {
                        s = xss[loct + 2 + iie - je];
                    }
                    y = 1.0;
                }
                let loc1 = nint(xss[i - 1 + ldlwp] + dlwp as f64 - 1.0);
                let law = x(loc1 + 1);
                if law == 2 {
                    let lp = x(loc1 + 9);
                    let mut eg = xss[loc1 + 10];
                    if lp == 2 {
                        eg = eg + aw0 * e14 / (aw0 + 1.0);
                    }
                    let iii = 1.max(nint(eg / delta));
                    if iii <= 2000 {
                        let v = &mut spect[iii as usize];
                        *v = *v + y * s / delta;
                        if *v > ymax {
                            ymax = *v;
                        }
                    }
                }
                if law == 4 {
                    law4spec(loc1, e14, delta, y, s, true, &mut spect, &mut ymax);
                }
            }
            let _ = y;
            if ymax > zero {
                ymin = ymax;
                for ii in 1..=2000 {
                    if spect[ii] > zero && spect[ii] < ymin {
                        ymin = spect[ii];
                    }
                }
                ymin = ymin / 2.0;
                ascll(&mut ymin, &mut ymax, true);
                for ii in 1..=2000 {
                    if spect[ii] < ymin {
                        spect[ii] = ymin;
                    }
                    if spect[ii] > ymin {
                        iimax = ii as i32;
                    }
                }
                let mut xmin = delta;
                let mut xmax = delta * (iimax + 1) as f64;
                ascle(2, &mut xmin, &mut xmax, &mut major, &mut minor);
                let xstep = (xmax - xmin) / major as f64;
                self.spect_page(c, o, iwcol, &ht, "14 <m>e<v> photon spectrum", (xmin, xmax, xstep), (ymin, ymax));
                for ie in 1..=iimax {
                    let e = delta * ie as f64;
                    let mut p = spect[ie as usize];
                    if p < ymin {
                        p = ymin;
                    }
                    w(c, o, &p2(e, p));
                }
                w(c, o, "/");
            }
        }
    }

    /// The page head of the `aplopp` photon spectra.
    #[allow(clippy::too_many_arguments)]
    fn spect_page(&self, c: &mut Ctx, o: i32, iwcol: i32, ht: &str, title: &str, x: (f64, f64, f64), y: (f64, f64)) {
        w(c, o, &format!("1{}/", ffmt::i(iwcol, 3)));
        w(c, o, &format!("{Q}<{}>{Q}/", ht));
        qt(c, o, title);
        w(c, o, "2/");
        w(c, o, &p3(x.0, x.1, x.2));
        qt(c, o, "<g>amma <e>nergy (<m>e<v>)");
        w(c, o, &p3(y.0, y.1, 1.0));
        qt(c, o, "<g>amma <p>rod (barns/<m>e<v>)");
        w(c, o, "/");
        w(c, o, "/");
        w(c, o, "0/");
    }

    /// `aploxp`: plot the particle heating, recoil heating, particle
    /// production and the emission and angular distributions of the
    /// other secondary particles.
    fn aploxp(&mut self, c: &mut Ctx, xss: &RV, o: i32, iwcol: i32, hk: &str) {
        let nden = 4000i32;
        let delta = 0.01f64;
        let up = 1.01f64;
        let big = 1.0e10f64;
        let small = 1.0e-12f64;
        let zero = 0.0f64;
        let one = 1.0f64;
        let iverf = c.iverf;
        let f = &self.fc;
        let (ntype, ptype, ploct, ntro, esz, nes, izai) = (f.ntype, f.ptype, f.ploct, f.ntro, f.esz, f.nes, f.izai);
        let x = |k: i32| nint(xss[k]);
        let (mut major, mut minor) = (0, 0);
        let ht = hkt(hk);
        let pl = |i: i32, k: i32| x(ploct + 10 * (i - 1) + k);
        let label = |ipt: i32, prod: bool| -> Option<&'static str> {
            match ipt {
                1 => Some("neutrons"),
                2 => Some(if prod { "photons/5" } else { "photons" }),
                9 => Some("protons"),
                31 => Some("deuterons"),
                32 => Some("tritons"),
                33 => Some("he-3"),
                34 => Some("alphas"),
                _ => None,
            }
        };
        let test5 = 1.0 / 5.0;

        //--particle heating and production curves (one page each)
        for prod in [false, true] {
            let mut xmin = big;
            let mut xmax = 0.0;
            let mut ymin = big;
            let mut ymax = -big;
            let val = |hpd: i32, naa: i32, ie: i32, ipt: i32| -> f64 {
                if prod {
                    let xs = xss[hpd + 1 + ie];
                    if ipt == 2 {
                        xs / 5.0
                    } else {
                        xs
                    }
                } else {
                    xss[hpd + 1 + naa + ie]
                }
            };
            for i in 1..=ntype {
                let ipt = x(ptype + i - 1);
                let hpd = pl(i, 0);
                let iaa = x(hpd);
                let naa = x(hpd + 1);
                for ie in 1..=naa {
                    let e = xss[esz + iaa + ie - 2];
                    if e > test5 {
                        let xs = val(hpd, naa, ie, ipt);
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
            }
            if prod || ymax != zero {
                ascle(4, &mut xmin, &mut xmax, &mut major, &mut minor);
                let xstep = (xmax - xmin) / major as f64;
                ascle(4, &mut ymin, &mut ymax, &mut major, &mut minor);
                let ystep = (ymax - ymin) / major as f64;
                page(c, o, iwcol, hk);
                let mut xtag = 95.0 * xmin / 100.0 + 5.0 * xmax / 100.0;
                if prod {
                    qt(c, o, "<p>article production cross sections");
                    if xmax > 30.0 {
                        xtag = 35.0 * xmin / 100.0 + 65.0 * xmax / 100.0;
                    }
                } else {
                    qt(c, o, "<p>article heating contributions");
                }
                let ytag = ymin / 10.0 + 9.0 * ymax / 10.0;
                let yl = if prod { "<c>ross section (barns)" } else { "<m>e<v>/collision" };
                axes(
                    c,
                    o,
                    &tagl("1 0 2 1", xtag, ytag),
                    (xmin, xmax, xstep),
                    "<e>nergy (<m>e<v>)",
                    (ymin, ymax, ystep),
                    yl,
                );
                let thin = (xmax - xmin) / nden as f64;
                for ii in 1..=ntype {
                    let ipt = x(ptype + ii - 1);
                    let hpd = pl(ii, 0);
                    let iaa = x(hpd);
                    let naa = x(hpd + 1);
                    if ii > 1 {
                        w(c, o, "2/");
                        w(c, o, "/");
                    }
                    w(c, o, &format!("0 0 0{}/", ffmt::i(ii - 1, 2)));
                    if let Some(t) = label(ipt, prod) {
                        qt(c, o, t);
                    }
                    w(c, o, "0/");
                    let mut xlast = small;
                    for i in 1..=naa {
                        let e = xss[esz + iaa - 2 + i];
                        if e > test5 {
                            let xs = val(hpd, naa, i, ipt);
                            if naa <= nden || e >= xlast + thin || i == naa {
                                w(c, o, &p2(e, xs));
                                xlast = e;
                            }
                        }
                    }
                    w(c, o, "/");
                }
            }
            if prod {
                continue;
            }

            //--recoil heating
            let heat_at = |i: i32| -> f64 {
                let mut heat = xss[esz + 4 * nes - 1 + i];
                for j in 1..=ntype {
                    let hpd = pl(j, 0);
                    let iaa = x(hpd);
                    let naa = x(hpd + 1);
                    let ie = i - iaa - 1;
                    if ie >= 1 && ie <= naa {
                        heat = heat - xss[hpd + 1 + naa + ie];
                    }
                }
                heat
            };
            let mut xmin = big;
            let mut xmax = 0.0;
            let mut ymin = big;
            let mut ymax = -big;
            for i in 1..=nes {
                let e = xss[esz - 1 + i];
                let heat = heat_at(i);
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
            if ymin != zero || ymax != zero {
                if ymin < zero && ymax < -ymin / 2.0 {
                    ymax = -ymin / 2.0;
                }
                ascle(4, &mut xmin, &mut xmax, &mut major, &mut minor);
                let xstep = (xmax - xmin) / major as f64;
                ascle(4, &mut ymin, &mut ymax, &mut major, &mut minor);
                let ystep = (ymax - ymin) / major as f64;
                page(c, o, iwcol, hk);
                qt(c, o, "<r>ecoil <h>eating");
                axes(
                    c,
                    o,
                    "1 0 2 1/",
                    (xmin, xmax, xstep),
                    "<e>nergy (<m>e<v>)",
                    (ymin, ymax, ystep),
                    "<h>eating (<m>e<v>/reaction)",
                );
                w(c, o, "/");
                qt(c, o, "recoil heating");
                w(c, o, "0/");
                let thin = (xmax - xmin) / nden as f64;
                let mut xlast = small;
                for i in 1..=nes {
                    let e = xss[esz - 1 + i];
                    if e >= test5 && (nes <= nden || e >= xlast + thin || i == nes) {
                        w(c, o, &p2(e, heat_at(i)));
                        xlast = e;
                    }
                }
                w(c, o, "/");
            }
        }

        //--emission and angular distributions of each particle type
        for i in 1..=ntype {
            let ipt = x(ptype + i - 1);
            let mtrh = pl(i, 1);
            let nmtr = x(ntro + i - 1);
            let lsigh = pl(i, 3);
            let sigh = pl(i, 4);
            let landh = pl(i, 5);
            let andh = pl(i, 6);
            let ldlwh = pl(i, 7);
            let dlwh = pl(i, 8);
            for imt in 1..=nmtr {
                let mt = x(mtrh + imt - 1);
                let l1 = x(lsigh + imt - 1);
                let _ = sigh + l1 - 1;
                let l1 = x(ldlwh + imt - 1);
                let l2 = dlwh + l1 - 1;
                let law = x(l2 + 1);
                if law == 4 || law == 44 || law == 61 {
                    let name = nname(iverf, mt, izai);
                    let l3 = dlwh + x(l2 + 2) - 1;
                    let ne = x(l3 + 1);
                    let mut zmin = 1000.0;
                    let mut zmax1 = 0.0;
                    let mut zmax2 = 0.0;
                    let mut ymin = xss[l3 + 2];
                    let mut ymax = xss[l3 + 2 + ne - 1];
                    let test = 3.0;
                    let mut i1 = 1;
                    if ne > 2 {
                        i1 = 2;
                        if ymax > test * xss[l3 + 2 + ne - 2] {
                            ymax = xss[l3 + 2 + ne - 2];
                        }
                    }
                    for ie in i1..=ne {
                        let e = xss[l3 + 2 + ie - 1];
                        if e <= up * ymax {
                            let mut loci = x(l3 + 2 + ne + ie - 1) + dlwh - 1;
                            let nn = x(loci + 1);
                            if nn >= 2 {
                                loci += 1;
                                for j in 1..=nn {
                                    let pd = xss[loci + nn + j];
                                    if pd < zmin {
                                        zmin = pd;
                                    }
                                    ztop(pd, &mut zmax1, &mut zmax2);
                                }
                            } else if nn == 1 {
                                loci += 1;
                                let pd = xss[loci + 2];
                                zmin = pd;
                                zmax1 = pd;
                                zmax2 = zmax1;
                            }
                        }
                    }
                    let mut zmax = if zmax2 / zmax1 < 1.0e-4 && zmax2 != 0.0 { zmax2 } else { zmax1 };
                    zmin = zmax / 10000.0;
                    ascll(&mut zmin, &mut zmax, true);
                    let mut xmin = 1000.0;
                    let mut xmax = 0.0;
                    for ie in 1..=ne {
                        let e = xss[l3 + 2 + ie - 1];
                        if e <= up * ymax {
                            let mut loci = x(l3 + 2 + ne + ie - 1) + dlwh - 1;
                            let nn = x(loci + 1);
                            loci += 1;
                            let mut epl = xss[loci + 1];
                            let mut pdl = xss[loci + nn + 1];
                            for j in 1..=nn {
                                let ep = xss[loci + j];
                                let pd = xss[loci + nn + j];
                                if pd >= zmin && epl < xmin {
                                    xmin = epl;
                                }
                                if pdl >= zmin && ep > xmax {
                                    xmax = ep;
                                }
                                epl = ep;
                                pdl = pd;
                            }
                        }
                    }
                    if xmax - xmin < xmax / 10.0 {
                        xmin = xmin - xmin / 10.0;
                        xmax = xmax + xmax / 10.0;
                    }
                    ascle(1, &mut xmin, &mut xmax, &mut major, &mut minor);
                    let xstep = (xmax - xmin) / major as f64;
                    ascle(4, &mut ymin, &mut ymax, &mut major, &mut minor);
                    let ystep = (ymax - ymin) / major as f64;
                    w(c, o, &format!("1{}/", ffmt::i(iwcol, 3)));
                    w(c, o, &format!("{Q}<{}>{Q}/", ht));
                    let from = match ipt {
                        1 => Some("neutrons"),
                        9 => Some("protons"),
                        31 => Some("deuterons"),
                        32 => Some("tritons"),
                        33 => Some("he3s"),
                        34 => Some("alphas"),
                        _ => None,
                    };
                    if let Some(t) = from {
                        qt(c, o, &format!("{} from {}", t, name));
                    }
                    head3d(
                        c,
                        o,
                        (xmin, xmax, xstep),
                        "<s>ec. <e>nergy",
                        (ymin, ymax, ystep),
                        "<e>nergy (<m>e<v>)",
                        (zmin, zmax),
                    );
                    for ie in 1..=ne {
                        let e = xss[l3 + 2 + ie - 1];
                        if e <= up * ymax {
                            let mut loci = x(l3 + 2 + ne + ie - 1) + dlwh - 1;
                            let intt = x(loci);
                            let nd = x(loci) / 10;
                            let nn = x(loci + 1);
                            w(c, o, &p1(e));
                            loci += 1;
                            let mut ylast = zmin;
                            let mut k = 0;
                            for j in 1..=nn {
                                let ep = xss[loci + j];
                                if ep >= xmin && ep <= xmax {
                                    let mut pd = xss[loci + nn + j];
                                    if j <= nd {
                                        pd = 100.0 * pd;
                                    }
                                    if pd < zmin {
                                        pd = zmin;
                                    }
                                    if pd > zmax {
                                        pd = zmax;
                                    }
                                    if j <= nd {
                                        w(c, o, &p2(ep - delta, zmin));
                                    }
                                    if intt == 1 && j > nd {
                                        w(c, o, &p2(ep, ylast));
                                    }
                                    w(c, o, &p2(ep, pd));
                                    if j <= nd {
                                        w(c, o, &p2(ep + delta, zmin));
                                    }
                                    k += 1;
                                    ylast = pd;
                                }
                            }
                            if k < 2 {
                                w(c, o, &p2(xmin, zmin));
                                w(c, o, &p2(xmax, zmin));
                            }
                            w(c, o, "/");
                        }
                    }
                    w(c, o, "/");
                }

                let na = x(landh + imt - 1);
                if na > 0 {
                    let mt = x(mtrh + imt - 1).abs();
                    let name = nname(iverf, mt, izai);
                    let na = na + andh - 1;
                    let ne = x(na);
                    let sfx = match ipt {
                        1 => Some(" neutron"),
                        9 => Some(" proton"),
                        31 => Some(" deuteron"),
                        32 => Some(" triton"),
                        33 => Some(" 3he"),
                        34 => Some(" alpha"),
                        _ => None,
                    };
                    let title = sfx.map(|t| format!("angular distribution for {}{}", name.trim_end(), t));
                    ang3d(c, xss, o, iwcol, &ht, title.as_deref(), na, ne, andh);
                }
            }
        }
        let _ = one;
    }
}

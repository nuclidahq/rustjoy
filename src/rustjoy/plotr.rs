//! PLOTR: plot commands (for VIEWR) from ENDF, PENDF, GENDF or input
//! data, ported from NJOY2016 `plotr.f90` (module plotm).
//!
//! The routines keep the Fortran structure and 1-based indices. The
//! saved variables of the Fortran routines (which keep their values from
//! one PLOTR run to the next) are the fields of `Plotr`.
//!
//! Status (see `docs/PLOTR_PLAN.md`): step 1. The input cards, the
//! listing, the input data (`iverf=0`) and the plot file are ported.
//! ENDF, PENDF and GENDF data are not read yet: such a curve has no
//! points, and a 3D plot is not written.

#![allow(clippy::too_many_lines)]
#![allow(clippy::collapsible_if)]
#![allow(clippy::collapsible_else_if)]
#![allow(clippy::assign_op_pattern)]

use crate::endf::Ctx;
use crate::farr::RV;
use crate::ffmt;
use crate::fio::{Kind, Val};

const MMAX: i32 = 20000; // same in plotr and viewr
const MAXAA: usize = 200000;
const ZERO: f64 = 0.0;

fn geti(v: &Option<Val>, d: i32) -> i32 {
    match v {
        Some(Val::Int(i)) => *i,
        Some(Val::Real(x)) => *x as i32,
        _ => d,
    }
}

fn getr(v: &Option<Val>, d: f64) -> f64 {
    match v {
        Some(Val::Real(x)) => *x,
        Some(Val::Int(i)) => *i as f64,
        _ => d,
    }
}

/// A `character(60)` value read list-directed into `text=' '`. The
/// Fortran then keeps `text(1:n)` up to the last non-blank character, so
/// the result is the same 60 characters.
fn get60(v: &Option<Val>) -> String {
    let mut t: String = match v {
        Some(Val::Char(s)) => s.chars().take(60).collect(),
        _ => String::new(),
    };
    while t.len() < 60 {
        t.push(' ');
    }
    t
}

/// The label of a listing line: `' name ..... '`, 40 characters.
fn lab(name: &str) -> String {
    format!(" {} {} ", name, ".".repeat(37 - name.len()))
}

/// `i10` line of the listing.
fn li(name: &str, v: i32) -> String {
    format!("{}{}", lab(name), ffmt::i(v, 10))
}

/// `1p,e10.2` line of the listing.
fn le(name: &str, v: f64) -> String {
    format!("{}{}", lab(name), ffmt::e1p(v, 10, 2))
}

/// `f10.3` line of the listing.
fn lf(name: &str, v: f64) -> String {
    format!("{}{}", lab(name), ffmt::f(v, 10, 3))
}

/// Saved variables of the PLOTR routines.
#[derive(Default)]
pub struct Plotr {}

impl Plotr {
    pub fn new() -> Self {
        Self::default()
    }

    /// Plot cross sections.
    pub fn plotr(&mut self, c: &mut Ctx) {
        // the x, y, b, dxm, dxp, dym and dyp arrays are equivalenced
        // into aa, as in the Fortran
        let mut aa = RV::new(MAXAA + 1);
        let ox = 0i32;
        let oy = MMAX;
        let odxm = 3 * MMAX;
        let odxp = 4 * MMAX;
        let odym = 5 * MMAX;
        let odyp = 6 * MMAX;

        let xlabld = "<e>nergy (e<v)";
        let ylabld = "<c>ross section (barns)";
        let qu = "'";

        // default paper size is US letter size.
        // default character size is 0.30 in.
        let xpaper = 8.5f64;
        let ypaper = 11.0f64;
        let xmarg = 1.0f64;
        let ymarg = 1.0f64;
        let dsize = 0.30f64;

        // default viewpoint and workbox
        let dxv = 15.0f64;
        let dyv = -15.0f64;
        let dzv = 15.0f64;
        let dx3 = 2.5f64;
        let dy3 = 6.5f64;
        let dz3 = 2.5f64;

        //--initialize plotting
        let v = c.io.input.read(&[Kind::Int, Kind::Int]);
        let nplt = geti(&v[0], 0);
        let _nplt0 = geti(&v[1], 0);
        c.openz(nplt, 1);
        let time = c.timer();
        c.io.so(&format!(
            "\n plotr...plot endf, pendf, gendf, or input data{}{}s",
            " ".repeat(22),
            ffmt::f(time, 8, 1)
        ));
        c.io.se(&format!("\n plotr...{}{}s", " ".repeat(60), ffmt::f(time, 8, 1)));
        let mut ninl = 0i32;
        let v = c.io.input.read(&[Kind::Int, Kind::Int, Kind::Real, Kind::Int]);
        let lori = geti(&v[0], 1);
        let istyle = geti(&v[1], 2);
        let size = getr(&v[2], dsize);
        let ipcol = geti(&v[3], 0);
        c.io.so(&format!(
            "\n{}\n{}\n{}\n{}",
            li("lori", lori),
            li("istyle", istyle),
            lf("size", size),
            li("ipcol", ipcol)
        ));
        c.io.write_line(
            nplt,
            &format!("{}{}{}{} /", ffmt::i(lori, 2), ffmt::i(istyle, 2), ffmt::f(size, 8, 3), ffmt::i(ipcol, 8)),
        );
        //  default page size is paper size with 0.5in margins all around
        let (xpage, ypage) = if lori == 0 { (xpaper - xmarg, ypaper - ymarg) } else { (ypaper - xmarg, xpaper - ymarg) };

        // values that are kept from one curve to the next
        let mut i3d = 0i32;
        let mut itype = 0i32;
        let mut jtype = 0i32;
        let mut igrid = 0i32;
        let mut ileg = 0i32;
        let mut xtag = 0.0f64;
        let mut ytag = 0.0f64;
        let mut xleft = 0.0f64;
        let mut xright = 0.0f64;
        let mut xstep = 0.0f64;
        let mut ybot = 0.0f64;
        let mut ytop = 0.0f64;
        let mut ystep = 0.0f64;
        let mut rbot = 0.0f64;
        let mut rtop = 0.0f64;
        let mut rstep = 0.0f64;
        let mut nx = 0i32;
        let mut ny = 0i32;
        let mut t1 = " ".repeat(60);
        let mut t2 = " ".repeat(60);
        let mut xl = " ".repeat(60);
        let mut yl = " ".repeat(60);
        let mut rl = " ".repeat(60);
        let mut aleg = " ".repeat(60);
        let mut icon = 0i32;
        let mut isym = 0i32;
        let mut idash = 0i32;
        let mut iccol = 0i32;
        let mut ithick = 1i32;
        let mut ishade = 0i32;
        let mut xpoint = 0.0f64;
        let mut nin = 0i32;

        //--loop over plots
        'l110: loop {
            let v = c.io.input.read(&[
                Kind::Int,
                Kind::Int,
                Kind::Real,
                Kind::Real,
                Kind::Real,
                Kind::Real,
                Kind::Real,
                Kind::Real,
                Kind::Real,
            ]);
            let iplot = geti(&v[0], 1);
            let iwcol = geti(&v[1], 0);
            let factx = getr(&v[2], 1.0);
            let facty = getr(&v[3], 1.0);
            let xll = getr(&v[4], 0.0);
            let yll = getr(&v[5], 0.0);
            let ww = getr(&v[6], xpage);
            let wh = getr(&v[7], ypage);
            let wr = getr(&v[8], 0.0);
            if iplot == 99 {
                break 'l110;
            }
            c.io.so(&format!(
                "\n {}\n\n{}\n{}\n{}\n{}\n{}\n{}\n{}\n{}\n{}",
                "-".repeat(49),
                li("iplot", iplot),
                li("iwcol", iwcol),
                le("factx", factx),
                le("facty", facty),
                lf("xll", xll),
                lf("yll", yll),
                lf("ww", ww),
                lf("wh", wh),
                lf("wr", wr)
            ));
            let mut ierrb = 0i32;

            //--if this is first plot on these axes
            //--read in title lines
            if iplot.abs() == 1 {
                let v = c.io.input.read(&[Kind::Char(60)]);
                t1 = get60(&v[0]);
                let v = c.io.input.read(&[Kind::Char(60)]);
                t2 = get60(&v[0]);
                c.io.so(&format!("\n{}{}\n{}{}", " ".repeat(12), t1, " ".repeat(12), t2));

                //--set up plot type and grids
                let v = c.io.input.read(&[Kind::Int, Kind::Int, Kind::Int, Kind::Int, Kind::Real, Kind::Real]);
                itype = geti(&v[0], 4);
                jtype = geti(&v[1], 0);
                igrid = geti(&v[2], 2);
                ileg = geti(&v[3], 0);
                xtag = getr(&v[4], 0.0);
                ytag = getr(&v[5], 0.0);
                c.io.so(&format!(
                    "\n{}\n{}\n{}\n{}",
                    li("itype", itype),
                    li("jtype", jtype),
                    li("igrid", igrid),
                    li("ileg", ileg)
                ));
                if ileg == 1 {
                    c.io.so(&format!("\n{}\n{}", le("xtag", xtag), le("ytag", ytag)));
                }
                i3d = 0;
                if itype <= 0 {
                    i3d = 1;
                    itype = -itype;
                }

                //--read in x-axis limits and label
                let v = c.io.input.read(&[Kind::Real, Kind::Real, Kind::Real]);
                let xlf = getr(&v[0], 0.0);
                let xh = getr(&v[1], 0.0);
                xstep = getr(&v[2], 0.0);
                let mut nz;
                if xlf == ZERO && xh == ZERO {
                    nz = 0;
                } else {
                    nz = 2;
                    if xstep != ZERO {
                        nz = 3;
                    }
                }
                if itype > 2 && nz >= 2 {
                    xstep = 1.0;
                }
                if nz > 0 && xstep == ZERO {
                    c.error("plotr", "error in axis input", " ");
                }
                xleft = xlf;
                xright = xh;
                let v = c.io.input.read(&[Kind::Char(60)]);
                xl = get60(&v[0]);
                nx = last_nonblank(&xl);
                c.io.so(&format!(
                    "\n{}\n{}\n{}\n xlabel ... {}",
                    le("xlo", xleft),
                    le("xhi", xright),
                    le("xstep", xstep),
                    xl
                ));

                //--read in y-axis limits and label
                let v = c.io.input.read(&[Kind::Real, Kind::Real, Kind::Real]);
                let yb = getr(&v[0], 0.0);
                let yt = getr(&v[1], 0.0);
                let yystep = getr(&v[2], 0.0);
                ystep = yystep;
                if yb == ZERO && yt == ZERO {
                    nz = 0;
                } else {
                    nz = 2;
                    if ystep != ZERO {
                        nz = 3;
                    }
                }
                if (itype == 2 || itype == 4) && nz >= 2 {
                    ystep = 1.0;
                }
                if nz > 0 && ystep == ZERO {
                    c.error("plotr", "error in axis input", " ");
                }
                ybot = yb;
                ytop = yt;
                let v = c.io.input.read(&[Kind::Char(60)]);
                yl = get60(&v[0]);
                ny = last_nonblank(&yl);
                c.io.so(&format!(
                    "\n{}\n{}\n{}\n ylabel ... {}",
                    le("ylo", ybot),
                    le("yhi", ytop),
                    le("ystep", ystep),
                    yl
                ));

                //--read in data for alternate y axis or z axis
                if jtype != 0 {
                    let v = c.io.input.read(&[Kind::Real, Kind::Real, Kind::Real]);
                    rbot = getr(&v[0], 0.0);
                    rtop = getr(&v[1], 0.0);
                    rstep = getr(&v[2], 0.0);
                    if rbot == ZERO && rtop == ZERO {
                        nz = 0;
                    } else {
                        nz = 2;
                        if rstep != ZERO {
                            nz = 3;
                        }
                    }
                    if rtop < rbot {
                        c.error("plotr", "error in axis input", " ");
                    }
                    if nz > 2 && rstep == ZERO {
                        c.error("plotr", "error in axis input", " ");
                    }
                    let v = c.io.input.read(&[Kind::Char(60)]);
                    rl = get60(&v[0]);
                    c.io.so(&format!(
                        "\n{}\n{}\n{}\n rlabel ... {}",
                        le("rlo", rbot),
                        le("rhi", rtop),
                        le("rstep", rstep),
                        rl
                    ));
                }
            }

            //--read data source for next curve
            let v = c.io.input.read(&[
                Kind::Int,
                Kind::Int,
                Kind::Int,
                Kind::Int,
                Kind::Int,
                Kind::Real,
                Kind::Int,
                Kind::Int,
                Kind::Int,
            ]);
            c.iverf = geti(&v[0], 0);
            nin = geti(&v[1], 0);
            let matd = geti(&v[2], 0);
            let mfd_c = geti(&v[3], 0);
            let mtd_c = geti(&v[4], 0);
            let temper = getr(&v[5], 0.0);
            let nth = geti(&v[6], 1);
            let ntp = geti(&v[7], 1);
            let nkh = geti(&v[8], 1);
            if c.iverf > 0 {
                if nin != ninl {
                    c.closz(ninl);
                }
                if nin != ninl {
                    c.openz(nin, 0);
                }
                ninl = nin;
                c.io.so(&format!(
                    "\n{}\n{}\n{}\n{}\n{}\n{}\n{}\n{}\n{}",
                    li("iverf", c.iverf),
                    li("nin", nin),
                    li("matd", matd),
                    li("mfd", mfd_c),
                    li("mtd", mtd_c),
                    le("temp", temper),
                    li("nth", nth),
                    li("ntp", ntp),
                    li("nkh", nkh)
                ));
                if (c.iverf > 1 && mfd_c == 3 && ntp > 1) || (c.iverf == 1 && ntp.abs() > 20) {
                    let v = c.io.input.read(&[
                        Kind::Int,
                        Kind::Int,
                        Kind::Int,
                        Kind::Int,
                        Kind::Int,
                        Kind::Real,
                        Kind::Int,
                        Kind::Int,
                        Kind::Int,
                    ]);
                    // iverf2 and nin2 have no default in the Fortran
                    let iverf2 = geti(&v[0], 0);
                    let nin2 = geti(&v[1], 0);
                    let matd2 = geti(&v[2], 0);
                    let mfd2 = geti(&v[3], 0);
                    let mut mtd2 = geti(&v[4], 0);
                    let temper2 = getr(&v[5], 0.0);
                    let nth2 = geti(&v[6], 1);
                    let ntp2 = geti(&v[7], 1);
                    let nkh2 = geti(&v[8], 1);
                    c.openz(nin2, 0);
                    if ntp == 3 && mtd_c == 0 {
                        mtd2 = mtd_c;
                    }
                    c.io.so(&format!(
                        "\n{}\n{}\n{}\n{}\n{}\n{}\n{}\n{}\n{}",
                        li("iverf2", iverf2),
                        li("nin2", nin2),
                        li("matd2", matd2),
                        li("mfd2", mfd2),
                        li("mtd2", mtd2),
                        le("temp2", temper2),
                        li("nth2", nth2),
                        li("ntp2", ntp2),
                        li("nkh2", nkh2)
                    ));
                }
            }

            //--read plotting parameters for next 2d curve
            if i3d == 0 {
                let v = c.io.input.read(&[Kind::Int, Kind::Int, Kind::Int, Kind::Int, Kind::Int, Kind::Int]);
                icon = geti(&v[0], 0);
                isym = geti(&v[1], 0);
                idash = geti(&v[2], 0);
                iccol = geti(&v[3], 0);
                ithick = geti(&v[4], 1);
                ishade = geti(&v[5], 0);
                c.io.so(&format!(
                    "\n{}\n{}\n{}\n{}\n{}\n{}",
                    li("icon", icon),
                    li("isym", isym),
                    li("idash", idash),
                    li("iccol", iccol),
                    li("ithick", ithick),
                    li("ishade", ishade)
                ));

                //--read in legend or tag title lines
                if ileg != 0 {
                    let v = c.io.input.read(&[Kind::Char(60)]);
                    aleg = get60(&v[0]);
                    if ileg == 1 {
                        c.io.so(&format!("\n legend ... {}", aleg));
                    }
                    if ileg == 2 {
                        let v = c.io.input.read(&[Kind::Real, Kind::Real, Kind::Real]);
                        xtag = getr(&v[0], 0.0);
                        ytag = getr(&v[1], 0.0);
                        xpoint = getr(&v[2], 0.0);
                        c.io.so(&format!(
                            "\n tag ...... {}\n{}\n{}\n{}",
                            aleg,
                            le("xtag", xtag),
                            le("ytag", ytag),
                            le("xpoint", xpoint)
                        ));
                    }
                }

            //--read parameters for plotting 3d surface
            } else {
                let v = c.io.input.read(&[Kind::Real, Kind::Real, Kind::Real, Kind::Real, Kind::Real, Kind::Real]);
                let xv = getr(&v[0], dxv);
                let yv = getr(&v[1], dyv);
                let zv = getr(&v[2], dzv);
                let x3 = getr(&v[3], dx3);
                let y3 = getr(&v[4], dy3);
                let z3 = getr(&v[5], dz3);
                let b = " ".repeat(40);
                c.io.so(&format!(
                    "\n{}\n{}{}\n{}{}\n{}\n{}{}\n{}{}",
                    lf("3d viewpoint", xv),
                    b,
                    ffmt::f(yv, 10, 3),
                    b,
                    ffmt::f(zv, 10, 3),
                    lf("3d workbox", x3),
                    b,
                    ffmt::f(y3, 10, 3),
                    b,
                    ffmt::f(z3, 10, 3)
                ));
            }

            let n: i32;
            if c.iverf == 0 {
                //--experimental data
                let v = c.io.input.read(&[Kind::Int]);
                let nform = geti(&v[0], 0);
                c.io.so(&format!("\n{}", li("data nform", nform)));

                //--for format zero
                //--loop thru input lines until an empty card is found
                let mut i = 0i32;
                ierrb = 0;
                loop {
                    i += 1;
                    let flag = -99.0f64;
                    let v = c.io.input.read(&[Kind::Real; 6]);
                    let z: Vec<f64> =
                        (0..6).map(|j| getr(&v[j], if j < 2 { flag } else { 0.0 })).collect();
                    if z[0] == flag && z[1] == flag {
                        break;
                    }
                    aa[ox + i] = z[0] * factx;
                    aa[oy + i] = z[1] * facty;
                    aa[odym + i] = z[2] * facty;
                    aa[odyp + i] = z[3] * facty;
                    if aa[odyp + i] == ZERO {
                        aa[odyp + i] = aa[odym + i];
                    }
                    aa[odxm + i] = z[4] * factx;
                    aa[odxp + i] = z[5] * factx;
                    if aa[odxp + i] == ZERO {
                        aa[odxp + i] = aa[odxm + i];
                    }
                    if aa[odym + i] != ZERO {
                        ierrb = 1;
                    }
                    if aa[odxm + i] != ZERO {
                        ierrb = 2;
                    }
                    if aa[odym + i] != ZERO && aa[odxm + i] != ZERO {
                        ierrb = 3;
                    }
                }
                n = i - 1;
            } else if i3d == 1 {
                // step 1: ENDF, PENDF and GENDF 3D plots are not yet ported
                continue 'l110;
            } else {
                // step 1: ENDF, PENDF and GENDF 2D data are not yet ported
                n = 0;
            }

            //--do plot (label 610)
            let factx1 = 1.0f64;
            let facty1 = 1.0f64;
            c.io.write_line(
                nplt,
                &format!(
                    "{}{}{}{}{}{}{}{}{}/ 2d plot",
                    ffmt::i(iplot, 4),
                    ffmt::i(iwcol, 8),
                    ffmt::f(factx1, 7, 2),
                    ffmt::f(facty1, 7, 2),
                    ffmt::f(xll, 7, 2),
                    ffmt::f(yll, 7, 2),
                    ffmt::f(ww, 7, 2),
                    ffmt::f(wh, 7, 2),
                    ffmt::f(wr, 7, 2)
                ),
            );
            if iplot.abs() <= 1 {
                if nx == 0 {
                    xl = pad60(xlabld);
                }
                if ny == 0 {
                    yl = pad60(ylabld);
                }
                c.io.write_line(nplt, &format!(" {}{}{}/", qu, t1, qu));
                // step 2: the automatic title (rname) when mtd=0
                c.io.write_line(nplt, &format!(" {}{}{}/", qu, t2, qu));
                c.io.write_line(
                    nplt,
                    &format!(
                        "{}{}{}{}{}{}/",
                        ffmt::i(itype, 6),
                        ffmt::i(jtype, 6),
                        ffmt::i(igrid, 6),
                        ffmt::i(ileg, 6),
                        ffmt::e1p(xtag, 13, 4),
                        ffmt::e1p(ytag, 13, 4)
                    ),
                );
                if xstep == ZERO {
                    c.io.write_line(nplt, "/");
                } else {
                    c.io.write_line(nplt, &e3(xleft, xright, xstep));
                }
                c.io.write_line(nplt, &format!(" {}{}{}/", qu, xl, qu));
                if ystep == ZERO {
                    c.io.write_line(nplt, "/");
                } else {
                    c.io.write_line(nplt, &e3(ybot, ytop, ystep));
                }
                c.io.write_line(nplt, &format!(" {}{}{}/", qu, yl, qu));
                if jtype > 0 {
                    if rstep == ZERO {
                        c.io.write_line(nplt, "/");
                    } else {
                        c.io.write_line(nplt, &e3(rbot, rtop, rstep));
                    }
                    c.io.write_line(nplt, &format!(" {}{}{}/", qu, rl, qu));
                }
            }
            c.io.write_line(nplt, "/");
            c.io.write_line(
                nplt,
                &format!(
                    "{}{}{}{}{}{}/",
                    ffmt::i(icon, 6),
                    ffmt::i(isym, 6),
                    ffmt::i(idash, 6),
                    ffmt::i(iccol, 6),
                    ffmt::i(ithick, 6),
                    ffmt::i(ishade, 8)
                ),
            );
            if ileg != 0 {
                c.io.write_line(nplt, &format!(" {}{}{}/", qu, aleg, qu));
            }
            if ileg == 2 {
                c.io.write_line(nplt, &e3(xtag, ytag, xpoint));
            }
            c.io.write_line(nplt, " 0/");
            for i in 1..=n {
                if ierrb == 0 {
                    c.io.write_line(
                        nplt,
                        &format!("{}{}/", ffmt::e1p(aa[ox + i], 16, 8), ffmt::e1p(aa[oy + i], 16, 8)),
                    );
                } else {
                    c.io.write_line(
                        nplt,
                        &format!(
                            "{}{}{}{}{}{}/",
                            ffmt::e1p(aa[ox + i], 16, 8),
                            ffmt::e1p(aa[oy + i], 16, 8),
                            ffmt::e1p(aa[odym + i], 16, 8),
                            ffmt::e1p(aa[odyp + i], 16, 8),
                            ffmt::e1p(aa[odxm + i], 16, 8),
                            ffmt::e1p(aa[odxp + i], 16, 8)
                        ),
                    );
                }
            }
            c.io.write_line(nplt, " /");
            // step 2: the ipass logic of the automatic reaction loop
            //--loop back for next curve
        }

        //--plotr is finished
        c.io.write_line(nplt, " 99/");
        c.closz(nplt);
        c.closz(nin);
        let time = c.timer();
        c.io.so(&format!("\n{}{}s\n {}*******", " ".repeat(69), ffmt::f(time, 8, 1), "*".repeat(70)));
    }
}

/// The position of the last non-blank character (0 for a blank string).
fn last_nonblank(s: &str) -> i32 {
    s.trim_end_matches(' ').len() as i32
}

/// A string blank-padded to 60 characters.
fn pad60(s: &str) -> String {
    format!("{:<60}", s)
}

/// `(1p,3e13.4,'/')`.
fn e3(a: f64, b: f64, c: f64) -> String {
    format!("{}{}{}/", ffmt::e1p(a, 13, 4), ffmt::e1p(b, 13, 4), ffmt::e1p(c, 13, 4))
}

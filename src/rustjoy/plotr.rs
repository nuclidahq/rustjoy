//! PLOTR: plot commands (for VIEWR) from ENDF, PENDF, GENDF or input
//! data, ported from NJOY2016 `plotr.f90` (module plotm).
//!
//! The routines keep the Fortran structure and 1-based indices. The main
//! routine has many `go to` statements; the port keeps them as a loop
//! over the label numbers. The saved variables of the Fortran routines
//! (which keep their values from one PLOTR run to the next) are the
//! fields of `Plotr`.
//!
//! Status (see `docs/PLOTR_PLAN.md`): steps 1 to 4.

#![allow(clippy::too_many_lines)]
#![allow(clippy::collapsible_if)]
#![allow(clippy::collapsible_else_if)]
#![allow(clippy::assign_op_pattern)]
#![allow(clippy::too_many_arguments)]
#![allow(unused_assignments)]

use crate::endf::Ctx;
use crate::farr::{F, RV};
use crate::ffmt;
use crate::fio::{geti, getr, Kind, Val};
use crate::fmath::{exp, int, log, log10, nint, pow, powi};
use crate::viewr::ascalv;

const MMAX: i32 = 20000; // same in plotr and viewr
const NWAMAX: usize = 45000;
const MAXAA: usize = 200000;
/// Extra words past the Fortran array sizes.
const SLACK: usize = 20000;
const ZERO: f64 = 0.0;
const TEN: f64 = 10.0;
const BIG_Z: f64 = 1.0e10;

/// A `character(60)` value read list-directed into `text=' '`. The
/// Fortran then keeps `text(1:n)` up to the last non-blank character, so
/// the result is the same 60 characters.
fn get60(v: &Option<Val>) -> String {
    let t: String = match v {
        Some(Val::Char(s)) => s.chars().take(60).collect(),
        _ => String::new(),
    };
    pad60(&t)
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
fn lfx(name: &str, v: f64) -> String {
    format!("{}{}", lab(name), ffmt::f(v, 10, 3))
}

/// The position of the last non-blank character (0 for a blank string).
fn last_nonblank(s: &str) -> i32 {
    s.trim_end_matches(' ').len() as i32
}

/// A string blank-padded (or cut) to 60 characters.
fn pad60(s: &str) -> String {
    let t: String = s.chars().take(60).collect();
    format!("{:<60}", t)
}

/// `(1p,3e13.4,'/')`.
fn e3(a: f64, b: f64, c: f64) -> String {
    format!("{}{}{}/", ffmt::e1p(a, 13, 4), ffmt::e1p(b, 13, 4), ffmt::e1p(c, 13, 4))
}

/// Saved variables of `getz`.
#[derive(Default)]
struct Getz {
    ntape: i32,
    jtape: [i32; 11],
    nrt: [i32; 11],
    npt: [i32; 11],
    irt: [i32; 11],
    ipt: [i32; 11],
    ip1t: [i32; 11],
    ip2t: [i32; 11],
    nbt: [i32; 11],
    nwt: [i32; 11],
    lt: i32,
}

/// Saved variables of `gety4`.
#[derive(Default)]
struct Gety4 {
    xlast: f64,
    ylast: f64,
    np: i32,
    ip: i32,
    na: i32,
    nal: i32,
}

/// Saved variables of `gety6`. `ylast` is not saved in the Fortran; it
/// keeps its stack value from one call to the next (see the plan notes).
#[derive(Default)]
struct Gety6 {
    xlast: f64,
    ylast: f64,
    nwtot: i32,
    nep: i32,
    ncyc: i32,
    lt: i32,
    ip1: i32,
    ip2: i32,
    ip: i32,
    nb: i32,
}

/// Saved variables of the PLOTR routines.
#[derive(Default)]
pub struct Plotr {
    gz: Getz,
    g4: Gety4,
    g6: Gety6,
    /// `intmu` of `ad3d`: not set for MF6 data in the Fortran, so it
    /// keeps the value of the call before.
    intmu: i32,
}

/// The plot frame that `ad3d`, `ed3d` and `gg3d` take from the main
/// routine (and in part change).
struct Frame {
    iplot: i32,
    iwcol: i32,
    itype: i32,
    jtype: i32,
    igrid: i32,
    xleft: f64,
    xright: f64,
    xstep: f64,
    ybot: f64,
    ytop: f64,
    ystep: f64,
    rbot: f64,
    rtop: f64,
    rstep: f64,
    t1: String,
    t2: String,
    xl: String,
    yl: String,
    rl: String,
    nx: i32,
    ny: i32,
    nr: i32,
    xv: f64,
    yv: f64,
    zv: f64,
    x3: f64,
    y3: f64,
    z3: f64,
    xll: f64,
    yll: f64,
    ww: f64,
    wh: f64,
    wr: f64,
}

impl Plotr {
    pub fn new() -> Self {
        Self::default()
    }

    /// Plot cross sections.
    pub fn plotr(&mut self, c: &mut Ctx) {
        let mut a = RV::new(NWAMAX + SLACK);
        // the x, y, b, dxm, dxp, dym and dyp arrays are equivalenced
        // into aa, as in the Fortran
        let mut aa = RV::new(MAXAA + SLACK);
        let ox = 0i32;
        let oy = MMAX;
        let ob = 2 * MMAX;
        let odxm = 3 * MMAX;
        let odxp = 4 * MMAX;
        let odym = 5 * MMAX;
        let odyp = 6 * MMAX;

        let xlabld = "<e>nergy (e<v)";
        let ylabld = "<c>ross section (barns)";
        let qu = "'";
        let eps = 1.0e-7f64;
        let delta = 1.26e0f64;
        let etop = 1.0e10f64;
        let tiny = 1.0e-33f64;
        let elow = 1.0e-5f64;
        let therm = 296.0e0f64;
        let sabmin = 1.0e-32f64;
        let big = 9.0e9f64;
        let small = 1.0e-12f64;
        // ten**(-15), a constant expression in the Fortran
        let tm15 = 1.0e-15f64;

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
            lfx("size", size),
            li("ipcol", ipcol)
        ));
        c.io.write_line(
            nplt,
            &format!("{}{}{}{} /", ffmt::i(lori, 2), ffmt::i(istyle, 2), ffmt::f(size, 8, 3), ffmt::i(ipcol, 8)),
        );
        //  default page size is paper size with 0.5in margins all around
        let (xpage, ypage) =
            if lori == 0 { (xpaper - xmarg, ypaper - ymarg) } else { (ypaper - xmarg, xpaper - ymarg) };

        // the locals of the Fortran routine (those without a value at the
        // start are 0 here)
        let (mut nb, mut nw) = (0i32, 0i32);
        let mut i3d = 0i32;
        let mut iplot = 0i32;
        let mut iwcol = 0i32;
        let mut ierrb = 0i32;
        let mut itype = 0i32;
        let mut jtype = 0i32;
        let mut igrid = 0i32;
        let mut ileg = 0i32;
        let mut nx = 0i32;
        let mut ny = 0i32;
        let mut nr = 0i32;
        let mut matd = 0i32;
        let mut mfd = 0i32;
        let mut mtd = 0i32;
        let mut nth = 0i32;
        let mut ntp = 0i32;
        let mut nkh = 0i32;
        let mut iauto = 0i32;
        let mut ipass = 0i32;
        let mut icon = 0i32;
        let mut isym = 0i32;
        let mut idash = 0i32;
        let mut iccol = 0i32;
        let mut ithick = 1i32;
        let mut ishade = 0i32;
        let mut ik;
        let mut mmf = 0i32;
        let mut lf = 0i32;
        let mut lep = 0i32;
        let mut lat = 0i32;
        let mut lasym = 0i32;
        let mut lln = 0i32;
        let mut int2;
        let mut lt;
        let mut l;
        let mut l2 = 1i32;
        let mut nt;
        let mut np = 0i32;
        let mut ll = 0i32;
        let mut nin = 0i32;
        let mut nnn = 0i32;
        let mut idis = 0i32;
        let mut ir = 0i32;
        let mut ip = 0i32;
        let mut jnoth = 0i32;
        let mut nlast = 0i32;
        let mut n = 0i32;
        let mut loc2 = 0i32;
        let mut iyauto = 0i32;
        let mut mthx;
        let mut nin2 = 0i32;
        let mut matd2 = 0i32;
        let mut mtd2 = 0i32;
        let mut iverf2 = 0i32;
        let mut mfd2 = 0i32;
        let mut lttt = 0i32;
        let mut jbase = 0i32;
        let mut locngn = 0i32;
        let mut sigig = 0.0f64;
        let mut locngg = 0i32;
        let mut ngn = 0i32;
        let mut ngg = 0i32;
        let mut ltt = 0i32;
        let mut law = 0i32;
        let (mut xv, mut yv, mut zv) = (0.0f64, 0.0f64, 0.0f64);
        let (mut x3, mut y3, mut z3) = (0.0f64, 0.0f64, 0.0f64);

        let mut factx = 1.0f64;
        let mut facty = 1.0f64;
        let mut xll = 0.0f64;
        let mut yll = 0.0f64;
        let mut ww = 0.0f64;
        let mut wh = 0.0f64;
        let mut wr = 0.0f64;
        let mut xtag = 0.0f64;
        let mut ytag = 0.0f64;
        let mut xstep = 0.0f64;
        let mut xleft = 0.0f64;
        let mut xright = 0.0f64;
        let mut yb = 0.0f64;
        let mut yt = 0.0f64;
        let mut ystep = 0.0f64;
        let mut yystep = 0.0f64;
        let mut ybot = 0.0f64;
        let mut ytop = 0.0f64;
        let mut rbot = 0.0f64;
        let mut rtop = 0.0f64;
        let mut rstep = 0.0f64;
        let mut xpoint = 0.0f64;
        let mut elt = 0.0f64;
        let mut eht = 0.0f64;
        let mut tnow;
        let mut test;
        let mut beta;
        let mut s;
        let mut temper = 0.0f64;
        let mut enow = 0.0f64;
        let mut yf = 0.0f64;
        let mut enext = 0.0f64;
        let mut ee1 = 0.0f64;
        let mut ee2 = 0.0f64;
        let mut thin = 0.0f64;
        let mut elast = 0.0f64;
        let mut temper2 = 0.0f64;
        let mut enxt = 0.0f64;
        let mut zz = 0.0f64;
        let mut z2 = 0.0f64;
        let mut itypx = 0i32;
        let mut t1 = pad60("");
        let mut t2 = pad60("");
        let mut xl = pad60("");
        let mut yl = pad60("");
        let mut rl = pad60("");
        let mut aleg = pad60("");

        // the plot frame passed to (and changed by) ad3d, ed3d and gg3d
        macro_rules! frame_in {
            () => {
                Frame {
                    iplot,
                    iwcol,
                    itype,
                    jtype,
                    igrid,
                    xleft,
                    xright,
                    xstep,
                    ybot,
                    ytop,
                    ystep,
                    rbot,
                    rtop,
                    rstep,
                    t1: t1.clone(),
                    t2: t2.clone(),
                    xl: xl.clone(),
                    yl: yl.clone(),
                    rl: rl.clone(),
                    nx,
                    ny,
                    nr,
                    xv,
                    yv,
                    zv,
                    x3,
                    y3,
                    z3,
                    xll,
                    yll,
                    ww,
                    wh,
                    wr,
                }
            };
        }
        macro_rules! frame_out {
            ($f:ident) => {
                jtype = $f.jtype;
                xleft = $f.xleft;
                xright = $f.xright;
                xstep = $f.xstep;
                ybot = $f.ybot;
                ytop = $f.ytop;
                ystep = $f.ystep;
                rbot = $f.rbot;
                rtop = $f.rtop;
                rstep = $f.rstep;
                t2 = $f.t2;
                xl = $f.xl;
                yl = $f.yl;
                rl = $f.rl;
                ny = $f.ny;
                nr = $f.nr;
            };
        }

        let mut lab = 110;
        loop {
            match lab {
                //--loop over plots
                110 => {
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
                    iplot = geti(&v[0], 1);
                    iwcol = geti(&v[1], 0);
                    factx = getr(&v[2], 1.0);
                    facty = getr(&v[3], 1.0);
                    xll = getr(&v[4], 0.0);
                    yll = getr(&v[5], 0.0);
                    ww = getr(&v[6], xpage);
                    wh = getr(&v[7], ypage);
                    wr = getr(&v[8], 0.0);
                    if iplot == 99 {
                        lab = 700;
                        continue;
                    }
                    c.io.so(&format!(
                        "\n {}\n\n{}\n{}\n{}\n{}\n{}\n{}\n{}\n{}\n{}",
                        "-".repeat(49),
                        li("iplot", iplot),
                        li("iwcol", iwcol),
                        le("factx", factx),
                        le("facty", facty),
                        lfx("xll", xll),
                        lfx("yll", yll),
                        lfx("ww", ww),
                        lfx("wh", wh),
                        lfx("wr", wr)
                    ));
                    ierrb = 0;

                    //--if this is first plot on these axes
                    //--read in title lines
                    if iplot.abs() == 1 {
                        self.cards_axes(
                            c,
                            &mut t1,
                            &mut t2,
                            &mut itype,
                            &mut jtype,
                            &mut igrid,
                            &mut ileg,
                            &mut xtag,
                            &mut ytag,
                            &mut i3d,
                            &mut xleft,
                            &mut xright,
                            &mut xstep,
                            &mut xl,
                            &mut nx,
                        );
                        //--read in y-axis limits and label
                        let v = c.io.input.read(&[Kind::Real, Kind::Real, Kind::Real]);
                        yb = getr(&v[0], 0.0);
                        yt = getr(&v[1], 0.0);
                        yystep = getr(&v[2], 0.0);
                        iyauto = 0;
                        ystep = yystep;
                        let mut nz;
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
                            nr = last_nonblank(&rl);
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
                    nin2 = 0;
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
                    matd = geti(&v[2], 0);
                    mfd = geti(&v[3], 0);
                    mtd = geti(&v[4], 0);
                    temper = getr(&v[5], 0.0);
                    nth = geti(&v[6], 1);
                    ntp = geti(&v[7], 1);
                    nkh = geti(&v[8], 1);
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
                            li("mfd", mfd),
                            li("mtd", mtd),
                            le("temp", temper),
                            li("nth", nth),
                            li("ntp", ntp),
                            li("nkh", nkh)
                        ));
                        iauto = 0;
                        if mtd == 0 {
                            iauto = 1;
                        }
                        ipass = 0;
                        if (c.iverf > 1 && mfd == 3 && ntp > 1) || (c.iverf == 1 && ntp.abs() > 20) {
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
                            // iverf2 has no default in the Fortran
                            iverf2 = geti(&v[0], iverf2);
                            nin2 = geti(&v[1], 0);
                            matd2 = geti(&v[2], 0);
                            mfd2 = geti(&v[3], 0);
                            mtd2 = geti(&v[4], 0);
                            temper2 = getr(&v[5], 0.0);
                            let nth2 = geti(&v[6], 1);
                            let ntp2 = geti(&v[7], 1);
                            let nkh2 = geti(&v[8], 1);
                            c.openz(nin2, 0);
                            if ntp == 3 && mtd == 0 {
                                mtd2 = mtd;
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
                        let v =
                            c.io.input.read(&[Kind::Real, Kind::Real, Kind::Real, Kind::Real, Kind::Real, Kind::Real]);
                        xv = getr(&v[0], dxv);
                        yv = getr(&v[1], dyv);
                        zv = getr(&v[2], dzv);
                        x3 = getr(&v[3], dx3);
                        y3 = getr(&v[4], dy3);
                        z3 = getr(&v[5], dz3);
                        let b = " ".repeat(40);
                        c.io.so(&format!(
                            "\n{}\n{}{}\n{}{}\n{}\n{}{}\n{}{}",
                            lfx("3d viewpoint", xv),
                            b,
                            ffmt::f(yv, 10, 3),
                            b,
                            ffmt::f(zv, 10, 3),
                            lfx("3d workbox", x3),
                            b,
                            ffmt::f(y3, 10, 3),
                            b,
                            ffmt::f(z3, 10, 3)
                        ));
                    }

                    //--branch to appropriate data type
                    if c.iverf == 0 {
                        lab = 500;
                        continue;
                    }
                    if c.iverf == 1 {
                        lab = 400;
                        continue;
                    }

                    //--endf or pendf data
                    //--locate desired tabulation
                    c.repoz(nin);
                    c.tpidio(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                    if nin2 != 0 {
                        c.repoz(nin2);
                        c.tpidio(nin2, 0, 0, &mut a.all(), &mut nb, &mut nw);
                    }
                    elt = xleft / factx;
                    eht = xright / factx;
                    let mut idone = 0;
                    while idone == 0 {
                        c.contio(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                        if c.math < 0 {
                            let strng = format!(
                                "1desired mat and temp not found {}{}",
                                ffmt::i(matd, 4),
                                ffmt::f(temper, 10, 1)
                            );
                            c.error("plotr", &strng, " ");
                        }
                        if c.math == matd {
                            if mfd == 7 {
                                idone = 1;
                            } else {
                                if c.iverf >= 5 {
                                    c.contio(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                                }
                                if c.iverf >= 6 {
                                    c.contio(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                                }
                                c.contio(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                                let tem = a[1];
                                if (tem - temper).abs() <= temper / 1000.0 {
                                    idone = 1;
                                }
                            }
                        }
                        if idone == 0 {
                            c.tomend(nin, 0, 0, &mut a.all());
                        }
                    }
                    if nin2 != 0 {
                        idone = 0;
                        while idone == 0 {
                            c.contio(nin2, 0, 0, &mut a.all(), &mut nb, &mut nw);
                            if c.math < 0 {
                                let strng = format!(
                                    "desired mat2 and temp2 not found {}{}",
                                    ffmt::i(matd2, 4),
                                    ffmt::f(temper2, 10, 1)
                                );
                                c.error("plotr", &strng, " ");
                            }
                            if c.math == matd2 {
                                if mfd2 == 7 {
                                    idone = 1;
                                } else {
                                    if iverf2 >= 5 {
                                        c.contio(nin2, 0, 0, &mut a.all(), &mut nb, &mut nw);
                                    }
                                    if iverf2 >= 6 {
                                        c.contio(nin2, 0, 0, &mut a.all(), &mut nb, &mut nw);
                                    }
                                    c.contio(nin2, 0, 0, &mut a.all(), &mut nb, &mut nw);
                                    let tem = a[1];
                                    if (tem - temper2).abs() <= temper2 / 1000.0 {
                                        idone = 1;
                                    }
                                }
                            }
                            if idone == 0 {
                                c.tomend(nin2, 0, 0, &mut a.all());
                            }
                        }
                    }
                    lab = 320;
                }

                //--auto reaction loop goes through here.
                320 => {
                    c.findf(matd, mfd, mtd, nin);
                    if nin2 != 0 {
                        c.findf(matd2, mfd2, mtd2, nin2);
                    }
                    lab = 321;
                }
                321 => {
                    c.contio(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                    mthx = c.mth;
                    if nin2 != 0 {
                        c.contio(nin2, 0, 0, &mut a.all(), &mut nb, &mut nw);
                        mtd2 = c.mth;
                        while mthx < mtd2 && c.mfh > 0 {
                            c.tosend(nin, 0, 0, &mut a.all());
                            c.contio(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                            mthx = c.mth;
                        }
                        while mtd2 < mthx && c.mfh > 0 {
                            c.tosend(nin2, 0, 0, &mut a.all());
                            c.contio(nin2, 0, 0, &mut a.all(), &mut nb, &mut nw);
                            mtd2 = c.mth;
                        }
                    }
                    if c.mfh == 0 && iauto == 1 {
                        lab = 110;
                        continue;
                    }
                    mtd = mthx;
                    if nin2 != 0 {
                        mtd2 = c.mth;
                    }
                    if iauto > 0 && ipass == 0 {
                        eht = 0.0;
                    }
                    if iauto > 0 {
                        elt = 0.0;
                        xleft = 0.0;
                        xright = 0.0;
                        xstep = 0.0;
                        ybot = 0.0;
                        ytop = 0.0;
                        ystep = 0.0;
                        iyauto = 0;
                        if ntp == 3 && yb != ZERO {
                            ybot = yb;
                        }
                        if ntp == 3 && yt != ZERO {
                            ytop = yt;
                        }
                        if ntp == 3 && yystep != ZERO {
                            ystep = yystep;
                        }
                        if ybot != 0.0 && ytop != 0.0 {
                            iyauto = 1;
                        }
                    }
                    ik = 1;
                    mmf = 3;
                    if i3d == 1 {
                        lab = 2300;
                        continue;
                    }

                    //--endf or pendf 2d plots
                    if mfd == 3 {
                        lab = 1409;
                        continue;
                    }
                    if mfd == 4 {
                        mmf = mfd;
                        lab = 1409;
                        continue;
                    }
                    if mfd == 7 {
                        lab = 1410;
                        continue;
                    }

                    //--curves from file5, file15, or file6
                    if mfd == 5 || mfd == 15 || mfd == 6 {
                        lttt = c.l2h;
                        mmf = mfd;
                        let mut idone = 0;
                        while idone == 0 {
                            if lttt != 5 {
                                c.tab1io(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                                lf = c.l2h;
                                if mfd != 6 && lf != 1 {
                                    c.error("plotr", "lf=1 only for mf5 or mf15.", " ");
                                }
                                if mfd == 6 && lf != 1 && lf != 7 {
                                    c.error("plotr", "lf=1 or 7 only for file6.", " ");
                                }
                                if lf == 7 {
                                    mmf = 1;
                                }
                            }
                            c.tab2io(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                            lep = c.l2h;
                            if lttt == 5 {
                                lep = 2;
                            }
                            if ik == nkh {
                                idone = 1;
                            } else {
                                let net = c.n2h;
                                let mut iet = 1;
                                while iet < net {
                                    if lf != 7 {
                                        if mfd != 6 {
                                            c.tab1io(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                                        }
                                        if mfd == 6 {
                                            c.listio(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                                        }
                                        while nb != 0 {
                                            c.moreio(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                                        }
                                    } else {
                                        skip_law7(c, nin, &mut a, &mut nb, &mut nw);
                                    }
                                    iet += 1;
                                }
                                ik += 1;
                            }
                        }
                    }
                    let mut ith = 1;
                    while ith != nth {
                        if lf != 7 {
                            if mfd != 6 {
                                c.tab1io(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                            }
                            if mfd == 6 {
                                c.listio(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                            }
                            while nb != 0 {
                                c.moreio(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                            }
                        } else {
                            skip_law7(c, nin, &mut a, &mut nb, &mut nw);
                        }
                        ith += 1;
                    }
                    if lf == 7 {
                        c.tab2io(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                        let mut imu = 1;
                        let mut idone = 0;
                        while idone == 0 {
                            if imu == ntp {
                                idone = 1;
                            } else {
                                c.tab1io(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                                while nb != 0 {
                                    c.moreio(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                                }
                                imu += 1;
                            }
                        }
                    }
                    lab = 1409;
                }

                //--curves from file7
                1410 => {
                    mmf = 7;
                    lat = c.l2h;
                    lasym = c.n1h;
                    c.listio(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                    lln = c.l1h;
                    c.tab2io(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                    let nbeta = c.n2h;
                    int2 = nint(a[8]);
                    if ntp > 1 {
                        //--label 1440: s(alpha,beta) vs beta at one alpha
                        l2 = c.npage + 50;
                        a[l2] = 0.0;
                        a[l2 + 1] = 0.0;
                        a[l2 + 2] = 0.0;
                        a[l2 + 3] = 0.0;
                        a[l2 + 4] = 1.0;
                        a[l2 + 5] = nbeta as f64;
                        a[l2 + 6] = nbeta as f64;
                        if lln == 1 {
                            int2 += 1;
                        }
                        a[l2 + 7] = int2 as f64;
                        for ibeta in 1..=nbeta {
                            l = 1;
                            let mut ithere = 0;
                            c.tab1io(nin, 0, 0, &mut a.at(l), &mut nb, &mut nw);
                            tnow = c.c1h;
                            lt = c.l1h;
                            nt = 0;
                            nr = c.n1h;
                            l += nw;
                            while nb != 0 {
                                c.moreio(nin, 0, 0, &mut a.at(l), &mut nb, &mut nw);
                                l += nw;
                            }
                            while nt <= lt {
                                if nt != 0 {
                                    ll = l;
                                    c.listio(nin, 0, 0, &mut a.at(l), &mut nb, &mut nw);
                                    tnow = c.c1h;
                                    np = c.n1h;
                                    l += nw;
                                    while nb != 0 {
                                        c.moreio(nin, 0, 0, &mut a.at(l), &mut nb, &mut nw);
                                        l += nw;
                                    }
                                    l = ll;
                                }
                                // .01 is a default (single precision) real
                                if (temper - tnow).abs() < 0.01f32 as f64 {
                                    a[l2 + 6 + 2 * ibeta] = a[2];
                                    if lasym > 0 {
                                        aa[ox + ibeta] = a[2] * factx;
                                    }
                                    if nt == 0 {
                                        yf = a[6 + 2 * nr + 2 * nth];
                                    }
                                    if nt > 0 {
                                        yf = a[ll + 5 + nth];
                                    }
                                    if lln == 1 {
                                        yf = exp(yf);
                                    }
                                    beta = a[2];
                                    if lat == 1 {
                                        beta = beta * therm / temper;
                                    }
                                    if nkh == 2 {
                                        yf = yf * exp(beta / 2.0);
                                    }
                                    if nkh == 3 {
                                        yf = yf * exp(-beta / 2.0);
                                    }
                                    if yf < sabmin {
                                        yf = sabmin;
                                    }
                                    a[l2 + 7 + 2 * ibeta] = yf;
                                    if lasym > 0 {
                                        aa[oy + ibeta] = yf * facty;
                                    }
                                    ithere = 1;
                                }
                                nt += 1;
                            }
                            if ithere == 0 {
                                c.error("plotr", "temperature not found", " ");
                            }
                        }
                        if lasym == 0 {
                            lab = 1409;
                            continue;
                        }
                        n = nbeta;
                        lab = 610;
                        continue;
                    }
                    let mut ibeta = 1;
                    let mut idone = 0;
                    while idone == 0 {
                        if ibeta == nth {
                            idone = 1;
                        } else {
                            c.tab1io(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                            lt = c.l1h;
                            while nb != 0 {
                                c.moreio(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                            }
                            if lt != 0 {
                                for _ in 1..=lt {
                                    c.listio(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                                    while nb != 0 {
                                        c.moreio(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                                    }
                                }
                            }
                            ibeta += 1;
                            if ibeta > nbeta {
                                c.error("plotr", "illegal nth for mf7", " ");
                            }
                        }
                    }
                    l = 1;
                    l2 = 1;
                    c.tab1io(nin, 0, 0, &mut a.at(l), &mut nb, &mut nw);
                    tnow = c.c1h;
                    lt = c.l1h;
                    nt = 0;
                    nr = c.n1h;
                    np = c.n2h;
                    l += nw;
                    while nb != 0 {
                        // as in the Fortran, l does not move here
                        c.moreio(nin, 0, 0, &mut a.at(l), &mut nb, &mut nw);
                    }
                    idone = 0;
                    while idone == 0 {
                        test = 1.0;
                        test = test / 10.0 + tnow / 100.0;
                        if (temper - tnow).abs() < test {
                            idone = 1;
                        } else {
                            ll = l;
                            c.listio(nin, 0, 0, &mut a.at(l), &mut nb, &mut nw);
                            tnow = c.c1h;
                            np = c.n1h;
                            l += nw;
                            while nb != 0 {
                                c.moreio(nin, 0, 0, &mut a.at(l), &mut nb, &mut nw);
                                l += nw;
                            }
                            for i in 1..=np {
                                a[6 + 2 * nr + 2 * i] = a[ll + 5 + i];
                            }
                            l = ll;
                            nt += 1;
                            if nt > lt {
                                c.error("plotr", "temperature not found", " ");
                            }
                        }
                    }
                    beta = a[2];
                    if lat == 1 {
                        beta = beta * therm / temper;
                    }
                    for i in 1..=np {
                        s = a[6 + 2 * nr + 2 * i];
                        if lln == 1 {
                            s = exp(s);
                        }
                        if nkh == 2 {
                            s = s * exp(beta / 2.0);
                        }
                        if nkh == 3 {
                            s = s * exp(-beta / 2.0);
                        }
                        if s < sabmin {
                            s = sabmin;
                        }
                        a[6 + 2 * nr + 2 * i] = s;
                    }
                    if lln != 0 {
                        for i in 1..=nr {
                            a[5 + 2 * i] = a[5 + 2 * i] + 1.0;
                        }
                    }
                    lab = 1409;
                }

                1409 => {
                    nnn = 0;
                    enow = 0.0;
                    if mmf == 4 {
                        self.gety4(c, enow, &mut enext, &mut idis, &mut yf, nth, nin, &mut a.all());
                    } else if mmf == 6 {
                        self.gety6(
                            c,
                            ntp,
                            enow,
                            &mut enext,
                            &mut idis,
                            &mut yf,
                            nin,
                            &mut a.all(),
                            lep,
                            lf,
                            &mut aa.at(ob + 1),
                            1,
                        );
                        enext = enext - enext / 10000.0;
                    } else if mmf == 7 {
                        ir = 1;
                        ip = 2;
                        c.terpa(&mut yf, ZERO, &mut enext, &mut idis, &a.at(l2), &mut ip, &mut ir);
                    } else if nin2 != 0 {
                        enext = big;
                        let reset = -1.0f64;
                        loc2 = 50 + c.npage;
                        self.getz(c, reset, &mut enxt, &mut idis, &mut zz, 0, &mut a.all());
                        self.getz(c, enow, &mut enxt, &mut idis, &mut zz, nin, &mut a.all());
                        if enxt < enext {
                            enext = enxt;
                        }
                        self.getz(c, enow, &mut enxt, &mut idis, &mut zz, nin2, &mut a.at(loc2));
                        nnn = nint(a[loc2 + 5]);
                        if enxt < enext {
                            enext = enxt;
                        }
                    } else {
                        c.gety1(enow, &mut enext, &mut idis, &mut yf, nin, &mut a.all());
                        nnn = nint(a[6]);
                    }
                    if enext < elt {
                        enext = elt;
                    }
                    if enext == ZERO {
                        enext = elow;
                    }
                    jnoth = 0;
                    // 1.e3 is a default (single precision) real
                    if enext < 1.0e3f32 as f64 {
                        jnoth = 1;
                    }
                    ipass += 1;
                    ee1 = 0.0;
                    ee2 = 0.0;

                    //--if necessary, find last point in frame
                    if eht > ZERO {
                        lab = 335;
                        continue;
                    }
                    let mut iii = 0;
                    let mut idone = 0;
                    while idone == 0 {
                        enow = enext;
                        iii += 1;
                        if mmf == 4 {
                            self.gety4(c, enow, &mut enext, &mut idis, &mut yf, nth, nin, &mut a.all());
                        } else if mmf == 6 {
                            self.gety6(
                                c,
                                ntp,
                                enow,
                                &mut enext,
                                &mut idis,
                                &mut yf,
                                nin,
                                &mut a.all(),
                                lep,
                                lf,
                                &mut aa.at(ob + 1),
                                1,
                            );
                        } else if mmf == 7 {
                            ir = 1;
                            ip = 2;
                            c.terpa(&mut yf, enow, &mut enext, &mut idis, &a.at(l2), &mut ip, &mut ir);
                        } else if nin2 != 0 {
                            self.getz(c, enow, &mut enext, &mut idis, &mut zz, nin2, &mut a.at(loc2));
                            if jnoth == 1 && nnn > 3000 {
                                if iii == 300 {
                                    ee1 = enow;
                                }
                                if iii == nnn - 500 {
                                    ee2 = enow;
                                }
                            }
                        } else {
                            c.gety1(enow, &mut enext, &mut idis, &mut yf, nin, &mut a.all());
                            if jnoth == 1 && nnn > 3000 {
                                if iii == 300 {
                                    ee1 = enow;
                                }
                                if iii == nnn - 500 {
                                    ee2 = enow;
                                }
                            }
                        }
                        eht = enow;
                        if enext >= etop - etop / 1000.0 {
                            idone = 1;
                        }
                    }
                    lab = 320;
                }

                //--find first point in frame
                //--and set up thinning/thickening logic
                335 => {
                    enow = enext;
                    if ee1 > tiny {
                        let jj = int(log10(ee1));
                        ee1 = powi(TEN, jj);
                    }
                    if ee2 > tiny {
                        let jj = int(log10(ee2));
                        ee2 = powi(TEN, jj);
                    }
                    if iauto > 0 {
                        itype = 1;
                        if jnoth == 1 && ipass > 2 {
                            itype = 4;
                        }
                        if ipass > 2 && ee1 == ZERO {
                            ipass = 5;
                        }
                        if jnoth == 1 && ee1 > ZERO && ipass == 4 {
                            elt = ee1;
                            eht = ee1 * 100.0;
                            if eht > ee2 {
                                eht = ee2;
                            }
                            xleft = elt;
                            xright = eht;
                            xstep = 1.0;
                            if eht == ee2 {
                                ipass = 5;
                            }
                        }
                        if jnoth == 1 && ee1 > ZERO && ipass == 5 {
                            elt = ee1 * 100.0;
                            eht = ee2;
                            xleft = elt;
                            xright = eht;
                            xstep = 1.0;
                        }
                        if itype == 4 && ntp == 3 && iyauto != 0 {
                            itype = 3;
                        }
                    }
                    if elt == ZERO {
                        elt = enext;
                    }
                    if elt > enow {
                        enow = elt;
                    }
                    if itype != 3 && itype != 4 {
                        thin = (eht - elt) / (MMAX - 500) as f64;
                    } else {
                        thin = pow(TEN, log10(eht / elt) / (MMAX - 500) as f64);
                    }
                    self.value(
                        c, mmf, ntp, enow, &mut enext, &mut idis, &mut yf, nth, nin, nin2, loc2, lep, lf, l2,
                        &mut enxt, &mut zz, &mut z2, &mut a, &mut aa, ob, big, small, &mut ip, &mut ir,
                    );
                    itypx = itype;
                    if iplot < -1 {
                        if jtype == 1 {
                            if itype == 2 {
                                itypx = 1;
                            }
                            if itype == 4 {
                                itypx = 3;
                            }
                        } else {
                            if itype == 1 {
                                itypx = 2;
                            }
                            if itype == 3 {
                                itypx = 4;
                            }
                        }
                    }
                    if itypx == 2 || itypx == 4 {
                        test = tm15;
                        if yf <= test {
                            yf = test;
                        }
                        if enext > delta * enow {
                            enext = delta * enow;
                        }
                    }
                    n = 1;
                    aa[ox + n] = enow * factx;
                    aa[oy + n] = yf * facty;
                    elast = enow;
                    nlast = n;
                    test = enext - enext / 10000.0;
                    if idis != 0 && test > enow {
                        enext = test;
                    }
                    lab = 360;
                }

                //--retrieve rest of points in frame
                //--thin or thicken as necessary
                360 => {
                    if enext <= eht {
                        lab = 370;
                        continue;
                    }
                    if (enow - eht).abs() <= eps {
                        lab = 390;
                        continue;
                    }
                    if enext > eht && enow < eht {
                        enext = eht;
                    }
                    if enext == eht {
                        lab = 370;
                        continue;
                    }
                    lab = 390;
                }
                370 => {
                    enow = enext;
                    self.value(
                        c, mmf, ntp, enow, &mut enext, &mut idis, &mut yf, nth, nin, nin2, loc2, lep, lf, l2,
                        &mut enxt, &mut zz, &mut z2, &mut a, &mut aa, ob, big, small, &mut ip, &mut ir,
                    );
                    test = etop - etop / 100.0;
                    if enext > test && yf > ZERO {
                        enext = enow + enow / 10000.0;
                    }
                    if enext > test && eht > enext {
                        eht = enow;
                    }
                    test = enow + enow / 1000.0;
                    if idis != 0 && enext > test {
                        enext = enext - enext / 10000.0;
                    }
                    if itypx == 3 || itypx == 4 {
                        lab = 375;
                        continue;
                    }
                    if idis > 0 {
                        lab = 380;
                        continue;
                    }
                    let yn = aa[oy + n];
                    if itypx == 1 {
                        if yf == ZERO && yn > ZERO {
                            lab = 380;
                            continue;
                        }
                        if yf > ZERO && yn == ZERO {
                            lab = 380;
                            continue;
                        }
                    } else {
                        test = tm15;
                        if yf <= test {
                            yf = test;
                        }
                        if yf == test && yn > test {
                            lab = 380;
                            continue;
                        }
                        if yf > test && yn == test {
                            lab = 380;
                            continue;
                        }
                    }
                    if enext >= enow + thin {
                        lab = 380;
                        continue;
                    }
                    if enow < elast + thin {
                        lab = 370;
                        continue;
                    }
                    lab = 380;
                }
                375 => {
                    if idis > 0 {
                        lab = 380;
                        continue;
                    }
                    let yn = aa[oy + n];
                    if itypx == 3 {
                        if yf == ZERO && yn > ZERO {
                            lab = 380;
                            continue;
                        }
                        if yf > ZERO && yn == ZERO {
                            lab = 380;
                            continue;
                        }
                    } else {
                        test = tm15;
                        if yf <= test {
                            yf = test;
                        }
                        if yf == test && yn > test {
                            lab = 380;
                            continue;
                        }
                        if yf > test && yn == test {
                            lab = 380;
                            continue;
                        }
                    }
                    if enext >= thin * elast {
                        lab = 380;
                        continue;
                    }
                    if enow < thin * elast {
                        lab = 370;
                        continue;
                    }
                    lab = 380;
                }
                380 => {
                    n += 1;
                    if n > MMAX {
                        c.error("plotr", "storage exceeded1", " ");
                    }
                    aa[ox + n] = enow * factx;
                    aa[oy + n] = yf * facty;
                    if enext > delta * enow {
                        enext = delta * enow;
                    }
                    if itypx != 3 && itypx != 4 {
                        if enext < enow + thin {
                            enext = enow + thin;
                        }
                    } else {
                        if delta < thin {
                            enext = thin * enow;
                        }
                    }
                    elast = enow;
                    if yf != ZERO && itypx != 2 && itypx != 4 {
                        nlast = n;
                    }
                    test = tm15;
                    if yf != test && itype != 1 && itype != 3 {
                        nlast = n;
                    }
                    lab = 360;
                }
                390 => {
                    if nlast < n {
                        n = nlast + 1;
                    }
                    c.tosend(nin, 0, 0, &mut a.all());
                    if nin2 != 0 {
                        c.tosend(nin2, 0, 0, &mut a.all());
                    }

                    //--for automatic linear plots of non-threshold reactions,
                    //--readjust the vertical scale to make high-energy data show up
                    if iauto != 0 {
                        if itype <= 2 && iyauto == 0 {
                            test = 1.0;
                            if aa[ox + 1] / factx <= test {
                                let etmax = aa[ox + n - 1];
                                let mut st1 = 0.0f64;
                                let mut st2 = 0.0f64;
                                let mut st3 = 0.0f64;
                                let st4 = aa[oy + n - 1];
                                for i in 1..=n {
                                    let (xi, yi) = (aa[ox + i], aa[oy + i]);
                                    if xi > etmax / 5.0 && yi > st1 {
                                        st1 = yi;
                                    }
                                    if xi > etmax / 3.0 && yi > st2 {
                                        st2 = yi;
                                    }
                                    if xi > etmax / 2.0 && yi > st3 {
                                        st3 = yi;
                                    }
                                }
                                let mut stmax = st1 + st1 / 10.0;
                                if stmax > 50.0 * st4 {
                                    stmax = st2 + st2 / 10.0;
                                }
                                if stmax < st3 {
                                    stmax = st3;
                                }
                                let mut stmin = 0.0f64;
                                let major = ascalv(4, &mut stmin, &mut stmax);
                                let ststp = stmax / major as f64;
                                ybot = 0.0;
                                ytop = stmax;
                                ystep = ststp;
                            }
                        }
                    }
                    lab = 610;
                }

                //--endf or pendf 3d plots
                2300 => {
                    law = 0;
                    if mfd == 4 {
                        lab = 2410;
                        continue;
                    }
                    if mfd == 5 {
                        lab = 2510;
                        continue;
                    }
                    if mfd == 7 {
                        lab = 2610;
                        continue;
                    }
                    if mfd == 6 && (221..=250).contains(&mtd) {
                        lab = 2520;
                        continue;
                    }
                    let nsk = nkh - 1;
                    if nsk != 0 {
                        for _ in 1..=nsk {
                            c.tab1io(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                            law = c.l2h;
                            c.tab2io(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                            let ne = c.n2h;
                            for _ in 1..=ne {
                                if law != 7 {
                                    c.listio(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                                    while nb != 0 {
                                        c.moreio(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                                    }
                                } else {
                                    skip_law7(c, nin, &mut a, &mut nb, &mut nw);
                                }
                            }
                        }
                    }
                    c.tab1io(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                    law = c.l2h;
                    lab = match law {
                        0 | 3 | 4 => 2380,
                        1 | 7 => 2520,
                        2 => 2415,
                        _ => c.error("plotr", "illegal mf6 law.", " "),
                    };
                }

                //--no distribution
                2380 => {
                    let strng = format!("for mf6/mt{}", ffmt::i(mtd, 3));
                    c.mess("plotr", "no distribution, no plot", &strng);
                    c.tosend(nin, 0, 0, &mut a.all());
                    lab = if iauto > 0 { 321 } else { 110 };
                }

                //--mf4 and mf6 angular distributions
                2410 | 2415 => {
                    if lab == 2410 {
                        ltt = c.l2h;
                        c.listio(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                        while nb != 0 {
                            c.moreio(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                        }
                    }
                    let mut f = frame_in!();
                    self.ad3d(c, nin, nplt, iauto, mfd, mtd, ltt, &mut f, &mut aa, &mut a);
                    frame_out!(f);
                    lab = if iauto > 0 { 321 } else { 110 };
                }

                //--mf5 or mf6 energy distribution plots
                2510 => {
                    c.tab1io(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                    lf = c.l2h;
                    if lf == 1 {
                        lab = 2520;
                        continue;
                    }
                    c.mess("plotr", "can only plot mf5/lf1", " ");
                    c.tosend(nin, 0, 0, &mut a.all());
                    lab = if iauto > 0 { 321 } else { 110 };
                }
                2520 => {
                    let mut f = frame_in!();
                    self.ed3d(c, nin, nplt, iauto, mfd, mtd, law, &mut f, &mut aa, &mut a);
                    frame_out!(f);
                    lab = if iauto > 0 { 321 } else { 110 };
                }

                //--mf7 s(alapha,beta) 3d plots
                2610 => {
                    c.error("plotr", "3d mf7 plots not available", " ");
                }

                //--gendf data
                //--locate desired material and temperature
                400 => {
                    c.repoz(nin);
                    c.tpidio(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                    if nin2 != 0 {
                        c.repoz(nin2);
                        c.tpidio(nin2, 0, 0, &mut a.all(), &mut nb, &mut nw);
                    }
                    jnoth = 0;
                    let mut loc;
                    // label 410
                    loop {
                        c.contio(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                        if c.math == matd {
                            // label 430
                            loc = 7;
                            c.listio(nin, 0, 0, &mut a.at(loc), &mut nb, &mut nw);
                            let temp = a[7];
                            test = 1.0;
                            test = test / 1000.0;
                            if (temp - temper).abs() < test {
                                break;
                            }
                            c.tomend(nin, 0, 0, &mut a.all());
                            continue;
                        }
                        if c.math < 0 {
                            let strng = format!(
                                "2desired mat and temp not found {}{}",
                                ffmt::i(matd, 4),
                                ffmt::f(temper, 10, 1)
                            );
                            c.error("plotr", &strng, " ");
                        }
                        if c.mfh == 0 {
                            continue;
                        }
                        c.tomend(nin, 0, 0, &mut a.all());
                    }
                    // label 440
                    while nb != 0 {
                        loc += nw;
                        c.moreio(nin, 0, 0, &mut a.at(loc), &mut nb, &mut nw);
                    }
                    if nin2 != 0 {
                        // label 441
                        loop {
                            loc += nw;
                            loc2 = loc;
                            c.contio(nin2, 0, 0, &mut a.at(loc), &mut nb, &mut nw);
                            if c.math == matd2 {
                                // label 442
                                loc += 6;
                                c.listio(nin2, 0, 0, &mut a.at(loc), &mut nb, &mut nw);
                                let temp = a[loc];
                                test = 1.0;
                                test = test / 1000.0;
                                if (temp - temper).abs() < test {
                                    break;
                                }
                                c.tomend(nin2, 0, 0, &mut a.at(loc));
                                continue;
                            }
                            if c.math < 0 {
                                // as in the Fortran, the message gives matd
                                let strng = format!(
                                    "3desired mat and temp not found {}{}",
                                    ffmt::i(matd, 4),
                                    ffmt::f(temper, 10, 1)
                                );
                                c.error("plotr", &strng, " ");
                            }
                            if c.mfh == 0 {
                                continue;
                            }
                            c.tomend(nin2, 0, 0, &mut a.at(loc));
                        }
                        // label 443
                        while nb != 0 {
                            loc += nw;
                            c.moreio(nin2, 0, 0, &mut a.at(loc), &mut nb, &mut nw);
                        }
                    }
                    // label 444
                    let nsigz = nint(a[4]);
                    let ntw = nint(a[6]);
                    ngn = nint(a[9]);
                    ngg = nint(a[10]);
                    jbase = 12;
                    jbase += ntw;
                    jbase += nsigz;
                    locngn = jbase + 1;
                    jbase = jbase + ngn + 1;
                    locngg = jbase + 1;
                    jbase = jbase + ngg + 1;
                    jbase += 1;
                    if i3d == 1 {
                        lab = 3400;
                        continue;
                    }
                    let mut nl = 0i32;
                    let mut nz = 0i32;

                    //--locate desired list records
                    let mut ig1 = 0i32;
                    let mut ig = ngn;
                    loop {
                        // label 455
                        if ig >= ngn {
                            c.contio(nin, 0, 0, &mut a.at(jbase), &mut nb, &mut nw);
                            if nin2 != 0 {
                                c.contio(nin2, 0, 0, &mut a.at(jbase + 6), &mut nb, &mut nw);
                            }
                            if c.math == 0 {
                                break;
                            }
                            if c.mfh > mfd {
                                break;
                            }
                            if c.mfh == 0 || c.mth == 0 {
                                continue;
                            }
                            nl = c.l1h;
                            nz = c.l2h;
                        }
                        // label 465
                        c.listio(nin, 0, 0, &mut a.at(jbase), &mut nb, &mut nw);
                        let ng2 = c.l1h;
                        let ig2lo = c.l2h;
                        ig = c.n2h;
                        let mut nwa = jbase + nw;
                        while nb != 0 {
                            c.moreio(nin, 0, 0, &mut a.at(nwa), &mut nb, &mut nw);
                            nwa += nw;
                            if nw + c.npage + 12 > NWAMAX as i32 {
                                c.error("plotr", "storage exceeded2", " ");
                            }
                        }
                        if nin2 != 0 {
                            loc2 = nwa + nw;
                            nwa = loc2;
                            c.listio(nin2, 0, 0, &mut a.at(nwa), &mut nb, &mut nw);
                            nwa += nw;
                            while nb != 0 {
                                c.moreio(nin2, 0, 0, &mut a.at(nwa), &mut nb, &mut nw);
                                nwa += nw;
                                if nw + c.npage + 12 > NWAMAX as i32 {
                                    c.error("plotr", "storage exceeded3", " ");
                                }
                            }
                        }
                        // label 467

                        //--process desired records
                        if c.mth != mtd {
                            continue;
                        }
                        if mfd == 6 && c.mfh == 3 {
                            // label 495
                            if ig != nth {
                                continue;
                            }
                            sigig = a[jbase + 6 + nl * nz];
                            continue;
                        }
                        if c.mfh != mfd {
                            continue;
                        }
                        if c.mfh == 6 {
                            // label 490
                            if ig == nth {
                                for j in 2..=ng2 {
                                    let jj = ig2lo + j - 2;
                                    let jnow = 2 * (j - 2);
                                    aa[ox + jnow + 1] = a[locngn + jj - 1] * factx;
                                    aa[ox + jnow + 2] = a[locngn + jj] * factx;
                                    s = a[jbase + 6 + nl * nz * (j - 1)];
                                    let dener = a[locngn + jj] - a[locngn + jj - 1];
                                    s = s / dener;
                                    s = s / sigig;
                                    aa[oy + jnow + 1] = s * facty;
                                    aa[oy + jnow + 2] = s * facty;
                                    if s != ZERO {
                                        n = jnow + 2;
                                    }
                                }
                            }
                            continue;
                        }
                        if c.mfh != 3 {
                            continue;
                        }
                        if ig1 == 0 {
                            ig1 = ig;
                        }
                        let jnow = 2 * (ig - ig1);
                        aa[ox + jnow + 1] = a[locngn + ig - 1] * factx;
                        aa[ox + jnow + 2] = a[locngn + ig] * factx;
                        let b = jbase + 6 + nth * nl * nz + (nkh - 1);
                        let b2 = loc2 + 6 + nth * nl * nz + (nkh - 1);
                        if ntp > 0 {
                            if ntp < 20 {
                                s = a[b + nl * (ntp - 1)];
                            } else if ntp < 40 {
                                s = 0.0;
                                let k = nl * (ntp - 21);
                                if a[b + k] != ZERO {
                                    s = 100.0 * (a[b2 + k] - a[b + k]) / a[b + k];
                                }
                            } else {
                                s = 0.0;
                                let k = nl * (ntp - 41);
                                if a[b + k] != ZERO {
                                    s = a[b2 + k] / a[b + k];
                                }
                            }
                        } else {
                            if ntp > -20 {
                                s = 0.0;
                                if a[b] != ZERO {
                                    s = a[b + nl * (-ntp - 1)] / a[b];
                                }
                            } else if ntp > -40 {
                                s = 0.0;
                                let k = nl * (-ntp - 21);
                                if a[b2] != ZERO {
                                    s = 100.0 * ((a[b2 + k] / a[b2]) - (a[b + k] / a[b])) / (a[b + k] / a[b]);
                                }
                            } else {
                                s = 0.0;
                                let k = nl * (-ntp - 41);
                                if a[b2] != ZERO {
                                    s = (a[b2 + k] / a[b2]) / (a[b + k] / a[b]);
                                }
                            }
                        }
                        if nth == 0 {
                            let dleth = log(a[locngn + ig] / a[locngn + ig - 1]);
                            s = s / dleth;
                        }
                        aa[oy + jnow + 1] = s * facty;
                        aa[oy + jnow + 2] = s * facty;
                        if s != ZERO {
                            n = jnow + 2;
                        }
                    }
                    lab = 610;
                }

                //--gendf 3d plots
                3400 => {
                    c.contio(nin, 0, 0, &mut a.at(jbase), &mut nb, &mut nw);
                    if c.mfh == 0 || c.mth == 0 {
                        continue;
                    }
                    if c.math <= 0 {
                        c.mess("plotr", "desired gendf matrix not found", " ");
                        lab = 110;
                        continue;
                    }
                    if c.mfh == mfd && c.mth == mtd {
                        let mut f = frame_in!();
                        self.gg3d(
                            c, nin, nplt, iauto, mfd, mtd, &mut f, ngn, ngg, locngn, locngg, jbase, &mut aa, &mut a,
                        );
                        frame_out!(f);
                        lab = if iauto > 0 { 321 } else { 110 };
                        continue;
                    }
                    c.tosend(nin, 0, 0, &mut a.at(jbase));
                }

                //--experimental data
                500 => {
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
                        let z: Vec<f64> = (0..6).map(|j| getr(&v[j], if j < 2 { flag } else { 0.0 })).collect();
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
                    lab = 610;
                }

                //--do plot
                610 => {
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
                        if iauto > 0 {
                            let name = rname(c.iverf, mtd);
                            t2 = pad60(&format!("mf={}  mt={}  {}", ffmt::i(mfd, 2), ffmt::i(mtd, 3), name));
                        }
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
                    if jnoth == 0 {
                        ipass = 0;
                    }
                    if jnoth == 1 && ipass == 5 {
                        ipass = 0;
                    }
                    lab = if iauto > 0 && ipass > 0 {
                        320
                    } else if iauto > 0 {
                        321
                    } else {
                        //--loop back for next curve
                        110
                    };
                }

                //--plotr is finished
                _ => {
                    c.io.write_line(nplt, " 99/");
                    c.closz(nplt);
                    c.closz(nin);
                    let time = c.timer();
                    c.io.so(&format!("\n{}{}s\n {}*******", " ".repeat(69), ffmt::f(time, 8, 1), "*".repeat(70)));
                    return;
                }
            }
        }
    }

    /// The header of a 3D plot in the plot file (the same in `ad3d`,
    /// `ed3d` and `gg3d`). `x3sign` is -1 in `ad3d` and `gg3d`; `slash`
    /// is false in `ed3d` (no `/` after the viewpoint line).
    fn head3d(c: &mut Ctx, nplt: i32, iauto: i32, mfd: i32, mtd: i32, f: &mut Frame, x3sign: f64, slash: bool) {
        let qu = "'";
        let factx1 = 1.0f64;
        let facty1 = 1.0f64;
        c.io.write_line(
            nplt,
            &format!(
                "{}{}{}{}{}{}{}{}{}/ 3d plot",
                ffmt::i(f.iplot, 4),
                ffmt::i(f.iwcol, 8),
                ffmt::f(factx1, 7, 2),
                ffmt::f(facty1, 7, 2),
                ffmt::f(f.xll, 7, 2),
                ffmt::f(f.yll, 7, 2),
                ffmt::f(f.ww, 7, 2),
                ffmt::f(f.wh, 7, 2),
                ffmt::f(f.wr, 7, 2)
            ),
        );
        c.io.write_line(nplt, &format!(" {}{}{}/", qu, f.t1, qu));
        if iauto > 0 {
            let name = rname(c.iverf, mtd);
            f.t2 = pad60(&format!("mf={}  mt={}  {}", ffmt::i(mfd, 2), ffmt::i(mtd, 3), name));
        }
        c.io.write_line(nplt, &format!(" {}{}{}/", qu, f.t2, qu));
        c.io.write_line(nplt, &format!("{}{}{}/", ffmt::i(-f.itype, 6), ffmt::i(f.jtype, 6), ffmt::i(f.igrid, 6)));
        if f.xstep == ZERO {
            c.io.write_line(nplt, "/");
        } else {
            c.io.write_line(nplt, &e3(f.xleft, f.xright, f.xstep));
        }
        c.io.write_line(nplt, &format!(" {}{}{}/", qu, f.xl, qu));
        if f.ystep == ZERO {
            c.io.write_line(nplt, "/");
        } else {
            c.io.write_line(nplt, &e3(f.ybot, f.ytop, f.ystep));
        }
        c.io.write_line(nplt, &format!(" {}{}{}/", qu, f.yl, qu));
        if f.rstep == ZERO {
            c.io.write_line(nplt, "/");
        } else {
            c.io.write_line(nplt, &e3(f.rbot, f.rtop, f.rstep));
        }
        c.io.write_line(nplt, &format!(" {}{}{}/", qu, f.rl, qu));
        c.io.write_line(nplt, "/");
        let mut line = String::new();
        for v in [f.xv, f.yv, f.zv, x3sign * f.x3, f.y3, f.z3] {
            line.push_str(&ffmt::f(v, 9, 3));
        }
        if slash {
            line.push('/');
        }
        c.io.write_line(nplt, &line);
        c.io.write_line(nplt, " 1/");
    }

    /// Plot a 3D perspective view of an angular distribution from the
    /// TAB2 structure in File 4 or File 6.
    fn ad3d(
        &mut self,
        c: &mut Ctx,
        nin: i32,
        nplt: i32,
        iauto: i32,
        mfd: i32,
        mtd: i32,
        ltt: i32,
        f: &mut Frame,
        aa: &mut RV,
        a: &mut RV,
    ) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let maxxy = 200i32;
        let maxx3 = 400i32;
        let big = 1.0e8f64;
        let emev = 1.0e6f64;
        let mut ey3 = [0.0f64; 201];

        c.tab2io(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
        let ne = c.n2h;
        let xmin = f.ybot;
        let mut xmax = f.ytop;
        if xmax == ZERO {
            xmax = big;
        }
        let mut locn = 0i32;
        let mut base = 1.0f64;
        base = base / 100.0;
        let nmu = 101i32;
        let nmum = nmu + 2;
        let mut dmu = 2.0f64;
        dmu = dmu / (nmu - 1) as f64;
        let mut i = 0i32;
        let mut lang = 0i32;
        let mut nl = 0i32;
        let estep = emev / 5.0;
        let mut varlim = 8.0f64;
        varlim = varlim / 100.0;
        let mut nthind = 0;
        // intmu is not set for MF6 data in the Fortran
        let mut intmu = self.intmu;
        let mut nmax = 0i32;
        for ie in 1..=ne {
            if c.mfh != 4 || ltt != 2 {
                c.listio(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                lang = c.l1h;
                nl = c.n1h;
            } else {
                c.tab1io(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
                intmu = 4;
                let mut loc = nw + 1;
                while nb != 0 {
                    c.moreio(nin, 0, 0, &mut a.at(loc), &mut nb, &mut nw);
                    loc += nw;
                }
            }
            let mut k = nw - 3;
            let en = c.c2h;
            if en >= xmin - xmin / 1000.0 && en <= xmax + xmax / 1000.0 {
                if locn + 3 * nmum <= MAXAA as i32 {
                    if i + 3 <= maxx3 && i < maxxy {
                        i += 1;
                        ey3[i as usize] = en;
                        aa[locn + 1] = base;
                        locn += 1;
                        for imu in 1..=nmu {
                            let amu = 1.0 - dmu * (imu - 1) as f64;
                            let mut sum = 0.0f64;
                            if (c.mfh == 4 && ltt == 2) || (c.mfh == 6 && lang > 2) {
                                while amu < a[k] {
                                    k -= 2;
                                }
                                c.terp1(a[k], a[k + 1], a[k + 2], a[k + 3], amu, &mut sum, intmu);
                            } else {
                                let mut pl = 1.0f64;
                                let mut pn = amu;
                                sum = 1.0;
                                sum = sum / 2.0;
                                for il in 1..=nl {
                                    sum = sum + (2 * il + 1) as f64 * pn * a[6 + il] / 2.0;
                                    let g = amu * pn;
                                    let h = g - pl;
                                    pl = pn;
                                    pn = h + g - h / (il + 1) as f64;
                                }
                            }
                            if sum < base {
                                sum = base;
                            }
                            aa[locn + imu] = sum;
                        }
                        locn += nmu;
                        aa[locn + 1] = base;
                        locn += 1;
                        nmax = i;
                        // check for possible thinning
                        if i != 1 && ie != ne {
                            if ey3[i as usize] <= ey3[(i - 1) as usize] + estep {
                                let mut var = 0.0f64;
                                for imu in 1..=nmu {
                                    let d = aa[locn - imu - nmum] - aa[locn - imu];
                                    var = var + d * d;
                                }
                                if var <= varlim {
                                    nthind += 1;
                                    locn -= nmum;
                                    i -= 1;
                                    nmax -= 1;
                                }
                            }
                        }
                    }
                }
            }
        }
        self.intmu = intmu;
        if nthind > 0 {
            let strng = format!("for mt={}", ffmt::i(mtd, 3));
            c.mess("ad3d", "mf4 incident energy grid thinned", &strng);
        }
        c.tosend(nin, 0, 0, &mut a.all());
        if locn + 3 * nmum > MAXAA as i32 || i + 3 > maxx3 {
            c.mess("ad3d", "too much 3d angular distribution data", "energy range truncated");
        }
        if i >= maxxy {
            c.mess("ad3d", "too many 3d angular distribution energies", "energy range truncated");
        }
        if f.nx == 0 {
            f.xl = pad60("<c>osine");
        }
        if f.ny == 0 {
            f.yl = pad60("<e>nergy (e<v)");
        }
        if f.nr == 0 {
            f.rl = pad60("<p>rob");
        }
        Self::head3d(c, nplt, iauto, mfd, mtd, f, -1.0, true);
        locn = 0;
        for i in 1..=nmax {
            c.io.write_line(nplt, &format!("{}/", ffmt::e1p(ey3[i as usize], 13, 4)));
            c.io.write_line(nplt, &format!("{}{}/", ffmt::e1p(1.0, 13, 4), ffmt::e1p(aa[locn + 1], 13, 4)));
            locn += 1;
            for imu in 1..=nmu {
                let amu = 1.0 - dmu * (imu - 1) as f64;
                c.io.write_line(nplt, &format!("{}{}/", ffmt::e1p(amu, 13, 4), ffmt::e1p(aa[locn + imu], 13, 4)));
            }
            locn += nmu;
            c.io.write_line(nplt, &format!("{}{}/", ffmt::e1p(-1.0, 13, 4), ffmt::e1p(aa[locn + 1], 13, 4)));
            locn += 1;
            c.io.write_line(nplt, " /");
        }
        c.io.write_line(nplt, " /");
    }

    /// Plot a 3D perspective picture of a tabulated energy distribution
    /// from the TAB2 structure in File 5 or File 6.
    fn ed3d(
        &mut self,
        c: &mut Ctx,
        nin: i32,
        nplt: i32,
        iauto: i32,
        mfd: i32,
        mtd: i32,
        law: i32,
        f: &mut Frame,
        aa: &mut RV,
        a: &mut RV,
    ) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let maxxy = 200i32;
        let maxx3 = 400i32;
        let nw7max = 6000i32;
        let eps = 1.0e-7f64;
        let big = 1.0e8f64;
        let small = 1.0e-12f64;
        let emev = 1.0e6f64;
        let elow = 1.0e-5f64;
        let mut ex3 = [0.0f64; 201];
        let (mut en, mut f2) = (0.0f64, 0.0f64);
        let mut idis = 0i32;

        //--this tab1io call should be commented out in the unlikely
        //  event that an njoy99/thermr, or earlier, file is being processed.
        if mfd == 6 && (221..=250).contains(&mtd) {
            c.tab1io(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
        }
        c.tab2io(nin, 0, 0, &mut a.all(), &mut nb, &mut nw);
        let ne = c.n2h;
        let mut i1 = 0i32;
        let base = small;
        let xmin = f.ybot;
        let mut xmax = f.ytop;
        if xmax == 0.0 {
            xmax = big;
        }
        let mut ymin = f.xleft;
        let mut ymax = f.xright;
        if c.mth < 221 || c.mth > 250 {
            if ymax == ZERO {
                ymax = 20.0 * emev;
            }
            if ymin == ZERO {
                ymin = 1.0;
            }
        } else {
            if ymax == ZERO {
                ymax = 10.0;
            }
            if ymin == ZERO {
                ymin = eps;
            }
        }
        let itype = f.itype;
        if itype == 2 || itype == 4 {
            ymin = log10(ymin);
            ymax = log10(ymax);
        }
        let ne2 = 198i32;
        let ne2m = ne2 + 2;
        let mut locn = 0i32;
        if law == 7 {
            locn += nw7max;
        }
        let mut zmax = small;
        let mut nmax = 0i32;
        for _ie in 1..=ne {
            let mut e2 = 0.0f64;
            if mfd == 5 {
                c.gety1(e2, &mut en, &mut idis, &mut f2, nin, &mut a.all());
            }
            if mfd == 6 {
                self.gety6(c, 1, e2, &mut en, &mut idis, &mut f2, nin, &mut a.all(), 2, law, &mut aa.all(), nw7max);
            }
            let ei = a[2];
            if i1 < maxxy {
                if ei >= xmin - xmin / 1000.0 && ei <= xmax + xmax / 1000.0 {
                    if locn + 3 * ne2m <= MAXAA as i32 && i1 + 3 <= maxx3 {
                        i1 += 1;
                        ex3[i1 as usize] = ei;
                        aa[locn + 1] = base;
                        locn += 1;
                        for i2 in 1..=ne2 {
                            e2 = ymin + (ymax - ymin) * (i2 - 1) as f64 / (ne2 - 1) as f64;
                            if itype == 2 || itype == 4 {
                                e2 = pow(TEN, e2);
                            }
                            if e2 == ZERO {
                                e2 = elow;
                            }
                            if mfd == 5 {
                                c.gety1(e2, &mut en, &mut idis, &mut f2, nin, &mut a.all());
                            }
                            if mfd == 6 {
                                self.gety6(
                                    c,
                                    1,
                                    e2,
                                    &mut en,
                                    &mut idis,
                                    &mut f2,
                                    nin,
                                    &mut a.all(),
                                    2,
                                    law,
                                    &mut aa.all(),
                                    nw7max,
                                );
                            }
                            if f2 < base {
                                f2 = base;
                            }
                            if f2 > zmax {
                                zmax = f2;
                            }
                            aa[locn + i2] = f2;
                        }
                        locn += ne2;
                        aa[locn + 1] = base;
                        locn += 1;
                        nmax = i1;
                    }
                }
            }
            let bigg = big;
            if mfd == 5 {
                c.gety1(bigg, &mut en, &mut idis, &mut f2, nin, &mut a.all());
            }
            if mfd == 6 {
                self.gety6(c, 1, bigg, &mut en, &mut idis, &mut f2, nin, &mut a.all(), 2, law, &mut aa.all(), nw7max);
            }
        }
        c.tosend(nin, 0, 0, &mut a.all());
        if locn + 3 * ne2m > MAXAA as i32 || i1 + 3 > maxx3 {
            c.mess("ed3d", "too much energy distribution data", "energy range truncated");
        }
        // fix up z axis
        zmax = log10(zmax);
        let mut zmmm = 33.0f64;
        zmmm = zmmm / 10.0;
        let mut zmin = zmax - zmmm;
        let mut i = int(zmin);
        // float(i) is a default (single precision) real
        if (i as f32) as f64 > zmin {
            i -= 1;
        }
        zmin = powi(TEN, i);
        // set up axis labels
        if f.ny == 0 {
            f.yl = pad60("<e>nergy (e<v)");
        }
        if f.nx == 0 {
            f.xl = pad60("<s>ec. energy");
        }
        if f.nr == 0 {
            f.rl = pad60("<p>rob/e<v");
        }
        Self::head3d(c, nplt, iauto, mfd, mtd, f, 1.0, false);
        locn = 0;
        if law == 7 {
            locn += nw7max;
        }
        for i1 in 1..=nmax {
            c.io.write_line(nplt, &format!("{}/", ffmt::e1p(ex3[i1 as usize], 13, 4)));
            let mut ii1 = 0;
            let mut ii2 = 0;
            for i2 in 1..=ne2m {
                if ii1 == 0 && aa[locn + i2] >= zmin {
                    ii1 = i2;
                }
                if aa[locn + i2] >= zmin {
                    ii2 = i2;
                }
                if aa[locn + i2] < zmin {
                    aa[locn + i2] = zmin;
                }
            }
            if ii1 == 0 {
                ii1 = 2;
            }
            if ii2 == 0 {
                ii2 = 2;
            }
            if ii1 > 1 {
                ii1 -= 1;
            }
            if ii2 < ne2m {
                ii2 += 1;
            }
            for i2 in ii1..=ii2 {
                let mut e2 = ymin + (ymax - ymin) * (i2 - 2) as f64 / (ne2 - 1) as f64;
                if i2 == 1 {
                    e2 = ymin;
                }
                if i2 == ne2m {
                    e2 = ymax;
                }
                if itype == 2 || itype == 4 {
                    e2 = pow(TEN, e2);
                }
                if e2 == ZERO {
                    e2 = elow;
                }
                c.io.write_line(nplt, &format!("{}{}/", ffmt::e1p(e2, 13, 4), ffmt::e1p(aa[locn + i2], 13, 4)));
            }
            locn += ne2m;
            c.io.write_line(nplt, " /");
        }
        c.io.write_line(nplt, " /");
    }

    /// Plot a 3D perspective view of a group-to-group matrix. As in the
    /// Fortran, only the frame is written, not the matrix.
    fn gg3d(
        &mut self,
        c: &mut Ctx,
        nin: i32,
        nplt: i32,
        iauto: i32,
        mfd: i32,
        mtd: i32,
        f: &mut Frame,
        ngn: i32,
        ngg: i32,
        locngn: i32,
        locngg: i32,
        jbase: i32,
        aa: &mut RV,
        a: &mut RV,
    ) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let maxx3 = 400i32;
        let maxy3 = 400i32;
        let small = 1.0e-12f64;
        let elow = 1.0e-5f64;
        let etop = 1.0e10f64;
        // the Fortran arrays have 200 words; maxx3 and maxy3 are 400
        let mut ex3 = [0.0f64; 404];
        let mut ey3 = [0.0f64; 404];

        let mut ng1 = 0i32;
        let nl = nint(a[jbase + 2]);
        let nz = nint(a[jbase + 3]);
        let ngl = nint(a[jbase + 5]);
        let mut xmin = f.xleft;
        let mut xmax = f.xright;
        if xmax == ZERO {
            xmax = a[locngn + ngl];
        }
        if xmin == ZERO {
            xmin = a[locngn];
        }
        let mut xstp = f.xstep;
        let mut emin = 0.0f64;
        let mut ymin = f.ybot;
        let mut ymax = f.ytop;
        if mfd == 16 {
            if ymax == ZERO {
                ymax = a[locngg + ngg];
            }
            if ymin == ZERO {
                ymin = a[locngg];
            }
        } else {
            if ymax == ZERO {
                ymax = a[locngn + ngn];
            }
            if ymin == ZERO {
                ymin = a[locngn];
            }
        }
        let mut ystp = f.ystep;
        let mut locn = 0i32;
        let mut zmax = -12.0f64;
        let mut ig = 1i32;
        let mut j2 = 0i32;
        while ig < ngl {
            ng1 += 1;
            c.listio(nin, 0, 0, &mut a.at(jbase), &mut nb, &mut nw);
            let mut l = jbase;
            l += nw;
            while nb != 0 {
                c.moreio(nin, 0, 0, &mut a.at(l), &mut nb, &mut nw);
                l += nw;
            }
            let ng2 = nint(a[jbase + 2]);
            let ig2lo = nint(a[jbase + 3]);
            ig = nint(a[jbase + 5]);
            if ng1 + 2 > maxx3 {
                c.error("gg3d", "too many incident groups for 3d gendf plot", " ");
            }
            ex3[ng1 as usize] = a[locngn + ig - 1];
            if ng1 == 1 {
                emin = ex3[ng1 as usize];
            }
            let mut ngm = ngn + 1;
            if mfd == 16 {
                ngm = ngg + 1;
            }
            if locn + 2 * ngm + 4 > MAXAA as i32 {
                c.error("gg3d", "too many data for 3d gendf plot", " ");
            }
            ey3[1] = ymin;
            ey3[2] = ey3[1];
            j2 = 2;
            for i2 in 1..=ngm {
                let mut e2 = a[locngn + i2 - 1];
                if mfd == 16 {
                    e2 = a[locngg + i2 - 1];
                }
                if e2 > ymin && e2 < ymax {
                    if j2 + 4 > maxy3 {
                        c.error("gg3d", "too many secondary groups for 3d gendf plot", " ");
                    }
                    ey3[(j2 + 1) as usize] = e2;
                    ey3[(j2 + 2) as usize] = e2;
                    j2 += 2;
                }
            }
            ey3[(j2 + 1) as usize] = ymax;
            ey3[(j2 + 2) as usize] = ymax;
            j2 += 2;
            for i2 in 1..=j2 {
                aa[locn + i2] = -12.0;
                aa[locn + j2 + i2] = -12.0;
            }
            locn += j2;
            ng1 += 1;
            ex3[ng1 as usize] = a[locngn + ig - 1];
            let mut k2 = 1;
            for j in 2..=ng2 {
                let ig2 = ig2lo + j - 2;
                let mut eglo = a[locngn + ig2 - 1];
                if mfd == 16 {
                    eglo = a[locngg + ig2 - 1];
                }
                let mut eghi = a[locngn + ig2];
                if mfd == 16 {
                    eghi = a[locngg + ig2];
                }
                if eghi > ymin && eglo <= ymax {
                    let mut f2 = a[jbase + 6 + nl * nz * (j - 1)] / (eghi - eglo);
                    if f2 < small {
                        f2 = small;
                    }
                    f2 = log10(f2);
                    if f2 > zmax {
                        zmax = f2;
                    }
                    k2 += 1;
                    aa[locn + k2] = f2;
                    k2 += 1;
                    aa[locn + k2] = f2;
                }
            }
            locn += j2;
        }
        ng1 += 1;
        ex3[ng1 as usize] = a[locngn + ig];
        ng1 += 1;
        ex3[ng1 as usize] = a[locngn + ig] + a[locngn + ig] / 1000.0;
        for i2 in 1..=j2 {
            aa[locn + i2] = aa[locn + i2 - 2 * j2];
            aa[locn + i2 + j2] = aa[locn + i2 - j2];
        }
        let nmax = ng1;
        let emax = ex3[ng1 as usize];
        // fix up z axis
        let mut i = int(zmax);
        if (i as f64) < zmax {
            i += 1;
        }
        zmax = i as f64;
        let mut zmmm = 33.0f64;
        zmmm = zmmm / 10.0;
        let mut zmin = zmax - zmmm;
        i = int(zmin);
        if (i as f64) > zmin {
            i -= 1;
        }
        zmin = i as f64;
        for i1 in 1..=nmax {
            for i2 in 1..=j2 {
                let l = i2 + j2 * (i1 - 1);
                if aa[l] < zmin {
                    aa[l] = zmin;
                }
            }
        }
        f.rbot = zmin;
        f.rtop = zmax;
        f.rstep = 1.0;
        // fix up x axis
        let itype = f.itype;
        if itype == 3 || itype == 4 {
            if xmin == ZERO {
                xmin = elow;
            }
            let _ = xmin;
            xmin = log10(emin);
            xmax = log10(emax);
            xstp = 1.0;
            for i1 in 1..=nmax {
                ex3[i1 as usize] = log10(ex3[i1 as usize]);
            }
        }
        if xstp == ZERO {
            xmin = emin;
            xmax = emax;
            let major = ascalv(4, &mut xmin, &mut xmax);
            xstp = (xmax - xmin) / major as f64;
        }
        f.xleft = xmin;
        f.xright = xmax;
        f.xstep = xstp;
        // fix up y axis
        if itype == 2 || itype == 4 {
            ymin = log10(ymin);
            ymax = log10(ymax);
            ystp = 1.0;
            for i2 in 1..=j2 {
                ey3[i2 as usize] = log10(ey3[i2 as usize]);
            }
        }
        if ystp == ZERO {
            let major = ascalv(2, &mut ymin, &mut ymax);
            ystp = (ymax - ymin) / major as f64;
        }
        c.tosend(nin, 0, 0, &mut a.all());
        f.ybot = ymin;
        f.ytop = ymax;
        f.ystep = ystp;
        let _ = (etop, &ex3, &ey3);
        // set up axis labels
        f.rl = pad60("<p>rob/e<v");
        f.nr = 10;
        f.jtype = 2;
        f.yl = pad60("<s>ec. energy");
        f.ny = 13;
        Self::head3d(c, nplt, iauto, mfd, mtd, f, -1.0, true);
    }

    /// Cards 3 to 5a: the titles, the plot type and the x axis.
    fn cards_axes(
        &mut self,
        c: &mut Ctx,
        t1: &mut String,
        t2: &mut String,
        itype: &mut i32,
        jtype: &mut i32,
        igrid: &mut i32,
        ileg: &mut i32,
        xtag: &mut f64,
        ytag: &mut f64,
        i3d: &mut i32,
        xleft: &mut f64,
        xright: &mut f64,
        xstep: &mut f64,
        xl: &mut String,
        nx: &mut i32,
    ) {
        let v = c.io.input.read(&[Kind::Char(60)]);
        *t1 = get60(&v[0]);
        let v = c.io.input.read(&[Kind::Char(60)]);
        *t2 = get60(&v[0]);
        c.io.so(&format!("\n{}{}\n{}{}", " ".repeat(12), t1, " ".repeat(12), t2));

        //--set up plot type and grids
        let v = c.io.input.read(&[Kind::Int, Kind::Int, Kind::Int, Kind::Int, Kind::Real, Kind::Real]);
        *itype = geti(&v[0], 4);
        *jtype = geti(&v[1], 0);
        *igrid = geti(&v[2], 2);
        *ileg = geti(&v[3], 0);
        *xtag = getr(&v[4], 0.0);
        *ytag = getr(&v[5], 0.0);
        c.io.so(&format!(
            "\n{}\n{}\n{}\n{}",
            li("itype", *itype),
            li("jtype", *jtype),
            li("igrid", *igrid),
            li("ileg", *ileg)
        ));
        if *ileg == 1 {
            c.io.so(&format!("\n{}\n{}", le("xtag", *xtag), le("ytag", *ytag)));
        }
        *i3d = 0;
        if *itype <= 0 {
            *i3d = 1;
            *itype = -*itype;
        }

        //--read in x-axis limits and label
        let v = c.io.input.read(&[Kind::Real, Kind::Real, Kind::Real]);
        let xlf = getr(&v[0], 0.0);
        let xh = getr(&v[1], 0.0);
        *xstep = getr(&v[2], 0.0);
        let mut nz;
        if xlf == ZERO && xh == ZERO {
            nz = 0;
        } else {
            nz = 2;
            if *xstep != ZERO {
                nz = 3;
            }
        }
        if *itype > 2 && nz >= 2 {
            *xstep = 1.0;
        }
        if nz > 0 && *xstep == ZERO {
            c.error("plotr", "error in axis input", " ");
        }
        nz = 0;
        let _ = nz;
        *xleft = xlf;
        *xright = xh;
        let v = c.io.input.read(&[Kind::Char(60)]);
        *xl = get60(&v[0]);
        *nx = last_nonblank(xl);
        c.io.so(&format!(
            "\n{}\n{}\n{}\n xlabel ... {}",
            le("xlo", *xleft),
            le("xhi", *xright),
            le("xstep", *xstep),
            xl
        ));
    }

    /// The value at `enow` for the current data path (the same code at
    /// labels 335 and 370 of the Fortran).
    fn value(
        &mut self,
        c: &mut Ctx,
        mmf: i32,
        ntp: i32,
        enow: f64,
        enext: &mut f64,
        idis: &mut i32,
        yf: &mut f64,
        nth: i32,
        nin: i32,
        nin2: i32,
        loc2: i32,
        lep: i32,
        lf: i32,
        l2: i32,
        enxt: &mut f64,
        zz: &mut f64,
        z2: &mut f64,
        a: &mut RV,
        aa: &mut RV,
        ob: i32,
        big: f64,
        small: f64,
        ip: &mut i32,
        ir: &mut i32,
    ) {
        if mmf == 4 {
            self.gety4(c, enow, enext, idis, yf, nth, nin, &mut a.all());
        } else if mmf == 6 {
            self.gety6(c, ntp, enow, enext, idis, yf, nin, &mut a.all(), lep, lf, &mut aa.at(ob + 1), 1);
        } else if mmf == 7 {
            *ir = 1;
            *ip = 2;
            c.terpa(yf, enow, enext, idis, &a.at(l2), ip, ir);
        } else if nin2 != 0 {
            *enext = big;
            self.getz(c, enow, enxt, idis, zz, nin, &mut a.all());
            if *enxt < *enext {
                *enext = *enxt;
            }
            self.getz(c, enow, enxt, idis, z2, nin2, &mut a.at(loc2));
            if *enxt < *enext {
                *enext = *enxt;
            }
            if ntp == 2 {
                *yf = 100.0 * (*z2 - *zz) + small;
                if *zz != ZERO {
                    *yf = *yf / *zz;
                }
            } else if ntp == 3 {
                *yf = *z2;
                if *zz != ZERO {
                    *yf = *yf / *zz;
                }
                if *z2 == ZERO && *zz == ZERO {
                    *yf = 1.0;
                }
            }
        } else {
            c.gety1(enow, enext, idis, yf, nin, &mut a.all());
        }
    }

    /// Retrieve z(x) from an ENDF/B TAB1 structure using paged bcd or
    /// blocked binary formats. Call with x=0 to read in the first page
    /// and initialize pointers, and with x=-1 to clear the pointers
    /// before each group of files. Keeps the pointers for up to 10 units.
    fn getz(&mut self, c: &mut Ctx, x: f64, xnext: &mut f64, idis: &mut i32, z: &mut f64, itape: i32, a: &mut F) {
        let g = &mut self.gz;
        let (nr, np, mut ir, mut ip, mut ip1, mut ip2, mut nb, mut nwtot);
        let mut nw = 0i32;

        //--branch on value of x
        *idis = 0;
        if x == ZERO {
            //--read first page or block of data and initialize
            g.ntape += 1;
            let nt = g.ntape as usize;
            g.jtape[nt] = itape;
            nb = 0;
            c.tab1io(itape, 0, 0, a, &mut nb, &mut nw);
            nwtot = nw;
            nr = nint(a[5]);
            np = nint(a[6]);
            g.lt = 6 + 2 * nr;
            ip1 = 1;
            ip2 = (nw - g.lt) / 2;
            if nb == 0 {
                ip2 += 2;
            }
            ir = 1;
            ip = 2;
            *xnext = a[g.lt + 1];

            //--save pointers and return
            g.nrt[nt] = nr;
            g.npt[nt] = np;
            g.irt[nt] = ir;
            g.ipt[nt] = ip;
            g.ip1t[nt] = ip1;
            g.ip2t[nt] = ip2;
            g.nbt[nt] = nb;
            g.nwt[nt] = nwtot;
            return;
        }
        if !(x > ZERO) {
            //--clear pointer storage
            g.ntape = 0;
            return;
        }

        //--restore pointers
        if g.ntape == 0 {
            c.error("getz", "not properly initialized", " ");
        }
        let mut ktape = 0usize;
        for i in 1..=g.ntape as usize {
            if g.jtape[i] == itape {
                ktape = i;
                break;
            }
        }
        if ktape == 0 {
            *z = 0.0;
            *xnext = BIG_Z;
            return;
        }
        nr = g.nrt[ktape];
        np = g.npt[ktape];
        ir = g.irt[ktape];
        ip = g.ipt[ktape];
        ip1 = g.ip1t[ktape];
        ip2 = g.ip2t[ktape];
        nb = g.nbt[ktape];
        nwtot = g.nwt[ktape];
        let lt = g.lt;

        //--is x in this panel
        let mut ln;
        // 0: label 130, 1: label 135, 2: label 140
        let go;
        loop {
            ln = 2 * (ip - ip1) + lt;
            if x < a[ln - 1] {
                go = 1;
                break;
            }
            if x < a[ln + 1] {
                go = 0;
                break;
            }
            if ip == np {
                go = 2;
                break;
            }

            //--no.  move up to next range.
            //--read in new page of data if needed.
            ip += 1;
            let nbx = nint(a[5 + 2 * ir]);
            if ip > nbx {
                ir += 1;
            }
            if ip < ip2 {
                continue;
            }
            if nb == 0 {
                go = 0;
                break;
            }
            a[lt + 1] = a[nwtot - 3];
            a[lt + 2] = a[nwtot - 2];
            a[lt + 3] = a[nwtot - 1];
            a[lt + 4] = a[nwtot];
            c.moreio(itape, 0, 0, &mut a.at(lt + 5), &mut nb, &mut nw);
            nwtot = nw + lt + 4;
            ip1 = ip - 1;
            ip2 = ip1 + nw / 2 + 1;
            if nb == 0 {
                ip2 += 2;
            }
        }
        match go {
            0 => {
                //--yes.  interpolate for desired value
                let int = nint(a[6 + 2 * ir]);
                if int == 1 {
                    *idis = 1;
                }
                c.terp1(a[ln - 1], a[ln], a[ln + 1], a[ln + 2], x, z, int);
                *xnext = a[ln + 1];
                // as in the Fortran, this return does not save the pointers
                if (ln + 3) > nwtot && nb == 0 {
                    return;
                }
                let xn = a[ln + 3];
                if xn == *xnext {
                    *idis = 1;
                }
            }
            1 => {
                //--special branch for x outside range of table
                *z = 0.0;
                *xnext = a[ln - 1];
            }
            _ => {
                //--special branch for last point
                *z = a[ln + 2];
                *xnext = BIG_Z;
            }
        }

        //--save pointers and return
        let g = &mut self.gz;
        g.nrt[ktape] = nr;
        g.npt[ktape] = np;
        g.irt[ktape] = ir;
        g.ipt[ktape] = ip;
        g.ip1t[ktape] = ip1;
        g.ip2t[ktape] = ip2;
        g.nbt[ktape] = nb;
        g.nwt[ktape] = nwtot;
    }

    /// Retrieve y4(x) for a MF4 list structure. Call with x=0 to
    /// initialize. As in the Fortran, `idis` is not set.
    fn gety4(
        &mut self,
        c: &mut Ctx,
        x: f64,
        xnext: &mut f64,
        _idis: &mut i32,
        y4: &mut f64,
        nth: i32,
        nin: i32,
        a: &mut F,
    ) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let g = &mut self.g4;

        //--read first point and initialize
        if x == 0.0 {
            let ltt = nint(a[4]);
            c.contio(nin, 0, 0, a, &mut nb, &mut nw);
            let li = nint(a[4]);
            if (ltt != 1 && ltt != 3) || li == 1 {
                c.error("gety4", "only Legendre coefficient representations supported", " ");
            }
            c.tab2io(nin, 0, 0, a, &mut nb, &mut nw);
            g.np = nint(a[6]);
            c.listio(nin, 0, 0, a, &mut nb, &mut nw);
            g.na = nint(a[5]);
            g.xlast = a[2];
            g.ylast = 0.0;
            g.nal = g.na;
            if nth <= g.na {
                g.ylast = a[6 + nth];
            }
            g.ip = 2;
            *xnext = g.xlast;
        }

        //--is x is in this panel?
        loop {
            if x < g.xlast {
                //--special branch for x outside range of table
                *y4 = 0.0;
                *xnext = g.xlast;
                return;
            }
            if x < a[2] {
                //--yes. interpolate.
                let int = 2;
                let xnow = a[2];
                let mut ynow = 0.0;
                if nth <= g.na {
                    ynow = a[6 + nth];
                }
                c.terp1(g.xlast, g.ylast, xnow, ynow, x, y4, int);
                *xnext = xnow;
                return;
            }
            if g.ip == g.np {
                //--special branch for last point
                *y4 = a[6 + nth];
                g.xlast = BIG_Z;
                *xnext = BIG_Z;
                return;
            }

            //--no.  move up to next range.
            g.xlast = a[2];
            g.ylast = 0.0;
            if nth <= g.na {
                g.ylast = a[6 + nth];
            }
            g.nal = g.na;
            g.ip += 1;
            c.listio(nin, 0, 0, a, &mut nb, &mut nw);
            g.na = nint(a[5]);
        }
    }

    /// Retrieve y6(x) from an MF6 LIST structure using paged BCD or
    /// blocked binary formats. Call with x=0 to read in the first page
    /// and initialize pointers. `i6` is the index of the dependent
    /// variable in the cycle of na+2 values per secondary energy. For
    /// law 7, the angle-energy data is converted to a simple energy
    /// distribution (`fixl7`).
    fn gety6(
        &mut self,
        c: &mut Ctx,
        i6: i32,
        x: f64,
        xnext: &mut f64,
        idis: &mut i32,
        y6: &mut f64,
        itape: i32,
        a: &mut F,
        lep: i32,
        law: i32,
        aa: &mut F,
        maa: i32,
    ) {
        let mut nw = 0i32;

        //--read first page or block of data and initialize.
        *idis = 0;
        if x == ZERO {
            let g = &mut self.g6;
            if law == 7 {
                fixl7(c, itape, aa, maa, a, &mut g.nb, &mut nw);
            }
            if law != 7 {
                c.listio(itape, 0, 0, a, &mut g.nb, &mut nw);
            }
            g.nwtot = nw;
            if c.mth < 221 || c.mth > 250 {
                let na = c.l2h;
                g.nep = c.n2h;
                g.ncyc = na + 2;
            } else {
                g.ncyc = c.n2h;
                let nwp = c.n1h;
                g.nep = nwp / g.ncyc;
            }
            g.lt = 7;
            g.xlast = a[g.lt];
            g.ylast = a[g.lt + i6];
            g.ip1 = 1;
            g.ip2 = (nw - 6) / g.ncyc;
            g.ip = 2;
            *xnext = a[g.lt];
            return;
        }

        let g = &mut self.g6;
        let lt = g.lt;
        let mut ln;
        loop {
            //--is x in this panel
            if x < g.xlast {
                //--special branch for x outside range of table
                *y6 = 0.0;
                *xnext = g.xlast;
                return;
            }
            ln = g.ncyc * (g.ip - g.ip1) + lt;
            if x < a[ln] {
                break;
            }
            if g.ip == g.nep {
                //--special branch for last point
                *y6 = a[ln + i6];
                g.xlast = BIG_Z;
                *xnext = BIG_Z;
                return;
            }

            //--no.  move up to next range.
            //--read in new page of data if needed.
            g.xlast = a[ln];
            g.ylast = a[ln + i6];
            g.ip += 1;
            if (g.ip + 2) <= g.ip2 {
                continue;
            }
            if g.nb == 0 {
                break;
            }
            let nc = g.nwtot - ln + 1;
            for i in 1..=nc {
                a[lt + i - 1] = a[g.nwtot - nc + i];
            }
            c.moreio(itape, 0, 0, &mut a.at(lt + nc), &mut g.nb, &mut nw);
            g.nwtot = nw + lt + nc - 1;
            g.ip1 = g.ip;
            g.ip2 = g.ip1 + nw / g.ncyc + 1;
            if g.nb == 0 {
                g.ip2 += 2;
            }
        }

        //--yes.  interpolate for desired value
        let int = lep;
        if int == 1 {
            *idis = 1;
        }
        c.terp1(g.xlast, g.ylast, a[ln], a[ln + i6], x, y6, int);
        *xnext = a[ln];
        if (ln + g.ncyc) > g.nwtot && g.nb == 0 {
            return;
        }
        let xn = a[ln + g.ncyc];
        if xn == *xnext {
            *idis = 1;
        }
    }
}

/// Skip one law-7 subsection of MF6 (a TAB2 and its TAB1 records).
fn skip_law7(c: &mut Ctx, nin: i32, a: &mut RV, nb: &mut i32, nw: &mut i32) {
    c.tab2io(nin, 0, 0, &mut a.all(), nb, nw);
    let nmu = c.n2h;
    for _ in 1..=nmu {
        c.tab1io(nin, 0, 0, &mut a.all(), nb, nw);
        while *nb != 0 {
            c.moreio(nin, 0, 0, &mut a.all(), nb, nw);
        }
    }
}

/// Convert the TAB2/TAB1 angle-energy structure of File6, law7 to a
/// simple energy distribution in file6, law1 form for plotting.
fn fixl7(c: &mut Ctx, itape: i32, aa: &mut F, maa: i32, a: &mut F, nb: &mut i32, nw: &mut i32) {
    let etop = 1.0e10f64;
    let span = 1.0e6f64;
    let mut egrid = [0.0f64; 201];

    //--set up angle loop
    c.tab2io(itape, 0, 0, aa, nb, nw);
    let ei = aa[2];
    let nmu = nint(aa[6]);

    //--read all angles for this energy, finding limits
    let mut emin = etop;
    let mut emax = 0.0f64;
    let mut loc = 1 + nmu;
    for imu in 1..=nmu {
        aa[imu] = loc as f64;
        c.tab1io(itape, 0, 0, &mut aa.at(loc), nb, nw);
        let ir = nint(aa[loc + 4]);
        if aa[loc + 6 + 2 * ir] < emin {
            emin = aa[loc + 6 + 2 * ir];
        }
        loc += *nw;
        while *nb != 0 {
            if loc > maa {
                c.error("fixl7", "not enough storage to convert file 7", " ");
            }
            c.moreio(itape, 0, 0, &mut aa.at(loc), nb, nw);
            loc += *nw;
        }
        if aa[loc - 2] > emax {
            emax = aa[loc - 2];
        }
    }
    if emin < emax / span {
        emin = emax / span;
    }

    //--set up a secondary energy grid
    //--and do a trapazoidal angle integration for each grid point
    let de = (emax - emin) / 150.0;
    let mut ne = 1usize;
    let mut e = emin;
    egrid[ne] = e;
    while e < emax {
        ne += 1;
        if e < emin + 10.0 * de {
            e = e + e / 4.0;
            if e > emin + 10.0 * de {
                e = emin + 10.0 * de;
            }
        } else {
            e = e + de;
        }
        egrid[ne] = e;
    }
    egrid[ne] = emax;
    let loca = 6i32;
    let nm = nmu - 1;
    let (mut f1, mut f2, mut en) = (0.0f64, 0.0f64, 0.0f64);
    let mut idis = 0i32;
    for imu in 1..=nm {
        let loc1 = nint(aa[imu]);
        let loc2 = nint(aa[imu + 1]);
        let u1 = aa[loc1 + 1];
        let u2 = aa[loc2 + 1];
        let mut ip = 2;
        let mut ir = 1;
        for ie in 1..=ne {
            let e = egrid[ie];
            let iei = ie as i32;
            c.terpa(&mut f1, e, &mut en, &mut idis, &aa.at(loc1), &mut ip, &mut ir);
            c.terpa(&mut f2, e, &mut en, &mut idis, &aa.at(loc2), &mut ip, &mut ir);
            if imu != 1 {
                a[loca + 2 * iei] = a[loca + 2 * iei] + (u2 - u1) * (f1 + f2) / 2.0;
            } else {
                a[loca - 1 + 2 * iei] = e;
                a[loca + 2 * iei] = (u2 - u1) * (f1 + f2) / 2.0;
            }
        }
    }
    let ne = ne as i32;
    a[1] = 0.0;
    a[2] = ei;
    a[3] = 0.0;
    a[4] = 0.0;
    a[5] = (2 * ne) as f64;
    a[6] = ne as f64;

    //--finished
    *nw = 6 + 2 * ne;
    *nb = 0;
}

/// The reaction names of `rname`, `hndf(1:415)`.
const HNDF_HEAD: [&str; 150] = [
    "total     ",
    "elastic   ",
    "nonelastic",
    "inelastic ",
    "(n,x)     ",
    "(n,2n_1f) ",
    "(n,2n_2f) ",
    "(n,2n_3f) ",
    "(n,2n_4f) ",
    "(n,x)     ",
    "(n,2nd)   ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,2n)    ",
    "(n,3n)    ",
    "fission   ",
    "(n,f)     ",
    "(n,n''f)  ",
    "(n,2nf)   ",
    "(n,n''a)  ",
    "(n,n'')3a ",
    "(n,2n)a   ",
    "(n,3n)a   ",
    "(n,2n)iso ",
    "(n,abs)   ",
    "(n,n''p)  ",
    "(n,n''a)  ",
    "(n,2n)2a  ",
    "(n,x)     ",
    "(n,n''d)  ",
    "(n,n''t)  ",
    "(n,n''he3)",
    "(n,n'')d2a",
    "(n,n'')t2a",
    "(n,4n)    ",
    "(n,3nf)   ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,2np)   ",
    "(n,3np)   ",
    "(n,n2p)   ",
    "(n,npa)   ",
    "(n,x)     ",
    "(n,2n_1s) ",
    "(n,2n_2s) ",
    "(n,2n_3s) ",
    "(n,2n_4s) ",
    "(n,x)     ",
    "(n,n_1)   ",
    "(n,n_2)   ",
    "(n,n_3)   ",
    "(n,n_4)   ",
    "(n,n_5)   ",
    "(n,n_6)   ",
    "(n,n_7)   ",
    "(n,n_8)   ",
    "(n,n_9)   ",
    "(n,n_10)  ",
    "(n,n_11)  ",
    "(n,n_12)  ",
    "(n,n_13)  ",
    "(n,n_14)  ",
    "(n,n_15)  ",
    "(n,n_16)  ",
    "(n,n_17)  ",
    "(n,n_18)  ",
    "(n,n_19)  ",
    "(n,n_20)  ",
    "(n,n_21)  ",
    "(n,n_22)  ",
    "(n,n_23)  ",
    "(n,n_24)  ",
    "(n,n_25)  ",
    "(n,n_26)  ",
    "(n,n_27)  ",
    "(n,n_28)  ",
    "(n,n_29)  ",
    "(n,n_30)  ",
    "(n,n_31)  ",
    "(n,n_32)  ",
    "(n,n_33)  ",
    "(n,n_34)  ",
    "(n,n_35)  ",
    "(n,n_36)  ",
    "(n,n_37)  ",
    "(n,n_38)  ",
    "(n,n_39)  ",
    "(n,n_40)  ",
    "(n,n_c)   ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,n'')g  ",
    "(n,x)     ",
    "(n,parab) ",
    "(n,g)     ",
    "(n,p)     ",
    "(n,d)     ",
    "(n,t)     ",
    "(n,he3)   ",
    "(n,a)     ",
    "(n,2a)    ",
    "(n,3a)    ",
    "(n,x)     ",
    "(n,2p)    ",
    "(n,pa)    ",
    "(n,t2a)   ",
    "(n,d2a)   ",
    "(n,pd)    ",
    "(n,pt)    ",
    "(n,da)    ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,dest)  ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,x)     ",
    "(n,p_0)   ",
];

const HNDF_TAIL: [&str; 16] = [
    "free gas  ",
    "H(H2O)    ",
    "poly      ",
    "          ",
    "H(ZrH) inc",
    "H(ZrH) coh",
    "benzine   ",
    "D(D2O)    ",
    "graph inc ",
    "graph coh ",
    "Be inc    ",
    "Be coh    ",
    "BeO inc   ",
    "BeO coh   ",
    "Zr(ZrH)inc",
    "Zr(ZrH)coh",
];

/// `hndf(i)` of `rname`, for i in 1 to 415. Entries 151 to 399 are the
/// particle levels: `(n,p_1)` to `(n,p_48)`, `(n,p_c)`, `(n,d_0)` to
/// `(n,d_c)`, ..., `(n,a_0)` to `(n,a_c)`.
fn hndf(i: i32) -> String {
    if (1..=150).contains(&i) {
        return HNDF_HEAD[(i - 1) as usize].to_string();
    }
    if (400..=415).contains(&i) {
        return HNDF_TAIL[(i - 400) as usize].to_string();
    }
    if (151..=399).contains(&i) {
        // 150 is (n,p_0); each particle has 50 names: _0 to _48 and _c
        let k = i - 150;
        let parts = ["p", "d", "t", "he3", "a"];
        let ipart = (k / 50) as usize;
        let lev = k % 50;
        let s = if lev == 49 {
            format!("(n,{}_c)", parts[ipart])
        } else if lev == 0 {
            // the _0 name of the next particle
            format!("(n,{}_0)", parts[ipart])
        } else {
            format!("(n,{}_{})", parts[ipart], lev)
        };
        return format!("{:<10}", s);
    }
    // outside the Fortran array
    "          ".to_string()
}

/// Return the reaction name for an ENDF MT number.
fn rname(iverf: i32, mt: i32) -> String {
    let h719 = "(n,p_c)x  ";
    let h739 = "(n,d_c)x  ";
    let h759 = "(n,t_c)x  ";
    let h779 = "(n,he3_c)x";
    let h799 = "(n,a_c)x  ";
    let h301 = "heating   ";
    let h443 = "kerma     ";
    let h444 = "damage    ";
    let h251 = "mubar     ";
    let h252 = "xi        ";
    let h253 = "gamma     ";

    let mut name;
    if iverf >= 6 {
        let mut i = mt;
        if (201..=207).contains(&i) {
            i += 200;
        }
        if i >= 600 {
            i -= 450;
        }
        name = hndf(i);
        if (221..=236).contains(&mt) {
            name = hndf(408 + mt - 221);
        }
        if mt == 251 {
            name = h251.to_string();
        }
        if mt == 252 {
            name = h252.to_string();
        }
        if mt == 253 {
            name = h253.to_string();
        }
        if mt == 301 {
            name = h301.to_string();
        }
        if mt == 443 {
            name = h443.to_string();
        }
        if mt == 444 {
            name = h444.to_string();
        }
    } else {
        name = if mt < 150 {
            hndf(mt)
        } else if (201..=207).contains(&mt) {
            hndf(mt + 200)
        } else if (221..=236).contains(&mt) {
            hndf(408 + mt - 221)
        } else if (700..718).contains(&mt) {
            hndf(mt - 550)
        } else if mt == 718 {
            hndf(199)
        } else if mt == 719 {
            h719.to_string()
        } else if (720..738).contains(&mt) {
            hndf(mt - 520)
        } else if mt == 738 {
            hndf(249)
        } else if mt == 739 {
            h739.to_string()
        } else if (740..758).contains(&mt) {
            hndf(mt - 490)
        } else if mt == 758 {
            hndf(299)
        } else if mt == 759 {
            h759.to_string()
        } else if (760..779).contains(&mt) {
            hndf(mt - 460)
        } else if mt == 778 {
            hndf(349)
        } else if mt == 779 {
            h779.to_string()
        } else if (780..798).contains(&mt) {
            hndf(mt - 430)
        } else if mt == 798 {
            hndf(399)
        } else if mt == 799 {
            h799.to_string()
        } else if mt == 301 {
            h301.to_string()
        } else if mt == 443 {
            h444.to_string()
        } else if mt == 444 {
            h443.to_string()
        } else if mt == 251 {
            h251.to_string()
        } else if mt == 252 {
            h252.to_string()
        } else if mt == 253 {
            h253.to_string()
        } else {
            "unknown   ".to_string()
        };
    }
    name
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The generated names agree with the Fortran table at the edges of
    /// each particle block.
    #[test]
    fn hndf_levels() {
        assert_eq!(hndf(150), "(n,p_0)   ");
        assert_eq!(hndf(151), "(n,p_1)   ");
        assert_eq!(hndf(198), "(n,p_48)  ");
        assert_eq!(hndf(199), "(n,p_c)   ");
        assert_eq!(hndf(200), "(n,d_0)   ");
        assert_eq!(hndf(249), "(n,d_c)   ");
        assert_eq!(hndf(250), "(n,t_0)   ");
        assert_eq!(hndf(300), "(n,he3_0) ");
        assert_eq!(hndf(310), "(n,he3_10)");
        assert_eq!(hndf(349), "(n,he3_c) ");
        assert_eq!(hndf(350), "(n,a_0)   ");
        assert_eq!(hndf(399), "(n,a_c)   ");
        assert_eq!(hndf(400), "free gas  ");
        assert_eq!(hndf(415), "Zr(ZrH)coh");
    }
}

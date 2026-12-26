//! VIEWR: display plots made by PLOTR, COVR or DTFR as PostScript, ported
//! from NJOY2016 `viewr.f90` (module viewm).
//!
//! The routines keep the Fortran structure and 1-based indices. The module
//! variables of `viewm` (which keep their values from one VIEWR run to the
//! next, as in the Fortran) are the fields of `Viewr`. The large local
//! arrays of the `viewr` routine (`aa` and the arrays that share its
//! storage) are static in gfortran, so they are fields too.
//!
//! The plot file is read with list-directed reads (`read(infile,*)`); the
//! text of the file goes through `fio::ListInput`, as the deck input does.
//!
//! The port is done in steps (see `docs/VIEWR_PLAN.md`).

#![allow(clippy::too_many_lines)]
#![allow(clippy::too_many_arguments)]

use crate::endf::Ctx;
use crate::ffmt;
use crate::fio::{geti, getr, Kind, ListInput, Val};
use crate::fmath::{int, log10, nint, pow, powi};
use crate::graph::Graph;

const MMAX: usize = 20000;
const MAXAA: usize = 500000;
const MXC: usize = 80;

/// A listing label of 40 characters: " name ....... ".
fn lab(name: &str) -> String {
    format!(" {} {} ", name, ".".repeat(40 - name.len() - 3))
}

/// `text=' '; read(infile,*) text`, then the last non-blank position.
fn read_text(inp: &mut ListInput) -> (String, usize) {
    let v = inp.read(&[Kind::Char(MXC)]);
    let text = match &v[0] {
        Some(Val::Char(s)) => s.clone(),
        _ => " ".repeat(MXC),
    };
    let n = text.trim_end_matches(' ').len();
    let mut t = text[..n].to_string();
    // character(80) variable: blank to the full length
    t.push_str(&" ".repeat(MXC - n));
    (t, n)
}

/// Module variables of `viewm`.
pub struct Viewr {
    pub g: Graph,
    // setup1
    xpage: f64,
    ypage: f64,
    wline: f64,
    csize: f64,
    lori: i32,
    istyle: i32,
    ipcol: i32,
    // setup2
    xll: f64,
    yll: f64,
    ww: f64,
    wh: f64,
    wr: f64,
    xg: f64,
    yg: f64,
    iwcol: i32,
    // setup3
    hlab: f64,
    n1: usize,
    n2: usize,
    nx: usize,
    ny: usize,
    nr: usize,
    t1: String,
    t2: String,
    xl: String,
    yl: String,
    rl: String,
    // setup4
    xmin: f64,
    xmax: f64,
    xstp: f64,
    ymin: f64,
    ymax: f64,
    ystp: f64,
    zmin: f64,
    zmax: f64,
    zstp: f64,
    itype: i32,
    jtype: i32,
    igrid: i32,
    ileg: i32,
    // setup5
    icon: i32,
    isym: i32,
    idash: i32,
    ithick: i32,
    ishade: i32,
    iccol: i32,
    // setup6
    xtag: f64,
    ytag: f64,
    xpoint: f64,
    xpt: f64,
    ypt: f64,
    hleg: f64,
    nleg: usize,
    aleg: String,
    // setup7
    x3: f64,
    y3: f64,
    z3: f64,
    xv: f64,
    yv: f64,
    zv: f64,

    /// `itic` of `set2d` (saved).
    itic: i32,
    /// `x` and `y` of `legndb` (saved).
    lgx: f64,
    lgy: f64,

    /// The local array `aa` of `viewr` (1-based); `x`, `y`, `b`, `dxm`,
    /// `dxp`, `dym` and `dyp` share its storage.
    aa: Vec<f64>,
}

impl Default for Viewr {
    fn default() -> Self {
        Self::new()
    }
}

impl Viewr {
    pub fn new() -> Self {
        let blank = " ".repeat(MXC);
        Viewr {
            g: Graph::new(),
            xpage: 0.0,
            ypage: 0.0,
            wline: 0.0,
            csize: 0.0,
            lori: 0,
            istyle: 0,
            ipcol: 0,
            xll: 0.0,
            yll: 0.0,
            ww: 0.0,
            wh: 0.0,
            wr: 0.0,
            xg: 0.0,
            yg: 0.0,
            iwcol: 0,
            hlab: 0.0,
            n1: 0,
            n2: 0,
            nx: 0,
            ny: 0,
            nr: 0,
            t1: blank.clone(),
            t2: blank.clone(),
            xl: blank.clone(),
            yl: blank.clone(),
            rl: blank.clone(),
            xmin: 0.0,
            xmax: 0.0,
            xstp: 0.0,
            ymin: 0.0,
            ymax: 0.0,
            ystp: 0.0,
            zmin: 0.0,
            zmax: 0.0,
            zstp: 0.0,
            itype: 0,
            jtype: 0,
            igrid: 0,
            ileg: 0,
            icon: 0,
            isym: 0,
            idash: 0,
            ithick: 0,
            ishade: 0,
            iccol: 0,
            xtag: 0.0,
            ytag: 0.0,
            xpoint: 0.0,
            xpt: 0.0,
            ypt: 0.0,
            hleg: 0.0,
            nleg: 0,
            aleg: blank,
            x3: 0.0,
            y3: 0.0,
            z3: 0.0,
            xv: 0.0,
            yv: 0.0,
            zv: 0.0,
            itic: 0,
            lgx: 0.0,
            lgy: 0.0,
            aa: vec![0.0; MAXAA + 1],
        }
    }

    pub fn viewr(&mut self, c: &mut Ctx) {
        let zero = 0.0f64;
        // default paper size is us letter size, margin 0.5in all around
        let xpaper = 8.5f64;
        let ypaper = 11.0f64;
        let xmarg = 1.0f64;
        let ymarg = 1.0f64;
        let dsize = 0.3f64;
        let dline = 0.0134f64;
        // default viewpoint and workbox
        let (dxv, dyv, dzv) = (15.0f64, -15.0f64, 15.0f64);
        let (dx3, dy3, dz3) = (2.5f64, 6.5f64, 2.5f64);

        //--start up the module
        let time = c.timer();
        c.io.so(&format!("\n viewr...display plots{}{}s", " ".repeat(47), ffmt::f(time, 8, 1)));
        c.io.se(&format!("\n viewr...{}{}s", " ".repeat(60), ffmt::f(time, 8, 1)));
        let v = c.io.input.read(&[Kind::Int, Kind::Int]);
        let infile = geti(&v[0], 0);
        let nps = geti(&v[1], 0);
        c.openz(infile, 0);
        self.lori = 1;
        self.istyle = 2;
        self.csize = dsize;
        self.ipcol = 0;
        c.repoz(infile);
        let mut inp = load(c, infile);
        let v = inp.read(&[Kind::Int, Kind::Int, Kind::Real, Kind::Int]);
        self.lori = geti(&v[0], self.lori);
        self.istyle = geti(&v[1], self.istyle);
        self.csize = getr(&v[2], self.csize);
        self.ipcol = geti(&v[3], self.ipcol);
        // default page size is paper size with 0.5in margin all around
        if self.lori == 1 {
            self.xpage = ypaper - ymarg;
            self.ypage = xpaper - xmarg;
        } else {
            self.xpage = xpaper - xmarg;
            self.ypage = ypaper - ymarg;
        }
        self.wline = dline;
        c.io.so("");
        c.io.so(&format!("{}{}", lab("lori"), ffmt::i(self.lori, 10)));
        c.io.so(&format!("{}{}", lab("xpage"), ffmt::f(self.xpage, 10, 3)));
        c.io.so(&format!("{}{}", lab("ypage"), ffmt::f(self.ypage, 10, 3)));
        c.io.so(&format!("{}{}", lab("istyle"), ffmt::i(self.istyle, 10)));
        c.io.so(&format!("{}{}", lab("size"), ffmt::f(self.csize, 10, 3)));
        c.io.so(&format!("{}{}", lab("ipcol"), ffmt::i(self.ipcol, 10)));

        //--initialize plotting
        self.g.gplot(c, self.lori, self.xpage, self.ypage, nps);

        //--loop over plots
        let mut nplot = 0;
        let mut i3d = 0;
        let mut iplot = 1;
        let mut nform = 0;
        let mut n = 0usize;
        let mut naa = 0usize;
        while iplot != 99 {
            iplot = 1;
            self.iwcol = 0;
            let mut factx = 1.0f64;
            let mut facty = 1.0f64;
            self.xll = 0.0;
            self.yll = 0.0;
            self.ww = self.xpage;
            self.wh = self.ypage;
            self.wr = 0.0;
            let v = inp.read(&[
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
            iplot = geti(&v[0], iplot);
            self.iwcol = geti(&v[1], self.iwcol);
            factx = getr(&v[2], factx);
            facty = getr(&v[3], facty);
            self.xll = getr(&v[4], self.xll);
            self.yll = getr(&v[5], self.yll);
            self.ww = getr(&v[6], self.ww);
            self.wh = getr(&v[7], self.wh);
            self.wr = getr(&v[8], self.wr);
            if iplot == 99 {
                continue;
            }
            c.io.so("");
            c.io.so(" -------------------------------------------------");
            c.io.so("");
            c.io.so(&format!("{}{}", lab("iplot"), ffmt::i(iplot, 10)));
            c.io.so(&format!("{}{}", lab("iwcol"), ffmt::i(self.iwcol, 10)));
            c.io.so(&format!("{}{}", lab("factx"), ffmt::e1p(factx, 10, 2)));
            c.io.so(&format!("{}{}", lab("facty"), ffmt::e1p(facty, 10, 2)));
            c.io.so(&format!("{}{}", lab("xll"), ffmt::f(self.xll, 10, 3)));
            c.io.so(&format!("{}{}", lab("yll"), ffmt::f(self.yll, 10, 3)));
            c.io.so(&format!("{}{}", lab("ww"), ffmt::f(self.ww, 10, 3)));
            c.io.so(&format!("{}{}", lab("wh"), ffmt::f(self.wh, 10, 3)));
            c.io.so(&format!("{}{}", lab("wa"), ffmt::f(self.wr, 10, 3)));
            let mut ierrb = 0;
            if iplot.abs() == 1 {
                let (t, k) = read_text(&mut inp);
                self.t1 = t;
                self.n1 = k;
                let (t, k) = read_text(&mut inp);
                self.t2 = t;
                self.n2 = k;
                c.io.so("");
                c.io.so(&format!("{}{}", " ".repeat(12), self.t1));
                c.io.so(&format!("{}{}", " ".repeat(12), self.t2));
                self.itype = 4;
                self.jtype = 0;
                self.igrid = 2;
                self.ileg = 0;
                self.xtag = 0.0;
                self.ytag = 0.0;
                let v = inp.read(&[Kind::Int, Kind::Int, Kind::Int, Kind::Int, Kind::Real, Kind::Real]);
                self.itype = geti(&v[0], self.itype);
                self.jtype = geti(&v[1], self.jtype);
                self.igrid = geti(&v[2], self.igrid);
                self.ileg = geti(&v[3], self.ileg);
                self.xtag = getr(&v[4], self.xtag);
                self.ytag = getr(&v[5], self.ytag);
                c.io.so("");
                c.io.so(&format!("{}{}", lab("itype"), ffmt::i(self.itype, 10)));
                c.io.so(&format!("{}{}", lab("jtype"), ffmt::i(self.jtype, 10)));
                c.io.so(&format!("{}{}", lab("igrid"), ffmt::i(self.igrid, 10)));
                c.io.so(&format!("{}{}", lab("ileg"), ffmt::i(self.ileg, 10)));
                if self.ileg == 1 {
                    c.io.so("");
                    c.io.so(&format!("{}{}", lab("xtag"), ffmt::e1p(self.xtag, 10, 2)));
                    c.io.so(&format!("{}{}", lab("ytag"), ffmt::e1p(self.ytag, 10, 2)));
                }
                if self.itype != 0 {
                    i3d = 0;
                    if self.itype <= 0 {
                        i3d = 1;
                        self.itype = -self.itype;
                    }
                    let (a, b, s, t, k) = read_axis(&mut inp);
                    self.xmin = a;
                    self.xmax = b;
                    self.xstp = s;
                    if (self.itype == 3 || self.itype == 4) && (self.xmin != zero || self.xmax != zero) {
                        self.xstp = 1.0;
                    }
                    self.xl = t;
                    self.nx = k;
                    axis_listing(c, "xlo", "xhi", "xstep", "xlabel", self.xmin, self.xmax, self.xstp, &self.xl);
                    let (a, b, s, t, k) = read_axis(&mut inp);
                    self.ymin = a;
                    self.ymax = b;
                    self.ystp = s;
                    if (self.itype == 2 || self.itype == 4) && (self.ymin != zero || self.ymax != zero) {
                        self.ystp = 1.0;
                    }
                    self.yl = t;
                    self.ny = k;
                    axis_listing(c, "ylo", "yhi", "ystep", "ylabel", self.ymin, self.ymax, self.ystp, &self.yl);
                    if self.jtype != 0 {
                        let (a, b, s, t, k) = read_axis(&mut inp);
                        self.zmin = a;
                        self.zmax = b;
                        self.zstp = s;
                        if self.jtype == 2 && (self.zmin != zero || self.zmax != zero) {
                            self.zstp = 1.0;
                        }
                        self.rl = t;
                        self.nr = k;
                        axis_listing(c, "rlo", "rhi", "rstep", "rlabel", self.zmin, self.zmax, self.zstp, &self.rl);
                    }
                }
            }
            if self.itype != 0 {
                inp.read(&[]);
                if i3d == 0 {
                    self.icon = 0;
                    self.isym = 0;
                    self.idash = 0;
                    self.iccol = 0;
                    self.ithick = 1;
                    self.ishade = 0;
                    let v = inp.read(&[Kind::Int; 6]);
                    self.icon = geti(&v[0], self.icon);
                    self.isym = geti(&v[1], self.isym);
                    self.idash = geti(&v[2], self.idash);
                    self.iccol = geti(&v[3], self.iccol);
                    self.ithick = geti(&v[4], self.ithick);
                    self.ishade = geti(&v[5], self.ishade);
                    c.io.so("");
                    c.io.so(&format!("{}{}", lab("icon"), ffmt::i(self.icon, 10)));
                    c.io.so(&format!("{}{}", lab("isym"), ffmt::i(self.isym, 10)));
                    c.io.so(&format!("{}{}", lab("idash"), ffmt::i(self.idash, 10)));
                    c.io.so(&format!("{}{}", lab("iccol"), ffmt::i(self.iccol, 10)));
                    c.io.so(&format!("{}{}", lab("ithick"), ffmt::i(self.ithick, 10)));
                    c.io.so(&format!("{}{}", lab("ishade"), ffmt::i(self.ishade, 10)));
                    if self.ileg != 0 {
                        let (t, k) = read_text(&mut inp);
                        self.aleg = t;
                        self.nleg = k;
                        if self.ileg == 1 {
                            c.io.so("");
                            c.io.so(&format!(" legend ... {}", self.aleg));
                        }
                        if self.ileg == 2 {
                            self.xtag = 0.0;
                            self.ytag = 0.0;
                            self.xpoint = 0.0;
                            let v = inp.read(&[Kind::Real; 3]);
                            self.xtag = getr(&v[0], self.xtag);
                            self.ytag = getr(&v[1], self.ytag);
                            self.xpoint = getr(&v[2], self.xpoint);
                            c.io.so("");
                            c.io.so(&format!(" tag ...... {}", self.aleg));
                            c.io.so(&format!("{}{}", lab("xtag"), ffmt::e1p(self.xtag, 10, 2)));
                            c.io.so(&format!("{}{}", lab("ytag"), ffmt::e1p(self.ytag, 10, 2)));
                            c.io.so(&format!("{}{}", lab("xpoint"), ffmt::e1p(self.xpoint, 10, 2)));
                        }
                    }
                } else {
                    self.xv = dxv;
                    self.yv = dyv;
                    self.zv = dzv;
                    self.x3 = dx3;
                    self.y3 = dy3;
                    self.z3 = dz3;
                    let v = inp.read(&[Kind::Real; 6]);
                    self.xv = getr(&v[0], self.xv);
                    self.yv = getr(&v[1], self.yv);
                    self.zv = getr(&v[2], self.zv);
                    self.x3 = getr(&v[3], self.x3);
                    self.y3 = getr(&v[4], self.y3);
                    self.z3 = getr(&v[5], self.z3);
                    let blank = " ".repeat(40);
                    c.io.so("");
                    c.io.so(&format!("{}{}", lab("3d viewpoint"), ffmt::f(self.xv, 10, 3)));
                    c.io.so(&format!("{}{}", blank, ffmt::f(self.yv, 10, 3)));
                    c.io.so(&format!("{}{}", blank, ffmt::f(self.zv, 10, 3)));
                    c.io.so(&format!("{}{}", lab("3d workbox"), ffmt::f(self.x3, 10, 3)));
                    c.io.so(&format!("{}{}", blank, ffmt::f(self.y3, 10, 3)));
                    c.io.so(&format!("{}{}", blank, ffmt::f(self.z3, 10, 3)));
                }

                nform = 0;
                let v = inp.read(&[Kind::Int]);
                nform = geti(&v[0], nform);
                c.io.so("");
                c.io.so(&format!("{}{}", lab("data nform"), ffmt::i(nform, 10)));

                if nform == 0 {
                    let mut i = 0usize;
                    ierrb = 0;
                    let mut idone = 0;
                    let flag = -99.0f64;
                    while idone == 0 {
                        i += 1;
                        let mut z = [flag, flag, 0.0, 0.0, 0.0, 0.0];
                        let v = inp.read(&[Kind::Real; 6]);
                        for j in 0..6 {
                            z[j] = getr(&v[j], z[j]);
                        }
                        if z[0] == flag && z[1] == flag {
                            idone = 1;
                        } else {
                            let a = &mut self.aa;
                            a[i] = z[0] * factx;
                            a[MMAX + i] = z[1] * facty;
                            a[5 * MMAX + i] = z[2] * facty;
                            a[6 * MMAX + i] = z[3] * facty;
                            if a[6 * MMAX + i] == zero {
                                a[6 * MMAX + i] = a[5 * MMAX + i];
                            }
                            a[3 * MMAX + i] = z[4] * factx;
                            a[4 * MMAX + i] = z[5] * factx;
                            if a[4 * MMAX + i] == zero {
                                a[4 * MMAX + i] = a[3 * MMAX + i];
                            }
                            if a[5 * MMAX + i] != zero {
                                ierrb = 1;
                            }
                            if a[3 * MMAX + i] != zero {
                                ierrb = 2;
                            }
                            if a[5 * MMAX + i] != zero && a[3 * MMAX + i] != zero {
                                ierrb = 3;
                            }
                        }
                    }
                    n = i - 1;
                } else if nform == 1 {
                    let mut l = 0usize;
                    let mut iskip = 0;
                    let flag = -99.0f64;
                    let mut idone = 0;
                    let mut ll = 0usize;
                    while idone == 0 {
                        let v = inp.read(&[Kind::Real]);
                        let yy = getr(&v[0], flag);
                        if yy == flag {
                            idone = 1;
                        } else {
                            if iskip == 0 {
                                if l + 5000 >= MAXAA {
                                    c.mess("viewr", "too much 3d data", "data truncated");
                                    iskip = 1;
                                }
                                l += 1;
                                self.aa[l] = yy;
                                l += 1;
                                self.aa[l] = 0.0;
                                ll = l;
                            }
                            let mut nn = 0;
                            let mut inside = 0;
                            while inside == 0 {
                                let v = inp.read(&[Kind::Real, Kind::Real]);
                                let xx = getr(&v[0], flag);
                                let zz = getr(&v[1], flag);
                                if xx == flag && zz == flag {
                                    inside = 1;
                                } else if iskip == 0 {
                                    nn += 1;
                                    l += 1;
                                    self.aa[l] = xx;
                                    l += 1;
                                    self.aa[l] = zz;
                                }
                            }
                            if iskip == 0 {
                                self.aa[ll] = nn as f64;
                            }
                        }
                    }
                    l += 1;
                    self.aa[l] = 0.0;
                    l += 1;
                    self.aa[l] = 0.0;
                    naa = l;
                }
            }

            if nplot != 0 && iplot == 1 {
                self.g.endp(c);
            }
            if iplot == -1 {
                self.g.endw(c);
            }
            if nform == 0 {
                self.set2d(c, iplot, n, ierrb);
            } else {
                self.set3d(c, iplot, naa);
            }
            nplot = 1;
        }

        self.g.endw(c);
        self.g.endp(c);
        self.g.gdone(c);
        c.closz(infile);
        let time = c.timer();
        c.io.so("");
        c.io.so(&format!("{}{}s", " ".repeat(69), ffmt::f(time, 8, 1)));
        c.io.so(&format!(" {}", "*".repeat(77)));
    }

    /// Set up 2D multi-curve plots (`set2d`). The data are in `aa`.
    fn set2d(&mut self, c: &mut Ctx, iplot: i32, n: usize, ierrb: i32) {
        let shade = 0.99f64;
        let bard = 0.03f64;
        let small = 1.0e-15f64;
        let twenty = 20e6f64;
        let grace = 0.0f64;
        let zero = 0.0f64;
        let one = 1.0f64;
        let ten = 10.0f64;
        let sl = |o: usize| -> Vec<f64> { self.aa[o + 1..=o + n.max(1)].to_vec() };
        let x = sl(0);
        let y = sl(MMAX);
        let dxm = sl(3 * MMAX);
        let dxp = sl(4 * MMAX);
        let dym = sl(5 * MMAX);
        let dyp = sl(6 * MMAX);
        let wt = self.wline;

        //--initial settings
        if iplot == 1 {
            if self.csize > zero {
                self.hlab = self.csize;
            }
            if self.csize < zero {
                self.hlab = -self.csize * self.wh;
            }
            self.hleg = 2.0 * self.hlab / 3.0;
            self.g.initp(c, self.lori, self.xpage, self.ypage, self.istyle, self.hlab, self.wline, 0, self.ipcol);
        }

        //--set up subplot area for current axes
        if iplot.abs() == 1 {
            let (t1, t2) = (self.t1.clone(), self.t2.clone());
            self.g.window(
                c,
                self.xll,
                self.yll,
                self.ww,
                self.wh,
                self.wr,
                t1.as_bytes(),
                self.n1,
                t2.as_bytes(),
                self.n2,
                0,
            );
            if self.itype == 0 {
                return;
            }
            let (_xpos, _ypos, xg, yg) = self.g.init2(c, self.jtype, self.iwcol);
            self.xg = xg;
            self.yg = yg;
        }

        //--set up regular axes or alternate y scale
        if iplot <= 1 {
            if iplot < -1 {
                self.ymin = self.zmin;
                self.ymax = self.zmax;
                self.ystp = self.zstp;
            }

            //--check for automatic scaling
            let mut xstep = self.xstp;
            let mut ystep = self.ystp;
            if self.xstp == zero || self.ystp == zero {
                if self.xstp == zero {
                    self.xmin = x[0];
                    self.xmax = x[0];
                }
                if self.ystp == zero || iplot >= -1 {
                    if self.ystp == zero {
                        self.ymax = y[0];
                        self.ymin = y[0];
                    }
                    for i in 2..=n {
                        if self.xstp == zero && iplot >= -1 {
                            if x[i - 1] < self.xmin {
                                self.xmin = x[i - 1];
                            }
                            if x[i - 1] > self.xmax {
                                self.xmax = x[i - 1];
                            }
                        }
                        if self.ystp == zero {
                            if y[i - 1] < self.ymin && y[i - 1] != small {
                                self.ymin = y[i - 1];
                            }
                            if y[i - 1] > self.ymax {
                                self.ymax = y[i - 1];
                            }
                        }
                    }

                    //--choose limits and step sizes for linear axes, if any
                    if self.itype <= 2 && iplot >= -1 && self.xstp == zero {
                        let major = ascalv(4, &mut self.xmin, &mut self.xmax);
                        xstep = (self.xmax - self.xmin) / major as f64;
                    }
                    if (iplot < -1 || self.itype == 1 || self.itype == 3)
                        && (iplot >= -1 || self.jtype == 1)
                        && self.ystp == zero
                    {
                        let major = ascalv(4, &mut self.ymin, &mut self.ymax);
                        ystep = (self.ymax - self.ymin) / major as f64;
                    }
                }
            }

            //--adjust limits for log scales
            if iplot >= -1 && self.itype >= 3 && self.xstp == zero {
                let top = log10(self.xmax);
                if self.xmax != twenty {
                    if top >= zero {
                        self.xmax = powi(ten, int(top + shade));
                    }
                    if top < zero {
                        self.xmax = powi(ten, int(top));
                    }
                }
                let xlft = log10(self.xmin);
                let ixlft = int(xlft);
                if xlft > zero {
                    self.xmin = powi(ten, ixlft);
                }
                if xlft < zero {
                    self.xmin = powi(ten, ixlft - 1);
                }
                if self.xmax / self.xmin > powi(ten, 13) {
                    self.xmin = powi(ten, int(top - 13.0));
                }
            }
            if (iplot < -1 || self.itype == 2 || self.itype == 4)
                && (iplot >= -1 || self.jtype == 2)
                && self.ystp == zero
            {
                let top = log10(self.ymax);
                if top >= zero {
                    self.ymax = powi(ten, int(top + shade));
                }
                if top < zero {
                    self.ymax = powi(ten, int(top));
                }
                let bot = log10(self.ymin);
                let ibot = int(bot);
                if bot > zero {
                    self.ymin = powi(ten, ibot);
                }
                if bot < zero {
                    self.ymin = powi(ten, ibot - 1);
                }
                if self.ymax / self.ymin > powi(ten, 8) {
                    self.ymin = powi(ten, int(top - 8.0));
                }
            }

            //--set up the axes and grid
            let (xg, yg) = (self.xg, self.yg);
            let (xmin, xmax, ymin, ymax) = (self.xmin, self.xmax, self.ymin, self.ymax);
            if iplot >= -1 {
                self.itic = 0;
                if self.igrid == 2 {
                    self.itic = -1;
                }
                if self.igrid == 3 {
                    self.itic = 1;
                }
                let itic = self.itic;
                let mut xop = xstep;
                let mut yop = ystep;
                if self.itype == 3 || self.itype == 4 {
                    xop = 0.0;
                }
                if self.itype == 2 || self.itype == 4 {
                    yop = 0.0;
                }
                let (xl, yl) = (self.xl.clone(), self.yl.clone());
                let (nx, ny) = (self.nx as i32, self.ny as i32);
                self.g.axis2(c, xmin, xmax, xop, xl.as_bytes(), -nx, itic, 0, xg, zero, zero, one, zero, zero, one, 0);
                self.g.axis2(c, xmin, xmax, xop, b" ", 0, -itic, 0, xg, zero, yg, one, zero, zero, one, 0);
                self.g.axis2(c, ymin, ymax, yop, yl.as_bytes(), ny, -itic, 0, yg, zero, zero, zero, one, -one, zero, 1);
                self.g.axis2(c, ymin, ymax, yop, b" ", 0, itic, 0, yg, xg, zero, zero, one, -one, zero, 1);
                if self.igrid == 1 {
                    self.g.grid2(c, 1, 1);
                }
            } else {
                //--alternate y axis
                let itic = self.itic;
                let rstep = ystep;
                let mut rop = rstep;
                if self.jtype == 2 {
                    rop = 0.0;
                }
                let rl = self.rl.clone();
                let nr = self.nr as i32;
                self.g.axis2(c, ymin, ymax, rop, rl.as_bytes(), -nr, -itic, 0, yg, xg, zero, zero, one, -one, zero, 1);
                self.g.axis2(c, ymin, ymax, rop, b" ", 0, itic, 0, yg, zero, zero, zero, one, -one, zero, 1);
            }

            //--locate legend block, if any
            if self.ileg == 1 {
                if self.xtag == zero && self.ytag == zero {
                    self.xpt = self.g.xscale(self.xmin) + self.hleg;
                    self.ypt = self.g.yscale(self.ymax) - 3.0 * self.hleg / 2.0;
                } else {
                    self.xpt = self.g.xscale(self.xtag);
                    self.ypt = self.g.yscale(self.ytag);
                }
            }
        }

        //--draw the curves on the new or existing frame
        //--using a clipping path just outside of the frame.
        self.g.frame2(c, self.xg, self.yg, grace, self.iccol);
        let bar = bard;
        if ierrb > 0 {
            self.erbar(c, &x, &y, n, &dxm, &dxp, &dym, &dyp, ierrb, bar);
        }
        let w = self.ithick as f64 * wt;
        let ssym = 3.0 * self.hleg / 10.0;
        self.g.curv2(c, &x, &y, n, self.idash, w, self.icon, self.isym, ssym, self.ishade);

        //--add curves tags or legend lines
        if self.ileg == 1 {
            self.legndb(c, iplot);
        }
        if self.ileg == 2 {
            self.tagit(c, &x, &y, n, self.itype);
        }

        //--finished with this call to setup
        self.g.endfr(c);
    }

    /// Draw error bars (`erbar`).
    fn erbar(
        &mut self,
        c: &mut Ctx,
        xx: &[f64],
        yy: &[f64],
        n: usize,
        dxm: &[f64],
        dxp: &[f64],
        dym: &[f64],
        dyp: &[f64],
        ixy: i32,
        w: f64,
    ) {
        let capd = 0.02f64;
        let zero = 0.0f64;
        let wt = self.wline;
        let mut wd = w;
        if wd == zero {
            wd = capd;
        }
        for np in 0..n {
            let xn = self.g.xscale(xx[np]);
            let yn = self.g.yscale(yy[np]);
            if ixy > 1 && (dxm[np] != zero || dxp[np] != zero) {
                let x1 = self.g.xscale(xx[np] - dxm[np]);
                let x2 = self.g.xscale(xx[np] + dxp[np]);
                self.g.vect3(c, x1, yn, zero, x2, yn, zero, wt, 0);
                self.g.vect3(c, x1, yn + wd, zero, x1, yn - wd, zero, wt, 0);
                self.g.vect3(c, x2, yn + wd, zero, x2, yn - wd, zero, wt, 0);
            }
            if ixy != 0
                && ixy != 2
                && xx[np] >= self.xmin
                && xx[np] <= self.xmax
                && yy[np] >= self.ymin
                && yy[np] <= self.ymax
                && (dym[np] != zero || dyp[np] != zero)
            {
                let y1 = self.g.yscale(yy[np] - dym[np]);
                let y2 = self.g.yscale(yy[np] + dyp[np]);
                self.g.vect3(c, xn, y1, zero, xn, y2, zero, wt, 0);
                self.g.vect3(c, xn - wd, y1, zero, xn + wd, y1, zero, wt, 0);
                self.g.vect3(c, xn - wd, y2, zero, xn + wd, y2, zero, wt, 0);
            }
        }
    }

    /// Add a line to the legend block (`legndb`).
    fn legndb(&mut self, c: &mut Ctx, iplot: i32) {
        let wd = 0.005f64;
        let zero = 0.0f64;
        let one = 1.0f64;
        let backgr = 1.0f64;
        let wt = self.wline;
        let hleg = self.hleg;
        let aleg = self.aleg.clone();
        let al = aleg.as_bytes();
        let box5 = |xta: f64, yta: f64, wleg: f64, lo: f64, hi: f64| -> ([f64; 5], [f64; 5]) {
            let x1 = xta - 2.0 * hleg / 10.0;
            let x2 = xta + wleg + 7.0 * one / 10.0 + 4.0 * hleg / 10.0;
            let y1 = yta - lo * hleg / 10.0;
            let y2 = yta - hi * hleg / 10.0;
            ([x1, x2, x2, x1, x1], [y1, y1, y2, y2, y1])
        };
        if iplot.abs() == 1 {
            self.lgx = self.xpt;
            self.lgy = self.ypt;
            let (xta, yta) = self.g.trans3(self.lgx, self.lgy, zero);
            let wleg = self.g.txtlen(al, self.nleg, self.istyle, hleg);
            let (xb, yb) = box5(xta, yta, wleg, 3.0, 0.0);
            self.g.poly2(c, &xb, &yb, 5, -wd, backgr);
        }
        let (x, y) = (self.lgx, self.lgy);
        let xc = [self.g.xinvrs(x), self.g.xinvrs(x + 5.0 * one / 10.0)];
        let yc = [self.g.yinvrs(y - 7.0 * hleg / 10.0), self.g.yinvrs(y - 7.0 * hleg / 10.0)];
        let (xta, yta) = self.g.trans3(x, y, zero);
        let wleg = self.g.txtlen(al, self.nleg, self.istyle, hleg);
        let (xb, yb) = box5(xta, yta, wleg, 14.0, 3.0);
        self.g.poly2(c, &xb, &yb, 5, -wd, backgr);
        let w = self.ithick as f64 * wt;
        if self.icon >= 0 {
            self.g.curv2(c, &xc, &yc, 2, self.idash, w, 0, 0, zero, 0);
        }
        let ssym = 3.0 * hleg / 10.0;
        let (u, v) = self.g.trans3(x + one / 4.0, y - 7.0 * hleg / 10.0, zero);
        if self.icon != 0 {
            self.g.dsym(c, u, v, self.isym, ssym);
        }
        self.g.text3(
            c,
            al,
            self.nleg,
            self.istyle,
            hleg,
            x + 7.0 * one / 10.0,
            y - 11.0 * hleg / 10.0,
            zero,
            one,
            zero,
            zero,
            zero,
            one,
            zero,
        );
        self.lgy = y - 11.0 * hleg / 10.0;
    }

    /// Add a tag to a curve (`tagit`).
    fn tagit(&mut self, c: &mut Ctx, x: &[f64], y: &[f64], n: usize, it: i32) {
        let wd = 0.005f64;
        let ivec = 1021;
        let zero = 0.0f64;
        let one = 1.0f64;
        let wt = self.wline;
        let backgr = 0.0f64;
        let hleg = self.hleg;
        let mut ypoint = 0.0f64;
        if self.xpoint > zero {
            let mut j = 1usize;
            while x[j - 1] < self.xpoint && j < n {
                j += 1;
            }
            if j == 1 {
                j = 2;
            }
            let jt = it + 1;
            c.terp1(x[j - 2], y[j - 2], x[j - 1], y[j - 1], self.xpoint, &mut ypoint, jt);
        }
        let xtp = self.g.xscale(self.xtag);
        let ytp = self.g.yscale(self.ytag);
        let (xta, yta) = self.g.trans3(xtp, ytp, zero);
        let aleg = self.aleg.clone();
        let al = aleg.as_bytes();
        let wleg = self.g.txtlen(al, self.nleg, self.istyle, hleg);
        let x1 = xta - 2.0 * hleg / 10.0;
        let x2 = xta + wleg + 4.0 * hleg / 10.0;
        let y1 = yta - 2.0 * hleg / 10.0;
        let y2 = yta + 12.0 * hleg / 10.0;
        let xb = [x1, x2, x2, x1, x1];
        let yb = [y1, y1, y2, y2, y1];
        self.g.poly2(c, &xb, &yb, 5, -wd, backgr);
        self.g.text3(c, al, self.nleg, self.istyle, hleg, xtp, ytp, zero, one, zero, zero, zero, one, zero);
        if self.xpoint <= zero {
            return;
        }
        let xpp = self.g.xscale(self.xpoint);
        let ypp = self.g.yscale(ypoint);
        let xxx = xtp - hleg / 2.0;
        let yyy = ytp + hleg / 2.0;
        self.g.vect3(c, xxx, yyy, zero, xpp, ypp, zero, wt, ivec);
    }

    /// Set up a 3D plot (`set3d`). The curves are in `aa`: for each
    /// curve, y, n and n (x,z) pairs; n = 0 ends the list.
    fn set3d(&mut self, c: &mut Ctx, iplot: i32, _nxyz: usize) {
        const LENGTH: usize = 2000;
        let big = 1.0e10f64;
        let kmax = 1999usize;
        let zero = 0.0f64;
        let one = 1.0f64;
        let wt = self.wline;

        if self.csize > zero {
            self.hlab = self.csize;
        }
        if self.csize < zero {
            self.hlab = -self.csize * self.wh;
        }
        if iplot == 1 {
            self.g.initp(c, self.lori, self.xpage, self.ypage, self.istyle, self.hlab, self.wline, 0, self.ipcol);
        }
        let (t1, t2) = (self.t1.clone(), self.t2.clone());
        self.g.window(
            c,
            self.xll,
            self.yll,
            self.ww,
            self.wh,
            self.wr,
            t1.as_bytes(),
            self.n1,
            t2.as_bytes(),
            self.n2,
            0,
        );
        self.g.init3(self.x3, self.y3, self.z3, self.xv, self.yv, self.zv, self.iwcol);

        let (mut xlo, mut xhi, mut ylo, mut yhi, mut zlo, mut zhi) = (big, -big, big, -big, big, -big);
        let mut lll = vec![0usize; LENGTH + 1];
        let mut i = 1usize;
        let mut j = 1usize;
        let mut nn = 1i32;
        while nn != 0 {
            lll[j] = i;
            let yn = self.aa[i];
            nn = nint(self.aa[i + 1]);
            if nn != 0 {
                if yn < ylo {
                    ylo = yn;
                }
                if yn > yhi {
                    yhi = yn;
                }
                for k in 1..=nn as usize {
                    let xn = self.aa[i + 2 * k];
                    if xn < xlo {
                        xlo = xn;
                    }
                    if xn > xhi {
                        xhi = xn;
                    }
                    let zn = self.aa[i + 2 * k + 1];
                    if zn < zlo {
                        zlo = zn;
                    }
                    if zn > zhi {
                        zhi = zn;
                    }
                }
                i += 2 + 2 * nn as usize;
                j += 1;
                if j > LENGTH {
                    c.error("set3d", "array overflow, increase the length parameter", " ");
                }
            }
        }
        let ncurv = j - 1;

        if self.zstp == zero {
            self.zmin = zlo;
            self.zmax = zhi;
            if self.jtype == 1 {
                let major = ascalv(2, &mut self.zmin, &mut self.zmax);
                self.zstp = (self.zmax - self.zmin) / major as f64;
            } else {
                log_limits(&mut self.zmin, &mut self.zmax);
            }
        }
        if self.ystp == zero {
            self.ymin = ylo;
            self.ymax = yhi;
            if self.itype == 1 || self.itype == 3 {
                let major = ascalv(2, &mut self.ymin, &mut self.ymax);
                self.ystp = (self.ymax - self.ymin) / major as f64;
            } else {
                log_limits(&mut self.ymin, &mut self.ymax);
            }
        }
        if self.xstp == zero {
            self.xmin = xlo;
            self.xmax = xhi;
            if self.itype == 1 || self.itype == 2 {
                let major = ascalv(2, &mut self.xmin, &mut self.xmax);
                self.xstp = (self.xmax - self.xmin) / major as f64;
            } else {
                log_limits(&mut self.xmin, &mut self.xmax);
            }
        }

        let (x3, y3, z3) = (self.x3, self.y3, self.z3);
        let (xmin, xmax, ymin, ymax, zmin, zmax) = (self.xmin, self.xmax, self.ymin, self.ymax, self.zmin, self.zmax);
        let (xl, yl, rl) = (self.xl.clone(), self.yl.clone(), self.rl.clone());
        let (nx, ny, nr) = (self.nx as i32, self.ny as i32, self.nr as i32);
        let g = &mut self.g;
        let mut zop = self.zstp;
        if self.jtype == 2 {
            zop = 0.0;
        }
        let xz = if x3 > zero { zero } else { x3 };
        g.axis3(c, zmin, zmax, zop, rl.as_bytes(), nr, 1, 1, z3, xz, zero, zero, zero, zero, one, zero, -one, zero, 1);

        let mut xop = self.xstp;
        if self.itype == 3 || self.itype == 4 {
            xop = 0.0;
        }
        g.axis3(
            c,
            xmin,
            xmax,
            xop,
            xl.as_bytes(),
            -nx,
            -1,
            0,
            x3,
            zero,
            zero,
            zero,
            one,
            zero,
            zero,
            zero,
            one,
            zero,
            0,
        );

        let mut yop = self.ystp;
        if self.itype == 2 || self.itype == 4 {
            yop = 0.0;
        }
        // xa: x3 when x3 > 0, else 0; xb: the other one
        let (xa, xb) = if x3 > zero { (x3, zero) } else { (zero, x3) };
        g.axis3(
            c,
            ymin,
            ymax,
            yop,
            yl.as_bytes(),
            -ny,
            -1,
            0,
            y3,
            xa,
            zero,
            zero,
            zero,
            one,
            zero,
            -one,
            zero,
            zero,
            0,
        );
        g.axis3(c, ymin, ymax, yop, b" ", 0, 0, 0, y3, xb, zero, zero, zero, one, zero, -one, zero, zero, 0);
        g.axis3(c, ymin, ymax, yop, b" ", 0, 0, 0, y3, xb, zero, z3, zero, one, zero, -one, zero, zero, 0);
        g.axis3(c, zmin, zmax, zop, b" ", 0, 0, 0, z3, xb, y3, zero, zero, zero, one, zero, -one, zero, 0);
        g.axis3(c, zmin, zmax, zop, b" ", 0, 0, 0, z3, xa, y3, zero, zero, zero, one, zero, -one, zero, 0);
        g.axis3(c, xmin, xmax, xop, b" ", 0, 0, 0, x3, zero, y3, zero, one, zero, zero, zero, one, zero, 0);
        g.axis3(c, xmin, xmax, xop, b" ", 0, 0, 0, x3, zero, y3, z3, one, zero, zero, zero, one, zero, 0);

        if self.igrid == 1 {
            g.grid3(c, 1, 1, 0);
            if x3 > zero {
                g.grid3(c, 0, 1, 1);
            } else {
                g.grid3(c, -1, 1, 1);
            }
            g.grid3(c, 1, -1, 1);
        }

        let mut x = vec![0.0f64; 2000];
        let mut y = vec![0.0f64; 2000];
        let mut z = vec![0.0f64; 2000];
        for j in 1..=ncurv {
            let l = lll[ncurv - j + 1];
            let yy = self.aa[l];
            if yy >= ymin && yy <= ymax {
                let n = nint(self.aa[l + 1]) as usize;
                x[0] = self.aa[l + 2];
                y[0] = yy;
                z[0] = zmin;
                let mut k = 2usize;
                for i in 1..=n {
                    if k < kmax {
                        let mut xk = self.aa[l + 2 * i];
                        if xk < xmin {
                            xk = xmin;
                        }
                        if xk > xmax {
                            xk = xmax;
                        }
                        x[k - 1] = xk;
                        y[k - 1] = yy;
                        let mut zk = self.aa[l + 2 * i + 1];
                        if zk < zmin {
                            zk = zmin;
                        }
                        if zk > zmax {
                            zk = zmax;
                        }
                        z[k - 1] = zk;
                        k += 1;
                    }
                }
                if k >= kmax {
                    c.mess("set3d", "curve truncated", " ");
                }
                x[k - 1] = self.aa[l + 2 * n];
                y[k - 1] = yy;
                z[k - 1] = zmin;
                self.g.curv3(c, &mut x, &mut y, &mut z, k, wt);
            }
        }
    }
}

/// The text of the plot file on unit `infile` (from its current position).
/// The log-axis limits of `set3d` (whole, .301 or .699 of a decade).
fn log_limits(amin: &mut f64, amax: &mut f64) {
    let d0 = 0.001f64;
    let d3 = 0.301f64;
    let d7 = 0.699f64;
    let zero = 0.0f64;
    let ten = 10.0f64;
    let top = log10(*amax);
    let mut itop = int(top);
    if top < zero {
        itop -= 1;
    }
    let it = itop as f64;
    let mut a = it + 1.0;
    if top <= it + d7 + d0 {
        a = it + d7;
    }
    if top <= it + d3 + d0 {
        a = it + d3;
    }
    if top <= it + d0 {
        a = it;
    }
    *amax = pow(ten, a);
    let bot = log10(*amin);
    let mut ibot = int(bot);
    if bot < zero {
        ibot -= 1;
    }
    let ib = ibot as f64;
    let mut b = ib;
    if bot >= ib + d3 - d0 {
        b = ib + d3;
    }
    if bot >= ib + d7 - d0 {
        b = ib + d7;
    }
    if bot >= ib + 1.0 - d0 {
        b = ib + 1.0;
    }
    *amin = pow(ten, b);
    if *amax / *amin > powi(ten, 13) {
        *amin = powi(ten, itop - 13);
    }
}

/// Choose axis limits and a step (`ascalv`). Returns `major`.
pub(crate) fn ascalv(m: i32, z1: &mut f64, z2: &mut f64) -> i32 {
    let zero = 0.0f64;
    let one = 1.0f64;
    let ten = 10.0f64;
    let tentho = 10000.0f64;
    let mut zmin = *z1;
    let mut zmax = *z2;
    if zmax <= zmin || m <= 0 || m > 20 {
        *z1 = 0.0;
        *z2 *= 2.0;
        return 1;
    }
    let fm = m as f64;
    let mut z;
    if zmax == zero || zmin == zero {
        zmax -= zmax.abs() / 1000000.0;
        zmin += zmin.abs() / 1000000.0;
    } else {
        let mut zbar = zmax / zmin;
        if zbar.abs() / 1000.0 >= one {
            zmin = 0.0;
        }
        if zbar.abs() * 1000.0 <= one {
            zmax = 0.0;
            zmax -= zmax.abs() / 1000000.0;
            zmin += zmin.abs() / 1000000.0;
        } else if ((zbar - 1.0).abs() - 5.0 * fm / 100000.0) > zero {
            zmax -= zmax.abs() / 1000000.0;
            zmin += zmin.abs() / 1000000.0;
        } else {
            zbar = (zmax + zmin) / 2.0;
            z = 26.0 * fm * zbar.abs() / 1000000.0;
            zmax = zbar + z;
            zmin = zbar - z;
        }
    }
    let mut p = (zmax - zmin) / fm;
    let mut iflag = 0;
    let mut tenk = 1.0f64;
    if p < one {
        iflag = 1;
        p = 1.0 / p;
    }
    while p >= tentho {
        p /= 10000.0;
        tenk *= 10000.0;
    }
    while p >= ten {
        p /= 10.0;
        tenk *= 10.0;
    }
    if iflag != 0 {
        p = 10.0 / p;
        tenk = one / 10.0 / tenk;
    }
    let mut test = 2.0 + one / 100.0;
    if p <= test {
        test = 2.0 - one / 100.0;
        p = if p <= test { 1.0 } else { 2.0 };
    } else {
        test = 5.0 - one / 100.0;
        p = if p < test { 2.0 } else { 5.0 };
    }
    let dz = p * tenk;
    let mut n1 = int(zmin / dz);
    let mut fn_ = n1 as f64;
    z = fn_ * dz;
    if z > zmin {
        z -= dz;
        n1 -= 1;
    }
    *z1 = z;
    let mut n2 = int(zmax / dz);
    fn_ = n2 as f64;
    z = fn_ * dz;
    if z < zmax {
        n2 += 1;
        z += dz;
    }
    *z2 = z;
    n2 - n1
}

fn load(c: &mut Ctx, infile: i32) -> ListInput {
    let mut text = Vec::new();
    while !c.io.line_eof(infile) {
        text.extend_from_slice(&c.io.read_line(infile));
        text.push(b'\n');
    }
    ListInput::new(text)
}

/// `read(infile,*) amin,amax,astp` and the axis label.
fn read_axis(inp: &mut ListInput) -> (f64, f64, f64, String, usize) {
    let v = inp.read(&[Kind::Real; 3]);
    let a = getr(&v[0], 0.0);
    let b = getr(&v[1], 0.0);
    let s = getr(&v[2], 0.0);
    let (t, k) = read_text(inp);
    (a, b, s, t, k)
}

/// The listing of one axis.
fn axis_listing(c: &mut Ctx, lo: &str, hi: &str, st: &str, ln: &str, a: f64, b: f64, s: f64, t: &str) {
    c.io.so("");
    c.io.so(&format!("{}{}", lab(lo), ffmt::e1p(a, 10, 2)));
    c.io.so(&format!("{}{}", lab(hi), ffmt::e1p(b, 10, 2)));
    c.io.so(&format!("{}{}", lab(st), ffmt::e1p(s, 10, 2)));
    c.io.so(&format!(" {} ... {}", ln, t));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn listing_labels_are_40_columns() {
        assert_eq!(lab("lori"), " lori ................................. ");
        assert_eq!(lab("3d viewpoint"), " 3d viewpoint ......................... ");
        for n in ["xpage", "data nform", "3d workbox", "xpoint"] {
            assert_eq!(lab(n).len(), 40);
        }
    }

    #[test]
    fn text_cards_keep_80_columns_and_give_the_last_non_blank() {
        let mut inp = ListInput::new(b"'<a>bc d'/\n/\n".to_vec());
        let (t, n) = read_text(&mut inp);
        assert_eq!(n, 7);
        assert_eq!(t.len(), MXC);
        assert!(t.starts_with("<a>bc d "));
        let (t, n) = read_text(&mut inp);
        assert_eq!((t.trim(), n), ("", 0));
    }
}

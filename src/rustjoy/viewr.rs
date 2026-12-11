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
use crate::fio::{Kind, ListInput, Val};
use crate::graph::Graph;

const MMAX: usize = 20000;
const MAXAA: usize = 500000;
const MXC: usize = 80;

fn geti(v: &Option<Val>, d: i32) -> i32 {
    match v {
        Some(Val::Int(i)) => *i,
        _ => d,
    }
}

fn getr(v: &Option<Val>, d: f64) -> f64 {
    match v {
        Some(Val::Real(x)) => *x,
        _ => d,
    }
}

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

    /// Draw a 2D plot (`set2d`): not ported yet (step 3).
    fn set2d(&mut self, _c: &mut Ctx, _iplot: i32, _n: usize, _ierrb: i32) {}

    /// Draw a 3D plot (`set3d`): not ported yet (step 4).
    fn set3d(&mut self, _c: &mut Ctx, _iplot: i32, _naa: usize) {}
}

/// The text of the plot file on unit `infile` (from its current position).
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

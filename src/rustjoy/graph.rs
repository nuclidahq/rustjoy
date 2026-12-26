//! The `graph` module of NJOY2016 (`graph.f90`): PostScript plotting for
//! VIEWR.
//!
//! The module variables (which keep their values from one VIEWR run to the
//! next, as in the Fortran) are the fields of `Graph`.
//!
//! The port is done in steps (see `docs/VIEWR_PLAN.md`).
//!
//! Text is handled as bytes. A Fortran character argument is blank past
//! its end here; the Fortran can read one byte past the end of a string
//! (`txt(i+1:i+1)` at the last character), which is the blank padding of
//! a `character(80)` variable in all VIEWR calls.

#![allow(clippy::too_many_arguments)]

use crate::endf::Ctx;
use crate::ffmt;
use crate::fmath::{cos, int, log10, nint, powi, sin, sqrt};
use crate::util::physics::PI;

/// Module variables of `graph`.
#[derive(Default, Clone)]
pub struct Graph {
    pub ipage: i32,
    pub nps: i32,
    pub width: f64,
    pub ht: f64,
    pub ifont: i32,
    pub xpaper: f64,
    pub ypaper: f64,
    pub ifg: i32,
    pub ibg: i32,
    pub land: i32,
    pub wt: f64,
    pub wg: f64,
    pub wa: f64,
    pub tic: f64,
    pub gap: f64,
    pub hf: f64,
    pub hl: f64,
    pub hn: f64,
    pub lfont: i32,
    pub fvx: f64,
    pub dvx: f64,
    pub fvy: f64,
    pub dvy: f64,
    pub fvz: f64,
    pub dvz: f64,
    pub logx: i32,
    pub logy: i32,
    pub logz: i32,
    pub xwll: f64,
    pub ywll: f64,
    pub www: f64,
    pub wwh: f64,
    pub wwr: f64,
    pub tspace: f64,
    pub rs: f64,
    pub ro: f64,
    pub rp: f64,
    pub ct: f64,
    pub st: f64,
    pub cp: f64,
    pub sp: f64,
    pub du: f64,
    pub dv: f64,
    pub ushift: f64,
    pub vshift: f64,
    pub uwidth: f64,
    pub xmin: f64,
    pub xmax: f64,
    pub xstp: f64,
    pub ymin: f64,
    pub ymax: f64,
    pub ystp: f64,
    pub zmin: f64,
    pub zmax: f64,
    pub zstp: f64,
    /// `cw`: the font width tables, loaded by `initp`.
    pub cw: Cw,
    /// The saved locals `wlast` and `ldash` of `drawh`.
    pub wlast: f64,
    pub ldash: i32,
    /// The locals `r`, `g`, `b` of `fillh`: a colour between the limits
    /// leaves them unset; the port keeps the last values.
    pub fr: f64,
    pub fg: f64,
    pub fb: f64,
}

/// The font width table `cw(128,3)` (zero until `initp` loads it).
#[derive(Clone)]
pub struct Cw(pub [[f64; 128]; 3]);

impl Default for Cw {
    fn default() -> Self {
        Cw([[0.0; 128]; 3])
    }
}

/// Byte `i` (1-based) of a Fortran string, blank past its end.
fn ch(t: &[u8], i: usize) -> u8 {
    if i >= 1 && i <= t.len() {
        t[i - 1]
    } else {
        b' '
    }
}

/// Set `temp(j:j)` in a `character(80)` buffer.
fn setc(temp: &mut Vec<u8>, j: usize, c: u8) {
    if temp.len() < j {
        temp.resize(j, b' ');
    }
    temp[j - 1] = c;
}

/// `temp='.5'` (the whole `character(80)` variable).
fn sett(temp: &mut Vec<u8>, v: &[u8]) {
    temp.clear();
    temp.extend_from_slice(v);
    temp.resize(80, b' ');
}

/// Decode an integer out of a string of length n.
pub fn iget(strng: &[u8], n: usize) -> i32 {
    let mut neg = 0;
    let mut ival = 0i32;
    for i in 1..=n {
        let c = ch(strng, i);
        if c.is_ascii_digit() {
            ival = 10 * ival + (c - b'0') as i32;
        } else if c == b'-' {
            neg = 1;
        }
    }
    if neg == 1 {
        ival = -ival;
    }
    ival
}

/// Decode a real out of a string of length n.
pub fn rget(strng: &[u8], n: usize) -> f64 {
    let ten = 10.0f64;
    let mut neg = 0;
    let mut ival = 0i32;
    let mut ipwr = 0i32;
    for i in 1..=n {
        let c = ch(strng, i);
        if c.is_ascii_digit() {
            ival = 10 * ival + (c - b'0') as i32;
            if ipwr != 0 {
                ipwr += 1;
            }
        } else if c == b'.' {
            ipwr = 1;
        } else if c == b'-' {
            neg = 1;
        }
    }
    let mut val = ival as f64;
    if ipwr != 0 {
        val *= crate::fmath::powi(ten, 1 - ipwr);
    }
    if neg == 1 {
        val = -val;
    }
    val
}

/// Strip leading and trailing blanks (and control bytes); the length.
pub fn stripv(s: &str) -> String {
    let b = s.as_bytes();
    let mut j = 0;
    let mut k = 0;
    for (i, c) in b.iter().enumerate() {
        if *c > 32 && *c < 127 {
            if j == 0 {
                j = i + 1;
            }
            k = i + 1;
        }
    }
    if j == 0 {
        return String::new();
    }
    String::from_utf8_lossy(&b[j - 1..k]).to_string()
}

impl Graph {
    pub fn new() -> Self {
        Graph { ldash: -1, ..Graph::default() }
    }

    fn w(&self, c: &mut Ctx, s: &str) {
        c.io.write_line(self.nps, s);
    }

    /// Initialize plotting (US letter paper).
    pub fn gplot(&mut self, c: &mut Ctx, lori: i32, xpage: f64, ypage: f64, nnps: i32) {
        self.xpaper = 8.5;
        self.ypaper = 11.0;
        self.ipage = 0;
        self.nps = nnps;
        c.openz(self.nps, 1);
        self.w(c, "%!PS-Adobe-");
        let (i1, i2, i3, i4);
        if lori == 0 {
            i1 = int((self.xpaper - xpage) * 72.0 / 2.0);
            i2 = int((self.ypaper - ypage) * 72.0 / 2.0);
            i3 = int(i1 as f64 + xpage * 72.0);
            i4 = int(i2 as f64 + ypage * 72.0);
            self.ushift = i1 as f64;
            self.vshift = i2 as f64;
            self.uwidth = xpage * 72.0;
        } else {
            i1 = int((self.ypaper - xpage) * 72.0 / 2.0);
            i2 = int((self.xpaper - ypage) * 72.0 / 2.0);
            i3 = int(i1 as f64 + ypage * 72.0);
            i4 = int(i2 as f64 + xpage * 72.0);
            self.ushift = i2 as f64;
            self.vshift = i1 as f64;
            self.uwidth = ypage * 72.0;
        }
        let s = format!("%%BoundingBox: {}{}{}{}", ffmt::i(i1, 5), ffmt::i(i2, 5), ffmt::i(i3, 5), ffmt::i(i4, 5));
        self.w(c, &s);
        self.w(c, "%%Pages: (atend)");
        if lori == 1 {
            self.w(c, "%%Orientation: Landscape");
        }
        if lori == 0 {
            self.w(c, "%%Orientation: Portrait");
        }
        self.w(c, "2 setlinecap");
    }

    /// Finalize plotting.
    pub fn gdone(&mut self, c: &mut Ctx) {
        self.w(c, "%gdone");
        self.w(c, "%%Trailer");
        let w = if self.ipage < 10 {
            1
        } else if self.ipage < 100 {
            2
        } else {
            3
        };
        let s = format!("%%Pages: {}", ffmt::i(self.ipage, w));
        self.w(c, &s);
        self.w(c, "%%EOF");
        c.closz(self.nps);
    }

    /// End a clipping path.
    pub fn gend(&mut self, c: &mut Ctx) {
        self.w(c, "stroke grestore newpath");
        self.w(c, "%gend");
    }

    /// Start a plotting page.
    pub fn newp(&mut self, c: &mut Ctx) {
        self.ipage += 1;
        let s = format!("%%Page:{}{}", ffmt::i(self.ipage, 4), ffmt::i(self.ipage, 4));
        self.w(c, &s);
    }

    /// End a plotting page.
    pub fn endp(&mut self, c: &mut Ctx) {
        self.w(c, "stroke");
        self.w(c, "showpage");
        self.w(c, "%endp");
    }

    /// End a window: reset the clipping path and the default transform.
    pub fn endw(&mut self, c: &mut Ctx) {
        self.gend(c);
        self.ro = 1.0;
        self.rs = 1.0;
        self.ct = 0.0;
        self.st = 1.0;
        self.cp = 0.0;
        self.sp = -1.0;
        self.du = 0.0;
        self.dv = 0.0;
        self.www = 0.0;
        self.wwh = 0.0;
        self.wwr = 0.0;
    }
}

/// `ifrgb(k,i)`: a curve colour. The Fortran can read past the ends of
/// the table: in the NJOY2016 program `ibrgb` comes just before `ifrgb`
/// (so column 0 is the last `ibrgb` colour), and zero padding comes
/// after it.
fn frgb(k: usize, i: i32) -> i32 {
    if i == 0 {
        IBRGB[7][k - 1]
    } else if (1..=9).contains(&i) {
        IFRGB[(i - 1) as usize][k - 1]
    } else {
        0
    }
}

/// `f6.3` three times.
fn rgb3(r: f64, g: f64, b: f64) -> String {
    format!("{}{}{}", ffmt::f(r, 6, 3), ffmt::f(g, 6, 3), ffmt::f(b, 6, 3))
}

/// The clamp of a page position in moveh, drawh and dchr.
fn clamp(mut u: f64, mut v: f64) -> (f64, f64) {
    let mut test = 2000.0;
    if u > test {
        u = 2000.0;
    }
    test = -1000.0;
    if u < test {
        u = -1000.0;
    }
    test = 2000.0;
    if v > test {
        v = 2000.0;
    }
    test = -1000.0;
    if v < test {
        v = -1000.0;
    }
    (u, v)
}

impl Graph {
    /// Initialize the page: size, orientation, font, height, line width
    /// and the page background colour.
    pub fn initp(
        &mut self,
        c: &mut Ctx,
        iori: i32,
        xpage: f64,
        ypage: f64,
        istyle: i32,
        htt: f64,
        wtt: f64,
        _ibord: i32,
        ipcol: i32,
    ) {
        // load font tables
        self.cw = Cw(CW);
        // width of border line (a default-real constant in the Fortran)
        let wbord = 0.005f32 as f64;
        self.land = iori;
        self.ifont = istyle;
        self.width = wtt;
        self.ht = htt;
        self.ibg = 1 + ipcol;
        self.ifg = 1;
        self.ro = 1.0;
        self.rs = 1.0;
        self.ct = 0.0;
        self.st = 1.0;
        self.cp = 0.0;
        self.sp = -1.0;
        self.du = 0.0;
        self.dv = 0.0;
        self.xwll = 0.0;
        self.ywll = 0.0;
        self.www = 0.0;
        self.wwh = 0.0;
        self.wwr = 0.0;
        self.newp(c);
        let x = [0.0, xpage, xpage, 0.0, 0.0];
        let y = [0.0, 0.0, ypage, ypage, 0.0];
        let mut w = wbord;
        if self.ibg == 1 {
            w = -1.0;
        }
        let backgr = 1.0;
        self.poly2(c, &x, &y, 5, w, backgr);
    }

    /// Set up a window on the page and write the titles (if any).
    pub fn window(
        &mut self,
        c: &mut Ctx,
        xll: f64,
        yll: f64,
        ww: f64,
        wh: f64,
        wr: f64,
        t1: &[u8],
        n1: usize,
        t2: &[u8],
        n2: usize,
        ibord: i32,
    ) {
        let zero = 0.0;
        let one = 1.0;
        self.ifg = 1;
        let wbord = 0.005f64;
        self.xwll = xll;
        self.ywll = yll;
        self.www = ww;
        self.wwh = wh;
        self.wwr = wr;
        if ibord != 0 {
            let w = wbord;
            let (www, wwh) = (self.www, self.wwh);
            self.vect2(c, zero, zero, zero, wwh, w, 0);
            self.vect2(c, zero, wwh, www, wwh, w, 0);
            self.vect2(c, www, wwh, www, zero, w, 0);
            self.vect2(c, www, zero, zero, zero, w, 0);
        }
        let (ull, vll) = self.transw(zero, zero);
        let (uur, vur) = self.transw(self.www, self.wwh);
        self.gset(c, ull, vll, uur, vur);
        self.tspace = 0.0;
        if n1 != 0 {
            let x = 3.0 * self.ht;
            let mut y = self.wwh - 3.0 * self.ht / 2.0;
            self.tspace += 3.0 * self.ht / 2.0;
            let (f, h) = (self.ifont, self.ht);
            self.text2(c, t1, n1, f, h, x, y, one, zero, zero, one);
            if n2 != 0 {
                y -= self.ht + self.ht / 5.0;
                self.tspace += 3.0 * self.ht / 2.0;
                self.text2(c, t2, n2, f, h, x, y, one, zero, zero, one);
            }
        }
    }

    /// Coordinate transformation for the window.
    pub fn transw(&self, x: f64, y: f64) -> (f64, f64) {
        if self.www == 0.0 {
            (x, y)
        } else {
            let ct = cos(2.0 * PI * self.wwr / 360.0);
            let st = sin(2.0 * PI * self.wwr / 360.0);
            (self.xwll + x * ct - y * st, self.ywll + x * st + y * ct)
        }
    }

    /// The 3D perspective transformation.
    pub fn trans3(&self, x: f64, y: f64, z: f64) -> (f64, f64) {
        let xo = self.ct * (self.cp * x + self.sp * y) + self.st * z;
        let s = self.rs / (self.ro - xo);
        let u = s * (-self.sp * x + self.cp * y) + self.du;
        let v = s * (-self.st * (self.cp * x + self.sp * y) + self.ct * z) + self.dv;
        (u, v)
    }

    /// Draw a 2D vector.
    pub fn vect2(&mut self, c: &mut Ctx, x1: f64, y1: f64, x2: f64, y2: f64, w: f64, ivec: i32) {
        self.vect3(c, x1, y1, 0.0, x2, y2, 0.0, w, ivec);
    }

    /// Draw a 3D vector of thickness w; ivec != 0 adds an arrow head.
    pub fn vect3(&mut self, c: &mut Ctx, x1: f64, y1: f64, z1: f64, x2: f64, y2: f64, z2: f64, w: f64, ivec: i32) {
        let ahead = 0.2f64;
        let (wu1, wv1) = self.trans3(x1, y1, z1);
        let (wu2, wv2) = self.trans3(x2, y2, z2);
        let (u1, v1) = self.transw(wu1, wv1);
        let (u2, v2) = self.transw(wu2, wv2);
        if ivec == 0 {
            self.moveh(c, u1, v1);
            self.drawh(c, u2, v2, w, 0);
        } else {
            let head = ahead;
            let r = sqrt((u2 - u1) * (u2 - u1) + (v2 - v1) * (v2 - v1));
            let wx = w * (u2 - u1) / r;
            let wy = w * (v2 - v1) / r;
            let dx = head * (u2 - u1) / r;
            let dy = head * (v2 - v1) / r;
            let hx = dx / 2.0;
            let hy = dy / 2.0;
            self.moveh(c, u1, v1);
            self.drawh(c, u2 - wx, v2 - wy, w, 0);
            self.moveh(c, u2 - dx - hy, v2 - dy + hx);
            self.drawh(c, u2, v2, w, 0);
            self.drawh(c, u2 - dx + hy, v2 - dy - hx, w, 0);
        }
    }

    /// Draw a filled 2D polygon (x and y are 0-based slices of n points).
    pub fn poly2(&mut self, c: &mut Ctx, x: &[f64], y: &[f64], n: usize, w: f64, fill: f64) {
        self.moveh(c, x[0], y[0]);
        for i in 1..n {
            self.drawh(c, x[i], y[i], w, 0);
        }
        self.fillh(c, fill);
    }

    /// Draw a 3D polygon.
    pub fn poly3(&mut self, c: &mut Ctx, x: &[f64], y: &[f64], z: &[f64], n: usize, w: f64) {
        let (wu, wv) = self.trans3(x[0], y[0], z[0]);
        let (u, v) = self.transw(wu, wv);
        self.moveh(c, u, v);
        for i in 1..n {
            let (wu, wv) = self.trans3(x[i], y[i], z[i]);
            let (u, v) = self.transw(wu, wv);
            self.drawh(c, u, v, w, 0);
        }
    }

    /// Fill the current path with hatching or cross hatching.
    pub fn hatch(&mut self, c: &mut Ctx, ihatch: i32, wu1: f64, wv1: f64, wu2: f64, wv2: f64) {
        let w = 0.003f64;
        let oh2 = 0.02f64;
        let iop = (ihatch - 1) / 10;
        let dx = oh2 * (10 - ihatch + 10 * iop + 1) as f64;
        let ww = wv2 - wv1;
        self.cclip(c);
        if iop == 1 || iop == 3 {
            let mut x1 = wu1 - dx * int(ww / dx) as f64 - dx;
            let y1 = wv1;
            let y2 = wv2;
            while x1 < wu2 + w {
                x1 += dx;
                let (u, v) = self.transw(x1, y1);
                self.moveh(c, u, v);
                let x2 = x1 + ww;
                let (u, v) = self.transw(x2, y2);
                self.drawh(c, u, v, w, 0);
            }
        }
        if iop == 2 || iop == 3 {
            let mut x1 = wu2 - dx * int((wu2 - wu1 + ww) / dx) as f64 - dx;
            let mut x2 = wu2 + w - 1.0;
            let y1 = wv1;
            let y2 = wv2;
            while x2 < wu2 + w {
                x1 += dx;
                let (u, v) = self.transw(x1, y1);
                self.moveh(c, u, v);
                x2 = x1 - ww;
                let (u, v) = self.transw(x2, y2);
                self.drawh(c, u, v, w, 0);
            }
        }
        self.nclip(c);
    }

    /// Draw a 2D text string.
    pub fn text2(
        &mut self,
        c: &mut Ctx,
        txt: &[u8],
        ntxt: usize,
        ifont: i32,
        ht: f64,
        xo: f64,
        yo: f64,
        xx: f64,
        yx: f64,
        xy: f64,
        yy: f64,
    ) {
        self.text3(c, txt, ntxt, ifont, ht, xo, yo, 0.0, xx, yx, 0.0, xy, yy, 0.0);
    }

    /// Draw a text string (with instructions) in 3D perspective.
    pub fn text3(
        &mut self,
        c: &mut Ctx,
        txt: &[u8],
        ntxt: usize,
        ifont: i32,
        ht: f64,
        xo: f64,
        yo: f64,
        zo: f64,
        xx: f64,
        yx: f64,
        zx: f64,
        xy: f64,
        yy: f64,
        zy: f64,
    ) {
        let mut scale = 1.0f64;
        let mut x = xo;
        let mut y = yo;
        let mut z = zo;
        let mut delta = 0.0f64;
        let mut cbase = 0.0f64;
        let mut celev;
        let mut icase = 0;
        let mut ialf = 0;
        let mut imode = 0;
        let mut jfont = ifont;
        let mut i = 1usize;
        let mut j = 0usize;
        let mut comm = b' ';
        let mut temp: Vec<u8> = vec![b' '; 80];
        while i <= ntxt {
            let mut cc = ch(txt, i);
            if imode == 1 {
                if cc.is_ascii_digit() || cc == b'.' || cc == b'-' || cc == b'X' {
                    j += 1;
                    setc(&mut temp, j, cc);
                } else {
                    if j == 0 {
                        setc(&mut temp, 1, b'D');
                        j = 1;
                    }
                    if comm == b'E' || comm == b'L' {
                        if temp[0] == b'D' {
                            sett(&mut temp, b".5");
                            j = 2;
                        }
                        if temp[0] == b'X' {
                            celev = 0.0;
                        } else {
                            let dy = rget(&temp, j);
                            let up = (dy > 0.0) == (comm == b'E');
                            celev = if up { ht * dy } else { -ht * dy };
                        }
                        delta = celev;
                    } else if comm == b'H' {
                        if temp[0] == b'D' {
                            sett(&mut temp, b".7");
                            j = 2;
                        }
                        if temp[0] == b'X' {
                            scale = 1.0;
                        } else {
                            scale = rget(&temp, j);
                        }
                    } else if comm == b'O' {
                        let dy = rget(&temp, j);
                        cbase += dy;
                    } else if comm == b'F' {
                        jfont = iget(&temp, j);
                    } else if comm == b'M' {
                        ialf = iget(&temp, j);
                    }
                    comm = cc;
                    j = 0;
                    if cc == b'<' || cc == b'>' || cc == b'[' || cc == b']' {
                        imode = 0;
                        i -= 1;
                    }
                }
            } else {
                let mut ins = 0;
                let mut iskip = 0;
                let next = ch(txt, i + 1);
                if cc == b'#' {
                    if next == b'#' {
                        i += 1;
                    } else {
                        ins = 1;
                    }
                }
                if cc == b'<' || cc == b'>' || cc == b'[' || cc == b']' {
                    if next == cc {
                        i += 1;
                    } else {
                        jfont = if cc == b'<' || cc == b'>' { ifont } else { 3 };
                        icase = if cc == b'<' || cc == b'[' { 1 } else { 0 };
                        iskip = 1;
                    }
                }
                if ins == 1 {
                    imode = 1;
                    comm = cc;
                    j = 0;
                } else if iskip == 1 {
                } else {
                    if icase == 1 {
                        let mut ii = cc as i32;
                        if ii >= 96 {
                            ii -= 32;
                        }
                        cc = ii as u8;
                    }
                    let siz = scale * ht;
                    let wi = self.ssum(&[cc], 1, jfont, ialf, siz);
                    let xn = x + delta * xy;
                    let yn = y + delta * yy;
                    let zn = z + delta * zy;
                    let (wu, wv) = self.trans3(xn, yn, zn);
                    let (u, v) = self.transw(wu, wv);
                    let (wu, wv) = self.trans3(xn + xx, yn + yx, zn + zx);
                    let (mut ux, mut vx) = self.transw(wu, wv);
                    let (wu, wv) = self.trans3(xn + xy, yn + yy, zn + zy);
                    let (mut uy, mut vy) = self.transw(wu, wv);
                    ux -= u;
                    vx -= v;
                    uy -= u;
                    vy -= v;
                    self.dchr(c, u, v, cc, jfont, ialf, siz, ux, vx, uy, vy);
                    x += wi * xx;
                    y += wi * yx;
                    z += wi * zx;
                }
            }
            i += 1;
        }
        let _ = cbase;
    }

    /// The length of a text string (with instructions).
    pub fn txtlen(&self, txt: &[u8], ntxt: usize, ifont: i32, ht: f64) -> f64 {
        let mut siz = 0.0f64;
        let mut cbase = 0.0f64;
        let mut icase = 0;
        let mut ialf = 0;
        let mut scale = 1.0f64;
        let mut imode = 0;
        let mut jfont = ifont;
        let mut i = 1usize;
        let mut j = 0usize;
        // `l` has no initial value in the Fortran
        let mut l = 0usize;
        let mut comm = b' ';
        let mut temp: Vec<u8> = vec![b' '; 80];
        while i <= ntxt {
            let mut cc = ch(txt, i);
            if imode == 1 {
                if cc.is_ascii_digit() || cc == b'.' || cc == b'-' || cc == b'X' {
                    j += 1;
                    setc(&mut temp, j, cc);
                } else {
                    if j == 0 {
                        setc(&mut temp, 1, b'D');
                        j = 1;
                    }
                    if comm == b'E' || comm == b'L' {
                        if temp[0] == b'D' {
                            sett(&mut temp, b".5");
                            j = 2;
                        }
                        if temp[0] != b'X' {
                            let _ = rget(&temp, j);
                        }
                    } else if comm == b'H' {
                        if temp[0] == b'D' {
                            sett(&mut temp, b".7");
                            j = 2;
                        }
                        if temp[0] == b'X' {
                            scale = 1.0;
                        } else {
                            scale = rget(&temp, j);
                        }
                    } else if comm == b'O' {
                        let y = rget(&temp, j);
                        cbase += y;
                    } else if comm == b'F' {
                        jfont = iget(&temp, j);
                    } else if comm == b'M' {
                        ialf = iget(&temp, j);
                    }
                    comm = cc;
                    j = 0;
                    if cc == b'<' || cc == b'>' || cc == b'[' || cc == b']' {
                        imode = 0;
                    }
                }
            } else {
                let mut ins = 0;
                let mut iskip = 0;
                if i < ntxt {
                    let next = ch(txt, i + 1);
                    if cc == b'#' {
                        if next == b'#' {
                            i += 1;
                        } else {
                            ins = 1;
                        }
                    }
                    if cc == b'<' || cc == b'>' || cc == b'[' || cc == b']' {
                        if next == cc {
                            i += 1;
                        } else {
                            icase = if cc == b'<' || cc == b'[' { 1 } else { 0 };
                            jfont = if cc == b'<' || cc == b'>' { ifont } else { 3 };
                            iskip = 1;
                        }
                    }
                }
                if ins == 1 {
                    imode = 1;
                    siz += self.ssum(&temp, l, jfont, ialf, scale);
                    comm = cc;
                    j = 0;
                } else if iskip == 1 {
                } else if ialf == 0 {
                    j += 1;
                    if icase == 1 {
                        let mut ii = cc as i32;
                        if ii >= 96 {
                            ii -= 32;
                        }
                        cc = ii as u8;
                    }
                    setc(&mut temp, j, cc);
                    if cc != b' ' {
                        l = j;
                    }
                } else {
                    j += 1;
                    let num = format!("\\{:03o}", cc as u32 + 128);
                    for (k, b) in num.bytes().enumerate() {
                        setc(&mut temp, j + k, b);
                    }
                    j += 3;
                    l = j;
                }
            }
            i += 1;
        }
        let _ = cbase;
        if j > 0 {
            siz += self.ssum(&temp, l, jfont, ialf, scale);
        }
        siz * ht
    }

    /// Sum of character widths (for txtlen and text3).
    fn ssum(&self, temp: &[u8], l: usize, ifont: i32, _ialf: i32, scale: f64) -> f64 {
        let mut s = 0.0f64;
        for i in 1..=l {
            s += scale * self.charw(ch(temp, i), ifont);
        }
        s
    }

    /// Character widths for the built-in fonts.
    fn charw(&self, c: u8, itable: i32) -> f64 {
        let i = 1 + c as usize;
        self.cw.0[(itable - 1) as usize][i - 1]
    }

    /// Set up a clipping path.
    pub fn gset(&mut self, c: &mut Ctx, ull: f64, vll: f64, uur: f64, vur: f64) {
        let width = 0.005f64;
        self.w(c, "%gset");
        self.moveh(c, ull, vll);
        let w = width;
        self.drawh(c, uur, vll, w, 0);
        self.drawh(c, uur, vur, w, 0);
        self.drawh(c, ull, vur, w, 0);
        self.drawh(c, ull, vll, w, 0);
        self.w(c, " gsave clip newpath");
    }

    /// Low-level move (with the portrait-landscape rotation).
    pub fn moveh(&mut self, c: &mut Ctx, x: f64, y: f64) {
        let (u1, v1) = if self.land == 1 {
            (self.uwidth - 72.0 * y + self.ushift, 72.0 * x + self.vshift)
        } else {
            (72.0 * x + self.ushift, 72.0 * y + self.vshift)
        };
        self.w(c, "stroke");
        self.w(c, "newpath");
        let rgb = 255.0f64;
        let r = frgb(1, self.ifg) as f64 / rgb;
        let g = frgb(2, self.ifg) as f64 / rgb;
        let b = frgb(3, self.ifg) as f64 / rgb;
        self.w(c, &format!("{} setrgbcolor", rgb3(r, g, b)));
        let (u1, v1) = clamp(u1, v1);
        self.w(c, &format!("{}{} moveto", ffmt::f(u1, 9, 2), ffmt::f(v1, 9, 2)));
    }

    /// Low-level draw with line-type control; w < 0 draws nothing.
    pub fn drawh(&mut self, c: &mut Ctx, x: f64, y: f64, w: f64, idash: i32) {
        if w < 0.0 {
            self.wlast = w;
            self.ldash = idash;
            return;
        }
        if w != self.wlast {
            self.w(c, &format!("{} setlinewidth", ffmt::f(72.0 * w, 8, 3)));
            self.wlast = w;
        }
        if idash != self.ldash {
            let f = |v: &[f64]| v.iter().map(|x| ffmt::f(*x, 9, 2)).collect::<String>();
            let a = 72.0 * w;
            if idash == 0 {
                self.w(c, "[] 0 setdash");
            } else if idash == 1 {
                self.w(c, &format!("[{}] 0 setdash", f(&[a * 5.0, a * 3.0])));
            } else if idash == 2 {
                self.w(c, &format!("[{}] 0 setdash", f(&[a * 6.0, a * 3.0, a * 3.0, a * 3.0])));
            } else if idash == 3 {
                self.w(c, &format!("[{}] 0 setdash", f(&[a * 6.0, a * 3.0, a * 1.0, a * 3.0])));
            } else if idash == 4 {
                self.w(c, &format!("[{}] 0 setdash", f(&[a * 1.0, a * 3.0])));
            }
            self.ldash = idash;
        }
        let (u, v) = if self.land == 1 {
            (self.uwidth - 72.0 * y + self.ushift, 72.0 * x + self.vshift)
        } else {
            (72.0 * x + self.ushift, 72.0 * y + self.vshift)
        };
        let (u, v) = clamp(u, v);
        self.w(c, &format!("{}{} lineto", ffmt::f(u, 9, 2), ffmt::f(v, 9, 2)));
    }

    /// Fill the current path with the background (1) or foreground (0)
    /// colour, a gray or a shading colour.
    pub fn fillh(&mut self, c: &mut Ctx, color: f64) {
        let rgb = 255.0f64;
        let mut cmin = 1.0f64;
        cmin /= 100.0;
        let mut cmax = 1.0f64;
        cmax = 1.0 - cmax / 100.0;
        let ifg = self.ifg;
        if color > cmax {
            let k = (self.ibg - 1) as usize;
            self.fr = IBRGB[k][0] as f64 / rgb;
            self.fg = IBRGB[k][1] as f64 / rgb;
            self.fb = IBRGB[k][2] as f64 / rgb;
        } else if color < cmin && ifg <= 10 {
            self.fr = frgb(1, ifg) as f64 / rgb;
            self.fg = frgb(2, ifg) as f64 / rgb;
            self.fb = frgb(3, ifg) as f64 / rgb;
        } else if color < cmin && ifg <= 20 {
            let ten = 10.0f64;
            self.fr = (20 - ifg) as f64 / ten;
            self.fg = (20 - ifg) as f64 / ten;
            self.fb = (20 - ifg) as f64 / ten;
        } else if color < cmin && ifg > 20 {
            let k = (ifg - 41) as usize;
            self.fr = ISRGB[k][0] as f64 / rgb;
            self.fg = ISRGB[k][1] as f64 / rgb;
            self.fb = ISRGB[k][2] as f64 / rgb;
        }
        let s = format!("gsave{} setrgbcolor fill grestore", rgb3(self.fr, self.fg, self.fb));
        self.w(c, &s);
    }

    /// Set up a clipping path on the current path.
    pub fn cclip(&mut self, c: &mut Ctx) {
        self.w(c, "%cclip");
        self.w(c, "gsave clip newpath");
    }

    /// End the clipping path on the current path.
    pub fn nclip(&mut self, c: &mut Ctx) {
        self.w(c, "stroke grestore");
        self.w(c, "%nclip");
    }

    /// Cancel the current curve path (shaded regions without borders).
    pub fn ncurve(&mut self, c: &mut Ctx) {
        self.w(c, "newpath");
    }

    /// Draw one character in perspective.
    pub fn dchr(
        &mut self,
        c: &mut Ctx,
        x: f64,
        y: f64,
        cc: u8,
        ifont: i32,
        ialf: i32,
        ht: f64,
        xx: f64,
        yx: f64,
        xy: f64,
        yy: f64,
    ) {
        let (u, v, ux, vx, uy, vy) = if self.land == 1 {
            (self.uwidth - 72.0 * y + self.ushift, 72.0 * x + self.vshift, -72.0 * yx, 72.0 * xx, -72.0 * yy, 72.0 * xy)
        } else {
            (72.0 * x + self.ushift, 72.0 * y + self.vshift, 72.0 * xx, 72.0 * yx, 72.0 * xy, 72.0 * yy)
        };
        let (u, v) = clamp(u, v);
        self.w(c, &format!("{}{} moveto", ffmt::f(u, 9, 2), ffmt::f(v, 9, 2)));
        let name = stripv(FONT[(ifont - 1) as usize]);
        let s = format!(
            "/{} findfont [{}{}{}{} 0. 0.] makefont setfont",
            name,
            ffmt::f(ht * ux, 7, 2),
            ffmt::f(ht * vx, 7, 2),
            ffmt::f(ht * uy, 7, 2),
            ffmt::f(ht * vy, 7, 2)
        );
        self.w(c, &s);
        let mut line: Vec<u8> = Vec::new();
        if ialf == 0 {
            line.push(b'(');
            if cc == b'(' || cc == b')' {
                line.push(b'\\');
            }
            line.push(cc);
            line.extend_from_slice(b") show");
        } else {
            line.extend_from_slice(format!("\\{:03o}) show", cc as u32 + 128).as_bytes());
        }
        c.io.write_line_bytes(self.nps, &line);
    }
}

/// `write(num,fmt)` into a `character*20` variable.
fn num20(s: &str) -> Vec<u8> {
    let mut v = s.as_bytes().to_vec();
    v.resize(20, b' ');
    v
}

/// `stripv` on a buffer in place (the Fortran does not blank the rest).
fn stripv_buf(b: &mut [u8]) -> usize {
    let mut j = 0;
    let mut k = 0;
    for i in 0..b.len() {
        let ic = b[i];
        if ic > 32 && ic < 127 {
            if j == 0 {
                j = i + 1;
            }
            k = i + 1;
        }
    }
    if j == 0 {
        return 0;
    }
    let length = k - j + 1;
    if j == 1 {
        return length;
    }
    let mut kk = j;
    for i in 1..=length {
        b[i - 1] = b[kk - 1];
        kk += 1;
    }
    length
}

/// The power-of-ten label `10#EH.8<n#HXEX<` (with `pre` before the 10).
fn pow_label(pre: &str, n: i32) -> (Vec<u8>, usize) {
    let (w, l) = if (n > -10 && n < 0) || n >= 10 {
        (2, 16)
    } else if n <= -10 {
        (3, 17)
    } else {
        (1, 15)
    };
    let s = format!("{}10#EH.8<{}#HXEX<", pre, ffmt::i(n, w));
    (num20(&s), l + pre.len())
}

const SUBS: [f64; 9] = [0.301, 0.477, 0.602, 0.699, 0.778, 0.845, 0.903, 0.954, 1.000];

impl Graph {
    /// Initialize a 2D plot: origin and axis lengths in the window, and
    /// the frame background. Returns (uo, vo, xg, yg).
    pub fn init2(&mut self, c: &mut Ctx, iright: i32, iwcol: i32) -> (f64, f64, f64, f64) {
        let zero = 0.0;
        let wframe = 0.005f64;
        let uo = 4.0 * self.ht;
        let vo = 4.0 * self.ht;
        let mut xg = self.www - uo - 2.0 * self.ht;
        if iright > 0 {
            xg -= 2.0 * self.ht;
        }
        let mut yg = self.wwh - self.tspace - vo - self.ht;
        if self.tspace == zero {
            yg -= self.ht;
        }
        self.wt = self.width;
        self.wg = self.wt / 2.0;
        self.wa = 2.0 * self.wt;
        self.tic = self.ht / 2.0;
        self.gap = 4.0 * self.ht / 10.0;
        self.lfont = self.ifont;
        self.hf = 3.0;
        self.hf /= 4.0;
        self.hl = self.ht;
        self.hn = 8.0 * self.hl / 10.0;
        self.ro = 1.0;
        self.rs = 1.0;
        self.ct = 0.0;
        self.st = 1.0;
        self.cp = 0.0;
        self.sp = -1.0;
        self.du = uo;
        self.dv = vo;
        self.ibg = 1 + iwcol;
        self.ifg = 1;
        let (ull, vll) = self.transw(uo, vo);
        let (uur, vur) = self.transw(uo + xg, vo + yg);
        let x = [ull, uur, uur, ull, ull];
        let y = [vll, vll, vur, vur, vll];
        self.poly2(c, &x, &y, 5, wframe, 1.0);
        (uo, vo, xg, yg)
    }

    /// A clipping path just outside the frame, and the curve colour.
    pub fn frame2(&mut self, c: &mut Ctx, xg: f64, yg: f64, grace: f64, iccol: i32) {
        self.ifg = 1 + iccol;
        let (xll, yll) = self.trans3(-grace, -grace, 0.0);
        let (xur, yur) = self.trans3(xg + grace, yg + grace, 0.0);
        let (ull, vll) = self.transw(xll, yll);
        let (uur, vur) = self.transw(xur, yur);
        self.gset(c, ull, vll, uur, vur);
    }

    /// End the 2D frame (clear the clipping path).
    pub fn endfr(&mut self, c: &mut Ctx) {
        self.gend(c);
    }

    /// Draw a 2D axis.
    pub fn axis2(
        &mut self,
        c: &mut Ctx,
        amin: f64,
        amax: f64,
        astp: f64,
        label: &[u8],
        nlabel: i32,
        itic: i32,
        nonum: i32,
        asize: f64,
        xo: f64,
        yo: f64,
        xx: f64,
        yx: f64,
        xy: f64,
        yy: f64,
        numr: i32,
    ) {
        self.axis3(c, amin, amax, astp, label, nlabel, itic, nonum, asize, xo, yo, 0.0, xx, yx, 0.0, xy, yy, 0.0, numr);
    }

    /// Draw an axis in 3D perspective (astp = 0: a log axis).
    pub fn axis3(
        &mut self,
        c: &mut Ctx,
        amin: f64,
        amax: f64,
        astp: f64,
        label: &[u8],
        nlabel: i32,
        itic: i32,
        nonum: i32,
        asize: f64,
        xo: f64,
        yo: f64,
        zo: f64,
        xx: f64,
        yx: f64,
        zx: f64,
        xy: f64,
        yy: f64,
        zy: f64,
        numr: i32,
    ) {
        let subs = &SUBS;
        let ds = 0.01f64;
        let sc1 = 0.099f64;
        let sc2 = 0.901f64;
        let zero = 0.0f64;
        let ten = 10.0f64;
        let (mut xc, mut yc, mut zc) = (0.0f64, 0.0f64, 0.0f64);
        let mut test;
        let mut sh;
        let mut ww;

        //--set color to black
        self.ifg = 1;

        //--draw the axis vector
        let xe = xo + asize * xx;
        let ye = yo + asize * yx;
        let ze = zo + asize * zx;
        let wa = self.wa;
        self.vect3(c, xo, yo, zo, xe, ye, ze, wa, 0);
        let mut shl = 0.0f64;
        let (hf, hn, gap, tic, wt, lfont) = (self.hf, self.hn, self.gap, self.tic, self.wt, self.lfont);

        if astp != zero {
            //--tic marks and numbers for a linear scale
            let mut n = nint((amax - amin) / astp);
            let step = asize / n as f64;
            n += 1;
            test = 1.0;
            test /= 1000.0;
            if (xx - 1.0).abs() < test {
                self.fvx = amin;
                self.dvx = (amax - amin) / asize;
                self.logx = 0;
                self.xmin = xo;
                self.xmax = xo + asize;
                self.xstp = step;
            } else if (yx - 1.0).abs() < test {
                self.fvy = amin;
                self.dvy = (amax - amin) / asize;
                self.logy = 0;
                self.ymin = yo;
                self.ymax = yo + asize;
                self.ystp = step;
            } else if (zx - 1.0).abs() < test {
                self.fvz = amin;
                self.dvz = (amax - amin) / asize;
                self.logz = 0;
                self.zmin = zo;
                self.zmax = zo + asize;
                self.zstp = step;
            }
            let mut x = xo;
            let mut y = yo;
            let mut z = zo;
            let mut v = amin;
            let mut nscale = 0i32;
            if astp.abs() < sc1 || astp.abs() > sc2 {
                nscale = nint(log10(astp.abs()));
                if nscale < 0 {
                    nscale -= 2;
                }
                nscale = 3 * (nscale / 3);
            }
            let scale = powi(ten, nscale);
            let mut iv = nint(astp / scale);
            let mut vv = astp / scale;
            test = 1.0;
            test /= 100.0;
            let mut ifracs = 0;
            if (vv - iv as f64).abs() > test {
                ifracs = 1;
            }
            for i in 1..=n {
                if itic < 0 {
                    self.vect3(c, x, y, z, x - tic * xy, y - tic * yy, z - tic * zy, wt, 0);
                } else if itic > 0 {
                    self.vect3(c, x, y, z, x + tic * xy, y + tic * yy, z + tic * zy, wt, 0);
                }
                if nlabel != 0 && (i != 1 || (nonum != 1 && nonum != 3)) {
                    iv = nint(v / scale);
                    vv = v / scale;
                    let mut num = if ifracs == 1 { num20(&ffmt::f(vv, 6, 1)) } else { num20(&ffmt::i(iv, 5)) };
                    let lnum = stripv_buf(&mut num);
                    ww = self.txtlen(&num, lnum, lfont, hn) / 2.0;
                    let mut wwt = ww;
                    if i == 1 && itic > 0 && nlabel < 0 {
                        wwt = ww / 2.0;
                    }
                    if i == 1 && itic < 0 && nlabel > 0 {
                        wwt = ww / 2.0;
                    }
                    if i == n && itic > 0 && nlabel < 0 {
                        wwt = 3.0 * ww / 2.0;
                    }
                    if i == n && itic < 0 && nlabel > 0 {
                        wwt = 3.0 * ww / 2.0;
                    }
                    if nlabel < 0 {
                        sh = gap + hf * hn;
                        if itic < 0 {
                            sh = sh + tic - gap / 2.0;
                        }
                        if numr == 0 {
                            xc = x - sh * xy - wwt * xx;
                            yc = y - sh * yy - wwt * yx;
                            zc = z - sh * zy - wwt * zx;
                            if sh + hf * hn > shl {
                                shl = sh + hf * hn;
                            }
                        } else {
                            xc = x - sh * xy - hf * hn * xx / 2.0;
                            yc = y - sh * yy - hf * hn * yx / 2.0;
                            zc = z - sh * zy - hf * hn * zx / 2.0;
                            test = sh + 2.0 * ww + hn / 2.0;
                            if test > shl {
                                shl = test;
                            }
                        }
                    } else {
                        sh = gap;
                        if itic > 0 {
                            sh = sh + tic - gap / 2.0;
                        }
                        if numr == 0 {
                            xc = x + sh * xy - wwt * xx;
                            yc = y + sh * yy - wwt * yx;
                            zc = z + sh * zy - wwt * zx;
                            test = sh + 2.0 * hf * hn;
                            if test > shl {
                                shl = test;
                            }
                        } else {
                            xc = x + (sh + 2.0 * ww) * xy - hf * hn * xx / 2.0;
                            yc = y + (sh + 2.0 * ww) * yy - hf * hn * yx / 2.0;
                            zc = z + (sh + 2.0 * ww) * zy - hf * hn * zx / 2.0;
                            test = sh + 2.0 * ww + hn / 2.0;
                            if test > shl {
                                shl = test;
                            }
                        }
                    }
                    if numr == 0 {
                        self.text3(c, &num, lnum, lfont, hn, xc, yc, zc, xx, yx, zx, xy, yy, zy);
                    } else {
                        self.text3(c, &num, lnum, lfont, hn, xc, yc, zc, -xy, -yy, -zy, xx, yx, zx);
                    }
                }
                x += step * xx;
                y += step * yx;
                z += step * zx;
                v += astp;
            }
            if nscale != 0 && nlabel != 0 && nonum != 2 && nonum != 3 {
                let (num, lnum) = pow_label("*", nscale);
                let www = self.txtlen(&num, lnum, lfont, hn);
                if nlabel < 0 {
                    if numr == 0 {
                        xc -= 6.0 * hn * xy / 5.0;
                        yc -= 6.0 * hn * yy / 5.0;
                        zc -= 6.0 * hn * zy / 5.0;
                    } else {
                        xc -= 6.0 * hn * xx / 5.0;
                        yc -= 6.0 * hn * yx / 5.0;
                        zc -= 6.0 * hn * zx / 5.0;
                    }
                } else if numr == 0 {
                    xc += 6.0 * hn * xy / 5.0;
                    yc += 6.0 * hn * yy / 5.0;
                    zc += 6.0 * hn * zy / 5.0;
                } else {
                    let dd = hf * hn / 2.0 + 6.0 * hn / 5.0;
                    xc = x + (www + gap) * xy - dd * xx - step * xx;
                    yc = y + (www + gap) * yy - dd * yx - step * yx;
                    zc = z + (www + gap) * zy - dd * zx - step * zx;
                }
                if numr == 0 {
                    self.text3(c, &num, lnum, lfont, hn, xc, yc, zc, xx, yx, zx, xy, yy, zy);
                } else {
                    self.text3(c, &num, lnum, lfont, hn, xc, yc, zc, -xy, -yy, -zy, xx, yx, zx);
                }
            }
        } else {
            //--tick marks and numbers for a log scale
            let mut origen = log10(amin);
            let mut i = int(origen);
            if origen < zero {
                i -= 1;
            }
            let mut v = origen - i as f64;
            if v < ds {
                v = 0.0;
            } else if v < subs[0] + ds {
                v = subs[0];
            } else if v < subs[3] + ds {
                v = subs[3];
            } else {
                i += 1;
                v = 0.0;
            }
            origen = i as f64 + v;
            let mut imin = i;
            if v > zero {
                imin = i + 1;
            }
            let (num, lnum) = pow_label("", imin);
            ww = self.txtlen(&num, lnum, lfont, hn);
            let mut www = ww;
            let mut aend = log10(amax);
            let mut j = int(aend);
            if aend < zero {
                j -= 1;
            }
            v = aend - j as f64;
            if v < ds {
                v = 0.0;
            } else if v < subs[0] + ds {
                v = subs[0];
            } else if v < subs[3] + ds {
                v = subs[3];
            } else {
                j += 1;
                v = 0.0;
            }
            aend = j as f64 + v;
            let mut imax = j;
            if v > 0.0 {
                imax -= 1;
            }
            let (num, lnum) = pow_label("", imax);
            ww = self.txtlen(&num, lnum, lfont, hn);
            if ww > www {
                www = ww;
            }
            let cycles = (aend - origen) / asize;
            test = 1.0;
            test /= 10.0;
            let room = if (xx * xy + yx * yy + zx * zy - 1.0).abs() < test { 6.0 * hn / 5.0 } else { 6.0 * www / 5.0 };
            let mut iskip = int(room * cycles.abs());
            iskip += 1;
            test = 1.0;
            test /= 1000.0;
            if (xx - 1.0).abs() < test {
                self.fvx = origen;
                self.dvx = cycles;
                self.logx = 1;
                self.xmin = xo;
                self.xmax = xo + asize;
            } else if (yx - 1.0).abs() < test {
                self.fvy = origen;
                self.dvy = cycles;
                self.logy = 1;
                self.ymin = yo;
                self.ymax = yo + asize;
            } else if (zx - 1.0).abs() < test {
                self.fvz = origen;
                self.dvz = cycles;
                self.logz = 1;
                self.zmin = zo;
                self.zmax = zo + asize;
            }
            let (xt, yt, zt) =
                if itic < 0 { (-tic * xy, -tic * yy, -tic * zy) } else { (tic * xy, tic * yy, tic * zy) };
            i = int(origen);
            test = 1.0;
            test /= 10.0;
            if origen - i as f64 > test {
                i += 1;
            }
            v = powi(ten, i);
            let mut x = xo + ((i as f64 - origen) / cycles) * xx;
            let mut y = yo + ((i as f64 - origen) / cycles) * yx;
            let mut z = zo + ((i as f64 - origen) / cycles) * zx;
            if itic != 0 {
                test = 1.0;
                if cycles <= test {
                    let mut k1 = 0usize;
                    test = 1.0;
                    test /= 10.0;
                    if (origen - i as f64 + 1.0 - subs[0]).abs() < test {
                        k1 = 1;
                    }
                    if (origen - i as f64 + 1.0 - subs[3]).abs() < test {
                        k1 = 4;
                    }
                    if k1 != 0 {
                        for k in k1..=8 {
                            sh = (subs[k - 1] - 1.0) / cycles;
                            let xs = x + sh * xx;
                            let ys = y + sh * yx;
                            let zs = z + sh * zx;
                            self.vect3(c, xs, ys, zs, xs + xt / 2.0, ys + yt / 2.0, zs + zt / 2.0, wt, 0);
                        }
                    }
                }
            }
            let mut idone = 0;
            while idone == 0 {
                if itic != 0 {
                    self.vect3(c, x, y, z, x + xt, y + yt, z + zt, wt, 0);
                    test = 1.0;
                    test /= 10.0;
                    if (aend - i as f64).abs() >= test {
                        test = 1.0;
                        if cycles <= test {
                            let mut k2 = 8usize;
                            test = 1.0;
                            test /= 10.0;
                            if (aend - i as f64 - subs[0]).abs() < test {
                                k2 = 1;
                            }
                            if (aend - i as f64 - subs[3]).abs() < test {
                                k2 = 4;
                            }
                            for k in 1..=k2 {
                                sh = subs[k - 1] / cycles;
                                let xs = x + sh * xx;
                                let ys = y + sh * yx;
                                let zs = z + sh * zx;
                                self.vect3(c, xs, ys, zs, xs + xt / 2.0, ys + yt / 2.0, zs + zt / 2.0, wt, 0);
                            }
                        }
                    }
                }
                if nlabel != 0 {
                    test = 1.0;
                    test /= 1000.0;
                    if ((i as f64 - origen).abs() >= test || (nonum != 1 && nonum != 3))
                        && (log10(v) < aend || (nonum != 2 && nonum != 3))
                    {
                        let iii = int(i as f64 - origen);
                        if iii % iskip == 0 {
                            let (num, lnum) = pow_label("", i);
                            ww = self.txtlen(&num, lnum, lfont, hn) / 2.0;
                            if i as f64 == origen {
                                if itic == 0 || (itic < 0 && nlabel > 0) || (itic > 0 && nlabel < 0) {
                                    ww /= 2.0;
                                }
                            }
                            if nlabel < 0 {
                                sh = gap + hf * hn;
                                if itic < 0 {
                                    sh = sh + tic - gap / 2.0;
                                }
                                if numr == 0 {
                                    xc = x - sh * xy - ww * xx;
                                    yc = y - sh * yy - ww * yx;
                                    zc = z - sh * zy - ww * zx;
                                    test = sh + hf * hn;
                                } else {
                                    xc = x - sh * xy - hf * hn * xx / 2.0;
                                    yc = y - sh * yy - hf * hn * yx / 2.0;
                                    zc = z - sh * zy - hf * hn * zx / 2.0;
                                    test = sh + www + hn / 2.0;
                                }
                            } else {
                                sh = gap;
                                if itic > 0 {
                                    sh = sh + tic - gap / 2.0;
                                }
                                if numr == 0 {
                                    xc = x + sh * xy - ww * xx;
                                    yc = y + sh * yy - ww * yx;
                                    zc = z + sh * zy - ww * zx;
                                    test = sh + 2.0 * hf * hn;
                                } else {
                                    xc = x + (sh + www) * xy - hf * hn * xx / 2.0;
                                    yc = y + (sh + www) * yy - hf * hn * yx / 2.0;
                                    zc = z + (sh + www) * zy - hf * hn * zx / 2.0;
                                    test = sh + www + hn / 2.0;
                                }
                            }
                            if test > shl {
                                shl = test;
                            }
                            if numr == 0 {
                                self.text3(c, &num, lnum, lfont, hn, xc, yc, zc, xx, yx, zx, xy, yy, zy);
                            } else {
                                self.text3(c, &num, lnum, lfont, hn, xc, yc, zc, -xy, -yy, -zy, xx, yx, zx);
                            }
                        }
                    }
                }
                if i >= j {
                    idone = 1;
                } else {
                    x += (1.0 / cycles) * xx;
                    y += (1.0 / cycles) * yx;
                    z += (1.0 / cycles) * zx;
                    i += 1;
                    v *= 10.0;
                }
            }
        }

        //--add the centered axis label
        if nlabel != 0 {
            let is_dot = !label.is_empty() && label[0] == b'.' && label[1..].iter().all(|b| *b == b' ');
            if !is_dot {
                let nl = nlabel.unsigned_abs() as usize;
                let hl = self.hl;
                ww = self.txtlen(label, nl, lfont, hl);
                ww = (asize - ww) / 2.0;
                let (xl, yl, zl);
                if nlabel < 0 {
                    sh = shl + hf * hl;
                    xl = xo - sh * xy + ww * xx;
                    yl = yo - sh * yy + ww * yx;
                    zl = zo - sh * zy + ww * zx;
                } else {
                    sh = shl;
                    xl = xo + sh * xy + ww * xx;
                    yl = yo + sh * yy + ww * yx;
                    zl = zo + sh * zy + ww * zx;
                }
                self.text3(c, label, nl, lfont, hl, xl, yl, zl, xx, yx, zx, xy, yy, zy);
            }
        }
    }

    pub fn xscale(&self, x: f64) -> f64 {
        let mut xn = x;
        if self.logx == 1 {
            xn = log10(xn);
        }
        (xn - self.fvx) / self.dvx
    }

    pub fn yscale(&self, y: f64) -> f64 {
        let mut yn = y;
        if self.logy == 1 {
            yn = log10(yn);
        }
        (yn - self.fvy) / self.dvy
    }

    pub fn zscale(&self, z: f64) -> f64 {
        let mut zn = z;
        if self.logz == 1 {
            zn = log10(zn);
        }
        (zn - self.fvz) / self.dvz
    }

    pub fn xinvrs(&self, x: f64) -> f64 {
        let xn = x * self.dvx + self.fvx;
        if self.logx == 1 {
            crate::fmath::pow(10.0, xn)
        } else {
            xn
        }
    }

    pub fn yinvrs(&self, y: f64) -> f64 {
        let yn = y * self.dvy + self.fvy;
        if self.logy == 1 {
            crate::fmath::pow(10.0, yn)
        } else {
            yn
        }
    }

    pub fn grid2(&mut self, c: &mut Ctx, nx: i32, ny: i32) {
        self.zmin = 0.0;
        self.zmax = 0.0;
        self.grid3(c, nx, ny, 0);
    }

    /// One direction of `grid3`: the lines along axis `a` (0 = x, 1 = y,
    /// 2 = z), with `p1`/`p2` the end points of the first line.
    fn grid_lines(&mut self, c: &mut Ctx, a: usize, na: i32, mut p1: [f64; 3], mut p2: [f64; 3]) {
        let subs = &SUBS;
        let (amin, amax, astp, loga, fva, dva) = match a {
            0 => (self.xmin, self.xmax, self.xstp, self.logx, self.fvx, self.dvx),
            1 => (self.ymin, self.ymax, self.ystp, self.logy, self.fvy, self.dvy),
            _ => (self.zmin, self.zmax, self.zstp, self.logz, self.fvz, self.dvz),
        };
        let mut a1 = amin;
        let mut at = 0.0f64;
        let mut k = 0usize;
        if loga == 1 {
            let v = fva;
            let i = nint(v);
            let mut test = 1.0f64;
            test /= 10.0;
            if (v - i as f64 - subs[0]).abs() < test {
                k = 1;
            }
            if (v - i as f64 - subs[3]).abs() < test {
                k = 4;
            }
            at = a1;
            if k > 0 {
                at = a1 - subs[k - 1] / dva;
            }
            k += 1;
        }
        loop {
            if loga == 0 {
                a1 += astp / na as f64;
            } else {
                a1 = at + subs[k - 1] / dva;
                k += 1;
                if k > 9 {
                    at = a1;
                    k = 1;
                }
            }
            let mut test = 1.0f64;
            test /= 100.0;
            if (amax - a1).abs() < test {
                break;
            }
            p1[a] = a1;
            p2[a] = a1;
            let wg = self.wg;
            self.vect3(c, p1[0], p1[1], p1[2], p2[0], p2[1], p2[2], wg, 0);
        }
    }

    /// Draw a grid in one plane (see the Fortran comments).
    pub fn grid3(&mut self, c: &mut Ctx, nx: i32, ny: i32, nz: i32) {
        let (x0, x1, y0, y1, z0, z1) = (self.xmin, self.xmax, self.ymin, self.ymax, self.zmin, self.zmax);
        if nx > 0 {
            let (ya, yb, za, zb) = if nz == 0 {
                (y0, y1, z0, z0)
            } else if nz == -1 {
                (y0, y1, z1, z1)
            } else if ny == 0 {
                (y0, y0, z0, z1)
            } else {
                (y1, y1, z0, z1)
            };
            self.grid_lines(c, 0, nx, [0.0, ya, za], [0.0, yb, zb]);
        }
        if ny > 0 {
            let (xa, xb, za, zb) = if nz == 0 {
                (x0, x1, z0, z0)
            } else if nz == -1 {
                (x0, x1, z1, z1)
            } else if nx == 0 {
                (x0, x0, z0, z1)
            } else {
                (x1, x1, z0, z1)
            };
            self.grid_lines(c, 1, ny, [xa, 0.0, za], [xb, 0.0, zb]);
        }
        if nz > 0 {
            let (ya, yb, xa, xb) = if nx == 0 {
                (y0, y1, x0, x0)
            } else if nx == -1 {
                (y0, y1, x1, x1)
            } else if ny == 0 {
                (y0, y0, x0, x1)
            } else {
                (y1, y1, x0, x1)
            };
            self.grid_lines(c, 2, nz, [xa, ya, 0.0], [xb, yb, 0.0]);
        }
    }

    /// Draw a 2D curve (x and y are 0-based slices of n points).
    pub fn curv2(
        &mut self,
        c: &mut Ctx,
        x: &[f64],
        y: &[f64],
        n: usize,
        idash: i32,
        width: f64,
        icon: i32,
        isym: i32,
        ssym: f64,
        ishade: i32,
    ) {
        let w = width;
        if icon >= 0 {
            let mut wu1 = 100.0f64;
            let mut wu2 = -100.0f64;
            let mut wv1 = 100.0f64;
            let mut wv2 = -100.0f64;
            for i in 0..n {
                let xn = self.xscale(x[i]);
                let yn = self.yscale(y[i]);
                let (wu, wv) = self.trans3(xn, yn, 0.0);
                if wu < wu1 {
                    wu1 = wu;
                }
                if wu > wu2 {
                    wu2 = wu;
                }
                if wv < wv1 {
                    wv1 = wv;
                }
                if wv > wv2 {
                    wv2 = wv;
                }
                let (u, v) = self.transw(wu, wv);
                if i == 0 {
                    self.moveh(c, u, v);
                } else {
                    self.drawh(c, u, v, w, idash);
                }
            }
            let foregr = 0.0;
            if ishade > 0 && ishade <= 10 {
                self.ifg = ishade + 10;
                self.fillh(c, foregr);
                self.ifg = 0;
            } else if ishade > 40 {
                self.ifg = ishade;
                self.fillh(c, foregr);
                self.ifg = 0;
            }
            if ishade > 10 {
                self.hatch(c, ishade, wu1, wv1, wu2, wv2);
            }
            if width == 0.0 {
                self.ncurve(c);
            }
        }
        if icon != 0 {
            for i in 1..=n {
                if (i as i32) % icon.abs() == 0 {
                    let xn = self.xscale(x[i - 1]);
                    let yn = self.yscale(y[i - 1]);
                    let (wu, wv) = self.trans3(xn, yn, 0.0);
                    let (u, v) = self.transw(wu, wv);
                    self.dsym(c, u, v, isym, ssym);
                }
            }
        }
    }

    /// Draw a circle.
    pub fn circle(&mut self, c: &mut Ctx, x: f64, y: f64, r: f64, _w: f64) {
        let (u1, v1, rr) = if self.land == 1 {
            (self.uwidth - 72.0 * y + self.ushift, 72.0 * x + self.vshift, 72.0 * r)
        } else {
            (72.0 * x + self.ushift, 72.0 * y + self.vshift, 72.0 * r)
        };
        self.w(c, "stroke");
        self.w(c, "newpath");
        let (u1, v1) = clamp(u1, v1);
        self.w(c, &format!(" {}{}{} 0 360 arc", ffmt::f(u1, 9, 2), ffmt::f(v1, 9, 2), ffmt::f(rr, 9, 2)));
    }

    fn sym_square(&mut self, c: &mut Ctx, x: f64, y: f64, sz: f64, w: f64, fill: f64) {
        let xx = [x - sz, x + sz, x + sz, x - sz, x - sz];
        let yy = [y + sz, y + sz, y - sz, y - sz, y + sz];
        self.poly2(c, &xx, &yy, 5, w, fill);
    }

    fn sym_octagon(&mut self, c: &mut Ctx, x: f64, y: f64, sz: f64, w: f64) {
        let c8 = 0.414f64;
        let xx = [x - c8 * sz, x + c8 * sz, x + sz, x + sz, x + c8 * sz, x - c8 * sz, x - sz, x - sz, x - c8 * sz];
        let yy = [y + sz, y + sz, y + c8 * sz, y - c8 * sz, y - sz, y - sz, y - c8 * sz, y + c8 * sz, y + sz];
        self.poly2(c, &xx, &yy, 9, w, 1.0);
    }

    fn sym_triangle(&mut self, c: &mut Ctx, x: f64, y: f64, sz: f64, w: f64, fill: f64, inv: bool) {
        let (t1, t2, t3) = (1.75f64, 1.52f64, 0.88f64);
        let y1 = if inv { y + t3 * sz } else { y - t3 * sz };
        let y2 = if inv { y - t1 * sz } else { y + t1 * sz };
        let xx = [x - t2 * sz, x, x + t2 * sz, x - t2 * sz];
        let yy = [y1, y2, y1, y1];
        self.poly2(c, &xx, &yy, 4, w, fill);
    }

    fn sym_diamond(&mut self, c: &mut Ctx, x: f64, y: f64, sz: f64, w: f64, fill: f64) {
        let cd = 1.4f64;
        let xx = [x - cd * sz, x, x + cd * sz, x, x - cd * sz];
        let yy = [y, y + cd * sz, y, y - cd * sz, y];
        self.poly2(c, &xx, &yy, 5, w, fill);
    }

    fn line(&mut self, c: &mut Ctx, x1: f64, y1: f64, x2: f64, y2: f64, w: f64) {
        self.moveh(c, x1, y1);
        self.drawh(c, x2, y2, w, 0);
    }

    /// Draw a plotting symbol.
    pub fn dsym(&mut self, c: &mut Ctx, x: f64, y: f64, isym: i32, size: f64) {
        let w = 0.01f64;
        let rr = 1.128f64;
        let cd = 1.4f64;
        let cx = 0.82f64;
        let sz = 6.0 * size / 10.0;
        let foregr = 0.0;
        let backgr = 1.0;
        match isym {
            0 | 17 => self.sym_square(c, x, y, sz, w, backgr),
            1 => self.sym_octagon(c, x, y, sz, w),
            2 => self.sym_triangle(c, x, y, sz, w, backgr, false),
            3 => {
                self.line(c, x, y + sz, x, y - sz, w);
                self.line(c, x - sz, y, x + sz, y, w);
            }
            4 => {
                self.line(c, x - sz, y + sz, x + sz, y - sz, w);
                self.line(c, x - sz, y - sz, x + sz, y + sz, w);
            }
            5 => self.sym_diamond(c, x, y, sz, w, backgr),
            6 => self.sym_triangle(c, x, y, sz, w, backgr, true),
            7 => {
                self.sym_square(c, x, y, sz, w, backgr);
                self.line(c, x - sz, y + sz, x + sz, y - sz, w);
                self.line(c, x - sz, y - sz, x + sz, y + sz, w);
            }
            8 => {
                self.line(c, x - sz, y + sz, x + sz, y - sz, w);
                self.line(c, x - sz, y - sz, x + sz, y + sz, w);
                self.line(c, x - sz, y, x + sz, y, w);
                self.line(c, x, y + sz, x, y - sz, w);
            }
            9 => {
                self.sym_diamond(c, x, y, sz, w, backgr);
                self.line(c, x, y + cd * sz, x, y - cd * sz, w);
                self.line(c, x - cd * sz, y, x + cd * sz, y, w);
            }
            10 => {
                self.sym_octagon(c, x, y, sz, w);
                self.line(c, x, y + sz, x, y - sz, w);
                self.line(c, x - sz, y, x + sz, y, w);
            }
            11 => {
                self.sym_triangle(c, x, y, sz, w, backgr, false);
                self.sym_triangle(c, x, y, sz, w, backgr, true);
            }
            12 => {
                self.sym_square(c, x, y, sz, w, backgr);
                self.line(c, x, y + sz, x, y - sz, w);
                self.line(c, x - sz, y, x + sz, y, w);
            }
            13 => {
                self.sym_octagon(c, x, y, sz, w);
                self.line(c, x - sz, y + sz, x + sz, y - sz, w);
                self.line(c, x - sz, y - sz, x + sz, y + sz, w);
            }
            14 => {
                self.sym_square(c, x, y, sz, w, backgr);
                self.moveh(c, x - sz, y - sz);
                self.drawh(c, x, y + sz, w, 0);
                self.drawh(c, x + sz, y - sz, w, 0);
            }
            15 => {
                self.circle(c, x, y, rr * sz, w);
                self.fillh(c, foregr);
            }
            18 => self.sym_square(c, x, y, sz, w, foregr),
            19 => self.sym_diamond(c, x, y, sz, w, foregr),
            20 => self.sym_triangle(c, x, y, sz, w, foregr, false),
            21 => self.sym_triangle(c, x, y, sz, w, foregr, true),
            22 => {
                self.circle(c, x, y, rr * sz, w);
                self.fillh(c, backgr);
                self.line(c, x, y + rr * sz, x, y - rr * sz, w);
                self.line(c, x - rr * sz, y, x + rr * sz, y, w);
            }
            23 => {
                self.circle(c, x, y, rr * sz, w);
                self.fillh(c, backgr);
                self.line(c, x - cx * sz, y + cx * sz, x + cx * sz, y - cx * sz, w);
                self.line(c, x - cx * sz, y - cx * sz, x + cx * sz, y + cx * sz, w);
            }
            24 => {
                self.sym_diamond(c, x, y, sz, w, backgr);
                self.line(c, x - cd * sz / 2.0, y + cd * sz / 2.0, x + cd * sz / 2.0, y - cd * sz / 2.0, w);
                self.line(c, x - cd * sz / 2.0, y - cd * sz / 2.0, x + cd * sz / 2.0, y + cd * sz / 2.0, w);
            }
            _ => {
                // 16 (circle) and the default
                self.circle(c, x, y, rr * sz, w);
                self.fillh(c, backgr);
            }
        }
    }
}

impl Graph {
    /// Initialize a 3D perspective plot (box `bx,by,bz`, view point
    /// `vx,vy,vz`).
    pub fn init3(&mut self, bx: f64, by: f64, bz: f64, vx: f64, vy: f64, vz: f64, iwcol: i32) {
        let zero = 0.0f64;
        self.ibg = 1 + iwcol;
        self.ifg = 1;
        self.wt = self.width;
        self.wg = self.wt / 2.0;
        self.wa = self.wt;
        let ht = self.ht;
        self.tic = ht / 2.0;
        self.gap = 4.0 * ht / 10.0;
        self.lfont = self.ifont;
        self.hf = 3.0;
        self.hf /= 4.0;
        self.hl = ht;
        self.hn = ht;
        self.ro = sqrt(vx * vx + vy * vy + vz * vz);
        self.rp = sqrt(vx * vx + vy * vy);
        self.ct = self.rp / self.ro;
        self.st = vz / self.ro;
        self.cp = vx / self.rp;
        self.sp = vy / self.rp;
        self.rs = self.ro / sqrt(bx * bx + by * by + bz * bz);
        self.du = 0.0;
        self.dv = 0.0;
        let mut umin = 1000.0f64;
        let mut umax = -1000.0f64;
        let mut vmin = 1000.0f64;
        let mut vmax = -1000.0f64;
        // u and v keep their last values when bx is zero
        let (mut u, mut v) = (0.0f64, 0.0f64);
        let mut upd = |u: f64, v: f64| {
            if u < umin {
                umin = u;
            }
            if u > umax {
                umax = u;
            }
            if v < vmin {
                vmin = v;
            }
            if v > vmax {
                vmax = v;
            }
        };
        let mut yy = -5.0 * ht;
        if bx > zero {
            (u, v) = self.trans3(zero, yy, zero);
        }
        if bx < zero {
            (u, v) = self.trans3(bx, yy, zero);
        }
        upd(u, v);
        if bx > zero {
            (u, v) = self.trans3(zero, by, bz + ht);
        }
        if bx < zero {
            (u, v) = self.trans3(bx, by, bz + ht);
        }
        upd(u, v);
        let xx = bx + 2.0 * ht;
        yy = -7.0 * ht / 2.0;
        if bx > zero {
            (u, v) = self.trans3(xx, yy, zero);
        }
        if bx < zero {
            (u, v) = self.trans3(zero, yy, zero);
        }
        upd(u, v);
        let dx = 3.0 * ht;
        let dy = 2.0 * ht;
        if bx > zero {
            (u, v) = self.trans3(bx + dx, by + dy, zero);
        }
        if bx < zero {
            (u, v) = self.trans3(dx, by + dy, zero);
        }
        upd(u, v);
        let su = self.www / (umax - umin);
        let sv = self.wwh / (vmax - vmin);
        let mut s = su;
        if sv < su {
            s = sv;
        }
        self.rs *= s;
        self.du = (self.www - s * (umax - umin)) / 2.0 - s * umin;
        self.dv = (self.wwh - s * (vmax - vmin)) / 2.0 - s * vmin;
    }

    /// Draw a filled 3D curve (x, y, z are 0-based with room for n+1).
    pub fn curv3(&mut self, c: &mut Ctx, x: &mut [f64], y: &mut [f64], z: &mut [f64], n: usize, w: f64) {
        x[n] = x[0];
        y[n] = y[0];
        z[n] = z[0];
        let max = n + 1;
        for i in 0..max {
            let xn = self.xscale(x[i]);
            let yn = self.yscale(y[i]);
            let zn = self.zscale(z[i]);
            let (wu, wv) = self.trans3(xn, yn, zn);
            let (u, v) = self.transw(wu, wv);
            if i == 0 {
                self.moveh(c, u, v);
            } else {
                self.drawh(c, u, v, w, 0);
            }
        }
        let backgr = 1.0;
        self.fillh(c, backgr);
    }
}

/// The font names.
const FONT: [&str; 3] = ["Times-Roman              ", "Helvetica                ", "Symbol                   "];

// Generated from graph.f90 (NJOY2016): font width and colour tables.

/// `cw(i,t)`: widths, index [t-1][i-1].
pub const CW: [[f64; 128]; 3] = [
    [
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.25, 0.333, 0.408, 0.5, 0.5, 0.833, 0.778, 0.25, 0.333,
        0.333, 0.5, 0.564, 0.25, 0.333, 0.25, 0.278, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.278, 0.278,
        0.564, 0.564, 0.564, 0.444, 0.921, 0.722, 0.667, 0.667, 0.722, 0.611, 0.556, 0.722, 0.722, 0.333, 0.389, 0.722,
        0.611, 0.889, 0.722, 0.722, 0.556, 0.722, 0.667, 0.556, 0.611, 0.722, 0.722, 0.944, 0.722, 0.722, 0.611, 0.333,
        0.278, 0.333, 0.469, 0.5, 0.333, 0.444, 0.5, 0.444, 0.5, 0.444, 0.333, 0.5, 0.5, 0.278, 0.278, 0.5, 0.278,
        0.778, 0.5, 0.5, 0.5, 0.5, 0.333, 0.389, 0.278, 0.5, 0.5, 0.722, 0.5, 0.5, 0.444, 0.48, 0.2, 0.48, 0.0, 0.0,
    ],
    [
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.278, 0.278, 0.355, 0.556, 0.556, 0.889, 0.667, 0.25, 0.333,
        0.333, 0.389, 0.584, 0.278, 0.333, 0.278, 0.278, 0.556, 0.556, 0.556, 0.556, 0.556, 0.556, 0.556, 0.556, 0.556,
        0.556, 0.278, 0.278, 0.584, 0.584, 0.584, 0.556, 1.015, 0.667, 0.667, 0.722, 0.722, 0.667, 0.611, 0.778, 0.722,
        0.278, 0.5, 0.667, 0.556, 0.833, 0.722, 0.778, 0.667, 0.778, 0.722, 0.667, 0.611, 0.722, 0.667, 0.944, 0.667,
        0.667, 0.611, 0.278, 0.278, 0.278, 0.469, 0.556, 0.222, 0.556, 0.556, 0.5, 0.556, 0.556, 0.278, 0.556, 0.556,
        0.222, 0.222, 0.5, 0.222, 0.833, 0.556, 0.556, 0.556, 0.556, 0.333, 0.5, 0.278, 0.556, 0.5, 0.722, 0.5, 0.5,
        0.5, 0.334, 0.26, 0.334, 0.0, 0.0,
    ],
    [
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.25, 0.333, 0.713, 0.5, 0.549, 0.833, 0.778, 0.25, 0.333,
        0.333, 0.5, 0.549, 0.25, 0.549, 0.25, 0.278, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.278, 0.278,
        0.549, 0.549, 0.549, 0.444, 0.549, 0.696, 0.66, 0.71, 0.612, 0.652, 0.763, 0.603, 0.765, 0.351, 0.631, 0.724,
        0.686, 0.918, 0.739, 0.75, 0.768, 0.741, 0.58, 0.592, 0.632, 0.69, 0.439, 0.768, 0.645, 0.795, 0.65, 0.333,
        0.863, 0.333, 0.658, 0.5, 0.5, 0.631, 0.549, 0.549, 0.494, 0.439, 0.521, 0.411, 0.603, 0.329, 0.603, 0.549,
        0.549, 0.576, 0.521, 0.549, 0.549, 0.521, 0.549, 0.603, 0.439, 0.576, 0.713, 0.686, 0.493, 0.686, 0.494, 0.48,
        0.2, 0.48, 0.0, 0.0,
    ],
];
pub const IBRGB: [[i32; 3]; 8] = [
    [255, 255, 255],
    [255, 222, 173],
    [255, 235, 205],
    [250, 235, 215],
    [255, 255, 198],
    [255, 197, 220],
    [205, 250, 205],
    [172, 233, 250],
];
pub const IFRGB: [[i32; 3]; 9] = [
    [0, 0, 0],
    [225, 0, 0],
    [0, 200, 0],
    [0, 0, 225],
    [225, 0, 225],
    [0, 225, 225],
    [170, 102, 35],
    [160, 32, 240],
    [225, 80, 20],
];
pub const ISRGB: [[i32; 3]; 40] = [
    [205, 255, 205],
    [175, 235, 175],
    [135, 225, 135],
    [110, 210, 110],
    [90, 180, 90],
    [80, 160, 80],
    [70, 140, 70],
    [64, 125, 64],
    [55, 107, 55],
    [45, 90, 45],
    [255, 206, 206],
    [235, 195, 195],
    [230, 118, 118],
    [215, 90, 90],
    [206, 60, 60],
    [200, 40, 30],
    [188, 39, 20],
    [175, 32, 32],
    [160, 0, 0],
    [135, 0, 0],
    [255, 218, 177],
    [243, 195, 142],
    [237, 179, 108],
    [225, 159, 75],
    [215, 140, 76],
    [200, 131, 62],
    [175, 117, 52],
    [160, 90, 33],
    [140, 72, 29],
    [121, 62, 25],
    [192, 237, 253],
    [135, 164, 229],
    [120, 120, 220],
    [100, 100, 210],
    [70, 70, 200],
    [40, 40, 195],
    [21, 21, 182],
    [20, 20, 170],
    [16, 16, 140],
    [0, 0, 125],
];

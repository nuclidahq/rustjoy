//! The `graph` module of NJOY2016 (`graph.f90`): PostScript plotting for
//! VIEWR.
//!
//! The module variables (which keep their values from one VIEWR run to the
//! next, as in the Fortran) are the fields of `Graph`.
//!
//! The port is done in steps (see `docs/VIEWR_PLAN.md`). Step 1 has the
//! page start and end only.

#![allow(clippy::too_many_arguments)]

use crate::endf::Ctx;
use crate::ffmt;
use crate::fmath::int;

/// Module variables of `graph`.
#[derive(Default)]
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
}

impl Graph {
    pub fn new() -> Self {
        Graph::default()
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
        let s = format!(
            "%%BoundingBox: {}{}{}{}",
            ffmt::i(i1, 5),
            ffmt::i(i2, 5),
            ffmt::i(i3, 5),
            ffmt::i(i4, 5)
        );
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

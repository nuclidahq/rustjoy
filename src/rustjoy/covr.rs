//! COVR: plots of covariance data from ERRORR, or a condensed covariance
//! library in the boxer format, ported from NJOY2016 `covr.f90` (module
//! covm).
//!
//! The routines keep the Fortran structure and 1-based indices. The module
//! variables of `covm` (which keep their values from one COVR run to the
//! next, as in the Fortran) are the fields of `Covr`. The local `tlev` of
//! the `covr` routine has an initial value in its declaration, so gfortran
//! keeps it from one call to the next: it is a field too.
//!
//! The port is done in steps (see `docs/COVR_PLAN.md`).

#![allow(clippy::too_many_lines)]
#![allow(clippy::too_many_arguments)]
#![allow(clippy::collapsible_if)]
#![allow(clippy::collapsible_else_if)]
#![allow(clippy::assign_op_pattern)]

use crate::endf::{rd_i, Ctx};
use crate::farr::{IV, RV};
use crate::ffmt;
use crate::fio::{geti, getr, Kind, RecW, Val};
use crate::fmath::{int, ipow, log10, nint, powi, sqrt};
use crate::util::sigfig;

const NCASEMX: i32 = 100;
const NLEVMX: usize = 9;
/// Extra words past the Fortran array sizes (a Fortran read can write past
/// the end of a small buffer).
const SLACK: usize = 4096;

fn getc(v: &Option<Val>, d: &str) -> String {
    match v {
        Some(Val::Char(s)) => s.clone(),
        _ => d.to_string(),
    }
}

/// Module variables of `covm`.
pub struct Covr {
    // user's input
    nin: i32,
    nout: i32,
    nplot: i32,
    icolor: i32,
    epmin: f64,
    irelco: i32,
    ncase: i32,
    noleg: i32,
    nstart: i32,
    ndiv: i32,
    matype: i32,
    hlibid: String,
    hdescr: String,
    mat: i32,
    mt: i32,
    mat1: i32,
    mt1: i32,
    mfflg: i32,
    mf3: i32,
    mf5: i32,
    mf35: i32,

    // other common variables
    nscr: i32,
    nscr1: i32,
    nscr2: i32,
    nrow: i32,
    ncol: i32,
    itype: i32,
    nvf: i32,
    ncf: i32,
    ixmin: i32,
    ixmax: i32,
    izero: i32,
    ismall: i32,
    ishade: i32,
    nlev: i32,
    nexp: i32,
    iza: i32,
    iza1: i32,
    izap: i32,
    nwscr: i32,
    max: i32,
    nwcf: i32,
    nwig: i32,
    scr: RV,
    xlev: RV,
    cf: RV,
    x: RV,
    y: RV,
    xx: RV,
    xy: RV,
    rsdx: RV,
    rsdy: RV,
    imtx: IV,
    imtx1: IV,
    imatx1: IV,

    /// The local `tlev` of `covr` (saved: it has an initial value).
    tlev: [f64; NLEVMX + 1],
    /// The local `nfig` of `covr` (the figure number).
    nfig: i32,
    /// The incident energy of an MF35 section (`einc`).
    einc: f64,
    /// The saved locals `ixpo` and `igprnt` of `covard` (`igprnt` has an
    /// initial value, so it is kept from one COVR run to the next).
    cv_ixpo: i32,
    cv_igprnt: i32,
}

impl Default for Covr {
    fn default() -> Self {
        Covr {
            nin: 0,
            nout: 0,
            nplot: 0,
            icolor: 0,
            epmin: 0.0,
            irelco: 0,
            ncase: 0,
            noleg: 0,
            nstart: 0,
            ndiv: 0,
            matype: 0,
            hlibid: "\0".repeat(12), // the Fortran static starts as NUL bytes
            hdescr: " ".repeat(21),
            mat: 0,
            mt: 0,
            mat1: 0,
            mt1: 0,
            mfflg: 0,
            mf3: 0,
            mf5: 0,
            mf35: 0,
            nscr: 0,
            nscr1: 0,
            nscr2: 0,
            nrow: 0,
            ncol: 0,
            itype: 0,
            nvf: 0,
            ncf: 0,
            ixmin: 0,
            ixmax: 0,
            izero: 0,
            ismall: 0,
            ishade: 0,
            nlev: 0,
            nexp: 0,
            iza: 0,
            iza1: 0,
            izap: 0,
            nwscr: 0,
            max: 0,
            nwcf: 0,
            nwig: 0,
            scr: RV::new(0),
            xlev: RV::new(0),
            cf: RV::new(0),
            x: RV::new(0),
            y: RV::new(0),
            xx: RV::new(0),
            xy: RV::new(0),
            rsdx: RV::new(0),
            rsdy: RV::new(0),
            imtx: IV::new(0),
            imtx1: IV::new(0),
            imatx1: IV::new(0),
            tlev: [0.0, 0.001, 0.1, 0.2, 0.3, 0.6, 1.0, 0.0, 0.0, 0.0],
            nfig: 0,
            einc: 0.0,
            cv_ixpo: 0,
            cv_igprnt: 0,
        }
    }
}

impl Covr {
    pub fn new() -> Self {
        Self::default()
    }

    /// Write one line to the plot unit (unit 0 is the listing, as in the
    /// other plot modules).
    fn pl(&self, c: &mut Ctx, s: &str) {
        if self.nplot == 0 {
            c.io.so(s);
        } else {
            c.io.write_line(self.nplot, s);
        }
    }

    /// `pl` of `format_args!`.
    fn plf(&self, c: &mut Ctx, args: std::fmt::Arguments) {
        if self.nplot == 0 {
            c.io.so_args(args);
        } else {
            c.io.write_line_args(self.nplot, args);
        }
    }

    /// Plot covariance data from errorr or make a condensed library.
    pub fn covr(&mut self, c: &mut Ctx) {
        let rdn = 0.999998f64;
        let hreas = ["null ", "small", "empty"];
        let ntics3 = 600i32;
        let (mut nb, mut nw) = (0i32, 0i32);

        //--initialize
        let sec = c.timer();
        c.io.so(&format!("\n covr...process covariance data{}{}s", " ".repeat(38), ffmt::f(sec, 8, 1)));
        c.io.se(&format!("\n covr...{}{}s", " ".repeat(61), ffmt::f(sec, 8, 1)));
        let nfigmx = NCASEMX;
        self.max = 1 + nfigmx * (nfigmx + 1) / 2;
        self.mf3 = 3;
        self.mf5 = 5;
        let ncamx = NCASEMX;
        let mut iomit = 0;

        //--read and write out user input
        self.nout = 0;
        self.nplot = 0;
        let v = c.io.input.read(&[Kind::Int; 3]);
        self.nin = geti(&v[0], self.nin);
        self.nout = geti(&v[1], self.nout);
        self.nplot = geti(&v[2], self.nplot);
        c.openz(self.nin, 0);
        c.openz(self.nout, 1);
        let mut hinpid = String::from("      ");
        if self.nout <= 0 {
            self.nscr1 = 11;
            self.nscr2 = 0;
            c.openz(self.nscr1, 1);
            c.repoz(-self.nscr1);
            c.io.write_line(self.nscr1, "");
            c.io.write_line(self.nscr1, " the following plots were omitted or were plotted but empty");
            c.io.write_line(self.nscr1, "    mat     mt   mat1    mt1   reason");
            c.io.write_line(self.nscr1, "   ----    ---   ----    ---   ------");
            // input for plot option
            self.icolor = 0;
            let v = c.io.input.read(&[Kind::Int]);
            self.icolor = geti(&v[0], self.icolor);
            self.nlev = 6;
            if self.icolor == 2 {
                // read(nsysi,*) nlev,(tlev(i),i=1,nlev): the count of the
                // list is the value of nlev just read
                let nlev0 = self.nlev;
                let v = c.io.input.read_dyn(|o| {
                    if o.is_empty() {
                        Some(Kind::Int)
                    } else if (o.len() as i32) <= geti(&o[0], nlev0) {
                        Some(Kind::Real)
                    } else {
                        None
                    }
                });
                self.nlev = geti(&v[0], self.nlev);
                for (i, x) in v.iter().enumerate().skip(1) {
                    // a value past tlev(nlevmx) goes past the array in the
                    // Fortran; the error below stops the run
                    if i <= NLEVMX {
                        self.tlev[i] = getr(x, self.tlev[i]);
                    }
                }
                if self.nlev > NLEVMX as i32 {
                    let strng = format!(" nlev>{} not allowed", ffmt::i(NLEVMX as i32, 2));
                    c.error("covr", &strng, " ");
                }
                for i in 2..=self.nlev.max(0) as usize {
                    if self.tlev[i] <= self.tlev[i - 1] {
                        c.error("covr", "tlev array must sequentially increase", " ");
                    }
                }
                let nl = self.nlev.max(0) as usize;
                if self.tlev[nl] != 1.0 {
                    let strng = format!(
                        "reset tlev({}) from {} to 1.0",
                        ffmt::i(self.nlev, 2),
                        ffmt::e1p(self.tlev[nl], 11, 4)
                    );
                    c.mess("covr", &strng, " ");
                    self.tlev[nl] = 1.0;
                }
            }
            self.epmin = 0.0;
            let v = c.io.input.read(&[Kind::Real]);
            self.epmin = getr(&v[0], self.epmin);
            self.epmin = self.epmin * rdn;
            self.irelco = 1;
            self.ncase = 1;
            self.noleg = 0;
            self.nstart = 1;
            self.ndiv = 1;
            let v = c.io.input.read(&[Kind::Int; 5]);
            self.irelco = geti(&v[0], self.irelco);
            self.ncase = geti(&v[1], self.ncase);
            self.noleg = geti(&v[2], self.noleg);
            self.nstart = geti(&v[3], self.nstart);
            self.ndiv = geti(&v[4], self.ndiv);
            if self.ndiv == 0 {
                self.ndiv = 1;
            }
            if self.ncase > ncamx {
                c.error("covr", "requested too many cases.", " ");
            }
        } else {
            // input for library option
            self.nscr1 = 11;
            self.nscr2 = 12;
            c.openz(-self.nscr1, 1);
            c.openz(-self.nscr2, 1);
            c.repoz(-self.nscr1);
            c.repoz(-self.nscr2);
            // do not translate abs. covariances to rel. in library option,
            // thus allowing stand. devs. and covariances to track the
            // errorr output.
            self.irelco = 1;
            self.matype = 3;
            self.ncase = 1;
            let v = c.io.input.read(&[Kind::Int; 2]);
            self.matype = geti(&v[0], self.matype);
            self.ncase = geti(&v[1], self.ncase);
            if self.matype != 4 {
                self.matype = 3;
            }
            if self.ncase <= 0 {
                self.ncase = 1;
            }
            if self.ncase > ncamx {
                c.error("covr", "requested too many cases.", " ");
            }
            let v = c.io.input.read(&[Kind::Char(6)]);
            hinpid = getc(&v[0], &hinpid);
            self.hdescr = " ".repeat(21);
            let v = c.io.input.read(&[Kind::Char(21)]);
            self.hdescr = getc(&v[0], &self.hdescr);
        }
        let mut imat = [0i32; NCASEMX as usize + 1];
        let mut imt = [0i32; NCASEMX as usize + 1];
        let mut imat1 = [0i32; NCASEMX as usize + 1];
        let mut imt1 = [0i32; NCASEMX as usize + 1];
        for i in 1..=self.ncase.max(0) as usize {
            imt[i] = 0;
            imat1[i] = 0;
            imt1[i] = 0;
            let v = c.io.input.read(&[Kind::Int; 4]);
            imat[i] = geti(&v[0], imat[i]);
            imt[i] = geti(&v[1], imt[i]);
            imat1[i] = geti(&v[2], imat1[i]);
            imt1[i] = geti(&v[3], imt1[i]);
        }
        if self.nout == 0 {
            let i10 = |v: i32| ffmt::i(v, 10);
            c.io.so(&format!(
                "\n unit for input covariance tape ....... {}\n unit for output covariance tape ...... {}\n unit for plot output ................. {}\n icolor ............................... {}\n rel. cov. option (0=abs/1=rel) ....... {}\n ncase ................................ {}\n legend option (-1=first/0=all/1=none)  {}\n starting fig. no. (0=omit fig. nos.) . {}\n no. subdivisions of each shade ....... {}\n minimum energy to be plotted ......... {}",
                i10(self.nin),
                i10(self.nout),
                i10(self.nplot),
                i10(self.icolor),
                i10(self.irelco),
                i10(self.ncase),
                i10(self.noleg),
                i10(self.nstart),
                i10(self.ndiv),
                ffmt::e1p(self.epmin, 10, 3)
            ));
        }
        if self.nout > 0 {
            let i10 = |v: i32| ffmt::i(v, 10);
            c.io.so(&format!(
                "\n unit for input covariance tape ....... {}\n unit for output covariance tape ...... {}\n output matrix option (3=cov./4=corr.)  {}\n no. cases to run ..................... {}\n library identification ............... \n      {}\n library description .................. \n      {}",
                i10(self.nin),
                i10(self.nout),
                i10(self.matype),
                i10(self.ncase),
                ffmt::a(&hinpid, 6),
                ffmt::a(&self.hdescr, 21)
            ));
        }
        let mut s = String::from("\n            mat      mt      mat1      mt1\n           ----     ---      ----      ---");
        for i in 1..=self.ncase.max(0) as usize {
            s.push_str(&format!(
                "\n           {}     {}      {}      {}",
                ffmt::i(imat[i], 4),
                ffmt::i(imt[i], 3),
                ffmt::i(imat1[i], 4),
                ffmt::i(imt1[i], 3)
            ));
        }
        c.io.so(&s);

        //--initialize parameters for plots
        if self.nout <= 0 {
            self.nfig = self.nstart - 1;
            // set up shade levels
            let nwlev = self.nlev * self.ndiv;
            self.xlev = RV::new(nwlev.max(0) as usize);
            let mut ilev = 0i32;
            let mut tlow = 0.0f64;
            for i in 1..=self.nlev as usize {
                let tx = (self.tlev[i] - tlow) / self.ndiv as f64;
                for j in 1..=self.ndiv {
                    ilev += 1;
                    self.xlev[ilev] = tlow + tx * j as f64;
                }
                tlow = self.tlev[i];
            }
            let mut da = 1.0f64;
            da = da / 1000.0;
            self.xlev[ilev] = self.xlev[ilev] + da;
            self.nlev = ilev;
        }
        c.repoz(self.nin);
        self.nscr = 10;
        c.nsc = 0;
        if self.nin < 0 {
            self.nscr = -self.nscr;
        }
        c.openz(self.nscr, 1);
        self.nwscr = c.npage * 2 + 50;

        //--read the first two records to verify that this is a legal tape
        //--set the mf35 flag and determine the number of groups for scr
        self.scr = RV::new(17 + SLACK);
        c.tpidio(self.nin, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
        c.contio(self.nin, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
        if c.mfh != 1 || c.mth != 451 {
            c.error("covr", "illegal input tape", " ");
        }
        self.mfflg = nint(self.scr[5]);
        if self.mfflg == -11 || self.mfflg == -14 {
            self.mf35 = self.mf3;
        } else if self.mfflg == -12 {
            self.mf35 = self.mf5;
        } else {
            c.error("covr", "illegal errorr output tape for covr", " ");
        }
        c.contio(self.nin, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
        self.nwscr = c.l1h + 7;
        if self.nwscr < 17 {
            self.nwscr = 17;
        }
        self.scr = RV::new(self.nwscr as usize + SLACK);
        c.repoz(self.nin);
        c.openz(self.nplot, 1);
        if self.nplot != 0 {
            let s = format!("1 2 .22{}/", ffmt::i(self.icolor, 3));
            c.io.write_line(self.nplot, &s);
        }

        //--loop over cases
        let mut stop_plots = false;
        'cases: for n in 1..=self.ncase.max(0) as usize {
            self.mat = imat[n];

            // copy this mat from nin to nscr
            c.repoz(self.nin);
            c.repoz(self.nscr);
            c.tpidio(self.nin, 0, self.nscr, &mut self.scr.all(), &mut nb, &mut nw);
            finds(c, self.mat, 0, 0, self.nin);
            c.contio(self.nin, 0, self.nscr, &mut self.scr.all(), &mut nb, &mut nw);
            c.iverf = c.l1h;
            self.iza = nint(self.scr[1]);
            self.iza1 = self.iza;
            c.tomend(self.nin, 0, self.nscr, &mut self.scr.all());
            let max = self.max as usize;
            self.imtx = IV::new(max);
            self.imtx1 = IV::new(max);
            self.imatx1 = IV::new(max);
            self.nexp = 1;
            self.imtx[1] = imt[n];
            self.imatx1[1] = imat1[n];
            self.imtx1[1] = imt1[n];
            if imat1[n] != imat[n] && imat1[n] > 0 {
                // if needed, also copy mat1 from nin to nscr
                finds(c, imat1[n], 0, 0, self.nin);
                c.contio(self.nin, 0, self.nscr, &mut self.scr.all(), &mut nb, &mut nw);
                self.iza1 = nint(self.scr[1]);
                c.tomend(self.nin, 0, self.nscr, &mut self.scr.all());
            }
            c.atend(0, self.nscr);
            c.repoz(self.nscr);

            //--expand the mt-mt1 list
            if imt[n] <= 0 {
                self.expndo(c, self.nscr);
            }

            //--loop over mt-mt1 pairs
            for ne in 1..=self.nexp {
                self.mt = self.imtx[ne];
                self.mat1 = self.imatx1[ne];
                if self.mat1 <= 0 {
                    self.mat1 = self.mat;
                }
                self.mt1 = self.imtx1[ne];
                if self.mt1 == 0 {
                    self.mt1 = self.mt;
                }
                c.io.so(&format!(
                    "\n reaction-pairs processed {}  {}   {}  {}",
                    ffmt::i(self.mat, 4),
                    ffmt::i(self.mt, 3),
                    ffmt::i(self.mat1, 4),
                    ffmt::i(self.mt1, 3)
                ));

                //--read through input errorr file, calculating relative
                //--standard deviations and correlation coefficients
                let (nscr, mat, mt, mat1, mt1) = (self.nscr, self.mat, self.mt, self.mat1, self.mt1);
                let mut izap = self.izap;
                self.corr(c, nscr, mat, mt, mat1, mt1, &mut izap);
                self.izap = izap;
                if self.nout > 0 {
                    //--process library option
                    self.x_y_free();
                    if self.izero == 0 {
                        c.io.so("\n   null covariance matrix.  output suppressed.");
                    } else {
                        if ne <= 1 {
                            if self.matype == 3 {
                                self.hlibid = format!("{}-a-{}", ffmt::a(&hinpid, 6), ffmt::i(self.ixmax, 3));
                            }
                            if self.matype == 4 {
                                self.hlibid = format!("{}-b-{}", ffmt::a(&hinpid, 6), ffmt::i(self.ixmax, 3));
                            }
                        }
                        self.nrow = self.ixmax + 1;
                        self.ncol = 1;
                        self.nvf = 10;
                        self.ncf = 3;
                        self.itype = 0;
                        // for first sub-case of first case, write the group
                        // structure
                        if n == 1 && ne == 1 {
                            let (nout, nrow, ncol) = (self.nout, self.nrow, self.ncol);
                            let mut xa = std::mem::replace(&mut self.x, RV::new(0));
                            self.press(c, 0, nout, &mut xa, nrow, ncol);
                            self.x = xa;
                        }
                        self.nrow = self.ixmax;
                        if self.mat1 == self.mat && self.mt1 == self.mt {
                            self.itype = 1;
                            let (nout, ixmax) = (self.nout, self.ixmax);
                            let mut xa = std::mem::replace(&mut self.xx, RV::new(0));
                            self.press(c, 0, nout, &mut xa, ixmax, 1);
                            self.xx = xa;
                            self.itype = 2;
                            let mut xa = std::mem::replace(&mut self.rsdx, RV::new(0));
                            self.press(c, 0, nout, &mut xa, ixmax, 1);
                            self.rsdx = xa;
                        }
                        self.ncol = self.nrow;
                        if self.mat1 == self.mat && self.mt1 == self.mt {
                            self.ncol = 0;
                        }
                        self.nvf = 7;
                        if self.matype == 3 {
                            self.nvf = 10;
                        }
                        self.ncf = 6;
                        if self.ixmax <= 100 {
                            self.ncf = 5;
                        }
                        if self.ixmax <= 30 {
                            self.ncf = 4;
                        }
                        self.itype = self.matype;
                        let (nout, ixmax) = (self.nout, self.ixmax);
                        let mut xa = std::mem::replace(&mut self.cf, RV::new(0));
                        self.press(c, 0, nout, &mut xa, 2, ixmax);
                        self.cf = xa;
                    }
                    self.free_all();
                    continue;
                }
                let mut omit = self.ismall <= 0;
                if !omit {
                    // label 155
                    self.nwcf = self.ixmax * self.ixmax;
                    self.nwig = 2 * (2 * (self.ixmax + 1) + ntics3);
                    let mut xig = RV::new(self.nwig.max(0) as usize);
                    let mut nwy = self.nwig;
                    if self.nwig < self.nwcf {
                        nwy = self.nwcf;
                    }
                    let mut yig = RV::new(nwy.max(0) as usize);
                    // cf storage is in the middle.  move it to the top
                    for i in 1..=self.nwcf {
                        yig[i] = self.cf[i];
                    }
                    self.cf = RV::new(0);
                    self.truncg(c, self.epmin);
                    // cf storage goes into highest part
                    self.cf = RV::new(self.nwcf.max(0) as usize);
                    for i in 1..=self.nwcf {
                        self.cf[i] = yig[i];
                        yig[i] = 0.0;
                    }
                    if self.izero != 0 {
                        let ixpn = self.ixmax - self.ixmin + 1;
                        self.ishade = 0;
                        self.plotit(c, &mut xig, &mut yig, ixpn, ne, self.izap);
                        if self.ishade == 0 {
                            self.izero = 2;
                            omit = true;
                        } else if self.nfig - self.nstart + 1 >= nfigmx {
                            let strng = format!(
                                "mat={} mt={} mat1={} mt1={} nfig={}",
                                ffmt::i(self.mat, 4),
                                ffmt::i(self.mt, 3),
                                ffmt::i(self.mat1, 4),
                                ffmt::i(self.mt1, 3),
                                ffmt::i(self.nfig, 3)
                            );
                            c.mess("covr", "have plotted all that fit.", &strng);
                            stop_plots = true;
                            break 'cases;
                        }
                    }
                }
                if omit {
                    // label 150
                    iomit += 1;
                    // document null and small matrices on nscr1, then skip
                    // plot
                    let s = format!(
                        "{}{}{}{}   {}",
                        ffmt::i(self.mat, 7),
                        ffmt::i(self.mt, 7),
                        ffmt::i(self.mat1, 7),
                        ffmt::i(self.mt1, 7),
                        hreas[(self.izero) as usize]
                    );
                    c.io.write_line(self.nscr1, &s);
                }
                // label 190
                self.free_all();
            }
        }
        let mut plot_toc = stop_plots;
        if !stop_plots {
            if self.nout == 0 {
                plot_toc = true;
            } else {
                self.nscr1 = -self.nscr1;
                self.nscr2 = -self.nscr2;
            }
        }
        if plot_toc {
            //--plot the table of contents
            self.pl(c, "99/");

            //--copy the statistics file to output
            if iomit != 0 {
                c.io.so("\n");
                copyst(c, self.nscr1);
            }
        }

        //--finished
        self.scr = RV::new(0);
        self.xlev = RV::new(0);
        c.repoz(self.nin);
        c.repoz(self.nout);
        c.closz(self.nin);
        c.closz(self.nout);
        c.closz(self.nplot);
        c.closz(self.nscr);
        c.closz(self.nscr1);
        c.closz(self.nscr2);
        let sec = c.timer();
        c.io.so(&format!("{}{}s\n {}****", " ".repeat(69), ffmt::f(sec, 8, 1), "**********".repeat(7)));
    }

    /// Free x and y and xy (library option, label 210).
    fn x_y_free(&mut self) {
        self.y = RV::new(0);
        self.xy = RV::new(0);
    }

    /// Label 190: free the arrays of one mt pair.
    fn free_all(&mut self) {
        self.x = RV::new(0);
        self.y = RV::new(0);
        self.rsdx = RV::new(0);
        self.rsdy = RV::new(0);
        self.xx = RV::new(0);
        self.xy = RV::new(0);
        self.cf = RV::new(0);
    }

    /// Expand the MT-MT1 list to include all possible combinations
    /// in ENDF order.  Obtain the set of MT-numbers present by
    /// examining the cross section file on unit nin.
    fn expndo(&mut self, c: &mut Ctx, nin: i32) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let nlstm = NCASEMX as usize;
        let mut lstm = IV::new(nlstm);
        c.repoz(nin);
        c.tpidio(nin, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
        let mut nmt = 0i32;
        let mstrip = [0, -self.imtx[1], -self.imatx1[1], -self.imtx1[1]];
        finds(c, self.mat, self.mf35, 0, nin);
        loop {
            // label 130
            c.listio(nin, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
            if c.mfh != self.mf35 {
                break;
            }
            let mut l = 1i32;
            let mtn = c.mth;
            while nb != 0 {
                l += nw;
                if l > self.nwscr {
                    c.error("expndo", "storage exceeded.", " ");
                }
                c.moreio(nin, 0, 0, &mut self.scr.at(l), &mut nb, &mut nw);
            }
            // read send card
            c.contio(nin, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
            let mut strip = false;
            for istr in 1..=3 {
                let ms = mstrip[istr];
                if ms == 0 {
                    continue;
                }
                if mtn == 1
                    || mtn == ms
                    || (mtn == 3 && ms == 4)
                    || (!(ms < 51 || ms > 90) && mtn > ms && mtn <= 90)
                {
                    strip = true;
                    break;
                }
            }
            if strip {
                // label 180
                let strng = format!("mt={} stripped from list.", ffmt::i(mtn, 3));
                c.mess("expndo", &strng, " ");
                continue;
            }
            nmt += 1;
            lstm[nmt] = mtn;
        }
        // label 160
        self.nexp = 0;
        for im in 1..=nmt {
            for jm in im..=nmt {
                self.nexp += 1;
                if self.nexp > self.max {
                    c.error("expndo", "storage exceeded.", " ");
                }
                self.imtx[self.nexp] = lstm[im];
                self.imatx1[self.nexp] = 0;
                self.imtx1[self.nexp] = lstm[jm];
            }
        }
    }

    /// Convert relative covariances to standard deviations
    /// and correlations.
    fn corr(&mut self, c: &mut Ctx, nin: i32, mat: i32, mt: i32, mat1: i32, mt1: i32, izap: &mut i32) {
        let zp4 = 0.4f64;
        let xsize = 4.25f64;
        let epmn0 = 0.499999e-4f64;
        let zero = 0.0f64;

        self.ismall = 0;

        //--for cross-reaction matrices, check to see if the matrix
        //--is null before proceeding with the correlation calculation
        let mut icall = 0i32;
        if mat != mat1 || mt != mt1 {
            self.covard(c, nin, mat, mt, mat1, mt1, izap, &mut icall);
            icall = 1;
            if self.izero == 0 {
                return;
            }
        }

        let mut ixtest;
        // label 110
        'l110: loop {
            self.covard(c, nin, mat1, mt1, mat1, mt1, izap, &mut icall);
            ixtest = self.ixmax;
            if icall == 0 {
                icall = 1;
            }
            self.rsdx = RV::new(self.ixmax.max(0) as usize);
            self.rsdy = RV::new(self.ixmax.max(0) as usize);
            icall = icall.abs();
            // go to (130,165,190),icall (out of range: the next statement)
            let mut lbl = match icall {
                2 => 165,
                3 => 190,
                _ => 130,
            };
            if lbl == 130 {
                let ixmax = self.ixmax;
                let ixp = ixmax + 1;
                for i in 1..=ixp {
                    self.x[i] = self.y[i];
                }
                if self.nout <= 0 {
                    let mut epmn = epmn0;
                    let mut xcycle = 0.0f64;
                    while xcycle < zp4 {
                        epmn = epmn * 2.0;
                        xcycle = xsize / log10(self.x[1 + ixmax] / epmn);
                    }
                    // have found epmin value that satifies criterion
                    if epmn > self.epmin {
                        self.epmin = epmn;
                        let strng = format!(
                            "epmin reset to{}, xcycle={}",
                            ffmt::e1p(self.epmin, 12, 4),
                            ffmt::e1p(xcycle, 12, 4)
                        );
                        c.mess("corr", &strng, " ");
                    }
                    for i in 1..=ixmax {
                        if self.cf[ixmax * (i - 1) + i] > 0.0 {
                            self.rsdy[i] = sqrt(self.cf[ixmax * (i - 1) + i]);
                        } else {
                            self.rsdy[i] = 0.0;
                        }
                        self.rsdx[i] = self.rsdy[i];
                    }
                } else {
                    c.repoz(-self.nscr2);
                    for i in 1..=ixmax {
                        self.read_cf_row(c);
                        self.rsdy[i] = sqrt(self.cf[i]);
                        self.rsdx[i] = self.rsdy[i];
                    }
                }
                if mat == mat1 && mt == mt1 {
                    lbl = 190;
                } else {
                    icall += 1;
                    self.covard(c, nin, mat, mt, mat, mt, izap, &mut icall);
                    if icall < 0 {
                        continue 'l110;
                    }
                    lbl = 165;
                }
            }
            if lbl == 165 {
                let ixmax = self.ixmax;
                if self.nout <= 0 {
                    for i in 1..=ixmax {
                        self.rsdx[i] = sqrt(self.cf[ixmax * (i - 1) + i]);
                    }
                } else {
                    c.repoz(-self.nscr2);
                    for i in 1..=ixmax {
                        self.read_cf_row(c);
                        self.rsdx[i] = sqrt(self.cf[i]);
                    }
                }
                icall += 1;
                self.covard(c, nin, mat, mt, mat1, mt1, izap, &mut icall);
                if icall < 0 {
                    continue 'l110;
                }
            }
            break;
        }

        // label 190
        if self.izero != 0 {
            let ixmax = self.ixmax;
            if self.nout <= 0 {
                for i in 1..=ixmax {
                    for j in 1..=ixmax {
                        let k = ixmax * (i - 1) + j;
                        if self.cf[k] != zero && self.rsdx[i] * self.rsdy[j] != zero {
                            self.cf[k] = self.cf[k] / (self.rsdx[i] * self.rsdy[j]);
                            // test for the presence of any significant (i.e.,
                            // plotable) values of the correlation coefficient
                            if self.cf[k].abs() >= self.xlev[1] {
                                self.ismall = 1;
                            }
                        } else {
                            self.cf[k] = 0.0;
                        }
                    }
                }
            } else {
                c.repoz(-self.nscr2);
                c.repoz(-self.nscr1);
                if self.matype != 3 {
                    for i in 1..=ixmax {
                        let ig = self.read_cf_row(c);
                        for j in 1..=ixmax {
                            if self.cf[j] != zero && self.rsdx[i] * self.rsdy[j] != zero {
                                self.cf[j] = self.cf[j] / (self.rsdx[i] * self.rsdy[j]);
                            } else {
                                self.cf[j] = 0.0;
                            }
                        }
                        let mut r = RecW::new();
                        r.i(ig);
                        for ii in 1..=ixmax {
                            r.r(self.cf[ii]);
                        }
                        c.io.write_rec(self.nscr1.abs(), r);
                    }
                    c.repoz(-self.nscr2);
                } else {
                    std::mem::swap(&mut self.nscr1, &mut self.nscr2);
                }
            }
        }

        // finished
        if self.ixmax != ixtest {
            c.error("corr", "group structures do not agree.", " ");
        }
    }

    /// `read(nscr2) ig,(cf(ii),ii=1,ixmax)`; gives `ig`.
    fn read_cf_row(&mut self, c: &mut Ctx) -> i32 {
        let n = self.ixmax.max(0) as usize;
        let cf = &mut self.cf.0;
        c.io.read_rec_with(self.nscr2.abs(), |r| {
            let ig = r.i();
            r.rs(&mut cf[..n]);
            ig
        })
    }

    /// Read covariance data in the ENDF-like format output by
    /// njoy/errorr and transform it into engineering format,
    /// that is, with full matrices (zeroes included).
    fn covard(
        &mut self,
        c: &mut Ctx,
        nin: i32,
        mat: i32,
        mt: i32,
        mat1: i32,
        mt1: i32,
        izap: &mut i32,
        icall: &mut i32,
    ) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let zero = 0.0f64;

        if *icall <= 1 {
            self.cv_ixpo = 0;
        }
        c.repoz(nin);
        c.tpidio(nin, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
        finds(c, mat, 1, 451, nin);
        if self.nout > 0 {
            c.repoz(-self.nscr1);
        }
        if self.nout > 0 {
            c.repoz(-self.nscr2);
        }

        //--read group structure
        c.contio(nin, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
        c.listio(nin, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
        self.ixmax = c.l1h;
        let ixp = c.n1h;
        let alloc = if *icall == 0 {
            true
        } else if *icall == 1 {
            false
        } else if self.cv_ixpo == 0 && ixp == self.cv_igprnt {
            true
        } else if ixp <= self.cv_ixpo {
            false
        } else {
            *icall = -*icall;
            true
        };
        if alloc {
            // label 120
            let ixmax = self.ixmax.max(0) as usize;
            self.x = RV::new(ixp.max(0) as usize);
            self.y = RV::new(ixp.max(0) as usize);
            self.xx = RV::new(ixmax);
            self.xy = RV::new(ixmax);
            self.nwcf = self.ixmax * (self.ixmax + 3);
            if self.nout > 0 {
                self.nwcf = self.ixmax * 2;
            }
            self.cf = RV::new(self.nwcf.max(0) as usize);
        }
        // label 130
        let mut l = 1i32;
        while nb != 0 {
            l += nw;
            if l > self.nwscr {
                c.error("covard", "storage exceeded.", " ");
            }
            c.moreio(nin, 0, 0, &mut self.scr.at(l), &mut nb, &mut nw);
        }
        for i in 1..=ixp {
            self.y[i] = self.scr[i + 6];
        }
        if self.cv_igprnt != ixp {
            let mut s = String::from("\n group structure\n ---------------");
            for i in 1..=ixp {
                if (i - 1) % 6 == 0 {
                    s.push_str("\n ");
                }
                s.push_str(&ffmt::e1p(self.y[i], 12, 4));
            }
            c.io.so(&s);
        }
        self.cv_igprnt = ixp;
        self.cv_ixpo = ixp;

        //--read cross sections for mt and mt1
        let mut k = 1;
        finds(c, mat, self.mf35, mt, nin);
        loop {
            // label 200
            c.listio(nin, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
            if self.mf35 == 5 {
                self.einc = self.scr[2];
            }
            let mut l = 1i32;
            while nb != 0 {
                l += nw;
                if l > self.nwscr {
                    c.error("covard", "storage exceeded.", " ");
                }
                c.moreio(nin, 0, 0, &mut self.scr.at(l), &mut nb, &mut nw);
            }
            let mut to240 = k > 1;
            if !to240 {
                for i in 1..=self.ixmax {
                    self.xx[i] = self.scr[i + 6];
                }
                to240 = c.mth == mt1;
            }
            if to240 {
                // label 240
                for i in 1..=self.ixmax {
                    self.xy[i] = self.scr[i + 6];
                }
            }
            // label 260
            if k > 1 {
                break;
            }
            if mat == mat1 && mt == mt1 {
                break;
            }
            finds(c, mat1, self.mf35, mt1, nin);
            k += 1;
        }
        // label 270
        for i in 1..=self.nwcf {
            self.cf[i] = 0.0;
        }

        //--read covariances.
        let mut mf3x = 33;
        if self.mfflg == -14 {
            mf3x = 40;
        }
        if self.mf35 == 5 {
            mf3x = 35;
        }
        if mt == 251 {
            mf3x = 34;
        }
        finds(c, mat, mf3x, mt, nin);
        c.contio(nin, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
        let nmt = c.n2h;
        if nmt == 0 {
            return;
        }
        let mut imt = 0;
        let mut k1 = 0;
        // search for desired subsection of this mt
        loop {
            imt += 1;
            if imt > nmt {
                let strng = format!("did not find file {} subsection", ffmt::i(mf3x, 2));
                let strng2 = format!("for mt={} mat={}", ffmt::i(mt1, 3), ffmt::i(mat1, 4));
                c.error("covard", &strng, &strng2);
            }
            *izap = 0;
            if self.mfflg == -14 {
                if mat == mat1 && mt == mt1 {
                    *izap = nint(c.c2h);
                }
            }
            c.contio(nin, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
            let mut mat1x = c.l1h;
            if mf3x == 34 {
                mat1x = c.math;
            }
            if mat1x == 0 {
                mat1x = c.math;
            }
            let mut mtx = c.l2h;
            if mf3x == 34 {
                mtx = c.l1h;
            }
            let kgp = c.n2h;
            if mat1x == mat1 && mtx == mt1 {
                break;
            }
            loop {
                c.listio(nin, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
                let kl = c.n2h;
                while nb != 0 {
                    c.moreio(nin, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
                }
                if kl >= kgp {
                    break;
                }
            }
        }
        let kgp = c.n2h;
        loop {
            c.listio(nin, 0, 0, &mut self.scr.all(), &mut nb, &mut nw);
            let lgp1 = c.l2h;
            let kl = c.n2h;
            let mut l = 1i32;
            while nb != 0 {
                l += nw;
                if l > self.nwscr {
                    c.error("covard", "storage exceeded.", " ");
                }
                c.moreio(nin, 0, 0, &mut self.scr.at(l), &mut nb, &mut nw);
            }
            let j1 = 7;
            let j2 = l + nw - 1;
            if self.nout <= 0 {
                let mut kj = 0;
                for j in j1..=j2 {
                    kj += 1;
                    self.cf[self.ixmax * (kl - 1) + lgp1 - 1 + kj] = self.scr[j];
                }
            } else {
                nw = j2 - j1 + 1;
                let mut r = RecW::new();
                r.i(kl).i(lgp1).i(nw);
                for j in j1..=j2 {
                    r.r(self.scr[j]);
                }
                c.io.write_rec(self.nscr1.abs(), r);
                if k1 == 0 {
                    k1 = kl;
                }
            }
            if kl >= kgp {
                break;
            }
        }
        let mut kl = 0;
        let mut ir = 0;
        let mut lgp1 = 0;
        if self.nout != 0 {
            c.repoz(-self.nscr1);
            kl = k1;
            ir = 0;
        }

        //--eliminate spurious covariances in regions of zero xsec,
        //--convert absolute covariances to relative,
        //--and test for a null covariance matrix
        // label 410
        let mut ipflag = 0;
        self.izero = 0;
        let ixmax = self.ixmax;
        for k in 1..=ixmax {
            let ind;
            if self.nout == 0 {
                ind = ixmax * (k - 1);
            } else {
                ind = 0;
                for kk in 1..=ixmax {
                    self.cf[kk] = 0.0;
                }
                if k >= kl {
                    if ir == 0 {
                        let scr = &mut self.scr.0;
                        let (a, b, n) = c.io.read_rec_with(self.nscr1.abs(), |r| {
                            let a = r.i();
                            let b = r.i();
                            let n = r.i();
                            r.rs(&mut scr[..n.max(0) as usize]);
                            (a, b, n)
                        });
                        kl = a;
                        lgp1 = b;
                        nw = n;
                    }
                    ir += 1;
                    if k >= kl {
                        ir = 0;
                        for kk in 1..=nw {
                            self.cf[lgp1 + kk - 1] = self.scr[kk];
                        }
                    }
                }
            }
            // label 425
            for n in 1..=ixmax {
                if self.xx[k] * self.xy[n] != zero {
                    // label 430
                    if self.irelco != 1 {
                        self.cf[ind + n] = self.cf[ind + n] / (self.xx[k] * self.xy[n]);
                    }
                    if self.cf[ind + n] != zero {
                        self.izero = 1;
                    }
                    continue;
                }
                if self.cf[ind + n] == zero {
                    continue;
                }
                self.cf[ind + n] = 0.0;
                ipflag += 1;
                if ipflag == 1 {
                    let strng = format!(
                        "mt={} ig={} mt1={} ig1={}",
                        ffmt::i(mt, 3),
                        ffmt::i(k, 3),
                        ffmt::i(mt1, 3),
                        ffmt::i(n, 3)
                    );
                    c.mess("covard", "due to zero xsec, covariance zeroed for", &strng);
                }
                if ipflag == 2 {
                    c.mess("covard", "additional warnings suppressed", " ");
                }
            }
            if self.nout != 0 {
                let mut r = RecW::new();
                r.i(k);
                for kk in 1..=ixmax {
                    r.r(self.cf[kk]);
                }
                c.io.write_rec(self.nscr2.abs(), r);
            }
        }
    }

    /// Truncate the lower end of the MT and MT1 energy group
    /// structures to eliminate zero cross section regions from plots.
    /// Define ethresh to be the lower of either the actual threshold
    /// or 1 MeV (emin).  Then the plots will be truncated at ethresh
    /// or epmin, whichever is higher.
    fn truncg(&mut self, c: &mut Ctx, epmin: f64) {
        let emin = 0.9999e6f64;
        let xslim = 1.0e-4f64;
        let zero = 0.0f64;
        let ten = 10.0f64;
        let ixmax = self.ixmax;
        let (x, y, xx, xy) = (&mut self.x, &mut self.y, &self.xx, &self.xy);

        //--define alternative limit as average/xslim
        let mut rlimx = 0.0f64;
        let mut rlimy = 0.0f64;
        let mut ethrx = x[1];
        let mut ethry = y[1];
        for i in 2..=ixmax {
            rlimx = rlimx + xx[i - 1] * (x[i] - x[i - 1]);
            rlimy = rlimy + xy[i - 1] * (y[i] - y[i - 1]);
            if xx[i - 1] <= zero {
                ethrx = x[i];
            }
            if xy[i - 1] <= zero {
                ethry = y[i];
            }
        }
        if rlimx != zero && rlimy != zero {
            rlimx = xslim * rlimx / (y[ixmax] - ethry);
            rlimy = xslim * rlimy / (x[ixmax] - ethrx);
        }
        let mut ixmin = 1;
        let mut found = false;
        for i in 1..=ixmax {
            if x[1 + i] > epmin {
                if xx[i] >= xslim || xx[i] >= rlimx {
                    found = true;
                    break;
                }
                if x[1 + i] > emin {
                    found = true;
                    break;
                }
            }
            ixmin = i + 1;
        }
        if !found {
            c.error("truncg", "bad data.", " ");
        }
        // label 120
        let mut iymin = 1;
        let mut found = false;
        for i in 1..=ixmax {
            if y[1 + i] > epmin {
                if xy[i] >= xslim || xy[i] >= rlimy {
                    found = true;
                    break;
                }
                if y[1 + i] > emin {
                    found = true;
                    break;
                }
            }
            iymin = i + 1;
        }
        if !found {
            c.error("truncg", "bad data.", " ");
        }
        // label 140
        if iymin < ixmin {
            ixmin = iymin;
        }

        // limit bin width of thermal groupr to one decade
        if ixmin == 1 {
            if 10.0 * x[1] < x[2] && 10.0 * y[1] < y[2] {
                let elo = log10(x[2] / 10.0);
                let ielo = nint(elo);
                if x[1] < powi(ten, ielo) {
                    x[1] = powi(ten, ielo);
                }
                let elo = log10(y[2] / 10.0);
                let ielo = nint(elo);
                if y[1] < powi(ten, ielo) {
                    y[1] = powi(ten, ielo);
                }
            }
        }
        if x[ixmin] < epmin {
            x[ixmin] = epmin;
        }
        if y[ixmin] < epmin {
            y[ixmin] = epmin;
        }
        self.ixmin = ixmin;
    }

    /// Plot one covariance matrix and its standard deviations.
    ///
    /// The Fortran passes `x(ixmin:)`, `y(ixmin:)`, `rsdx(ixmin:)` and
    /// `rsdy(ixmin:)`: here index `i` of those is `o+i` with
    /// `o = ixmin-1`.
    fn plotit(&mut self, c: &mut Ctx, xig: &mut RV, yig: &mut RV, ixn: i32, _ne: i32, izap: i32) {
        let qu = "'";
        let two = 2.0f64;
        let five = 5.0f64;
        let ten = 10.0f64;
        let dx1 = 1.0f64;
        let dy1 = 0.75f64;
        let dx2 = -0.25f64;
        let dy2 = 0.5f64;
        let dx3 = -0.75f64;
        let dy3 = 1.9f64;
        let dy4 = 0.75f64;
        let yyym = 59.999f64;
        let xsize = 5.00f64;
        let ysize = 3.38f64;
        let yrtest = 10.0f64;
        let ylogmn = 0.1001f64;
        let ylogmx = 99.9f64;
        let zero = 0.0f64;
        let ixmax = self.ixmax;
        let o = self.ixmin - 1;

        //--check if mat=mat1 and mt=mt1
        //--if true, move nu-bar, few-group cross section or spectrum/eV
        //--into rsdx
        let mut mtflg = 0;
        if self.mat == self.mat1 && self.mt == self.mt1 {
            mtflg = 1;
            if self.mf35 != 5 {
                for i in 1..=ixn {
                    self.rsdx[o + i] = self.xx[i + (ixmax - ixn)];
                }
            } else {
                for i in 1..=ixn {
                    let de = self.y[o + i + 1] - self.y[o + i];
                    self.rsdx[o + i] = self.xx[i + (ixmax - ixn)] / de;
                }
            }
        }

        //--determine first rsdx array index with non-zero data
        let mut ii = 1;
        while ii <= ixn && self.rsdx[o + ii] <= zero {
            ii += 1;
        }

        //--determine first rsdy array index with non-zero data
        let mut jj = 1;
        while jj <= ixn && self.rsdy[o + jj] <= zero {
            jj += 1;
        }

        //--only plot from higher energy group
        //  (makes correlation matrix appear square)
        if jj > ii {
            ii = jj;
        }
        let mut j = 0;
        xig[1] = self.x[o + ii];
        yig[1] = 0.0;
        let mut ymin = 1.0e20f64;
        let mut ymax = -1.0e20f64;
        for i in ii..=ixn {
            j += 1;
            xig[2 * j] = self.x[o + i];
            yig[2 * j] = self.rsdx[o + i];
            if self.rsdx[o + i] > zero && self.rsdx[o + i] < ymin {
                ymin = self.rsdx[o + i];
            }
            if self.rsdx[o + i] > ymax {
                ymax = self.rsdx[o + i];
            }
            xig[2 * j + 1] = self.x[o + i + 1];
            yig[2 * j + 1] = self.rsdx[o + i];
        }
        let mut yrange = if ymin != zero { ymax / ymin } else { 0.0 };
        let mut ydec = log10(ymin);
        if ydec < zero {
            ydec = ydec - 1.0;
        }
        let yymin = powi(ten, int(ydec));
        let mut npts = 2 * j + 2;
        xig[npts] = self.x[o + ixn + 1];
        yig[npts] = 0.0;
        let mut xmin = xig[1];
        let xmin1 = xmin;
        let mut t = log10(xmin);
        let mut t1 = if t < zero { t - 0.99999 } else { t + 0.00001 };
        let mut i = int(t1);
        xmin = powi(ten, i);
        if t - i as f64 > log10(two) {
            xmin = two * powi(ten, i);
        }
        if t - i as f64 > log10(five) {
            xmin = five * powi(ten, i);
        }
        let mut xmax = xig[npts];
        t = log10(xmax);
        t = t - t / 200.0;
        i = int(t);
        xmax = powi(ten, i + 1);
        if t - (i as f64) < log10(five) {
            xmax = five * powi(ten, i);
        }
        if t - (i as f64) < log10(two) {
            xmax = two * powi(ten, i);
        }
        let mut xpos = ysize - dy1;
        let mut ypos = xsize - dx1;
        let mut wa = 0.0f64;
        self.plf(c, format_args!("1 0 1. 1.{}/", f5(&[xpos, ypos, xsize, ysize, wa])));
        let strng = self.smilab(c.iverf, self.iza, self.mat, self.mt, izap, mtflg);
        self.plf(c, format_args!("{}{}{}/", qu, strng, qu));
        self.pl(c, "/");
        if yrange > yrtest {
            self.pl(c, "4/");
        } else {
            self.pl(c, "3/");
        }
        self.plf(c, format_args!("{}{}/", ffmt::e1p(xmin, 12, 4), ffmt::e1p(xmax, 12, 4)));
        self.plf(c, format_args!("{}.{}/", qu, qu));
        self.pl(c, "/");
        self.plf(c, format_args!("{}.{}/", qu, qu));
        self.pl(c, "/");
        self.pl(c, "0 0 0 3 2/");
        self.pl(c, "0");

        //--Write (e,std.dev.), or if the mtflg flag is set, write
        //--(e,few-group-nu-bar) or (e,few-group-xsec), to the plot file.
        //--If plotting the relative standard deviation,
        //--restrict the axis limits to 0.1% to 100% for a log scale
        //--or less than 60% for a linear scale.
        //--For few-group data, there is no axis limitation.
        //--Also set a flag to warn the user when data are modified
        //--to fit on the plot (but don't get confused by zero data).
        let mut iwarn = 0;
        for i in 1..=npts {
            let mut yyy;
            if mtflg == 0 {
                yyy = 100.0 * yig[i];
                if yrange > yrtest && yyy < ylogmn {
                    if yyy != zero {
                        iwarn = 1;
                    }
                    yyy = ylogmn;
                }
                if yrange > yrtest && yyy > ylogmx {
                    iwarn = 1;
                    yyy = ylogmx;
                } else if yrange <= yrtest && yyy > yyym {
                    iwarn = 1;
                    yyy = yyym;
                }
            } else {
                yyy = yig[i];
                if yrange > yrtest {
                    if yyy <= yymin {
                        if yyy != 0.0 {
                            iwarn = 1;
                        }
                        yyy = 1.0001 * yymin;
                    }
                }
            }
            self.plf(c, format_args!("{}{}/", ffmt::e1p(xig[i], 13, 4), ffmt::e1p(yyy, 13, 4)));
        }
        self.pl(c, "/");

        j = 0;
        xig[1] = self.y[o + ii];
        yig[1] = 0.0;
        ymin = 1.0e20;
        ymax = -1.0e20;
        for i in ii..=ixn {
            j += 1;
            xig[2 * j] = self.y[o + i];
            yig[2 * j] = self.rsdy[o + i];
            if self.rsdy[o + i] > zero && self.rsdy[o + i] < ymin {
                ymin = self.rsdy[o + i];
            }
            if self.rsdy[o + i] > ymax {
                ymax = self.rsdy[o + i];
            }
            xig[2 * j + 1] = self.y[o + i + 1];
            yig[2 * j + 1] = self.rsdy[o + i];
        }
        yrange = if ymin != zero { ymax / ymin } else { 0.0 };
        npts = 2 * j + 2;
        xig[npts] = self.y[o + ixn + 1];
        yig[npts] = 0.0;
        ymin = xig[1];
        // set uncertainty plot lower limit to match the cross
        // section plot so get a square correlation matrix.
        if mtflg == 1 {
            ymin = xmin1;
        }
        t = log10(ymin);
        t1 = if t < zero { t - 0.99999 } else { t + 0.00001 };
        i = int(t1);
        if t - i as f64 > zero {
            ymin = powi(ten, i);
        }
        if t - i as f64 > log10(two) {
            ymin = two * powi(ten, i);
        }
        if t - i as f64 > log10(five) {
            ymin = five * powi(ten, i);
        }
        ymax = xig[npts];
        t = log10(ymax);
        t = t - t / 200.0;
        i = int(t);
        ymax = powi(ten, i + 1);
        if t - (i as f64) < log10(five) {
            ymax = five * powi(ten, i);
        }
        if t - (i as f64) < log10(two) {
            ymax = two * powi(ten, i);
        }
        xpos = ysize + dy2;
        ypos = dx2;
        wa = 90.0;
        self.plf(c, format_args!("-1 0 1. 1.{}/", f5(&[xpos, ypos, xsize, ysize, wa])));
        let strng = self.smilab(c.iverf, self.iza1, self.mat1, self.mt1, izap, 0);
        self.plf(c, format_args!("{}{}{}/", qu, strng, qu));
        self.pl(c, "/");
        if yrange > yrtest {
            self.pl(c, "4/");
        } else {
            self.pl(c, "3/");
        }
        self.plf(c, format_args!("{}{}/", ffmt::e1p(ymin, 12, 4), ffmt::e1p(ymax, 12, 4)));
        self.plf(c, format_args!("{}.{}/", qu, qu));
        self.pl(c, "/");
        self.plf(c, format_args!("{}.{}/", qu, qu));
        self.pl(c, "/");
        self.pl(c, "0 0 0 3 2/");
        self.pl(c, "0");

        //--Write (e, std.dev.) to the plot file.  Restrict the axis limits
        //--to 0.1% to 100% for a log scale or less than 60% for a linear
        //--scale.
        for i in 1..=npts {
            let mut yyy = 100.0 * yig[i];
            if yrange > yrtest && yyy < ylogmn {
                if yyy != zero {
                    iwarn = 1;
                }
                yyy = ylogmn;
            }
            if yrange > yrtest && yyy > ylogmx {
                iwarn = 1;
                yyy = ylogmx;
            } else if yrange <= yrtest && yyy > yyym {
                iwarn = 1;
                yyy = yyym;
            }
            self.plf(c, format_args!("{}{}/", ffmt::e1p(xig[i], 13, 4), ffmt::e1p(yyy, 13, 4)));
        }
        self.pl(c, "/");

        //--write the text describing the axes
        xpos = dy3;
        ypos = xsize + dx3;
        wa = 90.0;
        self.plf(c, format_args!("-1 0 1. 1.{}/", f5(&[xpos, ypos, ysize, 1.0, wa])));
        let (l1, l2) = if mtflg == 0 {
            ("#H.75<o>rdinate scale is %", "#H.75<>relative standard deviation.")
        } else if self.mt == 251 {
            ("#H.75<o>rdinate scales are % relative", "#H.75<>standard deviation and mu-bar.")
        } else if self.mt >= 452 && self.mt <= 456 {
            ("#H.75<o>rdinate scales are % relative", "#H.75<>standard deviation and nu-bar.")
        } else if self.mf35 == 5 {
            ("#H.75<o>rdinate scales are % standard", "#H.75<>deviation and spectrum/eV.")
        } else {
            ("#H.75<o>rdinate scales are % relative", "#H.75<>standard deviation and barns.")
        };
        self.plf(c, format_args!("{}{}{}/", qu, l1, qu));
        self.plf(c, format_args!("{}{}{}/", qu, l2, qu));
        self.pl(c, "0/");
        xpos = xpos + dy4;
        self.plf(c, format_args!("-1 0 1. 1.{}/", f5(&[xpos, ypos, ysize, 1.0, wa])));
        self.plf(c, format_args!("{}#H.75<a>bscissa scales are energy (e<v>).{}/", qu, qu));
        self.pl(c, "/");
        if iwarn != 0 {
            xpos = xpos + 0.45;
            self.pl(c, "0/");
            self.plf(c, format_args!("-1 0 1. 1.{}/", f5(&[xpos, ypos, ysize, 1.0, wa])));
            self.plf(c, format_args!("{}#H.75<w>arning:  some uncertainty{}/", qu, qu));
            self.plf(c, format_args!("{}#H.75<>data were suppressed.{}/", qu, qu));
        }
        self.pl(c, "0/");

        //--plot the correlation matrix as a shaded contour plot
        self.matshd(c, xig, yig, ixn, xmin, xmax, ymin, ymax);

        self.xx = RV::new(0);
        self.xy = RV::new(0);
    }

    /// Define regions with similar correlations
    /// and shade them accordingly. `x` and `y` are those of `plotit`
    /// (offset `ixmin-1`).
    fn matshd(
        &mut self,
        c: &mut Ctx,
        xig: &mut RV,
        yig: &mut RV,
        ixnow: i32,
        xmin: f64,
        xmax: f64,
        ymin: f64,
        ymax: f64,
    ) {
        let qu = "'";
        let xsize = 5.0f64;
        let ysize = 3.38f64;
        let dx1 = -0.25f64;
        let dy1 = -0.75f64;
        let dx2 = 0.75f64;
        let dy2 = 0.60f64;
        let dx3 = 0.625f64;
        let dy3 = 1.75f64;
        let dy4 = 1.375f64;
        let eps = 1.0e-6f64;
        let one = 1.0f64;
        let two = 2.0f64;
        let o = self.ixmin - 1;
        let ixmax = self.ixmax;

        //--initialize pattern search.
        let mut ipat = 0;
        let mut inext = 0;
        let mut jnext = 1;
        let mut ixmip = IV::new(ixnow.max(0) as usize);
        let mut ixmap = IV::new(ixnow.max(0) as usize);
        let nwlcf = ixnow * ixnow;
        let mut ilcf = IV::new(nwlcf.max(0) as usize);
        let mut ii = 0;
        let mut none = 0;
        let mut ntwo = 0;
        let mut cofm = 0.0f64;
        let (mut ixmx, mut jxmx) = (0, 0);
        for i in self.ixmin..=ixmax {
            ii += 1;
            let mut jj = 0;
            for j in self.ixmin..=ixmax {
                jj += 1;
                let mut cof = self.cf[ixmax * (i - 1) + j];
                let cofa = cof.abs() - eps;
                if cofa > cofm.abs() {
                    cofm = cof;
                    ixmx = i;
                    jxmx = j;
                }
                if cofa > two {
                    ntwo += 1;
                } else if cofa > one {
                    none += 1;
                }
                if cof > one {
                    cof = one;
                }
                if cof < -one {
                    cof = -one;
                }
                ilcf[ixnow * (ii - 1) + jj] = level(cof, &self.xlev, self.nlev);
            }
        }
        if none > 0 {
            let strn1 = format!(
                "processing of mat/mt{}/{} vs. mat1/mt1{}/{}",
                ffmt::i(self.mat, 5),
                ffmt::i(self.mt, 3),
                ffmt::i(self.mat1, 5),
                ffmt::i(self.mt1, 3)
            );
            let strng = format!(
                "largest coefficient={} at index{}{}",
                ffmt::e1p(cofm, 13, 5),
                ffmt::i(ixmx, 4),
                ffmt::i(jxmx, 4)
            );
            c.mess("matshd", &strn1, &strng);
            let strng = format!("{} coefficients > 1", ffmt::i(none, 4));
            c.mess("matshd", &strng, "reset and continue.");
        }
        if ntwo > 0 {
            let strng = format!("{} coefficients > 2", ffmt::i(ntwo, 4));
            c.mess("matshd", &strng, "reset and continue");
        }
        self.cf = RV::new(0);

        //--loop over patterns
        loop {
            // label 200
            ipat += 1;
            if ipat > 99999 {
                c.error("matshd", "ipat gt 99999.", " ");
            }

            //--find next un-allocated square
            loop {
                // label 210
                inext += 1;
                if inext > ixnow {
                    jnext += 1;
                }
                if jnext > ixnow {
                    break;
                }
                if inext > ixnow {
                    inext = 1;
                }
                if ilcf[ixnow * (inext - 1) + jnext] != 0 {
                    break;
                }
            }
            if jnext > ixnow {
                break;
            }
            let mut il = inext;
            let mut jl = jnext;
            let ilevel = ilcf[ixnow * (il - 1) + jl];
            ilcf[ixnow * (il - 1) + jl] = 0;

            //--find the extent of this pattern in its first row
            ixmip[jl] = il;
            ixmap[jl] = il;
            let jfirst = jl;
            let mut jlast = jl;
            loop {
                // label 220
                il += 1;
                if il > ixnow {
                    break;
                }
                if ilcf[ixnow * (il - 1) + jl] != ilevel {
                    break;
                }
                ilcf[ixnow * (il - 1) + jl] = 0;
                ixmap[jl] = il;
                inext = il;
            }
            loop {
                // label 230
                jl += 1;
                if jl > ixnow {
                    break;
                }
                let i1 = ixmip[jl - 1];
                let i2 = ixmap[jl - 1];
                let mut istart = 0;
                let mut found = false;
                for i in i1..=i2 {
                    if ilcf[ixnow * (i - 1) + jl] != ilevel {
                        continue;
                    }

                    //--starter square found for this row
                    jlast = jl;
                    ixmip[jl] = i;
                    ixmap[jl] = i;
                    istart = i;
                    ilcf[ixnow * (i - 1) + jl] = 0;
                    found = true;
                    break;
                }

                //--no starter is found.  this is the end of current
                //--pattern.
                if !found {
                    break;
                }

                //--find maximum left extent of pattern in this row
                // label 250
                if istart != 1 {
                    let ilim = istart - 1;
                    for i in 1..=ilim {
                        if ilcf[ixnow * (istart - i - 1) + jl] != ilevel {
                            break;
                        }
                        ixmip[jl] = istart - i;
                        ilcf[ixnow * (istart - i - 1) + jl] = 0;
                    }
                }

                //--now find maximum right extent of pattern in this row
                if istart != ixnow {
                    let ilim = ixnow - istart;
                    for i in 1..=ilim {
                        if ilcf[ixnow * (istart + i - 1) + jl] != ilevel {
                            break;
                        }
                        ixmap[jl] = istart + i;
                        ilcf[ixnow * (istart + i - 1) + jl] = 0;
                    }
                }
            }

            //--determine the boundary curve (xig,yig) for this pattern
            // label 290
            let mut iloc = 0;
            jl = jfirst - 1;
            loop {
                jl += 1;
                iloc += 1;
                if iloc > self.nwig {
                    c.error("matshd", "storage exceeded.", " ");
                }
                let ilast = ixmap[jl];
                xig[iloc] = self.x[o + ilast + 1];
                yig[iloc] = self.y[o + jl];
                iloc += 1;
                if iloc > self.nwig {
                    c.error("matshd", "storage exceeded.", " ");
                }
                xig[iloc] = self.x[o + ilast + 1];
                yig[iloc] = self.y[o + jl + 1];
                if jl >= jlast {
                    break;
                }
            }
            jl = jlast + 1;
            loop {
                jl -= 1;
                iloc += 1;
                if iloc > self.nwig {
                    c.error("matshd", "storage exceeded.", " ");
                }
                let ifirst = ixmip[jl];
                xig[iloc] = self.x[o + ifirst];
                yig[iloc] = self.y[o + jl + 1];
                iloc += 1;
                if iloc > self.nwig {
                    c.error("matshd", "storage exceeded.", " ");
                }
                xig[iloc] = self.x[o + ifirst];
                yig[iloc] = self.y[o + jl];
                if jl <= jfirst {
                    break;
                }
            }

            //--finished with pattern contour logic
            //--ready to draw the pattern
            if ipat == 1 {
                let xpos = ysize + dy1;
                let ypos = dx1;
                let wa = 0.0;
                self.plf(c, format_args!("-1 0 1. 1.{}/", f5(&[xpos, ypos, xsize, xsize, wa])));
                self.pl(c, "/");
                self.pl(c, "/");
                self.pl(c, "4 0 0/");
                self.plf(c, format_args!("{}{}/", ffmt::e1p(xmin, 12, 4), ffmt::e1p(xmax, 12, 4)));
                self.pl(c, "/");
                self.plf(c, format_args!("{}{}/", ffmt::e1p(ymin, 12, 4), ffmt::e1p(ymax, 12, 4)));
                self.pl(c, "/");
            } else {
                self.pl(c, "2/");
            }
            self.pl(c, "/");
            let jpat = self.patlev(ilevel);
            if jpat != 0 {
                self.ishade += 1;
            }
            self.plf(c, format_args!("0 0 0 0 0{}/", ffmt::i(jpat, 3)));
            self.pl(c, "0");
            for i in 1..=iloc {
                self.plf(c, format_args!("{}{}/", ffmt::e1p(xig[i], 13, 4), ffmt::e1p(yig[i], 13, 4)));
            }
            self.pl(c, "/");
        }

        //--draw the legend for the contour plot
        // label 400
        let mut xpos = ysize - dx2 + xsize + dy2;
        let mut ypos = dx2;
        let wa = 90.0f64;
        self.plf(c, format_args!("-1 0 1. 1.{}/", f5(&[xpos, ypos, xpos, 1.0, wa])));
        self.plf(c, format_args!("{}<c>orrelation <m>atrix{}/", qu, qu));
        self.pl(c, "/");
        self.pl(c, "0/");
        xpos = xpos + dy3;
        ypos = dx3;
        self.plf(c, format_args!("-1 0 1. 1.{}/", f5(&[xpos, ypos, 1.75, 2.50, wa])));
        self.pl(c, "/");
        self.pl(c, "/");
        self.pl(c, "1 0 0/");
        self.pl(c, &e3(0.0, 1.0, 1.0));
        self.pl(c, "/");
        self.pl(c, &e3(0.0, 1.0, 0.2f32 as f64));
        self.plf(c, format_args!("{}.{}/", qu, qu));
        self.pl(c, "/");
        // positive part
        let mut tlow = 0.0f64;
        for ilevel in 1..=self.nlev {
            let mut jpat = self.patlev(ilevel);
            // switch orientation for positive part of legend on b-w plots
            if self.icolor == 0 && jpat != 0 {
                jpat = jpat + 10;
            }
            self.plf(c, format_args!("0 0 0 0 0{}/", ffmt::i(jpat, 3)));
            self.pl(c, "0");
            let thi = self.xlev[ilevel];
            self.legend_box(c, tlow, thi);
            if ilevel < self.nlev {
                self.pl(c, "2/");
                self.pl(c, "/");
            }
            tlow = thi;
        }
        ypos = ypos + dy4;
        self.plf(c, format_args!("-1 0 1. 1.{}/", f5(&[xpos, ypos, 1.75, 2.50, wa])));
        self.pl(c, "/");
        self.pl(c, "/");
        self.pl(c, "1 0 0/");
        self.pl(c, &e3(0.0, 1.0, 1.0));
        self.pl(c, "/");
        self.pl(c, &e3(0.0, -1.0, -0.2f32 as f64));
        self.plf(c, format_args!("{}.{}/", qu, qu));
        self.pl(c, "/");
        // negative part
        tlow = 0.0;
        for iloop in 1..=self.nlev {
            let ilevel = -iloop;
            let jpat = self.patlev(ilevel);
            self.plf(c, format_args!("0 0 0 0 0{}/", ffmt::i(jpat, 3)));
            self.pl(c, "0");
            let thi = -self.xlev[iloop];
            self.legend_box(c, tlow, thi);
            if iloop < self.nlev {
                self.pl(c, "2/");
                self.pl(c, "/");
            }
            tlow = thi;
        }
    }

    /// One box of the legend (five corner points and the end of the curve).
    fn legend_box(&self, c: &mut Ctx, tlow: f64, thi: f64) {
        self.plf(c, format_args!("0. {}/", ffmt::f(tlow, 6, 3)));
        self.plf(c, format_args!("1. {}/", ffmt::f(tlow, 6, 3)));
        self.plf(c, format_args!("1. {}/", ffmt::f(thi, 6, 3)));
        self.plf(c, format_args!("0. {}/", ffmt::f(thi, 6, 3)));
        self.plf(c, format_args!("0. {}/", ffmt::f(tlow, 6, 3)));
        self.pl(c, "/");
    }

    /// Convert the correlation level to a color or b-w shading pattern
    /// following the conventions of viewr.
    fn patlev(&self, ilevel: i32) -> i32 {
        let nlev = self.nlev;
        let mut jpat = 0;
        if self.icolor == 0 {
            if ilevel > 1 {
                jpat = 20 - (nlev - ilevel) * 2 / self.ndiv;
            }
            if ilevel < -1 {
                jpat = 40 - (nlev + ilevel) * 2 / self.ndiv;
            }
        } else {
            // 10./(nlev-1) is a default (single precision) real
            let scale = (10.0f32 / (nlev - 1) as f32) as f64;
            if ilevel > 1 {
                let t = ((nlev - ilevel) as f32) as f64;
                jpat = 50 - nint(scale * t);
            }
            if ilevel < -1 {
                let t = ((nlev + ilevel) as f32) as f64;
                jpat = 60 - nint(scale * t);
            }
        }
        jpat
    }

    /// Prepare a label for the semi-log plots (`strng` is 80 characters).
    fn smilab(&self, iverf: i32, iza: i32, mat: i32, mt: i32, izap: i32, mtflg: i32) -> String {
        let _ = mat;
        let mut l1 = 6;
        let str1 = if mt >= 452 && mt <= 456 && mtflg == 0 {
            "[d]n/n"
        } else if mt >= 452 && mt <= 456 && mtflg != 0 {
            "    ]n"
        } else if mt == 251 && mtflg != 0 {
            "    ]m"
        } else if mtflg != 0 && self.mf35 == 5 {
            l1 = 14;
            "Grp-average ]f"
        } else if mtflg == 0 && self.mf35 == 5 {
            "[d]f/f"
        } else if mtflg == 0 && mt == 251 {
            "[d]m/m"
        } else if mtflg != 0 {
            "    ]s"
        } else {
            "[d]s/s"
        };
        let str2 = if mtflg != 0 && self.mf35 == 5 && self.einc > 9.999e4 {
            // l2=34: the whole string with its last blank
            format!(">(<e>#LH>in#HXLX>={} <m>e<v>), ", ffmt::f(self.einc / 1.0e6, 5, 2))
        } else if mtflg != 0 && self.mf35 == 5 && self.einc <= 9.999e4 {
            // l2=35: without the last blank
            format!(">(<e>#LH>in#HXLX>= {} e<v>),", ffmt::e1p(self.einc, 9, 2))
        } else {
            "> vs. <e> for ".to_string()
        };
        let str3 = matmes(iza, mt, iverf);
        let mut strng = format!("{}{}{}", &str1[..l1], str2, str3);
        if self.mfflg != -14 {
        } else if izap == 0 {
            strng.push_str(", MF40");
        } else {
            strng.push_str(&format!(", izap = {}", ffmt::i(izap, 7)));
        }
        let mut b = strng.into_bytes();
        b.resize(80, b' ');
        String::from_utf8_lossy(&b).to_string()
    }

    /// Write a vector or matrix in the boxer format.
    ///
    /// `xa` is the Fortran `xa(nr,nc)`: a view of the caller's array with
    /// `nr` rows (column-major). The routine changes it (`sigfig`).
    fn press(&mut self, c: &mut Ctx, _nscr: i32, nout: i32, xa: &mut RV, nr: i32, nc: i32) {
        let nvmax = 880i32;
        let ncmax = 900i32;
        let eps = 1.0e-10f64;
        let zero = 0.0f64;
        let at = |i: i32, j: i32| (j - 1) * nr + i;

        let ndimx = nr.max(nc) + 1;
        if self.nrow > ndimx || self.ncol > ndimx {
            c.error("press", "storage exceeded.", " ");
        }

        //--output
        if nout == 0 {
            return;
        }
        // set formats
        let (ivft, icft) = setfor(c, self.nvf, self.ncf);
        // initialize
        let mut ndig = self.nvf - 6;
        if self.nvf < 9 {
            ndig = self.nvf - 3;
        }
        let lvmax = ipow(10, self.ncf - 1) - 1;
        let lcmax = ipow(10, self.ncf) - 1;
        let mut i = 0i32;
        let mut istart = 1i32;
        c.repoz(-self.nscr1);
        let mut xval = vec![0.0f64; nvmax as usize + 1];
        let mut icon = vec![0i32; ncmax as usize + 1];
        // ig and icd have no initial value in the Fortran
        let mut ig = 0i32;
        let mut icd = 0i32;
        loop {
            // label 480
            let mut lv = 0i32;
            let mut lc = 0i32;
            let mut ivopt = 1;
            let mut icopt = 1;
            let mut iv = 0i32;
            let mut ic = 0i32;
            let mut nsym = 0;
            if self.ncol == 0 {
                nsym = 1;
            }
            if self.ncol == 0 {
                self.ncol = self.nrow;
            }
            let nrow = self.nrow;
            let ncol = self.ncol;
            let mut xvtest;
            if nrow == ncol {
                ig = self.read_scr_row(c, ncol);
                for j in 1..=ncol {
                    xa[at(2, j)] = sigfig(self.scr[j], ndig, 0);
                }
                xvtest = xa[at(2, 1)];
                if nsym == 1 {
                    xvtest = xa[at(2, i + 1)];
                }
            } else {
                for ii in 1..=nrow {
                    for jj in 1..=ncol {
                        xa[at(ii, jj)] = sigfig(xa[at(ii, jj)], ndig, 0);
                    }
                }
                xvtest = xa[at(istart, 1)];
            }

            //--build xval and icon from a matrix xa(i,j)
            // begin loop over rows
            loop {
                // label 470
                i += 1;
                let mut jlow = 1;
                let im1 = i - 1;
                let mut im1ind = im1;
                let mut iind = i;
                if ncol == nrow {
                    im1ind = 1;
                    iind = 2;
                    if nsym == 1 {
                        jlow = i;
                    }
                    if i != istart {
                        for j in 1..=ncol {
                            xa[at(1, j)] = xa[at(2, j)];
                        }
                        while ig < i {
                            ig = self.read_scr_row(c, ncol);
                        }
                        for j in 1..=ncol {
                            xa[at(iind, j)] = sigfig(self.scr[j], ndig, 0);
                        }
                        // check for symmetry in the matrix
                        if nsym == 1 && xa[at(im1ind, i)] != zero {
                            let crit = (xa[at(im1ind, i)] - xa[at(iind, im1)]) / xa[at(im1ind, i)];
                            let mut test = 1.0f64;
                            test = test / 1000.0;
                            // the Fortran message prints the column ii,
                            // which has no value here (see the plan notes):
                            // the port prints column i
                            let strng = format!(
                                "i{} j{} xa(i,j)={} xa(j,i)={}",
                                ffmt::i(i, 3),
                                ffmt::i(im1, 3),
                                ffmt::e1p(xa[at(im1ind, i)], 12, 4),
                                ffmt::e1p(xa[at(iind, im1)], 12, 4)
                            );
                            if crit.abs() > test {
                                c.error("press", "matrix not symmetric", &strng);
                            }
                            test = 1.0;
                            test = test / 1000000.0;
                            if crit.abs() >= test {
                                c.mess("press", "matrix not symmetric", &strng);
                            }
                        }
                    }
                }
                // label 250
                for j in jlow..=ncol {
                    loop {
                        //--begin pattern-search logic
                        // label 310
                        if ivopt != 0 {
                            let test = eps * xvtest.abs();
                            if (xa[at(iind, j)] - xvtest).abs() <= test && lv != lvmax {
                                // passes repeated-value test
                                lv += 1;
                                icd = 0;
                            } else {
                                // fails test
                                ivopt = 0;
                            }
                        }
                        if icopt != 0 {
                            // test carry-down option
                            let mut xctest = 0.0f64;
                            if i > istart {
                                xctest = xa[at(im1ind, j)];
                            }
                            let test = eps * xctest.abs();
                            if (xa[at(iind, j)] - xctest).abs() <= test && lc != lcmax {
                                // passes carry-down test
                                lc += 1;
                                icd = 1;
                            } else {
                                // fails test
                                icopt = 0;
                            }
                        }
                        if icopt != 0 || ivopt != 0 {
                            break;
                        }

                        //--have found end of data pattern.  store data and
                        //--re-initialize
                        ic += 1;
                        if icd != 0 {
                            // carry-down option
                            icon[ic as usize] = lc;
                        } else {
                            // repeated-value option
                            icon[ic as usize] = -lv;
                            iv += 1;
                            xval[iv as usize] = xvtest;
                        }
                        lv = 0;
                        lc = 0;
                        ivopt = 1;
                        icopt = 1;
                        xvtest = xa[at(iind, j)];
                    }
                }
                // if container is nearly full, discontinue pattern
                // searches, write out the data processed up to this point,
                // and then begin building a new xval and icon array (ie., a
                // new page).
                let mut leng = ncol + 1;
                if nsym == 1 {
                    leng = ncol + 1 - i;
                }
                if iv + leng > nvmax || ic + leng > ncmax {
                    break;
                }
                if i >= nrow {
                    break;
                }
            }
            // store last pattern
            // label 440
            ic += 1;
            if icd != 0 {
                icon[ic as usize] = lc;
            } else {
                icon[ic as usize] = -lv;
                iv += 1;
                xval[iv as usize] = xvtest;
            }
            let nval = iv;
            let ncon = ic;
            let nrowm = nrow - i;
            if nsym == 1 {
                self.ncol = 0;
            }

            //--finished building xval and icon.  write results
            let tail = format!(
                "{}{}{}{}{}{}{}{}{}{}{}",
                ffmt::i(self.mat, 5),
                ffmt::i(self.mt, 4),
                ffmt::i(self.mat1, 5),
                ffmt::i(self.mt1, 4),
                ffmt::i(nval, 4),
                ffmt::i(self.nvf, 3),
                ffmt::i(ncon, 4),
                ffmt::i(self.ncf, 3),
                ffmt::i(nrowm, 4),
                ffmt::i(nrow, 4),
                ffmt::i(self.ncol, 4)
            );
            if istart == 1 {
                let s = format!(
                    "{} {} {}{}",
                    ffmt::i(self.itype, 1),
                    ffmt::a(&self.hlibid, 12),
                    ffmt::a(&self.hdescr, 21),
                    tail
                );
                c.io.write_line(nout, &s);
            }
            if istart > 1 {
                let s = format!("{} {}{}", ffmt::i(self.itype, 1), "-".repeat(34), tail);
                c.io.write_line(nout, &s);
            }
            if nval > 0 {
                write_list(c, nout, ivft, &xval[1..=nval as usize], &[]);
            }
            if ncon > 0 {
                write_list(c, nout, icft, &[], &icon[1..=ncon as usize]);
            }
            if nrowm == 0 {
                break;
            }
            // write new page
            istart = i + 1;
        }
        if self.itype > 2 {
            c.io.so("\n   matrix data written.");
        }
    }

    /// `read(nscr1) ig,(scr(j),j=1,n)`; gives `ig`.
    fn read_scr_row(&mut self, c: &mut Ctx, n: i32) -> i32 {
        let n = n.max(0) as usize;
        let scr = &mut self.scr.0;
        c.io.read_rec_with(self.nscr1.abs(), |r| {
            let ig = r.i();
            r.rs(&mut scr[..n]);
            ig
        })
    }
}

/// `5f8.3`.
fn f5(v: &[f64]) -> String {
    v.iter().map(|x| ffmt::f(*x, 8, 3)).collect()
}

/// `(1p,3e12.4,'/')`.
fn e3(a: f64, b: f64, c: f64) -> String {
    format!("{}{}{}/", ffmt::e1p(a, 12, 4), ffmt::e1p(b, 12, 4), ffmt::e1p(c, 12, 4))
}

/// Index the intensity c on scale xlev.
fn level(c: f64, xlev: &RV, nlev: i32) -> i32 {
    let zero = 0.0f64;
    let mut ilev = 0;
    for i in 1..=nlev {
        ilev = i;
        if c.abs() < xlev[i] {
            break;
        }
    }
    if c < zero {
        ilev = -ilev;
    }
    ilev
}

/// Generate a reaction name in nuclear physics notation (`str3`, 39
/// characters at most).
fn matmes(iza: i32, mt: i32, iverf: i32) -> String {
    let iz = iza / 1000;
    let ia = iza - iz * 1000;
    let lname = elem(iz);
    let liso = if ia > 0 && ia < 10 {
        format!("#EH<{}#HXEX", ffmt::i(ia, 1))
    } else if ia >= 10 && ia < 100 {
        format!("#EH<{}#HXEX", ffmt::i(ia, 2))
    } else if ia >= 100 {
        format!("#EH<{}#HXEX", ffmt::i(ia, 3))
    } else {
        String::new()
    };
    let lmat = if ia == 0 { lname.to_string() } else { format!("{}{}", liso, lname) };
    let (lnamel, ivl, lnamer) = mtno(mt, iverf);
    let lnam = if ivl <= 0 {
        lnamer
    } else if ivl < 10 {
        format!("#L.25H.75<{}#HXLX<)", ffmt::i(ivl, 1))
    } else {
        format!("#L.25H.75<{}#HXLX<)", ffmt::i(ivl, 2))
    };
    let mut s = format!("{}{}{}", lmat, lnamel, lnam);
    s.truncate(39);
    s
}

/// Convert a 'Z' value into a character element name (without its
/// trailing blank).
fn elem(iz: i32) -> &'static str {
    const ENAME: [&str; 103] = [
        "<h>", "<h>e", "<l>i", "<b>e", "<b>", "<c>", "<n>", "<o>", "<f>", "<n>e", "<n>a", "<m>g", "<a>l", "<s>i",
        "<p>", "<s>", "<c>l", "<a>r", "<k>", "<c>a", "<s>c", "<t>i", "<v>", "<c>r", "<m>n", "<f>e", "<c>o", "<n>i",
        "<c>u", "<z>n", "<g>a", "<g>e", "<a>s", "<s>e", "<b>r", "<k>r", "<r>b", "<s>r", "<y>", "<z>r", "<n>b",
        "<m>o", "<t>c", "<r>u", "<r>h", "<p>d", "<a>g", "<c>d", "<i>n", "<s>n", "<s>b", "<t>e", "<i>", "<x>e",
        "<c>s", "<b>a", "<l>a", "<c>e", "<p>r", "<n>d", "<p>m", "<s>m", "<e>u", "<g>d", "<t>b", "<d>y", "<h>o",
        "<e>r", "<t>m", "<y>b", "<l>u", "<h>f", "<t>a", "<w>", "<r>e", "<o>s", "<i>r", "<p>t", "<a>u", "<h>g",
        "<t>l", "<p>b", "<b>i", "<p>o", "<a>t", "<r>n", "<f>r", "<r>a", "<a>c", "<t>h", "<p>a", "<u>", "<n>p",
        "<p>u", "<a>m", "<c>m", "<b>k", "<c>f", "<e>s", "<f>m", "<m>d", "<n>o", "<l>w",
    ];
    ENAME[(iz - 1) as usize]
}

/// Convert an MT-number to a Hollerith name: the left name (its first
/// `inamel` characters), the discrete level number `ivl` and the right
/// name (its first `inamer` characters).
fn mtno(mt: i32, iverf: i32) -> (String, i32, String) {
    const IRA1: [i32; 33] = [
        1, 2, 3, 4, 16, 17, 18, 22, 28, 37, 51, 91, 102, 103, 104, 105, 106, 107, 111, 207, 780, 781, 452, 455, 456,
        25, 24, 32, 33, 41, 112, 115, 116,
    ];
    const IRA2: [usize; 33] = [5, 4, 7, 6, 3, 3, 2, 5, 3, 3, 1, 6, 4, 2, 2, 2, 6, 4, 3, 5, 5, 5, 5, 5, 5, 6, 6, 3, 3, 4, 5, 3, 3];
    const HIRA: [&str; 33] = [
        "tot.)   ", "el.)    ", "nonel.) ", "inel.)  ", "2n)     ", "3n)     ", "f)      ", "n]a<)   ", "np)     ",
        "4n)     ", ")       ", "cont.)  ", "]g<)    ", "p)      ", "d)      ", "t)      ", "<h>e3)  ", "]a<)    ",
        "2p      ", "<h>e)   ", "]a<0)   ", "]a<1)   ", " ]n<)   ", " ]n<)   ", " ]n<)   ", "3n]a<)  ", "2n]a<)  ",
        "nd)     ", "nt)     ", "2np)    ", "p]a<)   ", "pd)     ", "pt)     ",
    ];
    let v5 = iverf > 5;

    //--set the left name of this reaction
    let mut lnamel: String = if mt > 50 && mt < 92 {
        "(n,n".into()
    } else if mt >= 600 && mt < 650 && v5 {
        "(n,p".into()
    } else if mt >= 650 && mt < 700 && v5 {
        "(n,d".into()
    } else if mt >= 700 && mt < 750 && v5 {
        "(n,t".into()
    } else if mt >= 750 && mt < 800 && v5 {
        "(n,h".into()
    } else if mt >= 800 && mt < 850 && v5 {
        "(n,a".into()
    } else if mt == 452 {
        "(total".into()
    } else if mt == 455 {
        "(delayed".into()
    } else if mt == 456 {
        "(prompt".into()
    } else if mt == 251 {
        "(mt".into()
    } else if mt == 261 {
        "(spectr.".into()
    } else {
        "(n,".into()
    };

    //--set the discrete level number
    let mut ivl = -1;
    if mt > 50 && mt < 91 {
        ivl = mt - 50;
    }
    if mt >= 600 && mt < 650 && v5 {
        ivl = mt - 600;
    }
    if mt >= 650 && mt < 700 && v5 {
        ivl = mt - 650;
    }
    if mt >= 700 && mt < 750 && v5 {
        ivl = mt - 700;
    }
    if mt >= 750 && mt < 800 && v5 {
        ivl = mt - 750;
    }
    if mt >= 800 && mt < 850 && v5 {
        ivl = mt - 800;
    }

    //--set the right name of this reaction
    let mut jloc = 11usize;
    let mut idone = false;
    for j in 1..=33usize {
        jloc = j;
        if IRA1[j - 1] == mt || (ivl >= 0 && ivl <= 99 && IRA1[j - 1] == 51) {
            idone = true;
            break;
        }
    }
    if !idone {
        // write(nmeh1(4:6),'(i3)') mt
        lnamel = format!("(mt{}", ffmt::i(mt, 3));
        jloc = 11;
    }
    let lnamer = HIRA[jloc - 1][..IRA2[jloc - 1]].to_string();
    (lnamel, ivl, lnamer)
}

/// Copy nin to the listing (`copyst(nin,nsyso)`): each record as 80
/// characters (`20a4`).
/// The output formats of setfor: (items per record, kind, w, d).
/// Kind 0 is `iw`, 1 is `fw.d`, 2 is `1pEw.d`.
const IFT: [(usize, u8, usize, usize); 14] = [
    (80, 0, 1, 0),
    (40, 0, 2, 0),
    (26, 0, 3, 0),
    (20, 0, 4, 0),
    (16, 0, 5, 0),
    (13, 0, 6, 0),
    (11, 1, 7, 4),
    (10, 1, 8, 5),
    (8, 2, 9, 2),
    (8, 2, 10, 3),
    (7, 2, 11, 4),
    (6, 2, 12, 5),
    (6, 2, 13, 6),
    (5, 2, 14, 7),
];

/// Set the formats for output; gives the 1-based indexes of `IFT`.
fn setfor(c: &mut Ctx, nvf: i32, ncf: i32) -> (usize, usize) {
    if nvf < 7 || nvf > 14 || ncf < 1 || ncf > 6 {
        let strng = format!("nvf (={}) or ncf (={} is illegal.", ffmt::i(nvf, 3), ffmt::i(ncf, 3));
        c.error("setfor", &strng, " ");
    }
    (nvf as usize, ncf as usize)
}

/// `write(nout,ift(k)) (items)`: one of `reals` or `ints` is empty.
fn write_list(c: &mut Ctx, nout: i32, k: usize, reals: &[f64], ints: &[i32]) {
    let (per, kind, w, d) = IFT[k - 1];
    let n = reals.len().max(ints.len());
    let mut s = String::new();
    for m in 0..n {
        // a real item needs a real edit descriptor and the reverse:
        // the Fortran gives a run-time error, which setfor stops here
        let item = match kind {
            0 => {
                if m >= ints.len() {
                    c.error("press", "real item with an integer format", " ");
                }
                ffmt::i(ints[m], w)
            }
            _ => {
                if m >= reals.len() {
                    c.error("press", "integer item with a real format", " ");
                }
                if kind == 1 {
                    ffmt::f(reals[m], w, d)
                } else {
                    ffmt::e1p(reals[m], w, d)
                }
            }
        };
        s.push_str(&item);
        if (m + 1) % per == 0 || m + 1 == n {
            c.io.write_line(nout, &s);
            s.clear();
        }
    }
}

fn copyst(c: &mut Ctx, nin: i32) {
    c.repoz(nin);
    let nun = nin.abs();
    while !c.io.line_eof(nun) {
        let line = c.io.read_line(nun);
        c.io.so(&String::from_utf8_lossy(&ffmt::fieldx(&line, 0, 80)));
    }
}

/// Read `math,mfh,mth` of the next record of ntape.
fn finds_read(c: &mut Ctx, ntape: i32) -> (i32, i32, i32) {
    if ntape >= 0 {
        let line = c.io.read_line(ntape);
        let math = rd_i(&ffmt::fieldx(&line, 66, 4));
        let mfh = rd_i(&ffmt::fieldx(&line, 70, 2));
        let mth = rd_i(&ffmt::fieldx(&line, 72, 3));
        (math, mfh, mth)
    } else {
        c.io.read_rec_with(ntape.abs(), |r| (r.i(), r.i(), r.i()))
    }
}

/// Search through the errorr tape ntape for the desired section.
/// If MF=0, find the first occurrence of that MAT.
/// If MT=0, find the first section of that MAT with the file MF.
fn finds(c: &mut Ctx, mat: i32, mf: i32, mt: i32, ntape: i32) {
    //--initialize
    let mut mat1 = -2;
    let mut mf1 = -2;
    let mut mt1 = -2;
    let mut irew = 0;
    let mut i = 0;

    //--read through ntape
    loop {
        // label 110
        let (math, mfh, mth) = finds_read(c, ntape);
        let mut at160 = math == -1;
        if !at160 {
            if math == 0 || mfh == 0 || mth == 0 {
                continue;
            }
            if mat1 == -2 {
                mat1 = math;
                mf1 = mfh;
                mt1 = mth;
            }
            // label 140
            i += 1;
            if math == mat && (mf == 0 || (mfh == mf && (mth == mt || mt == 0))) {
                break;
            }
            // label 150
            if irew == 0 {
                continue;
            }
            if mat1 != math || mf1 != mfh || mt1 != mth {
                continue;
            }
            at160 = true;
        }
        if at160 {
            // label 160
            if irew > 0 {
                let strng = format!(
                    "mat {} mf {} mt {} not on tape {}",
                    ffmt::i(mat, 4),
                    ffmt::i(mf, 2),
                    ffmt::i(mt, 3),
                    ffmt::i(ntape, 3)
                );
                c.error("finds", &strng, " ");
            }
            irew += 1;
            c.repoz(ntape);
        }
    }

    //--finished
    loop {
        // label 210
        c.skiprz(ntape, -1);
        // check to see we are at beginning of section
        if i > 1 {
            return;
        }
        loop {
            // label 220
            let (math, mfh, mth) = finds_read(c, ntape);
            if math == 1 {
                return;
            }
            if mat == math && (mf == 0 || mfh == mf) {
                // label 260
                if mt == 0 || mth == mt {
                    // label 270
                    i += 1;
                    break;
                }
                continue;
            }
            // label 250
            c.skiprz(ntape, -2);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fio::ListInput;

    fn xlev(v: &[f64]) -> RV {
        let mut r = RV::new(v.len());
        for (i, x) in v.iter().enumerate() {
            r[i as i32 + 1] = *x;
        }
        r
    }

    #[test]
    fn setfor_formats_fit_80_columns() {
        // the boxer formats of setfor: ints 1..6, reals 7..14
        for (k, &(per, kind, w, d)) in IFT.iter().enumerate() {
            assert!(per * w <= 80, "format {}", k + 1);
            assert_eq!(kind == 0, k < 6);
            if kind == 0 {
                assert_eq!(w, k + 1);
                assert_eq!(d, 0);
            }
        }
        assert_eq!(IFT[9], (8, 2, 10, 3)); // (1p8e10.3), nvf = 10
        assert_eq!(IFT[6], (11, 1, 7, 4)); // (11f7.4), nvf = 7
    }

    #[test]
    fn hlibid_starts_as_nul_bytes() {
        // written as is when the first library matrix is null
        let cv = Covr::new();
        assert_eq!(cv.hlibid.as_bytes(), &[0u8; 12]);
    }

    #[test]
    fn level_finds_the_interval_and_sign() {
        let x = xlev(&[0.001, 0.1, 0.2, 0.3, 0.6, 1.001]);
        assert_eq!(level(0.0, &x, 6), 1);
        assert_eq!(level(0.05, &x, 6), 2);
        assert_eq!(level(0.1, &x, 6), 3);
        assert_eq!(level(-0.25, &x, 6), -4);
        assert_eq!(level(1.0, &x, 6), 6);
        // above the last level: the last level
        assert_eq!(level(-5.0, &x, 6), -6);
    }

    #[test]
    fn patlev_color_and_monochrome() {
        let mut cv = Covr::new();
        cv.nlev = 6;
        cv.ndiv = 1;
        cv.icolor = 1;
        // scale = 10/5 = 2
        assert_eq!(cv.patlev(1), 0);
        assert_eq!(cv.patlev(-1), 0);
        assert_eq!(cv.patlev(6), 50);
        assert_eq!(cv.patlev(2), 42);
        assert_eq!(cv.patlev(-6), 60);
        assert_eq!(cv.patlev(-2), 52);
        cv.icolor = 0;
        assert_eq!(cv.patlev(6), 20);
        assert_eq!(cv.patlev(2), 12);
        assert_eq!(cv.patlev(-3), 34);
        // nlev 7 (ndiv 1): scale is 10./6 in single precision
        cv.icolor = 1;
        cv.nlev = 7;
        let scale = (10.0f32 / 6.0f32) as f64;
        assert_eq!(cv.patlev(4), 50 - nint(scale * 3.0));
    }

    #[test]
    fn mtno_names() {
        assert_eq!(mtno(1, 7), ("(n,".to_string(), -1, "tot.)".to_string()));
        assert_eq!(mtno(102, 7), ("(n,".to_string(), -1, "]g<)".to_string()));
        assert_eq!(mtno(51, 7), ("(n,n".to_string(), 1, ")".to_string()));
        assert_eq!(mtno(91, 7), ("(n,n".to_string(), -1, "cont.)".to_string()));
        assert_eq!(mtno(452, 7), ("(total".to_string(), -1, " ]n<)".to_string()));
        // 251 is not in the table: the "(mt" name gets the number
        assert_eq!(mtno(251, 7), ("(mt251".to_string(), -1, ")".to_string()));
        // (n,p) levels only for ENDF-6 and later
        assert_eq!(mtno(601, 7), ("(n,p".to_string(), 1, ")".to_string()));
        assert_eq!(mtno(601, 5), ("(mt601".to_string(), -1, ")".to_string()));
        // an MT that is not in the table
        assert_eq!(mtno(999, 7), ("(mt999".to_string(), -1, ")".to_string()));
    }

    #[test]
    fn matmes_labels() {
        assert_eq!(elem(26), "<f>e");
        assert_eq!(elem(92), "<u>");
        assert_eq!(matmes(26056, 102, 7), "#EH<56#HXEX<f>e(n,]g<)");
        assert_eq!(matmes(92235, 18, 7), "#EH<235#HXEX<u>(n,f)");
        assert_eq!(matmes(6000, 2, 7), "<c>(n,el.)");
        assert_eq!(matmes(1001, 51, 7), "#EH<1#HXEX<h>(n,n#L.25H.75<1#HXLX<)");
        assert_eq!(matmes(1001, 62, 7), "#EH<1#HXEX<h>(n,n#L.25H.75<12#HXLX<)");
    }

    #[test]
    fn smilab_is_80_characters() {
        let mut cv = Covr::new();
        cv.mf35 = 3;
        cv.mfflg = -11;
        let s = cv.smilab(7, 26056, 2600, 102, 0, 0);
        assert_eq!(s.len(), 80);
        assert_eq!(s.trim_end(), "[d]s/s> vs. <e> for #EH<56#HXEX<f>e(n,]g<)");
        let s = cv.smilab(7, 26056, 2600, 102, 0, 1);
        assert_eq!(s.trim_end(), "    ]s> vs. <e> for #EH<56#HXEX<f>e(n,]g<)");
        cv.mfflg = -14;
        let s = cv.smilab(7, 26056, 2600, 251, 0, 1);
        assert_eq!(s.trim_end(), "    ]m> vs. <e> for #EH<56#HXEX<f>e(mt251), MF40");
        let s = cv.smilab(7, 26056, 2600, 251, 1, 0);
        assert_eq!(s.trim_end(), "[d]m/m> vs. <e> for #EH<56#HXEX<f>e(mt251), izap =       1");
        cv.mfflg = -12;
        cv.mf35 = 5;
        cv.einc = 2.0e6;
        let s = cv.smilab(7, 92235, 9228, 18, 0, 1);
        assert_eq!(s.trim_end(), "Grp-average ]f>(<e>#LH>in#HXLX>= 2.00 <m>e<v>), #EH<235#HXEX<u>(n,f)");
        cv.einc = 5.0e3;
        let s = cv.smilab(7, 92235, 9228, 18, 0, 1);
        assert_eq!(s.trim_end(), "Grp-average ]f>(<e>#LH>in#HXLX>=  5.00E+03 e<v>),#EH<235#HXEX<u>(n,f)");
    }

    #[test]
    fn read_dyn_count_from_first_value() {
        let mut inp = ListInput::new(b"3 .1 .5 1. 7/\n4 .2/\n".to_vec());
        let read = |inp: &mut ListInput| {
            inp.read_dyn(|o| {
                if o.is_empty() {
                    Some(Kind::Int)
                } else if (o.len() as i32) <= geti(&o[0], 0) {
                    Some(Kind::Real)
                } else {
                    None
                }
            })
        };
        let v = read(&mut inp);
        assert_eq!(v.len(), 4);
        assert_eq!(geti(&v[0], 0), 3);
        assert_eq!(getr(&v[3], 0.0), 1.0);
        // a slash ends the list early
        let v = read(&mut inp);
        assert_eq!(v.len(), 2);
        assert_eq!(getr(&v[1], 0.0), 0.2);
    }
}

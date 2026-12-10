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
use crate::fio::{Kind, RecW, Val};
use crate::fmath::{log10, nint, powi, sqrt};

const NCASEMX: i32 = 100;
const NLEVMX: usize = 9;
/// Extra words past the Fortran array sizes (a Fortran read can write past
/// the end of a small buffer).
const SLACK: usize = 4096;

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
            hlibid: " ".repeat(12),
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
                            let xa = std::mem::replace(&mut self.x, RV::new(0));
                            self.press(c, 0, nout, &xa, nrow, ncol);
                            self.x = xa;
                        }
                        self.nrow = self.ixmax;
                        if self.mat1 == self.mat && self.mt1 == self.mt {
                            self.itype = 1;
                            let (nout, ixmax) = (self.nout, self.ixmax);
                            let xa = std::mem::replace(&mut self.xx, RV::new(0));
                            self.press(c, 0, nout, &xa, ixmax, 1);
                            self.xx = xa;
                            self.itype = 2;
                            let xa = std::mem::replace(&mut self.rsdx, RV::new(0));
                            self.press(c, 0, nout, &xa, ixmax, 1);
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
                        let xa = std::mem::replace(&mut self.cf, RV::new(0));
                        self.press(c, 0, nout, &xa, 2, ixmax);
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
    fn plotit(&mut self, c: &mut Ctx, _xig: &mut RV, _yig: &mut RV, _ixn: i32, _ne: i32, _izap: i32) {
        c.error("covr", "plotit is not ported yet", " ");
    }

    /// Write a vector or matrix in the boxer format.
    fn press(&mut self, c: &mut Ctx, _nscr: i32, _nout: i32, _xa: &RV, _nr: i32, _nc: i32) {
        c.error("covr", "press is not ported yet", " ");
    }
}

/// Copy nin to the listing (`copyst(nin,nsyso)`): each record as 80
/// characters (`20a4`).
fn copyst(c: &mut Ctx, nin: i32) {
    c.repoz(nin);
    let nun = nin.abs();
    while !c.io.line_eof(nun) {
        let line = c.io.read_line(nun);
        let mut b = line.clone();
        b.resize(80, b' ');
        b.truncate(80);
        c.io.so(&String::from_utf8_lossy(&b));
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

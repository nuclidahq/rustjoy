//! ERRORR: multigroup covariance matrices from the ENDF covariance files,
//! ported from NJOY2016 `errorr.f90` (module errorm).
//!
//! The routines keep the Fortran structure and 1-based indices. The module
//! variables of `errorm` (which keep their values from one ERRORR run to
//! the next, as in the Fortran) are the fields of `Errorr`.
//!
//! The port is done in steps (see `docs/ERRORR_PLAN.md`). A routine that is
//! not ported yet stops the run with an error message (`not_ported`).

#![allow(clippy::too_many_lines)]
#![allow(clippy::too_many_arguments)]
#![allow(clippy::collapsible_if)]
#![allow(clippy::collapsible_else_if)]
#![allow(clippy::assign_op_pattern)]

use crate::endf::{rd_i, Ctx};
use crate::farr::{unpack_text, IV, R3, RM, RV};
use crate::ffmt;
use crate::fio::{Kind, Val};
use crate::fmath::{nint, sqrt};
use crate::samm::Samm;
use crate::util::physics::{AMASSN, AMU, EV, HBAR};
use crate::util::sigfig;

const NENIMX: usize = 5000;
const NMTMAX: usize = 150;
const NKMAX: usize = 50;
const NASMAX: usize = 5;
const NDIG: i32 = 6;
const MAXA: i32 = 50000;
/// Extra words past the Fortran array sizes (some Fortran reads write past
/// the end of a small buffer; see the plan notes).
const SLACK: usize = 4096;

mod covcal;
mod covout;
mod gendf;
mod grid;
mod grpav;
mod mf3435;
mod mf32;
mod resfun;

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

/// Module variables of `errorm`.
pub struct Errorr {
    /// The SAMMY state. NJOY2016 has one `samm` module for the whole
    /// program: the deck puts its shared copy here while ERRORR runs.
    pub samm: Samm,

    // user input quantities
    nendf: i32,
    npend: i32,
    nout: i32,
    nin: i32,
    ngout: i32,
    nstan: i32,
    ngoutu: i32,
    nscr5: i32,
    matd: i32,
    ign: i32,
    iprint: i32,
    irelco: i32,
    iread: i32,
    mfcov: i32,
    irespr: i32,
    legord: i32,
    ifissp: i32,
    tempin: f64,
    nitape: i32,
    notape: i32,

    // weight function
    iwt: i32,
    mwtf: i32,
    eb: f64,
    tb: f64,
    ec: f64,
    tc: f64,
    wght: RV,

    // group structure
    egn: RV,

    imode: i32,
    mf32: i32,
    mf33: i32,
    nga: i32,
    ltt4: i32,
    eltt4: f64,
    emaxx: f64,

    // fission spectrum processing
    eclo: f64,
    echi: f64,
    efmean: f64,
    mffis: i32,
    igflag: i32,
    ncove: i32,
    ncovl: i32,
    nendf2: i32,

    // scattering radius uncertainty
    dap: f64,
    isru: i32,

    eni: RV,

    nlump: i32,
    lump: IV,
    iga: IV,

    nmt: i32,
    nmt1: i32,
    mats: [i32; NMTMAX + 1],
    mts: [i32; NMTMAX + 1],

    nek: i32,
    ek: [f64; NKMAX + 2],

    nas: i32,
    matb: [i32; NASMAX + 1],
    mtb: [i32; NASMAX + 1],
    matc: [i32; NASMAX + 1],
    mtc: [i32; NASMAX + 1],

    akxy: R3,

    cwaven: f64,

    nmtres: i32,
    mmtres: [i32; 11],

    // high speed options
    eskip1: f64,
    eskip2: f64,
    eskip3: f64,
    eskip4: f64,

    // scratch units
    nscr1: i32,
    nscr2: i32,
    nscr3: i32,

    nscr4: i32,
    nscr6: i32,

    // union-grid flux, cross section and covariance row (covcal)
    flx: RV,
    sig: RV,
    cov: RV,
    // resonance range limits and flags (stand, resprp, resprx)
    elr: f64,
    ehr: f64,
    nis: i32,
    ifresr: i32,
    ifunrs: i32,
    nresg: i32,

    // MF34: multigroup Legendre coefficients on the union grid (grpav4,
    // musigc) and the cm-to-lab transformation (egtlgc)
    plele: RM,
    u1lele: [f64; 11],
    // saved locals of egtlgc, and the module arrays nbt and jnt
    lg_nsig: i32,
    lg_intl: i32,
    lg_nnr: i32,
    lg_ne: i32,
    lg_nne: i32,
    lg_nl1: i32,
    lg_nl2: i32,
    lg_e1: f64,
    lg_e2: f64,
    lg_al1: [f64; 65],
    lg_al2: [f64; 65],
    lg_nbt: [i32; 21],
    lg_jnt: [i32; 21],
    // alsigc local `mfinit` (initial value 0, so saved)
    al_mfinit: i32,

    // groups and union grid
    ngn: i32,
    nunion: i32,
    un: RV,
    neni: i32,

    // analytic weight function
    ab: f64,
    ac: f64,

    za: f64,
    awr: f64,
    mfd: i32,
    mtd: i32,
    nsigz: i32,
    sigz: [f64; 11],
    mzap: [i32; NMTMAX + 1],
    lfs: i32,
    lct4: i32,
    lct34: i32,
    ltt34: i32,
    ety1: f64,
    ety2: f64,

    // lumped reactions (`nlmt` has the initial value 50 and lumpmt can
    // change it)
    nlmt: i32,
    lmt: IV,

    // saved locals of egtwtf
    wt_ip: i32,
    wt_ir: i32,
    wt_ipl: i32,
    wt_step: f64,
    // saved local of egtflx
    fx_atot: RV,
    // saved locals of egtsig
    sg_nsig: i32,
    sg_asig: RV,
    // saved locals of epanel (idisc, idiscf and elast have the initial
    // value 0)
    ep_enext: f64,
    ep_flst: [[f64; 11]; 11],
    ep_slst: [f64; 11],
    ep_idisc: i32,
    ep_idiscf: i32,
    ep_elast: f64,
    // colaps local `nz` (initial value 1, so saved)
    cl_nz: i32,
    // saved locals of rdsig
    rs_matd: i32,
    rs_mfrd: i32,
    rs_matlst: i32,
    // saved locals of rdgout (`mtsig` has the initial value 0; `mtsig0` is
    // not saved in the Fortran, but it is kept here, see the plan notes)
    rg_mtlast: i32,
    rg_ngt: i32,
    rg_iz: i32,
    rg_mtsig: i32,
    rg_mtsig0: [i32; 101],

    // MF32 (resonance parameter) module variables
    dap3: [f64; 6],
    isr: i32,
    nj: i32,
    lfw: i32,
    nls: i32,
    lrf: i32,
    nro: i32,
    naps: i32,
    nsrs: i32,
    nvs1: i32,
    mpar: i32,
    npar: i32,
    il2: i32,
    il3: i32,
    nrb: i32,
    lru: i32,
    nlrs: i32,
    lcomp: i32,
    nls1: i32,
    lptr: i32,
    isrr: i32,
    ier: i32,
    ll: i32,
    nlspepi: [i32; 21],
    ap: f64,
    arat: f64,
    ra: f64,
    spifac: f64,
    abn: f64,
    ehg: f64,
    elg: f64,
    spi: f64,
    ral: f64,
    apl: f64,
    ajmin: f64,
    gj: [f64; 11],
    diff: f64,
    cff: RV,
    cfg: RV,
    cgg: RV,
    cee: RV,
    cef: RV,
    ceg: RV,
    ctt: RV,
    ufg: RV,
    uef: RV,
    ueg: RV,
    uff: RV,
    ugg: RV,
    uee: RV,
    utt: RV,

    // errorr locals that keep their value (no initial value in the
    // Fortran; the value of the last run is kept here)
    ii: i32,
    ii1: i32,
    ii2: i32,
    ii3: i32,
    ii4: i32,
    neki: i32,
}

impl Default for Errorr {
    fn default() -> Self {
        Errorr {
            samm: Samm::default(),
            nendf: 0,
            npend: 0,
            nout: 0,
            nin: 0,
            ngout: 0,
            nstan: 0,
            ngoutu: 0,
            nscr5: 0,
            matd: 0,
            ign: 0,
            iprint: 0,
            irelco: 0,
            iread: 0,
            mfcov: 0,
            irespr: 0,
            legord: 0,
            ifissp: 0,
            tempin: 0.0,
            nitape: 0,
            notape: 0,
            iwt: 0,
            mwtf: 0,
            eb: 0.0,
            tb: 0.0,
            ec: 0.0,
            tc: 0.0,
            wght: RV::new(0),
            egn: RV::new(0),
            imode: 0,
            mf32: 0,
            mf33: 0,
            nga: 0,
            ltt4: 0,
            eltt4: 0.0,
            emaxx: 0.0,
            eclo: 0.0,
            echi: 0.0,
            efmean: 0.0,
            mffis: 0,
            igflag: 0,
            ncove: 0,
            ncovl: 0,
            nendf2: 0,
            dap: 0.0,
            isru: 0,
            eni: RV::new(0),
            nlump: 0,
            lump: IV::new(0),
            iga: IV::new(0),
            nmt: 0,
            nmt1: 0,
            mats: [0; NMTMAX + 1],
            mts: [0; NMTMAX + 1],
            nek: 0,
            ek: [0.0; NKMAX + 2],
            nas: 0,
            matb: [0; NASMAX + 1],
            mtb: [0; NASMAX + 1],
            matc: [0; NASMAX + 1],
            mtc: [0; NASMAX + 1],
            akxy: R3::empty(),
            cwaven: 0.0,
            nmtres: 0,
            mmtres: [0; 11],
            eskip1: 0.0,
            eskip2: 0.0,
            eskip3: 0.0,
            eskip4: 0.0,
            nscr1: 0,
            nscr2: 0,
            nscr3: 0,
            nscr4: 0,
            nscr6: 0,
            flx: RV::new(0),
            sig: RV::new(0),
            cov: RV::new(0),
            elr: 0.0,
            ehr: 0.0,
            nis: 0,
            ifresr: 0,
            ifunrs: 0,
            nresg: 0,
            plele: RM::default(),
            u1lele: [0.0; 11],
            lg_nsig: 0,
            lg_intl: 0,
            lg_nnr: 0,
            lg_ne: 0,
            lg_nne: 0,
            lg_nl1: 0,
            lg_nl2: 0,
            lg_e1: 0.0,
            lg_e2: 0.0,
            lg_al1: [0.0; 65],
            lg_al2: [0.0; 65],
            lg_nbt: [0; 21],
            lg_jnt: [0; 21],
            al_mfinit: 0,
            ngn: 0,
            nunion: 0,
            un: RV::new(0),
            neni: 0,
            ab: 0.0,
            ac: 0.0,
            za: 0.0,
            awr: 0.0,
            mfd: 0,
            mtd: 0,
            nsigz: 0,
            sigz: [0.0; 11],
            mzap: [0; NMTMAX + 1],
            lfs: 0,
            lct4: 0,
            lct34: 0,
            ltt34: 0,
            ety1: 0.0,
            ety2: 0.0,
            nlmt: 50,
            lmt: IV::new(0),
            wt_ip: 0,
            wt_ir: 0,
            wt_ipl: 0,
            wt_step: 0.0,
            fx_atot: RV::new(0),
            sg_nsig: 0,
            sg_asig: RV::new(0),
            ep_enext: 0.0,
            ep_flst: [[0.0; 11]; 11],
            ep_slst: [0.0; 11],
            ep_idisc: 0,
            ep_idiscf: 0,
            ep_elast: 0.0,
            cl_nz: 1,
            rs_matd: 0,
            rs_mfrd: 0,
            rs_matlst: 0,
            rg_mtlast: 0,
            rg_ngt: 0,
            rg_iz: 0,
            rg_mtsig: 0,
            rg_mtsig0: [0; 101],

            dap3: [0.0; 6],
            isr: 0,
            nj: 0,
            lfw: 0,
            nls: 0,
            lrf: 0,
            nro: 0,
            naps: 0,
            nsrs: 0,
            nvs1: 0,
            mpar: 0,
            npar: 0,
            il2: 0,
            il3: 0,
            nrb: 0,
            lru: 0,
            nlrs: 0,
            lcomp: 0,
            nls1: 0,
            lptr: 0,
            isrr: 0,
            ier: 0,
            ll: 0,
            nlspepi: [0; 21],
            ap: 0.0,
            arat: 0.0,
            ra: 0.0,
            spifac: 0.0,
            abn: 0.0,
            ehg: 0.0,
            elg: 0.0,
            spi: 0.0,
            ral: 0.0,
            apl: 0.0,
            ajmin: 0.0,
            gj: [0.0; 11],
            diff: 0.0,
            cff: RV::default(),
            cfg: RV::default(),
            cgg: RV::default(),
            cee: RV::default(),
            cef: RV::default(),
            ceg: RV::default(),
            ctt: RV::default(),
            ufg: RV::default(),
            uef: RV::default(),
            ueg: RV::default(),
            uff: RV::default(),
            ugg: RV::default(),
            uee: RV::default(),
            utt: RV::default(),
            ii: 0,
            ii1: 0,
            ii2: 0,
            ii3: 0,
            ii4: 0,
            neki: 0,
        }
    }
}

/// `write(nsyso,'(7x,10i7)') v`: 10 values on a line.
fn lines_7x_10i7(v: &[i32]) -> String {
    let mut s = String::new();
    for (k, x) in v.iter().enumerate() {
        if k % 10 == 0 {
            if k > 0 {
                s.push('\n');
            }
            s.push_str("       ");
        }
        s.push_str(&ffmt::i(*x, 7));
    }
    s
}

/// `write(nsyso,'(2x,i3,'' -'',10f7.1/(5x,'' -'',10f7.1))') mt,v`.
/// When the values fill the first line exactly, gfortran goes on to the
/// `/` and the text `     -` before it stops at the next `f7.1`.
fn akxy_row(mt: i32, v: &[f64]) -> String {
    let mut s = format!("  {} -", ffmt::i(mt, 3));
    for (k, x) in v.iter().enumerate() {
        if k >= 10 && k % 10 == 0 {
            s.push_str("\n      -");
        }
        s.push_str(&ffmt::f(*x, 7, 1));
    }
    if v.len() == 10 {
        s.push_str("\n      -");
    }
    s
}

impl Errorr {
    pub fn new() -> Self {
        Self::default()
    }

    /// A routine that is not ported yet: stop with an error.
    fn not_ported(&self, c: &mut Ctx, name: &str) -> ! {
        c.error("errorr", &format!("{} is not ported yet", name), " ");
    }

    /// Produce cross section covariances from error files in ENDF format.
    pub fn errorr(&mut self, c: &mut Ctx) {
        let (mut nb, mut nw) = (0i32, 0i32);
        let mut b = RV::new(17 + 4096);
        let eps = 1.0e-9f64;
        let small = 1.0e-10f64;
        let big = 1.0e10f64;
        let elo = 1.0e-5f64;
        let zero = 0.0f64;

        //--set samrml options
        self.samm.want_partial_derivs = true;
        self.samm.want_angular_dist = false;
        self.samm.want_samrml_bw = false;
        self.samm.want_samrml_rm = false;

        self.cwaven = sqrt(2.0 * AMASSN * AMU * EV) * 1.0e-12 / HBAR;

        //--read user input and write header.
        self.imode = -1;
        self.iread = 0;
        self.mfcov = 33;
        self.iwt = 0;
        self.nas = 0;
        self.eclo = 1.0e-5;
        self.echi = 2.0e7;
        self.efmean = 2.0e6;
        self.mffis = 0;
        self.igflag = 0;
        self.ncove = 0;
        self.ncovl = 0;
        let time = c.timer();
        c.io.so(&format!(
            "\n errorr...produce cross section covariances{}{}s",
            " ".repeat(26),
            ffmt::f(time, 8, 1)
        ));
        c.io.se(&format!("\n errorr...{}{}s", " ".repeat(59), ffmt::f(time, 8, 1)));
        self.ngout = 0;
        self.nout = 0;
        self.nin = 0;
        self.nstan = 0;
        self.nscr5 = 0;
        let v = c.io.input.read(&[Kind::Int; 6]);
        self.nendf = geti(&v[0], self.nendf);
        self.npend = geti(&v[1], self.npend);
        self.ngout = geti(&v[2], self.ngout);
        self.nout = geti(&v[3], self.nout);
        self.nin = geti(&v[4], self.nin);
        self.nstan = geti(&v[5], self.nstan);
        self.ngoutu = self.ngout;

        if self.nendf == 999 {
            let v = c.io.input.read(&[Kind::Int; 2]);
            self.nitape = geti(&v[0], self.nitape);
            self.notape = geti(&v[1], self.notape);
            let mut iadd = 0usize;
            let mut iaddmt = [0i32; 6];
            loop {
                let v = c.io.input.read(&[Kind::Int]);
                self.ii = geti(&v[0], self.ii);
                if self.ii != 0 {
                    iadd += 1;
                    if iadd > 5 {
                        c.error("errorr", "errorr in 999 option", " ");
                    }
                    iaddmt[iadd] = self.ii;
                } else {
                    covadd(c, iadd, &iaddmt, self.nitape, self.notape);
                    c.closz(self.nitape);
                    c.closz(self.notape);
                    return;
                }
            }
        }

        if self.nendf == self.nstan {
            c.error("errorr", "nstan should be different from nendf", "");
        }

        c.openz(self.nendf, 0);
        c.openz(self.npend, 0);
        c.openz(self.ngout, 0);
        c.openz(self.nout, 1);
        c.openz(self.nin, 0);
        c.openz(self.nstan, 0);
        c.repoz(self.nendf);
        c.tpidio(self.nendf, 0, 0, &mut b.at(1), &mut nb, &mut nw);
        c.contio(self.nendf, 0, 0, &mut b.at(1), &mut nb, &mut nw);
        c.contio(self.nendf, 0, 0, &mut b.at(1), &mut nb, &mut nw);
        self.emaxx = 2.0e7;
        if c.n1h != 0 && c.n2h == 0 {
            c.iverf = 4;
            self.emaxx = 1.5e7;
        } else if c.n2h == 0 {
            c.iverf = 5;
        } else {
            c.iverf = 6;
            c.contio(self.nendf, 0, 0, &mut b.at(1), &mut nb, &mut nw);
            if c.c2h > zero {
                self.emaxx = c.c2h;
            }
        }
        self.nmt = 0;
        self.nmt1 = 0;
        self.ign = 1;
        self.iwt = 6;
        self.iprint = 1;
        self.irelco = 1;
        self.mwtf = 0;
        let v = c.io.input.read(&[Kind::Int; 5]);
        self.matd = geti(&v[0], self.matd);
        self.ign = geti(&v[1], self.ign);
        self.iwt = geti(&v[2], self.iwt);
        self.iprint = geti(&v[3], self.iprint);
        self.irelco = geti(&v[4], self.irelco);
        if self.iwt <= 0 {
            c.mess("errorj", "input weighting function not supported", "switching to default, iwt=6");
            self.iwt = 6;
        }
        if self.ign == 19 {
            c.mess("errorr", "neutron group structure option 19 has been ", "changed, you may want to use -1 instead");
            self.iwt = 6;
        }
        let mut mprint = 0i32;
        self.tempin = 300.0;
        let v = c.io.input.read(&[Kind::Int, Kind::Real]);
        mprint = geti(&v[0], mprint);
        self.tempin = getr(&v[1], self.tempin);
        self.eni = RV::new(NENIMX + 1);
        c.io.so(&format!(
            "\n unit for endf tape ................... {}\n unit for pendf tape .................. {}\n unit for input gendf tape ............ {}\n unit for output covariance tape ...... {}\n unit for input covariance tape ....... {}\n unit for ratio-to-standard tape ...... {}",
            ffmt::i(self.nendf, 10),
            ffmt::i(self.npend, 10),
            ffmt::i(self.ngoutu, 10),
            ffmt::i(self.nout, 10),
            ffmt::i(self.nin, 10),
            ffmt::i(self.nstan, 10)
        ));
        c.io.so(&format!(
            " material to be processed ............. {}\n neutron group option ................. {}\n weight function option ............... {}\n print option (0 min, 1 max) .......... {}\n rel. cov. option (0 abs, 1 rel) ...... {}",
            ffmt::i(self.matd, 10),
            ffmt::i(self.ign, 10),
            ffmt::i(self.iwt, 10),
            ffmt::i(self.iprint, 10),
            ffmt::i(self.irelco, 10)
        ));
        c.io.so(&format!(" group av. print option (0 min, 1 max)  {}", ffmt::i(mprint, 10)));
        if self.tempin == 0.0 {
            c.io.so(&format!(" temperature .......................... {}zero", " ".repeat(6)));
        }
        if self.tempin != 0.0 {
            c.io.so(&format!(" temperature .......................... {}", ffmt::f(self.tempin, 10, 1)));
        }
        if c.iverf != 4 {
            self.iread = 0;
            self.mfcov = 33;
            self.irespr = 1;
            self.legord = 1;
            self.ifissp = -1000;
            self.isru = 0;
            self.dap = 0.0;
            let v = c.io.input.read(&[Kind::Int, Kind::Int, Kind::Int, Kind::Int, Kind::Int, Kind::Real, Kind::Real]);
            self.iread = geti(&v[0], self.iread);
            self.mfcov = geti(&v[1], self.mfcov);
            self.irespr = geti(&v[2], self.irespr);
            self.legord = geti(&v[3], self.legord);
            self.ifissp = geti(&v[4], self.ifissp);
            self.efmean = getr(&v[5], self.efmean);
            self.dap = getr(&v[6], self.dap);
            if self.mfcov == 35 && self.ifissp == -1000 {
                self.ifissp = -1;
            }
            if self.mfcov == 34 && self.ifissp == -1000 {
                self.ifissp = 1;
            }

            //--only allow legord=1 at this time
            if self.mfcov == 34 && self.legord < 0 {
                c.error("errorr", "Legendre order l for mf34 cannot be less than zero", " ");
            }
            if self.mfcov == 34 && self.ifissp < 0 {
                c.error("errorr", "Legendre order l1 for mf34 cannot be less than zero", " ");
            }

            //--input check for legal and/or consistent options
            if self.iread < 0 || self.iread > 2 {
                let strng = format!("illegal iread={}", ffmt::i(self.iread, 3));
                c.error("errorr", &strng, " ");
            }

            if self.mfcov == 33 && self.dap != 0.0 {
                self.isru = 1;
            }

            if (self.mfcov == 31 || self.mfcov == 35 || self.mfcov == 40) && self.ngout == 0 {
                let strng = format!(" ngout must be nonzero when mfcov ={}", ffmt::i(self.mfcov, 2));
                c.error("errorr", &strng, " ");
            }

            //--for mf35 processing, check for spectrum data on the
            //--gendf tape, check for covariance matrix data on
            //--the endf tape and make a copy of this mat on nendf2.
            if self.mfcov == 35 {
                self.mf35_setup(c, &mut b);
            }

            //--high speed test options
            self.eskip1 = 1.00002e0;
            self.eskip2 = 1.0003e0;
            self.eskip3 = 1.005e0;
            self.eskip4 = 1.05e0;
            if self.mfcov == -33 {
                self.eskip1 = 1.0002e0;
                self.eskip2 = 1.0003e0;
                self.eskip3 = 1.005e0;
                self.mfcov = 33;
            }
            if self.mfcov == 333 {
                self.eskip1 = 1.002e0;
                self.eskip2 = 1.003e0;
                self.eskip3 = 1.005e0;
                self.mfcov = 33;
            }

            c.io.so(&format!(
                " read option (0 calc, 1 read, 2 combo)  {}\n endf covariance file to be processed . {}",
                ffmt::i(self.iread, 10),
                ffmt::i(self.mfcov, 10)
            ));
            if self.mfcov == 33 {
                c.io.so(&format!(" irespr processing option for mf=33 ... {}", ffmt::i(self.irespr, 10)));
            }
            if self.isru != 0 {
                c.io.so(&format!(" user dap for scat radius unc override {}", ffmt::f(self.dap, 11, 4)));
            }
            if self.mfcov == 34 {
                c.io.so(&format!(" legendre order l for mf=34 ........... {}", ffmt::i(self.legord, 10)));
                c.io.so(&format!(" legendre order l1 for mf=34 .......... {}", ffmt::i(self.ifissp, 10)));
            }
            if self.mfcov == 35 {
                c.io.so(&format!(
                    " igflag ............................... {}\n ifissp ............................... {}\n efmean ...............................{}",
                    ffmt::i(self.igflag, 10),
                    ffmt::i(self.ifissp, 10),
                    ffmt::e1p(self.efmean, 11, 4)
                ));
                c.io.so(&format!(
                    " covariance matrix energy range .......{} to{} eV",
                    ffmt::e1p(self.eclo, 11, 4),
                    ffmt::e1p(self.echi, 11, 4)
                ));
            }

            if self.mfcov != 31 && self.mfcov != 33 && self.mfcov != 34 && self.mfcov != 35 && self.mfcov != 40 {
                let strng = format!("not coded for mfcov={}", ffmt::i(self.mfcov, 3));
                c.error("errorr", &strng, " ");
            }
            c.io.so(&format!("\n using endf-{} format", ffmt::i(c.iverf, 1)));
        }

        //--read covariance reaction types from end/b dictionary
        //--and set file 32 flag
        self.nscr2 = 0;
        let mut nwi = 40000i32;
        let mut dict = RV::new(nwi as usize + 1);
        c.repoz(self.nendf);
        c.tpidio(self.nendf, 0, 0, &mut dict.at(1), &mut nb, &mut nw);
        c.findf(self.matd, 1, 451, self.nendf);
        c.contio(self.nendf, 0, 0, &mut dict.at(1), &mut nb, &mut nw);
        let mut nx = nint(dict[6]);
        if c.iverf > 4 {
            c.contio(self.nendf, 0, 0, &mut dict.at(1), &mut nb, &mut nw);
        }
        if c.iverf > 5 {
            c.contio(self.nendf, 0, 0, &mut dict.at(1), &mut nb, &mut nw);
        }
        c.hdatio(self.nendf, 0, 0, &mut dict.at(1), &mut nb, &mut nw);
        if c.iverf > 4 {
            nx = nint(dict[6]);
        }
        let mut rd = [0.0f64; 17];
        for i in 1..=17 {
            rd[i - 1] = dict[6 + i as i32];
        }
        let id = unpack_text(&rd);
        while nb != 0 {
            c.moreio(self.nendf, 0, 0, &mut dict.at(1), &mut nb, &mut nw);
        }
        let ndictm = 6 * nx;
        if ndictm > nwi {
            c.error("errorr", "not enough space for endf dictionary", " ");
        }
        nw = nx;
        c.dictio(self.nendf, 0, 0, &mut dict.at(1), &mut nb, &mut nw);
        self.nmt = 0;
        self.mf32 = 0;
        self.mf33 = 0;
        self.nga = 0;
        nwi = 200;
        if self.ngout == 0 || self.mfcov == 34 {
            self.iga = IV::new(nwi as usize + 1);
        }
        self.nlump = 0;
        let nlmt = self.nlmt;
        let nwl = nlmt * 2;
        self.lump = IV::new(nwl as usize + 1);
        let mut icov = 0;
        for ix in 1..=nx {
            let l = 6 * ix - 3;
            let mf = nint(dict[l]);
            if mf == 32 {
                self.mf32 = 1;
            }
            if mf == 33 {
                self.mf33 = 1;
            }
            let mt = nint(dict[l + 1]);

            //--check dictionary for required files
            let mfcov = self.mfcov;
            if mfcov == 30 && (30..=33).contains(&mf) {
                icov += 1;
            }
            if mfcov == 31 && mf == 31 {
                icov += 1;
            }
            if mfcov == 33 && (mf == 32 || mf == 33) {
                icov += 1;
            }
            if mfcov == 34 && mf == 34 {
                icov += 1;
            }
            if mfcov == 35 && mf == 35 {
                icov += 1;
            }
            if mfcov == 40 && mf == 40 {
                icov += 1;
            }
            if mf == mfcov {
                if mt == 850 || (mt > 870 && mt < 875) || mt > 891 {
                    let strng = format!("ignoring unknown mt = {}", ffmt::i(mt, 5));
                    c.mess("errorr", &strng, "");
                    continue;
                }
                if mt > 850 && mt <= 870 {
                    // 121
                    self.nlump += 1;
                    if self.nlump > nlmt {
                        c.error("errorr", "too many lumped reaction types", " ");
                    }
                    self.lump[1 + 2 * (self.nlump - 1)] = mt;
                    self.lump[1 + 2 * (self.nlump - 1) + 1] = 0;
                } else if !(self.ngout != 0 && self.mfcov != 34) {
                    self.nga += 1;
                    if self.nga > nwi {
                        c.error("errorr", "too many reactions for mf34.", " ");
                    }
                    self.iga[self.nga] = mt;
                }
                // 125
                if c.iverf <= 4 {
                    self.nmt += 1;
                    if self.nmt > NMTMAX as i32 {
                        c.error("errorr", "too many reaction types.", " ");
                    }
                    self.nmt1 = self.nmt;
                    self.mats[self.nmt as usize] = 0;
                    self.mts[self.nmt as usize] = mt;
                }
            }
        }
        c.tofend(self.nendf, 0, 0, &mut dict.at(1));
        drop(dict);

        //--check MF2 for the use of the sammy method
        self.nmtres = 0;
        // isammy = 1
        {
            let mut a = RV::new(MAXA as usize + 1);
            self.samm.s2sammy(c, self.nendf, &mut a, MAXA, &mut self.mmtres, &mut self.nmtres);
            if self.nmtres > 0 {
                for i in 1..=self.nmtres as usize {
                    match self.mmtres[i] {
                        103 => self.mmtres[i] = 600,
                        104 => self.mmtres[i] = 650,
                        105 => self.mmtres[i] = 700,
                        106 => self.mmtres[i] = 750,
                        107 => self.mmtres[i] = 800,
                        _ => {}
                    }
                }
            } else {
                self.samm.desammy();
            }
            c.findf(self.matd, 2, 0, self.nendf);
        }

        let mut neki: i32;
        if c.iverf <= 4 {
            //--set up coefficients for derived cross sections
            //--for covariance data in the endf/b-iv format
            neki = self.neki;
            let v = c.io.input.read(&[Kind::Int]);
            neki = geti(&v[0], neki);
            self.neki = neki;
            if neki > NKMAX as i32 {
                let strng = format!("only{} ek energies allowed", ffmt::i(NKMAX as i32, 3));
                c.error("errorr", &strng, " ");
            }
            c.io.so(&format!(" no. of derived xsec energy ranges .... {}", ffmt::i(neki, 10)));
            self.nek = neki;
            if neki == 0 {
                self.nek = 1;
            }
            let nmt = self.nmt;
            self.akxy = R3::new(nmt.max(1) as usize, nmt.max(1) as usize, self.nek as usize);
            if neki == 0 {
                self.ek[1] = small;
                self.ek[2] = big;
                for i in 1..=nmt {
                    for j in 1..=nmt {
                        self.akxy[(j, i, 1)] = 0.0;
                        if i == j {
                            self.akxy[(j, i, 1)] = 1.0;
                        }
                    }
                }
            } else {
                let nek1 = self.nek + 1;
                let v = c.io.input.read(&vec![Kind::Real; neki as usize]);
                for i in 1..=neki as usize {
                    self.ek[i] = getr(&v[i - 1], self.ek[i]);
                }
                for i in 1..=nek1 as usize {
                    self.ek[i] = sigfig(self.ek[i], NDIG, 0);
                }
                let mut z = [0.0f64; 11];
                for i in 1..=self.nek {
                    for j in 1..=nmt {
                        let nw = nmt as usize;
                        for zk in z.iter_mut().skip(1).take(nw) {
                            *zk = 0.0;
                        }
                        let v = c.io.input.read(&vec![Kind::Real; nw]);
                        for k in 1..=nw {
                            z[k] = getr(&v[k - 1], z[k]);
                        }
                        for k in 1..=nmt {
                            self.akxy[(k, j, i)] = z[k as usize];
                        }
                    }
                }
            }
        } else {
            //--set up coefficients for derived cross sections
            //--for covariance data in the endf/b-v, vi, and vii formats
            // 200
            neki = self.neki;
            if self.iread == 1 {
                self.nek = 0;
                let v = c.io.input.read(&[Kind::Int; 2]);
                self.nmt = geti(&v[0], self.nmt);
                self.nek = geti(&v[1], self.nek);
                if self.nmt > NMTMAX as i32 {
                    c.error("errorr", "too many reaction types.", " ");
                }
                self.nmt1 = self.nmt;
                neki = self.nek;
                self.neki = neki;
                if self.nek == 0 {
                    self.nek = 1;
                }
                let nek1 = self.nek + 1;
                c.io.so(&format!(" no. of mts to be processed ........... {}", ffmt::i(self.nmt, 10)));
                c.io.so(&format!(" no. of derived xsec energy ranges .... {}", ffmt::i(self.nek, 10)));
                let nmt = self.nmt;
                self.akxy = R3::new(nmt.max(1) as usize, nmt.max(1) as usize, self.nek as usize);
                let mut temp = vec![0.0f64; NMTMAX + 1];
                let v = c.io.input.read(&vec![Kind::Real; nmt.max(0) as usize]);
                for i in 1..=nmt.max(0) as usize {
                    temp[i] = getr(&v[i - 1], temp[i]);
                }
                for i in 1..=nmt as usize {
                    self.mats[i] = 0;
                    self.mts[i] = nint(temp[i]);
                }
                self.ek[1] = small;
                self.ek[2] = big;
                if neki == 0 {
                    for j in 1..=nmt {
                        for k in 1..=nmt {
                            self.akxy[(k, j, 1)] = 0.0;
                            if j == k {
                                self.akxy[(k, j, 1)] = 1.0;
                            }
                        }
                    }
                } else {
                    let v = c.io.input.read(&vec![Kind::Real; nek1 as usize]);
                    for i in 1..=nek1 as usize {
                        self.ek[i] = getr(&v[i - 1], self.ek[i]);
                    }
                    for i in 1..=nek1 as usize {
                        self.ek[i] = sigfig(self.ek[i], NDIG, 0);
                    }
                    for i in 1..=self.nek {
                        for j in 1..=nmt {
                            let v = c.io.input.read(&vec![Kind::Real; nmt as usize]);
                            for k in 1..=nmt {
                                self.akxy[(k, j, i)] = getr(&v[k as usize - 1], self.akxy[(k, j, i)]);
                            }
                        }
                    }
                }
            }

            //--read additional user-supplied mat1-mt1 pairs
            if self.iread == 2 {
                loop {
                    self.ii1 = 0;
                    let v = c.io.input.read(&[Kind::Int; 2]);
                    self.ii1 = geti(&v[0], self.ii1);
                    self.ii2 = geti(&v[1], self.ii2);
                    if self.ii1 == 0 {
                        break;
                    }
                    self.nmt1 += 1;
                    self.mats[self.nmt1 as usize] = self.ii1;
                    self.mts[self.nmt1 as usize] = self.ii2;
                }
            }

            //--read input for redefining the standard
            if self.nstan != 0 {
                loop {
                    self.ii1 = 0;
                    let v = c.io.input.read(&[Kind::Int; 4]);
                    self.ii1 = geti(&v[0], self.ii1);
                    self.ii2 = geti(&v[1], self.ii2);
                    self.ii3 = geti(&v[2], self.ii3);
                    self.ii4 = geti(&v[3], self.ii4);
                    if self.ii1 == 0 {
                        break;
                    }
                    self.nas += 1;
                    if self.nas > NASMAX as i32 {
                        c.error("errorr", "too many standards redefined.", " ");
                    }
                    let n = self.nas as usize;
                    self.matb[n] = self.ii1;
                    self.mtb[n] = self.ii2;
                    self.matc[n] = self.ii3;
                    self.mtc[n] = self.ii4;
                }
            }

            //--check if there are data on file to process
            if icov == 0 {
                let strng = format!("no data on file for mfcov={}", ffmt::i(self.mfcov, 3));
                c.mess("errorr", &strng, "processing terminated");
                //--skip remaining errorr input (if any)
                if self.ign.abs() == 1 {
                    let v = c.io.input.read(&[Kind::Int]);
                    let ng = geti(&v[0], 0);
                    let ngp = ng + 1;
                    let _ = c.io.input.read(&vec![Kind::Real; ngp.max(0) as usize]);
                }
                let iwtt = self.iwt.abs();
                if iwtt == 1 {
                    let _ = c.io.input.read(&vec![Kind::Real; 1000]);
                } else if iwtt == 4 {
                    let v = c.io.input.read(&[Kind::Real; 4]);
                    self.eb = getr(&v[0], self.eb);
                    self.tb = getr(&v[1], self.tb);
                    self.ec = getr(&v[2], self.ec);
                    self.tc = getr(&v[3], self.tc);
                }
                self.finish(c);
                return;
            }

            //--if present, condense the input GENDF tape:
            //  - will only contain matd plus (if iread=2) the nmt1 list of
            //    materials from card 10 at tempin, infinitely dilute and p1.
            //  - if mfcov=35, we already did this.
            if self.ngout != 0 && self.mfcov != 35 {
                self.ngchk(c);
                self.ngout = self.nscr5;
            }

            //--construct the union energy grid and akxy array
            self.gridd(c, &mut neki);
            self.neki = neki;
            if self.nlump > 0 {
                self.lumpmt(c);
            }
        }

        //--print the akxy array
        // 280
        if neki != 0 {
            c.io.so("\n coefficients for derived cross sections");
            let nmt = self.nmt;
            let lim = nmt.min(10);
            for i in 1..=self.nek {
                c.io.so(&format!(
                    "\n for{} to {} ev\n",
                    ffmt::e1p(self.ek[i as usize], 12, 4),
                    ffmt::e1p(self.ek[i as usize + 1], 12, 4)
                ));
                let mut s = String::from("   mt -");
                for ii in 1..=lim {
                    s.push_str(&format!("    {}", ffmt::i(self.mts[ii as usize], 3)));
                }
                c.io.so(&s);
                if nmt > lim {
                    c.io.so(&lines_7x_10i7(&self.mts[11..=nmt as usize]));
                }
                let mut s = String::from("  --- -");
                for _ in 1..=lim {
                    s.push_str("    ---");
                }
                c.io.so(&s);
                for j in 1..=nmt {
                    let row: Vec<f64> = (1..=nmt).map(|k| self.akxy[(k, j, i)]).collect();
                    c.io.so(&akxy_row(self.mts[j as usize], &row));
                }
            }
        }

        //--print out resonance method used
        if self.mf33 == 1 && self.nmtres > 0 {
            c.io.so("\n using sammy resonance method");
        } else if self.mf33 == 1 {
            c.io.so("\n using errorj resonance method");
        }

        //--prepare a scratch tape for use by grpav or colaps & define
        //  the user multigroup array (egn(1:ngn+1))
        let ntape = -10;
        c.openz(ntape, 1);
        self.egngpn(c);
        let ngn = self.ngn;

        //--if an mfcov=34 job, check various mf4 and mf34 flags to see
        //  whether a gendf tape is required.
        if self.mfcov == 34 {
            let mut need1 = false;
            let mut need2 = false;
            if self.ngout != 0 {
                need1 = true;
            }
            if self.ltt4 == 0 || self.ltt4 == 2 {
                need2 = true;
            }
            if self.ltt4 == 3 && (self.eltt4 + elo) < self.egn[ngn + 1] {
                need2 = true;
            }
            if need2 && !need1 {
                c.error("errorr", "ngout input tape is required", "");
            }
        }

        //--compute group constants on union grid, either from pointwise
        //  input (npend) or multigroup input (ngout).
        if self.ngout == 0 {
            self.grpav(c, mprint, self.tempin);
        } else {
            self.colaps(c);
        }

        //--if processing mf=34 data, call grpav4
        if self.mfcov == 34 {
            self.grpav4(c, mprint);
        }

        let idt = String::from_utf8_lossy(&id).to_string();
        let s = format!("\n processing mat  {}\n ---------------------\n {}", ffmt::i(self.matd, 4), idt);
        c.io.so(&s);
        c.io.se(&s);

        //--compute MF33 covariance matrices
        self.ek[1] = sigfig(self.ek[1], NDIG, 0);
        if (self.egn[1] - elo).abs() <= eps {
            self.egn[1] = elo;
        }
        self.covcal(c);

        //--add MF32 covariance matrices and write output tape.
        self.covout(c);

        //--errorr is finished.
        c.atend(self.nout, 0);
        self.finish(c);
    }

    /// The end of `errorr` (label 330): free the arrays, rewind and close
    /// the units, and write the time.
    fn finish(&mut self, c: &mut Ctx) {
        if self.nmtres != 0 {
            self.samm.desammy();
        }
        self.egn = RV::new(0);
        self.lump = IV::new(0);
        self.iga = IV::new(0);
        self.akxy = R3::empty();
        self.eni = RV::new(0);
        self.wght = RV::new(0);
        c.repoz(self.nout);
        c.repoz(self.nin);
        c.repoz(self.nendf);
        c.repoz(self.ngout);
        c.repoz(self.npend);
        c.repoz(self.nstan);
        c.closz(self.nstan);
        c.closz(self.nendf);
        if self.mfcov == 35 {
            c.closz(self.nendf2);
        }
        c.closz(self.npend);
        c.closz(self.ngout);
        c.closz(self.nin);
        c.closz(self.nout);
        let time = c.timer();
        c.io.so(&format!("{}{}s\n {}", " ".repeat(69), ffmt::f(time, 8, 1), "*".repeat(77)));
    }

    /// The mfcov=35 part of the input: check for spectrum data on the
    /// gendf tape and for covariance data on the endf tape, and copy matd
    /// from nendf to nendf2.
    fn mf35_setup(&mut self, c: &mut Ctx, b: &mut RV) {
        let (mut nb, mut nw) = (0i32, 0i32);
        self.ngchk(c);
        self.ngout = self.nscr5; // make ngout point to condensed gendf tape
        let nwscr = 500000i32;
        let mut scr = RV::new(nwscr as usize + 4096);
        // check for spectrum in the gendf input file
        let mut mat = 0;
        let mut mf = 0;
        while self.mffis <= 6 && mf < 7 && mat != -1 {
            let mt;
            if self.ngout > 0 {
                let line = c.io.read_line(self.ngout);
                mat = rd_i(&ffmt::field(&line, 66, 4));
                mf = rd_i(&ffmt::field(&line, 70, 2));
                mt = rd_i(&ffmt::field(&line, 72, 3));
            } else {
                let (a, b2, c2) = c.io.read_rec_with(-self.ngout, |r| (r.i(), r.i(), r.i()));
                mat = a;
                mf = b2;
                mt = c2;
            }
            if (mf == 5 || mf == 6) && mt == 18 {
                self.mffis = mf;
            }
        }
        c.repoz(self.ngout);
        if self.mffis == 0 {
            c.error("errorr", "mfcov=35 requested but no spectra present", " ");
        } else if self.mffis <= 5 {
            c.mess("errorr", "mf35 processing with the mf5 spectrum vector", " ");
        } else {
            c.mess("errorr", "mf35 processing with the mf6 spectrum matrix", " ");
        }
        // check for the presence of spectrum covariances and for
        // legal ifissp and/or efmean input.
        c.findf(self.matd, 35, 18, self.nendf);
        c.contio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
        let nfissp = c.n1h;
        if self.ifissp > nfissp {
            let strng = format!(
                "User ifissp ({}) not found.  Max on file is {}.",
                ffmt::i(self.ifissp, 2),
                ffmt::i(nfissp, 2)
            );
            c.error("errorr", &strng, " ");
        }
        let mut i = 0;
        let mut idone = 0;
        while i < nfissp {
            i += 1;
            c.listio(self.nendf, 0, 0, &mut scr.at(1), &mut nb, &mut nw);
            if idone == 0 {
                self.eclo = c.c1h;
                self.echi = c.c2h;
            }
            if c.n1h > self.ncovl {
                self.ncovl = c.n1h + 6;
            }
            let mut is = 1;
            while nb != 0 {
                is += nw;
                if is > nwscr {
                    c.error("errorj", "storage exceeded.", " ");
                }
                c.moreio(self.nendf, 0, 0, &mut scr.at(is), &mut nb, &mut nw);
            }
            if i == self.ifissp {
                self.efmean = (self.eclo + self.echi) / 2.0;
                idone = 1;
            } else if self.ifissp <= 0 {
                if self.eclo <= self.efmean && self.echi >= self.efmean {
                    self.ifissp = i;
                    self.igflag = 1;
                    idone = 1;
                }
                if nfissp == 1 {
                    if self.efmean < self.eclo || self.efmean > self.echi {
                        self.efmean = (self.eclo + self.echi) / 2.0;
                        self.ifissp = 1;
                        let strng = format!(" reset efmean to {} eV.", ffmt::e1p(self.efmean, 11, 4));
                        c.mess("errorr", "only one subsection", &strng);
                    } else {
                        self.ifissp = 1;
                        self.igflag = 1;
                    }
                }
            }
        }
        if self.ifissp <= 0 {
            c.error("errorj", "no covariance data found for user ifissp/efmean", " ");
        }
        c.repoz(self.nendf);
        // copy matd from nendf to nendf2
        self.nendf2 = 19;
        if self.nendf < 0 {
            self.nendf2 = -self.nendf2;
        }
        c.openz(self.nendf2, 0);
        c.tpidio(self.nendf, 0, 0, &mut b.at(1), &mut nb, &mut nw);
        c.math = 0;
        c.mfh = 0;
        c.mth = 0;
        c.tpidio(0, 0, self.nendf2, &mut b.at(1), &mut nb, &mut nw);
        c.math = 0;
        while c.math <= self.matd {
            c.contio(self.nendf, 0, 0, &mut b.at(1), &mut nb, &mut nw);
            if c.math == self.matd {
                c.contio(0, 0, self.nendf2, &mut b.at(1), &mut nb, &mut nw);
                c.tomend(self.nendf, 0, self.nendf2, &mut scr.at(1));
                c.atend(0, self.nendf2);
                c.math = 10000;
            } else {
                c.tomend(self.nendf, 0, 0, &mut b.at(1));
            }
        }
        if c.math != 10000 {
            c.error("errorj", "nendf-to-nendf2 copy for matd failed", " ");
        }
        c.repoz(self.nendf);
    }
}

/// The `999` option: copy the ENDF tape `ntape` to `nout` and put dummy
/// MF33 sections for the `iadd` reactions `imt` after MF32.
fn covadd(c: &mut Ctx, iadd: usize, imt: &[i32; 6], ntape: i32, nout: i32) {
    c.openz(ntape, 0);
    c.openz(nout, 1);
    let tail = |mat: i32, mf: i32, mt: i32, ii: i32| {
        format!("{}{}{}{}", ffmt::i(mat, 4), ffmt::i(mf, 2), ffmt::i(mt, 3), ffmt::i(ii, 5))
    };
    let txt = |l: &[u8], a: usize, w: usize| String::from_utf8_lossy(&ffmt::field(l, a, w)).to_string();
    let ints = |l: &[u8], a: usize| {
        (
            rd_i(&ffmt::field(l, a, 4)),
            rd_i(&ffmt::field(l, a + 4, 2)),
            rd_i(&ffmt::field(l, a + 6, 3)),
            rd_i(&ffmt::field(l, a + 9, 5)),
        )
    };
    let mut czaawr = String::new();
    for i in 1..=4 {
        let l = c.io.read_line(ntape);
        let (mat, mf, mt, ii) = ints(&l, 66);
        if i != 2 {
            let dat = txt(&l, 0, 66);
            c.io.write_line(nout, &format!("{}{}", dat, tail(mat, mf, mt, ii)));
        } else {
            czaawr = txt(&l, 0, 22);
            let dat2 = txt(&l, 22, 44);
            c.io.write_line(nout, &format!("{}{}{}", czaawr, dat2, tail(mat, mf, mt, ii)));
        }
    }

    let l = c.io.read_line(ntape);
    let dat2 = txt(&l, 0, 44);
    let i1 = rd_i(&ffmt::field(&l, 44, 11));
    let i2 = rd_i(&ffmt::field(&l, 55, 11));
    let (mut mat, mut mf, mut mt, mut ii) = ints(&l, 66);
    c.io.write_line(
        nout,
        &format!("{}{}{}{}", dat2, ffmt::i(i1, 11), ffmt::i(i2 + iadd as i32, 11), tail(mat, mf, mt, ii)),
    );

    for _ in 1..=i1 + i2 {
        let l = c.io.read_line(ntape);
        (mat, mf, mt, ii) = ints(&l, 66);
        let dat = txt(&l, 0, 66);
        c.io.write_line(nout, &format!("{}{}", dat, tail(mat, mf, mt, ii)));
    }

    for i in 1..=iadd {
        c.io.write_line(
            nout,
            &format!(
                "{}{}{}{}{}{}",
                " ".repeat(22),
                ffmt::i(33, 11),
                ffmt::i(imt[i], 11),
                ffmt::i(4, 11),
                ffmt::i(0, 11),
                tail(mat, mf, mt, ii + i as i32)
            ),
        );
    }

    loop {
        // 1000
        let l = c.io.read_line(ntape);
        (mat, mf, mt, ii) = ints(&l, 66);
        let dat = txt(&l, 0, 66);
        c.io.write_line(nout, &format!("{}{}", dat, tail(mat, mf, mt, ii)));

        if mf == 32 && mt == 0 {
            c.io.write_line(nout, &format!("{}{}", " ".repeat(66), tail(mat, 0, 0, 99999)));
            for i in 1..=iadd {
                let m = imt[i];
                c.io.write_line(
                    nout,
                    &format!(
                        "{}{}{}{}{}{}",
                        czaawr,
                        ffmt::i(0, 11),
                        ffmt::i(0, 11),
                        ffmt::i(0, 11),
                        ffmt::i(1, 11),
                        tail(mat, 33, m, 1)
                    ),
                );
                c.io.write_line(
                    nout,
                    &format!(
                        "{}{}{}{}{}{}{}",
                        ffmt::f(0.0, 11, 1),
                        ffmt::f(0.0, 11, 1),
                        ffmt::i(0, 11),
                        ffmt::i(m, 11),
                        ffmt::i(0, 11),
                        ffmt::i(1, 11),
                        tail(mat, 33, m, 2)
                    ),
                );
                c.io.write_line(
                    nout,
                    &format!(
                        "{}{}{}{}{}{}{}",
                        ffmt::f(0.0, 11, 1),
                        ffmt::f(0.0, 11, 1),
                        ffmt::i(1, 11),
                        ffmt::i(5, 11),
                        ffmt::i(3, 11),
                        ffmt::i(2, 11),
                        tail(mat, 33, m, 3)
                    ),
                );
                c.io.write_line(
                    nout,
                    &format!("{}{}{}", " 1.000000-5 2.000000+7 0.000000+0", " ".repeat(33), tail(mat, 33, m, 4)),
                );
                c.io.write_line(nout, &format!("{}{}", " ".repeat(66), tail(mat, 33, 0, 99999)));
            }
        }

        if mat == -1 {
            return;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn akxy_row_like_gfortran() {
        let v: Vec<f64> = (1..=11).map(|k| k as f64).collect();
        assert_eq!(akxy_row(102, &v[..9]).lines().count(), 1);
        // exactly 10 values: gfortran writes the `/` and `     -` too
        assert_eq!(akxy_row(102, &v[..10]).lines().last().unwrap(), "      -");
        assert_eq!(akxy_row(102, &v[..11]).lines().last().unwrap(), "      -   11.0");
        let w: Vec<f64> = (1..=20).map(|k| k as f64).collect();
        assert_eq!(akxy_row(102, &w).lines().count(), 2);
    }

    #[test]
    fn mts_lines() {
        let v: Vec<i32> = (11..=32).collect();
        let s = lines_7x_10i7(&v);
        assert_eq!(s.lines().count(), 3);
        assert_eq!(s.lines().last().unwrap(), "            31     32");
    }
}

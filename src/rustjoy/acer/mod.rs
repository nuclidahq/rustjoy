//! ACER: ACE files for Monte Carlo codes from ENDF, PENDF and GENDF
//! tapes, and the print, edit and plot of ACE files that exist; ported
//! from NJOY2016 `acer.f90` (module acem) and its parts `acecm.f90`,
//! `acedo.f90`, `acepa.f90`, `aceth.f90`, `acepn.f90` and `acefc.f90`.
//!
//! The routines keep the Fortran structure and 1-based indices. The
//! module variables of the parts, and the saved variables of the
//! routines (which keep their values from one ACER run to the next, as
//! in the Fortran), are the fields of `Acer`.
//!
//! Status (see `docs/ACER_PLAN.md`): steps 1 (frame and dosimetry), 2
//! (photoatomic), 3 (thermal), 4 (photonuclear), 5 (fast data: print,
//! output, fix and plots), 6 (fast data: the ENDF stage), 7 (fast
//! data: `acelod`), 8 (fast data: particle production, `acelcp`), 9
//! (variants and coverage) and 10 (typed functions in `api.rs`).

#![allow(clippy::too_many_lines)]
#![allow(clippy::collapsible_if)]
#![allow(clippy::collapsible_else_if)]
#![allow(clippy::assign_op_pattern)]
#![allow(clippy::too_many_arguments)]

pub mod acecm;
mod acedo;
mod acefc;
mod acefe;
mod acefp;
mod acelo;
mod acepa;
mod acepn;
mod aceth;

use crate::endf::Ctx;
use crate::ffmt;
use crate::fio::{fatal_runtime, Kind, RecW, Val};
use crate::fmath::nint;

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

/// A list-directed character value (`n` characters) read into a variable
/// that had the value `d`.
fn getc(v: &Option<Val>, d: &str, n: usize) -> String {
    match v {
        Some(Val::Char(s)) => acecm::fix(s, n),
        _ => acecm::fix(d, n),
    }
}

/// `Aw` input of bytes [start, start+w) of a record.
pub(crate) fn rd_a(rec: &[u8], start: usize, w: usize) -> String {
    String::from_utf8_lossy(&ffmt::field(rec, start, w)).into_owned()
}

/// `Fw.d` (or `Ew.d`) input of bytes [start, start+w) of a record.
pub(crate) fn rd_f(rec: &[u8], start: usize, w: usize, d: usize) -> f64 {
    match ffmt::read_f(&ffmt::field(rec, start, w), d) {
        Ok(x) => x,
        Err(e) => fatal_runtime(&format!("Fortran runtime error: {}", e.0)),
    }
}

/// `Iw` input of bytes [start, start+w) of a record.
pub(crate) fn rd_i(rec: &[u8], start: usize, w: usize) -> i32 {
    match ffmt::read_i(&ffmt::field(rec, start, w)) {
        Ok(x) => x,
        Err(e) => fatal_runtime(&format!("Fortran runtime error: {}", e.0)),
    }
}

/// Characters in an unformatted record.
pub(crate) fn wr_chars(r: &mut RecW, s: &str) {
    r.b.extend_from_slice(s.as_bytes());
}

/// The state of ACER that lasts from one run to the next.
pub struct Acer {
    /// `character(70)::hk=' '` of `acer` (saved: card 3 `/` keeps it)
    hk: String,
    typen: acecm::Typen,
    dos: acedo::Dos,
    pho: acepa::Pho,
    phn: acepn::Phn,
    fc: acefc::Fc,
    fe: acefe::Fe,
    th: aceth::Th,
}

impl Default for Acer {
    fn default() -> Self {
        Self::new()
    }
}

/// `(a, i10)` line of the listing.
fn li(label: &str, v: i32) -> String {
    format!("{}{}", label, ffmt::i(v, 10))
}

impl Acer {
    pub fn new() -> Acer {
        Acer { hk: " ".repeat(70), typen: acecm::Typen::default(), dos: acedo::Dos::new(), pho: acepa::Pho::new(), phn: acepn::Phn::new(), fc: acefc::Fc::new(), fe: acefe::Fe::new(), th: aceth::Th::new() }
    }

    /// `acer`: the module.
    pub fn acer(&mut self, c: &mut Ctx) {
        let eps = 1.0e-5f64;
        let time = c.timer();
        c.io.so(&format!("\n acer...monte carlo neutron and photon data{}{}s", " ".repeat(26), ffmt::f(time, 8, 1)));
        c.io.se(&format!("\n acer...{}{}s", " ".repeat(61), ffmt::f(time, 8, 1)));

        //--read general user input
        let v = c.io.input.read(&[Kind::Int; 5]);
        let nendf = geti(&v[0], 0);
        let npend = geti(&v[1], 0);
        let ngend = geti(&v[2], 0);
        let nace = geti(&v[3], 0);
        let ndir = geti(&v[4], 0);
        c.io.so(&format!(
            "\n{}\n{}\n{}\n{}\n{}",
            li(" input endf unit ...................... ", nendf),
            li(" input pendf unit ..................... ", npend),
            li(" input gendf unit ..................... ", ngend),
            li(" output ace format unit ............... ", nace),
            li(" output directory unit ................ ", ndir)
        ));
        let v = c.io.input.read(&[Kind::Int, Kind::Int, Kind::Int, Kind::Real, Kind::Int, Kind::Int]);
        let mut iopt = geti(&v[0], 0);
        let iprint = geti(&v[1], 1);
        let mut itype = geti(&v[2], 1);
        let suff = getr(&v[3], 0.0);
        let nxtra = geti(&v[4], 0);
        let izaoption = geti(&v[5], 0);
        let mut mcnpx = 0;
        if iopt < 0 {
            mcnpx = 1;
            iopt = -iopt;
        }
        let v = c.io.input.read(&[Kind::Char(70)]);
        self.hk = getc(&v[0], &self.hk, 70);
        let mut izn = [0i32; 16];
        let mut awn = [0f64; 16];
        if nxtra > 0 {
            let mut kinds = Vec::new();
            for _ in 0..nxtra {
                kinds.push(Kind::Int);
                kinds.push(Kind::Real);
            }
            let v = c.io.input.read(&kinds);
            for i in 0..nxtra as usize {
                if i < 16 {
                    izn[i] = geti(&v[2 * i], izn[i]);
                    awn[i] = getr(&v[2 * i + 1], awn[i]);
                }
            }
        }
        c.io.so(&format!(
            "\n{}\n{}\n{}",
            li(" run type option ...................... ", iopt),
            li(" print option (0 min, 1 max) .......... ", iprint),
            li(" type of ace file ..................... ", itype)
        ));
        if mcnpx == 1 {
            c.io.so("    mcnpx format requested");
        }

        let mut matd = 0;
        let mut tempd = 0.0f64;
        let mut fast = FastIn::default();
        let mut therm = ThermIn::default();
        if iopt == 1 {
            //--read input for fast data option
            let v = c.io.input.read(&[Kind::Int, Kind::Real]);
            matd = geti(&v[0], 0);
            tempd = getr(&v[1], 300.0);
            c.io.so(&format!(
                "{}\n temperature .......................... {}",
                li(" mat to be processed .................. ", matd),
                ffmt::e1p(tempd, 10, 3)
            ));
            let v = c.io.input.read(&[Kind::Int, Kind::Int, Kind::Int]);
            fast.newfor = geti(&v[0], 1);
            fast.iopp = geti(&v[1], 1);
            fast.ismooth = geti(&v[2], 1);
            c.io.so(&format!(
                "{}\n{}\n{}",
                li(" new formats .......................... ", fast.newfor),
                li(" photon option ........................ ", fast.iopp),
                li(" smoothing option ..................... ", fast.ismooth)
            ));
            if fast.newfor != 0 && fast.newfor != 1 {
                c.error("acer", "illegal newfor.", " ");
            }
            if fast.iopp != 0 && fast.iopp != 1 {
                c.error("acer", "illegal iopp.", " ");
            }
            if fast.ismooth != 0 && fast.ismooth != 1 {
                c.error("acer", "illegal ismooth.", " ");
            }
            if izaoption != 0 && izaoption != 1 {
                c.error("acer", "illegal izaopt.", " ");
            }
            if fast.iopp == 0 {
                c.io.so("\n photons will not be processed");
            }
            if fast.ismooth == 0 {
                c.io.so("\n smoothing operation will not be performed");
            }
            if izaoption == 1 {
                c.io.so("\n zaids will be formatted using the metastable za rules");
            }
            let v = c.io.input.read(&[Kind::Real; 3]);
            let z = [getr(&v[0], 0.0), getr(&v[1], 0.0), getr(&v[2], 0.0)];
            let thin = &mut fast.thin;
            thin[0] = z[0].abs();
            thin[1] = z[1];
            thin[2] = z[2];
            thin[3] = 0.0;
            if z[0] >= 0.0 && thin[1] > thin[0] {
                thin[3] = 1.0;
            }
            if z[0] < 0.0 {
                thin[3] = 2.0;
            }
            if thin[3] == 1.0 {
                let iskf = nint(thin[2]);
                c.io.so(&format!(
                    " energy at which to start thinning .... {}\n energy at which to stop thinning ..... {}\n{}",
                    ffmt::e1p(thin[0], 10, 2),
                    ffmt::e1p(thin[1], 10, 2),
                    li(" skip factor .......................... ", iskf)
                ));
            }
            if thin[3] == 2.0 {
                let iwtt = nint(thin[0]);
                let npts = nint(thin[1]);
                c.io.so(&format!(
                    "{}\n{}\n reference sigma zero ................. {}",
                    li(" thinning wt option (1 flat, 2 1/e) ... ", iwtt),
                    li(" target no. of points ................. ", npts),
                    ffmt::e1p(thin[2], 10, 2)
                ));
            }
        } else if iopt == 2 {
            //--read input for thermal data option
            let v = c.io.input.read(&[Kind::Int, Kind::Real, Kind::Char(6), Kind::Int]);
            matd = geti(&v[0], 0);
            tempd = getr(&v[1], 300.0);
            let tscr = getc(&v[2], " ", 6);
            let mut nza = geti(&v[3], 3);
            let nch = acecm::len_trim(&tscr);
            let mut tname = "      ".to_string();
            if nch > 0 {
                tname = format!("{}{}", " ".repeat(6 - nch), &tscr[..nch]);
            }
            c.io.so(&format!(
                "{}\n temperature .......................... {}\n thermal name ......................... {}{}",
                li(" mat to be processed .................. ", matd),
                ffmt::e1p(tempd, 10, 3),
                "    ",
                tname
            ));
            if !(1..=16).contains(&nza) {
                c.error("acer", "between 1 and 16 za value must be given.", " ");
            }
            for i in 0..nza as usize {
                izn[i] = 0;
            }
            let v = c.io.input.read(&vec![Kind::Int; nza as usize]);
            for i in 0..nza as usize {
                izn[i] = geti(&v[i], izn[i]);
            }
            for i in (1..=nza).rev() {
                if izn[(i - 1) as usize] != 0 {
                    nza = i;
                    break;
                }
            }
            let mut s = format!(
                "{}\n{}",
                li(" number moderator component za values . ", nza),
                li(" iza   ................................ ", izn[0])
            );
            for i in 2..=nza as usize {
                s.push_str(&format!("\n{}{}", " ".repeat(40), ffmt::i(izn[i - 1], 10)));
            }
            // with one value the '/' before the (40x,i10) group still ends
            // the record: an empty record follows
            if nza == 1 {
                s.push('\n');
            }
            c.io.so(&s);
            for i in 0..nza as usize {
                if izn[i] <= 0 {
                    c.error("acer", "found invalid za numbers in izn.", " ");
                }
            }
            let v = c.io.input.read(&[Kind::Int, Kind::Int, Kind::Int, Kind::Int, Kind::Int, Kind::Real, Kind::Int]);
            therm.mti = geti(&v[0], 0);
            therm.nbint = geti(&v[1], 0);
            therm.mte = geti(&v[2], 0);
            therm.ielas = geti(&v[3], 0);
            therm.nmix = geti(&v[4], 1);
            therm.emax = getr(&v[5], 1000.0);
            therm.iwt = geti(&v[6], 0);
            if therm.emax < eps {
                therm.emax = 1000.0;
            }
            if therm.nbint == 0 {
                therm.nbint = 16;
            }
            c.io.so(&format!(
                "{}\n{}\n{}\n{}\n{}\n max energy for thermal ............... {}\n{}",
                li(" mt incoherent ........................ ", therm.mti),
                li(" bins for incoherent scattering ....... ", therm.nbint),
                li(" mt elastic ........................... ", therm.mte),
                li(" coherent/incoherent elastic flag ..... ", therm.ielas),
                li(" no. atoms in mixed moderator ......... ", therm.nmix),
                ffmt::f(therm.emax, 10, 3),
                li(" weight option (0 var, 1 cons, 2 tab) . ", therm.iwt)
            ));
            therm.tname = tname;
        } else if iopt == 3 {
            //--read input for dosimetry option
            let v = c.io.input.read(&[Kind::Int, Kind::Real]);
            matd = geti(&v[0], 0);
            tempd = getr(&v[1], 300.0);
        } else if iopt == 4 || iopt == 5 {
            //--read input for photo-atomic or photo-nuclear option
            let v = c.io.input.read(&[Kind::Int]);
            matd = geti(&v[0], 0);
            tempd = 0.0;
        } else if !(7..=8).contains(&iopt) {
            c.error("acer", "illegal iopt.", " ");
        }
        let _ = (tempd, matd, nendf, ngend);

        //--allocate xss array
        let mut xss = acecm::new_xss();
        match iopt {
            1 => {
                let thin = fast.thin;
                self.acetop(
                    c, nendf, npend, ngend, matd, tempd, fast.newfor, fast.iopp, &thin, &mut xss, nace, ndir, iprint,
                    itype, mcnpx, suff, &izn, &awn, fast.ismooth, izaoption,
                )
            }
            2 => {
                let t = &therm;
                self.acesix(
                    c, &mut xss, npend, nace, ndir, matd, tempd, &t.tname.clone(), suff, &izn, &awn, t.mti, t.nbint,
                    t.mte, t.ielas, t.nmix, t.emax, t.iwt, iprint, mcnpx,
                )
            }
            3 => self.acedos(c, &mut xss, matd, tempd, npend, nace, ndir, itype, iprint, mcnpx, suff, &izn, &awn),
            4 => self.acepho(c, &mut xss, nendf, npend, nace, ndir, matd, mcnpx, iprint, itype, suff, &izn, &awn),
            5 => self.acephn(
                c, &mut xss, nendf, npend, nace, ndir, matd, iprint, mcnpx, itype, suff, &izn, &awn, izaoption,
            ),
            _ => {
                //--print or edit ace files
                itype = iopt - 6;
                let mut hz = " ".repeat(13);
                let n = if mcnpx == 0 { 10 } else { 13 };
                // read zaid to figure out file type
                if itype == 1 {
                    c.openz(npend, 0);
                    let r = c.io.read_line(npend);
                    hz = format!("{}{}", rd_a(&r, 0, n), &hz[n..]);
                    c.closz(npend);
                } else if itype == 2 {
                    let r = c.io.read_rec(npend);
                    if r.len() < n {
                        fatal_runtime("Fortran runtime error: I/O past end of record on unformatted file");
                    }
                    hz = format!("{}{}", String::from_utf8_lossy(&r[..n]), &hz[n..]);
                }
                let ht;
                if mcnpx == 0 {
                    let mut h = rd_a(hz.as_bytes(), 9, 1);
                    if !h.starts_with('t') {
                        let _zaid = rd_f(hz.as_bytes(), 0, 9, 0);
                        h = rd_a(hz.as_bytes(), 9, 1);
                    }
                    ht = h;
                } else {
                    let _zaid = rd_f(hz.as_bytes(), 0, 10, 0);
                    ht = rd_a(hz.as_bytes(), 10, 3);
                }
                //--call the appropriate fix routine for this file type
                match ht.chars().next().unwrap_or(' ') {
                    'c' | 'h' | 'o' | 'r' | 's' | 'a' => self.acefix(
                        c, &mut xss, npend, itype, nace, ndir, iprint, ngend, suff, nxtra, &mut izn, &mut awn, mcnpx,
                    ),
                    't' => self.thrfix(
                        c, &mut xss, itype, npend, nace, ndir, iprint, ngend, mcnpx, suff, nxtra, &mut izn, &mut awn,
                    ),
                    'p' => self.phofix(
                        c, &mut xss, itype, npend, nace, ndir, iprint, mcnpx, suff, nxtra, &mut izn, &mut awn,
                    ),
                    'u' => self.phnfix(
                        c, &mut xss, itype, npend, nace, ndir, iprint, ngend, mcnpx, suff, nxtra, &mut izn, &mut awn,
                    ),
                    'y' => self.dosfix(
                        c, &mut xss, itype, npend, nace, ndir, iprint, mcnpx, suff, nxtra, &mut izn, &mut awn,
                    ),
                    _ => {}
                }
            }
        }
        let _ = (&fast, &therm);

        //--acer is finished.
        let time = c.timer();
        c.io.so(&format!("\n{}{}s\n {}*******", " ".repeat(69), ffmt::f(time, 8, 1), "**********".repeat(7)));
    }
}

/// A part of ACER that is not ported yet.
fn not_yet(what: &str) -> ! {
    panic!("acer: {} is not ported yet (see docs/ACER_PLAN.md)", what)
}

/// The fast data input (cards 6 and 7).
#[derive(Default)]
#[allow(dead_code)]
struct FastIn {
    newfor: i32,
    iopp: i32,
    ismooth: i32,
    thin: [f64; 4],
}

/// The thermal data input (cards 8 and 9).
#[derive(Default)]
struct ThermIn {
    tname: String,
    mti: i32,
    nbint: i32,
    mte: i32,
    ielas: i32,
    nmix: i32,
    emax: f64,
    iwt: i32,
}

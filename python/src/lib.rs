//! The native part of the `rustjoy` Python package (`rustjoy._core`).
//!
//! * `flow`: the data types, operations and runs of `rustjoy::flow` (the
//!   Python API of `rustjoy`).
//! * The typed NJOY functions of `rustjoy::api` (the Python module
//!   `rustjoy.njoy`):
//!
//! * `Tape`: one NJOY tape in memory (text or binary).
//! * One function for each typed function of `rustjoy::api`, with keyword
//!   arguments. Each returns new tapes and never changes its input tapes.
//! * `NjoyError`: the error of a module (`rustjoy::deck::NjoyError`).
//!
//! A module runs without the GIL, so Python threads can run modules at the
//! same time.

mod flow;
mod prepro;
mod recipe;

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyBytes, PyDict};

use njoy::api::{
    self, AcerFast, AcerOpts, AcerOutput, AcerThermal, BroadrOpts, CcccrBrkoxs, CcccrChi, CcccrIsotope, CcccrIsotopeData, CcccrIsotxs, CcccrOpts, CcccrValues, CovrLibrary, CovrOpts, DataKind, DtfrOpts, ErrorrOpts, ErrorrTapes, GaminrOpts, GrouprFlux, GrouprOpts, HeatrOpts,
    LeaprOpts, LeaprSecondary, LeaprTemp, MatxsrOpts, MatxsrTapes, MixrOpts, PlotrAxes, PlotrCurve, PlotrData, PlotrOpts, PlotrPage, PlotrTapeData, PowrFast, PowrLib, PowrOpts, PowrThermal, PurrOpts, ReconrOpts,
    ResxsrOpts, SelectOpts, TapeOutput, ThermrOpts, UnresrOpts, WimsrBurnup, WimsrGroups, WimsrOpts,
};
use njoy::deck::{self, Options};
use njoy::tape::{self, Mode};

// ---------------------------------------------------------------------------
// Tape

/// One NJOY tape in memory: its mode ("text" or "binary") and its records.
///
/// The bytes of a tape are the bytes of the file that NJOY2016 (gfortran)
/// writes. A tape made by a module also holds the listing and the terminal
/// output of that module run.
#[pyclass(module = "rustjoy.njoy", frozen)]
#[derive(Clone)]
pub(crate) struct Tape {
    tape: tape::Tape,
    listing: Option<String>,
    terminal: Option<String>,
}

fn parse_mode(mode: &str) -> PyResult<Mode> {
    match mode {
        "text" => Ok(Mode::Text),
        "binary" => Ok(Mode::Binary),
        _ => Err(PyValueError::new_err(format!("mode must be \"text\" or \"binary\", not {:?}", mode))),
    }
}

fn mode_name(mode: Mode) -> &'static str {
    match mode {
        Mode::Text => "text",
        Mode::Binary => "binary",
    }
}

/// The mode of a file's bytes: binary if the bytes start with a record
/// between two equal 4-byte length markers, else text.
fn guess_mode(b: &[u8]) -> Mode {
    if b.len() >= 8 {
        let n = i32::from_le_bytes([b[0], b[1], b[2], b[3]]);
        if n > 0 && (n as usize) + 8 <= b.len() && b[4 + n as usize..8 + n as usize] == b[..4] {
            return Mode::Binary;
        }
    }
    Mode::Text
}

impl Tape {
    pub(crate) fn new(tape: tape::Tape) -> Tape {
        Tape { tape, listing: None, terminal: None }
    }

    pub(crate) fn from_run(tape: tape::Tape, listing: &[u8], terminal: &[u8]) -> Tape {
        Tape {
            tape,
            listing: Some(String::from_utf8_lossy(listing).into_owned()),
            terminal: Some(String::from_utf8_lossy(terminal).into_owned()),
        }
    }

    fn from_output(o: TapeOutput) -> Tape {
        Tape::from_run(o.tape, &o.listing, &o.terminal)
    }

    fn read(bytes: &[u8], mode: Option<&str>) -> PyResult<Tape> {
        let mode = match mode {
            Some(m) => parse_mode(m)?,
            None => guess_mode(bytes),
        };
        Ok(Tape::new(tape::Tape::from_bytes(mode, bytes)))
    }
}

#[pymethods]
impl Tape {
    /// Read a tape file. `mode` is "text" or "binary"; if it is not given,
    /// it comes from the bytes of the file.
    #[staticmethod]
    #[pyo3(signature = (path, mode=None))]
    fn from_file(path: std::path::PathBuf, mode: Option<&str>) -> PyResult<Tape> {
        let mode = match mode {
            Some(m) => parse_mode(m)?,
            None => {
                let mut start = Vec::new();
                std::io::Read::read_to_end(&mut std::io::Read::take(std::fs::File::open(&path)?, 1 << 20), &mut start)?;
                guess_mode(&start)
            }
        };
        Ok(Tape::new(tape::Tape::from_file(&path, mode)?))
    }

    /// A tape from the bytes of a tape file. `mode` is "text" or "binary";
    /// if it is not given, it comes from the bytes.
    #[staticmethod]
    #[pyo3(signature = (data, mode=None))]
    fn from_bytes(data: &[u8], mode: Option<&str>) -> PyResult<Tape> {
        Tape::read(data, mode)
    }

    /// The bytes of the tape file.
    fn to_bytes<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        PyBytes::new(py, &self.tape.to_bytes())
    }

    /// Write the tape file.
    fn to_file(&self, path: std::path::PathBuf) -> PyResult<()> {
        Ok(self.tape.to_file(path)?)
    }

    /// "text" or "binary".
    #[getter]
    fn mode(&self) -> &'static str {
        mode_name(self.tape.mode)
    }

    /// The listing of the module run that made this tape (None for a tape
    /// that was read).
    #[getter]
    fn listing(&self) -> Option<&str> {
        self.listing.as_deref()
    }

    /// The terminal output of the module run that made this tape (None for
    /// a tape that was read).
    #[getter]
    fn terminal(&self) -> Option<&str> {
        self.terminal.as_deref()
    }

    /// The MAT numbers on the tape, in the order of the tape.
    fn materials(&self) -> Vec<i32> {
        let mut mats: Vec<i32> = Vec::new();
        // the first record is the tape label
        let mut label = true;
        self.tape.for_each_record(|r| {
            if std::mem::take(&mut label) {
                return;
            }
            let mat = match self.tape.mode {
                // columns 67 to 70
                Mode::Text => r.get(66..70).and_then(|f| std::str::from_utf8(f).ok()?.trim().parse().ok()),
                // the first word of a binary record
                Mode::Binary => r.get(0..4).map(|f| i32::from_le_bytes([f[0], f[1], f[2], f[3]])),
            };
            if let Some(m) = mat {
                if m > 0 && !mats.contains(&m) {
                    mats.push(m);
                }
            }
        });
        mats
    }

    /// The number of records.
    fn __len__(&self) -> usize {
        self.tape.records.len()
    }

    /// Two tapes are equal if they have the same mode and records.
    fn __eq__(&self, other: &Bound<'_, PyAny>) -> bool {
        match other.cast::<Tape>() {
            Ok(o) => self.tape == o.get().tape,
            Err(_) => false,
        }
    }

    fn __repr__(&self) -> String {
        format!("<rustjoy.njoy.Tape {} records={}>", mode_name(self.tape.mode), self.tape.records.len())
    }
}

// ---------------------------------------------------------------------------
// The memory of the tapes

/// The most memory for the tapes of this process, in bytes (None: no limit).
#[pyfunction]
fn _set_max_memory(size: Option<usize>) {
    tape::set_max_memory(size);
}

/// The limit of `rustjoy.set_max_memory` in bytes, or None.
#[pyfunction]
fn max_memory() -> Option<usize> {
    tape::max_memory()
}

// ---------------------------------------------------------------------------
// Running

pub(crate) fn options(threads: Option<i64>) -> PyResult<Options> {
    match threads {
        None => Ok(Options::default()),
        Some(n) => match usize::try_from(n) {
            Ok(n) if n > 0 => Ok(Options { threads: n }),
            _ => Err(PyValueError::new_err(format!("threads must be 1 or more, not {}", n))),
        },
    }
}

/// A Python `rustjoy.errors.NjoyError` with the fields of `e` (and the
/// position and the operation of a pipeline run).
pub(crate) fn njoy_error_with(py: Python<'_>, e: deck::NjoyError, operation: Option<(usize, String)>) -> PyErr {
    let text = match &operation {
        Some((p, s)) => format!("operation {} ({}): {}", p, s, e),
        None => e.to_string(),
    };
    let make = || -> PyResult<PyErr> {
        let v = py.import("rustjoy.errors")?.getattr("NjoyError")?.call1((text.clone(),))?;
        v.setattr("module", &e.module)?;
        v.setattr("message", &e.message)?;
        v.setattr("exit_code", e.exit_code)?;
        v.setattr("listing", String::from_utf8_lossy(&e.listing))?;
        v.setattr("terminal", String::from_utf8_lossy(&e.terminal))?;
        let tapes = PyDict::new(py);
        for (name, t) in &e.tapes {
            tapes.set_item(name, Tape::new(t.clone()))?;
        }
        v.setattr("tapes", tapes)?;
        let (position, name) = match operation {
            Some((p, s)) => (Some(p), Some(s)),
            None => (None, None),
        };
        v.setattr("position", position)?;
        v.setattr("operation", name)?;
        Ok(PyErr::from_value(v))
    };
    make().unwrap_or_else(|e| e)
}

fn njoy_error(py: Python<'_>, e: deck::NjoyError) -> PyErr {
    njoy_error_with(py, e, None)
}

/// Run `f` without the GIL; a module error becomes `NjoyError`.
fn run<T: Send>(
    py: Python<'_>,
    f: impl FnOnce() -> Result<T, deck::NjoyError> + Send,
) -> PyResult<T> {
    py.detach(f).map_err(|e| njoy_error(py, e))
}

/// The tape out of a Python argument.
pub(crate) fn get(t: &Bound<'_, Tape>) -> tape::Tape {
    t.get().tape.clone()
}

// ---------------------------------------------------------------------------
// moder

/// The tape as a binary tape (moder 20 -21).
#[pyfunction]
#[pyo3(signature = (tape, *, threads=None))]
fn to_binary(py: Python<'_>, tape: &Bound<'_, Tape>, threads: Option<i64>) -> PyResult<Tape> {
    let (t, o) = (get(tape), options(threads)?);
    run(py, || api::to_binary(&t, &o)).map(Tape::from_output)
}

/// The tape as a text (ENDF format) tape (moder 20 21).
#[pyfunction]
#[pyo3(signature = (tape, *, threads=None))]
fn to_text(py: Python<'_>, tape: &Bound<'_, Tape>, threads: Option<i64>) -> PyResult<Tape> {
    let (t, o) = (get(tape), options(threads)?);
    run(py, || api::to_text(&t, &o)).map(Tape::from_output)
}

/// Copy materials from one or more tapes to a new tape (moder with nin 1,
/// 2 or 3). `materials` is a list of (index in `tapes`, MAT); for ENDF data
/// the MAT numbers must increase. `kind` is "endf", "gendf" or
/// "covariance".
#[pyfunction]
#[pyo3(signature = (tapes, materials, *, kind="endf", label="", output="binary", threads=None))]
fn select_materials(
    py: Python<'_>,
    tapes: Vec<Bound<'_, Tape>>,
    materials: Vec<(usize, i32)>,
    kind: &str,
    label: &str,
    output: &str,
    threads: Option<i64>,
) -> PyResult<Tape> {
    let kind = match kind {
        "endf" => DataKind::Endf,
        "gendf" => DataKind::Gendf,
        "covariance" => DataKind::Covariance,
        _ => return Err(PyValueError::new_err(format!("kind must be \"endf\", \"gendf\" or \"covariance\", not {:?}", kind))),
    };
    if tapes.len() > 70 {
        return Err(PyValueError::new_err("select_materials: more than 70 tapes"));
    }
    if let Some(&(i, _)) = materials.iter().find(|&&(i, _)| i >= tapes.len()) {
        return Err(PyValueError::new_err(format!("select_materials: no tape {}", i)));
    }
    let ts: Vec<tape::Tape> = tapes.iter().map(get).collect();
    let sel = SelectOpts { kind, label: label.to_string(), materials, output: parse_mode(output)? };
    let o = options(threads)?;
    run(py, || {
        let refs: Vec<&tape::Tape> = ts.iter().collect();
        api::select_materials(&refs, &sel, &o)
    })
    .map(Tape::from_output)
}

// ---------------------------------------------------------------------------
// reconr, broadr, unresr

/// Reconstruct pointwise cross sections from the ENDF tape. Returns the
/// PENDF tape. An option that is None takes the NJOY default.
#[pyfunction]
#[pyo3(signature = (endf, *, mat, err, label="", tempr=None, errmax=None, errint=None,
                    cards=Vec::new(), grid=Vec::new(), output="binary", threads=None))]
#[allow(clippy::too_many_arguments)]
fn reconr(
    py: Python<'_>,
    endf: &Bound<'_, Tape>,
    mat: i32,
    err: f64,
    label: &str,
    tempr: Option<f64>,
    errmax: Option<f64>,
    errint: Option<f64>,
    cards: Vec<String>,
    grid: Vec<f64>,
    output: &str,
    threads: Option<i64>,
) -> PyResult<Tape> {
    let r = ReconrOpts {
        mat,
        err,
        label: label.to_string(),
        tempr,
        errmax,
        errint,
        cards,
        grid,
        output: parse_mode(output)?,
    };
    let (e, o) = (get(endf), options(threads)?);
    run(py, || api::reconr(&e, &r, &o)).map(Tape::from_output)
}

/// Doppler-broaden and thin the PENDF tape. The output PENDF tape has the
/// mode of the input PENDF tape.
#[pyfunction]
#[pyo3(signature = (endf, pendf, *, mat, temperatures, errthn, restart=false, bootstrap=false,
                    temp1=None, thnmax=None, errmax=None, errint=None, threads=None))]
#[allow(clippy::too_many_arguments)]
fn broadr(
    py: Python<'_>,
    endf: &Bound<'_, Tape>,
    pendf: &Bound<'_, Tape>,
    mat: i32,
    temperatures: Vec<f64>,
    errthn: f64,
    restart: bool,
    bootstrap: bool,
    temp1: Option<f64>,
    thnmax: Option<f64>,
    errmax: Option<f64>,
    errint: Option<f64>,
    threads: Option<i64>,
) -> PyResult<Tape> {
    let b = BroadrOpts { mat, temperatures, errthn, restart, bootstrap, temp1, thnmax, errmax, errint };
    let (e, p, o) = (get(endf), get(pendf), options(threads)?);
    run(py, || api::broadr(&e, &p, &b, &o)).map(Tape::from_output)
}

/// Unresolved-resonance self-shielded cross sections. The output PENDF
/// tape has the mode of the input PENDF tape.
#[pyfunction]
#[pyo3(signature = (endf, pendf, *, mat, temperatures, sigma_zeros, print=false, threads=None))]
#[allow(clippy::too_many_arguments)]
fn unresr(
    py: Python<'_>,
    endf: &Bound<'_, Tape>,
    pendf: &Bound<'_, Tape>,
    mat: i32,
    temperatures: Vec<f64>,
    sigma_zeros: Vec<f64>,
    print: bool,
    threads: Option<i64>,
) -> PyResult<Tape> {
    let u = UnresrOpts { mat, temperatures, sigma_zeros, print };
    let (e, p, o) = (get(endf), get(pendf), options(threads)?);
    run(py, || api::unresr(&e, &p, &u, &o)).map(Tape::from_output)
}

// ---------------------------------------------------------------------------
// heatr, gaspr

/// Heating (KERMA) and damage energy production. Returns the output PENDF
/// tape (in the mode of the input PENDF tape), or, with `plot=True`, the
/// tuple (PENDF tape, plot tape). `q_values` is a list of (MT, Q in eV).
#[pyfunction]
#[pyo3(signature = (endf, pendf, *, mat, partial_kermas=Vec::new(), q_values=Vec::new(), ntemp=0,
                    local=false, iprint=0, ed=None, plot=false, threads=None))]
#[allow(clippy::too_many_arguments)]
fn heatr<'py>(
    py: Python<'py>,
    endf: &Bound<'py, Tape>,
    pendf: &Bound<'py, Tape>,
    mat: i32,
    partial_kermas: Vec<i32>,
    q_values: Vec<(i32, f64)>,
    ntemp: i32,
    local: bool,
    iprint: i32,
    ed: Option<f64>,
    plot: bool,
    threads: Option<i64>,
) -> PyResult<Bound<'py, PyAny>> {
    if q_values.iter().any(|&(_, q)| !(q < 99e6)) {
        return Err(PyValueError::new_err("heatr: a variable Q value (Q >= 99e6) is not supported"));
    }
    let h = HeatrOpts { mat, partial_kermas, q_values, ntemp, local, iprint, ed, plot };
    let (e, p, o) = (get(endf), get(pendf), options(threads)?);
    let r = run(py, || api::heatr(&e, &p, &h, &o))?;
    let tape = Tape::from_run(r.tape, &r.listing, &r.terminal);
    match r.plot {
        Some(pl) => Ok((tape, Tape::from_run(pl, &r.listing, &r.terminal)).into_pyobject(py)?.into_any()),
        None => Ok(Bound::new(py, tape)?.into_any()),
    }
}

/// Gas production (MT203 to MT207). The output PENDF tape has the mode of
/// the input PENDF tape.
#[pyfunction]
#[pyo3(signature = (endf, pendf, *, threads=None))]
fn gaspr(py: Python<'_>, endf: &Bound<'_, Tape>, pendf: &Bound<'_, Tape>, threads: Option<i64>) -> PyResult<Tape> {
    let (e, p, o) = (get(endf), get(pendf), options(threads)?);
    run(py, || api::gaspr(&e, &p, &o)).map(Tape::from_output)
}

// ---------------------------------------------------------------------------
// thermr, purr

/// Thermal scattering cross sections and distributions. `thermal` is the
/// thermal scattering tape (MF7, for example from `leapr`), or None (for a
/// free gas). The output PENDF tape has the mode of the input PENDF tape.
#[pyfunction]
#[pyo3(signature = (thermal, pendf, *, mat, temperatures, nbin, iinc, mtref, tol, emax, mat_thermal=0,
                    icoh=0, iform=None, natom=None, iprint=0, threads=None))]
#[allow(clippy::too_many_arguments)]
fn thermr(
    py: Python<'_>,
    thermal: Option<Bound<'_, Tape>>,
    pendf: &Bound<'_, Tape>,
    mat: i32,
    temperatures: Vec<f64>,
    nbin: i32,
    iinc: i32,
    mtref: i32,
    tol: f64,
    emax: f64,
    mat_thermal: i32,
    icoh: i32,
    iform: Option<i32>,
    natom: Option<i32>,
    iprint: i32,
    threads: Option<i64>,
) -> PyResult<Tape> {
    let t = ThermrOpts { mat_thermal, mat, nbin, temperatures, iinc, icoh, iform, natom, mtref, iprint, tol, emax };
    let (th, p, o) = (thermal.as_ref().map(get), get(pendf), options(threads)?);
    run(py, || api::thermr(th.as_ref(), &p, &t, &o)).map(Tape::from_output)
}

/// Probability tables for the unresolved range. The output PENDF tape has
/// the mode of the input PENDF tape.
#[pyfunction]
#[pyo3(signature = (endf, pendf, *, mat, temperatures, sigma_zeros, nbin, nladr, iprint=1, nunx=0,
                    threads=None))]
#[allow(clippy::too_many_arguments)]
fn purr(
    py: Python<'_>,
    endf: &Bound<'_, Tape>,
    pendf: &Bound<'_, Tape>,
    mat: i32,
    temperatures: Vec<f64>,
    sigma_zeros: Vec<f64>,
    nbin: i32,
    nladr: i32,
    iprint: i32,
    nunx: i32,
    threads: Option<i64>,
) -> PyResult<Tape> {
    let u = PurrOpts { mat, temperatures, sigma_zeros, nbin, nladr, iprint, nunx };
    let (e, p, o) = (get(endf), get(pendf), options(threads)?);
    run(py, || api::purr(&e, &p, &u, &o)).map(Tape::from_output)
}

// ---------------------------------------------------------------------------
// leapr

/// A leapr temperature from a dict (the keys are the `LeaprTemp` fields).
fn leapr_temp(d: &Bound<'_, PyAny>) -> PyResult<LeaprTemp> {
    let d = d.cast::<PyDict>().map_err(|_| PyValueError::new_err("leapr: a temperature must be a dict"))?;
    let mut t = LeaprTemp::default();
    let mut has_temperature = false;
    for (k, v) in d.iter() {
        let k: String = k.extract()?;
        match k.as_str() {
            "temperature" => {
                t.temperature = v.extract()?;
                has_temperature = true;
            }
            "delta" => t.delta = v.extract()?,
            "rho" => t.rho = v.extract()?,
            "twt" => t.twt = v.extract()?,
            "c" => t.c = v.extract()?,
            "tbeta" => t.tbeta = v.extract()?,
            "oscillators" => t.oscillators = v.extract()?,
            "dka" => t.dka = v.extract()?,
            "ska" => t.ska = v.extract()?,
            "cfrac" => t.cfrac = v.extract()?,
            _ => return Err(PyValueError::new_err(format!("leapr: unknown temperature key {:?}", k))),
        }
    }
    if !has_temperature {
        return Err(PyValueError::new_err("leapr: a temperature dict needs the key \"temperature\""));
    }
    Ok(t)
}

fn leapr_temps(l: &Bound<'_, PyAny>) -> PyResult<Vec<LeaprTemp>> {
    l.try_iter()?.map(|d| leapr_temp(&d?)).collect()
}

/// The leapr secondary scatterer from a dict (the keys are the
/// `LeaprSecondary` fields).
fn leapr_secondary(d: &Bound<'_, PyAny>) -> PyResult<LeaprSecondary> {
    let d = d.cast::<PyDict>().map_err(|_| PyValueError::new_err("leapr: secondary must be a dict"))?;
    let mut s = LeaprSecondary::default();
    for (k, v) in d.iter() {
        let k: String = k.extract()?;
        match k.as_str() {
            "b7" => s.b7 = v.extract()?,
            "aws" => s.aws = v.extract()?,
            "sps" => s.sps = v.extract()?,
            "mss" => s.mss = v.extract()?,
            "temperatures" => s.temperatures = leapr_temps(&v)?,
            _ => return Err(PyValueError::new_err(format!("leapr: unknown secondary key {:?}", k))),
        }
    }
    Ok(s)
}

/// Compute the thermal scattering law S(alpha,beta). Returns the ENDF File 7
/// tape. `temperatures` is a list of dicts with the keys temperature,
/// delta, rho, twt, c, tbeta, oscillators (a list of (energy, weight)), dka,
/// ska and cfrac (all but temperature are 0 or empty if not given).
/// `secondary` is None or a dict with the keys b7, aws, sps, mss and
/// temperatures.
#[pyfunction]
#[pyo3(signature = (*, mat, za, awr, spr, npr, alpha, beta, temperatures, title="", iprint=1, nphon=100,
                    isabt=0, ilog=0, smin=1.0e-75, iel=0, ncold=0, nsk=0, secondary=None, lat=0,
                    comments=Vec::new(), output="binary", threads=None))]
#[allow(clippy::too_many_arguments)]
fn leapr(
    py: Python<'_>,
    mat: i32,
    za: f64,
    awr: f64,
    spr: f64,
    npr: i32,
    alpha: Vec<f64>,
    beta: Vec<f64>,
    temperatures: &Bound<'_, PyAny>,
    title: &str,
    iprint: i32,
    nphon: i32,
    isabt: i32,
    ilog: i32,
    smin: f64,
    iel: i32,
    ncold: i32,
    nsk: i32,
    secondary: Option<&Bound<'_, PyAny>>,
    lat: i32,
    comments: Vec<String>,
    output: &str,
    threads: Option<i64>,
) -> PyResult<Tape> {
    let temperatures = leapr_temps(temperatures)?;
    let secondary = secondary.map(leapr_secondary).transpose()?;
    if let Some(s) = &secondary {
        if !(s.b7 > 0.0) && s.temperatures.len() != temperatures.len() {
            return Err(PyValueError::new_err(
                "leapr: the secondary scatterer needs the same number of temperatures",
            ));
        }
    }
    let l = LeaprOpts {
        title: title.to_string(),
        iprint,
        nphon,
        mat,
        za,
        isabt,
        ilog,
        smin,
        awr,
        spr,
        npr,
        iel,
        ncold,
        nsk,
        secondary,
        alpha,
        beta,
        lat,
        temperatures,
        comments,
        output: parse_mode(output)?,
    };
    let o = options(threads)?;
    run(py, || api::leapr(&l, &o)).map(Tape::from_output)
}

// ---------------------------------------------------------------------------
// mixr, resxsr

/// Mix the cross sections of materials on PENDF tapes. `materials` has one
/// (MAT, weight) for each tape, in order; `mts` are the MT numbers to mix.
#[pyfunction]
#[pyo3(signature = (tapes, *, materials, mts, temperature, mat, za, awr, description="", output="binary",
                    threads=None))]
#[allow(clippy::too_many_arguments)]
fn mixr(
    py: Python<'_>,
    tapes: Vec<Bound<'_, Tape>>,
    materials: Vec<(i32, f64)>,
    mts: Vec<i32>,
    temperature: f64,
    mat: i32,
    za: f64,
    awr: f64,
    description: &str,
    output: &str,
    threads: Option<i64>,
) -> PyResult<Tape> {
    if tapes.is_empty() || tapes.len() > 10 {
        return Err(PyValueError::new_err("mixr: 1 to 10 tapes"));
    }
    if materials.len() != tapes.len() {
        return Err(PyValueError::new_err("mixr: one material for each tape"));
    }
    if mts.is_empty() || mts.len() > 20 {
        return Err(PyValueError::new_err("mixr: 1 to 20 MT numbers"));
    }
    let m = MixrOpts {
        mts,
        materials,
        temperature,
        mat,
        za,
        awr,
        description: description.to_string(),
        output: parse_mode(output)?,
    };
    let ts: Vec<tape::Tape> = tapes.iter().map(get).collect();
    let o = options(threads)?;
    run(py, || {
        let refs: Vec<&tape::Tape> = ts.iter().collect();
        api::mixr(&refs, &m, &o)
    })
    .map(Tape::from_output)
}

/// A RESXS resonance cross section file (CCCC format, a binary tape).
/// `materials` is a list of (name, MAT, index in `tapes`).
#[pyfunction]
#[pyo3(signature = (tapes, *, materials, maxt, efirst, elast, eps, user="", version=0, text=Vec::new(),
                    threads=None))]
#[allow(clippy::too_many_arguments)]
fn resxsr(
    py: Python<'_>,
    tapes: Vec<Bound<'_, Tape>>,
    materials: Vec<(String, i32, usize)>,
    maxt: i32,
    efirst: f64,
    elast: f64,
    eps: f64,
    user: &str,
    version: i32,
    text: Vec<String>,
    threads: Option<i64>,
) -> PyResult<Tape> {
    if let Some((_, _, i)) = materials.iter().find(|m| m.2 >= tapes.len()) {
        return Err(PyValueError::new_err(format!("resxsr: no tape {}", i)));
    }
    let x = ResxsrOpts { materials, maxt, efirst, elast, eps, user: user.to_string(), version, text };
    let ts: Vec<tape::Tape> = tapes.iter().map(get).collect();
    let o = options(threads)?;
    run(py, || {
        let refs: Vec<&tape::Tape> = ts.iter().collect();
        api::resxsr(&refs, &x, &o)
    })
    .map(Tape::from_output)
}

// ---------------------------------------------------------------------------
// gaminr, groupr

/// Multigroup photon interaction cross sections. `endf` is the photon ENDF
/// tape, `pendf` its PENDF tape. Each material in `materials` uses the
/// reaction list `reactions` (a list of (MF, MT, name)); with `auto=True`
/// all the standard reactions follow the list. Returns the GENDF tape.
#[pyfunction]
#[pyo3(signature = (endf, pendf, *, materials, igg, iwt, lord, title="", iprint=1, groups=Vec::new(),
                    weight=Vec::new(), reactions=Vec::new(), auto=true, output="binary", threads=None))]
#[allow(clippy::too_many_arguments)]
fn gaminr(
    py: Python<'_>,
    endf: &Bound<'_, Tape>,
    pendf: &Bound<'_, Tape>,
    materials: Vec<i32>,
    igg: i32,
    iwt: i32,
    lord: i32,
    title: &str,
    iprint: i32,
    groups: Vec<f64>,
    weight: Vec<f64>,
    reactions: Vec<(i32, i32, String)>,
    auto: bool,
    output: &str,
    threads: Option<i64>,
) -> PyResult<Tape> {
    if materials.is_empty() || materials.iter().any(|&m| m <= 0) {
        return Err(PyValueError::new_err("gaminr: one or more materials, each positive"));
    }
    if reactions.iter().any(|r| r.0 <= 0) {
        return Err(PyValueError::new_err("gaminr: a reaction MF must be positive"));
    }
    let g = GaminrOpts {
        materials,
        igg,
        iwt,
        lord,
        iprint,
        title: title.to_string(),
        groups,
        weight,
        reactions,
        auto,
        output: parse_mode(output)?,
    };
    let (e, p, o) = (get(endf), get(pendf), options(threads)?);
    run(py, || api::gaminr(&e, &p, &g, &o)).map(Tape::from_output)
}

/// The groupr flux calculator input from a dict (the keys are the
/// `GrouprFlux` fields).
fn groupr_flux(d: &Bound<'_, PyAny>) -> PyResult<GrouprFlux> {
    let d = d.cast::<PyDict>().map_err(|_| PyValueError::new_err("groupr: flux must be a dict"))?;
    let mut f = GrouprFlux::default();
    for (k, v) in d.iter() {
        let k: String = k.extract()?;
        match k.as_str() {
            "fehi" => f.fehi = v.extract()?,
            "sigpot" => f.sigpot = v.extract()?,
            "nflmax" => f.nflmax = v.extract()?,
            "jsigz" => f.jsigz = v.extract()?,
            "alpha2" => f.alpha2 = v.extract()?,
            "sam" => f.sam = v.extract()?,
            "beta" => f.beta = v.extract()?,
            "alpha3" => f.alpha3 = v.extract()?,
            "gamma" => f.gamma = v.extract()?,
            _ => return Err(PyValueError::new_err(format!("groupr: unknown flux key {:?}", k))),
        }
    }
    Ok(f)
}

/// Multigroup cross sections (GENDF) for one material. `reactions` is the
/// list of (MF, MT or None for all the reactions of MF, name) for each
/// temperature. `flux` (a dict with the keys fehi, sigpot, nflmax, jsigz,
/// alpha2, sam, beta, alpha3 and gamma) is needed when (and only when)
/// `iwt` is negative. Returns the GENDF tape.
#[pyfunction]
#[pyo3(signature = (endf, pendf, *, mat, ign, igg, iwt, lord, temperatures, sigma_zeros, reactions, title="",
                    iprint=1, ismooth=1, neutron_groups=Vec::new(), gamma_groups=Vec::new(),
                    weight=Vec::new(), flux=None, output="binary", threads=None))]
#[allow(clippy::too_many_arguments)]
fn groupr(
    py: Python<'_>,
    endf: &Bound<'_, Tape>,
    pendf: &Bound<'_, Tape>,
    mat: i32,
    ign: i32,
    igg: i32,
    iwt: i32,
    lord: i32,
    temperatures: Vec<f64>,
    sigma_zeros: Vec<f64>,
    reactions: Vec<(i32, Option<i32>, String)>,
    title: &str,
    iprint: i32,
    ismooth: i32,
    neutron_groups: Vec<f64>,
    gamma_groups: Vec<f64>,
    weight: Vec<f64>,
    flux: Option<Bound<'_, PyAny>>,
    output: &str,
    threads: Option<i64>,
) -> PyResult<Tape> {
    if mat <= 0 {
        return Err(PyValueError::new_err("groupr: the material must be positive"));
    }
    if iwt == 0 {
        return Err(PyValueError::new_err("groupr: iwt 0 (the flux from a tape) is not supported"));
    }
    if (iwt < 0) != flux.is_some() {
        return Err(PyValueError::new_err("groupr: flux is needed when (and only when) iwt is negative"));
    }
    if temperatures.is_empty() || sigma_zeros.is_empty() {
        return Err(PyValueError::new_err("groupr: no temperature or sigma zero"));
    }
    if reactions.iter().any(|r| r.0 <= 0) {
        return Err(PyValueError::new_err("groupr: a reaction MF must be positive"));
    }
    let g = GrouprOpts {
        mat,
        ign,
        igg,
        iwt,
        lord,
        iprint,
        ismooth,
        title: title.to_string(),
        temperatures,
        sigma_zeros,
        neutron_groups,
        gamma_groups,
        weight,
        flux: flux.as_ref().map(groupr_flux).transpose()?,
        reactions,
        output: parse_mode(output)?,
    };
    let (e, p, o) = (get(endf), get(pendf), options(threads)?);
    run(py, || api::groupr(&e, &p, &g, &o)).map(Tape::from_output)
}

// ---------------------------------------------------------------------------
// matxsr

/// A MATXS file (the multigroup library that TRANSX reads). `neutron`,
/// `proton`, ..., `photonuclear` are GROUPR tapes for these incident
/// particles, `photoatomic` is a GAMINR tape. `particles` is a list of (name,
/// number of groups), `data_types` of (name, input particle, output particle)
/// with the names of the particles, and `materials` of (name, MAT) or (name,
/// MAT, MAT of the photoatomic data).
#[pyfunction]
#[pyo3(signature = (neutron=None, *, particles, data_types, materials, photoatomic=None, proton=None,
                    deuteron=None, triton=None, he3=None, alpha=None, photonuclear=None, version=0, user="",
                    text=Vec::new(), output="binary", threads=None))]
#[allow(clippy::too_many_arguments)]
fn matxsr(
    py: Python<'_>,
    neutron: Option<Bound<'_, Tape>>,
    particles: Vec<(String, i32)>,
    data_types: Vec<(String, String, String)>,
    materials: Vec<Bound<'_, PyAny>>,
    photoatomic: Option<Bound<'_, Tape>>,
    proton: Option<Bound<'_, Tape>>,
    deuteron: Option<Bound<'_, Tape>>,
    triton: Option<Bound<'_, Tape>>,
    he3: Option<Bound<'_, Tape>>,
    alpha: Option<Bound<'_, Tape>>,
    photonuclear: Option<Bound<'_, Tape>>,
    version: i32,
    user: &str,
    text: Vec<String>,
    output: &str,
    threads: Option<i64>,
) -> PyResult<Tape> {
    for (what, n, max) in
        [("particles", particles.len(), 10), ("data types", data_types.len(), 10), ("materials", materials.len(), 250)]
    {
        if n < 1 || n > max {
            return Err(PyValueError::new_err(format!("matxsr: 1 to {} {}", max, what)));
        }
    }
    let index = |name: &str| {
        particles
            .iter()
            .position(|p| p.0 == name)
            .ok_or_else(|| PyValueError::new_err(format!("matxsr: no particle {:?}", name)))
    };
    let data_types =
        data_types.iter().map(|(n, i, j)| Ok((n.clone(), index(i)?, index(j)?))).collect::<PyResult<Vec<_>>>()?;
    let materials = materials
        .iter()
        .map(|m| match m.extract::<(String, i32)>() {
            Ok((n, mat)) => Ok((n, mat, None)),
            Err(_) => m.extract::<(String, i32, Option<i32>)>(),
        })
        .collect::<PyResult<Vec<_>>>()?;
    let x = MatxsrOpts { version, user: user.to_string(), text, particles, data_types, materials, output: parse_mode(output)? };
    let ts = [neutron, photoatomic, proton, deuteron, triton, he3, alpha, photonuclear].map(|t| t.as_ref().map(get));
    let o = options(threads)?;
    run(py, || {
        let [neutron, photoatomic, proton, deuteron, triton, he3, alpha, photonuclear] = ts.each_ref().map(|t| t.as_ref());
        let t = MatxsrTapes { neutron, photoatomic, proton, deuteron, triton, he3, alpha, photonuclear };
        api::matxsr(&t, &x, &o)
    })
    .map(Tape::from_output)
}

// ---------------------------------------------------------------------------
// wimsr

/// One material of a library for the reactor codes WIMS-D and WIMS-E, from a
/// GROUPR tape. `glam` has the Goldstein lambda of each resonance group.
/// `groups` is (number of groups, fast groups, resonance groups) with the
/// reference group as an optional fourth number, or None for the 69 groups.
/// `burnup` is None, "suppress", or (energy per fission, list): the list has
/// (WIMS identifier, number) for the capture product (yield), the decay
/// product (decay constant) and each fission product (yield).
#[pyfunction]
#[pyo3(signature = (gendf, *, mat, rdfid, glam, iverw=4, groups=None, burnup=None, ntemp=0, nsigz=0, sgref=1e10,
                    ires=0, sigp=0.0, mti=0, mtc=0, ip1opt=1, inorf=0, isof=0, ifprod=0, p1flx=Vec::new(),
                    iprint=0, threads=None))]
#[allow(clippy::too_many_arguments)]
fn wimsr(
    py: Python<'_>,
    gendf: &Bound<'_, Tape>,
    mat: i32,
    rdfid: f64,
    glam: Vec<f64>,
    iverw: i32,
    groups: Option<Vec<i32>>,
    burnup: Option<Bound<'_, PyAny>>,
    ntemp: i32,
    nsigz: i32,
    sgref: f64,
    ires: i32,
    sigp: f64,
    mti: i32,
    mtc: i32,
    ip1opt: i32,
    inorf: i32,
    isof: i32,
    ifprod: i32,
    p1flx: Vec<f64>,
    iprint: i32,
    threads: Option<i64>,
) -> PyResult<Tape> {
    let groups = match groups.as_deref() {
        None => None,
        Some(&[ngnd, nfg, nrg]) => Some(WimsrGroups { ngnd, nfg, nrg, igref: None }),
        Some(&[ngnd, nfg, nrg, igref]) => Some(WimsrGroups { ngnd, nfg, nrg, igref: Some(igref) }),
        Some(_) => return Err(PyValueError::new_err("wimsr: groups has 3 or 4 numbers")),
    };
    let (ngnd, nrg) = groups.map_or((69, 13), |g| (g.ngnd, g.nrg));
    if glam.len() as i32 != nrg {
        return Err(PyValueError::new_err(format!("wimsr: one lambda for each resonance group ({})", nrg)));
    }
    if p1flx.len() as i32 > ngnd {
        return Err(PyValueError::new_err(format!("wimsr: more currents than groups ({})", ngnd)));
    }
    let burnup = match burnup {
        None => WimsrBurnup::Empty,
        Some(b) => match b.extract::<String>() {
            Ok(s) if s == "suppress" => WimsrBurnup::Suppress,
            Ok(s) => return Err(PyValueError::new_err(format!("wimsr: burnup {:?}", s))),
            Err(_) => {
                let (efiss, v) = b.extract::<(f64, Vec<(i32, f64)>)>()?;
                match v.as_slice() {
                    [capture, decay, fission @ ..] => {
                        WimsrBurnup::Data { efiss, capture: *capture, decay: *decay, fission: fission.to_vec() }
                    }
                    _ => return Err(PyValueError::new_err("wimsr: burnup needs a capture and a decay product")),
                }
            }
        },
    };
    let x = WimsrOpts {
        iprint,
        iverw,
        groups,
        mat,
        rdfid,
        burnup,
        ntemp,
        nsigz,
        sgref,
        ires,
        sigp,
        mti,
        mtc,
        ip1opt,
        inorf,
        isof,
        ifprod,
        glam,
        p1flx,
    };
    let g = get(gendf);
    let o = options(threads)?;
    run(py, || api::wimsr(&g, &x, &o)).map(Tape::from_output)
}

// ---------------------------------------------------------------------------
// ccccr

/// `("flux")`, `("none")`, `("input", [flux of each group])` or
/// `("matrix", [spectrum number of each group])`.
fn ccccr_chi(chi: Option<&Bound<'_, PyAny>>) -> PyResult<CcccrChi> {
    let Some(chi) = chi else { return Ok(CcccrChi::Flux) };
    let bad = |s: &str| PyValueError::new_err(format!("ccccr: chi {:?}", s));
    if let Ok(s) = chi.extract::<String>() {
        return match s.as_str() {
            "flux" => Ok(CcccrChi::Flux),
            "none" => Ok(CcccrChi::None),
            _ => Err(bad(&s)),
        };
    }
    let (kind, v) = chi.extract::<(String, Bound<'_, PyAny>)>()?;
    match kind.as_str() {
        "input" => Ok(CcccrChi::InputFlux(v.extract()?)),
        "matrix" => Ok(CcccrChi::Matrix(v.extract()?)),
        _ => Err(bad(&kind)),
    }
}

/// The CCCC-IV files ISOTXS, BRKOXS and DLAYXS, from a GROUPR tape. Each
/// isotope is (name, absolute name, source, identification, MAT, potential
/// scattering cross section). `isotxs` has, for each isotope, (class, atomic
/// weight, energy per fission, energy per capture, temperature, potential
/// scattering cross section, density). `brkoxs` is (temperatures, sigma
/// zeros): each is a list, or n for the first n on the tape. The result is
/// (isotxs, brkoxs, dlayxs), with None for a file that was not asked for.
#[pyfunction]
#[pyo3(signature = (gendf, *, ngroup, isotopes, isotxs=None, brkoxs=None, dlayxs=false, maxord=0, ifopt=1,
                    chi=None, nsblok=1, maxup=0, maxdn=None, version=0, user="", title="", print=false, threads=None))]
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn ccccr(
    py: Python<'_>,
    gendf: &Bound<'_, Tape>,
    ngroup: i32,
    isotopes: Vec<(String, String, String, String, i32, f64)>,
    isotxs: Option<Vec<(i32, f64, f64, f64, f64, f64, f64)>>,
    brkoxs: Option<(Bound<'_, PyAny>, Bound<'_, PyAny>)>,
    dlayxs: bool,
    maxord: i32,
    ifopt: i32,
    chi: Option<Bound<'_, PyAny>>,
    nsblok: i32,
    maxup: i32,
    maxdn: Option<i32>,
    version: i32,
    user: &str,
    title: &str,
    print: bool,
    threads: Option<i64>,
) -> PyResult<(Option<Tape>, Option<Tape>, Option<Tape>)> {
    let values = |v: &Bound<'_, PyAny>| match v.extract::<i32>() {
        Ok(n) => Ok(CcccrValues::First(n)),
        Err(_) => v.extract().map(CcccrValues::List),
    };
    let chi = ccccr_chi(chi.as_ref())?;
    let x = CcccrOpts {
        print,
        version,
        user: user.to_string(),
        title: title.to_string(),
        ngroup,
        maxord,
        ifopt,
        isotopes: isotopes
            .into_iter()
            .map(|(name, absolute, source, id, mat, xspo)| CcccrIsotope { name, absolute, source, id, mat, xspo })
            .collect(),
        isotxs: isotxs.map(|v| CcccrIsotxs {
            nsblok,
            maxup,
            maxdn: maxdn.unwrap_or(ngroup),
            chi,
            data: v
                .into_iter()
                .map(|(kbr, amass, efiss, ecapt, temp, sigpot, adens)| CcccrIsotopeData {
                    kbr,
                    amass,
                    efiss,
                    ecapt,
                    temp,
                    sigpot,
                    adens,
                })
                .collect(),
        }),
        brkoxs: match &brkoxs {
            None => None,
            Some((t, z)) => Some(CcccrBrkoxs { temperatures: values(t)?, sigma_zeros: values(z)? }),
        },
        dlayxs,
    };
    x.check().map_err(|m| PyValueError::new_err(format!("ccccr: {}", m)))?;
    let (g, o) = (get(gendf), options(threads)?);
    let r = run(py, || api::ccccr(&g, &x, &o))?;
    let tape = |t: Option<tape::Tape>| t.map(|t| Tape::from_run(t, &r.listing, &r.terminal));
    Ok((tape(r.isotxs), tape(r.brkoxs), tape(r.dlayxs)))
}

// ---------------------------------------------------------------------------
// dtfr, powr

/// DTF format tables from a GENDF tape (`pendf` can be None). `edits` is a
/// list of (position, MT, multiplicity); `materials` is a list of (name,
/// MAT, sigma zero index, temperature). Returns the output tape (text), or,
/// with `plot=True`, the tuple (output tape, plot tape).
#[pyfunction]
#[pyo3(signature = (gendf, pendf, *, materials, iprint=0, ifilm=0, iedit=0, nlmax=0, ng=0, iptotl=0,
                    ipingp=0, itabl=0, nthrm=0, mti=0, mtc=0, nlc=0, edit_names=Vec::new(),
                    edits=Vec::new(), nptabl=0, ngp=0, plot=false, threads=None))]
#[allow(clippy::too_many_arguments)]
fn dtfr<'py>(
    py: Python<'py>,
    gendf: &Bound<'py, Tape>,
    pendf: Option<Bound<'py, Tape>>,
    materials: Vec<(String, i32, i32, f64)>,
    iprint: i32,
    ifilm: i32,
    iedit: i32,
    nlmax: i32,
    ng: i32,
    iptotl: i32,
    ipingp: i32,
    itabl: i32,
    nthrm: i32,
    mti: i32,
    mtc: i32,
    nlc: i32,
    edit_names: Vec<String>,
    edits: Vec<(i32, i32, i32)>,
    nptabl: i32,
    ngp: i32,
    plot: bool,
    threads: Option<i64>,
) -> PyResult<Bound<'py, PyAny>> {
    if materials.iter().any(|m| m.1 == 0) {
        return Err(PyValueError::new_err("dtfr: a material must not be 0"));
    }
    let d = DtfrOpts {
        iprint,
        ifilm,
        iedit,
        nlmax,
        ng,
        iptotl,
        ipingp,
        itabl,
        nthrm,
        mti,
        mtc,
        nlc,
        edit_names,
        edits,
        nptabl,
        ngp,
        materials,
        plot,
    };
    let (g, p, o) = (get(gendf), pendf.as_ref().map(get), options(threads)?);
    let r = run(py, || api::dtfr(&g, p.as_ref(), &d, &o))?;
    let tape = Tape::from_run(r.tape, &r.listing, &r.terminal);
    match r.plot {
        Some(pl) => Ok((tape, Tape::from_run(pl, &r.listing, &r.terminal)).into_pyobject(py)?.into_any()),
        None => Ok(Bound::new(py, tape)?.into_any()),
    }
}

/// A dict as a list of (key, value), with a check that the keys are in
/// `keys` and that `mat` is there.
fn powr_items<'py>(d: &Bound<'py, PyAny>, keys: &[&str]) -> PyResult<Vec<(String, Bound<'py, PyAny>)>> {
    let d = d.cast::<PyDict>().map_err(|_| PyValueError::new_err("powr: a material must be a dict"))?;
    let mut items = Vec::new();
    for (k, v) in d.iter() {
        let k: String = k.extract()?;
        if !keys.contains(&k.as_str()) {
            return Err(PyValueError::new_err(format!("powr: unknown material key {:?}", k)));
        }
        items.push((k, v));
    }
    if !items.iter().any(|(k, _)| k == "mat") {
        return Err(PyValueError::new_err("powr: a material dict needs the key \"mat\""));
    }
    Ok(items)
}

/// A powr fast library material from a dict (the keys are the `PowrFast`
/// fields).
fn powr_fast(d: &Bound<'_, PyAny>) -> PyResult<PowrFast> {
    let mut m = PowrFast::default();
    for (k, v) in powr_items(d, &["mat", "rtemp", "iff", "nsgz", "izref", "name", "fission_spectrum"])? {
        match k.as_str() {
            "mat" => m.mat = v.extract()?,
            "rtemp" => m.rtemp = v.extract()?,
            "iff" => m.iff = v.extract()?,
            "nsgz" => m.nsgz = v.extract()?,
            "izref" => m.izref = v.extract()?,
            "name" => m.name = v.extract()?,
            _ => m.fission_spectrum = v.extract()?,
        }
    }
    if m.mat <= 0 {
        return Err(PyValueError::new_err("powr: a material must be positive"));
    }
    Ok(m)
}

/// A powr thermal library material from a dict (the keys are the
/// `PowrThermal` fields).
fn powr_thermal(d: &Bound<'_, PyAny>) -> PyResult<PowrThermal> {
    let mut m = PowrThermal::default();
    for (k, v) in powr_items(d, &["mat", "idtemp", "name", "itrc", "mti", "mtc", "values"])? {
        match k.as_str() {
            "mat" => m.mat = v.extract()?,
            "idtemp" => m.idtemp = v.extract()?,
            "name" => m.name = v.extract()?,
            "itrc" => m.itrc = v.extract()?,
            "mti" => m.mti = v.extract()?,
            "mtc" => m.mtc = v.extract()?,
            _ => m.values = v.extract()?,
        }
    }
    if m.mat == 0 {
        return Err(PyValueError::new_err("powr: a material must not be 0"));
    }
    if m.values.len() > 8 {
        return Err(PyValueError::new_err("powr: more than 8 values"));
    }
    Ok(m)
}

/// The materials of powr lib 1 or 2, made with `f`.
fn powr_list<T>(
    materials: &Option<Bound<'_, PyAny>>,
    cards: &Option<String>,
    f: fn(&Bound<'_, PyAny>) -> PyResult<T>,
) -> PyResult<Vec<T>> {
    match (materials, cards) {
        (Some(m), None) => m.try_iter()?.map(|d| f(&d?)).collect(),
        _ => Err(PyValueError::new_err("powr: lib 1 and 2 take materials (and no cards)")),
    }
}

/// Input for the EPRI-CELL and EPRI-CPM codes from a GENDF tape. `lib` 1
/// (fast) and 2 (thermal) take `materials`, a list of dicts (lib 1 keys:
/// mat, rtemp, iff, nsgz, izref, name, fission_spectrum; lib 2 keys: mat,
/// idtemp, name, itrc, mti, mtc, values). `lib` 3 (CPM) takes `cards`, the
/// deck cards after card 2. Returns the output tape (text).
#[pyfunction]
#[pyo3(signature = (gendf, *, lib, materials=None, cards=None, iprint=0, iclaps=0, threads=None))]
#[allow(clippy::too_many_arguments)]
fn powr(
    py: Python<'_>,
    gendf: &Bound<'_, Tape>,
    lib: i32,
    materials: Option<Bound<'_, PyAny>>,
    cards: Option<String>,
    iprint: i32,
    iclaps: i32,
    threads: Option<i64>,
) -> PyResult<Tape> {
    let lib = match lib {
        1 => PowrLib::Fast(powr_list(&materials, &cards, powr_fast)?),
        2 => PowrLib::Thermal(powr_list(&materials, &cards, powr_thermal)?),
        3 => match (&materials, cards) {
            (None, Some(c)) => PowrLib::Cpm(c),
            _ => return Err(PyValueError::new_err("powr: lib 3 takes cards (and no materials)")),
        },
        _ => return Err(PyValueError::new_err(format!("powr: lib must be 1, 2 or 3, not {}", lib))),
    };
    let p = PowrOpts { lib, iprint, iclaps };
    let (g, o) = (get(gendf), options(threads)?);
    run(py, || api::powr(&g, &p, &o)).map(Tape::from_output)
}

// ---------------------------------------------------------------------------
// errorr

/// Multigroup covariances for one material. `pendf` (ERRORR computes the
/// group cross sections) or `gendf` (ERRORR reads them) must be given;
/// `gendf` is needed for mfcov 31, 35 and 40 and for iread 2.
/// `covariances` is an earlier errorr output tape, with the mode of
/// `output`. `ifissp`, `efmean` and `dap` of None use the NJOY defaults.
/// iread 1 takes `mts`, `ek` (the nek+1 bounds; empty: no derived cross
/// sections) and `akxy` (nmt rows of nmt values for each energy range);
/// iread 2 takes `cross_material`, the (material, MT) pairs. Returns the
/// covariance tape.
#[pyfunction]
#[pyo3(signature = (endf, pendf=None, gendf=None, covariances=None, *, mat, ign=1, iwt=6, iprint=1, irelco=1,
                    mprint=0, tempin=300.0, iread=0, mfcov=33, irespr=1, legord=1, ifissp=None, efmean=None,
                    dap=None, mts=Vec::new(), ek=Vec::new(), akxy=Vec::new(), cross_material=Vec::new(),
                    neutron_groups=Vec::new(), weight=Vec::new(), output="binary", threads=None))]
#[allow(clippy::too_many_arguments)]
fn errorr(
    py: Python<'_>,
    endf: &Bound<'_, Tape>,
    pendf: Option<Bound<'_, Tape>>,
    gendf: Option<Bound<'_, Tape>>,
    covariances: Option<Bound<'_, Tape>>,
    mat: i32,
    ign: i32,
    iwt: i32,
    iprint: i32,
    irelco: i32,
    mprint: i32,
    tempin: f64,
    iread: i32,
    mfcov: i32,
    irespr: i32,
    legord: i32,
    ifissp: Option<i32>,
    efmean: Option<f64>,
    dap: Option<f64>,
    mts: Vec<i32>,
    ek: Vec<f64>,
    akxy: Vec<Vec<f64>>,
    cross_material: Vec<(i32, i32)>,
    neutron_groups: Vec<f64>,
    weight: Vec<f64>,
    output: &str,
    threads: Option<i64>,
) -> PyResult<Tape> {
    let x = ErrorrOpts {
        mat,
        ign,
        iwt,
        iprint,
        irelco,
        mprint,
        tempin,
        iread,
        mfcov,
        irespr,
        legord,
        ifissp,
        efmean,
        dap,
        mts,
        ek,
        akxy,
        cross_material,
        neutron_groups,
        weight,
        output: parse_mode(output)?,
    };
    let e = get(endf);
    let [p, g, c] = [&pendf, &gendf, &covariances].map(|t| t.as_ref().map(get));
    let t = ErrorrTapes { endf: &e, pendf: p.as_ref(), gendf: g.as_ref(), covariances: c.as_ref() };
    x.check(&t).map_err(|m| PyValueError::new_err(format!("errorr: {}", m)))?;
    let o = options(threads)?;
    run(py, || api::errorr(&t, &x, &o)).map(Tape::from_output)
}

// ---------------------------------------------------------------------------
// covr

/// Plots of the covariances on an errorr output tape, or a covariance
/// library. `cases` is a list of (mat, mt, mat1, mt1); values left out are
/// 0 (all MTs of mat). With `library=True` (`matype`, `hlibid`, `hdescr`)
/// returns the covariance library (text); else returns the plot tape for
/// viewr (text), or None with `plot=False`. `levels` are the correlation
/// bounds for `icolor=2`.
#[pyfunction]
#[pyo3(signature = (covariances, *, cases, library=false, matype=3, hlibid=String::new(),
                    hdescr=String::new(), plot=true, icolor=0, levels=Vec::new(), epmin=0.0, irelco=1,
                    noleg=0, nstart=1, ndiv=1, threads=None))]
#[allow(clippy::too_many_arguments)]
fn covr(
    py: Python<'_>,
    covariances: &Bound<'_, Tape>,
    cases: Vec<Vec<i32>>,
    library: bool,
    matype: i32,
    hlibid: String,
    hdescr: String,
    plot: bool,
    icolor: i32,
    levels: Vec<f64>,
    epmin: f64,
    irelco: i32,
    noleg: i32,
    nstart: i32,
    ndiv: i32,
    threads: Option<i64>,
) -> PyResult<Option<Tape>> {
    let mut cs = Vec::new();
    for c in &cases {
        if c.is_empty() || c.len() > 4 {
            return Err(PyValueError::new_err("covr: a case has 1 to 4 values (mat, mt, mat1, mt1)"));
        }
        let v = |i: usize| c.get(i).copied().unwrap_or(0);
        cs.push((v(0), v(1), v(2), v(3)));
    }
    let x = CovrOpts {
        cases: cs,
        library: library.then_some(CovrLibrary { matype, hlibid, hdescr }),
        plot,
        icolor,
        levels,
        epmin,
        irelco,
        noleg,
        nstart,
        ndiv,
    };
    x.check().map_err(|m| PyValueError::new_err(format!("covr: {}", m)))?;
    let (t, o) = (get(covariances), options(threads)?);
    let r = run(py, || api::covr(&t, &x, &o))?;
    Ok(r.library.or(r.plot).map(|tape| Tape::from_run(tape, &r.listing, &r.terminal)))
}

// ---------------------------------------------------------------------------
// plotr

fn plotr_err(m: &str) -> PyErr {
    PyValueError::new_err(format!("plotr: {}", m))
}

/// A dict, or an error that names `what`.
fn plotr_dict<'py>(d: &Bound<'py, PyAny>, what: &str) -> PyResult<Bound<'py, PyDict>> {
    d.cast::<PyDict>().map(|d| d.clone()).map_err(|_| plotr_err(&format!("{} must be a dict", what)))
}

/// The tape data of a curve from a dict (the keys are the `PlotrTapeData`
/// fields).
fn plotr_tape_data(d: &Bound<'_, PyAny>) -> PyResult<PlotrTapeData> {
    let d = plotr_dict(d, "data")?;
    let mut t = PlotrTapeData::new(0, 0, 0, 0, 0);
    let mut found = [false; 5];
    for (k, v) in d.iter() {
        let k: String = k.extract()?;
        match k.as_str() {
            "iverf" => (t.iverf, found[0]) = (v.extract()?, true),
            "tape" => (t.tape, found[1]) = (v.extract()?, true),
            "mat" => (t.mat, found[2]) = (v.extract()?, true),
            "mf" => (t.mf, found[3]) = (v.extract()?, true),
            "mt" => (t.mt, found[4]) = (v.extract()?, true),
            "temperature" => t.temperature = v.extract()?,
            "nth" => t.nth = v.extract()?,
            "ntp" => t.ntp = v.extract()?,
            "nkh" => t.nkh = v.extract()?,
            _ => return Err(plotr_err(&format!("unknown data key {:?}", k))),
        }
    }
    if found.contains(&false) {
        return Err(plotr_err("data needs the keys iverf, tape, mat, mf and mt"));
    }
    Ok(t)
}

/// New axes from a dict (the keys are the `PlotrAxes` fields).
fn plotr_axes(d: &Bound<'_, PyAny>) -> PyResult<PlotrAxes> {
    let d = plotr_dict(d, "axes")?;
    let mut a = PlotrAxes::default();
    for (k, v) in d.iter() {
        let k: String = k.extract()?;
        match k.as_str() {
            "title1" => a.title1 = v.extract()?,
            "title2" => a.title2 = v.extract()?,
            "itype" => a.itype = v.extract()?,
            "jtype" => a.jtype = v.extract()?,
            "igrid" => a.igrid = v.extract()?,
            "ileg" => a.ileg = v.extract()?,
            "xtag" => a.xtag = v.extract()?,
            "ytag" => a.ytag = v.extract()?,
            "x" => a.x = v.extract()?,
            "xlabel" => a.xlabel = v.extract()?,
            "y" => a.y = v.extract()?,
            "ylabel" => a.ylabel = v.extract()?,
            "r" => a.r = v.extract()?,
            "rlabel" => a.rlabel = v.extract()?,
            _ => return Err(plotr_err(&format!("unknown axes key {:?}", k))),
        }
    }
    Ok(a)
}

/// A curve from a dict: the `PlotrCurve` fields, with `data` (a tape data
/// dict, and `second` for a percent difference or ratio plot) or `points`
/// (a list of 2 to 6 values: x, y, y errors, x errors).
fn plotr_curve(d: &Bound<'_, PyAny>) -> PyResult<PlotrCurve> {
    let d = plotr_dict(d, "a curve")?;
    let (mut data, mut second, mut points) = (None, None, None);
    let mut c = PlotrCurve::new(0, PlotrData::Points(Vec::new()));
    let mut has_iplot = false;
    for (k, v) in d.iter() {
        let k: String = k.extract()?;
        match k.as_str() {
            "iplot" => (c.iplot, has_iplot) = (v.extract()?, true),
            "iwcol" => c.iwcol = v.extract()?,
            "factx" => c.factx = v.extract()?,
            "facty" => c.facty = v.extract()?,
            "window" => c.window = v.extract()?,
            "axes" => c.axes = if v.is_none() { None } else { Some(plotr_axes(&v)?) },
            "data" => data = Some(plotr_tape_data(&v)?),
            "second" => second = if v.is_none() { None } else { Some(plotr_tape_data(&v)?) },
            "points" => {
                let p: Vec<Vec<f64>> = v.extract()?;
                let mut pts = Vec::new();
                for q in p {
                    if !(2..=6).contains(&q.len()) {
                        return Err(plotr_err("a point has 2 to 6 values"));
                    }
                    let mut a = [0.0; 6];
                    a[..q.len()].copy_from_slice(&q);
                    pts.push(a);
                }
                points = Some(pts);
            }
            "icon" => c.icon = v.extract()?,
            "isym" => c.isym = v.extract()?,
            "idash" => c.idash = v.extract()?,
            "iccol" => c.iccol = v.extract()?,
            "ithick" => c.ithick = v.extract()?,
            "ishade" => c.ishade = v.extract()?,
            "legend" => c.legend = v.extract()?,
            "tag" => c.tag = v.extract()?,
            "view" => c.view = v.extract()?,
            _ => return Err(plotr_err(&format!("unknown curve key {:?}", k))),
        }
    }
    if !has_iplot {
        return Err(plotr_err("a curve needs the key iplot"));
    }
    c.data = match (data, points) {
        (Some(data), None) => PlotrData::Tape { data, second },
        (None, Some(p)) if second.is_none() => PlotrData::Points(p),
        _ => return Err(plotr_err("a curve needs data (and second) or points")),
    };
    Ok(c)
}

/// Plot ENDF, PENDF or GENDF data from `tapes` (text or binary), or points
/// given here. `curves` is a list of dicts (see `rustjoy.pyi`); in a data
/// dict, `tape` is an index into `tapes`. Returns the plot tape for viewr
/// (text).
#[pyfunction]
#[pyo3(signature = (tapes, *, curves, lori=None, istyle=None, size=None, ipcol=None, threads=None))]
#[allow(clippy::too_many_arguments)]
fn plotr(
    py: Python<'_>,
    tapes: Vec<Bound<'_, Tape>>,
    curves: &Bound<'_, PyAny>,
    lori: Option<i32>,
    istyle: Option<i32>,
    size: Option<f64>,
    ipcol: Option<i32>,
    threads: Option<i64>,
) -> PyResult<Tape> {
    let curves: Vec<PlotrCurve> = curves.try_iter()?.map(|d| plotr_curve(&d?)).collect::<PyResult<_>>()?;
    let x = PlotrOpts { page: PlotrPage { lori, istyle, size, ipcol }, curves };
    x.check(tapes.len()).map_err(|m| plotr_err(&m))?;
    let ts: Vec<tape::Tape> = tapes.iter().map(get).collect();
    let o = options(threads)?;
    run(py, || {
        let refs: Vec<&tape::Tape> = ts.iter().collect();
        api::plotr(&refs, &x, &o)
    })
    .map(Tape::from_output)
}

// ---------------------------------------------------------------------------
// viewr

/// Draw a plot tape (from covr or dtfr, or written by hand in the viewr
/// plot-file format) as PostScript. The plot tape must be text. Returns the
/// PostScript tape (text).
#[pyfunction]
#[pyo3(signature = (plot, *, threads=None))]
fn viewr(py: Python<'_>, plot: &Bound<'_, Tape>, threads: Option<i64>) -> PyResult<Tape> {
    let t = get(plot);
    if t.mode != Mode::Text {
        return Err(PyValueError::new_err("viewr: the plot tape must be text"));
    }
    let o = options(threads)?;
    run(py, || api::viewr(&t, &o)).map(Tape::from_output)
}

// ---------------------------------------------------------------------------
// acer

/// The options that all ACER runs share.
#[allow(clippy::too_many_arguments)]
fn acer_opts(
    hk: &str,
    suff: Option<f64>,
    iprint: Option<i32>,
    mcnpx: bool,
    izaopt: Option<i32>,
    iz_aw: Vec<(i32, f64)>,
    output: &str,
) -> PyResult<AcerOpts> {
    let a = AcerOpts { mcnpx, iprint, output: parse_mode(output)?, suff, izaopt, hk: hk.to_string(), iz_aw };
    a.check().map_err(|m| PyValueError::new_err(format!("acer: {}", m)))?;
    Ok(a)
}

/// The tuple (ACE file, directory), or (ACE file, directory, plot tape).
fn acer_result<'py>(py: Python<'py>, r: AcerOutput) -> PyResult<Bound<'py, PyAny>> {
    let t = |tape| Tape::from_run(tape, &r.listing, &r.terminal);
    let (ace, dir) = (t(r.ace.clone()), t(r.directory.clone()));
    match r.plot.clone() {
        Some(p) => Ok((ace, dir, t(p)).into_pyobject(py)?.into_any()),
        None => Ok((ace, dir).into_pyobject(py)?.into_any()),
    }
}

/// Fast (continuous energy) neutron or charged-particle data. `gendf` is
/// the GENDF tape with the photon production, or None. `thin` is the 3
/// thinning values (None: no thinning). Returns (ACE file, directory).
#[pyfunction]
#[pyo3(signature = (endf, pendf, gendf=None, *, mat, temp=None, newfor=None, iopp=None, ismooth=None,
                    thin=None, hk="", suff=None, iprint=None, mcnpx=false, izaopt=None,
                    iz_aw=Vec::new(), output="text", threads=None))]
#[allow(clippy::too_many_arguments)]
fn acer_fast<'py>(
    py: Python<'py>,
    endf: &Bound<'py, Tape>,
    pendf: &Bound<'py, Tape>,
    gendf: Option<Bound<'py, Tape>>,
    mat: i32,
    temp: Option<f64>,
    newfor: Option<i32>,
    iopp: Option<i32>,
    ismooth: Option<i32>,
    thin: Option<Vec<Option<f64>>>,
    hk: &str,
    suff: Option<f64>,
    iprint: Option<i32>,
    mcnpx: bool,
    izaopt: Option<i32>,
    iz_aw: Vec<(i32, f64)>,
    output: &str,
    threads: Option<i64>,
) -> PyResult<Bound<'py, PyAny>> {
    let a = acer_opts(hk, suff, iprint, mcnpx, izaopt, iz_aw, output)?;
    let thin = match thin {
        None => [None; 3],
        Some(v) if v.len() <= 3 => [v.first().copied().flatten(), v.get(1).copied().flatten(), v.get(2).copied().flatten()],
        Some(_) => return Err(PyValueError::new_err("acer: thin has up to 3 values")),
    };
    let f = AcerFast { mat, temp, newfor, iopp, ismooth, thin };
    let (e, p, g, o) = (get(endf), get(pendf), gendf.as_ref().map(get), options(threads)?);
    let r = run(py, || api::acer_fast(&e, &p, g.as_ref(), &f, &a, &o))?;
    acer_result(py, r)
}

/// Thermal scattering data from a PENDF tape made by thermr. `iza` is the
/// za values of the moderator components (1 to 16). Returns (ACE file,
/// directory).
#[pyfunction]
#[pyo3(signature = (pendf, *, mat, iza, mti, temp=None, tname=None, nbint=0, mte=0, ielas=0, nmix=None,
                    emax=None, iwt=None, hk="", suff=None, iprint=None, mcnpx=false, iz_aw=Vec::new(),
                    output="text", threads=None))]
#[allow(clippy::too_many_arguments)]
fn acer_thermal<'py>(
    py: Python<'py>,
    pendf: &Bound<'py, Tape>,
    mat: i32,
    iza: Vec<i32>,
    mti: i32,
    temp: Option<f64>,
    tname: Option<String>,
    nbint: i32,
    mte: i32,
    ielas: i32,
    nmix: Option<i32>,
    emax: Option<f64>,
    iwt: Option<i32>,
    hk: &str,
    suff: Option<f64>,
    iprint: Option<i32>,
    mcnpx: bool,
    iz_aw: Vec<(i32, f64)>,
    output: &str,
    threads: Option<i64>,
) -> PyResult<Bound<'py, PyAny>> {
    let a = acer_opts(hk, suff, iprint, mcnpx, None, iz_aw, output)?;
    if !(1..=16).contains(&iza.len()) {
        return Err(PyValueError::new_err("acer: 1 to 16 za values are needed"));
    }
    if let Some(n) = &tname {
        if n.len() > 6 || n.contains('\'') || n.contains('\n') {
            return Err(PyValueError::new_err("acer: tname is 1 to 6 characters"));
        }
    }
    let t = AcerThermal { mat, temp, tname, iza, mti, nbint, mte, ielas, nmix, emax, iwt };
    let (p, o) = (get(pendf), options(threads)?);
    let r = run(py, || api::acer_thermal(&p, &t, &a, &o))?;
    acer_result(py, r)
}

/// Dosimetry data from an ENDF (or PENDF) tape. Returns (ACE file,
/// directory).
#[pyfunction]
#[pyo3(signature = (endf, *, mat, temp=None, hk="", suff=None, iprint=None, mcnpx=false, iz_aw=Vec::new(),
                    output="text", threads=None))]
#[allow(clippy::too_many_arguments)]
fn acer_dosimetry<'py>(
    py: Python<'py>,
    endf: &Bound<'py, Tape>,
    mat: i32,
    temp: Option<f64>,
    hk: &str,
    suff: Option<f64>,
    iprint: Option<i32>,
    mcnpx: bool,
    iz_aw: Vec<(i32, f64)>,
    output: &str,
    threads: Option<i64>,
) -> PyResult<Bound<'py, PyAny>> {
    let a = acer_opts(hk, suff, iprint, mcnpx, None, iz_aw, output)?;
    let (e, o) = (get(endf), options(threads)?);
    let r = run(py, || api::acer_dosimetry(&e, mat, temp, &a, &o))?;
    acer_result(py, r)
}

/// Photoatomic data. `relaxation` is the atomic relaxation tape (for
/// fluorescence data), or None. Returns (ACE file, directory).
#[pyfunction]
#[pyo3(signature = (photoatomic, relaxation=None, *, mat, hk="", suff=None, iprint=None, mcnpx=false,
                    iz_aw=Vec::new(), output="text", threads=None))]
#[allow(clippy::too_many_arguments)]
fn acer_photoatomic<'py>(
    py: Python<'py>,
    photoatomic: &Bound<'py, Tape>,
    relaxation: Option<Bound<'py, Tape>>,
    mat: i32,
    hk: &str,
    suff: Option<f64>,
    iprint: Option<i32>,
    mcnpx: bool,
    iz_aw: Vec<(i32, f64)>,
    output: &str,
    threads: Option<i64>,
) -> PyResult<Bound<'py, PyAny>> {
    let a = acer_opts(hk, suff, iprint, mcnpx, None, iz_aw, output)?;
    let (p, l, o) = (get(photoatomic), relaxation.as_ref().map(get), options(threads)?);
    let r = run(py, || api::acer_photoatomic(&p, l.as_ref(), mat, &a, &o))?;
    acer_result(py, r)
}

/// Photonuclear data from the ENDF tape and its PENDF tape. Returns (ACE
/// file, directory).
#[pyfunction]
#[pyo3(signature = (endf, pendf, *, mat, hk="", suff=None, iprint=None, mcnpx=false, izaopt=None,
                    iz_aw=Vec::new(), output="text", threads=None))]
#[allow(clippy::too_many_arguments)]
fn acer_photonuclear<'py>(
    py: Python<'py>,
    endf: &Bound<'py, Tape>,
    pendf: &Bound<'py, Tape>,
    mat: i32,
    hk: &str,
    suff: Option<f64>,
    iprint: Option<i32>,
    mcnpx: bool,
    izaopt: Option<i32>,
    iz_aw: Vec<(i32, f64)>,
    output: &str,
    threads: Option<i64>,
) -> PyResult<Bound<'py, PyAny>> {
    let a = acer_opts(hk, suff, iprint, mcnpx, izaopt, iz_aw, output)?;
    let (e, p, o) = (get(endf), get(pendf), options(threads)?);
    let r = run(py, || api::acer_photonuclear(&e, &p, mat, &a, &o))?;
    acer_result(py, r)
}

/// Check, print and edit a text ACE file. Returns (ACE file, directory),
/// or with plot=True (ACE file, directory, plot tape for viewr). suff < 0,
/// hk="" and no iz_aw keep the old values.
#[pyfunction]
#[pyo3(signature = (ace, *, plot=false, hk="", suff=None, iprint=None, mcnpx=false, iz_aw=Vec::new(),
                    threads=None))]
#[allow(clippy::too_many_arguments)]
fn acer_edit<'py>(
    py: Python<'py>,
    ace: &Bound<'py, Tape>,
    plot: bool,
    hk: &str,
    suff: Option<f64>,
    iprint: Option<i32>,
    mcnpx: bool,
    iz_aw: Vec<(i32, f64)>,
    threads: Option<i64>,
) -> PyResult<Bound<'py, PyAny>> {
    let a = acer_opts(hk, suff, iprint, mcnpx, None, iz_aw, "text")?;
    let t = get(ace);
    if t.mode != Mode::Text {
        return Err(PyValueError::new_err("acer: the ACE file must be text"));
    }
    let o = options(threads)?;
    let r = run(py, || api::acer_edit(&t, plot, &a, &o))?;
    acer_result(py, r)
}

// ---------------------------------------------------------------------------

/// Run the ``rustjoy`` command with the arguments ``args`` (without the
/// program name) and return its exit status. For ``rustjoy._cli`` only.
#[pyfunction]
fn _cli(py: Python<'_>, args: Vec<std::ffi::OsString>) -> i32 {
    // A panic is a bug. Its message is on standard error; the status is that
    // of a Rust program.
    py.detach(|| std::panic::catch_unwind(|| njoy::cli::run(args)).unwrap_or(101))
}

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<Tape>()?;
    flow::register(m)?;
    prepro::register(m)?;
    recipe::register(m)?;
    m.add_function(wrap_pyfunction!(to_binary, m)?)?;
    m.add_function(wrap_pyfunction!(to_text, m)?)?;
    m.add_function(wrap_pyfunction!(select_materials, m)?)?;
    m.add_function(wrap_pyfunction!(reconr, m)?)?;
    m.add_function(wrap_pyfunction!(broadr, m)?)?;
    m.add_function(wrap_pyfunction!(unresr, m)?)?;
    m.add_function(wrap_pyfunction!(heatr, m)?)?;
    m.add_function(wrap_pyfunction!(gaspr, m)?)?;
    m.add_function(wrap_pyfunction!(thermr, m)?)?;
    m.add_function(wrap_pyfunction!(purr, m)?)?;
    m.add_function(wrap_pyfunction!(leapr, m)?)?;
    m.add_function(wrap_pyfunction!(mixr, m)?)?;
    m.add_function(wrap_pyfunction!(resxsr, m)?)?;
    m.add_function(wrap_pyfunction!(gaminr, m)?)?;
    m.add_function(wrap_pyfunction!(groupr, m)?)?;
    m.add_function(wrap_pyfunction!(dtfr, m)?)?;
    m.add_function(wrap_pyfunction!(matxsr, m)?)?;
    m.add_function(wrap_pyfunction!(wimsr, m)?)?;
    m.add_function(wrap_pyfunction!(ccccr, m)?)?;
    m.add_function(wrap_pyfunction!(powr, m)?)?;
    m.add_function(wrap_pyfunction!(errorr, m)?)?;
    m.add_function(wrap_pyfunction!(covr, m)?)?;
    m.add_function(wrap_pyfunction!(plotr, m)?)?;
    m.add_function(wrap_pyfunction!(viewr, m)?)?;
    m.add_function(wrap_pyfunction!(acer_fast, m)?)?;
    m.add_function(wrap_pyfunction!(acer_thermal, m)?)?;
    m.add_function(wrap_pyfunction!(acer_dosimetry, m)?)?;
    m.add_function(wrap_pyfunction!(acer_photoatomic, m)?)?;
    m.add_function(wrap_pyfunction!(acer_photonuclear, m)?)?;
    m.add_function(wrap_pyfunction!(acer_edit, m)?)?;
    m.add_function(wrap_pyfunction!(_cli, m)?)?;
    m.add_function(wrap_pyfunction!(_set_max_memory, m)?)?;
    m.add_function(wrap_pyfunction!(max_memory, m)?)?;
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add("PURE_LIBM", cfg!(feature = "pure-libm"))?;
    Ok(())
}

//! Python bindings of `rustjoy::flow`: the data types, the operation builder,
//! the run with hooks and the functions (mix, resxs, scattering_law).
//!
//! The operation classes are Python dataclasses (`rustjoy/operations.py`). They give
//! their settings here as a dict of plain values; `build` makes the Rust
//! operation from it. So the checks and the runs are the ones of Rust.

use std::error::Error;
use std::sync::Arc;

use pyo3::exceptions::{PyIndexError, PyKeyError, PyTypeError};
use pyo3::prelude::*;
use pyo3::BoundObject;
use pyo3::types::{PyBool, PyBytes, PyDict, PyList, PyString, PyTuple};

use njoy::cancel::CancelToken;
use njoy::deck::Options;
use njoy::flow::{
    self, AnyData, Data, DtfEdit, DtfLayout, DtfPlot, DtfTables, DtfThermal, DynOperation, FastLibrary, FlowError,
    FluxCalculator, Groups, Heating, HeatingListing, Inelastic, Kerma, Phase, PhotonWeight, Pipeline, PowrKind,
    PowrLibrary, ProbabilityTables, Reconstruct, Runner, State, OperationEvent, Thermal, ThermalLayout, ThermalLibrary,
    Unresolved, Weight,
};

use crate::prepro::prepro_error_with;
use crate::{njoy_error_with, options, Tape};

// ---------------------------------------------------------------------------
// Errors

/// The Python exception `rustjoy.errors.<name>` with `message` and the
/// attributes `attrs`.
fn py_error(py: Python<'_>, name: &str, message: String, attrs: &[(&str, Py<PyAny>)]) -> PyErr {
    let make = || -> PyResult<PyErr> {
        let cls = py.import("rustjoy.errors")?.getattr(name)?;
        let e = cls.call1((message.clone(),))?;
        for (k, v) in attrs {
            e.setattr(*k, v)?;
        }
        Ok(PyErr::from_value(e))
    };
    make().unwrap_or_else(|e| e)
}

/// A `SettingError` of `operation` with `message`.
fn setting_error(operation: &str, message: String) -> PyErr {
    Python::attach(|py| flow_error(py, FlowError::setting(operation.to_string(), message)))
}

fn obj<'py, T: IntoPyObject<'py>>(py: Python<'py>, v: T) -> Py<PyAny> {
    match v.into_pyobject(py) {
        Ok(o) => o.into_any().unbind(),
        Err(_) => py.None(),
    }
}

/// The Python exception of a flow error. A Python exception that a hook
/// or a `Tap` raised comes back as it was.
pub(crate) fn flow_error(py: Python<'_>, e: FlowError) -> PyErr {
    let text = e.to_string();
    match e {
        FlowError::Setting { operation, message, .. } => {
            py_error(
                py,
                "SettingError",
                text,
                &[("operation", obj(py, operation)), ("detail", obj(py, message))],
            )
        }
        FlowError::Pipeline { position, operation, message, .. } => py_error(
            py,
            "PipelineError",
            text,
            &[
                ("position", obj(py, position)),
                ("operation", obj(py, operation)),
                ("detail", obj(py, message)),
            ],
        ),
        FlowError::Format(m) => py_error(py, "FormatError", text, &[("detail", obj(py, m))]),
        FlowError::Data(m) => py_error(py, "DataError", text, &[("detail", obj(py, m))]),
        FlowError::Io(e) => PyErr::from(e),
        FlowError::Njoy { position, operation, error, .. } => njoy_error_with(py, *error, Some((position, operation))),
        FlowError::Prepro { position, operation, error, .. } => prepro_error_with(py, *error, Some((position, operation))),
        FlowError::Hook { position, operation, error, .. } => match error.downcast::<PyErr>() {
            Ok(e) => {
                // where the run stopped, as in the errors of rustjoy; an
                // attribute that the exception already has stays
                let v = e.value(py);
                for (name, value) in [("position", obj(py, position)), ("operation", obj(py, operation))] {
                    if v.getattr(name).map_or(true, |old| old.is_none()) {
                        // some exceptions take no new attributes
                        let _ = v.setattr(name, value);
                    }
                }
                *e
            }
            Err(error) => py_error(
                py,
                "HookError",
                text,
                &[
                    ("position", obj(py, position)),
                    ("operation", obj(py, operation)),
                    ("detail", obj(py, error.to_string())),
                ],
            ),
        },
    }
}

pub(crate) trait OrPy<T> {
    fn py(self, py: Python<'_>) -> PyResult<T>;
}

impl<T> OrPy<T> for flow::Result<T> {
    fn py(self, py: Python<'_>) -> PyResult<T> {
        self.map_err(|e| flow_error(py, e))
    }
}

// ---------------------------------------------------------------------------
// Data types

/// What one operation did.
#[pyclass(module = "rustjoy", frozen, name = "Record")]
pub(crate) struct PyRecord(Arc<flow::Record>);

#[pymethods]
impl PyRecord {
    /// The operation, for example "Broaden(293.6 K)".
    #[getter]
    fn operation(&self) -> &str {
        &self.0.operation
    }
    /// Deprecated: the old name of `operation` (rustjoy 0.6.0).
    #[getter]
    fn step(&self, py: Python<'_>) -> PyResult<&str> {
        deprecated(py, c"Record.step is deprecated; use Record.operation")?;
        Ok(&self.0.operation)
    }
    /// The NJOY listing of the module run.
    #[getter]
    fn listing(&self) -> &str {
        &self.0.listing
    }
    /// The terminal output of the module run.
    #[getter]
    fn terminal(&self) -> &str {
        &self.0.terminal
    }
    fn __repr__(&self) -> String {
        format!("<Record {}>", self.0.operation)
    }
}

fn records(h: &[Arc<flow::Record>]) -> Vec<PyRecord> {
    h.iter().map(|r| PyRecord(r.clone())).collect()
}

fn plots(p: &[(String, njoy::tape::Tape)]) -> Vec<(String, Tape)> {
    p.iter().map(|(k, t)| (k.clone(), Tape::new(t.clone()))).collect()
}

fn plot(p: &[(String, njoy::tape::Tape)], name: &str) -> Option<Tape> {
    p.iter().rev().find(|(n, _)| n == name).map(|(_, t)| Tape::new(t.clone()))
}

/// The methods that all the data types with a material share.
macro_rules! material_methods {
    ($t:ty) => {
        #[pymethods]
        impl $t {
            /// The name of the material, for example "Sn119".
            #[getter]
            fn name(&self) -> String {
                self.0.material().name.clone()
            }
            /// The ZA value (1000 Z + A).
            #[getter]
            fn za(&self) -> f64 {
                self.0.material().za
            }
            /// The mass ratio to the neutron.
            #[getter]
            fn awr(&self) -> f64 {
                self.0.material().awr
            }
            /// The isomeric state (0: the ground state).
            #[getter]
            fn isomer(&self) -> i32 {
                self.0.material().isomer
            }
            /// "neutron", "photon", "thermal-scattering" or "nsub-N".
            #[getter]
            fn kind(&self) -> String {
                self.0.material().kind.name()
            }
            /// The ENDF MAT number (for experts: the operations find it
            /// themselves).
            #[getter]
            fn mat(&self) -> i32 {
                self.0.material().mat
            }
            /// The NJOY tape (for experts and for `rustjoy.njoy`).
            #[getter]
            fn tape(&self) -> Tape {
                Tape::new(self.0.tape().clone())
            }
        }
    };
}

/// The methods of the data types that operations make.
macro_rules! processed_methods {
    ($t:ty) => {
        #[pymethods]
        impl $t {
            /// The temperatures on the data, in K.
            #[getter]
            fn temperatures(&self) -> Vec<f64> {
                self.0.temperatures()
            }
            /// The sections (MF, MT) of the data, in order. A section that
            /// is there at more than one temperature is given once.
            #[getter]
            fn sections(&self) -> Vec<(i32, i32)> {
                self.0.sections()
            }
            /// True if the data has the section (mf, mt), at one or more
            /// temperatures. This does not read the tape again.
            fn has_section(&self, mf: i32, mt: i32) -> bool {
                self.0.has_section(mf, mt)
            }
            /// The listings of all the operations, in order.
            #[getter]
            fn log(&self) -> String {
                self.0.log()
            }
            /// The terminal output of all the operations, in order.
            #[getter]
            fn terminal(&self) -> String {
                self.0.terminal()
            }
            /// What each operation did, in order.
            #[getter]
            fn history(&self) -> Vec<PyRecord> {
                records(self.0.history())
            }
            /// The plot tapes of the operations, in order: (name, tape), for
            /// example ("heating", tape).
            #[getter]
            fn plots(&self) -> Vec<(String, Tape)> {
                plots(self.0.plots())
            }
            /// The last plot tape with this name (None if there is none).
            fn plot(&self, name: &str) -> Option<Tape> {
                plot(self.0.plots(), name)
            }
        }
    };
}

/// The file methods (from_file, to_file, ...) of a data type.
macro_rules! io_methods {
    ($t:ty, $inner:ty, $name:literal) => {
        #[pymethods]
        impl $t {
            /// Read a file. With no format, it comes from the file name
            /// extension, then from the bytes.
            #[staticmethod]
            #[pyo3(signature = (path, format=None))]
            fn from_file(py: Python<'_>, path: std::path::PathBuf, format: Option<&str>) -> PyResult<Self> {
                let r = py.detach(|| match format {
                    None => <$inner>::from_file(&path),
                    Some(f) => <$inner>::from_file_as(&path, f),
                });
                r.py(py).map(Self)
            }
            /// The data of the bytes of a file. With no format, it comes
            /// from the bytes.
            #[staticmethod]
            #[pyo3(signature = (data, format=None))]
            fn from_bytes(py: Python<'_>, data: &[u8], format: Option<&str>) -> PyResult<Self> {
                <$inner>::from_bytes(data, format).py(py).map(Self)
            }
            /// Build from an in-memory NJOY/PREPRO Tape.
            #[staticmethod]
            fn from_tape(py: Python<'_>, tape: &Bound<'_, Tape>) -> PyResult<Self> {
                <$inner>::from_tape(crate::get(tape)).py(py).map(Self)
            }
            /// Write a file. With no format: from the file name extension,
            /// else ENDF.
            #[pyo3(signature = (path, format=None))]
            fn to_file(&self, py: Python<'_>, path: std::path::PathBuf, format: Option<&str>) -> PyResult<()> {
                match format {
                    None => self.0.to_file(&path),
                    Some(f) => self.0.to_file_as(&path, f),
                }
                .py(py)
            }
            /// The bytes of the file in the format (default "endf").
            #[pyo3(signature = (format=None))]
            fn to_bytes<'py>(&self, py: Python<'py>, format: Option<&str>) -> PyResult<Bound<'py, PyBytes>> {
                let b = self.0.to_bytes(format).py(py)?;
                Ok(PyBytes::new(py, &b))
            }
            fn __repr__(&self) -> String {
                format!("<{} {}>", $name, Describe::describe(&self.0))
            }
        }
    };
}

trait Describe {
    fn describe(&self) -> String;
}

impl Describe for flow::Library {
    fn describe(&self) -> String {
        self.names().join(", ")
    }
}

macro_rules! describe_any {
    ($($t:ty),*) => {$(
        impl Describe for $t {
            fn describe(&self) -> String {
                describe_data(&self.clone().into_any())
            }
        }
    )*};
}
describe_any!(flow::Evaluation, flow::Pointwise, flow::Groupwise);

fn describe_data(d: &AnyData) -> String {
    let temps = |t: Vec<f64>| t.iter().map(|t| format!("{} K", t)).collect::<Vec<_>>().join(", ");
    match d {
        AnyData::Evaluation(e) => format!("{} ({})", e.name(), e.kind().name()),
        AnyData::Pointwise(p) => format!("{} at {}", p.name(), temps(p.temperatures())),
        AnyData::Groupwise(g) => format!("{} at {}", g.name(), temps(g.temperatures())),
        AnyData::Product(p) => p.what().to_string(),
    }
}

/// Evaluated data of one material: the input of Reconstruct, or the
/// scattering law of Thermal.
#[pyclass(module = "rustjoy", frozen, from_py_object, name = "Evaluation")]
#[derive(Clone)]
pub(crate) struct PyEvaluation(pub flow::Evaluation);

material_methods!(PyEvaluation);
io_methods!(PyEvaluation, flow::Evaluation, "Evaluation");

#[pymethods]
impl PyEvaluation {
    /// The sections (MF, MT) of the evaluation.
    #[getter]
    fn sections(&self) -> Vec<(i32, i32)> {
        self.0.sections().to_vec()
    }
    /// True if the evaluation has the section (mf, mt).
    fn has_section(&self, mf: i32, mt: i32) -> bool {
        self.0.has_section(mf, mt)
    }
}

/// Evaluated data of many materials (one ENDF file).
#[pyclass(module = "rustjoy", frozen, from_py_object, name = "Library")]
#[derive(Clone)]
pub(crate) struct PyLibrary(flow::Library);

io_methods!(PyLibrary, flow::Library, "Library");

#[pymethods]
impl PyLibrary {
    /// A library of the evaluations, in order.
    #[staticmethod]
    fn merge(py: Python<'_>, evaluations: Vec<PyEvaluation>) -> PyResult<PyLibrary> {
        let e: Vec<&flow::Evaluation> = evaluations.iter().map(|e| &e.0).collect();
        flow::Library::merge(&e).py(py).map(PyLibrary)
    }
    /// The names of the materials, in order.
    #[getter]
    fn names(&self) -> Vec<String> {
        self.0.names()
    }
    /// The NJOY tape (for experts and for `rustjoy.njoy`).
    #[getter]
    fn tape(&self) -> Tape {
        Tape::new(self.0.tape().clone())
    }
    fn __len__(&self) -> usize {
        self.0.len()
    }
    /// `library["U235"]` (a name) or `library[9228]` (a MAT number).
    fn __getitem__(&self, key: &Bound<'_, PyAny>) -> PyResult<PyEvaluation> {
        let r = if let Ok(name) = key.extract::<String>() {
            self.0.get(&name)
        } else if let Ok(mat) = key.extract::<i32>() {
            self.0.get_mat(mat)
        } else {
            return Err(PyTypeError::new_err("a library key is a name (str) or a MAT number (int)"));
        };
        r.map(PyEvaluation).map_err(|e| PyKeyError::new_err(e.to_string()))
    }
    fn __contains__(&self, key: &Bound<'_, PyAny>) -> bool {
        if let Ok(name) = key.extract::<String>() {
            self.0.contains(&name)
        } else if let (false, Ok(mat)) = (key.is_instance_of::<PyBool>(), key.extract::<i32>()) {
            self.0.contains_mat(mat)
        } else {
            false
        }
    }
    /// The evaluation at position `index` (0 is the first).
    fn at(&self, index: usize) -> PyResult<PyEvaluation> {
        self.0.at(index).map(PyEvaluation).map_err(|e| PyIndexError::new_err(e.to_string()))
    }
    fn __iter__(slf: PyRef<'_, Self>) -> PyResult<Py<PyAny>> {
        let py = slf.py();
        let v: Vec<PyEvaluation> = (0..slf.0.len())
            .map(|i| slf.0.at(i).map(PyEvaluation).map_err(|e| flow_error(py, e)))
            .collect::<PyResult<_>>()?;
        Ok(PyList::new(py, v)?.try_iter()?.into_any().unbind())
    }
    /// Convert a single-material library into Pointwise data.
    fn to_pointwise(&self, py: Python<'_>) -> PyResult<PyPointwise> {
        self.0.to_pointwise().py(py).map(PyPointwise)
    }
}

/// Pointwise data (PENDF) of one material.
#[pyclass(module = "rustjoy", frozen, from_py_object, name = "Pointwise")]
#[derive(Clone)]
pub(crate) struct PyPointwise(pub flow::Pointwise);

material_methods!(PyPointwise);
processed_methods!(PyPointwise);
io_methods!(PyPointwise, flow::Pointwise, "Pointwise");

#[pymethods]
impl PyPointwise {
    /// The evaluation that the data came from (None for data that was
    /// read from a file).
    #[getter]
    fn evaluation(&self) -> Option<PyEvaluation> {
        self.0.evaluation().cloned().map(PyEvaluation)
    }
    /// The same data with its evaluation (the operations after Reconstruct need
    /// it).
    fn with_evaluation(&self, py: Python<'_>, evaluation: &PyEvaluation) -> PyResult<PyPointwise> {
        self.0.with_evaluation(&evaluation.0).py(py).map(PyPointwise)
    }
}

/// Multigroup data (GENDF) of one material.
#[pyclass(module = "rustjoy", frozen, from_py_object, name = "Groupwise")]
#[derive(Clone)]
pub(crate) struct PyGroupwise(flow::Groupwise);

material_methods!(PyGroupwise);
processed_methods!(PyGroupwise);
io_methods!(PyGroupwise, flow::Groupwise, "Groupwise");

#[pymethods]
impl PyGroupwise {
    /// The pointwise data that the data came from (None for data that was
    /// read from a file).
    #[getter]
    fn pointwise(&self) -> Option<PyPointwise> {
        self.0.pointwise().cloned().map(PyPointwise)
    }
}

/// A final output: DTF tables, a POWR library or a RESXS file.
#[pyclass(module = "rustjoy", frozen, from_py_object, name = "Product")]
#[derive(Clone)]
pub(crate) struct PyProduct(flow::Product);

#[pymethods]
impl PyProduct {
    /// "dtf", "powr" or "resxs".
    #[getter]
    fn what(&self) -> &str {
        self.0.what()
    }
    /// The NJOY tape.
    #[getter]
    fn tape(&self) -> Tape {
        Tape::new(self.0.tape().clone())
    }
    /// The listings of all the operations, in order.
    #[getter]
    fn log(&self) -> String {
        self.0.log()
    }
    /// The terminal output of all the operations, in order.
    #[getter]
    fn terminal(&self) -> String {
        self.0.terminal()
    }
    /// What each operation did, in order.
    #[getter]
    fn history(&self) -> Vec<PyRecord> {
        records(self.0.history())
    }
    /// The plot tapes of the operations, in order: (name, tape).
    #[getter]
    fn plots(&self) -> Vec<(String, Tape)> {
        plots(self.0.plots())
    }
    /// The last plot tape with this name (None if there is none).
    fn plot(&self, name: &str) -> Option<Tape> {
        plot(self.0.plots(), name)
    }
    /// The bytes of the file (the native format of the product).
    fn to_bytes<'py>(&self, py: Python<'py>) -> Bound<'py, PyBytes> {
        PyBytes::new(py, &self.0.to_bytes())
    }
    /// Write the file (the native format of the product).
    fn to_file(&self, py: Python<'_>, path: std::path::PathBuf) -> PyResult<()> {
        self.0.to_file(path).py(py)
    }
    fn __repr__(&self) -> String {
        format!("<Product {}>", self.0.what())
    }
}

/// The Python object of `d`.
pub(crate) fn to_py(py: Python<'_>, d: AnyData) -> PyResult<Py<PyAny>> {
    Ok(match d {
        AnyData::Evaluation(e) => Py::new(py, PyEvaluation(e))?.into_any(),
        AnyData::Pointwise(p) => Py::new(py, PyPointwise(p))?.into_any(),
        AnyData::Groupwise(g) => Py::new(py, PyGroupwise(g))?.into_any(),
        AnyData::Product(p) => Py::new(py, PyProduct(p))?.into_any(),
    })
}

/// The data of a Python object.
pub(crate) fn from_py(d: &Bound<'_, PyAny>) -> PyResult<AnyData> {
    if let Ok(e) = d.cast::<PyEvaluation>() {
        return Ok(e.get().0.clone().into_any());
    }
    if let Ok(p) = d.cast::<PyPointwise>() {
        return Ok(p.get().0.clone().into_any());
    }
    if let Ok(g) = d.cast::<PyGroupwise>() {
        return Ok(g.get().0.clone().into_any());
    }
    if let Ok(p) = d.cast::<PyProduct>() {
        return Ok(p.get().0.clone().into_any());
    }
    if d.cast::<PyLibrary>().is_ok() {
        return Err(PyTypeError::new_err("an operation takes one material: choose one, for example library[\"U235\"]"));
    }
    Err(PyTypeError::new_err(format!(
        "an operation takes an Evaluation, Pointwise, Groupwise or Product, not {}",
        d.get_type().name()?
    )))
}

// ---------------------------------------------------------------------------
// Settings

/// The settings dict of one operation, read key by key. Each key must be read
/// once; a key that is not read is an error (a typo in a setting).
pub(crate) struct Settings<'py> {
    operation: String,
    d: Bound<'py, PyDict>,
    used: Vec<String>,
}

impl<'py> Settings<'py> {
    pub(crate) fn new(operation: &str, d: &Bound<'py, PyAny>) -> PyResult<Settings<'py>> {
        let d = d.cast::<PyDict>().map_err(|_| PyTypeError::new_err(format!("{}: the settings must be a dict", operation)))?;
        Ok(Settings { operation: operation.to_string(), d: d.clone(), used: Vec::new() })
    }

    fn err(&self, key: &str, e: impl std::fmt::Display) -> PyErr {
        PyTypeError::new_err(format!("{}: {}: {}", self.operation, key, e))
    }

    /// The value of `key`, if it is there and not None.
    fn any(&mut self, key: &str) -> PyResult<Option<Bound<'py, PyAny>>> {
        self.used.push(key.to_string());
        match self.d.get_item(key)? {
            Some(v) if !v.is_none() => Ok(Some(v)),
            _ => Ok(None),
        }
    }

    fn opt<T: for<'a> FromPyObjectOwned<'py>>(&mut self, key: &str) -> PyResult<Option<T>> {
        match self.any(key)? {
            None => Ok(None),
            Some(v) => v.extract::<T>().map(Some).map_err(|e| self.err(key, e.into())),
        }
    }

    pub(crate) fn get<T: for<'a> FromPyObjectOwned<'py>>(&mut self, key: &str, default: T) -> PyResult<T> {
        Ok(self.opt(key)?.unwrap_or(default))
    }

    pub(crate) fn req<T: for<'a> FromPyObjectOwned<'py>>(&mut self, key: &str) -> PyResult<T> {
        self.opt(key)?.ok_or_else(|| self.err(key, "a value is needed"))
    }

    fn name(&mut self, key: &str, default: &str) -> PyResult<String> {
        self.get(key, default.to_string())
    }

    /// An error if the dict has a key that was not read.
    pub(crate) fn done(self) -> PyResult<()> {
        for k in self.d.keys() {
            let k: String = k.extract()?;
            if !self.used.contains(&k) {
                return Err(PyTypeError::new_err(format!("{}: unknown setting {:?}", self.operation, k)));
            }
        }
        Ok(())
    }
}

use pyo3::conversion::FromPyObjectOwned;

fn bad(operation: &str, what: &str, value: &str, choices: &[&str]) -> PyErr {
    setting_error(operation, format!("{} must be one of {}, not {:?}", what, choices.join(", "), value))
}

fn groups(operation: &str, v: &Bound<'_, PyAny>) -> PyResult<Groups> {
    if let Ok(name) = v.extract::<String>() {
        return Ok(Groups::Named(name));
    }
    v.extract::<Vec<f64>>()
        .map(Groups::Bounds)
        .map_err(|_| PyTypeError::new_err(format!("{}: groups must be a name or a list of energies", operation)))
}

const WEIGHTS: [&str; 10] = [
    "constant",
    "1/e",
    "epri-cell",
    "fission-fusion",
    "fission-fusion-thermal",
    "fast-reactor",
    "claw",
    "claw-pwr",
    "vitamin-e",
    "vitamin-e-thermal",
];

fn weight(operation: &str, v: Option<Bound<'_, PyAny>>) -> PyResult<Weight> {
    let Some(v) = v else { return Ok(Weight::InverseE) };
    if let Ok(name) = v.extract::<String>() {
        return Ok(match name.as_str() {
            "constant" => Weight::Constant,
            "1/e" => Weight::InverseE,
            "epri-cell" => Weight::EpriCell,
            "fission-fusion" => Weight::FissionFusion,
            "fission-fusion-thermal" => Weight::FissionFusionThermal,
            "fast-reactor" => Weight::FastReactor,
            "claw" => Weight::Claw,
            "claw-pwr" => Weight::ClawPwr,
            "vitamin-e" => Weight::VitaminE,
            "vitamin-e-thermal" => Weight::VitaminEThermal,
            n => return Err(bad(operation, "weight", n, &WEIGHTS)),
        });
    }
    if let Ok(d) = v.cast::<PyDict>() {
        let mut s = Settings::new(operation, d.as_any())?;
        let kind: String = s.req("type")?;
        if kind != "thermal-fission" {
            return Err(bad(operation, "weight type", &kind, &["thermal-fission"]));
        }
        let w = Weight::ThermalFission {
            thermal_break: s.req("thermal_break")?,
            thermal_temperature: s.req("thermal_temperature")?,
            fission_break: s.req("fission_break")?,
            fission_temperature: s.req("fission_temperature")?,
        };
        s.done()?;
        return Ok(w);
    }
    v.extract::<Vec<f64>>().map(Weight::Tabulated).map_err(|_| {
        PyTypeError::new_err(format!("{}: weight must be a name, a ThermalFissionWeight or a list of numbers", operation))
    })
}

fn weight_value(py: Python<'_>, w: &Weight) -> PyResult<Py<PyAny>> {
    Ok(match w {
        Weight::Tabulated(v) => obj(py, v.clone()),
        Weight::ThermalFission { thermal_break, thermal_temperature, fission_break, fission_temperature } => {
            let d = PyDict::new(py);
            d.set_item("type", "thermal-fission")?;
            d.set_item("thermal_break", thermal_break)?;
            d.set_item("thermal_temperature", thermal_temperature)?;
            d.set_item("fission_break", fission_break)?;
            d.set_item("fission_temperature", fission_temperature)?;
            d.into_any().unbind()
        }
        w => {
            let i = [
                Weight::Constant,
                Weight::InverseE,
                Weight::EpriCell,
                Weight::FissionFusion,
                Weight::FissionFusionThermal,
                Weight::FastReactor,
                Weight::Claw,
                Weight::ClawPwr,
                Weight::VitaminE,
                Weight::VitaminEThermal,
            ]
            .iter()
            .position(|x| x == w)
            .unwrap_or(1);
            obj(py, WEIGHTS[i])
        }
    })
}

fn kerma(operation: &str, v: &Bound<'_, PyAny>) -> PyResult<Kerma> {
    if v.is_instance_of::<PyBool>() {
        return Err(PyTypeError::new_err(format!("{}: a kerma is a name or an MT, not a bool", operation)));
    }
    if let Ok(mt) = v.extract::<i32>() {
        let name = njoy::flow::names::name_of(&njoy::flow::names::KERMA, mt);
        return Ok(name.and_then(|n| Kerma::from_name(n).ok()).unwrap_or(Kerma::Mt(mt)));
    }
    let name: String = v.extract().map_err(|_| PyTypeError::new_err(format!("{}: a kerma is a name or an MT", operation)))?;
    Kerma::from_name(&name).map_err(|e| setting_error(operation, e.to_string()))
}

fn evaluation(operation: &str, v: Option<Bound<'_, PyAny>>, what: &str) -> PyResult<Option<flow::Evaluation>> {
    match v {
        None => Ok(None),
        Some(v) => v
            .cast::<PyEvaluation>()
            .map(|e| Some(e.get().0.clone()))
            .map_err(|_| PyTypeError::new_err(format!("{}: {} must be an Evaluation", operation, what))),
    }
}

fn sub<'py>(s: &mut Settings<'py>, key: &str) -> PyResult<Option<Settings<'py>>> {
    let operation = format!("{}.{}", s.operation, key);
    match s.any(key)? {
        None => Ok(None),
        Some(v) => Settings::new(&operation, &v).map(Some),
    }
}

/// The Rust operation of an operation name and its settings dict.
pub(crate) fn build(name: &str, settings: &Bound<'_, PyAny>) -> PyResult<Arc<dyn DynOperation>> {
    let mut s = Settings::new(name, settings)?;
    let operation: Arc<dyn DynOperation> = match name {
        "Reconstruct" => Arc::new(Reconstruct {
            tolerance: s.get("tolerance", 0.001)?,
            max_tolerance: s.opt("max_tolerance")?,
            integral_tolerance: s.opt("integral_tolerance")?,
            temperature: s.opt("temperature")?,
            extra_energies: s.get("extra_energies", Vec::new())?,
            description: s.get("description", Vec::new())?,
            label: s.get("label", String::new())?,
        }),
        "Broaden" => Arc::new(flow::Broaden {
            temperatures: s.req("temperatures")?,
            tolerance: s.get("tolerance", 0.001)?,
            max_energy: s.opt("max_energy")?,
            max_tolerance: s.opt("max_tolerance")?,
            integral_tolerance: s.opt("integral_tolerance")?,
            bootstrap: s.get("bootstrap", false)?,
            start_temperature: s.opt("start_temperature")?,
        }),
        "Unresolved" => {
            let d = Unresolved::default();
            Arc::new(Unresolved {
                temperatures: s.opt("temperatures")?,
                sigma_zeros: s.get("sigma_zeros", d.sigma_zeros)?,
                detailed_listing: s.get("detailed_listing", d.detailed_listing)?,
            })
        }
        "ProbabilityTables" => {
            let d = ProbabilityTables::default();
            Arc::new(ProbabilityTables {
                temperatures: s.opt("temperatures")?,
                sigma_zeros: s.get("sigma_zeros", d.sigma_zeros)?,
                bins: s.get("bins", d.bins)?,
                ladders: s.get("ladders", d.ladders)?,
                detailed_listing: s.get("detailed_listing", d.detailed_listing)?,
                energy_points: s.get("energy_points", d.energy_points)?,
            })
        }
        "Heating" => {
            let kerma = match s.any("kerma")? {
                None => Vec::new(),
                // one name or MT alone is a list of one ("damage" is not
                // a list of letters)
                Some(v) if v.is_instance_of::<PyString>() || v.extract::<i32>().is_ok() => vec![kerma(name, &v)?],
                Some(v) => v.try_iter()?.map(|k| kerma(name, &k?)).collect::<PyResult<Vec<_>>>()?,
            };
            let listing = match s.name("listing", "short")?.as_str() {
                "short" => HeatingListing::Short,
                "long" => HeatingListing::Long,
                "checks" => HeatingListing::Checks,
                n => return Err(bad(name, "listing", n, &["short", "long", "checks"])),
            };
            Arc::new(Heating {
                kerma,
                q_values: s.get("q_values", Vec::new())?,
                local_photons: s.get("local_photons", false)?,
                displacement_energy: s.opt("displacement_energy")?,
                listing,
                plot: s.get("plot", false)?,
            })
        }
        "GasProduction" => Arc::new(flow::GasProduction),
        "Thermal" => {
            let law = evaluation(name, s.any("law")?, "law")?;
            let inelastic = match s.opt::<String>("inelastic")?.as_deref() {
                None => None,
                Some("none") => Some(Inelastic::None),
                Some("free-gas") => Some(Inelastic::FreeGas),
                Some("tabulated") => Some(Inelastic::Tabulated),
                Some(n) => return Err(bad(name, "inelastic", n, &["none", "free-gas", "tabulated"])),
            };
            let layout = match s.opt::<String>("layout")?.as_deref() {
                None => None,
                Some("energy-angle-energy") => Some(ThermalLayout::EnergyAngleEnergy),
                Some("energy-energy-angle") => Some(ThermalLayout::EnergyEnergyAngle),
                Some(n) => {
                    return Err(bad(name, "layout", n, &["energy-angle-energy", "energy-energy-angle"]));
                }
            };
            Arc::new(Thermal {
                law,
                inelastic,
                elastic: s.opt("elastic")?,
                reaction: s.opt("reaction")?,
                angle_bins: s.get("angle_bins", 8)?,
                temperatures: s.opt("temperatures")?,
                tolerance: s.get("tolerance", 0.001)?,
                max_energy: s.get("max_energy", 4.0)?,
                atoms: s.opt("atoms")?,
                layout,
                detailed_listing: s.get("detailed_listing", false)?,
            })
        }
        "GroupAverage" => {
            let g = groups(name, &s.any("groups")?.ok_or_else(|| s.err("groups", "a value is needed"))?)?;
            let photon_groups = s.any("photon_groups")?.map(|v| groups(name, &v)).transpose()?;
            let weight = weight(name, s.any("weight")?)?;
            let flux = match sub(&mut s, "flux")? {
                None => None,
                Some(mut f) => {
                    let d = FluxCalculator::default();
                    let r = FluxCalculator {
                        upper_energy: f.get("upper_energy", d.upper_energy)?,
                        potential_cross_section: f.get("potential_cross_section", d.potential_cross_section)?,
                        max_points: f.get("max_points", d.max_points)?,
                        sigma_zero_index: f.get("sigma_zero_index", d.sigma_zero_index)?,
                        admixed_alpha: f.get("admixed_alpha", d.admixed_alpha)?,
                        admixed_cross_section: f.get("admixed_cross_section", d.admixed_cross_section)?,
                        heterogeneity: f.get("heterogeneity", d.heterogeneity)?,
                        external_alpha: f.get("external_alpha", d.external_alpha)?,
                        external_fraction: f.get("external_fraction", d.external_fraction)?,
                    };
                    f.done()?;
                    Some(r)
                }
            };
            let d = flow::GroupAverage::new(g.clone());
            Arc::new(flow::GroupAverage {
                groups: g,
                photon_groups,
                weight,
                flux,
                legendre_order: s.get("legendre_order", d.legendre_order)?,
                temperatures: s.opt("temperatures")?,
                sigma_zeros: s.get("sigma_zeros", d.sigma_zeros)?,
                reactions: s.get("reactions", d.reactions)?,
                title: s.get("title", d.title)?,
                smoothing: s.get("smoothing", d.smoothing)?,
                detailed_listing: s.get("detailed_listing", d.detailed_listing)?,
            })
        }
        "PhotonGroupAverage" => {
            let g = groups(name, &s.any("groups")?.ok_or_else(|| s.err("groups", "a value is needed"))?)?;
            let weight = match s.any("weight")? {
                None => PhotonWeight::InverseE,
                Some(v) => match v.extract::<String>() {
                    Ok(n) => match n.as_str() {
                        "constant" => PhotonWeight::Constant,
                        "1/e" => PhotonWeight::InverseE,
                        n => return Err(bad(name, "weight", n, &["constant", "1/e"])),
                    },
                    Err(_) => PhotonWeight::Tabulated(v.extract().map_err(|_| {
                        PyTypeError::new_err(format!("{}: weight must be a name or a list of numbers", name))
                    })?),
                },
            };
            let d = flow::PhotonGroupAverage::new(g.clone());
            Arc::new(flow::PhotonGroupAverage {
                groups: g,
                weight,
                legendre_order: s.get("legendre_order", d.legendre_order)?,
                reactions: s.get("reactions", d.reactions)?,
                all_reactions: s.get("all_reactions", d.all_reactions)?,
                title: s.get("title", d.title)?,
                detailed_listing: s.get("detailed_listing", d.detailed_listing)?,
                form_factors: evaluation(name, s.any("form_factors")?, "form_factors")?,
            })
        }
        "DtfTables" => {
            let layout = match sub(&mut s, "layout")? {
                None => DtfLayout::None,
                Some(mut l) => {
                    let kind: String = l.req("type")?;
                    let r = match kind.as_str() {
                        "claw" => DtfLayout::Claw { tables: l.req("tables")?, groups: l.req("groups")? },
                        "table" => {
                            let thermal = match sub(&mut l, "thermal")? {
                                None => None,
                                Some(mut t) => {
                                    let r = DtfThermal {
                                        groups: t.req("groups")?,
                                        incoherent_mt: t.req("incoherent_mt")?,
                                        coherent_mt: t.get("coherent_mt", 0)?,
                                        coherent_orders: t.get("coherent_orders", 0)?,
                                    };
                                    t.done()?;
                                    Some(r)
                                }
                            };
                            let edits = match l.any("edits")? {
                                None => Vec::new(),
                                Some(v) => v
                                    .try_iter()?
                                    .map(|e| {
                                        let e = e?;
                                        let mut e = Settings::new("DtfEdit", &e)?;
                                        let r = DtfEdit {
                                            position: e.req("position")?,
                                            mt: e.req("mt")?,
                                            multiplicity: e.get("multiplicity", 1)?,
                                        };
                                        e.done()?;
                                        Ok(r)
                                    })
                                    .collect::<PyResult<Vec<_>>>()?,
                            };
                            DtfLayout::Table {
                                tables: l.req("tables")?,
                                groups: l.req("groups")?,
                                total_position: l.req("total_position")?,
                                in_group_position: l.req("in_group_position")?,
                                length: l.req("length")?,
                                thermal,
                                edit_names: l.get("edit_names", Vec::new())?,
                                edits,
                            }
                        }
                        n => return Err(bad(name, "layout type", n, &["claw", "table"])),
                    };
                    l.done()?;
                    r
                }
            };
            let plot = match s.name("plot", "none")?.as_str() {
                "none" => DtfPlot::None,
                "one-per-page" => DtfPlot::OnePerPage,
                "four-per-page" => DtfPlot::FourPerPage,
                n => return Err(bad(name, "plot", n, &["none", "one-per-page", "four-per-page"])),
            };
            let d = DtfTables::new(DtfLayout::None);
            Arc::new(DtfTables {
                layout,
                photon_tables: s.get("photon_tables", d.photon_tables)?,
                photon_groups: s.get("photon_groups", d.photon_groups)?,
                name: s.opt("name")?,
                sigma_zero_index: s.get("sigma_zero_index", d.sigma_zero_index)?,
                temperature: s.opt("temperature")?,
                detailed_listing: s.get("detailed_listing", d.detailed_listing)?,
                plot,
            })
        }
        "PowrLibrary" => {
            let mut l = sub(&mut s, "library")?.ok_or_else(|| s.err("library", "a value is needed"))?;
            let kind: String = l.req("type")?;
            let library = match kind.as_str() {
                "fast" => {
                    let d = FastLibrary::default();
                    PowrKind::Fast(FastLibrary {
                        reference_temperature: l.opt("reference_temperature")?,
                        self_shielding: l.get("self_shielding", d.self_shielding)?,
                        max_sigma_zeros: l.get("max_sigma_zeros", d.max_sigma_zeros)?,
                        reference_sigma_zero: l.get("reference_sigma_zero", d.reference_sigma_zero)?,
                        name: l.opt("name")?,
                        fission_spectrum: l.get("fission_spectrum", d.fission_spectrum)?,
                    })
                }
                "thermal" => {
                    let d = ThermalLibrary::default();
                    PowrKind::Thermal(ThermalLibrary {
                        temperature_id: l.get("temperature_id", d.temperature_id)?,
                        name: l.opt("name")?,
                        transport_correction: l.get("transport_correction", d.transport_correction)?,
                        inelastic_mt: l.get("inelastic_mt", d.inelastic_mt)?,
                        elastic_mt: l.get("elastic_mt", d.elastic_mt)?,
                        values: l.get("values", d.values)?,
                    })
                }
                "cpm" => PowrKind::Cpm(l.req("cards")?),
                n => return Err(bad(name, "library type", n, &["fast", "thermal", "cpm"])),
            };
            l.done()?;
            Arc::new(PowrLibrary {
                library,
                collapse: s.get("collapse", true)?,
                detailed_listing: s.get("detailed_listing", false)?,
            })
        }
        "Endf2c" => Arc::new(flow::prustpro::Endf2c),
        "Linear" => {
            let d = flow::prustpro::Linear::default();
            Arc::new(flow::prustpro::Linear {
                tolerance: s.get("tolerance", d.tolerance)?,
                tolerance_table: s.get("tolerance_table", d.tolerance_table)?,
                minimum_cross_section: s.get("minimum_cross_section", d.minimum_cross_section)?,
                keep_evaluated: s.get("keep_evaluated", d.keep_evaluated)?,
                add_comments: s.get("add_comments", d.add_comments)?,
                ranges: s.get("ranges", d.ranges)?,
                by_za: s.get("by_za", d.by_za)?,
            })
        }
        "Recent" => {
            let d = flow::prustpro::Recent::default();
            Arc::new(flow::prustpro::Recent {
                tolerance: s.get("tolerance", d.tolerance)?,
                tolerance_table: s.get("tolerance_table", d.tolerance_table)?,
                minimum_cross_section: s.get("minimum_cross_section", d.minimum_cross_section)?,
                output_no_background: s.get("output_no_background", d.output_no_background)?,
                make_non_negative: s.get("make_non_negative", d.make_non_negative)?,
                edit_mode: s.get("edit_mode", d.edit_mode)?,
                ranges: s.get("ranges", d.ranges)?,
                by_za: s.get("by_za", d.by_za)?,
            })
        }
        "Sigma1" => {
            let d = flow::prustpro::Sigma1::default();
            Arc::new(flow::prustpro::Sigma1 {
                temperature: s.get("temperature", d.temperature)?,
                tolerance: s.get("tolerance", d.tolerance)?,
                tolerance_table: s.get("tolerance_table", d.tolerance_table)?,
                minimum_cross_section: s.get("minimum_cross_section", d.minimum_cross_section)?,
                make_non_negative: s.get("make_non_negative", d.make_non_negative)?,
                broaden_unresolved: s.get("broaden_unresolved", d.broaden_unresolved)?,
                ranges: s.get("ranges", d.ranges)?,
                by_za: s.get("by_za", d.by_za)?,
            })
        }
        "Activate" => Arc::new(flow::prustpro::Activate),
        "Dictin" => Arc::new(flow::prustpro::Dictin),
        "Legend" => {
            let d = flow::prustpro::Legend::default();
            Arc::new(flow::prustpro::Legend {
                tolerance: s.get("tolerance", d.tolerance)?,
                max_cosines: s.get("max_cosines", d.max_cosines)?,
                tabulated_mode: s.get("tabulated_mode", d.tabulated_mode)?,
                legendre_mode: s.get("legendre_mode", d.legendre_mode)?,
                negative_fix: s.get("negative_fix", d.negative_fix)?,
                coef_tests: s.get("coef_tests", d.coef_tests)?,
            })
        }
        "Fixup" => {
            let d = flow::prustpro::Fixup::default();
            Arc::new(flow::prustpro::Fixup {
                delete_mode: s.get("delete_mode", d.delete_mode)?,
                reconstruct_mode: s.get("reconstruct_mode", d.reconstruct_mode)?,
                make_non_negative: s.get("make_non_negative", d.make_non_negative)?,
                delete_out_of_order: s.get("delete_out_of_order", d.delete_out_of_order)?,
                delete_duplicates: s.get("delete_duplicates", d.delete_duplicates)?,
                check_order: s.get("check_order", d.check_order)?,
                check_legal_mf_mt: s.get("check_legal_mf_mt", d.check_legal_mf_mt)?,
                create_missing: s.get("create_missing", d.create_missing)?,
                insert_points: s.get("insert_points", d.insert_points)?,
                uniform_grid: s.get("uniform_grid", d.uniform_grid)?,
                delete_zero_sections: s.get("delete_zero_sections", d.delete_zero_sections)?,
                rules: s.get("rules", d.rules)?,
            })
        }
        "Spectra" => {
            let d = flow::prustpro::Spectra::default();
            Arc::new(flow::prustpro::Spectra {
                tolerance: s.get("tolerance", d.tolerance)?,
                tolerance_table: s.get("tolerance_table", d.tolerance_table)?,
                min_spectrum: s.get("min_spectrum", d.min_spectrum)?,
                keep_evaluated: s.get("keep_evaluated", d.keep_evaluated)?,
            })
        }
        "Select" => {
            let d = flow::prustpro::Select::default();
            Arc::new(flow::prustpro::Select {
                requests: s.req("requests")?,
                label: s.get("label", d.label)?,
                tape_number: s.get("tape_number", d.tape_number)?,
                by_za: s.get("by_za", d.by_za)?,
            })
        }
        "Groupie" => {
            let d = flow::prustpro::Groupie::default();
            Arc::new(flow::prustpro::Groupie {
                group_structure: s.get("group_structure", d.group_structure)?,
                group_bounds: s.get("group_bounds", d.group_bounds)?,
                band_method: s.get("band_method", d.band_method)?,
                weight_spectrum: s.get("weight_spectrum", d.weight_spectrum)?,
                tolerance: s.get("tolerance", d.tolerance)?,
                sigma0_option: s.get("sigma0_option", d.sigma0_option)?,
                extend_low: s.get("extend_low", d.extend_low)?,
                output_options: s.get("output_options", d.output_options)?,
                maxwellian_temp: s.get("maxwellian_temp", d.maxwellian_temp)?,
                library_id: s.get("library_id", d.library_id)?,
                ranges: s.get("ranges", d.ranges)?,
            })
        }
        "Virgin" => {
            let d = flow::prustpro::Virgin::default();
            let title: (String, String) = s.get("title", (d.title[0].clone(), d.title[1].clone()))?;
            Arc::new(flow::prustpro::Virgin {
                title: [title.0, title.1],
                mt_total: s.get("mt_total", d.mt_total)?,
                density_total: s.get("density_total", d.density_total)?,
                mt_reaction: s.get("mt_reaction", d.mt_reaction)?,
                density_reaction: s.get("density_reaction", d.density_reaction)?,
                thicknesses: s.get("thicknesses", d.thicknesses)?,
                group_structure: s.get("group_structure", d.group_structure)?,
                weight_spectrum: s.get("weight_spectrum", d.weight_spectrum)?,
                temperature: s.get("temperature", d.temperature)?,
            })
        }
        n => return Err(setting_error(n, format!("no operation {:?}", n))),
    };
    s.done()?;
    Ok(operation)
}

/// The default settings of an operation, as `build` reads them (for the tests
/// of the Python defaults).
#[pyfunction]
pub(crate) fn default_settings(py: Python<'_>, name: &str) -> PyResult<Py<PyDict>> {
    let d = PyDict::new(py);
    match name {
        "Reconstruct" => {
            let s = Reconstruct::default();
            d.set_item("tolerance", s.tolerance)?;
            d.set_item("max_tolerance", s.max_tolerance)?;
            d.set_item("integral_tolerance", s.integral_tolerance)?;
            d.set_item("temperature", s.temperature)?;
            d.set_item("extra_energies", s.extra_energies)?;
            d.set_item("description", s.description)?;
            d.set_item("label", s.label)?;
        }
        "Broaden" => {
            let s = flow::Broaden::new([0.0]);
            d.set_item("tolerance", s.tolerance)?;
            d.set_item("max_energy", s.max_energy)?;
            d.set_item("max_tolerance", s.max_tolerance)?;
            d.set_item("integral_tolerance", s.integral_tolerance)?;
            d.set_item("bootstrap", s.bootstrap)?;
            d.set_item("start_temperature", s.start_temperature)?;
        }
        "Unresolved" => {
            let s = Unresolved::default();
            d.set_item("temperatures", s.temperatures)?;
            d.set_item("sigma_zeros", s.sigma_zeros)?;
            d.set_item("detailed_listing", s.detailed_listing)?;
        }
        "ProbabilityTables" => {
            let s = ProbabilityTables::default();
            d.set_item("temperatures", s.temperatures)?;
            d.set_item("sigma_zeros", s.sigma_zeros)?;
            d.set_item("bins", s.bins)?;
            d.set_item("ladders", s.ladders)?;
            d.set_item("detailed_listing", s.detailed_listing)?;
            d.set_item("energy_points", s.energy_points)?;
        }
        "Heating" => {
            let s = Heating::default();
            d.set_item("kerma", s.kerma.iter().map(|k| k.name()).collect::<Vec<_>>())?;
            d.set_item("q_values", s.q_values)?;
            d.set_item("local_photons", s.local_photons)?;
            d.set_item("displacement_energy", s.displacement_energy)?;
            d.set_item("listing", "short")?;
            d.set_item("plot", s.plot)?;
        }
        "GasProduction" => {}
        "Thermal" => {
            let s = Thermal::default();
            d.set_item("law", py.None())?;
            d.set_item("inelastic", py.None())?;
            d.set_item("elastic", s.elastic)?;
            d.set_item("reaction", s.reaction)?;
            d.set_item("angle_bins", s.angle_bins)?;
            d.set_item("temperatures", s.temperatures)?;
            d.set_item("tolerance", s.tolerance)?;
            d.set_item("max_energy", s.max_energy)?;
            d.set_item("atoms", s.atoms)?;
            d.set_item("layout", py.None())?;
            d.set_item("detailed_listing", s.detailed_listing)?;
        }
        "GroupAverage" => {
            let s = flow::GroupAverage::new("lanl-30");
            d.set_item("photon_groups", py.None())?;
            d.set_item("weight", weight_value(py, &s.weight)?)?;
            d.set_item("flux", py.None())?;
            d.set_item("legendre_order", s.legendre_order)?;
            d.set_item("temperatures", s.temperatures)?;
            d.set_item("sigma_zeros", s.sigma_zeros)?;
            d.set_item("reactions", s.reactions)?;
            d.set_item("title", s.title)?;
            d.set_item("smoothing", s.smoothing)?;
            d.set_item("detailed_listing", s.detailed_listing)?;
        }
        "FluxCalculator" => {
            let s = FluxCalculator::default();
            d.set_item("upper_energy", s.upper_energy)?;
            d.set_item("potential_cross_section", s.potential_cross_section)?;
            d.set_item("max_points", s.max_points)?;
            d.set_item("sigma_zero_index", s.sigma_zero_index)?;
            d.set_item("admixed_alpha", s.admixed_alpha)?;
            d.set_item("admixed_cross_section", s.admixed_cross_section)?;
            d.set_item("heterogeneity", s.heterogeneity)?;
            d.set_item("external_alpha", s.external_alpha)?;
            d.set_item("external_fraction", s.external_fraction)?;
        }
        "PhotonGroupAverage" => {
            let s = flow::PhotonGroupAverage::new("lanl-12");
            d.set_item("weight", "1/e")?;
            d.set_item("legendre_order", s.legendre_order)?;
            d.set_item("reactions", s.reactions)?;
            d.set_item("all_reactions", s.all_reactions)?;
            d.set_item("title", s.title)?;
            d.set_item("detailed_listing", s.detailed_listing)?;
            d.set_item("form_factors", py.None())?;
        }
        "DtfTables" => {
            let s = DtfTables::new(DtfLayout::None);
            d.set_item("photon_tables", s.photon_tables)?;
            d.set_item("photon_groups", s.photon_groups)?;
            d.set_item("name", s.name)?;
            d.set_item("sigma_zero_index", s.sigma_zero_index)?;
            d.set_item("temperature", s.temperature)?;
            d.set_item("detailed_listing", s.detailed_listing)?;
            d.set_item("plot", "none")?;
        }
        "PowrLibrary" => {
            let s = PowrLibrary::fast();
            d.set_item("collapse", s.collapse)?;
            d.set_item("detailed_listing", s.detailed_listing)?;
        }
        "FastLibrary" => {
            let s = FastLibrary::default();
            d.set_item("reference_temperature", s.reference_temperature)?;
            d.set_item("self_shielding", s.self_shielding)?;
            d.set_item("max_sigma_zeros", s.max_sigma_zeros)?;
            d.set_item("reference_sigma_zero", s.reference_sigma_zero)?;
            d.set_item("name", s.name)?;
            d.set_item("fission_spectrum", s.fission_spectrum)?;
        }
        "ThermalLibrary" => {
            let s = ThermalLibrary::default();
            d.set_item("temperature_id", s.temperature_id)?;
            d.set_item("name", s.name)?;
            d.set_item("transport_correction", s.transport_correction)?;
            d.set_item("inelastic_mt", s.inelastic_mt)?;
            d.set_item("elastic_mt", s.elastic_mt)?;
            d.set_item("values", s.values)?;
        }
        "Mix" => {
            let s = flow::Mix::default();
            d.set_item("reactions", s.reactions)?;
            d.set_item("temperature", s.temperature)?;
            d.set_item("mat", s.mat)?;
            d.set_item("za", s.za)?;
            d.set_item("awr", s.awr)?;
            d.set_item("description", s.description)?;
        }
        "Resxs" => {
            let s = flow::Resxs::new(0.0, 0.0);
            d.set_item("tolerance", s.tolerance)?;
            d.set_item("max_temperatures", s.max_temperatures)?;
            d.set_item("user", s.user)?;
            d.set_item("version", s.version)?;
            d.set_item("text", s.text)?;
        }
        "ScatteringLaw" => {
            let s = flow::ScatteringLaw::default();
            d.set_item("title", s.title)?;
            d.set_item("atoms", s.atoms)?;
            d.set_item("room_temperature_grid", s.room_temperature_grid)?;
            d.set_item("secondary", py.None())?;
            d.set_item("phonon_order", s.phonon_order)?;
            d.set_item("coherent_elastic", s.coherent_elastic)?;
            d.set_item("cold_hydrogen", s.cold_hydrogen)?;
            d.set_item("structure_factor", s.structure_factor)?;
            d.set_item("asymmetric", s.asymmetric)?;
            d.set_item("log_values", s.log_values)?;
            d.set_item("min_value", s.min_value)?;
            d.set_item("listing_level", s.listing_level)?;
            d.set_item("comments", s.comments)?;
        }
        "ScatteringTemperature" => {
            let s = flow::ScatteringTemperature::default();
            d.set_item("spectrum_interval", s.spectrum_interval)?;
            d.set_item("spectrum", s.spectrum)?;
            d.set_item("translational_weight", s.translational_weight)?;
            d.set_item("diffusion_constant", s.diffusion_constant)?;
            d.set_item("continuous_weight", s.continuous_weight)?;
            d.set_item("oscillators", s.oscillators)?;
            d.set_item("kappa_interval", s.kappa_interval)?;
            d.set_item("structure_factor", s.structure_factor)?;
            d.set_item("coherent_fraction", s.coherent_fraction)?;
        }
        n => return Err(setting_error(n, format!("no operation {:?}", n))),
    }
    Ok(d.unbind())
}

/// Make the operation, check its settings and give its description.
#[pyfunction]
pub(crate) fn check_settings(py: Python<'_>, name: &str, settings: &Bound<'_, PyAny>) -> PyResult<String> {
    let s = build(name, settings)?;
    s.validate().map_err(|m| flow_error(py, FlowError::setting(s.name().to_string(), m)))?;
    Ok(s.describe())
}

// ---------------------------------------------------------------------------
// Tap and hooks

/// An operation that calls a Python function with the data and gives the same
/// data on. It takes any kind of data.
pub(crate) struct PyTap {
    pub(crate) f: Py<PyAny>,
    pub(crate) name: String,
}

impl std::fmt::Debug for PyTap {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Tap({})", self.name)
    }
}

impl DynOperation for PyTap {
    fn name(&self) -> &str {
        "Tap"
    }
    fn describe(&self) -> String {
        format!("Tap({})", self.name)
    }
    fn input_kind(&self) -> Option<flow::DataKind> {
        None
    }
    fn output_kind(&self) -> Option<flow::DataKind> {
        None
    }
    fn validate(&self) -> Result<(), String> {
        Ok(())
    }
    fn check_state(&self, _state: &mut State) -> Result<Vec<String>, String> {
        Ok(Vec::new())
    }
    fn apply_any(&self, input: &AnyData, _options: &Options) -> Result<AnyData, flow::Failure> {
        Python::attach(|py| {
            let d = to_py(py, input.clone())?;
            self.f.call1(py, (d,))?;
            Ok::<_, PyErr>(())
        })
        .map_err(|e| flow::Failure::Hook(Box::new(e)))?;
        Ok(input.clone())
    }
}

/// One event of a run, for a hook.
#[pyclass(module = "rustjoy", frozen, name = "OperationEvent")]
pub(crate) struct PyOperationEvent {
    /// The position of the operation (1 is the first).
    #[pyo3(get)]
    pub(crate) position: usize,
    /// The number of operations.
    #[pyo3(get)]
    pub(crate) total: usize,
    /// The operation, for example "Broaden(293.6 K)".
    #[pyo3(get)]
    pub(crate) operation: String,
    /// The name of the operation class, for example "Broaden".
    #[pyo3(get)]
    pub(crate) name: String,
    /// "start", "end" or "warning".
    #[pyo3(get)]
    pub(crate) phase: &'static str,
    /// The text of a warning (None for the other phases).
    #[pyo3(get)]
    pub(crate) warning: Option<String>,
    /// The input of the operation (for a warning: the input of the run).
    #[pyo3(get)]
    pub(crate) input: Py<PyAny>,
    /// The output of the operation (only at the end of an operation).
    #[pyo3(get)]
    pub(crate) output: Option<Py<PyAny>>,
    /// The time the operation took, in seconds (0 before the end).
    #[pyo3(get)]
    pub(crate) seconds: f64,
    /// The NJOY listing of the operation (only at the end of an operation).
    #[pyo3(get)]
    pub(crate) log: String,
    /// Where the operation is in a recipe, for example "branch 2 / Heating #2"
    /// (in a pipeline without branches: the name of the operation).
    #[pyo3(get)]
    pub(crate) path: String,
}

#[pymethods]
impl PyOperationEvent {
    fn __repr__(&self) -> String {
        format!("<OperationEvent {} [{}/{}] {}>", self.phase, self.position, self.total, self.operation)
    }
    /// Deprecated: the old name of `operation` (rustjoy 0.6.0).
    #[getter]
    fn step(&self, py: Python<'_>) -> PyResult<&str> {
        deprecated(py, c"OperationEvent.step is deprecated; use OperationEvent.operation")?;
        Ok(&self.operation)
    }
}

/// Give a `DeprecationWarning` with `message`, for the old names of
/// rustjoy 0.6.0.
pub(crate) fn deprecated(py: Python<'_>, message: &std::ffi::CStr) -> PyResult<()> {
    PyErr::warn(py, &py.get_type::<pyo3::exceptions::PyDeprecationWarning>(), message, 1)
}

pub(crate) struct PyHook(pub(crate) Py<PyAny>);

impl flow::Hook for PyHook {
    fn on_event(&mut self, e: &OperationEvent<'_>) -> Result<(), Box<dyn Error + Send + Sync>> {
        Python::attach(|py| {
            let (phase, warning) = match e.phase {
                Phase::Start => ("start", None),
                Phase::End => ("end", None),
                Phase::Warning(w) => ("warning", Some(w.to_string())),
            };
            let ev = PyOperationEvent {
                position: e.position,
                total: e.total,
                operation: e.operation.describe(),
                name: e.operation.name().to_string(),
                phase,
                warning,
                input: to_py(py, e.input.clone())?,
                output: e.output.map(|o| to_py(py, o.clone())).transpose()?,
                seconds: e.seconds,
                log: e.log().to_string(),
                path: e.operation.name().to_string(),
            };
            self.0.call1(py, (ev,))?;
            Ok::<_, PyErr>(())
        })
        .map_err(|e| Box::new(e) as Box<dyn Error + Send + Sync>)
    }
}

// ---------------------------------------------------------------------------
// Runs

/// Stops the runs that use it, also in the middle of a module.
#[pyclass(module = "rustjoy", frozen, name = "CancelToken")]
#[derive(Default)]
pub(crate) struct PyCancelToken(CancelToken);

#[pymethods]
impl PyCancelToken {
    #[new]
    fn new() -> PyCancelToken {
        PyCancelToken::default()
    }
    /// Stop the runs that use this token. It stays set.
    fn cancel(&self) {
        self.0.cancel();
    }
    /// True after `cancel()`.
    #[getter]
    fn cancelled(&self) -> bool {
        self.0.is_cancelled()
    }
    fn __repr__(&self) -> String {
        format!("<CancelToken{}>", if self.0.is_cancelled() { " cancelled" } else { "" })
    }
}

/// The token of the `cancel` argument of a run.
pub(crate) fn token(cancel: Option<PyRef<'_, PyCancelToken>>) -> CancelToken {
    cancel.map(|c| c.0.clone()).unwrap_or_default()
}

/// The Python exception of a run: `Cancelled` if the token stopped it. `whole`
/// is what ran ("pipeline" or "recipe"): an exception of a Python function or
/// a hook gets a note with the operation.
pub(crate) fn run_error(py: Python<'_>, e: FlowError, token: &CancelToken, whole: &str) -> PyErr {
    let note = match &e {
        FlowError::Hook { position, operation, .. } => {
            Some(format!("in operation {} ({}) of the {}", position, operation, whole))
        }
        _ => None,
    };
    let err = match e {
        FlowError::Data(m) if token.is_cancelled() && m.starts_with("stopped: ") => {
            py_error(py, "Cancelled", "the run was cancelled".into(), &[])
        }
        e => flow_error(py, e),
    };
    if let Some(n) = note {
        add_note(py, &err, &n);
    }
    err
}

/// `BaseException.add_note`. Python 3.10 does not have it: there the note goes
/// into the same attribute, `__notes__`.
fn add_note(py: Python<'_>, err: &PyErr, note: &str) {
    let v = err.value(py);
    if v.call_method1("add_note", (note,)).is_err() {
        // some exceptions take no new attributes
        let _ = match v.getattr("__notes__") {
            Ok(notes) => notes.call_method1("append", (note,)).map(|_| ()),
            Err(_) => v.setattr("__notes__", vec![note]),
        };
    }
}

/// The Rust pipeline of a list of (name, settings) pairs; a name "Tap"
/// has the settings {"function": f, "name": str}.
fn pipeline(operations: &Bound<'_, PyAny>) -> PyResult<Pipeline> {
    let py = operations.py();
    let mut p = Pipeline::new();
    for item in operations.try_iter()? {
        let item = item?;
        let (name, settings): (String, Bound<'_, PyAny>) = item.extract()?;
        let operation: Arc<dyn DynOperation> = if name == "Tap" {
            let d = settings.cast::<PyDict>()?;
            let f = d.get_item("function")?.ok_or_else(|| PyTypeError::new_err("Tap: no function"))?;
            let n: String = d.get_item("name")?.map(|n| n.extract()).transpose()?.unwrap_or_else(|| "function".into());
            Arc::new(PyTap { f: f.unbind(), name: n })
        } else {
            build(&name, &settings)?
        };
        p = p.then(operation).py(py)?;
    }
    Ok(p)
}

/// Check the operations for `data` (no module runs). Returns the warnings as
/// (position, text); raises SettingError or PipelineError.
#[pyfunction]
pub(crate) fn check_operations(py: Python<'_>, operations: &Bound<'_, PyAny>, data: &Bound<'_, PyAny>) -> PyResult<Vec<(usize, String)>> {
    let p = pipeline(operations)?;
    let input = from_py(data)?;
    let s: Vec<&dyn DynOperation> = p.operations().iter().map(|s| s.as_ref()).collect();
    Runner::check(&s, &input).py(py)
}

/// Run the operations on `data`. Returns (the output, the outputs of all the
/// operations if `keep`, else an empty list).
#[pyfunction]
#[pyo3(signature = (operations, data, *, hooks=Vec::new(), threads=None, keep=false, cancel=None))]
pub(crate) fn run_operations(
    py: Python<'_>,
    operations: &Bound<'_, PyAny>,
    data: &Bound<'_, PyAny>,
    hooks: Vec<Py<PyAny>>,
    threads: Option<i64>,
    keep: bool,
    cancel: Option<PyRef<'_, PyCancelToken>>,
) -> PyResult<(Py<PyAny>, Vec<Py<PyAny>>)> {
    let p = pipeline(operations)?;
    let input = from_py(data)?;
    let threads = options(threads)?.threads;
    let mut hooks: Vec<PyHook> = hooks.into_iter().map(PyHook).collect();
    let cancel = token(cancel);
    let r = py.detach(|| {
        let mut runner = Runner::new().threads(threads).keep(keep).cancel(&cancel);
        for h in hooks.iter_mut() {
            runner = runner.hook(h);
        }
        let out = runner.run_pipeline(&p, &input)?;
        Ok::<_, FlowError>((out, runner.take_kept()))
    });
    let (out, kept) = r.map_err(|e| run_error(py, e, &cancel, "pipeline"))?;
    let kept = kept.into_iter().map(|d| to_py(py, d)).collect::<PyResult<Vec<_>>>()?;
    Ok((to_py(py, out)?, kept))
}

// ---------------------------------------------------------------------------
// Functions

/// Mix the cross sections of materials (MIXR).
#[pyfunction]
#[pyo3(signature = (parts, settings, *, threads=None))]
pub(crate) fn mix(
    py: Python<'_>,
    parts: Vec<(PyPointwise, f64)>,
    settings: &Bound<'_, PyAny>,
    threads: Option<i64>,
) -> PyResult<PyPointwise> {
    let mut s = Settings::new("mix", settings)?;
    let d = flow::Mix::default();
    let m = flow::Mix {
        reactions: s.get("reactions", d.reactions)?,
        temperature: s.opt("temperature")?,
        mat: s.get("mat", d.mat)?,
        za: s.get("za", d.za)?,
        awr: s.get("awr", d.awr)?,
        description: s.get("description", d.description)?,
    };
    s.done()?;
    let o = options(threads)?;
    let parts: Vec<(&flow::Pointwise, f64)> = parts.iter().map(|(p, w)| (&p.0, *w)).collect();
    py.detach(|| flow::mix_with(&parts, &m, &o)).py(py).map(PyPointwise)
}

/// The resonance cross sections of materials for plots (RESXSR).
#[pyfunction]
#[pyo3(signature = (parts, settings, *, threads=None))]
pub(crate) fn resxs(
    py: Python<'_>,
    parts: Vec<(String, PyPointwise)>,
    settings: &Bound<'_, PyAny>,
    threads: Option<i64>,
) -> PyResult<PyProduct> {
    let mut s = Settings::new("resxs", settings)?;
    let d = flow::Resxs::new(s.req("min_energy")?, s.req("max_energy")?);
    let r = flow::Resxs {
        tolerance: s.get("tolerance", d.tolerance)?,
        max_temperatures: s.opt("max_temperatures")?,
        user: s.get("user", d.user.clone())?,
        version: s.get("version", d.version)?,
        text: s.get("text", d.text.clone())?,
        ..d
    };
    s.done()?;
    let o = options(threads)?;
    let parts: Vec<(&str, &flow::Pointwise)> = parts.iter().map(|(n, p)| (n.as_str(), &p.0)).collect();
    py.detach(|| flow::resxs_with(&parts, &r, &o)).py(py).map(PyProduct)
}

fn temperature(v: &Bound<'_, PyAny>) -> PyResult<flow::ScatteringTemperature> {
    let mut s = Settings::new("ScatteringTemperature", v)?;
    let d = flow::ScatteringTemperature::default();
    let t = flow::ScatteringTemperature {
        temperature: s.req("temperature")?,
        spectrum_interval: s.get("spectrum_interval", d.spectrum_interval)?,
        spectrum: s.get("spectrum", d.spectrum)?,
        translational_weight: s.get("translational_weight", d.translational_weight)?,
        diffusion_constant: s.get("diffusion_constant", d.diffusion_constant)?,
        continuous_weight: s.get("continuous_weight", d.continuous_weight)?,
        oscillators: s.get("oscillators", d.oscillators)?,
        kappa_interval: s.get("kappa_interval", d.kappa_interval)?,
        structure_factor: s.get("structure_factor", d.structure_factor)?,
        coherent_fraction: s.get("coherent_fraction", d.coherent_fraction)?,
    };
    s.done()?;
    Ok(t)
}

fn temperatures(v: Option<Bound<'_, PyAny>>) -> PyResult<Vec<flow::ScatteringTemperature>> {
    match v {
        None => Ok(Vec::new()),
        Some(v) => v.try_iter()?.map(|t| temperature(&t?)).collect(),
    }
}

/// A thermal scattering law (LEAPR), as an Evaluation for Thermal.
#[pyfunction]
#[pyo3(signature = (settings, *, threads=None))]
pub(crate) fn scattering_law(py: Python<'_>, settings: &Bound<'_, PyAny>, threads: Option<i64>) -> PyResult<PyEvaluation> {
    let mut s = Settings::new("scattering_law", settings)?;
    let d = flow::ScatteringLaw::default();
    let secondary = match sub(&mut s, "secondary")? {
        None => None,
        Some(mut x) => {
            let model = match x.name("model", "tabulated")?.as_str() {
                "tabulated" => flow::SecondaryModel::Tabulated,
                "free-gas" => flow::SecondaryModel::FreeGas,
                "diffusion" => flow::SecondaryModel::Diffusion,
                n => return Err(bad("scattering_law", "model", n, &["tabulated", "free-gas", "diffusion"])),
            };
            let r = flow::SecondaryScatterer {
                model,
                mass_ratio: x.req("mass_ratio")?,
                free_cross_section: x.req("free_cross_section")?,
                atoms: x.get("atoms", 1)?,
                temperatures: temperatures(x.any("temperatures")?)?,
            };
            x.done()?;
            Some(r)
        }
    };
    let law = flow::ScatteringLaw {
        title: s.get("title", d.title)?,
        mat: s.req("mat")?,
        za: s.req("za")?,
        mass_ratio: s.req("mass_ratio")?,
        free_cross_section: s.req("free_cross_section")?,
        atoms: s.get("atoms", d.atoms)?,
        alpha: s.req("alpha")?,
        beta: s.req("beta")?,
        room_temperature_grid: s.get("room_temperature_grid", d.room_temperature_grid)?,
        temperatures: temperatures(s.any("temperatures")?)?,
        secondary,
        phonon_order: s.get("phonon_order", d.phonon_order)?,
        coherent_elastic: s.get("coherent_elastic", d.coherent_elastic)?,
        cold_hydrogen: s.get("cold_hydrogen", d.cold_hydrogen)?,
        structure_factor: s.get("structure_factor", d.structure_factor)?,
        asymmetric: s.get("asymmetric", d.asymmetric)?,
        log_values: s.get("log_values", d.log_values)?,
        min_value: s.get("min_value", d.min_value)?,
        listing_level: s.get("listing_level", d.listing_level)?,
        comments: s.get("comments", d.comments)?,
    };
    s.done()?;
    let o = options(threads)?;
    py.detach(|| flow::scattering_law_with(&law, &o)).py(py).map(PyEvaluation)
}

/// The names of the file formats (the newest first).
#[pyfunction]
pub(crate) fn formats() -> Vec<String> {
    flow::format::names()
}

/// The names of the neutron group structures, of the photon group
/// structures, of the kerma values and of the weight functions.
#[pyfunction]
pub(crate) fn names(py: Python<'_>) -> PyResult<Py<PyDict>> {
    let d = PyDict::new(py);
    d.set_item("neutron_groups", flow::neutron_group_names())?;
    d.set_item("photon_groups", flow::photon_group_names())?;
    d.set_item("kerma", flow::names::KERMA.iter().map(|k| k.0).collect::<Vec<_>>())?;
    d.set_item("weights", WEIGHTS.to_vec())?;
    Ok(d.unbind())
}

enum OwnedMergeInput {
    Pointwise(flow::Pointwise),
    Evaluation(flow::Evaluation),
    Tape(njoy::tape::Tape),
}

impl OwnedMergeInput {
    fn as_ref(&self) -> flow::prustpro::MergeInput<'_> {
        match self {
            OwnedMergeInput::Pointwise(p) => flow::prustpro::MergeInput::Pointwise(p),
            OwnedMergeInput::Evaluation(e) => flow::prustpro::MergeInput::Evaluation(e),
            OwnedMergeInput::Tape(t) => flow::prustpro::MergeInput::Tape(t),
        }
    }
}

fn extract_merge_inputs(inputs: &[Bound<'_, PyAny>]) -> PyResult<Vec<OwnedMergeInput>> {
    let mut out = Vec::with_capacity(inputs.len());
    for item in inputs {
        if let Ok(p) = item.cast::<PyPointwise>() {
            out.push(OwnedMergeInput::Pointwise(p.get().0.clone()));
        } else if let Ok(e) = item.cast::<PyEvaluation>() {
            out.push(OwnedMergeInput::Evaluation(e.get().0.clone()));
        } else if let Ok(t) = item.cast::<Tape>() {
            out.push(OwnedMergeInput::Tape(crate::get(t)));
        } else {
            return Err(PyTypeError::new_err(format!(
                "merge inputs must be Pointwise, Evaluation, or Tape, not {}",
                item.get_type().name()?
            )));
        }
    }
    Ok(out)
}

#[pyfunction]
#[pyo3(signature = (inputs, *, label="", tape_number=1, by_za=false, requests=Vec::new()))]
fn prepro_merge(
    py: Python<'_>,
    inputs: Vec<Bound<'_, PyAny>>,
    label: &str,
    tape_number: i32,
    by_za: bool,
    requests: Vec<(i32, i32, i32, i32, i32, i32)>,
) -> PyResult<PyLibrary> {
    let owned = extract_merge_inputs(&inputs)?;
    let opts = njoy::prepro::MergerOpts {
        label: label.to_string(),
        tape_number,
        by_za,
        requests,
    };
    py.detach(move || {
        let refs: Vec<flow::prustpro::MergeInput<'_>> = owned.iter().map(OwnedMergeInput::as_ref).collect();
        flow::prustpro::prepro_merge_library(&refs, &opts)
    })
    .py(py)
    .map(PyLibrary)
}

#[pyfunction]
#[pyo3(signature = (inputs, *, label="", tape_number=1, by_za=false, requests=Vec::new()))]
fn prepro_merge_pointwise(
    py: Python<'_>,
    inputs: Vec<Bound<'_, PyAny>>,
    label: &str,
    tape_number: i32,
    by_za: bool,
    requests: Vec<(i32, i32, i32, i32, i32, i32)>,
) -> PyResult<PyPointwise> {
    let owned = extract_merge_inputs(&inputs)?;
    let opts = njoy::prepro::MergerOpts {
        label: label.to_string(),
        tape_number,
        by_za,
        requests,
    };
    py.detach(move || {
        let refs: Vec<flow::prustpro::MergeInput<'_>> = owned.iter().map(OwnedMergeInput::as_ref).collect();
        flow::prustpro::prepro_merge_pointwise(&refs, &opts)
    })
    .py(py)
    .map(PyPointwise)
}

#[pyfunction]
#[pyo3(signature = (parts, settings))]
fn prepro_mix(
    py: Python<'_>,
    parts: Vec<(Bound<'_, PyPointwise>, i32, f64)>,
    settings: &Bound<'_, PyAny>,
) -> PyResult<PyPointwise> {
    let mut s = Settings::new("PreproMix", settings)?;
    let d = flow::prustpro::PreproMix::default();
    let title: (String, String) = s.get("title", (d.title[0].clone(), d.title[1].clone()))?;
    let cfg = flow::prustpro::PreproMix {
        title: [title.0, title.1],
        za: s.get("za", d.za)?,
        mat: s.get("mat", d.mat)?,
        mf: s.get("mf", d.mf)?,
        mt: s.get("mt", d.mt)?,
        by_atoms: s.get("by_atoms", d.by_atoms)?,
    };
    s.done()?;
    let items: Vec<(flow::Pointwise, i32, f64)> =
        parts.iter().map(|(p, mt, density)| (p.get().0.clone(), *mt, *density)).collect();
    py.detach(move || {
        let refs: Vec<(&flow::Pointwise, i32, f64)> = items.iter().map(|(p, mt, w)| (p, *mt, *w)).collect();
        flow::prustpro::prepro_mix(&refs, &cfg)
    })
    .py(py)
    .map(PyPointwise)
}

#[pyfunction]
#[pyo3(signature = (data, *, ranges=Vec::new()))]
fn sixpak<'py>(
    py: Python<'py>,
    data: &Bound<'py, PyPointwise>,
    ranges: Vec<(i32, i32, i32, i32)>,
) -> PyResult<Bound<'py, PyDict>> {
    let pw = data.get().0.clone();
    let out = py.detach(move || flow::prustpro::sixpak_with(&pw, &ranges)).py(py)?;
    let d = PyDict::new(py);
    let set = |key: &str, opt: Option<njoy::tape::Tape>| -> PyResult<()> {
        match opt {
            Some(tp) => d.set_item(key, Tape::new(tp)),
            None => d.set_item(key, py.None()),
        }
    };
    set("mf3", out.mf3)?;
    set("mf4", out.mf4)?;
    set("mf5", out.mf5)?;
    set("mf9", out.mf9)?;
    set("mf12", out.mf12)?;
    set("mf14", out.mf14)?;
    set("mf15", out.mf15)?;
    d.set_item("record", PyRecord(Arc::new(out.record)))?;
    Ok(d)
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<PyEvaluation>()?;
    m.add_class::<PyLibrary>()?;
    m.add_class::<PyPointwise>()?;
    m.add_class::<PyGroupwise>()?;
    m.add_class::<PyProduct>()?;
    m.add_class::<PyRecord>()?;
    m.add_class::<PyOperationEvent>()?;
    m.add_class::<PyCancelToken>()?;
    m.add_function(wrap_pyfunction!(default_settings, m)?)?;
    m.add_function(wrap_pyfunction!(check_settings, m)?)?;
    m.add_function(wrap_pyfunction!(check_operations, m)?)?;
    m.add_function(wrap_pyfunction!(run_operations, m)?)?;
    m.add_function(wrap_pyfunction!(mix, m)?)?;
    m.add_function(wrap_pyfunction!(resxs, m)?)?;
    m.add_function(wrap_pyfunction!(scattering_law, m)?)?;
    m.add_function(wrap_pyfunction!(prepro_merge, m)?)?;
    m.add_function(wrap_pyfunction!(prepro_merge_pointwise, m)?)?;
    m.add_function(wrap_pyfunction!(prepro_mix, m)?)?;
    m.add_function(wrap_pyfunction!(sixpak, m)?)?;
    m.add_function(wrap_pyfunction!(formats, m)?)?;
    m.add_function(wrap_pyfunction!(names, m)?)?;
    let _ = PyTuple::empty(m.py());
    Ok(())
}

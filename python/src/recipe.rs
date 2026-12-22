//! Python bindings of `rustjoy::flow::recipe`: recipes with branches (`&`),
//! joins (`Merger`), `Keep`, `Sixpak` and Python functions as operations.
//!
//! A recipe comes from Python as a tree of specs:
//! `("Chain", [spec, ...])`, `("Fork", [spec, ...])`, or an operation
//! `(name, settings)`. The names "Keep", "Merger", "Select", "Sixpak",
//! "Func" and "Tap" are the recipe operations; the other names are module operations
//! (see `flow::build`).

use std::error::Error;
use std::sync::Arc;

use pyo3::exceptions::PyTypeError;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyTuple};

use njoy::cancel::CancelToken;
use njoy::deck::Options;
use njoy::flow::recipe::{self, Keep, Leaf, Merger, Node, Recipe, RecipeEvent, RecipeRunner, Shape, Sixpak, OperationLeaf, Value};
use njoy::flow::{Failure, FlowError, Phase, State};
use njoy::prepro::{LinearOpts, MergerOpts};

use crate::flow::{
    build, from_py, run_error, to_py, token, OrPy, PyCancelToken, PyHook, PyOperationEvent, Settings,
};
use crate::{get, options, Tape};

// ---------------------------------------------------------------------------
// Values

/// A value as a Python object: the data types, a `Tape` (many materials),
/// `None`, or a tuple. No data is copied: the object holds a reference.
fn value_to_py(py: Python<'_>, v: &Value) -> PyResult<Py<PyAny>> {
    Ok(match v {
        Value::None => py.None(),
        Value::Data(d) => to_py(py, d.clone())?,
        Value::Tape(t) => Py::new(py, Tape::new(t.clone()))?.into_any(),
        Value::Tuple(items) => {
            let items = items.iter().map(|x| value_to_py(py, x)).collect::<PyResult<Vec<_>>>()?;
            PyTuple::new(py, items)?.into_any().unbind()
        }
    })
}

/// The value of a Python object (the input of a recipe, or what a Python
/// function operation gives).
fn value_from_py(o: &Bound<'_, PyAny>) -> PyResult<Value> {
    if o.is_none() {
        return Ok(Value::None);
    }
    if let Ok(t) = o.cast::<Tape>() {
        return Ok(Value::from(get(t)));
    }
    if let Ok(t) = o.cast::<PyTuple>() {
        return t.iter().map(|x| value_from_py(&x)).collect::<PyResult<Vec<_>>>().map(Value::Tuple);
    }
    if o.is_instance_of::<pyo3::types::PyList>() {
        return o.try_iter()?.map(|x| value_from_py(&x?)).collect::<PyResult<Vec<_>>>().map(Value::Tuple);
    }
    from_py(o).map(Value::Data).map_err(|_| {
        let name = o.get_type().name().map(|n| n.to_string()).unwrap_or_default();
        PyTypeError::new_err(format!(
            "a recipe takes or gives an Evaluation, Pointwise, Groupwise, Product, Tape, None or a tuple of them, \
             not {}",
            name
        ))
    })
}

// ---------------------------------------------------------------------------
// A Python function as an operation

/// An operation that calls a Python function with its input and gives what the
/// function returns. The data is converted to Python objects only for this
/// operation (a reference, not a copy).
struct PyFunc {
    f: Py<PyAny>,
    name: String,
}

impl std::fmt::Debug for PyFunc {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Operation({})", self.name)
    }
}

impl Leaf for PyFunc {
    fn name(&self) -> &str {
        &self.name
    }
    fn describe(&self) -> String {
        format!("Operation({})", self.name)
    }
    fn shape(&self, _input: &Shape) -> Result<Shape, String> {
        Ok(Shape::Any)
    }
    fn apply(&self, input: &Value, _options: &Options) -> Result<Value, Failure> {
        Python::attach(|py| {
            let arg = value_to_py(py, input)?;
            let out = self.f.call1(py, (arg,))?;
            value_from_py(out.bind(py))
        })
        .map_err(|e| Failure::Hook(Box::new(e)))
    }
}

// ---------------------------------------------------------------------------
// Tap in a recipe

/// `Tap(function)` in a recipe: it calls the function with its input and
/// gives the same input on. It takes any value, also the tuple of a fork, and
/// it changes neither the shape nor the state of the data.
struct PyTapLeaf {
    f: Py<PyAny>,
    name: String,
}

impl std::fmt::Debug for PyTapLeaf {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Tap({})", self.name)
    }
}

impl Leaf for PyTapLeaf {
    fn name(&self) -> &str {
        "Tap"
    }
    fn describe(&self) -> String {
        format!("Tap({})", self.name)
    }
    fn shape(&self, input: &Shape) -> Result<Shape, String> {
        Ok(input.clone())
    }
    fn check_state(&self, state: Option<State>, _input: &Shape) -> Result<(Option<State>, Vec<String>), String> {
        Ok((state, Vec::new()))
    }
    fn apply(&self, input: &Value, _options: &Options) -> Result<Value, Failure> {
        Python::attach(|py| {
            let arg = value_to_py(py, input)?;
            self.f.call1(py, (arg,))?;
            Ok::<_, PyErr>(())
        })
        .map_err(|e| Failure::Hook(Box::new(e)))?;
        Ok(input.clone())
    }
}

// ---------------------------------------------------------------------------
// Specs

fn merger(name: &str, settings: &Bound<'_, PyAny>) -> PyResult<Merger> {
    let mut s = Settings::new(name, settings)?;
    let d = MergerOpts::default();
    let opts = MergerOpts {
        label: s.get("label", d.label)?,
        tape_number: s.get("tape_number", d.tape_number)?,
        by_za: s.get("by_za", d.by_za)?,
        requests: s.get("requests", d.requests)?,
    };
    s.done()?;
    Ok(Merger { opts, select: name == "Select" })
}

fn sixpak(settings: &Bound<'_, PyAny>) -> PyResult<Sixpak> {
    let mut s = Settings::new("Sixpak", settings)?;
    let d = Sixpak::default();
    let r = Sixpak {
        ranges: s.get("ranges", d.ranges)?,
        linear: LinearOpts {
            tolerance: s.get("tolerance", d.linear.tolerance)?,
            minimum_cross_section: s.get("minimum_cross_section", d.linear.minimum_cross_section)?,
            keep_evaluated: s.get("keep_evaluated", d.linear.keep_evaluated)?,
            add_comments: s.get("add_comments", d.linear.add_comments)?,
            ..d.linear
        },
    };
    s.done()?;
    Ok(r)
}

fn function(name: &str, settings: &Bound<'_, PyAny>) -> PyResult<(Py<PyAny>, String)> {
    let d = settings.cast::<PyDict>()?;
    let f = d.get_item("function")?.ok_or_else(|| PyTypeError::new_err(format!("{}: no function", name)))?;
    let n: String = d.get_item("name")?.map(|n| n.extract()).transpose()?.unwrap_or_else(|| "function".into());
    Ok((f.unbind(), n))
}

/// The node of a spec.
fn node(spec: &Bound<'_, PyAny>) -> PyResult<Node> {
    let (name, body): (String, Bound<'_, PyAny>) = spec.extract()?;
    let list = |body: &Bound<'_, PyAny>| -> PyResult<Vec<Node>> { body.try_iter()?.map(|x| node(&x?)).collect() };
    Ok(match name.as_str() {
        "Chain" => Node::Chain(list(&body)?),
        "Fork" => Node::Fork(list(&body)?),
        "Keep" => {
            Settings::new("Keep", &body)?.done()?;
            Node::leaf(Keep)
        }
        "Merger" | "Select" => Node::leaf(merger(&name, &body)?),
        "Sixpak" => Node::leaf(sixpak(&body)?),
        "Func" => {
            let (f, name) = function("Operation", &body)?;
            Node::leaf(PyFunc { f, name })
        }
        "Tap" => {
            let (f, name) = function("Tap", &body)?;
            Node::leaf(PyTapLeaf { f, name })
        }
        _ => Node::Leaf(Arc::new(OperationLeaf(build(&name, &body)?))),
    })
}

fn recipe_of(spec: &Bound<'_, PyAny>) -> PyResult<Recipe> {
    Ok(Recipe::unchecked(node(spec)?))
}

// ---------------------------------------------------------------------------
// Hooks

impl recipe::RecipeHook for PyHook {
    fn on_event(&mut self, e: &RecipeEvent<'_>) -> Result<(), Box<dyn Error + Send + Sync>> {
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
                input: value_to_py(py, e.input)?,
                output: e.output.map(|o| value_to_py(py, o)).transpose()?,
                seconds: e.seconds,
                log: e.log().to_string(),
                path: e.path.to_string(),
            };
            self.0.call1(py, (ev,))?;
            Ok::<_, PyErr>(())
        })
        .map_err(|e| Box::new(e) as Box<dyn Error + Send + Sync>)
    }
}

// ---------------------------------------------------------------------------
// Functions

/// Check a recipe. With no data: the settings and that each operation can take
/// what the operation before it gives (as Python builds the recipe). With data:
/// also the state rules. Returns (the kind of output: "Pointwise",
/// "tuple[2]", "any", ...; the warnings as (position, path, text)).
#[pyfunction]
#[pyo3(signature = (spec, data=None))]
fn recipe_check(
    py: Python<'_>,
    spec: &Bound<'_, PyAny>,
    data: Option<&Bound<'_, PyAny>>,
) -> PyResult<(String, Vec<(usize, String, String)>)> {
    let r = recipe_of(spec)?;
    r.validate().py(py)?;
    match data {
        None => Ok((r.shape(&Shape::Any).py(py)?.short(), Vec::new())),
        Some(d) => {
            let v = value_from_py(d)?;
            let shape = r.shape(&v.shape()).py(py)?;
            Ok((shape.short(), r.check(&v).py(py)?))
        }
    }
}

/// The path of each operation of a recipe, in order.
#[pyfunction]
fn recipe_paths(spec: &Bound<'_, PyAny>) -> PyResult<Vec<String>> {
    Ok(recipe_of(spec)?.paths().to_vec())
}

/// A readable description of a recipe.
#[pyfunction]
fn recipe_describe(spec: &Bound<'_, PyAny>) -> PyResult<String> {
    Ok(recipe_of(spec)?.describe())
}

/// Run a recipe on `data`, with the GIL released. Only the output is kept.
#[pyfunction]
#[pyo3(signature = (spec, data, *, hooks=Vec::new(), threads=None, cancel=None))]
fn run_recipe(
    py: Python<'_>,
    spec: &Bound<'_, PyAny>,
    data: &Bound<'_, PyAny>,
    hooks: Vec<Py<PyAny>>,
    threads: Option<i64>,
    cancel: Option<PyRef<'_, PyCancelToken>>,
) -> PyResult<Py<PyAny>> {
    let r = recipe_of(spec)?;
    let input = value_from_py(data)?;
    let threads = options(threads)?.threads;
    let mut hooks: Vec<PyHook> = hooks.into_iter().map(PyHook).collect();
    let cancel = token(cancel);
    let out = py.detach(|| {
        let mut runner = RecipeRunner::new().threads(threads).cancel(&cancel);
        for h in hooks.iter_mut() {
            runner = runner.hook(h);
        }
        runner.run(&r, input)
    });
    match out {
        Ok(v) => value_to_py(py, &v),
        Err(e) => Err(error_with_path(py, e, &cancel)),
    }
}

/// The Python exception of a recipe error. A Python exception of an operation
/// function or a hook gets a note with the operation and its path.
fn error_with_path(py: Python<'_>, e: FlowError, cancel: &CancelToken) -> PyErr {
    let note = match &e {
        FlowError::Hook { position, operation, .. } => Some(format!("in operation {} ({}) of the recipe", position, operation)),
        _ => None,
    };
    let err = run_error(py, e, cancel);
    if let Some(n) = note {
        let _ = err.value(py).call_method1("add_note", (n,));
    }
    err
}

pub(crate) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(recipe_check, m)?)?;
    m.add_function(wrap_pyfunction!(recipe_paths, m)?)?;
    m.add_function(wrap_pyfunction!(recipe_describe, m)?)?;
    m.add_function(wrap_pyfunction!(run_recipe, m)?)?;
    Ok(())
}

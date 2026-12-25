//! Recipes: operations joined in a graph, with branches (`&`) and joins
//! ([`Merger`]).
//!
//! A [`Recipe`] is a tree of [`Node`]s. A chain runs its nodes one after
//! the other; a fork gives its input to each branch and gives a tuple of
//! the branch outputs. A [`Merger`] joins a tuple into one tape.
//!
//! ```no_run
//! use std::sync::Arc;
//! use rustjoy::flow::*;
//! use rustjoy::flow::recipe::*;
//!
//! # fn main() -> rustjoy::flow::Result<()> {
//! let pointwise = Node::chain([Node::operation(prustpro::Linear::default()), Node::operation(prustpro::Recent::default())]);
//! let njoy = Node::operation(Reconstruct::default());
//! let recipe = Recipe::new(Node::chain([
//!     Node::fork([pointwise, njoy]),
//!     Node::leaf(Merger::new(Vec::new())),
//! ]))?;
//! let endf = Evaluation::from_file("n-028_Ni_063.endf")?;
//! let out = RecipeRunner::new().run(&recipe, Value::from(endf))?;
//! # Ok(()) }
//! ```
//!
//! # Data and memory
//!
//! The data stays in Rust between the operations: a [`Value`] holds the same
//! reference-counted tapes as the data types, so a clone copies no data.
//! The runner moves each value along: the input of an operation is freed when the
//! operation ends (unless a later operation or a hook still holds it). The input of a
//! fork is kept until the last branch has used it. No operation keeps its output.
//!
//! # Branches in parallel
//!
//! With 2 or more threads, the branches of a fork run at the same time in
//! threads of their own, and each branch gets an equal part of the threads.
//! When a branch fails, the other branches stop at once, also in the middle
//! of a module.
//! With 1 thread, the branches run one after the other: the peak memory is
//! then lower (the data of only one branch at a time), but the run takes
//! longer.

use std::collections::HashMap;
use std::error::Error;
use std::fmt;
use std::sync::{Arc, Mutex};
use std::time::Instant;

use crate::cancel::{self, CancelToken, Watch};
use crate::deck::Options;
use crate::prepro::{self, LinearOpts, MergerOpts, SixpakOpts};
use crate::tape::Tape;

use super::data::{AnyData, Evaluation, Groupwise, Pointwise, Processed, Record};
use super::error::{FlowError, Result};
use super::format::DataKind;
use super::header;
use super::operation::{DynOperation, Failure, Phase, State};

// ---------------------------------------------------------------------------
// Value

/// The data between two nodes of a recipe.
#[derive(Clone, Debug)]
pub enum Value {
    /// No tape (for example [`Sixpak`] when there is no MF=6 data).
    None,
    /// Data of one material.
    Data(AnyData),
    /// A tape with more than one material (for example the output of a
    /// [`Merger`] of many materials).
    Tape(Tape),
    /// The outputs of the branches of a fork, in order.
    Tuple(Vec<Value>),
}

impl From<AnyData> for Value {
    fn from(d: AnyData) -> Value {
        Value::Data(d)
    }
}

impl From<Evaluation> for Value {
    fn from(d: Evaluation) -> Value {
        Value::Data(AnyData::Evaluation(d))
    }
}

impl From<Pointwise> for Value {
    fn from(d: Pointwise) -> Value {
        Value::Data(AnyData::Pointwise(d))
    }
}

impl From<Tape> for Value {
    /// A tape as data of one material (pointwise if the tape has one block
    /// at a temperature, else an evaluation is not possible), or a tape
    /// value if it has many materials.
    fn from(t: Tape) -> Value {
        match Pointwise::from_tape(t.clone()) {
            Ok(p) => Value::Data(AnyData::Pointwise(p)),
            Err(_) => Value::Tape(t),
        }
    }
}

impl Value {
    /// The shape of the value, for the checks.
    pub fn shape(&self) -> Shape {
        match self {
            Value::None => Shape::MaybeNone(None),
            // Data keeps its kind, as in a plain pipeline: an evaluation does
            // not go into an operation that needs pointwise data.
            Value::Data(d) => Shape::One { kind: Some(d.kind()), loose: false },
            Value::Tape(_) => Shape::One { kind: None, loose: true },
            Value::Tuple(v) => Shape::Tuple(v.iter().map(Value::shape).collect()),
        }
    }

    /// The tape of a value of one tape.
    pub fn tape(&self) -> Option<&Tape> {
        match self {
            Value::Data(d) => Some(d.tape()),
            Value::Tape(t) => Some(t),
            _ => None,
        }
    }

    /// The data of a value of one material.
    pub fn data(&self) -> Option<&AnyData> {
        match self {
            Value::Data(d) => Some(d),
            _ => None,
        }
    }

    /// The listing of the last operation that made the value ("" if none).
    pub fn last_listing(&self) -> &str {
        match self {
            Value::Data(d) => d.last_listing(),
            _ => "",
        }
    }

    /// The listing of the operation that made this value from `input`: empty
    /// if the operation gave its input on and ran no module.
    pub fn listing_after(&self, input: &Value) -> &str {
        fn gave(input: &Value, out: &AnyData) -> bool {
            match input {
                Value::Data(d) => out.listing_after(d).is_empty(),
                Value::Tuple(v) => v.iter().any(|x| gave(x, out)),
                _ => false,
            }
        }
        match self {
            Value::Data(d) if !gave(input, d) => d.last_listing(),
            _ => "",
        }
    }

    fn what(&self) -> String {
        match self {
            Value::None => "no tape (None)".into(),
            Value::Data(d) => format!("{} data", d.kind().name()),
            Value::Tape(_) => "a tape of many materials".into(),
            Value::Tuple(v) => format!("a tuple of {} tapes", v.len()),
        }
    }
}

/// True if data of kind `have` can be converted to kind `need` without loss:
/// an ENDF tape of one material can be an evaluation or pointwise data.
fn convertible(have: DataKind, need: DataKind) -> bool {
    have == need
        || matches!(
            (have, need),
            (DataKind::Evaluation, DataKind::Pointwise) | (DataKind::Pointwise, DataKind::Evaluation)
        )
}

/// The data of `v` as the kind `need` (`None`: any kind). Pointwise data
/// and evaluations convert to each other (the tape is the same; nothing is
/// copied), and a tape value converts to the kind if it has one material.
pub fn convert(v: &Value, need: Option<DataKind>) -> std::result::Result<AnyData, Failure> {
    let data = |t: &Tape, k: DataKind| -> std::result::Result<AnyData, Failure> {
        Ok(match k {
            DataKind::Evaluation => AnyData::Evaluation(Evaluation::from_tape(t.clone())?),
            DataKind::Groupwise => AnyData::Groupwise(Groupwise::from_tape(t.clone())?),
            _ => AnyData::Pointwise(Pointwise::from_tape(t.clone())?),
        })
    };
    match (v, need) {
        (Value::Data(d), None) => Ok(d.clone()),
        (Value::Data(d), Some(k)) if d.kind() == k => Ok(d.clone()),
        (Value::Data(AnyData::Evaluation(e)), Some(DataKind::Pointwise)) => {
            let mut p = Pointwise::from_tape(e.tape().clone())?;
            p.evaluation = Some(e.clone());
            Ok(AnyData::Pointwise(p))
        }
        (Value::Data(AnyData::Pointwise(p)), Some(DataKind::Evaluation)) => {
            Ok(AnyData::Evaluation(Evaluation::from_tape(p.tape().clone())?))
        }
        (Value::Tape(t), Some(k)) => data(t, k),
        (Value::Tape(t), None) => data(t, DataKind::Pointwise),
        (v, Some(k)) => Err(Failure::Data(format!("the operation needs {} data, but it got {}", k.name(), v.what()))),
        (v, None) => Err(Failure::Data(format!("the operation needs one tape, but it got {}", v.what()))),
    }
}

// ---------------------------------------------------------------------------
// Shape

/// What the checks know about a value before a run.
#[derive(Clone, Debug, PartialEq)]
pub enum Shape {
    /// Not known (the output of a Python function).
    Any,
    /// One tape of the kind (`None`: any kind). `loose`: the tape converts
    /// to an evaluation or to pointwise data (a tape, and the output of a
    /// merger); else it must be the kind that the next operation takes.
    One {
        /// The kind of data.
        kind: Option<DataKind>,
        /// The tape converts to other kinds.
        loose: bool,
    },
    /// One tape of the kind, or no tape ([`Sixpak`]).
    MaybeNone(Option<DataKind>),
    /// A tuple of the shapes (the output of a fork).
    Tuple(Vec<Shape>),
}

impl fmt::Display for Shape {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Shape::Any => write!(f, "any data"),
            Shape::One { kind: Some(k), .. } => write!(f, "{} data", k.name()),
            Shape::One { kind: None, .. } => write!(f, "one tape"),
            Shape::MaybeNone(Some(k)) => write!(f, "{} data or None", k.name()),
            Shape::MaybeNone(None) => write!(f, "one tape or None"),
            Shape::Tuple(v) => write!(f, "a tuple of {} tapes", v.len()),
        }
    }
}

impl Shape {
    /// One tape of the kind `kind`, that does not convert.
    pub fn one(kind: DataKind) -> Shape {
        Shape::One { kind: Some(kind), loose: false }
    }

    /// The shape as Python would name it: `Pointwise`, `tuple[2]`, `any`.
    pub fn short(&self) -> String {
        match self {
            Shape::Any => "any".into(),
            Shape::One { kind: Some(k), .. } | Shape::MaybeNone(Some(k)) => k.name().to_string(),
            Shape::One { kind: None, .. } | Shape::MaybeNone(None) => "tape".into(),
            Shape::Tuple(v) => format!("tuple[{}]", v.len()),
        }
    }
}

/// The check of an operation that takes one tape of kind `need` (`None`: any
/// kind). Returns true if the data must be converted.
pub fn takes_one(name: &str, need: Option<DataKind>, have: &Shape) -> std::result::Result<bool, String> {
    match have {
        Shape::Any => Ok(true),
        Shape::One { kind, loose } => match (kind, need) {
            (_, None) => Ok(false),
            (None, Some(_)) => Ok(true),
            (Some(h), Some(n)) if h == &n => Ok(false),
            (Some(h), Some(n)) if *loose && convertible(*h, n) => Ok(true),
            (Some(h), Some(n)) => Err(format!("{} needs {} data, but it gets {} data", name, n.name(), h.name())),
        },
        Shape::MaybeNone(_) => Err(format!(
            "{} needs one tape, but it gets a tape or None (Sixpak gives None when there is no MF=6 data); \
             put Sixpak in a branch that goes into a Merger, which skips None",
            name
        )),
        Shape::Tuple(v) => Err(format!(
            "{} takes one tape, but it gets a tuple of {} tapes (from a & b); join them with Merger(...) first",
            name,
            v.len()
        )),
    }
}

// ---------------------------------------------------------------------------
// Leaf

/// One operation of a recipe.
pub trait Leaf: Send + Sync + fmt::Debug {
    /// The name, for example `Merger`.
    fn name(&self) -> &str;
    /// A short description with the main settings.
    fn describe(&self) -> String;
    /// Check the settings.
    fn validate(&self) -> std::result::Result<(), String> {
        Ok(())
    }
    /// The shape of the output for an input of shape `input`, or why the
    /// operation cannot take it.
    fn shape(&self, input: &Shape) -> std::result::Result<Shape, String>;
    /// The state after the operation. `state` is the state of the input if it is
    /// known. Returns the state of the output (`None`: not known) and the
    /// warnings.
    fn check_state(
        &self,
        _state: Option<State>,
        _input: &Shape,
    ) -> std::result::Result<(Option<State>, Vec<String>), String> {
        Ok((None, Vec::new()))
    }
    /// Run the operation. `input` is borrowed: the operation copies no data that it
    /// does not change.
    fn apply(&self, input: &Value, options: &Options) -> std::result::Result<Value, Failure>;
}

/// A module operation ([`DynOperation`]) as a leaf. Pointwise data and evaluations
/// convert to each other when the data comes from the input of the recipe,
/// a merger or a function.
#[derive(Clone, Debug)]
pub struct OperationLeaf(pub Arc<dyn DynOperation>);

impl Leaf for OperationLeaf {
    fn name(&self) -> &str {
        self.0.name()
    }
    fn describe(&self) -> String {
        self.0.describe()
    }
    fn validate(&self) -> std::result::Result<(), String> {
        self.0.validate()
    }
    fn shape(&self, input: &Shape) -> std::result::Result<Shape, String> {
        takes_one(self.0.name(), self.0.input_kind(), input)?;
        let kind = self.0.output_kind().or(match input {
            Shape::One { kind, .. } => *kind,
            _ => None,
        });
        let loose = self.0.output_kind().is_none() && matches!(input, Shape::One { loose: true, .. });
        Ok(Shape::One { kind, loose })
    }
    fn check_state(
        &self,
        state: Option<State>,
        input: &Shape,
    ) -> std::result::Result<(Option<State>, Vec<String>), String> {
        let converts = takes_one(self.0.name(), self.0.input_kind(), input)?;
        let Some(mut state) = state.filter(|_| !converts) else {
            return Ok((None, Vec::new()));
        };
        let w = self.0.check_state(&mut state)?;
        if let Some(k) = self.0.output_kind() {
            state.kind = k;
        }
        state.done.insert(self.0.name().to_string());
        Ok((Some(state), w))
    }
    fn apply(&self, input: &Value, options: &Options) -> std::result::Result<Value, Failure> {
        let data = convert(input, self.0.input_kind())?;
        let out = self.0.apply_any(&data, options)?;
        if let Some(k) = self.0.output_kind() {
            if out.kind() != k {
                return Err(Failure::Data(format!(
                    "the operation gave {:?} data, not the {:?} data that it says it gives",
                    out.kind(),
                    k
                )));
            }
        }
        Ok(Value::Data(out))
    }
}

/// Gives its input on, as it is: a reference to the same data, not a copy.
/// Use it in a branch to keep the input of a fork: `(Keep() & Sixpak())`.
#[derive(Clone, Copy, Debug, Default)]
pub struct Keep;

impl Leaf for Keep {
    fn name(&self) -> &str {
        "Keep"
    }
    fn describe(&self) -> String {
        "Keep".into()
    }
    fn shape(&self, input: &Shape) -> std::result::Result<Shape, String> {
        Ok(input.clone())
    }
    fn check_state(
        &self,
        state: Option<State>,
        _input: &Shape,
    ) -> std::result::Result<(Option<State>, Vec<String>), String> {
        Ok((state, Vec::new()))
    }
    fn apply(&self, input: &Value, _options: &Options) -> std::result::Result<Value, Failure> {
        Ok(input.clone())
    }
}

/// Merge tapes into one, or choose sections of one tape (PREPRO `MERGER`).
///
/// `Merger` takes a tuple of tapes (from a fork); a `None` item is skipped.
/// `Select` ([`Merger::select`]) takes one tape and keeps the sections of
/// the requests. On pointwise data, `Select` is the module operation
/// [`prustpro::Select`](super::prustpro::Select), with the same checks and
/// output. The output is pointwise data if it has one material, else a tape
/// of many materials. It keeps the history of the first `Pointwise` item
/// (items of other kinds are skipped for this), and its evaluation if the
/// output has the same material.
#[derive(Clone, Debug)]
pub struct Merger {
    /// The settings of MERGER.
    pub opts: MergerOpts,
    /// Takes one tape (`Select`), not a tuple.
    pub select: bool,
}

impl Merger {
    /// A merger with the requests `(mat1, mf1, mt1, mat2, mf2, mt2)` (empty:
    /// all the sections) and the default label and tape number.
    pub fn new(requests: Vec<(i32, i32, i32, i32, i32, i32)>) -> Merger {
        Merger { opts: MergerOpts { requests, ..Default::default() }, select: false }
    }

    /// A merger of one tape: keeps the sections of `requests`.
    pub fn select(requests: Vec<(i32, i32, i32, i32, i32, i32)>) -> Merger {
        Merger { opts: MergerOpts { requests, ..Default::default() }, select: true }
    }

    /// The module operation of a `Select`.
    fn select_operation(&self) -> OperationLeaf {
        OperationLeaf(Arc::new(super::prustpro::Select {
            requests: self.opts.requests.clone(),
            label: self.opts.label.clone(),
            tape_number: self.opts.tape_number,
            by_za: self.opts.by_za,
        }))
    }

    fn item_ok(&self, i: usize, s: &Shape) -> std::result::Result<(), String> {
        match s {
            Shape::Any | Shape::One { kind: None, .. } | Shape::MaybeNone(None) => Ok(()),
            Shape::One { kind: Some(k), .. } | Shape::MaybeNone(Some(k)) => {
                if matches!(k, DataKind::Evaluation | DataKind::Pointwise) {
                    Ok(())
                } else {
                    Err(format!("{} takes ENDF tapes, but item {} is {} data", self.name(), i + 1, k.name()))
                }
            }
            Shape::Tuple(v) => Err(format!(
                "{} takes tapes, but item {} is a tuple of {} tapes; join that tuple with its own Merger first",
                self.name(),
                i + 1,
                v.len()
            )),
        }
    }
}

impl Leaf for Merger {
    fn name(&self) -> &str {
        if self.select {
            "Select"
        } else {
            "Merger"
        }
    }
    fn describe(&self) -> String {
        if self.select {
            return self.select_operation().describe();
        }
        super::prustpro::ranges_text("Merger", self.opts.requests.len())
    }
    fn validate(&self) -> std::result::Result<(), String> {
        if self.select {
            return self.select_operation().validate();
        }
        if self.opts.requests.len() > 100 {
            return Err(format!("Merger allows at most 100 request ranges, got {}", self.opts.requests.len()));
        }
        Ok(())
    }
    fn check_state(
        &self,
        state: Option<State>,
        input: &Shape,
    ) -> std::result::Result<(Option<State>, Vec<String>), String> {
        // The checks of the module operation, on pointwise data.
        match input {
            Shape::One { kind: Some(DataKind::Pointwise), .. } if self.select => {
                self.select_operation().check_state(state, input)
            }
            _ => Ok((None, Vec::new())),
        }
    }
    fn shape(&self, input: &Shape) -> std::result::Result<Shape, String> {
        let out = Shape::One { kind: Some(DataKind::Pointwise), loose: true };
        match (self.select, input) {
            (_, Shape::Any) => Ok(out),
            (true, Shape::Tuple(v)) => Err(format!(
                "Select takes one tape, but it gets a tuple of {} tapes; use Merger(requests) to merge them",
                v.len()
            )),
            (true, Shape::MaybeNone(_)) => Err(
                "Select takes one tape, but it can get None (Sixpak gives None when there is no MF=6 data); \
                 use (Keep() & Sixpak()) | Merger(requests), which skips None"
                    .into(),
            ),
            (true, s) => self.item_ok(0, s).map(|_| out),
            (false, Shape::Tuple(v)) => {
                for (i, s) in v.iter().enumerate() {
                    self.item_ok(i, s)?;
                }
                Ok(out)
            }
            (false, s) => Err(format!(
                "Merger takes a tuple of tapes (from a & b), but it gets {}; use Select(requests) to choose \
                 sections of one tape",
                s
            )),
        }
    }
    fn apply(&self, input: &Value, options: &Options) -> std::result::Result<Value, Failure> {
        if self.select && matches!(input, Value::Data(AnyData::Pointwise(_))) {
            return self.select_operation().apply(input, options);
        }
        let items: Vec<&Value> = match (self.select, input) {
            (false, Value::Tuple(v)) => v.iter().filter(|x| !matches!(x, Value::None)).collect(),
            (true, Value::Tuple(_)) | (false, _) => {
                return Err(Failure::Data(format!("{} cannot take {}", self.name(), input.what())));
            }
            (true, Value::None) => return Err(Failure::Data("Select got no tape (None)".into())),
            (true, v) => vec![v],
        };
        let mut tapes = Vec::with_capacity(items.len());
        for (i, v) in items.iter().enumerate() {
            tapes.push(v.tape().ok_or_else(|| {
                Failure::Data(format!("{}: item {} is {}, not a tape", self.name(), i + 1, v.what()))
            })?);
        }
        if tapes.is_empty() {
            return Err(Failure::Data(format!("{}: all the items are None", self.name())));
        }
        let out = prepro::merger(&tapes, &self.opts)?;
        let rec = Record::new(
            self.describe(),
            String::from_utf8_lossy(&out.listing).into_owned(),
            String::from_utf8_lossy(&out.terminal).into_owned(),
        );
        let first = items.iter().find_map(|v| match v {
            Value::Data(AnyData::Pointwise(p)) => Some(p),
            _ => None,
        });
        // More than one material: a tape value.
        if header::materials(&header::blocks(&out.tape)).len() > 1 {
            return Ok(Value::Tape(out.tape));
        }
        let p = match first {
            Some(f) => Processed::after(&f.p, out.tape, rec, Vec::new(), "pointwise"),
            None => Processed::first(out.tape, rec, Vec::new(), "pointwise"),
        }
        .map_err(|e| Failure::Data(format!("{}: {}", self.name(), e)))?;
        let evaluation = first.and_then(|f| f.evaluation.clone()).filter(|e| e.material().mat == p.material.mat);
        Ok(Value::Data(AnyData::Pointwise(Pointwise { p, evaluation })))
    }
}

/// PREPRO `SIXPAK`, then `LINEAR` of the MF=9 tape that it makes (as
/// `linearize_mf9`). Gives `None` if SIXPAK makes no MF=9 data (no MF=6
/// data): a [`Merger`] skips it.
#[derive(Clone, Debug)]
pub struct Sixpak {
    /// The `(mat_min, mt_min, mat_max, mt_max)` ranges of SIXPAK (empty: all).
    pub ranges: Vec<(i32, i32, i32, i32)>,
    /// The settings of LINEAR for the MF=9 tape. The default tolerance is
    /// `0.01`.
    pub linear: LinearOpts,
}

impl Default for Sixpak {
    fn default() -> Sixpak {
        Sixpak { ranges: Vec::new(), linear: LinearOpts { tolerance: 1.0e-2, ..Default::default() } }
    }
}

impl Leaf for Sixpak {
    fn name(&self) -> &str {
        "Sixpak"
    }
    fn describe(&self) -> String {
        format!("Sixpak(MF9 tolerance {})", self.linear.tolerance)
    }
    fn validate(&self) -> std::result::Result<(), String> {
        let t = self.linear.tolerance;
        if !(t.is_finite() && t > 0.0 && t < 1.0) {
            return Err(format!("the tolerance must be more than 0 and less than 1, not {}", t));
        }
        Ok(())
    }
    fn shape(&self, input: &Shape) -> std::result::Result<Shape, String> {
        takes_one("Sixpak", Some(DataKind::Pointwise), input)?;
        Ok(Shape::MaybeNone(Some(DataKind::Pointwise)))
    }
    fn apply(&self, input: &Value, _options: &Options) -> std::result::Result<Value, Failure> {
        let tape = input.tape().ok_or_else(|| Failure::Data(format!("Sixpak cannot take {}", input.what())))?;
        let out = prepro::sixpak(tape, &SixpakOpts { ranges: self.ranges.clone() })?;
        let Some(mf9) = out.mf9 else {
            return Ok(Value::None);
        };
        let has_mat = mf9.records.iter().skip(1).any(|r| {
            r.get(66..70)
                .and_then(|f| std::str::from_utf8(f).ok()?.trim().parse::<i32>().ok())
                .is_some_and(|m| m > 0)
        });
        if !has_mat {
            return Ok(Value::None);
        }
        drop((out.mf3, out.mf4, out.mf5, out.mf12, out.mf14, out.mf15));
        let lin = prepro::linear(&mf9, &self.linear)?;
        drop(mf9);
        let rec = Record::new(
            self.describe(),
            format!("{}{}", String::from_utf8_lossy(&out.listing), String::from_utf8_lossy(&lin.listing)),
            format!("{}{}", String::from_utf8_lossy(&out.terminal), String::from_utf8_lossy(&lin.terminal)),
        );
        let p = match input {
            Value::Data(AnyData::Pointwise(f)) => Processed::after(&f.p, lin.tape, rec, Vec::new(), "pointwise")?,
            _ => Processed::first(lin.tape, rec, Vec::new(), "pointwise")?,
        };
        Ok(Value::Data(AnyData::Pointwise(Pointwise { p, evaluation: None })))
    }
}

// ---------------------------------------------------------------------------
// Node and Recipe

/// A node of a recipe: one operation, operations in order, or branches.
#[derive(Clone, Debug)]
pub enum Node {
    /// One operation.
    Leaf(Arc<dyn Leaf>),
    /// Nodes that run one after the other.
    Chain(Vec<Node>),
    /// Branches that each get the input; the output is a tuple.
    Fork(Vec<Node>),
}

impl Node {
    /// A leaf node.
    pub fn leaf(l: impl Leaf + 'static) -> Node {
        Node::Leaf(Arc::new(l))
    }

    /// A module operation as a node.
    pub fn operation(s: impl DynOperation + 'static) -> Node {
        Node::Leaf(Arc::new(OperationLeaf(Arc::new(s))))
    }

    /// A chain of nodes.
    pub fn chain(nodes: impl IntoIterator<Item = Node>) -> Node {
        Node::Chain(nodes.into_iter().collect())
    }

    /// A fork of branches.
    pub fn fork(nodes: impl IntoIterator<Item = Node>) -> Node {
        Node::Fork(nodes.into_iter().collect())
    }
}

/// A node with its paths, ready to run.
#[derive(Debug)]
enum Compiled {
    Leaf { leaf: Arc<dyn Leaf>, path: String, position: usize },
    Chain(Vec<Compiled>),
    Fork(Vec<Compiled>),
}

/// A recipe: a node with the path of each operation. It does not change, and it
/// can run many times, also in many threads at once.
#[derive(Debug)]
pub struct Recipe {
    root: Compiled,
    paths: Vec<String>,
}

/// Flatten chains in chains; a chain of one node is that node.
fn flatten(n: Node) -> Node {
    match n {
        Node::Leaf(_) => n,
        Node::Chain(v) => {
            let mut out = Vec::new();
            for c in v {
                match flatten(c) {
                    Node::Chain(inner) => out.extend(inner),
                    c => out.push(c),
                }
            }
            if out.len() == 1 {
                out.pop().unwrap()
            } else {
                Node::Chain(out)
            }
        }
        Node::Fork(v) => Node::Fork(v.into_iter().map(flatten).collect()),
    }
}

fn compile(n: Node, prefix: &str, paths: &mut Vec<String>) -> Compiled {
    match n {
        Node::Leaf(leaf) => {
            let path = format!("{}{}", prefix, leaf.name());
            paths.push(path.clone());
            Compiled::Leaf { leaf, path, position: paths.len() }
        }
        Node::Chain(v) => {
            // A name that is in the chain more than once gets " #k".
            let mut count: HashMap<String, usize> = HashMap::new();
            for c in &v {
                if let Node::Leaf(l) = c {
                    *count.entry(l.name().to_string()).or_default() += 1;
                }
            }
            // More than one fork in the chain: "fork k / " tells them apart.
            let forks = v.iter().filter(|c| matches!(c, Node::Fork(_))).count();
            let mut fork = 0;
            let mut seen: HashMap<String, usize> = HashMap::new();
            let mut out = Vec::new();
            for c in v {
                match c {
                    Node::Leaf(leaf) => {
                        let name = leaf.name().to_string();
                        let k = seen.entry(name.clone()).or_default();
                        *k += 1;
                        let path = if count[&name] > 1 {
                            format!("{}{} #{}", prefix, name, k)
                        } else {
                            format!("{}{}", prefix, name)
                        };
                        paths.push(path.clone());
                        out.push(Compiled::Leaf { leaf, path, position: paths.len() });
                    }
                    c @ Node::Fork(_) if forks > 1 => {
                        fork += 1;
                        out.push(compile(c, &format!("{}fork {} / ", prefix, fork), paths));
                    }
                    c => out.push(compile(c, prefix, paths)),
                }
            }
            Compiled::Chain(out)
        }
        Node::Fork(v) => Compiled::Fork(
            v.into_iter()
                .enumerate()
                .map(|(i, c)| compile(c, &format!("{}branch {} / ", prefix, i + 1), paths))
                .collect(),
        ),
    }
}

/// What the checks found.
#[derive(Debug, Default)]
struct Checked {
    warnings: Vec<(usize, String, String)>,
}

impl Recipe {
    /// A recipe of `node`. Checks the settings of each operation and that each
    /// operation can take what the operation before it gives.
    pub fn new(node: Node) -> Result<Recipe> {
        let r = Recipe::unchecked(node);
        r.validate()?;
        r.shape(&Shape::Any)?;
        Ok(r)
    }

    /// A recipe of `node`, without checks.
    pub fn unchecked(node: Node) -> Recipe {
        let mut paths = Vec::new();
        let root = compile(flatten(node), "", &mut paths);
        Recipe { root, paths }
    }

    /// The path of each operation, in the order of the run with one thread, for
    /// example `branch 2 / Heating #2`.
    pub fn paths(&self) -> &[String] {
        &self.paths
    }

    /// The number of operations.
    pub fn len(&self) -> usize {
        self.paths.len()
    }

    /// True if the recipe has no operation.
    pub fn is_empty(&self) -> bool {
        self.paths.is_empty()
    }

    /// Check the settings of each operation.
    pub fn validate(&self) -> Result<()> {
        fn walk(c: &Compiled) -> Result<()> {
            match c {
                Compiled::Leaf { leaf, path, .. } => leaf
                    .validate()
                    .map_err(|m| FlowError::setting(format!("{} ({})", path, leaf.describe()), m)),
                Compiled::Chain(v) | Compiled::Fork(v) => v.iter().try_for_each(walk),
            }
        }
        walk(&self.root)
    }

    /// The shape of the output for an input of shape `input`, or a
    /// [`FlowError::Pipeline`] that names the operation.
    pub fn shape(&self, input: &Shape) -> Result<Shape> {
        self.check_with(input.clone(), None).map(|(s, _)| s)
    }

    /// Check the recipe for `input` (no module runs): the settings, the
    /// shapes and the state rules. Returns the warnings as (position, path,
    /// text).
    pub fn check(&self, input: &Value) -> Result<Vec<(usize, String, String)>> {
        self.validate()?;
        let state = input.data().map(State::of);
        self.check_with(input.shape(), state).map(|(_, c)| c.warnings)
    }

    fn check_with(&self, input: Shape, state: Option<State>) -> Result<(Shape, Checked)> {
        fn walk(c: &Compiled, s: Shape, st: Option<State>, out: &mut Checked) -> Result<(Shape, Option<State>)> {
            match c {
                Compiled::Leaf { leaf, path, position } => {
                    let err = |message: String| FlowError::pipeline(*position, path.clone(), message);
                    let shape = leaf.shape(&s).map_err(err)?;
                    let (st, w) = leaf.check_state(st, &s).map_err(err)?;
                    out.warnings.extend(w.into_iter().map(|w| (*position, path.clone(), w)));
                    Ok((shape, st))
                }
                Compiled::Chain(v) => {
                    let mut cur = (s, st);
                    for c in v {
                        cur = walk(c, cur.0, cur.1, out)?;
                    }
                    Ok(cur)
                }
                Compiled::Fork(v) => {
                    let mut shapes = Vec::with_capacity(v.len());
                    for c in v {
                        shapes.push(walk(c, s.clone(), st.clone(), out)?.0);
                    }
                    Ok((Shape::Tuple(shapes), None))
                }
            }
        }
        let mut out = Checked::default();
        let (shape, _) = walk(&self.root, input, state, &mut out)?;
        Ok((shape, out))
    }

    /// A readable description: one operation a line, with the branches indented.
    pub fn describe(&self) -> String {
        fn walk(c: &Compiled, indent: usize, out: &mut String) {
            let pad = "    ".repeat(indent);
            match c {
                Compiled::Leaf { leaf, .. } => {
                    out.push_str(&format!("{}{}\n", pad, leaf.describe()));
                }
                Compiled::Chain(v) => {
                    for c in v {
                        walk(c, indent, out);
                    }
                }
                Compiled::Fork(v) => {
                    out.push_str(&format!("{}fork ({} branches, the output is a tuple):\n", pad, v.len()));
                    for (i, c) in v.iter().enumerate() {
                        out.push_str(&format!("{}  branch {}:\n", pad, i + 1));
                        walk(c, indent + 1, out);
                    }
                }
            }
        }
        let mut s = String::new();
        walk(&self.root, 0, &mut s);
        s
    }
}

// ---------------------------------------------------------------------------
// Hooks and runner

/// An event of a recipe run, for the hooks.
#[derive(Clone, Copy, Debug)]
pub struct RecipeEvent<'a> {
    /// The position of the operation in the order of a run with one thread (1 is
    /// the first).
    pub position: usize,
    /// The number of operations.
    pub total: usize,
    /// The path of the operation, for example `branch 2 / Heating #2`.
    pub path: &'a str,
    /// The operation.
    pub operation: &'a dyn Leaf,
    /// What happens.
    pub phase: Phase<'a>,
    /// The input of the operation (for a warning: the input of the recipe).
    pub input: &'a Value,
    /// The output of the operation (only at the end of an operation).
    pub output: Option<&'a Value>,
    /// The time the operation took, in seconds (0 before the end).
    pub seconds: f64,
}

impl<'a> RecipeEvent<'a> {
    /// The listing of this operation. Empty before the end, and for an
    /// operation that gives its input on (such as [`Keep`]).
    pub fn log(&self) -> &'a str {
        self.output.map_or("", |o| o.listing_after(self.input))
    }
}

/// A function that a recipe run calls for each event. With branches in
/// parallel, the hooks are called from more than one thread, but never at
/// the same time. An error stops the run.
pub trait RecipeHook: Send {
    /// Called for each event.
    fn on_event(&mut self, event: &RecipeEvent<'_>) -> std::result::Result<(), Box<dyn Error + Send + Sync>>;
}

impl<F: FnMut(&RecipeEvent<'_>) + Send> RecipeHook for F {
    fn on_event(&mut self, event: &RecipeEvent<'_>) -> std::result::Result<(), Box<dyn Error + Send + Sync>> {
        self(event);
        Ok(())
    }
}

/// Runs recipes with a number of threads and hooks.
pub struct RecipeRunner<'h> {
    options: Options,
    hooks: Mutex<Vec<&'h mut dyn RecipeHook>>,
    cancel: CancelToken,
}

impl Default for RecipeRunner<'_> {
    fn default() -> Self {
        RecipeRunner::new()
    }
}

struct Run<'a, 'h> {
    hooks: &'a Mutex<Vec<&'h mut dyn RecipeHook>>,
    total: usize,
    /// set when a branch fails: it stops the modules of the other branches
    stop: CancelToken,
}

/// The start of the message of a run that was stopped.
pub(crate) const STOPPED: &str = "stopped: ";

/// True for the error of a module that a `CancelToken` stopped, also if a
/// Python function or a hook gives it on.
pub(crate) fn is_stop(f: &Failure) -> bool {
    match f {
        Failure::Njoy(e) => e.exit_code == cancel::STOPPED,
        Failure::Prepro(e) => e.exit_code == cancel::STOPPED,
        Failure::Data(m) => m.starts_with(STOPPED),
        // the text of the error of an inner run
        Failure::Hook(e) => e.to_string().contains(STOPPED),
    }
}

fn failure(position: usize, path: &str, f: Failure) -> FlowError {
    match f {
        Failure::Njoy(e) => FlowError::njoy(position, path.to_string(), e),
        Failure::Prepro(e) => FlowError::prepro(position, path.to_string(), e),
        Failure::Hook(e) => FlowError::hook(position, path.to_string(), e),
        Failure::Data(m) => FlowError::Data(format!("operation {} ({}): {}", position, path, m)),
    }
}

impl Run<'_, '_> {
    fn emit(&self, ev: &RecipeEvent<'_>) -> Result<()> {
        let mut hooks = self.hooks.lock().unwrap_or_else(|e| e.into_inner());
        for h in hooks.iter_mut() {
            h.on_event(ev).map_err(|e| FlowError::hook(ev.position, ev.path.to_string(), e))?;
        }
        Ok(())
    }

    fn exec(&self, c: &Compiled, input: Value, threads: usize) -> Result<Value> {
        match c {
            Compiled::Leaf { leaf, path, position } => {
                let stopped = || {
                    let why = if self.stop.is_cancelled() { "another branch failed" } else { "the run was cancelled" };
                    FlowError::Data(format!("{}{}", STOPPED, why))
                };
                if Watch::here().is_cancelled() {
                    return Err(stopped());
                }
                let ev = |phase, output, seconds| RecipeEvent {
                    position: *position,
                    total: self.total,
                    path,
                    operation: leaf.as_ref(),
                    phase,
                    input: &input,
                    output,
                    seconds,
                };
                self.emit(&ev(Phase::Start, None, 0.0))?;
                let t0 = Instant::now();
                let opts = Options { threads };
                let out = leaf.apply(&input, &opts).map_err(|f| match f {
                    f if is_stop(&f) && Watch::here().is_cancelled() => stopped(),
                    f => failure(*position, path, f),
                })?;
                self.emit(&ev(Phase::End, Some(&out), t0.elapsed().as_secs_f64()))?;
                // The input is freed here (if nothing else holds it).
                drop(input);
                Ok(out)
            }
            Compiled::Chain(v) => {
                let mut cur = input;
                for c in v {
                    cur = self.exec(c, cur, threads)?;
                }
                Ok(cur)
            }
            Compiled::Fork(v) => {
                let n = v.len();
                if threads >= 2 && n >= 2 {
                    let each = (threads / n).max(1);
                    let run = |c, x| {
                        // A panic in a branch is an error of the run, and
                        // it stops the other branches too.
                        let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| self.exec(c, x, each)))
                            .unwrap_or_else(|_| Err(FlowError::Data("a branch panicked".into())));
                        if r.is_err() {
                            self.stop.cancel();
                        }
                        r
                    };
                    // the branches stop with the tokens of this thread
                    let (run, watch) = (&run, &Watch::here());
                    let results: Vec<Result<Value>> = std::thread::scope(|s| {
                        // The last branch runs on this thread (with the
                        // input moved in): one thread less, and so fewer
                        // allocator arenas that keep freed memory.
                        let (last, others) = v.split_last().expect("a fork has branches");
                        let handles: Vec<_> = others
                            .iter()
                            .map(|c| {
                                let x = input.clone();
                                s.spawn(move || watch.scope(|| run(c, x)))
                            })
                            .collect();
                        let last = run(last, input);
                        let mut out: Vec<Result<Value>> = handles
                            .into_iter()
                            .map(|h| h.join().unwrap_or_else(|_| Err(FlowError::Data("a branch panicked".into()))))
                            .collect();
                        out.push(last);
                        out
                    });
                    // The first real error (not "stopped") in branch order.
                    let mut out = Vec::with_capacity(n);
                    let mut stopped = None;
                    for r in results {
                        match r {
                            Ok(v) => out.push(v),
                            Err(FlowError::Data(m)) if m.starts_with(STOPPED) => stopped = Some(m),
                            Err(e) => return Err(e),
                        }
                    }
                    if let Some(m) = stopped {
                        return Err(FlowError::Data(m));
                    }
                    Ok(Value::Tuple(out))
                } else {
                    let mut out = Vec::with_capacity(n);
                    let mut input = Some(input);
                    for (i, c) in v.iter().enumerate() {
                        let x = if i + 1 == n { input.take().unwrap() } else { input.clone().unwrap() };
                        out.push(self.exec(c, x, threads)?);
                    }
                    Ok(Value::Tuple(out))
                }
            }
        }
    }
}

impl<'h> RecipeRunner<'h> {
    /// A runner with as many threads as CPUs and no hooks.
    pub fn new() -> RecipeRunner<'h> {
        RecipeRunner { options: Options::default(), hooks: Mutex::new(Vec::new()), cancel: CancelToken::new() }
    }

    /// The number of threads (1 or more). With 1, the branches run one
    /// after the other. The results do not depend on it.
    pub fn threads(mut self, n: usize) -> RecipeRunner<'h> {
        self.options.threads = n.max(1);
        self
    }

    /// Add a hook.
    pub fn hook(self, h: &'h mut dyn RecipeHook) -> RecipeRunner<'h> {
        self.hooks.lock().unwrap_or_else(|e| e.into_inner()).push(h);
        self
    }

    /// Stop the run when `token` is set, also in the middle of a module. The
    /// run then gives a [`FlowError::Data`] that starts with `stopped: `.
    pub fn cancel(mut self, token: &CancelToken) -> RecipeRunner<'h> {
        self.cancel = token.clone();
        self
    }

    /// Check, then run the recipe on `input`. The hooks first get the
    /// warnings of the checks, then an event before and after each operation.
    pub fn run(&self, recipe: &Recipe, input: Value) -> Result<Value> {
        let warnings = recipe.check(&input)?;
        let run = Run { hooks: &self.hooks, total: recipe.len(), stop: CancelToken::new() };
        for (position, path, w) in &warnings {
            let leaf = find(&recipe.root, *position).expect("a warning has an operation");
            run.emit(&RecipeEvent {
                position: *position,
                total: run.total,
                path,
                operation: leaf,
                phase: Phase::Warning(w),
                input: &input,
                output: None,
                seconds: 0.0,
            })?;
        }
        self.cancel.scope(|| run.stop.scope(|| run.exec(&recipe.root, input, self.options.threads)))
    }
}

fn find(c: &Compiled, pos: usize) -> Option<&dyn Leaf> {
    match c {
        Compiled::Leaf { leaf, position, .. } => (*position == pos).then_some(leaf.as_ref()),
        Compiled::Chain(v) | Compiled::Fork(v) => v.iter().find_map(|c| find(c, pos)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::flow::testing::{Fake, Same};

    fn data() -> Value {
        Value::from(Fake::h2().temperatures(&[296.0]).pointwise())
    }

    fn same(n: &'static str) -> Node {
        Node::operation(Same::named(n))
    }

    #[test]
    fn paths_name_branches_and_repeated_operations() {
        let r = Recipe::unchecked(Node::chain([
            Node::fork([Node::chain([same("A"), same("B")]), Node::chain([same("B"), same("B")])]),
            same("C"),
        ]));
        assert_eq!(r.paths(), ["branch 1 / A", "branch 1 / B", "branch 2 / B #1", "branch 2 / B #2", "C"]);
    }

    #[test]
    fn two_forks_in_a_chain_have_different_paths() {
        let r = Recipe::unchecked(Node::chain([
            Node::fork([same("A"), same("B")]),
            same("C"),
            Node::fork([same("A"), same("B")]),
        ]));
        assert_eq!(
            r.paths(),
            ["fork 1 / branch 1 / A", "fork 1 / branch 2 / B", "C", "fork 2 / branch 1 / A", "fork 2 / branch 2 / B"]
        );
    }

    #[test]
    fn a_fork_gives_a_tuple_and_keep_gives_the_same_data() {
        let r = Recipe::new(Node::fork([Node::leaf(Keep), same("A"), Node::leaf(Keep)])).unwrap();
        let d = data();
        let t = d.tape().unwrap().records.clone();
        for threads in [1, 4] {
            match RecipeRunner::new().threads(threads).run(&r, d.clone()).unwrap() {
                Value::Tuple(v) => {
                    assert_eq!(v.len(), 3);
                    assert!(Arc::ptr_eq(&v[0].tape().unwrap().records, &t));
                    assert!(Arc::ptr_eq(&v[2].tape().unwrap().records, &t));
                }
                v => panic!("{:?}", v),
            }
        }
    }

    #[test]
    fn a_tuple_into_an_operation_of_one_tape_is_an_error_before_the_run() {
        let e = Recipe::new(Node::chain([Node::fork([same("A"), same("B")]), same("C")])).unwrap_err();
        match e {
            FlowError::Pipeline { position: 3, operation, message, .. } => {
                assert_eq!(operation, "C");
                assert!(message.contains("tuple of 2 tapes"), "{}", message);
            }
            e => panic!("{}", e),
        }
    }

    #[test]
    fn one_tape_into_merger_is_an_error_before_the_run() {
        let e = Recipe::new(Node::chain([same("A"), Node::leaf(Merger::new(Vec::new()))])).unwrap_err();
        assert!(e.to_string().contains("Select(requests)"), "{}", e);
    }

    #[test]
    fn sixpak_into_an_operation_of_one_tape_is_an_error_before_the_run() {
        let e = Recipe::new(Node::chain([Node::leaf(Sixpak::default()), same("A")])).unwrap_err();
        assert!(e.to_string().contains("Merger"), "{}", e);
    }

    #[test]
    fn hooks_get_the_path_of_the_operations_in_branches() {
        let r = Recipe::new(Node::fork([same("A"), Node::chain([same("B"), same("B")])])).unwrap();
        let seen = Mutex::new(Vec::new());
        let mut h = |e: &RecipeEvent<'_>| {
            if e.phase == Phase::End {
                seen.lock().unwrap().push(e.path.to_string());
            }
        };
        RecipeRunner::new().threads(1).hook(&mut h).run(&r, data()).unwrap();
        assert_eq!(*seen.lock().unwrap(), ["branch 1 / A", "branch 2 / B #1", "branch 2 / B #2"]);
    }

    #[test]
    fn describe_indents_the_branches() {
        let r = Recipe::new(Node::chain([Node::fork([same("A"), same("B")]), Node::leaf(Merger::new(Vec::new()))]))
            .unwrap();
        let d = r.describe();
        assert!(d.contains("fork (2 branches"), "{}", d);
        assert!(d.contains("  branch 2:\n    B"), "{}", d);
        assert!(d.ends_with("Merger(all)\n"), "{}", d);
    }
}

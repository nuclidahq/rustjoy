//! Operations, pipelines, the checks before a run, and hooks.
//!
//! A *process* is one operation: one NJOY module with its settings (see
//! [`super::operations`]). `a | b` joins two operations into a [`Chain`]; it compiles
//! only when the output of `a` is the input of `b`. A chain is an operation, so
//! `a | b | c` works and can be run many times.
//!
//! Before any module runs, a run checks the whole pipeline:
//!
//! 1. the settings of each operation ([`FlowError::Setting`]);
//! 2. that each operation fits the data that it gets: the kind of data, the
//!    material, the temperatures and the operations that came before
//!    ([`FlowError::Pipeline`]).
//!
//! Then each operation runs in order. [`Hook`]s get an event before and after
//! each operation, and the warnings of the checks.

use std::collections::BTreeSet;
use std::error::Error;
use std::fmt;
use std::ops::BitOr;
use std::sync::Arc;
use std::time::Instant;

use crate::cancel::CancelToken;
use crate::deck::{NjoyError, Options};

use super::data::{AnyData, Data};
use super::error::{FlowError, Result};
use super::format::DataKind;
use super::header::MaterialKind;

// ---------------------------------------------------------------------------
// State

/// What the checks know about the data at one point of a pipeline. Each
/// operation's check changes it as the operation would change the data.
#[derive(Clone, Debug, PartialEq)]
pub struct State {
    /// The kind of data.
    pub kind: DataKind,
    /// The sublibrary of the material.
    pub material: MaterialKind,
    /// The MAT number of the material (0 for a product).
    pub mat: i32,
    /// The temperatures on the data, in K.
    pub temperatures: Vec<f64>,
    /// The sections (MF, MT) on the data (all the temperatures).
    pub sections: BTreeSet<(i32, i32)>,
    /// The operations that were done (from the history and from the sections on
    /// the data).
    pub done: BTreeSet<String>,
    /// The evaluation is known (pointwise data).
    pub has_evaluation: bool,
    /// The pointwise data is known (multigroup data).
    pub has_pointwise: bool,
}

impl State {
    /// The state of `data`.
    pub fn of(data: &AnyData) -> State {
        let (material, temperatures, sections) = match data {
            AnyData::Evaluation(e) => (e.kind(), vec![0.0], e.sections().iter().copied().collect::<BTreeSet<_>>()),
            AnyData::Pointwise(p) => {
                (p.kind(), p.temperatures(), p.blocks().iter().flat_map(|b| b.sections.iter().copied()).collect())
            }
            AnyData::Groupwise(g) => {
                (g.kind(), g.temperatures(), g.blocks().iter().flat_map(|b| b.sections.iter().copied()).collect())
            }
            AnyData::Product(_) => (MaterialKind::Other(0), Vec::new(), BTreeSet::new()),
        };
        let mut done: BTreeSet<String> =
            data.history().iter().map(|r| operation_name(&r.operation).to_string()).collect();
        // MF2/MT152 is no evidence: RECONR writes it too.
        let evidence = [((3, 301), "Heating"), ((2, 153), "ProbabilityTables")];
        if data.kind() == DataKind::Pointwise {
            for (s, n) in evidence {
                if sections.contains(&s) {
                    done.insert(n.to_string());
                }
            }
            if sections.iter().any(|&(mf, mt)| mf == 3 && (221..=250).contains(&mt)) {
                done.insert("Thermal".to_string());
            }
        }
        let mat = match data {
            AnyData::Evaluation(e) => e.material().mat,
            AnyData::Pointwise(p) => p.material().mat,
            AnyData::Groupwise(g) => g.material().mat,
            AnyData::Product(_) => 0,
        };
        State {
            kind: data.kind(),
            material,
            mat,
            temperatures,
            sections,
            done,
            has_evaluation: matches!(data, AnyData::Pointwise(p) if p.evaluation().is_some()),
            has_pointwise: matches!(data, AnyData::Groupwise(g) if g.pointwise().is_some()),
        }
    }

    /// True if the operation `name` was done.
    pub fn was_done(&self, name: &str) -> bool {
        self.done.contains(name)
    }
}

/// The operation name of an operation description (`Broaden(...)` gives `Broaden`).
fn operation_name(description: &str) -> &str {
    description.split('(').next().unwrap_or(description).trim()
}

// ---------------------------------------------------------------------------
// Process and DynOperation

/// Why an operation failed while it ran.
#[derive(Debug)]
pub enum Failure {
    /// The NJOY module stopped with an error.
    Njoy(NjoyError),
    /// The PREPRO module stopped with an error.
    Prepro(crate::prustpro::PreproError),
    /// The function of a `Tap` operation (or an operation written in another language)
    /// returned an error.
    Hook(Box<dyn Error + Send + Sync>),
    /// The result was not what the operation needs.
    Data(String),
}

impl From<NjoyError> for Failure {
    fn from(e: NjoyError) -> Failure {
        Failure::Njoy(e)
    }
}

impl From<crate::prustpro::PreproError> for Failure {
    fn from(e: crate::prustpro::PreproError) -> Failure {
        Failure::Prepro(e)
    }
}

impl From<FlowError> for Failure {
    fn from(e: FlowError) -> Failure {
        match e {
            // (as it is, so that the runner knows that the run was stopped)
            FlowError::Data(m) if m.starts_with(super::recipe::STOPPED) => Failure::Data(m),
            e => Failure::Data(e.to_string()),
        }
    }
}

/// One operation of a pipeline, with its input and output types.
pub trait Process: Send + Sync + fmt::Debug {
    /// The data that the operation takes.
    type Input: Data;
    /// The data that the operation gives.
    type Output: Data;
    /// The name of the operation (for example `Broaden`).
    fn name(&self) -> &'static str;
    /// The operation and its main settings, on one line (for example
    /// `Broaden(293.6 K)`).
    fn describe(&self) -> String {
        self.name().to_string()
    }
    /// Check the settings. A message tells what is wrong.
    fn validate(&self) -> std::result::Result<(), String> {
        Ok(())
    }
    /// Check that the operation fits the data in `state`, and change `state` as
    /// the operation would change the data. Returns warnings, or a message that
    /// tells what is wrong.
    fn check_state(&self, state: &mut State) -> std::result::Result<Vec<String>, String>;
    /// Run the operation.
    fn apply(&self, input: &Self::Input, options: &Options) -> std::result::Result<Self::Output, Failure>;
}

/// An operation without types, as a pipeline built at run time holds it (for
/// example from Python). Each [`Process`] is a `DynOperation`.
pub trait DynOperation: Send + Sync + fmt::Debug {
    /// The name of the operation.
    fn name(&self) -> &str;
    /// The operation and its main settings, on one line.
    fn describe(&self) -> String;
    /// The kind of data that the operation takes (`None`: any).
    fn input_kind(&self) -> Option<DataKind>;
    /// The kind of data that the operation gives (`None`: the input kind).
    fn output_kind(&self) -> Option<DataKind>;
    /// Check the settings.
    fn validate(&self) -> std::result::Result<(), String>;
    /// Check that the operation fits the data (see [`Process::check_state`]).
    fn check_state(&self, state: &mut State) -> std::result::Result<Vec<String>, String>;
    /// Run the operation.
    fn apply_any(&self, input: &AnyData, options: &Options) -> std::result::Result<AnyData, Failure>;
}

impl<P: Process> DynOperation for P {
    fn name(&self) -> &str {
        Process::name(self)
    }
    fn describe(&self) -> String {
        Process::describe(self)
    }
    fn input_kind(&self) -> Option<DataKind> {
        Some(P::Input::KIND)
    }
    fn output_kind(&self) -> Option<DataKind> {
        Some(P::Output::KIND)
    }
    fn validate(&self) -> std::result::Result<(), String> {
        Process::validate(self)
    }
    fn check_state(&self, state: &mut State) -> std::result::Result<Vec<String>, String> {
        Process::check_state(self, state)
    }
    fn apply_any(&self, input: &AnyData, options: &Options) -> std::result::Result<AnyData, Failure> {
        let x = P::Input::from_any(input.clone())
            .ok_or_else(|| Failure::Data(format!("{} needs {} data", Process::name(self), P::Input::KIND.name())))?;
        Ok(self.apply(&x, options)?.into_any())
    }
}

// ---------------------------------------------------------------------------
// Operation, Chain and |

/// An operation or a pipeline of operations, with types: `Input` in, `Output` out.
#[allow(clippy::len_without_is_empty)] // a pipeline has one operation or more
pub trait Operation: Send + Sync {
    /// The data that the pipeline takes.
    type Input: Data;
    /// The data that the pipeline gives.
    type Output: Data;
    /// Add the operations to `out`, in order. Implement this method (or
    /// `steps`, its old name): each one calls the other.
    fn operations<'a>(&'a self, out: &mut Vec<&'a dyn DynOperation>) {
        #[allow(deprecated)]
        self.steps(out)
    }

    /// Deprecated: the old name of [`Operation::operations`].
    #[deprecated(note = "use operations")]
    fn steps<'a>(&'a self, out: &mut Vec<&'a dyn DynOperation>) {
        self.operations(out)
    }

    /// Run the operations on `input`.
    fn run(&self, input: &Self::Input) -> Result<Self::Output>
    where
        Self: Sized,
    {
        Runner::new().run(self, input)
    }

    /// Check the operations on `input` without a run: the settings, the kinds of
    /// data and the order rules. Returns the warnings (position, text).
    fn check(&self, input: &Self::Input) -> Result<Vec<(usize, String)>>
    where
        Self: Sized,
    {
        let mut v = Vec::new();
        self.operations(&mut v);
        Runner::check(&v, &input.clone().into_any())
    }

    /// The number of operations.
    fn len(&self) -> usize {
        let mut v = Vec::new();
        self.operations(&mut v);
        v.len()
    }
}

impl<P: Process> Operation for P {
    type Input = P::Input;
    type Output = P::Output;
    fn operations<'a>(&'a self, out: &mut Vec<&'a dyn DynOperation>) {
        out.push(self);
    }
}

/// Two operations, one after the other: `a | b`.
#[derive(Clone, Debug)]
pub struct Chain<A, B>(pub A, pub B);

impl<A: Operation, B: Operation<Input = A::Output>> Operation for Chain<A, B> {
    type Input = A::Input;
    type Output = B::Output;
    fn operations<'a>(&'a self, out: &mut Vec<&'a dyn DynOperation>) {
        self.0.operations(out);
        self.1.operations(out);
    }
}

impl<A: Operation, B: Operation<Input = A::Output>, C: Operation<Input = B::Output>> BitOr<C> for Chain<A, B> {
    type Output = Chain<Chain<A, B>, C>;
    fn bitor(self, c: C) -> Self::Output {
        Chain(self, c)
    }
}

/// `impl BitOr` for an operation type: `operation | next` gives a [`Chain`]. Also the
/// methods `name`, `describe` and `validate` on the type itself, so that a
/// call needs no trait name (both [`Process`] and [`DynOperation`] have them).
macro_rules! pipe {
    ($($t:ty),* $(,)?) => {$(
        impl $t {
            /// The name of the operation.
            pub fn name(&self) -> &'static str {
                <$t as $crate::flow::Process>::name(self)
            }
            /// The operation and its main settings, on one line.
            pub fn describe(&self) -> String {
                <$t as $crate::flow::Process>::describe(self)
            }
            /// Check the settings. A message tells what is wrong.
            pub fn validate(&self) -> ::std::result::Result<(), String> {
                <$t as $crate::flow::Process>::validate(self)
            }
        }
        impl<B: $crate::flow::Operation<Input = <$t as $crate::flow::Process>::Output>> ::std::ops::BitOr<B> for $t {
            type Output = $crate::flow::Chain<$t, B>;
            fn bitor(self, b: B) -> Self::Output {
                $crate::flow::Chain(self, b)
            }
        }
    )*};
}
pub(crate) use pipe;

// ---------------------------------------------------------------------------
// Tap

/// An operation that calls a function with the data and gives the same data on,
/// without a change (and without a copy). For example, to print or keep
/// the data in the middle of a pipeline.
pub struct Tap<T, F> {
    name: String,
    f: F,
    _t: std::marker::PhantomData<fn(&T)>,
}

impl<T: Data, F: Fn(&T) -> std::result::Result<(), Box<dyn Error + Send + Sync>> + Send + Sync> Tap<T, F> {
    /// A tap that calls `f`. An error of `f` stops the run.
    pub fn new(f: F) -> Tap<T, F> {
        Tap { name: "Tap".to_string(), f, _t: std::marker::PhantomData }
    }

    /// The same tap with a name for the events and the errors.
    pub fn named(mut self, name: &str) -> Tap<T, F> {
        self.name = format!("Tap({})", name);
        self
    }
}

impl<T, F> fmt::Debug for Tap<T, F> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.name)
    }
}

impl<T: Data, F: Fn(&T) -> std::result::Result<(), Box<dyn Error + Send + Sync>> + Send + Sync> Process for Tap<T, F> {
    type Input = T;
    type Output = T;
    fn name(&self) -> &'static str {
        "Tap"
    }
    fn describe(&self) -> String {
        self.name.clone()
    }
    fn check_state(&self, _state: &mut State) -> std::result::Result<Vec<String>, String> {
        Ok(Vec::new())
    }
    fn apply(&self, input: &T, _options: &Options) -> std::result::Result<T, Failure> {
        (self.f)(input).map_err(Failure::Hook)?;
        Ok(input.clone())
    }
}

impl<T, F, B> BitOr<B> for Tap<T, F>
where
    T: Data,
    F: Fn(&T) -> std::result::Result<(), Box<dyn Error + Send + Sync>> + Send + Sync,
    B: Operation<Input = T>,
{
    type Output = Chain<Tap<T, F>, B>;
    fn bitor(self, b: B) -> Self::Output {
        Chain(self, b)
    }
}

// ---------------------------------------------------------------------------
// Pipeline (built at run time)

/// A pipeline built at run time: operations in a list. The kinds of data are
/// checked when an operation is added. Use it when the operations are not known when
/// the program is compiled (the Python package uses it).
#[derive(Clone, Debug, Default)]
pub struct Pipeline {
    operations: Vec<Arc<dyn DynOperation>>,
}

impl Pipeline {
    /// An empty pipeline.
    pub fn new() -> Pipeline {
        Pipeline::default()
    }

    /// The kind of data that the pipeline gives (`None`: the input kind, or
    /// the pipeline is empty).
    pub fn output_kind(&self) -> Option<DataKind> {
        let mut k = None;
        for s in &self.operations {
            if let Some(o) = s.output_kind() {
                k = Some(o);
            }
        }
        k
    }

    /// The kind of data that the pipeline takes (`None`: any).
    pub fn input_kind(&self) -> Option<DataKind> {
        for s in &self.operations {
            if let Some(i) = s.input_kind() {
                return Some(i);
            }
            if s.output_kind().is_some() {
                return None;
            }
        }
        None
    }

    /// Add an operation at the end. An error if the operation cannot take the data
    /// that the pipeline gives.
    pub fn then(mut self, operation: Arc<dyn DynOperation>) -> Result<Pipeline> {
        if let (Some(have), Some(need)) = (self.output_kind(), operation.input_kind()) {
            if have != need {
                return Err(FlowError::pipeline(
                    self.operations.len() + 1,
                    operation.describe(),
                    format!(
                        "{} needs {} data, but the operation before it gives {} data",
                        operation.name(),
                        need.name(),
                        have.name()
                    ),
                ));
            }
        }
        self.operations.push(operation);
        Ok(self)
    }

    /// Add all the operations of `other` at the end.
    pub fn extend(self, other: &Pipeline) -> Result<Pipeline> {
        let mut p = self;
        for s in &other.operations {
            p = p.then(s.clone())?;
        }
        Ok(p)
    }

    /// The operations.
    pub fn operations(&self) -> &[Arc<dyn DynOperation>] {
        &self.operations
    }

    /// Deprecated: the old name of [`Pipeline::operations`].
    #[deprecated(note = "use operations")]
    pub fn steps(&self) -> &[Arc<dyn DynOperation>] {
        self.operations()
    }

    /// The number of operations.
    pub fn len(&self) -> usize {
        self.operations.len()
    }

    /// True if there is no operation.
    pub fn is_empty(&self) -> bool {
        self.operations.is_empty()
    }

    /// Run the pipeline on `input`.
    pub fn run(&self, input: &AnyData) -> Result<AnyData> {
        Runner::new().run_pipeline(self, input)
    }
}

// ---------------------------------------------------------------------------
// Hooks

/// What happens in a run.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Phase<'a> {
    /// An operation starts.
    Start,
    /// An operation ended; the event has its output.
    End,
    /// A check found something that is not an error. Sent before the first
    /// operation starts.
    Warning(&'a str),
}

/// An event of a run, for the hooks.
#[derive(Clone, Copy, Debug)]
pub struct OperationEvent<'a> {
    /// The position of the operation (1 is the first).
    pub position: usize,
    /// The number of operations.
    pub total: usize,
    /// The operation.
    pub operation: &'a dyn DynOperation,
    /// Deprecated: the old name of `operation` (the same operation).
    #[deprecated(note = "use operation")]
    pub step: &'a dyn DynOperation,
    /// What happens.
    pub phase: Phase<'a>,
    /// The input of the operation (for a warning: the input of the pipeline).
    pub input: &'a AnyData,
    /// The output of the operation (only at the end of an operation).
    pub output: Option<&'a AnyData>,
    /// The time the operation took, in seconds (0 before the end).
    pub seconds: f64,
}

impl<'a> OperationEvent<'a> {
    /// The listing of this operation. Empty before the end, and for an
    /// operation that gives its input on (such as [`super::Tap`]).
    pub fn log(&self) -> &'a str {
        self.output.map_or("", |o| o.listing_after(self.input))
    }
}

/// A function that a run calls for each event. A closure
/// `|e: &OperationEvent| ...` is a hook. An error stops the run.
pub trait Hook {
    /// Called for each event.
    fn on_event(&mut self, event: &OperationEvent<'_>) -> std::result::Result<(), Box<dyn Error + Send + Sync>>;
}

impl<F: FnMut(&OperationEvent<'_>)> Hook for F {
    fn on_event(&mut self, event: &OperationEvent<'_>) -> std::result::Result<(), Box<dyn Error + Send + Sync>> {
        self(event);
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// Runner

/// Runs operations with options and hooks:
///
/// ```no_run
/// # use rustjoy::flow::*;
/// # fn f(sn119: &Evaluation) -> Result<()> {
/// let pipeline = Reconstruct::default() | Broaden::new([293.6]);
/// let mut progress = hooks::Progress::stdout();
/// let pendf = Runner::new().threads(2).hook(&mut progress).run(&pipeline, sn119)?;
/// # Ok(()) }
/// ```
pub struct Runner<'h> {
    options: Options,
    hooks: Vec<&'h mut dyn Hook>,
    keep: bool,
    kept: Vec<AnyData>,
    cancel: CancelToken,
}

impl Default for Runner<'_> {
    fn default() -> Self {
        Runner::new()
    }
}

impl<'h> Runner<'h> {
    /// A runner with the default options (as many threads as CPUs), no
    /// hooks, and that keeps no result in between.
    pub fn new() -> Runner<'h> {
        Runner {
            options: Options::default(),
            hooks: Vec::new(),
            keep: false,
            kept: Vec::new(),
            cancel: CancelToken::new(),
        }
    }

    /// The number of threads of each module (1 or more; the results do not
    /// depend on it).
    pub fn threads(mut self, n: usize) -> Runner<'h> {
        self.options.threads = n.max(1);
        self
    }

    /// Add a hook.
    pub fn hook(mut self, h: &'h mut dyn Hook) -> Runner<'h> {
        self.hooks.push(h);
        self
    }

    /// Stop the run when `token` is set, also in the middle of a module. The
    /// run then gives a [`FlowError::Data`] that starts with `stopped: `.
    pub fn cancel(mut self, token: &CancelToken) -> Runner<'h> {
        self.cancel = token.clone();
        self
    }

    /// Keep the result of each operation (see [`Runner::kept`]).
    pub fn keep(mut self, keep: bool) -> Runner<'h> {
        self.keep = keep;
        self
    }

    /// The results of the operations of the last run, in order, when
    /// [`Runner::keep`] is set.
    pub fn kept(&self) -> &[AnyData] {
        &self.kept
    }

    /// Take the results of the operations of the last run.
    pub fn take_kept(&mut self) -> Vec<AnyData> {
        std::mem::take(&mut self.kept)
    }

    /// Run an operation or a typed pipeline.
    pub fn run<S: Operation>(&mut self, operation: &S, input: &S::Input) -> Result<S::Output> {
        let mut ops = Vec::new();
        operation.operations(&mut ops);
        let out = self.run_operations(&ops, input.clone().into_any())?;
        let kind = out.kind();
        S::Output::from_any(out).ok_or_else(|| {
            FlowError::Data(format!("the operations gave {:?} data, not the output type of the pipeline", kind))
        })
    }

    /// Run a pipeline built at run time.
    pub fn run_pipeline(&mut self, p: &Pipeline, input: &AnyData) -> Result<AnyData> {
        let ops: Vec<&dyn DynOperation> = p.operations.iter().map(|s| s.as_ref()).collect();
        self.run_operations(&ops, input.clone())
    }

    /// Check the operations on `input` without a run: the settings, the kinds of
    /// data and the state rules. Returns the warnings (position, text).
    pub fn check(ops: &[&dyn DynOperation], input: &AnyData) -> Result<Vec<(usize, String)>> {
        for s in ops {
            s.validate().map_err(|m| FlowError::setting(s.describe(), m))?;
        }
        let mut state = State::of(input);
        let mut warnings = Vec::new();
        for (i, s) in ops.iter().enumerate() {
            let err = |message: String| FlowError::pipeline(i + 1, s.describe(), message);
            if let Some(need) = s.input_kind() {
                if need != state.kind {
                    let from =
                        if i == 0 { "the input is".to_string() } else { "the operation before it gives".to_string() };
                    return Err(err(format!(
                        "{} needs {} data, but {} {} data",
                        s.name(),
                        need.name(),
                        from,
                        state.kind.name()
                    )));
                }
            }
            for w in s.check_state(&mut state).map_err(err)? {
                warnings.push((i + 1, w));
            }
            if let Some(k) = s.output_kind() {
                state.kind = k;
            }
            state.done.insert(s.name().to_string());
        }
        Ok(warnings)
    }

    /// Run operations without types on `input`.
    #[allow(deprecated)] // fills the old `step` field of the events
    pub fn run_operations(&mut self, ops: &[&dyn DynOperation], input: AnyData) -> Result<AnyData> {
        self.kept.clear();
        let total = ops.len();
        let warnings = Runner::check(ops, &input)?;
        for (pos, w) in &warnings {
            let ev = OperationEvent {
                position: *pos,
                total,
                operation: ops[pos - 1],
                step: ops[pos - 1],
                phase: Phase::Warning(w),
                input: &input,
                output: None,
                seconds: 0.0,
            };
            self.emit(&ev)?;
        }
        let mut cur = input;
        for (i, s) in ops.iter().enumerate() {
            let position = i + 1;
            let start = OperationEvent {
                position,
                total,
                operation: *s,
                step: *s,
                phase: Phase::Start,
                input: &cur,
                output: None,
                seconds: 0.0,
            };
            self.emit(&start)?;
            let t0 = Instant::now();
            let (cancel, options) = (&self.cancel, &self.options);
            let stopped = || FlowError::Data(crate::cancel::MESSAGE.into());
            if cancel.is_cancelled() {
                return Err(stopped());
            }
            let out = cancel.scope(|| s.apply_any(&cur, options)).map_err(|f| match f {
                f if cancel.is_cancelled() && super::recipe::is_stop(&f) => stopped(),
                Failure::Njoy(e) => FlowError::njoy(position, s.describe(), e),
                Failure::Prepro(e) => FlowError::prepro(position, s.describe(), e),
                Failure::Hook(e) => FlowError::hook(position, s.describe(), e),
                Failure::Data(m) => FlowError::Data(format!("operation {} ({}): {}", position, s.describe(), m)),
            })?;
            // An operation (for example one written outside this crate) must give
            // the kind of data that it says it gives.
            if let Some(k) = s.output_kind() {
                if out.kind() != k {
                    return Err(FlowError::Data(format!(
                        "operation {} ({}): the operation gave {:?} data, not the {:?} data that it says it gives",
                        position,
                        s.describe(),
                        out.kind(),
                        k
                    )));
                }
            }
            let end = OperationEvent {
                position,
                total,
                operation: *s,
                step: *s,
                phase: Phase::End,
                input: &cur,
                output: Some(&out),
                seconds: t0.elapsed().as_secs_f64(),
            };
            self.emit(&end)?;
            if self.keep {
                self.kept.push(out.clone());
            }
            cur = out;
        }
        Ok(cur)
    }

    /// Deprecated: the old name of [`Runner::run_operations`].
    #[deprecated(note = "use run_operations")]
    pub fn run_steps(&mut self, ops: &[&dyn DynOperation], input: AnyData) -> Result<AnyData> {
        self.run_operations(ops, input)
    }

    fn emit(&mut self, ev: &OperationEvent<'_>) -> Result<()> {
        for h in self.hooks.iter_mut() {
            h.on_event(ev).map_err(|e| FlowError::hook(ev.position, ev.operation.describe(), e))?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::flow::data::Pointwise;
    use crate::flow::testing::{any, Fake, Same};

    fn data() -> Pointwise {
        Fake::h2().temperatures(&[296.0]).pointwise()
    }

    fn a() -> Same {
        Same::named("A")
    }

    fn b() -> Same {
        Same::named("B")
    }

    /// The names of the operations of a typed pipeline.
    fn names<S: Operation>(s: &S) -> Vec<String> {
        let mut v = Vec::new();
        s.operations(&mut v);
        v.iter().map(|s| s.name().to_string()).collect()
    }

    // --- | and Chain

    #[test]
    fn pipe_joins_two_operations_in_order() {
        assert_eq!(names(&(a() | b())), vec!["A", "B"]);
    }

    #[test]
    fn pipe_joins_a_chain_and_an_operation() {
        let p = a() | b() | Same::named("C");
        assert_eq!(names(&p), vec!["A", "B", "C"]);
        assert_eq!(p.len(), 3);
    }

    #[test]
    fn pipe_joins_an_operation_and_a_chain() {
        assert_eq!(names(&(a() | (b() | Same::named("C")))), vec!["A", "B", "C"]);
    }

    #[test]
    fn an_operation_alone_is_a_pipeline_of_one() {
        assert_eq!(a().len(), 1);
    }

    #[test]
    fn a_chain_runs_many_times() {
        let p = a() | b();
        let d = data();
        for _ in 0..3 {
            assert_eq!(p.run(&d).unwrap().temperatures(), vec![296.0]);
        }
    }

    #[test]
    fn operation_name_is_the_text_before_the_bracket() {
        assert_eq!(operation_name("Broaden(293.6 K)"), "Broaden");
        assert_eq!(operation_name("Heating"), "Heating");
    }

    // --- Pipeline built at run time

    #[test]
    fn an_empty_pipeline_has_no_kinds() {
        let p = Pipeline::new();
        assert!(p.is_empty());
        assert_eq!((p.input_kind(), p.output_kind()), (None, None));
    }

    #[test]
    fn then_adds_operations_in_order() {
        let p = Pipeline::new().then(Arc::new(a())).unwrap().then(Arc::new(b())).unwrap();
        assert_eq!(p.len(), 2);
        assert_eq!(p.operations().iter().map(|s| s.name()).collect::<Vec<_>>(), vec!["A", "B"]);
        assert_eq!(p.input_kind(), Some(DataKind::Pointwise));
        assert_eq!(p.output_kind(), Some(DataKind::Pointwise));
    }

    #[test]
    fn then_refuses_an_operation_of_another_kind() {
        let p = Pipeline::new().then(Arc::new(a())).unwrap();
        let e = p.then(Arc::new(crate::flow::Reconstruct::default())).unwrap_err();
        match e {
            FlowError::Pipeline { position, message, .. } => {
                assert_eq!(position, 2);
                assert!(message.contains("Reconstruct needs Evaluation data"), "{}", message);
            }
            e => panic!("{}", e),
        }
    }

    #[test]
    fn extend_adds_the_operations_of_another_pipeline() {
        let p = Pipeline::new().then(Arc::new(a())).unwrap();
        let q = Pipeline::new().then(Arc::new(b())).unwrap();
        assert_eq!(p.extend(&q).unwrap().len(), 2);
    }

    #[test]
    fn a_pipeline_is_a_value_then_gives_a_new_one() {
        let p = Pipeline::new().then(Arc::new(a())).unwrap();
        let q = p.clone().then(Arc::new(b())).unwrap();
        assert_eq!((p.len(), q.len()), (1, 2));
    }

    // --- Checks

    #[test]
    fn check_returns_the_warnings_with_positions() {
        let w = (a() | Same { warning: Some("look"), ..b() }).check(&data()).unwrap();
        assert_eq!(w, vec![(2, "look".to_string())]);
    }

    #[test]
    fn check_finds_bad_settings_before_order_rules() {
        let p = Same { refuse: Some("A"), ..b() } | Same { invalid: Some("bad value"), ..Same::named("C") };
        let e = (a() | p).check(&data()).unwrap_err();
        assert!(matches!(&e, FlowError::Setting { message, .. } if message == "bad value"), "{}", e);
    }

    #[test]
    fn check_sees_the_operations_before() {
        let e = (a() | Same { refuse: Some("A"), ..b() }).check(&data()).unwrap_err();
        assert!(matches!(&e, FlowError::Pipeline { position: 2, message, .. } if message == "B after A"), "{}", e);
    }

    #[test]
    fn check_refuses_input_of_another_kind() {
        let p = Pipeline::new().then(Arc::new(a())).unwrap();
        let e = p.run(&AnyData::Evaluation(Fake::h2().evaluation())).unwrap_err();
        assert!(e.to_string().contains("A needs Pointwise data, but the input is Evaluation data"), "{}", e);
    }

    // --- Runner and hooks

    #[derive(Debug, PartialEq)]
    enum Ev {
        Start(usize, String),
        End(usize, String),
        Warning(usize, String),
    }

    fn events(p: &Chain<Same, Same>) -> (Result<Pointwise>, Vec<Ev>) {
        let mut seen = Vec::new();
        let mut hook = |e: &OperationEvent<'_>| {
            let name = e.operation.name().to_string();
            seen.push(match e.phase {
                Phase::Start => Ev::Start(e.position, name),
                Phase::End => Ev::End(e.position, name),
                Phase::Warning(w) => Ev::Warning(e.position, w.to_string()),
            });
        };
        let r = Runner::new().hook(&mut hook).run(p, &data());
        (r, seen)
    }

    #[test]
    fn hooks_get_the_warnings_then_start_and_end_of_each_operation() {
        let (r, seen) = events(&(a() | Same { warning: Some("look"), ..b() }));
        r.unwrap();
        assert_eq!(
            seen,
            vec![
                Ev::Warning(2, "look".into()),
                Ev::Start(1, "A".into()),
                Ev::End(1, "A".into()),
                Ev::Start(2, "B".into()),
                Ev::End(2, "B".into()),
            ]
        );
    }

    #[test]
    fn a_failed_operation_stops_the_run_with_its_position() {
        let (r, seen) = events(&(Same { fail: Some("broken"), ..a() } | b()));
        let e = r.unwrap_err();
        assert!(matches!(&e, FlowError::Data(m) if m == "operation 1 (A): broken"), "{}", e);
        assert_eq!(seen, vec![Ev::Start(1, "A".into())]);
    }

    #[test]
    fn a_hook_error_stops_the_run() {
        struct Stop;
        impl Hook for Stop {
            fn on_event(&mut self, e: &OperationEvent<'_>) -> std::result::Result<(), Box<dyn Error + Send + Sync>> {
                if e.position == 2 {
                    return Err("stop".into());
                }
                Ok(())
            }
        }
        let mut stop = Stop;
        let e = Runner::new().hook(&mut stop).run(&(a() | b()), &data()).unwrap_err();
        assert!(matches!(&e, FlowError::Hook { position: 2, .. }), "{}", e);
    }

    #[test]
    fn keep_gives_the_output_of_each_operation() {
        let mut r = Runner::new().keep(true);
        r.run(&(a() | b()), &data()).unwrap();
        assert_eq!(r.kept().len(), 2);
        assert_eq!(r.take_kept().len(), 2);
        assert!(r.kept().is_empty());
    }

    #[test]
    fn without_keep_nothing_is_kept() {
        let mut r = Runner::new();
        r.run(&(a() | b()), &data()).unwrap();
        assert!(r.kept().is_empty());
    }

    #[test]
    fn threads_are_one_or_more() {
        assert_eq!(Runner::new().threads(0).options.threads, 1);
        assert_eq!(Runner::new().threads(3).options.threads, 3);
    }

    // --- Tap

    #[test]
    fn a_tap_sees_the_data_and_gives_it_on_without_a_copy() {
        let seen = std::sync::Mutex::new(Vec::new());
        let tap = Tap::new(|p: &Pointwise| {
            seen.lock().unwrap().push(p.temperatures());
            Ok(())
        });
        let d = data();
        let out = (tap | a()).run(&d).unwrap();
        assert_eq!(*seen.lock().unwrap(), vec![vec![296.0]]);
        assert!(Arc::ptr_eq(&out.tape().records, &d.tape().records));
    }

    #[test]
    fn a_tap_error_is_a_hook_error_with_the_tap_name() {
        let tap = Tap::new(|_: &Pointwise| Err("no".into())).named("check");
        match (a() | tap).run(&data()) {
            Err(FlowError::Hook { position: 2, operation, error, .. }) => {
                assert_eq!(operation, "Tap(check)");
                assert_eq!(error.to_string(), "no");
            }
            r => panic!("{:?}", r.map(|_| ())),
        }
    }

    // --- State

    #[test]
    fn the_state_of_data_has_its_kind_mat_and_temperatures() {
        let s = State::of(&any(&Fake::h2().temperatures(&[296.0, 600.0]).pointwise()));
        assert_eq!(s.kind, DataKind::Pointwise);
        assert_eq!(s.mat, 128);
        assert_eq!(s.temperatures, vec![296.0, 600.0]);
        assert!(s.sections.contains(&(3, 2)));
        assert!(!s.has_evaluation);
    }

    #[test]
    fn sections_on_the_data_are_evidence_of_operations() {
        let s = State::of(&any(&Fake::h2().sections(&[(3, 1), (3, 301), (3, 229)]).pointwise()));
        assert!(s.was_done("Heating") && s.was_done("Thermal"));
        assert!(!s.was_done("ProbabilityTables"));
    }
}

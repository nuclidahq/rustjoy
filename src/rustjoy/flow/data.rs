//! The data types: evaluated, pointwise and multigroup data, and final
//! products.
//!
//! Each type holds an NJOY tape behind an `Arc`. A clone copies no data, and
//! an operation gives its input tape to the module without a copy.

use std::path::Path;
use std::sync::{Arc, OnceLock};

use crate::api::{self, DataKind as SelectKind, SelectOpts};
use crate::deck::Options;
use crate::tape::{Mode, Tape};

use super::error::{FlowError, Result};
use super::format::{self, DataKind};
use super::header::{self, Block, MaterialKind};
use super::names;

/// What one operation did: its description, its listing and its terminal
/// output. Make one with [`Record::new`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Record {
    /// The operation, for example `Broaden(293.6 K)`.
    pub operation: String,
    /// Deprecated: the old name of `operation` (the same text).
    #[deprecated(note = "use operation")]
    pub step: String,
    /// The NJOY listing of the module run (without the banner).
    pub listing: String,
    /// The terminal output of the module run.
    pub terminal: String,
}

impl Record {
    /// The record of `operation`, with its listing and terminal output.
    #[allow(deprecated)] // fills the old `step` field
    pub fn new(operation: impl Into<String>, listing: impl Into<String>, terminal: impl Into<String>) -> Record {
        let operation = operation.into();
        Record { step: operation.clone(), operation, listing: listing.into(), terminal: terminal.into() }
    }
}

/// The material values that all the data types share.
#[derive(Clone, Debug, PartialEq)]
pub struct Material {
    /// The name, for example `Sn119`.
    pub name: String,
    /// The ZA value (1000 Z + A).
    pub za: f64,
    /// The mass ratio to the neutron.
    pub awr: f64,
    /// The isomeric state (0 for the ground state).
    pub isomer: i32,
    /// The sublibrary.
    pub kind: MaterialKind,
    /// The ENDF MAT number (for experts; the operations find it themselves).
    pub mat: i32,
}

impl Material {
    fn of(b: &Block) -> Material {
        Material {
            name: names::nuclide_name(b.za, b.liso),
            za: b.za,
            awr: b.awr,
            isomer: b.liso,
            kind: b.kind,
            mat: b.mat,
        }
    }
}

/// The one material of `blocks`, or an error.
fn one_material(blocks: &[Block], what: &str) -> Result<Material> {
    let mats = header::materials(blocks);
    match mats.len() {
        1 => Ok(Material::of(&blocks[0])),
        0 => Err(FlowError::Data(format!("no material on the {} tape", what))),
        n => Err(FlowError::Data(format!(
            "the {} tape has {} materials (MAT {:?}); use a Library to choose one",
            what, n, mats
        ))),
    }
}

fn concat(history: &[Arc<Record>], f: impl Fn(&Record) -> &str) -> String {
    history.iter().map(|r| f(r)).collect()
}

macro_rules! io_methods {
    ($kind:expr) => {
        /// Read a file. The format comes from the extension of the file name,
        /// else from the bytes.
        pub fn from_file(path: impl AsRef<Path>) -> Result<Self> {
            Self::from_tape(format::read_file(path.as_ref(), $kind, None)?)
        }

        /// Read a file in the format `format` (for example `endf`).
        pub fn from_file_as(path: impl AsRef<Path>, format: &str) -> Result<Self> {
            Self::from_tape(format::read_file(path.as_ref(), $kind, Some(format))?)
        }

        /// The data of the bytes of a file; with no format, it comes from the
        /// bytes.
        pub fn from_bytes(bytes: &[u8], format: Option<&str>) -> Result<Self> {
            Self::from_tape(format::read_bytes(bytes, $kind, format, None)?)
        }

        /// Write a file in the ENDF format (or in the format of a known file
        /// name extension, for example `.bin`).
        pub fn to_file(&self, path: impl AsRef<Path>) -> Result<()> {
            format::write_file(self.tape(), $kind, path.as_ref(), None)
        }

        /// Write a file in the format `format`.
        pub fn to_file_as(&self, path: impl AsRef<Path>, format: &str) -> Result<()> {
            format::write_file(self.tape(), $kind, path.as_ref(), Some(format))
        }

        /// The bytes of the file in the format `format` (default `endf`).
        pub fn to_bytes(&self, format: Option<&str>) -> Result<Vec<u8>> {
            format::write_bytes(self.tape(), $kind, format)
        }
    };
}

// ---------------------------------------------------------------------------
// Evaluation

struct EvaluationInner {
    tape: Tape,
    binary: OnceLock<Tape>,
    material: Material,
    block: Block,
}

/// Evaluated data of one material (an ENDF evaluation): the input of
/// [`super::Reconstruct`], or the scattering law of [`super::Thermal`].
#[derive(Clone)]
pub struct Evaluation(Arc<EvaluationInner>);

impl std::fmt::Debug for Evaluation {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Evaluation({}, {})", self.0.material.name, self.0.material.kind.name())
    }
}

impl Evaluation {
    io_methods!(DataKind::Evaluation);

    /// The evaluation on a tape with one material.
    pub fn from_tape(tape: Tape) -> Result<Evaluation> {
        let blocks = header::blocks(&tape);
        let material = one_material(&blocks, "evaluation")?;
        if blocks.len() != 1 {
            return Err(FlowError::Data(format!(
                "the evaluation tape has {} blocks of MAT {}; an evaluation has one",
                blocks.len(),
                material.mat
            )));
        }
        let block = blocks.into_iter().next().unwrap();
        Ok(Evaluation(Arc::new(EvaluationInner { tape, binary: OnceLock::new(), material, block })))
    }

    /// The tape, as it was read.
    pub fn tape(&self) -> &Tape {
        &self.0.tape
    }

    /// The tape that the modules read: in NJOY binary mode (the modules
    /// read it faster than text), made once, the first time it is needed,
    /// and kept. An evaluation in a format older than ENDF-6 stays as it
    /// was read (the binary mode of those files is not safe).
    pub fn binary_tape(&self) -> Result<&Tape> {
        if self.0.tape.mode == Mode::Binary || self.0.block.version < 6 {
            return Ok(&self.0.tape);
        }
        if let Some(t) = self.0.binary.get() {
            return Ok(t);
        }
        let t = format::in_mode(&self.0.tape, Mode::Binary)?;
        let _ = self.0.binary.set(t);
        Ok(self.0.binary.get().unwrap())
    }

    /// The material.
    pub fn material(&self) -> &Material {
        &self.0.material
    }

    /// The name, for example `Sn119`.
    pub fn name(&self) -> &str {
        &self.0.material.name
    }

    /// The sublibrary.
    pub fn kind(&self) -> MaterialKind {
        self.0.material.kind
    }

    /// The sections (MF, MT) of the evaluation.
    pub fn sections(&self) -> &[(i32, i32)] {
        &self.0.block.sections
    }

    /// True if the evaluation has the section (`mf`, `mt`).
    pub fn has_section(&self, mf: i32, mt: i32) -> bool {
        self.0.block.has(mf, mt)
    }

    /// True if the two evaluations are the same object.
    pub fn ptr_eq(&self, other: &Evaluation) -> bool {
        Arc::ptr_eq(&self.0, &other.0)
    }
}

// ---------------------------------------------------------------------------
// Library

/// Evaluated data of many materials (a file with many evaluations).
#[derive(Clone)]
pub struct Library {
    tape: Tape,
    materials: Arc<Vec<Material>>,
}

impl std::fmt::Debug for Library {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let n: Vec<&str> = self.materials.iter().map(|m| m.name.as_str()).collect();
        write!(f, "Library({})", n.join(", "))
    }
}

impl Library {
    io_methods!(DataKind::Library);

    /// The library on a tape (one block for each material).
    pub fn from_tape(tape: Tape) -> Result<Library> {
        let blocks = header::blocks(&tape);
        if blocks.is_empty() {
            return Err(FlowError::Data("no material on the library tape".into()));
        }
        // An evaluation has one block. A MAT with more than one block (for
        // example PENDF data at more than one temperature) is not a library
        // of evaluations.
        for (i, b) in blocks.iter().enumerate() {
            let n = blocks.iter().filter(|x| x.mat == b.mat).count();
            if n > 1 && blocks[..i].iter().all(|x| x.mat != b.mat) {
                return Err(FlowError::Data(format!(
                    "MAT {} has {} blocks on the library tape (data at more than one temperature?); \
                     a library has one block for each material: read it as Pointwise",
                    b.mat, n
                )));
            }
        }
        let materials = blocks.iter().map(Material::of).collect();
        Ok(Library { tape, materials: Arc::new(materials) })
    }

    /// One library with the evaluations, in their order (MODER). The MAT
    /// numbers must increase.
    pub fn merge(evaluations: &[&Evaluation]) -> Result<Library> {
        if evaluations.is_empty() {
            return Err(FlowError::Data("merge: no evaluation".into()));
        }
        let mats: Vec<i32> = evaluations.iter().map(|e| e.material().mat).collect();
        if mats.windows(2).any(|w| w[0] >= w[1]) {
            return Err(FlowError::Data(format!("merge: the MAT numbers must increase, not {:?}", mats)));
        }
        let tapes: Vec<&Tape> = evaluations.iter().map(|e| e.tape()).collect();
        let sel = SelectOpts {
            kind: SelectKind::Endf,
            label: String::new(),
            materials: mats.iter().enumerate().map(|(i, &m)| (i, m)).collect(),
            output: Mode::Text,
        };
        let out = api::select_materials(&tapes, &sel, &Options { threads: 1 })
            .map_err(|e| FlowError::Data(format!("merge: {}", e)))?;
        Library::from_tape(out.tape)
    }

    /// The tape.
    pub fn tape(&self) -> &Tape {
        &self.tape
    }

    /// The materials, in the order of the tape.
    pub fn materials(&self) -> &[Material] {
        &self.materials
    }

    /// The names of the materials, in order.
    pub fn names(&self) -> Vec<String> {
        self.materials.iter().map(|m| m.name.clone()).collect()
    }

    /// The number of materials.
    pub fn len(&self) -> usize {
        self.materials.len()
    }

    /// True if there is no material.
    pub fn is_empty(&self) -> bool {
        self.materials.is_empty()
    }

    /// The evaluation with this name (for example `U235`; the case is not
    /// important).
    pub fn get(&self, name: &str) -> Result<Evaluation> {
        let found: Vec<&Material> =
            self.materials.iter().filter(|m| m.name.eq_ignore_ascii_case(name.trim())).collect();
        match found.len() {
            1 => self.by_mat(found[0].mat),
            0 => Err(FlowError::Data(format!("no material {:?}; the library has: {}", name, self.names().join(", ")))),
            _ => Err(FlowError::Data(format!(
                "more than one material is named {:?} (MAT {:?}); use get_mat",
                name,
                found.iter().map(|m| m.mat).collect::<Vec<_>>()
            ))),
        }
    }

    /// The evaluation with this MAT number.
    pub fn get_mat(&self, mat: i32) -> Result<Evaluation> {
        if !self.materials.iter().any(|m| m.mat == mat) {
            return Err(FlowError::Data(format!("no MAT {} in the library", mat)));
        }
        self.by_mat(mat)
    }

    /// True if the library has a material with this name (the case is not
    /// important).
    pub fn contains(&self, name: &str) -> bool {
        self.materials.iter().any(|m| m.name.eq_ignore_ascii_case(name.trim()))
    }

    /// True if the library has a material with this MAT number.
    pub fn contains_mat(&self, mat: i32) -> bool {
        self.materials.iter().any(|m| m.mat == mat)
    }

    /// The evaluation at position `i`.
    pub fn at(&self, i: usize) -> Result<Evaluation> {
        let m = self.materials.get(i).ok_or_else(|| FlowError::Data(format!("no material {}", i)))?;
        self.by_mat(m.mat)
    }

    fn by_mat(&self, mat: i32) -> Result<Evaluation> {
        if self.materials.len() == 1 {
            return Evaluation::from_tape(self.tape.clone());
        }
        let sel = SelectOpts {
            kind: SelectKind::Endf,
            label: String::new(),
            materials: vec![(0, mat)],
            output: self.tape.mode,
        };
        let out = api::select_materials(&[&self.tape], &sel, &Options { threads: 1 })
            .map_err(|e| FlowError::Data(format!("select MAT {}: {}", mat, e)))?;
        Evaluation::from_tape(out.tape)
    }

    /// Convert a single-material library into [`Pointwise`] data.
    ///
    /// Returns [`FlowError::Data`] if the library contains zero or more than one material.
    pub fn to_pointwise(&self) -> Result<Pointwise> {
        Pointwise::from_tape(self.tape.clone())
    }
}

// ---------------------------------------------------------------------------
// Pointwise and Groupwise

/// What all the processed data types keep: the tape, the blocks on it, the
/// operations that made it and the plots of those operations.
#[derive(Clone)]
pub(crate) struct Processed {
    pub tape: Tape,
    pub blocks: Arc<Vec<Block>>,
    pub material: Material,
    pub history: Arc<Vec<Arc<Record>>>,
    pub plots: Arc<Vec<(String, Tape)>>,
}

impl Processed {
    fn new(tape: Tape, what: &str) -> Result<Processed> {
        let blocks = header::blocks(&tape);
        let material = one_material(&blocks, what)?;
        Ok(Processed {
            tape,
            blocks: Arc::new(blocks),
            material,
            history: Arc::new(Vec::new()),
            plots: Arc::new(Vec::new()),
        })
    }

    /// The data that an operation made from `from`: its history and plots, and
    /// this operation's record and plots.
    pub fn after(
        from: &Processed,
        tape: Tape,
        record: Record,
        plots: Vec<(String, Tape)>,
        what: &str,
    ) -> Result<Processed> {
        let mut p = Processed::new(tape, what)?;
        let mut h = (*from.history).clone();
        h.push(Arc::new(record));
        p.history = Arc::new(h);
        let mut pl = (*from.plots).clone();
        pl.extend(plots);
        p.plots = Arc::new(pl);
        Ok(p)
    }

    pub fn first(tape: Tape, record: Record, plots: Vec<(String, Tape)>, what: &str) -> Result<Processed> {
        Self::with_history(tape, vec![Arc::new(record)], plots, what)
    }

    pub fn with_history(
        tape: Tape,
        history: Vec<Arc<Record>>,
        plots: Vec<(String, Tape)>,
        what: &str,
    ) -> Result<Processed> {
        let mut p = Processed::new(tape, what)?;
        p.history = Arc::new(history);
        p.plots = Arc::new(plots);
        Ok(p)
    }

    fn temperatures(&self) -> Vec<f64> {
        self.blocks.iter().map(|b| b.temperature).collect()
    }

    fn sections(&self) -> Vec<(i32, i32)> {
        let mut seen = std::collections::HashSet::new();
        self.blocks.iter().flat_map(|b| &b.sections).copied().filter(|s| seen.insert(*s)).collect()
    }
}

macro_rules! processed_methods {
    () => {
        /// The tape (in NJOY binary mode when an operation made it).
        pub fn tape(&self) -> &Tape {
            &self.p.tape
        }

        /// The material.
        pub fn material(&self) -> &Material {
            &self.p.material
        }

        /// The name, for example `Sn119`.
        pub fn name(&self) -> &str {
            &self.p.material.name
        }

        /// The sublibrary.
        pub fn kind(&self) -> MaterialKind {
            self.p.material.kind
        }

        /// The temperatures on the tape, in K, in order.
        pub fn temperatures(&self) -> Vec<f64> {
            self.p.temperatures()
        }

        /// The material blocks of the tape (one for each temperature).
        pub fn blocks(&self) -> &[Block] {
            &self.p.blocks
        }

        /// The sections (MF, MT) of the tape, in order. A section that is
        /// there at more than one temperature is given once.
        pub fn sections(&self) -> Vec<(i32, i32)> {
            self.p.sections()
        }

        /// True if the tape has the section (`mf`, `mt`), at one or more
        /// temperatures. It is known from when the data was made, so the
        /// tape is not read again.
        pub fn has_section(&self, mf: i32, mt: i32) -> bool {
            self.p.blocks.iter().any(|b| b.has(mf, mt))
        }

        /// What each operation that made this data did, in order.
        pub fn history(&self) -> &[Arc<Record>] {
            &self.p.history
        }

        /// The NJOY listings of all the operations that made this data, in order.
        pub fn log(&self) -> String {
            concat(&self.p.history, |r| &r.listing)
        }

        /// The terminal output of all the operations that made this data.
        pub fn terminal(&self) -> String {
            concat(&self.p.history, |r| &r.terminal)
        }

        /// The plot tapes of the operations (for example `heating`), in order.
        pub fn plots(&self) -> &[(String, Tape)] {
            &self.p.plots
        }

        /// The last plot tape with this name.
        pub fn plot(&self, name: &str) -> Option<&Tape> {
            self.p.plots.iter().rev().find(|(n, _)| n == name).map(|(_, t)| t)
        }
    };
}

/// Pointwise data (a PENDF tape) of one material, at one or more
/// temperatures.
#[derive(Clone)]
pub struct Pointwise {
    pub(crate) p: Processed,
    pub(crate) evaluation: Option<Evaluation>,
}

impl std::fmt::Debug for Pointwise {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Pointwise({}, {:?} K)", self.p.material.name, self.temperatures())
    }
}

impl Pointwise {
    io_methods!(DataKind::Pointwise);
    processed_methods!();

    /// The pointwise data on a tape with one material. It has no
    /// evaluation: give it one with [`Pointwise::with_evaluation`] for the
    /// operations that need it.
    pub fn from_tape(tape: Tape) -> Result<Pointwise> {
        Ok(Pointwise { p: Processed::new(tape, "pointwise")?, evaluation: None })
    }

    /// The same data, with the evaluation that it came from.
    pub fn with_evaluation(&self, evaluation: &Evaluation) -> Result<Pointwise> {
        if evaluation.material().mat != self.p.material.mat {
            return Err(FlowError::Data(format!(
                "the evaluation is MAT {} ({}), the pointwise data is MAT {} ({})",
                evaluation.material().mat,
                evaluation.name(),
                self.p.material.mat,
                self.p.material.name
            )));
        }
        Ok(Pointwise { p: self.p.clone(), evaluation: Some(evaluation.clone()) })
    }

    /// The evaluation that this data came from, if it is known.
    pub fn evaluation(&self) -> Option<&Evaluation> {
        self.evaluation.as_ref()
    }
}

/// Multigroup data (a GENDF tape) of one material.
#[derive(Clone)]
pub struct Groupwise {
    pub(crate) p: Processed,
    pub(crate) pointwise: Option<Pointwise>,
}

impl std::fmt::Debug for Groupwise {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Groupwise({}, {:?} K)", self.p.material.name, self.temperatures())
    }
}

impl Groupwise {
    io_methods!(DataKind::Groupwise);
    processed_methods!();

    /// The multigroup data on a tape with one material.
    pub fn from_tape(tape: Tape) -> Result<Groupwise> {
        Ok(Groupwise { p: Processed::new(tape, "groupwise")?, pointwise: None })
    }

    /// The pointwise data that this data came from, if it is known.
    pub fn pointwise(&self) -> Option<&Pointwise> {
        self.pointwise.as_ref()
    }
}

// ---------------------------------------------------------------------------
// Product

/// A final output: DTF tables, a POWR library, a RESXS file. It is written
/// in its own format, as NJOY writes it.
#[derive(Clone)]
pub struct Product {
    pub(crate) what: &'static str,
    pub(crate) tape: Tape,
    pub(crate) history: Arc<Vec<Arc<Record>>>,
    pub(crate) plots: Arc<Vec<(String, Tape)>>,
}

impl std::fmt::Debug for Product {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Product({})", self.what)
    }
}

impl Product {
    /// What the product is: `dtf`, `powr` or `resxs`.
    pub fn what(&self) -> &str {
        self.what
    }

    /// The tape.
    pub fn tape(&self) -> &Tape {
        &self.tape
    }

    /// The bytes of the file.
    pub fn to_bytes(&self) -> Vec<u8> {
        self.tape.to_bytes()
    }

    /// Write the file.
    pub fn to_file(&self, path: impl AsRef<Path>) -> Result<()> {
        Ok(self.tape.to_file(path)?)
    }

    /// What each operation that made this data did, in order.
    pub fn history(&self) -> &[Arc<Record>] {
        &self.history
    }

    /// The NJOY listings of all the operations that made this data.
    pub fn log(&self) -> String {
        concat(&self.history, |r| &r.listing)
    }

    /// The terminal output of all the operations that made this data.
    pub fn terminal(&self) -> String {
        concat(&self.history, |r| &r.terminal)
    }

    /// The plot tapes, in order.
    pub fn plots(&self) -> &[(String, Tape)] {
        &self.plots
    }

    /// The last plot tape with this name.
    pub fn plot(&self, name: &str) -> Option<&Tape> {
        self.plots.iter().rev().find(|(n, _)| n == name).map(|(_, t)| t)
    }
}

// ---------------------------------------------------------------------------
// Any data

/// The data that flows through a pipeline.
#[derive(Clone, Debug)]
pub enum AnyData {
    Evaluation(Evaluation),
    Pointwise(Pointwise),
    Groupwise(Groupwise),
    Product(Product),
}

impl AnyData {
    /// The kind of data.
    pub fn kind(&self) -> DataKind {
        match self {
            AnyData::Evaluation(_) => DataKind::Evaluation,
            AnyData::Pointwise(_) => DataKind::Pointwise,
            AnyData::Groupwise(_) => DataKind::Groupwise,
            AnyData::Product(_) => DataKind::Product,
        }
    }

    /// The tape.
    pub fn tape(&self) -> &Tape {
        match self {
            AnyData::Evaluation(d) => d.tape(),
            AnyData::Pointwise(d) => d.tape(),
            AnyData::Groupwise(d) => d.tape(),
            AnyData::Product(d) => d.tape(),
        }
    }

    /// The operations that made the data (empty for an evaluation).
    pub fn history(&self) -> &[Arc<Record>] {
        match self {
            AnyData::Evaluation(_) => &[],
            AnyData::Pointwise(d) => d.history(),
            AnyData::Groupwise(d) => d.history(),
            AnyData::Product(d) => d.history(),
        }
    }

    /// The listing of the last operation (empty for an evaluation).
    pub fn last_listing(&self) -> &str {
        self.history().last().map_or("", |r| r.listing.as_str())
    }

    /// The listing of the operation that made this data from `input`: empty
    /// if the operation gave its input on and ran no module.
    pub fn listing_after(&self, input: &AnyData) -> &str {
        let same = |a: &Arc<Record>| input.history().last().is_some_and(|b| Arc::ptr_eq(a, b));
        match self.history().last() {
            Some(r) if !same(r) => &r.listing,
            _ => "",
        }
    }

    /// The bytes in the format `format` (default `endf`; a product is
    /// always in its own format).
    pub fn to_bytes(&self, format: Option<&str>) -> Result<Vec<u8>> {
        match self {
            AnyData::Evaluation(d) => d.to_bytes(format),
            AnyData::Pointwise(d) => d.to_bytes(format),
            AnyData::Groupwise(d) => d.to_bytes(format),
            AnyData::Product(d) => match format {
                None => Ok(d.to_bytes()),
                Some(f) => Err(FlowError::Format(format!("a {} product has its own format, not {}", d.what, f))),
            },
        }
    }
}

/// A data type that can flow through a pipeline.
pub trait Data: Clone + Send + Sync + 'static {
    /// The kind of data.
    const KIND: DataKind;
    /// As any data.
    fn into_any(self) -> AnyData;
    /// From any data, if it is this kind.
    fn from_any(d: AnyData) -> Option<Self>;
}

macro_rules! data_impl {
    ($t:ident) => {
        impl Data for $t {
            const KIND: DataKind = DataKind::$t;
            fn into_any(self) -> AnyData {
                AnyData::$t(self)
            }
            fn from_any(d: AnyData) -> Option<$t> {
                match d {
                    AnyData::$t(x) => Some(x),
                    _ => None,
                }
            }
        }

        impl From<$t> for AnyData {
            fn from(x: $t) -> AnyData {
                AnyData::$t(x)
            }
        }
    };
}

data_impl!(Evaluation);
data_impl!(Pointwise);
data_impl!(Groupwise);
data_impl!(Product);

#[cfg(test)]
mod tests {
    //! Unit tests of the data types, on small fake tapes made in memory.

    use super::*;
    use crate::flow::testing::{tape_of, Fake};

    fn fe56() -> Fake {
        Fake::h2().mat(2631, 26056.0)
    }

    #[test]
    fn evaluation_has_its_material() {
        let e = Fake::h2().evaluation();
        assert_eq!(e.material().mat, 128);
        assert_eq!(e.name(), "H2");
        assert_eq!(e.kind(), MaterialKind::Neutron);
        assert_eq!(e.sections(), &[(1, 451), (3, 1), (3, 2)]);
    }

    #[test]
    fn evaluation_needs_one_block() {
        let err = Evaluation::from_tape(Fake::h2().temperatures(&[0.0, 300.0]).tape()).unwrap_err();
        assert!(err.to_string().contains("2 blocks"), "{}", err);
    }

    #[test]
    fn evaluation_needs_one_material() {
        let err = Evaluation::from_tape(tape_of(&[Fake::h2(), fe56()])).unwrap_err();
        assert!(err.to_string().contains("use a Library"), "{}", err);
        let err = Evaluation::from_tape(tape_of(&[])).unwrap_err();
        assert!(err.to_string().contains("no material"), "{}", err);
    }

    #[test]
    fn library_knows_its_materials() {
        let lib = Library::from_tape(tape_of(&[Fake::h2(), fe56()])).unwrap();
        assert_eq!(lib.names(), vec!["H2", "Fe56"]);
        assert_eq!(lib.len(), 2);
        assert!(lib.contains("fe56") && lib.contains(" H2 "));
        assert!(!lib.contains("U235"));
        assert!(lib.contains_mat(2631) && !lib.contains_mat(9228));
        assert_eq!(lib.materials()[1].za, 26056.0);
    }

    #[test]
    fn library_errors_name_what_is_missing() {
        let lib = Library::from_tape(tape_of(&[Fake::h2(), fe56()])).unwrap();
        assert!(lib.get("U235").unwrap_err().to_string().contains("H2, Fe56"));
        assert!(lib.get_mat(9228).is_err());
        assert!(lib.at(2).is_err());
    }

    #[test]
    fn library_refuses_a_mat_at_many_temperatures() {
        let err = Library::from_tape(Fake::h2().temperatures(&[300.0, 600.0]).tape()).unwrap_err();
        assert!(err.to_string().contains("read it as Pointwise"), "{}", err);
        assert!(Library::from_tape(tape_of(&[])).is_err());
    }

    #[test]
    fn pointwise_has_each_temperature() {
        let p = Fake::h2().temperatures(&[300.0, 600.0]).pointwise();
        assert_eq!(p.temperatures(), vec![300.0, 600.0]);
        assert_eq!(p.blocks().len(), 2);
        assert!(p.evaluation().is_none());
        assert!(p.history().is_empty());
    }

    #[test]
    fn has_section_looks_at_all_the_temperatures() {
        let p = Fake::h2().temperatures(&[300.0, 600.0]).pointwise();
        assert_eq!(p.sections(), [(1, 451), (3, 1), (3, 2)]);
        assert!(p.has_section(3, 2) && !p.has_section(10, 5));
        let e = Fake::h2().evaluation();
        assert!(e.has_section(1, 451) && !e.has_section(2, 151));
    }

    #[test]
    fn pointwise_with_evaluation_of_the_same_mat() {
        let p = Fake::h2().pointwise();
        let e = Fake::h2().evaluation();
        assert!(p.with_evaluation(&e).unwrap().evaluation().unwrap().ptr_eq(&e));
        let err = p.with_evaluation(&fe56().evaluation()).unwrap_err();
        assert!(err.to_string().contains("MAT 2631"), "{}", err);
    }

    #[test]
    fn a_clone_shares_the_data() {
        let e = Fake::h2().evaluation();
        assert!(e.clone().ptr_eq(&e));
        assert!(!Fake::h2().evaluation().ptr_eq(&e));
    }
}
